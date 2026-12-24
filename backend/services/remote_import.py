"""Public research data importer for the local authenticated workspace.

Only HTTPS direct downloads from reviewed hosts. No LLM, arbitrary proxy,
credentialed URLs, browser uploads, or execution of downloaded content.
"""
import hashlib
import http.client
import ipaddress
import os
import re
import shutil
import socket
import ssl
import threading
import time
from pathlib import Path
from urllib.parse import urlsplit, urlunsplit, unquote, quote, urljoin, parse_qsl
from uuid import uuid4

from backend.services import workspace_store as ws
from backend.services import geo_acquisition as geo
from backend.services.dataset_inspector import ALLOWED, MAX_FILES, regular
from backend.services.single_cell_results import safe_directory

HOSTS = frozenset({
    'ftp.ncbi.nlm.nih.gov', 'ftp.ebi.ac.uk', 'www.ebi.ac.uk',
    'zenodo.org', 'www.zenodo.org', 'raw.githubusercontent.com',
    'storage.googleapis.com', 'ndownloader.figshare.com',
    'api.figshare.com', 'download.figshare.com',
})
MAX_DOWNLOAD = 128 * ws.MIB
MAX_HISTORY = 40
CHUNK_BYTES = 256 * 1024
TIMEOUT = 20
WALL_SECONDS = 600
FREE_RESERVE = 64 * ws.MIB
ACTIVE = ('downloading',)
TERMINAL = ('completed', 'failed', 'cancelled', 'interrupted')
SCHEMA = """CREATE TABLE IF NOT EXISTS remote_imports(
    id TEXT PRIMARY KEY, owner TEXT NOT NULL REFERENCES users(id),
    project TEXT NOT NULL REFERENCES projects(id), url TEXT NOT NULL,
    name TEXT NOT NULL, status TEXT NOT NULL, bytes INTEGER NOT NULL DEFAULT 0,
    total INTEGER, sha256 TEXT, final_url TEXT, error TEXT,
    created REAL NOT NULL, ended REAL);
CREATE INDEX IF NOT EXISTS remote_import_owner ON remote_imports(owner,project,created);
"""

def input_name(name):
    # No archives, executables, or reviewed-design manifests.
    ws.filename(name)
    if '..' in name or not name.lower().endswith(ALLOWED):
        raise ValueError('Use a supported processed-data filename (CSV/TSV/TXT/XLSX/H5AD/H5/MTX/SOFT/FEATHER/PARQUET, optionally gzip where applicable)')
    if name.lower().endswith(('.fastq.gz', '.fq.gz', '.tar.gz')):
        raise ValueError('Raw reads and archives are not supported by this importer')
    return name

def allowed_hosts():
    # Only the local operator can extend this list, never a user's request or LLM.
    extra=set()
    for name in os.getenv('GEO_IMPORT_ALLOWED_HOSTS','').lower().split(','):
        name=name.strip()
        if not name:continue
        if not re.fullmatch(r'(?=.{1,253}$)(?:[a-z0-9](?:[a-z0-9-]{0,61}[a-z0-9])?\.)+[a-z][a-z0-9-]{0,62}',name):
            raise ValueError('GEO_IMPORT_ALLOWED_HOSTS must contain exact public DNS hostnames')
        extra.add(name)
    return HOSTS | extra

def normalize_url(value):
    if not isinstance(value,str) or not value or len(value)>2048 or any(ord(c)<=32 or ord(c)>126 for c in value):
        raise ValueError('Enter a direct public URL; encode any spaces in the link')
    try:
        u=urlsplit(value)
        host=u.hostname
        port=u.port
    except ValueError as e:
        raise ValueError('Invalid download URL') from e
    if u.username is not None or u.password is not None or u.fragment or port not in (None,443) or not host:
        raise ValueError('No URL credentials, fragments or custom ports')
    if '\\' in value or not u.path.startswith('/') or u.path.startswith('//'):
        raise ValueError('Invalid download path')
    path=unquote(u.path)
    if any(ord(c)<32 or ord(c)==127 for c in path) or '\\' in path or any(p in ('.','..') for p in path.split('/')):
        raise ValueError('Invalid download path')
    # Handle the standard GEO file-download URL without visiting the landing page.
    if u.scheme=='https' and host=='www.ncbi.nlm.nih.gov' and u.path.rstrip('/')=='/geo/download':
        pairs=parse_qsl(u.query,keep_blank_values=True,max_num_fields=4)
        args=dict(pairs)
        if len(args)!=len(pairs) or set(args)!={'acc','format','file'} or args['format']!='file':
            raise ValueError('Use a direct GEO supplementary-file link (acc, format=file, file)')
        name=input_name(args['file'])
        return geo.series_url(args['acc'],'suppl')+quote(name,safe='')
    # Historical NCBI FTP links are fetched with HTTPS, never with the FTP protocol.
    if u.scheme=='ftp' and host=='ftp.ncbi.nlm.nih.gov' and port is None:
        u=u._replace(scheme='https')
    if u.scheme!='https' or host not in allowed_hosts():
        raise ValueError('Only public HTTPS download links from supported research hosts are allowed')
    # Allow public download flags only; do not store or pass signed/private tokens.
    if u.query not in ('','download=1','download=true','raw=true'):
        raise ValueError('Private/signed links and arbitrary query parameters are not supported; upload the file locally instead')
    if host=='ftp.ncbi.nlm.nih.gov' and not path.startswith('/geo/series/'):
        raise ValueError('Use an official GEO series supplementary or matrix file')
    return urlunsplit(('https',host,u.path,u.query,''))

def request_spec(url, name=''):
    url=normalize_url(url.strip())
    if name.strip():
        name=input_name(name.strip())
    else:
        name=input_name(unquote(urlsplit(url).path.rsplit('/',1)[-1]))
    return url,name

def public_addresses(host):
    results=socket.getaddrinfo(host,443,type=socket.SOCK_STREAM)
    addresses=[]
    for item in results:
        ip=ipaddress.ip_address(item[4][0])
        if not ip.is_global or ip.is_multicast or ip.is_reserved or ip.is_loopback or ip.is_link_local or ip.is_unspecified:
            raise ValueError('Download source did not resolve exclusively to public addresses')
        if str(ip) not in addresses:addresses.append(str(ip))
    if not addresses:raise ValueError('Download host could not be resolved')
    return addresses

class PublicHTTPS(http.client.HTTPSConnection):
    """TLS to the validated DNS address, with original hostname certificate/SNI.
    No proxy or second DNS lookup between validation and connect."""
    def connect(self):
        addresses=public_addresses(self.host)
        # Bound connection attempts. Use verified addresses only.
        last=None
        for address in addresses[:3]:
            raw=None
            try:
                raw=socket.create_connection((address,443),self.timeout)
                self.sock=self._context.wrap_socket(raw,server_hostname=self.host)
                return
            except OSError as e:
                last=e
                if raw is not None:raw.close()
        raise OSError('Could not establish verified HTTPS connection') from last

def open_public(url, check):
    for _ in range(5):
        check()
        url=normalize_url(url)
        u=urlsplit(url)
        conn=PublicHTTPS(u.hostname,443,timeout=TIMEOUT,context=ssl.create_default_context())
        try:
            conn.request('GET',u.path+('?' + u.query if u.query else ''),headers={
                'Accept-Encoding':'identity','User-Agent':'GEO-Researcher-public-import/1'})
            r=conn.getresponse()
            if r.status in (301,302,303,307,308):
                location=r.getheader('Location')
                if not location:raise ValueError('Redirect without a destination')
                url=normalize_url(urljoin(url,location))
                r.close();conn.close();continue
            if r.status!=200:
                raise ValueError(f'Download server returned HTTP {r.status}')
            return conn,r,url
        except BaseException:
            conn.close();raise
    raise ValueError('Too many download redirects')

def validate_response(response,limit):
    typ=(response.getheader('Content-Type') or '').split(';',1)[0].strip().lower()
    if typ in ('text/html','application/xhtml+xml','application/json','application/xml','text/xml'):
        raise ValueError('Link returned a web page or API response, not a processed dataset file')
    if (response.getheader('Content-Encoding') or 'identity').lower()!='identity':
        raise ValueError('Unsupported HTTP content encoding')
    length=response.getheader('Content-Length')
    if length is None:return None
    if not re.fullmatch(r'[0-9]{1,15}',length):raise ValueError('Invalid download size header')
    total=int(length)
    if total<=0 or total>limit:raise ValueError('Remote file is empty or exceeds remaining local storage allowance')
    return total

def check_signature(name,head):
    low=name.lower()
    if low.endswith('.gz') and not head.startswith(b'\x1f\x8b'):raise ValueError('File does not have a gzip signature')
    if low.endswith('.parquet') and not head.startswith(b'PAR1'):raise ValueError('File does not have a Parquet signature')
    if low.endswith('.feather') and not head.startswith((b'ARROW1',b'FEA1')):raise ValueError('File does not have a Feather signature')
    if low.endswith('.xlsx') and not head.startswith(b'PK\x03\x04'):raise ValueError('File does not have an XLSX signature')
    if low.endswith(('.h5','.h5ad')) and not head.startswith(b'\x89HDF\r\n\x1a\n'):raise ValueError('File does not have an HDF5 signature')
    if not low.endswith(('.gz','.xlsx','.h5','.h5ad')):
        if b'\x00' in head or head.lstrip(b'\xef\xbb\xbf \r\n\t').lower().startswith((b'<!doctype',b'<html',b'<?xml',b'<head',b'<body')):
            raise ValueError('Expected a text dataset, received binary or web page content')

class Cancelled(Exception):pass

def download(url,name,temp,limit,check,progress):
    """Stream bytes; callable protocol also usable by a future cloud storage adapter."""
    conn,r,final=open_public(url,check)
    try:
        total=validate_response(r,limit)
        progress(0,total)
        sha=hashlib.sha256();size=0;head=bytearray()
        with temp.open('xb') as out:
            while True:
                check()
                block=r.read1(CHUNK_BYTES)
                if not block:break
                size+=len(block)
                if size>limit or (total is not None and size>total):
                    raise ValueError('Download exceeds remaining local storage allowance')
                if len(head)<4096:head.extend(block[:4096-len(head)])
                out.write(block);sha.update(block)
                progress(size,total)
        check()
        if not size or (total is not None and size!=total):raise ValueError('Empty or incomplete download')
        check_signature(name,bytes(head))
        return {'bytes':size,'total':total,'sha256':sha.hexdigest(),'final_url':final}
    finally:
        try:r.close()
        finally:conn.close()

class ImportManager:
    """One background import globally; persisted receipts; never overwrite inputs."""
    def __init__(self,store):
        self.store=store;self.lock=threading.RLock();self.active=None
        self.closing=False
        self.temp=store.root/'remote_import_parts'
        self.temp.mkdir(exist_ok=True)
        if not safe_directory(self.temp):raise ValueError('Unsafe remote import temporary directory')
        with store.conn() as c:
            c.executescript(SCHEMA)
            c.execute("UPDATE remote_imports SET status='interrupted',ended=?,error='Backend restarted; check project inputs and retry if needed.' WHERE status='downloading'",(time.time(),))
        for p in self.temp.iterdir():
            if re.fullmatch(r'[a-f0-9]{32}\.part',p.name) and regular(p):p.unlink()
    def list(self,owner,pid):
        self.store.project(owner,pid)
        with self.store.conn() as c:
            return [dict(r) for r in c.execute('SELECT * FROM remote_imports WHERE owner=? AND project=? ORDER BY created DESC',(owner,pid))]
    def get(self,owner,pid,iid):
        self.store.project(owner,pid)
        with self.store.conn() as c:
            return self.store.row(c,'SELECT * FROM remote_imports WHERE owner=? AND project=? AND id=?',(owner,pid,iid))
    def update(self,iid,**fields):
        # Column names originate exclusively from internal calls.
        with self.store.conn() as c:
            c.execute('UPDATE remote_imports SET '+','.join(k+'=?' for k in fields)+' WHERE id=?',(*fields.values(),iid))
    def room(self,owner,pid,name):
        p=self.store.project_dir(owner,pid)
        entries=list(p.iterdir())
        if any(f.name.casefold()==name.casefold() for f in entries):raise ValueError('Input already exists; choose a different filename or remove the existing input')
        if len(entries)>=MAX_FILES:raise ValueError('Project input file limit reached')
        limit=min(MAX_DOWNLOAD,ws.PROJECT_BYTES-ws.tree_size(p),ws.OWNER_BYTES-ws.tree_size(self.store.owner_root(owner)),shutil.disk_usage(self.temp).free-FREE_RESERVE)
        if limit<=0:raise ValueError('No remaining local storage allowance')
        return p,limit
    def start(self,owner,pid,url,name=''):
        self.store.project(owner,pid) # check ownership before touching the network
        url,name=request_spec(url,name)
        with self.lock,self.store.lock:
            if self.closing:raise ValueError('Backend is shutting down')
            if self.active:raise ValueError('A dataset import is already running; wait for it to finish')
            _,limit=self.room(owner,pid,name)
            iid=uuid4().hex
            event=threading.Event()
            with self.store.conn() as c:
                c.execute('INSERT INTO remote_imports(id,owner,project,url,name,status,created) VALUES(?,?,?,?,?,?,?)',(iid,owner,pid,url,name,'downloading',time.time()))
                c.execute("""DELETE FROM remote_imports WHERE owner=? AND status!='downloading' AND id NOT IN
                  (SELECT id FROM remote_imports WHERE owner=? ORDER BY created DESC LIMIT ?)""",(owner,owner,MAX_HISTORY))
            t=threading.Thread(target=self.run,args=(iid,owner,pid,url,name,limit,event),daemon=True,name='geo-remote-import')
            self.active=(iid,owner,pid,event,t)
            try:t.start()
            except Exception:
                self.active=None;self.update(iid,status='failed',error='Could not start download worker',ended=time.time());raise
        return self.get(owner,pid,iid)
    def run(self,iid,owner,pid,url,name,limit,event):
        temp=self.temp/(iid+'.part');deadline=time.monotonic()+WALL_SECONDS;last=-1.
        def check():
            if event.is_set():raise Cancelled()
            if time.monotonic()>deadline:raise ValueError('Download time limit exceeded')
            if shutil.disk_usage(self.temp).free<FREE_RESERVE:raise ValueError('Insufficient free disk space')
        def progress(size,total):
            nonlocal last
            now=time.monotonic()
            if size==0 or now-last>=.6:
                self.update(iid,bytes=size,total=total);last=now
        try:
            result=download(url,name,temp,limit,check,progress)
            # Persist the source receipt before publishing. If a restart occurs
            # between publication and terminal state, leave any published input intact.
            self.update(iid,**result)
            with self.lock,self.store.lock:
                check()
                p,remaining=self.room(owner,pid,name)
                if not regular(temp) or not 0<temp.stat().st_size==result['bytes']<=remaining:
                    raise ValueError('Storage allowance changed during download')
                # Temp and final paths are on the same local volume. No overwrite.
                os.link(temp,p/name)
                self.update(iid,status='completed',ended=time.time(),error=None)
        except Cancelled:
            self.update(iid,status='cancelled',ended=time.time(),error='Download cancelled')
        except Exception as e:
            message=str(e)[:280] if isinstance(e,ValueError) else 'Download connection or local file operation failed'
            self.update(iid,status='failed',ended=time.time(),error=message)
        finally:
            try:temp.unlink(missing_ok=True)
            finally:
                with self.lock:self.active=None
    def cancel(self,owner,pid,iid):
        state=self.get(owner,pid,iid)
        with self.lock:
            if not self.active or self.active[:3]!=(iid,owner,pid) or state['status'] not in ACTIVE:
                raise ValueError('Download is not active')
            self.active[3].set()
        return self.get(owner,pid,iid)
    def shutdown(self):
        with self.lock:
            self.closing=True;active=self.active
            if active:active[3].set()
        if active:active[4].join(timeout=TIMEOUT+2)
