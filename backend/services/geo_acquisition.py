"""Bounded official GEO HTTPS acquisition, no arbitrary URL downloads or archives."""
import csv
import gzip
import hashlib
import re
import time
from html.parser import HTMLParser
from pathlib import Path
from urllib.parse import quote, unquote
from uuid import uuid4
from urllib.request import Request, build_opener, HTTPRedirectHandler
from urllib.error import HTTPError, URLError
from backend.services.dataset_inspector import regular, MAX_BYTES, MAX_FILES
from backend.services.execution_state import write_json

BASE='https://ftp.ncbi.nlm.nih.gov/geo/series/'
MAX_DOWNLOAD=128*1024*1024
MAX_LIST=2*1024*1024
MAX_HEADER=8*1024*1024
NAME=re.compile(r'[A-Za-z0-9][A-Za-z0-9_.()+ -]{0,180}')

def accession_id(value):
    if not re.fullmatch(r'GSE[0-9]{1,12}',value): raise ValueError('Enter exact GSE accession')
    return value

def series_url(accession, kind):
    accession_id(accession)
    if kind not in ('suppl','matrix'): raise ValueError('Invalid GEO file category')
    digits=accession[3:]
    prefix='GSE'+digits[:-3]+'nnn'
    return f'{BASE}{prefix}/{accession}/{kind}/'

def safe_name(value):
    if not NAME.fullmatch(value) or value.endswith(('.', ' ')) or '..' in value:
        raise ValueError('Unsupported or unsafe remote filename')
    if value.split('.')[0].upper() in {'CON','PRN','AUX','NUL',*(f'COM{i}' for i in range(1,10)),*(f'LPT{i}' for i in range(1,10))}:
        raise ValueError('Windows reserved filename')
    return value

def supported(name):
    low=name.lower()
    return low.endswith(('.xlsx','.csv','.tsv','.txt','.tab','.csv.gz','.tsv.gz','.txt.gz')) and not low.endswith(('.tar.gz','.fastq.gz','.fq.gz'))

class NoRedirect(HTTPRedirectHandler):
    def redirect_request(self,req,fp,code,msg,headers,newurl):
        return None

def fetch(url):
    # URL is created only from validated accession/category/basename. No redirects.
    req=Request(url,headers={'User-Agent':'GEO-Researcher-local/2.5','Accept-Encoding':'identity'})
    try:
        r=build_opener(NoRedirect()).open(req,timeout=20)
    except HTTPError as e:
        e.close(); raise ValueError(f'NCBI returned HTTP {e.code}') from e
    if r.status!=200:
        status=r.status; r.close(); raise ValueError(f'NCBI returned HTTP {status}')
    return r

def chunks(r,limit):
    size=0; start=time.monotonic()
    while True:
        chunk=r.read(64*1024)
        if not chunk: break
        if time.monotonic()-start>180: raise ValueError('Download time limit exceeded')
        size+=len(chunk)
        if size>limit: raise ValueError('Remote file exceeds size limit')
        yield chunk

class Links(HTMLParser):
    def __init__(self):
        super().__init__(); self.names=[]
    def handle_starttag(self,tag,attrs):
        if tag!='a': return
        href=dict(attrs).get('href','')
        try: name=safe_name(unquote(href))
        except ValueError: return
        if supported(name): self.names.append(name)

def discover(accession):
    files=[]; warnings=[]
    for kind in ('suppl','matrix'):
        try:
            with fetch(series_url(accession,kind)) as r:
                data=b''.join(chunks(r,MAX_LIST))
            parser=Links(); parser.feed(data.decode('utf-8','replace'))
            files += [{'name':n,'category':kind,'url':series_url(accession,kind)+quote(n),
                       'note':'File format supported for download; assay type/raw counts not established.'}
                      for n in sorted(set(parser.names))[:100]]
        except (ValueError,OSError) as e:
            warnings.append(f'{kind}: {e}')
    return {'accession':accession,'files':files,'warnings':warnings}

def safe_directory(root,accession):
    accession_id(accession)
    root=Path(root).resolve()
    folder=root/accession
    folder.mkdir(parents=True,exist_ok=True)
    for p in (folder,):
        if p.is_symlink() or getattr(p.lstat(),'st_file_attributes',0)&0x400 or not p.resolve().is_relative_to(root):
            raise ValueError('Unsafe download directory')
    target=folder/'downloaded_v25'; target.mkdir(exist_ok=True)
    for p in (target,):
        if p.is_symlink() or getattr(p.lstat(),'st_file_attributes',0)&0x400 or not p.resolve().is_relative_to(root):
            raise ValueError('Unsafe download directory')
    return target

def download(root,accession,kind,name):
    safe_name(name)
    if not supported(name): raise ValueError('Only bounded processed table downloads are supported')
    if kind!='suppl': raise ValueError('Download processed supplementary tables; matrix is metadata-only in this wizard')
    url=series_url(accession,kind)+quote(name)
    folder=safe_directory(root,accession); path=folder/name
    if path.exists() or path.is_symlink(): raise ValueError('File already exists; existing data will not be overwritten')
    existing=[p for p in folder.iterdir() if p.is_file()]
    remaining=MAX_BYTES-sum(p.stat().st_size for p in existing)
    if len(existing)>=MAX_FILES or remaining<=0: raise ValueError('Directory input limit reached')
    limit=min(MAX_DOWNLOAD,remaining)
    temp=folder/(uuid4().hex+'.part'); digest=hashlib.sha256(); size=0
    try:
        with fetch(url) as r, temp.open('xb') as out:
            for chunk in chunks(r,limit): out.write(chunk); digest.update(chunk); size+=len(chunk)
        if not size: raise ValueError('Empty download')
        # Hard link provides atomic no-overwrite publication on NTFS/Linux.
        import os
        os.link(temp,path)
        write_json(folder/(name+'.download.json'),{'url':url,'bytes':size,'sha256':digest.hexdigest(),'accession':accession})
        return {'directory':str(folder),'file':name,'bytes':size,'sha256':digest.hexdigest()}
    finally:
        temp.unlink(missing_ok=True)

def parse_matrix_header(lines):
    """Stream series matrix header only; stop before expression rows."""
    fields={}; chars=[]; total=0
    for b in lines:
        total+=len(b)
        if total>MAX_HEADER or len(b)>256*1024: raise ValueError('GEO matrix header exceeds limit')
        line=b.decode('utf-8','replace').rstrip('\r\n')
        if line.lower().startswith('!series_matrix_table_begin'): break
        if not line.startswith('!Sample_'): continue
        row=next(csv.reader([line],delimiter='\t'))
        name=row[0].lower(); vals=row[1:]
        if name.startswith('!sample_characteristics_ch'): chars.append(vals)
        elif name in ('!sample_geo_accession','!sample_title','!sample_source_name_ch1','!sample_organism_ch1'):
            if name in fields: raise ValueError('Duplicate sample header field')
            fields[name]=vals
    ids=fields.get('!sample_geo_accession',[])
    if not ids or len(ids)>5000 or len(ids)!=len(set(ids)) or any(not re.fullmatch(r'GSM\d+',x) for x in ids):
        raise ValueError('No unique GEO sample accessions in matrix header')
    if any(len(v)!=len(ids) for v in list(fields.values())+chars): raise ValueError('Inconsistent GEO sample header lengths')
    return [{'gsm':gsm,'title':fields.get('!sample_title',['']*len(ids))[i][:400],
             'source':fields.get('!sample_source_name_ch1',['']*len(ids))[i][:400],
             'organism':fields.get('!sample_organism_ch1',['']*len(ids))[i][:200],
             'characteristics': [v[i][:400] for v in chars][:20]} for i,gsm in enumerate(ids)]

def matrix_metadata(accession,name):
    safe_name(name)
    if not name.endswith('series_matrix.txt.gz'): raise ValueError('Select an official series matrix .txt.gz file')
    with fetch(series_url(accession,'matrix')+quote(name)) as r:
        with gzip.GzipFile(fileobj=r) as f:
            start=time.monotonic()
            def lines():
                while True:
                    if time.monotonic()-start>90: raise ValueError('Metadata fetch time limit exceeded')
                    b=f.readline(256*1024+1)
                    if not b: break
                    yield b
            return parse_matrix_header(lines())
