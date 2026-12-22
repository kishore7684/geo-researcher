"""Local-only account/project store and persistent FIFO queue. One backend process."""
import contextlib
import hashlib
import hmac
import json
import os
import re
import secrets
import shutil
import sqlite3
import threading
import time
from pathlib import Path
from uuid import uuid4
from backend.services import dynamic_executor as ex
from backend.services.dataset_inspector import regular, candidates, ALLOWED
from backend.services.input_review import MANIFEST
from backend.services.dependency_manager import validate_profiles
from backend.services.single_cell_results import safe_directory
from backend.services.execution_state import write_json, read_state

ROOT=ex.PROJECT/'data'/'workspace_v221'
MIB=1024*1024
MAX_UPLOAD=32*MIB
PROJECT_BYTES=128*MIB
OWNER_BYTES=2048*MIB
MAX_PROJECTS=20
MAX_JOBS=30
MAX_PENDING=5
ID=re.compile('[a-f0-9]{32}')
NAME=re.compile(r'[A-Za-z0-9][A-Za-z0-9_. -]{0,159}')
TERMINAL={'executed_unvalidated','failed','blocked','infrastructure_error','interrupted','cancelled','limit_reached'}
RESOURCE={'small':(1,2,300,1800),'standard':(2,4,600,3600),'large':(4,6,900,7200)}
SCHEMA="""
CREATE TABLE IF NOT EXISTS users(id TEXT PRIMARY KEY, username TEXT UNIQUE NOT NULL, salt TEXT NOT NULL, password TEXT NOT NULL);
CREATE TABLE IF NOT EXISTS sessions(token TEXT PRIMARY KEY, owner TEXT NOT NULL REFERENCES users(id), expires REAL NOT NULL);
CREATE TABLE IF NOT EXISTS projects(id TEXT PRIMARY KEY, owner TEXT NOT NULL REFERENCES users(id), title TEXT NOT NULL, accession TEXT NOT NULL, objective TEXT NOT NULL, created REAL NOT NULL);
CREATE TABLE IF NOT EXISTS jobs(id TEXT PRIMARY KEY, owner TEXT NOT NULL REFERENCES users(id), project TEXT NOT NULL REFERENCES projects(id), status TEXT NOT NULL, objective TEXT NOT NULL, accession TEXT NOT NULL, profiles TEXT NOT NULL, resource TEXT NOT NULL, rate REAL NOT NULL, input_hashes TEXT NOT NULL, created REAL NOT NULL, started REAL, ended REAL, cancel INTEGER NOT NULL DEFAULT 0, error TEXT, parent TEXT);
CREATE INDEX IF NOT EXISTS queue_status ON jobs(status,created);
"""
def digest_password(password,salt):
    return hashlib.pbkdf2_hmac('sha256',password.encode(),bytes.fromhex(salt),600000).hex()
def token_hash(token):return hashlib.sha256(token.encode()).hexdigest()
def sha(path):
    h=hashlib.sha256()
    with path.open('rb') as f:
        for b in iter(lambda:f.read(MIB),b''):h.update(b)
    return h.hexdigest()
def filename(name):
    if not NAME.fullmatch(name) or name.endswith(('.', ' ')) or name.split('.')[0].upper() in {'CON','PRN','AUX','NUL',*(f'COM{i}' for i in range(1,10)),*(f'LPT{i}' for i in range(1,10))}:
        raise ValueError('Unsupported filename; use ordinary ASCII names')
    if name!=MANIFEST and not name.lower().endswith(ALLOWED):raise ValueError('Unsupported file type')
    return name
def tree_size(root):
    total=0
    if not root.exists():return 0
    if not safe_directory(root):raise ValueError('Unsafe workspace folder')
    for folder,dirs,files in os.walk(root,followlinks=False):
        for d in dirs:
            if not safe_directory(Path(folder)/d):raise ValueError('Unsafe workspace folder')
        for n in files:
            p=Path(folder)/n
            if not regular(p):raise ValueError('Unsafe workspace file')
            total+=p.stat().st_size
    return total

class Store:
    def __init__(self,root=ROOT):
        self.root=Path(root);self.root.mkdir(parents=True,exist_ok=True)
        if not safe_directory(self.root):raise ValueError('Unsafe workspace root')
        self.db=self.root/'workspace.sqlite3';self.lock=threading.RLock();self.attempts={}
        if self.db.exists() and not regular(self.db):raise ValueError('Unsafe workspace database')
        with self.conn() as c:c.executescript(SCHEMA)
    @contextlib.contextmanager
    def conn(self):
        c=sqlite3.connect(self.db,timeout=15);c.row_factory=sqlite3.Row
        c.execute('PRAGMA foreign_keys=ON')
        try:
            with c:yield c
        finally:c.close()
    def row(self,c,sql,args):
        r=c.execute(sql,args).fetchone()
        if r is None:raise FileNotFoundError('Not found')
        return dict(r)
    def register(self,username,password,invite):
        username=username.strip().lower()
        expected=os.getenv('GEO_WORKSPACE_INVITE','')
        if len(expected)<16 or not hmac.compare_digest(invite.encode(),expected.encode()):raise PermissionError('Registration requires configured invite')
        if not re.fullmatch('[a-z0-9][a-z0-9_.-]{2,31}',username) or not 12<=len(password)<=128:raise ValueError('Username 3–32 characters and password 12–128 characters required')
        salt=secrets.token_hex(16);pw=digest_password(password,salt)
        with self.lock,self.conn() as c:
            if c.execute('SELECT COUNT(*) FROM users').fetchone()[0]>=25:raise ValueError('Local account limit reached')
            try:c.execute('INSERT INTO users VALUES (?,?,?,?)',(uuid4().hex,username,salt,pw))
            except sqlite3.IntegrityError:raise ValueError('Username unavailable')
    def login(self,username,password):
        username=username.strip().lower()
        if len(username)>32 or len(password)>128:raise PermissionError('Invalid credentials')
        with self.lock:
            now=time.time()
            self.attempts={k:v for k,v in self.attempts.items() if v[1]>now-300}
            if len(self.attempts)>=100 and username not in self.attempts:raise PermissionError('Too many login attempts; wait five minutes')
            count,_=self.attempts.get(username,(0,now))
            if count>=5:raise PermissionError('Too many login attempts; wait five minutes')
            self.attempts[username]=(count+1,now)
            with self.conn() as c:
                r=c.execute('SELECT * FROM users WHERE username=?',(username,)).fetchone()
                salt=r['salt'] if r else '00'*16
                supplied=digest_password(password,salt)
                if not r or not hmac.compare_digest(supplied,r['password']):raise PermissionError('Invalid credentials')
                self.attempts.pop(username,None)
                token=secrets.token_urlsafe(32);c.execute('DELETE FROM sessions WHERE expires<?',(now,))
                c.execute('INSERT INTO sessions VALUES (?,?,?)',(token_hash(token),r['id'],now+12*3600))
                return {'token':token,'username':username,'expires_at':now+12*3600}
    def auth(self,token):
        if not token or len(token)>128:raise PermissionError('Sign in required')
        with self.conn() as c:
            r=c.execute('SELECT owner FROM sessions WHERE token=? AND expires>?',(token_hash(token),time.time())).fetchone()
            if not r:raise PermissionError('Session expired or invalid')
            return r['owner']
    def logout(self,token):
        with self.conn() as c:c.execute('DELETE FROM sessions WHERE token=?',(token_hash(token),))
    def owner_root(self,owner):
        if not ID.fullmatch(owner):raise ValueError('Invalid owner')
        p=self.root/'owners'/owner
        for d in (self.root/'owners',p):
            if d.exists() and not safe_directory(d):raise ValueError('Unsafe owner path')
        return p
    def project(self,owner,pid):
        with self.conn() as c:return self.row(c,'SELECT * FROM projects WHERE owner=? AND id=?',(owner,pid))
    def job(self,owner,jid):
        with self.conn() as c:return self.row(c,'SELECT * FROM jobs WHERE owner=? AND id=?',(owner,jid))
    def project_dir(self,owner,pid):
        self.project(owner,pid);p=self.owner_root(owner)/'projects'/pid/'inputs'
        for d in (p.parent.parent,p.parent,p):
            if not safe_directory(d):raise ValueError('Project files unavailable')
        return p
    def job_dir(self,j):
        p=self.owner_root(j['owner'])/'jobs'/j['id']
        if not safe_directory(p.parent) or not safe_directory(p):raise ValueError('Job files unavailable')
        return p
    def projects(self,owner):
        with self.conn() as c:return [dict(r) for r in c.execute('SELECT * FROM projects WHERE owner=? ORDER BY created DESC',(owner,))]
    def create_project(self,owner,title,accession,objective):
        title=title.strip();accession=accession.strip().upper();objective=objective.strip()
        if not 1<=len(title)<=120 or (accession and not re.fullmatch('GSE[0-9]{1,12}',accession)) or not 1<=len(objective)<=4000:raise ValueError('Invalid title or objective; accession must be blank or a GSE series ID')
        with self.lock,self.conn() as c:
            if c.execute('SELECT COUNT(*) FROM projects WHERE owner=?',(owner,)).fetchone()[0]>=MAX_PROJECTS:raise ValueError('Project limit reached')
            pid=uuid4().hex;p=self.owner_root(owner)/'projects'/pid/'inputs'
            p.mkdir(parents=True)
            c.execute('INSERT INTO projects VALUES (?,?,?,?,?,?)',(pid,owner,title,accession,objective,time.time()))
        return self.project(owner,pid)
    def update_project(self,owner,pid,title,objective,accession=None):
        if not title.strip() or len(title)>120 or not objective.strip() or len(objective)>4000:raise ValueError('Invalid title or objective')
        with self.lock,self.conn() as c:
            old=self.project(owner,pid)
            accession=old['accession'] if accession is None else accession.strip().upper()
            if accession and not re.fullmatch('GSE[0-9]{1,12}',accession):raise ValueError('Accession must be blank or a GSE series ID')
            c.execute('UPDATE projects SET title=?,objective=?,accession=? WHERE owner=? AND id=?',(title.strip(),objective.strip(),accession,owner,pid))
        return self.project(owner,pid)
    def inputs(self,owner,pid):
        p=self.project_dir(owner,pid)
        return [{'name':f.name,'bytes':f.stat().st_size} for f in sorted(p.iterdir()) if regular(f)]
    def upload(self,owner,pid,name,data):
        name=filename(name)
        if not 0<len(data)<=MAX_UPLOAD:raise ValueError('File size must be 1–32 MiB')
        with self.lock:
            p=self.project_dir(owner,pid)
            if any(f.name.casefold()==name.casefold() for f in p.iterdir()):raise ValueError('File already exists; delete it before replacement')
            if len(list(p.iterdir()))>=13 or tree_size(p)+len(data)>PROJECT_BYTES or tree_size(self.owner_root(owner))+len(data)>OWNER_BYTES:
                raise ValueError('Project or account storage limit reached')
            with (p/name).open('xb') as f:f.write(data)
        return self.inputs(owner,pid)
    def delete_input(self,owner,pid,name):
        with self.lock:
            p=self.project_dir(owner,pid)/filename(name)
            if not p.is_file() or not regular(p):raise FileNotFoundError('Input not found')
            p.unlink()
    def submit(self,owner,pid,profiles,resource,rate,previous=None,objective_override=None):
        profiles=validate_profiles(profiles)
        if resource not in RESOURCE or not 0<=rate<=1000:raise ValueError('Invalid resource profile or rate')
        with self.lock,self.conn() as c:
            p=self.project(owner,pid)
            if c.execute('SELECT COUNT(*) FROM jobs WHERE owner=?',(owner,)).fetchone()[0]>=MAX_JOBS:raise ValueError('Retained job limit reached')
            if c.execute("SELECT COUNT(*) FROM jobs WHERE owner=? AND status IN ('queued','running')",(owner,)).fetchone()[0]>=MAX_PENDING:
                raise ValueError('Pending job limit reached')
            if previous:
                old=self.job(owner,previous)
                if old['project']!=pid or old['status'] not in TERMINAL:raise ValueError('Only terminal jobs in this project can be retried')
                source=self.job_dir(old)/'source';p['objective']=old['objective'];p['accession']=old['accession']
            else:
                source=self.project_dir(owner,pid)
                if objective_override is not None:
                    if not isinstance(objective_override,str) or not 1<=len(objective_override)<=4000:raise ValueError('Invalid job objective')
                    p['objective']=objective_override
            if not safe_directory(source):raise ValueError('Unsafe input snapshot')
            files=candidates(source)
            manifest=source/MANIFEST
            if manifest.exists():
                if not regular(manifest) or manifest.stat().st_size>MIB:raise ValueError('Invalid count selection manifest')
                files.append(manifest)
            size=sum(f.stat().st_size for f in files)
            if size>PROJECT_BYTES or tree_size(self.owner_root(owner))+2*size>OWNER_BYTES:raise ValueError('Insufficient account storage for frozen inputs')
            jid=uuid4().hex;dest=self.owner_root(owner)/'jobs'/jid/'source';dest.mkdir(parents=True)
            try:
                hashes={}
                for f in files:
                    filename(f.name);shutil.copyfile(f,dest/f.name);hashes[f.name]=sha(dest/f.name)
                if previous and hashes!=json.loads(old['input_hashes']):raise ValueError('Original snapshot differs from recorded hashes')
                c.execute('INSERT INTO jobs(id,owner,project,status,objective,accession,profiles,resource,rate,input_hashes,created,parent) VALUES(?,?,?,?,?,?,?,?,?,?,?,?)',
                          (jid,owner,pid,'queued',p['objective'],p['accession'],json.dumps(profiles),resource,rate,json.dumps(hashes),time.time(),previous))
            except Exception:
                shutil.rmtree(dest.parent);raise
        return self.job(owner,jid)
    def list_jobs(self,owner,pid=None):
        with self.conn() as c:
            q='SELECT * FROM jobs WHERE owner=?';args=[owner]
            if pid:q+=' AND project=?';args.append(pid)
            return [dict(r) for r in c.execute(q+' ORDER BY created DESC',args)]
    def cancel(self,owner,jid):
        with self.lock,self.conn() as c:
            j=self.job(owner,jid)
            if j['status']=='queued':c.execute("UPDATE jobs SET status='cancelled',cancel=1,ended=? WHERE id=? AND owner=?",(time.time(),jid,owner))
            elif j['status']=='running':c.execute('UPDATE jobs SET cancel=1 WHERE id=? AND owner=?',(jid,owner))
            else:raise ValueError('Job already terminal')
        return self.job(owner,jid)
    def claim(self):
        with self.lock,self.conn() as c:
            c.execute('BEGIN IMMEDIATE')
            r=c.execute("SELECT * FROM jobs WHERE status='queued' ORDER BY created,id LIMIT 1").fetchone()
            if not r:return None
            c.execute("UPDATE jobs SET status='running',started=? WHERE id=?",(time.time(),r['id']))
            return dict(c.execute('SELECT * FROM jobs WHERE id=?',(r['id'],)).fetchone())
    def finish(self,j,status,error=None):
        with self.lock,self.conn() as c:c.execute('UPDATE jobs SET status=?,ended=?,error=? WHERE id=? AND owner=?',(status,time.time(),error,j['id'],j['owner']))
    def recover(self):
        with self.lock,self.conn() as c:
            jobs=[dict(r) for r in c.execute("SELECT * FROM jobs WHERE status='running'")]
            c.execute("UPDATE jobs SET status='interrupted',ended=?,error='Backend restarted; retry from frozen inputs.' WHERE status='running'",(time.time(),))
            return jobs
    def cancelled(self,j):
        return bool(self.job(j['owner'],j['id'])['cancel'])
    def delete_job(self,owner,jid):
        with self.lock,self.conn() as c:
            j=self.job(owner,jid)
            if j['status'] not in TERMINAL:raise ValueError('Cancel and wait before deleting')
            shutil.rmtree(self.job_dir(j));c.execute('DELETE FROM jobs WHERE id=? AND owner=?',(jid,owner))
    def usage(self,owner):
        jobs=self.list_jobs(owner);now=time.time();hours=0.;cost=0.
        for j in jobs:
            if j['started'] is not None:
                duration=max(0,(j['ended'] or now)-j['started'])/3600
                hours+=duration*RESOURCE[j['resource']][0];cost+=duration*j['rate']
        return {'stored_bytes':tree_size(self.owner_root(owner)),'storage_limit_bytes':OWNER_BYTES,'allocated_cpu_hours':hours,'estimated_cost':cost,'jobs':len(jobs),'pending':sum(j['status'] in ('running','queued') for j in jobs)}
