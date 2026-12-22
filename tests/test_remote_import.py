import asyncio
import hashlib
import io
import os
import socket
import tempfile
import threading
import time
import unittest
from pathlib import Path
from unittest.mock import patch

from backend import workspace_app as api
from backend.services import remote_import as ri, workspace_store as ws

URL='https://ftp.ncbi.nlm.nih.gov/geo/series/GSE99nnn/GSE99884/suppl/counts.tsv'
BODY=b'gene\tsample\ng1\t12\n'

class Response:
    def __init__(self,body=BODY,headers=None,status=200):
        self.data=io.BytesIO(body);self.headers=headers if headers is not None else {'Content-Length':str(len(body)),'Content-Type':'application/octet-stream'}
        self.status=status;self.closed=False
    def getheader(self,name):return self.headers.get(name)
    def read1(self,n):return self.data.read(n)
    def close(self):self.closed=True
class Connection:
    def __init__(self,response):self.response=response;self.closed=False
    def request(self,*a,**kw):pass
    def getresponse(self):return self.response
    def close(self):self.closed=True

class RemoteImportTests(unittest.TestCase):
    def setUp(self):
        tmp=tempfile.TemporaryDirectory();self.addCleanup(tmp.cleanup)
        self.s=ws.Store(Path(tmp.name)/'workspace')
        self.root=Path(tmp.name)
        self.a='a'*32;self.b='b'*32
        with self.s.conn() as c:
            for i,n in ((self.a,'alice'),(self.b,'bobby')):
                c.execute('INSERT INTO users VALUES (?,?,?,?)',(i,n,'00'*16,'test'))
        self.p=self.s.create_project(self.a,'Yeast','GSE99884','Inspect data')['id']
        self.m=ri.ImportManager(self.s);self.addCleanup(self.m.shutdown)
    def finish(self,iid):
        until=time.monotonic()+5
        while time.monotonic()<until:
            r=self.m.get(self.a,self.p,iid)
            if r['status'] in ri.TERMINAL:
                # Ensure worker's cleanup completed too.
                with self.m.lock:
                    active=self.m.active
                if active:active[4].join(1)
                return r
            time.sleep(.01)
        self.fail('Import did not terminate')
    def source(self,response=None):
        r=response or Response()
        return patch.object(ri,'open_public',return_value=(Connection(r),r,URL))
    def test_url_and_filename_rules(self):
        self.assertEqual(ri.request_spec(URL),(URL,'counts.tsv'))
        self.assertEqual(ri.request_spec(URL.replace('https:','ftp:',1)),(URL,'counts.tsv'))
        link='https://www.ncbi.nlm.nih.gov/geo/download/?acc=GSE99884&format=file&file=counts.tsv'
        self.assertEqual(ri.request_spec(link),(URL,'counts.tsv'))
        self.assertEqual(ri.request_spec('https://ndownloader.figshare.com/files/123','data.tsv')[1],'data.tsv')
        self.assertEqual(ri.request_spec('https://zenodo.org/records/1/files/a.csv?download=1')[1],'a.csv')
        for bad in ('http://ftp.ncbi.nlm.nih.gov/geo/series/a.csv','https://localhost/a.csv','https://127.0.0.1/a.csv',
                    'https://169.254.169.254/a.csv','https://ftp.ncbi.nlm.nih.gov.example.org/a.csv','https://x@ftp.ncbi.nlm.nih.gov/geo/series/a.csv',
                    'https://ftp.ncbi.nlm.nih.gov:8443/geo/series/a.csv',URL+'?token=secret',URL+'#fragment',
                    'https://ftp.ncbi.nlm.nih.gov/geo/series/%2e%2e/a.csv','file:///C:/a.csv',
                    'https://ftp.ncbi.nlm.nih.gov/geo/series/a.zip','https://ftp.ncbi.nlm.nih.gov/geo/series/x.py'):
            with self.subTest(bad=bad),self.assertRaises(ValueError):ri.request_spec(bad)
        with self.assertRaises(ValueError):ri.request_spec(URL,'../bad.tsv')
    def test_operator_host_configuration(self):
        url='https://data.example.org/counts.csv'
        with self.assertRaises(ValueError):ri.request_spec(url)
        with patch.dict(os.environ,{'GEO_IMPORT_ALLOWED_HOSTS':'data.example.org'}):
            self.assertEqual(ri.request_spec(url),(url,'counts.csv'))
            with self.assertRaises(ValueError):ri.request_spec('https://other.example.org/counts.csv')
        with patch.dict(os.environ,{'GEO_IMPORT_ALLOWED_HOSTS':'*.example.org'}):
            with self.assertRaises(ValueError):ri.request_spec(url)
    def test_nonpublic_dns_addresses_rejected(self):
        for addr in ('127.0.0.1','10.0.0.1','169.254.169.254','224.0.0.1','::1','fc00::1'):
            with patch.object(ri.socket,'getaddrinfo',return_value=[(None,None,None,None,(addr,443))]),self.assertRaises(ValueError):
                ri.public_addresses('ftp.ncbi.nlm.nih.gov')
        with patch.object(ri.socket,'getaddrinfo',return_value=[(None,None,None,None,('8.8.8.8',443))]):
            self.assertEqual(ri.public_addresses('ftp.ncbi.nlm.nih.gov'),['8.8.8.8'])
    def test_redirects_revalidated(self):
        a=Connection(Response(headers={'Location':'https://169.254.169.254/a.tsv'},status=302))
        with patch.object(ri,'PublicHTTPS',return_value=a) as conn,self.assertRaises(ValueError):
            ri.open_public(URL,lambda:None)
        self.assertTrue(a.closed);self.assertEqual(conn.call_count,1)
        b=Connection(Response(headers={'Location':'https://ftp.ncbi.nlm.nih.gov/geo/series/a.tsv'},status=302))
        c=Connection(Response())
        with patch.object(ri,'PublicHTTPS',side_effect=[b,c]) as conn:
            con,r,final=ri.open_public(URL,lambda:None)
        self.assertTrue(b.closed);self.assertEqual(conn.call_count,2);self.assertEqual(final,'https://ftp.ncbi.nlm.nih.gov/geo/series/a.tsv')
        con.close()
    def test_download_and_freeze_snapshot(self):
        with self.source():
            item=self.m.start(self.a,self.p,URL);r=self.finish(item['id'])
        self.assertEqual(r['status'],'completed',r)
        path=self.s.project_dir(self.a,self.p)/'counts.tsv'
        self.assertEqual(path.read_bytes(),BODY)
        self.assertEqual(r['sha256'],hashlib.sha256(BODY).hexdigest())
        self.assertEqual(r['final_url'],URL)
        self.assertFalse(list(self.m.temp.iterdir()))
        self.s.upload(self.a,self.p,'local.tsv',BODY)
        j=self.s.submit(self.a,self.p,[],'standard',0)
        self.assertEqual((self.s.job_dir(j)/'source'/'counts.tsv').read_bytes(),BODY)
        self.assertEqual(len(self.s.inputs(self.a,self.p)),2)
        self.assertEqual(ri.ImportManager(self.s).list(self.a,self.p)[0]['status'],'completed')
        with self.assertRaises(ValueError):self.m.start(self.a,self.p,URL)
    def test_failed_download_never_published(self):
        wrong=[
            Response(b'<html>login</html>',{'Content-Type':'text/html'}),
            Response(b'<html>login</html>',{'Content-Type':'application/octet-stream'}),
            Response(BODY,{'Content-Length':str(len(BODY)+1)}),
            Response(BODY,{'Content-Length':'999999999999'}),
            Response(BODY,{'Content-Encoding':'gzip'}),
            Response(b''),
        ]
        for r in wrong:
            with self.subTest(headers=r.headers),self.source(r):
                item=self.m.start(self.a,self.p,URL);result=self.finish(item['id'])
                self.assertEqual(result['status'],'failed',result)
                self.assertFalse(self.s.inputs(self.a,self.p));self.assertFalse(list(self.m.temp.iterdir()))
                self.assertTrue(r.closed)
    def test_unknown_size_and_quota(self):
        with self.source(Response(BODY,{})),patch.object(ri,'MAX_DOWNLOAD',len(BODY)-1):
            result=self.finish(self.m.start(self.a,self.p,URL)['id'])
        self.assertEqual(result['status'],'failed');self.assertFalse(self.s.inputs(self.a,self.p))
        with self.source(Response(BODY,{})):
            result=self.finish(self.m.start(self.a,self.p,URL)['id'])
        self.assertEqual(result['status'],'completed')
        with patch.object(ws,'PROJECT_BYTES',len(BODY)):
            with self.assertRaises(ValueError):self.m.start(self.a,self.p,URL,'another.tsv')
    def test_cancel_and_single_worker(self):
        ready=threading.Event();release=threading.Event()
        def slow(url,name,temp,limit,check,progress):
            temp.write_bytes(BODY);ready.set();release.wait(2);check()
            raise AssertionError('Expected cancellation')
        with patch.object(ri,'download',side_effect=slow):
            item=self.m.start(self.a,self.p,URL)
            self.assertTrue(ready.wait(1))
            with self.assertRaises(ValueError):self.m.start(self.a,self.p,URL,'another.tsv')
            with self.assertRaises(FileNotFoundError):self.m.cancel(self.b,self.p,item['id'])
            self.m.cancel(self.a,self.p,item['id']);release.set()
            self.assertEqual(self.finish(item['id'])['status'],'cancelled')
        self.assertFalse(self.s.inputs(self.a,self.p));self.assertFalse(list(self.m.temp.iterdir()))
    def test_race_local_upload_not_overwritten(self):
        def race(url,name,temp,limit,check,progress):
            temp.write_bytes(BODY);self.s.upload(self.a,self.p,name,b'original')
            return dict(bytes=len(BODY),total=len(BODY),sha256=hashlib.sha256(BODY).hexdigest(),final_url=URL)
        with patch.object(ri,'download',side_effect=race):
            result=self.finish(self.m.start(self.a,self.p,URL)['id'])
        self.assertEqual(result['status'],'failed')
        self.assertEqual((self.s.project_dir(self.a,self.p)/'counts.tsv').read_bytes(),b'original')
    def test_restart_recovers_partial(self):
        iid='d'*32
        with self.s.conn() as c:
            c.execute('INSERT INTO remote_imports(id,owner,project,url,name,status,created) VALUES(?,?,?,?,?,?,?)',
                      (iid,self.a,self.p,URL,'counts.tsv','downloading',time.time()))
        (self.m.temp/(iid+'.part')).write_bytes(b'partial')
        restarted=ri.ImportManager(self.s)
        self.assertEqual(restarted.get(self.a,self.p,iid)['status'],'interrupted')
        self.assertFalse(list(self.m.temp.iterdir()))
    def test_api_authorization_and_import(self):
        try:import httpx
        except ImportError:self.skipTest('optional httpx unavailable')
        tokens=('test-alice','test-bobby')
        with self.s.conn() as c:
            for t,o in zip(tokens,(self.a,self.b)):
                c.execute('INSERT INTO sessions VALUES(?,?,?)',(ws.token_hash(t),o,time.time()+60))
        api.app.state.store=self.s;api.app.state.remote_imports=self.m
        async def check():
            headers={'Authorization':'Bearer '+tokens[0]}
            other={'Authorization':'Bearer '+tokens[1]}
            path='/projects/'+self.p+'/imports'
            async with httpx.AsyncClient(transport=httpx.ASGITransport(app=api.app,client=('127.0.0.1',4321)),base_url='http://localhost') as client:
                r=await client.post(path,json={'url':URL});self.assertEqual(r.status_code,401)
                r=await client.post(path,headers=other,json={'url':URL});self.assertEqual(r.status_code,404)
                r=await client.get(path,headers=other);self.assertEqual(r.status_code,404)
                r=await client.post(path,headers=headers,json={'url':'https://localhost/secret.tsv'});self.assertEqual(r.status_code,400)
                r=await client.post(path,headers=headers,json={'url':URL});self.assertEqual(r.status_code,202,r.text)
                result=self.finish(r.json()['id'])
                self.assertEqual(result['status'],'completed')
                r=await client.get(path,headers=headers);self.assertEqual(r.json()[0]['status'],'completed')
                r=await client.put('/projects/'+self.p+'/inputs/local.tsv',headers=headers,content=BODY);self.assertEqual(r.status_code,200)
                self.assertEqual(len(self.s.inputs(self.a,self.p)),2)
        with self.source():asyncio.run(check())
