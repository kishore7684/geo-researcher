import io
import os
import tempfile
import threading
import time
import unittest
from pathlib import Path
from unittest.mock import patch
from backend.services import workspace_store as ws, workspace_queue as wq, run_control as rc, dynamic_executor as ex
from backend.services.execution_state import save
from backend import workspace_app as api

class WorkspaceTests(unittest.TestCase):
    def setUp(self):
        self.tmp=tempfile.TemporaryDirectory();self.addCleanup(self.tmp.cleanup)
        self.s=ws.Store(Path(self.tmp.name)/'store')
        self.invite=patch.dict(os.environ,{'GEO_WORKSPACE_INVITE':'long-invite-123456789'});self.invite.start();self.addCleanup(self.invite.stop)
        for name in ('alice','bobby'):self.s.register(name,'unique-test-password-123','long-invite-123456789')
        self.t=self.s.login('alice','unique-test-password-123')['token'];self.a=self.s.auth(self.t)
        self.b=self.s.auth(self.s.login('bobby','unique-test-password-123')['token'])
        self.p=self.s.create_project(self.a,'Test yeast','GSE99884','Inspect count matrix')['id']
        self.s.upload(self.a,self.p,'counts.tsv',b'gene\tsample\ng1\t1\n')
    def submit(self,**kwargs):
        return self.s.submit(self.a,self.p,[],'standard',2.,**kwargs)
    def test_auth_and_isolation(self):
        with self.assertRaises(PermissionError):self.s.login('alice','wrong')
        with self.assertRaises(PermissionError):self.s.register('other','unique-test-password','wrong')
        for fun,args in [(self.s.project,(self.b,self.p)),(self.s.inputs,(self.b,self.p)),(self.s.submit,(self.b,self.p,[],'standard',0))]:
            with self.assertRaises(FileNotFoundError):fun(*args)
        j=self.submit()
        with self.assertRaises(FileNotFoundError):self.s.cancel(self.b,j['id'])
        with self.assertRaises(FileNotFoundError):self.s.job(self.b,j['id'])
        self.s.logout(self.t)
        with self.assertRaises(PermissionError):self.s.auth(self.t)
    def test_snapshot_retry_restart(self):
        j=self.submit()
        self.s.delete_input(self.a,self.p,'counts.tsv');self.s.upload(self.a,self.p,'counts.tsv',b'changed')
        self.s.update_project(self.a,self.p,'Edited','Other objective')
        self.assertEqual((self.s.job_dir(j)/'source'/'counts.tsv').read_bytes(),b'gene\tsample\ng1\t1\n')
        claimed=self.s.claim();self.assertEqual(claimed['id'],j['id'])
        self.s.cancel(self.a,j['id']);self.assertTrue(self.s.cancelled(j))
        restart=ws.Store(self.s.root);restart.recover()
        self.assertEqual(restart.job(self.a,j['id'])['status'],'interrupted')
        retry=restart.submit(self.a,self.p,[],'small',0.,previous=j['id'])
        self.assertEqual(retry['input_hashes'],j['input_hashes'])
        self.assertEqual(retry['objective'],j['objective'])
        self.assertEqual(restart.claim()['id'],retry['id'])
    def test_queue_and_cancel(self):
        first=self.submit();second=self.submit()
        self.s.cancel(self.a,first['id'])
        self.assertEqual(self.s.claim()['id'],second['id'])
        self.assertIsNone(self.s.claim())
        self.s.finish(second,'failed','test')
        self.s.delete_job(self.a,second['id'])
        self.assertEqual(len(self.s.list_jobs(self.a)),1)
    def test_limits_and_paths(self):
        for name in ('../counts.tsv','CON.tsv','counts.TSV','a.py'):
            with self.assertRaises(ValueError):self.s.upload(self.a,self.p,name,b'a')
        with patch.object(ws,'MAX_UPLOAD',1):
            with self.assertRaises(ValueError):self.s.upload(self.a,self.p,'new.tsv',b'aa')
        with patch.object(ws,'OWNER_BYTES',2):
            with self.assertRaises(ValueError):self.submit()
        with self.assertRaises(ValueError):self.s.submit(self.a,self.p,[],'unlimited',0.)
    def test_worker_integration(self):
        j=self.submit();j=self.s.claim();q=wq.Queue(self.s)
        def fake_worker(root,state,source,metadata,plan):
            self.assertEqual(rc.limits(),(2,4,600));self.assertEqual(source.parent.name,j['id'])
            save(root,state,status='executed_unvalidated')
            ex.ACTIVE.discard(j['id']);ex.LOCK.release()
        self.assertTrue(ex.LOCK.acquire(blocking=False))
        with patch.object(ex,'worker',side_effect=fake_worker):q.run(j)
        self.assertEqual(self.s.job(self.a,j['id'])['status'],'executed_unvalidated')
        self.assertIsNone(rc.current());self.assertFalse(ex.LOCK.locked())
        self.assertGreaterEqual(self.s.usage(self.a)['estimated_cost'],0)
    def test_trusted_validator_scoped_to_registered_job(self):
        first=self.submit();second=self.submit()
        def validator(out):pass
        q=wq.Queue(self.s,final_validators={first['id']:validator})
        seen=[]
        def fake_worker(root,state,source,metadata,plan,**kwargs):
            seen.append(kwargs)
            save(root,state,status='executed_unvalidated')
            ex.ACTIVE.discard(root.name);ex.LOCK.release()
        with patch.object(ex,'worker',side_effect=fake_worker):
            for _ in range(2):
                self.assertTrue(ex.LOCK.acquire(blocking=False))
                q.run(self.s.claim())
        self.assertEqual(seen,[{'final_validator':validator},{}])
        self.assertEqual(q.final_validators,{})
        for j in (first,second):
            self.assertEqual(self.s.job(self.a,j['id'])['status'],'executed_unvalidated')

    def test_cancellation_checkpoint(self):
        j=self.submit();j=self.s.claim();ctrl=wq.Control(self.s,j,threading.Event())
        rc.set_control(ctrl)
        try:
            rc.check();self.s.cancel(self.a,j['id'])
            with self.assertRaises(rc.StopRun):rc.check()
        finally:rc.set_control()
    def test_tampered_snapshot_rejected(self):
        j=self.submit();j=self.s.claim()
        (self.s.job_dir(j)/'source'/'counts.tsv').write_text('changed')
        q=wq.Queue(self.s)
        self.assertTrue(ex.LOCK.acquire(blocking=False))
        with patch.object(ex,'worker') as worker:q.run(j);worker.assert_not_called()
        self.assertEqual(self.s.job(self.a,j['id'])['status'],'failed');self.assertFalse(ex.LOCK.locked())
    def test_api_separation(self):
        paths={r.path for r in api.app.routes}
        self.assertIn('/projects/{pid}/jobs',paths);self.assertNotIn('/api/dynamic/execute',paths)
        self.assertNotIn('/api/dataset/analyze',paths)
        self.assertNotIn('/docs',paths)
    def test_process_lock(self):
        a=wq.ProcessLock(self.s.root/'test.lock');b=wq.ProcessLock(self.s.root/'test.lock')
        a.acquire()
        try:
            with self.assertRaises(RuntimeError):b.acquire()
        finally:a.close();b.close()
    def test_http_authorization(self):
        try:import httpx
        except ImportError:self.skipTest('optional httpx unavailable')
        import asyncio
        async def check():
            api.app.state.store=self.s
            async with httpx.AsyncClient(transport=httpx.ASGITransport(app=api.app,client=('127.0.0.1',42000)),base_url='http://localhost') as client:
                r=await client.get('/projects');self.assertEqual(r.status_code,401)
                a={'Authorization':'Bearer '+self.t}
                b={'Authorization':'Bearer '+self.s.login('bobby','unique-test-password-123')['token']}
                r=await client.get('/projects',headers=a);self.assertEqual(r.status_code,200);self.assertEqual(len(r.json()),1)
                r=await client.get('/projects',headers=b);self.assertEqual(r.json(),[])
                r=await client.get('/projects/'+self.p+'/inputs',headers=b);self.assertEqual(r.status_code,404)
                r=await client.get('/projects',headers={**a,'origin':'https://example.invalid'});self.assertEqual(r.status_code,403)
                r=await client.put('/projects/'+self.p+'/inputs/sample_metadata.tsv',headers=a,content=b'sample_id\tcondition\tbiological_unit\n');self.assertEqual(r.status_code,200)
                r=await client.post('/projects/'+self.p+'/jobs',headers=a,json={'resource':'small'});self.assertEqual(r.status_code,202);jid=r.json()['id']
                r=await client.get('/jobs/'+jid,headers=b);self.assertEqual(r.status_code,404)
                r=await client.post('/jobs/'+jid+'/cancel',headers=a,json={});self.assertEqual(r.json()['status'],'cancelled')
        asyncio.run(check())
    def test_managed_docker_cancel_removes_container(self):
        from unittest.mock import MagicMock
        from types import SimpleNamespace
        folder=self.root_dir=Path(self.tmp.name)
        script=folder/'analysis.py';script.write_text('print(1)')
        proc=MagicMock();proc.stdout=io.BytesIO(b'log');proc.poll.side_effect=[None,0,0]
        ctl=SimpleNamespace(job_id='f'*32,cpus=1,memory_gb=2,stage_seconds=300)
        with patch.object(rc,'current',return_value=ctl), patch.object(rc,'check',side_effect=[None,rc.StopRun('Cancellation requested')]), patch.object(ex.subprocess,'Popen',return_value=proc) as pop, patch.object(ex.subprocess,'run',return_value=SimpleNamespace(returncode=0)) as run:
            with self.assertRaises(rc.StopRun):ex.docker_execute(folder,folder,script,folder,folder/'log')
            args=pop.call_args.args[0];self.assertIn('org.georesearch.workspace-job='+'f'*32,args)
            self.assertIn('2g',args);self.assertIn('--network',args)
            self.assertEqual(run.call_args.args[0][:3],['docker','rm','-f'])
