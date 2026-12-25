"""One persistent queue consumer, with explicit restart recovery."""
import json
import os
import subprocess
import threading
import time
from pathlib import Path
from backend.services import dynamic_executor as ex, run_control
from backend.services.execution_state import save,read_state
from backend.services.workspace_store import RESOURCE, OWNER_BYTES, tree_size, sha, TERMINAL
from backend.services.single_cell_results import safe_directory

class ProcessLock:
    def __init__(self,path):self.path=path;self.file=None
    def acquire(self):
        self.file=open(self.path,'a+b')
        self.file.seek(0,2)
        if self.file.tell()==0:self.file.write(b'0');self.file.flush()
        self.file.seek(0)
        try:
            if os.name=='nt':
                import msvcrt
                msvcrt.locking(self.file.fileno(),msvcrt.LK_NBLCK,1)
            else:
                import fcntl
                fcntl.flock(self.file,fcntl.LOCK_EX|fcntl.LOCK_NB)
        except OSError:
            self.file.close();self.file=None
            raise RuntimeError('Another workspace backend is already active; use one process')
    def close(self):
        if self.file:self.file.close();self.file=None

class Control:
    def __init__(self,store,job,stop):
        self.store=store;self.job=job;self.job_id=job['id'];self.stop=stop
        self.cpus,self.memory_gb,self.stage_seconds,seconds=RESOURCE[job['resource']]
        self.deadline=time.monotonic()+seconds;self.last_check=0.;self.over=False
    def cancelled(self):return self.stop.is_set() or self.store.cancelled(self.job)
    def over_storage(self):
        if time.monotonic()-self.last_check>5:
            self.over=tree_size(self.store.owner_root(self.job['owner']))>OWNER_BYTES
            self.last_check=time.monotonic()
        return self.over

def cleanup(job_id):
    # Only remove analysis containers labeled by this specific managed job.
    result=subprocess.run(['docker','ps','-aq','--filter','label=org.georesearch.workspace-job='+job_id],capture_output=True,text=True,timeout=20)
    if result.returncode:raise RuntimeError('Docker unavailable for interrupted job cleanup')
    for cid in result.stdout.splitlines():
        if not all(ch in '0123456789abcdef' for ch in cid) or not 12<=len(cid)<=64:raise RuntimeError('Unexpected Docker container identifier')
        r=subprocess.run(['docker','rm','-f',cid],capture_output=True,timeout=30)
        if r.returncode:raise RuntimeError('Failed to remove interrupted container')

class Queue:
    def __init__(self,store,*,final_validators=None):
        # Server-supplied callables apply only to explicitly registered jobs.
        # No persisted job or public endpoint can supply executable validators.
        self.final_validators=dict(final_validators or {})
        self.store=store;self.stop=threading.Event();self.thread=None;self.health='not started'
        self.guard=ProcessLock(store.root/'worker.lock')
    def start(self):
        self.guard.acquire()
        try:
            self.store.recover()
            self.thread=threading.Thread(target=self.loop,daemon=True,name='geo-workspace-queue');self.thread.start()
        except Exception:self.guard.close();raise
    def loop(self):
        try:
            # Recheck interrupted jobs from earlier starts if Docker cleanup was unavailable.
            with self.store.conn() as c:stale=[r[0] for r in c.execute("SELECT id FROM jobs WHERE status='interrupted'")]
            while stale and not self.stop.is_set():
                try:cleanup(stale[0]);stale.pop(0)
                except (OSError,RuntimeError,subprocess.TimeoutExpired):
                    self.health='Waiting for Docker to clean up interrupted job containers';self.stop.wait(5)
            while not self.stop.is_set():
                self.health='ready'
                if not ex.LOCK.acquire(blocking=False):self.stop.wait(1);continue
                try:j=self.store.claim()
                except Exception:
                    ex.LOCK.release();raise
                if not j:ex.LOCK.release();self.stop.wait(.7);continue
                self.run(j)
        except Exception as exc:self.health='Queue stopped: '+str(exc)[:200]
        finally:self.guard.close()
    def run(self,j):
        # LOCK was acquired by loop. The original worker releases it in its finally.
        delegated=False;state=None
        try:
            folder=self.store.job_dir(j);source=folder/'source'
            if not safe_directory(source):raise ValueError('Missing frozen input snapshot')
            recorded=json.loads(j['input_hashes'])
            from backend.services.dataset_inspector import regular
            actual={}
            for p in source.iterdir():
                if not regular(p):raise ValueError('Unsafe frozen input')
                actual[p.name]=sha(p)
            if actual!=recorded:raise ValueError('Frozen inputs no longer match submission hashes')
            r=folder/'run';r.mkdir()
            from backend.services.matrix_inspection import requested_inspection
            from backend.services import reviewed_single_cell as sc
            state={'run_id':j['id'],'accession':j['accession'],'objective':j['objective'],'status':'queued','stage':'queued','completed':0,'total':2 if requested_inspection(j['objective']) else len(sc.STAGES)+1 if sc.requested(j['objective']) else len(ex.STAGES)+1,'steps':[],'dependency_profiles':json.loads(j['profiles']),'dependency_environments':[],'scientific_validation':'not independently validated','workspace_resource':j['resource'],'input_sha256':recorded}
            save(r,state)
            run_control.set_control(Control(self.store,j,self.stop))
            ex.ACTIVE.add(j['id']);delegated=True
            validator=self.final_validators.pop(j['id'],None)
            if validator is None:
                ex.worker(r,state,source,{'accession':j['accession']},{})
            else:
                ex.worker(r,state,source,{'accession':j['accession']},{},final_validator=validator)
            state=read_state(r)
            status=state['status']
            if status not in TERMINAL:status='interrupted'
            self.store.finish(j,status,state.get('error'))
        except Exception as exc:self.store.finish(j,'failed',str(exc)[:1000])
        finally:
            run_control.set_control()
            if not delegated:ex.LOCK.release()
    def shutdown(self):
        self.stop.set()
        if self.thread:self.thread.join(timeout=3)
        else:self.guard.close()
