"""Explicit local jobs; trusted references are staged separately from the prior run."""
import hashlib
import json
import threading
import re
import shutil
from pathlib import Path
from uuid import uuid4
from backend.services import dynamic_executor as ex
from backend.services import single_cell_results as sc
from backend.services.dataset_inspector import regular
from backend.services.execution_state import write_json
from backend.services.dependency_manager import DependencyManager,inspect_image
from backend.services.stage_validation import validate_output
from backend.services.network_enrichment_math import parse_tf,parse_gmt

FILES={'grn':{'grn_edges.tsv','grn_tf_coverage.tsv','grn_target_coverage.tsv','grn_summary.png','grn_methods.json'},
       'enrichment':{'enrichment.tsv','enrichment_query.tsv','enrichment.png','enrichment_methods.json'}}
ACTIVE=set()

def base_for(root,kind,create=False):
    if kind not in FILES or not sc.safe_directory(root): raise ValueError('Invalid extension or run directory')
    base=root/(kind+'_v29')
    if base.is_symlink() or (base.exists() and not sc.safe_directory(base)): raise ValueError('Unsafe extension directory')
    if create and not base.exists():base.mkdir()
    return base

def status(root,kind):
    base=base_for(root,kind);p=base/'state.json'
    if not p.exists():return {'status':'not_started','files':[]}
    if not regular(p) or p.stat().st_size>1024*1024:raise ValueError('Invalid extension state')
    s=json.loads(p.read_text(encoding='utf-8'))
    if s.get('status') in ('queued','preparing_dependencies','running') and (root.name,kind) not in ACTIVE:
        s=dict(s,status='interrupted',error='Backend restarted; start a new extension job.')
    return s

def product(root,kind,state,name):
    if kind not in FILES or name not in FILES[kind] or state.get('status')!='completed' or name not in state.get('files',[]):return None
    jid=state.get('job_id','')
    if not re.fullmatch(r'[0-9a-f]{32}',jid):return None
    base=base_for(root,kind);folder=base/jid/'output'
    if not all(sc.safe_directory(p) for p in (base,base/jid,folder)):return None
    p=folder/name
    if not p.is_file() or not regular(p) or not p.resolve().is_relative_to(root.resolve()) or not 0<p.stat().st_size<=64*1024*1024:return None
    return p

def config_for(kind,text,source,reviewed,approve,tf_limit,target_limit,cluster,top_markers):
    if kind not in FILES:raise ValueError('Unknown extension')
    if not reviewed or not source.strip() or len(source)>500:raise ValueError('Confirm organism, identifier namespace and reference provenance')
    if not text.strip() or len(text.encode('utf-8'))>4*1024*1024:raise ValueError('Reference must be nonempty and at most 4 MiB')
    cfg={'kind':kind,'source':source.strip(),'reference_sha256':hashlib.sha256(text.encode('utf-8')).hexdigest()}
    if kind=='grn':
        if not approve:raise ValueError('Approve optional single-cell + GRN dependency preparation')
        if tf_limit not in (20,50,100) or target_limit not in (10,20,50):raise ValueError('Invalid pilot limits')
        parse_tf(text)
        cfg.update(tf_limit=tf_limit,target_limit=target_limit)
    else:
        parse_gmt(text)
        if not cluster or len(cluster)>100 or top_markers not in (20,50,100):raise ValueError('Select cluster and ranked marker limit')
        cfg.update(cluster=cluster,top_markers=top_markers)
    return cfg

def start(root,state,kind,text,source,reviewed,approve=False,tf_limit=20,target_limit=10,cluster='',top_markers=50):
    if not sc.is_reviewed(state):raise ValueError('Requires a completed reviewed single-cell run')
    cfg=config_for(kind,text,source,reviewed,approve,tf_limit,target_limit,cluster,top_markers)
    for p in (root,root/'previous',root/'previous'/'cluster'):
        if not sc.safe_directory(p):raise ValueError('Unsafe cluster path')
    h5=root/'previous'/'cluster'/'analyzed.h5ad'
    if not h5.is_file() or not regular(h5) or not 0<h5.stat().st_size<=64*1024*1024:raise ValueError('Missing or oversized analyzed.h5ad')
    image=sc.locate_image(state)
    if not ex.LOCK.acquire(blocking=False):raise RuntimeError('Another local execution is active')
    handed_off=False
    try:
        marker=None
        if kind=='enrichment':
            m=sc.marker_status(root); marker=sc.marker_product(root,m,'markers.tsv')
            if marker is None:raise ValueError('Complete v2.8 marker analysis first')
            # Validate cluster before spending compute; preserve exact string identifiers.
            import pandas as pd
            table=pd.read_csv(marker,sep='\t',dtype={'cluster':str},usecols=['cluster'])
            if cluster not in set(table.cluster):raise ValueError('Selected cluster not in completed marker results')
            cfg['marker_job_id']=m['job_id']
        base=base_for(root,kind,True)
        jid=uuid4().hex;job=base/jid;job.mkdir()
        for n in ('script','output','inputs'): (job/n).mkdir()
        (job/'output').chmod(0o777)
        (job/'inputs'/'reference.txt').write_bytes(text.encode('utf-8'))
        write_json(job/'inputs'/'config.json',cfg)
        if marker is not None:shutil.copyfile(marker,job/'inputs'/'markers.tsv')
        for n in ('network_enrichment_script.py','network_enrichment_math.py'):
            shutil.copyfile(Path(__file__).with_name(n),job/'script'/n)
        result={'status':'queued','job_id':jid,'kind':kind,'files':[],'configuration':cfg,'image_id':image}
        write_json(base/'state.json',result)
        ACTIVE.add((root.name,kind))
        try:
            threading.Thread(target=worker,args=(root,job,result),daemon=True).start()
            handed_off=True
        except Exception:
            ACTIVE.discard((root.name,kind));raise
        return result.copy()
    finally:
        if not handed_off:ex.LOCK.release()

def worker(root,job,result):
    path=job.parent/'state.json';kind=result['kind']
    try:
        if kind=='grn':
            result.update(status='preparing_dependencies');write_json(path,result)
            base_id=ex.preflight()
            def notify(profiles):
                result['dependency_profiles']=profiles;write_json(path,result)
            dm=DependencyManager(ex.IMAGE,base_id,['single_cell','grn'],job)
            image=dm.ensure({'single_cell','grn'},notify)
            result.update(image_id=image,dependency_environments=dm.records)
        else:
            image=result['image_id']
            record=inspect_image(image)
            if not record or record.get('id')!=image:raise ValueError('Recorded single-cell image missing; rerun reviewed clustering')
        result.update(status='running');write_json(path,result)
        rc,tail=ex.docker_execute(job/'inputs',root/'previous',job/'script'/'network_enrichment_script.py',job/'output',job/'execution.log',image=image)
        if rc:raise ValueError(f'Extension exit {rc}: {tail[-1800:]}')
        files={a['name'] for a in ex.artifacts(job/'output')}
        if not FILES[kind].issubset(files):raise ValueError('Missing expected extension artifacts')
        validate_output(job/'output','report',False)
        result.update(status='completed',files=sorted(FILES[kind]))
    except Exception as exc:
        result.update(status='failed',error=str(exc)[:2000],files=[])
    finally:
        try:write_json(path,result)
        finally:ACTIVE.discard((root.name,kind));ex.LOCK.release()
