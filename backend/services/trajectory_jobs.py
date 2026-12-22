"""Local-only background extension using the original pinned Scanpy image."""
import hashlib
import json
import threading
import re
import shutil
from pathlib import Path
from uuid import uuid4
import pandas as pd
import numpy as np
from backend.services import dynamic_executor as ex
from backend.services import single_cell_results as sc
from backend.services.dataset_inspector import regular
from backend.services.execution_state import write_json
from backend.services.dependency_manager import inspect_image
from backend.services.stage_validation import validate_output

FILES={'pseudotime.tsv','trajectory_clusters.tsv','paga_edges.tsv','pseudotime.png','paga.png','trajectory_methods.json'}
ACTIVE=set()
LIMIT=64*1024*1024

def base_for(root,create=False):
    if not sc.safe_directory(root):raise ValueError('Unsafe run directory')
    p=root/'trajectory_v211'
    if p.is_symlink() or (p.exists() and not sc.safe_directory(p)):raise ValueError('Unsafe trajectory directory')
    if create:p.mkdir(exist_ok=True)
    return p

def status(root):
    p=base_for(root)/'state.json'
    if not p.exists():return {'status':'not_started','files':[]}
    if not regular(p) or p.stat().st_size>65536:raise ValueError('Unsafe trajectory state')
    s=json.loads(p.read_text(encoding='utf-8'))
    if s.get('status') in ('queued','running') and root.name not in ACTIVE:
        s=dict(s,status='interrupted',error='Backend restarted; start a new trajectory job.')
    return s

def product(root,state,name):
    if name not in FILES or state.get('status')!='completed' or name not in state.get('files',[]):return None
    jid=state.get('job_id','')
    if not re.fullmatch('[a-f0-9]{32}',jid):return None
    base=base_for(root);folder=base/jid/'output'
    if not all(sc.safe_directory(p) for p in (base,base/jid,folder)):return None
    p=folder/name
    if not p.is_file() or not regular(p) or not p.resolve().is_relative_to(root.resolve()) or not 0<p.stat().st_size<=LIMIT:return None
    return p

def prior(root,stage,name):
    path=root/'previous'/stage/name
    if not all(sc.safe_directory(p) for p in (root,root/'previous',path.parent)) or not path.is_file() or not regular(path) or not 0<path.stat().st_size<=LIMIT:
        raise ValueError('Missing or unsafe prior artifact: '+name)
    return path

def start(root,state,root_cell,reason,confirmed):
    if not sc.is_reviewed(state):raise ValueError('Requires completed reviewed single-cell run')
    if not confirmed or not isinstance(reason,str) or not reason.strip() or len(reason)>2000:
        raise ValueError('Explicitly select a root and document biological evidence or exploratory rationale')
    if not isinstance(root_cell,str) or not 0<len(root_cell)<=512:raise ValueError('Invalid root cell')
    if not ex.LOCK.acquire(blocking=False):raise RuntimeError('Another local execution is active')
    handed=False
    try:
        h5=prior(root,'cluster','analyzed.h5ad')
        report=prior(root,'report','cluster_assignments.tsv')
        report_bytes=report.read_bytes()
        cells=sc.read_tsv(report_bytes)
        if not {'cell_id','cluster','umap1','umap2'}.issubset(cells) or cells.cell_id.duplicated().any() or not 5<=len(cells)<=20000 or not 2<=cells.cluster.nunique()<=100:
            raise ValueError('Invalid or oversized cluster assignments')
        row=cells.loc[cells.cell_id==root_cell]
        if len(row)!=1:raise ValueError('Select an existing exact cell ID')
        image=sc.locate_image(state)
        cfg={'root_cell_id':root_cell,'root_cluster':row.iloc[0].cluster,'root_rationale':reason.strip(),
             'assignments_sha256':hashlib.sha256(report_bytes).hexdigest(),'input_h5ad_sha256':hashlib.sha256(h5.read_bytes()).hexdigest()}
        base=base_for(root,True);jid=uuid4().hex;job=base/jid;job.mkdir()
        for n in ('inputs','script','output'):(job/n).mkdir()
        (job/'output').chmod(0o777)
        write_json(job/'inputs'/'config.json',cfg)
        for n in ('trajectory_script.py','trajectory_math.py'):shutil.copyfile(Path(__file__).with_name(n),job/'script'/n)
        result={'status':'queued','job_id':jid,'image_id':image,'configuration':cfg,'files':[]}
        write_json(base/'state.json',result)
        ACTIVE.add(root.name)
        try:
            threading.Thread(target=worker,args=(root,job,result),daemon=True).start();handed=True
        except Exception:
            ACTIVE.discard(root.name);raise
        return result.copy()
    finally:
        if not handed:ex.LOCK.release()

def audit(root,output,cfg):
    original=prior(root,'report','cluster_assignments.tsv').read_bytes()
    if hashlib.sha256(original).hexdigest()!=cfg['assignments_sha256']:raise ValueError('Original assignments changed')
    if hashlib.sha256(prior(root,'cluster','analyzed.h5ad').read_bytes()).hexdigest()!=cfg['input_h5ad_sha256']:raise ValueError('Original H5AD changed')
    report=sc.read_tsv(original).set_index('cell_id')
    p=sc.read_tsv((output/'pseudotime.tsv').read_bytes())
    if p.cell_id.duplicated().any() or set(p.cell_id)!=set(report.index):raise ValueError('Trajectory IDs mismatch')
    q=p.set_index('cell_id').loc[report.index]
    if not q.cluster.equals(report.cluster) or not np.allclose(q[['umap1','umap2']].astype(float),report[['umap1','umap2']].astype(float),atol=1e-6):raise ValueError('Trajectory clusters or coordinates mismatch')
    if not q.reachable.isin(['True','False']).all() or not q.is_root.isin(['True','False']).all():raise ValueError('Invalid reachability flags')
    reachable=q.reachable.eq('True');root_flag=q.is_root.eq('True')
    if root_flag.sum()!=1 or not root_flag.loc[cfg['root_cell_id']] or not reachable.loc[cfg['root_cell_id']]:raise ValueError('Incorrect root')
    if not reachable.equals(q.component_id.eq(q.loc[cfg['root_cell_id'],'component_id'])):raise ValueError('Reachability inconsistent with connected-component labels')
    values=pd.to_numeric(q.loc[reachable,'pseudotime'],errors='raise')
    if not np.isfinite(values).all() or not values.between(0,1).all() or not np.isclose(values.loc[cfg['root_cell_id']],0) or not q.loc[~reachable,'pseudotime'].eq('').all():raise ValueError('Invalid pseudotime values')
    s=sc.read_tsv((output/'trajectory_clusters.tsv').read_bytes())
    e=sc.read_tsv((output/'paga_edges.tsv').read_bytes())
    if s.cluster.duplicated().any() or dict(zip(s.cluster,s.n_cells.astype(int)))!=dict(q.cluster.value_counts()) or dict(zip(s.cluster,s.reachable_cells.astype(int)))!=dict(reachable.groupby(q.cluster).sum()):raise ValueError('Cluster summaries mismatch')
    groups=set(q.cluster);pairs=set()
    for r in e.itertuples(index=False):
        pair=frozenset((r.source_cluster,r.target_cluster))
        if len(pair)!=2 or not pair.issubset(groups) or pair in pairs or not 0<float(r.connectivity)<=1:raise ValueError('Invalid PAGA edge')
        pairs.add(pair)
    return {'status':'passed','cells':len(q),'reachable_cells':int(reachable.sum()),'paga_edges':len(e),'note':'Structural and numerical contract checks, not independent scientific validation.'}

def worker(root,job,result):
    path=job.parent/'state.json'
    try:
        result.update(status='running');write_json(path,result)
        image=result['image_id'];record=inspect_image(image)
        if not record or record.get('id')!=image:raise ValueError('Recorded single-cell dependency image missing')
        rc,tail=ex.docker_execute(job/'inputs',root/'previous',job/'script'/'trajectory_script.py',job/'output',job/'execution.log',image=image)
        if rc:raise ValueError(f'Trajectory exit {rc}: {tail[-1800:]}')
        files={a['name'] for a in ex.artifacts(job/'output')}
        if not FILES.issubset(files):raise ValueError('Missing trajectory artifacts')
        validate_output(job/'output','report',False)
        checks=audit(root,job/'output',result['configuration'])
        result.update(status='completed',files=sorted(FILES),numerical_checks=checks)
    except Exception as exc:
        result.update(status='failed',error=str(exc)[:2000],files=[])
    finally:
        try:write_json(path,result)
        finally:ACTIVE.discard(root.name);ex.LOCK.release()
