"""Read-only dashboard validation and explicitly requested marker extension."""
import io
import json
import re
import threading
from pathlib import Path
from uuid import uuid4
import numpy as np
import pandas as pd
from backend.services import dynamic_executor as ex
from backend.services.dataset_inspector import regular
from backend.services.execution_state import write_json
from backend.services.reviewed_single_cell import requested, STAGES
from backend.services.dependency_manager import inspect_image
from backend.services.stage_validation import validate_output

SC_PRODUCTS={'cell_qc.tsv':'preprocess','qc_summary.json':'preprocess',
             'cluster_assignments.tsv':'report','cluster_sizes.tsv':'report','umap.png':'report',
             'methods.txt':'report','analyzed.h5ad':'cluster'}
MARKER_FILES={'markers.tsv','marker_heatmap.png','marker_cluster_means.tsv','marker_methods.txt'}
ACTIVE=set()

def is_reviewed(state):
    if not requested(state.get('objective','')): return False
    passed={s.get('stage') for s in state.get('steps',[]) if s.get('status')=='passed_execution' and s.get('generator')=='deterministic'}
    return set(dict(STAGES)).issubset(passed)

def read_tsv(data):
    return pd.read_csv(io.BytesIO(data),sep='\t',dtype=str,keep_default_na=False)

def dashboard_tables(files):
    cells=read_tsv(files['cluster_assignments.tsv'])
    sizes=read_tsv(files['cluster_sizes.tsv'])
    qc=read_tsv(files['cell_qc.tsv'])
    info=json.loads(files['qc_summary.json'])
    if not {'cell_id','cluster','umap1','umap2'}.issubset(cells) or not {'cluster','n_cells'}.issubset(sizes) or not {'cell_id','total_counts','n_genes_by_counts','pct_ercc','retained'}.issubset(qc):
        raise ValueError('Missing required single-cell table columns')
    if cells.empty or qc.empty or sizes.empty: raise ValueError('Empty single-cell result table')
    for table,col in ((cells,'cell_id'),(qc,'cell_id'),(sizes,'cluster')):
        if table[col].str.strip().eq('').any() or table[col].duplicated().any(): raise ValueError('Blank or duplicate identifier: '+col)
    if cells.cluster.str.strip().eq('').any(): raise ValueError('Blank cluster label')
    for table,cols in ((cells,['umap1','umap2']),(sizes,['n_cells']),(qc,['total_counts','n_genes_by_counts','pct_ercc'])):
        for col in cols:
            table[col]=pd.to_numeric(table[col],errors='raise')
            if not np.isfinite(table[col]).all(): raise ValueError('Nonfinite value: '+col)
    for table,col in ((sizes,'n_cells'),(qc,'total_counts'),(qc,'n_genes_by_counts')):
        if (table[col]<0).any() or (table[col]%1!=0).any(): raise ValueError('Invalid count: '+col)
    if not qc.pct_ercc.between(0,100).all(): raise ValueError('Invalid ERCC percentage')
    retained=qc.retained.str.lower()
    if not retained.isin(['true','false']).all(): raise ValueError('Invalid QC retention flag')
    qc['retained']=retained.eq('true')
    checks={
        'QC retained IDs equal clustering IDs':set(qc.loc[qc.retained,'cell_id'])==set(cells.cell_id),
        'Cluster sizes agree with assignments':dict(cells.cluster.value_counts())==dict(zip(sizes.cluster,sizes.n_cells)),
        'Source cell count agrees with QC':info.get('source_cells')==len(qc),
        'Retained cell count agrees with assignments':info.get('retained_cells')==len(cells),
    }
    joined=cells.merge(qc,on='cell_id',how='left',validate='one_to_one')
    return cells,sizes,qc,info,checks,joined

def safe_directory(path):
    return path.is_dir() and not path.is_symlink() and not getattr(path.lstat(),'st_file_attributes',0)&0x400

def extension_root(root,create=False):
    base=root/'markers_v28'
    if not safe_directory(root): raise ValueError('Unsafe run directory')
    if create and not base.exists(): base.mkdir()
    if base.exists() and not safe_directory(base): raise ValueError('Unsafe marker directory')
    if base.is_symlink(): raise ValueError('Unsafe marker directory')
    return base

def marker_status(root):
    base=extension_root(root)
    p=base/'state.json'
    if not p.exists(): return {'status':'not_started','files':[]}
    if not regular(p) or p.stat().st_size>64*1024: raise ValueError('Unsafe marker state')
    state=json.loads(p.read_text(encoding='utf-8'))
    if state.get('status') in ('queued','running') and root.name not in ACTIVE:
        state=dict(state,status='interrupted',error='Backend restarted; start marker analysis again.')
    return state

def marker_product(root,state,name):
    if name not in MARKER_FILES or state.get('status')!='completed' or name not in state.get('files',[]): return None
    job=state.get('job_id','')
    if not re.fullmatch(r'[0-9a-f]{32}',job): return None
    base=extension_root(root)
    folder=base/job/'output'
    if not all(safe_directory(p) for p in (base,base/job,folder)): return None
    p=folder/name
    if not p.is_file() or not regular(p) or not p.resolve().is_relative_to(root.resolve()) or not 0<p.stat().st_size<=64*1024*1024: return None
    return p

def locate_image(state):
    # Reuse only the image pinned to the successful trusted cluster step.
    image=next((s.get('image_id') for s in state.get('steps',[]) if s.get('stage')=='cluster' and s.get('status')=='passed_execution'),None)
    if not isinstance(image,str) or not re.fullmatch(r'sha256:[a-f0-9]{64}',image): raise ValueError('No recorded cluster-stage image ID')
    if not any(d.get('image_id')==image and 'single_cell' in d.get('profiles',[]) for d in state.get('dependency_environments',[])):
        raise ValueError('No matching approved single-cell image recorded')
    return image

def start_markers(root,state):
    if not is_reviewed(state): raise ValueError('Requires a completed reviewed single-cell run')
    # Verify exact immutable prior H5AD path; no arbitrary input path.
    for path in (root,root/'previous',root/'previous'/'cluster'):
        if not safe_directory(path): raise ValueError('Unsafe cluster path')
    h5=root/'previous'/'cluster'/'analyzed.h5ad'
    if not h5.is_file() or not regular(h5) or not 0<h5.stat().st_size<=64*1024*1024: raise ValueError('Missing or oversized analyzed.h5ad')
    image=locate_image(state)
    if not ex.LOCK.acquire(blocking=False): raise RuntimeError('Another local execution is active')
    handed_off=False
    try:
        old=marker_status(root)
        if old.get('status')=='completed': return old
        base=extension_root(root,True)
        jid=uuid4().hex
        job=base/jid; job.mkdir()
        for n in ('script','output','empty'): (job/n).mkdir()
        (job/'output').chmod(0o777)
        (job/'script'/'markers.py').write_text(Path(__file__).with_name('single_cell_marker_script.py').read_text(encoding='utf-8'),encoding='utf-8')
        result={'status':'queued','job_id':jid,'image_id':image,'files':[]}
        write_json(base/'state.json',result)
        ACTIVE.add(root.name)
        try:
            threading.Thread(target=worker,args=(root,job,result),daemon=True).start()
            handed_off=True
        except Exception:
            ACTIVE.discard(root.name); raise
        return result.copy()
    finally:
        if not handed_off: ex.LOCK.release()

def worker(root,job,result):
    path=job.parent/'state.json'
    try:
        result.update(status='running'); write_json(path,result)
        record=inspect_image(result['image_id'])
        if not record or record.get('id')!=result['image_id']: raise ValueError('Recorded dependency image missing; rerun reviewed clustering with Single-cell approved')
        rc,tail=ex.docker_execute(job/'empty',root/'previous',job/'script'/'markers.py',job/'output',job/'execution.log',image=result['image_id'])
        if rc: raise ValueError(f'Marker execution exit {rc}: {tail[-1800:]}')
        files={a['name'] for a in ex.artifacts(job/'output')}
        if not MARKER_FILES.issubset(files): raise ValueError('Missing marker artifacts')
        validate_output(job/'output','report',False)
        result.update(status='completed',files=sorted(MARKER_FILES))
    except Exception as e:
        result.update(status='failed',error=str(e)[:2000],files=[])
    finally:
        try: write_json(path,result)
        finally: ACTIVE.discard(root.name); ex.LOCK.release()
