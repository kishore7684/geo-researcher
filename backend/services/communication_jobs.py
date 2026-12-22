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
from backend.services.communication_math import parse_reference

FILES={'interactions.tsv','communication_counts.tsv','reference_coverage.tsv','arm_expression.tsv','communication.png','communication_methods.json'}
ACTIVE=set()
LIMIT=64*1024*1024

def base_for(root,create=False):
    if not sc.safe_directory(root):raise ValueError('Unsafe run directory')
    p=root/'communication_v212'
    if p.is_symlink() or (p.exists() and not sc.safe_directory(p)):raise ValueError('Unsafe communication directory')
    if create:p.mkdir(exist_ok=True)
    return p

def status(root):
    p=base_for(root)/'state.json'
    if not p.exists():return {'status':'not_started','files':[]}
    if not regular(p) or p.stat().st_size>65536:raise ValueError('Unsafe communication state')
    s=json.loads(p.read_text(encoding='utf-8'))
    if s.get('status') in ('queued','running') and root.name not in ACTIVE:
        s=dict(s,status='interrupted',error='Backend restarted; start a new communication job.')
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

def worker(root,job,result):
    path=job.parent/'state.json'
    try:
        result.update(status='running');write_json(path,result)
        image=result['image_id'];record=inspect_image(image)
        if not record or record.get('id')!=image:raise ValueError('Recorded single-cell dependency image missing')
        rc,tail=ex.docker_execute(job/'inputs',root/'previous',job/'script'/'communication_script.py',job/'output',job/'execution.log',image=image)
        if rc:raise ValueError(f'Communication exit {rc}: {tail[-1800:]}')
        files={a['name'] for a in ex.artifacts(job/'output')}
        if not FILES.issubset(files):raise ValueError('Missing communication artifacts')
        validate_output(job/'output','report',False)
        checks=audit(root,job,result['configuration'])
        result.update(status='completed',files=sorted(FILES),numerical_checks=checks)
    except Exception as exc:
        result.update(status='failed',error=str(exc)[:2000],files=[])
    finally:
        try:write_json(path,result)
        finally:ACTIVE.discard(root.name);ex.LOCK.release()

def start(root,state,reference,source,confirmed,senders,receivers,threshold,include_self):
    if not sc.is_reviewed(state):raise ValueError('Requires completed reviewed single-cell run')
    if not confirmed or not source.strip() or len(source)>1000:raise ValueError('Review species, tissue, identifier namespace and interaction reference provenance')
    refs=parse_reference(reference)
    if threshold not in (.1,.25,.5):raise ValueError('Invalid detection threshold')
    if not all(1<=len(v)<=20 and len(set(v))==len(v) for v in (senders,receivers)):raise ValueError('Select 1–20 unique groups per role')
    combos={(a,b) for a in senders for b in receivers if include_self or a!=b}
    if not combos or len(combos)*len(refs)>50000:raise ValueError('Select up to 50,000 interaction evaluations and at least one cluster pair')
    if not ex.LOCK.acquire(blocking=False):raise RuntimeError('Another local execution is active')
    handed=False
    try:
        h5=prior(root,'cluster','analyzed.h5ad');report=prior(root,'report','cluster_assignments.tsv')
        raw=report.read_bytes();cells=sc.read_tsv(raw)
        if not {'cell_id','cluster'}.issubset(cells) or cells.cell_id.duplicated().any() or not 5<=len(cells)<=20000:raise ValueError('Invalid or oversized assignments')
        sizes=cells.cluster.value_counts()
        if any(sizes.get(g,0)<5 for g in set(senders+receivers)):raise ValueError('Each selected cluster must have at least 5 cells')
        image=sc.locate_image(state)
        cfg={'source':source.strip(),'senders':senders,'receivers':receivers,'threshold':threshold,'include_self':include_self,
             'reference_sha256':hashlib.sha256(reference.encode('utf-8')).hexdigest(),
             'assignments_sha256':hashlib.sha256(raw).hexdigest(),'input_h5ad_sha256':hashlib.sha256(h5.read_bytes()).hexdigest()}
        base=base_for(root,True);jid=uuid4().hex;job=base/jid;job.mkdir()
        for n in ('inputs','script','output'):(job/n).mkdir()
        (job/'output').chmod(0o777)
        write_json(job/'inputs'/'config.json',cfg);(job/'inputs'/'reference.tsv').write_bytes(reference.encode('utf-8'))
        for n in ('communication_script.py','communication_math.py'):shutil.copyfile(Path(__file__).with_name(n),job/'script'/n)
        result={'status':'queued','job_id':jid,'image_id':image,'configuration':cfg,'files':[]}
        write_json(base/'state.json',result);ACTIVE.add(root.name)
        try:
            threading.Thread(target=worker,args=(root,job,result),daemon=True).start();handed=True
        except Exception:
            ACTIVE.discard(root.name);raise
        return result.copy()
    finally:
        if not handed:ex.LOCK.release()

def audit(root,job,cfg):
    raw=prior(root,'report','cluster_assignments.tsv').read_bytes()
    if hashlib.sha256(raw).hexdigest()!=cfg['assignments_sha256'] or hashlib.sha256(prior(root,'cluster','analyzed.h5ad').read_bytes()).hexdigest()!=cfg['input_h5ad_sha256']:
        raise ValueError('Original files changed')
    ref=(job/'inputs'/'reference.tsv').read_bytes()
    if hashlib.sha256(ref).hexdigest()!=cfg['reference_sha256']:raise ValueError('Reference changed')
    refs={i:('|'.join(l),'|'.join(r)) for i,l,r in parse_reference(ref.decode('utf-8'))}
    sizes=sc.read_tsv(raw).cluster.value_counts().to_dict()
    out=job/'output'
    def t(n):return sc.read_tsv((out/n).read_bytes())
    cov=t('reference_coverage.tsv');arms=t('arm_expression.tsv');e=t('interactions.tsv');counts=t('communication_counts.tsv')
    if cov.interaction_id.duplicated().any() or dict(zip(cov.interaction_id,zip(cov.ligand,cov.receptor)))!=refs or not cov.mapped.isin(['True','False']).all() or not cov.mapped.eq('True').equals(cov.missing_genes.eq('')):raise ValueError('Reference coverage mismatch')
    mapped=set(cov.loc[cov.mapped=='True','interaction_id'])
    expected_arms={arm for i in mapped for arm in refs[i]}
    groups=set(cfg['senders']+cfg['receivers'])
    if arms.duplicated(['arm','cluster']).any() or set(zip(arms.arm,arms.cluster))!={(a,g) for a in expected_arms for g in groups}:raise ValueError('Arm evidence mismatch')
    lookup={}
    for r in arms.itertuples(index=False):
        n=int(r.n_cells);det=int(r.detected_cells);f=float(r.detected_fraction);mean=float(r.mean_normalized_abundance)
        if n!=sizes[r.cluster] or not 0<=det<=n or not np.isclose(f,det/n) or not 0<=mean<=10000+1e-3 or (det==0)!=(mean==0):raise ValueError('Invalid expression evidence')
        lookup[(r.arm,r.cluster)]=(mean,f)
    pairs={(a,b) for a in cfg['senders'] for b in cfg['receivers'] if cfg['include_self'] or a!=b}
    expected={}
    for s,r in pairs:
        for i in mapped:
            l,rec=refs[i];ml,fl=lookup[l,s];mr,fr=lookup[rec,r]
            if fl>=cfg['threshold'] and fr>=cfg['threshold']:expected[s,r,i]=(ml,mr,fl,fr,np.sqrt(ml*mr))
    if e.duplicated(['sender','receiver','interaction_id']).any() or set(zip(e.sender,e.receiver,e.interaction_id))!=set(expected):raise ValueError('Candidate set mismatch')
    for r in e.itertuples(index=False):
        if (r.ligand,r.receptor)!=refs[r.interaction_id] or not np.allclose([float(r.ligand_mean),float(r.receptor_mean),float(r.ligand_fraction),float(r.receptor_fraction),float(r.support_score)],expected[r.sender,r.receiver,r.interaction_id]):raise ValueError('Candidate score mismatch')
    if counts.duplicated(['sender','receiver']).any() or set(zip(counts.sender,counts.receiver))!=pairs:raise ValueError('Cluster pair mismatch')
    actual=e.groupby(['sender','receiver']).size().to_dict()
    for r in counts.itertuples(index=False):
        if int(r.mapped_interactions)!=len(mapped) or int(r.candidate_count)!=actual.get((r.sender,r.receiver),0):raise ValueError('Candidate summary mismatch')
    return {'status':'passed','mapped_interactions':len(mapped),'candidate_rows':len(e),'note':'Internal consistency checks; no independent biological validation.'}
