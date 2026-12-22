"""Independent reviewed methylation workflow; shared offline execution sandbox."""
import hashlib
import json
import re
import shutil
import threading
from pathlib import Path
from uuid import uuid4
import numpy as np
import pandas as pd
from backend.services import dynamic_executor as ex
from backend.services import single_cell_results as sc
from backend.services.dataset_inspector import regular
from backend.services.execution_state import write_json
from backend.services.stage_validation import validate_output
from backend.services.methylation_input import SUFFIXES,inspect,contrast

ROOT=ex.PROJECT/'data'/'methylation_runs_v213'
ACTIVE=set()
FILES={'qc.json':'preprocess','sample_metadata.tsv':'preprocess','differential_methylation.tsv.gz':'analysis','pca_scores.tsv':'analysis','volcano.png':'analysis','pca.png':'analysis','heatmap.png':'analysis','methods.txt':'analysis','session_info.txt':'analysis'}

def pick(accession,directory,matrix,meta):
    source=ex.resolve_source(accession,directory)
    def get(name,maxsize):
        if not isinstance(name,str) or not name or '/' in name or '\\' in name or name in ('.','..'):raise ValueError('Use exact local file basename')
        p=source/name
        if not p.is_file() or not regular(p) or not 0<p.stat().st_size<=maxsize:raise ValueError('File missing, unsafe or oversized: '+name)
        return p
    if not matrix.lower().endswith(SUFFIXES) or not meta.lower().endswith('.tsv') or matrix==meta:raise ValueError('Choose processed beta TSV/CSV (gzip accepted) and a separate metadata TSV')
    return get(matrix,256*1024*1024),get(meta,1024*1024)

def preview(accession,directory,matrix,meta):
    p,m=pick(accession,directory,matrix,meta)
    return inspect(p,m)

def path_for(rid):
    if not re.fullmatch('[a-f0-9]{32}',rid):raise ValueError('Invalid methylation run ID')
    root=ROOT/rid
    if not sc.safe_directory(ROOT) or not sc.safe_directory(root):raise FileNotFoundError('Methylation run missing')
    return root

def status(rid):
    p=path_for(rid)/'state.json'
    if not p.is_file() or not regular(p) or p.stat().st_size>65536:raise ValueError('Invalid run state')
    s=json.loads(p.read_text(encoding='utf-8'))
    if s.get('status') in ('queued','running') and rid not in ACTIVE:s=dict(s,status='interrupted',error='Backend restarted; start a new run.')
    return s

def product(rid,name):
    root=path_for(rid);s=status(rid)
    if s.get('status')!='completed' or name not in FILES or name not in s.get('files',[]):return None
    p=root/'previous'/FILES[name]/name
    if not all(sc.safe_directory(x) for x in (root/'previous',p.parent)) or not p.is_file() or not regular(p) or not p.resolve().is_relative_to(root.resolve()) or not 0<p.stat().st_size<=64*1024*1024:return None
    return p

def digest(p):
    h=hashlib.sha256()
    with p.open('rb') as f:
        for block in iter(lambda:f.read(1024*1024),b''):h.update(block)
    return h.hexdigest()

def start(accession,directory,matrix,meta,treatment,control,provenance,confirmed):
    if not confirmed or not provenance.strip() or len(provenance)>2000:raise ValueError('Confirm upstream processed beta provenance, biological independence, platform and no unmodeled design requirement')
    p,m=pick(accession,directory,matrix,meta);info=inspect(p,m);contrast(info['metadata'],treatment,control)
    if not ex.LOCK.acquire(blocking=False):raise RuntimeError('Another local execution is active')
    handed=False
    try:
        if ROOT.is_symlink() or (ROOT.exists() and not sc.safe_directory(ROOT)):raise ValueError('Unsafe methylation run root')
        ROOT.mkdir(exist_ok=True,parents=True)
        rid=uuid4().hex;root=ROOT/rid;root.mkdir()
        for n in ('inputs','previous','scripts'):(root/n).mkdir()
        suffix='.csv' if p.name.lower().endswith(('.csv','.csv.gz')) else '.tsv'
        target='matrix'+suffix+('.gz' if p.name.lower().endswith('.gz') else '')
        shutil.copyfile(p,root/'inputs'/target);shutil.copyfile(m,root/'inputs'/'sample_metadata.tsv')
        cfg={'matrix_name':target,'original_matrix_name':p.name,'original_metadata_name':m.name,'accession':accession,
             'treatment':treatment,'control':control,'provenance':provenance.strip(),
             'matrix_sha256':digest(root/'inputs'/target),'metadata_sha256':digest(root/'inputs'/'sample_metadata.tsv')}
        write_json(root/'inputs'/'config.json',cfg)
        pd.DataFrame([{'treatment':treatment,'control':control}]).to_csv(root/'inputs'/'contrast.tsv',sep='\t',index=False)
        for n in ('methylation_input.py','methylation_limma.R'):shutil.copyfile(Path(__file__).with_name(n),root/'scripts'/n)
        s={'run_id':rid,'status':'queued','stage':'queued','configuration':cfg,'files':[],'steps':[]}
        write_json(root/'state.json',s);ACTIVE.add(rid)
        try:
            threading.Thread(target=worker,args=(root,s),daemon=True).start();handed=True
        except Exception:
            ACTIVE.discard(rid);raise
        return s.copy()
    finally:
        if not handed:ex.LOCK.release()

def audit(root):
    pre=root/'previous'/'preprocess';out=root/'previous'/'analysis'
    qc=json.loads((pre/'qc.json').read_text());meta=pd.read_csv(pre/'sample_metadata.tsv',sep='\t',dtype=str,keep_default_na=False)
    result=pd.read_csv(out/'differential_methylation.tsv.gz',sep='\t',dtype={'probe_id':str},keep_default_na=False).set_index('probe_id')
    if not result.index.is_unique or len(result)!=qc['retained_probes']:raise ValueError('Unexpected result probe count')
    nums=result[['mean_beta_control','mean_beta_treatment','delta_beta','delta_M','moderated_t','p_value','p_adjusted']].astype(float)
    if not np.isfinite(nums).all().all() or not nums.mean_beta_control.between(0,1).all() or not nums.mean_beta_treatment.between(0,1).all() or not nums.p_value.between(0,1).all() or not nums.p_adjusted.between(0,1).all():raise ValueError('Invalid result values')
    p=nums.p_value.to_numpy();order=np.argsort(p);ranked=p[order]*len(p)/np.arange(1,len(p)+1);bh=np.empty(len(p));bh[order]=np.minimum(1,np.minimum.accumulate(ranked[::-1])[::-1])
    if not np.allclose(bh,nums.p_adjusted,rtol=1e-7,atol=1e-12):raise ValueError('BH adjustment mismatch')
    seen=set();ctrl=meta.loc[meta.condition==qc['control'],'sample_id'].tolist();trt=meta.loc[meta.condition==qc['treatment'],'sample_id'].tolist()
    for part in pd.read_csv(pre/'beta.tsv.gz',sep='\t',dtype={'probe_id':str},chunksize=5000):
        ids=part.probe_id.tolist()
        if len(set(ids))!=len(ids) or seen.intersection(ids) or not set(ids).issubset(result.index):raise ValueError('Probe alignment mismatch')
        seen.update(ids)
        b1=part[ctrl].to_numpy();b2=part[trt].to_numpy();a=b1.mean(axis=1);b=b2.mean(axis=1)
        m=lambda x:np.log2(np.clip(x,1e-6,1-1e-6)/(1-np.clip(x,1e-6,1-1e-6)))
        expected=np.column_stack([a,b,b-a,m(b2).mean(axis=1)-m(b1).mean(axis=1)])
        actual=nums.loc[ids,['mean_beta_control','mean_beta_treatment','delta_beta','delta_M']].to_numpy()
        if not np.allclose(expected,actual,rtol=1e-7,atol=1e-8):raise ValueError('Effect direction or magnitude mismatch')
    if len(seen)!=len(result):raise ValueError('Probe coverage mismatch')
    return {'status':'passed','tested_probes':len(seen),'checks':['Exact probe alignment','Beta group means and delta beta','M-value group difference','BH adjustment'],'note':'Numerical consistency only; upstream QC, experimental design and p-values not independently reproduced.'}

def worker(root,s):
    statefile=root/'state.json';rid=s['run_id']
    def save(**kw):s.update(kw);write_json(statefile,s)
    try:
        save(status='running',stage='Docker preflight');image=ex.preflight();save(image_id=image)
        for stage,script,required in (
            ('preprocess','methylation_input.py',{'beta.tsv.gz','sample_metadata.tsv','qc.json'}),
            ('analysis','methylation_limma.R',set(n for n,k in FILES.items() if k=='analysis'))):
            save(stage=stage);out=root/(stage+'_output');out.mkdir();out.chmod(0o777)
            rc,tail=ex.docker_execute(root/'inputs',root/'previous',root/'scripts'/script,out,root/(stage+'.log'),image=image)
            s['steps'].append({'stage':stage,'exit_code':rc,'tail':tail[-2000:]});save()
            if rc:raise ValueError(f'{stage} exit {rc}: {tail[-1800:]}')
            if not required.issubset({x['name'] for x in ex.artifacts(out)}):raise ValueError('Missing expected '+stage+' outputs')
            validate_output(out,'report',False)
            shutil.copytree(out,root/'previous'/stage)
        save(stage='numerical audit');checks=audit(root)
        save(status='completed',stage='finished',files=sorted(FILES),numerical_checks=checks)
    except Exception as exc:save(status='failed',error=str(exc)[:2000],files=[])
    finally:ACTIVE.discard(rid);ex.LOCK.release()
