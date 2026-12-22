"""Independent reviewed multiome workflow; shared offline execution sandbox."""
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
from backend.services.multiome_math import REQUIRED,RNA,inspect_modality,paired_order
from backend.services.dependency_manager import DependencyManager

ROOT=ex.PROJECT/'data'/'multiome_runs_v214'
ACTIVE=set()
BASE_FILES={'cell_embeddings.tsv','cell_qc.tsv','peak_qc.tsv.gz','lsi_scores.tsv.gz','atac_umap.png','multiome_methods.json','latent_embeddings.h5ad'}
PAIRED_FILES={'rna_pca.tsv.gz','rna_pca_genes.tsv','rna_umap.png','integrated_umap.png'}
FILES=BASE_FILES|PAIRED_FILES

def path_for(rid):
    if not re.fullmatch('[a-f0-9]{32}',rid):raise ValueError('Invalid multiome run ID')
    root=ROOT/rid
    if not sc.safe_directory(ROOT) or not sc.safe_directory(root):raise FileNotFoundError('Multiome run missing')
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
    p=root/'output'/name
    if not all(sc.safe_directory(x) for x in (root/'output',)) or not p.is_file() or not regular(p) or not p.resolve().is_relative_to(root.resolve()) or not 0<p.stat().st_size<=64*1024*1024:return None
    return p

def digest(p):
    h=hashlib.sha256()
    with p.open('rb') as f:
        for block in iter(lambda:f.read(1024*1024),b''):h.update(block)
    return h.hexdigest()


def pick(accession,directory,paired):
    root=ex.resolve_source(accession,directory)
    paths={}
    for mode,names in [('atac',REQUIRED)]+([('rna',RNA)] if paired else []):
        selected=[]
        for name in names:
            options=[root/name,root/(name+'.gz')]
            found=[p for p in options if p.exists()]
            if len(found)!=1 or not found[0].is_file() or not regular(found[0]) or not 0<found[0].stat().st_size<=128*1024*1024:raise ValueError('Need exactly one safe uncompressed or gzip file: '+name)
            selected.append(found[0])
        paths[mode]=selected
    return paths

def preview(accession,directory,paired):
    paths=pick(accession,directory,paired)
    features,cells,k=inspect_modality(paths['atac'],'atac')
    info={'atac_peaks':len(features),'cells':len(cells),'atac_nonzeros_declared':k,'paired':paired,'note':'Dimensions and barcodes checked; full coordinate entries validated in Docker.'}
    if paired:
        genes,rc,rk=inspect_modality(paths['rna'],'rna');paired_order(cells,rc)
        if k+rk>5_000_000:raise ValueError('Combined nonzero entry limit 5 million')
        info.update(rna_genes=len(genes),rna_nonzeros_declared=rk,exact_paired_ids=True)
    return info

def start(accession,directory,paired,min_peaks,min_genes,min_cells,source,confirmed,approve):
    if not confirmed or not approve or not source.strip() or len(source)>2000:raise ValueError('Confirm matrix provenance/orientation, paired cell identity and optional Scanpy dependency preparation')
    if not 1<=min_peaks<=10000 or not 1<=min_genes<=10000 or not 1<=min_cells<=100:raise ValueError('Invalid QC bounds')
    paths=pick(accession,directory,paired);preview(accession,directory,paired)
    if not ex.LOCK.acquire(blocking=False):raise RuntimeError('Another local execution is active')
    handed=False
    try:
        if ROOT.is_symlink() or (ROOT.exists() and not sc.safe_directory(ROOT)):raise ValueError('Unsafe run root')
        ROOT.mkdir(exist_ok=True,parents=True)
        rid=uuid4().hex;root=ROOT/rid;root.mkdir()
        for n in ('inputs','previous','scripts','output'):(root/n).mkdir()
        (root/'output').chmod(0o777)
        files={k:[p.name for p in v] for k,v in paths.items()}
        hashes={}
        for p in [p for v in paths.values() for p in v]:
            dest=root/'inputs'/p.name;shutil.copyfile(p,dest);hashes[p.name]=digest(dest)
        cfg=dict(accession=accession,paired=paired,files=files,hashes=hashes,min_peaks=min_peaks,min_genes=min_genes,min_cells=min_cells,source=source.strip())
        write_json(root/'inputs'/'config.json',cfg)
        for n in ('multiome_math.py','multiome_script.py'):shutil.copyfile(Path(__file__).with_name(n),root/'scripts'/n)
        s={'run_id':rid,'status':'queued','stage':'queued','configuration':cfg,'files':[]}
        write_json(root/'state.json',s);ACTIVE.add(rid)
        try:
            threading.Thread(target=worker,args=(root,s),daemon=True).start();handed=True
        except Exception:
            ACTIVE.discard(rid);raise
        return s.copy()
    finally:
        if not handed:ex.LOCK.release()

def audit(root,cfg):
    from backend.services.multiome_math import ids
    for n,h in cfg['hashes'].items():
        if digest(root/'inputs'/n)!=h:raise ValueError('Staged input changed')
    expected=ids(root/'inputs'/cfg['files']['atac'][2],'barcode')
    out=root/'output'
    q=sc.read_tsv((out/'cell_qc.tsv').read_bytes());e=sc.read_tsv((out/'cell_embeddings.tsv').read_bytes())
    if q.cell_id.tolist()!=expected or not q.retained.isin(['True','False']).all() or q.cell_id.duplicated().any():raise ValueError('QC cell alignment mismatch')
    keep=q.retained=='True'
    derived=(pd.to_numeric(q.atac_total_peak_counts)>0)&(pd.to_numeric(q.atac_detected_peaks)>=cfg['min_peaks'])
    if cfg['paired']:derived&=(pd.to_numeric(q.rna_total_counts)>0)&(pd.to_numeric(q.rna_detected_genes)>=cfg['min_genes'])
    if not keep.equals(derived) or e.cell_id.tolist()!=q.loc[keep,'cell_id'].tolist() or len(e)<5:raise ValueError('QC retention or embedding ID mismatch')
    modes=['atac']+(['rna','integrated'] if cfg['paired'] else [])
    for m in modes:
        if not np.isfinite(e[[m+'_umap1',m+'_umap2']].astype(float)).all().all() or e[m+'_cluster'].eq('').any():raise ValueError('Invalid embedding')
    for name in ['lsi_scores.tsv.gz']+(['rna_pca.tsv.gz'] if cfg['paired'] else []):
        t=pd.read_csv(out/name,sep='\t',compression='gzip',dtype={'cell_id':str},keep_default_na=False)
        if t.cell_id.tolist()!=e.cell_id.tolist() or not np.isfinite(t.iloc[:,1:].astype(float)).all().all():raise ValueError('Latent score ID or value mismatch')
    return {'status':'passed','input_cells':len(q),'retained_cells':len(e),'note':'Input snapshot, retention and embedding consistency; no independent biological validation.'}

def worker(root,s):
    rid=s['run_id'];p=root/'state.json'
    def save(**kw):s.update(kw);write_json(p,s)
    try:
        save(status='running',stage='Docker preflight');base=ex.preflight()
        save(stage='Preparing approved Scanpy environment')
        dm=DependencyManager(ex.IMAGE,base,['single_cell'],root)
        image=dm.ensure({'single_cell'})
        save(stage='ATAC / multiome analysis',image_id=image,dependency_environments=dm.records)
        rc,tail=ex.docker_execute(root/'inputs',root/'previous',root/'scripts'/'multiome_script.py',root/'output',root/'execution.log',image=image)
        save(exit_code=rc,tail=tail[-2000:])
        if rc:raise ValueError('Execution failed: '+tail[-1800:])
        expect=BASE_FILES|(PAIRED_FILES if s['configuration']['paired'] else set())
        if not expect.issubset({x['name'] for x in ex.artifacts(root/'output')}):raise ValueError('Missing expected multiome artifacts')
        validate_output(root/'output','report',False)
        save(stage='Numerical checks');checks=audit(root,s['configuration'])
        save(status='completed',stage='finished',files=sorted(expect),numerical_checks=checks)
    except Exception as exc:save(status='failed',error=str(exc)[:2000],files=[])
    finally:ACTIVE.discard(rid);ex.LOCK.release()
