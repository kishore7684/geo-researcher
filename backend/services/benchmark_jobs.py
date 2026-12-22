"""Read-only candidate snapshot + independently supplied reference, persisted comparisons."""
import hashlib
import gzip
import json
import re
from pathlib import Path
from uuid import uuid4
from datetime import datetime,timezone
import numpy as np
from backend.services import dynamic_executor as ex
from backend.services import single_cell_results as sc
from backend.services.dataset_inspector import regular
from backend.services.execution_state import write_json
from backend.services.benchmark_math import SCHEMAS,MAX_REFERENCE,parse,config,differential,cluster_compare

ROOT=ex.PROJECT/'data'/'benchmark_runs_v216'
FILES={'benchmark.json','matched_records.tsv.gz','contingency.tsv','reference.tsv.gz','candidate.tsv','candidate.tsv.gz'}
LIMIT=64*1024*1024

def hash_bytes(b):return hashlib.sha256(b).hexdigest()

def run_path(rid):
    if not re.fullmatch('[a-f0-9]{32}',rid):raise ValueError('Invalid benchmark ID')
    p=ROOT/rid
    if not sc.safe_directory(ROOT) or not sc.safe_directory(p):raise FileNotFoundError('Benchmark not found')
    return p

def status(rid):
    p=run_path(rid)/'benchmark.json'
    if not p.is_file() or not regular(p) or p.stat().st_size>1024*1024:raise ValueError('Invalid benchmark metadata')
    return json.loads(p.read_text(encoding='utf-8'))

def product(rid,name):
    p=run_path(rid);s=status(rid)
    if name not in FILES or name not in s.get('files',[]):return None
    f=p/name
    if not f.is_file() or not regular(f) or not f.resolve().is_relative_to(p.resolve()) or not 0<f.stat().st_size<=LIMIT:return None
    return f

def create(path,run_id,family,kind,label,reference,source,context,confirmed,cfg):
    if not confirmed or not source.strip() or not context.strip() or len(source)>1000 or len(context)>4000:
        raise ValueError('Confirm independent reference provenance and comparability, and document analysis context')
    raw=reference.encode('utf-8')
    if not 0<len(raw)<=MAX_REFERENCE:raise ValueError('Reference TSV exceeds 32 MiB')
    if path is None or not path.is_file() or not regular(path) or not 0<path.stat().st_size<=LIMIT:raise ValueError('Candidate artifact unavailable')
    if not ex.LOCK.acquire(blocking=False):raise RuntimeError('Another local execution is active; wait before benchmarking')
    try:
        candidate=path.read_bytes()
        if len(candidate)>LIMIT:raise ValueError('Candidate size limit exceeded')
        fields=SCHEMAS[kind]
        cand_fields=('cell_id',label) if kind=='clusters' else fields
        a=parse(candidate,cand_fields,path.name.endswith('.gz'));b=parse(raw,fields)
        if kind=='clusters':summary,matched,c=cluster_compare(a,b,cfg,label)
        else:summary,matched,c=differential(a,b,kind,cfg)
        if ROOT.is_symlink() or (ROOT.exists() and not sc.safe_directory(ROOT)):raise ValueError('Unsafe benchmark root')
        ROOT.mkdir(parents=True,exist_ok=True);bid=uuid4().hex;out=ROOT/bid;out.mkdir()
        cand_name='candidate.tsv.gz' if path.name.endswith('.gz') else 'candidate.tsv'
        (out/cand_name).write_bytes(candidate)
        with gzip.open(out/'reference.tsv.gz','wb') as f:f.write(raw)
        matched.to_csv(out/'matched_records.tsv.gz',sep='\t',index=False,compression='gzip',na_rep='')
        if c is not None:c.to_csv(out/'contingency.tsv',sep='\t',index=False)
        files=['benchmark.json','matched_records.tsv.gz','reference.tsv.gz',cand_name]+(['contingency.tsv'] if c is not None else [])
        if any((out/n).stat().st_size>LIMIT for n in files if n!='benchmark.json'):raise ValueError('Benchmark output exceeds artifact limit')
        samples=[]
        if kind!='clusters':
            e=fields[1];x=matched.loc[matched['_merge']=='both',[fields[0],e+'_candidate',e+'_reference']].dropna()
            if len(x)>1000:x=x.sample(1000,random_state=0)
            samples=x.rename(columns={fields[0]:'id',e+'_candidate':'candidate',e+'_reference':'reference'}).to_dict('records')
        result=dict(summary,benchmark_id=bid,run_id=run_id,family=family,kind=kind,candidate_label=label,
            source=source.strip(),context=context.strip(),thresholds=cfg,candidate_artifact=path.name,
            candidate_sha256=hash_bytes(candidate),reference_sha256=hash_bytes(raw),files=files,
            identical_uncompressed_bytes=(not path.name.endswith('.gz') and candidate==raw),
            created_at=datetime.now(timezone.utc).isoformat(),effect_sample=samples,
            limitations='Reference independence, matching sample cohort, feature namespace, model, contrast direction and preprocessing are researcher assertions. Agreement is not independent biological validation, clinical accuracy or proof of correctness. Correlations and selected overlap are descriptive; only explicit threshold checks determine status.')
        write_json(out/'benchmark.json',result)
        return result
    finally:ex.LOCK.release()
