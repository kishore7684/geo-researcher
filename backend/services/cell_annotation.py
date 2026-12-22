"""Bounded, deterministic cluster-marker annotation. No model or network calls."""
import csv
import hashlib
import io
import json
import re
from datetime import datetime, timezone
from uuid import uuid4
from pathlib import Path
import numpy as np
import pandas as pd
from backend.services import single_cell_results as sc
from backend.services import dynamic_executor as ex
from backend.services.dataset_inspector import regular
from backend.services.execution_state import write_json

FILES={'cluster_annotations.tsv','cell_annotations.tsv','candidate_scores.tsv','reference.tsv','methods.json'}
REVIEW_FILES={'reviewed_clusters.tsv','reviewed_cells.tsv','review.json'}
UNKNOWN='Unassigned'
MAX_BYTES=64*1024*1024

def clean(value, size=160):
    return isinstance(value,str) and 0<len(value)<=size and value==value.strip() and not any(ord(c)<32 or ord(c)==127 for c in value) and value[0] not in '=+@-'

def parse_reference(text):
    if not isinstance(text,str) or not 0<len(text.encode('utf-8'))<=1024*1024:
        raise ValueError('Reference must be at most 1 MiB')
    reader=csv.reader(io.StringIO(text.lstrip('\ufeff')),delimiter='\t')
    if next(reader,None)!=['cell_type','gene_id']:
        raise ValueError('Reference header must be cell_type<TAB>gene_id')
    ref={}
    for row in reader:
        if len(row)!=2 or not all(clean(v) for v in row) or row[0]==UNKNOWN:
            raise ValueError('Invalid reference row or reserved cell type')
        label,gene=row
        if gene in ref.setdefault(label,set()):raise ValueError('Duplicate reference pair')
        ref[label].add(gene)
        if len(ref)>100 or len(ref[label])>200:raise ValueError('Reference exceeds 100 types or 200 genes per type')
    if len(ref)<2 or any(len(g)<2 for g in ref.values()):
        raise ValueError('Need at least 2 candidate types and 2 distinct positive markers per type')
    return ref

def score(cells,markers,reference,top=50):
    if top not in (20,50,100):raise ValueError('Invalid marker limit')
    if not {'cell_id','cluster'}.issubset(cells) or cells.empty or cells.cell_id.duplicated().any():
        raise ValueError('Invalid cell assignments')
    if not {'cluster','gene_id','rank','score','log2_fold_change'}.issubset(markers):
        raise ValueError('Marker table missing columns')
    groups=set(cells.cluster)
    if len(groups)>100 or len(cells)>200000 or len(markers)>10000:
        raise ValueError('Annotation exceeds bounded workflow limits')
    if not set(markers.cluster).issubset(groups) or markers.duplicated(['cluster','gene_id']).any() or markers.duplicated(['cluster','rank']).any():
        raise ValueError('Unexpected or duplicate marker identifiers/ranks')
    m=markers.copy()
    for c in ('rank','score','log2_fold_change'):
        m[c]=pd.to_numeric(m[c],errors='raise')
    if not np.isfinite(m['rank']).all() or (m['rank']%1!=0).any() or not m['rank'].between(1,100).all():
        raise ValueError('Invalid marker ranks')
    m=m[np.isfinite(m.score)&np.isfinite(m.log2_fold_change)&(m.score>0)&(m.log2_fold_change>0)&(m['rank']<=top)]
    candidates=[]; summaries=[]
    for cluster in sorted(groups):
        genes=set(m.loc[m.cluster==cluster,'gene_id'])
        ranked=[]
        for label,ref in reference.items():
            hits=sorted(ref&genes)
            ranked.append({'cluster':cluster,'cell_type':label,'matched_markers':len(hits),'reference_markers':len(ref),
                           'support_fraction':len(hits)/len(ref),'matched_gene_ids':';'.join(hits)})
        ranked.sort(key=lambda row:(-row['support_fraction'],-row['matched_markers'],row['cell_type']))
        best,second=ranked[:2]; margin=best['support_fraction']-second['support_fraction']
        supported=best['matched_markers']>=2 and best['support_fraction']>=.30 and margin>=.15-1e-12
        reason=('candidate_supported' if supported else 'no_positive_markers' if not genes else
                'insufficient_marker_overlap' if best['matched_markers']<2 or best['support_fraction']<.30 else 'ambiguous_candidates')
        summaries.append({'cluster':cluster,'n_cells':int((cells.cluster==cluster).sum()),'suggested_cell_type':best['cell_type'] if supported else UNKNOWN,
                          'best_candidate':best['cell_type'] if best['matched_markers'] else '', 'runner_up':second['cell_type'] if second['matched_markers'] else '',
                          'support_fraction':best['support_fraction'],'runner_up_fraction':second['support_fraction'],'margin':margin,
                          'matched_markers':best['matched_markers'],'reference_markers':best['reference_markers'],'matched_gene_ids':best['matched_gene_ids'],
                          'status':reason})
        candidates.extend(ranked)
    summary=pd.DataFrame(summaries)
    assignments=cells[['cell_id','cluster']].merge(summary[['cluster','suggested_cell_type','support_fraction','status']],on='cluster',validate='many_to_one')
    return summary,assignments,pd.DataFrame(candidates)

def base(root,create=False):
    if not sc.safe_directory(root):raise ValueError('Unsafe run directory')
    p=root/'annotation_v210'
    if p.is_symlink() or (p.exists() and not sc.safe_directory(p)):raise ValueError('Unsafe annotation directory')
    if create:p.mkdir(exist_ok=True)
    return p

def status(root):
    p=base(root)/'state.json'
    if not p.exists():return {'status':'not_started','files':[]}
    if not regular(p) or p.stat().st_size>65536:raise ValueError('Unsafe annotation state')
    return json.loads(p.read_text(encoding='utf-8'))

def folder(root,job):
    if not isinstance(job,str) or not re.fullmatch('[a-f0-9]{32}',job):raise ValueError('Invalid annotation ID')
    p=base(root)/job
    if not sc.safe_directory(p):raise ValueError('Unsafe annotation job')
    return p

def product(root,s,name):
    if s.get('status')!='completed' or name not in s.get('files',[]) or name not in FILES|REVIEW_FILES:return None
    p=folder(root,s['job_id'])
    if name in REVIEW_FILES:
        review=s.get('review_id','')
        if not re.fullmatch('[a-f0-9]{32}',review):return None
        p=p/review
        if not sc.safe_directory(p):return None
    p=p/name
    if not p.is_file() or not regular(p) or not p.resolve().is_relative_to(root.resolve()) or not 0<p.stat().st_size<=MAX_BYTES:return None
    return p

def save_table(df,p):
    df.to_csv(p,sep='\t',index=False,encoding='utf-8')
    if p.stat().st_size>MAX_BYTES:raise ValueError('Annotation output exceeds artifact limit')

def hash_bytes(content):return hashlib.sha256(content).hexdigest()

def start(root,state,reference,source,reviewed,top):
    if not sc.is_reviewed(state):raise ValueError('Requires completed reviewed single-cell run')
    if not reviewed or not isinstance(source,str) or not source.strip() or len(source)>1000:raise ValueError('Review species, tissue, gene namespace and reference provenance')
    ref=parse_reference(reference)
    if not ex.LOCK.acquire(blocking=False):raise RuntimeError('Another local execution is active')
    try:
        mstate=sc.marker_status(root); marker=sc.marker_product(root,mstate,'markers.tsv')
        if marker is None:raise ValueError('Complete Marker genes analysis first')
        files={}
        for name,stage in sc.SC_PRODUCTS.items():
            if name not in ('cluster_assignments.tsv','cluster_sizes.tsv','cell_qc.tsv','qc_summary.json'):continue
            p=root/'previous'/stage/name
            if not all(sc.safe_directory(x) for x in (root/'previous',p.parent)) or not p.is_file() or not regular(p) or not 0<p.stat().st_size<=MAX_BYTES:raise ValueError('Missing or unsafe '+name)
            files[name]=p.read_bytes()
        cells,_,_,_,checks,_=sc.dashboard_tables(files)
        if not all(checks.values()):raise ValueError('Inconsistent single-cell artifacts')
        if marker.stat().st_size>8*1024*1024:raise ValueError('Marker table exceeds size limit')
        marker_bytes=marker.read_bytes()
        markers=sc.read_tsv(marker_bytes)
        summary,assignments,candidates=score(cells,markers,ref,top)
        jid=uuid4().hex;p=base(root,True)/jid;p.mkdir()
        for table,name in ((summary,'cluster_annotations.tsv'),(assignments,'cell_annotations.tsv'),(candidates,'candidate_scores.tsv')):save_table(table,p/name)
        (p/'reference.tsv').write_bytes(reference.encode('utf-8'))
        write_json(p/'methods.json',{'source':source.strip(),'reference_sha256':hash_bytes(reference.encode('utf-8')),
          'marker_job_id':mstate['job_id'],'marker_sha256':hash_bytes(marker_bytes),
          'cluster_assignments_sha256':hash_bytes(files['cluster_assignments.tsv']),'top_rank_limit':top,
          'minimum_hits':2,'minimum_support_fraction':.30,'minimum_margin':.15,
          'score':'Exact positive ranked marker hits divided by number of supplied markers for that type.',
          'limitations':'Heuristic support, not probability or calibrated confidence. Unmatched reference markers may be absent, filtered, or outside the top ranks. Cluster-level suggestions assigned to all cells; mixed clusters and unknown cell types may be missed. No negative markers or expression-based reference classifier. Independent review required.'})
        s={'status':'completed','job_id':jid,'review_id':None,'files':sorted(FILES)}
        write_json(base(root)/'state.json',s);return s
    finally:ex.LOCK.release()

def review(root,state,job_id,previous_review_id,rows,reviewer,note):
    if not sc.is_reviewed(state):raise ValueError('Requires reviewed single-cell run')
    if not clean(reviewer) or not isinstance(note,str) or not note.strip() or len(note)>2000:raise ValueError('Reviewer and review rationale required')
    if not ex.LOCK.acquire(blocking=False):raise RuntimeError('Another local execution is active')
    try:
        s=status(root)
        if s.get('job_id')!=job_id or s.get('review_id')!=previous_review_id:raise RuntimeError('Annotation changed; reload before saving review')
        p=folder(root,job_id)
        summary=sc.read_tsv(product(root,s,'cluster_annotations.tsv').read_bytes())
        cells=sc.read_tsv(product(root,s,'cell_annotations.tsv').read_bytes())
        if not isinstance(rows,list) or len(rows)!=len(summary):raise ValueError('Review must include every cluster exactly once')
        mapping={}
        for row in rows:
            cluster=row.get('cluster');label=row.get('cell_type')
            if cluster in mapping or not clean(label):raise ValueError('Duplicate cluster or invalid cell type')
            mapping[cluster]=label
        if set(mapping)!=set(summary.cluster):raise ValueError('Review cluster IDs do not match')
        summary['reviewed_cell_type']=summary.cluster.map(mapping)
        summary['review_action']=np.where(summary.reviewed_cell_type==UNKNOWN,'unassigned',np.where(summary.reviewed_cell_type==summary.suggested_cell_type,'accepted','overridden'))
        cells=cells.merge(summary[['cluster','reviewed_cell_type','review_action']],on='cluster',validate='many_to_one')
        rid=uuid4().hex;out=p/rid;out.mkdir()
        save_table(summary,out/'reviewed_clusters.tsv');save_table(cells,out/'reviewed_cells.tsv')
        write_json(out/'review.json',{'reviewer':reviewer,'rationale':note,'annotation_job_id':job_id,'previous_review_id':previous_review_id,'review_id':rid,
          'created_at':datetime.now(timezone.utc).isoformat(),'scientific_validation':'Researcher assertions, not independent validation'})
        s.update(review_id=rid,files=sorted(FILES|REVIEW_FILES))
        write_json(base(root)/'state.json',s);return s
    finally:ex.LOCK.release()
