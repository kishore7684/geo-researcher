"""User-reviewed table selection and preparation; never infer biological independence."""
import csv
import hashlib
import json
from pathlib import Path
from collections import Counter
from uuid import uuid4
from backend.services.dataset_inspector import regular
from backend.services.data_explorer import explore_directory
from backend.services.count_preparation import explicit_count_table, reviewed_design, choose_count_table
from backend.services.execution_state import write_json

MANIFEST='reviewed_count_selection.json'
FIELDS=['sample_id','condition','biological_unit']

def sha256(path):
    h=hashlib.sha256()
    with path.open('rb') as f:
        for b in iter(lambda:f.read(1024*1024),b''): h.update(b)
    return h.hexdigest()

def inspect(source):
    profile=explore_directory(source)
    tables=[]
    for f in profile['files']:
        for s in f.get('sheets',[]):
            if s.get('status')!='profiled': continue
            tables.append({'file':f['file'],'sheet':s['name'],'header':s['header_row_1based'],'rows':s['data_rows_scanned'],
                           'complete':s['scan_complete'] and not s['duplicate_headers'] and not s['malformed_rows'],
                           'columns':[c['column'] for c in s['columns']],
                           'integer_columns':s['integer_compatible_columns'],
                           'raw_labeled':s['verified_raw_labeled_integer_columns']})
    saved=[]
    meta=source/'sample_metadata.tsv'
    if meta.is_file() and regular(meta) and meta.stat().st_size<=1024*1024:
        with meta.open(encoding='utf-8-sig',newline='') as f:
            reader=csv.DictReader(f,delimiter='\t')
            if set(reader.fieldnames or [])==set(FIELDS): saved=list(reader)
    return {'tables':tables,'existing_metadata':saved,'metadata_exists':meta.exists(),
            'selection_exists':(source/MANIFEST).exists()}

def validate_rows(rows, spec):
    if len(rows)!=len(spec['columns']) or any(set(r)!=set(FIELDS) for r in rows):
        raise ValueError('Metadata must have exactly sample_id, condition, biological_unit for every selected sample')
    if any(not isinstance(v,str) or not v.strip() or len(v)>160 or any(c in v for c in '\t\r\n"') for r in rows for v in r.values()):
        raise ValueError('Every metadata cell must be a nonempty plain-text value (no tabs, quotes or line breaks)')
    if set(r['sample_id'] for r in rows)!=set(spec['columns']) or len(set(r['sample_id'] for r in rows))!=len(rows):
        raise ValueError('Sample IDs must match selected columns exactly once')
    if len({r['biological_unit'] for r in rows})!=len(rows):
        raise ValueError('Repeated/paired biological units are unsupported in this route')
    groups=Counter(r['condition'] for r in rows)
    if len(groups)<2 or min(groups.values())<2:
        raise ValueError('Require at least 2 distinct biological units per selected condition')
    return sorted(groups)

def save_review(source, selection, rows, confirmed, overwrite=False, evidence_note=''):
    if confirmed is not True or not evidence_note.strip():
        raise ValueError('Confirm reviewed provenance and design; provide a study evidence note')
    spec=explicit_count_table(explore_directory(source),selection)
    groups=validate_rows(rows,spec)
    path=source/spec['file']; manifest=source/MANIFEST; meta=source/'sample_metadata.tsv'
    if not regular(path): raise ValueError('Unsafe selected file')
    for p in (meta,manifest):
        if p.is_symlink() or (p.exists() and not regular(p)): raise ValueError('Unsafe existing review file')
        if p.exists() and not overwrite: raise ValueError('Review already exists; explicit replacement required')
    record=dict(selection,sha256=sha256(path),reviewed=True,evidence_note=evidence_note[:2000])
    temp=source/(uuid4().hex+'.tmp')
    try:
        with temp.open('x',encoding='utf-8',newline='') as f:
            w=csv.DictWriter(f,fieldnames=FIELDS,delimiter='\t',lineterminator='\n')
            w.writeheader(); w.writerows(rows)
        # Retain an accessible backup of each overwritten file.
        import shutil
        for p in (meta,manifest):
            if p.exists(): shutil.copy2(p,p.with_name(p.name+'.'+uuid4().hex+'.bak'))
        record['metadata_sha256']=sha256(temp)
        temp.replace(meta)
        write_json(manifest,record)
    finally: temp.unlink(missing_ok=True)
    return {'conditions':groups,'count_spec':spec,'directory':str(source)}

def staged_selection(inputs, exploration):
    path=inputs/MANIFEST
    if not path.exists(): return None
    if not regular(path) or path.stat().st_size>1024*1024: raise ValueError('Invalid count selection manifest')
    selection=json.loads(path.read_text(encoding='utf-8'))
    if selection.get('reviewed') is not True: raise ValueError('Count selection must be researcher-reviewed')
    spec=explicit_count_table(exploration,selection)
    if sha256(inputs/spec['file'])!=selection.get('sha256'): raise ValueError('Count input changed after review; inspect and confirm again')
    meta=inputs/'sample_metadata.tsv'
    if not meta.is_file() or sha256(meta)!=selection.get('metadata_sha256'): raise ValueError('Sample metadata changed after review; inspect and confirm again')
    return spec

def exact_matches(columns, samples):
    """Suggestions only. Exact GSM or title; never infer conditions or independent units."""
    matches=[]
    for col in columns:
        hit=[s for s in samples if col in (s.get('gsm'),s.get('title'))]
        matches.append({'sample_id':col,'gsm':hit[0]['gsm'] if len(hit)==1 else '',
                        'title':hit[0].get('title','') if len(hit)==1 else '',
                        'match':'exact unique' if len(hit)==1 else 'manual review'})
    return matches
