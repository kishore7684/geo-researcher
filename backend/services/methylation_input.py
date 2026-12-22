"""Strict processed beta-table and reviewed sample design contract, shared in Docker."""
import csv
import gzip
import json
import math
import re
from pathlib import Path

MAX_ROWS=900000
MAX_CELLS=12_000_000
MAX_CHARS=256*1024*1024
MAX_LINE=2*1024*1024
EPS=1e-6
SUFFIXES=('.tsv','.txt','.csv','.tsv.gz','.txt.gz','.csv.gz')

def identifier(s):
    return bool(re.fullmatch(r'[A-Za-z0-9_][A-Za-z0-9_.: /()+-]{0,159}',s)) and s==s.strip()

def matrix_open(path):
    return (gzip.open if path.name.lower().endswith('.gz') else open)(path,'rt',encoding='utf-8-sig',newline='')

def delimiter(path):
    return ',' if path.name.lower().endswith(('.csv','.csv.gz')) else '\t'

def header(f,sep):
    line=f.readline(MAX_LINE+1)
    if len(line)>MAX_LINE:raise ValueError('Matrix header too large')
    h=next(csv.reader([line],delimiter=sep,strict=True),[])
    if not 2<=len(h)<=501 or h[0]!='probe_id' or len(set(h))!=len(h) or not all(identifier(s) for s in h[1:]):
        raise ValueError('Matrix needs probe_id as first header, followed by unique sample IDs; maximum 500 samples')
    return h

def metadata(path,samples):
    if path.stat().st_size>1024*1024:raise ValueError('Metadata too large')
    with path.open(encoding='utf-8-sig',newline='') as f:
        r=csv.reader(f,delimiter='\t',strict=True)
        if next(r,None)!=['sample_id','condition','biological_unit']:raise ValueError('Metadata must contain exactly sample_id, condition, biological_unit (TSV, in that order)')
        rows=[]
        for row in r:
            if len(row)!=3 or not all(identifier(s) for s in row):raise ValueError('Invalid sample metadata row')
            rows.append(row)
    if len(rows)!=len(samples) or len({r[0] for r in rows})!=len(rows) or set(r[0] for r in rows)!=set(samples):raise ValueError('Metadata sample IDs must match every matrix sample exactly')
    return rows

def inspect(matrix,meta):
    with matrix_open(matrix) as f:h=header(f,delimiter(matrix))
    rows=metadata(meta,h[1:])
    sizes={}
    for _,group,_ in rows:sizes[group]=sizes.get(group,0)+1
    return {'sample_count':len(h)-1,'sample_ids':h[1:],'groups':sizes,'metadata':rows,
            'note':'Header and sample identifiers checked. Full probe values are validated in isolated preparation.'}

def contrast(rows,treatment,control):
    if treatment==control:raise ValueError('Choose different groups')
    selected=[r for r in rows if r[1] in (treatment,control)]
    if any(sum(r[1]==g for r in selected)<3 for g in (treatment,control)):raise ValueError('At least three reviewed independent biological units per selected group required')
    if len({r[2] for r in selected})!=len(selected):raise ValueError('Repeated biological units; paired/repeated designs are unsupported')
    return selected

def prepare(matrix,meta,out,treatment,control):
    with matrix_open(matrix) as f:
        h=header(f,delimiter(matrix));samples=h[1:]
        rows=contrast(metadata(meta,samples),treatment,control)
        by_id={r[0]:r for r in rows}
        select=[i for i,s in enumerate(samples) if s in by_id]
        ordered=[by_id[samples[i]] for i in select]
        seen=set();missing=constant=kept=clipped=chars=0
        missing_by_sample={r[0]:0 for r in ordered}
        with gzip.open(out/'beta.tsv.gz','wt',encoding='utf-8',newline='') as target:
            writer=csv.writer(target,delimiter='\t',lineterminator='\n')
            writer.writerow(['probe_id']+[r[0] for r in ordered])
            while True:
                line=f.readline(MAX_LINE+1)
                if not line:break
                chars+=len(line)
                if len(line)>MAX_LINE or chars>MAX_CHARS or len(seen)>=MAX_ROWS or (len(seen)+1)*len(samples)>MAX_CELLS:
                    raise ValueError('Matrix exceeds processed array pilot limits; use fewer reviewed samples/probes')
                row=next(csv.reader([line],delimiter=delimiter(matrix),strict=True))
                if len(row)!=len(h) or not identifier(row[0]) or row[0] in seen:raise ValueError('Malformed row, blank/invalid or duplicate probe ID')
                seen.add(row[0]);vals=[]
                for value in row[1:]:
                    if value in ('','NA','NaN'):vals.append(None);continue
                    try:v=float(value)
                    except ValueError:raise ValueError('Non-numeric beta value at '+row[0])
                    if not math.isfinite(v) or not 0<=v<=1:raise ValueError('Beta outside [0,1] at '+row[0])
                    vals.append(v)
                x=[vals[i] for i in select]
                for i,v in enumerate(x):
                    if v is None:missing_by_sample[ordered[i][0]]+=1
                if any(v is None for v in x):missing+=1;continue
                c=[max(EPS,min(1-EPS,v)) for v in x]
                if min(c)==max(c):constant+=1;continue
                clipped+=sum(a!=b for a,b in zip(x,c))
                writer.writerow([row[0]]+x);kept+=1
        if kept<2:raise ValueError('Fewer than two variable complete probes remain')
    with (out/'sample_metadata.tsv').open('w',encoding='utf-8',newline='') as f:
        writer=csv.writer(f,delimiter='\t',lineterminator='\n');writer.writerow(['sample_id','condition','biological_unit']);writer.writerows(ordered)
    qc={'source_probes':len(seen),'source_samples':len(samples),'retained_probes':kept,'selected_samples':len(ordered),
        'missing_probe_exclusions':missing,'constant_after_clip_exclusions':constant,'clipped_values_for_m_transform':clipped,
        'selected_sample_missing_counts':missing_by_sample,'epsilon':EPS,'treatment':treatment,'control':control,
        'note':'No imputation, renormalization, IDAT preprocessing, detection-p filtering or annotation filtering. Exact user-reviewed beta provenance required.'}
    (out/'qc.json').write_text(json.dumps(qc,indent=2),encoding='utf-8')
    return qc

if __name__=='__main__':
    cfg=json.loads(Path('/inputs/config.json').read_text(encoding='utf-8'))
    print(prepare(Path('/inputs')/cfg['matrix_name'],Path('/inputs')/'sample_metadata.tsv',Path('/work'),cfg['treatment'],cfg['control']))
