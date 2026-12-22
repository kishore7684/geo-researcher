"""Trusted, accession-independent extraction from unambiguous profiled XLSX count tables.
Does not infer conditions, biological replicates, or contrast.
"""
import re

FLAT = ('.csv','.tsv','.tab','.txt','.csv.gz','.tsv.gz','.txt.gz')

def choose_count_table(exploration, objective):
    if not re.search(r'\bdeseq2\b',objective,re.I):
        return None
    matches=[]
    for f in exploration.get('files',[]):
        if not f['file'].lower().endswith(('.xlsx',)+FLAT): continue
        for s in f.get('sheets',[]):
            raw=s.get('verified_raw_labeled_integer_columns',[])
            if not s.get('scan_complete') or not raw or len(raw)<2 or s.get('duplicate_headers'): continue
            ids=[c['column'] for c in s.get('columns',[]) if re.fullmatch(r'(?:gene|feature|probe|transcript)[._ -]?(?:id|ids|identifier|identifiers)?|id',c['column'],re.I)]
            if len(ids)!=1: continue
            matches.append({'file':f['file'],'sheet':s['name'],'header':s['header_row_1based'],'id':ids[0],'columns':raw,'rows':s['data_rows_scanned']})
    return matches[0] if len(matches)==1 else None

def preparation_code(spec):
    # The config is serialized as a Python literal; file contents cannot become code.
    return 'SPEC = '+repr(spec)+'\n'+(FLAT_SCRIPT if spec['file'].lower().endswith(FLAT) else SCRIPT)

SCRIPT = r'''
import csv
import json
import math
from pathlib import Path
from openpyxl import load_workbook

source=Path('/inputs')/SPEC['file']
out=Path('/work')
book=load_workbook(source,read_only=True,data_only=True)
seen=set()
sums={c:0 for c in SPEC['columns']}
try:
    rows=book[SPEC['sheet']].values
    for _ in range(SPEC['header']-1): next(rows)
    header=list(next(rows))
    keys=[SPEC['id']]+SPEC['columns']
    if any(header.count(k)!=1 for k in keys): raise ValueError('Missing or ambiguous column')
    indices=[header.index(k) for k in keys]
    with (out/'counts.tsv').open('w',encoding='utf-8',newline='') as f:
        writer=csv.writer(f,delimiter='\t')
        writer.writerow(['gene_id']+SPEC['columns'])
        for row in rows:
            gene=row[indices[0]]
            if gene is None or not str(gene).strip() or str(gene) in seen:
                raise ValueError('Missing or duplicate gene identifier; no silent deduplication')
            gene=str(gene)
            if any(c in gene for c in '\t\r\n'): raise ValueError('Unsupported identifier')
            seen.add(gene)
            values=[]
            for index,key in zip(indices[1:],SPEC['columns']):
                val=row[index]
                if isinstance(val,bool) or not isinstance(val,(int,float)) or not math.isfinite(val) or val<0 or val%1:
                    raise ValueError('Invalid raw count: '+gene+' '+key)
                values.append(int(val))
                sums[key]+=int(val)
            writer.writerow([gene]+values)
    if len(seen)!=SPEC['rows']: raise ValueError('Row count changed since profiling')
finally:
    book.close()
with (out/'sample_identifiers.tsv').open('w',encoding='utf-8',newline='') as f:
    writer=csv.writer(f,delimiter='\t')
    writer.writerow(['sample_id'])
    writer.writerows([[c] for c in SPEC['columns']])
(out/'qc.json').write_text(json.dumps({'source':SPEC,'genes':len(seen),'library_sizes':sums,'design_verified':False,'note':'No sample conditions or biological units inferred. Verify design independently.'},indent=2),encoding='utf-8')
print('Prepared',len(seen),'genes and',len(sums),'raw-labeled columns; design not verified.')
'''

def reviewed_design(inputs,spec):
    """Explicit simple independent-group design input, not proof of independence.
    No assignment from sample name. Other designs need manual workflow review.
    """
    import csv
    from collections import Counter
    path=inputs/'sample_metadata.tsv'
    if not path.is_file():
        return None, 'Provide reviewed sample_metadata.tsv with sample_id, condition, biological_unit. Do not infer independence from _rep labels.'
    with path.open(encoding='utf-8-sig',newline='') as f:
        reader=csv.DictReader(f,delimiter='\t')
        if not {'sample_id','condition','biological_unit'}.issubset(reader.fieldnames or []):
            return None, 'sample_metadata.tsv must include sample_id, condition and biological_unit verified from study records.'
        rows=list(reader)
    ids=[r['sample_id'] for r in rows]
    units=[r['biological_unit'] for r in rows]
    groups=[r['condition'] for r in rows]
    if set(ids)!=set(spec['columns']) or len(ids)!=len(set(ids)):
        return None,'Metadata sample IDs must match every extracted raw-count column exactly once.'
    if any(not x or not x.strip() for x in groups+units) or len(units)!=len(set(units)):
        return None,'This simple DESeq2 route requires distinct verified biological units; repeated/paired designs require a different reviewed workflow.'
    if len(set(groups))<2 or any(n<2 for n in Counter(groups).values()):
        return None,'Require at least two distinct documented biological units per group for this simple route.'
    return rows,None

# Explicitly reviewed table selection for raw matrices without _raw headers.
def explicit_count_table(exploration, selection):
    if selection.get('raw_counts_reviewed') is not True:
        raise ValueError('Confirm that selected columns are unnormalized gene-level counts from study documentation.')
    chosen=[]
    for f in exploration.get('files',[]):
        if f['file']!=selection.get('file') or not f['file'].lower().endswith(('.xlsx',)+FLAT): continue
        for s in f.get('sheets',[]):
            if s.get('name')==selection.get('sheet') and s.get('status')=='profiled':
                chosen.append((f,s))
    if len(chosen)!=1: raise ValueError('Select one profiled table')
    f,s=chosen[0]
    if not s.get('scan_complete') or s.get('duplicate_headers') or s.get('malformed_rows'):
        raise ValueError('Table scan must be complete with unique headers and consistent rows')
    cols=selection.get('columns',[]); gene=selection.get('id')
    headers=[c['column'] for c in s['columns']]
    if not isinstance(cols,list) or len(cols)<4 or len(cols)!=len(set(cols)) or gene in cols or gene not in headers:
        raise ValueError('Select unique sample columns and a separate gene ID column')
    if not set(cols).issubset(set(s['integer_compatible_columns'])):
        raise ValueError('Selected sample columns must be complete nonnegative integer counts')
    if any(re.search(r'(?i)(?:norm|tpm|fpkm|rpkm|cpm|log)',c) for c in cols):
        raise ValueError('Selected column labels suggest transformed or normalized values')
    if any(not c or any(x in c for x in '\t\r\n') for c in cols+[gene]):
        raise ValueError('Unsupported table header')
    return {'file':f['file'],'sheet':s['name'],'header':s['header_row_1based'],'id':gene,'columns':cols,'rows':s['data_rows_scanned'],'raw_counts_reviewed':True}

FLAT_SCRIPT = r"""
import csv
import gzip
import json
from decimal import Decimal, InvalidOperation
from pathlib import Path
source=Path('/inputs')/SPEC['file']
out=Path('/work')
opener=gzip.open if source.name.lower().endswith('.gz') else open
sep=',' if source.name.lower().endswith(('.csv','.csv.gz')) else '\t'
seen=set()
sums={c:0 for c in SPEC['columns']}
with opener(source,'rt',encoding='utf-8-sig',newline='') as f, (out/'counts.tsv').open('w',encoding='utf-8',newline='') as dst:
    rows=csv.reader(f,delimiter=sep)
    for _ in range(SPEC['header']-1): next(rows)
    header=next(rows)
    keys=[SPEC['id']]+SPEC['columns']
    if any(header.count(k)!=1 for k in keys): raise ValueError('Missing or ambiguous column')
    indices=[header.index(k) for k in keys]
    writer=csv.writer(dst,delimiter='\t')
    writer.writerow(['gene_id']+SPEC['columns'])
    for row in rows:
        if len(row)!=len(header): raise ValueError('Malformed row')
        gene=row[indices[0]]
        if not gene.strip() or gene in seen or any(c in gene for c in '\t\r\n'):
            raise ValueError('Missing or duplicate gene ID')
        seen.add(gene)
        vals=[]
        for i,key in zip(indices[1:],SPEC['columns']):
            v=Decimal(row[i])
            if not v.is_finite() or v<0 or v!=v.to_integral_value() or v>2147483647:
                raise ValueError('Invalid raw integer count: '+gene+' '+key)
            vals.append(int(v)); sums[key]+=int(v)
        writer.writerow([gene]+vals)
if len(seen)!=SPEC['rows']: raise ValueError('Row count changed since profiling')
with (out/'sample_identifiers.tsv').open('w',encoding='utf-8',newline='') as f:
    wr=csv.writer(f,delimiter='\t'); wr.writerow(['sample_id']); wr.writerows([[c] for c in SPEC['columns']])
(out/'qc.json').write_text(json.dumps({'source':SPEC,'genes':len(seen),'library_sizes':sums,'design_verified':False,'note':'User-reviewed count provenance or raw labels; biological design remains independently unverified.'},indent=2),encoding='utf-8')
"""
