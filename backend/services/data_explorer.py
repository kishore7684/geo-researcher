"""Deterministic bounded exploration. Numerical compatibility is not study-design validation."""
from pathlib import Path
from itertools import islice
from collections import Counter
import csv
import gzip
import math
import re
import zipfile
from numbers import Real
from backend.services.dataset_inspector import candidates

MAX_ROWS = 100_000
MAX_COLS = 256
MAX_SHEETS = 8
MAX_CELLS = 2_000_000

def header_index(rows):
    """Candidate headers: unique, mostly text, followed by numeric rows.
    No assumed biological meaning; ambiguous guesses are reported as candidates.
    """
    if len(rows) < 2:
        return None
    scores = []
    for idx, row in enumerate(rows[:-1][:10]):
        values = [x for x in row if x is not None and str(x).strip()]
        if len(values) < 2:
            continue
        text_ratio = sum(isinstance(x,str) for x in values)/len(values)
        unique_ratio = len(set(str(x) for x in values))/len(values)
        following = rows[idx+1:idx+4]
        numeric = sum(sum(isinstance(x,Real) and not isinstance(x,bool) for x in r) for r in following)
        if text_ratio >= .8 and unique_ratio >= .8 and numeric:
            scores.append((len(values)*text_ratio*unique_ratio, -idx, idx))
    return max(scores)[2] if scores else None

def cell_value(x):
    if isinstance(x,str):
        s=x.strip()
        if not s: return None
        try:
            # Numeric strings from flat text; never coerce arbitrary labels.
            if re.fullmatch(r'[+-]?\d+',s): return int(s)
            if re.fullmatch(r'[+-]?(?:\d+\.?\d*|\.\d+)(?:[eE][+-]?\d+)?',s): return float(s)
        except (ValueError,OverflowError): pass
    return x

def raw_label(label):
    # Exact labels are evidence of source labeling, not proof of count provenance.
    return bool(re.search(r'(?:^|[^a-z])raw(?:[^a-z]|$)',label.lower())) and not bool(re.search(r'norm|tpm|fpkm|rpkm|cpm|log',label.lower()))

def profile_rows(rows, name, expected_rows=None, expected_cols=None, text=False):
    from itertools import chain
    first=list(islice(rows,12))
    if text: first=[tuple(cell_value(x) for x in r) for r in first]
    idx=header_index(first)
    if idx is None:
        return {'name':name,'status':'header_unresolved','note':'No confidently detectable text header followed by numeric data; inspect directly.'}
    if len(first[idx])>MAX_COLS:
        return {'name':name,'status':'header_unresolved','note':'Column limit exceeded; inspect a smaller input.'}
    header=[str(x)[:160] if x is not None and str(x).strip() else 'unnamed_'+str(i+1) for i,x in enumerate(first[idx])]
    cols=len(header)
    duplicate_names={k for k,v in Counter(header).items() if v>1}
    stats=[{'column':n,'nonnegative_integer':0,'fractional':0,'negative':0,'missing':0,'non_numeric':0,'non_finite':0} for n in header]
    scanned=0; truncated=(expected_cols is not None and expected_cols>MAX_COLS); malformed=0
    remaining=(tuple(cell_value(x) for x in r) for r in rows) if text else rows
    for row in chain(first[idx+1:],remaining):
        if scanned>=min(MAX_ROWS,MAX_CELLS//max(cols,1)):
            truncated=True; break
        scanned+=1
        if len(row)!=cols: malformed+=1
        for i,s in enumerate(stats):
            x=row[i] if i<len(row) else None
            if x is None or (isinstance(x,str) and not x.strip()): s['missing']+=1
            elif isinstance(x,Real) and not isinstance(x,bool):
                if not math.isfinite(x): s['non_finite']+=1
                elif x<0: s['negative']+=1
                elif x%1!=0: s['fractional']+=1
                else: s['nonnegative_integer']+=1
            else: s['non_numeric']+=1
    if expected_rows is not None and scanned+idx+1 < expected_rows: truncated=True
    verified_raw=[s['column'] for s in stats if scanned>0 and not truncated and not malformed and s['column'] not in duplicate_names and raw_label(s['column']) and s['nonnegative_integer']==scanned]
    integers=[s['column'] for s in stats if scanned>0 and s['nonnegative_integer']==scanned]
    return {'name':name,'status':'profiled','header_row_1based':idx+1,'data_rows_scanned':scanned,'scan_complete':not truncated,'malformed_rows':malformed,'duplicate_headers':sorted(duplicate_names),'columns':stats,'integer_compatible_columns':integers,'verified_raw_labeled_integer_columns':verified_raw,
            'note':'Header is a heuristic candidate. Raw labels and numeric checks do not establish assay provenance or replicate independence.'}

def explore_file(p):
    result={'file':p.name,'sheets':[]}
    try:
        if p.suffix.lower()=='.xlsx':
            from openpyxl import load_workbook
            with zipfile.ZipFile(p) as z:
                if sum(i.file_size for i in z.infolist())>256*1024*1024: raise ValueError('Excel expanded size limit exceeded')
            book=load_workbook(p,read_only=True,data_only=True)
            try:
                for s in list(book.worksheets)[:MAX_SHEETS]:
                    result['sheets'].append(profile_rows(s.iter_rows(max_col=min(s.max_column or MAX_COLS,MAX_COLS), values_only=True),s.title,s.max_row,s.max_column))
                result['uninspected_sheets']=max(0,len(book.worksheets)-MAX_SHEETS)
            finally: book.close()
        elif p.name.lower().endswith(('.csv','.tsv','.tab','.txt','.csv.gz','.tsv.gz','.txt.gz')):
            opener=gzip.open if p.suffix.lower()=='.gz' else open
            delimiter=',' if p.name.lower().endswith(('.csv','.csv.gz')) else '\t'
            with opener(p,'rt',encoding='utf-8-sig',errors='replace',newline='') as f:
                # Limit lines and cells consumed; no implicit parsing of arbitrary archives.
                rdr=csv.reader(f,delimiter=delimiter)
                result['sheets'].append(profile_rows((tuple(r) for r in rdr),'table',text=True))
        else: result['note']='Format not structurally profiled; use file preview or explicit inspection.'
    except Exception as exc: result['error']=str(exc)[:300]
    return result

def explore_directory(source):
    return {'files':[explore_file(p) for p in candidates(source)],'scientific_validation':'Numeric checks only. Verify assay, design, groups, contrast and independence separately.'}

def evidence_summary(exploration):
    lines=[]
    for file in exploration.get('files',[]):
        for s in file.get('sheets',[]):
            if s.get('status')!='profiled':
                lines.append(f"{file['file']} / {s['name']}: header unresolved."); continue
            raw=s['verified_raw_labeled_integer_columns']
            lines.append(f"{file['file']} / {s['name']}: candidate header row {s['header_row_1based']} (1-based); {s['data_rows_scanned']} data rows scanned; complete={s['scan_complete']}.")
            if raw: lines.append("Verified raw-labeled columns, all scanned data rows nonnegative integer, no missing: "+', '.join(raw))
            else: lines.append("No fully verified raw-labeled column in this profile; this does NOT establish absence.")
            lines.append("Column names: "+', '.join(c['column'] for c in s['columns']))
    return '\n'.join(lines) or 'No structured profile available; inspect inputs.'

def contradicted_raw_absence(reason, exploration):
    # Guard common false factual refusals only, not scientific feasibility refusals.
    has_raw=any(s.get('verified_raw_labeled_integer_columns') for f in exploration.get('files',[]) for s in f.get('sheets',[]))
    r=reason.lower()
    if not has_raw: return False
    # Do not override a reason that also cites missing experimental-design evidence.
    if re.search(r'biological replicate|independen|confound|experimental design|sample metadata|sample group|contrast|not enough samples|insufficient samples|paired|batch|provenance',r):
        return False
    return bool(re.search(r'raw (?:integer )?(?:gene )?counts?|raw[-_ ]count|raw[-_ ]labeled',r) and re.search(r'missing|absen|not (?:present|available|contain|included|provided)|no raw|without raw|lack|unavailable',r))
