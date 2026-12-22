"""Trusted inspection-only script for flat expression tables. No biological inference."""
import csv
import gzip
import json
import math
from pathlib import Path

MAX_CHARS = 512 * 1024 * 1024
MAX_FIELDS = 50_000
MAX_CELLS = 60_000_000
MAX_LINE = 2 * 1024 * 1024
MAX_ROWS = 100_000
SUFFIXES = ('.txt','.tsv','.csv','.tab','.txt.gz','.tsv.gz','.csv.gz','.tab.gz')

def requested_inspection(objective):
    return objective.strip().lower().startswith('inspection only:')

def selected_file(objective, inventory):
    name = objective.strip().split(':',1)[1].strip()
    if not name or not name.lower().endswith(SUFFIXES) or name not in [x['name'] for x in inventory]:
        raise ValueError('Use Inspection only: followed by one exact staged TXT/TSV/CSV filename (gzip supported).')
    return name

def inspect_matrix(path):
    opener = gzip.open if path.name.lower().endswith('.gz') else open
    stats = dict(numeric=0, missing=0, non_numeric=0, non_finite=0, negative=0, fractional=0, zero=0)
    rows = 0
    fields = set()
    first_ids = []
    duplicates = 0
    blank_ids = 0
    malformed = 0
    minimum = maximum = None
    chars = 0
    complete = True
    reason = ''
    preview = []
    with opener(path,'rt',encoding='utf-8-sig',errors='strict',newline='') as f:
        first = f.readline(MAX_LINE+1)
        if not first.strip() or len(first)>MAX_LINE:
            raise ValueError('Empty or oversized first line')
        delimiter = '\t' if '\t' in first else ',' if ',' in first else None
        if delimiter is None:
            raise ValueError('Cannot identify tab or comma delimiter from first line')
        header = next(csv.reader([first], delimiter=delimiter, strict=True))
        if not 2 <= len(header) <= MAX_FIELDS:
            raise ValueError('Unsupported first-row width')
        chars += len(first)
        preview.append(header[:8])
        ids=set()
        while True:
            line = f.readline(MAX_LINE+1)
            if not line: break
            chars += len(line)
            if len(line)>MAX_LINE or chars>MAX_CHARS or rows>=MAX_ROWS:
                complete=False; reason='Inspection size/row limit reached'; break
            if not line.strip(): continue
            row=next(csv.reader([line],delimiter=delimiter,strict=True))
            if len(row)>MAX_FIELDS or sum(stats[k] for k in ('numeric','missing','non_numeric','non_finite'))+len(row)>MAX_CELLS:
                complete=False; reason='Inspection field/cell limit reached'; break
            rows+=1
            fields.add(len(row))
            if len(row) not in (len(header),len(header)+1): malformed+=1
            if len(preview)<5: preview.append(row[:8])
            identifier=row[0].strip() if row else ''
            if len(first_ids)<10: first_ids.append(identifier)
            if not identifier: blank_ids+=1
            if identifier in ids: duplicates+=1
            ids.add(identifier)
            for s in row[1:]:
                s=s.strip()
                if not s or s.lower() in ('na','nan','null','n/a'):
                    stats['missing']+=1; continue
                try: n=float(s)
                except (ValueError,OverflowError):
                    stats['non_numeric']+=1; continue
                if not math.isfinite(n): stats['non_finite']+=1; continue
                stats['numeric']+=1
                if n<0: stats['negative']+=1
                if n==0: stats['zero']+=1
                if not n.is_integer(): stats['fractional']+=1
                minimum=n if minimum is None else min(minimum,n)
                maximum=n if maximum is None else max(maximum,n)
    if not rows: raise ValueError('No data lines inspected')
    width=next(iter(fields)) if len(fields)==1 else None
    candidate_shape=[rows,width-1] if width and width>=2 and width in (len(header),len(header)+1) else None
    return {'file':path.name,'delimiter':repr(delimiter),'scan_complete':complete,'limit_reason':reason,
            'physical_first_line_fields':len(header),'nonblank_following_rows_scanned':rows,
            'observed_data_line_widths':sorted(fields),'candidate_matrix_shape':candidate_shape,
            'shape_note':'Candidate only: first nonblank line treated as header and first data field as identifier. Shape covers scanned rows only. Verify those assumptions and axes.',
            'rows_inconsistent_with_header_or_header_plus_one':malformed,
            'first_header_fields':header[:10],'duplicate_header_fields':len(header)-len(set(header)),
            'first_column_examples':first_ids,'duplicate_first_column_values':duplicates,'blank_first_column_values':blank_ids,
            'statistics_excluding_first_data_field':stats,'minimum_finite':minimum,'maximum_finite':maximum,
            'orientation':'unverified','expression_units':'unverified',
            'note':'Numeric properties cannot establish raw counts, assay, axis orientation, normalization or biological independence.',
            'preview_first_fields':preview}

def script_for(name):
    # Read trusted module source to make a standalone auditable script inside Docker.
    return Path(__file__).read_text(encoding='utf-8') + '\nif __name__ == "__main__":\n    result = inspect_matrix(Path("/inputs") / '+repr(name)+')\n    Path("/work/matrix_inspection.json").write_text(json.dumps(result, indent=2, ensure_ascii=False), encoding="utf-8")\n    print("Inspection saved; scientific interpretation still required.")\n'
