"""Bounded previews of local data, never execute file contents."""
import csv
import gzip
import os
import stat
from pathlib import Path
from itertools import islice

ALLOWED = ('.xlsx', '.csv', '.tsv', '.txt', '.tab', '.soft', '.csv.gz', '.tsv.gz', '.txt.gz', '.soft.gz', '.h5ad', '.h5', '.mtx', '.mtx.gz', '.feather', '.parquet')
MAX_FILES = 12
MAX_BYTES = 512 * 1024 * 1024

def regular(path):
    s = path.lstat()
    return stat.S_ISREG(s.st_mode) and not path.is_symlink() and not (getattr(s, 'st_file_attributes', 0) & 0x400)

def candidates(source):
    files = [p for p in sorted(source.iterdir()) if p.name.lower().endswith(ALLOWED) and regular(p)]
    if not files:
        raise ValueError('No supported input files in this directory. Choose the folder containing XLSX/CSV/TSV/TXT/SOFT files.')
    if len(files) > MAX_FILES or sum(p.stat().st_size for p in files) > MAX_BYTES:
        raise ValueError('Input limit exceeded: 12 files or 512 MiB. Select a smaller processed-data directory.')
    return files

def clean(row):
    return [str(v)[:100] if v is not None else '' for v in islice(row, 24)]

def inspect_file(path):
    info = {'name': path.name, 'bytes': path.stat().st_size}
    try:
        if path.suffix.lower() in ('.feather','.parquet'):
            with path.open('rb') as f: magic=f.read(8)
            info['format']='Columnar binary table'
            info['note']='Inspect schema with pyarrow inside Docker. No host deserialization; header signature is not full validation.'
            info['signature_valid']=magic.startswith(b'PAR1') if path.suffix.lower()=='.parquet' else magic.startswith((b'ARROW1',b'FEA1'))
        elif path.suffix.lower() in ('.h5ad','.h5'):
            with path.open('rb') as f: magic=f.read(8)
            info['format']='HDF5 container' if magic==b'\x89HDF\r\n\x1a\n' else 'Unverified HDF5 signature'
            info['note']='Binary input; inspect actual assay and contents in Docker. No raw-count or sample design inferred.'
        elif path.name.lower().endswith(('.mtx','.mtx.gz')):
            opener=gzip.open if path.suffix.lower()=='.gz' else open
            with opener(path,'rb') as f: info['preview']=f.read(1024).decode('ascii','replace')
            info['note']='Matrix Market candidate; verify feature and barcode files before analysis.'
        elif path.suffix.lower() == '.xlsx':
            from openpyxl import load_workbook
            import zipfile
            with zipfile.ZipFile(path) as z:
                if sum(i.file_size for i in z.infolist()) > 256*1024*1024:
                    raise ValueError('Expanded Excel size exceeds inspection limit')
            book = load_workbook(path, read_only=True, data_only=True)
            try:
                info['sheet_names'] = book.sheetnames[:16]
                info['sheets'] = [{'name': s.title, 'rows': s.max_row, 'columns': s.max_column,
                    'preview': [clean(r) for r in s.iter_rows(max_row=3, max_col=min(s.max_column or 24, 24), values_only=True)]}
                    for s in list(book.worksheets)[:3]]
            finally:
                book.close()
        else:
            opener = gzip.open if path.suffix.lower() == '.gz' else open
            with opener(path, 'rt', encoding='utf-8-sig', errors='replace') as f:
                # Count fields in complete bounded lines even for very wide matrices.
                lines = []
                for _ in range(2):
                    line = f.readline(262144)
                    if not line: break
                    lines.append(line)
            info['preview'] = ''.join(lines)[:1600]
            if lines and all(len(line)<262144 for line in lines):
                delimiter = '\t' if '\t' in lines[0] else (',' if ',' in lines[0] else None)
                if delimiter:
                    rows = list(csv.reader(lines,delimiter=delimiter))
                    info['matrix_preview'] = {'delimiter':repr(delimiter),
                        'field_counts':[len(row) for row in rows],
                        'first_fields':[[value[:60] for value in row[:6]] for row in rows],
                        'note':'Observed first lines only; orientation and units not inferred.'}
    except Exception as exc:
        info['inspection_error'] = str(exc)[:240]
    return info

def inspect_directory(source):
    return [inspect_file(p) for p in candidates(source)]
