"""Independent bounded audit of a user-declared gene-by-sample count table.

Opt-in, accession-independent numerical contract. Never execute generated code
on the host, supply reference metrics to the LLM, or infer assay provenance.
"""
import csv
import gzip
import hashlib
import json
import math
import re
from pathlib import Path

from backend.services import run_control as control
from backend.services.dataset_inspector import regular

PREFIX = 'Validated count QC:'
SUFFIXES = ('.csv', '.tsv', '.txt', '.tab', '.csv.gz', '.tsv.gz', '.txt.gz')
MAX_ROWS = 100_000
MAX_COLS = 256
MAX_CELLS = 2_000_000
MAX_TEXT = 64 * 1024 * 1024
MAX_LINE = 256 * 1024
METRICS = ('sample_id', 'total_library_size', 'detected_genes', 'zero_count_percentage')


def requested(objective):
    return objective.strip().casefold().startswith(PREFIX.casefold())


def parse(objective, inventory):
    try:
        spec = json.loads(objective.strip()[len(PREFIX):])
    except ValueError as exc:
        raise ValueError('Validated count QC requires JSON with file, gene_id and exclude.') from exc
    if not isinstance(spec, dict) or set(spec) != {'file', 'gene_id', 'exclude'}:
        raise ValueError('Validated count QC requires exactly file, gene_id and exclude.')
    filename, gene, exclude = spec['file'], spec['gene_id'], spec['exclude']
    def label(x):
        return isinstance(x, str) and 0 < len(x) <= 256 and x == x.strip() and not any(ord(c) < 32 for c in x)
    if not label(filename) or not filename.lower().endswith(SUFFIXES) or filename not in [i['name'] for i in inventory] or '/' in filename or '\\' in filename:
        raise ValueError('Validated count QC file must name one staged CSV/TSV/TXT count table (gzip supported).')
    if not label(gene) or not isinstance(exclude, list) or len(exclude) > MAX_COLS or any(not label(x) for x in exclude):
        raise ValueError('Specify the exact identifier column and an array of annotation column names to exclude.')
    if len(set(exclude)) != len(exclude) or gene in exclude:
        raise ValueError('Excluded columns must be unique and cannot include the gene identifier.')
    return spec


def _required(path):
    if not path.is_file() or not regular(path) or path.stat().st_size == 0:
        raise ValueError('Required nonempty regular file missing: ' + path.name)
    return path


def _records(path):
    """Bound decompressed input, line length, record count and total cells."""
    _required(path)
    opener = gzip.open if path.name.lower().endswith('.gz') else open
    delim = ',' if path.name.lower().endswith(('.csv', '.csv.gz')) else '\t'
    try:
        with opener(path, 'rt', encoding='utf-8-sig', newline='') as f:
            def lines():
                used = 0
                while True:
                    line = f.readline(MAX_LINE + 1)
                    if not line:
                        return
                    used += len(line)
                    if len(line) > MAX_LINE or used > MAX_TEXT:
                        raise ValueError('Count QC decoded text or line limit exceeded.')
                    yield line
            cells = 0
            for i, row in enumerate(csv.reader(lines(), delimiter=delim, strict=True)):
                if i > MAX_ROWS or len(row) > MAX_COLS:
                    raise ValueError('Count QC row or column limit exceeded.')
                cells += len(row)
                if cells > MAX_CELLS:
                    raise ValueError('Count QC cell limit exceeded.')
                if i % 4096 == 0:
                    control.check()
                yield row
    except (OSError, UnicodeError, csv.Error, EOFError) as exc:
        raise ValueError('Cannot read complete count QC table: ' + str(exc)[:250]) from exc


def _integer(value):
    # Exact integer arithmetic; allow decimal zero suffixes without rounding.
    if len(value) > 32 or not re.fullmatch(r'[0-9]+(?:\.0+)?', value):
        raise ValueError('Counts must be finite nonnegative integer values.')
    return int(value.split('.')[0])


def _scan(path, gene, exclude, expected_header=None):
    records = _records(path)
    try:
        header = next(records, [])
        if not header or len(header) != len(set(header)) or any(not x or len(x) > 256 or x != x.strip() or any(ord(c)<32 for c in x) for x in header):
            raise ValueError('Header must be the first record, with unique nonempty column names.')
        if expected_header is not None and header != expected_header:
            raise ValueError('Prepared matrix header mismatch: retain gene_id first, all original sample headers in order, and no annotation columns. Use header=0, index=False, header=True.')
        if not {gene, *exclude}.issubset(header):
            raise ValueError('Exact gene/annotation columns not found in the first record.')
        samples = [x for x in header if x != gene and x not in exclude]
        if not samples or 'gene_id' in samples:
            raise ValueError('No sample columns, or a sample name conflicts with reserved gene_id.')
        indices = [header.index(x) for x in samples]
        gi = header.index(gene)
        totals, detected = [0]*len(samples), [0]*len(samples)
        ids = set()
        digest = hashlib.sha256()
        for i, row in enumerate(records, 1):
            if len(row) != len(header):
                raise ValueError(f'Ragged matrix at data row {i}.')
            gid = row[gi]
            if not gid or len(gid)>256 or gid != gid.strip() or any(ord(c)<32 for c in gid) or gid in ids:
                raise ValueError(f'Blank, invalid or duplicate gene identifier at data row {i}.')
            ids.add(gid)
            try:
                counts = [_integer(row[j]) for j in indices]
            except ValueError as exc:
                raise ValueError(f'Invalid sample count at data row {i}: {exc}') from exc
            digest.update(json.dumps([gid,*counts], ensure_ascii=False, separators=(',',':')).encode('utf-8')+b'\n')
            for j,n in enumerate(counts):
                totals[j] += n
                detected[j] += n>0
        if not ids:
            raise ValueError('Matrix has no gene rows.')
        return {'samples':samples,'genes':len(ids),'digest':digest.hexdigest(),
                'totals':totals,'detected':detected}
    finally:
        records.close()


def reference(inputs, spec):
    """Compute independent metrics from frozen originals, not model output."""
    return _scan(Path(inputs)/spec['file'], spec['gene_id'], spec['exclude'])


def instruction(stage, spec, ref):
    # Never include the reference totals, nonzero counts, or digest in prompts.
    if stage == 'preprocess':
        sep = ',' if spec['file'].lower().endswith(('.csv','.csv.gz')) else 'TAB'
        return ('Validated count QC preparation ONLY. Read /inputs/'+spec['file']+
                ' with delimiter '+sep+', header=0 (FIRST row), dtype=str, keep_default_na=False for lossless reading. Identifier column '+repr(spec['gene_id'])+
                ' must be read as text and renamed gene_id. Exclude ONLY annotation columns '+repr(spec['exclude'])+
                '. Preserve all '+str(ref['genes'])+' gene rows, their order and original sample columns in order, with exact nonnegative integer counts. '
                'No filtering, normalization, transpose, added index or renamed samples. Save /work/counts.tsv with tab delimiter, index=False, header=True, gene_id FIRST. No other analysis.')
    if stage == 'analysis':
        return ('Validated count QC analysis ONLY. Read /previous/preprocess/counts.tsv, sep TAB, header=0, index_col=0; gene rows and sample columns. '
                'Compute PER COLUMN: sum(axis=0), (data>0).sum(axis=0), (data==0).mean(axis=0)*100. Do NOT use count() for detected genes. '
                'Save /work/qc.tsv with exactly sample_id, total_library_size, detected_genes, zero_count_percentage in this order, one row per original sample in original order. '
                'Preserve sample IDs exactly; no added unnamed index. No plots, no other analyses.')
    return ('Validated count QC reporting ONLY. Read /previous/analysis/qc.tsv (sample_id, total_library_size, detected_genes, zero_count_percentage). '
            'Use actual table to save /work/qc.png: two simple bar charts for library size and detected genes, labeled by sample. '
            'Write /work/report.txt explaining these descriptive metrics and that biological provenance/design are not validated. '
            'Use matplotlib noninteractive Agg, concise code; no new calculations from original data.')


def validate_stage(stage, out, ref):
    out = Path(out)
    if stage == 'preprocess':
        actual = _scan(out/'counts.tsv', 'gene_id', [], ['gene_id',*ref['samples']])
        if actual['genes'] != ref['genes'] or actual['digest'] != ref['digest']:
            raise ValueError('Prepared counts differ from original selected cells or their order. Preserve exact gene IDs, all rows, all sample headers and every count; no filtering or rounding.')
        return 'Original gene IDs, sample headers, and every selected count verified.'
    if stage == 'analysis':
        records = _records(out/'qc.tsv')
        try:
            if next(records, []) != list(METRICS):
                raise ValueError('qc.tsv requires exact columns: '+', '.join(METRICS)+'.')
            for i, sample in enumerate(ref['samples']):
                row = next(records, [])
                if len(row) != 4 or row[0] != sample:
                    raise ValueError('QC must have one row per original sample column, in original order (not genes).')
                try:
                    total, detected = _integer(row[1]), _integer(row[2])
                    pct = float(row[3])
                except ValueError as exc:
                    raise ValueError('QC metrics must be numeric; totals and detected counts must be integers.') from exc
                expected_pct = 100*(ref['genes']-ref['detected'][i])/ref['genes']
                if total != ref['totals'][i] or detected != ref['detected'][i] or not math.isfinite(pct) or not 0<=pct<=100 or not math.isclose(pct,expected_pct,rel_tol=0,abs_tol=1e-6):
                    raise ValueError('Independent QC calculation mismatch. Sum sample columns (axis=0), count values >0, and compute percent ==0 across gene rows. Do not use count().')
            if next(records, None) is not None:
                raise ValueError('QC has extra rows; expected exactly one per original sample.')
        finally:
            records.close()
        return 'All sample library sizes, detected-gene counts and zero percentages match independent reference.'
    _required(out/'qc.png')
    _required(out/'report.txt')
    # Existing PNG signature check still applies. This checks delivery only,
    # not whether the plot/text accurately represents the verified table.
    return 'Required plot and text delivered; human review of their content required.'
