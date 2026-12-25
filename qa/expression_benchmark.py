"""Independent reference for one explicitly specified RNA-seq exploratory analysis.

This is a QA oracle, never an analysis template or tool supplied to the LLM.
All numbers are calculated from the actual input and kept on the host.
"""
import csv
import gzip
import io
import json
import math
from pathlib import Path
from dataclasses import dataclass

import numpy as np

MAX_CELLS = 1_000_000
MAX_SAMPLES = 64
MAX_OUTPUT = 40 * 1024 * 1024
PLOTS = ("pca.png", "correlation_heatmap.png")
TABLES = ("log_cpm.tsv", "pca_scores.tsv", "pca_variance.tsv", "sample_correlation.tsv")
OUTPUTS = TABLES + PLOTS
TITLE = "RNA-seq normalization, PCA and sample correlation acceptance benchmark"
RTOL = 2e-5
ATOL = 2e-5

@dataclass
class Reference:
    genes: list
    samples: list
    log_cpm: np.ndarray
    scores: np.ndarray
    variance: np.ndarray
    correlation: np.ndarray

def check(ok, message):
    if not ok:
        raise ValueError(message)

def read_reference(raw, compressed):
    """Trusted reference uses direct arithmetic, symmetric eigendecomposition
    of the sample Gram matrix, and a normalized cross-product for correlation.
    It does not execute generated code or use sklearn PCA/pandas corr.
    """
    stream = gzip.GzipFile(fileobj=io.BytesIO(raw)) if compressed else io.BytesIO(raw)
    with io.TextIOWrapper(stream, encoding="utf-8-sig", newline="") as f:
        reader = csv.reader(f, delimiter="\t", strict=True)
        header = next(reader, [])
        check(header and len(header) == len(set(header)) and all(header), "Input header missing, duplicate or empty")
        check("EntrezGeneID" in header and "Length" in header, "Input needs EntrezGeneID and Length")
        sample_cols = [i for i, name in enumerate(header) if name not in ("EntrezGeneID", "Length")]
        samples = [header[i] for i in sample_cols]
        check(3 <= len(samples) <= MAX_SAMPLES, "Expression benchmark needs 3–64 samples")
        check("sample_id" not in samples and "gene_id" not in samples, "Sample label conflicts with output ID column")
        check(all(len(s) <= 200 and not any(ord(c) < 32 for c in s) for s in samples), "Unsupported sample identifiers")
        gi = header.index("EntrezGeneID")
        genes, seen, rows = [], set(), []
        for row in reader:
            check(len(row) == len(header), "Inconsistent input row width")
            gene = row[gi]
            check(gene.strip() and gene not in seen, "Missing or duplicate gene identifier")
            check((len(genes)+1)*len(samples) <= MAX_CELLS, "Input exceeds expression benchmark cell budget")
            genes.append(gene)
            seen.add(gene)
            values = []
            for i in sample_cols:
                val = row[i].strip()
                check(val.isascii() and val.isdigit() and len(val) <= 12, "Invalid nonnegative integer count")
                values.append(int(val))
            rows.append(values)
    check(len(genes) >= 2, "Expression benchmark needs at least two genes")
    x = np.array(rows, dtype=np.float64)
    totals = x.sum(axis=0)
    check(np.all(totals > 0), "Zero-size library: benchmark cannot define CPM")
    log_cpm = np.log2(1.0 + 1e6*x/totals)
    # Samples as observations; genes as features. Center but DO NOT scale.
    centered = log_cpm.T - log_cpm.mean(axis=1)[None, :]
    gram = centered @ centered.T
    vals, vecs = np.linalg.eigh(gram)
    order = np.argsort(vals)[::-1]
    vals, vecs = vals[order], vecs[:,order]
    scale = max(float(vals[0]),1.0)
    check(vals[1] > scale*1e-10, "PCA rank below two: unsupported for this acceptance case")
    check(vals[0]-vals[1] > scale*1e-7 and vals[1]-vals[2] > scale*1e-7,
          "Near-degenerate leading PCA eigenvalues: choose a distinguishable benchmark input")
    scores = vecs[:,:2] * np.sqrt(vals[:2])
    variance = vals[:2]/float(np.trace(gram))
    # Pearson correlation across genes, between samples.
    z = log_cpm - log_cpm.mean(axis=0)
    norms = np.sqrt(np.sum(z*z,axis=0))
    check(np.all(norms > 0), "Constant sample expression: Pearson correlation undefined")
    correlation = (z.T @ z) / np.outer(norms,norms)
    check(np.isfinite(log_cpm).all() and np.isfinite(scores).all() and np.isfinite(correlation).all(),
          "Non-finite reference result")
    return len(genes), Reference(genes,samples,log_cpm,scores,variance,correlation)

def objective(name, reference):
    task = (
        f"Agent task: Analyze /inputs/{name}, raw TSV counts (gzip if needed, first row header). "
        "EntrezGeneID is gene ID; Length annotation; other columns are samples. Reject missing, "
        "negative, fractional counts, duplicate IDs and zero libraries. Keep all original genes and sample order; no filtering or imputation. "
        "In one Python/R script compute log2(1+count*1000000/sum of original counts in that sample). "
        "Save log_cpm.tsv: gene_id then sample columns, original gene order. "
        "PCA on log CPM with samples as rows, genes as features; center each gene, no scaling/whitening; exact/full SVD or eigendecomposition. "
        "Save pca_scores.tsv: sample_id,PC1,PC2; pca_variance.tsv: component,explained_variance_ratio (rows PC1,PC2; denominator total variance, ratios not percentages). "
        "Pearson correlation between sample columns across genes of log CPM; save sample_correlation.tsv: sample_id then samples in original order. "
        "Save labeled pca.png and correlation_heatmap.png from actual outputs. "
        "Keep full TSV numeric precision; write all six files under /work. No extra analysis or invented labels."
    )
    samples=reference.samples
    specs=[
        {"name":"log_cpm.tsv","table":{"columns":["gene_id"]+samples,"rows":len(reference.genes)}},
        {"name":"pca_scores.tsv","table":{"columns":["sample_id","PC1","PC2"],"rows":len(samples),"key":"sample_id","keys":samples}},
        {"name":"pca_variance.tsv","table":{"columns":["component","explained_variance_ratio"],"rows":2,"key":"component","keys":["PC1","PC2"]}},
        {"name":"sample_correlation.tsv","table":{"columns":["sample_id"]+samples,"rows":len(samples),"key":"sample_id","keys":samples}},
        *({"name":name} for name in PLOTS)
    ]
    contract={"mode":"single_script","files":specs}
    encode=lambda:json.dumps(contract,separators=(",",":"),ensure_ascii=False)
    # Keep the normal 4000-character objective limit. Required headers for
    # wide inputs are still checked by the private independent validator.
    if len(task)+len(encode())+20 > 3900:
        for spec in (specs[0],specs[3]):
            spec.pop("table",None)
        specs[1]["table"].pop("key",None);specs[1]["table"].pop("keys",None)
    check(len(task)+len(encode())+20 <= 3900,"Sample names make the benchmark objective too long")
    return task+"\nOutput contract: "+encode()

def _table_specs(reference):
    return (
        ("log_cpm.tsv",["gene_id"]+reference.samples,reference.genes,reference.log_cpm),
        ("pca_scores.tsv",["sample_id","PC1","PC2"],reference.samples,reference.scores),
        ("pca_variance.tsv",["component","explained_variance_ratio"],["PC1","PC2"],reference.variance[:,None]),
        ("sample_correlation.tsv",["sample_id"]+reference.samples,reference.samples,reference.correlation),
    )

def write_reference(folder, reference):
    """Private host-only reference artifacts (no files placed in /inputs)."""
    folder=Path(folder);folder.mkdir()
    for name,header,ids,values in _table_specs(reference):
        with (folder/name).open("w",encoding="utf-8",newline="") as f:
            w=csv.writer(f,delimiter="\t",lineterminator="\n")
            w.writerow(header)
            for label,values_row in zip(ids,values):
                w.writerow([label]+[format(float(v),".17g") for v in values_row])

def _read_table(path, header, ids):
    check(path.is_file() and not path.is_symlink() and 0 < path.stat().st_size <= MAX_OUTPUT,
          "Missing, unsafe or oversized table")
    rows=[]
    with path.open("r",encoding="utf-8-sig",newline="") as f:
        reader=csv.reader(f,delimiter="\t",strict=True)
        check(next(reader,[])==header,"Incorrect header or column order")
        for i,row in enumerate(reader):
            check(i<len(ids),"Too many rows")
            check(len(row)==len(header),f"Wrong width at data row {i+1}")
            check(row[0]==ids[i],f"Wrong identifier or row order at data row {i+1}")
            try:values=[float(v) for v in row[1:]]
            except (ValueError,OverflowError):raise ValueError(f"Non-numeric value at data row {i+1}") from None
            check(all(math.isfinite(v) for v in values),f"Non-finite value at data row {i+1}")
            rows.append(values)
    check(len(rows)==len(ids),"Incorrect number of rows")
    return np.asarray(rows,dtype=np.float64)

def _check_plot(path):
    from PIL import Image
    check(path.is_file() and not path.is_symlink() and 0<path.stat().st_size<=16*1024*1024,
          "Missing, unsafe or oversized PNG")
    try:
        with Image.open(path) as image:
            check(image.format=="PNG","Invalid PNG format")
            w,h=image.size
            check(100<=w<=4096 and 100<=h<=4096,"PNG dimensions outside benchmark bounds")
            image.verify()
        with Image.open(path) as image:
            image.load()
            extrema=image.convert("RGB").getextrema()
            check(any(hi>lo for lo,hi in extrema),"Blank/uniform PNG")
    except (OSError,Image.DecompressionBombError) as e:
        raise ValueError("Unable to decode a valid PNG") from e

def compare_folder(folder, reference):
    """Exact structural comparison and bounded numerical checks.
    PCA eigenvector signs are arbitrary; align each sign before comparison.
    PNG validity/nonblank checks do not prove visual semantic accuracy.
    """
    folder=Path(folder)
    errors=[]
    for name,header,ids,expected in _table_specs(reference):
        try:
            actual=_read_table(folder/name,header,ids)
            if name=="pca_scores.tsv":
                # Sign ambiguity is mathematically harmless; rotation or scale isn't.
                for j in range(2):
                    if np.dot(actual[:,j],expected[:,j])<0:actual[:,j]*=-1
            if not np.allclose(actual,expected,rtol=RTOL,atol=ATOL):
                delta=np.abs(actual-expected)
                errors.append(f"{name}: numerical mismatch (max absolute error {float(delta.max()):.6g})")
            if name=="pca_variance.tsv" and (np.any(actual<0) or actual.sum()>1+ATOL):
                errors.append(f"{name}: invalid explained variance ratios")
            if name=="sample_correlation.tsv" and (np.any(np.abs(actual)>1+ATOL) or not np.allclose(np.diag(actual),1,atol=ATOL)):
                errors.append(f"{name}: invalid correlation bounds or diagonal")
        except (ValueError,OSError,UnicodeError,csv.Error) as e:
            errors.append(f"{name}: {str(e)[:200]}")
    for name in PLOTS:
        try:_check_plot(folder/name)
        except (ValueError,OSError,UnicodeError) as e:errors.append(f"{name}: {str(e)[:200]}")
    return errors

def validator(reference, checks, audit_path):
    from backend.services.agent_runtime import ValidationMismatch
    hints={
        "log_cpm.tsv":"Recompute log2(1 + 1e6 * raw / original per-sample library sum), preserving ID order.",
        "pca_scores.tsv":"Use samples as observations, center each gene, no scaling or whitening, exact PCA on log CPM.",
        "pca_variance.tsv":"Divide the leading eigenvalues by total centered variance across all components; not percentages.",
        "sample_correlation.tsv":"Use Pearson across genes between sample columns of the log CPM matrix.",
        "pca.png":"Save a real nonblank labeled PNG from the actual PCA scores.",
        "correlation_heatmap.png":"Save a real nonblank labeled PNG from the actual correlation matrix.",
    }
    def validate(out):
        errors=compare_folder(out,reference)
        checks.append({"check":len(checks)+1,"passed":not errors,"errors":errors})
        Path(audit_path).write_text(json.dumps(checks,indent=2),encoding="utf-8")
        if errors:
            failures=[name for name in OUTPUTS if any(e.startswith(name+":") for e in errors)]
            raise ValidationMismatch("Independent expression benchmark rejected outputs. "+
                 " ".join(name+": "+hints[name] for name in failures)+
                 " Check exact TSV headers, row IDs, original order and real values; recompute from input. Do not hardcode answers.")
    return validate

def self_test():
    """Offline oracle check using a known small fixture and alternate SVD."""
    import tempfile
    from PIL import Image
    raw=(b"EntrezGeneID\tLength\tA\tB\tC\tD\n"
         b"g1\t900\t0\t4\t25\t1\n"
         b"g2\t100\t3\t200\t2\t40\n"
         b"g3\t400\t20\t3\t4\t1\n"
         b"g4\t500\t1\t13\t70\t4\n"
         b"g5\t300\t6\t7\t1\t300\n")
    _,ref=read_reference(raw,False)
    expected=np.log2(1+np.array([[0,4,25,1],[3,200,2,40],[20,3,4,1],[1,13,70,4],[6,7,1,300]],dtype=float)*
                     1e6/np.array([30,227,102,346]))
    check(np.allclose(ref.log_cpm,expected),"Incorrect reference CPM")
    y=expected.T-expected.mean(axis=1)
    u,s,_=np.linalg.svd(y,full_matrices=False)
    check(np.allclose(ref.variance,s[:2]**2/np.sum(s**2)),"Incorrect reference PCA variance")
    check(np.allclose(np.abs(np.sum(ref.scores*(u[:,:2]*s[:2]),axis=0)),s[:2]**2),"Incorrect reference PCA scores")
    check(np.allclose(ref.correlation,np.corrcoef(expected.T)),"Incorrect reference correlation")
    with tempfile.TemporaryDirectory() as d:
        out=Path(d)/"candidate"
        write_reference(out,ref)
        for name in PLOTS:
            image=Image.new("RGB",(150,150),"white")
            image.putpixel((50,50),(0,0,0))
            image.save(out/name)
        check(not compare_folder(out,ref),"Reference candidate rejected")
        bad=out/"pca_variance.tsv";bad.write_text("component\texplained_variance_ratio\nPC1\t5\nPC2\t4\n")
        check(bool(compare_folder(out,ref)),"Incorrect result accepted")
    print("PASS: independent CPM, SVD/PCA, Pearson reference and output rejection tests.")
