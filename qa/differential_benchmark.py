"""Isolated DESeq2/edgeR acceptance oracle; never part of public job admission."""
import csv
import gzip
import io
import json
import math
import re
import shutil
from dataclasses import dataclass, field
from pathlib import Path

import numpy as np

TASK = "differential"
TITLE = "Reviewed two-group RNA-seq DESeq2 and edgeR QA benchmark"
OUTPUTS = ("deseq2_results.tsv", "edger_results.tsv")
FIELDS = {
    OUTPUTS[0]: ["gene_id","baseMean","log2FoldChange","lfcSE","stat","pvalue","padj"],
    OUTPUTS[1]: ["gene_id","logFC","logCPM","F","PValue","FDR"],
}
MAX_OUTPUT=32*1024*1024
MAX_CELLS=1_000_000
RTOL=1e-5
ATOL=1e-8
META="sample_metadata.tsv"
META_FIELDS=["sample_id","condition","biological_unit"]
SYNTHETIC_NAME="synthetic_de_counts.tsv.gz"
REAL_NAME="GSE60450_Lactation-GenewiseCounts.txt.gz"
# Full, unmodified supplementary-file headers matched to GEO sample records.
# Source: NCBI GSE60450 and GSM1480293–96; corroborated by the published
# RNA-seq teaching table (see README_DE_BENCHMARK.md).
REAL_HEADERS=[
    "MCL1-DG_BC2CTUACXX_ACTTGA_L002_R1","MCL1-DH_BC2CTUACXX_CAGATC_L002_R1",
    "MCL1-DI_BC2CTUACXX_ACAGTG_L002_R1","MCL1-DJ_BC2CTUACXX_CGATGT_L002_R1",
    "MCL1-DK_BC2CTUACXX_TTAGGC_L002_R1","MCL1-DL_BC2CTUACXX_ATCACG_L002_R1",
    "MCL1-LA_BC2CTUACXX_GATCAG_L001_R1","MCL1-LB_BC2CTUACXX_TGACCA_L001_R1",
    "MCL1-LC_BC2CTUACXX_GCCAAT_L001_R1","MCL1-LD_BC2CTUACXX_GGCTAC_L001_R1",
    "MCL1-LE_BC2CTUACXX_TAGCTT_L001_R1","MCL1-LF_BC2CTUACXX_CTTGTA_L001_R1",
]
SYN_HEADERS=["sample-"+str(i) for i in range(1,9)]

@dataclass
class Reference:
    genes: list
    samples: list
    groups: list
    units: list
    counts: np.ndarray
    input_samples: int
    control: str
    treatment: str
    image_id: str = ""
    tables: dict = field(default_factory=dict)

def check(ok,msg):
    if not ok:raise ValueError(msg)

def fixture(seed):
    """Independent samples from negative binomial distributions, 4/group.
    Include both directions and non-DE genes; low-count genes test filtering."""
    rng=np.random.default_rng(seed)
    n=600
    mu=rng.uniform(30,600,size=n)
    effects=np.ones(n);effects[:60]=4;effects[60:120]=0.25
    means=mu[:,None]*np.tile([0.85,1.0,1.1,1.25],2)[None,:]
    means[:,4:]*=effects[:,None]
    disp=rng.uniform(0.08,0.28,size=n)[:,None]
    size=1/disp
    x=rng.negative_binomial(size,size/(size+means))
    x[-12:]=rng.integers(0,2,size=(12,8))
    out=io.StringIO(newline="")
    w=csv.writer(out,delimiter="\t",lineterminator="\n")
    w.writerow(["EntrezGeneID","Length"]+SYN_HEADERS)
    for i,row in enumerate(x):w.writerow([str(100000+i),500+i,*row])
    return gzip.compress(out.getvalue().encode(),mtime=0)

def read_reference(raw,compressed,*,synthetic,name):
    check(name==(SYNTHETIC_NAME if synthetic else REAL_NAME),
          "This differential benchmark accepts only its own fixture or the documented GSE60450 supplementary file.")
    stream=gzip.GzipFile(fileobj=io.BytesIO(raw)) if compressed else io.BytesIO(raw)
    with io.TextIOWrapper(stream,encoding="utf-8-sig",newline="") as f:
        reader=csv.reader(f,delimiter="\t",strict=True)
        header=next(reader,[])
        expected=SYN_HEADERS if synthetic else REAL_HEADERS
        check(len(header)==len(set(header)) and set(header)==set(["EntrezGeneID","Length"]+expected),
              "Count headers do not exactly match the documented benchmark input.")
        samples=expected if synthetic else expected[-4:]
        labels=("control","treatment") if synthetic else ("pregnant","lactating")
        control,treatment=labels
        groups=[control]*(len(samples)//2)+[treatment]*(len(samples)//2)
        units=["simulated_unit_"+str(i+1) for i in range(len(samples))] if synthetic else [
            "pregnant_mouse_1","pregnant_mouse_2","lactating_mouse_1","lactating_mouse_2"]
        gi=header.index("EntrezGeneID")
        index=[header.index(s) for s in samples]
        all_index=[header.index(s) for s in expected]
        genes,seen,rows=[],set(),[]
        for row in reader:
            check(len(row)==len(header),"Malformed count matrix row")
            gene=row[gi]
            check(bool(re.fullmatch(r"[0-9]+",gene)) and gene not in seen,"Missing, unsupported or duplicate gene identifier")
            seen.add(gene)
            check(len(seen)*len(expected)<=MAX_CELLS,"Count matrix exceeds QA cell budget")
            for i in all_index:
                v=row[i]
                check(v.isascii() and v.isdigit() and len(v)<=10 and int(v)<=2147483647,
                      "Counts must be nonnegative R-compatible integers")
            vals=[int(row[i]) for i in index]
            if sum(vals)>=10:genes.append(gene);rows.append(vals)
        check(len(seen)>=100 and len(genes)>=100,"Too few genes for this benchmark")
    x=np.asarray(rows,dtype=np.int64)
    check(np.all(x.sum(axis=0)>0),"Zero library after benchmark prefilter")
    check(np.any(np.all(x>0,axis=1)),"No all-positive genes for ratio size factors")
    return len(seen),Reference(genes,samples,groups,units,x,len(expected),control,treatment)

def tab_bytes(header,rows):
    out=io.StringIO(newline="")
    w=csv.writer(out,delimiter="\t",lineterminator="\n")
    w.writerow(header);w.writerows(rows)
    return out.getvalue().encode()

def metadata_bytes(ref):
    return tab_bytes(META_FIELDS,zip(ref.samples,ref.groups,ref.units))

def objective(name,ref):
    s=(f"Agent task: In one R script analyze raw counts /inputs/{name} (gzip TSV, header row 1). "
       "Use reviewed /inputs/sample_metadata.tsv for independent two-group selection. "
       "Validate exact sample alignment, nonnegative integer counts, distinct units, >=2/group. "
       "EntrezGeneID is the gene ID; exclude Length and every unselected sample. "
       f"Use condition factor levels {ref.control} then {ref.treatment}; positive logFC means {ref.treatment} higher. "
       "Keep genes with row sum >=10 across ONLY selected samples, before normalization; no other gene filtering. "
       "DESeq2: design ~condition, DESeq test Wald, fitType parametric, sfType ratio, minReplicatesForReplace=Inf; "
       f"results contrast c('condition','{ref.treatment}','{ref.control}'), alpha=.05, independentFiltering=FALSE, cooksCutoff=FALSE; no shrinkage. "
       "edgeR: DGEList on same filtered raw counts, calcNormFactors TMM, model.matrix(~condition), "
       "estimateDisp and glmQLFit robust=FALSE, glmQLFTest coef=2, topTags n=Inf sort.by='none' adjust.method='BH'. "
       "Other arguments default. Keep exact gene IDs and all filtered genes including NA. "
       "Write full precision TSV tables to /work, exact headers as in contract; missing values use NA. "
       "No enrichment, plots, installation or fabricated results.")
    contract={"mode":"single_script","files":[{"name":name,"table":{"columns":FIELDS[name],"rows":len(ref.genes)}} for name in OUTPUTS]}
    return s+"\nOutput contract: "+json.dumps(contract,separators=(",",":"))

def submit(store,owner,pid,resource,ref):
    """QA-only internal submission, after verified fixture/design validation.
    Public API admission is intentionally unchanged. Do not use for arbitrary data."""
    check(len(ref.samples)==len(set(ref.samples))==len(set(ref.units))==len(ref.groups)
          and ref.groups.count(ref.control)>=2 and ref.groups.count(ref.treatment)>=2
          and set(ref.groups)=={ref.control,ref.treatment},"Invalid reviewed QA design")
    source=store.project_dir(owner,pid)
    check((source/META).read_bytes()==metadata_bytes(ref),"QA metadata changed")
    return store.submit(owner,pid,[],resource,0)

def write_reference(folder,ref):
    """Compute the oracle in a separate offline container, once before LLM use."""
    from backend.services import dynamic_executor as ex
    folder=Path(folder);folder.mkdir()
    inputs=folder/"oracle_inputs";inputs.mkdir()
    prev=folder/"empty_previous";prev.mkdir()
    scripts=folder/"oracle_script";scripts.mkdir()
    out=folder/"oracle_output";out.mkdir();out.chmod(0o777)
    (inputs/"reference_counts.tsv").write_bytes(tab_bytes(["gene_id"]+ref.samples,([gene,*row] for gene,row in zip(ref.genes,ref.counts))))
    (inputs/META).write_bytes(metadata_bytes(ref))
    script=scripts/"reference.R"
    shutil.copyfile(Path(__file__).with_name("differential_reference.R"),script)
    ref.image_id=ex.preflight()
    print("Computing independent DESeq2 and edgeR reference (offline Docker, no API tokens)",flush=True)
    rc,tail=ex.docker_execute(inputs,prev,script,out,folder/"reference.log",image=ref.image_id)
    check(rc==0,"Reference R failed: "+tail[-1200:])
    for name in OUTPUTS:ref.tables[name]=read_table(out/name,ref.genes,FIELDS[name])
    check((out/"session_info.txt").is_file(),"Missing reference R session information")
    for name in OUTPUTS:
        check(np.isfinite(ref.tables[name][:,1 if name==OUTPUTS[0] else 0]).any(),"Reference contains no finite effect sizes")
        check(np.isfinite(ref.tables[name][:,-1]).any(),"Reference contains no finite adjusted p-values")
        shutil.copyfile(out/name,folder/name)
    (folder/"provenance.json").write_text(json.dumps({"image_id":ref.image_id,"control":ref.control,
        "treatment":ref.treatment,"selected_samples":ref.samples,"input_samples":ref.input_samples,
        "retained_genes":len(ref.genes)},indent=2),encoding="utf-8")

def read_table(path,genes,fields):
    path=Path(path)
    check(path.is_file() and not path.is_symlink() and 0<path.stat().st_size<=MAX_OUTPUT,"Missing, unsafe or oversized result")
    index={gene:i for i,gene in enumerate(genes)}
    seen=set()
    arr=np.zeros((len(genes),len(fields)-1),dtype=float)
    with path.open(encoding="utf-8-sig",newline="") as f:
        r=csv.reader(f,delimiter="\t",strict=True)
        check(next(r,[])==fields,"Incorrect TSV header/order")
        for row in r:
            check(len(row)==len(fields),"Wrong TSV row width")
            gene=row[0]
            check(gene in index and gene not in seen,"Unexpected or duplicate gene ID")
            seen.add(gene);vals=[]
            for v in row[1:]:
                if v=="NA":vals.append(np.nan);continue
                try:value=float(v)
                except (ValueError,OverflowError):raise ValueError("Non-numeric output") from None
                check(math.isfinite(value),"Non-finite output; use NA only for undefined estimates")
                vals.append(value)
            arr[index[gene]]=vals
    check(len(seen)==len(genes),"Missing genes; keep all genes passing the prefilter")
    return arr

def bh(p):
    """Independent BH correction across non-missing p-values with R's default
    n=length(p) semantics; unused for DESeq2 when any p-values are NA."""
    valid=np.flatnonzero(np.isfinite(p));order=valid[np.argsort(p[valid])]
    out=np.full(len(p),np.nan)
    if len(order):
        values=p[order]*len(p)/np.arange(1,len(order)+1)
        out[order]=np.minimum(1,np.minimum.accumulate(values[::-1])[::-1])
    return out

def compare_folder(folder,ref):
    errors=[]
    for name in OUTPUTS:
        try:
            got=read_table(Path(folder)/name,ref.genes,FIELDS[name]);want=ref.tables[name]
            check(np.array_equal(np.isnan(got),np.isnan(want)),"Undefined-value pattern differs")
            for j,column in enumerate(FIELDS[name][1:]):
                a,b=got[:,j],want[:,j]
                # p-values and FDR must not be rounded away to zero.
                tol=1e-300 if column in ("pvalue","padj","PValue","FDR") else ATOL
                if not np.allclose(a,b,rtol=RTOL,atol=tol,equal_nan=True):
                    errors.append(f"{name}: {column} mismatch vs independent R reference")
                if column in ("pvalue","padj","PValue","FDR") and np.any((a<0)|(a>1)):
                    errors.append(f"{name}: {column} outside [0,1]")
            if np.isfinite(got[:,-2]).all() and not np.allclose(bh(got[:,-2]),got[:,-1],rtol=RTOL,atol=1e-300,equal_nan=True):
                errors.append(f"{name}: adjusted p-values fail independent BH check")
        except (ValueError,OSError,UnicodeError,csv.Error) as e:errors.append(f"{name}: {str(e)[:200]}")
    return errors

def validator(ref,checks,audit_path):
    from backend.services.agent_runtime import ValidationMismatch
    def validate(out):
        errors=compare_folder(out,ref)
        checks.append({"check":len(checks)+1,"passed":not errors,"errors":errors})
        Path(audit_path).write_text(json.dumps(checks,indent=2),encoding="utf-8")
        if errors:
            bad=[name for name in OUTPUTS if any(e.startswith(name+":") for e in errors)]
            raise ValidationMismatch("Independent reference rejected "+", ".join(bad)+
              ". Recheck selected samples, order, condition contrast, row-sum >=10 filter, exact specified package arguments, BH and NA handling. Recompute actual values. Never hardcode answers.")
    return validate

def verify_execution(ref,step):
    check(step.get("language")=="r","Differential benchmark requires an actual generated R script")
    check(step.get("image_id")==ref.image_id,"Reference and generated run used different Docker image identities")

def self_test():
    from tempfile import TemporaryDirectory
    n,ref=read_reference(fixture(42),True,synthetic=True,name=SYNTHETIC_NAME)
    check(n==600 and len(ref.samples)==8 and len(ref.genes)<n,"Invalid fixture")
    # Fabricated tables are ONLY a checker self-test, not DE results.
    with TemporaryDirectory() as tmp:
        path=Path(tmp)
        for name in OUTPUTS:
            p=np.linspace(.001,.9,len(ref.genes))
            arr=np.ones((len(p),len(FIELDS[name])-1));arr[:,-2]=p;arr[:,-1]=bh(p)
            ref.tables[name]=arr.copy()
            (path/name).write_bytes(tab_bytes(FIELDS[name],([g,*v] for g,v in zip(ref.genes,arr))))
        check(not compare_folder(path,ref),"Valid fixture rejected")
        (path/OUTPUTS[0]).write_text("wrong\n",encoding="utf-8")
        check(bool(compare_folder(path,ref)),"Wrong fixture accepted")
    print("PASS: DE fixture, metadata, prefilter, BH, and TSV comparison self-test (no R/Docker execution).")
