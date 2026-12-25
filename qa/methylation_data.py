"""Bounded, reviewed beta-value benchmark fixture preparation only."""
import csv
import gzip
import hashlib
import io
import math
import re
from dataclasses import dataclass,field
from pathlib import Path
import numpy as np

NAME="methylation_betas.tsv.gz"
REAL_NAME="GSE32393_series_matrix.txt.gz"
META="sample_metadata.tsv"
MISSING={"","na","nan","null","n/a"}
MAX_SOURCE=64*1024*1024
PROBE_LIMIT=1024
EPS=1e-6

@dataclass
class Data:
    genes:list
    samples:list
    groups:list
    beta:np.ndarray
    provenance:dict
    planted:dict=field(default_factory=dict)
    image_id:str=""
    tables:dict=field(default_factory=dict)
    selected:list=field(default_factory=list)
    train:list=field(default_factory=list)
    holdout:list=field(default_factory=list)
    metrics:dict=field(default_factory=dict)

def check(ok,msg):
    if not ok:raise ValueError(msg)

def tsv(header,rows):
    f=io.StringIO(newline="")
    w=csv.writer(f,delimiter="\t",lineterminator="\n")
    w.writerow(header);w.writerows(rows)
    return f.getvalue().encode()

def valid_id(s):
    return isinstance(s,str) and bool(re.fullmatch(r"[A-Za-z0-9_.-]{1,100}",s))

def beta_value(v):
    if v.strip().lower() in MISSING:return math.nan
    try:x=float(v)
    except (ValueError,OverflowError):raise ValueError("Invalid beta value in source") from None
    check(math.isfinite(x) and 0<=x<=1,"Beta values must be within [0,1] or explicitly missing")
    return x

def encode(ref):
    check(ref.beta.shape==(len(ref.genes),len(ref.samples)),"Matrix axes disagree")
    check(len(set(ref.genes))==len(ref.genes) and len(set(ref.samples))==len(ref.samples)
          and all(map(valid_id,[*ref.genes,*ref.samples])),"Invalid or duplicate IDs")
    check(len(ref.groups)==len(ref.samples) and set(ref.groups)=={"control","case"},"Invalid labels")
    check(all(ref.groups.count(c)>=12 for c in ("control","case")),"At least 12 independent samples per group")
    check(np.all(np.isnan(ref.beta)|((ref.beta>=0)&(ref.beta<=1)&np.isfinite(ref.beta))),"Invalid beta matrix")
    return gzip.compress(tsv(["probe_id",*ref.samples],
           ([g,*("NA" if np.isnan(v) else format(float(v),".17g") for v in row)]
            for g,row in zip(ref.genes,ref.beta))),mtime=0)

def fixture(seed):
    rng=np.random.default_rng(seed)
    n=96;m=512
    samples=[f"sample_{i:03d}" for i in range(n)]
    groups=np.array(["control"]*(n//2)+["case"]*(n//2))
    rng.shuffle(groups)
    genes=[f"cg{i+10000000:08d}" for i in range(m)]
    base=rng.uniform(.25,.75,m)
    beta=base[:,None]+rng.normal(0,.035,(m,n))
    beta[:40,groups=="case"]+=.24
    beta[40:80,groups=="case"]-=.24
    beta=np.clip(beta,0,1)
    beta[-12:-4,0]=np.nan
    beta[-4:]=.5
    beta[100,0]=0.;beta[101,1]=1.
    # Randomize feature IDs/position relative to hidden planted effects.
    planted={g:(1 if i<40 else -1) for i,g in enumerate(genes[:80])}
    perm=rng.permutation(m)
    names=[genes[i] for i in perm]
    ref=Data(names,samples,groups.tolist(),beta[perm],{"source":"synthetic beta matrix","fixture_seed":seed},planted)
    return encode(ref),ref

def source_matrix(path):
    """Only GSE32393 series matrix with explicit, fully matching GEO status.
    Never derive conditions from titles or sample order.
    """
    path=Path(path)
    check(path.name==REAL_NAME and path.is_file() and 0<path.stat().st_size<=MAX_SOURCE,
          "Use the original GSE32393_series_matrix.txt.gz (<=64 MiB)")
    accessions=None;status=None;dataids=None;series=False;table=False;ended=False;order=None
    names=[];values=[];seen=set()
    pattern=re.compile(r"status\s*\(\s*0\s*=\s*healthy\s*,\s*1\s*=\s*cancer\s*\)\s*:\s*([01])\s*",re.I)
    dpat=re.compile(r"dataid\s*:\s*([0-9]+)\s*",re.I)
    with gzip.open(path,"rt",encoding="utf-8-sig",newline="") as f:
        r=csv.reader(f,delimiter="\t",strict=True)
        for row in r:
            if not row:continue
            key=row[0]
            if not table:
                if key=="!Series_geo_accession":
                    series=("GSE32393" in row[1:])
                elif key=="!Sample_geo_accession":
                    check(accessions is None,"Duplicate GEO accession row")
                    accessions=row[1:]
                elif key.startswith("!Sample_characteristics_ch1"):
                    matches=[pattern.fullmatch(v.strip()) for v in row[1:]]
                    if any(matches):
                        check(all(matches) and status is None,"Status row incomplete or duplicated")
                        status=[m.group(1) for m in matches]
                    ids=[dpat.fullmatch(v.strip()) for v in row[1:]]
                    if any(ids):
                        check(all(ids) and dataids is None,"Participant dataid row incomplete/duplicated")
                        dataids=[m.group(1) for m in ids]
                elif key=="!series_matrix_table_begin":
                    check(series and accessions is not None and status is not None,"Missing series or explicit status metadata")
                    check(len(accessions)==len(status)==137 and len(set(accessions))==137 and
                          set(accessions)=={f"GSM{i}" for i in range(801706,801843)},"Unexpected GSE32393 sample IDs")
                    check(status.count("0")==23 and status.count("1")==114,"Unexpected GSE32393 group counts")
                    if dataids is not None:
                        check(len(dataids)==137 and len(set(dataids))==137,"Nonunique GEO dataid: independent samples not established")
                    header=next(r,[])
                    check(len(header)==138 and header[0]=="ID_REF" and len(set(header))==138
                          and set(header[1:])==set(accessions),"Matrix columns do not match sample metadata")
                    positions={a:i for i,a in enumerate(header)}
                    order=[positions[a] for a in accessions]
                    table=True
                else:continue
            else:
                if key=="!series_matrix_table_end":
                    ended=True;break
                check(len(row)==138 and valid_id(key) and key not in seen,"Invalid/duplicate CpG ID or malformed row")
                seen.add(key);check(len(seen)<=30000,"Source probe budget exceeded")
                names.append(key)
                values.append([beta_value(row[i]) for i in order])
    check(ended and 26000<=len(names)<=30000,"Missing/truncated expected 27k probe matrix")
    return names,accessions,["control" if v=="0" else "case" for v in status],np.asarray(values,dtype=float),dataids

def real_inputs(path,seed):
    names,samples,groups,beta,dataids=source_matrix(path)
    # Select by ID+seed only, not variance, group status, or holdout observations.
    order=sorted(range(len(names)),key=lambda i:(hashlib.sha256(f"{seed}:{names[i]}".encode()).digest(),names[i]))[:PROBE_LIMIT]
    genes=[names[i] for i in order]
    ref=Data(genes,samples,groups,beta[order],{
        "source":"GSE32393 public Illumina 27k processed beta values",
        "source_sha256":hashlib.sha256(Path(path).read_bytes()).hexdigest(),
        "original_probes":len(names),"selected_probes":len(genes),"selection_seed":seed,
        "selection":"small uniform-like SHA256-ranked probe subset independent of measured values and outcomes",
        "status_mapping":"explicit GEO status(0=healthy,1=cancer), 23 control / 114 case",
        "unique_dataids_checked":dataids is not None,
        "limitations":"within-cohort QA, no batch/age/cell mixture adjustment or independent cohort"})
    return encode(ref),ref

def full_metadata(ref):
    return tsv(["sample_id","condition"],zip(ref.samples,ref.groups))

def qc(ref):
    x=ref.beta
    detected=np.isfinite(x).sum(0)
    check(np.all(detected>0),"A sample has no observed beta values in subset")
    return np.column_stack([detected,len(ref.genes)-detected,np.nanmean(x,axis=0)])

def dmp_matrix(ref):
    b=ref.beta
    clipped=np.clip(b,EPS,1-EPS)
    m=np.log2(clipped/(1-clipped))
    # Finite input for every sample and nonconstant transformed row.
    keep=np.isfinite(m).all(1)&(np.ptp(np.where(np.isfinite(m),m,0),axis=1)>0)
    check(int(keep.sum())>=100,"Too few complete nonconstant probes")
    control=np.asarray(ref.groups)=="control"
    a=b[keep][:,control].mean(1);c=b[keep][:,~control].mean(1)
    lfc=m[keep][:,~control].mean(1)-m[keep][:,control].mean(1)
    return [g for g,k in zip(ref.genes,keep) if k],np.column_stack([a,c,c-a,lfc])

def split_for_classifier(ref,seed):
    rng=np.random.default_rng(seed+193)
    perm=rng.permutation(len(ref.samples))
    # Opaque shuffled sample identifiers; keep GEO mapping only in private QA provenance.
    original=[ref.samples[int(i)] for i in perm]
    samples=[f"s_{i:03d}" for i in range(len(original))]
    groups=[ref.groups[int(i)] for i in perm]
    dst=Data(list(ref.genes),samples,groups,ref.beta[:,perm],
             {**ref.provenance,"sample_id_mapping":dict(zip(samples,original)),
              "holdout_selection":"seeded stratified 25% in each group; outcomes never staged"},
             dict(ref.planted))
    groups_arr=np.asarray(groups)
    for group in ("control","case"):
        idx=np.flatnonzero(groups_arr==group)
        n=max(2,int(round(len(idx)*.25)))
        dst.holdout.extend(int(i) for i in rng.choice(idx,n,replace=False))
    dst.holdout.sort()
    dst.train=sorted(set(range(len(samples)))-set(dst.holdout))
    check(set(dst.train).isdisjoint(dst.holdout) and len(dst.train)+len(dst.holdout)==len(samples),"Split invalid")
    return encode(dst),dst

def train_features(ref):
    x=ref.beta[:,ref.train]
    y=np.asarray(ref.groups)[ref.train]
    eligible=np.isfinite(x).all(1)&(np.ptp(np.where(np.isfinite(x),x,0),axis=1)>0)
    ids=np.flatnonzero(eligible)
    check(len(ids)>=50,"Fewer than 50 complete nonconstant training probes")
    score=np.abs(x[ids][:,y=="case"].mean(1)-x[ids][:,y=="control"].mean(1))
    ranked=sorted(zip(ids,score),key=lambda v:(-v[1],ref.genes[v[0]]))[:50]
    return [(ref.genes[i],float(s)) for i,s in ranked]

def train_metadata(ref):
    return tsv(["sample_id","condition"],((ref.samples[i],ref.groups[i]) for i in ref.train))

def holdout_ids(ref):
    return tsv(["sample_id"],((ref.samples[i],) for i in ref.holdout))

def accuracy(ref,predictions):
    truth={ref.samples[i]:ref.groups[i] for i in ref.holdout}
    check(set(truth)==set(predictions),"Prediction IDs differ from held-out samples")
    correct={g:sum(predictions[s]==g for s,t in truth.items() if t==g)
             for g in ("control","case")}
    sizes={g:sum(t==g for t in truth.values()) for g in correct}
    return {"accuracy":sum(correct.values())/len(truth),
            "balanced_accuracy":sum(correct[g]/sizes[g] for g in correct)/2,
            "holdout_count":len(truth),"per_group_correct":correct,"per_group_total":sizes}
