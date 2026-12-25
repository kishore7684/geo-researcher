"""Single-cell QA: independent arithmetic and isolated Scanpy reference/inspection."""
import csv
import gzip
import hashlib
import io
import json
import math
import random
import shutil
from pathlib import Path
from dataclasses import dataclass, field

import numpy as np

TASK="singlecell"
TITLE="Single-cell QC, normalization, HVG, PCA, graph, Leiden and UMAP acceptance"
NAME="singlecell_counts.tsv.gz"
REAL_NAME="GSE67602_Joost_et_al_expression.txt.gz"
OUTPUTS=("cell_qc.tsv","processed.h5ad","umap.png")
QC=["cell_id","total_counts","n_genes","pct_mt","pct_ercc","retained"]
PROFILES=["single_cell"]
MAX_OUTPUT=64*1024*1024
MAX_CELLS=320
MAX_GENES=40000
MIN_RETAINED=100
HVG=200
PCS=20

@dataclass
class Reference:
    samples:list
    cells:list
    genes:list
    counts:np.ndarray
    norm:np.ndarray
    qc:list
    provenance:dict
    image_id:str=""
    snapshot:dict=field(default_factory=dict)
    reference_folder:Path|None=None
    cached_digest:str=""
    cached_snapshot:dict=field(default_factory=dict)

def check(ok,msg):
    if not ok:raise ValueError(msg)

def tsv_bytes(header,rows):
    s=io.StringIO(newline="")
    w=csv.writer(s,delimiter="\t",lineterminator="\n")
    w.writerow(header);w.writerows(rows)
    return s.getvalue().encode()

def valid_id(v):
    return isinstance(v,str) and 0<len(v)<=200 and not any(ord(c)<32 or c in '\"' for c in v) and bool(v.strip())

def fixture(seed):
    rng=np.random.default_rng(seed)
    cells=[f"cell_{i:03d}" for i in range(240)]
    genes=[f"gene_{i:04d}" for i in range(590)]+["mt-"+str(i) for i in range(5)]+["ERCC-"+str(i) for i in range(5)]
    mean=rng.uniform(.1,1.3,len(genes))
    means=np.tile(mean,(len(cells),1))
    for i in range(3):means[i*78:(i+1)*78,i*60:(i+1)*60]+=6
    means*=rng.uniform(.65,1.6,(len(cells),1))
    x=rng.poisson(means).astype(np.int32)
    # Six low-quality cells; a few rare genes below min_cells.
    x[-6:,:]=0;x[-6:,0:5]=1;x[-6:,-1]=3
    x[:,580:590]=0;x[0,580:590]=1
    raw=gzip.compress(tsv_bytes(["gene_id"]+cells,([g,*row] for g,row in zip(genes,x.T))),mtime=0)
    return raw,{"source":"synthetic count fixture (3 simulated marker blocks, 6 low-complexity cells)","seed":seed}

def real_subset(path,seed):
    path=Path(path)
    check(path.name==REAL_NAME and path.is_file() and 0<path.stat().st_size<=32*1024*1024,
          "Use the original GSE67602 supplementary file with its documented filename")
    out=io.StringIO(newline="")
    w=csv.writer(out,delimiter="\t",lineterminator="\n")
    with gzip.open(path,"rt",encoding="utf-8-sig",newline="") as f:
        r=csv.reader(f,delimiter="\t",strict=True)
        header=next(r,[])
        check(len(header)==1423 and header[0] in ("Gene\\Cell","Gene/Cell","gene_id"),
              "Expected GSE67602 genes-by-cells header and 1422 cells")
        cells=header[1:]
        check(len(set(cells))==len(cells) and all(map(valid_id,cells)),"Invalid cell identifiers")
        chosen=sorted(random.Random(seed).sample(range(len(cells)),MAX_CELLS))
        selected=[cells[i] for i in chosen]
        w.writerow(["gene_id"]+selected)
        seen=set()
        for row in r:
            check(len(row)==len(header),"Inconsistent source row width")
            g=row[0];check(valid_id(g) and g not in seen,"Invalid or duplicate gene identifier")
            seen.add(g);check(len(seen)<=MAX_GENES,"Source feature budget exceeded")
            vals=[row[i+1] for i in chosen]
            check(all(v.isascii() and v.isdigit() and len(v)<=10 and int(v)<=2147483647 for v in vals),
                  "Selected columns must contain nonnegative integer counts")
            w.writerow([g,*vals])
    check(len(seen)>=201,"Insufficient features")
    h=hashlib.sha256()
    with path.open("rb") as f:
        for chunk in iter(lambda:f.read(1024*1024),b""):h.update(chunk)
    return gzip.compress(out.getvalue().encode(),mtime=0),{
        "source":"GSE67602 Joost et al. reviewed count supplement","original_file":str(path),
        "original_sha256":h.hexdigest(),"original_cells":1422,"selected_cells":selected,
        "source_features":len(seen),"selection":"reproducible uniform cell subset, original order, all feature rows retained",
        "seed":seed,"units":"researcher-reviewed nonnegative count matrix; unit provenance not inferred"}

def read_reference(raw,compressed,provenance=None):
    stream=gzip.GzipFile(fileobj=io.BytesIO(raw)) if compressed else io.BytesIO(raw)
    with io.TextIOWrapper(stream,encoding="utf-8-sig",newline="") as f:
        reader=csv.reader(f,delimiter="\t",strict=True)
        header=next(reader,[])
        cells=header[1:]
        check(bool(header) and header[0]=="gene_id" and MIN_RETAINED<=len(cells)<=MAX_CELLS and
              len(set(cells))==len(cells) and all(map(valid_id,cells)),"Invalid benchmark cell axis")
        rows=[];genes=[];seen=set()
        for row in reader:
            check(len(row)==len(header) and valid_id(row[0]) and row[0] not in seen,"Malformed or duplicate gene row")
            seen.add(row[0]);genes.append(row[0])
            check(len(genes)<=MAX_GENES,"Feature budget exceeded")
            vals=row[1:]
            check(all(v.isascii() and v.isdigit() and len(v)<=10 and int(v)<=2147483647 for v in vals),"Invalid source count")
            rows.append(np.array(vals,dtype=np.int32))
    n=len(genes);check(n>=201,"Too few source genes")
    x=np.stack(rows).T
    ercc=np.array([g.upper().startswith("ERCC-") for g in genes])
    endogenous=x[:,~ercc];end_genes=np.asarray(genes)[~ercc]
    mt=np.array([g.upper().startswith("MT-") for g in end_genes])
    total=endogenous.sum(1,dtype=np.int64);detected=(endogenous>0).sum(1)
    et=x[:,ercc].sum(1,dtype=np.int64);all_total=total+et
    percent_mt=np.divide(100.*endogenous[:,mt].sum(1,dtype=np.int64),total,out=np.zeros(len(cells)),where=total>0)
    percent_ercc=np.divide(100.*et,all_total,out=np.zeros(len(cells)),where=all_total>0)
    first=detected>=20
    keep=(endogenous[first]>0).sum(0)>=3
    filtered=endogenous[first][:,keep]
    nonzero=filtered.sum(1,dtype=np.int64)>0
    retained=first.copy();retained[first]=nonzero
    counts=filtered[nonzero].copy()
    check(counts.shape[0]>=MIN_RETAINED and counts.shape[1]>=201,"Too few retained cells/genes for this benchmark")
    norm=np.log1p(counts.astype(np.float64)*10000/counts.sum(1,dtype=np.int64)[:,None]).astype(np.float32)
    qc=[(c,int(total[i]),int(detected[i]),float(percent_mt[i]),float(percent_ercc[i]),int(retained[i])) for i,c in enumerate(cells)]
    ref=Reference(cells,list(np.asarray(cells)[retained]),list(end_genes[keep]),counts,norm,qc,provenance or {})
    return n,ref

def objective(name,ref):
    task=(
        "Agent task: One Python script using Scanpy 1.11.5 and AnnData. Read /inputs/singlecell_counts.tsv.gz, TSV gene_id rows, cell columns, reviewed integer counts. "
        "Preserve exact IDs/order; transpose cells x genes, CSR sparse. ERCC=case-insensitive ERCC- prefix; MT=MT- prefix. "
        "QC all input cells: total_counts and n_genes (>0) excluding ERCC, pct_mt=100*MT/endogenous total, pct_ercc=100*ERCC/all counts; zero denominator ->0. "
        "Remove ERCC; retain cells n_genes>=20 then genes in >=3 retained cells then nonzero cells. QC retained=final 0/1. "
        "Store unmodified filtered counts in layers['counts']; X float32; sc.pp.normalize_total target_sum=10000; log1p. "
        "sc.pp.highly_variable_genes flavor='seurat', n_top_genes=200,n_bins=20,subset=False. "
        "sc.pp.pca n_comps=20,mask_var='highly_variable',zero_center=True,svd_solver='arpack',random_state=0. "
        "sc.pp.neighbors n_neighbors=15,n_pcs=20,use_rep='X_pca',metric='euclidean',transformer=None,random_state=0. "
        "sc.tl.leiden resolution=.5,flavor='igraph',directed=False,n_iterations=2,random_state=0; sc.tl.umap random_state=0,init_pos='spectral',min_dist=.5,spread=1. "
        "Save full retained AnnData compressed gzip as /work/processed.h5ad, /work/cell_qc.tsv and /work/umap.png colored by Leiden. No labels invented."
    )
    contract={"mode":"single_script","files":[{"name":"cell_qc.tsv","table":{"columns":QC,"rows":len(ref.samples)}},{"name":"processed.h5ad"},{"name":"umap.png"}]}
    return task+"\nOutput contract: "+json.dumps(contract,separators=(",",":"))

def load_snapshot(path):
    path=Path(path)
    check(path.is_file() and not path.is_symlink() and 0<path.stat().st_size<=MAX_OUTPUT,"Missing or oversized trusted snapshot")
    with np.load(path,allow_pickle=False) as data:
        keys={"cells","genes","counts","norm","hvg","pca","variance","graph","distances","umap","labels"}
        check(set(data.files)==keys,"Invalid snapshot contents")
        return {k:data[k] for k in keys}

def matrix_error(a,b):
    denom=max(float(np.linalg.norm(b)),1e-12)
    return float(np.linalg.norm(a-b))/denom

def pca_check(s,ref):
    # Independent algebra: compare the centered sample Gram matrix's leading
    # rank-20 representation, not arbitrary PC eigenvector signs.
    hvg=s["hvg"]
    check(hvg.dtype==bool and hvg.shape==(len(ref.genes),) and hvg.sum()>=PCS+1,"Invalid HVG mask")
    x=ref.norm[:,hvg].astype(np.float64)
    x-=x.mean(0)
    gram=x@x.T
    vals,vectors=np.linalg.eigh(gram)
    vals=vals[::-1];vectors=vectors[:,::-1]
    expected=(vectors[:,:PCS]*vals[:PCS])@vectors[:,:PCS].T
    p=s["pca"].astype(np.float64)
    check(p.shape==(len(ref.cells),PCS) and np.isfinite(p).all(),"Invalid PCA coordinates")
    check(matrix_error(p@p.T,expected)<=0.015,"PCA geometry differs from independent centered log-count PCA")
    check(np.allclose(s["variance"],vals[:PCS]/vals.sum(),rtol=.015,atol=1e-5),"Explained PCA variance differs")

def basic_snapshot(s,ref):
    check(s["cells"].tolist()==ref.cells and s["genes"].tolist()==ref.genes,"Retained IDs/order differ")
    check(np.array_equal(s["counts"],ref.counts),"Raw counts layer differs from selected input counts")
    check(s["norm"].shape==ref.norm.shape and np.isfinite(s["norm"]).all() and
          np.allclose(s["norm"],ref.norm,rtol=2e-5,atol=2e-6),"Incorrect normalized log1p expression")
    pca_check(s,ref)
    n=len(ref.cells)
    g=s["graph"];d=s["distances"];u=s["umap"];lab=s["labels"]
    check(g.shape==d.shape==(n,n) and np.isfinite(g).all() and np.isfinite(d).all(),"Invalid graph dimensions")
    check(np.all(g>=0) and np.all(g<=1.00001) and np.allclose(g,g.T,atol=1e-5) and
          np.allclose(np.diag(g),0,atol=1e-5) and np.all(g.sum(1)>0),"Invalid neighbor connectivities")
    check(np.all(d>=0) and np.all(d.sum(1)>0),"Invalid neighbor distances")
    check(u.shape==(n,2) and np.isfinite(u).all() and np.ptp(u,axis=0).min()>1e-6,"Invalid or collapsed UMAP")
    check(lab.shape==(n,) and all(bool(str(v).strip()) for v in lab),"Missing cluster assignments")

def ari(a,b):
    _,i=np.unique(a,return_inverse=True);_,j=np.unique(b,return_inverse=True)
    t=np.zeros((i.max()+1,j.max()+1),dtype=np.int64);np.add.at(t,(i,j),1)
    def pairs(v):return int(np.sum(v*(v-1)//2))
    total=len(i)*(len(i)-1)/2
    x=pairs(t.sum(0));y=pairs(t.sum(1));p=pairs(t);expect=x*y/total
    den=(x+y)/2-expect
    return (p-expect)/den if den else 1.0

def neighbors(x,n=10):
    d=((x[:,None,:]-x[None,:,:])**2).sum(-1)
    np.fill_diagonal(d,np.inf)
    return np.argsort(d,axis=1,kind="stable")[:,:n]

def compare_snapshots(s,ref):
    basic_snapshot(s,ref);r=ref.snapshot
    check(np.array_equal(s["hvg"],r["hvg"]),"Scanpy Seurat HVG selection differs from trusted reference")
    g=s["graph"];rg=r["graph"];a=g>0;b=rg>0
    check((a&b).sum()/max((a|b).sum(),1)>=.95 and matrix_error(g,rg)<=.10,"Neighbor graph differs from reference")
    check(matrix_error(s["distances"],r["distances"])<=.15,"Neighbor distance matrix differs from reference")
    check(ari(s["labels"],r["labels"])>=.90,"Leiden partition differs from reference (label permutation allowed)")
    n1=neighbors(s["umap"]);n2=neighbors(r["umap"])
    overlap=np.mean([len(set(a)&set(b))/len(a) for a,b in zip(n1,n2)])
    check(overlap>=.70,"UMAP neighborhood overlap with trusted reference below 70%")

def qc_compare(path,ref):
    path=Path(path);check(path.is_file() and 0<path.stat().st_size<=2*1024*1024 and not path.is_symlink(),"Missing/unsafe QC table")
    with path.open(encoding="utf-8-sig",newline="") as f:
        r=csv.reader(f,delimiter="\t",strict=True)
        check(next(r,[])==QC,"QC header mismatch")
        seen=set();want={x[0]:x[1:] for x in ref.qc}
        for row in r:
            check(len(row)==len(QC) and row[0] in want and row[0] not in seen,"Invalid/duplicate QC cell")
            seen.add(row[0]);vals=[float(v) for v in row[1:]];exp=want[row[0]]
            check(all(math.isfinite(v) for v in vals),"Nonfinite QC")
            check(vals[0]==exp[0] and vals[1]==exp[1] and vals[4]==exp[4] and np.allclose(vals[2:4],exp[2:4],rtol=2e-5,atol=1e-6),"QC totals, detected genes, percentages or retention mismatch")
        check(seen==set(want),"Missing QC rows")

def png_check(path):
    from PIL import Image
    path=Path(path);check(path.is_file() and not path.is_symlink() and 0<path.stat().st_size<=16*1024*1024,"Missing/unsafe UMAP PNG")
    with Image.open(path) as im:
        check(im.format=="PNG" and 100<=im.width<=4096 and 100<=im.height<=4096,"Invalid UMAP image")
        im.verify()
    with Image.open(path) as im:check(any(hi>lo for lo,hi in im.convert("RGB").getextrema()),"Blank UMAP image")

def _oracle_run(root,source_file,image_id):
    from backend.services import dynamic_executor as ex
    root=Path(root);root.mkdir()
    inputs=root/"inputs";inputs.mkdir();prev=root/"empty_previous";prev.mkdir()
    scripts=root/"script";scripts.mkdir();out=root/"out";out.mkdir();out.chmod(0o777)
    shutil.copyfile(source_file,inputs/Path(source_file).name)
    script=scripts/"oracle.py";shutil.copyfile(Path(__file__).with_name("singlecell_oracle.py"),script)
    rc,tail=ex.docker_execute(inputs,prev,script,out,root/"execution.log",image=image_id)
    check(rc==0,"Offline Scanpy reference/inspection failed; see "+str(root/"execution.log"))
    return out

def write_reference(folder,ref,raw):
    from backend.services import dynamic_executor as ex
    from backend.services.dependency_manager import DependencyManager
    folder=Path(folder);folder.mkdir()
    ref.reference_folder=folder
    raw_file=folder/NAME;raw_file.write_bytes(raw)
    (folder/"cell_qc.tsv").write_bytes(tsv_bytes(QC,ref.qc))
    base=ex.preflight()
    print("Preparing approved Scanpy dependency image (reused if cached)",flush=True)
    dep=DependencyManager(ex.IMAGE,base,PROFILES,folder)
    ref.image_id=dep.ensure(PROFILES)
    print("Running independent Scanpy reference in offline Docker",flush=True)
    results=_oracle_run(folder/"oracle",raw_file,ref.image_id)
    ref.snapshot=load_snapshot(results/"snapshot.npz")
    basic_snapshot(ref.snapshot,ref)
    check(ref.snapshot["hvg"].sum()>=HVG,"Reference HVG selection failed")
    (folder/"provenance.json").write_text(json.dumps({**ref.provenance,"image_id":ref.image_id,"dependencies":dep.records,
        "retained_cells":len(ref.cells),"retained_genes":len(ref.genes)},indent=2),encoding="utf-8")

def inspect_h5ad(path,ref):
    path=Path(path)
    check(path.is_file() and not path.is_symlink() and 0<path.stat().st_size<=MAX_OUTPUT,"Missing or oversized H5AD")
    digest=hashlib.sha256(path.read_bytes()).hexdigest()
    if digest==ref.cached_digest and ref.cached_snapshot:return ref.cached_snapshot
    check(ref.reference_folder is not None and bool(ref.image_id),"Reference not ready")
    from uuid import uuid4
    source_root=ref.reference_folder/("inspect_"+uuid4().hex[:12])
    results=_oracle_run(source_root,path,ref.image_id)
    s=load_snapshot(results/"snapshot.npz")
    ref.cached_digest=digest;ref.cached_snapshot=s
    return s

def compare_folder(folder,ref):
    folder=Path(folder);errors=[]
    for name,fn in (
        ("cell_qc.tsv",lambda:qc_compare(folder/"cell_qc.tsv",ref)),
        ("processed.h5ad",lambda:compare_snapshots(inspect_h5ad(folder/"processed.h5ad",ref),ref)),
        ("umap.png",lambda:png_check(folder/"umap.png"))):
        try:fn()
        except (ValueError,OSError,UnicodeError,csv.Error,KeyError) as exc:errors.append(name+": "+str(exc)[:220])
    return errors

def validator(ref,checks,audit_path):
    from backend.services.agent_runtime import ValidationMismatch
    def validate(out):
        errors=compare_folder(out,ref)
        checks.append({"check":len(checks)+1,"passed":not errors,"errors":errors})
        Path(audit_path).write_text(json.dumps(checks,indent=2),encoding="utf-8")
        if errors:
            parts=[]
            if any(x.startswith("cell_qc.tsv") for x in errors):parts.append("QC: all original cells; endogenous totals, detected genes, MT/endogenous and ERCC/all fractions, final retention.")
            if any(x.startswith("processed.h5ad") for x in errors):parts.append("H5AD: check IDs, raw counts layer, normalized float32 X, exact HVG/PCA/graph/Leiden/UMAP settings, write compressed.")
            if any(x.startswith("umap.png") for x in errors):parts.append("Save actual nonblank UMAP PNG colored by Leiden.")
            raise ValidationMismatch("Independent single-cell QA rejected outputs. "+" ".join(parts)+" Correct the implementation from input; never invent results.")
    return validate

def verify_execution(ref,step):
    check(step.get("language")=="python" and step.get("image_id")==ref.image_id,"Generated script did not use the approved reference Scanpy image")

def self_test():
    raw,_=fixture(42);n,ref=read_reference(raw,True)
    check(n==600 and len(ref.samples)==240 and len(ref.cells)==234,"Fixture dimensions/filters wrong")
    check(np.allclose(np.expm1(ref.norm.astype(float)).sum(1),10000,rtol=1e-6),"Normalization wrong")
    check(ari(["0","0","1","1"],["a","a","b","b"])==1,"ARI label permutation wrong")
    check(ari(["0","0","1","1"],["a","b","a","b"])<0,"ARI mismatch detection wrong")
    print("PASS: independent single-cell QC, count filtering, normalization and partition checker (no Docker/API)")
