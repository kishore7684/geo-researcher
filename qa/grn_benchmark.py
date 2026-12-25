"""GRNBoost2 acceptance: trusted reference plus independent synthetic truth.

Fixture construction and the oracle are QA-only, outside the generated-code mounts.
"""
import csv
import gzip
import hashlib
import io
import json
import math
import shutil
from dataclasses import dataclass,field
from pathlib import Path

import numpy as np
from qa import singlecell_benchmark as scqa

TASK="grn"
TITLE="GRNBoost2 gene regulatory network acceptance"
NAME="grn_expression.tsv.gz"
TF_FILE="tf_names.txt"
OUTPUTS=("grn_edges.tsv","tf_summary.tsv")
EDGE_HEADER=["TF","target","importance"]
SUMMARY_HEADER=["TF","n_targets","total_importance","max_importance"]
PROFILES=["grn"]
MAX_OUTPUT=2*1024*1024
MODEL_SEED=42
# Example mouse TF panel for a small real-data *QA* inference, not a complete
# transcription-factor catalogue or a claim of validated interactions.
MOUSE_TFS=("Trp63","Klf4","Klf5","Grhl3","Sox9","Gata3","Lef1","Runx1",
           "Cebpa","Myc","Fos","Jun","Stat3","Egr1","Irf6","Tfap2a","Tfap2c",
           "Sox4","Sox6","Foxn1","Tcf7l2","Nfkb1","Atf3","Junb")

@dataclass
class Reference:
    samples:list
    genes:list
    tfs:list
    provenance:dict
    planted:dict=field(default_factory=dict)
    image_id:str=""
    edges:dict=field(default_factory=dict)
    truth_score:float|None=None

def check(ok,msg):
    if not ok:raise ValueError(msg)

def tsv(header,rows):
    out=io.StringIO(newline="")
    w=csv.writer(out,delimiter="\t",lineterminator="\n")
    w.writerow(header);w.writerows(rows)
    return out.getvalue().encode()

def encode_matrix(cells,genes,x):
    check(x.shape==(len(cells),len(genes)) and np.isfinite(x).all() and (x>=0).all(),
          "Invalid expression matrix")
    check(100<=len(cells)<=320 and 10<=len(genes)<=100,"Benchmark matrix outside bounded dimensions")
    check(len(set(cells))==len(cells) and len(set(genes))==len(genes) and
          all(map(scqa.valid_id,[*cells,*genes])),"Duplicate or invalid IDs")
    return gzip.compress(tsv(["cell_id",*genes],
                ([cell,*map(lambda v:format(float(v),".10g"),row)] for cell,row in zip(cells,x))),mtime=0)

def fixture(seed):
    rng=np.random.default_rng(seed)
    cells=[f"cell-{i:03d}" for i in range(240)]
    tfs=[f"TF_{i:02d}" for i in range(5)]
    targets=[f"gene_{i:03d}" for i in range(30)]
    # Arbitrarily permuted planted parent mapping, never exposed to the model.
    parents=rng.permutation(np.repeat(np.arange(len(tfs)),6))
    x=rng.uniform(.2,4.0,(len(cells),len(tfs)))
    signals=np.column_stack([.5+1.4*x[:,j]**1.3+rng.uniform(0,.25,len(cells)) for j in parents])
    noise=rng.uniform(.2,4.0,(len(cells),6))
    genes=[*tfs,*targets,*[f"noise_{i:02d}" for i in range(6)]]
    matrix=np.column_stack([x,signals,noise])
    perm=rng.permutation(len(genes))
    genes=[genes[i] for i in perm]
    raw=encode_matrix(cells,genes,matrix[:,perm])
    return raw,Reference(cells,genes,tfs,{"source":"synthetic nonnegative continuous expression; independent TF inputs with planted nonlinear targets and noise",
                  "fixture_seed":seed,"model_seed":MODEL_SEED},
                 {g:tfs[j] for g,j in zip(targets,parents)})

def read_tf_list(path):
    if path is None:return list(MOUSE_TFS)
    path=Path(path);check(path.is_file() and 0<path.stat().st_size<=256*1024,"Invalid TF list file")
    names=[x.strip() for x in path.read_text(encoding="utf-8-sig").splitlines() if x.strip()]
    check(3<=len(names)<=5000 and len(set(names))==len(names) and all(map(scqa.valid_id,names)),
          "TF list must be unique gene IDs, one per line")
    return names

def real_inputs(path,seed,tf_list=None):
    raw,prov=scqa.real_subset(path,seed)
    _,ref=scqa.read_reference(raw,True,prov)
    reviewed=read_tf_list(tf_list)
    # Use exact identifiers and measured, nonconstant TFs. No guessing gene aliases.
    # Select up to 16 TFs and 64 other variable genes deterministically to bound runtime.
    index={g:i for i,g in enumerate(ref.genes)}
    expr=ref.norm.astype(np.float64)
    variance=expr.var(0)
    eligible=[g for g in reviewed if g in index and variance[index[g]]>1e-8]
    check(len(eligible)>=3,"Fewer than 3 measured nonconstant TFs match exact gene IDs; provide an appropriate --tf-list")
    tfs=sorted(eligible,key=lambda g:(-variance[index[g]],g))[:16]
    exclude=set(reviewed)
    targets=sorted((g for g in ref.genes if g not in exclude and variance[index[g]]>1e-8),
                   key=lambda g:(-variance[index[g]],g))[:64]
    check(len(targets)>=20,"Fewer than 20 nonconstant target genes")
    genes=tfs+targets
    x=expr[:,[index[g] for g in genes]]
    final=encode_matrix(ref.cells,genes,x)
    provenance={**prov,"model_seed":MODEL_SEED,"expression":"QC-filtered, library size 10000, log1p; no further normalization",
                "tf_source":str(tf_list) if tf_list else "explicit example mouse TF panel (QA only)",
                "requested_tf_count":len(reviewed),"matching_tf_count":len(eligible),
                "selected_tfs":tfs,"selected_targets":targets,
                "selection":"highest variance measured nonconstant TFs (max 16) and other genes (max 64), stable ties",
                "selected_expression_sha256":hashlib.sha256(final).hexdigest()}
    if tf_list:provenance["tf_list_sha256"]=hashlib.sha256(Path(tf_list).read_bytes()).hexdigest()
    return final,Reference(ref.cells,genes,tfs,provenance)

def extra_inputs(ref):
    return {TF_FILE:("\n".join(ref.tfs)+"\n").encode()}

def objective(name,ref):
    task=(
      "Agent task: Infer a transcription factor-target association network from /inputs/grn_expression.tsv.gz "
      "(tab-separated already prepared nonnegative expression, cells=rows, first column cell_id is index, genes=columns; preserve exact names). "
      "Read explicit TF IDs from /inputs/tf_names.txt (one per line); no extra TFs, no normalization or filtering. "
      "Use Arboreto 0.1.6: import dask; set dask.config.set({'dataframe.query-planning': False}) before importing arboreto.algo.grnboost2. "
      "Use distributed LocalCluster(n_workers=1,threads_per_worker=1,processes=False,protocol='inproc',dashboard_address=None) and Client; "
      "call grnboost2(expression_data=the_dataframe,tf_names=tf_list,client_or_address=client,seed=42,verbose=False), close client/cluster. "
      "Keep all positive-importance edges, no self edges; save /work/grn_edges.tsv with TF,target,importance sorted descending importance, then TF,target ascending. "
      "For every supplied TF (including zero edges), save /work/tf_summary.tsv: TF,n_targets,total_importance,max_importance; zero for empty. "
      "Both TSV header, no index. No plots, SCENIC, or causal claims."
    )
    contract={"mode":"single_script","files":[
        {"name":OUTPUTS[0],"table":{"columns":EDGE_HEADER}},
        {"name":OUTPUTS[1],"table":{"columns":SUMMARY_HEADER,"rows":len(ref.tfs),"key":"TF","keys":ref.tfs}}]}
    return task+"\nOutput contract: "+json.dumps(contract,separators=(",",":"))

def read_edges(path,ref):
    path=Path(path)
    check(path.is_file() and not path.is_symlink() and 0<path.stat().st_size<=MAX_OUTPUT,"Missing/oversized edge table")
    result={};tfset=set(ref.tfs);genes=set(ref.genes);previous=None
    with path.open(encoding="utf-8-sig",newline="") as f:
        reader=csv.reader(f,delimiter="\t",strict=True)
        check(next(reader,[])==EDGE_HEADER,"Edge table header must be TF, target, importance")
        for row in reader:
            check(len(row)==3,"Malformed edge row")
            tf,target,weight=row
            check(tf in tfset and target in genes and tf!=target,"Unknown TF/target or self-edge")
            key=(tf,target);check(key not in result,"Duplicate directed edge")
            v=float(weight);check(math.isfinite(v) and v>0,"Importance must be finite and strictly positive")
            sort=(-v,tf,target)
            check(previous is None or previous<=sort,"Edge ordering must be descending importance then TF,target")
            previous=sort;result[key]=v
    check(bool(result),"No positive-importance edges")
    check(set(t for _,t in result)==genes,"Missing inferred targets")
    return result

def summarize(edges,tfs):
    groups={tf:[] for tf in tfs}
    for (tf,target),value in edges.items():groups[tf].append(value)
    return {tf:(len(vals),math.fsum(vals),max(vals,default=0.0)) for tf,vals in groups.items()}

def recovery(edges,planted):
    if not planted:return None
    top={}
    for (tf,target),v in edges.items():
        rank=(-v,tf)
        if target not in top or rank<top[target]:top[target]=rank
    return sum(target in top and top[target][1]==tf for target,tf in planted.items())/len(planted)

def read_summary(path,ref,edges):
    path=Path(path)
    check(path.is_file() and not path.is_symlink() and 0<path.stat().st_size<=MAX_OUTPUT,"Missing/oversized TF summary")
    expected=summarize(edges,ref.tfs);seen=set()
    with path.open(encoding="utf-8-sig",newline="") as f:
        reader=csv.reader(f,delimiter="\t",strict=True)
        check(next(reader,[])==SUMMARY_HEADER,"TF summary header mismatch")
        for row in reader:
            check(len(row)==4 and row[0] in expected and row[0] not in seen,"Unexpected or duplicate TF summary row")
            tf=row[0];seen.add(tf)
            vals=[float(v) for v in row[1:]];want=expected[tf]
            check(all(math.isfinite(v) and v>=0 for v in vals),"Invalid TF summary value")
            check(vals[0]==want[0] and all(math.isclose(a,b,rel_tol=1e-6,abs_tol=1e-8) for a,b in zip(vals[1:],want[1:])),
                  "TF summary does not match the edge table")
    check(seen==set(expected),"Missing TF summary row")

def compare_folder(folder,ref):
    folder=Path(folder);errors=[]
    try:
        candidate=read_edges(folder/OUTPUTS[0],ref)
        check(bool(ref.edges),"Independent reference absent")
        check(set(candidate)==set(ref.edges),"Positive-edge identities differ from trusted GRNBoost2 reference")
        # Compare raw importances, not ranks alone or normalized importance.
        check(all(math.isclose(candidate[k],v,rel_tol=1e-5,abs_tol=1e-8) for k,v in ref.edges.items()),
              "GRNBoost2 importance differs from seeded reference")
        score=recovery(candidate,ref.planted)
        if score is not None:
            check(score>=.80,"Planted top-TF recovery below 80%")
        read_summary(folder/OUTPUTS[1],ref,candidate)
    except (ValueError,OSError,UnicodeError,csv.Error,OverflowError) as exc:
        errors.append(str(exc)[:300])
    return errors

def _oracle_run(root,raw,ref):
    from backend.services import dynamic_executor as ex
    root.mkdir();inputs=root/"inputs";inputs.mkdir()
    prev=root/"empty_previous";prev.mkdir();scripts=root/"script";scripts.mkdir()
    out=root/"out";out.mkdir();out.chmod(0o777)
    (inputs/NAME).write_bytes(raw)
    for name,data in extra_inputs(ref).items():(inputs/name).write_bytes(data)
    script=scripts/"oracle.py";shutil.copyfile(Path(__file__).with_name("grn_oracle.py"),script)
    rc,_=ex.docker_execute(inputs,prev,script,out,root/"execution.log",image=ref.image_id)
    check(rc==0,"Offline GRNBoost2 reference failed; see "+str(root/"execution.log"))
    return out

def write_reference(folder,ref,raw):
    from backend.services import dynamic_executor as ex
    from backend.services.dependency_manager import DependencyManager
    folder=Path(folder);folder.mkdir()
    base=ex.preflight()
    print("Preparing approved GRN dependency image (reused if cached)",flush=True)
    dep=DependencyManager(ex.IMAGE,base,PROFILES,folder);ref.image_id=dep.ensure(PROFILES)
    print("Running independent GRNBoost2 reference in offline Docker",flush=True)
    out=_oracle_run(folder/"oracle",raw,ref)
    ref.edges=read_edges(out/OUTPUTS[0],ref);ref.truth_score=recovery(ref.edges,ref.planted)
    check(ref.truth_score is None or ref.truth_score>=.80,"Synthetic truth recovery too low in the reference; live LLM not called")
    (folder/"tf_summary.tsv").write_bytes(tsv(SUMMARY_HEADER,((tf,*v) for tf,v in summarize(ref.edges,ref.tfs).items())))
    (folder/"provenance.json").write_text(json.dumps({**ref.provenance,"reference_image_id":ref.image_id,
          "dependency_environments":dep.records,"reference_edges":len(ref.edges),
          "planted_top_tf_accuracy":ref.truth_score,"planted_mapping":ref.planted},indent=2),encoding="utf-8")

def validator(ref,checks,audit_path):
    from backend.services.agent_runtime import ValidationMismatch
    def validate(out):
        errors=compare_folder(out,ref)
        checks.append({"check":len(checks)+1,"passed":not errors,"errors":errors})
        Path(audit_path).write_text(json.dumps(checks,indent=2),encoding="utf-8")
        if errors:
            raise ValidationMismatch("Independent GRN QA rejected the files. "+ " ".join(errors)+
                ". Use the exact prepared expression and TF list, GRNBoost2 with fixed seed, one in-process worker, retain all positive edges; recompute summary. Never invent or hardcode values.")
    return validate

def verify_execution(ref,step):
    check(step.get("language")=="python" and step.get("image_id")==ref.image_id,
          "Generated GRN script did not execute in the approved reference image")

def self_test():
    raw,ref=fixture(42)
    check(len(ref.genes)==41 and len(ref.samples)==240 and len(ref.planted)==30,"Fixture dimensions")
    check(fixture(42)[0]==raw and fixture(43)[0]!=raw,"Fixture reproducibility")
    edges={(tf,target):1.0 for target,tf in ref.planted.items()}
    check(recovery(edges,ref.planted)==1.0,"Synthetic truth score")
    check(summarize(edges,ref.tfs)[ref.tfs[0]]==(6,6.0,1.0),"Summary arithmetic")
    wrong={(ref.tfs[(ref.tfs.index(tf)+1)%5],target):1.0 for target,tf in ref.planted.items()}
    check(recovery(wrong,ref.planted)==0,"Wrong network accepted")
    print("PASS: GRN fixture reproducibility, planted TF recovery and independent summary arithmetic (no Docker/API)")
