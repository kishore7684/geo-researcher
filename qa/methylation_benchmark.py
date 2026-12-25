"""Independent methylation QC + unadjusted limma DMP acceptance case."""
import csv
import json
import shutil
from pathlib import Path
import numpy as np
from qa import methylation_data as md
from qa.differential_benchmark import read_table,bh

TASK="methylation"
TITLE="Processed DNA methylation QC and limma differential methylation QA"
NAME=md.NAME
OUTPUTS=("methylation_qc.tsv","dmp_results.tsv")
FIELDS={OUTPUTS[0]:["sample_id","n_observed","n_missing","mean_beta"],
        OUTPUTS[1]:["probe_id","mean_beta_control","mean_beta_case","delta_beta","logFC_M","t","p_value","fdr"]}
MAX_OUTPUT=2*1024*1024
PROFILES=[]
check=md.check
fixture=md.fixture
real_inputs=md.real_inputs

def extra_inputs(ref):return {md.META:md.full_metadata(ref)}

def objective(name,ref):
    retained,_=md.dmp_matrix(ref)
    task=(
      "Agent task: In ONE R script analyze processed DNA methylation beta values from /inputs/methylation_betas.tsv.gz "
      "(gzip TSV, probe_id first column, sample columns; NA missing, betas in [0,1]). "
      "Read /inputs/sample_metadata.tsv; align exactly sample_id, condition levels control then case. No raw-count methods or further normalization. "
      "For ALL input probes compute each sample n_observed (nonmissing), n_missing, mean_beta (ignore NA). Save methylation_qc.tsv. "
      "For differential methylation clip beta to [1e-6,1-1e-6] ONLY for M=log2(beta/(1-beta)). "
      "Retain complete nonconstant M-value rows; no other filters. "
      "limma lmFit(M,model.matrix(~condition)) then eBayes(trend=FALSE,robust=FALSE), "
      "topTable coef=2,number=Inf,sort.by='none',adjust.method='BH'. "
      "For each retained probe report mean_beta_control,mean_beta_case and delta_beta=case-control using original unclipped beta, "
      "logFC_M from limma logFC, moderated t, p_value=P.Value,fdr=adj.P.Val. Exact probe IDs; all retained rows; "
      "write both full precision TSVs with header under /work, NA for missing, no row index. No plots or clinical claims."
    )
    contract={"mode":"single_script","files":[{"name":OUTPUTS[0],"table":{"columns":FIELDS[OUTPUTS[0]],"rows":len(ref.samples)}},
                 {"name":OUTPUTS[1],"table":{"columns":FIELDS[OUTPUTS[1]],"rows":len(retained)}}]}
    return task+"\nOutput contract: "+json.dumps(contract,separators=(",",":"))

def read_outputs(folder,ref):
    genes,means=md.dmp_matrix(ref)
    q=read_table(Path(folder)/OUTPUTS[0],ref.samples,FIELDS[OUTPUTS[0]])
    d=read_table(Path(folder)/OUTPUTS[1],genes,FIELDS[OUTPUTS[1]])
    check(np.allclose(q,md.qc(ref),rtol=1e-7,atol=1e-9),"Sample QC differs from independent beta arithmetic")
    check(np.allclose(d[:,:4],means,rtol=1e-6,atol=1e-8),"Beta means/delta/M-value coefficient differs from independent arithmetic")
    check(np.isfinite(d).all() and np.all((d[:,-2:]>=0)&(d[:,-2:]<=1)),"Invalid/missing moderated statistics")
    check(np.allclose(bh(d[:,-2]),d[:,-1],rtol=1e-6,atol=1e-300),"FDR differs from independent BH")
    if ref.planted:
        idx={g:i for i,g in enumerate(genes)}
        # Strong simulated effects: significant with the correct direction.
        hit=sum(g in idx and d[idx[g],-1]<.05 and np.sign(d[idx[g],2])==sign for g,sign in ref.planted.items())
        check(hit/len(ref.planted)>=.90,"Planted DMP recovery below 90%")
    return {OUTPUTS[0]:q,OUTPUTS[1]:d}

def write_reference(folder,ref,raw):
    from backend.services import dynamic_executor as ex
    folder.mkdir();inputs=folder/"inputs";inputs.mkdir();prev=folder/"empty_previous";prev.mkdir()
    scripts=folder/"script";scripts.mkdir();out=folder/"out";out.mkdir();out.chmod(0o777)
    (inputs/NAME).write_bytes(raw)
    for name,data in extra_inputs(ref).items():(inputs/name).write_bytes(data)
    script=scripts/"reference.R";shutil.copyfile(Path(__file__).with_name("methylation_reference.R"),script)
    ref.image_id=ex.preflight()
    print("Computing independent methylation limma reference (offline Docker)",flush=True)
    rc,_=ex.docker_execute(inputs,prev,script,out,folder/"reference.log",image=ref.image_id)
    check(rc==0,"Offline limma reference failed; inspect "+str(folder/"reference.log"))
    ref.tables=read_outputs(out,ref)
    (folder/"provenance.json").write_text(json.dumps({**ref.provenance,"image_id":ref.image_id,
       "retained_probes":len(ref.tables[OUTPUTS[1]]),"planted_directions":ref.planted,
       "design":"unadjusted two-group limma on clipped-logit M values"},indent=2),encoding="utf-8")

def compare_folder(folder,ref):
    try:
        got=read_outputs(folder,ref)
        check(set(ref.tables)==set(OUTPUTS),"Trusted reference absent")
        d=got[OUTPUTS[1]];r=ref.tables[OUTPUTS[1]]
        for j,k in enumerate(FIELDS[OUTPUTS[1]][1:]):
            check(np.allclose(d[:,j],r[:,j],rtol=1e-5,atol=1e-300 if k in ("p_value","fdr") else 1e-8),
                  "limma reference mismatch: "+k)
        return []
    except (ValueError,OSError,UnicodeError,csv.Error) as exc:return [str(exc)[:300]]

def validator(ref,checks,audit_path):
    from backend.services.agent_runtime import ValidationMismatch
    def validate(out):
        errors=compare_folder(out,ref)
        checks.append({"check":len(checks)+1,"passed":not errors,"errors":errors})
        Path(audit_path).write_text(json.dumps(checks,indent=2),encoding="utf-8")
        if errors:raise ValidationMismatch("Independent methylation QA rejected outputs. "+" ".join(errors)+
          ". Recalculate QC on all probes, M-values only after clipping, complete nonconstant rows and limma case-control contrast. Use original beta for delta. Never invent values.")
    return validate

def verify_execution(ref,step):
    check(step.get("language")=="r" and step.get("image_id")==ref.image_id,"Expected generated R script in reference image")

def self_test():
    raw,ref=fixture(42);genes,means=md.dmp_matrix(ref)
    check(len(ref.genes)==512 and len(ref.samples)==96 and len(genes)==500,"Fixture/filter dimensions")
    check(np.isfinite(means).all() and np.allclose(means[:,1]-means[:,0],means[:,2]),"Beta arithmetic")
    check(np.all(md.qc(ref)[:,0]+md.qc(ref)[:,1]==512),"QC counts")
    check(fixture(42)[0]==raw and fixture(43)[0]!=raw,"Fixture seed")
    print("PASS: independent methylation fixture, QC, clipping and beta/M-value contrasts (no R/Docker/API)")
