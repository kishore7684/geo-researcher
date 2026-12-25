"""Held-out methylation classifier benchmark: dynamic code, private independent QA."""
import csv
import json
import math
import shutil
from pathlib import Path
import numpy as np
from qa import methylation_data as md

TASK="methylation-classifier"
TITLE="Research-only methylation random forest prediction QA"
NAME=md.NAME
OUTPUTS=("selected_probes.tsv","predictions.tsv")
FIELDS=(["probe_id","score"],["sample_id","predicted_group","prob_case"])
MAX_OUTPUT=2*1024*1024
PROFILES=[]
check=md.check

def fixture(seed):
    return md.split_for_classifier(md.fixture(seed)[1],seed)

def real_inputs(path,seed):
    return md.split_for_classifier(md.real_inputs(path,seed)[1],seed)

def extra_inputs(ref):
    return {"train_labels.tsv":md.train_metadata(ref),"holdout_samples.tsv":md.holdout_ids(ref)}

def objective(name,ref):
    task=(
      "Agent task: In ONE Python script train a research-only methylation classifier. "
      "Read /inputs/methylation_betas.tsv.gz (TSV, probe_id index, sample columns, NA missing; "
      "pandas keep_default_na=False,na_values=['NA'],float_precision='round_trip'). Transpose to samples x probes. "
      "Read /inputs/train_labels.tsv (sample_id,condition) and /inputs/holdout_samples.tsv (sample_id). "
      "Validate unique IDs and disjoint complete split. Use training rows in label file order. "
      "Using TRAIN ONLY retain probes complete and nonconstant in training; score=abs(mean_case-mean_control). "
      "Sort descending score then ascending probe ID; select exactly first 50. Save selected_probes.tsv in this order. "
      "Impute held-out missing selected values with training medians only. No normalization. "
      "Fit sklearn RandomForestClassifier(n_estimators=128,max_features='sqrt',random_state=42,n_jobs=1,class_weight='balanced') "
      "on training features in ranked order as float array; predict held-out rows only; probability from predict_proba "
      "column matching class 'case'. Write predictions.tsv with original held-out IDs, predicted_group and prob_case. "
      "Write full precision TSVs with headers, no row index, under /work. Do not infer held-out labels or claim diagnostic validity."
    )
    contract={"mode":"single_script","files":[{"name":OUTPUTS[0],"table":{"columns":FIELDS[0],"rows":50}},
        {"name":OUTPUTS[1],"table":{"columns":FIELDS[1],"rows":len(ref.holdout),
          "key":"sample_id","keys":[ref.samples[i] for i in ref.holdout]}}]}
    return task+"\nOutput contract: "+json.dumps(contract,separators=(",",":"))

def rows(path,header):
    p=Path(path)
    check(p.is_file() and not p.is_symlink() and 0<p.stat().st_size<=MAX_OUTPUT,"Missing or unsafe output")
    with p.open(encoding="utf-8-sig",newline="") as f:
        r=csv.reader(f,delimiter="\t",strict=True)
        check(next(r,[])==header,"Incorrect TSV header/order")
        for row in r:
            check(len(row)==len(header),"Wrong row width")
            yield row

def read_outputs(folder,ref):
    folder=Path(folder)
    selected=[]
    for g,s in rows(folder/OUTPUTS[0],FIELDS[0]):
        v=float(s);check(math.isfinite(v) and 0<=v<=1,"Invalid training probe score")
        selected.append((g,v))
    expected=md.train_features(ref)
    check([g for g,_ in selected]==[g for g,_ in expected],"Selected training probes or rank incorrect (check training-only selection)")
    check(np.allclose([s for _,s in selected],[s for _,s in expected],rtol=1e-7,atol=1e-10),"Training probe score differs")
    predictions={}
    ids={ref.samples[i] for i in ref.holdout}
    for s,g,p in rows(folder/OUTPUTS[1],FIELDS[1]):
        check(s in ids and s not in predictions,"Unknown or duplicate held-out sample")
        v=float(p)
        check(math.isfinite(v) and 0<=v<=1,"Invalid probability")
        check(g==("case" if v>=.5 else "control"),"Prediction inconsistent with probability")
        predictions[s]=(g,v)
    check(set(predictions)==ids,"Missing held-out samples")
    metrics=md.accuracy(ref,{s:v[0] for s,v in predictions.items()})
    check(not ref.planted or metrics["balanced_accuracy"]>=.90,"Synthetic balanced accuracy below 90%")
    return {"selected":selected,"predictions":predictions},metrics

def write_reference(folder,ref,raw):
    from backend.services import dynamic_executor as ex
    folder.mkdir();inputs=folder/"inputs";inputs.mkdir();prev=folder/"empty_previous";prev.mkdir()
    scripts=folder/"script";scripts.mkdir();out=folder/"out";out.mkdir();out.chmod(0o777)
    (inputs/NAME).write_bytes(raw)
    for name,data in extra_inputs(ref).items():(inputs/name).write_bytes(data)
    script=scripts/"reference.py";shutil.copyfile(Path(__file__).with_name("methylation_classifier_reference.py"),script)
    ref.image_id=ex.preflight()
    print("Computing independent held-out methylation classifier reference (offline Docker)",flush=True)
    rc,_=ex.docker_execute(inputs,prev,script,out,folder/"reference.log",image=ref.image_id)
    check(rc==0,"Offline classifier reference failed; inspect "+str(folder/"reference.log"))
    ref.tables,ref.metrics=read_outputs(out,ref)
    # Truth and provenance never mounted into either container.
    (folder/"holdout_truth.tsv").write_bytes(md.tsv(["sample_id","condition"],
                                   ((ref.samples[i],ref.groups[i]) for i in ref.holdout)))
    (folder/"provenance.json").write_text(json.dumps({**ref.provenance,"image_id":ref.image_id,
        "train_count":len(ref.train),"holdout_count":len(ref.holdout),"metrics":ref.metrics},indent=2),encoding="utf-8")

def compare_folder(folder,ref):
    try:
        got,_=read_outputs(folder,ref)
        check(set(ref.tables)==set(got),"Missing independent reference")
        for s,(label,p) in got["predictions"].items():
            expected,q=ref.tables["predictions"][s]
            check(label==expected and np.isclose(p,q,rtol=1e-7,atol=1e-8),
                  "Held-out prediction differs from independent random forest")
        return []
    except (ValueError,OSError,UnicodeError,csv.Error) as exc:return [str(exc)[:300]]

def validator(ref,checks,audit_path):
    from backend.services.agent_runtime import ValidationMismatch
    def validate(out):
        errors=compare_folder(out,ref)
        checks.append({"check":len(checks)+1,"passed":not errors,"errors":errors})
        Path(audit_path).write_text(json.dumps(checks,indent=2),encoding="utf-8")
        if errors:raise ValidationMismatch("Independent methylation classifier QA rejected results. "+" ".join(errors)+
          ". Check training-only features, exact training and feature order, training median, fixed random forest parameters and class mapping. Never hardcode predictions.")
    return validate

def verify_execution(ref,step):
    check(step.get("language")=="python" and step.get("image_id")==ref.image_id,
          "Expected generated Python script in reference image")

def metrics_for_candidate(folder,ref):return read_outputs(folder,ref)[1]

def self_test():
    raw,ref=fixture(42)
    check(len(ref.train)==72 and len(ref.holdout)==24,"Unexpected split")
    ranked=md.train_features(ref)
    check(len(ranked)==50 and len(set(g for g,_ in ranked))==50,"Feature ranks")
    check(all(g in ref.planted for g,_ in ranked),"Fixture planted feature recovery")
    ref.beta[:,ref.holdout]=0
    check(md.train_features(ref)==ranked,"Feature selection leaked held-out values")
    check(md.accuracy(ref,{ref.samples[i]:ref.groups[i] for i in ref.holdout})["balanced_accuracy"]==1,"Metric arithmetic")
    check(fixture(42)[0]==raw,"Fixture seed")
    print("PASS: independent split, training-only feature ranks, held-out isolation, accuracy arithmetic (no Docker/API)")
