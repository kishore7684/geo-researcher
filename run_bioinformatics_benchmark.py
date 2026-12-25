"""Real-data acceptance cases for GEO Researcher's general agent.

Place in repository root. Uses a disposable workspace and trusted validation hook.
Run --self-test to test the checker, --synthetic for a live control case, or
--input PATH to test a real GSE60450 count table with the same acceptance contract.
"""
import argparse
import csv
import gzip
import hashlib
import io
import json
import math
import os
from pathlib import Path
import random
import secrets
import shutil
import sys
import tempfile
import time
from datetime import datetime
from uuid import uuid4

FIELDS = ["sample_id", "library_size", "detected_genes", "zero_count_pct"]
GENE_ID = "EntrezGeneID"
ANNOTATIONS = {"Length"}
MAX_INPUT = 32 * 1024 * 1024
MAX_CELLS = 5_000_000

def check(ok, message):
    if not ok:
        raise ValueError(message)

def read_reference(raw, compressed):
    """Independent stdlib calculation; never imports or executes agent code."""
    stream = gzip.GzipFile(fileobj=io.BytesIO(raw)) if compressed else io.BytesIO(raw)
    with io.TextIOWrapper(stream, encoding="utf-8-sig", newline="") as f:
        reader = csv.reader(f, delimiter="\t")
        header = next(reader, [])
        check(header and len(header) == len(set(header)) and all(header), "Input header missing, duplicate or empty")
        check(GENE_ID in header and ANNOTATIONS.issubset(header), "Input needs documented EntrezGeneID and Length columns")
        ids = [i for i, name in enumerate(header) if name != GENE_ID and name not in ANNOTATIONS]
        samples = [header[i] for i in ids]
        check(0 < len(samples) <= 1000, "Invalid sample count for this benchmark")
        totals = [0] * len(samples)
        detected = [0] * len(samples)
        seen = set()
        gi = header.index(GENE_ID)
        for row in reader:
            check(len(row) == len(header), "Inconsistent input row width")
            gene = row[gi]
            check(gene.strip() and gene not in seen, "Missing or duplicate gene identifier")
            check((len(seen)+1)*len(samples) <= MAX_CELLS, "Input exceeds benchmark validation budget")
            seen.add(gene)
            for j, i in enumerate(ids):
                s = row[i].strip()
                check(s.isascii() and s.isdigit() and len(s) <= 12, "Invalid nonnegative integer count")
                n = int(s)
                totals[j] += n
                detected[j] += n > 0
        check(seen, "No genes")
        return len(seen), [
            dict(sample_id=s, library_size=totals[j], detected_genes=detected[j],
                 zero_count_pct=100*(len(seen)-detected[j])/len(seen))
            for j, s in enumerate(samples)
        ]

def table_bytes(rows):
    out = io.StringIO(newline="")
    writer = csv.DictWriter(out, fieldnames=FIELDS, delimiter="\t", lineterminator="\n")
    writer.writeheader()
    writer.writerows(rows)
    return out.getvalue().encode("utf-8")

def compare(raw, reference):
    # Exact sample IDs and integer metrics. Two-decimal rounding of percentage allowed.
    expected = {row["sample_id"]: row for row in reference}
    errors, observed = [], set()
    if len(raw) > 2 * 1024 * 1024:
        return ["QC output exceeds 2 MiB"]
    try:
        reader = csv.DictReader(io.StringIO(raw.decode("utf-8-sig")), delimiter="\t")
        check(reader.fieldnames == FIELDS, "Expected TSV columns in order: " + ", ".join(FIELDS))
        for row in reader:
            check(None not in row and all(v is not None for v in row.values()), "Malformed QC row")
            sample = row["sample_id"]
            if sample in observed:
                errors.append("Duplicate sample: " + sample)
                continue
            observed.add(sample)
            if sample not in expected:
                errors.append("Unexpected sample: " + sample)
                continue
            for field in FIELDS[1:]:
                try:
                    actual = float(row[field])
                    target = expected[sample][field]
                    valid = math.isfinite(actual) and (abs(actual-target) <= .01000001 if field == "zero_count_pct" else actual == target)
                    if field == "zero_count_pct":
                        valid = valid and 0 <= actual <= 100
                    if not valid:
                        errors.append(f"{sample}: {field}: expected {target}, got {row[field]}")
                except (ValueError, OverflowError):
                    errors.append(f"{sample}: {field}: not numeric")
            if len(errors) >= 30:
                break
        errors.extend("Missing sample: "+s for s in sorted(set(expected)-observed))
    except (ValueError, UnicodeError, csv.Error) as exc:
        errors.append(str(exc))
    return errors[:50]

def validation_feedback(errors):
    """Only metric identities and public definitions enter model context.
    Never interpolate numerical reference values or arbitrary output cells."""
    hints = {
        "library_size": "Sum each sample column across every original gene row.",
        "detected_genes": "Count strictly positive counts down each sample column.",
        "zero_count_pct": "Divide each sample's zero-count total by the number of original gene rows, not the number of sample columns. For a genes-by-samples matrix X, use 100 * (X == 0).mean(axis=0). Percentage must be in [0,100]; no clipping.",
    }
    failed = [field for field in FIELDS[1:] if any(f": {field}:" in e for e in errors)]
    return ("Independent numerical validator rejected the computed artifact. "
            + " ".join(field + ": " + hints[field] for field in failed)
            + (" Check exact header and sample IDs as well." if not failed else "")
            + " Recompute from the original input; do not hardcode values or modify the validator.")

def reference_validator(reference, checks, audit_path):
    """Host-only independent acceptance. Keep the detailed audit outside mounts."""
    from backend.services.agent_runtime import ValidationMismatch
    def validate(out):
        artifact=Path(out)/"sample_qc.tsv"
        errors=(["QC output exceeds 2 MiB"] if artifact.stat().st_size>2*1024*1024
                else compare(artifact.read_bytes(),reference))
        checks.append({"check":len(checks)+1,"passed":not errors,"errors":errors})
        audit_path.write_text(json.dumps(checks,indent=2),encoding="utf-8")
        if errors:
            raise ValidationMismatch(validation_feedback(errors))
    return validate

def fixture(seed):
    rng = random.Random(seed)
    cols = ["sample-A", "sample-B", "sample-C", "sample-D"]
    out=io.StringIO(newline="")
    w=csv.writer(out, delimiter="\t", lineterminator="\n")
    w.writerow([GENE_ID,"Length"]+cols)
    for g in range(1,101):
        w.writerow([g,rng.randrange(200,5000)]+
                   [0 if rng.random()<p else rng.randrange(1,1000) for p in (.1,.3,.6,.9)])
    return gzip.compress(out.getvalue().encode(), mtime=0)

def self_test():
    sample = b"EntrezGeneID\tLength\tX-1\tY_2\n1\t1000\t0\t3\n2\t1200\t5\t0\n3\t2000\t7\t0\n"
    n, ref = read_reference(sample, False)
    check(n == 3 and ref[0]["library_size"] == 12 and ref[0]["detected_genes"] == 2
          and ref[1]["library_size"] == 3 and ref[1]["detected_genes"] == 1, "Reference calculation incorrect")
    check(not compare(table_bytes(ref), ref), "Correct candidate rejected")
    rounded = [dict(r, zero_count_pct=round(r["zero_count_pct"],2)) for r in ref]
    check(not compare(table_bytes(rounded),ref), "Correct rounded percentage rejected")
    for wrong in (
        [dict(ref[0], library_size=4212),ref[1]],
        [dict(ref[0], detected_genes=3),ref[1]],
        [dict(ref[0], zero_count_pct=0),ref[1]],
        [dict(ref[0], sample_id="gene1"),ref[1]],
        [ref[0]], [ref[0],ref[0],ref[1]],
        [dict(ref[0], zero_count_pct=float("nan")),ref[1]],
    ):
        check(compare(table_bytes(wrong),ref), "Wrong result accepted")
    for bad in (sample.replace(b"\t0\t3",b"\t-1\t3"),sample.replace(b"\t0\t3",b"\t0.5\t3"),
                sample.replace(b"\n2\t",b"\n1\t")):
        try:read_reference(bad,False)
        except ValueError:pass
        else:raise AssertionError("Invalid input accepted")
    check(read_reference(fixture(14),True)[0]==100, "Compressed fixture failed")
    print("PASS: independent reference, valid candidate, rounded candidate, seven invalid-candidate cases, three invalid-input cases, gzip fixture.")

def objective(name, reference=None):
    task = (f"Agent task: Compute per-sample RNA-seq count quality control from /inputs/{name}. "
            "This is a tab-separated table with header on the first line, EntrezGeneID gene identifiers, "
            "Length annotation, and all other columns sample counts. Handle gzip if needed. "
            "Preserve exact sample names; reject missing, negative or fractional counts. "
            "Each sample is an input column, each gene is an input row. Aggregate down each sample column, not across a gene row. "
            "Across genes, calculate each sample's library size (sum of counts), detected genes "
            "(number of counts strictly greater than zero), and zero-count percentage "
            "(100 times the fraction of zero counts in each sample column, denominator = number of original gene rows, not the number of samples). Exclude EntrezGeneID and Length "
            "from sample calculations. Use the original unfiltered counts, no normalization or imputation. "
            "Return one final TSV file named sample_qc.tsv with exact columns in this order: "
            "sample_id, library_size, detected_genes, zero_count_pct. Each sample appears exactly once. "
            "Save the TSV under /work in the one executable stage. No plots or additional analysis needed. "
            "Use actual data and execute the code, never invent outputs.")


    # Only structural expectations (public sample identifiers), not numeric
    # reference values, enter the agent. Numbers remain in independent compare().
    table={"columns":FIELDS}
    if reference is not None:
        table["rows"]=len(reference)
        if len(reference)<=256:
            table.update(key="sample_id",keys=[r["sample_id"] for r in reference])
    contract={"mode":"single_script","files":[{"name":"sample_qc.tsv","table":table}]}
    # Respect existing objective-size limits for wide real datasets.
    encoded=json.dumps(contract,separators=(",",":"),ensure_ascii=False)
    if len(task)+len(encoded)+20>3900:
        table.pop("key",None);table.pop("keys",None)
        encoded=json.dumps(contract,separators=(",",":"),ensure_ascii=False)
    return task+"\nOutput contract: "+encoded

def run(args, folder, name, raw, genes, ref, case=None):
    from backend.services import workspace_objective
    from backend.services.workspace_store import Store, TERMINAL
    from backend.services.workspace_queue import Queue, cleanup
    from backend.services.execution_state import read_state
    from backend.services.research_bundle import safe_path
    task=getattr(case,"TASK","expression") if case else "qc"
    if task=="differential":
        # The independent oracle must complete before making a paid API call.
        case.write_reference(folder/"reference",ref)
    elif task in ("singlecell","grn","methylation","methylation-classifier"):
        case.write_reference(folder/"reference",ref,raw)
    store = Store(folder/"isolated_workspace")
    # Scoped invite for a fresh disposable QA store. Production user DB is never opened.
    previous = os.environ.get("GEO_WORKSPACE_INVITE")
    invite = secrets.token_urlsafe(24)
    password = secrets.token_urlsafe(24)
    try:
        os.environ["GEO_WORKSPACE_INVITE"] = invite
        store.register("bioqa",password,invite)
    finally:
        if previous is None:os.environ.pop("GEO_WORKSPACE_INVITE",None)
        else:os.environ["GEO_WORKSPACE_INVITE"] = previous
    owner = store.auth(store.login("bioqa",password)["token"])
    obj = case.objective(name,ref) if case else objective(name,ref)
    sample_count=len(ref.samples) if case else len(ref)
    output_names=case.OUTPUTS if case else ("sample_qc.tsv",)
    if task!="differential":
        check(workspace_objective.route(obj)["kind"]=="agent",
              "General Agent Engine upgrade not active; install it before running this case")
    else:
        # This is an isolated QA-only reviewed fixture. The public admission
        # route for unreviewed differential-expression requests remains blocked.
        from backend.services import agent_runtime
        check(agent_runtime.requested(obj),"General Agent Engine upgrade not active")
    p = store.create_project(owner,case.TITLE if case else "RNA-seq QC acceptance benchmark","",obj)
    store.upload(owner,p["id"],name,raw)
    if task in ("enrichment","grn","methylation","methylation-classifier","atac","chip"):
        for extra_name,extra_raw in case.extra_inputs(ref).items():
            store.upload(owner,p["id"],extra_name,extra_raw)
    if task=="differential":
        store.upload(owner,p["id"],case.META,case.metadata_bytes(ref))
        job=case.submit(store,owner,p["id"],args.resource,ref)
    else:
        job = workspace_objective.submit(store,owner,p["id"],getattr(case,"PROFILES",[]),args.resource,0)
    root = store.job_dir(job)/"run"
    details = {"job_id":job["id"],"job_directory":str(root),"input_name":name,
               "input_sha256":hashlib.sha256(raw).hexdigest(),"genes":genes,"samples":sample_count,
               "benchmark":task,
               "objective":obj,"source":"synthetic" if args.synthetic else "user-supplied real matrix",
               "resource":args.resource}
    # Persist the validator reference outside Docker mounts and outside agent prompts.
    if task=="differential":
        details.update(input_samples=ref.input_samples,selected_samples=ref.samples,
                       control=ref.control,treatment=ref.treatment,retained_genes=len(ref.genes),
                       reference_image_id=ref.image_id)
    elif task=="singlecell":
        details.update(retained_cells=len(ref.cells),retained_genes=len(ref.genes),
                       reference_image_id=ref.image_id,dependency_profiles=case.PROFILES,provenance=ref.provenance)
    elif task=="grn":
        details.update(tf_count=len(ref.tfs),reference_image_id=ref.image_id,
                       dependency_profiles=case.PROFILES,reference_edges=len(ref.edges),
                       planted_top_tf_accuracy=ref.truth_score,provenance=ref.provenance,
                       extra_input_sha256={k:hashlib.sha256(v).hexdigest() for k,v in case.extra_inputs(ref).items()})
    elif task in ("methylation","methylation-classifier"):
        details.update(reference_image_id=ref.image_id,provenance=ref.provenance,
                       extra_input_sha256={k:hashlib.sha256(v).hexdigest() for k,v in case.extra_inputs(ref).items()})
        if task=="methylation-classifier":
            details.update(train_count=len(ref.train),holdout_count=len(ref.holdout),reference_metrics=ref.metrics)
        else:
            details.update(retained_probes=len(ref.tables["dmp_results.tsv"]))
    elif case:
        case.write_reference(folder/"reference",ref)
        if task in ("atac","chip"):
            details.update(peaks_a=len(ref.a),peaks_b=len(ref.b),annotation_genes=len(ref.genes),
                           provenance=ref.provenance,
                           extra_input_sha256={k:hashlib.sha256(v).hexdigest() for k,v in case.extra_inputs(ref).items()})
        if task=="enrichment":
            details.update(gene_sets=len(ref.sets),foreground_genes=len(ref.foreground),
                           null_draws=case.NULL_DRAWS,provenance=ref.provenance,
                           extra_input_sha256={k:hashlib.sha256(v).hexdigest() for k,v in case.extra_inputs(ref).items()})
    else:(folder/"reference.tsv").write_bytes(table_bytes(ref))
    (folder/"job_info.json").write_text(json.dumps(details,indent=2),encoding="utf-8")
    if task in ("atac","chip"):
        print("Job:",job["id"],"Peaks A:",len(ref.a),"Peaks B:",len(ref.b),"Annotation genes:",len(ref.genes),flush=True)
    elif task=="enrichment":
        print("Job:",job["id"],"Ranked genes:",genes,"Gene sets:",len(ref.sets),flush=True)
    else:
        print("Job:",job["id"],"Genes:",genes,"Samples:",sample_count,flush=True)
    checks=[]
    validator=case.validator(ref,checks,folder/"numerical_checks.json") if case else reference_validator(ref,checks,folder/"numerical_checks.json")
    queue=Queue(store,final_validators={job["id"]:validator})
    queue.start()
    started=time.monotonic()
    interrupted=False
    try:
        last=""
        while True:
            current=store.job(owner,job["id"])
            state={}
            if (root/"state.json").is_file():
                try:state=read_state(root)
                except OSError:pass
            label=current["status"]+" "+state.get("stage","")
            if label!=last:
                print(label,flush=True)
                last=label
            if current["status"] in TERMINAL:break
            if time.monotonic()-started>=args.timeout:
                interrupted=True
                raise TimeoutError("Benchmark polling timeout")
            time.sleep(1)
        details.update(job_status=current["status"],error=current.get("error"),
                       completed=state.get("completed"),total=state.get("total"),
                       steps=state.get("steps",[]),agent_mode=state.get("agent_mode"),agent_plan=state.get("agent_plan",[]),
                       agent_plan_attempts=state.get("agent_plan_attempts",[]),
                       independent_checks=checks)
        if current["status"]!="executed_unvalidated":
            last_step=state.get("steps",[])[-1] if state.get("steps") else {}
            numeric_failure=last_step.get("independent_validation")=="failed" and current["status"]=="failed"
            details.update(verdict="FAIL_NUMERICAL" if numeric_failure else "INCOMPLETE" if current["status"]=="infrastructure_error" else "EXECUTION_FAILED",
                           errors=checks[-1]["errors"] if numeric_failure and checks else [current.get("error") or "Job did not complete"])
            return details
        check(state.get("completed")==state.get("total"), "Incomplete stage execution")
        check(state.get("agent_mode")=="single_script" and len(state.get("agent_plan",[]))==1,
              "Atomic agent route not active; expected one executable stage")
        check(not state.get("agent_plan_attempts"), "Atomic task unexpectedly called the planner")
        check(bool(checks) and checks[-1]["passed"], "Independent validator did not accept the final output")
        successes=[s for s in state.get("steps",[]) if s.get("status")=="passed_execution" and
                   s.get("generator") in ("llm","llm_retry_same_script") and s.get("stage","").startswith("agent_")]
        check(successes, "No successful LLM-generated stage")
        check(any(s.get("stage")==state["agent_plan"][-1]["id"] for s in successes),
              "Final planned stage did not execute as generated code")
        check(successes[-1].get("independent_validation")=="passed", "Final stage lacks independent acceptance")
        if task in ("differential","singlecell","grn","methylation","methylation-classifier"):case.verify_execution(ref,successes[-1])
        if task in ("atac","chip"):check(successes[-1].get("language")=="python","Expected generated Python script")
        stage=successes[-1]["stage"]
        names={a.get("name") for a in successes[-1].get("artifacts",[])}
        check(set(output_names).issubset(names), "Final stage omitted required benchmark artifacts")
        if case:
            target=folder/"candidate";target.mkdir()
            for filename in output_names:
                artifact,_=safe_path(root,"previous/"+stage+"/"+filename)
                check(artifact.stat().st_size<=case.MAX_OUTPUT,"Benchmark output too large")
                shutil.copyfile(artifact,target/filename)
            errors=case.compare_folder(target,ref)
            if task=="methylation-classifier" and not errors:
                details["heldout_metrics"]=case.metrics_for_candidate(target,ref)
        else:
            artifact,_=safe_path(root,"previous/"+stage+"/sample_qc.tsv")
            check(artifact.stat().st_size<=2*1024*1024, "QC output too large")
            candidate=artifact.read_bytes()
            (folder/"candidate.tsv").write_bytes(candidate)
            errors=compare(candidate,ref)
        details.update(verdict="FAIL_NUMERICAL" if errors else "PASS",
                       errors=errors,elapsed_seconds=round(time.monotonic()-started,2))
        return details
    except (ValueError,TimeoutError,KeyboardInterrupt) as exc:
        details.update(verdict="INCOMPLETE" if interrupted or isinstance(exc,KeyboardInterrupt) else "FAIL_CONTRACT",
                       errors=[str(exc) or "Interrupted"],elapsed_seconds=round(time.monotonic()-started,2))
        return details
    finally:
        # Cancellation uses the same managed job controls and only this job's Docker labels.
        try:
            current=store.job(owner,job["id"])
            if current["status"] not in TERMINAL:
                store.cancel(owner,job["id"])
        finally:
            queue.shutdown()
            if store.job(owner,job["id"])["status"] not in TERMINAL:
                try:cleanup(job["id"])
                except Exception as e:print("Check cancellation cleanup:",e,file=sys.stderr)

def main():
    p=argparse.ArgumentParser(description=__doc__)
    choice=p.add_mutually_exclusive_group(required=True)
    choice.add_argument("--input",type=Path,help="Local input for selected task (count matrix or reviewed DESeq2 result for enrichment)")
    choice.add_argument("--latest-real-de",action="store_true",help="Use latest real GSE60450 PASS for enrichment")
    choice.add_argument("--synthetic",action="store_true",help="Run live model with seeded known-count fixture")
    choice.add_argument("--self-test",action="store_true",help="Offline reference-validator self-test")
    p.add_argument("--task",choices=["qc","expression","differential","enrichment","singlecell","grn","methylation","methylation-classifier","atac","chip"],default="qc",help="Acceptance case (default: count QC)")
    p.add_argument("--reviewed-gse60450",action="store_true",
                   help="Confirm documented GSE60450 luminal stage/replicate mapping for differential QA")
    p.add_argument("--reviewed-gse67602",action="store_true",help="Confirm the supplied GSE67602 matrix has reviewed count units and genes-by-cells orientation")
    p.add_argument("--reviewed-gse32393",action="store_true",help="Confirm reviewed GSE32393 processed beta values and GEO sample status")
    p.add_argument("--peak-b",type=Path,help="Second reviewed peak set for real ATAC or ChIP QA")
    p.add_argument("--gtf",type=Path,help="Matching GENCODE-style gene annotation for real ATAC or ChIP QA")
    p.add_argument("--reviewed-intervals",action="store_true",help="Confirm both peak sets and gene annotation use the same GRCh38 assembly")
    p.add_argument("--assembly",choices=["GRCh38"],help="Reviewed assembly for real peak QA (GRCh38 only)")
    p.add_argument("--tf-list",type=Path,help="Reviewed gene IDs, one TF per line, for real GRN QA (optional)")
    p.add_argument("--gene2go",type=Path,help="Local NCBI gene2go.gz for mouse GO enrichment QA")
    p.add_argument("--gmt",type=Path,action="append",default=[],help="Local authorized Entrez GMT, repeat for multiple collections")
    p.add_argument("--seed",type=int,default=60450)
    p.add_argument("--resource",choices=["small","standard","large"],default="standard")
    p.add_argument("--timeout",type=int,default=1800)
    args=p.parse_args()
    case=None
    if args.task=="expression":
        try:
            from qa import expression_benchmark as case
            from PIL import Image
        except ImportError as exc:
            p.error("Expression QA requires NumPy and Pillow in the host venv: "+str(exc))
    elif args.task=="differential":
        try:
            from qa import differential_benchmark as case
        except ImportError as exc:
            p.error("Differential QA requires NumPy in the host venv: "+str(exc))
    elif args.task=="singlecell":
        try:
            from qa import singlecell_benchmark as case
            from PIL import Image
        except ImportError as exc:
            p.error("Single-cell QA requires NumPy and Pillow in the host venv: "+str(exc))
    elif args.task=="grn":
        try:
            from qa import grn_benchmark as case
        except ImportError as exc:
            p.error("GRN QA requires NumPy in the host venv: "+str(exc))
    elif args.task in ("methylation","methylation-classifier"):
        try:
            if args.task=="methylation":from qa import methylation_benchmark as case
            else:from qa import methylation_classifier_benchmark as case
        except ImportError as exc:
            p.error("Methylation QA requires NumPy in the host venv: "+str(exc))
    elif args.task in ("atac","chip"):
        from qa.peak_benchmark import Case
        case=Case(args.task)
    elif args.task=="enrichment":
        from qa import enrichment_benchmark as case
    check(not args.latest_real_de or args.task=="enrichment","--latest-real-de requires --task enrichment")
    check(not (args.gene2go or args.gmt) or args.task=="enrichment","Gene-set inputs require --task enrichment")
    check(not args.tf_list or (args.task=="grn" and args.input is not None),"--tf-list requires real --task grn --input")
    check(not (args.peak_b or args.gtf or args.assembly or args.reviewed_intervals) or
          (args.task in ("atac","chip") and args.input is not None),
          "Peak metadata options require real --task atac/chip --input")
    if args.self_test:
        if case:case.self_test()
        else:self_test()
        return 0
    check(args.timeout>0,"Timeout must be positive")
    if args.task=="enrichment":
        name=case.RANK_FILE
        if args.synthetic:
            check(not args.gene2go and not args.gmt,"Synthetic case uses its own gene-set fixture")
            raw,sets,prov=case.fixture(args.seed)
        else:
            path=case.latest_real_de(Path(__file__).resolve().parent/"qa_reports") if args.latest_real_de else args.input
            print("Enrichment source:",path,flush=True)
            raw,sets,prov=case.real_inputs(path,args.gene2go,args.gmt,args.seed)
        reference=case.build_reference(raw,sets,args.seed,prov)
        genes=len(reference.genes)
    elif args.task=="singlecell":
        name=case.NAME
        check(args.synthetic or args.reviewed_gse67602,"Real single-cell QA requires --reviewed-gse67602 after reviewing matrix units and axes.")
        raw,prov=case.fixture(args.seed) if args.synthetic else case.real_subset(args.input,args.seed)
        genes,reference=case.read_reference(raw,True,prov)
    elif args.task=="grn":
        name=case.NAME
        check(args.synthetic or args.reviewed_gse67602,"Real GRN QA requires --reviewed-gse67602 after reviewing counts/axes.")
        raw,reference=case.fixture(args.seed) if args.synthetic else case.real_inputs(args.input,args.seed,args.tf_list)
        genes=len(reference.genes)
    elif args.task in ("methylation","methylation-classifier"):
        name=case.NAME
        check(args.synthetic or args.reviewed_gse32393,"Real methylation QA requires --reviewed-gse32393 after reviewing beta units and GEO sample status.")
        raw,reference=case.fixture(args.seed) if args.synthetic else case.real_inputs(args.input,args.seed)
        genes=len(reference.genes)
    elif args.task in ("atac","chip"):
        name=case.NAME
        check(args.synthetic or (args.reviewed_intervals and args.assembly=="GRCh38"),
              "Real peak QA requires reviewed matching GRCh38 assembly (--reviewed-intervals --assembly GRCh38)")
        raw,reference=case.fixture(args.seed) if args.synthetic else case.real_inputs(args.input,args.peak_b,args.gtf,args.assembly)
        genes=len(reference.genes)
    elif args.synthetic:
        if args.task=="differential":name=case.SYNTHETIC_NAME;raw=case.fixture(args.seed)
        else:name="synthetic_counts.tsv.gz";raw=fixture(args.seed)
    else:
        check(args.input.is_file(),"Input not found: "+str(args.input))
        check(0<args.input.stat().st_size<=MAX_INPUT,"Input exceeds the existing 32 MiB upload limit")
        name=args.input.name;raw=args.input.read_bytes()
    if args.task=="differential":
        check(args.synthetic or args.reviewed_gse60450,
              "Real differential QA requires --reviewed-gse60450 after reviewing the documented four-sample selection.")
        genes,reference=case.read_reference(raw,name.lower().endswith(".gz"),synthetic=args.synthetic,name=name)
    elif args.task not in ("enrichment","singlecell","grn","methylation","methylation-classifier","atac","chip"):
        genes,reference=(case.read_reference if case else read_reference)(raw,name.lower().endswith(".gz"))
    prefix={"qc":"bioqc_","expression":"bioexpression_","differential":"biode_","enrichment":"bioenrichment_","singlecell":"biosinglecell_","grn":"biogrn_","methylation":"biomethylation_","methylation-classifier":"biomethclf_","atac":"bioatac_","chip":"biochip_"}[args.task]
    folder=Path(__file__).resolve().parent/"qa_reports"/(prefix+datetime.now().strftime("%Y%m%d_%H%M%S")+"_"+uuid4().hex[:8])
    folder.mkdir(parents=True)
    if not shutil.which("docker"):
        print("Docker CLI not available. Live benchmark not run.",file=sys.stderr)
        details={"verdict":"INCOMPLETE","errors":["Docker CLI not available"]}
    else:
        try:details=run(args,folder,name,raw,genes,reference,case)
        except Exception as exc:
            details={"verdict":"INCOMPLETE","errors":[type(exc).__name__+": "+str(exc)]}
    (folder/"result.json").write_text(json.dumps(details,indent=2),encoding="utf-8")
    print("\n"+details["verdict"])
    for e in details.get("errors",[]):print(" - "+e)
    print("Report:",folder/"result.json")
    return 0 if details["verdict"]=="PASS" else 1

if __name__=="__main__":
    try:sys.exit(main())
    except (ValueError,OSError) as e:
        print("INCOMPLETE:",str(e),file=sys.stderr)
        sys.exit(2)
