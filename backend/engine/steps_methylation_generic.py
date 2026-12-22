import json
from pathlib import Path
import pandas as pd
from backend.engine.engine import StepSpec, Check

S = Path.home() / "geo-research-copilot/backend/services"
DIR = {"type": "str", "required": True, "must_exist": True}

def _cmd(script):
    return lambda p, wd: ["Rscript", S / script] + [f"{k}={v}" for k, v in p.items() if v not in ("", None)] + [f"wd={wd}"]

def _lst(x): return x if isinstance(x, list) else ([] if x in (None, "") else [x])

def _v_qc(res, wd):
    q = json.load(open(wd / "qc_summary.json")); out = []
    n = len(pd.read_csv(Path(res["params"]["dir"]).expanduser() / "sample_sheet.csv"))
    if q["n_samples"] != n: out.append(Check("FAIL", "sample_count", f"loaded {q['n_samples']} samples but the sheet lists {n}"))
    if _lst(q["failed_samples"]): out.append(Check("WARN", "failed_samples", f"{len(_lst(q['failed_samples']))} samples have too many undetected probes: {_lst(q['failed_samples'])}"))
    if q["mean_detp"] > 0.01: out.append(Check("WARN", "detection_p", f"mean detection p = {q['mean_detp']}"))
    if _lst(q["sex_mismatch"]): out.append(Check("WARN", "sex_mismatch", f"predicted sex differs from recorded sex for {_lst(q['sex_mismatch'])}: possible sample swap"))
    out.append(Check("INFO", "qc", f"{q['n_samples']} samples, {q['n_probes']} probes, sex check {'run' if q['sex_checked'] else 'skipped'}"))
    return out

def _v_norm(res, wd):
    q = json.load(open(wd / "normalize_summary.json")); out = []
    if q["frac_kept"] < 0.8: out.append(Check("WARN", "probes_lost", f"only {q['frac_kept']:.0%} of probes kept"))
    out.append(Check("INFO", "normalize", f"{q['method']}: {q['probes_start']} -> detP {q['after_detp']} -> SNPs {q['after_snps']} -> sex chr {q['after_xy']}"))
    return out

def _v_diff(res, wd):
    p = res["params"]; q = json.load(open(wd / "dmp_summary.json")); out = []
    if min(q["n_a"], q["n_b"]) < 3: out.append(Check("WARN", "sample_size", f"groups have {q['n_a']} and {q['n_b']} samples"))
    for d in _lst(q["dropped"]): out.append(Check("INFO", "design", f"dropped: {d}"))
    out.append(Check("INFO", "hits", f"{'paired' if q['paired'] else 'unpaired'} {q['group_b']} vs {q['group_a']}: "
        f"{q['fdr05']} at FDR<0.05 ({q['fdr05_db01']} with |delta beta|>0.1, {q['fdr05_db02']} with >0.2); p<0.001: {q['p001']}"))
    if q["lambda"] > 1.5: out.append(Check("WARN", "lambda_inflation", f"lambda={q['lambda']}"))
    try:
        from backend.services.qc_gate import run_gate
        d = Path(p["dir"]).expanduser()
        ss = pd.read_csv(d / "sample_sheet.csv"); beta = pd.read_csv(d / "derived/beta_matrix.csv", index_col=0)
        covs = [c.strip() for c in str(p.get("covariates", "")).split(",") if c.strip()]
        if "chip" in ss.columns and "chip" not in covs: covs.append("chip")
        r = run_gate("diff", beta, ss, "gsm", p["group_col"], [p["group_a"], p["group_b"]],
                     pd.read_csv(wd / "dmp.csv")["P.Value"], covs, p.get("block_col") or None)
        out.append(Check("INFO", "gate", f"QC gate verdict: {r['verdict']}"))
        out += [Check(f["level"], "gate:" + f["check"], f["message"]) for f in r["flags"]]
    except Exception as e:
        out.append(Check("WARN", "gate_error", f"QC gate could not run: {e}"))
    return out

def import_qc_step():
    return StepSpec("meth_import_qc", "Rscript", _cmd("meth_import_qc.R"), why="Load IDATs, check detection quality and predicted sex",
        param_schema={"dir": DIR, "detp": {"type": "float", "default": 0.05, "min": 0.001, "max": 0.5},
                      "max_failed_frac": {"type": "float", "default": 0.01, "min": 0, "max": 1}, "sex_col": {"type": "str", "default": ""}},
        expected_outputs=["qc_summary.json", "qc_plot.png", "detection_failed_fraction.png"], validators=[_v_qc],
        version_cmd=["Rscript", "--version"], timeout=3600)

def normalize_step():
    return StepSpec("meth_normalize", "Rscript", _cmd("meth_normalize.R"), why="Normalize, filter probes, write the beta matrix",
        param_schema={"dir": DIR, "method": {"type": "str", "default": "funnorm", "choices": ["funnorm", "quantile", "noob", "raw"]},
                      "detp_probe": {"type": "float", "default": 0.01, "min": 0.0001, "max": 0.2},
                      "remove_snps": {"type": "bool", "default": True}, "remove_xy": {"type": "bool", "default": True}},
        expected_outputs=["normalize_summary.json", "beta_density.png"], validators=[_v_norm],
        version_cmd=["Rscript", "--version"], timeout=3600)

def diff_step():
    return StepSpec("meth_diff", "Rscript", _cmd("meth_diff.R"), why="limma on M-values: group contrast with optional pairing and covariates",
        param_schema={"dir": DIR, "group_col": {"type": "str", "required": True}, "group_a": {"type": "str", "required": True},
                      "group_b": {"type": "str", "required": True}, "block_col": {"type": "str", "default": ""},
                      "covariates": {"type": "str", "default": ""}},
        expected_outputs=["dmp.csv", "dmp_summary.json", "volcano.png", "pval_hist.png"], validators=[_v_diff],
        version_cmd=["Rscript", "--version"], timeout=3600)
