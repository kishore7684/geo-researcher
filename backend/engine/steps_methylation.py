import json
from pathlib import Path
from backend.engine.engine import StepSpec, Check

SCRIPT = Path.home() / "geo-research-copilot/backend/services/dmp_adjusted.R"

def _validate(res, wd):
    r = json.load(open(Path(res["params"]["dir"]) / "dmp_adjusted_summary.json"))
    m = {x["model"]: x for x in r["models"]}
    out = []
    for x in r["models"]:
        if "error" in x: out.append(Check("WARN", "model", f"{x['model']}: {x['error']}")); continue
        out.append(Check("INFO", "model", f"{x['model']}: lambda={x['lambda']}, FDR<0.05 hits={x['fdr05']}, "
                         f"columns dropped as non-estimable={x['n_dropped_cols']}"))
    g = r["global_shift"]
    out.append(Check("INFO", "global_shift", f"mean beta T1={g['mean_beta_T1']} vs T2={g['mean_beta_T2']} "
                     f"(paired diff {g['diff']}, p={g['p']})"))
    base = m["base"].get("lambda"); chip = m["+chip"].get("lambda"); gm = m["+global_mean"].get("lambda")
    if base and base > 1.5:
        if gm is not None and gm <= 1.5:
            out.append(Check("INFO", "explained", f"lambda falls {base} -> {gm} when global methylation is modelled: "
                             "consistent with a genome-wide shift. Read hits as a broad treatment effect, not independent sites."))
        elif chip is not None and chip <= 1.5:
            out.append(Check("INFO", "explained", f"lambda falls {base} -> {chip} with chip in the model: consistent with a batch effect."))
        else:
            out.append(Check("WARN", "unexplained", f"lambda stays high (base {base}, +chip {chip}, +global mean {gm}); "
                             "cause not identified. Check cell-type composition."))
    return out

def adjust_step():
    return StepSpec("dmp_adjusted", "Rscript", lambda p, wd: ["Rscript", SCRIPT, p["dir"]],
        why="Diagnose inflated lambda: refit paired model with chip, then with global methylation",
        param_schema={"dir": {"type": "str", "required": True, "must_exist": True}},
        expected_outputs=[], validators=[_validate], version_cmd=["Rscript", "--version"], timeout=3600)

SCRIPT2 = Path.home() / "geo-research-copilot/backend/services/dmp_control_adjusted.R"

def _validate2(res, wd):
    r = json.load(open(Path(res["params"]["dir"]) / "dmp_control_adjusted_summary.json"))
    return [Check("INFO", "model", f"{x['model']}: lambda={x['lambda']}, FDR<0.05 hits={x['fdr05']}, p<0.001={x['p001']}")
            for x in r["models"]]

def adjust_control_step():
    return StepSpec("dmp_control_adjusted", "Rscript", lambda p, wd: ["Rscript", SCRIPT2, p["dir"]],
        why="Refit T1 vs control with chip (and global methylation as a sensitivity check)",
        param_schema={"dir": {"type": "str", "required": True, "must_exist": True}},
        expected_outputs=[], validators=[_validate2], version_cmd=["Rscript", "--version"], timeout=3600)

SCRIPT0 = Path.home() / "geo-research-copilot/backend/services/dmp_analysis.R"

def _dmp_validate(res, wd):
    r = json.load(open(Path(res["params"]["dir"]) / "dmp_summary.json"))
    out = []
    for k, v in r.items():
        out.append(Check("INFO", "hits", f"{k}: {v['fdr05']} at FDR<0.05, {v['p001']} with p<0.001"))
        if v["lambda"] > 1.5:
            out.append(Check("WARN", "lambda", f"{k}: lambda={v['lambda']}, p-values not calibrated"))
    return out

def dmp_step():
    return StepSpec("dmp_limma", "Rscript", lambda p, wd: ["Rscript", SCRIPT0, p["dir"]],
        why="Paired T1 vs T2 and T1 vs control limma on M-values",
        param_schema={"dir": {"type": "str", "required": True, "must_exist": True}},
        expected_outputs=[], validators=[_dmp_validate], version_cmd=["Rscript", "--version"], timeout=3600)

SCRIPT0 = Path.home() / "geo-research-copilot/backend/services/dmp_analysis.R"

def _dmp_validate(res, wd):
    r = json.load(open(Path(res["params"]["dir"]) / "dmp_summary.json"))
    out = []
    for k, v in r.items():
        out.append(Check("INFO", "hits", f"{k}: {v['fdr05']} at FDR<0.05, {v['p001']} with p<0.001"))
        if v["lambda"] > 1.5:
            out.append(Check("WARN", "lambda", f"{k}: lambda={v['lambda']}, p-values not calibrated"))
    return out

def dmp_step():
    return StepSpec("dmp_limma", "Rscript", lambda p, wd: ["Rscript", SCRIPT0, p["dir"]],
        why="Paired T1 vs T2 and T1 vs control limma on M-values",
        param_schema={"dir": {"type": "str", "required": True, "must_exist": True}},
        expected_outputs=[], validators=[_dmp_validate], version_cmd=["Rscript", "--version"], timeout=3600)
