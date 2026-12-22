from backend.engine.engine import StepSpec
from backend.engine.steps_methylation import dmp_step, adjust_step, adjust_control_step
from backend.engine.tools_meme import meme_step, fimo_step
from backend.engine.tools_bedtools import getfasta_step

def _echo():
    return StepSpec("echo", "echo", lambda p, wd: ["echo", p["msg"]], why="demo",
                    param_schema={"msg": {"type": "str", "default": "hi"}})

REGISTRY = {"echo": _echo, "dmp_limma": dmp_step, "dmp_adjusted": adjust_step,
            "dmp_control_adjusted": adjust_control_step, "meme": meme_step,
            "fimo": fimo_step, "getfasta": getfasta_step}

# check name -> (step to suggest, params from the finished step's result, why)
REMEDIATIONS = {"lambda": ("dmp_adjusted", lambda res: {"dir": res["params"]["dir"]},
                           "refit with chip / global methylation")}

from backend.engine.engine import Check

def _planned():
    def v(res, wd):
        p = res["params"]
        return [Check("FAIL", "not_implemented",
                      f"No runnable tool is registered for '{p['name']}' ({p['tool']}) yet. "
                      "Skip it, remove it, or replace it with a step type that exists.")]
    return StepSpec("planned", "echo", lambda p, wd: ["echo", p["name"] or "planned step"],
        why="Step proposed by the planner; no executable version exists yet",
        param_schema={k: {"type": "str", "default": ""} for k in ("name", "tool", "why", "input", "output")},
        validators=[v])
REGISTRY["planned"] = _planned

from backend.engine.steps_methylation_generic import import_qc_step, normalize_step, diff_step
REGISTRY.update({"meth_import_qc": import_qc_step, "meth_normalize": normalize_step, "meth_diff": diff_step})
