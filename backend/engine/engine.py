import json, subprocess, time
from dataclasses import dataclass, field
from pathlib import Path
from typing import Callable, Optional

ALLOWED_TOOLS = {"Rscript", "meme", "fimo", "bedtools", "wc", "echo"}

@dataclass
class Check:
    level: str      # INFO | WARN | FAIL
    name: str
    message: str

@dataclass
class StepSpec:
    id: str
    tool: str
    build_cmd: Callable            # (params, workdir) -> argv list, never a shell string
    why: str = ""
    param_schema: dict = field(default_factory=dict)   # {name: {type, default, min, max, choices, required}}
    expected_outputs: list = field(default_factory=list)
    validators: list = field(default_factory=list)     # fn(result, workdir) -> [Check]
    version_cmd: Optional[list] = None
    timeout: int = 3600

_T = {"int": int, "float": (int, float), "str": str, "bool": bool}

def validate_params(schema, params):
    errs, out = [], {}
    errs += [f"unknown parameter '{k}'" for k in params if k not in schema]
    for k, s in schema.items():
        v = params.get(k, s.get("default"))
        if v is None:
            if s.get("required"): errs.append(f"missing required parameter '{k}'")
            continue
        if not isinstance(v, _T[s["type"]]): errs.append(f"{k}: expected {s['type']}, got {v!r}"); continue
        if "min" in s and v < s["min"]: errs.append(f"{k}={v} below min {s['min']}")
        if "max" in s and v > s["max"]: errs.append(f"{k}={v} above max {s['max']}")
        if "choices" in s and v not in s["choices"]: errs.append(f"{k}={v!r} not in {s['choices']}")
        if s.get("must_exist") and not Path(str(v)).exists(): errs.append(f"{k}: file not found: {v}")
        out[k] = v
    return out, errs

def run_step(spec, params, workdir):
    wd = Path(workdir); wd.mkdir(parents=True, exist_ok=True)
    params, errs = validate_params(spec.param_schema, params or {})
    res = dict(id=spec.id, tool=spec.tool, why=spec.why, params=params, outputs=[])
    checks = [Check("FAIL", "params", e) for e in errs]
    if not checks:
        argv = [str(a) for a in spec.build_cmd(params, wd)]
        res["command"] = argv
        if Path(argv[0]).name not in ALLOWED_TOOLS:
            res["checks"] = [vars(Check("FAIL", "tool_not_allowed", f"{argv[0]} is not in the allowlist"))]
            res["status"] = "FAIL"; return res
        if spec.version_cmd:
            try: res["tool_version"] = subprocess.run(spec.version_cmd, capture_output=True, text=True).stdout.strip()[:200]
            except Exception: pass
        t0 = time.time()
        try:
            p = subprocess.run(argv, cwd=wd, capture_output=True, text=True, timeout=spec.timeout)
            (wd / "stdout.log").write_text(p.stdout); (wd / "stderr.log").write_text(p.stderr)
            if p.returncode: checks.append(Check("FAIL", "exit_code", f"exit {p.returncode}: {p.stderr[-400:]}"))
        except FileNotFoundError: checks.append(Check("FAIL", "tool_missing", f"{argv[0]} is not installed"))
        except subprocess.TimeoutExpired: checks.append(Check("FAIL", "timeout", f"exceeded {spec.timeout}s"))
        res["seconds"] = round(time.time() - t0, 1)
    if not any(c.level == "FAIL" for c in checks):
        for o in spec.expected_outputs:
            f = wd / o
            if not f.exists() or f.stat().st_size == 0: checks.append(Check("FAIL", "missing_output", f"{f} missing or empty"))
            else: res["outputs"].append(str(f))
    if not any(c.level == "FAIL" for c in checks):
        for v in spec.validators: checks += v(res, wd)
    res["checks"] = [vars(c) for c in checks]
    lv = {c.level for c in checks}
    res["status"] = "FAIL" if "FAIL" in lv else "WARN" if "WARN" in lv else "PASS"
    (wd / "step_result.json").write_text(json.dumps(res, indent=2, default=str))
    return res

class Pipeline:
    def __init__(self, root, remediations=None):
        self.root, self.steps, self.results = Path(root), [], []
        self.remediations = remediations or {}   # check name -> fn(result) -> (spec, params) | None
    def add(self, spec, params=None):
        self.steps.append((spec, params or {})); return self
    @staticmethod
    def show(r):
        print(f"\n[{r['status']}] {r['id']} ({r['tool']}) {r.get('seconds','')}s\n  why: {r['why']}")
        for o in r["outputs"]: print("  output:", o)
        for c in r["checks"]: print(f"  {c['level']}: {c['name']}: {c['message']}")
    def run(self):
        i, inserted = 0, {}
        while i < len(self.steps):
            spec, params = self.steps[i]
            r = run_step(spec, params, self.root / f"{len(self.results)+1:02d}_{spec.id}")
            self.results.append(r); self.show(r)
            if r["status"] == "FAIL": print("\nstopped at failing step"); break
            for c in r["checks"]:
                fn = self.remediations.get(c["name"])
                if c["level"] in ("WARN", "FAIL") and fn and inserted.get(c["name"], 0) < 2:
                    new = fn(r)
                    if new:
                        self.steps.insert(i + 1, new); inserted[c["name"]] = inserted.get(c["name"], 0) + 1
                        print(f"  + inserted '{new[0].id}' after '{spec.id}' because of '{c['name']}'")
            i += 1
        return self.results
