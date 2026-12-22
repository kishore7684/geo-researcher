import json
from pathlib import Path
from backend.engine.engine import run_step

class PipelineState:
    """Saved, editable pipeline. States: pending | done | stale | skipped | failed."""
    def __init__(self, root, registry, remediations=None):
        self.root = Path(root); self.root.mkdir(parents=True, exist_ok=True)
        self.registry = registry                    # spec name -> factory() returning a StepSpec
        self.remediations = remediations or {}      # check name -> (spec name, params_fn(result), reason)
        self.file = self.root / "pipeline.json"
        self.steps = json.loads(self.file.read_text()) if self.file.exists() else []

    def _save(self): self.file.write_text(json.dumps(self.steps, indent=2, default=str))
    def _i(self, sid):
        for i, s in enumerate(self.steps):
            if s["id"] == sid: return i
        raise KeyError(f"no step '{sid}'")
    def _stale_after(self, i):                      # results after step i may no longer apply
        for s in self.steps[i + 1:]:
            if s["state"] == "done": s["state"] = "stale"

    def add(self, spec, params=None, after=None):
        n = max([int(s["id"][1:]) for s in self.steps] + [0]) + 1
        step = dict(id=f"s{n}", spec=spec, params=params or {}, state="pending", outcome=None, suggestions=[])
        pos = len(self.steps) if after is None else self._i(after) + 1
        self.steps.insert(pos, step); self._stale_after(pos); self._save(); return step["id"]

    def edit(self, sid, params, replace=False):
        i = self._i(sid); s = self.steps[i]
        if replace: s["params"] = dict(params)
        else: s["params"].update(params)
        s["state"], s["outcome"] = "pending", None
        self._stale_after(i); self._save()

    def skip(self, sid):
        i = self._i(sid); self.steps[i]["state"] = "skipped"; self.steps[i]["outcome"] = None; self._stale_after(i); self._save()
    def unskip(self, sid):
        self.steps[self._i(sid)]["state"] = "pending"; self._save()
    def remove(self, sid):
        i = self._i(sid); self.steps.pop(i); self._stale_after(i - 1); self._save()
    def move(self, sid, new_index):
        old = self._i(sid); s = self.steps.pop(old); self.steps.insert(new_index, s)
        self._stale_after(min(old, new_index) - 1); self._save()

    def run(self, sid):
        i = self._i(sid); s = self.steps[i]
        if s["state"] == "skipped": raise ValueError(f"{sid} is skipped; unskip it first")
        blockers = [x["id"] for x in self.steps[:i] if x["state"] in ("pending", "stale")]
        res = run_step(self.registry[s["spec"]](), s["params"], self.root / f"{sid}_{s['spec']}")
        s["state"] = "failed" if res["status"] == "FAIL" else "done"; s["outcome"] = res["status"]
        s["suggestions"] = []
        for c in res["checks"]:
            r = self.remediations.get(c["name"])
            if c["level"] in ("WARN", "FAIL") and r:
                name, params_fn, _ = r
                s["suggestions"].append(dict(spec=name, params=params_fn(res), reason=f"{c['name']}: {c['message']}"))
        self._stale_after(i); self._save()
        return dict(result=res, ran_before_earlier_steps_done=blockers)

    def run_next(self):
        for s in self.steps:
            if s["state"] in ("pending", "stale"): return self.run(s["id"])
        return None

    def accept(self, sid, k=0):                     # user accepts a suggested step
        s = self.steps[self._i(sid)]; g = s["suggestions"][k]
        new = self.add(g["spec"], g["params"], after=sid); s["suggestions"] = []; self._save(); return new

    def show(self):
        print(f"{'id':4}{'step':16}{'state':9}{'result':7}params")
        for s in self.steps:
            print(f"{s['id']:4}{s['spec']:16}{s['state']:9}{str(s['outcome'] or '-'):7}{json.dumps(s['params'])[:60]}")
            for k, g in enumerate(s["suggestions"]):
                print(f"    suggestion {k}: add '{g['spec']}' after {s['id']}  ({g['reason'][:70]})")
