from pathlib import Path
from backend.engine.registry import REGISTRY, REMEDIATIONS
from backend.engine.state import PipelineState
D = str(Path.home() / "geo_data/GSE163372")
P = PipelineState(Path.home() / "runs/gse163372", REGISTRY, REMEDIATIONS)
if not P.steps:
    P.add("meth_import_qc", {"dir": D, "sex_col": "gender"})
    P.add("meth_normalize", {"dir": D})
    P.add("meth_diff", {"dir": D, "group_col": "tissue", "group_a": "normal kidney", "group_b": "Wilms tumor", "block_col": "case"})
while True:
    r = P.run_next()
    if r is None: break
    res = r["result"]; print(f"\n[{res['status']}] {res['id']} {res.get('seconds', '')}s")
    for c in res["checks"]: print(f"  {c['level']}: {c['name']}: {c['message']}")
    if res["status"] == "FAIL": break
print(); P.show()
