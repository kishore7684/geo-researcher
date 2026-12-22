import sys, json
from pathlib import Path
from backend.services.geo_service import fetch_geo_metadata
from backend.services.pipeline_service import generate_pipeline
from backend.engine.registry import REGISTRY, REMEDIATIONS
from backend.engine.state import PipelineState

acc, analysis = sys.argv[1], sys.argv[2]        # e.g. GSE98876 dmr_detection
meta = fetch_geo_metadata(acc)
if "error" in meta: sys.exit(meta["error"])
opt = {"id": analysis, "title": analysis.replace("_", " ").title(),
       "question": f"{analysis} on {acc}", "required_data": [], "expected_outputs": []}
plan = generate_pipeline(meta, opt)
if "error" in plan: sys.exit(plan["error"])

root = Path.home() / "runs" / f"plan_{acc}_{analysis}"
P = PipelineState(root, REGISTRY, REMEDIATIONS)
if P.steps: sys.exit(f"{root} already exists; delete it first")
(root / "plan.json").write_text(json.dumps(plan, indent=2))
for s in plan["steps"]:
    P.add("planned", {k: str(s.get(k) or "") for k in ("name", "tool", "why", "input", "output")})
print(f"created {root.name} with {len(plan['steps'])} steps from the planner")
