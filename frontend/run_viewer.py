import json
from pathlib import Path
import pandas as pd
import streamlit as st

st.set_page_config(page_title="Run viewer", layout="wide")
st.title("Pipeline run viewer")
ICON = {"PASS": "✅", "WARN": "⚠️", "FAIL": "❌"}

root = Path(st.sidebar.text_input("Runs folder", str(Path.home() / "runs"))).expanduser()
found = sorted(root.glob("**/step_result.json"))
runs = sorted({p.parent.parent for p in found}, key=lambda p: p.stat().st_mtime, reverse=True)
if not runs:
    st.info(f"No runs found under {root}"); st.stop()
run = st.sidebar.selectbox("Run", runs, format_func=lambda p: str(p.relative_to(root)) if p != root else ".")

results = []
for d in sorted(run.iterdir()):
    f = d / "step_result.json"
    if d.is_dir() and f.exists():
        r = json.loads(f.read_text()); r["_dir"] = d; results.append(r)

st.subheader("Summary")
st.table(pd.DataFrame([{"step": r["id"], "tool": r["tool"], "status": f"{ICON[r['status']]} {r['status']}",
                        "seconds": r.get("seconds", ""), "checks": len(r["checks"])} for r in results]))

def show_file(f):
    f = Path(f)
    if not f.exists(): st.warning(f"missing: {f}"); return
    st.caption(str(f)); suf = f.suffix.lower()
    try:
        if suf in (".png", ".jpg", ".jpeg"): st.image(str(f))
        elif suf in (".csv", ".tsv"):
            st.dataframe(pd.read_csv(f, sep="\t" if suf == ".tsv" else ",", comment="#", nrows=200))
        elif suf == ".json": st.json(json.loads(f.read_text()))
        elif f.stat().st_size < 2_000_000: st.code(f.read_text()[:6000])
    except Exception as e:
        st.warning(f"could not display {f.name}: {e}")

for r in results:
    with st.expander(f"{ICON[r['status']]} {r['id']}  ({r['tool']})", expanded=r["status"] != "PASS"):
        if r.get("why"): st.write(f"**Why:** {r['why']}")
        if r.get("tool_version"): st.caption(f"tool version: {r['tool_version']}")
        if r.get("command"): st.code(" ".join(map(str, r["command"])), language="bash")
        if r.get("params"): st.json(r["params"], expanded=False)
        for c in r["checks"]:
            {"FAIL": st.error, "WARN": st.warning}.get(c["level"], st.info)(f"**{c['name']}**: {c['message']}")
        for o in r["outputs"]: show_file(o)
        for log in ("stdout.log", "stderr.log"):
            lf = r["_dir"] / log
            if lf.exists() and lf.stat().st_size:
                with st.expander(log): st.code(lf.read_text()[-4000:])
