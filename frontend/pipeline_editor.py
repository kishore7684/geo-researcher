import json
from pathlib import Path
import pandas as pd
import streamlit as st
from backend.engine.registry import REGISTRY, REMEDIATIONS
from backend.engine.state import PipelineState

st.set_page_config(page_title="Pipeline editor", layout="wide")
ICON = {"done": "✅", "pending": "⏳", "stale": "♻️", "skipped": "⏭️", "failed": "❌"}
LVL = {"FAIL": st.error, "WARN": st.warning}

def show_file(f):
    f = Path(f); suf = f.suffix.lower()
    if not f.exists(): return st.warning(f"missing: {f}")
    st.caption(str(f))
    try:
        if suf in (".png", ".jpg"): st.image(str(f))
        elif suf in (".csv", ".tsv"): st.dataframe(pd.read_csv(f, sep="\t" if suf == ".tsv" else ",", comment="#", nrows=200))
        elif suf == ".json": st.json(json.loads(f.read_text()))
        elif f.stat().st_size < 2_000_000: st.code(f.read_text()[:5000])
    except Exception as e: st.warning(f"cannot display {f.name}: {e}")

root = Path(st.sidebar.text_input("Runs folder", str(Path.home() / "runs"))).expanduser()
pipes = sorted(p.parent for p in root.glob("*/pipeline.json"))
if not pipes: st.info(f"No pipeline.json under {root}"); st.stop()
pdir = st.sidebar.selectbox("Pipeline", pipes, format_func=lambda p: p.name)
P = PipelineState(pdir, REGISTRY, REMEDIATIONS)

st.title(f"Pipeline: {pdir.name}")
st.table(pd.DataFrame([{"id": s["id"], "step": s["spec"], "state": f"{ICON[s['state']]} {s['state']}",
                        "result": s["outcome"] or "-"} for s in P.steps]))
if any(s["state"] == "stale" for s in P.steps):
    st.warning("Stale steps have results from before an upstream change. Re-run them or skip them.")

for idx, s in enumerate(list(P.steps)):
    sid = s["id"]
    with st.expander(f"{ICON[s['state']]} {sid} · {s['spec']} · {s['state']}",
                     expanded=s["state"] in ("failed", "stale") or bool(s["suggestions"])):
        txt = st.text_area("Parameters (JSON)", json.dumps(s["params"], indent=2), key=f"{pdir.name}_p_{sid}", height=110)
        c = st.columns(6)
        if c[0].button("Save params", key=f"{pdir.name}_sv_{sid}"):
            try: P.edit(sid, json.loads(txt), replace=True); st.rerun()
            except Exception as e: st.error(str(e))
        if c[1].button("▶ Run", key=f"{pdir.name}_r_{sid}"):
            with st.spinner("Running (the page is busy until the step ends)..."):
                try: P.run(sid)
                except Exception as e: st.error(str(e)); st.stop()
            st.rerun()
        if s["state"] == "skipped":
            if c[2].button("Unskip", key=f"{pdir.name}_u_{sid}"): P.unskip(sid); st.rerun()
        elif c[2].button("Skip", key=f"{pdir.name}_k_{sid}"): P.skip(sid); st.rerun()
        if c[3].button("↑", key=f"{pdir.name}_up_{sid}") and idx > 0: P.move(sid, idx - 1); st.rerun()
        if c[4].button("↓", key=f"{pdir.name}_dn_{sid}") and idx < len(P.steps) - 1: P.move(sid, idx + 1); st.rerun()
        if c[5].button("Remove", key=f"{pdir.name}_rm_{sid}"): P.remove(sid); st.rerun()

        for k, g in enumerate(s["suggestions"]):
            st.warning(f"Suggested: {g['spec']}. {g['reason']}")
            if st.button(f"Add suggested step '{g['spec']}' after {sid}", key=f"{pdir.name}_acc_{sid}_{k}"):
                P.accept(sid, k); st.rerun()

        rf = pdir / f"{sid}_{s['spec']}" / "step_result.json"
        if rf.exists() and s["state"] != "skipped":
            r = json.loads(rf.read_text())
            if s["state"] == "stale": st.caption("Showing the old result (stale)")
            if r.get("command"): st.code(" ".join(map(str, r["command"])), language="bash")
            for ch in r["checks"]: LVL.get(ch["level"], st.info)(f"{ch['name']}: {ch['message']}")
            for o in r["outputs"]: show_file(o)

st.divider(); st.subheader("Insert a step")
a, b, d = st.columns([1, 2, 1])
spec = a.selectbox("Step type", list(REGISTRY)); ptxt = b.text_input("Parameters (JSON)", "{}")
after = d.selectbox("After", ["(end)"] + [x["id"] for x in P.steps])
if st.button("Insert step"):
    try: P.add(spec, json.loads(ptxt), after=None if after == "(end)" else after); st.rerun()
    except Exception as e: st.error(str(e))
