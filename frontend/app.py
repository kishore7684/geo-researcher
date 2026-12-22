from workspace_help import hint
import streamlit as st
import requests

API_URL = "http://127.0.0.1:8010"

st.set_page_config(page_title="GEO Research Copilot", layout="wide")
st.title("🧬 GEO Research Copilot")
st.caption("Paste a GEO accession — understand your dataset, discover research directions, and get a full computational pipeline.")

st.sidebar.caption("For signed-in projects and background jobs, start the separate Workspace mode (port 8502).")
with st.sidebar.expander("Research tool help"):
    from workspace_help import glossary
    glossary()

from input_wizard import wizard, wizard_progress
wizard(API_URL)
wizard_progress(API_URL)

url_input = st.text_input("GEO Accession or URL", placeholder="GSE90496", help='Enter a GEO series accession (GSE...) or GEO series URL to retrieve study metadata.')

if st.button("Analyze Dataset", help='Fetch study metadata and ask the model to summarize the study. Confirm findings against the source.') and url_input:
    st.session_state.clear()
    st.session_state["url_input"] = url_input

    # Step 1: dataset analysis
    with st.spinner("Fetching dataset metadata..."):
        resp = requests.post(
            f"{API_URL}/api/dataset/analyze",
            json={"url": url_input}
        )

    if resp.status_code != 200:
        st.error(f"Error: {resp.json().get('detail')}")
        st.stop()

    data = resp.json()
    st.session_state["metadata"] = data["metadata"]
    st.session_state["summary"] = data["summary"]

metadata = st.session_state.get("metadata")
summary = st.session_state.get("summary")

if metadata:
    accession = metadata["accession"]

    # dataset overview
    st.divider()
    st.subheader("Dataset Overview")
    hint('Dataset Overview')

    col1, col2, col3, col4 = st.columns(4)
    col1.metric("Samples", metadata.get("sample_count", "N/A"))
    col2.metric("Organism", metadata.get("organism", "N/A"))
    col3.metric("Technology", metadata.get("technology", "N/A")[:25])
    col4.metric("Submitted", metadata.get("submission_date", "N/A"))

    st.write(f"**Title:** {metadata.get('title')}")

    if summary and "error" not in summary:
        with st.expander("AI Understanding", expanded=True):
            col1, col2 = st.columns(2)
            with col1:
                st.write(f"**Research Question:** {summary.get('research_question')}")
                st.write(f"**Biological Context:** {summary.get('biological_context')}")
                st.write(f"**Experimental Design:** {summary.get('experimental_design')}")
            with col2:
                st.write(f"**Data Type:** {summary.get('data_type')}")
                st.write(f"**Key Comparison:** {summary.get('key_comparison')}")
                st.write(f"**Scientific Value:** {summary.get('potential_value')}")

    if metadata.get("sample_conditions"):
        with st.expander(f"Sample Conditions ({len(metadata['sample_conditions'])} shown)"):
            for c in metadata["sample_conditions"]:
                st.write(f"• {c}")

    # Step 2: research options
    st.divider()
    st.subheader("Research Directions")
    hint('Research Directions')

    if "research_options" not in st.session_state:
        with st.spinner("Generating research options..."):
            resp2 = requests.post(
                f"{API_URL}/api/research/options",
                json={"accession": accession}
            )
        if resp2.status_code != 200:
            st.error(f"Research options error: {resp2.json().get('detail')}")
            st.stop()

        research_data = resp2.json()
        st.session_state["research_options"] = research_data

    research_data = st.session_state["research_options"]
    feasible = research_data.get("feasible_analyses", [])
    infeasible = research_data.get("infeasible_analyses", [])

    st.write(f"Found **{len(feasible)}** feasible analyses for this dataset.")

    if feasible:
        st.markdown("### ✅ Feasible Analyses")
        cols = st.columns(min(len(feasible), 3))
        for i, option in enumerate(feasible):
            with cols[i % 3]:
                with st.container(border=True):
                    st.markdown(f"**{option.get('title')}**")
                    hint(str(option.get("title", "Research direction")), str(option.get("question", "Review the study design before selecting this direction.")))
                    difficulty = option.get('difficulty', '')
                    color = {"beginner": "🟢", "intermediate": "🟡", "advanced": "🔴"}.get(difficulty, "⚪")
                    st.caption(f"{color} {difficulty.capitalize()}")
                    st.write(option.get("question"))
                    st.caption("**Expected outputs:**")
                    for output in option.get("expected_outputs", []):
                        st.caption(f"• {output}")
                    if st.button("Generate Pipeline →", key=f"plan_{option.get('id')}_{i}", help='Draft an advisory computational plan for this question, not executable code yet.'):
                        st.session_state["selected_analysis"] = option
                        st.session_state.pop("pipeline", None)

    if infeasible:
        with st.expander(f"❌ {len(infeasible)} analyses not supported by this dataset"):
            for option in infeasible:
                st.write(f"**{option.get('title')}** — {option.get('feasibility_reason')}")

    # custom objective
    st.divider()
    custom = st.text_input("Or describe your own research objective:", placeholder="I want to investigate whether promoter methylation correlates with tumor grade...", help='Describe the specific comparison, dataset and expected outputs. Avoid unverified sample labels.')
    if st.button("Plan Custom Pipeline", help='Draft a plan for the supplied objective. The engine will inspect actual inputs before executing.') and custom:
        st.session_state["selected_analysis"] = {
            "id": "custom",
            "title": "Custom Analysis",
            "question": custom,
            "required_data": [],
            "expected_outputs": []
        }
        st.session_state.pop("pipeline", None)

    # Step 3: pipeline
    if "selected_analysis" in st.session_state:
        selected = st.session_state["selected_analysis"]

        st.divider()
        st.subheader(f"Pipeline: {selected.get('title')}")
        st.write(f"**Objective:** {selected.get('question')}")

        if "pipeline" not in st.session_state:
            with st.spinner("Generating computational pipeline..."):
                resp3 = requests.post(
                    f"{API_URL}/api/pipeline/plan",
                    json={
                        "accession": accession,
                        "analysis_id": selected.get("id"),
                        "custom_objective": selected.get("question") if selected.get("id") == "custom" else None
                    }
                )

            if resp3.status_code != 200:
                st.warning(f"Advisory pipeline unavailable: {resp3.text}")
                st.session_state["pipeline"] = {"error": "Advisory plan unavailable; v2 can still inspect local inputs."}
            else:
                st.session_state["pipeline"] = resp3.json()["pipeline"]

        pipeline = st.session_state["pipeline"]

        if "error" in pipeline:
            st.error(pipeline["error"])
        else:
            # hypothesis
            st.info(f"**Hypothesis:** {pipeline.get('hypothesis')}")

            # steps
            st.markdown("### Computational Steps")
            hint("Computational Steps")
            for step in pipeline.get("steps", []):
                is_decision = step.get("decision_point", False)
                icon = "🔀" if is_decision else "▶️"

                hint(str(step.get("name", "Pipeline step")), str(step.get("why", step.get("tool", "Review planned method and input."))))
                with st.expander(f"{icon} Step {step.get('step_id')}: {step.get('name')} — `{step.get('tool')}`", expanded=True):
                    col1, col2 = st.columns(2)
                    with col1:
                        st.write(f"**Why:** {step.get('why')}")
                        st.write(f"**Input:** {step.get('input')}")
                        st.write(f"**Output:** {step.get('output')}")
                    with col2:
                        st.caption(f"⏱ {step.get('estimated_time', 'N/A')}")
                        if is_decision:
                            st.warning(f"**Decision:** {step.get('decision_logic')}")

            # provenance
            with st.expander("Provenance & Parameters"):
                prov = pipeline.get("provenance", {})
                st.json(prov)

            # expected outputs
            st.markdown("### Expected Outputs")
            for output in pipeline.get("expected_outputs", []):
                st.write(f"✓ {output}")


        # V2 uses actual inspected files, not the advisory plan's tool list.
        st.markdown("### Dynamic execution v2")
        hint("Dynamic execution v2")
        st.caption("Local experimental execution. Results require independent scientific review.")
        from pathlib import Path
        default_dir = str(Path(__file__).resolve().parents[1] / "data" / "geo" / accession)
        input_dir = st.text_input("Local directory containing downloaded GEO files", value=default_dir, key="v2_input_" + accession, help='Select the accession folder containing original or processed inputs, not a previous result folder.')
        st.caption("Use the accession directory or a subdirectory containing processed input files. Do not select generated results.")
        with st.expander("Optional dependency installation"):
            from backend.services.dependency_manager import catalog
            profile_labels={p["id"]:p["label"] for p in catalog()}
            approved_profiles=st.multiselect("Approve optional packages for this run (download only if needed)",
                list(profile_labels),format_func=lambda x:profile_labels[x],key="dependency_approval_"+accession, help='Allow only approved package profiles in a separate trusted Docker build; analysis scripts have no network access.')
            st.caption("Approved packages are installed from trusted recipes in a separate Docker build. Generated scripts remain offline. First installation can take several minutes and use disk space.")
        if st.button("Generate and execute scripts (v2)", help='Inspect local files, generate one stage at a time and run in isolated Docker; may block when scientific evidence is insufficient.'):
            try:
                response = requests.post(f"{API_URL}/api/dynamic/execute", json={
                    "accession": accession, "objective": selected.get("question") or selected.get("title"),
                    "input_dir": input_dir, "metadata": metadata, "plan": pipeline, "dependency_profiles": approved_profiles
                }, timeout=30)
                response.raise_for_status()
                st.session_state["v2_run_id"] = response.json()["run_id"]
            except requests.RequestException as exc:
                st.error(str(exc))
                if getattr(exc, "response", None) is not None:
                    st.error(exc.response.text)

        run_id = st.session_state.get("v2_run_id")
        if run_id:
            @st.fragment(run_every="3s")
            def display_dynamic_progress():
                try:
                    response = requests.get(f"{API_URL}/api/dynamic/status/{run_id}", timeout=10)
                    response.raise_for_status()
                    run = response.json()
                except requests.RequestException as exc:
                    st.warning(f"Unable to retrieve run status: {exc}")
                    return
                st.write(f"Run {run_id} | {run['accession']} | {run['status']}")
                st.progress(run["completed"] / max(run["total"], 1), text=run["stage"])
                if run.get("error"):
                    st.warning(run["error"])
                if run["status"] == "executed_unvalidated":
                    st.success("Scripts executed. Scientific validation is still required.")
                st.code(run["directory"], language=None)
                if run.get("dependency_environments"):
                    with st.expander("Prepared dependency environments"):
                        st.json(run["dependency_environments"])
                for step in run["steps"]:
                    with st.expander(f"{step['stage']} · attempt {step['attempt']} · {step['status']}"):
                        st.write(step.get("reason", ""))
                        if step.get("script"):
                            st.code(step["script"], language=None)
                        if step.get("code_preview"):
                            st.code(step["code_preview"], language=step.get("language", "python"))
                        if step.get("error"):
                            st.error(step["error"])
                        if step.get("log_tail"):
                            st.code(step["log_tail"], language=None)
                        for item in step.get("artifacts", []):
                            st.write(f"{item['name']} ({item['bytes']} bytes)")
            display_dynamic_progress()


from results_dashboard import load_dashboard
load_dashboard(API_URL)

# ============================================================
# PUBLICATION VALIDATION
# ============================================================

st.divider()
st.header("🔬 Publication Validation")
st.caption(
    "Reconstruct published expression scores and compare them "
    "against GEO expression data using deterministic calculations."
)

with st.expander("How does this validation work?"):
    st.markdown("""
    1. Upload an expression matrix and published results table.
    2. Select the control and treatment expression columns.
    3. The backend calculates:

       `log2((treatment + pseudocount) / (control + pseudocount))`

    4. Published and reconstructed scores are matched one-to-one
       within each gene symbol.
    5. The engine reports matched, unmatched and conflicting records.

    **Important:** Score-assisted matching is not independent
    identifier-level validation. Numerical agreement does not
    establish biological correctness.
    """)

with st.form("publication_validation_form"):

    expression_file = st.file_uploader(
        "Upload expression matrix (TSV)",
        type=["tsv", "txt"],
        key="publication_expression",
    )

    published_file = st.file_uploader(
        "Upload published results table (TSV)",
        type=["tsv", "txt"],
        key="publication_results",
    )

    col1, col2 = st.columns(2)

    with col1:
        control_column = st.text_input(
            "Control expression column",
            value="bira",
         help='Column containing the baseline or control expression values.')

    with col2:
        treatment_column = st.text_input(
            "Treatment expression column",
            value="fosl1b11_bira",
         help='Column containing the condition being compared against control.')

    col3, col4 = st.columns(2)

    with col3:
        pseudocount = st.number_input(
            "Pseudocount",
            min_value=0.000001,
            value=1.0,
            format="%.6f",
         help='Small positive offset added before a log or ratio to avoid division by zero. Use the published definition.')

    with col4:
        tolerance = st.number_input(
            "Matching tolerance",
            min_value=0.0,
            value=0.000001,
            format="%.8f",
         help='Maximum numerical difference accepted when comparing reconstructed values.')

    submitted = st.form_submit_button(
        "Run Publication Validation",
        type="primary",
        use_container_width=True,
    )


if submitted:

    if not expression_file or not published_file:
        st.error("Please upload both TSV files.")

    elif not control_column.strip() or not treatment_column.strip():
        st.error("Please provide both expression column names.")

    else:
        with st.spinner(
            "Uploading files and running scientific validation..."
        ):
            try:
                files = {
                    "expression_file": (
                        expression_file.name,
                        expression_file.getvalue(),
                        "text/tab-separated-values",
                    ),
                    "published_file": (
                        published_file.name,
                        published_file.getvalue(),
                        "text/tab-separated-values",
                    ),
                }

                data = {
                    "control_column": control_column.strip(),
                    "treatment_column": treatment_column.strip(),
                    "pseudocount": str(pseudocount),
                    "tolerance": str(tolerance),
                }

                response = requests.post(
                    f"{API_URL}/api/publication/validate",
                    files=files,
                    data=data,
                    timeout=180,
                )

                if response.status_code != 200:
                    try:
                        detail = response.json().get(
                            "detail", response.text
                        )
                    except ValueError:
                        detail = response.text

                    st.error(
                        f"Validation failed "
                        f"(HTTP {response.status_code}): {detail}"
                    )

                else:
                    result = response.json()
                    st.session_state[
                        "publication_validation_result"
                    ] = result

            except requests.exceptions.ConnectionError:
                st.error(
                    "Cannot connect to FastAPI. "
                    "Check that the backend is running on port 8010."
                )

            except requests.exceptions.Timeout:
                st.error(
                    "Validation timed out. Try smaller input files."
                )

            except Exception as exc:
                st.error(f"Unexpected error: {exc}")


# Display results outside the form so they persist across reruns.

result = st.session_state.get(
    "publication_validation_result"
)

if result:

    st.divider()
    st.subheader("Validation Results")

    summary = result.get("summary", {})

    status = result.get("overall_status", "UNKNOWN")

    if status == "PASS":
        st.success("Validation completed successfully.")
    elif status == "WARNING":
        st.warning(
            "Validation completed with unresolved records "
            "or methodological limitations."
        )
    else:
        st.error(f"Validation status: {status}")

    metric_cols = st.columns(4)

    metric_cols[0].metric(
        "Published records",
        summary.get("published_records", 0),
    )

    metric_cols[1].metric(
        "Matched records",
        summary.get("matched_records", 0),
    )

    metric_cols[2].metric(
        "Within tolerance",
        summary.get("matched_within_tolerance", 0),
    )

    metric_cols[3].metric(
        "Unmatched records",
        summary.get("unmatched_records", 0),
    )

    st.metric(
        "Reconstruction rate",
        f"{summary.get('reconstruction_rate_percent', 0):.4f}%",
    )

    st.markdown("### Validation Findings")

    for finding in result.get("findings", []):

        label = (
            f"{finding.get('status')} | "
            f"{finding.get('check')}"
        )

        with st.expander(label):

            st.write(finding.get("message"))

            evidence = finding.get("evidence", {})

            if evidence:
                st.json(evidence)

    matches = result.get("matches", [])
    unmatched = result.get("unmatched", [])

    st.markdown("### Matched Records")

    if matches:
        import pandas as pd

        matches_df = pd.DataFrame(matches)

        st.dataframe(
            matches_df,
            use_container_width=True,
            hide_index=True,
        )

        st.download_button(
            "Download matched records (TSV)",
            data=matches_df.to_csv(
                sep="\t", index=False
            ).encode("utf-8"),
            file_name="publication_matches.tsv",
            mime="text/tab-separated-values",
        )

    st.markdown("### Unmatched Records")

    if unmatched:
        unmatched_df = pd.DataFrame(unmatched)

        st.dataframe(
            unmatched_df,
            use_container_width=True,
            hide_index=True,
        )

        st.download_button(
            "Download unmatched records (TSV)",
            data=unmatched_df.to_csv(
                sep="\t", index=False
            ).encode("utf-8"),
            file_name="publication_unmatched.tsv",
            mime="text/tab-separated-values",
        )
    else:
        st.success("No unmatched records.")

    st.download_button(
        "Download complete validation report (JSON)",
        data=__import__("json").dumps(
            result, indent=2
        ).encode("utf-8"),
        file_name="publication_validation_report.json",
        mime="application/json",
    )
