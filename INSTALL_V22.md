# GEO Researcher v2.2
Apply over v2.1. Back up backend/services/dynamic_executor.py and dynamic_llm.py, then extract this ZIP into the project root. No Docker rebuild or dependencies required if v2.1 works.

Windows CMD:
```cmd
cd /d C:\Users\Kishore\geo_researcher\myproject\geo-research-copilot
mkdir backup_v21
copy backend\services\dynamic_executor.py backup_v21\dynamic_executor.py
copy backend\services\dynamic_llm.py backup_v21\dynamic_llm.py
powershell -NoProfile -Command "Expand-Archive -LiteralPath '%USERPROFILE%\Downloads\geo_dynamic_v22_patch.zip' -DestinationPath '.' -Force"
.venv\Scripts\activate
python -m unittest discover -s tests -p "test*.py" -v
set ENABLE_LOCAL_DYNAMIC_EXECUTION=1
python -m uvicorn backend.main:app --host 127.0.0.1 --port 8010
```
Expected 21 tests if the v2.1 test suite and new tests are the only tests present. Keep Docker Desktop and Ollama running. Restart Streamlit as usual and create a new GSE99884 run using a DESeq2 objective.

## What changes
When a DESeq2 objective has exactly one complete, unambiguous Excel raw-labeled integer table and an explicit gene/feature ID header, preprocessing generates a trusted Python script from measured structure rather than asking Ollama to implement extraction. It executes in the existing Docker sandbox. It preserves raw sample names and values, checks gene IDs and numeric counts, and emits counts.tsv, sample_identifiers.tsv and qc.json. No accession-specific script. Other inputs retain the dynamic workflow. Explicit mount paths, limited exact-filename placeholder repair, stage-specific instructions, placeholder and fake PNG checks, and required result files for this route. These are heuristics/basic checks, not scientific validation or a security boundary.

## Design gate
For the simple independent-group DESeq2 route, analysis requires a researcher-reviewed sample_metadata.tsv in the selected accession input directory (same folder as Excel). It must have columns sample_id, condition, biological_unit; match every extracted sample exactly once; document distinct biological units and >=2 per condition. Do not fill made-up identifiers or infer independence from column names. The original archive includes processed/sample_metadata.tsv with sample_id and condition only; it may assist mapping, but it does not establish independent biological units. Confirm from study records before adding that column and copying the reviewed TSV alongside the Excel. Paired/confounded/complex experimental designs need separate review. Without this file, a blocked analysis after successful preprocessing is expected, not a failure. A valid-shaped metadata file is a researcher assertion, not proof of study design.

Results in data/dynamic_runs_v2/<run_id>/previous/preprocess/. Analysis is still dynamically generated in R; report is dynamically generated. Result-table numeric and PNG signature checks do not establish statistical validity. No live Docker/Ollama run performed here. Actual workbook extraction locally exercised using the trusted script with temp mount equivalents; 7126 unique genes x 8 raw columns. 21 unit tests passed before packaging. The code is local experimental, not public SaaS.
