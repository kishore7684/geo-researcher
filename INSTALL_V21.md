# GEO Researcher v2.1 — deterministic data exploration patch

Apply over v2, not the original repository alone. Changes: three backend service files (two replacements, one new), updated test suite and this guide. No frontend, .env, database, Docker image, or legacy workflow changes.

1. Stop Uvicorn with Ctrl+C.
2. In Windows CMD, from the project root, back up the v2 files:

```cmd
mkdir backup_v2
copy backend\services\dynamic_executor.py backup_v2\dynamic_executor.py
copy backend\services\dynamic_llm.py backup_v2\dynamic_llm.py
copy tests\test_dynamic_v2.py backup_v2\test_dynamic_v2.py
```

3. Extract ZIP into the root, replacing the existing files:
```cmd
powershell -NoProfile -Command "Expand-Archive -LiteralPath '%USERPROFILE%\Downloads\geo_dynamic_v21_patch.zip' -DestinationPath '.' -Force"
```
4. Keeping your existing environment and Docker image:
```cmd
.venv\Scripts\activate
python -m unittest discover -s tests -p test_dynamic_v2.py -v
set ENABLE_LOCAL_DYNAMIC_EXECUTION=1
python -m uvicorn backend.main:app --host 127.0.0.1 --port 8010
```
5. Keep Ollama and Docker Desktop running. Return to Streamlit and click Generate and execute scripts (v2) again with the same objective and folder. This creates a new run; existing runs are unchanged.

Expected: deterministic exploration before the LLM is called. See the Explore row in the run UI and the measured evidence in:
```
data/dynamic_runs_v2/<new_run_id>/previous/explore/data_profile.json
data/dynamic_runs_v2/<new_run_id>/previous/explore/data_summary.txt
```
The next stages still generate and execute one script per LLM call.

Verified on archived GSE99884 workbook: candidate header row 2; 7,126 data rows; eight raw-labeled columns contain nonnegative integer values with no missing cells. Column names do not establish biological replicate independence, and raw labeling alone does not establish assay provenance. Analysis must still verify both. If the model refuses before generating a preparation/inspection script, retry; after 3 failed attempts the status is failed, not proof that data are unsuitable. A refusal citing genuine scientific design limitations is retained during analysis. The raw-refusal guard is a heuristic, not a semantic verifier; repeated refusal can still fail. No automatic coercion of normalized data or fabrication of sample labels.

Scope: deterministic profiles for XLSX, CSV/TSV/TAB and supported gzip CSV/TSV, bounded rows/cells/sheets. Heuristic header recognition may need refinement for unusual datasets; partial/unrecognized profiles are not evidence of absence. Existing plain text previews still work. The full profile is saved and mounted read-only. LLM prompts carry compact facts; it may still generate bad code. Verified 16 mocked unit tests plus actual archived workbook profiling; no live Windows/Docker/Ollama test in this environment. Use only local research data; not production multi-tenant SaaS.
