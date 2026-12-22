# GEO Researcher Dynamic Execution v2.3 (incremental patch for v2.2)

Stop the backend and Streamlit first. Keep Docker Desktop and Ollama running.
From Windows CMD:

```cmd
cd /d C:\Users\Kishore\geo_researcher\myproject\geo-research-copilot
mkdir backup_v22
copy backend\services\dynamic_executor.py backup_v22\dynamic_executor.py
copy backend\services\dynamic_llm.py backup_v22\dynamic_llm.py
copy backend\services\stage_validation.py backup_v22\stage_validation.py
powershell -NoProfile -Command "Expand-Archive -LiteralPath '%USERPROFILE%\Downloads\geo_dynamic_v23_patch.zip' -DestinationPath '.' -Force"
.venv\Scripts\activate
python -m unittest discover -s tests -p "test*.py" -v
set ENABLE_LOCAL_DYNAMIC_EXECUTION=1
python -m uvicorn backend.main:app --host 127.0.0.1 --port 8010
```

Open another CMD, go to the project, activate the venv and run Streamlit
with the same settings as before:

```cmd
python -m streamlit run frontend/app.py --server.address 127.0.0.1
```

For GSE99884 (after independently reviewing sample_metadata.tsv), start a NEW
dynamic execution with this exact objective:

    DESeq2 verified two-group: Clioquinol vs DMSO_control

This is an explicit opt-in to a standard two-group workflow, not a general
natural-language pipeline. The condition labels must exactly match the reviewed
metadata and the input workbook must pass the v2.2 raw-labeled integer table
inspection. Other public accessions can use it with their own exact reviewed
condition labels. The analysis subsets those two groups, uses a total-count
filter >=10 and a condition-only DESeq2 Wald analysis with alpha=0.05, and
creates a result table, methods, session info, volcano PNG and report. It is not
appropriate for paired/repeated measures, confounded groups or additional
covariates. Additional metadata columns are deliberately rejected in this
route so they are not silently ignored. Review possible day/batch effects and
replicates separately. 'Verified' refers to the workflow input/contract checks,
not independent scientific validation or publication reproduction.

Normal natural-language objectives still use dynamic Python/R generation.
The generic runner now has compact prompts, explicit prior artifact paths,
a larger output budget on truncation retries (1800 -> 3000; 6144 context),
clearer block/run rules, and concrete input-path checks for the count route.
These changes do not guarantee all model generations will succeed; the
character budget is not a tokenizer guarantee. No Docker rebuild required for
an existing v2.2 image with DESeq2 installed.

Results are saved under data/dynamic_runs_v2/<new_run_id>/previous/analysis/
and previous/report/. Old runs and publication validation are unaffected.
Backend restart still marks unfinished runs interrupted; resume not implemented.

Tested: 28 Python unit/regression tests pass against v2.2 base, including the
trusted extraction script on synthetic data and mocked Docker stage orchestration.
R/DESeq2, Docker and Ollama were unavailable in this workspace, so the R
analysis/report scripts are not live-tested here; actual results need independent
scientific review. On failure send the analysis execution.log, generated script,
and run status instead of changing the dataset again.
