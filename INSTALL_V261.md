# GEO Researcher v2.6.1 — API contract repair
Incremental patch for v2.6 only. Stop both backend and Streamlit before applying. Keep Docker Desktop and Ollama running.

In Windows CMD (assuming ZIP saved in Downloads):
```cmd
cd /d C:\Users\Kishore\geo_researcher\myproject\geo-research-copilot
mkdir backup_v26
copy backend\services\dynamic_executor.py backup_v26\
copy backend\services\dynamic_llm.py backup_v26\
copy backend\services\dataset_inspector.py backup_v26\
powershell -NoProfile -Command "Expand-Archive -LiteralPath '%USERPROFILE%\Downloads\geo_dynamic_v261_patch.zip' -DestinationPath '.' -Force"
.venv\Scripts\activate
python -m unittest discover -s tests -p "test*.py" -v
```
Start backend:
```cmd
set ENABLE_LOCAL_DYNAMIC_EXECUTION=1
python -m uvicorn backend.main:app --host 127.0.0.1 --port 8010
```
Open a second CMD:
```cmd
cd /d C:\Users\Kishore\geo_researcher\myproject\geo-research-copilot
.venv\Scripts\activate
python -m streamlit run frontend/app.py --server.address 127.0.0.1
```

Existing cached optional-dependency images remain valid; no mandatory rebuild or host pip install. Start a new run rather than attempting to resume the failed run. Select Single-cell only for a first clustering test. For GSE67602, use the same downloaded_v25 directory and a focused objective:

Inspect GSE67602_Joost_et_al_expression.txt.gz, actual headers, dimensions, cell/gene axes, missing values and documented expression units. Prepare AnnData with cells as rows and genes as columns. Do not infer raw counts from integer values alone. Normalize and log-transform only if justified by documented units; do not repeat existing transformations. Save prepared.h5ad and QC notes. In analysis, perform PCA, neighbors, Leiden clustering and UMAP only when input orientation and units are established; otherwise block with missing evidence. In report, render UMAP from actual results and report methods and limitations. Do not perform GRN inference, SCENIC or AUCell in this run.

GRN is a separate follow-up objective: supply a reviewed organism-matched TF list with matching identifiers and a suitable expression matrix. Arboreto grnboost2 is a function, not an importable grnboost2 package. The current GRN profile does not include pySCENIC or motif databases. GRNBoost2 network edges do not establish causation or validated regulons.

Changes:
- Guidance with stage-specific API examples for approved profiles.
- Targeted AST checks catch known invalid imports/calls, misuse of in-place defaults, inference in preprocessing/report, missing explicit TF list parameter, and direct H5AD reads of text files.
- Bad generated scripts are retained for review; known API errors are sent back in retry feedback without running them.
- Bounded preview of the first two delimited lines (including wide gzip tables) exposes observed field counts and first fields, with no unit/axis inference.
- No changes to approved package recipes, Docker isolation, or verified DESeq2.
- Static checks are not general API validation; aliases and dynamic Python can escape this limited diagnostic. The LLM can still produce errors; output requires scientific review. Existing Docker time and resource limits apply. Tests mock Docker/Ollama; no live package install, GSE67602 execution or GRN numerical test was conducted here.

Test result: 51 existing regression tests plus 6 new tests passed.
