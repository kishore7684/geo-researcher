# GEO Researcher v2.9 — GRN pilot and pathway enrichment

Incremental patch for v2.8. Stop both servers before installation. Keep the existing completed single-cell run and marker products. No new base image build or rerun is required for the dashboard.

Windows CMD:
```cmd
cd /d C:\Users\Kishore\geo_researcher\myproject\geo-research-copilot
mkdir backup_v28
copy backend\routers\dynamic.py backup_v28\dynamic.py
copy frontend\single_cell_dashboard.py backup_v28\single_cell_dashboard.py
powershell -NoProfile -Command "Expand-Archive -LiteralPath '%USERPROFILE%\Downloads\geo_dynamic_v29_patch.zip' -DestinationPath '.' -Force"
.venv\Scripts\activate
python -m unittest discover -s tests -p "test*.py" -v
set ENABLE_LOCAL_DYNAMIC_EXECUTION=1
python -m uvicorn backend.main:app --host 127.0.0.1 --port 8010
```
Second CMD:
```cmd
cd /d C:\Users\Kishore\geo_researcher\myproject\geo-research-copilot
.venv\Scripts\activate
python -m streamlit run frontend/app.py --server.address 127.0.0.1
```
Open Research results dashboard, load run `976dfeac872042bbbc2b49c050e7a0cd`. Ensure Docker Desktop is running.

## GRN tab
Upload a reviewed species-matched TF identifier list (UTF-8, one exact gene identifier per line, no header). Record source, release, organism and identifier namespace. Check the review and dependency approval boxes. Start with 20 TFs and 10 non-TF targets. Refresh status. The existing trusted recipe installs pinned Arboreto and Scanpy dependencies if needed in a separate Docker build. The analysis script runs offline. Matching is exact and case-sensitive; do not use human gene names for mouse data. No valid reference is shipped because the matrix namespace and reference provenance must be reviewed. Outputs: edges, TF and target coverage, network summary plot, methods. Per-target GRNBoost2 model kernel with fixed seed; expression variance selects limited candidates. Importance ranks apply only within one target. The plotted network is a bounded pilot, not genome-wide inference, causal connectivity, SCENIC or AUCell.

## Pathways tab
First complete v2.8 Marker genes analysis and select a cluster. Upload a local GMT file with the same species and exact gene identifiers. GMT format: pathway name, description, then gene IDs, tab-separated. Record the reference source and version. Review and start. Uses a one-sided hypergeometric test, BH correction over all tested pathways, overlap size 5–500 inclusive after intersection with retained genes. Top positive markers (20/50/100) from saved ranked table constitute the query. All retained expression genes are the background. No network calls or additional packages. This is descriptive ORA, not ranked GSEA or a claim of pathway activation. Download table, query, plot and methods.

## Testing and limitations
77 unit/regression tests passed in the assembled v2.8+v2.9 test tree. New Python modules compile. Actual Docker/Scanpy/Arboreto/Streamlit end-to-end execution is not available in the build environment; test locally with the small default pilot first. Existing execution limits apply (600 seconds, 4 GB memory, individual artifacts up to 64 MiB); the first dependency build may take several minutes and use disk space. Results remain research-use-only and independently unvalidated. Jobs preserve the original completed run and prior artifacts. Failed or interrupted jobs can be restarted and preserve logs. No automatic download of biological references. No new LLM calls for these two optional extensions.
