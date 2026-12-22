# GEO Researcher v2.8 — Single-cell results dashboard
Incremental patch for v2.7/v2.6 frontend and router. Stop both servers before applying. Keep the original completed run and Docker images. No rerun of GSE67602 is needed.

Windows CMD:
```cmd
cd /d C:\Users\Kishore\geo_researcher\myproject\geo-research-copilot
mkdir backup_v27
copy backend\routers\dynamic.py backup_v27\dynamic.py
copy frontend\results_dashboard.py backup_v27\results_dashboard.py
powershell -NoProfile -Command "Expand-Archive -LiteralPath '%USERPROFILE%\Downloads\geo_dynamic_v28_patch.zip' -DestinationPath '.' -Force"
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

## View completed results
Open **Research results dashboard**, enter Completed run ID:
```
976dfeac872042bbbc2b49c050e7a0cd
```
Click **Load results**. The original reviewed workflow's saved TSV/JSON/PNG results are used. No new analysis is triggered by viewing. The dashboard shows UMAP by cluster or QC metric, cluster selection and sizes, cell QC distributions, basic cross-artifact checks, methods and downloads (H5AD fetched only on explicit request). The DESeq2 dashboard and publication comparison remain unchanged. Inconsistent cell IDs, counts or cluster sizes are reported; these are not scientific validation.

## Optional marker characterization
Open **Marker genes**, click **Run marker analysis offline** and use Refresh marker status while running. Docker Desktop and the exact recorded Single-cell dependency image must be available. It uses the existing completed analyzed.h5ad, no new downloads or LLM. This is a separate background job, subject to the existing global execution lock and sandbox limits. Original ../previous/ products and run state remain unchanged. Marker artifacts are under markers_v28/<job_id>/output in the original run directory; failed jobs preserve logs. Existing completed marker analysis is reused, while failed/interrupted jobs can be retried. No automatic retry on restart.

Outputs: markers.tsv (top 100 per eligible cluster); marker_cluster_means.tsv; marker_heatmap.png (gene-wise z-score of cluster means); marker_methods.txt. Defaults: normalized log1p X, Wilcoxon rank-sum vs rest, BH per contrast, tie correction, >=3 cells in cluster and rest; up to 3 positive markers per cluster, capped at 60 distinct genes for heatmap. These are descriptive cluster characterizations, not independent biological-replicate inference; cluster labels are not cell types, and cluster-derived marker effects and p-values can be circular/inflated. No GRN or pathway analysis yet.

## Tests and limits
72 unit/regression tests passed (including QC/cluster ID checks, backward-compatible artifact routes, marker execution mocked, pinned image and immutable original data). Python modules compiled. Live Streamlit/Altair and Scanpy/Docker were unavailable here; the UI and actual marker statistics still need your local test. Original 64 MiB individual artifact limit and 600-second execution timeout remain. No extra package install or base rebuild required if your existing frontend and the recorded dependency image are present.
