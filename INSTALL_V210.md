# GEO Researcher v2.10 — Reference-based cell type annotation

Incremental patch for v2.9. Stop both local servers before extracting. Keep your original data and all previous run folders. No new Docker image or packages are required for the annotation module.

## Windows CMD 1
```cmd
cd /d C:\Users\Kishore\geo_researcher\myproject\geo-research-copilot
mkdir backup_v29
copy backend\routers\dynamic.py backup_v29\dynamic.py
copy frontend\single_cell_dashboard.py backup_v29\single_cell_dashboard.py
powershell -NoProfile -Command "Expand-Archive -LiteralPath '%USERPROFILE%\Downloads\geo_dynamic_v210_patch.zip' -DestinationPath '.' -Force"
.venv\Scripts\activate
python -m unittest discover -s tests -p "test*.py" -v
set ENABLE_LOCAL_DYNAMIC_EXECUTION=1
python -m uvicorn backend.main:app --host 127.0.0.1 --port 8010
```
Keep this open. Verify http://127.0.0.1:8010/docs opens. If backend startup fails, preserve its error message.

## Windows CMD 2
```cmd
cd /d C:\Users\Kishore\geo_researcher\myproject\geo-research-copilot
.venv\Scripts\activate
python -m streamlit run frontend/app.py --server.address 127.0.0.1
```

## Usage
Load GSE67602 run 976dfeac872042bbbc2b49c050e7a0cd in Research results dashboard. Complete Marker genes first (requires Docker only for that prior extension). Open Cell types. Upload a TSV with exactly two columns, cell_type and gene_id, one positive marker per row. At least two candidate cell types, two distinct markers per type. A placeholder format template is available in the UI; do not use its example genes for real annotation. Obtain a curated mouse epidermis reference with the actual gene identifier namespace used by this dataset. Record provenance, release, tissue, species and namespace. Approve after review; click Generate annotation suggestions. No LLM, Docker or package installation is used for this bounded table-based computation.

The score is the fraction of a type's supplied positive markers matched among the cluster's positive ranked marker genes (rank <=20/50/100, positive score and positive log fold change). Minimum two matches, fraction >=0.30 and margin >=0.15 to the runner-up. These explicit heuristic thresholds are not calibrated error probabilities. Unassigned means insufficient or ambiguous evidence, not absence of the cell type. No missing-gene imputation, negative markers, reference alignment or trained classifier. Each cluster receives one suggestion, inherited by its cells. This can miss mixed clusters, unexpected cell types, and noncanonical expression. References are user-reviewed; no species/tissue inference. Results are research-use only.

Review candidates, edit each label or enter Unassigned, enter reviewer and rationale, and save. The annotated UMAP switches to reviewed labels. Download cluster and cell annotations, candidate scores, the input reference, methods, and reviewed outputs. Original clustering, marker, GRN and pathway products stay unchanged. Annotation states are stored under annotation_v210/<job_id> with separate review revision folders; previous revisions remain on disk. UI displays the newest revision. A stale review request is rejected.

## Scope and tests
81 unit/regression tests passed in the assembled backend test tree. Python modules compile. Live Windows/Streamlit/Docker UI and the actual GSE67602 annotation have not been run in this environment. Maximum 100 clusters, 200,000 cells, 10,000 ranked marker rows, 100 reference types, 200 genes per type, 1 MiB reference. No new dependency install for annotation. Existing v2.9 analyses preserved. Do not expose the local execution API publicly.
