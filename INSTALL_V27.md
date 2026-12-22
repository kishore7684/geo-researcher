# GEO Researcher v2.7 — reviewed single-cell atomic workflow

Incremental patch for v2.6.2. Stop backend and frontend. Docker Desktop and Ollama can remain running.

Windows CMD:
```cmd
cd /d C:\Users\Kishore\geo_researcher\myproject\geo-research-copilot
mkdir backup_v262
copy backend\services\dynamic_executor.py backup_v262\
powershell -NoProfile -Command "Expand-Archive -LiteralPath '%USERPROFILE%\Downloads\geo_dynamic_v27_patch.zip' -DestinationPath '.' -Force"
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

GSE67602 custom objective (exactly):
```
Reviewed single-cell counts: GSE67602_Joost_et_al_expression.txt.gz | genes_by_cells | UMI | cells=1422
```
Use downloaded_v25 directory and approve Single-cell. Click Plan Custom Pipeline if necessary, then Generate and execute scripts (v2). The advisory pipeline may still be inaccurate; the explicit execution route bypasses dynamic generation and does not use the advisory plan. It uses the existing approved single-cell image and offline Docker isolation. No new Docker build required if compatible cached image exists.

This objective explicitly asserts the user has reviewed the input orientation, units and number of cells. It works for other staged delimited count tables using the same grammar, with their own filename and expected cell count; allowed units UMI/read_counts only. It never activates for ordinary custom objectives and does not replace the LLM route. No automatic inference of units or orientation.

Stages: explore, preprocess, normalize, pca, neighbors, cluster, report. Each trusted stage writes a standalone auditable Python script, runs independently in Docker and must produce the expected files before the next starts. No LLM is involved on this specific route. A deterministic stage stops on failure rather than repeating identical code.

Artifacts under the new run's previous/:
- preprocess/prepared.h5ad, cell_qc.tsv, qc_summary.json
- normalize/normalized.h5ad
- pca/pca.h5ad
- neighbors/neighbors.h5ad
- cluster/analyzed.h5ad
- report/cluster_assignments.tsv, cluster_sizes.tsv, umap.png, methods.txt

Exploratory defaults: basic zero-library cell/rare gene filtering (gene detected in >=3 cells), exclude ERCC from clustering but record its per-cell counts and percentage, preserve raw counts of retained cells/features, normalize total 10k + log1p, Seurat HVG up to 2000, up to 30 PCA components, up to 15 neighbors, Leiden resolution 0.5, seed 0. No batch correction, cell-type annotation, doublet detection or clinical claims. These defaults require independent review; this is not a reproduction of the Joost publication. Duplicate identifiers, noninteger/negative/nonfinite values or inconsistent matrix dimensions stop the run. 60 million expression fields maximum, 2 Mi characters per line. Prior Docker 4GiB RAM, 2 CPU, 600s per script, 64MiB individual output limit and 256MiB total per stage still apply. H5AD output uses gzip compression. Source and intermediate copies consume disk space.

65 tests passed locally, including actual pandas/scipy transposition/count validation, synthetic matrix, mocked worker stages and regression suite. Scanpy/AnnData Docker runtime was not available for local execution in this environment, so actual PCA, Leiden, UMAP on your machine are unverified. See execution logs if a stage fails. No change to base image/registry, existing verified DESeq2, publication validation or ordinary LLM-generated workflows.
