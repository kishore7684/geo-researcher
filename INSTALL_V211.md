# GEO Researcher v2.11 — PAGA and Diffusion Pseudotime

Incremental patch for v2.10; preserve all original data and run directories. Stop both servers before patching. No new package or image build required if the pinned single-cell Scanpy image is still available.

## Windows CMD 1
```cmd
cd /d C:\Users\Kishore\geo_researcher\myproject\geo-research-copilot
mkdir backup_v210
copy backend\routers\dynamic.py backup_v210\dynamic.py
copy frontend\single_cell_dashboard.py backup_v210\single_cell_dashboard.py
powershell -NoProfile -Command "Expand-Archive -LiteralPath '%USERPROFILE%\Downloads\geo_dynamic_v211_patch.zip' -DestinationPath '.' -Force"
.venv\Scripts\activate
python -m unittest discover -s tests -p "test*.py" -v
set ENABLE_LOCAL_DYNAMIC_EXECUTION=1
python -m uvicorn backend.main:app --host 127.0.0.1 --port 8010
```
Keep open; verify http://127.0.0.1:8010/docs opens. Start Docker Desktop.

## Windows CMD 2
```cmd
cd /d C:\Users\Kishore\geo_researcher\myproject\geo-research-copilot
.venv\Scripts\activate
python -m streamlit run frontend/app.py --server.address 127.0.0.1
```

## Use
Load completed run 976dfeac872042bbbc2b49c050e7a0cd in Research results dashboard. Open Trajectory. Select the cluster and exact root cell ID. Document the rationale based on evidence (or mark exploratory); confirm, click Run trajectory offline and refresh. No marker analysis or annotation prerequisite. Root cannot be inferred from a numeric cluster ID or UMAP location alone. The PAGA graph is full-graph undirected connectivity; it is displayed using centroids of the original UMAP, not a new embedding. DPT uses only the connected component containing the selected root, and cells outside get blank pseudotime (gray on UMAP). A different root can change pseudotime. Use a biologically justified root before interpretation. Compare alternative roots by running another job. Prior jobs are preserved on disk; the latest is shown in UI.

Outputs: pseudotime.tsv, trajectory_clusters.tsv, paga_edges.tsv, pseudotime.png, paga.png, trajectory_methods.json. Interactive UMAP, cluster summaries, edge threshold display and downloads. Outputs under trajectory_v211/<job_id>/output. Structural audit checks exact cell IDs, clusters, coordinates, root, reachability flags, component labels, value ranges, cluster counts and edge records. Prior artifacts checked by hash. Audit is not independent scientific validation.

Methods: Scanpy 1.11 PAGA model v1.2, full original neighbors, undirected, seed 0 diffusion map with min(15,root component size-2) dimensions and DPT min(10,diffmap dims), no DPT branching. PAGA visualization filter >=0.05 by default; all positive edges in export. No RNA velocity or inferred directional lineage. Relative pseudotime is not elapsed time; correlations alone do not demonstrate differentiation. No root or fate detection is claimed.

References: https://scanpy.readthedocs.io/en/1.11.x/generated/scanpy.tl.paga.html and https://scanpy.readthedocs.io/en/1.11.x/generated/scanpy.tl.diffmap.html and https://scanpy.readthedocs.io/en/1.11.x/generated/scanpy.tl.dpt.html

## Tests and limits
85 tests passed in assembled regression tree. All new Python modules compile. Actual Scanpy/Docker and Streamlit/Altair runtime unavailable here; verify locally. No new dependencies, no LLM. Existing global lock, 4 GB/2 CPU/600-second sandbox limits, 64 MiB per file remain. 20,000 cells, 60 million expression entries, 2–100 clusters, root component >=5 cells. If the recorded image is missing, the job fails explicitly. Original run and all prior analysis outputs are not modified.
