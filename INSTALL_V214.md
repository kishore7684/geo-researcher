# GEO Researcher v2.14 — Processed scATAC-seq and paired RNA–ATAC

Incremental patch for v2.13. Stop both local servers. All previous execution and dashboard modules remain unchanged. New independent workflow under data/multiome_runs_v214.

## Windows CMD 1
```cmd
cd /d C:\Users\Kishore\geo_researcher\myproject\geo-research-copilot
mkdir backup_v213
copy backend\routers\dynamic.py backup_v213\dynamic.py
copy frontend\results_dashboard.py backup_v213\results_dashboard.py
powershell -NoProfile -Command "Expand-Archive -LiteralPath '%USERPROFILE%\Downloads\geo_dynamic_v214_patch.zip' -DestinationPath '.' -Force"
.venv\Scripts\activate
python -m unittest discover -s tests -p "test*.py" -v
set ENABLE_LOCAL_DYNAMIC_EXECUTION=1
python -m uvicorn backend.main:app --host 127.0.0.1 --port 8010
```
Keep open. Start Docker Desktop. Verify http://127.0.0.1:8010/docs opens.

## Windows CMD 2
```cmd
cd /d C:\Users\Kishore\geo_researcher\myproject\geo-research-copilot
.venv\Scripts\activate
python -m streamlit run frontend/app.py --server.address 127.0.0.1
```
Open scATAC-seq and paired RNA–ATAC above Research results dashboard. No GEO metadata or LLM needed.

## Synthetic smoke test
The included 40 artificial matched cells, 60 artificial peaks and 50 artificial genes contain two simulated accessibility/expression patterns and reversed RNA barcode order (to test reordering). Not a real study or real reference genome.
```cmd
mkdir data\geo\GSE000000\v214_smoke
copy examples\multiome_smoke\* data\geo\GSE000000\v214_smoke\
```
Accession GSE000000 (fictional local path only); directory data\geo\GSE000000\v214_smoke. Check paired RNA and ATAC. Inspect matrix dimensions and cell IDs. Set minimum ATAC peaks=2, minimum RNA genes=2, minimum cells detecting a feature=2. Provenance "Synthetic paired count matrix smoke test, artificial coordinates and cells." Confirm inputs and approve Scanpy dependency preparation. Run and refresh. If existing v2.7 single_cell image cache matches the current base it is reused. Otherwise approved package build may take several minutes. Download outputs individually. Try ATAC-only mode by unchecking paired.

## Real inputs
One file each, plain or .gz, exactly these basenames:
- atac_matrix.mtx — Matrix Market coordinate integer general, features × cells, positive integer coordinate entries, no duplicate coordinates or explicit zero entries.
- atac_peaks.tsv — no header; three BED columns chromosome/start/end (0-based half-open).
- atac_barcodes.tsv — no header, one unique exact cell ID per line.
- Paired only: rna_matrix.mtx, rna_genes.tsv (one unique gene ID per line, or 10x three column Gene Expression features), rna_barcodes.tsv (one ID per line).
Split a mixed feature matrix by modality before use. Exact paired cell IDs must match as sets; reordered deterministically. No suffix stripping, intersection, unpaired integration or guessed biological identity.

QC uses detected features and positive totals, then feature detection filter. Empty retained rows cause explicit failure. ATAC counts are in-peak matrix totals, NOT total fragments. TF=counts/cell total, IDF=log(1+n_cells/detection frequency), sparse TF-IDF then truncated SVD; use LSI excluding component 1 (depth correlation reported, exclusion not a guarantee). RNA total 10,000 log1p, top 1,000 variable genes, centered PCA. Equal modality scaling of standardized LSI and PCA, concatenation. NOT WNN (does not learn cell-specific weights). Scanpy neighbors, Leiden 0.5 and UMAP seed 0 for ATAC, RNA, and integrated representations. Separately visualized, not aligned UMAP spaces. No FASTQ or fragments processing, FRiP/TSS QC, peak calling, doublet detection, batch correction, differential accessibility, motif/gene linking, cell-type annotation or claim of biological validation. H5AD is embedding-only, X is latent representation, not counts/expression; not compatible with prior expression-analysis extensions.

Outputs: cell QC/embedding tables, peak QC, LSI, optional RNA PCA/selected genes, UMAP PNGs, methods, embedding-only H5AD. Snapshot and structural audit checks barcodes, retention thresholds, finite coordinates and score IDs. Does not independently reproduce UMAP/Leiden or scientific results. Limits: 20,000 cells, 300,000 features per modality, 5 million declared nonzero entries combined, 128 MiB per input, existing 4 GB RAM/2 CPU/600 seconds/64 MiB individual output limit. No arbitrary package install; original trusted single_cell dependency recipe and offline execution.

97 regression/unit tests passed. Sparse TF-IDF/LSI, PCA and exact paired-cell reordering tested. Actual Docker/Scanpy UMAP, Leiden, H5AD and Streamlit/Altair not runnable in build environment; validate locally using synthetic fixture. No real dataset or scientific benchmark was run. For distinction from WNN see https://satijalab.org/seurat/articles/weighted_nearest_neighbor_analysis.
