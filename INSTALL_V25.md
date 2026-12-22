# GEO Researcher v2.5 — GEO acquisition and study setup
Incremental patch for working v2.4. Stop backend and Streamlit with Ctrl+C; keep Docker Desktop and Ollama running.

Windows CMD:

```cmd
cd /d C:\Users\Kishore\geo_researcher\myproject\geo-research-copilot
mkdir backup_v24
copy backend\services\dynamic_executor.py backup_v24\dynamic_executor.py
copy backend\services\count_preparation.py backup_v24\count_preparation.py
copy backend\services\data_explorer.py backup_v24\data_explorer.py
copy backend\routers\dynamic.py backup_v24\dynamic.py
copy frontend\app.py backup_v24\app.py
powershell -NoProfile -Command "Expand-Archive -LiteralPath '%USERPROFILE%\Downloads\geo_dynamic_v25_patch.zip' -DestinationPath '.' -Force"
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

No new dependencies or Docker rebuild. Restore/remerge custom local frontend edits from backup if needed.

## Test with existing GSE99884 first
Open http://127.0.0.1:8501. Use the new **GEO input setup** section near the top. You can bypass the advisory LLM pipeline entirely.

1. Enter GSE99884. Leave the directory pointing to your existing accession folder (or choose the specific directory containing the workbook).
2. Click Inspect local input tables. Select GSE99884_counts.xlsx / allcounts_DESeq_output, feature.IDs, the eight raw columns (NOT normalized columns).
3. Review the existing metadata (if present, it is prefilled). Enter the study evidence note. Only confirm biological units, provenance and the condition-only model if reviewed. Explicitly select replacement if metadata already exists; backups are kept.
4. Save reviewed design. Pick Clioquinol as treatment and DMSO_control as control.
5. Execute reviewed DESeq2 workflow. When finished, open its run ID in Research results dashboard.

## Discover another accession
Use Discover GEO files, select a processed supplementary file, and Download selected file. The downloader uses the NCBI GEO HTTPS series directory. It does not follow redirects or overwrite files. Files are saved in data/geo/GSE.../downloaded_v25 with a SHA-256 download receipt. Maximum individual download 128 MiB. If a series matrix is listed, Read GEO sample descriptions reads its sample header (not expression data). NCBI access on your computer is required; on DNS or server errors use locally downloaded files.
The wizard shows exact unique GSM/title matches only, not guessed mappings. Select the table, gene ID, and integer sample columns; confirm from study records that they are unnormalized gene-level counts. Enter all selected sample conditions and distinct biological units. The verified workflow is for independent groups, not paired, repeated or batch-adjusted designs.
Supported table parsing: XLSX, CSV, TSV, tab-separated TXT, CSV/TSV/TXT gzip. Input must fit existing bounded profiling limits and be unambiguous. Inspect manually if a header cannot be resolved. Archives (TAR/ZIP), FASTQ, raw methylation arrays, complex designs and large single-cell workflows are not supported by this new standard route. Custom LLM workflow remains available separately.
Review saves sample_metadata.tsv plus reviewed_count_selection.json and fingerprints the selected count file and metadata. Changes after review block the verified workflow until reviewed again. Existing v2.4 runs without a review manifest continue to work as before.

## Verification
42 unit/regression tests passed against v2.4 including mocked downloads, actual flat table extraction and metadata change checks. The input review was also exercised on the original GSE99884 workbook: 7126 rows, eight raw columns. Test fixture metadata was for numerical/structural testing, not independent validation.
Live NCBI HTTP, frontend Streamlit and Docker/R execution were not exercised in this environment. Automatic extraction of sample descriptions is not automatic proof of biological design. No publication scraping or universal autonomous tool selection; the verified route uses the explicit study review. The existing advisory/dynamic code path and results dashboard are preserved. Local-only restrictions remain; do not expose to the public internet.
