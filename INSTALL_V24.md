# GEO Researcher v2.4 — incremental patch for v2.3

Stop the backend and Streamlit first (Ctrl+C). Keep Docker Desktop and Ollama running.

Windows CMD:

```cmd
cd /d C:\Users\Kishore\geo_researcher\myproject\geo-research-copilot
mkdir backup_v23
copy backend\services\dynamic_executor.py backup_v23\dynamic_executor.py
copy backend\services\verified_deseq2.py backup_v23\verified_deseq2.py
copy backend\routers\dynamic.py backup_v23\dynamic.py
copy frontend\app.py backup_v23\app.py
powershell -NoProfile -Command "Expand-Archive -LiteralPath '%USERPROFILE%\Downloads\geo_dynamic_v24_patch.zip' -DestinationPath '.' -Force"
.venv\Scripts\activate
python -m unittest discover -s tests -p "test*.py" -v
set ENABLE_LOCAL_DYNAMIC_EXECUTION=1
python -m uvicorn backend.main:app --host 127.0.0.1 --port 8010
```

In a second CMD:

```cmd
cd /d C:\Users\Kishore\geo_researcher\myproject\geo-research-copilot
.venv\Scripts\activate
python -m streamlit run frontend/app.py --server.address 127.0.0.1
```

No Docker rebuild required. Existing v2.3 requirements (pandas, numpy, scipy, openpyxl, Streamlit including Altair, requests, FastAPI) are used. The frontend app is based on the v2 patch; preserve/remerge any custom local frontend edits from backup.

## View existing results
Open http://127.0.0.1:8501. In Research results dashboard enter the completed run ID:
384ad3659e10499d92a3b60a7bf33140
Click Load results. The completed v2.3 artifact set and original staged inputs are used. No rerun required for numerical checks, interactive volcano, thresholds and downloads.

## Generate new diagnostics
Use the exact same reviewed objective:
DESeq2 verified two-group: Clioquinol vs DMSO_control

A NEW run attempts PCA, MA and heatmap in addition to the original volcano report. The PCA uses up to 500 most variable VST genes; heatmap up to 30, row-scaled. Plot failures are recorded as diagnostics warnings and do not discard a valid DESeq2 table. Run status remains executed_unvalidated; numerical audit is a separate status. New numerical_audit.json is saved at the run root. Old completed run audits are computed on demand.

## Publication comparison
Upload a TSV/CSV reference with a gene ID and explicitly log2-fold-change column in the dashboard, select columns and confirm matching organism/contrast/scale. Optionally reverse sign if the reference contrast is reversed. Metrics and matched comparison table are computed deterministically. If source workbook has an explicitly normalized column block with exact _raw -> _norm sample pairing, compare computed effects automatically to normalized group mean ratios (excluding zero group means). These are consistency checks, not independent statistical reproduction or assertion of biological validity. No automatic supplementary table scraping; optional annotation TSV has gene_id and gene_symbol columns. Interpretation is a descriptive deterministic summary, not LLM medical or biological conclusions.

## Testing and limits
34 unit/regression tests pass over v2.3; audited the uploaded actual GSE99884 output against the original workbook, with 5915 exact filtered IDs, 777 DEGs, numeric checks passed and normalized reference Pearson r=0.999927655 on 5913 genes with nonzero means. The test reconstructed the condition mapping from prior report/workbook for numerical checks, not as independent provenance verification. Python modules syntax-checked; live Streamlit, R/Docker and Ollama not available for testing here; new diagnostic plots and UI require verification locally. The local-only execution restrictions are retained; do not expose the service publicly. Advanced designs, automatic resume, and automatic external annotation/retrieval are not part of this patch. Other custom objectives preserve dynamic generation; the numerical audit specifically supports the verified two-group DESeq2 route.
