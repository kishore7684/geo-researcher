# GEO Researcher v2.15 — Scientific execution reports + v2.14 startup fix

Incremental patch for v2.14. Stop both servers before extracting. Existing analysis runs and files are unchanged. Report generation is read-only and uses standard library HTML generation, no new packages, Docker calls, or LLM calls.

## Windows CMD 1
```cmd
cd /d C:\Users\Kishore\geo_researcher\myproject\geo-research-copilot
mkdir backup_v214
copy backend\routers\dynamic.py backup_v214\dynamic.py
copy backend\services\multiome_math.py backup_v214\multiome_math.py
copy frontend\results_dashboard.py backup_v214\results_dashboard.py
powershell -NoProfile -Command "Expand-Archive -LiteralPath '%USERPROFILE%\Downloads\geo_dynamic_v215_patch.zip' -DestinationPath '.' -Force"
.venv\Scripts\activate
python -m unittest discover -s tests -p "test*.py" -v
set ENABLE_LOCAL_DYNAMIC_EXECUTION=1
python -m uvicorn backend.main:app --host 127.0.0.1 --port 8010
```
Keep open. Verify http://127.0.0.1:8010/docs. Fix: scikit-learn now imported only inside LSI/PCA functions, not at backend startup. Those two local numerical tests skip if scikit-learn is absent; actual container analysis still relies on approved Scanpy image. If desired, run python -m pip install scikit-learn to enable optional local tests.

## Windows CMD 2
```cmd
cd /d C:\Users\Kishore\geo_researcher\myproject\geo-research-copilot
.venv\Scripts\activate
python -m streamlit run frontend/app.py --server.address 127.0.0.1
```

## Generate a report
Open Scientific report generator above Research results dashboard. Choose execution type:
- dynamic: DESeq2 and completed single-cell (e.g. run 384ad3659e10499d92a3b60a7bf33140 for GSE99884; run 976dfeac872042bbbc2b49c050e7a0cd for GSE67602).
- methylation: completed run ID from DNA methylation analysis.
- multiome: completed run ID from ATAC/multiome panel.

Check Include latest completed single-cell extensions if desired. Generate scientific report, then Download scientific report (HTML). Open downloaded HTML locally in browser; Ctrl+P → Save as PDF. Figures are embedded and work without internet. PDF is produced by your browser, not the backend. No new analysis is launched. Reports require terminal completed status (executed_unvalidated or completed). Only saved allowlisted artifacts read, through the local-only API. Report generation acquires the existing execution lock to avoid concurrent local mutating jobs; wait for active jobs to finish.

Reports include research objective, recorded configuration, execution stage status and software/image evidence when present; saved methods, QC, numerical audit records (if available), preview tables, figures, artifact sizes and SHA-256, missing/truncated artifacts and research-use limitations. Source table summaries: DESeq2 selected with FDR <.05 and |log2FC| >=1; methylation selected with FDR <.05 and |delta beta| >=.1; cluster counts for applicable saved embedding tables. No statistical tests repeated. The most recent completed extension jobs included for single-cell are markers, annotation (including latest review), GRN, ORA, trajectory, and communication. Failed/not-started extensions are identified, not passed off as results.

Standalone report does not contain full underlying count tables or H5AD (H5AD only hashed when available). First 8 rows/10 columns of tabular files, bounded text excerpts, full summary only for tables scanned within bounds; max 1M rows/128 MiB decoded text per table, max 64 MiB per read artifact, 256 MiB aggregate artifact reads, 3 MiB each PNG/12 MiB total images, 24 MiB HTML. Missing or oversized images explicitly omitted. Reports contain no remote resources/scripts; generated HTML escapes data values. Original artifacts remain available in existing dashboards; report is not a full reproducible bundle. Generated timestamp and recorded SHA-256 identify report snapshot. No scientific or clinical claims made from expression alone.

## Testing
102 unit and regression tests passed in assembled test tree. Two optional multiome numerical tests skip on host without sklearn. Explicit backend-import-without-sklearn test passed, plus completed-run report, missing/incomplete gating, FDR effect summary, and HTML escaping tests. Live Windows Streamlit/browser print flow has not been tested here. Existing previous Docker workflow tests are mostly unit/mocked tests, not independent scientific validation.
