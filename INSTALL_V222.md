# GEO Researcher v2.22 — Workspace reviewed bulk count input

Incremental patch for v2.21. The authenticated workspace now has an owner-scoped
count review screen, condition label suggestions, validated metadata persistence
and one-click verified two-group DESeq2 contrast submission. No schema migration
or new runtime libraries. The existing core execution engine is unchanged.

## Windows installation

Stop both workspace servers using Ctrl+C. In the project CMD:
```cmd
cd /d C:\Users\Kishore\geo_researcher\myproject\geo-research-copilot
mkdir backup_v221
copy backend\workspace_app.py backup_v221\backend_workspace_app.py
copy backend\services\workspace_store.py backup_v221\workspace_store.py
copy frontend\workspace_app.py backup_v221\frontend_workspace_app.py
powershell -NoProfile -Command "Expand-Archive -LiteralPath '%USERPROFILE%\Downloads\geo_dynamic_v222_patch.zip' -DestinationPath '.' -Force"
.venv\Scripts\activate
python -m unittest discover -s tests -p "test*.py" -v
```

Backend (CMD 1):
```cmd
python -m uvicorn backend.workspace_app:app --host 127.0.0.1 --port 8011
```
Existing accounts still work; no registration invite required for sign-in.
Frontend (CMD 2):
```cmd
cd /d C:\Users\Kishore\geo_researcher\myproject\geo-research-copilot
.venv\Scripts\activate
python -m streamlit run frontend/workspace_app.py --server.address 127.0.0.1 --server.port 8502
```
Open http://127.0.0.1:8502. Keep both servers loopback-only; start Docker Desktop.

## GSE164073 example

Select existing project. Open Review RNA-seq counts and experimental design.
Inspect project count tables. Select GSE164073_Eye_count_matrix.csv.gz / table,
gene column Gene. Select verified integer count sample columns. The reported
local table has 27,946 rows and 18 sample columns. Numerical checks supplied
by the researcher found no missing/negative/fractional values or duplicate gene IDs.

For a first contrast, select the six cornea columns (MW1 through MW6). The name
heuristic suggests cornea_mock and cornea_CoV2; confirm against the source
study. Verify actual independently randomized/replicated experimental units
and whether donor pairing or batch effects require a different model. Enter
documented biological units; do not fill manufactured identifiers. If the
design is paired/repeated or independence cannot be established, do not run
this simple condition-only workflow. The supplied gene count table is not
proof of the experiment's biological design.

Provide study evidence and confirm only if verified. Save reviewed count
selection. If replacing an existing metadata/manifest, explicitly approve the
replacement (old job snapshots are untouched). Select Standard, choose
cornea_CoV2 as treatment and cornea_mock as control; Queue reviewed contrast.
This creates the exact verified DESeq2 objective and freezes the review and
original inputs without editing the general project objective. Do not retry
the old blocked job. For other tissue comparisons, select valid samples and
save a new review or use the same review if all included biological units
are independently verified. One contrast per job; no paired/multifactor modeling
or automatic remote GEO sample retrieval in this patch.

Review files are sample_metadata.tsv and reviewed_count_selection.json.
The backend rechecks integer-compatible columns, biological-unit assertions,
condition group sizes, exact sample IDs and hashes at queue time. Frozen
snapshots remain immutable and the existing trusted workflow validates again.
Condition suggestions are naming heuristics only. EdgeR and pathway/GSEA
execution are not added by this patch; they require separate reviewed workflows.
The patch includes 5 new tests; all 130 assembled tests passed here.
Windows frontend and actual GSE164073 Docker execution remain untested.
