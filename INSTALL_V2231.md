# GEO Researcher v2.23.1 — Differential expression routing hotfix

Requires v2.23 and earlier patches. This is an authenticated workspace hotfix,
not a change to the legacy GEO-only UI. It recognizes plain-language bulk
differential-expression objectives (not just explicit DESeq/edgeR mentions).
Ambiguous DE requests are routed to the reviewed bulk workflow instead of
letting the small LLM reject ordinary column names. Explicit alternative assay
objectives (e.g. single-cell or microarray) remain on their existing routes.
This is a conservative phrase-based classifier, not a universal intent parser.

Stop the frontend and backend with Ctrl+C after active jobs finish. From CMD:

```cmd
cd /d C:\Users\Kishore\geo_researcher\myproject\geo-research-copilot
mkdir backup_v223
copy backend\workspace_app.py backup_v223\backend_workspace_app.py
copy backend\services\workspace_objective.py backup_v223\workspace_objective.py
copy frontend\workspace_app.py backup_v223\frontend_workspace_app.py
powershell -NoProfile -Command "Expand-Archive -LiteralPath '%USERPROFILE%\Downloads\geo_dynamic_v2231_patch.zip' -DestinationPath '.' -Force"
.venv\Scripts\activate
python -m unittest discover -s tests -p "test*.py" -v
```

Backend:

```cmd
python -m uvicorn backend.workspace_app:app --host 127.0.0.1 --port 8011
```

Frontend (separate CMD, activated environment, repository root):

```cmd
python -m streamlit run frontend/workspace_app.py --server.address 127.0.0.1 --server.port 8502
```

The header and backend sidebar must both show 2.23.1. Open the old blocked
job and use Open project for count review, not Retry from frozen inputs.
Inspect count tables; select the gene ID and true raw-count sample columns.
Confirm count provenance and sample mapping/independent biological units using
the original study records or experimental metadata. Do not invent units.
Save reviewed count selection. Select treatment and control explicitly and
Queue reviewed contrast. Its job objective begins "DESeq2 verified two-group:".
A condition-only model is not suitable for paired, repeated or confounded
designs. EdgeR and GSEA are not added here. Existing jobs and database are
retained. Docker image and Ollama configuration are unchanged.

Tests include a synthetic matrix of 27,946 genes by 18 integer-compatible
columns with ordinary names; full matrix inspection, verified user-reviewed
subset, and trusted queue admission, not real-data biological validation.
Windows browser/UI and actual Docker execution on the user's data remain
untested.
