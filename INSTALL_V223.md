# GEO Researcher v2.23 — custom dataset workspace and bulk workflow routing

Incremental patch over v2.22 (install v2.22 first if you have not already).
The authenticated workspace accepts an empty GEO accession; no fake accession
is needed. Existing accounts, projects, jobs, input files, and database are
retained. No migrations, new dependencies, Docker rebuild, or Ollama changes.

## Windows installation

Stop both workspace servers with Ctrl+C and let active jobs finish before
stopping the backend. In CMD from the repository root:

```cmd
cd /d C:\Users\Kishore\geo_researcher\myproject\geo-research-copilot
mkdir backup_v222
copy backend\workspace_app.py backup_v222\backend_workspace_app.py
copy backend\services\workspace_store.py backup_v222\workspace_store.py
copy frontend\workspace_app.py backup_v222\frontend_workspace_app.py
copy frontend\workspace_count_review.py backup_v222\frontend_workspace_count_review.py
powershell -NoProfile -Command "Expand-Archive -LiteralPath '%USERPROFILE%\Downloads\geo_dynamic_v223_patch.zip' -DestinationPath '.' -Force"
.venv\Scripts\activate
python -m unittest discover -s tests -p "test*.py" -v
```

Start Docker Desktop, then CMD 1:

```cmd
python -m uvicorn backend.workspace_app:app --host 127.0.0.1 --port 8011
```

CMD 2:

```cmd
cd /d C:\Users\Kishore\geo_researcher\myproject\geo-research-copilot
.venv\Scripts\activate
python -m streamlit run frontend/workspace_app.py --server.address 127.0.0.1 --server.port 8502
```

Open http://127.0.0.1:8502. Sign in as before. Header should show v2.23.
If the existing UI still appears, verify both servers are restarted.

## Fix the blocked GSE164073 job

Do not retry old job 81e55a07. Retry uses the original frozen objective.
In Projects, open the project with the actual eye count matrix. Correct its
accession to GSE164073 or clear it to use custom dataset mode.
In Review RNA-seq counts and experimental design, press Inspect project count
tables. Choose GSE164073_Eye_count_matrix.csv.gz / table, Gene as the identifier.
Choose the count columns for the desired comparison, e.g. MW1–MW6 for cornea.
Verify raw count provenance and sample condition mapping from study records,
and fill documented independent biological units. Condition suggestions are
heuristics, not verified experimental facts. Do not invent units or assume
that three sample numbers mean three independent biological replicates.

The supplied local logs report 27,946 genes and 18 sample columns with no
missing, negative, or fractional values and no duplicate gene IDs. Integer
compatibility alone is not proof of raw-count provenance or an appropriate
statistical design. If samples are paired or repeated or the design requires
batch adjustment, this simple condition-only method is not appropriate.

Save the review, select cornea_CoV2 as treatment and cornea_mock as control
(if verified), then click Queue reviewed contrast. Repeat for other tissues
as appropriate. The reviewed route uses deterministic DESeq2 and preserves
the original count columns, not a generated copy pretending to be analysis.

General objective requests with explicit DESeq/DESeq2 or edgeR mentions now
require a method-specific route rather than entering the generic LLM queue.
The combined DESeq/edgeR/GSEA request is not silently converted into a
DESeq2-only job; you must explicitly select the reviewed contrast.
edgeR and GSEA are not implemented in this trusted route. A standalone
custom enrichment objective is still dynamic, not scientifically validated.

## Custom Researcher

Create a project, leave GEO accession blank, add your objective and upload
supported local data files. Existing count review and general dynamic
workflows work with no GEO accession. Projects can later be edited to add
or clear a real accession; old jobs retain their original metadata.
Jobs preserve authentication, ownership, input snapshots and compute limits.
Custom mode is implemented in the authenticated workspace, not the legacy
accession-based frontend. It does not imply support for every file format,
analysis method, clinical workflow or experimental design. General objectives
still depend on the LLM and existing execution engine. No new packages were
added. Actual Windows UI and real-data Docker execution are not tested here.

## Tests
Four additional tests cover custom creation/update, reviewed custom job
worker handoff (mocked), general objective admission and frozen retry,
and explicit contrast/ownership.
Full assembled suite: 134 tests passed (including the four new tests).
