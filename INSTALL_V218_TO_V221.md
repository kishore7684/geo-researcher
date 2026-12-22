# GEO Researcher — combined v2.18–v2.21 patch + hover help

Install on the v2.17 project. This is one incremental patch, not four separate
installations. It adds an authenticated **local workspace mode** alongside the
original single-user app. All existing data and legacy workflows are preserved.
Use one mode at a time; do not run both backends/workers concurrently.

## 1. Installation (Windows CMD)
Stop the old frontend and backend with Ctrl+C, then:
```cmd
cd /d C:\Users\Kishore\geo_researcher\myproject\geo-research-copilot
mkdir backup_v217
xcopy backend backup_v217\backend /E /I /Y
xcopy frontend backup_v217\frontend /E /I /Y
powershell -NoProfile -Command "Expand-Archive -LiteralPath '%USERPROFILE%\Downloads\geo_dynamic_v218_to_v221_patch.zip' -DestinationPath '.' -Force"
.venv\Scripts\activate
python -m unittest discover -s tests -p "test*.py" -v
```
No new required packages; HTTP authorization test optionally uses httpx and skips
if absent. Existing Docker image and Ollama are used. Start Docker Desktop before
running jobs. If needed verify `docker info` and `ollama list`.

## 2. Workspace mode (new): CMD 1 — backend
```cmd
cd /d C:\Users\Kishore\geo_researcher\myproject\geo-research-copilot
.venv\Scripts\activate
python -c "import secrets; print(secrets.token_urlsafe(24))"
```
Copy the generated invite string. Set the environment variable by replacing the
placeholder with the actual generated value (do not use the placeholder as a secret).
```cmd
set "GEO_WORKSPACE_INVITE=PASTE_YOUR_GENERATED_SECRET_HERE"
python -m uvicorn backend.workspace_app:app --host 127.0.0.1 --port 8011
```
Keep this window open. Use exactly one worker; no --reload or --workers.
Registration is invite-gated. You can omit the invite variable on later launches
if no new accounts need registration. Existing users can still sign in.
The API is local only; it does not mount legacy APIs or interactive docs.

### CMD 2 — workspace frontend
```cmd
cd /d C:\Users\Kishore\geo_researcher\myproject\geo-research-copilot
.venv\Scripts\activate
python -m streamlit run frontend/workspace_app.py --server.address 127.0.0.1 --server.port 8502
```
Open http://127.0.0.1:8502. Create account using invite; username 3–32
characters, unique password 12–128 characters. Sign in.
- Projects → New project, accession GSE99884, name, and reviewed research objective.
- Upload GSE99884_counts.xlsx and reviewed sample_metadata.tsv from your original
  data folder. If you used explicit count selection, also upload
  reviewed_count_selection.json. Use the original files with reviewed design;
  do not invent biological replicate identities.
- Select resource profile and optional dependency recipes; select Queue analysis.
- Job queue → Refresh queue → select job. Inspect saved scripts, errors, stage
  progress, and output files; cancel queued/running jobs or retry terminal jobs.
- Successful jobs: download selected artifacts or the v2.17 reproducibility ZIP.
- Resource usage: view allocation-hour and user-specified hourly-rate estimates.
- Research help and tooltip icons: hover to see method/parameter definitions.

For an actual queue test, you can submit a second job while one is running;
the second stays queued. Cancel the queued job, then retry it from its original
frozen input snapshot. Restart the backend after a completed job and sign in
to confirm the history remains. A restart during an active job marks it
interrupted; retry restarts from frozen inputs, not a partially written stage.
The worker checks and removes its labeled interrupted analysis containers before
consuming the queue; start Docker if it waits for cleanup. Dependency builds and
LLM requests are not forcibly interrupted; cancellation and wall limits are checked
at safe boundaries. A running managed analysis container is polled and removed
on cancellation or container-stage timeout. Never kill arbitrary Docker containers.
Graceful shutdown requests cancellation; abrupt termination needs restart recovery.

### Resource limits
Profile      vCPU  RAM GiB  analysis container limit  job wall budget
small        1     2        5 min                     30 min
standard     2     4        10 min                    60 min
large        4     6        15 min                    120 min
Docker CPU/RAM limits apply to managed analysis containers, not Ollama or dependency
builds. Job wall budget is best-effort at checkpoints, not a strict total timeout
for uninterruptible calls. Cost = retained job elapsed hours × user-provided
hourly rate for selected profile; CPU-hours = elapsed hours × selected CPU allocation.
Not actual usage measurement, cloud billing, or payment. Use a single currency.
Queue one active job globally, up to five queued/running per account,
20 projects, 30 retained jobs, 25 accounts; input max 32 MiB/file and
128 MiB/project; owner data admission/checkpoint threshold 2 GiB (not a hard
filesystem quota). The 64 MiB stage file limit and offline sandbox restrictions
from earlier engine remain. Job deletion removes that job's history and estimates.
Account and project data: data/workspace_v221. Back up this folder with the
backend stopped. Passwords stored as salted PBKDF2 hashes, random bearer session
tokens stored as hashes with 12-hour expiry, basic throttling. API verifies owner
for each project/job, not just UI visibility. Uploaded data are ordinary local
files, not encrypted or isolated from the OS administrator.

### Important scope
Workspace mode queues existing core dynamic engine (including reviewed bulk and
single-cell workflows), exposes saved artifacts and research bundle. It does not
yet expose dedicated methylation, ATAC/multiome, extension, publication comparison,
reference benchmarking, scientific report, automatic GEO download or input-review
wizard endpoints; these remain available in legacy mode. Upload already-reviewed
metadata in workspace mode. Legacy runs do not automatically import into new
accounts. No remote production access, password reset, OAuth, payments or certified
tenant isolation; do not expose either backend or Streamlit to the internet or
Tailscale. Host administrator and shared Docker daemon are trusted. One machine
and one process; not a multi-server distributed scheduler. No cloud deployment
or billing integration. Data and code are for research only.

## 3. Legacy mode (original functionality + hover help)
Stop workspace backend and frontend first.
CMD 1:
```cmd
cd /d C:\Users\Kishore\geo_researcher\myproject\geo-research-copilot
.venv\Scripts\activate
set ENABLE_LOCAL_DYNAMIC_EXECUTION=1
python -m uvicorn backend.main:app --host 127.0.0.1 --port 8010
```
CMD 2:
```cmd
cd /d C:\Users\Kishore\geo_researcher\myproject\geo-research-copilot
.venv\Scripts\activate
python -m streamlit run frontend/app.py --server.address 127.0.0.1 --server.port 8501
```
Open http://127.0.0.1:8501. Existing data and analysis pipelines remain unchanged;
the original screens have new native help icons, dotted hover labels, dynamic
pipeline-step explanations and a sidebar research tool glossary. Hover over the
info text or help icon. Mobile users can expand Research tool help; native browser
title support varies. AI-provided step explanations are advisory, not validated.
The legacy API is unauthenticated local-only, so do not run it concurrently with
the authenticated workspace or expose it publicly.

## 4. Verification
125 assembled unit/regression tests, including 11 workspace tests: authentication
and cross-account isolation, actual local HTTP authorization, input snapshot,
queue ordering, cancellation and labeled Docker removal (mocked), interrupted job
recovery, resource/storage bounds, unsafe paths, process lock, frozen-input
integrity, worker integration and route separation. Python compilation checked.
No new runtime requirements. Live Ollama/Docker, Windows Streamlit rendering and
real concurrent multi-account browser use were not tested in this environment.
