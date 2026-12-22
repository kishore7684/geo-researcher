# GEO Researcher QA & Readiness v1

Additive patch for authenticated workspace v2.23.1. No existing application
files, installed Docker images, project data, or user-account databases are
replaced. It adds the root launcher and the QA case module. Each run creates a
fresh synthetic account/project database under qa_reports/<run>/; this is not
the production database. The normal regression suite is run unchanged.

## Windows: extract ZIP at repository root, then run

Stop active analysis jobs first (optional but recommended to avoid competing
for resources). Start Docker Desktop and ensure Ollama is serving the
configured model. The existing Streamlit and Uvicorn servers are not required:
the QA exercises the actual FastAPI routes through HTTPX's local ASGI
transport and starts its own isolated queue worker. Keep the virtual
environment activated.

```cmd
cd /d C:\Users\Kishore\geo_researcher\myproject\geo-research-copilot
powershell -NoProfile -Command "Expand-Archive -LiteralPath '%USERPROFILE%\Downloads\geo_researcher_readiness_v1.zip' -DestinationPath '.' -Force"
.venv\Scripts\activate
python run_readiness_tests.py
```

No new runtime dependencies. If the optional HTTPX test client is absent:
```cmd
python -m pip install httpx
```

Options:
- `python run_readiness_tests.py --offline`: regression and isolated API only.
- `python run_readiness_tests.py --regression-only`: existing unit/regression tests only.
- `python run_readiness_tests.py --skip-dynamic`: skip slow live LLM workflow.
- `python run_readiness_tests.py --job-timeout 1800`: allow longer live jobs.

The full run may take minutes or longer depending on Ollama, CPU and Docker.
Each check has a time limit. On timeout/failure during a live job, the runner
tries to clean only the Docker containers labelled with that synthetic job ID.
No Docker images are pulled, built or pruned by the runner; these cases use
no optional package profiles. If cleanup cannot be confirmed, inspect the
reported QA job ID and container labels. Keep logs for diagnosis.

## Reports

Each run has a timestamped folder under qa_reports containing readiness.html,
readiness.json, text logs and a small isolated synthetic workspace. Open
readiness.html in a browser; its log links are relative to the report folder.
Synthetic outputs are retained for troubleshooting. Avoid sharing local logs
without inspecting them (local paths and package versions may appear).

PASS = tested condition satisfied; FAIL = executed but failed; BLOCKED =
required service/dependency unavailable or prerequisite failed; PARTIAL =
some tests skipped or expected to fail; SKIP = intentionally not run.
Exit code 0: selected checks succeeded; 1: failure; 2: blocked/partial.
A deliberately skipped check still appears as incomplete coverage in the report.

## Covered checks

- Run every existing test*.py through unittest discovery.
- Use isolated real HTTP API routes to register, authenticate, upload, verify
  cross-account ownership and origin rejection, review ordinary sample
  columns, reject empty or duplicate biological units and missing review,
  queue an exact reviewed contrast, cancel queued jobs and log out.
- Docker Linux daemon and local base-image availability.
- Ollama server and configured model availability.
- Real synthetic bulk RNA-seq reviewed DESeq2 job, using the real queue,
  Docker container execution, known effect directions, arithmetic audit,
  actual result table, plot, and downloadable research bundle.
- Real generic Ollama-generated pipeline using a known arithmetic reference,
  actual Docker execution per stage, result and report checks, and ZIP export.

The synthetic bulk benchmark is a direction + arithmetic check, not an
independent re-fit or a public-study replication. A model may generate the
wrong files/code or fail; this is meaningful evidence, not a test runner bug
by default. The LLM smoke test does not prove all bioinformatics objectives
will work. Existing regression tests often use mocks; real optional library
workflows, real-data scientific reproduction, browser automation, load and
professional security/deployment validation remain outside this first runner.
Do not use a passing report as SaaS launch certification.

The launcher does not require a running production backend, an existing GEO
accession, a real account, or clinical/patient data.
