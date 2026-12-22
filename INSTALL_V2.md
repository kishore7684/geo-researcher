# GEO Researcher Dynamic Execution Engine v2 — Windows local beta

This patch is for the original geo-research-copilot repository **after the v1 dynamic patch**. It replaces dynamic_executor.py, dynamic.py, frontend/app.py, and Dockerfile.dynamic and adds three service modules, requirements and tests. It does not change backend/main.py (v1 already registered the dynamic router), .env, the database, the legacy benchmark, publication validation, or existing scientific scripts. Back up your current source first; local changes made after v1 may need manual merging.

## Install (Windows CMD)
1. Stop Streamlit and Uvicorn with Ctrl+C. Keep Docker Desktop and Ollama running.
2. In the project root:
   ```cmd
   cd /d C:\Users\Kishore\geo_researcher\myproject\geo-research-copilot
   mkdir backup_v1
   copy backend\services\dynamic_executor.py backup_v1\dynamic_executor.py
   copy backend\routers\dynamic.py backup_v1\dynamic.py
   copy frontend\app.py backup_v1\app.py
   copy execution\Dockerfile.dynamic backup_v1\Dockerfile.dynamic
   ```
   If you already have this backup directory, use a new name to avoid overwriting previous backups.
3. Download the ZIP to Downloads. Extract its contents directly into the project root (not another nested folder); accept the four replacements. Example from CMD:
   ```cmd
   powershell -NoProfile -Command "Expand-Archive -LiteralPath '%USERPROFILE%\Downloads\geo_dynamic_v2_patch.zip' -DestinationPath '.' -Force"
   ```
4. Install extra host dependencies and run tests:
   ```cmd
   .venv\Scripts\activate
   python -m pip install -r requirements-dynamic-v2.txt
   python -m unittest discover -s tests -p test_dynamic_v2.py -v
   ```
5. Verify Docker and Excel:
   ```cmd
   docker info
   docker run --rm geo-dynamic:0.1 python3 -c "import openpyxl; print('Excel OK')"
   ```
   If Excel is already OK, no rebuild needed. Else:
   ```cmd
   docker build -f execution/Dockerfile.dynamic -t geo-dynamic:0.1 .
   docker run --rm geo-dynamic:0.1 python3 -c "import openpyxl; print('Excel OK')"
   ```
6. Keep other .env values unchanged, including NCBI_EMAIL. Verify backend\.env has:
   ```dotenv
   LLM_BASE_URL=http://localhost:11434/v1
   LLM_MODEL=phi4-mini:latest
   LLM_API_KEY=ollama
   LLM_ENABLE_THINKING=false
   LLM_MAX_TOKENS=4096
   LLM_TIMEOUT=600
   ```
   Dynamic v2 uses native Ollama /api/chat with JSON schema, num_ctx=6144 and num_predict=1800 independently of the old LLM service. Verify `ollama list` and `curl http://localhost:11434/api/tags`. A recent Ollama version with structured outputs is required.
7. Start backend (single process, localhost only):
   ```cmd
   set ENABLE_LOCAL_DYNAMIC_EXECUTION=1
   python -m uvicorn backend.main:app --host 127.0.0.1 --port 8010
   ```
8. In another CMD, activate the same venv and run:
   ```cmd
   cd /d C:\Users\Kishore\geo_researcher\myproject\geo-research-copilot
   .venv\Scripts\activate
   python -m streamlit run frontend/app.py --server.address 127.0.0.1
   ```

## First test
Open http://localhost:8501. Analyze GSE99884, choose custom objective:
> Inspect the submitted Excel raw counts and sample metadata. Compare clioquinol (CQ) versus DMSO only if sample labels and biological replicate evidence support this contrast. Use DESeq2 on raw integer counts, not normalized values; produce QC, differential expression table, PCA and volcano plot. Do not claim synergy or fabricate missing metadata. If design is unsupported, stop and explain.

Generate the advisory pipeline. The v2 executor does not follow the advisory plan blindly. Default input directory is data/geo/GSE99884. It inspects and copies supported top-level input files only; choose a subdirectory within the accession folder if needed. Click Generate and execute scripts (v2). The app polls status every 3s. Only one local job at a time. You can monitor http://127.0.0.1:8010/docs, but browser calls to the protected dynamic route are disabled; use Streamlit or CMD curl instead.

The archive workbook contains sheet allcounts_DESeq_output, 7,128 rows x 17 columns; its first row labels raw and normalized sections, second row names samples. This verifies layout, NOT biological replicate independence, effect sizes or scientific results. A blocked result is appropriate when evidence is inadequate. You can provide verified metadata in a local TSV alongside the workbook.

Outputs:
```text
data/dynamic_runs_v2/<run_id>/
  state.json
  context.json
  inputs/
  preprocess_attempt_1/
    prompt.txt
    llm_raw.json
    script/preprocess.py (or .R)
    execution.log
    output/
  analysis_attempt_1/
  report_attempt_1/
  previous/preprocess/
  previous/analysis/
  previous/report/
```
Each retry gets a fresh directory. Successful previous stages are preserved and passed as read-only inputs. The LLM gets bounded previews and previous execution feedback. Code previews, status, errors, and artifact names appear in the UI. Use File Explorer to inspect full generated scripts and outputs.

## API behavior
POST /api/dynamic/execute returns HTTP 202 and a run ID immediately (changed from v1's synchronous contract). GET /api/dynamic/status/{run_id} returns persisted state. Terminal statuses: executed_unvalidated, blocked, failed, infrastructure_error, interrupted. Backend restart preserves files but does not automatically resume or cancel orphaned Docker jobs. If needed use `docker ps` to inspect containers named geo-v2-..., then stop only the specific leftover container. No public deployment; do not run with --host 0.0.0.0 or expose ports through tunnels.

## Limits and safety
- Local Ollama only for dynamic code generation; no cloud model fallback.
- For context management we cap prompt bytes and reserve 1,800 output tokens within a requested 6,144 context. This is an approximate budget, not exact tokenization. If a stage cannot fit, it may retry or fail; use simpler objectives or smaller inputs.
- Three stages (preprocess, analysis, report), up to three generation/execution attempts per stage. Scripts themselves are dynamically generated in Python or R; there are no accession-specific templates. Each stage must emit one or more nonempty regular top-level files.
- Preview supports XLSX and common text/gzip formats; no automatic GEO download, FASTQ, IDAT, HDF5, tar or nested dataset parsing. Input cap 12 files / 512 MiB. The folder must be inside data/geo/<accession>.
- Docker: no network, dropped capabilities, read-only root, non-root user, limited CPU/RAM/PIDs, bounded per-file size, logs and timeout; prior artifacts and inputs mounted read-only. Writable result directories still have no hard aggregate disk quota. Docker is not a complete security boundary. Use trusted local public research data only; never expose arbitrary generated code execution to tenants or public internet. Avoid running on a machine holding sensitive data until independently hardened.
- Output checks are basic (nonempty files and execution success), not independent statistical validation. A zero exit status does not prove scientific correctness. Scientific/clinical use is not validated. Model-generated claims require human review.
- Preflight checks Docker image before LLM calls; infrastructure failures do not trigger code repair. JSON syntax and malformed output receive bounded retries. HTTP connection errors stop the run instead of looping.
- Old research planner can still suggest unsupported tools; only the dynamic workflow uses file-aware generation. Existing legacy routes and publication features are not changed. Initial metadata retrieval still needs NCBI or cached metadata.
- Some packages may be missing; v2 does not automatically install dependencies from LLM suggestions. That is intentional.

## Validation performed
Python compilation of patched overlay; 11 mocked unit tests (Ollama schema/options, Excel, input scope, bounded prompt, syntax/schema handling, sequential feedback and repair, blocked analysis, Docker unavailable, artifact checks, interrupted run). Real archived Excel preview checked. No live Ollama, Docker Desktop or Windows execution in the build environment; actual scientific execution is the next test.
