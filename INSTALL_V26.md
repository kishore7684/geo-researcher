# GEO Researcher v2.6 — dependency management
Incremental patch for v2.5. Stop the backend and frontend first (Ctrl+C). Keep Docker Desktop and Ollama running.

Windows CMD:
```cmd
cd /d C:\Users\Kishore\geo_researcher\myproject\geo-research-copilot
mkdir backup_v25
copy backend\services\dynamic_executor.py backup_v25\dynamic_executor.py
copy backend\services\dynamic_llm.py backup_v25\dynamic_llm.py
copy backend\services\dataset_inspector.py backup_v25\dataset_inspector.py
copy backend\routers\dynamic.py backup_v25\dynamic.py
copy frontend\app.py backup_v25\app.py
powershell -NoProfile -Command "Expand-Archive -LiteralPath '%USERPROFILE%\Downloads\geo_dynamic_v26_patch.zip' -DestinationPath '.' -Force"
.venv\Scripts\activate
python -m unittest discover -s tests -p "test*.py" -v
```

Optional test/prewarm (keep backend stopped while doing this):
```cmd
python scripts\prepare_dependencies.py single_cell
```
The CLI builds/caches the Scanpy environment, runs import smoke checks and saves logs/versions under data/dependency_checks. No dataset or LLM needed. Internet access to PyPI, Docker build capability and disk space are required. It may take several minutes.

Start backend:
```cmd
set ENABLE_LOCAL_DYNAMIC_EXECUTION=1
python -m uvicorn backend.main:app --host 127.0.0.1 --port 8010
```
Second CMD:
```cmd
cd /d C:\Users\Kishore\geo_researcher\myproject\geo-research-copilot
.venv\Scripts\activate
python -m streamlit run frontend/app.py --server.address 127.0.0.1
```

## Operation
In the existing Dynamic execution section for custom objectives, open Optional dependency installation and select the dependency profiles you approve for that run. By default no installation is approved. Generated Python/R code uses ordinary imports. The engine detects known imports before execution; if a missing approved dependency is detected in a runtime error, it can prepare the profile and retry that same script in a fresh attempt. The original default image remains unchanged. Compatible profile sets are cached in derived Docker images. Existing standard DESeq2 workflow needs no new dependencies.

Profiles:
- single_cell: scanpy[leiden]==1.11.5 (with transitive dependencies)
- grn: arboreto==0.1.6 (GRNBoost2/GENIE3); compatibility of algorithms beyond import tests must be verified
- enrichment: gseapy==1.1.8 (use local gene-set files in offline execution)
- r_visualization: pheatmap, EnhancedVolcano
- r_methylation: minfi

Python top-level versions are pinned, transitive dependencies and R versions resolve within the base environment; not a fully hashed reproducible lockfile. Python builds accept binary wheels only; unavailable/incompatible wheels cause a build failure. R uses the base Bioconductor/CRAN repositories; compilation can take longer. Build runs with network access in an otherwise empty context, no study files or host mounts. Runtime still uses no network, read-only root, limited resources and unprivileged container user. Generated installs/pip shell commands are not supported; arbitrary unknown packages are not auto-installed.

Local .h5ad, .h5, .mtx and .mtx.gz input types are accepted by bounded inspection, but not automatically interpreted, and not added to the GEO downloader. Existing 512 MiB overall input limit, 4 GiB container RAM and 600-second execution timeout remain. The package manager does not add a validated scRNA-seq or GRN scientific workflow, nor provide online gene-set retrieval.

Tested 51 unit/regression tests including actual import detection, approval gate, mocked image build/cache, worker image switching and bounded binary preview. Live Docker/PyPI/R installs and Streamlit were unavailable here; package compatibility must be checked locally. The frontend is based on v2.5; preserve/remerge any local modifications. The app remains experimental and local-only, not a multi-user sandbox.
