# GEO Researcher

### AI-powered computational biology and reproducible bioinformatics

**From a GEO accession or a custom dataset to an executable research workflow.**

GEO Researcher combines biological dataset intelligence, AI-assisted research planning, Python and R code generation, isolated Docker execution, and reproducible result packaging. It is designed to help researchers move beyond analysis recommendations and actually run computational experiments on their own machine.

![Status](https://img.shields.io/badge/status-local%20beta-blue)
![Workspace](https://img.shields.io/badge/workspace-v2.23.1-informational)
![Python](https://img.shields.io/badge/Python-blue)
![R](https://img.shields.io/badge/R-Bioconductor-276DC3)
![Docker](https://img.shields.io/badge/Docker-isolated%20execution-2496ED)
![LLM](https://img.shields.io/badge/LLM-Ollama-black)
![Research](https://img.shields.io/badge/use-research%20only-orange)

> **Project status:** Experimental local research platform. The reviewed DESeq2 and single-cell workflows have completed local Docker runs. Generic LLM-generated pipelines are still being stabilized. The current execution engine is not publicly deployed or certified for clinical or production SaaS use.

## Why GEO Researcher?

Public repositories such as NCBI GEO contain valuable experimental data, but translating a dataset into an appropriate, executable and reproducible analysis requires substantial bioinformatics expertise. GEO Researcher brings dataset inspection, scientific planning, computation and result review into one workflow while keeping the researcher in control of experimental design and interpretation.

## Key features

| Feature | Description |
| --- | --- |
| Dataset intelligence | Retrieve GEO study metadata, summarize the biology and suggest research directions with feasibility checks. |
| Custom Researcher | Upload supported local datasets and define an analysis objective without requiring a GEO accession. |
| Deterministic data inspection | Inspect Excel sheets, compressed CSV/TSV matrices, column names, numeric properties and other measurable input characteristics. |
| Dynamic Execution Engine | Generate and execute dataset-specific Python or R scripts one stage at a time using structured LLM responses. |
| Reviewed statistical workflows | Confirm data provenance, sample mappings, experimental units and contrasts before supported analyses. |
| Error correction | Retry recoverable failures using real execution feedback, observed artifact schemas and bounded context. |
| Dependency management | Prepare approved Python/R packages in separate, cached Docker images; generated scripts cannot freely install packages. |
| Authenticated workspace | Invite-based registration, projects, per-account ownership checks, persisted jobs, input snapshots and resource profiles. |
| Results and reproducibility | Inspect generated scripts, logs, tables, plots and available methods reports; export supported runs as research bundles. |
| Automated quality assurance | Regression tests, authenticated API checks, Docker/Ollama preflight, and live synthetic analysis cases. |

## How it works

```mermaid
flowchart TD
    A["GEO accession"] --> B["Dataset metadata & advisory planning"]
    C["Custom dataset upload"] --> D["Input inspection"]
    B --> D
    D --> E["Research objective & design review"]
    E --> F{"Execution route"}
    F -->|"Supported reviewed workflow"| G["Validated inputs + maintained analysis code"]
    F -->|"Custom objective"| H["Ollama: generate one structured Python/R script"]
    G --> I["Isolated Docker execution"]
    H --> I
    I --> J{"Execution and artifact checks"}
    J -->|"Recoverable generated-code error"| H
    J -->|"Required evidence absent"| K["Block: researcher review required"]
    J -->|"Next stage"| F
    J -->|"Finished"| L["Results, methods, logs and research bundle"]
```

The engine records actual files produced at each stage and passes verified artifact paths and observed headers to subsequent stages. Generic jobs normally progress through **explore → preprocess → analysis → report**. Reviewed workflows can use their own finer-grained stages. An analysis that cannot establish essential scientific evidence is blocked rather than inventing data or conclusions.

### Design principles

- **Inspect before generating code.** Do not infer matrix orientation, raw counts, or sample identities solely from a filename.
- **Separate AI reasoning from validated computation.** Supported reviewed workflows use maintained analysis code; experimental objectives use LLM-generated scripts.
- **Keep computation isolated.** Execute scripts in resource-limited Docker containers with offline runtime, read-only inputs, separate writable outputs and an unprivileged container user.
- **Preserve evidence.** Record generated code, execution feedback, dependencies, input snapshots and output provenance where supported.
- **Require independent scientific review.** A completed job is marked `executed_unvalidated`, not automatically declared scientifically correct.

## Research capabilities

| Analysis area | Methods / outputs | Availability |
| --- | --- | --- |
| Bulk RNA-seq | Reviewed independent two-group DESeq2; differential-expression tables, volcano plot and methods | Authenticated workspace |
| Single-cell RNA-seq | Reviewed count-based Scanpy workflow: QC, normalization, PCA, neighbors, Leiden and UMAP | Core engine; supported local workflows |
| Custom numerical workflows | Python/R preprocessing, statistics, visualization and reporting | Experimental dynamic engine |
| GEO acquisition and planning | Metadata retrieval, processed-file discovery and research suggestions | Legacy local interface |
| DNA methylation | Processed methylation matrices and limma-based analysis | Dedicated legacy module |
| scATAC-seq / RNA–ATAC multiome | Processed-matrix workflows and paired-modality analysis | Dedicated legacy module |
| Single-cell extensions | Marker analysis, cell annotation, trajectory and ligand–receptor screening | Dedicated legacy modules; research review required |
| Network and pathway analysis | Network inference/enrichment modules; approved Arboreto and GSEApy dependencies with local gene sets | Legacy modules / experimental custom workflows |
| Scientific reporting | Numerical audits, reference comparison, report generation and reproducibility ZIP export | Module-dependent |

The dedicated legacy modules are not all exposed through the authenticated workspace yet. Availability of DESeq2, edgeR, minfi or other libraries does not guarantee that every experimental design or end-to-end raw-sequencing workflow is implemented. A researcher-reviewed two-group contrast does not support paired, repeated-measures or confounded designs.

## Example datasets

| Accession | Study / assay | Suggested use |
| --- | --- | --- |
| [GSE99884](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE99884) | Yeast RNA-seq with chemical treatments | Reviewed treatment-versus-control DESeq2 |
| [GSE67602](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE67602) | Mouse epidermis single-cell expression | Expression-matrix inspection and Scanpy clustering |
| [GSE164073](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE164073) | Eye tissue count matrix | Tissue-specific contrast after independent study-design review |
| [GSE90496](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE90496) | CNS tumor DNA methylation reference dataset | Dataset exploration and methylation research planning |

Datasets are not bundled. Review accession metadata, expression units, experimental design and data-use terms before analysis. Example objectives are suggestions, not claims of published-result reproduction.

## Technology stack

| Layer | Technologies |
| --- | --- |
| Frontend | Streamlit |
| API | FastAPI, Uvicorn, Pydantic |
| Language model | Local Ollama, default `phi4-mini:latest`; structured JSON generation |
| Data acquisition | Biopython / NCBI GEO, HTTP requests |
| Numerical analysis | Python, pandas, NumPy, SciPy, scikit-learn |
| Bioinformatics | R/Bioconductor, DESeq2, limma; optional Scanpy, AnnData, Arboreto, GSEApy and other approved packages |
| Excel and visualization | openpyxl, Matplotlib, seaborn, R graphics |
| Execution | Docker, per-stage scripts, managed job queue |
| Persistence | SQLite, local file storage and frozen input snapshots |
| Quality assurance | Python unittest, HTTPX, synthetic live workflow tests, HTML/JSON readiness reports |

## Quick start (Windows)

These instructions assume a checkout containing the cumulative v2.23.1 workspace and Dynamic Execution/QA patches. Use a Python version compatible with the dependencies, Git, Docker Desktop in Linux-container mode, and a recent Ollama installation. Ensure sufficient disk space and memory for Docker and the local model.

### 1. Clone and install Python dependencies

```cmd
git clone https://github.com/kishore7684/geo-researcher.git
cd geo-researcher

python -m venv .venv
.venv\Scripts\activate
python -m pip install --upgrade pip
python -m pip install -r backend/requirements.txt
python -m pip install -r requirements-dynamic-v2.txt
python -m pip install httpx
```

For a private repository, authenticate with an account that has access before cloning.

### 2. Prepare Docker and Ollama

Start Docker Desktop and the Ollama application. If Ollama is not already running, use `ollama serve` in a separate terminal. Do not start a second server on the same port.

```cmd
docker info
docker build -f execution/Dockerfile.dynamic -t geo-dynamic:0.1 .
ollama pull phi4-mini:latest
ollama list
curl http://127.0.0.1:11434/api/tags
```

The Docker build may take several minutes. If the required image is already available, it does not need to be rebuilt on every launch.

### 3. Start the authenticated workspace API

In CMD from the repository root:

```cmd
.venv\Scripts\activate
set "LLM_BASE_URL=http://localhost:11434/v1"
set "LLM_MODEL=phi4-mini:latest"
set "LLM_API_KEY=ollama"
python -c "import secrets; print(secrets.token_urlsafe(24))"
```

Copy the generated invite string into the following variable. Do not commit the invite.

```cmd
set "GEO_WORKSPACE_INVITE=REPLACE_WITH_GENERATED_INVITE"
python -m uvicorn backend.workspace_app:app --host 127.0.0.1 --port 8011
```

Use a single API worker; do not add `--reload` or `--workers`. Keep this terminal open. Existing accounts can sign in without setting a new invite.

### 4. Start the frontend

In a second CMD from the repository root:

```cmd
.venv\Scripts\activate
python -m streamlit run frontend/workspace_app.py --server.address 127.0.0.1 --server.port 8502
```

Open **http://127.0.0.1:8502** in your browser. Register with your generated invite and sign in.

Create a project, optionally enter a GEO accession, upload supported data and enter the research objective. For bulk RNA-seq, use **Review RNA-seq counts and experimental design** and queue an explicit reviewed DESeq2 contrast. Do not infer independent biological units from replicate suffixes. Use the job queue to inspect progress, errors, generated scripts and available downloads.

### Alternative: legacy dataset-discovery interface

Stop the workspace frontend and API first. For the original GEO discovery, dedicated research dashboards and local input-setup wizard, start the legacy API and frontend in separate terminals, with the environment activated.

Backend CMD:

```cmd
set "ENABLE_LOCAL_DYNAMIC_EXECUTION=1"
set "LLM_BASE_URL=http://localhost:11434/v1"
set "LLM_MODEL=phi4-mini:latest"
set "LLM_API_KEY=ollama"
set "LLM_ENABLE_THINKING=false"
python -m uvicorn backend.main:app --host 127.0.0.1 --port 8010
```

Configure any required NCBI contact/metadata settings in a local `.env` as appropriate; never commit credentials. Existing environment files may override shell settings, so ensure they point to the intended local model.

Frontend CMD:

```cmd
python -m streamlit run frontend/app.py --server.address 127.0.0.1 --server.port 8501
```

Open **http://127.0.0.1:8501**. The legacy interface is unauthenticated, so keep both modes bound to localhost and run only one mode at a time.

## Automated testing

```cmd
python -m unittest discover -s tests -p "test*.py" -v
python run_readiness_tests.py
```

Useful QA options:

```cmd
python run_readiness_tests.py --offline
python run_readiness_tests.py --live-only
python run_readiness_tests.py --regression-only
```

The full QA runner tests the regression suite, authenticated API, Docker availability, Ollama availability, a reviewed synthetic DESeq2 job and a synthetic LLM-generated pipeline against known expected results. Reports are written under `qa_reports/<run>/` as HTML, JSON and detailed logs.

**Latest recorded development regression result:** 156 tests passed against the assembled repository with QA Hotfix v1.2. Some tests use mocked services. Recent live Windows QA passed reviewed DESeq2, but failed the generic generated-code case; live verification of the latest repair remains pending. Passing synthetic tests is necessary but is not proof of scientific validity, security, performance or SaaS readiness.

## Repository structure

```text
geo-researcher/
├── backend/
│   ├── main.py                  # Legacy research API
│   ├── workspace_app.py         # Authenticated workspace API
│   ├── routers/                 # Dataset, research and analysis routes
│   └── services/                # Inspection, LLM, execution, review, QA support
├── frontend/
│   ├── app.py                   # Legacy GEO research interface
│   ├── workspace_app.py         # Authenticated research workspace
│   └── *_dashboard.py           # Specialized result dashboards
├── execution/
│   └── Dockerfile.dynamic       # Python/R analysis environment
├── tests/                      # Regression and workflow tests
├── qa/
│   └── readiness_cases.py       # Synthetic integration cases
├── run_readiness_tests.py
└── README.md
```

Local datasets, workspace databases, generated runs, QA reports, virtual environments and secrets should remain outside version control.

## Roadmap

- [x] GEO metadata intelligence and AI-assisted pipeline planning
- [x] Stage-by-stage Python/R execution with bounded context and retries
- [x] Reviewed DESeq2 and core single-cell workflows
- [x] Approved dependency preparation and reproducible research bundles
- [x] Authenticated local projects, job queue and custom dataset support
- [x] Automated QA runner and regression coverage
- [ ] Stabilize generic LLM execution across a broader live test matrix
- [ ] Improve independent scientific benchmarks and data-type coverage
- [ ] Integrate dedicated research modules into the authenticated workspace
- [ ] Add continuous integration and automated release checks
- [ ] Harden deployment, storage, tenancy and resource isolation
- [ ] Build a production-ready web experience and managed execution service

## Research-use and deployment limitations

GEO Researcher is experimental software for computational research, not clinical decision-making or diagnosis. Generated scripts and results need independent review. Integer counts do not establish biological independence, and an execution success does not establish scientific correctness.

The current authenticated workspace is designed for a trusted single local machine. Account ownership checks and Docker restrictions are not certified multi-tenant security; local files are not encrypted by this application. Do not expose these interfaces to the public internet or use them for sensitive clinical datasets without appropriate independent security and governance review. No production hosting, billing, or clinical certification is claimed.

## Author

**Kishore** — B.Tech Biotechnology, NIT Durgapur  
Bioinformatics experience at Strand Life Sciences  

[GitHub](https://github.com/kishore7684)
