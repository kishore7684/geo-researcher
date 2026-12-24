# GEO Researcher — General Agent Engine

This overlay replaces the rigid three-stage route for objectives beginning with
`Agent task:` with a bounded, LLM-planned Python/R workflow. It is not tied to
an accession. It also works in custom dataset projects. Existing reviewed
DESeq2, single-cell, methylation and other dedicated routes remain available.
Bulk inference still needs the reviewed design route rather than a generic
objective. The v1.4 audited count-QC files are bundled so this can be installed
over the QA hotfix v1.3 or v1.4 plus the workspace/remote-import updates.

## Installation

Back up the repository first. Apply this ZIP to the repository root, preserving
its directory structure. Stop backend workers before replacing files; let active
jobs finish or cancel them normally. Activate the existing virtual environment.

    python -m unittest discover -s tests -p test_agent_runtime.py -v
    python -m unittest discover -s tests -v

Restart the existing workspace backend and frontend. No base Docker rebuild or
new host Python dependency is required for the patch itself. Existing local
Ollama endpoint settings remain in use. For a model that supports more context,
the backend accepts GEO_LLM_CONTEXT_TOKENS (6144 through 32768). Start with the
default 6144 for phi4-mini. More context does not guarantee scientific accuracy.

## General mode

In the project research objective start with:

    Agent task: Inspect my count matrix, preserve exact gene and sample IDs,
    compute per-sample library size, detected genes (positive counts only)
    and zero-count percentage. Save a sample QC TSV, plot and methods report.
    Validate the table against the original data. Do not invent missing labels.

The agent generates a JSON plan of one to six stages. It generates and runs one
script per stage. A stage receives a small, bounded description of available
inputs and previous outputs, with read-only /inputs and /previous and writable
/work. Each stage must produce its declared nonempty artifacts. Invalid code,
missing output and runtime errors trigger up to five attempts; failed script
source and stderr are returned as bounded repair feedback. The job view shows
the plan, attempted scripts, diagnostics, and missing package or approval
information. No final arbitrary output is certified scientifically correct.

The previous deterministic audited count QC option remains appropriate when
exact numerical verification is required.

## Dependencies without releasing new code

An administrator can put a JSON file at config/dependency_profiles.local.json
(or set GEO_DEPENDENCY_PROFILES_FILE to a trusted local config file).
Copy config/dependency_profiles.example.json as a starting point, if no local
config exists. Verify package names, versions, import names and wheel
availability before enabling them. Restart the backend after editing it.
Do not place credentials or untrusted model/package specifications in it.

The UI lists custom and built-in profiles. Select the required optional
profiles when submitting a job. The engine installs approved profiles only when
needed in a separate cached Docker image build, validates installs with smoke
imports, and keeps generated code offline. Unknown dependencies produce a
diagnostic; register a vetted profile and retry rather than changing backend
Python. PyArrow/Feather/Parquet support is included through the columnar profile.
R package profiles use BiocManager. Package installs can still fail because of
availability, system dependencies, version conflicts, or network restrictions.
Python recipes support pinned binary wheels only; R recipes are not fully pinned.
These are admin-controlled trust decisions, not arbitrary LLM-driven installs.

## Limits

The agent is general-purpose, not a universal scientifically validated tool.
Small local models can still generate wrong scripts or hallucinate. The plan is
bounded; it does not automatically replan an entire workflow or run indefinitely.
A job that exceeds its compute/time/input/output budgets must be redesigned or
run with an appropriately scaled deployment. Large Capper-style methylation
matrices will exceed current workspace defaults (128 MiB per project, 6 GiB
RAM/15 minutes per container for the largest profile). Do not remove isolation
or resource protections to force a large job through. Test with a small subset
first. For an original Capper classifier replication, validate preprocessing,
sample alignment, nested training-only feature selection, probability
calibration and independent validation separately.

## Verification

190 unit/regression tests passed in the patch assembly environment; nine are
new general-agent regression cases. Tests simulate LLM responses and managed
execution where needed. Real Docker builds, Ollama generation, GCP, packages
and real-dataset scientific accuracy were not independently exercised here.
After installation, run your normal live readiness check and real-data tests.
