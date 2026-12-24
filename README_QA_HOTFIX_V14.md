# GEO Researcher QA hotfix v1.4 — audited descriptive count QC

Install over hotfix v1.3. No new Python libraries or Docker rebuild.

## Why

The GSE60450 live job returned successful process exit codes while its
preprocessing removed the actual header, dropped identifiers/count columns,
and its analysis aggregated across samples instead of across genes. It also
used DataFrame.count(), which counts nonmissing entries rather than
expressed genes. These outputs must not be regarded as correct.

## Explicit audited mode

Use the following as the project's complete research objective:

Validated count QC: {"file":"GSE60450_Lactation-GenewiseCounts.txt.gz","gene_id":"EntrezGeneID","exclude":["Length"]}

Save changes and queue a NEW general objective job. Retrying an old job
retains the old objective and does not enable this mode.

This opt-in route is for one user-declared flat gene-by-sample raw-count
matrix with the first row as the header. All columns except the specified
gene identifier and listed annotation columns must be sample counts.
The format works for GEO and custom data, with CSV/TSV/TXT/TAB and supported
gzip variants. Confirm assay provenance independently before analysis.

- Before generation, independently scan frozen input data, verify integer
  compatibility, unique IDs, header and bounds, and compute a reference
  fingerprint and per-sample metrics using Python integer arithmetic.
- The LLM still generates every executable script, running in the existing
  isolated Docker environment. Reference metrics and fingerprint are not
  included in its instructions. Preprocessing must preserve the exact
  selected gene IDs, sample identifiers, row order and count values.
- Independently compare the prepared table with the input fingerprint and
  compare every reported library size, detected-gene count and zero
  percentage with the reference. Reject incorrect outputs before handoff
  and retry within the existing bounded limit.
- Produce counts.tsv, qc.tsv, qc.png and report.txt. Stage state records
  count_qc_check; count_qc_validation=passed applies only to the audited
  numeric table. The chart and report must exist but still need human
  content review. The run remains executed_unvalidated for scientific use.
- Audit bounds: 100,000 gene rows, 256 columns, 2 million cells, 64 Mi decoded
  characters, 256 Ki characters per physical line; fail closed beyond
  these limits. Counts use nonnegative plain integer syntax (optional
  decimal zero suffix), exact identifiers and one header line.
- No inference, biological condition or independent replicates are
  established by numeric QC; the reviewed DESeq2 route is unchanged.
  Arbitrary natural-language general objectives retain their previous
  behavior and are not automatically scientifically audited.

## Install on Windows

Finish/cancel running jobs safely before stopping local servers.

```cmd
cd /d C:\Users\Kishore\geo_researcher\myproject\geo-research-copilot
powershell -NoProfile -Command "Expand-Archive -LiteralPath '%USERPROFILE%\Downloads\geo_researcher_qa_hotfix_v14.zip' -DestinationPath '.' -Force"
git add backend/services/count_qc_contract.py backend/services/dynamic_executor.py backend/services/workspace_objective.py tests/test_count_qc_contract.py README_QA_HOTFIX_V14.md
git commit -m "Validate LLM count preparation and descriptive QC against input"
git push origin main
```

## Google Cloud VM

Wait for active jobs to finish or cancel safely. Stop existing backend and
frontend processes before changing code.

```bash
cd ~/geo-researcher
git pull --ff-only origin main
source .venv/bin/activate
python -m unittest discover -s tests -p test_count_qc_contract.py -v
```

Restart the usual backend and frontend in separate SSH terminals. Keep your
laptop Ollama reverse tunnel active; no cloud model installation needed.
Open the existing project, save the objective above, queue a fresh general
objective (not a retry). Review the table and send stage status/results.

## Verification

181 regression tests passed on the assembled repository including prior
remote-import and v1.3 changes. Eight new tests exercise a gzip fixture,
lost headers, altered identifiers and counts, wrong aggregation, nonzero
counts, missing output, strict limits, and mocked worker retries before
handoff. These tests do not establish successful live generation by Phi-4
Mini or live GSE60450 results. No real dataset was executed in development.
