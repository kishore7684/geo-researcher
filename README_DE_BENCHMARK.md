# Differential expression acceptance benchmark

This adds `--task differential` to the previous general-agent benchmark CLI.
Existing QC and expression tasks remain unchanged. No production backend
routing, package approvals, isolation, or scientific design-review safeguards
are changed.

## Install

Extract the ZIP into the current repo root and preserve paths. Only the QA
runner, test, oracle and this README are updated/added. Push to GitHub and
pull on the VM. No Docker rebuild should be required if the existing
geo-dynamic:0.1 image contains DESeq2 and edgeR; the reference run fails before
any paid model request if it cannot execute. Host Python requires NumPy.

    cd ~/geo-researcher
    git pull --ff-only origin main
    source .venv/bin/activate
    python run_bioinformatics_benchmark.py --task differential --self-test
    python run_bioinformatics_benchmark.py --task differential --synthetic --seed 42

The self-test checks the Python comparator; it is not a live R package test.
The synthetic live test will first run the independent R oracle offline in
the existing Docker image, then ask the configured LLM to generate its own
R script. It has 600 genes, two independently simulated groups of four
samples each, up/down effects and null genes. Low counts exercise filtering.
The independent reference values are not sent to the model.

Retain the DeepSeek provider environment from the earlier benchmark.
Do not commit API keys or report directories containing sensitive inputs.

## Real dataset test

Review the following sample selection before executing the real benchmark.
The official GEO series records specify two mice per developmental stage;
choose luminal cells only, lactating vs pregnant, rather than mixing cell
types. The four count headers must be present exactly, and the complete
original file must match its documented header set. No groups are inferred
from sample suffixes. The biological-unit identifiers here are QA labels for
the two documented mice per stage, not animal IDs invented from the file.

| GEO sample | Original count column | Stage | QA unit |
|---|---|---|---|
| GSM1480293 | MCL1-LC_BC2CTUACXX_GCCAAT_L001_R1 | pregnant | pregnant_mouse_1 |
| GSM1480294 | MCL1-LD_BC2CTUACXX_GGCTAC_L001_R1 | pregnant | pregnant_mouse_2 |
| GSM1480295 | MCL1-LE_BC2CTUACXX_TAGCTT_L001_R1 | lactating | lactating_mouse_1 |
| GSM1480296 | MCL1-LF_BC2CTUACXX_CTTGTA_L001_R1 | lactating | lactating_mouse_2 |

Study sources:
- https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE60450
- https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM1480293
- https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM1480294
- https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM1480295
- https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM1480296
- https://documents.migale.inrae.fr/posts/training-materials/2024-04-03-module12ter/content/Tutorial-module-tidy-RNA-seq.html
  (full supplement headers and GSM mapping)

Use the already downloaded original GEO count file. The explicit
--reviewed-gse60450 switch confirms you reviewed this mapping.

    python run_bioinformatics_benchmark.py --task differential --reviewed-gse60450 --input data/geo/GSE60450/GSE60450_Lactation-GenewiseCounts.txt.gz

The two biological units per group make this a basic execution/numerical
benchmark, not strong independent biological validation. Batch and possible
confounding are not addressed in this deliberately simple design. Exact
headers do not prove file authenticity; use the original download.

## What is tested

The input contains EntrezGeneID, Length and gene-level raw count columns.
The CLI creates a documented metadata TSV for the selected samples. A
separate host parser validates the full count matrix, extracts the exact
sample columns in reviewed order, and keeps genes with total count >=10
across those columns. Reference R runs on these canonical counts in its own
offline Docker container before the paid LLM task. The agent instead sees
the original count file and metadata, and generates its own one-stage R
script. Both use the same local image identity and package versions.

- Design: ~condition, explicit positive direction treatment over control
  (lactating vs pregnant for real file).
- DESeq2: Wald test, parametric fit (package automatic fallback if necessary),
  ratio size factors, no outlier replacement, independent filtering disabled,
  Cook's cutoff disabled for results, no shrinkage, alpha=0.05.
- edgeR: TMM, estimateDisp robust=FALSE, glmQLFit robust=FALSE,
  glmQLFTest coefficient 2, BH FDR. Package defaults for other options.
- Compare every retained gene, direction, fold change, statistics, abundance,
  p-values and adjusted p-values from both result tables; exact gene IDs and
  columns, missing value mask; accept different gene row order. Numeric
  tolerances: 1e-5 relative, 1e-8 absolute for non-probabilities, 1e-300
  absolute for probabilities so small nonzero p-values are not rounded away.
  Also independently verify BH when all raw p-values are defined.
- Verify the accepted artifact came from an actual LLM-generated R stage in
  the same image identity. Reference values are kept outside the agent's
  mounted directories; only calculation hints enter retries.

The reference is a separately implemented call sequence using the same
statistical libraries, not a separate proof that DESeq2/edgeR themselves are
correct. This is a specified-method acceptance test, not a mandatory user
pipeline. It does not verify inference for paired studies, confounders,
other assays, or all valid analytical choices. Neither enrichment nor
visualizations are included; they are separate acceptance cases.

This CLI uses a fresh disposable QA Store and its internal submission after
validating the documented design. The public route still requires reviewed
design admission for bulk DE: this benchmark measures the dynamic engine
rather than changing public UI capabilities. Do not expose its QA submit
helper as an unreviewed API endpoint.

Results are under qa_reports/biode_*/: result.json, candidate/ (generated),
reference/ (trusted), numerical_checks.json, R session information and logs.
A reference error is INCOMPLETE, not an agent or biological failure. A PASS
confirms this particular numerical specification on this particular dataset.

Offline tests are provided for fixtures, rejected data, sample mapping,
gene/order/numerical handling, mock reference failure and mock execution/retry.
R/Docker and paid API testing for this new benchmark must be done on the VM.
