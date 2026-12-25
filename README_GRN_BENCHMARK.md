# Bioinformatics acceptance case: GRNBoost2

Install on top of the single-cell benchmark. This extends the QA harness and
the approved GRN package recipe; it does not replace the general agent with
a fixed research pipeline. DeepSeek still generates the actual code and the
existing sandbox executes it offline. The separately implemented QA oracle
and planted truth stay outside the agent's mounted inputs and prompts.

## Run synthetic case

Use your existing DeepSeek environment. Do not commit keys.

```bash
cd ~/geo-researcher
source .venv/bin/activate
python run_bioinformatics_benchmark.py --task grn --self-test
python run_bioinformatics_benchmark.py --task grn --synthetic --seed 42
```

The first run can spend several minutes building the GRN dependency image.
The existing approved `grn` profile now pins Arboreto 0.1.6, Dask and
distributed 2024.7.1, NumPy 1.26.4, pandas 2.2.3, scikit-learn 1.5.2
and SciPy 1.13.1. Only the derived GRN image sets the legacy Dask dataframe
backend; the base/Scanpy-only image does not change. This addresses the
published empty-metadata incompatibility in Arboreto 0.1.6
(https://github.com/aertslab/arboreto/issues/42).
A real reference computation must complete in that image before calling
the paid LLM, not merely an import smoke test. Dependency or oracle failures
remain INCOMPLETE. The Docker image is rebuilt and cached as needed;
the agent may not install packages inside generated scripts.

The synthetic data contain 240 cells, 5 known TF inputs, 30 planted nonlinear
targets and 6 noise features. The oracle and agent operate on exactly the same
expression table and TF list, with GRNBoost2 seed 42. The fixture seed controls
the independent synthetic expression and hidden parent mapping. Validation
requires >=80% of planted targets to rank their correct regulator first,
exact directed positive-edge identities, numerically matching importances
(relative tolerance 1e-5, absolute 1e-8), and a correct independent TF summary.
No planted mappings or oracle scores are supplied to the agent.

## Real data case: GSE67602

Use the same reviewed count supplement from the preceding single-cell case.

```bash
python run_bioinformatics_benchmark.py --task grn \
  --input data/geo/GSE67602/GSE67602_Joost_et_al_expression.txt.gz \
  --reviewed-gse67602 --seed 42
```

If not already available, download the supplement from the GEO record:
https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE67602

The benchmark reuses the single-cell QA count validation, 320-cell
reproducible selection, cell/gene filtering and log1p library normalization.
It prepares a small real-data *benchmark input*, not a comprehensive GRN:
up to 16 measured nonconstant TFs from a prespecified example mouse TF
panel and up to 64 other variable nonconstant genes are selected, with exact
identifiers and recorded provenance. These choices control computation and
do not establish a TF catalogue or any biological finding. If the panel
cannot be mapped (e.g. Ensembl identifiers), pass a reviewed TF list matching
the dataset's identifiers, one unique TF per line:

```bash
python run_bioinformatics_benchmark.py --task grn \
  --input data/geo/GSE67602/GSE67602_Joost_et_al_expression.txt.gz \
  --reviewed-gse67602 --tf-list data/reference/mouse_tfs.txt --seed 42
```

Do not supply the reviewed flag unless the expression units and axes have
actually been reviewed. On real data there is no known ground-truth network;
the comparison validates agreement with seeded GRNBoost2 only.

## Outputs and limits

Reports: `qa_reports/biogrn_*/result.json`.
Candidate artifacts: `grn_edges.tsv` (TF, target, importance,
all positive edges; no self/duplicate/unknown edges) and `tf_summary.tsv`
(TF, n_targets, total_importance, max_importance; every supplied TF).
The full QA provenance, reference output, image identity, logs and
independent checks are retained alongside the report.

The reference runs Arboreto's GRNBoost2 in an isolated offline container
using one local in-process Dask worker/thread and seed 42. The same image
is required for the candidate. The oracle is independent code and checks
synthetic truth and arithmetic; it is not a mathematically different
implementation of the GRNBoost2 algorithm. GRNBoost2 priority scores are
predictive expression associations, not proof of direct binding, causal
regulation, activation or repression. This test does not validate SCENIC
motif pruning, regulons, AUCell, or full-scale network inference.

Run offline tests:

```bash
python -m unittest discover -s tests -p test_grn_benchmark.py -v
```

The tests exercise fixture provenance, mock convergence/rejection, summary
checks and scoped dependency configuration. The pinned image and live
DeepSeek must still be tested on the VM.
