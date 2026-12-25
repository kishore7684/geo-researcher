# DNA methylation acceptance benchmarks

This patch adds **QA cases only** to the existing general-agent runner. It does not
replace the agent with fixed production analysis scripts. The model generates a
new Python or R script and the independent oracle checks its actual outputs.
Use the current DeepSeek-enabled repository, configured model and working
`geo-dynamic:0.1` Linux image (limma, NumPy, pandas and scikit-learn).
No dependency-image recipe is changed, including your previous GRN fix.

## Synthetic live tests

Run on the GCP VM, from the repository root with the existing venv and
DeepSeek environment/API key available (do not commit or print the key).

```bash
python run_bioinformatics_benchmark.py --task methylation --synthetic --seed 42
python run_bioinformatics_benchmark.py --task methylation-classifier --synthetic --seed 42
```

Both run a separate offline reference container before calling the model.
The synthetic fixture has 512 probes, 96 samples, 80 planted direction effects,
missing rows, constant rows and beta values at 0 and 1. The differential case
tests per-sample QC, original beta means/delta, clipping for M-values, complete
nonconstant filtering, unadjusted two-group limma moderated statistics, BH
and planted recovery. The classifier uses a seeded stratified holdout,
opaque sample IDs, training-only selection of 50 probes and a fixed
128-tree random forest, imputing held-out missing values using training medians.
Held-out labels and reference outputs remain outside generated-code mounts,
and retries receive no expected labels, scores or p-values. Synthetic classifier
balanced accuracy must be at least 90%; predictions must also match the
independent reference. This is a QA contract, not a universal analysis recipe.

## Real data: GSE32393

Public processed beta-value set (Illumina 27k methylation assay) from
[NCBI GEO GSE32393](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE32393).
The series reports 137 specimens (23 healthy, 114 cancer); review
the explicit sample characteristic `status(0=healthy,1=cancer)` and documented
beta definition, e.g. [GSM801706](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM801706).
Only run the reviewed flag after checking this evidence. The reader validates
the exact sample accession set, status counts, matrix columns, numeric
beta bounds and, if present, unique dataid values. It never assigns condition
from the sample titles. Marker selection of the bounded 1,024-probe subset
is based solely on SHA256 of probe ID and fixture seed, not the beta values
or outcomes.

```bash
mkdir -p data/geo/GSE32393
curl -fL --retry 3 \
  "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE32nnn/GSE32393/matrix/GSE32393_series_matrix.txt.gz" \
  -o data/geo/GSE32393/GSE32393_series_matrix.txt.gz
gzip -t data/geo/GSE32393/GSE32393_series_matrix.txt.gz

python run_bioinformatics_benchmark.py --task methylation \
  --input data/geo/GSE32393/GSE32393_series_matrix.txt.gz --reviewed-gse32393 --seed 42

python run_bioinformatics_benchmark.py --task methylation-classifier \
  --input data/geo/GSE32393/GSE32393_series_matrix.txt.gz --reviewed-gse32393 --seed 42
```

On real data, PASS means the generated analysis agrees with an independently
written reference, not that methylation differences have a causal explanation,
the classifier is clinically accurate, or the publication has been reproduced.
No batch, age, cell composition or other covariate adjustment is attempted.
The classifier metrics are within-cohort held-out metrics only; the oracle
uses the same library/version and split, not external clinical validation.
Metadata do not prove that specimens are biologically independent; review
the study design separately. These are processed beta-value tests, not
minfi raw IDAT preprocessing, 450k/EPIC preprocessing, a full Capper/DKFZ
replication or a clinical tumor diagnostic model.

## Reports and offline verification

- `qa_reports/biomethylation_*/result.json` and candidate `methylation_qc.tsv`, `dmp_results.tsv`
- `qa_reports/biomethclf_*/result.json` and candidate `selected_probes.tsv`, `predictions.tsv`
- The classifier report includes held-out accuracy, balanced accuracy and group totals.
- Independent reference output, provenance, input hashes and checks stay with
  the report. Real sample ID mapping and test truth are for local QA inspection only.

```bash
python -m unittest discover -s tests -p test_methylation_benchmark.py -v
python -m unittest discover -s tests -v
```

No paid API calls happen in the unit tests. Mocked execution explicitly
tests incorrect output followed by retry and correct output. The real
download and live Docker/DeepSeek checks must be run on the VM.
