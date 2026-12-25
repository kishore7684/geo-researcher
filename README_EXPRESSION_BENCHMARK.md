# Expression analysis acceptance benchmark

This patch adds a second automated acceptance case to the existing DeepSeek-enabled general agent. It does not replace dynamic code generation or modify research pipeline execution. The existing count QC benchmark remains the default.

## Installation

Extract the patch into the existing repository root, keeping the relative paths and replacing run_bioinformatics_benchmark.py. Requires the previous DeepSeek/general-agent and numerical-validation upgrades. No Docker rebuild is needed. Keep the existing backend LLM configuration. In the host virtual environment, verify NumPy and Pillow are installed:

    python -c "import numpy; from PIL import Image; print('QA dependencies OK')"

If either is missing, run:

    python -m pip install numpy Pillow

## Run on the GCP VM

    cd ~/geo-researcher
    git pull --ff-only origin main
    source .venv/bin/activate
    python run_bioinformatics_benchmark.py --task expression --self-test
    python run_bioinformatics_benchmark.py --task expression --synthetic --seed 42

If the synthetic case passes, run the existing real data file:

    python run_bioinformatics_benchmark.py --task expression --input data/geo/GSE60450/GSE60450_Lactation-GenewiseCounts.txt.gz

Further independent cases:

    for seed in 123 999 2026; do
        python run_bioinformatics_benchmark.py --task expression --synthetic --seed "$seed"
    done

Keep DeepSeek credentials out of Git. Existing environment settings must be present in the shell starting the benchmark; no secrets are included here.

## What is checked

The agent generates and executes its own analysis script in the existing Docker isolation. The objective for this specific test defines log2(CPM+1) without filtering, centered exact PCA (samples as observations, genes as features, no scaling or whitening), and Pearson correlation between sample expression profiles. Four numerical tables and two PNGs are required; each ID, dimension, row/column order and numeric value is compared against a separate host-side NumPy calculation. PCA sign flips are accepted. Numeric tolerances are 2e-5 relative and absolute. Figures must decode as nonblank PNGs of acceptable dimensions; visual meaning, correct labels and scientific interpretation are not independently verified by the image check.

The reference values are not mounted in the generated-script container or placed in model prompts. If an output fails independent validation, the existing retry mechanism receives the failing artifact and calculation requirement, not the expected answer. This is an acceptance oracle, not a reusable pipeline forced upon users. Reference and candidate files and detailed JSON results are retained in qa_reports/bioexpression_*.

This benchmark accepts the GSE60450-style TSV (optionally gzipped), containing EntrezGeneID, Length, and sample columns. It supports 3–64 samples and at most 1 million count cells, and rejects ambiguous/degenerate PCA, missing or invalid counts, duplicate IDs, and zero libraries. These limits are for this QA case only; this is not a large-file stress test or a universal transcriptomics analysis specification.

## Verification

222 offline regression tests passed in the patch development environment, including six new expression benchmark tests. The independent checker was also exercised on a synthetic matrix with 27,179 genes and 12 samples. No live DeepSeek call was made for this new case in the development environment. Run the commands above to establish live performance. PASS verifies the specified calculations on that input; it does not demonstrate general scientific or production readiness.
