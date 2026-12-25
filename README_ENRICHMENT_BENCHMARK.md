# Automated pathway enrichment acceptance benchmark

Adds `--task enrichment` to the previous benchmark CLI. No changes to the
backend, user workflows, package approval, Docker image, or public research
admission rules. The test exercises the dynamically generated Python/R code
and independent numerical correction loop, not a hardcoded production method.

## Install and execute

Extract into the repository root after the differential benchmark upgrade.
Push the four archive files to GitHub, then pull on the VM. Keep the existing
DeepSeek environment and API key. No new host packages or Docker build are
required for this test (the existing image has Python, NumPy/SciPy and R).
Never put API keys into Git.

    cd ~/geo-researcher
    git pull --ff-only origin main
    source .venv/bin/activate
    python run_bioinformatics_benchmark.py --task enrichment --self-test
    python run_bioinformatics_benchmark.py --task enrichment --synthetic --seed 42

Synthetic tests have 400 ranked Entrez-like integer IDs, 45 foreground genes,
and eight invented GO-like/KEGG-like groups with positive, negative and mixed
ranking patterns. These are simulated gene sets, not real GO/KEGG terms.

    for seed in 123 999 2026; do
        python run_bioinformatics_benchmark.py --task enrichment --synthetic --seed "$seed"
    done

## Real GSE60450 test: GO + ranked enrichment

After the reviewed GSE60450 DESeq2 benchmark passes, download the official
NCBI gene2go annotation archive once. It includes annotations from multiple
species; the QA parser streams it, keeping only mouse (taxid 10090), direct
positive GO biological process associations matching the measured gene
universe. It does not propagate associations through the GO hierarchy.
Keep the annotation hash recorded in the report.

    mkdir -p data/reference
    curl -fL --retry 3 https://ftp.ncbi.nlm.nih.gov/gene/DATA/gene2go.gz -o data/reference/gene2go.gz
    python run_bioinformatics_benchmark.py --task enrichment --latest-real-de --gene2go data/reference/gene2go.gz --seed 42

The command chooses the newest successful *real* GSE60450 differential report
(lactating vs pregnant) and uses its candidate DESeq2 table. It ignores
synthetic and failed reports. Check the source path printed by the command.
For a specific reviewed mouse DESeq2 table, use `--input /path/to/deseq2_results.tsv`
in place of `--latest-real-de`. Never use mouse GO annotations for human ranks.

Real universe: genes with finite signed Wald statistics. Foreground:
padj < 0.05 and log2FoldChange > 0; undefined adjusted p-values are not selected.
Rank descending by Wald statistic, ascending exact gene ID to break ties.
The host selects a reproducible random subset of up to 12 terms per collection
among terms with 15–150 measured gene members. Selection uses membership size
and seed only, not the enrichment results. This is bounded numerical QA,
not an exhaustive or publication-ready gene ontology study. An empty
foreground or insufficient compatible gene sets is an input prerequisite
failure, not evidence of an agent failure.

NCBI source documentation:
https://www.ncbi.nlm.nih.gov/datasets/docs/v2/data-processing/gene-processing/geneftp/

## Real KEGG (optional, authorized local input only)

To test real KEGG memberships, supply a compatible authorized local GMT.
Each line must be a term ID, description, and tab-separated numeric
mouse Entrez gene IDs (not gene symbols). Term IDs must be unique; use
distinct collection prefixes where necessary. The same benchmark works with
any appropriately licensed GMT. You may run this with GO or by itself.

    python run_bioinformatics_benchmark.py --task enrichment --latest-real-de --gmt /path/to/authorized_mouse_kegg_entrez.gmt --seed 42

Authentication or downloading KEGG data is not implemented here. KEGG's
published terms distinguish academic from non-academic use, including
separate service/provider licensing requirements. Do not bundle or
commercially serve KEGG data without the appropriate permissions. An
open-data collection such as Reactome (attribution required) can be supplied
in the same GMT format instead. Always verify organism and identifier
namespace and record provenance. Sources:
https://www.kegg.jp/kegg/legal.html
https://www.kegg.jp/kegg/rest/
https://reactome.org/download-data

## What is verified

The host computes the reference without invoking the LLM or its generated
script. The dynamically generated script receives only three input tables:

- ranked.tsv: exact ranked universe; gene_id, score, selected.
- gene_sets.tsv: set_id, comma-separated gene_ids.
- null_sets.tsv: set_id, draw, comma-separated gene_ids. Exactly 99
  independently sampled, size-matched random gene sets per term, fixed by seed.
  These are inputs, not reference scores or reference answers.

Both reference and generated code use the same specified statistical task:

1. ORA: intersect each set with the measured universe; exact upper-tail
   hypergeometric probability P(X >= observed overlap). BH across tested terms.
   Check exact universe/foreground/set/overlap sizes, p-value, adjusted p-value.
2. Ranked GSEA-style scoring: abs(stat) weighted running sum, unweighted hit
   increments for all-zero hit weights, uniform negative miss increments;
   include initial zero, choose the larger signed extreme in absolute value
   (positive ties within 1e-12). Oracle uses extrema at hit locations and
   independently tests against a full running sum.
3. Evaluate each fixed null draw; same-sign nulls only (zero nonnegative),
   normalized enrichment score = observed signed ES / mean abs same-sign
   null ES. Nominal empirical p=(1 + number of same-sign nulls of magnitude
   >= observed - 1e-10)/(1 + same-sign null count). If no same-sign nulls,
   NES and p are undefined; zero mean gives undefined NES. BH on finite
   ranked nominal p-values, separately from ORA. Count same-sign draws.
4. Check exact column headers, term IDs, all term rows, numeric values and
   missing-value pattern (NA), with numeric tolerances. Different term row
   order is accepted. Integer quantities are exact; p-value relative tolerance
   2e-6, absolute 1e-300; ES/NES relative 2e-6, absolute 1e-8.

Results: qa_reports/bioenrichment_*/result.json, candidate/ (ora.tsv and
ranked_enrichment.tsv), reference/ (host results, annotation provenance) and
numerical_checks.json. Fixed null draw inputs are frozen in the isolated QA job;
numeric reference outputs are kept outside the model's container mounts.
A retry receives mathematical hints, not reference results.

The ranked test uses specified gene-label null sets and BH correction.
It is NOT an assertion of equivalence to every GSEA/GSEApy permutation
implementation or the original pooled-null GSEA FDR procedure. Ninety-nine
draws and a limited term set are adequate for QA, not for a full biological
study. This does not independently verify biological annotations or scientific
interpretation; it verifies the requested calculations on actual memberships.
Data and bounded previews sent to the configured model must be authorized.

## Test status

Six new offline tests passed, including real-format mock gene2go/GMT parsing,
exact count/score comparisons, term mapping, deterministic draws, previous
real-report selection, and mocked model execution/retry. The test was also
exercised using 27,179 simulated ranked genes and 24 gene sets. Live Docker
and DeepSeek execution for this task, and downloading/reading the actual
annotation archive, still need testing on the user's VM.
