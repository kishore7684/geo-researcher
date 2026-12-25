# ATAC-seq and ChIP-seq processed peak acceptance benchmarks

Adds two QA-only cases to the current DeepSeek-enabled runner. No fixed
production workflow, additional dependency profile or Docker rebuild is required.
The model generates its own Python script; the independent host-side oracle
checks every result. Use the same existing Python/R Docker image and DeepSeek
configuration.

## Synthetic

```bash
python run_bioinformatics_benchmark.py --task atac --synthetic --seed 42
python run_bioinformatics_benchmark.py --task chip --synthetic --seed 42
```

The fixtures use headerless BED6+4 (narrowPeak) and BED6+3 (broadPeak) files
and 9-column GTF gene features. Edge cases include touching intervals, one-base
intervals, duplicate rows, nested intervals, overlaps within a peak set,
chromosomes found in only one set, absent annotation, both strands and TSS
ties. The seed changes random intervals. The independent oracle uses sweep
events, sorted starts/ends and binary search; the offline self-test verifies
against explicit base sets and brute-force interval and gene checks.

## Public real peak files

The downloadable datasets are for geometry QA, not for reproducing the
authors' conclusions. Review the original GEO metadata before setting
`--reviewed-intervals --assembly GRCh38`. Both peak sets for each case use
the hg38 coordinate system. Use reference-chromosome GRCh38 GENCODE v47
annotation (GRCh38.p14).

- ATAC-seq: [GSE267596](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE267596),
  [GSM8269959](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM8269959)
  and [GSM8269960](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM8269960)
  BEAS-2B biological replicates, supplied narrowPeak files.
- ChIP-seq: [GSE214182](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE214182),
  [GSM6600732](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM6600732)
  and [GSM6600733](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM6600733),
  XPC U2OS wildtype 3h post UV biological replicates, supplied broadPeak files.
  The publication used these XPC peaks for reproducibility assessment, not
  gene-level regulatory inference. Our annotation is descriptive only.
- [GENCODE Human Release 47](https://www.gencodegenes.org/human/release_47.html),
  comprehensive chromosome annotation GTF.

Download only the small peak files and shared compressed GTF (no bigWig,
BAM or FASTQ). The helper checks gzip integrity and reuses existing valid
gzip files; it does not verify biological assembly independently.

```bash
bash scripts/download_peak_benchmark_data.sh all
```

Then run:

```bash
python run_bioinformatics_benchmark.py --task atac \
  --input data/geo/GSE267596/GSM8269959_B2B_group1_peaks.narrowPeak.gz \
  --peak-b data/geo/GSE267596/GSM8269960_B2B_group2_peaks.narrowPeak.gz \
  --gtf data/reference/gencode.v47.annotation.gtf.gz \
  --reviewed-intervals --assembly GRCh38

python run_bioinformatics_benchmark.py --task chip \
  --input data/geo/GSE214182/GSM6600732_XPC_WT_3H_Rep1.broadPeak.gz \
  --peak-b data/geo/GSE214182/GSM6600733_XPC_WT_3H_Rep2.broadPeak.gz \
  --gtf data/reference/gencode.v47.annotation.gtf.gz \
  --reviewed-intervals --assembly GRCh38
```

Real QA selects **every chr22 peak row** (maximum 30,000 per file) and
all chr22 GTF gene features. It does not randomly sample peaks or change
coordinate values. The original peak format and row order are preserved,
except comments are removed. Files are staged with a .txt extension to use
the existing safe uploader; their contents remain headerless peak and GTF
tables. Source hashes, full source peak counts and selected counts are
recorded. Inputs exceeding budgets are rejected, not silently truncated.
GTF coordinate conversion is gene-feature TSS (start-1 on plus,
end-1 on minus); the benchmark does not model alternative transcript TSSs.
The reviewed flag is a user assertion, not automatic assembly validation.

## Outputs and validation

`peak_overlap.tsv`: counts of rows in each peak set, counts of rows
overlapping at least one row of the other set, per-set union coverage,
intersection coverage, combined union coverage, base-pair Jaccard.

`peak_annotation.tsv`: each A row (1-based ID, exact coordinates), number
of B rows positively overlapping it on the same chromosome, nearest gene-level
TSS to its integer midpoint, absolute distance, and promoter-proximity
indicator (distance <= 2 kb). TSS distance is not distance to the gene body,
and midpoint proximity is not an interval/promoter intersection. Ties select
the lexically smallest gene ID. No TSS on the same chromosome means NA
nearest gene, NA distance, 0 promoter flag.

Numerical acceptance requires exact discrete values, all output rows and
Jaccard within 1e-7 relative tolerance (1e-10 absolute). Generated code is
checked against reference results outside the container mounts; feedback
names the failed metric but never provides the expected number.

Reports: `qa_reports/bioatac_*/result.json`, `qa_reports/biochip_*/result.json`,
candidate files, reference files, provenance and numerical check history.

PASS verifies processed interval arithmetic and specified annotation, not
read-level QC, Tn5 shifting, alignment, MACS peak calling, IDR, FRiP,
TSS enrichment, differential accessibility/binding, motif inference,
enhancer-gene causality or whole-genome biological interpretation.

## Offline tests

```bash
python -m unittest discover -s tests -p test_peak_benchmark.py -v
python -m unittest discover -s tests -v
```

These tests do not use the paid model or Docker. The live synthetic and real
checks must be performed on your GCP VM. Real downloads were not executed
in the patch build environment.
