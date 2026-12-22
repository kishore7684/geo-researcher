# GEO Researcher v2.16 — Independent reference benchmarking

Incremental patch for v2.15. Stop both servers before extracting. Existing run files remain unchanged. No new libraries, Docker rebuild or Ollama request is needed.

## Windows CMD 1
```cmd
cd /d C:\Users\Kishore\geo_researcher\myproject\geo-research-copilot
mkdir backup_v215
copy backend\routers\dynamic.py backup_v215\dynamic.py
copy frontend\results_dashboard.py backup_v215\results_dashboard.py
powershell -NoProfile -Command "Expand-Archive -LiteralPath '%USERPROFILE%\Downloads\geo_dynamic_v216_patch.zip' -DestinationPath '.' -Force"
.venv\Scripts\activate
python -m unittest discover -s tests -p "test*.py" -v
set ENABLE_LOCAL_DYNAMIC_EXECUTION=1
python -m uvicorn backend.main:app --host 127.0.0.1 --port 8010
```

## Windows CMD 2
```cmd
cd /d C:\Users\Kishore\geo_researcher\myproject\geo-research-copilot
.venv\Scripts\activate
python -m streamlit run frontend/app.py --server.address 127.0.0.1
```

Open http://127.0.0.1:8501. Backend docs at http://127.0.0.1:8010/docs.

## Benchmark a completed run

Open Independent reference benchmark → Create benchmark. Select:
- Bulk RNA-seq / DESeq2, e.g. GSE99884 run 384ad3659e10499d92a3b60a7bf33140. TSV header: gene_id, log2FoldChange, padj (tab separated). Use the same selected samples, count filtering, model and effect direction (Clioquinol vs DMSO_control), and BH adjustment. Obtain reference results from a separately executed, reviewed DESeq2 analysis or appropriate published supplementary table. A normalized expression table alone is not this reference.
- Single-cell clustering, e.g. GSE67602 run 976dfeac872042bbbc2b49c050e7a0cd. TSV header: cell_id, cluster. Match cell identifiers, QC subset and analysis input. Use independent clustering outputs; arbitrary cluster labels need not match names.
- DNA methylation differential: completed methylation run. TSV header: probe_id, delta_beta, p_adjusted. Use treatment minus control beta differences, same M-value statistical testing design, filtering and adjustment.
- ATAC / RNA–ATAC clustering: completed multiome run; choose ATAC/RNA/integrated as appropriate. TSV header: cell_id, cluster.

Supply independent reference TSV (UTF-8, optionally BOM, <=32 MiB, exact ID case and punctuation, no duplicate IDs). Extra columns accepted but ignored. Document source and matching design, then explicitly confirm the reference's independence and comparability. Set tolerances before looking at results. No reference file is bundled; tests use synthetic data only. Do not copy the candidate output and claim it is independent. A byte-identical uncompressed reference is flagged for review.

Default criteria: >=95% exact ID coverage of each input; differential results require >=95% matched rows with both finite effect and adjusted p-value, identical missingness patterns, and >=99% of comparable rows within both absolute effect tolerance 0.01 and FDR tolerance 0.001. Missing values (NA, NaN, empty) are recorded, not filled. Clustering uses >=0.90 adjusted Rand index on matched cells, label-permutation invariant. All types need at least 10 comparable rows; one-cluster and all-singleton partitions are inconclusive. Thresholds are configurable engineering defaults, not universally accepted scientific criteria. Differential results also show correlations, absolute errors, significant-feature overlap (FDR <.05 and absolute log2FC >=1 or absolute delta beta >=.1) and sign agreement, descriptive only. High correlation alone cannot pass. Absolute FDR agreement is not a test of tiny p-value ratios.

The comparison returns meets_reference_thresholds, below_reference_thresholds, or inconclusive. It does not prove biological validity, clinical accuracy or reference independence; even identical numbers can come from a shared mistake. Some valid independent analyses use different methods or filters and are not directly comparable. Inspect individual mismatches.

Saved under data/benchmark_runs_v216/<benchmark_id>:
- benchmark.json with all metrics, thresholds, checks, source, context, input SHA-256s and limited scatter points;
- matched_records.tsv.gz (outer join including unmatched IDs);
- candidate.tsv or candidate.tsv.gz (original bytes);
- reference.tsv.gz (exact uploaded UTF-8 bytes compressed);
- contingency.tsv for clusters (candidate vs reference partition counts).

Reopen by benchmark ID. Select and download artifacts individually. No old run is modified. Run lock prevents simultaneous execution and benchmark work. Limits: 900,000 rows per table, 128 MiB decoded table, 64 MiB candidate and individual output, maximum 200 clusters per partition. Large tables may exceed the reference upload or memory limits; fail without a completed result. No automatic remote reference retrieval or source verification. This is separate from the original publication validation and scientific report features.

## Tests
108 unit/regression tests passed on assembled v2.15 + v2.16 tree. Includes 6 benchmark tests covering tolerances, coverage/missingness, malformed/duplicate IDs, gzipped methylation, partition label invariance and saved snapshots/API creation. Python compilation of updated frontend passed. Live Windows UI, large real datasets and independently supplied real reference comparisons were not tested here. Backend packages are inherited from prior patches.
