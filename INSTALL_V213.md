# GEO Researcher v2.13 — Processed DNA methylation analysis

Incremental patch for v2.12. Stop both servers before applying. Existing dynamic and single-cell workflows remain unchanged. The independent methylation module uses the existing geo-dynamic:0.1 image with limma, no new packages or LLM calls.

## Windows CMD 1
```cmd
cd /d C:\Users\Kishore\geo_researcher\myproject\geo-research-copilot
mkdir backup_v212
copy backend\routers\dynamic.py backup_v212\dynamic.py
copy frontend\results_dashboard.py backup_v212\results_dashboard.py
powershell -NoProfile -Command "Expand-Archive -LiteralPath '%USERPROFILE%\Downloads\geo_dynamic_v213_patch.zip' -DestinationPath '.' -Force"
.venv\Scripts\activate
python -m unittest discover -s tests -p "test*.py" -v
set ENABLE_LOCAL_DYNAMIC_EXECUTION=1
python -m uvicorn backend.main:app --host 127.0.0.1 --port 8010
```
Keep backend open. Verify http://127.0.0.1:8010/docs. Open Docker Desktop.

## Windows CMD 2
```cmd
cd /d C:\Users\Kishore\geo_researcher\myproject\geo-research-copilot
.venv\Scripts\activate
python -m streamlit run frontend/app.py --server.address 127.0.0.1
```
Open DNA methylation analysis above Research results dashboard. No GEO metadata or Ollama call needed for this workflow.

## Synthetic smoke test (not a GEO study)
Copy the provided 100 synthetic probes × 8 synthetic samples into the local accession directory using CMD:
```cmd
mkdir data\geo\GSE000000\v213_smoke
copy examples\methylation_smoke\beta.tsv data\geo\GSE000000\v213_smoke\beta.tsv
copy examples\methylation_smoke\sample_metadata.tsv data\geo\GSE000000\v213_smoke\sample_metadata.tsv
```
Input accession GSE000000 (fictional identifier used only to satisfy local path convention), local directory data\geo\GSE000000\v213_smoke, matrix filename beta.tsv and metadata filename sample_metadata.tsv. Inspect sample alignment. Choose Treatment vs Control. Enter "Synthetic smoke test, generated beta values and independent artificial units; no biological claims" as provenance. Confirm and run offline. Refresh the status. The synthetic samples have varying beta values, with deliberately introduced shifts in the first 40 probes. They do not represent any biological specimen.

## Real dataset
Use documented processed beta values, not raw IDAT/intensity or M-value inputs. Matrix: probe_id first column, then unique exact sample IDs; one row per probe; TSV, TXT (tab) or CSV with optional .gz; no duplicate IDs; values 0–1, NA/NaN/empty permitted. Metadata: sample_id, condition, biological_unit exactly in this order, tab-separated, matching every matrix column. Select distinct reviewed groups with ≥3 independent units each. Paired/repeated or covariate-dependent designs unsupported. Confirm platform and preprocessing provenance and suitability of unadjusted two-group design. No automatic label inference. Do not assume tumor classes equal normal controls. GSE109379 has 1,104 samples; select a scientifically appropriate reviewed subset first, preserving exact sample metadata. This pilot supports at most 500 samples, 900,000 probes, 12 million matrix entries and 256 MiB decompressed text. Do not silently truncate input.

Preparation validates all values, drops probes with missing selected values or constant transformed M-values. No imputation, quantile normalization, probe annotation, detection p-value removal, SNP/cross-reactive/sex-probe filtering, raw IDAT or minfi preprocessing. These platform-specific steps must precede import. Beta is clipped to [1e-6, 1-1e-6] only for the M-value transformation. limma lmFit + eBayes tests M-value differences, BH correction. Delta beta computed from original unclipped arithmetic means, treatment minus control. No DMR or tumor diagnosis/classification. No covariates/batch/paired designs. PCA uses top variable M-value probes, heatmap top ranked original beta values, volcano uses delta beta and BH FDR.

Artifacts: differential_methylation.tsv.gz, QC JSON, selected sample metadata, PCA scores, volcano/PCA/heatmap PNG, methods and session info. Saved under data/methylation_runs_v213/<run_id>. Original inputs unchanged; snapshot hashes recorded. Numerical audit independently recomputes beta means, delta beta, delta M and BH correction from prepared tables; it does not reproduce limma's moderated p-values or validate preprocessing/design.

## Testing and limits
93 regression/unit tests passed in assembled backend test tree. Python modules compile. No Rscript/limma, Docker, Streamlit or Altair runtime available here: actual end-to-end synthetic/live methylation execution is pending your Windows test. Existing 4 GB/2 CPU/600 second sandbox limits and 64 MiB individual output limit apply. Keep local API private. Source for distinction between statistical M-value analysis and interpretable beta values: https://pmc.ncbi.nlm.nih.gov/articles/PMC6449748/
