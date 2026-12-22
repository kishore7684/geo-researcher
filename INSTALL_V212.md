# GEO Researcher v2.12 — Ligand–receptor communication screening

Incremental patch for v2.11. Stop both servers before applying. Preserve original run folders and the recorded Scanpy image.

## Windows CMD 1
```cmd
cd /d C:\Users\Kishore\geo_researcher\myproject\geo-research-copilot
mkdir backup_v211
copy backend\routers\dynamic.py backup_v211\dynamic.py
copy frontend\single_cell_dashboard.py backup_v211\single_cell_dashboard.py
powershell -NoProfile -Command "Expand-Archive -LiteralPath '%USERPROFILE%\Downloads\geo_dynamic_v212_patch.zip' -DestinationPath '.' -Force"
.venv\Scripts\activate
python -m unittest discover -s tests -p "test*.py" -v
set ENABLE_LOCAL_DYNAMIC_EXECUTION=1
python -m uvicorn backend.main:app --host 127.0.0.1 --port 8010
```
Keep open. Check http://127.0.0.1:8010/docs. Start Docker Desktop.

## Windows CMD 2
```cmd
cd /d C:\Users\Kishore\geo_researcher\myproject\geo-research-copilot
.venv\Scripts\activate
python -m streamlit run frontend/app.py --server.address 127.0.0.1
```

## Usage

Load GSE67602 run 976dfeac872042bbbc2b49c050e7a0cd in Research results dashboard and open Communication. No rerun or additional dependency installation required. No marker, annotation or trajectory prerequisite. Select sender and receiver Leiden clusters, each with >=5 cells. Supply reviewed organism- and namespace-matched ligand–receptor reference TSV with exact header: interaction_id, ligand, receptor (tab separated). Unique interaction IDs and directed arm pairs; each arm is one exact gene ID or 2–4 required subunit gene IDs separated by |. A placeholder template is available in the UI; its identifiers are fictional, not actual interactions. Record source/version/species/namespace. Review and confirm; select minimum joint detection fraction (10%, 25% or 50%). Same-cluster pairs optional. Start the offline screen and refresh. Use a small subset of clusters/reference pairs first. The module does not download a database or infer orthology. Mouse references are needed for mouse datasets; verify exact matrix identifier namespace. If all reference genes are unmatched, the job can complete with empty candidates and coverage evidence. This does not establish absence of biological interactions.

## Method

Uses saved total-10000 normalized log1p expression (inverse log1p yields normalized abundance, not raw counts). Each arm: per-cell minimum across required subunits, averaged over all cells in that cluster; detection fraction is proportion of cells co-detecting all required subunits. Candidate if both sender ligand and receiver receptor pass selected fraction. Support score = sqrt(mean ligand abundance * mean receptor abundance). This is a custom heuristic, not CellChat/CellPhoneDB, not a probability or p-value. No permutations, pathway signaling model, protein abundance, spatial proximity, condition-level or biological replicate statistical testing. Same-cluster candidates do not demonstrate autocrine signaling. Missing genes may have been filtered; no biological absence claim. Scores and candidate counts are descriptive and depend on expression normalization, grouping, thresholds and supplied reference. Do not treat candidate edges as proof of physical communication.

Outputs: interactions.tsv, communication_counts.tsv, reference_coverage.tsv, arm_expression.tsv, communication.png, communication_methods.json. Interactive role-separated network plus candidate table filters. Each run stored under communication_v212/<job_id>; latest shown, prior jobs remain on disk. Original H5AD and assignments checked by SHA256. Numerical checks reconstruct candidate sets and scores from saved arm summaries (not independent expression verification).

## Tests and limits
89 tests passed in assembled regression tree, including tested complex co-detection, thresholds, missing references, mocked execution and score audit. Python files compile. Live Docker/AnnData and Streamlit/Altair execution not available in the patch build environment. Test with your existing local environment. Reuses original pinned Single-cell image, no new dependency installation or LLM calls. At most 20 sender/20 receiver clusters, 500 interactions, 50,000 cluster-pair × reference evaluations, 20,000 cells and 60 million matrix entries. Existing isolated execution limits 4 GB/2 CPUs/600 seconds/64 MiB individual file. Do not expose local execution API publicly.

For context, CellPhoneDB's documented expression-means approach also uses an expression threshold and handles complexes; this patch is a separate approach: https://cellphonedb.readthedocs.io/en/stable/RESULTS-DOCUMENTATION.html
