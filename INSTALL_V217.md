# GEO Researcher v2.17 — Reproducible research package export

Incremental patch for v2.16. Stop both backend and frontend before extracting. Existing run files are read-only. No Docker rebuild, model calls or new libraries.

## Windows CMD 1 — install and backend
```cmd
cd /d C:\Users\Kishore\geo_researcher\myproject\geo-research-copilot
mkdir backup_v216
copy backend\routers\dynamic.py backup_v216\dynamic.py
copy frontend\results_dashboard.py backup_v216\results_dashboard.py
powershell -NoProfile -Command "Expand-Archive -LiteralPath '%USERPROFILE%\Downloads\geo_dynamic_v217_patch.zip' -DestinationPath '.' -Force"
.venv\Scripts\activate
python -m unittest discover -s tests -p "test*.py" -v
set ENABLE_LOCAL_DYNAMIC_EXECUTION=1
python -m uvicorn backend.main:app --host 127.0.0.1 --port 8010
```

## Windows CMD 2 — frontend
```cmd
cd /d C:\Users\Kishore\geo_researcher\myproject\geo-research-copilot
.venv\Scripts\activate
python -m streamlit run frontend/app.py --server.address 127.0.0.1
```

Open http://127.0.0.1:8501. Backend docs: http://127.0.0.1:8010/docs.

## Test with an existing run
Scroll to Reproducible research package → Export research package.
Select Dynamic (bulk or single-cell) and use GSE99884 run
384ad3659e10499d92a3b60a7bf33140 or GSE67602 run
976dfeac872042bbbc2b49c050e7a0cd. Select methylation or multiome for their
completed runs, or Independent benchmark for a saved v2.16 benchmark ID.
Optionally include frozen original input files and full saved logs. Both are off by
default; archive still contains potentially sensitive derived data, sample IDs, local
paths, metadata and state log tails. It is not encrypted. Review before sharing.
Confirm export, Prepare reproducibility ZIP, then Download research ZIP.
No analysis reruns. Clear the prepared ZIP from session after download.

## Archive structure
- manifest.json: included/omitted files, exact bytes and SHA-256, export time, status, caveats.
- verify_bundle.py and README.txt: integrity verification and manual reconstruction notes.
- state.json, context.json (if recorded), numerical_audit.json (if recorded).
- Successful stage scripts and previous/<stage>/ accepted artifacts (dynamic).
- scripts/ and previous/ or output/ (methylation and multiome).
- Recorded dependency manifests, methods, session information where present.
- Optional input snapshots and full execution/dependency log files. Omitted input bytes
  are still hashed and identified in the manifest.
- Benchmark exports preserve saved benchmark.json, matched records and contingency if present,
  with candidate/reference snapshots optional. Export candidate analysis separately.

The existing scientific report is generated on demand and isn't stored by the report
feature; generate/download it separately if needed. Later single-cell extension jobs,
failed attempts, prompts, raw model responses, Docker image layers, and automatically
installed environment definitions not recorded by the original run are not included.
Old runs may lack some provenance. This is a snapshot, not an automated replay engine.
No guarantee of exact numerical reproduction; original study design and analysis still
need independent scientific review. The manifest is not signed.

## Verify archive on Windows
For example, for GSE99884, after downloading the research package:
```cmd
cd /d "%USERPROFILE%\Downloads"
powershell -NoProfile -Command "Expand-Archive -LiteralPath 'GEO_bundle_384ad3659e10499d92a3b60a7bf33140.zip' -DestinationPath 'GEO_bundle_check' -Force"
python GEO_bundle_check\verify_bundle.py GEO_bundle_384ad3659e10499d92a3b60a7bf33140.zip
```
Expected: "Verified N included members. No scientific validation." Only run the trusted
verifier from your own package after review, not the exported analysis scripts blindly.

Limits: local-only API, completed runs, exclusive run lock, 400 entries, 768 MiB aggregate
source (including omitted input hashes), 150 MiB compressed ZIP. Larger archives fail
rather than silently dropping requested data. No direct arbitrary paths accepted.
The ZIP is generated in memory, so leave RAM available. Failed exports don't mutate
runs. The Streamlit request timeout is 240 seconds.

## Tests
114 unit/regression tests in assembled v2.16 + v2.17 tree, including six new bundle
tests: exact hashes and omission, explicit inclusion and verifier, unsafe path and
limits, missing/symlink rejection, methylation/multiome, benchmark/API authorization.
Frontend modules compile. Windows UI and real multi-hundred-MiB datasets remain untested.
