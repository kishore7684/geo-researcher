# GEO Researcher — QA reliability hotfix v1.2

Apply over the existing v2.23.1 workspace with QA Readiness v1 and hotfix v1.1.
This patch retains the Windows atomic-state fix, existing scientific gates,
Docker isolation and original QA inputs, objective and expected results.

## Fixes

- Conservatively repair unambiguous missing Python standard-library imports
  (for example, an unbound `json.dump` call). Record changes in stage state.
  No packages are downloaded, and scripts are still executed inside Docker.
- Inspect successful stage output table headers and JSON keys within bounded
  limits and pass those observations and exact artifact paths to later stages.
- Validate the explicit small-table pass-through contract (read an input
  table and save it unchanged): preserve all columns, rows and values.
  Reject a bad handoff and retry preprocessing before running analysis.
  This does not prohibit legitimate data transformations in other objectives.
- Retry a model refusal about an actual prior runtime exception, or a
  specific KeyError contradicted by the only prepared table's observed
  headers. Genuine scientific blockers remain blocks; the model must not
  manufacture data. Unresolved code failures still fail QA.

## Install (Windows CMD)

Finish active jobs and stop the workspace backend/UI before replacing files.
Save the ZIP in Downloads, then run:

```cmd
cd /d C:\Users\Kishore\geo_researcher\myproject\geo-research-copilot
mkdir backup_qa_v12
copy backend\services\dynamic_executor.py backup_qa_v12\dynamic_executor.py
copy backend\services\dynamic_llm.py backup_qa_v12\dynamic_llm.py
powershell -NoProfile -Command "Expand-Archive -LiteralPath '%USERPROFILE%\Downloads\geo_researcher_qa_hotfix_v12.zip' -DestinationPath '.' -Force"
.venv\Scripts\activate
```

Docker Desktop must be running in Linux-container mode and Ollama must already
be running locally. No Docker image rebuild or new pip installation is required.
The backend/UI do not need to be running for the isolated QA tests.

```cmd
python -m unittest discover -s tests -p test_stage_handoff.py -v
python run_readiness_tests.py
```

Expected regression count on this assembled version: 156 (148 + 8).
To repeat the live smoke tests without the regression suite:

```cmd
python run_readiness_tests.py --live-only
```

The live-only run intentionally skips the regression suite and may report
INCOMPLETE even if all requested checks pass. For the full verdict use the
unfiltered command. If a live case fails, retain its log and the isolated
run's state and generated scripts, especially the prepared-table header.

## Verification and limitations

156 regression tests passed in the assembled repository used for development,
including all eight new tests. Some use mocked model/container responses.
Live Windows Docker and phi4-mini are not available in the development
environment, so actual local smoke test success has not been established.
The exact cause of the user's KeyError (incorrect preprocessing vs incorrect
model assumption) cannot be identified from the log alone. The new checks
address both possibilities for the synthetic pass-through case.
No changes were made to the QA success criteria; passing this small synthetic
workflow still does not certify production SaaS or scientific readiness.
