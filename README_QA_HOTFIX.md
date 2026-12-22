# GEO Researcher QA reliability hotfix v1.1

For existing authenticated workspace v2.23.1 plus QA Readiness v1.
The source changes fix two reported local-test failures while keeping
the original readiness criteria and all scientific validation gates.

1. WinError 5 replacing state.json: serialize in-process state readers
   and writers with a reentrant lock; retry Windows access-denied/share/
   lock violations (codes 5, 32, 33) with a bounded backoff. Keep atomic
   replacement and preserve prior state if replacement persistently fails.
   Permanent filesystem problems still fail visibly; no Windows security
   settings need to be changed.
2. Dynamic report false block after completed analysis: explicitly require
   executable report generation with actual prior files. The native JSON
   schema permits run only at preprocess and report; report refusals are
   retried up to the existing stage limit. Analysis may still legitimately
   block if evidence/design is insufficient. Persistent report failure is
   marked failed, not promoted to a successful job. No fake results or
   bypass of the QA smoke-test expectations.
3. The QA runner now supports --live-only to repeat isolated API and live
   service checks without rerunning all regression tests.

## Installation (Windows CMD)

Stop the workspace services after running jobs finish. Keep a copy of
the existing files if you maintain local modifications.

```cmd
cd /d C:\Users\Kishore\geo_researcher\myproject\geo-research-copilot
mkdir backup_qa_v1
copy backend\services\execution_state.py backup_qa_v1\execution_state.py
copy backend\services\dynamic_executor.py backup_qa_v1\dynamic_executor.py
copy backend\services\dynamic_llm.py backup_qa_v1\dynamic_llm.py
copy run_readiness_tests.py backup_qa_v1\run_readiness_tests.py
powershell -NoProfile -Command "Expand-Archive -LiteralPath '%USERPROFILE%\Downloads\geo_researcher_qa_hotfix_v11.zip' -DestinationPath '.' -Force"
.venv\Scripts\activate
```

Start Docker Desktop and keep Ollama running. No rebuild required.
The UI/backend do not need to be running for the QA runner.

```cmd
python run_readiness_tests.py
```

Expected regression count on the assembled v2.23.1 repository: 148
(139 former + 9 new). The targeted tests can be run with:

```cmd
python -m unittest discover -s tests -p "test_qa_hotfix.py" -v
```

To repeat live checks for stability:

```cmd
python run_readiness_tests.py --live-only
```

This deliberately skips regression tests, so the overall report may
say INCOMPLETE even if every executed check passes. It does not weaken
the actual result requirements. Retain the full QA report and any logs.

## Verification and limits

All 148 assembled regression tests passed, including simulated Windows
sharing errors, persistent errors, concurrent reader/writer access,
report refusal recovery and preservation of legitimate analysis blocking.
The new live-only runner passed its isolated API check and correctly
reported unavailable Docker/Ollama as blocked. Actual Windows filesystem
and live Docker/Ollama fixes remain to be confirmed on the user's laptop.
Neither successful synthetic tests nor this fix establish SaaS readiness.
