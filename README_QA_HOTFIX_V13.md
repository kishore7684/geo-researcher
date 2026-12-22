# GEO Researcher — QA reliability hotfix v1.3

Apply over the existing workspace with QA hotfix v1.2 installed. Compatible
with its remote-import feature. No Docker rebuild, package installation, model
replacement or cloud configuration change required.

## Fixes

- Generated Python code sometimes passes an integer returned by pandas or
  NumPy directly to json.dump / json.dumps. JSON's default encoder rejects
  NumPy int64, even though its value is a valid integer. For unambiguous
  stdlib JSON module calls with no explicit encoder or ambiguous binding,
  the runner now inserts a numeric-only scalar encoder before container
  execution. It converts supported NumPy scalars with .item(), preserving
  native integer, float or boolean type; unsupported arrays, custom objects
  and non-convertible extended-precision types still raise errors. Explicit
  encoders remain untouched. It records the repair in code_repairs. Only
  generated Python scripts are affected; deterministic scientific scripts
  and R scripts are unchanged.
- Clearly sectioned Preprocess / Analysis / Report objectives now have a
  stage-specific deliverable emphasized in the prompt. The existing whole
  objective is still supplied within the original prompt budget. The LLM
  continues to generate actual analysis code and report code independently.
- Existing artifact checks, sample/design guards, bounded retries, isolated
  Docker execution, previous stage schema evidence and QA checks are retained.
  No readiness fixtures or expected outputs are changed.

## Install on Windows (CMD)

Stop active local jobs before replacing source files. Download the ZIP to
Downloads. From CMD:

```cmd
cd /d C:\Users\Kishore\geo_researcher\myproject\geo-research-copilot
powershell -NoProfile -Command "Expand-Archive -LiteralPath '%USERPROFILE%\Downloads\geo_researcher_qa_hotfix_v13.zip' -DestinationPath '.' -Force"
.venv\Scripts\activate
python -m unittest discover -s tests -p test_numpy_json_repair.py -v
git add backend/services/stage_handoff.py backend/services/dynamic_executor.py backend/services/dynamic_llm.py tests/test_numpy_json_repair.py README_QA_HOTFIX_V13.md
git commit -m "Repair NumPy scalar JSON serialization in generated pipelines"
git push origin main
```

## Apply to GCP VM

Keep the Windows Ollama reverse SSH tunnel open and leave Docker running
on the VM. Finish existing jobs before changing files.

```bash
cd ~/geo-researcher
git pull --ff-only origin main
source .venv/bin/activate
python -m unittest discover -s tests -p test_numpy_json_repair.py -v
python run_readiness_tests.py --live-only --job-timeout 1800
```

If the requested live checks pass, run the unfiltered readiness suite to
include the regression tests in the verdict. The live-only run intentionally
skips the regression suite and is not a full readiness verdict.

## Verification

All 173 regression tests passed in the assembled development version
(includes prior hotfixes and remote-import feature; 167 existing + 6 new).
The six focused tests cover actual pandas/NumPy scalar serialization,
precision-preserving numeric types, rejecting unsupported inputs, preserving
custom encoders and ambiguous code, preserving source comments and future
imports, stage prompt separation, and the worker's repair and artifact handoff
using trusted test fixture scripts. Some tests use mocked services. Real
Docker and Ollama are not available in the development environment; rerun
the live case on the VM with the laptop tunnel active. This is a targeted
compatibility fix, not proof that all phi4-mini outputs will execute correctly
or that the service is production-ready. Other JSON patterns such as aliased
functions imported directly from json, custom encoders and dynamic bindings
are intentionally not rewritten.
