# GEO Researcher v2.6.2 — reliable inspection-only mode
Incremental patch for v2.6.1. Stop backend and Streamlit (Ctrl+C). Keep Docker Desktop and Ollama running. Existing dynamic execution/DESeq2 workflows are unchanged aside from explicit output-file instructions and retry feedback.

Windows CMD:
```cmd
cd /d C:\Users\Kishore\geo_researcher\myproject\geo-research-copilot
mkdir backup_v261
copy backend\services\dynamic_executor.py backup_v261\
copy backend\services\dynamic_llm.py backup_v261\
powershell -NoProfile -Command "Expand-Archive -LiteralPath '%USERPROFILE%\Downloads\geo_dynamic_v262_patch.zip' -DestinationPath '.' -Force"
.venv\Scripts\activate
python -m unittest discover -s tests -p "test*.py" -v
set ENABLE_LOCAL_DYNAMIC_EXECUTION=1
python -m uvicorn backend.main:app --host 127.0.0.1 --port 8010
```
In second CMD:
```cmd
cd /d C:\Users\Kishore\geo_researcher\myproject\geo-research-copilot
.venv\Scripts\activate
python -m streamlit run frontend/app.py --server.address 127.0.0.1
```

Custom objective (exactly):
```
Inspection only: GSE67602_Joost_et_al_expression.txt.gz
```
Select the same local accession folder downloaded_v25. No optional dependency approval required. Start a new run. The advisory plan is separate and may still be inaccurate; the explicit execution mode bypasses it and does not call the LLM. A filename must match a staged CSV, TSV, TAB or TXT file (gzip supported). There are two steps: existing exploration, then trusted isolated Docker inspection. The output is previous/preprocess/matrix_inspection.json inside the new run directory. Return that JSON for review before analysis; no H5AD or clustering is generated in this intentionally inspection-only mode.

The report includes observed field widths, candidate dimensions (assumptions first line header and first field row identifier), first header/row label examples, missing/non-numeric/non-finite/negative/fractional and zero value counts and min/max. Stats exclude the first field and first line. No inference of biological meaning, matrix orientation or expression units. The scan recognizes tab/comma-delimited single physical lines, including a header one field shorter than data rows; limits 512 Mi characters, 60 million fields, 100k data lines, 50k fields per line, 2 Mi characters per line. If the scan stops at a limit it explicitly reports incomplete. Unusual text formats may need manual review. Existing Docker sandbox limits and timeout apply.

61 unit/regression tests passed (including wide gzip, implicit index header, numeric QC, explicit route, mocked Docker/no LLM). Live user dataset and Docker not available for testing. This is the first small step toward atomic execution; it does not implement a complete atomic analysis engine.
