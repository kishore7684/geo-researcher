# Independent numerical acceptance and repair

Install over the single-script agent update.

The reported live benchmark successfully executed a single generated script
but got each zero-count percentage 25 times too large. The ratio is consistent
with dividing by 4 sample columns instead of 100 gene rows; the exact
generated source was not provided in that report.

The existing independent numerical validator now participates in the bounded
agent retry loop. An optional server-registered validator runs on validated
final-stage artifacts BEFORE those artifacts are published to downstream
stages. A ValidationMismatch raises a repairable error, preserving the failed
source and prompting a fresh generation with the violated metric definition.
The trusted validator may accept only when its independently calculated
results match. Unexpected validator infrastructure errors stop the job.

For the disposable RNA-seq benchmark, the detailed actual/reference
mismatches are recorded in numerical_checks.json OUTSIDE all Docker mounts
and LLM prompts. Only metric names and public calculation definitions are
sent back to the model, not the expected values. The benchmark still
independently checks the final accepted artifact and reports PASS only on
actual agreement. The existing five-attempt limit remains.

The engine callback is generic, not an accession-specific implementation.
The queue accepts trusted Python callables from server-side code, scoped to
a particular job ID. It is not exposed to public requests, generated scripts,
uploaded files, or JSON. The QA callback is ephemeral and intended for the
disposable benchmark queue; normal workspace runs are unchanged and remain
scientifically unvalidated. Complex workflows will need appropriate trusted
stage-specific checks; one successful QC test does not certify them.

Install the files in the ZIP, commit and push, then on GCP:
    cd ~/geo-researcher
    git pull --ff-only origin main
    source .venv/bin/activate
    export LLM_BASE_URL=http://127.0.0.1:11434/v1
    export LLM_MODEL=qwen3:8b
    export GEO_LLM_THINK=0
    export GEO_LLM_CONTEXT_TOKENS=6144
    python run_bioinformatics_benchmark.py --synthetic

No new dependencies or Docker build. A new run is required. Keep the local
Ollama endpoint and SSH tunnel available. If all five attempts fail, the
benchmark still fails; inspect numerical_checks.json and the generated code.
If it passes, verify against a different seed:
    python run_bioinformatics_benchmark.py --synthetic --seed 42

Offline: 208 regression tests passed, including 26 agent tests; the benchmark
validator self-test passed. Controlled tests include exactly the reported
25x error, successful correction, persistent incorrect output, validator
infrastructure failure, and queue job scoping. Live model/Docker numerical
repair has not been tested from this workspace.
