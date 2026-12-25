# Optional DeepSeek Flash provider

This patch builds on the single-script and independent numerical-repair updates.
It changes the dynamic execution engine's model transport, not the scientific
algorithms, output contracts, error-repair limits or Docker sandbox.

The official API model id for DeepSeek-V4.1-Flash-1214 is deepseek-flash.
Use the official HTTPS endpoint only. Existing Ollama mode remains the default.
The cloud code path uses the Python standard library, JSON mode, our existing
schema/syntax validators, and the same bounded retries. It records safe token
usage in state.json and the benchmark result.json/llm_raw.json. API and
authorization errors stop the job rather than retrying billable requests.
The provider response's reasoning_content is not persisted.

## Install

Extract the ZIP into the current repository root, preserving paths.
Commit the nine listed archive members and push to GitHub. No Docker rebuild or
pip install is needed.

On the GCP VM:
    cd ~/geo-researcher
    git pull --ff-only origin main
    source .venv/bin/activate
    export GEO_LLM_PROVIDER=deepseek
    export LLM_BASE_URL=https://api.deepseek.com
    export LLM_MODEL=deepseek-flash
    export GEO_LLM_THINK=0
    export GEO_DEEPSEEK_MAX_TOKENS=4096
    read -rsp "DeepSeek API key: " DEEPSEEK_API_KEY; echo
    export DEEPSEEK_API_KEY

Never paste the key into a tracked .env, source file, Git command, public
frontend or chat. The read command avoids putting it in shell history.
Repeat in any new backend process environment; the key is not a file in
the repository. Do not use the Ollama SSH tunnel for the cloud provider.

Check the model list (does not generate tokens or verify remaining credit):
    python -c "from backend.services.dynamic_llm import deepseek_preflight; print(deepseek_preflight())"

The first live benchmark generates billable tokens:
    python run_bioinformatics_benchmark.py --synthetic --seed 42

Then, only if it passes:
    python run_bioinformatics_benchmark.py --input data/geo/GSE60450/GSE60450_Lactation-GenewiseCounts.txt.gz

The authenticated workspace backend must be restarted with these same
environment variables to use DeepSeek; the Streamlit frontend and offline
Docker images do not require changes. The legacy advisory-only backend
(if still deployed) is outside this patch.

Initial tests use non-thinking mode with 4096 generated tokens per call.
If needed for complex tasks, enable bounded low-effort reasoning:
    export GEO_LLM_THINK=1
    export GEO_DEEPSEEK_MAX_TOKENS=8192

The per-call output cap is not a global dollar limit; planning, code repair
and repeated jobs consume additional tokens. Check the provider dashboard.
The prompt-size limits of the existing engine remain in place. No file upload
to the provider is added, but bounded input previews, schema, metadata,
objectives, artifacts and error logs may be included in prompts. Use public
or synthetic datasets for initial tests; do not transmit confidential or
patient data without appropriate authorization and privacy safeguards.

To switch back:
    unset DEEPSEEK_API_KEY GEO_DEEPSEEK_MAX_TOKENS
    export GEO_LLM_PROVIDER=ollama
    export LLM_BASE_URL=http://127.0.0.1:11434/v1
    export LLM_MODEL=qwen3:8b
    export GEO_LLM_THINK=0
    export GEO_LLM_CONTEXT_TOKENS=6144

The standard readiness script detects the configured provider. The
--regression-only mode and tests do not require a live cloud API key.

Offline verification: 216 regression tests passed, including eight new
DeepSeek tests (request/response, JSON, usage, retry, errors, settings,
preflight, and worker integration); benchmark validator self-test passed.
Live paid API performance, accuracy, network access and balance remain
to be tested on your VM.
Official docs:
https://api-docs.deepseek.com/
https://api-docs.deepseek.com/quick_start/pricing/
https://api-docs.deepseek.com/guides/json_mode/
