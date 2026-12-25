# General agent: explicit single-script mode

Install over the previously delivered output-contract and agent recovery patch.
Only the two engine modules, benchmark, and focused tests are updated.

The supplied failed plan required results.tsv in the first two stages, even
though the entire user objective specified sample_qc.tsv. The model repeatedly
generated the final filename instead.

An atomic task can now declare its final output contract and request one
executable stage, with no LLM planning call:

    Agent task: Calculate per-column means from /inputs/values.tsv. Save the means as summary.tsv.
    Output contract: {"mode":"single_script","files":[{"name":"summary.tsv","table":{"columns":["column","mean"]}}]}

The engine still explores inputs, generates real Python/R code using the
configured LLM, runs it inside the restricted Docker environment, checks the
required artifacts, saves progress/failed scripts, and retries up to five
attempts. The entire task is assigned to agent_01. No automatic renaming or
invented values. Existing planned workloads (including contracts without a
mode or with mode "planned") are unchanged. Use planned mode for complex
workflows needing intermediate artifacts. This does not bypass the
workspace's reviewed differential-expression admission rules.

The RNA-seq benchmark selects single_script automatically. Its independent
numerical comparison is not replaced by structural checks. A correct file
name and schema alone cannot earn PASS. The benchmark does not supply the
numerical reference to the model.

On Windows: extract the archive in the repository root, overwrite the listed
files, run the tests, commit and push the changed files.
On GCP: pull the commit and run with the existing virtual environment, Docker
image and laptop reverse SSH tunnel. No Docker rebuild or new package needed.

    cd ~/geo-researcher
    git pull --ff-only origin main
    source .venv/bin/activate
    export LLM_BASE_URL=http://127.0.0.1:11434/v1
    export LLM_MODEL=qwen3:8b
    export GEO_LLM_THINK=0
    export GEO_LLM_CONTEXT_TOKENS=6144
    python run_bioinformatics_benchmark.py --synthetic

Start a NEW run, not a retry of the old frozen objective/plan. For a custom
objective in the workspace, add mode as shown in the final contract line.
The benchmark can report EXECUTION_FAILED or FAIL_NUMERICAL if the model
still fails to produce correct code. Live Qwen3/Docker/GCP validation remains
pending; the unit tests use controlled model/Docker doubles.

Offline verification: 204 regression tests passed, including 23 focused agent
tests. The benchmark's independent validator self-test passed.
