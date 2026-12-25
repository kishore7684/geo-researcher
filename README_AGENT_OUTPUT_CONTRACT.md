# User-authoritative output contracts for the general agent

Install over the current general agent and recovery changes. Preserve the
repository structure. This is not a dataset-specific workflow.

An optional final line of any Agent task can specify structural requirements:

    Agent task: Analyze the provided data and create a summary.
    Output contract: {"files":[{"name":"summary.tsv","table":{"columns":["id","value"],"rows":2,"key":"id","keys":["A","B"]}}]}

The files list requires safe flat filenames, optionally table properties.
For TSV/CSV, exact ordered columns are required; optional rows is a positive
integer, and key + keys constrain row identifiers. With a contract, the final
stage's required output names are determined by the user rather than the
planner's proposal; original proposed names are saved in the plan. The final
stage must deliver nonempty artifacts, and table validation supplies real
row-count, header and key mismatches to the existing recovery loop. The
checker does not rename files, fabricate rows or adjust numerical values.
Without a contract the preceding general-agent behavior remains.

The RNA-seq acceptance benchmark now supplies its structural requirements
automatically: one output row per sample, exact sample labels when bounded,
and exact output filename and header. The independent numerical reference is
still withheld from the agent and must match before the benchmark reports
PASS. Structure alone is not biological or numerical validation.

Qwen3 defaults to non-thinking for structured API requests in this overlay.
Set GEO_LLM_THINK=1 to opt in; other models are unchanged. If you separately
edited dynamic_llm.py on your VM, back up or stash that local edit before
pulling the update. The new implementation includes the non-thinking setting.

Tested: 202 unit/regression tests passed; 21 focused general-agent tests
passed, including the two combined reported failure modes. Benchmark
validator self-test passed. Real Qwen3/Docker/GCP execution still needs
verification; no promise of correct scientific output from arbitrary code.
