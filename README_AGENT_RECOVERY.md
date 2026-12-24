# General agent recovery improvement
Install over the General Agent Engine (includes the previous planner and transport
corrections). Extract at repository root, preserving paths. No dataset-specific
script or change to the independent benchmark is included.

- Pass observed delimiter, compression and the first row fields from the
  deterministic inspector into the plan and stage prompts. Only report a
  delimiter if two bounded complete preview rows have matching widths.
- A flexible-stage model-only block is an unverified abstention, not proof of bad
  data. Feed its reason and any actual preceding runtime error/source back into
  the existing five-attempt loop. The model may still refuse, and no empty or
  invented script is executed. If unresolved, fail and preserve diagnostics.
- Existing reviewed statistical workflows, dependency approvals, Docker
  isolation and output validation remain intact.

198 regression tests passed in the local assembly, including 17 agent tests;
focused tests rerun following final diagnostic wording changes. No live
Ollama/GCP/Docker run was available. Use the existing benchmark to verify real
model results independently.
