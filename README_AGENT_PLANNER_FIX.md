# General agent planner and Ollama connection robustness

Requires General Agent Engine v1. Extract this overlay into the repository root.
It does not alter the RNA-seq benchmark's numerical checks or bypass the
sandbox.

* Plan outputs accept bare filenames, the equivalent /work/filename and
  ./filename spellings, and repeated identical aliases. Other paths, traversal,
  nested paths, reserved names and case collisions remain invalid.
* Invalid output diagnostics identify the offending stage and value. Planning
  gets three bounded attempts. The prompt tells the model to emit bare names.
* Ollama connection/HTTP failures now receive an infrastructure_error status
  instead of looking like a generated-code or biological failure. The local
  endpoint respects the loopback address (localhost defaults to IPv4).
* Benchmark report includes planning attempt diagnostics and classifies
  infrastructure failures as INCOMPLETE.

Tested locally: 194 regression tests passed, including 13 general-agent tests.
No live Ollama or Docker execution was available here. The original failed
Windows plan was not supplied, so its exact malformed filename is unknown.

Run the synthetic benchmark again after installing. For GCP, check
curl http://127.0.0.1:11434/api/tags before launching the benchmark.
If local Ollama runs on Windows, keep the reverse SSH tunnel alive from Windows.
