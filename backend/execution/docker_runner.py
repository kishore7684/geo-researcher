"""Restricted Docker execution for the bulk RNA-seq workflow."""

import os
import subprocess
from pathlib import Path


DOCKER_IMAGE = "geo-rnaseq:0.1"
DOCKER_SCRIPT = "/scripts/deseq2_analysis.R"
TIMEOUT_SECONDS = 3600


def run_deseq2(project_root: Path) -> subprocess.CompletedProcess:
    """
    Run the registered DESeq2 script in a fixed Docker image.

    Input and script directories are mounted read-only.
    Only the results directory is writable.
    """

    project_root = project_root.resolve()

    processed_dir = (project_root / "data/geo/GSE99884/processed").resolve()
    results_dir = (project_root / "data/geo/GSE99884/results").resolve()
    scripts_dir = (project_root / "execution/scripts").resolve()

    required_paths = [processed_dir, scripts_dir]

    for path in required_paths:
        if not path.is_dir():
            raise FileNotFoundError(f"Required directory not found: {path}")

    results_dir.mkdir(parents=True, exist_ok=True)

    input_counts = processed_dir / "raw_counts.tsv"
    input_metadata = processed_dir / "sample_metadata.tsv"

    for path in [input_counts, input_metadata]:
        if not path.is_file():
            raise FileNotFoundError(f"Required DESeq2 input missing: {path.name}")

    if not (scripts_dir / "deseq2_analysis.R").is_file():
        raise FileNotFoundError("DESeq2 analysis script is missing.")

    # Confirm the fixed image exists before starting the workflow.
    inspect = subprocess.run(
        ["docker", "image", "inspect", DOCKER_IMAGE],
        capture_output=True,
        text=True,
        timeout=30,
        check=False,
    )

    if inspect.returncode != 0:
        raise RuntimeError(
            f"Required Docker image {DOCKER_IMAGE} is unavailable: "
            f"{inspect.stderr.strip()}"
        )

    command = [
        "docker", "run", "--rm",
        "--user", f"{os.getuid()}:{os.getgid()}",
        "--memory=6g",
        "--cpus=4",
        "-v", f"{processed_dir}:/input:ro",
        "-v", f"{results_dir}:/output",
        "-v", f"{scripts_dir}:/scripts:ro",
        DOCKER_IMAGE,
        "Rscript", DOCKER_SCRIPT, "/input", "/output",
    ]

    return subprocess.run(
        command,
        cwd=str(project_root),
        capture_output=True,
        text=True,
        timeout=TIMEOUT_SECONDS,
        check=False,
    )
