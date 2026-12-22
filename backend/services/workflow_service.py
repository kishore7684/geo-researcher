"""Sequential execution service for registered research workflows."""

import json
import os
import subprocess
import sys
from datetime import datetime, timezone
from pathlib import Path

from backend.execution.docker_runner import run_deseq2
from backend.validation.rnaseq_validator import validate_and_save

from backend.execution.workflow_registry import (
    get_workflow,
    validate_workflow_files,
)


STAGE_TIMEOUTS = {
    "prepare_counts": 300,
    "download_annotations": 600,
    "map_gene_ids": 300,
    "gsea": 1800,
}


def utc_now():
    return datetime.now(timezone.utc).isoformat()


def _write_json(path: Path, data: dict):
    """Write run state atomically so partial writes don't corrupt it."""
    temporary = path.with_suffix(".tmp")
    temporary.write_text(json.dumps(data, indent=2))
    temporary.replace(path)


def _safe_path(project_root: Path, relative_path: str) -> Path:
    """Resolve a registered path and prevent traversal outside project root."""
    resolved = (project_root / relative_path).resolve()

    if not resolved.is_relative_to(project_root.resolve()):
        raise ValueError(f"Path escapes project root: {relative_path}")

    return resolved


def _save_process_logs(log_dir: Path, stage_id: str, result):
    stdout_path = log_dir / f"{stage_id}.stdout.log"
    stderr_path = log_dir / f"{stage_id}.stderr.log"

    stdout_path.write_text(result.stdout or "")
    stderr_path.write_text(result.stderr or "")

    return {
        "stdout_log": str(stdout_path),
        "stderr_log": str(stderr_path),
        "return_code": result.returncode,
    }


def _execute_python_stage(project_root: Path, stage):
    script_path = _safe_path(project_root, stage.script)

    env = os.environ.copy()
    env["PYTHONUNBUFFERED"] = "1"

    command = [sys.executable, str(script_path)]

    return subprocess.run(
        command,
        cwd=str(project_root),
        env=env,
        capture_output=True,
        text=True,
        timeout=STAGE_TIMEOUTS.get(stage.stage_id, 900),
        check=False,
    )


def _execute_stage(project_root: Path, stage):
    if stage.execution_type == "docker":
        if stage.stage_id != "deseq2":
            raise ValueError(
                f"Unapproved Docker stage: {stage.stage_id}"
            )
        return run_deseq2(project_root)

    if stage.execution_type == "python":
        return _execute_python_stage(project_root, stage)

    raise ValueError(
        f"Unsupported execution type: {stage.execution_type}"
    )


def run_workflow(
    workflow_id: str,
    execution_id: str,
    project_root: Path,
) -> dict:
    """
    Execute one registered workflow sequentially.

    Every stage must finish successfully and produce its expected outputs
    before the next stage is allowed to start.
    """

    project_root = Path(project_root).resolve()
    workflow = get_workflow(workflow_id)
    validate_workflow_files(project_root, workflow)

    run_dir = project_root / "data" / "workflow_runs" / execution_id
    log_dir = run_dir / "logs"
    log_dir.mkdir(parents=True, exist_ok=True)

    run_record = {
        "execution_id": execution_id,
        "workflow_id": workflow.workflow_id,
        "accession": workflow.accession,
        "analysis_type": workflow.analysis_type,
        "status": "running",
        "created_at": utc_now(),
        "updated_at": utc_now(),
        "current_stage": None,
        "stages": [],
        "error": None,
    }

    state_path = run_dir / "run.json"
    _write_json(state_path, run_record)

    try:
        for stage in workflow.stages:
            stage_record = {
                "stage_id": stage.stage_id,
                "description": stage.description,
                "status": "running",
                "started_at": utc_now(),
                "finished_at": None,
                "expected_outputs": list(stage.expected_outputs),
                "verified_outputs": [],
                "logs": {},
                "error": None,
            }

            run_record["current_stage"] = stage.stage_id
            run_record["stages"].append(stage_record)
            run_record["updated_at"] = utc_now()
            _write_json(state_path, run_record)

            try:
                result = _execute_stage(project_root, stage)

                stage_record["logs"] = _save_process_logs(
                    log_dir, stage.stage_id, result
                )

                if result.returncode != 0:
                    raise RuntimeError(
                        f"Stage exited with return code {result.returncode}. "
                        f"Check {stage_record['logs']['stderr_log']}"
                    )

                verified_outputs = []

                for relative_output in stage.expected_outputs:
                    output_path = _safe_path(
                        project_root, relative_output
                    )

                    if not output_path.is_file():
                        raise FileNotFoundError(
                            f"Expected output was not created: "
                            f"{relative_output}"
                        )

                    if output_path.stat().st_size == 0:
                        raise RuntimeError(
                            f"Expected output is empty: {relative_output}"
                        )

                    verified_outputs.append(relative_output)

                stage_record["verified_outputs"] = verified_outputs
                stage_record["status"] = "completed"

            except subprocess.TimeoutExpired as exc:
                stdout = exc.stdout or ""
                stderr = exc.stderr or ""

                if isinstance(stdout, bytes):
                    stdout = stdout.decode(errors="replace")
                if isinstance(stderr, bytes):
                    stderr = stderr.decode(errors="replace")

                (log_dir / f"{stage.stage_id}.stdout.log").write_text(stdout)
                (log_dir / f"{stage.stage_id}.stderr.log").write_text(stderr)

                stage_record["error"] = (
                    f"Stage exceeded its execution timeout."
                )
                stage_record["status"] = "failed"
                raise RuntimeError(stage_record["error"]) from exc

            except Exception as exc:
                stage_record["error"] = str(exc)
                stage_record["status"] = "failed"
                raise

            finally:
                stage_record["finished_at"] = utc_now()
                run_record["updated_at"] = utc_now()
                _write_json(state_path, run_record)

        # Run deterministic scientific validation after all analysis stages.
        validation_started = utc_now()

        validation_stage = {
            "stage_id": "scientific_validation",
            "description": "Validate computational and statistical integrity",
            "status": "running",
            "started_at": validation_started,
            "finished_at": None,
            "expected_outputs": [
                "data/geo/GSE99884/results/validation/scientific_validation.json"
            ],
            "verified_outputs": [],
            "logs": {},
            "error": None,
        }

        run_record["current_stage"] = "scientific_validation"
        run_record["stages"].append(validation_stage)
        run_record["updated_at"] = utc_now()
        _write_json(state_path, run_record)

        try:
            validation_report = validate_and_save(project_root)
            validation_status = validation_report["overall_status"]

            validation_stage["validation_status"] = validation_status
            validation_stage["summary"] = validation_report["summary"]

            validation_output = (
                project_root
                / "data/geo/GSE99884/results/validation/scientific_validation.json"
            )

            if not validation_output.is_file():
                raise FileNotFoundError(
                    "Scientific validation report was not created."
                )

            validation_stage["verified_outputs"] = [
                "data/geo/GSE99884/results/validation/scientific_validation.json"
            ]

            if validation_status == "FAIL":
                validation_stage["status"] = "failed"
                run_record["status"] = "validation_failed"
                run_record["error"] = (
                    "Computational stages completed, but scientific validation failed."
                )
            else:
                validation_stage["status"] = "completed"

                if validation_status == "WARNING":
                    run_record["status"] = "completed_with_warnings"
                else:
                    run_record["status"] = "completed"

        except Exception as exc:
            validation_stage["status"] = "failed"
            validation_stage["error"] = str(exc)
            run_record["status"] = "validation_failed"
            run_record["error"] = (
                "Analysis stages completed, but scientific validation could not finish: "
                + str(exc)
            )

        finally:
            validation_stage["finished_at"] = utc_now()
            run_record["updated_at"] = utc_now()
            _write_json(state_path, run_record)


    except Exception as exc:
        run_record["status"] = "failed"
        run_record["error"] = str(exc)

    finally:
        run_record["current_stage"] = None
        run_record["updated_at"] = utc_now()
        run_record["finished_at"] = utc_now()
        _write_json(state_path, run_record)

    return run_record


def get_execution_status(
    execution_id: str,
    project_root: Path,
) -> dict:
    """Read the persisted status of an execution."""
    project_root = Path(project_root).resolve()

    if (
        not execution_id
        or any(c not in "abcdefghijklmnopqrstuvwxyz"
               "ABCDEFGHIJKLMNOPQRSTUVWXYZ0123456789-_" 
               for c in execution_id)
    ):
        raise ValueError("Invalid execution ID.")

    state_path = (
        project_root / "data" / "workflow_runs" /
        execution_id / "run.json"
    ).resolve()

    if not state_path.is_relative_to(project_root):
        raise ValueError("Invalid execution path.")

    if not state_path.is_file():
        raise FileNotFoundError(
            f"Execution not found: {execution_id}"
        )

    return json.loads(state_path.read_text())
