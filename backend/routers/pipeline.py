from pathlib import Path
from uuid import uuid4
from typing import Optional

from fastapi import APIRouter, BackgroundTasks, HTTPException, status
from pydantic import BaseModel

from backend.services.geo_service import fetch_geo_metadata
from backend.services.pipeline_service import generate_pipeline
from backend.services.research_service import (
    generate_research_options,
    validate_options_against_metadata,
)
from backend.execution.workflow_registry import get_workflow
from backend.services.workflow_service import (
    run_workflow,
    get_execution_status,
)

router = APIRouter(prefix="/api/pipeline", tags=["pipeline"])

# Resolve the project root from this router's location.
PROJECT_ROOT = Path(__file__).resolve().parents[2]

# First supported executable benchmark workflow.
BENCHMARK_WORKFLOW_ID = "bulk_rnaseq_deseq2"


class PipelineRequest(BaseModel):
    accession: str
    analysis_id: str
    custom_objective: Optional[str] = None


class ExecuteWorkflowRequest(BaseModel):
    accession: str


@router.post("/plan")
def plan_pipeline(request: PipelineRequest):

    # Fetch metadata.
    metadata = fetch_geo_metadata(request.accession)
    if "error" in metadata:
        raise HTTPException(status_code=404, detail=metadata["error"])

    # Get research options.
    options = generate_research_options(metadata)
    options = validate_options_against_metadata(options, metadata)

    # Find selected option.
    selected = None
    for opt in options:
        if opt.get("id") == request.analysis_id:
            selected = opt
            break

    # Handle custom objective.
    if not selected and request.custom_objective:
        selected = {
            "id": "custom",
            "title": "Custom Analysis",
            "question": request.custom_objective,
            "required_data": [],
            "expected_outputs": [],
        }

    if not selected:
        raise HTTPException(
            status_code=404,
            detail=f"Analysis '{request.analysis_id}' not found for this dataset",
        )

    if not selected.get("feasible", True) and request.analysis_id != "custom":
        raise HTTPException(
            status_code=400,
            detail=f"Analysis not feasible: {selected.get('feasibility_reason')}",
        )

    # Generate pipeline plan.
    pipeline = generate_pipeline(metadata, selected)

    if "error" in pipeline:
        raise HTTPException(status_code=500, detail=pipeline["error"])

    return {
        "accession": request.accession,
        "selected_analysis": selected,
        "pipeline": pipeline,
    }


@router.post("/execute", status_code=status.HTTP_202_ACCEPTED)
def execute_pipeline(
    request: ExecuteWorkflowRequest,
    background_tasks: BackgroundTasks,
):
    """
    Start the registered GSE99884 benchmark workflow.

    This endpoint does not accept arbitrary scripts or Docker commands.
    """

    accession = request.accession.strip().upper()

    try:
        workflow = get_workflow(BENCHMARK_WORKFLOW_ID)
    except ValueError as exc:
        raise HTTPException(status_code=500, detail=str(exc))

    if accession != workflow.accession:
        raise HTTPException(
            status_code=400,
            detail=(
                f"The current executable benchmark supports "
                f"{workflow.accession} only. "
                f"Received: {accession}"
            ),
        )

    execution_id = uuid4().hex

    # Schedule the registered workflow after the HTTP response.
    background_tasks.add_task(
        run_workflow,
        workflow.workflow_id,
        execution_id,
        PROJECT_ROOT,
    )

    return {
        "message": "Workflow execution accepted.",
        "execution_id": execution_id,
        "workflow_id": workflow.workflow_id,
        "accession": workflow.accession,
        "status": "queued",
        "status_endpoint": (
            f"/api/pipeline/status/{execution_id}"
        ),
    }


@router.get("/status/{execution_id}")
def pipeline_execution_status(execution_id: str):
    """Retrieve persisted execution and stage status."""

    try:
        return get_execution_status(
            execution_id,
            PROJECT_ROOT,
        )

    except FileNotFoundError:
        raise HTTPException(
            status_code=404,
            detail="Execution not found.",
        )

    except ValueError as exc:
        raise HTTPException(
            status_code=400,
            detail=str(exc),
        )
