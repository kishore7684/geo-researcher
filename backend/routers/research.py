from fastapi import APIRouter, HTTPException
from pydantic import BaseModel

from backend.services.geo_service import fetch_geo_metadata
from backend.services.research_service import (
    generate_research_options,
    validate_options_against_metadata
)

router = APIRouter(
    prefix="/api/research",
    tags=["research"]
)


class ResearchOptionsRequest(BaseModel):
    accession: str


@router.post("/options")
def get_research_options(request: ResearchOptionsRequest):

    accession = request.accession.strip().upper()

    metadata = fetch_geo_metadata(accession)

    if "error" in metadata:
        raise HTTPException(
            status_code=404,
            detail=metadata["error"]
        )

    try:
        options = generate_research_options(metadata)

    except ValueError as exc:
        raise HTTPException(
            status_code=502,
            detail=str(exc)
        ) from exc

    options = validate_options_against_metadata(
        options,
        metadata
    )

    feasible = [
        option for option in options
        if option.get("feasible") is True
    ]

    infeasible = [
        option for option in options
        if option.get("feasible") is False
    ]

    return {
        "accession": accession,
        "technology": metadata.get("technology"),
        "sample_count": metadata.get("sample_count"),
        "feasible_analyses": feasible,
        "infeasible_analyses": infeasible,
        "total": len(options)
    }
