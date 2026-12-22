from fastapi import APIRouter, File, Form, HTTPException, UploadFile

from backend.services.publication_service import (
    MAX_FILE_SIZE,
    validate_uploaded_publication,
)

router = APIRouter(
    prefix="/api/publication",
    tags=["publication"],
)


@router.post("/validate")
async def validate_publication(
    expression_file: UploadFile = File(...),
    published_file: UploadFile = File(...),
    control_column: str = Form(...),
    treatment_column: str = Form(...),
    pseudocount: float = Form(1.0),
    tolerance: float = Form(1e-6),
):
    if not expression_file.filename or not published_file.filename:
        raise HTTPException(
            status_code=400,
            detail="Both input files must have filenames.",
        )

    if pseudocount <= 0:
        raise HTTPException(
            status_code=400,
            detail="Pseudocount must be greater than zero.",
        )

    if tolerance < 0:
        raise HTTPException(
            status_code=400,
            detail="Tolerance cannot be negative.",
        )

    try:
        expression_content = await expression_file.read(
            MAX_FILE_SIZE + 1
        )
        published_content = await published_file.read(
            MAX_FILE_SIZE + 1
        )

        report = validate_uploaded_publication(
            expression_content=expression_content,
            published_content=published_content,
            control_column=control_column,
            treatment_column=treatment_column,
            pseudocount=pseudocount,
            tolerance=tolerance,
        )

        return report

    except ValueError as exc:
        raise HTTPException(
            status_code=422,
            detail=str(exc),
        ) from exc

    except Exception as exc:
        raise HTTPException(
            status_code=500,
            detail="Publication validation failed unexpectedly.",
        ) from exc

    finally:
        await expression_file.close()
        await published_file.close()
