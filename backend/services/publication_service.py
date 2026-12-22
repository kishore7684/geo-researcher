from io import BytesIO

import pandas as pd

from backend.validation.publication_validator import (
    reconstruct_publication,
)


MAX_FILE_SIZE = 25 * 1024 * 1024  # 25 MB per file


def _parse_tsv(content: bytes, label: str) -> pd.DataFrame:
    if not content:
        raise ValueError(f"{label} is empty.")

    try:
        df = pd.read_csv(BytesIO(content), sep="\t")
    except (UnicodeDecodeError, pd.errors.ParserError) as exc:
        raise ValueError(
            f"{label} is not a valid UTF-8 TSV file: {exc}"
        ) from exc

    if df.empty:
        raise ValueError(f"{label} contains no data rows.")

    return df


def validate_uploaded_publication(
    expression_content: bytes,
    published_content: bytes,
    control_column: str,
    treatment_column: str,
    pseudocount: float = 1.0,
    tolerance: float = 1e-6,
):
    if len(expression_content) > MAX_FILE_SIZE:
        raise ValueError("Expression file exceeds the 25 MB limit.")

    if len(published_content) > MAX_FILE_SIZE:
        raise ValueError("Published-results file exceeds the 25 MB limit.")

    expression = _parse_tsv(
        expression_content,
        "Expression matrix",
    )
    published = _parse_tsv(
        published_content,
        "Published-results table",
    )

    return reconstruct_publication(
        expression=expression,
        published=published,
        control_column=control_column,
        treatment_column=treatment_column,
        pseudocount=pseudocount,
        tolerance=tolerance,
    )
