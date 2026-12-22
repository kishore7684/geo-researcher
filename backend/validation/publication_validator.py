"""Deterministic reconstruction of published expression results."""

import json
from datetime import datetime, timezone
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.optimize import linear_sum_assignment


def _finding(check, status, message, evidence=None):
    return {
        "check": check,
        "status": status,
        "message": message,
        "evidence": evidence or {},
    }


def _read_tsv(path):
    path = Path(path)
    if not path.is_file():
        raise FileNotFoundError(f"Input file not found: {path}")
    return pd.read_csv(path, sep="\t")


def _validate_columns(df, required, label):
    missing = sorted(set(required) - set(df.columns))
    if missing:
        raise ValueError(
            f"{label} is missing required columns: {missing}"
        )


def _direction(score, tolerance=0.0):
    if score > tolerance:
        return "up"
    if score < -tolerance:
        return "down"
    return "no_change"


def reconstruct_publication(
    expression,
    published,
    control_column,
    treatment_column,
    gene_column="gene_symbol",
    published_score_column="published_score",
    published_direction_column="published_direction",
    refseq_column="refseq_id",
    pseudocount=1.0,
    tolerance=1e-6,
):
    """
    Reconstruct published scores from an expression matrix.

    Repeated gene symbols are matched one-to-one using minimum
    absolute score difference within each gene symbol.

    This is score-assisted matching, not independent identifier
    matching. The report explicitly records this limitation.
    """

    findings = []

    if pseudocount <= 0:
        raise ValueError("Pseudocount must be greater than zero.")

    if tolerance < 0:
        raise ValueError("Tolerance cannot be negative.")

    _validate_columns(
        expression,
        [gene_column, control_column, treatment_column],
        "Expression matrix",
    )
    _validate_columns(
        published,
        [gene_column, published_score_column],
        "Published table",
    )

    expression = expression.copy().reset_index(drop=False)
    published = published.copy().reset_index(drop=False)

    expression.rename(
        columns={"index": "source_expression_row"},
        inplace=True,
    )
    published.rename(
        columns={"index": "source_published_row"},
        inplace=True,
    )

    # Normalize identifiers without silently changing their spelling.
    expression[gene_column] = (
        expression[gene_column].astype("string").str.strip()
    )
    published[gene_column] = (
        published[gene_column].astype("string").str.strip()
    )

    control = pd.to_numeric(
        expression[control_column], errors="coerce"
    )
    treatment = pd.to_numeric(
        expression[treatment_column], errors="coerce"
    )
    published_scores = pd.to_numeric(
        published[published_score_column], errors="coerce"
    )

    invalid_expression = (
        control.isna()
        | treatment.isna()
        | ~np.isfinite(control)
        | ~np.isfinite(treatment)
        | (control < 0)
        | (treatment < 0)
    )

    invalid_published = (
        published_scores.isna()
        | ~np.isfinite(published_scores)
    )

    invalid_symbols = (
        expression[gene_column].isna()
        | expression[gene_column].eq("")
    ) | False

    invalid_published_symbols = (
        published[gene_column].isna()
        | published[gene_column].eq("")
    )

    if invalid_expression.any():
        raise ValueError(
            f"Expression matrix has {int(invalid_expression.sum())} "
            "invalid, non-finite, or negative expression records."
        )

    if invalid_published.any():
        raise ValueError(
            f"Published table has {int(invalid_published.sum())} "
            "invalid numerical scores."
        )

    if invalid_symbols.any() or invalid_published_symbols.any():
        raise ValueError("Missing or empty gene symbols detected.")

    expression["reconstructed_score"] = np.log2(
        (treatment + pseudocount) /
        (control + pseudocount)
    )

    published["_numeric_score"] = published_scores

    matched = []
    unmatched = []
    used_expression_rows = set()

    for gene, pub_group in published.groupby(
        gene_column, sort=False
    ):
        expr_group = expression[
            expression[gene_column] == gene
        ]

        if expr_group.empty:
            for _, pub_row in pub_group.iterrows():
                unmatched.append({
                    "gene_symbol": str(gene),
                    "published_score": float(
                        pub_row["_numeric_score"]
                    ),
                    "published_row": int(
                        pub_row["source_published_row"]
                    ),
                    "reason": "missing_from_expression_matrix",
                })
            continue

        pub_values = pub_group["_numeric_score"].to_numpy(
            dtype=float
        )
        expr_values = expr_group[
            "reconstructed_score"
        ].to_numpy(dtype=float)

        cost = np.abs(
            pub_values[:, None] - expr_values[None, :]
        )

        pub_indices, expr_indices = linear_sum_assignment(cost)

        assigned_pub = set()

        for p_idx, e_idx in zip(pub_indices, expr_indices):
            p_row = pub_group.iloc[p_idx]
            e_row = expr_group.iloc[e_idx]

            pub_score = float(p_row["_numeric_score"])
            reconstructed = float(e_row["reconstructed_score"])
            difference = abs(pub_score - reconstructed)

            record = {
                "gene_symbol": str(gene),
                "published_score": pub_score,
                "reconstructed_score": reconstructed,
                "absolute_difference": difference,
                "within_tolerance": difference <= tolerance,
                "published_row": int(
                    p_row["source_published_row"]
                ),
                "expression_row": int(
                    e_row["source_expression_row"]
                ),
                "reconstructed_direction": _direction(
                    reconstructed
                ),
            }

            if published_direction_column in published.columns:
                record["published_direction"] = str(
                    p_row[published_direction_column]
                ).strip().lower()
                record["direction_agreement"] = (
                    record["published_direction"]
                    == record["reconstructed_direction"]
                )

            if refseq_column in expression.columns:
                record["refseq_id"] = (
                    None if pd.isna(e_row[refseq_column])
                    else str(e_row[refseq_column])
                )

            matched.append(record)
            assigned_pub.add(p_idx)
            used_expression_rows.add(
                int(e_row["source_expression_row"])
            )

        for p_idx, (_, p_row) in enumerate(
            pub_group.iterrows()
        ):
            if p_idx not in assigned_pub:
                unmatched.append({
                    "gene_symbol": str(gene),
                    "published_score": float(
                        p_row["_numeric_score"]
                    ),
                    "published_row": int(
                        p_row["source_published_row"]
                    ),
                    "reason": "no_unique_expression_row_available",
                })

    matches = pd.DataFrame(matched)
    unmatched_df = pd.DataFrame(unmatched)

    match_count = len(matches)
    published_count = len(published)

    within_count = (
        int(matches["within_tolerance"].sum())
        if match_count else 0
    )

    outside_count = match_count - within_count

    direction_agreements = None
    if (
        match_count
        and "direction_agreement" in matches.columns
    ):
        direction_agreements = int(
            matches["direction_agreement"].sum()
        )

    conflicting_published_symbols = 0
    if published_direction_column in published.columns:
        direction_counts = (
            published.groupby(gene_column)[
                published_direction_column
            ].nunique()
        )
        conflicting_published_symbols = int(
            (direction_counts > 1).sum()
        )

    findings.append(_finding(
        "input_integrity",
        "PASS",
        "Input files passed basic structural and numeric checks.",
        {
            "published_records": published_count,
            "expression_records": len(expression),
            "invalid_expression_records": 0,
            "invalid_published_scores": 0,
        },
    ))

    findings.append(_finding(
        "score_reconstruction",
        "PASS" if outside_count == 0 and len(unmatched_df) == 0 else "WARNING",
        "Published scores compared with reconstructed expression scores.",
        {
            "formula": (
                "log2((treatment_expression + pseudocount) / "
                "(control_expression + pseudocount))"
            ),
            "control_column": control_column,
            "treatment_column": treatment_column,
            "pseudocount": pseudocount,
            "tolerance": tolerance,
            "matched_records": match_count,
            "within_tolerance": within_count,
            "outside_tolerance": outside_count,
            "unmatched_records": len(unmatched_df),
        },
    ))

    findings.append(_finding(
        "matching_method",
        "WARNING",
        "Repeated symbols were assigned one-to-one using minimum "
        "absolute score difference. This is score-assisted matching, "
        "not independent identifier-level validation.",
        {
            "method": "Hungarian assignment within gene symbol",
            "matching_key": gene_column,
            "independent_refseq_verification": False,
        },
    ))

    if conflicting_published_symbols:
        findings.append(_finding(
            "duplicate_gene_directions",
            "WARNING",
            "Some published gene symbols have records with conflicting "
            "directions. Preserve these as separate feature-level records.",
            {
                "conflicting_symbols": conflicting_published_symbols,
            },
        ))

    report = {
        "validation_id": "publication_reconstruction_v1",
        "validated_at": datetime.now(timezone.utc).isoformat(),
        "overall_status": (
            "WARNING"
            if unmatched or outside_count or conflicting_published_symbols
            else "PASS"
        ),
        "summary": {
            "published_records": published_count,
            "matched_records": match_count,
            "matched_within_tolerance": within_count,
            "unmatched_records": len(unmatched_df),
            "outside_tolerance": outside_count,
            "reconstruction_rate_percent": round(
                100 * within_count / published_count, 4
            ) if published_count else 0,
            "direction_agreements": direction_agreements,
            "conflicting_published_symbols": (
                conflicting_published_symbols
            ),
        },
        "findings": findings,
        "matching_method": (
            "One-to-one minimum absolute score difference "
            "within gene symbol; score-assisted."
        ),
        "limitations": [
            "The published table does not provide RefSeq identifiers.",
            "Score-assisted matching is not independent identifier matching.",
            "Numerical reconstruction does not establish biological correctness.",
            "No statistical significance can be inferred from this comparison.",
        ],
        "matches": matched,
        "unmatched": unmatched,
    }

    return report


def validate_publication_files(
    expression_path,
    published_path,
    control_column,
    treatment_column,
    pseudocount=1.0,
    tolerance=1e-6,
):
    expression = _read_tsv(expression_path)
    published = _read_tsv(published_path)

    return reconstruct_publication(
        expression=expression,
        published=published,
        control_column=control_column,
        treatment_column=treatment_column,
        pseudocount=pseudocount,
        tolerance=tolerance,
    )


def save_report(report, output_path):
    output_path = Path(output_path)
    output_path.parent.mkdir(parents=True, exist_ok=True)

    output_path.write_text(
        json.dumps(report, indent=2, allow_nan=False)
    )

    return str(output_path)
