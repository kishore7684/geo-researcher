import json
from pathlib import Path
from datetime import datetime, timezone

import numpy as np
import pandas as pd


def finding(check, level, message, evidence=None):
    return {
        "check": check,
        "status": level,
        "message": message,
        "evidence": evidence or {},
    }


def validate_gse99884(project_root):
    root = Path(project_root).resolve()
    base = root / "data/geo/GSE99884"
    results = base / "results"
    findings = []

    def add(check, level, message, evidence=None):
        findings.append(finding(check, level, message, evidence))

    paths = {
        "counts": base / "processed/raw_counts.tsv",
        "metadata": base / "processed/sample_metadata.tsv",
        "de": results / "Clioquinol_vs_DMSO.tsv",
        "ranking": results / "Clioquinol_vs_DMSO_ranked_symbols.tsv",
        "go": results / "GSEA/GO_BP_GSEA.tsv",
        "kegg": results / "GSEA/KEGG_GSEA.tsv",
    }

    missing = [name for name, path in paths.items() if not path.is_file()]
    if missing:
        add("required_files", "FAIL", "Required files are missing.", {"missing": missing})
        return make_report(findings)

    add("required_files", "PASS", "All required files exist.")

    # Raw count validation
    try:
        counts = pd.read_csv(paths["counts"], sep="\t")
        samples = [c for c in counts.columns if c != "gene_id"]
        values = counts[samples].apply(pd.to_numeric, errors="coerce")

        evidence = {
            "genes": len(counts),
            "samples": len(samples),
            "duplicate_gene_ids": int(counts["gene_id"].duplicated().sum()),
            "missing_values": int(values.isna().sum().sum()),
            "negative_counts": int((values < 0).sum().sum()),
            "non_integer_counts": int(((values % 1) != 0).sum().sum()),
        }

        invalid = any(evidence[k] for k in (
            "duplicate_gene_ids", "missing_values",
            "negative_counts", "non_integer_counts"
        ))

        add(
            "raw_counts",
            "FAIL" if invalid or not samples else "PASS",
            "Raw count integrity check.",
            evidence,
        )
    except Exception as exc:
        add("raw_counts", "FAIL", str(exc))
        samples = []

    # Metadata validation
    try:
        metadata = pd.read_csv(paths["metadata"], sep="\t")

        required = {"sample_id", "condition"}
        if not required.issubset(metadata.columns):
            raise ValueError("Required metadata columns are missing.")

        count_ids = set(samples)
        metadata_ids = set(metadata["sample_id"].astype(str))

        evidence = {
            "metadata_samples": len(metadata),
            "duplicate_sample_ids": int(metadata["sample_id"].duplicated().sum()),
            "missing_values": int(metadata[["sample_id", "condition"]].isna().sum().sum()),
            "unmatched_count_samples": sorted(count_ids - metadata_ids),
            "unmatched_metadata_samples": sorted(metadata_ids - count_ids),
            "replicates_per_condition": {
                str(k): int(v)
                for k, v in metadata["condition"].value_counts().items()
            },
        }

        invalid = (
            evidence["duplicate_sample_ids"] > 0
            or evidence["missing_values"] > 0
            or bool(evidence["unmatched_count_samples"])
            or bool(evidence["unmatched_metadata_samples"])
            or len(metadata) != len(samples)
        )

        add(
            "sample_metadata",
            "FAIL" if invalid else "PASS",
            "Sample metadata compared with count matrix.",
            evidence,
        )

        if len(metadata) and metadata["condition"].value_counts().min() < 3:
            add(
                "replicate_count",
                "WARNING",
                "Fewer than three biological replicates in at least one condition. Statistical power is limited.",
                evidence["replicates_per_condition"],
            )
    except Exception as exc:
        add("sample_metadata", "FAIL", str(exc))

    # Differential expression validation
    try:
        de = pd.read_csv(paths["de"], sep="\t")
        required = {
            "gene_id", "baseMean", "log2FoldChange",
            "lfcSE", "stat", "pvalue", "padj"
        }

        if not required.issubset(de.columns):
            raise ValueError("Required DESeq2 columns are missing.")

        numeric = de[
            ["baseMean", "log2FoldChange", "lfcSE", "stat", "pvalue"]
        ].apply(pd.to_numeric, errors="coerce")

        padj = pd.to_numeric(de["padj"], errors="coerce")

        evidence = {
            "genes": len(de),
            "duplicate_gene_ids": int(de["gene_id"].duplicated().sum()),
            "invalid_core_statistics": int(numeric.isna().sum().sum()),
            "nonfinite_core_statistics": int(
                (~np.isfinite(numeric.to_numpy())).sum()
            ),
            "invalid_pvalues": int(
                ((numeric["pvalue"] < 0) | (numeric["pvalue"] > 1)).sum()
            ),
            "invalid_adjusted_pvalues": int(
                ((padj.dropna() < 0) | (padj.dropna() > 1)).sum()
            ),
            "missing_adjusted_pvalues": int(padj.isna().sum()),
            "significant_at_fdr_0_05": int((padj < 0.05).sum()),
        }

        invalid = any([
            evidence["duplicate_gene_ids"],
            evidence["invalid_core_statistics"],
            evidence["nonfinite_core_statistics"],
            evidence["invalid_pvalues"],
            evidence["invalid_adjusted_pvalues"],
        ])

        add(
            "differential_expression",
            "FAIL" if invalid else "PASS",
            "DESeq2 statistics checked for validity.",
            evidence,
        )

        if evidence["missing_adjusted_pvalues"]:
            add(
                "missing_adjusted_pvalues",
                "WARNING",
                "Missing adjusted p-values may result from DESeq2 independent filtering. Inspect filtering metadata.",
                {"count": evidence["missing_adjusted_pvalues"]},
            )
    except Exception as exc:
        add("differential_expression", "FAIL", str(exc))

    # Ranked gene list validation: intentionally headerless
    try:
        ranking = pd.read_csv(paths["ranking"], sep="\t", header=None)

        if ranking.shape[1] != 2:
            raise ValueError("Expected two columns in ranked gene list.")

        genes = ranking.iloc[:, 0].astype(str).str.strip()
        scores = pd.to_numeric(ranking.iloc[:, 1], errors="coerce")

        evidence = {
            "genes": len(ranking),
            "duplicate_symbols": int(genes.duplicated().sum()),
            "invalid_scores": int(scores.isna().sum()),
            "nonfinite_scores": int((~np.isfinite(scores.dropna())).sum()),
            "descending_order": bool(scores.is_monotonic_decreasing),
            "first_gene": genes.iloc[0] if len(genes) else None,
        }

        invalid = (
            len(ranking) == 0
            or evidence["duplicate_symbols"] > 0
            or evidence["invalid_scores"] > 0
            or evidence["nonfinite_scores"] > 0
            or not evidence["descending_order"]
        )

        add(
            "ranked_gene_list",
            "FAIL" if invalid else "PASS",
            "Ranked gene list integrity checked.",
            evidence,
        )
    except Exception as exc:
        add("ranked_gene_list", "FAIL", str(exc))

    # GSEA validation
    for label in ("go", "kegg"):
        try:
            gsea = pd.read_csv(paths[label], sep="\t")
            required = {"Term", "NES", "NOM p-val", "FDR q-val", "Lead_genes"}

            if not required.issubset(gsea.columns):
                raise ValueError("Required GSEA columns are missing.")

            numeric = gsea[
                ["NES", "NOM p-val", "FDR q-val"]
            ].apply(pd.to_numeric, errors="coerce")

            p_columns = ["NOM p-val", "FDR q-val"]

            evidence = {
                "pathways": len(gsea),
                "invalid_statistics": int(numeric.isna().sum().sum()),
                "out_of_range_pvalues": int(
                    ((numeric[p_columns] < 0) | (numeric[p_columns] > 1)).sum().sum()
                ),
                "zero_nominal_pvalues": int((numeric["NOM p-val"] == 0).sum()),
                "zero_fdr_values": int((numeric["FDR q-val"] == 0).sum()),
            }

            invalid = (
                len(gsea) == 0
                or evidence["invalid_statistics"] > 0
                or evidence["out_of_range_pvalues"] > 0
            )

            add(
                f"{label}_gsea",
                "FAIL" if invalid else "PASS",
                "GSEA output integrity checked.",
                evidence,
            )

            if evidence["zero_nominal_pvalues"] or evidence["zero_fdr_values"]:
                add(
                    f"{label}_zero_pvalues",
                    "WARNING",
                    "Zero empirical p-values/q-values must not be interpreted as literal zero probability. Check permutation resolution.",
                    evidence,
                )
        except Exception as exc:
            add(f"{label}_gsea", "FAIL", str(exc))

    return make_report(findings)


def make_report(findings):
    statuses = [x["status"] for x in findings]

    overall = (
        "FAIL" if "FAIL" in statuses
        else "WARNING" if "WARNING" in statuses
        else "PASS"
    )

    return {
        "validation_id": "gse99884_bulk_rnaseq_v1",
        "validated_at": datetime.now(timezone.utc).isoformat(),
        "overall_status": overall,
        "summary": {
            "passed": statuses.count("PASS"),
            "warnings": statuses.count("WARNING"),
            "failed": statuses.count("FAIL"),
        },
        "findings": findings,
        "scope_note": (
            "This validates file integrity and selected statistical properties. "
            "It does not establish biological correctness or causality."
        ),
    }


def validate_and_save(project_root):
    root = Path(project_root).resolve()
    report = validate_gse99884(root)

    output_dir = (
        root / "data/geo/GSE99884/results/validation"
    )
    output_dir.mkdir(parents=True, exist_ok=True)

    output_path = output_dir / "scientific_validation.json"
    output_path.write_text(json.dumps(report, indent=2))

    report["report_path"] = str(output_path)
    return report


if __name__ == "__main__":
    root = Path(__file__).resolve().parents[2]
    print(json.dumps(validate_and_save(root), indent=2))
