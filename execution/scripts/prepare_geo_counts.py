from pathlib import Path
from openpyxl import load_workbook
import csv
import math

INPUT = Path("data/geo/GSE99884/GSE99884_counts.xlsx")
OUTPUT = Path("data/geo/GSE99884/processed")

SHEET = "allcounts_DESeq_output"

EXPECTED_SAMPLES = [
    "DMSO_rep1_raw",
    "DMSO_rep2_raw",
    "CQ_rep1_raw",
    "CQ_rep2_raw",
    "11_rep1_raw",
    "11_rep2_raw",
    "10{3,3,1}_rep1_raw",
    "10{3,3,1}_rep2_raw",
]

SAMPLE_CONDITIONS = {
    "DMSO_rep1_raw": "DMSO_control",
    "DMSO_rep2_raw": "DMSO_control",
    "CQ_rep1_raw": "Clioquinol",
    "CQ_rep2_raw": "Clioquinol",
    "11_rep1_raw": "Inactive_analogue",
    "11_rep2_raw": "Inactive_analogue",
    "10{3,3,1}_rep1_raw": "Active_DHPM_thione",
    "10{3,3,1}_rep2_raw": "Active_DHPM_thione",
}


def main():
    if not INPUT.exists():
        raise FileNotFoundError(f"Workbook not found: {INPUT}")

    OUTPUT.mkdir(parents=True, exist_ok=True)

    wb = load_workbook(INPUT, read_only=True, data_only=True)

    try:
        if SHEET not in wb.sheetnames:
            raise ValueError(f"Worksheet not found: {SHEET}")

        ws = wb[SHEET]

        headers = [
            ws.cell(row=2, column=col).value
            for col in range(1, 10)
        ]

        if headers[0] != "feature.IDs":
            raise ValueError(
                f"Unexpected gene ID header: {headers[0]}"
            )

        actual_samples = headers[1:]

        if actual_samples != EXPECTED_SAMPLES:
            raise ValueError(
                "Raw-count sample headers do not match expectations.\n"
                f"Found: {actual_samples}"
            )

        gene_ids = []
        count_rows = []
        seen_genes = set()

        for row_number, row in enumerate(
            ws.iter_rows(
                min_row=3,
                max_col=9,
                values_only=True
            ),
            start=3
        ):
            gene_id = row[0]

            if gene_id is None:
                continue

            gene_id = str(gene_id).strip()

            if not gene_id:
                raise ValueError(
                    f"Empty gene ID at Excel row {row_number}"
                )

            if gene_id in seen_genes:
                raise ValueError(
                    f"Duplicate gene ID: {gene_id}"
                )

            seen_genes.add(gene_id)

            counts = []

            for sample, value in zip(EXPECTED_SAMPLES, row[1:]):
                if value is None:
                    raise ValueError(
                        f"Missing count: {gene_id}, {sample}"
                    )

                if isinstance(value, bool):
                    raise ValueError(
                        f"Invalid boolean count: {gene_id}, {sample}"
                    )

                try:
                    numeric_value = float(value)
                except (TypeError, ValueError):
                    raise ValueError(
                        f"Non-numeric count: {gene_id}, {sample}: {value}"
                    )

                if not math.isfinite(numeric_value):
                    raise ValueError(
                        f"Non-finite count: {gene_id}, {sample}"
                    )

                if numeric_value < 0:
                    raise ValueError(
                        f"Negative count: {gene_id}, {sample}"
                    )

                if not numeric_value.is_integer():
                    raise ValueError(
                        f"Non-integer raw count: "
                        f"{gene_id}, {sample}: {value}"
                    )

                counts.append(int(numeric_value))

            gene_ids.append(gene_id)
            count_rows.append(counts)

    finally:
        wb.close()

    counts_path = OUTPUT / "raw_counts.tsv"
    metadata_path = OUTPUT / "sample_metadata.tsv"

    with counts_path.open("w", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t")
        writer.writerow(["gene_id"] + EXPECTED_SAMPLES)

        for gene_id, counts in zip(gene_ids, count_rows):
            writer.writerow([gene_id] + counts)

    with metadata_path.open("w", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t")
        writer.writerow(["sample_id", "condition"])

        for sample in EXPECTED_SAMPLES:
            writer.writerow([
                sample,
                SAMPLE_CONDITIONS[sample]
            ])

    print("Preprocessing successful.")
    print(f"Genes extracted: {len(gene_ids)}")
    print(f"Samples extracted: {len(EXPECTED_SAMPLES)}")
    print(f"Count matrix: {counts_path}")
    print(f"Sample metadata: {metadata_path}")

    print("\nSample conditions:")
    for sample, condition in SAMPLE_CONDITIONS.items():
        print(f"  {sample}: {condition}")


if __name__ == "__main__":
    main()
