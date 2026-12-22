import pandas as pd
from pathlib import Path

BASE = Path("data/geo/GSE99884")
PROCESSED = BASE / "processed"
RESULTS = BASE / "results"

annotation_file = PROCESSED / "SGD_features.tab"
de_file = RESULTS / "Clioquinol_vs_DMSO.tsv"

# SGD annotation columns
annotations = pd.read_csv(
    annotation_file,
    sep="\t",
    header=None,
    dtype=str
)

# Use ORF records only
orf = annotations[annotations[1] == "ORF"].copy()

mapping = orf[[3, 4, 15]].copy()
mapping.columns = [
    "gene_id",
    "standard_name",
    "description"
]

mapping["gene_id"] = mapping["gene_id"].str.strip()
mapping["standard_name"] = mapping["standard_name"].str.strip()

# Remove records without systematic IDs
mapping = mapping.dropna(subset=["gene_id"])
mapping = mapping[mapping["gene_id"] != ""]

# Check systematic ID uniqueness
duplicates = mapping[mapping.duplicated("gene_id", keep=False)]

print("Duplicate systematic IDs:", len(duplicates))

mapping = mapping.drop_duplicates("gene_id", keep="first")

# Save complete ORF annotation mapping
mapping.to_csv(
    PROCESSED / "yeast_gene_mapping.tsv",
    sep="\t",
    index=False
)

# Load DESeq2 results
de = pd.read_csv(de_file, sep="\t")

# Merge annotations into DESeq2 results
merged = de.merge(
    mapping[["gene_id", "standard_name", "description"]],
    on="gene_id",
    how="left"
)

total = len(merged)
mapped = merged["standard_name"].notna() & (
    merged["standard_name"].str.strip() != ""
)

print("\n========== MAPPING SUMMARY ==========")
print("DESeq2 genes:", total)
print("Mapped genes:", int(mapped.sum()))
print("Unmapped genes:", int((~mapped).sum()))
print("Mapping percentage:", round(mapped.mean() * 100, 2), "%")

# Check duplicate standard names
mapped_df = merged[mapped].copy()

duplicate_names = mapped_df[
    mapped_df.duplicated("standard_name", keep=False)
]

print("Genes with duplicated standard names:", len(duplicate_names))

# Export complete annotated DESeq2 results
merged.to_csv(
    RESULTS / "Clioquinol_vs_DMSO_annotated.tsv",
    sep="\t",
    index=False
)

# Export unmapped genes for inspection
merged[~mapped].to_csv(
    RESULTS / "unmapped_yeast_genes.tsv",
    sep="\t",
    index=False
)

# Remove missing names and ambiguous duplicate symbols
# before creating the GSEA ranking file.
unique = mapped_df[
    ~mapped_df["standard_name"].isin(
        duplicate_names["standard_name"]
    )
].copy()

ranking = unique[["standard_name", "stat"]].copy()
ranking = ranking.dropna(subset=["stat"])
ranking = ranking.sort_values("stat", ascending=False)

ranking.to_csv(
    RESULTS / "Clioquinol_vs_DMSO_ranked_symbols.tsv",
    sep="\t",
    header=False,
    index=False
)

print("\nUnique mapped genes for GSEA:", len(ranking))

print("\nFive verified gene mappings:")
print(
    merged[
        merged["gene_id"].isin([
            "YHL047C",
            "YOR382W",
            "YOR383C",
            "YLR136C",
            "YOR384W"
        ])
    ][["gene_id", "standard_name", "description"]]
    .to_string(index=False)
)

print("\nTop 10 mapped ranked genes:")
print(ranking.head(10).to_string(index=False))

print("\nFiles created:")
print("yeast_gene_mapping.tsv")
print("Clioquinol_vs_DMSO_annotated.tsv")
print("unmapped_yeast_genes.tsv")
print("Clioquinol_vs_DMSO_ranked_symbols.tsv")
