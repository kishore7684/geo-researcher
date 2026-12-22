import os
import pandas as pd
import numpy as np
import gseapy as gp
import matplotlib.pyplot as plt

BASE = "data/geo/GSE99884/results"
INPUT = os.path.join(
    BASE, "Clioquinol_vs_DMSO_ranked_symbols.tsv"
)
OUTPUT = os.path.join(BASE, "GSEA")

os.makedirs(OUTPUT, exist_ok=True)

# ----------------------------------------
# 1. Load mapped gene ranking
# ----------------------------------------

ranking = pd.read_csv(
    INPUT,
    sep="\t",
    header=None,
    names=["gene", "stat"]
)

ranking["gene"] = ranking["gene"].astype(str).str.strip()
ranking["stat"] = pd.to_numeric(
    ranking["stat"], errors="coerce"
)

ranking = ranking.replace(
    [np.inf, -np.inf], np.nan
).dropna()

ranking = ranking[
    (ranking["gene"] != "") &
    (ranking["gene"] != "nan")
]

ranking = ranking.drop_duplicates("gene")
ranking = ranking.sort_values("stat", ascending=False)

print("Mapped genes in ranking:", len(ranking))
print("Positive:", (ranking["stat"] > 0).sum())
print("Negative:", (ranking["stat"] < 0).sum())

# ----------------------------------------
# 2. Define yeast gene-set libraries
# ----------------------------------------

libraries = {
    "GO_BP": "GO_Biological_Process_2018",
    "KEGG": "KEGG_2019"
}

for label, library_name in libraries.items():

    print("\n" + "=" * 65)
    print("Running:", library_name)
    print("=" * 65)

    gene_sets = gp.get_library(
        name=library_name,
        organism="Yeast"
    )

    library_genes = set()

    for genes in gene_sets.values():
        library_genes.update(
            str(g).strip() for g in genes
        )

    overlap = set(ranking["gene"]).intersection(
        library_genes
    )

    print("Gene sets retrieved:", len(gene_sets))
    print("Genes recognized by library:", len(overlap))
    print(
        "Ranking overlap:",
        round(100 * len(overlap) / len(ranking), 2),
        "%"
    )

    if len(overlap) < 100:
        raise ValueError(
            "Insufficient gene-set overlap. "
            "Do not interpret this analysis."
        )

    # ------------------------------------
    # 3. Run pre-ranked GSEA
    # ------------------------------------

    result = gp.prerank(
        rnk=ranking[["gene", "stat"]],
        gene_sets=gene_sets,
        min_size=10,
        max_size=500,
        permutation_num=1000,
        seed=42,
        threads=4,
        outdir=None,
        verbose=True
    )

    results = result.res2d.copy()

    # Convert statistical columns to numeric
    for column in ["NES", "NOM p-val", "FDR q-val"]:
        results[column] = pd.to_numeric(
            results[column], errors="coerce"
        )

    results = results.sort_values("FDR q-val")

    # ------------------------------------
    # 4. Export complete enrichment table
    # ------------------------------------

    results.to_csv(
        os.path.join(
            OUTPUT, f"{label}_GSEA.tsv"
        ),
        sep="\t",
        index=False
    )

    # ------------------------------------
    # 5. Export leading-edge genes
    # ------------------------------------

    if "Lead_genes" in results.columns:
        results[
            ["Term", "NES", "NOM p-val",
             "FDR q-val", "Lead_genes"]
        ].to_csv(
            os.path.join(
                OUTPUT, f"{label}_leading_edge.tsv"
            ),
            sep="\t",
            index=False
        )

    # ------------------------------------
    # 6. Plot top enriched pathways
    # ------------------------------------

    plot_df = results.dropna(
        subset=["NES", "FDR q-val"]
    ).head(20).copy()

    if not plot_df.empty:

        plot_df = plot_df.sort_values("NES")

        plt.figure(
            figsize=(11, max(6, len(plot_df) * 0.4))
        )

        plt.barh(
            plot_df["Term"],
            plot_df["NES"]
        )

        plt.axvline(0, linewidth=0.8)
        plt.xlabel("Normalized Enrichment Score")
        plt.ylabel("Gene set")
        plt.title(f"{label}: Clioquinol vs DMSO")
        plt.tight_layout()

        plt.savefig(
            os.path.join(
                OUTPUT, f"{label}_GSEA.png"
            ),
            dpi=300
        )

        plt.close()

    # ------------------------------------
    # 7. Print top results
    # ------------------------------------

    print("\nTop 20 enriched pathways:")

    print(
        results[
            ["Term", "NES", "NOM p-val", "FDR q-val"]
        ].head(20).to_string(index=False)
    )

print("\n========================================")
print("GSEA ANALYSIS COMPLETED")
print("Results:", OUTPUT)
print("========================================")
