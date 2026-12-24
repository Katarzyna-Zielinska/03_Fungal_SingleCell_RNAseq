import pandas as pd
import numpy as np
from pathlib import Path

INPUT = Path(
    "results/GSE251966/selected_barcode_gene_expression_validated.tsv"
)

OUT_SUMMARY = Path(
    "results/GSE251966/selected_barcode_summary.tsv"
)

OUT_TOP = Path(
    "results/GSE251966/selected_barcode_top_genes.tsv"
)

df = pd.read_csv(INPUT, sep="\t")

# Exclude rDNA-associated features for the main expression summary.
data = df[
    df["included_in_species_validation"].astype(bool)
].copy()

summary = (
    data.groupby(["sample", "barcode", "species"])
    .agg(
        total_counts=("count", "sum"),
        detected_genes=("gene_id", "nunique"),
        max_gene_count=("count", "max"),
    )
    .reset_index()
)

counts = summary.pivot(
    index=["sample", "barcode"],
    columns="species",
    values=["total_counts", "detected_genes"],
).fillna(0)

counts.columns = [
    f"{metric}_{species}"
    for metric, species in counts.columns
]

counts = counts.reset_index()

counts["total_species_counts"] = (
    counts["total_counts_sc288"]
    + counts["total_counts_sc5314"]
)

counts["sc288_fraction"] = (
    counts["total_counts_sc288"]
    / counts["total_species_counts"]
)

counts["sc5314_fraction"] = (
    counts["total_counts_sc5314"]
    / counts["total_species_counts"]
)

counts["total_detected_genes"] = (
    counts["detected_genes_sc288"]
    + counts["detected_genes_sc5314"]
)

counts.to_csv(OUT_SUMMARY, sep="\t", index=False)

# Top 10 genes per species and barcode.
top = (
    data.sort_values(
        ["sample", "barcode", "species", "count"],
        ascending=[True, True, True, False],
    )
    .groupby(["sample", "barcode", "species"])
    .head(10)
    .copy()
)

top["rank_within_barcode_species"] = (
    top.groupby(["sample", "barcode", "species"])["count"]
    .rank(method="first", ascending=False)
    .astype(int)
)

top.to_csv(OUT_TOP, sep="\t", index=False)

print("=== SUMMARY ===")
print("Barcode count:", len(counts))
print("\nMedian detected genes by sample:")
print(
    counts.groupby("sample")[
        ["detected_genes_sc288", "detected_genes_sc5314"]
    ].median().to_string()
)

print("\nMedian species fractions by sample:")
print(
    counts.groupby("sample")[
        ["sc288_fraction", "sc5314_fraction"]
    ].median().round(4).to_string()
)

print("\nOutput files:")
print(OUT_SUMMARY)
print(OUT_TOP)
