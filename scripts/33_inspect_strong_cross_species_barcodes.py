import pandas as pd
from pathlib import Path

source = Path("results/GSE251966/species_validation_per_barcode.tsv")
out = Path("results/GSE251966")

df = pd.read_csv(source, sep="\t")

df["minor_fraction"] = df[
    ["sc288_fraction", "sc5314_fraction"]
].min(axis=1)

strong = df[df["minor_fraction"] >= 0.15].copy()

strong["total_species_genes"] = (
    strong["sc288_genes"] + strong["sc5314_genes"]
)

strong["min_species_genes"] = strong[
    ["sc288_genes", "sc5314_genes"]
].min(axis=1)

strong["max_species_genes"] = strong[
    ["sc288_genes", "sc5314_genes"]
].max(axis=1)

strong["gene_count_ratio"] = (
    strong["min_species_genes"] /
    strong["max_species_genes"].replace(0, pd.NA)
)

summary = (
    strong.groupby("sample")
    .agg(
        n=("barcode", "size"),
        median_sc288_genes=("sc288_genes", "median"),
        median_sc5314_genes=("sc5314_genes", "median"),
        median_min_species_genes=("min_species_genes", "median"),
        median_gene_count_ratio=("gene_count_ratio", "median"),
        min_sc288_genes=("sc288_genes", "min"),
        min_sc5314_genes=("sc5314_genes", "min")
    )
    .reset_index()
)

strong.to_csv(
    out / "strong_cross_species_barcodes.tsv",
    sep="\t",
    index=False
)

summary.to_csv(
    out / "strong_cross_species_barcode_summary.tsv",
    sep="\t",
    index=False
)

print(summary.round(3).to_string(index=False))
print("\nSaved detailed barcode list and summary.")
