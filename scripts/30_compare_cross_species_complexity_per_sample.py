import pandas as pd
from pathlib import Path

source = Path("results/GSE251966/species_validation_per_barcode.tsv")
out = Path("results/GSE251966")

df = pd.read_csv(source, sep="\t")

df["minor_fraction"] = df[
    ["sc288_fraction", "sc5314_fraction"]
].min(axis=1)

df["total_species_genes"] = (
    df["sc288_genes"] + df["sc5314_genes"]
)

df["signal_group"] = pd.cut(
    df["minor_fraction"],
    bins=[-0.001, 0.05, 0.10, 0.15, 1.0],
    labels=["below_5pct", "5_10pct", "10_15pct", "15pct_or_more"]
)

summary = (
    df.groupby(["sample", "signal_group"], observed=False)
    .agg(
        n=("barcode", "size"),
        median_sc288_genes=("sc288_genes", "median"),
        median_sc5314_genes=("sc5314_genes", "median"),
        median_total_genes=("total_species_genes", "median"),
        mean_total_genes=("total_species_genes", "mean"),
        median_species_counts=("species_counts", "median"),
        median_minor_fraction=("minor_fraction", "median")
    )
    .reset_index()
)

summary.to_csv(
    out / "cross_species_complexity_per_sample.tsv",
    sep="\t",
    index=False
)

print(summary.round(2).to_string(index=False))
print("\nSaved:", out / "cross_species_complexity_per_sample.tsv")
