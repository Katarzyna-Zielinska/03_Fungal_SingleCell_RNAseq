import pandas as pd
from pathlib import Path

source = Path("results/GSE251966/species_validation_per_barcode.tsv")
out = Path("results/GSE251966")

df = pd.read_csv(source, sep="\t")

minor_fraction = df[["sc288_fraction", "sc5314_fraction"]].min(axis=1)

df["minor_species_fraction"] = minor_fraction

df["signal_category"] = pd.cut(
    minor_fraction,
    bins=[-0.001, 0.05, 0.10, 0.15, 1.0],
    labels=[
        "below_5pct",
        "5_to_10pct",
        "10_to_15pct",
        "15pct_or_more"
    ]
)

df["total_species_genes"] = (
    df["sc288_genes"] + df["sc5314_genes"]
)

df["total_species_counts"] = (
    df["sc288_counts"] + df["sc5314_counts"]
)

summary = (
    df.groupby(
        ["sample", "signal_category"],
        observed=False
    )
    .agg(
        barcode_count=("barcode", "size"),
        median_sc288_genes=("sc288_genes", "median"),
        median_sc5314_genes=("sc5314_genes", "median"),
        median_total_species_genes=("total_species_genes", "median"),
        median_total_species_counts=("total_species_counts", "median"),
        median_minor_fraction=("minor_species_fraction", "median")
    )
    .reset_index()
)

summary.to_csv(
    out / "doublet_candidate_complexity_summary.tsv",
    sep="\t",
    index=False
)

print(summary.round(3).to_string(index=False))

print("\nZapisano:")
print(out / "doublet_candidate_complexity_summary.tsv")
