import pandas as pd
from pathlib import Path

source = Path("results/GSE251966/species_validation_per_barcode.tsv")
out = Path("results/GSE251966")

df = pd.read_csv(source, sep="\t")

df["minor_fraction"] = df[
    ["sc288_fraction", "sc5314_fraction"]
].min(axis=1)

df["min_species_genes"] = df[
    ["sc288_genes", "sc5314_genes"]
].min(axis=1)

selected = df[
    (df["minor_fraction"] >= 0.20) &
    (df["min_species_genes"] >= 50)
].copy()

selected.to_csv(
    out / "high_cross_species_signal_barcodes.tsv",
    sep="\t",
    index=False
)

print("Selected barcode counts:")
print(selected.groupby("sample").size().to_string())

print("\nSelected barcode details:")
print(
    selected[
        [
            "sample",
            "barcode",
            "sc288_counts",
            "sc5314_counts",
            "sc288_genes",
            "sc5314_genes",
            "sc288_fraction",
            "sc5314_fraction"
        ]
    ].to_string(index=False)
)

print("\nSaved:", out / "high_cross_species_signal_barcodes.tsv")
