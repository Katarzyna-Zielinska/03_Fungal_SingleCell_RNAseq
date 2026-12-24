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

df["max_species_genes"] = df[
    ["sc288_genes", "sc5314_genes"]
].max(axis=1)

df["gene_count_ratio"] = (
    df["min_species_genes"] /
    df["max_species_genes"].replace(0, pd.NA)
)

results = []

for fraction_threshold in [0.10, 0.15, 0.20, 0.25, 0.30]:
    for gene_threshold in [10, 25, 50, 100]:
        selected = df[
            (df["minor_fraction"] >= fraction_threshold) &
            (df["min_species_genes"] >= gene_threshold)
        ]

        for sample, group in selected.groupby("sample"):
            results.append({
                "fraction_threshold": fraction_threshold,
                "minimum_genes_per_species": gene_threshold,
                "sample": sample,
                "barcode_count": len(group),
                "median_gene_count_ratio": group["gene_count_ratio"].median()
            })

result = pd.DataFrame(results)

result.to_csv(
    out / "cross_species_threshold_sensitivity.tsv",
    sep="\t",
    index=False
)

print(result.to_string(index=False))
print("\nSaved:", out / "cross_species_threshold_sensitivity.tsv")
