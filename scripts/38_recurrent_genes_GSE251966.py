import pandas as pd
from pathlib import Path

INPUT = Path(
    "results/GSE251966/selected_barcode_gene_expression_validated.tsv"
)

OUT = Path(
    "results/GSE251966/recurrent_genes_selected_barcodes.tsv"
)

df = pd.read_csv(INPUT, sep="\t")

# Use only features included in the species validation.
data = df[
    df["included_in_species_validation"].astype(bool)
].copy()

summary = (
    data.groupby(["sample", "species", "gene_id"])
    .agg(
        n_barcodes=("barcode", "nunique"),
        total_counts=("count", "sum"),
        median_count=("count", "median"),
        mean_count=("count", "mean"),
        max_count=("count", "max"),
    )
    .reset_index()
)

summary["barcode_fraction"] = summary.apply(
    lambda row: row["n_barcodes"] / (
        data[
            (data["sample"] == row["sample"])
            & (data["species"] == row["species"])
        ]["barcode"].nunique()
    ),
    axis=1,
)

summary = summary.sort_values(
    ["sample", "species", "n_barcodes", "total_counts"],
    ascending=[True, True, False, False],
)

summary.to_csv(OUT, sep="\t", index=False)

for sample in ["exp1s1", "exp1s2", "exp1s3"]:
    print(f"\n========== {sample} ==========")

    for species in ["sc288", "sc5314"]:
        sub = summary[
            (summary["sample"] == sample)
            & (summary["species"] == species)
        ].head(15)

        print(f"\n{species} — TOP 15 recurrent genes:")
        print(
            sub[
                [
                    "gene_id",
                    "n_barcodes",
                    "barcode_fraction",
                    "total_counts",
                    "median_count",
                    "max_count",
                ]
            ].to_string(index=False)
        )

print("\nSaved:", OUT)
