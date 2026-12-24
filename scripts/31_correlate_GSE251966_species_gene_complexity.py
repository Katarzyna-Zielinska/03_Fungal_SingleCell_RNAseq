import pandas as pd
from scipy.stats import spearmanr
from pathlib import Path

source = Path("results/GSE251966/species_validation_per_barcode.tsv")
out = Path("results/GSE251966")

df = pd.read_csv(source, sep="\t")

df["minor_fraction"] = df[
    ["sc288_fraction", "sc5314_fraction"]
].min(axis=1)

df["signal_group"] = pd.cut(
    df["minor_fraction"],
    bins=[-0.001, 0.05, 0.10, 0.15, 1.0],
    labels=["below_5pct", "5_10pct", "10_15pct", "15pct_or_more"]
)

results = []

for sample, group in df.groupby("sample"):
    rho, pvalue = spearmanr(
        group["sc288_genes"],
        group["sc5314_genes"]
    )

    results.append({
        "sample": sample,
        "n": len(group),
        "spearman_rho": rho,
        "pvalue": pvalue
    })

result_df = pd.DataFrame(results)

result_df.to_csv(
    out / "species_gene_complexity_correlations.tsv",
    sep="\t",
    index=False
)

print(result_df.to_string(index=False))
print("\nSaved:", out / "species_gene_complexity_correlations.tsv")
