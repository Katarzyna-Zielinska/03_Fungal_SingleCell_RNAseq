import pandas as pd
import matplotlib.pyplot as plt
from pathlib import Path

source = Path("results/GSE251966/species_validation_per_barcode.tsv")
out = Path("results/GSE251966/figures")
out.mkdir(parents=True, exist_ok=True)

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
    labels=["<5%", "5–10%", "10–15%", "≥15%"]
)

# 1. Genes per species
fig, ax = plt.subplots(figsize=(8, 7))

for sample, group in df.groupby("sample"):
    ax.scatter(
        group["sc288_genes"],
        group["sc5314_genes"],
        label=sample,
        alpha=0.5,
        s=18
    )

ax.set_xlabel("S. cerevisiae detected genes")
ax.set_ylabel("C. albicans detected genes")
ax.set_title("Species-specific gene complexity")
ax.legend()
fig.tight_layout()
fig.savefig(out / "species_gene_complexity_scatter.png", dpi=200)
plt.close(fig)

# 2. Minor species fraction vs total genes
fig, ax = plt.subplots(figsize=(9, 6))

for sample, group in df.groupby("sample"):
    ax.scatter(
        group["minor_fraction"] * 100,
        group["total_species_genes"],
        label=sample,
        alpha=0.5,
        s=18
    )

ax.set_xlabel("Minor species fraction (%)")
ax.set_ylabel("Total species-specific detected genes")
ax.set_title("Cross-species signal vs gene complexity")
ax.legend()
fig.tight_layout()
fig.savefig(out / "minor_fraction_vs_gene_complexity.png", dpi=200)
plt.close(fig)

# 3. Gene complexity by signal group
fig, ax = plt.subplots(figsize=(9, 6))

groups = ["<5%", "5–10%", "10–15%", "≥15%"]

data = [
    df.loc[df["signal_group"] == category, "total_species_genes"].dropna()
    for category in groups
]

ax.boxplot(data, tick_labels=groups, showfliers=False)
ax.set_xlabel("Minor species fraction")
ax.set_ylabel("Total species-specific detected genes")
ax.set_title("Gene complexity by cross-species signal")
fig.tight_layout()
fig.savefig(out / "gene_complexity_by_signal_group.png", dpi=200)
plt.close(fig)

print("Plots saved to:", out)
