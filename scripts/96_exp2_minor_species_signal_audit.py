from pathlib import Path
import pandas as pd

ROOT = Path("results/GSE251966/exp2_species_QC")
CAND = ROOT / "threshold_analysis"
OUT = ROOT / "gene_level_audit" / "final_candidate_classification"

OUT.mkdir(parents=True, exist_ok=True)

samples = ["exp2s1", "exp2s2"]
all_data = []

metrics = [
    "sc288_non_rRNA_counts",
    "sc288_non_rRNA_genes",
    "sc5314_non_rRNA_counts",
    "sc5314_non_rRNA_genes",
    "total_non_rRNA_counts",
    "total_non_rRNA_genes",
    "sc288_fraction",
    "sc5314_fraction",
]

for sample in samples:
    path = CAND / f"{sample}_sc5314_candidates_100_30.tsv"
    df = pd.read_csv(path, sep="\t")

    df["sample"] = sample

    # Wielkość sygnału mniejszościowego.
    df["minor_species_counts"] = df["sc288_non_rRNA_counts"]
    df["minor_species_genes"] = df["sc288_non_rRNA_genes"]
    df["minor_species_fraction"] = df["sc288_fraction"]

    all_data.append(df)

combined = pd.concat(all_data, ignore_index=True)

# Zestawienie wszystkich kandydatów.
combined.sort_values(
    ["sample", "minor_species_counts"],
    ascending=[True, False],
).to_csv(
    OUT / "exp2_minor_species_signal_per_barcode.tsv",
    sep="\t",
    index=False,
)

# Statystyki opisowe sygnału mniejszościowego i dominującego.
summary = combined.groupby("sample")[metrics].agg(
    ["count", "mean", "median", "min", "max"]
)

summary.to_csv(
    OUT / "exp2_minor_species_signal_summary.tsv",
    sep="\t",
)

# Rozkład liczby odczytów SC288.
bins = [-1, 5, 10, 20, 50, float("inf")]
labels = ["0-5", "6-10", "11-20", "21-50", ">50"]

combined["sc288_count_group"] = pd.cut(
    combined["sc288_non_rRNA_counts"],
    bins=bins,
    labels=labels,
)

distribution = pd.crosstab(
    combined["sample"],
    combined["sc288_count_group"],
    margins=True,
)

distribution.to_csv(
    OUT / "exp2_minor_species_count_distribution.tsv",
    sep="\t",
)

print("KANDYDACI:", len(combined))

print("\nSTATYSTYKI SYGNAŁU SC288:")
for sample, df in combined.groupby("sample"):
    print(f"\n{sample}: n={len(df)}")
    for col in [
        "sc288_non_rRNA_counts",
        "sc288_non_rRNA_genes",
        "sc288_fraction",
    ]:
        print(f"\n{col}")
        print(
            df[col].describe(
                percentiles=[0.10, 0.25, 0.50, 0.75, 0.90]
            ).round(4)
        )

print("\nROZKŁAD LICZBY ODCZYTÓW SC288:")
print(distribution)

print("\nZapisano wyniki w:", OUT)
