import pandas as pd
from pathlib import Path

source = Path("results/GSE251966/species_validation_per_barcode.tsv")
out = Path("results/GSE251966")
out.mkdir(parents=True, exist_ok=True)

df = pd.read_csv(source, sep="\t")

def classify(row):
    a = row["sc288_fraction"]
    c = row["sc5314_fraction"]

    if a >= 0.90:
        return "sc288_only_or_dominant"
    if c >= 0.90:
        return "sc5314_only_or_dominant"
    if min(a, c) < 0.10:
        return "weak_cross_species_signal"
    if min(a, c) < 0.15:
        return "moderate_cross_species_signal"
    return "strong_cross_species_signal"

df["cross_species_category"] = df.apply(classify, axis=1)

summary = (
    df.groupby(["sample", "cross_species_category"])
    .size()
    .reset_index(name="barcode_count")
)

totals = df.groupby("sample").size().rename("sample_total")
summary = summary.join(totals, on="sample")
summary["percentage"] = (
    summary["barcode_count"] / summary["sample_total"] * 100
).round(2)

df.to_csv(
    out / "cross_species_signal_per_barcode.tsv",
    sep="\t",
    index=False
)

summary.to_csv(
    out / "cross_species_signal_summary.tsv",
    sep="\t",
    index=False
)

print(summary.to_string(index=False))
