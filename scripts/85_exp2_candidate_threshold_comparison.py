from pathlib import Path
import pandas as pd

BASE = Path("results/GSE251966/exp2_species_QC/threshold_analysis")
samples = ["exp2s1", "exp2s2"]

for sample in samples:
    path = BASE / f"{sample}_sc5314_candidates_100_30.tsv"
    df = pd.read_csv(path, sep="\t")

    print(f"\n{'=' * 70}")
    print(sample)
    print(f"{'=' * 70}")

    print("Liczba kandydatów 100/30:", len(df))

    print("\nParametry kandydatów:")
    cols = [
        "total_non_rRNA_counts",
        "total_non_rRNA_genes",
        "sc5314_non_rRNA_counts",
        "sc5314_non_rRNA_genes",
        "sc5314_fraction",
    ]

    print(df[cols].describe().round(3).to_string())

    print("\nRozkład frakcji SC5314:")
    print(
        df["sc5314_fraction"]
        .describe(percentiles=[0.1, 0.25, 0.5, 0.75, 0.9])
        .round(3)
        .to_string()
    )

print("\nCOMPARISON COMPLETED")
