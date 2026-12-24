from pathlib import Path
import pandas as pd

BASE = Path("results/GSE251966/exp2_species_QC")
OUT = BASE / "threshold_analysis"
OUT.mkdir(parents=True, exist_ok=True)

samples = ["exp2s1", "exp2s2"]

thresholds = [
    (5, 3),
    (10, 5),
    (20, 10),
    (50, 20),
    (100, 30),
]

rows = []

for sample in samples:
    df = pd.read_csv(
        BASE / f"{sample}_barcode_QC.tsv",
        sep="\t"
    )

    for min_counts, min_genes in thresholds:

        eligible = (
            (df["total_non_rRNA_counts"] >= min_counts) &
            (df["total_non_rRNA_genes"] >= min_genes)
        )

        sc288 = eligible & (df["sc288_fraction"] >= 0.8)
        sc5314 = eligible & (df["sc5314_fraction"] >= 0.8)

        mixed = (
            eligible &
            (df["sc288_fraction"] > 0) &
            (df["sc5314_fraction"] > 0) &
            (df["sc288_fraction"] < 0.8) &
            (df["sc5314_fraction"] < 0.8)
        )

        rows.extend([
            {
                "sample": sample,
                "min_counts": min_counts,
                "min_genes": min_genes,
                "category": "sc288_dominant",
                "n_barcodes": int(sc288.sum())
            },
            {
                "sample": sample,
                "min_counts": min_counts,
                "min_genes": min_genes,
                "category": "sc5314_dominant",
                "n_barcodes": int(sc5314.sum())
            },
            {
                "sample": sample,
                "min_counts": min_counts,
                "min_genes": min_genes,
                "category": "mixed",
                "n_barcodes": int(mixed.sum())
            },
            {
                "sample": sample,
                "min_counts": min_counts,
                "min_genes": min_genes,
                "category": "eligible_total",
                "n_barcodes": int(eligible.sum())
            }
        ])

result = pd.DataFrame(rows)

result.to_csv(
    OUT / "exp2_threshold_sensitivity.tsv",
    sep="\t",
    index=False
)

print(result.to_string(index=False))

print("\nTHRESHOLD SENSITIVITY ANALYSIS COMPLETED")
