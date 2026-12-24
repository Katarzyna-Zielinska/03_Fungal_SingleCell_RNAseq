from pathlib import Path
import numpy as np
import pandas as pd

BASE = Path("results/GSE251966/exp2_species_QC")
OUT = BASE / "threshold_analysis"
OUT.mkdir(parents=True, exist_ok=True)

samples = ["exp2s1", "exp2s2"]

for sample in samples:
    df = pd.read_csv(
        BASE / f"{sample}_barcode_QC.tsv",
        sep="\t"
    )

    conditions = [
        df["total_non_rRNA_counts"] > 0,
        df["sc288_fraction"] >= 0.8,
        df["sc5314_fraction"] >= 0.8
    ]

    df["category"] = np.select(
        [
            conditions[1],
            conditions[2],
            (df["sc288_fraction"] > 0) &
            (df["sc5314_fraction"] > 0)
        ],
        [
            "sc288_dominant",
            "sc5314_dominant",
            "mixed"
        ],
        default="zero_or_unclassified"
    )

    rows = []

    for category, group in df.groupby("category"):
        for metric in [
            "total_non_rRNA_counts",
            "total_non_rRNA_genes",
            "sc288_non_rRNA_counts",
            "sc288_non_rRNA_genes",
            "sc5314_non_rRNA_counts",
            "sc5314_non_rRNA_genes"
        ]:
            values = group[metric]

            rows.append({
                "sample": sample,
                "category": category,
                "metric": metric,
                "n": len(group),
                "min": values.min(),
                "q05": values.quantile(0.05),
                "q25": values.quantile(0.25),
                "median": values.median(),
                "q75": values.quantile(0.75),
                "q95": values.quantile(0.95),
                "q99": values.quantile(0.99),
                "max": values.max()
            })

    result = pd.DataFrame(rows)
    output = OUT / f"{sample}_species_signal_summary.tsv"
    result.to_csv(output, sep="\t", index=False)

    print(f"\n{'=' * 60}")
    print(sample)
    print(f"{'=' * 60}")
    print(result[
        result["metric"].isin([
            "total_non_rRNA_counts",
            "total_non_rRNA_genes"
        ])
    ].to_string(index=False))

print("\nTHRESHOLD DISTRIBUTION ANALYSIS COMPLETED")
