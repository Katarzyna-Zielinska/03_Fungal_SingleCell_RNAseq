from pathlib import Path
import pandas as pd

BASE = Path("results/GSE251966/barcode_QC/non_rRNA_analysis")
OUT = BASE / "nonzero_background_comparison"
OUT.mkdir(parents=True, exist_ok=True)

SAMPLES = ["exp1s1", "exp1s2", "exp1s3", "exp3s1", "exp3s2"]
MATRICES = ["matrix", "UniqueAndMult-Uniform"]

results = []

for sample in SAMPLES:
    for matrix_name in MATRICES:
        path = BASE / f"{sample}_{matrix_name}_non_rRNA_metrics.tsv"
        df = pd.read_csv(path, sep="\t")

        groups = {
            "author_filtered": df[df["group"] == "author_filtered"],
            "other_nonzero": df[
                (df["group"] == "other_barcodes") &
                (df["non_rRNA_counts"] > 0)
            ]
        }

        for group_name, subset in groups.items():
            row = {
                "sample": sample,
                "matrix": matrix_name,
                "group": group_name,
                "n_barcodes": len(subset)
            }

            for metric in ["non_rRNA_counts", "n_non_rRNA_features"]:
                for q in [0.25, 0.50, 0.75, 0.90, 0.99]:
                    row[f"{metric}_q{int(q*100)}"] = subset[metric].quantile(q)

            results.append(row)

summary = pd.DataFrame(results)
summary.to_csv(
    OUT / "nonzero_background_comparison.tsv",
    sep="\t",
    index=False
)

print("\n=== AUTHOR FILTERED vs NONZERO BACKGROUND ===")
print(summary.to_string(index=False))
print("\nSaved:", OUT / "nonzero_background_comparison.tsv")
