from pathlib import Path
import pandas as pd

BASE = Path("results/GSE251966/barcode_QC/non_rRNA_analysis")
OUT = BASE / "threshold_separation"
OUT.mkdir(parents=True, exist_ok=True)

SAMPLES = ["exp1s1", "exp1s2", "exp1s3", "exp3s1", "exp3s2"]
MATRICES = ["matrix", "UniqueAndMult-Uniform"]

rows = []

for sample in SAMPLES:
    for matrix_name in MATRICES:
        path = BASE / f"{sample}_{matrix_name}_non_rRNA_metrics.tsv"
        df = pd.read_csv(path, sep="\t")

        for group, subset in df.groupby("group"):
            for metric in ["non_rRNA_counts", "n_non_rRNA_features"]:
                values = subset[metric]

                rows.append({
                    "sample": sample,
                    "matrix": matrix_name,
                    "group": group,
                    "metric": metric,
                    "n": len(values),
                    "min": values.min(),
                    "q01": values.quantile(0.01),
                    "q05": values.quantile(0.05),
                    "q25": values.quantile(0.25),
                    "median": values.median(),
                    "q75": values.quantile(0.75),
                    "q95": values.quantile(0.95),
                    "q99": values.quantile(0.99),
                    "max": values.max()
                })

result = pd.DataFrame(rows)

output = OUT / "non_rRNA_threshold_separation.tsv"
result.to_csv(output, sep="\t", index=False)

print("\n=== NON-rRNA THRESHOLD SEPARATION ===")
print(result.to_string(index=False))
print("\nSaved:", output)
