from pathlib import Path
import pandas as pd

BASE = Path("results/GSE251966/barcode_QC")

SAMPLES = ["exp1s1", "exp1s2", "exp1s3", "exp3s1", "exp3s2"]

MATRICES = [
    "matrix",
    "UniqueAndMult-Uniform",
]

COUNT_THRESHOLDS = [2, 5, 10, 20, 50, 100]
FEATURE_THRESHOLDS = [2, 3, 5, 10, 20]

summary = []

for sample in SAMPLES:
    for matrix_name in MATRICES:
        filename = BASE / f"{sample}_{matrix_name}_barcode_metrics.tsv"

        df = pd.read_csv(filename, sep="\t")
        df = df[df["total_counts"] > 0].copy()

        print(f"\n=== {sample} | {matrix_name} ===")
        print(f"Nonzero barcodes: {len(df)}")

        print("\nQuantiles: total_counts")
        print(
            df["total_counts"]
            .quantile([0.50, 0.75, 0.90, 0.95, 0.99])
            .to_string()
        )

        print("\nQuantiles: n_features")
        print(
            df["n_features"]
            .quantile([0.50, 0.75, 0.90, 0.95, 0.99])
            .to_string()
        )

        for count_threshold in COUNT_THRESHOLDS:
            for feature_threshold in FEATURE_THRESHOLDS:
                selected = (
                    (df["total_counts"] >= count_threshold)
                    & (df["n_features"] >= feature_threshold)
                )

                summary.append({
                    "sample": sample,
                    "matrix": matrix_name,
                    "count_threshold": count_threshold,
                    "feature_threshold": feature_threshold,
                    "barcodes_passing": int(selected.sum()),
                    "percent_of_nonzero": (
                        100 * selected.sum() / len(df)
                    ),
                })

out = pd.DataFrame(summary)

output_file = BASE / "barcode_QC_threshold_exploration.tsv"
out.to_csv(output_file, sep="\t", index=False)

print("\n=== THRESHOLD EXPLORATION ===")

for matrix_name in MATRICES:
    print(f"\n--- {matrix_name} ---")
    subset = out[out["matrix"] == matrix_name]

    for sample in SAMPLES:
        sample_data = subset[subset["sample"] == sample]
        print(f"\n{sample}")
        print(
            sample_data.pivot(
                index="count_threshold",
                columns="feature_threshold",
                values="barcodes_passing"
            ).to_string()
        )

print(f"\nSaved: {output_file}")
