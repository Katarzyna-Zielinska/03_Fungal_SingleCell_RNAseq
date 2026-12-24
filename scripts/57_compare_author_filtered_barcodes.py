from pathlib import Path
import pandas as pd

BASE = Path("notebooks/Brettner et al yeast SPLiTseq data")
QC = Path("results/GSE251966/barcode_QC")
OUT = Path("results/GSE251966/barcode_QC/author_filtered_comparison")
OUT.mkdir(parents=True, exist_ok=True)

SAMPLES = ["exp1s1", "exp1s2", "exp1s3", "exp3s1", "exp3s2"]
MATRICES = ["matrix", "UniqueAndMult-Uniform"]

COUNT_THRESHOLDS = [2, 5, 10, 20, 50, 100]
FEATURE_THRESHOLDS = [2, 3, 5, 10, 20]

summaries = []
threshold_results = []

for sample in SAMPLES:
    raw = BASE / sample / "GeneFull" / "raw"

    filtered = pd.read_csv(
        raw / "filtered_barcodes.tsv",
        header=None,
        dtype=str
    ).iloc[:, 0].str.strip()

    filtered_set = set(filtered)

    for matrix_name in MATRICES:
        metrics_file = QC / f"{sample}_{matrix_name}_barcode_metrics.tsv"
        df = pd.read_csv(metrics_file, sep="\t")

        df["group"] = df["barcode"].isin(filtered_set)
        groups = {
            "author_filtered": df[df["group"]],
            "other_barcodes": df[~df["group"]],
        }

        for group_name, subset in groups.items():
            row = {
                "sample": sample,
                "matrix": matrix_name,
                "group": group_name,
                "n_barcodes": len(subset),
            }

            for metric in ["total_counts", "n_features"]:
                q = subset[metric].quantile([0.25, 0.50, 0.75, 0.90, 0.99])
                for quantile, value in q.items():
                    row[f"{metric}_q{int(quantile * 100)}"] = value

            summaries.append(row)

            for count_threshold in COUNT_THRESHOLDS:
                for feature_threshold in FEATURE_THRESHOLDS:
                    passed = (
                        (subset["total_counts"] >= count_threshold)
                        & (subset["n_features"] >= feature_threshold)
                    )

                    threshold_results.append({
                        "sample": sample,
                        "matrix": matrix_name,
                        "group": group_name,
                        "count_threshold": count_threshold,
                        "feature_threshold": feature_threshold,
                        "n_passing": int(passed.sum()),
                        "percent_passing": (
                            100 * passed.sum() / len(subset)
                            if len(subset) else 0
                        ),
                    })

summary_df = pd.DataFrame(summaries)
threshold_df = pd.DataFrame(threshold_results)

summary_df.to_csv(
    OUT / "author_filtered_QC_quantiles.tsv",
    sep="\t",
    index=False
)

threshold_df.to_csv(
    OUT / "author_filtered_threshold_comparison.tsv",
    sep="\t",
    index=False
)

print("\n=== QC QUANTILES ===")
print(summary_df.to_string(index=False))

print("\n=== THRESHOLD COMPARISON ===")

for matrix_name in MATRICES:
    print(f"\n--- {matrix_name} ---")

    subset = threshold_df[threshold_df["matrix"] == matrix_name]

    for sample in SAMPLES:
        print(f"\n{sample}")

        current = subset[subset["sample"] == sample]

        pivot = current.pivot_table(
            index=["count_threshold", "feature_threshold"],
            columns="group",
            values="n_passing",
            fill_value=0
        )

        print(pivot.to_string())

print("\nSaved results to:", OUT)
