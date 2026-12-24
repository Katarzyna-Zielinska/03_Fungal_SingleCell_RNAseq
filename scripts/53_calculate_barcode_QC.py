from pathlib import Path
import numpy as np
import pandas as pd
from scipy.io import mmread

BASE = Path("notebooks/Brettner et al yeast SPLiTseq data")

SAMPLES = ["exp1s1", "exp1s2", "exp1s3", "exp3s1", "exp3s2"]

MATRIX_FILES = [
    "matrix.mtx",
    "UniqueAndMult-Uniform.mtx",
]

OUT = Path("results/GSE251966/barcode_QC")
OUT.mkdir(parents=True, exist_ok=True)

summary = []

for sample in SAMPLES:
    raw = BASE / sample / "GeneFull" / "raw"

    barcodes = pd.read_csv(
        raw / "barcodes.tsv",
        sep="\t",
        header=None,
        dtype=str
    ).iloc[:, 0]

    for filename in MATRIX_FILES:
        print(f"\nProcessing {sample} | {filename}")

        matrix = mmread(raw / filename).tocsr()

        total_counts = np.asarray(matrix.sum(axis=0)).ravel()
        n_features = np.asarray(matrix.getnnz(axis=0)).ravel()

        metrics = pd.DataFrame({
            "barcode": barcodes,
            "total_counts": total_counts,
            "n_features": n_features,
        })

        metrics["detected_barcode"] = metrics["total_counts"] > 0

        detected = metrics[metrics["detected_barcode"]]

        output_file = (
            OUT / f"{sample}_{filename.replace('.mtx', '')}_barcode_metrics.tsv"
        )

        metrics.to_csv(output_file, sep="\t", index=False)

        row = {
            "sample": sample,
            "matrix": filename,
            "total_barcodes": len(metrics),
            "nonzero_barcodes": len(detected),
            "zero_barcodes": int((~metrics["detected_barcode"]).sum()),
            "percent_nonzero": 100 * len(detected) / len(metrics),
            "total_counts_all": float(total_counts.sum()),
            "median_counts_nonzero": float(detected["total_counts"].median()),
            "mean_counts_nonzero": float(detected["total_counts"].mean()),
            "median_features_nonzero": float(detected["n_features"].median()),
            "mean_features_nonzero": float(detected["n_features"].mean()),
            "p25_counts_nonzero": float(detected["total_counts"].quantile(0.25)),
            "p75_counts_nonzero": float(detected["total_counts"].quantile(0.75)),
            "p25_features_nonzero": float(detected["n_features"].quantile(0.25)),
            "p75_features_nonzero": float(detected["n_features"].quantile(0.75)),
        }

        summary.append(row)

        print(f"Nonzero barcodes: {row['nonzero_barcodes']}")
        print(f"Zero barcodes: {row['zero_barcodes']}")
        print(f"Median counts: {row['median_counts_nonzero']:.2f}")
        print(f"Median detected features: {row['median_features_nonzero']:.2f}")
        print(f"Saved: {output_file}")

summary_df = pd.DataFrame(summary)

summary_file = OUT / "barcode_QC_summary.tsv"
summary_df.to_csv(summary_file, sep="\t", index=False)

print("\n=== BARCODE QC SUMMARY ===")
print(summary_df.to_string(index=False))

print(f"\nSaved summary: {summary_file}")
