import pandas as pd
from pathlib import Path

source = Path("results/qc_GSE251966/cell_qc_both_matrices.tsv")
out = Path("results/qc_GSE251966")
out.mkdir(parents=True, exist_ok=True)

df = pd.read_csv(source, sep="\t")
df = df[df["matrix_type"] == "matrix"].copy()

thresholds = {
    "exp1s1": 100,
    "exp1s2": 100,
    "exp1s3": 100,
    "exp3s1": 40,
    "exp3s2": 40,
}

results = []

for sample, group in df.groupby("sample", sort=False):
    threshold = thresholds[sample]

    keep = group["detected_features"] >= threshold

    results.append({
        "sample": sample,
        "initial_barcodes": len(group),
        "min_detected_features": threshold,
        "retained_barcodes": int(keep.sum()),
        "removed_barcodes": int((~keep).sum()),
        "retained_pct": round(keep.mean() * 100, 2),
        "removed_pct": round((~keep).mean() * 100, 2),
    })

summary = pd.DataFrame(results)

summary.to_csv(
    out / "qc_filter_simulation.tsv",
    sep="\t",
    index=False
)

print(summary.to_string(index=False))

print("\nTOTAL")
print("Initial:", summary["initial_barcodes"].sum())
print("Retained:", summary["retained_barcodes"].sum())
print("Removed:", summary["removed_barcodes"].sum())
