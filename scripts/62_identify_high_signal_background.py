from pathlib import Path
import pandas as pd

BASE = Path("results/GSE251966/barcode_QC/non_rRNA_analysis")
OUT = BASE / "threshold_separation"
OUT.mkdir(parents=True, exist_ok=True)

SAMPLES = ["exp1s1", "exp1s2", "exp1s3", "exp3s1", "exp3s2"]
MATRICES = ["matrix", "UniqueAndMult-Uniform"]

summary = []
candidates = []

for sample in SAMPLES:
    for matrix_name in MATRICES:
        path = BASE / f"{sample}_{matrix_name}_non_rRNA_metrics.tsv"
        df = pd.read_csv(path, sep="\t")

        author = df[df["group"] == "author_filtered"].copy()
        other = df[df["group"] == "other_barcodes"].copy()

        min_author_genes = author["n_non_rRNA_features"].min()
        min_author_counts = author["non_rRNA_counts"].min()

        # Barcode'y spoza listy autorów spełniające oba minima
        high_background = other[
            (other["n_non_rRNA_features"] >= min_author_genes) &
            (other["non_rRNA_counts"] >= min_author_counts)
        ].copy()

        # Najsłabsze barcode'y z listy autorów
        low_author = author.nsmallest(
            20, "n_non_rRNA_features"
        ).copy()

        summary.append({
            "sample": sample,
            "matrix": matrix_name,
            "author_n": len(author),
            "other_n": len(other),
            "author_min_genes": min_author_genes,
            "author_min_counts": min_author_counts,
            "high_background_n": len(high_background),
            "high_background_pct": (
                100 * len(high_background) / len(other)
            ),
        })

        high_background["sample"] = sample
        high_background["matrix"] = matrix_name
        high_background["category"] = "high_background"

        low_author["sample"] = sample
        low_author["matrix"] = matrix_name
        low_author["category"] = "low_author"

        candidates.extend([
            high_background,
            low_author
        ])

summary_df = pd.DataFrame(summary)
summary_df.to_csv(
    OUT / "high_signal_background_summary.tsv",
    sep="\t",
    index=False
)

candidate_df = pd.concat(candidates, ignore_index=True)
candidate_df.to_csv(
    OUT / "high_signal_background_candidates.tsv",
    sep="\t",
    index=False
)

print("\n=== HIGH SIGNAL BACKGROUND SUMMARY ===")
print(summary_df.to_string(index=False))

print("\n=== NUMBER OF CANDIDATE BARCODE RECORDS ===")
print(candidate_df.groupby(
    ["sample", "matrix", "category"]
).size().to_string())

print("\nSaved results in:", OUT)
