from pathlib import Path
import numpy as np
import pandas as pd
from scipy.io import mmread

BASE = Path("notebooks/Brettner et al yeast SPLiTseq data")
OUT = Path("results/GSE251966/barcode_QC/non_rRNA_analysis")
OUT.mkdir(parents=True, exist_ok=True)

SAMPLES = ["exp1s1", "exp1s2", "exp1s3", "exp3s1", "exp3s2"]
MATRICES = ["matrix.mtx", "UniqueAndMult-Uniform.mtx"]

summary = []

for sample in SAMPLES:
    raw = BASE / sample / "GeneFull" / "raw"

    features = pd.read_csv(
        raw / "features.tsv", sep="\t", header=None, dtype=str
    )
    gene_ids = features.iloc[:, 0].str.strip()

    nuclear_mask = gene_ids.str.match(
        r"^(RDN37|RDN25|RDN58|RDN18|RDN5-[1-6]|ITS1|ITS2|ETS1|ETS2)(-|$)",
        na=False
    ).to_numpy()

    mitochondrial_mask = gene_ids.isin(["Q0020", "Q0158"]).to_numpy()
    rrna_mask = nuclear_mask | mitochondrial_mask
    non_rrna_mask = ~rrna_mask

    assert nuclear_mask.sum() == 22
    assert mitochondrial_mask.sum() == 2
    assert non_rrna_mask.sum() == len(gene_ids) - 24

    barcodes = pd.read_csv(
        raw / "barcodes.tsv", header=None, dtype=str
    ).iloc[:, 0].str.strip()

    filtered = pd.read_csv(
        raw / "filtered_barcodes.tsv", header=None, dtype=str
    ).iloc[:, 0].str.strip()
    filtered_set = set(filtered)

    for matrix_name in MATRICES:
        print(f"\nProcessing {sample} | {matrix_name}")

        matrix = mmread(raw / matrix_name).tocsr()

        total_counts = np.asarray(matrix.sum(axis=0)).ravel()
        non_rrna_matrix = matrix[non_rrna_mask, :]
        non_rrna_counts = np.asarray(
            non_rrna_matrix.sum(axis=0)
        ).ravel()
        non_rrna_features = np.asarray(
            (non_rrna_matrix > 0).sum(axis=0)
        ).ravel()

        metrics = pd.DataFrame({
            "barcode": barcodes,
            "group": [
                "author_filtered" if bc in filtered_set
                else "other_barcodes"
                for bc in barcodes
            ],
            "total_counts": total_counts,
            "non_rRNA_counts": non_rrna_counts,
            "n_non_rRNA_features": non_rrna_features,
        })

        metrics["non_rRNA_counts_per_feature"] = np.divide(
            non_rrna_counts,
            non_rrna_features,
            out=np.zeros_like(non_rrna_counts, dtype=float),
            where=non_rrna_features > 0
        )

        output_file = OUT / (
            f"{sample}_{matrix_name.replace('.mtx', '')}_non_rRNA_metrics.tsv"
        )
        metrics[metrics["total_counts"] > 0].to_csv(
            output_file, sep="\t", index=False
        )

        for group_name, subset in metrics.groupby("group"):
            row = {
                "sample": sample,
                "matrix": matrix_name,
                "group": group_name,
                "n_barcodes": len(subset),
                "n_nonzero_non_rRNA": int(
                    (subset["non_rRNA_counts"] > 0).sum()
                ),
                "n_with_3plus_features": int(
                    (subset["n_non_rRNA_features"] >= 3).sum()
                ),
            }

            for col in [
                "non_rRNA_counts",
                "n_non_rRNA_features",
                "non_rRNA_counts_per_feature",
            ]:
                for q in [0.25, 0.50, 0.75, 0.90, 0.99]:
                    row[f"{col}_q{int(q * 100)}"] = subset[col].quantile(q)

            summary.append(row)

        print("Saved:", output_file)

summary_df = pd.DataFrame(summary)
summary_file = OUT / "non_rRNA_QC_group_summary.tsv"
summary_df.to_csv(summary_file, sep="\t", index=False)

print("\n=== NON-rRNA QC SUMMARY ===")
print(summary_df.to_string(index=False))
print("\nSaved summary:", summary_file)
