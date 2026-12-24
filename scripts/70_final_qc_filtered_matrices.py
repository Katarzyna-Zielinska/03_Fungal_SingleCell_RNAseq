#!/usr/bin/env python3

from pathlib import Path
import numpy as np
import pandas as pd
from scipy.io import mmread

BASE = Path("notebooks/Brettner et al yeast SPLiTseq data")
RESULTS = Path("results/GSE251966")
MATRIX_ROOT = RESULTS / "analysis_matrices_filtered"
MANIFEST = RESULTS / "final_barcode_audit" / "barcode_manifest.tsv"
SETS = RESULTS / "analysis_gene_sets"
OUT = RESULTS / "final_matrix_qc"

SAMPLES = ["exp1s1", "exp1s2", "exp1s3", "exp3s1", "exp3s2"]
EXP1 = ["exp1s1", "exp1s2", "exp1s3"]

OUT.mkdir(parents=True, exist_ok=True)

manifest = pd.read_csv(MANIFEST, sep="\t", dtype=str)
author = manifest[manifest["set_type"] == "author_filtered"]

gene_sets = {
    "A_common_sc288": pd.read_csv(
        SETS / "branch_A_common_sc288_genes.tsv",
        sep="\t", dtype=str
    )["gene_id"].tolist(),
    "B_full_exp1": pd.read_csv(
        SETS / "branch_B_full_exp1_genes.tsv",
        sep="\t", dtype=str
    )["gene_id"].tolist(),
}


def read_vector(path):
    return pd.read_csv(
        path, sep="\t", header=None, dtype=str
    ).iloc[:, 0].str.strip().tolist()


summary = []
barcode_metrics = []

for sample in SAMPLES:
    raw = BASE / sample / "GeneFull" / "raw"

    expected_barcodes = read_vector(raw / "filtered_barcodes.tsv")

    branches = ["A_common_sc288"]
    if sample in EXP1:
        branches.append("B_full_exp1")

    for branch in branches:
        folder = MATRIX_ROOT / branch / sample

        matrix = mmread(folder / "counts.mtx").tocsr()
        genes = pd.read_csv(
            folder / "genes.tsv",
            sep="\t",
            dtype=str
        )["gene_id"].str.strip().tolist()
        barcodes = read_vector(folder / "barcodes.tsv")

        expected_genes = sorted(gene_sets[branch])

        if genes != expected_genes:
            raise ValueError(f"{sample}/{branch}: gene order mismatch")

        if barcodes != expected_barcodes:
            raise ValueError(f"{sample}/{branch}: barcode order mismatch")

        if matrix.shape != (len(genes), len(barcodes)):
            raise ValueError(f"{sample}/{branch}: matrix dimensions mismatch")

        counts_per_barcode = np.asarray(matrix.sum(axis=0)).ravel()
        genes_per_barcode = np.asarray((matrix > 0).sum(axis=0)).ravel()

        if not np.isfinite(counts_per_barcode).all():
            raise ValueError("Non-finite barcode counts")

        if (counts_per_barcode < 0).any():
            raise ValueError("Negative barcode counts")

        zero_count = counts_per_barcode == 0

        for i, barcode in enumerate(barcodes):
            barcode_metrics.append({
                "sample": sample,
                "branch": branch,
                "barcode": barcode,
                "total_counts": int(counts_per_barcode[i]),
                "detected_genes": int(genes_per_barcode[i]),
                "zero_count": bool(zero_count[i]),
            })

        summary.append({
            "sample": sample,
            "branch": branch,
            "n_genes": len(genes),
            "n_barcodes": len(barcodes),
            "total_counts": int(counts_per_barcode.sum()),
            "zero_count_barcodes": int(zero_count.sum()),
            "min_counts": int(counts_per_barcode.min()),
            "median_counts": float(np.median(counts_per_barcode)),
            "max_counts": int(counts_per_barcode.max()),
            "min_detected_genes": int(genes_per_barcode.min()),
            "median_detected_genes": float(np.median(genes_per_barcode)),
            "max_detected_genes": int(genes_per_barcode.max()),
        })

summary_df = pd.DataFrame(summary)
metrics_df = pd.DataFrame(barcode_metrics)

summary_df.to_csv(
    OUT / "final_matrix_qc_summary.tsv",
    sep="\t", index=False
)

metrics_df.to_csv(
    OUT / "per_barcode_qc_metrics.tsv",
    sep="\t", index=False
)

print("\n=== FINAL MATRIX QC ===")
print(summary_df.to_string(index=False))

print("\n=== ZERO-COUNT BARCODE SUMMARY ===")
print(
    metrics_df.groupby(["sample", "branch"])["zero_count"]
    .sum().to_string()
)

print("\nSaved to:", OUT)
