#!/usr/bin/env python3

from pathlib import Path
import numpy as np
import pandas as pd
from scipy.io import mmread

RESULTS = Path("results/GSE251966")

RAW = RESULTS / "analysis_matrices_filtered" / "A_common_sc288"
NORMALIZED = RESULTS / "normalized_matrices" / "A_common_sc288"
OUT = RESULTS / "normalization_validation"

SAMPLES = ["exp1s1", "exp1s2", "exp1s3", "exp3s1", "exp3s2"]
TARGET_SUM = 10000.0

OUT.mkdir(parents=True, exist_ok=True)

summary = []

for sample in SAMPLES:
    raw_dir = RAW / sample
    norm_dir = NORMALIZED / sample

    raw = mmread(raw_dir / "counts.mtx").tocsr().astype(np.float64)
    norm = mmread(norm_dir / "log1p_cp10k.mtx").tocsr()

    genes_raw = pd.read_csv(
        raw_dir / "genes.tsv", sep="\t"
    )["gene_id"].tolist()

    genes_norm = pd.read_csv(
        norm_dir / "genes.tsv", sep="\t"
    )["gene_id"].tolist()

    barcodes_raw = pd.read_csv(
        raw_dir / "barcodes.tsv", sep="\t",
        header=None
    ).iloc[:, 0].tolist()

    barcodes_norm = pd.read_csv(
        norm_dir / "barcodes.tsv", sep="\t",
        header=None
    ).iloc[:, 0].tolist()

    if raw.shape != norm.shape:
        raise ValueError(f"{sample}: matrix dimensions differ")

    if genes_raw != genes_norm:
        raise ValueError(f"{sample}: gene order differs")

    if barcodes_raw != barcodes_norm:
        raise ValueError(f"{sample}: barcode order differs")

    if not np.isfinite(norm.data).all():
        raise ValueError(f"{sample}: non-finite normalized values")

    if (norm.data < 0).any():
        raise ValueError(f"{sample}: negative normalized values")

    raw_library = np.asarray(raw.sum(axis=0)).ravel()

    if (raw_library <= 0).any():
        raise ValueError(f"{sample}: zero raw library")

    factors = TARGET_SUM / raw_library

    # Independently reconstruct expected CP10K + log1p values.
    expected = raw @ __import__(
        "scipy"
    ).sparse.diags(factors)

    expected = expected.tocsr()
    expected.data = np.log1p(expected.data)

    difference = norm - expected
    max_difference = (
        float(np.max(np.abs(difference.data)))
        if difference.nnz else 0.0
    )

    if max_difference > 1e-8:
        raise ValueError(
            f"{sample}: normalization formula mismatch "
            f"(max difference={max_difference})"
        )

    detected_genes = np.asarray((raw > 0).sum(axis=0)).ravel()

    summary.append({
        "sample": sample,
        "n_genes": raw.shape[0],
        "n_barcodes": raw.shape[1],
        "median_raw_counts": float(np.median(raw_library)),
        "median_detected_genes": float(np.median(detected_genes)),
        "median_log1p_value": float(np.median(norm.data)),
        "max_log1p_value": float(norm.data.max()) if norm.nnz else 0,
        "max_formula_difference": max_difference,
        "formula_valid": max_difference <= 1e-8,
    })

summary_df = pd.DataFrame(summary)

summary_df.to_csv(
    OUT / "normalization_validation_summary.tsv",
    sep="\t",
    index=False
)

print("\n=== NORMALIZATION VALIDATION ===")
print(summary_df.to_string(index=False))

print("\nAll five samples passed normalization validation.")
print("Saved to:", OUT)
