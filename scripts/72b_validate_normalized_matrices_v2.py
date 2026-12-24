#!/usr/bin/env python3

from pathlib import Path
import numpy as np
import pandas as pd
from scipy import sparse
from scipy.io import mmread

RESULTS = Path("results/GSE251966")

INPUT_A = RESULTS / "analysis_matrices_filtered" / "A_common_sc288"
INPUT_B = RESULTS / "analysis_matrices_filtered" / "B_full_exp1"
NORMALIZED = RESULTS / "normalized_matrices_v2" / "A_common_sc288"
OUT = RESULTS / "normalization_validation_v2"

SAMPLES = ["exp1s1", "exp1s2", "exp1s3", "exp3s1", "exp3s2"]
TARGET_SUM = 10000.0
TOLERANCE = 1e-8

OUT.mkdir(parents=True, exist_ok=True)
summary = []

for sample in SAMPLES:

    dir_a = INPUT_A / sample
    dir_norm = NORMALIZED / sample

    raw_a = mmread(dir_a / "counts.mtx").tocsr().astype(np.float64)
    norm = mmread(dir_norm / "log1p_cp10k.mtx").tocsr()

    barcodes_a = pd.read_csv(
        dir_a / "barcodes.tsv",
        sep="\t", header=None, dtype=str
    ).iloc[:, 0].tolist()

    barcodes_norm = pd.read_csv(
        dir_norm / "barcodes.tsv",
        sep="\t", header=None, dtype=str
    ).iloc[:, 0].tolist()

    genes_a = pd.read_csv(
        dir_a / "genes.tsv", sep="\t", dtype=str
    )["gene_id"].tolist()

    genes_norm = pd.read_csv(
        dir_norm / "genes.tsv", sep="\t", dtype=str
    )["gene_id"].tolist()

    if sample.startswith("exp1"):
        raw_total = mmread(
            INPUT_B / sample / "counts.mtx"
        ).tocsr().astype(np.float64)

        barcodes_total = pd.read_csv(
            INPUT_B / sample / "barcodes.tsv",
            sep="\t", header=None, dtype=str
        ).iloc[:, 0].tolist()

        if barcodes_a != barcodes_total:
            raise ValueError(f"{sample}: A/B barcode order mismatch")

        denominator_source = "B_full_exp1_all_genes"
    else:
        raw_total = raw_a.copy()
        denominator_source = "A_common_sc288"

    if raw_a.shape != norm.shape:
        raise ValueError(f"{sample}: matrix dimensions differ")

    if genes_a != genes_norm:
        raise ValueError(f"{sample}: gene order mismatch")

    if barcodes_a != barcodes_norm:
        raise ValueError(f"{sample}: barcode order mismatch")

    if not np.isfinite(norm.data).all() or (norm.data < 0).any():
        raise ValueError(f"{sample}: invalid normalized values")

    library_sizes = np.asarray(raw_total.sum(axis=0)).ravel()

    if (library_sizes <= 0).any():
        raise ValueError(f"{sample}: zero library size")

    factors = TARGET_SUM / library_sizes

    expected = raw_a @ sparse.diags(factors)
    expected = expected.tocsr()
    expected.data = np.log1p(expected.data)

    difference = norm - expected
    max_difference = (
        float(np.max(np.abs(difference.data)))
        if difference.nnz else 0.0
    )

    if max_difference > TOLERANCE:
        raise ValueError(
            f"{sample}: formula mismatch ({max_difference})"
        )

    saved_factors = pd.read_csv(
        dir_norm / "normalization_factors.tsv",
        sep="\t"
    )

    factor_difference = np.max(
        np.abs(
            saved_factors["normalization_factor"].to_numpy()
            - factors
        )
    )

    if factor_difference > TOLERANCE:
        raise ValueError(f"{sample}: saved factors mismatch")

    sc288_fraction = (
        np.asarray(raw_a.sum(axis=0)).ravel() / library_sizes
    )

    summary.append({
        "sample": sample,
        "denominator_source": denominator_source,
        "n_genes": raw_a.shape[0],
        "n_barcodes": raw_a.shape[1],
        "median_library_size": float(np.median(library_sizes)),
        "median_sc288_fraction": float(np.median(sc288_fraction)),
        "max_matrix_difference": max_difference,
        "max_factor_difference": float(factor_difference),
        "validation": "PASS"
    })

result = pd.DataFrame(summary)

result.to_csv(
    OUT / "normalization_v2_validation_summary.tsv",
    sep="\t",
    index=False
)

print("\n=== NORMALIZATION V2 VALIDATION ===")
print(result.to_string(index=False))
print("\nAll five samples passed.")
print("Saved to:", OUT)
