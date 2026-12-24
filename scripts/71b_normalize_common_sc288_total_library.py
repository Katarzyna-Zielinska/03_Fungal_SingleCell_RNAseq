#!/usr/bin/env python3

"""
Project 3 — Script 71b
CP10K + log1p normalization of the common SC288 gene matrix.

For exp1 samples:
    Size factors are calculated from all genes in B_full_exp1.
    Factors are applied to the SC288-only matrix.

For exp3 samples:
    Size factors are calculated from the SC288 matrix.

Original raw and normalized matrices remain unchanged.
"""

from pathlib import Path
import numpy as np
import pandas as pd
from scipy import sparse
from scipy.io import mmread, mmwrite

RESULTS = Path("results/GSE251966")

INPUT_A = RESULTS / "analysis_matrices_filtered" / "A_common_sc288"
INPUT_B = RESULTS / "analysis_matrices_filtered" / "B_full_exp1"

OUTPUT = RESULTS / "normalized_matrices_v2" / "A_common_sc288"

SAMPLES = ["exp1s1", "exp1s2", "exp1s3", "exp3s1", "exp3s2"]
TARGET_SUM = 10000.0

OUTPUT.mkdir(parents=True, exist_ok=True)

summary = []

for sample in SAMPLES:

    dir_a = INPUT_A / sample
    output_dir = OUTPUT / sample
    output_dir.mkdir(parents=True, exist_ok=True)

    matrix_a = mmread(dir_a / "counts.mtx").tocsr().astype(np.float64)

    barcodes_a = pd.read_csv(
        dir_a / "barcodes.tsv",
        sep="\t",
        header=None,
        dtype=str
    ).iloc[:, 0].tolist()

    genes_a = pd.read_csv(
        dir_a / "genes.tsv",
        sep="\t",
        dtype=str
    )["gene_id"].tolist()

    if sample.startswith("exp1"):

        dir_b = INPUT_B / sample

        matrix_total = mmread(
            dir_b / "counts.mtx"
        ).tocsr().astype(np.float64)

        barcodes_total = pd.read_csv(
            dir_b / "barcodes.tsv",
            sep="\t",
            header=None,
            dtype=str
        ).iloc[:, 0].tolist()

        if barcodes_a != barcodes_total:
            raise ValueError(
                f"{sample}: barcode order differs between A and B"
            )

        denominator_source = "B_full_exp1_all_genes"

    else:

        matrix_total = matrix_a.copy()
        denominator_source = "A_common_sc288"

    if matrix_total.shape[1] != matrix_a.shape[1]:
        raise ValueError(f"{sample}: barcode dimensions differ")

    if not np.isfinite(matrix_a.data).all():
        raise ValueError(f"{sample}: non-finite raw values")

    if (matrix_a.data < 0).any():
        raise ValueError(f"{sample}: negative raw values")

    library_sizes = np.asarray(
        matrix_total.sum(axis=0)
    ).ravel()

    if (library_sizes <= 0).any():
        raise ValueError(f"{sample}: zero total library")

    size_factors = TARGET_SUM / library_sizes

    normalized = matrix_a @ sparse.diags(size_factors)
    normalized = normalized.tocsr()

    normalized.data = np.log1p(normalized.data)

    mmwrite(
        output_dir / "log1p_cp10k.mtx",
        normalized
    )

    pd.DataFrame({
        "barcode": barcodes_a,
        "normalization_library_size": library_sizes,
        "normalization_factor": size_factors
    }).to_csv(
        output_dir / "normalization_factors.tsv",
        sep="\t",
        index=False
    )

    pd.DataFrame({
        "gene_id": genes_a
    }).to_csv(
        output_dir / "genes.tsv",
        sep="\t",
        index=False
    )

    pd.DataFrame({
        "barcode": barcodes_a
    }).to_csv(
        output_dir / "barcodes.tsv",
        sep="\t",
        index=False,
        header=False
    )

    summary.append({
        "sample": sample,
        "n_genes": matrix_a.shape[0],
        "n_barcodes": matrix_a.shape[1],
        "normalization_denominator": denominator_source,
        "median_total_library_size": float(np.median(library_sizes)),
        "min_total_library_size": int(library_sizes.min()),
        "max_total_library_size": int(library_sizes.max()),
        "median_size_factor": float(np.median(size_factors)),
        "normalized_nonzero_entries": normalized.nnz,
        "normalization": "CP10K + log1p",
        "target_sum": TARGET_SUM
    })

summary_df = pd.DataFrame(summary)

summary_df.to_csv(
    OUTPUT / "normalization_summary.tsv",
    sep="\t",
    index=False
)

print("\n=== NORMALIZATION V2 SUMMARY ===")
print(summary_df.to_string(index=False))

print("\nSaved normalized matrices to:")
print(OUTPUT)
