#!/usr/bin/env python3

"""
Project 3 — Script 71
Library-size normalization (CP10K) and log1p transformation.

Input:
    Five filtered raw count matrices from branch A.

Output:
    One normalized sparse matrix per sample.
    Per-barcode normalization factors.
    Normalization summary.

Raw count matrices remain unchanged.
"""

from pathlib import Path
import numpy as np
import pandas as pd
from scipy import sparse
from scipy.io import mmread, mmwrite

RESULTS = Path("results/GSE251966")
INPUT = RESULTS / "analysis_matrices_filtered" / "A_common_sc288"
OUTPUT = RESULTS / "normalized_matrices" / "A_common_sc288"

SAMPLES = ["exp1s1", "exp1s2", "exp1s3", "exp3s1", "exp3s2"]
TARGET_SUM = 10000.0

OUTPUT.mkdir(parents=True, exist_ok=True)

summary = []

for sample in SAMPLES:
    input_dir = INPUT / sample
    output_dir = OUTPUT / sample
    output_dir.mkdir(parents=True, exist_ok=True)

    matrix = mmread(input_dir / "counts.mtx").tocsr().astype(np.float64)

    genes = pd.read_csv(
        input_dir / "genes.tsv",
        sep="\t",
        dtype=str
    )["gene_id"].str.strip().tolist()

    barcodes = pd.read_csv(
        input_dir / "barcodes.tsv",
        sep="\t",
        header=None,
        dtype=str
    ).iloc[:, 0].str.strip().tolist()

    if matrix.shape != (len(genes), len(barcodes)):
        raise ValueError(f"{sample}: matrix dimensions do not match metadata")

    if not np.isfinite(matrix.data).all():
        raise ValueError(f"{sample}: non-finite raw counts")

    if (matrix.data < 0).any():
        raise ValueError(f"{sample}: negative raw counts")

    if not np.equal(matrix.data, np.floor(matrix.data)).all():
        raise ValueError(f"{sample}: raw counts are not integers")

    library_sizes = np.asarray(matrix.sum(axis=0)).ravel()

    if (library_sizes <= 0).any():
        raise ValueError(f"{sample}: zero-library barcode detected")

    size_factors = TARGET_SUM / library_sizes

    # Scale each barcode independently.
    normalized = matrix @ sparse.diags(size_factors)
    normalized = normalized.tocsr()

    # Log1p transformation, preserving sparse representation.
    normalized.data = np.log1p(normalized.data)

    if not np.isfinite(normalized.data).all():
        raise ValueError(f"{sample}: non-finite normalized values")

    mmwrite(output_dir / "log1p_cp10k.mtx", normalized)

    pd.DataFrame({"gene_id": genes}).to_csv(
        output_dir / "genes.tsv",
        sep="\t",
        index=False
    )

    pd.Series(barcodes).to_csv(
        output_dir / "barcodes.tsv",
        sep="\t",
        index=False,
        header=False
    )

    factors_df = pd.DataFrame({
        "barcode": barcodes,
        "raw_library_size": library_sizes.astype(np.int64),
        "normalization_factor": size_factors,
    })

    factors_df.to_csv(
        output_dir / "normalization_factors.tsv",
        sep="\t",
        index=False
    )

    summary.append({
        "sample": sample,
        "n_genes": len(genes),
        "n_barcodes": len(barcodes),
        "raw_total_counts": int(library_sizes.sum()),
        "median_library_size": float(np.median(library_sizes)),
        "min_library_size": int(library_sizes.min()),
        "max_library_size": int(library_sizes.max()),
        "median_size_factor": float(np.median(size_factors)),
        "normalized_nonzero_entries": normalized.nnz,
        "normalization": "CP10K + log1p",
        "target_sum": TARGET_SUM,
    })

summary_df = pd.DataFrame(summary)

summary_df.to_csv(
    OUTPUT / "normalization_summary.tsv",
    sep="\t",
    index=False
)

print("\n=== NORMALIZATION SUMMARY ===")
print(summary_df.to_string(index=False))

print("\nSaved normalized matrices to:")
print(OUTPUT)
