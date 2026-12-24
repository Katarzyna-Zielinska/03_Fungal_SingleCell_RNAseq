#!/usr/bin/env python3

from pathlib import Path
import pandas as pd
import numpy as np
from scipy.io import mmread, mmwrite
from scipy import sparse

BASE = Path("notebooks/Brettner et al yeast SPLiTseq data")
RESULTS = Path("results/GSE251966")
SETS = RESULTS / "analysis_gene_sets"
OUT = RESULTS / "analysis_matrices"

SAMPLES = ["exp1s1", "exp1s2", "exp1s3", "exp3s1", "exp3s2"]
EXP1 = ["exp1s1", "exp1s2", "exp1s3"]

OUT.mkdir(parents=True, exist_ok=True)

branch_a = pd.read_csv(
    SETS / "branch_A_common_sc288_genes.tsv",
    sep="\t",
    dtype=str
)

branch_b = pd.read_csv(
    SETS / "branch_B_full_exp1_genes.tsv",
    sep="\t",
    dtype=str
)

gene_sets = {
    "A_common_sc288": set(branch_a["gene_id"]),
    "B_full_exp1": set(branch_b["gene_id"]),
}

summary = []


def load_sample(sample):
    raw = BASE / sample / "GeneFull" / "raw"

    matrix = mmread(raw / "matrix.mtx").tocsr()

    features = pd.read_csv(
        raw / "features.tsv",
        sep="\t",
        header=None,
        dtype=str
    )

    barcodes = pd.read_csv(
        raw / "barcodes.tsv",
        sep="\t",
        header=None,
        dtype=str
    ).iloc[:, 0]

    if matrix.shape[0] != len(features):
        raise ValueError(f"{sample}: feature dimension mismatch")

    if matrix.shape[1] != len(barcodes):
        raise ValueError(f"{sample}: barcode dimension mismatch")

    values = matrix.data

    if len(values):
        if not np.isfinite(values).all():
            raise ValueError(f"{sample}: non-finite values")
        if (values < 0).any():
            raise ValueError(f"{sample}: negative counts")
        if not np.equal(values, np.floor(values)).all():
            raise ValueError(f"{sample}: non-integer counts")

    return matrix, features, barcodes


for sample in SAMPLES:
    matrix, features, barcodes = load_sample(sample)

    gene_ids = features.iloc[:, 0].astype(str)
    original_index = pd.Series(
        np.arange(len(gene_ids)),
        index=gene_ids
    )

    branches = ["A_common_sc288"]
    if sample in EXP1:
        branches.append("B_full_exp1")

    for branch in branches:
        genes = gene_sets[branch]

        missing = genes - set(gene_ids)
        if missing:
            raise ValueError(
                f"{sample}/{branch}: {len(missing)} genes missing"
            )

        selected_ids = sorted(genes)
        row_indices = original_index.loc[selected_ids].to_numpy()

        selected = matrix[row_indices, :].tocsr()

        output_dir = OUT / branch / sample
        output_dir.mkdir(parents=True, exist_ok=True)

        mmwrite(output_dir / "counts.mtx", selected)

        pd.DataFrame({
            "gene_id": selected_ids
        }).to_csv(
            output_dir / "genes.tsv",
            sep="\t",
            index=False
        )

        barcodes.to_frame().to_csv(
            output_dir / "barcodes.tsv",
            sep="\t",
            index=False,
            header=False
        )

        summary.append({
            "branch": branch,
            "sample": sample,
            "n_genes": selected.shape[0],
            "n_barcodes": selected.shape[1],
            "nonzero_entries": selected.nnz,
            "total_counts": int(selected.sum()),
            "integer_counts": True,
        })

summary_df = pd.DataFrame(summary)

summary_df.to_csv(
    OUT / "matrix_build_summary.tsv",
    sep="\t",
    index=False
)

print("\n=== MATRIX BUILD SUMMARY ===")
print(summary_df.to_string(index=False))

print("\nSaved to:", OUT)
