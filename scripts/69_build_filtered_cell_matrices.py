#!/usr/bin/env python3

from pathlib import Path
import pandas as pd
import numpy as np
from scipy.io import mmread, mmwrite

BASE = Path("notebooks/Brettner et al yeast SPLiTseq data")
RESULTS = Path("results/GSE251966")
SETS = RESULTS / "analysis_gene_sets"
OUT = RESULTS / "analysis_matrices_filtered"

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


def read_vector(path):
    return pd.read_csv(
        path, sep="\t", header=None, dtype=str
    ).iloc[:, 0].str.strip()


for sample in SAMPLES:
    raw = BASE / sample / "GeneFull" / "raw"

    matrix = mmread(raw / "matrix.mtx").tocsr()
    features = pd.read_csv(
        raw / "features.tsv",
        sep="\t",
        header=None,
        dtype=str
    )
    raw_barcodes = read_vector(raw / "barcodes.tsv")
    filtered_barcodes = read_vector(raw / "filtered_barcodes.tsv")

    gene_ids = features.iloc[:, 0].astype(str)

    if matrix.shape != (len(gene_ids), len(raw_barcodes)):
        raise ValueError(f"{sample}: matrix dimensions do not match metadata")

    if gene_ids.duplicated().any():
        raise ValueError(f"{sample}: duplicate gene IDs")

    if raw_barcodes.duplicated().any():
        raise ValueError(f"{sample}: duplicate raw barcodes")

    if filtered_barcodes.duplicated().any():
        raise ValueError(f"{sample}: duplicate filtered barcodes")

    barcode_index = pd.Series(
        np.arange(len(raw_barcodes)),
        index=raw_barcodes
    )

    missing_barcodes = set(filtered_barcodes) - set(raw_barcodes)
    if missing_barcodes:
        raise ValueError(
            f"{sample}: {len(missing_barcodes)} filtered barcodes missing"
        )

    col_indices = barcode_index.loc[filtered_barcodes].to_numpy()

    branches = ["A_common_sc288"]
    if sample in EXP1:
        branches.append("B_full_exp1")

    for branch in branches:
        genes = gene_sets[branch]

        gene_index = pd.Series(
            np.arange(len(gene_ids)),
            index=gene_ids
        )

        missing_genes = genes - set(gene_ids)
        if missing_genes:
            raise ValueError(
                f"{sample}/{branch}: {len(missing_genes)} genes missing"
            )

        selected_genes = sorted(genes)
        row_indices = gene_index.loc[selected_genes].to_numpy()

        filtered_matrix = matrix[row_indices, :][:, col_indices].tocsr()

        values = filtered_matrix.data
        if len(values):
            if not np.isfinite(values).all():
                raise ValueError(f"{sample}/{branch}: non-finite values")
            if (values < 0).any():
                raise ValueError(f"{sample}/{branch}: negative values")
            if not np.equal(values, np.floor(values)).all():
                raise ValueError(f"{sample}/{branch}: non-integer values")

        output_dir = OUT / branch / sample
        output_dir.mkdir(parents=True, exist_ok=True)

        mmwrite(output_dir / "counts.mtx", filtered_matrix)

        pd.DataFrame({"gene_id": selected_genes}).to_csv(
            output_dir / "genes.tsv",
            sep="\t",
            index=False
        )

        filtered_barcodes.to_frame().to_csv(
            output_dir / "barcodes.tsv",
            sep="\t",
            index=False,
            header=False
        )

        summary.append({
            "branch": branch,
            "sample": sample,
            "n_genes": filtered_matrix.shape[0],
            "n_barcodes": filtered_matrix.shape[1],
            "nonzero_entries": filtered_matrix.nnz,
            "total_counts": int(filtered_matrix.sum()),
            "integer_counts": True,
        })

summary_df = pd.DataFrame(summary)
summary_df.to_csv(
    OUT / "filtered_matrix_build_summary.tsv",
    sep="\t",
    index=False
)

print("\n=== FILTERED MATRIX SUMMARY ===")
print(summary_df.to_string(index=False))

print("\nTotal author-filtered barcodes:",
      summary_df.drop_duplicates("sample")["n_barcodes"].sum())

print("\nSaved to:", OUT)
