#!/usr/bin/env python3

"""
Project 3 — Script 73
Exploratory highly variable gene analysis.

Input:
    CP10K + log1p normalized SC288 matrices.

Method:
    1. Calculate mean and variance per gene.
    2. Calculate dispersion = variance / mean.
    3. Bin genes by mean expression.
    4. Calculate standardized dispersion within mean bins.
    5. Rank genes by standardized dispersion.

This is an exploratory Python analysis.
It is not a replacement for Seurat VST or scran modeling.
"""

from pathlib import Path
import numpy as np
import pandas as pd
from scipy.io import mmread

RESULTS = Path("results/GSE251966")

INPUT = RESULTS / "normalized_matrices_v2" / "A_common_sc288"
OUTPUT = RESULTS / "HVG_exploratory"

SAMPLES = ["exp1s1", "exp1s2", "exp1s3", "exp3s1", "exp3s2"]

N_BINS = 20
N_TOP_HVG = 2000

OUTPUT.mkdir(parents=True, exist_ok=True)

all_hvg = []

for sample in SAMPLES:

    print(f"\nProcessing {sample}...")

    sample_dir = INPUT / sample

    matrix = mmread(
        sample_dir / "log1p_cp10k.mtx"
    ).tocsr().astype(np.float64)

    genes = pd.read_csv(
        sample_dir / "genes.tsv",
        sep="\t",
        dtype=str
    )["gene_id"].tolist()

    if matrix.shape[0] != len(genes):
        raise ValueError(f"{sample}: gene dimension mismatch")

    if not np.isfinite(matrix.data).all():
        raise ValueError(f"{sample}: non-finite values")

    n_cells = matrix.shape[1]

    gene_sum = np.asarray(matrix.sum(axis=1)).ravel()
    gene_sum_sq = np.asarray(matrix.power(2).sum(axis=1)).ravel()

    mean = gene_sum / n_cells

    variance = (
        gene_sum_sq / n_cells
    ) - mean ** 2

    variance = np.maximum(variance, 0)

    dispersion = np.divide(
        variance,
        mean,
        out=np.zeros_like(variance),
        where=mean > 0
    )

    df = pd.DataFrame({
        "gene_id": genes,
        "mean_expression": mean,
        "variance": variance,
        "dispersion": dispersion
    })

    df["mean_bin"] = -1
    df["standardized_dispersion"] = 0.0

    expressed = df["mean_expression"] > 0
    n_expressed = int(expressed.sum())

    if n_expressed < 2:
        raise ValueError(f"{sample}: too few expressed genes")

    n_bins = min(N_BINS, n_expressed)

    ranks = df.loc[expressed, "mean_expression"].rank(
        method="first"
    )

    bins = pd.qcut(
        ranks,
        q=n_bins,
        labels=False,
        duplicates="drop"
    )

    df.loc[expressed, "mean_bin"] = bins.astype(int)

    for bin_id, indices in df.loc[expressed].groupby(
        "mean_bin"
    ).groups.items():

        values = df.loc[indices, "dispersion"]

        bin_mean = values.mean()
        bin_std = values.std(ddof=1)

        if pd.isna(bin_std) or bin_std == 0:
            scores = np.zeros(len(values))
        else:
            scores = (values - bin_mean) / bin_std

        df.loc[indices, "standardized_dispersion"] = scores

    df["rank"] = (
        df["standardized_dispersion"]
        .rank(method="min", ascending=False)
    )

    df = df.sort_values(
        ["standardized_dispersion", "variance"],
        ascending=[False, False]
    ).reset_index(drop=True)

    df["is_top_hvg"] = False
    top_n = min(N_TOP_HVG, n_expressed)

    df.loc[:top_n - 1, "is_top_hvg"] = True

    df.to_csv(
        OUTPUT / f"{sample}_gene_variability.tsv",
        sep="\t",
        index=False
    )

    selected = df[df["is_top_hvg"]].copy()
    selected.insert(0, "sample", sample)

    selected.to_csv(
        OUTPUT / f"{sample}_top_hvg.tsv",
        sep="\t",
        index=False
    )

    all_hvg.append(selected[["sample", "gene_id"]])

    print(f"Cells: {n_cells}")
    print(f"Genes: {len(genes)}")
    print(f"Expressed genes: {n_expressed}")
    print(f"Exploratory HVGs selected: {top_n}")

    print("\nTop 10 genes:")
    print(
        df[[
            "gene_id",
            "mean_expression",
            "variance",
            "standardized_dispersion"
        ]].head(10).to_string(index=False)
    )

    print("-" * 60)

combined = pd.concat(all_hvg, ignore_index=True)

frequency = (
    combined.groupby("gene_id")["sample"]
    .nunique()
    .reset_index(name="n_samples_with_hvg_status")
    .sort_values(
        ["n_samples_with_hvg_status", "gene_id"],
        ascending=[False, True]
    )
)

frequency.to_csv(
    OUTPUT / "hvg_recurrence_across_samples.tsv",
    sep="\t",
    index=False
)

print("\n=== HVG RECURRENCE ===")
print(
    frequency["n_samples_with_hvg_status"]
    .value_counts()
    .sort_index(ascending=False)
    .rename_axis("number_of_samples")
    .to_string()
)

print("\nSaved results to:")
print(OUTPUT)
