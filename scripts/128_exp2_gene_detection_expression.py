#!/usr/bin/env python3

from pathlib import Path

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt

from scipy.io import mmread
from scipy.sparse import csr_matrix


# ============================================================
# SCRIPT 128
# EXP2 — GENE DETECTION AND EXPRESSION ANALYSIS
# ============================================================

ROOT = Path.cwd()

INPUT = (
    ROOT
    / "results/GSE251966/exp2_species_specific_matrices/primary_A"
)

OUTPUT = (
    ROOT
    / "results/GSE251966/exp2_expression_analysis"
)

SAMPLES = ["exp2s1", "exp2s2"]

OUTPUT.mkdir(parents=True, exist_ok=True)


def read_one_column(path):
    return pd.read_csv(
        path,
        sep="\t",
        header=None,
        dtype=str
    ).iloc[:, 0].str.strip().tolist()


def load_sample(sample):

    folder = INPUT / sample

    matrix = mmread(folder / "counts.mtx").tocsr()
    genes = read_one_column(folder / "genes.tsv")
    barcodes = read_one_column(folder / "barcodes.tsv")

    if matrix.shape != (len(genes), len(barcodes)):
        raise ValueError(
            f"{sample}: matrix dimensions do not match identifiers"
        )

    if len(set(genes)) != len(genes):
        raise ValueError(f"{sample}: duplicated gene IDs")

    if len(set(barcodes)) != len(barcodes):
        raise ValueError(f"{sample}: duplicated barcodes")

    if not np.allclose(matrix.data, np.round(matrix.data)):
        raise ValueError(f"{sample}: non-integer counts")

    if (matrix.data < 0).any():
        raise ValueError(f"{sample}: negative counts")

    return matrix, genes, barcodes


# ============================================================
# 1. LOAD BOTH REPLICATES
# ============================================================

print("=" * 65)
print("SCRIPT 128: EXP2 GENE DETECTION AND EXPRESSION")
print("=" * 65)

sample_matrices = {}
sample_barcodes = {}

for sample in SAMPLES:

    matrix, genes, barcodes = load_sample(sample)

    sample_matrices[sample] = matrix
    sample_barcodes[sample] = barcodes

    print(
        f"{sample}: {matrix.shape[0]} genes, "
        f"{matrix.shape[1]} cells, "
        f"{int(matrix.sum())} counts"
    )

if not (
    read_one_column(INPUT / SAMPLES[0] / "genes.tsv")
    ==
    read_one_column(INPUT / SAMPLES[1] / "genes.tsv")
):
    raise ValueError("Gene order differs between replicates")


# ============================================================
# 2. CALCULATE GENE-LEVEL METRICS
# ============================================================

results = []

for i, gene in enumerate(genes):

    row = {
        "gene_id": gene,
    }

    total_counts = 0
    total_detected = 0
    total_cells = 0

    for sample in SAMPLES:

        matrix = sample_matrices[sample]
        values = np.asarray(matrix.getrow(i).toarray()).ravel()

        n_cells = len(values)
        detected = int(np.sum(values > 0))
        counts = int(np.sum(values))

        row[f"{sample}_counts"] = counts
        row[f"{sample}_detected_cells"] = detected
        row[f"{sample}_detection_fraction"] = (
            detected / n_cells if n_cells else 0
        )
        row[f"{sample}_mean_counts_per_cell"] = (
            counts / n_cells if n_cells else 0
        )

        total_counts += counts
        total_detected += detected
        total_cells += n_cells

    row["total_counts"] = total_counts
    row["detected_cells"] = total_detected
    row["detection_fraction"] = (
        total_detected / total_cells if total_cells else 0
    )

    results.append(row)


df = pd.DataFrame(results)

df = df.sort_values(
    ["detected_cells", "total_counts"],
    ascending=[False, False]
).reset_index(drop=True)


# ============================================================
# 3. SAVE COMPLETE GENE TABLE
# ============================================================

df.to_csv(
    OUTPUT / "exp2_gene_detection_expression.tsv",
    sep="\t",
    index=False
)


# ============================================================
# 4. DETECTION THRESHOLD TABLES
# ============================================================

for threshold in [1, 2, 3]:

    detected = df[df["total_counts"] >= threshold].copy()

    detected.to_csv(
        OUTPUT / f"genes_with_at_least_{threshold}_counts.tsv",
        sep="\t",
        index=False
    )


# ============================================================
# 5. SAMPLE-LEVEL SUMMARY
# ============================================================

summary = []

for sample in SAMPLES:

    matrix = sample_matrices[sample]

    n_cells = matrix.shape[1]
    n_genes = matrix.shape[0]

    detected_per_cell = np.asarray(
        (matrix > 0).sum(axis=0)
    ).ravel()

    counts_per_cell = np.asarray(
        matrix.sum(axis=0)
    ).ravel()

    summary.append({
        "sample": sample,
        "cells": n_cells,
        "genes_in_reference": n_genes,
        "total_counts": int(matrix.sum()),
        "genes_detected_at_least_once": int(
            np.sum(np.asarray((matrix > 0).sum(axis=1)).ravel() > 0)
        ),
        "median_counts_per_cell": float(
            np.median(counts_per_cell)
        ),
        "median_detected_genes_per_cell": float(
            np.median(detected_per_cell)
        ),
    })

summary_df = pd.DataFrame(summary)

summary_df.to_csv(
    OUTPUT / "exp2_sample_expression_summary.tsv",
    sep="\t",
    index=False
)


# ============================================================
# 6. TOP 30 GENES BY DETECTION
# ============================================================

top = df.head(30).sort_values(
    "detected_cells",
    ascending=True
)

plt.figure(figsize=(10, 9))

plt.barh(
    top["gene_id"],
    top["detected_cells"]
)

plt.xlabel("Number of cells with detected expression")
plt.ylabel("Gene ID")
plt.title("Top 30 genes by detection frequency — exp2 Tier A")

plt.tight_layout()

plt.savefig(
    OUTPUT / "top30_gene_detection.png",
    dpi=300
)

plt.close()


# ============================================================
# 7. DETECTION DISTRIBUTION
# ============================================================

plt.figure(figsize=(8, 5))

plt.hist(
    df["detected_cells"],
    bins=np.arange(-0.5, len(SAMPLES) * 0 + 25.5, 1)
)

plt.xlabel("Number of cells with detected expression")
plt.ylabel("Number of genes")
plt.title("Gene detection frequency across 24 cells")

plt.tight_layout()

plt.savefig(
    OUTPUT / "gene_detection_distribution.png",
    dpi=300
)

plt.close()


# ============================================================
# 8. REPORT
# ============================================================

with open(
    OUTPUT / "script128_report.txt",
    "w",
    encoding="utf-8"
) as handle:

    handle.write("SCRIPT 128 — EXP2 GENE EXPRESSION ANALYSIS\n")
    handle.write("=" * 60 + "\n\n")

    handle.write(summary_df.to_string(index=False))
    handle.write("\n\n")

    handle.write(
        f"Genes in reference: {len(df)}\n"
    )

    handle.write(
        f"Genes detected in at least one cell: "
        f"{int((df['detected_cells'] > 0).sum())}\n"
    )

    handle.write(
        f"Genes detected in at least 6 cells: "
        f"{int((df['detected_cells'] >= 6).sum())}\n"
    )

    handle.write(
        f"Genes detected in at least 12 cells: "
        f"{int((df['detected_cells'] >= 12).sum())}\n"
    )

    handle.write(
        "\nThis is descriptive analysis of raw counts.\n"
        "No differential expression test was performed.\n"
    )


print("\n===== SAMPLE SUMMARY =====")
print(summary_df.to_string(index=False))

print("\n===== DETECTION SUMMARY =====")
print("Genes in reference:", len(df))
print(
    "Genes detected in at least one cell:",
    int((df["detected_cells"] > 0).sum())
)
print(
    "Genes detected in at least 6 cells:",
    int((df["detected_cells"] >= 6).sum())
)
print(
    "Genes detected in at least 12 cells:",
    int((df["detected_cells"] >= 12).sum())
)

print("\nOVERALL: PASS")
print("Output:", OUTPUT)
