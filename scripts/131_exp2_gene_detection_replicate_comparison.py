
#!/usr/bin/env python3

"""
Script 131
Gene detection and replicate comparison for GSE251966 experiment 2.

Compares:
    - primary_A: Tier A cells
    - extended_AB: Tier A + Tier B cells

Samples:
    - exp2s1
    - exp2s2

Input:
    results/GSE251966/exp2_species_specific_matrices/

Output:
    results/GSE251966/exp2_replicate_gene_analysis/

This is a descriptive, exploratory analysis.
It does NOT perform differential expression testing.
"""

from pathlib import Path
import sys

import numpy as np
import pandas as pd
import scipy.io
import matplotlib.pyplot as plt


# ------------------------------------------------------------
# 1. PATHS AND SETTINGS
# ------------------------------------------------------------

PROJECT = Path.cwd()

INPUT_BASE = (
    PROJECT
    / "results/GSE251966/exp2_species_specific_matrices"
)

OUTPUT_DIR = (
    PROJECT
    / "results/GSE251966/exp2_replicate_gene_analysis"
)

OUTPUT_DIR.mkdir(parents=True, exist_ok=True)

DATASETS = ["primary_A", "extended_AB"]
SAMPLES = ["exp2s1", "exp2s2"]


# ------------------------------------------------------------
# 2. INPUT FUNCTIONS
# ------------------------------------------------------------

def read_first_column(path):
    """
    Reads gene IDs or barcodes from a TSV file.
    Uses the first column and removes empty entries.
    """

    if not path.exists():
        raise FileNotFoundError(f"Missing file: {path}")

    df = pd.read_csv(
        path,
        sep="\t",
        header=None,
        dtype=str,
        comment="#"
    )

    values = df.iloc[:, 0].astype(str).str.strip()

    # Remove a possible header row
    header_values = {
        "gene_id", "gene", "geneid",
        "barcode", "barcodes", "feature_id"
    }

    if len(values) > 0 and values.iloc[0].lower() in header_values:
        values = values.iloc[1:]

    values = values[values != ""].tolist()

    return values


def load_sample(dataset, sample):
    """
    Loads a MatrixMarket count matrix and its gene/barcode files.
    """

    sample_dir = INPUT_BASE / dataset / sample

    matrix_path = sample_dir / "counts.mtx"
    genes_path = sample_dir / "genes.tsv"
    barcodes_path = sample_dir / "barcodes.tsv"

    for path in [matrix_path, genes_path, barcodes_path]:
        if not path.exists():
            raise FileNotFoundError(
                f"Required input file not found: {path}"
            )

    matrix = scipy.io.mmread(matrix_path).tocsr()

    genes = read_first_column(genes_path)
    barcodes = read_first_column(barcodes_path)

    # Expected orientation: genes x cells
    if matrix.shape != (len(genes), len(barcodes)):
        raise ValueError(
            f"Dimension mismatch for {dataset}/{sample}\n"
            f"Matrix: {matrix.shape}\n"
            f"Genes: {len(genes)}\n"
            f"Barcodes: {len(barcodes)}"
        )

    if matrix.data.size and np.any(matrix.data < 0):
        raise ValueError(
            f"Negative counts detected in {dataset}/{sample}"
        )

    if matrix.data.size and not np.all(
        np.equal(matrix.data, np.floor(matrix.data))
    ):
        raise ValueError(
            f"Non-integer values detected in {dataset}/{sample}"
        )

    if len(set(genes)) != len(genes):
        raise ValueError(
            f"Duplicate gene IDs detected in {dataset}/{sample}"
        )

    if len(set(barcodes)) != len(barcodes):
        raise ValueError(
            f"Duplicate barcodes detected in {dataset}/{sample}"
        )

    return matrix, genes, barcodes


# ------------------------------------------------------------
# 3. GENE-LEVEL DETECTION
# ------------------------------------------------------------

def analyse_sample(dataset, sample):

    matrix, genes, barcodes = load_sample(dataset, sample)

    n_cells = matrix.shape[1]

    total_counts = np.asarray(
        matrix.sum(axis=1)
    ).ravel()

    detected_cells = np.asarray(
        (matrix > 0).sum(axis=1)
    ).ravel()

    detection_fraction = detected_cells / n_cells

    mean_counts_per_cell = total_counts / n_cells

    gene_table = pd.DataFrame({
        "gene_id": genes,
        "sample": sample,
        "dataset": dataset,
        "total_counts": total_counts,
        "detected_cells": detected_cells,
        "detection_fraction": detection_fraction,
        "mean_counts_per_cell": mean_counts_per_cell,
    })

    cell_counts = np.asarray(
        matrix.sum(axis=0)
    ).ravel()

    cell_detected_genes = np.asarray(
        (matrix > 0).sum(axis=0)
    ).ravel()

    cell_table = pd.DataFrame({
        "sample": sample,
        "dataset": dataset,
        "barcode": barcodes,
        "total_counts": cell_counts,
        "detected_genes": cell_detected_genes,
    })

    sample_summary = {
        "dataset": dataset,
        "sample": sample,
        "number_of_cells": n_cells,
        "number_of_genes_in_matrix": len(genes),
        "genes_detected_at_least_once": int(
            np.sum(detected_cells >= 1)
        ),
        "genes_detected_in_at_least_2_cells": int(
            np.sum(detected_cells >= 2)
        ),
        "genes_detected_in_at_least_5_cells": int(
            np.sum(detected_cells >= 5)
        ),
        "genes_detected_in_at_least_50_percent_cells": int(
            np.sum(detection_fraction >= 0.5)
        ),
        "total_counts": int(total_counts.sum()),
        "median_counts_per_cell": float(
            np.median(cell_counts)
        ),
        "median_genes_per_cell": float(
            np.median(cell_detected_genes)
        ),
    }

    return gene_table, cell_table, sample_summary


# ------------------------------------------------------------
# 4. ANALYSE ALL DATASETS
# ------------------------------------------------------------

all_gene_tables = []
all_cell_tables = []
all_summaries = []

for dataset in DATASETS:

    print("\n" + "=" * 70)
    print(f"DATASET: {dataset}")
    print("=" * 70)

    for sample in SAMPLES:

        print(f"\nProcessing {dataset}/{sample} ...")

        gene_table, cell_table, summary = analyse_sample(
            dataset,
            sample
        )

        all_gene_tables.append(gene_table)
        all_cell_tables.append(cell_table)
        all_summaries.append(summary)

        print(
            f"Cells: {summary['number_of_cells']}; "
            f"genes detected: "
            f"{summary['genes_detected_at_least_once']}; "
            f"total counts: {summary['total_counts']}"
        )


genes_all = pd.concat(
    all_gene_tables,
    ignore_index=True
)

cells_all = pd.concat(
    all_cell_tables,
    ignore_index=True
)

summaries = pd.DataFrame(all_summaries)


# ------------------------------------------------------------
# 5. SAVE BASIC TABLES
# ------------------------------------------------------------

genes_all.to_csv(
    OUTPUT_DIR / "script131_gene_detection_all.tsv",
    sep="\t",
    index=False
)

cells_all.to_csv(
    OUTPUT_DIR / "script131_cell_expression_summary.tsv",
    sep="\t",
    index=False
)

summaries.to_csv(
    OUTPUT_DIR / "script131_sample_summary.tsv",
    sep="\t",
    index=False
)


# ------------------------------------------------------------
# 6. COMPARE REPLICATES WITHIN EACH DATASET
# ------------------------------------------------------------

overlap_rows = []

for dataset in DATASETS:

    subset = genes_all[
        genes_all["dataset"] == dataset
    ]

    s1 = subset[
        subset["sample"] == "exp2s1"
    ].set_index("gene_id")

    s2 = subset[
        subset["sample"] == "exp2s2"
    ].set_index("gene_id")

    if set(s1.index) != set(s2.index):
        raise ValueError(
            f"Gene ID sets differ between replicates in {dataset}"
        )

    detected_s1 = set(
        s1.index[s1["detected_cells"] > 0]
    )

    detected_s2 = set(
        s2.index[s2["detected_cells"] > 0]
    )

    shared = detected_s1 & detected_s2
    only_s1 = detected_s1 - detected_s2
    only_s2 = detected_s2 - detected_s1

    union = detected_s1 | detected_s2

    jaccard = (
        len(shared) / len(union)
        if union else np.nan
    )

    overlap_rows.append({
        "dataset": dataset,
        "genes_detected_exp2s1": len(detected_s1),
        "genes_detected_exp2s2": len(detected_s2),
        "genes_detected_in_both_replicates": len(shared),
        "genes_only_exp2s1": len(only_s1),
        "genes_only_exp2s2": len(only_s2),
        "genes_in_union": len(union),
        "jaccard_similarity": jaccard,
    })

    overlap_dir = OUTPUT_DIR / dataset
    overlap_dir.mkdir(exist_ok=True)

    pd.DataFrame({
        "gene_id": sorted(shared)
    }).to_csv(
        overlap_dir / "genes_detected_in_both_replicates.tsv",
        sep="\t",
        index=False
    )

    pd.DataFrame({
        "gene_id": sorted(only_s1)
    }).to_csv(
        overlap_dir / "genes_detected_only_exp2s1.tsv",
        sep="\t",
        index=False
    )

    pd.DataFrame({
        "gene_id": sorted(only_s2)
    }).to_csv(
        overlap_dir / "genes_detected_only_exp2s2.tsv",
        sep="\t",
        index=False
    )


overlap_table = pd.DataFrame(overlap_rows)

overlap_table.to_csv(
    OUTPUT_DIR / "script131_replicate_gene_overlap.tsv",
    sep="\t",
    index=False
)


# ------------------------------------------------------------
# 7. COMPARE PRIMARY_A AND EXTENDED_AB
# ------------------------------------------------------------

sensitivity_rows = []

for sample in SAMPLES:

    primary = genes_all[
        (genes_all["dataset"] == "primary_A")
        & (genes_all["sample"] == sample)
    ].set_index("gene_id")

    extended = genes_all[
        (genes_all["dataset"] == "extended_AB")
        & (genes_all["sample"] == sample)
    ].set_index("gene_id")

    if set(primary.index) != set(extended.index):
        raise ValueError(
            f"Gene ID sets differ between primary_A and extended_AB "
            f"for {sample}"
        )

    comparison = pd.DataFrame({
        "gene_id": primary.index,
        "primary_A_total_counts": primary["total_counts"].values,
        "primary_A_detected_cells": primary["detected_cells"].values,
        "extended_AB_total_counts": extended["total_counts"].values,
        "extended_AB_detected_cells": extended["detected_cells"].values,
    })

    comparison["additional_counts_from_Tier_B"] = (
        comparison["extended_AB_total_counts"]
        - comparison["primary_A_total_counts"]
    )

    comparison["additional_detected_cells"] = (
        comparison["extended_AB_detected_cells"]
        - comparison["primary_A_detected_cells"]
    )

    comparison.to_csv(
        OUTPUT_DIR
        / f"script131_primary_vs_extended_{sample}.tsv",
        sep="\t",
        index=False
    )

    sensitivity_rows.append({
        "sample": sample,
        "genes_detected_primary_A": int(
            (primary["detected_cells"] > 0).sum()
        ),
        "genes_detected_extended_AB": int(
            (extended["detected_cells"] > 0).sum()
        ),
        "genes_detected_only_after_Tier_B_addition": int(
            (
                (primary["detected_cells"] == 0)
                & (extended["detected_cells"] > 0)
            ).sum()
        ),
        "additional_total_counts": int(
            comparison["additional_counts_from_Tier_B"].sum()
        ),
    })


sensitivity = pd.DataFrame(sensitivity_rows)

sensitivity.to_csv(
    OUTPUT_DIR / "script131_primary_extended_sensitivity.tsv",
    sep="\t",
    index=False
)


# ------------------------------------------------------------
# 8. TOP DETECTED GENES
# ------------------------------------------------------------

for dataset in DATASETS:

    subset = genes_all[
        genes_all["dataset"] == dataset
    ]

    pivot = subset.pivot(
        index="gene_id",
        columns="sample",
        values="detected_cells"
    ).fillna(0)

    counts = subset.pivot(
        index="gene_id",
        columns="sample",
        values="total_counts"
    ).fillna(0)

    top = pd.DataFrame({
        "gene_id": pivot.index,
        "exp2s1_detected_cells": pivot["exp2s1"].values,
        "exp2s2_detected_cells": pivot["exp2s2"].values,
        "total_detected_cells": (
            pivot["exp2s1"] + pivot["exp2s2"]
        ).values,
        "exp2s1_counts": counts["exp2s1"].values,
        "exp2s2_counts": counts["exp2s2"].values,
        "total_counts": (
            counts["exp2s1"] + counts["exp2s2"]
        ).values,
    })

    top = top.sort_values(
        ["total_detected_cells", "total_counts"],
        ascending=False
    )

    top.head(50).to_csv(
        OUTPUT_DIR / f"script131_top50_genes_{dataset}.tsv",
        sep="\t",
        index=False
    )


# ------------------------------------------------------------
# 9. PLOT REPLICATE OVERLAP
# ------------------------------------------------------------

plot_data = overlap_table.set_index("dataset")[
    [
        "genes_detected_in_both_replicates",
        "genes_only_exp2s1",
        "genes_only_exp2s2",
    ]
]

ax = plot_data.plot(
    kind="bar",
    stacked=True,
    figsize=(9, 6)
)

ax.set_title(
    "Gene detection overlap between exp2 replicates"
)
ax.set_xlabel("Dataset")
ax.set_ylabel("Number of detected genes")
ax.legend(
    [
        "Detected in both replicates",
        "Only exp2s1",
        "Only exp2s2"
    ]
)

plt.xticks(rotation=0)
plt.tight_layout()

plt.savefig(
    OUTPUT_DIR / "script131_replicate_gene_overlap.png",
    dpi=300
)

plt.close()


# ------------------------------------------------------------
# 10. REPORT
# ------------------------------------------------------------

report_path = OUTPUT_DIR / "script131_report.txt"

with open(report_path, "w", encoding="utf-8") as handle:

    handle.write("SCRIPT 131 - EXP2 GENE DETECTION ANALYSIS\n")
    handle.write("=" * 60 + "\n\n")

    handle.write("SAMPLE SUMMARY\n")
    handle.write(summaries.to_string(index=False))
    handle.write("\n\n")

    handle.write("REPLICATE GENE OVERLAP\n")
    handle.write(overlap_table.to_string(index=False))
    handle.write("\n\n")

    handle.write("PRIMARY_A VS EXTENDED_AB\n")
    handle.write(sensitivity.to_string(index=False))
    handle.write("\n\n")

    handle.write(
        "INTERPRETATION LIMITATIONS\n"
        "- This is a descriptive analysis.\n"
        "- Detection does not prove biological activity.\n"
        "- Replicate differences are not differential expression.\n"
        "- The number of cells is small.\n"
        "- Tier B cells are included only in extended_AB.\n"
    )


# ------------------------------------------------------------
# 11. FINAL SUMMARY
# ------------------------------------------------------------

print("\n" + "=" * 70)
print("SCRIPT 131 COMPLETED")
print("=" * 70)

print("\nREPLICATE OVERLAP:")
print(overlap_table.to_string(index=False))

print("\nPRIMARY_A VS EXTENDED_AB:")
print(sensitivity.to_string(index=False))

print("\nOUTPUT DIRECTORY:")
print(OUTPUT_DIR)

print("\nGenerated files:")
for path in sorted(OUTPUT_DIR.rglob("*")):
    if path.is_file():
        print(path.relative_to(OUTPUT_DIR))
