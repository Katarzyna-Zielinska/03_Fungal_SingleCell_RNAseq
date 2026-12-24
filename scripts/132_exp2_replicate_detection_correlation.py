
#!/usr/bin/env python3

"""
Script 132
Replicate comparison using gene detection frequency and mean counts.

Input:
    Script 131 output:
    results/GSE251966/exp2_replicate_gene_analysis/
        script131_gene_detection_all.tsv

Datasets:
    primary_A
    extended_AB

Samples:
    exp2s1
    exp2s2

Analysis:
    - Spearman correlation of gene detection fractions
    - Spearman correlation of mean counts per cell
    - Absolute differences between replicates
    - Stable and variable detection categories
    - Scatter plots

This is a descriptive exploratory analysis.
It is NOT differential expression analysis.
"""

from pathlib import Path

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt

from scipy.stats import spearmanr


# ------------------------------------------------------------
# 1. PATHS AND PARAMETERS
# ------------------------------------------------------------

PROJECT = Path.cwd()

INPUT_FILE = (
    PROJECT
    / "results/GSE251966/exp2_replicate_gene_analysis/"
    / "script131_gene_detection_all.tsv"
)

OUTPUT_DIR = (
    PROJECT
    / "results/GSE251966/exp2_replicate_correlation"
)

OUTPUT_DIR.mkdir(parents=True, exist_ok=True)

DATASETS = ["primary_A", "extended_AB"]

# Descriptive thresholds, not statistical significance thresholds.
MIN_DETECTION_BOTH = 0.25
MAX_DETECTION_DIFFERENCE = 0.20

TOP_N = 50


# ------------------------------------------------------------
# 2. LOAD AND VALIDATE INPUT
# ------------------------------------------------------------

if not INPUT_FILE.exists():
    raise FileNotFoundError(
        f"Input file not found: {INPUT_FILE}"
    )

df = pd.read_csv(INPUT_FILE, sep="\t")

required_columns = {
    "gene_id",
    "sample",
    "dataset",
    "total_counts",
    "detected_cells",
    "detection_fraction",
    "mean_counts_per_cell",
}

missing = required_columns - set(df.columns)

if missing:
    raise ValueError(
        f"Missing required columns: {sorted(missing)}"
    )

if df[list(required_columns)].isna().any().any():
    raise ValueError(
        "Missing values detected in required columns."
    )

if not set(df["sample"]).issubset({"exp2s1", "exp2s2"}):
    raise ValueError("Unexpected sample names.")

if not set(df["dataset"]).issubset(set(DATASETS)):
    raise ValueError("Unexpected dataset names.")

if df.duplicated(["dataset", "sample", "gene_id"]).any():
    raise ValueError(
        "Duplicate dataset/sample/gene records detected."
    )

print("Input validation passed.")
print("Records:", len(df))


# ------------------------------------------------------------
# 3. PREPARE OUTPUT COLLECTIONS
# ------------------------------------------------------------

summary_rows = []
all_comparisons = []


# ------------------------------------------------------------
# 4. ANALYSE EACH DATASET
# ------------------------------------------------------------

for dataset in DATASETS:

    print("\n" + "=" * 70)
    print("DATASET:", dataset)
    print("=" * 70)

    subset = df[df["dataset"] == dataset].copy()

    s1 = (
        subset[subset["sample"] == "exp2s1"]
        .set_index("gene_id")
        .sort_index()
    )

    s2 = (
        subset[subset["sample"] == "exp2s2"]
        .set_index("gene_id")
        .sort_index()
    )

    if len(s1) == 0 or len(s2) == 0:
        raise ValueError(
            f"Missing replicate data for {dataset}"
        )

    if set(s1.index) != set(s2.index):
        raise ValueError(
            f"Gene ID sets differ in {dataset}"
        )

    # Align both samples by gene ID.
    s2 = s2.loc[s1.index]

    comparison = pd.DataFrame({
        "gene_id": s1.index,

        "exp2s1_detected_cells":
            s1["detected_cells"].values,

        "exp2s2_detected_cells":
            s2["detected_cells"].values,

        "exp2s1_detection_fraction":
            s1["detection_fraction"].values,

        "exp2s2_detection_fraction":
            s2["detection_fraction"].values,

        "exp2s1_mean_counts_per_cell":
            s1["mean_counts_per_cell"].values,

        "exp2s2_mean_counts_per_cell":
            s2["mean_counts_per_cell"].values,

        "exp2s1_total_counts":
            s1["total_counts"].values,

        "exp2s2_total_counts":
            s2["total_counts"].values,
    })

    # --------------------------------------------------------
    # 4A. DIFFERENCES
    # --------------------------------------------------------

    comparison["detection_fraction_difference"] = (
        comparison["exp2s2_detection_fraction"]
        - comparison["exp2s1_detection_fraction"]
    )

    comparison["absolute_detection_difference"] = (
        comparison["detection_fraction_difference"].abs()
    )

    comparison["mean_counts_difference"] = (
        comparison["exp2s2_mean_counts_per_cell"]
        - comparison["exp2s1_mean_counts_per_cell"]
    )

    comparison["absolute_mean_counts_difference"] = (
        comparison["mean_counts_difference"].abs()
    )

    comparison["both_detected"] = (
        (comparison["exp2s1_detected_cells"] > 0)
        & (comparison["exp2s2_detected_cells"] > 0)
    )

    comparison["detection_category"] = np.select(
        [
            (
                (comparison["exp2s1_detection_fraction"] == 0)
                & (comparison["exp2s2_detection_fraction"] == 0)
            ),
            (
                (comparison["exp2s1_detection_fraction"] > 0)
                & (comparison["exp2s2_detection_fraction"] > 0)
            ),
            (
                (comparison["exp2s1_detection_fraction"] > 0)
                & (comparison["exp2s2_detection_fraction"] == 0)
            ),
            (
                (comparison["exp2s1_detection_fraction"] == 0)
                & (comparison["exp2s2_detection_fraction"] > 0)
            ),
        ],
        [
            "not_detected",
            "detected_in_both",
            "only_exp2s1",
            "only_exp2s2",
        ],
        default="unclassified"
    )

    # --------------------------------------------------------
    # 4B. DESCRIPTIVE STABILITY CATEGORY
    # --------------------------------------------------------

    comparison["stable_detection"] = (
        (comparison["exp2s1_detection_fraction"]
         >= MIN_DETECTION_BOTH)
        &
        (comparison["exp2s2_detection_fraction"]
         >= MIN_DETECTION_BOTH)
        &
        (comparison["absolute_detection_difference"]
         <= MAX_DETECTION_DIFFERENCE)
    )

    comparison["stable_detection_category"] = np.select(
        [
            comparison["stable_detection"],
            (
                comparison["both_detected"]
                & ~comparison["stable_detection"]
            ),
            comparison["detection_category"] == "only_exp2s1",
            comparison["detection_category"] == "only_exp2s2",
        ],
        [
            "stable_detection",
            "detected_both_but_variable",
            "only_exp2s1",
            "only_exp2s2",
        ],
        default="not_detected"
    )

    # --------------------------------------------------------
    # 4C. SPEARMAN CORRELATIONS
    # --------------------------------------------------------

    detection_corr = spearmanr(
        comparison["exp2s1_detection_fraction"],
        comparison["exp2s2_detection_fraction"]
    )

    mean_counts_corr = spearmanr(
        comparison["exp2s1_mean_counts_per_cell"],
        comparison["exp2s2_mean_counts_per_cell"]
    )

    summary_rows.append({
        "dataset": dataset,
        "number_of_genes": len(comparison),

        "spearman_detection_fraction":
            detection_corr.statistic,

        "pvalue_detection_fraction":
            detection_corr.pvalue,

        "spearman_mean_counts_per_cell":
            mean_counts_corr.statistic,

        "pvalue_mean_counts_per_cell":
            mean_counts_corr.pvalue,

        "genes_detected_in_both":
            int(comparison["both_detected"].sum()),

        "stable_detection_genes":
            int(comparison["stable_detection"].sum()),

        "genes_only_exp2s1":
            int(
                (comparison["detection_category"]
                 == "only_exp2s1").sum()
            ),

        "genes_only_exp2s2":
            int(
                (comparison["detection_category"]
                 == "only_exp2s2").sum()
            ),
    })

    # --------------------------------------------------------
    # 4D. SAVE GENE-LEVEL COMPARISON
    # --------------------------------------------------------

    comparison = comparison.sort_values(
        "absolute_detection_difference",
        ascending=False
    )

    comparison.to_csv(
        OUTPUT_DIR
        / f"script132_gene_replicate_comparison_{dataset}.tsv",
        sep="\t",
        index=False
    )

    all_comparisons.append(comparison)

    # --------------------------------------------------------
    # 4E. SAVE STABLE GENES
    # --------------------------------------------------------

    stable = comparison[
        comparison["stable_detection"]
    ].sort_values(
        [
            "exp2s1_detection_fraction",
            "exp2s2_detection_fraction"
        ],
        ascending=False
    )

    stable.to_csv(
        OUTPUT_DIR
        / f"script132_stable_detection_genes_{dataset}.tsv",
        sep="\t",
        index=False
    )

    # --------------------------------------------------------
    # 4F. TOP DIFFERENCES
    # --------------------------------------------------------

    top_variable = comparison.head(TOP_N)

    top_variable.to_csv(
        OUTPUT_DIR
        / f"script132_top_variable_detection_{dataset}.tsv",
        sep="\t",
        index=False
    )

    # --------------------------------------------------------
    # 4G. SCATTER PLOT: DETECTION FRACTION
    # --------------------------------------------------------

    plt.figure(figsize=(7, 7))

    plt.scatter(
        comparison["exp2s1_detection_fraction"],
        comparison["exp2s2_detection_fraction"],
        alpha=0.45,
        s=15
    )

    plt.plot(
        [0, 1],
        [0, 1],
        linestyle="--"
    )

    plt.xlabel("exp2s1 detection fraction")
    plt.ylabel("exp2s2 detection fraction")

    plt.title(
        f"Gene detection frequency: {dataset}"
    )

    plt.xlim(-0.02, 1.02)
    plt.ylim(-0.02, 1.02)

    plt.tight_layout()

    plt.savefig(
        OUTPUT_DIR
        / f"script132_detection_correlation_{dataset}.png",
        dpi=300
    )

    plt.close()

    # --------------------------------------------------------
    # 4H. SCATTER PLOT: MEAN COUNTS
    # --------------------------------------------------------

    plt.figure(figsize=(7, 7))

    plt.scatter(
        np.log1p(
            comparison["exp2s1_mean_counts_per_cell"]
        ),
        np.log1p(
            comparison["exp2s2_mean_counts_per_cell"]
        ),
        alpha=0.45,
        s=15
    )

    plt.xlabel("log1p mean counts per cell: exp2s1")
    plt.ylabel("log1p mean counts per cell: exp2s2")

    plt.title(
        f"Mean gene counts per cell: {dataset}"
    )

    plt.tight_layout()

    plt.savefig(
        OUTPUT_DIR
        / f"script132_mean_counts_correlation_{dataset}.png",
        dpi=300
    )

    plt.close()

    # --------------------------------------------------------
    # 4I. PRINT SUMMARY
    # --------------------------------------------------------

    print(
        "Spearman detection:",
        round(detection_corr.statistic, 4)
    )

    print(
        "Spearman mean counts:",
        round(mean_counts_corr.statistic, 4)
    )

    print(
        "Stable detection genes:",
        int(comparison["stable_detection"].sum())
    )


# ------------------------------------------------------------
# 5. SAVE GLOBAL RESULTS
# ------------------------------------------------------------

summary = pd.DataFrame(summary_rows)

summary.to_csv(
    OUTPUT_DIR / "script132_replicate_correlation_summary.tsv",
    sep="\t",
    index=False
)

all_comparisons_df = pd.concat(
    all_comparisons,
    ignore_index=True
)

all_comparisons_df.to_csv(
    OUTPUT_DIR / "script132_all_gene_comparisons.tsv",
    sep="\t",
    index=False
)


# ------------------------------------------------------------
# 6. SAVE REPORT
# ------------------------------------------------------------

report_path = OUTPUT_DIR / "script132_report.txt"

with open(report_path, "w", encoding="utf-8") as handle:

    handle.write(
        "SCRIPT 132 - REPLICATE DETECTION CORRELATION\n"
    )

    handle.write("=" * 65 + "\n\n")

    handle.write("CORRELATION SUMMARY\n")
    handle.write(summary.to_string(index=False))
    handle.write("\n\n")

    handle.write("DESCRIPTIVE STABILITY CRITERIA\n")
    handle.write(
        f"Detection fraction in both samples >= "
        f"{MIN_DETECTION_BOTH}\n"
    )
    handle.write(
        f"Absolute difference in detection fraction <= "
        f"{MAX_DETECTION_DIFFERENCE}\n\n"
    )

    handle.write("LIMITATIONS\n")
    handle.write(
        "- This is an exploratory descriptive analysis.\n"
    )
    handle.write(
        "- Spearman correlations are not differential "
        "expression tests.\n"
    )
    handle.write(
        "- The number of cells per replicate is small.\n"
    )
    handle.write(
        "- Detection frequency depends on sequencing depth.\n"
    )
    handle.write(
        "- Stable detection does not prove biological "
        "equivalence.\n"
    )
    handle.write(
        "- The stability thresholds are descriptive choices, "
        "not validated biological cutoffs.\n"
    )


# ------------------------------------------------------------
# 7. FINAL SUMMARY
# ------------------------------------------------------------

print("\n" + "=" * 70)
print("SCRIPT 132 COMPLETED")
print("=" * 70)

print("\nCORRELATION SUMMARY:")
print(summary.to_string(index=False))

print("\nOUTPUT DIRECTORY:")
print(OUTPUT_DIR)

print("\nGenerated files:")

for path in sorted(OUTPUT_DIR.rglob("*")):
    if path.is_file():
        print(path.relative_to(OUTPUT_DIR))
