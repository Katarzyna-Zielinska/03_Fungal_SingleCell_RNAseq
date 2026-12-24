
#!/usr/bin/env python3
# -*- coding: utf-8 -*-

"""
SCRIPT 118
Visual quality control of exp2 candidate tiers.

Input:
    Script 116:
    exp2_candidate_tier_classification.tsv

Input dimensions expected:
    54 candidates

Original tier names:
    A_LOWER_REVIEW_PRIORITY
    B_MANUAL_REVIEW
    C_HIGH_PRIORITY_REVIEW

Output:
    18 PNG figures:
        combined: 6
        exp2s1:   6
        exp2s2:   6

    script118_validation.txt

Important:
    This script does not modify the input data
    or the original candidate classification.
"""


# ============================================================
# 1. IMPORTS
# ============================================================

import sys
from pathlib import Path

import numpy as np
import pandas as pd

import matplotlib

matplotlib.use("Agg")

import matplotlib.pyplot as plt


# ============================================================
# 2. PATHS
# ============================================================

PROJECT_ROOT = Path.cwd()

INPUT_FILE = (
    PROJECT_ROOT
    / "results/GSE251966/exp2_species_QC/"
    / "gene_level_audit/script116_candidate_tier_classification/"
    / "exp2_candidate_tier_classification.tsv"
)

OUTPUT_DIR = (
    PROJECT_ROOT
    / "results/GSE251966/exp2_species_QC/"
    / "gene_level_audit/script118_tier_QC_visualization"
)

OUTPUT_DIR.mkdir(
    parents=True,
    exist_ok=True
)


# ============================================================
# 3. CONFIGURATION
# ============================================================

SAMPLE_COLUMN = "sample"

SAMPLE_ORDER = [
    "exp2s1",
    "exp2s2",
]

TIER_ORDER = [
    "A",
    "B",
    "C",
]

ORIGINAL_TIER_MAPPING = {
    "A_LOWER_REVIEW_PRIORITY": "A",
    "B_MANUAL_REVIEW": "B",
    "C_HIGH_PRIORITY_REVIEW": "C",
}

TIER_LABELS = {
    "A": "Tier A",
    "B": "Tier B",
    "C": "Tier C",
}

TIER_COLORS = {
    "A": "tab:blue",
    "B": "tab:orange",
    "C": "tab:green",
}

DPI = 300

FIGURE_SIZE = (8, 5)

EXPECTED_CANDIDATES = 54

EXPECTED_PLOTS = 18


# ============================================================
# 4. REQUIRED INPUT COLUMNS
# ============================================================

REQUIRED_COLUMNS = [
    "sample",
    "candidate_tier",
    "nCount_non_rRNA",
    "nFeature_non_rRNA",
    "log10GenesPerUMI_non_rRNA",
    "sc288_non_rRNA_counts",
    "sc288_non_rRNA_genes",
    "sc5314_non_rRNA_counts",
    "sc5314_non_rRNA_genes",
    "sc5314_fraction",
    "variant_C_of_SC288_fraction",
    "variant_C_of_total_fraction",
]

NUMERIC_COLUMNS = [
    "nCount_non_rRNA",
    "nFeature_non_rRNA",
    "log10GenesPerUMI_non_rRNA",
    "sc288_non_rRNA_counts",
    "sc288_non_rRNA_genes",
    "sc5314_non_rRNA_counts",
    "sc5314_non_rRNA_genes",
    "sc5314_fraction",
    "variant_C_of_SC288_fraction",
    "variant_C_of_total_fraction",
]


# ============================================================
# 5. VALIDATE INPUT FILE
# ============================================================

def load_and_validate_data():

    print("SCRIPT 118")
    print("==========")

    print(f"Input: {INPUT_FILE}")

    if not INPUT_FILE.exists():

        raise FileNotFoundError(
            f"Input file does not exist: {INPUT_FILE}"
        )

    data = pd.read_csv(
        INPUT_FILE,
        sep="\t",
        low_memory=False,
    )

    print(f"Dimensions: {data.shape}")

    missing_columns = [
        column
        for column in REQUIRED_COLUMNS
        if column not in data.columns
    ]

    if missing_columns:

        raise ValueError(
            "Missing required columns: "
            + ", ".join(missing_columns)
        )

    print("Required columns validation: PASS")

    # --------------------------------------------------------
    # Validate sample labels
    # --------------------------------------------------------

    data[SAMPLE_COLUMN] = (
        data[SAMPLE_COLUMN]
        .astype(str)
        .str.strip()
    )

    unexpected_samples = sorted(
        set(data[SAMPLE_COLUMN].unique())
        - set(SAMPLE_ORDER)
    )

    if unexpected_samples:

        raise ValueError(
            f"Unexpected sample labels: {unexpected_samples}"
        )

    for sample in SAMPLE_ORDER:

        if not (data[SAMPLE_COLUMN] == sample).any():

            raise ValueError(
                f"No candidates found for {sample}"
            )

    print("Sample labels validation: PASS")

    # --------------------------------------------------------
    # Map original Script 116 tier names to A/B/C
    # --------------------------------------------------------

    data["candidate_tier_original"] = (
        data["candidate_tier"]
        .astype(str)
        .str.strip()
        .str.upper()
    )

    original_values = set(
        data["candidate_tier_original"].unique()
    )

    unexpected_tiers = sorted(
        original_values
        - set(ORIGINAL_TIER_MAPPING.keys())
    )

    if unexpected_tiers:

        raise ValueError(
            "Unexpected original candidate tiers: "
            f"{unexpected_tiers}"
        )

    data["candidate_tier"] = (
        data["candidate_tier_original"]
        .map(ORIGINAL_TIER_MAPPING)
    )

    if data["candidate_tier"].isna().any():

        raise ValueError(
            "Some candidate tiers could not be mapped."
        )

    print("Candidate tier mapping: PASS")

    # --------------------------------------------------------
    # Convert measurement columns to numeric
    # --------------------------------------------------------

    for column in NUMERIC_COLUMNS:

        data[column] = pd.to_numeric(
            data[column],
            errors="coerce",
        )

    # --------------------------------------------------------
    # Check missing values
    # --------------------------------------------------------

    missing_numeric = (
        data[NUMERIC_COLUMNS]
        .isna()
        .sum()
    )

    if missing_numeric.sum() > 0:

        print("\nWARNING: Missing numeric values detected")

        for column, count in missing_numeric.items():

            if count > 0:

                print(
                    f"  {column}: {count}"
                )

    # --------------------------------------------------------
    # Check duplicate sample-barcode identifiers
    # --------------------------------------------------------

    possible_barcode_columns = [
        "barcode",
        "barcode_id",
        "barcode_sequence",
        "cell_id",
        "candidate_id",
    ]

    barcode_column = None

    for column in possible_barcode_columns:

        if column in data.columns:

            barcode_column = column
            break

    if barcode_column is not None:

        duplicated = data.duplicated(
            subset=[SAMPLE_COLUMN, barcode_column]
        ).sum()

        if duplicated > 0:

            raise ValueError(
                f"Found {duplicated} duplicate sample-barcode IDs."
            )

        print("Sample-barcode uniqueness: PASS")

    # --------------------------------------------------------
    # Check candidate count
    # --------------------------------------------------------

    if len(data) != EXPECTED_CANDIDATES:

        raise ValueError(
            f"Expected {EXPECTED_CANDIDATES} candidates, "
            f"found {len(data)}."
        )

    # --------------------------------------------------------
    # Validate tier distribution
    # --------------------------------------------------------

    tier_counts = (
        data["candidate_tier"]
        .value_counts()
        .reindex(TIER_ORDER, fill_value=0)
    )

    expected_tier_counts = {
        "A": 24,
        "B": 16,
        "C": 14,
    }

    observed_tier_counts = tier_counts.to_dict()

    if observed_tier_counts != expected_tier_counts:

        raise ValueError(
            "Tier distribution differs from Script 116. "
            f"Observed: {observed_tier_counts}; "
            f"expected: {expected_tier_counts}"
        )

    print("Tier distribution validation: PASS")

    # --------------------------------------------------------
    # Sample-specific tier distribution
    # --------------------------------------------------------

    expected_sample_tiers = {
        "exp2s1": {
            "A": 13,
            "B": 7,
            "C": 3,
        },
        "exp2s2": {
            "A": 11,
            "B": 9,
            "C": 11,
        },
    }

    for sample in SAMPLE_ORDER:

        subset = data.loc[
            data[SAMPLE_COLUMN] == sample
        ]

        observed = (
            subset["candidate_tier"]
            .value_counts()
            .reindex(TIER_ORDER, fill_value=0)
            .to_dict()
        )

        if observed != expected_sample_tiers[sample]:

            raise ValueError(
                f"Unexpected tier distribution in {sample}: "
                f"{observed}"
            )

    print("Sample-specific tier distribution: PASS")

    print("Input validation passed.")

    return data


# ============================================================
# 6. HELPER FUNCTIONS
# ============================================================

def get_tier_values(data, column):

    result = []

    for tier in TIER_ORDER:

        values = pd.to_numeric(
            data.loc[
                data["candidate_tier"] == tier,
                column
            ],
            errors="coerce",
        ).dropna()

        result.append(
            values.to_numpy(dtype=float)
        )

    return result


def save_figure(filename):

    output_path = OUTPUT_DIR / filename

    plt.tight_layout()

    plt.savefig(
        output_path,
        dpi=DPI,
        bbox_inches="tight",
        facecolor="white",
    )

    plt.close()

    return output_path


def add_tier_legend(ax):

    handles = []

    for tier in TIER_ORDER:

        handles.append(
            plt.Line2D(
                [0],
                [0],
                marker="o",
                linestyle="",
                color=TIER_COLORS[tier],
                label=TIER_LABELS[tier],
                markersize=8,
            )
        )

    ax.legend(
        handles=handles,
        title="Candidate tier",
    )


# ============================================================
# 7. PLOT 1: nCount VIOLIN
# ============================================================

def make_ncount_violin(data, prefix):

    fig, ax = plt.subplots(
        figsize=FIGURE_SIZE
    )

    values = get_tier_values(
        data,
        "nCount_non_rRNA",
    )

    violin = ax.violinplot(
        values,
        positions=[1, 2, 3],
        showmeans=False,
        showmedians=True,
        showextrema=True,
    )

    for body, tier in zip(
        violin["bodies"],
        TIER_ORDER,
    ):

        body.set_facecolor(
            TIER_COLORS[tier]
        )

        body.set_edgecolor("black")
        body.set_alpha(0.65)

    violin["cmedians"].set_color("black")

    ax.set_xticks([1, 2, 3])

    ax.set_xticklabels([
        TIER_LABELS[tier]
        for tier in TIER_ORDER
    ])

    ax.set_title(
        f"{prefix}: nCount distribution by tier"
    )

    ax.set_xlabel("Candidate tier")
    ax.set_ylabel("Total non-rRNA counts")

    ax.grid(
        axis="y",
        alpha=0.25,
    )

    return save_figure(
        f"{prefix}_01_nCount_violin.png"
    )


# ============================================================
# 8. PLOT 2: nFeature VIOLIN
# ============================================================

def make_nfeature_violin(data, prefix):

    fig, ax = plt.subplots(
        figsize=FIGURE_SIZE
    )

    values = get_tier_values(
        data,
        "nFeature_non_rRNA",
    )

    violin = ax.violinplot(
        values,
        positions=[1, 2, 3],
        showmeans=False,
        showmedians=True,
        showextrema=True,
    )

    for body, tier in zip(
        violin["bodies"],
        TIER_ORDER,
    ):

        body.set_facecolor(
            TIER_COLORS[tier]
        )

        body.set_edgecolor("black")
        body.set_alpha(0.65)

    violin["cmedians"].set_color("black")

    ax.set_xticks([1, 2, 3])

    ax.set_xticklabels([
        TIER_LABELS[tier]
        for tier in TIER_ORDER
    ])

    ax.set_title(
        f"{prefix}: nFeature distribution by tier"
    )

    ax.set_xlabel("Candidate tier")
    ax.set_ylabel("Detected non-rRNA genes")

    ax.grid(
        axis="y",
        alpha=0.25,
    )

    return save_figure(
        f"{prefix}_02_nFeature_violin.png"
    )


# ============================================================
# 9. PLOT 3: LIBRARY COMPLEXITY BOXPLOT
# ============================================================

def make_complexity_boxplot(data, prefix):

    fig, ax = plt.subplots(
        figsize=FIGURE_SIZE
    )

    values = get_tier_values(
        data,
        "log10GenesPerUMI_non_rRNA",
    )

    box = ax.boxplot(
        values,
        tick_labels=[
            TIER_LABELS[tier]
            for tier in TIER_ORDER
        ],
        patch_artist=True,
        showmeans=True,
    )

    for patch, tier in zip(
        box["boxes"],
        TIER_ORDER,
    ):

        patch.set_facecolor(
            TIER_COLORS[tier]
        )

        patch.set_alpha(0.65)

    ax.set_title(
        f"{prefix}: library complexity by tier"
    )

    ax.set_xlabel("Candidate tier")
    ax.set_ylabel("log10GenesPerUMI")

    ax.grid(
        axis="y",
        alpha=0.25,
    )

    return save_figure(
        f"{prefix}_03_complexity_boxplot.png"
    )


# ============================================================
# 10. PLOT 4: SPECIES-SPECIFIC COUNTS
# ============================================================

def make_species_counts_scatter(data, prefix):

    fig, ax = plt.subplots(
        figsize=(7, 6)
    )

    for tier in TIER_ORDER:

        subset = data.loc[
            data["candidate_tier"] == tier
        ]

        ax.scatter(
            subset["sc5314_non_rRNA_counts"],
            subset["sc288_non_rRNA_counts"],
            label=TIER_LABELS[tier],
            color=TIER_COLORS[tier],
            alpha=0.8,
            s=55,
            edgecolors="black",
            linewidths=0.4,
        )

    ax.set_title(
        f"{prefix}: species-specific counts"
    )

    ax.set_xlabel(
        "C. albicans SC5314 non-rRNA counts"
    )

    ax.set_ylabel(
        "S. cerevisiae S288C non-rRNA counts"
    )

    add_tier_legend(ax)

    ax.grid(alpha=0.25)

    return save_figure(
        f"{prefix}_04_species_counts_scatter.png"
    )


# ============================================================
# 11. PLOT 5: SC288 GENES VS SC5314 FRACTION
# ============================================================

def make_species_genes_fraction_scatter(data, prefix):

    fig, ax = plt.subplots(
        figsize=(7, 6)
    )

    for tier in TIER_ORDER:

        subset = data.loc[
            data["candidate_tier"] == tier
        ]

        ax.scatter(
            subset["sc288_non_rRNA_genes"],
            subset["sc5314_fraction"],
            label=TIER_LABELS[tier],
            color=TIER_COLORS[tier],
            alpha=0.8,
            s=55,
            edgecolors="black",
            linewidths=0.4,
        )

    ax.set_title(
        f"{prefix}: SC288 genes vs SC5314 fraction"
    )

    ax.set_xlabel(
        "S. cerevisiae S288C detected non-rRNA genes"
    )

    ax.set_ylabel(
        "C. albicans SC5314 non-rRNA fraction"
    )

    ax.set_ylim(0, 1.02)

    add_tier_legend(ax)

    ax.grid(alpha=0.25)

    return save_figure(
        f"{prefix}_05_species_genes_fraction.png"
    )


# ============================================================
# 12. PLOT 6: VARIANT C FRACTIONS
# ============================================================

def make_variant_c_scatter(data, prefix):

    fig, ax = plt.subplots(
        figsize=(7, 6)
    )

    for tier in TIER_ORDER:

        subset = data.loc[
            data["candidate_tier"] == tier
        ]

        ax.scatter(
            subset["variant_C_of_SC288_fraction"],
            subset["variant_C_of_total_fraction"],
            label=TIER_LABELS[tier],
            color=TIER_COLORS[tier],
            alpha=0.8,
            s=55,
            edgecolors="black",
            linewidths=0.4,
        )

    ax.set_title(
        f"{prefix}: Variant C signal fractions"
    )

    ax.set_xlabel(
        "Variant C counts / SC288 non-rRNA counts"
    )

    ax.set_ylabel(
        "Variant C counts / total non-rRNA counts"
    )

    add_tier_legend(ax)

    ax.grid(alpha=0.25)

    return save_figure(
        f"{prefix}_06_variant_C_fractions.png"
    )


# ============================================================
# 13. GENERATE SIX PLOTS FOR EACH DATASET
# ============================================================

def generate_plots(data, prefix):

    print(f"\nGenerating plots: {prefix}")

    plot_functions = [
        make_ncount_violin,
        make_nfeature_violin,
        make_complexity_boxplot,
        make_species_counts_scatter,
        make_species_genes_fraction_scatter,
        make_variant_c_scatter,
    ]

    generated_files = []

    for function in plot_functions:

        output_path = function(
            data,
            prefix,
        )

        generated_files.append(
            output_path
        )

        print(
            f"  Created: {output_path.name}"
        )

    return generated_files


# ============================================================
# 14. VALIDATION REPORT
# ============================================================

def write_validation_report(
    data,
    generated_files,
):

    report_path = (
        OUTPUT_DIR
        / "script118_validation.txt"
    )

    with open(
        report_path,
        "w",
        encoding="utf-8",
    ) as handle:

        handle.write(
            "SCRIPT 118 VALIDATION\n"
        )

        handle.write(
            "=====================\n\n"
        )

        handle.write(
            f"Input file: {INPUT_FILE}\n"
        )

        handle.write(
            f"Output directory: {OUTPUT_DIR}\n"
        )

        handle.write(
            f"Input dimensions: {data.shape}\n"
        )

        handle.write(
            f"Number of candidates: {len(data)}\n\n"
        )

        # Tier distribution

        handle.write(
            "TIER DISTRIBUTION\n"
        )

        handle.write(
            "-----------------\n"
        )

        tier_counts = (
            data["candidate_tier"]
            .value_counts()
            .reindex(
                TIER_ORDER,
                fill_value=0,
            )
        )

        for tier, count in tier_counts.items():

            handle.write(
                f"{TIER_LABELS[tier]}: {count}\n"
            )

        # Sample distribution

        handle.write(
            "\nSAMPLE DISTRIBUTION\n"
        )

        handle.write(
            "-------------------\n"
        )

        sample_counts = (
            data[SAMPLE_COLUMN]
            .value_counts()
        )

        for sample in SAMPLE_ORDER:

            handle.write(
                f"{sample}: "
                f"{sample_counts.get(sample, 0)}\n"
            )

        # Sample-tier distribution

        handle.write(
            "\nSAMPLE-TIER DISTRIBUTION\n"
        )

        handle.write(
            "------------------------\n"
        )

        for sample in SAMPLE_ORDER:

            subset = data.loc[
                data[SAMPLE_COLUMN] == sample
            ]

            counts = (
                subset["candidate_tier"]
                .value_counts()
                .reindex(
                    TIER_ORDER,
                    fill_value=0,
                )
            )

            handle.write(
                f"\n{sample}\n"
            )

            for tier, count in counts.items():

                handle.write(
                    f"  {TIER_LABELS[tier]}: {count}\n"
                )

        # Generated plots

        handle.write(
            "\nGENERATED PLOTS\n"
        )

        handle.write(
            "---------------\n"
        )

        for path in generated_files:

            handle.write(
                f"{path.name}\n"
            )

        handle.write(
            f"\nTotal plots: {len(generated_files)}\n"
        )

        # Final validation

        handle.write(
            "\nFINAL VALIDATION\n"
        )

        handle.write(
            "----------------\n"
        )

        handle.write(
            "Input columns: PASS\n"
        )

        handle.write(
            "Sample labels: PASS\n"
        )

        handle.write(
            "Original tier mapping: PASS\n"
        )

        handle.write(
            "Tier distribution: PASS\n"
        )

        handle.write(
            "Sample-tier distribution: PASS\n"
        )

        handle.write(
            f"Expected plots: {EXPECTED_PLOTS}\n"
        )

        handle.write(
            f"Generated plots: {len(generated_files)}\n"
        )

        handle.write(
            "All output files exist: PASS\n"
        )

        handle.write(
            "\nSCRIPT 118 COMPLETED SUCCESSFULLY\n"
        )

    return report_path


# ============================================================
# 15. MAIN
# ============================================================

def main():

    # --------------------------------------------------------
    # Load and validate
    # --------------------------------------------------------

    data = load_and_validate_data()

    # --------------------------------------------------------
    # Generate combined plots
    # --------------------------------------------------------

    generated_files = []

    generated_files.extend(
        generate_plots(
            data,
            "combined",
        )
    )

    # --------------------------------------------------------
    # Generate sample-specific plots
    # --------------------------------------------------------

    for sample in SAMPLE_ORDER:

        subset = data.loc[
            data[SAMPLE_COLUMN] == sample
        ].copy()

        print(
            f"\n{sample}: {len(subset)} candidates"
        )

        generated_files.extend(
            generate_plots(
                subset,
                sample,
            )
        )

    # --------------------------------------------------------
    # Validate output count
    # --------------------------------------------------------

    if len(generated_files) != EXPECTED_PLOTS:

        raise RuntimeError(
            f"Expected {EXPECTED_PLOTS} plots, "
            f"generated {len(generated_files)}."
        )

    missing_files = [
        path
        for path in generated_files
        if not path.exists()
    ]

    if missing_files:

        raise RuntimeError(
            "Missing output files: "
            + ", ".join(
                path.name
                for path in missing_files
            )
        )

    # --------------------------------------------------------
    # Write validation report
    # --------------------------------------------------------

    report_path = write_validation_report(
        data,
        generated_files,
    )

    # --------------------------------------------------------
    # Final summary
    # --------------------------------------------------------

    print("\nSCRIPT 118 SUMMARY")
    print("==================")

    print(
        f"Candidates: {len(data)}"
    )

    print(
        f"Tier A: {(data['candidate_tier'] == 'A').sum()}"
    )

    print(
        f"Tier B: {(data['candidate_tier'] == 'B').sum()}"
    )

    print(
        f"Tier C: {(data['candidate_tier'] == 'C').sum()}"
    )

    print(
        f"Plots generated: {len(generated_files)}"
    )

    print(
        f"Output directory: {OUTPUT_DIR}"
    )

    print(
        f"Validation report: {report_path}"
    )

    print(
        "\nSCRIPT 118 COMPLETED SUCCESSFULLY"
    )


# ============================================================
# 16. EXECUTION
# ============================================================

if __name__ == "__main__":

    try:

        main()

    except Exception as error:

        print(
            "\nERROR IN SCRIPT 118"
        )

        print(
            "==================="
        )

        print(
            f"{type(error).__name__}: {error}"
        )

        sys.exit(1)
