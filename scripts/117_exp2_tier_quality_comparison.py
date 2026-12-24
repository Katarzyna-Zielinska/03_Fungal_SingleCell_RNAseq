
from pathlib import Path

import pandas as pd


# ============================================================
# SCRIPT 117
# EXP2 QUALITY COMPARISON BETWEEN CANDIDATE TIERS
#
# Groups:
# A_LOWER_REVIEW_PRIORITY
# B_MANUAL_REVIEW
# C_HIGH_PRIORITY_REVIEW
#
# Purpose:
# Compare sequencing quality and species-specific signal
# across candidate tiers, separately for each sample
# and across both samples combined.
#
# This is a descriptive analysis.
# It does not establish biological significance.
# ============================================================


# ------------------------------------------------------------
# 1. PATHS
# ------------------------------------------------------------

BASE = Path("results/GSE251966/exp2_species_QC")

INPUT = (
    BASE
    / "gene_level_audit"
    / "script116_candidate_tier_classification"
    / "exp2_candidate_tier_classification.tsv"
)

OUTDIR = (
    BASE
    / "gene_level_audit"
    / "script117_tier_quality_comparison"
)

OUTDIR.mkdir(parents=True, exist_ok=True)

OUTPUT_SAMPLE = (
    OUTDIR / "exp2_tier_quality_by_sample.tsv"
)

OUTPUT_OVERALL = (
    OUTDIR / "exp2_tier_quality_overall.tsv"
)

OUTPUT_FLAGS = (
    OUTDIR / "exp2_tier_review_flag_distribution.tsv"
)

OUTPUT_VALIDATION = (
    OUTDIR / "script117_validation.txt"
)


# ------------------------------------------------------------
# 2. LOAD DATA
# ------------------------------------------------------------

if not INPUT.exists():
    raise FileNotFoundError(
        f"Input file not found: {INPUT}"
    )

df = pd.read_csv(INPUT, sep="\t")

print("SCRIPT 117")
print("==========")
print(f"Input: {INPUT}")
print(f"Input dimensions: {df.shape}")


# ------------------------------------------------------------
# 3. REQUIRED COLUMNS
# ------------------------------------------------------------

required_columns = [
    "sample",
    "barcode",
    "candidate_tier",
    "script112_review_flag",
    "nCount_non_rRNA",
    "nFeature_non_rRNA",
    "log10GenesPerUMI_non_rRNA",
    "total_non_rRNA_counts",
    "total_non_rRNA_genes",
    "sc288_non_rRNA_counts",
    "sc288_non_rRNA_genes",
    "sc5314_non_rRNA_counts",
    "sc5314_non_rRNA_genes",
    "sc288_fraction",
    "sc5314_fraction",
    "variant_C_counts",
    "variant_C_genes",
    "variant_C_of_SC288_fraction",
    "variant_C_of_total_fraction",
]

missing_columns = [
    col for col in required_columns
    if col not in df.columns
]

if missing_columns:
    raise ValueError(
        f"Missing required columns: {missing_columns}"
    )


# ------------------------------------------------------------
# 4. DATA VALIDATION
# ------------------------------------------------------------

if df[["sample", "barcode"]].duplicated().any():
    raise ValueError(
        "Duplicate sample/barcode identifiers."
    )

if df["candidate_tier"].isna().any():
    raise ValueError(
        "Missing candidate tier."
    )

expected_tiers = [
    "A_LOWER_REVIEW_PRIORITY",
    "B_MANUAL_REVIEW",
    "C_HIGH_PRIORITY_REVIEW",
]

unexpected_tiers = (
    set(df["candidate_tier"].unique())
    - set(expected_tiers)
)

if unexpected_tiers:
    raise ValueError(
        f"Unexpected tiers: {unexpected_tiers}"
    )

if df["sample"].isna().any():
    raise ValueError("Missing sample names.")

if df[required_columns[4:]].isna().any().any():
    raise ValueError(
        "Missing numerical QC or species values detected."
    )

numeric_columns = required_columns[4:]

for col in numeric_columns:
    df[col] = pd.to_numeric(
        df[col],
        errors="raise",
    )

if (df[numeric_columns] < 0).any().any():
    raise ValueError(
        "Negative values detected in QC metrics."
    )


# ------------------------------------------------------------
# 5. METRICS FOR COMPARISON
# ------------------------------------------------------------

metrics = [
    "nCount_non_rRNA",
    "nFeature_non_rRNA",
    "log10GenesPerUMI_non_rRNA",
    "total_non_rRNA_counts",
    "total_non_rRNA_genes",
    "sc288_non_rRNA_counts",
    "sc288_non_rRNA_genes",
    "sc5314_non_rRNA_counts",
    "sc5314_non_rRNA_genes",
    "sc288_fraction",
    "sc5314_fraction",
    "variant_C_counts",
    "variant_C_genes",
    "variant_C_of_SC288_fraction",
    "variant_C_of_total_fraction",
]


# ------------------------------------------------------------
# 6. SUMMARY FUNCTION
# ------------------------------------------------------------

def calculate_summary(data, grouping_columns):

    summary = (
        data.groupby(
            grouping_columns,
            observed=True,
        )[metrics]
        .agg(
            [
                "count",
                "mean",
                "std",
                "median",
                lambda x: x.quantile(0.25),
                lambda x: x.quantile(0.75),
                "min",
                "max",
            ]
        )
    )

    summary.columns = [
        f"{metric}_{stat}"
        if stat not in ["<lambda_0>", "<lambda_1>"]
        else (
            f"{metric}_Q25"
            if stat == "<lambda_0>"
            else f"{metric}_Q75"
        )
        for metric, stat in summary.columns
    ]

    return summary.reset_index()


# ------------------------------------------------------------
# 7. SAMPLE-LEVEL SUMMARY
# ------------------------------------------------------------

sample_summary = calculate_summary(
    df,
    ["sample", "candidate_tier"],
)


# ------------------------------------------------------------
# 8. OVERALL SUMMARY
# ------------------------------------------------------------

overall_summary = calculate_summary(
    df,
    ["candidate_tier"],
)


# ------------------------------------------------------------
# 9. REVIEW FLAG DISTRIBUTION
# ------------------------------------------------------------

flag_summary = (
    df.groupby(
        [
            "sample",
            "candidate_tier",
            "script112_review_flag",
        ],
        observed=True,
    )
    .agg(
        n_barcodes=("barcode", "count"),
        median_sc5314_fraction=(
            "sc5314_fraction",
            "median",
        ),
        median_sc288_genes=(
            "sc288_non_rRNA_genes",
            "median",
        ),
        median_variant_C_genes=(
            "variant_C_genes",
            "median",
        ),
    )
    .reset_index()
)


# ------------------------------------------------------------
# 10. SAMPLE AND TIER COUNTS
# ------------------------------------------------------------

tier_counts = (
    pd.crosstab(
        df["sample"],
        df["candidate_tier"],
    )
    .reset_index()
)


# ------------------------------------------------------------
# 11. VALIDATION
# ------------------------------------------------------------

validation_lines = [
    "SCRIPT 117 VALIDATION",
    "=====================",
    f"Input rows: {len(df)}",
    f"Unique sample/barcode pairs: "
    f"{df[['sample', 'barcode']].drop_duplicates().shape[0]}",
    f"Number of samples: {df['sample'].nunique()}",
    f"Number of candidate tiers: "
    f"{df['candidate_tier'].nunique()}",
    "",
    "Sample distribution:",
]

for sample, count in df["sample"].value_counts().items():
    validation_lines.append(
        f"{sample}: {count}"
    )

validation_lines.append("")
validation_lines.append("Tier distribution:")

for tier, count in df["candidate_tier"].value_counts().items():
    validation_lines.append(
        f"{tier}: {count}"
    )

validation_lines.append("")
validation_lines.append(
    "Missing values in required columns: 0"
)

validation_lines.append(
    "Duplicate sample/barcode identifiers: 0"
)

validation_lines.append(
    "Source matrix modified: NO"
)


# ------------------------------------------------------------
# 12. SAVE OUTPUTS
# ------------------------------------------------------------

sample_summary.to_csv(
    OUTPUT_SAMPLE,
    sep="\t",
    index=False,
)

overall_summary.to_csv(
    OUTPUT_OVERALL,
    sep="\t",
    index=False,
)

flag_summary.to_csv(
    OUTPUT_FLAGS,
    sep="\t",
    index=False,
)

OUTPUT_VALIDATION.write_text(
    "\n".join(validation_lines) + "\n",
    encoding="utf-8",
)


# ------------------------------------------------------------
# 13. CONSOLE REPORT
# ------------------------------------------------------------

print("\nCANDIDATE COUNTS BY SAMPLE AND TIER")
print("-----------------------------------")
print(tier_counts.to_string(index=False))

print("\nSAMPLE-LEVEL QUALITY SUMMARY")
print("----------------------------")
print(sample_summary.to_string(index=False))

print("\nOVERALL QUALITY SUMMARY")
print("-----------------------")
print(overall_summary.to_string(index=False))

print("\nREVIEW FLAG DISTRIBUTION")
print("------------------------")
print(flag_summary.to_string(index=False))

print("\nVALIDATION")
print("----------")
print("\n".join(validation_lines))

print("\nOUTPUT FILES")
print("------------")
print(OUTPUT_SAMPLE)
print(OUTPUT_OVERALL)
print(OUTPUT_FLAGS)
print(OUTPUT_VALIDATION)

print("\nSCRIPT 117 COMPLETED")
