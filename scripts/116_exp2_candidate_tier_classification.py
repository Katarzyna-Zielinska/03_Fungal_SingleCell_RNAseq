
from pathlib import Path

import pandas as pd


# ============================================================
# SCRIPT 116
# EXP2 INTEGRATED CANDIDATE TIER CLASSIFICATION
#
# Purpose:
# Provisional classification of exp2 barcode candidates
# according to the priority of further manual review.
#
# Important:
# This classification does NOT confirm cell identity,
# exclude doublets, or establish biological cell states.
# ============================================================


# ------------------------------------------------------------
# 1. PATHS
# ------------------------------------------------------------

BASE = Path("results/GSE251966/exp2_species_QC")

INPUT = (
    BASE
    / "gene_level_audit"
    / "script115_integrated_final_qc"
    / "exp2_final_qc_decision_matrix.tsv"
)

OUTDIR = (
    BASE
    / "gene_level_audit"
    / "script116_candidate_tier_classification"
)

OUTDIR.mkdir(parents=True, exist_ok=True)

OUTPUT_MATRIX = (
    OUTDIR / "exp2_candidate_tier_classification.tsv"
)

OUTPUT_SUMMARY = (
    OUTDIR / "exp2_candidate_tier_sample_summary.tsv"
)

OUTPUT_REVIEW = (
    OUTDIR / "exp2_candidate_tier_review_summary.tsv"
)

OUTPUT_VALIDATION = (
    OUTDIR / "script116_validation.txt"
)


# ------------------------------------------------------------
# 2. LOAD INPUT MATRIX
# ------------------------------------------------------------

if not INPUT.exists():
    raise FileNotFoundError(
        f"Input file does not exist: {INPUT}"
    )

df = pd.read_csv(INPUT, sep="\t")

print("SCRIPT 116")
print("==========")
print(f"Input file: {INPUT}")
print(f"Input shape: {df.shape}")


# ------------------------------------------------------------
# 3. VALIDATE REQUIRED COLUMNS
# ------------------------------------------------------------

required_columns = [
    "sample",
    "barcode",
    "sc5314_fraction",
    "script112_review_flag",
    "final_decision",
]

missing_columns = [
    col for col in required_columns
    if col not in df.columns
]

if missing_columns:
    raise ValueError(
        f"Missing required columns: {missing_columns}"
    )

if df[["sample", "barcode"]].isna().any().any():
    raise ValueError(
        "Missing sample or barcode identifiers detected."
    )

if df[["sample", "barcode"]].duplicated().any():
    raise ValueError(
        "Duplicate sample/barcode identifiers detected."
    )

if df["sc5314_fraction"].isna().any():
    raise ValueError(
        "Missing SC5314 fractions detected."
    )

if not df["sc5314_fraction"].between(0, 1).all():
    raise ValueError(
        "SC5314 fractions must be between 0 and 1."
    )


# ------------------------------------------------------------
# 4. VALIDATE REVIEW FLAGS
# ------------------------------------------------------------

expected_flags = {
    "no_specific_flag",
    "review_multiple_minor_species_signals",
    "review_strong_mixed_species_signal",
    "review_high_minor_species_gene_count",
}

observed_flags = set(
    df["script112_review_flag"].dropna().astype(str)
)

unexpected_flags = observed_flags - expected_flags

if unexpected_flags:
    raise ValueError(
        "Unexpected Script 112 review flags detected: "
        f"{sorted(unexpected_flags)}"
    )

if df["script112_review_flag"].isna().any():
    raise ValueError(
        "Missing Script 112 review flags detected."
    )


# ------------------------------------------------------------
# 5. CLASSIFICATION RULES
# ------------------------------------------------------------

STRONG_MIXED_FLAG = (
    "review_strong_mixed_species_signal"
)

MULTIPLE_MINOR_FLAG = (
    "review_multiple_minor_species_signals"
)

HIGH_MINOR_GENE_FLAG = (
    "review_high_minor_species_gene_count"
)

NO_FLAG = "no_specific_flag"


def classify_candidate(row):

    fraction = float(row["sc5314_fraction"])
    flag = str(row["script112_review_flag"])

    # --------------------------------------------------------
    # TIER C:
    # High-priority manual review
    #
    # Criteria:
    # - SC5314 fraction below 85%
    # OR
    # - strong mixed-species review flag
    # --------------------------------------------------------

    if (
        fraction < 0.85
        or flag == STRONG_MIXED_FLAG
    ):

        reasons = []

        if fraction < 0.85:
            reasons.append(
                "SC5314 fraction below 85%"
            )

        if flag == STRONG_MIXED_FLAG:
            reasons.append(
                "Strong mixed-species review flag"
            )

        return pd.Series({
            "candidate_tier": "C_HIGH_PRIORITY_REVIEW",
            "classification_reason": "; ".join(reasons),
            "provisional_analytical_use": (
                "Sensitivity analysis and manual review"
            ),
        })

    # --------------------------------------------------------
    # TIER B:
    # Manual review
    #
    # Criteria:
    # - SC5314 fraction below 90%
    # OR
    # - multiple minor-species signals
    # OR
    # - high minor-species gene count
    # --------------------------------------------------------

    if (
        fraction < 0.90
        or flag in {
            MULTIPLE_MINOR_FLAG,
            HIGH_MINOR_GENE_FLAG,
        }
    ):

        reasons = []

        if fraction < 0.90:
            reasons.append(
                "SC5314 fraction between 85% and 90%"
            )

        if flag == MULTIPLE_MINOR_FLAG:
            reasons.append(
                "Multiple minor-species signals"
            )

        if flag == HIGH_MINOR_GENE_FLAG:
            reasons.append(
                "High minor-species gene count"
            )

        return pd.Series({
            "candidate_tier": "B_MANUAL_REVIEW",
            "classification_reason": "; ".join(reasons),
            "provisional_analytical_use": (
                "Manual review before primary analysis"
            ),
        })

    # --------------------------------------------------------
    # TIER A:
    # Lower priority of manual review
    #
    # Criteria:
    # - SC5314 fraction >= 90%
    # - no specific Script 112 review flag
    # --------------------------------------------------------

    if (
        fraction >= 0.90
        and flag == NO_FLAG
    ):

        return pd.Series({
            "candidate_tier": "A_LOWER_REVIEW_PRIORITY",
            "classification_reason": (
                "SC5314 fraction at least 90%; "
                "no specific review flag"
            ),
            "provisional_analytical_use": (
                "Candidate for primary analysis "
                "after further validation"
            ),
        })

    raise ValueError(
        "Candidate did not match any classification rule: "
        f"{row['sample']} / {row['barcode']}"
    )


# ------------------------------------------------------------
# 6. APPLY CLASSIFICATION
# ------------------------------------------------------------

classification = df.apply(
    classify_candidate,
    axis=1,
)

df = pd.concat(
    [df, classification],
    axis=1,
)


# ------------------------------------------------------------
# 7. DEFINE TIER ORDER
# ------------------------------------------------------------

tier_order = {
    "A_LOWER_REVIEW_PRIORITY": 1,
    "B_MANUAL_REVIEW": 2,
    "C_HIGH_PRIORITY_REVIEW": 3,
}

df["_tier_order"] = (
    df["candidate_tier"].map(tier_order)
)

if df["_tier_order"].isna().any():
    raise ValueError(
        "Unrecognized candidate tier detected."
    )

df = df.sort_values(
    by=[
        "sample",
        "_tier_order",
        "sc5314_fraction",
    ],
    ascending=[
        True,
        True,
        False,
    ],
).drop(columns="_tier_order")

df = df.reset_index(drop=True)


# ------------------------------------------------------------
# 8. SAMPLE-LEVEL SUMMARY
# ------------------------------------------------------------

summary = (
    df.groupby(
        ["sample", "candidate_tier"],
        observed=True,
    )
    .agg(
        n_barcodes=("barcode", "count"),
        median_sc5314_fraction=(
            "sc5314_fraction",
            "median",
        ),
        mean_sc5314_fraction=(
            "sc5314_fraction",
            "mean",
        ),
    )
    .reset_index()
)

summary[
    [
        "median_sc5314_fraction",
        "mean_sc5314_fraction",
    ]
] = summary[
    [
        "median_sc5314_fraction",
        "mean_sc5314_fraction",
    ]
].round(4)


# ------------------------------------------------------------
# 9. REVIEW FLAG SUMMARY
# ------------------------------------------------------------

review_summary = (
    df.groupby(
        [
            "sample",
            "script112_review_flag",
            "candidate_tier",
        ],
        observed=True,
    )
    .agg(
        n_barcodes=("barcode", "count"),
        median_sc5314_fraction=(
            "sc5314_fraction",
            "median",
        ),
    )
    .reset_index()
)

review_summary[
    "median_sc5314_fraction"
] = review_summary[
    "median_sc5314_fraction"
].round(4)


# ------------------------------------------------------------
# 10. VALIDATION
# ------------------------------------------------------------

tier_counts = (
    df["candidate_tier"]
    .value_counts()
    .to_dict()
)

sample_counts = (
    df["sample"]
    .value_counts()
    .to_dict()
)

expected_tiers = {
    "A_LOWER_REVIEW_PRIORITY",
    "B_MANUAL_REVIEW",
    "C_HIGH_PRIORITY_REVIEW",
}

observed_tiers = set(
    df["candidate_tier"].unique()
)

if observed_tiers != expected_tiers:
    raise ValueError(
        "Unexpected tier distribution: "
        f"{observed_tiers}"
    )

if len(df) != len(pd.read_csv(INPUT, sep="\t")):
    raise ValueError(
        "Input/output row count mismatch."
    )

if df[["sample", "barcode"]].duplicated().any():
    raise ValueError(
        "Duplicate identifiers after classification."
    )

if df[
    [
        "candidate_tier",
        "classification_reason",
        "provisional_analytical_use",
    ]
].isna().any().any():
    raise ValueError(
        "Missing values in classification columns."
    )

strong_mixed_count = int(
    (
        df["script112_review_flag"]
        == STRONG_MIXED_FLAG
    ).sum()
)

strong_mixed_in_tier_c = int(
    (
        (
            df["script112_review_flag"]
            == STRONG_MIXED_FLAG
        )
        &
        (
            df["candidate_tier"]
            == "C_HIGH_PRIORITY_REVIEW"
        )
    ).sum()
)

if strong_mixed_count != strong_mixed_in_tier_c:
    raise ValueError(
        "Not all strong mixed-species candidates "
        "were assigned to Tier C."
    )

# Preserve original Script 115 decision values.
if not set(df["final_decision"].unique()).issubset(
    {"RETAIN_PENDING_FINAL_REVIEW"}
):
    raise ValueError(
        "Unexpected original final_decision values."
    )


# ------------------------------------------------------------
# 11. SAVE OUTPUTS
# ------------------------------------------------------------

df.to_csv(
    OUTPUT_MATRIX,
    sep="\t",
    index=False,
)

summary.to_csv(
    OUTPUT_SUMMARY,
    sep="\t",
    index=False,
)

review_summary.to_csv(
    OUTPUT_REVIEW,
    sep="\t",
    index=False,
)


# ------------------------------------------------------------
# 12. WRITE VALIDATION REPORT
# ------------------------------------------------------------

validation_lines = [
    "SCRIPT 116 VALIDATION",
    "=====================",
    f"Input file: {INPUT}",
    f"Output rows: {len(df)}",
    f"Unique sample/barcode pairs: "
    f"{df[['sample', 'barcode']].drop_duplicates().shape[0]}",
    "Missing classification values: 0",
    "Duplicate identifiers: 0",
    "",
    "Tier distribution:",
]

for tier in sorted(tier_counts):
    validation_lines.append(
        f"{tier}: {tier_counts[tier]}"
    )

validation_lines.extend([
    "",
    "Strong mixed-species validation:",
    f"Strong mixed flags in input: {strong_mixed_count}",
    f"Strong mixed flags assigned to Tier C: "
    f"{strong_mixed_in_tier_c}",
    "",
    "Original Script 115 final_decision preserved: YES",
    "Original input matrix modified: NO",
    "",
    "Output files:",
    str(OUTPUT_MATRIX),
    str(OUTPUT_SUMMARY),
    str(OUTPUT_REVIEW),
])

OUTPUT_VALIDATION.write_text(
    "\n".join(validation_lines) + "\n",
    encoding="utf-8",
)


# ------------------------------------------------------------
# 13. CONSOLE REPORT
# ------------------------------------------------------------

print("\nSCRIPT 116 COMPLETED")
print("====================")

print(f"\nOutput directory: {OUTDIR}")

print("\nTier distribution:")
print(
    df["candidate_tier"]
    .value_counts()
    .to_string()
)

print("\nTier distribution by sample:")
print(
    pd.crosstab(
        df["sample"],
        df["candidate_tier"],
    ).to_string()
)

print("\nReview flag distribution:")
print(
    pd.crosstab(
        df["script112_review_flag"],
        df["candidate_tier"],
    ).to_string()
)

print("\nSample summary:")
print(summary.to_string(index=False))

print("\nValidation report:")
print("\n".join(validation_lines))

print("\nAll output files saved successfully.")
