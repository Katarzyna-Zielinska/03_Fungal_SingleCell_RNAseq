
#!/usr/bin/env python3
# -*- coding: utf-8 -*-

"""
SCRIPT 120
EXP2 TIER GENE COMPARISON

Comparison of residual S. cerevisiae (SC288) expression
between candidate tiers A, B and C.

Samples:
- exp2s1
- exp2s2

Input:
1. Script 116 candidate tier classification
2. SC288 annotated gene expression table

Original data are never modified.
"""

from pathlib import Path
import sys
import numpy as np
import pandas as pd


# ============================================================
# 1. CONFIGURATION
# ============================================================

ROOT = Path(
    "/mnt/e/Fungal_Bioinformatics_Portfolio/"
    "03_Fungal_SingleCell_RNAseq"
)

TIER_FILE = (
    ROOT / "results/GSE251966/exp2_species_QC/"
    "gene_level_audit/script116_candidate_tier_classification/"
    "exp2_candidate_tier_classification.tsv"
)

EXPRESSION_FILE = (
    ROOT / "results/GSE251966/exp2_species_QC/"
    "gene_level_audit/final_candidate_classification/"
    "minor_species_gene_profile/"
    "remaining_SC288_signal_reassessment/"
    "SC288_expression_annotated.tsv"
)

OUTDIR = (
    ROOT / "results/GSE251966/exp2_species_QC/"
    "gene_level_audit/script120_tier_gene_comparison"
)

OUTDIR.mkdir(parents=True, exist_ok=True)

SAMPLES = ["exp2s1", "exp2s2"]
TIERS = ["A", "B", "C"]

TIER_MAP = {
    "A_LOWER_REVIEW_PRIORITY": "A",
    "B_MANUAL_REVIEW": "B",
    "C_HIGH_PRIORITY_REVIEW": "C",
}

TIER_LABELS = {
    "A": "Lower review priority",
    "B": "Manual review",
    "C": "High priority review",
}

EXPECTED_TIER_COUNTS = {
    "A": 24,
    "B": 16,
    "C": 14,
}

EXPECTED_SAMPLE_TIER_COUNTS = {
    ("exp2s1", "A"): 13,
    ("exp2s1", "B"): 7,
    ("exp2s1", "C"): 3,
    ("exp2s2", "A"): 11,
    ("exp2s2", "B"): 9,
    ("exp2s2", "C"): 11,
}

TARGET_GENES = {
    "YLR272C": "YCS4",
    "YLR305C": "STT4",
    "YLR162W-A": "RRT15",
}


# ============================================================
# 2. VALIDATION HELPERS
# ============================================================

passed = []
failed = []


def check(condition, message):
    if condition:
        passed.append(message)
        print(f"[PASS] {message}")
    else:
        failed.append(message)
        print(f"[FAIL] {message}")


def require_columns(data, columns, label):
    missing = sorted(set(columns) - set(data.columns))

    if missing:
        raise ValueError(
            f"{label}: missing columns: {missing}"
        )


def as_bool(series):
    if pd.api.types.is_bool_dtype(series):
        return series.fillna(False)

    if pd.api.types.is_numeric_dtype(series):
        return series.fillna(0).ne(0)

    return (
        series.astype(str)
        .str.strip()
        .str.lower()
        .isin(["true", "1", "yes", "y", "t"])
    )


def save_table(data, filename):
    path = OUTDIR / filename
    data.to_csv(path, sep="\t", index=False)
    print(f"[SAVED] {filename}")


def save_validation():
    lines = [
        "SCRIPT 120 VALIDATION",
        "=" * 70,
        "",
        f"Passed checks: {len(passed)}",
        f"Failed checks: {len(failed)}",
        "",
        "PASSED",
        "------",
    ]

    lines.extend([f"PASS: {x}" for x in passed])

    lines.extend([
        "",
        "FAILED",
        "------",
    ])

    lines.extend(
        [f"FAIL: {x}" for x in failed]
        if failed else ["None"]
    )

    (OUTDIR / "script120_validation.txt").write_text(
        "\n".join(lines),
        encoding="utf-8"
    )


# ============================================================
# 3. LOAD DATA
# ============================================================

print("\n" + "=" * 75)
print("SCRIPT 120: EXP2 TIER GENE COMPARISON")
print("=" * 75)

if not TIER_FILE.exists():
    raise FileNotFoundError(TIER_FILE)

if not EXPRESSION_FILE.exists():
    raise FileNotFoundError(EXPRESSION_FILE)

tier = pd.read_csv(
    TIER_FILE,
    sep="\t",
    low_memory=False
)

expression = pd.read_csv(
    EXPRESSION_FILE,
    sep="\t",
    low_memory=False
)

print("\nInput dimensions:")
print("Tier classification:", tier.shape)
print("SC288 expression:", expression.shape)


# ============================================================
# 4. CHECK INPUT STRUCTURE
# ============================================================

require_columns(
    tier,
    ["sample", "barcode", "candidate_tier"],
    "Tier classification"
)

require_columns(
    expression,
    [
        "sample",
        "barcode",
        "gene_id",
        "counts",
        "gene_name",
        "is_rDNA_overlap",
        "is_protein_coding",
        "is_non_protein_coding",
    ],
    "SC288 expression"
)

for column in ["sample", "barcode"]:
    tier[column] = tier[column].astype(str)
    expression[column] = expression[column].astype(str)

expression["gene_id"] = expression["gene_id"].astype(str)

expression["counts"] = pd.to_numeric(
    expression["counts"],
    errors="coerce"
)

if expression["counts"].isna().any():
    raise ValueError("Non-numeric values found in counts.")

if (expression["counts"] <= 0).any():
    raise ValueError("Non-positive expression counts detected.")

check(
    not tier.duplicated(["sample", "barcode"]).any(),
    "Tier table has unique sample/barcode pairs"
)

check(
    not expression.duplicated(
        ["sample", "barcode", "gene_id"]
    ).any(),
    "Expression table has unique sample/barcode/gene records"
)

tier["tier"] = tier["candidate_tier"].map(TIER_MAP)

if tier["tier"].isna().any():
    raise ValueError(
        "Unknown tier labels: "
        + str(tier.loc[tier["tier"].isna(), "candidate_tier"].unique())
    )

check(
    set(tier["sample"].unique()) == set(SAMPLES),
    "Both expected samples are present"
)


# ============================================================
# 5. CANDIDATE DISTRIBUTION
# ============================================================

print("\nCANDIDATE DISTRIBUTION")
print("-" * 75)

candidate_summary = (
    tier.groupby(["sample", "tier"])
    .agg(
        candidate_barcodes=("barcode", "nunique")
    )
    .reset_index()
)

print(candidate_summary.to_string(index=False))

for current_tier, expected in EXPECTED_TIER_COUNTS.items():
    observed = int(
        (tier["tier"] == current_tier).sum()
    )

    check(
        observed == expected,
        f"Tier {current_tier}: {observed}/{expected} candidates"
    )

for (sample, current_tier), expected in (
    EXPECTED_SAMPLE_TIER_COUNTS.items()
):
    observed = int(
        (
            (tier["sample"] == sample)
            & (tier["tier"] == current_tier)
        ).sum()
    )

    check(
        observed == expected,
        f"{sample}, tier {current_tier}: {observed}/{expected}"
    )

candidate_summary["tier_label"] = (
    candidate_summary["tier"].map(TIER_LABELS)
)

save_table(
    candidate_summary,
    "tier_candidate_counts_by_sample.tsv"
)


# ============================================================
# 6. MATCH EXPRESSION TO CANDIDATE BARCODE PAIRS
# ============================================================

tier_keys = tier[
    ["sample", "barcode", "tier"]
].drop_duplicates()

df = expression.merge(
    tier_keys,
    on=["sample", "barcode"],
    how="inner",
    validate="many_to_one"
)

matched_pairs = df[
    ["sample", "barcode"]
].drop_duplicates()

check(
    len(tier_keys) == 54,
    "54 candidate barcode pairs in tier table"
)

check(
    len(matched_pairs) <= len(tier_keys),
    "Expression records match classified barcode pairs"
)

print("\nBARCODE MATCHING")
print("-" * 75)
print("Candidate barcode pairs:", len(tier_keys))
print("Matched barcode pairs:", len(matched_pairs))
print("Expression records:", len(df))
print("Unique genes:", df["gene_id"].nunique())


# ============================================================
# 7. EXPRESSION CATEGORIES
# ============================================================

df["is_rDNA"] = as_bool(df["is_rDNA_overlap"])
df["is_protein"] = as_bool(df["is_protein_coding"])
df["is_nonprotein"] = as_bool(
    df["is_non_protein_coding"]
)

df["category"] = "other"

df.loc[df["is_rDNA"], "category"] = "rDNA_overlap"

df.loc[
    df["is_nonprotein"],
    "category"
] = "non_protein_coding"

df.loc[
    df["is_protein"] & ~df["is_rDNA"],
    "category"
] = "protein_coding_non_rDNA"

coding = df.loc[
    df["is_protein"] & ~df["is_rDNA"]
].copy()

check(
    len(coding) > 0,
    "Protein-coding non-rDNA expression records available"
)

category_summary = (
    df.groupby("category")
    .agg(
        records=("gene_id", "size"),
        unique_genes=("gene_id", "nunique"),
        total_counts=("counts", "sum"),
        barcode_records=("barcode", "count"),
    )
    .reset_index()
)

print("\nEXPRESSION CATEGORIES")
print("-" * 75)
print(category_summary.to_string(index=False))

save_table(
    category_summary,
    "tier_expression_category_summary.tsv"
)


# ============================================================
# 8. EXPRESSION SUMMARY BY SAMPLE AND TIER
# ============================================================

sample_tier_summary = (
    df.groupby(["sample", "tier", "category"])
    .agg(
        expression_records=("gene_id", "size"),
        unique_genes=("gene_id", "nunique"),
        total_counts=("counts", "sum"),
    )
    .reset_index()
)

sample_denominators = (
    tier.groupby(["sample", "tier"])
    .agg(
        total_barcodes=("barcode", "nunique")
    )
    .reset_index()
)

sample_tier_summary = sample_tier_summary.merge(
    sample_denominators,
    on=["sample", "tier"],
    how="left",
    validate="many_to_one"
)

sample_tier_summary["counts_per_candidate"] = (
    sample_tier_summary["total_counts"]
    / sample_tier_summary["total_barcodes"]
)

save_table(
    sample_tier_summary,
    "tier_expression_summary_by_sample.tsv"
)


# ============================================================
# 9. EXPRESSION SUMMARY OVERALL
# ============================================================

overall_denominators = (
    tier.groupby("tier")
    .agg(
        total_barcodes=("barcode", "size")
    )
    .reset_index()
)

overall_summary = (
    df.groupby(["tier", "category"])
    .agg(
        expression_records=("gene_id", "size"),
        unique_genes=("gene_id", "nunique"),
        total_counts=("counts", "sum"),
    )
    .reset_index()
)

overall_summary = overall_summary.merge(
    overall_denominators,
    on="tier",
    how="left",
    validate="many_to_one"
)

overall_summary["counts_per_candidate"] = (
    overall_summary["total_counts"]
    / overall_summary["total_barcodes"]
)

save_table(
    overall_summary,
    "tier_expression_summary_overall.tsv"
)


# ============================================================
# 10. GENE DETECTION BY SAMPLE AND TIER
# ============================================================

gene_sample_counts = (
    coding.groupby(
        ["sample", "tier", "gene_id", "gene_name"],
        dropna=False
    )
    .agg(
        total_counts=("counts", "sum")
    )
    .reset_index()
)

gene_sample_detections = (
    coding[
        ["sample", "tier", "gene_id", "barcode"]
    ]
    .drop_duplicates()
    .groupby(["sample", "tier", "gene_id"])
    .size()
    .rename("barcode_detections")
    .reset_index()
)

gene_sample = gene_sample_counts.merge(
    gene_sample_detections,
    on=["sample", "tier", "gene_id"],
    how="left",
    validate="one_to_one"
)

gene_sample = gene_sample.merge(
    sample_denominators,
    on=["sample", "tier"],
    how="left",
    validate="many_to_one"
)

gene_sample["detection_fraction"] = (
    gene_sample["barcode_detections"]
    / gene_sample["total_barcodes"]
)

gene_sample["detection_percent"] = (
    100 * gene_sample["detection_fraction"]
)

gene_sample["mean_counts_per_detected_barcode"] = (
    gene_sample["total_counts"]
    / gene_sample["barcode_detections"]
)

gene_sample = gene_sample.sort_values(
    ["sample", "gene_id", "tier"]
)

save_table(
    gene_sample,
    "tier_gene_detection_by_sample.tsv"
)


# ============================================================
# 11. OVERALL GENE DETECTION BY TIER
# ============================================================

gene_counts_overall = (
    coding.groupby(
        ["tier", "gene_id", "gene_name"],
        dropna=False
    )
    .agg(
        total_counts=("counts", "sum")
    )
    .reset_index()
)

gene_detections_overall = (
    coding[
        ["tier", "gene_id", "sample", "barcode"]
    ]
    .drop_duplicates()
    .groupby(["tier", "gene_id"])
    .size()
    .rename("barcode_detections")
    .reset_index()
)

gene_overall = gene_counts_overall.merge(
    gene_detections_overall,
    on=["tier", "gene_id"],
    how="left",
    validate="one_to_one"
)

gene_overall = gene_overall.merge(
    overall_denominators,
    on="tier",
    how="left",
    validate="many_to_one"
)

gene_overall["detection_fraction"] = (
    gene_overall["barcode_detections"]
    / gene_overall["total_barcodes"]
)

gene_overall["detection_percent"] = (
    100 * gene_overall["detection_fraction"]
)

gene_overall["mean_counts_per_detected_barcode"] = (
    gene_overall["total_counts"]
    / gene_overall["barcode_detections"]
)

gene_overall = gene_overall.sort_values(
    ["gene_id", "tier"]
)

save_table(
    gene_overall,
    "tier_gene_detection_overall.tsv"
)


# ============================================================
# 12. TARGET GENES BY SAMPLE AND TIER
# ============================================================

target_sample_records = []

for sample in SAMPLES:
    for gene_id, gene_name in TARGET_GENES.items():
        for current_tier in TIERS:

            subset = coding.loc[
                (coding["sample"] == sample)
                & (coding["tier"] == current_tier)
                & (coding["gene_id"] == gene_id)
            ]

            denominator_row = sample_denominators.loc[
                (sample_denominators["sample"] == sample)
                & (sample_denominators["tier"] == current_tier)
            ]

            denominator = (
                int(denominator_row["total_barcodes"].iloc[0])
                if len(denominator_row) else 0
            )

            detections = len(
                subset[["sample", "barcode"]].drop_duplicates()
            )

            total_counts = float(subset["counts"].sum())

            target_sample_records.append({
                "sample": sample,
                "tier": current_tier,
                "gene_id": gene_id,
                "gene_name": gene_name,
                "total_barcodes": denominator,
                "barcode_detections": detections,
                "detection_fraction": (
                    detections / denominator
                    if denominator else np.nan
                ),
                "detection_percent": (
                    100 * detections / denominator
                    if denominator else np.nan
                ),
                "total_counts": total_counts,
                "mean_counts_per_detected_barcode": (
                    total_counts / detections
                    if detections else np.nan
                ),
            })

target_by_sample = pd.DataFrame(target_sample_records)

save_table(
    target_by_sample,
    "target_gene_comparison_by_sample.tsv"
)


# ============================================================
# 13. TARGET GENES OVERALL
# ============================================================

target_overall_records = []

for gene_id, gene_name in TARGET_GENES.items():
    for current_tier in TIERS:

        subset = coding.loc[
            (coding["tier"] == current_tier)
            & (coding["gene_id"] == gene_id)
        ]

        denominator_row = overall_denominators.loc[
            overall_denominators["tier"] == current_tier
        ]

        denominator = (
            int(denominator_row["total_barcodes"].iloc[0])
            if len(denominator_row) else 0
        )

        detections = len(
            subset[["sample", "barcode"]].drop_duplicates()
        )

        total_counts = float(subset["counts"].sum())

        target_overall_records.append({
            "tier": current_tier,
            "gene_id": gene_id,
            "gene_name": gene_name,
            "total_barcodes": denominator,
            "barcode_detections": detections,
            "detection_fraction": (
                detections / denominator
                if denominator else np.nan
            ),
            "detection_percent": (
                100 * detections / denominator
                if denominator else np.nan
            ),
            "total_counts": total_counts,
            "mean_counts_per_detected_barcode": (
                total_counts / detections
                if detections else np.nan
            ),
        })

target_overall = pd.DataFrame(target_overall_records)

save_table(
    target_overall,
    "target_gene_comparison_overall.tsv"
)


# ============================================================
# 14. BARCODE-LEVEL TARGET GENE PROFILES
# ============================================================

profiles = tier[
    ["sample", "barcode", "tier"]
].drop_duplicates().copy()

for gene_id, gene_name in TARGET_GENES.items():

    subset = coding.loc[
        coding["gene_id"] == gene_id,
        ["sample", "barcode", "counts"]
    ]

    subset = (
        subset.groupby(
            ["sample", "barcode"],
            as_index=False
        )
        .agg(
            **{f"{gene_id}_counts": ("counts", "sum")}
        )
    )

    profiles = profiles.merge(
        subset,
        on=["sample", "barcode"],
        how="left",
        validate="one_to_one"
    )

    profiles[f"{gene_id}_counts"] = (
        profiles[f"{gene_id}_counts"].fillna(0)
    )

    profiles[f"{gene_id}_detected"] = (
        profiles[f"{gene_id}_counts"] > 0
    )

detection_columns = [
    f"{gene_id}_detected"
    for gene_id in TARGET_GENES
]

count_columns = [
    f"{gene_id}_counts"
    for gene_id in TARGET_GENES
]

profiles["target_gene_count"] = (
    profiles[detection_columns].sum(axis=1)
)

profiles["target_gene_total_counts"] = (
    profiles[count_columns].sum(axis=1)
)

profiles["all_three_targets_detected"] = (
    profiles["target_gene_count"] == 3
)

profiles = profiles.sort_values(
    ["sample", "tier", "barcode"]
)

save_table(
    profiles,
    "barcode_target_gene_profiles.tsv"
)


# ============================================================
# 15. TIER GROUP SUMMARY
# ============================================================

tier_group_records = []

for current_tier in TIERS:

    candidate_subset = tier.loc[
        tier["tier"] == current_tier
    ]

    coding_subset = coding.loc[
        coding["tier"] == current_tier
    ]

    profile_subset = profiles.loc[
        profiles["tier"] == current_tier
    ]

    tier_group_records.append({
        "tier": current_tier,
        "tier_label": TIER_LABELS[current_tier],
        "candidate_barcodes": len(candidate_subset),
        "protein_coding_non_rDNA_records": len(coding_subset),
        "unique_protein_coding_genes": (
            coding_subset["gene_id"].nunique()
        ),
        "total_protein_coding_counts": (
            coding_subset["counts"].sum()
        ),
        "barcodes_with_target_gene": int(
            (profile_subset["target_gene_count"] >= 1).sum()
        ),
        "barcodes_with_at_least_two_targets": int(
            (profile_subset["target_gene_count"] >= 2).sum()
        ),
        "barcodes_with_all_three_targets": int(
            profile_subset["all_three_targets_detected"].sum()
        ),
        "median_target_gene_count": (
            profile_subset["target_gene_count"].median()
        ),
    })

tier_group_summary = pd.DataFrame(tier_group_records)

save_table(
    tier_group_summary,
    "tier_group_expression_summary.tsv"
)


# ============================================================
# 16. RECURRENT GENES BY TIER
# ============================================================

recurrent_records = []

for current_tier in TIERS:

    subset = coding.loc[
        coding["tier"] == current_tier
    ]

    denominators = tier.loc[
        tier["tier"] == current_tier,
        ["sample", "barcode"]
    ].drop_duplicates()

    total_barcodes = len(denominators)

    gene_counts = (
        subset.groupby(
            ["gene_id", "gene_name"],
            dropna=False
        )
        .agg(
            total_counts=("counts", "sum")
        )
        .reset_index()
    )

    gene_detections = (
        subset[
            ["gene_id", "sample", "barcode"]
        ]
        .drop_duplicates()
        .groupby("gene_id")
        .size()
        .rename("barcode_detections")
        .reset_index()
    )

    result = gene_counts.merge(
        gene_detections,
        on="gene_id",
        how="left",
        validate="one_to_one"
    )

    result["tier"] = current_tier
    result["total_barcodes"] = total_barcodes

    result["detection_fraction"] = (
        result["barcode_detections"] / total_barcodes
    )

    result["detection_percent"] = (
        100 * result["detection_fraction"]
    )

    recurrent_records.append(result)

recurrent = pd.concat(
    recurrent_records,
    ignore_index=True
)

recurrent = recurrent.sort_values(
    ["tier", "barcode_detections", "total_counts"],
    ascending=[True, False, False]
)

save_table(
    recurrent,
    "recurrent_genes_by_tier.tsv"
)


# ============================================================
# 17. FINAL VALIDATION
# ============================================================

check(
    len(tier) == 54,
    "Exactly 54 candidate rows"
)

check(
    len(profiles) == 54,
    "Exactly 54 barcode profiles"
)

check(
    target_by_sample.shape[0] == 18,
    "18 target gene/sample/tier records"
)

check(
    target_overall.shape[0] == 9,
    "9 overall target gene/tier records"
)

check(
    gene_overall["barcode_detections"].notna().all(),
    "No missing gene detection counts"
)

check(
    (
        gene_overall["barcode_detections"]
        <= gene_overall["total_barcodes"]
    ).all(),
    "Gene detection counts do not exceed denominators"
)

check(
    (
        target_overall["barcode_detections"]
        <= target_overall["total_barcodes"]
    ).all(),
    "Target gene detection counts do not exceed denominators"
)

check(
    profiles["sample"].isin(SAMPLES).all(),
    "Only expected samples in barcode profiles"
)

check(
    profiles["tier"].isin(TIERS).all(),
    "Only A, B and C tiers in barcode profiles"
)

check(
    (df["counts"] > 0).all(),
    "All expression records have positive counts"
)

check(
    coding["gene_id"].notna().all(),
    "Protein-coding gene identifiers are present"
)


# ============================================================
# 18. SUMMARY REPORT
# ============================================================

summary_lines = [
    "SCRIPT 120: EXP2 TIER GENE COMPARISON",
    "=" * 75,
    "",
    f"Tier input dimensions: {tier.shape}",
    f"Expression input dimensions: {expression.shape}",
    f"Matched expression records: {len(df)}",
    f"Protein-coding non-rDNA records: {len(coding)}",
    f"Unique protein-coding non-rDNA genes: {coding['gene_id'].nunique()}",
    "",
    "CANDIDATE COUNTS",
    "----------------",
    candidate_summary.to_string(index=False),
    "",
    "TARGET GENES OVERALL",
    "--------------------",
    target_overall.to_string(index=False),
    "",
    "TIER GROUP SUMMARY",
    "------------------",
    tier_group_summary.to_string(index=False),
    "",
    "VALIDATION",
    "----------",
    f"Passed: {len(passed)}",
    f"Failed: {len(failed)}",
    "",
    "INTERPRETATION LIMITATIONS",
    "--------------------------",
    "SC288-assigned expression does not independently prove",
    "that reads originated from S. cerevisiae cells.",
    "Potential explanations include cross-mapping, ambient RNA,",
    "mixed-species droplets or other technical effects.",
    "Tier groups were defined using earlier QC criteria.",
    "Their differences are not independent biological validation.",
]

(OUTDIR / "script120_summary.txt").write_text(
    "\n".join(summary_lines),
    encoding="utf-8"
)


# ============================================================
# 19. VALIDATION FILE AND OUTPUT MANIFEST
# ============================================================

save_validation()

output_files = sorted(
    path.name
    for path in OUTDIR.iterdir()
    if path.is_file()
    and path.name != "script120_output_manifest.tsv"
)

manifest = pd.DataFrame({
    "filename": output_files
})

save_table(
    manifest,
    "script120_output_manifest.tsv"
)


# ============================================================
# 20. FINAL STATUS
# ============================================================

print("\n" + "=" * 75)

if failed:
    print("SCRIPT 120: VALIDATION FAILED")
    print("=" * 75)

    for message in failed:
        print("[FAIL]", message)

    print(
        "\nSee:",
        OUTDIR / "script120_validation.txt"
    )

    sys.exit(1)

print("SCRIPT 120: VALIDATION PASSED")
print("=" * 75)

print("\nTier distribution:")

for current_tier in TIERS:
    print(
        current_tier,
        int((tier["tier"] == current_tier).sum())
    )

print("\nOutput directory:")
print(OUTDIR)

print("\nSCRIPT 120 COMPLETED SUCCESSFULLY")
