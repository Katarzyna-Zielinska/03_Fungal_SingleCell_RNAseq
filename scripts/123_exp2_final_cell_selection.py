
#!/usr/bin/env python3

"""
SCRIPT 123
Final barcode selection for GSE251966 exp2.

Integrates:
- Script 115: integrated final QC decision matrix
- Script 116: candidate tier classification
- Script 120: target gene profiles
- Potential doublet audit

Creates:
- Complete final decision table for all candidate barcodes
- Primary A-tier barcode lists
- Extended A+B barcode lists
- C-tier review lists
- Sample-level summary
- Validation report

No original data are modified.
"""

from pathlib import Path
import sys
import pandas as pd


# ============================================================
# PATHS
# ============================================================

ROOT = Path.cwd()

BASE = (
    ROOT
    / "results/GSE251966/exp2_species_QC/gene_level_audit"
)

DECISION_FILE = (
    BASE
    / "script115_integrated_final_qc"
    / "exp2_final_qc_decision_matrix.tsv"
)

TIER_FILE = (
    BASE
    / "script116_candidate_tier_classification"
    / "exp2_candidate_tier_classification.tsv"
)

TARGET_FILE = (
    BASE
    / "script120_tier_gene_comparison"
    / "barcode_target_gene_profiles.tsv"
)

DOUBLET_FILE = (
    ROOT
    / "results/GSE251966/exp2_species_QC"
    / "potential_doublet_audit"
    / "potential_doublet_candidate_metrics.tsv"
)

OUT = BASE / "script123_final_cell_selection"


# ============================================================
# HELPERS
# ============================================================

def load_table(path, name):
    if not path.exists():
        raise FileNotFoundError(
            f"Missing input file ({name}): {path}"
        )

    df = pd.read_csv(
        path,
        sep="\t",
        encoding="utf-8-sig",
    )

    if df.empty:
        raise ValueError(f"Empty input file: {path}")

    return df


def validate_key(df, name):
    required = {"sample", "barcode"}

    if not required.issubset(df.columns):
        raise ValueError(
            f"{name}: missing sample/barcode columns"
        )

    if df[["sample", "barcode"]].isna().any().any():
        raise ValueError(
            f"{name}: missing sample or barcode identifiers"
        )

    duplicates = df.duplicated(
        subset=["sample", "barcode"]
    )

    if duplicates.any():
        raise ValueError(
            f"{name}: duplicate sample/barcode keys detected"
        )


def save_tsv(df, filename):
    df.to_csv(
        OUT / filename,
        sep="\t",
        index=False,
        encoding="utf-8",
    )


def write_barcode_list(df, filename):
    path = OUT / filename

    path.write_text(
        "\n".join(df["barcode"].astype(str)) + "\n",
        encoding="utf-8",
    )


# ============================================================
# LOAD INPUTS
# ============================================================

print("=" * 70)
print("SCRIPT 123: FINAL exp2 BARCODE SELECTION")
print("=" * 70)

OUT.mkdir(parents=True, exist_ok=True)

decision = load_table(DECISION_FILE, "Script 115")
tiers = load_table(TIER_FILE, "Script 116")
targets = load_table(TARGET_FILE, "Script 120")
doublets = load_table(DOUBLET_FILE, "Potential doublet audit")

for name, df in [
    ("decision", decision),
    ("tiers", tiers),
    ("targets", targets),
    ("doublets", doublets),
]:
    validate_key(df, name)
    print(f"{name}: {df.shape[0]} rows, {df.shape[1]} columns")


# ============================================================
# VALIDATE CORE INPUTS
# ============================================================

if len(decision) != 54:
    raise ValueError(
        f"Expected 54 candidates in Script 115, found {len(decision)}"
    )

if len(tiers) != 54:
    raise ValueError(
        f"Expected 54 candidates in Script 116, found {len(tiers)}"
    )

if len(targets) != 54:
    raise ValueError(
        f"Expected 54 candidates in Script 120, found {len(targets)}"
    )

if len(doublets) != 54:
    raise ValueError(
        f"Expected 54 candidates in doublet audit, found {len(doublets)}"
    )

KEY = ["sample", "barcode"]

decision_keys = set(map(tuple, decision[KEY].to_numpy()))
tier_keys = set(map(tuple, tiers[KEY].to_numpy()))
target_keys = set(map(tuple, targets[KEY].to_numpy()))
doublet_keys = set(map(tuple, doublets[KEY].to_numpy()))

if not (
    decision_keys == tier_keys == target_keys == doublet_keys
):
    raise ValueError(
        "Candidate barcode sets differ between input files. "
        "Selection stopped to avoid incorrect merging."
    )


# ============================================================
# BUILD FINAL TABLE
# ============================================================

# Script 116 is the authoritative source of tier classification.
final = tiers.copy()

# Preserve original Script 115 decision.
if "final_decision" in decision.columns:
    decision_subset = decision[
        KEY + ["final_decision"]
    ].rename(
        columns={"final_decision": "script115_final_decision"}
    )

    final = final.merge(
        decision_subset,
        on=KEY,
        how="left",
        validate="one_to_one",
    )

# Add target gene profile.
target_columns = [
    "sample",
    "barcode",
    "YLR272C_counts",
    "YLR272C_detected",
    "YLR305C_counts",
    "YLR305C_detected",
    "YLR162W-A_counts",
    "YLR162W-A_detected",
    "target_gene_count",
    "target_gene_total_counts",
    "all_three_targets_detected",
]

target_columns = [
    c for c in target_columns
    if c in targets.columns
]

target_subset = targets[target_columns].copy()

if "tier" in target_subset.columns:
    target_subset = target_subset.drop(columns=["tier"])

final = final.merge(
    target_subset,
    on=KEY,
    how="left",
    validate="one_to_one",
)

# Add independent doublet review flag.
doublet_columns = [
    "sample",
    "barcode",
    "review_flag",
]

doublet_columns = [
    c for c in doublet_columns
    if c in doublets.columns
]

doublet_subset = doublets[doublet_columns].copy()

if "review_flag" in doublet_subset.columns:
    doublet_subset = doublet_subset.rename(
        columns={"review_flag": "doublet_review_flag"}
    )

final = final.merge(
    doublet_subset,
    on=KEY,
    how="left",
    validate="one_to_one",
)


# ============================================================
# FINAL ANALYTICAL DECISIONS
# ============================================================

tier_column = "candidate_tier"

if tier_column not in final.columns:
    raise ValueError("Script 116 candidate_tier column is missing.")

tier_map = {
    "A_LOWER_REVIEW_PRIORITY": "A",
    "B_MANUAL_REVIEW": "B",
    "C_HIGH_PRIORITY_REVIEW": "C",
}

final["tier_short"] = final[tier_column].map(tier_map)

if final["tier_short"].isna().any():
    raise ValueError("Unrecognized candidate tier found.")

decision_map = {
    "A": "RETAIN_PRIMARY",
    "B": "RETAIN_EXTENDED_REVIEW",
    "C": "REVIEW_BEFORE_INCLUSION",
}

final["final_selection_decision"] = (
    final["tier_short"].map(decision_map)
)

confidence_map = {
    "A": "Higher relative confidence",
    "B": "Intermediate; manual review",
    "C": "Lower relative confidence; high review priority",
}

final["selection_confidence_category"] = (
    final["tier_short"].map(confidence_map)
)

final["primary_analysis"] = (
    final["tier_short"] == "A"
)

final["extended_analysis"] = (
    final["tier_short"].isin(["A", "B"])
)

final["requires_manual_review"] = (
    final["tier_short"].isin(["B", "C"])
)

# Preserve the original tier classification.
# These labels are relative review priorities, not
# experimentally validated probabilities of cell identity.


# ============================================================
# SORT AND EXPORT COMPLETE TABLE
# ============================================================

sample_order = {
    "exp2s1": 1,
    "exp2s2": 2,
}

tier_order = {
    "A": 1,
    "B": 2,
    "C": 3,
}

final["_sample_order"] = (
    final["sample"].map(sample_order).fillna(99)
)

final["_tier_order"] = (
    final["tier_short"].map(tier_order)
)

final = final.sort_values(
    ["_sample_order", "_tier_order", "barcode"]
).drop(
    columns=["_sample_order", "_tier_order"]
).reset_index(drop=True)

save_tsv(
    final,
    "exp2_final_barcode_selection.tsv",
)


# ============================================================
# EXPORT BARCODE LISTS
# ============================================================

primary = final[
    final["tier_short"] == "A"
].copy()

extended = final[
    final["tier_short"].isin(["A", "B"])
].copy()

review_B = final[
    final["tier_short"] == "B"
].copy()

review_C = final[
    final["tier_short"] == "C"
].copy()

save_tsv(primary, "exp2_primary_A_candidates.tsv")
save_tsv(extended, "exp2_extended_AB_candidates.tsv")
save_tsv(review_B, "exp2_tier_B_manual_review.tsv")
save_tsv(review_C, "exp2_tier_C_high_priority_review.tsv")

for sample in ["exp2s1", "exp2s2"]:

    sample_primary = primary[
        primary["sample"] == sample
    ]

    sample_extended = extended[
        extended["sample"] == sample
    ]

    sample_C = review_C[
        review_C["sample"] == sample
    ]

    write_barcode_list(
        sample_primary,
        f"{sample}_primary_A_barcodes.txt",
    )

    write_barcode_list(
        sample_extended,
        f"{sample}_extended_AB_barcodes.txt",
    )

    write_barcode_list(
        sample_C,
        f"{sample}_tier_C_review_barcodes.txt",
    )


# ============================================================
# SAMPLE-LEVEL SUMMARY
# ============================================================

summary_rows = []

for sample in ["exp2s1", "exp2s2"]:

    subset = final[final["sample"] == sample]

    row = {
        "sample": sample,
        "total_candidates": len(subset),
        "tier_A_primary": int(
            (subset["tier_short"] == "A").sum()
        ),
        "tier_B_manual_review": int(
            (subset["tier_short"] == "B").sum()
        ),
        "tier_C_high_priority_review": int(
            (subset["tier_short"] == "C").sum()
        ),
        "primary_A_plus_extended_B": int(
            subset["extended_analysis"].sum()
        ),
        "primary_A_only": int(
            subset["primary_analysis"].sum()
        ),
    }

    if "sc5314_fraction" in subset.columns:
        row["median_SC5314_fraction"] = (
            pd.to_numeric(
                subset["sc5314_fraction"],
                errors="coerce",
            ).median()
        )

    if "nCount_non_rRNA" in subset.columns:
        row["median_nCount_non_rRNA"] = (
            pd.to_numeric(
                subset["nCount_non_rRNA"],
                errors="coerce",
            ).median()
        )

    if "nFeature_non_rRNA" in subset.columns:
        row["median_nFeature_non_rRNA"] = (
            pd.to_numeric(
                subset["nFeature_non_rRNA"],
                errors="coerce",
            ).median()
        )

    if "log10GenesPerUMI_non_rRNA" in subset.columns:
        row["median_complexity"] = (
            pd.to_numeric(
                subset["log10GenesPerUMI_non_rRNA"],
                errors="coerce",
            ).median()
        )

    if "target_gene_count" in subset.columns:
        row["barcodes_with_target_gene"] = int(
            (
                pd.to_numeric(
                    subset["target_gene_count"],
                    errors="coerce",
                ).fillna(0) > 0
            ).sum()
        )

    summary_rows.append(row)

summary = pd.DataFrame(summary_rows)

save_tsv(
    summary,
    "exp2_final_selection_sample_summary.tsv",
)


# ============================================================
# VALIDATION
# ============================================================

checks = {
    "54_candidates_preserved": len(final) == 54,
    "54_unique_sample_barcode_pairs": (
        not final.duplicated(KEY).any()
    ),
    "all_candidates_have_tier": (
        final["tier_short"].notna().all()
    ),
    "24_primary_A_candidates": len(primary) == 24,
    "40_extended_AB_candidates": len(extended) == 40,
    "14_tier_C_candidates": len(review_C) == 14,
    "all_samples_present": (
        set(final["sample"]) == {"exp2s1", "exp2s2"}
    ),
    "no_missing_target_profile": (
        final["target_gene_count"].notna().all()
        if "target_gene_count" in final.columns
        else False
    ),
}

validation_lines = [
    "SCRIPT 123 — FINAL exp2 CELL SELECTION",
    "=" * 60,
    "",
    f"Total candidates: {len(final)}",
    f"Primary A: {len(primary)}",
    f"Extended A+B: {len(extended)}",
    f"Tier B: {len(review_B)}",
    f"Tier C: {len(review_C)}",
    "",
    "VALIDATION:",
]

for name, passed in checks.items():
    validation_lines.append(
        f"{name}: {'PASS' if passed else 'FAIL'}"
    )

all_passed = all(checks.values())

validation_lines.extend([
    "",
    f"OVERALL: {'PASS' if all_passed else 'FAIL'}",
])

(OUT / "script123_validation.txt").write_text(
    "\n".join(validation_lines) + "\n",
    encoding="utf-8",
)


# ============================================================
# REPORT
# ============================================================

report = [
    "FINAL exp2 BARCODE SELECTION",
    "=" * 60,
    "",
    "Primary analysis: Tier A",
    "Extended sensitivity analysis: Tier A + Tier B",
    "Tier C: retained for documentation and manual review.",
    "",
    "Tier labels represent relative review priority,",
    "not experimentally validated cell identity probabilities.",
    "",
    summary.to_string(index=False),
    "",
    f"Validation: {'PASS' if all_passed else 'FAIL'}",
]

(OUT / "exp2_final_selection_report.txt").write_text(
    "\n".join(report) + "\n",
    encoding="utf-8",
)


# ============================================================
# FINISH
# ============================================================

print("\n" + "=" * 70)
print("SCRIPT 123 FINISHED")
print("=" * 70)

print(summary.to_string(index=False))

print("\nOutput directory:")
print(OUT)

print("\nPrimary A candidates:", len(primary))
print("Extended A+B candidates:", len(extended))
print("Tier C review candidates:", len(review_C))

print("\nValidation:", "PASS" if all_passed else "FAIL")

if not all_passed:
    sys.exit(
        "Validation failed. Review script123_validation.txt."
    )
