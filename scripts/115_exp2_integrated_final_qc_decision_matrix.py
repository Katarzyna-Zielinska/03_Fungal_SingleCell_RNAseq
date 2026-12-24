
from pathlib import Path
import pandas as pd
import numpy as np


# ============================================================
# SCRIPT 115
# Integrated Final QC Decision Matrix
#
# Dataset: GSE251966, exp2s1 and exp2s2
#
# Integrates:
#   Script 109 - integrated barcode audit
#   Script 112 - potential doublet audit
#   Script 113 - cross-species signal audit
#   Script 114 - gene co-occurrence audit
#   Full barcode QC files
#
# Important interpretation rules:
#   - No automatic barcode exclusion.
#   - Mixed species signal is not proof of a doublet.
#   - BLAST similarity is not proof of read-level cross-mapping.
#   - QC metrics exclude rRNA features.
#   - Variant C fractions have two different denominators.
# ============================================================


# ============================================================
# 1. PATHS
# ============================================================

ROOT = Path("results/GSE251966/exp2_species_QC")

BASE = (
    ROOT
    / "gene_level_audit/final_candidate_classification"
)

OUT = (
    ROOT
    / "gene_level_audit/script115_integrated_final_qc"
)

OUT.mkdir(parents=True, exist_ok=True)


INPUTS = {
    "script109": (
        BASE
        / "final_barcode_integrated_audit"
        / "exp2_integrated_barcode_audit.tsv"
    ),

    "script112": (
        ROOT
        / "potential_doublet_audit"
        / "potential_doublet_candidate_metrics.tsv"
    ),

    "script113": (
        ROOT
        / "gene_level_audit/script113_cross_species_signal_audit"
        / "per_barcode_cross_species_signal.tsv"
    ),

    "script114": (
        ROOT
        / "gene_level_audit/script114_gene_cooccurrence_audit"
        / "barcode_gene_cooccurrence.tsv"
    ),
}


QC_INPUTS = {
    "exp2s1": ROOT / "exp2s1_barcode_QC.tsv",
    "exp2s2": ROOT / "exp2s2_barcode_QC.tsv",
}


OUTPUT_MATRIX = (
    OUT / "exp2_final_qc_decision_matrix.tsv"
)

OUTPUT_SAMPLE = (
    OUT / "exp2_final_qc_sample_summary.tsv"
)

OUTPUT_REVIEW = (
    OUT / "exp2_final_qc_review_summary.tsv"
)

OUTPUT_VALIDATION = (
    OUT / "script115_validation.txt"
)


KEYS = ["sample", "barcode"]


# ============================================================
# 2. HELPER FUNCTIONS
# ============================================================

def require_file(path):

    if not path.exists():

        raise FileNotFoundError(
            f"Required file not found: {path}"
        )


def validate_keys(df, name):

    missing = set(KEYS) - set(df.columns)

    if missing:

        raise ValueError(
            f"{name}: missing key columns: {missing}"
        )

    if df[KEYS].isna().any().any():

        raise ValueError(
            f"{name}: missing sample/barcode values"
        )

    if df.duplicated(KEYS).any():

        raise ValueError(
            f"{name}: duplicate sample/barcode identifiers"
        )


def add_prefix(df, prefix):

    rename = {
        col: f"{prefix}_{col}"
        for col in df.columns
        if col not in KEYS
    }

    return df.rename(columns=rename)


def numeric(series):

    return pd.to_numeric(
        series,
        errors="coerce"
    )


def safe_divide(numerator, denominator):

    numerator = numeric(numerator)
    denominator = numeric(denominator)

    result = numerator / denominator

    return result.replace(
        [np.inf, -np.inf],
        np.nan
    )


def validate_equal(
    first,
    second,
    label,
    tolerance=1e-10
):

    first = numeric(first).to_numpy(dtype=float)
    second = numeric(second).to_numpy(dtype=float)

    if not np.allclose(
        first,
        second,
        rtol=0,
        atol=tolerance,
        equal_nan=True
    ):

        raise ValueError(
            f"Validation failed: {label}"
        )


def save_validation(messages):

    with open(
        OUTPUT_VALIDATION,
        "w",
        encoding="utf-8"
    ) as handle:

        handle.write(
            "\n".join(messages)
        )

        handle.write("\n")


# ============================================================
# 3. CHECK INPUT FILES
# ============================================================

for path in INPUTS.values():

    require_file(path)


for path in QC_INPUTS.values():

    require_file(path)


# ============================================================
# 4. LOAD PREVIOUS AUDITS
# ============================================================

script109 = pd.read_csv(
    INPUTS["script109"],
    sep="\t"
)

script112 = pd.read_csv(
    INPUTS["script112"],
    sep="\t"
)

script113 = pd.read_csv(
    INPUTS["script113"],
    sep="\t"
)

script114 = pd.read_csv(
    INPUTS["script114"],
    sep="\t"
)


print("INPUT DATA")

print("Script 109:", script109.shape)
print("Script 112:", script112.shape)
print("Script 113:", script113.shape)
print("Script 114:", script114.shape)


# ============================================================
# 5. VALIDATE IDENTIFIERS
# ============================================================

for name, df in [
    ("script109", script109),
    ("script112", script112),
    ("script113", script113),
    ("script114", script114),
]:

    validate_keys(df, name)


candidate_keys = set(
    zip(
        script109["sample"],
        script109["barcode"]
    )
)


for name, df in [
    ("script112", script112),
    ("script113", script113),
    ("script114", script114),
]:

    source_keys = set(
        zip(
            df["sample"],
            df["barcode"]
        )
    )

    if source_keys != candidate_keys:

        missing = candidate_keys - source_keys
        extra = source_keys - candidate_keys

        raise ValueError(
            f"{name}: identifier mismatch. "
            f"Missing={len(missing)}, extra={len(extra)}"
        )


print("\nIDENTIFIER VALIDATION: PASS")
print("Unique candidate barcodes:", len(candidate_keys))


# ============================================================
# 6. INTEGRATE AUDIT TABLES
# ============================================================

matrix = script109.copy()


for name, df in [
    ("script112", script112),
    ("script113", script113),
    ("script114", script114),
]:

    prefixed = add_prefix(
        df,
        name
    )

    matrix = matrix.merge(
        prefixed,
        on=KEYS,
        how="left",
        validate="one_to_one",
        indicator="_merge_check"
    )

    if not (matrix["_merge_check"] == "both").all():

        raise ValueError(
            f"Unmatched rows during merge: {name}"
        )

    matrix.drop(
        columns="_merge_check",
        inplace=True
    )


print("\nAUDIT INTEGRATION: PASS")
print("Rows:", len(matrix))
print("Columns:", len(matrix.columns))


# ============================================================
# 7. LOAD FULL BARCODE QC FILES
# ============================================================

required_qc_columns = [
    "barcode",
    "sc288_non_rRNA_counts",
    "sc288_non_rRNA_genes",
    "sc5314_non_rRNA_counts",
    "sc5314_non_rRNA_genes",
    "total_non_rRNA_counts",
    "total_non_rRNA_genes",
    "sc288_fraction",
    "sc5314_fraction",
]


qc_frames = []


for sample, path in QC_INPUTS.items():

    qc = pd.read_csv(
        path,
        sep="\t"
    )

    missing = (
        set(required_qc_columns)
        - set(qc.columns)
    )

    if missing:

        raise ValueError(
            f"{sample}: missing QC columns: {missing}"
        )

    if qc["barcode"].isna().any():

        raise ValueError(
            f"{sample}: missing barcode identifiers"
        )

    if qc["barcode"].duplicated().any():

        raise ValueError(
            f"{sample}: duplicated barcode identifiers"
        )

    qc["sample"] = sample

    qc_frames.append(qc)


qc_all = pd.concat(
    qc_frames,
    ignore_index=True
)

validate_keys(
    qc_all,
    "full_QC"
)


print("\nFULL QC DATA")

print("Total rows:", len(qc_all))

print(
    "Rows per sample:",
    qc_all["sample"].value_counts().to_dict()
)


# ============================================================
# 8. MATCH CANDIDATES TO FULL QC
# ============================================================

qc_columns = [
    "sample",
    "barcode",
    "sc288_non_rRNA_counts",
    "sc288_non_rRNA_genes",
    "sc5314_non_rRNA_counts",
    "sc5314_non_rRNA_genes",
    "total_non_rRNA_counts",
    "total_non_rRNA_genes",
    "sc288_fraction",
    "sc5314_fraction",
]


qc_candidates = qc_all[qc_columns].copy()


# Use separate names to prevent duplicate columns.

qc_candidates.rename(
    columns={
        col: f"{col}_fullQC"
        for col in qc_columns
        if col not in KEYS
    },
    inplace=True
)


matrix = matrix.merge(
    qc_candidates,
    on=KEYS,
    how="left",
    validate="one_to_one",
    indicator="_qc_merge"
)


if not (matrix["_qc_merge"] == "both").all():

    missing_count = (
        matrix["_qc_merge"] != "both"
    ).sum()

    raise ValueError(
        f"{missing_count} candidate barcodes missing from full QC"
    )


matrix.drop(
    columns="_qc_merge",
    inplace=True
)


# ============================================================
# 9. VALIDATE SCRIPT 109 QC AGAINST FULL QC
# ============================================================

validation_messages = []

for col in qc_columns[2:]:

    full_col = f"{col}_fullQC"

    if col not in matrix.columns:

        raise ValueError(
            f"Missing QC column in script 109: {col}"
        )

    validate_equal(
        matrix[col],
        matrix[full_col],
        f"Script 109 versus full QC: {col}"
    )

    validation_messages.append(
        f"PASS: {col} agrees with full QC"
    )

    matrix.drop(
        columns=full_col,
        inplace=True
    )


print("\nFULL QC VALIDATION: PASS")


# ============================================================
# 10. DEFINE NON-rRNA QC METRICS
# ============================================================

matrix["nCount_non_rRNA"] = numeric(
    matrix["total_non_rRNA_counts"]
)

matrix["nFeature_non_rRNA"] = numeric(
    matrix["total_non_rRNA_genes"]
)


matrix["log10GenesPerUMI_non_rRNA"] = np.nan


valid_complexity = (
    (matrix["nCount_non_rRNA"] > 1)
    &
    (matrix["nFeature_non_rRNA"] > 0)
)


matrix.loc[
    valid_complexity,
    "log10GenesPerUMI_non_rRNA"
] = (
    np.log10(
        matrix.loc[
            valid_complexity,
            "nFeature_non_rRNA"
        ]
    )
    /
    np.log10(
        matrix.loc[
            valid_complexity,
            "nCount_non_rRNA"
        ]
    )
)


# ============================================================
# 11. DEFINE VARIANT C USING SCRIPT 113
# ============================================================

matrix["variant_C_counts"] = numeric(
    matrix[
        "script113_C_without_rDNA_and_noncoding_counts"
    ]
)

matrix["variant_C_genes"] = numeric(
    matrix[
        "script113_C_without_rDNA_and_noncoding_genes"
    ]
)


if matrix["variant_C_counts"].isna().any():

    raise ValueError(
        "Missing Variant C count values in script 113"
    )


if matrix["variant_C_genes"].isna().any():

    raise ValueError(
        "Missing Variant C gene values in script 113"
    )


# Compare script 113 Variant C with script 109.

validate_equal(
    matrix["variant_C_counts"],
    matrix["C_without_rDNA_and_noncoding_counts"],
    "Variant C counts: script 113 versus script 109"
)

validate_equal(
    matrix["variant_C_genes"],
    matrix["C_without_rDNA_and_noncoding_genes"],
    "Variant C genes: script 113 versus script 109"
)


validation_messages.append(
    "PASS: Variant C counts agree between scripts 109 and 113"
)

validation_messages.append(
    "PASS: Variant C genes agree between scripts 109 and 113"
)


# ============================================================
# 12. VALIDATE VARIANT C AGAINST SCRIPT 114
# ============================================================

validate_equal(
    matrix["variant_C_counts"],
    matrix["script114_variant_C_counts"],
    "Variant C counts: script 113 versus script 114"
)

validate_equal(
    matrix["variant_C_genes"],
    matrix["script114_variant_C_genes"],
    "Variant C genes: script 113 versus script 114"
)


validation_messages.append(
    "PASS: Variant C counts agree between scripts 113 and 114"
)

validation_messages.append(
    "PASS: Variant C genes agree between scripts 113 and 114"
)


# ============================================================
# 13. CALCULATE TWO VARIANT C FRACTIONS
# ============================================================

matrix["variant_C_of_SC288_fraction"] = safe_divide(
    matrix["variant_C_counts"],
    matrix["sc288_non_rRNA_counts"]
)


matrix["variant_C_of_total_fraction"] = safe_divide(
    matrix["variant_C_counts"],
    matrix["total_non_rRNA_counts"]
)


# These two fractions must not be confused.
#
# variant_C_of_SC288_fraction:
#   Variant C / original SC288 non-rRNA counts
#
# variant_C_of_total_fraction:
#   Variant C / total non-rRNA counts


# ============================================================
# 14. ADD SCRIPT 113 CROSS-SPECIES METRICS
# ============================================================

script113_numeric_columns = [
    "expression_records",
    "all_SC288_expression_counts",
    "all_SC288_genes_detected",
    "rDNA_overlap_counts",
    "rDNA_overlap_genes",
    "noncoding_non_rDNA_counts",
    "noncoding_non_rDNA_genes",
    "partial_BLAST_gene_counts",
    "partial_BLAST_genes_detected",
    "YLR272C_counts",
    "YLR305C_counts",
    "YLR162W_A_counts",
    "other_variant_C_counts",
    "other_variant_C_genes",
]


for col in script113_numeric_columns:

    source_col = f"script113_{col}"

    if source_col in matrix.columns:

        matrix[source_col] = numeric(
            matrix[source_col]
        )


# ============================================================
# 15. ADD SCRIPT 112 DOUBLEt REVIEW METRICS
# ============================================================

doublet_columns = [
    "sc288_count_fraction",
    "sc288_gene_fraction",
    "sc5314_gene_fraction",
    "sc288_to_sc5314_count_ratio",
    "sc288_to_sc5314_gene_ratio",
    "sc288_residual_fraction",
    "log10GenesPerUMI",
    "both_species_detected",
    "sc288_at_least_5_genes",
    "sc288_at_least_10_genes",
    "sc288_at_least_20_counts",
    "sc288_at_least_10_percent_counts",
    "review_flag",
    "species_signal_category",
]


for col in doublet_columns:

    source_col = f"script112_{col}"

    if source_col not in matrix.columns:

        raise ValueError(
            f"Missing expected script 112 column: {source_col}"
        )


# Keep script 112 residual fraction under its original name.
# Its denominator is not used as the Variant C / SC288 fraction.


matrix["script112_review_flag"] = (
    matrix["script112_review_flag"].fillna("not_available")
)


# ============================================================
# 16. ADD SCRIPT 114 GENE CO-OCCURRENCE METRICS
# ============================================================

cooccurrence_columns = [
    "script114_YLR272C_detected",
    "script114_YLR305C_detected",
    "script114_YLR162W-A_detected",
    "script114_number_of_target_genes",
    "script114_target_gene_pattern",
    "script114_target_gene_counts",
    "script114_target_genes_fraction_of_variant_C",
    "script114_other_genes_fraction_of_variant_C",
]


for col in cooccurrence_columns:

    if col not in matrix.columns:

        raise ValueError(
            f"Missing script 114 column: {col}"
        )


matrix["target_genes_detected"] = numeric(
    matrix["script114_number_of_target_genes"]
)

matrix["target_gene_pattern"] = (
    matrix["script114_target_gene_pattern"]
)


# ============================================================
# 17. SPECIES FRACTION CATEGORIES
# ============================================================

matrix["SC5314_fraction_category"] = pd.cut(
    matrix["sc5314_fraction"],
    bins=[
        -np.inf,
        0.80,
        0.85,
        0.90,
        np.inf
    ],
    labels=[
        "below_80_percent",
        "80_to_85_percent",
        "85_to_90_percent",
        "90_percent_or_higher"
    ],
    right=False
)


# ============================================================
# 18. QC AND SPECIES SIGNAL FLAGS
# ============================================================

matrix["flag_both_species_detected"] = (
    (matrix["sc288_non_rRNA_counts"] > 0)
    &
    (matrix["sc5314_non_rRNA_counts"] > 0)
)


matrix["flag_SC5314_below_90_percent"] = (
    matrix["sc5314_fraction"] < 0.90
)


matrix["flag_SC5314_below_85_percent"] = (
    matrix["sc5314_fraction"] < 0.85
)


matrix["flag_SC288_at_least_5_genes"] = (
    matrix["sc288_non_rRNA_genes"] >= 5
)


matrix["flag_SC288_at_least_10_genes"] = (
    matrix["sc288_non_rRNA_genes"] >= 10
)


matrix["flag_SC288_at_least_20_counts"] = (
    matrix["sc288_non_rRNA_counts"] >= 20
)


matrix["flag_variant_C_at_least_5_genes"] = (
    matrix["variant_C_genes"] >= 5
)


matrix["flag_variant_C_at_least_10_genes"] = (
    matrix["variant_C_genes"] >= 10
)


matrix["flag_at_least_2_target_genes"] = (
    matrix["target_genes_detected"] >= 2
)


matrix["flag_all_3_target_genes"] = (
    matrix["target_genes_detected"] == 3
)


# ============================================================
# 19. PROVISIONAL REVIEW REASONS
# ============================================================

def assign_review_reasons(row):

    reasons = []

    if row["sc5314_fraction"] < 0.80:

        reasons.append(
            "SC5314_fraction_below_80_percent"
        )

    elif row["sc5314_fraction"] < 0.85:

        reasons.append(
            "SC5314_fraction_80_to_85_percent"
        )

    elif row["sc5314_fraction"] < 0.90:

        reasons.append(
            "SC5314_fraction_85_to_90_percent"
        )

    if row["sc288_non_rRNA_genes"] >= 10:

        reasons.append(
            "SC288_signal_in_at_least_10_genes"
        )

    if row["sc288_non_rRNA_counts"] >= 20:

        reasons.append(
            "SC288_signal_at_least_20_counts"
        )

    if row["variant_C_genes"] >= 10:

        reasons.append(
            "Variant_C_in_at_least_10_genes"
        )

    if row["target_genes_detected"] >= 2:

        reasons.append(
            "At_least_2_target_genes_detected"
        )

    if row["flag_both_species_detected"]:

        reasons.append(
            "Both_species_signals_detected"
        )

    if not reasons:

        return "routine_review"

    return "; ".join(reasons)


matrix["provisional_review_reasons"] = matrix.apply(
    assign_review_reasons,
    axis=1
)


# ============================================================
# 20. FINAL DECISION POLICY
# ============================================================

# This script creates a decision-support matrix.
# It does not make biological doublet calls.
# It does not automatically exclude any barcode.

matrix["automatic_exclusion"] = False

matrix["automatic_exclusion_reason"] = (
    "No automatic exclusion; manual review required"
)

matrix["final_decision"] = (
    "RETAIN_PENDING_FINAL_REVIEW"
)


# ============================================================
# 21. SAMPLE-LEVEL SUMMARY
# ============================================================

sample_summary = (
    matrix
    .groupby("sample", observed=False)
    .agg(
        candidate_barcodes=("barcode", "count"),

        median_total_non_rRNA_counts=(
            "total_non_rRNA_counts",
            "median"
        ),

        mean_total_non_rRNA_counts=(
            "total_non_rRNA_counts",
            "mean"
        ),

        median_total_non_rRNA_genes=(
            "total_non_rRNA_genes",
            "median"
        ),

        mean_total_non_rRNA_genes=(
            "total_non_rRNA_genes",
            "mean"
        ),

        median_SC5314_fraction=(
            "sc5314_fraction",
            "median"
        ),

        mean_SC5314_fraction=(
            "sc5314_fraction",
            "mean"
        ),

        median_SC288_counts=(
            "sc288_non_rRNA_counts",
            "median"
        ),

        median_SC288_genes=(
            "sc288_non_rRNA_genes",
            "median"
        ),

        median_variant_C_counts=(
            "variant_C_counts",
            "median"
        ),

        median_variant_C_genes=(
            "variant_C_genes",
            "median"
        ),

        median_variant_C_of_SC288_fraction=(
            "variant_C_of_SC288_fraction",
            "median"
        ),

        median_variant_C_of_total_fraction=(
            "variant_C_of_total_fraction",
            "median"
        ),

        both_species_detected=(
            "flag_both_species_detected",
            "sum"
        ),

        SC5314_below_90_percent=(
            "flag_SC5314_below_90_percent",
            "sum"
        ),

        SC5314_below_85_percent=(
            "flag_SC5314_below_85_percent",
            "sum"
        ),

        SC288_at_least_10_genes=(
            "flag_SC288_at_least_10_genes",
            "sum"
        ),

        SC288_at_least_20_counts=(
            "flag_SC288_at_least_20_counts",
            "sum"
        ),

        variant_C_at_least_5_genes=(
            "flag_variant_C_at_least_5_genes",
            "sum"
        ),

        variant_C_at_least_10_genes=(
            "flag_variant_C_at_least_10_genes",
            "sum"
        ),

        at_least_2_target_genes=(
            "flag_at_least_2_target_genes",
            "sum"
        ),

        all_3_target_genes=(
            "flag_all_3_target_genes",
            "sum"
        ),

        automatic_exclusions=(
            "automatic_exclusion",
            "sum"
        )
    )
    .reset_index()
)


# ============================================================
# 22. SPECIES FRACTION REVIEW SUMMARY
# ============================================================

review_summary = (
    matrix
    .groupby(
        [
            "sample",
            "SC5314_fraction_category"
        ],
        observed=False
    )
    .agg(
        barcode_count=("barcode", "count"),

        median_SC5314_fraction=(
            "sc5314_fraction",
            "median"
        ),

        median_SC288_counts=(
            "sc288_non_rRNA_counts",
            "median"
        ),

        median_SC288_genes=(
            "sc288_non_rRNA_genes",
            "median"
        ),

        median_total_counts=(
            "total_non_rRNA_counts",
            "median"
        ),

        median_total_genes=(
            "total_non_rRNA_genes",
            "median"
        ),

        median_variant_C_counts=(
            "variant_C_counts",
            "median"
        ),

        median_variant_C_genes=(
            "variant_C_genes",
            "median"
        ),

        median_variant_C_of_SC288_fraction=(
            "variant_C_of_SC288_fraction",
            "median"
        ),

        median_complexity=(
            "log10GenesPerUMI_non_rRNA",
            "median"
        ),

        barcodes_with_2_or_more_target_genes=(
            "flag_at_least_2_target_genes",
            "sum"
        )
    )
    .reset_index()
)


# ============================================================
# 23. VALIDATION
# ============================================================

if len(matrix) != len(script109):

    raise ValueError(
        "Final matrix row count differs from script 109"
    )


if matrix[KEYS].duplicated().any():

    raise ValueError(
        "Duplicate sample/barcode pairs in final matrix"
    )


if matrix["variant_C_counts"].isna().any():

    raise ValueError(
        "Missing Variant C counts"
    )


if matrix["variant_C_genes"].isna().any():

    raise ValueError(
        "Missing Variant C gene counts"
    )


if (
    matrix["variant_C_counts"]
    >
    matrix["sc288_non_rRNA_counts"]
).any():

    raise ValueError(
        "Variant C counts exceed original SC288 counts"
    )


if (
    matrix["variant_C_counts"]
    >
    matrix["total_non_rRNA_counts"]
).any():

    raise ValueError(
        "Variant C counts exceed total non-rRNA counts"
    )


if (
    matrix["variant_C_genes"]
    >
    matrix["sc288_non_rRNA_genes"]
).any():

    raise ValueError(
        "Variant C genes exceed original SC288 gene count"
    )


if matrix["automatic_exclusion"].any():

    raise ValueError(
        "Unexpected automatic exclusion detected"
    )


validation_messages.extend([
    "",
    "SCRIPT 115 VALIDATION",
    "=====================",
    f"Script 109 rows: {len(script109)}",
    f"Script 112 rows: {len(script112)}",
    f"Script 113 rows: {len(script113)}",
    f"Script 114 rows: {len(script114)}",
    f"Full QC rows: {len(qc_all)}",
    f"Final matrix rows: {len(matrix)}",
    f"Final matrix columns: {len(matrix.columns)}",
    f"Unique candidate identifiers: {matrix[KEYS].drop_duplicates().shape[0]}",
    f"Automatic exclusions: {int(matrix['automatic_exclusion'].sum())}",
    "",
    "Variant C definitions:",
    "variant_C_counts = script 113 C_without_rDNA_and_noncoding_counts",
    "variant_C_genes = script 113 C_without_rDNA_and_noncoding_genes",
    "variant_C_of_SC288_fraction = Variant C counts / SC288 non-rRNA counts",
    "variant_C_of_total_fraction = Variant C counts / total non-rRNA counts",
    "",
    "QC definitions:",
    "nCount_non_rRNA = total non-rRNA counts",
    "nFeature_non_rRNA = total non-rRNA genes",
    "log10GenesPerUMI_non_rRNA = log10(genes) / log10(counts)",
    "",
    "Interpretation limitations:",
    "Mixed species signal is not proof of a doublet.",
    "BLAST similarity is not proof of read-level cross-mapping.",
    "rDNA annotation overlap is not proof of read origin.",
    "No automatic barcode exclusion was performed.",
    "",
    "Output files:",
    str(OUTPUT_MATRIX),
    str(OUTPUT_SAMPLE),
    str(OUTPUT_REVIEW),
])


# ============================================================
# 24. SAVE OUTPUTS
# ============================================================

matrix.sort_values(
    ["sample", "sc5314_fraction", "barcode"],
    ascending=[True, False, True],
    inplace=True
)

matrix.reset_index(
    drop=True,
    inplace=True
)


matrix.to_csv(
    OUTPUT_MATRIX,
    sep="\t",
    index=False
)


sample_summary.to_csv(
    OUTPUT_SAMPLE,
    sep="\t",
    index=False
)


review_summary.to_csv(
    OUTPUT_REVIEW,
    sep="\t",
    index=False
)


save_validation(
    validation_messages
)


# ============================================================
# 25. FINAL REPORT
# ============================================================

print("\nSCRIPT 115 COMPLETED")

print("\nFinal matrix:")
print(matrix.shape)

print("\nCandidates per sample:")
print(
    matrix.groupby("sample")["barcode"].count()
)

print("\nSC5314 fraction categories:")
print(
    matrix["SC5314_fraction_category"]
    .value_counts(dropna=False)
)

print("\nVariant C summary:")
print(
    matrix.groupby("sample")[
        [
            "variant_C_counts",
            "variant_C_genes",
            "variant_C_of_SC288_fraction",
            "variant_C_of_total_fraction"
        ]
    ].median()
)

print("\nAutomatic exclusions:")
print(
    int(matrix["automatic_exclusion"].sum())
)

print("\nOUTPUT FILES")

print(OUTPUT_MATRIX)
print(OUTPUT_SAMPLE)
print(OUTPUT_REVIEW)
print(OUTPUT_VALIDATION)
