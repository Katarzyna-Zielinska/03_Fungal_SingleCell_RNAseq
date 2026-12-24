from pathlib import Path
import pandas as pd
import numpy as np


# ============================================================
# SCRIPT 114
# Gene co-occurrence and barcode signal patterns
# ============================================================

ROOT = Path("results/GSE251966/exp2_species_QC")

BASE = (
    ROOT
    / "gene_level_audit/final_candidate_classification"
)

PROFILE = (
    BASE
    / "minor_species_gene_profile"
)

INPUT_EXPRESSION = (
    PROFILE
    / "remaining_SC288_signal_reassessment"
    / "SC288_expression_annotated.tsv"
)

INPUT_CANDIDATES = (
    BASE
    / "final_barcode_integrated_audit"
    / "exp2_integrated_barcode_audit.tsv"
)

INPUT_SCRIPT113 = (
    ROOT
    / "gene_level_audit/script113_cross_species_signal_audit"
    / "per_barcode_cross_species_signal.tsv"
)

OUT = (
    ROOT
    / "gene_level_audit/script114_gene_cooccurrence_audit"
)

OUT.mkdir(parents=True, exist_ok=True)


# ============================================================
# 1. Load data
# ============================================================

for path in [
    INPUT_EXPRESSION,
    INPUT_CANDIDATES,
    INPUT_SCRIPT113,
]:
    if not path.exists():
        raise FileNotFoundError(f"Missing input file: {path}")

expression = pd.read_csv(INPUT_EXPRESSION, sep="\t")
candidates = pd.read_csv(INPUT_CANDIDATES, sep="\t")
script113 = pd.read_csv(INPUT_SCRIPT113, sep="\t")

print("INPUT DATA")
print("Expression:", expression.shape)
print("Candidates:", candidates.shape)
print("Script 113:", script113.shape)


# ============================================================
# 2. Validate input data
# ============================================================

required_expression = {
    "sample",
    "barcode",
    "gene_id",
    "counts",
    "is_rDNA_overlap",
    "is_protein_coding",
    "is_non_protein_coding",
}

required_candidates = {
    "sample",
    "barcode",
    "sc288_non_rRNA_counts",
    "sc5314_non_rRNA_counts",
    "total_non_rRNA_counts",
    "sc5314_fraction",
}

if not required_expression.issubset(expression.columns):
    raise ValueError(
        "Missing expression columns: "
        f"{required_expression - set(expression.columns)}"
    )

if not required_candidates.issubset(candidates.columns):
    raise ValueError(
        "Missing candidate columns: "
        f"{required_candidates - set(candidates.columns)}"
    )

if candidates.duplicated(["sample", "barcode"]).any():
    raise ValueError("Duplicate candidate sample/barcode")

if expression.duplicated(
    ["sample", "barcode", "gene_id"]
).any():
    raise ValueError("Duplicate gene expression records")

if len(candidates) != 54:
    raise ValueError(
        f"Expected 54 candidates, found {len(candidates)}"
    )

for col in [
    "is_rDNA_overlap",
    "is_protein_coding",
    "is_non_protein_coding",
]:
    expression[col] = (
        expression[col]
        .astype(str)
        .str.lower()
        .map({"true": True, "false": False})
    )

    if expression[col].isna().any():
        raise ValueError(f"Invalid values in {col}")

expression["counts"] = pd.to_numeric(
    expression["counts"],
    errors="raise"
)

if (expression["counts"] < 0).any():
    raise ValueError("Negative expression counts")


# ============================================================
# 3. Define genes of interest
# ============================================================

target_genes = {
    "YLR272C": "YCS4",
    "YLR305C": "STT4",
    "YLR162W-A": "RRT15",
}

target_ids = list(target_genes)

expression["is_target_gene"] = (
    expression["gene_id"].isin(target_ids)
)

# Variant C: protein-coding genes outside rDNA overlap.
expression["is_variant_C"] = (
    (~expression["is_rDNA_overlap"])
    & expression["is_protein_coding"]
)

# Keep target gene annotations separate from biological interpretation.


# ============================================================
# 4. Create one row per barcode
# ============================================================

barcode_records = []

for (sample, barcode), group in expression.groupby(
    ["sample", "barcode"]
):

    variant_C = group[group["is_variant_C"]]

    record = {
        "sample": sample,
        "barcode": barcode,

        "all_SC288_counts": int(group["counts"].sum()),
        "all_SC288_genes": int(group["gene_id"].nunique()),

        "variant_C_counts": int(
            variant_C["counts"].sum()
        ),
        "variant_C_genes": int(
            variant_C["gene_id"].nunique()
        ),

        "rDNA_overlap_counts": int(
            group.loc[
                group["is_rDNA_overlap"], "counts"
            ].sum()
        ),

        "noncoding_non_rDNA_counts": int(
            group.loc[
                (~group["is_rDNA_overlap"])
                & group["is_non_protein_coding"],
                "counts"
            ].sum()
        ),
    }

    for gene_id, gene_name in target_genes.items():
        gene_rows = group[group["gene_id"] == gene_id]

        gene_counts = int(gene_rows["counts"].sum())

        record[f"{gene_id}_counts"] = gene_counts
        record[f"{gene_id}_detected"] = gene_counts > 0

    barcode_records.append(record)

per_barcode = pd.DataFrame(barcode_records)


# ============================================================
# 5. Add candidate-level QC information
# ============================================================

candidate_columns = [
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
    "signal_confidence",
]

candidate_columns = [
    col for col in candidate_columns
    if col in candidates.columns
]

per_barcode = per_barcode.merge(
    candidates[candidate_columns],
    on=["sample", "barcode"],
    how="left",
    validate="one_to_one",
)

if per_barcode["sc5314_fraction"].isna().any():
    raise ValueError("Missing candidate QC information")


# ============================================================
# 6. Calculate gene co-occurrence patterns
# ============================================================

detected_columns = [
    f"{gene_id}_detected"
    for gene_id in target_ids
]

per_barcode["number_of_target_genes"] = (
    per_barcode[detected_columns].sum(axis=1)
)

def target_pattern(row):
    detected = [
        gene_name
        for gene_id, gene_name in target_genes.items()
        if row[f"{gene_id}_detected"]
    ]

    return (
        "+".join(detected)
        if detected
        else "none"
    )

per_barcode["target_gene_pattern"] = per_barcode.apply(
    target_pattern,
    axis=1
)

per_barcode["target_gene_counts"] = (
    per_barcode[
        [f"{gene_id}_counts" for gene_id in target_ids]
    ].sum(axis=1)
)

per_barcode["other_variant_C_counts"] = (
    per_barcode["variant_C_counts"]
    - per_barcode["target_gene_counts"]
)

per_barcode["target_genes_fraction_of_variant_C"] = (
    per_barcode["target_gene_counts"]
    / per_barcode["variant_C_counts"].replace(0, np.nan)
)

per_barcode["other_genes_fraction_of_variant_C"] = (
    per_barcode["other_variant_C_counts"]
    / per_barcode["variant_C_counts"].replace(0, np.nan)
)


# ============================================================
# 7. Validate against script 113
# ============================================================

comparison = per_barcode.merge(
    script113[
        [
            "sample",
            "barcode",
            "variant_C_counts_recalculated",
            "variant_C_genes_recalculated",
        ]
    ],
    on=["sample", "barcode"],
    how="left",
    validate="one_to_one",
)

if comparison["variant_C_counts_recalculated"].isna().any():
    raise ValueError("Missing script 113 barcode records")

count_difference = (
    comparison["variant_C_counts"]
    - comparison["variant_C_counts_recalculated"]
)

gene_difference = (
    comparison["variant_C_genes"]
    - comparison["variant_C_genes_recalculated"]
)

if count_difference.abs().sum() != 0:
    raise ValueError("Variant C count mismatch with script 113")

if gene_difference.abs().sum() != 0:
    raise ValueError("Variant C gene mismatch with script 113")


# ============================================================
# 8. Pattern summary by sample
# ============================================================

pattern_summary = (
    per_barcode.groupby(
        ["sample", "target_gene_pattern"],
        dropna=False
    )
    .agg(
        barcode_count=("barcode", "nunique"),
        median_variant_C_counts=("variant_C_counts", "median"),
        median_variant_C_genes=("variant_C_genes", "median"),
        median_sc5314_fraction=("sc5314_fraction", "median"),
    )
    .reset_index()
)

pattern_summary["sample_candidate_count"] = (
    pattern_summary["sample"]
    .map({"exp2s1": 23, "exp2s2": 31})
)

pattern_summary["barcode_percent"] = (
    100
    * pattern_summary["barcode_count"]
    / pattern_summary["sample_candidate_count"]
)


# ============================================================
# 9. Pairwise co-occurrence
# ============================================================

pairs = [
    ("YLR272C", "YLR305C", "YCS4_STT4"),
    ("YLR272C", "YLR162W-A", "YCS4_RRT15"),
    ("YLR305C", "YLR162W-A", "STT4_RRT15"),
]

pair_records = []

for sample in ["exp2s1", "exp2s2"]:
    subset = per_barcode[
        per_barcode["sample"] == sample
    ]

    for gene_a, gene_b, pair_name in pairs:
        col_a = f"{gene_a}_detected"
        col_b = f"{gene_b}_detected"

        both = subset[col_a] & subset[col_b]
        only_a = subset[col_a] & (~subset[col_b])
        only_b = (~subset[col_a]) & subset[col_b]
        neither = (~subset[col_a]) & (~subset[col_b])

        pair_records.append({
            "sample": sample,
            "gene_pair": pair_name,
            "both_detected": int(both.sum()),
            "only_first_detected": int(only_a.sum()),
            "only_second_detected": int(only_b.sum()),
            "neither_detected": int(neither.sum()),
            "total_barcodes": len(subset),
        })

pair_summary = pd.DataFrame(pair_records)


# ============================================================
# 10. Sample-level summary
# ============================================================

sample_summary = (
    per_barcode.groupby("sample")
    .agg(
        candidate_barcodes=("barcode", "nunique"),
        median_SC288_counts=("sc288_non_rRNA_counts", "median"),
        median_SC288_genes=("sc288_non_rRNA_genes", "median"),
        median_SC5314_fraction=("sc5314_fraction", "median"),

        median_variant_C_counts=("variant_C_counts", "median"),
        median_variant_C_genes=("variant_C_genes", "median"),

        median_target_gene_count=("number_of_target_genes", "median"),

        barcodes_with_all_three_targets=(
            "number_of_target_genes",
            lambda x: int((x == 3).sum())
        ),

        barcodes_with_two_or_more_targets=(
            "number_of_target_genes",
            lambda x: int((x >= 2).sum())
        ),

        barcodes_with_at_least_five_variant_C_genes=(
            "variant_C_genes",
            lambda x: int((x >= 5).sum())
        ),

        barcodes_with_at_least_ten_variant_C_genes=(
            "variant_C_genes",
            lambda x: int((x >= 10).sum())
        ),
    )
    .reset_index()
)


# ============================================================
# 11. Save outputs
# ============================================================

per_barcode.to_csv(
    OUT / "barcode_gene_cooccurrence.tsv",
    sep="\t",
    index=False
)

pattern_summary.to_csv(
    OUT / "target_gene_pattern_summary.tsv",
    sep="\t",
    index=False
)

pair_summary.to_csv(
    OUT / "pairwise_gene_cooccurrence.tsv",
    sep="\t",
    index=False
)

sample_summary.to_csv(
    OUT / "sample_cooccurrence_summary.tsv",
    sep="\t",
    index=False
)


# ============================================================
# 12. Validation report
# ============================================================

validation = [
    "SCRIPT 114 - GENE CO-OCCURRENCE AUDIT",
    "=" * 65,
    f"Expression records: {len(expression)}",
    f"Candidate barcodes: {len(per_barcode)}",
    f"Unique samples: {per_barcode['sample'].nunique()}",
    "",
    "VARIANT C VALIDATION",
    f"Count differences vs script 113: {count_difference.abs().sum()}",
    f"Gene differences vs script 113: {gene_difference.abs().sum()}",
    "",
    "TARGET GENES",
    "YLR272C = YCS4",
    "YLR305C = STT4",
    "YLR162W-A = RRT15",
    "",
    "INTERPRETATION LIMITATIONS",
    "Gene co-occurrence does not establish biological doublets.",
    "Mixed-species signal may have multiple technical or biological causes.",
    "No barcode was excluded by this script.",
    "",
    "SCRIPT 114 COMPLETED SUCCESSFULLY",
]

(OUT / "script114_validation.txt").write_text(
    "\n".join(validation) + "\n"
)

print("\nSCRIPT 114 COMPLETED")
print("Output directory:", OUT)

print("\nPATTERN SUMMARY:")
print(pattern_summary.to_string(index=False))

print("\nPAIRWISE CO-OCCURRENCE:")
print(pair_summary.to_string(index=False))

print("\nSAMPLE SUMMARY:")
print(sample_summary.to_string(index=False))

print("\nVALIDATION:")
print("\n".join(validation))
