
from pathlib import Path
import pandas as pd
import numpy as np


# ============================================================
# SCRIPT 114
# Single-barcode co-occurrence audit of three SC288 genes
# YLR272C (YCS4), YLR162W-A (RRT15), YLR305C (STT4)
# ============================================================

ROOT = Path("results/GSE251966/exp2_species_QC")

BASE = (
    ROOT
    / "gene_level_audit/final_candidate_classification"
)

PROFILE = BASE / "minor_species_gene_profile"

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
    / "gene_level_audit/script114_single_barcode_cooccurrence"
)

OUT.mkdir(parents=True, exist_ok=True)


# ============================================================
# 1. Gene definitions
# ============================================================

TARGET_GENES = {
    "YLR272C": "YCS4",
    "YLR162W-A": "RRT15",
    "YLR305C": "STT4",
}

TARGET_IDS = list(TARGET_GENES.keys())


# ============================================================
# 2. Load input files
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
# 3. Validate inputs
# ============================================================

required_expression = {
    "sample", "barcode", "gene_id", "counts",
    "is_rDNA_overlap", "is_protein_coding",
}

required_candidates = {
    "sample", "barcode",
    "sc288_non_rRNA_counts",
    "sc5314_fraction",
    "signal_confidence",
    "C_without_rDNA_and_noncoding_counts",
    "C_without_rDNA_and_noncoding_genes",
}

required_script113 = {
    "sample", "barcode",
    "variant_C_counts_recalculated",
    "variant_C_genes_recalculated",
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

if not required_script113.issubset(script113.columns):
    raise ValueError(
        "Missing script113 columns: "
        f"{required_script113 - set(script113.columns)}"
    )

for df, name in [
    (candidates, "candidates"),
    (script113, "script113"),
]:
    if df.duplicated(["sample", "barcode"]).any():
        raise ValueError(f"Duplicate sample/barcode in {name}")

if expression.duplicated(
    ["sample", "barcode", "gene_id"]
).any():
    raise ValueError("Duplicate expression records")

if len(candidates) != 54:
    raise ValueError(
        f"Expected 54 candidates, found {len(candidates)}"
    )


# ============================================================
# 4. Normalize annotation fields
# ============================================================

for col in ["is_rDNA_overlap", "is_protein_coding"]:
    expression[col] = (
        expression[col]
        .astype(str)
        .str.lower()
        .map({"true": True, "false": False})
    )

    if expression[col].isna().any():
        raise ValueError(f"Invalid boolean values in {col}")

expression["counts"] = pd.to_numeric(
    expression["counts"], errors="raise"
)

if (expression["counts"] < 0).any():
    raise ValueError("Negative expression counts")


# ============================================================
# 5. Reconstruct variant C
# ============================================================

variant_C = expression[
    (~expression["is_rDNA_overlap"])
    & expression["is_protein_coding"]
].copy()

if not set(variant_C["sample"]).issubset({"exp2s1", "exp2s2"}):
    raise ValueError("Unexpected sample in variant C")

# All three target genes should belong to variant C.
for gene_id in TARGET_IDS:
    if gene_id not in set(variant_C["gene_id"]):
        raise ValueError(
            f"Target gene {gene_id} missing from variant C"
        )


# ============================================================
# 6. Aggregate gene counts per barcode
# ============================================================

gene_counts = (
    variant_C.pivot_table(
        index=["sample", "barcode"],
        columns="gene_id",
        values="counts",
        aggfunc="sum",
        fill_value=0,
    )
    .reset_index()
)

for gene_id in TARGET_IDS:
    if gene_id not in gene_counts.columns:
        gene_counts[gene_id] = 0

gene_counts = gene_counts[
    ["sample", "barcode"] + TARGET_IDS
]

gene_counts = gene_counts.rename(
    columns={
        "YLR272C": "YCS4_YLR272C_counts",
        "YLR162W-A": "RRT15_YLR162W_A_counts",
        "YLR305C": "STT4_YLR305C_counts",
    }
)


# ============================================================
# 7. Aggregate total variant C per barcode
# ============================================================

variant_summary = (
    variant_C.groupby(["sample", "barcode"])
    .agg(
        variant_C_counts=("counts", "sum"),
        variant_C_genes=("gene_id", "nunique"),
    )
    .reset_index()
)

target_counts = [
    "YCS4_YLR272C_counts",
    "RRT15_YLR162W_A_counts",
    "STT4_YLR305C_counts",
]

target_gene_columns = {
    "YCS4_YLR272C_counts": "YCS4_detected",
    "RRT15_YLR162W_A_counts": "RRT15_detected",
    "STT4_YLR305C_counts": "STT4_detected",
}


# ============================================================
# 8. Construct complete 54-barcode table
# ============================================================

result = candidates.merge(
    variant_summary,
    on=["sample", "barcode"],
    how="left",
    validate="one_to_one",
)

result = result.merge(
    gene_counts,
    on=["sample", "barcode"],
    how="left",
    validate="one_to_one",
)

result = result.merge(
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

numeric_columns = [
    "variant_C_counts",
    "variant_C_genes",
    *target_counts,
]

result[numeric_columns] = (
    result[numeric_columns].fillna(0).astype(int)
)


# ============================================================
# 9. Calculate other genes and co-occurrence patterns
# ============================================================

result["three_target_gene_counts"] = (
    result[target_counts].sum(axis=1)
)

result["other_variant_C_counts"] = (
    result["variant_C_counts"]
    - result["three_target_gene_counts"]
)

result["three_target_genes_detected"] = (
    result[target_counts].gt(0).sum(axis=1)
)

result["other_variant_C_genes"] = (
    result["variant_C_genes"]
    - result["three_target_genes_detected"]
)

for count_col, flag_col in target_gene_columns.items():
    result[flag_col] = result[count_col] > 0

result["YCS4_RRT15_STT4_pattern"] = result.apply(
    lambda row: "+".join(
        short_name
        for short_name, flag in [
            ("YCS4", row["YCS4_detected"]),
            ("RRT15", row["RRT15_detected"]),
            ("STT4", row["STT4_detected"]),
        ]
        if flag
    ) or "none",
    axis=1,
)

result["all_three_detected"] = (
    result["three_target_genes_detected"] == 3
)

result["none_of_three_detected"] = (
    result["three_target_genes_detected"] == 0
)


# ============================================================
# 10. Calculate signal proportions
# ============================================================

result["three_target_fraction_of_variant_C"] = np.where(
    result["variant_C_counts"] > 0,
    result["three_target_gene_counts"]
    / result["variant_C_counts"],
    np.nan,
)

result["other_genes_fraction_of_variant_C"] = np.where(
    result["variant_C_counts"] > 0,
    result["other_variant_C_counts"]
    / result["variant_C_counts"],
    np.nan,
)

result["YCS4_fraction_of_variant_C"] = np.where(
    result["variant_C_counts"] > 0,
    result["YCS4_YLR272C_counts"]
    / result["variant_C_counts"],
    np.nan,
)


# ============================================================
# 11. Validate against script 113 and script 102
# ============================================================

result["script113_count_difference"] = (
    result["variant_C_counts"]
    - result["variant_C_counts_recalculated"]
)

result["script113_gene_difference"] = (
    result["variant_C_genes"]
    - result["variant_C_genes_recalculated"]
)

result["script102_count_difference"] = (
    result["variant_C_counts"]
    - result["C_without_rDNA_and_noncoding_counts"]
)

result["script102_gene_difference"] = (
    result["variant_C_genes"]
    - result["C_without_rDNA_and_noncoding_genes"]
)

validation_columns = [
    "script113_count_difference",
    "script113_gene_difference",
    "script102_count_difference",
    "script102_gene_difference",
]

if result[validation_columns].abs().to_numpy().sum() != 0:
    raise ValueError(
        "Variant C validation failed against scripts 102/113"
    )

if len(result) != 54:
    raise ValueError("Final table does not contain 54 barcodes")


# ============================================================
# 12. Co-occurrence summary
# ============================================================

cooccurrence = (
    result.groupby(
        ["sample", "YCS4_RRT15_STT4_pattern"],
        dropna=False,
    )
    .agg(
        barcode_count=("barcode", "nunique"),
        median_variant_C_counts=("variant_C_counts", "median"),
        median_variant_C_genes=("variant_C_genes", "median"),
        median_three_target_counts=(
            "three_target_gene_counts", "median"
        ),
        median_other_gene_counts=(
            "other_variant_C_counts", "median"
        ),
    )
    .reset_index()
)


# ============================================================
# 13. Sample-level summary
# ============================================================

sample_summary = (
    result.groupby("sample")
    .agg(
        candidate_barcodes=("barcode", "nunique"),
        barcodes_with_all_three=("all_three_detected", "sum"),
        barcodes_with_none=("none_of_three_detected", "sum"),
        median_variant_C_counts=("variant_C_counts", "median"),
        median_variant_C_genes=("variant_C_genes", "median"),
        median_three_target_counts=(
            "three_target_gene_counts", "median"
        ),
        median_other_variant_C_counts=(
            "other_variant_C_counts", "median"
        ),
        median_three_target_fraction=(
            "three_target_fraction_of_variant_C", "median"
        ),
    )
    .reset_index()
)


# ============================================================
# 14. Gene-level co-occurrence matrix
# ============================================================

flags = [
    "YCS4_detected",
    "RRT15_detected",
    "STT4_detected",
]

cooccurrence_matrix = pd.DataFrame(
    index=flags,
    columns=flags,
    dtype=int,
)

for gene_a in flags:
    for gene_b in flags:
        cooccurrence_matrix.loc[gene_a, gene_b] = int(
            (result[gene_a] & result[gene_b]).sum()
        )

cooccurrence_matrix.index.name = "gene"


# ============================================================
# 15. Save outputs
# ============================================================

result.to_csv(
    OUT / "per_barcode_three_gene_cooccurrence.tsv",
    sep="\t",
    index=False,
)

cooccurrence.to_csv(
    OUT / "three_gene_pattern_summary.tsv",
    sep="\t",
    index=False,
)

sample_summary.to_csv(
    OUT / "sample_three_gene_summary.tsv",
    sep="\t",
    index=False,
)

cooccurrence_matrix.to_csv(
    OUT / "three_gene_cooccurrence_matrix.tsv",
    sep="\t",
)


# ============================================================
# 16. Validation report
# ============================================================

validation = [
    "SCRIPT 114 - SINGLE BARCODE THREE-GENE CO-OCCURRENCE AUDIT",
    "=" * 70,
    f"Candidate barcodes: {len(result)}",
    f"Variant C expression records: {len(variant_C)}",
    f"Variant C unique genes: {variant_C['gene_id'].nunique()}",
    "",
    "VALIDATION",
    f"Script 113 count differences: "
    f"{result['script113_count_difference'].abs().sum()}",
    f"Script 113 gene differences: "
    f"{result['script113_gene_difference'].abs().sum()}",
    f"Script 102 count differences: "
    f"{result['script102_count_difference'].abs().sum()}",
    f"Script 102 gene differences: "
    f"{result['script102_gene_difference'].abs().sum()}",
    "",
    "TARGET GENES",
    "YLR272C = YCS4",
    "YLR162W-A = RRT15",
    "YLR305C = STT4",
    "",
    "LIMITATIONS",
    "Gene co-occurrence does not establish biological doublets.",
    "Gene co-occurrence does not establish read cross-mapping.",
    "BLAST similarity is not barcode-level read evidence.",
    "",
    "SCRIPT 114 COMPLETED SUCCESSFULLY",
]

(OUT / "script114_validation.txt").write_text(
    "\n".join(validation) + "\n"
)

print("\nSCRIPT 114 COMPLETED")
print("Output directory:", OUT)

print("\nSAMPLE SUMMARY")
print(sample_summary.to_string(index=False))

print("\nCO-OCCURRENCE PATTERNS")
print(cooccurrence.to_string(index=False))

print("\nCO-OCCURRENCE MATRIX")
print(cooccurrence_matrix.to_string())

print("\nVALIDATION")
print("\n".join(validation))
