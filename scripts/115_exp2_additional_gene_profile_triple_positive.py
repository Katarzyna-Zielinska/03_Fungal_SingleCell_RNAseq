
from pathlib import Path
import pandas as pd


# ============================================================
# SCRIPT 115
# Additional gene profile in triple-positive barcodes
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

INPUT_SCRIPT114 = (
    ROOT
    / "gene_level_audit/script114_single_barcode_cooccurrence"
    / "per_barcode_three_gene_cooccurrence.tsv"
)

OUT = (
    ROOT
    / "gene_level_audit/script115_triple_positive_additional_genes"
)

OUT.mkdir(parents=True, exist_ok=True)


# ============================================================
# 1. Target genes
# ============================================================

TARGET_GENES = {
    "YLR272C": "YCS4",
    "YLR162W-A": "RRT15",
    "YLR305C": "STT4",
}


# ============================================================
# 2. Load data
# ============================================================

for path in [INPUT_EXPRESSION, INPUT_SCRIPT114]:
    if not path.exists():
        raise FileNotFoundError(f"Missing input file: {path}")

expression = pd.read_csv(INPUT_EXPRESSION, sep="\t")
script114 = pd.read_csv(INPUT_SCRIPT114, sep="\t")

print("INPUT DATA")
print("Expression:", expression.shape)
print("Script 114:", script114.shape)


# ============================================================
# 3. Validate input columns
# ============================================================

required_expression = {
    "sample", "barcode", "gene_id", "counts",
    "gene_name", "gene_biotype", "chromosome",
    "is_rDNA_overlap", "is_protein_coding",
    "is_non_protein_coding",
}

required_script114 = {
    "sample", "barcode",
    "all_three_detected",
    "variant_C_counts",
    "variant_C_genes",
    "other_variant_C_counts",
    "other_variant_C_genes",
}

if not required_expression.issubset(expression.columns):
    raise ValueError(
        "Missing expression columns: "
        f"{required_expression - set(expression.columns)}"
    )

if not required_script114.issubset(script114.columns):
    raise ValueError(
        "Missing script114 columns: "
        f"{required_script114 - set(script114.columns)}"
    )

if script114.duplicated(["sample", "barcode"]).any():
    raise ValueError("Duplicate sample/barcode in script114")

if expression.duplicated(
    ["sample", "barcode", "gene_id"]
).any():
    raise ValueError("Duplicate expression records")

if expression["counts"].isna().any():
    raise ValueError("Missing expression counts")

if (expression["counts"] < 0).any():
    raise ValueError("Negative expression counts")


# ============================================================
# 4. Normalize annotation columns
# ============================================================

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
        raise ValueError(f"Invalid boolean values in {col}")

expression["counts"] = pd.to_numeric(
    expression["counts"], errors="raise"
)


# ============================================================
# 5. Select triple-positive barcodes
# ============================================================

triple = script114[
    script114["all_three_detected"].astype(bool)
].copy()

if len(triple) != 15:
    raise ValueError(
        f"Expected 15 triple-positive barcodes, found {len(triple)}"
    )

triple_keys = triple[["sample", "barcode"]].copy()

if triple_keys.duplicated().any():
    raise ValueError("Duplicate triple-positive barcode")

print("\nTRIPLE-POSITIVE BARCODES")
print(
    triple.groupby("sample")["barcode"]
    .nunique()
    .to_string()
)


# ============================================================
# 6. Select expression records for these barcodes
# ============================================================

selected = expression.merge(
    triple_keys,
    on=["sample", "barcode"],
    how="inner",
    validate="many_to_one",
)

if selected.empty:
    raise ValueError("No expression records found for selected barcodes")

# Exclude YCS4, RRT15 and STT4 from additional-gene analysis.
additional = selected[
    ~selected["gene_id"].isin(TARGET_GENES)
].copy()

if additional["gene_id"].isin(TARGET_GENES).any():
    raise ValueError("Target genes were not fully excluded")


# ============================================================
# 7. Define annotation categories
# ============================================================

additional["gene_category"] = "other_annotated"

additional.loc[
    additional["is_rDNA_overlap"],
    "gene_category",
] = "rDNA_overlap"

additional.loc[
    (~additional["is_rDNA_overlap"])
    & additional["is_non_protein_coding"],
    "gene_category",
] = "noncoding_non_rDNA"

additional.loc[
    (~additional["is_rDNA_overlap"])
    & additional["is_protein_coding"],
    "gene_category",
] = "protein_coding_non_rDNA"


# ============================================================
# 8. Per-barcode additional gene summary
# ============================================================

barcode_records = []

for (sample, barcode), group in additional.groupby(
    ["sample", "barcode"]
):
    rDNA = group[group["is_rDNA_overlap"]]

    noncoding = group[
        (~group["is_rDNA_overlap"])
        & group["is_non_protein_coding"]
    ]

    protein_coding = group[
        (~group["is_rDNA_overlap"])
        & group["is_protein_coding"]
    ]

    barcode_records.append({
        "sample": sample,
        "barcode": barcode,

        "additional_expression_records": len(group),
        "additional_total_counts": int(group["counts"].sum()),
        "additional_unique_genes": group["gene_id"].nunique(),

        "additional_rDNA_overlap_counts": int(
            rDNA["counts"].sum()
        ),
        "additional_rDNA_overlap_genes": rDNA["gene_id"].nunique(),

        "additional_noncoding_counts": int(
            noncoding["counts"].sum()
        ),
        "additional_noncoding_genes": noncoding["gene_id"].nunique(),

        "additional_protein_coding_counts": int(
            protein_coding["counts"].sum()
        ),
        "additional_protein_coding_genes": (
            protein_coding["gene_id"].nunique()
        ),
    })

barcode_summary = pd.DataFrame(barcode_records)

# Preserve all 15 barcodes, including those without additional records.
barcode_summary = triple[
    ["sample", "barcode", "signal_confidence",
     "sc5314_fraction", "variant_C_counts",
     "variant_C_genes", "other_variant_C_counts",
     "other_variant_C_genes"]
].merge(
    barcode_summary,
    on=["sample", "barcode"],
    how="left",
    validate="one_to_one",
)

count_columns = [
    "additional_expression_records",
    "additional_total_counts",
    "additional_unique_genes",
    "additional_rDNA_overlap_counts",
    "additional_rDNA_overlap_genes",
    "additional_noncoding_counts",
    "additional_noncoding_genes",
    "additional_protein_coding_counts",
    "additional_protein_coding_genes",
]

barcode_summary[count_columns] = (
    barcode_summary[count_columns]
    .fillna(0)
    .astype(int)
)


# ============================================================
# 9. Validate additional variant C against script114
# ============================================================

additional_variant_C = additional[
    (~additional["is_rDNA_overlap"])
    & additional["is_protein_coding"]
]

additional_variant_C_summary = (
    additional_variant_C.groupby(["sample", "barcode"])
    .agg(
        recalculated_other_variant_C_counts=("counts", "sum"),
        recalculated_other_variant_C_genes=("gene_id", "nunique"),
    )
    .reset_index()
)

barcode_summary = barcode_summary.merge(
    additional_variant_C_summary,
    on=["sample", "barcode"],
    how="left",
    validate="one_to_one",
)

barcode_summary[
    [
        "recalculated_other_variant_C_counts",
        "recalculated_other_variant_C_genes",
    ]
] = barcode_summary[
    [
        "recalculated_other_variant_C_counts",
        "recalculated_other_variant_C_genes",
    ]
].fillna(0).astype(int)

barcode_summary["variant_C_count_difference"] = (
    barcode_summary["recalculated_other_variant_C_counts"]
    - barcode_summary["other_variant_C_counts"]
)

barcode_summary["variant_C_gene_difference"] = (
    barcode_summary["recalculated_other_variant_C_genes"]
    - barcode_summary["other_variant_C_genes"]
)

if barcode_summary[
    ["variant_C_count_difference", "variant_C_gene_difference"]
].abs().to_numpy().sum() != 0:
    raise ValueError(
        "Additional variant C does not match script114"
    )


# ============================================================
# 10. Gene summary combined
# ============================================================

gene_combined = (
    additional.groupby(
        [
            "gene_id", "gene_name", "gene_biotype",
            "chromosome", "gene_category",
            "is_rDNA_overlap", "is_protein_coding",
        ],
        dropna=False,
    )
    .agg(
        total_counts=("counts", "sum"),
        barcode_detections=("barcode", "nunique"),
        samples_detected=("sample", "nunique"),
    )
    .reset_index()
)

gene_combined["triple_positive_barcode_count"] = 15

gene_combined["detection_percent"] = (
    100 * gene_combined["barcode_detections"] / 15
)


# ============================================================
# 11. Gene summary by sample
# ============================================================

gene_by_sample = (
    additional.groupby(
        [
            "sample", "gene_id", "gene_name",
            "gene_biotype", "chromosome",
            "gene_category", "is_rDNA_overlap",
            "is_protein_coding",
        ],
        dropna=False,
    )
    .agg(
        total_counts=("counts", "sum"),
        barcode_detections=("barcode", "nunique"),
    )
    .reset_index()
)

gene_by_sample["triple_positive_barcode_count"] = (
    gene_by_sample["sample"].map({
        "exp2s1": 5,
        "exp2s2": 10,
    })
)

gene_by_sample["detection_percent"] = (
    100
    * gene_by_sample["barcode_detections"]
    / gene_by_sample["triple_positive_barcode_count"]
)


# ============================================================
# 12. Category summary
# ============================================================

category_summary = (
    additional.groupby(["sample", "gene_category"])
    .agg(
        total_counts=("counts", "sum"),
        genes_detected=("gene_id", "nunique"),
        barcode_detections=("barcode", "nunique"),
    )
    .reset_index()
)


# ============================================================
# 13. Shared genes between samples
# ============================================================

sample_sets = {}

for sample in ["exp2s1", "exp2s2"]:
    sample_sets[sample] = set(
        additional.loc[
            additional["sample"] == sample,
            "gene_id",
        ]
    )

shared_genes = sample_sets["exp2s1"] & sample_sets["exp2s2"]

shared_summary = gene_combined[
    gene_combined["gene_id"].isin(shared_genes)
].copy()

shared_summary["detected_in_both_samples"] = True


# ============================================================
# 14. Save outputs
# ============================================================

barcode_summary.to_csv(
    OUT / "triple_positive_barcode_additional_signal.tsv",
    sep="\t", index=False,
)

gene_combined.to_csv(
    OUT / "additional_gene_summary_combined.tsv",
    sep="\t", index=False,
)

gene_by_sample.to_csv(
    OUT / "additional_gene_summary_by_sample.tsv",
    sep="\t", index=False,
)

category_summary.to_csv(
    OUT / "additional_gene_category_summary.tsv",
    sep="\t", index=False,
)

shared_summary.to_csv(
    OUT / "additional_genes_shared_between_samples.tsv",
    sep="\t", index=False,
)


# ============================================================
# 15. Validation report
# ============================================================

validation = [
    "SCRIPT 115 - ADDITIONAL GENE PROFILE IN TRIPLE-POSITIVE BARCODE",
    "=" * 70,
    f"Triple-positive barcodes: {len(triple)}",
    f"Expression records in selected barcodes: {len(selected)}",
    f"Additional expression records: {len(additional)}",
    f"Additional unique genes: {additional['gene_id'].nunique()}",
    f"Genes shared between samples: {len(shared_genes)}",
    "",
    "TRIPLE-POSITIVE BARCODE BY SAMPLE",
    f"exp2s1: {int((triple['sample'] == 'exp2s1').sum())}",
    f"exp2s2: {int((triple['sample'] == 'exp2s2').sum())}",
    "",
    "VARIANT C VALIDATION",
    f"Count differences: "
    f"{barcode_summary['variant_C_count_difference'].abs().sum()}",
    f"Gene differences: "
    f"{barcode_summary['variant_C_gene_difference'].abs().sum()}",
    "",
    "TARGET GENES EXCLUDED FROM ADDITIONAL PROFILE",
    "YLR272C = YCS4",
    "YLR162W-A = RRT15",
    "YLR305C = STT4",
    "",
    "LIMITATIONS",
    "Gene detection does not prove biological doublets.",
    "Additional gene profiles do not prove cross-mapping.",
    "Low-count detections require cautious interpretation.",
    "",
    "SCRIPT 115 COMPLETED SUCCESSFULLY",
]

(OUT / "script115_validation.txt").write_text(
    "\n".join(validation) + "\n"
)

print("\nSCRIPT 115 COMPLETED")
print("Output directory:", OUT)

print("\nBARCODE SUMMARY")
print(
    barcode_summary[
        [
            "sample", "barcode",
            "additional_total_counts",
            "additional_unique_genes",
            "additional_protein_coding_counts",
            "additional_protein_coding_genes",
        ]
    ].to_string(index=False)
)

print("\nTOP ADDITIONAL GENES")
print(
    gene_combined.sort_values(
        ["total_counts", "barcode_detections"],
        ascending=False,
    ).head(25).to_string(index=False)
)

print("\nCATEGORY SUMMARY")
print(category_summary.to_string(index=False))

print("\nSHARED GENES BETWEEN SAMPLES:", len(shared_genes))

print("\nVALIDATION")
print("\n".join(validation))
