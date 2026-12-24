from pathlib import Path
import pandas as pd
import numpy as np

# ============================================================
# SCRIPT 113
# Gene-level cross-species signal audit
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

INPUT_GENES = (
    PROFILE
    / "remaining_SC288_signal_reassessment"
    / "SC288_gene_level_classification.tsv"
)

INPUT_CANDIDATES = (
    BASE
    / "final_barcode_integrated_audit"
    / "exp2_integrated_barcode_audit.tsv"
)

INPUT_BLAST = (
    ROOT
    / "gene_level_audit/blast_cross_species"
    / "cross_species_blast_final_summary.tsv"
)

OUT = ROOT / "gene_level_audit" / "script113_cross_species_signal_audit"
OUT.mkdir(parents=True, exist_ok=True)

# ============================================================
# 1. Load input files
# ============================================================

for path in [
    INPUT_EXPRESSION,
    INPUT_GENES,
    INPUT_CANDIDATES,
    INPUT_BLAST,
]:
    if not path.exists():
        raise FileNotFoundError(f"Missing input file: {path}")

expression = pd.read_csv(INPUT_EXPRESSION, sep="\t")
genes = pd.read_csv(INPUT_GENES, sep="\t")
candidates = pd.read_csv(INPUT_CANDIDATES, sep="\t")
blast = pd.read_csv(INPUT_BLAST, sep="\t")

print("INPUT DATA")
print("Expression:", expression.shape)
print("Gene classification:", genes.shape)
print("Candidates:", candidates.shape)
print("BLAST:", blast.shape)

# ============================================================
# 2. Validate input structure
# ============================================================

required_expression = {
    "sample", "barcode", "gene_id", "counts",
    "gene_name", "gene_biotype",
    "is_rDNA_overlap", "is_protein_coding",
    "is_non_protein_coding",
}

required_candidates = {
    "sample", "barcode",
    "sc288_non_rRNA_counts",
    "sc5314_non_rRNA_counts",
    "total_non_rRNA_counts",
    "C_without_rDNA_and_noncoding_counts",
    "C_without_rDNA_and_noncoding_genes",
}

if not required_expression.issubset(expression.columns):
    raise ValueError(
        f"Missing expression columns: "
        f"{required_expression - set(expression.columns)}"
    )

if not required_candidates.issubset(candidates.columns):
    raise ValueError(
        f"Missing candidate columns: "
        f"{required_candidates - set(candidates.columns)}"
    )

if candidates.duplicated(["sample", "barcode"]).any():
    raise ValueError("Duplicate sample/barcode in candidate table")

if expression.duplicated(
    ["sample", "barcode", "gene_id"]
).any():
    raise ValueError("Duplicate sample/barcode/gene expression records")

if expression["counts"].isna().any():
    raise ValueError("Missing expression counts")

if (expression["counts"] < 0).any():
    raise ValueError("Negative expression counts")

if set(expression["sample"]) != {"exp2s1", "exp2s2"}:
    raise ValueError("Unexpected sample names")

# ============================================================
# 3. Normalize annotation columns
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

# BLAST evidence is gene-level, not barcode-level read evidence.
partial_similarity_genes = {
    "YLR272C": "partial_BLAST_similarity_to_SC5314_W5Q_02167",
    "YLR305C": "partial_BLAST_similarity_to_SC5314_W5Q_06158",
}

no_convincing_similarity_genes = {
    "YLR162W-A": "no_convincing_BLAST_similarity",
}

expression["blast_category"] = "no_target_gene_BLAST_result"

expression.loc[
    expression["gene_id"].isin(partial_similarity_genes),
    "blast_category",
] = "partial_BLAST_similarity"

expression.loc[
    expression["gene_id"].isin(no_convincing_similarity_genes),
    "blast_category",
] = "no_convincing_BLAST_similarity"

# ============================================================
# 4. Define analytical gene categories
# ============================================================

expression["category"] = "other_annotated_signal"

expression.loc[
    expression["is_rDNA_overlap"],
    "category",
] = "rDNA_overlap"

expression.loc[
    (~expression["is_rDNA_overlap"])
    & expression["is_non_protein_coding"],
    "category",
] = "noncoding_non_rDNA"

expression.loc[
    (~expression["is_rDNA_overlap"])
    & expression["is_protein_coding"],
    "category",
] = "protein_coding_non_rDNA"

# Partial BLAST similarity is an additional annotation.
# It does not override the rDNA or protein-coding categories.

# ============================================================
# 5. Per-barcode gene-level signal summary
# ============================================================

records = []

for (sample, barcode), group in expression.groupby(
    ["sample", "barcode"]
):
    total_counts = int(group["counts"].sum())

    rDNA = group[group["is_rDNA_overlap"]]

    noncoding = group[
        (~group["is_rDNA_overlap"])
        & group["is_non_protein_coding"]
    ]

    variant_C = group[
        (~group["is_rDNA_overlap"])
        & group["is_protein_coding"]
    ]

    partial_blast = group[
        group["gene_id"].isin(partial_similarity_genes)
    ]

    rrt15 = group[
        group["gene_id"].isin(no_convincing_similarity_genes)
    ]

    other_variant_C = variant_C[
        ~variant_C["gene_id"].isin(
            set(partial_similarity_genes)
            | set(no_convincing_similarity_genes)
        )
    ]

    sc288_counts = int(
        candidates.loc[
            (candidates["sample"] == sample)
            & (candidates["barcode"] == barcode),
            "sc288_non_rRNA_counts",
        ].iloc[0]
    )

    records.append({
        "sample": sample,
        "barcode": barcode,

        "expression_records": len(group),
        "all_SC288_expression_counts": total_counts,
        "all_SC288_genes_detected": group["gene_id"].nunique(),

        "rDNA_overlap_counts": int(rDNA["counts"].sum()),
        "rDNA_overlap_genes": rDNA["gene_id"].nunique(),

        "noncoding_non_rDNA_counts": int(
            noncoding["counts"].sum()
        ),
        "noncoding_non_rDNA_genes": noncoding["gene_id"].nunique(),

        "variant_C_counts_recalculated": int(
            variant_C["counts"].sum()
        ),
        "variant_C_genes_recalculated": variant_C["gene_id"].nunique(),

        "partial_BLAST_gene_counts": int(
            partial_blast["counts"].sum()
        ),
        "partial_BLAST_genes_detected": partial_blast[
            "gene_id"
        ].nunique(),

        "YLR272C_counts": int(
            group.loc[group["gene_id"] == "YLR272C", "counts"].sum()
        ),
        "YLR305C_counts": int(
            group.loc[group["gene_id"] == "YLR305C", "counts"].sum()
        ),
        "YLR162W_A_counts": int(
            group.loc[group["gene_id"] == "YLR162W-A", "counts"].sum()
        ),

        "other_variant_C_counts": int(
            other_variant_C["counts"].sum()
        ),
        "other_variant_C_genes": other_variant_C["gene_id"].nunique(),

        "SC288_original_non_rRNA_counts": sc288_counts,

        # Correct denominator: SC288 counts, not total counts
        "variant_C_of_SC288_fraction": (
            int(variant_C["counts"].sum()) / sc288_counts
            if sc288_counts > 0 else np.nan
        ),

        # Separate quantity: contribution to all non-rRNA counts
        "variant_C_of_total_fraction": (
            int(variant_C["counts"].sum())
            / int(
                candidates.loc[
                    (candidates["sample"] == sample)
                    & (candidates["barcode"] == barcode),
                    "total_non_rRNA_counts",
                ].iloc[0]
            )
        ),
    })

per_barcode = pd.DataFrame(records)

# ============================================================
# 6. Validate variant C against previous audit
# ============================================================

merged = per_barcode.merge(
    candidates[
        [
            "sample",
            "barcode",
            "C_without_rDNA_and_noncoding_counts",
            "C_without_rDNA_and_noncoding_genes",
        ]
    ],
    on=["sample", "barcode"],
    how="left",
    validate="one_to_one",
)

merged["variant_C_count_difference"] = (
    merged["variant_C_counts_recalculated"]
    - merged["C_without_rDNA_and_noncoding_counts"]
)

merged["variant_C_gene_difference"] = (
    merged["variant_C_genes_recalculated"]
    - merged["C_without_rDNA_and_noncoding_genes"]
)

if merged[
    ["variant_C_count_difference", "variant_C_gene_difference"]
].abs().to_numpy().sum() != 0:
    raise ValueError(
        "Variant C does not match the previous script102 audit"
    )

if len(merged) != 54:
    raise ValueError(
        f"Expected 54 candidate barcodes, found {len(merged)}"
    )

# ============================================================
# 7. Gene-level summary by sample
# ============================================================

gene_sample = (
    expression.groupby(
        ["sample", "gene_id", "gene_name", "gene_biotype",
         "category", "is_rDNA_overlap", "is_protein_coding",
         "blast_category"],
        dropna=False,
    )
    .agg(
        total_counts=("counts", "sum"),
        barcode_detections=("barcode", "nunique"),
    )
    .reset_index()
)

gene_sample["candidate_barcode_count"] = (
    gene_sample["sample"]
    .map({"exp2s1": 23, "exp2s2": 31})
)

gene_sample["detection_percent"] = (
    100
    * gene_sample["barcode_detections"]
    / gene_sample["candidate_barcode_count"]
)

# ============================================================
# 8. Combined gene-level summary
# ============================================================

gene_combined = (
    expression.groupby(
        ["gene_id", "gene_name", "gene_biotype",
         "category", "is_rDNA_overlap", "is_protein_coding",
         "blast_category"],
        dropna=False,
    )
    .agg(
        total_counts=("counts", "sum"),
        barcode_detections=("barcode", "nunique"),
        samples_detected=("sample", "nunique"),
    )
    .reset_index()
)

gene_combined["candidate_barcode_count"] = 54

gene_combined["detection_percent"] = (
    100
    * gene_combined["barcode_detections"]
    / 54
)

# ============================================================
# 9. Sample-level summary
# ============================================================

sample_summary = (
    merged.groupby("sample")
    .agg(
        candidate_barcodes=("barcode", "nunique"),
        median_variant_C_counts=(
            "variant_C_counts_recalculated", "median"
        ),
        mean_variant_C_counts=(
            "variant_C_counts_recalculated", "mean"
        ),
        median_variant_C_genes=(
            "variant_C_genes_recalculated", "median"
        ),
        median_variant_C_of_SC288_fraction=(
            "variant_C_of_SC288_fraction", "median"
        ),
        median_partial_BLAST_gene_counts=(
            "partial_BLAST_gene_counts", "median"
        ),
        median_other_variant_C_counts=(
            "other_variant_C_counts", "median"
        ),
    )
    .reset_index()
)

# ============================================================
# 10. Category-level signal summary
# ============================================================

category_summary = (
    expression.groupby(["sample", "category"])
    .agg(
        total_counts=("counts", "sum"),
        genes_detected=("gene_id", "nunique"),
        barcode_detections=("barcode", "nunique"),
    )
    .reset_index()
)

# ============================================================
# 11. Save outputs
# ============================================================

merged.to_csv(
    OUT / "per_barcode_cross_species_signal.tsv",
    sep="\t", index=False
)

gene_sample.to_csv(
    OUT / "gene_level_by_sample.tsv",
    sep="\t", index=False
)

gene_combined.to_csv(
    OUT / "gene_level_combined.tsv",
    sep="\t", index=False
)

sample_summary.to_csv(
    OUT / "sample_level_cross_species_summary.tsv",
    sep="\t", index=False
)

category_summary.to_csv(
    OUT / "signal_category_summary.tsv",
    sep="\t", index=False
)

# ============================================================
# 12. Validation report
# ============================================================

validation = [
    "SCRIPT 113 - GENE-LEVEL CROSS-SPECIES SIGNAL AUDIT",
    "=" * 65,
    f"Expression records: {len(expression)}",
    f"Candidate barcodes: {len(merged)}",
    f"Unique genes in expression: {expression['gene_id'].nunique()}",
    f"Combined genes: {len(gene_combined)}",
    f"Samples: {sorted(expression['sample'].unique())}",
    "",
    "VARIANT C VALIDATION",
    f"Count differences: {merged['variant_C_count_difference'].abs().sum()}",
    f"Gene differences: {merged['variant_C_gene_difference'].abs().sum()}",
    "",
    "BLAST ANNOTATION",
    "YLR272C: partial sequence similarity to W5Q_02167",
    "YLR305C: partial sequence similarity to W5Q_06158",
    "YLR162W-A: no convincing sequence similarity",
    "",
    "IMPORTANT LIMITATION",
    "BLAST sequence similarity does not prove read cross-mapping.",
    "Barcode-level mixed species signal does not prove a biological doublet.",
    "",
    "SCRIPT 113 COMPLETED SUCCESSFULLY",
]

(OUT / "script113_validation.txt").write_text(
    "\n".join(validation) + "\n"
)

print("\nSCRIPT 113 COMPLETED")
print("Output directory:", OUT)
print("\nSAMPLE SUMMARY:")
print(sample_summary.to_string(index=False))
print("\nCATEGORY SUMMARY:")
print(category_summary.to_string(index=False))
print("\nVALIDATION:")
print("\n".join(validation))
