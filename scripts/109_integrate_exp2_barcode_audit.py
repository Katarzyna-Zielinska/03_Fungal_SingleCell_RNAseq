
from pathlib import Path
import pandas as pd

# ============================================================
# SCRIPT 109
# INTEGRATED EXP2 BARCODE AUDIT
# ============================================================

BASE = Path(
    "results/GSE251966/exp2_species_QC/"
    "gene_level_audit/final_candidate_classification"
)

PROFILE = BASE / "minor_species_gene_profile"

RDNA = PROFILE / "rDNA_overlap_signal_audit"
NONCODING = PROFILE / "noncoding_RNA_audit"
REASSESSMENT = PROFILE / "remaining_SC288_signal_reassessment"

OUT = BASE / "final_barcode_integrated_audit"
OUT.mkdir(parents=True, exist_ok=True)

# ------------------------------------------------------------
# 1. INPUT FILES
# ------------------------------------------------------------

candidate_file = BASE / "exp2_final_candidate_classification.tsv"

variant_file = (
    REASSESSMENT /
    "SC288_per_barcode_variant_comparison.tsv"
)

rdna_file = RDNA / "exp2_rDNA_overlap_per_barcode.tsv"

noncoding_file = (
    NONCODING / "noncoding_RNA_barcode_summary.tsv"
)

expression_file = (
    REASSESSMENT / "SC288_expression_annotated.tsv"
)

input_files = [
    candidate_file,
    variant_file,
    rdna_file,
    noncoding_file,
    expression_file
]

for file in input_files:
    if not file.exists():
        raise FileNotFoundError(f"Missing input: {file}")

print("All input files found.")

# ------------------------------------------------------------
# 2. LOAD TABLES
# ------------------------------------------------------------

candidate = pd.read_csv(candidate_file, sep="\t")
variant = pd.read_csv(variant_file, sep="\t")
rdna = pd.read_csv(rdna_file, sep="\t")
noncoding = pd.read_csv(noncoding_file, sep="\t")
expression = pd.read_csv(expression_file, sep="\t")

keys = ["sample", "barcode"]

# ------------------------------------------------------------
# 3. CHECK UNIQUE BARCODE KEYS
# ------------------------------------------------------------

tables = {
    "candidate": candidate,
    "variant": variant,
    "rdna": rdna,
    "noncoding": noncoding
}

for name, df in tables.items():

    missing = set(keys) - set(df.columns)

    if missing:
        raise ValueError(
            f"{name}: missing key columns {missing}"
        )

    duplicates = df.duplicated(keys).sum()

    if duplicates:
        raise ValueError(
            f"{name}: {duplicates} duplicated barcode keys"
        )

print("Barcode key validation passed.")

# ------------------------------------------------------------
# 4. SELECT RELEVANT COLUMNS
# ------------------------------------------------------------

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
    "passes_100_counts_30_genes"
]

variant_columns = [
    "sample",
    "barcode",
    "A_all_SC288_signal_counts",
    "A_all_SC288_signal_genes",
    "B_without_rDNA_overlap_counts",
    "B_without_rDNA_overlap_genes",
    "C_without_rDNA_and_noncoding_counts",
    "C_without_rDNA_and_noncoding_genes"
]

rdna_columns = [
    "sample",
    "barcode",
    "rDNA_overlap_counts",
    "SC288_remaining_counts",
    "rDNA_overlap_fraction",
    "remaining_fraction"
]

noncoding_columns = [
    "sample",
    "barcode",
    "noncoding_counts",
    "noncoding_genes_detected",
    "rRNA_counts",
    "tRNA_counts",
    "ncRNA_counts",
    "misc_RNA_counts"
]

for name, df, columns in [
    ("candidate", candidate, candidate_columns),
    ("variant", variant, variant_columns),
    ("rdna", rdna, rdna_columns),
    ("noncoding", noncoding, noncoding_columns)
]:
    missing = set(columns) - set(df.columns)

    if missing:
        raise ValueError(
            f"{name}: missing columns {missing}"
        )

candidate = candidate[candidate_columns].copy()
variant = variant[variant_columns].copy()
rdna = rdna[rdna_columns].copy()
noncoding = noncoding[noncoding_columns].copy()

# ------------------------------------------------------------
# 5. AGGREGATE SELECTED SC288 GENES PER BARCODE
# ------------------------------------------------------------

target_genes = [
    "YLR272C",
    "YLR162W-A",
    "YLR305C"
]

required_expression_columns = {
    "sample", "barcode", "gene_id", "counts"
}

if not required_expression_columns.issubset(expression.columns):
    raise ValueError(
        "Expression table does not contain required columns."
    )

selected = expression[
    expression["gene_id"].isin(target_genes)
].copy()

gene_counts = (
    selected.pivot_table(
        index=keys,
        columns="gene_id",
        values="counts",
        aggfunc="sum",
        fill_value=0
    )
    .reset_index()
)

for gene in target_genes:
    if gene not in gene_counts.columns:
        gene_counts[gene] = 0

gene_counts = gene_counts[
    keys + target_genes
].copy()

gene_counts = gene_counts.rename(columns={
    "YLR272C": "SC288_YLR272C_counts",
    "YLR162W-A": "SC288_YLR162W_A_counts",
    "YLR305C": "SC288_YLR305C_counts"
})

# ------------------------------------------------------------
# 6. MERGE ALL BARCODE-LEVEL TABLES
# ------------------------------------------------------------

integrated = candidate.merge(
    variant,
    on=keys,
    how="left",
    validate="one_to_one"
)

integrated = integrated.merge(
    rdna,
    on=keys,
    how="left",
    validate="one_to_one"
)

integrated = integrated.merge(
    noncoding,
    on=keys,
    how="left",
    validate="one_to_one"
)

integrated = integrated.merge(
    gene_counts,
    on=keys,
    how="left",
    validate="one_to_one"
)

# ------------------------------------------------------------
# 7. VALIDATION
# ------------------------------------------------------------

if len(candidate) != 54:
    raise ValueError(
        f"Expected 54 candidates, found {len(candidate)}"
    )

if len(integrated) != 54:
    raise ValueError(
        f"Expected 54 integrated rows, found {len(integrated)}"
    )

if integrated.duplicated(keys).any():
    raise ValueError("Duplicate barcode after merging.")

important_columns = [
    "C_without_rDNA_and_noncoding_counts",
    "C_without_rDNA_and_noncoding_genes",
    "noncoding_counts",
    "rDNA_overlap_counts"
]

for column in important_columns:
    if integrated[column].isna().any():
        raise ValueError(
            f"Missing values in required column: {column}"
        )

gene_columns = [
    "SC288_YLR272C_counts",
    "SC288_YLR162W_A_counts",
    "SC288_YLR305C_counts"
]

integrated[gene_columns] = (
    integrated[gene_columns].fillna(0)
)

# ------------------------------------------------------------
# 8. ADD DESCRIPTIVE FLAGS
# ------------------------------------------------------------

integrated["YLR272C_partial_BLAST_similarity"] = True
integrated["YLR305C_partial_BLAST_similarity"] = True
integrated["RRT15_convincing_BLAST_similarity"] = False

integrated["passes_initial_QC"] = (
    integrated["passes_100_counts_30_genes"]
)

integrated["retained_SC288_signal_after_variant_C"] = (
    integrated["C_without_rDNA_and_noncoding_counts"] > 0
)

# These are descriptive labels, not final cell-quality decisions.
integrated["provisional_interpretation"] = (
    "requires_joint_QC_assessment"
)

# ------------------------------------------------------------
# 9. SAVE BARCODE-LEVEL TABLE
# ------------------------------------------------------------

integrated_file = (
    OUT / "exp2_integrated_barcode_audit.tsv"
)

integrated.to_csv(
    integrated_file,
    sep="\t",
    index=False
)

# ------------------------------------------------------------
# 10. SAMPLE-LEVEL SUMMARY
# ------------------------------------------------------------

summary = (
    integrated.groupby("sample")
    .agg(
        candidate_barcodes=("barcode", "count"),
        mean_SC5314_fraction=("sc5314_fraction", "mean"),
        median_SC5314_fraction=("sc5314_fraction", "median"),
        total_variant_C_counts=(
            "C_without_rDNA_and_noncoding_counts", "sum"
        ),
        median_variant_C_counts=(
            "C_without_rDNA_and_noncoding_counts", "median"
        ),
        median_variant_C_genes=(
            "C_without_rDNA_and_noncoding_genes", "median"
        ),
        total_rDNA_overlap_counts=(
            "rDNA_overlap_counts", "sum"
        ),
        total_noncoding_counts=("noncoding_counts", "sum"),
        barcodes_with_remaining_SC288_signal=(
            "retained_SC288_signal_after_variant_C", "sum"
        ),
        high_signal_candidates=(
            "signal_confidence",
            lambda x: (x == "wysoki").sum()
        ),
        elevated_signal_candidates=(
            "signal_confidence",
            lambda x: (x == "podwyzszony").sum()
        ),
        moderate_signal_candidates=(
            "signal_confidence",
            lambda x: (x == "umiarkowany").sum()
        )
    )
    .reset_index()
)

summary_file = OUT / "exp2_integrated_sample_summary.tsv"

summary.to_csv(
    summary_file,
    sep="\t",
    index=False
)

# ------------------------------------------------------------
# 11. FINAL VALIDATION REPORT
# ------------------------------------------------------------

report = [
    "SCRIPT 109 - INTEGRATED EXP2 BARCODE AUDIT",
    "=" * 60,
    "",
    f"Candidate barcodes: {len(candidate)}",
    f"Integrated barcode rows: {len(integrated)}",
    f"Unique sample-barcode pairs: {integrated[keys].drop_duplicates().shape[0]}",
    f"Missing values in variant C counts: {integrated['C_without_rDNA_and_noncoding_counts'].isna().sum()}",
    f"Missing values in noncoding counts: {integrated['noncoding_counts'].isna().sum()}",
    "",
    "Remaining SC288 signal after variant C:",
    f"{integrated['retained_SC288_signal_after_variant_C'].sum()}/54 barcodes",
    "",
    "This table is an integrated audit, not a final cell-selection decision.",
    "No barcode has been automatically excluded.",
    "",
    "SCRIPT 109 COMPLETED."
]

report_file = OUT / "script109_validation.txt"

report_file.write_text(
    "\n".join(report) + "\n",
    encoding="utf-8"
)

# ------------------------------------------------------------
# 12. PRINT RESULTS
# ------------------------------------------------------------

print("\n===== INTEGRATED BARCODE AUDIT =====")
print("Rows:", len(integrated))
print("Unique barcodes:", integrated[keys].drop_duplicates().shape[0])

print("\n===== SAMPLE SUMMARY =====")
print(summary.to_string(index=False))

print("\n===== VALIDATION =====")
print("\n".join(report))

print("\n===== OUTPUT FILES =====")
print(integrated_file)
print(summary_file)
print(report_file)

print("\nSCRIPT 109 COMPLETED SUCCESSFULLY.")
