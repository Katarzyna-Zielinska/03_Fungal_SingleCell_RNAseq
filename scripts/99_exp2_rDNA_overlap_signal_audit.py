
from pathlib import Path
import pandas as pd
import numpy as np

# ============================================================
# 99 — EXP2 rDNA OVERLAP SIGNAL AUDIT
# ============================================================

ROOT = Path(__file__).resolve().parents[1]

PROFILE = (
    ROOT
    / "results/GSE251966/exp2_species_QC/gene_level_audit"
    / "final_candidate_classification/minor_species_gene_profile"
)

OUTDIR = PROFILE / "rDNA_overlap_signal_audit"
OUTDIR.mkdir(parents=True, exist_ok=True)

TARGET_GENES = ["YLR154C-G", "YLR154W-C"]

SAMPLES = ["exp2s1", "exp2s2"]

# ------------------------------------------------------------
# 1. Load barcode-level SC288 summary
# ------------------------------------------------------------

barcode_summary = pd.read_csv(
    PROFILE / "exp2_combined_SC288_barcode_summary.tsv",
    sep="\t"
)

required_barcode_columns = {
    "sample",
    "barcode",
    "SC288_non_rRNA_counts",
    "SC288_non_rRNA_genes"
}

missing = required_barcode_columns - set(barcode_summary.columns)

if missing:
    raise ValueError(
        f"Missing columns in barcode summary: {sorted(missing)}"
    )

barcode_summary["SC288_non_rRNA_counts"] = pd.to_numeric(
    barcode_summary["SC288_non_rRNA_counts"]
)

# ------------------------------------------------------------
# 2. Load gene-level expression from both samples
# ------------------------------------------------------------

expression_tables = []

for sample in SAMPLES:

    path = PROFILE / f"{sample}_SC288_non_rRNA_gene_expression.tsv"

    if not path.exists():
        raise FileNotFoundError(path)

    df = pd.read_csv(path, sep="\t")

    required = {"sample", "barcode", "gene_id", "counts"}

    missing = required - set(df.columns)

    if missing:
        raise ValueError(
            f"{path.name}: missing columns {sorted(missing)}"
        )

    df["counts"] = pd.to_numeric(df["counts"])

    if not set(df["sample"].unique()).issubset({sample}):
        raise ValueError(
            f"Unexpected sample label in {path.name}"
        )

    expression_tables.append(df)

expression = pd.concat(
    expression_tables,
    ignore_index=True
)

# ------------------------------------------------------------
# 3. Aggregate expression per barcode and gene
# ------------------------------------------------------------

gene_matrix = (
    expression
    .pivot_table(
        index=["sample", "barcode"],
        columns="gene_id",
        values="counts",
        aggfunc="sum",
        fill_value=0
    )
)

for gene in TARGET_GENES:
    if gene not in gene_matrix.columns:
        gene_matrix[gene] = 0

gene_matrix = gene_matrix.reset_index()

# ------------------------------------------------------------
# 4. Merge with original barcode summary
# ------------------------------------------------------------

audit = barcode_summary.merge(
    gene_matrix,
    on=["sample", "barcode"],
    how="left",
    validate="one_to_one"
)

for gene in TARGET_GENES:
    audit[gene] = audit[gene].fillna(0)

audit["rDNA_overlap_counts"] = (
    audit["YLR154C-G"] + audit["YLR154W-C"]
)

audit["SC288_remaining_counts"] = (
    audit["SC288_non_rRNA_counts"]
    - audit["rDNA_overlap_counts"]
)

if (audit["SC288_remaining_counts"] < 0).any():
    raise ValueError(
        "Negative remaining counts detected. "
        "Check input tables and gene aggregation."
    )

# ------------------------------------------------------------
# 5. Calculate proportions
# ------------------------------------------------------------

audit["rDNA_overlap_fraction"] = np.where(
    audit["SC288_non_rRNA_counts"] > 0,
    audit["rDNA_overlap_counts"]
    / audit["SC288_non_rRNA_counts"],
    0
)

audit["remaining_fraction"] = np.where(
    audit["SC288_non_rRNA_counts"] > 0,
    audit["SC288_remaining_counts"]
    / audit["SC288_non_rRNA_counts"],
    0
)

audit["YLR154C-G_fraction"] = np.where(
    audit["SC288_non_rRNA_counts"] > 0,
    audit["YLR154C-G"]
    / audit["SC288_non_rRNA_counts"],
    0
)

audit["YLR154W-C_fraction"] = np.where(
    audit["SC288_non_rRNA_counts"] > 0,
    audit["YLR154W-C"]
    / audit["SC288_non_rRNA_counts"],
    0
)

# ------------------------------------------------------------
# 6. Validation: expression sums vs barcode summary
# ------------------------------------------------------------

expression_totals = (
    expression
    .groupby(["sample", "barcode"])["counts"]
    .sum()
    .rename("expression_table_total")
    .reset_index()
)

validation = audit.merge(
    expression_totals,
    on=["sample", "barcode"],
    how="left",
    validate="one_to_one"
)

validation["expression_table_total"] = (
    validation["expression_table_total"].fillna(0)
)

validation["count_difference"] = (
    validation["SC288_non_rRNA_counts"]
    - validation["expression_table_total"]
)

validation["validation_pass"] = (
    validation["count_difference"] == 0
)

if not validation["validation_pass"].all():
    problem_rows = validation.loc[
        ~validation["validation_pass"],
        [
            "sample",
            "barcode",
            "SC288_non_rRNA_counts",
            "expression_table_total",
            "count_difference"
        ]
    ]

    problem_rows.to_csv(
        OUTDIR / "validation_errors.tsv",
        sep="\t",
        index=False
    )

    raise ValueError(
        "Validation failed. See validation_errors.tsv"
    )

# ------------------------------------------------------------
# 7. Sample-level summary
# ------------------------------------------------------------

summary_rows = []

for sample in SAMPLES:

    sub = audit[audit["sample"] == sample].copy()

    total_sc288 = sub["SC288_non_rRNA_counts"].sum()
    total_overlap = sub["rDNA_overlap_counts"].sum()
    total_remaining = sub["SC288_remaining_counts"].sum()

    summary_rows.append({
        "sample": sample,
        "candidate_barcodes": len(sub),
        "total_SC288_counts": total_sc288,
        "YLR154C-G_counts": sub["YLR154C-G"].sum(),
        "YLR154W-C_counts": sub["YLR154W-C"].sum(),
        "combined_overlap_counts": total_overlap,
        "remaining_SC288_counts": total_remaining,
        "overlap_fraction": (
            total_overlap / total_sc288
            if total_sc288 > 0 else 0
        ),
        "remaining_fraction": (
            total_remaining / total_sc288
            if total_sc288 > 0 else 0
        ),
        "barcodes_with_overlap_signal": (
            sub["rDNA_overlap_counts"] > 0
        ).sum(),
        "barcodes_with_remaining_signal": (
            sub["SC288_remaining_counts"] > 0
        ).sum(),
        "mean_overlap_fraction_per_barcode": (
            sub["rDNA_overlap_fraction"].mean()
        ),
        "median_overlap_fraction_per_barcode": (
            sub["rDNA_overlap_fraction"].median()
        )
    })

sample_summary = pd.DataFrame(summary_rows)

# ------------------------------------------------------------
# 8. Gene-level summary
# ------------------------------------------------------------

gene_rows = []

for sample in SAMPLES:

    sub = audit[audit["sample"] == sample]

    for gene in TARGET_GENES:

        gene_rows.append({
            "sample": sample,
            "gene_id": gene,
            "total_counts": sub[gene].sum(),
            "detected_barcodes": (sub[gene] > 0).sum(),
            "candidate_barcodes": len(sub),
            "detection_fraction": (sub[gene] > 0).mean()
        })

gene_summary = pd.DataFrame(gene_rows)

# ------------------------------------------------------------
# 9. Save outputs
# ------------------------------------------------------------

audit.to_csv(
    OUTDIR / "exp2_rDNA_overlap_per_barcode.tsv",
    sep="\t",
    index=False
)

sample_summary.to_csv(
    OUTDIR / "exp2_rDNA_overlap_sample_summary.tsv",
    sep="\t",
    index=False
)

gene_summary.to_csv(
    OUTDIR / "exp2_rDNA_overlap_gene_summary.tsv",
    sep="\t",
    index=False
)

validation.to_csv(
    OUTDIR / "exp2_rDNA_overlap_validation.tsv",
    sep="\t",
    index=False
)

# ------------------------------------------------------------
# 10. Text report
# ------------------------------------------------------------

report = []

report.append("EXP2 rDNA OVERLAP SIGNAL AUDIT")
report.append("=" * 65)
report.append("")
report.append("Target genes:")
report.append(", ".join(TARGET_GENES))
report.append("")
report.append(
    "These genes overlap rDNA annotations in the S288C reference GTF."
)
report.append(
    "This audit measures their contribution to SC288-assigned counts."
)
report.append(
    "It does not independently establish the molecular origin of reads."
)
report.append("")

for _, row in sample_summary.iterrows():

    report.append(f"Sample: {row['sample']}")
    report.append("-" * 45)
    report.append(
        f"Candidate barcodes: {row['candidate_barcodes']}"
    )
    report.append(
        f"Total SC288 counts: {row['total_SC288_counts']}"
    )
    report.append(
        f"YLR154C-G counts: {row['YLR154C-G_counts']}"
    )
    report.append(
        f"YLR154W-C counts: {row['YLR154W-C_counts']}"
    )
    report.append(
        f"Combined overlap counts: {row['combined_overlap_counts']}"
    )
    report.append(
        f"Remaining SC288 counts: {row['remaining_SC288_counts']}"
    )
    report.append(
        f"Overlap fraction: {row['overlap_fraction']:.4f}"
    )
    report.append(
        f"Remaining fraction: {row['remaining_fraction']:.4f}"
    )
    report.append(
        "Barcodes with remaining SC288 signal: "
        f"{row['barcodes_with_remaining_signal']}"
    )
    report.append("")

report.append("VALIDATION")
report.append("-" * 45)
report.append(
    f"Validated barcode rows: {len(validation)}"
)
report.append(
    f"Validation errors: {(~validation['validation_pass']).sum()}"
)
report.append("")
report.append(
    "Interpretation: overlap fractions describe the contribution "
    "of the two selected genes, not proof that all their reads "
    "originate from rDNA repeats."
)

(OUTDIR / "script99_summary.txt").write_text(
    "\n".join(report) + "\n",
    encoding="utf-8"
)

# ------------------------------------------------------------
# 11. Console output
# ------------------------------------------------------------

print("\nEXP2 rDNA OVERLAP SIGNAL AUDIT")
print("=" * 65)

print("\nSAMPLE SUMMARY:")
print(
    sample_summary.to_string(
        index=False,
        formatters={
            "overlap_fraction": "{:.4f}".format,
            "remaining_fraction": "{:.4f}".format,
            "mean_overlap_fraction_per_barcode": "{:.4f}".format,
            "median_overlap_fraction_per_barcode": "{:.4f}".format
        }
    )
)

print("\nGENE SUMMARY:")
print(gene_summary.to_string(index=False))

print("\nVALIDATION:")
print(
    f"{validation['validation_pass'].sum()}/"
    f"{len(validation)} barcode rows passed."
)

print("\nOutput directory:")
print(OUTDIR)

print("\nScript 99 completed successfully.")

