
from pathlib import Path
import pandas as pd
import numpy as np

# ============================================================
# 100 — EXP2 REMAINING SC288 SIGNAL AUDIT
# ============================================================

ROOT = Path(__file__).resolve().parents[1]

PROFILE = (
    ROOT
    / "results/GSE251966/exp2_species_QC/gene_level_audit"
    / "final_candidate_classification/minor_species_gene_profile"
)

AUDIT99 = PROFILE / "rDNA_overlap_signal_audit"

OUTDIR = PROFILE / "remaining_SC288_signal_audit"
OUTDIR.mkdir(parents=True, exist_ok=True)

SAMPLES = ["exp2s1", "exp2s2"]

EXCLUDED_GENES = ["YLR154C-G", "YLR154W-C"]

# ------------------------------------------------------------
# 1. Load expression tables
# ------------------------------------------------------------

tables = []

for sample in SAMPLES:

    path = PROFILE / f"{sample}_SC288_non_rRNA_gene_expression.tsv"

    if not path.exists():
        raise FileNotFoundError(path)

    df = pd.read_csv(path, sep="\t")

    required = {"sample", "barcode", "gene_id", "counts"}

    missing = required - set(df.columns)

    if missing:
        raise ValueError(
            f"Missing columns in {path.name}: {sorted(missing)}"
        )

    df["counts"] = pd.to_numeric(df["counts"])

    tables.append(df)

expression = pd.concat(tables, ignore_index=True)

# ------------------------------------------------------------
# 2. Exclude the two genes overlapping rDNA annotations
# ------------------------------------------------------------

expression_remaining = expression[
    ~expression["gene_id"].isin(EXCLUDED_GENES)
].copy()

# ------------------------------------------------------------
# 3. Load script 99 barcode-level audit
# ------------------------------------------------------------

barcode_path = AUDIT99 / "exp2_rDNA_overlap_per_barcode.tsv"

if not barcode_path.exists():
    raise FileNotFoundError(barcode_path)

barcode_audit = pd.read_csv(barcode_path, sep="\t")

# ------------------------------------------------------------
# 4. Aggregate remaining counts and genes per barcode
# ------------------------------------------------------------

barcode_remaining = (
    expression_remaining
    .groupby(["sample", "barcode"])
    .agg(
        remaining_SC288_counts=("counts", "sum"),
        remaining_SC288_genes=("gene_id", "nunique")
    )
    .reset_index()
)

barcode_remaining = barcode_audit.merge(
    barcode_remaining,
    on=["sample", "barcode"],
    how="left",
    validate="one_to_one"
)

barcode_remaining["remaining_SC288_counts"] = (
    barcode_remaining["remaining_SC288_counts"].fillna(0)
)

barcode_remaining["remaining_SC288_genes"] = (
    barcode_remaining["remaining_SC288_genes"].fillna(0).astype(int)
)

# ------------------------------------------------------------
# 5. Validate remaining counts against script 99
# ------------------------------------------------------------

barcode_remaining["count_difference"] = (
    barcode_remaining["SC288_remaining_counts"]
    - barcode_remaining["remaining_SC288_counts"]
)

barcode_remaining["validation_pass"] = (
    barcode_remaining["count_difference"] == 0
)

if not barcode_remaining["validation_pass"].all():

    barcode_remaining.loc[
        ~barcode_remaining["validation_pass"]
    ].to_csv(
        OUTDIR / "validation_errors.tsv",
        sep="\t",
        index=False
    )

    raise ValueError(
        "Remaining count validation failed. "
        "See validation_errors.tsv"
    )

# ------------------------------------------------------------
# 6. Calculate per-barcode proportions
# ------------------------------------------------------------

barcode_remaining["remaining_fraction_of_SC288"] = np.where(
    barcode_remaining["SC288_non_rRNA_counts"] > 0,
    barcode_remaining["remaining_SC288_counts"]
    / barcode_remaining["SC288_non_rRNA_counts"],
    0
)

barcode_remaining["rDNA_overlap_fraction"] = np.where(
    barcode_remaining["SC288_non_rRNA_counts"] > 0,
    barcode_remaining["rDNA_overlap_counts"]
    / barcode_remaining["SC288_non_rRNA_counts"],
    0
)

# ------------------------------------------------------------
# 7. Gene-level summary
# ------------------------------------------------------------

gene_summary = (
    expression_remaining
    .groupby(["sample", "gene_id"])
    .agg(
        total_counts=("counts", "sum"),
        detected_barcodes=("barcode", "nunique")
    )
    .reset_index()
)

candidate_numbers = (
    barcode_remaining
    .groupby("sample")["barcode"]
    .nunique()
    .to_dict()
)

gene_summary["candidate_barcodes"] = (
    gene_summary["sample"].map(candidate_numbers)
)

gene_summary["detection_fraction"] = (
    gene_summary["detected_barcodes"]
    / gene_summary["candidate_barcodes"]
)

gene_summary = gene_summary.sort_values(
    ["sample", "total_counts", "detected_barcodes"],
    ascending=[True, False, False]
)

# ------------------------------------------------------------
# 8. Combined gene summary
# ------------------------------------------------------------

combined_gene_summary = (
    expression_remaining
    .groupby("gene_id")
    .agg(
        total_counts=("counts", "sum"),
        detected_barcodes=("barcode", "nunique"),
        detected_samples=("sample", "nunique")
    )
    .reset_index()
)

combined_gene_summary["candidate_barcodes"] = len(
    barcode_remaining
)

combined_gene_summary["detection_fraction"] = (
    combined_gene_summary["detected_barcodes"]
    / combined_gene_summary["candidate_barcodes"]
)

combined_gene_summary = combined_gene_summary.sort_values(
    ["total_counts", "detected_barcodes"],
    ascending=False
)

# ------------------------------------------------------------
# 9. Sample-level summary
# ------------------------------------------------------------

sample_rows = []

for sample in SAMPLES:

    sub = barcode_remaining[
        barcode_remaining["sample"] == sample
    ]

    sample_expression = expression_remaining[
        expression_remaining["sample"] == sample
    ]

    total_remaining = sub["remaining_SC288_counts"].sum()

    sample_rows.append({
        "sample": sample,
        "candidate_barcodes": len(sub),
        "remaining_SC288_counts": total_remaining,
        "remaining_SC288_unique_genes": (
            sample_expression["gene_id"].nunique()
        ),
        "mean_remaining_counts_per_barcode": (
            sub["remaining_SC288_counts"].mean()
        ),
        "median_remaining_counts_per_barcode": (
            sub["remaining_SC288_counts"].median()
        ),
        "mean_remaining_genes_per_barcode": (
            sub["remaining_SC288_genes"].mean()
        ),
        "median_remaining_genes_per_barcode": (
            sub["remaining_SC288_genes"].median()
        ),
        "barcodes_with_remaining_signal": (
            sub["remaining_SC288_counts"] > 0
        ).sum(),
        "barcodes_with_at_least_3_remaining_genes": (
            sub["remaining_SC288_genes"] >= 3
        ).sum(),
        "barcodes_with_at_least_5_remaining_genes": (
            sub["remaining_SC288_genes"] >= 5
        ).sum()
    })

sample_summary = pd.DataFrame(sample_rows)

# ------------------------------------------------------------
# 10. Gene detection frequency categories
# ------------------------------------------------------------

frequency_rows = []

for sample in SAMPLES:

    sub = gene_summary[gene_summary["sample"] == sample]

    frequency_rows.append({
        "sample": sample,
        "genes_detected": len(sub),
        "genes_detected_in_at_least_25pct": (
            sub["detection_fraction"] >= 0.25
        ).sum(),
        "genes_detected_in_at_least_50pct": (
            sub["detection_fraction"] >= 0.50
        ).sum(),
        "genes_detected_in_at_least_75pct": (
            sub["detection_fraction"] >= 0.75
        ).sum()
    })

frequency_summary = pd.DataFrame(frequency_rows)

# ------------------------------------------------------------
# 11. Save outputs
# ------------------------------------------------------------

barcode_remaining.to_csv(
    OUTDIR / "exp2_remaining_SC288_per_barcode.tsv",
    sep="\t",
    index=False
)

gene_summary.to_csv(
    OUTDIR / "exp2_remaining_SC288_gene_summary.tsv",
    sep="\t",
    index=False
)

combined_gene_summary.to_csv(
    OUTDIR / "exp2_remaining_SC288_combined_gene_summary.tsv",
    sep="\t",
    index=False
)

sample_summary.to_csv(
    OUTDIR / "exp2_remaining_SC288_sample_summary.tsv",
    sep="\t",
    index=False
)

frequency_summary.to_csv(
    OUTDIR / "exp2_remaining_SC288_gene_frequency_summary.tsv",
    sep="\t",
    index=False
)

# ------------------------------------------------------------
# 12. Text report
# ------------------------------------------------------------

report = []

report.append("EXP2 REMAINING SC288 SIGNAL AUDIT")
report.append("=" * 65)
report.append("")
report.append("Excluded genes:")
report.append(", ".join(EXCLUDED_GENES))
report.append("")
report.append(
    "The analysis uses the existing SC288 gene-expression tables."
)
report.append(
    "Only the two selected genes are excluded from this analytical copy."
)
report.append(
    "Original matrices and source files remain unchanged."
)
report.append("")

for _, row in sample_summary.iterrows():

    report.append(f"Sample: {row['sample']}")
    report.append("-" * 45)
    report.append(
        f"Candidate barcodes: {row['candidate_barcodes']}"
    )
    report.append(
        f"Remaining counts: {row['remaining_SC288_counts']}"
    )
    report.append(
        f"Unique remaining genes: "
        f"{row['remaining_SC288_unique_genes']}"
    )
    report.append(
        f"Mean remaining genes per barcode: "
        f"{row['mean_remaining_genes_per_barcode']:.2f}"
    )
    report.append(
        f"Median remaining genes per barcode: "
        f"{row['median_remaining_genes_per_barcode']:.2f}"
    )
    report.append(
        f"Barcodes with >=3 remaining genes: "
        f"{row['barcodes_with_at_least_3_remaining_genes']}"
    )
    report.append(
        f"Barcodes with >=5 remaining genes: "
        f"{row['barcodes_with_at_least_5_remaining_genes']}"
    )
    report.append("")

report.append("VALIDATION")
report.append("-" * 45)
report.append(
    f"Validated barcodes: "
    f"{barcode_remaining['validation_pass'].sum()}/"
    f"{len(barcode_remaining)}"
)
report.append(
    f"Validation errors: "
    f"{(~barcode_remaining['validation_pass']).sum()}"
)
report.append("")
report.append(
    "Important: detection of multiple genes does not by itself "
    "prove that a barcode represents a genuine cell or a doublet."
)

(OUTDIR / "script100_summary.txt").write_text(
    "\n".join(report) + "\n",
    encoding="utf-8"
)

# ------------------------------------------------------------
# 13. Console output
# ------------------------------------------------------------

print("\nEXP2 REMAINING SC288 SIGNAL AUDIT")
print("=" * 65)

print("\nSAMPLE SUMMARY:")
print(sample_summary.to_string(index=False))

print("\nGENE FREQUENCY SUMMARY:")
print(frequency_summary.to_string(index=False))

print("\nTOP 15 GENES PER SAMPLE:")

for sample in SAMPLES:

    print(f"\n{sample}")

    print(
        gene_summary[
            gene_summary["sample"] == sample
        ].head(15).to_string(index=False)
    )

print("\nVALIDATION:")
print(
    f"{barcode_remaining['validation_pass'].sum()}/"
    f"{len(barcode_remaining)} barcode rows passed."
)

print("\nOutput directory:")
print(OUTDIR)

print("\nScript 100 completed successfully.")
