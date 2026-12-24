
from pathlib import Path

import numpy as np
import pandas as pd


# ============================================================
# SCRIPT 112
# Exploratory potential doublet audit
# ============================================================

BASE = Path("results/GSE251966/exp2_species_QC")

CANDIDATE_FILE = (
    BASE
    / "gene_level_audit"
    / "final_candidate_classification"
    / "final_barcode_integrated_audit"
    / "exp2_integrated_barcode_audit.tsv"
)

OUTPUT_DIR = BASE / "potential_doublet_audit"
OUTPUT_DIR.mkdir(parents=True, exist_ok=True)

SAMPLES = ["exp2s1", "exp2s2"]

EXPECTED = {
    "exp2s1": 23,
    "exp2s2": 31,
}

# ============================================================
# 1. LOAD CANDIDATES
# ============================================================

if not CANDIDATE_FILE.exists():
    raise FileNotFoundError(CANDIDATE_FILE)

df = pd.read_csv(CANDIDATE_FILE, sep="\t")

required = [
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
    "C_without_rDNA_and_noncoding_counts",
    "C_without_rDNA_and_noncoding_genes",
]

missing = [column for column in required if column not in df.columns]

if missing:
    raise ValueError(f"Missing columns: {missing}")

if df.duplicated(["sample", "barcode"]).any():
    raise ValueError("Duplicate sample/barcode combinations.")

# ============================================================
# 2. VALIDATE COUNTS AND FRACTIONS
# ============================================================

df["recalculated_total_counts"] = (
    df["sc288_non_rRNA_counts"] +
    df["sc5314_non_rRNA_counts"]
)

df["recalculated_total_genes"] = (
    df["sc288_non_rRNA_genes"] +
    df["sc5314_non_rRNA_genes"]
)

if not np.array_equal(
    df["recalculated_total_counts"].to_numpy(),
    df["total_non_rRNA_counts"].to_numpy()
):
    raise ValueError("Total count validation failed.")

if not np.array_equal(
    df["recalculated_total_genes"].to_numpy(),
    df["total_non_rRNA_genes"].to_numpy()
):
    raise ValueError("Total gene validation failed.")

df["recalculated_sc288_fraction"] = (
    df["sc288_non_rRNA_counts"] /
    df["total_non_rRNA_counts"]
)

df["recalculated_sc5314_fraction"] = (
    df["sc5314_non_rRNA_counts"] /
    df["total_non_rRNA_counts"]
)

if not np.allclose(
    df["recalculated_sc288_fraction"],
    df["sc288_fraction"],
    atol=1e-8
):
    raise ValueError("SC288 fraction validation failed.")

if not np.allclose(
    df["recalculated_sc5314_fraction"],
    df["sc5314_fraction"],
    atol=1e-8
):
    raise ValueError("SC5314 fraction validation failed.")

# ============================================================
# 3. DERIVED METRICS
# ============================================================

df["sc288_count_fraction"] = df["sc288_fraction"]

df["sc288_gene_fraction"] = (
    df["sc288_non_rRNA_genes"] /
    df["total_non_rRNA_genes"]
)

df["sc5314_gene_fraction"] = (
    df["sc5314_non_rRNA_genes"] /
    df["total_non_rRNA_genes"]
)

df["sc288_to_sc5314_count_ratio"] = (
    df["sc288_non_rRNA_counts"] /
    df["sc5314_non_rRNA_counts"]
)

df["sc288_to_sc5314_gene_ratio"] = (
    df["sc288_non_rRNA_genes"] /
    df["sc5314_non_rRNA_genes"]
)

df["sc288_residual_fraction"] = (
    df["C_without_rDNA_and_noncoding_counts"] /
    df["total_non_rRNA_counts"]
)

df["log10GenesPerUMI"] = (
    np.log10(df["total_non_rRNA_genes"]) /
    np.log10(df["total_non_rRNA_counts"])
)

# ============================================================
# 4. DESCRIPTIVE SIGNAL CATEGORIES
# ============================================================

def classify_species_signal(row):

    fraction = row["sc5314_fraction"]

    if fraction >= 0.90:
        return "SC5314_dominant_90_100"

    elif fraction >= 0.85:
        return "SC5314_dominant_85_90"

    elif fraction >= 0.80:
        return "SC5314_dominant_80_85"

    return "below_initial_threshold"


df["species_signal_category"] = df.apply(
    classify_species_signal,
    axis=1
)

# This is a descriptive flag only.
# It is NOT a doublet diagnosis.

df["both_species_detected"] = (
    (df["sc288_non_rRNA_genes"] > 0) &
    (df["sc5314_non_rRNA_genes"] > 0)
)

df["sc288_at_least_5_genes"] = (
    df["sc288_non_rRNA_genes"] >= 5
)

df["sc288_at_least_10_genes"] = (
    df["sc288_non_rRNA_genes"] >= 10
)

df["sc288_at_least_20_counts"] = (
    df["sc288_non_rRNA_counts"] >= 20
)

df["sc288_at_least_10_percent_counts"] = (
    df["sc288_fraction"] >= 0.10
)

# ============================================================
# 5. SAMPLE-LEVEL SUMMARY
# ============================================================

sample_rows = []

for sample in SAMPLES:

    part = df[df["sample"] == sample].copy()

    if len(part) != EXPECTED[sample]:
        raise ValueError(
            f"{sample}: expected {EXPECTED[sample]} candidates, "
            f"got {len(part)}"
        )

    sample_rows.append({
        "sample": sample,
        "candidate_barcodes": len(part),
        "both_species_detected": int(
            part["both_species_detected"].sum()
        ),
        "sc288_at_least_5_genes": int(
            part["sc288_at_least_5_genes"].sum()
        ),
        "sc288_at_least_10_genes": int(
            part["sc288_at_least_10_genes"].sum()
        ),
        "sc288_at_least_20_counts": int(
            part["sc288_at_least_20_counts"].sum()
        ),
        "sc288_at_least_10_percent_counts": int(
            part["sc288_at_least_10_percent_counts"].sum()
        ),
        "median_sc5314_fraction": part["sc5314_fraction"].median(),
        "median_sc288_genes": part["sc288_non_rRNA_genes"].median(),
        "median_sc288_counts": part["sc288_non_rRNA_counts"].median(),
        "median_total_counts": part["total_non_rRNA_counts"].median(),
        "median_total_genes": part["total_non_rRNA_genes"].median(),
        "median_complexity": part["log10GenesPerUMI"].median(),
    })

sample_summary = pd.DataFrame(sample_rows)

# ============================================================
# 6. CANDIDATE-LEVEL FLAGS
# ============================================================

# Flags identify barcode for further review.
# They do not prove biological doublets.

df["review_flag"] = "no_specific_flag"

df.loc[
    df["sc288_non_rRNA_genes"] >= 10,
    "review_flag"
] = "review_high_minor_species_gene_count"

df.loc[
    (df["sc288_non_rRNA_genes"] >= 5) &
    (df["sc288_fraction"] >= 0.10),
    "review_flag"
] = "review_multiple_minor_species_signals"

df.loc[
    (df["sc288_non_rRNA_genes"] >= 10) &
    (df["sc288_fraction"] >= 0.10),
    "review_flag"
] = "review_strong_mixed_species_signal"

# ============================================================
# 7. GROUP SUMMARY
# ============================================================

group_summary = (
    df.groupby(
        ["sample", "species_signal_category"],
        observed=False
    )
    .agg(
        barcode_count=("barcode", "count"),
        median_sc288_counts=("sc288_non_rRNA_counts", "median"),
        median_sc288_genes=("sc288_non_rRNA_genes", "median"),
        median_sc5314_counts=("sc5314_non_rRNA_counts", "median"),
        median_sc5314_genes=("sc5314_non_rRNA_genes", "median"),
        median_total_counts=("total_non_rRNA_counts", "median"),
        median_total_genes=("total_non_rRNA_genes", "median"),
        median_complexity=("log10GenesPerUMI", "median"),
    )
    .reset_index()
)

# ============================================================
# 8. REVIEW FLAG SUMMARY
# ============================================================

review_summary = (
    df.groupby(
        ["sample", "review_flag"],
        observed=False
    )
    .size()
    .reset_index(name="barcode_count")
)

# ============================================================
# 9. VALIDATION
# ============================================================

assert len(df) == 54
assert df["barcode"].notna().all()
assert df["sc288_fraction"].between(0, 1).all()
assert df["sc5314_fraction"].between(0, 1).all()

for sample, expected in EXPECTED.items():

    observed = len(df[df["sample"] == sample])

    assert observed == expected

# ============================================================
# 10. SAVE OUTPUTS
# ============================================================

df.to_csv(
    OUTPUT_DIR / "potential_doublet_candidate_metrics.tsv",
    sep="\t",
    index=False
)

sample_summary.to_csv(
    OUTPUT_DIR / "potential_doublet_sample_summary.tsv",
    sep="\t",
    index=False
)

group_summary.to_csv(
    OUTPUT_DIR / "potential_doublet_species_group_summary.tsv",
    sep="\t",
    index=False
)

review_summary.to_csv(
    OUTPUT_DIR / "potential_doublet_review_flags.tsv",
    sep="\t",
    index=False
)

# ============================================================
# 11. PRINT REPORT
# ============================================================

print("\n" + "=" * 75)
print("POTENTIAL DOUBLET AUDIT")
print("=" * 75)

print("\nSample summary:")
print(sample_summary.round(3).to_string(index=False))

print("\nSpecies group summary:")
print(group_summary.round(3).to_string(index=False))

print("\nReview flags:")
print(review_summary.to_string(index=False))

print("\nCandidate-level metrics:")
print(
    df[
        [
            "sample",
            "barcode",
            "sc288_non_rRNA_counts",
            "sc288_non_rRNA_genes",
            "sc5314_non_rRNA_counts",
            "sc5314_non_rRNA_genes",
            "sc5314_fraction",
            "sc288_gene_fraction",
            "sc288_residual_fraction",
            "review_flag",
        ]
    ].to_string(index=False)
)

print("\n" + "=" * 75)
print("VALIDATION PASSED")
print("=" * 75)

print("exp2s1: 23 candidates")
print("exp2s2: 31 candidates")
print("Total: 54 candidates")

print("\nOutput directory:")
print(OUTPUT_DIR)

print("\nScript 112 completed successfully.")
