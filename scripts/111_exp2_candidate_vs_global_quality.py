
from pathlib import Path

import numpy as np
import pandas as pd


# ============================================================
# SCRIPT 111
# Comparison of selected SC5314 barcodes with global QC
# populations in exp2s1 and exp2s2.
# ============================================================


# ------------------------------------------------------------
# 1. PATHS AND PARAMETERS
# ------------------------------------------------------------

BASE = Path("results/GSE251966/exp2_species_QC")

CANDIDATE_FILE = (
    BASE
    / "gene_level_audit"
    / "final_candidate_classification"
    / "final_barcode_integrated_audit"
    / "exp2_integrated_barcode_audit.tsv"
)

OUTPUT_DIR = BASE / "global_barcode_quality_audit"
OUTPUT_DIR.mkdir(parents=True, exist_ok=True)

SAMPLES = ["exp2s1", "exp2s2"]

MIN_COUNTS = 100
MIN_GENES = 30
MIN_SC5314_FRACTION = 0.80

COUNT_COL = "total_non_rRNA_counts"
GENE_COL = "total_non_rRNA_genes"


# ------------------------------------------------------------
# 2. HELPER FUNCTIONS
# ------------------------------------------------------------

def calculate_complexity(counts, genes):
    """
    Calculate log10GenesPerUMI.

    Values are undefined when nCount <= 1
    or nFeature <= 0.
    """

    counts = np.asarray(counts, dtype=float)
    genes = np.asarray(genes, dtype=float)

    result = np.full(len(counts), np.nan, dtype=float)

    valid = (counts > 1) & (genes > 0)

    result[valid] = (
        np.log10(genes[valid]) /
        np.log10(counts[valid])
    )

    return result


def calculate_percentile(value, reference):
    """
    Empirical percentile:
    percentage of reference observations <= value.
    """

    reference = np.asarray(reference, dtype=float)
    reference = reference[np.isfinite(reference)]

    if not np.isfinite(value) or len(reference) == 0:
        return np.nan

    return float(np.mean(reference <= value) * 100)


def describe_values(values):
    """
    Descriptive statistics for a numeric series.
    """

    values = pd.Series(values, dtype=float).dropna()

    if len(values) == 0:
        return {
            "n": 0,
            "median": np.nan,
            "q25": np.nan,
            "q75": np.nan,
            "mean": np.nan,
            "min": np.nan,
            "max": np.nan,
        }

    return {
        "n": int(len(values)),
        "median": float(values.median()),
        "q25": float(values.quantile(0.25)),
        "q75": float(values.quantile(0.75)),
        "mean": float(values.mean()),
        "min": float(values.min()),
        "max": float(values.max()),
    }


# ------------------------------------------------------------
# 3. LOAD AND VALIDATE CANDIDATES
# ------------------------------------------------------------

if not CANDIDATE_FILE.exists():
    raise FileNotFoundError(
        f"Candidate file not found: {CANDIDATE_FILE}"
    )

candidates = pd.read_csv(
    CANDIDATE_FILE,
    sep="\t"
)

required_candidate_columns = {
    "sample",
    "barcode",
    "sc5314_fraction",
    COUNT_COL,
    GENE_COL,
}

missing = required_candidate_columns - set(candidates.columns)

if missing:
    raise ValueError(
        f"Missing candidate columns: {sorted(missing)}"
    )

if candidates.duplicated(["sample", "barcode"]).any():
    raise ValueError(
        "Duplicate sample/barcode combinations in candidate file."
    )

expected_candidate_counts = {
    "exp2s1": 23,
    "exp2s2": 31,
}


# ------------------------------------------------------------
# 4. RESULT CONTAINERS
# ------------------------------------------------------------

candidate_results = []
summary_results = []
group_results = []


# ------------------------------------------------------------
# 5. PROCESS EACH SAMPLE
# ------------------------------------------------------------

for sample in SAMPLES:

    print("\n" + "=" * 75)
    print(f"GLOBAL QUALITY COMPARISON: {sample}")
    print("=" * 75)

    qc_file = BASE / f"{sample}_barcode_QC.tsv"

    if not qc_file.exists():
        raise FileNotFoundError(qc_file)

    qc = pd.read_csv(
        qc_file,
        sep="\t"
    )

    sample_candidates = candidates[
        candidates["sample"] == sample
    ].copy()

    # --------------------------------------------------------
    # 5A. INPUT VALIDATION
    # --------------------------------------------------------

    if len(qc) != 884736:
        raise ValueError(
            f"{sample}: expected 884736 QC rows, got {len(qc)}."
        )

    if qc["barcode"].duplicated().any():
        raise ValueError(
            f"{sample}: duplicate barcodes in QC table."
        )

    expected = expected_candidate_counts[sample]

    if len(sample_candidates) != expected:
        raise ValueError(
            f"{sample}: expected {expected} candidates, "
            f"got {len(sample_candidates)}."
        )

    print("All barcodes:", len(qc))
    print("Selected candidates:", len(sample_candidates))

    # --------------------------------------------------------
    # 5B. GLOBAL POPULATION WITH QC THRESHOLDS
    # --------------------------------------------------------

    global_eligible = qc[
        (qc[COUNT_COL] >= MIN_COUNTS) &
        (qc[GENE_COL] >= MIN_GENES)
    ].copy()

    print(
        f"Global population (nCount >= {MIN_COUNTS}, "
        f"nFeature >= {MIN_GENES}):",
        len(global_eligible)
    )

    # --------------------------------------------------------
    # 5C. CALCULATE COMPLEXITY
    # --------------------------------------------------------

    qc["log10GenesPerUMI"] = calculate_complexity(
        qc[COUNT_COL].to_numpy(),
        qc[GENE_COL].to_numpy()
    )

    global_eligible = qc[
        (qc[COUNT_COL] >= MIN_COUNTS) &
        (qc[GENE_COL] >= MIN_GENES)
    ].copy()

    # --------------------------------------------------------
    # 5D. MATCH CANDIDATES TO QC USING BARCODE
    # --------------------------------------------------------

    qc_indexed = qc.set_index("barcode", drop=False)

    candidate_barcodes = sample_candidates[
        "barcode"
    ].tolist()

    missing_barcodes = [
        barcode
        for barcode in candidate_barcodes
        if barcode not in qc_indexed.index
    ]

    if missing_barcodes:
        raise ValueError(
            f"{sample}: candidate barcodes missing from QC: "
            f"{missing_barcodes}"
        )

    matched = qc_indexed.loc[
        candidate_barcodes
    ].copy()

    matched = matched.reset_index(drop=True)

    if len(matched) != len(sample_candidates):
        raise ValueError(
            f"{sample}: candidate matching changed row count."
        )

    # --------------------------------------------------------
    # 5E. VERIFY COUNT AND GENE VALUES
    # --------------------------------------------------------

    candidate_counts = sample_candidates[
        COUNT_COL
    ].to_numpy()

    qc_counts = matched[
        COUNT_COL
    ].to_numpy()

    candidate_genes = sample_candidates[
        GENE_COL
    ].to_numpy()

    qc_genes = matched[
        GENE_COL
    ].to_numpy()

    if not np.array_equal(candidate_counts, qc_counts):
        raise ValueError(
            f"{sample}: nCount mismatch between candidate and QC files."
        )

    if not np.array_equal(candidate_genes, qc_genes):
        raise ValueError(
            f"{sample}: nFeature mismatch between candidate and QC files."
        )

    # --------------------------------------------------------
    # 5F. ADD CANDIDATE METADATA
    # --------------------------------------------------------

    matched["sample"] = sample

    matched["sc5314_fraction"] = (
        sample_candidates["sc5314_fraction"].to_numpy()
    )

    matched["signal_confidence"] = (
        sample_candidates["signal_confidence"].to_numpy()
    )

    matched["log10GenesPerUMI"] = calculate_complexity(
        matched[COUNT_COL].to_numpy(),
        matched[GENE_COL].to_numpy()
    )

    # Verify that all selected candidates meet the initial criteria.
    if not (
        (matched[COUNT_COL] >= MIN_COUNTS) &
        (matched[GENE_COL] >= MIN_GENES) &
        (matched["sc5314_fraction"] >= MIN_SC5314_FRACTION)
    ).all():
        raise ValueError(
            f"{sample}: one or more candidates do not meet selection criteria."
        )

    # --------------------------------------------------------
    # 5G. EMPIRICAL PERCENTILES
    # --------------------------------------------------------

    reference_count = global_eligible[
        COUNT_COL
    ].to_numpy()

    reference_genes = global_eligible[
        GENE_COL
    ].to_numpy()

    reference_complexity = global_eligible[
        "log10GenesPerUMI"
    ].dropna().to_numpy()

    matched["nCount_percentile"] = [
        calculate_percentile(value, reference_count)
        for value in matched[COUNT_COL]
    ]

    matched["nFeature_percentile"] = [
        calculate_percentile(value, reference_genes)
        for value in matched[GENE_COL]
    ]

    matched["complexity_percentile"] = [
        calculate_percentile(value, reference_complexity)
        for value in matched["log10GenesPerUMI"]
    ]

    # --------------------------------------------------------
    # 5H. SPECIES FRACTION GROUPS
    # --------------------------------------------------------

    matched["species_fraction_group"] = pd.cut(
        matched["sc5314_fraction"],
        bins=[0.80, 0.85, 0.90, 1.001],
        labels=["80-85%", "85-90%", "90-100%"],
        right=False
    )

    candidate_results.append(matched.copy())

    # --------------------------------------------------------
    # 5I. GLOBAL VS CANDIDATE SUMMARY
    # --------------------------------------------------------

    metric_definitions = {
        "nCount": COUNT_COL,
        "nFeature": GENE_COL,
        "complexity": "log10GenesPerUMI",
    }

    populations = {
        "global_100_30": global_eligible,
        "SC5314_candidates": matched,
    }

    for population_name, population in populations.items():

        for metric_name, column_name in metric_definitions.items():

            stats = describe_values(
                population[column_name]
            )

            summary_results.append({
                "sample": sample,
                "population": population_name,
                "metric": metric_name,
                **stats,
            })

    # --------------------------------------------------------
    # 5J. CANDIDATE GROUP SUMMARY
    # --------------------------------------------------------

    for group_name in [
        "80-85%",
        "85-90%",
        "90-100%",
    ]:

        group = matched[
            matched["species_fraction_group"] == group_name
        ]

        for metric_name, column_name in metric_definitions.items():

            stats = describe_values(
                group[column_name]
            )

            group_results.append({
                "sample": sample,
                "species_fraction_group": group_name,
                "metric": metric_name,
                **stats,
            })

    # --------------------------------------------------------
    # 5K. PRINT SAMPLE RESULTS
    # --------------------------------------------------------

    print("\nCandidate quality percentiles:")

    display_columns = [
        "barcode",
        "sc5314_fraction",
        COUNT_COL,
        "nCount_percentile",
        GENE_COL,
        "nFeature_percentile",
        "log10GenesPerUMI",
        "complexity_percentile",
        "species_fraction_group",
    ]

    print(
        matched[display_columns]
        .sort_values("nCount_percentile")
        .to_string(index=False)
    )


# ------------------------------------------------------------
# 6. COMBINE RESULTS
# ------------------------------------------------------------

candidate_df = pd.concat(
    candidate_results,
    ignore_index=True
)

summary_df = pd.DataFrame(summary_results)

group_df = pd.DataFrame(group_results)


# ------------------------------------------------------------
# 7. FINAL VALIDATION
# ------------------------------------------------------------

if len(candidate_df) != 54:
    raise ValueError(
        f"Expected 54 candidates, got {len(candidate_df)}."
    )

for sample, expected in expected_candidate_counts.items():

    observed = len(
        candidate_df[
            candidate_df["sample"] == sample
        ]
    )

    if observed != expected:
        raise ValueError(
            f"{sample}: expected {expected}, got {observed}."
        )

if candidate_df.duplicated(["sample", "barcode"]).any():
    raise ValueError(
        "Duplicate sample/barcode combinations in final results."
    )

if candidate_df[
    ["nCount_percentile", "nFeature_percentile"]
].isna().any().any():
    raise ValueError(
        "Missing nCount or nFeature percentiles."
    )


# ------------------------------------------------------------
# 8. SAVE OUTPUT FILES
# ------------------------------------------------------------

candidate_output = (
    OUTPUT_DIR / "candidate_quality_percentiles.tsv"
)

summary_output = (
    OUTPUT_DIR / "candidate_vs_global_quality_summary.tsv"
)

group_output = (
    OUTPUT_DIR / "candidate_quality_by_species_fraction.tsv"
)

candidate_df.to_csv(
    candidate_output,
    sep="\t",
    index=False
)

summary_df.to_csv(
    summary_output,
    sep="\t",
    index=False
)

group_df.to_csv(
    group_output,
    sep="\t",
    index=False
)


# ------------------------------------------------------------
# 9. FINAL REPORT
# ------------------------------------------------------------

print("\n" + "=" * 75)
print("GLOBAL VS CANDIDATE QUALITY SUMMARY")
print("=" * 75)

print(
    summary_df.round(3).to_string(index=False)
)

print("\n" + "=" * 75)
print("QUALITY BY SC5314 FRACTION GROUP")
print("=" * 75)

print(
    group_df.round(3).to_string(index=False)
)

print("\n" + "=" * 75)
print("VALIDATION PASSED")
print("=" * 75)

print("exp2s1: 23 candidates")
print("exp2s2: 31 candidates")
print("Total: 54 candidates")

print("\nOutput files:")
print(candidate_output)
print(summary_output)
print(group_output)

print("\nScript 111 completed successfully.")

