from pathlib import Path
import pandas as pd
import numpy as np

BASE = Path("results/GSE251966/exp2_species_QC")
GENE_AUDIT = BASE / "gene_level_audit"

INTEGRATED = (
    GENE_AUDIT / "final_candidate_classification" /
    "final_barcode_integrated_audit" /
    "exp2_integrated_barcode_audit.tsv"
)

COOCCURRENCE = (
    GENE_AUDIT / "script114_single_barcode_cooccurrence" /
    "per_barcode_three_gene_cooccurrence.tsv"
)

CROSS_SPECIES = (
    GENE_AUDIT / "script113_cross_species_signal_audit" /
    "per_barcode_cross_species_signal.tsv"
)

ADDITIONAL = (
    GENE_AUDIT / "script115_triple_positive_additional_genes" /
    "triple_positive_barcode_additional_signal.tsv"
)

QC_FILES = {
    "exp2s1": BASE / "exp2s1_barcode_QC.tsv",
    "exp2s2": BASE / "exp2s2_barcode_QC.tsv",
}

OUT = GENE_AUDIT / "script122_final_candidate_QC"
OUT.mkdir(parents=True, exist_ok=True)


def read_table(path):
    if not path.exists():
        raise FileNotFoundError(path)
    return pd.read_csv(path, sep="\t")


def check_unique(df, name):
    duplicated = df.duplicated(["sample", "barcode"]).sum()
    if duplicated:
        raise ValueError(
            f"{name}: {duplicated} duplicated sample/barcode keys"
        )


# --------------------------------------------------
# 1. Load candidate-level tables
# --------------------------------------------------

integrated = read_table(INTEGRATED)
cooccurrence = read_table(COOCCURRENCE)
cross = read_table(CROSS_SPECIES)
additional = read_table(ADDITIONAL)

for name, df in [
    ("integrated", integrated),
    ("cooccurrence", cooccurrence),
    ("cross_species", cross),
    ("additional", additional),
]:
    check_unique(df, name)

if len(integrated) != 54:
    raise ValueError("Expected 54 integrated candidates")

if len(cooccurrence) != 54:
    raise ValueError("Expected 54 cooccurrence records")

# --------------------------------------------------
# 2. Use cooccurrence table as the candidate base
# --------------------------------------------------

key = ["sample", "barcode"]

candidate = cooccurrence.copy()

# Verify that the integrated audit describes
# exactly the same candidate population.
comparison = candidate[key].merge(
    integrated[key],
    on=key,
    how="outer",
    indicator=True
)

if not comparison["_merge"].eq("both").all():
    raise ValueError(
        "Candidate sets differ between integrated "
        "and cooccurrence tables"
    )

# --------------------------------------------------
# 3. Attach global barcode QC values
# --------------------------------------------------

qc_frames = []

for sample, path in QC_FILES.items():
    qc = read_table(path)
    qc["sample"] = sample
    qc_frames.append(qc)

qc_all = pd.concat(qc_frames, ignore_index=True)

check_unique(qc_all, "combined_QC")

candidate = candidate.merge(
    qc_all,
    on=key,
    how="left",
    suffixes=("", "_globalQC"),
    validate="one_to_one"
)

qc_columns = [
    "sc288_non_rRNA_counts_globalQC",
    "sc288_non_rRNA_genes_globalQC",
    "sc5314_non_rRNA_counts_globalQC",
    "sc5314_non_rRNA_genes_globalQC",
    "total_non_rRNA_counts_globalQC",
    "total_non_rRNA_genes_globalQC",
    "sc288_fraction_globalQC",
    "sc5314_fraction_globalQC",
]

missing_qc = candidate[qc_columns].isna().any(axis=1).sum()

if missing_qc:
    raise ValueError(
        f"{missing_qc} candidates missing global QC values"
    )

# Verify duplicated metrics between candidate and global QC.
metric_pairs = [
    ("sc288_non_rRNA_counts", "sc288_non_rRNA_counts_globalQC"),
    ("sc288_non_rRNA_genes", "sc288_non_rRNA_genes_globalQC"),
    ("sc5314_non_rRNA_counts", "sc5314_non_rRNA_counts_globalQC"),
    ("sc5314_non_rRNA_genes", "sc5314_non_rRNA_genes_globalQC"),
    ("total_non_rRNA_counts", "total_non_rRNA_counts_globalQC"),
    ("total_non_rRNA_genes", "total_non_rRNA_genes_globalQC"),
    ("sc288_fraction", "sc288_fraction_globalQC"),
    ("sc5314_fraction", "sc5314_fraction_globalQC"),
]

metric_differences = {}

for original, global_col in metric_pairs:
    difference = (
        candidate[original].astype(float)
        - candidate[global_col].astype(float)
    ).abs()

    metric_differences[original] = int(
        (difference > 1e-9).sum()
    )

if any(metric_differences.values()):
    raise ValueError(
        f"Candidate/global QC disagreement: {metric_differences}"
    )

# --------------------------------------------------
# 4. Attach cross-species audit
# --------------------------------------------------

cross_columns = [
    "sample",
    "barcode",
    "partial_BLAST_gene_counts",
    "partial_BLAST_genes_detected",
    "other_variant_C_counts",
    "other_variant_C_genes",
    "variant_C_count_difference",
    "variant_C_gene_difference",
]

candidate = candidate.merge(
    cross[cross_columns],
    on=key,
    how="left",
    validate="one_to_one"
)

if candidate["variant_C_count_difference"].isna().any():
    raise ValueError("Missing cross-species validation records")

# --------------------------------------------------
# 5. Attach additional gene audit
# --------------------------------------------------

additional_columns = [
    "sample",
    "barcode",
    "additional_total_counts",
    "additional_unique_genes",
    "additional_protein_coding_counts",
    "additional_protein_coding_genes",
    "additional_rDNA_overlap_counts",
    "additional_noncoding_counts",
]

candidate = candidate.merge(
    additional[additional_columns],
    on=key,
    how="left",
    validate="one_to_one"
)

candidate["triple_positive_additional_audit_available"] = (
    candidate["additional_total_counts"].notna()
)

# Missing here means not audited by script115,
# not zero expression.
# --------------------------------------------------
# 6. Calculate descriptive QC indicators
# --------------------------------------------------

candidate["log10GenesPerUMI"] = np.where(
    (candidate["total_non_rRNA_counts"] > 1)
    & (candidate["total_non_rRNA_genes"] > 0),
    np.log10(candidate["total_non_rRNA_genes"])
    / np.log10(candidate["total_non_rRNA_counts"]),
    np.nan
)

candidate["SC288_variant_C_fraction"] = np.where(
    candidate["sc288_non_rRNA_counts"] > 0,
    candidate["variant_C_counts"]
    / candidate["sc288_non_rRNA_counts"],
    np.nan
)

candidate["three_target_genes_detected"] = (
    candidate["three_target_genes_detected"]
    .fillna(0)
    .astype(int)
)

# --------------------------------------------------
# 7. Descriptive candidate grouping
# --------------------------------------------------

candidate["SC5314_fraction_group"] = pd.cut(
    candidate["sc5314_fraction"],
    bins=[0.80, 0.85, 0.90, 1.000001],
    labels=["80-85%", "85-90%", "90-100%"],
    right=False
)

candidate["initial_QC_pass"] = (
    (candidate["total_non_rRNA_counts"] >= 100)
    & (candidate["total_non_rRNA_genes"] >= 30)
    & (candidate["sc5314_fraction"] >= 0.80)
)

# This is a descriptive flag, not a doublet diagnosis.
candidate["both_species_detected"] = (
    (candidate["sc288_non_rRNA_genes"] > 0)
    & (candidate["sc5314_non_rRNA_genes"] > 0)
)

# --------------------------------------------------
# 8. Validation
# --------------------------------------------------

if len(candidate) != 54:
    raise ValueError("Final table does not contain 54 candidates")

if candidate[key].duplicated().any():
    raise ValueError("Duplicate candidates in final table")

if not candidate["initial_QC_pass"].all():
    raise ValueError("Some candidates fail initial QC criteria")

if candidate["variant_C_count_difference"].ne(0).any():
    raise ValueError("Cross-species count validation failed")

if candidate["variant_C_gene_difference"].ne(0).any():
    raise ValueError("Cross-species gene validation failed")

if candidate["script102_count_difference"].ne(0).any():
    raise ValueError("Script102 count validation failed")

if candidate["script102_gene_difference"].ne(0).any():
    raise ValueError("Script102 gene validation failed")

# --------------------------------------------------
# 9. Save outputs
# --------------------------------------------------

candidate = candidate.sort_values(
    ["sample", "sc5314_fraction", "barcode"],
    ascending=[True, False, True]
)

final_path = OUT / "exp2_final_candidate_QC_table.tsv"
candidate.to_csv(final_path, sep="\t", index=False)

sample_summary = (
    candidate.groupby("sample", observed=True)
    .agg(
        candidates=("barcode", "count"),
        median_nCount=("total_non_rRNA_counts", "median"),
        median_nFeature=("total_non_rRNA_genes", "median"),
        median_complexity=("log10GenesPerUMI", "median"),
        median_SC5314_fraction=("sc5314_fraction", "median"),
        median_SC288_counts=("sc288_non_rRNA_counts", "median"),
        median_variant_C_counts=("variant_C_counts", "median"),
        triple_positive=("all_three_detected", "sum"),
        both_species_detected=("both_species_detected", "sum"),
    )
    .reset_index()
)

sample_summary.to_csv(
    OUT / "exp2_final_candidate_QC_sample_summary.tsv",
    sep="\t",
    index=False
)

confidence_summary = (
    candidate.groupby(
        ["sample", "signal_confidence"],
        observed=True
    )
    .size()
    .reset_index(name="barcode_count")
)

confidence_summary.to_csv(
    OUT / "exp2_final_candidate_confidence_summary.tsv",
    sep="\t",
    index=False
)

validation = [
    "SCRIPT 122 VALIDATION",
    "---------------------",
    f"Final candidate rows: {len(candidate)}",
    f"Unique sample/barcode pairs: {candidate[key].drop_duplicates().shape[0]}",
    f"Missing global QC records: {missing_qc}",
    f"Triple-positive additional audit records: "
    f"{candidate['triple_positive_additional_audit_available'].sum()}",
    f"Candidates passing initial QC: {candidate['initial_QC_pass'].sum()}",
    f"Candidates with both species detected: "
    f"{candidate['both_species_detected'].sum()}",
    "",
    "Metric differences between candidate and global QC:",
]

for metric, count in metric_differences.items():
    validation.append(f"{metric}: {count}")

validation.extend([
    "",
    "Cross-species validation differences: 0",
    "Script102 count/gene validation differences: 0",
    "Output files:",
    str(final_path),
    str(OUT / "exp2_final_candidate_QC_sample_summary.tsv"),
    str(OUT / "exp2_final_candidate_confidence_summary.tsv"),
])

(OUT / "script122_validation.txt").write_text(
    "\n".join(validation) + "\n",
    encoding="utf-8"
)

print("\n".join(validation))
print("\nSAMPLE SUMMARY")
print(sample_summary.to_string(index=False))
print("\nCONFIDENCE SUMMARY")
print(confidence_summary.to_string(index=False))
