#!/usr/bin/env python3

import re
import numpy as np
import pandas as pd

from pathlib import Path
from scipy.io import mmread

BASE = Path("notebooks/Brettner et al yeast SPLiTseq data")
SELECTED_FILE = Path("results/GSE251966/high_cross_species_signal_barcodes.tsv")
REFERENCE_FILE = Path("results/GSE251966/species_validation_per_barcode.tsv")

OUT_EXPR = Path(
    "results/GSE251966/selected_barcode_gene_expression_validated.tsv"
)
OUT_VALIDATION = Path(
    "results/GSE251966/selected_barcode_expression_validation_validated.tsv"
)

SAMPLES = ["exp1s1", "exp1s2", "exp1s3"]

RDNA_PATTERN = re.compile(
    r"RDN37|RDN25|RDN58|RDN18|RDN5|ITS1|ITS2|ETS1|ETS2",
    re.IGNORECASE,
)


def analyze_sample(sample, selected, reference):
    raw = BASE / sample / "GeneFull" / "raw"

    print(f"\nProcessing {sample}...")

    matrix = mmread(raw / "matrix.mtx").tocsc()

    features = pd.read_csv(
        raw / "features.tsv",
        sep="\t",
        header=None,
        dtype=str,
    )

    barcodes = pd.read_csv(
        raw / "barcodes.tsv",
        header=None,
        dtype=str,
    ).iloc[:, 0]

    filtered = pd.read_csv(
        raw / "filtered_barcodes.tsv",
        header=None,
        dtype=str,
    ).iloc[:, 0]

    mapping = pd.read_csv(
        raw / "gene_species_id.csv",
        encoding="utf-8-sig",
        dtype=str,
    )

    gene_ids = features.iloc[:, 0].str.strip().to_numpy()
    mapped_ids = mapping["gene_id"].str.strip().to_numpy()
    species = mapping["species"].str.strip().to_numpy()

    if matrix.shape != (len(gene_ids), len(barcodes)):
        raise ValueError(f"{sample}: matrix dimensions mismatch")

    if not np.array_equal(gene_ids, mapped_ids):
        raise ValueError(f"{sample}: feature mapping order mismatch")

    if not np.issubdtype(matrix.dtype, np.integer):
        raise TypeError(f"{sample}: expected integer matrix")

    if barcodes.duplicated().any():
        raise ValueError(f"{sample}: duplicate barcodes")

    if filtered.duplicated().any():
        raise ValueError(f"{sample}: duplicate filtered barcodes")

    ca_mask = species == "sc5314"
    sc_mask = species == "sc288"

    rdna_mask = np.array([
        bool(RDNA_PATTERN.search(gene)) for gene in gene_ids
    ])

    if ca_mask.sum() != 6524 or sc_mask.sum() != 6420:
        raise ValueError(f"{sample}: unexpected species feature counts")

    if rdna_mask.sum() != 22:
        raise ValueError(
            f"{sample}: expected 22 rDNA features, found {rdna_mask.sum()}"
        )

    barcode_index = pd.Series(
        np.arange(len(barcodes)),
        index=barcodes,
    )

    filtered_set = set(filtered)

    sample_selected = selected[selected["sample"] == sample].copy()

    missing = set(sample_selected["barcode"]) - filtered_set

    if missing:
        raise ValueError(
            f"{sample}: selected barcodes absent from filtered list: {missing}"
        )

    selected_idx = barcode_index.loc[
        sample_selected["barcode"]
    ].to_numpy()

    # Reproduce the species-specific calculations from script 21.
    ca_matrix = matrix[ca_mask & ~rdna_mask, :][:, selected_idx]
    sc_matrix = matrix[sc_mask & ~rdna_mask, :][:, selected_idx]

    ca_counts = np.asarray(ca_matrix.sum(axis=0)).ravel()
    sc_counts = np.asarray(sc_matrix.sum(axis=0)).ravel()

    ca_genes = np.asarray((ca_matrix > 0).sum(axis=0)).ravel()
    sc_genes = np.asarray((sc_matrix > 0).sum(axis=0)).ravel()

    total = ca_counts + sc_counts

    ca_fraction = np.divide(
        ca_counts,
        total,
        out=np.zeros(len(total), dtype=float),
        where=total > 0,
    )

    sc_fraction = np.divide(
        sc_counts,
        total,
        out=np.zeros(len(total), dtype=float),
        where=total > 0,
    )

    # Extract expression records for all nonzero features
    # in the selected barcodes, retaining rDNA and other features.
    expression_records = []

    for j, barcode in enumerate(sample_selected["barcode"]):
        column = matrix[:, selected_idx[j]].tocoo()

        for row, count in zip(column.row, column.data):
            record = {
                "sample": sample,
                "barcode": barcode,
                "gene_id": gene_ids[row],
                "species": species[row],
                "count": int(count),
                "is_rdna_feature": bool(rdna_mask[row]),
                "included_in_species_validation": bool(
                    (species[row] in ("sc288", "sc5314"))
                    and not rdna_mask[row]
                ),
            }

            if features.shape[1] > 1:
                record["feature_name"] = features.iloc[row, 1]

            if features.shape[1] > 2:
                record["feature_type"] = features.iloc[row, 2]

            expression_records.append(record)

    # Compare with both the selected-barcode table
    # and the original per-barcode validation table.
    ref_sample = reference[reference["sample"] == sample].copy()
    ref_sample = ref_sample.set_index("barcode")

    for j, (_, selected_row) in enumerate(sample_selected.iterrows()):
        barcode = selected_row["barcode"]

        if barcode not in ref_sample.index:
            raise ValueError(
                f"{sample}: {barcode} missing from reference validation"
            )

        ref_row = ref_sample.loc[barcode]

        checks = {
            "sc288_counts_match_selected": (
                int(sc_counts[j]) == int(selected_row["sc288_counts"])
            ),
            "sc5314_counts_match_selected": (
                int(ca_counts[j]) == int(selected_row["sc5314_counts"])
            ),
            "sc288_genes_match_selected": (
                int(sc_genes[j]) == int(selected_row["sc288_genes"])
            ),
            "sc5314_genes_match_selected": (
                int(ca_genes[j]) == int(selected_row["sc5314_genes"])
            ),
            "sc288_counts_match_script21": (
                int(sc_counts[j]) == int(ref_row["sc288_counts"])
            ),
            "sc5314_counts_match_script21": (
                int(ca_counts[j]) == int(ref_row["sc5314_counts"])
            ),
            "sc288_genes_match_script21": (
                int(sc_genes[j]) == int(ref_row["sc288_genes"])
            ),
            "sc5314_genes_match_script21": (
                int(ca_genes[j]) == int(ref_row["sc5314_genes"])
            ),
        }

        validation_records.append({
            "sample": sample,
            "barcode": barcode,
            "computed_sc288_counts": int(sc_counts[j]),
            "computed_sc5314_counts": int(ca_counts[j]),
            "computed_sc288_genes": int(sc_genes[j]),
            "computed_sc5314_genes": int(ca_genes[j]),
            "computed_sc288_fraction": float(sc_fraction[j]),
            "computed_sc5314_fraction": float(ca_fraction[j]),
            "rdna_features_excluded": int(rdna_mask.sum()),
            **checks,
            "all_checks_pass": all(checks.values()),
        })

    print(
        f"{sample}: {len(sample_selected)} selected barcodes; "
        f"{len(expression_records)} nonzero gene records"
    )

    return expression_records


validation_records = []

selected = pd.read_csv(SELECTED_FILE, sep="\t")
reference = pd.read_csv(REFERENCE_FILE, sep="\t")

required_columns = {
    "sample", "barcode", "sc288_counts", "sc5314_counts",
    "sc288_genes", "sc5314_genes",
}

if not required_columns.issubset(selected.columns):
    raise ValueError("Selected-barcode file is missing required columns")

if not required_columns.issubset(reference.columns):
    raise ValueError("Reference file is missing required columns")

if selected.duplicated(["sample", "barcode"]).any():
    raise ValueError("Duplicate sample/barcode combinations in selected file")

if len(selected) != 35:
    raise ValueError(f"Expected 35 selected barcodes, found {len(selected)}")

all_expression_records = []

for sample in SAMPLES:
    all_expression_records.extend(
        analyze_sample(sample, selected, reference)
    )

expression_df = pd.DataFrame(all_expression_records)
validation_df = pd.DataFrame(validation_records)

OUT_EXPR.parent.mkdir(parents=True, exist_ok=True)

expression_df.to_csv(OUT_EXPR, sep="\t", index=False)
validation_df.to_csv(OUT_VALIDATION, sep="\t", index=False)

print("\n=== VALIDATION SUMMARY ===")
print(validation_df["all_checks_pass"].value_counts(dropna=False))

print("\nFailed checks:")
failed = validation_df[~validation_df["all_checks_pass"]]

if len(failed):
    print(failed.to_string(index=False))
    raise SystemExit(
        "VALIDATION FAILED: do not use these expression results yet."
    )

print("\nAll 35 barcodes match the selected table and script 21.")
print(f"Expression table: {OUT_EXPR}")
print(f"Validation table: {OUT_VALIDATION}")
