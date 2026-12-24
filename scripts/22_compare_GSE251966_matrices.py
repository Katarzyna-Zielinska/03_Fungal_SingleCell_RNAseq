#!/usr/bin/env python3
"""
Compare matrix.mtx and UniqueAndMult-Uniform.mtx
for GSE251966 exp1s1-exp1s3.

Reports species counts and fractions before and after
excluding 22 rDNA-associated features.

This is an independent QC analysis, not an exact reproduction
of the original authors' pipeline.
"""

import re
import numpy as np
import pandas as pd

from pathlib import Path
from scipy.io import mmread

BASE = Path("notebooks/Brettner et al yeast SPLiTseq data")
OUT = Path("results/GSE251966")

SAMPLES = ["exp1s1", "exp1s2", "exp1s3"]

MATRICES = [
    "matrix.mtx",
    "UniqueAndMult-Uniform.mtx",
]

RDNA_PATTERN = re.compile(
    r"RDN37|RDN25|RDN58|RDN18|RDN5|ITS1|ITS2|ETS1|ETS2",
    re.IGNORECASE,
)


def fraction(ca, sc):
    total = ca + sc
    return np.divide(
        ca,
        total,
        out=np.zeros(len(total), dtype=float),
        where=total > 0,
    )


def classify(ca_fraction, total):
    return np.where(
        total == 0,
        "no_signal",
        np.where(
            ca_fraction >= 0.80,
            "sc5314_dominant",
            np.where(
                ca_fraction <= 0.20,
                "sc288_dominant",
                "mixed_below_80pct",
            ),
        ),
    )


def analyze_sample(sample):
    raw = BASE / sample / "GeneFull" / "raw"

    features = pd.read_csv(
        raw / "features.tsv", sep="\t", header=None, dtype=str
    )
    barcodes = pd.read_csv(
        raw / "barcodes.tsv", header=None, dtype=str
    ).iloc[:, 0]
    filtered = pd.read_csv(
        raw / "filtered_barcodes.tsv", header=None, dtype=str
    ).iloc[:, 0]
    mapping = pd.read_csv(
        raw / "gene_species_id.csv",
        encoding="utf-8-sig",
        dtype=str,
    )

    gene_ids = features.iloc[:, 0].str.strip().to_numpy()
    species = mapping["species"].str.strip().to_numpy()

    if not np.array_equal(
        gene_ids, mapping["gene_id"].str.strip().to_numpy()
    ):
        raise ValueError(f"{sample}: feature mapping order mismatch")

    if barcodes.duplicated().any() or filtered.duplicated().any():
        raise ValueError(f"{sample}: duplicate barcode")

    if not set(filtered).issubset(set(barcodes)):
        raise ValueError(f"{sample}: filtered barcode missing from matrix")

    barcode_index = pd.Series(np.arange(len(barcodes)), index=barcodes)
    selected_idx = barcode_index.loc[filtered].to_numpy()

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

    result = pd.DataFrame({
        "sample": sample,
        "barcode": filtered.to_numpy(),
    })

    for filename in MATRICES:
        matrix_path = raw / filename
        if not matrix_path.is_file():
            raise FileNotFoundError(matrix_path)

        matrix = mmread(matrix_path).tocsr()

        if matrix.shape != (len(gene_ids), len(barcodes)):
            raise ValueError(f"{sample}/{filename}: matrix dimensions mismatch")

        selected = matrix[:, selected_idx]

        prefix = "unique_mult" if filename.startswith("Unique") else "unique"

        for scope, feature_mask in [
            ("all", np.ones(len(gene_ids), dtype=bool)),
            ("non_rDNA", ~rdna_mask),
            ("rDNA", rdna_mask),
        ]:
            ca_values = np.asarray(
                selected[ca_mask & feature_mask, :].sum(axis=0)
            ).ravel()

            sc_values = np.asarray(
                selected[sc_mask & feature_mask, :].sum(axis=0)
            ).ravel()

            total = ca_values + sc_values
            ca_fraction = fraction(ca_values, sc_values)
            sc_fraction = np.divide(
                sc_values,
                total,
                out=np.zeros(len(total), dtype=float),
                where=total > 0,
            )

            result[f"{prefix}_{scope}_sc5314_counts"] = ca_values
            result[f"{prefix}_{scope}_sc288_counts"] = sc_values
            result[f"{prefix}_{scope}_sc5314_fraction"] = ca_fraction
            result[f"{prefix}_{scope}_sc288_fraction"] = sc_fraction

            if scope in ("all", "non_rDNA"):
                result[f"{prefix}_{scope}_classification"] = classify(
                    ca_fraction, total
                )

        print(
            f"{sample}: {filename} processed; "
            f"matrix shape={matrix.shape}"
        )

    result["unique_classification_change"] = (
        result["unique_all_classification"]
        != result["unique_non_rDNA_classification"]
    )

    result["unique_mult_classification_change"] = (
        result["unique_mult_all_classification"]
        != result["unique_mult_non_rDNA_classification"]
    )

    result["classification_agreement_non_rDNA"] = (
        result["unique_non_rDNA_classification"]
        == result["unique_mult_non_rDNA_classification"]
    )

    return result


def main():
    OUT.mkdir(parents=True, exist_ok=True)

    per_barcode = pd.concat(
        [analyze_sample(sample) for sample in SAMPLES],
        ignore_index=True,
    )

    per_barcode_path = OUT / "matrix_comparison_per_barcode.tsv"
    per_barcode.to_csv(per_barcode_path, sep="\t", index=False)

    summary_rows = []

    for sample, group in per_barcode.groupby("sample", sort=False):
        for matrix_name, prefix in [
            ("matrix.mtx", "unique"),
            ("UniqueAndMult-Uniform.mtx", "unique_mult"),
        ]:
            for scope in ["all", "non_rDNA"]:
                col = f"{prefix}_{scope}_classification"
                counts = group[col].value_counts()

                summary_rows.append({
                    "sample": sample,
                    "matrix": matrix_name,
                    "scope": scope,
                    "barcode_count": len(group),
                    "sc288_dominant": int(counts.get("sc288_dominant", 0)),
                    "sc5314_dominant": int(counts.get("sc5314_dominant", 0)),
                    "mixed_below_80pct": int(counts.get("mixed_below_80pct", 0)),
                    "no_signal": int(counts.get("no_signal", 0)),
                })

        summary_rows.append({
            "sample": sample,
            "matrix": "matrix_comparison",
            "scope": "classification_change",
            "barcode_count": len(group),
            "sc288_dominant": np.nan,
            "sc5314_dominant": np.nan,
            "mixed_below_80pct": np.nan,
            "no_signal": np.nan,
            "unique_changed": int(group["unique_classification_change"].sum()),
            "unique_mult_changed": int(
                group["unique_mult_classification_change"].sum()
            ),
            "non_rDNA_agreement": int(
                group["classification_agreement_non_rDNA"].sum()
            ),
        })

    summary = pd.DataFrame(summary_rows)
    summary_path = OUT / "matrix_comparison_summary.tsv"
    summary.to_csv(summary_path, sep="\t", index=False)

    print("\n===== SUMMARY =====")
    print(summary.to_string(index=False))

    print("\n===== CLASSIFICATION AGREEMENT AFTER rDNA EXCLUSION =====")
    for sample, group in per_barcode.groupby("sample", sort=False):
        print(
            f"{sample}: "
            f"{group['classification_agreement_non_rDNA'].sum()}/"
            f"{len(group)} barcodeów zgodnych"
        )

    print(f"\nSaved: {per_barcode_path}")
    print(f"Saved: {summary_path}")


if __name__ == "__main__":
    main()
