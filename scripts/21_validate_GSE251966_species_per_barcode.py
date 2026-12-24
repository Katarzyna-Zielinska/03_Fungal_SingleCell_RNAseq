#!/usr/bin/env python3
"""
Independent per-barcode species validation for GSE251966 exp1 replicates.

Uses integer STARsolo GeneFull matrices and filtered barcodes.
Excludes the same 22 rDNA-associated features as script 20.
This is not an exact reproduction of the authors' original algorithm.
"""

import re
import numpy as np
import pandas as pd

from pathlib import Path
from scipy.io import mmread

BASE = Path("notebooks/Brettner et al yeast SPLiTseq data")
OUT = Path("results/GSE251966/species_validation_per_barcode.tsv")

SAMPLES = ["exp1s1", "exp1s2", "exp1s3"]

RDNA_PATTERN = re.compile(
    r"RDN37|RDN25|RDN58|RDN18|RDN5|ITS1|ITS2|ETS1|ETS2",
    re.IGNORECASE,
)


def analyze_sample(sample):
    raw = BASE / sample / "GeneFull" / "raw"

    matrix = mmread(raw / "matrix.mtx").tocsr()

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
    mapped_ids = mapping["gene_id"].str.strip().to_numpy()
    species = mapping["species"].str.strip().to_numpy()

    if matrix.shape != (len(gene_ids), len(barcodes)):
        raise ValueError(f"{sample}: matrix dimensions mismatch")

    if not np.array_equal(gene_ids, mapped_ids):
        raise ValueError(f"{sample}: feature mapping order mismatch")

    if not np.issubdtype(matrix.dtype, np.integer):
        raise TypeError(f"{sample}: expected integer matrix")

    if barcodes.duplicated().any() or filtered.duplicated().any():
        raise ValueError(f"{sample}: duplicate barcodes")

    barcode_index = pd.Series(np.arange(len(barcodes)), index=barcodes)
    missing = set(filtered) - set(barcodes)

    if missing:
        raise ValueError(f"{sample}: {len(missing)} filtered barcodes missing")

    selected_idx = barcode_index.loc[filtered].to_numpy()

    ca_mask = species == "sc5314"
    sc_mask = species == "sc288"

    rdna_mask = np.array([
        bool(RDNA_PATTERN.search(gene)) for gene in gene_ids
    ])

    if ca_mask.sum() != 6524 or sc_mask.sum() != 6420:
        raise ValueError(f"{sample}: unexpected species feature counts")

    ca_matrix = matrix[ca_mask & ~rdna_mask, :][:, selected_idx]
    sc_matrix = matrix[sc_mask & ~rdna_mask, :][:, selected_idx]

    ca_counts = np.asarray(ca_matrix.sum(axis=0)).ravel()
    sc_counts = np.asarray(sc_matrix.sum(axis=0)).ravel()

    ca_genes = np.asarray((ca_matrix > 0).sum(axis=0)).ravel()
    sc_genes = np.asarray((sc_matrix > 0).sum(axis=0)).ravel()

    total = ca_counts + sc_counts

    ca_fraction = np.divide(
        ca_counts, total,
        out=np.zeros(len(total), dtype=float),
        where=total > 0,
    )

    sc_fraction = np.divide(
        sc_counts, total,
        out=np.zeros(len(total), dtype=float),
        where=total > 0,
    )

    classification = np.where(
        total == 0,
        "no_species_signal",
        np.where(
            sc_fraction >= 0.80,
            "sc288_dominant",
            np.where(
                ca_fraction >= 0.80,
                "sc5314_dominant",
                "mixed_below_80pct",
            ),
        ),
    )

    result = pd.DataFrame({
        "sample": sample,
        "barcode": filtered.to_numpy(),
        "sc288_counts": sc_counts.astype(np.int64),
        "sc5314_counts": ca_counts.astype(np.int64),
        "sc288_genes": sc_genes.astype(np.int64),
        "sc5314_genes": ca_genes.astype(np.int64),
        "species_counts": total.astype(np.int64),
        "sc288_fraction": sc_fraction,
        "sc5314_fraction": ca_fraction,
        "classification_80": classification,
        "rdna_features_excluded": int(rdna_mask.sum()),
    })

    print(
        f"{sample}: {len(result)} barcodes; "
        f"{(classification == 'sc288_dominant').sum()} sc288 dominant; "
        f"{(classification == 'sc5314_dominant').sum()} sc5314 dominant; "
        f"{(classification == 'mixed_below_80pct').sum()} mixed below 80%"
    )

    return result


def main():
    results = pd.concat(
        [analyze_sample(sample) for sample in SAMPLES],
        ignore_index=True,
    )

    OUT.parent.mkdir(parents=True, exist_ok=True)
    results.to_csv(OUT, sep="\t", index=False)

    summary = (
        results.groupby(["sample", "classification_80"])
        .size()
        .unstack(fill_value=0)
    )

    print("\n===== CLASSIFICATION SUMMARY =====")
    print(summary.to_string())

    print(f"\nSaved: {OUT}")


if __name__ == "__main__":
    main()
