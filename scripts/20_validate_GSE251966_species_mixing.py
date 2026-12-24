#!/usr/bin/env python3
"""
GSE251966: validation of potential interspecies barcode mixing.

Uses integer STARsolo GeneFull matrices and author-filtered barcodes.
This is an independent analysis, not an exact reproduction of the
authors' original species-assignment algorithm.
"""

import re
import numpy as np
import pandas as pd

from pathlib import Path
from scipy.io import mmread

BASE = Path("notebooks/Brettner et al yeast SPLiTseq data")
OUT = Path("results/GSE251966/species_mixing_summary.tsv")

SAMPLES = ["exp1s1", "exp1s2", "exp1s3"]
THRESHOLDS = [0.10, 0.15, 0.20]

RDNA_PATTERN = re.compile(
    r"RDN37|RDN25|RDN58|RDN18|RDN5|ITS1|ITS2|ETS1|ETS2",
    re.IGNORECASE,
)


def analyze_sample(sample):
    raw = BASE / sample / "GeneFull" / "raw"

    required = [
        raw / "matrix.mtx",
        raw / "features.tsv",
        raw / "barcodes.tsv",
        raw / "filtered_barcodes.tsv",
        raw / "gene_species_id.csv",
    ]
    for path in required:
        if not path.is_file():
            raise FileNotFoundError(path)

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
    species = mapping["species"].to_numpy()

    if matrix.shape != (len(gene_ids), len(barcodes)):
        raise ValueError(f"{sample}: matrix dimensions do not match metadata")

    if not np.array_equal(gene_ids, mapped_ids):
        raise ValueError(f"{sample}: feature and species-map order differs")

    if not np.issubdtype(matrix.dtype, np.integer):
        raise TypeError(f"{sample}: matrix is not integer-valued")

    if barcodes.duplicated().any() or filtered.duplicated().any():
        raise ValueError(f"{sample}: duplicate barcode identifiers")

    barcode_index = pd.Series(np.arange(len(barcodes)), index=barcodes)

    missing = set(filtered) - set(barcodes)
    if missing:
        raise ValueError(
            f"{sample}: {len(missing)} filtered barcodes absent from matrix"
        )

    selected_idx = barcode_index.loc[filtered].to_numpy()

    ca_mask = species == "sc5314"
    sc_mask = species == "sc288"
    rdna_mask = np.array(
        [bool(RDNA_PATTERN.search(gene)) for gene in gene_ids]
    )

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
        ca_counts,
        total,
        out=np.zeros(len(total), dtype=float),
        where=total > 0,
    )

    rows = []

    for threshold in THRESHOLDS:
        mixed = (
            (ca_fraction > threshold)
            & (ca_fraction < 1 - threshold)
        )

        rows.append({
            "sample": sample,
            "metric": f"mixed_{int(threshold * 100)}pct",
            "threshold": threshold,
            "cells_total": len(filtered),
            "cells_positive_both_species": int(
                ((ca_counts > 0) & (sc_counts > 0)).sum()
            ),
            "cells_selected": int(mixed.sum()),
            "percentage": 100 * mixed.mean(),
            "rdna_features_excluded": int(rdna_mask.sum()),
        })

    robust = (
        (ca_fraction > 0.15)
        & (ca_fraction < 0.85)
        & (ca_counts >= 20)
        & (sc_counts >= 20)
        & (ca_genes >= 10)
        & (sc_genes >= 10)
    )

    rows.append({
        "sample": sample,
        "metric": "robust_mixed",
        "threshold": 0.15,
        "cells_total": len(filtered),
        "cells_positive_both_species": int(
            ((ca_counts > 0) & (sc_counts > 0)).sum()
        ),
        "cells_selected": int(robust.sum()),
        "percentage": 100 * robust.mean(),
        "rdna_features_excluded": int(rdna_mask.sum()),
    })

    print(
        f"{sample}: {len(filtered)} cells; "
        f"{int(robust.sum())} robust mixed candidates"
    )

    return rows


def main():
    results = []

    for sample in SAMPLES:
        results.extend(analyze_sample(sample))

    summary = pd.DataFrame(results)

    totals = []
    for metric, group in summary.groupby("metric", sort=False):
        cells_total = int(group["cells_total"].sum())
        cells_selected = int(group["cells_selected"].sum())

        totals.append({
            "sample": "ALL",
            "metric": metric,
            "threshold": group["threshold"].iloc[0],
            "cells_total": cells_total,
            "cells_positive_both_species": int(
                group["cells_positive_both_species"].sum()
            ),
            "cells_selected": cells_selected,
            "percentage": 100 * cells_selected / cells_total,
            "rdna_features_excluded": int(
                group["rdna_features_excluded"].max()
            ),
        })

    summary = pd.concat(
        [summary, pd.DataFrame(totals)],
        ignore_index=True,
    )

    OUT.parent.mkdir(parents=True, exist_ok=True)
    summary.to_csv(OUT, sep="\t", index=False)

    print("\n===== SUMMARY =====")
    print(
        summary[summary["sample"] == "ALL"][
            ["metric", "cells_total", "cells_selected", "percentage"]
        ].to_string(index=False)
    )
    print(f"\nSaved: {OUT}")


if __name__ == "__main__":
    main()
