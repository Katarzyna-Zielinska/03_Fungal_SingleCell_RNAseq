#!/usr/bin/env python3

from pathlib import Path
import re
import numpy as np
import pandas as pd
from scipy.io import mmread

BASE = Path("notebooks/Brettner et al yeast SPLiTseq data")

CANDIDATES_FILE = Path(
    "results/GSE251966/barcode_QC/non_rRNA_analysis/"
    "threshold_separation/high_signal_candidates_matrix_only.tsv"
)

OUT = Path("results/GSE251966/background_species_validation")

SAMPLES = ["exp1s1", "exp1s2", "exp1s3"]

RDNA_PATTERN = re.compile(
    r"RDN37|RDN25|RDN58|RDN18|RDN5|ITS1|ITS2|ETS1|ETS2",
    re.IGNORECASE
)


def analyze_sample(sample, candidates):

    raw = BASE / sample / "GeneFull" / "raw"

    matrix = mmread(raw / "matrix.mtx").tocsr()

    features = pd.read_csv(
        raw / "features.tsv",
        sep="\t",
        header=None,
        dtype=str
    )

    barcodes = pd.read_csv(
        raw / "barcodes.tsv",
        header=None,
        dtype=str
    ).iloc[:, 0].str.strip()

    mapping = pd.read_csv(
        raw / "gene_species_id.csv",
        encoding="utf-8-sig",
        dtype=str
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

    if mapping["gene_id"].duplicated().any():
        raise ValueError(f"{sample}: duplicate gene IDs in mapping")

    barcode_index = pd.Series(
        np.arange(len(barcodes)),
        index=barcodes
    )

    sample_candidates = candidates[
        candidates["sample"] == sample
    ].copy()

    candidate_barcodes = sample_candidates["barcode"].str.strip()

    missing = set(candidate_barcodes) - set(barcodes)

    if missing:
        raise ValueError(
            f"{sample}: {len(missing)} candidate barcodes absent from matrix"
        )

    selected_idx = barcode_index.loc[
        candidate_barcodes
    ].to_numpy()

    ca_mask = species == "sc5314"
    sc_mask = species == "sc288"

    rdna_mask = np.array([
        bool(RDNA_PATTERN.search(gene))
        for gene in gene_ids
    ])

    if ca_mask.sum() != 6524 or sc_mask.sum() != 6420:
        raise ValueError(f"{sample}: unexpected species feature counts")

    ca_matrix = matrix[
        ca_mask & ~rdna_mask, :
    ][:, selected_idx]

    sc_matrix = matrix[
        sc_mask & ~rdna_mask, :
    ][:, selected_idx]

    ca_counts = np.asarray(ca_matrix.sum(axis=0)).ravel()
    sc_counts = np.asarray(sc_matrix.sum(axis=0)).ravel()

    ca_genes = np.asarray(
        (ca_matrix > 0).sum(axis=0)
    ).ravel()

    sc_genes = np.asarray(
        (sc_matrix > 0).sum(axis=0)
    ).ravel()

    total = ca_counts + sc_counts

    ca_fraction = np.divide(
        ca_counts,
        total,
        out=np.zeros(len(total), dtype=float),
        where=total > 0
    )

    sc_fraction = np.divide(
        sc_counts,
        total,
        out=np.zeros(len(total), dtype=float),
        where=total > 0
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
                "mixed_below_80pct"
            )
        )
    )

    result = pd.DataFrame({
        "sample": sample,
        "barcode": candidate_barcodes.to_numpy(),
        "non_rRNA_counts_QC": sample_candidates[
            "non_rRNA_counts"
        ].to_numpy(),
        "non_rRNA_features_QC": sample_candidates[
            "n_non_rRNA_features"
        ].to_numpy(),
        "sc288_counts": sc_counts.astype(np.int64),
        "sc5314_counts": ca_counts.astype(np.int64),
        "sc288_genes": sc_genes.astype(np.int64),
        "sc5314_genes": ca_genes.astype(np.int64),
        "species_counts": total.astype(np.int64),
        "sc288_fraction": sc_fraction,
        "sc5314_fraction": ca_fraction,
        "classification_80": classification,
        "rdna_features_excluded": int(rdna_mask.sum())
    })

    print(
        f"{sample}: {len(result)} candidates; "
        f"{(classification == 'sc288_dominant').sum()} SC288 dominant; "
        f"{(classification == 'sc5314_dominant').sum()} SC5314 dominant; "
        f"{(classification == 'mixed_below_80pct').sum()} mixed"
    )

    return result


def main():

    candidates = pd.read_csv(
        CANDIDATES_FILE,
        sep="\t"
    )

    candidates = candidates[
        candidates["sample"].isin(SAMPLES)
    ].copy()

    results = pd.concat(
        [
            analyze_sample(sample, candidates)
            for sample in SAMPLES
        ],
        ignore_index=True
    )

    OUT.mkdir(parents=True, exist_ok=True)

    output_file = OUT / "exp1_background_species_validation.tsv"

    results.to_csv(
        output_file,
        sep="\t",
        index=False
    )

    summary = (
        results.groupby(["sample", "classification_80"])
        .size()
        .unstack(fill_value=0)
    )

    print("\n=== CLASSIFICATION SUMMARY ===")
    print(summary.to_string())

    print("\n=== VALIDATION RESULTS ===")
    print(
        results[
            [
                "sample",
                "barcode",
                "sc288_counts",
                "sc5314_counts",
                "sc288_genes",
                "sc5314_genes",
                "sc288_fraction",
                "sc5314_fraction",
                "classification_80"
            ]
        ].to_string(index=False)
    )

    print("\nSaved:", output_file)


if __name__ == "__main__":
    main()
