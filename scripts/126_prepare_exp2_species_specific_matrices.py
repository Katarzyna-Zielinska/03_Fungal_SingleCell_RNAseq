#!/usr/bin/env python3

from pathlib import Path
import gzip
import sys

import numpy as np
import pandas as pd
from scipy.io import mmread, mmwrite
from scipy.sparse import csr_matrix

ROOT = Path.cwd()

RAW = ROOT / "data/raw/GSE251966"
GENE_MAP = ROOT / "notebooks/gene_species_id.csv"
SELECTION = (
    ROOT / "results/GSE251966/exp2_species_QC/gene_level_audit/"
    "script123_final_cell_selection/exp2_final_barcode_selection.tsv"
)
OUT = ROOT / "results/GSE251966/exp2_species_specific_matrices"

SAMPLES = ["exp2s1", "exp2s2"]

SETS = {
    "primary_A": {"A"},
    "extended_AB": {"A", "B"},
    "all_candidates_ABC": {"A", "B", "C"},
}

def read_gzip_lines(path):
    with gzip.open(path, "rt") as handle:
        return [line.rstrip("\n").split("\t")[0].split()[0]
                for line in handle]

def main():
    gene_map = pd.read_csv(GENE_MAP, dtype=str, encoding="utf-8-sig")
    gene_map["gene_id"] = gene_map["gene_id"].str.strip()
    gene_map["species"] = gene_map["species"].str.strip().str.lower()

    if gene_map["gene_id"].duplicated().any():
        raise ValueError("Duplicate gene IDs in gene mapping")

    sc5314_genes = set(
        gene_map.loc[gene_map["species"] == "sc5314", "gene_id"]
    )

    selection = pd.read_csv(SELECTION, sep="\t", dtype=str)

    required = {"sample", "barcode", "tier_short"}
    if not required.issubset(selection.columns):
        raise ValueError("Missing required selection columns")

    if selection.duplicated(["sample", "barcode"]).any():
        raise ValueError("Duplicate sample/barcode selection records")

    if set(selection["sample"]) != set(SAMPLES):
        raise ValueError("Unexpected sample labels in selection")

    if not set(selection["tier_short"]).issubset({"A", "B", "C"}):
        raise ValueError("Unexpected tier labels")

    OUT.mkdir(parents=True, exist_ok=True)
    validation = []

    for sample in SAMPLES:
        print(f"\nProcessing {sample}")

        folder = RAW / sample
        matrix_file = next(folder.glob("*UniqueAndMult-Uniform.mtx.gz"))
        features_file = next(folder.glob("*features.tsv.gz"))
        barcodes_file = next(folder.glob("*barcodes.tsv.gz"))

        genes = read_gzip_lines(features_file)
        barcodes = read_gzip_lines(barcodes_file)

        with gzip.open(matrix_file, "rb") as handle:
            matrix = mmread(handle).tocsr()

        if matrix.shape != (len(genes), len(barcodes)):
            raise ValueError(f"{sample}: matrix dimensions mismatch")

        if len(set(genes)) != len(genes):
            raise ValueError(f"{sample}: duplicate feature IDs")

        if len(set(barcodes)) != len(barcodes):
            raise ValueError(f"{sample}: duplicate barcodes")

        if not np.isfinite(matrix.data).all() or (matrix.data < 0).any():
            raise ValueError(f"{sample}: invalid matrix values")

        if not np.allclose(matrix.data, np.round(matrix.data)):
            raise ValueError(f"{sample}: non-integer values detected")

        gene_positions = [
            i for i, gene in enumerate(genes) if gene in sc5314_genes
        ]
        selected_genes = [genes[i] for i in gene_positions]

        if len(selected_genes) != 6524:
            raise ValueError(
                f"{sample}: expected 6524 SC5314 genes, "
                f"found {len(selected_genes)}"
            )

        sample_selection = selection[selection["sample"] == sample].copy()
        barcode_lookup = {barcode: i for i, barcode in enumerate(barcodes)}

        missing = sorted(set(sample_selection["barcode"]) - set(barcode_lookup))
        if missing:
            raise ValueError(f"{sample}: selected barcodes missing: {missing[:5]}")

        for set_name, tiers in SETS.items():
            subset = sample_selection[
                sample_selection["tier_short"].isin(tiers)
            ].copy()

            selected_barcodes = subset["barcode"].tolist()
            barcode_positions = [barcode_lookup[b] for b in selected_barcodes]

            submatrix = matrix[gene_positions, :][:, barcode_positions].tocsr()

            if submatrix.shape != (6524, len(selected_barcodes)):
                raise ValueError(f"{sample}/{set_name}: dimensions mismatch")

            if submatrix.nnz and (
                not np.isfinite(submatrix.data).all()
                or (submatrix.data < 0).any()
                or not np.allclose(submatrix.data, np.round(submatrix.data))
            ):
                raise ValueError(f"{sample}/{set_name}: invalid output counts")

            destination = OUT / set_name / sample
            destination.mkdir(parents=True, exist_ok=True)

            mmwrite(destination / "counts.mtx", submatrix)
            pd.Series(selected_genes).to_csv(
                destination / "genes.tsv",
                sep="\t", index=False, header=False
            )
            pd.Series(selected_barcodes).to_csv(
                destination / "barcodes.tsv",
                sep="\t", index=False, header=False
            )

            metadata_columns = [
                col for col in [
                    "sample", "barcode", "tier_short",
                    "final_selection_decision",
                    "selection_confidence_category",
                    "primary_analysis", "extended_analysis",
                    "requires_manual_review",
                    "sc5314_fraction", "sc288_fraction",
                    "total_non_rRNA_counts", "total_non_rRNA_genes"
                ] if col in subset.columns
            ]

            subset[metadata_columns].to_csv(
                destination / "metadata.tsv",
                sep="\t", index=False
            )

            validation.append({
                "sample": sample,
                "dataset": set_name,
                "barcodes": len(selected_barcodes),
                "genes": len(selected_genes),
                "matrix_rows": submatrix.shape[0],
                "matrix_columns": submatrix.shape[1],
                "nnz": submatrix.nnz,
                "total_counts": int(submatrix.sum()),
                "integer_counts": bool(
                    np.allclose(submatrix.data, np.round(submatrix.data))
                ),
            })

            print(
                f"{set_name}: {submatrix.shape}, "
                f"barcodes={len(selected_barcodes)}, "
                f"counts={int(submatrix.sum())}"
            )

    report = pd.DataFrame(validation)
    report.to_csv(OUT / "matrix_validation_summary.tsv", sep="\t", index=False)

    expected = {
        ("exp2s1", "primary_A"): 13,
        ("exp2s2", "primary_A"): 11,
        ("exp2s1", "extended_AB"): 20,
        ("exp2s2", "extended_AB"): 20,
        ("exp2s1", "all_candidates_ABC"): 23,
        ("exp2s2", "all_candidates_ABC"): 31,
    }

    for _, row in report.iterrows():
        key = (row["sample"], row["dataset"])
        if row["barcodes"] != expected[key] or row["genes"] != 6524:
            raise ValueError(f"Unexpected output dimensions: {key}")

    (OUT / "script126_validation.txt").write_text(
        "SCRIPT 126 — EXP2 SPECIES-SPECIFIC MATRICES\n"
        "All matrices contain SC5314 features only.\n"
        "Counts are raw integer counts; normalization not performed.\n\n"
        + report.to_string(index=False)
        + "\n\nOVERALL: PASS\n",
        encoding="utf-8"
    )

    print("\nOVERALL: PASS")
    print("Output:", OUT)

if __name__ == "__main__":
    main()
