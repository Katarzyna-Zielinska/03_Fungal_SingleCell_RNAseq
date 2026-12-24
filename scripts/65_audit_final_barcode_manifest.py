#!/usr/bin/env python3
"""
Project 3 — Script 65
Audit author-filtered barcodes and additional high-signal candidates.

The script does not modify source matrices or remove any barcode.
Author-filtered barcodes form the primary reference set.
Additional candidates are retained as a separate sensitivity set.
"""

from pathlib import Path
import pandas as pd
from scipy.io import mmread

BASE = Path("notebooks/Brettner et al yeast SPLiTseq data")
RESULTS = Path("results/GSE251966")
OUTDIR = RESULTS / "final_barcode_audit"

SAMPLES = ["exp1s1", "exp1s2", "exp1s3", "exp3s1", "exp3s2"]

SPECIES_FILE = RESULTS / "species_validation_per_barcode.tsv"
CANDIDATE_FILE = (
    RESULTS / "background_species_validation"
    / "exp1_background_species_validation.tsv"
)


def read_barcode_file(path):
    return pd.read_csv(
        path, sep="\t", header=None, dtype=str
    ).iloc[:, 0].str.strip()


def main():
    OUTDIR.mkdir(parents=True, exist_ok=True)

    species = pd.read_csv(SPECIES_FILE, sep="\t", dtype={"barcode": str})
    candidates = pd.read_csv(CANDIDATE_FILE, sep="\t", dtype={"barcode": str})

    required_species = {"sample", "barcode", "classification_80"}
    required_candidates = {"sample", "barcode", "classification_80"}

    if not required_species.issubset(species.columns):
        raise ValueError(
            f"Missing columns in species validation: "
            f"{required_species - set(species.columns)}"
        )

    if not required_candidates.issubset(candidates.columns):
        raise ValueError(
            f"Missing columns in candidate validation: "
            f"{required_candidates - set(candidates.columns)}"
        )

    species["barcode"] = species["barcode"].astype(str).str.strip()
    candidates["barcode"] = candidates["barcode"].astype(str).str.strip()

    manifest_parts = []
    summary_rows = []

    for sample in SAMPLES:
        raw = BASE / sample / "GeneFull" / "raw"

        matrix_path = raw / "matrix.mtx"
        barcodes_path = raw / "barcodes.tsv"
        filtered_path = raw / "filtered_barcodes.tsv"

        for path in [matrix_path, barcodes_path, filtered_path]:
            if not path.is_file():
                raise FileNotFoundError(path)

        matrix = mmread(matrix_path)
        all_barcodes = read_barcode_file(barcodes_path)
        author_barcodes = read_barcode_file(filtered_path)

        if matrix.shape[1] != len(all_barcodes):
            raise ValueError(
                f"{sample}: matrix/barcode dimension mismatch"
            )

        if all_barcodes.duplicated().any():
            raise ValueError(f"{sample}: duplicate raw barcodes")

        if author_barcodes.duplicated().any():
            raise ValueError(f"{sample}: duplicate filtered barcodes")

        missing_author = set(author_barcodes) - set(all_barcodes)
        if missing_author:
            raise ValueError(
                f"{sample}: {len(missing_author)} author barcodes "
                "are missing from raw matrix"
            )

        author_species = species[species["sample"] == sample].copy()
        candidate_sample = candidates[
            candidates["sample"] == sample
        ].copy()

        author_lookup = author_species.set_index("barcode")[
            "classification_80"
        ].to_dict()

        candidate_lookup = candidate_sample.set_index("barcode")[
            "classification_80"
        ].to_dict()

        # Primary reference set: author-filtered barcodes
        author_df = pd.DataFrame({
            "sample": sample,
            "barcode": author_barcodes,
            "set_type": "author_filtered",
            "analysis_role": "primary_reference",
        })

        author_df["species_classification"] = (
            author_df["barcode"].map(author_lookup)
        )

        # Additional candidates: separate sensitivity set
        candidate_df = pd.DataFrame({
            "sample": sample,
            "barcode": candidate_sample["barcode"].tolist(),
            "set_type": "additional_candidate",
            "analysis_role": "sensitivity_only",
        })

        candidate_df["species_classification"] = (
            candidate_df["barcode"].map(candidate_lookup)
        )

        # Check candidate barcodes are valid raw matrix barcodes
        missing_candidates = (
            set(candidate_df["barcode"]) - set(all_barcodes)
        )
        if missing_candidates:
            raise ValueError(
                f"{sample}: {len(missing_candidates)} candidates "
                "are missing from raw matrix"
            )

        overlap = set(author_df["barcode"]) & set(candidate_df["barcode"])
        if overlap:
            raise ValueError(
                f"{sample}: {len(overlap)} candidates overlap "
                "with author-filtered barcodes"
            )

        manifest_parts.extend([author_df, candidate_df])

        summary_rows.append({
            "sample": sample,
            "raw_matrix_barcodes": len(all_barcodes),
            "author_filtered_barcodes": len(author_df),
            "additional_candidates": len(candidate_df),
            "author_species_classified": int(
                author_df["species_classification"].notna().sum()
            ),
            "candidate_species_classified": int(
                candidate_df["species_classification"].notna().sum()
            ),
            "author_missing_from_raw": len(missing_author),
            "candidate_missing_from_raw": len(missing_candidates),
            "author_candidate_overlap": len(overlap),
            "matrix_features": matrix.shape[0],
        })

    manifest = pd.concat(manifest_parts, ignore_index=True)
    summary = pd.DataFrame(summary_rows)

    manifest_path = OUTDIR / "barcode_manifest.tsv"
    summary_path = OUTDIR / "barcode_audit_summary.tsv"

    manifest.to_csv(manifest_path, sep="\t", index=False)
    summary.to_csv(summary_path, sep="\t", index=False)

    print("\n=== BARCODE AUDIT SUMMARY ===")
    print(summary.to_string(index=False))

    print("\n=== MANIFEST COUNTS ===")
    print(
        manifest.groupby(["sample", "set_type"])
        .size()
        .unstack(fill_value=0)
        .to_string()
    )

    print("\n=== SPECIES CLASSIFICATION ===")
    print(
        manifest.groupby(
            ["sample", "set_type", "species_classification"],
            dropna=False
        ).size().to_string()
    )

    print("\nSaved:")
    print(manifest_path)
    print(summary_path)


if __name__ == "__main__":
    main()
