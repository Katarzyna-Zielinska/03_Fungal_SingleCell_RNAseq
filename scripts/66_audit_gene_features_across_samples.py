#!/usr/bin/env python3
"""
Project 3 — Script 66
Audit gene features across five GSE251966 samples.

Checks:
- matrix/features dimensional consistency
- feature ID uniqueness
- feature annotation consistency
- gene overlap and sample-specific features
- feature order consistency

No source matrices or annotations are modified.
"""

from pathlib import Path
import pandas as pd
from scipy.io import mmread

BASE = Path("notebooks/Brettner et al yeast SPLiTseq data")
RESULTS = Path("results/GSE251966")
OUTDIR = RESULTS / "gene_feature_audit"

SAMPLES = ["exp1s1", "exp1s2", "exp1s3", "exp3s1", "exp3s2"]


def read_features(path):
    df = pd.read_csv(
        path,
        sep="\t",
        header=None,
        dtype=str
    )

    if df.shape[1] < 1:
        raise ValueError(f"No feature columns found: {path}")

    if df.shape[1] < 3:
        raise ValueError(
            f"Expected at least 3 feature columns in {path}; "
            f"found {df.shape[1]}"
        )

    df = df.iloc[:, :3].copy()
    df.columns = ["gene_id", "gene_name", "feature_type"]

    for col in df.columns:
        df[col] = df[col].fillna("").str.strip()

    return df


def main():
    OUTDIR.mkdir(parents=True, exist_ok=True)

    feature_tables = {}
    summary_rows = []

    for sample in SAMPLES:
        raw = BASE / sample / "GeneFull" / "raw"
        matrix_path = raw / "matrix.mtx"
        features_path = raw / "features.tsv"

        if not matrix_path.is_file():
            raise FileNotFoundError(matrix_path)

        if not features_path.is_file():
            raise FileNotFoundError(features_path)

        matrix = mmread(matrix_path)
        features = read_features(features_path)

        if matrix.shape[0] != len(features):
            raise ValueError(
                f"{sample}: matrix has {matrix.shape[0]} rows, "
                f"but features.tsv has {len(features)} rows"
            )

        duplicate_ids = int(features["gene_id"].duplicated().sum())
        duplicate_names = int(features["gene_name"].duplicated().sum())

        if duplicate_ids:
            print(
                f"WARNING: {sample} has {duplicate_ids} duplicate gene IDs"
            )

        feature_tables[sample] = features

        summary_rows.append({
            "sample": sample,
            "matrix_features": matrix.shape[0],
            "features_rows": len(features),
            "unique_gene_ids": features["gene_id"].nunique(),
            "duplicate_gene_ids": duplicate_ids,
            "duplicate_gene_names": duplicate_names,
            "missing_gene_ids": int(
                (features["gene_id"] == "").sum()
            ),
            "missing_gene_names": int(
                (features["gene_name"] == "").sum()
            ),
            "feature_types": ";".join(
                sorted(features["feature_type"].unique())
            ),
        })

    # Compare feature IDs across samples
    id_sets = {
        sample: set(df["gene_id"])
        for sample, df in feature_tables.items()
    }

    common_ids = set.intersection(*id_sets.values())
    union_ids = set.union(*id_sets.values())

    overlap_rows = []
    for sample in SAMPLES:
        sample_ids = id_sets[sample]
        overlap_rows.append({
            "sample": sample,
            "n_features": len(sample_ids),
            "n_common_all_samples": len(sample_ids & common_ids),
            "n_not_in_all_samples": len(sample_ids - common_ids),
            "n_unique_to_sample": len(
                sample_ids - set.union(
                    *(id_sets[s] for s in SAMPLES if s != sample)
                )
            ),
        })

    # Build a union annotation table, preserving the first observed annotation.
    annotation_rows = []
    for sample in SAMPLES:
        df = feature_tables[sample].copy()
        df["sample"] = sample
        annotation_rows.append(df)

    all_annotations = pd.concat(annotation_rows, ignore_index=True)

    annotation_consistency = (
        all_annotations.groupby("gene_id")
        .agg(
            n_samples=("sample", "nunique"),
            n_gene_names=("gene_name", "nunique"),
            n_feature_types=("feature_type", "nunique"),
            gene_names=("gene_name", lambda x: ";".join(sorted(set(x)))),
            feature_types=(
                "feature_type",
                lambda x: ";".join(sorted(set(x)))
            ),
        )
        .reset_index()
    )

    annotation_consistency["annotation_consistent"] = (
        (annotation_consistency["n_gene_names"] == 1)
        & (annotation_consistency["n_feature_types"] == 1)
    )

    # Compare exact gene order with the first sample.
    reference_sample = SAMPLES[0]
    reference_ids = feature_tables[reference_sample]["gene_id"].tolist()

    order_rows = []
    for sample in SAMPLES:
        ids = feature_tables[sample]["gene_id"].tolist()
        same_order = ids == reference_ids

        same_set = set(ids) == set(reference_ids)

        order_rows.append({
            "sample": sample,
            "same_gene_set_as_reference": same_set,
            "same_gene_order_as_reference": same_order,
            "reference_sample": reference_sample,
        })

    # Write outputs
    summary = pd.DataFrame(summary_rows)
    overlap = pd.DataFrame(overlap_rows)
    order = pd.DataFrame(order_rows)

    summary.to_csv(
        OUTDIR / "gene_feature_sample_summary.tsv",
        sep="\t",
        index=False
    )

    overlap.to_csv(
        OUTDIR / "gene_feature_overlap_summary.tsv",
        sep="\t",
        index=False
    )

    order.to_csv(
        OUTDIR / "gene_feature_order_comparison.tsv",
        sep="\t",
        index=False
    )

    annotation_consistency.to_csv(
        OUTDIR / "gene_annotation_consistency.tsv",
        sep="\t",
        index=False
    )

    pd.DataFrame({"gene_id": sorted(common_ids)}).to_csv(
        OUTDIR / "genes_common_to_all_samples.tsv",
        sep="\t",
        index=False
    )

    pd.DataFrame({"gene_id": sorted(union_ids)}).to_csv(
        OUTDIR / "genes_union_all_samples.tsv",
        sep="\t",
        index=False
    )

    # Sample-specific gene IDs
    specific_rows = []
    for sample in SAMPLES:
        other_ids = set.union(
            *(id_sets[s] for s in SAMPLES if s != sample)
        )
        for gene_id in sorted(id_sets[sample] - other_ids):
            specific_rows.append({
                "sample": sample,
                "gene_id": gene_id,
            })

    pd.DataFrame(
        specific_rows,
        columns=["sample", "gene_id"]
    ).to_csv(
        OUTDIR / "sample_specific_gene_ids.tsv",
        sep="\t",
        index=False
    )

    print("\n=== SAMPLE FEATURE SUMMARY ===")
    print(summary.to_string(index=False))

    print("\n=== FEATURE OVERLAP ===")
    print(overlap.to_string(index=False))

    print("\n=== GENE ORDER COMPARISON ===")
    print(order.to_string(index=False))

    print("\n=== ANNOTATION CONSISTENCY ===")
    print(
        annotation_consistency[
            "annotation_consistent"
        ].value_counts(dropna=False).to_string()
    )

    print("\n=== TOTALS ===")
    print(f"Genes common to all samples: {len(common_ids)}")
    print(f"Genes in union of samples: {len(union_ids)}")
    print(
        "Genes with inconsistent annotations:",
        int((~annotation_consistency["annotation_consistent"]).sum())
    )

    print("\nSaved reports to:")
    print(OUTDIR)


if __name__ == "__main__":
    main()
