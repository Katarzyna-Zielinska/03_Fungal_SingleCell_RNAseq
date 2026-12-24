from pathlib import Path
import numpy as np
import pandas as pd
from scipy.io import mmread

BASE = Path("notebooks/Brettner et al yeast SPLiTseq data")

SAMPLES = ["exp1s1", "exp1s2", "exp1s3", "exp3s1", "exp3s2"]

MATRIX_FILES = [
    "matrix.mtx",
    "UniqueAndMult-Uniform.mtx",
]

results = []

for sample in SAMPLES:
    raw = BASE / sample / "GeneFull" / "raw"

    print(f"\n=== {sample} ===")

    features_file = raw / "features.tsv"
    barcodes_file = raw / "barcodes.tsv"

    features = pd.read_csv(
        features_file, sep="\t", header=None, dtype=str
    )
    barcodes = pd.read_csv(
        barcodes_file, sep="\t", header=None, dtype=str
    )

    n_features = len(features)
    n_barcodes = len(barcodes)

    print(f"Features: {n_features}")
    print(f"Barcodes: {n_barcodes}")
    print(f"Duplicate feature IDs: {features.iloc[:, 0].duplicated().sum()}")
    print(f"Duplicate barcodes: {barcodes.iloc[:, 0].duplicated().sum()}")

    sample_shapes = []

    for filename in MATRIX_FILES:
        matrix_file = raw / filename

        matrix = mmread(matrix_file).tocsr()

        values = matrix.data

        shape_ok = (
            matrix.shape[0] == n_features
            and matrix.shape[1] == n_barcodes
        )

        nonnegative = bool(np.all(values >= 0))
        finite = bool(np.all(np.isfinite(values)))
        integer_valued = bool(
            np.all(np.isclose(values, np.round(values), atol=1e-8))
        )

        nnz = int(matrix.nnz)
        total = float(matrix.sum())

        sample_shapes.append(matrix.shape)

        row = {
            "sample": sample,
            "matrix": filename,
            "n_features": n_features,
            "n_barcodes": n_barcodes,
            "matrix_rows": matrix.shape[0],
            "matrix_columns": matrix.shape[1],
            "shape_matches": shape_ok,
            "nnz": nnz,
            "total_counts": total,
            "nonnegative": nonnegative,
            "finite": finite,
            "integer_valued": integer_valued,
            "duplicate_feature_ids": int(
                features.iloc[:, 0].duplicated().sum()
            ),
            "duplicate_barcodes": int(
                barcodes.iloc[:, 0].duplicated().sum()
            ),
        }

        results.append(row)

        print(f"\n{filename}")
        print(f"  Shape: {matrix.shape}")
        print(f"  NNZ: {nnz}")
        print(f"  Total counts: {total:.2f}")
        print(f"  Dimensions match: {shape_ok}")
        print(f"  Nonnegative: {nonnegative}")
        print(f"  Finite: {finite}")
        print(f"  Integer-valued: {integer_valued}")

        del matrix

    if len(set(sample_shapes)) == 1:
        print("\nMatrix dimensions agree between both variants.")
    else:
        print("\nWARNING: Matrix dimensions differ!")

out_dir = Path("results/GSE251966/matrix_validation")
out_dir.mkdir(parents=True, exist_ok=True)

report = pd.DataFrame(results)

out_file = out_dir / "matrix_validation_summary.tsv"
report.to_csv(out_file, sep="\t", index=False)

print("\n=== FINAL VALIDATION ===")
print(report.to_string(index=False))

print(f"\nSaved: {out_file}")

if not report["shape_matches"].all():
    raise SystemExit("ERROR: Matrix dimensions do not match features/barcodes.")

if not report["nonnegative"].all() or not report["finite"].all():
    raise SystemExit("ERROR: Invalid matrix values detected.")

print("\nValidation completed.")
