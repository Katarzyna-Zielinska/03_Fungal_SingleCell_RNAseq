import pandas as pd
from pathlib import Path
from scipy.io import mmread

BASE = Path("notebooks/Brettner et al yeast SPLiTseq data")
OUT = Path("results/qc_GSE251966/dataset_inventory.tsv")

samples = [
    "exp1s1", "exp1s2", "exp1s3",
    "exp2s1", "exp2s2",
    "exp3s1", "exp3s2"
]

rows = []

for sample in samples:
    sample_dir = BASE / sample

    # exp2 ma osobne katalogi diploids/haploids,
    # ale sprawdzamy również, czy istnieje katalog raw na poziomie próbki.
    raw = sample_dir / "GeneFull/raw"

    if not raw.exists():
        rows.append({
            "sample": sample,
            "raw_directory": False,
            "matrix_mtx": False,
            "unique_mult_matrix": False,
            "features_tsv": False,
            "barcodes_tsv": False,
            "filtered_barcodes_tsv": False,
            "matrix_rows": None,
            "matrix_columns": None,
            "features_count": None,
            "barcodes_count": None,
            "filtered_barcodes_count": None,
            "dimensions_match": False,
            "filtered_barcodes_unique": None,
            "filtered_barcodes_in_matrix": None,
            "status": "NO_LOCAL_RAW_DIRECTORY"
        })
        continue

    files = {
        "matrix_mtx": raw / "matrix.mtx",
        "unique_mult_matrix": raw / "UniqueAndMult-Uniform.mtx",
        "features_tsv": raw / "features.tsv",
        "barcodes_tsv": raw / "barcodes.tsv",
        "filtered_barcodes_tsv": raw / "filtered_barcodes.tsv",
    }

    exists = {key: path.is_file() for key, path in files.items()}

    required = all(exists.values())

    if not required:
        rows.append({
            "sample": sample,
            "raw_directory": True,
            **exists,
            "matrix_rows": None,
            "matrix_columns": None,
            "features_count": None,
            "barcodes_count": None,
            "filtered_barcodes_count": None,
            "dimensions_match": False,
            "filtered_barcodes_unique": None,
            "filtered_barcodes_in_matrix": None,
            "status": "INCOMPLETE_RAW_FILES"
        })
        continue

    features = pd.read_csv(
        files["features_tsv"], sep="\t",
        header=None, dtype=str
    )

    barcodes = pd.read_csv(
        files["barcodes_tsv"], header=None, dtype=str
    ).iloc[:, 0].str.strip()

    filtered = pd.read_csv(
        files["filtered_barcodes_tsv"],
        header=None, dtype=str
    ).iloc[:, 0].str.strip()

    matrix = mmread(files["matrix_mtx"])

    n_rows, n_cols = matrix.shape

    dimensions_match = (
        n_rows == len(features) and
        n_cols == len(barcodes)
    )

    filtered_unique = filtered.is_unique
    filtered_in_matrix = filtered.isin(set(barcodes)).all()

    status = (
        "PASS" if (
            dimensions_match and
            filtered_unique and
            filtered_in_matrix
        ) else "CHECK"
    )

    rows.append({
        "sample": sample,
        "raw_directory": True,
        **exists,
        "matrix_rows": n_rows,
        "matrix_columns": n_cols,
        "features_count": len(features),
        "barcodes_count": len(barcodes),
        "filtered_barcodes_count": len(filtered),
        "dimensions_match": dimensions_match,
        "filtered_barcodes_unique": filtered_unique,
        "filtered_barcodes_in_matrix": filtered_in_matrix,
        "status": status
    })

result = pd.DataFrame(rows)
result.to_csv(OUT, sep="\t", index=False)

print(result.to_string(index=False))
print(f"\nZapisano raport: {OUT}")
