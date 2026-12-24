import pandas as pd
from pathlib import Path
from scipy.io import mmread

base = Path("notebooks/Brettner et al yeast SPLiTseq data")
selected_file = Path("results/GSE251966/high_cross_species_signal_barcodes.tsv")
out = Path("results/GSE251966")

selected = pd.read_csv(selected_file, sep="\t")

expression_records = []
validation_records = []

for sample in sorted(selected["sample"].unique()):

    raw = base / sample / "GeneFull" / "raw"

    matrix_file = raw / "matrix.mtx"
    features_file = raw / "features.tsv"
    barcodes_file = raw / "barcodes.tsv"

    print(f"\nProcessing {sample}")

    features = pd.read_csv(
        features_file,
        sep="\t",
        header=None,
        names=["feature_id", "feature_name", "feature_type"]
    )

    barcodes = pd.read_csv(
        barcodes_file,
        sep="\t",
        header=None,
        names=["barcode"]
    )

    matrix = mmread(matrix_file).tocsc()

    if matrix.shape != (len(features), len(barcodes)):
        raise ValueError(
            f"Dimension mismatch in {sample}: "
            f"matrix={matrix.shape}, "
            f"features={len(features)}, "
            f"barcodes={len(barcodes)}"
        )

    barcode_to_index = {
        barcode: i for i, barcode in enumerate(barcodes["barcode"])
    }

    sample_selected = selected[
        selected["sample"] == sample
    ]

    for _, cell in sample_selected.iterrows():

        barcode = cell["barcode"]

        if barcode not in barcode_to_index:
            raise ValueError(
                f"Barcode {barcode} not found in {sample}"
            )

        col_idx = barcode_to_index[barcode]
        cell_data = matrix.getcol(col_idx).tocoo()

        detected = 0
        species_counts = {
            "S_cerevisiae": 0,
            "C_albicans": 0,
            "other": 0
        }

        for row_idx, count in zip(
            cell_data.row,
            cell_data.data
        ):

            if count == 0:
                continue

            feature_id = str(features.iloc[row_idx]["feature_id"])
            feature_name = str(features.iloc[row_idx]["feature_name"])

            if feature_id.startswith("W5Q"):
                species = "C_albicans"
            elif feature_id.startswith("Y"):
                species = "S_cerevisiae"
            else:
                species = "other"

            is_rrna = (
                feature_id.startswith((
                    "RDN37", "RDN25", "RDN58", "RDN18",
                    "RDN5-", "ITS1", "ITS2", "ETS1",
                    "ETS2", "Q0020", "Q0158"
                ))
            )

            expression_records.append({
                "sample": sample,
                "barcode": barcode,
                "feature_id": feature_id,
                "feature_name": feature_name,
                "species": species,
                "count": count,
                "is_rrna_mask_feature": is_rrna
            })

            detected += 1
            species_counts[species] += count

        validation_records.append({
            "sample": sample,
            "barcode": barcode,
            "matrix_detected_features": detected,
            "matrix_sc288_counts": species_counts["S_cerevisiae"],
            "matrix_sc5314_counts": species_counts["C_albicans"],
            "matrix_other_counts": species_counts["other"]
        })

expression = pd.DataFrame(expression_records)
validation = pd.DataFrame(validation_records)

expression.to_csv(
    out / "selected_barcode_gene_expression.tsv",
    sep="\t",
    index=False
)

validation.to_csv(
    out / "selected_barcode_expression_validation.tsv",
    sep="\t",
    index=False
)

print("\nExtraction summary:")
print(
    expression.groupby(["sample", "species"])
    .agg(
        detected_gene_records=("feature_id", "size"),
        total_counts=("count", "sum")
    )
    .to_string()
)

print("\nValidation:")
print(validation.to_string(index=False))

print("\nFiles saved:")
print(out / "selected_barcode_gene_expression.tsv")
print(out / "selected_barcode_expression_validation.tsv")
