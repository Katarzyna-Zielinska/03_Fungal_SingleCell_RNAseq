from pathlib import Path
import gzip
import re

import numpy as np
import pandas as pd
from scipy.io import mmread

BASE = Path("data/raw/GSE251966")
QC = Path("results/GSE251966/exp2_species_QC")
OUT = QC / "gene_level_audit"
OUT.mkdir(parents=True, exist_ok=True)

SPECIES_MAP = Path("notebooks/gene_species_id.csv")

samples = {
    "exp2s1": "GSM7990656_exp2s1",
    "exp2s2": "GSM7990657_exp2s2",
}

# Te same cechy rRNA wykluczaliśmy w poprzednich analizach.
rRNA_pattern = re.compile(
    r"RDN37|RDN25|RDN58|RDN18|RDN5|ITS1|ITS2|ETS1|ETS2",
    flags=re.IGNORECASE
)

species_map = pd.read_csv(SPECIES_MAP)

print("Species mapping columns:")
print(species_map.columns.tolist())

for sample, prefix in samples.items():

    print("\n" + "=" * 70)
    print(sample)
    print("=" * 70)

    folder = BASE / sample

    matrix_path = folder / f"{prefix}_UniqueAndMult-Uniform.mtx.gz"
    barcode_path = folder / f"{prefix}_barcodes.tsv.gz"
    feature_path = folder / f"{prefix}_features.tsv.gz"

    candidate_path = (
        QC / "threshold_analysis" /
        f"{sample}_sc5314_candidates_100_30.tsv"
    )

    candidates = pd.read_csv(candidate_path, sep="\t")

    # Odczyt barcode'ów i genów w oryginalnej kolejności macierzy.
    with gzip.open(barcode_path, "rt") as handle:
        barcodes = pd.read_csv(
            handle, header=None, sep="\t"
        )[0].astype(str)

    with gzip.open(feature_path, "rt") as handle:
        features = pd.read_csv(
            handle, header=None, sep="\t"
        )

    features.columns = [
        f"feature_col_{i}" for i in range(features.shape[1])
    ]

    # W macierzy geny są w wierszach, barcode'y w kolumnach.
    with gzip.open(matrix_path, "rb") as handle:
        matrix = mmread(handle).tocsc()

    print("Matrix shape:", matrix.shape)
    print("Features:", len(features))
    print("Barcodes:", len(barcodes))
    print("Candidate barcodes:", len(candidates))

    assert matrix.shape == (len(features), len(barcodes))

    # Identyfikacja genów i gatunków.
    feature_ids = features["feature_col_0"].astype(str)

    map_ids = species_map.iloc[:, 0].astype(str)
    map_species = species_map.iloc[:, 1].astype(str)

    mapping = dict(zip(map_ids, map_species))

    features["species"] = feature_ids.map(mapping)

    # Wybieramy wyłącznie geny sc5314, wykluczając rRNA.
    sc5314_mask = (
        (features["species"] == "sc5314") &
        (~feature_ids.str.contains(rRNA_pattern, na=False))
    )

    selected_features = features.loc[sc5314_mask].copy()

    print("sc5314 non-rRNA features:", len(selected_features))

    # Dopasowanie barcode'ów kandydackich do kolumn macierzy.
    barcode_to_index = {
        barcode: i for i, barcode in enumerate(barcodes)
    }

    candidate_indices = candidates["barcode"].map(
        barcode_to_index
    )

    missing = candidate_indices.isna().sum()

    print("Candidates missing from matrix:", missing)

    if missing:
        raise ValueError(
            f"{missing} candidate barcodes not found in matrix"
        )

    candidate_indices = candidate_indices.astype(int).to_numpy()

    # Pobieramy tylko kolumny kandydackich barcode'ów.
    candidate_matrix = matrix[:, candidate_indices]

    feature_indices = np.flatnonzero(sc5314_mask.to_numpy())

    sc5314_matrix = candidate_matrix[feature_indices, :].tocsr()

    gene_counts = np.asarray(
        sc5314_matrix.sum(axis=1)
    ).ravel()

    cells_detected = np.asarray(
        (sc5314_matrix > 0).sum(axis=1)
    ).ravel()

    gene_results = pd.DataFrame({
        "gene_id": feature_ids.iloc[feature_indices].to_numpy(),
        "gene_name": features.iloc[feature_indices, 1].astype(str).to_numpy(),
        "total_counts": gene_counts,
        "barcodes_detected": cells_detected,
        "fraction_of_candidate_barcodes": (
            cells_detected / len(candidates)
        )
    })

    gene_results = gene_results.sort_values(
        ["barcodes_detected", "total_counts"],
        ascending=False
    )

    output = OUT / f"{sample}_sc5314_gene_summary.tsv"

    gene_results.to_csv(
        output,
        sep="\t",
        index=False
    )

    print("\nTop 20 genes:")
    print(gene_results.head(20).to_string(index=False))

    print("\nGenes detected in at least half of candidates:",
          (gene_results["barcodes_detected"] >= len(candidates) / 2).sum())

    print("\nSaved:", output)

print("\nSC5314 GENE-LEVEL AUDIT COMPLETED")
