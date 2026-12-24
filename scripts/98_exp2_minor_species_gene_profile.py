
#!/usr/bin/env python3
# -*- coding: utf-8 -*-

"""
98_exp2_minor_species_gene_profile.py

Cel:
1. Odczyt macierzy scRNA-seq dla exp2s1 i exp2s2.
2. Identyfikacja cech należących do S. cerevisiae (SC288).
3. Wykluczenie 22 cech rRNA zgodnie z wcześniejszym QC.
4. Wyodrębnienie ekspresji genów SC288 w 54 kandydujących barcode'ach SC5314.
5. Walidacja liczby odczytów i wykrytych genów względem wcześniejszego QC.
6. Zapis profili ekspresji i podsumowań genowych.

Uwaga:
Kandydaci nie są automatycznie uznawani za potwierdzone komórki.
Wyniki opisują sygnał SC288 w barcode'ach wybranych na podstawie QC.
"""

import gzip
import re
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.io import mmread


# ============================================================
# 1. ŚCIEŻKI
# ============================================================

PROJECT = Path(".")

DATA_DIR = PROJECT / "data/raw/GSE251966"

MAPPING_PATH = PROJECT / "notebooks/gene_species_id.csv"

CANDIDATE_DIR = (
    PROJECT
    / "results/GSE251966/exp2_species_QC/threshold_analysis"
)

OUTPUT_DIR = (
    PROJECT
    / "results/GSE251966/exp2_species_QC/"
    "gene_level_audit/final_candidate_classification/"
    "minor_species_gene_profile"
)

OUTPUT_DIR.mkdir(parents=True, exist_ok=True)


# ============================================================
# 2. PRÓBKI I PLIKI
# ============================================================

SAMPLES = {
    "exp2s1": {
        "gsm": "GSM7990656",
    },
    "exp2s2": {
        "gsm": "GSM7990657",
    },
}


# ============================================================
# 3. FILTRACJA rRNA
# ============================================================

RRNA_PATTERN = re.compile(
    r"RDN37|RDN25|RDN58|RDN18|RDN5|ITS1|ITS2|ETS1|ETS2",
    flags=re.IGNORECASE,
)


# ============================================================
# 4. FUNKCJE POMOCNICZE
# ============================================================

def read_gzip_first_column(path):
    """Odczytuje pierwszą kolumnę pliku TSV.GZ."""

    values = []

    with gzip.open(path, "rt") as handle:
        for line in handle:
            values.append(line.rstrip("\n").split("\t")[0])

    return values


def find_column(dataframe, possible_names):
    """Znajduje kolumnę niezależnie od wielkości liter."""

    columns = {
        str(column).lower(): column
        for column in dataframe.columns
    }

    for name in possible_names:
        if name.lower() in columns:
            return columns[name.lower()]

    raise ValueError(
        "Nie znaleziono wymaganej kolumny. "
        f"Poszukiwane nazwy: {possible_names}. "
        f"Dostępne kolumny: {list(dataframe.columns)}"
    )


def load_sample_files(sample, gsm):
    """Wczytuje macierz, cechy i barcode'y."""

    sample_dir = DATA_DIR / sample

    matrix_path = (
        sample_dir
        / f"{gsm}_{sample}_UniqueAndMult-Uniform.mtx.gz"
    )

    features_path = (
        sample_dir
        / f"{gsm}_{sample}_features.tsv.gz"
    )

    barcodes_path = (
        sample_dir
        / f"{gsm}_{sample}_barcodes.tsv.gz"
    )

    for path in [matrix_path, features_path, barcodes_path]:
        if not path.exists():
            raise FileNotFoundError(
                f"Brak wymaganego pliku: {path}"
            )

    print(f"\nWczytywanie macierzy: {sample}")

    features = read_gzip_first_column(features_path)
    barcodes = read_gzip_first_column(barcodes_path)

    matrix = mmread(matrix_path).tocsc()

    if matrix.shape != (len(features), len(barcodes)):
        raise ValueError(
            f"{sample}: niezgodność wymiarów macierzy, "
            f"features i barcodes: {matrix.shape}, "
            f"{len(features)}, {len(barcodes)}"
        )

    print(f"Wymiary macierzy: {matrix.shape}")
    print(f"Liczba cech: {len(features)}")
    print(f"Liczba barcode'ów: {len(barcodes)}")

    return matrix, features, barcodes


def load_candidates(sample):
    """Wczytuje listę kandydatów SC5314."""

    candidate_path = (
        CANDIDATE_DIR
        / f"{sample}_sc5314_candidates_100_30.tsv"
    )

    if not candidate_path.exists():
        raise FileNotFoundError(
            f"Brak pliku kandydatów: {candidate_path}"
        )

    candidates = pd.read_csv(
        candidate_path,
        sep="\t",
    )

    barcode_column = find_column(
        candidates,
        ["barcode"],
    )

    if candidates[barcode_column].duplicated().any():
        raise ValueError(
            f"{sample}: powtarzające się barcode'y "
            "w pliku kandydatów."
        )

    return candidates, barcode_column


def validate_candidate_metrics(
    sample,
    candidates,
    candidate_barcodes,
    observed_counts,
    observed_genes,
):
    """Porównuje wyniki z wcześniejszym QC."""

    count_column = find_column(
        candidates,
        [
            "sc288_non_rRNA_counts",
            "sc288_non_rrna_counts",
        ],
    )

    gene_column = find_column(
        candidates,
        [
            "sc288_non_rRNA_genes",
            "sc288_non_rrna_genes",
        ],
    )

    expected_counts = (
        candidates.set_index(
            candidate_barcodes
        ).loc[
            observed_counts.index,
            count_column,
        ].astype(int)
    )

    expected_genes = (
        candidates.set_index(
            candidate_barcodes
        ).loc[
            observed_genes.index,
            gene_column,
        ].astype(int)
    )

    count_difference = (
        observed_counts.astype(int) - expected_counts
    )

    gene_difference = (
        observed_genes.astype(int) - expected_genes
    )

    print("\nWALIDACJA WCZEŚNIEJSZEGO QC:")
    print(
        "Maksymalna różnica counts:",
        int(count_difference.abs().max()),
    )
    print(
        "Maksymalna różnica genes:",
        int(gene_difference.abs().max()),
    )

    if not (count_difference == 0).all():
        raise ValueError(
            f"{sample}: niezgodność liczby odczytów SC288."
        )

    if not (gene_difference == 0).all():
        raise ValueError(
            f"{sample}: niezgodność liczby genów SC288."
        )

    print("Walidacja zakończona pomyślnie.")


# ============================================================
# 5. WCZYTANIE MAPOWANIA GATUNKÓW
# ============================================================

print("=" * 70)
print("EXP2 — MINOR SPECIES GENE EXPRESSION PROFILE")
print("=" * 70)

mapping = pd.read_csv(
    MAPPING_PATH,
    encoding="utf-8-sig",
)

required_mapping_columns = {"gene_id", "species"}

if not required_mapping_columns.issubset(mapping.columns):
    raise ValueError(
        "Mapowanie musi zawierać kolumny gene_id i species."
    )

if mapping["gene_id"].duplicated().any():
    raise ValueError(
        "Mapowanie zawiera powtarzające się gene_id."
    )

mapping = mapping.set_index("gene_id")

print("\nMAPOWANIE:")
print(
    "SC288:",
    int((mapping["species"] == "sc288").sum()),
)
print(
    "SC5314:",
    int((mapping["species"] == "sc5314").sum()),
)


# ============================================================
# 6. ANALIZA OBU PRÓBEK
# ============================================================

all_gene_profiles = []
all_barcode_summaries = []
all_gene_summaries = []

for sample, sample_info in SAMPLES.items():

    print("\n" + "=" * 70)
    print(f"PRÓBKA: {sample}")
    print("=" * 70)

    gsm = sample_info["gsm"]

    matrix, features, barcodes = load_sample_files(
        sample,
        gsm,
    )

    candidates, barcode_column = load_candidates(sample)

    candidate_barcodes = (
        candidates[barcode_column].astype(str).tolist()
    )

    print(
        "Liczba barcode'ów kandydatów:",
        len(candidate_barcodes),
    )

    # --------------------------------------------------------
    # 6A. Kontrola zgodności mapowania
    # --------------------------------------------------------

    missing_features = set(features) - set(mapping.index)

    if missing_features:
        raise ValueError(
            f"{sample}: brak {len(missing_features)} "
            "cech w mapowaniu."
        )

    species = mapping.loc[features, "species"]

    if len(species) != len(features):
        raise ValueError(
            f"{sample}: niezgodna liczba cech mapowania."
        )

    # --------------------------------------------------------
    # 6B. Identyfikacja SC288 i wykluczenie rRNA
    # --------------------------------------------------------

    sc288_rows_all = np.flatnonzero(
        species.to_numpy() == "sc288"
    )

    rrna_rows = np.array([
        i
        for i in sc288_rows_all
        if RRNA_PATTERN.search(features[i])
    ])

    sc288_rows = np.array([
        i
        for i in sc288_rows_all
        if not RRNA_PATTERN.search(features[i])
    ])

    print("\nFILTRACJA CECH:")
    print("SC288 — wszystkie:", len(sc288_rows_all))
    print("Wykluczone rRNA:", len(rrna_rows))
    print("SC288 — po filtracji:", len(sc288_rows))

    if len(sc288_rows_all) != 6420:
        raise ValueError(
            f"{sample}: oczekiwano 6420 cech SC288."
        )

    if len(rrna_rows) != 22:
        raise ValueError(
            f"{sample}: oczekiwano 22 cech rRNA."
        )

    if len(sc288_rows) != 6398:
        raise ValueError(
            f"{sample}: oczekiwano 6398 cech SC288 "
            "po filtracji rRNA."
        )

    # --------------------------------------------------------
    # 6C. Indeksy barcode'ów kandydatów
    # --------------------------------------------------------

    barcode_to_index = {
        barcode: index
        for index, barcode in enumerate(barcodes)
    }

    missing_barcodes = [
        barcode
        for barcode in candidate_barcodes
        if barcode not in barcode_to_index
    ]

    if missing_barcodes:
        raise ValueError(
            f"{sample}: nie znaleziono "
            f"{len(missing_barcodes)} barcode'ów."
        )

    candidate_indices = np.array([
        barcode_to_index[barcode]
        for barcode in candidate_barcodes
    ])

    # --------------------------------------------------------
    # 6D. Wyodrębnienie macierzy SC288
    # --------------------------------------------------------

    submatrix = matrix[
        sc288_rows, :
    ][:, candidate_indices].tocsc()

    gene_ids = [
        features[i]
        for i in sc288_rows
    ]

    print("\nMacierz SC288 po filtracji:")
    print("Wymiary:", submatrix.shape)
    print("Niezerowe wartości:", submatrix.nnz)

    # --------------------------------------------------------
    # 6E. Obliczenie liczby odczytów i genów
    # --------------------------------------------------------

    total_counts = np.asarray(
        submatrix.sum(axis=0)
    ).ravel()

    detected_genes = np.asarray(
        (submatrix > 0).sum(axis=0)
    ).ravel()

    observed_counts = pd.Series(
        total_counts.astype(int),
        index=candidate_barcodes,
        name="sc288_non_rRNA_counts",
    )

    observed_genes = pd.Series(
        detected_genes.astype(int),
        index=candidate_barcodes,
        name="sc288_non_rRNA_genes",
    )

    # --------------------------------------------------------
    # 6F. Walidacja względem wcześniejszego QC
    # --------------------------------------------------------

    validate_candidate_metrics(
        sample,
        candidates,
        barcode_column,
        observed_counts,
        observed_genes,
    )

    # --------------------------------------------------------
    # 6G. Profil ekspresji poszczególnych genów
    # --------------------------------------------------------

    profile = pd.DataFrame({
        "gene_id": gene_ids,
        "gene_counts": None,
    })

    profile_rows = []

    for column_index, barcode in enumerate(candidate_barcodes):

        column = submatrix.getcol(column_index).tocoo()

        for row_index, count in zip(
            column.row,
            column.data,
        ):

            if count <= 0:
                continue

            profile_rows.append({
                "sample": sample,
                "barcode": barcode,
                "gene_id": gene_ids[row_index],
                "counts": count,
            })

    profile_df = pd.DataFrame(
        profile_rows,
        columns=[
            "sample",
            "barcode",
            "gene_id",
            "counts",
        ],
    )

    profile_path = (
        OUTPUT_DIR
        / f"{sample}_SC288_non_rRNA_gene_expression.tsv"
    )

    profile_df.to_csv(
        profile_path,
        sep="\t",
        index=False,
    )

    all_gene_profiles.append(profile_df)

    print("\nZapisano profil ekspresji:")
    print(profile_path)

    # --------------------------------------------------------
    # 6H. Podsumowanie barcode'ów
    # --------------------------------------------------------

    barcode_summary = pd.DataFrame({
        "sample": sample,
        "barcode": candidate_barcodes,
        "SC288_non_rRNA_counts": total_counts.astype(int),
        "SC288_non_rRNA_genes": detected_genes.astype(int),
    })

    barcode_summary_path = (
        OUTPUT_DIR
        / f"{sample}_SC288_barcode_summary.tsv"
    )

    barcode_summary.to_csv(
        barcode_summary_path,
        sep="\t",
        index=False,
    )

    all_barcode_summaries.append(barcode_summary)

    # --------------------------------------------------------
    # 6I. Podsumowanie ekspresji genów
    # --------------------------------------------------------

    if profile_df.empty:
        gene_summary = pd.DataFrame(
            columns=[
                "sample",
                "gene_id",
                "total_counts",
                "detected_barcodes",
                "candidate_barcodes",
                "detection_fraction",
                "mean_counts_all_candidates",
                "mean_counts_positive",
            ]
        )

    else:
        gene_summary = (
            profile_df.groupby("gene_id")
            .agg(
                total_counts=("counts", "sum"),
                detected_barcodes=("barcode", "nunique"),
                mean_counts_positive=("counts", "mean"),
            )
            .reset_index()
        )

        gene_summary["candidate_barcodes"] = len(
            candidate_barcodes
        )

        gene_summary["detection_fraction"] = (
            gene_summary["detected_barcodes"]
            / len(candidate_barcodes)
        )

        gene_summary["mean_counts_all_candidates"] = (
            gene_summary["total_counts"]
            / len(candidate_barcodes)
        )

        gene_summary.insert(
            0,
            "sample",
            sample,
        )

        gene_summary = gene_summary[
            [
                "sample",
                "gene_id",
                "total_counts",
                "detected_barcodes",
                "candidate_barcodes",
                "detection_fraction",
                "mean_counts_all_candidates",
                "mean_counts_positive",
            ]
        ]

        gene_summary = gene_summary.sort_values(
            ["detected_barcodes", "total_counts"],
            ascending=[False, False],
        )

    gene_summary_path = (
        OUTPUT_DIR
        / f"{sample}_SC288_gene_summary.tsv"
    )

    gene_summary.to_csv(
        gene_summary_path,
        sep="\t",
        index=False,
    )

    all_gene_summaries.append(gene_summary)

    print("\nLiczba genów z wykrytym sygnałem:")
    print(len(gene_summary))

    print("\nTOP 15 genów:")
    print(gene_summary.head(15).to_string(index=False))


# ============================================================
# 7. ZESTAWIENIA ŁĄCZNE
# ============================================================

print("\n" + "=" * 70)
print("ZESTAWIENIA ŁĄCZNE")
print("=" * 70)

combined_profiles = pd.concat(
    all_gene_profiles,
    ignore_index=True,
)

combined_barcodes = pd.concat(
    all_barcode_summaries,
    ignore_index=True,
)

combined_genes = pd.concat(
    all_gene_summaries,
    ignore_index=True,
)

combined_profiles.to_csv(
    OUTPUT_DIR / "exp2_combined_SC288_gene_expression.tsv",
    sep="\t",
    index=False,
)

combined_barcodes.to_csv(
    OUTPUT_DIR / "exp2_combined_SC288_barcode_summary.tsv",
    sep="\t",
    index=False,
)

combined_genes.to_csv(
    OUTPUT_DIR / "exp2_combined_SC288_gene_summary.tsv",
    sep="\t",
    index=False,
)


# ============================================================
# 8. PORÓWNANIE GENÓW MIĘDZY PRÓBKAMI
# ============================================================

if not combined_genes.empty:

    comparison = combined_genes.pivot_table(
        index="gene_id",
        columns="sample",
        values=[
            "total_counts",
            "detected_barcodes",
            "detection_fraction",
        ],
        fill_value=0,
    )

    comparison.columns = [
        f"{metric}_{sample}"
        for metric, sample in comparison.columns
    ]

    comparison = comparison.reset_index()

    comparison.to_csv(
        OUTPUT_DIR / "exp2_SC288_gene_comparison.tsv",
        sep="\t",
        index=False,
    )


# ============================================================
# 9. PODSUMOWANIE
# ============================================================

summary_path = OUTPUT_DIR / "script98_summary.txt"

with open(summary_path, "w", encoding="utf-8") as handle:

    handle.write(
        "EXP2 — SC288 MINOR SPECIES GENE PROFILE\n"
    )

    handle.write("=" * 55 + "\n\n")

    handle.write(
        f"Liczba próbek: {len(SAMPLES)}\n"
    )

    handle.write(
        f"Liczba wszystkich profili ekspresji: "
        f"{len(combined_profiles)}\n"
    )

    handle.write(
        f"Liczba barcode'ów: "
        f"{len(combined_barcodes)}\n"
    )

    handle.write(
        f"Liczba unikalnych genów: "
        f"{combined_profiles['gene_id'].nunique()}\n"
    )

    handle.write(
        "\nFiltracja rRNA: 22 cechy wykluczone "
        "z każdej próbki.\n"
    )

    handle.write(
        "Liczba cech SC288 po filtracji: 6398.\n"
    )

    handle.write(
        "\nWyniki przedstawiają sygnał SC288 "
        "w barcode'ach wybranych jako kandydaci SC5314.\n"
    )

print("\n" + "=" * 70)
print("SKRYPT 98 ZAKOŃCZONY")
print("=" * 70)

print("\nKatalog wynikowy:")
print(OUTPUT_DIR)

print("\nPliki:")
for path in sorted(OUTPUT_DIR.iterdir()):
    print(path.name)
