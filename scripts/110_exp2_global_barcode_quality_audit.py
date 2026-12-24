from pathlib import Path

import numpy as np
import pandas as pd


BASE = Path("results/GSE251966/exp2_species_QC")

OUTPUT_DIR = BASE / "global_barcode_quality_audit"
OUTPUT_DIR.mkdir(parents=True, exist_ok=True)

SAMPLES = ["exp2s1", "exp2s2"]

# Progi liczby zliczeń i wykrytych genów
THRESHOLDS = [
    (5, 3),
    (10, 5),
    (20, 10),
    (50, 20),
    (100, 30),
]

# Progi udziału SC5314
SPECIES_THRESHOLDS = [0.80, 0.85, 0.90]

summary_rows = []
threshold_rows = []
species_rows = []

for sample in SAMPLES:

    print("\n" + "=" * 75)
    print(f"GLOBAL BARCODE QUALITY AUDIT: {sample}")
    print("=" * 75)

    file = BASE / f"{sample}_barcode_QC.tsv"

    if not file.exists():
        raise FileNotFoundError(file)

    df = pd.read_csv(file, sep="\t")

    assert len(df) == 884736
    assert df["barcode"].is_unique

    # Podstawowe parametry jakościowe
    ncount = df["total_non_rRNA_counts"]
    nfeature = df["total_non_rRNA_genes"]

    # Barcode z jakimkolwiek sygnałem
    nonzero = df[ncount > 0].copy()

    print("Wszystkie barcode:", len(df))
    print("Barcode z niezerowym sygnałem:", len(nonzero))
    print("Barcode bez sygnału:", (ncount == 0).sum())

    print("\nRozkład nCount – barcode z niezerowym sygnałem:")
    print(
        nonzero["total_non_rRNA_counts"]
        .describe(percentiles=[0.25, 0.50, 0.75, 0.90, 0.95, 0.99])
        .round(2)
        .to_string()
    )

    print("\nRozkład nFeature – barcode z niezerowym sygnałem:")
    print(
        nonzero["total_non_rRNA_genes"]
        .describe(percentiles=[0.25, 0.50, 0.75, 0.90, 0.95, 0.99])
        .round(2)
        .to_string()
    )

    summary_rows.append({
        "sample": sample,
        "all_barcodes": len(df),
        "nonzero_barcodes": len(nonzero),
        "zero_barcodes": int((ncount == 0).sum()),
        "median_nCount_nonzero": nonzero["total_non_rRNA_counts"].median(),
        "median_nFeature_nonzero": nonzero["total_non_rRNA_genes"].median(),
    })

    # Analiza progów nCount i nFeature
    print("\n===== ANALIZA PROGÓW =====")

    for min_counts, min_genes in THRESHOLDS:

        passed = df[
            (df["total_non_rRNA_counts"] >= min_counts) &
            (df["total_non_rRNA_genes"] >= min_genes)
        ]

        print(
            f"nCount >= {min_counts:3d}, "
            f"nFeature >= {min_genes:2d}: "
            f"{len(passed):7d} barcode"
        )

        threshold_rows.append({
            "sample": sample,
            "min_counts": min_counts,
            "min_genes": min_genes,
            "eligible_barcodes": len(passed),
        })

    # Przypisanie gatunkowe po zastosowaniu progów 100/30
    eligible = df[
        (df["total_non_rRNA_counts"] >= 100) &
        (df["total_non_rRNA_genes"] >= 30)
    ].copy()

    print("\n===== UDZIAŁ SC5314 PO PROGACH 100/30 =====")
    print("Barcode spełniające progi 100/30:", len(eligible))

    for cutoff in SPECIES_THRESHOLDS:

        selected = eligible[
            eligible["sc5314_fraction"] >= cutoff
        ]

        print(
            f"SC5314 >= {cutoff * 100:.0f}%: "
            f"{len(selected)} barcode"
        )

        species_rows.append({
            "sample": sample,
            "min_counts": 100,
            "min_genes": 30,
            "min_sc5314_fraction": cutoff,
            "candidate_barcodes": len(selected),
        })

    # Rozkład udziału gatunków w populacji po progach 100/30
    print("\nRozkład udziału SC5314 w populacji 100/30:")
    print(
        eligible["sc5314_fraction"]
        .describe(percentiles=[0.25, 0.50, 0.75, 0.90, 0.95])
        .round(3)
        .to_string()
    )

# Zapis wyników
summary_df = pd.DataFrame(summary_rows)
threshold_df = pd.DataFrame(threshold_rows)
species_df = pd.DataFrame(species_rows)

summary_df.to_csv(
    OUTPUT_DIR / "global_barcode_summary.tsv",
    sep="\t",
    index=False
)

threshold_df.to_csv(
    OUTPUT_DIR / "global_threshold_comparison.tsv",
    sep="\t",
    index=False
)

species_df.to_csv(
    OUTPUT_DIR / "global_species_threshold_comparison.tsv",
    sep="\t",
    index=False
)

# Kontrola sum kandydatów przy kryterium 100/30 i SC5314 >=80%
final_counts = species_df[
    species_df["min_sc5314_fraction"] == 0.80
].set_index("sample")["candidate_barcodes"]

assert final_counts["exp2s1"] == 23
assert final_counts["exp2s2"] == 31

print("\n" + "=" * 75)
print("WALIDACJA ZAKOŃCZONA")
print("=" * 75)

print("exp2s1:", final_counts["exp2s1"], "kandydatów")
print("exp2s2:", final_counts["exp2s2"], "kandydatów")
print("Łącznie:", final_counts.sum(), "kandydatów")

print("\nZapisane pliki:")
for file in sorted(OUTPUT_DIR.glob("*.tsv")):
    print(file)
