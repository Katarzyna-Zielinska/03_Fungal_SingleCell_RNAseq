from pathlib import Path
import pandas as pd
import numpy as np

ROOT = Path("results/GSE251966/exp2_species_QC")
THRESHOLD_DIR = ROOT / "threshold_analysis"
GENE_DIR = ROOT / "gene_level_audit"
OUT = GENE_DIR / "final_candidate_classification"

OUT.mkdir(parents=True, exist_ok=True)

SAMPLES = ["exp2s1", "exp2s2"]

def read_tsv(path):
    if not path.exists():
        raise FileNotFoundError(f"Brak pliku: {path}")
    return pd.read_csv(path, sep="\t")

all_candidates = []
sample_summaries = []

for sample in SAMPLES:
    print(f"\nAnaliza: {sample}")

    candidate_file = (
        THRESHOLD_DIR / f"{sample}_sc5314_candidates_100_30.tsv"
    )
    qc_file = ROOT / f"{sample}_barcode_QC.tsv"

    candidates = read_tsv(candidate_file)
    qc = read_tsv(qc_file)

    required = [
        "barcode",
        "sc288_non_rRNA_counts",
        "sc288_non_rRNA_genes",
        "sc5314_non_rRNA_counts",
        "sc5314_non_rRNA_genes",
        "total_non_rRNA_counts",
        "total_non_rRNA_genes",
        "sc288_fraction",
        "sc5314_fraction",
    ]

    for col in required:
        if col not in candidates.columns or col not in qc.columns:
            raise ValueError(
                f"{sample}: brak wymaganej kolumny {col}"
            )

    if candidates["barcode"].duplicated().any():
        raise ValueError(f"{sample}: powtarzające się barcode w kandydatach")

    if qc["barcode"].duplicated().any():
        raise ValueError(f"{sample}: powtarzające się barcode w QC")

    # Łączymy kandydatów z pełną tabelą QC.
    merged = candidates.merge(
        qc,
        on="barcode",
        how="left",
        suffixes=("_candidate", "_qc"),
        validate="one_to_one",
        indicator=True,
    )

    missing = (merged["_merge"] != "both").sum()
    if missing:
        raise ValueError(
            f"{sample}: {missing} kandydatów nie znaleziono w tabeli QC"
        )

    merged.drop(columns="_merge", inplace=True)

    # Kontrola zgodności metryk w obu plikach.
    for metric in required[1:]:
        left = merged[f"{metric}_candidate"]
        right = merged[f"{metric}_qc"]

        if not np.allclose(
            left.astype(float),
            right.astype(float),
            equal_nan=True,
        ):
            raise ValueError(
                f"{sample}: niezgodność wartości {metric} "
                "między plikiem kandydatów i QC"
            )

    # Zachowujemy jedną wersję każdej metryki.
    for metric in required[1:]:
        merged[metric] = merged[f"{metric}_candidate"]
        merged.drop(
            columns=[f"{metric}_candidate", f"{metric}_qc"],
            inplace=True,
        )

    merged["sample"] = sample

    # Klasyfikacja dotyczy siły sygnału SC5314.
    merged["signal_confidence"] = pd.cut(
        merged["sc5314_fraction"],
        bins=[0.80 - 1e-10, 0.85, 0.90, 1.0000001],
        labels=[
            "umiarkowany",
            "podwyzszony",
            "wysoki",
        ],
        right=False,
    )

    merged["sc288_signal_detected"] = (
        merged["sc288_non_rRNA_counts"] > 0
    )

    merged["mixed_species_signal"] = (
        (merged["sc288_non_rRNA_counts"] > 0)
        & (merged["sc5314_non_rRNA_counts"] > 0)
    )

    merged["passes_100_counts_30_genes"] = (
        (merged["total_non_rRNA_counts"] >= 100)
        & (merged["total_non_rRNA_genes"] >= 30)
    )

    all_candidates.append(merged)

    summary = {
        "sample": sample,
        "candidate_count": len(merged),
        "mean_sc5314_fraction": merged["sc5314_fraction"].mean(),
        "median_sc5314_fraction": merged["sc5314_fraction"].median(),
        "min_sc5314_fraction": merged["sc5314_fraction"].min(),
        "max_sc5314_fraction": merged["sc5314_fraction"].max(),
        "mean_total_counts": merged["total_non_rRNA_counts"].mean(),
        "median_total_counts": merged["total_non_rRNA_counts"].median(),
        "mean_total_genes": merged["total_non_rRNA_genes"].mean(),
        "median_total_genes": merged["total_non_rRNA_genes"].median(),
        "mixed_species_signal_count": int(
            merged["mixed_species_signal"].sum()
        ),
        "sc288_signal_detected_count": int(
            merged["sc288_signal_detected"].sum()
        ),
        "high_confidence_signal": int(
            (merged["signal_confidence"] == "wysoki").sum()
        ),
        "elevated_confidence_signal": int(
            (merged["signal_confidence"] == "podwyzszony").sum()
        ),
        "moderate_confidence_signal": int(
            (merged["signal_confidence"] == "umiarkowany").sum()
        ),
    }

    sample_summaries.append(summary)

    print(f"Liczba kandydatów: {len(merged)}")
    print(merged["signal_confidence"].value_counts(dropna=False))

# Połączenie obu próbek.
combined = pd.concat(all_candidates, ignore_index=True)

# Zachowujemy informację o próbce.
combined.to_csv(
    OUT / "exp2_final_candidate_classification.tsv",
    sep="\t",
    index=False,
)

# Podsumowanie próbek.
summary_df = pd.DataFrame(sample_summaries)
summary_df.to_csv(
    OUT / "exp2_candidate_comparison.tsv",
    sep="\t",
    index=False,
)

# Zestawienie powtarzalnych genów z obu próbek.
gene1 = read_tsv(GENE_DIR / "exp2s1_sc5314_gene_summary.tsv")
gene2 = read_tsv(GENE_DIR / "exp2s2_sc5314_gene_summary.tsv")

genes = gene1.merge(
    gene2,
    on="gene_id",
    how="outer",
    suffixes=("_exp2s1", "_exp2s2"),
)

for col in [
    "barcodes_detected_exp2s1",
    "barcodes_detected_exp2s2",
    "fraction_of_candidate_barcodes_exp2s1",
    "fraction_of_candidate_barcodes_exp2s2",
    "total_counts_exp2s1",
    "total_counts_exp2s2",
]:
    if col in genes.columns:
        genes[col] = genes[col].fillna(0)

genes["detected_in_both_samples"] = (
    (genes["barcodes_detected_exp2s1"] > 0)
    & (genes["barcodes_detected_exp2s2"] > 0)
)

genes["at_least_50pct_in_both_samples"] = (
    (genes["fraction_of_candidate_barcodes_exp2s1"] >= 0.50)
    & (genes["fraction_of_candidate_barcodes_exp2s2"] >= 0.50)
)

genes.to_csv(
    OUT / "exp2_candidate_gene_support.tsv",
    sep="\t",
    index=False,
)

# Podsumowanie tekstowe.
report = OUT / "exp2_final_audit_summary.txt"

with report.open("w", encoding="utf-8") as f:
    f.write("EXP2 – FINAL CANDIDATE AUDIT\n")
    f.write("=" * 50 + "\n\n")

    f.write(f"Liczba wszystkich rekordów kandydatów: {len(combined)}\n")
    f.write(
        f"Liczba kandydatów exp2s1: "
        f"{(combined['sample'] == 'exp2s1').sum()}\n"
    )
    f.write(
        f"Liczba kandydatów exp2s2: "
        f"{(combined['sample'] == 'exp2s2').sum()}\n\n"
    )

    f.write("KLASYFIKACJA SYGNAŁU GATUNKOWEGO\n")
    f.write("-" * 50 + "\n")

    for sample in SAMPLES:
        subset = combined[combined["sample"] == sample]
        f.write(f"\n{sample}\n")

        for category in [
            "wysoki",
            "podwyzszony",
            "umiarkowany",
        ]:
            count = (
                subset["signal_confidence"] == category
            ).sum()
            f.write(f"{category}: {count}\n")

    f.write("\nGENY POWTARZALNE\n")
    f.write("-" * 50 + "\n")
    f.write(
        "Liczba genów wykrytych w obu próbkach: "
        f"{genes['detected_in_both_samples'].sum()}\n"
    )
    f.write(
        "Liczba genów wykrytych w co najmniej 50% kandydatów "
        "obu próbek: "
        f"{genes['at_least_50pct_in_both_samples'].sum()}\n"
    )

    f.write("\nOGRANICZENIA INTERPRETACJI\n")
    f.write("-" * 50 + "\n")
    f.write(
        "Klasyfikacja opisuje siłę sygnału gatunkowego SC5314, "
        "a nie potwierdzenie pojedynczej komórki.\n"
    )
    f.write(
        "Nie rozstrzyga samodzielnie obecności doubletów ani "
        "ambient RNA.\n"
    )
    f.write(
        "Identyczne sekwencje barcode w różnych próbkach "
        "nie oznaczają tych samych komórek.\n"
    )

print("\nZAKOŃCZONO.")
print(f"Wyniki zapisano w: {OUT}")
print("\nPliki:")
for path in sorted(OUT.glob("*")):
    print(path)
