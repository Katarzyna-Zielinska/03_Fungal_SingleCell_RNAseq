from pathlib import Path
import pandas as pd

BASE = Path(
    "results/GSE251966/exp2_species_QC/gene_level_audit"
)

OUT = BASE / "recurrent_gene_comparison"
OUT.mkdir(parents=True, exist_ok=True)

s1 = pd.read_csv(
    BASE / "exp2s1_sc5314_gene_summary.tsv",
    sep="\t"
)

s2 = pd.read_csv(
    BASE / "exp2s2_sc5314_gene_summary.tsv",
    sep="\t"
)

# Połączenie wyników według identyfikatora genu
merged = s1.merge(
    s2,
    on="gene_id",
    how="outer",
    suffixes=("_exp2s1", "_exp2s2"),
    validate="one_to_one"
)

# Uzupełnienie braków zerami w kolumnach liczbowych
numeric_cols = [
    "total_counts_exp2s1",
    "barcodes_detected_exp2s1",
    "fraction_of_candidate_barcodes_exp2s1",
    "total_counts_exp2s2",
    "barcodes_detected_exp2s2",
    "fraction_of_candidate_barcodes_exp2s2",
]

for col in numeric_cols:
    merged[col] = merged[col].fillna(0)

# Gen wykryty w obu próbkach
merged["detected_both"] = (
    (merged["barcodes_detected_exp2s1"] > 0) &
    (merged["barcodes_detected_exp2s2"] > 0)
)

# Gen wykryty w co najmniej połowie kandydatów każdej próbki
merged["recurrent_both"] = (
    (merged["fraction_of_candidate_barcodes_exp2s1"] >= 0.5) &
    (merged["fraction_of_candidate_barcodes_exp2s2"] >= 0.5)
)

# Średnia częstość wykrywania w obu próbkach
merged["mean_detection_fraction"] = (
    merged["fraction_of_candidate_barcodes_exp2s1"] +
    merged["fraction_of_candidate_barcodes_exp2s2"]
) / 2

# Eksport pełnego porównania
merged.to_csv(
    OUT / "exp2_sc5314_gene_comparison.tsv",
    sep="\t",
    index=False
)

# Geny obecne w obu próbkach
both = merged[merged["detected_both"]].copy()
both = both.sort_values(
    "mean_detection_fraction",
    ascending=False
)

both.to_csv(
    OUT / "exp2_sc5314_genes_detected_both.tsv",
    sep="\t",
    index=False
)

# Geny powtarzalne w obu próbkach
recurrent = merged[merged["recurrent_both"]].copy()
recurrent = recurrent.sort_values(
    "mean_detection_fraction",
    ascending=False
)

recurrent.to_csv(
    OUT / "exp2_sc5314_recurrent_genes_both_samples.tsv",
    sep="\t",
    index=False
)

print("Liczba genów w porównaniu:", len(merged))
print("Geny wykryte w obu próbkach:", len(both))
print("Geny wykryte w >=50% kandydatów obu próbek:", len(recurrent))

print("\nTOP 20 genów według średniej częstości wykrywania:")
print(
    merged.sort_values(
        "mean_detection_fraction",
        ascending=False
    )[
        [
            "gene_id",
            "gene_name_exp2s1",
            "barcodes_detected_exp2s1",
            "fraction_of_candidate_barcodes_exp2s1",
            "barcodes_detected_exp2s2",
            "fraction_of_candidate_barcodes_exp2s2",
            "mean_detection_fraction",
        ]
    ].head(20).to_string(index=False)
)

print("\nGENE COMPARISON COMPLETED")
