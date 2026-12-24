import pandas as pd
import matplotlib.pyplot as plt
from pathlib import Path

source = Path("results/qc_GSE251966/cell_qc_both_matrices.tsv")
out = Path("results/qc_GSE251966/figures")
out.mkdir(parents=True, exist_ok=True)

df = pd.read_csv(source, sep="\t")
df = df[df["matrix_type"] == "matrix"].copy()

samples = ["exp1s1", "exp1s2", "exp1s3", "exp3s1", "exp3s2"]

metrics = [
    ("total_counts", "Total counts per barcode"),
    ("detected_features", "Detected features per barcode"),
    ("non_rrna_counts", "Non-rRNA/rDNA counts per barcode"),
    ("detected_non_rrna", "Detected non-rRNA/rDNA features"),
]

for column, title in metrics:
    plt.figure(figsize=(10, 5))

    data = [
        df.loc[df["sample"] == sample, column].values
        for sample in samples
    ]

    plt.boxplot(data, tick_labels=samples, showfliers=False)
    plt.ylabel(column)
    plt.title(title)
    plt.xticks(rotation=30)
    plt.tight_layout()

    filename = f"{column}_by_sample.png"
    plt.savefig(out / filename, dpi=200)
    plt.close()

print("Wykresy zapisano w:", out)
