from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt

BASE = Path("results/GSE251966/barcode_QC")
OUT = BASE / "barcode_rank_plots"
OUT.mkdir(parents=True, exist_ok=True)

SAMPLES = ["exp1s1", "exp1s2", "exp1s3", "exp3s1", "exp3s2"]
MATRICES = ["matrix", "UniqueAndMult-Uniform"]

for sample in SAMPLES:
    for matrix_name in MATRICES:

        filename = BASE / f"{sample}_{matrix_name}_barcode_metrics.tsv"
        df = pd.read_csv(filename, sep="\t")

        counts = np.sort(
            df["total_counts"].to_numpy(dtype=float)
        )[::-1]

        counts = counts[counts > 0]

        ranks = np.arange(1, len(counts) + 1)

        fig, ax = plt.subplots(figsize=(8, 6))

        ax.plot(ranks, counts, linewidth=0.8)

        ax.set_xscale("log")
        ax.set_yscale("log")

        ax.set_xlabel("Barcode rank")
        ax.set_ylabel("Total counts")
        ax.set_title(f"{sample} | {matrix_name}")

        ax.grid(True, which="both", linestyle=":", alpha=0.4)

        output_file = OUT / f"{sample}_{matrix_name}_rank.png"

        fig.tight_layout()
        fig.savefig(output_file, dpi=180)
        plt.close(fig)

        print(f"Saved: {output_file}")

print("\nBarcode rank plots completed.")
