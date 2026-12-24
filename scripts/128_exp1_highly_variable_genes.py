from pathlib import Path
import numpy as np
import pandas as pd
from scipy.io import mmread

BASE = Path("results/GSE251966/normalized_matrices_exp1")
OUT = Path("results/GSE251966/HVG_exp1")
N_HVG = 2000

OUT.mkdir(parents=True, exist_ok=True)

for species in ["sc288", "sc5314"]:
    print(f"\n===== {species} =====")

    folder = BASE / species
    matrix = mmread(folder / "log1p_cp10k.mtx").tocsr()
    genes = pd.read_csv(folder / "genes.tsv", sep="\t", header=None)

    gene_names = genes.iloc[:, 0].astype(str).to_numpy()

    means = np.asarray(matrix.mean(axis=1)).ravel()
    variances = np.asarray(matrix.power(2).mean(axis=1)).ravel() - means**2

    variances = np.maximum(variances, 0)
    dispersion = np.divide(
        variances,
        means,
        out=np.zeros_like(variances),
        where=means > 0
    )

    results = pd.DataFrame({
        "gene": gene_names,
        "mean_expression": means,
        "variance": variances,
        "dispersion": dispersion
    })

    results = results.sort_values(
        "variance",
        ascending=False
    ).reset_index(drop=True)

    results["variance_rank"] = np.arange(1, len(results) + 1)
    results["highly_variable"] = False
    results.loc[:N_HVG - 1, "highly_variable"] = True

    output_dir = OUT / species
    output_dir.mkdir(parents=True, exist_ok=True)

    results.to_csv(
        output_dir / "gene_variability.tsv",
        sep="\t",
        index=False
    )

    results.head(N_HVG).to_csv(
        output_dir / "highly_variable_genes.tsv",
        sep="\t",
        index=False
    )

    print("Genes:", len(results))
    print("Selected HVGs:", min(N_HVG, len(results)))
    print("Top 10 variable genes:")
    print(results.head(10).to_string(index=False))

print("\nHVG ANALYSIS COMPLETE")
