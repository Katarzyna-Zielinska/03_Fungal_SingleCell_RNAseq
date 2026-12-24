from pathlib import Path
import numpy as np
import pandas as pd
from scipy.io import mmread
from sklearn.decomposition import PCA
from sklearn.preprocessing import StandardScaler
import matplotlib.pyplot as plt

BASE = Path("results/GSE251966/normalized_matrices_exp1")
HVG = Path("results/GSE251966/HVG_exp1")
OUT = Path("results/GSE251966/PCA_exp1")

N_COMPONENTS = 30

for species in ["sc288", "sc5314"]:
    print(f"\n===== PCA: {species} =====")

    matrix = mmread(BASE / species / "log1p_cp10k.mtx").tocsr()
    genes = pd.read_csv(
        BASE / species / "genes.tsv",
        sep="\t",
        header=None
    ).iloc[:, 0].astype(str).to_numpy()

    barcodes = pd.read_csv(
        BASE / species / "barcodes.tsv",
        sep="\t",
        header=None
    ).iloc[:, 0].astype(str).to_numpy()

    metadata = pd.read_csv(
        Path("results/GSE251966/species_specific_matrices_exp1")
        / species / "metadata.tsv",
        sep="\t"
    )

    hvg_table = pd.read_csv(
        HVG / species / "highly_variable_genes.tsv",
        sep="\t"
    )

    hvg_genes = hvg_table["gene"].astype(str).tolist()
    gene_indices = np.where(np.isin(genes, hvg_genes))[0]

    X = matrix[gene_indices, :].T.toarray()

    n_components = min(
        N_COMPONENTS,
        X.shape[0] - 1,
        X.shape[1] - 1
    )

    scaler = StandardScaler()
    X_scaled = scaler.fit_transform(X)

    pca = PCA(n_components=n_components, random_state=42)
    embeddings = pca.fit_transform(X_scaled)

    output_dir = OUT / species
    output_dir.mkdir(parents=True, exist_ok=True)

    pc_columns = [f"PC{i+1}" for i in range(n_components)]

    embedding_df = pd.DataFrame(
        embeddings,
        columns=pc_columns
    )
    embedding_df.insert(0, "barcode", barcodes)
    assert len(embedding_df) == len(metadata)
    assert np.array_equal(
        embedding_df["barcode"].to_numpy(),
        metadata["barcode"].to_numpy()
    )

    embedding_df = pd.concat(
        [
            embedding_df.reset_index(drop=True),
            metadata.drop(columns=["barcode"]).reset_index(drop=True)
        ],
        axis=1
    )

    embedding_df.to_csv(
        output_dir / "pca_embeddings.tsv",
        sep="\t",
        index=False
    )

    variance_df = pd.DataFrame({
        "PC": pc_columns,
        "explained_variance_ratio": pca.explained_variance_ratio_,
        "cumulative_variance": np.cumsum(
            pca.explained_variance_ratio_
        )
    })

    variance_df.to_csv(
        output_dir / "pca_variance.tsv",
        sep="\t",
        index=False
    )

    loadings_df = pd.DataFrame(
        pca.components_.T,
        columns=pc_columns
    )
    loadings_df.insert(0, "gene", genes[gene_indices])

    loadings_df.to_csv(
        output_dir / "pca_gene_loadings.tsv",
        sep="\t",
        index=False
    )

    plt.figure(figsize=(8, 5))
    plt.plot(
        range(1, n_components + 1),
        pca.explained_variance_ratio_,
        marker="o"
    )
    plt.xlabel("Principal component")
    plt.ylabel("Explained variance ratio")
    plt.title(f"PCA variance - {species}")
    plt.tight_layout()
    plt.savefig(output_dir / "pca_variance.png", dpi=300)
    plt.close()

    plt.figure(figsize=(8, 6))
    samples = embedding_df["sample"].unique()

    for sample in samples:
        subset = embedding_df[embedding_df["sample"] == sample]
        plt.scatter(
            subset["PC1"],
            subset["PC2"],
            label=sample,
            alpha=0.65,
            s=18
        )

    plt.xlabel(
        f"PC1 ({pca.explained_variance_ratio_[0]*100:.2f}%)"
    )
    plt.ylabel(
        f"PC2 ({pca.explained_variance_ratio_[1]*100:.2f}%)"
    )
    plt.title(f"PCA by sample - {species}")
    plt.legend()
    plt.tight_layout()
    plt.savefig(output_dir / "pca_by_sample.png", dpi=300)
    plt.close()

    print("Cells:", X.shape[0])
    print("HVGs:", X.shape[1])
    print("Components:", n_components)
    print(
        "PC1 variance:",
        round(pca.explained_variance_ratio_[0] * 100, 2), "%"
    )
    print(
        "PC1-PC2 cumulative variance:",
        round(np.sum(pca.explained_variance_ratio_[:2]) * 100, 2), "%"
    )
    print(
        "PC1-PC10 cumulative variance:",
        round(np.sum(pca.explained_variance_ratio_[:10]) * 100, 2), "%"
    )

print("\nPCA ANALYSIS COMPLETE")
