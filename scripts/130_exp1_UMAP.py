from pathlib import Path
import pandas as pd
import matplotlib.pyplot as plt
import umap

BASE = Path("results/GSE251966/PCA_exp1")
OUT = Path("results/GSE251966/UMAP_exp1")

N_NEIGHBORS = 15
MIN_DIST = 0.3
N_PCS = 20

for species in ["sc288", "sc5314"]:
    print(f"\n===== UMAP: {species} =====")

    input_dir = BASE / species
    output_dir = OUT / species
    output_dir.mkdir(parents=True, exist_ok=True)

    pca = pd.read_csv(
        input_dir / "pca_embeddings.tsv",
        sep="\t"
    )

    pc_columns = [f"PC{i}" for i in range(1, N_PCS + 1)]
    X = pca[pc_columns].to_numpy()

    reducer = umap.UMAP(
        n_neighbors=N_NEIGHBORS,
        min_dist=MIN_DIST,
        n_components=2,
        metric="euclidean",
        random_state=42
    )

    coordinates = reducer.fit_transform(X)

    result = pca[["sample", "barcode"]].copy()
    result["UMAP1"] = coordinates[:, 0]
    result["UMAP2"] = coordinates[:, 1]

    result.to_csv(
        output_dir / "umap_coordinates.tsv",
        sep="\t",
        index=False
    )

    plt.figure(figsize=(8, 6))

    for sample in result["sample"].unique():
        subset = result[result["sample"] == sample]

        plt.scatter(
            subset["UMAP1"],
            subset["UMAP2"],
            label=sample,
            alpha=0.65,
            s=18
        )

    plt.xlabel("UMAP1")
    plt.ylabel("UMAP2")
    plt.title(f"UMAP by sample - {species}")
    plt.legend()
    plt.tight_layout()
    plt.savefig(output_dir / "umap_by_sample.png", dpi=300)
    plt.close()

    print("Cells:", len(result))
    print("Input dimensions:", X.shape)
    print("Neighbors:", N_NEIGHBORS)
    print("Min distance:", MIN_DIST)
    print("Output:", output_dir)
    print("Validation:", result[["UMAP1", "UMAP2"]].notna().all().all())

print("\nUMAP ANALYSIS COMPLETE")
