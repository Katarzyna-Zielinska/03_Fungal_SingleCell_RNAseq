from pathlib import Path
import numpy as np
import pandas as pd
import igraph as ig
import leidenalg
import umap
from sklearn.neighbors import NearestNeighbors
from sklearn.metrics import adjusted_rand_score
import matplotlib.pyplot as plt

BASE = Path("results/GSE251966/PCA_exp1")
OUT = Path("results/GSE251966/Leiden_exp1")

RESOLUTIONS = [0.2, 0.4, 0.6, 0.8, 1.0]
K = 15

for species in ["sc288", "sc5314"]:
    print(f"\n===== LEIDEN: {species} =====")

    pca = pd.read_csv(BASE / species / "pca_embeddings.tsv", sep="\t")
    pc_cols = [f"PC{i}" for i in range(1, 21)]
    X = pca[pc_cols].to_numpy()

    n_cells = len(X)
    k = min(K, n_cells - 1)

    nn = NearestNeighbors(n_neighbors=k + 1, metric="euclidean")
    nn.fit(X)
    distances, indices = nn.kneighbors(X)

    edges = set()
    weights = {}

    for i in range(n_cells):
        for j, distance in zip(indices[i, 1:], distances[i, 1:]):
            a, b = sorted((i, int(j)))
            if a != b:
                edges.add((a, b))
                weights[(a, b)] = max(
                    weights.get((a, b), 0),
                    float(np.exp(-distance))
                )

    edge_list = list(edges)
    graph = ig.Graph(n=n_cells, edges=edge_list, directed=False)
    graph.es["weight"] = [weights[e] for e in edge_list]

    output_dir = OUT / species
    output_dir.mkdir(parents=True, exist_ok=True)

    results = []
    assignments = {}

    for resolution in RESOLUTIONS:
        partition = leidenalg.find_partition(
            graph,
            leidenalg.RBConfigurationVertexPartition,
            weights="weight",
            resolution_parameter=resolution,
            seed=42
        )

        labels = np.asarray(partition.membership)
        assignments[resolution] = labels

        n_clusters = len(np.unique(labels))
        sizes = pd.Series(labels).value_counts().sort_index()

        results.append({
            "resolution": resolution,
            "n_clusters": n_clusters,
            "smallest_cluster": int(sizes.min()),
            "largest_cluster": int(sizes.max()),
            "modularity": partition.modularity
        })

        pca[f"leiden_{resolution:.1f}"] = labels

        print(
            f"resolution={resolution:.1f}: "
            f"clusters={n_clusters}, "
            f"sizes={sizes.tolist()}, "
            f"modularity={partition.modularity:.4f}"
        )

    stability = []
    for i, r1 in enumerate(RESOLUTIONS):
        for r2 in RESOLUTIONS[i + 1:]:
            stability.append({
                "resolution_1": r1,
                "resolution_2": r2,
                "ARI": adjusted_rand_score(
                    assignments[r1], assignments[r2]
                )
            })

    pd.DataFrame(results).to_csv(
        output_dir / "leiden_resolution_summary.tsv",
        sep="\t", index=False
    )

    pd.DataFrame(stability).to_csv(
        output_dir / "leiden_stability_ARI.tsv",
        sep="\t", index=False
    )

    pca.to_csv(
        output_dir / "leiden_cell_assignments.tsv",
        sep="\t", index=False
    )

    # UMAP plot for resolution 0.6
    selected_resolution = 0.6
    labels = assignments[selected_resolution]

    umap_df = pd.read_csv(
        Path("results/GSE251966/UMAP_exp1") /
        species / "umap_coordinates.tsv",
        sep="\t"
    )

    plt.figure(figsize=(8, 6))
    scatter = plt.scatter(
        umap_df["UMAP1"],
        umap_df["UMAP2"],
        c=labels,
        cmap="tab20",
        s=12,
        alpha=0.75
    )
    plt.xlabel("UMAP1")
    plt.ylabel("UMAP2")
    plt.title(f"Leiden clusters - {species}, resolution 0.6")
    plt.colorbar(scatter, label="Cluster")
    plt.tight_layout()
    plt.savefig(output_dir / "leiden_umap_resolution_0.6.png", dpi=300)
    plt.close()

print("\nLEIDEN CLUSTERING COMPLETE")

