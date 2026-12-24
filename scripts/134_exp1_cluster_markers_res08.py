from pathlib import Path
import numpy as np
import pandas as pd
from scipy.io import mmread
from scipy.stats import mannwhitneyu

BASE = Path("results/GSE251966")
RESOLUTION = "0.8"
OUT = BASE / "Cluster_markers_exp1_res08"


def bh_adjust(pvalues):
    p = np.asarray(pvalues, dtype=float)
    n = len(p)

    order = np.argsort(p)
    ranked = p[order]

    adjusted = ranked * n / np.arange(1, n + 1)
    adjusted = np.minimum.accumulate(adjusted[::-1])[::-1]

    result = np.empty(n)
    result[order] = np.clip(adjusted, 0, 1)

    return result


for species in ["sc288", "sc5314"]:

    print(f"\n===== MARKERS: {species}, Leiden {RESOLUTION} =====")

    matrix = mmread(
        BASE / "normalized_matrices_exp1" /
        species / "log1p_cp10k.mtx"
    ).tocsr()

    genes = pd.read_csv(
        BASE / "normalized_matrices_exp1" /
        species / "genes.tsv",
        sep="\t",
        header=None
    ).iloc[:, 0].astype(str).to_numpy()

    assignments = pd.read_csv(
        BASE / "Leiden_exp1" /
        species / "leiden_cell_assignments.tsv",
        sep="\t"
    )

    metadata = pd.read_csv(
        BASE / "species_specific_matrices_exp1" /
        species / "metadata.tsv",
        sep="\t"
    )

    labels = assignments[f"leiden_{RESOLUTION}"].to_numpy()

    assert matrix.shape[0] == len(genes), "Niezgodna liczba genów"
    assert matrix.shape[1] == len(labels), "Niezgodna liczba komórek"
    assert len(labels) == len(metadata), "Niezgodne metadane"

    output_dir = OUT / species
    output_dir.mkdir(parents=True, exist_ok=True)

    composition = pd.crosstab(
        pd.Series(labels, name="cluster"),
        metadata["sample"]
    )

    composition.to_csv(
        output_dir / "cluster_sample_composition.tsv",
        sep="\t"
    )

    X = matrix.toarray()
    marker_tables = []

    for cluster in np.unique(labels):

        in_cluster = labels == cluster

        n_cluster = int(in_cluster.sum())
        n_rest = int((~in_cluster).sum())

        rows = []

        for i, gene in enumerate(genes):

            a = X[i, in_cluster]
            b = X[i, ~in_cluster]

            if np.count_nonzero(a) < 3:
                continue

            pvalue = mannwhitneyu(
                a,
                b,
                alternative="greater"
            ).pvalue

            mean_a = float(np.mean(a))
            mean_b = float(np.mean(b))

            pct_a = float(np.mean(a > 0) * 100)
            pct_b = float(np.mean(b > 0) * 100)

            rows.append({
                "gene": gene,
                "cluster": int(cluster),
                "n_cluster": n_cluster,
                "n_rest": n_rest,
                "mean_cluster": mean_a,
                "mean_rest": mean_b,
                "log2_mean_ratio": np.log2(
                    (mean_a + 1e-9) / (mean_b + 1e-9)
                ),
                "pct_cluster": pct_a,
                "pct_rest": pct_b,
                "p_value": pvalue
            })

        df = pd.DataFrame(rows)

        if df.empty:
            continue

        df["p_adj"] = bh_adjust(df["p_value"])

        df = df.sort_values(
            ["p_adj", "p_value", "log2_mean_ratio"],
            ascending=[True, True, False]
        )

        df.to_csv(
            output_dir / f"cluster_{cluster}_markers.tsv",
            sep="\t",
            index=False
        )

        marker_tables.append(df)

        significant = df[df["p_adj"] < 0.05]

        print(
            f"\nCluster {cluster}: {n_cluster} komórek"
        )
        print(
            f"Markery FDR < 0.05: {len(significant)}"
        )

        print(
            significant.head(5)[
                ["gene", "log2_mean_ratio", "p_adj"]
            ].to_string(index=False)
        )

    if marker_tables:

        all_markers = pd.concat(
            marker_tables,
            ignore_index=True
        )

        all_markers.to_csv(
            output_dir / "all_cluster_markers.tsv",
            sep="\t",
            index=False
        )

    print("\nSkład klastrów według próbek:")
    print(composition.to_string())

print("\nMARKER ANALYSIS RESOLUTION 0.8 COMPLETE")
