from pathlib import Path
import pandas as pd

BASE = Path("results/GSE251966")
OUTPUT = BASE / "Final_cluster_comparison"
OUTPUT.mkdir(parents=True, exist_ok=True)

CONFIG = {
    "0.6": {
        "markers": BASE / "Cluster_markers_exp1",
        "annotation": BASE / "Cluster_markers_exp1",
    },
    "0.8": {
        "markers": BASE / "Cluster_markers_exp1_res08",
        "annotation": BASE / "Cluster_markers_exp1_res08_annotated",
    }
}

all_results = []

for species in ["sc288", "sc5314"]:

    assignments = pd.read_csv(
        BASE / "Leiden_exp1" / species /
        "leiden_cell_assignments.tsv",
        sep="\t"
    )

    for resolution, paths in CONFIG.items():

        cluster_column = f"leiden_{resolution}"

        for cluster in sorted(assignments[cluster_column].unique()):

            cells = assignments[
                assignments[cluster_column] == cluster
            ]

            marker_file = (
                paths["annotation"] / species /
                f"cluster_{cluster}_markers_annotated.tsv"
            )

            markers = pd.read_csv(marker_file, sep="\t")

            significant = markers[
                markers["p_adj"] < 0.05
            ].sort_values("p_adj")

            top = significant.head(10)

            marker_names = []
            for _, row in top.iterrows():
                name = row.get("gene_name")
                product = row.get("product")

                if pd.notna(name) and str(name).strip():
                    marker_names.append(str(name))
                else:
                    marker_names.append(str(row["gene"]))

            products = [
                str(x) for x in top["product"].dropna().unique()
                if str(x).strip()
            ]

            sample_counts = cells["sample"].value_counts()
            sample_summary = "; ".join(
                f"{sample}: {count} ({count / len(cells) * 100:.1f}%)"
                for sample, count in sample_counts.items()
            )

            all_results.append({
                "species": species,
                "resolution": resolution,
                "cluster": int(cluster),
                "n_cells": len(cells),
                "significant_markers_FDR05": len(significant),
                "top_markers": "; ".join(marker_names),
                "annotated_functions": "; ".join(products[:10]),
                "sample_composition": sample_summary
            })

result = pd.DataFrame(all_results)

result.to_csv(
    OUTPUT / "final_cluster_comparison.tsv",
    sep="\t",
    index=False
)

print(result.to_string(index=False))
print("\nSaved:", OUTPUT / "final_cluster_comparison.tsv")
print("\nCOMPARISON COMPLETE")
