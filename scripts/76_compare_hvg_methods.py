#!/usr/bin/env python3

from pathlib import Path
from itertools import combinations
import pandas as pd

RESULTS = Path("results/GSE251966")

PYTHON_DIR = RESULTS / "HVG_exploratory"
SEURAT_DIR = RESULTS / "HVG_Seurat"
SCRAN_DIR = RESULTS / "HVG_scran_v2"

OUTPUT = RESULTS / "HVG_method_comparison"

SAMPLES = ["exp1s1", "exp1s2", "exp1s3", "exp3s1", "exp3s2"]

OUTPUT.mkdir(parents=True, exist_ok=True)


def read_gene_set(path):
    df = pd.read_csv(path, sep="\t")

    if "gene_id" not in df.columns:
        raise ValueError(f"Missing gene_id column: {path}")

    genes = set(df["gene_id"].dropna().astype(str))

    if not genes:
        raise ValueError(f"Empty gene set: {path}")

    return genes


def jaccard(a, b):
    union = a | b
    return len(a & b) / len(union) if union else 0.0


summary = []
overlap_rows = []
all_method_sets = {
    "Python": {},
    "Seurat": {},
    "scran": {}
}

for sample in SAMPLES:

    print(f"\nProcessing {sample}")

    python_genes = read_gene_set(
        PYTHON_DIR / f"{sample}_top_hvg.tsv"
    )

    seurat_genes = read_gene_set(
        SEURAT_DIR / f"{sample}_Seurat_HVG_top2000.tsv"
    )

    scran_genes = read_gene_set(
        SCRAN_DIR / f"{sample}_scran_HVG.tsv"
    )

    methods = {
        "Python": python_genes,
        "Seurat": seurat_genes,
        "scran": scran_genes
    }

    all_method_sets["Python"][sample] = python_genes
    all_method_sets["Seurat"][sample] = seurat_genes
    all_method_sets["scran"][sample] = scran_genes

    pairwise = {}

    for method_a, method_b in combinations(methods, 2):

        a = methods[method_a]
        b = methods[method_b]

        intersection = a & b
        union = a | b

        pair_name = f"{method_a}_vs_{method_b}"

        pairwise[pair_name] = {
            "intersection": len(intersection),
            "jaccard": jaccard(a, b)
        }

        for gene in sorted(intersection):
            overlap_rows.append({
                "sample": sample,
                "comparison": pair_name,
                "gene_id": gene
            })

    common_all = (
        python_genes
        & seurat_genes
        & scran_genes
    )

    union_all = (
        python_genes
        | seurat_genes
        | scran_genes
    )

    summary.append({
        "sample": sample,
        "n_python": len(python_genes),
        "n_seurat": len(seurat_genes),
        "n_scran": len(scran_genes),
        "python_seurat_overlap": pairwise[
            "Python_vs_Seurat"
        ]["intersection"],
        "python_scran_overlap": pairwise[
            "Python_vs_scran"
        ]["intersection"],
        "seurat_scran_overlap": pairwise[
            "Seurat_vs_scran"
        ]["intersection"],
        "python_seurat_jaccard": pairwise[
            "Python_vs_Seurat"
        ]["jaccard"],
        "python_scran_jaccard": pairwise[
            "Python_vs_scran"
        ]["jaccard"],
        "seurat_scran_jaccard": pairwise[
            "Seurat_vs_scran"
        ]["jaccard"],
        "common_to_all_three": len(common_all),
        "union_all_three": len(union_all)
    })

    pd.DataFrame({
        "gene_id": sorted(common_all)
    }).to_csv(
        OUTPUT / f"{sample}_common_HVG_all_three.tsv",
        sep="\t",
        index=False
    )

summary_df = pd.DataFrame(summary)

summary_df.to_csv(
    OUTPUT / "HVG_method_overlap_summary.tsv",
    sep="\t",
    index=False
)

overlap_df = pd.DataFrame(overlap_rows)

overlap_df.to_csv(
    OUTPUT / "HVG_pairwise_overlap_genes.tsv",
    sep="\t",
    index=False
)

# Consensus across all five samples and three methods.
consensus_rows = []

for sample in SAMPLES:

    genes = set()

    for method in all_method_sets:
        genes.update(all_method_sets[method][sample])

    for gene in genes:

        detected_by = [
            method
            for method in all_method_sets
            if gene in all_method_sets[method][sample]
        ]

        consensus_rows.append({
            "sample": sample,
            "gene_id": gene,
            "n_methods": len(detected_by),
            "methods": ";".join(detected_by)
        })

consensus = pd.DataFrame(consensus_rows)

consensus.to_csv(
    OUTPUT / "HVG_consensus_per_sample.tsv",
    sep="\t",
    index=False
)

# Number of samples in which each gene is supported
# by all three methods.
all_three_rows = []

for sample in SAMPLES:

    common = (
        all_method_sets["Python"][sample]
        & all_method_sets["Seurat"][sample]
        & all_method_sets["scran"][sample]
    )

    for gene in common:
        all_three_rows.append({
            "sample": sample,
            "gene_id": gene
        })

all_three_df = pd.DataFrame(all_three_rows)

if not all_three_df.empty:

    recurrence = (
        all_three_df.groupby("gene_id")["sample"]
        .nunique()
        .reset_index(name="n_samples_supported_by_all_three")
        .sort_values(
            ["n_samples_supported_by_all_three", "gene_id"],
            ascending=[False, True]
        )
    )

else:
    recurrence = pd.DataFrame(
        columns=["gene_id", "n_samples_supported_by_all_three"]
    )

recurrence.to_csv(
    OUTPUT / "HVG_three_method_recurrence.tsv",
    sep="\t",
    index=False
)

print("\n=== HVG METHOD COMPARISON ===")
print(summary_df.to_string(index=False))

print("\n=== THREE-METHOD CONSENSUS RECURRENCE ===")

if not recurrence.empty:
    print(
        recurrence["n_samples_supported_by_all_three"]
        .value_counts()
        .sort_index(ascending=False)
        .to_string()
    )
else:
    print("No common genes found.")

print("\nSaved results to:")
print(OUTPUT)
