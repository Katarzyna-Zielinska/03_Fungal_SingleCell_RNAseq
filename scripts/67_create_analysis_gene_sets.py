#!/usr/bin/env python3

from pathlib import Path
import pandas as pd

RESULTS = Path("results/GSE251966")
AUDIT = RESULTS / "gene_feature_audit"
OUT = RESULTS / "analysis_gene_sets"

OUT.mkdir(parents=True, exist_ok=True)

common = pd.read_csv(
    AUDIT / "genes_common_to_all_samples.tsv",
    sep="\t",
    dtype=str
)["gene_id"]

union = pd.read_csv(
    AUDIT / "genes_union_all_samples.tsv",
    sep="\t",
    dtype=str
)["gene_id"]

mapping = pd.read_csv(
    "notebooks/gene_species_id.csv",
    sep=",",
    encoding="utf-8-sig",
    dtype=str
)

if mapping["gene_id"].duplicated().any():
    raise ValueError("Duplicate gene IDs in species mapping")

sc288 = set(mapping.loc[mapping["species"] == "sc288", "gene_id"])
sc5314 = set(mapping.loc[mapping["species"] == "sc5314", "gene_id"])

common_set = set(common)
union_set = set(union)

# Validate expected relationships
assert common_set == sc288, "Common feature set differs from sc288 mapping"
assert sc5314.issubset(union_set), "Some sc5314 genes missing from union"
assert len(common_set) == 6420
assert len(sc5314) == 6524

# Branch A: common sc288 feature set
branch_a = pd.DataFrame({
    "gene_id": sorted(common_set),
    "species": "sc288",
    "analysis_branch": "A_common_sc288"
})

# Branch B: full mapped exp1 feature set
branch_b = mapping[
    mapping["gene_id"].isin(union_set)
].copy()

branch_b["analysis_branch"] = "B_full_exp1"

# Unmapped features
unmapped = sorted(union_set - set(mapping["gene_id"]))

branch_a.to_csv(
    OUT / "branch_A_common_sc288_genes.tsv",
    sep="\t",
    index=False
)

branch_b.to_csv(
    OUT / "branch_B_full_exp1_genes.tsv",
    sep="\t",
    index=False
)

pd.DataFrame({"gene_id": unmapped}).to_csv(
    OUT / "unmapped_features.tsv",
    sep="\t",
    index=False
)

print("=== ANALYSIS GENE SETS ===")
print("Branch A — common sc288:", len(branch_a))
print("Branch B — full mapped exp1:", len(branch_b))
print("Unmapped features:", len(unmapped))

print("\n=== SPECIES IN BRANCH B ===")
print(branch_b["species"].value_counts().to_string())

print("\nSaved to:", OUT)
