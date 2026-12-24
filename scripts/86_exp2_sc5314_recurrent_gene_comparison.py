from pathlib import Path
import pandas as pd

BASE = Path(
    "results/GSE251966/exp2_species_QC/gene_level_audit"
)

files = {
    "exp2s1": BASE / "exp2s1_sc5314_gene_summary.tsv",
    "exp2s2": BASE / "exp2s2_sc5314_gene_summary.tsv",
}

dfs = {}

for sample, path in files.items():
    df = pd.read_csv(path, sep="\t")
    print(f"\n{sample}: {df.shape}")
    print("Kolumny:", df.columns.tolist())
    dfs[sample] = df

print("\nSC5314 GENE SUMMARY — COLUMN CHECK COMPLETED")
