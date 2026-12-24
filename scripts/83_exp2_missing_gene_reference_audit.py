from pathlib import Path
import pandas as pd

genes = [
    "W5Q_03468",
    "W5Q_03476",
    "W5Q_04664",
]

root = Path("results/GSE251966/gene_similarity/cds_comparison")

files = [
    root / "CDS_extraction_manifest.tsv",
    root / "full_genome_blast_hits_annotated.tsv",
    root / "CDS_hit_categories.tsv",
]

for path in files:
    print("\n" + "=" * 75)
    print(path)
    print("=" * 75)

    if not path.exists():
        print("FILE NOT FOUND")
        continue

    df = pd.read_csv(path, sep="\t", dtype=str)

    gene_columns = [
        c for c in df.columns
        if c in ["gene_id", "query_gene", "source_gene"]
    ]

    found = False

    for col in gene_columns:
        subset = df[df[col].isin(genes)]

        if not subset.empty:
            found = True
            print(f"\nMatches in column: {col}")
            print(subset.to_string(index=False))

    if not found:
        print("No matching gene IDs found.")

print("\nAUDIT COMPLETED")
