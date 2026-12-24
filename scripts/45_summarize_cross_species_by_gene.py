from pathlib import Path
import pandas as pd

base = Path("results/GSE251966/gene_similarity/cds_comparison")
summary_dir = base / "short_read_mapping_summary"
out_dir = base / "short_read_mapping_summary"

results = []

for length in [50, 75, 100, 150]:
    path = summary_dir / f"best_hits_{length}nt.tsv"
    df = pd.read_csv(path, sep="\t")

    df["source_gene"] = df["qseqid"].str.split("|").str[1]
    df["query_species"] = df["qseqid"].str.split("|").str[0]

    opposite = {
        "CANDIDA": "S288C",
        "S288C": "CANDIDA"
    }

    cross = df[
        (df["target_species"] == df["query_species"].map(opposite)) &
        (df["qcovhsp"] == 100) &
        (df["pident"] >= 90)
    ].copy()

    counts = (
        cross.groupby(["query_species", "source_gene"])
        .agg(
            cross_species_fragments=("qseqid", "nunique"),
            mean_identity=("pident", "mean"),
            mean_bitscore=("bitscore", "mean")
        )
        .reset_index()
    )

    counts["read_length"] = length
    results.append(counts)

combined = pd.concat(results, ignore_index=True)

output = out_dir / "cross_species_hits_by_gene_90pct.tsv"
combined.to_csv(output, sep="\t", index=False)

print(combined.sort_values(
    ["read_length", "cross_species_fragments"],
    ascending=[True, False]
).to_string(index=False))

print(f"\nSaved: {output}")
