from pathlib import Path
import pandas as pd

BASE = Path("results/GSE251966/gene_similarity/cds_comparison")

OUT = Path(
    "results/GSE251966/exp2_species_QC/"
    "gene_level_audit/recurrent_gene_comparison"
)
OUT.mkdir(parents=True, exist_ok=True)

targets = [
    "W5Q_04524",
    "W5Q_03944",
    "W5Q_03198",
    "W5Q_04664",
    "W5Q_00818",
    "W5Q_01547",
    "W5Q_03476",
    "W5Q_03468",
    "W5Q_01975",
    "W5Q_01605",
    "W5Q_05881",
]

manifest = pd.read_csv(
    BASE / "CDS_extraction_manifest.tsv",
    sep="\t"
)

blast = pd.read_csv(
    BASE / "full_genome_blast_hits_annotated.tsv",
    sep="\t"
)

categories = pd.read_csv(
    BASE / "CDS_hit_categories.tsv",
    sep="\t"
)

short = pd.read_csv(
    BASE / "short_read_mapping_summary/"
    "cross_species_hits_by_gene_90pct.tsv",
    sep="\t"
)

# Candida CDS manifest
manifest = manifest[
    manifest["species"].eq("Candida_SC5314") &
    manifest["gene_id"].isin(targets)
].copy()

# Forward BLAST: Candida query -> S288C target
blast_candida = blast[
    blast["query_gene"].isin(targets) &
    blast["target_species"].eq("S288C") &
    blast["feature_type"].eq("CDS")
].copy()

# Preserve full-length and partial categories
categories_candida = categories[
    categories["query_gene"].isin(targets) &
    categories["target_species"].eq("S288C") &
    categories["feature_type"].eq("CDS")
].copy()

# Short-read cross-species mapping
short_candida = short[
    short["query_species"].eq("CANDIDA") &
    short["source_gene"].isin(targets)
].copy()

rows = []

for gene in targets:
    m = manifest[manifest["gene_id"].eq(gene)]
    b = blast_candida[blast_candida["query_gene"].eq(gene)]
    c = categories_candida[
        categories_candida["query_gene"].eq(gene)
    ]
    s = short_candida[short_candida["source_gene"].eq(gene)]

    products = (
        "; ".join(m["product"].dropna().astype(str).unique())
        if not m.empty else ""
    )

    hits = []
    for _, hit in b.sort_values(
        "bitscore", ascending=False
    ).iterrows():
        hits.append(
            f'{hit["gene"]} '
            f'({hit["pident"]}% identity; '
            f'{hit["query_coverage"]}% coverage)'
        )

    category_counts = (
        c["category"].value_counts().to_dict()
        if not c.empty else {}
    )

    rows.append({
        "gene_id": gene,
        "CDS_extracted": not m.empty,
        "CDS_length_bp": (
            int(m.iloc[0]["length_bp"]) if not m.empty else None
        ),
        "reference_product": products,
        "number_of_S288C_CDS_hits": len(b),
        "S288C_hits": "; ".join(hits),
        "hit_categories": str(category_counts),
        "number_of_cross_species_read_hits": len(s),
        "cross_species_read_lengths": (
            ";".join(
                s["read_length"].astype(str).unique()
            ) if not s.empty else ""
        ),
    })

result = pd.DataFrame(rows)

result.to_csv(
    OUT / "exp2_recurrent_genes_CDS_BLAST_audit.tsv",
    sep="\t",
    index=False
)

print(result.to_string(index=False))

print("\nSUMMARY")
print("Recurrent genes:", len(result))
print("CDS extracted:", result["CDS_extracted"].sum())
print(
    "Genes with S288C CDS hits:",
    (result["number_of_S288C_CDS_hits"] > 0).sum()
)
print(
    "Genes with cross-species read hits:",
    (result["number_of_cross_species_read_hits"] > 0).sum()
)

print("\nAUDIT COMPLETED")
