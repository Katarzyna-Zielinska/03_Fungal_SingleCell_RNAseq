#!/usr/bin/env python3

from pathlib import Path
import re
import pandas as pd

GTF = Path("notebooks/GCF_000146045.2_R64_genomic.gtf")

ANNOTATION = Path(
    "results/GSE251966/exp2_species_QC/"
    "gene_level_audit/recurrent_gene_comparison/"
    "cds_extension/blastn/annotation/"
    "recurrent_11_CDS_BLAST_annotated_all_HSP.tsv"
)

OUT = ANNOTATION.parent / "recurrent_11_CDS_BLAST_functional_annotation.tsv"

def parse_attributes(text):
    return dict(re.findall(r'(\S+)\s+"([^"]*)"', text))

# Collect CDS-level products by gene_id.
products = {}

with GTF.open(encoding="utf-8") as handle:
    for line in handle:
        if line.startswith("#"):
            continue

        fields = line.rstrip("\n").split("\t")
        if len(fields) != 9 or fields[2] != "CDS":
            continue

        attrs = parse_attributes(fields[8])
        gene_id = attrs.get("gene_id")

        if not gene_id:
            continue

        entry = products.setdefault(gene_id, {
            "s288c_product": set(),
            "transcript_ids": set()
        })

        product = attrs.get("product", "")
        transcript = attrs.get("transcript_id", "")

        if product:
            entry["s288c_product"].add(product)

        if transcript:
            entry["transcript_ids"].add(transcript)

df = pd.read_csv(ANNOTATION, sep="\t")

df["s288c_product"] = df["gene_id"].map(
    lambda x: "; ".join(sorted(products.get(x, {}).get("s288c_product", set())))
)

df["s288c_transcript_id"] = df["gene_id"].map(
    lambda x: "; ".join(sorted(products.get(x, {}).get("transcript_ids", set())))
)

df["annotation_status"] = df["s288c_product"].apply(
    lambda x: "ANNOTATED" if isinstance(x, str) and x else "PRODUCT_NOT_FOUND"
)

df.to_csv(OUT, sep="\t", index=False)

print("Rows:", len(df))
print("Annotated rows:", (df["annotation_status"] == "ANNOTATED").sum())
print("Unannotated rows:", (df["annotation_status"] != "ANNOTATED").sum())

print("\n=== BEST HSP FUNCTIONAL SUMMARY ===")

best = (
    df.sort_values(
        ["qseqid", "bitscore", "hsp_overlap_pct"],
        ascending=[True, False, False]
    )
    .groupby("qseqid", as_index=False)
    .first()
)

print(
    best[
        [
            "qseqid", "gene_id", "s288c_product",
            "pident", "length", "qcovhsp",
            "evalue", "bitscore"
        ]
    ].to_string(index=False)
)

print("\nOutput:", OUT)
