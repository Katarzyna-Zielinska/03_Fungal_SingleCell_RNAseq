#!/usr/bin/env python3

from pathlib import Path
import re
import pandas as pd

# --------------------------------------------------
# PATHS
# --------------------------------------------------

GTF = Path("notebooks/GCF_000146045.2_R64_genomic.gtf")

BLAST = Path(
    "results/GSE251966/exp2_species_QC/"
    "gene_level_audit/recurrent_gene_comparison/"
    "cds_extension/blastn/"
    "recurrent_11_CDS_vs_S288C_genome.tsv"
)

OUT = Path(
    "results/GSE251966/exp2_species_QC/"
    "gene_level_audit/recurrent_gene_comparison/"
    "cds_extension/blastn/annotation"
)

OUT.mkdir(parents=True, exist_ok=True)

BLAST_COLUMNS = [
    "qseqid", "sseqid", "pident", "length",
    "mismatch", "gapopen", "qstart", "qend",
    "sstart", "send", "evalue", "bitscore",
    "qlen", "slen", "qcovhsp"
]

# --------------------------------------------------
# HELPERS
# --------------------------------------------------

def parse_attributes(text):
    return dict(
        re.findall(r'(\S+)\s+"([^"]*)"', text)
    )


# --------------------------------------------------
# LOAD BLAST
# --------------------------------------------------

blast = pd.read_csv(
    BLAST,
    sep="\t",
    names=BLAST_COLUMNS
)

print("BLAST HSP records:", len(blast))
print("Query genes:", blast["qseqid"].nunique())
print("Subject contigs:", blast["sseqid"].nunique())

# --------------------------------------------------
# READ GTF GENE FEATURES
# --------------------------------------------------

genes = []

with GTF.open(encoding="utf-8") as handle:
    for line in handle:

        if not line.strip() or line.startswith("#"):
            continue

        fields = line.rstrip("\n").split("\t")

        if len(fields) != 9:
            continue

        contig, source, feature, start, end, score, strand, phase, attr_text = fields

        if feature != "gene":
            continue

        attrs = parse_attributes(attr_text)

        genes.append({
            "gtf_contig": contig,
            "gene_start": int(start),
            "gene_end": int(end),
            "gene_strand": strand,
            "gene_id": attrs.get("gene_id", ""),
            "gene_name": attrs.get("gene_name", ""),
            "gene_biotype": attrs.get("gene_biotype", ""),
            "gene_description": attrs.get("description", ""),
            "gene_product": attrs.get("product", ""),
        })

gene_df = pd.DataFrame(genes)

print("GTF gene features:", len(gene_df))
print("GTF contigs:", gene_df["gtf_contig"].nunique())

# --------------------------------------------------
# CONTIG VALIDATION
# --------------------------------------------------

blast_contigs = set(blast["sseqid"])
gtf_contigs = set(gene_df["gtf_contig"])

print("\n=== CONTIG VALIDATION ===")
print("BLAST contigs found in GTF:", len(blast_contigs & gtf_contigs))
print("BLAST contigs absent from GTF:", sorted(blast_contigs - gtf_contigs))

# --------------------------------------------------
# ANNOTATE EACH HSP
# --------------------------------------------------

annotated = []

for _, hit in blast.iterrows():

    subject_start = min(int(hit["sstart"]), int(hit["send"]))
    subject_end = max(int(hit["sstart"]), int(hit["send"]))

    candidates = gene_df[
        (gene_df["gtf_contig"] == hit["sseqid"]) &
        (gene_df["gene_start"] <= subject_end) &
        (gene_df["gene_end"] >= subject_start)
    ]

    if candidates.empty:
        annotated.append({
            **hit.to_dict(),
            "gene_id": "",
            "gene_name": "",
            "gene_biotype": "",
            "gene_description": "",
            "gene_product": "",
            "gene_start": None,
            "gene_end": None,
            "gene_strand": "",
            "overlap_bp": 0,
            "hsp_overlap_pct": 0.0,
            "gene_overlap_pct": 0.0,
            "annotation_status": "NO_GENE_OVERLAP",
        })
        continue

    for _, gene in candidates.iterrows():

        overlap_start = max(
            subject_start,
            int(gene["gene_start"])
        )

        overlap_end = min(
            subject_end,
            int(gene["gene_end"])
        )

        overlap_bp = max(
            0,
            overlap_end - overlap_start + 1
        )

        hsp_length = subject_end - subject_start + 1
        gene_length = (
            int(gene["gene_end"]) -
            int(gene["gene_start"]) + 1
        )

        annotated.append({
            **hit.to_dict(),
            "gene_id": gene["gene_id"],
            "gene_name": gene["gene_name"],
            "gene_biotype": gene["gene_biotype"],
            "gene_description": gene["gene_description"],
            "gene_product": gene["gene_product"],
            "gene_start": gene["gene_start"],
            "gene_end": gene["gene_end"],
            "gene_strand": gene["gene_strand"],
            "overlap_bp": overlap_bp,
            "hsp_overlap_pct": round(
                100 * overlap_bp / hsp_length, 3
            ),
            "gene_overlap_pct": round(
                100 * overlap_bp / gene_length, 3
            ),
            "annotation_status": "GENE_OVERLAP",
        })

# --------------------------------------------------
# SAVE FULL ANNOTATION
# --------------------------------------------------

result = pd.DataFrame(annotated)

result.to_csv(
    OUT / "recurrent_11_CDS_BLAST_annotated_all_HSP.tsv",
    sep="\t",
    index=False
)

# --------------------------------------------------
# BEST HSP PER QUERY
# --------------------------------------------------

best_hits = (
    result.sort_values(
        ["qseqid", "bitscore", "hsp_overlap_pct"],
        ascending=[True, False, False]
    )
    .groupby("qseqid", as_index=False)
    .first()
)

best_hits.to_csv(
    OUT / "recurrent_11_CDS_BLAST_best_HSP_annotated.tsv",
    sep="\t",
    index=False
)

# --------------------------------------------------
# SUMMARY
# --------------------------------------------------

print("\n=== BEST HSP ANNOTATION ===")

display_columns = [
    "qseqid",
    "sseqid",
    "gene_id",
    "gene_name",
    "gene_product",
    "pident",
    "length",
    "qcovhsp",
    "hsp_overlap_pct",
    "evalue",
    "bitscore",
    "annotation_status",
]

print(
    best_hits[display_columns].to_string(index=False)
)

print("\n=== ANNOTATION SUMMARY ===")
print(
    result["annotation_status"].value_counts().to_string()
)

print("\nOutput directory:", OUT)
print("BLAST ANNOTATION COMPLETED")
