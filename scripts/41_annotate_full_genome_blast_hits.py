from pathlib import Path
import pandas as pd
import re

BASE = Path("results/GSE251966/gene_similarity/cds_comparison")
BLAST = BASE / "blast_results"

CANDIDA_GTF = Path(
    "notebooks/GCA_000784635.1_Cand_albi_SC5314_V4_genomic.gtf"
)
S288C_GTF = Path(
    "notebooks/GCF_000146045.2_R64_genomic.gtf"
)

COLUMNS = [
    "qseqid", "sseqid", "pident", "length", "mismatch",
    "gapopen", "qstart", "qend", "sstart", "send",
    "evalue", "bitscore", "qlen", "qcovhsp"
]


def parse_attributes(attribute_string):
    attributes = {}
    for match in re.finditer(r'(\S+)\s+"([^"]*)"', attribute_string):
        attributes[match.group(1)] = match.group(2)
    return attributes


def load_gtf(path):
    records = []

    with open(path) as handle:
        for line in handle:
            if not line.strip() or line.startswith("#"):
                continue

            fields = line.rstrip("\n").split("\t")

            if len(fields) != 9:
                continue

            chrom, source, feature, start, end, score, strand, phase, attr = fields

            if feature not in {"gene", "transcript", "CDS"}:
                continue

            a = parse_attributes(attr)

            records.append({
                "chrom": chrom,
                "feature": feature,
                "start": int(start),
                "end": int(end),
                "strand": strand,
                "gene_id": a.get("gene_id", ""),
                "gene": a.get("gene", ""),
                "locus_tag": a.get("locus_tag", ""),
                "product": a.get("product", ""),
                "partial": a.get("partial", ""),
            })

    return pd.DataFrame(records)


def annotate_hits(blast_file, gtf, target_species):
    df = pd.read_csv(blast_file, sep="\t", names=COLUMNS)

    annotations = []

    for _, hit in df.iterrows():
        chrom = hit["sseqid"]
        hit_start = min(int(hit["sstart"]), int(hit["send"]))
        hit_end = max(int(hit["sstart"]), int(hit["send"]))

        candidates = gtf[
            (gtf["chrom"] == chrom) &
            (gtf["start"] <= hit_end) &
            (gtf["end"] >= hit_start)
        ].copy()

        for feature_type in ["CDS", "gene", "transcript"]:
            subset = candidates[candidates["feature"] == feature_type]

            for _, gene in subset.iterrows():
                overlap = max(
                    0,
                    min(hit_end, gene["end"]) -
                    max(hit_start, gene["start"]) + 1
                )

                annotations.append({
                    "query_gene": hit["qseqid"],
                    "target_species": target_species,
                    "target_sequence": chrom,
                    "hit_start": hit_start,
                    "hit_end": hit_end,
                    "hit_strand": "+" if hit["sstart"] <= hit["send"] else "-",
                    "pident": hit["pident"],
                    "alignment_length": hit["length"],
                    "query_coverage": hit["qcovhsp"],
                    "bitscore": hit["bitscore"],
                    "evalue": hit["evalue"],
                    "feature_type": feature_type,
                    "gene_id": gene["gene_id"],
                    "gene": gene["gene"],
                    "locus_tag": gene["locus_tag"],
                    "product": gene["product"],
                    "gene_start": gene["start"],
                    "gene_end": gene["end"],
                    "gene_strand": gene["strand"],
                    "overlap_bp": overlap,
                    "partial": gene["partial"],
                })

    return pd.DataFrame(annotations)


candida_gtf = load_gtf(CANDIDA_GTF)
s288c_gtf = load_gtf(S288C_GTF)

print("Loaded GTF records:")
print("Candida:", len(candida_gtf))
print("S288C:", len(s288c_gtf))

results = []

results.append(
    annotate_hits(
        BLAST / "Candida_CDS_vs_S288C_full_genome.tsv",
        s288c_gtf,
        "S288C"
    )
)

results.append(
    annotate_hits(
        BLAST / "S288C_CDS_vs_Candida_full_genome.tsv",
        candida_gtf,
        "Candida_SC5314"
    )
)

combined = pd.concat(results, ignore_index=True)

output = BASE / "full_genome_blast_hits_annotated.tsv"
combined.to_csv(output, sep="\t", index=False)

print("\nAnnotated rows:", len(combined))
print("Output:", output)

print("\nAnnotations by target species and feature:")
print(
    combined.groupby(["target_species", "feature_type"])
    .size()
    .to_string()
)

print("\nCDS annotations:")
print(
    combined[combined["feature_type"] == "CDS"][
        ["query_gene", "target_species", "gene_id", "gene",
         "product", "pident", "query_coverage", "overlap_bp"]
    ].to_string(index=False)
)
