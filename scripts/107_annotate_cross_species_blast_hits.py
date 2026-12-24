from pathlib import Path
import pandas as pd

blast_file = Path(
    "results/GSE251966/exp2_species_QC/"
    "gene_level_audit/blast_cross_species/"
    "S288C_candidates_vs_SC5314_genome_extended.tsv"
)

gtf_file = Path(
    "notebooks/GCA_000784635.1_Cand_albi_SC5314_V4_genomic.gtf"
)

output_dir = blast_file.parent / "GTF_annotation"
output_dir.mkdir(parents=True, exist_ok=True)

blast_columns = [
    "query", "contig", "identity", "length",
    "query_length", "qstart", "qend",
    "sstart", "send", "evalue", "bitscore", "qcovhsp"
]

blast = pd.read_csv(
    blast_file,
    sep="\t",
    names=blast_columns
)

def parse_attributes(attribute_string):
    result = {}

    for item in attribute_string.strip().split(";"):
        item = item.strip()

        if not item:
            continue

        parts = item.split(" ", 1)

        if len(parts) == 2:
            result[parts[0]] = parts[1].strip().strip('"')

    return result


annotations = []

with open(gtf_file) as handle:
    for line in handle:

        if line.startswith("#"):
            continue

        fields = line.rstrip("\n").split("\t")

        if len(fields) != 9:
            continue

        seqid, source, feature, start, end, score, strand, frame, attrs = fields

        attr = parse_attributes(attrs)

        annotations.append({
            "contig": seqid,
            "feature": feature,
            "start": int(start),
            "end": int(end),
            "strand": strand,
            "gene_id": attr.get("gene_id", ""),
            "locus_tag": attr.get("locus_tag", ""),
            "gene": attr.get("gene", ""),
            "product": attr.get("product", "")
        })

gtf = pd.DataFrame(annotations)

results = []

for _, hit in blast.iterrows():

    subject_start = min(int(hit.sstart), int(hit.send))
    subject_end = max(int(hit.sstart), int(hit.send))

    contig = hit.contig.replace("gb|", "").replace("|", "")

    overlaps = gtf[
        (gtf["contig"] == contig) &
        (gtf["start"] <= subject_end) &
        (gtf["end"] >= subject_start)
    ]

    if overlaps.empty:
        results.append({
            "query": hit["query"],
            "contig": contig,
            "blast_start": subject_start,
            "blast_end": subject_end,
            "feature": "NO_GTF_OVERLAP",
            "locus_tag": "",
            "gene": "",
            "product": ""
        })

    else:
        for _, annotation in overlaps.iterrows():

            results.append({
                "query": hit["query"],
                "contig": contig,
                "blast_start": subject_start,
                "blast_end": subject_end,
                "feature": annotation["feature"],
                "locus_tag": annotation["locus_tag"],
                "gene": annotation["gene"],
                "product": annotation["product"]
            })

result_df = pd.DataFrame(results)

output_file = output_dir / "blast_hits_GTF_annotation.tsv"
result_df.to_csv(output_file, sep="\t", index=False)

print("===== BLAST HITS – GTF ANNOTATION =====")
print(result_df.to_string(index=False))

print("\n===== VALIDATION =====")
print("BLAST HSPs:", len(blast))
print("Annotation records:", len(result_df))
print("Unannotated HSPs:",
      (result_df["feature"] == "NO_GTF_OVERLAP").sum())

print("\nSaved:", output_file)
