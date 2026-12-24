#!/usr/bin/env python3

import re
import csv
from pathlib import Path
from collections import defaultdict

from Bio import SeqIO
from Bio.Seq import Seq
from Bio.SeqRecord import SeqRecord

BASE = Path(".")
OUT = BASE / "results/GSE251966/gene_similarity/cds_comparison"
OUT.mkdir(parents=True, exist_ok=True)

DATASETS = {
    "Candida_SC5314": {
        "gtf": BASE / "notebooks/GCA_000784635.1_Cand_albi_SC5314_V4_genomic.gtf",
        "fasta": OUT / "Candida_SC5314_genome.fa",
        "genes": {
            "W5Q_03944",  # pyruvate decarboxylase
            "W5Q_03198",  # GAPDH
            "W5Q_00818",  # enolase 1
            "W5Q_04524",  # alcohol dehydrogenase 1
            "W5Q_00806",  # elongation factor 1-alpha
        },
    },
    "S288C": {
        "gtf": BASE / "notebooks/GCF_000146045.2_R64_genomic.gtf",
        "fasta": OUT / "S288C_genome.fa",
        "genes": {
            "YLR044C",    # PDC1
            "YGR192C",    # TDH3
            "YHR174W",    # ENO2
            "YPR080W",    # TEF1
            "YBR118W",    # TEF2
        },
    },
}

def parse_attributes(attr_text):
    result = {}
    for key, value in re.findall(r'(\S+)\s+"([^"]*)"', attr_text):
        result[key] = value
    return result

def extract_dataset(name, config):
    print(f"\nProcessing: {name}")

    genome = SeqIO.to_dict(SeqIO.parse(config["fasta"], "fasta"))

    cds_groups = defaultdict(list)
    partial_genes = set()

    with open(config["gtf"], encoding="utf-8") as handle:
        for line_number, line in enumerate(handle, 1):
            if not line.strip() or line.startswith("#"):
                continue

            fields = re.split(r"\s+", line.rstrip(), maxsplit=8)

            if len(fields) != 9:
                continue

            contig, source, feature, start, end, score, strand, phase, attr = fields
            attributes = parse_attributes(attr)
            gene_id = attributes.get("gene_id")

            if gene_id not in config["genes"]:
                continue

            if attributes.get("partial") == "true":
                partial_genes.add(gene_id)

            if feature != "CDS":
                continue

            transcript_id = attributes.get("transcript_id")
            if not transcript_id:
                raise ValueError(
                    f"Missing transcript_id: {config['gtf']} line {line_number}"
                )

            if contig not in genome:
                raise ValueError(
                    f"Contig {contig} not found in FASTA: {name}"
                )

            cds_groups[(gene_id, transcript_id)].append({
                "contig": contig,
                "start": int(start),
                "end": int(end),
                "strand": strand,
                "phase": phase,
                "product": attributes.get("product", ""),
            })

    records = []
    manifest = []

    for (gene_id, transcript_id), segments in sorted(cds_groups.items()):
        strands = {segment["strand"] for segment in segments}
        contigs = {segment["contig"] for segment in segments}

        if len(strands) != 1 or len(contigs) != 1:
            raise ValueError(f"Inconsistent CDS segments: {gene_id}")

        strand = strands.pop()

        # Sort fragments in transcriptional direction.
        segments.sort(
            key=lambda x: x["start"],
            reverse=(strand == "-")
        )

        pieces = []

        for segment in segments:
            sequence = genome[segment["contig"]].seq[
                segment["start"] - 1:segment["end"]
            ]

            if strand == "-":
                sequence = sequence.reverse_complement()

            pieces.append(sequence)

        cds = Seq("").join(pieces)

        if not cds:
            raise ValueError(f"Empty CDS: {gene_id}")

        product = segments[0]["product"]
        header = f"{gene_id}|{transcript_id}|{product}"

        records.append(
            SeqRecord(cds, id=header, description="")
        )

        manifest.append({
            "species": name,
            "gene_id": gene_id,
            "transcript_id": transcript_id,
            "product": product,
            "length_bp": len(cds),
            "strand": strand,
            "contig": segments[0]["contig"],
            "segments": len(segments),
            "phases": ",".join(str(x["phase"]) for x in segments),
            "partial_gene_annotation": gene_id in partial_genes,
            "length_mod_3": len(cds) % 3,
        })

    output_fasta = OUT / f"{name}_target_CDS.fa"
    SeqIO.write(records, output_fasta, "fasta")

    print(f"Genes requested: {len(config['genes'])}")
    print(f"CDS transcripts extracted: {len(records)}")
    print(f"FASTA: {output_fasta}")

    missing = config["genes"] - {row["gene_id"] for row in manifest}
    if missing:
        print("WARNING - genes not found:", ", ".join(sorted(missing)))

    return manifest

all_rows = []

for name, config in DATASETS.items():
    all_rows.extend(extract_dataset(name, config))

manifest_file = OUT / "CDS_extraction_manifest.tsv"

with open(manifest_file, "w", newline="", encoding="utf-8") as handle:
    writer = csv.DictWriter(
        handle,
        fieldnames=list(all_rows[0].keys()),
        delimiter="\t"
    )
    writer.writeheader()
    writer.writerows(all_rows)

print("\nExtraction completed.")
print("Manifest:", manifest_file)
print("Total CDS transcripts:", len(all_rows))
