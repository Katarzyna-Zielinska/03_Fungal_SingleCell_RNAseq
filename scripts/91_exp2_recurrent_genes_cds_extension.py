#!/usr/bin/env python3

import re
from pathlib import Path
from collections import defaultdict

import pandas as pd
from Bio import SeqIO
from Bio.Seq import Seq
from Bio.SeqRecord import SeqRecord

# --------------------------------------------------
# PATHS
# --------------------------------------------------

BASE = Path("results/GSE251966/gene_similarity/cds_comparison")

GTF = Path(
    "notebooks/GCA_000784635.1_Cand_albi_SC5314_V4_genomic.gtf"
)

GENOME = BASE / "Candida_SC5314_genome.fa"

OLD_FASTA = BASE / "Candida_SC5314_target_CDS.fa"

OUT = Path(
    "results/GSE251966/exp2_species_QC/"
    "gene_level_audit/recurrent_gene_comparison/cds_extension"
)

OUT.mkdir(parents=True, exist_ok=True)

# --------------------------------------------------
# TARGET GENES
# --------------------------------------------------

all_targets = {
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
}

previously_extracted = {
    "W5Q_00806",
    "W5Q_00818",
    "W5Q_03198",
    "W5Q_03944",
    "W5Q_04524",
}

new_targets = all_targets - previously_extracted

# W5Q_00806 is retained because it is part of the
# previous CDS extraction and was not in the 11-gene
# recurrent set. The recurrent set itself contains 11 genes.

# --------------------------------------------------
# HELPERS
# --------------------------------------------------

def parse_attributes(text):
    return dict(
        re.findall(r'(\S+)\s+"([^"]*)"', text)
    )


def extract_cds(gene_id, segments, genome):
    strands = {x["strand"] for x in segments}
    contigs = {x["contig"] for x in segments}

    if len(strands) != 1 or len(contigs) != 1:
        raise ValueError(
            f"Inconsistent strand/contig for {gene_id}"
        )

    strand = next(iter(strands))
    contig = next(iter(contigs))

    segments = sorted(
        segments,
        key=lambda x: x["start"],
        reverse=(strand == "-")
    )

    pieces = []

    for segment in segments:
        sequence = genome[contig].seq[
            segment["start"] - 1:segment["end"]
        ]

        if strand == "-":
            sequence = sequence.reverse_complement()

        if len(sequence) != (
            segment["end"] - segment["start"] + 1
        ):
            raise ValueError(
                f"Coordinate extraction error: {gene_id}"
            )

        pieces.append(sequence)

    return Seq("").join(pieces)


# --------------------------------------------------
# LOAD GENOME
# --------------------------------------------------

print("Loading reference genome...")

genome = SeqIO.to_dict(
    SeqIO.parse(GENOME, "fasta")
)

print("Genome contigs:", len(genome))

# --------------------------------------------------
# READ GTF
# --------------------------------------------------

gene_metadata = {}
cds_groups = defaultdict(list)

with GTF.open(encoding="utf-8") as handle:

    for line_number, line in enumerate(handle, 1):

        if not line.strip() or line.startswith("#"):
            continue

        fields = line.rstrip("\n").split("\t")

        if len(fields) != 9:
            continue

        (
            contig, source, feature, start, end,
            score, strand, phase, attr_text
        ) = fields

        attrs = parse_attributes(attr_text)
        gene_id = attrs.get("gene_id")

        if gene_id not in all_targets:
            continue

        if contig not in genome:
            raise ValueError(
                f"Contig missing from FASTA: {contig}"
            )

        if feature == "gene":
            gene_metadata[gene_id] = {
                "gene_partial": attrs.get("partial", ""),
                "gene_biotype": attrs.get("gene_biotype", ""),
            }

        if feature != "CDS":
            continue

        transcript_id = attrs.get("transcript_id")

        if not transcript_id:
            raise ValueError(
                f"Missing transcript_id: {gene_id}"
            )

        if phase not in {"0", "1", "2"}:
            raise ValueError(
                f"Invalid CDS phase: {gene_id}, {phase}"
            )

        cds_groups[(gene_id, transcript_id)].append({
            "contig": contig,
            "start": int(start),
            "end": int(end),
            "strand": strand,
            "phase": phase,
            "product": attrs.get("product", ""),
            "partial": attrs.get("partial", ""),
        })

# --------------------------------------------------
# EXTRACT TARGET CDS
# --------------------------------------------------

records = []
manifest = []

for (gene_id, transcript_id), segments in sorted(
    cds_groups.items()
):

    sequence = extract_cds(
        gene_id,
        segments,
        genome
    )

    if len(sequence) == 0:
        raise ValueError(f"Empty CDS: {gene_id}")

    if len(sequence) % 3 != 0:
        raise ValueError(
            f"CDS length not divisible by 3: {gene_id}"
        )

    strand = segments[0]["strand"]
    contig = segments[0]["contig"]
    product = segments[0]["product"]

    metadata = gene_metadata.get(gene_id, {})

    record = SeqRecord(
        sequence,
        id=gene_id,
        description=f"{transcript_id}|{product}"
    )

    records.append(record)

    manifest.append({
        "gene_id": gene_id,
        "transcript_id": transcript_id,
        "product": product,
        "length_bp": len(sequence),
        "strand": strand,
        "contig": contig,
        "segments": len(segments),
        "phases": ",".join(
            x["phase"] for x in segments
        ),
        "gene_partial_annotation": metadata.get(
            "gene_partial", ""
        ),
        "CDS_partial_annotation": ";".join(
            x["partial"] for x in segments
        ),
        "length_mod_3": len(sequence) % 3,
    })

manifest_df = pd.DataFrame(manifest)

if manifest_df["gene_id"].duplicated().any():
    raise ValueError(
        "Multiple CDS transcripts detected for a target gene. "
        "Review transcript selection before proceeding."
    )

found = set(manifest_df["gene_id"])

missing = all_targets - found

if missing:
    raise ValueError(
        f"Missing CDS records: {sorted(missing)}"
    )

# --------------------------------------------------
# SAVE SEVEN NEW CDS
# --------------------------------------------------

new_records = [
    record for record in records
    if record.id in new_targets
]

SeqIO.write(
    new_records,
    OUT / "additional_7_CDS.fa",
    "fasta"
)

# --------------------------------------------------
# SAVE ELEVEN RECURRENT CDS
# --------------------------------------------------

recurrent_records = [
    record for record in records
    if record.id in all_targets
]

SeqIO.write(
    recurrent_records,
    OUT / "recurrent_11_CDS.fa",
    "fasta"
)

# --------------------------------------------------
# SAVE MANIFEST
# --------------------------------------------------

manifest_df.to_csv(
    OUT / "recurrent_11_CDS_manifest.tsv",
    sep="\t",
    index=False
)

# --------------------------------------------------
# VALIDATE AGAINST PREVIOUS FIVE CDS
# --------------------------------------------------

old_records = {
    record.id.split("|")[0]: str(record.seq).upper()
    for record in SeqIO.parse(OLD_FASTA, "fasta")
}

validation = []

for record in recurrent_records:

    gene_id = record.id
    new_sequence = str(record.seq).upper()

    old_sequence = old_records.get(gene_id)

    if gene_id in previously_extracted:

        if old_sequence is None:
            status = "OLD_SEQUENCE_MISSING"
        elif old_sequence == new_sequence:
            status = "IDENTICAL_TO_PREVIOUS"
        else:
            status = "SEQUENCE_DIFFERENCE"

    else:
        status = "NEWLY_EXTRACTED"

    validation.append({
        "gene_id": gene_id,
        "length_bp": len(new_sequence),
        "length_mod_3": len(new_sequence) % 3,
        "previous_sequence_status": status,
    })

validation_df = pd.DataFrame(validation)

validation_df.to_csv(
    OUT / "recurrent_11_CDS_validation.tsv",
    sep="\t",
    index=False
)

# --------------------------------------------------
# FINAL REPORT
# --------------------------------------------------

print("\n=== EXTRACTION SUMMARY ===")
print("Requested recurrent genes:", len(all_targets))
print("Extracted CDS:", len(recurrent_records))
print("Newly extracted CDS:", len(new_records))
print("Missing genes:", len(missing))

print("\n=== SEQUENCE VALIDATION ===")
print(validation_df.to_string(index=False))

print("\n=== MANIFEST ===")
print(
    manifest_df[
        ["gene_id", "product", "length_bp", "strand",
         "segments", "gene_partial_annotation"]
    ].to_string(index=False)
)

print("\n=== OUTPUT FILES ===")
for path in sorted(OUT.iterdir()):
    print(path, path.stat().st_size, "bytes")

print("\nCDS EXTENSION COMPLETED")
