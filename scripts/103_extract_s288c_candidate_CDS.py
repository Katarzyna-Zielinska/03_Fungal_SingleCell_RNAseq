
from pathlib import Path
import gzip
import re

ROOT = Path(".")

FASTA = (
    ROOT / "data/reference/"
    / "GCF_000146045.2_R64_cds_from_genomic.fna.gz"
)

GTF = ROOT / "notebooks/GCF_000146045.2_R64_genomic.gtf"

OUT = ROOT / "data/reference/candidate_CDS"
OUT.mkdir(parents=True, exist_ok=True)

TARGETS = {
    "YLR162W-A": "RRT15",
    "YLR272C": "YCS4",
    "YLR305C": "STT4",
}


def parse_gtf_cds(path):

    records = {gene_id: [] for gene_id in TARGETS}

    with open(path, encoding="utf-8") as handle:
        for line in handle:

            if line.startswith("#"):
                continue

            fields = line.rstrip("\n").split("\t")

            if len(fields) != 9 or fields[2] != "CDS":
                continue

            match = re.search(
                r'gene_id "([^"]+)"',
                fields[8]
            )

            if not match:
                continue

            gene_id = match.group(1)

            if gene_id in records:
                records[gene_id].append({
                    "start": int(fields[3]),
                    "end": int(fields[4]),
                    "strand": fields[6],
                    "length": int(fields[4]) - int(fields[3]) + 1,
                })

    return records


def read_target_fasta(path):

    sequences = {}
    current_header = None
    current_sequence = []

    with gzip.open(path, "rt", encoding="utf-8") as handle:

        for line in handle:

            line = line.strip()

            if not line:
                continue

            if line.startswith(">"):

                if current_header is not None:
                    sequences[current_header] = "".join(
                        current_sequence
                    )

                current_header = line
                current_sequence = []

            else:
                current_sequence.append(line)

        if current_header is not None:
            sequences[current_header] = "".join(
                current_sequence
            )

    return sequences


print("===== READING GTF CDS ANNOTATIONS =====")

gtf_records = parse_gtf_cds(GTF)

print("\n===== EXTRACTING TARGET FASTA RECORDS =====")

all_records = read_target_fasta(FASTA)

results = []

for locus_tag, gene_name in TARGETS.items():

    matches = [
        (header, sequence)
        for header, sequence in all_records.items()
        if f"[locus_tag={locus_tag}]" in header
    ]

    if len(matches) != 1:
        raise ValueError(
            f"{locus_tag}: expected exactly 1 FASTA record, "
            f"found {len(matches)}"
        )

    header, sequence = matches[0]

    protein_match = re.search(
        r"\[protein_id=([^\]]+)\]",
        header
    )

    location_match = re.search(
        r"\[location=([^\]]+)\]",
        header
    )

    protein_id = (
        protein_match.group(1)
        if protein_match else "unknown"
    )

    location = (
        location_match.group(1)
        if location_match else "unknown"
    )

    gtf_entries = gtf_records[locus_tag]

    if not gtf_entries:
        raise ValueError(
            f"{locus_tag}: no CDS record in GTF"
        )

    gtf_length = sum(
        item["length"] for item in gtf_entries
    )

    fasta_length = len(sequence)

    output_fasta = OUT / f"{locus_tag}.fasta"

    with open(output_fasta, "w") as handle:
        handle.write(
            f">{locus_tag}|{gene_name}|{protein_id}\n"
        )

        for i in range(0, len(sequence), 60):
            handle.write(sequence[i:i + 60] + "\n")

    results.append({
        "gene_id": locus_tag,
        "gene_name": gene_name,
        "protein_id": protein_id,
        "fasta_location": location,
        "fasta_length": fasta_length,
        "gtf_CDS_length": gtf_length,
        "length_difference": fasta_length - gtf_length,
        "sequence_file": str(output_fasta),
    })

    print(f"\n{locus_tag} ({gene_name})")
    print(f"Protein ID: {protein_id}")
    print(f"FASTA location: {location}")
    print(f"FASTA length: {fasta_length}")
    print(f"GTF CDS length: {gtf_length}")
    print(f"Difference: {fasta_length - gtf_length}")
    print(f"Saved: {output_fasta}")


# Save all three sequences in one FASTA file
combined = OUT / "S288C_three_candidate_CDS.fasta"

with open(combined, "w") as output:

    for locus_tag in TARGETS:

        sequence_file = OUT / f"{locus_tag}.fasta"

        lines = sequence_file.read_text().splitlines()

        output.write("\n".join(lines) + "\n")


# Save validation table
import csv

validation_file = OUT / "CDS_extraction_validation.tsv"

with open(
    validation_file,
    "w",
    newline="",
    encoding="utf-8"
) as handle:

    writer = csv.DictWriter(
        handle,
        fieldnames=list(results[0].keys()),
        delimiter="\t"
    )

    writer.writeheader()
    writer.writerows(results)


print("\n===== VALIDATION =====")
print(f"Extracted genes: {len(results)}")
print(f"Combined FASTA: {combined}")
print(f"Validation table: {validation_file}")

print("\nSCRIPT 103 COMPLETED.")
