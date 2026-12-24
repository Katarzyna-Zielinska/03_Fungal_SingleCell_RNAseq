
from pathlib import Path
import gzip
import re

ROOT = Path(".")

FASTA = (
    ROOT / "data/reference/"
    / "GCA_000784635.1_Cand_albi_SC5314_V4_cds_from_genomic.fna.gz"
)

OUT = ROOT / "data/reference/candidate_CDS"
OUT.mkdir(parents=True, exist_ok=True)

TARGETS = {
    "W5Q_02167": "YCS4_homolog",
    "W5Q_06158": "STT4_homolog",
}

records = {}

with gzip.open(FASTA, "rt", encoding="utf-8") as handle:

    header = None
    sequence = []

    for line in handle:

        line = line.strip()

        if not line:
            continue

        if line.startswith(">"):

            if header is not None:
                records[header] = "".join(sequence)

            header = line
            sequence = []

        else:
            sequence.append(line)

    if header is not None:
        records[header] = "".join(sequence)


results = []

for locus_tag, label in TARGETS.items():

    matches = [
        (header, seq)
        for header, seq in records.items()
        if f"[locus_tag={locus_tag}]" in header
    ]

    if len(matches) != 1:
        raise ValueError(
            f"{locus_tag}: expected 1 record, found {len(matches)}"
        )

    header, seq = matches[0]

    protein_match = re.search(
        r"\[protein_id=([^\]]+)\]", header
    )

    protein_id = (
        protein_match.group(1)
        if protein_match else "unknown"
    )

    output_file = OUT / f"{locus_tag}.fasta"

    with open(output_file, "w") as out:
        out.write(f">{locus_tag}|{label}|{protein_id}\n")

        for i in range(0, len(seq), 60):
            out.write(seq[i:i + 60] + "\n")

    results.append({
        "locus_tag": locus_tag,
        "label": label,
        "protein_id": protein_id,
        "length_nt": len(seq),
        "file": str(output_file),
    })

    print(f"\n{locus_tag}")
    print(f"Protein ID: {protein_id}")
    print(f"CDS length: {len(seq)} nt")
    print(f"Saved: {output_file}")


combined = OUT / "SC5314_two_homolog_CDS.fasta"

with open(combined, "w") as out:

    for locus_tag in TARGETS:

        path = OUT / f"{locus_tag}.fasta"
        out.write(path.read_text())

print("\n===== VALIDATION =====")

for item in results:
    print(item)

print(f"\nCombined FASTA: {combined}")
print("SCRIPT 104 COMPLETED.")
