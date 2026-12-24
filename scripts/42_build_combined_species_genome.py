from pathlib import Path
from Bio import SeqIO

base = Path("results/GSE251966/gene_similarity/cds_comparison")

inputs = {
    "CANDIDA": base / "Candida_SC5314_genome.fa",
    "S288C": base / "S288C_genome.fa",
}

output = base / "combined_species_genome.fa"

count = 0

with open(output, "w") as out:
    for species, fasta in inputs.items():
        for record in SeqIO.parse(fasta, "fasta"):
            record.id = f"{species}|{record.id}"
            record.description = ""
            SeqIO.write(record, out, "fasta")
            count += 1

print(f"Sequences added: {count}")
print(f"Output: {output}")
