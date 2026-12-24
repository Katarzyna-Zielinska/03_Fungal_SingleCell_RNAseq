from pathlib import Path
import random
import pandas as pd
from Bio import SeqIO

BASE = Path("results/GSE251966/gene_similarity/cds_comparison")
INPUT = BASE / "EF1alpha_four_genes_CDS.fa"
READ_DIR = BASE / "simulated_CDS_reads/EF1alpha"
OUT = READ_DIR / "with_errors"

OUT.mkdir(parents=True, exist_ok=True)

ERROR_RATES = [0.005, 0.01, 0.02]
SEED = 20261123

rng = random.Random(SEED)

# Oryginalne pozycje i identyfikatory odczytów
manifest = pd.read_csv(
    READ_DIR / "EF1alpha_simulation_manifest.tsv",
    sep="\t"
)

sequences = {
    record.id: str(record.seq).upper()
    for record in SeqIO.parse(INPUT, "fasta")
}

bases = "ACGT"

details = []

for rate in ERROR_RATES:

    rate_label = f"{rate * 100:g}".replace(".", "p")

    for length in [50, 75, 100, 150]:

        subset = manifest[manifest["read_length"] == length]

        fastq_path = OUT / (
            f"EF1alpha_reads_{length}nt_error_{rate_label}pct.fastq"
        )

        with open(fastq_path, "w") as fastq:

            for _, row in subset.iterrows():

                gene = row["source_gene"]
                start = int(row["start_0based"])
                end = int(row["end_0based"])

                original = sequences[gene][start:end]
                mutated = list(original)

                qualities = ["I"] * length
                mutations = []

                for pos in range(length):

                    if rng.random() < rate:

                        old_base = mutated[pos]
                        alternatives = [
                            base for base in bases
                            if base != old_base
                        ]
                        new_base = rng.choice(alternatives)

                        mutated[pos] = new_base
                        qualities[pos] = "5"  # Phred Q20

                        mutations.append(
                            f"{pos}:{old_base}>{new_base}"
                        )

                mutated_sequence = "".join(mutated)

                read_id = (
                    f"{row['read_id']}|error_{rate_label}pct"
                )

                fastq.write(
                    f"@{read_id}\n"
                    f"{mutated_sequence}\n"
                    f"+\n"
                    f"{''.join(qualities)}\n"
                )

                details.append({
                    "read_id": read_id,
                    "original_read_id": row["read_id"],
                    "source_gene": gene,
                    "source_species": row["source_species"],
                    "read_length": length,
                    "error_rate": rate,
                    "start_0based": start,
                    "end_0based": end,
                    "number_of_errors": len(mutations),
                    "error_positions": ";".join(mutations)
                })

        print("Created:", fastq_path)

details_df = pd.DataFrame(details)

details_path = OUT / "EF1alpha_error_simulation_manifest.tsv"
details_df.to_csv(details_path, sep="\t", index=False)

print("\n=== SIMULATION SUMMARY ===")
print(
    details_df.groupby(
        ["error_rate", "read_length"]
    )["number_of_errors"]
    .agg(["count", "sum", "mean"])
    .to_string()
)

print("\nTotal generated reads:", len(details_df))
print("Random seed:", SEED)
print("Manifest:", details_path)
