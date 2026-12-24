import csv
from pathlib import Path
from Bio import SeqIO

out = Path("results/GSE251966/gene_similarity/cds_comparison")

manifest_path = out / "CDS_extraction_manifest.tsv"

with open(manifest_path, encoding="utf-8") as handle:
    rows = list(csv.DictReader(handle, delimiter="\t"))

files = {
    "Candida_SC5314": out / "Candida_SC5314_target_CDS.fa",
    "S288C": out / "S288C_target_CDS.fa",
}

checks = []

for species, fasta_path in files.items():
    records = list(SeqIO.parse(fasta_path, "fasta"))
    species_rows = [r for r in rows if r["species"] == species]

    manifest_by_gene = {
        r["gene_id"]: int(r["length_bp"])
        for r in species_rows
    }

    fasta_by_gene = {}
    for record in records:
        gene_id = record.id.split("|")[0]
        if gene_id in fasta_by_gene:
            raise ValueError(f"Duplicate FASTA gene: {gene_id}")
        fasta_by_gene[gene_id] = len(record.seq)

    print(f"\n{species}")
    print("FASTA records:", len(records))
    print("Manifest records:", len(species_rows))

    if set(fasta_by_gene) != set(manifest_by_gene):
        raise ValueError("FASTA and manifest gene IDs do not match")

    for gene_id, length in sorted(fasta_by_gene.items()):
        manifest_length = manifest_by_gene[gene_id]
        divisible_by_3 = length % 3 == 0
        matches = length == manifest_length

        print(
            gene_id,
            "length =", length,
            "manifest_match =", matches,
            "length_mod_3 =", length % 3
        )

        if not matches:
            raise ValueError(f"Length mismatch: {gene_id}")

        checks.append({
            "species": species,
            "gene_id": gene_id,
            "length_bp": length,
            "manifest_match": matches,
            "length_mod_3": length % 3,
            "divisible_by_3": divisible_by_3,
        })

result = out / "CDS_validation.tsv"

with open(result, "w", newline="", encoding="utf-8") as handle:
    writer = csv.DictWriter(
        handle,
        fieldnames=checks[0].keys(),
        delimiter="\t"
    )
    writer.writeheader()
    writer.writerows(checks)

print("\nValidation completed.")
print("Total validated sequences:", len(checks))
print("Report:", result)
