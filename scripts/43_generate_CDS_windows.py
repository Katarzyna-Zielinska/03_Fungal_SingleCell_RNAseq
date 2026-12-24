from pathlib import Path
from Bio import SeqIO
from Bio.SeqRecord import SeqRecord

base = Path("results/GSE251966/gene_similarity/cds_comparison")

inputs = {
    "CANDIDA": base / "Candida_SC5314_target_CDS_shortids.fa",
    "S288C": base / "S288C_target_CDS_shortids.fa",
}

lengths = [50, 75, 100, 150]
step = 25

out_dir = base / "simulated_CDS_reads"
out_dir.mkdir(exist_ok=True)

for read_length in lengths:
    records = []
    manifest = []

    for species, fasta in inputs.items():
        for record in SeqIO.parse(fasta, "fasta"):
            seq = str(record.seq).upper()
            gene = record.id

            for start in range(0, len(seq) - read_length + 1, step):
                end = start + read_length
                fragment = seq[start:end]

                read_id = f"{species}|{gene}|{start+1}-{end}"

                records.append(
                    SeqRecord(
                        record.seq[start:end],
                        id=read_id,
                        description=""
                    )
                )

                manifest.append({
                    "read_id": read_id,
                    "species": species,
                    "gene": gene,
                    "read_length": read_length,
                    "start_0based": start,
                    "end_0based": end,
                })

    fasta_out = out_dir / f"CDS_windows_{read_length}nt.fa"
    manifest_out = out_dir / f"CDS_windows_{read_length}nt_manifest.tsv"

    SeqIO.write(records, fasta_out, "fasta")

    import pandas as pd
    pd.DataFrame(manifest).to_csv(
        manifest_out, sep="\t", index=False
    )

    print(
        f"{read_length} nt: {len(records)} fragments -> {fasta_out}"
    )
