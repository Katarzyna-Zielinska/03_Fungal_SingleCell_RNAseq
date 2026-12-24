from pathlib import Path
import pandas as pd

GTF = Path(
    "notebooks/GCA_000784635.1_Cand_albi_SC5314_V4_genomic.gtf"
)

OUT = Path(
    "results/GSE251966/exp2_species_QC/"
    "gene_level_audit/recurrent_gene_comparison"
)
OUT.mkdir(parents=True, exist_ok=True)

targets = [
    "W5Q_04524", "W5Q_03944", "W5Q_03198",
    "W5Q_04664", "W5Q_00818", "W5Q_01547",
    "W5Q_03476", "W5Q_03468", "W5Q_01975",
    "W5Q_01605", "W5Q_05881",
]

records = []

def parse_attributes(value):
    result = {}
    for item in value.strip().strip(";").split(";"):
        item = item.strip()
        if not item:
            continue
        parts = item.split(" ", 1)
        if len(parts) == 2:
            result[parts[0]] = parts[1].strip().strip('"')
    return result

with GTF.open() as handle:
    for line in handle:
        if line.startswith("#"):
            continue

        fields = line.rstrip("\n").split("\t")
        if len(fields) != 9:
            continue

        seqid, source, feature, start, end, score, strand, frame, attr = fields
        attrs = parse_attributes(attr)
        gene_id = attrs.get("gene_id")

        if gene_id not in targets:
            continue

        if feature not in {"gene", "transcript", "CDS"}:
            continue

        records.append({
            "gene_id": gene_id,
            "feature": feature,
            "seqid": seqid,
            "start": int(start),
            "end": int(end),
            "length_bp": int(end) - int(start) + 1,
            "strand": strand,
            "phase": frame,
            "partial": attrs.get("partial"),
            "product": attrs.get("product"),
            "transcript_id": attrs.get("transcript_id"),
            "attributes": attr,
        })

df = pd.DataFrame(records)

summary = []

for gene in targets:
    subset = df[df["gene_id"] == gene]
    cds = subset[subset["feature"] == "CDS"]

    summary.append({
        "gene_id": gene,
        "gene_records": int((subset["feature"] == "gene").sum()),
        "transcript_records": int(
            (subset["feature"] == "transcript").sum()
        ),
        "CDS_records": len(cds),
        "CDS_total_length_bp": int(cds["length_bp"].sum()),
        "CDS_contigs": ";".join(cds["seqid"].unique()),
        "CDS_partial_values": ";".join(
            cds["partial"].dropna().unique()
        ),
    })

summary_df = pd.DataFrame(summary)

df.to_csv(
    OUT / "exp2_recurrent_genes_GTF_features.tsv",
    sep="\t",
    index=False
)

summary_df.to_csv(
    OUT / "exp2_recurrent_genes_GTF_CDS_summary.tsv",
    sep="\t",
    index=False
)

print("=== GTF CDS SUMMARY ===")
print(summary_df.to_string(index=False))

print("\n=== DETAILED CDS RECORDS ===")
print(
    df[df["feature"] == "CDS"][
        ["gene_id", "seqid", "start", "end",
         "length_bp", "strand", "phase", "partial"]
    ].to_string(index=False)
)

print("\nGTF CDS AUDIT COMPLETED")
