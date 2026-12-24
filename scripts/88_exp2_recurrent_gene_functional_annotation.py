from pathlib import Path
import pandas as pd

BASE = Path("results/GSE251966/exp2_species_QC/gene_level_audit")
INPUT = BASE / "recurrent_gene_comparison/exp2_sc5314_recurrent_genes_both_samples.tsv"

GTF = Path("notebooks/GCA_000784635.1_Cand_albi_SC5314_V4_genomic.gtf")

OUT = BASE / "recurrent_gene_comparison"
OUT.mkdir(parents=True, exist_ok=True)

recurrent = pd.read_csv(INPUT, sep="\t")
target_ids = set(recurrent["gene_id"].astype(str))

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

annotations = []

with GTF.open() as handle:
    for line in handle:
        if line.startswith("#"):
            continue

        fields = line.rstrip("\n").split("\t")
        if len(fields) != 9:
            continue

        seqid, source, feature, start, end, score, strand, frame, attr_text = fields

        if feature != "gene":
            continue

        attrs = parse_attributes(attr_text)
        gene_id = attrs.get("gene_id")

        if gene_id not in target_ids:
            continue

        annotations.append({
            "gene_id": gene_id,
            "seqid": seqid,
            "start": int(start),
            "end": int(end),
            "strand": strand,
            "gene_name": attrs.get("gene"),
            "gene_type": attrs.get("gene_biotype"),
            "description": attrs.get("description"),
            "raw_attributes": attr_text,
        })

annotation_df = pd.DataFrame(annotations)

if not annotation_df.empty:
    annotation_df = annotation_df.drop_duplicates("gene_id")

result = recurrent.merge(
    annotation_df,
    on="gene_id",
    how="left",
    validate="one_to_one"
)

result["gtf_annotation_found"] = result["seqid"].notna()

result.to_csv(
    OUT / "exp2_sc5314_recurrent_genes_functional_annotation.tsv",
    sep="\t",
    index=False
)

print("Liczba genów powtarzalnych:", len(recurrent))
print("Geny z adnotacją GTF:", result["gtf_annotation_found"].sum())
print("Geny bez adnotacji GTF:", (~result["gtf_annotation_found"]).sum())

print("\nANNOTATION:")
cols = [
    "gene_id",
    "gene_name",
    "description",
    "seqid",
    "start",
    "end",
    "strand",
    "gtf_annotation_found",
]

print(result[cols].to_string(index=False))

print("\nFUNCTIONAL ANNOTATION COMPLETED")
