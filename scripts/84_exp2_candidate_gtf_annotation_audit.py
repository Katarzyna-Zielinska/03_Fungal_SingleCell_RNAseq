from pathlib import Path
import re
import pandas as pd

GENES = [
    "W5Q_00806",
    "W5Q_00818",
    "W5Q_03198",
    "W5Q_03468",
    "W5Q_03476",
    "W5Q_03944",
    "W5Q_04524",
    "W5Q_04664",
]

GTF = Path(
    "notebooks/"
    "GCA_000784635.1_Cand_albi_SC5314_V4_genomic.gtf"
)

OUTDIR = Path(
    "results/GSE251966/exp2_species_QC/gene_level_audit"
)
OUTDIR.mkdir(parents=True, exist_ok=True)


def parse_attributes(attribute_string):
    attributes = {}
    for key, value in re.findall(
        r'(\S+)\s+"([^"]*)"', attribute_string
    ):
        attributes[key] = value
    return attributes


records = []

with GTF.open() as handle:
    for line in handle:
        if line.startswith("#"):
            continue

        fields = line.rstrip("\n").split("\t")

        if len(fields) != 9:
            continue

        contig, source, feature, start, end, score, strand, phase, attr = fields

        attributes = parse_attributes(attr)
        gene_id = attributes.get("gene_id")

        if gene_id not in GENES:
            continue

        records.append({
            "gene_id": gene_id,
            "feature": feature,
            "contig": contig,
            "start": int(start),
            "end": int(end),
            "strand": strand,
            "phase": phase,
            "product": attributes.get("product", ""),
            "protein_id": attributes.get("protein_id", ""),
            "transcript_id": attributes.get("transcript_id", ""),
            "partial": attributes.get("partial", ""),
            "gene_biotype": attributes.get("gene_biotype", ""),
        })


df = pd.DataFrame(records)

if df.empty:
    raise RuntimeError("No candidate genes found in GTF.")

summary = []

for gene in GENES:
    subset = df[df["gene_id"] == gene]

    if subset.empty:
        summary.append({
            "gene_id": gene,
            "annotation_status": "not_found",
        })
        continue

    gene_rows = subset[subset["feature"] == "gene"]
    cds_rows = subset[subset["feature"] == "CDS"]
    transcript_rows = subset[
        subset["feature"] == "transcript"
    ]

    reference_row = (
        gene_rows.iloc[0]
        if not gene_rows.empty
        else subset.iloc[0]
    )

    products = [
        x for x in subset["product"].unique()
        if x
    ]

    proteins = [
        x for x in subset["protein_id"].unique()
        if x
    ]

    summary.append({
        "gene_id": gene,
        "annotation_status": "present",
        "contig": reference_row["contig"],
        "start": reference_row["start"],
        "end": reference_row["end"],
        "strand": reference_row["strand"],
        "product": "; ".join(products),
        "protein_id": "; ".join(proteins),
        "partial": reference_row["partial"],
        "gene_feature_count": len(gene_rows),
        "transcript_feature_count": len(transcript_rows),
        "CDS_feature_count": len(cds_rows),
    })


result = pd.DataFrame(summary)

output = OUTDIR / "exp2_candidate_GTF_annotations.tsv"
result.to_csv(output, sep="\t", index=False)

print("\nGTF ANNOTATION SUMMARY")
print(result.to_string(index=False))

print("\nAnnotation status:")
print(result["annotation_status"].value_counts())

print(f"\nSaved: {output}")
