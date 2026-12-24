from pathlib import Path
import pandas as pd

BASE = Path("results/GSE251966")
OUT = BASE / "Cluster_markers_exp1"

ANNOTATIONS = {
    "sc288": Path("notebooks/GCF_000146045.2_R64_genomic.gtf"),
    "sc5314": Path("notebooks/GCA_000784635.1_Cand_albi_SC5314_V4_genomic.gtf")
}

def parse_attributes(value):
    result = {}
    for item in value.strip().split(";"):
        item = item.strip()
        if not item:
            continue
        parts = item.split(" ", 1)
        if len(parts) == 2:
            result[parts[0]] = parts[1].strip().strip('"')
    return result

for species, gtf_path in ANNOTATIONS.items():
    print(f"\n===== {species} =====")

    annotation = {}

    with open(gtf_path) as handle:
        for line in handle:
            if line.startswith("#"):
                continue

            fields = line.rstrip("\n").split("\t")
            if len(fields) != 9:
                continue

            feature = fields[2]
            attr = parse_attributes(fields[8])
            gene_id = attr.get("gene_id")

            if not gene_id:
                continue

            record = annotation.setdefault(gene_id, {
                "gene_name": "",
                "product": "",
                "gene_biotype": ""
            })

            if attr.get("gene"):
                record["gene_name"] = attr["gene"]

            if attr.get("product") and not record["product"]:
                record["product"] = attr["product"]

            if attr.get("gene_biotype"):
                record["gene_biotype"] = attr["gene_biotype"]

    species_dir = OUT / species
    files = sorted(species_dir.glob("cluster_*_markers.tsv"))

    for file in files:
        df = pd.read_csv(file, sep="\t")

        ann = pd.DataFrame.from_dict(annotation, orient="index")
        ann.index.name = "gene"
        ann = ann.reset_index()

        result = df.merge(ann, on="gene", how="left")

        result.to_csv(
            file.with_name(file.stem + "_annotated.tsv"),
            sep="\t",
            index=False
        )

    print("Genes in GTF:", len(annotation))
    print("Marker files annotated:", len(files))

print("\nANNOTATION COMPLETE")
