from pathlib import Path
import pandas as pd

BASE = Path("results/GSE251966")
INPUT = BASE / "Cluster_markers_exp1_res08"
OUTPUT = BASE / "Cluster_markers_exp1_res08_annotated"

GTF_FILES = {
    "sc288": Path("notebooks/GCF_000146045.2_R64_genomic.gtf"),
    "sc5314": Path("notebooks/GCA_000784635.1_Cand_albi_SC5314_V4_genomic.gtf")
}


def parse_attributes(text):
    result = {}

    for item in text.strip().split(";"):
        item = item.strip()

        if not item:
            continue

        parts = item.split(" ", 1)

        if len(parts) == 2:
            result[parts[0]] = parts[1].strip().strip('"')

    return result


for species, gtf_path in GTF_FILES.items():

    print(f"\n===== {species} =====")

    annotation = {}

    with open(gtf_path) as handle:
        for line in handle:

            if line.startswith("#"):
                continue

            fields = line.rstrip("\n").split("\t")

            if len(fields) != 9:
                continue

            attributes = parse_attributes(fields[8])
            gene_id = attributes.get("gene_id")

            if not gene_id:
                continue

            record = annotation.setdefault(
                gene_id,
                {
                    "gene_name": "",
                    "product": "",
                    "gene_biotype": ""
                }
            )

            if attributes.get("gene"):
                record["gene_name"] = attributes["gene"]

            if attributes.get("product") and not record["product"]:
                record["product"] = attributes["product"]

            if attributes.get("gene_biotype"):
                record["gene_biotype"] = attributes["gene_biotype"]

    input_dir = INPUT / species
    output_dir = OUTPUT / species
    output_dir.mkdir(parents=True, exist_ok=True)

    files = sorted(input_dir.glob("cluster_*_markers.tsv"))

    for file in files:

        df = pd.read_csv(file, sep="\t")

        ann = pd.DataFrame.from_dict(
            annotation,
            orient="index"
        )

        ann.index.name = "gene"
        ann = ann.reset_index()

        result = df.merge(
            ann,
            on="gene",
            how="left"
        )

        result.to_csv(
            output_dir / f"{file.stem}_annotated.tsv",
            sep="\t",
            index=False
        )

        print(f"{file.name}: {len(result)} genów")

print("\nANNOTATION COMPLETE")
