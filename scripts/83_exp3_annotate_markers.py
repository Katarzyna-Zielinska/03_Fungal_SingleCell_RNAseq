import csv
import gzip
import re
from pathlib import Path
from collections import defaultdict

base = Path("results/GSE251966")
out = base / "EXP3_analysis"

fasta = Path(
    "data/reference/GCF_000146045.2_R64_cds_from_genomic.fna.gz"
)

# Parse NCBI FASTA annotations
annotations = {}

with gzip.open(fasta, "rt", encoding="utf-8") as f:
    for line in f:
        if not line.startswith(">"):
            continue

        header = line.strip()

        fields = dict(
            re.findall(r"\[([^=\]]+)=([^\]]*)\]", header)
        )

        locus = fields.get("locus_tag")
        if not locus:
            continue

        annotations[locus] = {
            "gene_name": fields.get("gene", locus),
            "description": fields.get("protein", ""),
            "gene_id": fields.get("db_xref", ""),
            "biotype": "protein_coding"
        }

print("Geny w adnotacji NCBI:", len(annotations))

for sample in ["exp3s1", "exp3s2"]:
    marker_path = out / f"{sample}_top5_markers.csv"

    with marker_path.open(encoding="utf-8", newline="") as f:
        markers = list(csv.DictReader(f))

    rows = []
    summary = defaultdict(lambda: {"markers": 0, "annotated": 0})

    for marker in markers:
        gene = marker["gene"]
        annotation = annotations.get(gene, {})

        row = dict(marker)
        row["gene_name"] = annotation.get("gene_name", "")
        row["description"] = annotation.get("description", "")
        row["SGD_GeneID"] = annotation.get("gene_id", "")
        row["biotype"] = annotation.get("biotype", "")
        row["annotation_status"] = (
            "annotated" if annotation else "missing"
        )

        rows.append(row)

        cluster = marker["cluster"]
        summary[cluster]["markers"] += 1
        summary[cluster]["annotated"] += bool(annotation)

    with (out / f"{sample}_top5_markers_annotated.tsv").open(
        "w", encoding="utf-8", newline=""
    ) as f:
        writer = csv.DictWriter(
            f, fieldnames=rows[0].keys(), delimiter="\t"
        )
        writer.writeheader()
        writer.writerows(rows)

    with (out / f"{sample}_annotation_summary.tsv").open(
        "w", encoding="utf-8", newline=""
    ) as f:
        writer = csv.writer(f, delimiter="\t")
        writer.writerow(["cluster", "marker_count", "annotated"])

        for cluster in sorted(summary):
            writer.writerow([
                cluster,
                summary[cluster]["markers"],
                summary[cluster]["annotated"]
            ])

    annotated = sum(r["annotation_status"] == "annotated" for r in rows)

    print(f"\n{sample}")
    print("Markery:", len(rows))
    print("Z adnotacją:", annotated)
    print("Bez adnotacji:", len(rows) - annotated)

print("\nEXP3 marker annotation completed.")
