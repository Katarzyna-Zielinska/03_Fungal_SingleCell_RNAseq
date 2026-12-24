from pathlib import Path
import csv

base = Path("results/GSE251966/EXP3_analysis")

inputs = {
    "exp3s1": base / "exp3s1_top5_markers_annotated.tsv",
    "exp3s2": base / "exp3s2_top5_markers_annotated.tsv",
}

all_signatures = []
report = [
    "# EXP3 – gene signatures of transcriptomic clusters",
    "",
    "Signatures are based on annotated positive cluster markers.",
    "Only markers with adjusted p-value < 0.05 are included.",
    "These profiles do not establish definitive cell identities.",
    "",
]

for sample, path in inputs.items():
    with path.open(encoding="utf-8", newline="") as handle:
        rows = list(csv.DictReader(handle, delimiter="\t"))

    rows = [
        row for row in rows
        if row.get("p_val_adj")
        and float(row["p_val_adj"]) < 0.05
    ]

    rows.sort(
        key=lambda row: (
            int(row["cluster"]),
            -float(row["avg_log2FC"])
        )
    )

    clusters = sorted({row["cluster"] for row in rows}, key=int)

    for cluster in clusters:
        group = [row for row in rows if row["cluster"] == cluster]

        genes = [
            row.get("gene_name") or row.get("gene")
            for row in group
        ]

        descriptions = list(dict.fromkeys(
            row["description"] for row in group
            if row.get("description")
        ))

        all_signatures.append({
            "sample": sample,
            "cluster": cluster,
            "n_genes": len(genes),
            "gene_signature": "; ".join(genes),
            "functional_descriptions": "; ".join(descriptions),
        })

        report.extend([
            f"## {sample} – cluster {cluster}",
            "",
            "**Gene signature:** " + ", ".join(genes),
            "",
            "**Functional descriptions:**",
        ])
        report.extend(f"- {d}" for d in descriptions)
        report.append("")

out_tsv = base / "EXP3_gene_signatures.tsv"
with out_tsv.open("w", encoding="utf-8", newline="") as handle:
    writer = csv.DictWriter(
        handle,
        fieldnames=[
            "sample", "cluster", "n_genes",
            "gene_signature", "functional_descriptions"
        ],
        delimiter="\t"
    )
    writer.writeheader()
    writer.writerows(all_signatures)

(base / "EXP3_gene_signatures.md").write_text(
    "\n".join(report) + "\n", encoding="utf-8"
)

for item in all_signatures:
    print(
        f'{item["sample"]}\tcluster {item["cluster"]}\t'
        f'{item["n_genes"]} genes\t{item["gene_signature"]}'
    )

print(f"\nSaved: {out_tsv}")
print(f"Saved: {base / 'EXP3_gene_signatures.md'}")
