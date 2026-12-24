from pathlib import Path
import pandas as pd

genes = [
    "W5Q_00806",
    "W5Q_00818",
    "W5Q_03198",
    "W5Q_03468",
    "W5Q_03476",
    "W5Q_03944",
    "W5Q_04524",
    "W5Q_04664",
]

manifest_path = Path(
    "results/GSE251966/gene_similarity/cds_comparison/"
    "CDS_extraction_manifest.tsv"
)

manifest = pd.read_csv(manifest_path, sep="\t")

print("Manifest columns:")
print(manifest.columns.tolist())

manifest["gene_id"] = manifest["gene_id"].astype(str)

selected = manifest[
    manifest["gene_id"].isin(genes)
].copy()

rows = []

for gene in genes:
    match = selected[selected["gene_id"] == gene]

    if match.empty:
        rows.append({
            "gene_id": gene,
            "species": "Candida_SC5314",
            "product": "NOT_FOUND",
            "length_bp": None,
            "contig": None,
            "annotation_status": "missing_from_manifest",
        })
    else:
        for _, row in match.iterrows():
            rows.append({
                "gene_id": gene,
                "species": row["species"],
                "product": row["product"],
                "length_bp": row["length_bp"],
                "contig": row["contig"],
                "annotation_status": "present",
            })

result = pd.DataFrame(rows)

out = Path(
    "results/GSE251966/exp2_species_QC/"
    "gene_level_audit"
)
out.mkdir(parents=True, exist_ok=True)

output_file = out / "exp2_candidate_annotation_completeness.tsv"

result.to_csv(output_file, sep="\t", index=False)

print("\nAnnotation completeness:")
print(result.to_string(index=False))

print("\nSummary:")
print(result["annotation_status"].value_counts())

print(f"\nSaved: {output_file}")
