from pathlib import Path
import pandas as pd
import re

BASE = Path("results/GSE251966/gene_similarity/cds_comparison")
BLAST = BASE / "blast_results/short_read_mapping"
OUT = BASE / "short_read_mapping_summary"

COLUMNS = [
    "qseqid", "sseqid", "pident", "length", "mismatch",
    "gapopen", "qstart", "qend", "sstart", "send",
    "evalue", "bitscore", "qlen", "qcovhsp"
]

def parse_attributes(s):
    return dict(re.findall(r'(\S+)\s+"([^"]*)"', s))

def load_gtf(path):
    rows = []
    with open(path) as f:
        for line in f:
            if not line.strip() or line.startswith("#"):
                continue
            x = line.rstrip().split("\t")
            if len(x) != 9 or x[2] not in {"gene", "CDS"}:
                continue
            a = parse_attributes(x[8])
            rows.append({
                "chrom": x[0],
                "feature": x[2],
                "start": int(x[3]),
                "end": int(x[4]),
                "strand": x[6],
                "gene_id": a.get("gene_id", ""),
                "gene": a.get("gene", ""),
                "product": a.get("product", ""),
                "locus_tag": a.get("locus_tag", "")
            })
    return pd.DataFrame(rows)

candida = load_gtf(
    Path("notebooks/GCA_000784635.1_Cand_albi_SC5314_V4_genomic.gtf")
)
s288c = load_gtf(
    Path("notebooks/GCF_000146045.2_R64_genomic.gtf")
)

results = []

for length in [50, 75, 100, 150]:
    path = BLAST / f"CDS_windows_{length}nt_vs_combined_genome.tsv"
    df = pd.read_csv(path, sep="\t", names=COLUMNS)

    df["source_species"] = df["qseqid"].str.split("|").str[0]
    parts = df["sseqid"].str.split("|")
    df["target_species"] = parts.str[1].where(
        parts.str[0] == "lcl", parts.str[0]
    )

    opposite = {"CANDIDA": "S288C", "S288C": "CANDIDA"}

    df = df[
        (df["target_species"] == df["source_species"].map(opposite)) &
        (df["qcovhsp"] == 100) &
        (df["pident"] >= 90)
    ].copy()

    for _, h in df.iterrows():
        chrom = h["sseqid"].split("|")[-1]
        start = min(int(h["sstart"]), int(h["send"]))
        end = max(int(h["sstart"]), int(h["send"]))

        annotation = s288c if h["target_species"] == "S288C" else candida

        hits = annotation[
            (annotation["chrom"] == chrom) &
            (annotation["feature"] == "CDS") &
            (annotation["start"] <= end) &
            (annotation["end"] >= start)
        ]

        for _, g in hits.iterrows():
            overlap = max(
                0,
                min(end, g["end"]) - max(start, g["start"]) + 1
            )
            results.append({
                "read_length": length,
                "read_id": h["qseqid"],
                "source_species": h["source_species"],
                "source_gene": h["qseqid"].split("|")[1],
                "target_species": h["target_species"],
                "target_gene_id": g["gene_id"],
                "target_gene": g["gene"],
                "target_product": g["product"],
                "pident": h["pident"],
                "query_coverage": h["qcovhsp"],
                "bitscore": h["bitscore"],
                "target_chrom": chrom,
                "target_start": start,
                "target_end": end,
                "overlap_bp": overlap
            })

result = pd.DataFrame(results)
output = OUT / "cross_species_short_hits_annotated.tsv"
result.to_csv(output, sep="\t", index=False)

print("Annotated cross-species hits:", len(result))
if not result.empty:
    print("\n=== Source gene -> target gene ===")
    print(
        result.groupby(
            ["read_length", "source_species", "source_gene",
             "target_gene_id", "target_gene"]
        ).agg(
            fragments=("read_id", "nunique"),
            mean_identity=("pident", "mean")
        ).reset_index().to_string(index=False)
    )
print("\nSaved:", output)
