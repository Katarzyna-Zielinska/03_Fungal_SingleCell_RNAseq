from pathlib import Path
import re
import pandas as pd
import matplotlib.pyplot as plt

BASE = Path(".")
OUT = BASE / "results/GSE251966/NCBI_CGD_protein_mapping"
OUT.mkdir(parents=True, exist_ok=True)

EXPR = BASE / "results/GSE251966/exp2_expression_analysis/exp2_gene_detection_expression.tsv"

GTF = BASE / "results/GSE251966/exp2_species_QC/gene_level_audit/exp2_candidate_GTF_annotations.tsv"

BLAST = OUT / "NCBI_vs_CGD_BLASTP.tsv"
GO = OUT / "six_genes_GO_annotated.tsv"

FEATURES = BASE / "data/reference/CGD/C_albicans_SC5314_A22_current_chromosomal_feature.tab"

genes = [
    "W5Q_03198",
    "W5Q_03468",
    "W5Q_03476",
    "W5Q_03944",
    "W5Q_04524",
    "W5Q_04664",
]

# --------------------------------------------------
# 1. EXPRESSION
# --------------------------------------------------

expr = pd.read_csv(EXPR, sep="\t", dtype={"gene_id": str})
expr = expr[expr["gene_id"].isin(genes)].copy()

if set(expr["gene_id"]) != set(genes):
    raise ValueError("Nie znaleziono wszystkich sześciu genów w tabeli ekspresji.")

# --------------------------------------------------
# 2. W5Q -> NCBI protein ID
# --------------------------------------------------

gtf = pd.read_csv(GTF, sep="\t", dtype=str)

required = {"gene_id", "protein_id", "product"}
if not required.issubset(gtf.columns):
    raise ValueError(f"Brak kolumn w GTF: {required - set(gtf.columns)}")

gtf = gtf[gtf["gene_id"].isin(genes)][
    ["gene_id", "protein_id", "product"]
].drop_duplicates()

# --------------------------------------------------
# 3. NCBI protein -> CGD locus (BLASTP)
# --------------------------------------------------

blast_columns = [
    "qseqid", "sseqid", "pident", "length",
    "qlen", "slen", "qcovhsp", "evalue", "bitscore"
]

blast = pd.read_csv(
    BLAST,
    sep="\t",
    names=blast_columns,
    header=None
)

for col in ["pident", "qcovhsp", "bitscore"]:
    blast[col] = pd.to_numeric(blast[col], errors="coerce")

blast = blast.sort_values(
    ["bitscore", "pident", "qcovhsp"],
    ascending=False
)

best_hits = blast.drop_duplicates("qseqid")

mapping = gtf.merge(
    best_hits,
    left_on="protein_id",
    right_on="qseqid",
    how="left"
)

# --------------------------------------------------
# 4. CGD locus -> CAL ID + symbol
# --------------------------------------------------

cgd_locus_map = {}

with FEATURES.open(encoding="utf-8") as handle:
    for line in handle:
        if not line.strip() or line.startswith("#"):
            continue

        fields = [x.strip() for x in line.rstrip("\n").split("\t")]

        if len(fields) < 3:
            continue

        locus_id = fields[0]
        symbol = fields[1]

        cal_ids = [
            x for x in fields
            if re.fullmatch(r"CAL\d{10}", x)
        ]

        if cal_ids:
            cgd_locus_map[locus_id] = {
                "CGD_symbol": symbol,
                "CGD_ID": cal_ids[0],
            }

mapping["CGD_symbol"] = mapping["sseqid"].map(
    lambda x: cgd_locus_map.get(x, {}).get("CGD_symbol")
)

mapping["CGD_ID"] = mapping["sseqid"].map(
    lambda x: cgd_locus_map.get(x, {}).get("CGD_ID")
)

print("\n===== MAPOWANIE CGD LOCUS -> CAL ID =====")
print(
    mapping[
        ["gene_id", "sseqid", "CGD_symbol", "CGD_ID"]
    ].to_string(index=False)
)

if mapping["CGD_ID"].isna().any():
    missing = mapping.loc[
        mapping["CGD_ID"].isna(), ["gene_id", "sseqid"]
    ]
    raise ValueError(
        "Nie udało się odnaleźć CAL ID dla:\n"
        + missing.to_string(index=False)
    )

# --------------------------------------------------
# 5. CGD CAL ID -> GO annotations
# --------------------------------------------------

go = pd.read_csv(GO, sep="\t", dtype=str)

required_go = {
    "DB_Object_ID", "GO_ID", "GO_name",
    "GO_namespace", "Evidence"
}

if not required_go.issubset(go.columns):
    raise ValueError(
        f"Brak kolumn GO: {required_go - set(go.columns)}"
    )

go = go.rename(columns={
    "DB_Object_ID": "CGD_ID"
})

# --------------------------------------------------
# 6. Pełna tabela ekspresja + mapowanie
# --------------------------------------------------

annotation_cols = [
    "gene_id", "protein_id", "product",
    "sseqid", "pident", "qcovhsp", "evalue",
    "CGD_symbol", "CGD_ID"
]

annotation = mapping[annotation_cols].drop_duplicates()

final = expr.merge(
    annotation,
    on="gene_id",
    how="left",
    validate="one_to_one"
)

# --------------------------------------------------
# 7. Podsumowanie GO dla każdego genu W5Q
# --------------------------------------------------

go_joined = mapping[
    ["gene_id", "CGD_ID", "CGD_symbol"]
].merge(
    go,
    on="CGD_ID",
    how="left"
)

def summarize_go(group, namespace):
    values = group.loc[
        group["GO_namespace"] == namespace, "GO_name"
    ].dropna().unique()

    return "; ".join(sorted(values))

go_summary = (
    go_joined.groupby("gene_id")
    .apply(
        lambda g: pd.Series({
            "GO_BP": summarize_go(g, "biological_process"),
            "GO_MF": summarize_go(g, "molecular_function"),
            "GO_CC": summarize_go(g, "cellular_component"),
        }),
        include_groups=False
    )
    .reset_index()
)

final = final.merge(
    go_summary,
    on="gene_id",
    how="left",
    validate="one_to_one"
)

if final["CGD_symbol"].isna().any():
    raise ValueError("Brak symbolu CGD w tabeli końcowej.")

# --------------------------------------------------
# 8. Zapis wyników
# --------------------------------------------------

final_path = OUT / "exp2_six_genes_integrated_expression_CGD_GO.tsv"

final.to_csv(final_path, sep="\t", index=False)

long_path = OUT / "exp2_six_genes_GO_long.tsv"

go_joined.to_csv(long_path, sep="\t", index=False)

print("\n===== ZINTEGROWANA TABELA =====")

print(
    final[
        [
            "gene_id",
            "CGD_symbol",
            "CGD_ID",
            "exp2s1_detected_cells",
            "exp2s2_detected_cells",
            "detected_cells",
            "total_counts",
        ]
    ].to_string(index=False)
)

print("\n===== KONTROLA BLASTP =====")
print(
    final[
        ["gene_id", "pident", "qcovhsp"]
    ].to_string(index=False)
)

# --------------------------------------------------
# 9. Wykres wykrywalności
# --------------------------------------------------

plot_df = final.sort_values(
    "detection_fraction",
    ascending=True
).copy()

fig, ax = plt.subplots(figsize=(10, 6))

y = range(len(plot_df))
height = 0.36

ax.barh(
    [v - height/2 for v in y],
    plot_df["exp2s1_detection_fraction"],
    height=height,
    label="exp2s1"
)

ax.barh(
    [v + height/2 for v in y],
    plot_df["exp2s2_detection_fraction"],
    height=height,
    label="exp2s2"
)

ax.set_yticks(list(y))
ax.set_yticklabels(
    plot_df["gene_id"] + " (" + plot_df["CGD_symbol"] + ")"
)

ax.set_xlim(0, 1)
ax.set_xlabel("Fraction of cells with detected transcript")
ax.set_title("Detection frequency of six candidate genes")
ax.legend()
ax.grid(axis="x", alpha=0.25)

fig.tight_layout()

plot_path = OUT / "exp2_six_genes_detection_frequency.png"
fig.savefig(plot_path, dpi=300)
plt.close(fig)

print("\nZapisano:")
print(final_path)
print(long_path)
print(plot_path)
