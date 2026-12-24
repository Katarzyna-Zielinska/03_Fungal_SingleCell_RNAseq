
from pathlib import Path
import pandas as pd


# ============================================================
# 102. EXP2 REMAINING SC288 SIGNAL REASSESSMENT
# ============================================================

ROOT = Path(".")

RESULTS = (
    ROOT
    / "results/GSE251966/exp2_species_QC/"
      "gene_level_audit/final_candidate_classification"
)

PROFILE = RESULTS / "minor_species_gene_profile"

INPUT_FILES = {
    "exp2s1": PROFILE / "exp2s1_SC288_non_rRNA_gene_expression.tsv",
    "exp2s2": PROFILE / "exp2s2_SC288_non_rRNA_gene_expression.tsv",
}

CANDIDATES = RESULTS / "exp2_final_candidate_classification.tsv"

GTF = ROOT / "notebooks/GCF_000146045.2_R64_genomic.gtf"
MAPPING = ROOT / "notebooks/gene_species_id.csv"

OUTPUT = PROFILE / "remaining_SC288_signal_reassessment"

OUTPUT.mkdir(parents=True, exist_ok=True)

# Confirmed overlap with nuclear rDNA annotations
RDNA_OVERLAP_GENES = {
    "YLR154C-G",
    "YLR154W-C",
}


# ============================================================
# 1. LOAD INPUT DATA
# ============================================================

print("\n===== LOADING INPUT DATA =====")

candidates = pd.read_csv(CANDIDATES, sep="\t")

mapping = pd.read_csv(
    MAPPING,
    encoding="utf-8-sig"
)

expression_frames = []

for sample, path in INPUT_FILES.items():

    df = pd.read_csv(path, sep="\t")

    required = {
        "sample",
        "barcode",
        "gene_id",
        "counts"
    }

    if not required.issubset(df.columns):
        raise ValueError(
            f"Unexpected columns in {path}: {list(df.columns)}"
        )

    df["sample"] = df["sample"].astype(str)
    df["barcode"] = df["barcode"].astype(str)
    df["gene_id"] = df["gene_id"].astype(str)
    df["counts"] = pd.to_numeric(
        df["counts"],
        errors="raise"
    )

    if not (df["sample"] == sample).all():
        raise ValueError(f"Sample mismatch in {path}")

    if (df["counts"] < 0).any():
        raise ValueError("Negative counts detected.")

    expression_frames.append(df)

expression = pd.concat(
    expression_frames,
    ignore_index=True
)

if expression.duplicated(
    ["sample", "barcode", "gene_id"]
).any():
    raise ValueError("Duplicate expression records detected.")

print(f"Expression records: {len(expression)}")


# ============================================================
# 2. VALIDATE CANDIDATE BARCODE LIST
# ============================================================

candidate_sets = {}

for sample in INPUT_FILES:

    candidate_sets[sample] = set(
        candidates.loc[
            candidates["sample"] == sample,
            "barcode"
        ].astype(str)
    )

print("\nCandidate barcode counts:")

for sample, barcode_set in candidate_sets.items():
    print(f"{sample}: {len(barcode_set)}")

if sum(len(x) for x in candidate_sets.values()) != 54:
    raise ValueError(
        "Expected 54 candidate barcodes."
    )

expression["is_candidate"] = expression.apply(
    lambda row: (
        row["barcode"] in candidate_sets[row["sample"]]
    ),
    axis=1
)

if not expression["is_candidate"].all():
    raise ValueError(
        "Expression records outside candidate list."
    )


# ============================================================
# 3. LOAD SPECIES MAPPING
# ============================================================

species_lookup = dict(
    zip(
        mapping["gene_id"].astype(str),
        mapping["species"].astype(str)
    )
)

expression["species"] = expression["gene_id"].map(
    species_lookup
)

if expression["species"].isna().any():
    raise ValueError(
        "Some expression genes are missing from species mapping."
    )

if not (expression["species"] == "sc288").all():
    raise ValueError(
        "Unexpected species in SC288 expression table."
    )


# ============================================================
# 4. PARSE GTF
# ============================================================

def parse_attributes(attribute_string):

    result = {}

    for item in attribute_string.strip().split(";"):

        item = item.strip()

        if not item:
            continue

        parts = item.split(" ", 1)

        if len(parts) != 2:
            continue

        key = parts[0]
        value = parts[1].strip().strip('"')

        result[key] = value

    return result


gtf_records = []

with open(GTF, "r", encoding="utf-8") as handle:

    for line in handle:

        if line.startswith("#"):
            continue

        fields = line.rstrip("\n").split("\t")

        if len(fields) != 9 or fields[2] != "gene":
            continue

        attributes = parse_attributes(fields[8])

        gene_id = attributes.get("gene_id")

        if not gene_id:
            continue

        gtf_records.append({
            "gene_id": gene_id,
            "gene_name": attributes.get("gene", ""),
            "gene_biotype": attributes.get(
                "gene_biotype",
                "unknown"
            ),
            "chromosome": fields[0],
            "start": int(fields[3]),
            "end": int(fields[4]),
            "strand": fields[6],
        })

gtf = pd.DataFrame(gtf_records)

if gtf["gene_id"].duplicated().any():
    raise ValueError("Duplicated gene IDs in GTF.")

print(f"GTF gene records: {len(gtf)}")


# ============================================================
# 5. ANNOTATE EXPRESSION
# ============================================================

expression = expression.merge(
    gtf,
    on="gene_id",
    how="left",
    validate="many_to_one"
)

expression["gene_biotype"] = (
    expression["gene_biotype"]
    .fillna("not_in_GTF")
)

expression["gene_name"] = (
    expression["gene_name"]
    .fillna("")
)

expression["is_rDNA_overlap"] = (
    expression["gene_id"].isin(RDNA_OVERLAP_GENES)
)

expression["is_protein_coding"] = (
    expression["gene_biotype"] == "protein_coding"
)

expression["is_non_protein_coding"] = (
    ~expression["is_protein_coding"]
)

expression["is_nonprotein_annotated"] = (
    expression["gene_biotype"] != "not_in_GTF"
)

expression.to_csv(
    OUTPUT / "SC288_expression_annotated.tsv",
    sep="\t",
    index=False
)


# ============================================================
# 6. DEFINE THREE ANALYTICAL VARIANTS
# ============================================================

# A: all SC288 expression records
variant_A = expression.copy()

# B: exclude only the two confirmed nuclear rDNA-overlap genes
variant_B = expression.loc[
    ~expression["is_rDNA_overlap"]
].copy()

# C: additionally exclude all GTF-annotated
# non-protein-coding features.
# Unannotated features are retained and reported separately.
variant_C = expression.loc[
    (~expression["is_rDNA_overlap"])
    & (
        expression["is_protein_coding"]
        | (
            expression["gene_biotype"] == "not_in_GTF"
        )
    )
].copy()

variants = {
    "A_all_SC288_signal": variant_A,
    "B_without_rDNA_overlap": variant_B,
    "C_without_rDNA_and_noncoding": variant_C,
}


# ============================================================
# 7. PER-BARCODE COMPARISON
# ============================================================

barcode_rows = []

for sample, barcode_set in candidate_sets.items():

    for barcode in sorted(barcode_set):

        row = {
            "sample": sample,
            "barcode": barcode
        }

        for variant_name, variant_df in variants.items():

            subset = variant_df.loc[
                (variant_df["sample"] == sample)
                & (variant_df["barcode"] == barcode)
            ]

            row[f"{variant_name}_counts"] = int(
                subset["counts"].sum()
            )

            row[f"{variant_name}_genes"] = int(
                subset["gene_id"].nunique()
            )

        barcode_rows.append(row)

barcode_comparison = pd.DataFrame(barcode_rows)

barcode_comparison.to_csv(
    OUTPUT / "SC288_per_barcode_variant_comparison.tsv",
    sep="\t",
    index=False
)


# ============================================================
# 8. SAMPLE-LEVEL SUMMARY
# ============================================================

sample_rows = []

for sample in INPUT_FILES:

    for variant_name, variant_df in variants.items():

        subset = variant_df.loc[
            variant_df["sample"] == sample
        ]

        per_barcode = barcode_comparison.loc[
            barcode_comparison["sample"] == sample
        ]

        count_column = f"{variant_name}_counts"
        gene_column = f"{variant_name}_genes"

        sample_rows.append({
            "sample": sample,
            "variant": variant_name,
            "candidate_barcodes": len(candidate_sets[sample]),
            "barcodes_with_signal": int(
                (per_barcode[count_column] > 0).sum()
            ),
            "total_counts": int(subset["counts"].sum()),
            "unique_genes_detected": int(
                subset["gene_id"].nunique()
            ),
            "median_counts_per_candidate": float(
                per_barcode[count_column].median()
            ),
            "median_genes_per_candidate": float(
                per_barcode[gene_column].median()
            ),
        })

sample_summary = pd.DataFrame(sample_rows)

sample_summary.to_csv(
    OUTPUT / "SC288_sample_variant_comparison.tsv",
    sep="\t",
    index=False
)


# ============================================================
# 9. GENE-LEVEL CLASSIFICATION
# ============================================================

gene_summary = (
    expression
    .groupby(
        [
            "gene_id",
            "gene_name",
            "gene_biotype",
            "chromosome",
            "is_rDNA_overlap",
            "is_protein_coding"
        ],
        dropna=False
    )
    .agg(
        total_counts=("counts", "sum"),
        barcode_detections=("barcode", "nunique"),
        samples_detected=("sample", "nunique")
    )
    .reset_index()
    .sort_values(
        ["total_counts", "barcode_detections"],
        ascending=False
    )
)

gene_summary.to_csv(
    OUTPUT / "SC288_gene_level_classification.tsv",
    sep="\t",
    index=False
)


# ============================================================
# 10. VALIDATION
# ============================================================

validation = {
    "candidate_barcodes": len(barcode_comparison),
    "expression_records": len(expression),
    "expression_total_counts": int(expression["counts"].sum()),
    "rDNA_overlap_counts": int(
        expression.loc[
            expression["is_rDNA_overlap"],
            "counts"
        ].sum()
    ),
    "annotated_noncoding_counts": int(
        expression.loc[
            expression["is_nonprotein_annotated"],
            "counts"
        ].sum()
    ),
    "protein_coding_counts": int(
        expression.loc[
            expression["is_protein_coding"],
            "counts"
        ].sum()
    ),
    "unannotated_counts": int(
        expression.loc[
            expression["gene_biotype"] == "not_in_GTF",
            "counts"
        ].sum()
    ),
    "variant_A_counts": int(variant_A["counts"].sum()),
    "variant_B_counts": int(variant_B["counts"].sum()),
    "variant_C_counts": int(variant_C["counts"].sum()),
}

with open(
    OUTPUT / "script102_validation_summary.txt",
    "w",
    encoding="utf-8"
) as handle:

    handle.write("SCRIPT 102 VALIDATION SUMMARY\n")
    handle.write("=============================\n\n")

    for key, value in validation.items():
        handle.write(f"{key}: {value}\n")

    handle.write("\nSAMPLE-LEVEL COMPARISON\n")
    handle.write(sample_summary.to_string(index=False))
    handle.write("\n")


# ============================================================
# 11. TERMINAL REPORT
# ============================================================

print("\n===== VALIDATION =====")

for key, value in validation.items():
    print(f"{key}: {value}")

print("\n===== SAMPLE-LEVEL VARIANT COMPARISON =====")
print(sample_summary.to_string(index=False))

print("\n===== TOP SC288 GENES =====")
print(gene_summary.head(20).to_string(index=False))

print("\n===== OUTPUT DIRECTORY =====")
print(OUTPUT)

print("\nSCRIPT 102 COMPLETED SUCCESSFULLY.")
