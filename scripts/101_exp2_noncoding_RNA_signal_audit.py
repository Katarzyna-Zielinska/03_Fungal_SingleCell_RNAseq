
from pathlib import Path
import re
import sys

import pandas as pd


# ============================================================
# 101. EXP2 NON-CODING RNA SIGNAL AUDIT
# ============================================================

ROOT = Path(".")
RESULTS = (
    ROOT
    / "results/GSE251966/exp2_species_QC/"
      "gene_level_audit/final_candidate_classification"
)

PROFILE = RESULTS / "minor_species_gene_profile"

GTF = ROOT / "notebooks/GCF_000146045.2_R64_genomic.gtf"
MAPPING = ROOT / "notebooks/gene_species_id.csv"

OUTPUT = PROFILE / "noncoding_RNA_audit"

SAMPLES = {
    "exp2s1": PROFILE / "exp2s1_SC288_non_rRNA_gene_expression.tsv",
    "exp2s2": PROFILE / "exp2s2_SC288_non_rRNA_gene_expression.tsv",
}

CANDIDATES = RESULTS / "exp2_final_candidate_classification.tsv"

OUTPUT.mkdir(parents=True, exist_ok=True)


# ============================================================
# 1. HELPER: GTF ATTRIBUTES
# ============================================================

def parse_gtf_attributes(attribute_string):
    attributes = {}

    for item in attribute_string.strip().split(";"):
        item = item.strip()

        if not item:
            continue

        match = re.match(r'(\S+)\s+"([^"]*)"', item)

        if match:
            attributes[match.group(1)] = match.group(2)

    return attributes


# ============================================================
# 2. LOAD SPECIES MAPPING
# ============================================================

print("\n===== LOADING SPECIES MAPPING =====")

mapping = pd.read_csv(
    MAPPING,
    encoding="utf-8-sig"
)

required_mapping_columns = {"gene_id", "species"}

if not required_mapping_columns.issubset(mapping.columns):
    raise ValueError(
        f"Unexpected mapping columns: {list(mapping.columns)}"
    )

mapping["gene_id"] = mapping["gene_id"].astype(str)

if mapping["gene_id"].duplicated().any():
    raise ValueError("Duplicate gene IDs in species mapping.")

species_lookup = dict(
    zip(mapping["gene_id"], mapping["species"])
)

print(f"Mapping genes: {len(mapping)}")
print(
    "SC288 genes:",
    (mapping["species"] == "sc288").sum()
)
print(
    "SC5314 genes:",
    (mapping["species"] == "sc5314").sum()
)


# ============================================================
# 3. LOAD GTF GENE ANNOTATIONS
# ============================================================

print("\n===== LOADING GTF ANNOTATIONS =====")

gtf_records = []

with open(GTF, "r", encoding="utf-8") as handle:

    for line in handle:

        if line.startswith("#"):
            continue

        fields = line.rstrip("\n").split("\t")

        if len(fields) != 9:
            continue

        if fields[2] != "gene":
            continue

        attributes = parse_gtf_attributes(fields[8])

        gene_id = attributes.get("gene_id")

        if not gene_id:
            continue

        gtf_records.append({
            "gene_id": gene_id,
            "gene_name": attributes.get("gene", ""),
            "gene_biotype": attributes.get(
                "gene_biotype", "unknown"
            ),
            "chromosome": fields[0],
            "start": int(fields[3]),
            "end": int(fields[4]),
            "strand": fields[6],
        })

gtf = pd.DataFrame(gtf_records)

if gtf.empty:
    raise ValueError("No gene records found in GTF.")

if gtf["gene_id"].duplicated().any():
    duplicated = gtf.loc[
        gtf["gene_id"].duplicated(keep=False),
        "gene_id"
    ].unique()

    raise ValueError(
        "Duplicated gene IDs in GTF: "
        + ", ".join(duplicated[:20])
    )

print(f"GTF gene records: {len(gtf)}")


# ============================================================
# 4. IDENTIFY NON-PROTEIN-CODING GENES
# ============================================================

gtf["gene_biotype"] = (
    gtf["gene_biotype"]
    .fillna("unknown")
    .astype(str)
)

gtf["gene_category"] = gtf["gene_biotype"]

gtf.loc[
    gtf["gene_biotype"] == "protein_coding",
    "gene_category"
] = "protein_coding"

gtf["species"] = gtf["gene_id"].map(species_lookup)

noncoding_gtf = gtf[
    (gtf["gene_biotype"] != "protein_coding")
    & (gtf["species"] == "sc288")
].copy()

noncoding_gtf.to_csv(
    OUTPUT / "SC288_noncoding_GTF_annotation.tsv",
    sep="\t",
    index=False
)

print("\nSC288 non-protein-coding GTF genes:")
print(
    noncoding_gtf["gene_biotype"]
    .value_counts()
    .to_string()
)


# ============================================================
# 5. LOAD CANDIDATE BARCODE LIST
# ============================================================

print("\n===== LOADING CANDIDATE BARCODE LIST =====")

candidates = pd.read_csv(
    CANDIDATES,
    sep="\t"
)

required_candidate_columns = {
    "barcode",
    "sample"
}

if not required_candidate_columns.issubset(candidates.columns):
    raise ValueError(
        "Unexpected candidate columns: "
        + str(list(candidates.columns))
    )

if candidates.duplicated(["sample", "barcode"]).any():
    raise ValueError("Duplicate sample/barcode candidates.")

candidate_sets = {}

for sample in SAMPLES:

    sample_candidates = candidates.loc[
        candidates["sample"] == sample,
        "barcode"
    ].astype(str)

    candidate_sets[sample] = set(sample_candidates)

    print(
        f"{sample}: {len(candidate_sets[sample])} candidates"
    )

total_candidates = sum(
    len(values) for values in candidate_sets.values()
)

print(f"Total candidates: {total_candidates}")


# ============================================================
# 6. LOAD EXPRESSION TABLES
# ============================================================

print("\n===== LOADING EXPRESSION TABLES =====")

expression_frames = []

for sample, path in SAMPLES.items():

    if not path.exists():
        raise FileNotFoundError(path)

    expression = pd.read_csv(
        path,
        sep="\t"
    )

    required_expression_columns = {
        "sample",
        "barcode",
        "gene_id",
        "counts"
    }

    if not required_expression_columns.issubset(
        expression.columns
    ):
        raise ValueError(
            f"Unexpected columns in {path}: "
            f"{list(expression.columns)}"
        )

    expression["sample"] = expression["sample"].astype(str)
    expression["barcode"] = expression["barcode"].astype(str)
    expression["gene_id"] = expression["gene_id"].astype(str)
    expression["counts"] = pd.to_numeric(
        expression["counts"],
        errors="raise"
    )

    if (expression["counts"] < 0).any():
        raise ValueError("Negative expression counts found.")

    if not (expression["sample"] == sample).all():
        raise ValueError(
            f"Sample label mismatch in {path}"
        )

    expression_frames.append(expression)

expression = pd.concat(
    expression_frames,
    ignore_index=True
)

if expression.duplicated(
    ["sample", "barcode", "gene_id"]
).any():
    raise ValueError(
        "Duplicate sample/barcode/gene expression records."
    )

print(f"Expression records: {len(expression)}")


# ============================================================
# 7. VALIDATE BARCODE MEMBERSHIP
# ============================================================

print("\n===== VALIDATING BARCODE MEMBERSHIP =====")

expression["is_candidate"] = expression.apply(
    lambda row: (
        row["barcode"] in candidate_sets.get(
            row["sample"], set()
        )
    ),
    axis=1
)

outside_candidates = expression.loc[
    ~expression["is_candidate"]
].copy()

print(
    "Expression records outside candidate list:",
    len(outside_candidates)
)

if not outside_candidates.empty:

    outside_candidates.to_csv(
        OUTPUT / "expression_outside_candidate_list.tsv",
        sep="\t",
        index=False
    )

    raise ValueError(
        "Expression table contains barcodes outside "
        "the candidate list. See audit output."
    )


# ============================================================
# 8. ANNOTATE EXPRESSION GENES
# ============================================================

print("\n===== ANNOTATING EXPRESSION GENES =====")

annotation_columns = [
    "gene_id",
    "gene_name",
    "gene_biotype",
    "gene_category",
    "chromosome",
    "species"
]

expression = expression.merge(
    gtf[annotation_columns],
    on="gene_id",
    how="left",
    validate="many_to_one"
)

expression["species"] = expression["species"].fillna(
    expression["gene_id"].map(species_lookup)
)

expression["gene_biotype"] = expression[
    "gene_biotype"
].fillna("not_in_GTF")

expression["gene_category"] = expression[
    "gene_category"
].fillna("not_in_GTF")

expression["gene_name"] = expression[
    "gene_name"
].fillna("")

expression["species"] = expression[
    "species"
].fillna("not_in_mapping")

wrong_species = expression.loc[
    expression["species"] != "sc288"
]

if not wrong_species.empty:

    wrong_species.to_csv(
        OUTPUT / "unexpected_species_expression.tsv",
        sep="\t",
        index=False
    )

    raise ValueError(
        "Unexpected non-SC288 genes in expression table."
    )


# ============================================================
# 9. SAVE ANNOTATED EXPRESSION
# ============================================================

expression.to_csv(
    OUTPUT / "SC288_expression_with_GTF_annotation.tsv",
    sep="\t",
    index=False
)


# ============================================================
# 10. NON-CODING RNA GENE SUMMARY
# ============================================================

noncoding_expression = expression[
    expression["gene_biotype"] != "protein_coding"
].copy()

gene_summary = (
    noncoding_expression
    .groupby(
        [
            "sample",
            "gene_id",
            "gene_name",
            "gene_biotype",
            "chromosome"
        ],
        dropna=False
    )
    .agg(
        total_counts=("counts", "sum"),
        barcodes_detected=("barcode", "nunique")
    )
    .reset_index()
)

gene_summary.to_csv(
    OUTPUT / "noncoding_RNA_gene_summary.tsv",
    sep="\t",
    index=False
)


# ============================================================
# 11. PER-BARCODE CATEGORY SUMMARY
# ============================================================

category_summary = (
    noncoding_expression
    .groupby(
        ["sample", "barcode", "gene_biotype"]
    )
    .agg(
        counts=("counts", "sum"),
        genes_detected=("gene_id", "nunique")
    )
    .reset_index()
)

category_summary.to_csv(
    OUTPUT / "noncoding_RNA_per_barcode_category.tsv",
    sep="\t",
    index=False
)


# ============================================================
# 12. COMPLETE BARCODE SUMMARY
# ============================================================

barcode_rows = []

for sample, barcode_set in candidate_sets.items():

    for barcode in sorted(barcode_set):

        row = {
            "sample": sample,
            "barcode": barcode
        }

        subset = noncoding_expression.loc[
            (noncoding_expression["sample"] == sample)
            & (noncoding_expression["barcode"] == barcode)
        ]

        row["noncoding_counts"] = int(
            subset["counts"].sum()
        )

        row["noncoding_genes_detected"] = int(
            subset["gene_id"].nunique()
        )

        for category in [
            "rRNA",
            "tRNA",
            "ncRNA",
            "misc_RNA"
        ]:

            category_subset = subset.loc[
                subset["gene_biotype"] == category
            ]

            row[f"{category}_counts"] = int(
                category_subset["counts"].sum()
            )

            row[f"{category}_genes"] = int(
                category_subset["gene_id"].nunique()
            )

        other = subset.loc[
            ~subset["gene_biotype"].isin([
                "rRNA",
                "tRNA",
                "ncRNA",
                "misc_RNA"
            ])
        ]

        row["other_noncoding_counts"] = int(
            other["counts"].sum()
        )

        row["other_noncoding_genes"] = int(
            other["gene_id"].nunique()
        )

        barcode_rows.append(row)

barcode_summary = pd.DataFrame(barcode_rows)

barcode_summary.to_csv(
    OUTPUT / "noncoding_RNA_barcode_summary.tsv",
    sep="\t",
    index=False
)


# ============================================================
# 13. UNANNOTATED GENES
# ============================================================

unannotated = expression.loc[
    expression["gene_biotype"] == "not_in_GTF"
].copy()

unannotated_summary = (
    unannotated
    .groupby("gene_id")
    .agg(
        total_counts=("counts", "sum"),
        barcodes_detected=("barcode", "nunique"),
        samples_detected=("sample", "nunique")
    )
    .reset_index()
)

unannotated_summary.to_csv(
    OUTPUT / "genes_missing_GTF_annotation.tsv",
    sep="\t",
    index=False
)


# ============================================================
# 14. SAMPLE-LEVEL SUMMARY
# ============================================================

sample_rows = []

for sample in SAMPLES:

    subset = barcode_summary.loc[
        barcode_summary["sample"] == sample
    ]

    sample_row = {
        "sample": sample,
        "candidate_barcodes": len(subset),
        "barcodes_with_noncoding_signal": int(
            (subset["noncoding_counts"] > 0).sum()
        ),
        "total_noncoding_counts": int(
            subset["noncoding_counts"].sum()
        ),
        "total_noncoding_genes_detected": int(
            noncoding_expression.loc[
                noncoding_expression["sample"] == sample,
                "gene_id"
            ].nunique()
        )
    }

    for category in [
        "rRNA",
        "tRNA",
        "ncRNA",
        "misc_RNA"
    ]:

        sample_row[f"{category}_counts"] = int(
            subset[f"{category}_counts"].sum()
        )

        sample_row[f"{category}_genes"] = int(
            noncoding_expression.loc[
                (noncoding_expression["sample"] == sample)
                & (
                    noncoding_expression["gene_biotype"]
                    == category
                ),
                "gene_id"
            ].nunique()
        )

    sample_rows.append(sample_row)

sample_summary = pd.DataFrame(sample_rows)

sample_summary.to_csv(
    OUTPUT / "noncoding_RNA_sample_summary.tsv",
    sep="\t",
    index=False
)


# ============================================================
# 15. VALIDATION SUMMARY
# ============================================================

validation = {
    "candidate_barcodes": total_candidates,
    "expression_records": len(expression),
    "expression_records_outside_candidates": len(
        outside_candidates
    ),
    "genes_missing_GTF_annotation": len(
        unannotated_summary
    ),
    "unexpected_species_records": len(wrong_species),
    "noncoding_expression_records": len(
        noncoding_expression
    )
}

with open(
    OUTPUT / "script101_validation_summary.txt",
    "w",
    encoding="utf-8"
) as handle:

    handle.write("SCRIPT 101 VALIDATION SUMMARY\n")
    handle.write("=============================\n\n")

    for key, value in validation.items():
        handle.write(f"{key}: {value}\n")

    handle.write("\nSAMPLE SUMMARY\n")
    handle.write(sample_summary.to_string(index=False))
    handle.write("\n")

    handle.write("\nGENE BIOTYPE SUMMARY\n")
    handle.write(
        noncoding_expression["gene_biotype"]
        .value_counts()
        .to_string()
    )
    handle.write("\n")


# ============================================================
# 16. TERMINAL REPORT
# ============================================================

print("\n===== SAMPLE SUMMARY =====")
print(sample_summary.to_string(index=False))

print("\n===== NON-CODING RNA BY BIOTYPE =====")

if noncoding_expression.empty:
    print("No non-coding RNA expression detected.")
else:
    print(
        noncoding_expression
        .groupby("gene_biotype")
        .agg(
            total_counts=("counts", "sum"),
            genes_detected=("gene_id", "nunique"),
            barcode_detections=("barcode", "size")
        )
        .to_string()
    )

print("\n===== GENES MISSING GTF ANNOTATION =====")
print(unannotated_summary.to_string(index=False))

print("\n===== OUTPUT DIRECTORY =====")
print(OUTPUT)

print("\nSCRIPT 101 COMPLETED SUCCESSFULLY.")
