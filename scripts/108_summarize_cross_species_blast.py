
from pathlib import Path
import pandas as pd

# ============================================================
# SCRIPT 108
# FINAL CROSS-SPECIES BLAST SUMMARY
# S. cerevisiae S288C vs C. albicans SC5314
# ============================================================

BASE = Path(
    "results/GSE251966/exp2_species_QC/"
    "gene_level_audit/blast_cross_species"
)

# Input files
coverage_file = BASE / "S288C_vs_SC5314_CDS_coverage.tsv"

annotation_file = (
    BASE / "GTF_annotation/"
    "blast_hits_GTF_annotation.tsv"
)

sensitive_file = (
    BASE / "YLR162W-A_RRT15_vs_SC5314_genome_sensitive.tsv"
)

extended_file = (
    BASE / "S288C_candidates_vs_SC5314_genome_extended.tsv"
)

# Output files
summary_file = BASE / "cross_species_blast_final_summary.tsv"
validation_file = BASE / "cross_species_blast_validation.txt"

# ============================================================
# 1. CHECK INPUT FILES
# ============================================================

for file in [
    coverage_file,
    annotation_file,
    sensitive_file,
    extended_file
]:
    if not file.exists():
        raise FileNotFoundError(f"Missing file: {file}")

print("All input files found.")

# ============================================================
# 2. READ INPUT FILES
# ============================================================

coverage = pd.read_csv(coverage_file, sep="\t")

annotation = pd.read_csv(annotation_file, sep="\t")

blast_columns = [
    "query",
    "contig",
    "identity",
    "length",
    "query_length",
    "qstart",
    "qend",
    "sstart",
    "send",
    "evalue",
    "bitscore",
    "qcovhsp"
]

sensitive = pd.read_csv(
    sensitive_file,
    sep="\t",
    names=blast_columns
)

extended = pd.read_csv(
    extended_file,
    sep="\t",
    names=blast_columns
)

# ============================================================
# 3. MAP QUERY IDS TO GENE NAMES
# ============================================================

gene_info = {
    "YLR272C": {
        "gene_name": "YCS4",
        "expected_locus": "W5Q_02167",
        "expected_product": "condensin complex subunit 1"
    },
    "YLR305C": {
        "gene_name": "STT4",
        "expected_locus": "W5Q_06158",
        "expected_product": "phosphatidylinositol 4-kinase"
    },
    "YLR162W-A": {
        "gene_name": "RRT15",
        "expected_locus": None,
        "expected_product": None
    }
}

# ============================================================
# 4. CALCULATE SUMMARY FOR EACH GENE
# ============================================================

summary_rows = []

for gene_id, info in gene_info.items():

    coverage_match = coverage[
        coverage["query"].str.startswith(gene_id)
    ]

    extended_match = extended[
        extended["query"].str.startswith(gene_id)
    ]

    if not coverage_match.empty:
        coverage_row = coverage_match.iloc[0]
        cds_coverage = coverage_row[
            "total_query_coverage_percent"
        ]
    else:
        cds_coverage = None

    # Longest HSP from the extended genome BLAST
    if not extended_match.empty:

        longest_hsp = extended_match.loc[
            extended_match["length"].idxmax()
        ]

        longest_identity = longest_hsp["identity"]
        longest_length = int(longest_hsp["length"])
        best_evalue = extended_match["evalue"].min()
        standard_hsp_count = len(extended_match)
        contig_count = extended_match["contig"].nunique()

    else:
        longest_identity = None
        longest_length = None
        best_evalue = None
        standard_hsp_count = 0
        contig_count = 0

    # RRT15 sensitive search
    if gene_id == "YLR162W-A":
        sensitive_count = len(sensitive)
        sensitive_longest = (
            int(sensitive["length"].max())
            if not sensitive.empty
            else None
        )
    else:
        sensitive_count = None
        sensitive_longest = None

    if gene_id in ["YLR272C", "YLR305C"]:

        locus = info["expected_locus"]

        matching_annotations = annotation[
            annotation["locus_tag"] == locus
        ]

        annotated = not matching_annotations.empty

        if annotated:
            annotation_status = "yes"
        else:
            annotation_status = "not confirmed"

        interpretation = (
            "Significant partial sequence similarity; "
            "BLAST hits overlap the expected SC5314 gene"
            if annotated
            else "Sequence similarity detected; GTF annotation not confirmed"
        )

    else:
        annotation_status = "not applicable"

        interpretation = (
            "No convincing alignment; sensitive search "
            "detected only short matches"
        )

    summary_rows.append({
        "S288C_gene": gene_id,
        "gene_name": info["gene_name"],
        "SC5314_expected_locus": info["expected_locus"],
        "SC5314_expected_product": info["expected_product"],
        "CDS_coverage_percent": cds_coverage,
        "longest_HSP_identity_percent": longest_identity,
        "longest_HSP_length_nt": longest_length,
        "standard_BLAST_HSP_count": standard_hsp_count,
        "number_of_contigs": contig_count,
        "best_E_value": best_evalue,
        "GTF_annotation_confirmed": annotation_status,
        "sensitive_BLAST_HSP_count": sensitive_count,
        "longest_sensitive_HSP_nt": sensitive_longest,
        "interpretation": interpretation
    })

summary = pd.DataFrame(summary_rows)

# ============================================================
# 5. VALIDATE GTF ANNOTATION
# ============================================================

unannotated = annotation[
    annotation["feature"] == "NO_GTF_OVERLAP"
]

annotated_intervals = (
    annotation[
        annotation["feature"] != "NO_GTF_OVERLAP"
    ][
        ["query", "contig", "blast_start", "blast_end"]
    ]
    .drop_duplicates()
)

unannotated_intervals = (
    unannotated[
        ["query", "contig", "blast_start", "blast_end"]
    ]
    .drop_duplicates()
)

# ============================================================
# 6. VALIDATE HSP COUNTS
# ============================================================

extended_counts = (
    extended.groupby("query")
    .size()
    .to_dict()
)

rrt15_distribution = (
    sensitive["length"]
    .value_counts()
    .sort_index()
)

# ============================================================
# 7. SAVE FINAL SUMMARY
# ============================================================

summary.to_csv(
    summary_file,
    sep="\t",
    index=False
)

# ============================================================
# 8. CREATE VALIDATION REPORT
# ============================================================

lines = [
    "SCRIPT 108 - CROSS-SPECIES BLAST VALIDATION",
    "=" * 60,
    "",
    f"Coverage records: {len(coverage)}",
    f"Extended genome BLAST HSPs: {len(extended)}",
    f"GTF annotation records: {len(annotation)}",
    f"Distinct annotated intervals: {len(annotated_intervals)}",
    f"Distinct unannotated intervals: {len(unannotated_intervals)}",
    "",
    "Extended BLAST HSP counts per query:"
]

for query, count in extended_counts.items():
    lines.append(f"{query}: {count}")

lines.extend([
    "",
    f"RRT15 sensitive HSP count: {len(sensitive)}",
    f"Longest RRT15 sensitive HSP: {sensitive['length'].max()} nt",
    "",
    "RRT15 alignment length distribution:"
])

for length, count in rrt15_distribution.items():
    lines.append(f"{length} nt: {count} HSPs")

lines.extend([
    "",
    "BIOLOGICAL INTERPRETATION",
    "-" * 40,
    "YLR272C (YCS4): significant partial similarity to W5Q_02167.",
    "YLR305C (STT4): significant partial similarity to W5Q_06158.",
    "YLR162W-A (RRT15): no convincing alignment.",
    "Short RRT15 matches do not establish gene homology.",
    "Sequence similarity does not prove read cross-mapping.",
    "",
    "SCRIPT 108 COMPLETED."
])

validation_file.write_text(
    "\n".join(lines) + "\n",
    encoding="utf-8"
)

# ============================================================
# 9. PRINT RESULTS
# ============================================================

print("\n===== FINAL CROSS-SPECIES BLAST SUMMARY =====")
print(summary.to_string(index=False))

print("\n===== GTF VALIDATION =====")
print("Annotation records:", len(annotation))
print("Distinct annotated intervals:", len(annotated_intervals))
print("Distinct unannotated intervals:", len(unannotated_intervals))

print("\n===== EXTENDED BLAST COUNTS =====")

for query, count in extended_counts.items():
    print(f"{query}: {count}")

print("\n===== RRT15 SENSITIVE BLAST =====")
print("Number of HSPs:", len(sensitive))
print("Longest alignment:", sensitive["length"].max(), "nt")
print("\nAlignment length distribution:")
print(rrt15_distribution.to_string())

print("\n===== OUTPUT FILES =====")
print("Summary:", summary_file)
print("Validation:", validation_file)

print("\nSCRIPT 108 COMPLETED SUCCESSFULLY.")
