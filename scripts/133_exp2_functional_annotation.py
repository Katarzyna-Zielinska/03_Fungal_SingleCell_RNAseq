
#!/usr/bin/env python3

"""
SCRIPT 133
EXP2 FUNCTIONAL ANNOTATION

Workflow:
    W5Q gene ID
        |
        v
    NCBI protein ID
        |
        v
    NCBI protein sequence
        |
        v
    BLASTP
        |
        v
    CGD locus
        |
        v
    CGD gene annotation
        |
        v
    GO annotation

Reference:
    Candida albicans SC5314
    NCBI assembly GCA_000784635.1

Input:
    Script 132 stable and variable gene lists

Output:
    results/GSE251966/exp2_functional_annotation/
"""

from pathlib import Path
from collections import defaultdict
import re
import subprocess
import gzip
import pandas as pd


# ============================================================
# 0. CONFIGURATION
# ============================================================

ROOT = Path(".")

INPUT_DIR = (
    ROOT
    / "results/GSE251966/exp2_replicate_correlation"
)

NCBI_FASTA = (
    ROOT
    / "data/reference/SC5314_proteins_NCBI/"
    / "ncbi_dataset/data/GCA_000784635.1/protein.faa"
)

GTF_ANNOTATIONS = (
    ROOT
    / "results/GSE251966/exp2_species_QC/"
    / "gene_level_audit/exp2_candidate_GTF_annotations.tsv"
)

CGD_FASTA = (
    ROOT
    / "data/reference/CGD/"
    / "C_albicans_SC5314_A22_current_default_protein.unique.fasta"
)

CGD_FEATURES = (
    ROOT
    / "data/reference/CGD/"
    / "C_albicans_SC5314_A22_current_chromosomal_feature.tab"
)

EXISTING_GO = (
    ROOT
    / "results/GSE251966/NCBI_CGD_protein_mapping/"
    / "six_genes_GO_annotated.tsv"
)

GO_REFERENCE_DIR = ROOT / "data/reference/GO"

OUTDIR = (
    ROOT
    / "results/GSE251966/exp2_functional_annotation"
)

WORKDIR = OUTDIR / "work"

OUTDIR.mkdir(parents=True, exist_ok=True)
WORKDIR.mkdir(parents=True, exist_ok=True)


# BLAST settings
BLAST_EVALUE = "1e-5"
BLAST_MAX_TARGETS = "50"
BLAST_THREADS = "4"


# ============================================================
# 1. INPUT GENE LISTS
# ============================================================

INPUTS = {
    "stable_primary_A":
        "script132_stable_detection_genes_primary_A.tsv",

    "stable_extended_AB":
        "script132_stable_detection_genes_extended_AB.tsv",

    "variable_primary_A":
        "script132_top_variable_detection_primary_A.tsv",

    "variable_extended_AB":
        "script132_top_variable_detection_extended_AB.tsv",
}


# ============================================================
# 2. HELPER FUNCTIONS
# ============================================================

def run_command(command):

    print("\n$", " ".join(map(str, command)))

    result = subprocess.run(
        command,
        capture_output=True,
        text=True
    )

    if result.stdout.strip():
        print(result.stdout[-2000:])

    if result.returncode != 0:

        print(result.stderr)

        raise RuntimeError(
            f"Command failed: {command[0]}"
        )

    return result


def read_fasta(path):

    """
    Read FASTA into:
        sequence_id -> sequence
    """

    sequences = {}

    current_id = None
    parts = []

    with open(path, encoding="utf-8") as handle:

        for line in handle:

            line = line.strip()

            if not line:
                continue

            if line.startswith(">"):

                if current_id is not None:

                    sequences[current_id] = "".join(parts)

                current_id = line[1:].split()[0]
                parts = []

            else:

                parts.append(line)

        if current_id is not None:

            sequences[current_id] = "".join(parts)

    return sequences


def write_fasta(records, path):

    with open(path, "w", encoding="utf-8") as handle:

        for sequence_id, sequence in records.items():

            handle.write(f">{sequence_id}\n")

            for i in range(0, len(sequence), 80):

                handle.write(
                    sequence[i:i + 80] + "\n"
                )


def parse_cgd_features(path):

    """
    CGD chromosomal_feature.tab has no header.

    Columns:
        0  CGD locus ID
        1  gene symbol
        2  aliases
        3  feature type/status
        4  contig
        5  start
        6  end
        7  strand
        8  CAL ID
        9  additional field
        10 description
    """

    df = pd.read_csv(
        path,
        sep="\t",
        comment="!",
        header=None,
        dtype=str,
        keep_default_na=False
    )

    if df.shape[1] < 11:

        raise ValueError(
            "CGD feature table has fewer than 11 columns."
        )

    result = pd.DataFrame({

        "cgd_locus": df.iloc[:, 0],

        "gene_symbol": df.iloc[:, 1],

        "aliases": df.iloc[:, 2],

        "feature_type_status": df.iloc[:, 3],

        "contig": df.iloc[:, 4],

        "start": df.iloc[:, 5],

        "end": df.iloc[:, 6],

        "strand": df.iloc[:, 7],

        "cal_id": df.iloc[:, 8],

        "description": df.iloc[:, 10],

    })

    return result


def read_gaf(path):

    """
    Read Gene Association Format (GAF).
    Supports plain text and gzip.
    """

    opener = (
        gzip.open
        if str(path).endswith(".gz")
        else open
    )

    records = []

    with opener(
        path,
        "rt",
        encoding="utf-8"
    ) as handle:

        for line in handle:

            if not line.strip():
                continue

            if line.startswith("!"):
                continue

            fields = line.rstrip("\n").split("\t")

            if len(fields) < 15:
                continue

            records.append({

                "cal_id": fields[1],

                "go_symbol": fields[2],

                "qualifier": fields[3],

                "GO_ID": fields[4],

                "evidence": fields[6],

                "GO_namespace": fields[8],

                "go_object_name": fields[9],

                "go_source": str(path),

            })

    return records


# ============================================================
# 3. LOAD SCRIPT 132 GENE LISTS
# ============================================================

print("\n" + "=" * 80)
print("3. LOADING SCRIPT 132 GENE LISTS")
print("=" * 80)

gene_sets = {}

all_genes = set()

for set_name, filename in INPUTS.items():

    path = INPUT_DIR / filename

    if not path.exists():

        raise FileNotFoundError(path)

    df = pd.read_csv(
        path,
        sep="\t",
        dtype=str
    )

    if "gene_id" not in df.columns:

        raise ValueError(
            f"Missing gene_id in {filename}"
        )

    genes = set(
        df["gene_id"]
        .dropna()
        .astype(str)
    )

    gene_sets[set_name] = genes

    all_genes.update(genes)

    print(
        f"{set_name}: {len(genes)} genes"
    )

print(
    "\nUnique candidate genes:",
    len(all_genes)
)


# ============================================================
# 4. LOAD GTF PROTEIN-TO-GENE MAPPING
# ============================================================

print("\n" + "=" * 80)
print("4. LOADING GTF PROTEIN MAPPING")
print("=" * 80)

if not GTF_ANNOTATIONS.exists():

    raise FileNotFoundError(GTF_ANNOTATIONS)

gtf = pd.read_csv(
    GTF_ANNOTATIONS,
    sep="\t",
    dtype=str
)

required_gtf_columns = {
    "gene_id",
    "protein_id"
}

if not required_gtf_columns.issubset(gtf.columns):

    raise ValueError(
        "GTF annotation table lacks required columns."
    )

protein_to_gene = {}

for _, row in gtf.iterrows():

    gene_id = row["gene_id"]
    protein_id = row["protein_id"]

    if pd.isna(gene_id) or pd.isna(protein_id):
        continue

    gene_id = gene_id.strip()
    protein_id = protein_id.strip()

    if gene_id and protein_id:

        protein_to_gene[protein_id] = gene_id


print(
    "GTF protein-to-gene mappings:",
    len(protein_to_gene)
)


# ============================================================
# 5. PARSE NCBI FASTA
#
# IMPORTANT:
# W5Q may be absent from FASTA headers.
# Therefore use:
#   A. W5Q from FASTA header
#   B. protein_id -> W5Q from GTF
# ============================================================

print("\n" + "=" * 80)
print("5. PARSING NCBI PROTEIN FASTA")
print("=" * 80)

if not NCBI_FASTA.exists():

    raise FileNotFoundError(NCBI_FASTA)

ncbi_sequences = {}

mapping_sources = {}

duplicate_gene_ids = defaultdict(list)

current_header = None
current_sequence = []


def save_current_record():

    if current_header is None:
        return

    protein_id = current_header.split()[0]

    gene_id = None
    source = None

    # Source A: W5Q directly in FASTA header
    match = re.search(
        r"\b(W5Q_\d+)\b",
        current_header
    )

    if match:

        gene_id = match.group(1)

        source = "NCBI_FASTA_header"

    # Source B: GTF protein ID mapping
    elif protein_id in protein_to_gene:

        gene_id = protein_to_gene[protein_id]

        source = "GTF_protein_id_mapping"

    if gene_id is None:
        return

    if gene_id not in all_genes:
        return

    sequence = "".join(current_sequence)

    if not sequence:
        return

    duplicate_gene_ids[gene_id].append(
        protein_id
    )

    # Retain longest sequence if multiple protein IDs map
    # to the same gene. All IDs are reported separately.
    if (
        gene_id not in ncbi_sequences
        or len(sequence) > len(
            ncbi_sequences[gene_id]["sequence"]
        )
    ):

        ncbi_sequences[gene_id] = {

            "protein_id": protein_id,

            "sequence": sequence,

        }

        mapping_sources[gene_id] = source


with open(
    NCBI_FASTA,
    encoding="utf-8"
) as handle:

    for line in handle:

        line = line.strip()

        if line.startswith(">"):

            save_current_record()

            current_header = line[1:]

            current_sequence = []

        elif line:

            current_sequence.append(line)

    save_current_record()


# ============================================================
# 6. CREATE NCBI MAPPING TABLE
# ============================================================

print("\n" + "=" * 80)
print("6. CREATING NCBI MAPPING TABLE")
print("=" * 80)

ncbi_mapping_records = []

for gene_id in sorted(all_genes):

    entry = ncbi_sequences.get(gene_id)

    if entry:

        ncbi_mapping_records.append({

            "gene_id": gene_id,

            "protein_id": entry["protein_id"],

            "mapping_status": "found_in_NCBI_FASTA",

            "mapping_source": mapping_sources[gene_id],

            "sequence_length": len(
                entry["sequence"]
            ),

            "all_protein_ids": ";".join(
                duplicate_gene_ids[gene_id]
            ),

            "protein_id_count": len(
                duplicate_gene_ids[gene_id]
            )

        })

    else:

        ncbi_mapping_records.append({

            "gene_id": gene_id,

            "protein_id": "",

            "mapping_status": "not_found_in_NCBI_FASTA",

            "mapping_source": "",

            "sequence_length": 0,

            "all_protein_ids": "",

            "protein_id_count": 0

        })


ncbi_mapping_df = pd.DataFrame(
    ncbi_mapping_records
)

ncbi_mapping_df.to_csv(
    OUTDIR / "W5Q_NCBI_mapping.tsv",
    sep="\t",
    index=False
)

print(
    "Genes found:",
    len(ncbi_sequences)
)

print(
    "Genes not found:",
    len(all_genes) - len(ncbi_sequences)
)

print("\nMapping source counts:")

print(
    ncbi_mapping_df["mapping_source"]
    .value_counts()
    .to_string()
)


# ============================================================
# 7. PREPARE QUERY FASTA
# ============================================================

print("\n" + "=" * 80)
print("7. PREPARING BLASTP QUERY")
print("=" * 80)

query_records = {}

for gene_id in sorted(ncbi_sequences):

    query_records[gene_id] = (
        ncbi_sequences[gene_id]["sequence"]
    )


QUERY_FASTA = (
    WORKDIR / "exp2_candidate_proteins.faa"
)

write_fasta(
    query_records,
    QUERY_FASTA
)

print(
    "Query sequences:",
    len(query_records)
)


# ============================================================
# 8. PREPARE CGD BLAST DATABASE
# ============================================================

print("\n" + "=" * 80)
print("8. PREPARING CGD BLAST DATABASE")
print("=" * 80)

if not CGD_FASTA.exists():

    raise FileNotFoundError(CGD_FASTA)

DB_PREFIX = WORKDIR / "CGD_SC5314_A22"

run_command([

    "makeblastdb",

    "-in", str(CGD_FASTA),

    "-dbtype", "prot",

    "-parse_seqids",

    "-out", str(DB_PREFIX)

])


# ============================================================
# 9. RUN BLASTP
# ============================================================

print("\n" + "=" * 80)
print("9. RUNNING BLASTP")
print("=" * 80)

BLAST_OUTPUT = (
    OUTDIR / "BLASTP_all_hits.tsv"
)

blast_columns = [

    "gene_id",

    "cgd_locus",

    "percent_identity",

    "alignment_length",

    "query_length",

    "subject_length",

    "evalue",

    "bitscore",

    "query_coverage"

]


if query_records:

    run_command([

        "blastp",

        "-query", str(QUERY_FASTA),

        "-db", str(DB_PREFIX),

        "-out", str(BLAST_OUTPUT),

        "-evalue", BLAST_EVALUE,

        "-max_target_seqs", BLAST_MAX_TARGETS,

        "-num_threads", BLAST_THREADS,

        "-outfmt",

        "6 qseqid sseqid pident length qlen slen evalue bitscore qcovhsp"

    ])

else:

    BLAST_OUTPUT.write_text(
        "",
        encoding="utf-8"
    )


if BLAST_OUTPUT.exists() and BLAST_OUTPUT.stat().st_size > 0:

    blast = pd.read_csv(

        BLAST_OUTPUT,

        sep="\t",

        names=blast_columns

    )

else:

    blast = pd.DataFrame(
        columns=blast_columns
    )


print(
    "BLASTP hits:",
    len(blast)
)

print(
    "Genes with BLASTP hits:",
    blast["gene_id"].nunique()
)


# ============================================================
# 10. SAVE ALL BLAST HITS
# ============================================================

blast.to_csv(

    OUTDIR / "BLASTP_all_hits.tsv",

    sep="\t",

    index=False

)


# ============================================================
# 11. SELECT BEST BLASTP HITS
# ============================================================

print("\n" + "=" * 80)
print("11. SELECTING BEST BLASTP HITS")
print("=" * 80)

best_records = []

for gene_id in sorted(all_genes):

    subset = blast[
        blast["gene_id"] == gene_id
    ].copy()

    if subset.empty:

        best_records.append({

            "gene_id": gene_id,

            "cgd_locus": "",

            "percent_identity": "",

            "query_coverage": "",

            "evalue": "",

            "bitscore": "",

            "near_best_hit_count": 0,

            "mapping_confidence": "no_BLAST_hit"

        })

        continue


    subset = subset.sort_values(

        ["bitscore", "percent_identity", "query_coverage"],

        ascending=False

    )

    top = subset.iloc[0]

    near_best = subset[

        subset["bitscore"]
        >= top["bitscore"] * 0.99

    ]

    identity = float(
        top["percent_identity"]
    )

    coverage = float(
        top["query_coverage"]
    )

    evalue = float(
        top["evalue"]
    )

    # Operational confidence thresholds
    if (

        identity >= 90

        and coverage >= 80

        and evalue <= 1e-10

    ):

        confidence = "high_sequence_similarity"

    elif (

        identity >= 70

        and coverage >= 70

        and evalue <= 1e-5

    ):

        confidence = "moderate_sequence_similarity"

    else:

        confidence = "low_sequence_similarity"


    if len(near_best) > 1:

        confidence += "_multiple_near_best_hits"


    best_records.append({

        "gene_id": gene_id,

        "cgd_locus": top["cgd_locus"],

        "percent_identity": identity,

        "query_coverage": coverage,

        "evalue": evalue,

        "bitscore": float(top["bitscore"]),

        "near_best_hit_count": len(near_best),

        "mapping_confidence": confidence

    })


best = pd.DataFrame(
    best_records
)

best.to_csv(

    OUTDIR / "BLASTP_best_hits.tsv",

    sep="\t",

    index=False

)


print(
    best["mapping_confidence"]
    .value_counts()
    .to_string()
)


# ============================================================
# 12. LOAD CGD FUNCTIONAL ANNOTATIONS
# ============================================================

print("\n" + "=" * 80)
print("12. LOADING CGD FUNCTIONAL ANNOTATIONS")
print("=" * 80)

if not CGD_FEATURES.exists():

    raise FileNotFoundError(CGD_FEATURES)

cgd = parse_cgd_features(
    CGD_FEATURES
)

print(
    "CGD records:",
    len(cgd)
)


# Merge BLAST hits with CGD feature table
mapping = best.merge(

    cgd,

    on="cgd_locus",

    how="left"

)


# Add NCBI information
mapping = mapping.merge(

    ncbi_mapping_df[

        [

            "gene_id",

            "protein_id",

            "mapping_status",

            "mapping_source",

            "sequence_length",

        ]

    ],

    on="gene_id",

    how="left"

)


mapping.to_csv(

    OUTDIR / "W5Q_CGD_mapping.tsv",

    sep="\t",

    index=False

)


# ============================================================
# 13. LOAD GO ANNOTATIONS
# ============================================================

print("\n" + "=" * 80)
print("13. LOADING GO ANNOTATIONS")
print("=" * 80)

go_records = []

go_source = "not_found"

gaf_candidates = []

for search_dir in [

    GO_REFERENCE_DIR,

    ROOT / "data/reference/CGD"

]:

    if not search_dir.exists():
        continue

    for path in search_dir.rglob("*"):

        if not path.is_file():
            continue

        lower = path.name.lower()

        if (

            lower.endswith(".gaf")

            or lower.endswith(".gaf.gz")

            or lower.endswith(".goa")

            or lower.endswith(".goa.gz")

        ):

            gaf_candidates.append(path)


# Read all available local GAF files
if gaf_candidates:

    for path in sorted(gaf_candidates):

        try:

            records = read_gaf(path)

            go_records.extend(records)

            print(
                "Loaded:",
                path,
                "records:",
                len(records)
            )

        except Exception as exc:

            print(
                "Could not read:",
                path,
                exc
            )


if go_records:

    go_source = "local_GAF"


# Fallback to the previous six-gene GO table
if not go_records and EXISTING_GO.exists():

    existing = pd.read_csv(

        EXISTING_GO,

        sep="\t",

        dtype=str

    )

    required = {

        "DB_Object_ID",

        "GO_ID",

        "GO_name",

        "GO_namespace"

    }

    if required.issubset(existing.columns):

        for _, row in existing.iterrows():

            go_records.append({

                "cal_id": row["DB_Object_ID"],

                "go_symbol": row.get(
                    "DB_Object_Symbol", ""
                ),

                "qualifier": row.get(
                    "Qualifier", ""
                ),

                "GO_ID": row["GO_ID"],

                "evidence": row.get(
                    "Evidence", ""
                ),

                "GO_namespace": row["GO_namespace"],

                "go_object_name": row.get(
                    "DB_Object_Name", ""
                ),

                "go_source": "six_genes_GO_annotated.tsv"

            })

        go_source = "existing_six_gene_GO_only"


go_df = pd.DataFrame(
    go_records
)


if not go_df.empty:

    go_df = go_df.drop_duplicates(

        subset=[

            "cal_id",

            "GO_ID",

            "evidence",

            "qualifier"

        ]

    )

    go_df.to_csv(

        OUTDIR / "GO_annotations_source.tsv",

        sep="\t",

        index=False

    )


print(
    "\nGO source:",
    go_source
)

print(
    "GO records:",
    len(go_df)
)


# ============================================================
# 14. INTEGRATE CGD + GO
# ============================================================

print("\n" + "=" * 80)
print("14. INTEGRATING CGD AND GO")
print("=" * 80)

if not go_df.empty:

    integrated = mapping.merge(

        go_df,

        on="cal_id",

        how="left"

    )

else:

    integrated = mapping.copy()

    integrated["GO_ID"] = ""

    integrated["GO_namespace"] = ""

    integrated["evidence"] = ""

    integrated["go_symbol"] = ""

    integrated["go_object_name"] = ""

    integrated["go_source"] = ""


integrated["GO_source_scope"] = go_source


integrated.to_csv(

    OUTDIR / "W5Q_CGD_GO_integrated.tsv",

    sep="\t",

    index=False

)


# ============================================================
# 15. EXPORT FOUR GENE SETS
# ============================================================

print("\n" + "=" * 80)
print("15. EXPORTING FOUR GENE SETS")
print("=" * 80)

for set_name, genes in gene_sets.items():

    subset = integrated[

        integrated["gene_id"].isin(genes)

    ].copy()


    output = (
        OUTDIR / f"{set_name}_GO.tsv"
    )

    subset.to_csv(

        output,

        sep="\t",

        index=False

    )


    mapped_genes = (

        subset.loc[

            subset["cgd_locus"]
            .fillna("")
            .str.strip()
            .ne(""),

            "gene_id"

        ]

        .nunique()

    )


    go_annotated_genes = (

        subset.loc[

            subset["GO_ID"]
            .fillna("")
            .str.strip()
            .ne(""),

            "gene_id"

        ]

        .nunique()

    )


    print(

        f"{set_name}:",

        f"input={len(genes)},",

        f"mapped={mapped_genes},",

        f"GO annotated={go_annotated_genes}",

        f"output={output}"

    )


# ============================================================
# 16. CORRECT MAPPING SUMMARY
# ============================================================

print("\n" + "=" * 80)
print("16. MAPPING SUMMARY")
print("=" * 80)

summary_records = []

for set_name, genes in gene_sets.items():

    subset = mapping[
        mapping["gene_id"].isin(genes)
    ].copy()

    ncbi_found = (

        subset["mapping_status"]

        .fillna("")

        .eq("found_in_NCBI_FASTA")

    )


    cgd_found = (

        subset["cgd_locus"]

        .fillna("")

        .str.strip()

        .ne("")

    )


    description_found = (

        subset["description"]

        .fillna("")

        .str.strip()

        .ne("")

    )


    high_similarity = (

        subset["mapping_confidence"]

        .fillna("")

        .str.startswith(
            "high_sequence_similarity"
        )

    )


    go_genes = set()

    if not go_df.empty:

        available_cal_ids = set(

            go_df["cal_id"]

            .dropna()

            .astype(str)

        )

        go_genes = set(

            subset.loc[

                subset["cal_id"]
                .fillna("")
                .astype(str)
                .isin(available_cal_ids),

                "gene_id"

            ]

        )


    summary_records.append({

        "gene_set": set_name,

        "input_gene_count": len(genes),

        "NCBI_found": int(ncbi_found.sum()),

        "NCBI_missing": int((~ncbi_found).sum()),

        "BLAST_hit": int(cgd_found.sum()),

        "CGD_description_found": int(
            description_found.sum()
        ),

        "high_similarity": int(
            high_similarity.sum()
        ),

        "GO_annotated": len(go_genes),

    })


summary_df = pd.DataFrame(
    summary_records
)


summary_df.to_csv(

    OUTDIR / "script133_mapping_summary.tsv",

    sep="\t",

    index=False

)


print(
    summary_df.to_string(index=False)
)


# ============================================================
# 17. EXPORT GENES WITHOUT NCBI MAPPING
# ============================================================

missing_ncbi = ncbi_mapping_df[

    ncbi_mapping_df["mapping_status"]
    != "found_in_NCBI_FASTA"

]

missing_ncbi.to_csv(

    OUTDIR / "genes_without_NCBI_mapping.tsv",

    sep="\t",

    index=False

)


# ============================================================
# 18. EXPORT GENES WITHOUT CGD HIT
# ============================================================

missing_cgd = mapping[

    mapping["cgd_locus"]
    .fillna("")
    .str.strip()
    .eq("")

]

missing_cgd.to_csv(

    OUTDIR / "genes_without_CGD_hit.tsv",

    sep="\t",

    index=False

)


# ============================================================
# 19. EXPORT AMBIGUOUS MAPPINGS
# ============================================================

ambiguous = mapping[

    mapping["near_best_hit_count"]
    .fillna(0)
    .astype(int)
    > 1

]

ambiguous.to_csv(

    OUTDIR / "ambiguous_BLASTP_mappings.tsv",

    sep="\t",

    index=False

)


# ============================================================
# 20. REPORT
# ============================================================

print("\n" + "=" * 80)
print("20. GENERATING REPORT")
print("=" * 80)

report_path = (
    OUTDIR / "script133_report.txt"
)


with open(

    report_path,

    "w",

    encoding="utf-8"

) as report:


    report.write(
        "SCRIPT 133 — EXP2 FUNCTIONAL ANNOTATION\n"
    )

    report.write("=" * 75 + "\n\n")


    report.write(
        "Reference strain: Candida albicans SC5314\n"
    )

    report.write(
        "NCBI assembly: GCA_000784635.1\n\n"
    )


    report.write(
        f"Unique candidate genes: {len(all_genes)}\n"
    )

    report.write(
        f"NCBI query sequences: {len(query_records)}\n"
    )

    report.write(
        f"BLASTP hits: {len(blast)}\n"
    )

    report.write(
        f"Genes with BLASTP hits: "
        f"{blast['gene_id'].nunique()}\n\n"
    )


    report.write(
        f"GO source: {go_source}\n"
    )

    report.write(
        f"GO annotation records: {len(go_df)}\n\n"
    )


    report.write(
        "MAPPING SUMMARY\n"
    )

    report.write(
        summary_df.to_string(index=False)
    )

    report.write("\n\n")


    report.write(
        "MAPPING LIMITATIONS\n"
    )

    report.write(
        "- Missing NCBI mappings do not prove that "
        "a biological homolog does not exist.\n"
    )

    report.write(
        "- GTF mapping is available only for genes "
        "present in the supplied GTF annotation table.\n"
    )

    report.write(
        "- BLASTP sequence similarity alone does not "
        "establish orthology.\n"
    )

    report.write(
        "- Multiple near-best hits require manual review.\n"
    )

    report.write(
        "- GO annotations represent existing functional "
        "knowledge, not proof of activity in these cells.\n"
    )

    report.write(
        "- If the six-gene GO file is used, it is not "
        "a complete annotation source.\n"
    )

    report.write(
        "- The reference strain is SC5314. Do not assume "
        "it is identical to ATCC 3147.\n"
    )


print(
    "Report saved:",
    report_path
)


# ============================================================
# 21. FINAL OUTPUT
# ============================================================

print("\n" + "=" * 80)
print("SCRIPT 133 FINISHED")
print("=" * 80)

print(
    "Output directory:",
    OUTDIR
)

print("\nImportant output files:")

for filename in [

    "W5Q_NCBI_mapping.tsv",

    "BLASTP_all_hits.tsv",

    "BLASTP_best_hits.tsv",

    "W5Q_CGD_mapping.tsv",

    "W5Q_CGD_GO_integrated.tsv",

    "script133_mapping_summary.tsv",

    "genes_without_NCBI_mapping.tsv",

    "genes_without_CGD_hit.tsv",

    "ambiguous_BLASTP_mappings.tsv",

    "script133_report.txt",

]:

    print(
        " -",
        OUTDIR / filename
    )

print("\nALL OPERATIONS COMPLETED.")
