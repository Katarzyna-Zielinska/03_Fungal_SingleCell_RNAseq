#!/usr/bin/env python3

import subprocess
from pathlib import Path

# --------------------------------------------------
# PATHS
# --------------------------------------------------

BASE = Path("results/GSE251966/gene_similarity/cds_comparison")

QUERY = Path(
    "results/GSE251966/exp2_species_QC/"
    "gene_level_audit/recurrent_gene_comparison/"
    "cds_extension/recurrent_11_CDS.fa"
)

DB = BASE / "S288C_full_genome_db"

OUT = Path(
    "results/GSE251966/exp2_species_QC/"
    "gene_level_audit/recurrent_gene_comparison/"
    "cds_extension/blastn"
)

OUT.mkdir(parents=True, exist_ok=True)

RESULTS = OUT / "recurrent_11_CDS_vs_S288C_genome.tsv"
LOG = OUT / "blastn_run.log"

# --------------------------------------------------
# VALIDATION
# --------------------------------------------------

if not QUERY.exists():
    raise FileNotFoundError(QUERY)

if not Path(str(DB) + ".nin").exists():
    raise FileNotFoundError(
        f"BLAST database not found: {DB}"
    )

query_count = sum(
    1 for line in QUERY.open()
    if line.startswith(">")
)

if query_count != 11:
    raise ValueError(
        f"Expected 11 query sequences, found {query_count}"
    )

# --------------------------------------------------
# BLASTN
# --------------------------------------------------

outfmt = (
    "6 qseqid sseqid pident length mismatch gapopen "
    "qstart qend sstart send evalue bitscore "
    "qlen slen qcovhsp"
)

command = [
    "blastn",
    "-task", "blastn",
    "-query", str(QUERY),
    "-db", str(DB),
    "-evalue", "1e-10",
    "-word_size", "11",
    "-dust", "no",
    "-soft_masking", "false",
    "-max_target_seqs", "50",
    "-num_threads", "4",
    "-outfmt", outfmt,
    "-out", str(RESULTS),
]

print("=== BLASTN CONFIGURATION ===")
print("Query:", QUERY)
print("Database:", DB)
print("Query sequences:", query_count)
print("Task: blastn")
print("E-value: 1e-10")
print("Word size: 11")
print("Maximum target sequences per query: 50")

print("\nRunning BLASTN...")

with LOG.open("w") as log:
    subprocess.run(
        command,
        check=True,
        stdout=log,
        stderr=subprocess.STDOUT,
        text=True,
    )

# --------------------------------------------------
# SUMMARY
# --------------------------------------------------

import pandas as pd

columns = [
    "qseqid", "sseqid", "pident", "length",
    "mismatch", "gapopen", "qstart", "qend",
    "sstart", "send", "evalue", "bitscore",
    "qlen", "slen", "qcovhsp"
]

if RESULTS.stat().st_size > 0:
    df = pd.read_csv(
        RESULTS,
        sep="\t",
        names=columns
    )
else:
    df = pd.DataFrame(columns=columns)

print("\n=== BLASTN SUMMARY ===")
print("Total HSP records:", len(df))

if len(df):
    print(
        "\nRecords per query gene:"
    )
    print(
        df.groupby("qseqid").size().to_string()
    )

    print(
        "\nBest hit per query gene:"
    )

    best = (
        df.sort_values(
            ["qseqid", "bitscore", "qcovhsp"],
            ascending=[True, False, False]
        )
        .groupby("qseqid", as_index=False)
        .first()
    )

    print(
        best[
            [
                "qseqid", "sseqid", "pident",
                "length", "qcovhsp", "evalue",
                "bitscore"
            ]
        ].to_string(index=False)
    )

else:
    print("No hits passed the E-value threshold.")

print("\nOutput:", RESULTS)
print("Log:", LOG)
print("\nBLASTN COMPLETED")
