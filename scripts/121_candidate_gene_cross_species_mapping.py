
#!/usr/bin/env python3
"""
Script 121
Candidate-gene cross-species short-read mapping validation.

Genes:
- YLR272C / YCS4: S288C and C. albicans W5Q_02167
- YLR305C / STT4: S288C and C. albicans W5Q_06158
- YLR162W-A / RRT15: S288C only in the available reference set

Reads are simulated as overlapping, error-free CDS windows and mapped
against the existing combined S288C + C. albicans genome using Bowtie2.

All Bowtie2 alignments are retained. Per-read classification is based
on the highest alignment score (AS tag). Ties between species are
reported separately.

This is an in-silico mappability experiment, not evidence that actual
experimental reads originated from either species.
"""

from pathlib import Path
from collections import defaultdict
import csv
import shutil
import subprocess
import sys


# ---------------------------------------------------------------------
# 1. Paths and settings
# ---------------------------------------------------------------------

ROOT = Path(".")

CDS_DIR = ROOT / "data/reference/candidate_CDS"

S288_FASTA = CDS_DIR / "S288C_three_candidate_CDS.fasta"
CANDIDA_FASTA = CDS_DIR / "SC5314_two_homolog_CDS.fasta"

INDEX_PREFIX = (
    ROOT
    / "results/GSE251966/gene_similarity/"
    / "cds_comparison/bowtie2_index/combined_species_genome"
)

OUTPUT_DIR = (
    ROOT
    / "results/GSE251966/exp2_species_QC/"
    / "gene_level_audit/script121_candidate_gene_mapping"
)

READ_LENGTHS = [50, 75, 100, 150]

# Overlapping windows: half-read-length step.
# This gives broader CDS coverage than non-overlapping windows.
STEP_DIVISOR = 2

BOWTIE2 = shutil.which("bowtie2")

GENE_NAMES = {
    "YLR272C": "YCS4",
    "YLR305C": "STT4",
    "YLR162W-A": "RRT15",
    "W5Q_02167": "YCS4_homolog",
    "W5Q_06158": "STT4_homolog",
}

EXPECTED_S288 = {"YLR272C", "YLR305C", "YLR162W-A"}
EXPECTED_CANDIDA = {"W5Q_02167", "W5Q_06158"}


# ---------------------------------------------------------------------
# 2. Utility functions
# ---------------------------------------------------------------------

def stop(message):
    print(f"\nERROR: {message}", file=sys.stderr)
    sys.exit(1)


def read_fasta(path):
    """Read FASTA into a list of (header, sequence) records."""
    records = []
    header = None
    parts = []

    with path.open() as handle:
        for raw_line in handle:
            line = raw_line.strip()
            if not line:
                continue

            if line.startswith(">"):
                if header is not None:
                    records.append((header, "".join(parts).upper()))
                header = line[1:]
                parts = []
            else:
                parts.append(line)

    if header is not None:
        records.append((header, "".join(parts).upper()))

    return records


def extract_gene_id(header):
    return header.split("|")[0].strip()


def validate_sequence(sequence, label):
    allowed = set("ACGTN")
    invalid = sorted(set(sequence) - allowed)

    if invalid:
        stop(
            f"Unexpected nucleotide symbols in {label}: "
            f"{invalid}"
        )

    if not sequence:
        stop(f"Empty sequence: {label}")


def load_candidate_sequences():
    s288_records = read_fasta(S288_FASTA)
    candida_records = read_fasta(CANDIDA_FASTA)

    s288 = {}
    candida = {}

    for header, sequence in s288_records:
        gene_id = extract_gene_id(header)
        validate_sequence(sequence, header)

        if gene_id in s288:
            stop(f"Duplicate S288C gene: {gene_id}")

        s288[gene_id] = {
            "header": header,
            "sequence": sequence,
            "species": "S288C",
            "gene_name": GENE_NAMES.get(gene_id, gene_id),
        }

    for header, sequence in candida_records:
        gene_id = extract_gene_id(header)
        validate_sequence(sequence, header)

        if gene_id in candida:
            stop(f"Duplicate Candida gene: {gene_id}")

        candida[gene_id] = {
            "header": header,
            "sequence": sequence,
            "species": "CANDIDA",
            "gene_name": GENE_NAMES.get(gene_id, gene_id),
        }

    if set(s288) != EXPECTED_S288:
        stop(
            "Unexpected S288C gene set. "
            f"Expected {sorted(EXPECTED_S288)}, "
            f"found {sorted(s288)}"
        )

    if set(candida) != EXPECTED_CANDIDA:
        stop(
            "Unexpected Candida gene set. "
            f"Expected {sorted(EXPECTED_CANDIDA)}, "
            f"found {sorted(candida)}"
        )

    return s288, candida


def make_windows(sequence, read_length):
    """
    Generate overlapping windows across a CDS.

    The final possible window is included even if the regular step
    does not land exactly on the end.
    """
    if len(sequence) < read_length:
        return []

    step = max(1, read_length // STEP_DIVISOR)
    starts = list(range(0, len(sequence) - read_length + 1, step))

    final_start = len(sequence) - read_length
    if not starts or starts[-1] != final_start:
        starts.append(final_start)

    return [(start, sequence[start:start + read_length])
            for start in sorted(set(starts))]


def write_fastq(path, records):
    with path.open("w") as handle:
        for read_id, sequence in records:
            quality = "I" * len(sequence)
            handle.write(f"@{read_id}\n")
            handle.write(f"{sequence}\n")
            handle.write("+\n")
            handle.write(f"{quality}\n")


def run_command(command, log_path):
    with log_path.open("w") as log:
        result = subprocess.run(
            command,
            stdout=log,
            stderr=subprocess.STDOUT,
            text=True,
            check=False,
        )

    if result.returncode != 0:
        stop(
            f"Command failed with exit code {result.returncode}. "
            f"See log: {log_path}"
        )


def parse_sam(sam_path):
    """
    Parse SAM alignments.

    Returns:
      read_id -> list of alignment dictionaries

    Bowtie2 -a reports all valid alignments.
    Unmapped records are retained as empty alignment lists.
    """
    alignments = defaultdict(list)
    seen_reads = set()

    with sam_path.open() as handle:
        for line in handle:
            if not line.strip() or line.startswith("@"):
                continue

            fields = line.rstrip("\n").split("\t")
            if len(fields) < 11:
                continue

            read_id = fields[0]
            flag = int(fields[1])
            rname = fields[2]

            seen_reads.add(read_id)

            if flag & 4 or rname == "*":
                continue

            pos = int(fields[3])
            mapq = int(fields[4])
            cigar = fields[5]

            tags = {}
            for tag in fields[11:]:
                parts = tag.split(":", 2)
                if len(parts) == 3:
                    tags[parts[0]] = parts[2]

            score = int(tags["AS"]) if "AS" in tags else None

            if rname.startswith("S288C|"):
                target_species = "S288C"
            elif rname.startswith("CANDIDA|"):
                target_species = "CANDIDA"
            else:
                target_species = "UNKNOWN"

            alignments[read_id].append({
                "read_id": read_id,
                "target_species": target_species,
                "reference": rname,
                "position": pos,
                "mapq": mapq,
                "cigar": cigar,
                "alignment_score": score,
                "flag": flag,
            })

    for read_id in seen_reads:
        alignments.setdefault(read_id, [])

    return alignments


def classify_read(read_alignments):
    """
    Classify using species represented among maximum-AS alignments.

    Categories:
      S288C_only
      CANDIDA_only
      BOTH_species_tied_best
      UNMAPPED
      UNKNOWN_reference
    """
    if not read_alignments:
        return {
            "best_score": None,
            "best_species": "UNMAPPED",
            "best_reference_count": 0,
            "all_alignment_count": 0,
        }

    scored = [
        item for item in read_alignments
        if item["alignment_score"] is not None
    ]

    if not scored:
        return {
            "best_score": None,
            "best_species": "UNKNOWN_reference",
            "best_reference_count": len(read_alignments),
            "all_alignment_count": len(read_alignments),
        }

    best_score = max(item["alignment_score"] for item in scored)

    best = [
        item for item in scored
        if item["alignment_score"] == best_score
    ]

    species = {item["target_species"] for item in best}

    if species == {"S288C"}:
        category = "S288C_only"
    elif species == {"CANDIDA"}:
        category = "CANDIDA_only"
    elif "S288C" in species and "CANDIDA" in species:
        category = "BOTH_species_tied_best"
    else:
        category = "UNKNOWN_reference"

    return {
        "best_score": best_score,
        "best_species": category,
        "best_reference_count": len(best),
        "all_alignment_count": len(read_alignments),
    }


# ---------------------------------------------------------------------
# 3. Input validation
# ---------------------------------------------------------------------

def validate_inputs():
    if BOWTIE2 is None:
        stop("bowtie2 executable not found in PATH.")

    if not S288_FASTA.exists():
        stop(f"Missing FASTA: {S288_FASTA}")

    if not CANDIDA_FASTA.exists():
        stop(f"Missing FASTA: {CANDIDA_FASTA}")

    for suffix in [
        ".1.bt2", ".2.bt2", ".3.bt2", ".4.bt2",
        ".rev.1.bt2", ".rev.2.bt2",
    ]:
        index_file = Path(str(INDEX_PREFIX) + suffix)
        if not index_file.exists():
            stop(f"Missing Bowtie2 index component: {index_file}")


# ---------------------------------------------------------------------
# 4. Main analysis
# ---------------------------------------------------------------------

def main():
    validate_inputs()

    OUTPUT_DIR.mkdir(parents=True, exist_ok=True)

    fastq_dir = OUTPUT_DIR / "simulated_fastq"
    sam_dir = OUTPUT_DIR / "bowtie2_sam"
    log_dir = OUTPUT_DIR / "bowtie2_logs"

    fastq_dir.mkdir(exist_ok=True)
    sam_dir.mkdir(exist_ok=True)
    log_dir.mkdir(exist_ok=True)

    s288, candida = load_candidate_sequences()

    source_records = []

    for gene_id, record in s288.items():
        source_records.append((gene_id, record))

    for gene_id, record in candida.items():
        source_records.append((gene_id, record))

    manifest_rows = []
    all_read_rows = []
    all_alignment_rows = []

    print("=" * 78)
    print("SCRIPT 121 — CANDIDATE GENE CROSS-SPECIES MAPPING")
    print("=" * 78)
    print("Bowtie2:", BOWTIE2)
    print("Index:", INDEX_PREFIX)
    print("Output:", OUTPUT_DIR)
    print()

    for read_length in READ_LENGTHS:
        print(f"\nREAD LENGTH: {read_length} nt")

        fastq_records = []
        read_metadata = {}

        for gene_id, record in source_records:
            sequence = record["sequence"]
            windows = make_windows(sequence, read_length)

            for window_number, (start, read_sequence) in enumerate(
                windows, start=1
            ):
                read_id = (
                    f"{record['species']}__{gene_id}"
                    f"__L{read_length}__W{window_number:05d}"
                )

                fastq_records.append((read_id, read_sequence))

                read_metadata[read_id] = {
                    "read_id": read_id,
                    "source_species": record["species"],
                    "source_gene_id": gene_id,
                    "source_gene_name": record["gene_name"],
                    "read_length": read_length,
                    "window_number": window_number,
                    "cds_start_0based": start,
                    "cds_end_0based_exclusive": start + read_length,
                }

            manifest_rows.append({
                "source_species": record["species"],
                "source_gene_id": gene_id,
                "source_gene_name": record["gene_name"],
                "cds_length": len(sequence),
                "read_length": read_length,
                "window_count": len(windows),
                "window_step": max(1, read_length // STEP_DIVISOR),
            })

        fastq_path = fastq_dir / f"candidate_reads_{read_length}nt.fastq"
        sam_path = sam_dir / f"candidate_reads_{read_length}nt.sam"
        log_path = log_dir / f"candidate_reads_{read_length}nt.log"

        write_fastq(fastq_path, fastq_records)

        command = [
            BOWTIE2,
            "--end-to-end",
            "--very-sensitive",
            "-a",
            "-x", str(INDEX_PREFIX),
            "-U", str(fastq_path),
            "-S", str(sam_path),
        ]

        print("Simulated reads:", len(fastq_records))
        print("Running Bowtie2...")

        run_command(command, log_path)

        alignments = parse_sam(sam_path)

        if len(alignments) != len(fastq_records):
            stop(
                f"Read count mismatch for {read_length} nt: "
                f"FASTQ={len(fastq_records)}, "
                f"SAM read IDs={len(alignments)}"
            )

        for read_id, metadata in read_metadata.items():
            read_alignments = alignments.get(read_id, [])
            classification = classify_read(read_alignments)

            source_species = metadata["source_species"]
            best_species = classification["best_species"]

            if best_species == "UNMAPPED":
                source_assignment = "UNMAPPED"
            elif best_species == "BOTH_species_tied_best":
                source_assignment = "AMBIGUOUS_BOTH_SPECIES"
            elif best_species == f"{source_species}_only":
                source_assignment = "CORRECT_SOURCE_SPECIES"
            elif best_species in {"S288C_only", "CANDIDA_only"}:
                source_assignment = "OPPOSITE_SPECIES_ONLY"
            else:
                source_assignment = "UNKNOWN"

            read_row = {
                **metadata,
                **classification,
                "source_assignment": source_assignment,
            }

            all_read_rows.append(read_row)

            for alignment in read_alignments:
                all_alignment_rows.append({
                    **metadata,
                    **alignment,
                })

        print("SAM read IDs:", len(alignments))
        print("Completed:", read_length, "nt")

    # -----------------------------------------------------------------
    # 5. Write tables
    # -----------------------------------------------------------------

    def write_tsv(path, rows):
        if not rows:
            stop(f"No rows to write: {path}")

        fieldnames = list(rows[0].keys())

        with path.open("w", newline="") as handle:
            writer = csv.DictWriter(
                handle,
                fieldnames=fieldnames,
                delimiter="\t",
                extrasaction="ignore",
            )
            writer.writeheader()
            writer.writerows(rows)

    manifest_path = OUTPUT_DIR / "script121_read_manifest.tsv"
    reads_path = OUTPUT_DIR / "script121_per_read_mapping.tsv"
    alignments_path = OUTPUT_DIR / "script121_all_alignments.tsv"

    write_tsv(manifest_path, manifest_rows)
    write_tsv(reads_path, all_read_rows)

    if all_alignment_rows:
        write_tsv(alignments_path, all_alignment_rows)
    else:
        stop("No mapped alignments were produced.")

    # -----------------------------------------------------------------
    # 6. Summary by source gene, species and read length
    # -----------------------------------------------------------------

    groups = defaultdict(list)

    for row in all_read_rows:
        key = (
            row["source_species"],
            row["source_gene_id"],
            row["read_length"],
        )
        groups[key].append(row)

    summary_rows = []

    for key, rows in sorted(groups.items()):
        source_species, gene_id, read_length = key
        total = len(rows)

        counts = defaultdict(int)
        for row in rows:
            counts[row["best_species"]] += 1
            counts[row["source_assignment"]] += 0

        correct = sum(
            row["source_assignment"] == "CORRECT_SOURCE_SPECIES"
            for row in rows
        )
        opposite = sum(
            row["source_assignment"] == "OPPOSITE_SPECIES_ONLY"
            for row in rows
        )
        ambiguous = sum(
            row["source_assignment"] == "AMBIGUOUS_BOTH_SPECIES"
            for row in rows
        )
        unmapped = sum(
            row["source_assignment"] == "UNMAPPED"
            for row in rows
        )
        unknown = sum(
            row["source_assignment"] == "UNKNOWN"
            for row in rows
        )

        summary_rows.append({
            "source_species": source_species,
            "source_gene_id": gene_id,
            "source_gene_name": GENE_NAMES.get(gene_id, gene_id),
            "read_length": read_length,
            "total_reads": total,
            "best_S288C_only": counts["S288C_only"],
            "best_CANDIDA_only": counts["CANDIDA_only"],
            "best_both_species_tied": counts["BOTH_species_tied_best"],
            "unmapped": unmapped,
            "correct_source_species": correct,
            "opposite_species_only": opposite,
            "ambiguous_both_species": ambiguous,
            "unknown": unknown,
            "correct_source_percent": round(100 * correct / total, 4),
            "opposite_species_percent": round(100 * opposite / total, 4),
            "ambiguous_percent": round(100 * ambiguous / total, 4),
            "unmapped_percent": round(100 * unmapped / total, 4),
        })

    summary_path = OUTPUT_DIR / "script121_mapping_summary.tsv"
    write_tsv(summary_path, summary_rows)

    # -----------------------------------------------------------------
    # 7. Validation
    # -----------------------------------------------------------------

    validation = []

    def check(condition, label):
        status = "PASS" if condition else "FAIL"
        validation.append((label, status))
        print(f"{status}: {label}")

    check(len(s288) == 3, "Three S288C candidate CDS loaded")
    check(len(candida) == 2, "Two Candida homolog CDS loaded")
    check(
        {row["read_length"] for row in all_read_rows}
        == set(READ_LENGTHS),
        "All four read lengths represented",
    )
    check(
        len({row["read_id"] for row in all_read_rows})
        == len(all_read_rows),
        "All simulated read IDs are unique",
    )
    check(
        all(
            row["source_assignment"] in {
                "UNMAPPED",
                "AMBIGUOUS_BOTH_SPECIES",
                "CORRECT_SOURCE_SPECIES",
                "OPPOSITE_SPECIES_ONLY",
                "UNKNOWN",
            }
            for row in all_read_rows
        ),
        "All reads have an allowed classification",
    )
    check(
        all(
            row["source_gene_id"] in EXPECTED_S288 | EXPECTED_CANDIDA
            for row in all_read_rows
        ),
        "All reads originate from expected candidate genes",
    )
    check(
        all(
            row["source_species"] == "S288C"
            for row in all_read_rows
            if row["source_gene_id"] == "YLR162W-A"
        ),
        "RRT15 is simulated only from the available S288C CDS",
    )
    check(
        sum(row["total_reads"] for row in summary_rows)
        == len(all_read_rows),
        "Summary read totals match per-read table",
    )

    validation_path = OUTPUT_DIR / "script121_validation.txt"
    with validation_path.open("w") as handle:
        handle.write("SCRIPT 121 VALIDATION\n")
        handle.write("=" * 60 + "\n")
        for label, status in validation:
            handle.write(f"{status}\t{label}\n")

        handle.write("\n")
        handle.write(f"Total simulated reads: {len(all_read_rows)}\n")
        handle.write(
            f"Total alignment records: {len(all_alignment_rows)}\n"
        )
        handle.write(f"Summary groups: {len(summary_rows)}\n")

    if any(status == "FAIL" for _, status in validation):
        stop("One or more validation checks failed.")

    # -----------------------------------------------------------------
    # 8. Final report
    # -----------------------------------------------------------------

    summary_text = OUTPUT_DIR / "script121_summary.txt"

    with summary_text.open("w") as handle:
        handle.write(
            "SCRIPT 121 — CANDIDATE GENE CROSS-SPECIES MAPPING\n"
        )
        handle.write("=" * 70 + "\n\n")
        handle.write(
            "Mapping reference: combined S288C + C. albicans genome\n"
        )
        handle.write(
            "Aligner: Bowtie2 --end-to-end --very-sensitive -a\n"
        )
        handle.write(
            "Read simulation: overlapping, error-free CDS windows\n\n"
        )
        handle.write("Genes:\n")
        handle.write("YLR272C / YCS4: both species\n")
        handle.write("YLR305C / STT4: both species\n")
        handle.write("YLR162W-A / RRT15: S288C only\n\n")
        handle.write("Read lengths: 50, 75, 100, 150 nt\n\n")
        handle.write(
            "IMPORTANT: Simulated CDS mappability does not prove "
            "the origin of experimental reads.\n\n"
        )

        for row in summary_rows:
            handle.write(
                f"{row['source_species']}\t"
                f"{row['source_gene_id']}\t"
                f"{row['read_length']}nt\t"
                f"n={row['total_reads']}\t"
                f"correct={row['correct_source_percent']}%\t"
                f"opposite={row['opposite_species_percent']}%\t"
                f"ambiguous={row['ambiguous_percent']}%\t"
                f"unmapped={row['unmapped_percent']}%\n"
            )

    print("\n" + "=" * 78)
    print("SCRIPT 121 COMPLETED SUCCESSFULLY")
    print("=" * 78)
    print("Total simulated reads:", len(all_read_rows))
    print("Total alignment records:", len(all_alignment_rows))
    print("Summary groups:", len(summary_rows))
    print("\nOutput directory:", OUTPUT_DIR)
    print("\nMain files:")
    print(manifest_path)
    print(reads_path)
    print(alignments_path)
    print(summary_path)
    print(validation_path)
    print(summary_text)


if __name__ == "__main__":
    main()
