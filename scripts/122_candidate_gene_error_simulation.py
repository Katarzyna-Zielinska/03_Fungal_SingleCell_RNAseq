
#!/usr/bin/env python3

"""
Script 122
Cross-species mapping robustness test under simulated sequencing errors.

Input:
    CDS_windows_{50,75,100,150}nt.fa
    Existing combined-species Bowtie2 genome index

Tests:
    Error rates: 0%, 0.5%, 1%, 2%
    Mapping modes: end-to-end, local
    Read lengths: 50, 75, 100, 150 nt

Outputs are written to a new directory.
Original FASTA files and Script 121 outputs are not modified.
"""

from pathlib import Path
from collections import defaultdict
import csv
import random
import subprocess
import sys
import re


# ------------------------------------------------------------
# CONFIGURATION
# ------------------------------------------------------------

PROJECT = Path.cwd()

INPUT_DIR = (
    PROJECT
    / "results/GSE251966/gene_similarity/cds_comparison"
    / "simulated_CDS_reads"
)

INDEX_PREFIX = (
    PROJECT
    / "results/GSE251966/gene_similarity/cds_comparison"
    / "bowtie2_index/combined_species_genome"
)

OUTPUT_DIR = (
    PROJECT
    / "results/GSE251966/exp2_species_QC/gene_level_audit"
    / "script122_error_simulation"
)

READ_LENGTHS = [50, 75, 100, 150]
ERROR_RATES = [0.0, 0.005, 0.01, 0.02]

MAPPING_MODES = {
    "end_to_end": ["--end-to-end", "--very-sensitive"],
    "local": ["--local", "--very-sensitive-local"],
}

RANDOM_SEED = 1222026
THREADS = 2

BASES = ["A", "C", "G", "T"]


# ------------------------------------------------------------
# HELPERS
# ------------------------------------------------------------

def write_tsv(path, rows, fieldnames):
    path.parent.mkdir(parents=True, exist_ok=True)

    with path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(
            handle,
            fieldnames=fieldnames,
            delimiter="\t",
            extrasaction="ignore",
        )
        writer.writeheader()
        writer.writerows(rows)


def read_fasta(path):
    records = []
    header = None
    sequence_parts = []

    with path.open(encoding="utf-8") as handle:
        for line in handle:
            line = line.strip()

            if not line:
                continue

            if line.startswith(">"):
                if header is not None:
                    records.append(
                        (header, "".join(sequence_parts).upper())
                    )

                header = line[1:]
                sequence_parts = []

            else:
                sequence_parts.append(line)

    if header is not None:
        records.append((header, "".join(sequence_parts).upper()))

    return records


def parse_source(header):
    parts = header.split("|")

    if not parts:
        return "UNKNOWN"

    source = parts[0].upper()

    if source == "CANDIDA":
        return "CANDIDA"

    if source == "S288C":
        return "S288C"

    return "UNKNOWN"


def parse_gene(header):
    parts = header.split("|")

    if len(parts) >= 2:
        return parts[1]

    return "UNKNOWN"


def simulate_substitutions(sequence, error_rate, rng):
    """
    Introduce substitutions at randomly selected positions.
    Insertions and deletions are not simulated.
    """

    sequence = list(sequence)
    number_of_errors = 0
    positions = []

    for i, base in enumerate(sequence):
        if base not in BASES:
            continue

        if rng.random() < error_rate:
            alternatives = [b for b in BASES if b != base]
            sequence[i] = rng.choice(alternatives)
            number_of_errors += 1
            positions.append(i + 1)

    return "".join(sequence), number_of_errors, positions


def parse_sam(path):
    """
    Return all mapped alignments grouped by read ID.
    """

    alignments = defaultdict(list)

    with path.open(encoding="utf-8") as handle:
        for line in handle:
            if not line or line.startswith("@"):
                continue

            fields = line.rstrip("\n").split("\t")

            if len(fields) < 11:
                continue

            read_id = fields[0]
            flag = int(fields[1])

            if flag & 4:
                continue

            reference = fields[2]
            position = fields[3]
            mapq = fields[4]
            cigar = fields[5]
            sequence = fields[9]

            tags = {}

            for item in fields[11:]:
                parts = item.split(":", 2)

                if len(parts) == 3:
                    tags[parts[0]] = parts[2]

            try:
                score = int(tags.get("AS", "-999999"))
            except ValueError:
                score = -999999

            try:
                nm = int(tags.get("NM", "-1"))
            except ValueError:
                nm = -1

            if reference.startswith("CANDIDA|"):
                species = "CANDIDA"
            elif reference.startswith("S288C|"):
                species = "S288C"
            else:
                species = "UNKNOWN"

            alignments[read_id].append({
                "reference": reference,
                "position": position,
                "mapq": mapq,
                "cigar": cigar,
                "score": score,
                "nm": nm,
                "species": species,
            })

    return alignments


def classify_alignments(read_alignments):
    if not read_alignments:
        return {
            "classification": "UNMAPPED",
            "best_score": None,
            "second_species_score": None,
            "best_species": "NONE",
            "best_alignment_count": 0,
            "best_reference_count": 0,
            "best_cigar_examples": "",
            "best_nm_min": None,
        }

    best_score = max(a["score"] for a in read_alignments)

    best = [
        a for a in read_alignments
        if a["score"] == best_score
    ]

    best_species = sorted({
        a["species"] for a in best
    })

    if best_species == ["CANDIDA"]:
        classification = "CANDIDA_only"

    elif best_species == ["S288C"]:
        classification = "S288C_only"

    elif "CANDIDA" in best_species and "S288C" in best_species:
        classification = "BOTH_species_tied_best"

    else:
        classification = "UNKNOWN_reference"

    other_species_scores = {}

    for species in ["CANDIDA", "S288C"]:
        scores = [
            a["score"] for a in read_alignments
            if a["species"] == species
        ]

        if scores:
            other_species_scores[species] = max(scores)

    second_species_score = None

    if len(other_species_scores) == 2:
        second_species_score = min(other_species_scores.values())

    best_references = sorted({
        a["reference"] for a in best
    })

    best_cigars = sorted({
        a["cigar"] for a in best
    })

    best_nm = [
        a["nm"] for a in best
        if a["nm"] >= 0
    ]

    return {
        "classification": classification,
        "best_score": best_score,
        "second_species_score": second_species_score,
        "best_species": ";".join(best_species),
        "best_alignment_count": len(best),
        "best_reference_count": len(best_references),
        "best_cigar_examples": ";".join(best_cigars[:5]),
        "best_nm_min": min(best_nm) if best_nm else None,
    }


def run_command(command, log_path):
    result = subprocess.run(
        command,
        stdout=subprocess.PIPE,
        stderr=subprocess.PIPE,
        text=True,
    )

    with log_path.open("w", encoding="utf-8") as handle:
        handle.write("COMMAND:\n")
        handle.write(" ".join(map(str, command)))
        handle.write("\n\nSTDERR:\n")
        handle.write(result.stderr)

    if result.returncode != 0:
        raise RuntimeError(
            f"Command failed. See log: {log_path}\n"
            f"{result.stderr}"
        )

    return result


# ------------------------------------------------------------
# CHECK INPUTS
# ------------------------------------------------------------

print("=" * 70)
print("SCRIPT 122: CROSS-SPECIES ERROR SIMULATION")
print("=" * 70)

if not INPUT_DIR.exists():
    sys.exit(f"ERROR: Input directory not found: {INPUT_DIR}")

if not Path(str(INDEX_PREFIX) + ".1.bt2").exists() and not Path(
    str(INDEX_PREFIX) + ".1.bt2l"
).exists():
    sys.exit(f"ERROR: Bowtie2 index not found: {INDEX_PREFIX}")

for executable in ["bowtie2"]:
    result = subprocess.run(
        ["which", executable],
        capture_output=True,
        text=True,
    )

    if result.returncode != 0:
        sys.exit(f"ERROR: {executable} is not available.")

OUTPUT_DIR.mkdir(parents=True, exist_ok=True)

FASTQ_DIR = OUTPUT_DIR / "simulated_reads"
SAM_DIR = OUTPUT_DIR / "sam"
LOG_DIR = OUTPUT_DIR / "logs"

for directory in [FASTQ_DIR, SAM_DIR, LOG_DIR]:
    directory.mkdir(parents=True, exist_ok=True)


# ------------------------------------------------------------
# LOAD ORIGINAL READS
# ------------------------------------------------------------

original_records = {}

for read_length in READ_LENGTHS:
    fasta_path = INPUT_DIR / f"CDS_windows_{read_length}nt.fa"

    if not fasta_path.exists():
        sys.exit(f"ERROR: Missing FASTA: {fasta_path}")

    records = read_fasta(fasta_path)

    if not records:
        sys.exit(f"ERROR: No FASTA records in {fasta_path}")

    original_records[read_length] = records

    print(
        f"Loaded {len(records)} reads "
        f"of length {read_length} nt"
    )


# ------------------------------------------------------------
# SIMULATION AND MAPPING
# ------------------------------------------------------------

rng = random.Random(RANDOM_SEED)

per_read_results = []
simulation_manifest = []
run_summary = []

run_number = 0

for read_length in READ_LENGTHS:

    records = original_records[read_length]

    for error_rate in ERROR_RATES:

        rate_label = f"{error_rate * 100:.1f}".replace(".", "p")

        simulated_fasta = (
            FASTQ_DIR
            / f"reads_{read_length}nt_error_{rate_label}pct.fa"
        )

        simulated_records = []

        with simulated_fasta.open("w", encoding="utf-8") as handle:

            for index, (original_header, original_sequence) in enumerate(
                records, start=1
            ):

                source = parse_source(original_header)
                gene = parse_gene(original_header)

                mutated, error_count, error_positions = (
                    simulate_substitutions(
                        original_sequence,
                        error_rate,
                        rng,
                    )
                )

                read_id = (
                    f"R{read_length}_{rate_label}_{index:06d}"
                )

                handle.write(f">{read_id}\n")
                handle.write(f"{mutated}\n")

                simulated_records.append({
                    "read_id": read_id,
                    "original_header": original_header,
                    "gene": gene,
                    "source_species": source,
                    "sequence": mutated,
                    "error_count": error_count,
                    "error_positions": ",".join(
                        map(str, error_positions)
                    ),
                })

                simulation_manifest.append({
                    "read_id": read_id,
                    "original_header": original_header,
                    "gene": gene,
                    "source_species": source,
                    "read_length": read_length,
                    "error_rate": error_rate,
                    "error_count": error_count,
                    "error_positions": ",".join(
                        map(str, error_positions)
                    ),
                })

        print(
            f"\nSimulated {len(simulated_records)} reads: "
            f"{read_length} nt, error rate {error_rate * 100:.1f}%"
        )

        for mode, mode_options in MAPPING_MODES.items():

            run_number += 1

            sam_path = (
                SAM_DIR
                / f"mapping_{read_length}nt_{rate_label}pct_{mode}.sam"
            )

            log_path = (
                LOG_DIR
                / f"mapping_{read_length}nt_{rate_label}pct_{mode}.log"
            )

            command = [
                "bowtie2",
                "-x", str(INDEX_PREFIX),
                "-f",
                "-U", str(simulated_fasta),
                "-S", str(sam_path),
                "-a",
                "-p", str(THREADS),
                *mode_options,
            ]

            print(
                f"Mapping run {run_number}: "
                f"{read_length} nt | {rate_label}% | {mode}"
            )

            run_result = run_command(command, log_path)

            alignment_data = parse_sam(sam_path)

            classifications = defaultdict(int)

            for read in simulated_records:

                read_id = read["read_id"]
                read_alignments = alignment_data.get(read_id, [])

                result = classify_alignments(read_alignments)

                classification = result["classification"]
                classifications[classification] += 1

                per_read_results.append({
                    "read_id": read_id,
                    "original_header": read["original_header"],
                    "gene": read["gene"],
                    "source_species": read["source_species"],
                    "read_length": read_length,
                    "error_rate": error_rate,
                    "error_count": read["error_count"],
                    "mapping_mode": mode,
                    "classification": classification,
                    "correct_species_assignment": (
                        classification == f"{read['source_species']}_only"
                    ),
                    "opposite_species_only": (
                        classification in ["CANDIDA_only", "S288C_only"]
                        and classification != f"{read['source_species']}_only"
                    ),
                    "best_score": result["best_score"],
                    "second_species_score": result["second_species_score"],
                    "best_species": result["best_species"],
                    "best_alignment_count": result["best_alignment_count"],
                    "best_reference_count": result["best_reference_count"],
                    "best_cigar_examples": result["best_cigar_examples"],
                    "best_nm_min": result["best_nm_min"],
                })

            total_reads = len(simulated_records)

            run_summary.append({
                "read_length": read_length,
                "error_rate": error_rate,
                "mapping_mode": mode,
                "total_reads": total_reads,
                "CANDIDA_only": classifications["CANDIDA_only"],
                "S288C_only": classifications["S288C_only"],
                "BOTH_species_tied_best": classifications[
                    "BOTH_species_tied_best"
                ],
                "UNMAPPED": classifications["UNMAPPED"],
                "UNKNOWN_reference": classifications[
                    "UNKNOWN_reference"
                ],
                "correct_species_assignment": sum(
                    1 for row in per_read_results[-total_reads:]
                    if row["correct_species_assignment"]
                ),
                "opposite_species_only": sum(
                    1 for row in per_read_results[-total_reads:]
                    if row["opposite_species_only"]
                ),
                "bowtie2_stderr_summary": run_result.stderr.strip(),
            })


# ------------------------------------------------------------
# WRITE OUTPUTS
# ------------------------------------------------------------

manifest_fields = [
    "read_id",
    "original_header",
    "gene",
    "source_species",
    "read_length",
    "error_rate",
    "error_count",
    "error_positions",
]

write_tsv(
    OUTPUT_DIR / "script122_simulation_manifest.tsv",
    simulation_manifest,
    manifest_fields,
)

per_read_fields = [
    "read_id",
    "original_header",
    "gene",
    "source_species",
    "read_length",
    "error_rate",
    "error_count",
    "mapping_mode",
    "classification",
    "correct_species_assignment",
    "opposite_species_only",
    "best_score",
    "second_species_score",
    "best_species",
    "best_alignment_count",
    "best_reference_count",
    "best_cigar_examples",
    "best_nm_min",
]

write_tsv(
    OUTPUT_DIR / "script122_per_read_mapping.tsv",
    per_read_results,
    per_read_fields,
)

summary_fields = [
    "read_length",
    "error_rate",
    "mapping_mode",
    "total_reads",
    "CANDIDA_only",
    "S288C_only",
    "BOTH_species_tied_best",
    "UNMAPPED",
    "UNKNOWN_reference",
    "correct_species_assignment",
    "opposite_species_only",
    "bowtie2_stderr_summary",
]

write_tsv(
    OUTPUT_DIR / "script122_mapping_summary.tsv",
    run_summary,
    summary_fields,
)


# ------------------------------------------------------------
# VALIDATION
# ------------------------------------------------------------

expected_runs = (
    len(READ_LENGTHS)
    * len(ERROR_RATES)
    * len(MAPPING_MODES)
)

expected_reads = sum(
    len(original_records[length])
    for length in READ_LENGTHS
) * len(ERROR_RATES) * len(MAPPING_MODES)

validation = []

validation.append(
    f"Expected mapping runs: {expected_runs}"
)
validation.append(
    f"Observed mapping runs: {len(run_summary)}"
)
validation.append(
    f"Expected per-read mapping rows: {expected_reads}"
)
validation.append(
    f"Observed per-read mapping rows: {len(per_read_results)}"
)

checks = {
    "mapping_run_count": len(run_summary) == expected_runs,
    "per_read_row_count": len(per_read_results) == expected_reads,
    "all_reads_have_source_species": all(
        row["source_species"] in ["CANDIDA", "S288C"]
        for row in per_read_results
    ),
    "all_classifications_valid": all(
        row["classification"] in [
            "CANDIDA_only",
            "S288C_only",
            "BOTH_species_tied_best",
            "UNMAPPED",
            "UNKNOWN_reference",
        ]
        for row in per_read_results
    ),
    "all_error_rates_present": set(
        row["error_rate"] for row in simulation_manifest
    ) == set(ERROR_RATES),
    "all_mapping_modes_present": set(
        row["mapping_mode"] for row in per_read_results
    ) == set(MAPPING_MODES),
}

validation.append("")
validation.append("VALIDATION CHECKS")

for name, passed in checks.items():
    validation.append(
        f"{name}: {'PASS' if passed else 'FAIL'}"
    )

all_passed = all(checks.values())

validation.append("")
validation.append(
    f"OVERALL: {'PASS' if all_passed else 'FAIL'}"
)

(OUTPUT_DIR / "script122_validation.txt").write_text(
    "\n".join(validation) + "\n",
    encoding="utf-8",
)


# ------------------------------------------------------------
# SUMMARY REPORT
# ------------------------------------------------------------

report = []

report.append("SCRIPT 122: CROSS-SPECIES MAPPING ERROR SIMULATION")
report.append("=" * 65)
report.append("")
report.append(f"Random seed: {RANDOM_SEED}")
report.append(f"Read lengths: {READ_LENGTHS}")
report.append(f"Error rates: {ERROR_RATES}")
report.append(f"Mapping modes: {list(MAPPING_MODES)}")
report.append("")
report.append("MAPPING SUMMARY")
report.append("-" * 65)

for row in run_summary:
    report.append(
        f"{row['read_length']} nt | "
        f"{row['error_rate'] * 100:.1f}% errors | "
        f"{row['mapping_mode']} | "
        f"correct={row['correct_species_assignment']}/"
        f"{row['total_reads']} | "
        f"opposite={row['opposite_species_only']} | "
        f"ties={row['BOTH_species_tied_best']} | "
        f"unmapped={row['UNMAPPED']}"
    )

report.append("")
report.append("IMPORTANT LIMITATIONS")
report.append("-" * 65)
report.append(
    "1. Only substitutions are simulated; insertions and deletions "
    "are not included."
)
report.append(
    "2. Reads are generated from the supplied reference CDS windows."
)
report.append(
    "3. The simulation does not reproduce all biological variation, "
    "ambient RNA, library preparation effects or barcode errors."
)
report.append(
    "4. Bowtie2 reports alignments passing its scoring threshold; "
    "absence of a reported alignment is not proof of no sequence similarity."
)
report.append(
    "5. RRT15 is tested only for S288C because no Candida homolog "
    "sequence was supplied in the candidate FASTA."
)
report.append(
    "6. This is an in-silico robustness test, not direct proof of "
    "the origin of reads in the experimental exp2 data."
)
report.append("")
report.append(
    f"Validation: {'PASS' if all_passed else 'FAIL'}"
)

(OUTPUT_DIR / "script122_summary.txt").write_text(
    "\n".join(report) + "\n",
    encoding="utf-8",
)


# ------------------------------------------------------------
# FINISH
# ------------------------------------------------------------

print("\n" + "=" * 70)
print("SCRIPT 122 FINISHED")
print("=" * 70)

print(f"Output directory: {OUTPUT_DIR}")
print(f"Mapping runs: {len(run_summary)}")
print(f"Per-read mapping rows: {len(per_read_results)}")
print(f"Validation: {'PASS' if all_passed else 'FAIL'}")

print("\nMain output files:")
print(" - script122_simulation_manifest.tsv")
print(" - script122_per_read_mapping.tsv")
print(" - script122_mapping_summary.tsv")
print(" - script122_validation.txt")
print(" - script122_summary.txt")

if not all_passed:
    sys.exit("WARNING: One or more validation checks failed.")
