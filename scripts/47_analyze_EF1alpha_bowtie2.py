from pathlib import Path
import pandas as pd

BASE = Path("results/GSE251966/gene_similarity/cds_comparison")
SAM_DIR = BASE / "bowtie2_mapping"
READ_DIR = BASE / "simulated_CDS_reads/EF1alpha"

manifest = pd.read_csv(
    READ_DIR / "EF1alpha_simulation_manifest.tsv",
    sep="\t"
)

all_results = []

for length in [50, 75, 100, 150]:

    sam_path = SAM_DIR / f"EF1alpha_{length}nt.sam"

    # Inicjalizacja wszystkich odczytów z manifestu.
    # Dzięki temu uwzględniamy również odczyty bez dopasowania.
    subset = manifest[manifest["read_length"] == length]

    reads = {}

    for _, row in subset.iterrows():
        reads[row["read_id"]] = {
            "source_gene": row["source_gene"],
            "source_species": row["source_species"],
            "read_length": length,
            "candida_alignments": 0,
            "s288c_alignments": 0,
            "candida_best_AS": None,
            "s288c_best_AS": None,
        }

    with open(sam_path) as sam:

        for line in sam:
            if line.startswith("@"):
                continue

            fields = line.rstrip("\n").split("\t")

            read_id = fields[0]
            flag = int(fields[1])
            reference = fields[2]

            if reference == "*":
                continue

            tags = {}

            for item in fields[11:]:
                parts = item.split(":", 2)
                if len(parts) == 3:
                    tags[parts[0]] = parts[2]

            if "AS" not in tags:
                continue

            alignment_score = int(tags["AS"])

            if reference.startswith("CANDIDA|"):
                species = "CANDIDA"
                count_key = "candida_alignments"
                score_key = "candida_best_AS"

            elif reference.startswith("S288C|"):
                species = "S288C"
                count_key = "s288c_alignments"
                score_key = "s288c_best_AS"

            else:
                raise ValueError(
                    f"Unrecognized reference: {reference}"
                )

            if read_id not in reads:
                raise ValueError(
                    f"Read missing from manifest: {read_id}"
                )

            reads[read_id][count_key] += 1

            previous = reads[read_id][score_key]

            if previous is None or alignment_score > previous:
                reads[read_id][score_key] = alignment_score

    for read_id, result in reads.items():

        candida_score = result["candida_best_AS"]
        s288c_score = result["s288c_best_AS"]

        has_candida = candida_score is not None
        has_s288c = s288c_score is not None

        if has_candida and has_s288c:
            category = "BOTH_SPECIES"

            if candida_score > s288c_score:
                best_score_species = "CANDIDA"
            elif s288c_score > candida_score:
                best_score_species = "S288C"
            else:
                best_score_species = "TIE"

            score_difference = candida_score - s288c_score

        elif has_candida:
            category = "CANDIDA_ONLY"
            best_score_species = "CANDIDA"
            score_difference = None

        elif has_s288c:
            category = "S288C_ONLY"
            best_score_species = "S288C"
            score_difference = None

        else:
            category = "UNMAPPED"
            best_score_species = "NONE"
            score_difference = None

        source = result["source_species"]

        if category == "UNMAPPED":
            source_assignment = "UNMAPPED"

        elif category == "BOTH_SPECIES":
            source_assignment = "AMBIGUOUS_BETWEEN_SPECIES"

        elif category == f"{source}_ONLY":
            source_assignment = "SOURCE_SPECIES_ONLY"

        else:
            source_assignment = "OPPOSITE_SPECIES_ONLY"

        all_results.append({
            "read_id": read_id,
            **result,
            "mapping_category": category,
            "best_score_species": best_score_species,
            "candida_minus_s288c_AS": score_difference,
            "source_assignment": source_assignment,
        })

per_read = pd.DataFrame(all_results)

out_dir = BASE / "bowtie2_mapping_summary"
out_dir.mkdir(exist_ok=True)

per_read_path = out_dir / "EF1alpha_per_read_mapping.tsv"
per_read.to_csv(per_read_path, sep="\t", index=False)

summary = (
    per_read
    .groupby(
        ["read_length", "source_species", "source_assignment"],
        dropna=False
    )
    .size()
    .reset_index(name="read_count")
)

summary_path = out_dir / "EF1alpha_mapping_summary.tsv"
summary.to_csv(summary_path, sep="\t", index=False)

print("\n=== MAPPING SUMMARY ===")
print(summary.to_string(index=False))

print("\n=== CATEGORY COUNTS ===")
print(
    per_read.groupby(
        ["read_length", "mapping_category"]
    ).size().unstack(fill_value=0).to_string()
)

print("\n=== BEST-SCORE SPECIES ===")
print(
    per_read.groupby(
        ["read_length", "source_species", "best_score_species"]
    ).size().to_string()
)

print("\nSaved:")
print(per_read_path)
print(summary_path)

print("\nTotal analyzed reads:", len(per_read))
