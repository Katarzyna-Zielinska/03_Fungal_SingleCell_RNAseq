from pathlib import Path
from collections import defaultdict
import pandas as pd

BASE = Path("results/GSE251966/gene_similarity/cds_comparison")
SAM_DIR = BASE / "bowtie2_mapping_errors"
MANIFEST = (
    BASE / "simulated_CDS_reads/EF1alpha/with_errors/"
    "EF1alpha_error_simulation_manifest.tsv"
)
OUT = BASE / "bowtie2_mapping_errors_summary"
OUT.mkdir(parents=True, exist_ok=True)

manifest = pd.read_csv(MANIFEST, sep="\t")

def normalize_species(value):
    value = str(value).upper()
    if "CANDIDA" in value:
        return "CANDIDA"
    if "S288C" in value or "SACCHAROMYCES" in value:
        return "S288C"
    raise ValueError(f"Unknown source species: {value}")

def rate_label(rate):
    return f"{float(rate) * 100:g}".replace(".", "p")

def analyze_sam(path):
    alignments = defaultdict(
        lambda: {
            "CANDIDA_scores": [],
            "S288C_scores": []
        }
    )

    with open(path) as handle:
        for line in handle:
            if line.startswith("@"):
                continue

            fields = line.rstrip("\n").split("\t")
            qname = fields[0]
            flag = int(fields[1])
            reference = fields[2]

            if flag & 4 or reference == "*":
                continue

            score = None
            for tag in fields[11:]:
                if tag.startswith("AS:i:"):
                    score = int(tag.split(":")[-1])
                    break

            if score is None:
                continue

            if reference.startswith("CANDIDA|"):
                alignments[qname]["CANDIDA_scores"].append(score)
            elif reference.startswith("S288C|"):
                alignments[qname]["S288C_scores"].append(score)

    return alignments

per_read = []

for rate in sorted(manifest["error_rate"].unique()):
    label = rate_label(rate)

    for length in sorted(manifest["read_length"].unique()):
        sam = SAM_DIR / (
            f"EF1alpha_{length}nt_error_{label}pct.sam"
        )

        if not sam.exists():
            raise FileNotFoundError(sam)

        alignments = analyze_sam(sam)

        subset = manifest[
            (manifest["error_rate"] == rate) &
            (manifest["read_length"] == length)
        ]

        for _, row in subset.iterrows():
            read_id = row["read_id"]
            source = normalize_species(row["source_species"])

            result = alignments.get(
                read_id,
                {
                    "CANDIDA_scores": [],
                    "S288C_scores": []
                }
            )

            c_scores = result["CANDIDA_scores"]
            s_scores = result["S288C_scores"]

            c_best = max(c_scores) if c_scores else None
            s_best = max(s_scores) if s_scores else None

            has_c = c_best is not None
            has_s = s_best is not None

            if has_c and has_s:
                mapping_category = "BOTH_SPECIES"
            elif has_c:
                mapping_category = "CANDIDA_ONLY"
            elif has_s:
                mapping_category = "S288C_ONLY"
            else:
                mapping_category = "UNMAPPED"

            if has_c and has_s:
                if c_best > s_best:
                    best_species = "CANDIDA"
                elif s_best > c_best:
                    best_species = "S288C"
                else:
                    best_species = "TIE"
            elif has_c:
                best_species = "CANDIDA"
            elif has_s:
                best_species = "S288C"
            else:
                best_species = "UNMAPPED"

            if best_species == "UNMAPPED":
                assignment = "UNMAPPED"
            elif best_species == "TIE":
                assignment = "TIE"
            elif best_species == source:
                assignment = "SOURCE_BEST"
            else:
                assignment = "OPPOSITE_SPECIES_BEST"

            delta = (
                c_best - s_best
                if has_c and has_s
                else None
            )

            per_read.append({
                "read_id": read_id,
                "source_gene": row["source_gene"],
                "source_species": source,
                "read_length": length,
                "error_rate": rate,
                "number_of_errors": row["number_of_errors"],
                "candida_alignment_count": len(c_scores),
                "s288c_alignment_count": len(s_scores),
                "candida_best_AS": c_best,
                "s288c_best_AS": s_best,
                "candida_minus_s288c_AS": delta,
                "mapping_category": mapping_category,
                "best_score_species": best_species,
                "assignment_result": assignment
            })

per_read_df = pd.DataFrame(per_read)

per_read_file = OUT / "EF1alpha_error_per_read.tsv"
per_read_df.to_csv(per_read_file, sep="\t", index=False)

summary = (
    per_read_df
    .groupby(
        ["error_rate", "read_length", "source_species"],
        dropna=False
    )
    .agg(
        reads=("read_id", "count"),
        unmapped=("mapping_category",
                  lambda x: (x == "UNMAPPED").sum()),
        both_species=("mapping_category",
                      lambda x: (x == "BOTH_SPECIES").sum()),
        candida_only=("mapping_category",
                      lambda x: (x == "CANDIDA_ONLY").sum()),
        s288c_only=("mapping_category",
                    lambda x: (x == "S288C_ONLY").sum()),
        source_best=("assignment_result",
                     lambda x: (x == "SOURCE_BEST").sum()),
        opposite_best=("assignment_result",
                       lambda x: (x == "OPPOSITE_SPECIES_BEST").sum()),
        ties=("assignment_result",
              lambda x: (x == "TIE").sum())
    )
    .reset_index()
)

for column in [
    "unmapped", "both_species", "candida_only",
    "s288c_only", "source_best", "opposite_best", "ties"
]:
    summary[column + "_pct"] = (
        summary[column] / summary["reads"] * 100
    ).round(2)

summary_file = OUT / "EF1alpha_error_mapping_summary.tsv"
summary.to_csv(summary_file, sep="\t", index=False)

print("\n=== SUMMARY BY ERROR RATE, READ LENGTH AND SOURCE ===")
print(summary.to_string(index=False))

print("\n=== BEST SCORE SPECIES ===")
best = (
    per_read_df
    .groupby(
        ["error_rate", "read_length", "source_species",
         "best_score_species"]
    )
    .size()
    .unstack(fill_value=0)
)
print(best.to_string())

print("\n=== AS DIFFERENCE FOR READS MAPPING TO BOTH SPECIES ===")
both = per_read_df[
    per_read_df["mapping_category"] == "BOTH_SPECIES"
]

if not both.empty:
    print(
        both.groupby(
            ["error_rate", "read_length", "source_species"]
        )["candida_minus_s288c_AS"]
        .agg(["count", "mean", "median", "min", "max"])
        .round(2)
        .to_string()
    )

print("\nSaved:")
print(per_read_file)
print(summary_file)
print("\nTotal reads analyzed:", len(per_read_df))
