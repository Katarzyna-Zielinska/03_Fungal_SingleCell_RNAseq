from pathlib import Path
from collections import defaultdict
import re
import pandas as pd

BASE = Path("results/GSE251966/gene_similarity/cds_comparison")
SAM_DIR = BASE / "bowtie2_mapping_local"
MANIFEST = (
    BASE / "simulated_CDS_reads/EF1alpha/with_errors/"
    "EF1alpha_error_simulation_manifest.tsv"
)
OUT = BASE / "bowtie2_mapping_local_summary"
OUT.mkdir(parents=True, exist_ok=True)

manifest = pd.read_csv(MANIFEST, sep="\t")

def normalize_species(value):
    value = str(value).upper()
    if "CANDIDA" in value:
        return "CANDIDA"
    if "S288C" in value or "SACCHAROMYCES" in value:
        return "S288C"
    raise ValueError(f"Unknown species: {value}")

def rate_label(rate):
    return f"{float(rate) * 100:g}".replace(".", "p")

def softclip_length(cigar):
    return sum(
        int(length)
        for length, operation in re.findall(r"(\d+)([MIDNSHP=X])", cigar)
        if operation == "S"
    )

def analyze_sam(path):
    alignments = defaultdict(
        lambda: {
            "CANDIDA": [],
            "S288C": []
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
            cigar = fields[5]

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
                species = "CANDIDA"
            elif reference.startswith("S288C|"):
                species = "S288C"
            else:
                continue

            alignments[qname][species].append({
                "AS": score,
                "softclip": softclip_length(cigar),
                "CIGAR": cigar
            })

    return alignments

records = []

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
                {"CANDIDA": [], "S288C": []}
            )

            c = result["CANDIDA"]
            s = result["S288C"]

            c_best = max((x["AS"] for x in c), default=None)
            s_best = max((x["AS"] for x in s), default=None)

            def best_clip(items, best_score):
                if best_score is None:
                    return None
                return max(
                    x["softclip"] for x in items
                    if x["AS"] == best_score
                )

            has_c = c_best is not None
            has_s = s_best is not None

            if has_c and has_s:
                category = "BOTH_SPECIES"
                if c_best > s_best:
                    best_species = "CANDIDA"
                elif s_best > c_best:
                    best_species = "S288C"
                else:
                    best_species = "TIE"
            elif has_c:
                category = "CANDIDA_ONLY"
                best_species = "CANDIDA"
            elif has_s:
                category = "S288C_ONLY"
                best_species = "S288C"
            else:
                category = "UNMAPPED"
                best_species = "UNMAPPED"

            if best_species == "UNMAPPED":
                assignment = "UNMAPPED"
            elif best_species == "TIE":
                assignment = "TIE"
            elif best_species == source:
                assignment = "SOURCE_BEST"
            else:
                assignment = "OPPOSITE_SPECIES_BEST"

            records.append({
                "read_id": read_id,
                "source_gene": row["source_gene"],
                "source_species": source,
                "read_length": length,
                "error_rate": rate,
                "number_of_errors": row["number_of_errors"],
                "candida_best_AS": c_best,
                "s288c_best_AS": s_best,
                "candida_best_softclip": best_clip(c, c_best),
                "s288c_best_softclip": best_clip(s, s_best),
                "mapping_category": category,
                "best_score_species": best_species,
                "assignment_result": assignment
            })

df = pd.DataFrame(records)

per_read_path = OUT / "EF1alpha_local_per_read.tsv"
df.to_csv(per_read_path, sep="\t", index=False)

summary = (
    df.groupby(
        ["error_rate", "read_length", "source_species"]
    )
    .agg(
        reads=("read_id", "count"),
        unmapped=("mapping_category",
                  lambda x: (x == "UNMAPPED").sum()),
        both_species=("mapping_category",
                      lambda x: (x == "BOTH_SPECIES").sum()),
        source_best=("assignment_result",
                     lambda x: (x == "SOURCE_BEST").sum()),
        opposite_best=("assignment_result",
                       lambda x: (x == "OPPOSITE_SPECIES_BEST").sum()),
        ties=("assignment_result",
              lambda x: (x == "TIE").sum()),
        candida_clipped=("candida_best_softclip",
                         lambda x: (x.fillna(0) > 0).sum()),
        s288c_clipped=("s288c_best_softclip",
                       lambda x: (x.fillna(0) > 0).sum())
    )
    .reset_index()
)

summary_path = OUT / "EF1alpha_local_summary.tsv"
summary.to_csv(summary_path, sep="\t", index=False)

print("\n=== LOCAL MAPPING SUMMARY ===")
print(summary.to_string(index=False))

print("\n=== SOFT CLIPPING AMONG BEST-SCORE ALIGNMENTS ===")
for column in ["candida_best_softclip", "s288c_best_softclip"]:
    print(f"\n{column}")
    print(
        df.groupby(["error_rate", "read_length"])[column]
        .agg(["count", "mean", "median", "max"])
        .round(2)
        .to_string()
    )

print("\nSaved:")
print(per_read_path)
print(summary_path)
print("\nTotal reads:", len(df))
