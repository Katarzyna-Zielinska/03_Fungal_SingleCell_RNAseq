from pathlib import Path
import pandas as pd

BASE = Path("results/GSE251966/gene_similarity/cds_comparison")

END_FILE = (
    BASE / "bowtie2_mapping_errors_summary/"
    "EF1alpha_error_per_read.tsv"
)

LOCAL_FILE = (
    BASE / "bowtie2_mapping_local_summary/"
    "EF1alpha_local_per_read.tsv"
)

OUT = BASE / "mapping_modes_comparison"
OUT.mkdir(parents=True, exist_ok=True)

end = pd.read_csv(END_FILE, sep="\t")
local = pd.read_csv(LOCAL_FILE, sep="\t")

keys = [
    "read_id",
    "source_gene",
    "source_species",
    "read_length",
    "error_rate"
]

for name, df in [("END-TO-END", end), ("LOCAL", local)]:
    missing = set(keys) - set(df.columns)
    if missing:
        raise ValueError(f"{name}: missing columns {missing}")

    if df["read_id"].duplicated().any():
        raise ValueError(f"{name}: duplicated read IDs")

comparison = end.merge(
    local,
    on=keys,
    how="outer",
    suffixes=("_end", "_local"),
    indicator=True,
    validate="one_to_one"
)

if not (comparison["_merge"] == "both").all():
    raise ValueError("Read IDs do not match between mapping modes")

comparison.drop(columns="_merge", inplace=True)

comparison["mapping_changed"] = (
    comparison["mapping_category_end"]
    != comparison["mapping_category_local"]
)

comparison["best_species_changed"] = (
    comparison["best_score_species_end"]
    != comparison["best_score_species_local"]
)

comparison["assignment_changed"] = (
    comparison["assignment_result_end"]
    != comparison["assignment_result_local"]
)

per_read_file = OUT / "EF1alpha_end_vs_local_per_read.tsv"
comparison.to_csv(per_read_file, sep="\t", index=False)

summary = (
    comparison.groupby(
        ["error_rate", "read_length"],
        dropna=False
    )
    .agg(
        reads=("read_id", "count"),
        mapping_category_changed=("mapping_changed", "sum"),
        best_species_changed=("best_species_changed", "sum"),
        assignment_changed=("assignment_changed", "sum"),
        end_unmapped=("mapping_category_end",
                      lambda x: (x == "UNMAPPED").sum()),
        local_unmapped=("mapping_category_local",
                        lambda x: (x == "UNMAPPED").sum()),
        end_both_species=("mapping_category_end",
                          lambda x: (x == "BOTH_SPECIES").sum()),
        local_both_species=("mapping_category_local",
                            lambda x: (x == "BOTH_SPECIES").sum()),
        end_opposite_best=("assignment_result_end",
                           lambda x: (x == "OPPOSITE_SPECIES_BEST").sum()),
        local_opposite_best=("assignment_result_local",
                             lambda x: (x == "OPPOSITE_SPECIES_BEST").sum()),
        local_candida_clipped=("candida_best_softclip",
                               lambda x: (x.fillna(0) > 0).sum()),
        local_s288c_clipped=("s288c_best_softclip",
                             lambda x: (x.fillna(0) > 0).sum())
    )
    .reset_index()
)

summary_file = OUT / "EF1alpha_end_vs_local_summary.tsv"
summary.to_csv(summary_file, sep="\t", index=False)

print("\n=== END-TO-END vs LOCAL ===")
print(summary.to_string(index=False))

print("\n=== TRANSITIONS IN MAPPING CATEGORY ===")
transitions = pd.crosstab(
    comparison["mapping_category_end"],
    comparison["mapping_category_local"],
    margins=True
)
print(transitions.to_string())

print("\n=== TRANSITIONS IN BEST-SCORE SPECIES ===")
best_transitions = pd.crosstab(
    comparison["best_score_species_end"],
    comparison["best_score_species_local"],
    margins=True
)
print(best_transitions.to_string())

print("\nSaved:")
print(per_read_file)
print(summary_file)

print("\nMatched reads:", len(comparison))
