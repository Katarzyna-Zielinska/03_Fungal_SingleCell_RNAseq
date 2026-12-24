from pathlib import Path
import pandas as pd

BASE = Path("notebooks/Brettner et al yeast SPLiTseq data")
SAMPLES = ["exp1s1", "exp1s2", "exp1s3", "exp3s1", "exp3s2"]

results = []

for sample in SAMPLES:
    raw = BASE / sample / "GeneFull" / "raw"

    all_barcodes = pd.read_csv(
        raw / "barcodes.tsv",
        sep="\t",
        header=None,
        dtype=str
    ).iloc[:, 0].str.strip()

    filtered = pd.read_csv(
        raw / "filtered_barcodes.tsv",
        sep="\t",
        header=None,
        dtype=str
    ).iloc[:, 0].str.strip()

    all_set = set(all_barcodes)
    filtered_set = set(filtered)

    duplicates = int(filtered.duplicated().sum())
    missing = filtered_set - all_set

    result = {
        "sample": sample,
        "all_barcodes": len(all_barcodes),
        "filtered_barcodes": len(filtered),
        "filtered_duplicates": duplicates,
        "filtered_in_matrix": len(filtered_set & all_set),
        "filtered_not_in_matrix": len(missing),
        "percent_of_all": 100 * len(filtered_set) / len(all_set),
    }

    results.append(result)

    print(f"\n=== {sample} ===")
    for key, value in result.items():
        if key != "sample":
            print(f"{key}: {value}")

    if missing:
        print("Examples missing from matrix:", list(missing)[:5])

out = Path("results/GSE251966/matrix_validation")
out.mkdir(parents=True, exist_ok=True)

report = pd.DataFrame(results)
report.to_csv(
    out / "filtered_barcodes_validation.tsv",
    sep="\t",
    index=False
)

print("\n=== SUMMARY ===")
print(report.to_string(index=False))
