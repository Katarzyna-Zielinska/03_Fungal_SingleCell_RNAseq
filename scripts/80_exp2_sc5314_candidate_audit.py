from pathlib import Path
import pandas as pd

BASE = Path("results/GSE251966/exp2_species_QC")
OUT = BASE / "threshold_analysis"
OUT.mkdir(parents=True, exist_ok=True)

for sample in ["exp2s1", "exp2s2"]:

    df = pd.read_csv(
        BASE / f"{sample}_barcode_QC.tsv",
        sep="\t"
    )

    candidates = df[
        (df["total_non_rRNA_counts"] >= 100) &
        (df["total_non_rRNA_genes"] >= 30) &
        (df["sc5314_fraction"] >= 0.8)
    ].copy()

    print("\n" + "=" * 65)
    print(sample)
    print("=" * 65)

    print("Candidate barcodes:", len(candidates))

    metrics = [
        "total_non_rRNA_counts",
        "total_non_rRNA_genes",
        "sc288_non_rRNA_counts",
        "sc288_non_rRNA_genes",
        "sc5314_non_rRNA_counts",
        "sc5314_non_rRNA_genes",
        "sc5314_fraction"
    ]

    if len(candidates) == 0:
        print("No candidates.")
        continue

    print("\nCandidate metrics:")
    print(
        candidates[metrics]
        .describe(percentiles=[0.25, 0.5, 0.75, 0.9])
        .round(3)
        .to_string()
    )

    output = OUT / f"{sample}_sc5314_candidates_100_30.tsv"

    candidates.to_csv(
        output,
        sep="\t",
        index=False
    )

    print("\nSaved:", output)
