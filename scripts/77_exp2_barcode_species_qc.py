import gzip
import re
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.io import mmread

BASE = Path("data/raw/GSE251966")
OUT = Path("results/GSE251966/exp2_species_QC")
OUT.mkdir(parents=True, exist_ok=True)

species_df = pd.read_csv(
    "notebooks/gene_species_id.csv",
    encoding="utf-8-sig"
)

species_map = dict(zip(
    species_df["gene_id"].astype(str),
    species_df["species"].astype(str)
))

rrna_pattern = re.compile(
    r"RDN37|RDN25|RDN58|RDN18|RDN5|ITS1|ITS2|ETS1|ETS2",
    re.IGNORECASE
)

samples = {
    "exp2s1": "GSM7990656_exp2s1",
    "exp2s2": "GSM7990657_exp2s2"
}

for sample, prefix in samples.items():

    print(f"\n{'=' * 60}")
    print("SAMPLE:", sample)
    print(f"{'=' * 60}")

    folder = BASE / sample

    with gzip.open(
        folder / f"{prefix}_UniqueAndMult-Uniform.mtx.gz", "rb"
    ) as f:
        matrix = mmread(f).tocsr()

    features = pd.read_csv(
        folder / f"{prefix}_features.tsv.gz",
        sep="\t", header=None, dtype=str
    )

    barcodes = pd.read_csv(
        folder / f"{prefix}_barcodes.tsv.gz",
        sep="\t", header=None, dtype=str
    ).iloc[:, 0]

    gene_ids = features.iloc[:, 0].tolist()

    species = np.array([species_map[g] for g in gene_ids])

    rrna_mask = np.array([
        bool(rrna_pattern.search(g)) for g in gene_ids
    ])

    print("rRNA features detected:", rrna_mask.sum())

    records = []

    for label in ["sc288", "sc5314"]:

        idx = np.where(species == label)[0]
        non_rrna_idx = idx[~rrna_mask[idx]]

        sub = matrix[non_rrna_idx, :].tocsr()

        counts = np.asarray(sub.sum(axis=0)).ravel()
        genes = np.asarray((sub > 0).sum(axis=0)).ravel()

        records.append(pd.DataFrame({
            "barcode": barcodes,
            f"{label}_non_rRNA_counts": counts,
            f"{label}_non_rRNA_genes": genes
        }))

    df = records[0].merge(records[1], on="barcode")

    df["total_non_rRNA_counts"] = (
        df["sc288_non_rRNA_counts"] +
        df["sc5314_non_rRNA_counts"]
    )

    df["total_non_rRNA_genes"] = (
        df["sc288_non_rRNA_genes"] +
        df["sc5314_non_rRNA_genes"]
    )

    total = df["total_non_rRNA_counts"].to_numpy()

    df["sc288_fraction"] = np.divide(
        df["sc288_non_rRNA_counts"],
        total,
        out=np.zeros(len(df), dtype=float),
        where=total > 0
    )

    df["sc5314_fraction"] = np.divide(
        df["sc5314_non_rRNA_counts"],
        total,
        out=np.zeros(len(df), dtype=float),
        where=total > 0
    )

    output = OUT / f"{sample}_barcode_QC.tsv"
    df.to_csv(output, sep="\t", index=False)

    print("Saved:", output)
    print("Total barcodes:", len(df))
    print("Nonzero non-rRNA barcodes:",
          (df["total_non_rRNA_counts"] > 0).sum())

    print("\nNon-rRNA counts:")
    print(df["total_non_rRNA_counts"].describe(
        percentiles=[.25, .5, .75, .90, .95, .99]
    ).round(2))

    print("\nDetected non-rRNA genes:")
    print(df["total_non_rRNA_genes"].describe(
        percentiles=[.25, .5, .75, .90, .95, .99]
    ).round(2))

    print("\nNon-rRNA species classification:")

    print("sc288 >=80%:",
          ((df["sc288_fraction"] >= .8) &
           (df["total_non_rRNA_counts"] > 0)).sum())

    print("sc5314 >=80%:",
          ((df["sc5314_fraction"] >= .8) &
           (df["total_non_rRNA_counts"] > 0)).sum())

    print("Mixed:",
          ((df["sc288_fraction"] > 0) &
           (df["sc5314_fraction"] > 0) &
           (df["sc288_fraction"] < .8) &
           (df["sc5314_fraction"] < .8)).sum())

print("\nEXP2 BARCODE QC COMPLETED")
