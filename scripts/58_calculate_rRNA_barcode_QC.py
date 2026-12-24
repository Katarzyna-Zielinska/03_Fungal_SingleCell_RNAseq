from pathlib import Path
import numpy as np
import pandas as pd
from scipy.io import mmread
import re

BASE = Path("notebooks/Brettner et al yeast SPLiTseq data")
OUT = Path("results/GSE251966/barcode_QC/rRNA_analysis")
OUT.mkdir(parents=True, exist_ok=True)

SAMPLES = ["exp1s1", "exp1s2", "exp1s3", "exp3s1", "exp3s2"]
MATRICES = ["matrix.mtx", "UniqueAndMult-Uniform.mtx"]

RRNA_PATTERN = re.compile(
    r"^(RDN37|RDN25|RDN58|RDN18|RDN5-[1-6]|ITS1|ITS2|ETS1|ETS2|Q0020|Q0158)(-|$)"
)

summary = []

for sample in SAMPLES:
    raw = BASE / sample / "GeneFull" / "raw"

    features = pd.read_csv(
        raw / "features.tsv",
        sep="\t",
        header=None,
        dtype=str
    )

    gene_ids = features.iloc[:, 0].str.strip()

    nuclear_mask = gene_ids.str.match(
        r"^(RDN37|RDN25|RDN58|RDN18|RDN5-[1-6]|ITS1|ITS2|ETS1|ETS2)(-|$)",
        na=False
    ).to_numpy()

    mitochondrial_mask = gene_ids.isin(["Q0020", "Q0158"]).to_numpy()
    rrna_mask = nuclear_mask | mitochondrial_mask

    assert nuclear_mask.sum() == 22, (
        f"{sample}: expected 22 nuclear features, "
        f"found {nuclear_mask.sum()}"
    )
    assert mitochondrial_mask.sum() == 2
    assert rrna_mask.sum() == 24

    barcodes = pd.read_csv(
        raw / "barcodes.tsv",
        header=None,
        dtype=str
    ).iloc[:, 0].str.strip()

    filtered = pd.read_csv(
        raw / "filtered_barcodes.tsv",
        header=None,
        dtype=str
    ).iloc[:, 0].str.strip()

    filtered_set = set(filtered)

    for matrix_name in MATRICES:
        print(f"\nProcessing {sample} | {matrix_name}")

        matrix = mmread(raw / matrix_name).tocsr()

        total = np.asarray(matrix.sum(axis=0)).ravel()
        nuclear = np.asarray(matrix[nuclear_mask, :].sum(axis=0)).ravel()
        mitochondrial = np.asarray(
            matrix[mitochondrial_mask, :].sum(axis=0)
        ).ravel()
        rrna = nuclear + mitochondrial
        non_rrna = total - rrna

        metrics = pd.DataFrame({
            "barcode": barcodes,
            "group": [
                "author_filtered" if bc in filtered_set
                else "other_barcodes"
                for bc in barcodes
            ],
            "total_counts": total,
            "nuclear_rRNA_counts": nuclear,
            "mitochondrial_rRNA_counts": mitochondrial,
            "total_rRNA_counts": rrna,
            "non_rRNA_counts": non_rrna,
        })

        metrics["nuclear_rRNA_pct"] = np.divide(
            100 * nuclear, total,
            out=np.zeros_like(total, dtype=float),
            where=total > 0
        )

        metrics["mitochondrial_rRNA_pct"] = np.divide(
            100 * mitochondrial, total,
            out=np.zeros_like(total, dtype=float),
            where=total > 0
        )

        metrics["total_rRNA_pct"] = np.divide(
            100 * rrna, total,
            out=np.zeros_like(total, dtype=float),
            where=total > 0
        )

        metrics["non_rRNA_pct"] = np.divide(
            100 * non_rrna, total,
            out=np.zeros_like(total, dtype=float),
            where=total > 0
        )

        # Save detailed metrics for nonzero barcodes only.
        detected = metrics[metrics["total_counts"] > 0].copy()

        detailed_file = OUT / (
            f"{sample}_{matrix_name.replace('.mtx', '')}_rRNA_metrics.tsv"
        )
        detected.to_csv(detailed_file, sep="\t", index=False)

        for group_name, subset in metrics.groupby("group"):
            row = {
                "sample": sample,
                "matrix": matrix_name,
                "group": group_name,
                "n_barcodes": len(subset),
                "n_nonzero": int((subset["total_counts"] > 0).sum()),
            }

            for col in [
                "total_counts",
                "nuclear_rRNA_counts",
                "mitochondrial_rRNA_counts",
                "total_rRNA_counts",
                "non_rRNA_counts",
                "nuclear_rRNA_pct",
                "mitochondrial_rRNA_pct",
                "total_rRNA_pct",
                "non_rRNA_pct",
            ]:
                for q in [0.50, 0.75, 0.90]:
                    row[f"{col}_q{int(q * 100)}"] = subset[col].quantile(q)

            summary.append(row)

        print("Nuclear rRNA features:", nuclear_mask.sum())
        print("Mitochondrial rRNA features:", mitochondrial_mask.sum())
        print("Saved:", detailed_file)

summary_df = pd.DataFrame(summary)
summary_file = OUT / "rRNA_QC_group_summary.tsv"
summary_df.to_csv(summary_file, sep="\t", index=False)

print("\n=== rRNA QC GROUP SUMMARY ===")
print(summary_df.to_string(index=False))
print("\nSaved summary:", summary_file)
