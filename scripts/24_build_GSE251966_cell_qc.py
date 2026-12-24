import re
import numpy as np
import pandas as pd
from pathlib import Path
from scipy.io import mmread

BASE = Path("notebooks/Brettner et al yeast SPLiTseq data")
OUT = Path("results/qc_GSE251966")
OUT.mkdir(parents=True, exist_ok=True)

SAMPLES = ["exp1s1", "exp1s2", "exp1s3", "exp3s1", "exp3s2"]

MATRICES = {
    "matrix": "matrix.mtx",
    "unique_mult_uniform": "UniqueAndMult-Uniform.mtx",
}

# Niezależna maska oparta na identyfikatorach cech.
# 22 cechy jądrowe rDNA/rRNA + 2 mitochondrialne rRNA.
RRNA_PATTERN = re.compile(
    r"^(RDN37|RDN25|RDN58|RDN18|RDN5-[1-6]|ITS1|ITS2|ETS1|ETS2|Q0020|Q0158)(-|$)"
)

cell_results = []
mask_results = []
summary_results = []

for sample in SAMPLES:
    raw = BASE / sample / "GeneFull/raw"

    features = pd.read_csv(
        raw / "features.tsv",
        sep="\t",
        header=None,
        dtype=str
    )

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

    gene_ids = features.iloc[:, 0].str.strip()
    rrna_mask = gene_ids.str.match(RRNA_PATTERN).to_numpy()

    rrna_ids = gene_ids[rrna_mask].tolist()

    mask_results.append({
        "sample": sample,
        "total_features": len(gene_ids),
        "rrna_mask_features": int(rrna_mask.sum()),
        "rrna_feature_ids": ";".join(rrna_ids),
    })

    barcode_index = pd.Series(
        np.arange(len(barcodes)),
        index=barcodes
    )
    selected_idx = barcode_index.loc[filtered].to_numpy()

    for matrix_label, matrix_file in MATRICES.items():
        print(f"Processing {sample}: {matrix_label}")

        matrix = mmread(raw / matrix_file).tocsr()

        if matrix.shape != (len(features), len(barcodes)):
            raise ValueError(
                f"Dimension mismatch: {sample}, {matrix_label}"
            )

        selected = matrix[:, selected_idx].tocsr()

        total_counts = np.asarray(
            selected.sum(axis=0)
        ).ravel()

        detected_features = np.asarray(
            (selected > 0).sum(axis=0)
        ).ravel()

        rrna_counts = np.asarray(
            selected[rrna_mask, :].sum(axis=0)
        ).ravel()

        non_rrna_counts = total_counts - rrna_counts

        detected_non_rrna = np.asarray(
            (selected[~rrna_mask, :] > 0).sum(axis=0)
        ).ravel()

        rrna_pct = np.divide(
            rrna_counts * 100,
            total_counts,
            out=np.zeros_like(rrna_counts, dtype=float),
            where=total_counts != 0
        )

        for i, barcode in enumerate(filtered):
            cell_results.append({
                "sample": sample,
                "matrix_type": matrix_label,
                "barcode": barcode,
                "total_counts": total_counts[i],
                "detected_features": detected_features[i],
                "rrna_counts": rrna_counts[i],
                "rrna_pct": rrna_pct[i],
                "non_rrna_counts": non_rrna_counts[i],
                "detected_non_rrna": detected_non_rrna[i],
            })

        metrics = {
            "total_counts": total_counts,
            "detected_features": detected_features,
            "rrna_counts": rrna_counts,
            "rrna_pct": rrna_pct,
            "non_rrna_counts": non_rrna_counts,
            "detected_non_rrna": detected_non_rrna,
        }

        row = {
            "sample": sample,
            "matrix_type": matrix_label,
            "n_barcodes": len(filtered),
            "n_zero_total": int((total_counts == 0).sum()),
        }

        for metric_name, values in metrics.items():
            row[f"{metric_name}_median"] = np.median(values)
            row[f"{metric_name}_q25"] = np.quantile(values, 0.25)
            row[f"{metric_name}_q75"] = np.quantile(values, 0.75)
            row[f"{metric_name}_mean"] = np.mean(values)

        summary_results.append(row)

cell_df = pd.DataFrame(cell_results)
mask_df = pd.DataFrame(mask_results)
summary_df = pd.DataFrame(summary_results)

cell_path = OUT / "cell_qc_both_matrices.tsv"
summary_path = OUT / "cell_qc_summary_both_matrices.tsv"
mask_path = OUT / "rrna_mask_audit.tsv"

cell_df.to_csv(cell_path, sep="\t", index=False)
summary_df.to_csv(summary_path, sep="\t", index=False)
mask_df.to_csv(mask_path, sep="\t", index=False)

print("\n=== rRNA/rDNA mask audit ===")
print(mask_df[[
    "sample", "total_features", "rrna_mask_features"
]].to_string(index=False))

print("\n=== QC summary ===")
print(summary_df[[
    "sample",
    "matrix_type",
    "n_barcodes",
    "total_counts_median",
    "detected_features_median",
    "rrna_pct_median",
    "non_rrna_counts_median",
    "detected_non_rrna_median",
]].to_string(index=False))

print("\nSaved:")
print(cell_path)
print(summary_path)
print(mask_path)
