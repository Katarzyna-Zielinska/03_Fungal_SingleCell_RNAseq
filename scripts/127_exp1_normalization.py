from pathlib import Path
import numpy as np
import pandas as pd
from scipy.io import mmread, mmwrite
from scipy.sparse import csr_matrix
from sklearn.preprocessing import normalize

BASE = Path("results/GSE251966/species_specific_matrices_exp1")
OUT = Path("results/GSE251966/normalized_matrices_exp1")

for species in ["sc288", "sc5314"]:
    print(f"\nProcessing {species}...")

    input_dir = BASE / species
    output_dir = OUT / species
    output_dir.mkdir(parents=True, exist_ok=True)

    counts = mmread(input_dir / "counts.mtx").tocsr().astype(np.float64)
    genes = pd.read_csv(input_dir / "genes.tsv", sep="\t", header=None)
    barcodes = pd.read_csv(input_dir / "barcodes.tsv", sep="\t", header=None)

    assert counts.shape == (len(genes), len(barcodes))
    assert np.all(counts.data >= 0)

    library_sizes = np.asarray(counts.sum(axis=0)).ravel()

    normalized = normalize(
        counts.T,
        norm="l1",
        axis=1
    ).T.tocsr()

    normalized = normalized.multiply(10000).tocsr()
    normalized.data = np.log1p(normalized.data)

    mmwrite(output_dir / "log1p_cp10k.mtx", normalized)
    genes.to_csv(output_dir / "genes.tsv", sep="\t", index=False, header=False)
    barcodes.to_csv(output_dir / "barcodes.tsv", sep="\t", index=False, header=False)

    qc = pd.DataFrame({
        "barcode": barcodes.iloc[:, 0],
        "library_size": library_sizes,
        "detected_genes": np.asarray((counts > 0).sum(axis=0)).ravel()
    })
    qc.to_csv(output_dir / "cell_qc.tsv", sep="\t", index=False)

    print("Input:", counts.shape)
    print("Output:", normalized.shape)
    print("Non-zero:", normalized.nnz)
    print("Validation:", "PASS" if normalized.shape == counts.shape else "FAIL")

print("\nNORMALIZATION COMPLETE")
