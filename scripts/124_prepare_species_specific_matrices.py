
#!/usr/bin/env python3

"""
SCRIPT 124
Species-specific raw count matrix preparation for GSE251966 exp1.

Species:
- sc288  = Saccharomyces cerevisiae S288C
- sc5314 = Candida albicans SC5314

Input:
- Filtered B_full_exp1 matrices
- gene_species_id.csv
- species_validation_per_barcode.tsv

Selection:
- sc288_dominant
- sc5314_dominant
- mixed_below_80pct excluded from primary matrices

Output:
- Separate raw count matrices for both species
- Barcode metadata
- Gene lists
- Mixed barcode audit
- Sample selection summary
- Validation report

Original data are not modified.
"""

from pathlib import Path
import sys

import numpy as np
import pandas as pd

from scipy.io import mmread, mmwrite
from scipy.sparse import hstack


# ============================================================
# 1. PATHS AND SETTINGS
# ============================================================

ROOT = Path.cwd()

MATRIX_ROOT = (
    ROOT
    / "results/GSE251966/analysis_matrices_filtered/B_full_exp1"
)

GENE_MAP_FILE = (
    ROOT / "notebooks/gene_species_id.csv"
)

BARCODE_SPECIES_FILE = (
    ROOT / "results/GSE251966/species_validation_per_barcode.tsv"
)

OUT = (
    ROOT
    / "results/GSE251966/species_specific_matrices_exp1"
)

SAMPLES = [
    "exp1s1",
    "exp1s2",
    "exp1s3",
]

SPECIES = {
    "sc288": "Saccharomyces_cerevisiae_S288C",
    "sc5314": "Candida_albicans_SC5314",
}

EXPECTED = {
    "exp1s1": {
        "sc288": 466,
        "sc5314": 178,
        "mixed": 1,
    },
    "exp1s2": {
        "sc288": 798,
        "sc5314": 224,
        "mixed": 12,
    },
    "exp1s3": {
        "sc288": 1244,
        "sc5314": 267,
        "mixed": 24,
    },
}


# ============================================================
# 2. HELPER FUNCTIONS
# ============================================================

def read_one_column(path):
    """Read gene or barcode identifiers from a one-column TSV."""

    df = pd.read_csv(
        path,
        sep="\t",
        header=None,
        dtype=str,
        encoding="utf-8-sig",
    )

    values = df.iloc[:, 0].astype(str).str.strip()

    if len(values) > 0:
        if values.iloc[0].lower() in {
            "gene_id",
            "gene",
            "barcode",
            "feature",
        }:
            values = values.iloc[1:]

    return values.reset_index(drop=True)


def read_matrix_sample(sample):
    """Load filtered matrix, gene IDs and barcodes."""

    folder = MATRIX_ROOT / sample

    matrix_file = folder / "counts.mtx"
    genes_file = folder / "genes.tsv"
    barcodes_file = folder / "barcodes.tsv"

    for path in [
        matrix_file,
        genes_file,
        barcodes_file,
    ]:
        if not path.exists():
            raise FileNotFoundError(
                f"Missing input file: {path}"
            )

    matrix = mmread(matrix_file).tocsr()

    genes = read_one_column(genes_file)
    barcodes = read_one_column(barcodes_file)

    if matrix.shape != (
        len(genes),
        len(barcodes),
    ):
        raise ValueError(
            f"{sample}: matrix dimensions {matrix.shape} "
            f"do not match genes={len(genes)} "
            f"and barcodes={len(barcodes)}"
        )

    if genes.duplicated().any():
        raise ValueError(
            f"{sample}: duplicate gene IDs"
        )

    if barcodes.duplicated().any():
        raise ValueError(
            f"{sample}: duplicate barcodes"
        )

    return matrix, genes, barcodes


def validate_integer_counts(matrix, sample):
    """Check that the input contains valid raw integer counts."""

    values = matrix.data

    if not np.isfinite(values).all():
        raise ValueError(
            f"{sample}: non-finite matrix values"
        )

    if (values < 0).any():
        raise ValueError(
            f"{sample}: negative matrix values"
        )

    if not np.allclose(
        values,
        np.round(values),
    ):
        raise ValueError(
            f"{sample}: non-integer values detected. "
            "Expected raw count matrix."
        )


def save_one_column(values, path):
    """Save identifiers as a headerless TSV."""

    pd.Series(values).to_csv(
        path,
        sep="\t",
        index=False,
        header=False,
    )


# ============================================================
# 3. LOAD GENE SPECIES MAPPING
# ============================================================

print("=" * 72)
print("SCRIPT 124: SPECIES-SPECIFIC MATRIX PREPARATION")
print("=" * 72)

if not GENE_MAP_FILE.exists():
    raise FileNotFoundError(GENE_MAP_FILE)

gene_map = pd.read_csv(
    GENE_MAP_FILE,
    encoding="utf-8-sig",
    dtype=str,
)

required_gene_columns = {
    "gene_id",
    "species",
}

if not required_gene_columns.issubset(
    gene_map.columns
):
    raise ValueError(
        "gene_species_id.csv must contain gene_id and species"
    )

gene_map["gene_id"] = (
    gene_map["gene_id"].str.strip()
)

gene_map["species"] = (
    gene_map["species"].str.strip().str.lower()
)

if gene_map["gene_id"].duplicated().any():
    raise ValueError(
        "Duplicate gene IDs in gene_species_id.csv"
    )

if set(gene_map["species"].unique()) != {
    "sc288",
    "sc5314",
}:
    raise ValueError(
        "Unexpected species labels in gene mapping"
    )

print("\nGene mapping:")
print(
    gene_map["species"]
    .value_counts()
    .to_string()
)


# ============================================================
# 4. LOAD BARCODE SPECIES VALIDATION
# ============================================================

if not BARCODE_SPECIES_FILE.exists():
    raise FileNotFoundError(
        BARCODE_SPECIES_FILE
    )

barcode_validation = pd.read_csv(
    BARCODE_SPECIES_FILE,
    sep="\t",
    encoding="utf-8-sig",
    dtype={
        "sample": str,
        "barcode": str,
    },
)

required_barcode_columns = {
    "sample",
    "barcode",
    "classification_80",
    "sc288_fraction",
    "sc5314_fraction",
}

if not required_barcode_columns.issubset(
    barcode_validation.columns
):
    raise ValueError(
        "Species validation table is missing required columns"
    )

barcode_validation["sample"] = (
    barcode_validation["sample"].str.strip()
)

barcode_validation["barcode"] = (
    barcode_validation["barcode"].str.strip()
)

if barcode_validation.duplicated(
    ["sample", "barcode"]
).any():
    raise ValueError(
        "Duplicate sample/barcode pairs in validation table"
    )

print("\nBarcode classification:")
print(
    barcode_validation["classification_80"]
    .value_counts(dropna=False)
    .to_string()
)


# ============================================================
# 5. PREPARE SPECIES GENE LISTS
# ============================================================

gene_indices = {}

for species in SPECIES:

    gene_indices[species] = (
        gene_map.loc[
            gene_map["species"] == species,
            "gene_id",
        ].tolist()
    )

    print(
        f"\n{species}: "
        f"{len(gene_indices[species])} genes"
    )


# ============================================================
# 6. PROCESS EACH SAMPLE
# ============================================================

species_matrices = {
    species: []
    for species in SPECIES
}

species_metadata = {
    species: []
    for species in SPECIES
}

sample_summary = []
mixed_records = []

reference_gene_order = None

for sample in SAMPLES:

    print("\n" + "-" * 72)
    print(f"Processing {sample}")
    print("-" * 72)

    matrix, genes, barcodes = (
        read_matrix_sample(sample)
    )

    validate_integer_counts(
        matrix,
        sample,
    )

    print(
        "Input matrix:",
        matrix.shape,
    )

    # --------------------------------------------------------
    # Gene order consistency
    # --------------------------------------------------------

    if reference_gene_order is None:

        reference_gene_order = genes.tolist()

    elif genes.tolist() != reference_gene_order:

        raise ValueError(
            f"{sample}: gene order differs between samples"
        )

    # --------------------------------------------------------
    # Match barcode validation to matrix
    # --------------------------------------------------------

    sample_validation = barcode_validation.loc[
        barcode_validation["sample"] == sample
    ].copy()

    if sample_validation.empty:
        raise ValueError(
            f"No species validation records for {sample}"
        )

    matrix_barcode_set = set(barcodes.tolist())

    validation_barcode_set = set(
        sample_validation["barcode"].tolist()
    )

    missing_validation = (
        matrix_barcode_set - validation_barcode_set
    )

    extra_validation = (
        validation_barcode_set - matrix_barcode_set
    )

    if missing_validation or extra_validation:

        raise ValueError(
            f"{sample}: barcode sets differ. "
            f"Missing validation: {len(missing_validation)}; "
            f"extra validation: {len(extra_validation)}"
        )

    validation_lookup = (
        sample_validation.set_index("barcode")
    )

    classification = (
        validation_lookup
        .loc[barcodes.tolist(), "classification_80"]
        .to_numpy()
    )

    # --------------------------------------------------------
    # Store mixed barcode audit
    # --------------------------------------------------------

    mixed_positions = np.flatnonzero(
        classification == "mixed_below_80pct"
    )

    for position in mixed_positions:

        barcode = barcodes.iloc[position]

        row = (
            validation_lookup.loc[barcode]
            .to_dict()
        )

        row["sample"] = sample
        row["barcode"] = barcode

        mixed_records.append(row)

    # --------------------------------------------------------
    # Process each species separately
    # --------------------------------------------------------

    sample_counts = {
        "sc288": 0,
        "sc5314": 0,
        "mixed": len(mixed_positions),
    }

    gene_lookup = {
        gene: i
        for i, gene in enumerate(genes)
    }

    for species in SPECIES:

        if species == "sc288":
            label = "sc288_dominant"
        else:
            label = "sc5314_dominant"

        selected_positions = np.flatnonzero(
            classification == label
        )

        selected_barcodes = (
            barcodes.iloc[selected_positions]
            .tolist()
        )

        if len(selected_positions) == 0:
            continue

        # Select cells.
        selected_matrix = matrix[
            :,
            selected_positions,
        ]

        # Select genes belonging to this species.
        selected_gene_ids = gene_indices[species]

        missing_genes = [
            gene
            for gene in selected_gene_ids
            if gene not in gene_lookup
        ]

        if missing_genes:

            raise ValueError(
                f"{sample}/{species}: "
                f"{len(missing_genes)} mapped genes "
                "are absent from matrix"
            )

        selected_gene_positions = [
            gene_lookup[gene]
            for gene in selected_gene_ids
        ]

        selected_matrix = (
            selected_matrix[
                selected_gene_positions,
                :
            ].tocsr()
        )

        species_matrices[species].append(
            selected_matrix
        )

        # ----------------------------------------------------
        # Metadata
        # ----------------------------------------------------

        metadata = (
            validation_lookup
            .loc[selected_barcodes]
            .reset_index()
        )

        # sample is already present in the validation table.
        # Assigning it avoids inserting a duplicate column.
        metadata["sample"] = sample

        metadata["species"] = species

        metadata["species_label"] = (
            SPECIES[species]
        )

        metadata = metadata[
            [
                "sample",
                "barcode",
                "species",
                "species_label",
            ]
            + [
                column
                for column in metadata.columns
                if column not in {
                    "sample",
                    "barcode",
                    "species",
                    "species_label",
                }
            ]
        ]

        species_metadata[species].append(
            metadata
        )

        sample_counts[species] = (
            len(selected_barcodes)
        )

        print(
            f"{species}: "
            f"{selected_matrix.shape[0]} genes x "
            f"{selected_matrix.shape[1]} barcodes"
        )

    # --------------------------------------------------------
    # Sample summary
    # --------------------------------------------------------

    sample_summary.append({
        "sample": sample,
        "input_barcodes": len(barcodes),
        "sc288_dominant": sample_counts["sc288"],
        "sc5314_dominant": sample_counts["sc5314"],
        "mixed_excluded": sample_counts["mixed"],
    })


# ============================================================
# 7. EXPORT SPECIES-SPECIFIC DATASETS
# ============================================================

OUT.mkdir(
    parents=True,
    exist_ok=True,
)

for species in SPECIES:

    print("\n" + "=" * 72)
    print(f"Exporting {species}")
    print("=" * 72)

    if not species_matrices[species]:
        raise ValueError(
            f"No matrices available for {species}"
        )

    combined_matrix = hstack(
        species_matrices[species],
        format="csr",
    )

    combined_metadata = pd.concat(
        species_metadata[species],
        ignore_index=True,
    )

    genes = gene_indices[species]

    if combined_matrix.shape != (
        len(genes),
        len(combined_metadata),
    ):
        raise ValueError(
            f"{species}: final matrix dimensions "
            "do not match metadata"
        )

    if combined_metadata.duplicated(
        ["sample", "barcode"]
    ).any():
        raise ValueError(
            f"{species}: duplicate sample/barcode pairs"
        )

    folder = OUT / species

    folder.mkdir(
        parents=True,
        exist_ok=True,
    )

    mmwrite(
        folder / "counts.mtx",
        combined_matrix,
    )

    save_one_column(
        genes,
        folder / "genes.tsv",
    )

    save_one_column(
        combined_metadata["barcode"].tolist(),
        folder / "barcodes.tsv",
    )

    combined_metadata.to_csv(
        folder / "metadata.tsv",
        sep="\t",
        index=False,
    )

    print(
        "Matrix:",
        combined_matrix.shape,
    )

    print(
        "Total counts:",
        int(combined_matrix.sum()),
    )

    print(
        "Metadata:",
        combined_metadata.shape,
    )


# ============================================================
# 8. EXPORT MIXED BARCODE AUDIT
# ============================================================

mixed_df = pd.DataFrame(
    mixed_records
)

mixed_df.to_csv(
    OUT / "mixed_barcodes_excluded.tsv",
    sep="\t",
    index=False,
)

summary_df = pd.DataFrame(
    sample_summary
)

summary_df.to_csv(
    OUT / "sample_selection_summary.tsv",
    sep="\t",
    index=False,
)


# ============================================================
# 9. VALIDATION
# ============================================================

for _, row in summary_df.iterrows():

    sample = row["sample"]

    observed = {
        "sc288": int(row["sc288_dominant"]),
        "sc5314": int(row["sc5314_dominant"]),
        "mixed": int(row["mixed_excluded"]),
    }

    if observed != EXPECTED[sample]:

        raise ValueError(
            f"{sample}: unexpected species counts. "
            f"Expected {EXPECTED[sample]}, "
            f"observed {observed}"
        )


checks = {
    "sc288_total_2508": (
        int(summary_df["sc288_dominant"].sum())
        == 2508
    ),

    "sc5314_total_669": (
        int(summary_df["sc5314_dominant"].sum())
        == 669
    ),

    "mixed_total_37": (
        len(mixed_df) == 37
    ),

    "sc288_genes_6420": (
        len(gene_indices["sc288"]) == 6420
    ),

    "sc5314_genes_6524": (
        len(gene_indices["sc5314"]) == 6524
    ),

    "sc288_matrix_exported": (
        (OUT / "sc288" / "counts.mtx").exists()
    ),

    "sc5314_matrix_exported": (
        (OUT / "sc5314" / "counts.mtx").exists()
    ),

    "sc288_metadata_exported": (
        (OUT / "sc288" / "metadata.tsv").exists()
    ),

    "sc5314_metadata_exported": (
        (OUT / "sc5314" / "metadata.tsv").exists()
    ),
}


validation_lines = [
    "SCRIPT 124 — SPECIES-SPECIFIC MATRIX PREPARATION",
    "=" * 65,
    "",
    summary_df.to_string(index=False),
    "",
    "VALIDATION:",
]

for name, passed in checks.items():

    validation_lines.append(
        f"{name}: {'PASS' if passed else 'FAIL'}"
    )

all_passed = all(checks.values())

validation_lines.extend([
    "",
    f"OVERALL: {'PASS' if all_passed else 'FAIL'}",
])

(OUT / "script124_validation.txt").write_text(
    "\n".join(validation_lines) + "\n",
    encoding="utf-8",
)


# ============================================================
# 10. ANALYSIS SCOPE
# ============================================================

scope_text = """
PROJECT 3 — SPECIES-SPECIFIC EXPRESSION DATASETS

SC288:
Saccharomyces cerevisiae S288C-dominant barcodes.

SC5314:
Candida albicans SC5314-dominant barcodes.

Mixed barcodes:
Excluded from primary species-specific matrices.
Retained in mixed_barcodes_excluded.tsv.

Samples:
exp1s1, exp1s2, exp1s3.

Gene selection:
SC288: 6420 genes.
SC5314: 6524 genes.

Input matrices:
Filtered raw count matrices.

Normalization:
Not performed in this script.
Normalization will be performed separately in Seurat.

Important limitation:
exp3 is not included because the current barcode-level
species validation used by this script covers exp1 only.

exp2 is not included in these combined matrices.
Its 54 candidate barcodes remain a separate supplementary
dataset and require separate handling.
"""

(OUT / "analysis_scope.txt").write_text(
    scope_text.strip() + "\n",
    encoding="utf-8",
)


# ============================================================
# 11. FINISH
# ============================================================

print("\n" + "=" * 72)
print("SCRIPT 124 FINISHED")
print("=" * 72)

print(
    summary_df.to_string(index=False)
)

print(
    "\nMixed barcodes excluded:",
    len(mixed_df),
)

print(
    "\nOutput directory:",
    OUT,
)

print(
    "\nValidation:",
    "PASS" if all_passed else "FAIL",
)

if not all_passed:

    sys.exit(
        "Validation failed. "
        "Check script124_validation.txt."
    )
