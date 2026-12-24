# Fungal Single-Cell RNA-seq Analysis

<!-- Technology badges -->
<p align="left">
  <img src="https://img.shields.io/badge/Python-3.11-3776AB?logo=python&logoColor=white" alt="Python 3.11" />
  <img src="https://img.shields.io/badge/R-276DC3?logo=r&logoColor=white" alt="R" />
  <img src="https://img.shields.io/badge/Linux-Bash-FCC624?logo=linux&logoColor=black" alt="Linux and Bash" />
  <img src="https://img.shields.io/badge/Seurat-single--cell-4B8BBE" alt="Seurat" />
  <img src="https://img.shields.io/badge/NumPy-2.4.6-013243?logo=numpy&logoColor=white" alt="NumPy" />
  <img src="https://img.shields.io/badge/pandas-2.3.3-150458?logo=pandas&logoColor=white" alt="pandas" />
  <img src="https://img.shields.io/badge/SciPy-1.17.1-8CAAE6?logo=scipy&logoColor=white" alt="SciPy" />
  <img src="https://img.shields.io/badge/GEO-GSE251966-2E8B57" alt="GEO GSE251966" />
</p>

## Portfolio 2 · Project 03 --- `03_Fungal_SingleCell_RNAseq`

> **Focus:** species-aware quality control, validation of fungal
> single-cell count matrices, barcode selection, dimensionality
> reduction, clustering and exploratory characterization of
> transcriptionally distinct populations.

## 1. Project overview

This repository contains the single-cell RNA-seq component of Portfolio
2. The broader five-project portfolio covers fungal NGS, bulk
transcriptomics, single-cell analysis, Machine Learning and Deep
Learning. Its *Candida auris* workstream investigates aspects of the
molecular response to antifungal exposure. Project 03 develops the single-cell analysis layer: it
examines variation between individual barcodes/cells, validates species
assignments and evaluates how quality-control decisions affect
downstream analyses.

The main dataset documented here is **GSE251966**, a fungal SPLiT-seq
dataset with transcriptomic signal assigned to:

-   `sc288` --- *Saccharomyces cerevisiae*
-   `sc5314` --- *Candida albicans*

**Important scope distinction:** GSE251966 is a yeast/fungal single-cell
dataset, not a single-cell dataset of *Candida auris*. Its results are
not direct evidence of *C. auris* antifungal resistance. It is a
separate fungal single-cell analysis and methodological workstream.
Results from these organisms and datasets must not be merged as if they
came from the same experiment. The *C. auris* resistance question is
addressed by the relevant bulk-transcriptomic and later
the dedicated Machine Learning and Deep Learning projects planned as
Projects 04 and 05 in the revised five-project portfolio.

The goal is to create an auditable chain from source matrices and
metadata to validated barcode sets, species-specific expression
matrices, embeddings, clusters and marker-level interpretation.

## 2. Research questions

1.  Are the available expression matrices consistent with their feature,
    barcode and species metadata?
2.  How much do ribosomal/rDNA-associated features influence apparent
    species-level expression?
3.  What proportion of selected barcodes shows evidence of
    transcriptomic signal from both species?
4.  Which experiment 2 barcodes are sufficiently supported to remain
    candidates, and which require manual review?
5.  How do species-specific profiles behave under PCA, UMAP and
    graph-based clustering?
6.  Which genes distinguish transcriptional clusters, and how consistent
    are the signals between samples?

These are primarily data-quality, species-validation and exploratory
single-cell questions. A mixed-species barcode is a candidate for
further investigation, not automatically a biological doublet.

## 3. Dataset and source data

### 3.1 GSE251966

The project uses public GEO dataset **GSE251966** (Brettner et al.;
fungal SPLiT-seq). Analyses use gene-level count matrices and
accompanying feature, barcode and species-annotation files.

For the three analysed experiment 1 samples, the GeneFull matrices
contain:

-   **12,944 features** (6,420 assigned to `sc288`; 6,524 to `sc5314`);
-   **884,736 barcode columns** per matrix;
-   author-provided filtered-barcode lists used to identify selected
    barcodes.

Selected barcode counts:

  Sample        Selected barcodes
  ----------- -------------------
  `exp1s1`                    645
  `exp1s2`                  1,034
  `exp1s3`                  1,535
  **Total**             **3,214**

An extensive audit was also performed for experiment 2 (`exp2s1`,
`exp2s2`). It is treated separately because species composition and
barcode quality require additional review.

### 3.2 Source matrices

Two matrix representations were compared:

-   `matrix.mtx`
-   `UniqueAndMult-Uniform.mtx`

The comparison was performed at barcode level and repeated after
excluding an independently defined rDNA/rRNA-associated feature mask.
This was necessary because the two representations can yield materially
different species classifications, especially when ribosomal features
dominate counts.

### 3.3 Data provenance

This repository analyses the supplied count matrices and metadata. It
does not claim that the original sequencing alignment was newly
generated by a fresh STARsolo run here. STARsolo belongs to the upstream
data-generation context; the current work focuses on validating,
auditing and analysing the available matrices.

Raw source data and large intermediate matrices should remain outside
GitHub. The repository should publish scripts, metadata, compact
summaries, documentation and selected figures.

## 4. Analysis workflow

The diagram summarizes the implemented analysis streams. It does not
imply that every branch has been completed to the same level.

```mermaid
flowchart TD
    A["GSE251966 fungal SPLiT-seq"] --> B["Source matrices + metadata"]
    B --> C["Matrix / feature / barcode audit"]
    C --> D["Species mapping validation"]
    D --> E["rDNA/rRNA feature audit"]
    E --> F["Experiment 1: exp1s1–exp1s3"]
    E --> G["Experiment 2: exp2s1–exp2s2"]
    F --> H["3,214 author-filtered barcodes"]
    H --> I["Species-mixing analysis"]
    H --> J["Species-specific matrices"]
    J --> K["HVG / normalization"]
    K --> L["PCA"]
    L --> M["UMAP + clustering"]
    M --> N["Cluster markers / annotation"]
    G --> O["Candidate barcode audit"]
    O --> P["Quality + minor-species signal review"]
    P --> Q["54 candidates pending final review"]
    N --> R["Downstream single-cell inputs"]
    Q --> R
```

### 4.1 Source-data and matrix validation

The first stage checks that matrix dimensions agree with feature and
barcode metadata, barcode identifiers are unique, and feature
annotations align with the gene-to-species mapping. Integer-valued
counts are checked where expected.

The two matrix representations are compared using consistent barcode
identifiers. This avoids basing species-level conclusions on an
unvalidated feature order or barcode mapping.

### 4.2 Species annotation and rDNA/rRNA audit

Features are assigned to `sc288` or `sc5314` using the available species
mapping. An independently defined mask identifies 22
ribosomal/rDNA-associated features using RDN-, ITS- and ETS-related
feature-name patterns.

This is an operational mask reconstructed from feature names. It is
**not claimed to be an exact reproduction** of the original authors'
`ribosomes.csv` procedure.

The audit showed that rDNA/rRNA-associated features contributed a very
large share of filtered counts in the three experiment 1 samples
(approximately **93.46%, 91.60% and 91.76%**, respectively, in the
earlier count audit). Species classification was therefore examined both
before and after excluding the 22 masked features.

### 4.3 Experiment 1: species-mixing analysis

The experiment 1 analysis includes `exp1s1`, `exp1s2` and `exp1s3`
(3,214 author-filtered barcodes). Species-level counts were calculated
after applying the rDNA/rRNA mask, and relative species contributions
were used to classify possible mixed-species signal.

Operational definitions tested:

-   both species contribute at least 10% of species-assigned counts;
-   both species contribute at least 15%;
-   both species contribute at least 20%;
-   a restrictive `robust_mixed` criterion: both fractions between 15%
    and 85%, at least 20 UMI counts per species and at least 10 detected
    genes per species.

These thresholds are analysis definitions, not universal biological
standards.

  Criterion                  Candidate mixed barcodes   Share of 3,214
  ------------------------ -------------------------- ----------------
  Both species ≥10%                               226            7.03%
  Both species ≥15%                                69            2.15%
  Both species ≥20%                                37            1.15%
  Robust mixed criterion                           65            2.02%

The change from 7.03% at the 10% threshold to 1.15% at the 20% threshold
demonstrates threshold sensitivity. The 65 robust candidates are
retained as candidates for interpretation, not labelled as confirmed
doublets.

### 4.4 Matrix-representation comparison

After rDNA/rRNA exclusion, the reported classification agreement between
`matrix.mtx` and `UniqueAndMult-Uniform.mtx` was:

  Sample           Agreement
  ---------- ---------------
  `exp1s1`         583 / 645
  `exp1s2`       970 / 1,034
  `exp1s3`     1,437 / 1,535

This demonstrates that matrix-generation and multimapping policies can
affect species classification. The matrix type must be recorded with
each result.

### 4.5 Species-specific expression, PCA and UMAP

Species-specific matrices were prepared for experiment 1. PCA was
performed separately for the two species, using 2,000 highly variable
genes and 30 principal components in the documented analysis.

  Species                       Cells/barcodes   Features
  --------------------------- ---------------- ----------
  `sc288` (*S. cerevisiae*)              2,508      6,420
  `sc5314` (*C. albicans*)                 669      6,524

UMAP coordinates and visual summaries were generated. Recorded outputs
include:

-   `results/GSE251966/UMAP_exp1/sc288/umap_coordinates.tsv`
-   `results/GSE251966/UMAP_exp1/sc5314/umap_coordinates.tsv`
-   `results/GSE251966/UMAP_exp1/umap_by_sample.png`

UMAP is used to inspect transcriptional structure and sample-associated
patterns. It is a two-dimensional visualization of a high-dimensional
representation; distances and apparent separation in the plot are not
direct measurements of biological distance.

### 4.6 Clustering and sample composition

Leiden clustering was evaluated across resolutions 0.2, 0.4, 0.6, 0.8
and 1.0.

At resolution 0.6, the documented analysis produced:

-   6 clusters for `sc288`;
-   3 clusters for `sc5314`.

Cluster composition was strongly associated with sample identity in the
reported tests:

-   `sc288`: χ² p = 1.79945 × 10⁻⁸⁰;
-   `sc5314`: χ² p = 1.97957 × 10⁻²⁸.

This is an important interpretation constraint. Cluster proportions may
reflect biological heterogeneity, technical/sample effects, or both.
Cluster labels should not be treated as validated cell states without
additional biological evidence and checks for sample confounding.

### 4.7 Experiment 2: candidate barcode audit

Experiment 2 (`exp2s1`, `exp2s2`) required a separate species-aware
audit. The integrated decision matrix contained 54 candidate barcodes:

  Sample        Candidates
  ----------- ------------
  `exp2s1`              23
  `exp2s2`              31
  **Total**         **54**

The candidates were classified by the proportion of `sc5314` signal:

  `sc5314` fraction     Candidates
  ------------------- ------------
  ≥90%                          25
  85--90%                       21
  80--85%                        8
  Below 80%                      0

All 54 candidates had detectable signal from both species under the
tested definition. This warrants review; it does not prove that all 54
are biological doublets.

A separate audit examined residual `sc288` signal after excluding two
selected genes (`YLR154C-G` and `YLR154W-C`) from the analytical copy:

  Measure                              `exp2s1`   `exp2s2`
  ---------------------------------- ---------- ----------
  Candidate barcodes                         23         31
  Remaining `sc288` counts                  150        271
  Unique remaining `sc288` genes             76        141
  Mean remaining genes per barcode         5.39       7.29
  Barcodes with ≥3 remaining genes           18         28
  Barcodes with ≥5 remaining genes           12         19

Candidate review tiers:

  Review tier                     `exp2s1`   `exp2s2`   Total
  ----------------------------- ---------- ---------- -------
  A --- lower review priority           13         11      24
  B --- manual review                    7          9      16
  C --- high-priority review             3         11      14

The integrated decision matrix marks all 54 as
`RETAIN_PENDING_FINAL_REVIEW`; there were no automatic exclusions in
that matrix. These are **not a final validated cell set**. They are a
structured candidate set awaiting a final technical/biological decision.

### 4.8 Additional experiment 2 analyses

The project structure and scripts also include experiment 2 work on:

-   species-specific gene detection and expression profiles;
-   gene-level comparisons between `exp2s1` and `exp2s2`;
-   replicate detection correlation;
-   functional annotation;
-   candidate-tier quality comparisons;
-   species-specific matrix preparation;
-   Seurat-related PCA/UMAP analysis.

These analyses are represented by result directories including
`exp2_expression_analysis`, `exp2_functional_annotation`,
`exp2_replicate_correlation`, `exp2_replicate_gene_analysis`,
`exp2_Seurat_analysis` and `exp2_species_specific_matrices`.

The README does not claim that all experiment 2 candidates have
completed final cell-state annotation: the candidate-selection output
explicitly remains pending final review.

## 5. Tools and computational environment

The project combines R-based single-cell analysis with Python-based
matrix auditing and validation.

**R** - Seurat / SeuratObject --- single-cell objects, normalization,
dimensionality reduction, clustering and marker analysis; - Matrix ---
sparse matrix operations; - ggplot2 and related plotting tools ---
visualization.

**Python** - pandas 2.3.3; - NumPy 2.4.6; - SciPy 1.17.1; - Python
3.11.x environments were used in the project (including `p3_scrna`); -
scripts for Matrix Market import, species annotation checks,
barcode-level QC, matrix comparison, validation and tabular summaries.

The GSE251966 source data are associated with STARsolo-generated
GeneFull matrices. This repository's documented work focuses on analysis
of those matrices and does not claim to rerun the original sequencing
alignment from FASTQ.

## 6. Selected scripts and reproducible outputs

The `scripts/` directory contains Python and R code for data validation,
species-aware QC, matrix preparation, experiment-specific audits and
downstream analysis. Scripts are numbered and named by analysis stage.
Keep the complete working set locally; publish the scripts needed to
reproduce the documented results.

Examples of documented scripts:

  -----------------------------------------------------------------------------------------------
  Script                                                      Purpose
  ----------------------------------------------------------- -----------------------------------
  `scripts/20_validate_GSE251966_species_mixing.py`           Species-mixing validation in
                                                              experiment 1

  `scripts/22_compare_GSE251966_matrices.py`                  Comparison of `matrix.mtx` and
                                                              `UniqueAndMult-Uniform.mtx`

  `scripts/57_compare_author_filtered_barcodes.py`            Author-filtered barcode comparison
                                                              with barcode-level metrics

  `scripts/59_calculate_non_rRNA_barcode_QC.py`               Barcode QC after excluding
                                                              rRNA-associated features

  `scripts/115_exp2_integrated_final_qc_decision_matrix.py`   Integrated experiment 2 candidate
                                                              QC decision matrix

  `scripts/116_exp2_candidate_tier_classification.py`         Candidate review-tier
                                                              classification

  `scripts/117_exp2_tier_quality_comparison.py`               Quality comparison across candidate
                                                              tiers
  -----------------------------------------------------------------------------------------------

Key machine-readable outputs:

-   `results/GSE251966/species_mixing_summary.tsv`
-   `results/GSE251966/matrix_comparison_summary.tsv`
-   `results/GSE251966/matrix_comparison_per_barcode.tsv`
-   `results/GSE251966/exp2_species_QC/gene_level_audit/script115_integrated_final_qc/exp2_final_qc_decision_matrix.tsv`
-   `results/GSE251966/exp2_species_QC/gene_level_audit/script115_integrated_final_qc/exp2_final_qc_sample_summary.tsv`
-   `results/GSE251966/exp2_species_QC/gene_level_audit/script116_candidate_tier_classification/exp2_candidate_tier_classification.tsv`
-   `results/GSE251966/exp2_species_QC/gene_level_audit/script117_tier_quality_comparison/exp2_tier_quality_by_sample.tsv`

All paths are relative to the project root.

## 7. Figures and visual outputs

### Experiment 1 --- UMAP by sample

![Experiment 1 UMAP by
sample](results/GSE251966/UMAP_exp1/umap_by_sample.png)

This plot is used to inspect how barcodes from the analysed samples
distribute in the UMAP embedding. Sample-associated structure should be
evaluated alongside cluster-composition tests and other QC evidence.

The project also contains PCA, UMAP, QC, marker and
functional-annotation result directories. Add final PNG/PDF exports from
those directories and link them here using their exact filenames. Do not
create links to plots that have not been exported or verified.

## 8. Interpretation and limitations

1.  **Dataset identity:** GSE251966 contains fungal SPLiT-seq data with
    *S. cerevisiae* and *C. albicans* species assignments. It is not a
    *C. auris* resistance dataset.
2.  **Mixed signal is not proof of doublets:** a barcode with
    transcripts from both species may reflect barcode collision, ambient
    RNA, contamination, mapping ambiguity or another source. Current
    evidence does not prove a biological doublet.
3.  **rDNA/rRNA dominance:** ribosomal/rDNA-associated features can
    materially affect apparent species fractions. Both masked and
    unmasked analyses should be documented.
4.  **Mask definition:** the 22-feature mask was independently
    reconstructed from feature names; it is not an exact reproduction of
    the authors' original ribosomal-feature filtering.
5.  **Matrix policy matters:** `matrix.mtx` and
    `UniqueAndMult-Uniform.mtx` do not always yield the same species
    classification.
6.  **Threshold dependence:** the estimated proportion of mixed barcodes
    changes with the chosen species-fraction threshold.
7.  **Sample effects:** the strong association between cluster
    composition and sample identity requires caution when assigning
    biological meaning to clusters.
8.  **Experiment 2 status:** the 54 candidates are pending final review,
    not a final validated cell set.
9.  **Scope of inference:** findings from selected samples should not be
    generalized to all GSE251966 samples or to other fungal species.

## 9. Relationship to the wider Portfolio 2

Portfolio 2 has been consolidated into **five complementary projects**.
The former bulk-to-single-cell integration project has been removed from
the portfolio plan. Machine Learning and Deep Learning remain as
dedicated projects, rather than being dropped.

1. **Project 1 --- Fungal NGS Pipeline:** raw sequencing reads,
   preprocessing, alignment and BAM quality control.
2. **Project 2 --- Fungal Bulk RNA-seq Transcriptomics:** gene-level
   expression, differential expression, pathway analysis and
   alternative splicing.
3. **Project 3 --- Fungal Single-cell RNA-seq:** species-aware matrix
   analysis, QC, dimensionality reduction and cluster characterization.
4. **Project 4 --- Fungal Machine Learning:** predictive modelling,
   model comparison, robust validation and interpretable feature
   importance (for example, Random Forest, SVM, XGBoost/LightGBM and
   SHAP).
5. **Project 5 --- Fungal Deep Learning:** neural-network approaches
   such as autoencoders and variational autoencoders (VAE), with
   evaluation of learned representations and their biological
   interpretability.

The five-project structure is intended to provide a progression from
data processing and transcriptomic analysis to predictive modelling.
Projects 04 and 05 should use clearly defined biological questions,
appropriate sample-level validation and safeguards against data leakage.
The ML/DL projects are planned portfolio components; their methods and
results should only be described as completed after the analyses have
actually been run and evaluated.

**No bulk-to-single-cell integration project is included in the revised
scope.** In particular, the GSE251966 single-cell dataset contains
*Saccharomyces cerevisiae* and *Candida albicans*, whereas the *Candida
auris* workstream uses different data. These datasets must not be
presented as if they were matched modalities from the same biological
system or experiment. Any future cross-study comparison would require
an explicitly justified orthology-aware and study-aware design.

The role of Project 03 in the five-project portfolio is to provide a
carefully validated single-cell analysis example and demonstrate
competence in sparse-matrix handling, species-aware QC, dimensionality
reduction, clustering and cautious biological interpretation.

```mermaid
flowchart TD
    A["Project 01<br/>Fungal NGS Pipeline"] --> B["Processed sequencing data"]
    B --> C["Project 02<br/>Fungal Bulk RNA-seq"]
    D["Project 03<br/>Fungal Single-cell RNA-seq"] --> E["Validated single-cell features"]
    C --> F["Transcriptomic feature sets"]
    E --> F
    F --> G["Project 04<br/>Machine Learning"]
    G --> H["Model evaluation + interpretation"]
    H --> I["Project 05<br/>Deep Learning"]
    I --> J["Learned representations<br/>and exploratory prediction"]
```

Project 03 contributes single-cell methodology and carefully qualified
fungal single-cell observations. It should not be used to claim that the
yeast dataset itself establishes *C. auris* antifungal-resistance
mechanisms.

## 10. Repository structure

The GitHub repository is organized as follows (tree reflects the
directory structure visible in the repository):

```text
03_Fungal_SingleCell_RNAseq/
├── data/
│   ├── metadata/
│   ├── processed/
│   └── reference/
├── docs/
│   └── .gitkeep
├── notebooks/
│   ├── .gitkeep
│   ├── Features.stats
│   ├── Summary.csv
│   └── starsolo_bash.sh
├── results/
│   ├── GO_enrichment/
│   ├── GSE251966/
│   ├── ergosterol_expression/
│   ├── filtered/
│   ├── markers/
│   ├── pca/
│   ├── qc/
│   ├── qc_GSE251966/
│   ├── umap/
│   └── .gitkeep
├── scripts/
│   └── [analysis scripts]
└── README.md
```

The `data/` directory separates sample metadata, processed input
matrices and reference resources. The `results/` directory groups
outputs by analysis type, including GO enrichment, expression,
filtering, marker identification, dimensionality reduction and quality
control. The `scripts/` directory contains the Python and R code used
for the analyses.

Only the entries shown in the repository tree are listed explicitly
here; individual files inside collapsed folders may change as the
project is curated. Large raw datasets, bulky intermediate objects and
generated caches should generally remain outside GitHub. Compact
summary tables, selected figures and scripts needed to reproduce the
documented analyses are the preferred publication artifacts.

## 11. Reproducibility and GitHub publication

-   Retain scripts required to reproduce each published result.
-   Document the input matrix type and sample IDs for every analysis.
-   Preserve the feature-to-species mapping and exact rDNA/rRNA mask
    definition.
-   Publish compact TSV/CSV summaries and selected PNG/PDF figures.
-   Record software versions and environment specifications.
-   Keep raw FASTQ, very large Matrix Market files, large RDS objects
    and caches outside GitHub.
-   Use relative paths rather than machine-specific paths.
-   Distinguish completed analyses from exploratory or pending-review
    outputs.

A `.gitignore` should exclude raw sequencing data, large matrices, large
intermediate objects, temporary files, Python bytecode and local
environment directories, while allowing selected small result tables and
figures.

## 12. Current status

### Completed or documented

-   GSE251966 source-matrix and metadata checks;
-   feature-to-species mapping validation for the analysed experiment 1
    matrices;
-   comparison of `matrix.mtx` and `UniqueAndMult-Uniform.mtx`;
-   independent 22-feature rDNA/rRNA-associated audit;
-   experiment 1 barcode-level species-mixing analysis under multiple
    thresholds;
-   experiment 1 species-specific PCA and UMAP outputs;
-   experiment 1 clustering across multiple resolutions and
    cluster-composition analysis;
-   experiment 2 candidate barcode audit and integrated QC decision
    matrix;
-   experiment 2 candidate review tiers and additional minor-species
    signal audits;
-   experiment 2 expression, replicate-comparison and
    functional-annotation result streams are represented in the project
    structure.

### Pending / requiring explicit finalization

-   final manual review and disposition of the 54 experiment 2 candidate
    barcodes;
-   final confirmation of the experiment 2 cell set to carry forward;
-   consolidated final marker-gene interpretation and biological
    annotation across selected analyses;
-   final, verified export and curation of all figures intended for
    GitHub;
-   final documentation of exact software versions and a clean, portable
    execution environment;
-   no bulk-to-single-cell integration is planned in the revised
    five-project portfolio; the next portfolio projects are Machine
    Learning (Project 04) and Deep Learning (Project 05).

## 13. Conclusion

Project 03 establishes a substantial fungal single-cell analysis
workflow, emphasizing validation of source matrices and species
assignments before biological interpretation. Experiment 1 demonstrates
why matrix representation, ribosomal-feature handling and explicit
mixed-barcode thresholds matter. Experiment 2 adds a detailed
candidate-review framework rather than prematurely treating every
detected barcode as a validated cell.

The main strength of the project is its emphasis on auditability:
decisions are supported by scripts and machine-readable tables, and
uncertain barcodes remain flagged for review. The next step is to
finalize candidate-cell decisions, curate the figures and publish a
reproducible, appropriately scoped Project 03. In the revised Portfolio
2 structure, the subsequent projects are Machine Learning (Project 04)
and Deep Learning (Project 05); no separate bulk-to-single-cell
integration project is planned.

------------------------------------------------------------------------

## Data citation

Cite the original GSE251966 study and GEO/SRA records when publishing or
reusing the dataset. This README describes the computational work in
this repository; it does not replace the original study's methods or
data citation.
