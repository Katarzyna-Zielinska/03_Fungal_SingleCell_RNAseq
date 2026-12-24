
#!/usr/bin/env Rscript

# ============================================================
# SCRIPT 125
# Seurat: species-specific normalization and PCA
#
# Input:
#   results/GSE251966/species_specific_matrices_exp1/
#
# Species:
#   sc288  - Saccharomyces cerevisiae S288C
#   sc5314 - Candida albicans SC5314
#
# Analysis:
#   1. Import raw count matrices
#   2. Validate gene and barcode identifiers
#   3. Create Seurat objects
#   4. NormalizeData (LogNormalize)
#   5. FindVariableFeatures (VST)
#   6. ScaleData
#   7. RunPCA
#   8. Export embeddings, loadings and variance
#   9. Save plots and RDS objects
#
# PCA is performed separately for each species.
# No integration between species is performed.
# ============================================================

suppressPackageStartupMessages({
    library(Seurat)
    library(Matrix)
    library(ggplot2)
})

options(stringsAsFactors = FALSE)

set.seed(1234)


# ============================================================
# 1. PATHS AND PARAMETERS
# ============================================================

project_root <- getwd()

input_root <- file.path(
    project_root,
    "results/GSE251966/species_specific_matrices_exp1"
)

output_root <- file.path(
    project_root,
    "results/GSE251966/Seurat_PCA"
)

species_list <- c("sc288", "sc5314")

n_variable_features <- 2000
n_pcs <- 30
normalization_scale_factor <- 10000

dir.create(
    output_root,
    recursive = TRUE,
    showWarnings = FALSE
)

cat("\n")
cat("============================================================\n")
cat("SCRIPT 125: SEURAT NORMALIZATION AND PCA\n")
cat("============================================================\n")

cat("Seurat version:", as.character(packageVersion("Seurat")), "\n")
cat("R version:", R.version.string, "\n")


# ============================================================
# 2. HELPER FUNCTION: IMPORT DATA
# ============================================================

load_species_data <- function(species) {

    cat("\n------------------------------------------------------------\n")
    cat("Loading:", species, "\n")
    cat("------------------------------------------------------------\n")

    folder <- file.path(input_root, species)

    matrix_file <- file.path(folder, "counts.mtx")
    genes_file <- file.path(folder, "genes.tsv")
    barcodes_file <- file.path(folder, "barcodes.tsv")
    metadata_file <- file.path(folder, "metadata.tsv")

    required_files <- c(
        matrix_file,
        genes_file,
        barcodes_file,
        metadata_file
    )

    missing_files <- required_files[
        !file.exists(required_files)
    ]

    if (length(missing_files) > 0) {
        stop(
            "Missing input files:\n",
            paste(missing_files, collapse = "\n")
        )
    }

    counts <- Matrix::readMM(matrix_file)

    counts <- as(
        counts,
        "CsparseMatrix"
    )

    genes <- read.delim(
        genes_file,
        header = FALSE,
        stringsAsFactors = FALSE,
        check.names = FALSE
    )[[1]]

    barcodes <- read.delim(
        barcodes_file,
        header = FALSE,
        stringsAsFactors = FALSE,
        check.names = FALSE
    )[[1]]

    metadata <- read.delim(
        metadata_file,
        header = TRUE,
        stringsAsFactors = FALSE,
        check.names = FALSE
    )

    # --------------------------------------------------------
    # Validate dimensions
    # --------------------------------------------------------

    if (
        nrow(counts) != length(genes) ||
        ncol(counts) != length(barcodes)
    ) {
        stop(
            species,
            ": matrix dimensions do not match genes/barcodes"
        )
    }

    if (nrow(metadata) != length(barcodes)) {
        stop(
            species,
            ": metadata row count does not match barcode count"
        )
    }

    if (anyDuplicated(genes)) {
        stop(
            species,
            ": duplicated gene identifiers"
        )
    }

    if (anyDuplicated(barcodes)) {
        stop(
            species,
            ": duplicated barcode identifiers"
        )
    }

    if (!all(metadata$barcode == barcodes)) {
        stop(
            species,
            ": metadata barcode order differs from matrix"
        )
    }

    if (any(counts@x < 0)) {
        stop(
            species,
            ": negative count values detected"
        )
    }

    if (any(abs(counts@x - round(counts@x)) > 1e-8)) {
        stop(
            species,
            ": non-integer values detected in raw counts"
        )
    }

    # --------------------------------------------------------
    # Assign gene and cell identifiers
    # --------------------------------------------------------

    rownames(counts) <- genes

    # Barcode sequences may recur across samples.
    # Prefixing sample IDs guarantees unique cell names.

    cell_ids <- paste(
        metadata$sample,
        metadata$barcode,
        sep = "_"
    )

    if (anyDuplicated(cell_ids)) {
        stop(
            species,
            ": duplicated cell IDs after sample prefixing"
        )
    }

    colnames(counts) <- cell_ids
    rownames(metadata) <- cell_ids

    cat("Genes:", nrow(counts), "\n")
    cat("Cells:", ncol(counts), "\n")
    cat("Non-zero entries:", length(counts@x), "\n")
    cat("Total counts:", sum(counts), "\n")

    cat("\nCells per sample:\n")
    print(table(metadata$sample))

    list(
        counts = counts,
        metadata = metadata
    )
}


# ============================================================
# 3. HELPER FUNCTION: SEURAT ANALYSIS
# ============================================================

run_species_analysis <- function(species) {

    cat("\n")
    cat("============================================================\n")
    cat("SPECIES ANALYSIS:", species, "\n")
    cat("============================================================\n")

    data <- load_species_data(species)

    counts <- data$counts
    metadata <- data$metadata

    species_output <- file.path(
        output_root,
        species
    )

    plot_output <- file.path(
        species_output,
        "plots"
    )

    table_output <- file.path(
        species_output,
        "tables"
    )

    dir.create(
        plot_output,
        recursive = TRUE,
        showWarnings = FALSE
    )

    dir.create(
        table_output,
        recursive = TRUE,
        showWarnings = FALSE
    )

    # --------------------------------------------------------
    # Create Seurat object
    # --------------------------------------------------------

    cat("\nCreating Seurat object...\n")

    object <- CreateSeuratObject(
        counts = counts,
        assay = "RNA",
        project = species,
        meta.data = metadata,
        min.cells = 0,
        min.features = 0
    )

    DefaultAssay(object) <- "RNA"

    # --------------------------------------------------------
    # Normalize data
    # --------------------------------------------------------

    cat("\nRunning NormalizeData...\n")

    object <- NormalizeData(
        object,
        normalization.method = "LogNormalize",
        scale.factor = normalization_scale_factor,
        verbose = TRUE
    )

    # --------------------------------------------------------
    # Identify variable features
    # --------------------------------------------------------

    cat("\nRunning FindVariableFeatures...\n")

    variable_feature_count <- min(
        n_variable_features,
        nrow(object) - 1
    )

    object <- FindVariableFeatures(
        object,
        selection.method = "vst",
        nfeatures = variable_feature_count,
        verbose = TRUE
    )

    variable_genes <- VariableFeatures(object)

    write.table(
        data.frame(
            gene_id = variable_genes,
            rank = seq_along(variable_genes)
        ),
        file = file.path(
            table_output,
            "highly_variable_genes.tsv"
        ),
        sep = "\t",
        quote = FALSE,
        row.names = FALSE
    )

    cat(
        "Variable genes:",
        length(variable_genes),
        "\n"
    )

    # --------------------------------------------------------
    # Scale data
    # --------------------------------------------------------

    cat("\nRunning ScaleData...\n")

    object <- ScaleData(
        object,
        features = variable_genes,
        verbose = TRUE
    )

    # --------------------------------------------------------
    # PCA
    # --------------------------------------------------------

    cat("\nRunning PCA...\n")

    pcs_to_compute <- min(
        n_pcs,
        ncol(object) - 1,
        length(variable_genes) - 1
    )

    if (pcs_to_compute < 2) {
        stop(
            species,
            ": insufficient dimensions for PCA"
        )
    }

    object <- RunPCA(
        object,
        features = variable_genes,
        npcs = pcs_to_compute,
        reduction.name = "pca",
        verbose = TRUE
    )

    # --------------------------------------------------------
    # PCA variance
    # --------------------------------------------------------

    pca_stdev <- Stdev(
        object[["pca"]]
    )

    variance <- pca_stdev^2

    variance_fraction <- (
        variance / sum(variance)
    )

    cumulative_variance <- cumsum(
        variance_fraction
    )

    variance_table <- data.frame(
        PC = paste0(
            "PC",
            seq_along(pca_stdev)
        ),
        standard_deviation = pca_stdev,
        eigenvalue = variance,
        variance_fraction_among_computed_PCs =
            variance_fraction,
        cumulative_variance_fraction =
            cumulative_variance
    )

    write.table(
        variance_table,
        file = file.path(
            table_output,
            "PCA_variance.tsv"
        ),
        sep = "\t",
        quote = FALSE,
        row.names = FALSE
    )

    # --------------------------------------------------------
    # PCA embeddings
    # --------------------------------------------------------

    embeddings <- Embeddings(
        object,
        reduction = "pca"
    )

    embedding_table <- data.frame(
        cell_id = rownames(embeddings),
        sample = object$sample,
        barcode = object$barcode,
        embeddings,
        check.names = FALSE
    )

    write.table(
        embedding_table,
        file = file.path(
            table_output,
            "PCA_cell_embeddings.tsv"
        ),
        sep = "\t",
        quote = FALSE,
        row.names = FALSE
    )

    # --------------------------------------------------------
    # PCA loadings
    # --------------------------------------------------------

    loadings <- Loadings(
        object[["pca"]]
    )

    loading_table <- data.frame(
        gene_id = rownames(loadings),
        loadings,
        check.names = FALSE
    )

    write.table(
        loading_table,
        file = file.path(
            table_output,
            "PCA_gene_loadings.tsv"
        ),
        sep = "\t",
        quote = FALSE,
        row.names = FALSE
    )

    # --------------------------------------------------------
    # PCA plot by sample
    # --------------------------------------------------------

    pca_plot <- DimPlot(
        object,
        reduction = "pca",
        group.by = "sample"
    ) +
        ggtitle(
            paste(
                species,
                "- PCA by sample"
            )
        ) +
        theme_classic()

    ggsave(
        filename = file.path(
            plot_output,
            "PCA_by_sample.png"
        ),
        plot = pca_plot,
        width = 9,
        height = 7,
        dpi = 300
    )

    # --------------------------------------------------------
    # Elbow plot
    # --------------------------------------------------------

    elbow_plot <- ElbowPlot(
        object,
        reduction = "pca",
        ndims = pcs_to_compute
    ) +
        ggtitle(
            paste(
                species,
                "- PCA elbow plot"
            )
        ) +
        theme_classic()

    ggsave(
        filename = file.path(
            plot_output,
            "PCA_elbow_plot.png"
        ),
        plot = elbow_plot,
        width = 8,
        height = 6,
        dpi = 300
    )

    # --------------------------------------------------------
    # PCA gene loadings visualization
    # --------------------------------------------------------

    loading_plot <- VizDimLoadings(
        object,
        reduction = "pca",
        dims = 1:2,
        nfeatures = 15
    )

    ggsave(
        filename = file.path(
            plot_output,
            "PCA_gene_loadings_PC1_PC2.png"
        ),
        plot = loading_plot,
        width = 10,
        height = 8,
        dpi = 300
    )

    # --------------------------------------------------------
    # Save Seurat object
    # --------------------------------------------------------

    saveRDS(
        object,
        file = file.path(
            species_output,
            paste0(
                species,
                "_Seurat_PCA.rds"
            )
        ),
        compress = TRUE
    )

    # --------------------------------------------------------
    # Summary
    # --------------------------------------------------------

    summary_table <- data.frame(
        species = species,
        cells = ncol(object),
        genes = nrow(object),
        variable_genes = length(variable_genes),
        principal_components = pcs_to_compute,
        samples = length(unique(object$sample)),
        total_raw_counts = sum(counts),
        first_PC_variance_fraction =
            variance_fraction[1],
        first_5_PC_cumulative_variance =
            cumulative_variance[
                min(5, length(cumulative_variance))
            ],
        first_10_PC_cumulative_variance =
            cumulative_variance[
                min(10, length(cumulative_variance))
            ]
    )

    write.table(
        summary_table,
        file = file.path(
            table_output,
            "PCA_analysis_summary.tsv"
        ),
        sep = "\t",
        quote = FALSE,
        row.names = FALSE
    )

    cat("\nAnalysis summary:\n")
    print(summary_table)

    cat("\nCells per sample:\n")
    print(table(object$sample))

    cat("\nFirst 10 PCs:\n")
    print(
        head(
            variance_table,
            10
        )
    )

    cat(
        "\nCompleted:",
        species,
        "\n"
    )

    object
}


# ============================================================
# 4. RUN BOTH SPECIES
# ============================================================

seurat_objects <- list()

for (species in species_list) {

    seurat_objects[[species]] <- (
        run_species_analysis(species)
    )
}


# ============================================================
# 5. SAVE COMBINED SUMMARY
# ============================================================

summary_files <- lapply(
    species_list,
    function(species) {

        path <- file.path(
            output_root,
            species,
            "tables",
            "PCA_analysis_summary.tsv"
        )

        read.delim(
            path,
            stringsAsFactors = FALSE
        )
    }
)

combined_summary <- do.call(
    rbind,
    summary_files
)

write.table(
    combined_summary,
    file = file.path(
        output_root,
        "combined_species_PCA_summary.tsv"
    ),
    sep = "\t",
    quote = FALSE,
    row.names = FALSE
)


# ============================================================
# 6. FINAL VALIDATION
# ============================================================

validation <- data.frame(
    species = species_list,
    object_created = sapply(
        seurat_objects,
        function(x) inherits(x, "Seurat")
    ),
    PCA_present = sapply(
        seurat_objects,
        function(x) "pca" %in% Reductions(x)
    ),
    cells = sapply(
        seurat_objects,
        ncol
    ),
    genes = sapply(
        seurat_objects,
        nrow
    ),
    variable_genes = sapply(
        seurat_objects,
        function(x) length(VariableFeatures(x))
    )
)

validation$passed <- (
    validation$object_created &
    validation$PCA_present &
    validation$cells > 0 &
    validation$genes > 0 &
    validation$variable_genes > 0
)

write.table(
    validation,
    file = file.path(
        output_root,
        "script125_validation.tsv"
    ),
    sep = "\t",
    quote = FALSE,
    row.names = FALSE
)

cat("\n")
cat("============================================================\n")
cat("SCRIPT 125 FINISHED\n")
cat("============================================================\n")

print(validation)

if (!all(validation$passed)) {
    stop(
        "Script 125 validation failed."
    )
}

cat("\nOverall validation: PASS\n")
cat("Output directory:", output_root, "\n")
