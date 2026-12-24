#!/usr/bin/env Rscript

suppressPackageStartupMessages({
    library(Seurat)
    library(Matrix)
    library(ggplot2)
})

set.seed(1234)

ROOT <- getwd()

INPUT <- file.path(
    ROOT,
    "results/GSE251966/exp2_species_specific_matrices"
)

OUTPUT <- file.path(
    ROOT,
    "results/GSE251966/exp2_Seurat_analysis"
)

dir.create(OUTPUT, recursive = TRUE, showWarnings = FALSE)

VARIANTS <- c("primary_A", "extended_AB")

read_one_column <- function(path) {
    read.delim(
        path,
        header = FALSE,
        stringsAsFactors = FALSE,
        check.names = FALSE
    )[[1]]
}

load_exp2 <- function(variant) {

    message("\nLoading variant: ", variant)

    sample_data <- list()

    for (sample in c("exp2s1", "exp2s2")) {

        folder <- file.path(INPUT, variant, sample)

        counts <- Matrix::readMM(
            file.path(folder, "counts.mtx")
        )

        counts <- as(counts, "CsparseMatrix")

        genes <- read_one_column(
            file.path(folder, "genes.tsv")
        )

        barcodes <- read_one_column(
            file.path(folder, "barcodes.tsv")
        )

        metadata <- read.delim(
            file.path(folder, "metadata.tsv"),
            stringsAsFactors = FALSE,
            check.names = FALSE
        )

        stopifnot(
            nrow(counts) == length(genes),
            ncol(counts) == length(barcodes),
            nrow(metadata) == length(barcodes),
            identical(as.character(metadata$barcode),
                      as.character(barcodes)),
            !anyDuplicated(genes),
            !anyDuplicated(barcodes)
        )

        rownames(counts) <- genes

        cell_ids <- paste(sample, barcodes, sep = "_")
        colnames(counts) <- cell_ids

        rownames(metadata) <- cell_ids

        sample_data[[sample]] <- list(
            counts = counts,
            metadata = metadata
        )
    }

    all_genes <- sample_data[[1]]$counts |>
        rownames()

    if (!identical(
        all_genes,
        rownames(sample_data[[2]]$counts)
    )) {
        stop("Gene order differs between samples")
    }

    counts <- do.call(
        cbind,
        unname(lapply(sample_data, function(x) x$counts))
    )

    metadata <- do.call(
        rbind,
        unname(lapply(sample_data, function(x) x$metadata))
    )

    # Restore exact cell identifiers after combining metadata.
    rownames(metadata) <- colnames(counts)

    if (anyDuplicated(colnames(counts))) {
        stop("Duplicated cell identifiers")
    }

    if (!identical(
        colnames(counts),
        rownames(metadata)
    )) {
        stop("Metadata order does not match count matrix")
    }

    list(counts = counts, metadata = metadata)
}


run_analysis <- function(variant) {

    data <- load_exp2(variant)

    counts <- data$counts
    metadata <- data$metadata

    variant_output <- file.path(OUTPUT, variant)
    dir.create(
        variant_output,
        recursive = TRUE,
        showWarnings = FALSE
    )

    message("\nCells: ", ncol(counts))
    message("Genes: ", nrow(counts))
    message("Total counts: ", sum(counts))

    # Create Seurat object from raw counts
    obj <- CreateSeuratObject(
        counts = counts,
        meta.data = metadata,
        project = paste0("GSE251966_", variant),
        min.cells = 0,
        min.features = 0
    )

    # Add basic QC metrics
    obj$nCount_RNA <- Matrix::colSums(counts)
    obj$nFeature_RNA <- Matrix::colSums(counts > 0)

    obj$sample <- factor(
        obj$sample,
        levels = c("exp2s1", "exp2s2")
    )

    # Normalize raw counts
    obj <- NormalizeData(
        obj,
        normalization.method = "LogNormalize",
        scale.factor = 10000,
        verbose = FALSE
    )

    # Variable features
    obj <- FindVariableFeatures(
        obj,
        selection.method = "vst",
        nfeatures = min(2000, nrow(obj)),
        verbose = FALSE
    )

    variable_genes <- VariableFeatures(obj)

    write.table(
        data.frame(gene = variable_genes),
        file = file.path(variant_output, "variable_genes.tsv"),
        sep = "\t",
        quote = FALSE,
        row.names = FALSE
    )

    # Scaling
    obj <- ScaleData(
        obj,
        features = variable_genes,
        verbose = FALSE
    )

    # PCA
    max_pcs <- min(
        10,
        length(variable_genes) - 1,
        ncol(obj) - 1
    )

    if (max_pcs < 2) {
        stop("Too few cells or variable genes for PCA")
    }

    obj <- RunPCA(
        obj,
        features = variable_genes,
        npcs = max_pcs,
        verbose = FALSE
    )

    pca_embeddings <- Embeddings(obj, "pca")

    write.table(
        data.frame(
            cell = rownames(pca_embeddings),
            pca_embeddings,
            check.names = FALSE
        ),
        file = file.path(variant_output, "PCA_embeddings.tsv"),
        sep = "\t",
        quote = FALSE,
        row.names = FALSE
    )

    pca_variance <- Stdev(obj, "pca")^2
    pca_percent <- 100 * pca_variance / sum(pca_variance)

    write.table(
        data.frame(
            PC = seq_along(pca_percent),
            variance = pca_variance,
            variance_percent = pca_percent
        ),
        file = file.path(variant_output, "PCA_variance.tsv"),
        sep = "\t",
        quote = FALSE,
        row.names = FALSE
    )

    p_pca <- DimPlot(
        obj,
        reduction = "pca",
        group.by = "sample"
    ) +
        ggtitle(paste("PCA:", variant))

    ggsave(
        file.path(variant_output, "PCA_by_sample.png"),
        p_pca,
        width = 7,
        height = 5,
        dpi = 300
    )

    # UMAP and clustering are exploratory for this small dataset.
    # Use at most 5 PCs and a conservative neighborhood size.
    dims_use <- seq_len(min(5, max_pcs))

    if (ncol(obj) >= 5) {

        obj <- FindNeighbors(
            obj,
            reduction = "pca",
            dims = dims_use,
            k.param = min(5, ncol(obj) - 1),
            verbose = FALSE
        )

        obj <- FindClusters(
            obj,
            resolution = 0.2,
            algorithm = 1,
            verbose = FALSE
        )

        obj <- RunUMAP(
            obj,
            reduction = "pca",
            dims = dims_use,
            n.neighbors = min(5, ncol(obj) - 1),
            min.dist = 0.5,
            verbose = FALSE
        )

        p_umap_sample <- DimPlot(
            obj,
            reduction = "umap",
            group.by = "sample"
        ) +
            ggtitle(paste("UMAP by sample:", variant))

        p_umap_cluster <- DimPlot(
            obj,
            reduction = "umap",
            group.by = "seurat_clusters",
            label = TRUE
        ) +
            ggtitle(paste("Exploratory clusters:", variant))

        ggsave(
            file.path(variant_output, "UMAP_by_sample.png"),
            p_umap_sample,
            width = 7,
            height = 5,
            dpi = 300
        )

        ggsave(
            file.path(variant_output, "UMAP_clusters.png"),
            p_umap_cluster,
            width = 7,
            height = 5,
            dpi = 300
        )

        cluster_table <- as.data.frame(
            table(
                sample = obj$sample,
                cluster = Idents(obj)
            )
        )

        write.table(
            cluster_table,
            file = file.path(
                variant_output,
                "cluster_by_sample.tsv"
            ),
            sep = "\t",
            quote = FALSE,
            row.names = FALSE
        )
    }

    # Export metadata and QC
    write.table(
        obj[[]],
        file = file.path(variant_output, "cell_metadata_QC.tsv"),
        sep = "\t",
        quote = FALSE,
        row.names = TRUE
    )

    saveRDS(
        obj,
        file = file.path(variant_output, "seurat_object.rds")
    )

    message("\nCompleted: ", variant)
}


for (variant in VARIANTS) {
    run_analysis(variant)
}

writeLines(
    c(
        "EXP2 Seurat analysis completed.",
        "Primary analysis: Tier A.",
        "Sensitivity analysis: Tier A+B.",
        "PCA, UMAP and clustering are exploratory.",
        "Small cell numbers limit biological interpretation."
    ),
    file.path(OUTPUT, "analysis_README.txt")
)

message("\nALL ANALYSES COMPLETED.")
message("Output directory: ", OUTPUT)

cat("\n===== WARNINGS REPORT =====\n")
print(warnings())

