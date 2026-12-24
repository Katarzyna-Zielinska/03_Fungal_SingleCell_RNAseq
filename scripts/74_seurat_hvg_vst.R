#!/usr/bin/env Rscript

suppressPackageStartupMessages({
    library(Seurat)
    library(SeuratObject)
    library(Matrix)
})

RESULTS <- "results/GSE251966"

RAW <- file.path(
    RESULTS,
    "analysis_matrices_filtered",
    "A_common_sc288"
)

NORMALIZED <- file.path(
    RESULTS,
    "normalized_matrices_v2",
    "A_common_sc288"
)

OUTPUT <- file.path(
    RESULTS,
    "HVG_Seurat"
)

SAMPLES <- c(
    "exp1s1", "exp1s2", "exp1s3",
    "exp3s1", "exp3s2"
)

N_HVG <- 2000

dir.create(
    OUTPUT,
    recursive = TRUE,
    showWarnings = FALSE
)

all_hvg <- list()

for (sample in SAMPLES) {

    cat("\nProcessing:", sample, "\n")

    raw_dir <- file.path(RAW, sample)
    norm_dir <- file.path(NORMALIZED, sample)

    counts <- readMM(
        file.path(raw_dir, "counts.mtx")
    )

    normalized <- readMM(
        file.path(norm_dir, "log1p_cp10k.mtx")
    )

    genes <- read.delim(
        file.path(raw_dir, "genes.tsv"),
        stringsAsFactors = FALSE
    )$gene_id

    barcodes <- read.delim(
        file.path(raw_dir, "barcodes.tsv"),
        header = FALSE,
        stringsAsFactors = FALSE
    )[[1]]

    if (!identical(dim(counts), dim(normalized))) {
        stop(sample, ": matrix dimensions differ")
    }

    if (nrow(counts) != length(genes)) {
        stop(sample, ": gene dimension mismatch")
    }

    if (ncol(counts) != length(barcodes)) {
        stop(sample, ": barcode dimension mismatch")
    }

    if (anyDuplicated(genes) || anyDuplicated(barcodes)) {
        stop(sample, ": duplicated identifiers")
    }

    dimnames(counts) <- list(genes, barcodes)
    dimnames(normalized) <- list(genes, barcodes)

    counts <- as(counts, "dgCMatrix")
    normalized <- as(normalized, "dgCMatrix")

    seu <- CreateSeuratObject(
        counts = counts,
        assay = "RNA",
        project = sample,
        min.cells = 0,
        min.features = 0
    )

    seu <- SetAssayData(
        object = seu,
        assay = "RNA",
        layer = "data",
        new.data = normalized
    )

    seu <- FindVariableFeatures(
        object = seu,
        selection.method = "vst",
        nfeatures = N_HVG,
        verbose = FALSE
    )

    hvgs <- VariableFeatures(seu)

    hvf <- HVFInfo(
        object = seu,
        assay = "RNA"
    )

    hvf$gene_id <- rownames(hvf)

    hvf <- hvf[
        order(hvf$variance.standardized, decreasing = TRUE),
        ,
        drop = FALSE
    ]

    hvf$rank <- seq_len(nrow(hvf))
    hvf$is_hvg <- hvf$gene_id %in% hvgs

    write.table(
        hvf,
        file = file.path(
            OUTPUT,
            paste0(sample, "_Seurat_HVG_all.tsv")
        ),
        sep = "\t",
        quote = FALSE,
        row.names = FALSE
    )

    write.table(
        data.frame(
            sample = sample,
            gene_id = hvgs
        ),
        file = file.path(
            OUTPUT,
            paste0(sample, "_Seurat_HVG_top2000.tsv")
        ),
        sep = "\t",
        quote = FALSE,
        row.names = FALSE
    )

    saveRDS(
        seu,
        file = file.path(
            OUTPUT,
            paste0(sample, "_Seurat_object.rds")
        )
    )

    all_hvg[[sample]] <- hvgs

    cat("Cells:", ncol(seu), "\n")
    cat("Genes:", nrow(seu), "\n")
    cat("Selected HVGs:", length(hvgs), "\n")
    cat("Top 10 HVGs:\n")
    print(head(hvgs, 10))

    cat("--------------------------------\n")
}

frequency <- sort(
    table(unlist(all_hvg)),
    decreasing = TRUE
)

frequency_df <- data.frame(
    gene_id = names(frequency),
    n_samples = as.integer(frequency)
)

write.table(
    frequency_df,
    file = file.path(
        OUTPUT,
        "Seurat_HVG_recurrence.tsv"
    ),
    sep = "\t",
    quote = FALSE,
    row.names = FALSE
)

cat("\n=== SEURAT HVG RECURRENCE ===\n")
print(table(frequency_df$n_samples))

cat("\nResults saved to:", OUTPUT, "\n")
