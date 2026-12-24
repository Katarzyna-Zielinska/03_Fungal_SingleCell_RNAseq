#!/usr/bin/env Rscript

suppressPackageStartupMessages({
    library(Matrix)
    library(SingleCellExperiment)
    library(scran)
})

RESULTS <- "results/GSE251966"

RAW <- file.path(
    RESULTS,
    "analysis_matrices_filtered",
    "A_common_sc288"
)

OUTPUT <- file.path(
    RESULTS,
    "HVG_scran"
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

    sample_dir <- file.path(RAW, sample)

    counts <- readMM(
        file.path(sample_dir, "counts.mtx")
    )

    genes <- read.delim(
        file.path(sample_dir, "genes.tsv"),
        stringsAsFactors = FALSE
    )$gene_id

    barcodes <- read.delim(
        file.path(sample_dir, "barcodes.tsv"),
        header = FALSE,
        stringsAsFactors = FALSE
    )[[1]]

    if (nrow(counts) != length(genes) ||
        ncol(counts) != length(barcodes)) {
        stop(sample, ": matrix dimensions mismatch")
    }

    if (anyDuplicated(genes) || anyDuplicated(barcodes)) {
        stop(sample, ": duplicated identifiers")
    }

    dimnames(counts) <- list(genes, barcodes)
    counts <- as(counts, "CsparseMatrix")

    sce <- SingleCellExperiment(
        assays = list(counts = counts)
    )

    # Model gene-wise biological and technical variability.
    dec <- modelGeneVar(
        sce,
        assay.type = "counts"
    )

    dec_df <- as.data.frame(dec)
    dec_df$gene_id <- rownames(dec_df)

    # Select top genes by biological component of variance.
    hvgs <- getTopHVGs(
        dec,
        n = N_HVG,
        var.field = "bio"
    )

    dec_df$rank_bio <- rank(
        -dec_df$bio,
        ties.method = "min"
    )

    dec_df$is_hvg <- dec_df$gene_id %in% hvgs

    dec_df <- dec_df[
        order(dec_df$bio, decreasing = TRUE),
        ,
        drop = FALSE
    ]

    write.table(
        dec_df,
        file = file.path(
            OUTPUT,
            paste0(sample, "_scran_gene_variability.tsv")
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
            paste0(sample, "_scran_HVG_top2000.tsv")
        ),
        sep = "\t",
        quote = FALSE,
        row.names = FALSE
    )

    all_hvg[[sample]] <- hvgs

    cat("Cells:", ncol(sce), "\n")
    cat("Genes:", nrow(sce), "\n")
    cat("Selected HVGs:", length(hvgs), "\n")

    cat("\nTop 10 genes by biological variance:\n")
    print(head(
        dec_df[, c("gene_id", "mean", "total", "bio", "tech")],
        10
    ))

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
        "scran_HVG_recurrence.tsv"
    ),
    sep = "\t",
    quote = FALSE,
    row.names = FALSE
)

cat("\n=== SCRAN HVG RECURRENCE ===\n")
print(table(frequency_df$n_samples))

cat("\nResults saved to:", OUTPUT, "\n")
