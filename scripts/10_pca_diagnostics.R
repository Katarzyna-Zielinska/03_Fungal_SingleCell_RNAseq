suppressPackageStartupMessages({
    library(Seurat)
    library(ggplot2)
})

input_files <- c(
    "results/normalization/replicate_1_normalized.rds",
    "results/normalization/replicate_2_normalized.rds"
)

out_dir <- "results/pca/pca_diagnostics"
dir.create(out_dir, recursive = TRUE)

correlation_results <- list()

for (i in seq_along(input_files)) {

    message("\n===== REPLICATE ", i, " =====")

    obj <- readRDS(input_files[i])

    embeddings <- Embeddings(obj, "pca")
    metadata <- obj[[]]

    # Korelacje PC z parametrami jakości komórek
    for (pc in c("PC_1", "PC_2")) {
        for (metric in c("nCount_RNA", "nFeature_RNA")) {

            test <- cor.test(
                embeddings[, pc],
                metadata[[metric]],
                method = "spearman",
                exact = FALSE
            )

            correlation_results[[length(correlation_results) + 1]] <-
                data.frame(
                    replicate = i,
                    PC = pc,
                    metric = metric,
                    spearman_rho = unname(test$estimate),
                    p_value = test$p.value
                )
        }
    }

    # Wariancja wyjaśniana przez poszczególne PC
    stdev <- Stdev(obj, reduction = "pca")

    variance <- data.frame(
        PC = seq_along(stdev),
        standard_deviation = stdev,
        variance = stdev^2
    )

    variance$proportion_30PC <-
        variance$variance / sum(variance$variance)

    variance$cumulative_30PC <-
        cumsum(variance$proportion_30PC)

    write.csv(
        variance,
        file.path(out_dir, paste0("replicate_", i, "_variance.csv")),
        row.names = FALSE
    )

    # Czytelny wykres wariancji
    p <- ggplot(variance, aes(x = PC, y = standard_deviation)) +
        geom_point() +
        geom_line() +
        scale_x_continuous(breaks = seq(0, 30, 2)) +
        theme_bw() +
        labs(
            title = paste("Replicate", i, "- PCA standard deviations"),
            x = "Principal component",
            y = "Standard deviation"
        )

    ggsave(
        file.path(out_dir, paste0("replicate_", i, "_elbow.png")),
        p,
        width = 8,
        height = 6,
        dpi = 300
    )

    message("Cells: ", ncol(obj))
    message("PCs available: ", length(stdev))
}

correlations <- do.call(rbind, correlation_results)

write.csv(
    correlations,
    file.path(out_dir, "pc_qc_correlations.csv"),
    row.names = FALSE
)

cat("\n===== PC / QC CORRELATIONS =====\n")
print(correlations)

cat("\n===== VARIANCE: REPLICATE 1 =====\n")
print(read.csv(
    file.path(out_dir, "replicate_1_variance.csv")
)[1:10, ])

cat("\n===== VARIANCE: REPLICATE 2 =====\n")
print(read.csv(
    file.path(out_dir, "replicate_2_variance.csv")
)[1:10, ])

cat("\n===== OUTPUT FILES =====\n")
print(list.files(out_dir))
