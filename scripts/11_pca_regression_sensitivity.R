suppressPackageStartupMessages({
    library(Seurat)
    library(ggplot2)
})

input_files <- c(
    "results/normalization/replicate_1_normalized.rds",
    "results/normalization/replicate_2_normalized.rds"
)

out_dir <- "results/pca/regression_sensitivity"
dir.create(out_dir, recursive = TRUE)

correlation_results <- list()

for (i in seq_along(input_files)) {

    message("\n===== REPLICATE ", i, " =====")

    obj <- readRDS(input_files[i])

    # Zmienna opisująca głębokość biblioteki
    obj$log10_nCount_RNA <- log10(obj$nCount_RNA + 1)

    variable_genes <- VariableFeatures(obj)

    # Regresja wpływu głębokości biblioteki
    obj <- ScaleData(
        obj,
        assay = "RNA",
        features = variable_genes,
        vars.to.regress = "log10_nCount_RNA",
        verbose = FALSE
    )

    # Ponowne PCA na skorygowanych danych
    obj <- RunPCA(
        obj,
        assay = "RNA",
        features = variable_genes,
        npcs = 30,
        reduction.name = "pca_regressed",
        reduction.key = "PCR_",
        verbose = FALSE
    )

    embeddings <- Embeddings(obj, "pca_regressed")
    metadata <- obj[[]]

    # Korelacje pierwszych pięciu PC z parametrami QC
    for (pc in paste0("PCR_", 1:5)) {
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

    # PCA według czasu ekspozycji
    p_time <- DimPlot(
        obj,
        reduction = "pca_regressed",
        group.by = "time_hours"
    ) +
        ggtitle(paste("Replicate", i, "- PCA after UMI regression")) +
        theme_bw()

    ggsave(
        file.path(out_dir, paste0("replicate_", i, "_PCA_by_time.png")),
        p_time,
        width = 8,
        height = 6,
        dpi = 300
    )

    # PCA według próbki
    p_sample <- DimPlot(
        obj,
        reduction = "pca_regressed",
        group.by = "sample_id"
    ) +
        ggtitle(paste("Replicate", i, "- PCA by sample after regression")) +
        theme_bw()

    ggsave(
        file.path(out_dir, paste0("replicate_", i, "_PCA_by_sample.png")),
        p_sample,
        width = 8,
        height = 6,
        dpi = 300
    )

    # Elbow plot
    p_elbow <- ElbowPlot(
        obj,
        reduction = "pca_regressed",
        ndims = 30
    ) +
        ggtitle(paste("Replicate", i, "- PCA after UMI regression")) +
        theme_bw()

    ggsave(
        file.path(out_dir, paste0("replicate_", i, "_elbow.png")),
        p_elbow,
        width = 8,
        height = 6,
        dpi = 300
    )

    saveRDS(
        obj,
        file.path(out_dir, paste0("replicate_", i, "_regressed.rds"))
    )

    message("Cells: ", ncol(obj))
    message("Variable genes: ", length(variable_genes))
    message("PCA dimensions: ", ncol(embeddings))
}

correlations <- do.call(rbind, correlation_results)

write.csv(
    correlations,
    file.path(out_dir, "regressed_pc_qc_correlations.csv"),
    row.names = FALSE
)

cat("\n===== CORRELATIONS AFTER REGRESSION =====\n")
print(correlations)

cat("\n===== OUTPUT FILES =====\n")
print(list.files(out_dir))
