suppressPackageStartupMessages({
    library(Seurat)
    library(ggplot2)
})

input_files <- c(
    "results/pca/regression_sensitivity/replicate_1_regressed.rds",
    "results/pca/regression_sensitivity/replicate_2_regressed.rds"
)

out_dir <- "results/umap/regressed_pca"
plot_dir <- file.path(out_dir, "plots")

resolutions <- c(0.2, 0.4, 0.6)
summary_list <- list()

for (i in seq_along(input_files)) {

    message("\n===== REPLICATE ", i, " =====")

    obj <- readRDS(input_files[i])

    if (!"pca_regressed" %in% Reductions(obj)) {
        stop("Missing pca_regressed reduction in replicate ", i)
    }

    # UMAP na podstawie PCA po regresji UMI
    obj <- RunUMAP(
        obj,
        reduction = "pca_regressed",
        dims = 1:15,
        n.neighbors = 30,
        min.dist = 0.3,
        seed.use = 1234,
        reduction.name = "umap_regressed",
        verbose = FALSE
    )

    # Graf sąsiedztwa z PCA po regresji
    obj <- FindNeighbors(
        obj,
        reduction = "pca_regressed",
        dims = 1:15,
        graph.name = c(
            "regressed_nn",
            "regressed_snn"
        ),
        verbose = FALSE
    )

    # Klasteryzacja w trzech rozdzielczościach
    for (res in resolutions) {

        obj <- FindClusters(
            obj,
            graph.name = "regressed_snn",
            resolution = res,
            algorithm = 1,
            random.seed = 1234,
            verbose = FALSE
        )

        cluster_col <- paste0(
            "cluster_res_",
            gsub("\\.", "_", as.character(res))
        )

        obj[[cluster_col]] <- as.character(Idents(obj))

        n_clusters <- length(unique(obj[[cluster_col]][, 1]))

        message(
            "Resolution ", res,
            " | Clusters: ", n_clusters
        )

        summary_list[[length(summary_list) + 1]] <-
            data.frame(
                replicate = i,
                resolution = res,
                n_clusters = n_clusters
            )
    }

    # Wariant roboczy: resolution 0.4
    Idents(obj) <- obj$cluster_res_0_4

    p_cluster <- DimPlot(
        obj,
        reduction = "umap_regressed",
        group.by = "cluster_res_0_4",
        label = TRUE,
        repel = TRUE
    ) +
        ggtitle(paste(
            "Replicate", i,
            "- UMAP from regressed PCA: clusters"
        ))

    p_sample <- DimPlot(
        obj,
        reduction = "umap_regressed",
        group.by = "sample_id"
    ) +
        ggtitle(paste(
            "Replicate", i,
            "- UMAP from regressed PCA: samples"
        ))

    p_time <- DimPlot(
        obj,
        reduction = "umap_regressed",
        group.by = "time_hours"
    ) +
        ggtitle(paste(
            "Replicate", i,
            "- UMAP from regressed PCA: treatment time"
        ))

    ggsave(
        file.path(plot_dir, paste0("replicate_", i, "_UMAP_clusters.png")),
        p_cluster, width = 10, height = 8, dpi = 300
    )

    ggsave(
        file.path(plot_dir, paste0("replicate_", i, "_UMAP_samples.png")),
        p_sample, width = 10, height = 8, dpi = 300
    )

    ggsave(
        file.path(plot_dir, paste0("replicate_", i, "_UMAP_time.png")),
        p_time, width = 10, height = 8, dpi = 300
    )

    cluster_counts <- as.data.frame(
        table(
            sample_id = obj$sample_id,
            cluster = obj$cluster_res_0_4
        )
    )

    names(cluster_counts)[3] <- "cells"
    cluster_counts$replicate <- i

    write.csv(
        cluster_counts,
        file.path(out_dir, paste0("replicate_", i, "_cluster_counts.csv")),
        row.names = FALSE
    )

    saveRDS(
        obj,
        file.path(out_dir, paste0("replicate_", i, "_umap_regressed.rds"))
    )

    message("Saved replicate ", i)
}

summary_table <- do.call(rbind, summary_list)

write.csv(
    summary_table,
    file.path(out_dir, "clustering_resolution_comparison.csv"),
    row.names = FALSE
)

cat("\n===== CLUSTERING COMPARISON =====\n")
print(summary_table)

cat("\n===== OUTPUT FILES =====\n")
print(list.files(out_dir, recursive = TRUE))
