suppressPackageStartupMessages({
    library(Seurat)
})

out_dir <- "results/umap/regressed_pca/composition_by_resolution"

for (i in 1:2) {

    file <- paste0(
        "results/umap/regressed_pca/replicate_",
        i, "_umap_regressed.rds"
    )

    obj <- readRDS(file)
    metadata <- obj@meta.data

    for (res in c("0_2", "0_4", "0_6")) {

        cluster_col <- paste0("cluster_res_", res)

        if (!cluster_col %in% colnames(metadata)) {
            stop("Missing metadata column: ", cluster_col)
        }

        df <- data.frame(
            cluster = as.character(metadata[[cluster_col]]),
            sample_id = as.character(metadata$sample_id)
        )

        counts <- as.data.frame(
            table(df$cluster, df$sample_id),
            stringsAsFactors = FALSE
        )

        colnames(counts) <- c("cluster", "sample_id", "cells")
        counts <- counts[counts$cells > 0, ]

        counts$replicate <- i
        counts$resolution <- gsub("_", ".", res)

        counts$total_cluster_cells <- ave(
            counts$cells,
            counts$cluster,
            FUN = sum
        )

        counts$sample_fraction <- round(
            counts$cells / counts$total_cluster_cells,
            4
        )

        output_file <- file.path(
            out_dir,
            paste0("replicate_", i, "_resolution_", res, ".csv")
        )

        write.csv(counts, output_file, row.names = FALSE)

        cat(
            "\nReplicate:", i,
            "| Resolution:", gsub("_", ".", res), "\n"
        )

        cat("Number of clusters:",
            length(unique(df$cluster)), "\n")

        cat("Cluster composition (cell counts):\n")

        print(
            xtabs(
                cells ~ cluster + sample_id,
                data = counts
            )
        )
    }
}

cat("\nAll composition tables saved.\n")
print(list.files(out_dir))
