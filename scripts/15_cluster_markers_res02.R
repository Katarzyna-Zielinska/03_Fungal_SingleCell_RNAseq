suppressPackageStartupMessages({
    library(Seurat)
})

out_dir <- "results/markers/resolution_0_2"

for (i in 1:2) {

    cat("\n===== REPLICATE", i, "=====\n")

    input_file <- paste0(
        "results/umap/regressed_pca/replicate_",
        i, "_umap_regressed.rds"
    )

    obj <- readRDS(input_file)

    DefaultAssay(obj) <- "RNA"

    # Upewniamy się, że warstwy RNA są połączone
    obj <- JoinLayers(obj, assay = "RNA")

    # Wybieramy klasteryzację o rozdzielczości 0.2
    cluster_col <- "cluster_res_0_2"

    if (!cluster_col %in% colnames(obj@meta.data)) {
        stop("Missing cluster column: ", cluster_col)
    }

    Idents(obj) <- obj[[cluster_col, drop = TRUE]]

    cat("Cells:", ncol(obj), "\n")
    cat("Clusters:", length(levels(Idents(obj))), "\n")

    # Markery dodatnie każdego klastra względem pozostałych komórek
    markers <- FindAllMarkers(
        obj,
        assay = "RNA",
        only.pos = TRUE,
        test.use = "wilcox",
        min.pct = 0.10,
        logfc.threshold = 0.25,
        return.thresh = 0.05
    )

    output_file <- file.path(
        out_dir,
        paste0("replicate_", i, "_markers_res0_2.csv")
    )

    write.csv(markers, output_file, row.names = FALSE)

    cat("Markers found:", nrow(markers), "\n")

    if (nrow(markers) > 0) {
        cat("\nTop 10 markers per cluster:\n")

        for (cl in unique(markers$cluster)) {

            cat("\nCluster", cl, "\n")

            subset_markers <- markers[
                markers$cluster == cl,
            ]

            subset_markers <- subset_markers[
                order(subset_markers$p_val_adj,
                      -subset_markers$avg_log2FC),
            ]

            print(
                head(
                    subset_markers[
                        ,
                        intersect(
                            c("gene", "avg_log2FC", "pct.1",
                              "pct.2", "p_val_adj"),
                            colnames(subset_markers)
                        ),
                        drop = FALSE
                    ],
                    10
                )
            )
        }
    }
}

cat("\n===== MARKER ANALYSIS COMPLETE =====\n")
print(list.files(out_dir))
