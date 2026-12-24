suppressPackageStartupMessages({
    library(Seurat)
    library(ggplot2)
})

input_files <- c(
    "results/filtered/replicate_1_filtered.rds",
    "results/filtered/replicate_2_filtered.rds"
)

output_files <- c(
    "results/normalization/replicate_1_normalized.rds",
    "results/normalization/replicate_2_normalized.rds"
)

plot_dir <- "results/pca"
dir.create("results/normalization", recursive = TRUE)
dir.create(plot_dir, recursive = TRUE)

for (i in seq_along(input_files)) {

    rep_name <- paste("Replicate", i)

    message("\n===== ", rep_name, " =====")

    obj <- readRDS(input_files[i])

    # Połączenie warstw counts wewnątrz replikatu
    obj <- JoinLayers(obj, assay = "RNA")

    # LogNormalize
    obj <- NormalizeData(
        obj,
        assay = "RNA",
        normalization.method = "LogNormalize",
        scale.factor = 10000,
        verbose = FALSE
    )

    # Wybór zmiennych genów
    obj <- FindVariableFeatures(
        obj,
        assay = "RNA",
        selection.method = "vst",
        nfeatures = 2000,
        verbose = FALSE
    )

    variable_genes <- VariableFeatures(obj)

    # Skalowanie zmiennych genów
    obj <- ScaleData(
        obj,
        assay = "RNA",
        features = variable_genes,
        verbose = FALSE
    )

    # PCA
    obj <- RunPCA(
        obj,
        assay = "RNA",
        features = variable_genes,
        npcs = 30,
        verbose = FALSE
    )

    # Wykres PCA – warunek eksperymentalny
    p1 <- DimPlot(
        obj,
        reduction = "pca",
        group.by = "time_hours"
    ) +
        ggtitle(
            paste(rep_name, "- PCA by treatment time")
        ) +
        theme_bw()

    ggsave(
        file.path(
            plot_dir,
            paste0("PCA_", i, "_by_time.png")
        ),
        p1,
        width = 8,
        height = 6,
        dpi = 300
    )

    # Wykres PCA – próbka
    p2 <- DimPlot(
        obj,
        reduction = "pca",
        group.by = "sample_id"
    ) +
        ggtitle(
            paste(rep_name, "- PCA by sample")
        ) +
        theme_bw()

    ggsave(
        file.path(
            plot_dir,
            paste0("PCA_", i, "_by_sample.png")
        ),
        p2,
        width = 8,
        height = 6,
        dpi = 300
    )

    # Wykres wariancji wyjaśnianej przez PC
    p3 <- ElbowPlot(
        obj,
        ndims = 30
    ) +
        ggtitle(
            paste(rep_name, "- PCA elbow plot")
        )

    ggsave(
        file.path(
            plot_dir,
            paste0("PCA_", i, "_elbow.png")
        ),
        p3,
        width = 8,
        height = 6,
        dpi = 300
    )

    saveRDS(obj, output_files[i])

    message("Cells: ", ncol(obj))
    message("Variable genes: ", length(variable_genes))
    message("PCA dimensions: ", ncol(Embeddings(obj, "pca")))
    message("Saved: ", output_files[i])
}

cat("\n===== PCA OUTPUTS =====\n")
print(list.files(plot_dir, pattern = "\\.png$"))
