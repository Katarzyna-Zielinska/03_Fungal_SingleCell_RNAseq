library(Seurat)
library(ggplot2)

samples <- c("exp3s1", "exp3s2")
outdir <- "results/GSE251966/EXP3_analysis"
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)

for (sample in samples) {

  cat("\n==========", sample, "==========\n")

  obj <- readRDS(file.path(outdir, paste0(sample, "_Seurat_final.rds")))

  # PCA variance
  variance <- Stdev(obj, reduction = "pca")^2
  variance_pct <- 100 * variance / sum(variance)

  pca_table <- data.frame(
    PC = seq_along(variance),
    Variance = variance,
    Variance_percent = variance_pct,
    Cumulative_percent = cumsum(variance_pct)
  )

  write.csv(
    pca_table,
    file.path(outdir, paste0(sample, "_PCA_variance.csv")),
    row.names = FALSE
  )

  p_elbow <- ElbowPlot(obj, ndims = min(30, length(variance)))
  ggsave(
    file.path(outdir, paste0(sample, "_PCA_elbow.png")),
    p_elbow, width = 7, height = 5, dpi = 300
  )

  # Resolution comparison
  obj <- FindClusters(
    obj,
    resolution = c(0.4, 0.6, 0.8),
    algorithm = 4,
    random.seed = 1,
    verbose = FALSE
  )

  cluster_cols <- grep(
    "^RNA_snn_res\\.",
    colnames(obj@meta.data),
    value = TRUE
  )

  resolution_table <- do.call(rbind, lapply(cluster_cols, function(cl) {
    counts <- table(obj@meta.data[[cl]])
    data.frame(
      Resolution = cl,
      Number_of_clusters = length(counts),
      Cluster_sizes = paste(as.integer(counts), collapse = ";")
    )
  }))

  write.csv(
    resolution_table,
    file.path(outdir, paste0(sample, "_resolution_comparison.csv")),
    row.names = FALSE
  )

  # Restore original resolution 0.6
  Idents(obj) <- obj$RNA_snn_res.0.6

  # Top 5 markers per cluster
  markers <- read.csv(
    file.path(outdir, paste0(sample, "_markers.csv"))
  )

  top_markers <- markers[
    order(markers$p_val_adj, -markers$avg_log2FC),
  ]

  top_markers <- do.call(
    rbind,
    lapply(split(top_markers, top_markers$cluster), head, 5)
  )

  write.csv(
    top_markers,
    file.path(outdir, paste0(sample, "_top5_markers.csv")),
    row.names = FALSE
  )

  if (nrow(top_markers) > 0) {
    genes <- unique(top_markers$gene)
    p_dot <- DotPlot(obj, features = genes) +
      RotatedAxis() +
      ggtitle(paste(sample, "- top cluster markers"))

    ggsave(
      file.path(outdir, paste0(sample, "_marker_dotplot.png")),
      p_dot, width = 12, height = 7, dpi = 300
    )
  }

  cat("Zapisano PCA variance, ElbowPlot, resolution i markery.\n")
}

cat("\nEXP3 missing outputs completed.\n")
