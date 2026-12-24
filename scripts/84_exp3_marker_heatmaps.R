library(Seurat)
library(ggplot2)

base_dir <- "results/GSE251966/EXP3_analysis"

samples <- c("exp3s1", "exp3s2")

for (sample in samples) {

  cat("\nProcessing:", sample, "\n")

  obj <- readRDS(
    file.path(base_dir, paste0(sample, "_Seurat_final.rds"))
  )

  markers <- read.csv(
    file.path(base_dir, paste0(sample, "_markers.csv")),
    stringsAsFactors = FALSE
  )

  markers <- markers[
    !is.na(markers$p_val_adj) &
    markers$p_val_adj < 0.05,
  ]

  cluster_list <- split(markers, markers$cluster)

  top_markers <- do.call(
    rbind,
    lapply(cluster_list, function(x) {
      x <- x[order(x$p_val_adj, -x$avg_log2FC), ]
      head(x, 5)
    })
  )

  write.csv(
    top_markers,
    file.path(base_dir, paste0(sample, "_heatmap_markers.csv")),
    row.names = FALSE
  )

  scaled_genes <- rownames(
    GetAssayData(obj, assay = "RNA", layer = "scale.data")
  )

  features <- unique(
    top_markers$gene[top_markers$gene %in% scaled_genes]
  )

  cat("Significant markers:", nrow(top_markers), "\n")
  cat("Genes in heatmap:", length(features), "\n")

  if (length(features) == 0) {
    stop("No marker genes available for heatmap: ", sample)
  }

  p <- DoHeatmap(
    obj,
    features = features,
    group.by = "seurat_clusters",
    assay = "RNA",
    slot = "scale.data",
    size = 3,
    raster = TRUE
  ) +
    ggtitle(paste(sample, "- top cluster markers")) +
    theme(plot.title = element_text(hjust = 0.5))

  ggsave(
    filename = file.path(
      base_dir,
      paste0(sample, "_marker_heatmap.png")
    ),
    plot = p,
    width = 12,
    height = 10,
    dpi = 300
  )

  cat("Saved heatmap for", sample, "\n")
}

cat("\nEXP3 heatmaps completed.\n")
