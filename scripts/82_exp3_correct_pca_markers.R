library(Seurat)
library(ggplot2)

outdir <- "results/GSE251966/EXP3_analysis"

for (sample in c("exp3s1", "exp3s2")) {

  obj <- readRDS(file.path(outdir, paste0(sample, "_Seurat_final.rds")))

  # Correct PCA variance: denominator is total variance of scaled HVGs
  scaled <- GetAssayData(obj, assay = "RNA", layer = "scale.data")
  total_variance <- sum(apply(scaled, 1, var))
  pc_variance <- Stdev(obj, reduction = "pca")^2

  pca <- data.frame(
    PC = seq_along(pc_variance),
    Variance = pc_variance,
    Variance_percent = 100 * pc_variance / total_variance,
    Cumulative_percent = cumsum(100 * pc_variance / total_variance)
  )

  write.csv(
    pca,
    file.path(outdir, paste0(sample, "_PCA_variance.csv")),
    row.names = FALSE
  )

  # Keep only statistically significant markers
  markers <- read.csv(
    file.path(outdir, paste0(sample, "_markers.csv"))
  )

  significant <- subset(markers, p_val_adj < 0.05)

  top <- do.call(rbind, lapply(
    split(significant, significant$cluster),
    function(x) head(x[order(x$p_val_adj, -x$avg_log2FC), ], 5)
  ))

  write.csv(
    top,
    file.path(outdir, paste0(sample, "_top5_markers.csv")),
    row.names = FALSE
  )

  if (nrow(top) > 0) {
    genes <- unique(top$gene)
    plot <- DotPlot(obj, features = genes) +
      RotatedAxis() +
      ggtitle(paste(sample, "- significant cluster markers"))

    ggsave(
      file.path(outdir, paste0(sample, "_marker_dotplot.png")),
      plot, width = 12, height = 7, dpi = 300
    )
  }

  cat("\n", sample, "\n")
  cat("Łączna wariancja:", total_variance, "\n")
  cat("Wariancja PC1–10 (%):",
      round(tail(pca$Cumulative_percent, 10)[10], 2), "\n")
  cat("Istotne markery:", nrow(significant), "\n")
}

