library(Matrix)
library(ggplot2)

base_dir <- "results/GSE251966"
out_dir <- file.path(base_dir, "EXP1_analysis")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

species_list <- c("sc288", "sc5314")

for (species in species_list) {

  cat("\nProcessing:", species, "\n")

  matrix_dir <- file.path(base_dir, "normalized_matrices_exp1", species)
  marker_file <- file.path(
    base_dir, "Cluster_markers_exp1", species, "all_cluster_markers.tsv"
  )
  assignment_file <- file.path(
    base_dir, "Leiden_exp1", species, "leiden_cell_assignments.tsv"
  )

  mat <- readMM(file.path(matrix_dir, "log1p_cp10k.mtx"))
  genes <- readLines(file.path(matrix_dir, "genes.tsv"))
  barcodes <- readLines(file.path(matrix_dir, "barcodes.tsv"))

  if (nrow(mat) != length(genes) || ncol(mat) != length(barcodes)) {
    stop("Matrix dimensions do not match genes/barcodes for ", species)
  }

  rownames(mat) <- genes
  colnames(mat) <- barcodes

  markers <- read.delim(marker_file, stringsAsFactors = FALSE)
  assignments <- read.delim(assignment_file, stringsAsFactors = FALSE)

  gene_col <- if ("gene" %in% names(markers)) "gene" else "gene_id"

  markers$cluster <- as.character(markers$cluster)
  markers <- markers[
    !is.na(markers$p_adj) &
    markers$p_adj < 0.05 &
    markers$log2_mean_ratio > 0,
  ]

  cluster_list <- split(markers, markers$cluster)

  top_markers <- do.call(rbind, lapply(cluster_list, function(x) {
    x <- x[order(x$p_adj, -x$log2_mean_ratio), ]
    head(x, 5)
  }))

  if (is.null(top_markers) || nrow(top_markers) == 0) {
    warning("No significant positive markers for ", species)
    next
  }

  write.table(
    top_markers,
    file.path(out_dir, paste0(species, "_heatmap_markers.tsv")),
    sep = "\t", quote = FALSE, row.names = FALSE
  )

  assignments$barcode <- as.character(assignments$barcode)
  assignments$cluster <- as.character(assignments$leiden_0.6)

  assignments <- assignments[
    assignments$barcode %in% colnames(mat) &
    !is.na(assignments$cluster),
  ]

  common_genes <- unique(top_markers[[gene_col]])
  common_genes <- common_genes[common_genes %in% rownames(mat)]

  if (length(common_genes) == 0) {
    stop("No selected markers found in matrix for ", species)
  }

  clusters <- sort(unique(assignments$cluster))

  avg_expr <- sapply(clusters, function(cl) {
    cells <- assignments$barcode[assignments$cluster == cl]
    cells <- intersect(cells, colnames(mat))
    Matrix::rowMeans(mat[common_genes, cells, drop = FALSE])
  })

  rownames(avg_expr) <- common_genes
  colnames(avg_expr) <- clusters

  # Z-score dla każdego genu między klastrami
  z_expr <- t(scale(t(as.matrix(avg_expr))))
  z_expr[!is.finite(z_expr)] <- 0

  labels <- top_markers[match(rownames(z_expr), top_markers[[gene_col]]), ]

  if ("gene_name" %in% names(labels)) {
    gene_labels <- ifelse(
      is.na(labels$gene_name) | labels$gene_name == "",
      rownames(z_expr),
      paste(rownames(z_expr), labels$gene_name, sep = " | ")
    )
  } else {
    gene_labels <- rownames(z_expr)
  }

  plot_data <- expand.grid(
    gene_index = seq_len(nrow(z_expr)),
    cluster = colnames(z_expr),
    KEEP.OUT.ATTRS = FALSE
  )

  plot_data$gene <- gene_labels[plot_data$gene_index]
  plot_data$z_score <- z_expr[
    cbind(plot_data$gene_index,
          match(plot_data$cluster, colnames(z_expr)))
  ]

  plot_data$gene <- factor(
    plot_data$gene,
    levels = rev(gene_labels)
  )

  p <- ggplot(plot_data, aes(x = cluster, y = gene, fill = z_score)) +
    geom_tile(color = "white", linewidth = 0.2) +
    scale_fill_gradient2(
      low = "blue", mid = "white", high = "red",
      midpoint = 0, name = "Z-score"
    ) +
    labs(
      title = paste(species, "- top significant cluster markers"),
      x = "Leiden cluster (resolution 0.6)",
      y = "Marker gene"
    ) +
    theme_minimal(base_size = 11) +
    theme(
      plot.title = element_text(hjust = 0.5),
      axis.text.x = element_text(angle = 0, hjust = 0.5),
      panel.grid = element_blank()
    )

  ggsave(
    file.path(out_dir, paste0(species, "_marker_heatmap.png")),
    p, width = 10, height = max(6, nrow(z_expr) * 0.22),
    dpi = 300, limitsize = FALSE
  )

  cat("Clusters:", length(clusters), "\n")
  cat("Selected markers:", nrow(top_markers), "\n")
  cat("Markers in matrix:", length(common_genes), "\n")
  cat("Saved heatmap for", species, "\n")
}

cat("\nEXP1 heatmaps completed.\n")
