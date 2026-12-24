library(Seurat)
library(ggplot2)

samples <- c("exp3s1", "exp3s2")

outdir <- "results/GSE251966/EXP3_analysis"
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)

for (sample in samples) {

  cat("\n==========", sample, "==========\n")

  input <- paste0(
    "results/GSE251966/HVG_Seurat/",
    sample,
    "_Seurat_object.rds"
  )

  obj <- readRDS(input)
  DefaultAssay(obj) <- "RNA"

  # Skalowanie danych
  obj <- ScaleData(
    obj,
    features = VariableFeatures(obj),
    verbose = FALSE
  )

  # PCA
  obj <- RunPCA(
    obj,
    features = VariableFeatures(obj),
    npcs = 30,
    verbose = FALSE
  )

  # UMAP
  obj <- RunUMAP(
    obj,
    dims = 1:20,
    verbose = FALSE
  )

  # Graf sąsiedztwa i Leiden
  obj <- FindNeighbors(
    obj,
    dims = 1:20,
    verbose = FALSE
  )

  obj <- FindClusters(
    obj,
    resolution = 0.6,
    algorithm = 4,
    verbose = FALSE
  )

  # Markery
  markers <- FindAllMarkers(
    obj,
    only.pos = TRUE,
    min.pct = 0.1,
    logfc.threshold = 0.25,
    verbose = FALSE
  )

  # Zapis wyników
  write.csv(
    markers,
    file.path(outdir, paste0(sample, "_markers.csv")),
    row.names = FALSE
  )

  write.csv(
    Embeddings(obj, "pca"),
    file.path(outdir, paste0(sample, "_PCA_coordinates.csv"))
  )

  write.csv(
    Embeddings(obj, "umap"),
    file.path(outdir, paste0(sample, "_UMAP_coordinates.csv"))
  )

  write.csv(
    data.frame(
      barcode = colnames(obj),
      cluster = as.character(Idents(obj))
    ),
    file.path(outdir, paste0(sample, "_clusters.csv")),
    row.names = FALSE
  )

  ggsave(
    file.path(outdir, paste0(sample, "_UMAP_clusters.png")),
    DimPlot(obj, reduction = "umap", label = TRUE) +
      ggtitle(paste(sample, "- Leiden clusters")),
    width = 8,
    height = 6,
    dpi = 300
  )

  saveRDS(
    obj,
    file.path(outdir, paste0(sample, "_Seurat_final.rds"))
  )

  cat("Komórki:", ncol(obj), "\n")
  cat("Klastry:", length(levels(Idents(obj))), "\n")
  cat("Markery:", nrow(markers), "\n")
}

cat("\nEXP3 analysis completed.\n")
