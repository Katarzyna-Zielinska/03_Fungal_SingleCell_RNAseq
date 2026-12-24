library(Seurat)

base_dir <- "results/GSE251966/EXP3_analysis"
samples <- c("exp3s1", "exp3s2")
resolutions <- c(0.4, 0.6, 0.8)

# Adjusted Rand Index – implementacja bez dodatkowych pakietów
calculate_ARI <- function(x, y) {

  tab <- table(x, y)

  choose2 <- function(z) z * (z - 1) / 2

  sum_ij <- sum(choose2(tab))
  sum_i <- sum(choose2(rowSums(tab)))
  sum_j <- sum(choose2(colSums(tab)))

  n <- sum(tab)
  total <- choose2(n)

  expected <- (sum_i * sum_j) / total
  maximum <- (sum_i + sum_j) / 2

  if (maximum == expected) return(1)

  (sum_ij - expected) / (maximum - expected)
}

all_results <- list()

for (sample in samples) {

  cat("\n============================\n")
  cat("Sample:", sample, "\n")

  obj <- readRDS(
    file.path(base_dir, paste0(sample, "_Seurat_final.rds"))
  )

  cluster_assignments <- list()
  size_results <- list()

  for (res in resolutions) {

    cat("Clustering resolution:", res, "\n")

    obj_res <- FindClusters(
      obj,
      graph.name = "RNA_snn",
      resolution = res,
      algorithm = 4,
      random.seed = 1,
      verbose = FALSE
    )

    clusters <- as.character(Idents(obj_res))

    names(clusters) <- colnames(obj_res)

    cluster_assignments[[as.character(res)]] <- clusters

    size_results[[as.character(res)]] <- data.frame(
      sample = sample,
      resolution = res,
      cluster = names(table(clusters)),
      cells = as.integer(table(clusters))
    )
  }

  # Macierz ARI
  ari_matrix <- matrix(
    NA_real_,
    nrow = length(resolutions),
    ncol = length(resolutions),
    dimnames = list(resolutions, resolutions)
  )

  for (i in seq_along(resolutions)) {
    for (j in seq_along(resolutions)) {

      r1 <- as.character(resolutions[i])
      r2 <- as.character(resolutions[j])

      ari_matrix[i, j] <- calculate_ARI(
        cluster_assignments[[r1]],
        cluster_assignments[[r2]]
      )
    }
  }

  print(ari_matrix)

  write.csv(
    ari_matrix,
    file.path(base_dir, paste0(sample, "_ARI_matrix.csv"))
  )

  write.csv(
    do.call(rbind, size_results),
    file.path(base_dir, paste0(sample, "_cluster_sizes_by_resolution.csv")),
    row.names = FALSE
  )

  # Porównanie parami
  pairs <- combn(as.character(resolutions), 2)

  pairwise <- data.frame(
    sample = sample,
    resolution_1 = pairs[1, ],
    resolution_2 = pairs[2, ],
    ARI = apply(pairs, 2, function(pair) {
      calculate_ARI(
        cluster_assignments[[pair[1]]],
        cluster_assignments[[pair[2]]]
      )
    })
  )

  print(pairwise)

  write.csv(
    pairwise,
    file.path(base_dir, paste0(sample, "_ARI_pairwise.csv")),
    row.names = FALSE
  )

  all_results[[sample]] <- pairwise
}

write.csv(
  do.call(rbind, all_results),
  file.path(base_dir, "EXP3_cluster_stability_ARI_summary.csv"),
  row.names = FALSE
)

cat("\nEXP3 cluster stability analysis completed.\n")
