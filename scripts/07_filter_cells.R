suppressPackageStartupMessages({
    library(Seurat)
})

obj <- readRDS("results/qc/seurat_unfiltered.rds")

# Kryteria zgodne z publikacją mDrop-seq
min_features <- 200
max_features <- 2000

# Statystyki przed filtrowaniem
metadata <- obj[[]]

metadata$keep <- (
    metadata$nFeature_RNA >= min_features &
    metadata$nFeature_RNA <= max_features
)

summary_before <- aggregate(
    keep ~ sample_id,
    data = metadata,
    FUN = function(x) length(x)
)

# Szczegółowe podsumowanie
samples <- unique(metadata$sample_id)

summary_list <- lapply(samples, function(s) {
    x <- metadata[metadata$sample_id == s, ]

    data.frame(
        sample_id = s,
        replicate = unique(x$replicate),
        condition = unique(x$condition),
        total_before = nrow(x),
        retained = sum(x$keep),
        removed = sum(!x$keep),
        retained_percent = round(
            100 * mean(x$keep), 2
        )
    )
})

filter_summary <- do.call(rbind, summary_list)

# Filtrowanie obu replikatów osobno
filtered <- subset(
    obj,
    subset =
        nFeature_RNA >= min_features &
        nFeature_RNA <= max_features
)

rep1 <- subset(
    filtered,
    subset = replicate == 1
)

rep2 <- subset(
    filtered,
    subset = replicate == 2
)

saveRDS(
    rep1,
    "results/filtered/replicate_1_filtered.rds"
)

saveRDS(
    rep2,
    "results/filtered/replicate_2_filtered.rds"
)

write.csv(
    filter_summary,
    "results/filtered/filtering_summary.csv",
    row.names = FALSE
)

cat("\n===== FILTERING CRITERIA =====\n")
cat("Minimum detected genes:", min_features, "\n")
cat("Maximum detected genes:", max_features, "\n")

cat("\n===== FILTERING SUMMARY =====\n")
print(filter_summary, row.names = FALSE)

cat("\n===== FILTERED REPLICATE 1 =====\n")
print(rep1)
print(table(rep1$sample_id))

cat("\n===== FILTERED REPLICATE 2 =====\n")
print(rep2)
print(table(rep2$sample_id))

cat("\n===== TOTAL CELLS =====\n")
cat("Before:", ncol(obj), "\n")
cat("After:", ncol(filtered), "\n")
cat("Removed:", ncol(obj) - ncol(filtered), "\n")

cat("\nFiltering completed.\n")
