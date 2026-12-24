suppressPackageStartupMessages({
    library(Seurat)
})

obj <- readRDS("results/qc/seurat_unfiltered.rds")

# Replikat 1
rep1 <- subset(
    obj,
    subset = replicate == 1
)

# Replikat 2
rep2 <- subset(
    obj,
    subset = replicate == 2
)

saveRDS(
    rep1,
    "results/qc/replicate_1_unfiltered.rds"
)

saveRDS(
    rep2,
    "results/qc/replicate_2_unfiltered.rds"
)

cat("\n===== REPLICATE 1 =====\n")
print(rep1)
print(table(rep1$condition, rep1$time_hours))

cat("\n===== REPLICATE 2 =====\n")
print(rep2)
print(table(rep2$condition, rep2$time_hours))

cat("\n===== SAVED OBJECTS =====\n")
cat("Replicate 1 cells:", ncol(rep1), "\n")
cat("Replicate 2 cells:", ncol(rep2), "\n")
