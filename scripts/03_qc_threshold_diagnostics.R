qc <- read.csv(
    "results/qc/cell_level_metrics.csv",
    stringsAsFactors = FALSE
)

samples <- unique(qc$sample_id)

results <- list()

for (sample in samples) {

    x <- qc[qc$sample_id == sample, ]

    n <- nrow(x)

    thresholds <- data.frame(
        sample_id = sample,
        total_cells = n,
        feature_lt_200 = sum(x$nFeature_RNA < 200),
        feature_lt_300 = sum(x$nFeature_RNA < 300),
        feature_lt_400 = sum(x$nFeature_RNA < 400),
        feature_lt_500 = sum(x$nFeature_RNA < 500),
        umi_lt_300 = sum(x$nCount_RNA < 300),
        umi_lt_500 = sum(x$nCount_RNA < 500),
        umi_lt_1000 = sum(x$nCount_RNA < 1000),
        feature_gt_2000 = sum(x$nFeature_RNA > 2000),
        umi_gt_5000 = sum(x$nCount_RNA > 5000),
        feature_gt_3000 = sum(x$nFeature_RNA > 3000),
        umi_gt_10000 = sum(x$nCount_RNA > 10000)
    )

    results[[sample]] <- thresholds
}

diagnostics <- do.call(rbind, results)

write.csv(
    diagnostics,
    "results/qc/qc_threshold_diagnostics.csv",
    row.names = FALSE
)

cat("\n===== QC THRESHOLD DIAGNOSTICS =====\n")
print(diagnostics, row.names = FALSE)

cat("\n===== PERCENTAGE OF CELLS BELOW 300 GENES =====\n")
print(
    data.frame(
        sample_id = diagnostics$sample_id,
        percentage = round(
            100 * diagnostics$feature_lt_300 /
                diagnostics$total_cells,
            2
        )
    ),
    row.names = FALSE
)

cat("\nDiagnostic table saved.\n")
