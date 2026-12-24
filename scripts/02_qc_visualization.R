suppressPackageStartupMessages({
    library(ggplot2)
})

qc <- read.csv(
    "results/qc/cell_level_metrics.csv",
    stringsAsFactors = FALSE
)

qc$sample_id <- factor(
    qc$sample_id,
    levels = c(
        "CA_FLC_CTRL_R1",
        "CA_FLC_CTRL_R2",
        "CA_FLC_15H_R1",
        "CA_FLC_15H_R2",
        "CA_FLC_3H_R1",
        "CA_FLC_3H_R2"
    )
)

out_dir <- "results/qc/plots"
dir.create(out_dir, recursive = TRUE)

# Statystyki opisowe dla każdej próbki
metrics <- c("nFeature_RNA", "nCount_RNA")

summary_list <- list()

for (metric in metrics) {
    result <- aggregate(
        qc[[metric]],
        by = list(sample_id = qc$sample_id),
        FUN = function(x) {
            c(
                min = min(x),
                q25 = unname(quantile(x, 0.25)),
                median = median(x),
                mean = mean(x),
                q75 = unname(quantile(x, 0.75)),
                max = max(x)
            )
        }
    )

    values <- as.data.frame(do.call(rbind, result$x))
    result <- cbind(
        result["sample_id"],
        values
    )

    names(result)[-1] <- paste0(
        metric, "_",
        names(result)[-1]
    )

    summary_list[[metric]] <- result
}

summary_table <- Reduce(
    function(x, y) merge(x, y, by = "sample_id"),
    summary_list
)

write.csv(
    summary_table,
    "results/qc/qc_descriptive_statistics.csv",
    row.names = FALSE
)

# Wykres liczby wykrytych genów
p1 <- ggplot(
    qc,
    aes(x = sample_id, y = nFeature_RNA)
) +
    geom_violin(fill = "lightblue", scale = "width") +
    geom_boxplot(width = 0.12, outlier.size = 0.15) +
    theme_bw() +
    theme(
        axis.text.x = element_text(
            angle = 45, hjust = 1
        )
    ) +
    labs(
        title = "Detected genes per cell",
        x = "Sample",
        y = "Number of detected genes"
    )

ggsave(
    file.path(out_dir, "nFeature_RNA_by_sample.png"),
    p1,
    width = 10,
    height = 6,
    dpi = 300
)

# Wykres liczby UMI
p2 <- ggplot(
    qc,
    aes(x = sample_id, y = nCount_RNA)
) +
    geom_violin(fill = "lightgreen", scale = "width") +
    geom_boxplot(width = 0.12, outlier.size = 0.15) +
    scale_y_log10() +
    theme_bw() +
    theme(
        axis.text.x = element_text(
            angle = 45, hjust = 1
        )
    ) +
    labs(
        title = "UMI counts per cell",
        x = "Sample",
        y = "Number of UMI counts (log10 scale)"
    )

ggsave(
    file.path(out_dir, "nCount_RNA_by_sample.png"),
    p2,
    width = 10,
    height = 6,
    dpi = 300
)

cat("\n===== QC DESCRIPTIVE STATISTICS =====\n")
print(summary_table)

cat("\n===== CELL COUNTS =====\n")
print(table(qc$sample_id))

cat("\nQC plots and statistics saved.\n")
