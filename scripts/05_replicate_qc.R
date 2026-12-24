suppressPackageStartupMessages({
    library(ggplot2)
})

qc <- read.csv(
    "results/qc/cell_level_metrics.csv",
    stringsAsFactors = FALSE
)

qc$replicate <- factor(
    qc$replicate,
    levels = c(1, 2),
    labels = c("Replicate 1", "Replicate 2")
)

qc$condition <- factor(
    qc$condition,
    levels = c("control", "fluconazole")
)

qc$time_label <- ifelse(
    qc$time_hours == 0,
    "Control",
    paste0(qc$time_hours, " h")
)

qc$time_label <- factor(
    qc$time_label,
    levels = c("Control", "1.5 h", "3 h")
)

out_dir <- "results/qc/replicate_comparison"
dir.create(out_dir, recursive = TRUE)

# Statystyki według replikatu i czasu
summary_table <- aggregate(
    cbind(nFeature_RNA, nCount_RNA) ~
        replicate + sample_id + condition + time_hours,
    data = qc,
    FUN = function(x) {
        c(
            median = median(x),
            mean = mean(x),
            q25 = unname(quantile(x, 0.25)),
            q75 = unname(quantile(x, 0.75))
        )
    }
)

write.csv(
    summary_table,
    file.path(out_dir, "replicate_qc_statistics.csv"),
    row.names = FALSE
)

# Wykryte geny
p1 <- ggplot(
    qc,
    aes(x = time_label, y = nFeature_RNA)
) +
    geom_violin(
        fill = "lightblue",
        scale = "width",
        trim = TRUE
    ) +
    geom_boxplot(
        width = 0.12,
        outlier.shape = NA
    ) +
    facet_wrap(~ replicate, nrow = 1) +
    theme_bw() +
    labs(
        title = "Detected genes per cell",
        subtitle = "Comparison within biological replicates",
        x = "Treatment time",
        y = "Detected genes"
    )

ggsave(
    file.path(out_dir, "nFeature_by_replicate.png"),
    p1,
    width = 11,
    height = 6,
    dpi = 300
)

# Liczba UMI
p2 <- ggplot(
    qc,
    aes(x = time_label, y = nCount_RNA)
) +
    geom_violin(
        fill = "lightgreen",
        scale = "width",
        trim = TRUE
    ) +
    geom_boxplot(
        width = 0.12,
        outlier.shape = NA
    ) +
    facet_wrap(~ replicate, nrow = 1) +
    scale_y_log10() +
    theme_bw() +
    labs(
        title = "UMI counts per cell",
        subtitle = "Comparison within biological replicates",
        x = "Treatment time",
        y = "UMI counts (log10)"
    )

ggsave(
    file.path(out_dir, "nCount_by_replicate.png"),
    p2,
    width = 11,
    height = 6,
    dpi = 300
)

cat("\n===== REPLICATE QC STATISTICS =====\n")
print(summary_table)

cat("\n===== OUTPUT FILES =====\n")
print(list.files(out_dir))

