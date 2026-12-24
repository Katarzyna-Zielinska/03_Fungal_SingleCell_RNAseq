suppressPackageStartupMessages({
    library(ggplot2)
})

qc <- read.csv(
    "results/qc/cell_level_metrics.csv",
    stringsAsFactors = FALSE
)

qc$sample_id <- factor(qc$sample_id)

out_dir <- "results/qc/cell_distributions"
dir.create(out_dir, recursive = TRUE)

# 1. Zależność liczby UMI od liczby wykrytych genów
p1 <- ggplot(
    qc,
    aes(x = nCount_RNA, y = nFeature_RNA)
) +
    geom_point(alpha = 0.25, size = 0.35) +
    facet_wrap(~ sample_id, scales = "free") +
    theme_bw() +
    labs(
        title = "UMI counts versus detected genes",
        x = "UMI counts per cell",
        y = "Detected genes per cell"
    )

ggsave(
    file.path(out_dir, "umi_vs_features.png"),
    p1,
    width = 12,
    height = 8,
    dpi = 300
)

# 2. Rozkład liczby wykrytych genów
p2 <- ggplot(
    qc,
    aes(x = nFeature_RNA)
) +
    geom_histogram(
        bins = 60,
        fill = "steelblue",
        color = "white"
    ) +
    facet_wrap(~ sample_id, scales = "free_y") +
    theme_bw() +
    labs(
        title = "Distribution of detected genes",
        x = "Detected genes per cell",
        y = "Number of cells"
    )

ggsave(
    file.path(out_dir, "feature_distributions.png"),
    p2,
    width = 12,
    height = 8,
    dpi = 300
)

# 3. Rozkład liczby UMI
p3 <- ggplot(
    qc,
    aes(x = nCount_RNA)
) +
    geom_histogram(
        bins = 60,
        fill = "darkseagreen",
        color = "white"
    ) +
    facet_wrap(~ sample_id, scales = "free") +
    scale_x_log10() +
    theme_bw() +
    labs(
        title = "Distribution of UMI counts",
        x = "UMI counts per cell (log10)",
        y = "Number of cells"
    )

ggsave(
    file.path(out_dir, "umi_distributions.png"),
    p3,
    width = 12,
    height = 8,
    dpi = 300
)

cat("QC distribution plots created.\n")
print(list.files(out_dir))
