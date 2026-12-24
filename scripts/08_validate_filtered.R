suppressPackageStartupMessages({
    library(Seurat)
})

files <- c(
    "results/filtered/replicate_1_filtered.rds",
    "results/filtered/replicate_2_filtered.rds"
)

objects <- lapply(files, readRDS)

all_metadata <- do.call(
    rbind,
    lapply(objects, function(x) {
        x[[]]
    })
)

validation <- aggregate(
    nFeature_RNA ~ sample_id + condition + time_hours + replicate,
    data = all_metadata,
    FUN = length
)

names(validation)[5] <- "retained_cells"

validation$min_features <- vapply(
    validation$sample_id,
    function(s) {
        min(all_metadata$nFeature_RNA[
            all_metadata$sample_id == s
        ])
    },
    numeric(1)
)

validation$max_features <- vapply(
    validation$sample_id,
    function(s) {
        max(all_metadata$nFeature_RNA[
            all_metadata$sample_id == s
        ])
    },
    numeric(1)
)

validation$unique_cells <- !duplicated(
    rownames(all_metadata)
)[match(
    validation$sample_id,
    all_metadata$sample_id
)]

write.csv(
    validation,
    "results/filtered/post_filter_validation.csv",
    row.names = FALSE
)

cat("\n===== POST-FILTER VALIDATION =====\n")
print(validation, row.names = FALSE)

cat("\n===== FILTER CRITERIA =====\n")
cat(
    "All cells within 200-2000 genes:",
    all(
        all_metadata$nFeature_RNA >= 200 &
        all_metadata$nFeature_RNA <= 2000
    ),
    "\n"
)

cat(
    "Unique cell identifiers:",
    !anyDuplicated(rownames(all_metadata)),
    "\n"
)

cat(
    "Replicate labels preserved:",
    all(c(1, 2) %in% unique(all_metadata$replicate)),
    "\n"
)

cat("\nTotal retained cells:", nrow(all_metadata), "\n")
