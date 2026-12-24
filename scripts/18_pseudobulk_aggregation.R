suppressPackageStartupMessages({
  library(Seurat)
  library(Matrix)
})

# ------------------------------------------------------------
# 1. Input and output paths
# ------------------------------------------------------------

input_files <- c(
  "results/filtered/replicate_1_filtered.rds",
  "results/filtered/replicate_2_filtered.rds"
)

output_dir <- file.path(
  "results",
  "ergosterol_expression",
  "pseudobulk_reproduced"
)

if (any(!file.exists(input_files))) {
  stop("One or more filtered Seurat objects are missing.")
}

if (dir.exists(output_dir)) {
  stop("Output directory already exists. No files were overwritten.")
}

# ------------------------------------------------------------
# 2. Load Seurat objects
# ------------------------------------------------------------

objects <- lapply(input_files, readRDS)

# ------------------------------------------------------------
# 3. Aggregate raw counts by biological sample
# ------------------------------------------------------------

pseudobulk_list <- list()
metadata_list <- list()

for (obj in objects) {

  sample_metadata <- obj[[]]

  if (!all(c(
    "sample_id", "replicate", "condition", "time_hours"
  ) %in% colnames(sample_metadata))) {
    stop("Required sample metadata columns are missing.")
  }

  sample_ids <- unique(as.character(sample_metadata$sample_id))

  for (sample_id in sample_ids) {

    cells <- rownames(sample_metadata)[
      sample_metadata$sample_id == sample_id
    ]

    count_layers <- grep(
      "^counts\\.",
      Layers(obj[["RNA"]]),
      value = TRUE
    )

    expected_layer <- paste0("counts.", sample_id)

    if (!expected_layer %in% count_layers) {
      stop("Missing raw count layer: ", expected_layer)
    }

    counts <- LayerData(
      obj,
      assay = "RNA",
      layer = expected_layer
    )

    if (!setequal(colnames(counts), cells)) {
      stop("Cell mismatch in sample: ", sample_id)
    }

    counts <- counts[, cells, drop = FALSE]

    pseudobulk_counts <- Matrix::rowSums(counts)

    pseudobulk_list[[sample_id]] <- pseudobulk_counts

    sample_row <- sample_metadata[cells[1], , drop = FALSE]

    metadata_list[[sample_id]] <- data.frame(
      sample_id = sample_id,
      replicate = as.integer(sample_row$replicate),
      condition = as.character(sample_row$condition),
      time_hours = as.numeric(sample_row$time_hours),
      n_cells = length(cells),
      total_UMI = sum(pseudobulk_counts),
      stringsAsFactors = FALSE
    )
  }
}

# ------------------------------------------------------------
# 4. Build pseudobulk count matrix
# ------------------------------------------------------------

if (anyDuplicated(names(pseudobulk_list))) {
  stop("Duplicate sample IDs detected.")
}

all_genes <- names(pseudobulk_list[[1]])

if (!all(vapply(
  pseudobulk_list,
  function(x) setequal(names(x), all_genes),
  logical(1)
))) {
  stop("Gene sets differ between samples.")
}

count_matrix <- do.call(
  cbind,
  lapply(pseudobulk_list, function(x) x[all_genes])
)

rownames(count_matrix) <- all_genes
storage.mode(count_matrix) <- "integer"

metadata <- do.call(rbind, metadata_list)
rownames(metadata) <- NULL

# ------------------------------------------------------------
# 5. Validate count matrix and metadata
# ------------------------------------------------------------

if (ncol(count_matrix) != nrow(metadata)) {
  stop("Count matrix and metadata dimensions do not match.")
}

if (!identical(
  colnames(count_matrix),
  metadata$sample_id
)) {
  stop("Count matrix and metadata sample order do not match.")
}

if (any(count_matrix < 0)) {
  stop("Negative counts detected.")
}

if (any(count_matrix != floor(count_matrix))) {
  stop("Non-integer counts detected.")
}

# ------------------------------------------------------------
# 6. Save outputs
# ------------------------------------------------------------

dir.create(output_dir, recursive = TRUE)

counts_df <- data.frame(
  gene_id = rownames(count_matrix),
  count_matrix,
  check.names = FALSE
)

write.table(
  counts_df,
  file = file.path(output_dir, "pseudobulk_raw_counts.tsv"),
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)

write.table(
  metadata,
  file = file.path(output_dir, "pseudobulk_sample_metadata.tsv"),
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)

writeLines(
  capture.output(sessionInfo()),
  file.path(output_dir, "sessionInfo.txt")
)

cat("Pseudobulk aggregation completed.\n")
cat("Genes:", nrow(count_matrix), "\n")
cat("Samples:", ncol(count_matrix), "\n")
cat("Total cells:", sum(metadata$n_cells), "\n")
cat("Total UMI:", sum(count_matrix), "\n")
cat("Output directory:", output_dir, "\n")
