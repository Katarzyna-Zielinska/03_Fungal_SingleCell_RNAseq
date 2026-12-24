suppressPackageStartupMessages({
  library(Seurat)
  library(Matrix)
})

# ------------------------------------------------------------
# 1. Input and output paths
# ------------------------------------------------------------

input_files <- c(
  "results/normalization/replicate_1_normalized.rds",
  "results/normalization/replicate_2_normalized.rds"
)

output_dir <- file.path(
  "results",
  "ergosterol_expression",
  "ERG_expression_reproduced"
)

if (any(!file.exists(input_files))) {
  stop("One or more normalized Seurat objects are missing.")
}

if (dir.exists(output_dir)) {
  stop("Output directory already exists. No files were overwritten.")
}

# ------------------------------------------------------------
# 2. ERG gene mapping
# ------------------------------------------------------------

erg_mapping <- data.frame(
  input_gene_id = c(
    "orf19.406", "orf19.1591", "orf19.922",
    "orf19.7312", "orf19.6026", "orf19.1598",
    "orf19.3732", "orf19.4631", "orf19.2909",
    "orf19.3240", "orf19.2016", "orf19.767",
    "orf19.5379", "orf19.5178", "orf19.1631",
    "orf19.1570", "orf19.4606", "orf19.3616"
  ),
  gene_symbol = c(
    "ERG1", "ERG10", "ERG11",
    "ERG13", "ERG2", "ERG24",
    "ERG25", "ERG251", "ERG26",
    "ERG27", "ERG28", "ERG3",
    "ERG4", "ERG5", "ERG6",
    "ERG7", "ERG8", "ERG9"
  ),
  stringsAsFactors = FALSE
)

if (anyDuplicated(erg_mapping$input_gene_id) ||
    anyDuplicated(erg_mapping$gene_symbol)) {
  stop("ERG mapping contains duplicate identifiers or symbols.")
}

# ------------------------------------------------------------
# 3. Load normalized objects and calculate sample-level metrics
# ------------------------------------------------------------

results_list <- list()

for (file in input_files) {

  obj <- readRDS(file)
  metadata <- obj[[]]

  required_columns <- c(
    "sample_id", "condition", "time_hours", "replicate"
  )

  if (!all(required_columns %in% colnames(metadata))) {
    stop("Required metadata columns are missing in: ", file)
  }

  data_layers <- Layers(obj[["RNA"]])

  if (!"data" %in% data_layers) {
    stop("Normalized RNA data layer is missing in: ", file)
  }

  normalized <- LayerData(
    obj,
    assay = "RNA",
    layer = "data"
  )

  common_genes <- intersect(
    erg_mapping$input_gene_id,
    rownames(normalized)
  )

  if (length(common_genes) != nrow(erg_mapping)) {
    stop("One or more ERG genes are missing from normalized data.")
  }

  counts_layers <- Layers(obj[["RNA"]])
  counts_layers <- grep(
    "^counts\\.",
    counts_layers,
    value = TRUE
  )

  for (layer in counts_layers) {

    sample_id <- sub("^counts\\.", "", layer)

    cells <- rownames(metadata)[
      metadata$sample_id == sample_id
    ]

    if (length(cells) == 0) {
      stop("No metadata cells found for sample: ", sample_id)
    }

    if (!all(cells %in% colnames(normalized))) {
      stop("Normalized data does not contain all cells: ", sample_id)
    }

    raw_counts <- LayerData(
      obj,
      assay = "RNA",
      layer = layer
    )

    if (!all(cells %in% colnames(raw_counts))) {
      stop("Raw counts do not contain all sample cells: ", sample_id)
    }

    normalized_sample <- normalized[
      common_genes,
      cells,
      drop = FALSE
    ]

    counts_sample <- raw_counts[
      common_genes,
      cells,
      drop = FALSE
    ]

    sample_row <- metadata[cells[1], , drop = FALSE]

    for (i in seq_len(nrow(erg_mapping))) {

      gene_id <- erg_mapping$input_gene_id[i]
      gene_symbol <- erg_mapping$gene_symbol[i]

      expression_values <- as.numeric(
        normalized_sample[gene_id, ]
      )

      raw_values <- as.numeric(
        counts_sample[gene_id, ]
      )

      results_list[[length(results_list) + 1]] <- data.frame(
        replicate = as.integer(sample_row$replicate),
        sample_id = sample_id,
        condition = as.character(sample_row$condition),
        time_hours = as.numeric(sample_row$time_hours),
        gene_symbol = gene_symbol,
        input_gene_id = gene_id,
        n_cells = length(cells),
        mean_expression = mean(expression_values),
        median_expression = median(expression_values),
        percent_expressing = 100 * mean(raw_values > 0),
        stringsAsFactors = FALSE
      )
    }
  }
}

# ------------------------------------------------------------
# 4. Combine and validate results
# ------------------------------------------------------------

results <- do.call(rbind, results_list)
rownames(results) <- NULL

if (nrow(results) != 108) {
  stop("Expected 108 rows (18 genes x 6 samples); found: ", nrow(results))
}

if (length(unique(results$sample_id)) != 6) {
  stop("Expected exactly six biological samples.")
}

if (length(unique(results$gene_symbol)) != 18) {
  stop("Expected exactly 18 ERG genes.")
}

if (anyDuplicated(results[c("sample_id", "gene_symbol")])) {
  stop("Duplicate sample-gene combinations detected.")
}

if (any(!is.finite(results$mean_expression)) ||
    any(!is.finite(results$median_expression)) ||
    any(!is.finite(results$percent_expressing))) {
  stop("Non-finite expression values detected.")
}

# ------------------------------------------------------------
# 5. Save results
# ------------------------------------------------------------

dir.create(output_dir, recursive = TRUE)

write.table(
  results,
  file = file.path(
    output_dir,
    "ERG_expression_by_sample_and_timepoint.tsv"
  ),
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)

writeLines(
  capture.output(sessionInfo()),
  file.path(output_dir, "sessionInfo.txt")
)

cat("ERG expression analysis completed.\n")
cat("ERG genes:", length(unique(results$gene_symbol)), "\n")
cat("Samples:", length(unique(results$sample_id)), "\n")
cat("Rows:", nrow(results), "\n")
cat("Output directory:", output_dir, "\n")
