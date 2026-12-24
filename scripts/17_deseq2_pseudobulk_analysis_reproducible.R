# Project 3: Candida albicans single-cell RNA-seq pilot
# Pseudobulk differential expression analysis using DESeq2
#
# Input:
#   results/ergosterol_expression/pseudobulk/pseudobulk_raw_counts.tsv
#   results/ergosterol_expression/pseudobulk/pseudobulk_sample_metadata.tsv
#
# Design:
#   ~ replicate + timepoint
#
# Contrasts:
#   1.5h vs control
#   3h vs control
#
# Run from the project root:
#   Rscript scripts/17_deseq2_pseudobulk_analysis.R

suppressPackageStartupMessages({
  library(DESeq2)
})

cat("DESeq2 version:", as.character(packageVersion("DESeq2")), "\n")

counts_file <- file.path(
  "results", "ergosterol_expression", "pseudobulk",
  "pseudobulk_raw_counts.tsv"
)

metadata_file <- file.path(
  "results", "ergosterol_expression", "pseudobulk",
  "pseudobulk_sample_metadata.tsv"
)

output_dir <- file.path(
  "results", "ergosterol_expression", "DESeq2",
  "reproduced_deseq2_alpha005"
)

if (!file.exists(counts_file)) {
  stop("Missing pseudobulk count matrix: ", counts_file)
}

if (!file.exists(metadata_file)) {
  stop("Missing sample metadata: ", metadata_file)
}

if (dir.exists(output_dir)) {
  stop(
    "Output directory already exists. ",
    "No files were overwritten: ", output_dir
  )
}

counts_df <- read.delim(
  counts_file,
  check.names = FALSE,
  stringsAsFactors = FALSE
)

metadata <- read.delim(
  metadata_file,
  check.names = FALSE,
  stringsAsFactors = FALSE
)

if (!"gene_id" %in% colnames(counts_df)) {
  stop("The count matrix must contain a gene_id column.")
}

if (!"sample_id" %in% colnames(metadata)) {
  stop("Metadata must contain a sample_id column.")
}

rownames(counts_df) <- counts_df$gene_id
counts_df$gene_id <- NULL

if (!all(metadata$sample_id %in% colnames(counts_df))) {
  stop("Some metadata sample IDs are missing from the count matrix.")
}

counts_df <- counts_df[, metadata$sample_id, drop = FALSE]

count_matrix <- as.matrix(counts_df)

if (anyNA(count_matrix) || any(count_matrix < 0)) {
  stop("Counts contain missing or negative values.")
}

if (any(count_matrix != floor(count_matrix))) {
  stop("DESeq2 input must contain integer counts.")
}

storage.mode(count_matrix) <- "integer"

metadata <- as.data.frame(metadata)
rownames(metadata) <- metadata$sample_id

metadata$replicate <- factor(metadata$replicate)
# Derive the timepoint factor from the original time_hours metadata column.
if (!"timepoint" %in% colnames(metadata)) {
  if (!"time_hours" %in% colnames(metadata)) {
    stop("Metadata must contain either timepoint or time_hours.")
  }

  metadata$timepoint <- ifelse(
    metadata$time_hours == 0, "control",
    ifelse(metadata$time_hours == 1.5, "1.5h",
           ifelse(metadata$time_hours == 3, "3h", NA))
  )
}

metadata$timepoint <- factor(
  metadata$timepoint,
  levels = c("control", "1.5h", "3h")
)

if (anyNA(metadata$timepoint)) {
  stop("Unexpected timepoint value in sample metadata.")
}

if (!identical(colnames(count_matrix), rownames(metadata))) {
  stop("Count matrix and metadata sample order do not match.")
}

# Apply the original minimum total-count filter.
keep <- rowSums(count_matrix) >= 10
count_matrix_filtered <- count_matrix[keep, , drop = FALSE]

cat("Genes before filtering:", nrow(count_matrix), "\n")
cat("Genes retained:", nrow(count_matrix_filtered), "\n")
cat("Genes removed:", sum(!keep), "\n")
cat("Samples:", ncol(count_matrix_filtered), "\n")

dds <- DESeqDataSetFromMatrix(
  countData = count_matrix_filtered,
  colData = metadata,
  design = ~ replicate + timepoint
)

dds$timepoint <- relevel(dds$timepoint, ref = "control")

dds <- DESeq(dds)

res_15h <- results(
  dds,
  contrast = c("timepoint", "1.5h", "control"),
  alpha = 0.05
)

res_3h <- results(
  dds,
  contrast = c("timepoint", "3h", "control"),
  alpha = 0.05
)

dir.create(output_dir, recursive = TRUE)

write_result <- function(result, filename) {
  result_df <- as.data.frame(result)
  result_df$gene_id <- rownames(result_df)
  result_df <- result_df[, c("gene_id", setdiff(
    colnames(result_df), "gene_id"
  ))]

  write.table(
    result_df,
    file = file.path(output_dir, filename),
    sep = "\t",
    quote = FALSE,
    row.names = FALSE
  )
}

write_result(res_15h, "DESeq2_1.5h_vs_control.tsv")
write_result(res_3h, "DESeq2_3h_vs_control.tsv")

write.table(
  data.frame(
    sample_id = colnames(dds),
    size_factor = sizeFactors(dds)
  ),
  file = file.path(output_dir, "DESeq2_size_factors.tsv"),
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)

saveRDS(dds, file.path(output_dir, "DESeq2_object.rds"))

summary_file <- file.path(output_dir, "DESeq2_model_summary.txt")

sink(summary_file)
cat("DESeq2 version:", as.character(packageVersion("DESeq2")), "\n")
cat("Design: ~ replicate + timepoint\n")
cat("Genes tested:", nrow(dds), "\n")
cat("Samples:", ncol(dds), "\n\n")
cat("1.5h vs control\n")
print(summary(res_15h))
cat("\n3h vs control\n")
print(summary(res_3h))
cat("\nModel coefficients\n")
print(resultsNames(dds))
sink()

writeLines(
  capture.output(sessionInfo()),
  file.path(output_dir, "sessionInfo.txt")
)

cat("\nAnalysis completed.\n")
cat("Results directory:", output_dir, "\n")
