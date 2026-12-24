suppressPackageStartupMessages({
    library(Seurat)
    library(Matrix)
})

base_dir <- "data/processed/GSE154515"

samples <- data.frame(
    sample_id = c(
        "CA_FLC_CTRL_R1",
        "CA_FLC_15H_R1",
        "CA_FLC_3H_R1",
        "CA_FLC_CTRL_R2",
        "CA_FLC_15H_R2",
        "CA_FLC_3H_R2"
    ),
    organism = rep("Candida_albicans", 6),
    condition = c(
        "control", "fluconazole", "fluconazole",
        "control", "fluconazole", "fluconazole"
    ),
    time_hours = c(0, 1.5, 3, 0, 1.5, 3),
    replicate = c(1, 1, 1, 2, 2, 2),
    GSM = c(
        "GSM5379907", "GSM5379908", "GSM5379909",
        "GSM5379910", "GSM5379911", "GSM5379912"
    ),
    folder = c(
        "CA_fluconazole_rep1_ctrl",
        "CA_fluconazole_rep1_1-5hr",
        "CA_fluconazole_rep1_3hr",
        "CA_fluconazole_rep2_ctrl",
        "CA_fluconazole_rep2_1-5hr",
        "CA_fluconazole_rep2_3hr"
    ),
    stringsAsFactors = FALSE
)

objects <- list()

for (i in seq_len(nrow(samples))) {
    s <- samples[i, ]
    sample_dir <- file.path(base_dir, s$folder)

    message("Importing ", s$sample_id, " ...")

    counts <- ReadMtx(
        mtx = file.path(sample_dir, "matrix.mtx"),
        cells = file.path(sample_dir, "barcodes.tsv"),
        features = file.path(sample_dir, "genes.tsv"),
        feature.column = 1,
        cell.column = 1,
        feature.sep = "\t",
        cell.sep = "\t",
        unique.features = FALSE
    )

    obj <- CreateSeuratObject(
        counts = counts,
        project = s$sample_id,
        min.cells = 0,
        min.features = 0
    )

    obj <- RenameCells(obj, add.cell.id = s$GSM)

    obj$sample_id <- s$sample_id
    obj$organism <- s$organism
    obj$condition <- s$condition
    obj$time_hours <- s$time_hours
    obj$replicate <- s$replicate
    obj$GSM <- s$GSM

    objects[[s$sample_id]] <- obj

    message(
        "  Genes: ", nrow(obj),
        " | Cells: ", ncol(obj)
    )
}

message("Merging six sample objects ...")

combined <- merge(
    x = objects[[1]],
    y = objects[-1],
    project = "GSE154515_Candida_albicans"
)

qc <- data.frame(
    cell = colnames(combined),
    sample_id = combined$sample_id,
    condition = combined$condition,
    time_hours = combined$time_hours,
    replicate = combined$replicate,
    nFeature_RNA = combined$nFeature_RNA,
    nCount_RNA = combined$nCount_RNA
)

qc_summary <- aggregate(
    cbind(nFeature_RNA, nCount_RNA) ~ sample_id + condition +
        time_hours + replicate,
    data = qc,
    FUN = function(x) c(
        median = median(x),
        mean = mean(x),
        min = min(x),
        max = max(x)
    )
)

dir.create("results/qc", recursive = TRUE, showWarnings = FALSE)
dir.create("results/filtered", recursive = TRUE, showWarnings = FALSE)

saveRDS(
    combined,
    "results/qc/seurat_unfiltered.rds"
)

write.csv(
    qc,
    "results/qc/cell_level_metrics.csv",
    row.names = FALSE
)

write.csv(
    qc_summary,
    "results/qc/sample_qc_summary.csv",
    row.names = FALSE
)

message("\n===== IMPORT SUMMARY =====")
print(combined)
message("\n===== CELLS PER SAMPLE =====")
print(table(combined$sample_id))
message("\n===== CELLS PER CONDITION =====")
print(table(combined$condition, combined$time_hours))
message("\nSaved unfiltered Seurat object and QC tables.")
