# EXP3 – Single-cell RNA-seq analysis

## Dataset
- Samples: exp3s1, exp3s2
- Species: Saccharomyces cerevisiae
- Reference gene set: 6420 genes
- Analysis performed separately for each sample.

## Results

| Metric | exp3s1 | exp3s2 |
|---|---:|---:|
| Cells | 5134 | 6835 |
| Genes | 6420 | 6420 |
| Highly variable genes | 2000 | 2000 |
| Leiden clusters (resolution 0.6) | 6 | 7 |
| Detected positive markers | 168 | 225 |

## Methods
- Existing normalized expression data were reused.
- Highly variable genes were reused.
- Scaling was performed on the 2000 HVGs.
- PCA was calculated using 30 components.
- UMAP was calculated using the first 20 PCs.
- Leiden clustering was performed at resolution 0.6.
- Positive cluster markers were identified using FindAllMarkers.

## Output files
- exp3s1_Seurat_final.rds
- exp3s2_Seurat_final.rds
- exp3s1_PCA_coordinates.csv
- exp3s2_PCA_coordinates.csv
- exp3s1_UMAP_coordinates.csv
- exp3s2_UMAP_coordinates.csv
- exp3s1_clusters.csv
- exp3s2_clusters.csv
- exp3s1_markers.csv
- exp3s2_markers.csv
- exp3s1_UMAP_clusters.png
- exp3s2_UMAP_clusters.png

## Limitations
- The mapping of exp3s1 and exp3s2 to the reported sampling time points has not been established.
- Samples were analyzed separately.
- Cluster identities require biological interpretation and should not be assigned based only on clustering.
- The number of detected markers does not by itself establish biological significance.

## Status
PCA, UMAP, Leiden clustering and marker detection completed for both samples.
