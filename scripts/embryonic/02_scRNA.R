library(Seurat)
library(dplyr)
library(patchwork)
library(ggplot2)
library(clustree)

set.seed(123)
data_dir <- "../../data/embryonic/"
fig_dir  <- "../../results/01_embryonic"

combined <- readRDS(file.path(data_dir, "combined_embryonic.rds"))

combined <- NormalizeData(combined)
combined <- FindVariableFeatures(combined, selection.method = "vst", nfeatures = 2000)
combined <- ScaleData(combined)
combined <- RunPCA(combined, features = VariableFeatures(combined))

pca_plot <- DimPlot(combined, reduction = "pca")

ggsave(
  filename = file.path(fig_dir, "embryonic_PCA.png"),
  plot = pca_plot,
  width = 8,
  height = 6,
  dpi = 300
)

# Elbow plot
elbow_plot <- ElbowPlot(combined, ndims = 50)

ggsave(
  filename = file.path(fig_dir, "embryonic_ElbowPlot.png"),
  plot = elbow_plot,
  width = 8,
  height = 6,
  dpi = 300
)

pcs_to_use <- 1:15

combined <- FindNeighbors(combined, dims = pcs_to_use)
resolutions <- seq(0.1, 0.8, 0.1)

combined <- FindClusters(
  combined,
  resolution = resolutions,
  algorithm = 4
)

# Check number of clusters at each resolution
sapply(resolutions, function(res) {
  length(unique(combined[[paste0("RNA_snn_res.", res)]][, 1]))
})

clust <- clustree(
  combined,
  prefix = "RNA_snn_res."
)

clust

ggsave(
  file.path(fig_dir, "cluster_tree.png"),
  clust,
  width = 18,
  height = 12,
  dpi = 300,
  bg = "white"
)

combined <- RunUMAP(combined, dims = pcs_to_use)

umap_list <- lapply(resolutions, function(res) {
  
  DimPlot(
    combined,
    reduction = "umap",
    group.by = paste0("RNA_snn_res.", res),
    label = TRUE,
    repel = TRUE
  ) +
    ggtitle(paste("Resolution", res))
})

combined_umap <- wrap_plots(
  umap_list,
  ncol = 3
)

combined_umap

ggsave(
  file.path(fig_dir, "umap_resolutions.png"),
  combined_umap,
  width = 18,
  height = 12,
  dpi = 300,
  bg = "white"
)

# Choose final resolution
chosen_resolution <- 0.4

Idents(combined) <- "RNA_snn_res.0.4"

# Final UMAP
umap_full <- DimPlot(
  combined,
  reduction = "umap",
  label = TRUE,
  repel = TRUE
)

umap_day <- DimPlot(
  combined,
  reduction = "umap",
  group.by = "embryonic_day"
)

umap_full
umap_day

saveRDS(
  combined,
  file.path(data_dir, "combined_processed_res0.4_umap.rds")
)


ggsave(
  file.path(fig_dir, "umap_res0.4_clusters.png"),
  umap_full,
  width = 8,
  height = 6,
  dpi = 300,
  bg = "white"
)

ggsave(
  file.path(fig_dir, "umap_embryonic_day.png"),
  umap_day,
  width = 8,
  height = 6,
  dpi = 300,
  bg = "white"
)

markers <- FindAllMarkers(
  combined,
  only.pos = TRUE,
  min.pct = 0.25,
  logfc.threshold = 0.25
)

saveRDS(
  markers,
  file.path(data_dir, "markers_res0.4.rds")
)

write.csv(
  markers,
  file.path(data_dir, "markers_res0.4.csv"),
  row.names = FALSE
)

top_markers <- markers %>%
  group_by(cluster) %>%
  slice_max(avg_log2FC, n = 10)

write.csv(
  top_markers,
  file.path(data_dir, "top10_markers_res0.4.csv"),
  row.names = FALSE
)

markers <- readRDS(file.path(data_dir, "markers_res0.4.rds"))
combiend <-readRDS(file.path(data_dir, "combined_processed_res0.4_umap.rds"))

marker_genes <- list(
  "Cluster 1"  = c("Hoxd13", "Chodl"),
  "Cluster 2"  = c("Snai1", "Id1"),
  "Cluster 3"  = c("Kif2c", "Ccnb1"),
  "Cluster 4"  = c("Rspo3", "Cited1"),
  "Cluster 5"  = c("Kcnj8", "Clec3b"),
  "Cluster 6"  = c("Acta1", "Myl1"),
  "Cluster 7"  = c("Nusap1", "Aurkb"),
  "Cluster 8"  = c("Sox6", "Matn4"),
  "Cluster 9"  = c("Rspo1", "Pax1"),
  "Cluster 10" = c("Comp", "Col11a2"),
  "Cluster 11" = c("Tnmd", "Thbs4"),
  "Cluster 12" = c("Col7a1", "Thy1"),
  "Cluster 13" = c("Dsc1", "Krt17")
)

DotPlot(
 combiend,
  features = marker_genes,
  group.by = "seurat_clusters"
) +
  RotatedAxis()
