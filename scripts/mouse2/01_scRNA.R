# ============================================================
# MOUSE MESENCHYMAL ANALYSIS
# UNCORRECTED vs HARMONY INTEGRATION
# ============================================================

library(Seurat)
library(dplyr)
library(patchwork)
library(ggplot2)
library(clustree)
library(harmony)
library(presto)

set.seed(123)


# ============================================================
# 1. DIRECTORIES
# ============================================================

data_dir <- "../../data"
fig_dir  <- "../../results/01_mouse_updated"

dir.create(
  fig_dir,
  recursive = TRUE,
  showWarnings = FALSE
)


# ============================================================
# 2. LOAD DATA
# ============================================================

combined <- readRDS(
  file.path(
    data_dir,
    "combined_singlets_counts_only.rds"
  )
)

# Check metadata
head(combined@meta.data)

# Check conditions
table(combined$condition)

# Confirm library/condition relationship
table(
  combined$orig.ident,
  combined$condition
)


# ============================================================
# 3. NORMALIZATION
# ============================================================

combined <- NormalizeData(
  combined
)


# ============================================================
# 4. VARIABLE FEATURES
# ============================================================

combined <- FindVariableFeatures(
  combined,
  selection.method = "vst",
  nfeatures = 2000
)


# ============================================================
# 5. SCALE DATA
# ============================================================

combined <- ScaleData(
  combined
)


# ============================================================
# 6. PCA
# ============================================================

combined <- RunPCA(
  combined,
  features = VariableFeatures(combined),
  npcs = 50
)


# ============================================================
# 7. PCA FIGURES
# ============================================================

p_pca <- DimPlot(
  combined,
  reduction = "pca",
  group.by = "condition"
) +
  ggtitle("PCA by Condition") +
  theme_classic()

p_pca

ggsave(
  file.path(
    fig_dir,
    "PCA_by_condition.png"
  ),
  p_pca,
  width = 7,
  height = 5,
  dpi = 300
)


p_elbow <- ElbowPlot(
  combined,
  ndims = 50
)

p_elbow

ggsave(
  file.path(
    fig_dir,
    "ElbowPlot.png"
  ),
  p_elbow,
  width = 7,
  height = 5,
  dpi = 300
)


# ============================================================
# 8. PCA DIMENSIONS
# ============================================================

pcs_to_use <- 1:20


# ============================================================
# ============================================================
# 9. UNCORRECTED ANALYSIS
# ============================================================
# ============================================================

combined_uncorrected <- combined


# ------------------------------------------------------------
# Neighbors using PCA
# ------------------------------------------------------------

combined_uncorrected <- FindNeighbors(
  combined_uncorrected,
  reduction = "pca",
  dims = pcs_to_use
)


# ------------------------------------------------------------
# Multiple resolutions
# ------------------------------------------------------------

resolutions <- seq(
  0.1,
  0.8,
  0.1
)

combined_uncorrected <- FindClusters(
  combined_uncorrected,
  resolution = resolutions,
  algorithm = 4
)


# ============================================================
# NUMBER OF CLUSTERS AT EACH RESOLUTION
# ============================================================

uncorrected_cluster_numbers <- sapply(
  resolutions,
  function(res) {
    
    cluster_col <- paste0(
      "RNA_snn_res.",
      res
    )
    
    length(
      unique(
        combined_uncorrected[[cluster_col]][, 1]
      )
    )
  }
)

uncorrected_cluster_summary <- data.frame(
  resolution = resolutions,
  number_of_clusters = uncorrected_cluster_numbers
)

print(uncorrected_cluster_summary)

write.csv(
  uncorrected_cluster_summary,
  file.path(
    fig_dir,
    "uncorrected_cluster_numbers.csv"
  ),
  row.names = FALSE
)

# ------------------------------------------------------------
# UMAP using PCA
# ------------------------------------------------------------

combined_uncorrected <- RunUMAP(
  combined_uncorrected,
  reduction = "pca",
  dims = pcs_to_use
)


# ------------------------------------------------------------
# UMAP by resolution
# ------------------------------------------------------------

uncorrected_umap_list <- lapply(
  resolutions,
  function(res) {
    
    DimPlot(
      combined_uncorrected,
      reduction = "umap",
      group.by = paste0(
        "RNA_snn_res.",
        res
      ),
      label = TRUE,
      repel = TRUE
    ) +
      ggtitle(
        paste(
          "Uncorrected - Resolution",
          res
        )
      ) +
      theme_classic()
  }
)

uncorrected_umap <- wrap_plots(
  uncorrected_umap_list,
  ncol = 3
)

uncorrected_umap

ggsave(
  file.path(
    fig_dir,
    "uncorrected_umap_resolutions.png"
  ),
  uncorrected_umap,
  width = 18,
  height = 12,
  dpi = 300
)


# ------------------------------------------------------------
# Clustree
# ------------------------------------------------------------

uncorrected_clustree <- clustree(
  combined_uncorrected,
  prefix = "RNA_snn_res."
)

uncorrected_clustree

ggsave(
  file.path(
    fig_dir,
    "uncorrected_clustree.png"
  ),
  uncorrected_clustree,
  width = 18,
  height = 12,
  dpi = 300
)


# ------------------------------------------------------------
# Save uncorrected object
# ------------------------------------------------------------

saveRDS(
  combined_uncorrected,
  file.path(
    data_dir,
    "combined_uncorrected_resolutions.rds"
  )
)


# ============================================================
# ============================================================
# 10. HARMONY INTEGRATION
# ============================================================
# ============================================================

combined_corrected <- combined


# IMPORTANT:
# condition and orig.ident are completely confounded.
#
# Therefore this is an exploratory integration/sensitivity
# analysis rather than definitive batch correction.

combined_corrected <- RunHarmony(
  combined_corrected,
  group.by.vars = "condition",
  dims.use = pcs_to_use
)


# ============================================================
# 11. HARMONY EMBEDDING
# ============================================================

p_harmony <- DimPlot(
  combined_corrected,
  reduction = "harmony",
  group.by = "condition"
) +
  ggtitle(
    "Harmony Embedding by Condition"
  ) +
  theme_classic()

p_harmony

ggsave(
  file.path(
    fig_dir,
    "Harmony_by_condition.png"
  ),
  p_harmony,
  width = 7,
  height = 5,
  dpi = 300
)


# ============================================================
# 12. HARMONY CLUSTERING
# ============================================================

combined_corrected <- FindNeighbors(
  combined_corrected,
  reduction = "harmony",
  dims = pcs_to_use
)


combined_corrected <- FindClusters(
  combined_corrected,
  resolution = resolutions,
  algorithm = 4
)


# ============================================================
# HARMONY CLUSTER COUNTS
# ============================================================

harmony_cluster_numbers <- sapply(
  resolutions,
  function(res) {
    
    cluster_col <- paste0(
      "RNA_snn_res.",
      res
    )
    
    length(
      unique(
        combined_corrected[[cluster_col]][, 1]
      )
    )
  }
)

harmony_cluster_summary <- data.frame(
  resolution = resolutions,
  number_of_clusters = harmony_cluster_numbers
)

print(harmony_cluster_summary)

write.csv(
  harmony_cluster_summary,
  file.path(
    fig_dir,
    "harmony_cluster_numbers.csv"
  ),
  row.names = FALSE
)


# ============================================================
# 14. HARMONY UMAP
# ============================================================

combined_corrected <- RunUMAP(
  combined_corrected,
  reduction = "harmony",
  dims = pcs_to_use
)


# ============================================================
# 15. HARMONY UMAP BY RESOLUTION
# ============================================================

harmony_umap_list <- lapply(
  resolutions,
  function(res) {
    
    DimPlot(
      combined_corrected,
      reduction = "umap",
      group.by = paste0(
        "RNA_snn_res.",
        res
      ),
      label = TRUE,
      repel = TRUE
    ) +
      ggtitle(
        paste(
          "Harmony - Resolution",
          res
        )
      ) +
      theme_classic()
  }
)

harmony_umap <- wrap_plots(
  harmony_umap_list,
  ncol = 3
)

harmony_umap

ggsave(
  file.path(
    fig_dir,
    "harmony_umap_resolutions.png"
  ),
  harmony_umap,
  width = 18,
  height = 12,
  dpi = 300
)


# ============================================================
# 16. HARMONY CLUSTREE
# ============================================================

harmony_clustree <- clustree(
  combined_corrected,
  prefix = "RNA_snn_res."
)

harmony_clustree

ggsave(
  file.path(
    fig_dir,
    "harmony_clustree.png"
  ),
  harmony_clustree,
  width = 18,
  height = 12,
  dpi = 300
)


# ============================================================
# 17. FINAL HARMONY UMAPS AT 0.5
# ============================================================

Idents(combined_corrected) <- "RNA_snn_res.0.5"


harmony_umap_cluster <- DimPlot(
  combined_corrected,
  reduction = "umap",
  label = TRUE,
  repel = TRUE
) +
  ggtitle(
    "Harmony UMAP - Resolution 0.5"
  ) +
  theme_classic()


harmony_umap_condition <- DimPlot(
  combined_corrected,
  reduction = "umap",
  group.by = "condition"
) +
  ggtitle(
    "Harmony UMAP by Condition"
  ) +
  theme_classic()


harmony_umap_cluster
harmony_umap_condition


ggsave(
  file.path(
    fig_dir,
    "harmony_umap_cluster_res0.5.png"
  ),
  harmony_umap_cluster,
  width = 8,
  height = 6,
  dpi = 300
)


ggsave(
  file.path(
    fig_dir,
    "harmony_umap_condition.png"
  ),
  harmony_umap_condition,
  width = 8,
  height = 6,
  dpi = 300
)


# ============================================================
# ============================================================
# 18. DIRECT COMPARISON: CONDITION
# ============================================================
# ============================================================

uncorrected_condition <- DimPlot(
  combined_uncorrected,
  reduction = "umap",
  group.by = "condition"
) +
  ggtitle(
    "Uncorrected"
  ) +
  theme_classic()


harmony_condition <- DimPlot(
  combined_corrected,
  reduction = "umap",
  group.by = "condition"
) +
  ggtitle(
    "Harmony"
  ) +
  theme_classic()


comparison_condition <-
  uncorrected_condition +
  harmony_condition

comparison_condition


ggsave(
  file.path(
    fig_dir,
    "UMAP_condition_uncorrected_vs_harmony.png"
  ),
  comparison_condition,
  width = 14,
  height = 5,
  dpi = 300
)


# ============================================================
# 19. DIRECT COMPARISON: CLUSTERS
# ============================================================

Idents(combined_uncorrected) <- "RNA_snn_res.0.5"
Idents(combined_corrected) <- "RNA_snn_res.0.5"


uncorrected_cluster <- DimPlot(
  combined_uncorrected,
  reduction = "umap",
  label = TRUE,
  repel = TRUE
) +
  ggtitle(
    "Uncorrected"
  ) +
  theme_classic()


harmony_cluster <- DimPlot(
  combined_corrected,
  reduction = "umap",
  label = TRUE,
  repel = TRUE
) +
  ggtitle(
    "Harmony"
  ) +
  theme_classic()


comparison_cluster <-
  uncorrected_cluster +
  harmony_cluster

comparison_cluster


ggsave(
  file.path(
    fig_dir,
    "UMAP_cluster_uncorrected_vs_harmony.png"
  ),
  comparison_cluster,
  width = 14,
  height = 5,
  dpi = 300
)


# ============================================================
# ============================================================
# MARKERS - UNCORRECTED
# ============================================================

uncorrected_marker_results <- list()

for (res in resolutions) {
  
  message(
    "Finding UNCORRECTED markers at resolution: ",
    res
  )
  
  Idents(combined_uncorrected) <- paste0(
    "RNA_snn_res.",
    res
  )
  
  markers_res <- FindAllMarkers(
    combined_uncorrected,
    only.pos = TRUE,
    min.pct = 0.25,
    logfc.threshold = 0.25,
    test.use = "wilcox"
  )
  
  # Store results
  uncorrected_marker_results[[as.character(res)]] <- markers_res
  
  # Save full marker table
  write.csv(
    markers_res,
    file.path(
      fig_dir,
      paste0(
        "uncorrected_markers_res",
        res,
        ".csv"
      )
    ),
    row.names = FALSE
  )
  
  saveRDS(
    markers_res,
    file.path(
      data_dir,
      paste0(
        "uncorrected_markers_res",
        res,
        ".rds"
      )
    )
  )
  
  # Top 10 markers per cluster
  top_markers <- markers_res %>%
    group_by(cluster) %>%
    slice_max(
      order_by = avg_log2FC,
      n = 10
    ) %>%
    ungroup()
  
  write.csv(
    top_markers,
    file.path(
      fig_dir,
      paste0(
        "uncorrected_top10_markers_res",
        res,
        ".csv"
      )
    ),
    row.names = FALSE
  )
}

# ============================================================
# ============================================================
# 21. MARKERS - HARMONY
# ============================================================
# ============================================================

harmony_marker_results <- list()


for (res in resolutions) {
  
  message(
    "Finding HARMONY markers at resolution: ",
    res
  )
  
  Idents(combined_corrected) <- paste0(
    "RNA_snn_res.",
    res
  )
  
  markers_res <- FindAllMarkers(
    combined_corrected,
    only.pos = TRUE,
    min.pct = 0.25,
    logfc.threshold = 0.25,
    test.use = "wilcox"
  )
  
  harmony_marker_results[[as.character(res)]] <- markers_res
  
  
  # Full marker table
  write.csv(
    markers_res,
    file.path(
      fig_dir,
      paste0(
        "harmony_markers_res",
        res,
        ".csv"
      )
    ),
    row.names = FALSE
  )
  
  
  saveRDS(
    markers_res,
    file.path(
      data_dir,
      paste0(
        "harmony_markers_res",
        res,
        ".rds"
      )
    )
  )
  
  
  # Top 10
  top_markers <- markers_res %>%
    group_by(cluster) %>%
    slice_max(
      order_by = avg_log2FC,
      n = 10
    ) %>%
    ungroup()
  
  
  write.csv(
    top_markers,
    file.path(
      fig_dir,
      paste0(
        "harmony_top10_markers_res",
        res,
        ".csv"
      )
    ),
    row.names = FALSE
  )
}


# ============================================================
# ============================================================
# 22. SAVE FINAL OBJECTS
# ============================================================
# ============================================================

saveRDS(
  combined_uncorrected,
  file.path(
    data_dir,
    "combined_uncorrected_final.rds"
  )
)


saveRDS(
  combined_corrected,
  file.path(
    data_dir,
    "combined_harmony_final.rds"
  )
)


# ============================================================
# 23. FINAL MARKER OBJECTS
# ============================================================

saveRDS(
  uncorrected_marker_results,
  file.path(
    data_dir,
    "uncorrected_marker_results_all_resolutions.rds"
  )
)


saveRDS(
  harmony_marker_results,
  file.path(
    data_dir,
    "harmony_marker_results_all_resolutions.rds"
  )
)


# ============================================================
# 24. TENOCYTE / FIBROBLAST MARKERS
# ============================================================

Idents(combined_corrected) <- "RNA_snn_res.0.5"


FeaturePlot(
  combined_corrected,
  features = c(
    "Col1a1",
    "Dcn",
    "Tnmd",
    "Scx"
  )
)


FeaturePlot(
  combined_corrected,
  features = c(
    "Thbs4",
    "Comp",
    "Fmod",
    "Mkx"
  )
)


DotPlot(
  combined_corrected,
  features = c(
    "Scx",
    "Tnmd",
    "Thbs4",
    "Comp"
  )
) +
  RotatedAxis()
