plot_qc <- function(seurat_obj, output_dir, sample_name) {
  
  seurat_obj[["percent.mt"]] <- PercentageFeatureSet(
    seurat_obj,
    pattern = "^mt-"
  )
  
  p <- VlnPlot(
    seurat_obj,
    features = c("nFeature_RNA", "nCount_RNA", "percent.mt"),
    ncol = 3
  )
  
  ggsave(
    filename = file.path(output_dir, paste0(sample_name, "_QC_VlnPlot.png")),
    plot = p,
    width = 10,
    height = 5,
    dpi = 300
  )
  
  return(seurat_obj)
}

filter_qc <- function(seurat_obj,
                      min_features,
                      max_features,
                      max_percent_mt) {
  
  seurat_obj[["percent.mt"]] <- PercentageFeatureSet(
    seurat_obj,
    pattern = "^mt-"
  )
  
  seurat_obj <- subset(
    seurat_obj,
    subset =
      nFeature_RNA > min_features &
      nFeature_RNA < max_features &
      percent.mt < max_percent_mt
  )
  
  return(seurat_obj)
}

# Normalize, identify variable features, scale, and run PCA
preprocess_pca <- function(seurat_obj, output_dir, sample_name, ndims = 50) {
  
  # Normalize data
  seurat_obj <- NormalizeData(seurat_obj)
  
  # Identify variable features
  seurat_obj <- FindVariableFeatures(
    seurat_obj,
    selection.method = "vst",
    nfeatures = 2000
  )
  
  # Scale data
  all.genes <- rownames(seurat_obj)
  seurat_obj <- ScaleData(
    seurat_obj,
    features = all.genes
  )
  
  # Run PCA
  seurat_obj <- RunPCA(
    seurat_obj,
    features = VariableFeatures(object = seurat_obj)
  )
  
  # PC1 vs PC2 plot
  pca_plot <- DimPlot(
    seurat_obj,
    reduction = "pca"
  ) + NoLegend()
  
  ggsave(
    filename = file.path(
      output_dir,
      paste0(sample_name, "_PCA_PC1_PC2.png")
    ),
    plot = pca_plot,
    width = 7,
    height = 5,
    dpi = 300
  ) }
  
  # 2. Run pK sweep and view best pK table
  find_best_pk <- function(seurat_obj, pcs) {
    
    sweep.res <- paramSweep(seurat_obj, PCs = pcs)
    sweep.stats <- summarizeSweep(sweep.res)
    bcmvn <- find.pK(sweep.stats)
    
    View(bcmvn)
    
    return(bcmvn)
  }
  
  
  # 3. Run DoubletFinder
  run_doubletfinder <- function(seurat_obj,
                                pcs,
                                pK,
                                pN = 0.25,
                                doublet_rate = 0.008) {
    
    n_cells <- ncol(seurat_obj)
    
    nExp <- round(doublet_rate * n_cells)
    
    cat("Using pK =", pK, "\n")
    cat("Expected doublets =", nExp, "\n")
    
    seurat_obj <- doubletFinder(
      seurat_obj,
      PCs = pcs,
      pN = pN,
      pK = pK,
      nExp = nExp
    )
    
    return(seurat_obj)
  }