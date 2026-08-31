library(Seurat)
library(dplyr)
library(patchwork)
library(DoubletFinder)
library(ggplot2)

source("../../functions/embryonic_qc.R")

data_dir <- "../../data/embryonic/"
data_list <- c("E11", "E12", "E13", "E14", "E16")
count_list <- c("e11_counts", "e12_counts", "e13_counts", "e14_counts", "e16_counts")
seurat_obj <- c("e11", "e12", "e13", "e14", "e16")

# load in initial raw counts and save them 
for (i in seq_along(data_list)) {
  counts <- Read10X(data.dir = file.path(data_dir, data_list[i]))
  assign(count_list[i], counts)
  saveRDS(counts, file = file.path(data_dir, paste0(count_list[i], ".rds")))
}

head(rownames(e11)) # genes
head(colnames(e11)) # cell barcodes 

# the values are gene expression counts 
# how many sequencing reads/UMIs were assigned to that gene in that individual cell 
# 0 just means that no transcript was detected doesnt mean the gene isnt there 

# output shows that gene names are already mouse gene symbols
# no need for the Ensembl --> gene-symbol conversion

# create initial filtered Seurat Objects
for (i in seq_along(count_list)) {
  obj <- CreateSeuratObject(counts = get(count_list[i]), 
                                min.cells = 3, 
                                min.features = 200, 
                                project = "Embryonic")
  assign(seurat_obj[i], obj)
  saveRDS(obj, file = file.path(data_dir, paste0(seurat_obj[i], ".rds")))
}

rm(counts, obj)
rm(list = count_list)
ls()

# add in developmental metadata 
e11$embryonic_day <- "E11.5"
e12$embryonic_day <- "E12.5"
e13$embryonic_day <- "E13.5"
e14$embryonic_day <- "E14.5"
e16$embryonic_day <- "E16.5"

for (i in seq_along(seurat_obj)) {
  saveRDS(get(seurat_obj[i]), file = file.path(data_dir, paste0(seurat_obj[i], ".rds")))
}

#e14_qc <- readRDS(file.path(data_dir, paste0(seurat_qc[4], ".rds")))

results_dir <- "../../results/01_embryonic"

# initial qc 
for (i in seq_along(seurat_obj)) {
  obj <- get(seurat_obj[i])
  obj <- plot_qc(obj, results_dir, data_list[i])
  assign(seurat_obj[i], obj)
}

# intial filtering
min_features <- c(500, 1000, 500, 500, 500)
max_features <- c(6000, 6000, 5000, 6300, 7450)
max_percent_mt <- c(10, 10, 10, 10, 10)

before <- sapply(seurat_obj, function(x) ncol(get(x)))

seurat_qc <- c("e11_qc","e12_qc", "e13_qc", "e14_qc", "e16_qc")

for (i in seq_along(seurat_obj)) {
  
  obj <- get(seurat_obj[i])
  
  obj <- filter_qc(
    obj,
    min_features = min_features[i],
    max_features = max_features[i],
    max_percent_mt = max_percent_mt[i]
  )
  
  assign(seurat_qc[i], obj)
}

after <- sapply(seurat_qc, function(x) ncol(get(x)))

data.frame(
  Stage = data_list,
  Before = before,
  After = after,
  Removed = before - after,
  Percent_Removed = round((before - after) / before * 100, 2)
)

#     Stage Before After Removed Percent_Removed
# e11   E11   4145  3441     704           16.98
# e12   E12   4966  4821     145            2.92
# e13   E13   6886  6507     379            5.50
# e14   E14   9187  8438     749            8.15
# e16   E16  11715 11296     419            3.58

# [,1]      [,2]      [,3]      [,4]      [,5]
# 50%   2.814327  2.391952  2.476020  3.163327  2.008585
# 75%   4.608879  2.814570  3.006012  3.812519  2.753551
# 90%  19.998857  3.378726  3.900624  5.616851  3.690065
# 95%  37.376188  4.121978  9.518400 16.566407  5.313899
# 99%  57.383168 43.961648 31.799571 49.184147 29.787840
# 100% 82.438141 70.604782 61.290323 76.243386 84.488297

# save after initial qc filtering 
for (i in seq_along(seurat_qc)) {
  saveRDS(get(seurat_qc[i]), file = file.path(data_dir, paste0(seurat_qc[i], ".rds")))
}

# # Applied stage-specific nFeature_RNA thresholds based on the QC distributions for each embryonic timepoint, while retaining cells with >500 detected genes.
# Cells with >10% mitochondrial reads were removed to exclude low-quality cells; thresholds were chosen conservatively to preserve developmental populations.

# PCA and Elbow Plot
for (i in seq_along(seurat_qc)) {
  
  obj <- get(seurat_qc[i])
  
  obj <- preprocess_pca(
    obj,
    output_dir = results_dir,
    sample_name = data_list[i]
  )
  
  assign(seurat_qc[i], obj)
}

# run doublet finder
pcs_to_use <- 1:20
bcmvn_list <- list()

for (obj_name in seurat_qc) {
  
  obj <- get(obj_name)
  
  bcmvn_list[[obj_name]] <- find_best_pk(
    obj,
    pcs = 1:20
  )
}

# identify the maximum with 
lapply(bcmvn_list, function(x) {
  x[which.max(x$BCmetric), ]
})

pK_to_use <- c(
  e11_qc = 0.04,
  e12_qc = 0.06,
  e13_qc = 0.25,
  e14_qc = 0.16,
  e16_qc = 0.14
)

# doublet finder and removal 
for (i in seq_along(seurat_qc)) {
  
  obj <- get(seurat_qc[i])
  
  obj <- run_doubletfinder(
    obj,
    pcs = 1:20,
    pK = pK_to_use[seurat_qc[i]]
  )
  
  assign(seurat_qc[i], obj)
}

# Check metadata for identified doublets

# summarizing table
df_columns <- sapply(
  seurat_qc,
  function(x) {
    names(get(x)@meta.data)[
      grepl("^DF.classifications", names(get(x)@meta.data))
    ]
  }
)

doublet_summary <- data.frame(
  Stage = data_list,
  Singlets = sapply(seq_along(seurat_qc), function(i) {
    obj <- get(seurat_qc[i])
    counts <- table(obj@meta.data[[df_columns[i]]])
    counts["Singlet"]
  }),
  Doublets = sapply(seq_along(seurat_qc), function(i) {
    obj <- get(seurat_qc[i])
    counts <- table(obj@meta.data[[df_columns[i]]])
    counts["Doublet"]
  })
)

doublet_summary$Percent_Doublets <- round(
  doublet_summary$Doublets /
    (doublet_summary$Singlets + doublet_summary$Doublets) * 100,
  2
)

doublet_summary

# remove predicted doublets and create clean final objects
seurat_clean <- c(
  "e11_clean",
  "e12_clean",
  "e13_clean",
  "e14_clean",
  "e16_clean"
)

for (i in seq_along(seurat_qc)) {
  
  obj <- get(seurat_qc[i])
  
  df_col <- grep(
    "^DF.classifications",
    names(obj@meta.data),
    value = TRUE
  )
  
  obj_clean <- subset(
    obj,
    cells = rownames(obj@meta.data)[
      obj@meta.data[[df_col]] == "Singlet"
    ]
  )
  
  assign(seurat_clean[i], obj_clean)
}


for (i in seq_along(seurat_clean)) {
  saveRDS(get(seurat_clean[i]), file = file.path(data_dir, paste0(seurat_clean[i], "_singlets.rds")))
}

