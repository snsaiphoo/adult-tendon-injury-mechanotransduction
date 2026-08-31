library(Seurat)
library(dplyr)
library(patchwork)

set.seed(123)

# Define data directory

data_dir <- "../../data/embryonic/"

seurat_clean <- c("e11_clean", "e12_clean", "e13_clean", "e14_clean", "e16_clean")

for (i in seq_along(seurat_clean)) {
  assign(seurat_clean[i], readRDS(file.path(data_dir, paste0(seurat_clean[i], "_singlets.rds"))))
}

# adding in the metadata
e11_clean$embryonic_day <- "E11.5"
e12_clean$embryonic_day <- "E12.5"
e13_clean$embryonic_day <- "E13.5"
e14_clean$embryonic_day <- "E14.5"
e16_clean$embryonic_day <- "E16.5"

# reduce the size of object before merging 
for (i in seq_along(seurat_clean)) {
   obj <- get(seurat_clean[i])
   obj <- DietSeurat(obj, assays = "RNA", layers = "counts", dimreducs = NULL, graphs = NULL)
   assign(seurat_clean[i], obj)
}

# merge count-only objects
combined <- merge(
  x = get(seurat_clean[1]),
  y = lapply(seurat_clean[-1], get),
  add.cell.ids = c("E11", "E12", "E13", "E14", "E16"),
  project = "Embryonic"
)

# Join layers after merge
combined <- JoinLayers(combined)

combined <- DietSeurat(
  combined,
  assays = "RNA",
  layers = "counts",
  dimreducs = NULL,
  graphs = NULL
)

combined
table(combined$embryonic_day)
Layers(combined[["RNA"]])
format(object.size(combined), units = "GB")

dim(combined)

saveRDS(combined, file.path(data_dir, "combined_embryonic.rds"))

for (i in seq_along(seurat_clean)) {
  rm(list = seurat_clean[i])
}
