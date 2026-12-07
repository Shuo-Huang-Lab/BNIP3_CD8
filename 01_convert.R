library(Seurat)
library(SeuratDisk)
library(dplyr)


Epi <- readRDS("Epi.rds")
dim(Epi)
head(Epi@meta.data)
NonEpi <- readRDS("NonEpi.rds")
dim(NonEpi)
all <- merge(Epi,NonEpi)
meta <- all@meta.data
write.csv(meta,"all_meta.csv")
library(Seurat)
library(SeuratDisk)

SaveH5Seurat(
  object = all,
  filename = "all.h5Seurat",
  overwrite = TRUE
)
Convert(
source = "all.h5Seurat",
dest = "all.h5ad",
overwrite = TRUE
)

