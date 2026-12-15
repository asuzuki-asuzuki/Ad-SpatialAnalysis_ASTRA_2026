library(Seurat)
library(ggplot2)
library(patchwork)
library(dplyr)
library(BPCells)
library(SeuratObject)

set.seed(1234)
packageVersion("Seurat")

DATA <- read.table("case.txt", header=T) # a sample list

data <- list()

for (i in DATA$Case) {
    data[[i]] <- readRDS(<PATH>) # load the ASTRA Xenium 2k Seurat object in each sample (.rds file)
    data[[i]] <- UpdateSeuratObject(data[[i]])
    write_matrix_dir(mat = data[[i]][["Xenium"]]$counts, dir = paste0("bpcells_counts/", i))
#    data[[i]][["Xenium"]]$counts <- open_matrix_dir(dir = paste0("bpcells_counts/", i))
    data[[i]]$original <- i
    data[[i]]$subtype <- DATA$Subtype[which(DATA$Case == i)]
    DefaultAssay(data[[i]]) <- "Xenium"
    data[[i]][["SCT"]] <- NULL
    message(i)
}

lung.merge <- merge(data[[1]], y = data[-1], add.cell.ids = names(data), project = "LUAD")

# number of cells
length(lung.merge@meta.data$original)
table(lung.merge@meta.data$original)

# Xenium assay
DefaultAssay(lung.merge) <- "Xenium"

saveRDS(lung.merge, file = "lung_xenium_merge.rds")

rm(list = ls())
gc();gc()
