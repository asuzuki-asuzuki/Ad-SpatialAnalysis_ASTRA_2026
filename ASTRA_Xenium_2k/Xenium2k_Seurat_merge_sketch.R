library(Seurat)
library(ggplot2)
library(patchwork)
library(dplyr)
library(BPCells)
library(SeuratObject)

set.seed(1234)

packageVersion("Seurat")


lung.merge <- readRDS("lung_xenium_merge.rds")

DefaultAssay(lung.merge) <- "Xenium"
lung.merge

lung.merge <- NormalizeData(lung.merge)
lung.merge <- FindVariableFeatures(lung.merge, nfeatures = 1000, verbose = FALSE)
lung.merge <- SketchData(object = lung.merge, ncells = 5000, method = "LeverageScore", sketched.assay = "sketch")

# Sketch assay
DefaultAssay(lung.merge) <- "sketch"

lung.merge <- FindVariableFeatures(lung.merge, nfeatures = 1000, verbose = FALSE)
lung.merge <- ScaleData(lung.merge)
lung.merge[["sketch"]] <- JoinLayers(lung.merge[["sketch"]])

lung.merge <- RunPCA(lung.merge, verbose = F)
lung.merge <- FindNeighbors(lung.merge, dims = 1:30)
lung.merge <- FindClusters(lung.merge, resolution = 1)
lung.merge <- RunUMAP(lung.merge, dims = 1:30, return.model = T)

lung.merge$main_celltype <- factor(x = lung.merge$main_celltype,levels = c("Epithelial_cell", "Fibroblast", "Endothelial_cell", "LEC",
			 "Smooth_muscle_cell", "Pericyte", "T_cell", "B_cell", "Plasma_cell", "NK_cell", "Macrophage", "DC", "Monocyte", "Mast_cell", "Neutrophil", "Others"))
lung.merge$main_celltype[is.na(lung.merge$main_celltype)] <- "Others"

COL <- c(DiscretePalette(length(levels(lung.merge$main_celltype))-1, palette = "glasbey", shuffle = FALSE), "grey")
names(COL) <- levels(lung.merge$main_celltype)

pdf("sketch_UMAP_merge_cluster.pdf", width = 18, height = 8)
p1 <- DimPlot(lung.merge, reduction = "umap", label = TRUE)
p2 <- DimPlot(lung.merge, reduction = "umap", group.by = c("main_celltype"), cols = COL)
p1 + p2
dev.off()

saveRDS(lung.merge, file = "lung_xenium_merge_sketch.rds")

rm(list = ls())
gc();gc()
