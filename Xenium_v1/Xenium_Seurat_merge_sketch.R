library(Seurat)
library(ggplot2)
library(patchwork)
library(dplyr)

set.seed(1234)

packageVersion("Seurat")

lung.merge <- readRDS("lung_xenium_merge.rds")
lung.merge

DefaultAssay(lung.merge) <- "Xenium"
UMI_med <- median(lung.merge$nCount_Xenium)
lung.merge <- NormalizeData(lung.merge, scale.factor = UMI_med)
lung.merge <- FindVariableFeatures(lung.merge, verbose = FALSE)
lung.merge

lung.merge <- SketchData(object = lung.merge, ncells = 10000, method = "LeverageScore", sketched.assay = "sketch")

# Sketch assay
DefaultAssay(lung.merge) <- "sketch"
lung.merge

lung.merge <- FindVariableFeatures(lung.merge)
lung.merge <- ScaleData(lung.merge)
lung.merge <- RunPCA(lung.merge, verbose = F, features = rownames(lung.merge))
lung.merge <- FindNeighbors(lung.merge, dims = 1:30)
lung.merge <- FindClusters(lung.merge, resolution = 0.8)
lung.merge <- RunUMAP(lung.merge, dims = 1:30, return.model = T)

pdf("sketch_UMAP_merge_cluster.pdf", width = 18, height = 8)
p1 <- DimPlot(lung.merge, reduction = "umap", label = TRUE)
p2 <- DimPlot(lung.merge, reduction = "umap", group.by = c("original"))
p1 + p2
dev.off()

saveRDS(lung.merge, file = "lung_xenium_merge_sketch.rds")

rm(list = ls())
gc();gc()
