library(Seurat)
library(patchwork)
library(dplyr)
library(ggplot2)

set.seed(1234)

packageVersion("Seurat")

lung <- LoadXenium("<PATH>", fov = "fov")
lung <- subset(lung, subset = nCount_Xenium > 0)
lung

pdf("<PATH2>/Xenium_nCount.pdf")
VlnPlot(lung, features = c("nFeature_Xenium", "nCount_Xenium"), ncol = 2, pt.size = 0)
dev.off()

lung <- SCTransform(lung, assay = "Xenium")
lung <- RunPCA(lung, npcs = 30, features = rownames(lung))
lung <- RunUMAP(lung, dims = 1:30)

lung <- FindNeighbors(lung, reduction = "pca", dims = 1:30)
lung <- FindClusters(lung, resolution = 0.3)

pdf("<PATH2>/UMAP_cluster.pdf", width = 18, height = 8)
p1 <- DimPlot(lung, reduction = "umap", label = TRUE)
p2 <- ImageDimPlot(lung, size = 0.3, border.size = NA, axes = TRUE) + NoGrid()
p1 + p2
dev.off()

saveRDS(lung, file = "<PATH2>/lung_xenium.rds")

rm(list = ls())
gc();gc()
