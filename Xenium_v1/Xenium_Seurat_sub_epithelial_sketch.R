library(Seurat)
library(dplyr)
library(patchwork)
library(ggplot2)

set.seed(1234)

packageVersion("Seurat")

lung <- readRDS("lung_xenium_merge_sketch_ProjectData_annotation.rds")

lung <- subset(lung, subset = annotation %in% c("Tumor cell", "Alveolar epithelium"))
lung

# Sketch assay
DefaultAssay(lung) <- "sketch"
lung

lung <- FindVariableFeatures(lung)
lung <- ScaleData(lung)
lung <- RunPCA(lung, verbose = F, reduction.name="sub_pca")
lung <- FindNeighbors(lung, dims = 1:20, reduction = "sub_pca")
lung <- FindClusters(lung, resolution = 0.8)
lung <- RunUMAP(lung, dims = 1:20, return.model = T, verbose = F, reduction = "sub_pca", reduction.name = "sub_umap")

pdf("sub_epithelial_sketch_UMAP.pdf", width = 16, height = 7)
p1 <- DimPlot(lung, reduction = "sub_umap", label = TRUE)
p2 <- DimPlot(lung, reduction = "sub_umap", group.by = c("original"))
p1 + p2
dev.off()

saveRDS(lung, file = "lung_sub_epithelial_sketch.rds")

rm(list = ls())
gc();gc()
