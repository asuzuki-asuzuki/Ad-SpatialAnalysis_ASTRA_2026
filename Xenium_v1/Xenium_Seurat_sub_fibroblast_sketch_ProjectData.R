library(Seurat)
library(ggplot2)
library(patchwork)
library(dplyr)

set.seed(1234)
packageVersion("Seurat")


lung <- readRDS("lung_sub_fibroblast_sketch.rds")

# sketch assay
DefaultAssay(lung) <- "sketch"
lung

# projection
lung <- ProjectData(object = lung, assay = "Xenium", full.reduction = "sub_pca.full", sketched.assay = "sketch", sketched.reduction = "sub_pca", umap.model = "sub_umap", dims = 1:20, refdata = list(cluster_full = "seurat_clusters"))

# Xenium assay
DefaultAssay(lung) <- "Xenium"
lung

table(lung$cluster_full)

# 11 clusters
lung$cluster_full <- factor(x = lung$cluster_full, levels = c("0", "1", "2", "3", "4", "5", "6", "7", "8", "9", "10"))

pdf("sub_fibroblast_full_UMAP_cluster.pdf", width = 16, height = 7)
p1 <- DimPlot(lung, reduction = "full.sub_umap", group.by = c("cluster_full"), alpha = 0.5)
p2 <- DimPlot(lung, reduction = "full.sub_umap", group.by = c("original"), alpha = 0.5)
p1 + p2
dev.off()

saveRDS(lung, file = "lung_sub_fibroblast_sketch_ProjectData.rds")

rm(list = ls())
gc();gc()
