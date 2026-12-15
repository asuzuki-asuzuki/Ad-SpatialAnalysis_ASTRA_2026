library(Seurat)
library(ggplot2)
library(patchwork)
library(dplyr)

set.seed(1234)

packageVersion("Seurat")


lung.merge <- readRDS("lung_xenium_merge_sketch.rds")

# Sketch assay
DefaultAssay(lung.merge) <- "sketch"
lung.merge

# Projection
lung.merge <- ProjectData(object = lung.merge, assay = "Xenium", full.reduction = "pca.full", sketched.assay = "sketch", sketched.reduction = "pca", umap.model = "umap", dims = 1:30, refdata = list(cluster_full = "seurat_clusters"))

# Xenium assay
DefaultAssay(lung.merge) <- "Xenium"
lung.merge

length(lung.merge$original)
table(lung.merge$cluster_full)

lung.merge$cluster_full <- factor(x = lung.merge$cluster_full, levels = unique(sort(lung.merge$seurat_clusters)))

COL <- c(DiscretePalette(length(levels(lung.merge$main_celltype))-1, palette = "glasbey", shuffle = FALSE), "grey")
names(COL) <- levels(lung.merge$main_celltype)

pdf("full_UMAP_cluster.pdf", width = 18, height = 8)
p1 <- DimPlot(lung.merge, reduction = "full.umap", group.by = c("cluster_full"), alpha = 0.1)
p2 <- DimPlot(lung.merge, reduction = "full.umap", group.by = c("main_celltype"), alpha = 0.1, cols = COL)
p1 + p2
dev.off()

big_palette <- c(
  DiscretePalette(78, palette = "parade"),
  DiscretePalette(26, palette = "alphabet"),
  DiscretePalette(26, palette = "alphabet2"),
  DiscretePalette(36, palette = "polychrome"),
  DiscretePalette(32, palette = "glasbey")
)

COL2 <- big_palette[1:length(unique(lung.merge$original))]

pdf("full_UMAP_cluster_ori.pdf", width = 9, height = 8)
p1 <- DimPlot(lung.merge, reduction = "full.umap", group.by = c("original"), alpha = 0.1, cols = COL2)
p1
dev.off()

saveRDS(lung.merge, file = "lung_xenium_merge_sketch_ProjectData.rds")

rm(list = ls())
gc();gc()
