library(Seurat)
library(ggplot2)
library(patchwork)
library(dplyr)

set.seed(1234)

packageVersion("Seurat")

lung.merge <- readRDS("lung_sub_sketch.rds")
lung.merge

# sketch_sub assay
DefaultAssay(lung.merge) <- "sketch_sub"
lung.merge

# Projection
lung.merge <- ProjectData(object = lung.merge, assay = "Xenium", full.reduction = "sub_pca.full", sketched.assay = "sketch_sub", sketched.reduction = "sub_pca", umap.model = "sub_umap", dims = 1:30, refdata = list(cluster_full = "seurat_clusters"))

# Xenium assay
DefaultAssay(lung.merge) <- "Xenium"
lung.merge

table(lung.merge$cluster_full)

lung.merge$cluster_full <- factor(x = lung.merge$cluster_full, levels = unique(sort(lung.merge$seurat_clusters)))

big_palette <- c(
  DiscretePalette(36, palette = "polychrome"),
  DiscretePalette(26, palette = "alphabet"),
  DiscretePalette(26, palette = "alphabet2"),
  DiscretePalette(32, palette = "glasbey")
)

COL2 <- big_palette[1:length(unique(lung.merge$original))]

pdf("sub_full_UMAP_cluster.pdf", width = 18, height = 8)
p1 <- DimPlot(lung.merge, reduction = "full.sub_umap", group.by = c("cluster_full"), alpha = 0.1)
p2 <- DimPlot(lung.merge, reduction = "full.sub_umap", group.by = c("original"), alpha = 0.1, cols = COL2)
p1 + p2
dev.off()

saveRDS(lung.merge, file = "lung_sub_sketch_ProjectData.rds")

rm(list = ls())
gc();gc()
