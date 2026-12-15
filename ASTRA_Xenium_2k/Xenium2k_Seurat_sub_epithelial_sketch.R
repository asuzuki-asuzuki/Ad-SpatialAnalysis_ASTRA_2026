library(Seurat)
library(dplyr)
library(patchwork)
library(ggplot2)

set.seed(1234)

packageVersion("Seurat")

# Subset
lung <- readRDS("lung_xenium_merge_sketch_ProjectData.rds")
lung <- subset(lung, subset = main_celltype %in% c("Epithelial_cell"))

# Join & re-sketch
DefaultAssay(lung) <- "Xenium"
lung[["sketch"]] <- NULL
lung[["Xenium"]] <- JoinLayers(lung[["Xenium"]])
lung <- SketchData(object = lung, ncells = 50000, method = "LeverageScore", sketched.assay = "sketch_sub")

# Sketch assay
DefaultAssay(lung) <- "sketch_sub"
lung

lung <- FindVariableFeatures(lung, nfeatures = 1000)
lung <- ScaleData(lung)
lung <- RunPCA(lung, verbose = F, reduction.name="sub_pca")
lung <- FindNeighbors(lung, dims = 1:30, reduction = "sub_pca")
lung <- FindClusters(lung, resolution = 0.8)
lung <- RunUMAP(lung, dims = 1:30, return.model = T, verbose = F, reduction = "sub_pca", reduction.name = "sub_umap")

big_palette <- c(
  DiscretePalette(36, palette = "polychrome"),
  DiscretePalette(26, palette = "alphabet"),
  DiscretePalette(26, palette = "alphabet2"),
  DiscretePalette(32, palette = "glasbey")
)

COL2 <- big_palette[1:length(unique(lung$original))]

pdf("sub_sketch_UMAP.pdf", width = 18, height = 8)
p1 <- DimPlot(lung, reduction = "sub_umap", label = TRUE)
p2 <- DimPlot(lung, reduction = "sub_umap", group.by = c("original"), cols = COL2)
p1 + p2
dev.off()

saveRDS(lung, file = "lung_sub_sketch.rds")

rm(list = ls())
gc();gc()
