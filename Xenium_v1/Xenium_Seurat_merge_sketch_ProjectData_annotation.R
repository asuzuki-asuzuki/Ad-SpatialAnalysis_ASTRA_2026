library(Seurat)
library(ggplot2)
library(patchwork)
library(dplyr)

set.seed(1234)

packageVersion("Seurat")

lung.merge <- readRDS("lung_xenium_merge_sketch_ProjectData.rds")

# Xenium assay
DefaultAssay(lung.merge) <- "Xenium"
lung.merge

Idents(object = lung.merge) <- "cluster_full"
new.clutser.id <- c("T cell", "Macrophage", "BEC", "Fibroblast", "Fibroblast", "B cell", "Plasma cell", "Tumor cell", "cDC", "Tumor cell", "SMC", "Tumor cell", "Treg", "Alveolar epithelium", "LEC", "Granulocyte/Mast cell", "Tumor cell", "Bronchiolar epithelium", "PMC", "Alveolar macrophage", "PMEC", "mregDC", "Proliferating immune cell", "pDC")
names(new.clutser.id) <- levels(lung.merge)
lung.merge <- RenameIdents(lung.merge, new.clutser.id)

# Set metadata "annotation"
lung.merge[["annotation"]] <- Idents(lung.merge)

# 20 types
lung.merge$annotation <- factor(x = lung.merge$annotation, levels = c("Tumor cell", "Alveolar epithelium", "Bronchiolar epithelium", "Fibroblast", "SMC", "BEC", "LEC", "PMEC", "PMC", "T cell", "Treg", "B cell", "Plasma cell", "cDC", "mregDC", "pDC", "Macrophage", "Alveolar macrophage", "Granulocyte/Mast cell", "Proliferating immune cell"))

COL <- DiscretePalette(20, palette = "glasbey", shuffle = FALSE)

pdf("full_UMAP_cluster_annotation.pdf", width = 18, height = 8)
p1 <- DimPlot(lung.merge, reduction = "full.umap", group.by = c("annotation"), alpha = 0.1, cols = COL)
p2 <- DimPlot(lung.merge, reduction = "full.umap", group.by = c("original"), alpha = 0.1)
p1 + p2
dev.off()

saveRDS(lung.merge, file = "lung_xenium_merge_sketch_ProjectData_annotation.rds")

rm(list = ls())
gc();gc()
