library(Seurat)
library(ggplot2)
library(patchwork)
library(dplyr)

set.seed(1234)

packageVersion("Seurat")

lung.merge <- readRDS("lung_sub_epithelial_sketch_ProjectData.rds")

# Xenium assay
DefaultAssay(lung.merge) <- "Xenium"
lung.merge

Idents(object = lung.merge) <- "cluster_full"
new.clutser.id <- c("Tumor-1", "Adjacent to fibroblast", "Tumor-2", "Tumor-3", "Tumor-4", "Alveolar epithelium-1", "Tumor-5", "Tumor-6", "Alveolar epithelium-2", "Tumor-7", "T cell infiltrated", "Tumor-8", "Tumor-9")
names(new.clutser.id) <- levels(lung.merge)
lung.merge <- RenameIdents(lung.merge, new.clutser.id)

# set metadata "subannotation"
lung.merge[["subannotation"]] <- Idents(lung.merge)

# 13 sub-types
lung.merge$subannotation <- factor(x = lung.merge$subannotation, levels = c("Tumor-1", "Tumor-2", "Tumor-3", "Tumor-4", "Tumor-5", "Tumor-6", "Tumor-7", "Tumor-8", "Tumor-9", "Alveolar epithelium-1", "Alveolar epithelium-2", "Adjacent to fibroblast", "T cell infiltrated"))


COL <- DiscretePalette(13, palette = "polychrome", shuffle = FALSE)

pdf("sub_epithelial_full_UMAP_cluster_subannotation.pdf", width = 9, height = 8)
DimPlot(lung.merge, reduction = "full.sub_umap", group.by = c("subannotation"), label = TRUE, alpha = 0.5, repel=TRUE, cols = COL)
dev.off()

saveRDS(lung.merge, file = "lung_sub_epithelial_sketch_ProjectData_subannotation.rds")

rm(list = ls())
gc();gc()
