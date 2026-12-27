library(Seurat)
library(ggplot2)
library(patchwork)
library(dplyr)

set.seed(1234)
packageVersion("Seurat")


lung.merge <- readRDS("lung_sub_fibroblast_sketch_ProjectData.rds")

# Xenium assay
DefaultAssay(lung.merge) <- "Xenium"
lung.merge

Idents(object = lung.merge) <- "cluster_full"
new.clutser.id <- c("Adjacent to tumor-1", "Fibroblast-1", "Fibroblast-2", "Adjacent to other stromal cell", "Fibroblast-3", "Adjacent to tumor-2", "Alveolar fibroblast", "Fibroblast-4", "T cell infiltrated", "Fibroblast-5", "Fibroblast-6")
names(new.clutser.id) <- levels(lung.merge)
lung.merge <- RenameIdents(lung.merge, new.clutser.id)

# set metadata "subannotation"
lung.merge[["subannotation"]] <- Idents(lung.merge)

# 11 sub-types
lung.merge$subannotation <- factor(x = lung.merge$subannotation, levels = c("Fibroblast-1", "Fibroblast-2", "Fibroblast-3", "Fibroblast-4", "Fibroblast-5", "Fibroblast-6", "Alveolar fibroblast", "Adjacent to tumor-1", "Adjacent to tumor-2", "Adjacent to other stromal cell", "T cell infiltrated"))

COL <- DiscretePalette(24, palette = "polychrome", shuffle = FALSE)
COL2 <- COL[14:24]

pdf("sub_fibroblast_full_UMAP_cluster_subannotation.pdf", width = 9, height = 8)
p1 <- DimPlot(lung.merge, reduction = "full.sub_umap", group.by = c("subannotation"), label = TRUE, alpha = 0.5, repel=TRUE, cols = COL2)
p1
dev.off()

saveRDS(lung.merge, file = "lung_sub_sketch_ProjectData_subannotation.rds")

rm(list = ls())
gc();gc()
