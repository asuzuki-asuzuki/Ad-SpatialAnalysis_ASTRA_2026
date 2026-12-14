library(Seurat)
library(ggplot2)
library(patchwork)
library(dplyr)

library(SeuratWrappers)
library(monocle3)
library(magrittr)

set.seed(1234)

packageVersion("Seurat")
packageVersion("monocle3")

lung <- readRDS("lung_sub_sketch_ProjectData_subannotation.rds")

# sketch assay
DefaultAssay(lung) <- "sketch"
lung

lung[["sketch"]] <- JoinLayers(lung[["sketch"]])
genedata <- as.data.frame(x = rownames(lung), row.names = rownames(lung))
colnames(genedata) <- "gene_short_name"

cds <- new_cell_data_set(lung[["sketch"]]$counts, cell_metadata = lung[[]][colnames(lung[["sketch"]]),], gene_metadata = genedata)
rm (lung)

cds <- preprocess_cds(cds)
cds <- reduce_dimension(cds)
cds <- cluster_cells(cds)
cds <- learn_graph(cds)

Cell <- c("Tumor-1", "Tumor-2", "Tumor-3", "Tumor-4", "Tumor-5", "Tumor-6", "Tumor-7", "Tumor-8", "Tumor-9", "Alveolar epithelium-1", "Alveolar epithelium-2", "Adjacent to fibroblast", "T cell infiltrated")
COL <- DiscretePalette(13, palette = "polychrome", shuffle = FALSE)
names(COL) <- Cell

pdf("monocle3_1.pdf", width = 13, height = 10)
p1 <- plot_cells(cds, color_cells_by = "partition", label_groups_by_cluster = FALSE)
p2 <- plot_cells(cds, color_cells_by = "original", label_groups_by_cluster = FALSE, label_leaves = FALSE)
p3 <- plot_cells(cds, color_cells_by = "subannotation", label_groups_by_cluster = FALSE, label_leaves = TRUE) + scale_colour_manual(values = COL)
p4 <- plot_cells(cds, color_cells_by = "subannotation", label_groups_by_cluster = FALSE, label_leaves = TRUE, label_principal_points = TRUE) + scale_colour_manual(values = COL)
wrap_plots(p1, p2, p3, p4, ncol = 2)
dev.off()

saveRDS(cds, file = "lung_monocle3_1.rds")

rm(list = ls())
gc();gc()
