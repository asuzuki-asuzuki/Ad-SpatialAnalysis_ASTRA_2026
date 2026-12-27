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

lung <- readRDS("lung_sub_fibroblast_sketch_ProjectData_subannotation.rds")

# extract pure-fibroblast sub-clusters
lung <- subset(lung, subset = subannotation %in% c("Fibroblast-1", "Fibroblast-2", "Fibroblast-3", "Fibroblast-4", "Fibroblast-5", "Fibroblast-6", "Alveolar fibroblast"))

# sketch assay
DefaultAssay(lung) <- "sketch"
lung[["sketch"]] <- JoinLayers(lung[["sketch"]])
lung

genedata <- as.data.frame(x = rownames(lung), row.names = rownames(lung))
colnames(genedata) <- "gene_short_name"

cds <- new_cell_data_set(lung[["sketch"]]$counts, cell_metadata = lung[[]][colnames(lung[["sketch"]]),], gene_metadata = genedata)
rm (lung)

cds <- preprocess_cds(cds, num_dim = 30)
cds <- reduce_dimension(cds)
cds <- cluster_cells(cds)
cds <- learn_graph(cds)

Cell <- c("Fibroblast-1", "Fibroblast-2", "Fibroblast-3", "Fibroblast-4", "Fibroblast-5", "Fibroblast-6", "Alveolar fibroblast", "Adjacent to tumor-1", "Adjacent to tumor-2", "Adjacent to other stromal cell", "T cell infiltrated")
COL <- DiscretePalette(24, palette = "polychrome", shuffle = FALSE)
COL2 <- COL[14:24]

pdf("monocle3_fibroblast_1.pdf", width = 13, height = 10)
p1 <- plot_cells(cds, color_cells_by = "partition", label_groups_by_cluster = FALSE)
p2 <- plot_cells(cds, color_cells_by = "original", label_groups_by_cluster = FALSE, label_leaves = FALSE)
p3 <- plot_cells(cds, color_cells_by = "subannotation", label_groups_by_cluster = FALSE, label_leaves = TRUE) + scale_colour_manual(values = COL2)
p4 <- plot_cells(cds, color_cells_by = "subannotation", label_groups_by_cluster = FALSE, label_leaves = TRUE, label_principal_points = TRUE) + scale_colour_manual(values = COL2)
wrap_plots(p1, p2, p3, p4, ncol = 2)
dev.off()

saveRDS(cds, file = "lung_monocle3_fibroblast_1.rds")

rm(list = ls())
gc();gc()
