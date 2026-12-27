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


cds <- readRDS("lung_monocle3_fibroblast_1.rds")
cds

cds <- order_cells(cds, root_pr_nodes="Y_6")

Cell <- c("Fibroblast-1", "Fibroblast-2", "Fibroblast-3", "Fibroblast-4", "Fibroblast-5", "Fibroblast-6", "Alveolar fibroblast", "Adjacent to tumor-1", "Adjacent to tumor-2", "Adjacent to other stromal cell", "T cell infiltrated")
COL <- DiscretePalette(24, palette = "polychrome", shuffle = FALSE)
COL2 <- COL[14:24]

pdf("monocle3_fibroblast_2.pdf", width = 14, height = 6)
p1 <- plot_cells(cds, color_cells_by = "subannotation", label_groups_by_cluster = FALSE, label_branch_points = FALSE, label_leaves = TRUE, label_principal_points = FALSE) + scale_colour_manual(values = COL2)
p2 <- plot_cells(cds, color_cells_by = "pseudotime", label_groups_by_cluster = FALSE, label_leaves = FALSE, label_branch_points = FALSE)
wrap_plots(p1, p2, ncol = 2)
dev.off()

# Moran's I
cds_pr_test_res <- graph_test(cds, neighbor_graph="principal_graph", cores=4)
write.table(cds_pr_test_res, "cds_pr_test_res_fibroblast.csv", append = FALSE, quote = TRUE, sep = ",", row.names = TRUE, col.names = NA)

pr_deg_ids <- row.names(subset(cds_pr_test_res, q_value < 0.05 & morans_I > 0.4))
pr_deg_ids

rm(list = ls())
gc();gc()
