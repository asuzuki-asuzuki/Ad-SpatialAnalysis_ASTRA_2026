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


cds <- readRDS("lung_monocle3_1.rds")
cds

# Pseudotime analysis
cds <- order_cells(cds, root_pr_nodes="Y_14")

# set color
Cell <- c("Tumor-1", "Tumor-2", "Tumor-3", "Tumor-4", "Tumor-5", "Tumor-6", "Tumor-7", "Tumor-8", "Tumor-9", "Alveolar epithelium-1", "Alveolar epithelium-2", "Adjacent to fibroblast", "T cell infiltrated")
COL <- DiscretePalette(13, palette = "polychrome", shuffle = FALSE)
names(COL) <- Cell

pdf("monocle3_epithelial_2.pdf", width = 14, height = 6)
p1 <- plot_cells(cds, color_cells_by = "subannotation", label_groups_by_cluster = FALSE, label_branch_points = FALSE, label_leaves = TRUE, label_principal_points = FALSE) + scale_colour_manual(values = COL)
p2 <- plot_cells(cds, color_cells_by = "pseudotime", label_groups_by_cluster = FALSE, label_leaves = FALSE, label_branch_points = FALSE)
wrap_plots(p1, p2, ncol = 2)
dev.off()

# Moran's I
cds_pr_test_res <- graph_test(cds, neighbor_graph="principal_graph", cores=4)
write.table(cds_pr_test_res, "cds_pr_test_res_epithelial.csv", append = FALSE, quote = TRUE, sep = ",", row.names = TRUE, col.names = NA)

pr_deg_ids <- row.names(subset(cds_pr_test_res, q_value < 0.05 & morans_I > 0.4))
pr_deg_ids

rm(list = ls())
gc();gc()
