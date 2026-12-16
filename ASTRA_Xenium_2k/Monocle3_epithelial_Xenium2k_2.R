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

cds <- readRDS("lung_monocle3_epithelial_Xenium2k_1.rds")
cds

cds <- order_cells(cds, root_pr_nodes="Y_90")

# plot
# colors
orange_pal <- colorRampPalette(c("#FFE0B2", "#E65100"))
red_pal <- colorRampPalette(c("#FFCDD2", "#B71C1C"))
blue_pal <- colorRampPalette(c("#B3E5FC", "#0D47A1"))
gray_pal <- colorRampPalette(c("#CCCCCC", "#333333"))

COL <- c(orange_pal(5), blue_pal(18), "purple", "#008B00", "gold", "green", gray_pal(6), "#FF1493", "#FF00FF", "cyan")
names(COL) <- c("Well-differentiated tumor-1", "Well-differentiated tumor-2", "Well-differentiated tumor-3", "Well-differentiated tumor-4", "Well-differentiated tumor-5", "Tumor-1", "Tumor-2", "Tumor-3", "Tumor-4", "Tumor-5", "Tumor-6", "Tumor-7", "Tumor-8", "Tumor-9", "Tumor-10","Tumor-11", "Tumor-12", "Tumor-13", "Tumor-14", "Tumor-15", "Tumor-16", "Tumor-17", "Tumor-18", "Hypoxic", "Proliferating", "EMT-like", "Basal-like", "Adjacent to fibroblast", "Adjacent to T cell", "Adjacent to plasma cell", "Adjacent to macrophage", "Adjacent to neutrophil", "Others",  "AT1", "AT2", "Bronchiolar epithelium")

DATA <- read.table("case.txt", header=T, comment.char = "") # a case list (case ID and subtype colors)
COL2 <- DATA$Col
names(COL2) <- DATA$Case

pdf("monocle3_epithelial_Xenium2k_2.pdf", width = 14, height = 12)
p1 <- plot_cells(cds, color_cells_by = "subannotation", label_groups_by_cluster = FALSE, label_branch_points = FALSE, label_leaves = FALSE) + scale_colour_manual(values = COL) # colored by sub-nnotation
p2 <- plot_cells(cds, color_cells_by = "pseudotime", label_groups_by_cluster = FALSE, label_leaves = FALSE, label_branch_points = FALSE) # colored by pseudotime
p3 <- plot_cells(cds, color_cells_by = "original", label_groups_by_cluster = FALSE, label_leaves = FALSE, label_branch_points = FALSE) + scale_colour_manual(values = COL2) # colored by AIS/MIA or IA
wrap_plots(p1, p2, p3, ncol = 2)
dev.off()

rm(list = ls())
gc();gc()
