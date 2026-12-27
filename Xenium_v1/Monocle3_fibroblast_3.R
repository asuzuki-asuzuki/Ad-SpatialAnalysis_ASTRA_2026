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

# pseudotime
cds <- order_cells(cds, root_pr_nodes="Y_6")
P <- cds@principal_graph_aux$UMAP$pseudotime

# re-loading Seurat object
lung <- readRDS("lung_sub_fibroblast_sketch_ProjectData_subannotation.rds")
DefaultAssay(lung) <- "sketch"

# set pseudotime to Seurat object metadata
lung[["cellname"]] <- colnames(lung)
lung <- subset(lung, subset = cellname %in% names(P))
lung[["pseudotime"]] <- P

pdf("monocle3_epithelial_spatialplot_pesudotime.pdf", width = 30, height = 6)
p1 <- ImageFeaturePlot(lung, size = 2, border.size = NA, fov=c("fov"), features = c("pseudotime"), dark.background = FALSE, axes = TRUE)
p1 <- p1 & scale_fill_viridis_c(option = "C", limits=c(min(P), max(P))) & theme(panel.background = element_rect(fill = "white", colour = "black"), axis.line = element_line(colour = "black"))
p2 <- ImageFeaturePlot(lung, size = 2, border.size = NA, fov=c("fov.2"), features = c("pseudotime"), dark.background = FALSE, axes = TRUE)
p2 <- p2 & scale_fill_viridis_c(option = "C", limits=c(min(P), max(P))) & theme(panel.background = element_rect(fill = "white", colour = "black"), axis.line = element_line(colour = "black"))
p3 <- ImageFeaturePlot(lung, size = 2, border.size = NA, fov=c("fov.3"), features = c("pseudotime"), dark.background = FALSE, axes = TRUE)
p3 <- p3 & scale_fill_viridis_c(option = "C", limits=c(min(P), max(P))) & theme(panel.background = element_rect(fill = "white", colour = "black"), axis.line = element_line(colour = "black"))
p4 <- ImageFeaturePlot(lung, size = 2, border.size = NA, fov=c("fov.4"), features = c("pseudotime"), dark.background = FALSE, axes = TRUE)
p4 <- p4 & scale_fill_viridis_c(option = "C", limits=c(min(P), max(P))) & theme(panel.background = element_rect(fill = "white", colour = "black"), axis.line = element_line(colour = "black"))
p5 <- ImageFeaturePlot(lung, size = 2, border.size = NA, fov=c("fov.5"), features = c("pseudotime"), dark.background = FALSE, axes = TRUE)
p5 <- p5 & scale_fill_viridis_c(option = "C", limits=c(min(P), max(P))) & theme(panel.background = element_rect(fill = "white", colour = "black"), axis.line = element_line(colour = "black"))
p1 + p2 + p3 + p4 + p5 + plot_layout(ncol = 5, width = c(1, 1, 1, 1, 1), heights = c(1))
dev.off()

# 4 marker genes
pdf("monocle3_fibroblast_marker_genes.pdf")
plot_cells(cds, genes=c("LTBP2", "PRG4", "POSTN", "COL11A1"))
dev.off()

# 11 genes (morans_I > 0.3)
pdf("monocle3_fibroblast_DEG.pdf", width = 8, height = 8)
plot_cells(cds, genes=c("COL11A1", "POSTN", "COL1A1", "SFTPC", "SPP1", "MMP11", "FABP4", "PI16", "PRG4", "SPARC", "FGFR4"))
dev.off()

rm(list = ls())
gc();gc()
