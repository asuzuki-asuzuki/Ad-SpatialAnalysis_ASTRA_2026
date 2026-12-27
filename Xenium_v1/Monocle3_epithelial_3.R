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

# pseudotime
cds <- order_cells(cds, root_pr_nodes="Y_14")
P <- cds@principal_graph_aux$UMAP$pseudotime

# re-loading Seurat object
lung <- readRDS("lung_sub_epithelial_sketch_ProjectData_subannotation.rds")
DefaultAssay(lung) <- "sketch"

# set pseudotime to Seurat object metadata
lung[["cellname"]] <- colnames(lung)
lung <- subset(lung, subset = cellname %in% names(P))
lung[["pseudotime"]] <- P

# spatial plots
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
pdf("monocle3_epithelial_marker_genes.pdf")
plot_cells(cds, genes=c("SFTPC", "SFTPB", "SCGB3A2", "KRT8"))
dev.off()

# 18 genes (morans_I > 0.3)
pdf("monocle3_epithelial_DEG.pdf", width = 9, height = 9)
plot_cells(cds, genes=c("VMO1", "SFTPC", "SCGB3A2", "MUC5B", "RPS4Y1", "SFTPB", "TNFRSF13B", "SPP1", "CXCL14", "SCGB3A1", "TM4SF18", "CD74", "PDCD1", "IDO1", "GREM2", "MKI67", "HLA-DPB1", "SFTPD"))
dev.off()


rm(list = ls())
gc();gc()
