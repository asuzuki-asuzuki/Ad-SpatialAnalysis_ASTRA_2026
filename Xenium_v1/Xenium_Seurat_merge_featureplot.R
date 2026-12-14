library(Seurat)
library(dplyr)
library(patchwork)
library(ggplot2)

set.seed(1234)

packageVersion("Seurat")

lung <- readRDS("lung_xenium_merge_sketch_ProjectData_annotation.rds")

# Sketch assay
DefaultAssay(lung) <- "sketch"
lung

pdf("featureplot_sketch.pdf", width=32, height=21)
FeaturePlot(lung, features = c("SFTPC", "SFTPB", "SCGB3A2", "HOPX", "SCGB1A1", "LTBP2", "ACTA2", "PECAM1", "CD3E", "CD19", "CD68", "MZB1"), max.cutoff = "q90", slot="counts", reduction = "umap", ncol=4)
dev.off()


# Xenium assay
DefaultAssay(lung) <- "Xenium"
lung

pdf("featureplot_full.pdf", width=32, height=21)
FeaturePlot(lung, features = c("SFTPC", "SFTPB", "SCGB3A2", "HOPX", "SCGB1A1", "LTBP2", "ACTA2", "PECAM1", "CD3E", "CD19", "CD68", "MZB1"), max.cutoff = "q90", slot="counts", reduction = "full.umap", ncol=4, alpha=0.1)
dev.off()


rm(list = ls())
gc();gc()
