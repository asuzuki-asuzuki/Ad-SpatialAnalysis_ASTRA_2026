library(Seurat)
library(ggplot2)
library(patchwork)
library(dplyr)

set.seed(1234)
packageVersion("Seurat")

library(future)
plan("multisession", workers = 8)

lung <- readRDS("lung_sub_epithelial_sketch.rds")
lung

# sketch assay
DefaultAssay(lung) <- "sketch"
lung

table(lung$seurat_clusters)
lung[["sketch"]] <- JoinLayers(lung[["sketch"]])

lung.markers <- FindAllMarkers(lung, only.pos = TRUE, min.pct = 0.25, logfc.threshold = 0.25)

top10 <- lung.markers %>% group_by(cluster) %>% top_n(n = 10, wt = avg_log2FC)
write.table(top10, "sub_epithelial_top10_xenium.csv",append = FALSE, quote = TRUE, sep = ",", row.names = TRUE, col.names = NA)
write.table(lung.markers, "sub_epithelial_all_xenium.csv",append = FALSE, quote = TRUE, sep = ",", row.names = TRUE, col.names = NA)

rm(list = ls())
gc();gc()
