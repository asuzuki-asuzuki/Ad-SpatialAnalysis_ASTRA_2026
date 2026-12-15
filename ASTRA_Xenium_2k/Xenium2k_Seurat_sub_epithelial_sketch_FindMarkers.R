library(Seurat)
library(ggplot2)
library(patchwork)
library(dplyr)

set.seed(1234)
packageVersion("Seurat")

library(future)
plan("multisession", workers = 8)

lung.merge <- readRDS("lung_sub_sketch.rds")
lung.merge

# sketch_sub assay
DefaultAssay(lung.merge) <- "sketch_sub"
lung.merge

lung.markers <- FindAllMarkers(lung.merge, only.pos = TRUE, min.pct = 0.25, logfc.threshold = 0.25)
top10 <- lung.markers %>% group_by(cluster) %>% top_n(n = 10, wt = avg_log2FC)
write.table(top10, "top10_sub.csv",append = FALSE, quote = TRUE, sep = ",", row.names = TRUE, col.names = NA)
write.table(lung.markers, "all_sub.csv",append = FALSE, quote = TRUE, sep = ",", row.names = TRUE, col.names = NA)

rm(list = ls())
gc();gc()
