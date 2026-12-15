library(Seurat)
library(ggplot2)
library(patchwork)
library(dplyr)

set.seed(1234)

packageVersion("Seurat")

lung.merge <- readRDS("lung_sub_sketch_ProjectData.rds")

# Xenium assay
DefaultAssay(lung.merge) <- "Xenium"
lung.merge

# 36 subclusters
lung.merge$cluster_full <- factor(x = lung.merge$cluster_full, levels = c("0", "1", "2", "3", "4", "5", "6", "7", "8", "9", "10", "11", "12", "13", "14", "15", "16", "17", "18", "19", "20", "21", "22", "23", "24", "25", "26", "27", "28", "29", "30", "31", "32", "33", "34", "35"))

Idents(object = lung.merge) <- "cluster_full"
new.clutser.id <- c("AT1", "Well-differentiated tumor-1", "Well-differentiated tumor-2", "Well-differentiated tumor-3", "Adjacent to fibroblast", "Tumor-1", "Tumor-2", "Tumor-3", "Tumor-4", "Tumor-5", "Bronchiolar epithelium", "Others", "Well-differentiated tumor-4", "Adjacent to T cell", "Adjacent to macrophage", "Tumor-6", "Tumor-7", "Tumor-8", "AT2", "Tumor-9", "Tumor-10", "Adjacent to neutrophil", "Tumor-11", "Tumor-12", "Well-differentiated tumor-5", "EMT-like", "Proliferating", "Tumor-13", "Tumor-14", "Adjacent to plasma cell", "Tumor-15", "Basal-like", "Tumor-16", "Hypoxic", "Tumor-17", "Tumor-18")
names(new.clutser.id) <- levels(lung.merge)
lung.merge <- RenameIdents(lung.merge, new.clutser.id)

# set metadata "subannotation"
lung.merge[["subannotation"]] <- Idents(lung.merge)
lung.merge$subannotation <- factor(x = lung.merge$subannotation, levels = c("Well-differentiated tumor-1", "Well-differentiated tumor-2", "Well-differentiated tumor-3", "Well-differentiated tumor-4", "Well-differentiated tumor-5", "Tumor-1", "Tumor-2", "Tumor-3", "Tumor-4", "Tumor-5", "Tumor-6", "Tumor-7", "Tumor-8", "Tumor-9", "Tumor-10", "Tumor-11", "Tumor-12", "Tumor-13", "Tumor-14", "Tumor-15", "Tumor-16", "Tumor-17", "Tumor-18", "Hypoxic", "Proliferating", "EMT-like", "Basal-like", "Adjacent to fibroblast", "Adjacent to T cell", "Adjacent to plasma cell", "Adjacent to macrophage", "Adjacent to neutrophil", "Others",  "AT1", "AT2", "Bronchiolar epithelium"))

# Colors for subannottaion
orange_pal <- colorRampPalette(c("#FFE0B2", "#E65100"))
red_pal <- colorRampPalette(c("#FFCDD2", "#B71C1C"))
blue_pal <- colorRampPalette(c("#B3E5FC", "#0D47A1"))
gray_pal <- colorRampPalette(c("#CCCCCC", "#333333"))
COL <- c(orange_pal(5), blue_pal(18), "purple", "#008B00", "gold", "green", gray_pal(6), "#FF1493", "#FF00FF", "cyan")

names(COL) <- c("Well-differentiated tumor-1", "Well-differentiated tumor-2", "Well-differentiated tumor-3", "Well-differentiated tumor-4", "Well-differentiated tumor-5", "Tumor-1", "Tumor-2", "Tumor-3", "Tumor-4", "Tumor-5", "Tumor-6", "Tumor-7", "Tumor-8", "Tumor-9", "Tumor-10", "Tumor-11", "Tumor-12", "Tumor-13", "Tumor-14", "Tumor-15", "Tumor-16", "Tumor-17", "Tumor-18", "Hypoxic", "Proliferating", "EMT-like", "Basal-like", "Adjacent to fibroblast", "Adjacent to T cell", "Adjacent to plasma cell", "Adjacent to macrophage", "Adjacent to neutrophil", "Others",  "AT1", "AT2", "Bronchiolar epithelium")

pdf("sub_full_UMAP_cluster_subannotation.pdf", width = 12, height = 8)
p <- DimPlot(lung.merge, reduction = "full.sub_umap", group.by = c("subannotation"), label = TRUE, alpha = 0.5, repel=TRUE, cols = COL)
p
dev.off()

saveRDS(lung.merge, file = "lung_sub_sketch_ProjectData_subannotation.rds")

#count
id <- unique(lung.merge$original)
Cluster <- names(table(lung.merge$subannotation))
OK <- data.frame(Cluster)

for(i in 1:36) {
      tt <- table(lung.merge$subannotation[which(lung.merge$original == id[i])])
      OK[,id[i]] <- as.vector(tt)
}

write.table(OK, file = "numCell_subannotation.txt", sep = "\t", quote = FALSE, row.names = FALSE, col.names = TRUE)

rm(list = ls())
gc();gc()
