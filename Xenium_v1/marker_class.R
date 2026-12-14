library(Seurat)
library(ggplot2)
library(patchwork)
library(dplyr)
library(RColorBrewer)
library(scales)

set.seed(1234)

lung <- readRDS("lung_sub_sketch_ProjectData_subannotation.rds") # load epithelial sub-clusters

marker_label <- rep(c("Unassigned"), length = length(lung$orig.ident))
names(marker_label) <- names(lung$orig.ident)
num <- 2

# raw count
DefaultAssay(lung) <- "Xenium"
lung[["Xenium"]] <- JoinLayers(lung[["Xenium"]])

# assign tumor or alveolar epithelial cells to marker classes
if(c("SFTPC") %in% rownames(lung@assays$Xenium$counts)) {
 if(max(lung@assays$Xenium$counts["SFTPC",]) > num) {
  marker_label[which (names(lung$orig.ident) %in% WhichCells(object = lung, expression = SFTPC > num, slot = "counts"))] <- "AT2"
 }
}

if(c("SFTPB") %in% rownames(lung@assays$Xenium$counts) & c("SCGB3A2") %in% rownames(lung@assays$Xenium$counts)) {
 if(length(which(lung@assays$Xenium$counts["SFTPB",] > num & lung@assays$Xenium$counts["SCGB3A2",] > num)) > 0) {
  marker_label[which (names(lung$orig.ident) %in% WhichCells(object = lung, expression = SFTPB > num & SCGB3A2 > num, slot = "counts"))] <- "TRB-SC"
 }
}

if(c("SFTPB") %in% rownames(lung@assays$Xenium$counts) & c("SCGB3A2") %in% rownames(lung@assays$Xenium$counts) & c("SFTPC") %in% rownames(lung@assays$Xenium$counts)) {
  if(length(which(lung@assays$Xenium$counts["SFTPB",] > num & lung@assays$Xenium$counts["SCGB3A2",] > num & lung@assays$Xenium$counts["SFTPC",] > num)) > 0) {
   marker_label[which (names(lung$orig.ident) %in% WhichCells(object = lung, expression = SFTPC > num & SFTPB > num & SCGB3A2 > num, slot = "counts"))] <- "AT0"
  }
}

if(c("SFTPB") %in% rownames(lung@assays$Xenium$counts) & c("SCGB3A2") %in% rownames(lung@assays$Xenium$counts) & c("SCGB1A1") %in% rownames(lung@assays$Xenium$counts)) {
  if(length(which(lung@assays$Xenium$counts["SFTPB",] > num & lung@assays$Xenium$counts["SCGB3A2",] > num & lung@assays$Xenium$counts["SCGB1A1",] > num)) > 0) {
   marker_label[which (names(lung$orig.ident) %in% WhichCells(object = lung, expression = SFTPB > num & SCGB3A2 > num & SCGB1A1 > num, slot = "counts"))] <- "pre-TB-SC"
  }
}


# load all cells for considering all cells
lung.merge <- readRDS("lung_xenium_merge_sketch_ProjectData_annotation.rds") # load full set
DefaultAssay(lung.merge) <- "Xenium"
lung.merge[["Type"]] <- rep(c("Others"), length = length(lung.merge$orig.ident)) # set cells other than tumor/alveolar epithelial cells to "Others"
lung.merge[["Type"]] <- marker_label
lung.merge$Type <- factor(x = lung.merge$Type, levels = c("AT2", "AT0", "TRB-SC", "pre-TB-SC", "Unassigned", "Others"))

# table
data <- table(lung.merge$Type, lung.merge$original)
write.table(data, file = "marker_class_count.txt", sep = "\t", col.names = NA, row.names = T, append = F, quote = F)

COL <- c("orange", "red", "darkgreen", "purple", "black", "#BFBFBF")
names(COL) <- c("AT2", "AT0", "TRB-SC", "pre-TB-SC", "Unassigned", "Others")

# spatial plots
pdf("TSU-32_marker_class.pdf", width=9, height=8)
p <- ImageDimPlot(lung.merge, group.by = "Type", size = 0.3, cols=COL, border.size = NA, axes = TRUE, dark.background = FALSE, fov = "fov") + NoGrid()
p <- p & ggtitle(NULL)
p
dev.off()

pdf("TSU-33_marker_class.pdf", width=9, height=8)
p <- ImageDimPlot(lung.merge, group.by = "Type", size = 0.3, cols=COL, border.size = NA, axes = TRUE, dark.background = FALSE, fov = "fov.2") + NoGrid()
p <- p & ggtitle(NULL)
p
dev.off()

pdf("TSU-42_marker_class.pdf", width=9, height=8)
p <- ImageDimPlot(lung.merge, group.by = "Type", size = 0.3, cols=COL, border.size = NA, axes = TRUE, dark.background = FALSE, fov = "fov.3") + NoGrid()
p <- p & ggtitle(NULL)
p
dev.off()

pdf("TSU-43_marker_class.pdf", width=9, height=8)
p <- ImageDimPlot(lung.merge, group.by = "Type", size = 0.3, cols=COL, border.size = NA, axes = TRUE, dark.background = FALSE, fov = "fov.4") + NoGrid()
p <- p & ggtitle(NULL)
p
dev.off()

pdf("TSU-44_marker_class.pdf", width=9, height=8)
p <- ImageDimPlot(lung.merge, group.by = "Type", size = 0.3, cols=COL, border.size = NA, axes = TRUE, dark.background = FALSE, fov = "fov.5") + NoGrid()
p <- p & ggtitle(NULL)
p
dev.off()

rm(list = ls())
gc();gc()
