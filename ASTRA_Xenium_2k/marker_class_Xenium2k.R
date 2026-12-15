library(Seurat)
library(ggplot2)
library(patchwork)
library(dplyr)
library(RColorBrewer)
library(scales)

set.seed(1234)

lung <- readRDS("lung_sub_sketch_ProjectData_subannotation.rds")

marker_label <- rep(c("Unassigned"), length = length(lung$orig.ident))
names(marker_label) <- names(lung$orig.ident)

num <- 1

# raw count
DefaultAssay(lung) <- "Xenium"
lung[["Xenium"]] <- JoinLayers(lung[["Xenium"]])

# extract tumor and alveolar epithelial cell sub-clusters (remove bronchiolar epithelium)
lung <- subset(lung, subset = subannotation %in% c("Well-differentiated tumor-1", "Well-differentiated tumor-2", "Well-differentiated tumor-3", "Well-differentiated tumor-4", "Well-differentiated tumor-5", "Tumor-1", "Tumor-2", "Tumor-3", "Tumor-4", "Tumor-5", "Tumor-6", "Tumor-7", "Tumor-8", "Tumor-9", "Tumor-10", "Tumor-11", "Tumor-12", "Tumor-13", "Tumor-14", "Tumor-15", "Tumor-16", "Tumor-17", "Tumor-18", "Hypoxic", "Proliferating", "EMT-like", "Basal-like", "Adjacent to fibroblast", "Adjacent to T cell", "Adjacent to plasma cell", "Adjacent to macrophage", "Adjacent to neutrophil", "Others",  "AT1", "AT2"))

if(c("SFTPC") %in% rownames(lung@assays$Xenium$counts)) {
 if(max(as(lung@assays$Xenium$counts, "dgCMatrix")["SFTPC",]) > num) {
  marker_label[which (names(lung$orig.ident) %in% WhichCells(object = lung, expression = SFTPC > num, slot = "counts"))] <- "AT2"
 }
}

if(c("SFTPB") %in% rownames(lung@assays$Xenium$counts) & c("SCGB3A2") %in% rownames(lung@assays$Xenium$counts)) {
 if(length(which(as(lung@assays$Xenium$counts, "dgCMatrix")["SFTPB",] > num & as(lung@assays$Xenium$counts, "dgCMatrix")["SCGB3A2",] > num)) > 0) {
  marker_label[which(names(lung$orig.ident) %in% WhichCells(object = lung, expression = SFTPB > num & SCGB3A2 > num, slot = "counts"))] <- "TRB-SC"
 }
}

if(c("SFTPB") %in% rownames(lung@assays$Xenium$counts) & c("SCGB3A2") %in% rownames(lung@assays$Xenium$counts) & c("SFTPC") %in% rownames(lung@assays$Xenium$counts)) {
  if(length(which(as(lung@assays$Xenium$counts, "dgCMatrix")["SFTPB",] > num & as(lung@assays$Xenium$counts, "dgCMatrix")["SCGB3A2",] > num & as(lung@assays$Xenium$counts, "dgCMatrix")["SFTPC",] > num)) > 0) {
   marker_label[which (names(lung$orig.ident) %in% WhichCells(object = lung, expression = SFTPC > num & SFTPB > num & SCGB3A2 > num, slot = "counts"))] <- "AT0"
  }
}

if(c("SFTPB") %in% rownames(lung@assays$Xenium$counts) & c("SCGB3A2") %in% rownames(lung@assays$Xenium$counts) & c("SCGB1A1") %in% rownames(lung@assays$Xenium$counts)) {
  if(length(which(as(lung@assays$Xenium$counts, "dgCMatrix")["SFTPB",] > num & as(lung@assays$Xenium$counts, "dgCMatrix")["SCGB3A2",] > num & as(lung@assays$Xenium$counts, "dgCMatrix")["SCGB1A1",] > num)) > 0) {
   marker_label[which (names(lung$orig.ident) %in% WhichCells(object = lung, expression = SFTPB > num & SCGB3A2 > num & SCGB1A1 > num, slot = "counts"))] <- "pre-TB-SC"
  }
}

# load full set
lung.merge <- readRDS("lung_xenium_merge_sketch_ProjectData.rds")
DefaultAssay(lung.merge) <- "Xenium"
lung.merge[["Type"]] <- rep(c("Others"), length = length(lung.merge$orig.ident))
lung.merge[["Type"]] <- marker_label

lung.merge$Type <- factor(x = lung.merge$Type, levels = c("AT2", "AT0", "TRB-SC", "pre-TB-SC", "Unassigned", "Others"))

# table
data <- table(lung.merge$Type, lung.merge$original)
write.table(data, file = "marker_class_count_Xenium2k.txt", sep = "\t", col.names = NA, row.names = T, append = F, quote = F)

# spatial plot
COL <- c("orange", "red", "darkgreen", "purple", "black", "#BFBFBF")
names(COL) <- c("AT2", "AT0", "TRB-SC", "pre-TB-SC", "Unassigned", "Others")

# plot
order <- data.frame(ID = unique(lung.merge$original), FOV = Images(lung.merge))

for (i in 1:36) {
    pdf(paste0("marker_class_Xenium2k/", order$ID[i], "_marker_class.pdf"), width=9, height=8)
    p <- ImageDimPlot(lung.merge, group.by = "Type", size = 0.3, cols=COL, border.size = NA, axes = TRUE, dark.background = FALSE, fov = order$FOV[i]) + NoGrid()
    p <- p & ggtitle(NULL)
    print(p)
    dev.off()
}

rm(list = ls())
gc();gc()
