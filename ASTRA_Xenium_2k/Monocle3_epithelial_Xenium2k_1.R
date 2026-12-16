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

lung <- readRDS("lung_sub_sketch_ProjectData_subannotation.rds")

# extract tumor and alveolar epithelial cells and remove bronchiolar epithelium
lung <- subset(lung, subset = subannotation %in% c("Well-differentiated tumor-1", "Well-differentiated tumor-2", "Well-differentiated tumor-3", "Well-differentiated tumor-4", "Well-differentiated tumor-5", "Tumor-1", "Tumor-2", "Tumor-3", "Tumor-4", "Tumor-5", "Tumor-6", "Tumor-7", "Tumor-8", "Tumor-9", "Tumor-10", "Tumor-11", "Tumor-12", "Tumor-13", "Tumor-14", "Tumor-15", "Tumor-16", "Tumor-17", "Tumor-18", "Hypoxic", "Proliferating", "EMT-like", "Basal-like", "Adjacent to fibroblast", "Adjacent to T cell", "Adjacent to plasma cell", "Adjacent to macrophage", "Adjacent to neutrophil", "Others",  "AT1", "AT2"))

# sketch_sub assay
DefaultAssay(lung) <- "sketch_sub"
lung

genedata <- as.data.frame(x = rownames(lung), row.names = rownames(lung))
colnames(genedata) <- "gene_short_name"
cds <- new_cell_data_set(lung[["sketch_sub"]]$counts, cell_metadata = lung[[]][colnames(lung[["sketch_sub"]]),], gene_metadata = genedata)


# plot
# colors
orange_pal <- colorRampPalette(c("#FFE0B2", "#E65100"))
red_pal <- colorRampPalette(c("#FFCDD2", "#B71C1C"))
blue_pal <- colorRampPalette(c("#B3E5FC", "#0D47A1"))
gray_pal <- colorRampPalette(c("#CCCCCC", "#333333"))
COL <- c(orange_pal(5), blue_pal(18), "purple", "#008B00", "gold", "green", gray_pal(6), "#FF1493", "#FF00FF", "cyan")

names(COL) <- c("Well-differentiated tumor-1", "Well-differentiated tumor-2", "Well-differentiated tumor-3", "Well-differentiated tumor-4", "Well-differentiated tumor-5", "Tumor-1", "Tumor-2", "Tumor-3", "Tumor-4", "Tumor-5", "Tumor-6", "Tumor-7", "Tumor-8", "Tumor-9", "Tumor-10", "Tumor-11", "Tumor-12", "Tumor-13", "Tumor-14", "Tumor-15", "Tumor-16", "Tumor-17", "Tumor-18", "Hypoxic", "Proliferating", "EMT-like", "Basal-like", "Adjacent to fibroblast", "Adjacent to T cell", "Adjacent to plasma cell", "Adjacent to macrophage", "Adjacent to neutrophil", "Others",  "AT1", "AT2", "Bronchiolar epithelium")

big_palette <- c(
  DiscretePalette(36, palette = "polychrome"),
  DiscretePalette(26, palette = "alphabet"),
  DiscretePalette(26, palette = "alphabet2"),
  DiscretePalette(32, palette = "glasbey")
)

COL2 <- big_palette[1:length(unique(lung$original))]
names(COL2) <- unique(sort(lung$original))

DATA <- read.table("case.txt", header=T, comment.char = "") # a case list (case ID and subtype colors)
COL3 <- DATA$Col
names(COL3) <- DATA$Case

rm(lung)

cds <- preprocess_cds(cds, num_dim = 30)
cds <- reduce_dimension(cds)
cds <- cluster_cells(cds)
cds <- learn_graph(cds)

pdf("monocle3_epithelial_Xenium2k_1.pdf", width = 12, height = 10)
p1 <- plot_cells(cds, color_cells_by = "partition")
p2 <- plot_cells(cds, color_cells_by = "subannotation", label_groups_by_cluster = FALSE, label_leaves = FALSE, label_branch_points = TRUE, label_principal_points = TRUE) + scale_colour_manual(values = COL)
p3 <- plot_cells(cds, color_cells_by = "original", label_groups_by_cluster = FALSE, label_leaves = TRUE, label_branch_points = FALSE) + scale_colour_manual(values = COL2) # colored by each case
p4 <- plot_cells(cds, color_cells_by = "original", label_groups_by_cluster = FALSE, label_leaves = TRUE, label_branch_points = FALSE) + scale_colour_manual(values = COL3) # colored by AIS/MIA or IA
wrap_plots(p1, p2, p3, p4, ncol = 2)
dev.off()

saveRDS(cds, file = "lung_monocle3_epithelial_Xenium2k_1.rds")

rm(list = ls())
gc();gc()
