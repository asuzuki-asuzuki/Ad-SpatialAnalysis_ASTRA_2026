library(Seurat)
library(ggplot2)
library(patchwork)
library(dplyr)

set.seed(1234)

packageVersion("Seurat")

lung.data <- Read10X(data.dir = "<PATH>") # load output of 10x Space Ranger (filtered_feature_bc_matrix)

# RNA
lung <- CreateSeuratObject(lung.data$'Gene Expression', assay="Spatial")

# image
image <- Read10X_Image(image.dir = "<PATH2>") # load output of 10x Space Ranger (spatial)
image <- image[Cells(x = lung)]
DefaultAssay(object = image) <- "Spatial"
lung[["slice1"]] <- image

# Protein
rownames(x = lung.data[["Antibody Capture"]]) <- gsub(pattern = "PTPRC.1", replacement = "CD45RA", x = rownames(x = lung.data[["Antibody Capture"]]), fixed = TRUE)
rownames(x = lung.data[["Antibody Capture"]]) <- gsub(pattern = "PTPRC.2", replacement = "CD45RO", x = rownames(x = lung.data[["Antibody Capture"]]), fixed = TRUE)
rownames(x = lung.data[["Antibody Capture"]]) <- gsub(pattern = ".1", replacement = "", x = rownames(x = lung.data[["Antibody Capture"]]), fixed = TRUE)
lung[["Protein"]] <- CreateAssayObject(lung.data$'Antibody Capture')

# number of spots
ncol(lung@assays$Spatial$counts)
ncol(lung@assays$Protein$counts)

# Protein assay
DefaultAssay(lung) <- "Protein"

lung <- NormalizeData(lung, assay = "Protein", normalization.method = "CLR")

# RNA assay
DefaultAssay(lung) <- "Spatial"

pdf("Visium_nCount_RNA.pdf")
plot1 <- VlnPlot(lung, features = "nCount_Spatial", pt.size = 0.1) + NoLegend()
plot2 <- SpatialFeaturePlot(lung, features = "nCount_Spatial") + theme(legend.position = "right")
wrap_plots(plot1, plot2)
dev.off()

lung <- SCTransform(lung, assay = "Spatial", verbose = FALSE)
lung <- RunPCA(lung, assay = "SCT", verbose = FALSE)
lung <- FindNeighbors(lung, reduction = "pca", dims = 1:30)
lung <- FindClusters(lung, verbose = FALSE)
lung <- RunUMAP(lung, reduction = "pca", dims = 1:30)

pdf("UMAP_cluster.pdf", width = 18, height = 8)
p1 <- DimPlot(lung, reduction = "umap", label = TRUE)
p2 <- SpatialDimPlot(lung, label = TRUE, label.size = 3, repel = TRUE, pt.size.factor = 3)
p1 + p2
dev.off()

saveRDS(lung, file = "lung_visium.rds")

