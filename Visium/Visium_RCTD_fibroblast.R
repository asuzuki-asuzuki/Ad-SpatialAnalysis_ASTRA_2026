library(dplyr)
library(tidyverse)
library(pheatmap)
library(Seurat)
library(ggplot2)
library(patchwork)
library(future)
library(spacexr)

set.seed(1234)

packageVersion("Seurat")
packageVersion("spacexr")

Fun_lotate <- function(loc, do){
    c = do *pi/180
    x = loc[1]
    y = loc[2]
    x2 = x*cos(c) - y * sin(c)
    y2 = x*sin(c) + y * cos(c)
    return(c(x2, y2))
}


# Annotated Xenium reference dataset
Xenium.obj <- readRDS("Xenium_v1/lung_sub_fibroblast_sketch_ProjectData_subannotation.rds")
Xenium.obj <- subset(Xenium.obj, subset = original %in% c("<SAMPLE ID>"))
Xenium.obj <- subset(Xenium.obj, subset = subannotation %in% c("Fibroblast-1", "Fibroblast-2", "Fibroblast-3", "Fibroblast-4", "Fibroblast-5", "Fibroblast-6", "Alveolar fibroblast"))

Idents(Xenium.obj) <- "subannotation"
Xenium.obj[["Xenium"]] <- JoinLayers(Xenium.obj[["Xenium"]])
refCount <- as.matrix(Xenium.obj[["Xenium"]]$counts)
cell_types <- Xenium.obj@meta.data$subannotation
names(cell_types) <- colnames(Xenium.obj)
cell_types <- as.factor(cell_types)
nUMI <- Xenium.obj@meta.data$nCount_Xenium
names(nUMI) <- colnames(Xenium.obj)
reference <- Reference(refCount, cell_types, nUMI, require_int = F, n_max_cells = 5000, min_UMI = 10)


# Visium dataset after deconvolution
Visium.obj <- readRDS("lung_Visiumobj_RCTD.rds")

# Fibroblast => >0.25
Cell <- colnames(Visium.obj)[which(Visium.obj$Fibroblast > 0.25)]
length(Cell)
Visium.obj <- subset(Visium.obj, cells = Cell)

DefaultAssay(Visium.obj) <- "Spatial"
Visium_count <- as.matrix(Visium.obj[["Spatial"]]$counts)
nUMI_Visium  <- Visium.obj@meta.data$nCount_Spatial
names(nUMI_Visium) <- colnames(Visium.obj)
Visium_data <- SpatialRNA(counts = Visium_count, nUMI = nUMI_Visium, use_fake_coords=T)

# RCTD deconvolution
myRCTD <- create.RCTD(Visium_data, reference, max_cores = 1, CELL_MIN_INSTANCE = 20)
myRCTD <- run.RCTD(myRCTD, doublet_mode = 'full')

saveRDS(myRCTD, 'RCTD_Visium_full_Fibroblast.rds')

weights <- myRCTD@results$weights
norm_weights <- normalize_weights(weights)
nrow(norm_weights)
Visium.obj <- subset(x = Visium.obj, cells = rownames(norm_weights))
ncol(Visium.obj)
Visium.obj <- AddMetaData(Visium.obj, metadata = norm_weights)

library(pheatmap)
visium_cluster = Visium.obj@meta.data[rownames(norm_weights), "seurat_clusters"]
cluste_inf <- as.data.frame(cbind(Visium_cluster = paste0(rep("C", n = length(visium_cluster)), visium_cluster)))
rownames(cluste_inf) <- rownames(norm_weights)
cluster_order <- order((cluste_inf$Visium_cluster))

filePath = "./Deconv_heatmap_Fibroblast.pdf"
pdf(filePath, width = 10, height = 8)
pheatmap(norm_weights[cluster_order,], show_rownames = F, show_colnames = T, annotation_row = cluste_inf, cluster_row = T)
dev.off()

write.table(norm_weights, file = "RCTD_Fibroblast.txt", quote = F, col.names = NA, sep = "\t")

# Visualization
library(Polychrome)
source("./VIS_topic.R")
theta = norm_weights
Pos = Visium.obj@images$slice1@coordinates[,c(4,5)]
new_coord <-  t(apply(Pos, 1, Fun_lotate, -90))

colnames(new_coord) = c("x", "y")
require(scales)

Cell <- c("Fibroblast-1","Fibroblast-2", "Fibroblast-3", "Fibroblast-4", "Fibroblast-5", "Fibroblast-6", "Alveolar fibroblast", "Adjacent to tumor-1", "Adjacent to tumor-2", "Adjacent to other stromal cell", "T cell infiltrated")
COL <- DiscretePalette(24, palette = "polychrome", shuffle = FALSE)
COL <- COL[14:24]
names(COL) <- Cell

OK <- colnames(theta)
names(OK) <- seq(ncol(theta))
OK <- factor(x = OK, levels = Cell)

p <- vizAllTopics(theta, new_coord, topicOrder = as.numeric(names(sort(OK))), topicCols = COL[sort(OK)], showLegend = TRUE, r = 65, lwd = 0.000001)
filePath = "./Decon_VisTopic_Fibroblast.pdf"
ggsave(file = filePath, plot = p, dpi = 100, width = 15, height = 15)

p1_lists <- list()

for (clus in colnames(norm_weights)) {
	p1 <- SpatialFeaturePlot(Visium.obj, features = c(clus), alpha = c(0.1, 1))	
	p1_lists <- c(p1_lists, list(p1))
}

filePath <- paste0("./Decov_pct_Fibroblast.pdf")
ggsave(file = filePath, plot = wrap_plots(p1_lists), dpi = 100, width = 15, height = 10)

filePath <- paste0("./Decov_pct_Fibroblast.svg")
ggsave(file = filePath, plot = wrap_plots(p1_lists), dpi = 100, width = 15, height = 10)

saveRDS(Visium.obj, 'lung_Visiumobj_RCTD_Fibroblast.rds')

rm(list = ls())
gc();gc()
