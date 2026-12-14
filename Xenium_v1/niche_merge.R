library(Seurat)
library(dplyr)
library(patchwork)
library(ggplot2)
library(tidyverse)
library(reshape2)

set.seed(1234)

packageVersion("Seurat")

niche.k <- 12

lung <- readRDS("lung_xenium_merge_sketch_ProjectData_annotation.rds")

# Niche analysis in each sample
list <- SplitObject(lung, split.by = "original")
rm(lung)
lung_1 <- list$`TSU-32`
lung_1 <- BuildNicheAssay(object = lung_1, fov = "fov", group.by = "annotation", niches.k = niche.k, neighbors.k = 25)
lung_2 <- list$`TSU-33`
lung_2 <- BuildNicheAssay(object = lung_2, fov = "fov.2", group.by = "annotation", niches.k = niche.k, neighbors.k = 25)
lung_3 <- list$`TSU-42`
lung_3 <- BuildNicheAssay(object = lung_3, fov = "fov.3", group.by = "annotation", niches.k = niche.k, neighbors.k = 25)
lung_4 <- list$`TSU-43`
lung_4 <- BuildNicheAssay(object = lung_4, fov = "fov.4", group.by = "annotation", niches.k = niche.k, neighbors.k = 25)
lung_5 <- list$`TSU-44`
lung_5 <- BuildNicheAssay(object = lung_5, fov = "fov.5", group.by = "annotation", niches.k = niche.k, neighbors.k = 25)


# Merge niche matrices
lung <- merge(lung_1, y = c(lung_2, lung_3, lung_4, lung_5))

rm(list)
rm(lung_1)
rm(lung_2)
rm(lung_3)
rm(lung_4)
rm(lung_5)

DefaultAssay(lung) <- "niche"
lung <- ScaleData(lung)

# K-means clustering of the merged niche matrix
results <- kmeans(x = t(lung[["niche"]]@scale.data), centers = niche.k, nstart = 30)

lung[["mergedniches"]] <- results[["cluster"]]
lung$mergedniches <- factor(x = lung$mergedniches, levels = sort(as.numeric(unique(lung$mergedniches))))


# Write a table
table(lung$annotation, lung$mergedniches)
data <- table(lung$annotation, lung$mergedniches)
write.table(data, file = "merged_niche_annotation.txt", sep = "\t", col.names = NA, row.names = T, append = F, quote = F)
data2 <- melt(data/sum(data), varnames=c("CellType", "Niche"), value.name = "Rate")

# Output a dotplot
N <- length(sort(as.numeric(unique(lung$mergedniches))))
COL <- DiscretePalette(N, palette = "parade")

pdf("dot_plot_merged_niche.pdf", width = 7, height = 6)
ggplot(data2, aes(x = Niche, y =  fct_rev(CellType))) +  labs(x = "Niche", y = "Cell-type group") +
	      geom_point(aes(size = Rate, colour = as.factor(Niche))) +
	      scale_size_area(breaks = c(0, 0.01, 0.02, 0.05, 0.1), max_size = 10, oob = scales::squish, limits = c(0, 0.1), labels = c("0","0.01","0.02","0.05","0.1+")) +
	      scale_colour_manual(values = COL) +
	      theme_bw() +
	      theme(panel.grid=element_blank(), axis.ticks = element_blank()) +
	      scale_x_continuous(breaks = c(1:12))
dev.off()

saveRDS(lung, file = "lung_niche_merge_kmeans.rds")

rm(list = ls())
gc();gc()
