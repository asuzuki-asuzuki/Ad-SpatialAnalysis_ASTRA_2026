library(Seurat)
library(ggplot2)

set.seed(1234)
packageVersion("Seurat")

lung_32 <- readRDS("../TSU-32_FFPE/lung_xenium.rds")
lung_33 <- readRDS("../TSU-33_FFPE/lung_xenium.rds")
lung_42 <- readRDS("../TSU-42_FFPE/lung_xenium.rds")
lung_43 <- readRDS("../TSU-43_FFPE/lung_xenium.rds")
lung_44 <- readRDS("../TSU-44_FFPE/lung_xenium.rds")

lung_32$original <- "TSU-32"
lung_33$original <- "TSU-33"
lung_42$original <- "TSU-42"
lung_43$original <- "TSU-43"
lung_44$original <- "TSU-44"

lung.merge <- merge(lung_32, y = c(lung_33, lung_42, lung_43, lung_44), add.cell.ids = c("lung_32", "lung_33", "lung_42", "lung_43", "lung_44"), project = "LUAD")

# number of spots
length(lung.merge@meta.data$original)
table(lung.merge@meta.data$original)

rm(lung_32)
rm(lung_33)
rm(lung_42)
rm(lung_43)
rm(lung_44)

saveRDS(lung.merge, file = "lung_xenium_merge.rds")

rm(list = ls())
gc();gc()
