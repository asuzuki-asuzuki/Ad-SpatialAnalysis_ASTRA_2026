# Xenium v1 analysis

## Requirements
R (>=4.0; tested with 4.3.2)

The following R packages are required.
1. Seurat (v5.0.3)
2. Monocle 3 (v1.3.7)

It generally takes only several tens of minutes for installlation of these packages.  
For conducting analyses, it usually takes short time but sometimes it takes several hours depending on the number of samples. Memory requirements depend on the data size.

## Analysis
### Basic analysis of Xenium data
- [Xenium_Seurat.R](./Xenium_Seurat.R): basic analysis (dimentional reduction, clustering, etc.) by Seurat in each sample.
- [Xenium_Seurat_merge.R](./Xenium_Seurat_merge.R): merging Seurat objects of all samples.
- [Xenium_Seurat_merge_sketch.R](./Xenium_Seurat_merge_sketch.R): basic analysis for subsampled data (sketch analysis).
- [Xenium_Seurat_merge_sketch_ProjectData.R](./Xenium_Seurat_merge_sketch_ProjectData.R): projection full merged data to the sketch data.
- [Xenium_Seurat_merge_sketch_FindMarkers.R](./Xenium_Seurat_merge_sketch_FindMarkers.R): extraction of DEGs in each cluster using the sketch data.
- [Xenium_Seurat_merge_featureplot.R](./Xenium_Seurat_merge_featureplot.R): maker gene expression (raw count) on the UMAP plot in the sketch and full data.
- [Xenium_Seurat_merge_sketch_ProjectData_annotation.R](./Xenium_Seurat_merge_sketch_ProjectData_annotation.R): set cell type annotation in each cluster.

### Cellular niche analysis
<I>Preproceccing and niche analysis for each sample and merging all the niche matrices</I><br>
- [niche_merge.R](./niche_merge.R): niche analysis for each sample and merge all the niche matrices.

### Analysis of epithelial cells (tumor cells and alveolar epithelial cells)
- [Xenium_Seurat_sub_epithelial_sketch.R](./Xenium_Seurat_sub_epithelial_sketch.R): basic analysis of epithelial sub-clusters by Seurat.
- [Xenium_Seurat_sub_epithelial_sketch_FindMarkers.R](./Xenium_Seurat_sub_epithelial_sketch_FindMarkers.R): extraction of DEGs in each cluster using the sketch data.
- [Xenium_Seurat_sub_epithelial_sketch_ProjectData.R](./Xenium_Seurat_sub_epithelial_sketch_ProjectData_subannotation.R): projection full merged data to the sketch data.
- [Xenium_Seurat_sub_epithelial_sketch_ProjectData_subannotation.R](./Xenium_Seurat_sub_epithelial_sketch_ProjectData_subannotation.R): set cell subtype annotation in each cluster.
- [marker_class.R](./marker_class.R): classifying epithelial cell types considering marker genes (SFTPC, SFTPB, SCGB3A2, SCGB1A1).


### Trajectory analysis of epithelial cells (tumor cells and alveolar epithelial cells)
- [Monocle3_epithelial_1.R](./Monocle3_epithelial_1.R): constructing trajectories by Monocle 3.
- [Monocle3_epithelial_2.R](./Monocle3_epithelial_2.R): calculating pseudotime and generating plots.
- [Monocle3_epithelial_3.R](./Monocle3_epithelial_3.R): generating plots.

### Analysis of fibroblasts
- [Xenium_Seurat_sub_fibroblast_sketch.R](./Xenium_Seurat_sub_fibroblast_sketch.R): basic analysis of epithelial sub-clusters by Seurat.
- [Xenium_Seurat_sub_fibroblast_sketch_FindMarkers.R](./Xenium_Seurat_sub_fibroblast_sketch_FindMarkers.R): extraction of DEGs in each cluster using the sketch data.
- [Xenium_Seurat_sub_fibroblast_sketch_ProjectData.R](./Xenium_Seurat_sub_fibroblast_sketch_ProjectData_subannotation.R): projection full merged data to the sketch data.
- [Xenium_Seurat_sub_fibroblast_sketch_ProjectData_subannotation.R](./Xenium_Seurat_sub_fibroblast_sketch_ProjectData_subannotation.R): set cell subtype annotation in each cluster.

### Trajectory analysis of fibroblasts (pure fibroblast sub-clusters)
- [Monocle3_fibroblast_1.R](./Monocle3_fibroblast_1.R): constructing trajectories by Monocle 3.
- [Monocle3_fibroblast_2.R](./Monocle3_fibroblast_2.R): calculating pseudotime and generating plots.
- [Monocle3_fibroblast_3.R](./Monocle3_fibroblast_3.R): generating plots.



