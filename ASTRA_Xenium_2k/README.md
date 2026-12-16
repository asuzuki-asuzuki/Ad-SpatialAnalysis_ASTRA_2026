# ASTRA Xenium 2k analysis

## Requirements
R (>=4.0; tested with 4.4.3)

The following R packages are required.
1. Seurat (v5.4.0)
2. Monocle 3 (v1.3.7)

It generally takes only several tens of minutes for installlation of these packages.  
For conducting analyses, it usually takes short time but sometimes it takes several hours depending on the number of samples. Memory requirements depend on the data size.

## Analysis
### Basic analysis of Xenium 2k data
- [Xenium2k_Seurat_merge.R](./Xenium2k_Seurat_merge.R): merging Seurat objects of all samples.
- [Xenium2k_Seurat_merge_sketch.R](./Xenium2k_Seurat_merge_sketch.R): basic analysis for subsampled data (sketch analysis).
- [Xenium2k_Seurat_merge_sketch_ProjectData.R](./Xenium2k_Seurat_merge_sketch_ProjectData.R): projection full merged data to the sketch data.

### Analysis of epithelial cells
- [Xenium2k_Seurat_sub_epithelial_sketch.R](./Xenium2k_Seurat_sub_epithelial_sketch.R): basic analysis of epithelial sub-clusters by Seurat.
- [Xenium2k_Seurat_sub_epithelial_sketch_FindMarkers.R](./Xenium2k_Seurat_sub_epithelial_sketch_FindMarkers.R): extraction of DEGs in each cluster using the sketch data.
- [Xenium2k_Seurat_sub_epithelial_sketch_ProjectData.R](./Xenium2k_Seurat_sub_epithelial_sketch_ProjectData_subannotation.R): projection full merged data to the sketch data.
- [Xenium2k_Seurat_sub_epithelial_sketch_ProjectData_subannotation.R](./Xenium2k_Seurat_sub_epithelial_sketch_ProjectData_subannotation.R): set cell subtype annotation in each cluster.
- [marker_class_Xenium2k.R](./marker_class_Xenium2k.R): classifying epithelial cell types (tumor cells and alveolar epithelial cells) considering marker genes (SFTPC, SFTPB, SCGB3A2, SCGB1A1).

### Trajectory analysis of epithelial cells (tumor cells and alveolar epithelial cells)
- [Monocle3_epithelial_Xenium2k_1.R](./Monocle3_epithelial_Xenium2k_1.R): constructing trajectories by Monocle 3.
- [Monocle3_epithelial_Xenium2k_2.R](./Monocle3_epithelial_Xenium2k_2.R): calculating pseudotime and generating plots.
