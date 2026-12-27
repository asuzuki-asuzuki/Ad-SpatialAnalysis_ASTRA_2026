# Visium analysis

## Requirements
R (>=4.0; tested with 4.3.2)

The following R packages are required.
1. Seurat (v5.0.3)
2. spacexr (v2.2.1)

It generally takes only several tens of minutes for installlation of these packages.  
For conducting analyses, it usually takes short time but sometimes it takes several hours depending on the number of samples. Memory requirements depend on the data size.

## Analysis
### Basic analysis of Visium data in each section
- [Visium_Seurat.R](./Visium_Seurat.R): basic analysis (dimentional reduction, clustering, etc.) by Seurat.
### Deconvolution analysis by Xenium v1 data in each section
- [Visium_RCTD.R](./Visium_RCTD.R): deconvolution analysis using Xenium v1 annotations.
- [Visium_RCTD_fibroblast.R](./Visium_RCTD_fibroblast.R): deconvolution analysis using Xenium v1 sub-annotations of fibroblasts.



