# Deconvolution and fibroblast subtype analysis

## Requirements
R (>=4.0; tested with 4.4.3)  

The following R packages are required.
1. InstaPrism (v0.1.6)
2. Seurat (v5.3.1)
3. UCell (v2.10.1)
4. survminer (v0.5.2)

It generally takes only several tens of minutes for installation of these packages.  
For conducting analyses, it usually takes short time (up to several hours). Memory requirements depend on the data size.  

## Analysis
### Cell-type deconvolution
- [01_deconv_InstaPrism.R](./01_deconv_InstaPrism.R): deconvolution of bulk RNA-seq using InstaPrism, yielding cell-type fractions and cell-type-specific expression.

### Fibroblast subtype analysis
- [02_survival.R](./02_survival.R): fibroblast subtype scoring from the deconvolved bulk RNA-seq expression, comparison across tumor stages, and Kaplan–Meier survival analysis.
- [03_calc_fibro_score.R](./03_calc_fibro_score.R): UCell scoring of fibroblast subtype signatures on Xenium data.
