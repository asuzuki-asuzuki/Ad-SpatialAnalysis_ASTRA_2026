#!/usr/bin/env Rscript
# deconv_InstaPrism.R
# InstaPrism deconvolution using refPhi and a harmonized SE (counts assay).

#devtools::install_github("humengying0907/InstaPrism")
suppressMessages({
  library(Matrix)
  library(InstaPrism)
  library(SummarizedExperiment)
})

# --- SETTING ---
DATASET_NAME <- "TCGA"
BULK_RDS     <- "../TCGA/TCGA_LUAD_PrimaryTumor/TCGA_LUAD_PrimaryTumor_SE.rds"
COUNT_ASSAY  <- "unstranded"

REFPHI_RDS <- "../../01_survival/InstaPrism/ref/refPhi_obj.rds"
OUTPUT_DIR <- "results_deconv"
CORES      <- 4

dir.create(OUTPUT_DIR, showWarnings = FALSE)

# Reference
refPhi_obj <- readRDS(REFPHI_RDS)

# Bulk (SE counts assay)
se       <- readRDS(BULK_RDS)
bulk_mat <- as.matrix(assay(se, COUNT_ASSAY))    # raw counts
if (all(grepl("^ENSG", rownames(bulk_mat)))) {   # convert Ensembl IDs to gene names
  rownames(bulk_mat) <- make.unique(rowData(se)$gene_name)
  cat("Converted Ensembl IDs to gene names\n")
}
cat(sprintf("Bulk: %d genes x %d samples\n", nrow(bulk_mat), ncol(bulk_mat)))

# Common genes
common_genes <- intersect(rownames(refPhi_obj@phi.cs), rownames(bulk_mat))
cat(sprintf("Common genes: %d\n", length(common_genes)))

# Run InstaPrism
result <- InstaPrism(
  input_type = "refPhi_cs",
  bulk_Expr  = bulk_mat,
  refPhi_cs  = refPhi_obj,
  n.iter     = 100,
  n.core     = CORES
)

# Save results
frac <- t(result@Post.ini.ct@theta)
cat("\nCell fractions (first 3 samples):\n")
print(round(head(frac, 3), 3))
Z <- get_Z_array(result)
cat(sprintf("\nZ array: %d samples x %d genes x %d cell types\n",
            dim(Z)[1], dim(Z)[2], dim(Z)[3]))
cat("cell types:", dimnames(Z)[[3]], "\n")

saveRDS(result, file.path(OUTPUT_DIR, paste0(DATASET_NAME, "_InstaPrism_result.rds")))
saveRDS(frac,   file.path(OUTPUT_DIR, paste0(DATASET_NAME, "_cell_fractions.rds")))
saveRDS(Z,      file.path(OUTPUT_DIR, paste0(DATASET_NAME, "_purified_expr.rds")))

cat("\nDone:\n")
