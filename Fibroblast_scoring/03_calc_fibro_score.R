#!/usr/bin/env Rscript
# 03_calc_fibro_score.R
# Per-sample UCell scoring on Fibroblast cells, smoothed with SmoothKNN over an
# expression-PCA kNN graph (PCA recomputed on the Fibroblast subset).
# Output CSV: raw Score, smoothed Score_kNN, and Region.

suppressPackageStartupMessages({
  library(Seurat)
  library(UCell)
})
set.seed(1234)

##### SETTINGS #####
sample_info_file <- "config/sample_info.csv"
geneset_dir      <- "genesets/"
rds_dir          <- "data/"
output_dir       <- "results/UCell_Fibroblast_smoothKNN"
assay_use        <- "Xenium"
celltype_col     <- "main_celltype"
region_col       <- "Region"
target_celltype  <- "Fibroblast"
skip_existing    <- TRUE
maxRank          <- 1500

npcs             <- 30     # PCs for kNN neighbor search
smooth_k         <- 10     # SmoothKNN neighbors
smooth_decay     <- 0.1    # SmoothKNN distance decay
min_cells        <- 50     # skip samples with fewer Fibroblasts
####################


# Find {sample}.rds or {sample}_*.rds
find_rds_file <- function(sample_name, rds_dir) {
  candidates <- list.files(
    rds_dir,
    pattern    = paste0("^", sample_name, "(\\.rds|_.+\\.rds)$"),
    full.names = TRUE
  )
  if (length(candidates) == 0) NULL else candidates[1]
}


# Load all CSVs in geneset_dir; signature name = filename
load_genesets <- function(geneset_dir) {
  csv_files <- list.files(geneset_dir, pattern = "\\.csv$", full.names = TRUE)
  lapply(csv_files, function(f) {
    df    <- read.csv(f, stringsAsFactors = FALSE)
    genes <- unique(trimws(df$Gene))
    genes <- genes[genes != ""]
    list(name = tools::file_path_sans_ext(basename(f)), genes = genes)
  })
}


process_and_save <- function(obj_fib, sample_name, sigs_to_run, celltype_col, region_col,
                             assay_use, sample_out_dir, maxRank,
                             npcs, smooth_k, smooth_decay) {

  n_cells   <- ncol(obj_fib)
  sig_names <- sapply(sigs_to_run, `[[`, "name")

  available_genes <- rownames(obj_fib)
  sign_list <- lapply(sigs_to_run, function(sig) intersect(sig$genes, available_genes))
  names(sign_list) <- sig_names
  sign_list <- sign_list[sapply(sign_list, length) >= 2]
  sig_names <- names(sign_list)

  # Preprocess Fibroblast subset: Normalize -> Scale -> PCA
  DefaultAssay(obj_fib) <- assay_use
  feats    <- rownames(obj_fib)
  npcs_use <- min(npcs, n_cells - 1L, length(feats) - 1L)
  obj_fib  <- NormalizeData(obj_fib, verbose = FALSE)
  obj_fib  <- ScaleData(obj_fib, features = feats, verbose = FALSE)
  obj_fib  <- RunPCA(obj_fib, features = feats, npcs = npcs_use,
                     reduction.name = "pca", verbose = FALSE)

  # UCell scores -> metadata
  obj_fib <- AddModuleScore_UCell(obj_fib, features = sign_list,
                                  maxRank = maxRank, slot = "counts", name = NULL)

  # Smooth scores over expression-PCA kNN graph
  k_use   <- min(smooth_k, n_cells - 1L)
  obj_fib <- SmoothKNN(obj_fib, signature.names = sig_names, reduction = "pca",
                       k = k_use, decay = smooth_decay, suffix = "_kNN")

  # Save one CSV per signature (Region is NA when the column is absent)
  meta         <- obj_fib@meta.data
  meta$cell_ID <- rownames(meta)
  ct_out     <- if (celltype_col %in% colnames(meta)) meta[[celltype_col]] else NA
  region_out <- if (region_col   %in% colnames(meta)) meta[[region_col]]   else NA

  for (sig_name in sig_names) {
    annot <- data.frame(
      cell_ID       = meta$cell_ID,
      main_celltype = ct_out,
      Region        = region_out,
      Score         = meta[[sig_name]],
      Score_kNN     = meta[[paste0(sig_name, "_kNN")]],
      Sample        = sample_name,
      Signature     = sig_name,
      stringsAsFactors = FALSE
    )
    out_file <- file.path(sample_out_dir,
                          paste0(sample_name, "_", sig_name, "_UCellscore.csv"))
    write.csv(annot, file = out_file, quote = FALSE, row.names = FALSE)
    message(sprintf("    [%s] saved: %d cells", sig_name, nrow(annot)))
  }

  sig_names
}


sample_info  <- read.csv(sample_info_file, stringsAsFactors = FALSE)
sample_names <- unique(sample_info$sample)
genesets     <- load_genesets(geneset_dir)

message(sprintf("Samples: %d | Signatures: %s",
                length(sample_names),
                paste(sapply(genesets, `[[`, "name"), collapse = ", ")))

if (!dir.exists(output_dir)) dir.create(output_dir, recursive = TRUE)

results_summary <- data.frame(Sample = character(), Signature = character(),
                              Status = character(), stringsAsFactors = FALSE)

for (sample_name in sample_names) {
  message(sprintf("\n[%s]", sample_name))

  sample_out_dir <- file.path(output_dir, sample_name)
  if (!dir.exists(sample_out_dir)) dir.create(sample_out_dir, recursive = TRUE)

  rds_file <- find_rds_file(sample_name, rds_dir)
  if (is.null(rds_file)) { message("  RDS not found, skipping"); next }

  # Signatures not yet computed
  sigs_to_run <- Filter(function(sig) {
    out_file <- file.path(sample_out_dir,
                          paste0(sample_name, "_", sig$name, "_UCellscore.csv"))
    if (skip_existing && file.exists(out_file)) {
      results_summary <<- rbind(results_summary,
        data.frame(Sample = sample_name, Signature = sig$name, Status = "SKIPPED"))
      return(FALSE)
    }
    TRUE
  }, genesets)
  if (length(sigs_to_run) == 0) { message("  all signatures done"); next }

  obj <- readRDS(rds_file)
  message(sprintf("  cells (total): %d", ncol(obj)))

  ct_vec    <- obj@meta.data[[celltype_col]]
  fib_cells <- rownames(obj@meta.data)[!is.na(ct_vec) & ct_vec == target_celltype]
  message(sprintf("  %s cells: %d / %d", target_celltype, length(fib_cells), ncol(obj)))

  if (length(fib_cells) < min_cells) {
    message(sprintf("  fewer than %d %s cells, skipping", min_cells, target_celltype))
    for (sig in sigs_to_run)
      results_summary <- rbind(results_summary,
        data.frame(Sample = sample_name, Signature = sig$name, Status = "TOO_FEW_CELLS"))
    rm(obj); gc(verbose = FALSE)
    next
  }

  obj_fib <- subset(obj, cells = fib_cells)
  rm(obj); gc(verbose = FALSE)

  done <- process_and_save(obj_fib, sample_name, sigs_to_run, celltype_col, region_col,
                           assay_use, sample_out_dir, maxRank,
                           npcs, smooth_k, smooth_decay)
  for (sig_name in done)
    results_summary <- rbind(results_summary,
      data.frame(Sample = sample_name, Signature = sig_name, Status = "SUCCESS"))

  rm(obj_fib); gc(verbose = FALSE)
}


# Summary
message("\n=== Summary ===")
status_counts <- table(results_summary$Status)
for (s in names(status_counts)) message(sprintf("  %-16s: %d", s, status_counts[s]))

summary_file <- file.path(output_dir, "calc_summary.csv")
write.csv(results_summary, file = summary_file, quote = FALSE, row.names = FALSE)
message(sprintf("Summary saved: %s", summary_file))
