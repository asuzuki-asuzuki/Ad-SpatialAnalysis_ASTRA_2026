#!/usr/bin/env Rscript
# survival.R
# Fibroblast subtype survival analysis from InstaPrism-deconvolved expression.
# Requires an SE with os_months / os_event / stage 

suppressMessages({
  library(SummarizedExperiment)
  library(dplyr); library(ggplot2)
  library(survival); library(survminer); library(tidyr)
  library(InstaPrism)
})

# --- SETTING ---
DATASET_NAME <- "TCGA"
SE_RDS       <- "./TCGA_LUAD_PrimaryTumor_SE.rds"
DECONV_RDS   <- "./TCGA_InstaPrism_result.rds"
OUTPUT_DIR   <- "results_TCGA"

CELL_TYPE   <- "Fibroblast"
MARKER_FILE <- "Fibroblast_marker_MIA_IA.txt"

dir.create(OUTPUT_DIR, showWarnings = FALSE, recursive = TRUE)

# Load SE
se   <- readRDS(SE_RDS)
meta <- as.data.frame(colData(se))

# Purified expression (InstaPrism)
result <- readRDS(DECONV_RDS)
Z      <- get_Z_array(result)
expr   <- Z[,, CELL_TYPE]                      # samples x genes
cpm      <- sweep(expr, 1, rowSums(expr), "/") * 1e6   # Z has no gene lengths -> use CPM, not TPM
expr_log <- t(log2(cpm + 1))                   # genes x samples
EXPR_UNIT <- "log2(CPM+1)" 
cat(sprintf("Purified expression: %d genes x %d samples\n", nrow(expr_log), ncol(expr_log)))

common   <- intersect(colnames(expr_log), rownames(meta))
cat(sprintf("Matched samples: %d / %d\n", length(common), ncol(expr_log)))
expr_log <- expr_log[, common, drop = FALSE]
meta     <- meta[common, , drop = FALSE]

# Markers
markers_df <- read.table(MARKER_FILE, header = TRUE, sep = "\t")
markers    <- split(markers_df$Gene, markers_df$Subtype)

# Subtype scores
score_df <- data.frame(
  os_months = meta$os_months,
  os_event  = meta$os_event,
  stage     = meta$stage,
  row.names = rownames(meta)
)
subtype_cols <- character(0)
for (subtype in names(markers)) {
  genes   <- intersect(markers[[subtype]], rownames(expr_log))
  missing <- setdiff(markers[[subtype]], rownames(expr_log))
  if (length(missing) > 0)
    cat(sprintf("%s: missing genes -> %s\n", subtype, paste(missing, collapse = ", ")))
  if (length(genes) == 0) next
  score_df[[subtype]] <- colMeans(expr_log[genes, , drop = FALSE])
  subtype_cols <- c(subtype_cols, subtype)
}

score_df <- score_df %>% filter(!is.na(os_months), os_months > 0)

# Boxplot by stage
score_long <- score_df %>%
  pivot_longer(cols = all_of(subtype_cols),
               names_to = "Subtype", values_to = "Score") %>%
  filter(!is.na(stage)) %>%
  mutate(stage = droplevels(stage))

stage_total <- score_df %>%
  filter(!is.na(stage)) %>%
  mutate(stage = droplevels(stage)) %>%
  count(stage, name = "n")

cat(sprintf("\n[%s] Samples per stage:\n", DATASET_NAME))
print(stage_total)

write.csv(
  stage_total,
  file.path(OUTPUT_DIR,
            sprintf("%s_deconv_fibroblast_stage_sample_counts.csv", DATASET_NAME)),
  row.names = FALSE
)

p_box <- ggplot(score_long, aes(x = stage, y = Score, fill = stage)) +
  geom_boxplot(outlier.shape = NA, alpha = 0.5) +
  geom_jitter(aes(color = stage), width = 0.2, size = 0.8, alpha = 0.6) +
  facet_wrap(~ Subtype, scales = "free_y") +
  theme_bw(base_size = 12) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1),
        legend.position = "none") +
  labs(title = sprintf("%s - Fibroblast Subtype Score by Stage", DATASET_NAME),
       x = "Stage", y = paste("Mean", EXPR_UNIT))

ggsave(file.path(OUTPUT_DIR,
                 sprintf("%s_deconv_fibroblast_stage_boxplot.pdf", DATASET_NAME)),
       p_box, width = 12, height = 8)

# KM curves
subtypes <- subtype_cols
pdf(file.path(OUTPUT_DIR,
              sprintf("%s_deconv_fibroblast_KM_curves.pdf", DATASET_NAME)),
    width = 6, height = 5)
for (st in subtypes) {
  df_km <- score_df %>%
    filter(!is.na(.data[[st]]), !is.na(os_months), !is.na(os_event)) %>%
    mutate(group = ifelse(.data[[st]] >= median(.data[[st]], na.rm = TRUE), "High", "Low"))
  fit <- survfit(Surv(os_months, os_event) ~ group, data = df_km)
  p_km <- ggsurvplot(fit, data = df_km, pval = TRUE, risk.table = TRUE,
                     title = sprintf("%s - %s OS (High vs Low)", DATASET_NAME, st),
                     palette = c("#E41A1C", "#377EB8"),
                     xlab = "Time (months)", ylab = "Overall Survival",
                     risk.table.height = 0.28)
  print(p_km)
}
dev.off()

cat("Done:\n")
