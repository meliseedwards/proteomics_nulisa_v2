# Script 03 (v2): Differential Abundance (DA) - PD vs Control
# Description: DA for the cohort and panels set in 00_config_v2.R.
#              Annotates hits with target QC, vendor flags, and SC drift.
#              The functions live in R/da_functions.R, shared with the carrier analysis.




#  0. Setup

library(SummarizedExperiment)
library(tidyverse)
library(limma)
library(ggrepel)

source("00_config_v2.R")
source("R/da_functions.R")

dir.create(RESULTS_03_DIR, showWarnings = FALSE, recursive = TRUE)

if (!file.exists(SC_DRIFT_FILE))
  stop("SC drift file not found - run 02b first:\n  ", SC_DRIFT_FILE)

# load META6 GWAS genes
meta6_genes  <- read.csv(META6_FILE, stringsAsFactors = FALSE)
meta6_unique <- unique(meta6_genes$Meta6_Genes)



#  1. Differential abundance for one panel

run_differential_abundance <- function(se_path, panel_name) {
  cat("=====", panel_name, "=====\n")
  se_all <- readRDS(se_path)
  se <- build_cohort(se_all)
  meta <- as.data.frame(colData(se))
  cat("DA cohort:", ncol(se), "samples",
      "(PD:", sum(meta$phenotype_clean == "PD"),
      ", Control:", sum(meta$phenotype_clean == "Control"), ") |",
      nrow(se), "targets\n")
  stopifnot(!any(duplicated(meta$DONOR_ID)))

  report_plate_balance(meta, "phenotype_clean")

  outliers <- detect_outliers_pca(assay(se, "npq"), meta, panel_name)
  cat("  ", if (REMOVE_OUTLIERS) "REMOVED from the model"
            else "KEPT in the model; reported as a sensitivity column", "\n")
  if (REMOVE_OUTLIERS && length(outliers) > 0)
    se <- se[, !colnames(se) %in% outliers]

  #  main model, then sensitivity re-fits
  results <- fit_da(se)
  lam <- lambda_from_p(results$P.Value)
  cat(sprintf("lambda = %.3f (reported only; not used to adjust p-values)\n", lam))
  sens <- sensitivity_fits(se, outliers)

  # track non-zero data by phenotype
  nonzero <- nonzero_by_group(se, colData(se)$phenotype_clean == "PD",
                              c("pct_nonzero_pd", "pct_nonzero_ctrl"))
  results <- results %>% left_join(nonzero, by = "Target")

  results <- annotate_results(results, se, panel_name, sens, meta6_unique)

  cat("\nTop 15:\n")
  print(results %>% select(Target, logFC, P.Value, adj.P.Val, direction,
                 detectability, reportable, sc_inter_cv, vendor_high_cv, robust) %>% head(15))

  write_da_tables(results, panel_name)

  attr(results, "lambda") <- lam
  attr(results, "n_samples") <- ncol(se)
  results
}



#  2. Run all panels
SE_PATHS <- list(Neuro220 = SE_MERGED)
results <- list()
for (p in PANELS) {
  results[[p]] <- run_differential_abundance(SE_PATHS[[p]], p)
  make_volcano_plot(results[[p]], p)
}



#  3. Summary
summary_df <- bind_rows(lapply(PANELS, function(p) build_summary(results[[p]], p)))

write.csv(summary_df,
  file.path(RESULTS_03_DIR, "differential_abundance_summary.csv"),
    row.names = FALSE)

print(summary_df)
