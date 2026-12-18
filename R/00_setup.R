# =============================================================================
# 00_setup.R  -  Paths shared by all scripts
#
# Every script sources this file. Run the scripts from the repository root,
# for example:  Rscript R/05_mfpca.R   (or source("run_all.R") in R/RStudio).
# =============================================================================

DATA_FILE <- file.path("data", "Data91_f0_hip_foot_knee.RData")  # not in the repository: see data/README.md
OUT_DIR   <- "output"                                            # figures, tables and .rds files
RES_FILE  <- file.path(OUT_DIR, "mfpca_results.rds")             # written by 05_mfpca.R

dir.create(OUT_DIR, showWarnings = FALSE, recursive = TRUE)
