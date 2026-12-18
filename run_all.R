# =============================================================================
# run_all.R  -  Runs every script in order, from the repository root:
#   Rscript run_all.R
# Outputs (figures, tables, .rds files) are written to output/.
# The first run of 08_hmm_dynamic.R fits all hidden Markov models and takes
# several minutes; later runs reuse the fits saved in output/.
# =============================================================================

scripts <- c(
  "R/01_data_overview.R",            # Chapter 1: curves, bands, timing of the knee peaks, correlations
  "R/02_phase_variance.R",           # Chapter 2: variance between participants in each phase
  "R/03_fig_bsplines.R",             # Chapter 2: B-spline basis and reconstruction
  "R/04_fig_mfpca_variance.R",       # Chapter 2: share of variance of the nine signals
  "R/05_mfpca.R",                    # Chapter 2: weighted MFPCA (writes mfpca_results.rds)
  "R/06_fig_mfpca_scree.R",          # Chapter 2: scree and cumulative variance after touch-down
  "R/illustrations/fig_gmm_mixture.R",   # Chapter 2: simulated Gaussian mixture
  "R/illustrations/fig_gmm_models.R",    # Chapter 2: the 14 covariance models
  "R/illustrations/fig_hmm_decoding.R",  # Chapter 2: decoding of a simulated sequence
  "R/07_gmm_static.R",               # Chapter 3: static clustering
  "R/08_hmm_dynamic.R",              # Chapter 3: dynamic clustering (writes hmm_states.rds)
  "R/09_fig_hmm_landing.R",          # Chapter 3: end of the landing absorption
  "R/10_fig_hmm_body.R"              # Chapter 3: summary of the three states by group
)

for (s in scripts) {
  cat("\n=====", s, "=====\n")
  source(s, local = new.env(), echo = FALSE)
  graphics.off()
}
