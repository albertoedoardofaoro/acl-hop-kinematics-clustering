# =============================================================================
# 02_phase_variance.R  -  Variance between participants in each phase of the hop
#                      (Chapter 2, Section "Multivariate FPCA": choice of the phase)
#
# For each of the nine signals, the sample variances of the recorded values
# across the 91 participants are summed over the instants of each phase:
# before take-off, flight and after touch-down.
# Input : Data91_f0_hip_foot_knee.RData. Output: console only.
# =============================================================================

source(file.path("R", "00_setup.R"))      # DATA_FILE, OUT_DIR, RES_FILE
load(DATA_FILE)

J  <- list(Hip = i.f0.hip, Knee = i.f0.knee, Foot = i.f0.foot)   # 148 x 91 x 3
ph <- list(before = 1:50, flight = 51:100, after = 101:148)
res <- do.call(rbind, lapply(names(J), function(j) t(sapply(1:3, function(c) {
  v <- apply(J[[j]][, , c], 1, var)                  # variance at each instant
  sapply(ph, function(p) sum(v[p]))
}))))
rownames(res) <- paste(rep(names(J), each = 3), c("FE", "AA", "IE"))

cat("Variance summed over the instants of each phase, by signal:\n"); print(round(res))
tot <- colSums(res)
cat("\nShare of the total variance (%):  ", round(100 * tot / sum(tot), 1), "\n")
cat("Share of the instants (%):        ", round(100 * lengths(ph) / 148, 1), "\n")
cat("\nPhase with the largest variance per instant, by signal:\n")
print(apply(sweep(res, 2, lengths(ph), "/"), 1, function(x) names(ph)[which.max(x)]))
