# =============================================================================
# 07_gmm_static.R  -  Static clustering (Chapter 3, Section "Static clustering")
#
# Gaussian mixture models (mclust) on the M = 7 weighted MFPCA scores after
# touch-down, as described in Chapter 2:
#   - the 14 covariance models of Table tab:gmm_models, H = 1, ..., 9 components;
#   - default mclust settings (EM tolerance 1e-5, initialisation by model-based
#     hierarchical clustering, hcUse = "SVD");
#   - the model with the LARGEST BIC is selected (mclust sign convention).
#
# Input : mfpca_results.rds (written by 05_mfpca.R, window "after_landing")
#         Data91_f0_hip_foot_knee.RData (for the clinical group of each participant)
# Output (in output/):
#   fig_gmm_bic.pdf      BIC of the 14 covariance models against H (one grey line per
#                        model; circle = selected model)
#   fig_gmm_scores.pdf   first three scores by clinical group, with the 95% ellipses
#                        of the components of the selected model
#   tab_gmm_bic.tex      best covariance model for each H (kappa, log-likelihood, BIC)
#   console              everything quoted in the text
# Packages: mclust. Runtime: about 10 seconds.
# =============================================================================

library(mclust)

source(file.path("R", "00_setup.R"))      # DATA_FILE, OUT_DIR, RES_FILE

# --- Settings -----------------------------------------------------------------
WINDOW    <- "after_landing"
G_RANGE   <- 1:9                                   # default range of mclust
grp_name  <- c("ACLR", "ACLPT", "CTRL")            # group: 1, 2, 3
grp_col   <- c("#0072B2", "#D55E00", "#009E73")    # thesis group colours
LEG_LINES <- 5.55                                  # legend top, in lines below the x axis

# --- Data ---------------------------------------------------------------------
a  <- readRDS(RES_FILE)[[WINDOW]]
Z  <- a$scores                                     # n x M matrix of scores zeta_i
load(DATA_FILE)                                    # provides 'group' (same order of participants)
stopifnot(nrow(Z) == length(group))
n <- nrow(Z); M <- ncol(Z)
colnames(Z) <- paste0("zeta", 1:M)

# --- Fit: 14 covariance models x H = 1, ..., 9 ----------------------------------
bic <- mclustBIC(Z, G = G_RANGE)                   # default: all 14 models for M > 1
fit <- Mclust(Z, x = bic)                          # model with the largest BIC

cat("\n==== Selected model ====\n")
print(summary(fit))
cat("\nTop BIC values:\n"); print(summary(bic, k = 5))
cat("\nNumber of components with the largest BIC, for each covariance model:\n")
print(apply(bic, 2, function(b) as.integer(names(which.max(b)))))

# Models that could not be estimated (NA in the BIC table)
na_tab <- which(is.na(bic), arr.ind = TRUE)
cat("\nNot estimable:", nrow(na_tab), "of", length(bic), "model/H combinations\n")
print(table(model = colnames(bic)[na_tab[, 2]]))

# --- Table: best covariance model for each H --------------------------------------
best_per_H <- do.call(rbind, lapply(G_RANGE, function(H) {
  b <- bic[as.character(H), ]
  if (all(is.na(b))) return(NULL)
  m     <- names(which.max(b))
  m1    <- c(EII = "XII", VII = "XII", EEI = "XXI", VEI = "XXI", EVI = "XXI", VVI = "XXI")
  kappa <- nMclustParams(m, d = M, G = H)          # free parameters (Equation eq:gmm_npar)
  data.frame(H = H, model = if (H == 1) ifelse(m %in% names(m1), m1[m], "XXX") else m, kappa = kappa,
             loglik = (max(b, na.rm = TRUE) + kappa * log(n)) / 2,   # from BIC = 2 l - kappa log n
             BIC = max(b, na.rm = TRUE))
}))
best_per_H$dBIC <- best_per_H$BIC - max(best_per_H$BIC)          # difference from the selected model
cat("\nBest covariance model for each H:\n"); print(best_per_H, digits = 6, row.names = FALSE)

# Within H = 1: the 14 names reduce to three models (XII, XXI, XXX)
cat("\nBIC for H = 1 (spherical / diagonal / unconstrained):\n")
print(round(bic["1", c("EII", "EEI", "EEE")], 2))

sink(file.path(OUT_DIR, "tab_gmm_bic.tex"))
cat("\\begin{tabular}{rlrrrr}\n\\toprule\n")
cat("$H$ & Model & $\\kappa$ & $\\ell(\\hat{\\boldsymbol{\\theta}})$ & BIC & $\\Delta$BIC \\\\\n\\midrule\n")
for (r in seq_len(nrow(best_per_H))) with(best_per_H[r, ],
  cat(sprintf("%d & %s & %d & %.1f & %.1f & %.1f \\\\\n", H, model, kappa, loglik, BIC, dBIC)))
cat("\\bottomrule\n\\end{tabular}\n")
sink()

# --- Selected model: classification against clinical group ------------------------
cat("\nSelected: model", fit$modelName, "with H =", fit$G, "\n")
if (fit$G > 1) {
  cat("\nClassification (MAP) against clinical group:\n")
  print(table(component = fit$classification, group = factor(group, 1:3, grp_name)))
  cat("\nMean uncertainty by component:\n")
  print(round(tapply(fit$uncertainty, fit$classification, mean), 3))
}
cat("\nGroup means of the first three scores (descriptive):\n")
gm <- aggregate(Z[, 1:3], list(group = factor(group, 1:3, grp_name)), mean)
gm[, -1] <- round(gm[, -1], 3); print(gm, row.names = FALSE)
cat("\nFirst score: overall SD", round(sd(Z[, 1]), 3), "| SD within each group:",
    round(tapply(Z[, 1], factor(group, 1:3, grp_name), sd), 3), "\n")
cat("\nCorrelations between the scores (MFPCA scores are uncorrelated by construction):\n")
print(round(cor(Z), 3))
cat("\nWeighted variance of the first three components (%):", round(100 * a$prop[1:3], 1), "\n")

# Reading of the first score: correlation with the average flexion-extension
# angle of each joint over the instants after touch-down, and group means of
# the average knee flexion-extension angle (descriptive)
TD <- 101; win <- TD:148
avg_fe <- sapply(list(Hip = i.f0.hip, Knee = i.f0.knee, Foot = i.f0.foot),
                 function(x) colMeans(x[win, , 1]))
cat("\nCorrelation of the first score with the average FE angle after touch-down:\n")
print(round(cor(Z[, 1], avg_fe), 3))
cat("Average knee FE angle after touch-down, mean by group (degrees):\n")
print(round(tapply(avg_fe[, "Knee"], factor(group, 1:3, grp_name), mean), 1))

# --- Helpers ----------------------------------------------------------------------
legend_below <- function(..., ncol = 3, cex = 0.85) {
  line_in <- par("mai")[1] / par("mar")[1]
  y_axis  <- grconvertY(par("usr")[3], "user", "inches")
  y_ndc   <- grconvertY(y_axis - LEG_LINES * line_in, "inches", "ndc")
  par(fig = c(0, 1, 0, 1), mar = c(0, 0, 0, 0), oma = c(0, 0, 0, 0), new = TRUE)
  plot(NA, xlim = c(0, 1), ylim = c(0, 1), xaxs = "i", yaxs = "i", axes = FALSE, ann = FALSE)
  legend(x = 0.5, y = grconvertY(y_ndc, "ndc", "user"), xjust = 0.5, yjust = 1,
         ncol = ncol, cex = cex, bty = "o", box.col = "grey50", box.lwd = 0.8,
         bg = "white", seg.len = 2.2, xpd = NA, ...)
}
ellipse95 <- function(mu, S, npts = 200) {          # 95% contour of a bivariate normal
  r  <- sqrt(qchisq(0.95, 2)); th <- seq(0, 2 * pi, length.out = npts)
  e  <- eigen(S, symmetric = TRUE)
  t(mu + e$vectors %*% diag(sqrt(e$values)) %*% rbind(r * cos(th), r * sin(th)))
}

# --- Figure 1: BIC against H for the 14 covariance models ----------------------------
pdf(file.path(OUT_DIR, "fig_gmm_bic.pdf"), width = 6.5, height = 4.6)
par(mar = c(8.7, 4.6, 1.2, 1.2), las = 1, mgp = c(3.2, 0.7, 0), cex.axis = 0.85)
rng <- range(bic, na.rm = TRUE)
plot(NA, xlim = range(G_RANGE), ylim = rng, xaxt = "n", bty = "l",
     xlab = expression("Number of components " * italic(H)), ylab = "BIC")
axis(1, at = G_RANGE)
for (m in colnames(bic)) lines(G_RANGE, bic[, m], col = "grey60", lwd = 1.2)
points(fit$G, fit$bic, pch = 21, cex = 1.8, lwd = 1.5)
par(xpd = NA)
legend_below(legend = c("Each covariance model", "Selected model"),
             col = c("grey60", "black"), lty = c(1, NA), lwd = c(1.2, 1.5),
             pch = c(NA, 21), pt.cex = c(NA, 1.8), ncol = 2)
dev.off()

# --- Figure 2: first three scores by clinical group ---------------------------------
pairs_idx <- list(c(1, 2), c(1, 3), c(2, 3))
lab <- function(m) bquote(zeta[.(m)] ~ "(" * .(sprintf("%.1f", 100 * a$prop[m])) * "%)")
pdf(file.path(OUT_DIR, "fig_gmm_scores.pdf"), width = 6.5, height = 3.75)
par(mfrow = c(1, 3), mar = c(8.2, 3.9, 1.2, 0.6), las = 1, mgp = c(2.4, 0.7, 0),
    cex.axis = 0.8, pty = "s")
for (p in pairs_idx) {
  plot(Z[, p[1]], Z[, p[2]], type = "n", bty = "l", xlab = lab(p[1]), ylab = lab(p[2]))
  for (h in seq_len(fit$G)) {
    mu <- fit$parameters$mean[p, h]
    S  <- fit$parameters$variance$sigma[p, p, h]
    lines(ellipse95(mu, S), col = "grey40", lwd = 1.2)
  }
  points(Z[, p[1]], Z[, p[2]], pch = 16, cex = 0.9, col = grp_col[group])
}
par(xpd = NA)
legend_below(legend = c(grp_name, "95% ellipse of the fitted model"),
             col = c(grp_col, "grey40"), pch = c(16, 16, 16, NA), lty = c(NA, NA, NA, 1),
             lwd = c(NA, NA, NA, 1.2), pt.cex = 1.5, ncol = 2)
dev.off()

cat("\nFiles written to:", OUT_DIR, "\n")
