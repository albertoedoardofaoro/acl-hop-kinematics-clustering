# =============================================================================
# 05_mfpca.R  -  Weighted MFPCA of the nine signals (Happ & Greven),
#                          compared across windows of the hop
#
# What it does, for each window (whole hop, before take-off, flight, after landing):
#   1. univariate FPCA (PACE) of each of the nine signals: M_jc and sigma2_jc
#   2. weights w_jc = 1 / total variance of signal jc in that window
#      (total variance = sum over the instants of the sample variance)
#   3. weighted MFPCA with all M_+ components, so that the whole scree is available
#   4. proportion and cumulative proportion of weighted variance per component;
#      M = smallest number of components whose cumulative proportion reaches 80%
#   5. figures: scree plot, and the modes of variation of every retained
#      component (3 x 3 grid: rows hip, knee, foot; columns FE, AA, IE), to judge
#      which window gives the most interpretable components
#   6. a summary table to compare the windows, and the M scores of each window
#      (input of the Gaussian mixture model)
#
# Settings as in the thesis: row order hip (j = 1), knee (2),
# foot (3); columns FE (c = 1), AA (2), IE (3); PACE with pve = 0.99.
#
# Input : Data91_f0_hip_foot_knee.RData (i.f0.hip, i.f0.knee, i.f0.foot: 148 x 91 x 3)
# Packages: MFPCA (loads funData). Runtime: about one minute.
# =============================================================================

library(MFPCA)

source(file.path("R", "00_setup.R"))      # DATA_FILE, OUT_DIR, RES_FILE
load(DATA_FILE)

# --- Settings -----------------------------------------------------------------
T_ <- 148
TO <- 50; TD <- 101                        # take-off and touch-down (thesis)
WINDOWS <- list(whole          = 1:T_,
                before_takeoff = 1:TO,
                flight         = TO:TD,
                after_landing  = TD:T_)
PVE       <- 0.99                          # univariate truncation (as in the thesis)
NBASIS    <- 10                            # PACE smoothing basis (package default)
THRESHOLD <- 0.80                          # cumulative weighted variance for M
N_SCREE   <- 15                            # components shown in the scree plot

joint_names <- c(hip = "Hip", knee = "Knee", foot = "Foot")
comp_names  <- c("FE", "AA", "IE")
comp_long   <- c("Flexion-extension", "Abduction-adduction", "Internal-external rotation")
arrays      <- list(hip = i.f0.hip, knee = i.f0.knee, foot = i.f0.foot)
sig_names   <- as.vector(t(outer(names(arrays), comp_names, paste, sep = "_")))  # row by row

# colours (none is a group colour) and legend placement as in the other figures
col_mean <- "black"; col_plus <- "#CC79A7"; col_minus <- "#882255"
col_lmk  <- "grey35"; col_bar <- "grey70"; col_thr <- "grey45"
LEG_LINES <- 5.55                          # legend top, in lines below the x axis

# --- Helpers --------------------------------------------------------------------
# Boxed legend whose top edge is LEG_LINES text lines below the x axis of the
# current (bottom) plot, centred on the whole figure.
legend_below <- function(..., ncol = 2) {
  line_in <- par("mai")[1] / par("mar")[1]
  y_axis  <- grconvertY(par("usr")[3], "user", "inches")
  y_ndc   <- grconvertY(y_axis - LEG_LINES * line_in, "inches", "ndc")
  par(fig = c(0, 1, 0, 1), mar = c(0, 0, 0, 0), oma = c(0, 0, 0, 0), new = TRUE)
  plot(NA, xlim = c(0, 1), ylim = c(0, 1), xaxs = "i", yaxs = "i", axes = FALSE, ann = FALSE)
  legend(x = 0.5, y = grconvertY(y_ndc, "ndc", "user"), xjust = 0.5, yjust = 1,
         ncol = ncol, cex = 0.85, bty = "o", box.col = "grey50", box.lwd = 0.8,
         bg = "white", seg.len = 2.2, xpd = NA, ...)
}

analyse_window <- function(wname, w) {
  # nine signals in the thesis order, each an n x length(w) matrix
  Xl <- list()
  for (j in names(arrays)) for (c in 1:3)
    Xl[[paste(j, comp_names[c], sep = "_")]] <- t(arrays[[j]][w, , c])
  mf <- multiFunData(lapply(Xl, function(x) funData(argvals = w, X = x)))
  tv <- sapply(Xl, function(x) sum(apply(x, 2, var)))      # total variance of each signal

  # 1. univariate FPCA (PACE): number of components and error variance per signal
  uni    <- lapply(seq_along(Xl), function(k) PACE(mf[[k]], nbasis = NBASIS, pve = PVE))
  M_jc   <- sapply(uni, function(u) u$npc)
  sig2   <- sapply(uni, function(u) u$sigma2)
  M_plus <- sum(M_jc)

  # 2.-3. weighted MFPCA with all M_+ components
  ex  <- rep(list(list(type = "uFPCA", pve = PVE, nbasis = NBASIS)), length(Xl))
  res <- MFPCA(mf, M = M_plus, uniExpansions = ex, weights = 1 / tv)

  # 4. proportions of weighted variance and number of retained components
  prop <- res$values / sum(res$values)
  cum  <- cumsum(prop)
  M    <- which(cum >= THRESHOLD)[1]

  list(name = wname, w = w, tv = tv, M_jc = M_jc, sigma2 = sig2, M_plus = M_plus,
       res = res, prop = prop, cum = cum, M = M)
}

scree_plot <- function(a) {
  k <- seq_len(min(N_SCREE, length(a$prop)))
  pdf(file.path(OUT_DIR, sprintf("scree_%s.pdf", a$name)), width = 6.5, height = 4.46)
  par(mar = c(8.7, 4.2, 1.2, 1.2), las = 1, mgp = c(2.6, 0.7, 0))
  bp <- barplot(100 * a$prop[k], names.arg = k, col = col_bar, border = "grey20", lwd = 0.6,
                ylim = c(0, 100), yaxs = "i", ylab = "Weighted variance (%)",
                xlab = "Multivariate component m")
  abline(h = 100 * THRESHOLD, lty = 3, lwd = 1, col = col_thr)
  abline(v = bp[a$M], lty = 3, lwd = 1, col = col_thr)
  lines(bp, 100 * a$cum[k], type = "o", pch = 16, cex = 0.7, lwd = 1.4, col = "black")
  box(bty = "l")
  par(xpd = NA)
  legend_below(legend = c("Proportion of weighted variance", "Cumulative proportion",
                          sprintf("Threshold %d%% (M = %d)", round(100 * THRESHOLD), a$M)),
               fill = c(col_bar, NA, NA), border = c("grey20", NA, NA),
               col = c(NA, "black", col_thr), lty = c(NA, 1, 3), lwd = c(NA, 1.4, 1),
               pch = c(NA, 16, NA), ncol = 2)
  dev.off()
}

modes_plot <- function(a, m) {
  res <- a$res; amp <- 2 * sqrt(res$values[m]); w <- a$w
  lmk <- c(TO, TD)[c(TO, TD) >= min(w) & c(TO, TD) <= max(w)]
  pdf(file.path(OUT_DIR, sprintf("modes_%s_comp%d.pdf", a$name, m)), width = 6.5, height = 7.6)
  par(mfrow = c(3, 3), mar = c(2.2, 2.6, 1.6, 0.6), oma = c(7.2, 2.2, 0.6, 0),
      las = 1, mgp = c(2.6, 0.6, 0), cex.axis = 0.8)
  for (k in seq_along(sig_names)) {
    mu <- as.vector(res$meanFunction[[k]]@X)
    et <- as.vector(res$functions[[k]]@X[m, ])
    up <- mu + amp * et; dn <- mu - amp * et
    plot(NA, xlim = range(w), ylim = range(up, dn, mu), xaxs = "i", bty = "l",
         xlab = "", ylab = "")
    if (length(lmk)) abline(v = lmk, lty = 5, lwd = 1, col = col_lmk)
    lines(w, up, lwd = 1.4, col = col_plus)
    lines(w, dn, lwd = 1.4, col = col_minus)
    lines(w, mu, lwd = 2, col = col_mean)
    row <- (k - 1) %/% 3 + 1; col <- (k - 1) %% 3 + 1
    if (row == 1) mtext(comp_long[col], side = 3, line = 0.3, cex = 0.7)
    if (col == 1) mtext(paste(joint_names[row], "(degrees)"), side = 2, line = 2.4, las = 0, cex = 0.7)
  }
  mtext("Normalised time instant", side = 1, outer = TRUE, line = 0.4)   # 2.6 lines below the axis
  par(xpd = NA)
  legend_below(legend = c(expression("Mean " * mu[jc](t)),
                          expression(mu[jc](t) + 2 * sqrt(nu[m]) * eta[m]^(jc)(t)),
                          expression(mu[jc](t) - 2 * sqrt(nu[m]) * eta[m]^(jc)(t)),
                          "Take-off and touch-down"),
               col = c(col_mean, col_plus, col_minus, col_lmk), lty = c(1, 1, 1, 5),
               lwd = c(2, 1.4, 1.4, 1), ncol = 2)
  dev.off()
}

# --- Run --------------------------------------------------------------------------
results <- lapply(names(WINDOWS), function(nm) {
  cat("Window:", nm, "\n"); analyse_window(nm, WINDOWS[[nm]]) })
names(results) <- names(WINDOWS)

for (a in results) {
  scree_plot(a)
  for (m in seq_len(a$M)) modes_plot(a, m)               # every retained component
}

# --- Output ----------------------------------------------------------------------
# univariate step, per signal and window
uni_tab <- do.call(rbind, lapply(results, function(a)
  data.frame(window = a$name, signal = sig_names, M_jc = a$M_jc,
             sigma2 = round(a$sigma2, 2), share_total_var = round(a$tv / sum(a$tv), 3))))
# multivariate step, per window
win_tab <- do.call(rbind, lapply(results, function(a)
  data.frame(window = a$name, instants = length(a$w), M_plus = a$M_plus,
             mean_var_per_instant = round(sum(a$tv) / length(a$w), 1),
             prop_m1 = round(a$prop[1], 3), prop_m2 = round(a$prop[2], 3),
             prop_m3 = round(a$prop[3], 3), M = a$M, cum_M = round(a$cum[a$M], 3))))
rownames(uni_tab) <- rownames(win_tab) <- NULL
cum_tab <- sapply(results, function(a) round(a$cum[1:12], 3))   # first 12 components

write.csv(uni_tab, file.path(OUT_DIR, "univariate_step.csv"), row.names = FALSE)
write.csv(win_tab, file.path(OUT_DIR, "windows_summary.csv"), row.names = FALSE)
saveRDS(lapply(results, function(a)
          list(M = a$M, scores = a$res$scores[, seq_len(a$M), drop = FALSE],  # GMM input
               values = a$res$values, prop = a$prop, cum = a$cum,
               weights = 1 / a$tv, M_jc = a$M_jc, sigma2 = a$sigma2)),
        file.path(OUT_DIR, "mfpca_results.rds"))

cat("\n== Univariate step (PACE) ==\n");                         print(uni_tab)
cat("\n== Windows: weighted MFPCA (M at", 100 * THRESHOLD, "%) ==\n"); print(win_tab)
cat("\n== Cumulative weighted variance, components 1-12 ==\n");   print(cum_tab)
cat("\nFiles written to:", OUT_DIR, "\n")
