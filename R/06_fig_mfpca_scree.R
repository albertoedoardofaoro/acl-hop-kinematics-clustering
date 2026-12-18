# =============================================================================
# 06_fig_mfpca_scree.R  -  Scree figures for the weighted MFPCA after touch-down
#
# Output (in output/):
#   fig_mfpca_scree.pdf   two panels sharing the component axis:
#     (a) proportion of weighted variance of each multivariate component (scree)
#     (b) cumulative proportion, with the 80% threshold used to choose M
#   one boxed legend below both panels, placed as in the other figures
# Input : mfpca_results.rds, written by 05_mfpca.R (window "after_landing")
# Packages: none. Runtime: < 1 second.
# =============================================================================

source(file.path("R", "00_setup.R"))      # DATA_FILE, OUT_DIR, RES_FILE

# --- Settings -----------------------------------------------------------------
WINDOW    <- "after_landing"
THRESHOLD <- 0.80                          # as in 05_mfpca.R
N_SHOW    <- 15                            # components shown
col_line  <- "black"; col_thr <- "grey45"
LEG_LINES <- 5.55                          # legend top, in lines below the x axis

a    <- readRDS(RES_FILE)[[WINDOW]]
k    <- seq_len(min(N_SHOW, length(a$prop)))
prop <- 100 * a$prop[k]; cum <- 100 * a$cum[k]; M <- a$M

# Boxed legend whose top edge is LEG_LINES lines below the x axis of the
# panels, centred on the whole figure (as in the other figures)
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
panel <- function(y, ylim, ylab, tag) {
  plot(k, y, type = "n", xlim = c(0.5, max(k) + 0.5), ylim = ylim, xaxs = "i", yaxs = "i",
       bty = "l", xaxt = "n", xlab = "Multivariate component m", ylab = ylab)
  axis(1, at = k)
  mtext(tag, side = 3, line = 0.3, adj = 0, cex = 0.9)
}

pdf(file.path(OUT_DIR, "fig_mfpca_scree.pdf"), width = 6.5, height = 4.46)
par(mfrow = c(1, 2), mar = c(8.7, 4.2, 1.8, 0.8), las = 1, mgp = c(2.6, 0.7, 0),
    cex.axis = 0.85)
# (a) scree plot: proportion of each component
panel(prop, c(0, 1.1 * max(prop)), "Weighted variance (%)", "(a)")
lines(k, prop, type = "o", pch = 16, cex = 0.7, lwd = 1.4, col = col_line)
# (b) cumulative proportion and threshold
panel(cum, c(0, 100), "Cumulative weighted variance (%)", "(b)")
abline(h = 100 * THRESHOLD, lty = 3, lwd = 1.1, col = col_thr)
abline(v = M, lty = 3, lwd = 1.1, col = col_thr)
lines(k, cum, type = "o", pch = 16, cex = 0.7, lwd = 1.4, col = col_line)
# one legend for both panels
par(xpd = NA)
legend_below(legend = c("Proportion (a) and cumulative proportion (b) of weighted variance",
                        sprintf("Threshold (%d%%)", round(100 * THRESHOLD))),
             col = c(col_line, col_thr), lty = c(1, 3), lwd = c(1.4, 1.1), pch = c(16, NA),
             ncol = 1)
dev.off()

cat(sprintf("Window %s: M = %d components, cumulative %.1f%%\n", WINDOW, M, 100 * a$cum[M]))
cat("Files written to:", OUT_DIR, "\n")
