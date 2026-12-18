# =============================================================================
# 03_fig_bsplines.R  -  Figures for Chapter 2, Section 2.3.1 (Cubic B-splines)
#
# Output (in output/):
#   fig_bsplines_basis.pdf     the L = 15 cubic B-splines phi_l(t) used in the thesis
#   fig_bsplines_recon.pdf     one recorded curve (knee flexion-extension of the
#                              participant with the median reconstruction error)
#                              and its B-spline reconstruction
# Basis and coefficients as in the analysis:
#   bs(1:148, df = 15, degree = 3, intercept = TRUE), least squares (qr.solve)
#
# Input : Data91_f0_hip_foot_knee.RData (i.f0.knee: 148 x 91 x 3)
# Packages: splines (comes with base R). Runtime: < 1 second.
# =============================================================================

library(splines)

source(file.path("R", "00_setup.R"))      # DATA_FILE, OUT_DIR, RES_FILE
load(DATA_FILE)

# --- Settings -----------------------------------------------------------------
T_ <- 148; L <- 15
TO <- 50; TD <- 101                        # take-off and touch-down instants
TD_LINE <- 99   # touch-down line in the figures
col_bas <- "grey25"                        # B-splines
col_rec <- "#CC79A7"                       # reconstruction (not a group colour)
col_bnd <- "grey94"                        # shaded intervals between knots
col_lmk <- "grey55"                        # take-off / touch-down (light, long dashes)

# --- Basis and coefficients (as in the analysis) ------------------------------
B_grid <- bs(1:T_, df = L, degree = 3, intercept = TRUE)   # 148 x 15
knots  <- attr(B_grid, "knots")                            # 11 interior knots
X      <- i.f0.knee[, , 1]                                 # knee FE, 148 x 91
A      <- qr.solve(B_grid, X)                              # 15 x 91, least squares
rmse   <- sqrt(colMeans((X - B_grid %*% A)^2))
i      <- order(rmse)[ceiling(length(rmse) / 2)]           # median-RMSE participant

tt <- seq(1, T_, length.out = 2000)                        # fine grid for drawing
B  <- bs(tt, knots = knots, Boundary.knots = c(1, T_), degree = 3, intercept = TRUE)
xh <- drop(B %*% A[, i])                                   # reconstruction
pk <- tt[apply(B, 2, which.max)]                           # where each phi_l peaks
br <- c(1, knots, T_)                                      # 12 intervals between knots

# background shared by the two figures: knot intervals and landmarks
background <- function(yl) {
  for (q in seq(1, length(br) - 1, by = 2))
    rect(br[q], yl[1], br[q + 1], yl[2], col = col_bnd, border = NA)
  abline(v = c(TO, TD_LINE), lty = 5, lwd = 0.9, col = col_lmk)
}
# Boxed legend below the plot (as in the figures of Chapter 1).
# Its top edge is placed LEG_LINES text lines below the x axis, measured in
# inches, so that the distance from the axis label is the same in both figures.
LEG_LINES <- 5.55                      # x-axis label is at 2.6 lines (mgp[1])
boxed_legend <- function(...) {
  par(xpd = NA)
  line_in <- par("mai")[1] / par("mar")[1]                       # one line, inches
  y_axis  <- grconvertY(par("usr")[3], "user", "inches")
  y_top   <- grconvertY(y_axis - LEG_LINES * line_in, "inches", "user")
  legend(x = mean(par("usr")[1:2]), y = y_top, xjust = 0.5, yjust = 1,
         ncol = 2, cex = 0.85, bty = "o", box.col = "grey50", box.lwd = 0.8,
         bg = "white", seg.len = 2.2, ...)
}

# --- Figure 1: the basis ------------------------------------------------------
pdf(file.path(OUT_DIR, "fig_bsplines_basis.pdf"), width = 6.5, height = 4.46)
par(mar = c(8.7, 4.2, 3, 1.2), las = 1, mgp = c(2.6, 0.7, 0))
yl <- c(0, 1.12)
plot(NA, xlim = c(1, T_), ylim = yl, xaxs = "i", yaxs = "i", bty = "n",
     xlab = "Normalised time instant", ylab = expression(phi[l](t)))
background(yl)
matlines(tt, B, lty = 1, lwd = 1.2, col = col_bas)
box(bty = "l")
axis(3, at = pk, labels = FALSE, tcl = -0.25)              # position l at each peak
text(pk, yl[2] + 0.05 * diff(yl), labels = 1:L, cex = 0.7, xpd = NA)
mtext(expression("Position " * l), side = 3, line = 1.4, cex = 0.8)
boxed_legend(legend = c(expression("B-splines " * phi[l](t)), "Intervals between knots",
                        "Take-off and touch-down"),
             pch = c(NA, 22, NA), pt.cex = c(NA, 2, NA), pt.bg = c(NA, col_bnd, NA),
             pt.lwd = 0.6, col = c(col_bas, "grey60", col_lmk),
             lty = c(1, NA, 5), lwd = c(1.2, NA, 0.9))
dev.off()

# --- Figure 2: one curve and its reconstruction -------------------------------
pdf(file.path(OUT_DIR, "fig_bsplines_recon.pdf"), width = 6.5, height = 4.46)
par(mar = c(8.7, 4.2, 1.5, 1.2), las = 1, mgp = c(2.6, 0.7, 0))
yl <- range(X[, i], xh); yl <- yl + c(-0.06, 0.06) * diff(yl)
plot(NA, xlim = c(1, T_), ylim = yl, xaxs = "i", yaxs = "i", bty = "n",
     xlab = "Normalised time instant", ylab = "Knee flexion (degrees)")
background(yl)
lines(tt, xh, lwd = 2.2, col = col_rec)
points(1:T_, X[, i], pch = 16, cex = 0.32, col = "black")
box(bty = "l")
boxed_legend(legend = c("Recorded values", expression("Reconstruction " * hat(x)(t)),
                        "Intervals between knots", "Take-off and touch-down"),
             pch = c(16, NA, 22, NA), pt.cex = c(0.6, NA, 2, NA),
             pt.bg = c(NA, NA, col_bnd, NA), pt.lwd = 0.6,
             col = c("black", col_rec, "grey60", col_lmk),
             lty = c(NA, 1, NA, 5), lwd = c(NA, 2.2, NA, 0.9))
dev.off()

cat(sprintf("Participant %d (group %d), RMSE %.2f degrees\n", i, group[i], rmse[i]))
cat("Files written to:", OUT_DIR, "\n")
