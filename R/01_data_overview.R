# =============================================================================
# 01_data_overview.R  -  Figures and table for Chapter 1, Section 1.4 (Exploratory analysis)
#
# Input : Data91_f0_hip_foot_knee.RData
#         i.f0.hip, i.f0.knee, i.f0.foot: 148 instants x 91 subjects x 3 components
#         group: 1 = ACLR, 2 = ACLPT, 3 = CTRL
# Output (in output/):
#   fig1b_curves_all.pdf   all 9 signals: individual curves + group means (3 x 3 grid)
#   fig1c_bands_all.pdf    all 9 signals: group mean +/- 1 SD bands (3 x 3 grid),
#                          band edges dashed in the group colour
#   fig1c_bands_all_nodash.pdf  same figure without the dashed edges (for comparison)
#   fig_timing_knee.pdf    knee flexion with the instant of maximal flexion (Sec. 1.3)
#   tab_corr.tex           9 x 9 table: Pearson correlation between signals at the
#                          same instant, median over the 148 instants
# The console prints the values quoted in Sections 1.3 and 1.4.3.
#
# Packages: none (base R only).
# Runtime : a few seconds.
# =============================================================================

source(file.path("R", "00_setup.R"))      # DATA_FILE, OUT_DIR, RES_FILE

load(DATA_FILE)

# --- Settings -----------------------------------------------------------------
TO <- 50     # take-off instant (confirmed by the professors)
TD <- 101    # touch-down
TD_LINE <- 99   # touch-down line in the figures
tt <- 1:148  # normalised time instants

grp_names <- c("ACLR", "ACLPT", "CTRL")          # mapping 1/2/3 confirmed
grp_col   <- c("#0072B2", "#D55E00", "#009E73")  # colour-blind safe palette
grp_lty   <- c(1, 1, 1)                          # all solid: thesis is read in colour
leg_lab   <- paste0(grp_names, " (n = ", table(group), ")")

joints     <- list(Hip = i.f0.hip, Knee = i.f0.knee, Foot = i.f0.foot)
comp_names <- c("Flexion-extension", "Abduction-adduction", "Int.-ext. rotation")

# =============================================================================
# Figures 1b and 1c: 3 x 3 grids (rows = joints, columns = components)
# panel_fun(X) draws one panel, X = 148 x 91 matrix of that signal.
# =============================================================================
grid_figure <- function(file, panel_fun, bands = FALSE, edges = TRUE) {
  pdf(file.path(OUT_DIR, file), width = 7, height = 9.2)   # tall: fills a page
  # Bottom outer margin chosen so that the gap between the x-axis label and the
  # boxed legend is 0.43 inches, the same as in fig_timing_knee.pdf and in the
  # B-spline figures of Chapter 2.
  par(mfrow = c(3, 3), mar = c(3, 3.2, 2, 0.5), oma = c(if (bands) 9.2 else 7.55, 1.5, 0, 0),
      mgp = c(2, 0.6, 0), las = 1, cex.axis = 0.8)
  for (j in names(joints)) for (c in 1:3) {
    panel_fun(joints[[j]][, , c])
    title(main = paste(j, "-", comp_names[c]), cex.main = 0.85, font.main = 1)
    abline(v = c(TO, TD_LINE), lty = 3, col = "grey40")  # take-off and touch-down
  }
  mtext("Normalised time instant", side = 1, outer = TRUE, cex = 0.8, line = 0.5)
  mtext("Angle (degrees)", side = 2, outer = TRUE, cex = 0.8, las = 0)
  # Shared boxed legend below the grid (empty full-page plot used only to place it)
  par(fig = c(0, 1, 0, 1), oma = c(0, 0, 0, 0), mar = c(0, 0, 0, 0), new = TRUE)
  plot(0, 0, type = "n", bty = "n", xaxt = "n", yaxt = "n", xlab = "", ylab = "")
  if (bands) {
    # Two-row legend in one box: row 1 = group means (lines), row 2 = +/- 1 SD
    # bands (shaded, dashed edges). legend() places the labels; the keys are drawn
    # by hand so that they look exactly as in the panels.
    lab2 <- c(rbind(paste0(grp_names, " mean (n = ", table(group), ")"),
                    paste0(grp_names, " mean \u00b1 1 SD")))   # column-wise order
    col2 <- rep(grp_col, each = 2)
    tw   <- max(strwidth(lab2, cex = 1.05)) + 0.05
    leg  <- legend("bottom", legend = lab2, ncol = 3, lty = 1, lwd = 3, col = NA,
                   seg.len = 3, bty = "n", cex = 1.05, text.width = tw,
                   y.intersp = 1.4, inset = 0.01)
    xc  <- 1.05 * par("cex") * xinch(par("cin")[1])     # legend's character width
    yc  <- 1.05 * par("cex") * yinch(par("cin")[2])
    x1  <- leg$text$x - xc; x0 <- x1 - 3 * xc; y <- leg$text$y   # key extents
    is_mean <- rep(c(TRUE, FALSE), 3)
    segments(x0[is_mean], y[is_mean], x1[is_mean], y[is_mean],
             col = col2[is_mean], lwd = 3, lend = 1)
    h <- 0.3 * yc                                       # half height of band key
    b <- !is_mean
    rect(x0[b], y[b] - h, x1[b], y[b] + h,
         col = adjustcolor(col2[b], alpha.f = 0.12), border = NA)
    if (edges) {
      segments(x0[b], y[b] - h, x1[b], y[b] - h, col = col2[b], lwd = 0.8, lty = 2)
      segments(x0[b], y[b] + h, x1[b], y[b] + h, col = col2[b], lwd = 0.8, lty = 2)
    }
    r <- leg$rect; pad <- 0.015
    rect(r$left - pad, r$top - r$h, r$left + r$w + pad, r$top,
         border = "grey50", lwd = 0.8)
  } else {
    legend("bottom", legend = leg_lab, col = grp_col, lty = grp_lty, lwd = 3,
           horiz = TRUE, bty = "o", box.col = "grey50", box.lwd = 0.8, bg = "white",
           cex = 1.15, seg.len = 2.5, text.width = NA, inset = 0.01)
  }
  dev.off()
}

# Figure 1b: individual curves (thin, coloured by group) and group means (thick)
grid_figure("fig1b_curves_all.pdf", function(X) {
  matplot(tt, X, type = "l", lty = 1, lwd = 0.4,
          col = adjustcolor(grp_col[group], alpha.f = 0.25),
          xlab = "", ylab = "", xaxs = "i", bty = "l")
  for (g in 1:3) lines(tt, rowMeans(X[, group == g]),
                       col = grp_col[g], lty = grp_lty[g], lwd = 1.8)
})

# Figure 1c: group mean +/- 1 SD (sd() divides by n_g - 1). Each band is filled with
# its group colour at 12% opacity (3 fill colours in total). With edges = TRUE the
# band limits are also drawn as dashed lines in the group colour.
band_panel <- function(X, edges) {
  m <- sapply(1:3, function(g) rowMeans(X[, group == g]))       # 148 x 3
  s <- sapply(1:3, function(g) apply(X[, group == g], 1, sd))   # 148 x 3
  plot(tt, m[, 1], type = "n", ylim = range(m - s, m + s),
       xlab = "", ylab = "", xaxs = "i", bty = "l")
  for (g in 1:3) {
    polygon(c(tt, rev(tt)), c(m[, g] - s[, g], rev(m[, g] + s[, g])),
            col = adjustcolor(grp_col[g], alpha.f = 0.12), border = NA)
    if (edges) {
      lines(tt, m[, g] - s[, g], col = adjustcolor(grp_col[g], alpha.f = 0.9), lwd = 0.8, lty = 2)
      lines(tt, m[, g] + s[, g], col = adjustcolor(grp_col[g], alpha.f = 0.9), lwd = 0.8, lty = 2)
    }
  }
  for (g in 1:3) lines(tt, m[, g], col = grp_col[g], lty = grp_lty[g], lwd = 1.8)
}
grid_figure("fig1c_bands_all.pdf",        function(X) band_panel(X, edges = TRUE),
            bands = TRUE, edges = TRUE)
grid_figure("fig1c_bands_all_nodash.pdf", function(X) band_panel(X, edges = FALSE),
            bands = TRUE, edges = FALSE)

# =============================================================================
# Figure (Section 1.3): timing of maximal knee flexion after registration
# Curves are aligned only at take-off and touch-down; the
# instant of maximal knee flexion still varies across participants.
# =============================================================================
knee_fe <- i.f0.knee[, , 1]                                   # 148 x 91
pk_to <- apply(knee_fe[1:TO, ], 2, which.max)                 # max flexion before take-off
pk_td <- apply(knee_fe[TD:148, ], 2, which.max) + TD - 1      # max flexion after touch-down
v_to  <- knee_fe[cbind(pk_to, seq_along(pk_to))]
v_td  <- knee_fe[cbind(pk_td, seq_along(pk_td))]

pdf(file.path(OUT_DIR, "fig_timing_knee.pdf"), width = 6.5, height = 4.6)
par(mar = c(8, 4.2, 1.6, 0.8), las = 1)
matplot(tt, knee_fe, type = "l", lty = 1, lwd = 0.5, col = "grey75",
        xlab = "Normalised time instant", ylab = "Knee flexion (degrees)",
        xaxs = "i", bty = "l")
abline(v = c(TO, TD_LINE), lty = 3, col = "grey30")
mtext(c("take-off", "touch-down"), side = 3, at = c(TO, TD_LINE), line = 0.2, cex = 0.75)
points(pk_to, v_to, pch = 16, cex = 0.55)
points(pk_td, v_td, pch = 17, cex = 0.55)
rug(pk_to, ticksize = 0.03, lwd = 0.6); rug(pk_td, ticksize = 0.03, lwd = 0.6)
par(xpd = NA)                                                 # legend below the plot
# Boxed legend: thin grey frame on a white background (as in the grid figures)
legend("bottom", inset = c(0, -0.57), horiz = TRUE, cex = 0.85, pch = c(16, 17),
       bty = "o", box.col = "grey50", box.lwd = 0.8, bg = "white",
       legend = c("Maximal flexion before take-off", "Maximal flexion after touch-down"))
dev.off()

# =============================================================================
# Table: correlation between signals at the same instant
# At each instant t, Pearson correlation across the 91 subjects between every
# pair of the 9 signals; each entry of the table is the median over t.
# =============================================================================
lab <- paste(rep(names(joints), each = 3), c("FE", "AA", "IE"))
S <- unlist(lapply(names(joints), function(j)
  lapply(1:3, function(c) joints[[j]][, , c])), recursive = FALSE)
names(S) <- lab                                 # 9 matrices, 148 instants x 91 subjects

R_t <- sapply(tt, function(t) cor(sapply(S, function(x) x[t, ])),
              simplify = "array")               # 9 x 9 x 148
C_med <- apply(R_t, c(1, 2), median)            # median over instants
dimnames(C_med) <- list(lab, lab)

tex <- c("\\begin{tabular}{l*{9}{r}}", "\\toprule",
         paste0(" & ", paste(lab, collapse = " & "), " \\\\"), "\\midrule")
for (i in 1:9) {
  vals <- sprintf("%.2f", C_med[i, ])
  vals[i] <- "--"                               # diagonal (= 1) not shown
  tex <- c(tex, paste0(lab[i], " & ", paste(vals, collapse = " & "), " \\\\"))
}
tex <- c(tex, "\\bottomrule", "\\end{tabular}")
writeLines(tex, file.path(OUT_DIR, "tab_corr.tex"))

# =============================================================================
# Values quoted in the text of Section 1.4.3
# =============================================================================
# Correlation between instants t and t + h of the same signal, median over t
cat("Correlation across subjects between instants t and t + h, median over t:\n")
for (j in names(joints)) for (c in 1:3) {
  R <- cor(t(joints[[j]][, , c]))               # 148 x 148
  cat(sprintf("  %-5s %-20s h=1: %.3f   h=10: %.2f\n", j, comp_names[c],
              median(R[cbind(1:147, 2:148)]), median(R[cbind(1:138, 11:148)])))
}

# Correlation between signals: table values and range over the instants
cat("\nCorrelation between signals at the same instant, median over instants",
    "(also in tab_corr.tex):\n")
print(round(C_med, 2))
r_hk <- R_t["Hip FE", "Knee FE", ]
cat(sprintf("\nHip FE - Knee FE over the instants: range %.2f to %.2f\n",
            min(r_hk), max(r_hk)))

# Section 1.3: instants of maximal knee flexion
cat("\nMax knee flexion before take-off: instants", min(pk_to), "to", max(pk_to), "\n")
cat("Max knee flexion after touch-down: instants 106-124 for",
    sum(pk_td >= 106 & pk_td <= 124), "of", length(pk_td), "participants\n")

cat("\nFiles written to:", OUT_DIR, "\n")

