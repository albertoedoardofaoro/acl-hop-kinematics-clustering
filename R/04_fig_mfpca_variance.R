# =============================================================================
# 04_fig_mfpca_variance.R  -  Figure for Chapter 2, Section 2.3.3 (weighted MFPCA)
#
# Output (in output/):
#   fig_mfpca_variance.pdf   share of the total variance of each of the nine
#                            signals (integrated variance over the domain), and
#                            the equal share 1/9 that each signal has with the
#                            weights w_jc = 1 / integrated variance
#                            Layout as the B-spline figures: boxed legend whose top
#                            edge is LEG_LINES lines below the x axis
# Integrated variance as in the analysis (FPCA.qmd): sum over the instants of
# the sample variance across participants.
#
# Input : Data91_f0_hip_foot_knee.RData (i.f0.hip, i.f0.knee, i.f0.foot: 148 x 91 x 3)
# Packages: none. Runtime: < 1 second.
# =============================================================================

source(file.path("R", "00_setup.R"))      # DATA_FILE, OUT_DIR, RES_FILE
load(DATA_FILE)

# --- Settings -----------------------------------------------------------------
DOMAIN  <- 1:148                           # whole hop; change for a phase
PALETTE <- "purples"                       # "purples", "blues" or "okabeito"
col_cmp <- switch(PALETTE,
  # ColorBrewer sequential "Purples" (9-class values, classes 8, 6, 4)
  purples  = c(FE = "#54278F", AA = "#807DBA", IE = "#BCBDDC"),
  # ColorBrewer sequential "Blues" (9-class values, classes 8, 6, 4)
  blues    = c(FE = "#08519C", AA = "#4292C6", IE = "#9ECAE1"),
  # Okabe-Ito (Wong 2011) colours not used for the clinical groups
  okabeito = c(FE = "#CC79A7", AA = "#E69F00", IE = "#56B4E9"))
col_eq  <- "black"                         # equal share with weights
LEG_LINES <- 5.55                          # as in the B-spline figures

# --- Integrated variance of the nine signals (rows: joints, columns: components)
joints <- list(Hip = i.f0.hip, Knee = i.f0.knee, Foot = i.f0.foot)
tv <- t(sapply(joints, function(a)
  sapply(1:3, function(c) sum(apply(a[DOMAIN, , c], 1, var)))))
colnames(tv) <- names(col_cmp)
share <- 100 * tv / sum(tv)                # % of the total (unweighted) variance

# --- Figure -------------------------------------------------------------------
pdf(file.path(OUT_DIR, "fig_mfpca_variance.pdf"), width = 6.5, height = 4.46)
par(mar = c(8.7, 4.2, 1.2, 1.2), las = 1, mgp = c(2.6, 0.7, 0))
yl <- c(0, 1.12 * max(share))
bp <- barplot(t(share), beside = TRUE, col = col_cmp, border = "grey20", lwd = 0.6,
              ylim = yl, yaxs = "i", ylab = "Share of total variance (%)",
              space = c(0, 0.8), axisnames = FALSE)
abline(h = 100 / 9, lty = 5, lwd = 1.2, col = col_eq)
barplot(t(share), beside = TRUE, col = col_cmp, border = "grey20", lwd = 0.6,  # bars over the line
        space = c(0, 0.8), axes = FALSE, axisnames = FALSE, add = TRUE)
text(bp, t(share) + 0.025 * diff(yl), sprintf("%.1f", t(share)), cex = 0.75, xpd = NA)
axis(1, at = colMeans(bp), labels = rownames(share), tick = FALSE)   # joint names
mtext("Joint", side = 1, line = 2.6)                                  # as xlab
box(bty = "l")

# Boxed legend below the plot (as in the B-spline figures)
par(xpd = NA)
line_in <- par("mai")[1] / par("mar")[1]
y_top   <- grconvertY(grconvertY(par("usr")[3], "user", "inches") - LEG_LINES * line_in,
                      "inches", "user")
legend(x = mean(par("usr")[1:2]), y = y_top, xjust = 0.5, yjust = 1, ncol = 2,
       cex = 0.85, bty = "o", box.col = "grey50", box.lwd = 0.8, bg = "white",
       legend = c("Flexion-extension (FE)", "Abduction-adduction (AA)",
                  "Internal-external rotation (IE)", "Equal share with weights (1/9)"),
       fill = c(col_cmp, NA), border = c("grey20", "grey20", "grey20", NA),
       col = c(NA, NA, NA, col_eq), lty = c(NA, NA, NA, 5), lwd = c(NA, NA, NA, 1.2),
       seg.len = 2.2)
dev.off()

print(round(share, 1))
cat("Ratio largest / smallest:", round(max(tv) / min(tv), 2), "\n")
cat("File written to:", file.path(OUT_DIR, "fig_mfpca_variance.pdf"), "\n")
