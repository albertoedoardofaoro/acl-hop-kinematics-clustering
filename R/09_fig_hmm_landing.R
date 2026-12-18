# =============================================================================
# 09_fig_hmm_landing.R  -  Knee flexion after touch-down and the change at instant 117
#                       (Chapter 3, Section "Dynamic clustering")
#
# Output (in output/):
#   fig_hmm_landing.pdf  knee flexion-extension curves of the 91 participants
#                        from just before touch-down to the end of the hop, with
#                        the instant of peak knee flexion of each participant
#                        and the interval between the changes of state at
#                        instants 105 and 117 (eleventh position)
# Input : Data91_f0_hip_foot_knee.RData
# Packages: none. Runtime: < 1 second.
# =============================================================================

source(file.path("R", "00_setup.R"))      # DATA_FILE, OUT_DIR, RES_FILE
load(DATA_FILE)

TD <- 101; T_ <- 148; C1 <- 105; C2 <- 117   # touch-down; changes of state around position 11
TD_LINE <- 99   # touch-down line in the figures
X0 <- 95                                      # first instant shown
st2 <- "#DDCC77"                              # thesis colour of state 2 (deepest knee flexion)

knee <- i.f0.knee[, , 1]                      # 148 x 91, knee flexion-extension
win  <- X0:T_
pk   <- apply(knee[TD:T_, ], 2, which.max) + TD - 1        # peak after touch-down
pv   <- knee[cbind(pk, seq_along(pk))]
cat("Peak instant: median", median(pk), "IQR", quantile(pk, c(0.25, 0.75)),
    "| % in [105, 117]:", round(100 * mean(pk >= C1 & pk <= C2), 1), "\n")

LEG_LINES <- 5.55
legend_below <- function(..., ncol = 3) {
  line_in <- par("mai")[1] / par("mar")[1]
  y_axis  <- grconvertY(par("usr")[3], "user", "inches")
  y_ndc   <- grconvertY(y_axis - LEG_LINES * line_in, "inches", "ndc")
  par(fig = c(0, 1, 0, 1), mar = c(0, 0, 0, 0), oma = c(0, 0, 0, 0), new = TRUE)
  plot(NA, xlim = c(0, 1), ylim = c(0, 1), xaxs = "i", yaxs = "i", axes = FALSE, ann = FALSE)
  legend(x = 0.5, y = grconvertY(y_ndc, "ndc", "user"), xjust = 0.5, yjust = 1,
         ncol = ncol, cex = 0.85, bty = "o", box.col = "grey50", box.lwd = 0.8,
         bg = "white", seg.len = 2.2, xpd = NA, ...)
}

pdf(file.path(OUT_DIR, "fig_hmm_landing.pdf"), width = 6.5, height = 4.9)
par(mar = c(9.6, 4.6, 2.0, 1.2), las = 1, mgp = c(3.0, 0.7, 0), cex.axis = 0.85)
yl <- range(knee[win, ])
plot(NA, xlim = range(win), ylim = yl, xaxs = "i", bty = "l",
     xlab = "Normalised time instant", ylab = "Knee flexion-extension (degrees)")
rect(C1, yl[1] - 20, C2, yl[2] + 20, col = adjustcolor(st2, alpha.f = 0.45), border = NA)
matlines(win, knee[win, ], lty = 1, lwd = 0.6, col = adjustcolor("grey30", alpha.f = 0.35))
lines(win, rowMeans(knee[win, ]), lwd = 2.6, col = "black")
points(pk, pv, pch = 21, bg = "white", col = "black", cex = 0.8, lwd = 1)
abline(v = TD_LINE, lty = 5, lwd = 1.2)
abline(v = c(C1, C2), lty = 1, lwd = 1.2, col = "grey20")
mtext("Touch-down", side = 3, at = TD_LINE - 0.4, adj = 1, line = 0.3, cex = 0.72)
mtext(c("105", "117"), side = 3, at = c(C1, C2), adj = 0.5, line = 0.3, cex = 0.72)
box(bty = "l")
par(xpd = NA)
legend_below(legend = c("Individual curves", "Mean curve", "Peak flexion of each participant",
                        "Touch-down", "Changes of state at 105 and 117",
                        "Deepest knee flexion state (position 11)"),
             col = c("grey50", "black", "black", "black", "grey20", NA),
             lty = c(1, 1, NA, 5, 1, NA), lwd = c(1, 2.6, NA, 1.2, 1.2, NA),
             pch = c(NA, NA, 21, NA, NA, NA), pt.bg = "white",
             fill = c(NA, NA, NA, NA, NA, adjustcolor(st2, 0.45)),
             border = c(NA, NA, NA, NA, NA, "grey30"), ncol = 2,
             text.width = 0.40, x.intersp = 0.8)
dev.off()
cat("Files written to:", OUT_DIR, "\n")
