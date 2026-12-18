# =============================================================================
# fig_gmm_mixture.R  -  Illustrative figure for Section 2.4.1 (Gaussian mixtures)
#
# Output (in output/):
#   fig_gmm_mixture.pdf   a univariate Gaussian mixture with three components:
#     a simulated sample of N_SIM scores drawn from the mixture, shown as a grey
#     histogram (only the scores are observed, not their components); weighted
#     component densities pi_h N(zeta; mu_h, sigma_h^2), dashed, and the mixture
#     density (their sum), solid black  [idea of Scrucca et al. 2023, Figure 2.1]
#   SYNTHETIC parameters (M = 1, H = 3), chosen only for illustration.
# Layout: one panel; one boxed legend below, placed as in the other figures.
# Packages: none. Runtime: < 1 second.
# =============================================================================

source(file.path("R", "00_setup.R"))      # DATA_FILE, OUT_DIR, RES_FILE

# --- Settings -----------------------------------------------------------------
PI    <- c(0.5, 0.3, 0.2)                        # mixing proportions pi_h
MU    <- c(-2, 1, 3.5)                           # means mu_h
SD    <- c(1.0, 0.7, 1.0)                        # standard deviations sigma_h
col_h <- c("#7B2CBF", "#EE3377", "#CCBB44")      # violet; magenta (Tol vibrant); yellow (Tol bright)
                                                 # all far from the group colours #0072B2, #D55E00, #009E73
col_mix <- "black"; col_unc <- "grey62"
LEG_LINES <- 5.55                                # legend top, in lines below the x axis
N_SIM <- 1000; SEED <- 1                         # simulated sample
BW    <- 0.25                                    # histogram bin width
col_hist <- "grey88"                             # histogram of the simulated sample

set.seed(SEED)
comp <- sample(1:3, N_SIM, replace = TRUE, prob = PI)          # latent component
zs   <- rnorm(N_SIM, MU[comp], SD[comp])                       # simulated scores
brk  <- seq(floor(min(zs) / BW) * BW, ceiling(max(zs) / BW) * BW, by = BW)
hden <- hist(zs, breaks = brk, plot = FALSE)$density            # density scale

z    <- seq(-5.5, 7, length.out = 1000)
wdens <- sapply(1:3, function(h) PI[h] * dnorm(z, MU[h], SD[h]))   # pi_h N(z; mu_h, sigma_h^2)
mix   <- rowSums(wdens)                                            # mixture density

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

# --- Figure -------------------------------------------------------------------
pdf(file.path(OUT_DIR, "fig_gmm_mixture.pdf"), width = 6.5, height = 4.4)
par(las = 1, mgp = c(2.6, 0.7, 0), cex.axis = 0.85, mar = c(8.7, 4.2, 1.2, 1.2))

plot(z, mix, type = "n", ylim = c(0, 1.12 * max(mix, hden)), xaxs = "i", yaxs = "i",
     bty = "l", xlab = expression("Score " * zeta), ylab = "Density")
rect(head(brk, -1), 0, brk[-1], hden, col = col_hist, border = "white", lwd = 0.5)
lines(z, mix, col = col_mix, lwd = 2.2)                 # mixture first, components on top
for (h in 1:3) lines(z, wdens[, h], col = col_h[h], lty = 2, lwd = 2.2)
box(bty = "l")

par(xpd = NA)
legend_below(legend = c("Component 1", "Component 2", "Component 3",
                        "Mixture density", "Simulated scores"),
             col = c(col_h, col_mix, "grey50"), lty = c(2, 2, 2, 1, NA),
             lwd = c(2.2, 2.2, 2.2, 2.2, NA),
             pch = c(NA, NA, NA, NA, 22), pt.bg = c(NA, NA, NA, NA, col_hist), pt.cex = 2,
             ncol = 3)
dev.off()

cat("File written to:", file.path(OUT_DIR, "fig_gmm_mixture.pdf"), "\n")
