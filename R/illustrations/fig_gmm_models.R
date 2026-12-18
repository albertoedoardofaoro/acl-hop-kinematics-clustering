# =============================================================================
# fig_gmm_models_grid.R  -  Illustrative figure for Section 2.4.1 (Gaussian mixtures)
#
# Output (in output/):
#   fig_gmm_models.pdf   the 14 covariance models of mclust, drawn as contours of
#                        three bivariate Gaussian components. Layout inspired by
#                        Scrucca et al. (2023, Figure 2.2), arranged as a grid:
#                          (the two cells with spherical shape and variable
#                          shape are left empty: such models do not exist)
#                          rows    = family (spherical, diagonal, ellipsoidal with
#                                    equal orientation, ellipsoidal with variable
#                                    orientation): third letter of the label
#                          columns = volume and shape, equal (E) or variable (V):
#                                    first and second letters of the label
#                        SYNTHETIC parameters, chosen only to show the geometry of
#                        Sigma_h = lambda_h U_h Delta_h U_h^T; not estimated from data.
#   Each feature takes the same values wherever it is equal, and the same values
#   wherever it is variable, so that moving along a row or a column changes only
#   the feature named in the header.
# Packages: none. Runtime: < 1 second.
# =============================================================================

source(file.path("R", "00_setup.R"))      # DATA_FILE, OUT_DIR, RES_FILE

# --- Settings -----------------------------------------------------------------
col_line  <- c("#7B2CBF", "#EE3377", "#CCBB44")   # components 1-3, as in fig_gmm_mixture.R
                                                  # (all far from the group colours)
col_fill  <- adjustcolor(col_line, alpha.f = 0.18)
LEVEL     <- 0.95                               # probability inside each contour
LEG_LINES <- 5.55                               # legend offset, as in the other figures
mu <- list(c(-2.6, -1.9), c(2.6, -1.9), c(0, 2.2))   # component means (same in all panels)

# Values of each feature (component 1, 2, 3)
LAM_E <- c(0.30, 0.30, 0.30); LAM_V <- c(0.14, 0.30, 0.50)   # volume lambda_h
SHP_S <- c(1, 1, 1)                                          # spherical: Delta_h = I
SHP_E <- c(3, 3, 3);          SHP_V <- c(4, 1.5, 3)        # axis ratio of Delta_h
ANG_I <- c(0, 0, 0)                                          # coordinate axes: U_h = I
ANG_E <- c(40, 40, 40);       ANG_V <- c(40, -35, 95)        # orientation (degrees)

rot <- function(deg) { a <- deg * pi / 180; matrix(c(cos(a), sin(a), -sin(a), cos(a)), 2) }
# Sigma = lambda U Delta U^T with Delta = diag(r, 1/r), det(Delta) = 1 (r = axis ratio)
make_sigma <- function(lambda, r, angle) {
  U <- rot(angle); lambda * U %*% diag(c(r, 1 / r)) %*% t(U)
}
ellipse <- function(m, S, level = LEVEL, n = 200) {
  e <- eigen(S, symmetric = TRUE); rr <- sqrt(qchisq(level, 2))
  th <- seq(0, 2 * pi, length.out = n)
  t(m + rr * e$vectors %*% diag(sqrt(e$values)) %*% rbind(cos(th), sin(th)))
}

# Grid: rows = third letter, columns = first two letters
rows <- list(I_sph = list(lab = "Spherical",                        shp = "S", ang = ANG_I, l3 = "II"),
             I_dia = list(lab = "Diagonal",                         shp = NA,  ang = ANG_I, l3 = "I"),
             E     = list(lab = "Ellipsoidal,\nequal orientation",    shp = NA,  ang = ANG_E, l3 = "E"),
             V     = list(lab = "Ellipsoidal,\nvariable orientation", shp = NA,  ang = ANG_V, l3 = "V"))
cols <- list(EE = list(lab = "Equal volume\nequal shape",       v = "E", s = "E"),
             VE = list(lab = "Variable volume\nequal shape",    v = "V", s = "E"),
             EV = list(lab = "Equal volume\nvariable shape",    v = "E", s = "V"),
             VV = list(lab = "Variable volume\nvariable shape", v = "V", s = "V"))

# --- Figure -------------------------------------------------------------------
pdf(file.path(OUT_DIR, "fig_gmm_models.pdf"), width = 6.5, height = 7.4)
par(mfrow = c(4, 4), mar = c(0.4, 0.4, 0.4, 0.4), oma = c(4.6, 3.4, 2.6, 0))
lim <- c(-5.6, 5.6)
for (ri in seq_along(rows)) for (ci in seq_along(cols)) {
  rw <- rows[[ri]]; cl <- cols[[ci]]
  plot(NA, xlim = lim, ylim = lim, asp = 1, axes = FALSE, ann = FALSE, xaxs = "i", yaxs = "i")
  spherical <- identical(rw$shp, "S")
  if (spherical && cl$s == "V") {                 # variable shape is not defined for spheres:
    # empty cell, as in Scrucca et al. (2023, Figure 2.2); stated in the caption
  } else {
    box(col = "grey60")
    lam <- if (cl$v == "E") LAM_E else LAM_V
    shp <- if (spherical) SHP_S else if (cl$s == "E") SHP_E else SHP_V
    label <- if (spherical) paste0(cl$v, "II") else paste0(cl$v, cl$s, rw$l3)
    for (h in 1:3) {
      E <- ellipse(mu[[h]], make_sigma(lam[h], shp[h], rw$ang[h]))
      polygon(E, border = col_line[h], col = col_fill[h], lwd = 1.8)
      points(mu[[h]][1], mu[[h]][2], pch = 3, col = col_line[h], cex = 0.8, lwd = 1.5)
    }
    text(lim[1] + 0.4, lim[2] - 0.4, label, adj = c(0, 1), font = 2, cex = 0.95)
  }
  if (ri == 1) mtext(cl$lab, side = 3, line = 0.4, cex = 0.7)
  if (ci == 1) mtext(rw$lab, side = 2, line = 0.4, cex = 0.7)
}

# Boxed legend below the panels (offset from the bottom row as in the
# single-row version of this figure; there is no x axis)
line_in <- par("mai")[1] / par("mar")[1]
y_bot   <- grconvertY(par("usr")[3], "user", "inches")
y_ndc   <- grconvertY(y_bot - 0.4 * LEG_LINES * line_in, "inches", "ndc")
par(fig = c(0, 1, 0, 1), mar = c(0, 0, 0, 0), oma = c(0, 0, 0, 0), new = TRUE)
plot(NA, xlim = c(0, 1), ylim = c(0, 1), xaxs = "i", yaxs = "i", axes = FALSE, ann = FALSE)
legend(x = 0.5, y = grconvertY(y_ndc, "ndc", "user"), xjust = 0.5, yjust = 1, ncol = 4,
       cex = 0.85, bty = "o", box.col = "grey50", box.lwd = 0.8, bg = "white",
       legend = c("Component 1", "Component 2", "Component 3", "Mean of a component"),
       fill = c(col_fill, NA), border = c(col_line, NA),
       col = c(NA, NA, NA, "grey30"), pch = c(NA, NA, NA, 3), pt.lwd = 1.5)
# Each ellipse is the 95% region of its component: (z - mu)' Sigma^-1 (z - mu) <= qchisq(0.95, 2)
dev.off()
cat("File written to:", file.path(OUT_DIR, "fig_gmm_models.pdf"), "\n")
