# =============================================================================
# 10_fig_hmm_body.R  -  Schematic summary of the dynamic clustering on the body
#                    (Chapter 3, Section "Dynamic clustering")
#
# Output (in output/):
#   fig_hmm_body.pdf  schematic one-leg hop figures above the share of
#                     participants in each state at each position, by group
# Input : hmm_states.rds, written by 08_hmm_dynamic.R (decoded states of the
#         model with K = 3 states, clinical group, B-spline peaks, M_k)
# What comes from the model:
#   - the bands: for each clinical group and each of the 15 positions, the
#     share of participants decoded in each state (all 91 participants);
#   - the knee bend of each figure: mean knee flexion-extension coefficient
#     of its state (element knee, FE of M_k; positive = flexion);
#   - the count under each figure: participants in that state at that position.
# Everything else (posture of trunk, arms, hip, foot, other leg, segment
# lengths) is schematic and does not come from the data.
# Packages: none. Runtime: < 1 second.
# =============================================================================

source(file.path("R", "00_setup.R"))      # DATA_FILE, OUT_DIR, RES_FILE

# --- From the model -----------------------------------------------------------
h      <- readRDS(file.path(OUT_DIR, "hmm_states.rds"))
s      <- h$states; group <- h$group; L <- ncol(s); n <- nrow(s); T_ <- 148
st_col <- c("#332288", "#DDCC77", "#88CCEE")      # thesis state colours
grp_name <- c("ACLR", "ACLPT", "CTRL")
knee   <- h$M[2, 1, ]                             # mean knee FE coefficient by state
brk    <- c(1, (h$centre[-L] + h$centre[-1]) / 2, T_)   # cell of each position
TO <- 50; TD <- 101                               # take-off and touch-down
TD_LINE <- 99   # touch-down line in the figures
LEG_LINES <- 4.0

# --- Schematic figure ---------------------------------------------------------
# Sagittal plane, facing right. Angles in degrees from the downward vertical,
# positive = pointing forward. The knee bend of the hopping leg is
# thigh - shank = knee flexion.
deg <- pi / 180
seg <- function(p, len, ang, up = FALSE) {        # end point of a segment
  s <- if (up) 1 else -1
  c(p[1] + len * sin(ang * deg), p[2] + s * len * cos(ang * deg))
}
pose <- function(trunk, thigh, kneeflex, foot, swing_th, swing_kn,
                 sh_arm, el_arm, airborne = 0) {
  L <- c(trunk = 0.52, thigh = 0.44, shank = 0.43, foot = 0.15,
         uarm = 0.29, farm = 0.26, head = 0.10, neck = 0.06)
  hip  <- c(0, 0)
  sh   <- seg(hip, L["trunk"], trunk, up = TRUE)
  head <- seg(sh, L["neck"] + L["head"], trunk, up = TRUE)
  kn   <- seg(hip, L["thigh"], thigh)
  an   <- seg(kn, L["shank"], thigh - kneeflex)
  toe  <- c(an[1] + L["foot"] * cos(foot * deg), an[2] - L["foot"] * sin(foot * deg))
  kn2  <- seg(hip, L["thigh"], swing_th)
  an2  <- seg(kn2, L["shank"], swing_th - swing_kn)
  toe2 <- c(an2[1] + L["foot"] * cos(15 * deg), an2[2] - L["foot"] * sin(15 * deg))
  el   <- seg(sh, L["uarm"], sh_arm)
  wr   <- seg(el, L["farm"], sh_arm + el_arm)
  pts  <- list(hip = hip, sh = sh, head = head, kn = kn, an = an, toe = toe,
               kn2 = kn2, an2 = an2, toe2 = toe2, el = el, wr = wr)
  base <- min(an[2], toe[2])                      # lowest point of the hopping foot
  lapply(pts, function(p) p - c(0, base - airborne))
}
draw_pose <- function(P, x0, sc) {
  tr <- function(p) c(x0 + sc * p[1], sc * p[2])
  ln <- function(a, b, col, lwd) { A <- tr(a); B <- tr(b); segments(A[1], A[2], B[1], B[2], col = col, lwd = lwd) }
  g <- "grey65"; k <- "grey15"
  ln(P$hip, P$kn2, g, 3); ln(P$kn2, P$an2, g, 3); ln(P$an2, P$toe2, g, 3)   # other leg
  ln(P$hip, P$sh, k, 3.2)                                                   # trunk
  ln(P$sh, P$el, k, 2.6); ln(P$el, P$wr, k, 2.6)                            # arm
  ln(P$hip, P$kn, k, 3.4); ln(P$kn, P$an, k, 3.4); ln(P$an, P$toe, k, 3.4)  # hopping leg
  h <- tr(P$head); symbols(h[1], h[2], circles = 0.10 * sc, inches = FALSE, add = TRUE,
                           bg = "white", fg = k, lwd = 2.4)
  K <- tr(P$kn); points(K[1], K[2], pch = 21, bg = "white", col = k, cex = 1.1, lwd = 1.5)
}

#            trunk thigh knee        foot swing_th swing_kn arm  elbow airborne
poses <- list(
  pose(       8,   18,  knee[1],    0,   10,      90,     5,  -10),          # start
  pose(      38,   50,  knee[2],    0,   25,      95,   -45,  -15),          # loading
  pose(      20,   22,  knee[3],   50,   20,      95,    60,   20, 0.30),    # flight
  pose(      32,   46,  knee[2],    0,   25,      95,    35,   20),          # absorbing
  pose(      10,   20,  knee[1],    0,   10,      90,    10,  -10))          # end
pose_x  <- c(10, 36, 70, 109, 138)             # where each figure is drawn
pose_st <- c(1, 2, 3, 2, 1)                      # its state
pose_ps <- c(1, 5, 7, 11, 15)                    # position it refers to
pose_n  <- sapply(1:5, function(j) sum(s[, pose_ps[j]] == pose_st[j]))
cat("Participants in the state of each figure at its position:", pose_n, "of", n, "\n")
cat("Knee coefficients by state:", round(knee, 1), "\n")
pose_lb <- c("Start", "Loading", "Flight", "Landing", "End")
SC <- 22                                         # body units -> instants

# --- Figure -------------------------------------------------------------------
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

pdf(file.path(OUT_DIR, "fig_hmm_body.pdf"), width = 6.5, height = 6.0)
par(mar = c(7.6, 5.2, 0.5, 1), mgp = c(2.2, 0.6, 0), cex.axis = 0.85)
RH <- 7; GAP <- 1.2; TOP <- -26                  # band rows: height, gap, top
YR <- sapply(1:3, function(g) TOP - (g - 1) * (RH + GAP) - c(RH, 0))   # 2 x 3: bottom, top
plot(NA, xlim = c(1, 148), ylim = c(min(YR) - 1, 50), axes = FALSE, ann = FALSE, xaxs = "i")
# bands: share of the participants of each group in each state, at each position
for (g in 1:3) {
  sg <- s[group == g, , drop = FALSE]
  for (p in 1:L) {
    sh <- tabulate(sg[, p], 3) / nrow(sg)
    y  <- YR[1, g] + RH * c(0, cumsum(sh))
    rect(brk[p], y[-4], brk[p + 1], y[-1], col = st_col, border = NA)
  }
  rect(1, YR[1, g], 148, YR[2, g], border = "grey30", lwd = 0.6)
  text(-1, mean(YR[, g]), sprintf("%s (%d)", grp_name[g], nrow(sg)), adj = 1,
       cex = 0.72, col = "black", font = 2, xpd = NA)
}
segments(brk[2:L], min(YR), brk[2:L], max(YR), col = "white", lwd = 0.6)
rect(brk[pose_ps], min(YR), brk[pose_ps + 1], max(YR), border = "black", lwd = 1.3)
segments(c(TO, TD_LINE), min(YR) - 1, c(TO, TD_LINE), 48, lty = 2, col = "grey30")
axis(1, at = c(1, seq(20, 140, 20), 148), pos = min(YR) - 1)
mtext("Normalised time instant", side = 1, line = 1.6, cex = 0.85)
# figures, leader lines and labels
for (j in seq_along(poses)) {
  xa <- (brk[pose_ps[j]] + brk[pose_ps[j] + 1]) / 2
  segments(pose_x[j], -20.5, xa, max(YR), col = "grey55", lwd = 0.8)
  draw_pose(poses[[j]], pose_x[j], SC)
  text(pose_x[j], -2.6, pose_lb[j], cex = 0.72, font = 2)
  text(pose_x[j], -8.6, bquote("knee" ~ .(sprintf("%.1f", knee[pose_st[j]])) * degree), cex = 0.66)
  text(pose_x[j], -14.0, sprintf("%d of %d", pose_n[j], n), cex = 0.66)
  points(pose_x[j], -20.5, pch = 22, bg = st_col[pose_st[j]], col = "grey30", cex = 1.2)
}
segments(1, 0, 148, 0, col = "grey60")           # ground
par(xpd = NA)
legend_below(legend = c("State 1", "State 2", "State 3", "Take-off and touch-down"),
             fill = c(st_col, NA), border = c(rep("grey30", 3), NA),
             lty = c(NA, NA, NA, 2), col = c(NA, NA, NA, "grey30"), ncol = 2)
dev.off()
cat("Files written to:", OUT_DIR, "\n")
