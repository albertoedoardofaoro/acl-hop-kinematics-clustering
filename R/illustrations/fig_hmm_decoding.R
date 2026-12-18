# =============================================================================
# fig_hmm_decoding.R  -  Illustrative figure for Section 2.4.2 (decoding)
#
# Output (in output/):
#   fig_hmm_decoding.pdf
#     top    : posterior probabilities of the K = 3 states at each of the
#              L = 15 positions of ONE SIMULATED sequence (stacked bars)
#     bottom : the decoded states, by local decoding (state with the largest
#              posterior probability at each position) and by global decoding
#              (Viterbi algorithm, most probable whole sequence)
#   SYNTHETIC example: a 3-state HMM with univariate normal state-dependent
#   densities is simulated (seed SEED) and decoded with the forward-backward and
#   Viterbi recursions of Section 2.4.2. Nothing is estimated from the data.
# Layout: two panels sharing the position axis; boxed legend below, placed as in
# the other figures. Colours of the states as in the other HMM figures.
# Packages: none. Runtime: < 1 second.
# =============================================================================

source(file.path("R", "00_setup.R"))      # DATA_FILE, OUT_DIR, RES_FILE

# --- Settings -----------------------------------------------------------------
K <- 3; L <- 15; SEED <- 21
PI <- c(0.80, 0.15, 0.05)                         # initial probabilities
G  <- matrix(c(0.80, 0.15, 0.05,                  # transition matrix (rows sum to 1)
               0.05, 0.80, 0.15,
               0.05, 0.10, 0.85), K, byrow = TRUE)
MU <- c(-1, 0.6, 2); SD <- 0.9                     # state-dependent normal densities
# Paul Tol's "muted" qualitative scheme (indigo, sand, cyan), designed for
# colour-blind readers; checked with the Machado et al. (2009) simulation:
# smallest CAM02-UCS distance between the three colours >= 34 for normal,
# deutan, protan and tritan vision; smallest distance to the group colours 28.
col_st  <- c("#332288", "#DDCC77", "#88CCEE")      # states 1-3
col_fil <- col_st
col_txt <- c("white", "black", "black")           # readable label on each colour
LEG_LINES <- 5.55                                  # legend top, in lines below the x axis

# --- Simulation, forward-backward and Viterbi -----------------------------------------
set.seed(SEED)
st <- integer(L); st[1] <- sample(1:K, 1, prob = PI)
for (l in 2:L) st[l] <- sample(1:K, 1, prob = G[st[l - 1], ])
y  <- rnorm(L, MU[st], SD)
P  <- sapply(1:K, function(k) dnorm(y, MU[k], SD))           # L x K densities b_k(y_l)
a  <- matrix(0, L, K); b <- matrix(1, L, K)                   # scaled forward / backward
a[1, ] <- PI * P[1, ]; a[1, ] <- a[1, ] / sum(a[1, ])
for (l in 2:L) { a[l, ] <- (a[l - 1, ] %*% G) * P[l, ]; a[l, ] <- a[l, ] / sum(a[l, ]) }
for (l in (L - 1):1) { b[l, ] <- G %*% (P[l + 1, ] * b[l + 1, ]); b[l, ] <- b[l, ] / sum(b[l, ]) }
z   <- a * b; z <- z / rowSums(z)                             # posterior probabilities
loc <- apply(z, 1, which.max)                                 # local decoding
v   <- matrix(0, L, K); v[1, ] <- log(PI) + log(P[1, ])       # Viterbi on the log scale
for (l in 2:L) for (k in 1:K) v[l, k] <- max(v[l - 1, ] + log(G[, k])) + log(P[l, k])
glo <- integer(L); glo[L] <- which.max(v[L, ])
for (l in (L - 1):1) glo[l] <- which.max(v[l, ] + log(G[, glo[l + 1]]))

# --- Figure -------------------------------------------------------------------
pdf(file.path(OUT_DIR, "fig_hmm_decoding.pdf"), width = 6.5, height = 6.0)
layout(matrix(1:2, 2), heights = c(2.4, 2.55))
par(las = 1, mgp = c(2.6, 0.7, 0), cex.axis = 0.85)

# top: posterior probabilities
par(mar = c(1.0, 9.2, 1.2, 1.2))
bp <- barplot(t(z), col = col_fil, border = "white", space = 0.15, ylim = c(0, 1),
              yaxs = "i", axes = FALSE, names.arg = rep("", L))
axis(2, at = seq(0, 1, 0.25))
mtext("Posterior\nprobability", side = 2, line = 3.2, las = 0, cex = 0.9)

# bottom: decoded states (two strips)
par(mar = c(8.7, 9.2, 0.6, 1.2))
plot(NA, xlim = range(bp) + c(-0.5, 0.5) * 1.15, ylim = c(0, 2.4), xaxs = "i", yaxs = "i",
     axes = FALSE, xlab = expression("Position " * italic(l) * " in the sequence"), ylab = "")
for (r in 1:2) {
  s <- if (r == 1) loc else glo
  y0 <- if (r == 1) 1.3 else 0.2
  rect(bp - 0.5, y0, bp + 0.5, y0 + 0.9, col = col_fil[s], border = "white")
  text(bp, y0 + 0.45, s, cex = 0.85, col = col_txt[s])
}
# frame the positions where the two decodings differ
for (l in which(loc != glo)) rect(bp[l] - 0.5, 0.2, bp[l] + 0.5, 2.2, border = "black", lwd = 1.4)
mtext(c("Local\ndecoding", "Global decoding\n(Viterbi)"), side = 2, at = c(1.75, 0.65),
      line = 0.5, las = 1, cex = 0.85, adj = 1)
axis(1, at = bp, labels = 1:L, tick = FALSE, line = -0.6)

# boxed legend below (top edge LEG_LINES lines below the x axis)
par(xpd = NA)
line_in <- par("mai")[1] / par("mar")[1]
y_top <- grconvertY(grconvertY(par("usr")[3], "user", "inches") - LEG_LINES * line_in,
                    "inches", "user")
legend(x = grconvertX(0.5, "ndc", "user"), y = y_top, xjust = 0.5, yjust = 1, ncol = 2, cex = 0.85,
       bty = "o", box.col = "grey50", box.lwd = 0.8, bg = "white",
       legend = c("State 1", "State 2", "State 3", "Decodings differ"),
       fill = c(col_fil, "white"), border = c("white", "white", "white", "black"))
dev.off()

cat("Simulated states:", st, "\nLocal decoding:  ", loc, "\nGlobal decoding: ", glo,
    "\nPositions where they differ:", which(loc != glo), "\n")
cat("File written to:", file.path(OUT_DIR, "fig_hmm_decoding.pdf"), "\n")
