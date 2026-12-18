# =============================================================================
# 08_hmm_dynamic.R  -  Dynamic clustering (Chapter 3, Section "Dynamic clustering")
#
# Matrix-variate hidden Markov model (MatrixHMM) on the sequences of B-spline
# coefficients, as described in Chapter 2:
#   - cubic B-splines bs(1:148, df = L, degree = 3, intercept = TRUE), L = 15,
#     coefficients by least squares (Equation eq:ls);
#   - A_i(l): 3 x 3 matrix, rows = joints (hip, knee, foot),
#     columns = angle components (FE, AA, IE) (Equation eq:Amatrix);
#   - matrix normal states, row structure VVV, column structure VV;
#   - 50 random starts (package default) with a fixed seed, tolerance 1e-3,
#     at most 500 iterations (package defaults), local decoding;
#   - each K fitted with five seeds: the fit with the largest log-likelihood is
#     the model, and the agreement of the other four fits with it measures stability;
#   - K = 2, ..., 6; BIC as reported by the package (smaller is better);
#   - residual dependence r_bar (Section sec:mhmm_ci);
#   - stability: each model refitted with five different seeds;
#   - landmarks: an event is recovered for a participant if the state changes
#     at one of the two possible change instants closest to it (Section sec:mhmm_sel).
#
# Input : Data91_f0_hip_foot_knee.RData
# Output (in output/):
#   tab_hmm_K.tex         comparison of K = 2, ..., 6
#   tab_hmm_ci.tex        residual dependence: recorded matrices, L = 15, L = 12
#   tab_hmm_params.tex    initial and transition probabilities of the chosen model
#   fig_hmm_means.pdf     mean matrices M_k of the chosen model
#   fig_hmm_sequences.pdf decoded sequences, by clinical group
#   fig_hmm_changes.pdf   where the states change, by clinical group
#   hmm_fits.rds          all fitted models (re-used if the script is run again)
#   console               everything quoted in the text
# Packages: splines, MatrixHMM. Runtime: about 15-20 minutes the first time
# (25 fits on the coefficients, plus the comparison fits), seconds afterwards.
# =============================================================================

library(splines)
library(MatrixHMM)

source(file.path("R", "00_setup.R"))      # DATA_FILE, OUT_DIR, RES_FILE
load(DATA_FILE)                                                  # i.f0.hip/knee/foot, group

# --- Settings -----------------------------------------------------------------
T_        <- 148
L         <- 15
K_RANGE   <- 2:6
SEEDS     <- 1:5            # five fits for each K; the one with the largest log-likelihood is kept
NSTART    <- 50             # package default
N_THREADS <- 4
TO <- 50; TD <- 101         # take-off and touch-down (Chapter 1)
TD_LINE <- 99   # touch-down line in the figures
K_CHOSEN  <- 3              # set AFTER inspecting tab_hmm_K.tex and the console output
L_ALT     <- 12             # alternative number of B-splines for the comparison
grp_name  <- c("ACLR", "ACLPT", "CTRL"); grp_col <- c("#0072B2", "#D55E00", "#009E73")
st_col    <- c("#332288", "#DDCC77", "#88CCEE", "#CC6677", "#999933", "#882255")  # states
jnt_name  <- c("Hip", "Knee", "Foot")
cmp_name  <- c("Flexion-extension", "Abduction-adduction", "Internal-external rotation")
LEG_LINES <- 5.55
FIT_FILE  <- file.path(OUT_DIR, "hmm_fits.rds")

joints <- list(i.f0.hip, i.f0.knee, i.f0.foot)                   # rows: hip, knee, foot
n <- length(group)

# --- Helpers ------------------------------------------------------------------
# 3 x 3 x n x L array of coefficients a_{ijcl} (layout required by MatrixHMM:
# rows x columns x units x positions)
coef_array <- function(L) {
  B <- bs(1:T_, df = L, degree = 3, intercept = TRUE)
  Y <- array(NA, c(3, 3, n, L))
  for (j in 1:3) for (c in 1:3) Y[j, c, , ] <- t(qr.solve(B, joints[[j]][, , c]))
  list(Y = Y, B = B)
}
# 3 x 3 x n x T array of the recorded matrices X_i(t)
raw_array <- function() {
  X <- array(NA, c(3, 3, n, T_))
  for (j in 1:3) for (c in 1:3) X[j, c, , ] <- t(joints[[j]][, , c])
  X
}
fit_hmm <- function(Y, K, seed) {
  init <- Eigen.HMM_init(Y = Y, k = K, density = "MVN", mod.row = "VVV", mod.col = "VV",
                         nstartR = NSTART, nThreads = N_THREADS, seed = seed)
  extract.bestM(Eigen.HMM_fit(Y = Y, init.par = init, nThreads = N_THREADS), top = 1)[[1]]
}
# residual dependence r_bar (Section sec:mhmm_ci)
r_bar <- function(Y, fit) {
  s <- fit$class; r <- c()
  for (i in 1:dim(Y)[3]) {
    same <- which(s[i, -1] == s[i, -ncol(s)])          # positions in D_i
    if (length(same) < 3) next
    for (j in 1:3) for (c in 1:3) {
      e <- Y[j, c, i, ] - fit$M[j, c, s[i, ]]           # residuals e_ijc(l)
      r <- c(r, cor(e[same], e[same + 1]))
    }
  }
  mean(r, na.rm = TRUE)
}
# reconstruction error (Equation eq:rmse)
rmse <- function(L) {
  B <- bs(1:T_, df = L, degree = 3, intercept = TRUE)
  sqrt(mean(sapply(joints, function(x) sapply(1:3, function(c) {
    X <- x[, , c]; mean((X - B %*% qr.solve(B, X))^2) }))))
}
# instants of the changes of state of one sequence (halfway between the peaks)
centre <- unname(apply(bs(1:T_, df = L, degree = 3, intercept = TRUE), 2, which.max))
cand   <- (centre[-1] + centre[-L]) / 2                            # possible change instants
near   <- function(ev) c(max(cand[cand < ev]), min(cand[cand > ev]))
sw_pos <- function(x) { j <- which(diff(x) != 0); (centre[j] + centre[j + 1]) / 2 }
recovery <- function(fit) {
  sw <- lapply(1:nrow(fit$class), function(i) sw_pos(fit$class[i, ]))
  c(take_off   = mean(sapply(sw, function(x) any(x %in% near(TO)))),
    touch_down = mean(sapply(sw, function(x) any(x %in% near(TD)))),
    changes    = mean(sapply(sw, length)))
}
# share of positions decoded in the same state by two fits, after matching labels
perms <- function(v) if (length(v) <= 1) list(v) else
  do.call(c, lapply(seq_along(v), function(i) lapply(perms(v[-i]), function(p) c(v[i], p))))
agreement <- function(c1, c2, K) max(sapply(perms(1:K), function(p) mean(p[c2] == c1)))
# relabel states in order of first appearance along the hop (average, over the
# participants who visit the state, of the first position in that state)
relabel <- function(fit) {
  K <- dim(fit$M)[3]
  first <- function(k) mean(apply(fit$class, 1, function(x) {
    w <- which(x == k); if (length(w)) w[1] else NA }), na.rm = TRUE)
  o <- order(sapply(1:K, first))
  new <- match(1:K, o)                                   # old label -> new label
  fit$class[] <- new[fit$class]
  fit$M <- fit$M[, , o, drop = FALSE]; fit$U <- fit$U[, , o, drop = FALSE]
  fit$V <- fit$V[, , o, drop = FALSE]; fit$prior <- fit$prior[o]
  fit$PI <- fit$PI[o, o]; fit
}

# --- Fits (re-used if already saved) ------------------------------------------
YL <- coef_array(L)
if (file.exists(FIT_FILE)) {
  fits <- readRDS(FIT_FILE)
} else {
  fits <- list()
  for (K in K_RANGE) for (sd in SEEDS) {
    cat("Fitting K =", K, "seed =", sd, "\n")
    fits[[paste0("K", K, "_s", sd)]] <- fit_hmm(YL$Y, K, sd)
  }
  saveRDS(fits, FIT_FILE)
}
get_fit <- function(K, sd = 1) fits[[paste0("K", K, "_s", sd)]]
best_seed <- function(K) SEEDS[which.max(sapply(SEEDS, function(sd) get_fit(K, sd)$loglik))]
get_model <- function(K) get_fit(K, best_seed(K))

# --- Comparison of K = 2, ..., 6 ------------------------------------------------
tabK <- do.call(rbind, lapply(K_RANGE, function(K) {
  b   <- best_seed(K); f <- get_fit(K, b)
  rec <- recovery(f)
  agr <- sapply(setdiff(SEEDS, b), function(sd) agreement(f$class, get_fit(K, sd)$class, K))
  ll  <- sapply(SEEDS, function(sd) get_fit(K, sd)$loglik)
  data.frame(K = K, best_seed = b, n_best = sum(ll > max(ll) - 1),
             kappa = f$npar, loglik = f$loglik, BIC = f$BIC,
             r_bar = r_bar(YL$Y, f),
             take_off = 100 * rec[["take_off"]], touch_down = 100 * rec[["touch_down"]],
             changes = rec[["changes"]], min_agreement = 100 * min(agr),
             loglik_range = diff(range(ll)), iter = f$iter, mark = f$mark)
}))
cat("\n==== Comparison of K ====\n"); print(round(tabK, 3), row.names = FALSE)
cat("(n_best = number of seeds within 1 of the largest log-likelihood;",
    "mark = 1 would mean that the log-likelihood decreased at the last iteration)\n")

sink(file.path(OUT_DIR, "tab_hmm_K.tex"))
cat("\\begin{tabular}{rrrrrrrr}\n\\toprule\n")
cat("$K$ & $\\kappa$ & BIC & $\\bar{r}$ & Take-off (\\%) & Touch-down (\\%) & Changes & Agreement (\\%) \\\\\n\\midrule\n")
for (r in seq_len(nrow(tabK))) with(tabK[r, ],
  cat(sprintf("%d & %d & %.1f & %.3f & %.1f & %.1f & %.2f & %.1f \\\\\n",
              K, kappa, BIC, r_bar, take_off, touch_down, changes, min_agreement)))
cat("\\bottomrule\n\\end{tabular}\n")
sink()

# --- Residual dependence: recorded matrices, L = 15, L = L_ALT ------------------
cmp_file <- file.path(OUT_DIR, paste0("hmm_fits_comparison_K", K_CHOSEN, "_best.rds"))
if (file.exists(cmp_file)) {
  cmp <- readRDS(cmp_file)
} else {
  cat("\nFitting the comparison models (K =", K_CHOSEN, ")\n")
  Yalt <- coef_array(L_ALT)$Y
  Xraw <- raw_array()
  best_of_seeds <- function(Y) {            # same rule as for the main models
    fs <- lapply(SEEDS, function(sd) fit_hmm(Y, K_CHOSEN, sd))
    fs[[which.max(sapply(fs, `[[`, "loglik"))]]
  }
  cmp  <- list(alt = best_of_seeds(Yalt), raw = best_of_seeds(Xraw),
               Yalt = Yalt, Xraw = Xraw)
  saveRDS(cmp, cmp_file)
}
tabCI <- data.frame(
  input  = c(sprintf("Recorded matrices (T = %d)", T_),
             sprintf("B-spline coefficients (L = %d)", L),
             sprintf("B-spline coefficients (L = %d)", L_ALT)),
  r_bar  = c(r_bar(cmp$Xraw, cmp$raw), r_bar(YL$Y, get_model(K_CHOSEN)), r_bar(cmp$Yalt, cmp$alt)),
  rmse   = c(NA, rmse(L), rmse(L_ALT)))
cat("\n==== Residual dependence (K =", K_CHOSEN, ") ====\n"); print(tabCI, digits = 3, row.names = FALSE)
# the chosen model with L = L_ALT: persistence of the states and landmark recovery
fa   <- relabel(cmp$alt)
c_a  <- unname(apply(bs(1:T_, df = L_ALT, degree = 3, intercept = TRUE), 2, which.max))
cd_a <- (c_a[-1] + c_a[-L_ALT]) / 2
nr_a <- function(ev) c(max(cd_a[cd_a < ev]), min(cd_a[cd_a > ev]))
sw_a <- lapply(1:n, function(i) { j <- which(diff(fa$class[i, ]) != 0); (c_a[j] + c_a[j + 1]) / 2 })
cat("\nWith L =", L_ALT, ": probability of staying in each state:", diag(fa$PI),
    "\n  take-off recovered (%):", round(100 * mean(sapply(sw_a, function(x) any(x %in% nr_a(TO)))), 1),
    "| touch-down recovered (%):", round(100 * mean(sapply(sw_a, function(x) any(x %in% nr_a(TD)))), 1),
    "| changes per participant:", round(mean(sapply(sw_a, length)), 2),
    "\n  possible change instants:", cd_a, "\n")

sink(file.path(OUT_DIR, "tab_hmm_ci.tex"))
cat("\\begin{tabular}{lrr}\n\\toprule\n")
cat("Sequence & $\\bar{r}$ & RMSE (degrees) \\\\\n\\midrule\n")
cat(sprintf("Recorded matrices, $T = %d$ & %.3f & -- \\\\\n", T_, tabCI$r_bar[1]))
cat(sprintf("B-spline coefficients, $L = %d$ & %.3f & %.2f \\\\\n", L, tabCI$r_bar[2], tabCI$rmse[2]))
cat(sprintf("B-spline coefficients, $L = %d$ & %.3f & %.2f \\\\\n", L_ALT, tabCI$r_bar[3], tabCI$rmse[3]))
cat("\\bottomrule\n\\end{tabular}\n")
sink()

# --- Chosen model ---------------------------------------------------------------
f <- relabel(get_model(K_CHOSEN))
K <- K_CHOSEN; s <- f$class
cat("\n==== Chosen model: K =", K, "(states numbered in order of first appearance) ====\n")
cat("\nInitial probabilities:\n"); print(round(f$prior, 3))
cat("\nTransition matrix (rounded by the package to 3 decimals):\n"); print(f$PI)
cat("\nShare of positions in each state (%):\n"); print(round(100 * table(factor(s, 1:K)) / length(s), 1))
for (k in 1:K) {
  cat("\n-- State", k, "--\nMean matrix (rows hip, knee, foot; columns FE, AA, IE):\n")
  print(round(f$M[, , k], 2))
  cat("Correlations between joints (from Sigma_k):\n"); print(round(cov2cor(f$U[, , k]), 2))
  cat("Correlations between components (from Psi_k):\n"); print(round(cov2cor(f$V[, , k]), 2))
}
cat("\nPositions occupied by each state (participants x positions):\n")
print(table(state = s, position = col(s)))
cat("\nMost frequent decoded sequences, by clinical group:\n")
seqs <- apply(s, 1, paste, collapse = "")
for (g in 1:3) { cat(grp_name[g], "\n"); print(head(sort(table(seqs[group == g]), decreasing = TRUE), 5)) }
cat("\nLandmark recovery by clinical group (%):\n")
print(round(sapply(1:3, function(g) 100 * recovery(list(class = s[group == g, , drop = FALSE]))[1:2]), 1))

# descriptive summaries by clinical group (used in the text)
G <- factor(group, 1:3, grp_name)
# decoded states saved for 10_fig_hmm_body.R
saveRDS(list(states = s, group = group, centre = centre, M = f$M),
        file.path(OUT_DIR, "hmm_states.rds"))
cat("\nShare of positions in each state, by group (%):\n")
print(round(100 * prop.table(table(group = rep(G, L), state = as.vector(s)), 1), 1))
cat("\nState at the first position, by group:\n"); print(table(group = G, first = s[, 1]))
cat("\nState at the last position, by group:\n");  print(table(group = G, last = s[, L]))
cat("\nState at position 11 (just after touch-down), by group:\n"); print(table(group = G, pos11 = s[, 11]))
first_after <- function(x, from) { j <- which(diff(x) != 0 & seq_len(L - 1) >= from)[1]
  if (is.na(j)) NA else (centre[j] + centre[j + 1]) / 2 }
entry <- sapply(1:n, function(i) if (s[i, 1] == 2) NA else first_after(s[i, ], 1))
leave <- sapply(1:n, function(i) first_after(s[i, ], 11))
cat("\nInstant of the first change of state (participants starting in state 1), median by group:\n")
print(tapply(entry, G, median, na.rm = TRUE))
cat("Instant of the first change after position 11, median by group:\n"); print(tapply(leave, G, median, na.rm = TRUE))
cat("Participants with no change after position 11, by group (%):\n"); print(round(100 * tapply(is.na(leave), G, mean), 1))
pk <- apply(i.f0.knee[TD:T_, , 1], 2, which.max) + TD - 1      # peak knee FE after touch-down
cat("Instant of peak knee flexion after touch-down: median", median(pk), "| IQR",
    quantile(pk, c(0.25, 0.75)), "| % between 105 and 117:", round(100 * mean(pk >= 105 & pk <= 117), 1), "\n")
cat("Median instant of the peak, by group:\n"); print(tapply(pk, G, median))
cat("Mean knee FE at instants 117, 128, 148:", round(rowMeans(i.f0.knee[c(117, 128, 148), , 1]), 1), "\n")
cat("State at position 12 of the participants in state 2 at position 11, by group:\n")
print(table(group = G[s[, 11] == 2], pos12 = factor(s[s[, 11] == 2, 12], 1:K)))
cat("Changes of state per participant, mean by group:\n")
print(round(tapply(sapply(1:n, function(i) sum(diff(s[i, ]) != 0)), G, mean), 2))

# table of the group summaries (tab_hmm_groups.tex): one column per clinical group
occ  <- 100 * prop.table(table(rep(G, L), factor(as.vector(s), 1:K)), 1)
rec  <- sapply(1:3, function(g) 100 * recovery(list(class = s[group == g, , drop = FALSE]))[1:2])
nchg <- tapply(sapply(1:n, function(i) sum(diff(s[i, ]) != 0)), G, mean)
cnt  <- function(pos, k) as.vector(table(G, factor(s[, pos], 1:K))[, k])
row  <- function(lab, v, fmt) cat(lab, "&", paste(sprintf(fmt, v), collapse = " & "), "\\\\\n")
sink(file.path(OUT_DIR, "tab_hmm_groups.tex"))
cat("\\begin{tabular}{lrrr}\n\\toprule\n& ACLR & ACLPT & CTRL \\\\\n\\midrule\n")
row("Participants", as.vector(table(G)), "%d")
for (k in 1:K) row(sprintf("Positions in state %d (\\%%)", k), occ[, k], "%.1f")
row("Take-off recovered (\\%)", rec[1, ], "%.1f")
row("Touch-down recovered (\\%)", rec[2, ], "%.1f")
for (k in 1:K) row(sprintf("Ending in state %d", k), cnt(L, k), "%d")
row("Changes of state, mean", nchg, "%.2f")
cat("\\bottomrule\n\\end{tabular}\n")
sink()

sink(file.path(OUT_DIR, "tab_hmm_params.tex"))
cat(sprintf("\\begin{tabular}{l%s}\n\\toprule\n", paste(rep("r", K + 1), collapse = "")))
cat("State $k$ & $\\hat{\\pi}_k$ &", paste(sprintf("$\\hat{\\gamma}_{k%d}$", 1:K), collapse = " & "), "\\\\\n\\midrule\n")
for (k in 1:K) cat(sprintf("%d & %.3f & %s \\\\\n", k, f$prior[k], paste(sprintf("%.3f", f$PI[k, ]), collapse = " & ")))
cat("\\bottomrule\n\\end{tabular}\n")
sink()

# --- Figure helpers ---------------------------------------------------------------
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

legend_below2 <- function(row1, row2) {             # two boxed legends, one under the other
  line_in <- par("mai")[1] / par("mar")[1]
  y_axis  <- grconvertY(par("usr")[3], "user", "inches")
  y_ndc   <- grconvertY(y_axis - LEG_LINES * line_in, "inches", "ndc")
  par(fig = c(0, 1, 0, 1), mar = c(0, 0, 0, 0), oma = c(0, 0, 0, 0), new = TRUE)
  plot(NA, xlim = c(0, 1), ylim = c(0, 1), xaxs = "i", yaxs = "i", axes = FALSE, ann = FALSE)
  y1 <- grconvertY(y_ndc, "ndc", "user")
  l1 <- do.call(legend, c(list(x = 0.5, y = y1, xjust = 0.5, yjust = 1, cex = 0.85, bty = "o",
                               box.col = "grey50", box.lwd = 0.8, bg = "white", xpd = NA), row1))
  do.call(legend, c(list(x = 0.5, y = l1$rect$top - l1$rect$h - 0.01, xjust = 0.5, yjust = 1,
                         cex = 0.85, bty = "o", box.col = "grey50", box.lwd = 0.8, bg = "white",
                         seg.len = 2.2, xpd = NA), row2))
}

# --- Figure: mean matrices ----------------------------------------------------------
pdf(file.path(OUT_DIR, "fig_hmm_means.pdf"), width = 6.5, height = 3.9)
par(mfrow = c(1, 3), mar = c(8.2, 4.2, 1.8, 0.6), las = 1, mgp = c(2.6, 0.7, 0), cex.axis = 0.85)
for (c in 1:3) {
  y <- f$M[, c, ]; yl <- range(f$M[, c, ]); yl <- yl + c(-0.08, 0.08) * diff(yl)
  plot(NA, xlim = c(0.7, 3.3), ylim = yl, xaxt = "n", bty = "l",
       xlab = "", ylab = if (c == 1) "Mean coefficient (degrees)" else "")
  axis(1, at = 1:3, labels = jnt_name)
  abline(h = 0, col = "grey85")
  mtext(cmp_name[c], side = 3, line = 0.4, cex = 0.72)
  for (k in 1:K) lines(1:3, y[, k], type = "o", pch = 16, lwd = 1.8, col = st_col[k])
}
par(xpd = NA)
legend_below(legend = paste("State", 1:K), col = st_col[1:K], lty = 1, pch = 16, lwd = 1.8,
             pt.cex = 1.2, ncol = K, text.width = 0.12, x.intersp = 1)
dev.off()

# --- Figure: decoded sequences by clinical group -----------------------------------
ord  <- unlist(lapply(1:3, function(g) { idx <- which(group == g); idx[order(seqs[idx])] }))
edge <- c(1, cand, T_)                                   # cell edges on the time axis
pdf(file.path(OUT_DIR, "fig_hmm_sequences.pdf"), width = 6.5, height = 6.2)
par(mar = c(8.7, 5.4, 1.2, 1), las = 1, mgp = c(2.6, 0.7, 0), cex.axis = 0.85)
plot(NA, xlim = c(1, T_), ylim = c(0, n), xaxs = "i", yaxs = "i", axes = FALSE,
     xlab = "Normalised time instant", ylab = "")
# participants from the top: ACLR, ACLPT, CTRL
for (r in seq_along(ord)) rect(edge[-(L + 1)], n - r, edge[-1], n - r + 1,
                               col = st_col[s[ord[r], ]], border = NA)
nb <- cumsum(table(factor(group, 1:3)))
abline(h = n - nb[1:2], col = "white", lwd = 2.5)
abline(v = c(TO, TD_LINE), lty = 5, lwd = 1.2, col = "black")
axis(1); box()
mids <- n - (c(0, nb[1:2]) + table(factor(group, 1:3)) / 2)
text(-3, mids, grp_name, adj = 1, xpd = NA, cex = 0.85)    # group names only
par(xpd = NA)
legend_below(legend = c(paste("State", 1:K), "Take-off and touch-down"),
             fill = c(st_col[1:K], NA), border = NA, col = c(rep(NA, K), "black"),
             lty = c(rep(NA, K), 5), lwd = c(rep(NA, K), 1.2), ncol = 2)
dev.off()

# --- Figure: where the states change, by clinical group -----------------------------
prop <- sapply(1:3, function(g) sapply(cand, function(x)
  mean(sapply(which(group == g), function(i) x %in% sw_pos(s[i, ])))))
pdf(file.path(OUT_DIR, "fig_hmm_changes.pdf"), width = 6.5, height = 4.46)
par(mar = c(8.7, 4.6, 1.2, 1), las = 1, mgp = c(3, 0.7, 0), cex.axis = 0.85)
plot(NA, xlim = c(1, T_), ylim = c(0, 100), xaxs = "i", yaxs = "i", bty = "l",
     xlab = "Normalised time instant", ylab = "Participants with a change of state (%)")
abline(v = c(TO, TD_LINE), lty = 5, lwd = 1.2, col = "black")
w <- 1.8
for (g in 1:3) rect(cand + (g - 2) * w - w / 2, 0, cand + (g - 2) * w + w / 2, 100 * prop[, g],
                    col = grp_col[g], border = NA)
par(xpd = NA)
legend_below(legend = c(grp_name, "Take-off and touch-down"),
             fill = c(grp_col, NA), border = NA, col = c(NA, NA, NA, "black"),
             lty = c(NA, NA, NA, 5), lwd = c(NA, NA, NA, 1.2), ncol = 2)
dev.off()

cat("\nFiles written to:", OUT_DIR, "\n")
