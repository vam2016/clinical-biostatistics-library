## Chapter 20 -- Multiple hypotheses: primary and secondary endpoints
## Group Sequential and Adaptive Methods for Clinical Trials (2nd ed.)
## Base R + mvtnorm. Run: Rscript code/chapter-20.R
##
## All numbers printed below are from this run.  The script also writes
## data/ch20-*.csv and assets/ch20-data.js used by the interactive figures.

suppressPackageStartupMessages(library(mvtnorm))
set.seed(20261105)

## ------------------------------------------------------------------
## 0. Small helpers
## ------------------------------------------------------------------
simes_p <- function(p) {
  p <- sort(p)
  min(length(p) * p / seq_along(p))
}

adj_bonf <- function(p) pmin(1, length(p) * p)

adj_holm <- function(p) {
  o <- order(p); ps <- p[o]; m <- length(p)
  a <- cummax((m - seq_along(ps) + 1) * ps)
  out <- numeric(m); out[o] <- pmin(1, a); out
}

## Closed testing with Simes intersection tests, p <= 8 (enumerate subsets)
adj_simes_ctp <- function(p) {
  m <- length(p); out <- numeric(m)
  for (j in seq_len(m)) {
    worst <- 0
    for (mask in 1:(2^m - 1)) {
      J <- which(bitwAnd(mask, 2^(0:(m - 1))) > 0)
      if (!(j %in% J)) next
      worst <- max(worst, simes_p(p[J]))
    }
    out[j] <- min(1, worst)
  }
  out
}

adj_hochberg <- function(p) {
  o <- order(p); ps <- p[o]; m <- length(p)
  a <- rev(cummin(rev((m - seq_along(ps) + 1) * ps)))
  out <- numeric(m); out[o] <- pmin(1, a); out
}

adj_bh <- function(p) {
  o <- order(p); ps <- p[o]; m <- length(p)
  a <- rev(cummin(rev(m * ps / seq_along(ps))))  # m P_(j)/j
  out <- numeric(m); out[o] <- pmin(1, a); out
}

## ------------------------------------------------------------------
## 1. Simes CTP: Table 20.1 and adjusted P-values, Table 20.2
## ------------------------------------------------------------------
cat("== Table 20.1: Simes CTP for p = 4 ==\n")
P4 <- c(0.012, 0.020, 0.030, 0.080)
subsets <- list(H1 = 1, H2 = 2, H3 = 3, H4 = 4,
                H14 = c(1, 4), H24 = c(2, 4), H34 = c(3, 4),
                H134 = c(1, 3, 4), H234 = c(2, 3, 4),
                H1234 = 1:4)
for (nm in names(subsets)) {
  J <- subsets[[nm]]
  cat(sprintf("%-6s  Simes P = %.3f\n", nm, simes_p(P4[J])))
}
cat("\nAdjusted P-values (Bonferroni / Holm / CTP-Simes / Hochberg / BH):\n")
adj <- data.frame(P = P4,
                  Bonf = adj_bonf(P4), Holm = adj_holm(P4),
                  CTP = adj_simes_ctp(P4), Hoch = adj_hochberg(P4),
                  BH = adj_bh(P4))
print(adj, digits = 3, row.names = FALSE)
cat("Rejections at alpha = 0.05:\n")
for (nm in c("Bonf", "Holm", "CTP", "Hoch", "BH"))
  cat(sprintf("  %-5s: %s\n", nm, paste(which(adj[[nm]] <= 0.05), collapse = ", ")))

## ------------------------------------------------------------------
## 2. FWER vs FDR: Table 20.3 (p = 5)
## ------------------------------------------------------------------
cat("\n== Table 20.3: p = 5, alpha = d = 0.05 ==\n")
P5 <- c(0.011, 0.012, 0.036, 0.039, 0.410)
p5 <- sort(P5); m <- length(p5); alpha <- 0.05; d <- 0.05
crit_bonf <- rep(alpha / m, m)
crit_hoch <- alpha / (m - seq_len(m) + 1)
crit_bh <- d * seq_len(m) / m
tab3 <- data.frame(j = seq_len(m), P = p5, Bonf = crit_bonf,
                   Hoch = crit_hoch, BH = crit_bh)
print(tab3, digits = 3, row.names = FALSE)
jH <- max(c(0, which(p5 <= crit_hoch)))
jB <- max(c(0, which(p5 <= crit_bh)))
cat(sprintf("Hochberg rejects H(1)..H(%d); BH rejects H(1)..H(%d); Bonferroni rejects none.\n",
            jH, jB))

## ------------------------------------------------------------------
## 3. Power-family constants for K = 5: Table 20.5
## ------------------------------------------------------------------
canon_corr <- function(K) outer(1:K, 1:K, function(a, b) sqrt(pmin(a, b) / pmax(a, b)))

c1_const <- function(K, alpha, Delta) {
  R <- canon_corr(K); k <- 1:K
  bfun <- function(C) C * (k / K)^(Delta - 0.5)
  tail1 <- function(C) {
    b <- bfun(C)
    1 - pmvnorm(upper = b, mean = rep(0, K), corr = R,
                algorithm = GenzBretz(abseps = 1e-10, maxpts = 2e6))[1]
  }
  uniroot(function(C) tail1(C) - alpha, c(0.01, 8), tol = 1e-7)$root
}

cat("\n== Table 20.5: C1'(5, gamma, Delta) ==\n")
a <- 0.025
tab5 <- data.frame(gamma = paste0("alpha/", 1:5),
                   Pocock = sapply(1:5, function(j) c1_const(5, a / j, 0.5)),
                   OBF = sapply(1:5, function(j) c1_const(5, a / j, 0)))
print(tab5, digits = 4, row.names = FALSE)

## Check the two Pocock entries quoted inconsistently in the book:
cat(sprintf("check C1'(5, alpha/4, 0.5) = %.4f (Table 20.5 prints 2.913, Table 20.6 prints 2.931)\n",
            c1_const(5, a / 4, 0.5)))
cat(sprintf("check C1'(5, alpha/2, 0.5) = %.4f (Table 20.6 prints 2.675, text prints 2.657)\n",
            c1_const(5, a / 2, 0.5)))

## ------------------------------------------------------------------
## 4. Table 20.4: K = 5 ordered endpoints
## ------------------------------------------------------------------
K <- 5; alpha <- 0.025
C1 <- c1_const(K, alpha, 0); C2 <- 1.029; Imax <- 9.42
tfrac <- (1:K) / K
b1 <- C1 / sqrt(tfrac)
a1 <- sqrt(tfrac * Imax) - C2 / sqrt(tfrac)
cat("\n== Table 20.4: boundaries for the primary endpoint ==\n")
print(data.frame(k = 1:K, a = a1, b = b1), digits = 4, row.names = FALSE)

## ------------------------------------------------------------------
## 5. Group sequential Holm: Tables 20.6 and 20.7
## ------------------------------------------------------------------
Zobs <- matrix(c(1.11, 2.22, 1.67, 1.82,
                 1.28, 2.22, 1.91, 2.94,
                 1.34, 2.92, 2.22, 3.37,
                 0.91, 2.86, 2.77, 3.24), nrow = 4, byrow = TRUE)
colnames(Zobs) <- paste0("Z", 1:4)

gs_holm <- function(Z, bfun, alpha = 0.025) {
  K <- nrow(Z); p <- ncol(Z)
  remaining <- 1:p; rejected <- integer(0); log <- list()
  for (k in 1:K) {
    repeat {
      if (!length(remaining)) break
      m <- length(remaining)
      j <- remaining[which.max(Z[k, remaining])]
      crit <- bfun(alpha / m, k)
      if (Z[k, j] >= crit) {
        rejected <- c(rejected, j)
        log[[length(log) + 1]] <- data.frame(k = k, j = j, m = m,
                                             Z = Z[k, j], crit = crit)
        remaining <- setdiff(remaining, j)
      } else break
    }
  }
  list(rejected = sort(unique(rejected)), log = do.call(rbind, log))
}

cat("\n== Table 20.6: Pocock-type group sequential Holm ==\n")
bPoc <- function(g, k) c1_const(K, g, 0.5)
r6 <- gs_holm(Zobs, bPoc)
print(r6$log, digits = 3, row.names = FALSE)
cat("rejected:", paste0("H", r6$rejected), "\n")

cat("\n== Table 20.7: O'Brien-Fleming-type group sequential Holm ==\n")
bOBF <- function(g, k) c1_const(K, g, 0) * sqrt(K / k)
r7 <- gs_holm(Zobs, bOBF)
print(r7$log, digits = 3, row.names = FALSE)
cat("rejected:", paste0("H", r7$rejected), "\n")

## Modified value Z24 = 2.35 (Pocock type)
Zmod <- Zobs; Zmod[4, 2] <- 2.35
r6m <- gs_holm(Zmod, bPoc)
cat("Pocock, Z24 changed to 2.35 -> rejected:",
    paste0("H", r6m$rejected), "\n")

## ------------------------------------------------------------------
## 6. Table 20.8: sequential P-values and a Simes CTP
## ------------------------------------------------------------------
seq_p <- function(z, i, K) {
  R <- canon_corr(K)
  b <- z * sqrt(i / K) * sqrt(K / (1:K))   # boundary with C = z sqrt(i/K)
  1 - pmvnorm(upper = b, mean = rep(0, K), corr = R,
              algorithm = GenzBretz(abseps = 1e-10, maxpts = 2e6))[1]
}

Z8 <- matrix(c(1.01, 0.65, 1.82,
               1.55, 0.44, 3.45,
               2.83, 1.37, 3.53,
               2.65, 1.02, 3.20), nrow = 4, byrow = TRUE)
P8 <- matrix(NA, 4, 3)
for (k in 1:4) for (j in 1:3)
  P8[k, j] <- min(sapply(1:k, function(i) seq_p(Z8[i, j], i, 5)))

cat("\n== Table 20.8: sequential P-values ==\n")
print(round(P8, 3), row.names = FALSE)

cat("\nSimes intersection P-values (from rounded sequential P-values):\n")
for (k in 1:4) {
  p <- round(P8[k, ], 3)
  vals <- c(H12 = simes_p(p[1:2]), H13 = simes_p(p[c(1, 3)]),
            H23 = simes_p(p[2:3]), H123 = simes_p(p))
  cat(sprintf("k=%d: %s\n", k,
              paste(names(vals), sprintf("%.3f", vals), sep = "=", collapse = "  ")))
}
cat("CTP decisions:\n")
for (j in 1:3) {
  rej <- integer(0)
  for (k in 1:4) {
    p <- round(P8[k, ], 3)
    ok <- TRUE
    for (mask in 1:(2^3 - 1)) {
      J <- which(bitwAnd(mask, 2^(0:2)) > 0)
      if (j %in% J && simes_p(p[J]) > alpha) ok <- FALSE
    }
    if (ok) rej <- c(rej, k)
  }
  cat(sprintf("  H%d first rejected at analysis %s\n", j,
              if (length(rej)) min(rej) else "none"))
}

## ------------------------------------------------------------------
## 7. Secondary endpoint after a group sequential primary test
## ------------------------------------------------------------------
K4 <- 4; t4 <- (1:K4) / K4
alpha4 <- 0.025
mk_bounds <- function(rho) {
  spend <- alpha4 * t4^rho
  b <- numeric(K4)
  for (k in 1:K4) {
    if (k == 1) b[1] <- qnorm(1 - spend[1]) else {
      f <- function(x) spend[k] -
        (1 - pmvnorm(upper = c(b[1:(k - 1)], x), mean = rep(0, k),
                     corr = canon_corr(k),
                     algorithm = GenzBretz(abseps = 1e-10, maxpts = 2e6))[1])
      b[k] <- uniroot(f, c(1, 6))$root
    }
  }
  b
}
b_rho1 <- mk_bounds(1); b_rho2 <- mk_bounds(2); b_primary <- mk_bounds(2)
Imax4 <- 1.117 * (qnorm(0.975) + qnorm(0.8))^2
cat(sprintf("\n4-analysis design: I_max = %.3f, primary rho=2 boundaries: %s\n",
            Imax4, paste(sprintf("%.3f", b_primary), collapse = " ")))
cat("secondary rho=1 boundaries:", paste(sprintf("%.3f", b_rho1), collapse = " "), "\n")
cat("secondary rho=2 boundaries:", paste(sprintf("%.3f", b_rho2), collapse = " "), "\n")

## Joint distribution of (Z11,...,Z1k,Z2k)
joint_mat <- function(k, rho) {
  S <- matrix(1, k + 1, k + 1)
  for (i in 1:k) for (j in 1:k) S[i, j] <- sqrt(min(i, j) / max(i, j))
  for (i in 1:k) S[i, k + 1] <- S[k + 1, i] <- rho * sqrt(i / k)
  S
}

prob_reject_secondary <- function(theta1, theta2, rho, bsec) {
  s <- 0
  for (k in 1:K4) {
    m <- c(theta1 * sqrt(t4[1:k] * Imax4), theta2 * sqrt(t4[k] * Imax4))
    S <- joint_mat(k, rho)
    lo <- rep(-Inf, k + 1); hi <- rep(Inf, k + 1)
    if (k > 1) hi[1:(k - 1)] <- b_primary[1:(k - 1)]
    lo[k] <- b_primary[k]; lo[k + 1] <- bsec[k]
    s <- s + pmvnorm(lower = lo, upper = hi, mean = m, corr = S,
                     algorithm = GenzBretz(abseps = 1e-8, maxpts = 2e6))[1]
  }
  s
}

## Figure 20.11: naive fixed-sample test of H2 at level alpha
th1 <- seq(0, 3, by = 0.125)
naive <- sapply(c(0, 0.2, 0.4, 0.6, 0.8), function(r)
  sapply(th1, function(x) prob_reject_secondary(x, 0, r, rep(qnorm(0.975), K4))))
cat("\nNaive Type I error: maxima\n")
for (i in 1:5) cat(sprintf("  Corr=%.1f: max %.4f at theta1=%.3f\n",
                           c(0, .2, .4, .6, .8)[i], max(naive[, i]),
                           th1[which.max(naive[, i])]))

## Figure 20.12: correct GST for H2
correct1 <- sapply(th1, function(x) prob_reject_secondary(x, 0, 0.8, b_rho1))
correct2 <- sapply(th1, function(x) prob_reject_secondary(x, 0, 0.8, b_rho2))
cat(sprintf("Correct GST max Type I: rho=1 %.4f; rho=2 %.4f\n",
            max(correct1), max(correct2)))

## Figure 20.13: power curves, correlation 0.4
th2 <- seq(0, 2.5, by = 0.1)
th1pow <- c(0.5, 1, 1.5, 2)
pow1 <- sapply(th1pow, function(t1)
  sapply(th2, function(x) prob_reject_secondary(t1, x, 0.4, b_rho1)))
pow2 <- sapply(th1pow, function(t1)
  sapply(th2, function(x) prob_reject_secondary(t1, x, 0.4, b_rho2)))
cat("Power at theta2 = 1:\n")
cat("  rho=1:", sprintf("%.3f", pow1[th2 == 1, ]), "\n")
cat("  rho=2:", sprintf("%.3f", pow2[th2 == 1, ]), "\n")

## Simulation check of the naive Type I error at theta1=0.5, Corr=0.8
B <- 200000
S8 <- matrix(1, 8, 8)
for (i in 1:4) for (j in 1:4) {
  S8[i, j] <- sqrt(min(i, j) / max(i, j)); S8[4 + i, 4 + j] <- S8[i, j]
  S8[i, 4 + j] <- S8[4 + j, i] <- 0.8 * sqrt(min(i, j) / max(i, j))
}
L <- chol(S8)
mu8 <- c(0.5 * sqrt(t4 * Imax4), rep(0, 4))
sim <- matrix(rnorm(B * 8), B, 8) %*% L + matrix(mu8, B, 8, byrow = TRUE)
z1 <- sim[, 1:4]; z2 <- sim[, 5:8]
cross <- z1 >= matrix(b_primary, B, 4, byrow = TRUE)
ok <- rowSums(cross) > 0
first <- max.col(cross, ties.method = "first")
naive_sim <- sum(ok & z2[cbind(seq_len(B), first)] >= qnorm(0.975))
cat(sprintf("\nSimulation check (B=%d): naive Type I = %.4f (exact %.4f)\n",
            B, naive_sim / B, naive[th1 == 0.5, 5]))

## ------------------------------------------------------------------
## 8. Export data for the interactive figures
## ------------------------------------------------------------------
dir.create("data", showWarnings = FALSE)
dir.create("assets", showWarnings = FALSE)
write.csv(data.frame(theta1 = th1, naive), "data/ch20-naive.csv", row.names = FALSE)
write.csv(data.frame(theta1 = th1, rho1 = correct1, rho2 = correct2),
          "data/ch20-correct.csv", row.names = FALSE)
write.csv(data.frame(theta2 = th2, pow1, pow2), "data/ch20-power.csv", row.names = FALSE)

js <- c(
  "/* Generated by code/chapter-20.R -- do not edit by hand. */",
  "window.CH20 = {",
  paste0("  theta1: [", paste(sprintf("%.3f", th1), collapse = ", "), "],"),
  paste0("  naive: [",
         paste(apply(naive, 2, function(v) paste0("[", paste(sprintf("%.5f", v), collapse = ", "), "]")),
               collapse = ",\n    "), "],"),
  paste0("  correct: { rho1: [", paste(sprintf("%.5f", correct1), collapse = ", "),
         "], rho2: [", paste(sprintf("%.5f", correct2), collapse = ", "), "] },"),
  paste0("  theta2: [", paste(sprintf("%.2f", th2), collapse = ", "), "],"),
  paste0("  power: { rho1: [",
         paste(apply(pow1, 2, function(v) paste0("[", paste(sprintf("%.4f", v), collapse = ", "), "]")),
               collapse = ",\n    "), "],"),
  paste0("    rho2: [",
         paste(apply(pow2, 2, function(v) paste0("[", paste(sprintf("%.4f", v), collapse = ", "), "]")),
               collapse = ",\n    "), "] },"),
  "  theta1pow: [0.5, 1, 1.5, 2]",
  "};"
)
writeLines(js, "assets/ch20-data.js")
cat("\nWrote data/ch20-*.csv and assets/ch20-data.js\n")
