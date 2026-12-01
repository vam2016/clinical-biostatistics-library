## Chapter 18 -- Nuisance parameters: internal pilot studies,
## sample size re-estimation and information monitoring
## Group Sequential and Adaptive Methods for Clinical Trials (2nd ed.)
## Base R + mvtnorm. Run: Rscript code/chapter-18.R

suppressPackageStartupMessages(library(mvtnorm))

alpha <- 0.05; beta <- 0.1
za <- qnorm(1 - alpha / 2); zb <- qnorm(1 - beta)

## ------------------------------------------------------------------
## 1. Binary data: sample size formulae (18.3)--(18.6)
## ------------------------------------------------------------------
n_hw <- function(pA, d)
  (za + zb)^2 * (pA * (1 - pA) + (pA + d) * (1 - pA - d)) / d^2
n_gould <- function(pbar, d)
  (za + zb)^2 * 2 * pbar * (1 - pbar) / d^2
n_hw_ratio <- function(pA, rho)
  (za + zb)^2 * (pA * (1 - pA) + (pA / rho) * (1 - pA / rho)) /
    (pA - pA / rho)^2
n_gould_ratio <- function(pbar, rho)
  (za + zb)^2 * (1 - pbar) * (rho + 1)^2 / (2 * pbar * (rho - 1)^2)

cat("== Binary sample size formulae ==\n")
cat(sprintf("Herson-Wittes pA=.10, Delta=.30: n=%.4f -> %d (book 39)\n",
            n_hw(.10, .30), ceiling(n_hw(.10, .30))))
cat(sprintf("Gould pbar=.25, Delta=.30:       n=%.4f -> %d (book 44)\n",
            n_gould(.25, .30), ceiling(n_gould(.25, .30))))
cat(sprintf("Herson-Wittes pA=.75, rho=1.5:   n=%.4f -> %d (book power 74)\n",
            n_hw_ratio(.75, 1.5), ceiling(n_hw_ratio(.75, 1.5))))
cat(sprintf("Gould Type I pbar=.75, rho=1.5:  n=%.4f -> %d (book 44)\n",
            n_gould_ratio(.75, 1.5), ceiling(n_gould_ratio(.75, 1.5))))
cat(sprintf("Gould power pbar=.625, rho=1.5:  n=%.4f -> %d (book 79)\n",
            n_gould_ratio(.625, 1.5), ceiling(n_gould_ratio(.625, 1.5))))
cat(sprintf("Gould Type I pbar=.20, rho=0.5:  n=%.4f -> %d (book 190)\n",
            n_gould_ratio(.20, 0.5), ceiling(n_gould_ratio(.20, 0.5))))
cat(sprintf("Gould power pbar=.30, rho=0.5:   n=%.4f -> %d (book 111)\n",
            n_gould_ratio(.30, 0.5), ceiling(n_gould_ratio(.30, 0.5))))

## Internal pilot simulations for selected rows.
## pA/pB are the true response probabilities in the simulated population.
## The fixed sample size is always calculated at the alternative pB=pA+Delta.
sim_hw <- function(pA, pB, d, n0, nsim = 200000) {
  xa <- rbinom(nsim, n0, pA)
  phatA <- pmin(xa / n0, 1 - d)
  n1 <- pmax(n0, ceiling(n_hw(phatA, d)))
  xa2 <- rbinom(nsim, pmax(0, n1 - n0), pA)
  xb <- rbinom(nsim, n0, pB)
  xb2 <- rbinom(nsim, pmax(0, n1 - n0), pB)
  pa <- (xa + xa2) / n1; pb <- (xb + xb2) / n1
  ph <- pmin(pmax((xa + xa2 + xb + xb2) / (2 * n1), 1e-8), 1 - 1e-8)
  mean(abs(pa - pb) / sqrt(2 * ph * (1 - ph) / n1) >= za)
}
sim_gould <- function(pA, pB, d, n0, nsim = 200000) {
  xa <- rbinom(nsim, n0, pA); xb <- rbinom(nsim, n0, pB)
  pbar <- (xa + xb) / (2 * n0)
  pbar <- pmin(pmax(pbar, d / 2 + 1e-9), 1 - d / 2 - 1e-9)
  n1 <- pmax(n0, ceiling(n_gould(pbar, d)))
  xa2 <- rbinom(nsim, pmax(0, n1 - n0), pA)
  xb2 <- rbinom(nsim, pmax(0, n1 - n0), pB)
  pa <- (xa + xa2) / n1; pb <- (xb + xb2) / n1
  ph <- pmin(pmax((xa + xa2 + xb + xb2) / (2 * n1), 1e-8), 1 - 1e-8)
  mean(abs(pa - pb) / sqrt(2 * ph * (1 - ph) / n1) >= za)
}

cat("\n== Table 18.1 rows: Herson-Wittes (200,000 reps) ==\n")
cat("Delta pA n0  fixed |  Type I  power | book TypeI power\n")
tab181 <- list(c(.3,.1,10,39,.059,.897), c(.3,.1,20,39,.061,.919),
               c(.3,.2,20,48,.056,.898), c(.3,.4,30,53,.054,.859),
               c(.2,.1,30,79,.056,.921), c(.2,.3,60,121,.052,.898))
for (r in tab181) {
  d <- r[1]; p <- r[2]; n0 <- r[3]
  cat(sprintf("%.1f  %.1f %3d %4d |  %.3f  %.3f | %.3f %.3f\n",
              d, p, n0, r[4], sim_hw(p, p, d, n0), sim_hw(p, p + d, d, n0),
              r[5], r[6]))
}

cat("\n== Table 18.2 rows: Gould (200,000 reps) ==\n")
cat("Delta pA n0  fixed |  Type I  power | book TypeI power\n")
tab182 <- list(c(.3,.1,10,44,.057,.893), c(.3,.1,20,44,.056,.901),
               c(.3,.2,20,54,.051,.903), c(.3,.4,30,58,.050,.908),
               c(.2,.1,30,85,.057,.889), c(.2,.3,60,127,.051,.903))
for (r in tab182) {
  d <- r[1]; p <- r[2]; n0 <- r[3]
  cat(sprintf("%.1f  %.1f %3d %4d |  %.3f  %.3f | %.3f %.3f\n",
              d, p, n0, r[4], sim_gould(p, p, d, n0), sim_gould(p, p + d, d, n0),
              r[5], r[6]))
}

## ------------------------------------------------------------------
## 2. Normal data: N_f(sigma^2) from the noncentral t power (18.7)
## ------------------------------------------------------------------
pow_t <- function(n, s2, d = 1, alpha = 0.05) {
  df <- 2 * n - 2; tc <- qt(1 - alpha / 2, df)
  ncp <- d * sqrt(n / (2 * s2))
  1 - pt(tc, df, ncp) + pt(-tc, df, ncp)
}
Nf_exact <- function(s2) {
  n <- 2
  while (pow_t(n, s2) < 0.9) n <- n + 1
  n
}
cat("\n== N_f(sigma^2): (18.7) with alpha=.05, power=.9, delta=1 ==\n")
for (s2 in c(.3, .5, 1, 2, 4))
  cat(sprintf("sigma2=%.1f  Nf=%d\n", s2, Nf_exact(s2)))

## Fast lookup for N_f(s0^2) in the simulations.  N_f is a step function.
sg <- exp(seq(log(.05), log(20), length.out = 4000))
Ng <- sapply(sg, Nf_exact)
Nf_lookup <- function(s2) {
  i <- findInterval(s2, sg)
  Ng[pmin(pmax(i, 1), length(Ng))]
}

## Conditional simulation: draw s0^2, choose n1, then draw the future
## residual sum of squares; integrate the final normal tail exactly.
sim_normal <- function(s2, n0, method = c("naive", "stein", "dj"),
                       nsim = 200000, eps = 1/8, delta_true = 0) {
  method <- match.arg(method)
  df0 <- 2 * n0 - 2
  s0sq <- s2 * rchisq(nsim, df0) / df0
  if (method == "naive") {
    n1 <- pmax(n0, Nf_lookup(s0sq))
  } else {
    n1 <- pmax(n0, ceiling((qt(1 - alpha / 2, df0) + qt(1 - beta, df0))^2 *
                             2 * s0sq / 1^2))
  }
  if (method == "stein") {
    tc <- qt(1 - alpha / 2, df0)
    rej <- pnorm(delta_true * sqrt(n1 / (2 * s2)) - tc * sqrt(s0sq / s2)) +
      pnorm(-delta_true * sqrt(n1 / (2 * s2)) - tc * sqrt(s0sq / s2))
    return(mean(rej))
  }
  s1sq <- s0sq
  growth <- n1 > n0
  if (any(growth)) {
    fut <- s2 * rchisq(sum(growth), 2 * (n1[growth] - n0))
    s1sq[growth] <- (df0 * s0sq[growth] + fut) / (2 * n1[growth] - 2)
  }
  df1 <- if (method == "dj") 2 * n0 - 2 + 2 * eps * (n1 - n0) else 2 * n1 - 2
  tc <- qt(1 - alpha / 2, df1)
  rej <- pnorm(delta_true * sqrt(n1 / (2 * s2)) - tc * sqrt(s1sq / s2)) +
    pnorm(-delta_true * sqrt(n1 / (2 * s2)) - tc * sqrt(s1sq / s2))
  mean(rej)
}

cat("\n== Table 18.4 / 18.5 selected rows (200,000 reps) ==\n")
cat("sigma2 n0 Nf | naive TypeI power (book) | DJ TypeI power (book)\n")
norm_rows <- list(c(.3,2,8,.090,.829,.055,.861),
                  c(.3,5,8,.062,.931,.056,.933),
                  c(1,5,23,.060,.862,.052,.905),
                  c(4,20,86,.052,.890,.048,.895),
                  c(4,40,86,.051,.899,.050,.901))
for (r in norm_rows) {
  s2 <- r[1]; n0 <- r[2]
  cat(sprintf("%.1f %3d %2d | %.3f %.3f (%.3f %.3f) | %.3f %.3f (%.3f %.3f)\n",
              s2, n0, r[3],
              sim_normal(s2, n0, "naive", delta_true = 0),
              sim_normal(s2, n0, "naive", delta_true = 1),
              r[4], r[5],
              sim_normal(s2, n0, "dj", delta_true = 0),
              sim_normal(s2, n0, "dj", delta_true = 1),
              r[6], r[7]))
}

cat("\n== Stein (1945) check: sigma2=.3, n0=2 ==\n")
cat(sprintf("Type I %.4f, power %.4f (nominal .05/.90)\n",
            sim_normal(.3, 2, "stein", delta_true = 0),
            sim_normal(.3, 2, "stein", delta_true = 1)))

## ------------------------------------------------------------------
## 3. Blinded variance estimation and Type I error
## ------------------------------------------------------------------
cat("\n== Blinded pooled variance: E(s_p^2)=sigma2+n1*theta^2/(2(2n1-1)) ==\n")
set.seed(1810)
n1 <- 10; theta <- 1; sigma2 <- 1; nsim <- 200000
A <- rnorm(nsim, theta / 2, sqrt(sigma2)); B <- rnorm(nsim, -theta / 2, sqrt(sigma2))
sp2 <- (colSums((matrix(A, nsim, n1) - rowMeans(matrix(A, nsim, n1)))^2) +
          colSums((matrix(B, nsim, n1) - rowMeans(matrix(B, nsim, n1)))^2)) /
  (2 * n1 - 1)
## simpler direct check on one large sample
x <- c(rnorm(1e6, theta / 2, 1), rnorm(1e6, -theta / 2, 1))
cat(sprintf("n1=%d theta=%.1f: E[s_p^2] approx %.4f, formula %.4f\n",
            n1, theta, mean((x - mean(x))^2), sigma2 + n1 * theta^2 / (2 * (2 * n1 - 1))))

sim_blind <- function(n0, nsim = 50000, sigma2 = 1, rule = c("unblind", "blind")) {
  rule <- match.arg(rule); rej <- logical(nsim)
  for (s in 1:nsim) {
    A <- rnorm(n0, 0, sqrt(sigma2)); B <- rnorm(n0, 0, sqrt(sigma2))
    if (rule == "unblind") {
      s0sq <- ((n0 - 1) * var(A) + (n0 - 1) * var(B)) / (2 * n0 - 2)
    } else {
      x <- c(A, B); s0sq <- sum((x - mean(x))^2) / (2 * n0 - 1)
    }
    n1 <- max(n0, Nf_lookup(s0sq))
    if (n1 > n0) {
      A <- c(A, rnorm(n1 - n0, 0, sqrt(sigma2)))
      B <- c(B, rnorm(n1 - n0, 0, sqrt(sigma2)))
    }
    s1sq <- ((n1 - 1) * var(A) + (n1 - 1) * var(B)) / (2 * n1 - 2)
    rej[s] <- abs(mean(A) - mean(B)) / sqrt(2 * s1sq / n1) >= qt(.975, 2 * n1 - 2)
  }
  mean(rej)
}
cat("\n== Type I: unblinded s0^2 vs blinded s_p^2 (sigma2=1, Nf=23) ==\n")
set.seed(1811)
for (n0 in c(5, 10, 20))
  cat(sprintf("n0=%2d  unblinded %.3f  blinded %.3f\n", n0,
              sim_blind(n0, rule = "unblind"), sim_blind(n0, rule = "blind")))

## ------------------------------------------------------------------
## 4. Information monitoring: estimated information can decrease
## ------------------------------------------------------------------
cat("\n== Normal information paths: n_k/(2 s_k^2), true I_k=n_k/2 ==\n")
set.seed(1812)
nk <- c(10, 20, 30, 40, 50); nsim <- 100000
Ihat <- matrix(NA_real_, nsim, length(nk))
for (s in 1:nsim) for (k in seq_along(nk)) {
  x <- rnorm(2 * nk[k]); Ihat[s, k] <- nk[k] / (2 * var(x))
}
cat("mean Ihat:", sprintf("%.2f", colMeans(Ihat)), "\n")
cat("P(I_k < I_{k-1}):", sprintf("%.3f", sapply(2:5, function(k) mean(Ihat[, k] < Ihat[, k - 1]))),
    " any decrease:", sprintf("%.3f", mean(apply(Ihat, 1, function(x) any(diff(x) < 0)))), "\n")
