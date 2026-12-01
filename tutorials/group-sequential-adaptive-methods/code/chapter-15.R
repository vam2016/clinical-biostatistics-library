# Chapter 15: General group sequential distribution theory
# R 4.6.0. Base R only; no packages required.
# Actual run recorded in README / progress notes.
#
# Contents:
#   1. Table 15.1 spot checks by simulation (exact t boundaries)
#   2. Example K=5, m=3: critical values and exact vs approximate Type I
#   3. t-based repeated confidence intervals
#   4. Theorem 15.1 covariance identity (numerical linear algebra)
#   5. Theorem 15.3 / Section 15.6: sequential logistic Z statistics

# ---------------------------------------------------------------------------
# Simulation of the exact one-sample group sequential t-test
# ---------------------------------------------------------------------------
# dvec is on the Z scale.  At stage k we reject if
#   |T_k| >= qt(pnorm(d_k), df = m*k - 1).
# For m = 1 there is no analysis at stage 1 (s_1^2 undefined); the data from
# that stage are still accumulated, but no boundary is applied.

sim_t_type1 <- function(K, m, dvec, nrep = 1e6, mu = 0, sigma = 1) {
  xbar <- numeric(nrep); ss <- numeric(nrep); n <- 0
  alive <- rep(TRUE, nrep); rej <- rep(FALSE, nrep)
  for (k in seq_len(K)) {
    new <- matrix(rnorm(nrep * m, mean = mu, sd = sigma), nrow = nrep, ncol = m)
    gmean <- rowMeans(new)
    gss <- rowSums((new - gmean)^2)
    oldbar <- xbar; nold <- n; n <- n + m
    if (nold > 0) {
      ss <- ss + gss + m * nold / n * (gmean - oldbar)^2
      xbar <- (nold * oldbar + m * gmean) / n
    } else {
      ss <- gss; xbar <- gmean
    }
    if (m == 1 && k == 1) next
    df <- n - 1
    tcrit <- qt(pnorm(dvec[k]), df = df)
    Tk <- (xbar - 0) * sqrt(n) / sqrt(ss / df)
    hit <- alive & (abs(Tk) >= tcrit)
    rej[hit] <- TRUE; alive[hit] <- FALSE
  }
  mean(rej)
}

# ---------------------------------------------------------------------------
# 1. Table 15.1 spot checks
# ---------------------------------------------------------------------------
cat("== 1. Table 15.1 spot checks: simulated Type I error ==\n")
chk <- function(K, m, zp, zb, nrep = 1e6) {
  c(Pocock = sim_t_type1(K, m, rep(zp, K), nrep = nrep),
    OBF    = sim_t_type1(K, m, zb * sqrt(K / (1:K)), nrep = nrep))
}
tab <- rbind(
  "K=2,m=1"  = chk(2, 1, 1.960, 1.960, 2e6),
  "K=3,m=3"  = chk(3, 3, 2.329, 2.027),
  "K=5,m=2"  = chk(5, 2, 2.472, 2.075),
  "K=5,m=3"  = chk(5, 3, 2.457, 2.065, 2e6),
  "K=5,m=10" = chk(5, 10, 2.428, 2.048),
  "K=10,m=3" = chk(10, 3, 2.598, 2.108)
)
print(round(tab, 4))
cat("Nominal alpha = 0.05; Monte Carlo SE at 1e6 reps is about 0.0002.\n\n")

# ---------------------------------------------------------------------------
# 2. Example: K=5, m=3
# ---------------------------------------------------------------------------
cat("== 2. Example K=5, m=3, alpha=0.05 ==\n")
K <- 5; m <- 3
d_exact <- 2.457; d_approx <- 2.413
df <- m * (1:K) - 1
crit_exact  <- qt(pnorm(d_exact),  df = df)
crit_approx <- qt(pnorm(d_approx), df = df)
cat("Exact Pocock d =", d_exact, "; t critical values:",
    paste(sprintf("%.2f", crit_exact), collapse = ", "), "\n")
cat("Approx Pocock d =", d_approx, "; t critical values:",
    paste(sprintf("%.2f", crit_approx), collapse = ", "), "\n")
cat("Exact one-sided tail 1-Phi(d):", sprintf("%.4f", 1 - pnorm(d_exact)),
    "; two-sided nominal:", sprintf("%.4f", 2 * (1 - pnorm(d_exact))), "\n")
cat("Approx one-sided tail 1-Phi(d):", sprintf("%.4f", 1 - pnorm(d_approx)),
    "; two-sided nominal:", sprintf("%.4f", 2 * (1 - pnorm(d_approx))), "\n")
cat("Simulated Type I, exact boundary: ",
    sprintf("%.4f", sim_t_type1(K, m, rep(d_exact, K), nrep = 2e6)), "\n")
cat("Simulated Type I, approximate boundary: ",
    sprintf("%.4f", sim_t_type1(K, m, rep(d_approx, K), nrep = 2e6)), "\n\n")

# ---------------------------------------------------------------------------
# 3. t-based repeated confidence intervals
# ---------------------------------------------------------------------------
cat("== 3. Repeated confidence intervals (K=5, m=3, d=2.457) ==\n")
xbar <- c(0.40, 0.45, 0.50, 0.52, 0.55)
s2   <- c(1.20, 1.10, 1.00, 1.00, 1.00)
n    <- m * (1:K)
rci  <- data.frame(
  k = 1:K,
  c_k = crit_exact,
  lower = xbar - crit_exact * sqrt(s2 / n),
  upper = xbar + crit_exact * sqrt(s2 / n)
)
print(round(rci, 3), row.names = FALSE)
cat("Naive fixed-sample 95% interval at final analysis: (",
    sprintf("%.3f", xbar[K] - qt(0.975, df[K]) * sqrt(s2[K] / n[K])), ", ",
    sprintf("%.3f", xbar[K] + qt(0.975, df[K]) * sqrt(s2[K] / n[K])), ")\n\n",
    sep = "")

# ---------------------------------------------------------------------------
# 4. Theorem 15.1 covariance identity
# ---------------------------------------------------------------------------
cat("== 4. Theorem 15.1: Cov(beta_hat(k1), beta_hat(k2)) = Var(beta_hat(k2)) ==\n")
nK <- 24; p <- 2; rho <- 0.6; sig2 <- 4
D <- cbind(1, seq_len(nK))
Sigma <- rho^abs(outer(seq_len(nK), seq_len(nK), "-"))
nk <- c(6, 12, 18, 24)
V <- lapply(nk, function(n) {
  Dk <- D[1:n, , drop = FALSE]; Sk <- Sigma[1:n, 1:n]
  solve(t(Dk) %*% solve(Sk) %*% Dk)
})
maxdiff <- 0
for (k1 in 1:3) for (k2 in (k1 + 1):4) {
  n1 <- nk[k1]; n2 <- nk[k2]
  D1 <- D[1:n1, , drop = FALSE]; D2 <- D[1:n2, , drop = FALSE]
  S1 <- Sigma[1:n1, 1:n1]; S2 <- Sigma[1:n2, 1:n2]
  S12 <- Sigma[1:n1, 1:n2]
  C <- V[[k1]] %*% t(D1) %*% solve(S1) %*% S12 %*%
       solve(S2) %*% D2 %*% V[[k2]] * sig2
  maxdiff <- max(maxdiff, max(abs(C - sig2 * V[[k2]])))
}
cat("max |Cov - Var(k2)| over all pairs:", format(maxdiff, scientific = TRUE), "\n")
cat("V_2 (k=2) entries:\n"); print(round(V[[2]], 4))
cat("\n")

# ---------------------------------------------------------------------------
# 5. Sequential logistic regression: finite-sample covariance structure
# ---------------------------------------------------------------------------
cat("== 5. Sequential logistic Z statistics (n_k = 100, 200, 400) ==\n")
set.seed(15)
nrep <- 2000; nk <- c(100, 200, 400)
Z <- matrix(NA_real_, nrep, 3)
for (r in 1:nrep) {
  x <- rbinom(max(nk), 1, 0.5)
  y <- rbinom(max(nk), 1, plogis(0 + 0 * x))   # beta1 = 0 under H0
  for (k in 1:3) {
    fit <- glm(y[1:nk[k]] ~ x[1:nk[k]], family = binomial)
    Z[r, k] <- summary(fit)$coefficients[2, 3]
  }
}
cat("means:", paste(sprintf("%.3f", colMeans(Z)), collapse = ", "), "\n")
cat("variances:", paste(sprintf("%.3f", apply(Z, 2, var)), collapse = ", "), "\n")
cat("correlations:\n"); print(round(cor(Z), 3))
cat("target Corr(Z_k1,Z_k2) = sqrt(n_k1/n_k2):",
    paste(sprintf("%.3f", sqrt(nk[1:2] / nk[2:3])), collapse = ", "), "\n")
