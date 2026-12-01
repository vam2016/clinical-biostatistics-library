# Chapter 13: Bayesian approaches
# R 4.6.0. Base R only; no packages required.
# Actual run recorded in README / progress notes.
#
# Contents:
#   1. Posterior updating and shrinkage (Section 13.1)
#   2. Figure 13.1: P(declare theta > 0) for the rule (13.5)
#   3. Table 13.1: Type I error of non-informative and handicap priors
#   4. Boundaries (13.6) and the Wang-Tsiatis comparison
#   5. Relative betting odds (RBO) and "sampling to a foregone conclusion"

# ---------------------------------------------------------------------------
# Numerical machinery
# ---------------------------------------------------------------------------
# Work on the Brownian-motion scale B(t) = Z_k sqrt(t_k), t_k = I_k / I_K.
# Under theta, B(t) has drift theta * sqrt(I_K) * t and independent increments.
# A Z-scale boundary c_k becomes c_k sqrt(t_k) on the B scale.

simpson <- function(y, x) {
  n <- length(x)
  if (n %% 2 == 0) { y <- y[-n]; x <- x[-n]; n <- n - 1 }
  h <- (x[n] - x[1]) / (n - 1)
  s <- y[1] + y[n]
  for (i in 2:(n - 1)) s <- s + (if (i %% 2 == 1) 4 else 2) * y[i]
  s * h / 3
}

# Probability of ever crossing the UPPER boundary before the LOWER one.
# lower/upper are Z-scale vectors of length K; t is the information fraction.
cross_upper <- function(lower, upper, t, drift = 0, n = 801) {
  K <- length(t)
  stopifnot(n %% 2 == 1)
  w <- ifelse(seq_len(n) %% 2 == 1, 2, 4)
  w[1] <- 1; w[n] <- 1

  lo <- lower[1] * sqrt(t[1]); hi <- upper[1] * sqrt(t[1])
  x  <- seq(lo, hi, length.out = n)
  dens <- dnorm(x, mean = drift * t[1], sd = sqrt(t[1]))
  ans <- 1 - pnorm(hi, mean = drift * t[1], sd = sqrt(t[1]))
  if (K == 1) return(ans)

  for (k in 2:K) {
    dt <- t[k] - t[k - 1]
    lo_k <- lower[k] * sqrt(t[k]); hi_k <- upper[k] * sqrt(t[k])

    # flux crossing the upper boundary at stage k, from the surviving density
    wk <- w * (x[n] - x[1]) / (n - 1) / 3
    ans <- ans + sum(wk * dens * (1 - pnorm(hi_k - x - drift * dt, sd = sqrt(dt))))

    # propagate the density that stays strictly between the boundaries
    xn <- seq(lo_k, hi_k, length.out = n)
    nd <- numeric(n)
    cst <- 1 / sqrt(2 * pi * dt)
    for (j in seq_len(n)) {
      d <- xn[j] - x - drift * dt
      nd[j] <- simpson(dens * cst * exp(-d^2 / (2 * dt)), x)
    }
    x <- xn; dens <- nd
  }
  ans
}

# ---------------------------------------------------------------------------
# 1. Posterior updating (Section 13.1)
# ---------------------------------------------------------------------------
cat("== 1. Posterior updating: prior N(0.5, 0.5), I = 2, Z = 1 ==\n")
mu0 <- 0.5; s02 <- 0.5; I <- 2; Z <- 1
theta_hat <- Z / sqrt(I)
post_mean <- (theta_hat * I + mu0 / s02) / (I + 1 / s02)
post_sd   <- 1 / sqrt(I + 1 / s02)
cat(sprintf("theta_hat = %.4f; posterior mean = %.4f; posterior sd = %.4f\n",
            theta_hat, post_mean, post_sd))
cat(sprintf("95%% credible interval: (%.4f, %.4f); excludes 0: %s\n\n",
            post_mean - 1.96 * post_sd, post_mean + 1.96 * post_sd,
            post_mean - 1.96 * post_sd > 0))

# ---------------------------------------------------------------------------
# 2. Rule (13.5): boundaries for a normal prior
# ---------------------------------------------------------------------------
# Pr{theta > 0 | data} > 1 - eps
#   <=> Z_k > z * sqrt(1 + 1/(I_k s02)) - mu0/(s02 sqrt(I_k))
rule_bounds <- function(K, I_K = 8, mu0 = 0.5, s02 = 0.5, eps = 0.025) {
  Ik <- (1:K) / K * I_K
  z  <- qnorm(1 - eps)
  up <- z * sqrt(1 + 1 / (Ik * s02)) - mu0 / (s02 * sqrt(Ik))
  lo <- -z * sqrt(1 + 1 / (Ik * s02)) - mu0 / (s02 * sqrt(Ik))
  list(Ik = Ik, t = Ik / I_K, lower = lo, upper = up)
}

cat("== 2. Figure 13.1: P(declare theta > 0), prior N(0.5, 0.5), I_K = 8 ==\n")
for (K in c(1, 2, 5, 20)) {
  b <- rule_bounds(K)
  p0 <- cross_upper(b$lower, b$upper, b$t, drift = 0, n = 1001)
  cat(sprintf("K = %2d: Type I at theta = 0: %.4f\n", K, p0))
}
cat("\n")

th <- seq(-0.5, 1.5, by = 0.05)
fig131 <- sapply(c(1, 2, 5, 20), function(K) {
  b <- rule_bounds(K)
  vapply(th, function(x) cross_upper(b$lower, b$upper, b$t,
                                     drift = x * sqrt(8), n = 601), numeric(1))
})
colnames(fig131) <- paste0("K", c(1, 2, 5, 20))
cat("Figure 13.1 values at selected theta (rows = theta):\n")
print(round(fig131[seq(1, length(th), by = 5), ], 3))
cat("\n")

# ---------------------------------------------------------------------------
# 3. Table 13.1
# ---------------------------------------------------------------------------
cat("== 3. Table 13.1: Type I error probabilities ==\n")
type1_noninf <- function(K) {
  b <- rule_bounds(K, mu0 = 0, s02 = 1e10)   # non-informative limit
  cross_upper(b$lower, b$upper, b$t, drift = 0, n = 1001)
}
type1_handicap <- function(K, h) {
  t  <- (1:K) / K
  ck <- qnorm(0.975) * sqrt(1 + h * K / (1:K))
  cross_upper(-ck, ck, t, drift = 0, n = 1001)
}
required_h <- function(K) {
  if (K == 1) return(0)
  f <- function(h) type1_handicap(K, h) - 0.025
  uniroot(f, c(0, 2), tol = 1e-6)$root
}

Ks <- c(1, 2, 3, 4, 5, 10, 20, 50)
tab131 <- data.frame(
  K = Ks,
  noninf = vapply(Ks, type1_noninf, numeric(1)),
  handi  = vapply(Ks, function(K) type1_handicap(K, 0.249), numeric(1)),
  h_req  = vapply(Ks, required_h, numeric(1))
)
print(tab131, row.names = FALSE)
cat("\n")

# ---------------------------------------------------------------------------
# 4. Boundaries (13.6) and Wang-Tsiatis
# ---------------------------------------------------------------------------
cat("== 4. (13.6) boundaries: K = 4, h = 0.249 ==\n")
K <- 4; h <- 0.249
b13.6 <- qnorm(0.975) * sqrt(1 + h * K / (1:K))
cat(sprintf("Boundaries: %s\n", paste(sprintf("%.3f", b13.6), collapse = ", ")))

# Wang-Tsiatis boundary: c_k = C (k/K)^(Delta - 1/2); solve C for one-sided alpha
wt_bounds <- function(K, Delta, alpha = 0.025) {
  t <- (1:K) / K
  f <- function(C) cross_upper(-C * t^(Delta - 0.5), C * t^(Delta - 0.5),
                               t, 0, 601) - alpha
  C <- uniroot(f, c(0.5, 6))$root
  C * t^(Delta - 0.5)
}
cat(sprintf("Wang-Tsiatis Delta = 0.35: %s\n",
            paste(sprintf("%.3f", wt_bounds(4, 0.35)), collapse = ", ")))
cat("\n")

# ---------------------------------------------------------------------------
# 5. Relative betting odds
# ---------------------------------------------------------------------------
cat("== 5. RBO at Z = 1.96, sigma0^2 = 0.5 ==\n")
rbo <- function(Z, Ik, s02 = 0.5) {
  sqrt(1 + Ik * s02) * exp(-Z^2 / (2 * (1 + 1 / (Ik * s02))))
}
for (Ik in c(2, 8, 32, 128, 512)) {
  cat(sprintf("I = %4d: RBO = %.4f\n", Ik, rbo(1.96, Ik)))
}
cat("\n")

cat(sprintf("Large-I approximation at I = 128: sigma0 sqrt(I) exp(-1.96^2/2) = %.4f\n",
            sqrt(0.5) * sqrt(128) * exp(-1.96^2 / 2)))
