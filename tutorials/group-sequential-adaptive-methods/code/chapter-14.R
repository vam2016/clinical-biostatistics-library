# Chapter 14: Group sequential tests for delayed observations
# R 4.6.0. Base R only; no packages required.
# Actual run recorded in README / progress notes.
#
# Contents:
#   1. Sample size, recruitment schedule and pipeline arithmetic (Section 14.3)
#   2. Information levels I_k and I~_k
#   3. Rho-family error spending functions
#   4. Method 3 boundaries: nested root finding on the canonical joint distribution
#   5. Simulation check of Type I error, power and expected sample size
#   6. Efficiency loss as the pipeline grows (book anchors + reconstruction)
#   7. Short-term endpoint: information gain under a working surrogate model

# ---------------------------------------------------------------------------
# Numerical machinery: Brownian motion on the information scale
# ---------------------------------------------------------------------------
# B(t) = Z_k sqrt(t_k), t_k = I_k / I_max. Under theta, B(t) has drift
# mu * t with mu = theta * sqrt(I_max), and independent increments.

simpson <- function(y, x) {
  n <- length(x)
  if (n %% 2 == 0) { y <- y[-n]; x <- x[-n]; n <- n - 1 }
  h <- (x[n] - x[1]) / (n - 1)
  s <- y[1] + y[n]
  for (i in 2:(n - 1)) s <- s + (if (i %% 2 == 0) 4 else 2) * y[i]
  s * h / 3
}

prep1 <- function(mu, t1, n = 2001) {
  x <- seq(mu * t1 - 9 * sqrt(t1), mu * t1 + 9 * sqrt(t1), length.out = n)
  list(x = x, p = dnorm(x, mu * t1, sqrt(t1)))
}

# Propagate the sub-density from t1 to t2, integrating out the interim value.
prop <- function(x, p, t1, t2, mu, n = 2001) {
  xs <- seq(mu * t2 - 9 * sqrt(t2), mu * t2 + 9 * sqrt(t2), length.out = n)
  dt <- t2 - t1
  out <- numeric(n)
  cst <- 1 / sqrt(2 * pi * dt)
  for (j in seq_len(n)) {
    d <- xs[j] - x - mu * dt
    out[j] <- simpson(p * cst * exp(-d^2 / (2 * dt)), x)
  }
  list(x = xs, p = out)
}

# Probability of stopping at interim t and then rejecting (reject=TRUE) or
# accepting (reject=FALSE) at the decision analysis u.
stop_contrib <- function(prep, t, u, mu, cB, a, b, reject = TRUE) {
  x <- prep$x; p <- prep$p
  dt <- u - t
  # cB is a Z-scale critical value; on the B scale at time u it is cB * sqrt(u).
  prob <- if (reject) 1 - pnorm(cB * sqrt(u), mean = x + mu * dt, sd = sqrt(dt)) else
    pnorm(cB * sqrt(u), mean = x + mu * dt, sd = sqrt(dt))
  idx <- which(x < a * sqrt(t) | x > b * sqrt(t))
  if (!length(idx)) return(0)
  runs <- split(idx, cumsum(c(1, diff(idx) != 1)))
  val <- 0
  for (r in runs) {
    if (length(r) >= 3) val <- val + simpson(p[r] * prob[r], x[r])
    else if (length(r) == 2) val <- val + (p[r[1]] * prob[r[1]] + p[r[2]] * prob[r[2]]) *
      (x[r[2]] - x[r[1]]) / 2
  }
  val
}

final_reject <- function(prep, t, u, mu, a, b, c3) {
  x <- prep$x; p <- prep$p
  sel <- x > a * sqrt(t) & x < b * sqrt(t)
  dt <- u - t
  simpson(p[sel] * (1 - pnorm(c3 * sqrt(u), mean = x[sel] + mu * dt, sd = sqrt(dt))),
          x[sel])
}

# ---------------------------------------------------------------------------
# 1. Sample size and schedule
# ---------------------------------------------------------------------------
cat("== 1. Hypercholesterolaemia trial: sample size and pipeline ==\n")
sigma2 <- 2; alpha <- 0.025; beta <- 0.10; delta <- 1
z_a <- qnorm(1 - alpha); z_b <- qnorm(1 - beta)
n_arm <- 2 * sigma2 * (z_a + z_b)^2 / delta^2
n_f <- 2 * n_arm
cat(sprintf("Fixed sample: per arm = 2 * %.1f * (%.4f + %.4f)^2 / %.1f^2 = %.2f; total = %.2f -> %d\n",
            sigma2, z_a, z_b, delta, n_arm, n_f, ceiling(n_f / 2) * 2))

n_max <- 96; rate <- 4; dT <- 4
T_max <- n_max / rate
m <- rate * dT
cat(sprintf("n_max = %d; recruitment %.1f/week; T_max = %.1f weeks; delay = %d weeks\n",
            n_max, rate, T_max, dT))
cat(sprintf("Pipeline at each interim: m = %.1f * %d = %d subjects; m/n_max = %.3f\n",
            rate, dT, m, m / n_max))

K <- 3
# Hampson & Jennison round the nominal times 10.67 and 17.33 to 11 and 17.5
# so that the numbers recruited and observed are even in each treatment arm.
Tk <- c(11, 17.5)
cat("Interim calendar times (adjusted to even arm sizes):", paste(Tk, collapse = ", "), "\n")
cat("Decision times:", paste(Tk + dT, collapse = ", "), "and", T_max + dT, "\n")

n_obs <- c(28, 54)          # observed responses at T1, T2
n_tilde <- c(44, 70, 96)    # responses at decision analyses 1, 2, 3
cat("Observed responses at interims n_k:", paste(n_obs, collapse = ", "), "\n")
cat("Observed responses at decisions n~_k:", paste(n_tilde, collapse = ", "), "\n")
cat("Subjects recruited when recruitment stops: 44 and 70 (not 28 and 54).\n")

# ---------------------------------------------------------------------------
# 2. Information levels
# ---------------------------------------------------------------------------
cat("\n== 2. Information levels (sigma^2 = 2, equal allocation) ==\n")
# For a two-sample comparison with n subjects, Var(theta-hat) = 4 sigma^2 / n,
# so I = n / (4 sigma^2) = n / 8.
I1 <- n_obs[1] / (4 * sigma2); J1 <- n_tilde[1] / (4 * sigma2)
I2 <- n_obs[2] / (4 * sigma2); J2 <- n_tilde[2] / (4 * sigma2)
J3 <- n_tilde[3] / (4 * sigma2)
cat(sprintf("I1 = %.2f, I~1 = %.2f, I2 = %.2f, I~2 = %.2f, I~3 = %.2f\n",
            I1, J1, I2, J2, J3))

t <- c(I1, I2) / J3; u <- c(J1, J2, J3) / J3
cat("Information fractions t_k = I_k/I_max:", paste(round(t, 4), collapse = ", "), "\n")
cat("Decision fractions u_k = I~_k/I_max:", paste(round(u, 4), collapse = ", "), "\n")

# ---------------------------------------------------------------------------
# 3. Rho-family error spending
# ---------------------------------------------------------------------------
cat("\n== 3. Rho-family spending: rho = 1.219 ==\n")
rho <- 1.219
f <- function(x) pmin(alpha * x^rho, alpha)
g <- function(x) pmin(beta * x^rho, beta)
cat(sprintf("f(t1) = %.6f, f(t2) = %.6f, f(t2)-f(t1) = %.6f\n",
            f(t[1]), f(t[2]), f(t[2]) - f(t[1])))
cat(sprintf("g(t1) = %.6f, g(t2) = %.6f, g(t2)-g(t1) = %.6f\n",
            g(t[1]), g(t[2]), g(t[2]) - g(t[1])))

# ---------------------------------------------------------------------------
# 4. Method 3 boundaries: c_k = 1.96 for k < K, solve (a_k, b_k)
# ---------------------------------------------------------------------------
cat("\n== 4. Method 3 boundaries (nested root finding, grid n = 2001) ==\n")
n_grid <- 4001
p0 <- prep1(0, t[1], n_grid)
p1 <- prep1(sqrt(J3), t[1], n_grid)

b1_for <- function(a) {
  if (!is.finite(a)) return(NA_real_)
  fn <- function(b) stop_contrib(p0, t[1], u[1], 0, 1.96, a, b, TRUE) - f(t[1])
  # rej1 is decreasing in b: at b just above a the whole line is a stop region,
  # at b = 8 almost nothing exceeds it. A wide bracket is therefore safe.
  tryCatch(uniroot(fn, c(a + 1e-6, 8), tol = 1e-10)$root, error = function(e) NA_real_)
}
g1_for <- function(a) {
  b <- b1_for(a)
  if (is.na(b)) return(NA_real_)
  stop_contrib(p1, t[1], u[1], sqrt(J3), 1.96, a, b, FALSE) - g(t[1])
}
as1 <- seq(-0.6, -0.1, by = 0.01)
gs1 <- vapply(as1, g1_for, numeric(1))
a1 <- NA_real_
for (i in seq_len(length(as1) - 1)) {
  if (!is.na(gs1[i]) && !is.na(gs1[i + 1]) && gs1[i] * gs1[i + 1] <= 0) {
    a1 <- uniroot(g1_for, c(as1[i], as1[i + 1]), tol = 1e-8)$root
    break
  }
}
b1 <- b1_for(a1)
cat(sprintf("a1 = %.4f, b1 = %.4f\n", a1, b1))

sel0 <- p0$x > a1 * sqrt(t[1]) & p0$x < b1 * sqrt(t[1])
sel1 <- p1$x > a1 * sqrt(t[1]) & p1$x < b1 * sqrt(t[1])
q0 <- prop(p0$x[sel0], p0$p[sel0], t[1], t[2], 0, n_grid)
q1 <- prop(p1$x[sel1], p1$p[sel1], t[1], t[2], sqrt(J3), n_grid)

b2_for <- function(a) {
  if (!is.finite(a)) return(NA_real_)
  fn <- function(b) stop_contrib(q0, t[2], u[2], 0, 1.96, a, b, TRUE) -
    (f(t[2]) - f(t[1]))
  tryCatch(uniroot(fn, c(a + 1e-6, 8), tol = 1e-10)$root, error = function(e) NA_real_)
}
g2_for <- function(a) {
  b <- b2_for(a)
  if (is.na(b)) return(NA_real_)
  stop_contrib(q1, t[2], u[2], sqrt(J3), 1.96, a, b, FALSE) -
    (g(t[2]) - g(t[1]))
}
as2 <- seq(0.4, 1.1, by = 0.01)
gs2 <- vapply(as2, g2_for, numeric(1))
a2 <- NA_real_
for (i in seq_len(length(as2) - 1)) {
  if (!is.na(gs2[i]) && !is.na(gs2[i + 1]) && gs2[i] * gs2[i + 1] <= 0) {
    a2 <- uniroot(g2_for, c(as2[i], as2[i + 1]), tol = 1e-8)$root
    break
  }
}
b2 <- b2_for(a2)
c3 <- uniroot(function(cc) {
  stop_contrib(p0, t[1], u[1], 0, 1.96, a1, b1, TRUE) +
    stop_contrib(q0, t[2], u[2], 0, 1.96, a2, b2, TRUE) +
    final_reject(q0, t[2], u[3], 0, a2, b2, cc) - alpha
}, c(1.5, 3), tol = 1e-8)$root
cat(sprintf("a2 = %.4f, b2 = %.4f, c3 = %.4f\n", a2, b2, c3))
cat(sprintf("Book: (-0.380, 2.362), (0.682, 2.222), c3 = 2.049\n"))

# ---------------------------------------------------------------------------
# 5. Simulation check
# ---------------------------------------------------------------------------
cat("\n== 5. Simulation check: 2 x 10^6 paths ==\n")
set.seed(20261105)
Nsim <- 2e6
sim_design <- function(theta, a, b, cvals) {
  Z1 <- rnorm(Nsim, theta * sqrt(I1), 1)
  J1v <- sqrt(I1 / J1) * Z1 + sqrt(1 - I1 / J1) * rnorm(Nsim) +
    theta * (sqrt(J1) - sqrt(I1) * sqrt(I1 / J1))
  s1 <- Z1 <= a[1] | Z1 >= b[1]
  r1 <- s1 & J1v >= cvals[1]; acc1 <- s1 & J1v < cvals[1]
  Z2 <- sqrt(I1 / I2) * Z1 + sqrt(1 - I1 / I2) * rnorm(Nsim) +
    theta * (sqrt(I2) - sqrt(I1) * sqrt(I1 / I2))
  s2 <- !s1 & (Z2 <= a[2] | Z2 >= b[2])
  J2v <- sqrt(I2 / J2) * Z2 + sqrt(1 - I2 / J2) * rnorm(Nsim) +
    theta * (sqrt(J2) - sqrt(I2) * sqrt(I2 / J2))
  r2 <- s2 & J2v >= cvals[2]; acc2 <- s2 & J2v < cvals[2]
  cont <- !s1 & !s2
  Z3 <- sqrt(I2 / J3) * Z2 + sqrt(1 - I2 / J3) * rnorm(Nsim) +
    theta * (sqrt(J3) - sqrt(I2) * sqrt(I2 / J3))
  r3 <- cont & Z3 >= cvals[3]
  c(rej = mean(r1 | r2 | r3), stop1 = mean(s1), stop2 = mean(s2),
    acc = mean(acc1) + mean(acc2) + mean(cont & Z3 < cvals[3]))
}
a_hat <- c(a1, a2); b_hat <- c(b1, b2); c_hat <- c(1.96, 1.96, c3)
r0 <- sim_design(0, a_hat, b_hat, c_hat)
r1 <- sim_design(delta, a_hat, b_hat, c_hat)
cat(sprintf("Type I = %.4f; power = %.4f; stop1(alt) = %.4f; stop2(alt) = %.4f\n",
            r0["rej"], 1 - r1["acc"], r1["stop1"], r1["stop2"]))

# Book boundaries, same simulation seed
a_b <- c(-0.380, 0.682); b_b <- c(2.362, 2.222); c_b <- c(1.96, 1.96, 2.049)
set.seed(20261105)
r0b <- sim_design(0, a_b, b_b, c_b)
r1b <- sim_design(delta, a_b, b_b, c_b)
cat(sprintf("Book boundaries: Type I = %.4f; power = %.4f\n",
            r0b["rej"], 1 - r1b["acc"]))

# Expected sample size: N = 44, 70, 96 at the three decision analyses
EN_sim <- function(theta) {
  rr <- sim_design(theta, a_b, b_b, c_b)
  44 * rr["stop1"] + 70 * rr["stop2"] + 96 * (1 - rr["stop1"] - rr["stop2"])
}
# Deterministic recursion for E(N), cheaper and smoother
EN_rec <- function(theta) {
  mu <- theta * sqrt(J3)
  pp <- prep1(mu, t[1], n_grid)
  r1k <- stop_contrib(pp, t[1], u[1], mu, 1.96, a_b[1], b_b[1], TRUE) +
         stop_contrib(pp, t[1], u[1], mu, 1.96, a_b[1], b_b[1], FALSE)
  ss <- pp$x > a_b[1] * sqrt(t[1]) & pp$x < b_b[1] * sqrt(t[1])
  qq <- prop(pp$x[ss], pp$p[ss], t[1], t[2], mu, n_grid)
  r2k <- stop_contrib(qq, t[2], u[2], mu, 1.96, a_b[2], b_b[2], TRUE) +
         stop_contrib(qq, t[2], u[2], mu, 1.96, a_b[2], b_b[2], FALSE)
  44 * r1k + 70 * r2k + 96 * (1 - r1k - r2k)
}
ths <- seq(-2, 3, by = 0.05)
w <- dnorm(ths, 0.5, 0.5); w <- w / sum(w)
EN_vals <- vapply(ths, EN_rec, numeric(1))
cat(sprintf("Average E(N) = %.2f; 100 * Average E(N) / n_f = %.2f (book 83.83)\n",
            sum(w * EN_vals), 100 * sum(w * EN_vals) / 86))
cat(sprintf("E(N) at theta = 0: %.1f; at theta = 1: %.1f\n",
            EN_rec(0), EN_rec(1)))

# ---------------------------------------------------------------------------
# 6. Efficiency loss anchors
# ---------------------------------------------------------------------------
cat("\n== 6. Efficiency loss as pipeline size grows (book anchors) ==\n")
anchor <- data.frame(
  pipeline = c(0, 16, 30, 50),
  K3 = c(70.1, 83.83, 93.5, 99.0)
)
print(anchor, row.names = FALSE)
cat("Immediate-response GST at 16 pipeline: 70.1% of n_f; delayed: 83.83%.\n")
cat("Ratio of savings: (100 - 83.83) / (100 - 70.1) = ",
    round((100 - 83.83) / (100 - 70.1), 3), "\n")

# ---------------------------------------------------------------------------
# 7. Short-term endpoint: working surrogate information gain
# ---------------------------------------------------------------------------
cat("\n== 7. Short-term endpoint: teaching information gain ==\n")
# Working model: for the fraction q of pipeline subjects with the short-term
# endpoint observed, the information about theta is inflated by
# 1 + q * tau^2 / (1 - tau^2). This is a teaching simplification, not the
# exact joint-model MLE of Hampson & Jennison (2013).
gain <- function(q, tau) 1 + q * tau^2 / (1 - tau^2)
tab <- outer(c(0.25, 0.5, 0.75, 1), c(0.3, 0.5, 0.7, 0.9),
             function(q, tau) gain(q, tau))
dimnames(tab) <- list(q = c("0.25", "0.50", "0.75", "1.00"),
                      tau = c("0.3", "0.5", "0.7", "0.9"))
print(round(tab, 3))
cat("\nDone.\n")
