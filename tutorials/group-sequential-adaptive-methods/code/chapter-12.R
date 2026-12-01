# Chapter 12: optimal group sequential tests
# R 4.6.0; mvtnorm installed. Actual run recorded in README/progress notes.
# The book's full dynamic-programming computation is in Section 31.6.1.
# Here we independently solve the K = 2 constrained problem and reproduce
# the Rho-family rows of Tables 12.2-12.4.

library(mvtnorm)

alpha <- 0.025
beta  <- 0.1
delta <- 1

If1_09 <- (qnorm(1 - alpha) + qnorm(1 - beta))^2       # power 0.9
If1_08 <- (qnorm(1 - alpha) + qnorm(1 - 0.2))^2        # power 0.8
cat(sprintf("If1 (power 0.9) = %.4f; If1 (power 0.8) = %.4f\n\n", If1_09, If1_08))

# ---------------------------------------------------------------------------
# 1. K = 2 optimal boundaries for Table 12.1 (power 0.9)
# ---------------------------------------------------------------------------
# For K = 2 the boundaries are (a1, b1) at the interim analysis and b2 at the
# final analysis (a2 = b2). For a fixed a1:
#   - b2 is solved from Type I error = alpha,
#   - b1 is solved from Type II error = beta at theta = delta,
#   - E[int f(theta) I_T dtheta] is computed by one-dimensional integration.
# The outer one-dimensional search over a1 is done on a grid plus refine.

fit_K2 <- function(R) {
  I <- c(R * If1_09 / 2, R * If1_09)
  S <- matrix(c(1, sqrt(0.5), sqrt(0.5), 1), 2, 2)

  reject <- function(a1, b1, b2, theta = 0) {
    mu <- c(theta * sqrt(I[1]), theta * sqrt(I[2]))
    pmvnorm(lower = c(b1, -Inf), mean = mu, sigma = S) +
      pmvnorm(lower = c(a1, b2), upper = c(b1, Inf), mean = mu, sigma = S)
  }
  accept <- function(a1, b1, b2, theta = 0) {
    mu <- c(theta * sqrt(I[1]), theta * sqrt(I[2]))
    pmvnorm(upper = c(a1, Inf), mean = mu, sigma = S) +
      pmvnorm(lower = c(a1, -Inf), upper = c(b1, b2), mean = mu, sigma = S)
  }
  solve_b2 <- function(a1, b1) {
    f <- function(b2) reject(a1, b1, b2) - alpha
    uniroot(f, c(-10, 40), extendInt = "yes", tol = 1e-10)$root
  }
  solve_b1 <- function(a1) {
    f <- function(b1) {
      b2 <- solve_b2(a1, b1)
      accept(a1, b1, b2, theta = delta) - beta
    }
    uniroot(f, c(1.96, 30), extendInt = "yes", tol = 1e-9)$root
  }
  criterion <- function(a1, b1) {
    th <- seq(-3, 5, by = 0.002)
    w  <- dnorm(th, delta, delta / 2)
    p1 <- pnorm(a1 - th * sqrt(I[1])) + 1 - pnorm(b1 - th * sqrt(I[1]))
    E  <- I[2] - (I[2] - I[1]) * p1
    sum(E * w) * 0.002 / If1_09 * 100
  }
  obj <- function(a1) {
    b1 <- tryCatch(solve_b1(a1), error = function(e) NA_real_)
    if (!is.finite(b1)) return(1e6)
    criterion(a1, b1)
  }

  aa <- seq(-1.2, 1.2, by = 0.05)
  ee <- vapply(aa, obj, numeric(1))
  a0 <- aa[which.min(ee)]
  opt <- optimize(obj, c(max(-1.2, a0 - 0.1), min(1.2, a0 + 0.1)))
  a1 <- opt$minimum
  b1 <- solve_b1(a1)
  b2 <- solve_b2(a1, b1)
  c(R = R, a1 = a1, b1 = b1, b2 = b2,
    alpha = reject(a1, b1, b2), beta = accept(a1, b1, b2, delta),
    E = opt$objective)
}

cat("Table 12.1, K = 2: optimal boundaries and criterion (percent of If1)\n")
k2 <- t(vapply(c(1.01, 1.05, 1.10, 1.15, 1.20, 1.30), fit_K2, numeric(7)))
print(round(k2, 4))
cat("\n")

# ---------------------------------------------------------------------------
# 2. Rho-family error spending designs (power 0.8)
# ---------------------------------------------------------------------------
# For one-sided tests, f(t) = alpha t^rho and g(t) = beta t^rho.
# At each stage, b_k solves cumulative upper crossing = f(t_k) under theta=0;
# a_k solves cumulative lower crossing = g(t_k) under theta=delta.
# At the final analysis a_K = b_K; rho is chosen so total Type II = beta.

crossprob <- function(bounds, k, type, theta, Ik) {
  j <- k
  if (j == 1) {
    if (type == "upper") return(1 - pnorm(bounds[1, 2] - theta * sqrt(Ik[1])))
    return(pnorm(bounds[1, 1] - theta * sqrt(Ik[1])))
  }
  lows <- bounds[1:(j - 1), 1]
  ups  <- bounds[1:(j - 1), 2]
  if (type == "upper") {
    lo <- c(lows, bounds[j, 2]); up <- c(ups, Inf)
  } else {
    lo <- c(lows, -Inf); up <- c(ups, bounds[j, 1])
  }
  S <- outer(sqrt(Ik[1:j]), sqrt(Ik[1:j]),
             function(x, y) pmin(x, y) / pmax(x, y))
  pmvnorm(lower = lo, upper = up,
          mean = theta * sqrt(Ik[1:j]), sigma = S)
}

cumprob <- function(bounds, k, type, theta, Ik) {
  sum(vapply(1:k, function(j) crossprob(bounds, j, type, theta, Ik), numeric(1)))
}

build_rho <- function(K, R, rho, alpha = 0.025, beta = 0.2) {
  If1 <- (qnorm(1 - alpha) + qnorm(1 - beta))^2
  Ik  <- (1:K) / K * R * If1
  t   <- Ik / Ik[K]
  bounds <- matrix(NA_real_, K, 2)

  for (k in 1:(K - 1)) {
    target_up <- alpha * t[k]^rho
    bounds[k, 2] <- uniroot(function(x) {
      bounds[k, 2] <- x
      cumprob(bounds, k, "upper", 0, Ik) - target_up
    }, c(-10, 10), extendInt = "yes", tol = 1e-8)$root

    target_lo <- beta * t[k]^rho
    bounds[k, 1] <- uniroot(function(x) {
      bounds[k, 1] <- x
      cumprob(bounds, k, "lower", 1, Ik) - target_lo
    }, c(-10, 10), extendInt = "yes", tol = 1e-8)$root
  }

  bounds[K, 2] <- uniroot(function(x) {
    bounds[K, 2] <- x
    cumprob(bounds, K, "upper", 0, Ik) - alpha
  }, c(-10, 10), extendInt = "yes", tol = 1e-8)$root
  bounds[K, 1] <- bounds[K, 2]

  list(bounds = bounds, beta = cumprob(bounds, K, "lower", 1, Ik),
       Ik = Ik, If1 = If1)
}

fit_rho <- function(K, R, alpha = 0.025, beta = 0.2) {
  f <- function(rho) build_rho(K, R, rho, alpha, beta)$beta - beta
  rho <- uniroot(f, c(0.05, 8), tol = 1e-7)$root
  out <- build_rho(K, R, rho, alpha, beta)
  out$rho <- rho
  out
}

Einfo <- function(fit, theta, K) {
  Ik <- fit$Ik
  b  <- fit$bounds
  p  <- vapply(1:(K - 1), function(j) {
    crossprob(b, j, "upper", theta, Ik) +
      crossprob(b, j, "lower", theta, Ik)
  }, numeric(1))
  (Ik[K] - sum((Ik[K] - Ik[1:(K - 1)]) * p)) / fit$If1 * 100
}

cat("Rho-family row A of Tables 12.2-12.4 (power 0.8)\n")
cases <- list(
  list(tab = "12.2", K = 2, R = 1.14, rho = 1.00, th = c(0, 0.5, 1)),
  list(tab = "12.2", K = 3, R = 1.20, rho = 1.00, th = c(0, 0.5, 1)),
  list(tab = "12.2", K = 4, R = 1.20, rho = 1.13, th = c(0, 0.5, 1)),
  list(tab = "12.3", K = 2, R = 1.09, rho = 1.36, th = c(0, 1, 2)),
  list(tab = "12.3", K = 3, R = 1.20, rho = 1.00, th = c(0, 1, 2)),
  list(tab = "12.3", K = 4, R = 1.20, rho = 1.13, th = c(0, 1, 2)),
  list(tab = "12.4", K = 2, R = 1.08, rho = 1.46, th = c(0, 1, 4)),
  list(tab = "12.4", K = 3, R = 1.16, rho = 1.19, th = c(0, 1, 4)),
  list(tab = "12.4", K = 4, R = 1.20, rho = 1.13, th = c(0, 1, 4))
)
for (cs in cases) {
  fit <- build_rho(cs$K, cs$R, cs$rho, beta = 0.2)
  Es  <- vapply(cs$th, function(th) Einfo(fit, th, cs$K), numeric(1))
  cat(sprintf("Table %s K=%d R=%.2f rho=%.2f  E=%.1f/%.1f/%.1f  avg=%.1f\n",
              cs$tab, cs$K, cs$R, cs$rho, Es[1], Es[2], Es[3], mean(Es)))
}
cat("\n")

# ---------------------------------------------------------------------------
# 3. Table 12.5: marginal gains (book values)
# ---------------------------------------------------------------------------
cat("Table 12.5: equal vs optimized fixed vs adaptive (R = 1.2)\n")
tab125 <- data.frame(
  K = c(1, 2, 3, 4, 5, 6, 8, 10),
  equal = c(100.0, 74.8, 66.1, 62.7, 60.9, 59.8, 58.3, 57.5),
  fixed = c(100.0, 73.2, 65.6, 62.4, 60.5, 59.4, 58.0, 57.2),
  adapt = c(100.0, 72.5, 64.8, 61.2, 59.2, 58.0, 56.6, 55.9)
)
tab125$gain_adapt <- tab125$equal - tab125$adapt
tab125$drop_extra <- c(-diff(tab125$equal), NA)
print(tab125, row.names = FALSE)
cat("\n")

# ---------------------------------------------------------------------------
# 4. Diagnostic: Rho family at K = 5, R = 1.2 (power 0.9)
# ---------------------------------------------------------------------------
fit5 <- fit_rho(5, 1.2, beta = 0.1)
cat(sprintf("K=5, R=1.2 Rho family: rho=%.4f, beta=%.4f\n", fit5$rho, fit5$beta))
print(round(fit5$bounds, 3))
cat(sprintf("E at theta=0, 0.5, 1: %.1f / %.1f / %.1f; average %.1f\n",
            Einfo(fit5, 0, 5), Einfo(fit5, 0.5, 5), Einfo(fit5, 1, 5),
            mean(vapply(c(0, 0.5, 1), function(th) Einfo(fit5, th, 5), numeric(1)))))
