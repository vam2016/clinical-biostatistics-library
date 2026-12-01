# Chapter 10: Bayesian Monitoring
# Proschan, Lan, Wittes (2006), printed pages 175-184 (PDF 188-197)
#
# This script reproduces the numerical claims in the chapter and adds a few
# teaching calculations used in the lecture.  All computations are base R
# except for mvtnorm, which is used only as a cross-check for small k.

suppressPackageStartupMessages(library(mvtnorm))

## ---------------------------------------------------------------------------
## 1. Correlation and crossing probabilities
## ---------------------------------------------------------------------------

S <- function(t) outer(t, t, function(a, b) sqrt(pmin(a, b) / pmax(a, b)))

alg <- mvtnorm::GenzBretz(abseps = 1e-10, releps = 1e-10, maxpts = 4e6)

# P(no crossing) for a symmetric boundary b at information fractions tt.
# mvtnorm version: exact up to numerical integration error, but slow for k >= 8.
nocross_mvtnorm <- function(b, tt) {
  if (length(tt) == 1) return(2 * pnorm(b) - 1)
  mvtnorm::pmvnorm(lower = -b, upper = b, corr = S(tt), algorithm = alg)[1]
}

# Markov-recursion version on a fine grid.  The Z-process has independent
# increments; conditional on Z(t_{j-1}) = u,
#   Z(t_j) ~ N(r u, 1 - r^2),  r = sqrt(t_{j-1} / t_j).
# This is much faster than repeated multivariate-normal integration and is
# accurate to about 1e-4 with the grid below.
nocross_grid <- function(b, tt, ngrid = 1201, half = 9) {
  k <- length(tt)
  z <- seq(-half, half, length.out = ngrid)
  dz <- z[2] - z[1]
  f <- dnorm(z)
  f[abs(z) > b[1]] <- 0
  if (k == 1) return(sum(f) * dz)
  for (j in 2:k) {
    r <- sqrt(tt[j - 1] / tt[j])
    s <- sqrt(1 - r^2)
    K <- dnorm(outer(z, r * z, "-") / s) / s
    fnew <- as.vector(K %*% f) * dz
    fnew[abs(z) > b[j]] <- 0
    f <- fnew
  }
  sum(f) * dz
}

# Solve for the handicap f such that the two-sided Bayesian boundary
#   |Z(t_j)| > z_{alpha/2} sqrt((f + t_j) / t_j)
# has type I error alpha at k equally spaced looks.
find_f <- function(k, alpha, guess) {
  if (k == 1) return(0)
  tt <- (1:k) / k
  zz <- qnorm(1 - alpha / 2)
  g <- function(ff) {
    b <- zz * sqrt((ff + tt) / tt)
    nocross_grid(b, tt) - (1 - alpha)
  }
  lo <- max(0, guess - 0.08)
  hi <- guess + 0.08
  # Expand the bracket if necessary.
  while (g(lo) * g(hi) > 0) {
    lo <- max(0, lo - 0.05)
    hi <- hi + 0.05
  }
  uniroot(g, c(lo, hi), tol = 1e-6)$root
}

cat("== Table 10.1: handicap f for two-sided alpha ==\n")
book05 <- c(0, .16, .22, .25, .27, .29, .30, .32, .33, .33)
book01 <- c(0, .11, .15, .17, .18, .20, .21, .22, .22, .23)
tab <- data.frame(k = 1:10, book05 = book05, calc05 = NA_real_,
                  book01 = book01, calc01 = NA_real_)
for (k in 1:10) {
  tab$calc05[k] <- find_f(k, .05, book05[k])
  tab$calc01[k] <- find_f(k, .01, book01[k])
}
print(tab, row.names = FALSE, digits = 3)

cat("\nCross-check with mvtnorm (k = 2, 3, 4):\n")
for (k in 2:4) {
  tt <- (1:k) / k
  for (a in c(.05, .01)) {
    ff <- if (a == .05) tab$calc05[k] else tab$calc01[k]
    b <- qnorm(1 - a / 2) * sqrt((ff + tt) / tt)
    cat(sprintf("k=%d alpha=%.2f f=%.3f  grid=%.5f  mvtnorm=%.5f\n",
                k, a, ff, 1 - nocross_grid(b, tt), 1 - nocross_mvtnorm(b, tt)))
    # Both columns are type I error; mvtnorm is the slow exact check.
  }
}

## ---------------------------------------------------------------------------
## 2. Boundaries in the HRT example (f = .22, three looks)
## ---------------------------------------------------------------------------

cat("\n== HRT example: Bayesian boundaries (f = .22) ==\n")
f <- .22
tvals <- c(1/3, 2/3, 1, .347, .605)
for (t in tvals) {
  cat(sprintf("t=%.3f  boundary=%.3f\n", t, 1.96 * sqrt((f + t) / t)))
}

# Sample size: drift = delta / sqrt(2 sigma^2 / N)
delta <- .12; sigma <- .35; drift <- 3.381
N <- 2 * sigma^2 * drift^2 / delta^2
cat(sprintf("N per arm = %.2f -> round up to 200\n", N))

# Information fractions from actual sample sizes
info_frac <- function(nT, nC, Nplanned) {
  (1 / nT + 1 / nC)^(-1) / (2 / Nplanned)^(-1)
}
cat(sprintf("first look t = %.4f\n", info_frac(71, 68, 200)))
cat(sprintf("second look t = %.4f\n", info_frac(122, 120, 200)))

## ---------------------------------------------------------------------------
## 3. Posterior distribution, credibility interval, conditional power
## ---------------------------------------------------------------------------

cat("\n== Posterior at second look ==\n")
b <- -0.583; t <- .605; s0sq <- 1 / f
post_mean <- b * s0sq / (1 + t * s0sq)
post_var <- s0sq / (1 + t * s0sq)
post_sd <- sqrt(post_var)
cat(sprintf("posterior mean = %.4f\n", post_mean))
cat(sprintf("posterior variance = %.4f\n", post_var))
cat(sprintf("posterior sd = %.4f\n", post_sd))
cat(sprintf("P(theta > 0) = %.4f\n", 1 - pnorm(0, post_mean, post_sd)))
cat(sprintf("95%% credibility interval = (%.4f, %.4f)\n",
            post_mean - 1.96 * post_sd, post_mean + 1.96 * post_sd))

# Conditional power under the original alternative theta = 3.381
c_final <- 1.96 * sqrt((f + 1) / 1)
cp <- 1 - pnorm((c_final - b - drift * (1 - t)) / sqrt(1 - t))
cat(sprintf("final boundary = %.4f\n", c_final))
cat(sprintf("conditional power = %.4f\n", cp))

# Convert the drift estimate back to the natural parameter delta.
# The book uses the design N = 200 and the observed pooled SD = .15.
cat("\n== Conversion to delta ==\n")
for (Nuse in c(200, 242)) {
  for (suse in c(.15, .35)) {
    scale <- sqrt(2 * suse^2 / Nuse)
    cat(sprintf("N=%d sigma=%.2f  delta=%.4f  CI=(%.4f, %.4f)\n",
                Nuse, suse, post_mean * scale,
                (post_mean - 1.96 * post_sd) * scale,
                (post_mean + 1.96 * post_sd) * scale))
  }
}

## ---------------------------------------------------------------------------
## 4. What happens if the number of looks changes?
## ---------------------------------------------------------------------------

cat("\n== Type I error with f = .25 calibrated for k = 4 ==\n")
f25 <- .25
for (k in c(2, 3, 4, 5, 6, 8, 10, 20)) {
  tt <- (1:k) / k
  b <- 1.96 * sqrt((f25 + tt) / tt)
  cat(sprintf("k=%2d  type I error=%.4f\n", k, 1 - nocross_grid(b, tt)))
}

cat("\nUnequal spacing, k = 4, f = .25:\n")
spacings <- list(c(.1, .2, .3, 1), c(.1, .5, .9, 1), c(.5, .75, .9, 1))
for (tt in spacings) {
  b <- 1.96 * sqrt((f25 + tt) / tt)
  cat(sprintf("t = %-18s type I error=%.4f\n",
              paste(tt, collapse = ","), 1 - nocross_grid(b, tt)))
}

## ---------------------------------------------------------------------------
## 5. Prior sensitivity and the diffuse-prior paradox
## ---------------------------------------------------------------------------

cat("\n== Prior sensitivity at t = .605, empirical estimate b/t = -.964 ==\n")
m <- -.964
for (ff in c(.05, .11, .22, .5, 1, 2)) {
  pm <- m * t / (t + ff)
  pv <- 1 / (t + ff)
  cat(sprintf("f=%.2f sigma0^2=%6.2f  post mean=%7.3f  sd=%.3f  P(theta>0)=%.3f  boundary=%.3f\n",
              ff, 1 / ff, pm, sqrt(pv), 1 - pnorm(0, pm, sqrt(pv)),
              1.96 * sqrt((ff + t) / t)))
}

cat("\nDiffuse normal prior: P(|theta| <= 1) for theta ~ N(0, sigma0^2)\n")
for (s0 in c(1, 2, 5, 10, 100)) {
  cat(sprintf("sigma0=%5.1f  P(|theta|<=1)=%.3f\n", s0, 2 * pnorm(1 / s0) - 1))
}

## ---------------------------------------------------------------------------
## 6. Reference boundaries for the interactive figure (three looks)
## ---------------------------------------------------------------------------

cat("\n== Reference boundaries, k = 3, two-sided alpha = .05 ==\n")
obf_spend <- function(t, alpha = .05) 2 * (1 - pnorm(qnorm(1 - alpha / 2) / sqrt(t)))
solve_bounds <- function(tt, spend, alpha = .05) {
  k <- length(tt); b <- numeric(k)
  for (j in 1:k) {
    if (j == 1) {
      b[1] <- qnorm(1 - spend(tt[1]) / 2)
    } else {
      fn <- function(x) {
        bb <- c(b[1:(j - 1)], x)
        1 - mvtnorm::pmvnorm(lower = -bb, upper = bb,
                             corr = S(tt[1:j]), algorithm = alg)[1] - spend(tt[j])
      }
      b[j] <- uniroot(fn, c(1.5, 6), tol = 1e-9)$root
    }
  }
  b
}
pocock_const <- function(k, alpha = .05) {
  tt <- (1:k) / k
  fn <- function(c) {
    1 - mvtnorm::pmvnorm(lower = rep(-c, k), upper = rep(c, k),
                         corr = S(tt), algorithm = alg)[1] - alpha
  }
  uniroot(fn, c(1.5, 4), tol = 1e-9)$root
}
tt3 <- (1:3) / 3
cat("OBF:", sprintf("%.4f", solve_bounds(tt3, obf_spend)), "\n")
cat("Pocock:", sprintf("%.4f", pocock_const(3)), "\n")
cat("Bayesian f=.22:", sprintf("%.4f", 1.96 * sqrt((.22 + tt3) / tt3)), "\n")

## ---------------------------------------------------------------------------
## 7. Trend of f as k grows (the book's k -> infinity argument)
## ---------------------------------------------------------------------------
# The book says f -> infinity as k -> infinity.  Numerically it does not;
# f rises slowly and appears to approach about .50 for alpha = .05.

cat("\n== Trend of f for larger k (grid recursion) ==\n")
find_f_large <- function(k, alpha = .05, lo = .25, hi = .65) {
  tt <- (1:k) / k
  zz <- qnorm(1 - alpha / 2)
  g <- function(ff) {
    b <- zz * sqrt((ff + tt) / tt)
    nocross_grid(b, tt, ngrid = 1201, half = 9) - (1 - alpha)
  }
  uniroot(g, c(lo, hi), tol = 1e-5)$root
}
for (k in c(10, 20, 50, 100)) {
  cat(sprintf("k=%3d  f=%.3f\n", k, find_f_large(k)))
}

# Continuous-time check: simulate Brownian motion on a fine grid and estimate
# P(ever crossing c(t) = 1.96 sqrt(f + t)) for a few f values.
cat("\nContinuous-time crossing probability (40,000 paths, 500 steps):\n")
set.seed(10)
nstep <- 500; npath <- 40000; dt <- 1 / nstep
zmat <- matrix(rnorm(npath * nstep), npath, nstep)
bpath <- t(apply(zmat, 1, cumsum)) * sqrt(dt)
for (ff in c(.45, .50, .55)) {
  bnd <- 1.96 * sqrt(ff + (1:nstep) / nstep)
  hit <- mean(apply(abs(bpath) > matrix(bnd, npath, nstep, byrow = TRUE), 1, any))
  cat(sprintf("f=%.2f  crossing probability=%.4f\n", ff, hit))
}
