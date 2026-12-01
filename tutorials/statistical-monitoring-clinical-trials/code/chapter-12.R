# Chapter 12: Topics Not Covered
# Proschan, Lan, Wittes (2006), printed pages 213-220 (PDF 226-233)
#
# Reproduces the chapter's numerical examples and adds teaching calculations
# used in the lecture.

suppressPackageStartupMessages(library(mvtnorm))

## ---------------------------------------------------------------------------
## 1. Lower boundary first, upper boundary later
## ---------------------------------------------------------------------------
# One interim look at t=.25.  If Z(.25) < b, stop for futility; otherwise
# continue to t=1 and reject if Z(1) >= c.  Under H0, (Z(.25),Z(1)) is
# bivariate normal with correlation sqrt(.25)=.5.

cat("== Lower-then-upper crossing ==\n")
rho <- sqrt(.25)
upper_prob <- function(c, b = 0) {
  # P(Z1 >= b, Z2 >= c) with corr rho
  pmvnorm(lower = c(b, c), upper = c(Inf, Inf),
          mean = c(0, 0), corr = matrix(c(1, rho, rho, 1), 2),
          algorithm = mvtnorm::GenzBretz(abseps = 1e-12, releps = 1e-12))[1]
}
p196 <- upper_prob(1.96)
cat(sprintf("P(Z(.25)>=0, Z(1)>=1.96) = %.5f\n", p196))
c_sol <- uniroot(function(c) upper_prob(c) - .025, c(1.5, 2.2), tol = 1e-10)$root
cat(sprintf("c for one-sided .025: %.4f\n", c_sol))
cat(sprintf("sample-size reduction from 1.96 to %.4f: %.2f%%\n",
            c_sol, 100 * (1 - (c_sol / 1.96)^2)))
# Probability of crossing lower then upper under H0 (the "wasted" path)
cat(sprintf("P(Z(.25)<0, Z(1)>=1.96) = %.5f\n",
            .025 - p196))

## ---------------------------------------------------------------------------
## 2. Pocock and OBF boundaries for four equally spaced looks
## ---------------------------------------------------------------------------
cat("\n== Four equally spaced looks, two-sided alpha=.05 ==\n")
K <- 4; tt <- (1:K) / K
S <- function(t) outer(t, t, function(a, b) sqrt(pmin(a, b) / pmax(a, b)))
alg <- mvtnorm::GenzBretz(abseps = 1e-12, releps = 1e-12, maxpts = 4e6)

# Pocock: constant c
pocock_fun <- function(c) {
  1 - pmvnorm(lower = rep(-c, K), upper = rep(c, K),
              corr = S(tt), algorithm = alg)[1] - .05
}
c_pocock <- uniroot(pocock_fun, c(1.5, 3.5), tol = 1e-10)$root
cat(sprintf("Pocock constant = %.4f\n", c_pocock))

# Classical OBF: boundary C/sqrt(t_k).  Solve C so total alpha=.05.
obf_fun <- function(C) {
  bb <- C / sqrt(tt)
  1 - pmvnorm(lower = -bb, upper = bb, corr = S(tt), algorithm = alg)[1] - .05
}
C_obf <- uniroot(obf_fun, c(1.5, 2.5), tol = 1e-10)$root
cat(sprintf("OBF C = %.4f; boundaries = %s\n", C_obf,
            paste(sprintf("%.4f", C_obf / sqrt(tt)), collapse = " ")))

# Simultaneous coverage of unadjusted 95% intervals at all four looks.
cov_naive <- pmvnorm(lower = rep(-1.959964, K), upper = rep(1.959964, K),
                     corr = S(tt), algorithm = alg)[1]
cat(sprintf("Naive 95%% simultaneous coverage = %.4f (noncoverage %.4f)\n",
            cov_naive, 1 - cov_naive))

## ---------------------------------------------------------------------------
## 3. RCI widths and lower limits when the observed effect equals delta0
## ---------------------------------------------------------------------------
cat("\n== RCI widths (units of delta0, 90% power so delta0/SE_N=3.24) ==\n")
ratio <- 1.96 + 1.28  # 3.24
half_fixed <- 1.96 / ratio
cat(sprintf("fixed final 95%% half-width = %.4f delta0; lower limit at deltahat=delta0 = %.4f\n",
            half_fixed, 1 - half_fixed))
for (i in 1:K) {
  se_mult <- 1 / sqrt(tt[i])
  hw_naive <- 1.96 * se_mult / ratio
  hw_poc <- c_pocock * se_mult / ratio
  hw_obf <- (C_obf / sqrt(tt[i])) * se_mult / ratio
  cat(sprintf("look %d t=%.2f: naive %.3f (lower %.3f), Pocock %.3f (lower %.3f), OBF %.3f (lower %.3f)\n",
              i, tt[i], hw_naive, 1 - hw_naive,
              hw_poc, 1 - hw_poc, hw_obf, 1 - hw_obf))
}
cat(sprintf("width ratios at first look: naive %.3f, Pocock %.3f, OBF %.3f\n",
            2, c_pocock / 1.96 * 2, C_obf / sqrt(.25) / 1.96 * 2))

## ---------------------------------------------------------------------------
## 4. Reverse conditional distribution
## ---------------------------------------------------------------------------
cat("\n== Reverse conditional distribution given Z(1)=1.96 ==\n")
zfinal <- 1.96
for (t in c(.25, .5, .75)) {
  # Z(t) | Z(1)=zfinal ~ N(zfinal*sqrt(t), 1-t)
  mu <- zfinal * sqrt(t); sd <- sqrt(1 - t)
  p_cross <- 1 - pnorm((1.96 - mu) / sd)
  cat(sprintf("t=%.2f: mean Z(t)=%.3f, sd=%.3f, P(Z(t)>=1.96 | Z(1)=1.96)=%.3f\n",
              t, mu, sd, p_cross))
}

## ---------------------------------------------------------------------------
## 5. Multi-arm Bonferroni illustration
## ---------------------------------------------------------------------------
cat("\n== Multi-arm illustration ==\n")
cat(sprintf("two independent comparisons each at .05: familywise = %.4f\n",
            1 - .95^2))
cat(sprintf("two independent comparisons each at .025: familywise = %.4f\n",
            1 - .975^2))
cat("with six looks per comparison, use alpha/2 per arm and an OBF-like spending function\n")

## ---------------------------------------------------------------------------
## 6. Equivalence / noninferiority illustration
## ---------------------------------------------------------------------------
cat("\n== Equivalence/noninferiority illustration ==\n")
margin <- .3; delta_hat <- .1
for (frac in c(1, .5, .25)) {
  se <- .08 / sqrt(frac)
  lo <- delta_hat - 1.96 * se; hi <- delta_hat + 1.96 * se
  cat(sprintf("information %.2f: 95%% CI (%.3f, %.3f); equivalence within +/-%.1f? %s\n",
              frac, lo, hi, margin,
              ifelse(lo > -margin && hi < margin, "yes", "no")))
}
