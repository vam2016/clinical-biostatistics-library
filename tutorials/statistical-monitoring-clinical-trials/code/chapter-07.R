# Chapter 7: inference following a group-sequential trial
# Verifies the p-value orderings, stagewise p-values, and examples.

S <- function(t) outer(t, t, function(a, b) sqrt(pmin(a, b) / pmax(a, b)))
alg <- mvtnorm::GenzBretz(abseps = 1e-10, releps = 1e-10, maxpts = 4e6)

nocross <- function(tt, upper) {
  if (length(tt) == 1) return(pnorm(upper))
  mvtnorm::pmvnorm(upper = upper, corr = S(tt), algorithm = alg)[1]
}

# P(no boundary crossing before look i, and process at look i >= upper_i)
first_cross_prob <- function(i, cc, tt, upper_i) {
  if (i == 1) return(1 - pnorm(upper_i))
  p_before <- nocross(tt[1:(i - 1)], cc[1:(i - 1)])
  p_stay <- nocross(tt[1:i], c(cc[1:(i - 1)], upper_i))
  p_before - p_stay
}

# Stagewise p-value at look j with observed B-value b.
# cc are B-scale boundaries; nocross/first_cross_prob use z-scale boundaries.
stage_p <- function(j, b, cc, tt) {
  cz <- cc / sqrt(tt)
  1 - nocross(tt[1:j], c(cz[1:(j - 1)], b / sqrt(tt[j])))
}

# Stagewise p-value at look j with z-scale boundaries.
stage_p_z <- function(j, z, cz, tt) {
  1 - nocross(tt[1:j], c(cz[1:(j - 1)], z))
}

# B-value ordering p-value.
bvalue_p <- function(b, cc, tt) {
  cz <- cc / sqrt(tt); k <- length(tt); s <- 0
  for (i in 1:k) {
    s <- s + first_cross_prob(i, cz, tt, max(b, cc[i]) / sqrt(tt[i]))
  }
  s
}

# z-score ordering p-value.
zscore_p <- function(z, cc, tt) {
  cz <- cc / sqrt(tt); k <- length(tt); s <- 0
  for (i in 1:k) s <- s + first_cross_prob(i, cz, tt, max(z, cz[i]))
  s
}

# MLE ordering p-value: boundaries cc are on the B scale.
mle_p <- function(theta, cc, tt) {
  cz <- cc / sqrt(tt); k <- length(tt); s <- 0
  for (i in 1:k) {
    s <- s + first_cross_prob(i, cz, tt, max(theta * sqrt(tt[i]), cz[i]))
  }
  s
}

cat("== Example 7.1: five looks, OBF B boundary 2.04, stop at look 3, B = 2.28 ==\n")
tt <- (1:5) / 5
cc <- rep(2.04, 5)
b <- 2.28
z <- b / sqrt(0.6)
theta <- b / 0.6
cat(sprintf("b = %.2f, z = %.4f, theta-hat = %.4f\n", b, z, theta))
cat(sprintf("stagewise p = %.6f (book .002)\n", stage_p(3, b, cc, tt)))
cat(sprintf("B-value   p = %.6f (book .010)\n", bvalue_p(b, cc, tt)))
cat(sprintf("z-score   p = %.6f\n", zscore_p(z, cc, tt)))
cat(sprintf("MLE       p = %.6f\n", mle_p(theta, cc, tt)))
cat(sprintf("naive one-sided p = %.6f\n", 1 - pnorm(z)))

cat("\n== Example 7.2: two looks, Pocock z boundary 2.18, final Z = 2.30 ==\n")
tt2 <- c(.5, 1); cz2 <- c(2.18, 2.18)
cat(sprintf("z-score ordering p = %.6f (book .018)\n", zscore_p(2.30, cz2 * sqrt(tt2), tt2)))
cat(sprintf("stagewise p (teaching comparison) = %.6f\n", stage_p_z(2, 2.30, cz2, tt2)))
cat(sprintf("naive one-sided p = %.6f (book .011)\n", 1 - pnorm(2.30)))

cat("\n== Example 7.4: unpredictable looks, OBF-like spending ==\n")
tt4 <- c(.15, .37); cz4 <- c(5.67, 3.50)
cat(sprintf("stagewise p = %.8f (book .00016)\n", stage_p_z(2, 3.60, cz4, tt4)))
cat(sprintf("naive one-sided p = %.8f\n", 1 - pnorm(3.60)))

cat("\n== Example 7.6: cancer trial, three looks ==\n")
tt6 <- c(.361, .647, 1); cz6 <- c(3.552, 2.558, 1.989)
p6 <- 2 * (1 - nocross(tt6, c(3.552, 2.558, 0.405)))
cat(sprintf("two-sided p = %.6f (book .69)\n", p6))

cat("\n== Example 7.7: diet trial, three looks ==\n")
tt7 <- c(.22, .55, .74); cz7 <- c(4.64, 2.81, 2.39)
p7 <- 2 * (1 - nocross(tt7, c(4.64, 2.81, 3.76)))
cat(sprintf("two-sided p = %.6f (book .005)\n", p7))
cat(sprintf("naive two-sided p = %.6f (book .0002)\n", 2 * (1 - pnorm(3.76))))

cat("\n== Example 7.8: CI can exclude the MLE ==\n")
# Upper bound from P_theta(Z(.5) >= 2.18) = .975
theta_bound <- (2.18 + qnorm(.975)) / sqrt(.5)
cat(sprintf("theta_U upper bound = %.4f (book 5.855)\n", theta_bound))
# For z_obs = 6, solve P_theta(A) = .025 and .975, where
# A = {Z(.5) >= 2.18} U {Z(.5) < 2.18, Z(1) >= 6}.
pA <- function(theta, zobs) {
  # P(Z(.5) >= 2.18) + P(Z(.5) < 2.18, Z(1) >= zobs)
  p1 <- 1 - pnorm(2.18 - sqrt(.5) * theta)
  # joint event: Z(.5) < 2.18 and Z(1) >= zobs
  # use mvtnorm with mean c(sqrt(.5)*theta, theta), covariance S(c(.5,1))
  mu <- c(sqrt(.5) * theta, theta)
  p2 <- mvtnorm::pmvnorm(upper = c(2.18, Inf), lower = c(-Inf, zobs),
                         mean = mu, corr = S(c(.5, 1)), algorithm = alg)[1]
  p1 + p2
}
lo <- uniroot(function(x) pA(x, 6) - .025, c(-2, 5))$root
hi <- uniroot(function(x) pA(x, 6) - .975, c(0, 6))$root
cat(sprintf("CI for theta with z_obs=6: (%.3f, %.3f) (book 0.311, 5.850)\n", lo, hi))

cat("\n== Exercise: Example 7.2 with Z(1)=1.50 ==\n")
cat(sprintf("stagewise p = %.6f\n", stage_p_z(2, 1.50, cz2, tt2)))
cat(sprintf("z-score   p = %.6f\n", zscore_p(1.50, cz2 * sqrt(tt2), tt2)))
cat(sprintf("naive one-sided p = %.6f\n", 1 - pnorm(1.50)))

cat("\n== Table 7.2 values for Example 7.1 ==\n")
cat(sprintf("naive %.6f | stagewise %.6f | B-value %.6f | z-score %.6f | MLE %.6f\n",
            1 - pnorm(z), stage_p(3, b, cc, tt), bvalue_p(b, cc, tt),
            zscore_p(z, cc, tt), mle_p(theta, cc, tt)))

cat("\n== BHAT naive p (Chapter 6 connection) ==\n")
cat(sprintf("naive one-sided p at Z=2.82: %.6f\n", 1 - pnorm(2.82)))
