# Chapter 8: options when Brownian motion does not hold
# Verifies the nominal p-value approach, inverse normal method, permutation
# examples, binary hypergeometric example, and Bonferroni conservatism.

S <- function(t) outer(t, t, function(a, b) sqrt(pmin(a, b) / pmax(a, b)))
alg <- mvtnorm::GenzBretz(abseps = 1e-9, releps = 1e-9, maxpts = 2e6)

# P(no upper crossing) for z-scale boundaries.
nocross <- function(tt, upper) {
  if (length(tt) == 1) return(pnorm(upper))
  mvtnorm::pmvnorm(upper = upper, corr = S(tt), algorithm = alg)[1]
}

# P(no crossing of a symmetric two-sided boundary).
nocross2 <- function(tt, bound) {
  if (length(tt) == 1) return(pnorm(bound) - pnorm(-bound))
  mvtnorm::pmvnorm(lower = -bound, upper = bound, corr = S(tt), algorithm = alg)[1]
}

# Power for z-scale boundaries and drift theta: mean of Z(t) is theta * sqrt(t).
power_z <- function(tt, upper, theta) {
  if (length(tt) == 1) return(pnorm(upper - theta * sqrt(tt)))
  1 - mvtnorm::pmvnorm(upper = upper, mean = theta * sqrt(tt),
                       corr = S(tt), algorithm = alg)[1]
}

cat("== 8.1 Six-look OBF boundaries and nominal p-values ==\n")
cz <- c(5.029, 3.556, 2.903, 2.514, 2.249, 2.053)
print(data.frame(z = cz, nominal_p = 2 * (1 - pnorm(cz))), digits = 6)

cat("\n== 8.1 t-score boundaries for m = 3 per arm between looks ==\n")
df <- 2 * (3 * (1:6) - 1)
tb <- qt(1 - (2 * (1 - pnorm(cz))) / 2, df)
print(data.frame(look = 1:6, df = df, t_boundary = tb), digits = 6)

cat("\n== 8.1 Approximate power from t boundaries, drift 3.333 ==\n")
tt6 <- (1:6) / 6
cat(sprintf("power = %.6f (book .89060)\n",
            power_z(tt6, c(9.9, 5.244, 3.395, 2.741, 2.377, 2.135), 3.333)))

cat("\n== 8.1 Inverse normal example ==\n")
tt3 <- c(.287, .603, 1)
a3 <- .05 * tt3
c1 <- qnorm(1 - a3[1] / 2)
f2 <- function(c2) {
  nocross2(tt3[1:2], c(c1, c2)) - (1 - a3[2])
}
c2 <- uniroot(f2, c(1.5, 4))$root
f3 <- function(c3) nocross2(tt3, c(c1, c2, c3)) - (1 - a3[3])
c3 <- uniroot(f3, c(1.5, 4))$root
cat(sprintf("boundaries: %.4f %.4f %.4f (book 2.447, 2.33, 2.18)\n", c1, c2, c3))
Z2 <- sqrt(.4762) * 1.080 + sqrt(.5238) * 1.645
Z3 <- sqrt(.2883) * 1.080 + sqrt(.3171) * 1.645 + sqrt(.3946) * 2.878
cat(sprintf("Z(t2) = %.4f (book 1.936); Z(t3) = %.4f (book 3.314)\n", Z2, Z3))

cat("\n== 8.2.1 Continuous permutation example ==\n")
x <- c(-10, -8, -6, -4, -4, -3, -2, -1, -1, 0, 1)
S1 <- colSums(matrix(x[combn(11, 5)], nrow = 5))
cat(sprintf("first stage: %d permutations, S range %d to %d\n",
            length(S1), min(S1), max(S1)))
cat(sprintf("P(S = -32 or -3) = %.6f (book .0043)\n", mean(S1 %in% c(-32, -3))))
cat(sprintf("two-sided p at S = -28: %.6f\n",
            2 * min(mean(S1 <= -28), mean(S1 >= -28))))

z2 <- c(-7, -6, -4, -1, 0, 3, -9, -7, -6, -3, 0, 1, 3)
S2 <- colSums(matrix(z2[combn(13, 7)], nrow = 7))
u1 <- sort(unique(S1)); u2 <- sort(unique(S2))
p1 <- sapply(u1, function(v) mean(S1 == v))
p2 <- sapply(u2, function(v) mean(S2 == v))
g <- expand.grid(S1 = u1, S2 = u2)
g$p <- p1[match(g$S1, u1)] * p2[match(g$S2, u2)]
g$total <- g$S1 + g$S2
mid <- g$S1 > -32 & g$S1 < -3
cat(sprintf("joint permutations = %d\n", length(S1) * length(S2)))
cat(sprintf("P(mid, total <= -55) = %.6f (book .0251)\n", sum(g$p[mid & g$total <= -55])))
cat(sprintf("P(mid, total >= -18) = %.6f (book .0225)\n", sum(g$p[mid & g$total >= -18])))
cat(sprintf("P(mid, total <= -56) = %.6f (book .0190)\n", sum(g$p[mid & g$total <= -56])))
pstage <- 2 * (p1[u1 == -32] + sum(g$p[mid & g$total <= -49]))
cat(sprintf("stagewise two-sided p at total = -49: %.6f (book .20)\n", pstage))

cat("\n== 8.2.2 Binary permutation example ==\n")
x1 <- 0:6; p1b <- dhyper(x1, 13, 15, 6)
x2 <- 0:6; p2b <- dhyper(x2, 19, 17, 6)
x3 <- 0:4; p3b <- dhyper(x3, 15, 15, 4)
cat(sprintf("P(X1 = 6) = %.6f (book .005)\n", p1b[7]))
f2 <- function(c) sum(outer(x1, x2, function(i, j)
  p1b[i + 1] * p2b[j + 1] * (i + j >= c)))
f3 <- function(c) {
  s <- 0
  for (i in x1) for (j in x2) for (k in x3)
    if (i + j >= 11 || i + j + k >= c)
      s <- s + p1b[i + 1] * p2b[j + 1] * p3b[k + 1]
  s
}
cat(sprintf("c2 = 11: %.6f (book .0012); c2 = 10: %.6f (book .0104)\n",
            f2(11), f2(10)))
cat(sprintf("c3 = 12: %.6f (book .0253); c3 = 13: %.6f (book .006)\n",
            f3(12), f3(13)))
pn <- 0
for (i in x1) for (j in x2) for (k in x3)
  if (i + j <= 10 && i + j + k >= 14)
    pn <- pn + p1b[i + 1] * p2b[j + 1] * p3b[k + 1]
cat(sprintf("stagewise p = %.6f (book .0017)\n", f2(11) + pn))

# Noncentral hypergeometric conditional distribution.
nc <- function(x, m, n, k, lam) {
  choose(m, x) * choose(n, k - x) * lam^x /
    sum(choose(m, 0:k) * choose(n, k - (0:k)) * lam^(0:k))
}
ci_fun <- function(lam) {
  q1 <- nc(x1, 13, 15, 6, lam)
  q2 <- nc(x2, 19, 17, 6, lam)
  q3 <- nc(x3, 15, 15, 4, lam)
  s <- 0
  for (i in x1) for (j in x2) for (k in x3)
    if (i + j >= 11 || (i + j <= 10 && i + j + k >= 14))
      s <- s + q1[i + 1] * q2[j + 1] * q3[k + 1]
  s
}
cat(sprintf("odds-ratio lower confidence bound: %.4f (book 1.79)\n",
            uniroot(function(l) ci_fun(l) - .025, c(1, 3))$root))

cat("\n== 8.3 Bonferroni with spending functions (one-sided alpha = .025) ==\n")
obf_spend <- function(t, alpha = .025) 2 * (1 - pnorm(qnorm(1 - alpha / 2) / sqrt(t)))
poc_spend <- function(t, alpha = .025) alpha * log(1 + (exp(1) - 1) * t)
std_bounds <- function(tt, cum_spend) {
  k <- length(tt); b <- numeric(k)
  for (j in 1:k) {
    f <- function(x) { bb <- b; bb[j] <- x; nocross(tt[1:j], bb[1:j]) - (1 - cum_spend[j]) }
    b[j] <- uniroot(f, c(0.3, 9))$root
  }
  b
}
for (type in c("OBF", "Pocock")) {
  cat("--", type, "--\n")
  for (k in 2:10) {
    tt <- (1:k) / k
    sp <- if (type == "OBF") obf_spend(tt) else poc_spend(tt)
    inc <- diff(c(0, sp))
    b <- std_bounds(tt, sp)
    drift <- uniroot(function(d) power_z(tt, b, d) - .90, c(0, 8))$root
    cb <- qnorm(1 - inc)
    err <- 1 - nocross(tt, cb)
    pw <- power_z(tt, cb, drift)
    cat(sprintf("k=%2d  type1=%.3f  power=%.3f\n", k, err, pw))
  }
}

cat("\n== 8.1 Simulation check, m = 2 per arm between six looks ==\n")
set.seed(20261103)
obf_b <- c(5.029, 3.556, 2.903, 2.514, 2.249, 2.053)
poc_b <- 2.453193
B <- 100000
rej <- c(OF = 0, Pocock = 0, OF_nominal = 0, Pocock_nominal = 0)
nom <- 2 * (1 - pnorm(obf_b))
for (b in 1:B) {
  x <- matrix(rnorm(24), nrow = 2)  # 12 per arm at the end
  zz <- numeric(6); pv <- numeric(6)
  for (j in 1:6) {
    nc <- 2 * j
    fit <- t.test(x[2, 1:nc], x[1, 1:nc], var.equal = TRUE)
    zz[j] <- fit$statistic
    pv[j] <- 2 * fit$p.value
  }
  rej["OF"] <- rej["OF"] + any(zz >= obf_b)
  rej["Pocock"] <- rej["Pocock"] + any(zz >= poc_b)
  rej["OF_nominal"] <- rej["OF_nominal"] + any(pv <= nom)
  rej["Pocock_nominal"] <- rej["Pocock_nominal"] +
    any(pv <= 2 * (1 - pnorm(poc_b)))
}
print(rej / B)
