# Chapter 5: spending functions and boundary computation
# One-tailed alpha = .025 throughout, unless noted.
alpha <- .025
z2 <- qnorm(1 - alpha/2)  # z_{alpha/2} = z_.0125 = 2.2414

S <- function(t) outer(t, t, function(a, b) sqrt(pmin(a, b)/pmax(a, b)))
alg <- mvtnorm::GenzBretz(abseps = 1e-9, releps = 1e-9, maxpts = 4e6)

spend_obf <- function(t) 2 * (1 - pnorm(z2 / sqrt(t)))
spend_lin <- function(t) alpha * t
spend_poc <- function(t) alpha * log(1 + (exp(1) - 1) * t)

# Sequentially solve upper boundaries c_j such that
# Pr(no crossing through t_j) = 1 - alpha*(t_j).
bound <- function(t, spend) {
  k <- length(t); c <- numeric(k)
  for (j in seq_len(k)) {
    target <- 1 - spend(t[j])
    if (j == 1) {
      c[j] <- qnorm(target)
    } else {
      f <- function(x) {
        mvtnorm::pmvnorm(upper = c(c[seq_len(j - 1)], x),
                         corr = S(t[seq_len(j)]), algorithm = alg)[1] - target
      }
      c[j] <- uniroot(f, c(1, 12))$root
    }
  }
  c
}

cat("== Table 5.3: t = .20, .50, 1 ==\n")
tt <- c(.20, .50, 1)
for (nm in c("OBF-like", "Linear", "Pocock-like")) {
  sp <- switch(nm, "OBF-like" = spend_obf, "Linear" = spend_lin, "Pocock-like" = spend_poc)
  cat(sprintf("%-12s %s\n", nm, paste(sprintf("%.3f", bound(tt, sp)), collapse = " ")))
}

cat("\n== Calendar-fraction example ==\n")
cat(sprintf("alpha1*(1/6) = %.3e; c1 = %.3f\n", spend_obf(1/6), qnorm(1 - spend_obf(1/6))))
# c2 at t = .60 given c1 = 5.36 at t = .25, cumulative alpha = .0001
f2 <- function(x) mvtnorm::pmvnorm(upper = c(5.36, x), corr = S(c(.25, .60)), algorithm = alg)[1] - (1 - .0001)
cat(sprintf("c2 = %.3f\n", uniroot(f2, c(1, 8))$root))
# c3 at t = 1 given c1,c2, cumulative alpha = .025
c2 <- uniroot(f2, c(1, 8))$root
f3 <- function(x) mvtnorm::pmvnorm(upper = c(5.36, c2, x), corr = S(c(.25, .60, 1)), algorithm = alg)[1] - (1 - .025)
cat(sprintf("c3 = %.3f\n", uniroot(f3, c(1, 5))$root))

cat("\n== Table 5.4: first three at .20, .40, .60 ==\n")
for (t4 in c(.61, .601, .6001)) {
  tt4 <- c(.20, .40, .60, t4)
  cat(sprintf("t4=%.4f\n", t4))
  for (nm in c("OBF-like", "Linear", "Pocock-like")) {
    sp <- switch(nm, "OBF-like" = spend_obf, "Linear" = spend_lin, "Pocock-like" = spend_poc)
    cat(sprintf("  %-12s %s\n", nm, paste(sprintf("%.3f", bound(tt4, sp)), collapse = " ")))
  }
}

cat("\n== Table 5.1: cumulative alpha, OBF 4 vs 8 looks ==\n")
obf_cum <- function(k, a) {
  t <- seq_len(k)/k
  b <- a / sqrt(t)
  1 - mvtnorm::pmvnorm(upper = b, corr = S(t), algorithm = alg)[1]
}
for (k in c(4, 8)) {
  a <- uniroot(function(a) obf_cum(k, a) - .025, c(1.8, 3))$root
  cat(sprintf("k=%d a=%.4f cum=%s\n", k, a,
              paste(sprintf("%.4f", sapply(seq_len(k), function(j) {
                tt <- seq_len(j)/k
                b <- a/sqrt(tt)
                if (j == 1) 2 * pnorm(-b) else
                  1 - mvtnorm::pmvnorm(upper = b, corr = S(tt), algorithm = alg)[1]
              })), collapse = " ")))
}

cat("\n== Spending values at selected t ==\n")
for (t in c(.2, .5, 1)) {
  cat(sprintf("t=%.2f OBF %.5f Linear %.5f Pocock %.5f\n", t,
              spend_obf(t), spend_lin(t), spend_poc(t)))
}
