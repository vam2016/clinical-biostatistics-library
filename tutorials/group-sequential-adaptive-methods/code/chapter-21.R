## Chapter 21 -- Multi-arm multi-stage trials
## Group Sequential and Adaptive Methods for Clinical Trials (2nd ed.)
## Base R + mvtnorm. Run: Rscript code/chapter-21.R
##
## All printed numbers are from this run.  The script verifies Tables 21.1-21.4,
## reproduces the power comparison and the selection-bias curve, and writes
## data/ch21-*.csv and assets/ch21-data.js for the interactive figures.

suppressPackageStartupMessages(library(mvtnorm))
set.seed(20261105)

## ------------------------------------------------------------------
## 0. Helpers
## ------------------------------------------------------------------
canon_corr <- function(K) outer(1:K, 1:K, function(a, b) sqrt(pmin(a, b) / pmax(a, b)))

## Dunnett: P(max Z_j <= c) for J equicorrelated normals, corr rho
dunnett_cdf <- function(c, J, rho) {
  if (J == 1) return(pnorm(c))
  integrate(function(x) dnorm(x) * pnorm((c - sqrt(rho) * x) / sqrt(1 - rho))^J,
            -Inf, Inf, rel.tol = 1e-10)$value
}
dunnett_c <- function(J, rho, alpha) {
  uniroot(function(c) 1 - dunnett_cdf(c, J, rho) - alpha,
          c(0, 10), tol = 1e-9)$root
}

## Bonferroni / O'Brien-Fleming constant for a two-sided K-stage test
obf_constant <- function(K, alpha) {
  R <- canon_corr(K); k <- 1:K
  tail_prob <- function(C) {
    b <- C * sqrt(K / k)
    1 - pmvnorm(lower = -b, upper = b, mean = rep(0, K), corr = R,
                algorithm = GenzBretz(abseps = 1e-10, maxpts = 2e6))[1]
  }
  uniroot(function(C) tail_prob(C) - alpha, c(0.5, 8), tol = 1e-8)$root
}

## Simes P-value
simes_p <- function(p) min(length(p) * sort(p) / seq_along(p))

## Dunnett P-value for an intersection of k hypotheses at maximum z
dunnett_p <- function(k, z, rho = 0.5) {
  if (k == 1) return(1 - pnorm(z))
  R <- matrix(rho, k, k); diag(R) <- 1
  1 - pmvnorm(upper = rep(z, k), mean = rep(0, k), corr = R,
              algorithm = GenzBretz(abseps = 1e-10, maxpts = 2e6))[1]
}

## ------------------------------------------------------------------
## 1. Table 21.2: Dunnett critical values
## ------------------------------------------------------------------
cat("== Table 21.2: C_D(J, 0.5, 0.025) ==\n")
tab2 <- data.frame(J = 1:6,
                   C = sapply(1:6, function(j) dunnett_c(j, 0.5, 0.025)))
print(tab2, digits = 4, row.names = FALSE)

## ------------------------------------------------------------------
## 2. Example 1: Bonferroni OBF constants
## ------------------------------------------------------------------
cat("\n== Example 1: O'Brien-Fleming constants for two-sided tests ==\n")
for (a in c(0.05, 0.05 / 3, 0.05 / 6))
  cat(sprintf("  C_B(5, %.6f) = %.4f\n", a, obf_constant(5, a)))

## ------------------------------------------------------------------
## 3. Verify Table 21.1 by simulation (selected rows)
## ------------------------------------------------------------------
sim_chi2 <- function(J, K, cvec, B = 1000000) {
  xbar <- matrix(0, B, J); hit <- logical(B)
  for (k in 1:K) {
    xbar <- xbar + matrix(rnorm(B * J), B, J)   # sigma^2 = 1, g = 1
    xk <- xbar / k
    S <- k * rowSums((xk - rowMeans(xk))^2)
    hit <- hit | (S >= cvec[k])
  }
  mean(hit)
}

cat("\n== Table 21.1: simulation check (B = 1000000) ==\n")
## J = 4, K = 5, p = 3
cat(sprintf("  J=4,K=5 Pocock c=10.44: %.4f\n",
            sim_chi2(4, 5, rep(10.44, 5))))
cat(sprintf("  J=4,K=5 OBF c_k=(5/k)8.06: %.4f\n",
            sim_chi2(4, 5, (5 / (1:5)) * 8.06)))
## J = 3, K = 5, p = 2
cat(sprintf("  J=3,K=5 Pocock c=8.35: %.4f\n",
            sim_chi2(3, 5, rep(8.35, 5))))
cat(sprintf("  J=3,K=5 OBF c_k=(5/k)6.27: %.4f\n",
            sim_chi2(3, 5, (5 / (1:5)) * 6.27)))

## ------------------------------------------------------------------
## 4. Example 2: Table 21.3 and Table 21.4
## ------------------------------------------------------------------
z <- c(2.70, 2.35, 2.08, -0.55)
cat("\n== Example 2: step-down Dunnett ==\n")
cat(sprintf("  C_D(4,.5,.025)=%.4f, C_D(3)=%.4f, C_D(2)=%.4f, C_D(1)=%.4f\n",
            dunnett_c(4, .5, .025), dunnett_c(3, .5, .025),
            dunnett_c(2, .5, .025), dunnett_c(1, .5, .025)))

subsets <- list(H1 = 1, H2 = 2, H3 = 3, H4 = 4,
                H12 = c(1, 2), H13 = c(1, 3), H14 = c(1, 4),
                H23 = c(2, 3), H24 = c(2, 4), H34 = c(3, 4),
                H123 = 1:3, H124 = c(1, 2, 4), H134 = c(1, 3, 4),
                H234 = 2:4, H1234 = 1:4)
pd <- sapply(subsets, function(I) dunnett_p(length(I), max(z[I])))
ps <- sapply(subsets, function(I) simes_p(pnorm(-z[I])))
cat("\n== Table 21.3: Dunnett and Simes intersection P-values ==\n")
print(data.frame(I = names(subsets), Dunnett = round(pd, 4),
                 Simes = round(ps, 4)), row.names = FALSE)

## Adjusted P-values: max over all supersets containing j
adj <- sapply(1:4, function(j) {
  js <- names(subsets)[sapply(subsets, function(I) j %in% I)]
  max(pd[js])
})
adj_s <- sapply(1:4, function(j) {
  js <- names(subsets)[sapply(subsets, function(I) j %in% I)]
  max(ps[js])
})
cat("\n== Table 21.4: adjusted P-values ==\n")
print(data.frame(H = 1:4, P = round(pnorm(-z), 4),
                 Dunnett = round(adj, 4), Simes = round(adj_s, 4)),
      row.names = FALSE)

## ------------------------------------------------------------------
## 5. Power comparison at a fixed sample size
## ------------------------------------------------------------------
R4 <- matrix(0.5, 4, 4); diag(R4) <- 1
dunnett_power <- function(theta, n, alpha = 0.05) {
  cc <- dunnett_c(4, 0.5, alpha / 2)
  mu <- theta * sqrt(n / 2)
  2 - pmvnorm(upper = rep(cc, 4), mean = mu, corr = R4,
              algorithm = GenzBretz(abseps = 1e-9, maxpts = 2e6))[1] -
      pmvnorm(lower = rep(-cc, 4), mean = mu, corr = R4,
              algorithm = GenzBretz(abseps = 1e-9, maxpts = 2e6))[1]
}
bonf_power <- function(theta, n, alpha = 0.05) {
  cc <- qnorm(1 - alpha / (2 * 4))
  mu <- theta * sqrt(n / 2)
  2 - pmvnorm(upper = rep(cc, 4), mean = mu, corr = R4,
              algorithm = GenzBretz(abseps = 1e-9, maxpts = 2e6))[1] -
      pmvnorm(lower = rep(-cc, 4), mean = mu, corr = R4,
              algorithm = GenzBretz(abseps = 1e-9, maxpts = 2e6))[1]
}
global_power <- function(theta, n, alpha = 0.05) {
  ncp <- n * sum((theta - mean(theta))^2)
  pchisq(qchisq(1 - alpha, 3), 3, ncp = ncp, lower.tail = FALSE)
}
trend_power <- function(theta, n, d = 1:4, alpha = 0.05) {
  w <- d - mean(d)
  mu <- sqrt(n) * sum(w * theta) / sqrt(sum(w^2))
  pnorm(-qnorm(1 - alpha / 2) - mu) + 1 - pnorm(qnorm(1 - alpha / 2) - mu)
}

lin <- c(0, 1/3, 2/3, 1)
n_lin <- uniroot(function(n) global_power(lin, n) - 0.8, c(5, 100))$root
n_use <- ceiling(n_lin)
cat(sprintf("\n== Power comparison: n per arm = %d (global chi-square 80%% at delta=1, linear) ==\n",
            n_use))

patterns <- list(single = c(0, 0, 0, 1),
                 linear = c(0, 1/3, 2/3, 1),
                 three  = c(0, 1, 1, 1))
dgrid <- seq(0, 1.5, by = 0.05)
power <- lapply(patterns, function(pat) {
  data.frame(delta = dgrid,
             global = sapply(dgrid, function(d) global_power(d * pat, n_use)),
             trend  = sapply(dgrid, function(d) trend_power(d * pat, n_use)),
             dunnett = sapply(dgrid, function(d) dunnett_power(d * pat, n_use)),
             bonf = sapply(dgrid, function(d) bonf_power(d * pat, n_use)))
})
cat("Power at delta = 1:\n")
for (nm in names(power))
  cat(sprintf("  %-7s global %.3f  trend %.3f  Dunnett %.3f  Bonferroni %.3f\n",
              nm, power[[nm]]$global[power[[nm]]$delta == 1],
              power[[nm]]$trend[power[[nm]]$delta == 1],
              power[[nm]]$dunnett[power[[nm]]$delta == 1],
              power[[nm]]$bonf[power[[nm]]$delta == 1]))

## ------------------------------------------------------------------
## 6. Selection bias: keep-the-winner design
## ------------------------------------------------------------------
## Two analyses: select the best arm at information fraction t, test the
## selected arm at the final analysis.  Under the global null the joint
## distribution is: Z1 ~ N(0,R), Z2 = sqrt(t) Z1 + sqrt(1-t) W, W ~ N(0,R).
B <- 400000
L <- chol(R4)
Z1 <- matrix(rnorm(B * 4), B, 4) %*% L
W  <- matrix(rnorm(B * 4), B, 4) %*% L
tgrid <- seq(0.1, 1, by = 0.05)
sel <- max.col(Z1, ties.method = "first")
cd <- dunnett_c(4, 0.5, 0.025)
res <- data.frame(t = tgrid, naive = NA, dunnett = NA, bstar = NA,
                  bonf = NA)
for (i in seq_along(tgrid)) {
  tt <- tgrid[i]
  Z2 <- sqrt(tt) * Z1 + sqrt(1 - tt) * W
  zsel <- Z2[cbind(seq_len(B), sel)]
  res$naive[i] <- mean(zsel >= 1.96)
  res$dunnett[i] <- mean(zsel >= cd)
  res$bstar[i] <- as.numeric(quantile(zsel, 0.975, type = 1))
  res$bonf[i] <- mean(zsel >= qnorm(1 - 0.05 / (2 * 4)))
}
cat("\n== Selection bias: selected-arm final test, global null ==\n")
print(res, digits = 4, row.names = FALSE)
cat(sprintf("At t=1 the 97.5%% quantile is %.4f (Dunnett C_D = %.4f)\n",
            res$bstar[res$t == 1], cd))

## ------------------------------------------------------------------
## 7. Export data for the interactive figures
## ------------------------------------------------------------------
dir.create("data", showWarnings = FALSE)
dir.create("assets", showWarnings = FALSE)
write.csv(tab2, "data/ch21-dunnett-table.csv", row.names = FALSE)
write.csv(do.call(rbind, lapply(names(power), function(nm)
  cbind(pattern = nm, power[[nm]]))), "data/ch21-power.csv", row.names = FALSE)
write.csv(res, "data/ch21-selection.csv", row.names = FALSE)

js <- c(
  "/* Generated by code/chapter-21.R -- do not edit by hand. */",
  "window.CH21 = {",
  "  dunnettTable: [",
  paste0("    ", sprintf("[%d, %.4f]", tab2$J, tab2$C), collapse = ",\n"),
  "  ],",
  "  power: {",
  paste(vapply(names(power), function(nm) {
    p <- power[[nm]]
    paste0("    ", nm, ": {",
           "delta: [", paste(sprintf("%.2f", dgrid), collapse = ", "), "], ",
           "global: [", paste(sprintf("%.4f", p$global), collapse = ", "), "], ",
           "trend: [", paste(sprintf("%.4f", p$trend), collapse = ", "), "], ",
           "dunnett: [", paste(sprintf("%.4f", p$dunnett), collapse = ", "), "], ",
           "bonf: [", paste(sprintf("%.4f", p$bonf), collapse = ", "), "]}")
  }, character(1)), collapse = ",\n"),
  "  },",
  "  selection: {",
  paste0("    t: [", paste(sprintf("%.2f", res$t), collapse = ", "), "],"),
  paste0("    naive: [", paste(sprintf("%.4f", res$naive), collapse = ", "), "],"),
  paste0("    dunnett: [", paste(sprintf("%.4f", res$dunnett), collapse = ", "), "],"),
  paste0("    bstar: [", paste(sprintf("%.4f", res$bstar), collapse = ", "), "],"),
  paste0("    bonf: [", paste(sprintf("%.4f", res$bonf), collapse = ", "), "]"),
  "  },",
  paste0("  nUse: ", n_use),
  "};"
)
writeLines(js, "assets/ch21-data.js")
cat("\nWrote data/ch21-*.csv and assets/ch21-data.js\n")
