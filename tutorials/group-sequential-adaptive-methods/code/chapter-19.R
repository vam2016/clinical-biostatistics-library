## Chapter 19 -- Multivariate endpoints
## Group Sequential and Adaptive Methods for Clinical Trials (2nd ed.)
## Base R + mvtnorm. Run: Rscript code/chapter-19.R

suppressPackageStartupMessages(library(mvtnorm))

## ------------------------------------------------------------------
## 1. Bonferroni constants: Tables 19.1 and 19.2
## ------------------------------------------------------------------
canon_corr <- function(K) {
  outer(1:K, 1:K, function(a, b) sqrt(pmin(a, b) / pmax(a, b)))
}

gs_const <- function(K, alpha, type = c("OBF", "Pocock")) {
  type <- match.arg(type)
  R <- canon_corr(K)
  upper <- if (type == "OBF") function(c) c * sqrt(K / (1:K)) else function(c) rep(c, K)
  tail <- function(c) {
    b <- upper(c)
    1 - pmvnorm(lower = -b, upper = b, mean = rep(0, K), corr = R,
                algorithm = GenzBretz(abseps = 1e-11, maxpts = 2e6))[1]
  }
  uniroot(function(c) tail(c) - alpha, c(1, 8), tol = 1e-6)$root
}

cat("== Group sequential constants for Bonferroni ==")
for (p in c(1:6, 10)) {
  a <- 0.05 / p
  cat(sprintf("\np=%2d alpha/p=%.5f: Pocock=%.4f  OBF=%.4f", p, a,
              gs_const(4, a, "Pocock"), gs_const(4, a, "OBF")))
}
cat("\n")

## Example: K=4, p=3, OBF
K <- 4; p <- 3; alpha <- 0.05
CB <- gs_const(K, alpha / p, "OBF")
ck <- CB * sqrt(K / (1:K))
ak <- 2 * (1 - pnorm(ck))
cat(sprintf("OBF C_B(4,0.05/3)=%.4f\n", CB))
cat("c_k:", sprintf("%.3f", ck), "\n")
cat("alpha_k:", sprintf("%.7f", ak), "\n")

## ------------------------------------------------------------------
## 2. Hotelling example: Table 19.3
## ------------------------------------------------------------------
tlist <- list(
  c(2.01, 1.92, 1.39),
  c(1.86, 2.00, 1.55),
  c(1.89, 2.15, 1.53),
  c(1.92, 1.93, 1.74)
)
Slist <- list(
  matrix(c(1, .20, .02, .20, 1, .03, .02, .03, 1), 3, 3),
  matrix(c(1, .21, .03, .21, 1, .05, .03, .05, 1), 3, 3),
  matrix(c(1, .17, .02, .17, 1, .04, .02, .04, 1), 3, 3),
  matrix(c(1, .12, .02, .12, 1, .03, .02, .03, 1), 3, 3)
)
nu <- c(12, 25, 35, 48)
T2 <- numeric(4); Fst <- numeric(4); pF <- numeric(4)
for (k in 1:4) {
  T2[k] <- as.numeric(t(tlist[[k]]) %*% solve(Slist[[k]]) %*% tlist[[k]])
  Fst[k] <- T2[k] * (nu[k] - p + 1) / (p * nu[k])
  pF[k] <- pf(Fst[k], p, nu[k] - p + 1, lower.tail = FALSE)
}
cat("\n== Hotelling T^2 example ==\n")
cat("T2:", sprintf("%.3f", T2), "\n")
cat("F :", sprintf("%.3f", Fst), "\n")
cat("p :", sprintf("%.4f", pF), "\n")

## O'Brien GLS with J=(1,1,1)
J <- rep(1, p)
Zgls <- numeric(4); pG <- numeric(4)
for (k in 1:4) {
  Si <- solve(Slist[[k]])
  Zgls[k] <- as.numeric(t(J) %*% Si %*% tlist[[k]] / sqrt(t(J) %*% Si %*% J))
  pG[k] <- 2 * pt(-abs(Zgls[k]), nu[k])
}
cat("\n== O'Brien GLS example ==\n")
cat("Z:", sprintf("%.3f", Zgls), "\n")
cat("p:", sprintf("%.4f", pG), "\n")

## Modified example with second component negated at every analysis
Zmod <- numeric(4)
for (k in 1:4) {
  tt <- tlist[[k]]; tt[2] <- -tt[2]
  Si <- solve(Slist[[k]])
  Zmod[k] <- as.numeric(t(J) %*% Si %*% tt / sqrt(t(J) %*% Si %*% J))
}
cat("modified Z:", sprintf("%.3f", Zmod), "\n")

## Alternative t3 with second component negative
t3m <- c(1.89, -2.15, 1.53)
T2m <- as.numeric(t(t3m) %*% solve(Slist[[3]]) %*% t3m)
Fm <- T2m * (nu[3] - p + 1) / (p * nu[3])
pm <- pf(Fm, p, nu[3] - p + 1, lower.tail = FALSE)
cat(sprintf("modified t3: T2=%.3f F=%.3f p=%.4f\n", T2m, Fm, pm))

## Bonferroni comparison: max |t| and nominal p
maxabs <- sapply(tlist, function(x) max(abs(x)))
pbonf <- 2 * pt(-maxabs, nu)
cat("max|t|:", sprintf("%.2f", maxabs), " nominal p:",
    sprintf("%.3f", pbonf), "\n")

## ------------------------------------------------------------------
## 3. Power of co-primary, Bonferroni and GLS tests (p=2)
## ------------------------------------------------------------------
## One-sided alpha=0.025; standardize information to 1 per endpoint.
## delta is chosen so a single endpoint has power 0.9 at alpha=0.025.
alpha1 <- 0.025
z1 <- qnorm(1 - alpha1); z2 <- qnorm(0.9)
delta <- z1 + z2
rho <- c(0, 0.2, 0.5, 0.8, 0.95)
res <- data.frame(rho = rho, single = NA, both = NA, bonf = NA, gls = NA,
                  n_mult = NA)
for (i in seq_along(rho)) {
  R <- matrix(c(1, rho[i], rho[i], 1), 2, 2)
  mu <- c(delta, delta)
  ## Co-primary: both one-sided p-values below 0.025
  res$both[i] <- pmvnorm(lower = c(z1, z1), upper = c(Inf, Inf),
                         mean = mu, corr = R)[1]
  ## Bonferroni: at least one endpoint below 0.0125
  cB <- qnorm(1 - alpha1 / 2)
  res$bonf[i] <- 1 - pmvnorm(upper = c(cB, cB), mean = mu, corr = R)[1]
  ## GLS: J'Sigma^{-1}Z / sqrt(J'Sigma^{-1}J)
  Si <- solve(R); J <- c(1, 1)
  sdG <- sqrt(as.numeric(t(J) %*% Si %*% J))
  meanG <- as.numeric(t(J) %*% Si %*% mu) / sdG
  res$gls[i] <- pnorm(meanG - z1)
  ## Sample size multiplier for co-primary to regain 0.9
  f <- function(d) {
    pmvnorm(lower = c(z1, z1), upper = c(Inf, Inf),
            mean = c(d, d), corr = R)[1] - 0.9
  }
  dstar <- uniroot(f, c(0, 8))$root
  res$n_mult[i] <- (dstar / delta)^2
}
res$single <- pnorm(delta - z1)
cat("\n== Co-primary vs Bonferroni vs GLS (p=2, one-sided alpha=.025) ==\n")
print(res, digits = 3, row.names = FALSE)

## ------------------------------------------------------------------
## 4. Small simulation check of the O'Brien GLS null distribution
## ------------------------------------------------------------------
set.seed(20261105)
B <- 200000
R <- matrix(c(1, .3, .3, 1), 2, 2)
L <- chol(R)
z <- matrix(rnorm(B * 2), B, 2) %*% L
J <- c(1, 1); Si <- solve(R)
sdG <- sqrt(as.numeric(t(J) %*% Si %*% J))
g <- as.numeric(z %*% Si %*% J) / sdG
cat(sprintf("\nGLS null simulation: mean=%.4f var=%.4f P(|Z|>1.96)=%.4f\n",
            mean(g), var(g), mean(abs(g) > 1.96)))
