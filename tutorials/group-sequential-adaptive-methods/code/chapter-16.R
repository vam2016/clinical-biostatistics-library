## Chapter 16 -- Binary data
## Group Sequential and Adaptive Methods for Clinical Trials (2nd ed.)
## Base R only. Run: Rscript code/chapter-16.R

## ------------------------------------------------------------------
## 1. Exact operating characteristics for a single Bernoulli probability
## ------------------------------------------------------------------

## boundaries are on the S scale; use -1 / +Inf for absent boundaries
oc_binom <- function(m, a, b, p, two.sided = TRUE) {
  K <- length(m); n <- cumsum(m)
  C <- vector("list", K)
  C[[1]] <- dbinom(0:m[1], m[1], p)
  rL <- rU <- numeric(K)
  rL[1] <- sum(C[[1]][seq_len(a[1] + 1)])
  rU[1] <- sum(C[[1]][seq(from = b[1] + 1, to = m[1] + 1)])
  if (K >= 2) for (k in 2:K) {
    prev <- C[[k - 1]]
    lo <- max(0, a[k - 1] + 1); hi <- min(n[k - 1], b[k - 1] - 1)
    keep <- rep(0, n[k - 1] + 1)
    if (hi >= lo) keep[(lo:hi) + 1] <- prev[(lo:hi) + 1]
    y <- 0:n[k]
    cy <- numeric(length(y))
    for (idx in seq_along(y)) {
      jlo <- max(lo, y[idx] - m[k]); jhi <- min(hi, y[idx])
      if (jhi >= jlo) {
        jj <- jlo:jhi
        cy[idx] <- sum(keep[jj + 1] * dbinom(y[idx] - jj, m[k], p))
      }
    }
    C[[k]] <- cy
    rL[k] <- sum(cy[seq_len(a[k] + 1)])
    rU[k] <- sum(cy[seq(from = b[k] + 1, to = n[k] + 1)])
  }
  stop_pr <- rU + if (two.sided) rL else 0
  asn <- sum(n[-K] * stop_pr[-K]) + n[K] * (1 - sum(stop_pr[-K]))
  list(power = sum(stop_pr), asn = asn, C = C, rL = rL, rU = rU)
}

cat("== 16.1.2 example: K=4, m=19, Pocock Z-boundary 2.361 ==\n")
m <- rep(19, 4)
a <- c(6, 15, 25, 35); b <- c(17, 30, 43, 56)
for (p in c(0.4, 0.6, 0.8)) {
  o <- oc_binom(m, a, b, p)
  cat(sprintf("p=%.1f  power=%.4f  ASN=%.2f\n", p, o$power, o$asn))
}

cat("\n== Table 16.1: Fleming two- and three-stage one-sided plans ==\n")
plans <- list(
  list(id = 1, m = c(20, 20), a = c(0, 4),  b = c(4, 5),  p0 = .05, pA = .2),
  list(id = 2, m = c(20, 15), a = c(2, 6),  b = c(6, 7),  p0 = .10, pA = .3),
  list(id = 3, m = c(25, 20), a = c(5, 13), b = c(10, 14), p0 = .20, pA = .4),
  list(id = 4, m = c(25, 25), a = c(7, 20), b = c(14, 21), p0 = .30, pA = .5),
  list(id = 5, m = c(15, 15, 10), a = c(-1, 2, 4), b = c(4, 5, 5), p0 = .05, pA = .2),
  list(id = 6, m = c(15, 10, 10), a = c(0, 3, 6),  b = c(5, 6, 7), p0 = .10, pA = .3),
  list(id = 7, m = c(15, 15, 15), a = c(1, 7, 13), b = c(8, 11, 14), p0 = .20, pA = .4),
  list(id = 8, m = c(20, 15, 15), a = c(5, 12, 20), b = c(12, 17, 21), p0 = .30, pA = .5)
)
cat(sprintf("%4s %8s %8s %10s %10s %8s %8s\n",
            "plan", "typeI", "power", "ASN(p0)", "ASN(pA)", "bookI", "bookP"))
book <- data.frame(id = 1:8, I = c(.052,.053,.055,.048,.046,.063,.057,.049),
                   P = c(.922,.920,.909,.894,.913,.929,.907,.887))
for (pl in plans) {
  o0 <- oc_binom(pl$m, pl$a, pl$b, pl$p0, two.sided = FALSE)
  oA <- oc_binom(pl$m, pl$a, pl$b, pl$pA, two.sided = FALSE)
  cat(sprintf("%4d %8.4f %8.4f %10.2f %10.2f %8.3f %8.3f\n", pl$id,
              o0$power, oA$power, o0$asn, oA$asn,
              book$I[pl$id], book$P[pl$id]))
}

cat("\n== Exact RCI for p, plan 6: error spending (0.0333, 0.0334, 0.0333) ==\n")
## boundaries a_k(p0), b_k(p0) from error spending at each p0
rci_bounds <- function(p0, m, pi, two.sided = TRUE) {
  K <- length(m); n <- cumsum(m)
  a <- b <- integer(K)
  Cprev <- dbinom(0:m[1], m[1], p0)
  cum <- cumsum(Cprev)
  a[1] <- if (any(cum <= pi[1] / 2)) max(which(cum <= pi[1] / 2)) - 1 else -1
  upper <- rev(cumsum(rev(Cprev)))
  b[1] <- if (any(upper <= pi[1] / 2)) min(which(upper <= pi[1] / 2)) - 1 else m[1] + 1
  if (K >= 2) for (k in 2:K) {
    lo <- a[k - 1] + 1; hi <- b[k - 1] - 1
    keep <- rep(0, n[k - 1] + 1)
    if (hi >= lo) keep[(lo:hi) + 1] <- Cprev[(lo:hi) + 1]
    y <- 0:n[k]; cy <- numeric(length(y))
    for (idx in seq_along(y)) {
      jlo <- max(lo, y[idx] - m[k]); jhi <- min(hi, y[idx])
      if (jhi >= jlo) {
        jj <- jlo:jhi
        cy[idx] <- sum(keep[jj + 1] * dbinom(y[idx] - jj, m[k], p0))
      }
    }
    Cprev <- cy
    cum <- cumsum(cy)
    upper <- rev(cumsum(rev(cy)))
    a[k] <- if (any(cum <= pi[k] / 2)) max(which(cum <= pi[k] / 2)) - 1 else -1
    b[k] <- if (any(upper <= pi[k] / 2)) min(which(upper <= pi[k] / 2)) - 1 else n[k] + 1
  }
  list(a = a, b = b)
}

p0grid <- seq(0.0005, 0.9995, by = 0.001)
pi6 <- c(0.0333, 0.0334, 0.0333)
rci_plan6 <- function(sk, k) {
  inside <- logical(length(p0grid))
  for (i in seq_along(p0grid)) {
    bd <- rci_bounds(p0grid[i], c(15, 10, 10), pi6)
    inside[i] <- sk[k] > bd$a[k] & sk[k] < bd$b[k]
  }
  if (!any(inside)) return(c(NA, NA))
  range(p0grid[inside])
}
cat("stage 1, S=0  :", sprintf("%.3f", rci_plan6(c(0), 1)), " (book 0.000, 0.239)\n")
cat("stage 1, S=1  :", sprintf("%.3f", rci_plan6(c(1), 1)), " (book 0.001, 0.342)\n")
cat("stage 1, S=5  :", sprintf("%.3f", rci_plan6(c(5), 1)), " (book 0.107, 0.636)\n")
cat("stage 2, S=c(1,1):", sprintf("%.3f", rci_plan6(c(1, 1), 2)), " (book 0.001, 0.219)\n")
cat("stage 2, S=c(2,6):", sprintf("%.3f", rci_plan6(c(2, 6), 2)), " (book 0.092, 0.458)\n")
cat("stage 3, S=c(2,4,10):", sprintf("%.3f", rci_plan6(c(2, 4, 10), 3)), " (book 0.150, 0.458)\n")

## ------------------------------------------------------------------
## 2. Exact operating characteristics for two Bernoulli probabilities
## ------------------------------------------------------------------

## Z statistic on a grid; mvec = c(nA, nB); returns matrix over SA, SB
zmat <- function(nA, nB, pA, pB) {
  SA <- 0:nA; SB <- 0:nB
  phatA <- SA / nA; phatB <- SB / nB
  pt <- (SA %o% rep(1, nB + 1) + rep(1, nA + 1) %o% SB) / (nA + nB)
  se <- sqrt(pt * (1 - pt) * (1 / nA + 1 / nB))
  d <- phatA %o% rep(1, nB + 1) - rep(1, nA + 1) %o% phatB
  z <- ifelse(se > 0, d / se, ifelse(d == 0, 0, sign(d) * Inf))
  z
}

oc_binom2 <- function(mA, mB, zcrit, pA, pB) {
  K <- length(mA); nA <- cumsum(mA); nB <- cumsum(mB)
  getC <- function(k, prev) {
    if (k == 1) {
      dbinom(0:nA[1], mA[1], pA) %o% dbinom(0:nB[1], mB[1], pB)
    } else {
      out <- matrix(0, nA[k] + 1, nB[k] + 1)
      idx <- which(prev > 0, arr.ind = TRUE)
      if (nrow(idx)) for (r in seq_len(nrow(idx))) {
        i <- idx[r, 1] - 1; j <- idx[r, 2] - 1
        out[(i + 1):(i + mA[k] + 1), (j + 1):(j + mB[k] + 1)] <-
          out[(i + 1):(i + mA[k] + 1), (j + 1):(j + mB[k] + 1)] +
          prev[idx[r, 1], idx[r, 2]] *
          dbinom(0:mA[k], mA[k], pA) %o% dbinom(0:mB[k], mB[k], pB)
      }
      out
    }
  }
  C <- list(); power <- 0; en <- 0; stops <- numeric(K)
  prev <- NULL
  for (k in 1:K) {
    Ck <- getC(k, prev)
    C[[k]] <- Ck
    z <- zmat(nA[k], nB[k], pA, pB)
    cont <- abs(z) < zcrit[k]
    reject <- !cont
    stop_here <- if (k < K) reject else matrix(TRUE, nrow(Ck), ncol(Ck))
    stops[k] <- sum(Ck[stop_here])
    en <- en + (nA[k] + nB[k]) * stops[k]
    power <- power + sum(Ck[reject])
    if (k < K) {
      prev <- matrix(0, nA[k] + 1, nB[k] + 1)
      prev[cont] <- Ck[cont]
    }
  }
  list(power = power, en = en, stops = stops, C = C)
}

cat("\n== 16.2.1 example: K=3, groups 7 vs 14, OBF boundaries ==\n")
mA <- rep(7, 3); mB <- rep(14, 3)
zcrit <- 2.004 * sqrt(3 / (1:3))
cat("Z critical values:", sprintf("%.3f", zcrit), "\n")
o1 <- oc_binom2(mA, mB, zcrit, .4, .1)
o2 <- oc_binom2(mA, mB, zcrit, .1, .4)
cat(sprintf("power(0.4,0.1)=%.4f  EN=%.2f\n", o1$power, o1$en))
cat(sprintf("power(0.1,0.4)=%.4f  EN=%.2f\n", o2$power, o2$en))
pgrid <- seq(.001, .999, by = .001)
sizes <- sapply(pgrid, function(p) oc_binom2(mA, mB, zcrit, p, p)$power)
cat(sprintf("exact size = %.4f at p = %.3f\n", max(sizes), pgrid[which.max(sizes)]))
## modified final critical value
zcrit2 <- zcrit; zcrit2[3] <- 2.036
sizes2 <- sapply(pgrid, function(p) oc_binom2(mA, mB, zcrit2, p, p)$power)
o1b <- oc_binom2(mA, mB, zcrit2, .4, .1); o2b <- oc_binom2(mA, mB, zcrit2, .1, .4)
cat(sprintf("modified: size=%.4f at p=%.3f, power=%.3f/%.3f\n",
            max(sizes2), pgrid[which.max(sizes2)], o1b$power, o2b$power))

## Table 16.4 spot checks
cat("\nTable 16.4 stage-1 continuation bounds for SA1=0..3:\n")
z1 <- zmat(7, 14, .5, .5)
for (sa in 0:3) {
  sb <- which(abs(z1[sa + 1, ]) < zcrit[1]) - 1
  cat(sprintf("SA1=%d -> SB1 %d-%d\n", sa, min(sb), max(sb)))
}
cat("stage-2 continuation bounds for SA2=0,1,8,9 (S2 cumulative):\n")
z2 <- zmat(14, 28, .5, .5)
for (sa in c(0, 1, 8, 9)) {
  sb <- which(abs(z2[sa + 1, ]) < zcrit[2]) - 1
  cat(sprintf("SA2=%d -> SB2 %d-%d\n", sa, min(sb), max(sb)))
}

## ------------------------------------------------------------------
## 3. Stratified 2x2 tables: Mantel-Haenszel
## ------------------------------------------------------------------

## Ille-et-Vilaine cumulative counts: rows analysis 1-3, strata 1-6
## columns: SA (cases exposed), cases unexposed, SB (controls exposed), controls unexposed
ille <- array(NA, dim = c(3, 6, 4))
ille[1, , ] <- rbind(c(0, 0, 4, 31), c(2, 2, 8, 60), c(6, 5, 9, 40),
                     c(20, 19, 5, 30), c(8, 14, 7, 31), c(2, 3, 0, 9))
ille[2, , ] <- rbind(c(1, 0, 6, 66), c(2, 4, 18, 111), c(18, 14, 19, 89),
                     c(30, 27, 20, 100), c(11, 22, 12, 57), c(3, 7, 0, 21))
ille[3, , ] <- rbind(c(1, 0, 9, 106), c(4, 5, 26, 164), c(25, 21, 29, 138),
                     c(42, 34, 27, 139), c(19, 36, 18, 88), c(5, 8, 0, 31))

mh_est <- function(SA, nA, SB, nB) {
  N <- nA + nB
  R <- SA * (nB - SB) / N; U <- SB * (nA - SA) / N
  P <- (SA + nB - SB) / N; Q <- (SB + nA - SA) / N
  Rsum <- sum(R); Usum <- sum(U)
  psi <- Rsum / Usum
  V <- sum(P * R) / (2 * Rsum^2) +
       sum(P * U + Q * R) / (2 * Rsum * Usum) +
       sum(Q * U) / (2 * Usum^2)
  list(psi = psi, theta = log(psi), V = V, sqrtV = sqrt(V))
}

cat("\n== Table 16.6/16.7: Ille-et-Vilaine Mantel-Haenszel ==\n")
cP <- 1.992; cB <- 1.710
for (k in 1:3) {
  SA <- ille[k, , 1]; nA <- SA + ille[k, , 2]
  SB <- ille[k, , 3]; nB <- SB + ille[k, , 4]
  m <- mh_est(SA, nA, SB, nB)
  ckP <- cP; ckO <- cB * sqrt(3 / k)
  cat(sprintf("k=%d theta=%.2f sqrtV=%.3f psi=%.2f Pocock (%.1f, %.1f) OBF (%.1f, %.1f)\n",
              k, m$theta, m$sqrtV, m$psi,
              exp(m$theta - ckP * m$sqrtV), exp(m$theta + ckP * m$sqrtV),
              exp(m$theta - ckO * m$sqrtV), exp(m$theta + ckO * m$sqrtV)))
}

cat("\n== Logistic regression, Ille-et-Vilaine cumulative data ==\n")
for (k in 1:3) {
  dat <- do.call(rbind, lapply(1:6, function(j) {
    SA <- ille[k, j, 1]; cu <- ille[k, j, 2]
    SB <- ille[k, j, 3]; co <- ille[k, j, 4]
    rbind(data.frame(exposed = c(rep(1, SA), rep(0, cu)),
                     case = rep(1, SA + cu), stratum = rep(factor(j), SA + cu)),
          data.frame(exposed = c(rep(1, SB), rep(0, co)),
                     case = rep(0, SB + co), stratum = rep(factor(j), SB + co)))
  }))
  fit <- glm(exposed ~ case + stratum, family = binomial, data = dat)
  b <- coef(summary(fit))["case", ]
  cat(sprintf("k=%d logOR=%.3f SE=%.3f\n", k, b[1], b[2]))
}

## Leisure World matched sets
lw <- list(
  list(exposed = c(0, 8, 5, 5, 1), unexposed = c(0, 1, 0, 1, 0)),
  list(exposed = c(2, 14, 10, 9, 2), unexposed = c(0, 3, 0, 1, 1)),
  list(exposed = c(3, 17, 16, 15, 5), unexposed = c(0, 4, 1, 1, 1))
)
cat("\n== Table 16.8/16.9: Leisure World matched sets ==\n")
for (k in 1:3) {
  SA <- c(); SB <- c()
  for (e in 0:4) {
    if (lw[[k]]$exposed[e + 1] > 0) {
      SA <- c(SA, rep(1, lw[[k]]$exposed[e + 1]))
      SB <- c(SB, rep(e, lw[[k]]$exposed[e + 1]))
    }
    if (lw[[k]]$unexposed[e + 1] > 0) {
      SA <- c(SA, rep(0, lw[[k]]$unexposed[e + 1]))
      SB <- c(SB, rep(e, lw[[k]]$unexposed[e + 1]))
    }
  }
  nA <- rep(1, length(SA)); nB <- rep(4, length(SA))
  m <- mh_est(SA, nA, SB, nB)
  ckP <- cP; ckO <- cB * sqrt(3 / k)
  cat(sprintf("k=%d theta=%.2f sqrtV=%.3f psi=%.2f Pocock (%.1f, %.1f) OBF (%.1f, %.1f)\n",
              k, m$theta, m$sqrtV, m$psi,
              exp(m$theta - ckP * m$sqrtV), exp(m$theta + ckP * m$sqrtV),
              exp(m$theta - ckO * m$sqrtV), exp(m$theta + ckO * m$sqrtV)))
}

## ------------------------------------------------------------------
## 4. Vaccine trial: conditional binomial and exact CI
## ------------------------------------------------------------------
cat("\n== Vaccine efficacy: Pfizer-style 8 vs 162 ==\n")
ve <- 1 - 8 / 162
cat(sprintf("VE_hat = %.4f\n", ve))
ci <- binom.test(8, 170)$conf.int
cat(sprintf("exact 95%% CI for pi: (%.4f, %.4f)\n", ci[1], ci[2]))
cat(sprintf("induced 95%% CI for VE: (%.4f, %.4f)\n",
            1 - ci[2] / (1 - ci[2]), 1 - ci[1] / (1 - ci[1])))
cat(sprintf("one-sided exact P(VE<=0) = %.3g\n",
            pbinom(8, 170, .5)))

## Exact one-sided efficacy boundary by cumulative error spending
onesided_boundary <- function(m, p0, phi) {
  K <- length(m); n <- cumsum(m); b <- integer(K)
  Cprev <- dbinom(0:m[1], m[1], p0)
  upper <- rev(cumsum(rev(Cprev)))
  b[1] <- min(which(upper <= phi[1])) - 1
  rU <- upper[b[1] + 1]
  for (k in 2:K) {
    lo <- 0; hi <- b[k - 1] - 1
    keep <- rep(0, n[k - 1] + 1)
    if (hi >= lo) keep[(lo:hi) + 1] <- Cprev[(lo:hi) + 1]
    y <- 0:n[k]; cy <- numeric(length(y))
    for (idx in seq_along(y)) {
      jlo <- max(0, y[idx] - m[k]); jhi <- min(hi, y[idx])
      if (jhi >= jlo) {
        jj <- jlo:jhi
        cy[idx] <- sum(keep[jj + 1] * dbinom(y[idx] - jj, m[k], p0))
      }
    }
    Cprev <- cy
    upper <- rev(cumsum(rev(cy)))
    spent <- sum(rU)
    b[k] <- min(which(spent + upper <= phi[k])) - 1
    rU <- c(rU, upper[b[k] + 1])
  }
  list(b = b, rU = rU, C = Cprev)
}

## power of a one-sided design with given boundaries
power_onesided <- function(m, b, p) {
  K <- length(m); n <- cumsum(m)
  Cprev <- dbinom(0:m[1], m[1], p)
  pw <- sum(Cprev[seq(from = b[1] + 1, to = m[1] + 1)])
  asn <- n[1] * pw
  reach <- sum(Cprev[seq_len(b[1])])
  if (K >= 2) for (k in 2:K) {
    hi <- b[k - 1] - 1
    keep <- rep(0, n[k - 1] + 1)
    if (hi >= 0) keep[1:(hi + 1)] <- Cprev[1:(hi + 1)]
    y <- 0:n[k]; cy <- numeric(length(y))
    for (idx in seq_along(y)) {
      jlo <- max(0, y[idx] - m[k]); jhi <- min(hi, y[idx])
      if (jhi >= jlo) {
        jj <- jlo:jhi
        cy[idx] <- sum(keep[jj + 1] * dbinom(y[idx] - jj, m[k], p))
      }
    }
    Cprev <- cy
    pk <- sum(cy[seq(from = b[k] + 1, to = n[k] + 1)])
    pw <- pw + pk
    asn <- asn + n[k] * pk
    if (k < K) reach <- reach  # no futility: all non-rejections continue
  }
  list(power = pw, asn = asn)
}

## lower-tail version: reject for small numbers of vaccine cases
onesided_lower <- function(m, p0, phi) {
  K <- length(m); n <- cumsum(m); a <- integer(K)
  Cprev <- dbinom(0:m[1], m[1], p0)
  lower <- cumsum(Cprev)
  a[1] <- max(which(lower <= phi[1])) - 1
  rL <- lower[a[1] + 1]
  for (k in 2:K) {
    lo <- a[k - 1] + 1; hi <- n[k - 1]
    keep <- rep(0, n[k - 1] + 1)
    if (hi >= lo) keep[(lo:hi) + 1] <- Cprev[(lo:hi) + 1]
    y <- 0:n[k]; cy <- numeric(length(y))
    for (idx in seq_along(y)) {
      jlo <- max(lo, y[idx] - m[k]); jhi <- min(hi, y[idx])
      if (jhi >= jlo) {
        jj <- jlo:jhi
        cy[idx] <- sum(keep[jj + 1] * dbinom(y[idx] - jj, m[k], p0))
      }
    }
    Cprev <- cy
    lower <- cumsum(cy)
    spent <- sum(rL)
    cand <- which(spent + lower <= phi[k])
    a[k] <- max(cand) - 1
    rL <- c(rL, lower[a[k] + 1])
  }
  list(a = a, rL = rL)
}

power_lower <- function(m, a, p) {
  K <- length(m); n <- cumsum(m)
  Cprev <- dbinom(0:m[1], m[1], p)
  pw <- sum(Cprev[seq_len(a[1] + 1)])
  asn <- n[1] * pw
  if (K >= 2) for (k in 2:K) {
    lo <- a[k - 1] + 1
    keep <- rep(0, n[k - 1] + 1)
    if (lo <= n[k - 1]) keep[(lo:n[k - 1]) + 1] <- Cprev[(lo:n[k - 1]) + 1]
    y <- 0:n[k]; cy <- numeric(length(y))
    for (idx in seq_along(y)) {
      jlo <- max(lo, y[idx] - m[k]); jhi <- min(n[k - 1], y[idx])
      if (jhi >= jlo) {
        jj <- jlo:jhi
        cy[idx] <- sum(keep[jj + 1] * dbinom(y[idx] - jj, m[k], p))
      }
    }
    Cprev <- cy
    pk <- sum(cy[seq_len(a[k] + 1)])
    pw <- pw + pk
    asn <- asn + n[k] * pk
  }
  list(power = pw, asn = asn)
}

cat("\n== Constructed event-based vaccine design, 35 events, 3 analyses ==\n")
mv <- c(15, 10, 10)
phiv <- c(0.005, 0.02, 0.05)
bd <- onesided_lower(mv, .5, phiv)
cat("lower boundaries on vaccine cases:", bd$a, "\n")
for (v in c(0, .3, .5, .7, .9)) {
  pi <- (1 - v) / (2 - v)
  o <- power_lower(mv, bd$a, pi)
  cat(sprintf("VE=%.1f pi=%.4f power=%.4f ASN(events)=%.2f\n", v, pi, o$power, o$asn))
}
cat(sprintf("Type I at pi=0.5: %.4f\n", power_lower(mv, bd$a, .5)$power))

## ------------------------------------------------------------------
## 5. Terminal confidence intervals for p (stage-wise ordering)
## ------------------------------------------------------------------
reach <- function(m, a, b, p, kmax) {
  K <- length(m); n <- cumsum(m); C <- vector("list", K)
  C[[1]] <- dbinom(0:m[1], m[1], p)
  rL <- rU <- numeric(K)
  rL[1] <- sum(C[[1]][seq_len(a[1] + 1)])
  rU[1] <- sum(C[[1]][seq(from = b[1] + 1, to = m[1] + 1)])
  if (kmax >= 2) for (k in 2:kmax) {
    lo <- a[k - 1] + 1; hi <- b[k - 1] - 1
    keep <- rep(0, n[k - 1] + 1)
    if (hi >= lo) keep[(lo:hi) + 1] <- C[[k - 1]][(lo:hi) + 1]
    y <- 0:n[k]; cy <- numeric(length(y))
    for (idx in seq_along(y)) {
      jlo <- max(lo, y[idx] - m[k]); jhi <- min(hi, y[idx])
      if (jhi >= jlo) {
        jj <- jlo:jhi
        cy[idx] <- sum(keep[jj + 1] * dbinom(y[idx] - jj, m[k], p))
      }
    }
    C[[k]] <- cy
    rL[k] <- sum(cy[seq_len(a[k] + 1)])
    rU[k] <- sum(cy[seq(from = b[k] + 1, to = n[k] + 1)])
  }
  list(C = C, rL = rL, rU = rU, n = n)
}

pvals_single <- function(kstar, sstar, p, m, a, b) {
  r <- reach(m, a, b, p, kstar)
  upper <- if (kstar > 1) sum(r$rU[1:(kstar - 1)]) else 0
  lower <- if (kstar > 1) sum(r$rL[1:(kstar - 1)]) else 0
  cy <- r$C[[kstar]]; nk <- r$n[kstar]
  upper <- upper + sum(cy[seq(from = sstar + 1, to = nk + 1)])
  lower <- lower + sum(cy[seq_len(sstar + 1)])
  c(upper = upper, lower = lower)
}

terminal_ci <- function(kstar, sstar, alpha, m, a, b) {
  fL <- function(p) pvals_single(kstar, sstar, p, m, a, b)["upper"] - alpha / 2
  fU <- function(p) pvals_single(kstar, sstar, p, m, a, b)["lower"] - alpha / 2
  lo <- uniroot(fL, c(1e-8, sstar / sum(m[1:kstar]) + 1e-8))$root
  hi <- uniroot(fU, c(sstar / sum(m[1:kstar]) - 1e-8, 1 - 1e-8))$root
  c(lo, hi)
}

cat("\n== Table 16.2/16.3 spot checks: terminal 90% CI, plan 6 ==\n")
chk <- list(c(1, 1), c(1, 5), c(2, 6), c(3, 10), c(3, 4))
for (x in chk) {
  ci <- terminal_ci(x[1], x[2], 0.10, c(15, 10, 10), c(0, 3, 6), c(5, 6, 7))
  cat(sprintf("k=%d S=%d: (%.3f, %.3f)\n", x[1], x[2], ci[1], ci[2]))
}
