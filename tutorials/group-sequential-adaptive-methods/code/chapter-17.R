## Chapter 17 -- Survival data
## Group Sequential and Adaptive Methods for Clinical Trials (2nd ed.)
## Base R + mvtnorm + survival. Run: Rscript code/chapter-17.R

suppressPackageStartupMessages({
  library(mvtnorm)
  library(survival)
})

## ------------------------------------------------------------------
## 1. Design constants and the oropharynx information sequence
## ------------------------------------------------------------------
alpha <- 0.025; beta <- 0.2; delta <- 0.5; K <- 5
If1 <- (qnorm(1 - alpha) + qnorm(1 - beta))^2 / delta^2
R_NBF <- 1.133
Imax <- 35.58  # book value; If1 * R_NBF = 35.571
cat(sprintf("If1 = %.4f, R_NBF = %.3f, If1*R = %.4f, Imax = %.2f, deaths ~ %.0f\n",
            If1, R_NBF, If1 * R_NBF, Imax, Imax / 0.25))

Ilog <- c(5.43, 12.58, 21.11, 30.55, 33.28)
Icox <- c(4.11, 10.89, 19.23, 28.10, 30.96)
Zlog <- c(-1.04, -1.00, -1.21, -0.73, -0.87)
Zcox <- c(-1.60, -0.45, -0.33, 0.20, 0.04)

## ------------------------------------------------------------------
## 2. One-sided group sequential boundaries with Rho error spending
## ------------------------------------------------------------------
## t_k = I_k / Imax.  At the final analysis all remaining error is spent
## (maximum information trial with possible under-running).
seq_bounds <- function(I, Imax, alpha = 0.025, beta = 0.2, delta = 0.5) {
  K <- length(I); t <- I / Imax
  fa <- pmin(alpha * t^2, alpha)
  fb <- pmin(beta * t^2, beta)
  incA <- diff(c(0, fa)); incA[K] <- alpha - sum(incA[-K])
  incB <- diff(c(0, fb)); incB[K] <- beta - sum(incB[-K])
  corr <- outer(1:K, 1:K, function(a, b) sqrt(pmin(I[a], I[b]) / pmax(I[a], I[b])))
  box <- function(lo, hi, k, theta) {
    pmvnorm(lower = lo, upper = hi, mean = theta * sqrt(I[1:k]),
            sigma = corr[1:k, 1:k])[1]
  }
  a <- b <- numeric(K)
  for (k in 1:K) {
    if (k == 1) {
      b[k] <- qnorm(1 - incA[k])
      a[k] <- qnorm(incB[k], mean = delta * sqrt(I[1]))
    } else {
      b[k] <- uniroot(function(x)
        box(c(rep(-Inf, k - 1), x), c(b[1:(k - 1)], Inf), k, 0) - incA[k],
        c(0, 8), tol = 1e-10)$root
      a[k] <- uniroot(function(x)
        box(c(a[1:(k - 1)], -Inf), c(b[1:(k - 1)], x), k, delta) - incB[k],
        c(-8, 8), tol = 1e-10)$root
    }
  }
  a[K] <- b[K]  # at the final analysis the acceptance and rejection regions meet
  list(a = a, b = b, t = t, incA = incA, incB = incB, corr = corr)
}

cat("\n== Table 17.1: stratified log-rank information sequence ==\n")
bd <- seq_bounds(Ilog, Imax)
cat("t_k       :", sprintf("%.4f", bd$t), "\n")
cat("alpha inc :", sprintf("%.5f", bd$incA), "\n")
cat("beta inc  :", sprintf("%.5f", bd$incB), "\n")
cat("a_k       :", sprintf("%.3f", bd$a), " (book -1.44 -0.23 0.75 1.64 2.09)\n")
cat("b_k       :", sprintf("%.3f", bd$b), " (book 3.25 2.78 2.46 2.20 2.09)\n")

## operating characteristics: power follows the futility boundary;
## Type I is computed both ignoring it (non-binding) and applying it (binding).
oc_onesided <- function(bd, I, delta, apply_lower) {
  K <- length(I); corr <- bd$corr
  box <- function(lo, hi, k, theta) {
    pmvnorm(lower = lo, upper = hi, mean = theta * sqrt(I[1:k]),
            sigma = corr[1:k, 1:k])[1]
  }
  sum(sapply(1:K, function(k) {
    lo <- if (apply_lower && k > 1) bd$a[1:(k - 1)] else rep(-Inf, k - 1)
    hi <- c(bd$b[1:(k - 1)], Inf)
    if (k == 1) pnorm(bd$b[1], mean = delta * sqrt(I[1]), lower.tail = FALSE)
    else box(c(lo, bd$b[k]), hi, k, delta)
  }))
}
pow <- oc_onesided(bd, Ilog, delta, TRUE)
t1_bind <- oc_onesided(bd, Ilog, 0, TRUE)
t1_nb <- oc_onesided(bd, Ilog, 0, FALSE)
cat(sprintf("power at theta=0.5 (futility applied): %.4f (book 0.789)\n", pow))
cat(sprintf("Type I binding: %.4f (book 0.0237); non-binding: %.4f (book 0.025)\n",
            t1_bind, t1_nb))

## equal spacing check of the design constant
bd_eq <- seq_bounds(Imax * (1:K) / K, Imax)
pow_eq <- oc_onesided(bd_eq, Imax * (1:K) / K, delta, TRUE)
cat(sprintf("equal spacing at Imax=35.58: boundaries a=(%s), b=(%s), power=%.4f\n",
            paste(sprintf("%.3f", bd_eq$a), collapse = ","),
            paste(sprintf("%.3f", bd_eq$b), collapse = ","), pow_eq))

## ------------------------------------------------------------------
## 3. RCIs for the log hazard ratio (Tables 17.2 and 17.4)
## ------------------------------------------------------------------
## Upper boundary of a one-sided test with error spending min(alpha t^2, alpha),
## used to obtain c1k (alpha) and c2k (beta) in (17.18).
upper_bounds <- function(I, Imax, alpha) {
  K <- length(I); t <- I / Imax
  cum <- pmin(alpha * t^2, alpha)
  inc <- diff(c(0, cum)); inc[K] <- alpha - sum(inc[-K])
  corr <- outer(1:K, 1:K, function(a, b) sqrt(pmin(I[a], I[b]) / pmax(I[a], I[b])))
  b <- numeric(K)
  for (k in 1:K) {
    if (k == 1) b[k] <- qnorm(1 - inc[k])
    else b[k] <- uniroot(function(x)
      pmvnorm(lower = c(rep(-Inf, k - 1), x), upper = c(b[1:(k - 1)], Inf),
              mean = rep(0, k), sigma = corr[1:k, 1:k])[1] - inc[k],
      c(0, 8), tol = 1e-11)$root
  }
  b
}

rci_table <- function(I, Z, Imax, alpha = 0.025, beta = 0.2) {
  c1 <- upper_bounds(I, Imax, alpha)
  c2 <- upper_bounds(I, Imax, beta)
  th <- Z / sqrt(I)
  data.frame(k = seq_along(I), I = I, theta = th,
             lo = th - c1 / sqrt(I), hi = th + c2 / sqrt(I),
             c1 = c1, c2 = c2)
}

cat("\n== Table 17.2: 77.5% RCIs, stratified log-rank ==\n")
r2 <- rci_table(Ilog, Zlog, Imax)
for (i in seq_len(nrow(r2)))
  cat(sprintf("k=%d I=%.2f theta=%+.3f RCI=(%+.2f, %+.2f)\n",
              r2$k[i], r2$I[i], r2$theta[i], r2$lo[i], r2$hi[i]))

cat("\n== Table 17.4: Cox model estimates, information and RCIs ==\n")
se1 <- c(0.49, 0.30, 0.23, 0.19, 0.18)
b1 <- c(-0.79, -0.14, -0.08, 0.04, 0.01)
cat("1/SE^2      :", sprintf("%.2f", 1 / se1^2), "\n")
cat("Table I_k   :", sprintf("%.2f", Icox), "\n")
cat("beta1/sqrtI :", sprintf("%+.3f", b1 * sqrt(Icox)), " (Z from table:",
    sprintf("%+.2f", Zcox), ")\n")
r4 <- rci_table(Icox, Zcox, Imax)
for (i in seq_len(nrow(r4)))
  cat(sprintf("k=%d I=%.2f beta1=%+.3f RCI=(%+.2f, %+.2f)\n",
              r4$k[i], r4$I[i], r4$theta[i], r4$lo[i], r4$hi[i]))
cat(sprintf("RCI widths: %s (book final width 0.53)\n",
            paste(sprintf("%.2f", r2$hi - r2$lo), collapse = " ")))

## ------------------------------------------------------------------
## 4. Log-rank statistic from raw survival data
## ------------------------------------------------------------------
## time: observed time; status: 1 event, 0 censored; arm: 1 experimental, 0 control.
logrank_raw <- function(time, status, arm) {
  ev <- sort(unique(time[status == 1]))
  U <- V <- 0
  for (tt in ev) {
    rA <- sum(time >= tt & arm == 0); rB <- sum(time >= tt & arm == 1)
    dA <- sum(time == tt & status == 1 & arm == 0)
    dB <- sum(time == tt & status == 1 & arm == 1)
    d <- dA + dB; N <- rA + rB
    e <- rB * d / N
    v <- if (N > 1) rA * rB * d * (N - d) / ((N - 1) * N^2) else 0
    U <- U + (dB - e); V <- V + v
  }
  c(Z = U / sqrt(V), I = V, U = U)
}

## Compare with survival::survdiff on a constructed data set with ties.
set.seed(17)
n <- 120
entry <- runif(n, 0, 2)
arm <- rep(0:1, each = n / 2)
rate <- ifelse(arm == 1, 1.0, 0.6)
evt <- rexp(n, rate)
cal <- 4
obs <- pmin(evt, cal - entry)
stat <- as.integer(evt <= cal - entry)
## round to months to create ties
obs <- ceiling(obs * 12) / 12
fit <- survdiff(Surv(obs, stat) ~ arm)
our <- logrank_raw(obs, stat, arm)
cat("\n== Raw-data check: custom log-rank vs survival::survdiff ==\n")
cat(sprintf("custom Z=%.5f I=%.5f; survdiff Z=%.5f I=%.5f; max abs diff=%.2e\n",
            our["Z"], our["I"],
            (fit$obs[2] - fit$exp[2]) / sqrt(fit$var[1, 1]), fit$var[1, 1],
            max(abs(c(our["Z"] - (fit$obs[2] - fit$exp[2]) / sqrt(fit$var[1, 1]),
                      our["I"] - fit$var[1, 1])))))

## ------------------------------------------------------------------
## 5. Sequential log-rank statistics: canonical correlation check
## ------------------------------------------------------------------
sim_seq <- function(nsim = 300, n = 160, accrual = 2, times = c(1.5, 2.5, 3.5, 4.5, 5.5)) {
  Z <- matrix(NA, nsim, length(times)); Info <- Z
  for (s in 1:nsim) {
    entry <- runif(n, 0, accrual)
    arm <- rep(0:1, each = n / 2)
    rate <- ifelse(arm == 1, 1.0, 0.6)
    evt <- rexp(n, rate)
    for (j in seq_along(times)) {
      obs <- pmin(evt, times[j] - entry)
      stat <- as.integer(evt <= times[j] - entry)
      ok <- obs > 0
      if (sum(stat) < 10 || length(unique(arm[ok])) < 2) next
      f <- survdiff(Surv(obs[ok], stat[ok]) ~ arm[ok])
      Z[s, j] <- (f$obs[2] - f$exp[2]) / sqrt(f$var[1, 1])
      Info[s, j] <- f$var[1, 1]
    }
  }
  list(Z = Z, I = Info)
}

cat("\n== Sequential log-rank simulation (300 reps, n=160) ==\n")
sim <- sim_seq()
mI <- colMeans(sim$I, na.rm = TRUE)
mZ <- colMeans(sim$Z, na.rm = TRUE)
sZ <- apply(sim$Z, 2, sd, na.rm = TRUE)
cat("mean I_k :", sprintf("%.3f", mI), "\n")
cat("mean Z_k :", sprintf("%+.3f", mZ), " theta*sqrt(I):",
    sprintf("%+.3f", log(1 / 0.6) * sqrt(mI)), "\n")
cat("sd Z_k   :", sprintf("%.3f", sZ), "\n")
cat("corr matrix:\n"); print(round(cor(sim$Z, use = "pairwise.complete.obs"), 3))
target <- outer(seq_along(mI), seq_along(mI), function(a, b) sqrt(mI[pmin(a, b)] / mI[pmax(a, b)]))
cat(sprintf("max |corr - sqrt(Imin/Imax)| = %.3f\n",
            max(abs(cor(sim$Z, use = "pairwise.complete.obs") - target))))

## ------------------------------------------------------------------
## 6. Kaplan-Meier, Greenwood and constrained variance
## ------------------------------------------------------------------
km_info <- function(time, status, tau, p0 = NULL) {
  ev <- sort(unique(time[status == 1 & time <= tau]))
  S <- 1; G <- 0; terms <- list()
  for (tt in ev) {
    r <- sum(time >= tt); d <- sum(time == tt & status == 1)
    S <- S * (1 - d / r)
    G <- G + d / (r * (r - d))
    terms[[length(terms) + 1]] <- c(t = tt, r = r, d = d, Sbefore = S / (1 - d / r))
  }
  Vg <- S^2 * G
  Vc <- NA_real_; eta <- NA_real_
  if (!is.null(p0)) {
    f <- function(e) {
      prod(sapply(terms, function(x) 1 - x["d"] / (x["r"] + e))) - p0
    }
    lo <- -min(sapply(terms, function(x) x["r"] - x["d"])) + 1e-8
    eta <- uniroot(f, c(lo, 1e4), tol = 1e-12)$root
    St <- sapply(terms, function(x) 1 - x["d"] / (x["r"] + eta))
    Sb <- c(1, head(cumprod(St), -1))
    Vc <- p0^2 * sum(sapply(seq_along(terms), function(i) {
      x <- terms[[i]]
      x["d"] / (x["r"] * (x["r"] + eta - x["d"])) * x["Sbefore"] / Sb[i]
    }))
  }
  c(S = S, Vgreen = Vg, Vcon = Vc, eta = eta)
}

cat("\n== KM variances without censoring: n=200, S about 0.7 ==\n")
set.seed(1701)
x <- as.integer(runif(200) < 0.7)
km <- km_info(x, rep(1, 200), tau = 0.5, p0 = 0.7)
cat(sprintf("S=%.4f Greenwood=%.6f constrained=%.6f p0(1-p0)/n=%.6f\n",
            km["S"], km["Vgreen"], km["Vcon"], 0.7 * 0.3 / 200))

cat("\n== KM with censoring: constructed exponential sample ==\n")
set.seed(1702)
n <- 150; entry <- runif(n, 0, 1); evt <- rexp(n, 0.8); cal <- 2.5
obs <- pmin(evt, cal - entry); stat <- as.integer(evt <= cal - entry)
km2 <- km_info(obs, stat, tau = 1, p0 = 0.45)
cat(sprintf("S(1)=%.4f Greenwood=%.6f constrained(p0=.45)=%.6f eta=%.3f\n",
            km2["S"], km2["Vgreen"], km2["Vcon"], km2["eta"]))
cat(sprintf("sqrt variances: Greenwood %.4f, constrained %.4f\n",
            sqrt(km2["Vgreen"]), sqrt(km2["Vcon"])))

## ------------------------------------------------------------------
## 7. Delayed treatment effect: log-rank, FH(0,1), Gehan
## ------------------------------------------------------------------
## Piecewise exponential: control hazard 1; experimental hazard 1 before
## delay, 0.45 after delay.
rpiece <- function(u, delay, hr) {
  if (delay <= 0) return(-log(u) / hr)
  if (u > exp(-delay)) -log(u)
  else delay + (-log(u) - delay) / hr
}
wlr <- function(time, status, arm, weight = c("logrank", "fh01", "gehan")) {
  weight <- match.arg(weight)
  ev <- sort(unique(time[status == 1]))
  rA <- rB <- dA <- dB <- numeric(length(ev))
  for (i in seq_along(ev)) {
    tt <- ev[i]
    rA[i] <- sum(time >= tt & arm == 0); rB[i] <- sum(time >= tt & arm == 1)
    dA[i] <- sum(time == tt & status == 1 & arm == 0)
    dB[i] <- sum(time == tt & status == 1 & arm == 1)
  }
  d <- dA + dB; N <- rA + rB
  e <- rB * d / N
  v <- ifelse(N > 1, rA * rB * d * (N - d) / ((N - 1) * N^2), 0)
  if (weight == "logrank") w <- rep(1, length(ev))
  if (weight == "gehan") w <- N
  if (weight == "fh01") {
    surv <- cumprod(1 - d / N); w <- 1 - c(1, head(surv, -1))
  }
  U <- sum(w * (dB - e)); V <- sum(w^2 * v)
  c(Z = U / sqrt(V), I = V)
}

sim_delay <- function(delay, nsim = 400, n = 200, accrual = 3.5, cal = 4.5, hr = 0.45) {
  out <- matrix(NA, nsim, 3, dimnames = list(NULL, c("logrank", "fh01", "gehan")))
  for (s in 1:nsim) {
    entry <- runif(n, 0, accrual)
    arm <- rep(0:1, each = n / 2)
    u <- runif(n)
    evt <- ifelse(arm == 1, -log(u), sapply(u, rpiece, delay = delay, hr = hr))
    obs <- pmin(evt, cal - entry); stat <- as.integer(evt <= cal - entry)
    keep <- obs > 0
    for (w in c("logrank", "fh01", "gehan"))
      out[s, w] <- wlr(obs[keep], stat[keep], arm[keep], w)["Z"]
  }
  colMeans(abs(out) > 1.96)
}

cat("\n== Delayed effect simulation (400 reps, n=200, HR after delay=0.45) ==\n")
delays <- c(0, 0.5, 1, 1.5)
pow_delay <- t(sapply(delays, sim_delay))
rownames(pow_delay) <- paste0("delay=", delays)
print(round(pow_delay, 3))
