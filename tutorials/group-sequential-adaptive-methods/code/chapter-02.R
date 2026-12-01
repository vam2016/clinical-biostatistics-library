# ============================================================
# 第 2 章 双侧检验：引言
# Jennison & Turnbull (2026, 2e), Chapter 2, printed pp. 21-45
#
# 本脚本用 base R 实现：
#   1. 固定样本量与精确功效；
#   2. 等组、等信息增量下的 Pocock / O'Brien-Fleming /
#      Wang-Tsiatis / Haybittle-Peto 边界；
#   3. 首次越界概率、各阶段停止概率、期望样本量与标准差；
#   4. 与书中表 2.1-2.6、2.9-2.14 的抽查复算；
#   5. 一个教学构造的四组设计案例。
#
# 数值方法：在 B(t)=sqrt(t) Z(t) 尺度上做 Armitage 递推，
# 每段用 Simpson 法则积分。没有调用 mvtnorm；因此结果与
# 书中的数值积分实现可能有末位差异。
# 实际运行环境：R 4.6.0 (2026-04-24)。
# ============================================================

options(digits = 7)

# ---------- 数值工具 ----------
simpson <- function(y, x) {
  n <- length(x)
  if (n != length(y)) stop("length mismatch")
  if (n %% 2 == 0) { y <- y[-n]; x <- x[-n]; n <- n - 1 }
  h <- (x[n] - x[1]) / (n - 1)
  h / 3 * (y[1] + y[n] +
             4 * sum(y[seq(2, n - 1, 2)]) +
             2 * sum(y[seq(3, n - 2, 2)]))
}

grid <- function(lo, hi, n) seq(lo, hi, length.out = n)
equal_times <- function(K) seq_len(K) / K

# 双侧对称边界 bounds（Z 尺度）下的首次越界概率。
cross_prob <- function(bounds, t, n = 201, drift = 0) {
  K <- length(bounds)
  if (K == 1) {
    b <- bounds[1] * sqrt(t[1]); s <- sqrt(t[1])
    return(pnorm((-b - drift * t[1]) / s) +
             1 - pnorm((b - drift * t[1]) / s))
  }
  b1 <- bounds[1] * sqrt(t[1])
  x <- grid(-b1, b1, n)
  dens <- dnorm((x - drift * t[1]) / sqrt(t[1])) / sqrt(t[1])
  for (k in 2:K) {
    dt <- t[k] - t[k - 1]
    bk <- bounds[k] * sqrt(t[k])
    xn <- grid(-bk, bk, n)
    nd <- numeric(n)
    for (j in seq_len(n)) {
      nd[j] <- simpson(
        dens * dnorm((xn[j] - x - drift * dt) / sqrt(dt)) / sqrt(dt),
        x
      )
    }
    x <- xn; dens <- nd
  }
  1 - simpson(dens, x)
}

# 各阶段拒绝/接受概率与终止时组数分布。
stage_probs <- function(bounds, t, n = 401, drift = 0) {
  K <- length(bounds)
  rej <- numeric(K); acc <- numeric(K)
  if (K == 1) {
    b <- bounds[1] * sqrt(t[1]); s <- sqrt(t[1])
    rej[1] <- pnorm((-b - drift * t[1]) / s) +
      1 - pnorm((b - drift * t[1]) / s)
    acc[1] <- 1 - rej[1]
    return(list(reject = rej, accept = acc, stop = 1,
                en = 1, sd = 0, ps = 1))
  }
  b1 <- bounds[1] * sqrt(t[1])
  x <- grid(-b1, b1, n)
  dens <- dnorm((x - drift * t[1]) / sqrt(t[1])) / sqrt(t[1])
  cont <- simpson(dens, x)
  rej[1] <- 1 - cont
  for (k in 2:K) {
    dt <- t[k] - t[k - 1]
    bk <- bounds[k] * sqrt(t[k])
    xn <- grid(-bk, bk, n)
    nd <- numeric(n)
    for (j in seq_len(n)) {
      nd[j] <- simpson(
        dens * dnorm((xn[j] - x - drift * dt) / sqrt(dt)) / sqrt(dt),
        x
      )
    }
    inside <- simpson(nd, xn)
    rej[k] <- cont - inside
    if (k == K) acc[k] <- inside
    x <- xn; dens <- nd; cont <- inside
  }
  ps <- rej + acc
  en <- sum(seq_len(K) * ps)
  en2 <- sum(seq_len(K)^2 * ps)
  list(reject = rej, accept = acc, stop = ps,
       en = en, sd = sqrt(max(0, en2 - en^2)), ps = ps)
}

# ---------- 边界常数 ----------
pocock_const <- function(K, alpha, n = 201) {
  f <- function(C) cross_prob(rep(C, K), equal_times(K), n) - alpha
  uniroot(f, c(0.2, 10), tol = 1e-10)$root
}

obf_const <- function(K, alpha, n = 201) {
  f <- function(C)
    cross_prob(C / sqrt(equal_times(K)), equal_times(K), n) - alpha
  uniroot(f, c(0.2, 10), tol = 1e-10)$root
}

wt_const <- function(K, alpha, Delta, n = 201) {
  tt <- equal_times(K)
  f <- function(C)
    cross_prob(C * tt^(Delta - 0.5), tt, n) - alpha
  uniroot(f, c(0.2, 10), tol = 1e-10)$root
}

hp_const <- function(K, alpha, n = 201) {
  if (K == 1) return(qnorm(1 - alpha / 2))
  f <- function(C)
    cross_prob(c(rep(3, K - 1), C), equal_times(K), n) - alpha
  uniroot(f, c(0.2, 5), tol = 1e-10)$root
}

# ---------- 固定样本 ----------
nf <- function(alpha, beta, delta, sigma2) {
  (qnorm(1 - alpha / 2) + qnorm(1 - beta))^2 * 2 * sigma2 / delta^2
}

fixed_power <- function(n, alpha, delta, sigma2) {
  mu <- delta * sqrt(n / (2 * sigma2))
  z <- qnorm(1 - alpha / 2)
  pnorm(-z - mu) + 1 - pnorm(z - mu)
}

# ---------- 由功效反解膨胀因子 ----------
inflation <- function(K, alpha, beta, type, Delta = 0.25) {
  tt <- equal_times(K)
  b <- switch(type,
    P = rep(pocock_const(K, alpha), K),
    O = obf_const(K, alpha) / sqrt(tt),
    W = wt_const(K, alpha, Delta) * tt^(Delta - 0.5),
    H = c(rep(3, K - 1), hp_const(K, alpha))
  )
  f <- function(d) sum(stage_probs(b, tt, 201, d)$reject) - (1 - beta)
  d <- uniroot(f, c(0.1, 12), tol = 1e-8)$root
  (d / (qnorm(1 - alpha / 2) + qnorm(1 - beta)))^2
}

cat("============================================================\n")
cat("第 2 章复算：R", as.character(getRversion()), "\n")
cat("============================================================\n\n")

# ---------- 1. 固定样本例子 ----------
cat("1. 固定样本例子 (sigma^2=4, delta=1, alpha=.05, power=.9)\n")
nf0 <- nf(.05, .1, 1, 4)
cat(sprintf("   n_f = %.4f per arm; round up = %d\n", nf0, ceiling(nf0)))
cat(sprintf("   exact power at n=85: %.6f\n", fixed_power(85, .05, 1, 4)))
cat(sprintf("   rejection threshold on sum difference: %.3f\n",
            1.959964 * sqrt(85 * 2 * 4)))

# ---------- 2. 边界常数抽查 ----------
cat("\n2. Boundary constants (alpha=.05), selected K\n")
cat("   K   Pocock    OBF\n")
for (K in c(1, 2, 3, 4, 5, 6, 10, 20)) {
  cat(sprintf("   %2d  %.4f  %.4f\n",
              K, pocock_const(K, .05), obf_const(K, .05)))
}

# ---------- 3. 五组例子 ----------
cat("\n3. Five-group example: bounds and nominal alpha\n")
K <- 5; tt <- equal_times(K)
cp <- pocock_const(K, .05); cb <- obf_const(K, .05)
bp <- rep(cp, K); bo <- cb / sqrt(tt)
cat("   Pocock c_k:", sprintf("%.3f", bp), "\n")
cat("   OBF c_k:   ", sprintf("%.3f", bo), "\n")
cat("   Pocock nominal alpha':", sprintf("%.5f", 2 * (1 - pnorm(cp))), "\n")
cat("   OBF nominal alpha_k':", sprintf("%.6f", 2 * (1 - pnorm(bo))), "\n")

# ---------- 4. 表 2.5 / 2.6 的复算 ----------
cat("\n4. Table 2.5 / 2.6 checks (m=21 Pocock, m=18 OBF)\n")
for (nm in c("P", "O")) {
  b <- if (nm == "P") bp else bo
  m <- if (nm == "P") 21 else 18
  d <- sqrt(m * K / (2 * 4))  # delta=1, sigma^2=4
  cat(sprintf("   %s: max total = %d\n", nm, 2 * m * K))
  for (xi in c(0, .5, 1, 1.5)) {
    sp <- stage_probs(b, tt, 401, xi * d)
    cat(sprintf("     xi=%.1f power=%.4f EN=%.1f SD=%.1f dist=%s\n",
                xi, sum(sp$reject), 2 * m * sp$en, 2 * m * sp$sd,
                paste(sprintf("%.3f", sp$ps), collapse = " ")))
  }
}

# ---------- 5. naive 与 Bonferroni ----------
cat("\n5. Repeated 1.96 and Bonferroni: exact type I error\n")
for (K in c(2, 3, 5, 10, 20)) {
  tt <- equal_times(K)
  naive <- cross_prob(rep(qnorm(.975), K), tt, 401)
  bonf <- cross_prob(rep(qnorm(1 - .05 / (2 * K)), K), tt, 401)
  cat(sprintf("   K=%2d naive=%.4f Bonferroni=%.4f\n", K, naive, bonf))
}

# ---------- 6. WT 与 HP ----------
cat("\n6. Wang-Tsiatis and Haybittle-Peto (K=5, alpha=.05)\n")
tt5 <- equal_times(5)
for (Delta in c(.1, .25, .4)) {
  C <- wt_const(5, .05, Delta)
  cat(sprintf("   WT Delta=%.2f C=%.4f c_k=%s\n",
              Delta, C, paste(sprintf("%.3f", C * tt5^(Delta - .5)),
                              collapse = " ")))
}
cat(sprintf("   HP C_HP=%.4f c_k=%s\n", hp_const(5, .05),
            paste(sprintf("%.3f", c(rep(3, 4), hp_const(5, .05))),
                  collapse = " ")))

# ---------- 7. 膨胀因子 ----------
cat("\n7. Inflation factors at K=5, alpha=.05, power=.9\n")
for (type in c("P", "O", "W", "H")) {
  cat(sprintf("   %s: R=%.4f\n", type, inflation(5, .05, .1, type)))
}

# ---------- 8. 教学案例 ----------
cat("\n8. Teaching case: sigma=1.2, delta=0.5, alpha=.05, power=.9, K=4\n")
sigma2 <- 1.44; delta <- .5; alpha <- .05; beta <- .1; K <- 4
nf0 <- nf(alpha, beta, delta, sigma2)
cat(sprintf("   n_f = %.2f per arm; fixed total = %d\n",
            nf0, 2 * ceiling(nf0)))
tt <- equal_times(K)
for (type in c("P", "O", "W", "H")) {
  R <- inflation(K, alpha, beta, type)
  nmax <- R * nf0
  m <- ceiling(nmax / K)
  d <- delta * sqrt(m * K / (2 * sigma2))
  b <- switch(type,
    P = rep(pocock_const(K, alpha), K),
    O = obf_const(K, alpha) / sqrt(tt),
    W = wt_const(K, alpha, .25) * tt^(.25 - .5),
    H = c(rep(3, K - 1), hp_const(K, alpha))
  )
  cat(sprintf("   %s: R=%.3f n_max=%.1f m=%d max_total=%d\n",
              type, R, nmax, m, 2 * m * K))
  for (xi in c(0, .5, 1, 1.5)) {
    sp <- stage_probs(b, tt, 401, xi * d)
    cat(sprintf("      xi=%.1f power=%.4f EN=%.1f SD=%.1f P(max)=%.3f\n",
                xi, sum(sp$reject), 2 * m * sp$en, 2 * m * sp$sd,
                sp$ps[K]))
  }
}

cat("\nDone.\n")
