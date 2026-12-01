# ============================================================
# 第 01 讲复算：SPRT 的精确运行特征、截断与查看次数
# 原书：Jennison & Turnbull, Group Sequential and Adaptive Methods
#       for Clinical Trials, 2e (2026), Chapter 1
# 说明：
#   1. SPRT 的 OC/ASN 用按 (n, 成功数) 的精确动态规划计算，不靠模拟；
#   2. Pocock 查看次数表用第 2 章的边界递推预先计算；
#   3. 本机未安装 gsDesign / rpact / seqmon，边界为自写实现；
#      用模拟对关键数字做独立核对。
# 运行：Rscript code/chapter-01.R
# ============================================================

# ---------- 1. 基础数值积分与 Pocock 边界 ----------
simpson <- function(y, x) {
  n <- length(x)
  if (n %% 2 == 0) { y <- y[-n]; x <- x[-n]; n <- n - 1 }
  h <- (x[n] - x[1]) / (n - 1)
  s <- y[1] + y[n]
  if (n > 2) {
    s <- s + 4 * sum(y[seq(2, n - 1, by = 2)]) +
      2 * sum(y[seq(3, n - 2, by = 2)])
  }
  s * h / 3
}

# 双侧对称边界 bounds（Z 尺度）下，截至第 k 次查看的越界概率。
# 注意 K=1 时必须在 B 尺度上换算：B(t) ~ N(drift*t, t)。
cross_prob <- function(bounds, t, drift = 0, n = 201) {
  if (n %% 2 == 0) n <- n + 1
  K <- length(bounds)
  if (K == 1) {
    return(pnorm(-bounds[1] - drift * sqrt(t[1])) +
             pnorm(-bounds[1] + drift * sqrt(t[1])))
  }
  x <- seq(-bounds[1] * sqrt(t[1]), bounds[1] * sqrt(t[1]), length.out = n)
  dens <- dnorm(x, mean = drift * t[1], sd = sqrt(t[1]))
  for (k in 2:K) {
    dt <- t[k] - t[k - 1]
    xn <- seq(-bounds[k] * sqrt(t[k]), bounds[k] * sqrt(t[k]), length.out = n)
    nd <- numeric(n)
    for (j in seq_len(n)) {
      nd[j] <- simpson(dens * dnorm(xn[j] - x - drift * dt, sd = sqrt(dt)), x)
    }
    x <- xn; dens <- nd
  }
  1 - simpson(dens, x)
}

pocock_boundary <- function(K, alpha, t = seq_len(K) / K) {
  uniroot(function(c) cross_prob(rep(c, K), t) - alpha,
          c(0.2, 8), tol = 1e-10)$root
}

# 各阶段的停止概率；末次把所有未越界路径都算作停止（接受 H0）。
stage_probs <- function(bounds, t, drift) {
  K <- length(bounds)
  cum <- numeric(K)
  for (k in seq_len(K)) cum[k] <- cross_prob(bounds[1:k], t[1:k], drift)
  st <- cum - c(0, cum[-K])
  st[K] <- 1 - if (K == 1) 0 else cum[K - 1]
  st
}

# ---------- 2. Bernoulli SPRT 的精确动态规划 ----------
# H0: p=p0 对 H1: p=p1；继续域 B < LLR < A。
# Nmax=Inf 表示开放式；有限 Nmax 时，未越界路径按 LLR >= 0 判决。
sprt_exact <- function(p0, p1, alpha, beta, p, Nmax = Inf) {
  A <- log((1 - beta) / alpha)
  B <- log(beta / (1 - alpha))
  a <- log(p1 / p0)
  b <- log((1 - p1) / (1 - p0))
  cont_s <- 0; cont_p <- 1
  rej <- 0; acc <- 0; en <- 0; dist <- numeric(0)
  n <- 0
  repeat {
    n <- n + 1
    if (n > 20000) stop("sprt_exact: too many iterations")
    new_p <- numeric(n + 1)  # s = 0..n
    new_p[cont_s + 1] <- new_p[cont_s + 1] + cont_p * (1 - p)
    new_p[cont_s + 2] <- new_p[cont_s + 2] + cont_p * p
    s <- 0:n
    llr <- s * a + (n - s) * b
    isrej <- llr >= A
    isacc <- llr <= B
    r <- sum(new_p[isrej]); ac <- sum(new_p[isacc])
    keep <- !(isrej | isacc)
    rej <- rej + r; acc <- acc + ac
    stopn <- r + ac
    dist <- c(dist, stopn)
    en <- en + n * stopn
    if (is.finite(Nmax) && n >= Nmax) {
      rem_s <- s[keep]; rem_p <- new_p[keep]
      rr <- sum(rem_p[llr[keep] >= 0]); aa <- sum(rem_p[llr[keep] < 0])
      rej <- rej + rr; acc <- acc + aa
      en <- en + n * (rr + aa)
      dist[length(dist)] <- dist[length(dist)] + rr + aa
      break
    }
    if (sum(new_p[keep]) < 1e-14) break
    cont_s <- s[keep]; cont_p <- new_p[keep]
  }
  list(A = A, B = B, reject = rej, accept = acc, en = en,
       dist = dist, nlast = n, truncated = is.finite(Nmax))
}

# Wald 近似边界与两个设计点上的 ASN。
sprt_wald <- function(p0, p1, alpha, beta) {
  A <- log((1 - beta) / alpha)
  B <- log(beta / (1 - alpha))
  e0 <- p0 * log(p1 / p0) + (1 - p0) * log((1 - p1) / (1 - p0))
  e1 <- p1 * log(p1 / p0) + (1 - p1) * log((1 - p1) / (1 - p0))
  c(A = A, B = B,
    ASN0 = (alpha * A + (1 - alpha) * B) / e0,
    ASN1 = ((1 - beta) * A + beta * B) / e1)
}

# 单侧固定样本检验（正态近似）的样本量。
fixed_n <- function(p0, p1, alpha, power) {
  ceiling(((qnorm(1 - alpha) * sqrt(p0 * (1 - p0)) +
              qnorm(power) * sqrt(p1 * (1 - p1))) / (p1 - p0))^2)
}

cat("R version:", R.version.string, "\n")

# ---------- 3. SPRT：边界、精确 OC/ASN 与截断 ----------
cat("\n== 1. SPRT 边界（p0=0.5, p1=0.7, alpha=0.05, beta=0.2）==\n")
w <- sprt_wald(0.5, 0.7, 0.05, 0.2)
cat(sprintf("A = %.6f, B = %.6f\n", w["A"], w["B"]))
cat(sprintf("Wald ASN: H0 %.4f, H1 %.4f\n", w["ASN0"], w["ASN1"]))
cat(sprintf("单侧固定样本 n = %d\n", fixed_n(0.5, 0.7, 0.05, 0.8)))

cat("\n== 2. 开放式 SPRT 的精确运行特征 ==\n")
cat(sprintf("%5s %10s %10s %10s\n", "p", "P(reject)", "P(accept)", "ASN"))
for (p in c(0.50, 0.55, 0.60, 0.65, 0.70)) {
  x <- sprt_exact(0.5, 0.7, 0.05, 0.2, p)
  cat(sprintf("%5.2f %10.6f %10.6f %10.3f\n", p, x$reject, x$accept, x$en))
}

cat("\n== 3. 截断在 Nmax = 50 的精确运行特征 ==\n")
cat(sprintf("%5s %10s %10s %10s %10s\n",
            "p", "P(reject)", "P(accept)", "ASN", "P(N=50)"))
for (p in c(0.50, 0.55, 0.60, 0.65, 0.70)) {
  x <- sprt_exact(0.5, 0.7, 0.05, 0.2, p, 50)
  cat(sprintf("%5.2f %10.6f %10.6f %10.3f %10.4f\n",
              p, x$reject, x$accept, x$en, tail(x$dist, 1)))
}

cat("\n== 4. 开放式 vs 截断：I/II 类错误 ==\n")
o0 <- sprt_exact(0.5, 0.7, 0.05, 0.2, 0.5)
o1 <- sprt_exact(0.5, 0.7, 0.05, 0.2, 0.7)
t0 <- sprt_exact(0.5, 0.7, 0.05, 0.2, 0.5, 50)
t1 <- sprt_exact(0.5, 0.7, 0.05, 0.2, 0.7, 50)
cat(sprintf("开放式：I 类 %.6f，II 类 %.6f\n", o0$reject, 1 - o1$reject))
cat(sprintf("截断 50：I 类 %.6f，II 类 %.6f\n", t0$reject, 1 - t1$reject))

# 模拟核对：在 p=0.6 下比较精确分布与 10 万条路径的均值/截断比例。
set.seed(20261104)
sim_sprt <- function(p0, p1, alpha, beta, p, Nmax, nsim = 100000) {
  A <- log((1 - beta) / alpha); B <- log(beta / (1 - alpha))
  a <- log(p1 / p0); b <- log((1 - p1) / (1 - p0))
  ns <- integer(nsim); rej <- logical(nsim)
  for (i in seq_len(nsim)) {
    llr <- 0; n <- 0
    repeat {
      n <- n + 1
      llr <- llr + if (runif(1) < p) a else b
      if (llr >= A) { rej[i] <- TRUE; break }
      if (llr <= B) { rej[i] <- FALSE; break }
      if (n >= Nmax) { rej[i] <- llr >= 0; break }
    }
    ns[i] <- n
  }
  c(ASN = mean(ns), PstopNmax = mean(ns == Nmax), Preject = mean(rej))
}
sim <- sim_sprt(0.5, 0.7, 0.05, 0.2, 0.6, 50, 100000)
cat(sprintf("模拟 p=0.60, Nmax=50：ASN %.3f，P(N=50) %.4f，P(reject) %.4f\n",
            sim["ASN"], sim["PstopNmax"], sim["Preject"]))

# ---------- 5. 查看次数：Pocock 设计的最大/期望样本量 ----------
cat("\n== 5. 查看次数与效率（Pocock，双侧 alpha=0.05，power=0.9）==\n")
cat(sprintf("%2s %8s %10s %12s %12s %10s\n",
            "K", "c", "maxN/fix", "E[N]/fix H0", "E[N]/fix H1", "PstopK H1"))
for (K in c(1, 2, 3, 5, 10, 20)) {
  t <- seq_len(K) / K
  cK <- if (K == 1) qnorm(0.975) else pocock_boundary(K, 0.05, t)
  d <- uniroot(function(d) cross_prob(rep(cK, K), t, d) - 0.9,
               c(0, 10), tol = 1e-9)$root
  ratio <- (d / (qnorm(0.975) + qnorm(0.9)))^2
  p0 <- stage_probs(rep(cK, K), t, 0)
  p1 <- stage_probs(rep(cK, K), t, d)
  cat(sprintf("%2d %8.4f %10.4f %12.4f %12.4f %10.4f\n",
              K, cK, ratio, sum(t * p0) * ratio, sum(t * p1) * ratio, p1[K]))
}

# 模拟核对 K=5 的 E[t] 与末次停止概率。
cat("\n== 6. 模拟核对 Pocock K=5 ==\n")
K <- 5; t <- seq_len(K) / K; cK <- pocock_boundary(K, 0.05, t)
d <- uniroot(function(d) cross_prob(rep(cK, K), t, d) - 0.9,
             c(0, 10), tol = 1e-9)$root
Sigma <- outer(t, t, function(a, b) sqrt(pmin(a, b) / pmax(a, b)))
library(mvtnorm)
set.seed(20261104)
for (drift in c(0, d)) {
  Z <- rmvnorm(100000, mean = drift * sqrt(t), sigma = Sigma)
  first <- apply(abs(Z) > cK, 1, function(r) { w <- which(r); if (length(w)) w[1] else K })
  cat(sprintf("drift %.4f：E[t] %.4f，P(stop at K) %.4f\n",
              drift, mean(t[first]), mean(first == K)))
}
