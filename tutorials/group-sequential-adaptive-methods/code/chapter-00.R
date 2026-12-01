# ============================================================
# 第 00 讲复算：反复查看、Pocock 与 O'Brien–Fleming 边界
# 原书：Jennison & Turnbull, Group Sequential and Adaptive Methods
#       for Clinical Trials, 2e (2026)
# 说明：本脚本只复算第 00 讲图 0.1 与正文引用的数字；
#       边界递推是自写实现（本机未安装 gsDesign / rpact），
#       并用 mvtnorm 的多元正态概率做交叉核对。
# 运行：Rscript code/chapter-00.R
# ============================================================

simpson <- function(y, x) {
  n <- length(x)
  if (n %% 2 == 0) {
    y <- y[-n]
    x <- x[-n]
    n <- n - 1
  }
  h <- (x[n] - x[1]) / (n - 1)
  s <- y[1] + y[n]
  if (n > 2) {
    odd <- seq(2, n - 1, by = 2)
    even <- seq(3, n - 2, by = 2)
    s <- s + 4 * sum(y[odd]) + 2 * sum(y[even])
  }
  s * h / 3
}

# 双侧对称边界 bounds（Z 尺度）下的首次越界概率。
# t 为信息分数；drift = theta * sqrt(I_K) = E[Z_K]。
cross_prob <- function(bounds, t, drift = 0, n = 121) {
  if (n %% 2 == 0) n <- n + 1
  K <- length(bounds)
  if (K == 1) return(2 * pnorm(-bounds[1] - drift))
  x <- seq(-bounds[1] * sqrt(t[1]), bounds[1] * sqrt(t[1]), length.out = n)
  dens <- dnorm(x, mean = drift * t[1], sd = sqrt(t[1]))
  for (k in 2:K) {
    dt <- t[k] - t[k - 1]
    xn <- seq(-bounds[k] * sqrt(t[k]), bounds[k] * sqrt(t[k]), length.out = n)
    nd <- numeric(n)
    for (j in seq_len(n)) {
      b <- xn[j]
      vals <- dens * dnorm(b - x - drift * dt, sd = sqrt(dt))
      nd[j] <- simpson(vals, x)
    }
    x <- xn
    dens <- nd
  }
  1 - simpson(dens, x)
}

pocock_boundary <- function(K, alpha, t = seq_len(K) / K) {
  f <- function(c) cross_prob(rep(c, K), t) - alpha
  uniroot(f, c(0.2, 8), tol = 1e-10)$root
}

obf_boundary <- function(K, alpha, t = seq_len(K) / K) {
  f <- function(C) cross_prob(C / sqrt(t), t) - alpha
  C <- uniroot(f, c(0.2, 8), tol = 1e-10)$root
  list(C = C, bounds = C / sqrt(t))
}

naive_error <- function(K, alpha, t = seq_len(K) / K) {
  cross_prob(rep(qnorm(1 - alpha / 2), K), t)
}

bonferroni_error <- function(K, alpha, t = seq_len(K) / K) {
  cross_prob(rep(qnorm(1 - alpha / (2 * K)), K), t)
}

cat("R version:", R.version.string, "\n\n")

cat("== 1. 反复查看：naive 与 Bonferroni（alpha = 0.05）==\n")
cat(sprintf("%2s %12s %14s\n", "K", "naive", "Bonferroni"))
for (K in c(1, 2, 3, 5, 10, 20)) {
  cat(sprintf("%2d %12.6f %14.6f\n", K, naive_error(K, 0.05), bonferroni_error(K, 0.05)))
}

cat("\n== 2. Pocock 与 OBF 边界（alpha = 0.05，等距查看）==\n")
cat(sprintf("%2s %10s %12s %10s %12s %12s %12s\n",
            "K", "Pocock c", "Pocock err", "OBF C", "OBF err",
            "OBF c1", "OBF cK"))
for (K in c(2, 3, 4, 5, 10)) {
  t <- seq_len(K) / K
  pc <- pocock_boundary(K, 0.05, t)
  ob <- obf_boundary(K, 0.05, t)
  cat(sprintf("%2d %10.6f %12.8f %10.6f %12.8f %12.6f %12.6f\n",
              K, pc, cross_prob(rep(pc, K), t), ob$C,
              cross_prob(ob$bounds, t), ob$bounds[1], ob$bounds[K]))
}

cat("\n== 3. K = 5 的逐次边界 ==\n")
K <- 5
t <- seq_len(K) / K
pc <- pocock_boundary(K, 0.05, t)
ob <- obf_boundary(K, 0.05, t)
cat(sprintf("%2s %10s %10s %10s\n", "k", "t_k", "Pocock", "OBF"))
for (k in seq_len(K)) {
  cat(sprintf("%2d %10.3f %10.6f %10.6f\n", k, t[k], pc, ob$bounds[k]))
}

cat("\n== 4. 典型联合分布的相关结构（K = 5）==\n")
cat(sprintf("corr(Z_1, Z_5) = %.6f\n", sqrt(t[1] / t[5])))
cat(sprintf("corr(Z_2, Z_5) = %.6f\n", sqrt(t[2] / t[5])))
cat(sprintf("corr(Z_3, Z_5) = %.6f\n", sqrt(t[3] / t[5])))
cat(sprintf("corr(Z_4, Z_5) = %.6f\n", sqrt(t[4] / t[5])))

cat("\n== 5. mvtnorm 交叉核对（K = 5）==\n")
library(mvtnorm)
Sigma <- outer(t, t, function(a, b) sqrt(pmin(a, b) / pmax(a, b)))
check <- function(bounds, label) {
  p <- pmvnorm(lower = -bounds, upper = bounds, mean = rep(0, K),
               corr = Sigma, algorithm = GenzBretz(abseps = 1e-12, maxpts = 1e6))
  cat(sprintf("%-22s 递推 %.8f   mvtnorm %.8f   差 %+.2e\n",
              label, cross_prob(bounds, t), 1 - as.numeric(p),
              1 - as.numeric(p) - cross_prob(bounds, t)))
}
check(rep(qnorm(0.975), K), "naive ±1.96")
check(rep(pc, K), "Pocock c")
check(ob$bounds, "OBF")
check(rep(qnorm(1 - 0.05 / (2 * K)), K), "Bonferroni")

cat("\n== 6. 读图用的默认值（K = 5, alpha = 0.05）==\n")
cat(sprintf("naive 实际 I 类错误 = %.6f（名义 0.05 的 %.2f 倍）\n",
            naive_error(K, 0.05), naive_error(K, 0.05) / 0.05))
cat(sprintf("Pocock c = %.4f；OBF C = %.4f；OBF 首末边界 %.4f / %.4f\n",
            pc, ob$C, ob$bounds[1], ob$bounds[K]))
