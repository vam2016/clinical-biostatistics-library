# ============================================================
# 第 00 讲　复算脚本
# 图 0.1：K 次等距查看的总 I 类错误
#   - 不调整：每次都用 ±z_{1-alpha/2}
#   - Bonferroni：每次用 ±z_{1-alpha/(2K)}
#   - 常数边界：反解 c 使总错误率 = alpha
# 方法：在 B(t) 尺度上做 Armitage–McPherson 递推，
#       每段用辛普森积分；K=5 另用 mvtnorm 交叉核对。
# 运行：Rscript code/chapter-00.R
# ============================================================

simpson <- function(y, x) {
  n <- length(x)
  if (n %% 2 == 0) { y <- y[-n]; x <- x[-n]; n <- n - 1 }
  h <- (x[n] - x[1]) / (n - 1)
  h / 3 * (y[1] + y[n] + 4 * sum(y[seq(2, n - 1, 2)]) + 2 * sum(y[seq(3, n - 2, 2)]))
}

crossprob <- function(K, crit, t = (1:K) / K, n = 401) {
  if (K == 1) return(2 * pnorm(-crit))
  g <- function(lo, hi) seq(lo, hi, length.out = n)
  x <- g(-crit * sqrt(t[1]), crit * sqrt(t[1]))
  dens <- dnorm(x, 0, sqrt(t[1]))
  for (k in 2:K) {
    dt <- t[k] - t[k - 1]
    xn <- g(-crit * sqrt(t[k]), crit * sqrt(t[k]))
    dens <- sapply(xn, function(b) simpson(dens * dnorm(b - x, 0, sqrt(dt)), x))
    x <- xn
  }
  1 - simpson(dens, x)
}

alpha <- 0.05
cat("== 图 0.1：K 次等距查看，双侧，alpha = 0.05 ==\n")
cat(sprintf("%4s %12s %12s %12s %12s\n",
            "K", "naive", "naive/alpha", "Bonferroni", "bonf crit"))
for (K in c(1, 2, 3, 5, 10, 20)) {
  naive <- crossprob(K, qnorm(1 - alpha / 2))
  bc <- qnorm(1 - alpha / (2 * K))
  bonf <- crossprob(K, bc)
  cat(sprintf("%4d %12.6f %12.2f %12.6f %12.4f\n",
              K, naive, naive / alpha, bonf, bc))
}

cat("\n== 常数边界：反解 c 使总错误率 = 0.05 ==\n")
cat(sprintf("%4s %12s %12s\n", "K", "c", "per-look alpha"))
for (K in c(2, 3, 5, 10, 20)) {
  cc <- uniroot(function(c) crossprob(K, c) - alpha, c(1.5, 4))$root
  cat(sprintf("%4d %12.5f %12.6f\n", K, cc, 2 * pnorm(-cc)))
}

cat("\n== mvtnorm 交叉核对（K = 5，Z 尺度，等相关结构 corr(Z(s),Z(t))=sqrt(s/t)）==\n")
suppressPackageStartupMessages(library(mvtnorm))
K <- 5; tt <- (1:K) / K
S <- outer(tt, tt, function(a, b) sqrt(pmin(a, b) / pmax(a, b)))
cat(sprintf("naive:       mvtnorm %.6f  vs 递推 %.6f\n",
            1 - pmvnorm(lower = rep(-1.96, K), upper = rep(1.96, K),
                        corr = S, algorithm = GenzBretz(maxpts = 2e6))[1],
            crossprob(K, 1.96)))
cc <- 2.41318
cat(sprintf("const 2.413: mvtnorm %.6f  vs 递推 %.6f\n",
            1 - pmvnorm(lower = rep(-cc, K), upper = rep(cc, K),
                        corr = S, algorithm = GenzBretz(maxpts = 2e6))[1],
            crossprob(K, cc)))

cat("\n== 运行环境 ==\n")
cat(R.version.string, "\n")
cat("mvtnorm", as.character(packageVersion("mvtnorm")), "\n")
