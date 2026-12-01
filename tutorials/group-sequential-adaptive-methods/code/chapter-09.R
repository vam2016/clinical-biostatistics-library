# 第 9 章复算：序贯检验后的分析
# 运行环境：R 4.6.0（2026-11-04 实际运行）
# 方法：子密度的一维 Armitage 递推 + 梯形积分；置信区间用 mvtnorm 反演。

trapz <- function(x, y) sum(diff(x) * (head(y, -1) + tail(y, -1)) / 2)

# 四阶段 WT 设计：Delta=0.25, alpha=0.05, power 0.8 at theta=+-1
C <- list(c(-2.988, 2.988), c(-2.513, 2.513), c(-2.271, 2.271), c(Inf, Inf))
I <- 2.09 * (1:4)
D <- diff(c(0, I))
z <- seq(-8, 8, length = 4001)

subdens <- function(theta) {
  g <- vector("list", 4); p <- vector("list", 4)
  g[[1]] <- dnorm(z - theta * sqrt(I[1]))
  p[[1]] <- ifelse(z < C[[1]][1] | z > C[[1]][2], g[[1]], 0)
  for (k in 2:4) {
    idx <- which(z >= C[[k - 1]][1] & z <= C[[k - 1]][2])
    u <- z[idx]
    wu <- c(diff(u) / 2, 0) + c(0, diff(u) / 2)
    M <- dnorm(outer(z * sqrt(I[k]), u * sqrt(I[k - 1]), "-") - D[k] * theta,
               sd = sqrt(D[k])) * sqrt(I[k])
    g[[k]] <- as.vector(M %*% (g[[k - 1]][idx] * wu))
    p[[k]] <- ifelse(z < C[[k]][1] | z > C[[k]][2], g[[k]], 0)
  }
  p
}

cat("===== 1. WT 子密度与停止概率 =====\n")
for (th in c(0, 1)) {
  p <- subdens(th)
  pr <- sapply(p, function(v) trapz(z, v))
  ET <- sum((1:4) * pr)
  EI <- sum(I * pr)
  cat(sprintf("theta=%d: probs %.4f %.4f %.4f %.4f | E(T)=%.3f E(I)=%.3f\n",
              th, pr[1], pr[2], pr[3], pr[4], ET, EI))
}
cat("书 theta=0: 0.0028 0.0109 0.0167 0.9696; E(T)=3.953; E(I)=8.261\n")
cat("书 theta=1: 0.0934 0.3520 0.2995 0.2551; E(T)=3.003;（与 E(T) 不自洽）\n")

cat("\n===== 2. MLE 偏差函数与调整估计（WT 教学复算）=====\n")
biasfun <- function(th) {
  p <- subdens(th)
  sum(sapply(1:4, function(k) trapz(z, p[[k]] * z / sqrt(I[k])))) - th
}
ths <- seq(-2, 2, by = 0.1)
b <- sapply(ths, biasfun)
cat(sprintf("MLE bias range: %.3f to %.3f\n", min(b), max(b)))

Eadj <- function(th, iterate = FALSE) {
  p <- subdens(th)
  total <- 0
  for (k in 1:4) {
    val <- z / sqrt(I[k])
    est <- val - approx(ths, b, val, rule = 2)$y
    if (iterate) {
      for (it in 1:20) est <- val - approx(ths, b, est, rule = 2)$y
    }
    total <- total + trapz(z, p[[k]] * est)
  }
  total - th
}
bs <- sapply(ths, function(t) Eadj(t, FALSE))
bi <- sapply(ths, function(t) Eadj(t, TRUE))
cat(sprintf("simple adjusted bias range: %.3f to %.3f\n", min(bs), max(bs)))
cat(sprintf("iteratively adjusted bias range: %.3f to %.3f\n", min(bi), max(bi)))

cat("\n===== 3. 停止后的报告：T=2, Z=2.600 =====\n")
I2 <- I[2]
theta_hat <- 2.600 / sqrt(I2)
cat(sprintf("MLE = %.3f\n", theta_hat))

library(mvtnorm)
rho <- sqrt(I[1] / I[2])
Sig <- matrix(c(1, rho, rho, 1), 2, 2)
b1 <- C[[1]][2]; a1 <- C[[1]][1]; b2 <- C[[2]][2]
upper <- function(th) {
  pnorm(b1, mean = th * sqrt(I[1]), lower.tail = FALSE) +
    pmvnorm(lower = c(a1, 2.600), upper = c(b1, Inf),
            mean = th * sqrt(I[1:2]), sigma = Sig)[1]
}
lower <- function(th) {
  pnorm(a1, mean = th * sqrt(I[1])) +
    pmvnorm(lower = c(a1, -Inf), upper = c(b1, 2.600),
            mean = th * sqrt(I[1:2]), sigma = Sig)[1]
}
cat(sprintf("one-sided upper P = %.5f; two-sided P = %.5f\n",
            upper(0), 2 * upper(0)))
lo <- uniroot(function(t) upper(t) - 0.025, c(-10, 5))$root
hi <- uniroot(function(t) lower(t) - 0.025, c(-5, 10))$root
cat(sprintf("stage-wise 95%% CI = (%.3f, %.3f)\n", lo, hi))
cat(sprintf("naive 95%% CI = (%.3f, %.3f)\n",
            theta_hat - 1.96 / sqrt(I2), theta_hat + 1.96 / sqrt(I2)))

b0 <- approx(ths, b, theta_hat)$y
simple <- theta_hat - b0
adjusted <- simple
for (i in 1:20) adjusted <- theta_hat - approx(ths, b, adjusted, rule = 2)$y
cat(sprintf("bias at MLE = %.3f; simple = %.3f; iterative = %.3f\n",
            b0, simple, adjusted))

cat("\n===== 4. 两阶段偏差公式核对 =====\n")
two_stage_bias <- function(theta, a, b, I1) {
  (exp(-(b - theta * sqrt(I1))^2 / 2) - exp(-(a - theta * sqrt(I1))^2 / 2)) /
    (2 * sqrt(2 * pi * I1))
}
for (th in c(-1, 0, 1)) {
  cat(sprintf("theta=%2d bias=%.5f\n", th, two_stage_bias(th, -2, 2, 1)))
}
