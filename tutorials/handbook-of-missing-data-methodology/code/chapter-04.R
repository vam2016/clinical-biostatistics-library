# 第 4 章 R 复算：选择模型、模式混合模型与共享参数模型
# 教学实现，不是原书代码。所有模拟与计数均为教学构造，非原书数据。
.libPaths(c("/Users/lerist/work/Rlib", .libPaths()))
set.seed(2026)

cat("== 1. 2×2×2 选择模型：固定 psi2，观测数据拟合完全不变 ==\n")
# 构造的观测计数：完成者 2×2 表（行 Y1=0/1，列 Y2=0/1）与退出者的 Y1 边际
comp <- matrix(c(60, 25, 55, 84), 2, 2, byrow = TRUE)  # (Y1,Y2) = (0,0),(0,1),(1,0),(1,1)
drop_y1 <- c(30, 45)                                     # 退出者中 Y1=0/1 的人数
n_drop <- sum(drop_y1)

# 参数：pi00,pi01,pi10（pi11 由总和为 1 决定），psi0,psi1；psi2 固定
# phi_st = logistic(psi0 + psi1*s + psi2*t)，s,t 取 0/1
obs_loglik <- function(par, psi2) {
  q <- c(par[1], par[2], par[3], 0)
  e <- exp(q - max(q)); pp <- e / sum(e)
  P <- matrix(pp, 2, 2, byrow = TRUE)  # 行 s，列 t
  psi0 <- par[4]; psi1 <- par[5]
  phi <- matrix(0, 2, 2)
  for (s in 0:1) for (t in 0:1) phi[s + 1, t + 1] <- plogis(psi0 + psi1 * s + psi2 * t)
  ll <- 0
  for (s in 0:1) for (t in 0:1) ll <- ll + comp[s + 1, t + 1] * log(P[s + 1, t + 1] * phi[s + 1, t + 1])
  for (s in 0:1) {
    pr <- sum(P[s + 1, ] * (1 - phi[s + 1, ]))
    ll <- ll + drop_y1[s + 1] * log(pr)
  }
  -ll
}

cat(sprintf("观测计数：完成者 (0,0)=%d, (0,1)=%d, (1,0)=%d, (1,1)=%d；退出者 Y1=0/1：%d/%d\n",
            comp[1,1], comp[1,2], comp[2,1], comp[2,2], drop_y1[1], drop_y1[2]))
cat("psi2      -2 log L     退出者预测 (0,0)  (0,1)  (1,0)  (1,1)   P(Y2=1|V4)\n")
for (psi2 in c(-2, -1, 0, 1, 2)) {
  best <- NULL
  for (k in 1:5) {
    st <- c(rnorm(3, 0, 0.5), runif(1, -2, 2), runif(1, -1, 1))
    fit <- optim(st, obs_loglik, psi2 = psi2, method = "BFGS",
                 control = list(maxit = 500, reltol = 1e-10))
    if (is.null(best) || fit$value < best$value) best <- fit
  }
  par <- best$par
  q <- c(par[1], par[2], par[3], 0); e <- exp(q - max(q)); pp <- e / sum(e)
  P <- matrix(pp, 2, 2, byrow = TRUE)
  phi <- matrix(0, 2, 2)
  for (s in 0:1) for (t in 0:1) phi[s + 1, t + 1] <- plogis(par[4] + par[5] * s + psi2 * t)
  pred <- matrix(0, 2, 2)
  for (s in 0:1) {
    pr <- sum(P[s + 1, ] * (1 - phi[s + 1, ]))
    pred[s + 1, ] <- drop_y1[s + 1] * P[s + 1, ] * (1 - phi[s + 1, ]) / pr
  }
  # 第 4 次访视（Y2=1）的边际比例：完成者观测 + 退出者填补
  p4 <- (comp[1,2] + comp[2,2] + pred[1,2] + pred[2,2]) / (sum(comp) + n_drop)
  cat(sprintf("%+4.1f    %10.4f   %8.2f %7.2f %7.2f %7.2f      %.3f\n",
              psi2, 2 * best$value, pred[1,1], pred[1,2], pred[2,1], pred[2,2], p4))
}
cat("说明：每个 psi2 都达到同一个观测数据似然（饱和），但退出者填补计数与 P(Y2=1) 截然不同。\n")

cat("\n== 2. 模式混合模型的识别性限制：CCMV、NCMV、ACMV ==\n")
# 教学构造：三个退出模式，模式 1 只观测 Y1，模式 2 观测 (Y1,Y2)，模式 3 完整
# 模式 1 的 Y1 分布：N(0,1)；模式 2 的 (Y1,Y2)：均值 (0,0.5)，相关系数 0.6
# 模式 3 的 (Y1,Y2,Y3)：均值 (0,1,2)，相邻相关 0.6
alpha <- c(0.2, 0.3, 0.5)   # 三个模式的比例
rho <- 0.6
mu2_2 <- 0.5; mu2_3 <- 1.0
y1 <- 0.8                    # 以 Y1=0.8 为例
e_ccmv <- mu2_3 + rho * (y1 - 0)   # 从完成者（模式 3）借
e_ncmv <- mu2_2 + rho * (y1 - 0)   # 从最近的模式 2 借
w2 <- alpha[2] * dnorm(y1, 0, 1)
w3 <- alpha[3] * dnorm(y1, 0, 1)
e_acmv <- (w2 * e_ncmv + w3 * e_ccmv) / (w2 + w3)
cat(sprintf("在 Y1=%.1f 处，模式 1 的 Y2 条件均值：CCMV=%.3f，NCMV=%.3f，ACMV=%.3f\n",
            y1, e_ccmv, e_ncmv, e_acmv))
cat(sprintf("ACMV 权重：模式 2 占 %.3f，模式 3 占 %.3f\n", w2/(w2+w3), w3/(w2+w3)))
# 因为 E[Y1]=0，模式 1 中 Y2 的边际均值就等于条件均值在 Y1=0 处的截距
cat(sprintf("模式 1 的 Y2 边际均值：CCMV=%.3f，NCMV=%.3f，ACMV=%.3f\n",
            mu2_3, mu2_2, (w2 * mu2_2 + w3 * mu2_3) / (w2 + w3)))
cat("三种限制都精确拟合同一批观测数据，却给出不同的未观测均值。\n")

# 高斯求积（Golub-Welsch），用于对未观测的随机效应积分
gauss_hermite <- function(n) {
  i <- 1:(n - 1)
  J <- matrix(0, n, n)
  J[cbind(i, i + 1)] <- sqrt(i / 2); J[cbind(i + 1, i)] <- sqrt(i / 2)
  e <- eigen(J, symmetric = TRUE)
  list(x = e$values * sqrt(2), w = (e$vectors[1, ]^2) * sqrt(pi))
}

cat("\n== 3. 共享参数模型：条件独立 Y⊥R|b 仍诱导 NMAR ==\n")
# Y|b ~ N(1 + b, 0.5^2)，R|b ~ Bernoulli(logistic(psi0 + psi1*b))
muY <- 1; sigY <- 0.5; psi0 <- -0.2; psi1 <- 1.2
gh2 <- gauss_hermite(30)
grid <- seq(-0.5, 3.0, by = 0.5)
cat("  y    P(R=1|Y=y)   （用数值积分对 b 求边际）\n")
for (y in grid) {
  lik <- (gh2$w / sqrt(pi)) * dnorm(y, muY + gh2$x, sigY)
  num <- sum(lik * plogis(psi0 + psi1 * gh2$x))
  den <- sum(lik)
  cat(sprintf("%4.1f     %.4f\n", y, num / den))
}
cat("说明：给定 b 时 Y 与 R 条件独立，但边际上 P(R=1|Y=y) 随 y 变化，机制是 NMAR。\n")
