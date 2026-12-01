# 第 20 章　协变量校正
# 复算：不可合并性（条件 OR vs 边际 OR）、RD/RR 的可合并性、
#       分层随机化与分析校正的方差分解、ANCOVA/ANHECOVA/g 计算的等价性、
#       预测无偏性在规范链接与非规范链接下的差别
# 仅用 base R。运行环境：R 4.6.0 (2026-04-24)。

expit <- function(x) 1 / (1 + exp(-x))

# ---------------------------------------------------------------
# 1. 不可合并性：二元协变量 X~Bern(0.5)，logit 模型无交互
#    logit P(Y=1|Z,X) = alpha + beta Z + gamma X
#    条件 OR = exp(beta)（恒定）；边际 OR 由 g 计算得到
# ---------------------------------------------------------------
marg <- function(alpha, beta, gamma) {
  p0 <- 0.5 * expit(alpha) + 0.5 * expit(alpha + gamma)
  p1 <- 0.5 * expit(alpha + beta) + 0.5 * expit(alpha + beta + gamma)
  c(p0 = p0, p1 = p1,
    mOR = (p1 / (1 - p1)) / (p0 / (1 - p0)),
    mRD = p1 - p0,
    mRR = p1 / p0)
}
# 反解 alpha 使边际基线风险 = p0
solveAlpha <- function(p0, gamma) {
  f <- function(a) 0.5 * expit(a) + 0.5 * expit(a + gamma) - p0
  uniroot(f, c(-30, 30), tol = 1e-12)$root
}

cat("== 1. 条件 OR 与边际 OR（beta = log 0.5，条件 OR = 0.5）==\n")
beta <- log(0.5)
for (gam in c(0, 1, 2)) {
  for (p0 in c(0.05, 0.2, 0.5, 0.8)) {
    a <- solveAlpha(p0, gam)
    m <- marg(a, beta, gam)
    cat(sprintf("gamma=%.0f 边际基线风险=%.2f | 条件 OR %.3f | 边际 OR %.4f | 边际 RD %+.4f | 边际 RR %.4f\n",
                gam, p0, exp(beta), m[["mOR"]], m[["mRD"]], m[["mRR"]]))
  }
}
cat("结论：条件 OR 恒为 0.500；边际 OR 随基线风险升高而趋近 1（衰减）。\n")
cat("      RD 与 RR 也在变，但边际值始终落在条件值之间（可合并）；OR 可以落在外面。\n")

# RD/RR 的可合并性核对：边际 = 按 X 分布加权的条件值
cat("\nRD/RR 可合并性核对（gamma=1, p0=0.2, 条件 OR=0.5）：\n")
a <- solveAlpha(0.2, 1); m <- marg(a, beta, 1)
rd0 <- expit(a + beta) - expit(a)
rd1 <- expit(a + beta + 1) - expit(a + 1)
rr0 <- expit(a + beta) / expit(a)
rr1 <- expit(a + beta + 1) / expit(a + 1)
cat(sprintf("  条件 RD: X=0 %+.4f, X=1 %+.4f -> 加权 %.4f（边际 %.4f）\n",
            rd0, rd1, 0.5 * rd0 + 0.5 * rd1, m[["mRD"]]))
cat(sprintf("  条件 RR: X=0 %.4f, X=1 %.4f -> 边际 %.4f（落在两者之间，但不是简单加权平均）\n",
            rr0, rr1, m[["mRR"]]))
cat(sprintf("  条件 OR: X=0 %.4f, X=1 %.4f（恒定）；边际 %.4f 不等于 0.5，落在所有条件值之外\n",
            exp(beta), exp(beta), m[["mOR"]]))

# ---------------------------------------------------------------
# 2. 分层随机化与分析校正的方差分解（X ~ N(0,1)，K 个分位分层）
#    Y = tau*Z + beta*X + eps,  Var(X)=1, Var(eps)=1
#    rho2 = beta^2/(beta^2+1)
#    分层消除 between 部分；再校正连续 X 消除 within 部分
# ---------------------------------------------------------------
strataStats <- function(K) {
  q <- qnorm(seq(0, 1, length.out = K + 1))
  # 每个分位层的 E[X] 与 Var(X)
  ex <- numeric(K); vx <- numeric(K); pr <- diff(pnorm(q))
  for (k in 1:K) {
    a <- q[k]; b <- q[k + 1]
    pa <- pnorm(a); pb <- pnorm(b); d <- pb - pa
    ma <- if (is.finite(a)) dnorm(a) else 0
    mb <- if (is.finite(b)) dnorm(b) else 0
    ex[k] <- (ma - mb) / d
    vx[k] <- 1 + ((if (is.finite(a)) a * ma else 0) - (if (is.finite(b)) b * mb else 0)) / d - ex[k]^2
  }
  list(ex = ex, vx = vx, pr = pr,
       between = sum(pr * ex^2), within = sum(pr * vx))
}
cat("\n== 2. 分层数 K 与残余效率增益 ==\n")
for (K in c(1, 2, 4, 8, 16)) {
  s <- strataStats(K)
  cat(sprintf("K=%2d 层：between=%.4f within=%.4f（和=%.4f）\n",
              K, s$between, s$within, s$between + s$within))
}
cat("\n固定 rho2 = 0.4 时，分层已消除的方差比例与再校正连续 X 的残余增益：\n")
rho2 <- 0.4
for (K in c(1, 2, 4, 8, 16)) {
  s <- strataStats(K)
  cat(sprintf("  K=%2d：分层消除 %.4f；再校正连续 X 再消除 %.4f；合计 %.4f\n",
              K, rho2 * s$between, rho2 * s$within, rho2 * (s$between + s$within)))
}
cat("注：K=1 即不分层，全部增益来自分析校正；K 增大时残余增益趋于 0。\n")

# ---------------------------------------------------------------
# 3. 模拟：X 的均值不为零时，ANCOVA2 与 ANHECOVA/g 计算的分歧
#    Y = 1 + tau0*Z + beta*X + delta*Z*X + eps，X ~ N(2,1)
#    真实边际效应 = tau0 + delta*E[X] = 2 + 1*2 = 4
#    真实 X=0 处的条件效应 = tau0 = 2
# ---------------------------------------------------------------
set.seed(20261020)
n <- 200000
X <- rnorm(n, mean = 2, sd = 1); Z <- rbinom(n, 1, 0.5)
tau0 <- 2; beta <- 1; delta <- 1
Y <- 1 + tau0 * Z + beta * X + delta * Z * X + rnorm(n)

fitA  <- lm(Y ~ Z + X)
fitA2 <- lm(Y ~ Z * X)
Xc <- X - mean(X)
fitH <- lm(Y ~ Z * Xc)
# g 计算：分臂拟合，再在全部患者的 X 上预测并平均
m0 <- lm(Y[Z == 0] ~ X[Z == 0])
m1 <- lm(Y[Z == 1] ~ X[Z == 1])
g0 <- mean(coef(m0)[1] + coef(m0)[2] * X)
g1 <- mean(coef(m1)[1] + coef(m1)[2] * X)
cat("\n== 3. X~N(2,1)、含交互时的估计量（边际真值 4，X=0 处条件真值 2）==\n")
cat(sprintf("ANCOVA   beta_hat = %.4f\n", coef(fitA)["Z"]))
cat(sprintf("ANCOVA2  beta_hat = %.4f（未中心化：这是 X=0 处的条件效应）\n", coef(fitA2)["Z"]))
cat(sprintf("ANHECOVA beta_hat = %.4f\n", coef(fitH)["Z"]))
cat(sprintf("g 计算   差值     = %.4f\n", g1 - g0))
cat(sprintf("未校正   差值     = %.4f\n", mean(Y[Z == 1]) - mean(Y[Z == 0])))
cat("说明：ANCOVA2 未中心化时 beta 落在 X=0 处（2.0），不是边际效应（4.0）；\n")
cat("      中心化后（ANHECOVA）或对全部 X 平均（g 计算）都回到 4.0。\n")

# ---------------------------------------------------------------
# 4. 预测无偏性：规范链接（logistic）vs 非规范链接（log）
#    用 optim 直接最大化对数似然，避免 glm 在非规范链接下的收敛问题
# ---------------------------------------------------------------
set.seed(20261020)
n <- 4000
X <- rnorm(n); Z <- rbinom(n, 1, 0.5)
pr <- expit(-1 + 0.8 * Z + 0.6 * X)
Y <- rbinom(n, 1, pr)
Xm <- cbind(1, Z, X)
nll <- function(b, link) {
  eta <- as.vector(Xm %*% b)
  p <- if (link == "logit") expit(eta) else pmin(pmax(exp(eta), 1e-12), 1 - 1e-12)
  -sum(Y * log(p) + (1 - Y) * log(1 - p))
}
bL <- optim(c(0, 0, 0), nll, link = "logit", method = "BFGS",
            control = list(maxit = 2000, reltol = 1e-14))$par
bG <- optim(c(-1, 0, 0), nll, link = "log", method = "BFGS",
            control = list(maxit = 2000, reltol = 1e-14))$par
muL <- expit(as.vector(Xm %*% bL))
muG <- pmin(pmax(exp(as.vector(Xm %*% bG)), 1e-12), 1 - 1e-12)
cat("\n== 4. 预测无偏性（试验组内，n =", n, "）==\n")
cat(sprintf("logistic（规范链接）：预测均值 %.6f，观测均值 %.6f，差 %+.2e\n",
            mean(muL[Z == 1]), mean(Y[Z == 1]), mean(muL[Z == 1]) - mean(Y[Z == 1])))
cat(sprintf("log 链接（非规范）  ：预测均值 %.6f，观测均值 %.6f，差 %+.2e\n",
            mean(muG[Z == 1]), mean(Y[Z == 1]), mean(muG[Z == 1]) - mean(Y[Z == 1])))
cat("规范链接下差约 1e-8（优化器收敛精度）：含截距的 MLE 得分方程给出残差和为零。\n")
cat("非规范链接的得分方程不含这一等式，组内平均不再自动对齐。\n")

# ---------------------------------------------------------------
# 5. 效率增益：方差比 1 - rho2，等效样本量放大 1/(1-rho2)
# ---------------------------------------------------------------
cat("\n== 5. 校正的效率增益（简单随机化、线性、无交互）==\n")
for (r2 in c(0, 0.1, 0.2, 0.4, 0.6)) {
  cat(sprintf("rho2=%.1f -> 方差比 %.2f，等效样本量放大 %.2f 倍，CI 宽度比 %.3f\n",
              r2, 1 - r2, 1 / (1 - r2), sqrt(1 - r2)))
}
