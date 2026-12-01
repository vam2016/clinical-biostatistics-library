# ============================================================
# 第 08 讲：预后模型、缺失数据与多重填补
# 教学实现，不是原书代码；模拟数据为教学构造，非原书数据。
# 运行：Rscript code/chapter-08.R
# ============================================================

local_lib <- "/Users/lerist/work/Rlib"
if (dir.exists(local_lib)) .libPaths(c(local_lib, .libPaths()))

suppressMessages(library(MASS))

# ------------------------------------------------------------
cat("=== 1. 合并顺序：填补内算性能 vs 先合并预测 ===\n")
cat("线性模型 Y = Xb + e，sigma = 1，n = 60，p = 5 个参数（含截距），\n")
cat("X 各列 N(0,1)、独立；500 次重复，每次 K = 20 个参数抽样。\n\n")

set.seed(20261123)
n <- 60; p <- 5; K <- 20; R <- 500
X <- cbind(1, matrix(rnorm(n * (p - 1)), n, p - 1))
btrue <- c(0.5, 0.4, -0.3, 0.2, 0.1)
V <- solve(crossprod(X))            # (X'X)^{-1}，sigma = 1

msp_within <- numeric(R)
msp_pool <- numeric(R)
for (r in 1:R) {
  y <- as.vector(X %*% btrue) + rnorm(n)
  bhat <- as.vector(solve(crossprod(X), crossprod(X, y)))
  Bdraw <- mvrnorm(K, bhat, V)
  # 填补内：每个 b_k 各自的样本内 MSPE，再平均
  msp_within[r] <- mean(apply(Bdraw, 1, function(b) mean((y - X %*% b)^2)))
  # 先合并预测：平均 b，再算一次 MSPE
  bbar <- colMeans(Bdraw)
  msp_pool[r] <- mean((y - X %*% bbar)^2)
}
cat("填补内平均 MSPE：", round(mean(msp_within), 4), "\n")
cat("先合并预测的 MSPE：", round(mean(msp_pool), 4), "\n")
cat("理论近似：填补内 ~ sigma^2 = 1；先合并 ~ 1 - (p/n)(1-1/K) =",
    round(1 - (p / n) * (1 - 1 / K), 4), "\n")
cat("读法：两种顺序都不是「错」的，它们估计的是不同的目标；\n")
cat("式 (8.1) 的估计目标是「用真参数对总体个体预测」的性能。\n\n")

# ------------------------------------------------------------
cat("=== 2. 表观 R^2 的乐观度与调整 R^2 ===\n")
cat("n = 50，p = 5 个预测变量（另含截距）；开发样本拟合，独立大样本评估。\n")
cat("线性模型，真实 R^2 = 0.5；重复 500 次。\n\n")

set.seed(20261124)
n_tr <- 50; n_te <- 5000; p2 <- 5; R2 <- 500
r2_app <- numeric(R2); r2_adj <- numeric(R2); r2_test <- numeric(R2)
b <- c(0, rep(0.4, p2))
sig2 <- sum(b[-1]^2) * (1 - 0.5) / 0.5   # Var(Xb)=p*0.4^2=0.8；R^2=0.5
for (r in 1:R2) {
  Xtr <- cbind(1, matrix(rnorm(n_tr * p2), n_tr, p2))
  Xte <- cbind(1, matrix(rnorm(n_te * p2), n_te, p2))
  ytr <- as.vector(Xtr %*% b) + rnorm(n_tr, 0, sqrt(sig2))
  yte <- as.vector(Xte %*% b) + rnorm(n_te, 0, sqrt(sig2))
  fit <- lm(ytr ~ Xtr - 1)
  r2_app[r] <- summary(fit)$r.squared
  r2_adj[r] <- summary(fit)$adj.r.squared
  yhat <- as.vector(Xte %*% coef(fit))
  r2_test[r] <- 1 - sum((yte - yhat)^2) / sum((yte - mean(yte))^2)
}
cat("表观 R^2 均值：", round(mean(r2_app), 4), "\n")
cat("调整 R^2 均值：", round(mean(r2_adj), 4), "\n")
cat("独立验证 R^2 均值：", round(mean(r2_test), 4), "\n")
cat("乐观度（表观 - 验证）：", round(mean(r2_app - r2_test), 4), "\n")
cat("相对总体真值 0.5 的乐观度：", round(mean(r2_app) - 0.5, 4), "\n")
cat("独立验证相对总体真值的损失：", round(0.5 - mean(r2_test), 4), "\n")
cat("近似公式 (1-R^2)(p+1)/n =", round((1 - 0.5) * (p2 + 1) / n_tr, 4), "\n")
cat("读法：调整 R^2 估计的是总体模型的 R^2；独立验证的 R^2 还包含\n")
cat("系数估计误差造成的损失，因此在 n = 50 时更低。\n\n")

# ------------------------------------------------------------
cat("=== 3. 实施时缺失处理的 MSPE ===\n")
cat("Y = X1 + b2 X2 + e，X2 = rho X1 + sqrt(1-rho^2) Z，e,Z ~ N(0,1)；\n")
cat("X2 以比例 pi 完全随机缺失。训练 n = 2000 拟合完整数据模型，\n")
cat("测试 n = 20000，比较三种实施处理。\n\n")

set.seed(20261125)
n_tr3 <- 2000; n_te3 <- 20000; b2 <- 1; rho <- 0.6; pi <- 0.4
gen <- function(n) {
  x1 <- rnorm(n)
  x2 <- rho * x1 + sqrt(1 - rho^2) * rnorm(n)
  y <- x1 + b2 * x2 + rnorm(n)
  data.frame(x1 = x1, x2 = x2, y = y)
}
tr <- gen(n_tr3); te <- gen(n_te3)
fit3 <- lm(y ~ x1 + x2, data = tr)

te_miss <- te
mis <- runif(n_te3) < pi
te_miss$x2[mis] <- NA
mean_x2 <- mean(tr$x2)
x2hat <- predict(lm(x2 ~ x1, data = tr), newdata = te_miss)

msp <- function(y, yhat) mean((y - yhat)^2)
p_complete <- predict(fit3, newdata = te_miss)
p_mean <- predict(fit3, newdata = transform(te_miss, x2 = ifelse(is.na(x2), mean_x2, x2)))
p_cond <- predict(fit3, newdata = transform(te_miss, x2 = ifelse(is.na(x2), x2hat, x2)))

cat("完整数据（模型在完整测试数据上）：",
    round(msp(te$y, predict(fit3, newdata = te)), 4), "\n")
cat("实施时均值填补：", round(msp(te$y, p_mean), 4), "\n")
cat("实施时条件均值（X2 ~ X1）：", round(msp(te$y, p_cond), 4), "\n")
cat("理论：完整 1；均值 1 + pi*b2^2 =", round(1 + pi * b2^2, 4),
    "；条件 1 + pi*b2^2*(1-rho^2) =",
    round(1 + pi * b2^2 * (1 - rho^2), 4), "\n")
cat("说明：模型都在完整训练数据上拟合；差异只来自实施时的缺失处理。\n")
cat("若训练时也用均值填补拟合模型，还会有额外的系数偏倚。\n")
