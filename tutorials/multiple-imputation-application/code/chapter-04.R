# ============================================================
# 第 04 讲：二元与有序数据的多重填补
# 教学实现，不是原书代码；模拟数据为教学构造，非原书数据。
# 运行：Rscript code/chapter-04.R
# ============================================================

local_lib <- "/Users/lerist/work/Rlib"
if (dir.exists(local_lib)) .libPaths(c(local_lib, .libPaths()))

cat("=== 1. 教学构造：连续 + 二元混合数据，MAR 缺失 ===\n")
cat("n = 400；X ~ N(0,1)，Z ~ Bern(0.5)，Y ~ Bern(expit(-0.5 + 0.8X + 0.7Z))。\n")
cat("缺失：X 的缺失依赖 Y 与 Z（MAR）；Z 有 15% MCAR；Y 完全观测。\n\n")

set.seed(20261119)
n <- 400
X <- rnorm(n)
Z <- rbinom(n, 1, 0.5)
Y <- rbinom(n, 1, plogis(-0.5 + 0.8 * X + 0.7 * Z))
p_miss_x <- plogis(-1.2 + 1.2 * Y + 0.4 * Z)
Xmiss <- runif(n) < p_miss_x
Zmiss <- runif(n) < 0.15
dat <- data.frame(X = X, Z = Z, Y = Y)
dat$X[Xmiss] <- NA
dat$Z[Zmiss] <- NA
cat("X 缺失", sum(Xmiss), "；Z 缺失", sum(Zmiss), "；完整记录",
    sum(complete.cases(dat)), "/", n, "\n\n")

pool_rubin <- function(est, vars) {
  K <- nrow(est)
  qbar <- colMeans(est)
  ubar <- colMeans(vars)
  b <- apply(est, 2, var)
  Tvar <- ubar + (1 + 1 / K) * b
  fmi <- (1 + 1/K) * b / Tvar
  df <- (K - 1) / fmi^2
  se <- sqrt(Tvar)
  data.frame(term = colnames(est), est = qbar, se = se, fmi = fmi,
             lo = qbar - qt(0.975, df) * se, hi = qbar + qt(0.975, df) * se)
}

cat("=== 2. 完整记录 vs FCS（mice） vs 多元正态 + 自适应取整 ===\n")
crfit <- glm(Y ~ X + Z, family = binomial, data = dat)
cat("完整记录（n =", sum(complete.cases(dat)), "）：\n")
print(round(summary(crfit)$coefficients, 3))

suppressMessages(library(mice))
K <- 30
dat_fcs <- dat
 dat_fcs$Z <- factor(dat_fcs$Z)
 dat_fcs$Y <- factor(dat_fcs$Y)
 imp_fcs <- mice(dat_fcs, m = K, method = c("norm", "logreg", ""),
                printFlag = FALSE, seed = 20261119)
fits <- with(imp_fcs, glm(Y ~ X + Z, family = binomial))
fcs <- summary(pool(fits), conf.int = TRUE)
cat("\nFCS（mice，X 用 norm、Z 用 logreg、Y 完整）：\n")
print(data.frame(term = fcs$term, est = round(fcs$estimate, 3),
                 se = round(fcs$std.error, 3), lo = round(fcs$`2.5 %`, 3),
                 hi = round(fcs$`97.5 %`, 3)), row.names = FALSE)

# 多元正态：三个变量都当连续，填补后取整
dat_num <- dat
dat_num$Z <- as.numeric(dat_num$Z)
dat_num$Y <- as.numeric(dat_num$Y)
imp_norm <- mice(dat_num, m = K, method = "norm", printFlag = FALSE,
                 seed = 20261119)

adaptive_round <- function(vals, obs) {
  ybar <- mean(c(vals[obs], vals[!obs]))
  cc <- ybar - qnorm(ybar) * sqrt(ybar * (1 - ybar))
  out <- as.integer(vals > cc)
  out[obs] <- vals[obs]
  out
}

simple_round <- function(vals, obs) {
  out <- as.integer(round(vals))
  out[out < 0] <- 0; out[out > 1] <- 1
  out[obs] <- vals[obs]
  out
}

run_round <- function(rounder) {
  est <- matrix(NA_real_, K, 3); vars <- matrix(NA_real_, K, 3)
  for (k in 1:K) {
    d <- complete(imp_norm, k)
    d$Z <- rounder(d$Z, !is.na(dat$Z))
    d$Y <- rounder(d$Y, !is.na(dat$Y))
    fit <- glm(Y ~ X + Z, family = binomial, data = d)
    est[k, ] <- coef(fit); vars[k, ] <- diag(vcov(fit))
  }
  colnames(est) <- colnames(vars) <- names(coef(fit))
  pool_rubin(est, vars)
}

mvn_simple <- run_round(simple_round)
mvn_adapt <- run_round(adaptive_round)

cat("\n多元正态 + 简单取整：\n")
print(data.frame(term = mvn_simple$term, est = round(mvn_simple$est, 3),
                 se = round(mvn_simple$se, 3), lo = round(mvn_simple$lo, 3),
                 hi = round(mvn_simple$hi, 3)), row.names = FALSE)
cat("\n多元正态 + 自适应取整：\n")
print(data.frame(term = mvn_adapt$term, est = round(mvn_adapt$est, 3),
                 se = round(mvn_adapt$se, 3), lo = round(mvn_adapt$lo, 3),
                 hi = round(mvn_adapt$hi, 3)), row.names = FALSE)

cat("\n真值（logit 尺度）：截距 -0.5，X 0.8，Z 0.7。\n")
cat("读法：完整记录因 X 缺失依赖 Y 而有偏；FCS 与自适应取整都更接近真值，\n")
cat("自适应取整通常略优于简单取整；本例样本量中等，差异不大。\n\n")

cat("=== 3. 自适应取整的阈值：一个填补数据集的例子 ===\n")
d1 <- complete(imp_norm, 1)
obs_z <- !is.na(dat$Z)
yb <- mean(c(d1$Z[obs_z], d1$Z[!obs_z]))
cc <- yb - qnorm(yb) * sqrt(yb * (1 - yb))
cat("Z 的观测+连续填补均值 =", round(yb, 4), "；阈值 c =", round(cc, 4), "\n")
cat("简单取整后 Z=1 的比例 =", round(mean(simple_round(d1$Z, obs_z)), 4),
    "；自适应取整后 =", round(mean(adaptive_round(d1$Z, obs_z)), 4), "\n")
cat("注意：阈值使取整后均值尽量接近取整前均值，且在均值接近 0/1 时保留更多变异。\n\n")

cat("=== 4. 完美预测：教学构造的小数据 ===\n")
x <- 1:10
y <- c(rep(0, 5), rep(1, 5))
fit_sep <- glm(y ~ x, family = binomial)
cat("标准 logistic 回归（完全分离）：\n")
print(round(summary(fit_sep)$coefficients, 4))
cat("拟合概率范围：", paste(round(range(fitted(fit_sep)), 6), collapse = " 到 "), "\n")

# 教学用的 ridge 惩罚，仅为展示有限估计；不是 White et al. 的增广算法
ridge_fit <- function(lam) {
  nll <- function(b) {
    eta <- b[1] + b[2] * x
    -sum(y * eta - log1p(exp(eta))) + lam / 2 * sum(b^2)
  }
  optim(c(0, 0), nll, method = "BFGS")$par
}
b_ridge <- ridge_fit(1)
cat("ridge（lambda = 1）系数：截距", round(b_ridge[1], 3),
    "，x", round(b_ridge[2], 3), "\n")
cat("在 x = 5.5 处的预测概率：标准", round(predict(fit_sep,
    newdata = data.frame(x = 5.5), type = "response"), 4),
    "；ridge", round(plogis(b_ridge[1] + b_ridge[2] * 5.5), 4), "\n")
cat("标准 MLE 的斜率绝对值很大、标准误也很大；这是完美预测的典型表现。\n")
cat("实际 MI 中应使用 White et al. (2010) 的增广或 Firth 惩罚，而不是这里的 ridge 演示。\n")
