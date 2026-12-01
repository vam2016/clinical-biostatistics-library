# ============================================================
# 第 05 讲：无序分类数据的多重填补
# 教学实现，不是原书代码；模拟数据为教学构造，非原书数据。
# 运行：Rscript code/chapter-05.R
# ============================================================

local_lib <- "/Users/lerist/work/Rlib"
if (dir.exists(local_lib)) .libPaths(c(local_lib, .libPaths()))

cat("=== 1. 教学构造：连续 + 三水平无序分类 + 二元 ===\n")
cat("n = 800；X ~ N(0,1)；Z ∈ {1,2,3}，概率 0.2/0.3/0.5；W ~ Bern(0.4)。\n")
cat("Y = 0.5 + 0.8X + 1.0·I(Z=2) − 0.5·I(Z=3) + 0.6W + N(0,1)。\n")
cat("缺失：Z 的缺失依赖 Y（MAR）；W 有 15% MCAR；Y 完全观测。\n\n")

set.seed(20261119)
n <- 800
X <- rnorm(n)
Z <- sample(1:3, n, replace = TRUE, prob = c(0.2, 0.3, 0.5))
W <- rbinom(n, 1, 0.4)
Y <- 0.5 + 0.8 * X + 1.0 * (Z == 2) - 0.5 * (Z == 3) + 0.6 * W + rnorm(n)
dat <- data.frame(X = X, Z = factor(Z), W = factor(W), Y = Y)
p_miss_z <- plogis(-0.6 + 1.5 * (Y - mean(Y)) / sd(Y))
Zmiss <- runif(n) < p_miss_z
Wmiss <- runif(n) < 0.15
dat$Z[Zmiss] <- NA
dat$W[Wmiss] <- NA
cat("Z 缺失", sum(Zmiss), "；W 缺失", sum(Wmiss), "；完整记录",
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

cat("=== 2. 完整记录 vs FCS（mice，polyreg） vs 多元正态哑变量 ===\n")
cr <- lm(Y ~ X + Z + W, data = dat)
cat("完整记录（n =", sum(complete.cases(dat)), "）：\n")
print(round(summary(cr)$coefficients, 3))

suppressMessages(library(mice))
K <- 30
imp_fcs <- mice(dat, m = K, method = c("norm", "polyreg", "logreg", ""),
                printFlag = FALSE, seed = 20261119)
fits <- with(imp_fcs, lm(Y ~ X + Z + W))
fcs <- summary(pool(fits), conf.int = TRUE)
cat("\nFCS（X norm、Z polyreg、W logreg、Y 完整）：\n")
print(data.frame(term = fcs$term, est = round(fcs$estimate, 3),
                 se = round(fcs$std.error, 3), lo = round(fcs$`2.5 %`, 3),
                 hi = round(fcs$`97.5 %`, 3)), row.names = FALSE)

# 多元正态哑变量：Z=1 参照，Z2=I(Z=2), Z3=I(Z=3)
dnum <- data.frame(X = X, W = as.numeric(as.character(dat$W)), Y = Y,
                   Z2 = as.numeric(Z == 2), Z3 = as.numeric(Z == 3))
dnum$Z2[Zmiss] <- NA
dnum$Z3[Zmiss] <- NA
imp_norm <- mice(dnum, m = K, method = "norm", printFlag = FALSE,
                 seed = 20261119)

ests <- matrix(NA_real_, K, 5); varsm <- matrix(NA_real_, K, 5)
for (k in 1:K) {
  d <- complete(imp_norm, k)
  zhat <- ifelse(d$Z2 < 0.5 & d$Z3 < 0.5, 1,
                 ifelse(d$Z2 >= d$Z3, 2, 3))
  zhat[!is.na(dat$Z)] <- as.numeric(dat$Z[!is.na(dat$Z)])
  d$Z <- factor(zhat, levels = 1:3)
  fit <- lm(Y ~ X + Z + W, data = d)
  ests[k, ] <- coef(fit); varsm[k, ] <- diag(vcov(fit))
}
colnames(ests) <- colnames(varsm) <- names(coef(fit))
mvnorm <- pool_rubin(ests, varsm)
cat("\n多元正态 + 哑变量 + 最大哑变量归类：\n")
print(data.frame(term = mvnorm$term, est = round(mvnorm$est, 3),
                 se = round(mvnorm$se, 3), fmi = round(mvnorm$fmi, 3),
                 lo = round(mvnorm$lo, 3), hi = round(mvnorm$hi, 3)),
      row.names = FALSE)

cat("\n真值：截距 0.5，X 0.8，Z2 1.0，Z3 −0.5，W 0.6。\n")
cat("读法：完整记录因 Z 缺失依赖 Y 而有偏；FCS 与多元正态哑变量都更接近真值。\n")
cat("哑变量法的归类规则是：两个哑变量都 <0.5 → 类别 1；否则取较大的哑变量。\n\n")

cat("=== 3. 多项 logit 的系数与预测概率（一个模拟数据集） ===\n")
# 用完整记录拟合多项 logit，展示基准类别与概率
suppressMessages(library(nnet))
dat_cr <- dat[complete.cases(dat), ]
fit_multi <- multinom(Z ~ X + W, data = dat_cr, trace = FALSE)
cat("完整记录多项 logit（基准类别 Z=1）：\n")
print(round(summary(fit_multi)$coefficients, 3))
cat("示例：X = 0, W = 0 的预测概率：\n")
print(round(predict(fit_multi, newdata = data.frame(X = 0, W = factor(0, levels = c(0, 1))), type = "probs"), 3))
cat("\n注：多项 logit 有 M−1 组系数；填补时每组系数都要从渐近正态后验抽。\n")
cat("类别数多、样本小时，完美预测更常见；应考虑合并稀有类别或使用惩罚/增广。\n")
