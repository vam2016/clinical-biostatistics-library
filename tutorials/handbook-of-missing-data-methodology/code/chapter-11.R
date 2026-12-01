# 第 11 章 R 复算：多重填补的直观
# 教学实现，不是原书代码。所有模拟与数值均为教学构造，非原书数据。
# 本章使用 R 4.6.0 + mice 3.19.0；不依赖 Stata/SAS。
.libPaths(c("/Users/lerist/work/Rlib", .libPaths()))
set.seed(11)
suppressMessages(library(mice))

cat("== 1. 完整数据、完整病例、单一填补与多重填补 ==\n")
# 教学构造：N=300，X~N(1,1)，Y=1+2X+N(0,1)。
# 缺失为 MAR：logit P(R=1|X)=a+1.2X，校准到约 60% 观测。
N <- 300
X <- rnorm(N, mean = 1, sd = 1)
Y <- 1 + 2 * X + rnorm(N)
a <- uniroot(function(a) mean(plogis(a + 1.2 * X)) - 0.6, c(-10, 10))$root
R <- rbinom(N, 1, plogis(a + 1.2 * X))
Yobs <- Y; Yobs[R == 0] <- NA
cat(sprintf("观测比例：%.3f；缺失 %d 人\n", mean(R), sum(R == 0)))

# 完整数据（oracle）
fit_full <- lm(Y ~ X)
# 完整病例
fit_cc <- lm(Yobs ~ X)
# 单一填补 A：均值填补
Ymean <- Yobs; Ymean[is.na(Ymean)] <- mean(Yobs, na.rm = TRUE)
fit_mean <- lm(Ymean ~ X)
# 单一填补 B：回归预测值填补（不添加残差）
Yreg <- Yobs
mis <- is.na(Yreg)
Yreg[mis] <- predict(lm(Yobs ~ X), newdata = data.frame(X = X[mis]))
fit_reg <- lm(Yreg ~ X)

# 多重填补：m=20，贝叶斯线性回归（mice 的 norm 方法）
d <- data.frame(Y = Yobs, X = X)
imp <- mice(d, m = 20, method = "norm", printFlag = FALSE, seed = 2026)
fit_mi <- with(imp, lm(Y ~ X))
pool_mi <- pool(fit_mi)

cat("\n各方法的回归系数（SE）：\n")
cat(sprintf("%-16s %10s %10s %10s %10s\n", "方法", "beta0", "beta1", "SE(b0)", "SE(b1)"))
show <- function(name, fit) {
  cf <- summary(fit)$coefficients
  cat(sprintf("%-16s %10.4f %10.4f %10.4f %10.4f\n",
              name, cf[1, 1], cf[2, 1], cf[1, 2], cf[2, 2]))
}
show("完整数据", fit_full)
show("完整病例", fit_cc)
show("均值单一填补", fit_mean)
show("回归单一填补", fit_reg)
cat(sprintf("%-16s %10.4f %10.4f %10.4f %10.4f\n", "多重填补 m=20",
            pool_mi$pooled$estimate[1], pool_mi$pooled$estimate[2],
            sqrt(pool_mi$pooled$t[1]), sqrt(pool_mi$pooled$t[2])))

cat("\nRubin 方差分解（m=20）：\n")
cat(sprintf("%-8s %10s %10s %10s %8s %8s %8s\n",
            "参数", "Ubar", "B", "T", "df", "lambda", "fmi"))
for (i in 1:2) {
  p <- pool_mi$pooled[i, ]
  cat(sprintf("%-8s %10.6f %10.6f %10.6f %8.2f %8.4f %8.4f\n",
              c("beta0", "beta1")[i], p$ubar, p$b, p$t, p$df, p$lambda, p$fmi))
}
cat(sprintf("检查 T = Ubar + (1+1/m)B：beta0 的差 = %.2e，beta1 的差 = %.2e\n",
            pool_mi$pooled$t[1] - (pool_mi$pooled$ubar[1] + (1 + 1/20) * pool_mi$pooled$b[1]),
            pool_mi$pooled$t[2] - (pool_mi$pooled$ubar[2] + (1 + 1/20) * pool_mi$pooled$b[2])))

# 展示前 3 个缺失个体的 3 套填补值，说明「多重」的含义
mis_id <- which(is.na(Yobs))[1:3]
cat("\n前 3 个缺失个体的 3 套填补值（Y 列）：\n")
for (k in 1:3) {
  cat(sprintf("第 %d 套：%7.3f %7.3f %7.3f\n", k,
              complete(imp, action = k)$Y[mis_id[1]],
              complete(imp, action = k)$Y[mis_id[2]],
              complete(imp, action = k)$Y[mis_id[3]]))
}

cat("\n== 2. proper 与 improper 填补：norm vs norm.predict vs norm.nob ==\n")
# norm：贝叶斯线性回归，从后验抽取参数并加残差（proper）
# norm.predict：只用预测均值，不加残差（improper，等价于回归单一填补的多份复制）
# norm.nob：加残差但不抽参数（近似 proper，但忽略参数不确定性）
for (meth in c("norm", "norm.predict", "norm.nob")) {
  imp2 <- mice(d, m = 20, method = meth, printFlag = FALSE, seed = 2027)
  fit2 <- with(imp2, lm(Y ~ X)); p2 <- pool(fit2)
  cat(sprintf("%-12s beta1 %.4f；Ubar %.6f；B %.6f；T %.6f；lambda %.4f\n",
              meth, p2$pooled$estimate[2], p2$pooled$ubar[2],
              p2$pooled$b[2], p2$pooled$t[2], p2$pooled$lambda[2]))
}
cat("说明：norm.predict 的 B 恰为 0：所有填补集相同，只是单一填补的复制；\n")
cat("      此时 Rubin 规则退化为「填补内方差」，不会计入填补间变异。\n")

cat("\n== 3. 相对效率与填补次数 m ==\n")
lam <- pool_mi$pooled$lambda[2]
cat(sprintf("以 beta1 的 lambda = %.4f 为例：\n", lam))
cat(sprintf("%6s %14s\n", "m", "相对效率"))
for (m in c(2, 5, 10, 20, 50, 100)) {
  cat(sprintf("%6d %14.4f\n", m, 1 / (1 + lam / m)))
}
cat("说明：相对效率 = (1 + lambda/m)^{-1}；lambda 越大、m 越小时损失越明显。\n")
