# 第 15 章 R 复算：敏感性分析导论
# 教学实现，不是原书代码。所有模拟与数值均为教学构造，非原书数据。
# 本章无编号公式与数据集；用两节演示「拟合相同、预测不同」与「转折点/无知区间」。

.libPaths(c("/Users/lerist/work/Rlib", .libPaths()))
set.seed(15)

cat("== 1. 相同的观测拟合，不同的预测：一个两臂试验 ==\n")
# 教学构造：A 组 200 人全观测，Y~N(0,1)；B 组 200 人，Y~N(0.4,1)，
# 40% 的结局缺失（MCAR）。缺失值本身未观测，所以无论它们真实均值是多少，
# 观测数据的似然都相同；但总体治疗效应的预测随「缺失值比观测值差多少」而变。
nA <- 200; nB <- 200
yA <- rnorm(nA, 0, 1)
yB <- rnorm(nB, 0.4, 1)
missB <- rbinom(nB, 1, 0.4) == 1
yB_obs <- yB[!missB]
mA <- mean(yA); mB <- mean(yB_obs)
nBo <- length(yB_obs); nBm <- sum(missB)
se <- sqrt(var(yA) / nA + var(yB_obs) / nBo)
cat(sprintf("A 组均值 %.3f（n=%d）；B 组观测均值 %.3f（n=%d，缺失 %d）\n",
            mA, nA, mB, nBo, nBm))
cat(sprintf("观测数据的对数似然（正态拟合）：%.3f\n",
            sum(dnorm(yA, mA, sd(yA), log = TRUE)) +
            sum(dnorm(yB_obs, mB, sd(yB_obs), log = TRUE))))
cat(sprintf("观测数据 SE（近似）：%.4f\n", se))

cat("\n设敏感性参数 delta：B 组缺失者的均值比观测者低 delta。\n")
cat(sprintf("%-8s %12s %12s %12s %12s\n", "delta", "B 总体均值", "治疗效应", "95%下限", "95%上限"))
for (delta in c(0, 0.25, 0.5, 0.75, 1)) {
  overallB <- (nBo * mB + nBm * (mB - delta)) / nB
  effect <- overallB - mA
  cat(sprintf("%-8.2f %12.3f %12.3f %12.3f %12.3f\n",
              delta, overallB, effect, effect - 1.96 * se, effect + 1.96 * se))
}
cat("说明：delta 改变时，观测数据的对数似然完全不变（缺失值不进入似然）；\n")
cat("      但总体治疗效应从约 0.4 降到约 0，置信区间跨过 0。\n")

cat("\n== 2. 转折点与无知区间 ==\n")
# 转折点：效应 = 0 的 delta；以及 95% 区间包含 0 的 delta。
tip_zero <- (mB - mA) / (nBm / nB)
tip_sig  <- (mB - mA - 1.96 * se) / (nBm / nB)
cat(sprintf("效应变为 0 的转折点 delta* = %.3f\n", tip_zero))
cat(sprintf("95%% 区间开始包含 0 的 delta = %.3f\n", tip_sig))
# 无知区间：delta 在 [0,1] 内时，治疗效应取值的范围
grid <- seq(0, 1, by = 0.01)
eff <- mB - mA - (nBm / nB) * grid
cat(sprintf("delta 在 [0,1] 内时，治疗效应的无知区间：[%.3f, %.3f]\n",
            min(eff), max(eff)))
cat("说明：转折点/无知区间把「结论在什么假定下翻转」摆到台面上；\n")
cat("      它们不告诉你 delta 的真实值，只告诉你结论对 delta 的依赖程度。\n")
