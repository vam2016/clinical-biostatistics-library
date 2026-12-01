# ============================================================
# 第 2 章 ANBL1531：COG 运用贝叶斯方法的经验
# 复算脚本（R 4.6.0 实跑）
# 原书数据：Table 2.1、Gamma 先验参数、ANBL0532 的 EFS 锚点。
# 凡标注「教学近似」的，是按明确公式做的近似，不是原书模拟结果。
# ============================================================

cat("== 1. Gamma 先验的中位数与 EFS 锚点 ==\n")
shape1 <- 0.117; scale1 <- 0.1
shape2 <- 0.102; scale2 <- 0.1
med1 <- qgamma(0.5, shape = shape1, rate = scale1)
med2 <- qgamma(0.5, shape = shape2, rate = scale2)
cat(sprintf("第一段 Gamma(shape=%.3f, rate=%.2f)：中位数 = %.4f/月\n", shape1, scale1, med1))
cat("注意：原书写『scale parameter = 0.1』，但按中位数 0.016 反推，0.1 必须是 rate（等价 scale=10）；\n")
cat("若把 0.1 当 scale，中位数会得到 0.0002，与原文 0.016 矛盾。本脚本按 rate=0.1 计算。\n")
cat(sprintf("第二段 Gamma(shape=%.3f, rate=%.2f)：中位数 = %.4f/月\n", shape2, scale2, med2))

# 用 2 年 EFS = 68% 反推第一段月风险率；用 6 年 EFS = 49% 反推第二段。
efs2 <- 0.68; efs6 <- 0.49
lam1 <- -log(efs2) / 24
lam2 <- (-log(efs6) - 24 * lam1) / 48
cat(sprintf("由 2 年 EFS 68%% 反推：lambda1 = %.4f/月（先验中位数 %.4f）\n", lam1, med1))
cat(sprintf("由 6 年 EFS 49%% 与 lambda1 反推：lambda2 = %.4f/月（先验中位数 %.4f）\n", lam2, med2))
cat(sprintf("模型 EFS：2 年 %.1f%%，4 年 %.1f%%，6 年 %.1f%%\n",
            100 * exp(-24 * lam1),
            100 * exp(-24 * lam1 - 24 * lam2),
            100 * exp(-24 * lam1 - 48 * lam2)))
cat("原书报告的 ANBL0532 观测值为 2/4/6 年 68%/60%/49%；两段模型在 4 年给出约 57.7%，说明分段指数是近似，不是逐点拟合。\n")

cat("\n== 2. 1:1:1/2 分配的样本量 ==\n")
N <- 500
ratio <- c(A = 1, B = 1, C = 0.5)
alloc <- round(N * ratio / sum(ratio))
cat(sprintf("1:1:0.5 比例，N=%d：A=%d，B=%d，C=%d（合计 %d）\n",
            N, alloc["A"], alloc["B"], alloc["C"], sum(alloc)))
cat(sprintf("比例：A %.1f%%，B %.1f%%，C %.1f%%\n",
            100 * alloc["A"] / N, 100 * alloc["B"] / N, 100 * alloc["C"] / N))

cat("\n== 3. Table 2.1 的复算与差值 ==\n")
tab <- data.frame(
  HR = rep(c(1.0, 0.8, 0.7, 0.6, 0.5), each = 3),
  design = rep(c("adaptive", "fixed", "final"), 5),
  total = c(393,392,435, 440,442,475, 459,461,487, 470,470,495, 474,473,498),
  A = c(155,159,176, 170,176,191, 173,180,195, 168,176,197, 158,165,198),
  B = c(155,159,176, 174,180,192, 181,188,197, 186,193,200, 190,196,201),
  C = c(82,75,83, 97,86,92, 105,93,95, 117,101,98, 127,111,99),
  dropA = c(1.0,1.6,0.9, 8.4,8.5,6.6, 18.6,18.2,11.8, 36.5,36.2,17.1, 57.9,60.1,15.2),
  futility = c(74.2,74.3,64.2, 40.3,38.9,27.3, 23.6,21.7,13.7, 10.9,10.4,4.2, 4.4,3.8,0.7),
  success = c(2.2,2.1,2.2, 24.0,25.1,30.0, 51.6,53.4,59.7, 77.4,78.6,86.8, 93.0,93.7,98.0)
)
print(tab)

cat("\n== 4. 关键对比 ==\n")
getrow <- function(hr, design) tab[tab$HR == hr & tab$design == design, ]
for (hr in c(1.0, 0.8, 0.7, 0.6, 0.5)) {
  a <- getrow(hr, "adaptive"); f <- getrow(hr, "final")
  cat(sprintf("HR=%.2f：最终设计 vs 原始自适应设计：总样本 %d vs %d（%+d）；无效停止 %.1f%% vs %.1f%%；成功 %.1f%% vs %.1f%%\n",
              hr, f$total, a$total, f$total - a$total, f$futility, a$futility, f$success, a$success))
}
cat(sprintf("原假设 HR=1.0：原始设计平均节省 %.0f 人（原书文字约 110 人）；最终设计平均 %.0f 人。\n",
            500 - 393, 500 - 435))

cat("\n== 5. 预测概率的正态近似（教学近似，非原书 Gamma-指数精确计算）==\n")
# 由 HR=0.63、单侧 alpha=0.0222、power=81% 反推所需事件数。
alpha <- 0.0222
z_a <- qnorm(1 - alpha)
z_b <- qnorm(0.81)
hr_design <- 0.63
theta_design <- -log(hr_design)
D <- 4 * (z_a + z_b)^2 / theta_design^2
cat(sprintf("单侧 alpha=%.4f（z=%.3f），power=81%%（z=%.3f），HR=%.2f：约需 %.1f 个事件（1:1）\n",
            alpha, z_a, z_b, hr_design, D))
cat("原书没有直接给出事件数；这是由设计参数反推的教学近似。\n")

pp <- function(hr_obs, frac, D = 156, alpha = 0.0222) {
  theta_obs <- -log(hr_obs)
  mean_z <- theta_obs * sqrt(D) / 2
  sd_z <- sqrt((1 - frac) / frac)
  1 - pnorm((qnorm(1 - alpha) - mean_z) / sd_z)
}
cat("\n在 50% 信息（当前事件数 = 0.5×156）时，不同观察 HR 的预测概率：\n")
for (hr in c(1.0, 0.8, 0.7, 0.6, 0.5)) {
  cat(sprintf("观察 HR=%.2f：PP=%.1f%%（Table 2.1 最终设计 Pr(success)=%.1f%%）\n",
              hr, 100 * pp(hr, 0.5), getrow(hr, "final")$success))
}
cat("\n同一观察 HR=0.63、不同信息分数时的预测概率：\n")
for (f in c(0.3, 0.4, 0.5, 0.6, 0.7)) {
  cat(sprintf("信息分数 %.0f%%：PP=%.1f%%\n", 100 * f, 100 * pp(0.63, f)))
}

cat("\n== 6. 期中规则的信息门槛 ==\n")
for (p in c(0.3, 0.4, 0.5)) {
  cat(sprintf("%.0f%% 信息：若总事件数约 %.0f，则约 %.0f 个事件后可触发相应规则\n",
              100 * p, D, p * D))
}
cat("最终规则：50% 事件 + PP≥90% → 停 A 组入组；40% 事件 + PP<5% → 无效停止；30% 事件 + PP<10%（C 劣于 B）→ 删 C 组。\n")

cat("\n== 7. 非劣效界值与置信区间 ==\n")
cat("C vs B 的非劣效判断：Cox HR 的 90% 置信区间上限 < 1.3。\n")
cat("这是单侧 95% 置信上限（双侧 90% CI 的上限），不是双侧 95% CI 上限 <1.3。\n")

cat("\n完成。所有输出均由本脚本在当前 R 会话计算；Table 2.1 为原书印刷 26 页表格的逐格转录。\n")
