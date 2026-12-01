# ============================================================
# 第 00 讲　学习规划与工作流 —— 复现脚本
# 尹国圣、石昊伦《临床试验设计的统计方法》（高等教育出版社，2018）
# ------------------------------------------------------------
# 本脚本只做一件事：验证图 0.2 的“置信区间覆盖率”演示。
# 数据为教学构造（标准正态样本），不是原书数据。
# 运行：Rscript code/chapter-00.R
# ============================================================

cat("R:", R.version.string, "\n")

set.seed(20261201)

# ---- 1. 已知 sigma 的正态均值区间 -------------------------
z975 <- qnorm(0.975)
cat("z_{0.975} =", sprintf("%.6f", z975), "\n")

# ---- 2. 图 0.2 的初始状态：n = 25, 100 次重复 ------------
n <- 25
reps <- 100
level <- 0.95
mu <- 0
sigma <- 1
z <- qnorm(1 - (1 - level) / 2)
se <- sigma / sqrt(n)

covered <- logical(reps)
width <- numeric(reps)
first_ci <- c(NA_real_, NA_real_)
for (r in seq_len(reps)) {
  x <- rnorm(n, mean = mu, sd = sigma)
  xbar <- mean(x)
  lo <- xbar - z * se
  hi <- xbar + z * se
  if (r == 1) first_ci <- c(lo, hi)
  covered[r] <- (lo <= mu) && (mu <= hi)
  width[r] <- hi - lo
}

cat(sprintf("n = %d, reps = %d, level = %.2f\n", n, reps, level))
cat(sprintf("覆盖次数 = %d / %d = %.3f\n", sum(covered), reps, mean(covered)))
cat(sprintf("区间宽度 = %.4f（已知 sigma 时所有区间等宽）\n", width[1]))
cat(sprintf("理论覆盖率 = %.4f；二项抽样标准误 = %.4f\n",
            level, sqrt(level * (1 - level) / reps)))

# ---- 3. 覆盖率随 n 与重复次数的收敛 ----------------------
# 说明：单次 100 次重复的覆盖率会在 0.95 附近波动，
# 重复次数越多，越接近名义水平。
for (n2 in c(10, 25, 100)) {
  reps2 <- 10000
  z2 <- qnorm(0.975)
  se2 <- 1 / sqrt(n2)
  hit <- 0
  for (r in seq_len(reps2)) {
    xbar <- mean(rnorm(n2))
    if (abs(xbar) <= z2 * se2) hit <- hit + 1
  }
  cat(sprintf("n = %3d, reps = %d, 覆盖率 = %.4f, MC 标准误 = %.4f\n",
              n2, reps2, hit / reps2,
              sqrt((hit / reps2) * (1 - hit / reps2) / reps2)))
}

# ---- 4. 单个区间的“概率”不是 0.95 ------------------------
# 取第一次模拟的区间：它要么覆盖 0，要么不覆盖，没有 95% 之说。
cat(sprintf("第一次模拟的 95%% 区间 = [%.4f, %.4f]，覆盖 0 吗？%s\n",
            first_ci[1], first_ci[2], ifelse(covered[1], "是", "否")))

cat("完成。\n")
