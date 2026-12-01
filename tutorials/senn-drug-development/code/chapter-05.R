# ============================================================
# 第 5 章 制药业统计学家的工作 —— 复算脚本
# Senn, Statistical Issues in Drug Development, 3e, 印刷页 61-73
#
# 注意：原书第 5 章【没有任何数字】。示例 5.1（哮喘 FEV1/PEF）
# 与示例 5.2（骨质疏松治疗时长）都是定性叙述，没有给出样本量、
# 时长或成本的具体取值。
#
# 因此本脚本的全部参数都是【教学构造】，用来把 Senn 在示例 5.2
# 里描述的那个权衡算出来：
#   治疗时长减半 -> 临床相关差异减半 -> 样本量变四倍
#   -> 招募时间变四倍 -> 总时长反而更长（除非加中心）
#
# 运行：Rscript code/chapter-05.R
# 环境：R 4.6.0，base R
# ============================================================

cat("R:", R.version.string, "\n\n")

# ------------------------------------------------------------
# 1. 样本量：效应减半，样本量变四倍
# ------------------------------------------------------------
cat("== 1. 样本量对效应的敏感性（教学构造） ==\n")
# 两组平行、等方差、双侧 alpha=0.05、power=80%
# n_per_group = 2 * (z_a + z_b)^2 * sigma^2 / delta^2
sigma <- 1.0
alpha <- 0.05
power <- 0.80
za <- qnorm(1 - alpha/2)
zb <- qnorm(power)
cat(sprintf("z_alpha/2 = %.4f，z_beta = %.4f\n", za, zb))

n_for <- function(delta) ceiling(2 * (za + zb)^2 * sigma^2 / delta^2)

cat("\n若治疗时长减半，临床相关差异也减半：\n")
cat(sprintf("  %-10s %-10s %-12s %-10s\n", "时长(年)", "delta", "每组 n", "相对倍数"))
base_delta <- 0.5
for (dur in c(2.0, 1.5, 1.0, 0.5)) {
  d <- base_delta * dur / 2.0
  n <- n_for(d)
  cat(sprintf("  %-10.1f %-10.2f %-12d %.2f\n", dur, d, n,
              n / n_for(base_delta)))
}
cat("=> 时长减半 -> delta 减半 -> n 变 4 倍。这是 1/delta^2 的算术。\n\n")

# ------------------------------------------------------------
# 2. 试验时间线：示例 5.2 的权衡
# ------------------------------------------------------------
cat("== 2. 时间线：缩短时长到底省不省时间（教学构造） ==\n")
# 模型：
#   样本量 N ∝ 1/delta^2，delta ∝ 治疗时长
#   入组速率 = 中心数 × 每中心每月入组人数
#   总时长 = 入组月数 + 治疗月数 + 收尾月数
timeline <- function(duration, centres, ref_dur = 2.0, ref_n = 400,
                     per_centre = 0.4, wrap = 3) {
  n <- round(ref_n * (ref_dur / duration)^2)
  rate <- centres * per_centre
  recruit <- n / rate
  treat <- duration * 12
  list(n = n, rate = rate, recruit = recruit, treat = treat,
       total = recruit + treat + wrap)
}

cat("设定：参考时长 2 年 -> 总样本量 400；每中心每月入组 0.4 人；收尾 3 个月\n\n")
cat(sprintf("%-10s %-10s %-10s %-10s %-10s %-10s\n",
            "时长(年)", "总样本量", "中心数", "入组(月)", "治疗(月)", "总时长(年)"))
for (dur in c(2.0, 1.5, 1.0)) {
  for (cen in c(20, 40, 80)) {
    t <- timeline(dur, cen)
    cat(sprintf("%-10.1f %-10d %-10d %-10.1f %-10.1f %-10.2f\n",
                dur, t$n, cen, t$recruit, t$treat, t$total/12))
  }
}
cat("\n=> 时长从 2 年减到 1 年，样本量从 400 变 1600。\n")
cat("   若中心数不变（20 个），总时长从 6.4 年涨到 17.9 年——反而更久。\n")
cat("   要把总时长压回来，中心数得翻四倍（80 个），这又推高成本。\n")
cat("   这正是 Senn 说的「省下的总时间并不是一年……稍不加留意，反倒可能拖得更久」。\n\n")

# 找「总时长最短」的时长（固定中心数）
cat("固定 40 个中心，扫描不同治疗时长，看总时长怎么变：\n")
cat(sprintf("  %-10s %-10s %-12s\n", "时长(年)", "总样本量", "总时长(年)"))
scan <- data.frame()
for (dur in seq(0.5, 4.0, by = 0.25)) {
  t <- timeline(dur, 40)
  scan <- rbind(scan, data.frame(dur = dur, n = t$n, total = t$total/12))
  cat(sprintf("  %-10.2f %-10d %-12.2f\n", dur, t$n, t$total/12))
}
best <- scan[which.min(scan$total), ]
cat(sprintf("\n=> 最优时长约 %.2f 年（总时长 %.2f 年）。\n", best$dur, best$total))
cat("   注意：最优值比参考的 2 年【更长】，不是更短。曲线是 U 形的——\n")
cat("   左边受治疗时长限制（时长太短，效应太小，样本量爆炸），\n")
cat("   右边受样本量限制（时长拉长，n 变小，但治疗期本身变长）。\n")
cat("   「缩短时长省时间」只在曲线的右半边成立。\n\n")

# ------------------------------------------------------------
# 3. 成本：省时间不等于省钱
# ------------------------------------------------------------
cat("== 3. 成本核算（教学构造） ==\n")
# 假设：每中心固定成本 50 万，每患者 2 万，每月运营 10 万
cost <- function(duration, centres) {
  t <- timeline(duration, centres)
  fixed <- centres * 50
  per_patient <- t$n * 2
  ops <- t$total * 10
  list(total = fixed + per_patient + ops,
       fixed = fixed, per_patient = per_patient, ops = ops, t = t)
}
cat("假设：每中心 50 万，每患者 2 万，每月运营 10 万（单位：万元）\n\n")
cat(sprintf("%-10s %-10s %-12s %-12s %-12s %-12s\n",
            "时长(年)", "中心数", "中心成本", "患者成本", "运营成本", "总成本"))
for (dur in c(2.0, 1.5, 1.0)) {
  for (cen in c(20, 40, 80)) {
    c0 <- cost(dur, cen)
    cat(sprintf("%-10.1f %-10d %-12.0f %-12.0f %-12.0f %-12.0f\n",
                dur, cen, c0$fixed, c0$per_patient, c0$ops, c0$total))
  }
}
cat("\n=> 把时长从 2 年减到 1 年、同时把中心从 20 加到 80：\n")
cat("   总时长从 6.42 年降到 5.42 年（只省一年，不是两年），\n")
cat("   总成本从 2570 万涨到 7850 万（约 3 倍）。\n")
cat("   「治疗时长减半 -> 试验省两年」是一个假象：\n")
cat("   省下的治疗时间被招募时间（以及新增中心的成本）吃掉了。\n")
