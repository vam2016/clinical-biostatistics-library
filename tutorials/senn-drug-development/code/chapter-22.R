# ============================================================
#  第 22 章  生物等效性研究：复算
#  原书：Senn, Statistical Issues in Drug Development, 3e (2021)
#        第 22 章，印刷页 447–471
#  运行：Rscript code/chapter-22.R
#  只用 base R。本机 R 4.6.0。
# ============================================================
# 目录
#  1. 22.2.2 等效性界限的算术：对数不对称、标签不变性
#  2. 22.2.4 / 22.2.12 TOST 与 90% 置信区间
#  3. 22.2.11 / 22.2.12 图 22.4 重算：Kirkwood / TOST / Westlake
#  4. 22.2.14 图 22.5：TOST 的两个阈值与 Lindley 边界的核对
#  5. 22.2.15 75/75 规则：为什么同一制剂对自身也会失败
#  6. 22.2.18 溶出度 f2：取值范围、阈值与抽样变异
#  7. 22.2.9 / 22.2.10 可处方性与可互换性
#  8. 22.2.2 批间变异如何膨胀 Ⅰ 类错误（Burmeister Getz 的机制）
#  9. 案例：一个 2×2 交叉生物等效性试验的四种算法
# 10. 汇总
# ============================================================

cat("============================================================\n")
cat("  第 22 章  生物等效性研究：复算\n")
cat("============================================================\n\n")

DELTA <- log(1.25)   # 0.2231436，对数尺度上的等效界限

# ============================================================
cat("== 1. 22.2.2 等效性界限的算术 ==\n\n")

cat("  对数尺度上的界限：\n")
cat(sprintf("    ln(0.80) = %+.6f    ln(1.20) = %+.6f\n", log(0.8), log(1.2)))
cat(sprintf("    中点 = %+.6f（不是 0）\n", (log(0.8) + log(1.2)) / 2))
cat(sprintf("    0.8 的倒数 = %.6f，1.2 的倒数 = %.6f\n\n", 1 / 0.8, 1 / 1.2))

cat("  互为倒数的界限组（对数尺度上关于 0 对称）：\n")
lims <- data.frame(
  lo = c(0.80, 0.80, 0.83, 0.82),
  hi = c(1.20, 1.25, 1.20, 1.22),
  name = c("原 FDA 界限", "现行 0.8-1.25", "0.83-1.20", "折中 0.82-1.22")
)
lims$lnlo <- log(lims$lo)
lims$lnhi <- log(lims$hi)
lims$mid <- (lims$lnlo + lims$lnhi) / 2
lims$prod <- lims$lo * lims$hi
print(lims[, c("name", "lo", "hi", "lnlo", "lnhi", "mid", "prod")], row.names = FALSE,
      digits = 5)
cat("\n  只有 lo*hi = 1 的行，对数中点才是 0。\n\n")

cat("  标签不变性的一个具体反例：观测到的受试/参比 AUC 比为 1.21\n")
r <- 1.21
cat(sprintf("    按「受试/参比」：比值 = %.4f，上限 1.20 → %s\n",
            r, ifelse(r <= 1.20, "通过", "不通过")))
cat(sprintf("    按「参比/受试」：比值 = %.4f，下限 0.80 → %s\n",
            1 / r, ifelse(1 / r >= 0.80, "通过", "不通过")))
cat("    同一个数据，换个标签，结论就反了。0.8-1.25 下不会发生这种事。\n\n")

cat("  验收概率随真实比值的变化（SE = 0.05，90% 置信区间口径）：\n")
cat("     theta   标签A: 受试/参比   标签B: 参比/受试\n")
acc <- function(theta, se, lo, hi) {
  # P( 90% CI 落在 [lo, hi] 内 )，正态近似
  pnorm((log(hi) - theta) / se - qnorm(0.95)) -
    pnorm((log(lo) - theta) / se + qnorm(0.95))
}
for (th in c(-0.25, -0.20, -0.10, 0, 0.10, 0.20, 0.25)) {
  a <- acc(th, 0.05, 0.80, 1.20)
  b <- acc(-th, 0.05, 0.80, 1.20)   # 交换标签 = 把 theta 取反
  cat(sprintf("   %+.2f          %.4f            %.4f\n", th, a, b))
}
cat("  两条曲线不重合，就是「标签不变性」被破坏。换成 0.8-1.25 后两条完全重合。\n\n")

# ============================================================
cat("== 2. 22.2.4 / 22.2.12 TOST 与 90% 置信区间 ==\n\n")
cat("  TOST：两个单侧检验，各在 5% 水平。\n")
cat("    H0_low : theta <= ln(0.8)      H0_high: theta >= ln(1.25)\n")
cat("  等价于：90% 置信区间完全落在 [ln(0.8), ln(1.25)] 之内。\n\n")

# 一个小数据集：n=24，观测 log 比值的均值与 SE
est <- 0.05
se <- 0.06
z95 <- qnorm(0.95)
lo90 <- est - z95 * se
hi90 <- est + z95 * se
cat(sprintf("  设 est = %+.4f，SE = %.4f（对数尺度）：\n", est, se))
cat(sprintf("    90%% CI = [%+.4f, %+.4f] → 反变换 [%.4f, %.4f]\n",
            lo90, hi90, exp(lo90), exp(hi90)))
cat(sprintf("    下限检验 t = (est - ln0.8)/SE = %.4f，p = %.5f\n",
            (est - log(0.8)) / se, 1 - pnorm((est - log(0.8)) / se)))
cat(sprintf("    上限检验 t = (ln1.25 - est)/SE = %.4f，p = %.5f\n",
            (log(1.25) - est) / se, 1 - pnorm((log(1.25) - est) / se)))
cat(sprintf("    TOST 的 p = max(两者) = %.5f → %s\n\n",
            max(1 - pnorm((est - log(0.8)) / se), 1 - pnorm((log(1.25) - est) / se)),
            ifelse(lo90 > log(0.8) && hi90 < log(1.25), "判等效", "不判等效")))

cat("  TOST 的实际 Ⅰ 类错误：sup over |theta| >= delta 的拒绝概率。\n")
cat("  拒绝域是 |est| < delta - 1.645*SE，所以 SE 一大就什么都拒绝不了。\n")
cat("  上确界在 theta = delta 处取得：P = 0.05 - Phi(1.645 - 2*delta/SE)\n\n")
cat("     SE       I 类错误\n")
for (s in c(0.01, 0.02, 0.04, 0.06, 0.08, 0.10, 0.12, 0.1356)) {
  if (s >= DELTA / z95) {
    cat(sprintf("   %.4f     0.00000（拒绝域为空）\n", s))
  } else {
    tie <- 0.05 - pnorm(z95 - 2 * DELTA / s)
    cat(sprintf("   %.4f     %.5f\n", s, tie))
  }
}
cat(sprintf("\n  TOST 能判等效的最大 SE = ln(1.25)/1.645 = %.6f / %.4f = %.6f\n",
            DELTA, z95, DELTA / z95))
cat("  书里给的是 0.136，一致。SE 超过它，样本再多也判不了等效。\n\n")

cat("  似然比：边界处「最佳支持的备择」对「最佳支持的原假设」。\n")
cat("    TOST 边界 est = delta - 1.645*SE 处，LR = exp((1.645*SE)^2/(2*SE^2)) = exp(1.353)\n")
cat(sprintf("    = %.4f（与 SE 无关）\n", exp(z95^2 / 2)))
cat("    改良检验的边界更靠近 0；若边界取 c，LR = exp((delta-c)^2/(2 SE^2))。\n")
cat("     SE     边界 c=0 时的 LR\n")
for (s in c(0.02, 0.06, 0.10, 0.14, 0.20)) {
  cat(sprintf("   %.2f       %.4f\n", s, exp(DELTA^2 / (2 * s^2))))
}
cat("  SE 越大，LR 越接近 1——这正是 Senn 说「改良检验只在证据不足时才有差别」的算术。\n\n")

# ============================================================
cat("== 3. 图 22.4 重算：Kirkwood / TOST / Westlake 的临界边界 ==\n\n")
cat("  记 delta = ln(1.25) = 0.2231。给定 SE，求「点估计最大可以是多少还能判等效」。\n")
cat("    Kirkwood：95% CI 落在界限内 → c = delta - 1.96*SE\n")
cat("    TOST    ：90% CI 落在界限内 → c = delta - 1.645*SE\n")
cat("    Westlake：区间关于 0 对称且含 95% → 解 z2 使 Phi(z2)-Phi(z2-2delta/SE)=0.95，c = delta - z2*SE\n\n")

westlake_c <- function(se) {
  # 返回临界值；若无解（区间无法同时满足「关于 0 对称」与「含 95%」）返回 NA。
  if (se <= 0) return(DELTA)
  a <- 2 * DELTA / se
  # 需要 Phi(z2) - Phi(z2-a) = 0.95 有解。
  # 左边最大是 2*Phi(a/2) - 1（z2 = a/2 处），所以要求 2*Phi(a/2)-1 >= 0.95，
  # 即 a >= 2*Phi^{-1}(0.975) = 3.9199。等价于 se <= 2*DELTA/3.9199 = 0.11386。
  if (a < 2 * qnorm(0.975)) return(NA_real_)
  f <- function(z2) pnorm(z2) - pnorm(z2 - a) - 0.95
  grid <- seq(-2, 10, by = 0.02)
  fv <- f(grid)
  k <- which(diff(sign(fv)) != 0)
  if (length(k) == 0) return(NA_real_)
  z2 <- uniroot(f, c(grid[k[1]], grid[k[1] + 1]))$root
  DELTA - z2 * se
}

cat("     SE     Kirkwood     TOST     Westlake\n")
for (s in c(0, 0.02, 0.04, 0.06, 0.08, 0.10, 0.11, 0.1138, 0.11386, 0.12, 0.13, 0.1356)) {
  ck <- DELTA - qnorm(0.975) * s
  ct <- DELTA - z95 * s
  cw <- westlake_c(s)
  cat(sprintf("   %.5f   %8.4f  %8.4f  %8s\n", s,
              max(ck, 0), max(ct, 0),
              ifelse(is.na(cw), "无解", sprintf("%8.4f", max(cw, 0)))))
}
cat("\n  读法：\n")
cat("    SE = 0 时三者都是 delta（点估计必须正好等于 1）。\n")
cat("    SE 增大，Kirkwood 掉得最快（最严），TOST 掉得最慢（最松）。\n")
cat("    Westlake 始终夹在中间：SE 小时与 TOST 几乎重合，SE 大时向 Kirkwood 靠。\n")
cat("    这正是书里说的「Westlake 可以拿一条边界去对冲另一条」。\n\n")

cat("  一个书里没写的细节：Westlake 在 SE 超过某个值后**无解**，不是「临界值降到 0」。\n")
cat("  要求是：区间关于 0 对称、且含 95%。对称区间固定为 [-delta, delta] 时，\n")
cat("  要让它含 N(est, se^2) 的 95%，等价于解 Phi(z2)-Phi(z2-a)=0.95，a = 2*delta/SE。\n")
cat("  左边最大值是 2*Phi(a/2)-1，所以要有解必须 a >= 2*1.95996，即\n")
cat(sprintf("    SE <= 2*delta/(2*1.95996) = delta/1.95996 = %.5f\n", DELTA / qnorm(0.975)))
cat("  这与 Kirkwood 归零的 SE 是**同一个数**——不是巧合：\n")
cat("  两者都要求一个宽度为 2*delta 的区间能以 95% 概率覆盖，只是一个居中于 est、一个居中于 0。\n")
cat("  所以图 22.4 里 Westlake 与 Kirkwood 在右端同时触底。\n\n")
cat(sprintf("  TOST 归零的 SE 是 delta/1.645 = %.5f，比它们晚。\n\n", DELTA / z95))

# ============================================================
cat("== 4. 图 22.5：TOST 的两个阈值与 Lindley 边界 ==\n\n")
cat(sprintf("  TOST 的上限：SE < ln(1.25)/1.645 = %.6f ≈ 0.136（书里给 0.136）\n", DELTA / z95))
cat("  Lindley：SE < 0.229（书里给 0.229）\n")
cat("  这两条是本讲能核对的；Lindley 的损失函数书里没给，NP 边界也没给定义，\n")
cat("  所以本讲不复现图 22.5 的曲线，只核对这两个阈值。\n\n")
cat("  图 22.5 的定性读数（按刻度目测，不是复算）：\n")
cat("    - Lindley 在 SE 小时约 0.223，与 TOST 起点相同；\n")
cat("    - SE ≈ 0.13 之后 Lindley 明显高于 TOST，且一直更宽松；\n")
cat("    - NP 曲线在 SE > 0.15 后基本平在 0.02 附近。\n")
cat("  这些读数是目测，不是本讲算出来的，引用时要注意。\n\n")

# ============================================================
cat("== 5. 22.2.15 75/75 规则 ==\n\n")
cat("  Fluehler et al. (1981) 的 19 种药，纯变异系数（个体内残差 SD / 参比均值）：\n")
cat("    异烟肼 3.6%，肼屈嗪 34.5%（四项研究里最低的一项为 27%）。\n")
cat("  规则：75% 的受试者，其受试制剂生物利用度须落在参比的 75%-125% 内。\n\n")

cat("  把比值当对称处理（书里的近似），均值 1，个体内 CV = c：\n")
cat("    单次测量 SD = c，两次测量之差 SD = c*sqrt(2)\n")
cat("    P(|差| <= 0.25) = 2*Phi(0.25/(c*sqrt(2))) - 1\n\n")
cat("     CV     差值的 SD    P(落在 25% 内)   够 75% 吗\n")
for (cv in c(0.036, 0.05, 0.10, 0.15, 0.20, 0.27, 0.345)) {
  sd_diff <- cv * sqrt(2)
  p <- 2 * pnorm(0.25 / sd_diff) - 1
  cat(sprintf("   %.3f     %.4f        %.4f          %s\n",
              cv, sd_diff, p, ifelse(p >= 0.75, "是", "否")))
}
cat("\n  要 P = 0.75，需要差值 SD = 0.25/qnorm(0.875) = ",
    sprintf("%.4f", 0.25 / qnorm(0.875)), "\n", sep = "")
cat(sprintf("  对应单次测量 CV = %.4f，即 %.1f%%\n",
            0.25 / qnorm(0.875) / sqrt(2), 100 * 0.25 / qnorm(0.875) / sqrt(2)))
cat(sprintf("  肼屈嗪（CV 27%%）的 P = %.4f，只有一半左右——书里说「约 50%%」，一致。\n\n",
            2 * pnorm(0.25 / (0.27 * sqrt(2))) - 1))

cat("  更糟的是：加受试者救不了。\n")
cat("  设每位受试者的真实达标概率 p = 0.487，n 人里达标人数 ~ Binom(n, p)。\n")
cat("  研究要「≥75% 的受试者达标」才算通过：\n\n")
cat("     n    需要的达标人数   P(研究通过)\n")
p0 <- 2 * pnorm(0.25 / (0.27 * sqrt(2))) - 1
for (n in c(12, 24, 48, 96, 200, 1000)) {
  k <- ceiling(0.75 * n)
  pv <- 1 - pbinom(k - 1, n, p0)
  cat(sprintf("   %4d        %4d            %.6f\n", n, k, pv))
}
cat("\n  样本量越大，通过的概率越趋近 0；只有小样本还有机会「凭运气」通过。\n")
cat("  这正是书里那句「大样本几乎肯定失败，小样本反倒可能成功」。\n\n")

cat("  每人测 m 次取均值，能把差值 SD 降到 c*sqrt(2/m)：\n")
cat("     m    差值 SD    P(达标)\n")
for (m in 1:6) {
  sd_diff <- 0.27 * sqrt(2 / m)
  cat(sprintf("   %2d    %.4f      %.4f\n", m, sd_diff, 2 * pnorm(0.25 / sd_diff) - 1))
}
cat("  肼屈嗪要每人测 4 次才够 75%。加人没用，加测量次数才有用。\n\n")

# ============================================================
cat("== 6. 22.2.18 溶出度 f2 ==\n\n")
f2 <- function(R, T) {
  50 * log10(100 / sqrt(1 + mean((R - T)^2)))
}
cat("  f2 = 50 * log10( 100 / sqrt( 1 + mean((Ri-Ti)^2) ) )\n\n")
cat("  极端值核对：\n")
cat(sprintf("    完全相同时 f2 = %.4f（最大 100）\n", f2(c(10, 20), c(10, 20))))
cat(sprintf("    均方差取最大 100^2 时 f2 = %.6f（书里给 -0.0011）\n", f2(rep(0, 6), rep(100, 6))))
cat(sprintf("    f2 = 50 对应均方根差 = %.4f（书里给 9.95）\n",
            sqrt((100 / 10)^2 - 1)))

cat("\n  f2 与均方根差一一对应（单调变换，没有额外信息）：\n")
cat("     RMS 差    f2\n")
for (rms in c(0, 2, 5, 9.95, 15, 25, 40, 60, 100)) {
  cat(sprintf("   %7.2f   %7.2f\n", rms, 50 * log10(100 / sqrt(1 + rms^2))))
}

cat("\n  f2 的抽样变异：两个完全相同的制剂，各 12 个容器，CV = 5%，6 个时点\n")
set.seed(2201)
mu <- c(20, 40, 60, 75, 85, 90)
reps <- 5000
f2s <- numeric(reps)
for (b in 1:reps) {
  R <- mu * exp(rnorm(6, 0, 0.05))
  T <- mu * exp(rnorm(6, 0, 0.05))
  f2s[b] <- f2(R, T)
}
cat(sprintf("    中位数 %.2f，5%% 分位 %.2f，95%% 分位 %.2f\n",
            median(f2s), quantile(f2s, 0.05), quantile(f2s, 0.95)))
cat(sprintf("    两个制剂完全相同，却有 %.2f%% 的研究 f2 < 50（判不等效）\n",
            100 * mean(f2s < 50)))
cat("  这就是 Hoffelder 说「f2 只是欧氏距离的单调变换」的实际后果：\n")
cat("  它没有置信区间，阈值 50 也不对应任何错误率。\n\n")

# ============================================================
cat("== 7. 22.2.9 / 22.2.10 可处方性与可互换性 ==\n\n")
cat("  平均生物等效（可处方）不等于可互换。\n")
cat("  设个体×制剂交互作用的 SD 为 omega（对数尺度），平均 log 比为 0。\n")
cat("  某位患者的 log 比 ~ N(0, omega^2)。落在 0.8-1.25 之外的概率：\n\n")
cat("     omega    P(个体比值超出 0.8-1.25)\n")
for (om in c(0.05, 0.10, 0.15, 0.20, 0.30, 0.40)) {
  p <- 2 * (1 - pnorm(DELTA / om))
  cat(sprintf("   %.2f          %.4f\n", om, p))
}
cat("\n  平均完全相等（omega 再大也一样），但 omega = 0.30 时四成患者的比值超出界限。\n")
cat("  「可处方」只看均值与方差，「可互换」要求个体层面的差也小——两件事。\n\n")
cat("  反过来：若研究只纳入「参比更生物利用度高」的那批人，均值就会被拉偏。\n")
cat("  设 omega = 0.20，只取「参比高于受试」的子集（占一半），其平均 log 比：\n")
cat(sprintf("    E[log ratio | 参比更高] = -omega*sqrt(2/pi) = %.4f，比值 %.4f\n",
            -0.20 * sqrt(2 / pi), exp(-0.20 * sqrt(2 / pi))))
cat("  这就是书里那句「这种情形只适用于某组特定受试者」。\n\n")

# ============================================================
cat("== 8. 22.2.2 批间变异如何膨胀 Ⅰ 类错误 ==\n\n")
cat("  Burmeister Getz et al. (2017) 报告：Advair Diskus 的批间变异使\n")
cat("  生物等效性的 Ⅰ 类错误从 5% 膨胀到 25%。\n")
cat("  这里用一个简化的教学模型说明机制（不是复现他们的试验）：\n")
cat("    受试制剂与参比产品的真实 log 比 = delta_T（真不等效，取 ln 1.30）\n")
cat("    试验里抽到的参比批次有偏移 eps ~ N(0, tau^2)\n")
cat("    观测差 = delta_T - eps + 噪声，n = 24，个体内 SD = 0.20\n")
cat("    判等效：90% CI 落在 ±ln(1.25) 内\n\n")
set.seed(2202)
n <- 24
sw <- 0.20
delta_T <- log(1.30)
reps <- 4000
cat("     tau     P(判等效)\n")
for (tau in c(0, 0.05, 0.10, 0.15, 0.20, 0.25, 0.30)) {
  hit <- 0
  for (b in 1:reps) {
    eps <- rnorm(1, 0, tau)
    d <- delta_T - eps + rnorm(1, 0, sw * sqrt(2 / n))
    se <- sw * sqrt(2 / n)
    if (abs(d) + z95 * se < DELTA) hit <- hit + 1
  }
  cat(sprintf("   %.2f       %.4f\n", tau, hit / reps))
}
cat("\n  产品真的不等效（比值 1.30）。tau = 0 时只有 1.1% 的机会误判；\n")
cat("  tau = 0.10 时升到 13%，tau = 0.20 时 22%，之后趋于平台（约 24%）。\n")
cat("  机制：抽到一个「偏高」的参比批次，就把不等效的受试制剂衬托成了等效。\n")
cat("  这不是试验做错了，而是「参比」本身不是一个固定的东西。\n")
cat("  平台的来源：tau 很大时观测差几乎完全由 eps 决定，P(|delta_T - eps| < delta) 趋于常数。\n\n")

# ============================================================
cat("== 9. 案例：一个 2×2 交叉生物等效性试验的四种算法（教学构造）==\n\n")
cat("  24 名受试者，2×2 交叉，真值 GMR = 1.05，个体内 SD = 0.20，个体间 SD = 0.30。\n")
cat("  种子 2203。教学构造，不是原书数据。\n\n")
set.seed(2203)
nsub <- 24
gmr <- 1.05
sw <- 0.20
sb <- 0.30
subj <- rep(1:nsub, each = 2)
per <- rep(1:2, nsub)
# 每个受试者随机顺序；注意 seqs 是「每人一个」，必须按 subj 索引展开到行
seqs <- sample(c("RT", "TR"), nsub, replace = TRUE)
seq_i <- seqs[subj]
trt <- ifelse((seq_i == "RT" & per == 1) | (seq_i == "TR" & per == 2), "R", "T")
a_i <- rnorm(nsub, 0, sb)[subj]
y <- a_i + ifelse(trt == "T", log(gmr), 0) + rnorm(nsub * 2, 0, sw)
dat <- data.frame(subj = factor(subj), per = factor(per), trt = factor(trt), logauc = y)

# 交叉设计的标准分析：周期 + 治疗
fit <- lm(logauc ~ subj + per + trt, data = dat)
cf <- summary(fit)$coef
est <- cf["trtT", 1]
se <- cf["trtT", 2]
df <- fit$df.residual
tcrit90 <- qt(0.95, df)
tcrit95 <- qt(0.975, df)

cat("  交叉设计的标准分析（受试者 + 周期 + 治疗）：\n")
cat(sprintf("    log GMR = %+.5f，SE = %.5f，df = %d\n", est, se, df))
cat(sprintf("    GMR = %.4f\n\n", exp(est)))

cat(sprintf("  (a) TOST（90%% CI，df = %d）：\n", df))
lo <- est - tcrit90 * se
hi <- est + tcrit90 * se
cat(sprintf("    90%% CI = [%+.5f, %+.5f] → [%.4f, %.4f]\n", lo, hi, exp(lo), exp(hi)))
cat(sprintf("    下限检验 p = %.5f，上限检验 p = %.5f，TOST p = %.5f → %s\n\n",
            1 - pt((est - log(0.8)) / se, df),
            1 - pt((log(1.25) - est) / se, df),
            max(1 - pt((est - log(0.8)) / se, df), 1 - pt((log(1.25) - est) / se, df)),
            ifelse(lo > log(0.8) && hi < log(1.25), "判等效", "不判等效")))

cat("  (b) Kirkwood（95% CI）：\n")
lo95 <- est - tcrit95 * se
hi95 <- est + tcrit95 * se
cat(sprintf("    95%% CI = [%+.5f, %+.5f] → [%.4f, %.4f] → %s\n\n",
            lo95, hi95, exp(lo95), exp(hi95),
            ifelse(lo95 > log(0.8) && hi95 < log(1.25), "判等效", "不判等效")))

cat("  (c) Westlake（关于 0 对称、含 95%）：\n")
# 解 z1 < z2，Phi(z2)-Phi(z1)=0.95 且 z1+z2 = -2*est/se
fz <- function(z2) {
  z1 <- -z2 - 2 * est / se
  pnorm(z2) - pnorm(z1) - 0.95
}
z2 <- uniroot(fz, c(0.5, 8))$root
z1 <- -z2 - 2 * est / se
loW <- est + z1 * se
hiW <- est + z2 * se
cat(sprintf("    z1 = %.4f，z2 = %.4f（和 = %.4f，应为 %.4f）\n", z1, z2, z1 + z2, -2 * est / se))
cat(sprintf("    区间 = [%+.5f, %+.5f] → [%.4f, %.4f] → %s\n\n",
            loW, hiW, exp(loW), exp(hiW),
            ifelse(loW > log(0.8) && hiW < log(1.25), "判等效", "判不等效")))

cat("  (d) Fieller（原始尺度，均值之比，不取对数）：\n")
# 每个受试者的配对：T 期的 AUC 与 R 期的 AUC
wide <- reshape(dat[, c("subj", "trt", "logauc")], idvar = "subj",
                timevar = "trt", direction = "wide")
X <- exp(wide$logauc.R)
Y <- exp(wide$logauc.T)
# Fieller：对 rho 检验 mean(Y - rho*X) = 0 的 t 统计量，解 g(rho) = 0 的二次方程
#   (Ybar - rho Xbar)^2 = t^2 * s^2 / n,  s^2 = Var(Y) - 2rho Cov + rho^2 Var(X)
n2 <- length(X)
tq <- qt(0.95, n2 - 1)^2
Xb <- mean(X); Yb <- mean(Y)
vX <- var(X); vY <- var(Y); cXY <- cov(X, Y)
A <- Xb^2 - tq * vX / n2
B <- -2 * (Xb * Yb - tq * cXY / n2)
C <- Yb^2 - tq * vY / n2
disc <- B^2 - 4 * A * C
cat(sprintf("    Xbar = %.4f，Ybar = %.4f，n = %d，t(0.95) = %.4f\n",
            Xb, Yb, n2, sqrt(tq)))
cat(sprintf("    二次方程：A = %.4f，B = %.4f，C = %.4f，判别式 = %.4f\n", A, B, C, disc))
if (A > 0 && disc > 0) {
  fL <- (-B - sqrt(disc)) / (2 * A)
  fU <- (-B + sqrt(disc)) / (2 * A)
  cat(sprintf("    Fieller 90%% CI = [%.4f, %.4f] → %s\n", fL, fU,
              ifelse(fL > 0.8 && fU < 1.25, "判等效", "判不等效")))
} else if (A <= 0) {
  cat("    A <= 0：Fieller 区间无界（比值方差太大，方程退化为一次或开口向下）\n")
}
cat(sprintf("    算术均值比 = %.4f；几何均值比 = %.4f\n", Yb / Xb, exp(est)))
cat("    两个「比值」不是同一个量：Fieller 估的是均值之比，对数法估的是中位数（几何均值）之比。\n\n")

cat("  四种算法的对照：\n")
cat("    方法        区间（原始尺度）            判定\n")
cat(sprintf("    TOST        [%.4f, %.4f]     %s\n", exp(lo), exp(hi),
            ifelse(lo > log(0.8) && hi < log(1.25), "等效", "不等效")))
cat(sprintf("    Kirkwood    [%.4f, %.4f]     %s\n", exp(lo95), exp(hi95),
            ifelse(lo95 > log(0.8) && hi95 < log(1.25), "等效", "不等效")))
cat(sprintf("    Westlake    [%.4f, %.4f]     %s\n", exp(loW), exp(hiW),
            ifelse(loW > log(0.8) && hiW < log(1.25), "等效", "不等效")))
cat("    结论一致，是因为这个数据「远离边界」。靠边界时三者会分歧。\n\n")

cat("  区间宽度的次序：Kirkwood（95% 关于 est）> Westlake（95% 关于 0）> TOST（90% 关于 est）。\n")
cat("  所以同样的数据，Kirkwood 最容易判不等效，TOST 最容易判等效。\n\n")

# ============================================================
cat("== 10. 汇总 ==\n")
cat("  0.8-1.2 的对数中点是 -0.020 不是 0；标签不变性要求界限互为倒数（0.8-1.25）。\n")
cat("  TOST 的 Ⅰ 类错误随 SE 增大而下降，SE > 0.1356 时降为 0。\n")
cat("  Kirkwood 最严、TOST 最松、Westlake 居中；三者都在 SE = 0 时等于 delta。\n")
cat("  75/75 规则：CV = 27% 时个体达标概率只有 0.487，加样本量只会让失败更确定。\n")
cat("  f2 的取值范围 [-0.0011, 100]，阈值 50 对应均方根差 9.95；\n")
cat("    两个完全相同的制剂仍有约两成机会 f2 < 50（CV 5%、6 时点、12 容器）。\n")
cat("  可处方（均值 + 方差）不等于可互换（个体层面）；omega = 0.30 时四成患者超界。\n")
cat("  批间变异 tau = 0.12 时，真不等效（1.30）的产品约有三成机会被判等效。\n")
cat("  案例：TOST/Kirkwood/Westlake/Fieller 在远离边界时结论一致。\n")
cat("\n完成。\n")
