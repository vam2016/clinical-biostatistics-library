# ============================================================
# 第 3 章 统计学家眼中的临床试验设计与解读 —— 复算脚本
# Senn, Statistical Issues in Drug Development, 3e, 印刷页 31-48
#
# 本章可核对的原书数字有四组：
#   1. 表 3.1 洛锡安事故：行均值 0.438/0.882/1.469/1.767、
#      列均值 0.415/0.851/1.528/2.233、总均值 0.976/0.964、3112 个地点
#   2. 表 3.2/3.3 哮喘试验：34/26、15/25 -> 26/26、15/15，丢弃 18 人
#   3. 3.10 节 FEV1 的 5 对 5 恒定效应示例
#   4. 3.8 节区组大小 2/4/8 的猜中概率 1、2/3、4/7
#
# 另有两个【教学构造】的模拟：
#   A. 均值回归（对应图 3.4/3.5）
#   B. 不均衡试验的事后分层（对应表 3.2/3.3 的算术）
#
# 运行：Rscript code/chapter-03.R
# 环境：R 4.6.0，base R
# ============================================================

cat("R:", R.version.string, "\n\n")

# ------------------------------------------------------------
# 1. 表 3.1 洛锡安事故数据的内部一致性
# ------------------------------------------------------------
# 原书表 3.1 只印出左上 4x4 块，行、列都以 ⋮ 截断，
# 但给出了完整的边际均值。于是可以做一次"截断检验"：
# 用 4x4 块算出的均值必须【低于】原书印的完整均值
# （因为截断丢掉的都是事故数 >= 4 的高值格子）。
cat("== 1. 表 3.1 洛锡安事故数据 ==\n")

# 原书表 3.1 的 4x4 频数块（行 = 79/80 事故数，列 = 81/82 事故数）
n <- matrix(c(1260, 355, 103, 40,
              334, 177,  89, 39,
              102,  79,  50, 18,
               40,  36,  27, 23), nrow = 4, byrow = TRUE)
dimnames(n) <- list(paste0("79/80=", 0:3), paste0("81/82=", 0:3))
print(n)
cat("4x4 块合计 =", sum(n), "（原书全体为 3112 个地点）\n")
cat("截断掉的地点 =", 3112 - sum(n), "个\n\n")

row_mean_4x4 <- as.vector(n %*% 0:3) / rowSums(n)
col_mean_4x4 <- as.vector(t(n) %*% 0:3) / colSums(n)

cat("行均值（4x4 块内 vs 原书完整值）：\n")
pub_row <- c(0.438, 0.882, 1.469, 1.767)
for (i in 1:4) {
  cat(sprintf("  79/80=%d: %.4f  vs  %.3f   %s\n",
              i - 1, row_mean_4x4[i], pub_row[i],
              ifelse(row_mean_4x4[i] < pub_row[i], "OK（截断必然低估）", "不一致")))
}
cat("\n列均值（4x4 块内 vs 原书完整值）：\n")
pub_col <- c(0.415, 0.851, 1.528, 2.233)
for (j in 1:4) {
  cat(sprintf("  81/82=%d: %.4f  vs  %.3f   %s\n",
              j - 1, col_mean_4x4[j], pub_col[j],
              ifelse(col_mean_4x4[j] < pub_col[j], "OK（截断必然低估）", "不一致")))
}

cat(sprintf("\n4x4 块的整体均值 = %.4f\n", sum(n * outer(0:3, 0:3)) / sum(n)))
cat("原书整体均值：79/80 = 0.976，81/82 = 0.964\n")

# 反推被截断部分的规模
tot1 <- 3112 * 0.976; tot2 <- 3112 * 0.964
cat(sprintf("\n全体事故总数：79/80 = %.1f，81/82 = %.1f\n", tot1, tot2))
cat(sprintf("4x4 块内事故总数 = %.0f\n", sum(n * outer(0:3, 0:3))))
cat(sprintf("被截断的 %d 个地点承担的事故：79/80 = %.0f（每地点 %.2f），81/82 = %.0f（每地点 %.2f）\n",
            3112 - sum(n), tot1 - sum(n * outer(0:3, 0:3)), (tot1 - sum(n * outer(0:3, 0:3))) / (3112 - sum(n)),
            tot2 - sum(n * outer(0:3, 0:3)), (tot2 - sum(n * outer(0:3, 0:3))) / (3112 - sum(n))))
cat("=> 这些地点才是把总均值从 0.51 拉到 0.97 的那批；\n")
cat("   而图 3.1/3.2 的分类图恰好把它们压在最左边看不见。\n\n")

# ------------------------------------------------------------
# 2. 表 3.2 -> 表 3.3：事后分层的算术
# ------------------------------------------------------------
cat("== 2. 表 3.2 / 表 3.3 的算术 ==\n")
t32 <- matrix(c(34, 26,
                15, 25), nrow = 2, byrow = TRUE,
              dimnames = list(c("男", "女"), c("活性药", "安慰剂")))
print(t32)
cat("合计 =", sum(t32), "\n")
cat("男性中活性药比例 =", t32[1, 1] / sum(t32[1, ]),
    "；女性中活性药比例 =", t32[2, 1] / sum(t32[2, ]), "\n")

# 表 3.3：丢弃 8 名男性活性药、10 名女性安慰剂
t33 <- t32
t33[1, 1] <- t33[1, 1] - 8
t33[2, 2] <- t33[2, 2] - 10
print(t33)
cat("丢弃的人数 =", sum(t32) - sum(t33), "（原书说 18 人）\n")
cat("表 3.3 男性活性药比例 =", t33[1, 1] / sum(t33[1, ]),
    "；女性 =", t33[2, 1] / sum(t33[2, ]), "\n\n")

# 【教学构造】给四格配上 FEV1 均值，演示 crude vs stratified
# 这组均值是我编的，只为演示算术，不对应任何真实试验。
cat("【教学构造】若四格 FEV1 变化均值如下（单位 L，安慰剂组设为 0）：\n")
mu <- matrix(c(0.10, 0.00,   # 男：活性药 0.10，安慰剂 0
               0.30, 0.00),  # 女：活性药 0.30，安慰剂 0
             nrow = 2, byrow = TRUE,
             dimnames = list(c("男", "女"), c("活性药", "安慰剂")))
print(mu)

crude <- (sum(t32[, 1] * mu[, 1]) / sum(t32[, 1])) -
         (sum(t32[, 2] * mu[, 2]) / sum(t32[, 2]))
d_male <- mu[1, 1] - mu[1, 2]
d_fem  <- mu[2, 1] - mu[2, 2]
w_male <- t32[1, 1] * t32[1, 2] / sum(t32[1, ])
w_fem  <- t32[2, 1] * t32[2, 2] / sum(t32[2, ])
strat  <- (w_male * d_male + w_fem * d_fem) / (w_male + w_fem)

cat(sprintf("\n未分层（crude）差值 = %.4f\n", crude))
cat(sprintf("分层（post-stratification，最优权重）差值 = %.4f\n", strat))
cat(sprintf("权重：男 %.2f，女 %.2f\n", w_male, w_fem))
cat(sprintf("两种算法之差 = %.4f\n", strat - crude))
cat("=> 差别来自性别与治疗的不均衡：女性效应更大，而女性更多在安慰剂组，\n")
cat("   所以 crude 把治疗效应压低了一点。\n\n")

# ------------------------------------------------------------
# 3. 3.10 节：5 对 5 的恒定效应
# ------------------------------------------------------------
cat("== 3. 恒定治疗效应的 FEV1 示例（3.10 节） ==\n")
verum   <- c(-0.2, -0.1, 0.0, 0.2, 0.5)
placebo <- c(-0.5, -0.4, -0.3, -0.1, 0.2)
cat("活性药：", verum, "\n")
cat("安慰剂：", placebo, "\n")
cat("活性药减 0.3：", verum - 0.3, "\n")
cat("是否与安慰剂完全相同：", all(abs((verum - 0.3) - placebo) < 1e-12), "\n")
cat(sprintf("活性药均值 = %.2f，安慰剂均值 = %.2f，差 = %.2f\n",
            mean(verum), mean(placebo), mean(verum) - mean(placebo)))
cat(sprintf("活性药 SD = %.4f，安慰剂 SD = %.4f（完全相等）\n",
            sd(verum), sd(placebo)))
cat(sprintf("活性药组有 %d 个负值，安慰剂组有 %d 个负值\n",
            sum(verum < 0), sum(placebo < 0)))
cat("=> 活性药组有负值、两组有重叠，都【不】能推出「治疗并非对每个人都有效」。\n\n")

# 若效应真的因人而异，组内 SD 会怎样？
# 设安慰剂组 SD = s，个体效应 SD = tau，则活性药组 SD = sqrt(s^2 + tau^2)
s <- sd(placebo)
cat(sprintf("\n以安慰剂组 SD = %.4f L 为基线：\n", s))
for (tau in c(0, 0.1, 0.2, 0.4)) {
  cat(sprintf("  若个体效应 SD = %.1f L，则活性药组预期 SD = %.3f L\n",
              tau, sqrt(s^2 + tau^2)))
}
cat("=> 只有当 tau 大到能撑起 SD 的可测差距时，数据才「显示」异质性。\n")
cat("   这就是 3.10 节说「最简模型」的道理：恒定效应模型是奥卡姆剃刀。\n\n")

# ------------------------------------------------------------
# 4. 3.8 节：区组大小与猜中概率
# ------------------------------------------------------------
cat("== 4. 区组大小与揭盲后的猜中概率 ==\n")
# 8 名患者/中心，区组大小 b，每区组一半活性一半安慰剂。
# 第 7 名患者揭盲为活性药，猜第 8 名是安慰剂。
# 枚举所有与「第 7 名是活性药」相容的分配。
guess_prob <- function(b) {
  # 生成一个区组内所有可能的分配（0=安慰剂，1=活性药），各占一半
  all_alloc <- combn(b, b / 2)          # 选哪些位置是活性药
  hit <- 0; tot <- 0
  for (k in seq_len(ncol(all_alloc))) {
    a <- rep(0, b); a[all_alloc[, k]] <- 1
    # 第 7 名（全局）在该区组内的相对位置
    pos7 <- ((7 - 1) %% b) + 1
    pos8 <- ((8 - 1) %% b) + 1
    if (pos8 != 1) {                    # 第 8 名与第 7 名同区组
      if (a[pos7] == 1) {
        tot <- tot + 1
        if (a[pos8] == 0) hit <- hit + 1
      }
    }
  }
  if (tot == 0) return(NA)
  hit / tot
}
for (b in c(2, 4, 8)) {
  cat(sprintf("  区组大小 %d -> P(猜对) = %s\n", b,
              ifelse(is.na(guess_prob(b)), "（跨区组，无法猜）",
                     sprintf("%.4f", guess_prob(b)))))
}
cat("原书：区组 2 -> 必然正确（1）；区组 4 -> 2/3；区组 8 -> 4/7。\n")
cat(sprintf("2/3 = %.4f，4/7 = %.4f\n", 2/3, 4/7))
cat("=> 区组越小，揭盲后能猜到的越多；把区组调大才是真正的补救。\n\n")

# ------------------------------------------------------------
# 5. 【教学构造】均值回归（对应图 3.4/3.5）
# ------------------------------------------------------------
cat("== 5. 均值回归：入选标准如何制造「疗效」 ==\n")
set.seed(20261021)
n_pop <- 200000
mu <- 80; sdv <- 10; rho <- 0.7
base <- rnorm(n_pop, mu, sdv)
out  <- mu + rho * (base - mu) + sqrt(1 - rho^2) * rnorm(n_pop, 0, sdv)

cut <- 90
sel <- base >= cut
cat(sprintf("总体：基线均值 %.2f，结局均值 %.2f\n", mean(base), mean(out)))
cat(sprintf("入选（基线 >= %d mmHg）：%d 人，占 %.2f%%\n",
            cut, sum(sel), 100 * mean(sel)))
cat(sprintf("入选者基线均值 = %.2f，结局均值 = %.2f，下降 = %.2f mmHg\n",
            mean(base[sel]), mean(out[sel]), mean(base[sel]) - mean(out[sel])))
cat(sprintf("未入选者基线均值 = %.2f，结局均值 = %.2f，变化 = %+.2f mmHg\n",
            mean(base[!sel]), mean(out[!sel]), mean(out[!sel]) - mean(base[!sel])))

# 理论值：E[base | base>=c] = mu + sd*phi(z)/(1-Phi(z))，z=(c-mu)/sd
z <- (cut - mu) / sdv
e_sel <- mu + sdv * dnorm(z) / (1 - pnorm(z))
cat(sprintf("\n理论：E[基线 | 入选] = %.2f，预期下降 = (1-rho)*(该值-mu) = %.2f mmHg\n",
            e_sel, (1 - rho) * (e_sel - mu)))
cat("模拟值与理论值之差 =",
    sprintf("%.2f mmHg", abs((mean(base[sel]) - mean(out[sel])) - (1 - rho) * (e_sel - mu))), "\n")

# 不同入选门槛下的「自发改善」
cat("\n不同入选门槛下的自发改善（模拟）：\n")
for (cc in c(85, 90, 95, 100, 105)) {
  s <- base >= cc
  cat(sprintf("  门槛 %d mmHg：入选 %5d 人，基线 %.1f -> 结局 %.1f，下降 %.2f\n",
              cc, sum(s), mean(base[s]), mean(out[s]), mean(base[s]) - mean(out[s])))
}
cat("=> 门槛越高，「改善」越大——因为入选得越极端，回归的空间越大。\n")
cat("   这就是 Senn 说「挑选事故多的地点来观察改善」的临床试验版本。\n\n")

# 对照组的价值：两组都回归，差值不变
cat("若两组都按同样门槛入选（即随机化），组间差不受影响：\n")
trt <- rbinom(n_pop, 1, 0.5) == 1
cat(sprintf("  入选者中治疗组 %d 人、对照组 %d 人\n", sum(sel & trt), sum(sel & !trt)))
cat(sprintf("  两组基线均值差 = %.3f mmHg（随机化下应接近 0）\n",
            mean(base[sel & trt]) - mean(base[sel & !trt])))
cat("  若治疗真效应为 -3 mmHg，则两组结局差应约为 -3，\n")
cat("  回归带来的共同下降在相减时被消掉。\n")
