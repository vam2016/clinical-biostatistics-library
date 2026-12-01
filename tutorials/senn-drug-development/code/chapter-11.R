# ============================================================
# 第 11 章 意向治疗、缺失数据与相关议题 —— 复算脚本
# Senn, Statistical Issues in Drug Development, 3e, 印刷页 203-223
#
# 本章的数字来源分三类：
#   [原书]   直接印在书上的数，逐格核对
#   [复算]   按原书公式算出来的数，书上没印
#   [模拟]   教学构造的模拟，用来把论证跑成数字
#
# 章节对应：
#   1. 表 11.1：202 个对比的交叉分类
#   2. ITT 的稀释：不依从把效应乘上依从比例
#   3. PP 的偏倚：依从与预后相关时
#   4. MCAR / MAR / MNAR：完整病例分析的偏倚
#   5. 汇总测量：算术均值 vs 调和均值
#   6. LOCF：线性趋势下的偏倚
#   7. 单一填补与多重填补：方差估计
#   8. 11.A 附录：E[sigma^2 hat] = sigma^2
#   9. Gould 的秩方法
#  10. 发表偏倚：按质量投稿 vs 按录用概率投稿
#  11. 汇总：本章复算与书上数字的对照
#
# 运行：Rscript code/chapter-11.R
# 环境：R 4.6.0，base R
# ============================================================

cat("R:", R.version.string, "\n\n")

# ------------------------------------------------------------
# 1. 表 11.1：202 个对比的交叉分类
# ------------------------------------------------------------
cat("== 1. 表 11.1：MMRM 与 LOCF 的交叉分类 ==\n")

# 行 = MMRM，列 = LOCF
tab <- matrix(c(107, 11,
                25,  59),
              nrow = 2, byrow = TRUE,
              dimnames = list(c("MMRM 不显著", "MMRM 显著"),
                              c("LOCF 不显著", "LOCF 显著")))
print(tab)
cat("  行合计：", rowSums(tab), "\n")
cat("  列合计：", colSums(tab), "\n")
cat("  总合计：", sum(tab), "\n")
cat("  => 书上印的行合计是 108 / 84，但 107 + 11 = 118，\n")
cat("     而 108 + 84 = 192 != 202。所以 108 应为 118。（原书问题 #51）\n")
cat("     列合计 132 / 70 与总合计 202 都是对的。\n\n")

# 四分相关：假定数据是二分正态的离散实现
pbivnorm <- function(h, k, r) {
  if (abs(r) < 1e-9) return(pnorm(h) * pnorm(k))
  f <- function(x) dnorm(x) * pnorm((k - r * x) / sqrt(1 - r^2))
  integrate(f, -12, h, rel.tol = 1e-11)$value
}
tetrachoric <- function(a, b, c, d) {
  N <- a + b + c + d
  t1 <- qnorm((a + b) / N); t2 <- qnorm((a + c) / N)
  uniroot(function(r) pbivnorm(t1, t2, r) - a / N, c(-0.999, 0.999))$root
}

a <- 107; b <- 11; cc <- 25; d <- 59; N <- a + b + cc + d
cat(sprintf("  四分相关 = %.4f（书上印 0.85）\n", tetrachoric(a, b, cc, d)))
cat(sprintf("  Pearson phi = %.4f\n",
            (a*d - b*cc) / sqrt((a+b)*(cc+d)*(a+cc)*(b+d))))
cat(sprintf("  优势比 = %.2f（log = %.2f）\n", a*d/(b*cc), log(a*d/(b*cc))))
pobs <- (a + d) / N
pexp <- ((a+b)/N) * ((a+cc)/N) + ((cc+d)/N) * ((b+d)/N)
cat(sprintf("  观察一致率 = %.4f，期望一致率 = %.4f，kappa = %.4f\n",
            pobs, pexp, (pobs - pexp) / (1 - pexp)))
cat(sprintf("  McNemar 精确双侧 P = %.4f（b = %d，c = %d）\n",
            2 * pbinom(min(b, cc), b + cc, 0.5), b, cc))
cat(sprintf("  LOCF 显著率 = %.4f，MMRM 显著率 = %.4f\n",
            (b + d) / N, (cc + d) / N))
cat("  => LOCF 检出的显著结果更少：在本书这个例子里它平均偏保守。\n")
cat("     但 McNemar 显示不一致是有方向性的（25 对 11，P = 0.029），\n")
cat("     不是随机的「五五开」。\n\n")

# ------------------------------------------------------------
# 2. ITT 的稀释：不依从把效应乘上依从比例
# ------------------------------------------------------------
cat("== 2. ITT 的稀释：效应乘上依从比例 ==\n")

set.seed(1101)
nArm <- 400; tau <- 1.0

simDilution <- function(pi, n = nArm, B = 4000) {
  itt <- pp <- numeric(B)
  for (i in seq_len(B)) {
    comp_t <- rbinom(n, 1, pi)
    comp_c <- rbinom(n, 1, pi)
    y_t <- tau * comp_t + rnorm(n)
    y_c <- rnorm(n)
    itt[i] <- mean(y_t) - mean(y_c)
    pp[i] <- mean(y_t[comp_t == 1]) - mean(y_c[comp_c == 1])
  }
  c(ITT = mean(itt), PP = mean(pp),
    ITT_se = sd(itt), PP_se = sd(pp))
}

# 与 senn.js 的 ittPp() 同一生成模型：耐受性 U 同时影响依从与结局。
# 这样讲义里的 R 与页面上的交互图跑的是同一个模型。
simIttPp <- function(pi, betaU = 0, n = 300, B = 3000) {
  base <- qlogis(pi)
  itt <- pp <- numeric(B)
  for (i in seq_len(B)) {
    U <- rnorm(n)
    comp_t <- rbinom(n, 1, plogis(base + betaU * U))
    y_t <- tau * comp_t + 0.8 * U + rnorm(n)
    comp_c <- rbinom(n, 1, pi)
    y_c <- rnorm(n)
    itt[i] <- mean(y_t) - mean(y_c)
    pp[i] <- mean(y_t[comp_t == 1]) - mean(y_c[comp_c == 1])
  }
  c(ITT = mean(itt), PP = mean(pp), bias = mean(pp) - tau,
    ITT_se = sd(itt), PP_se = sd(pp))
}

cat("  真实药理效应 tau = 1.0，每组 400 人，B = 4000\n")
cat("  依从比例    ITT 估计    PP 估计     ITT 标准误   PP 标准误\n")
for (pi in c(0.9, 0.7, 0.5, 0.3)) {
  r <- simDilution(pi)
  cat(sprintf("  %.1f         %.4f      %.4f      %.4f       %.4f\n",
              pi, r[1], r[2], r[3], r[4]))
}
cat("  => ITT 估计 = 依从比例 x 真实效应（稀释）；\n")
cat("     PP 估计始终接近 1.0，但标准误随依从比例下降而增大——\n")
cat("     因为只用了依从者，有效样本量按 pi 缩水。\n")
cat("     依从比例 0.3 时，ITT 只剩真实效应的三成，PP 的标准误是 ITT 的 1.7 倍。\n\n")

# ------------------------------------------------------------
# 3. PP 的偏倚：依从与预后相关时
# ------------------------------------------------------------
cat("== 3. PP 的偏倚：依从与预后相关时 ==\n")

# 治疗组：耐受性 U 同时决定依从与结局；对照组：依从随机（依从比例 0.7）
set.seed(1102)
cat("  依从比例固定 0.7；治疗组：耐受性 U 同时抬高依从概率与结局（系数 0.8）\n")
cat("  betaU    ITT 估计    PP 估计     PP 相对 tau = 1 的偏倚\n")
for (bu in c(0, 0.5, 1, 1.5)) {
  r <- simIttPp(0.7, bu)
  cat(sprintf("  %.1f      %.4f      %.4f      %+.4f\n", bu, r[1], r[2], r[3]))
}
cat("  => betaU = 0 时 PP 无偏；一旦「能耐受的人既更依从、结局也更好」，\n")
cat("     PP 就系统性高估，而 ITT 同时被稀释。两个估计一上一下，\n")
cat("     真实值 1.0 夹在中间——这正是 11.2.2 节说的两难：\n")
cat("     排除不依从者，等于把「因不满疗效而退出」的人从分母里拿掉。\n\n")

# ------------------------------------------------------------
# 4. MCAR / MAR / MNAR：完整病例分析的偏倚
# ------------------------------------------------------------
cat("== 4. MCAR / MAR / MNAR：完整病例分析 ==\n")

simMissing <- function(mech, n = 500, B = 4000) {
  set.seed(1103)
  cc <- numeric(B); locf <- numeric(B)
  for (i in seq_len(B)) {
    trt <- rep(0:1, each = n / 2)
    y1 <- rnorm(n)                                   # 基线
    y2 <- 1 + tau * trt + 0.6 * y1 + rnorm(n)        # 终点
    p <- switch(mech,
      MCAR  = rep(0.3, n),
      MARb  = plogis(-1.0 + 1.2 * y1),               # 依赖已观测的基线
      MARi  = plogis(-1.0 + 1.2 * (0.5 + 0.5 * trt + 0.6 * y1 + rnorm(n))),
      MNAR  = plogis(-1.0 + 1.2 * y2)                # 依赖未观测的终点
    )
    obs <- rbinom(n, 1, 1 - p) == 1
    # 完整病例
    cc[i] <- mean(y2[obs & trt == 1]) - mean(y2[obs & trt == 0])
    # LOCF：缺失者用 y1 填补
    y2i <- ifelse(obs, y2, y1)
    locf[i] <- mean(y2i[trt == 1]) - mean(y2i[trt == 0])
  }
  c(CC = mean(cc), LOCF = mean(locf))
}

cat("  真实效应 tau = 1.0；终点 = 1 + tau*trt + 0.6*基线 + 误差\n")
cat("  缺失机制             完整病例    LOCF      完整病例的偏倚\n")
for (m in c("MCAR", "MARb", "MARi", "MNAR")) {
  r <- simMissing(m)
  cat(sprintf("  %-20s %.4f      %.4f    %+.4f\n", m, r[1], r[2], r[1] - tau))
}
cat("  => MCAR：完整病例无偏，只是损失信息。\n")
cat("     MAR（只依赖基线）：基线在两组间平衡，所以差值仍无偏。\n")
cat("     MAR（依赖基线后的中间值）：完整病例开始有偏（-0.035）。\n")
cat("     MNAR（依赖未观测的终点）：偏倚最大（-0.27），方向由机制决定。\n")
cat("     LOCF 在四种机制下都比完整病例差得多：它把缺失者的基线\n")
cat("     当终点，把两组的差异压向 0（MNAR 下只剩 0.09）。\n\n")

# ------------------------------------------------------------
# 5. 汇总测量：算术均值 vs 调和均值
# ------------------------------------------------------------
cat("== 5. 汇总测量：等权合并损失多少效率 ==\n")

# 患者 i 有 k_i 次测量，其均值的方差 V_i = sigma^2 / k_i
# 等权合并：Var = mean(V_i)/n；最优：Var = harmonic(V_i)/n
effLoss <- function(frac_single, k_single = 1, k_full = 4) {
  k <- c(rep(k_single, round(100 * frac_single)), rep(k_full, round(100 * (1 - frac_single))))
  V <- 1 / k
  c(arith = mean(V), harm = 1 / mean(k), ratio = (1 / mean(k)) / mean(V))
}

cat("  设 sigma^2 = 1，完整者测 4 次、缺失者只测 1 次\n")
cat("  只测 1 次的比例   算术均值 V    调和均值 V    效率比\n")
for (f in c(0, 0.1, 0.2, 0.3, 0.5, 0.8)) {
  r <- effLoss(f)
  cat(sprintf("  %.1f               %.4f        %.4f        %.4f\n", f, r[1], r[2], r[3]))
}
cat("  => 式 (11.1) 等权合并的方差是 V_bar/n，式 (11.2) 最优加权是 V_h/n。\n")
cat("     两者之比 = 调和均值 / 算术均值，只要方差不等就 < 1。\n")
cat("     20% 的患者只测一次时，等权合并的方差是最优的 1.36 倍——\n")
cat("     等价于白白丢掉约 26% 的样本量。\n")
cat("     注意效率比不是单调的：两端都是 1（方差全相等），中间凹下去，\n")
cat("     f = 0.5 时最差（0.64）——两个方差值各占一半时，等权的错配最大。\n")
cat("     代数上 ratio = 1/[(4-3f)(0.25+0.75f)]，分母在 f = 0.5 取极大。\n\n")

# ------------------------------------------------------------
# 6. LOCF：线性趋势下的偏倚
# ------------------------------------------------------------
cat("== 6. LOCF：线性趋势下的偏倚 ==\n")

# 真实轨迹 Y(t) = a + b*t；患者在第 d 次访视后退出，LOCF 把 Y(d) 带到 T
locfBias <- function(b, T = 4, dMean = 2, B = 20000) {
  set.seed(1104)
  bhat <- numeric(B)
  for (i in seq_len(B)) {
    d <- pmax(1, pmin(T - 1, round(rnorm(1, dMean, 0.8))))
    trueT <- b * T
    locfT <- b * d
    bhat[i] <- locfT - trueT
  }
  mean(bhat)
}
cat("  真实斜率 b（每访视改善量）   LOCF 在终点处的平均偏倚\n")
for (bb in c(-0.5, 0, 0.5, 1, 2)) {
  cat(sprintf("  %+.1f                          %+.4f\n", bb, locfBias(bb)))
}
cat("  => 偏倚 = b x (T - d)：斜率越陡、退出越早，偏倚越大。\n")
cat("     斜率 > 0（改善）时 LOCF 低估，斜率 < 0（恶化）时高估。\n")
cat("     对治疗对比而言，若两组斜率相同，偏倚相消；\n")
cat("     若治疗组改善更快，LOCF 把治疗效应压小——所以它偏保守。\n\n")

# ------------------------------------------------------------
# 7. 单一填补与多重填补：方差估计
# ------------------------------------------------------------
cat("== 7. 单一填补与多重填补 ==\n")

# 单一填补：用回归预测值填补，忽略填补的不确定性
set.seed(1105)
n <- 200; B <- 4000
se_single <- se_multi <- numeric(B)
for (i in seq_len(B)) {
  y <- rnorm(n)
  miss <- sample(n, 40)
  yobs <- y; yobs[miss] <- NA
  # 单一填补：用观测均值
  y1 <- yobs; y1[miss] <- mean(yobs, na.rm = TRUE)
  se_single[i] <- sd(y1) / sqrt(n)
  # 多重填补（简化版）：每次从观测值的正态近似抽一个填补值
  ests <- numeric(20); vs <- numeric(20)
  for (m in 1:20) {
    ym <- yobs; ym[miss] <- rnorm(length(miss), mean(yobs, na.rm = TRUE), sd(yobs, na.rm = TRUE))
    ests[m] <- mean(ym); vs[m] <- var(ym) / n
  }
  se_multi[i] <- sqrt(mean(vs) + (1 + 1/20) * var(ests))
}
nMiss <- 40
cat(sprintf("  若数据完整，标准误            = %.4f\n", 1 / sqrt(n)))
cat(sprintf("  有 %d/%d 缺失时，正确标准误    = %.4f\n", nMiss, n,
            sqrt(1 / n + nMiss / n^2)))
cat(sprintf("  单一填补的平均标准误          = %.4f\n", mean(se_single)))
cat(sprintf("  多重填补的平均标准误          = %.4f\n", mean(se_multi)))
cat("  => 正确的标准误不是完整数据的 0.0707，而是 0.0775——\n")
cat("     缺失本身就必须让区间变宽（40 个未知值的均值另有方差）。\n")
cat("     单一填补给出 0.0631，比完整数据还小：它把未知当已知。\n")
cat("     多重填补给出 0.0776，与 0.0775 吻合——\n")
cat("     这正是 Rubin 规则里 W + (1 + 1/m)B 的作用。\n")
cat("     注意：11.A 的附录说明，单一填补并不必然导致方差错——\n")
cat("     取决于填补之后做什么分析。\n\n")

# ------------------------------------------------------------
# 8. 11.A 附录：E[sigma^2 hat] = sigma^2
# ------------------------------------------------------------
cat("== 8. 11.A：单一填补后 sigma^2 hat 仍无偏 ==\n")

m1 <- 40; m2 <- 60; nn <- m1 + m2; v1 <- 4; v2 <- 1   # v = 方差
lhs <- ((m1 - 1) * v1 + (m2 - 1) * v2 +
          (m1 * m2 / nn) * (v1 / m1 + v2 / m2)) / (nn - 1)
sig2 <- (m1 / nn) * v1 + (m2 / nn) * v2
cat(sprintf("  取 m1 = %d, m2 = %d, sigma1^2 = %.1f, sigma2^2 = %.1f\n", m1, m2, v1, v2))
cat(sprintf("  式 (11.A.7) 的数值 = %.4f\n", lhs))
cat(sprintf("  sigma^2 = theta*sigma1^2 + (1-theta)*sigma2^2 = %.4f\n", sig2))
cat(sprintf("  差 = %.2e（应为 0）\n", lhs - sig2))
cat(sprintf("  V = sigma^2/n = %.4f\n\n", sig2 / nn))

set.seed(1106)
B <- 20000; est <- numeric(B)
for (i in seq_len(B)) {
  S <- c(rnorm(m1, 0, sqrt(v1)), rnorm(m2, 0, sqrt(v2)))
  est[i] <- sum((S - mean(S))^2) / (nn - 1)
}
cat(sprintf("  模拟 B = %d：E[sigma^2 hat] = %.4f，解析 = %.4f\n",
            B, mean(est), sig2))
cat("  => 式 (11.A.7) 与模拟都给出 sigma^2。\n")
cat("     代数验证：把 (n-1) 乘过去，sigma1^2 的系数是\n")
cat("       (m1 - 1) + m2/n = m1 - m1/n（因为 m1 + m2 = n），两边相等。\n")
cat("     Senn 的评语：这个证明「没有必要」，因为混合本身就定义了一个\n")
cat("     新的随机变量 S，关于均值与平方和的标准定理对 S 照样适用。\n\n")

# ------------------------------------------------------------
# 9. Gould 的秩方法
# ------------------------------------------------------------
cat("== 9. Gould 的秩方法 ==\n")

gouldRank <- function(withdraw_time, final_score) {
  # 退出者按存活时间定秩（越早越低），完成者获得更高的秩
  nW <- length(withdraw_time); nC <- length(final_score)
  rW <- rank(withdraw_time, ties.method = "average")
  rC <- nW + rank(final_score, ties.method = "average")
  list(withdraw = rW, complete = rC)
}

set.seed(1107)
wt <- c(1, 2, 2, 3, 4)
fs <- c(3, 5, 7, 8, 9)
r <- gouldRank(wt, fs)
cat("  退出时间：", wt, " -> 秩", r$withdraw, "\n")
cat("  完成者结局：", fs, " -> 秩", r$complete, "\n")
cat("  => 第一个退出的患者得到最低秩；结局最好的完成者得到最高秩。\n")
cat("     完成者的秩总高于任何退出者——这是该方法的核心约定：\n")
cat("     「完成」本身就被当作优于「退出」。\n")
cat("     弱点：这个约定是任意的，且对退出时间与结局的相对权重没有依据。\n\n")

# ------------------------------------------------------------
# 10. 发表偏倚：按质量投稿 vs 按录用概率投稿
# ------------------------------------------------------------
cat("== 10. 发表偏倚：两条录用曲线，两种投稿规则 ==\n")

# 录用概率随质量的 logistic 曲线；阳性曲线左移 9 个质量单位。
# 参数按图 11.1/11.2 反推：阳性曲线在 q = 50 处过 50%，阴性在 q = 50 处约 27%，
# 两条分别在 q = 37 与 q = 46 处过 20%。
GAP <- 9; SCALE <- 9.4
pAccept <- function(q, positive) plogis((q - ifelse(positive, 50, 50 + GAP)) / SCALE)

cat("  质量 q    阴性录用率   阳性录用率\n")
for (q in c(20, 40, 50, 60, 80, 100)) {
  cat(sprintf("  %3d        %.3f        %.3f\n", q, pAccept(q, FALSE), pAccept(q, TRUE)))
}

# 规则 A：按质量投稿（图 11.1）——同一质量，录用率不同
qA <- 50
cat(sprintf("\n  规则 A（按质量投稿）：都投质量 %d 的稿子\n", qA))
cat(sprintf("    阴性录用率 = %.3f，阳性录用率 = %.3f，差 = %.3f\n",
            pAccept(qA, FALSE), pAccept(qA, TRUE), pAccept(qA, TRUE) - pAccept(qA, FALSE)))

# 规则 B：按录用概率投稿（图 11.2）——同一录用率，质量不同
target <- 0.20
qNeg <- 50 + GAP + SCALE * qlogis(target)
qPos <- 50 + SCALE * qlogis(target)
cat(sprintf("\n  规则 B（按录用概率 %.0f%% 投稿）：\n", 100 * target))
cat(sprintf("    阴性稿的质量 = %.1f，阳性稿的质量 = %.1f，差 = %.1f\n",
            qNeg, qPos, qNeg - qPos))
cat("  => 同一对曲线，两种投稿规则给出两种可观测模式：\n")
cat("     规则 A 下「录用率不同」；规则 B 下「录用率相同、质量不同」。\n")
cat("     实证研究看到的是后者，于是误以为「没有偏倚」。\n")
cat("     但 Lynch 等（2007）恰好观察到阴性论文质量更高——\n")
cat("     这正是规则 B 的签名。\n\n")

# ------------------------------------------------------------
# 11. 汇总：本章复算与书上数字的对照
# ------------------------------------------------------------
cat("== 11. 汇总：本章复算与书上数字的对照 ==\n")
cat(sprintf("  %-40s %-14s %-12s\n", "量", "书上", "本脚本"))
cat(sprintf("  %-40s %-14s %-12s\n", "表 11.1 总合计", "202", sprintf("%d", sum(tab))))
cat(sprintf("  %-40s %-14s %-12s\n", "表 11.1 MMRM 行合计", "108 / 84",
            sprintf("%d / %d", rowSums(tab)[1], rowSums(tab)[2])))
cat(sprintf("  %-40s %-14s %-12s\n", "表 11.1 四分相关", "0.85",
            sprintf("%.4f", tetrachoric(a, b, cc, d))))
cat(sprintf("  %-40s %-14s %-12s\n", "11.A 的 E[sigma^2 hat]", "sigma^2",
            sprintf("%.4f", mean(est))))
cat("\n完成。\n")
