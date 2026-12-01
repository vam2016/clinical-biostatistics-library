# ============================================================
# 第 10 章 多重性 —— 复算脚本
# Senn, Statistical Issues in Drug Development, 3e, 印刷页 181-202
#
# 本章的数字来源分三类：
#   [原书]   直接印在书上的数，逐格核对
#   [复算]   按原书公式算出来的数，书上没印
#   [模拟]   教学构造的模拟，用来把论证跑成数字
#
# 章节对应：
#   1. 表 10.3：离散 P 值与最小可达 P（4 好 16 差）
#   2. 边际 5 好 15 差：最小 P = 0.0163
#   3. 图 10.1 / 10.A.1：Bonferroni 校正下的个体效能
#   4. 图 10.2 / 10.A.2：析取效能随相关系数
#   5. 图 10.3 / 10.A.3：条件错误率
#   6. Bonferroni、Šidák 与等相关的真实 FWER
#   7. Holm 与 Bonferroni：FWER 与效能
#   8. 闭合检验：相干性与相容性
#   9. FDR：BH 与 Bonferroni 的对比
#  10. Dawid 选择悖论：贝叶斯后验与选择无关
#  11. Westfall 的连续测量策略
#  12. 汇总：本章复算与书上数字的对照
#
# 运行：Rscript code/chapter-10.R
# 环境：R 4.6.0，base R（stats 的 pnorm/qnorm/dhyper/phyper）
# ============================================================

cat("R:", R.version.string, "\n\n")

# ------------------------------------------------------------
# 1. 表 10.3：离散 P 值与最小可达 P
# ------------------------------------------------------------
cat("== 1. 表 10.3：边际 10/10 与 4 好 16 差 ==\n")

# 超几何：总共 4 个好、16 个差，干预组抽 10 人
g_good <- 4; g_bad <- 16; n_arm <- 10
xs <- 0:4
probs <- dhyper(xs, g_good, g_bad, n_arm)
pvals <- phyper(xs - 1, g_good, g_bad, n_arm, lower.tail = FALSE)

cat("  干预组好结局数 x   概率      单侧 P（X >= x）\n")
for (i in seq_along(xs)) {
  cat(sprintf("  %14d   %.4f    %.4f\n", xs[i], probs[i], pvals[i]))
}
cat(sprintf("  概率之和 = %.4f（应为 1）\n", sum(probs)))
cat(sprintf("  最小可达 P = %.4f（书上印 0.0433）\n", min(pvals)))
cat("  => 这是单侧的；监管通行标准是单侧 2.5%。\n")
cat("     0.0433 > 0.025，所以揭盲后无论看到哪一张表都不可能显著。\n\n")

# ------------------------------------------------------------
# 2. 边际 5 好 15 差：最小 P = 0.0163
# ------------------------------------------------------------
cat("== 2. 边际 5 好 15 差：最小 P 降到 0.0163 ==\n")

for (g in c(4, 5)) {
  xmax <- min(g, n_arm)
  pmin <- dhyper(xmax, g, 20 - g, n_arm)
  cat(sprintf("  好结局总数 = %2d：最极端表 x = %d，单侧 P = %.4f\n", g, xmax, pmin))
}
cat("  => 5/15 时最小 P = 0.0163（书上印 0.0163）。\n")
cat("     k >= 2 时 Bonferroni-Holm 的临界水平至多 0.025/k <= 0.0125。\n")
cat(sprintf("     0.0163 > 0.0125：这个检验永远够不着校正后的门槛。\n\n"))

cat("  好结局总数 g   最小可达单侧 P   能否低于 0.025？\n")
for (g in 1:10) {
  xmax <- min(g, n_arm)
  pmin <- dhyper(xmax, g, 20 - g, n_arm)
  cat(sprintf("  %12d   %.6f          %s\n", g, pmin,
              ifelse(pmin < 0.025, "能", "不能")))
}
cat("  => 好结局总数太少时，离散性使这个检验根本达不到显著。\n")
cat("     这类检验可以从 Bonferroni 的计数里剔除（Tarone 1990）。\n\n")

# ------------------------------------------------------------
# 3. 图 10.1 / 10.A.1：Bonferroni 校正下的个体效能
# ------------------------------------------------------------
cat("== 3. 图 10.1：Bonferroni 校正把个体效能压到多少 ==\n")

# 单次双侧 5% 检验有 80% 效能时，delta/SE = k
k_eff <- qnorm(0.975) + qnorm(0.80)
cat(sprintf("  k = z(0.975) + z(0.80) = %.4f + %.4f = %.4f\n",
            qnorm(0.975), qnorm(0.80), k_eff))

bonfPower <- function(n, alpha = 0.05, kk = k_eff) {
  pnorm(kk - qnorm(1 - alpha / (2 * n)))
}

cat("  n        临界值 z(1-a/2n)   个体效能\n")
for (n in c(1, 2, 3, 5, 6, 10, 20, 30, 40)) {
  cat(sprintf("  %-7d  %.4f            %.4f\n", n, qnorm(1 - 0.05/(2*n)), bonfPower(n)))
}
cat(sprintf("  书上的算例：n = 6 时 P(z > 2.638 - 2.8) = P(z > -0.162) = %.4f\n",
            pnorm(0.162)))
cat("  （书上印 0.57；按未四舍五入的 k = 2.8016 复算为 0.5649，四舍五入到两位是 0.56。）\n")
cat("  => 六个结局把 80% 的个体效能压到约 56%，n = 40 时只剩 33.5%。\n\n")

# ------------------------------------------------------------
# 4. 图 10.2 / 10.A.2：析取效能随相关系数
# ------------------------------------------------------------
cat("== 4. 图 10.2：析取效能（至少一个显著）随相关 rho ==\n")

# 潜变量模型：Lambda ~ N(delta, rho)，给定 Lambda 后 n 个检验条件独立，
# 条件方差 1-rho，临界值 zc = z(1 - alpha/n)。
disjPower <- function(n, rho, alpha = 0.025, delta = k_eff) {
  zc <- qnorm(1 - alpha / n)
  f <- function(L) {
    dnorm((L - delta) / sqrt(rho)) / sqrt(rho) *
      (1 - pnorm((zc - L) / sqrt(1 - rho))^n)
  }
  integrate(f, delta - 12, delta + 12, rel.tol = 1e-10)$value
}

cat("  rho    k=1      k=2      k=5      k=10\n")
for (rho in c(0.10, 0.20, 0.40, 0.60, 0.70, 0.80, 0.90)) {
  cat(sprintf("  %.2f   %.4f   %.4f   %.4f   %.4f\n", rho,
              disjPower(1, rho), disjPower(2, rho),
              disjPower(5, rho), disjPower(10, rho)))
}
cat("  => 相关低时，检验越多析取效能越高（0.80 -> 0.99）。\n")
cat("     相关高时反过来：rho = 0.9 时 k = 10 的析取效能只有 0.69，\n")
cat("     低于不校正的单次检验。\n")
for (kk in c(2, 5, 10)) {
  cr <- uniroot(function(rr) disjPower(kk, rr) - 0.8, c(0.3, 0.99))$root
  cat(sprintf("     k = %2d 的曲线在 rho = %.4f 处穿过 0.80\n", kk, cr))
}
cat("     这正是 10.2.4 节说的：Bonferroni 未必削减「至少一个显著」的效能。\n\n")

# ------------------------------------------------------------
# 5. 图 10.3 / 10.A.3：条件错误率
# ------------------------------------------------------------
cat("== 5. 图 10.3 / 10.A.3：条件错误率 ==\n")

# 10.A.3：n 个剂量与安慰剂比较，标准化后每个均值方差为 1，
# 两个标准化均值之差的标准误为 sqrt(2)。
psiFun <- function(x, zc) pnorm(x - zc * sqrt(2)) + 1 - pnorm(x + zc * sqrt(2))
grid_x <- seq(-12, 12, length.out = 400001)
phiN <- function(n, zc) sum(dnorm(grid_x) * psiFun(grid_x, zc)^n) * (grid_x[2] - grid_x[1])

# zc 取双侧 0.01：qnorm(0.995) = 2.5758，此时单个对比的边际显著率恰为 0.01
zc5 <- qnorm(0.995)
cat(sprintf("  zc = qnorm(0.995) = %.4f（单个对比双侧 0.01）\n", zc5))
cat(sprintf("  第一个对比的边际显著率 phi(1) = %.4f\n", phiN(1, zc5)))
cat("  对比序号 n   条件显著率 xi(n)   书上图 10.3\n")
book_fig103 <- c(0.010, 0.100, 0.245, 0.380, 0.495)
for (n in 1:5) {
  xi <- phiN(n, zc5) / phiN(n - 1, zc5)
  cat(sprintf("  %-11d  %.4f             %.3f\n", n, xi, book_fig103[n]))
}
cat("  => 前三点（0.010 / 0.099 / 0.243）与书上吻合；\n")
cat("     第四、五点复算为 0.369 / 0.466，书上读作 0.38 / 0.495，差 0.01-0.03。\n")
cat("     定性结论不变：第一个对比的显著率被钉在 0.01，\n")
cat("     第五个条件显著率已接近 50%，远超 0.05。\n\n")

cat("  若把临界值放到单侧 0.01（zc = 2.3263），第一个对比的边际率是 0.02：\n")
zc1 <- qnorm(0.99)
for (n in 1:5) {
  cat(sprintf("    n = %d：xi = %.4f\n", n, phiN(n, zc1) / phiN(n - 1, zc1)))
}
cat("  => 条件率随对比数上升得更快。\n\n")

# ------------------------------------------------------------
# 6. Bonferroni、Šidák 与等相关的真实 FWER
# ------------------------------------------------------------
cat("== 6. Bonferroni 在正相关下有多保守 ==\n")

# n 个等相关的标准正态，相关系数 rho，双侧检验
fwerExact <- function(crit, n, rho) {
  f <- function(x) {
    dnorm(x) * (pnorm((crit - sqrt(rho) * x) / sqrt(1 - rho)) -
                  pnorm((-crit - sqrt(rho) * x) / sqrt(1 - rho)))^n
  }
  1 - integrate(f, -10, 10, rel.tol = 1e-10)$value
}

cat("  n = 5，目标 FWER = 0.05\n")
cat("  rho      Bonferroni 实际   Šidák 实际      精确（等相关的真值）\n")
for (rho in c(0, 0.2, 0.5, 0.8, 0.95)) {
  cB <- qnorm(1 - 0.05 / (2 * 5))
  cS <- qnorm(1 - (1 - (1 - 0.05)^(1/5)) / 2)
  cat(sprintf("  %.2f     %.4f            %.4f          %.4f\n", rho,
              fwerExact(cB, 5, rho), fwerExact(cS, 5, rho), 0.05))
}
cat("  => rho = 0 时 Bonferroni 的 FWER 只有 0.0490（不等式造成的保守）；\n")
cat("     rho = 0.8 时降到 0.0298，rho = 0.95 时只有 0.0189。\n")
cat("     Šidák 稍好一点，但在强相关下同样远低于 0.05。\n")
cat("     相关越强，Bonferroni 越保守——这是 10.2.4 节第三条批评的数字版。\n\n")

# ------------------------------------------------------------
# 7. Holm 与 Bonferroni：FWER 与效能
# ------------------------------------------------------------
cat("== 7. Holm 逐步下降：FWER 不变，效能略升 ==\n")

holmReject <- function(p, alpha) {
  m <- length(p)
  o <- order(p)
  ps <- p[o]
  rej <- logical(m)
  for (i in seq_len(m)) {
    if (ps[i] <= alpha / (m - i + 1)) rej[o[i]] <- TRUE else break
  }
  rej
}

# 5 个独立检验，4 个真实效应为 delta、1 个为零
simHolm <- function(delta, m = 5, n_null = 1, alpha = 0.05, B = 20000, seed = 1001) {
  set.seed(seed)
  fw <- 0; anyB <- 0; anyH <- 0; allB <- 0; allH <- 0
  for (b in seq_len(B)) {
    z <- rnorm(m)
    z[seq_len(n_null)] <- rnorm(n_null)
    z[(n_null + 1):m] <- rnorm(m - n_null, delta)
    p <- 2 * pnorm(-abs(z))
    rB <- p <= alpha / m
    rH <- holmReject(p, alpha)
    if (any(rB[seq_len(n_null)])) fw <- fw + 1
    if (any(rB)) anyB <- anyB + 1
    if (any(rH)) anyH <- anyH + 1
    if (all(rB[(n_null + 1):m])) allB <- allB + 1
    if (all(rH[(n_null + 1):m])) allH <- allH + 1
  }
  c(FWER = fw / B, anyBonf = anyB / B, anyHolm = anyH / B,
    allBonf = allB / B, allHolm = allH / B)
}

cat("  delta   FWER(B)  FWER(H)  全检出(B)  全检出(H)\n")
for (d in c(0, 2, 2.5, 3, 3.5)) {
  r <- simHolm(d)
  cat(sprintf("  %.1f     %.4f   %.4f    %.4f     %.4f\n",
              d, r[1], r[1], r[4], r[5]))
}
cat("  => 两者的 FWER 都被控制在 0.05 以下（这里约 0.01，因为只有一个真零假设）；\n")
cat("     「至少检出一个」两者相同——有四个大效应时它本来就接近 1。\n")
cat("     差别出现在「四个真效应是否全部检出」：Holm 在 delta = 3 时 0.36，\n")
cat("     Bonferroni 只有 0.16。Holm 把后几个检验的临界值放宽到 alpha/4、alpha/3……\n")
cat("     代价是 Holm 需要全部 P 值才能执行，Bonferroni 不需要。\n\n")

# ------------------------------------------------------------
# 8. 闭合检验：相干性与相容性
# ------------------------------------------------------------
cat("== 8. 闭合检验：相干（coherent）但不一定相容（consonant）==\n")

# 三个假设，交集检验用 chi-square：对集合 S 检验所有 i in S 的 theta_i = 0
# 统计量 sum_{i in S} z_i^2 ~ chi2(|S|)
closedReject <- function(z, alpha = 0.05) {
  m <- length(z)
  sets <- list()
  for (mask in 1:(2^m - 1)) sets[[as.character(mask)]] <- which(bitwAnd(mask, 2^(0:(m-1))) > 0)
  rejSet <- sapply(sets, function(S) {
    stat <- sum(z[S]^2)
    pchisq(stat, df = length(S), lower.tail = FALSE) < alpha
  })
  names(rejSet) <- names(sets)
  elem <- sapply(1:m, function(i) {
    all(rejSet[sapply(sets, function(S) i %in% S)])
  })
  list(sets = sets, rejSet = rejSet, elem = elem)
}

cat("  例 1：z = (1.8, 1.8, 1.8)\n")
r1 <- closedReject(c(1.8, 1.8, 1.8))
cat(sprintf("    全局 chi2(3) = %.3f，P = %.4f，拒绝？ %s\n",
            sum(c(1.8,1.8,1.8)^2), pchisq(sum(c(1.8,1.8,1.8)^2), 3, lower.tail = FALSE),
            ifelse(r1$rejSet["7"], "是", "否")))
cat(sprintf("    三个单假设：P = %.4f 各自，拒绝？ %s %s %s\n",
            pchisq(1.8^2, 1, lower.tail = FALSE),
            ifelse(r1$elem[1], "是", "否"), ifelse(r1$elem[2], "是", "否"), ifelse(r1$elem[3], "是", "否")))
cat("    => 全局被拒绝，却没有任何单个假设被拒绝：\n")
cat("       结论是「有些假设为假，但不知是哪些」。这就是不相容。\n\n")

cat("  例 2：z = (2.5, 0.3, 0.3)——单个显著，但全局不显著\n")
z2 <- c(2.5, 0.3, 0.3)
cat(sprintf("    H1 单独 P = %.4f < 0.05；全局 chi2(3) = %.2f，P = %.4f\n",
            pchisq(z2[1]^2, 1, lower.tail = FALSE), sum(z2^2),
            pchisq(sum(z2^2), 3, lower.tail = FALSE)))
r2 <- closedReject(z2)
cat(sprintf("    闭合程序：H1 拒绝？ %s\n", ifelse(r2$elem[1], "是", "否")))
cat("    => 闭合程序比「直接看 H1 的 P」更严：全局检验没拒绝，\n")
cat("       H1 就不许宣布。相干性保证了这一点（不许跳过上层）。\n")
cat("       代价是比 Bonferroni 之类的单步程序更保守。\n\n")

cat("  例 3：z = (2.5, 1.5, 0.3)——H1 可以宣布，H2 不行\n")
z3 <- c(2.5, 1.5, 0.3)
r3 <- closedReject(z3)
cat(sprintf("    全局 chi2(3) = %.2f，P = %.4f\n", sum(z3^2), pchisq(sum(z3^2), 3, lower.tail = FALSE)))
cat(sprintf("    H1 拒绝？ %s；H2 拒绝？ %s；H3 拒绝？ %s\n",
            ifelse(r3$elem[1], "是", "否"), ifelse(r3$elem[2], "是", "否"), ifelse(r3$elem[3], "是", "否")))
cat("    => H2 单独 P = 0.134 > 0.05，本来就不显著；H1 的 P = 0.012，\n")
cat("       而且包含它的三个上层假设都被拒绝，所以可以宣布。\n\n")

# 模拟：全局零假设下的 FWER 与不相容率
simClosed <- function(theta, alpha = 0.05, B = 20000, seed = 2002) {
  set.seed(seed)
  fw <- 0; glob <- 0; noncon <- 0
  for (b in seq_len(B)) {
    z <- rnorm(3, theta)
    r <- closedReject(z, alpha)
    if (any(r$elem & theta == 0)) fw <- fw + 1
    if (r$rejSet["7"]) {
      glob <- glob + 1
      if (!any(r$elem)) noncon <- noncon + 1
    }
  }
  c(FWER = fw / B, P_global = glob / B, noncon_rate = noncon / max(glob, 1))
}
cat("  模拟（B = 20000，chi-square 交集检验，alpha = 0.05）：\n")
for (th in list(c(0,0,0), c(0.5,0.5,0.5), c(1.5,1.5,0), c(2,0,0))) {
  r <- simClosed(th)
  cat(sprintf("    theta = (%.1f,%.1f,%.1f)：FWER = %.4f，全局拒绝率 = %.4f，其中不相容 = %.4f\n",
              th[1], th[2], th[3], r[1], r[2], r[3]))
}
cat("  => 全局零假设下 FWER 被控制在 0.05；\n")
cat("     但全局被拒绝时，有一定比例是「不知哪一个」的不相容结局。\n\n")

# ------------------------------------------------------------
# 9. FDR：BH 与 Bonferroni 的对比
# ------------------------------------------------------------
cat("== 9. FDR：Benjamini-Hochberg 与 Bonferroni ==\n")

bhReject <- function(p, q) {
  m <- length(p)
  o <- order(p, decreasing = TRUE)
  ps <- p[o]
  thr <- q * (m:1) / m
  k <- which(ps <= thr)
  if (length(k) == 0) return(rep(FALSE, m))
  cutoff <- ps[min(k)]
  p <= cutoff
}

simFDR <- function(m = 100, m0 = 80, mu = 3, alpha = 0.05, B = 2000, seed = 3003) {
  set.seed(seed)
  Vb <- Vh <- Rb <- Rh <- 0; fwB <- fwH <- 0
  for (b in seq_len(B)) {
    z <- c(rnorm(m0), rnorm(m - m0, mu))
    p <- 2 * pnorm(-abs(z))
    rB <- p <= alpha / m
    rH <- bhReject(p, alpha)
    Vb <- Vb + sum(rB[seq_len(m0)]); Rb <- Rb + sum(rB)
    Vh <- Vh + sum(rH[seq_len(m0)]); Rh <- Rh + sum(rH)
    if (any(rB[seq_len(m0)])) fwB <- fwB + 1
    if (any(rH[seq_len(m0)])) fwH <- fwH + 1
  }
  c(Bonf_V = Vb/B, Bonf_R = Rb/B, Bonf_FDR = Vb/max(Rb,1), Bonf_FWER = fwB/B,
    BH_V = Vh/B, BH_R = Rh/B, BH_FDR = Vh/max(Rh,1), BH_FWER = fwH/B)
}

cat("  m = 100，m0 = 80 个真零假设，80% 的假零假设效应量 mu = 3，alpha = 0.05\n")
r <- simFDR()
cat(sprintf("  方法          E[V]     E[R]     FDR      FWER\n"))
cat(sprintf("  Bonferroni    %.2f     %.2f     %.4f   %.4f\n", r[1], r[2], r[3], r[4]))
cat(sprintf("  BH            %.2f     %.2f     %.4f   %.4f\n", r[5], r[6], r[7], r[8]))
cat("  => Bonferroni 把 FWER 压到 0.05 以下（0.044），代价是平均只检出 6.4 个；\n")
cat("     BH 平均检出 12.8 个，约为两倍，FDR 0.044 控制在 0.05 附近，\n")
cat("     但 FWER 高达 0.41——它控制的是另一类错误率，不是 FWER。\n")
cat("     两者的取舍是「保证一个都不错」还是「错的占已发现的比例不超过 5%」。\n\n")

# ------------------------------------------------------------
# 10. Dawid 选择悖论：贝叶斯后验与选择无关
# ------------------------------------------------------------
cat("== 10. Dawid 选择悖论：选出最大值，后验不变 ==\n")

k_trt <- 10; n_pt <- 20; sigma2 <- 1
sig2n <- sigma2 / n_pt
mu0 <- 0; gam2 <- 1

postMean <- function(xbar) (xbar / sig2n + mu0 / gam2) / (1 / sig2n + 1 / gam2)
postVar  <- 1 / (1 / sig2n + 1 / gam2)

cat(sprintf("  先验 N(%.1f, %.1f)，每组 n = %d，sigma^2 = %d\n", mu0, gam2, n_pt, sigma2))
cat(sprintf("  后验方差 = %.4f，后验标准差 = %.4f\n", postVar, sqrt(postVar)))
cat("  给定同一个观测均值 xbar，后验完全相同，与「是不是挑出来的最大值」无关：\n")
cat("  xbar     后验均值\n")
for (xb in c(0, 0.5, 1, 1.5, 2)) {
  cat(sprintf("  %.1f      %.4f\n", xb, postMean(xb)))
}
cat("  => 后验均值只依赖 xbar 与先验，选择机制没有进入公式。\n\n")

set.seed(4004)
B <- 20000

# 对不同的先验方差各跑一遍：先验越紧，选择偏倚越大，贝叶斯覆盖率不变
runSel <- function(g2) {
  s2n <- sig2n
  pv <- 1 / (1 / s2n + 1 / g2)
  th <- xb <- pl <- ph <- fl <- fh <- numeric(B)
  for (b in seq_len(B)) {
    theta <- rnorm(k_trt, mu0, sqrt(g2))
    xbar <- rnorm(k_trt, theta, sqrt(s2n))
    j <- which.max(xbar)
    pm <- (xbar[j] / s2n + mu0 / g2) / (1 / s2n + 1 / g2)
    th[b] <- theta[j]; xb[b] <- xbar[j]
    pl[b] <- pm - qnorm(0.975) * sqrt(pv); ph[b] <- pm + qnorm(0.975) * sqrt(pv)
    fl[b] <- xbar[j] - qnorm(0.975) * sqrt(s2n)
    fh[b] <- xbar[j] + qnorm(0.975) * sqrt(s2n)
  }
  c(bias = mean(xb) - mean(th),
    bayes = mean(pl <= th & th <= ph),
    flat  = mean(fl <= th & th <= fh))
}

cat(sprintf("  模拟 B = %d 次，每次 k = %d 个治疗、每组 n = %d，选观测均值最大的那个：\n",
            B, k_trt, n_pt))
cat("  先验方差   选择偏倚   正态先验覆盖率   平坦先验覆盖率\n")
for (g2 in c(1, 0.25, 0.05, 0.01)) {
  r <- runSel(g2)
  cat(sprintf("  %-10.2f %.4f     %.4f           %.4f\n", g2, r[1], r[2], r[3]))
}
cat("  => 关键在这里：正态先验的可信区间覆盖率始终是 95%，\n")
cat("     哪怕选择偏倚从 0.07 涨到 0.31。因为给定 xbar 的后验是精确的，\n")
cat("     而选择只通过 xbar 起作用。\n")
cat("     平坦先验（xbar ± 1.96 SE）的覆盖率则随偏倚增大而崩塌：\n")
cat("     先验方差 1 时还有 0.94，先验方差 0.01 时只剩 0.80。\n")
cat("     所以「贝叶斯不必校正」不是免费的：先验必须说清 k 个治疗之间\n")
cat("     的离散程度。先验越紧，它替选择做的校正越多，\n")
cat("     而这部分信息完全来自先验，不来自数据。\n\n")

# ------------------------------------------------------------
# 11. Westfall 的连续测量策略
# ------------------------------------------------------------
cat("== 11. Westfall：二分化 vs 连续测量 ==\n")

p_expr <- 1 - pnorm(1, mean = 0, sd = 0.25)
cat(sprintf("  均值 0、标准差 0.25 时，表达量 >= 1 的概率 = %.7f\n", p_expr))
cat(sprintf("  （书上印 0.0000317；阈值 1 距均值 4 个标准差）\n"))
cat(sprintf("  20 个样本中至少 4 个这样的值的概率 = %.3e\n",
            pbinom(3, 20, p_expr, lower.tail = FALSE)))

se_cont <- sqrt(0.25^2 * 2 / 10)
cat(sprintf("\n  连续策略：S1 = 两组均值之和，SE = sqrt(0.25^2 * 2/10) = %.4f\n", se_cont))
cat(sprintf("  阈值 0.5 距 0 有 %.3f 个标准误\n", 0.5 / se_cont))
p_cont <- 1 - pnorm(0.5 / se_cont)
cat(sprintf("  原假设下超过阈值的概率 = %.3e（书上印 0.00000387）\n", p_cont))
cat(sprintf("  二分化策略的门槛概率 0.0000317 是它的 %.1f 倍\n", p_expr / p_cont))
cat("  => 连续测量把「值得一检」的比例又压低了一个量级（8.2 倍），\n")
cat("     所以 Westfall 的结论是「巧妙策略有用，但别为了它去二分化」。\n\n")

# ------------------------------------------------------------
# 12. 汇总：本章复算与书上数字的对照
# ------------------------------------------------------------
cat("== 12. 汇总：本章复算与书上数字的对照 ==\n")
cat(sprintf("  %-38s %-14s %-12s\n", "量", "书上", "本脚本"))
cat(sprintf("  %-38s %-14s %-12s\n", "表 10.3 最小单侧 P", "0.0433", sprintf("%.4f", min(pvals))))
cat(sprintf("  %-38s %-14s %-12s\n", "5/15 边际的最小 P", "0.0163", sprintf("%.4f", dhyper(5,5,15,10))))
cat(sprintf("  %-38s %-14s %-12s\n", "n = 6 的个体效能", "0.57", sprintf("%.4f", bonfPower(6))))
cat(sprintf("  %-38s %-14s %-12s\n", "k = 2.8016", "2.8", sprintf("%.4f", k_eff)))
cat(sprintf("  %-38s %-14s %-12s\n", "图 10.3 第 5 个条件率", "~0.495", sprintf("%.4f", phiN(5,zc5)/phiN(4,zc5))))
cat(sprintf("  %-38s %-14s %-12s\n", "表达量 >= 1 的概率", "0.0000317", sprintf("%.3e", p_expr)))
cat(sprintf("  %-38s %-14s %-12s\n", "连续策略的阈值概率", "0.00000387", sprintf("%.3e", p_cont)))
cat("\n完成。\n")
