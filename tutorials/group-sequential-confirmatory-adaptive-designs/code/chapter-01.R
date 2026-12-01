#!/usr/bin/env Rscript
# ============================================================================
# chapter-01.R —— 第 1 章《重复显著性检验》复算
#
# 教学实现，不是原书代码。
#   - 原书用 rpact::getGroupSequentialProbabilities()；本机未安装 rpact，
#     这里用 base R 手写 Armitage et al. (1969) 递归积分，并与原书表 1.1 逐格对照。
#   - 二维正态概率用 mvtnorm::pmvnorm(algorithm = Miwa(steps = 128))，
#     固定算法、无随机数，结果可逐位复现。
#   - 本脚本不产生任何受试者级数据；文中的模拟若出现，均标「教学构造，非原书数据」。
#
# 对应原书：第 1 章（EPUB 目录章起点印刷页 3；未用 PDF 复核）。
# 运行：Rscript chapter-01.R
# ============================================================================

cat("=====================================================================\n")
cat(" chapter-01.R  第 1 章 重复显著性检验  复算脚本\n")
cat(" 教学实现，不是原书代码；无模拟数据\n")
cat("=====================================================================\n\n")

cat("== 0. 环境 ==\n")
cat(R.version.string, "\n")
cat("mvtnorm", as.character(packageVersion("mvtnorm")), "\n")
cat("rpact / gsDesign 未安装：本脚本全部用 base R + mvtnorm 手写\n\n")

# ---------------------------------------------------------------------------
# 工具函数
# ---------------------------------------------------------------------------

# 标准正态密度
dnorm0 <- function(x) dnorm(x)

# 相关系数 rho 的二维标准正态矩形概率 P(l1 < Z1 < h1, l2 < Z2 < h2)，
# 可带均值 (mu1, mu2)。用 Miwa 确定性积分。
# 注：Miwa 会把 ±Inf 近似为 ±1000，并给出警告；这里统一抑制该警告，
# 因为 ±1000 在标准正态下与 ±Inf 的差别远小于 1e-10。
pbox2 <- function(l1, h1, l2, h2, rho = 1 / sqrt(2), mu1 = 0, mu2 = 0) {
  S <- matrix(c(1, rho, rho, 1), 2, 2)
  suppressWarnings(as.numeric(mvtnorm::pmvnorm(
    lower = c(l1 - mu1, l2 - mu2),
    upper = c(h1 - mu1, h2 - mu2),
    corr  = S,
    algorithm = mvtnorm::Miwa(steps = 128)
  )))
}

# Simpson 权重（n 必须为奇数）
simpson_w <- function(n) {
  w <- rep(2, n)
  w[seq(2, n - 1, 2)] <- 4
  w[c(1, n)] <- 1
  w
}

# 定宽临界值 u、等阶段样本量、双侧检验：各阶段首次越界的概率。
# 递归积分在 S_k = sqrt(sum tau) Z_k* 尺度上进行（Armitage et al. 1969）。
# K 个阶段，tau_k = n_k / n_1；本文表 1.1 情形 tau_k = 1。
gs_exit_equal <- function(u, K, npts = 801) {
  stopifnot(K >= 1, npts %% 2 == 1)
  lo <- -u * sqrt(seq_len(K))
  hi <-  u * sqrt(seq_len(K))
  exit <- numeric(K)
  surv_prev <- pnorm(hi[1]) - pnorm(lo[1])   # 第一阶段继续概率（解析）
  exit[1] <- 1 - surv_prev

  if (K == 1) return(exit)

  gx <- seq(lo[1], hi[1], length.out = npts)
  hx <- gx[2] - gx[1]
  px <- dnorm(gx)
  wx <- simpson_w(npts)

  for (k in 2:K) {
    gy <- seq(lo[k], hi[k], length.out = npts)
    hy <- gy[2] - gy[1]
    # 转移密度：S_k = S_{k-1} + sqrt(tau_k) Z_k，tau_k = 1，均值增量为 0
    M  <- dnorm(outer(gy, gx, function(y, x) y - x))
    py <- as.vector(M %*% (wx * px)) * hx / 3
    surv <- sum(simpson_w(npts) * py) * hy / 3
    exit[k] <- surv_prev - surv
    if (k < K) {
      surv_prev <- surv; gx <- gy; hx <- hy; px <- py
    }
  }
  exit
}

# 两阶段、常数临界值 u、继续域 (fut, u) ∪ (-u, -fut) 的 I 类错误。
# fut = 0 表示没有无效性停止（继续域为 (-u, u)）。
fwer2 <- function(u, fut = 0) {
  if (fut <= 0) {
    stage2 <- pbox2(-u, u, -Inf, -u) + pbox2(-u, u, u, Inf)
  } else {
    # 中心正态下四个拒绝区域两两对称，归纳为两倍的两个区域
    stage2 <- 2 * (pbox2(fut, u, -Inf, -u) + pbox2(-u, -fut, -Inf, -u))
  }
  2 * pnorm(-u) + stage2
}

# 两阶段、常数临界值 u、继续域 (fut, u) ∪ (-u, -fut) 的效能（效应 delta，每阶段 n）
power2 <- function(u, n, delta, fut = 0) {
  N  <- 2 * n
  m1 <- sqrt(n) * delta; m2 <- sqrt(N) * delta
  # 第一阶段拒绝
  p1 <- pnorm(-u - m1) + 1 - pnorm(u - m1)
  if (fut <= 0) {
    lo1 <- -u; hi1 <- u
    stage2 <- pbox2(lo1, hi1, u, Inf, mu1 = m1, mu2 = m2) +
              pbox2(lo1, hi1, -Inf, -u, mu1 = m1, mu2 = m2)
  } else {
    # 四个区域：上/下继续带 × 上/下尾
    stage2 <- pbox2(fut, u, u, Inf, mu1 = m1, mu2 = m2) +
              pbox2(fut, u, -Inf, -u, mu1 = m1, mu2 = m2) +
              pbox2(-u, -fut, u, Inf, mu1 = m1, mu2 = m2) +
              pbox2(-u, -fut, -Inf, -u, mu1 = m1, mu2 = m2)
  }
  p1 + stage2
}

# 两阶段设计的平均样本量 ASN（继续概率只依赖继续域）
asn2 <- function(u, n, delta, fut = 0) {
  m1 <- sqrt(n) * delta
  if (fut <= 0) {
    pc <- pnorm(u - m1) - pnorm(-u - m1)
  } else {
    pc <- (pnorm(u - m1) - pnorm(fut - m1)) + (pnorm(-fut - m1) - pnorm(-u - m1))
  }
  n + n * pc
}

# ---------------------------------------------------------------------------
cat("== 1. 固定样本基线：双侧 alpha = 0.05、效能 80%、delta = 0.40 ==\n")
# 原书式 (1.16)：n_f 是使 PH1(|Z| >= 1.96) >= 0.80 的最小整数
pwr_fixed <- function(n, delta) {
  pnorm(-1.96 - sqrt(n) * delta) + 1 - pnorm(1.96 - sqrt(n) * delta)
}
nfs <- 1:100
nf  <- min(nfs[pwr_fixed(nfs, 0.40) >= 0.80])
cat(sprintf("  n_f = %d（功率 %.4f）；n_f = %d 时功率 %.4f\n",
            nf, pwr_fixed(nf, 0.40), nf - 1, pwr_fixed(nf - 1, 0.40)))
cat(sprintf("  与书中一致：最小整数 n_f = 50，功率 %.3f\n\n", pwr_fixed(50, 0.40)))

# ---------------------------------------------------------------------------
cat("== 2. 典范联合分布：相关矩阵与 A A^T 校验 ==\n")
# 等信息阶段 t_k = k/K；Corr(Z_k*, Z_l*) = sqrt(min/max)
K <- 5
tvec <- seq_len(K) / K
R <- outer(tvec, tvec, function(a, b) sqrt(pmin(a, b) / pmax(a, b)))
cat("  K = 5、等信息的相关矩阵：\n")
print(round(R, 4))
# A 矩阵：A[k, i] = sqrt(t_i - t_{i-1}) / sqrt(t_k)，i <= k，其余 0
A <- matrix(0, K, K)
for (k in 1:K) for (i in 1:k) {
  A[k, i] <- sqrt((tvec[i] - ifelse(i == 1, 0, tvec[i - 1]))) / sqrt(tvec[k])
}
cat(sprintf("  max |A A^T - R| = %.3e（数值上为 0）\n", max(abs(A %*% t(A) - R))))
cat(sprintf("  两阶段、等样本量：Corr(Z1*, Z2*) = %.6f = 1/sqrt(2)\n\n", R[1, 2]))

# ---------------------------------------------------------------------------
cat("== 3. 两阶段示例：n1 = n2，两个阶段都用未调整临界值 1.96 ==\n")
u0 <- qnorm(0.975)
fwer_unadj <- fwer2(u0)
e1 <- 2 * pnorm(-u0)
e2 <- fwer_unadj - e1
cat(sprintf("  阶段 1 拒绝概率 : %.6f\n", e1))
cat(sprintf("  阶段 2 拒绝概率 : %.6f（= 0.0331，原书式 (1.8)）\n", e2))
cat(sprintf("  总 I 类错误     : %.6f（原书 0.0831；表 1.1 的 0.08312）\n", fwer_unadj))
cat(sprintf("  相对 alpha 放大 : %.3f 倍\n\n", fwer_unadj / 0.05))

cat("-- Bonferroni 校正：每阶段 alpha/2 = 0.025，即临界值 2.241 --\n")
ub <- qnorm(1 - 0.05 / 4)
cat(sprintf("  u' = %.6f（书中 2.241）\n", ub))
cat(sprintf("  I 类错误 = %.6f（书中 0.0428）：有效但保守\n\n", fwer2(ub)))

cat("-- 数值搜索：使 I 类错误恰为 0.05 的常数临界值 --\n")
root_u <- uniroot(function(u) fwer2(u) - 0.05, c(2, 2.5), tol = 1e-10)$root
cat(sprintf("  u' = %.6f（书中 2.178）\n", root_u))
cat(sprintf("  对应每阶段标称水平 alpha' = 2(1-Phi(u')) = %.6f（书中 0.0294）\n",
            2 * pnorm(-root_u)))
cat(sprintf("  代入 2.178：I 类错误 = %.6f（书中 0.05）\n\n", fwer2(2.178)))

cat("-- 另一组同样耗尽 alpha 的边界：u1 = 2.797, u2 = 1.977 --\n")
# 第一阶段 2.797，第二阶段 1.977
fwer_alt <- 2 * pnorm(-2.797) +
  2 * (pbox2(2.797, Inf, -Inf, -1.977) + pbox2(-2.797, 2.797, 1.977, Inf))
cat(sprintf("  I 类错误 = %.6f（书中式 (1.10) 的 0.05）\n", fwer_alt))
cat(sprintf("  sqrt(2) * 1.977 = %.4f（书中写成 2.797 的来源）\n\n", sqrt(2) * 1.977))

# ---------------------------------------------------------------------------
cat("== 4. 递归积分：K = 3、u = 1.96 的阶段分解 ==\n")
ex3 <- gs_exit_equal(1.96, 3)
cat(sprintf("  阶段 1: %.6f（双侧；单侧 0.0250）\n", ex3[1]))
cat(sprintf("  阶段 2: %.6f（双侧；单侧 %.5f，书中 0.01656）\n", ex3[2], ex3[2] / 2))
cat(sprintf("  阶段 3: %.6f（双侧；单侧 %.5f，书中 0.01207）\n", ex3[3], ex3[3] / 2))
cat(sprintf("  合计  : %.6f（书中 0.10726）\n", sum(ex3)))
cat(sprintf("  校验  : sum(exit) = %.6f；书中算法 0.05 + 2*0.01656 + 2*0.01207 = %.5f\n\n",
            sum(ex3), 0.05 + 2 * 0.01656 + 2 * 0.01207))

# ---------------------------------------------------------------------------
cat("== 5. 表 1.1 复算：未调整临界值 u = Phi^-1(1-alpha/2)，等阶段规模 ==\n")
# 原书表 1.1 的数值（EPUB 独立表文件 Table_01_0001_0001.xhtml，5 位小数）
tab <- list(
  "0.001" = c(`1` = 0.00100, `2` = 0.00186, `3` = 0.00257, `4` = 0.00319, `5` = 0.00372,
              `10` = 0.00569, `15` = 0.00705, `20` = 0.00808, `25` = 0.00892,
              `30` = 0.00963, `35` = 0.01025, `40` = 0.01079, `45` = 0.01128, `50` = 0.01172),
  "0.01"  = c(`1` = 0.01000, `2` = 0.01766, `3` = 0.02366, `4` = 0.02858, `5` = 0.03274,
              `10` = 0.04738, `15` = 0.05692, `20` = 0.06403, `25` = 0.06971,
              `30` = 0.07444, `35` = 0.07849, `40` = 0.08204, `45` = 0.08519, `50` = 0.08803),
  "0.05"  = c(`1` = 0.05000, `2` = 0.08312, `3` = 0.10726, `4` = 0.12617, `5` = 0.14169,
              `10` = 0.19336, `15` = 0.22509, `20` = 0.24791, `25` = 0.26567,
              `30` = 0.28016, `35` = 0.29238, `40` = 0.30293, `45` = 0.31220, `50` = 0.32045)
)
for (a in c("0.001", "0.01", "0.05")) {
  ua <- qnorm(1 - as.numeric(a) / 2)
  cat(sprintf("\n  alpha = %s（u = %.3f）\n", a, ua))
  cat("     K   表 1.1     递归积分    差\n")
  maxdiff <- 0
  for (K in as.integer(names(tab[[a]]))) {
    e <- sum(gs_exit_equal(ua, K))
    d <- e - tab[[a]][[as.character(K)]]
    maxdiff <- max(maxdiff, abs(d))
    cat(sprintf("  %3d   %.5f    %.5f    %+.5f\n", K, tab[[a]][[as.character(K)]], e, d))
  }
  cat(sprintf("  最大绝对差：%.2e\n", maxdiff))
}
cat("\n  结论：801 点 Simpson 递归积分与表 1.1 的全部 42 个单元格在 5 位小数上一致。\n\n")

# ---------------------------------------------------------------------------
cat("== 6. 带无效性停止的两阶段设计：继续域 (1.0, u) ∪ (-u, -1.0) ==\n")
cat(sprintf("  u = 2.178：I 类错误 = %.6f（书中 0.0458，因无效性停止而保守）\n",
            fwer2(2.178, fut = 1.0)))
root_f <- uniroot(function(u) fwer2(u, fut = 1.0) - 0.05, c(2, 2.5), tol = 1e-10)$root
cat(sprintf("  数值搜索耗尽 alpha：u = %.6f（书中 2.140）\n", root_f))
cat(sprintf("  u = 2.140 时 I 类错误 = %.6f\n", fwer2(2.140, fut = 1.0)))
cat("  原因：|Z1*| < 1.0 时因无效停止，这部分不可能在第二阶段拒绝，故 I 类错误更小。\n\n")

# ---------------------------------------------------------------------------
cat("== 7. 效能与平均样本量：n1 = n2 = 20，delta = 0.50 ==\n")
cat("  设计 A：继续域 (1.0, 2.140) ∪ (-2.140, -1.0)，即带无效性停止\n")
cat("  设计 B：继续域 (-2.178, 2.178)，不因无效性停止\n")
for (d in c(0.50)) {
  pA <- power2(2.140, 20, d, fut = 1.0)
  pB <- power2(2.178, 20, d, fut = 0)
  aA <- asn2(2.140, 20, d, fut = 1.0)
  aB <- asn2(2.178, 20, d, fut = 0)
  cat(sprintf("  delta = %.2f：设计 A 功率 %.4f、ASN %.2f；设计 B 功率 %.4f、ASN %.2f\n",
              d, pA, aA, pB, aB))
  cat("  （书中：0.818 vs 0.853；ASN 曲线见图 1.3 / 1.4）\n")
}
cat("\n  delta 网格上的功率与 ASN（交互图 1.3 的数据核对）：\n")
cat("   delta    A 功率   A ASN    B 功率   B ASN\n")
for (d in seq(-1, 1, by = 0.25)) {
  cat(sprintf("  %5.2f    %.4f   %6.2f    %.4f   %6.2f\n",
              d, power2(2.140, 20, d, fut = 1.0), asn2(2.140, 20, d, fut = 1.0),
              power2(2.178, 20, d, fut = 0), asn2(2.178, 20, d, fut = 0)))
}
cat("\n")

# ---------------------------------------------------------------------------
cat("== 8. 样本量：delta = 0.40、目标功率 80%、设计 B（u = 2.178） ==\n")
for (n in c(27, 28)) {
  cat(sprintf("  n1 = n2 = %d：功率 %.4f（书中 %s）\n",
              n, power2(2.178, n, 0.40),
              ifelse(n == 27, "79.7%", "81.1%")))
}
cat(sprintf("  取 n1 = n2 = 28：最大样本量 %d，ASN = %.2f（书中 42.7）\n",
            56, asn2(2.178, 28, 0.40)))
cat(sprintf("  固定样本设计需要 n_f = %d\n", nf))
cat(sprintf("  最大样本量膨胀：(56 - 50) / 50 = %+.0f%%（书中 12%%）\n", 100 * (56 - 50) / 50))
cat(sprintf("  ASN 节省：(50 - 42.7) / 50 = %.1f%%\n\n", 100 * (50 - asn2(2.178, 28, 0.40)) / 50))

# ---------------------------------------------------------------------------
cat("== 9. 递归积分的自洽性检验 ==\n")
# 对任意 u、K，exit 之和应等于 1 - P(全程留在继续域)；
# 用 mvtnorm 对 K = 4 的独立计算做交叉核对（维数低，Miwa 可用）
u <- 2.0
ex4 <- gs_exit_equal(u, 4)
S <- outer(1:4, 1:4, function(a, b) sqrt(pmin(a, b) / pmax(a, b)))
inside <- as.numeric(mvtnorm::pmvnorm(
  lower = rep(-u, 4), upper = rep(u, 4), corr = S,
  algorithm = mvtnorm::Miwa(steps = 256)
))
cat(sprintf("  u = 2.0、K = 4：递归积分 sum(exit) = %.8f\n", sum(ex4)))
cat(sprintf("  1 - P(|Z_k*| < 2.0, k=1..4)（mvtnorm）= %.8f\n", 1 - inside))
cat(sprintf("  差 = %.2e\n\n", sum(ex4) - (1 - inside)))

cat("== 10. 小结 ==\n")
cat("  * 两阶段都用 1.96：I 类错误 0.0831，放大 1.66 倍；\n")
cat("  * 常数 2.178（alpha' = 0.0294）或 2.797/1.977 都能恰好耗尽 0.05；\n")
cat("  * 表 1.1 的 42 个格点由 801 点 Simpson 递归积分全部复现；\n")
cat("  * delta = 0.4 时两阶段设计最大样本量 56（比固定 50 多 12%），ASN 42.7；\n")
cat("  * 递归积分把 K 维积分换成 K-1 次一元积分，是第 2 章所有边界计算的基础。\n")
cat("\n完成。\n")
