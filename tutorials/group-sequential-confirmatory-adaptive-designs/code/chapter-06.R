#!/usr/bin/env Rscript
# ============================================================================
# chapter-06.R —— 第 6 章《自适应成组序贯检验》复算
#
# 教学实现，不是原书代码。
#   - 原书用 rpact 演示组合检验与自适应设计；本机未安装 rpact。
#     这里用 base R + mvtnorm 手写：Fisher 乘积检验的临界值与水平条件、
#     加权 Fisher、反正态组合、条件错误函数（含圆形）、CRP 原则、
#     I 类错误最大化、双侧一致性与多阶段 Fisher。
#   - 不复制原书图；所有图的重绘数据为教学构造。
#   - 模拟部分固定随机种子。
#
# 对应原书：第 6 章（EPUB 目录章起点印刷页 193；未用 PDF 复核）。
# 运行：Rscript chapter-06.R
# ============================================================================

cat("=====================================================================\n")
cat(" chapter-06.R  第 6 章 自适应成组序贯检验  复算脚本\n")
cat(" 教学实现，不是原书代码；模拟固定种子\n")
cat("=====================================================================\n\n")

suppressMessages(library(mvtnorm))
cat("== 0. 环境 ==\n")
cat(R.version.string, "\n")
cat("mvtnorm", as.character(packageVersion("mvtnorm")),
    "；rpact 未安装：书中 rpact 输出只作转录对照\n\n")

# ---------------------------------------------------------------------------
# 工具函数
# ---------------------------------------------------------------------------
# Fisher 乘积检验的第二阶段临界值 c_alpha（式 6.3）
c_fisher <- function(alpha) exp(-qchisq(1 - alpha, 4) / 2)

# 给定 c、alpha0，解水平条件 (6.4) 得第一阶段拒绝界 alpha1
alpha1_fisher <- function(alpha, alpha0, c = c_fisher(alpha)) {
  if (alpha0 >= 1 - 1e-12) return(c)
  f <- function(a1) a1 + c * (log(alpha0) - log(a1)) - alpha
  uniroot(f, c(c * (1 + 1e-8), min(alpha0, alpha) * (1 - 1e-8)),
          tol = 1e-12)$root
}

# 等局部水平 alpha* = alpha1 = alpha2（表 6.2）
alpha_star_fisher <- function(alpha, alpha0) {
  f <- function(a) a + c_fisher(a) * (log(alpha0) - log(a)) - alpha
  uniroot(f, c(1e-10, min(alpha0, alpha) * (1 - 1e-8)), tol = 1e-12)$root
}

# 加权 Fisher：第二阶段全水平 c_{alpha;w}（式 6.6）
c_fisher_w <- function(alpha, w) {
  if (abs(w - 1) < 1e-12) return(c_fisher(alpha))
  f <- function(cc) cc + (cc^(1 / w) - cc) / (1 - 1 / w) - alpha
  uniroot(f, c(1e-12, (alpha / 2)^w), tol = 1e-12)$root
}

# 加权 Fisher：给定 c、alpha0、w，解 (6.5) 得 alpha1
alpha1_fisher_w <- function(alpha, alpha0, w, cc) {
  f <- function(a1) {
    a1 + cc^(1 / w) * (alpha0^(1 - 1 / w) - a1^(1 - 1 / w)) /
      (1 - 1 / w) - alpha
  }
  uniroot(f, c(cc * (1 + 1e-8), min(alpha0, alpha) * (1 - 1e-8)),
          tol = 1e-12)$root
}

# 加权 Fisher：解 (6.5) 得第二阶段边界 d_{alpha,alpha0,alpha1;w}
d_fisher_w <- function(alpha, alpha0, alpha1, w) {
  (((1 - 1 / w) * (alpha - alpha1)) /
     (alpha0^(1 - 1 / w) - alpha1^(1 - 1 / w)))^w
}

# 反正态组合：给定 alpha、alpha0、t1，解水平条件 (6.8) 得 alpha1
# 权重 w1 = sqrt(t1)，w2 = sqrt(1-t1)；Z1 与 Ztilde2 的相关为 w1。
alpha1_invnorm <- function(alpha, alpha0, t1 = 0.5) {
  w1 <- sqrt(t1)
  uz <- qnorm(1 - alpha); u0 <- qnorm(1 - alpha0)
  S <- matrix(c(1, w1, w1, 1), 2)
  f <- function(a1) {
    u1 <- qnorm(1 - a1)
    F1 <- pmvnorm(lower = c(-Inf, -Inf), upper = c(u1, uz), corr = S)
    F0 <- pmvnorm(lower = c(-Inf, -Inf), upper = c(u0, uz), corr = S)
    alpha0 - F1 + F0 - alpha
  }
  uniroot(f, c(1e-10, min(alpha0, alpha) * (1 - 1e-8)), tol = 1e-12)$root
}

# 反正态组合的 Pocock 型：两阶段用同一局部水平 alpha*
alpha_star_invnorm <- function(alpha, alpha0, t1 = 0.5) {
  w1 <- sqrt(t1)
  u0 <- qnorm(1 - alpha0)
  S <- matrix(c(1, w1, w1, 1), 2)
  f <- function(x) {
    u <- qnorm(1 - x)
    x + pmvnorm(lower = c(u0, u), upper = c(u, Inf), corr = S) - alpha
  }
  uniroot(f, c(1e-10, min(alpha0, alpha) * (1 - 1e-8)), tol = 1e-12)$root
}

# 圆形条件错误函数（式 6.10）
A_circular <- function(p1, alpha1) {
  u <- qnorm(1 - alpha1); x <- qnorm(1 - p1)
  out <- numeric(length(p1))
  out[p1 <= alpha1] <- 1
  mid <- p1 > alpha1 & p1 < 0.5
  out[mid] <- 1 - pnorm(sqrt(u^2 - x[mid]^2))
  out[p1 >= 0.5] <- 0
  out
}

# 解水平条件 (6.9) 得圆形条件错误函数的 alpha1
alpha1_circular <- function(alpha, alpha0) {
  f <- function(a1) {
    a1 + integrate(function(p) A_circular(p, a1), a1, alpha0,
                   rel.tol = 1e-11)$value - alpha
  }
  uniroot(f, c(1e-10, alpha0 * (1 - 1e-9)), tol = 1e-12)$root
}

# 反正态条件错误函数（式 6.11）
A_invnorm <- function(p1, alpha1, alpha0, cval, t1 = 0.5) {
  w1 <- sqrt(t1); w2 <- sqrt(1 - t1)
  out <- numeric(length(p1))
  out[p1 <= alpha1] <- 1
  mid <- p1 > alpha1 & p1 < alpha0
  out[mid] <- 1 - pnorm((qnorm(1 - cval) - w1 * qnorm(1 - p1[mid])) / w2)
  out[p1 >= alpha0] <- 0
  out
}

# Müller–Schäfer 的预计划 z 检验条件错误函数（式 6.12）
A_crp_z <- function(z1, alpha, n, n1) {
  1 - pnorm(qnorm(1 - alpha) * sqrt(n / (n - n1)) -
              z1 * sqrt(n1 / (n - n1)))
}

# 两个备选样本量下的最大条件错误函数与最大 I 类错误（6.3.4 节）
A_max2 <- function(z1, u, n, m, n1) {
  pmax(A_crp_z(z1, 1 - pnorm(u), n, n1),
       A_crp_z(z1, 1 - pnorm(u), m, n1))
}
err_max2 <- function(u, n = 100, m = 200, n1 = 50) {
  integrate(function(z) A_max2(z, u, n, m, n1) * dnorm(z),
            -10, 10, rel.tol = 1e-11)$value
}
# 圆形设计的 Err_max 闭式（式 6.15 后）
err_max_closed <- function(u) 1 - pnorm(u) + exp(-u^2 / 2) / 4
err_max_fut <- function(u, alpha0 = 0.5) {
  (1 - pnorm(u)) + exp(-u^2 / 2) / 4 -
    (1 - alpha0) * (1 - pnorm(u))
}

# ---------------------------------------------------------------------------
cat("== 1. 6.2.2 Fisher 乘积检验 ==\n")
cat(sprintf("  c_alpha：alpha=0.05 -> %.5f（书中 0.00870）；alpha=0.025 -> %.5f（0.00380）\n",
            c_fisher(0.05), c_fisher(0.025)))
cat(sprintf("  例 alpha=0.05, alpha0=0.50：alpha1=%.5f（书中 0.0233）\n",
            alpha1_fisher(0.05, 0.50)))
cat(sprintf("  例 alpha=0.025, alpha0=0.70：alpha1=%.5f（书中 0.0080）\n",
            alpha1_fisher(0.025, 0.70)))
cat(sprintf("  p1=0.015, p2=0.02：乘积 %.6f < c=%.5f -> 拒绝；alpha1<p1<alpha0 成立\n\n",
            0.015 * 0.02, c_fisher(0.025)))

cat("  表 6.1 抽查（alpha1）：\n")
cat("    alpha0   alpha=0.05   alpha=0.025   alpha=0.01\n")
for (a0 in c(0.10, 0.30, 0.50, 0.70, 1.00)) {
  cat(sprintf("    %.2f     %.4f       %.4f        %.4f\n", a0,
              alpha1_fisher(0.05, a0), alpha1_fisher(0.025, a0),
              alpha1_fisher(0.01, a0)))
}
cat("  书表 0.50 行：0.0233 / 0.0102 / 0.0035；1.00 行：0.0087 / 0.0038 / 0.0013。\n")

cat("\n  表 6.2 等局部水平 alpha*（Fisher）：\n")
cat("    alpha0   alpha=0.05   alpha=0.025\n")
for (a0 in c(0.30, 0.50, 0.70, 1.00)) {
  cat(sprintf("    %.2f     %.4f       %.4f\n", a0,
              alpha_star_fisher(0.05, a0), alpha_star_fisher(0.025, a0)))
}
cat("  书表 0.50 行 0.0349 / 0.0169；0.70 行 0.0336 / 0.0163；1.00 行 0.0323 / 0.0158。\n")
cat(sprintf("  例 alpha=0.025, alpha0=0.70：alpha*=%.5f，c=%.5f（书中 0.0163 / 0.00231）\n",
            alpha_star_fisher(0.025, 0.70), c_fisher(alpha_star_fisher(0.025, 0.70))))
cat(sprintf("  同一例 p1=0.015 < alpha* -> 第一阶段即拒绝（书中如此）。\n\n"))

cat("  表 6.3 加权 Fisher 的第二阶段全水平边界 c_{alpha;w}：\n")
cat("    w     alpha=0.05   alpha=0.025   alpha=0.01\n")
for (w in c(0.5, 0.8, 1.0, 1.2, 1.5)) {
  cat(sprintf("    %.1f   %.6f     %.6f     %.6f\n", w,
              c_fisher_w(0.05, w), c_fisher_w(0.025, w), c_fisher_w(0.01, w)))
}
cw15 <- c_fisher_w(0.025, 1.5)
cat(sprintf("  w=1.5, alpha=0.025, alpha0=0.70：alpha1=%.5f（书中 0.00622）\n",
            alpha1_fisher_w(0.025, 0.70, 1.5, cw15)))
cat(sprintf("  d_{0.025,0.7,0.01;1.5}=%.6f（书中 0.00064）\n\n",
            d_fisher_w(0.025, 0.70, 0.01, 1.5)))

# ---------------------------------------------------------------------------
cat("== 2. 6.2.4 反正态组合检验 ==\n")
cat(sprintf("  alpha=0.05, alpha0=0.50, t1=0.5：alpha1=%.5f（书中 0.00443）\n",
            alpha1_invnorm(0.05, 0.50)))
astar <- alpha_star_invnorm(0.05, 0.50)
cat(sprintf("  Pocock 型：alpha*=%.4f（书中 0.0307），u=%.3f（书中 1.871）\n",
            astar, qnorm(1 - astar)))
cat("  说明：alpha0=1 时 alpha1=0；无内在早期拒绝界，需数值解。\n\n")

# 不同 t1 下 alpha1 的变化（alpha=0.025, alpha0=0.7）
cat("  alpha=0.025, alpha0=0.70 时 alpha1 对信息分数 t1 的敏感性：\n")
for (t1 in c(0.25, 0.30, 0.50, 0.75)) {
  cat(sprintf("    t1=%.2f：alpha1=%.5f\n", t1, alpha1_invnorm(0.025, 0.70, t1)))
}
cat("\n")

# ---------------------------------------------------------------------------
cat("== 3. 6.2.5 成组序贯设计中的样本量调整（rpact 数值例）==\n")
# 设计：两阶段 OF，t1=0.30，单侧 alpha=0.025，power=0.80，
# delta=1.25，sigma=5，每组样本量；Z 的信息量为 n_total/(2 sigma^2)。
alpha <- 0.025; t1 <- 0.30
zsum <- qnorm(1 - alpha) + qnorm(0.8)
nfix_group <- 2 * 5^2 * zsum^2 / 1.25^2
cat(sprintf("  固定设计每组 n_f=%.1f（总 N=%.1f）；书中取总最大 N=504（OF 膨胀）\n",
            nfix_group, 2 * nfix_group))
cat("  书中第一阶段总样本量 152（t1=0.30 的 504），第二阶段计划总 352。\n")

# 期中数据：治疗组 78 例，均值 1.7，sd 6；对照组 74 例，均值 0.3，sd 5
n1t <- 78; n2t <- 74; m1 <- 1.7; m2 <- 0.3; s1 <- 6; s2 <- 5
sp <- sqrt(((n1t - 1) * s1^2 + (n2t - 1) * s2^2) / (n1t + n2t - 2))
tst <- (m1 - m2) / (sp * sqrt(1 / n1t + 1 / n2t))
p1 <- 1 - pt(tst, n1t + n2t - 2)
cat(sprintf("  期中合并 sd=%.4f，t=%.4f，单侧 p1=%.4f（书中 0.0606）\n",
            sp, tst, p1))

# 组合：p2=0.0869（书中），权重固定为 sqrt(0.3), sqrt(0.7)
p2 <- 0.0869
Z1 <- qnorm(1 - p1); Z2 <- qnorm(1 - p2)
Zc <- sqrt(0.3) * Z1 + sqrt(0.7) * Z2
cat(sprintf("  p2=%.4f：Z1=%.4f, Z2=%.4f, 组合 Z=%.4f, 组合 p=%.4f\n",
            p2, Z1, Z2, Zc, 1 - pnorm(Zc)))

# 最终临界值：Lan–DeMets OF 消耗（单侧 alpha）
# alpha*(t) = 2 - 2 Phi(z_{alpha/2}/sqrt(t))，z_{alpha/2} 取双侧 0.05 的分位
spend <- function(t) 2 - 2 * pnorm(qnorm(1 - alpha / 2) / sqrt(t))
c1 <- qnorm(1 - spend(t1))
f <- function(c2) {
  pmvnorm(lower = c(-Inf, -Inf), upper = c(c1, c2),
          corr = matrix(c(1, sqrt(t1), sqrt(t1), 1), 2)) - (1 - alpha)
}
c2 <- uniroot(f, c(1, 4))$root
cat(sprintf("  Lan–DeMets OF 重算：c1=%.4f（第一阶段 p 阈值 %.5f），c2=%.4f\n",
            c1, 1 - pnorm(c1), c2))
cat(sprintf("  组合 Z=%.4f %s c2=%.4f -> %s\n\n", Zc,
            ifelse(Zc >= c2, ">=", "<"), c2,
            ifelse(Zc >= c2, "拒绝 H0（与书中一致）", "不能拒绝")))

# 加权 z 相对未加权 z 的非中心参数比（功率损失）
cat("  加权 z 的功率（未加权设计功效 90%，单侧 alpha=0.05）：\n")
base <- qnorm(0.95) + qnorm(0.9)
for (r in c(0.25, 0.5, 1, 2, 3, 4, 9)) {
  mult <- (1 / sqrt(2) + sqrt(r) / sqrt(2)) / sqrt(1 + r)
  pw <- pnorm(mult * base - qnorm(0.95))
  cat(sprintf("    n2/n1=%.2f：非中心参数比 %.4f，power %.4f（损失 %.2f%%）\n",
              r, mult, pw, (0.9 - pw) * 100))
}
cat("  在 [1/4, 4] 内损失约 2.9%，与书中『小于 3%』一致；比值越大损失增长。\n\n")

# ---------------------------------------------------------------------------
cat("== 4. 6.3 条件错误函数 ==\n")
cat("  表 6.4 圆形条件错误函数的 alpha1 抽查：\n")
cat("    alpha0   alpha=0.05   alpha=0.025\n")
for (a0 in c(0.10, 0.30, 0.50)) {
  cat(sprintf("    %.2f     %.5f      %.5f\n", a0,
              alpha1_circular(0.05, a0), alpha1_circular(0.025, a0)))
}
cat("  书表 0.10 行 0.03812/0.01641；0.30 行 0.02911/0.01316；0.50 行 0.02551/0.01170。\n")

cat("\n  图 6.7 的等局部水平（alpha=0.05, alpha0=0.50）：\n")
cat(sprintf("    Fisher：alpha*=%.4f（书中 0.0349）\n", alpha_star_fisher(0.05, 0.50)))
cat(sprintf("    反正态：alpha*=%.4f（书中 0.0307）\n", alpha_star_invnorm(0.05, 0.50)))
cat(sprintf("    圆形  ：alpha*=%.4f（书中 0.0255）\n", alpha1_circular(0.05, 0.50)))
cat("  三种条件错误函数在 p1 接近 0 时的形状不同；Fisher 与圆形更『重尾』。\n\n")

# ---------------------------------------------------------------------------
cat("== 5. 6.3.3–6.3.4 CRP 与 I 类错误最大化 ==\n")
u0 <- 2
cat(sprintf("  两备选样本量 n=100, m=200, n1=50, 原临界 u=2：\n"))
cat(sprintf("    Err_max(u=2)=%.5f；解 Err_max(u)=0.025 得 u=%.5f（书中 2.0537）\n",
            err_max2(2), uniroot(function(u) err_max2(u) - 0.025,
                                 c(1.5, 2.5), tol = 1e-10)$root))
cat(sprintf("  闭式检查：Err_max(1.96)=%.4f（书中 0.062）；Err_max(1.96; alpha0=0.5)=%.4f（书中 0.049）\n\n",
            err_max_closed(1.96), err_max_fut(1.96, 0.50)))

cat("  Müller–Schäfer 预计划 z 检验（n=100, n1=50）的条件错误函数：\n")
for (z in c(-1, 0, 1, 1.5, 1.96, 2.5)) {
  cat(sprintf("    z1=%5.2f：A(z1)=%.4f\n", z, A_crp_z(z, 0.025, 100, 50)))
}
cat("  z1 越大，允许的第二阶段错误率越高；z1>=u 时 A=1（可在期中拒绝）。\n\n")

# ---------------------------------------------------------------------------
cat("== 6. 6.4 双侧自适应检验 ==\n")
c2 <- c_fisher(0.25 / 2)
a1 <- uniroot(function(x) {
  2 * (x + integrate(function(p) c2 / p, x, 1 - x, rel.tol = 1e-10)$value) - 0.25
}, c(0.03, 0.10))$root
cat(sprintf("  双侧 alpha=0.25 的 Fisher：c_{alpha/2}=%.4f（书中 0.0271）\n", c2))
cat(sprintf("  由 (6.20) 解得 alpha1=%.4f（书中 0.035）\n", a1))
cat(sprintf("  一致性阈值 0.5 - sqrt(0.25 - c)=%.5f（书中 0.0278）；alpha1 超过阈值 -> 拒绝域不相交\n\n",
            0.5 - sqrt(0.25 - c2)))

# ---------------------------------------------------------------------------
cat("== 7. 6.5 多阶段情形 ==\n")
cat(sprintf("  递归组合：p1=0.08, c=%.6f -> 第二阶段阈值 c/p1=%.5f（书中 0.0475）\n",
            c_fisher(0.025), c_fisher(0.025) / 0.08))

# 两阶段等局部水平设计的分解（alpha=0.025, alpha0=1）
astar2 <- alpha_star_fisher(0.025, 1)
P1 <- astar2
P2 <- c_fisher(astar2) * (-log(astar2))
cat(sprintf("  两阶段 Fisher 等局部水平 alpha*=%.4f：P1=%.5f, P2=%.5f, 合计 %.5f\n",
            astar2, P1, P2, P1 + P2))
cat("  书表 6.2 的 alpha=1.00 行对应 0.0158；合计回到 0.025。\n\n")

# 三阶段 Fisher 等局部水平：用 (6.23) 的精确递推（各阶 p 值独立均匀）
ck <- function(a, k) exp(-qchisq(1 - a, 2 * k) / 2)
fisher_K3 <- function(a) {
  c1 <- ck(a, 1); c2 <- ck(a, 2); c3 <- ck(a, 3)
  P1 <- c1
  P2 <- c2 * (-log(c1))
  P3 <- c3 * (-0.5 * log(c1)^2 + log(c2) * log(c1))
  c(P1 = P1, P2 = P2, P3 = P3, total = P1 + P2 + P3)
}
a3 <- uniroot(function(a) fisher_K3(a)["total"] - 0.025,
              c(0.001, 0.020), tol = 1e-10)$root
P3 <- fisher_K3(a3)
cat(sprintf("  三阶段 Fisher 等局部水平：alpha*=%.5f\n", a3))
cat(sprintf("    P1=%.5f, P2=%.5f, P3=%.5f, 合计 %.5f\n",
            P3[1], P3[2], P3[3], P3[4]))
cat("  该精确解只依赖 (6.23) 的嵌套积分；前两阶段与书表 6.2 的排序一致（局部水平随阶段增多而下降）。\n\n")

cat("== 8. 书中 rpact 输出（转录，未在本机运行）==\n")
cat("  getDesignFisher(method='equalAlpha'/'fullAlpha', informationRates=...)：\n")
cat("    alpha=0.025, alpha0=0.50 的临界值；加权情形 w=sqrt((1-t1)/t1)。\n")
cat("  getDesignInverseNormal()：与 getDesignGroupSequential() 参数相同，\n")
cat("    权重固定为 w1=sqrt(t1), w2=sqrt(1-t1)。\n")
cat("  样本量调整例：OF 设计 t1=0.30，N_max=504，n1=152；\n")
cat("    期中 p1=0.0606，第二阶段缩至 300，p2=0.0869，组合检验拒绝。\n")
cat("  本脚本用 base R + mvtnorm 重算：p1=0.0606，组合 Z=1.987，\n")
cat("    最终临界值（Lan–DeMets OF 重算）1.960，结论一致。\n")
cat("  注意：书中 rpact 输出以图片呈现，本机无法逐行核对；以上为公式重算。\n\n")

cat("完成。\n")
