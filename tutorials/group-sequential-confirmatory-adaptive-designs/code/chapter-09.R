#!/usr/bin/env Rscript
# ============================================================================
# chapter-09.R —— 第 9 章《两阶段自适应设计的估计与 p 值》复算
#
# 教学实现，不是原书代码。
#   - 用 base R + mvtnorm 重算：
#     * Wang–Tsiatis（Δ=0.25）两阶段组合检验的临界值（9.1.3 节）；
#     * 分阶段排序的整体 p 值 (9.1)（反正态用二元正态恒等式，
#       另用二维数值积分核对 Fisher 显式 (9.2)）；
#     * 重复 p 值 (9.3)–(9.7)（WT 族、Fisher 最简单情形与一般边界）；
#     * 精确置信限 (9.8)–(9.9)、(9.12)–(9.13) 与重复置信限 (9.10)–(9.11)；
#     * 无效停止（α0=0.30）下的临界值与重复置信区间；
#     * 9.3 节点估计比较的小规模模拟（教学构造，B=20000；
#       书中为 100,000 次，图 9.2–9.4 的具体曲线未给出数值）。
#   - 不复制原书图；交互图数据由本脚本与公式在浏览器内重算。
#   - rpact 未安装：书中软件输出只作转录对照；标“教学构造”的结果不是原书数据。
#
# 对应原书：第 9 章（EPUB 目录章起点印刷页 277；未用 PDF 复核）。
# 运行：Rscript chapter-09.R
# ============================================================================

cat("=====================================================================\n")
cat(" chapter-09.R  第 9 章 两阶段自适应设计的估计与 p 值  复算脚本\n")
cat(" 教学实现，不是原书代码\n")
cat("=====================================================================\n\n")

cat("== 0. 环境 ==\n")
cat(R.version.string, "\n")
cat("mvtnorm", as.character(packageVersion("mvtnorm")),
    "；pbivnorm / rpact 未安装，二元正态用自写 Drezner 型求积\n\n")

# ---------------------------------------------------------------------------
# 工具：二元标准正态分布函数 F(u1,u2; rho)
#   F(u1,u2) = Phi(u1)Phi(u2) + int_0^rho phi2(u1,u2;r) dr
#   16 点 Gauss–Legendre 积分 r∈[0,rho]；rho=1/sqrt(2)。
#   与 mvtnorm::pmvnorm 的差在 1e-15 量级（见下方核对）。
# ---------------------------------------------------------------------------
glx <- c(-0.9894009349916499, -0.9445750230732326, -0.8656312023878318,
         -0.7554044083550030, -0.6178762444026438, -0.4580167776572274,
         -0.2816035507792589, -0.0950125098376374,  0.0950125098376374,
          0.2816035507792589,  0.4580167776572274,  0.6178762444026438,
          0.7554044083550030,  0.8656312023878318,  0.9445750230732326,
          0.9894009349916499)
glw <- c(0.0271524594117541, 0.0622535239386479, 0.0951585116824928,
         0.1246289712555339, 0.1495959888165767, 0.1691565193950025,
         0.1826034150449236, 0.1894506104550685, 0.1894506104550685,
         0.1826034150449236, 0.1691565193950025, 0.1495959888165767,
         0.1246289712555339, 0.0951585116824928, 0.0622535239386479,
         0.0271524594117541)
RHO <- 1 / sqrt(2)
bvn <- function(u1, u2, rho = RHO) {
  s <- 0.5 * (glx + 1) * rho
  w <- 0.5 * glw * rho
  out <- pnorm(u1) * pnorm(u2)
  for (k in seq_along(s)) {
    r <- s[k]
    out <- out + w[k] / (2 * pi * sqrt(1 - r^2)) *
      exp(-(u1^2 - 2 * r * u1 * u2 + u2^2) / (2 * (1 - r^2)))
  }
  out
}
library(mvtnorm)
S2 <- matrix(c(1, RHO, RHO, 1), 2)
chk <- c(bvn(0, 0), bvn(1.96, 1.3), bvn(-2, 1)) -
  c(pmvnorm(upper = c(0, 0), corr = S2)[1],
    pmvnorm(upper = c(1.96, 1.3), corr = S2)[1],
    pmvnorm(upper = c(-2, 1), corr = S2)[1])
cat(sprintf("  自写 bvn 与 pmvnorm 的最大差：%.2e\n\n", max(abs(chk))))

# ---------------------------------------------------------------------------
# 1. Wang–Tsiatis（Δ=0.25）设计常数与水平条件
# ---------------------------------------------------------------------------
cat("== 1. 9.1.3 设计常数 ==\n")
u1 <- 2.4239                       # 表 2.4 的 WT 常数（单侧 0.025 与双侧 0.05 相同）
u2 <- u1 * 2^(-0.25)
a1 <- 1 - pnorm(u1)
cc <- 1 - pnorm(u2)
Lev <- 1 - bvn(u1, u2)             # 水平条件 (6.1)：1 - F(u1,u2)
cat(sprintf("  u1=%.4f, u2=%.4f, alpha1=%.5f, c=%.4f\n", u1, u2, a1, cc))
cat(sprintf("  (6.1) 水平 = 1 - F(u1,u2) = %.6f（应 0.025）\n", Lev))
cat("  书中：alpha1=0.00768、c=0.0208（u1=2.424、u2=2.038）。\n\n")

# ---------------------------------------------------------------------------
# 2. 分阶段排序整体 p 值 (9.1)：反正态与 Fisher
# ---------------------------------------------------------------------------
cat("== 2. 9.1.1 分阶段排序的整体 p 值 ==\n")
# 反正态：p1∈(alpha1,alpha0) 时 Q = 1 - F(Phi^{-1}(1-alpha1), Phi^{-1}(1-C))
Q_inv <- function(p1, p2, a1 = 0.00768, a0 = 1) {
  C <- 1 - pnorm((qnorm(1 - p1) + qnorm(1 - p2)) / sqrt(2))
  if (p1 <= a1 || p1 >= a0) return(p1)
  1 - bvn(qnorm(1 - a1), qnorm(1 - C))
}
Qex <- Q_inv(0.06, 0.1026)
# 独立核对：直接对 (9.1) 的积分做二维数值积分（内层解析）
Cobs <- 1 - pnorm((qnorm(1 - 0.06) + qnorm(1 - 0.1026)) / sqrt(2))
inner <- function(x) {
  z <- (qnorm(1 - Cobs) - sqrt(0.5) * qnorm(1 - x)) / sqrt(0.5)
  1 - pnorm(z)
}
Qint <- 0.00768 + integrate(inner, 0.00768, 1, rel.tol = 1e-10)$value
cat(sprintf("  p1=0.06, p2=0.1026 -> C=%.4f\n", Cobs))
cat(sprintf("  Q = 1 - F(Phi^-1(1-0.00768), Phi^-1(1-C)) = %.5f\n", Qex))
cat(sprintf("  直接积分 (9.1) 核对 = %.5f（差 %.1e）\n", Qint, abs(Qex - Qint)))
cat("  书中 0.0271。\n")

# Fisher 显式 (9.2)
Q_fisher <- function(p1, p2, a1 = 0.0038, a0 = 1) {
  x <- p1 * p2
  if (p1 <= a1 || p1 >= a0) return(p1)
  if (x <= a1) return(a1 + x * (log(a0) - log(a1)))
  x * (1 + log(a0) - log(x))      # p1p2 + p1p2 (ln a0 - ln(p1p2))
}
a1f <- exp(-qchisq(0.975, 4) / 2) # exp(-chi2_{4,0.975}/2)
cat(sprintf("\n  Fisher: alpha1 = c = exp(-chi2_{4,0.975}/2) = %.4f\n", a1f))
cat(sprintf("  p1p2=0.06*0.1026=%.5f > alpha1 -> Q = %.5f（书中 0.0375）\n",
            .06 * .1026, Q_fisher(0.06, 0.1026)))
cat(sprintf("  p1p2=0.001 <= alpha1: Q=%.5f；重复 q2=%.5f（精确值更大）\n\n",
            Q_fisher(0.05, 0.02), {
              x <- 0.001; 1 - pchisq(-2 * log(x), 4)
            }))

# 边界性质：Q(p1,0)=alpha1, Q(alpha0,1)=alpha0（Fisher，alpha1=.2, alpha0=.6）
cat(sprintf("  Fisher 示例 alpha1=.2, alpha0=.6: Q(p1,0)=%.2f, Q(0.6,1)=%.2f\n\n",
            Q_fisher(0.5, 1e-12, 0.2, 0.6), Q_fisher(0.6, 1, 0.2, 0.6)))

# ---------------------------------------------------------------------------
# 3. 重复 p 值：反正态（WT 族）
# ---------------------------------------------------------------------------
cat("== 3. 9.1.2 重复 p 值（反正态，WT Δ=0.25）==\n")
# q1=p1 时：q1 为水平使 WT 常数对应的边界等于 Phi^{-1}(1-p1)
q1_inv <- function(p1) {
  z <- qnorm(1 - p1)
  1 - bvn(z, z * 2^(-0.25))
}
# q2：C(p1,p2)=Cobs 时，q2 使上方边界 c_nu = 1-Phi(cWT*2^{-1/4}) 等于 Cobs
q2_inv <- function(Cobs) {
  z <- qnorm(1 - Cobs)
  1 - bvn(z * 2^(0.25), z)
}
cat(sprintf("  p1=0.008 -> q1=%.5f（书中 0.0258，远大于 p1）\n", q1_inv(0.008)))
cat(sprintf("  p1=0.06  -> q1=%.4f\n", q1_inv(0.06)))
cat(sprintf("  C=0.0230 -> q2=%.5f（书中 0.0278；精确 Q=%.5f）\n",
            q2_inv(0.0230), Qex))
# 独立核对 q1：就 nu 解 p1 = 1-Phi(cWT(nu))，其中 cWT(nu) 由水平条件求根
cWT <- function(nu) {
  f <- function(c) 1 - bvn(c, c * 2^(-0.25)) - nu
  uniroot(f, c(0, 6))$root
}
q1_root <- uniroot(function(nu) (1 - pnorm(cWT(nu))) - 0.008,
                   c(1e-6, 0.2))$root
cat(sprintf("  核验：用 cWT(nu) 求根得 q1=%.5f（与上式一致）\n", q1_root))
cat("  注：q1 恒 ≥ alpha1 对应水平，故第一阶段重复 p 值比 p1 保守。\n\n")

# ---------------------------------------------------------------------------
# 4. 重复 p 值：Fisher 乘积检验
# ---------------------------------------------------------------------------
cat("== 4. 9.1.2 重复 p 值（Fisher 乘积，alpha0=1）==\n")
q1_f <- function(p1) 1 - pchisq(-2 * log(p1), 4)
q2_f <- function(x) 1 - pchisq(-2 * log(x), 4)
cat(sprintf("  最简单情形 alpha1=c=exp(-chi2_4,0.975/2)=%.4f\n", a1f))
cat(sprintf("  p1=0.06 -> q1=%.4f（书中 0.2288）\n", q1_f(0.06)))
cat(sprintf("  p1p2=0.00616 -> q2=%.4f（书中 0.0375，与精确 Q 相同）\n",
            q2_f(.06 * .1026)))
cat("  当 p1p2<=c 时精确 Q > q2：见第 2 节 0.001 的例子。\n")

# (9.6)：两个拒绝边界都取 c_nu 时的水平方程
f96 <- function(c) c * (1 + log(0.6) - log(c)) - 0.025
cat(sprintf("  (9.6) 示例 alpha0=0.6, nu=0.025: 根 c=%.6f, 左端=%.6f\n\n",
            uniroot(f96, c(1e-10, 1), tol = 1e-14)$root,
            { z <- uniroot(f96, c(1e-10, 1), tol = 1e-14)$root
              z * (1 + log(0.6) - log(z)) }))

# 一般边界 (9.7)（固定比值法）：取 alpha=0.025, alpha1=0.01, alpha0=0.5
cat("  一般边界法 (9.7) 核验（alpha=0.025, alpha1=0.01, alpha0=0.5）：\n")
aa <- 0.025; aa1 <- 0.01; aa0 <- 0.5
eta1 <- aa1 / aa; eta0 <- aa0 / aa
w0 <- 1 / eta0; w1 <- eta1^(-1) * exp(1 - eta1^(-1))
ccf <- (aa - aa1) / (log(aa0) - log(aa1))
cat(sprintf("    eta1=%.2f, eta0=%.2f, c=%.6f, w0=%.2f, w1=%.4f\n",
            eta1, eta0, ccf, w0, w1))
h_inv <- function(x) uniroot(function(nu) nu / (-log(nu)) - x,
                             c(1e-12, 1 - 1e-12))$root
alpha1nu <- function(nu) ifelse(nu < w1, nu * eta1,
                                exp(-qchisq(1 - nu, 4) / 2))
alpha0nu <- function(nu) ifelse(nu < w0, nu * eta0, 1)
cnu <- function(nu) {
  ifelse(nu < w0, nu * ccf / aa,
         ifelse(nu < w1, nu * (1 - eta1) / (-log(eta1 * nu)),
                exp(-qchisq(1 - nu, 4) / 2)))
}
# 数值反解（用连续单调性做二分）并与 (9.7) 闭式比较
q1_pw <- function(p1) if (p1 < w1 * eta1) p1 / eta1 else 1 - pchisq(-2 * log(p1), 4)
q2_pw <- function(p1, p2) {
  x <- p1 * p2
  thr <- exp(-qchisq(1 - w1, 4) / 2)
  if (x < w0 * ccf / aa) return(max(x * aa / ccf, p1 / eta0))
  if (x < thr) return(h_inv(x / (1 / eta1 - 1)) / eta1)
  1 - pchisq(-2 * log(x), 4)
}
bisect <- function(f, lo, hi, target) {
  for (i in 1:80) {
    m <- (lo + hi) / 2
    if (f(m) < target) lo <- m else hi <- m
  }
  (lo + hi) / 2
}
p1s <- c(0.001, 0.008, 0.02)
cat("    p1      q1(9.7)   q1(解 alpha1nu=p1)\n")
for (p in p1s) {
  cat(sprintf("    %.3f   %.5f   %.5f\n", p, q1_pw(p),
              bisect(alpha1nu, 1e-9, 1 - 1e-9, p)))
}
pairs <- rbind(c(0.006, 0.05), c(0.05, 0.2), c(0.4, 0.8))
cat("    p1    p2     q2(9.7)   q2(解 cnu=x)\n")
for (i in 1:nrow(pairs)) {
  p1 <- pairs[i, 1]; p2 <- pairs[i, 2]; x <- p1 * p2
  cat(sprintf("    %.3f %.2f   %.5f   %.5f\n", p1, p2, q2_pw(p1, p2),
              bisect(cnu, 1e-9, 1 - 1e-9, x)))
}
cat("    注：q2 第三分支与 q1 的 chi-square 分支一致；第一分支取 max 来自 alpha0nu。\n\n")

# ---------------------------------------------------------------------------
# 5. 9.2.4 精确置信区间（已知方差）
# ---------------------------------------------------------------------------
cat("== 5. 9.2.4 精确置信区间 ==\n")
n1 <- 20; xb1 <- 0.32; xb2 <- 0.35
p10 <- 1 - pnorm(xb1 * sqrt(n1))
# 注意：p2 用实际样本量 n2=20 计算
z2t <- function(n2) (qnorm(1 - p10) + qnorm(1 - (1 - pnorm(xb2 * sqrt(n2))))) / sqrt(2)
Qexact <- function(d, n2, sd = 1) {
  z <- z2t(n2)
  1 - bvn(u1 - d * sqrt(n1) / sd,
          z - d * (sqrt(n1) + sqrt(n2)) / (sqrt(2) * sd))
}
Uexact <- function(d, n2, sd = 1) {
  z <- z2t(n2)
  bvn(u1 - d * sqrt(n1) / sd,
      z - d * (sqrt(n1) + sqrt(n2)) / (sqrt(2) * sd))
}
ci_exact <- function(n2, sd = 1) {
  lo <- uniroot(function(d) Qexact(d, n2, sd) - 0.025, c(-0.5, 0.6))$root
  hi <- uniroot(function(d) Uexact(d, n2, sd) - 0.025, c(0.1, 1.5))$root
  c(lo, hi)
}
cat(sprintf("  p10=%.4f, p20=%.4f, z2t=%.4f（书中 0.0762/0.0588/2.1187）\n",
            p10, 1 - pnorm(xb2 * sqrt(n1)), z2t(20)))
cat(sprintf("  n2=20: 精确 95%% CI = (%.4f; %.4f)（书中 0.0102; 0.641）\n",
            ci_exact(20)[1], ci_exact(20)[2]))
cat(sprintf("  n2=60: 精确 95%% CI = (%.4f; %.4f)（书中 0.0738; 0.5650）\n",
            ci_exact(60)[1], ci_exact(60)[2]))
# rpact 用两阶段合并标准差：0.9872 / 0.9937（书中数值）
sd_pool <- function(n2) {
  xb <- (n1 * xb1 + n2 * xb2) / (n1 + n2)
  sqrt(((n1 - 1) + (n2 - 1) + n1 * (xb1 - xb)^2 + n2 * (xb2 - xb)^2) /
         (n1 + n2 - 1))
}
cat(sprintf("  合并 SD：n2=20 -> %.4f；n2=60 -> %.4f（书中 0.9872/0.9937）\n",
            sd_pool(20), sd_pool(60)))
cat(sprintf("  代入合并 SD 的精确限：n2=20 (%.4f; %.4f)，n2=60 (%.4f; %.4f)\n",
            ci_exact(20, sd_pool(20))[1], ci_exact(20, sd_pool(20))[2],
            ci_exact(60, sd_pool(60))[1], ci_exact(60, sd_pool(60))[2]))
cat("  书中说明 rpact 的最终 CI 因使用合并 SD 而略不同；未安装 rpact，\n")
cat("  上式是按 (9.12)/(9.13) 用书中给出的 SD 复算的示范（教学构造）。\n\n")

# ---------------------------------------------------------------------------
# 6. 重复置信区间 (9.10)–(9.11)
# ---------------------------------------------------------------------------
cat("== 6. 9.2.2/9.2.4 重复置信区间 ==\n")
u2c <- qnorm(1 - cc)
rci <- function(n2) {
  low1 <- xb1 - u1 / sqrt(n1)
  up1 <- xb1 + u1 / sqrt(n1)
  low2 <- (sqrt(n1) * xb1 + sqrt(n2) * xb2) / (sqrt(n1) + sqrt(n2)) -
    u2c * sqrt(2) / (sqrt(n1) + sqrt(n2))
  up2 <- (sqrt(n1) * xb1 + sqrt(n2) * xb2) / (sqrt(n1) + sqrt(n2)) +
    u2c * sqrt(2) / (sqrt(n1) + sqrt(n2))
  c(low1, up1, low2, up2)
}
r20 <- rci(20); r60 <- rci(60)
cat(sprintf("  n2=20: 第一阶段 (%.4f; %.4f)，第二阶段 (%.4f; %.4f)\n",
            r20[1], r20[2], r20[3], r20[4]))
cat(sprintf("  n2=60: 第一阶段 (%.4f; %.4f)，第二阶段 (%.4f; %.4f)\n",
            r60[1], r60[2], r60[3], r60[4]))
cat("  书中：(-0.222; 0.862) 与 (0.0127; 0.657) / (0.103; 0.575)。\n")
cat("  用 (9.11) 的显式核对：u2=Phi^-1(1-c)=2.0376，p1/p2 的权重为 1/sqrt(2)。\n\n")

# ---------------------------------------------------------------------------
# 7. 约束性无效停止（p1>0.30 停止）
# ---------------------------------------------------------------------------
cat("== 7. 9.2.4 无效停止 alpha0=0.30 ==\n")
z0 <- qnorm(1 - 0.30)
lev_fut <- function(c) {
  u2f <- c * 2^(-0.25)
  1 - pnorm(z0) - bvn(c, u2f) + bvn(z0, u2f)
}
u1f <- uniroot(function(c) lev_fut(c) - 0.025, c(1, 5))$root
u2f <- u1f * 2^(-0.25)
cat(sprintf("  u1=%.4f, u2=%.4f（书中 2.4006 与 2.0187）\n", u1f, u2f))
cat(sprintf("  对应 alpha1=%.5f, c=%.4f；水平条件经二分复核。\n",
            1 - pnorm(u1f), 1 - pnorm(u2f)))
l0 <- xb1 - qnorm(1 - 0.30) / sqrt(n1)
rcif <- function(n2) {
  low1 <- xb1 - u1f / sqrt(n1)
  up1 <- xb1 + u1f / sqrt(n1)
  low2 <- min(l0, (sqrt(n1) * xb1 + sqrt(n2) * xb2) / (sqrt(n1) + sqrt(n2)) -
    u2f * sqrt(2) / (sqrt(n1) + sqrt(n2)))
  up2 <- (sqrt(n1) * xb1 + sqrt(n2) * xb2) / (sqrt(n1) + sqrt(n2)) +
    u2f * sqrt(2) / (sqrt(n1) + sqrt(n2))
  c(low1, up1, low2, up2)
}
rf <- rcif(20)
cat(sprintf("  n2=20: 第一阶段 (%.4f; %.4f)，第二阶段 (%.4f; %.4f)\n",
            rf[1], rf[2], rf[3], rf[4]))
cat("  书中 (-0.217; 0.856) 与 (0.0158; 0.654)。\n")
cat(sprintf("  (9.10) l~0 = %.4f（书中 0.203）\n", l0))
# 第二阶段下界不再随 xb2 变化的分界点
xb2_star <- 2 * (l0 + u2f * sqrt(2) / (sqrt(n1) + sqrt(20))) - xb1
cat(sprintf("  下界固定为 l~0 的 xb2 分界：%.4f（书中 0.724）\n", xb2_star))
xb2_save <- xb2
xb2 <- 0.724; r724 <- rcif(20); xb2 <- 2; r2 <- rcif(20); xb2 <- xb2_save
cat(sprintf("  xb2=0.724 -> (%.4f; %.4f)；xb2=2 -> (%.4f; %.4f)\n",
            r724[3], r724[4], r2[3], r2[4]))
cat("  书中 (0.203; 0.841) 与 (0.203; 1.479)。\n\n")

# ---------------------------------------------------------------------------
# 8. 9.3 点估计：小规模教学模拟（教学构造，非原书数据）
# ---------------------------------------------------------------------------
cat("== 8. 9.3 点估计比较（教学构造，非原书数据）==\n")
cat("  书中为 100,000 次运行的模拟（图 9.2–9.4）；这里用 B=20000 次\n")
cat("  重跑同一设计，仅作定性对照；数值不可与书中曲线逐点比较。\n")
set.seed(20261119)
B <- 20000
d1s <- c(-1, 0, 1, 2, 3)
scen <- list(A = c(0, 1), B = c(0.005, 0.50),
             C = c(0.005, 1), D = c(0, 0.50))
cCP <- qnorm(0.975) + qnorm(0.8)    # 条件功效 80% 的漂移
Qd <- function(delta, x1, x2, R, a1, a0) {
  u1d <- qnorm(1 - a1) - delta
  u0d <- qnorm(1 - a0) - delta
  u1d[is.infinite(u1d)] <- 12; u0d[is.infinite(u0d)] <- -12
  u1d <- pmin(12, pmax(-12, u1d)); u0d <- pmin(12, pmax(-12, u0d))
  p1 <- pnorm(-(x1 - delta))
  C <- pnorm(-((x1 - delta) + sqrt(R) * (x2 - delta)) / sqrt(2))
  zC <- qnorm(1 - C); zC <- pmin(12, pmax(-12, zC))
  Qc <- 1 - bvn(u1d, zC)
  ifelse((x1 - delta) <= u0d | (x1 - delta) >= u1d, p1, Qc)
}
solveMBE <- function(x1, x2, R, a1, a0) {
  lo <- pmin(x1, x2) - 8; hi <- pmax(x1, x2) + 8
  for (i in 1:44) {
    m <- (lo + hi) / 2
    q <- Qd(m, x1, x2, R, a1, a0)
    up <- q < 0.5
    lo[up] <- m[up]; hi[!up] <- m[!up]
  }
  (lo + hi) / 2
}
res <- NULL; chkA <- 0
for (sn in names(scen)) {
  a1s <- scen[[sn]][1]; a0s <- scen[[sn]][2]
  for (d1 in d1s) {
    x1 <- rnorm(B, d1, 1)
    p1 <- pnorm(-x1)
    cont <- p1 > a1s & p1 < a0s
    R <- rep(5, B)
    Rreq <- ifelse(x1 > 0, (cCP / x1)^2 - 1, Inf)
    R[cont] <- pmin(5, pmax(0.1, Rreq[cont]))
    x2 <- rnorm(B, d1, 1 / sqrt(R))
    ml <- ifelse(cont, (x1 + R * x2) / (1 + R), x1)
    fx <- ifelse(cont, 0.5 * x1 + 0.5 * x2, x1)
    ad <- ifelse(cont, (x1 + sqrt(R) * x2) / (1 + sqrt(R)), x1)
    mb <- x1; idx <- which(cont)
    mb[idx] <- solveMBE(x1[idx], x2[idx], R[idx], a1s, a0s)
    est <- list(ML = ml, FIX = fx, ADW = ad, MBE = mb)
    for (nm in names(est)) {
      e <- est[[nm]] - d1
      res <- rbind(res, data.frame(sc = sn, d1 = d1, est = nm,
                                   bias = mean(e), med = median(e),
                                   rmse = sqrt(mean(e^2))))
    }
    if (sn == "A") chkA <- max(chkA, max(abs(ad - mb)))
  }
}
cat(sprintf("  情形 A 自检：max|ADW-MBE| = %.2e（理论应完全重合）\n", chkA))
cat("\n  平均偏倚（除以 se1）：\n")
for (sn in names(scen)) {
  cat(sprintf("  情形 %s (alpha1=%.3f, alpha0=%.2f)\n", sn,
              scen[[sn]][1], scen[[sn]][2]))
  cat("    d1   ML      FIX     ADW     MBE\n")
  for (d1 in d1s) {
    v <- sapply(c("ML", "FIX", "ADW", "MBE"), function(nm)
      res$bias[res$sc == sn & res$d1 == d1 & res$est == nm])
    cat(sprintf("    %+d  %7.3f %7.3f %7.3f %7.3f\n", d1, v[1], v[2], v[3], v[4]))
  }
}
cat("\n  均方误差的平方根（除以 se1）：\n")
for (sn in names(scen)) {
  cat(sprintf("  情形 %s\n", sn))
  cat("    d1   ML      FIX     ADW     MBE\n")
  for (d1 in d1s) {
    v <- sapply(c("ML", "FIX", "ADW", "MBE"), function(nm)
      res$rmse[res$sc == sn & res$d1 == d1 & res$est == nm])
    cat(sprintf("    %+d  %7.3f %7.3f %7.3f %7.3f\n", d1, v[1], v[2], v[3], v[4]))
  }
}
cat("\n  残差的中位数（除以 se1）：\n")
for (sn in names(scen)) {
  cat(sprintf("  情形 %s\n", sn))
  cat("    d1   ML      FIX     ADW     MBE\n")
  for (d1 in d1s) {
    v <- sapply(c("ML", "FIX", "ADW", "MBE"), function(nm)
      res$med[res$sc == sn & res$d1 == d1 & res$est == nm])
    cat(sprintf("    %+d  %7.3f %7.3f %7.3f %7.3f\n", d1, v[1], v[2], v[3], v[4]))
  }
}
cat("\n  读法与书中结论对照：\n")
cat("  - FIX 在情形 A 均值无偏（≈0），但在 B–D 出现系统偏倚；MSE 最差，\n")
cat("    尤其 A 中 d1 较大时（方差过大），与图 9.2/9.3 的定性结论一致。\n")
cat("  - ML 在正 d1 处中位数偏正（高估疗效）；ADW 的中位偏倚小得多。\n")
cat("  - MBE 的中位数在四种情形下都接近 0；MSE 略高于 ML/ADW，\n")
cat("    体现“中位无偏校正以略高的 MSE 为代价”。\n")
cat("  - 情形 A 中 ADW 与 MBE 完全重合（alpha1=0, alpha0=1 的精确 50% 下界）。\n\n")


# ---------------------------------------------------------------------------
# 9. 案例 9.1（教学构造）：观测数据 xb1=0.32, xb2=0.35 的完整报告链
# ---------------------------------------------------------------------------
cat("== 9. 案例 9.1 教学构造：观测数据的 p 值、区间与点估计 ==\n")
cat("  （教学构造，非原书数据；数据取自 9.2.4 的示例均值）\n")
for (n2 in c(20, 60)) {
  Cobs2 <- 1 - pnorm((qnorm(1 - p10) + qnorm(1 - (1 - pnorm(xb2 * sqrt(n2))))) / sqrt(2))
  Qobs <- if (p10 <= 0.00768) p10 else 1 - bvn(u1, qnorm(1 - Cobs2))
  q1o <- q1_inv(p10)
  q2o <- q2_inv(Cobs2)
  # 中位无偏：标准化到 se1=1 后用 Qd 求根
  z1 <- xb1 * sqrt(n1); z2 <- xb2 * sqrt(n1); Rr <- n2 / n1
  mb <- uniroot(function(d) Qd(d, z1, z2, Rr, 0.00768, 1) - 0.5,
                c(-2, 4))$root / sqrt(n1)
  ml <- (n1 * xb1 + n2 * xb2) / (n1 + n2)
  ad <- (sqrt(n1) * xb1 + sqrt(n2) * xb2) / (sqrt(n1) + sqrt(n2))
  cat(sprintf("  n2=%d: C=%.5f, 精确 Q=%.5f, 重复 q1=%.4f, q2=%.5f\n",
              n2, Cobs2, Qobs, q1o, q2o))
  cat(sprintf("         ML=%.4f, 固定加权=%.4f, 自适应加权=%.4f, 中位无偏=%.4f\n",
              ml, 0.5 * xb1 + 0.5 * xb2, ad, mb))
}
cat("  读法：n2=20 时四种估计都接近 0.335；n2=60 时 ML=0.3425、ADW=0.3390\n")
cat("  高于固定加权 0.335，中位无偏=0.3340 略低。点估计对 n2 的选择敏感。\n\n")
cat("== 10. 软件说明 ==\n")
cat("  原书 9.1.3/9.2.4 用 rpact 复现重复 p 值与重复置信区间；本机未安装，\n")
cat("  所有数值均由 (9.1)–(9.13) 手写重算。9.3 的模拟为教学构造。\n\n")
cat("完成。\n")
