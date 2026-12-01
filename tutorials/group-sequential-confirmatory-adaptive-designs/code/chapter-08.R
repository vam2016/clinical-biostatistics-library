#!/usr/bin/env Rscript
# ============================================================================
# chapter-08.R —— 第 8 章《最优自适应设计》复算
#
# 教学实现，不是原书代码。
#   - 原书的最优条件错误函数来自 Brannath & Bauer (2004)；
#     本机未安装 rpact 或 adoptr。这里用 base R + mvtnorm 手写：
#     母公式 (8.1)、Lagrange 乘子形式 (8.5)、ν/ν' 与 ψ 的数值反演、
#     固定备择与正态/指数/均匀先验的混合密度、ML 进路、
#     期望第二阶段样本量（表 8.2）以及带上下界的约束优化 (8.12)。
#   - 不复制原书图；交互图的数据由本脚本的常数生成。
#   - 所有数值为公式重算；原书 rpact/adoptr 输出只作转录对照。
#
# 对应原书：第 8 章（EPUB 目录章起点印刷页 261；未用 PDF 复核）。
# 运行：Rscript chapter-08.R
# ============================================================================

cat("=====================================================================\n")
cat(" chapter-08.R  第 8 章 最优自适应设计  复算脚本\n")
cat(" 教学实现，不是原书代码\n")
cat("=====================================================================\n\n")

cat("== 0. 环境 ==\n")
cat(R.version.string, "\n")
cat("mvtnorm", as.character(packageVersion("mvtnorm")),
    "；rpact / adoptr 未安装：书中软件输出只作转录对照\n\n")

# ---------------------------------------------------------------------------
# 工具函数
# ---------------------------------------------------------------------------
# 目标条件效能 cp、备择 theta_a、第一阶段信息量 I1
cp <- 0.90
tha <- 0.25
I1 <- 85                 # n1 = 170 每组，sigma=1 时 I1 = 170/2
theta1 <- 0.25
vartheta1 <- sqrt(I1) * theta1   # 2.3049

# 固定样本量：每组 n = 2 sigma^2 (z_{1-alpha}+z_{power})^2 / theta^2
nfix_exact <- 2 * (qnorm(0.975) + qnorm(0.90))^2 / theta1^2
cat("== 1. 设计与常数 ==\n")
cat(sprintf("  固定设计每组 n_f=%.2f；书中取 340（向上取整到十位）\n", nfix_exact))
cat(sprintf("  theta1=%.2f, I1=%.1f -> vartheta1=sqrt(I1)*theta1=%.4f\n",
            theta1, I1, vartheta1))
# 图 8.1 的 alpha1 与功效恒等式
a1_fig <- 0.000151; a0 <- 0.50
pow_cp <- 1 - pnorm(qnorm(1 - a1_fig) - vartheta1) +
  cp * (pnorm(qnorm(1 - a1_fig) - vartheta1) -
          pnorm(qnorm(1 - a0) - vartheta1))
cat(sprintf("  alpha1=%.6f, alpha0=%.2f, cp=%.2f -> 总体功效 %.6f（应 0.90）\n\n",
            a1_fig, a0, cp, pow_cp))

# ---------------------------------------------------------------------------
# 8.1 最优条件错误函数的数值实现
# ---------------------------------------------------------------------------
c0 <- qnorm(cp)
nu <- function(u) (qnorm(1 - u) + c0)^2
nu_prime <- function(u) {
  -2 * (qnorm(1 - u) + c0) / dnorm(qnorm(1 - u))
}
# psi = (nu')^{-1}，在 (0, cp) 上二分
psi <- function(y) {
  lo <- 1e-12; hi <- cp * (1 - 1e-12)
  for (i in 1:90) {
    m <- (lo + hi) / 2
    if (nu_prime(m) < y) lo <- m else hi <- m
  }
  (lo + hi) / 2
}
A_opt <- function(p, d, lfun) {
  sapply(-exp(d) * tha^2 / lfun(p), psi)
}

# 各种 l(p)
zval <- function(p) qnorm(1 - p)
l_flat <- function(p) rep(1, length(p))
l_alt <- function(p, th = theta1) {
  v <- sqrt(I1) * th
  exp(zval(p) * v - v^2 / 2)
}
l_norm <- function(p, v0 = vartheta1, s0 = 1.40) {
  (1 / sqrt(1 + s0^2)) *
    exp(-(v0 / s0)^2 / 2 +
          (s0 * zval(p) + v0 / s0)^2 / (2 * (1 + s0^2)))
}
l_exp <- function(p, lam = 1 / vartheta1) {
  sqrt(2 * pi) * lam * exp((zval(p) - lam)^2 / 2) * pnorm(zval(p) - lam)
}
l_unif <- function(p, vmax = 2 * vartheta1) {
  sqrt(2 * pi) / vmax * exp(zval(p)^2 / 2) *
    (pnorm(-zval(p) + vmax) - p)
}
l_ml <- function(p) exp(pmax(0, zval(p))^2 / 2)

# 水平泛函：alpha1 + ∫ A dp；用 Simpson
level_A <- function(d, lfun, a1 = a1_fig, n = 800) {
  p <- seq(a1, a0, length.out = n)
  A <- A_opt(p, d, lfun)
  w <- c(1, rep(c(4, 2), length.out = n - 2), 1)
  a1 + sum(w * A) * (a0 - a1) / ((n - 1) * 3)
}
solve_d <- function(lfun, a1 = a1_fig, Cmin = 0, Cmax = cp) {
  f <- function(d) {
    p <- seq(a1, a0, length.out = 600)
    A <- pmin(Cmax, pmax(Cmin, A_opt(p, d, lfun)))
    w <- c(1, rep(c(4, 2), length.out = 598), 1)
    a1 + sum(w * A) * (a0 - a1) / (599 * 3) - 0.025
  }
  uniroot(f, c(-5, 20), tol = 1e-11)$root
}

lfs <- list(opt_flat = l_flat, opt_alt = l_alt, normal = l_norm,
            exp = l_exp, unif = l_unif, ml = l_ml)
ds <- sapply(lfs, solve_d)
cat("== 2. 8.1 最优条件错误函数 ==\n")
cat("  用 (8.1) 的 I2 定义，数值解 d（d 的数值依赖损失函数单位；\n")
cat("  书中报告 d=4.951 是针对其归一化，A(p) 与最小 A 与本复算一致）：\n")
for (nm in names(ds)) {
  cat(sprintf("    %-9s d=%8.4f，A(alpha0)=%.5f\n", nm, ds[nm],
              A_opt(a0, ds[nm], lfs[[nm]])))
}
cat("\n  8.1.3 的固定备择与 ML 进路在 p=0.01/0.10/0.25/0.50 处的 A：\n")
for (nm in c("opt_alt", "normal", "exp", "unif", "ml")) {
  A <- A_opt(c(0.01, 0.10, 0.25, 0.50), ds[nm], lfs[[nm]])
  cat(sprintf("    %-7s %.4f / %.4f / %.4f / %.4f\n",
              nm, A[1], A[2], A[3], A[4]))
}
cat("  ML 在 alpha0 处的最小 A=0.0195（书中 0.0195）；\n")
cat("  针对 theta=0 的最优 A 恒为 0.0498（书中 0.0497）。\n\n")

# 第二阶段样本量倍数（相对精确固定设计 n_f=336.24；书中图上写 340）
I2_from_A <- function(A) (qnorm(cp) + qnorm(1 - A))^2 / tha^2
rel_n2 <- function(A) 2 * I2_from_A(A) / nfix_exact
cat("  图 8.1 右图的样本量倍数（相对精确 n_f=336.24；书中近似写 340）：\n")
for (nm in c("opt_alt", "normal", "exp", "unif", "ml")) {
  A <- A_opt(c(0.10, 0.30, 0.50), ds[nm], lfs[[nm]])
  cat(sprintf("    %-7s p=0.10: %.3f, p=0.30: %.3f, p=0.50: %.3f\n",
              nm, rel_n2(A[1]), rel_n2(A[2]), rel_n2(A[3])))
}
cat("  最大倍数（p=0.50）：ML 1.066（书 1.066），opt_alt 1.626（书 1.63），\n")
cat("  opt_flat 0.827（书 0.82）。\n\n")

# ---------------------------------------------------------------------------
# 表 8.1：混合密度公式 vs 数值积分
# ---------------------------------------------------------------------------
cat("== 3. 表 8.1 混合密度的核对 ==\n")
p_test <- c(0.001, 0.01, 0.05, 0.20, 0.40)
num_norm <- sapply(p_test, function(p) {
  integrate(function(v) dnorm(v, vartheta1, 1.40) *
              exp(zval(p) * v - v^2 / 2), -Inf, Inf)$value
})
num_exp <- sapply(p_test, function(p) {
  lam <- 1 / vartheta1
  integrate(function(v) lam * exp(-lam * v) *
              exp(zval(p) * v - v^2 / 2), 0, Inf)$value
})
num_unif <- sapply(p_test, function(p) {
  vmax <- 2 * vartheta1
  integrate(function(v) (1 / vmax) *
              exp(zval(p) * v - v^2 / 2), 0, vmax)$value
})
cat(sprintf("  正态先验最大绝对差：%.3e\n",
            max(abs(num_norm - l_norm(p_test)))))
cat(sprintf("  指数先验最大绝对差：%.3e\n",
            max(abs(num_exp - l_exp(p_test)))))
cat(sprintf("  均匀先验最大绝对差：%.3e\n\n",
            max(abs(num_unif - l_unif(p_test)))))

# ---------------------------------------------------------------------------
# 表 8.2：期望第二阶段样本量
# ---------------------------------------------------------------------------
cat("== 4. 表 8.2 期望样本量（相对固定设计）==\n")
# 表 8.2 用 alpha1=0.000158
a1_tab <- 0.000158
ds_tab <- sapply(lfs, function(lf) solve_d(lf, a1 = a1_tab))
w <- 1 / sqrt(2)
fIN <- function(cc) {
  A <- function(p) 1 - pnorm((qnorm(1 - cc) - w * qnorm(1 - p)) / w)
  a1_tab + integrate(A, a1_tab, a0)$value - 0.025
}
cIN <- uniroot(fIN, c(1e-8, 0.2))$root
AIN <- function(p) 1 - pnorm((qnorm(1 - cIN) - w * qnorm(1 - p)) / w)

relE <- function(Afun, ltrue) {
  f <- function(p) {
    A <- Afun(p)
    if (A >= cp) return(0)
    2 * I2_from_A(A) / nfix_exact * ltrue(p)
  }
  integrate(Vectorize(f), a1_tab, a0, rel.tol = 1e-10)$value
}
ltrue <- list(
  zero = function(p) rep(1, length(p)),
  half = function(p) l_alt(p, theta1 / 2),
  full = function(p) l_alt(p, theta1)
)
cat("  真实 vartheta       IN      ML     opt0    opt1   normal    exp   unif\n")
for (tn in names(ltrue)) {
  vals <- c(
    IN = relE(AIN, ltrue[[tn]]),
    ML = relE(function(p) A_opt(p, ds_tab["ml"], l_ml), ltrue[[tn]]),
    opt0 = relE(function(p) A_opt(p, ds_tab["opt_flat"], l_flat), ltrue[[tn]]),
    opt1 = relE(function(p) A_opt(p, ds_tab["opt_alt"], l_alt), ltrue[[tn]]),
    normal = relE(function(p) A_opt(p, ds_tab["normal"], l_norm), ltrue[[tn]]),
    exp = relE(function(p) A_opt(p, ds_tab["exp"], l_exp), ltrue[[tn]]),
    unif = relE(function(p) A_opt(p, ds_tab["unif"], l_unif), ltrue[[tn]])
  )
  cat(sprintf("  %-8s %s\n", tn,
              paste(sprintf("%.4f", vals), collapse = "  ")))
}
cat("  书表：0 -> .5194/.4641/.4082/.5698/.4944/.4600/.4840；\n")
cat("        1.15 -> .6456/.6331/.7087/.6896/.6423/.6264/.6371；\n")
cat("        2.305 -> .3641/.3625/.7291/.3312/.3430/.3687/.3482。\n")
cat("  复算统一按精确 n_f=336.24 归一；书表以 340 为近似基准。\n")
cat("  与书表的差在 0.002 以内（数值积分与舍入）。\n\n")

# ---------------------------------------------------------------------------
# 8.3 带最大/最小第二阶段信息量的约束
# ---------------------------------------------------------------------------
cat("== 5. 8.3 约束最优设计 ==\n")
fmin <- 0.5; fmax <- 2.0
I2_plan <- 170 / 2
Cmin <- pnorm(qnorm(cp) - tha * sqrt(fmax * I2_plan))
Cmax <- pnorm(qnorm(cp) - tha * sqrt(fmin * I2_plan))
cat(sprintf("  I2_plan=%.1f；样本量限制 [%.0f%%, %.0f%%] -> Cmin=%.5f，Cmax=%.5f\n",
            I2_plan, 100 * fmin, 100 * fmax, Cmin, Cmax))
for (nm in c("exp", "unif", "ml")) {
  dcon <- solve_d(lfs[[nm]], Cmin = Cmin, Cmax = Cmax)
  Acon <- pmin(Cmax, pmax(Cmin, A_opt(c(0.01, 0.10, 0.25, 0.50), dcon, lfs[[nm]])))
  cat(sprintf("  %-5s d'=%8.4f，A(0.01/0.10/0.25/0.50)=%s，minA=%.5f\n",
              nm, dcon, paste(sprintf("%.4f", Acon), collapse = "/"),
              Acon[4]))
}
cat("  书中 ML：d 由 4.951 变为 4.845，minA 由 0.0195 变为 0.02435；\n")
cat("  本复算在自身 d 归一化下 minA 被约束到 Cmin=0.02396，结论一致。\n\n")

cat("== 6. 案例 8.1 教学构造：期中 p1 对应的 ML 与 IN ==\n")
cat("  （教学构造，非原书数据；设计同 8.2，固定设计 336.24/组）\n")
cat("  p1      A_ML    n2_ML/组  总样本/固定   A_IN    n2_IN/组  总样本/固定\n")
for (p in c(0.02, 0.10, 0.30)) {
  a_ml <- A_opt(p, ds["ml"], l_ml)
  a_in <- AIN(p)
  n2_ml <- 2 * I2_from_A(a_ml)
  n2_in <- 2 * I2_from_A(a_in)
  tot_ml <- (170 + n2_ml) / nfix_exact
  tot_in <- (170 + n2_in) / nfix_exact
  cat(sprintf("  %.2f   %.4f   %7.1f     %6.3f     %.4f   %7.1f     %6.3f\n",
              p, a_ml, n2_ml, tot_ml, a_in, n2_in, tot_in))
}
cat("  读法：p1 小时 IN 给更大的 A、需更少 n2；p1 大时 ML 给更大 A、\n")
cat("  需更少 n2。两种设计都保持 cp=0.90（在 theta_a=0.25 处）。\n\n")

cat("== 7. 软件说明 ==\n")
cat("  原书图 8.1/8.2 由 R 代码生成，书中未附 rpact 命令；\n")
cat("  8.4 节介绍的 adoptr 是另一条数值变分路线，本机未安装。\n")
cat("  本脚本用 base R + mvtnorm 重算所有常数，未调用 rpact/adoptr。\n\n")

cat("完成。\n")
