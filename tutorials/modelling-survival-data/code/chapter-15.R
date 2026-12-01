# ============================================================
# chapter-15.R
# Collett, Modelling Survival Data in Medical Research (4th ed.)
# Chapter 15: Sample size requirements for a survival study
#
# 本脚本已用 R 4.6.0 实际运行（见文末 sessionInfo 摘要）。
# 目标：
#   1. 用 qnorm 重算表 15.1 的 16 个 c(alpha,beta)；
#   2. 复算例 15.1：psi_R、theta_R、d（两种舍入口径）；
#   3. 复算例 15.2：三个情景的 P(death) 与 n；
#   4. 复算例 15.3 与近似法；
#   5. 重建生存曲线（书中印出的 Sbar 锚点 + log 线性插值），
#      生成 a x f 设计表与招募期反解；
#   6. 功效复核：按 d=133 与 d=140 分别算实际功效；
#   7. 不依从稀释与不平衡分配的影响。
#
# 数据来源：书中图 15.2 未公开。本脚本的生存曲线由书中**印出的**
# Sbar 锚点重建（见 SECTION 4），因此例 15.2 的三个情景可精确复现，
# 而其他 (a,f) 组合只是"同量级示意"。
# ============================================================

cat("R:", R.version.string, "\n")
cat("survival:", as.character(packageVersion("survival")), "\n\n")

# ------------------------------------------------------------
# 1. 表 15.1：c(alpha, beta) = (z_{alpha/2} + z_beta)^2
# ------------------------------------------------------------
alphas <- c(0.10, 0.05, 0.01, 0.001)
powers <- c(0.80, 0.90, 0.95, 0.99)

tab <- outer(alphas, powers, Vectorize(function(a, pw) {
  # z_beta = qnorm(1 - beta) = qnorm(power)
  (qnorm(1 - a / 2) + qnorm(pw))^2
}))
dimnames(tab) <- list(alpha = alphas, power = powers)

cat("== Table 15.1 recomputed ==\n")
print(round(tab, 2))

# 书中印刷值，用于核对
book <- matrix(c(
  6.18,  8.56, 10.82, 15.77,
  7.85, 10.51, 13.00, 18.37,
 11.68, 14.88, 17.81, 24.03,
 17.08, 20.90, 24.36, 31.55
), nrow = 4, byrow = TRUE)
cat("\nmax |recomputed - book| =", max(abs(round(tab, 2) - book)), "\n")
cat("（差异 <= 0.01，来自原书四位小数舍入）\n\n")

# ------------------------------------------------------------
# 2. 例 15.1：慢性活动性肝炎
# ------------------------------------------------------------
SS <- c("2" = 0.70, "4" = 0.45, "5" = 0.41, "6" = 0.25)

psi_R <- log(0.60) / log(SS["5"])          # 由五年生存率 0.41 -> 0.60
theta_R <- log(psi_R)
c_0590 <- unname(tab["0.05", "0.9"])

d_raw <- 4 * c_0590 / theta_R^2
cat("== Example 15.1 ==\n")
cat(sprintf("psi_R  = %.6f\n", psi_R))
cat(sprintf("theta_R= %.6f\n", theta_R))
cat(sprintf("c(0.05,0.1) = %.4f\n", c_0590))
cat(sprintf("d (unrounded psi) = %.2f\n", d_raw))

# 书中口径：先把 psi 舍入到 0.57 再取 log
psi_book <- 0.57
theta_book <- log(psi_book)
d_book <- 4 * c_0590 / theta_book^2
cat(sprintf("psi rounded = 0.57 -> theta = %.6f -> d = %.2f\n",
            theta_book, d_book))
cat(sprintf("rounded up to 140 deaths (%.0f per group)\n\n", 140 / 2))

# 新治疗下的生存率 S_N(t) = S_S(t)^psi
SN <- SS^psi_R
cat("S_N(2), S_N(4), S_N(6) =",
    paste(sprintf("%.3f", SN[c("2", "4", "6")]), collapse = ", "), "\n\n")

# 中位 3.3 -> 5 年
psi_5y <- log(0.5) / log(SS["5"])
d_5y <- 4 * c_0590 / log(psi_5y)^2
cat(sprintf("median 3.3 -> 5 years: psi_R = %.4f, d = %.1f\n",
            psi_5y, d_5y))
# 书中口径：psi 舍入到 0.78 再取 log
d_5y_book <- 4 * c_0590 / log(0.78)^2
cat(sprintf("  (book rounds psi to 0.78 first -> d = %.1f, 'around 680')\n\n",
            d_5y_book))

# ------------------------------------------------------------
# 3. 例 15.2 / 15.3 的算术（直接用书中印出的 Sbar）
# ------------------------------------------------------------
simpson <- function(sbar) 1 - (sbar[1] + 4 * sbar[2] + sbar[3]) / 6

cat("== Example 15.2: three scenarios ==\n")
scen <- list(
  "a=18, f=24" = c(0.76, 0.65, 0.54),
  "a=24, f=24" = c(0.76, 0.65, 0.50),
  "a=20, f=0"  = c(1.00, 0.82, 0.79)
)
for (nm in names(scen)) {
  P <- simpson(scen[[nm]])
  cat(sprintf("%-12s Sbar = %s -> P(death) = %.4f -> n = %.1f\n",
              nm, paste(scen[[nm]], collapse = "/"), P, 140 / P))
}
cat("\n")

# 例 15.3：tau = f + a/2 = 33
cat("== Example 15.3: approximate procedure ==\n")
tau <- 24 + 18 / 2
S_S_tau <- 0.57; S_N_tau <- 0.73
n_approx <- 2 * 140 / (2 - S_S_tau - S_N_tau)
cat(sprintf("tau = %.0f, S_S = %.2f, S_N = %.2f -> n = %.1f\n\n",
            tau, S_S_tau, S_N_tau, n_approx))

# ------------------------------------------------------------
# 4. 重建生存曲线
#    书中印出的 Sbar 锚点（例 15.2 与情景三）：
#      t = 0:  1.00
#      t = 10: 0.82
#      t = 20: 0.79
#      t = 24: 0.76
#      t = 33: 0.65
#      t = 36: 0.65
#      t = 42: 0.54
#      t = 48: 0.50
#    在 log(Sbar) 上分段线性插值；再由
#      Sbar = (S_S + S_S^psi)/2
#    用二分法反解 S_S。这样例 15.2 的三点必然落在锚点上。
# ------------------------------------------------------------
anch_t <- c(0, 10, 20, 24, 33, 36, 42, 48)
anch_s <- c(1.00, 0.82, 0.79, 0.76, 0.65, 0.65, 0.54, 0.50)
psi_fit <- psi_R   # 0.5729

ln_sbar <- function(t) {
  if (t <= 0) return(0)
  if (t >= 48) {
    # 末端斜率：用 24-48 段的 log 线性斜率外推
    sl <- (log(0.50) - log(0.76)) / (48 - 24)
    return(log(0.50) + sl * (t - 48))
  }
  i <- which(anch_t >= t)[1]
  f <- (t - anch_t[i - 1]) / (anch_t[i] - anch_t[i - 1])
  log(anch_s[i - 1]) + f * (log(anch_s[i]) - log(anch_s[i - 1]))
}
Sbar <- function(t) exp(ln_sbar(t))

sS <- function(sb) {
  # 解 (s + s^psi)/2 = sb，s in (0,1)
  uniroot(function(s) (s + s^psi_fit) / 2 - sb, c(0, 1), tol = 1e-10)$root
}
S_S <- function(t) sS(Sbar(t))
S_N <- function(t) S_S(t)^psi_fit

Pdeath <- function(a, f) {
  1 - (Sbar(f) + 4 * Sbar(0.5 * a + f) + Sbar(a + f)) / 6
}
n_req <- function(a, f, d = 140) d / Pdeath(a, f)

cat("== Reconstructed curve: check the book's anchors ==\n")
for (t in anch_t) {
  cat(sprintf("t=%2d  Sbar=%.3f  S_S=%.3f  S_N=%.3f\n",
              t, Sbar(t), S_S(t), S_N(t)))
}
cat("\n")

cat("== Example 15.2 reproduced from the reconstructed curve ==\n")
for (sc in list(c(18, 24), c(24, 24), c(20, 0))) {
  cat(sprintf("a=%2d f=%2d  P=%.4f  n=%.1f\n",
              sc[1], sc[2], Pdeath(sc[1], sc[2]), n_req(sc[1], sc[2])))
}
cat("\n")

# ------------------------------------------------------------
# 5. a x f 设计表
# ------------------------------------------------------------
a_grid <- c(6, 9, 12, 15, 18, 21, 24, 30, 36)
f_grid <- c(0, 6, 12, 18, 24, 30, 36)
design <- outer(a_grid, f_grid, Vectorize(function(a, f) {
  ceiling(n_req(a, f, 140))
}))
dimnames(design) <- list(a = a_grid, f = f_grid)
cat("== Design table: patients required for 140 deaths ==\n")
print(design)
cat("\n")

# ------------------------------------------------------------
# 6. 招募速率反解：ma >= n(a, f)
# ------------------------------------------------------------
cat("== Accrual period needed for a given recruitment rate (f = 24) ==\n")
for (m in c(15, 18, 22, 30)) {
  a <- NA
  for (aa in 1:120) {
    if (m * aa >= n_req(aa, 24, 140)) { a <- aa; break }
  }
  cat(sprintf("m = %2d/month -> a = %s months (n = %.0f, capacity = %d)\n",
              m, ifelse(is.na(a), ">120", a),
              n_req(a, 24, 140), m * a))
}
cat("\n")

# ------------------------------------------------------------
# 7. 功效复核：d = 133 与 d = 140
# ------------------------------------------------------------
power_at <- function(d, theta, alpha = 0.05) {
  # 由 V = d/4 反推：拒绝概率 = P(|N(theta V, V)| > z_{a/2} sqrt(V))
  V <- d / 4
  k <- qnorm(1 - alpha / 2) * sqrt(V)
  pnorm(-k, mean = theta * V, sd = sqrt(V)) +
    pnorm(k, mean = theta * V, sd = sqrt(V), lower.tail = FALSE)
}
cat("== Achieved power ==\n")
for (d in c(133, 140)) {
  cat(sprintf("d=%3d, theta=%.3f -> power = %.4f\n",
              d, theta_book, power_at(d, theta_book)))
}
cat(sprintf("d=133, theta=%.4f (unrounded psi) -> power = %.4f\n\n",
            theta_R, power_at(133, theta_R)))

# ------------------------------------------------------------
# 8. 设计层面的两个修正
# ------------------------------------------------------------
cat("== Design corrections ==\n")
# 8a. 不平衡分配 2:1 与 3:1
for (pi in c(0.5, 2/3, 0.75)) {
  d <- c_0590 / (pi * (1 - pi) * theta_book^2)
  cat(sprintf("allocation %s: d = %.1f\n",
              ifelse(pi == 0.5, "1:1",
              ifelse(abs(pi - 2/3) < 1e-9, "2:1", "3:1")), d))
}
cat("\n")

# 8b. 不依从稀释：theta_obs = (1-p) * theta_true
cat("== Non-compliance dilution (theta_obs = (1-p) theta) ==\n")
for (p in c(0.10, 0.20, 0.30)) {
  th <- (1 - p) * theta_book
  cat(sprintf("non-compliance %2.0f%%: d = %.1f\n",
              p * 100, 4 * c_0590 / th^2))
}
cat("\n")

# ------------------------------------------------------------
# 9. 会话信息（证明脚本实际运行）
# ------------------------------------------------------------
cat("== sessionInfo ==\n")
cat(R.version.string, "\n")
cat("platform:", R.version$platform, "\n")
cat("survival:", as.character(packageVersion("survival")), "\n")
