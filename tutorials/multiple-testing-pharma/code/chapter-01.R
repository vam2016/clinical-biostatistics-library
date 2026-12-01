# ============================================================
# Chapter 1 — Multiplicity Problems in Clinical Trials:
#              A Regulatory Perspective
# Huque & Röhmel, printed pp. 1–33 (PDF 16–48)
#
# 本脚本复算：
#   1. 表 1.1：共同主要终点试验的每组样本量
#      (alpha = 0.025 单侧, power = 80%, 等相关, 共同效应量)
#   2. 固定 n 时，共同主要终点的把握度随 rho 的变化
#   3. 1.2.6 节「20 次分析 -> I 类错误高达 64%」
#   4. 1.2.1 节示例 4 的 alpha 分配与 IUT 逻辑
#
# 运行环境：R 4.6.0。只使用 base R，不依赖 mvtnorm。
# 共同主要终点的把握度用一维积分精确计算（等相关结构），
# 避免 pmvnorm 的 Monte Carlo 误差。
# ============================================================

alpha <- 0.025          # 单侧
target_power <- 0.80
cval <- qnorm(1 - alpha)

# ---- 1. 共同主要终点的把握度 ------------------------------
# m 个共同主要终点，每个在 alpha 单侧检验；检验统计量
# Z_i ~ N(mu, 1)，两两相关 rho，共同效应量 delta。
# 每组 n 人时 mu = delta * sqrt(n/2)。
co_primary_power <- function(n, m, delta, rho) {
  mu <- delta * sqrt(n / 2)
  if (m == 1 || rho >= 1 - 1e-10) return(1 - pnorm(cval - mu))
  f <- function(z) {
    q <- 1 - pnorm((cval - mu - sqrt(rho) * z) / sqrt(1 - rho))
    q^m * dnorm(z)
  }
  integrate(f, lower = -Inf, upper = Inf,
            rel.tol = 1e-11, subdivisions = 500L)$value
}

# 给定 m, delta, rho，求达到 80% 把握度所需的每组样本量
n_required <- function(m, delta, rho) {
  f <- function(n) co_primary_power(n, m, delta, rho) - target_power
  uniroot(f, lower = 2, upper = 20000, tol = 1e-10)$root
}

# ---- 2. 表 1.1 -------------------------------------------
effects <- c(0.20, 0.25, 0.30, 0.40)
rhos <- c(0.0, 0.4, 0.8)

# 原书表 1.1（逐格转录，见印刷页 10 / PDF 25）
book <- list(
  `1` = c(393, 252, 175, 99),
  `2` = matrix(c(516, 497, 458,
                 330, 318, 293,
                 230, 221, 204,
                 129, 124, 115), nrow = 4, byrow = TRUE),
  `3` = matrix(c(586, 556, 494,
                 375, 356, 316,
                 261, 247, 220,
                 147, 139, 124), nrow = 4, byrow = TRUE),
  `4` = matrix(c(636, 597, 518,
                 407, 382, 332,
                 283, 266, 230,
                 159, 150, 130), nrow = 4, byrow = TRUE)
)

cat("表 1.1 复算（向上取整后的每组样本量）\n")
cat(sprintf("%-6s %-5s %-5s %-5s %-5s %-5s\n",
            "delta", "rho", "m=1", "m=2", "m=3", "m=4"))
n_cells <- 0L
n_exact <- 0L
n_off1 <- 0L
mismatch <- list()
for (i in seq_along(effects)) {
  d <- effects[i]
  for (j in seq_along(rhos)) {
    rho <- rhos[j]
    got <- integer(4)
    want <- integer(4)
    raw <- numeric(4)
    pw <- numeric(4)
    for (m in 1:4) {
      raw[m] <- n_required(m, d, rho)
      got[m] <- ceiling(raw[m] - 1e-9)
      want[m] <- if (m == 1) book[["1"]][i] else book[[as.character(m)]][i, j]
      pw[m] <- co_primary_power(want[m], m, d, rho)
      if (m > 1 || j == 1) {
        n_cells <- n_cells + 1L
        if (got[m] == want[m]) n_exact <- n_exact + 1L
        if (got[m] == want[m] + 1L) {
          n_off1 <- n_off1 + 1L
          mismatch[[length(mismatch) + 1L]] <-
            data.frame(delta = d, rho = rho, m = m, raw = raw[m],
                       ceil = got[m], book = want[m], power = pw[m])
        }
      }
    }
    cat(sprintf("%-6.2f %-5.1f %-5d %-5d %-5d %-5d\n",
                d, rho, got[1], got[2], got[3], got[4]))
  }
}
cat(sprintf("合计 %d 格：完全一致 %d 格，向上取整多 1 人 %d 格，其他差异 %d 格。\n",
            n_cells, n_exact, n_off1, n_cells - n_exact - n_off1))
if (length(mismatch)) {
  cat("差 1 的格子：\n")
  mm <- do.call(rbind, mismatch)
  for (k in seq_len(nrow(mm))) {
    cat(sprintf("  delta=%.2f, rho=%.1f, m=%d: 连续解 %.4f -> 向上取整 %d；原书 %d；原书 n 处把握度 %.5f\n",
                mm$delta[k], mm$rho[k], mm$m[k], mm$raw[k],
                mm$ceil[k], mm$book[k], mm$power[k]))
  }
}

# ---- 3. 固定 n=252 时，把握度随 rho 的变化 ----------------
cat("\n固定 n=252（delta=0.25 的单终点样本量）时，共同主要终点的把握度：\n")
for (m in 1:4) {
  cat(sprintf("m=%d: rho=0 -> %.4f; rho=0.4 -> %.4f; rho=0.8 -> %.4f; rho=1 -> %.4f\n",
              m,
              co_primary_power(252, m, 0.25, 0),
              co_primary_power(252, m, 0.25, 0.4),
              co_primary_power(252, m, 0.25, 0.8),
              co_primary_power(252, m, 0.25, 1 - 1e-10)))
}

# ---- 4. 20 次未经调整的分析 -------------------------------
cat("\n20 次独立分析、每次 alpha=0.05 时至少一次假阳性：\n")
p20 <- 1 - (1 - 0.05)^20
cat(sprintf("1 - 0.95^20 = %.6f（原书说「高达 64%%」）\n", p20))

# ---- 5. 示例 4 的 alpha 分配 ------------------------------
# 胜出准则：E1 显著，或 E2 与 E3 均显著。
# 原假设：H1 ∩ (H2 ∪ H3)。检验：H1 在 alpha1；H2、H3 各在
# alpha - alpha1 上检验，仅当两者都拒绝时拒绝 H2 ∪ H3。
# 第二个分支是 IUT，不是把 alpha - alpha1 再二分。
cat("\n示例 4：E1 或 (E2 且 E3)，alpha=0.05\n")
cat(sprintf("分配：E1 用 %.3f；第二分支（E2 且 E3）整体用 %.3f；其中 E2、E3 各用 %.3f；总上界 %.3f\n",
            0.025, 0.05 - 0.025, 0.05 - 0.025, 0.025 + (0.05 - 0.025)))
cat("注：E2、E3 各用 alpha-alpha1 仍能控制该分支，因为只有两者都拒绝才拒绝 H2∪H3；\n")
cat("    在 H2∪H3 下至少有一个原假设为真，拒绝两者必拒绝这个真原假设。\n")

# ---- 6. 对照：两个终点「至少一个显著」的样本量 -------------
# 胜出准则改为至少一个显著时，用 Bonferroni：每个终点 alpha/2。
# 把握度 = 1 - P(两个都不拒绝)，等相关下用一维积分。
any_power <- function(n, delta, rho) {
  mu <- delta * sqrt(n / 2)
  cc <- qnorm(1 - alpha / 2)
  if (rho >= 1 - 1e-10) return(1 - pnorm(cc - mu))
  f <- function(z) {
    q <- pnorm((cc - mu - sqrt(rho) * z) / sqrt(1 - rho))
    q^2 * dnorm(z)
  }
  1 - integrate(f, lower = -Inf, upper = Inf,
                rel.tol = 1e-11, subdivisions = 500L)$value
}
cat("\n对照：两个终点「至少一个显著」，每个用 alpha/2 = 0.0125（单侧）\n")
for (rho in c(0, 0.4, 0.8)) {
  rt <- uniroot(function(n) any_power(n, 0.25, rho) - target_power,
                lower = 2, upper = 20000, tol = 1e-10)$root
  cat(sprintf("rho=%.1f: n=%.3f（向上取整 %d）；n=252 处把握度 %.4f\n",
              rho, rt, ceiling(rt), any_power(252, 0.25, rho)))
}
cat("对照：单终点 80% 把握度所需 n = ",
    sprintf("%.3f", n_required(1, 0.25, 0)), "\n", sep = "")
