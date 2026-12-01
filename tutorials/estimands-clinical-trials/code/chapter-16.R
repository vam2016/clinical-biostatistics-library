# 第 16 章　二元终点
# 复算：表 16.2 的可合并性、表 16.3 的卡方 p 值、图 16.1 型转折点矩阵
# 仅用 base R。运行环境：R 4.6.0 (2026-04-24)。

# ---------------------------------------------------------------
# 1. 表 16.2：两个亚组与全人群的 RR / OR
# ---------------------------------------------------------------
# 亚组 c+：E 0.8/100，P 0.6/100；亚组 c-：E 0.4/100，P 0.2/100
# 全人群：E 0.6/200，P 0.4/200（两个亚组各 100 人，等权混合）
rr <- function(pe, pp) pe / pp
or <- function(pe, pp) (pe / (1 - pe)) / (pp / (1 - pp))

rr_cp <- rr(0.8, 0.6); rr_cm <- rr(0.4, 0.2); rr_all <- rr(0.6, 0.4)
or_cp <- or(0.8, 0.6); or_cm <- or(0.4, 0.2); or_all <- or(0.6, 0.4)

cat("== 表 16.2 ==\n")
cat(sprintf("RR_c+ = %.4f (= 8/6 = %.4f)\n", rr_cp, 8 / 6))
cat(sprintf("RR_c- = %.4f (= 12/6 = %.4f)\n", rr_cm, 12 / 6))
cat(sprintf("RR    = %.4f (= 9/6 = %.4f)   区间 [%.4f, %.4f] 在区间内: %s\n",
            rr_all, 9 / 6, min(rr_cp, rr_cm), max(rr_cp, rr_cm),
            rr_all >= min(rr_cp, rr_cm) && rr_all <= max(rr_cp, rr_cm)))
cat(sprintf("OR_c+ = %.4f (= 32/12 = %.4f)\n", or_cp, 32 / 12))
cat(sprintf("OR_c- = %.4f (= 32/12 = %.4f)\n", or_cm, 32 / 12))
cat(sprintf("OR    = %.4f (= 27/12 = %.4f)   区间 [%.4f, %.4f] 在区间内: %s\n",
            or_all, 27 / 12, min(or_cp, or_cm), max(or_cp, or_cm),
            or_all >= min(or_cp, or_cm) && or_all <= max(or_cp, or_cm)))

# 两种权重：患病率权重与风险权重
w_prev <- c(0.5, 0.5)
w_risk <- c(0.5 * 0.6, 0.5 * 0.2) / 0.4     # P(c) * P(placebo risk in c) / P(placebo risk)
cat("\n== 加权平均用的是哪套权重 ==\n")
cat(sprintf("RD 用患病率权重: %.4f + %.4f = %.4f（真实边际 RD %.4f）\n",
            w_prev[1] * 0.2, w_prev[2] * 0.2, sum(w_prev * c(0.2, 0.2)), 0.6 - 0.4))
cat(sprintf("RR 用患病率权重: %.4f（不等于边际 RR %.4f）\n",
            sum(w_prev * c(rr_cp, rr_cm)), rr_all))
cat(sprintf("RR 用风险权重:   %.4f（等于边际 RR %.4f）\n",
            sum(w_risk * c(rr_cp, rr_cm)), rr_all))
cat(sprintf("OR 两种权重都不是: %.4f / %.4f，边际 OR %.4f\n",
            sum(w_prev * c(or_cp, or_cm)), sum(w_risk * c(or_cp, or_cm)), or_all))

# ---------------------------------------------------------------
# 2. 表 16.3：FDA 评审员的部分填补结果
# ---------------------------------------------------------------
cat("\n== 表 16.3 的卡方检验（无连续性校正）==\n")
chisq_p <- function(a, n1, c, n0) {
  tab <- matrix(c(a, n1 - a, c, n0 - c), nrow = 2, byrow = TRUE)
  chisq.test(tab, correct = FALSE)$p.value
}
p_mtx <- chisq_p(165, 220, 118, 210)   # Adalimumab+MTX vs MTX
p_ada <- chisq_p(165, 220, 113, 225)   # Adalimumab+MTX vs Adalimumab
cat(sprintf("Adalimumab+MTX vs MTX:        p = %.3e（表中 <0.0001）\n", p_mtx))
cat(sprintf("Adalimumab+MTX vs Adalimumab: p = %.3e（表中 <0.0001）\n", p_ada))
cat(sprintf("应答率: MTX %.1f%%   Adalimumab %.1f%%   Adalimumab+MTX %.1f%%\n",
            100 * 118 / 210, 100 * 113 / 225, 100 * 165 / 220))

# ---------------------------------------------------------------
# 3. 转折点矩阵：11 x 8（对照缺失 10 个、试验缺失 7 个）
# ---------------------------------------------------------------
# i = 对照缺失中被填补为应答的数目（0..10）
# j = 试验缺失中被填补为应答的数目（0..7）
# 每组观察人数固定为 n；观察应答数 r0 / r1
tip_matrix <- function(r0, r1, m0, m1, n = 100, sided = c("two", "one")) {
  sided <- match.arg(sided)
  P <- matrix(NA_real_, nrow = m0 + 1, ncol = m1 + 1)
  for (i in 0:m0) for (j in 0:m1) {
    a <- r1 + j; c <- r0 + i
    tab <- matrix(c(a, n - a, c, n - c), nrow = 2, byrow = TRUE)
    P[i + 1, j + 1] <- if (sided == "two") {
      chisq.test(tab, correct = FALSE)$p.value
    } else {
      prop.test(c(a, c), c(n, n), alternative = "greater", correct = FALSE)$p.value
    }
  }
  P
}

report <- function(P, m0, m1, label) {
  cat("\n--", label, "--\n")
  sig <- sum(P < 0.05)
  cat(sprintf("显著比例: %d / %d = %.3f\n", sig, length(P), sig / length(P)))
  tips <- sapply(1:(m1 + 1), function(j) {
    w <- which(P[, j] >= 0.05)
    if (length(w)) w[1] - 1 else NA
  })
  cat("各列转折点 i:", paste(ifelse(is.na(tips), "-", tips), collapse = ","), "\n")
  revs <- 0
  for (j in 1:(m1 + 1)) {
    t <- tips[j]
    if (!is.na(t) && t < m0) {
      for (i in (t + 1):m0) if (P[i + 1, j] < 0.05) revs <- revs + 1
    }
  }
  cat("非显著之后重新显著的格子数:", revs, "\n")
  invisible(list(sig = sig, tips = tips, revs = revs))
}

P1 <- tip_matrix(40, 54, 10, 7)
report(P1, 10, 7, "默认：对照 40/100，试验 54/100，缺失 10 / 7（双侧卡方）")
cat("第 1 列（j = 0）的 p 值:", paste(sprintf("%.3f", P1[, 1]), collapse = " "), "\n")

P2 <- tip_matrix(40, 54, 10, 7, sided = "one")
report(P2, 10, 7, "同一批数据，单侧检验")

# 反超：对照的缺失被大量填补为应答后，对照组反而更好
P3 <- tip_matrix(84, 89, 15, 4)
report(P3, 15, 4, "反超：对照 84/100，试验 89/100，缺失 15 / 4（双侧卡方）")
cat("第 5 列（j = 4）的 p 值:", paste(sprintf("%.3f", P3[, 5]), collapse = " "), "\n")
cat(sprintf("j = 4, i = 0 : 试验 %d vs 对照 %d，p = %.4f\n", 89 + 4, 84, P3[1, 5]))
cat(sprintf("j = 4, i = 15: 试验 %d vs 对照 %d，p = %.4f\n", 89 + 4, 84 + 15, P3[16, 5]))

P4 <- tip_matrix(84, 89, 15, 4, sided = "one")
report(P4, 15, 4, "同一反超设定，单侧检验")

# ---------------------------------------------------------------
# 4. 随机扫描：边际 RR / OR 落在亚组区间之外有多常见
# ---------------------------------------------------------------
set.seed(20261020)
rr_out <- 0; or_out <- 0; or_above <- 0; or_below <- 0; B <- 20000
for (b in 1:B) {
  a1 <- runif(1, 0.02, 0.98); b1 <- runif(1, 0.02, 0.98)
  a0 <- runif(1, 0.02, 0.98); b0 <- runif(1, 0.02, 0.98)
  w  <- runif(1, 0.05, 0.95)
  pe <- w * a1 + (1 - w) * a0
  pp <- w * b1 + (1 - w) * b0
  rr_s <- c(rr(a1, b1), rr(a0, b0)); or_s <- c(or(a1, b1), or(a0, b0))
  if (rr(pe, pp) < min(rr_s) || rr(pe, pp) > max(rr_s)) rr_out <- rr_out + 1
  if (or(pe, pp) < min(or_s)) { or_out <- or_out + 1; or_below <- or_below + 1 }
  if (or(pe, pp) > max(or_s)) { or_out <- or_out + 1; or_above <- or_above + 1 }
}
cat(sprintf("\n== 随机扫描 %d 组参数（两个亚组、一个混合人群）==\n", B))
cat(sprintf("边际 RR 落在两个亚组 RR 区间之外: %d 次 (%.3f%%)\n", rr_out, 100 * rr_out / B))
cat(sprintf("边际 OR 落在两个亚组 OR 区间之外: %d 次 (%.3f%%)，其中低于下界 %d 次、高于上界 %d 次\n",
            or_out, 100 * or_out / B, or_below, or_above))

# ---------------------------------------------------------------
# 5. 非单调扫描：双侧卡方下，重新显著的格子偏向哪一边
# ---------------------------------------------------------------
chi_p <- function(a, b, c, d) {
  n <- a + b + c + d
  den <- (a + b) * (c + d) * (a + c) * (b + d)
  if (den == 0) return(1)
  pchisq(n * (a * d - b * c)^2 / den, df = 1, lower.tail = FALSE)
}
rev_fav <- 0; rev_against <- 0; cases <- 0; cases_with_rev <- 0
for (r0 in 0:90) for (r1 in (r0 + 1):min(99, r0 + 40)) {
  cases <- cases + 1
  P <- outer(0:10, 0:7, Vectorize(function(i, j) chi_p(r1 + j, 100 - r1 - j, r0 + i, 100 - r0 - i)))
  has_rev <- FALSE
  for (j in 1:8) {
    w <- which(P[, j] >= 0.05)
    if (!length(w)) next
    t <- w[1]
    if (t < 11) for (i in (t + 1):11) {
      if (P[i, j] < 0.05) {
        has_rev <- TRUE
        if ((r1 + j - 1) > (r0 + i - 1)) rev_fav <- rev_fav + 1 else rev_against <- rev_against + 1
      }
    }
  }
  if (has_rev) cases_with_rev <- cases_with_rev + 1
}
cat(sprintf("\n== 非单调扫描：%d 组参数（试验组观察应答不低于对照）==\n", cases))
cat(sprintf("出现重新显著的参数组: %d；重新显著格子中试验组更优 %d 个、对照组更优 %d 个\n",
            cases_with_rev, rev_fav, rev_against))
