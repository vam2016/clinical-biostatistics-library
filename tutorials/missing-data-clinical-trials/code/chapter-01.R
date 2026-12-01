#!/usr/bin/env Rscript
# ============================================================
# 第 1 章　缺失数据的问题何在？
# 复算脚本：完成者分析、LOCF、BOCF、MAR 条件均值、δ 调整
#
# 数据来源说明：
#   原书没有公开帕金森病数据集的受试者级记录。本脚本按原书表 1.1
#   （印刷页 18）报告的完成率与各访视累计退出率，模拟一份教学构造
#   数据。模拟数据的个体轨迹【不是原书数据】，只能用来演示方法。
#
# 运行环境：R 4.6.0。本脚本只用 base R，不需要额外包。
# 实际运行日期：2026-10-20
# ============================================================

set.seed(2014)

# ---------- 1. 原书表 1.1 的累计退出率 ----------
# 访视 0..8 = 基线, 第 2,3,4,6,8,12,20,28 周
cum_placebo      <- c(0, .04, .09, .09, .19, .26, .30, .32, .32)
cum_experimental <- c(0, .07, .16, .21, .32, .39, .44, .44, .44)

cat("=== 表 1.1 转录核对 ===\n")
cat("安慰剂组完成率:", 1 - tail(cum_placebo, 1), " (原书 68%)\n")
cat("试验组完成率:  ", 1 - tail(cum_experimental, 1), " (原书 56%)\n\n")

# ---------- 2. 模拟一份单调缺失的纵向数据 ----------
# 生成机制（教学设定，不是原书的机制）：
#   y_ij = b_i + mu_j + sev * u_i + sigma * e_ij
#   u_i 是"易退出倾向"，同时驱动症状严重程度与退出风险。
# 这样退出就是信息性的：u 高的人症状重、也更容易走。
simulate_arm <- function(n, cum, mu, seed, tau = 4, sigma = 2.6, sev = 1.6) {
  set.seed(seed)
  J <- length(mu)
  rows <- vector("list", n)
  for (i in seq_len(n)) {
    b <- rnorm(1, 0, tau)
    u <- rnorm(1)
    q <- pnorm(u)                      # 倾向的分位，与 JS 端一致
    last <- J - 1                      # 默认完成者
    for (j in 2:J) {
      if (q < cum[j]) { last <- j - 1; break }
    }
    y <- rep(NA_real_, J)
    for (j in seq_len(J)) {
      val <- b + mu[j] + sev * u + sigma * rnorm(1)
      if (j - 1 <= last) y[j] <- val
    }
    rows[[i]] <- data.frame(id = i, y = I(list(y)))
  }
  do.call(rbind, rows)
}

mu_ctl <- c(0, -1.2, -2.0, -2.6, -3.0, -3.1, -2.9, -2.4, -1.8)
mu_exp <- c(0, -1.9, -3.2, -4.3, -5.1, -5.3, -5.1, -4.4, -3.5)

ctl <- simulate_arm(57, cum_placebo,      mu_ctl, seed = 2014)
exp <- simulate_arm(57, cum_experimental, mu_exp, seed = 2015)

last_visit <- function(y) {
  if (all(is.na(y))) return(0L)
  max(which(!is.na(y))) - 1L
}
ctl$last <- vapply(ctl$y, last_visit, integer(1))
exp$last <- vapply(exp$y, last_visit, integer(1))

cat("=== 模拟数据的完成情况（访视 8 = 第 28 周）===\n")
cat("安慰剂组完成:", sum(ctl$last == 8), "/ 57  (",
    round(mean(ctl$last == 8) * 100), "% )\n", sep = "")
cat("试验组完成:  ", sum(exp$last == 8), "/ 57  (",
    round(mean(exp$last == 8) * 100), "% )\n\n", sep = "")

# ---------- 3. 五种处理方式 ----------
J <- 9   # 访视 0..8，目标访视 = 9（R 的下标）
get <- function(y, j) y[j]

completers <- function(d, j) {
  v <- vapply(d$y, function(y) y[j], numeric(1))
  v[!is.na(v)]
}

locf <- function(d, j) {
  vapply(d$y, function(y) {
    obs <- which(!is.na(y[seq_len(j)]))
    if (!length(obs)) return(NA_real_)
    y[max(obs)]
  }, numeric(1))
}

bocf <- function(d, j) {
  vapply(d$y, function(y) if (is.na(y[j])) y[1] else y[j], numeric(1))
}

# MAR 条件均值：用完成者在目标访视的均值填补
mar_fill <- function(d, j) {
  comp <- completers(d, j)
  vapply(d$y, function(y) if (is.na(y[j])) mean(comp) else y[j], numeric(1))
}

# δ 调整：退出者（目标访视缺失）在 MAR 填补值上加 delta
delta_adjust <- function(d, j, delta) {
  comp <- completers(d, j)
  vapply(d$y, function(y) {
    if (is.na(y[j])) mean(comp) + delta else y[j]
  }, numeric(1))
}

summarise <- function(name, a, b) {
  tt <- t.test(a, b)                    # Welch
  data.frame(
    method = name,
    n_exp = length(a), n_ctl = length(b),
    mean_exp = mean(a), mean_ctl = mean(b),
    diff = mean(a) - mean(b),
    lo = tt$conf.int[1], hi = tt$conf.int[2],
    p = tt$p.value
  )
}

res <- rbind(
  summarise("完成者分析", completers(exp, J), completers(ctl, J)),
  summarise("LOCF",       locf(exp, J),       locf(ctl, J)),
  summarise("BOCF",       bocf(exp, J),       bocf(ctl, J)),
  summarise("MAR 条件均值", mar_fill(exp, J), mar_fill(ctl, J)),
  summarise("δ 调整 (δ=+4)", delta_adjust(exp, J, 4), delta_adjust(ctl, J, 0))
)

cat("=== 五种处理方式的第 28 周组间差（试验组 − 对照组）===\n")
cat("（负值 = 试验组 UPDRS 更低 = 更好）\n\n")
print(format(res, digits = 3), row.names = FALSE)

# ---------- 4. δ 扫描与临界点 ----------
cat("\n=== δ 扫描（只调试验组退出者）===\n")
deltas <- seq(-6, 8, by = 2)
sweep <- t(vapply(deltas, function(d) {
  a <- delta_adjust(exp, J, d)
  b <- delta_adjust(ctl, J, 0)
  tt <- t.test(a, b)
  c(delta = d, diff = mean(a) - mean(b),
    lo = tt$conf.int[1], hi = tt$conf.int[2], p = tt$p.value)
}, numeric(5)))
print(format(as.data.frame(sweep), digits = 3), row.names = FALSE)

# 二分法找临界点：CI 上界首次跨过 0
f_hi <- function(d) {
  tt <- t.test(delta_adjust(exp, J, d), delta_adjust(ctl, J, 0))
  tt$conf.int[2]
}
if (f_hi(-6) < 0 && f_hi(8) > 0) {
  tip <- uniroot(f_hi, c(-6, 8))$root
  cat("\n临界点 δ* =", round(tip, 3),
      "（此处 95% CI 上界 = 0，优效性结论首次不再成立）\n")
} else {
  cat("\n在整个 δ ∈ [-6, 8] 范围内，CI 上界未跨过 0。\n")
}

# ---------- 5. 与浏览器端 missing.js 的结果对照 ----------
cat("\n=== 对照说明 ===\n")
cat("浏览器端 missing.js 用相同的种子与生成机制（mulberry32 vs R 的 Mersenne-Twister），\n")
cat("两边的随机数流不同，因此具体数字不会逐位一致；\n")
cat("但五种方法之间的相对大小与临界点量级应当一致。\n")

# ---------- 6. 会话信息 ----------
cat("\n=== 运行环境 ===\n")
cat(R.version.string, "\n")
cat("base R only; no external packages required.\n")
