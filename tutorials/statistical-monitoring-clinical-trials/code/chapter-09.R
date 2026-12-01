# ============================================================
# 第 9 章 安全性监测
# 复算书中可复现的数值，并为教学图 9.1 生成边界数据。
# 运行：Rscript code/chapter-09.R
# 依赖：mvtnorm
# ============================================================

suppressPackageStartupMessages(library(mvtnorm))

S <- function(t) outer(t, t, function(a, b) sqrt(pmin(a, b) / pmax(a, b)))
alg <- mvtnorm::GenzBretz(abseps = 1e-10, releps = 1e-10, maxpts = 4e6)

# ------------------------------------------------------------
# 9.5.1 脓毒症试验：样本量
# 对照 24%，治疗 18%，单侧 alpha=.025，power=.90
# ------------------------------------------------------------
n2 <- function(p1, p2, alpha = .025, power = .90) {
  za <- qnorm(1 - alpha)
  zb <- qnorm(power)
  (za + zb)^2 * (p1 * (1 - p1) + p2 * (1 - p2)) / (p1 - p2)^2
}
cat("== 9.5.1 样本量（24% vs 18%）==\n")
cat("每组需要:", round(n2(.24, .18), 1), "，书中取约 1000\n\n")

# ------------------------------------------------------------
# 9.5.1 五次查看的边界
# 信息分数 .2, .4, .6, .8, 1；每次查看新增 400 例（每组 200）
# ------------------------------------------------------------
tt <- c(.2, .4, .6, .8, 1)

obf_spend <- function(t, alpha = .025) {
  2 * (1 - pnorm(qnorm(1 - alpha / 2) / sqrt(t)))
}

# 给定累积消耗，逐次反解边界
solve_bounds <- function(tt, spend, alpha = .025) {
  cum <- spend(tt)
  inc <- diff(c(0, cum))
  b <- numeric(length(tt))
  prev <- numeric(0)
  for (j in seq_along(tt)) {
    f <- function(x) {
      if (j == 1) return(pnorm(x) - (1 - inc[1]))
      pmvnorm(upper = c(prev, x), corr = S(tt[1:j]), algorithm = alg)[1] -
        (1 - cum[j])
    }
    b[j] <- uniroot(f, c(1, 8), tol = 1e-10)$root
    prev <- c(prev, b[j])
  }
  b
}

ob <- solve_bounds(tt, obf_spend)
cat("== 9.5.1 OBF 单侧 .025 边界 ==\n")
cat("累积消耗:", sprintf("%.8f", obf_spend(tt)), "\n")
cat("边界:", sprintf("%.4f", ob), "\n\n")

# Pocock 常数边界：五次查看，单侧 .025 与 .05
pocock_const <- function(k, alpha, tt) {
  f <- function(c) {
    1 - mvtnorm::pmvnorm(upper = rep(c, k), corr = S(tt), algorithm = alg)[1] - alpha
  }
  uniroot(f, c(1, 5), tol = 1e-10)$root
}
poc25 <- pocock_const(5, .025, tt)
poc05 <- pocock_const(5, .05, tt)
cat("== 9.5.1 Pocock 常数边界 ==\n")
cat("单侧 .025:", sprintf("%.4f", poc25), "；单侧 .05:", sprintf("%.4f", poc05), "\n\n")

# t^1.5 消耗：alpha*(t) = alpha t^1.5，单侧 .05
t15_spend <- function(t, alpha = .05) alpha * t^1.5
b15 <- solve_bounds(tt, t15_spend, .05)
cat("== 9.5.1 t^1.5 单侧 .05 边界 ==\n")
cat("累积消耗:", sprintf("%.6f", t15_spend(tt)), "\n")
cat("边界:", sprintf("%.4f", b15), "\n\n")

# ------------------------------------------------------------
# 9.5.1 把 z 边界翻译成治疗组事件率
# 对照率 pc，每组累计 n；用合并比例估计标准误
# ------------------------------------------------------------
ptr <- function(z, pc, n) {
  f <- function(pt) {
    pbar <- (pc + pt) / 2
    se <- sqrt(2 * pbar * (1 - pbar) / n)
    (pc - pt) / se - z
  }
  uniroot(f, c(1e-8, .999), tol = 1e-12)$root
}

cat("== 9.5.1 第一次查看（对照组 .20，每组 200）==\n")
cat("OBF 疗效上界 4.877 -> 治疗组率", sprintf("%.4f", ptr(ob[1], .20, 200)), "\n")
cat("OBF 对称安全下界 -4.877 -> 治疗组率", sprintf("%.4f", ptr(-ob[1], .20, 200)), "\n")
cat("Pocock .025 -2.413 ->", sprintf("%.4f", ptr(-poc25, .20, 200)), "\n")
cat("Pocock .05  -2.122 ->", sprintf("%.4f", ptr(-poc05, .20, 200)), "\n")
cat("t^1.5 .05  -2.614 ->", sprintf("%.4f", ptr(-b15[1], .20, 200)), "\n\n")

cat("== 9.5.1 第五次查看（对照组 .20，每组 1000）==\n")
cat("OBF 疗效上界 2.031 -> 治疗组率", sprintf("%.4f", ptr(ob[5], .20, 1000)), "\n")
cat("OBF 对称安全下界 -2.031 ->", sprintf("%.4f", ptr(-ob[5], .20, 1000)), "\n")
cat("Pocock .025 -2.413 ->", sprintf("%.4f", ptr(-poc25, .20, 1000)), "\n")
cat("Pocock .05  -2.122 ->", sprintf("%.4f", ptr(-poc05, .20, 1000)), "\n")
cat("t^1.5 .05  -1.852 ->", sprintf("%.4f", ptr(-b15[5], .20, 1000)), "\n\n")

# 各次查看的完整翻译表
cat("== 9.5.1 各次查看的边界与治疗组率 ==\n")
tab <- data.frame(
  look = 1:5,
  t = tt,
  n_per_group = 200 * (1:5),
  OBF_eff = ob,
  OBF_safety = -ob,
  OBF_rate = sapply(1:5, function(j) ptr(-ob[j], .20, 200 * j)),
  Poc25_z = -poc25,
  Poc25_rate = sapply(1:5, function(j) ptr(-poc25, .20, 200 * j)),
  t15_z = -b15,
  t15_rate = sapply(1:5, function(j) ptr(-b15[j], .20, 200 * j))
)
print(tab, digits = 4, row.names = FALSE)
cat("\n")

# ------------------------------------------------------------
# 9.2 表 9.1：由 HR 与 95% CI 反算 z 与 p
# ------------------------------------------------------------
cat("== 9.2 表 9.1 的 HR/CI 反算 ==\n")
hr  <- c(6.1, 3.8, 3.4, 3.4, 2.3, 1.9)
lo  <- c(.7, 1.3, 1.4, 1.4, 1.1, 1.0)
hi  <- c(50.3, 11.5, 8.5, 7.8, 4.7, 3.3)
se  <- (log(hi) - log(lo)) / (2 * 1.96)
z   <- log(hr) / se
p   <- 2 * (1 - pnorm(abs(z)))
print(data.frame(hr, lo, hi, se = round(se, 4), z = round(z, 3),
                 p = round(p, 4)), row.names = FALSE)
cat("\n")

# ------------------------------------------------------------
# 9.5.3 5 比 0 的卒中
# 每组 1000，Fisher 精确检验
# ------------------------------------------------------------
cat("== 9.5.3 5 比 0 ==\n")
m <- matrix(c(5, 0, 995, 1000), nrow = 2, byrow = TRUE)
ft <- fisher.test(m)
cat("双侧 p:", sprintf("%.5f", ft$p.value), "\n")
cat("OR 95% CI:", sprintf("%.3f", ft$conf.int[1]), "to", ft$conf.int[2], "\n")
cat("单侧 p（治疗组更多）:", sprintf("%.5f", ft$p.value / 2), "\n\n")

# ------------------------------------------------------------
# 9.5.2 20 比 8 的死亡：p 随每组例数变化
# ------------------------------------------------------------
cat("== 9.5.2 20 比 8 的 Fisher p ==\n")
for (n in c(100, 114, 150, 200, 300)) {
  pv <- fisher.test(matrix(c(20, 8, n - 20, n - 8), nrow = 2, byrow = TRUE))$p.value
  cat("每组 n =", n, " p =", sprintf("%.4f", pv), "\n")
}
cat("\n")

# ------------------------------------------------------------
# 9.6 教学模型：分层金字塔的效能先升后降
# 每个人独立发生 A1..A6；治疗组按 rr 放大各层概率。
# n=600/组，双侧 alpha=.05。不是书中的数据。
# ------------------------------------------------------------
cat("== 9.6 分层金字塔的教学模型 ==\n")
p  <- c(.004, .006, .010, .020, .030, .040)
rr <- c(3.0, 2.2, 1.7, 1.3, 1.1, 1.0)
n  <- 600
pc <- 1 - cumprod(1 - p)
pt <- 1 - cumprod(1 - p * rr)
pbar <- (pc + pt) / 2
z <- (pt - pc) / sqrt(2 * pbar * (1 - pbar) / n)
pow <- pnorm(z - qnorm(.975))
print(data.frame(
  level = 1:6,
  p_control = round(pc, 4),
  p_trt = round(pt, 4),
  n_control = round(n * pc, 1),
  n_trt = round(n * pt, 1),
  RR = round(pt / pc, 2),
  z = round(z, 2),
  power = round(pow, 3)
), row.names = FALSE)
cat("\n")

cat("完成。\n")
