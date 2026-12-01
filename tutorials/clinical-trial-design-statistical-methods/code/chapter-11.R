# 第 11 章 三期临床试验的统计方法 —— 复现脚本
# 只用 R 基础包；固定种子；数据均为教学构造，非原书数据。
# 对应讲义：图 11.1（四旋钮）、图 11.2（CI 判据）、图 11.3（Delta 平方律）、
#           图 11.4（事件数）、练习 11.2 / 11.3 / 11.4 / 11.7 / 11.10。

cat("R:", R.version.string, "\n")
set.seed(20261211)

## ---- 1. 连续型样本量与四旋钮（图 11.1、练习 11.2） ----
n_cont <- function(delta, sigma = 10, alpha = 0.05, power = 0.8)
  2 * sigma^2 * (qnorm(1 - alpha / 2) + qnorm(power))^2 / delta^2
cat("\n[1] 连续型样本量（每组）\n")
cat("delta=5,sigma=10,alpha=.05,power=.80 -> n =", round(n_cont(5), 1), "\n")
cat("delta 减半 2.5 -> ", round(n_cont(2.5), 1), " (×",
    round(n_cont(2.5) / n_cont(5), 2), ")\n", sep = "")
cat("sigma 翻倍 20  -> ", round(n_cont(5, sigma = 20), 1), " (×",
    round(n_cont(5, sigma = 20) / n_cont(5), 2), ")\n", sep = "")
cat("alpha=.01     -> ", round(n_cont(5, alpha = 0.01), 1), " (×",
    round(n_cont(5, alpha = 0.01) / n_cont(5), 2), ")\n", sep = "")
cat("power=.95     -> ", round(n_cont(5, power = 0.95), 1), " (×",
    round(n_cont(5, power = 0.95) / n_cont(5), 2), ")\n", sep = "")

## ---- 2. 优效/非劣效/等效的 CI 判据与 Delta 平方律（图 11.2/11.3、练习 11.1/11.4） ----
cat("\n[2] 三类判据与 Delta 敏感性\n")
decide <- function(theta, se, D, alpha = 0.05) {
  z2 <- qnorm(1 - alpha / 2); z1 <- qnorm(1 - alpha)
  lo <- theta - z2 * se; hi <- theta + z2 * se
  c(lo = lo, hi = hi,
    superiority = as.integer(lo > 0),
    noninferiority = as.integer(theta - z1 * se > -D),
    equivalence = as.integer(theta - z1 * se > -D && theta + z1 * se < D))
}
for (cfg in list(c(0, 0.8, 1.5), c(0, 0.2, 1.5), c(2, 0.4, 1.5))) {
  r <- decide(cfg[1], cfg[2], cfg[3])
  cat("  theta=", cfg[1], " se=", cfg[2], " Delta=", cfg[3],
      ": CI=[", round(r["lo"], 2), ",", round(r["hi"], 2), "]",
      " 优效=", r["superiority"], " 非劣=", r["noninferiority"],
      " 等效=", r["equivalence"], "\n", sep = "")
}
n_ni <- function(D, theta1 = 0, sigma = 10, alpha = 0.025, power = 0.8)
  2 * sigma^2 * (qnorm(1 - alpha) + qnorm(power))^2 / (D + theta1)^2
cat("  非劣效 Delta=2, theta1=0 -> n/组 =", round(n_ni(2), 1), "\n")
cat("  非劣效 Delta=1, theta1=0 -> n/组 =", round(n_ni(1), 1),
    " (×", round(n_ni(1) / n_ni(2), 2), ")\n", sep = "")
cat("  非劣效 Delta=2, theta1=1 -> n/组 =", round(n_ni(2, 1), 1), "\n")

## ---- 3. 二分类样本量：正态近似 / arcsine / 精确（练习 11.7） ----
pC <- 0.2; pT <- 0.4; alpha <- 0.05; power <- 0.8
pbar <- (pC + pT) / 2
n_norm <- (qnorm(1 - alpha / 2) * sqrt(2 * pbar * (1 - pbar)) +
           qnorm(power) * sqrt(pC * (1 - pC) + pT * (1 - pT)))^2 / (pT - pC)^2
h <- function(p) 2 * asin(sqrt(p))
n_arc <- 2 * (qnorm(1 - alpha / 2) + qnorm(power))^2 / (h(pT) - h(pC))^2
cat("\n[3] 二分类样本量（pC=0.2, pT=0.4）\n")
cat("  正态近似 n/组 =", round(n_norm, 1), "\n")
cat("  arcsine   n/组 =", round(n_arc, 1), "\n")
cat("  差 =", round(n_arc - n_norm, 1),
    "（率靠近 0/1 时近似差异更大，须说明用了哪个）\n")
# 用模拟看两种 n 下的实际功效（教学构造）
sim_power <- function(n, pC, pT, R = 20000) {
  x <- rbinom(R, n, pC); y <- rbinom(R, n, pT)
  ph1 <- (x + y) / (2 * n)
  z <- (y / n - x / n) / sqrt(ph1 * (1 - ph1) * 2 / n)
  mean(z > qnorm(1 - alpha / 2))
}
cat("  正态近似 n=", ceiling(n_norm), " 模拟功效 =",
    round(sim_power(ceiling(n_norm), pC, pT), 3), "\n", sep = "")
cat("  arcsine   n=", ceiling(n_arc), " 模拟功效 =",
    round(sim_power(ceiling(n_arc), pC, pT), 3), "\n", sep = "")

## ---- 4. 生存终点事件数与入组人数（图 11.4、练习 11.3） ----
D_fun <- function(HR, alpha = 0.05, power = 0.8)
  4 * (qnorm(1 - alpha / 2) + qnorm(power))^2 / log(HR)^2
cat("\n[4] 生存终点（1-beta=0.8）\n")
for (hr in c(0.6, 0.75, 0.9, 0.95)) cat("  HR=", hr, " -> D =",
    round(D_fun(hr), 1), "\n", sep = "")
cat("  HR=0.75, 事件率 0.6 -> 入组 n =", round(D_fun(0.75) / 0.6, 1),
    "；事件率 1.0 -> n =", round(D_fun(0.75), 1), "（D 不变）\n", sep = "")

## ---- 5. 公式样本量 vs 模拟功效（练习 11.10） ----
cat("\n[5] sigma 不确定性对功效的影响\n")
n0 <- ceiling(n_cont(5, sigma = 10))
for (s in c(8, 10, 12, 14)) {
  R <- 20000
  a <- replicate(R, {
    yt <- rnorm(n0, 5, s); yc <- rnorm(n0, 0, s)
    t.test(yt, yc)$p.value
  })
  cat("  n=", n0, " 真 sigma=", s, " -> 模拟功效 =",
      round(mean(a < 0.05), 3), "\n", sep = "")
}

## ---- 6. 非中心 t 精确样本量（例题 11.2） ----
cat("\n[6] 非中心 t 精确样本量（delta=5, sd=10, 双侧 alpha=.05, power=.80）\n")
pt <- power.t.test(delta = 5, sd = 10, sig.level = 0.05, power = 0.8,
                   type = "two.sample", alternative = "two.sided")
cat("  每组 n =", ceiling(pt$n), "（正态近似", round(n_cont(5), 1), "）\n")

## ---- 7. 不等分配 r=2（例题 11.3） ----
cat("\n[7] 不等分配 r=n1/n2=2（sigma=10, delta=5）\n")
r <- 2
n2 <- (1 + 1 / r) * 100 * (qnorm(0.975) + qnorm(0.8))^2 / 25
cat("  n2 =", round(n2, 2), " n1 =", round(r * n2, 2),
    " 总 =", round((1 + r) * n2, 2), "（等分配总 =", round(2 * n_cont(5), 1), "）\n")

## ---- 8. 等效试验（例题 11.7） ----
cat("\n[8] 等效试验（deltaE=2, sigma=10, 单侧 alpha=.025, power=.80）\n")
n_eq <- 4 * 100 * (qnorm(0.975) + qnorm(0.90))^2 / 4
cat("  总 n =", round(n_eq, 1), "，每组 =", round(n_eq / 2, 1),
    "（非劣效 Delta=2 每组 =", round(n_ni(2), 1), "）\n")

## ---- 9. 二分类合并 vs 单独方差（例题 11.4） ----
cat("\n[9] 二分类合并/单独方差（pC=0.2, pT=0.4）\n")
n_pool <- 2 / (pT - pC)^2 * (qnorm(0.975) * sqrt(2 * pbar * (1 - pbar)) +
  qnorm(0.8) * sqrt(pC * (1 - pC) + pT * (1 - pT)))^2
n_unpool <- 2 * (qnorm(0.975) + qnorm(0.8))^2 / (pT - pC)^2 *
  (pC * (1 - pC) + pT * (1 - pT))
cat("  合并方差 总 n =", round(n_pool, 1), "（每组", round(n_pool / 2, 1),
    "）；单独方差 总 n =", round(n_unpool, 1), "（每组", round(n_unpool / 2, 1), "）\n")

## ---- 10. ITT/PP/AT/IV 数值例（例题 11.6） ----
cat("\n[10] ITT/PP/AT/IV（教学构造）\n")
itt <- 0.50 - 0.24
pp  <- 48 / 80 - 16 / 80
at  <- 56 / 100 - 18 / 100
iv  <- itt / (0.8 - 0.2)
cat("  ITT =", itt, " PP =", pp, " AT =", at, " IV =", round(iv, 3), "\n")

cat("\n完成。\n")
