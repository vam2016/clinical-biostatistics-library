# 第 1 章 统计学基础 —— 复现脚本
# 只用 R 基础包；固定种子；数据均为教学构造，非原书数据。
# 对应讲义：图 1.2（CLT 与 Cauchy 失效）、图 1.3（MLE 与区间）、练习 1.3 / 1.7、1.6.2。

cat("R:", R.version.string, "\n")
set.seed(20261201)

## ---- 1. 二项 MLE 与标准误（练习 1.7、图 1.3） ----
n <- 50; x <- 8
phat <- x / n
se <- sqrt(phat * (1 - phat) / n)
z <- qnorm(0.975)
wald <- c(phat - z * se, phat + z * se)
cat("\n[1] 二项 MLE\n")
cat("n =", n, "x =", x, "phat =", round(phat, 4), "se =", round(se, 4), "\n")
cat("95% Wald CI = [", round(wald[1], 5), ", ", round(wald[2], 5), "]\n", sep = "")
# Clopper-Pearson 精确区间（基础 qbeta）
cp <- c(if (x == 0) 0 else qbeta(0.025, x, n - x + 1),
        if (x == n) 1 else qbeta(0.975, x + 1, n - x))
cat("95% Clopper-Pearson CI = [", round(cp[1], 5), ", ", round(cp[2], 5), "]\n", sep = "")

## ---- 2. Delta 方法：logit(phat) 的近似方差（练习 1.3） ----
n2 <- 100; p2 <- 0.2
var_logit <- 1 / (p2 * (1 - p2) * n2)
cat("\n[2] Delta 方法 logit(phat)\n")
cat("p =", p2, "n =", n2, " Var(logit) ~", round(var_logit, 5),
    " SE ~", round(sqrt(var_logit), 5), "\n")
# 蒙特卡洛核对（排除边界）
B <- 200000
xs <- rbinom(B, n2, p2) / n2
ok <- xs > 0 & xs < 1
lg <- log(xs[ok] / (1 - xs[ok]))
cat("模拟 logit 方差 =", round(var(lg), 5), "（Delta 近似", round(var_logit, 5), "）\n")

## ---- 3. 已知 sigma 的正态均值 95% 区间覆盖率（1.6.2） ----
mu <- 0; sigma <- 1; nn <- 25; reps <- 20000
xb <- replicate(reps, mean(rnorm(nn, mu, sigma)))
lo <- xb - z * sigma / sqrt(nn)
hi <- xb + z * sigma / sqrt(nn)
cover <- mean(lo <= mu & mu <= hi)
cat("\n[3] 正态均值 95% 区间覆盖率\n")
cat("n =", nn, "reps =", reps, "覆盖率 =", round(cover, 4),
    " MC 标准误 =", round(sqrt(cover * (1 - cover) / reps), 4), "\n")

## ---- 4. CLT 收敛：指数 / 均匀总体标准化均值的均值与方差 ----
clt_stat <- function(n, rfun, mu, sigma, reps = 20000) {
  v <- replicate(reps, sqrt(n) * (mean(rfun(n)) - mu) / sigma)
  c(mean = mean(v), var = var(v), p_out = mean(abs(v) > 1.96))
}
cat("\n[4] CLT：标准化均值应与 N(0,1) 接近（均值~0，方差~1，|Z|>1.96 约 0.05）\n")
for (nn in c(1, 5, 30)) {
  e <- clt_stat(nn, function(k) rexp(k, 1), 1, 1)
  u <- clt_stat(nn, function(k) runif(k, 0, 1), 0.5, sqrt(1 / 12))
  cat(sprintf("  n=%2d  指数: mean=%+.3f var=%.3f tail=%.3f | 均匀: mean=%+.3f var=%.3f tail=%.3f\n",
              nn, e[1], e[2], e[3], u[1], u[2], u[3]))
}

## ---- 5. CLT 失效：Cauchy 总体，样本均值不收敛 ----
cat("\n[5] Cauchy（无方差）：样本均值随 n 仍重尾\n")
for (nn in c(1, 10, 100)) {
  cm <- replicate(5000, mean(rcauchy(nn)))
  cat(sprintf("  n=%3d  中位数=%.3f  IQR=%.3f  |mean|>10 比例=%.3f\n",
              nn, median(cm), IQR(cm), mean(abs(cm) > 10)))
}
cat("  对照：正态分布 n=100 时 |mean|>10 比例应为 0.000\n")

## ---- 6. Wald 区间在边界失效（x=0） ----
cat("\n[6] 边界：x=0, n=20\n")
n3 <- 20; p0 <- 0 / n3; se0 <- sqrt(p0 * (1 - p0) / n3)
cat("phat =", p0, "se =", se0, " Wald CI 退化为 [",
    p0 - z * se0, ", ", p0 + z * se0, "]\n", sep = "")
cp0 <- c(0, qbeta(0.975, 1, n3))
cat("Clopper-Pearson 仍为 [", cp0[1], ", ", round(cp0[2], 4), "]\n", sep = "")

cat("\n完成。\n")
