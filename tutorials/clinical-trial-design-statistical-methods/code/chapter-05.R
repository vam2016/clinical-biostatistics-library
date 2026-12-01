# 第 5 章 临床试验的简介及相关概念 —— 复现脚本
# 只用 R 基础包；固定种子；数据均为教学构造，非原书数据。
# 对应讲义：图 5.1（样本量四旋钮）、图 5.2（罕见不良事件检出）、
#           练习 5.2 / 5.3 / 5.6 / 5.7。

cat("R:", R.version.string, "\n")
set.seed(20261205)

## ---- 1. 连续终点样本量公式与四旋钮（图 5.1、练习 5.2 / 5.6） ----
nfun <- function(delta, sigma, alpha, power) {
  z1 <- qnorm(1 - alpha / 2); z2 <- qnorm(power)
  2 * sigma^2 * (z1 + z2)^2 / delta^2
}
cat("\n[1] 连续终点样本量\n")
cat("delta=5, sigma=10, alpha=0.05, power=0.80 -> n/组 =",
    round(nfun(5, 10, 0.05, 0.80), 2), "\n")
cat("delta 减半 2.5 -> n/组 =", round(nfun(2.5, 10, 0.05, 0.80), 2),
    " (约 4 倍)\n")
cat("sigma 翻倍 20 -> n/组 =", round(nfun(5, 20, 0.05, 0.80), 2),
    " (约 4 倍)\n")
cat("alpha=0.01 -> n/组 =", round(nfun(5, 10, 0.01, 0.80), 2), "\n")
cat("power=0.95 -> n/组 =", round(nfun(5, 10, 0.05, 0.95), 2), "\n")

## ---- 2. 罕见不良事件检出概率与 95% 所需人数（图 5.2、练习 5.3 / 5.7） ----
p <- 1 / 5000
detect <- function(n) 1 - (1 - p)^n
n95 <- ceiling(log(0.05) / log(1 - p))
cat("\n[2] 四期监测 p = 1/5000\n")
cat("n=3000 检出概率 =", round(detect(3000), 4), "\n")
cat("n=10000 检出概率 =", round(detect(10000), 4), "\n")
cat("n=15000 检出概率 =", round(detect(15000), 4), "\n")
cat("95% 把握所需暴露人数 >= ", n95, "\n", sep = "")
p2 <- 1 / 20000
cat("p=1/20000 时 95% 所需人数 >= ",
    ceiling(log(0.05) / log(1 - p2)), "\n", sep = "")

## ---- 3. 二分类样本量（5.2.4 教学补充、练习 5.12） ----
p0 <- 0.2; p1 <- 0.4; pbar <- (p0 + p1) / 2; delta <- p1 - p0
n_bin <- (qnorm(0.975) * sqrt(2 * pbar * (1 - pbar)) +
            qnorm(0.8) * sqrt(p1 * (1 - p1) + p0 * (1 - p0)))^2 / delta^2
n_bin_simple <- 2 * pbar * (1 - pbar) * (qnorm(0.975) + qnorm(0.8))^2 / delta^2
cat("\n[3] 二分类样本量（双侧 alpha=0.05, power=0.80）\n")
cat("p0=0.2, p1=0.4 -> 完整式 n/组 =", round(n_bin, 2),
    "（取整", ceiling(n_bin), "）；简化式 =", round(n_bin_simple, 2), "\n")

## ---- 4. 非劣效样本量（案例 5.2、练习 5.11） ----
ni_n <- function(margin, p = 0.70, alpha = 0.025, power = 0.90) {
  (qnorm(1 - alpha) + qnorm(power))^2 * 2 * p * (1 - p) / margin^2
}
cat("\n[4] 非劣效样本量（p=0.70, 单侧 alpha=0.025, power=0.90）\n")
for (m in c(0.10, 0.08)) {
  cat("  margin=", m, " -> n/组 =", round(ni_n(m), 1),
      "（取整", ceiling(ni_n(m)), "）\n", sep = "")
}

## ---- 5. 案例 5.2 的 ITT 与 PP（教学构造） ----
cat("\n[5] 案例 5.2：非劣效的 ITT 与 PP\n")
itt <- prop.test(c(300, 314), c(442, 442), correct = FALSE)
pp <- prop.test(c(260, 300), c(420, 425), correct = FALSE)
cat("ITT: pT=", round(300/442, 4), " pC=", round(314/442, 4),
    " diff=", round(300/442 - 314/442, 4),
    " 95% CI=[", round(itt$conf.int[1], 4), ",", round(itt$conf.int[2], 4), "]\n", sep = "")
cat("PP : pT=", round(260/420, 4), " pC=", round(300/425, 4),
    " diff=", round(260/420 - 300/425, 4),
    " 95% CI=[", round(pp$conf.int[1], 4), ",", round(pp$conf.int[2], 4), "]\n", sep = "")

## ---- 6. 3+3 在真实 DLT 率下的升级概率（例 5.3、练习 5.13） ----
cat("\n[6] 3+3 的 3 人组结果概率\n")
cat("  p   P(0/3)  P(1/3)  P(>=2/3)\n")
for (p in c(0.10, 0.20, 0.25, 0.30, 0.40)) {
  cat(sprintf("%.2f  %.4f  %.4f  %.4f\n", p,
              dbinom(0, 3, p), dbinom(1, 3, p), 1 - pbinom(1, 3, p)))
}

## ---- 7. 四期规模/证据相对示意（图 5.3 核对用） ----
cat("\n[7] 四期相对示意（教学构造，非原书数字）\n")
phases <- data.frame(phase = 1:4, size = c(20, 100, 2000, 30000),
                     evidence = c(1, 2, 4, 3), alpha_control = c(1, 2, 5, 2))
print(phases, row.names = FALSE)

cat("\n完成。\n")
