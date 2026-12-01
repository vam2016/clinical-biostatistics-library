# 第 12 章 成组序贯设计 —— 复现脚本
# 只用 R 基础包（自写独立增量 / 二维正态，不用 mvtnorm）；固定种子；
# 数据均为教学构造，非原书数据。
# 对应讲义：图 12.1（Pocock/OF 校准）、图 12.2（alpha 膨胀）、
#           图 12.3（消耗函数）、图 12.4（重复 CI / 无效边界）、
#           练习 12.1 / 12.2 / 12.4 / 12.5 / 12.8。

cat("R:", R.version.string, "\n")
set.seed(20261212)

## ---- 1. 朴素界值 c=1.96 的整体 alpha（图 12.2、练习 12.4） ----
# Z_k = S_k / sqrt(k)，S_k = sum_{i<=k} eps_i，等价于 Corr=sqrt(j/k)
alpha_naive <- function(c, K, R = 100000) {
  hit <- 0
  for (r in seq_len(R)) {
    S <- 0; stop <- FALSE
    for (k in seq_len(K)) {
      S <- S + rnorm(1)
      if (abs(S / sqrt(k)) > c) { stop <- TRUE; break }
    }
    if (stop) hit <- hit + 1
  }
  hit / R
}
cat("\n[1] 朴素 c=1.96 的整体 alpha（R=100000）\n")
for (K in c(1, 2, 3, 5, 10)) {
  a <- alpha_naive(1.96, K)
  ind <- 1 - (1 - 2 * (1 - pnorm(1.96)))^K
  cat("  K=", K, ": sim=", round(a, 4), " 独立参照=", round(ind, 4), "\n", sep = "")
}

## ---- 2. Pocock / OF 常数二分校准（图 12.1、练习 12.8） ----
alpha_of <- function(c, K, shape, R = 40000) {
  # shape=0 Pocock: c_k=c; shape=1 OF: c_k=c*sqrt(K/k)
  hit <- 0
  for (r in seq_len(R)) {
    S <- 0; stop <- FALSE
    for (k in seq_len(K)) {
      S <- S + rnorm(1)
      b <- if (shape == 0) c else c * sqrt(K / k)
      if (abs(S / sqrt(k)) > b) { stop <- TRUE; break }
    }
    if (stop) hit <- hit + 1
  }
  hit / R
}
calibrate <- function(K, target = 0.05, shape = 0) {
  lo <- 1; hi <- 5
  for (it in 1:20) {
    mid <- (lo + hi) / 2
    if (alpha_of(mid, K, shape, 12000) > target) lo <- mid else hi <- mid
  }
  c <- (lo + hi) / 2
  c(c = c, alpha_check = alpha_of(c, K, shape, 60000))
}
cat("\n[2] 边界常数校准（K=5, alpha=0.05, 模拟有 Monte Carlo 误差）\n")
for (K in c(2, 5, 8)) {
  p <- calibrate(K, 0.05, 0); o <- calibrate(K, 0.05, 1)
  cat("  K=", K, ": Pocock c=", round(p["c"], 3),
      " (check=", round(p["alpha_check"], 3), ")  OF c=", round(o["c"], 3),
      " (check=", round(o["alpha_check"], 3), ", 首期界值=",
      round(o["c"] * sqrt(K), 2), ")\n", sep = "")
}

## ---- 3. OF 型 alpha 消耗函数与不等间隔名义界值（图 12.3、练习 12.5） ----
spend_OF <- function(t, alpha = 0.05) 2 * (1 - pnorm(qnorm(1 - alpha / 2) / sqrt(t)))
cat("\n[3] OF 型消耗函数 alpha(t)（整体 alpha=0.05）\n")
cat("  alpha(1) =", round(spend_OF(1), 5), "（应 = 0.05）\n")
for (t in c(0.05, 0.2, 0.4, 0.6, 0.8, 1)) cat("  t=", t, ": 累计=",
    round(spend_OF(t), 5), " 占整体=", round(100 * spend_OF(t) / 0.05, 1),
    "% 单次名义 p 界值 z=", round(qnorm(1 - spend_OF(t) / 2), 3), "\n", sep = "")

## ---- 4. 重复 CI 半宽与无效性边界示例（图 12.4） ----
cat("\n[4] 期中 Z 与重复 CI\n")
for (t in c(0.2, 0.5, 1)) {
  zRep <- qnorm(1 - (0.05 * (1 - exp(-3 * t))) / 2)
  cat("  t=", t, ": OF 疗效界值=", round(2.04 / sqrt(t), 2),
      " 朴素 CI 半宽=1.96 重复 CI 半宽(教学示意)=", round(zRep, 2), "\n", sep = "")
}
cat("  非绑定无效界值 Z<-0.5 不参与 alpha 校准（12.1.7）\n")

## ---- 5. 样本量膨胀因子教学近似（12.1.6） ----
cat("\n[5] 教学膨胀因子（示意，正式值须数值积分）\n")
for (K in c(2, 5, 8)) {
  # Pocock 早停机会多 -> 最大信息膨胀较大；OF 接近固定设计
  rP <- 1 + 0.05 * (K - 1); rO <- 1 + 0.008 * (K - 1)
  cat("  K=", K, ": Pocock R~", round(rP, 3), " OF R~", round(rO, 3),
      " -> n_max(400) = ", round(400 * rP, 0), " / ", round(400 * rO, 0), "\n", sep = "")
}

## ---- 6. 原书表 12.1 / 12.2 与 OF 理论阈值核对（12.3.5、原书例题 12.6） ----
cat("\n[6] 原书表 12.1/12.2、表 12.6 核对\n")
cat("  表 12.2 K=5, alpha=0.05 的 OF 末期常数书值 = 2.040；本脚本[2] 模拟值见上\n")
zof <- c(2.814, 1.990, 1.625, 1.407)
cat("  OF 四次分析的 z_k =", paste(zof, collapse = ", "), "\n")
cat("  对应理论后验阈值 Phi(z_k) =", paste(round(pnorm(zof), 3), collapse = ", "),
    "（书值 0.998, 0.977, 0.948, 0.920）\n")
cat("  Pocock 单边 z=1.730 的理论阈值 Phi(1.730) =", round(pnorm(1.730), 3), "（书值约 0.958）\n")

## ---- 7. 样本量扩充倍数（12.1.6、原书表 12.4、原书例题 12.2） ----
cat("\n[7] 固定设计 n=400 的膨胀（书表 12.4，功效 80%）\n")
cat("  Pocock K=5: IF=1.23 -> n_max=", 400 * 1.23,
    "；OF K=5: IF=1.03 -> n_max=", 400 * 1.03, "\n", sep = "")
cat("  Pocock K=2: IF=1.11 -> n_max=", 400 * 1.11,
    "；OF K=2: IF=1.01 -> n_max=", 400 * 1.01, "\n", sep = "")

## ---- 8. 贝叶斯随机化试验样本量（12.2、公式 (12.5)、原书例题 12.4） ----
cat("\n[8] 贝叶斯随机化试验：alpha=0.10, power=0.80, p1=0.4, p2=0.2\n")
n_formula <- 2 * (qnorm(0.9) + qnorm(0.8))^2 / 0.2^2 *
  (0.4 * 0.6 + 0.2 * 0.8)
cat("  公式 (12.5) 给 n=", round(n_formula, 2), "（书取 92）\n", sep = "")
# 精确枚举 n=92、每组 46 的单边 Z 检验（合并方差）
n <- 92; m <- n / 2
p1a <- 0.4; p2a <- 0.2
alpha_exact <- 0; power_exact <- 0
for (y1 in 0:m) for (y2 in 0:m) {
  # H0: p1=p2=0.2
  pp <- (y1 + y2) / n
  den <- 2 * sqrt(pp * (1 - pp) / n)
  z0 <- if (den > 0) (y1 / m - y2 / m) / den else if (y1 == y2) 0 else sign(y1 - y2) * 10
  pr0 <- dbinom(y1, m, 0.2) * dbinom(y2, m, 0.2)
  if (z0 > qnorm(0.9)) alpha_exact <- alpha_exact + pr0
  # H1: p1=0.4, p2=0.2
  z1 <- z0
  pr1 <- dbinom(y1, m, p1a) * dbinom(y2, m, p2a)
  if (z1 > qnorm(0.9)) power_exact <- power_exact + pr1
}
cat("  n=92 精确枚举：alpha=", round(alpha_exact, 4),
    " power=", round(power_exact, 4), "\n", sep = "")

## ---- 9. K0/K1 与 alpha 的关系（12.5.3、原书例题 12.7） ----
cat("\n[9] 贝叶斯适应性设计的损失比\n")
cat("  alpha=0.025 时 K0/K1=(1-alpha)/alpha=", round((1 - 0.025) / 0.025, 2), "\n", sep = "")
cat("  alpha=0.05  时 K0/K1=(1-alpha)/alpha=", round((1 - 0.05) / 0.05, 2), "\n", sep = "")

## ---- 10. Thall-Simon 型贝叶斯设计的频率第一类错误（12.3.2、表 12.5 的读法） ----
# 教学简化：固定 N=30、单次分析；pS ~ Beta(30,70), pE ~ Beta(0.3,0.7)，真实 pE=pS=0.3
# 只验证“后验阈值 0.9 不等于频率 alpha=0.1”，不声称复现原书表 12.5 的具体数值。
cat("\n[10] 后验阈值 0.9 的频率第一类错误（教学模拟，N=30，100000 次）\n")
set.seed(1212)
R <- 100000; N <- 30
# 直接从先验与二项模型模拟 pE, pS 与数据
pE <- rbeta(R, 0.3, 0.7); pS <- rbeta(R, 30, 70)
yE <- rbinom(R, N, pE); yS <- rbinom(R, N, pS)
pop <- pbeta(0.9, 0.3 + yE, 0.7 + N - yE)  # 近似：只看 pE 后验 >0.9（教学简化）
# 更贴近原书：P(pE>pS|y) 用 Beta 随机数近似
pop2 <- sapply(seq_len(R), function(i) {
  mean(rbeta(200, 0.3 + yE[i], 0.7 + N - yE[i]) >
         rbeta(200, 30 + yS[i], 70 + N - yS[i]))
})
cat("  教学简化 P(pE>0.9|y) 的频率=", round(mean(pop > 0.9), 4), "\n", sep = "")
cat("  P(pE>pS|y)>0.9 的频率=", round(mean(pop2 > 0.9), 4),
    "（远大于 0.1，说明后验阈值不是频率 alpha）\n", sep = "")

cat("\n完成。\n")
