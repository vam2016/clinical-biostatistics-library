# 第 15 章　连续型终点
# 复合变量策略下四种人群层面汇总量的解析计算（与图 15-A 同一套公式）
#
# 运行环境：R 4.6.0 (2026-04-24)，macOS，仅用 base R，无第三方包。
# 本脚本实际运行过，讲义中引用的数值即本次运行的输出。
#
# 设定：两组结局服从等方差正态，标准差 sd = 4；
#       伴发事件被赋值为量表上的 τ；对照组事件比例 p0，试验组 p1。
#       截尾均值用自适应版本，q = max(p0, p1)。

mu0 <- 50
mu1 <- 52
sd  <- 4

arm_mean <- function(mu, p, tau) (1 - p) * mu + p * tau

# 混合分布的中位数：事件点 τ 把分布切成两段，需要判断中位数落在哪一段
arm_median <- function(mu, p, tau) {
  Fl <- (1 - p) * pnorm((tau - mu) / sd)   # P(U <= tau) 的左极限
  Fr <- Fl + p                             # P(U <= tau)
  if (Fr < 0.5) return(mu + sd * qnorm((0.5 - p) / (1 - p)))
  if (Fl > 0.5) return(mu + sd * qnorm(0.5 / (1 - p)))
  tau
}

# 自适应截尾均值：去掉最差的 q 比例，事件一律排在最差
arm_trim <- function(mu, p, q) {
  keep <- (1 - q) / (1 - p)
  if (keep >= 1) return(mu)
  mu + sd * dnorm(qnorm(keep)) / keep
}

# Mann–Whitney 概率 P(U(1) > U(0)) + 0.5 P(U(1) = U(0))
mw_prob <- function(mu0, mu1, p0, p1, tau) {
  (1 - p1) * (1 - p0) * pnorm((mu1 - mu0) / (sd * sqrt(2))) +
    p1 * (1 - p0) * pnorm((tau - mu0) / sd) +
    (1 - p1) * p0 * (1 - pnorm((tau - mu1) / sd)) +
    0.5 * p1 * p0
}

summaries <- function(tau, p0 = 0.35, p1 = 0.20, mu0 = 50, mu1 = 52) {
  q <- max(p0, p1)
  c(mean   = arm_mean(mu1, p1, tau) - arm_mean(mu0, p0, tau),
    median = arm_median(mu1, p1, tau) - arm_median(mu0, p0, tau),
    trim   = arm_trim(mu1, p1, q) - arm_trim(mu0, p0, q),
    mw     = mw_prob(mu0, mu1, p0, p1, tau))
}

cat("== 两组均值 52 vs 50，事件比例 0.20 vs 0.35 ==\n")
print(round(rbind(tau0  = summaries(0),
                  tau30 = summaries(30),
                  tau70 = summaries(70)), 4))

cat("\n== 两组分布完全相同（均值都是 50），只让事件比例不同 ==\n")
print(round(rbind(tau0  = summaries(0,  mu1 = 50),
                  tau50 = summaries(50, mu1 = 50),
                  tau70 = summaries(70, mu1 = 50)), 4))

cat("\n== 均数差对 tau 的斜率应等于 p1 - p0 ==\n")
slope <- (summaries(70)["mean"] - summaries(0)["mean"]) / 70
cat("数值斜率 =", round(slope, 4), "；p1 - p0 =", 0.20 - 0.35, "\n")
