# 第 7 章 R 复算：半参数方法导论（IPW、双稳健、成对伪似然）
# 教学实现，不是原书代码。所有模拟与数值均为教学构造，非原书数据。
.libPaths(c("/Users/lerist/work/Rlib", .libPaths()))
set.seed(2026)

cat("== 1. IPW：退出依赖已观测的 Y1（MAR），加权完整病例 ==\n")
N <- 5000
y1 <- rnorm(N)
y2 <- 0.5 + 0.8 * y1 + rnorm(N, 0, 0.5)
# 完成概率 logit P(R=1|Y1) = a + 0.8 Y1；校准 a 使完成率约 70%
a <- uniroot(function(a) mean(plogis(a + 0.8 * y1)) - 0.70, c(-5, 5))$root
pi_true <- plogis(a + 0.8 * y1)
r <- rbinom(N, 1, pi_true)
ps <- fitted(glm(r ~ y1, family = binomial))
w <- r / ps
cc <- mean(y2[r == 1])
ipw_known <- mean(r * y2 / pi_true)
ipw_est <- mean(r * y2 / ps)
full <- mean(y2)
ess <- sum(w)^2 / sum(w^2)
cat(sprintf("完成 %d/%d（%.1f%%）；完成者 Y1 均值 %.3f，退出者 %.3f\n",
            sum(r), N, 100 * mean(r), mean(y1[r == 1]), mean(y1[r == 0])))
cat(sprintf("完整数据均值（基准）%.4f\n", full))
cat(sprintf("完整病例均值 %.4f（偏差 %+.4f）\n", cc, cc - full))
cat(sprintf("IPW（已知权重）%.4f（偏差 %+.4f）\n", ipw_known, ipw_known - full))
cat(sprintf("IPW（估计权重）%.4f（偏差 %+.4f）\n", ipw_est, ipw_est - full))
cat(sprintf("权重范围 %.2f–%.2f，Kish 有效样本量 %.0f（完成者 %d 人）\n",
            min(w[r == 1]), max(w[r == 1]), ess, sum(r)))

cat("\n== 2. 双稳健：两个模型只有一个正确时 ==\n")
run_dr <- function(scenario = c("A", "B"), N = 200000) {
  scenario <- match.arg(scenario)
  y1 <- rnorm(N)
  if (scenario == "A") {
    # 真实结果含二次项；真实退出依赖 Y1^2；分析者的缺失模型只用线性 Y1（误设）
    y2 <- 0.5 + 0.8 * y1 + 0.3 * y1^2 + rnorm(N, 0, 0.5)
    a <- uniroot(function(a) mean(plogis(a + 0.6 * (y1^2 - 1))) - 0.70, c(-6, 6))$root
    pi_true <- plogis(a + 0.6 * (y1^2 - 1))
    r <- rbinom(N, 1, pi_true)
    ps <- fitted(glm(r ~ y1, family = binomial))          # 误设
    mfit <- lm(y2 ~ y1 + I(y1^2), data = data.frame(y2 = y2[r == 1], y1 = y1[r == 1]))
    mhat <- predict(mfit, newdata = data.frame(y1 = y1))  # 正确
  } else {
    # 真实退出依赖线性 Y1；分析者的缺失模型正确；结果模型只含截距（误设）
    y2 <- 0.5 + 0.8 * y1 + rnorm(N, 0, 0.5)
    a <- uniroot(function(a) mean(plogis(a + 0.8 * y1)) - 0.70, c(-5, 5))$root
    pi_true <- plogis(a + 0.8 * y1)
    r <- rbinom(N, 1, pi_true)
    ps <- fitted(glm(r ~ y1, family = binomial))          # 正确
    mfit <- lm(y2 ~ 1, data = data.frame(y2 = y2[r == 1]))
    mhat <- rep(coef(mfit)[1], N)                         # 误设
  }
  truth <- mean(y2)
  ipw <- mean(r * y2 / ps)
  or <- mean(mhat)
  dr <- mean(mhat + r * (y2 - mhat) / ps)
  c(truth = truth, ipw = ipw, or = or, dr = dr)
}
A <- run_dr("A")
B <- run_dr("B")
cat("情景 A：缺失模型误设（真实依赖 Y1^2，分析只用 Y1），结果模型正确\n")
cat(sprintf("  真值 %.4f；IPW %.4f（偏差 %+.4f）；OR %.4f（偏差 %+.4f）；DR %.4f（偏差 %+.4f）\n",
            A["truth"], A["ipw"], A["ipw"] - A["truth"], A["or"], A["or"] - A["truth"],
            A["dr"], A["dr"] - A["truth"]))
cat("情景 B：缺失模型正确，结果模型误设（只含截距）\n")
cat(sprintf("  真值 %.4f；IPW %.4f（偏差 %+.4f）；OR %.4f（偏差 %+.4f）；DR %.4f（偏差 %+.4f）\n",
            B["truth"], B["ipw"], B["ipw"] - B["truth"], B["or"], B["or"] - B["truth"],
            B["dr"], B["dr"] - B["truth"]))
cat("说明：两种情景下 DR 都接近真值；IPW 与 OR 各在一个情景中失效。\n")
cat("这是有限样本模拟，偏差大小随 N 与完成率变化，不应把小数点后数字当作定律。\n")

cat("\n== 3. 成对伪似然：组合计数与三明治方差 ==\n")
ns <- c(4, 6, 8, 10)
cat("每人测量次数 n  成对数 n(n-1)/2  饱和联合分布的自由参数 2^n-1\n")
for (n in ns) cat(sprintf("%14d %16d %30d\n", n, n * (n - 1) / 2, 2^n - 1))

# 教学演示：聚类均值的工作独立方差 vs 三明治方差
M <- 300; nrep <- 4; mu <- 1
id <- rep(1:M, each = nrep)
b <- rep(rnorm(M, 0, 1), each = nrep)
y <- mu + b + rnorm(M * nrep, 0, 1)
ybar_i <- tapply(y, id, mean)
naive_se <- sd(y) / sqrt(length(y))
sandwich_se <- sd(ybar_i) / sqrt(M)
cat(sprintf("聚类均值：naive SE %.4f；三明治（按整群）SE %.4f；比值 %.2f\n",
            naive_se, sandwich_se, sandwich_se / naive_se))
cat("naive SE 假设 N*n 个独立观测，忽略同一受试者内的相关，因而偏小；\n")
cat("三明治方差按整群求和，允许群内任意相关。成对伪似然的标准误同理。\n")
