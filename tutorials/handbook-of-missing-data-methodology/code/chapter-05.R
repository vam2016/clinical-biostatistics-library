# 第 5 章 R 复算：贝叶斯方法、先验影响、敏感性参数与数据增强
# 教学实现，不是原书代码。所有模拟与数值均为教学构造，非原书数据。
.libPaths(c("/Users/lerist/work/Rlib", .libPaths()))
set.seed(2026)

cat("== 1. 缺失部分的先验不会被数据淹没 ==\n")
# 模型：Y|R=1 ~ N(mu1, sigma^2)，Y|R=0 ~ N(mu0, sigma^2)
# theta = P(R=0) 已知；N1 个观测；先验 mu1~N(0,1)，mu0~N(a0,1)
N1 <- 100; ybar1 <- 1; sigma <- 1; tau1 <- 1; a1 <- 0
B <- tau1 / (tau1 + sigma^2 / N1)
cat(sprintf("N1=%d，ybar1=%.1f，sigma=%.1f，B=%.4f（观测部分的后验收缩因子）\n", N1, ybar1, sigma, B))
cat("theta  a0   后验均值   后验sd   95% 可信区间\n")
for (theta in c(0, 0.2, 0.5, 0.8)) {
  for (a0 in c(-2, 0, 2, 4)) {
    pm <- theta * a0 + (1 - theta) * (B * ybar1 + (1 - B) * a1)
    pv <- theta^2 * 1 + (1 - theta)^2 / (1 / tau1 + N1 / sigma^2)
    ps <- sqrt(pv)
    cat(sprintf("%.1f  %+3.1f   %7.3f   %6.3f   (%6.3f, %6.3f)\n",
                theta, a0, pm, ps, pm - 1.96 * ps, pm + 1.96 * ps))
  }
}
cat("注意：theta 固定、N1 增大时，后验 sd 趋于 theta*sqrt(tau0)，不会趋于 0。\n")
cat("MAR 相当于 mu0=mu1 的退化先验；本例中它把两个不同的均值强行设为相等。\n")

cat("\n== 2. 敏感性参数：观测似然不变，结论随假定变 ==\n")
# 两模式混合模型：R=1 的比例 pi1，R=0 的比例 pi0
# 可识别部分：E[Y2|R=1] = beta0 + beta1*mu1
# 不可识别部分：E[Y2|R=0] = beta0 + Delta + beta1*mu0
pi0 <- 0.4; pi1 <- 0.6
mu1 <- 1.0; mu0 <- 0.0
beta0 <- 0.5; beta1 <- 0.6
e1 <- beta0 + beta1 * mu1
cat(sprintf("可识别：E[Y2|R=1] = %.3f；pi0=%.1f, pi1=%.1f\n", e1, pi0, pi1))
cat("Delta     E[Y2|R=0]   E[Y2]（边际）\n")
for (Delta in c(-2, -1, 0, 0.5, 1, 2)) {
  e0 <- beta0 + Delta + beta1 * mu0
  cat(sprintf("%+5.1f       %7.3f       %7.3f\n", Delta, e0, pi1 * e1 + pi0 * e0))
}
cat("所有 Delta 给出相同的观测数据似然（Delta 只进入不可识别的 R=0 条件分布）。\n")
cat("若给 Delta 一个先验 N(m, s^2)，后验就是该先验（似然平坦）：\n")
cat("先验            后验 E[Y2]   95% 可信区间\n")
for (m in c(-1, 0, 1)) {
  for (s in c(0.3, 1.0)) {
    # E[Y2] = 0.86 + 0.4*Delta；Delta ~ N(m,s^2)
    em <- 0.86 + 0.4 * m
    es <- 0.4 * s
    cat(sprintf("N(%+.1f, %.1f^2)     %7.3f      (%6.3f, %6.3f)\n",
                m, s, em, em - 1.96 * es, em + 1.96 * es))
  }
}

cat("\n== 3. 数据增强（Gibbs 抽样）：缺失值每轮填补 ==\n")
n <- 200; mu_true <- 1.5; sig_true <- 2.0
y <- rnorm(n, mu_true, sig_true)
miss <- sample(1:n, 60)
y_obs <- y; y_obs[miss] <- NA
cat(sprintf("n=%d，缺失 %d 个；观测均值 %.3f，观测 sd %.3f\n",
            n, length(miss), mean(y_obs, na.rm = TRUE), sd(y_obs, na.rm = TRUE)))

gibbs <- function(iter, start_mu, start_s2) {
  mu <- start_mu; s2 <- start_s2
  keep_mu <- numeric(iter); keep_s2 <- numeric(iter)
  a0 <- 0.01; b0 <- 0.01; mu_prior_prec <- 1e-4
  for (k in 1:iter) {
    # 1) 给定参数，填补缺失值
    yfull <- y_obs
    yfull[miss] <- rnorm(length(miss), mu, sqrt(s2))
    # 2) 给定完整数据，抽 mu | s2
    n <- length(yfull); ybar <- mean(yfull)
    prec <- mu_prior_prec + n / s2
    m <- (mu_prior_prec * 0 + n / s2 * ybar) / prec
    mu <- rnorm(1, m, sqrt(1 / prec))
    # 3) 给定 mu，抽 s2 | mu（逆 Gamma）
    ss <- sum((yfull - mu)^2)
    s2 <- 1 / rgamma(1, shape = a0 + n / 2, rate = b0 + ss / 2)
    keep_mu[k] <- mu; keep_s2[k] <- s2
  }
  list(mu = keep_mu, s2 = keep_s2)
}
iter <- 6000; burn <- 1000
g1 <- gibbs(iter, 0, 1)
g2 <- gibbs(iter, 5, 10)
post <- function(x) c(mean = mean(x), sd = sd(x),
                      lo = quantile(x, 0.025), hi = quantile(x, 0.975))
cat("链 1（初值 mu=0, sigma2=1）：\n")
print(round(post(g1$mu[(burn + 1):iter]), 3))
print(round(post(sqrt(g1$s2[(burn + 1):iter])), 3))
cat("链 2（初值 mu=5, sigma2=10）：\n")
print(round(post(g2$mu[(burn + 1):iter]), 3))
print(round(post(sqrt(g2$s2[(burn + 1):iter])), 3))
cat(sprintf("两条链的 mu 后验均值差：%.4f；sigma 后验均值差：%.4f\n",
            abs(mean(g1$mu[(burn + 1):iter]) - mean(g2$mu[(burn + 1):iter])),
            abs(mean(sqrt(g1$s2[(burn + 1):iter])) - mean(sqrt(g2$s2[(burn + 1):iter])))))
mu_draws <- g1$mu[(burn + 1):iter]
ac <- acf(mu_draws, plot = FALSE, lag.max = 100)$acf[-1]
ess <- length(mu_draws) / (1 + 2 * sum(ac))
cat(sprintf("mu 的 lag-1 自相关：%.3f；按 100 阶自相关估计的有效样本量约 %.0f\n",
            ac[1], ess))
cat(sprintf("完整数据（含缺失值真值）的均值 %.3f，sd %.3f；观测部分均值 %.3f\n",
            mean(y), sd(y), mean(y_obs, na.rm = TRUE)))

cat("\n== 4. 案例：两臂试验的退出与 Delta 敏感性分析 ==\n")
# 教学构造的数据：Y2 对 Y1 的斜率在两组不同；退出概率依赖 Y1
set.seed(11)
n <- 300
arm <- rep(0:1, each = n / 2)
y1 <- rnorm(n)
y2 <- 0.5 + 0.8 * arm + (0.6 + 0.6 * arm) * y1 + rnorm(n)
r2 <- rbinom(n, 1, plogis(1.2 + 0.9 * y1))
dat <- data.frame(arm = arm, y1 = y1, y1arm = y1 * arm,
                  y2 = ifelse(r2 == 1, y2, NA))
cat(sprintf("完成率：对照组 %.1f%%，试验组 %.1f%%\n",
            100 * mean(r2[arm == 0]), 100 * mean(r2[arm == 1])))
cat(sprintf("完成者 Y1 均值 %.2f，退出者 Y1 均值 %.2f（完成与 Y1 正相关）\n",
            mean(y1[r2 == 1]), mean(y1[r2 == 0])))

cc <- lm(y2 ~ arm, data = dat)
mar_reg <- lm(y2 ~ arm * y1, data = dat)
cat(sprintf("真值 ATE = %.3f\n", 0.8))
cat(sprintf("完整病例 ATE = %.3f（95%% CI %.3f, %.3f）\n",
            coef(cc)["arm"], confint(cc)["arm", 1], confint(cc)["arm", 2]))
cat(sprintf("含 Y1 交互的 MAR 回归 ATE = %.3f（95%% CI %.3f, %.3f）\n",
            coef(mar_reg)["arm"], confint(mar_reg)["arm", 1], confint(mar_reg)["arm", 2]))

suppressPackageStartupMessages(library(mice))
imp <- mice(dat, m = 20, method = "norm", seed = 2026, printFlag = FALSE)
pooled <- function(est, var) {
  m <- length(est); qbar <- mean(est); W <- mean(var)
  B <- var(est); T <- W + (1 + 1 / m) * B
  c(est = qbar, lo = qbar - qt(0.975, df = (m - 1)) * sqrt(T),
    hi = qbar + qt(0.975, df = (m - 1)) * sqrt(T))
}
fit_imp <- with(imp, lm(y2 ~ arm))
p_mar <- pooled(fit_imp$analyses |> sapply(\(f) coef(f)["arm"]),
                fit_imp$analyses |> sapply(\(f) vcov(f)["arm", "arm"]))
cat(sprintf("MI（MAR）ATE = %.3f（95%% CI %.3f, %.3f）\n",
            p_mar["est"], p_mar["lo"], p_mar["hi"]))

cat("Delta 敏感性分析：试验组缺失的 Y2 比 MAR 预测低 Delta\n")
cat("Delta   ATE     95% CI\n")
for (Delta in c(-1, -0.5, 0, 0.5, 1)) {
  est <- numeric(20); va <- numeric(20)
  for (k in 1:20) {
    d <- complete(imp, k)
    shifted <- is.na(dat$y2) & dat$arm == 1
    d$y2[shifted] <- d$y2[shifted] - Delta
    f <- lm(y2 ~ arm, data = d)
    est[k] <- coef(f)["arm"]; va[k] <- vcov(f)["arm", "arm"]
  }
  p <- pooled(est, va)
  cat(sprintf("%+4.1f   %6.3f   (%6.3f, %6.3f)\n", Delta, p["est"], p["lo"], p["hi"]))
}
cat("Delta=0 即 MAR 的 MI 结果；Delta>0 表示试验组退出者更差，ATE 相应下调。\n")
cat("同一条观测数据、同一组填补模型，只有 Delta 这一个不可识别假定在变。\n")
