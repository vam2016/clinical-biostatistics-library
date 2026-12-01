# 第 8 章 R 复算：半参数视角下的 IPWCC 与 AIPWCC
# 教学实现，不是原书代码。所有模拟与数值均为教学构造，非原书数据。
.libPaths(c("/Users/lerist/work/Rlib", .libPaths()))
set.seed(2026)

cat("== 1. 影响函数：单个观测对均值的杠杆 ==\n")
n <- 20
y <- rnorm(n, 2, 1)
ybar <- mean(y)
loo <- sapply(1:n, function(i) mean(y[-i]))
# 对样本均值，影响函数为 y_i - ybar；留一法改变量约为 -IF/(n-1)
if_emp <- y - ybar
err <- max(abs((loo - ybar) + if_emp / (n - 1)))
cat(sprintf("n=%d，样本均值 %.4f\n", n, ybar))
cat(sprintf("留一法与 -IF/(n-1) 的最大绝对误差：%.2e\n", err))
cat(sprintf("影响函数的标准差 %.4f；sd(IF)/sqrt(n) = %.4f（即均值的 SE）\n",
            sd(if_emp), sd(if_emp) / sqrt(n)))

cat("\n== 2. 两层缺失：CC、IPWCC、AIPWCC ==\n")
N <- 5000
x <- rnorm(N)
y <- 1 + 0.8 * x + rnorm(N)
# 观测概率 logit P(R=1|X) = a + 0.8 X；校准到约 65%
a <- uniroot(function(a) mean(plogis(a + 0.8 * x)) - 0.65, c(-5, 5))$root
pi_true <- plogis(a + 0.8 * x)
r <- rbinom(N, 1, pi_true)

fit_pi <- glm(r ~ x, family = binomial)
pihat <- fitted(fit_pi)
fit_m <- lm(y ~ x, data = data.frame(y = y[r == 1], x = x[r == 1]))
mhat <- predict(fit_m, newdata = data.frame(x = x))
mconst <- mean(y[r == 1])

cc <- mean(y[r == 1])
ipw <- sum(r * y / pihat) / sum(r / pihat)
aipw <- sum(r * y / pihat + (r - pihat) * mhat / pihat) / sum(r / pihat)
aipw_bad <- sum(r * y / pihat + (r - pihat) * mconst / pihat) / sum(r / pihat)
oracle <- mean(1 + 0.8 * x)                    # 真实 E[Y] = 1
full <- mean(y)

cat(sprintf("观测 %d/%d（%.1f%%）；完整数据均值 %.4f；真实 E[Y] = 1\n",
            sum(r), N, 100 * mean(r), full))
cat(sprintf("CC       %.4f（偏差 %+.4f）\n", cc, cc - 1))
cat(sprintf("IPWCC    %.4f（偏差 %+.4f）\n", ipw, ipw - 1))
cat(sprintf("AIPWCC   %.4f（偏差 %+.4f，结果模型含 X）\n", aipw, aipw - 1))
cat(sprintf("AIPWCC*  %.4f（偏差 %+.4f，结果模型只含截距，故意误设）\n", aipw_bad, aipw_bad - 1))
cat(sprintf("Oracle   %.4f（用真实 E[Y|X]=1+0.8X）\n", oracle))

# Bootstrap：每次重估 π 与结果模型，传播两层估计的不确定性
B <- 200
est <- matrix(NA, B, 4)
for (b in 1:B) {
  idx <- sample.int(N, N, replace = TRUE)
  xb <- x[idx]; yb <- y[idx]; rb <- r[idx]
  pib <- tryCatch(fitted(glm(rb ~ xb, family = binomial)), error = function(e) rep(mean(rb), N))
  mb <- tryCatch({
    fit <- lm(yb ~ xb, data = data.frame(yb = yb[rb == 1], xb = xb[rb == 1]))
    predict(fit, newdata = data.frame(xb = xb))
  }, error = function(e) rep(mean(yb[rb == 1]), N))
  est[b, 1] <- mean(yb[rb == 1])
  est[b, 2] <- sum(rb * yb / pib) / sum(rb / pib)
  est[b, 3] <- sum(rb * yb / pib + (rb - pib) * mb / pib) / sum(rb / pib)
  est[b, 4] <- sum(rb * yb / pib + (rb - pib) * mean(yb[rb == 1]) / pib) / sum(rb / pib)
}
se <- apply(est, 2, sd)
cat(sprintf("Bootstrap SE：CC %.4f；IPWCC %.4f；AIPWCC %.4f；AIPWCC* %.4f\n",
            se[1], se[2], se[3], se[4]))
cat(sprintf("归一化估计量下 (SE_IPWCC/SE_AIPWCC)^2 = %.2f（<1 表示增广反而更差）\n",
            (se[2] / se[3])^2))

cat("\n== 3. 三明治方差：把 IPWCC 当作 M 估计量 ==\n")
# 对 IPWCC 的估计方程 sum psi_i(beta)=0 做线性化：
# psi_i = R_i (Y_i - beta) / pihat_i；这里把 pihat 视为已知，演示 bread/meat 的算法。
psi_fun <- function(beta) r * (y - beta) / pihat
beta_hat <- ipw
bread <- -mean(r / pihat)                       # d psi / d beta
meat <- mean(psi_fun(beta_hat)^2)
sandwich_se <- sqrt(meat / (N * bread^2))
naive_se <- sd(y[r == 1]) / sqrt(sum(r))
cat(sprintf("IPWCC = %.4f；三明治 SE %.4f；完整病例 naive SE %.4f\n",
            beta_hat, sandwich_se, naive_se))
cat("说明：三明治 SE 允许个体贡献的异方差；若把 π 的估计误差也算进去，还需叠加其影响函数。\n")
cat("本节的 bootstrap SE 已包含 π 与结果模型的重新估计，是更完整的对照。\n")

