# 第 3 章 复现脚本：二项区间、p 值、Beta 后验、覆盖模拟、Cox 偏似然与 Gibbs
# 运行环境：R 4.6.0 (2026-04-24)，base R + survival 包
# 所有模拟均为教学构造，不是原书数据。

t_start <- Sys.time()

## 1. 例 3.2：13/65 的三种 95% 区间 --------------------------------------
n <- 65; y <- 13
ph <- y / n
se <- sqrt(ph * (1 - ph) / n)
wald <- ph + c(-1, 1) * qnorm(0.975) * se
wilson <- prop.test(y, n, correct = FALSE)$conf.int
exact <- binom.test(y, n)$conf.int

cat("== 例 3.2：13/65 ==\n")
cat(sprintf("phat = %.4f, SE = %.4f\n", ph, se))
cat(sprintf("Wald:   [%.4f, %.4f]\n", wald[1], wald[2]))
cat(sprintf("Wilson: [%.4f, %.4f]\n", wilson[1], wilson[2]))
cat(sprintf("Clopper-Pearson: [%.4f, %.4f]\n", exact[1], exact[2]))
cat(sprintf("原书写的 [0.1, 0.2]；正确上界约 %.3f\n", wald[2]))

## 2. 例 3.5：二项 vs 负二项 p 值 ----------------------------------------
p_binom <- 1 - pbinom(8, 12, 0.5)
p_negbin <- pnbinom(8, size = 3, prob = 0.5, lower.tail = FALSE)
cat("\n== 例 3.5：9 正 3 反 ==\n")
cat(sprintf("二项 p 值 = %.6f\n", p_binom))
cat(sprintf("负二项 p 值 = %.6f\n", p_negbin))

## 3. 例 3.6：Beta(2,6) + 15/25 ------------------------------------------
a0 <- 2; b0 <- 6; n2 <- 25; y2 <- 15
post <- c(a0 + y2, b0 + n2 - y2)
cat("\n== 例 3.6：Beta(2,6) 先验 + 15/25 ==\n")
cat(sprintf("后验 Beta(%d, %d)，后验均值 %.5f\n", post[1], post[2], post[1] / sum(post)))
cat(sprintf("95%% 等尾 CrI: [%.4f, %.4f]\n",
            qbeta(0.025, post[1], post[2]), qbeta(0.975, post[1], post[2])))

cat("\n-- 例 3.6 先验敏感性（15/25）--\n")
for (pr in list(c(1, 1), c(2, 6), c(5, 15), c(50, 50))) {
  aa <- pr[1] + y2; bb <- pr[2] + n2 - y2
  cat(sprintf("Beta(%d,%d) -> Beta(%d,%d), mean %.4f, CrI [%.4f, %.4f]\n",
              pr[1], pr[2], aa, bb, aa / (aa + bb),
              qbeta(0.025, aa, bb), qbeta(0.975, aa, bb)))
}

cat("\n-- 案例 13/65 先验敏感性 --\n")
for (pr in list(c(1, 1), c(2, 6), c(5, 15))) {
  aa <- pr[1] + y; bb <- pr[2] + n - y
  cat(sprintf("Beta(%d,%d) -> Beta(%d,%d), mean %.4f, CrI [%.4f, %.4f]\n",
              pr[1], pr[2], aa, bb, aa / (aa + bb),
              qbeta(0.025, aa, bb), qbeta(0.975, aa, bb)))
}
cat(sprintf("Beta(2,6) 后验（13/65）下 P(p > 0.1 | y) = %.6f\n",
            1 - pbeta(0.1, 2 + y, 6 + n - y)))

## 4. 覆盖模拟：Wald vs Beta 可信区间 -------------------------------------
set.seed(20260301)
p_true <- 0.2; n_cov <- 65; reps <- 10000
yy <- rbinom(reps, n_cov, p_true)
phh <- yy / n_cov
see <- sqrt(phh * (1 - phh) / n_cov)
loW <- pmax(0, phh - qnorm(0.975) * see)
hiW <- pmin(1, phh + qnorm(0.975) * see)

coverage <- function(a, b) {
  lo <- qbeta(0.025, a + yy, b + n_cov - yy)
  hi <- qbeta(0.975, a + yy, b + n_cov - yy)
  c(cov = mean(p_true >= lo & p_true <= hi), len = mean(hi - lo))
}
cov_weak <- coverage(2, 2)
cov_strong <- coverage(10, 10)

cat("\n== 覆盖模拟（p=0.2, n=65, 10000 次）==\n")
cat(sprintf("Wald:           coverage %.4f, mean length %.4f\n",
            mean(p_true >= loW & p_true <= hiW), mean(hiW - loW)))
cat(sprintf("Beta(2,2):      coverage %.4f, mean length %.4f\n", cov_weak[1], cov_weak[2]))
cat(sprintf("Beta(10,10):    coverage %.4f, mean length %.4f\n", cov_strong[1], cov_strong[2]))

## 5. Bayes 因子：H0: theta=0.5 vs H1: theta=0.7，9/12 --------------------
bf <- exp(9 * log(0.7) + 3 * log(0.3) - 12 * log(0.5))
cat("\n== Bayes 因子 ==\n")
cat(sprintf("BF_10 = %.4f, log10(BF) = %.4f\n", bf, log10(bf)))

## 6. 练习 3.6：6 例生存数据的 log-rank 与 Cox ---------------------------
library(survival)
time6 <- c(0.3, 0.1, 0.2, 0.4, 0.5, 0.6)
status6 <- c(1, 1, 0, 1, 0, 1)
z6 <- c(0, 0, 1, 0, 1, 1)
cat("\n== 练习 3.6：6 例数据 ==\n")
print(survdiff(Surv(time6, status6) ~ z6))
cox6 <- tryCatch(coxph(Surv(time6, status6) ~ z6), warning = function(w) {
  cat("coxph 警告：", conditionMessage(w), "\n"); suppressWarnings(coxph(Surv(time6, status6) ~ z6))
})
cat(sprintf("coxph 系数 = %.4f（不收敛，极大偏似然不存在）\n", coef(cox6)[1]))

time7 <- c(time6, 0.2); status7 <- c(status6, 1); z7 <- c(z6, 1)
cox7 <- coxph(Surv(time7, status7) ~ z7)
cat(sprintf("加入第 7 例后 coxph 系数 = %.4f, HR = %.4f\n",
            coef(cox7)[1], exp(coef(cox7)[1])))

## 7. Gibbs 抽样：二元正态，rho=0.7 --------------------------------------
set.seed(777)
rho <- 0.7; iters <- 20000; burn <- 4000
x <- -2.5; yg <- 2.5; sdg <- sqrt(1 - rho^2)
xs <- numeric(iters); ys <- numeric(iters)
for (i in seq_len(iters)) {
  x <- rho * yg + sdg * rnorm(1)
  yg <- rho * x + sdg * rnorm(1)
  xs[i] <- x; ys[i] <- yg
}
cat("\n== Gibbs（rho=0.7, 20000 次，预热 4000）==\n")
cat(sprintf("样本均值 (%.4f, %.4f)，样本相关系数 %.4f\n",
            mean(xs[(burn + 1):iters]), mean(ys[(burn + 1):iters]),
            cor(xs[(burn + 1):iters], ys[(burn + 1):iters])))
cat(sprintf("X 的滞后 1 自相关 %.4f\n", cor(xs[(burn + 1):(iters - 1)], xs[(burn + 2):iters])))

t_end <- Sys.time()
cat(sprintf("\n运行耗时：%.3f 秒\n", as.numeric(difftime(t_end, t_start, units = "secs"))))
cat(sprintf("R 版本：%s\n", R.version.string))
