# 第 4 章 复现脚本：3+3 概率、CRM 后验（网格 vs MCMC）与单次试验路径
# 运行环境：R 4.6.0 (2026-04-24)，base R
# 所有模拟均为教学构造，不是原书数据。

t_start <- Sys.time()

## 1. 练习 4.2：无降剂 3+3 的升/终止概率 --------------------------------
cat("== 练习 4.2：升剂量与终止概率 ==\n")
pi_grid <- c(0.1, 0.2, 0.3, 0.4, 0.5)
p_up <- (1 - pi_grid)^3 + 3 * pi_grid * (1 - pi_grid)^5
p_stop <- 1 - p_up
print(data.frame(pi = pi_grid, up = round(p_up, 4), stop = round(p_stop, 4)))

## 2. 练习 4.3：CRM 后验（网格法） ---------------------------------------
p_skel <- c(0.1, 0.2, 0.3, 0.4, 0.5, 0.6)
y <- c(0, 1, 2, 1, 0, 0)
n <- c(3, 6, 9, 3, 0, 0)
target <- 0.3
alpha_grid <- seq(-6, 6, by = 0.01)

loglik <- sapply(alpha_grid, function(a) {
  pr <- p_skel^exp(a)
  sum(dbinom(y, n, pr, log = TRUE))
})
logprior <- dnorm(alpha_grid, 0, 2, log = TRUE)
logpost <- loglik + logprior
w <- exp(logpost - max(logpost)); w <- w / sum(w)
post_mean_grid <- sapply(p_skel, function(pj) sum(w * pj^exp(alpha_grid)))

cat("\n== 练习 4.3：CRM 后验均值（网格）==\n")
cat("alpha 后验均值 =", round(sum(w * alpha_grid), 4), "\n")
print(data.frame(dose = 1:6, skeleton = p_skel, post_mean = round(post_mean_grid, 4)))

## 3. 练习 4.3：Metropolis MCMC 对比 ------------------------------------
set.seed(20260304)
Nsim <- 50000; burn <- 10000
alpha_draw <- numeric(Nsim); alpha_draw[1] <- 0
acc <- 0
for (i in 2:Nsim) {
  prop <- alpha_draw[i - 1] + rnorm(1, 0, 0.4)
  pr_old <- p_skel^exp(alpha_draw[i - 1])
  pr_new <- p_skel^exp(prop)
  ll_old <- sum(dbinom(y, n, pr_old, log = TRUE))
  ll_new <- sum(dbinom(y, n, pr_new, log = TRUE))
  lp_old <- ll_old + dnorm(alpha_draw[i - 1], 0, 2, log = TRUE)
  lp_new <- ll_new + dnorm(prop, 0, 2, log = TRUE)
  if (log(runif(1)) < lp_new - lp_old) { alpha_draw[i] <- prop; acc <- acc + 1 }
  else alpha_draw[i] <- alpha_draw[i - 1]
}
keep <- alpha_draw[(burn + 1):Nsim]
post_mean_mcmc <- sapply(p_skel, function(pj) mean(pj^exp(keep)))

cat("\n== 练习 4.3：MCMC 对比 ==\n")
cat(sprintf("接受率 = %.3f，alpha 后验均值 = %.4f\n", acc / (Nsim - 1), mean(keep)))
print(data.frame(dose = 1:6, grid = round(post_mean_grid, 4), mcmc = round(post_mean_mcmc, 4),
                 diff = round(post_mean_mcmc - post_mean_grid, 4)))

## 4. 单次 3+3 试验路径（教学演示） --------------------------------------
sim33 <- function(tox, seed) {
  set.seed(seed)
  J <- length(tox); dose <- 1; n <- 0; dlt <- 0
  n_j <- integer(J); y_j <- integer(J); path <- integer()
  while (n < 30 && dose >= 1 && dose <= J) {
    m <- min(3, 30 - n)
    yy <- rbinom(1, m, tox[dose])
    n <- n + m; dlt <- dlt + yy; n_j[dose] <- n_j[dose] + m; y_j[dose] <- y_j[dose] + yy
    path <- c(path, dose)
    if (yy == 0) {
      if (dose == J) break
      dose <- dose + 1
    } else if (yy == 1) {
      if (n >= 30) break
      m2 <- min(3, 30 - n)
      yy2 <- rbinom(1, m2, tox[dose])
      n <- n + m2; dlt <- dlt + yy2; n_j[dose] <- n_j[dose] + m2; y_j[dose] <- y_j[dose] + yy2
      if (y_j[dose] <= 1) {
        if (dose == J) break
        dose <- dose + 1
      } else break
    } else {
      if (dose == 1) break
      dose <- dose - 1
      if (n_j[dose] >= 6) break
    }
  }
  list(path = path, n = n, dlt = dlt, n_j = n_j, y_j = y_j)
}
cat("\n== 单次 3+3（情形 2，种子 3）==\n")
z <- sim33(c(0.10, 0.20, 0.30, 0.40, 0.50), 3)
cat("路径：", paste(z$path, collapse = " -> "), "\n")
cat("N =", z$n, " DLT =", z$dlt, " 各剂量人数：", paste(z$n_j, collapse = ","), "\n")

t_end <- Sys.time()
cat(sprintf("\n运行耗时：%.3f 秒\n", as.numeric(difftime(t_end, t_start, units = "secs"))))
cat(sprintf("R 版本：%s\n", R.version.string))
