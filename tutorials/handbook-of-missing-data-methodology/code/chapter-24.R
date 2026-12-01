# 第 24 章 模型诊断
# 本次实跑使用 R 4.6.0 + nlme + survival（survival::pbcseq 是原书 PBC 数据的公开版本，
# 1945 条观测与原书一致）。AIDS 受试者级数据不在本机（JM 包未安装、无网络），
# 表 24.1 只做算术一致性核对，不重新拟合。
# 教学实现部分（多重填补残差）不是原书代码：原书用随机访视过程的 frailty 模型，
# 这里为了在 base R + nlme 内可复现，改用固定网格 + 参数渐近正态抽样的简化方案。
.libPaths(c("/Users/lerist/work/Rlib", .libPaths()))
suppressPackageStartupMessages({ library(survival); library(nlme) })

cat("== 1. PBC 数据核对（survival::pbcseq）==\n")
p <- pbcseq
p$t <- p$day / 365.25
p$Dpmc <- as.integer(p$trt == 1)
cat(sprintf("观测数 %d，受试者 %d\n", nrow(p), length(unique(p$id))))
cat(sprintf("每人访视数：均值 %.2f，标准差 %.2f\n",
            mean(table(p$id)), sd(table(p$id))))
cat("治疗组人数（按受试者）：\n")
print(table(tapply(p$trt, p$id, function(x) x[1])))
ev <- tapply(p$status, p$id, function(x) x[1])
cat(sprintf("移植或死亡 %d 人，占 %.1f%%\n", sum(ev > 0), 100 * mean(ev > 0)))

cat("\n== 2. 表 24.2 复现：PBC 线性混合模型 ==\n")
fit <- lme(log(bili) ~ t + I(t^2) + Dpmc:t + Dpmc:I(t^2),
           random = ~ t + I(t^2) | id, data = p, method = "ML",
           control = lmeControl(opt = "optim", maxIter = 200, msMaxIter = 200))
tab <- summary(fit)$tTable
cat(sprintf("%-14s %10s %10s %10s\n", "参数", "估计", "标准误", "p 值"))
for (i in 1:nrow(tab)) {
  cat(sprintf("%-14s %10.4f %10.4f %10.4f\n",
              rownames(tab)[i], tab[i, 1], tab[i, 2], tab[i, 5]))
}
D <- as.matrix(getVarCov(fit, type = "random.effects"))
sig2 <- fit$sigma^2
sdd <- sqrt(diag(D))
cors <- D / outer(sdd, sdd)
cat(sprintf("残差 SD = %.4f；随机效应 SD = %.4f / %.4f / %.4f\n",
            fit$sigma, sdd[1], sdd[2], sdd[3]))
cat(sprintf("随机效应相关 = %.3f / %.3f / %.3f\n",
            cors[1, 2], cors[1, 3], cors[2, 3]))

cat("\n表 24.2 书中值与本次复现的差（固定效应）：\n")
book <- c(0.513, 0.161, 0.001, 0.010, -0.002)
got  <- tab[, 1]
for (i in 1:5) cat(sprintf("  %-4s 书 %+.3f，本次 %+.4f，差 %+.4f\n",
                           c("b0","b1","b2","b3","b4")[i], book[i], got[i], got[i] - book[i]))
cat(sprintf("最大绝对差 = %.4f\n", max(abs(got - book))))

fit0 <- lme(log(bili) ~ t + I(t^2), random = ~ t + I(t^2) | id,
            data = p, method = "ML",
            control = lmeControl(opt = "optim", maxIter = 200, msMaxIter = 200))
lrt <- 2 * (as.numeric(logLik(fit)) - as.numeric(logLik(fit0)))
cat(sprintf("H0: b3 = b4 = 0 的 LRT = %.3f，df = 2，p = %.4f（书 0.234 / 0.8895）\n",
            lrt, pchisq(lrt, 2, lower.tail = FALSE)))

cat("\n== 3. 表 24.1 的算术核对（AIDS 数据不在本机）==\n")
aids <- data.frame(est = c(7.148, -0.138, 0.012, 4.869, 0.861),
                   se  = c(0.222, 0.024, 0.033, 0.143, 0.009),
                   row.names = c("b0", "b1", "b2", "sigma", "phi"))
aids$z <- aids$est / aids$se
aids$p <- 2 * pnorm(-abs(aids$z))
print(round(aids, 4))
cat("书中 b2 的 p = 0.7173；由 0.012/0.033 得 z = 0.364，p = ",
    sprintf("%.4f", aids["b2", "p"]), "\n", sep = "")

cat("\n== 4. PBC 观测残差的系统趋势 ==\n")
X <- model.matrix(~ t + I(t^2) + Dpmc:t + Dpmc:I(t^2), data = p)
beta_hat <- fixef(fit)
fitm <- as.vector(X %*% beta_hat)
r_obs <- log(p$bili) - fitm
q <- cut(fitm, breaks = quantile(fitm, probs = 0:5/5), include.lowest = TRUE)
cat("按边际拟合值五分位分组的平均边际残差：\n")
print(round(tapply(r_obs, q, mean), 3))
cat(sprintf("最低与最高五分位的差 = %.3f\n",
            tapply(r_obs, q, mean)[1] - tapply(r_obs, q, mean)[5]))

b_hat <- ranef(fit)
names(b_hat) <- c("b0", "b1", "b2")
fit_s <- fitm + rowSums(b_hat[as.character(p$id), ] * cbind(1, p$t, p$t^2))
r_sub <- log(p$bili) - fit_s
q2 <- cut(fit_s, breaks = quantile(fit_s, probs = 0:5/5), include.lowest = TRUE)
cat("按受试者特异拟合值五分位分组的平均条件残差：\n")
print(round(tapply(r_sub, q2, mean), 3))

cat("\n== 5. 多重填补残差：固定网格的简化教学实现 ==\n")
set.seed(20261120)
L <- 5
Vb <- vcov(fit)
D <- as.matrix(getVarCov(fit, type = "random.effects"))
sig2 <- fit$sigma^2
ids <- unique(p$id)
last_day <- tapply(p$day, p$id, max)
trt_id <- tapply(p$Dpmc, p$id, function(x) x[1])
t_max <- max(p$futime) / 365.25

imp_r <- imp_f <- numeric(0)
n_skipped <- 0
for (l in 1:L) {
  beta_l <- MASS::mvrnorm(1, beta_hat, Vb)
  for (ii in ids) {
    rows <- which(p$id == ii)
    Zi <- cbind(1, p$t[rows], p$t[rows]^2)
    Ci <- sig2 * solve(crossprod(Zi) + sig2 * solve(D))
    b_l <- MASS::mvrnorm(1, as.numeric(b_hat[as.character(ii), ]), Ci)
    t0 <- last_day[as.character(ii)] / 365.25
    if (t0 >= t_max - 0.5) { n_skipped <- n_skipped + 1; next }
    tg <- seq(t0 + 0.5, t_max, by = 0.5)
    Xg <- cbind(1, tg, tg^2, trt_id[as.character(ii)] * tg,
                trt_id[as.character(ii)] * tg^2)
    Zg <- cbind(1, tg, tg^2)
    yg <- as.vector(Xg %*% beta_l) + as.vector(Zg %*% b_l) + rnorm(length(tg), 0, sqrt(sig2))
    imp_r <- c(imp_r, yg - as.vector(Xg %*% beta_hat))
    imp_f <- c(imp_f, as.vector(Xg %*% beta_hat))
  }
}
cat(sprintf("填补网格：从末次访视后 0.5 年起、每 0.5 年一格、一直补到研究终点 t_max = %.1f 年\n",
            t_max))
cat(sprintf("（原书同样在终点事件之后填补，只把填补值当作诊断装置；跳过 %d 个受试者-次）\n",
            n_skipped))
cat(sprintf("填补点数：L=%d 次填补合计 %d，观测残差 %d\n",
            L, length(imp_r), length(r_obs)))
all_r <- c(r_obs, imp_r); all_f <- c(fitm, imp_f)
w <- c(rep(1, length(r_obs)), rep(1 / L, length(imp_r)))
q3 <- cut(all_f, breaks = quantile(fitm, probs = 0:5/5), include.lowest = TRUE)
mw <- tapply(all_r * w, q3, sum) / tapply(w, q3, sum)
cat("填补后加权平均残差（同一组分位）：\n")
print(round(mw, 3))
cat(sprintf("加权后最低与最高五分位的差 = %.3f\n", mw[1] - mw[5]))
mu <- tapply(all_r, q3, mean)
cat("同一组分位但不加权的平均残差：\n")
print(round(mu, 3))
cat(sprintf("不加权时最低与最高五分位的差 = %.3f\n", mu[1] - mu[5]))

lo_w <- loess(all_r ~ all_f, weights = w, span = 0.75, degree = 1)
lo_u <- loess(all_r ~ all_f, weights = rep(1, length(all_r)), span = 0.75, degree = 1)
lo_o <- loess(r_obs ~ fitm, span = 0.75, degree = 1)
grid <- seq(quantile(fitm, 0.05), quantile(fitm, 0.95), length.out = 60)
cat(sprintf("观测残差 loess 在低端与高端的差 = %.3f\n",
            predict(lo_o, min(grid)) - predict(lo_o, max(grid))))
cat(sprintf("完整（加权）残差 loess 在同一网格上的端点差 = %.3f\n",
            predict(lo_w, min(grid)) - predict(lo_w, max(grid))))
cat(sprintf("完整但不加权时 loess 的端点差 = %.3f\n",
            predict(lo_u, min(grid)) - predict(lo_u, max(grid))))

cat("\n全部完成。第 2 节为原书表 24.2 的真实复现；第 5 节为教学简化实现。\n")
