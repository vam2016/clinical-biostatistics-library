# ============================================================
# 第 06 讲：非线性关系、交互作用与派生变量
# 教学实现，不是原书代码；模拟数据为教学构造，非原书数据。
# 运行：Rscript code/chapter-06.R
# ============================================================

local_lib <- "/Users/lerist/work/Rlib"
if (dir.exists(local_lib)) .libPaths(c(local_lib, .libPaths()))

suppressMessages(library(MASS))

cat("=== 1. 交互模型的模拟：完整记录、先填补后变换、SMC ===\n")
cat("真值：X1 ~ Bern(0.5)；X2|X1 ~ Bern(0.25 + 0.5 X1)；\n")
cat("Y = X1 + X2 + X1 X2 + N(0,1)，n = 2000。\n")
cat("缺失：MCAR 下 X1、X2 各 50%；MAR 下 logit Pr(观测) = 0.3 - 0.6 (Y-mean(Y))/sd(Y)。\n")
cat("每种 MI 用 K = 10 次填补，重复 100 次。\n\n")

n <- 2000
K <- 10
R <- 100
burn <- 20
thin <- 3

pool_rubin <- function(est, vars) {
  Kk <- nrow(est)
  qbar <- colMeans(est)
  ubar <- colMeans(vars)
  bb <- apply(est, 2, var)
  Tvar <- ubar + (1 + 1/Kk) * bb
  df <- (Kk - 1) * (1 + ubar / ((1 + 1/Kk) * bb))^2
  se <- sqrt(Tvar)
  cbind(est = qbar, se = se, lo = qbar - qt(0.975, df) * se,
        hi = qbar + qt(0.975, df) * se)
}

gen_data <- function(mech) {
  X1 <- rbinom(n, 1, 0.5)
  X2 <- rbinom(n, 1, 0.25 + 0.5 * X1)
  Y <- X1 + X2 + X1 * X2 + rnorm(n)
  if (mech == "MCAR") {
    o1 <- runif(n) < 0.5
    o2 <- runif(n) < 0.5
  } else {
    z <- (Y - mean(Y)) / sd(Y)
    o1 <- runif(n) < plogis(0.3 - 0.6 * z)
    o2 <- runif(n) < plogis(0.3 - 0.6 * z)
  }
  list(X1 = X1, X2 = X2, Y = Y, o1 = o1, o2 = o2)
}

fit_sub <- function(X1, X2, Y) {
  fit <- lm(Y ~ X1 * X2)
  list(est = coef(fit), var = diag(vcov(fit)))
}

mi_itt <- function(dat) {
  X1 <- dat$X1; X2 <- dat$X2; Y <- dat$Y; o1 <- dat$o1; o2 <- dat$o2
  X1[!o1] <- rbinom(sum(!o1), 1, mean(X1[o1]))
  X2[!o2] <- rbinom(sum(!o2), 1, mean(X2[o2]))
  est <- matrix(NA, K, 4); vv <- matrix(NA, K, 4); idx <- 0
  for (it in 1:(burn + thin * K)) {
    f1 <- glm(X1 ~ X2 + Y, family = binomial,
              data = data.frame(X1 = X1[o1], X2 = X2[o1], Y = Y[o1]))
    b1 <- MASS::mvrnorm(1, coef(f1), vcov(f1))
    p1 <- plogis(b1[1] + b1[2] * X2[!o1] + b1[3] * Y[!o1])
    X1[!o1] <- rbinom(sum(!o1), 1, p1)
    f2 <- glm(X2 ~ X1 + Y, family = binomial,
              data = data.frame(X2 = X2[o2], X1 = X1[o2], Y = Y[o2]))
    b2 <- MASS::mvrnorm(1, coef(f2), vcov(f2))
    p2 <- plogis(b2[1] + b2[2] * X1[!o2] + b2[3] * Y[!o2])
    X2[!o2] <- rbinom(sum(!o2), 1, p2)
    if (it > burn && (it - burn) %% thin == 0) {
      idx <- idx + 1
      f <- fit_sub(X1, X2, Y)
      est[idx, ] <- f$est; vv[idx, ] <- f$var
    }
  }
  pool_rubin(est, vv)
}

mi_smc <- function(dat) {
  X1 <- dat$X1; X2 <- dat$X2; Y <- dat$Y; o1 <- dat$o1; o2 <- dat$o2
  X1[!o1] <- rbinom(sum(!o1), 1, mean(X1[o1]))
  X2[!o2] <- rbinom(sum(!o2), 1, mean(X2[o2]))
  est <- matrix(NA, K, 4); vv <- matrix(NA, K, 4); idx <- 0
  for (it in 1:(burn + thin * K)) {
    # 1. 实质模型参数
    f <- lm(Y ~ X1 * X2)
    bh <- coef(f); V <- vcov(f); df <- f$df.residual
    s2 <- sum(resid(f)^2) / df
    s2s <- df * s2 / rchisq(1, df)
    bs <- MASS::mvrnorm(1, bh, s2s * V)
    # 2. 边际模型 X1|X2 与 X2|X1
    m1 <- glm(X1 ~ X2, family = binomial,
              data = data.frame(X1 = X1, X2 = X2))
    b1 <- MASS::mvrnorm(1, coef(m1), vcov(m1))
    m2 <- glm(X2 ~ X1, family = binomial,
              data = data.frame(X2 = X2, X1 = X1))
    b2 <- MASS::mvrnorm(1, coef(m2), vcov(m2))
    # 3. 逐个缺失 X1：P(X1|Y,X2) ∝ f(Y|X1,X2) P(X1|X2)
    for (i in which(!o1)) {
      p11 <- plogis(b1[1] + b1[2] * X2[i])
      eta1 <- bs[1] + bs[2] + bs[3] * X2[i] + bs[4] * X2[i]
      eta0 <- bs[1] + bs[3] * X2[i]
      l1 <- dnorm(Y[i], eta1, sqrt(s2s)); l0 <- dnorm(Y[i], eta0, sqrt(s2s))
      post1 <- l1 * p11 / (l1 * p11 + l0 * (1 - p11))
      X1[i] <- rbinom(1, 1, post1)
    }
    # 4. 逐个缺失 X2：P(X2|Y,X1) ∝ f(Y|X1,X2) P(X2|X1)
    for (i in which(!o2)) {
      p21 <- plogis(b2[1] + b2[2] * X1[i])
      eta1 <- bs[1] + bs[2] * X1[i] + bs[3] + bs[4] * X1[i]
      eta0 <- bs[1] + bs[2] * X1[i]
      l1 <- dnorm(Y[i], eta1, sqrt(s2s)); l0 <- dnorm(Y[i], eta0, sqrt(s2s))
      post1 <- l1 * p21 / (l1 * p21 + l0 * (1 - p21))
      X2[i] <- rbinom(1, 1, post1)
    }
    if (it > burn && (it - burn) %% thin == 0) {
      idx <- idx + 1
      f <- fit_sub(X1, X2, Y)
      est[idx, ] <- f$est; vv[idx, ] <- f$var
    }
  }
  pool_rubin(est, vv)
}

run_sim <- function(mech) {
  truth <- c(0, 1, 1, 1)  # intercept, X1, X2, X1:X2
  res <- list(CR = matrix(NA, R, 8), ITT = matrix(NA, R, 8),
              SMC = matrix(NA, R, 8))
  for (r in 1:R) {
    dat <- gen_data(mech)
    cc <- dat$o1 & dat$o2
    f <- fit_sub(dat$X1[cc], dat$X2[cc], dat$Y[cc])
    res$CR[r, ] <- c(f$est, sqrt(f$var))
    a <- mi_itt(dat); res$ITT[r, ] <- c(a[, "est"], a[, "se"])
    a <- mi_smc(dat); res$SMC[r, ] <- c(a[, "est"], a[, "se"])
  }
  out <- NULL
  for (m in names(res)) {
    A <- res[[m]]; est <- A[, 1:4]; se <- A[, 5:8]
    bias <- colMeans(est) - truth
    empse <- apply(est, 2, sd)
    cover <- colMeans(abs(est - matrix(truth, R, 4, byrow = TRUE)) <= 1.96 * se)
    out <- rbind(out, data.frame(method = m,
                                 b_int = bias[1], b_X1 = bias[2],
                                 b_X2 = bias[3], b_intx = bias[4],
                                 se_intx = empse[4], cov_intx = cover[4]))
  }
  out
}

res_mcar <- run_sim("MCAR")
cat("MCAR（偏倚；交互项的经验标准误与覆盖率）:\n")
print(res_mcar, row.names = FALSE, digits = 3)

res_mar <- run_sim("MAR")
cat("\nMAR:\n")
print(res_mar, row.names = FALSE, digits = 3)

cat("\n读法：先填补后变换把交互项向 0 拉（负偏），SMC 的交互项偏倚最小；\n")
cat("完整记录在 MCAR 下无偏、MAR 下主效应与交互项都有偏。\n\n")

cat("=== 2. 比值：分母接近 0 时的组件式填补 ===\n")
set.seed(20261119)
n2 <- 500
num <- rnorm(n2, 50, 8)
den <- rlnorm(n2, 2.0, 0.65)
ratio <- num / den
mis <- runif(n2) < 0.3

fd <- lm(den ~ num, data = data.frame(den = den[!mis], num = num[!mis]))
bh <- coef(fd); V <- vcov(fd); df <- fd$df.residual
s2 <- sum(resid(fd)^2) / df
s2s <- df * s2 / rchisq(1, df)
bs <- MASS::mvrnorm(1, bh, s2s * V)
den_imp <- den
den_imp[mis] <- bs[1] + bs[2] * num[mis] + rnorm(sum(mis), 0, sqrt(s2s))
ratio_naive <- num / den_imp

fl <- lm(log(den) ~ log(num), data = data.frame(den = den[!mis], num = num[!mis]))
bh2 <- coef(fl); V2 <- vcov(fl); df2 <- fl$df.residual
s22 <- sum(resid(fl)^2) / df2
s2s2 <- df2 * s22 / rchisq(1, df2)
bs2 <- MASS::mvrnorm(1, bh2, s2s2 * V2)
den_log <- den
den_log[mis] <- exp(bs2[1] + bs2[2] * log(num[mis]) + rnorm(sum(mis), 0, sqrt(s2s2)))
ratio_log <- num / den_log

cat("观测到的分母摘要：min =", round(min(den), 3),
    "，1% 分位 =", round(quantile(den, 0.01), 3), "\n")
cat("组件式正态填补：负分母", sum(den_imp < 0), "个；最小分母",
    signif(min(den_imp), 3), "；最大比值", signif(max(ratio_naive), 4), "\n")
cat("对数尺度填补：负分母", sum(den_log < 0), "个；最小分母",
    signif(min(den_log), 3), "；最大比值", signif(max(ratio_log), 4), "\n")
cat("观测比值的 99.5% 分位：", signif(quantile(ratio, 0.995), 4),
    "；对数填补后：", signif(quantile(ratio_log, 0.995), 4), "\n")
cat("说明：组件式填补一旦把分母填成接近 0 或负值，比值会出现极大杠杆；\n")
cat("对数尺度填补天然保持分母为正，尾部也稳定得多。\n\n")

cat("=== 3. 离散协变量的 SMC 直接抽样公式（练习 6.2 的数值核对） ===\n")
px <- c(0.4, 0.6)
eta <- c(-0.3, 0.7)
y0 <- 1
lik <- plogis(eta)^y0 * (1 - plogis(eta))^(1 - y0)
post <- lik * px
post <- post / sum(post)
cat("P(X=1)=0.4, P(X=2)=0.6；logit P(Y=1|X=1)=-0.3, X=2: 0.7；观测 Y=1。\n")
cat("似然：", paste(round(lik, 4), collapse = "  "),
    "；后验 P(X=s|Y)：", paste(round(post, 4), collapse = "  "), "\n")
cat("直接按后验概率抽签即可；连续 X 时把求和换成积分，就需要拒绝抽样。\n")
