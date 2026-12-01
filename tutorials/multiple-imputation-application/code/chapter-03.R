# ============================================================
# 第 03 讲：定量数据的多重填补
# 教学实现，不是原书代码；模拟数据为教学构造，非原书数据。
# 运行：Rscript code/chapter-03.R
# ============================================================

local_lib <- "/Users/lerist/work/Rlib"
if (dir.exists(local_lib)) .libPaths(c(local_lib, .libPaths()))

cat("=== 1. 教学构造的单调缺失纵向数据 ===\n")
cat("n = 90，5 次访视（0, 2, 4, 8, 12 周），多元正态，AR(1) 协方差。\n")
cat("退出机制：第 3 次访视起，退出概率依赖上一次观测值；值越低越容易退出（MAR，单调）。\n\n")

set.seed(20261119)
n <- 90
mu <- c(2.55, 2.50, 2.44, 2.38, 2.32)
sd <- 0.33
rho <- 0.72
p <- 5
Sigma <- outer(1:p, 1:p, function(a, b) rho^abs(a - b)) * sd^2
Y <- MASS::mvrnorm(n, mu, Sigma)
Yobs <- Y
for (i in 1:n) {
  for (j in 3:p) {
    eta <- c(-1.80, -1.15, -1.15)[j - 2] - 1.1 * (Y[i, j - 1] - mu[j - 1]) / sd
    if (runif(1) < plogis(eta)) {
      Yobs[i, j:p] <- NA
      break
    }
  }
}
n_obs <- colSums(!is.na(Yobs))
cat("各次访视的观测人数：", paste(n_obs, collapse = " "), "\n")
cat("是否单调：", all(apply(is.na(Yobs), 1, function(z) !any(diff(z) < 0))), "\n\n")

# ---------- 序贯回归 MI（单调模式） ----------
seq_mi <- function(K, seed = 1) {
  set.seed(seed)
  est <- matrix(NA_real_, K, p)
  vars <- matrix(NA_real_, K, p)
  for (k in 1:K) {
    Yimp <- Yobs
    for (j in 3:p) {
      obs <- !is.na(Yobs[, j])
      X <- cbind(1, Yimp[, 1:(j - 1), drop = FALSE])
      fit <- lm(Yimp[obs, j] ~ X[obs, -1, drop = FALSE])
      bhat <- unname(coef(fit))
      V <- vcov(fit)
      s2 <- sum(resid(fit)^2) / df.residual(fit)
      dres <- df.residual(fit)
      s2star <- dres * s2 / rchisq(1, dres)
      bstar <- bhat + t(chol(s2star * V)) %*% rnorm(length(bhat))
      mis <- is.na(Yobs[, j])
      Xmis <- cbind(1, Yimp[, 1:(j - 1), drop = FALSE])
      Yimp[mis, j] <- as.vector(Xmis[mis, , drop = FALSE] %*% bstar) +
        rnorm(sum(mis), 0, sqrt(s2star))
    }
    est[k, ] <- colMeans(Yimp)
    vars[k, ] <- apply(Yimp, 2, var) / n
  }
  list(est = est, vars = vars)
}

pool_rubin <- function(est, vars) {
  K <- nrow(est)
  qbar <- colMeans(est)
  ubar <- colMeans(vars)
  b <- apply(est, 2, var)
  Tvar <- ubar + (1 + 1 / K) * b
  fmi <- (1 + 1/K) * b / Tvar
  df <- (K - 1) / fmi^2
  se <- sqrt(Tvar)
  lo <- qbar - qt(0.975, df) * se
  hi <- qbar + qt(0.975, df) * se
  data.frame(mean = qbar, se = se, fmi = fmi, lo = lo, hi = hi)
}

K <- 20
seqres <- seq_mi(K, 20261119)
seqpool <- pool_rubin(seqres$est, seqres$vars)

# ---------- FCS（mice） ----------
suppressMessages(library(mice))
imp <- mice(as.data.frame(Yobs), m = K, method = "norm", printFlag = FALSE,
            seed = 20261119)
ests <- matrix(NA_real_, K, p)
varsm <- matrix(NA_real_, K, p)
for (k in 1:K) {
  d <- complete(imp, k)
  ests[k, ] <- colMeans(d)
  varsm[k, ] <- apply(d, 2, var) / n
}
fcspool <- pool_rubin(ests, varsm)

# ---------- 完整记录与全部可得数据 ----------
completers <- complete.cases(Yobs)
cr <- colMeans(Yobs[completers, , drop = FALSE])
crse <- apply(Yobs[completers, , drop = FALSE], 2, sd) / sqrt(sum(completers))
av <- colMeans(Yobs, na.rm = TRUE)
avse <- apply(Yobs, 2, sd, na.rm = TRUE) / sqrt(n_obs)

cat("=== 2. 各次访视均值：真值、完整记录、全部可得、序贯 MI、FCS MI ===\n")
tab <- data.frame(
  访视 = c("0 周", "2 周", "4 周", "8 周", "12 周"),
  真值 = round(mu, 3),
  完整记录 = round(cr, 3),
  全部可得 = round(av, 3),
  序贯MI = round(seqpool$mean, 3),
  序贯SE = round(seqpool$se, 3),
  FCS_MI = round(fcspool$mean, 3),
  FCS_SE = round(fcspool$se, 3)
)
print(tab, row.names = FALSE, right = FALSE)
cat("\n完整记录人数 =", sum(completers), "；全部可得人数 =",
    paste(n_obs, collapse = " "), "\n\n")

cat("=== 3. 与真值的偏差 ===\n")
bias <- data.frame(
  访视 = c("0 周", "2 周", "4 周", "8 周", "12 周"),
  完整记录 = round(cr - mu, 3),
  全部可得 = round(av - mu, 3),
  序贯MI = round(seqpool$mean - mu, 3),
  FCS_MI = round(fcspool$mean - mu, 3)
)
print(bias, row.names = FALSE, right = FALSE)
cat("\n读法：完整记录只保留 5 次访视都完成的人，末期偏差最大；\n")
cat("全部可得在末期只用到幸存者，也偏高；MI 使用全部信息，偏差最小。\n\n")

cat("=== 4. FMI 与 95% 区间（序贯 MI） ===\n")
out <- data.frame(
  访视 = c("0 周", "2 周", "4 周", "8 周", "12 周"),
  mean = round(seqpool$mean, 3),
  se = round(seqpool$se, 3),
  fmi = round(seqpool$fmi, 3),
  lo = round(seqpool$lo, 3),
  hi = round(seqpool$hi, 3)
)
print(out, row.names = FALSE, right = FALSE)
cat("\n注：0 周与 2 周无缺失，FMI 接近 0，区间与完整数据几乎相同；\n")
cat("4 周以后 FMI 明显大于 0，区间随之变宽。FMI 不只由缺失人数决定，\n")
cat("还取决于该变量与其余变量的关联强度与缺失机制。\n\n")

cat("=== 5. 二元正态的条件分布（图 3.2 的数值核对） ===\n")
rho0 <- 0.7
y1 <- 1.0
cm <- rho0 * y1
cv <- 1 - rho0^2
cat("标准化二元正态，rho =", rho0, "，给定 Y1 =", y1, "：\n")
cat("E(Y2 | Y1) =", round(cm, 4), "；Var(Y2 | Y1) =", round(cv, 4),
    "；SD =", round(sqrt(cv), 4), "\n")
cat("条件均值 = rho * (sigma2/sigma1) * (y1 - mu1) + mu2；\n")
cat("条件方差 = sigma2^2 * (1 - rho^2)。\n")
