# ============================================================
# 第 10 讲：敏感性分析：解放多重填补
# 教学实现，不是原书代码；模拟数据为教学构造，非原书数据。
# 运行：Rscript code/chapter-10.R
# ============================================================

local_lib <- "/Users/lerist/work/Rlib"
if (dir.exists(local_lib)) .libPaths(c(local_lib, .libPaths()))

set.seed(20261127)

rubin <- function(est, se) {
  K <- length(est)
  qbar <- mean(est)
  ubar <- mean(se^2)
  b <- var(est)
  Tv <- ubar + (1 + 1 / K) * b
  c(est = qbar, se = sqrt(Tv), df = (K - 1) * (1 + ubar / ((1 + 1 / K) * b))^2)
}

# ------------------------------------------------------------
cat("=== 1. 模式混合敏感性分析：δ 平移如何改变治疗效应 ===\n")
cat("教学构造：两臂试验，n = 1200，基线 X ~ N(0,1)，\n")
cat("Y = 0.3 + 0.5 X + 0.25 Z + e，e ~ N(0,1)；真实治疗效应 0.25。\n")
cat("缺失机制 logit P(R=1) = 1.4 - 0.4 X - 0.6 Z（MAR，自学组缺失更多）。\n")
cat("δ 先验：N(-0.21, 0.46^2)，两臂相关 ρ；K = 1000 次填补。\n\n")

n <- 1200
Z <- rbinom(n, 1, 0.5)
X <- rnorm(n)
Y <- 0.3 + 0.5 * X + 0.25 * Z + rnorm(n)
p_obs <- plogis(1.4 - 0.4 * X - 0.6 * Z)
R <- rbinom(n, 1, p_obs)
dat <- data.frame(Y = Y, X = X, Z = Z, R = R)
dat_obs <- dat[R == 1, ]

cat("缺失比例：对照臂 ", round(mean(R[Z == 0] == 0), 3),
    "，自学臂 ", round(mean(R[Z == 1] == 0), 3),
    "，总体 ", round(mean(R == 0), 3), "\n", sep = "")
cat("完整数据真实效应：0.250\n")
cat("完整记录估计：", sprintf("%.3f (%.3f)", coef(lm(Y ~ X + Z, data = dat_obs))[3],
                              summary(lm(Y ~ X + Z, data = dat_obs))$coefficients[3, 2]), "\n\n")

mi_delta <- function(K, rho, mu_delta = -0.21, sd_delta = 0.46) {
  Xobs <- cbind(1, dat_obs$X, dat_obs$Z)
  fit <- lm(Y ~ X + Z, data = dat_obs)
  bhat <- coef(fit)
  s2 <- summary(fit)$sigma^2
  V <- s2 * solve(crossprod(Xobs))
  nobs <- nrow(dat_obs)
  p <- length(bhat)
  Xmiss <- cbind(1, dat$X[R == 0], dat$Z[R == 0])
  Zmiss <- dat$Z[R == 0]
  est <- se <- numeric(K)
  for (k in 1:K) {
    s2k <- s2 * (nobs - p) / rchisq(1, nobs - p)
    bk <- MASS::mvrnorm(1, bhat, s2k * solve(crossprod(Xobs)))
    ystar <- as.vector(Xmiss %*% bk) + rnorm(nrow(Xmiss), 0, sqrt(s2k))
    # 从二元正态先验抽 (δ0, δ1)
    Sd <- matrix(c(1, rho, rho, 1), 2) * sd_delta^2
    d <- MASS::mvrnorm(1, c(mu_delta, mu_delta), Sd)
    ystar <- ystar + ifelse(Zmiss == 0, d[1], d[2])
    Yc <- dat$Y
    Yc[R == 0] <- ystar
    fk <- lm(Yc ~ X + Z, data = dat)
    est[k] <- coef(fk)[3]
    se[k] <- summary(fk)$coefficients[3, 2]
  }
  rubin(est, se)
}

cat(sprintf("%-24s %8s %8s %8s\n", "分析", "估计", "标准误", "95%区间"))
cr <- summary(lm(Y ~ X + Z, data = dat_obs))$coefficients[3, ]
cat(sprintf("%-24s %8.3f %8.3f %8s\n", "完整记录（MAR）", cr[1], cr[2],
            sprintf("(%.3f, %.3f)", cr[1] - 1.96 * cr[2], cr[1] + 1.96 * cr[2])))

mar <- mi_delta(1000, rho = 0, mu_delta = 0, sd_delta = 0)
cat(sprintf("%-24s %8.3f %8.3f %8s\n", "MI，MAR（δ = 0）", mar[1], mar[2],
            sprintf("(%.3f, %.3f)", mar[1] - 1.96 * mar[2], mar[1] + 1.96 * mar[2])))

for (rho in c(0, 0.5, 1)) {
  ans <- mi_delta(1000, rho = rho)
  cat(sprintf("%-24s %8.3f %8.3f %8s\n", paste0("MNAR，ρ = ", rho), ans[1], ans[2],
              sprintf("(%.3f, %.3f)", ans[1] - 1.96 * ans[2], ans[1] + 1.96 * ans[2])))
}
cat("\n读法：δ 先验均值 -0.21 同时作用于两臂的缺失值；由于自学组缺失更多，\n")
cat("两臂均值被下拉的幅度不同，治疗效应向 0 收缩。ρ 越大，两臂 δ 越同步，\n")
cat("治疗效应的标准误越小——这与原书表 10.2 的模式一致。\n\n")

# ------------------------------------------------------------
cat("=== 2. 信息锚定：缺失方差 σ_m^2 与 Rubin 方差给出的信息 ===\n")
cat("例 10.5：n = 100，n_d = 20，σ^2 = 1；估计量是均值。\n")
cat("主分析（MCAR）信息 = (n - n_d)/σ^2 = 80；完整数据信息 = 100。\n")
cat("敏感性分析假定缺失值方差为 σ_m^2；MI + Rubin 方差给出的信息为：\n")
cat("I(σ_m^2) = 1 / [{(n - n_d)σ^2 + n_d σ_m^2} / n^2]。\n\n")
n2 <- 100; nd <- 20; s2 <- 1
info <- function(sm2) n2^2 / ((n2 - nd) * s2 + nd * sm2)
cat(sprintf("%-12s %12s %12s\n", "σ_m^2", "信息", "与观测数据比"))
for (sm2 in c(0.5, 1, 1.5, 2.25, 3)) {
  cat(sprintf("%-12.2f %12.1f %12.2f\n", sm2, info(sm2), info(sm2) / ((n2 - nd) / s2)))
}
cat("\n交叉点：σ_m^2 = 1 时信息回到完整数据的 100；\n")
cat("σ_m^2 = 2.25 时信息回到观测数据的 80；再大方差，信息反而低于观测数据。\n")
cat("但 K -> ∞ 时 MI 估计量收敛到观测均值，真实频率方差是 σ^2/(n-n_d) = 1/80，\n")
cat("所以这种「信息随 σ_m^2 变化」是填补模型与分析模型不相容造成的表观现象。\n\n")

# ------------------------------------------------------------
cat("=== 3. 重要性加权：Carpenter 与 Beesley-Taylor 的模拟 ===\n")
cat("例 10.6 的教学重演：100 对 (Y1,Y2) ~ N(0, [[1,.5],[.5,1]])；\n")
cat("P(观测 Y2) = exp(Y1+Y2)/(1+exp(Y1+Y2))；真值 E(Y2) = 0。\n")
cat("R = 200 次重复；K = 10 与 50 次填补；α1 = α2 = 1（真值）。\n\n")

one_rep <- function(K) {
  n <- 100
  S <- matrix(c(1, 0.5, 0.5, 1), 2)
  D <- MASS::mvrnorm(n, c(0, 0), S)
  Y1 <- D[, 1]; Y2 <- D[, 2]
  p <- exp(Y1 + Y2) / (1 + exp(Y1 + Y2))
  R <- rbinom(n, 1, p)
  obs <- R == 1
  fit <- lm(Y2[obs] ~ Y1[obs])
  bhat <- coef(fit); s2 <- summary(fit)$sigma^2
  Xo <- cbind(1, Y1[obs]); Xm <- cbind(1, Y1[!obs])
  nobs <- sum(obs); pp <- 2
  thetas <- numeric(K)
  imps <- matrix(NA_real_, sum(!obs), K)
  for (k in 1:K) {
    s2k <- s2 * (nobs - pp) / rchisq(1, nobs - pp)
    bk <- MASS::mvrnorm(1, bhat, s2k * solve(crossprod(Xo)))
    imps[, k] <- as.vector(Xm %*% bk) + rnorm(sum(!obs), 0, sqrt(s2k))
    yc <- Y2; yc[!obs] <- imps[, k]
    thetas[k] <- mean(yc)
  }
  # Carpenter：按填补次数加权
  wk <- exp(-1 * colSums(imps))
  wk <- wk / sum(wk)
  carpenter <- sum(wk * thetas)
  # Beesley-Taylor：在个体层面归一化，再拟合加权均值
  wi <- exp(-1 * imps)
  wi <- wi / rowSums(wi)
  ystack <- c(rep(Y2[obs], K), as.vector(imps))
  wstack <- c(rep(1 / K, sum(obs) * K), as.vector(wi))
  beesley <- coef(lm(ystack ~ 1, weights = wstack))[1]
  c(mcar = mean(Y2[obs]), mar = mean(thetas), carpenter = carpenter, beesley = beesley)
}

for (K in c(10, 50)) {
  res <- do.call(rbind, replicate(200, one_rep(K), simplify = FALSE))
  cat(sprintf("K = %d：MCAR %.3f；MAR MI %.3f；Carpenter %.3f；Beesley-Taylor %.3f\n",
              K, mean(res[, 1]), mean(res[, 2]),
              mean(res[, 3]), mean(res[, 4])))
}
cat("\n读法：MCAR 约 0.5，MAR MI 约 0.33，两者都无法收敛到 0；\n")
cat("Carpenter 的填补级重加权把偏倚大幅去除，但 K 增大后可能过冲；\n")
cat("Beesley-Taylor 的个体级重加权收敛更快，K = 10 已明显更接近 0。\n")
cat("这与原书表 10.8 的结论方向一致（数值是本次教学模拟的实现）。\n")
