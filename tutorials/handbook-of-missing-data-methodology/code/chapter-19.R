# chapter-19.R —— 第 19 章 结合多重填补的敏感性分析（Carpenter & Kenward）
#
# 说明：
# 1. 本脚本是「教学实现，不是原书代码」。原书三项应用（同行评审试验、
#    青年队列研究、哮喘试验）的受试者级数据均未公开；本脚本只使用书中
#    表 19.1、表 19.2、表 19.5、表 19.8 的汇总数字做算术核对，其余用
#    教学构造数据演示算法的机制。
# 2. 第 1 节用表 19.1 的缺失比例核查表 19.2 的标准误放大：只含先验
#    诱导方差，不含抽样变异与参数不确定性，故只作量级核对。
# 3. 第 2 节验证式 (19.18) 的重要性权重恒等式（网格 + 蒙特卡洛）。
# 4. 第 3 节用 Weibull 生存数据演示 19.3.3 的 NCAR 填补算法：δ=1 应
#    复现观测 Kaplan–Meier，δ>1 应提高死亡率。
# 5. 第 4-7 节构造一个两臂纵向试验（教学构造，非原书数据），演示
#    Δ 方法、参照基准填补与重加权。所有模拟数字不是原书数字。
# 6. 运行：Rscript code/chapter-19.R > /tmp/out19.txt 2>&1

.libPaths(c("/Users/lerist/work/Rlib", .libPaths()))
set.seed(1901)

## ---------- 通用工具 ----------
rwish <- function(df, S) {           # W_p(df, S)
  p <- nrow(S); L <- t(chol(S))
  A <- matrix(0, p, p)
  diag(A) <- sqrt(rchisq(p, df - (1:p) + 1))
  if (p > 1) for (i in 2:p) for (j in 1:(i - 1)) A[i, j] <- rnorm(1)
  L %*% (A %*% t(A)) %*% t(L)
}
riwish <- function(df, S) solve(rwish(df, solve(S)))
rubin <- function(est, se) {
  m <- mean(est); W <- mean(se^2); B <- var(est)
  c(est = m, se = sqrt(W + (1 + 1 / length(est)) * B))
}
em_mvn <- function(Y, iter = 300) {  # 单调缺失下的多元正态 EM
  n <- nrow(Y); p <- ncol(Y)
  mu <- colMeans(Y, na.rm = TRUE)
  cc <- Y[complete.cases(Y), , drop = FALSE]
  S <- if (nrow(cc) > p + 2) cov(cc) else diag(1, p)
  for (it in 1:iter) {
    T1 <- matrix(0, p, p); T2 <- numeric(p)
    for (i in 1:n) {
      o <- which(!is.na(Y[i, ])); m <- setdiff(1:p, o)
      yi <- Y[i, o]
      if (length(m) == 0) {
        T1 <- T1 + tcrossprod(yi); T2 <- T2 + yi
      } else {
        cm <- mu[m] + S[m, o, drop = FALSE] %*% solve(S[o, o, drop = FALSE]) %*% (yi - mu[o])
        Cm <- S[m, m, drop = FALSE] - S[m, o, drop = FALSE] %*%
          solve(S[o, o, drop = FALSE]) %*% S[o, m, drop = FALSE]
        full <- numeric(p); full[o] <- yi; full[m] <- cm
        T1 <- T1 + tcrossprod(full); T1[m, m] <- T1[m, m] + Cm
        T2 <- T2 + full
      }
    }
    mu <- T2 / n
    S <- T1 / n - tcrossprod(mu)
  }
  list(mu = mu, Sigma = S)
}

cat("== 1. 表 19.2 的标准误放大：用表 19.1 的缺失比例做先验算术 ==\n")
n0 <- 162 + 11; n1 <- 120 + 46
pi0 <- 162 / n0; pi1 <- 120 / n1
sd_d <- 0.46; se_mar <- 0.070
cat(sprintf("对照组缺失比例 1-pi0 = %.4f (11/%d)；邮寄组 1-pi1 = %.4f (46/%d)\n",
            1 - pi0, n0, 1 - pi1, n1))
cat("先验 (19.4)：均值 (-0.21,-0.21)，SD 0.46，相关 rho。\n")
cat("校正符号后的 (19.5) 下，两组未观测均值各减 delta_a，故对比的随机漂移为 delta0-delta1。\n")
cat("Var(delta0-delta1) = 0.46^2 * [(1-pi0)^2 + (1-pi1)^2 - 2*rho*(1-pi0)*(1-pi1)]\n")
cat("rho    Var(漂移)   SD(漂移)   合成 SE    书中 SE\n")
for (rho in c(0, 0.5, 1)) {
  v <- sd_d^2 * ((1 - pi0)^2 + (1 - pi1)^2 - 2 * rho * (1 - pi0) * (1 - pi1))
  cat(sprintf("%.1f    %.5f     %.4f      %.4f      %s\n",
              rho, v, sqrt(v), sqrt(se_mar^2 + v),
              c("0.151", "0.167", "0.134")[which(c(0, 0.5, 1) == rho)]))
}
cat("读法：rho 越小，两组 delta 越独立，对比的漂移方差越大；rho=1 时两 delta 同步，\n")
cat("      对比只受 (1-pi1)-(1-pi0) 的差驱动，放大最小。数量级与表 19.2 一致。\n")

cat("\n== 2. 验证式 (19.18)：f(Z1|Z2,R=0)/f(Z1|Z2,R=1) 正比于 exp(-alpha1*Z1) ==\n")
a0 <- 0.5; a1 <- 0.8; a2 <- 0.3; z2 <- 0.7
z1g <- seq(-3, 3, length.out = 1201)
f_j <- dnorm(z1g, 0.5 * z2, sqrt(1 - 0.25))
p_mar <- plogis(a0 + a1 * z1g + a2 * z2)
p_nmar <- 1 - p_mar
ratio <- (f_j * p_nmar) / (f_j * p_mar)
cst <- ratio / exp(-a1 * z1g)
cat(sprintf("网格上的比值/exp(-alpha1*Z1)：最小 %.12f，最大 %.12f，相对波动 %.2e\n",
            min(cst), max(cst), max(cst) / min(cst) - 1))
# 蒙特卡洛：从 MAR 条件分布抽，按 exp(-alpha1*Z1) 加权，与 NMAR 条件分布比较
set.seed(1902)
Nmc <- 200000
z1_mar <- rnorm(Nmc, 0.5 * z2, sqrt(1 - 0.25))
w <- plogis(a0 + a1 * z1_mar + a2 * z2)
keep <- runif(Nmc) < w                 # 选择出 R=1 的样本 = MAR 条件
z1_obs <- z1_mar[keep]
wt <- exp(-a1 * z1_obs); wt <- wt / sum(wt)
true_mean <- sum(z1g * f_j * p_nmar) / sum(f_j * p_nmar)
cat(sprintf("MAR 抽样均值 %.4f；加权后 %.4f；NMAR 条件均值（网格）%.4f\n",
            mean(z1_obs), sum(wt * z1_obs), true_mean))
cat("读法：权重只需 alpha1，alpha0、alpha2 在归一化中抵消，与式 (19.18) 一致。\n")

cat("\n== 3. Weibull NCAR 填补：δ=1 复现观测 KM，δ=6 提高死亡率 ==\n")
suppressPackageStartupMessages(library(survival))
set.seed(1903)
nw <- 400; x <- rbinom(nw, 1, 0.5)
gamma0 <- 1.5; mu0 <- log(14) - 0.4 * x
Tt <- exp(mu0) * (-log(runif(nw)))^(1 / gamma0)
Cc <- runif(nw, 5, 30)
Yw <- pmin(Tt, Cc); ev <- as.integer(Tt <= Cc)
fitw <- survreg(Surv(Yw, ev) ~ x, dist = "weibull")
th <- c(coef(fitw), log(fitw$scale))
Vw <- vcov(fitw)
cat(sprintf("Weibull 拟合：mu=%.3f, beta=%.3f, gamma=%.3f；删失比例 %.1f%%\n",
            th[1], th[2], 1 / exp(th[3]), 100 * mean(ev == 0)))
trueS <- mean(exp(-exp(-gamma0 * mu0) * 12^gamma0))
km0 <- survfit(Surv(Yw, ev) ~ 1)
S0 <- summary(km0, times = 12)
cat(sprintf("观测 KM 一年生存 = %.3f (SE %.3f)；真实一年生存 = %.3f\n",
            S0$surv, S0$std.err, trueS))
impute_ncar <- function(delta, K = 200) {
  est <- se <- numeric(K)
  for (k in 1:K) {
    L <- t(chol(Vw)); thk <- th + L %*% rnorm(3)
    muk <- thk[1]; bk <- thk[2]; gk <- 1 / exp(thk[3])
    rate <- exp(-gk * (muk + bk * x))
    Yc <- Yw; ec <- ev
    cens <- which(ev == 0)
    u <- runif(length(cens))
    ti <- (Cc[cens]^gk - log(u) / (delta * rate[cens]))^(1 / gk)
    Yc[cens] <- ti; ec[cens] <- 1L
    km <- survfit(Surv(Yc, ec) ~ 1)
    s <- summary(km, times = 12)
    est[k] <- s$surv; se[k] <- s$std.err
  }
  rubin(est, se)
}
for (dd in c(1, 6)) {
  r <- impute_ncar(dd, K = 200)
  cat(sprintf("δ=%d：一年生存 %.3f (SE %.3f)，一年死亡 %.1f%%\n",
              dd, r[1], r[2], 100 * (1 - r[1])))
}
cat("读法：δ=1 的填补结果与观测 KM 接近（理论要求）；δ=6 时死亡明显上升，\n")
cat("      对应表 19.5 中 Lighthouse 研究 δ=6 的方向（原书 10.9% → 16.9%）。\n")

cat("\n== 4. 教学纵向试验：均值剖面与参照基准填补的协方差构造 ==\n")
weeks <- c(0, 2, 4, 8, 12); nt <- length(weeks)
mu_p <- c(1.60, 1.62, 1.60, 1.57, 1.54)
mu_a <- c(1.60, 1.78, 1.88, 1.92, 1.94)
Sig_p <- 0.42^2 * 0.70^(abs(outer(weeks, weeks, "-")) / 2)
Sig_a <- 0.50^2 * 0.70^(abs(outer(weeks, weeks, "-")) / 2)
d <- 3                                  # 第 4 周后偏离：前 3 个时点已观测
make_j2r <- function(R, A, d) {
  R11 <- R[1:d, 1:d]; R12 <- R[1:d, (d+1):nt]
  R21 <- R[(d+1):nt, 1:d]; R22 <- R[(d+1):nt, (d+1):nt]
  A11 <- A[1:d, 1:d]
  S11 <- A11
  S21 <- R21 %*% solve(R11) %*% A11
  S12 <- t(S21)
  S22 <- R22 - R21 %*% solve(R11) %*% (R11 - A11) %*% solve(R11) %*% R12
  St <- rbind(cbind(S11, S12), cbind(S21, S22))
  list(S = St, S21 = S21, S11 = S11)
}
j2r_p <- make_j2r(Sig_p, Sig_a, d)      # 安慰剂偏离者，参照=活性组
cat("J2R 约束核对（安慰剂偏离者，参照=活性）：\n")
cat(sprintf("  ||Sigma11-A11|| = %.2e；||Sigma21 Sigma11^-1 - R21 R11^-1|| = %.2e\n",
            max(abs(j2r_p$S[1:d, 1:d] - Sig_a[1:d, 1:d])),
            max(abs(j2r_p$S21 %*% solve(j2r_p$S11) -
                      Sig_a[(d+1):nt, 1:d] %*% solve(Sig_a[1:d, 1:d])))))
cat(sprintf("  最小特征值 = %.4f（正定）\n", min(eigen(j2r_p$S, symmetric = TRUE)$values)))
# 五种方案下，一位“零残差”安慰剂偏离者的条件后验均值
cond_mean <- function(mut, St, pre) {
  mut[(d+1):nt] + St[(d+1):nt, 1:d, drop = FALSE] %*%
    solve(St[1:d, 1:d, drop = FALSE]) %*% (pre - mut[1:d])
}
prof <- list()
prof[["Randomised-arm MAR"]] <- cond_mean(mu_p, Sig_p, mu_p[1:d])
prof[["Jump to reference (active)"]] <- cond_mean(c(mu_p[1:d], mu_a[(d+1):nt]), j2r_p$S, mu_p[1:d])
incr <- c(mu_p[1:d], mu_p[d] + (mu_a[(d+1):nt] - mu_a[d]))
prof[["Copy increments in reference"]] <- cond_mean(incr, j2r_p$S, mu_p[1:d])
prof[["Last mean carried forward"]] <- cond_mean(c(mu_p[1:d], rep(mu_p[d], nt - d)), Sig_p, mu_p[1:d])
prof[["Copy reference (active)"]] <- cond_mean(mu_a, Sig_a, mu_p[1:d])
cat("一位零残差安慰剂偏离者的第 8/12 周条件均值：\n")
for (nm in names(prof)) cat(sprintf("  %-32s %.3f  %.3f\n", nm, prof[[nm]][1], prof[[nm]][2]))

# 生成教学试验：退出概率依赖未观测的第 12 周值（MNAR，教学构造）
set.seed(1904)
n_arm <- 90
gen_arm <- function(n, mu, S) {
  L <- t(chol(S)); matrix(mu, n, nt, byrow = TRUE) + matrix(rnorm(n * nt), n, nt) %*% L
}
Yp <- gen_arm(n_arm, mu_p, Sig_p); Ya <- gen_arm(n_arm, mu_a, Sig_a)
Yp_full <- Yp; Ya_full <- Ya
drop_arm <- function(Y, is_p) {
  p <- plogis(-1.2 + 1.3 * (1.70 - Y[, nt]) + 0.9 * is_p)
  for (i in 1:nrow(Y)) {
    if (runif(1) < p[i]) {
      dd <- sample(1:3, 1, prob = c(0.35, 0.35, 0.30))
      Y[i, (dd + 1):nt] <- NA
    }
  }
  Y
}
Yp <- drop_arm(Yp, TRUE); Ya <- drop_arm(Ya, FALSE)
cat(sprintf("教学试验：安慰剂组完成 12 周 %d/90，活性组 %d/90；总缺失 %d 个观测。\n",
            sum(complete.cases(Yp)), sum(complete.cases(Ya)),
            sum(is.na(Yp)) + sum(is.na(Ya))))
# 供图 19.2 使用的观测均值
for (nm in names(prof)) {
  # 只写一位零残差偏离者的条件均值
}
profout <- do.call(rbind, lapply(names(prof), function(nm) {
  data.frame(scheme = nm, week = weeks[(d+1):nt],
             mean = as.numeric(prof[[nm]]), arm = "placebo deviator")
}))
# 活性组偏离者：参照=安慰剂
j2r_a <- make_j2r(Sig_a, Sig_p, d)
prea <- mu_a[1:d]
prof_a <- list()
prof_a[["Randomised-arm MAR"]] <- cond_mean(mu_a, Sig_a, mu_a[1:d])
prof_a[["Jump to reference (placebo)"]] <- cond_mean(c(mu_a[1:d], mu_p[(d+1):nt]), j2r_a$S, mu_a[1:d])
incra <- c(mu_a[1:d], mu_a[d] + (mu_p[(d+1):nt] - mu_p[d]))
prof_a[["Copy increments in reference (placebo)"]] <- cond_mean(incra, j2r_a$S, mu_a[1:d])
prof_a[["Last mean carried forward"]] <- cond_mean(c(mu_a[1:d], rep(mu_a[d], nt - d)), Sig_a, mu_a[1:d])
prof_a[["Copy reference (placebo)"]] <- cond_mean(mu_p, Sig_p, mu_a[1:d])
profout <- rbind(profout, do.call(rbind, lapply(names(prof_a), function(nm) {
  data.frame(scheme = nm, week = weeks[(d+1):nt],
             mean = as.numeric(prof_a[[nm]]), arm = "active deviator")
})))
write.csv(profout, "data/chapter-19-profiles.csv", row.names = FALSE)
cat("已写入 data/chapter-19-profiles.csv：", nrow(profout), "行\n")

cat("\n== 5. 教学案例：完整数据、完整病例、MAR MI、Δ 方法与 J2R ==\n")
Yall <- rbind(cbind(Yp, arm = 0), cbind(Ya, arm = 1))
Yall <- as.data.frame(Yall)
names(Yall) <- c("y0", "y2", "y4", "y8", "y12", "arm")
sub_fit <- function(dat) {
  fit <- lm(y12 ~ arm + y0, data = dat)
  c(est = unname(coef(fit)["arm"]), se = unname(sqrt(vcov(fit)["arm", "arm"])))
}
# 完整数据（真值参考）
full <- rbind(data.frame(Yp_full, arm = 0), data.frame(Ya_full, arm = 1))
names(full) <- c("y0", "y2", "y4", "y8", "y12", "arm")
cat(sprintf("完整数据（不可得，仅作参照）：治疗效应 %.3f (SE %.3f)\n",
            sub_fit(full)["est"], sub_fit(full)["se"]))
cc <- Yall[complete.cases(Yall), ]
cat(sprintf("完整病例：治疗效应 %.3f (SE %.3f)\n", sub_fit(cc)["est"], sub_fit(cc)["se"]))

# 每臂 EM 拟合与后验抽样
em0 <- em_mvn(as.matrix(Yp[, 1:nt])); em1 <- em_mvn(as.matrix(Ya[, 1:nt]))
mi_once <- function(em, Y, delta = 0) {
  n <- nrow(Y)
  Sig <- riwish(n - 1, em$Sigma * (n - 1))
  mu <- em$mu + t(chol(Sig / n)) %*% rnorm(nt)
  Yk <- Y
  for (i in 1:n) {
    o <- which(!is.na(Y[i, ])); m <- setdiff(1:nt, o)
    if (length(m) == 0) next
    cm <- mu[m] + Sig[m, o, drop = FALSE] %*% solve(Sig[o, o, drop = FALSE]) %*%
      (Y[i, o] - mu[o])
    Cm <- Sig[m, m, drop = FALSE] - Sig[m, o, drop = FALSE] %*%
      solve(Sig[o, o, drop = FALSE]) %*% Sig[o, m, drop = FALSE]
    Yk[i, m] <- cm + as.numeric(t(chol(Cm)) %*% rnorm(length(m))) - delta * seq_along(m)
  }
  Yk
}
run_mi <- function(K = 200, delta = 0, j2r = FALSE) {
  est <- se <- numeric(K)
  for (k in 1:K) {
    # 每臂独立抽参数
    n0 <- nrow(Yp); n1 <- nrow(Ya)
    S0 <- riwish(n0 - 1, em0$Sigma * (n0 - 1)); m0 <- em0$mu + t(chol(S0 / n0)) %*% rnorm(nt)
    S1 <- riwish(n1 - 1, em1$Sigma * (n1 - 1)); m1 <- em1$mu + t(chol(S1 / n1)) %*% rnorm(nt)
    Y0k <- mi_once(list(mu = m0, Sigma = S0), Yp, delta)
    Y1k <- mi_once(list(mu = m1, Sigma = S1), Ya, delta)
    if (j2r) {
      # 安慰剂偏离者：前段用安慰剂，后段跳到活性；协方差用 J2R 构造
      jj <- make_j2r(S0, S1, d)
      for (i in 1:nrow(Yp)) {
        o <- which(!is.na(Yp[i, ])); m <- setdiff(1:nt, o)
        if (length(m) == 0) next
        mut <- c(m0[1:d], m1[(d+1):nt])
        St <- jj$S
        cm <- mut[m] + St[m, o, drop = FALSE] %*% solve(St[o, o, drop = FALSE]) %*%
          (Yp[i, o] - mut[o])
        Cm <- St[m, m, drop = FALSE] - St[m, o, drop = FALSE] %*%
          solve(St[o, o, drop = FALSE]) %*% St[o, m, drop = FALSE]
        Y0k[i, m] <- cm + as.numeric(t(chol(Cm)) %*% rnorm(length(m)))
      }
    }
    dat <- rbind(data.frame(Y0k, arm = 0), data.frame(Y1k, arm = 1))
    names(dat)[1:nt] <- c("y0", "y2", "y4", "y8", "y12")
    f <- sub_fit(dat); est[k] <- f[1]; se[k] <- f[2]
  }
  rubin(est, se)
}
for (lab in c("MAR MI", "Delta=0.1", "Delta=0.2", "J2R active")) {
  r <- switch(lab,
              "MAR MI" = run_mi(200, 0, FALSE),
              "Delta=0.1" = run_mi(200, 0.1, FALSE),
              "Delta=0.2" = run_mi(200, 0.2, FALSE),
              "J2R active" = run_mi(200, 0, TRUE))
  cat(sprintf("%-12s 治疗效应 %.3f (SE %.3f)  95%% CI (%.3f, %.3f)\n",
              lab, r[1], r[2], r[1] - 1.96 * r[2], r[1] + 1.96 * r[2]))
}
cat("读法：真实数据由 MNAR 退出生成（退出概率依赖未观测的第 12 周值）。\n")
cat("      本例选择强度有限，完整病例与 MAR MI 与完整数据接近（0.42/0.40 对 0.409）。\n")
cat("      改变偏离后假定会把估计推向两个方向：Delta 方法压低安慰剂组填补值，\n")
cat("      效应升到 0.50/0.59；J2R 把安慰剂偏离者跳到活性组，效应降到 0.21。\n")
cat("      这正是表 19.8 的机制：结论对偏离后假定敏感。\n")
cat("      所有数字为教学构造，不是原书表 19.7/19.8 的数值。\n")

cat("\n== 6. 重要性加权的教学演示（同行评审试验的机制，非原书数据） ==\n")
set.seed(1905)
n <- 400
x2 <- rbinom(n, 1, 0.5); x1 <- rnorm(n, 2.7, 0.7)
y <- 0.30 + 0.60 * x1 + 0.25 * x2 + rnorm(n, 0, 0.7)
r <- rbinom(n, 1, plogis(1.2 + 0.2 * x1 - 1.0 * x2))
obs <- r == 1
cat(sprintf("观测比例 %.1f%%；真实 x2 系数 0.25\n", 100 * mean(obs)))
X <- model.matrix(~ x1 + x2)
fit_obs <- lm(y[obs] ~ x1[obs] + x2[obs])
bh <- coef(fit_obs); Vh <- vcov(fit_obs)
dfres <- fit_obs$df.residual; s2 <- sum(resid(fit_obs)^2) / dfres
K <- 1000
Lv <- t(chol(Vh))
bdraw <- matrix(bh, K, 3, byrow = TRUE) + matrix(rnorm(K * 3), K, 3) %*% Lv
s2draw <- s2 * dfres / rchisq(K, dfres)
Xmis <- X[!obs, , drop = FALSE]
Ymis <- Xmis %*% t(bdraw) + matrix(rnorm(nrow(Xmis) * K), nrow(Xmis), K) *
  matrix(sqrt(s2draw), nrow(Xmis), K, byrow = TRUE)
theta <- se_k <- numeric(K)
for (k in 1:K) {
  yk <- y; yk[!obs] <- Ymis[, k]
  fk <- lm(yk ~ x1 + x2)
  theta[k] <- coef(fk)["x2"]; se_k[k] <- sqrt(vcov(fk)["x2", "x2"])
}
S_k <- colSums(Ymis)
cat(sprintf("MAR 下 %d 次填补：x2 系数均值 %.3f，SD %.3f\n", K, mean(theta), sd(theta)))
alpha1 <- 0.5
w <- exp(-alpha1 * (S_k - min(S_k))); w <- w / sum(w)
est <- sum(w * theta)
Vn <- sum(w * se_k^2) + (1 + 1 / K) * sum(w * (theta - est)^2)
ess <- sum(K * w >= 1)
cat(sprintf("alpha1=0.5：加权估计 %.3f (SE %.3f)，有效填补数 %d/%d\n",
            est, sqrt(Vn), ess, K))
alpha1 <- 0.3
w <- exp(-alpha1 * (S_k - min(S_k))); w <- w / sum(w)
est <- sum(w * theta)
Vn <- sum(w * se_k^2) + (1 + 1 / K) * sum(w * (theta - est)^2)
ess <- sum(K * w >= 1)
cat(sprintf("alpha1=0.3：加权估计 %.3f (SE %.3f)，有效填补数 %d/%d\n",
            est, sqrt(Vn), ess, K))
ag <- seq(0, 1, by = 0.02)
out <- t(vapply(ag, function(a) {
  ww <- exp(-a * (S_k - min(S_k))); ww <- ww / sum(ww)
  ee <- sum(ww * theta)
  vv <- sum(ww * se_k^2) + (1 + 1 / K) * sum(ww * (theta - ee)^2)
  c(alpha1 = a, est = ee, lo = ee - 1.96 * sqrt(vv), hi = ee + 1.96 * sqrt(vv),
    ess = sum(K * ww >= 1))
}, numeric(5)))
write.csv(data.frame(out), "data/chapter-19-weights.csv", row.names = FALSE)
cat("已写入 data/chapter-19-weights.csv：", nrow(out), "行\n")
cat("读法：alpha1>0 表示质量越高越可能被观测，故高填补值权重更小；\n")
cat("      权重只依赖 alpha1 与填补值之和，alpha0、alpha2 抵消（式 (19.18)-(19.19)）。\n")

cat("\n全部完成。本次运行只使用 base R + survival；所有模拟均为教学构造。\n")
