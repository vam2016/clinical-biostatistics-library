#!/usr/bin/env Rscript
# ============================================================
# 第 8 章　双重稳健估计
# 复算脚本（base R，无外部包）
#
#   1. 表 8.1 的手算复核：完整病例、IPW、权重
#   2. 2×2 的模型设定格：DR 在哪些格子里无偏
#   3. 式 (8.8) → 式 (8.9)：第一项为什么恒为零
#   4. 纵向扩展：逐访视 logistic、连乘权重、sqrt 合并、完全观测访视
#   5. 方差：为什么必须自助法；B 取多少
#   6. 二分类结局（仿躁狂症）
#   7. 表 8.1 / 8.2 / 8.3 与附录 8.B / 8.C 的核对
#
# 原书没有公开受试者级数据。本脚本的数据全部是教学构造，
# 不能与书上数字逐位对照；凡是与书上数字比较的地方，
# 比较的是「结构与方向」，不是「逐位相等」。
# 实际运行日期：2026-10-21
# ============================================================

cat("R:", R.version.string, "\n\n")
set.seed(20140101)

## ------------------------------------------------------------
## 0. 工具函数
## ------------------------------------------------------------

# logistic 回归（IRLS）。y 允许取 [0,1] 之间的分数（用于二项表示的
# 「成功概率 / 试验次数」写法，对应 SAS 的 resp/denom）。
logit_fit <- function(y, X, w = rep(1, length(y)), maxit = 60, tol = 1e-10) {
  beta <- rep(0, ncol(X))
  conv <- FALSE
  for (it in seq_len(maxit)) {
    eta <- as.vector(X %*% beta)
    mu  <- pmin(pmax(plogis(eta), 1e-12), 1 - 1e-12)
    ww  <- w * mu * (1 - mu)
    z   <- eta + (y - mu) / (mu * (1 - mu))
    fit <- lm.wfit(X, z, ww)
    new <- fit$coefficients
    new[is.na(new)] <- beta[is.na(new)]
    if (max(abs(new - beta)) < tol) { beta <- new; conv <- TRUE; break }
    beta <- new
  }
  eta <- as.vector(X %*% beta)
  mu  <- pmin(pmax(plogis(eta), 1e-12), 1 - 1e-12)
  list(beta = beta, mu = mu, converged = conv, iter = it)
}

wls_beta <- function(y, X, w) {
  fit <- lm.wfit(X, y, w)
  b <- fit$coefficients
  b[is.na(b)] <- 0
  b
}

ols_beta <- function(y, X) {
  fit <- lm.fit(X, y)
  b <- fit$coefficients
  b[is.na(b)] <- 0
  b
}

# 有效样本量：权重的「等效人数」
ess <- function(w) sum(w)^2 / sum(w^2)

# 预测新数据的行。把 nd 并到原数据后面再建设计阵，
# 这样 factor(visit) 的水平不会因为 nd 里只剩一个访视而被丢掉。
mm_new <- function(form, d, nd) {
  n0 <- nrow(d)
  big <- rbind(d[, all.vars(form), drop = FALSE],
               nd[, all.vars(form), drop = FALSE])
  X <- model.matrix(form, big)
  X[(n0 + 1):nrow(X), , drop = FALSE]
}

## ------------------------------------------------------------
## 1. 表 8.1：Carpenter & Kenward (2006) 的 IPW 算例
## ------------------------------------------------------------
cat("=== 1. 表 8.1 的手算复核 ===\n")

t81 <- data.frame(
  x  = c("A","A","A","B","B","B","C","C","C"),
  y  = c(1,1,1,2,2,2,3,3,3),
  r  = c(1,0,0,1,1,1,1,1,0)
)
# 每个水平下被观测到的概率 = 该水平内被观测人数 / 该水平总人数
t81$pi <- ave(t81$r, t81$x, FUN = function(z) mean(z))
t81$w  <- t81$r / t81$pi

cat("全数据均值（9 人）：", mean(t81$y), "\n")
cat("完整病例均值（6 人）：", mean(t81$y[t81$r == 1]),
    " = ", sum(t81$y[t81$r == 1]), "/", sum(t81$r), "\n", sep = "")
cat("IPW（Horvitz–Thompson，除以 N=9）：", sum(t81$w * t81$y) / 9, "\n")
cat("IPW（Hájek，除以 Σw）：", sum(t81$w * t81$y) / sum(t81$w), "\n")
cat("权重和 Σw =", sum(t81$w), "（恰好 = 9，所以两种写法同值）\n")
cat("书上的算式 (3 + 2 + 2 + 2 + 4.5 + 4.5)/9 =",
    (3 + 2 + 2 + 2 + 4.5 + 4.5) / 9, "\n")
cat("权重：", paste(sprintf("%.2f", t81$w), collapse = "  "), "\n")
cat("只有 6 个非零权重，却要代表 9 个人：A 组 1 人顶 3 人。\n\n")

## ------------------------------------------------------------
## 2. 2×2 的模型设定格（教学构造）
##    结局 y 只在缺失模型与填补模型里出现；
##    x、a 是始终观测到的协变量（F），trt 是关心的协变量（Z）。
##    真实模型 y = 1 + 0.8 trt + 0.7 x + 0.9 a + e
##    缺失机制（MAR）：P(观测) 依赖 x、a、trt，不依赖 y
## ------------------------------------------------------------
cat("=== 2. 2×2 的模型设定格（400 次重复，每次 n = 600）===\n")

make_data <- function(seed, n = 600) {
  set.seed(seed)
  trt <- rep(0:1, each = n / 2)
  x   <- rnorm(n)
  a   <- 0.4 * x + rnorm(n)
  y   <- 1 + 0.8 * trt + 0.7 * x + 0.9 * a + rnorm(n)
  pobs <- plogis(0.6 - 0.5 * x - 0.45 * a - 0.2 * trt)
  r <- rbinom(n, 1, pobs)
  data.frame(trt = trt, x = x, a = a, y = y, r = r, pobs = pobs)
}

# Vansteelandt 四步；pi_form 与 imp_form 可各自「对」或「错」
dr_est <- function(d, pi_form, imp_form) {
  Xpi <- model.matrix(pi_form, d)
  fpi <- logit_fit(d$r, Xpi)
  pihat <- as.vector(plogis(Xpi %*% fpi$beta))
  pihat <- pmin(pmax(pihat, 1e-6), 1 - 1e-6)
  w   <- d$r / pihat
  obs <- d$r == 1
  Ximp <- model.matrix(imp_form, d)
  b_imp <- wls_beta(d$y[obs], Ximp[obs, , drop = FALSE], w[obs])
  mstar <- as.vector(Ximp %*% b_imp)
  Xz <- model.matrix(~ trt, d)
  ols_beta(mstar, Xz)[2]
}

ipw_est <- function(d, pi_form) {
  Xpi <- model.matrix(pi_form, d)
  fpi <- logit_fit(d$r, Xpi)
  pihat <- as.vector(plogis(Xpi %*% fpi$beta))
  pihat <- pmin(pmax(pihat, 1e-6), 1 - 1e-6)
  w   <- d$r / pihat
  obs <- d$r == 1
  X <- model.matrix(~ trt, d)[obs, , drop = FALSE]
  wls_beta(d$y[obs], X, w[obs])[2]
}

REPS <- 400
res <- matrix(NA_real_, REPS, 8)
colnames(res) <- c("CC", "IPW_pi对", "IPW_pi错",
                   "DR_填对pi错", "DR_填错pi对", "DR_都对", "DR_都错",
                   "DR_填对pi常数")

for (b in seq_len(REPS)) {
  d <- make_data(1000 + b)
  res[b, "CC"]         <- ols_beta(d$y[d$r == 1],
                                   model.matrix(~ trt, d)[d$r == 1, , drop = FALSE])[2]
  res[b, "IPW_pi对"]   <- ipw_est(d, ~ x + a + trt)
  res[b, "IPW_pi错"]   <- ipw_est(d, ~ trt)
  res[b, "DR_填对pi错"] <- dr_est(d, ~ trt,         ~ x + a + trt)
  res[b, "DR_填错pi对"] <- dr_est(d, ~ x + a + trt, ~ trt)
  res[b, "DR_都对"]     <- dr_est(d, ~ x + a + trt, ~ x + a + trt)
  res[b, "DR_都错"]     <- dr_est(d, ~ trt,         ~ trt)
  res[b, "DR_填对pi常数"] <- dr_est(d, ~ 1,         ~ x + a + trt)
}

truth <- 0.8
cat(sprintf("%-18s %8s %8s %7s %7s\n", "方法", "平均", "偏倚", "SD", "RMSE"))
for (j in colnames(res)) {
  v <- res[, j]
  cat(sprintf("%-18s %8.4f %8.4f %7.4f %7.4f\n",
              j, mean(v), mean(v) - truth, sd(v),
              sqrt(mean((v - truth)^2))))
}
cat("真值 =", truth, "\n")
cat("只有「两个模型都错」的那一列有实质偏倚。\n")

# 为什么 IPW_pi错 与 CC 完全相同？
d <- make_data(1001)
Xpi <- model.matrix(~ trt, d)
ph <- as.vector(plogis(Xpi %*% logit_fit(d$r, Xpi)$beta))
cat("\n只含 trt 的缺失模型给出的 π̂ 在组内是常数：\n")
cat("  对照：", unique(round(ph[d$trt == 0], 6)),
    "  试验：", unique(round(ph[d$trt == 1], 6)), "\n")
cat("权重在组内为常数，而分析模型含 trt —— 加权最小二乘退化为普通最小二乘。\n")
cat("所以「缺失模型只放分析模型里已有的变量」时，IPW 就是完整病例分析。\n\n")

## ------------------------------------------------------------
## 3. 式 (8.8) → 式 (8.9)：第一项为什么恒为零
## ------------------------------------------------------------
cat("=== 3. 式 (8.8) 的第一项在拟合值处恒为零 ===\n")

d <- make_data(7)
Xpi <- model.matrix(~ x + a + trt, d)
fpi <- logit_fit(d$r, Xpi)
pihat <- as.vector(plogis(Xpi %*% fpi$beta))
w <- d$r / pihat
obs <- d$r == 1
Ximp <- model.matrix(~ x + a + trt, d)
b_imp <- wls_beta(d$y[obs], Ximp[obs, , drop = FALSE], w[obs])
mu <- as.vector(Ximp %*% b_imp)

# 式 (8.8) 第一项：Σ (r/π) S_i (y_i - μ_i)，逐列
first_term <- as.vector(crossprod(Ximp, w * (d$y - mu)))
cat("式 (8.8) 第一项的四个分量（应为 0）：\n")
print(signif(first_term, 4))
cat("最大绝对值：", format(max(abs(first_term)), scientific = TRUE), "\n")

# 式 (8.9)：不加权回归 m* ~ Z
Xz <- model.matrix(~ trt, d)
b89 <- ols_beta(mu, Xz)
cat("式 (8.9) 的解（trt 系数）：", b89[2], "\n")

# 直接用 AIPW 估计方程求解同一个 β，验证一致
#   Σ [ (r/π) Z (y - m) + Z (m - Zβ) ] = 0
A <- crossprod(Xz)
rhs <- crossprod(Xz, w * (d$y - mu) + mu)
b_aipw <- solve(A, rhs)
cat("AIPW 估计方程的解：      ", b_aipw[2], "\n")
cat("两者之差：               ", b89[2] - b_aipw[2], "\n")

# 若把填补模型换成不加权 OLS，第一项就不再为零
b_ols_imp <- ols_beta(d$y[obs], Ximp[obs, , drop = FALSE])
mu_ols <- as.vector(Ximp %*% b_ols_imp)
first_ols <- as.vector(crossprod(Ximp, w * (d$y - mu_ols)))
cat("\n若填补模型改用不加权 OLS，第一项变成：\n")
print(signif(first_ols, 4))
cat("这就是书上为什么用 IPW 估计量去算填补值：只有它能让第一项恰好消失。\n\n")

## ------------------------------------------------------------
## 4. 纵向扩展（教学构造，仿失眠症数据）
##    640 例、5 次基线后访视、单调缺失
##    结局 y_it = μ_t(trt) + ε，ε ~ N(0, 28)
##    ——没有随机效应，所以分析模型 ~ base_mss + trt*visit 是「对的」，
##    完全数据下的 LS 均值差就是真值 26。
##    缺失机制是 MAR：退出概率依赖 base_mss、trt 与上一次的观测值。
## ------------------------------------------------------------
cat("=== 4. 纵向扩展：逐访视 logistic 与连乘权重 ===\n")

make_long <- function(seed, n = 640, full_v1 = FALSE, aux = 0.35) {
  set.seed(seed)
  trt <- rep(0:1, each = n / 2)
  base_tst <- rnorm(n, 330, 80)
  base_mss <- rnorm(n, 5, 1.5)
  mu_c <- c(20, 30, 38, 43, 46)
  mu_e <- c(28, 45, 60, 68, 72)
  MU <- t(vapply(trt, function(t) if (t == 0) mu_c else mu_e, numeric(5)))
  # base_tst 是一个强预后变量：它对结局有影响，但对治疗效应没有影响
  # （随机化保证两组在基线处可比）。最终分析模型故意不放它，
  # 于是「填补模型里放不放 base_tst」就成了效率的分水岭。
  tstc <- MU + aux * (base_tst - 330) + matrix(rnorm(n * 5, 0, 28), n, 5)

  R <- matrix(0L, n, 5)
  at_risk <- rep(TRUE, n)
  for (j in 1:5) {
    if (j == 1) {
      h <- if (full_v1) rep(0, n) else
        plogis(-2.4 + 0.25 * (base_mss - 5) + 0.15 * trt)
    } else {
      h <- plogis(-2.0 + 0.22 * (base_mss - 5) + 0.12 * trt +
                    0.010 * (tstc[, j - 1] - 46))
    }
    h[!at_risk] <- 1
    R[, j] <- as.integer(at_risk & (runif(n) > h))
    at_risk <- R[, j] == 1
  }
  list(n = n, trt = trt, base_tst = base_tst, base_mss = base_mss,
       tstc = tstc, R = R)
}

# 逐访视 logistic。第 1 次访视全员在风险集；
# 第 j 次访视只用「第 j-1 次仍被观测到」的人，条件是前 j-1 次都被观测到。
long_pi <- function(L, full_v1 = FALSE) {
  n <- L$n
  P <- matrix(NA_real_, n, 5)
  if (full_v1) {
    P[, 1] <- 1
  } else {
    X1 <- cbind(1, L$base_tst, L$base_mss, L$trt)
    f1 <- logit_fit(L$R[, 1], X1)
    P[, 1] <- plogis(X1 %*% f1$beta)
  }
  for (j in 2:5) {
    risk <- L$R[, j - 1] == 1
    Xj <- cbind(1, L$base_tst[risk], L$base_mss[risk], L$trt[risk],
                L$tstc[risk, j - 1])
    fj <- logit_fit(L$R[risk, j], Xj)
    P[risk, j] <- plogis(Xj %*% fj$beta)
  }
  P
}

# 把横表摊成纵表，并给每行配上逆概率权重
long_frame <- function(L, P, trunc = NULL) {
  n <- L$n
  cum <- t(apply(P, 1, cumprod))
  w   <- 1 / cum
  if (!is.null(trunc)) w <- pmin(w, trunc)
  w[L$R == 0] <- 0
  idx <- expand.grid(i = 1:n, j = 1:5)
  data.frame(
    i = idx$i, visit = idx$j,
    trt = L$trt[idx$i],
    base_tst = L$base_tst[idx$i],
    base_mss = L$base_mss[idx$i],
    y = L$tstc[cbind(idx$i, idx$j)],
    obs = as.vector(L$R[cbind(idx$i, idx$j)]),
    w = as.vector(w[cbind(idx$i, idx$j)]),
    cum = as.vector(cum[cbind(idx$i, idx$j)])
  )
}

# Z = trt（关心的协变量）；F = base_mss、base_tst（用来解释缺失与结局）。
# 填补模型用 F 与 Z；最终分析模型只用 Z 与 base_mss。
# 这是 Vansteelandt 方法的标准分工：F 进填补模型，不进最终模型。
IMP_FORM <- ~ base_tst + base_mss + trt * factor(visit)
FIN_FORM <- ~ base_mss + trt * factor(visit)

long_dr <- function(d, imp_form = IMP_FORM, fin_form = FIN_FORM) {
  Ximp <- model.matrix(imp_form, d)
  o <- d$obs == 1
  b_imp <- wls_beta(d$y[o], Ximp[o, , drop = FALSE], d$w[o])
  d$mstar <- as.vector(Ximp %*% b_imp)
  Xfin <- model.matrix(fin_form, d)
  b_fin <- ols_beta(d$mstar, Xfin)
  nd <- data.frame(base_tst = mean(d$base_tst), base_mss = mean(d$base_mss),
                   trt = c(0, 1), visit = factor(c(5, 5), levels = 1:5))
  Xn <- mm_new(fin_form, d, nd)
  ls <- as.vector(Xn %*% b_fin)
  cvec <- Xn[2, ] - Xn[1, ]
  # 把 m* 当成真数据时模型自带的 SE
  s2 <- sum((d$mstar - as.vector(Xfin %*% b_fin))^2) / (nrow(Xfin) - ncol(Xfin))
  V <- tryCatch(s2 * solve(crossprod(Xfin)),
                error = function(e) matrix(NA, ncol(Xfin), ncol(Xfin)))
  naive_se <- sqrt(as.numeric(t(cvec) %*% V %*% cvec))
  list(diff = ls[2] - ls[1], ls = ls, naive_se = naive_se,
       b_imp = b_imp, b_fin = b_fin, resid_sd = sqrt(s2))
}

# 同一批数据上的两种对照估计
long_avail <- function(d) {
  v5 <- d[d$visit == 5 & d$obs == 1, ]
  ols_beta(v5$y, model.matrix(~ base_mss + trt, v5))[3]
}
# 注意：trt:factor(visit)5 这一列是「第 5 次访视相对第 1 次访视的
# 额外治疗效应」，不是第 5 次访视的组间差。必须用对比向量取差。
long_ipw <- function(d) {
  o <- d$obs == 1
  X <- model.matrix(FIN_FORM, d)
  b <- wls_beta(d$y[o], X[o, , drop = FALSE], d$w[o])
  nd <- data.frame(base_tst = mean(d$base_tst), base_mss = mean(d$base_mss),
                   trt = c(0, 1), visit = factor(c(5, 5), levels = 1:5))
  Xn <- mm_new(FIN_FORM, d, nd)
  as.vector((Xn[2, ] - Xn[1, ]) %*% b)
}

L <- make_long(42)
P <- long_pi(L)
d <- long_frame(L, P)
dr <- long_dr(d)

cat("各访视仍观测到的例数：", colSums(L$R), "\n")
cond_mean <- vapply(1:5, function(j) {
  risk <- if (j == 1) rep(TRUE, L$n) else L$R[, j - 1] == 1
  mean(P[risk, j])
}, numeric(1))
# 模型隐含的「第 j 次访视被观测的概率」要对全体受试者取均值，
# 不能只在观测到的人里取均值——那是有偏的选择。
cum_all <- t(apply(P, 1, cumprod))
cum_mean <- vapply(1:5, function(j) mean(cum_all[, j], na.rm = TRUE), numeric(1))
cat("条件概率 π̂_ij 的均值（仅风险集）：",
    paste(sprintf("%.3f", cond_mean), collapse = "  "), "\n")
cat("连乘后 π_ij 的均值（全体受试者）：      ",
    paste(sprintf("%.3f", cum_mean), collapse = "  "), "\n")
cat("经验观测率：          ",
    paste(sprintf("%.3f", colMeans(L$R)), collapse = "  "), "\n")
cat("两者应当接近：连乘权重把「每次访视的条件概率」还原成「到该访视仍未退出的概率」。\n\n")

w_obs <- d$w[d$obs == 1]
cat("权重的分位数（观测行）：\n")
print(round(quantile(w_obs, c(0, .5, .9, .95, .99, 1)), 2))
cat("有效样本量 ESS =", round(ess(w_obs)), "，实际观测行 =", length(w_obs),
    "，损失", sprintf("%.1f%%", 100 * (1 - ess(w_obs) / length(w_obs))), "\n\n")

av <- long_avail(d)
ip <- long_ipw(d)
dr_plain <- long_dr(d, imp_form = FIN_FORM, fin_form = FIN_FORM)  # 填补模型 = 最终模型
dr <- long_dr(d)                                                  # 填补模型含辅助变量 base_tst

cat("visit 5 的组间差（真值 26）：\n")
cat("  可用病例（不做任何加权）：        ", round(av, 2), "\n")
cat("  IPW：                            ", round(ip, 2), "\n")
cat("  DR（填补模型 = 最终模型）：       ", round(dr_plain$diff, 2), "\n")
cat("  DR（填补模型含辅助变量 base_tst）：", round(dr$diff, 2), "\n")
cat("  完全数据下的 LS 均值差：          ", 26, "（数据生成时设定）\n\n")

cat("第一行 DR 与 IPW 完全相同，这不是巧合：\n")
cat("  填补模型的设计阵与最终模型的设计阵一样时，\n")
cat("  式 (8.8) 的第二项 Z(m* - Zβ) 对 m* 的回归正好给出 IPW 的解。\n")
cat("  书上 8.4.1 节的推导说的就是这个特例。\n\n")

cat("模型自带的 SE（把 m* 当真数据）：\n")
cat("  填补模型 = 最终模型：", signif(dr_plain$naive_se, 3),
    "（残差 SD ", signif(dr_plain$resid_sd, 3), "）\n")
cat("  填补模型含 base_tst：", signif(dr$naive_se, 3),
    "（残差 SD ", signif(dr$resid_sd, 3), "）\n")
cat("  第一种情形下 m* 恰好落在最终模型的列空间里，残差是浮点误差，\n")
cat("  SE 小到 1e-14——这不是「偏小」，是根本不能用。\n")
cat("  第二种情形残差正常，但 SE 仍只有自助法的 53%，因为 m* 本身是估计出来的，\n")
cat("  它的抽样变异没有进入这个 SE。这就是书上 8.4.2.1 节的全部理由。\n\n")

# IPW 与 DR 的自助法 SD：看辅助变量带来多少效率
cat("IPW 与两种 DR 的自助法 SD（B = 300）：\n")
set.seed(7)
bs_ip <- bs_dr <- bs_pl <- numeric(300)
for (b in 1:300) {
  s <- sample.int(L$n, L$n, replace = TRUE)
  Lb <- list(n = L$n, trt = L$trt[s], base_tst = L$base_tst[s],
             base_mss = L$base_mss[s], tstc = L$tstc[s, , drop = FALSE],
             R = L$R[s, , drop = FALSE])
  db <- tryCatch(long_frame(Lb, long_pi(Lb)), error = function(e) NULL)
  if (is.null(db)) { bs_ip[b] <- NA; bs_dr[b] <- NA; bs_pl[b] <- NA; next }
  bs_ip[b] <- long_ipw(db)
  bs_dr[b] <- long_dr(db)$diff
  bs_pl[b] <- long_dr(db, imp_form = FIN_FORM, fin_form = FIN_FORM)$diff
}
cat("  IPW 的 SD：                       ", round(sd(bs_ip, na.rm = TRUE), 3), "\n")
cat("  DR（填补模型 = 最终模型）的 SD：  ", round(sd(bs_pl, na.rm = TRUE), 3), "\n")
cat("  DR（填补模型含 base_tst）的 SD：  ", round(sd(bs_dr, na.rm = TRUE), 3), "\n")
cat("  含辅助变量的 DR / IPW：           ",
    round(sd(bs_dr, na.rm = TRUE) / sd(bs_ip, na.rm = TRUE), 3), "\n")
cat("  辅助变量把 IPW 的抽样波动压下去一截——这就是书上说的\n")
cat("  「DR 可以比 IPW 更有效，因为它还用了部分观测者的信息」。\n\n")

# 辅助变量的强度扫描：base_tst 对结局的系数从 0 加到 0.7
cat("辅助变量强度扫描（base_tst 的系数；B = 200）：\n")
cat(sprintf("%6s %10s %8s %10s %8s %8s\n",
            "aux", "IPW", "SD", "DR", "SD", "DR/IPW"))
for (aux in c(0, 0.1, 0.2, 0.35, 0.5, 0.7)) {
  Ls <- make_long(42, aux = aux)
  ds <- long_frame(Ls, long_pi(Ls))
  set.seed(7)
  ipv <- drv <- numeric(200)
  for (b in 1:200) {
    s <- sample.int(Ls$n, Ls$n, replace = TRUE)
    Lb <- list(n = Ls$n, trt = Ls$trt[s], base_tst = Ls$base_tst[s],
               base_mss = Ls$base_mss[s], tstc = Ls$tstc[s, , drop = FALSE],
               R = Ls$R[s, , drop = FALSE])
    db <- tryCatch(long_frame(Lb, long_pi(Lb)), error = function(e) NULL)
    if (is.null(db)) { ipv[b] <- NA; drv[b] <- NA; next }
    ipv[b] <- long_ipw(db)
    drv[b] <- long_dr(db)$diff
  }
  cat(sprintf("%6.2f %10.2f %8.2f %10.2f %8.2f %8.3f\n",
              aux, long_ipw(ds), sd(ipv, na.rm = TRUE),
              long_dr(ds)$diff, sd(drv, na.rm = TRUE),
              sd(drv, na.rm = TRUE) / sd(ipv, na.rm = TRUE)))
}
cat("辅助变量越强，IPW 的 SD 涨得越快（它只用观测者的加权信息）；\n")
cat("DR 用填补模型把未观测者的信息接进来，SD 涨得慢，比值一路降到 0.75 以下。\n")
cat("注意 aux = 0.10 与 0.20 两行的比值略大于 1：\n")
cat("DR 的「更有效」是渐近性质，单次模拟里会被抽样噪声盖住。\n\n")

# 若把连乘换成「只用当次条件概率」
d_cond <- d
d_cond$w <- 0
for (j in 1:5) {
  sel <- d_cond$visit == j
  d_cond$w[sel] <- ifelse(d_cond$obs[sel] == 1, 1 / P[, j][d_cond$i[sel]], 0)
}
cat("改用「只用当次条件概率」的权重：", round(long_dr(d_cond)$diff, 2), "\n")
cat("（连乘权重才是对的：在第 j 次访视仍被观测，需要前 j 次都没退出。）\n\n")

# 完全观测的访视
Lf <- make_long(43, full_v1 = TRUE)
cat("构造一份第 1 次访视无退出的数据：\n")
cat("  第 1 次访视观测例数：", sum(Lf$R[, 1]), "/", Lf$n, "\n")
Pf <- long_pi(Lf, full_v1 = TRUE)
cat("  π_i1 全部设为 1：", all(abs(Pf[, 1] - 1) < 1e-12), "\n")
cat("  若强行对第 1 次访视跑 logistic，R 全为 1，模型不可识别。\n")
cat("  书上的处理（附录 8.C）：π_i1 = 1，从第 2 次访视开始拟合。\n\n")

# sqrt 合并：第 1 次访视不收敛时，用第 2 次访视的累积概率开方分摊
L2 <- make_long(44)
r2 <- L2$R[, 2]
X2 <- cbind(1, L2$base_tst, L2$base_mss, L2$trt)
p2 <- as.vector(plogis(X2 %*% logit_fit(r2, X2)$beta))   # 第 2 次访视的累积概率
cat("sqrt 合并的数值演示（第 1 次访视的模型不收敛时）：\n")
cat("  直接估计 P(第 1、2 次都观测) 的均值：", round(mean(r2), 4), "\n")
cat("  用第 2 次访视的累积概率：            ", round(mean(p2), 4), "\n")
cat("  开方当作每次访视的概率：             ", round(mean(sqrt(p2)), 4), "\n")
cat("  两者相乘：                           ", round(mean(p2), 4), "（回到累积概率）\n")
cat("  书上说的 q = 2 次合并，就是这个开方。\n\n")

## ------------------------------------------------------------
## 5. 方差：自助法
## ------------------------------------------------------------
cat("=== 5. 自助法标准误 ===\n")

B <- 1000
boots <- numeric(B)
for (b in seq_len(B)) {
  s <- sample.int(L$n, L$n, replace = TRUE)
  Lb <- list(n = L$n, trt = L$trt[s], base_tst = L$base_tst[s],
             base_mss = L$base_mss[s], tstc = L$tstc[s, , drop = FALSE],
             R = L$R[s, , drop = FALSE])
  boots[b] <- tryCatch({
    Pb <- long_pi(Lb)
    long_dr(long_frame(Lb, Pb))$diff
  }, error = function(e) NA_real_)
}
ok <- is.finite(boots)
cat("成功的自助样本：", sum(ok), "/", B, "\n")
cat("自助法 SE：", round(sd(boots[ok]), 3), "\n")
cat("模型自带 SE：", signif(dr$naive_se, 3),
    "，只有自助法的 ",
    sprintf("%.1f%%", 100 * dr$naive_se / sd(boots[ok])), "\n\n")

cat("B 与 SE 估计的稳定性：\n")
cat(sprintf("%6s %8s %8s\n", "B", "SE", "相对 B=1000"))
for (bb in c(25, 50, 100, 200, 500, 1000)) {
  v <- boots[seq_len(bb)]
  v <- v[is.finite(v)]
  cat(sprintf("%6d %8.3f %8.3f\n", bb, sd(v), sd(v) / sd(boots[ok])))
}
cat("\nEfron–Tibshirani 的变异系数法：把 1000 个估计切成 20 组，\n")
grp <- split(boots[ok], cut(seq_along(boots[ok]), 20))
se_g <- vapply(grp, sd, numeric(1))
cat("  每组 50 个：SE 的均值", round(mean(se_g), 3),
    "，组间 SD", round(sd(se_g), 3),
    "，CV =", round(sd(se_g) / mean(se_g), 3), "\n")
cat("  （CV 越小，说明 B 已经够用；书上建议 50–200。）\n\n")

# 供讲义里的演示 8.4 使用：前 B 个自助样本的累计 SE
runse <- vapply(seq_len(1000), function(k) sd(boots[1:k]), numeric(1))
chk <- unique(c(seq(10, 200, by = 10), seq(220, 1000, by = 20)))
cat("\n前 B 个自助样本的累计 SE（讲义演示 8.4 的数据源）：\n")
cat(paste(chk, collapse = ","), "\n")
cat(paste(sprintf("%.3f", runse[chk]), collapse = ","), "\n")
cat("\n20 组的组内 SD（讲义演示 8.4 的散点）：\n")
cat(paste(sprintf("%.3f", se_g), collapse = ","), "\n\n")

cat("附录 8.B 的除数：B = 100 时\n")
v <- boots[ok][1:100]
cat("  除以 B-1 = 99：", round(sqrt(sum((v - mean(v))^2) / 99), 3), "\n")
cat("  除以 9（书上附录印的）：",
    round(sqrt(sum((v - mean(v))^2) / 9), 3), "\n")
cat("  比值：", round(sqrt(99 / 9), 3), "= sqrt(11)\n\n")

cat("权重截断的代价（visit 5 的组间差，真值 26）：\n")
for (tc in c(Inf, 20, 10, 5, 3)) {
  e <- long_dr(long_frame(L, P, trunc = if (is.finite(tc)) tc else NULL))$diff
  cat(sprintf("  截断于 %6s：%7.2f\n", ifelse(is.finite(tc), tc, "不截断"), e))
}
cat("截断把极端权重压下去，代价是估计值向「不加权」的方向移动。\n\n")

## ------------------------------------------------------------
## 6. 二分类结局（教学构造，仿躁狂症数据）
## ------------------------------------------------------------
cat("=== 6. 二分类结局：躁狂症式的 DR 分析 ===\n")

make_mania <- function(seed, n = 1100, eff = c(0.02, 0.04, 0.08, 0.12, 0.14)) {
  set.seed(seed)
  trt <- rep(0:1, each = n / 2)
  base <- rnorm(n, 28, 6)
  Zlat <- matrix(rnorm(n * 5), n, 5) +
    t(vapply(trt, function(t) t * eff, numeric(5))) -
    0.02 * (base - 28)
  resp <- (Zlat > 0) * 1L
  R <- matrix(0L, n, 5)
  at_risk <- rep(TRUE, n)
  for (j in 1:5) {
    # 试验组退出略少（书上是 75% vs 70% 完成）
    hz <- plogis(-2.9 - 0.15 * trt + 0.08 * (base - 28) +
                   0.25 * (1 - resp[, max(1, j - 1)]))
    hz[!at_risk] <- 1
    R[, j] <- as.integer(at_risk & (runif(n) > hz))
    at_risk <- R[, j] == 1
  }
  list(n = n, trt = trt, base = base, resp = resp, R = R)
}

M <- make_mania(2024)
cat("各访视观测例数：", colSums(M$R), "/", M$n, "\n")
cat("完成率：对照", sprintf("%.1f%%", 100 * mean(M$R[M$trt == 0, 5])),
    "，试验", sprintf("%.1f%%", 100 * mean(M$R[M$trt == 1, 5])),
    "（书上表 1.6 为 70% / 75%）\n\n")

mania_dr <- function(M) {
  n <- M$n
  P <- matrix(NA_real_, n, 5)
  X1 <- cbind(1, M$base, M$trt)
  P[, 1] <- plogis(X1 %*% logit_fit(M$R[, 1], X1)$beta)
  for (j in 2:5) {
    risk <- M$R[, j - 1] == 1
    Xj <- cbind(1, M$base[risk], M$trt[risk], M$resp[risk, j - 1])
    P[risk, j] <- plogis(Xj %*% logit_fit(M$R[risk, j], Xj)$beta)
  }
  cum <- t(apply(P, 1, cumprod))
  w <- 1 / cum; w[M$R == 0] <- 0
  idx <- expand.grid(i = 1:n, j = 1:5)
  d <- data.frame(i = idx$i, visit = idx$j, trt = M$trt[idx$i],
                  base = M$base[idx$i],
                  y = M$resp[cbind(idx$i, idx$j)],
                  obs = as.vector(M$R[cbind(idx$i, idx$j)]),
                  w = as.vector(w[cbind(idx$i, idx$j)]))
  Ximp <- model.matrix(~ base + trt * factor(visit), d)
  o <- d$obs == 1
  b_imp <- logit_fit(d$y[o], Ximp[o, , drop = FALSE], d$w[o])$beta
  d$mstar <- as.vector(plogis(Ximp %*% b_imp))
  Xfin <- model.matrix(~ trt * factor(visit), d)
  b_fin <- logit_fit(d$mstar, Xfin)$beta
  nd <- data.frame(trt = c(0, 1), visit = factor(c(5, 5), levels = 1:5))
  Xn <- mm_new(~ trt * factor(visit), d, nd)
  eta <- as.vector(Xn %*% b_fin)
  list(eta = eta, diff = eta[2] - eta[1], b_fin = b_fin)
}

md <- mania_dr(M)
cat("visit 5 的 logit LS 均值：对照", round(md$eta[1], 2),
    "，试验", round(md$eta[2], 2), "\n")
cat("log-OR：", round(md$diff, 2), "，OR =", round(exp(md$diff), 2), "\n")

avm <- glm(resp ~ trt, data = data.frame(
  resp = as.vector(M$resp[, 5]), trt = M$trt), subset = M$R[, 5] == 1,
  family = binomial)
cat("可用病例（visit 5）的 log-OR：", round(coef(avm)[2], 2),
    "，OR =", round(exp(coef(avm)[2]), 2), "\n\n")

cat("自助法（B = 200）：\n")
set.seed(11)
bd <- numeric(200)
for (b in 1:200) {
  s <- sample.int(M$n, M$n, replace = TRUE)
  Mb <- list(n = M$n, trt = M$trt[s], base = M$base[s],
             resp = M$resp[s, , drop = FALSE], R = M$R[s, , drop = FALSE])
  bd[b] <- tryCatch(mania_dr(Mb)$diff, error = function(e) NA_real_)
}
cat("  log-OR 的自助法 SE：", round(sd(bd, na.rm = TRUE), 3), "\n")
cat("  Wald p：", signif(2 * pnorm(-abs(md$diff / sd(bd, na.rm = TRUE))), 3), "\n\n")

## ------------------------------------------------------------
## 7. 原书表格与代码的核对
## ------------------------------------------------------------
cat("=== 7. 原书表格与代码的核对 ===\n")

cat("\n-- 表 8.1 --\n")
cat("完整病例均值 2 1/6 =", 13/6, "；IPW = 2。与书上一致。\n")

cat("\n-- 表 8.2：log-OR 与优势的换算 --\n")
cat("exp(0.5) =", round(exp(0.5), 4), "→ 一位小数", sprintf("%.1f", exp(0.5)),
    "；书上印 1.7\n")
cat("exp(0.7) =", round(exp(0.7), 4), "→ 一位小数", sprintf("%.1f", exp(0.7)),
    "；书上印 2.1\n")
cat("exp(0.2) =", round(exp(0.2), 4), "→ 一位小数", sprintf("%.1f", exp(0.2)),
    "；书上印 1.2 ✓\n")
cat("一位小数下的可行解：LSMEANS 0.52 / 0.72，差 0.20，OR =",
    sprintf("%.1f", exp(0.20)), "\n")
cat("p = 0.1454 需要 |t| =", round(qnorm(1 - 0.1454 / 2), 4),
    "，SE = 0.20 /", round(qnorm(1 - 0.1454 / 2), 4), "=",
    round(0.20 / qnorm(1 - 0.1454 / 2), 4), "→ 一位小数 0.1 ✓\n")
cat("结论：表 8.2 在一位小数精度内自洽；但若直接拿印刷的 0.5/0.7 算 OR，\n")
cat("      得到的是 1.6/2.0，与印刷的 1.7/2.1 差一个末位。属舍入链，不是错误。\n")

cat("\n-- 表 8.3 --\n")
cat("83.6 - 62.4 =", 83.6 - 62.4, "，书上印 21.3（舍入）\n")
cat("无相关时 SE_diff = sqrt(4.7^2 + 5.3^2) =",
    round(sqrt(4.7^2 + 5.3^2), 3), "，书上印 7.4\n")
r_implied <- (4.7^2 + 5.3^2 - 7.4^2) / (2 * 4.7 * 5.3)
cat("要得到 7.4，两组 LS 均值的相关系数需为", round(r_implied, 3), "\n")
cat("t = 21.3 / 7.4 =", round(21.3 / 7.4, 3), "，正态 p =",
    round(2 * pnorm(-21.3 / 7.4), 4), "，书上印 0.0039\n")
cat("结论：表 8.3 自洽。\n")

cat("\n-- 附录 8.B 的除数 --\n")
cat("正文与代码片段 8.1 都是 B = 100（REP=100），\n")
cat("附录 8.B 的注释写「B is 10」，代码写 sumls/9。\n")
cat("若 B = 100，除数应为 99；用 9 会把 SE 放大 sqrt(99/9) =",
    round(sqrt(99 / 9), 3), "倍。\n")

cat("\n-- 附录 8.C 的自由度 --\n")
cat("失眠症的最终模型：tstc = base_mss trt visit trt*visit\n")
cat("  参数个数 = 1(截距) + 1(base_mss) + 1(trt) + 4(visit) + 4(交互) = 11\n")
cat("  640 例 × 5 次访视 =", 640 * 5, "行 → df =", 640 * 5 - 11, "\n")
cat("躁狂症的最终模型：resp = trt visit trt*visit → 10 个参数\n")
cat("  1100 例 × 5 次访视 =", 1100 * 5, "行 → df =", 1100 * 5 - 10, "\n")
cat("附录 8.C 写 probt(..., 5490)，5490 正是躁狂症的数字，\n")
cat("失眠症应为", 640 * 5 - 11, "。\n")
tval <- 2.88
cat("对 |t| =", tval, "：df=3189 的 p =", signif(2 * pt(-tval, 3189), 4),
    "，df=5490 的 p =", signif(2 * pt(-tval, 5490), 4),
    "——数值上几乎无差别，但代码是错的。\n")

cat("\n-- SAS 代码片段 8.3 --\n")
cat("DATA=maniah，却带 BY replicate 并引用 r_1。\n")
cat("maniah 是横表原始数据，既没有 replicate 也没有 r_1；\n")
cat("这两个变量都在 ymrs_boot_samples 里。按字面无法运行。\n")

cat("\n-- 附录 8.A 第 3 次访视的 CLASS 语句 --\n")
cat("CLASS trt resp_0 resp_1 country; 但 MODEL 里用的是 resp_2，不是 resp_1。\n")
cat("resp_2 因此被当作连续变量进入模型（0/1 连续变量近似等价于分类，但不合本意）。\n")

cat("\n-- 附录 8.C 与表 1.3 --\n")
cat("附录 8.C 说「First visit was fully observed」，\n")
cat("但表 1.3 给出失眠症第 1 次访视（Week 1）累计退出 6% / 6%。\n")
cat("两者不能同时成立。\n")

## ------------------------------------------------------------
## 8. 小结数字
## ------------------------------------------------------------
cat("\n=== 8. 小结 ===\n")
cat("CC 的偏倚：", round(mean(res[, "CC"]) - truth, 4), "\n")
cat("IPW（π 正确）的偏倚：", round(mean(res[, "IPW_pi对"]) - truth, 4), "\n")
cat("DR（两模型都对）的偏倚：", round(mean(res[, "DR_都对"]) - truth, 4), "\n")
cat("DR（两模型都错）的偏倚：", round(mean(res[, "DR_都错"]) - truth, 4), "\n")
cat("DR（填补对、缺失错）的偏倚：",
    round(mean(res[, "DR_填对pi错"]) - truth, 4), "\n")
cat("DR（填补错、缺失对）的偏倚：",
    round(mean(res[, "DR_填错pi对"]) - truth, 4), "\n")
cat("IPW 的 SD：", round(sd(res[, "IPW_pi对"]), 4),
    "；DR 的 SD：", round(sd(res[, "DR_都对"]), 4), "\n")
cat("纵向数据：模型自带 SE / 自助法 SE =",
    signif(dr$naive_se / sd(boots[ok]), 3), "\n")

cat("\n完成。\n")
