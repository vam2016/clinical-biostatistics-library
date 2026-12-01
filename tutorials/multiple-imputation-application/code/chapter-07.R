# ============================================================
# 第 07 讲：生存数据
# 教学实现，不是原书代码；模拟数据为教学构造，非原书数据。
# 运行：Rscript code/chapter-07.R
# ============================================================

local_lib <- "/Users/lerist/work/Rlib"
if (dir.exists(local_lib)) .libPaths(c(local_lib, .libPaths()))

suppressMessages(library(survival))
suppressMessages(library(MASS))

pool_rubin <- function(est, vars) {
  Kk <- nrow(est)
  qbar <- colMeans(est)
  ubar <- colMeans(vars)
  bb <- apply(est, 2, var)
  Tvar <- ubar + (1 + 1/Kk) * bb
  df <- (Kk - 1) * (1 + ubar / ((1 + 1/Kk) * bb))^2
  se <- sqrt(Tvar)
  cbind(est = qbar, se = se)
}

# Nelson-Aalen 累积风险（边际），返回可按时间取值的阶梯函数
na_fun <- function(T, D) {
  sf <- survfit(Surv(T, D) ~ 1)
  tt <- sf$time
  hh <- c(0, sf$cumhaz)
  function(t) hh[findInterval(t, tt) + 1]
}

# ------------------------------------------------------------
cat("=== 1. Cox 实质模型下的协变量填补：完整记录、忽略结局的 FCS、\n")
cat("       累积风险 FCS（White-Royston 方法 4） ===\n")
cat("真值：h(t|X1,X2) = 0.03 exp(0.7 X1 - 0.5 X2)，X1 ~ Bern(0.5)，\n")
cat("X2|X1 ~ N(0.5 X1, 1)；删失 Exp(0.03)，约 50% 事件。\n")
cat("n = 1000；X1、X2 各自 30% MCAR；K = 10，重复 100 次。\n\n")

set.seed(20261119)
n <- 1000
K <- 10
R <- 100
burn <- 3
thin <- 1
truth <- c(0.7, -0.5)

gen_cox <- function() {
  X1 <- rbinom(n, 1, 0.5)
  X2 <- rnorm(n, 0.5 * X1, 1)
  eta <- 0.7 * X1 - 0.5 * X2
  Te <- rexp(n, 0.03 * exp(eta))
  Tc <- rexp(n, 0.03)
  list(X1 = X1, X2 = X2, T = pmin(Te, Tc), D = as.integer(Te <= Tc),
       o1 = runif(n) < 0.7, o2 = runif(n) < 0.7)
}

fit_cox <- function(X1, X2, T, D) {
  f <- coxph(Surv(T, D) ~ X1 + X2, ties = "breslow")
  list(est = coef(f), var = diag(vcov(f)))
}

init_missing <- function(d) {
  X1 <- d$X1; X2 <- d$X2
  X1[!d$o1] <- rbinom(sum(!d$o1), 1, mean(X1[d$o1]))
  X2[!d$o2] <- rnorm(sum(!d$o2), mean(X2[d$o2]), sd(X2[d$o2]))
  list(X1 = X1, X2 = X2)
}

mi_fcs <- function(d, use_outcome) {
  X1 <- d$X1; X2 <- d$X2; T <- d$T; D <- d$D; o1 <- d$o1; o2 <- d$o2
  st <- init_missing(d); X1 <- st$X1; X2 <- st$X2
  H <- na_fun(T, D); Hv <- H(T)
  est <- matrix(NA, K, 2); vv <- matrix(NA, K, 2); k <- 0
  for (it in 1:(burn + thin * K)) {
    rhs <- if (use_outcome) "X2 + D + Hv" else "X2"
    f1 <- glm(as.formula(paste("X1 ~", rhs)), family = binomial,
              data = data.frame(X1 = X1[o1], X2 = X2[o1],
                                D = D[o1], Hv = Hv[o1]))
    b1 <- mvrnorm(1, coef(f1), vcov(f1))
    p1 <- plogis(b1[1] + (if (use_outcome) b1[3] * D[!o1] + b1[4] * Hv[!o1] else 0) +
                   b1[2] * X2[!o1])
    X1[!o1] <- rbinom(sum(!o1), 1, p1)
    rhs2 <- if (use_outcome) "X1 + D + Hv" else "X1"
    f2 <- lm(as.formula(paste("X2 ~", rhs2)),
             data = data.frame(X2 = X2[o2], X1 = X1[o2],
                               D = D[o2], Hv = Hv[o2]))
    b2 <- mvrnorm(1, coef(f2), vcov(f2))
    s2 <- sum(resid(f2)^2) / f2$df.residual
    s2 <- f2$df.residual * s2 / rchisq(1, f2$df.residual)
    mu2 <- b2[1] + b2[2] * X1[!o2] +
      (if (use_outcome) b2[3] * D[!o2] + b2[4] * Hv[!o2] else 0)
    X2[!o2] <- rnorm(sum(!o2), mu2, sqrt(s2))
    if (it > burn && (it - burn) %% thin == 0) {
      k <- k + 1
      f <- fit_cox(X1, X2, T, D)
      est[k, ] <- f$est; vv[k, ] <- f$var
    }
  }
  pool_rubin(est, vv)
}

res <- list(CR = matrix(NA, R, 4), FCS0 = matrix(NA, R, 4),
            FCSH = matrix(NA, R, 4))
for (r in 1:R) {
  d <- gen_cox()
  cc <- d$o1 & d$o2
  f <- fit_cox(d$X1[cc], d$X2[cc], d$T[cc], d$D[cc])
  res$CR[r, ] <- c(f$est, sqrt(f$var))
  a <- mi_fcs(d, FALSE); res$FCS0[r, ] <- c(a[, 1], a[, 2])
  a <- mi_fcs(d, TRUE);  res$FCSH[r, ] <- c(a[, 1], a[, 2])
}
out <- NULL
for (m in names(res)) {
  A <- res[[m]]
  est <- A[, 1:2]; se <- A[, 3:4]
  bias <- colMeans(est) - truth
  empse <- apply(est, 2, sd)
  cov <- colMeans(abs(est - matrix(truth, R, 2, byrow = TRUE)) <= 1.96 * se)
  out <- rbind(out, data.frame(method = m,
                               bias_X1 = bias[1], bias_X2 = bias[2],
                               empse_X1 = empse[1], empse_X2 = empse[2],
                               cov_X1 = cov[1], cov_X2 = cov[2]))
}
print(out, row.names = FALSE, digits = 3)
cat("\n读法：忽略结局的 FCS 把两个系数都拉向 0；纳入删失指示 D 与\n")
cat("Nelson-Aalen 累积风险的 FCS 明显改善，偏倚与覆盖率都接近完整记录。\n\n")

# ------------------------------------------------------------
cat("=== 1b. SMC 接受概率的数值核对（式 7.9-7.11） ===\n")
cat("单个缺失的二元 X1：精确枚举 X1=0/1 的后验，与拒绝抽样比较。\n\n")

set.seed(20261120)
d <- gen_cox()
f <- coxph(Surv(d$T, d$D) ~ X1 + X2, data = d, ties = "breslow")
b <- coef(f)
sf <- survfit(Surv(d$T, d$D) ~ 1)
Hfun <- function(t) c(0, sf$cumhaz)[findInterval(t, sf$time) + 1]
m1 <- glm(X1 ~ X2, family = binomial,
          data = data.frame(X1 = d$X1[d$o1], X2 = d$X2[d$o1]))
pfun <- function(x2) plogis(coef(m1)[1] + coef(m1)[2] * x2)

smc_freq <- function(i, nsim = 8000) {
  x2 <- d$X2[i]; h <- Hfun(d$T[i]); p1 <- pfun(x2); s <- 0; nacc <- 0
  while (nacc < nsim) {
    prop <- rbinom(1, 1, p1)
    e <- b[1] * prop + b[2] * x2
    a <- if (d$D[i] == 1)
      min(1, h * exp(1 + e - h * exp(e))) else exp(-h * exp(e))
    if (runif(1) < a) { nacc <- nacc + 1; s <- s + prop }
  }
  s / nsim
}
mis <- which(!d$o1)[1:6]
p1v <- pfun(d$X2[mis])
postv <- numeric(length(mis))
for (j in seq_along(mis)) {
  i <- mis[j]; h <- Hfun(d$T[i])
  lik <- function(x) {
    e <- b[1] * x + b[2] * d$X2[i]
    if (d$D[i] == 1) exp(e - h * exp(e)) else exp(-h * exp(e))
  }
  postv[j] <- lik(1) * p1v[j] / (lik(1) * p1v[j] + lik(0) * (1 - p1v[j]))
}
simv <- sapply(mis, smc_freq, nsim = 8000)
cat("单位  D  精确后验  拒绝抽样频率  绝对差\n")
for (j in seq_along(mis)) {
  cat(sprintf("%4d  %d   %.4f      %.4f       %.4f\n",
              mis[j], d$D[mis[j]], postv[j], simv[j], abs(postv[j] - simv[j])))
}
cat("最大绝对差：", round(max(abs(postv - simv)), 4),
    "（8000 次接受值；蒙特卡洛误差约 0.006）\n\n")

# ------------------------------------------------------------
cat("=== 2. 填补删失事件时间：Weibull 实质模型 ===\n")
cat("真值：X1 ~ Bern(0.5)，X2 ~ N(0.5 X1, 1)，\n")
cat("S(t|X) = exp[-0.02 t^1.5 exp(0.7 X1 - 0.4 X2)]，删失 Exp(0.02)。\n")
cat("用 survreg 拟合 Weibull，抽参数，按条件生存分布填补删失时间。\n\n")

set.seed(20261121)
n2 <- 800
X1 <- rbinom(n2, 1, 0.5)
X2 <- rnorm(n2, 0.5 * X1, 1)
eta_true <- 0.7 * X1 - 0.4 * X2
Te <- (rexp(n2, 1) / (0.02 * exp(eta_true)))^(1 / 1.5)
Tc <- rexp(n2, 0.02)
T2 <- pmin(Te, Tc); D2 <- as.integer(Te <= Tc)

fitw <- survreg(Surv(T2, D2) ~ X1 + X2, dist = "weibull")
th <- c(coef(fitw), log(fitw$scale))
Vw <- vcov(fitw)
cens <- which(D2 == 0)

K2 <- 20
med <- matrix(NA, K2, 4)
colnames(med) <- c("overall", "X1=0", "X1=1", "margX1=1")
Tmarg_all <- matrix(NA, K2, length(cens))
for (k in 1:K2) {
  thd <- mvrnorm(1, th, Vw)
  mu <- thd[1]; g <- thd[2:3]; sg <- exp(thd[4])
  lam <- exp(-mu / sg)
  # survreg 的 gamma 与 Cox 的 beta 反号
  eta_hat <- -as.vector((cbind(X1, X2) %*% g) / sg)
  p <- 1 - exp(-lam * T2[cens]^(1 / sg) * exp(eta_hat[cens]))
  u <- runif(length(cens), p, 1)
  Tstar <- (-log(1 - u) / (exp(eta_hat[cens]) * lam))^sg
  med[k, 1] <- median(Tstar)
  med[k, 2] <- median(Tstar[X1[cens] == 0])
  med[k, 3] <- median(Tstar[X1[cens] == 1])
  fitm <- survreg(Surv(T2, D2) ~ 1, dist = "weibull")
  mum <- coef(fitm)[1]; sgm <- fitm$scale
  lamm <- exp(-mum / sgm)
  pm <- 1 - exp(-lamm * T2[cens]^(1 / sgm))
  um <- runif(length(cens), pm, 1)
  Tmarg <- (-log(1 - um) / lamm)^sgm
  Tmarg_all[k, ] <- Tmarg
  med[k, 4] <- median(Tmarg[X1[cens] == 1])
}
cat("删失人数：", length(cens), "\n")
cat("删失者真实事件时间中位数：", round(median(Te[cens]), 3), "\n")
cat("20 次参数抽样的填补中位数均值：\n")
cat("  总体：", round(mean(med[, 1]), 3),
    "；X1=0：", round(mean(med[, 2]), 3),
    "（真实 ", round(median(Te[cens][X1[cens] == 0]), 3), "）",
    "；X1=1：", round(mean(med[, 3]), 3),
    "（真实 ", round(median(Te[cens][X1[cens] == 1]), 3), "）\n")
cat("  忽略协变量的边际填补：X1=0 中位数 ",
    round(mean(Tmarg_all[, X1[cens] == 0]), 3),
    "；X1=1 中位数 ", round(mean(Tmarg_all[, X1[cens] == 1]), 3), "\n")
cat("读法：条件填补恢复了「X1=1 风险高、事件时间短」的组间差异；\n")
cat("忽略协变量时两组被填成相近的分布，组间差异被压缩。\n\n")

# ------------------------------------------------------------
cat("=== 3. 病例队列设计：全队列、子队列 CRA 与伪偏似然 ===\n")
cat("全队列 n = 2000；子队列 400 人；X1 仅在子研究（子队列 + 全部病例）测量。\n\n")

set.seed(20261122)
n3 <- 2000
X1c <- rbinom(n3, 1, 0.5)
X2c <- rnorm(n3, 0.5 * X1c, 1)
etac <- 0.7 * X1c - 0.4 * X2c
Tec <- rexp(n3, 0.02 * exp(etac))
Tcc <- rexp(n3, 0.015)
T3 <- pmin(Tec, Tcc); D3 <- as.integer(Tec <= Tcc)
sub <- sample(c(rep(TRUE, 400), rep(FALSE, n3 - 400)))

f_full <- coxph(Surv(T3, D3) ~ X1c + X2c, ties = "breslow")
f_sub <- coxph(Surv(T3[sub], D3[sub]) ~ X1c[sub] + X2c[sub], ties = "breslow")

cc_nll <- function(b) {
  eta <- b[1] * X1c + b[2] * X2c
  ev <- which(D3 == 1)
  nll <- 0
  for (j in ev) {
    inR <- (sub & T3 >= T3[j])
    den <- sum(exp(eta[inR]))
    if (!sub[j]) den <- den + exp(eta[j])
    nll <- nll - (eta[j] - log(den))
  }
  nll
}
fit_cc <- optim(c(0, 0), cc_nll, method = "BFGS", hessian = TRUE)
se_cc <- sqrt(diag(solve(fit_cc$hessian)))

cat("全队列 Cox：      beta1 =", round(coef(f_full)[1], 3),
    "，beta2 =", round(coef(f_full)[2], 3), "\n")
cat("子队列 CRA：      beta1 =", round(coef(f_sub)[1], 3),
    "，beta2 =", round(coef(f_sub)[2], 3), "\n")
cat("病例队列伪偏似然：beta1 =", round(fit_cc$par[1], 3),
    "（朴素 SE", round(se_cc[1], 3), "），beta2 =", round(fit_cc$par[2], 3),
    "（朴素 SE", round(se_cc[2], 3), "）\n")
cat("说明：伪偏似然的 SE 需用三明治估计；此处只作点估计演示。\n\n")

# 加权累积风险的数值核对
nS0 <- sum(sub)
ev <- sort(unique(T3[D3 == 1]))
times <- quantile(T3[D3 == 1], c(0.25, 0.5, 0.75))
Hcc <- function(t) {
  s <- 0
  for (tk in ev[ev <= t]) s <- s + 1 / sum(sub & T3 >= tk)
  (nS0 / n3) * s
}
Hccstar <- function(t) {
  s <- 0
  for (tk in ev[ev <= t]) {
    inR <- sub & T3 >= tk
    ncc <- sum(inR) + (!sub[which(T3 == tk & D3 == 1)[1]])
    s <- s + 1 / ncc
  }
  s
}
cat("加权累积风险核对（t 为事件时间的 25%、50%、75% 分位）：\n")
for (t in times) {
  cat("t =", round(t, 2), "：H_CC =", round(Hcc(t), 4),
      "，H_CC* =", round(Hccstar(t), 4),
      "，比值 =", round(Hcc(t) / Hccstar(t), 3),
      "；风险人数比 n(t)/n_S(t) =",
      round(sum(T3 >= t) / sum(sub & T3 >= t), 3), "\n")
}
cat("n/n_S(0) =", round(n3 / nS0, 3), "\n")
cat("说明：H_CC 与 H_CC* 的比值约等于子队列抽样比 n_S(0)/n；\n")
cat("因此 H_CC* 可直接由子研究数据用 Nelson-Aalen 得到，二者只差一个常数。\n")
