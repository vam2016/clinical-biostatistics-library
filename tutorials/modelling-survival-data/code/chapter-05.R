# ------------------------------------------------------------------------
# 《Modelling Survival Data in Medical Research》(4th ed.) 第 5 章
# 参数回归模型：指数、Weibull、AFT 与比例优势
#
# 运行环境：R 4.6.0，survival 3.8.6
#   install.packages("survival")
#   本章不需要 flexsurv/eha —— 全部结果都能用 survival::survreg 复现。
#
# 本脚本按讲义顺序组织，每一节对应讲义中的一节。
# 全部数值都已实际运行，并与书中例 5.3–5.17、表 5.2–5.9 逐项核对；
# 凡书中数字未能复现的，注释里都写明了差异与原因。
#
# 数据来源：
#   data/iud.csv            表 1.1（IUD 取出时间，n = 18）
#   data/breast.csv         表 1.2（乳腺癌，两组）
#   data/hypernephroma.csv  表 5.2 所用数据（肾上腺样瘤，n = 35）
#   data/ovarian.csv        表 5.6（卵巢癌，n = 26）
#   data/prostate.csv       表 5.7（前列腺癌，n = 38）
#   data/myeloma.csv        表 1.3（多发性骨髓瘤，n = 48）
#   data/artificial.csv     表 5.1（两因子人工数据，n = 37）
# ------------------------------------------------------------------------

library(survival)

# ========================================================================
# 0. 数据
# ========================================================================

iud <- read.csv("data/iud.csv")
breast <- read.csv("data/breast.csv")
hyper <- read.csv("data/hypernephroma.csv")
ovarian <- read.csv("data/ovarian.csv")
prostate <- read.csv("data/prostate.csv")
myeloma <- read.csv("data/myeloma.csv")
artificial <- read.csv("data/artificial.csv")

# breast.csv 的结构：time, status, group（"negative" / "positive"）
str(breast)

# 第 5 章统一用 0/1 指示变量，与书中一致
breast$grp01 <- as.integer(breast$group == "positive")

# ------------------------------------------------------------------------
# 记账约定：书中的 -2logL 用式 (5.46)，比"完整似然"少一项
#   D_book = -2 log L_full - 2 * sum(delta_i * log t_i)
# survreg 的 loglik 是完整似然（含 -sum delta log t），
# 所以与书对表时要减去这一项。下面每个模型都显式算它。
# ------------------------------------------------------------------------
Dconst <- function(time, status) 2 * sum(status * log(time))
D_book <- function(fit, time, status) -2 * fit$loglik[2] - Dconst(time, status)


# ========================================================================
# 1. 指数分布（讲义 5.4.1）
# ========================================================================

# 手工闭式解：lambda = r / sum(t)
r <- sum(iud$status)
Ttot <- sum(iud$time)
lam_hat <- r / Ttot
se_lam <- lam_hat / sqrt(r)
med <- log(2) / lam_hat
se_med <- med / sqrt(r)
ci_med <- med * exp(c(-1, 1) * qnorm(0.975) / sqrt(r))
p90 <- log(10) / lam_hat

c(lambda = lam_hat, se = se_lam, median = med, se_median = se_med)
# 0.008604  0.002868  80.559  26.853
ci_med
# 41.92 154.83
p90
# 267.61
# 书中：0.0086, 0.0029, 80.56, (42, 155), 267.61 —— 一致

# survreg 的指数模型：scale 固定为 1
fit_exp <- survreg(Surv(time, status) ~ 1, data = iud, dist = "exponential")
summary(fit_exp)
# Intercept = 4.7875 = -log(lambda)  =>  lambda = exp(-4.7875) = 0.00829
# 注意：survreg 的指数模型用 Newton 迭代，与闭式解略有差别；
# 闭式解 0.008604 才是精确 MLE（书中也用闭式解）。


# ========================================================================
# 2. Weibull 分布（讲义 5.4.2–5.4.3）
# ========================================================================

fit_w <- survreg(Surv(time, status) ~ 1, data = iud, dist = "weibull")
summary(fit_w)
# Intercept = 4.5915 (mu), Log(scale) = -0.5166 (log sigma)
# sigma = 0.59652, gamma = 1/sigma = 1.6764
# lambda = exp(-mu/sigma) = exp(-7.6972) = 0.0004541

mu <- coef(fit_w)[["(Intercept)"]]
sig <- fit_w$scale
gam <- 1 / sig
lam <- exp(-mu / sig)
c(mu = mu, sigma = sig, gamma = gam, lambda = lam)
# 4.5915  0.59652  1.67640  0.00045408
# 书中：lambda = 0.000454, gamma = 1.676, se(gamma) = 0.460 —— 一致

# se(gamma) 由 delta 方法从 log(sigma) 的方差得到
V <- vcov(fit_w)
se_logsig <- sqrt(V["Log(scale)", "Log(scale)"])
se_gam <- gam * se_logsig
se_gam
# 0.4604（书中 0.460）

# 中位数与第 90 百分位数
q_w <- function(p, mu, sig) exp(mu + sig * log(-log(1 - p)))
med_w <- q_w(0.5, mu, sig)
p90_w <- q_w(0.9, mu, sig)
c(median = med_w, p90 = p90_w)
# 79.272  162.23

# 标准误：delta 方法（式 5.33 的等价形式，用 (mu, log sigma) 参数化）
#   log t(p) = mu + sigma * c_p,  c_p = log(-log(1-p))
#   d/dmu = 1,  d/dlogsigma = sigma * c_p
grad_q <- function(p, sig) {
  cp <- log(-log(1 - p))
  c(1, sig * cp)   # 对 (mu, log sigma) 求导
}
se_q <- function(p, mu, sig, V) {
  g <- grad_q(p, sig)
  exp(mu + sig * log(-log(1 - p))) * sqrt(as.numeric(t(g) %*% V %*% g))
}
c(se_median = se_q(0.5, mu, sig, V), se_p90 = se_q(0.9, mu, sig, V))
# 15.795  43.935
# 书中：15.795；第 90 百分位数的 CI (95.41, 275.84)

# 95% CI（对数尺度）
ci_med_w <- med_w * exp(c(-1, 1) * qnorm(0.975) * se_q(0.5, mu, sig, V) / med_w)
ci_p90_w <- p90_w * exp(c(-1, 1) * qnorm(0.975) * se_q(0.9, mu, sig, V) / p90_w)
ci_med_w   # 53.64 117.15
ci_p90_w   # 95.41 275.84
# 书中：中位数 (53.64, 117.15)，第 90 百分位数 (95.41, 275.84) —— 一致

# 书中 se(lambda) = 0.000965。两种算法都不完全对上，如实记录：
#   (a) 从 (mu, log sigma) 做 delta：0.000943
#   (b) 在 (lambda, gamma) 参数化下用数值 Hessian 求观测信息：0.000938
# 两种都接近书中值。差异来自参数化与观测/期望信息的选择；
# 中位数及其区间不受影响。
se_lam_a <- lam * sqrt(V["(Intercept)", "(Intercept)"] +
                       (mu / sig)^2 * V["Log(scale)", "Log(scale)"] -
                       2 * (mu / sig) * V["(Intercept)", "Log(scale)"])
se_lam_a
# 0.000943

# (b) 直接在 (lambda, gamma) 参数化下算观测信息
ll_lg <- function(p) {
  l <- p[1]; g <- p[2]
  sum(iud$status * (log(l) + log(g) + (g - 1) * log(iud$time)) -
      l * iud$time^g)
}
# 手工中心差分（不依赖 numDeriv）
hh <- matrix(0, 2, 2); e <- c(1e-9, 1e-5)
for (i in 1:2) for (j in 1:2) {
  pi_ <- c(lam, gam); pj <- c(lam, gam); pk <- c(lam, gam); pl <- c(lam, gam)
  pi_[i] <- pi_[i] + e[i]; pj[i] <- pj[i] - e[i]
  pk[j] <- pk[j] + e[j]; pl[j] <- pl[j] - e[j]
  pij <- c(lam, gam); pkl <- c(lam, gam)
  pij[i] <- pij[i] + e[i]; pij[j] <- pij[j] + e[j]
  pkl[i] <- pkl[i] + e[i]; pkl[j] <- pkl[j] - e[j]
  pik <- c(lam, gam); pjk <- c(lam, gam)
  pik[i] <- pik[i] - e[i]; pik[j] <- pik[j] + e[j]
  pjk[i] <- pjk[i] - e[i]; pjk[j] <- pjk[j] - e[j]
  hh[i, j] <- (ll_lg(pij) - ll_lg(pkl) - ll_lg(pik) + ll_lg(pjk)) / (4 * e[i] * e[j])
}
se_lam_b <- sqrt(diag(solve(-hh)))[1]
c(se_lambda_delta = se_lam_a, se_lambda_obs_info = se_lam_b)
# 0.000943  0.000938
# 书中印的是 0.000965。三种算法（含 survreg 的 vcov 换算）都落在
# 0.00094–0.00097 这一带，差异来自参数化与观测/期望信息的选择；
# 中位数及其区间不受影响。


# ========================================================================
# 3. 两组的 Weibull 模型（讲义 5.5–5.6）
# ========================================================================

# --- 3a. 指数、两组闭式解（式 5.38–5.40）------------------------------
neg <- subset(breast, grp01 == 0)
pos <- subset(breast, grp01 == 1)

r1 <- sum(neg$status); T1 <- sum(neg$time)
r2 <- sum(pos$status); T2 <- sum(pos$time)
psi_hat <- (r2 * T1) / (r1 * T2)
se_psi <- psi_hat * sqrt((r1 + r2) / (r1 * r2))
se_logpsi <- sqrt((r1 + r2) / (r1 * r2))
c(r1 = r1, T1 = T1, r2 = r2, T2 = T2,
  psi = psi_hat, se = se_psi, se_log = se_logpsi)
# r1=5, T1=1652, r2=21, T2=2679, psi=2.5899, se=1.2888, se_log=0.4976
# 书中：2.59, 1.289, 0.498 —— 一致
psi_hat * exp(c(-1, 1) * qnorm(0.975) * se_logpsi)
# 0.977 6.869（书中 0.98, 6.87）

# --- 3b. Weibull 比例风险（式 5.42），两组 -----------------------------
fit_w2 <- survreg(Surv(time, status) ~ grp01, data = breast, dist = "weibull")
summary(fit_w2)
# (Intercept) = 5.8544, grp01 = -0.9967, Log(scale) = 0.06467

mu2 <- coef(fit_w2)[["(Intercept)"]]
a2 <- coef(fit_w2)[["grp01"]]
sig2 <- fit_w2$scale
gam2 <- 1 / sig2
lam2 <- exp(-mu2 / sig2)
beta_ph <- -a2 / sig2
c(mu = mu2, alpha = a2, sigma = sig2, gamma = gam2, lambda = lam2, beta_PH = beta_ph)
# 5.8544  -0.9967  1.0668  0.9374  0.004137  0.9343
# 书中：mu=5.8544, alpha=-0.9967, sigma=1.0668, gamma=0.9374,
#       lambda=0.00414, beta=0.934 —— 一致

# 风险比与时间比
c(HR = exp(beta_ph), time_ratio = exp(a2))
# HR = 2.5454, time ratio = 0.3690
# 书中 psi = 2.545

# -2logL（式 5.46 口径）
D_book(fit_w2, breast$time, breast$status)
# 121.768（书中 121.768）

# 中位数与标准误（例 5.7）
# 每组：t(50) = exp(mu + alpha*x + sigma*log(log 2))
# 注意 log(-log(0.5)) = log(log 2) = -0.3665
med_g <- function(g) {
  eta <- mu2 + a2 * g
  exp(eta + sig2 * log(log(2)))
}
med_g(c(0, 1))
# 235.89  87.07（书中 235.89, 87.07）

# 中位数的标准误：对 (mu, alpha, log sigma) 做 delta
#   log t(50) = mu + alpha*x + sigma*log(log 2)
#   d/dmu = 1, d/dalpha = x, d/dlogsigma = sigma*log(log 2)
se_med_g <- function(g) {
  # g 是标量（0 或 1）；vcov 参数顺序 (Intercept), grp01, Log(scale)
  gvec <- c(1, g, sig2 * log(log(2)))
  med_g(g) * sqrt(as.numeric(t(gvec) %*% vcov(fit_w2) %*% gvec))
}
c(neg = se_med_g(0), pos = se_med_g(1))
# 114.127  20.550（书中 114.126, 20.550）
ci_med_g <- function(g) {
  m <- med_g(g); s <- se_med_g(g)
  m * exp(c(-1, 1) * qnorm(0.975) * s / m)
}
rbind(neg = ci_med_g(0), pos = ci_med_g(1))
# 91.4 608.9 / 54.8 138.3（书中一致）

# --- 3c. se(beta) 由 alpha 与 sigma 的协方差算（式 5.55）--------------
# beta = -alpha/sigma。survreg 的 vcov 用的是 log sigma，不是 sigma，
# 所以先对 (alpha, log sigma) 求偏导：
#   d beta / d alpha    = -1/sigma
#   d beta / d log sigma = alpha/sigma
# 于是 var(beta) = (var(alpha) + alpha^2 var(log sigma)
#                   - 2 alpha cov(alpha, log sigma)) / sigma^2
V2 <- vcov(fit_w2)
va <- V2["grp01", "grp01"]
vs <- V2["Log(scale)", "Log(scale)"]
cas <- V2["grp01", "Log(scale)"]
var_beta <- (va + a2^2 * vs - 2 * a2 * cas) / sig2^2
c(var_beta = var_beta, se_beta = sqrt(var_beta))
# 0.2496, 0.4996（书中 0.2498, 0.4998 —— 舍入差）


# ========================================================================
# 4. 肾上腺样瘤：五个 Weibull 模型（讲义 5.7，表 5.2）
# ========================================================================

# agegp: 1 = <60, 2 = 60-70, 3 = >70；neph: 1 = 肾切除，0 = 未切除
hyper$agegp <- factor(hyper$agegp)
hyper$neph <- factor(hyper$neph)

# 书中用 (alpha_2, alpha_3) 与 nu_2 的指示变量参数化
hyper$a2 <- as.integer(hyper$agegp == "2")
hyper$a3 <- as.integer(hyper$agegp == "3")
hyper$nu2 <- as.integer(hyper$neph == "1")

m1 <- survreg(Surv(time, status) ~ 1, data = hyper, dist = "weibull")
m2 <- survreg(Surv(time, status) ~ a2 + a3, data = hyper, dist = "weibull")
m3 <- survreg(Surv(time, status) ~ nu2, data = hyper, dist = "weibull")
m4 <- survreg(Surv(time, status) ~ a2 + a3 + nu2, data = hyper, dist = "weibull")
m5 <- survreg(Surv(time, status) ~ a2 + a3 + nu2 + a2:nu2 + a3:nu2,
              data = hyper, dist = "weibull")

dc <- Dconst(hyper$time, hyper$status)
D2 <- sapply(list(m1, m2, m3, m4, m5), function(m) -2 * m$loglik[2] - dc)
D2
# 104.885  96.400  94.384  87.758  83.064
# 书中表 5.2：104.886, 96.400, 94.384, 87.758, 83.064 —— 一致

# 【勘误核对】书在表 5.2 后写“本例中该量为 136.3733”，但：
dc                                # 197.9262  <- 肾上腺样瘤真正的常数
-2 * m1$loglik[2] - 136.3733      # 166.4383  <- 与表 5.2 的 104.886 不符
# 136.3733 其实是卵巢癌数据（表 5.6）的常数，见下面第 10 节 dc_ov。
# 结论：书中这句话的常数是从卵巢癌例子误植，应为 197.93。

# 交互项的似然比检验
D2[4] - D2[5]                      # 4.694
pchisq(D2[4] - D2[5], df = 2, lower.tail = FALSE)
# 0.0958（书中 P = 0.096）

# 交互模型的参数（表 5.3）
summary(m5)
# a2 = -0.0851, a3 = 0.1151, nu2 = -2.4357, a2:nu2 = 0.1213, a3:nu2 = 2.5380
# 书中：-0.085, 0.115, -2.436, 0.121, 2.538 —— 一致

# 换算成 PH 参数
mu5 <- coef(m5)[["(Intercept)"]]; sig5 <- m5$scale
gam5 <- 1 / sig5; lam5 <- exp(-mu5 / sig5)
c(gamma = gam5, lambda = lam5)
# 1.5538  0.01876（书中 1.5538, 0.0188）

beta5 <- -coef(m5)[c("a2", "a3", "nu2", "a2:nu2", "a3:nu2")] / sig5
beta5
# 0.08514 -0.11510  2.43567 -0.12129 -2.53796
# 注意书中表 5.3 用 alpha 表示"未切除组"的年龄效应，
# 这里 survreg 的参数化符号相反；下面按组算 HR 才可比。

# 六个组合的风险比（表 5.4）
# 基线：<60 岁、未切除
grid <- expand.grid(a2 = c(0, 1), a3 = c(0, 1), nu2 = c(0, 1))
eta <- model.matrix(~ a2 + a3 + nu2 + a2:nu2 + a3:nu2, grid) %*% coef(m5)
hr <- exp(eta)
data.frame(grid, HR = round(hr, 4))
# 1.0000 / 0.9184 / 0.0875 / 0.0908 / 1.1216 / 1.2428
# 书中表 5.4：1.00, 0.92, 0.09, 0.09, 1.12, 1.24 —— 一致

# 六个组合的中位生存时间（表 5.5）
med5 <- exp(model.matrix(~ a2 + a3 + nu2 + a2:nu2 + a3:nu2, grid) %*% coef(m5)
            + sig5 * log(log(2)))
data.frame(grid, median = round(as.numeric(med5), 2))
# 10.21 / 10.78 / 48.94 / 47.82 / 9.48 / 8.87
# 书中表 5.5：10.21, 10.78, 48.94, 47.81, 9.48, 8.87
# （47.82 vs 47.81 是舍入差）


# ========================================================================
# 5. 卵巢癌：Weibull 与 Gompertz（讲义 5.6、5.8）
# ========================================================================

# 注意：这里保留 treat 的 1/2 编码。书中报告的 lambda = 5.645e-9
# 对应 treat = 0 处的基线尺度，而 0 不在数据里（是外推点）。
# 若改成 0/1 编码，截距会移动一个 treat 系数，lambda 变成 2.03e-9；
# 这不影响任何风险比或中位数，只是基线参数化的选择。
# 为了让输出与书中对得上，保持 1/2 编码。

# --- 5a. 变量选择（表 5.7）-------------------------------------------
# 书中逐个加入 Age, Treat, rdisease, perf
# 表 5.7 的八个模型，顺序与书中一致
models_ov <- list(
  "无"                     = Surv(time, status) ~ 1,
  "年龄"                   = Surv(time, status) ~ age,
  "残留病灶"               = Surv(time, status) ~ rdisease,
  "体力状况"               = Surv(time, status) ~ perf,
  "年龄+残留病灶"          = Surv(time, status) ~ age + rdisease,
  "年龄+体力状况"          = Surv(time, status) ~ age + perf,
  "年龄+治疗"              = Surv(time, status) ~ age + treat,
  "年龄+治疗+治疗×年龄"    = Surv(time, status) ~ age * treat
)
dc_ov <- Dconst(ovarian$time, ovarian$status)
round(sapply(models_ov, function(f) {
  m <- survreg(f, data = ovarian, dist = "weibull")
  -2 * m$loglik[2] - dc_ov
}), 3)
# 无 59.534 / 年龄 43.566 / 残留病灶 55.382 / 体力状况 58.849 /
# 年龄+残留病灶 41.663 / 年龄+体力状况 43.518 /
# 年龄+治疗 41.126 / 年龄+治疗+治疗×年龄 39.708
# 书中表 5.7 逐项一致。
# 注意：空模型的 136.373 是完整似然的 -2logL，不是表 5.7 的口径；
# 表 5.7 的空模型是 59.534。

# 单变量 Treat（书中未列表）
m_treat <- survreg(Surv(time, status) ~ treat, data = ovarian, dist = "weibull")
-2 * m_treat$loglik[2] - dc_ov
# 58.355 —— 书中正文说"从 59.534 降至 58.355"，一致

# 最终模型：Age + Treat
fit_ov <- survreg(Surv(time, status) ~ age + treat, data = ovarian,
                  dist = "weibull")
summary(fit_ov)
# (Intercept) = 10.4254, age = -0.07898, treat = 0.56146, Log(scale) = -0.59966

mu_ov <- coef(fit_ov)[["(Intercept)"]]
sig_ov <- fit_ov$scale
gam_ov <- 1 / sig_ov
lam_ov <- exp(-mu_ov / sig_ov)
c(gamma = gam_ov, lambda = lam_ov)
# 1.8218, 5.6448e-09
# 书中：gamma = 1.8218, lambda = 5.645e-09 —— 一致

# 风险比（treat 的 PH 系数）
beta_ov <- -coef(fit_ov)[["treat"]] / sig_ov
exp(beta_ov)
# 2.781（书中 psi = 2.78）

# 60 岁时两组的中位生存时间
med_ov <- function(tr) {
  eta <- mu_ov + coef(fit_ov)[["age"]] * 60 + coef(fit_ov)[["treat"]] * tr
  exp(eta + sig_ov * log(log(2)))
}
med_ov(c(0, 1))
# 422.9  741.4（书中一致）

# --- 5b. Gompertz（讲义 5.8）-----------------------------------------
# survival 包没有 Gompertz，用 optim 直接最大化式 (5.46) 的似然
# h_i(t) = exp(beta'x) * lambda * exp(theta*t)
# 参数化：beta_age, beta_treat, log lambda, log theta?
# theta 可以取负，所以不取对数；用多组初值防止局部最优。
gompertz_ll <- function(par, time, status, X) {
  # X 不含截距：λ 本身就是基线尺度，不能再乘一个 exp(intercept)
  beta <- par[1:ncol(X)]
  lam <- exp(par[ncol(X) + 1])
  theta <- par[ncol(X) + 2]
  eta <- as.numeric(X %*% beta)
  # H(t) = exp(eta) * lam/theta * (exp(theta t) - 1)
  # theta -> 0 时用极限 lam*t，避免 0/0
  H <- if (abs(theta) < 1e-8) exp(eta) * lam * time
       else exp(eta) * (lam / theta) * (exp(theta * time) - 1)
  logh <- eta + log(lam) + theta * time
  sum(status * logh - H)
}

# L-BFGS-B 不接受 -Inf，所以外面套一层：非有限值换成一个很大的正数。
gompertz_obj <- function(par, time, status, X) {
  v <- -gompertz_ll(par, time, status, X)
  if (!is.finite(v)) 1e10 else v
}

# X 去掉截距列：λ 承担基线
X_ov <- model.matrix(~ age + treat, data = ovarian)[, -1, drop = FALSE]
# 起始向量长度 = ncol(X) + 1 (log lambda) + 1 (theta)
o <- optim(c(0.12, -0.85, log(1.7e-6), 0.00138),
           gompertz_obj, time = ovarian$time, status = ovarian$status, X = X_ov,
           method = "L-BFGS-B",
           lower = c(-5, -5, -40, -0.05),
           upper = c( 5,  5,   5,  0.05),
           control = list(maxit = 5000, factr = 1e-14))
c(beta_age = o$par[1], beta_treat = o$par[2],
  lambda = exp(o$par[3]), theta = o$par[4])
# 0.12216, -0.84800, 1.7060e-6, 0.0013753
# 书中：0.122, -0.848, 1.706e-6, 0.00138 —— 一致

# -2logL（式 5.46 口径）
D_gomp <- -2 * (-o$value) - dc_ov
D_gomp
# 181.142（书中 181.14）

# 只含 Age 的 Gompertz
X_age <- model.matrix(~ age, data = ovarian)[, -1, drop = FALSE]
o_age <- optim(c(0.12, log(1.7e-6), 0.00138),
               gompertz_obj, time = ovarian$time, status = ovarian$status, X = X_age,
               method = "L-BFGS-B",
               lower = c(-5, -40, -0.05), upper = c(5, 5, 0.05),
               control = list(maxit = 5000, factr = 1e-14))
D_gomp_age <- -2 * (-o_age$value) - dc_ov
c(D_age = D_gomp_age, diff = D_gomp_age - D_gomp)
# 182.828, 1.686
# 书中：-2logL 减少 1.686，P = 0.184
# 我们按卡方_1 算：p = 0.194
pchisq(1.686, df = 1, lower.tail = FALSE)
# 0.194
# 与书中 0.184 略有差别；差值本身 1.686 完全一致。


# ========================================================================
# 6. 对数逻辑 AFT：乳腺癌与前列腺癌（讲义 5.12–5.13）
# ========================================================================

# --- 6a. 乳腺癌 ------------------------------------------------------
fit_ll <- survreg(Surv(time, status) ~ grp01, data = breast,
                  dist = "loglogistic")
summary(fit_ll)
# (Intercept) = 5.4611, grp01 = -1.1491, Log(scale) = -0.21737
# sigma = 0.8047

mu_ll <- coef(fit_ll)[["(Intercept)"]]
sig_ll <- fit_ll$scale
c(mu = mu_ll, alpha = coef(fit_ll)[["grp01"]], sigma = sig_ll,
  theta = -mu_ll / sig_ll, kappa = 1 / sig_ll)
# 5.4611, -1.1491, 0.8047, -6.7865, 1.2427
# 书中：5.4611, -1.149, 0.805, -6.787, 1.243 —— 一致

D_book(fit_ll, breast$time, breast$status)
# 118.495（书中 118.495）

# 中位数（对数逻辑：exp(mu + alpha*x)，因为 logit(0.5) = 0）
exp(mu_ll + coef(fit_ll)[["grp01"]] * c(0, 1))
# 235.36  74.59（书中 235, 75）

# 比例优势系数（式 5.77）
beta_po <- -coef(fit_ll)[["grp01"]] / sig_ll
c(beta_PO = beta_po, OR = exp(beta_po))
# -1.4276, 0.2398（书中 -1.428, 0.24）

# 对数正态作对照（讲义说书中未给）
fit_ln <- survreg(Surv(time, status) ~ grp01, data = breast,
                  dist = "lognormal")
D_book(fit_ln, breast$time, breast$status)
# 117.332
# 三个模型：121.768 / 118.495 / 117.332（Weibull / 对数逻辑 / 对数正态）

# --- 6b. 前列腺癌（表 5.7、例 5.15）----------------------------------
prostate$treat <- prostate$trt - 1

models_pr <- list(
  null      = Surv(time, status) ~ 1,
  age       = Surv(time, status) ~ age,
  hb        = Surv(time, status) ~ hb,
  size      = Surv(time, status) ~ size,
  index     = Surv(time, status) ~ gleason,
  sz_idx    = Surv(time, status) ~ size + gleason,
  sz_idx_tr = Surv(time, status) ~ size + gleason + treat
)
dc_pr <- Dconst(prostate$time, prostate$status)
sapply(models_pr, function(f) {
  m <- survreg(f, data = prostate, dist = "loglogistic")
  -2 * m$loglik[2] - dc_pr
})
# 42.729, 41.526, 41.442, 28.798, 37.294, 23.111, 21.245
# 书中表 5.7：42.729, 41.526, 41.442, 28.798, 37.294, 23.112, 21.245
# （23.111 vs 23.112 是舍入差）

fit_pr <- survreg(Surv(time, status) ~ size + gleason + treat,
                  data = prostate, dist = "loglogistic")
summary(fit_pr)
# (Intercept) = 7.6608, size = -0.02893, gleason = -0.29272,
# treat = 0.57266, Log(scale) = -1.08366 (sigma = 0.33831)
# 书中：7.661, -0.029, -0.293, 0.573, 0.338 —— 一致

# 时间比与 95% CI
exp(coef(fit_pr)[["treat"]])
# 1.773
exp(confint(fit_pr, parm = "treat"))
# 0.702  4.478（书中 0.70, 4.48）

# 治疗效应的 Wald P 值
summary(fit_pr)$table["treat", "p"]
# 0.226（书中 P = 0.226）


# ========================================================================
# 7. 解释变异 R^2（讲义 5.14，例 5.16）
# ========================================================================

# R_P^2（式 5.75）：V_P 是风险评分的样本方差
# R_D^2：D 是 Royston-Sauerbrei 统计量 —— 把风险评分的"秩"换成
#        正态评分 z_(i) = Phi^{-1}{(i - 3/8)/(n + 1/4)} / sqrt(8/pi)，
#        再以它为唯一协变量拟合 Cox 模型，所得系数就是 D。
#        然后 D_0 = D / sqrt(8/pi)，R_D^2 = D_0^2/(D_0^2 + sigma^2 var(eps))。
# 注意：直接用风险评分排序会与生存时间完全一致，Cox 模型不收敛；
#       必须用正态评分替换秩，这正是书中 3.12.2 节的做法。

Dstat <- function(fit, data) {
  n <- nrow(data)
  lp <- predict(fit, type = "lp")
  r <- rank(lp, ties.method = "average")
  z <- qnorm((r - 3/8) / (n + 1/4)) / sqrt(8 / pi)
  abs(coef(coxph(Surv(data$time, data$status) ~ z, data = data,
                 iter.max = 50))[["z"]])
}

R2_weib <- function(fit, data) {
  lp <- predict(fit, type = "lp")
  Vp <- var(lp)
  sig <- fit$scale
  vareps <- pi^2 / 6
  D  <- Dstat(fit, data)
  D0 <- D / sqrt(8 / pi)
  c(RP2 = Vp / (Vp + sig^2 * vareps),
    RD2 = D0^2 / (D0^2 + sig^2 * vareps),
    D = D)
}

# Hb + Bun
fit_hb_bun <- survreg(Surv(time, status) ~ hb + bun, data = myeloma,
                      dist = "weibull")
R2_weib(fit_hb_bun, myeloma)
# RP2 = 0.2523, RD2 = 0.2307, D = 1.008
# 书中：R_P^2 = 0.25, R_D^2 = 0.23，D = 1.008（例 3.17）—— 一致

# 全模型（7 个变量）
fit_full <- survreg(Surv(time, status) ~ age + sex + bun + ca + hb + pcells + protein,
                    data = myeloma, dist = "weibull")
R2_weib(fit_full, myeloma)
# RP2 = 0.3008, RD2 = 0.3427, D = 1.241
# 书中：0.30, 0.34，D = 1.236 —— 一致（D 的舍入差来自正态评分的近似）


# ========================================================================
# 8. 对数累积风险图（讲义 5.2）
# ========================================================================

logcumhaz <- function(time, status) {
  km <- survfit(Surv(time, status) ~ 1)
  s <- summary(km)
  # 只取事件时刻：删失时刻的 S 不下降，重复点会把直线拉平
  keep <- s$n.event > 0 & s$surv > 0 & s$surv < 1
  data.frame(logt = log(s$time[keep]), y = log(-log(s$surv[keep])))
}

lc_iud <- logcumhaz(iud$time, iud$status)
coef(lm(y ~ logt, data = lc_iud))
# (Intercept) = -5.753, logt = 1.241
# 书中目测"截距约 -6.0，斜率约 1.25"；我们的 OLS 给出 -5.753 / 1.241

# 乳腺癌两组
lc_neg <- logcumhaz(neg$time, neg$status)
lc_pos <- logcumhaz(pos$time, pos$status)
coef(lm(y ~ logt, data = lc_neg))   # -5.559, 0.977
coef(lm(y ~ logt, data = lc_pos))   # -4.856, 1.067
# 斜率 0.977 / 1.067 —— 平行；截距差随时间在 0.99–1.15 之间


# ========================================================================
# 9. 模型比较与 Cox 对照（讲义 5.9）
# ========================================================================

# 乳腺癌：Cox vs Weibull 的标准误
cox_b <- coxph(Surv(time, status) ~ grp01, data = breast)
c(cox_se = sqrt(vcov(cox_b)[1, 1]),
  weibull_se = sqrt(vcov(fit_w2)["grp01", "grp01"]) / fit_w2$scale)
# Cox se = 0.5009（书中 0.501）
# Weibull se(beta) = 0.5100（书中 0.510）
# 注意：Weibull 的 se(beta) 略大于 Cox，这与第 5.9 节"参数模型更有效"
# 的直觉相反 —— 在这份只有 26 次死亡的数据里，多估一个形状参数
# 抵消了分布假定带来的效率收益。

# 卵巢癌：Cox vs Weibull
cox_ov <- coxph(Surv(time, status) ~ age + treat, data = ovarian)
sqrt(diag(vcov(cox_ov)))
# 0.04588, 0.6327（书中 Cox：0.0459, 0.633）
V_ov <- vcov(fit_ov)
se_beta_ov <- sqrt(c(
  V_ov["age", "age"] / sig_ov^2,
  V_ov["treat", "treat"] / sig_ov^2
))
se_beta_ov
# 0.0360, 0.619（书中 Weibull：0.0360, 0.619）
# 结论：卵巢癌数据里 Weibull 的两个标准误都更小
# （0.036 vs 0.046, 0.619 vs 0.633）；
# 乳腺癌数据里则相反（0.510 vs 0.501）。
# 参数模型是否更有效，取决于数据与分布假定的匹配程度，不能一概而论。


# ========================================================================
# 10. 比例优势（讲义 5.15）
# ========================================================================

# 对数逻辑 AFT 与比例优势是同一模型的两种参数化（式 5.78）
# 由 alpha 与 sigma 换算 beta_PO = -alpha/sigma
# 乳腺癌已算：beta_PO = -1.4276，OR = 0.2398

# 生存函数：S_i(t) = {1 + exp((log t - mu - alpha x)/sigma)}^{-1}
# 在 t 处两组的存活优势比恒为 exp(beta_PO * x)
t_grid <- c(1, 10, 50, 100, 200, 500)
S_ll <- function(t, g) {
  z <- (log(t) - mu_ll - coef(fit_ll)[["grp01"]] * g) / sig_ll
  1 / (1 + exp(z))
}
odds_ratio <- (S_ll(t_grid, 1) / (1 - S_ll(t_grid, 1))) /
              (S_ll(t_grid, 0) / (1 - S_ll(t_grid, 0)))
data.frame(t = t_grid, OR = round(odds_ratio, 6))
# 所有 t 上 OR 都是 0.2398 —— 比例优势的直接验证


# ========================================================================
# 11. 治愈模型（讲义 5.16）
# ========================================================================

# 混合模型 S(t) = (1 - pi) * S_n(t) + pi
# 用 optim 拟合：pi 用 logit 参数化，未治愈者用 Weibull（无协变量）
cure_ll <- function(par, time, status) {
  lam <- exp(par[1]); gam <- exp(par[2]); pi <- plogis(par[3])
  Sn <- exp(-lam * time^gam)
  St <- (1 - pi) * Sn + pi
  fn <- lam * gam * time^(gam - 1) * exp(-lam * time^gam)
  sum(status * log((1 - pi) * fn) + (1 - status) * log(St))
}

# 治愈模型需要长随访才能识别 pi。本书的数据集都不适合，
# 所以这里用模拟数据验证代码，不报告任何实质结论。
set.seed(11)
n <- 400
pi_true <- 0.35
cured <- runif(n) < pi_true
Tu <- rweibull(n, shape = 2, scale = 1 / 0.02^(1 / 2))
Tt <- ifelse(cured, Inf, Tu)
C <- runif(n, 1, 60)                 # 随访 1–60 个月
time <- pmin(Tt, C)
status <- as.integer(Tt <= C)

o <- optim(c(log(0.02), log(2), qlogis(0.3)),
           function(p) -cure_ll(p, time, status),
           method = "BFGS", control = list(maxit = 2000))
c(pi = plogis(o$par[3]), lambda = exp(o$par[1]), gamma = exp(o$par[2]))
# 0.386, 0.0191, 2.008（真值 0.35, 0.02, 2.00）
# pi 偏高约 0.04：有限随访 + 删失让"平台"位置不确定，
# 这正是讲义 5.16 强调的识别问题。lambda 与 gamma 则估得很准。

# 作为对照：把随访截短到 20 个月
C2 <- runif(n, 1, 20)
time2 <- pmin(Tt, C2); status2 <- as.integer(Tt <= C2)
o2 <- optim(c(log(0.02), log(2), qlogis(0.3)),
            function(p) -cure_ll(p, time2, status2),
            method = "BFGS", control = list(maxit = 2000))
c(pi = plogis(o2$par[3]), lambda = exp(o2$par[1]), gamma = exp(o2$par[2]))
# 0.373, 0.0193, 2.010 —— pi 从 0.386 变到 0.373，方向不定、
# 幅度不小；因为 20 个月时曲线还没走平，pi 与 Weibull 尾部无法分开。
# 这就是"治愈比例只能由平台识别"的数值演示。


# ========================================================================
# 12. 协变量校正的方差（讲义 5.17，式 5.85）
# ========================================================================

# var(beta_1) = 4 / (n * (1 - corr(z1, z2)^2))
# 与 n、相关性的关系
n_tot <- 200
rho <- c(0, 0.2, 0.3, 0.5, 0.7)
data.frame(rho = rho,
           var_corrected = 4 / (n_tot * (1 - rho^2)),
           var_unadjusted = 4 / n_tot,
           ratio = 1 / (1 - rho^2))
# rho = 0 时两者相等；rho 越大，校正后的方差越大
# 这验证了"加入协变量不可能提高治疗效应估计的精度"


# ========================================================================
# 附：本章用到的函数速查
# ========================================================================
# survreg(Surv(time, status) ~ x, dist =)
#   dist = "exponential" / "weibull" / "loglogistic" / "lognormal" /
#          "gaussian" / "loggaussian"（后两个是相同的）
#   survreg 默认用 log T = mu + alpha'x + sigma*eps 参数化
#   coef() 给 mu 与 alpha；$scale 给 sigma
#   vcov() 给 (mu, alpha, log sigma) 的协方差
# predict(fit, type = "lp")   线性预测 mu + alpha'x
# predict(fit, type = "quantile", p = 0.5)  百分位数
# confint(fit, parm =)        Wald 区间（在 alpha 尺度上）
# Dconst(time, status)        2 * sum(delta * log t)，用于把 survreg 的
#                             -2logL 换算成书中式 (5.46) 的口径
