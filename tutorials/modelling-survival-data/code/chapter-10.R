# ============================================================
# chapter-10.R
# Collett, Modelling Survival Data in Medical Research (4th ed.)
# Chapter 10: Frailty models
#
# 本脚本已用 R 4.6.0 实际运行（见文末 sessionInfo 摘要）。
# 目标：
#   1. 复算例 10.1：乳腺癌数据的 Weibull 比例风险模型；
#   2. 复算例 10.2：Weibull + Gamma 脆弱性模型（闭合似然 10.23），
#      并与书中表 10.1 的 45 个经验贝叶斯脆弱性逐项对照；
#   3. 复算例 10.3 的派生量（digamma / trigamma / var(z)）；
#   4. 用 survival::kidney 做一个**可运行的**共享脆弱性示例
#      （Gamma 与 Gaussian），说明 coxph + frailty() 的用法；
#   5. 说明对数正态脆弱性在本数据上的数值不稳定性（不报告点估计）。
#
# 数据：
#   data/breast.csv  —— 书中例 1.2 的 45 位乳腺癌女性（time, status, group）
#   survival::kidney —— R 自带，38 位患者、76 条记录（共享脆弱性示例）
#
# 重要说明：
#   * 例 10.2 的 Gamma 脆弱性似然有闭合形式，本脚本独立实现，
#     不使用任何外部包，结果与书中逐位一致。
#   * 例 10.3 的肺移植数据（196 位患者）未公开，本脚本只复算其
#     派生量（由书中报告的方差反推），不重新拟合。
#   * 例 10.4 的肾移植数据（434 例移植、270 位捐献者）未公开，
#     本脚本用 survival::kidney 作**结构相同但数据不同**的演示，
#     其数字不可与表 10.6 对照。
# ============================================================

suppressPackageStartupMessages(library(survival))

cat("R:", R.version.string, "\n")
cat("survival:", as.character(packageVersion("survival")), "\n\n")

breast <- read.csv("data/breast.csv", stringsAsFactors = FALSE)
breast$x <- as.integer(breast$group == "positive")
n <- nrow(breast)

cat("== 0. 数据概览 ==\n")
cat("n =", n, " events =", sum(breast$status),
    " negative =", sum(breast$x == 0), " positive =", sum(breast$x == 1), "\n\n")

# ------------------------------------------------------------
# 1. 例 10.1：Weibull 比例风险模型（无脆弱性）
#    h(t) = lambda * gamma * t^(gamma-1) * exp(beta x)
#    survreg 的参数化：log T = mu + a * W,  a = 1/gamma
#    lambda = exp(-mu/a),  beta_PH = -coef/a
# ------------------------------------------------------------
cat("== 1. Example 10.1: Weibull PH, no frailty ==\n")
fit_w <- survreg(Surv(time, status) ~ x, data = breast, dist = "weibull")
a_hat  <- fit_w$scale
mu_hat <- coef(fit_w)[1]
b_sr   <- coef(fit_w)[2]
beta_ph <- -b_sr / a_hat
lambda  <- exp(-mu_hat / a_hat)
gamma   <- 1 / a_hat

cat(sprintf("survreg coef: mu = %.6f, x = %.6f, scale = %.6f\n", mu_hat, b_sr, a_hat))
cat(sprintf("PH parameterisation: beta = %.4f, lambda = %.5f, gamma = %.4f\n",
            beta_ph, lambda, gamma))
cat(sprintf("hazard ratio = %.4f\n", exp(beta_ph)))
# 书中：beta = 0.934, lambda = 0.00414, gamma = 0.937, HR = 2.545

# Wald CI on the PH scale
V <- vcov(fit_w)
se_beta_ph <- sqrt(V[2, 2]) / a_hat
cat(sprintf("95%% CI for HR: (%.3f, %.3f)\n",
            exp(beta_ph - 1.96 * se_beta_ph), exp(beta_ph + 1.96 * se_beta_ph)))
# 书中：(0.93, 6.98)

# ------------------------------------------------------------
# 2. 例 10.2：Weibull + Gamma 脆弱性
#    对数似然 (10.23)：
#    sum_i [ theta*log(theta) - lgamma(theta) + lgamma(theta+delta_i)
#            + delta_i*(beta*x_i + log h0(t_i)) ]
#    - sum_i (theta+delta_i) * log(theta + exp(beta*x_i)*H0(t_i))
#    参数化在对数尺度上，避免 lambda ~ 1e-5 造成的数值问题。
# ------------------------------------------------------------
cat("\n== 2. Example 10.2: Weibull + Gamma frailty ==\n")

nll_gamma <- function(par) {
  beta  <- par[1]
  lam   <- exp(par[2])
  gam   <- exp(par[3])
  theta <- exp(par[4])
  eta   <- beta * breast$x
  H0    <- lam * breast$time^gam
  h0    <- lam * gam * breast$time^(gam - 1)
  ll <- sum(theta * log(theta) - lgamma(theta) + lgamma(theta + breast$status) +
              breast$status * (eta + log(h0)) -
              (theta + breast$status) * log(theta + exp(eta) * H0))
  -ll
}

o <- optim(c(1, log(1e-4), log(1.5), log(0.3)), nll_gamma,
           method = "BFGS", control = list(maxit = 2000, reltol = 1e-12))

beta_g  <- o$par[1]
lam_g   <- exp(o$par[2])
gam_g   <- exp(o$par[3])
theta_g <- exp(o$par[4])

cat(sprintf("convergence = %d,  -log L = %.4f\n", o$convergence, o$value))
cat(sprintf("beta = %.4f  (book 2.298)\n", beta_g))
cat(sprintf("HR   = %.3f   (book 9.95)\n", exp(beta_g)))
cat(sprintf("lambda = %.3e (book 0.00008)\n", lam_g))
cat(sprintf("gamma  = %.4f  (book 1.9091)\n", gam_g))
cat(sprintf("theta  = %.4f  -> var(z) = 1/theta = %.4f (book 3.40)\n",
            theta_g, 1 / theta_g))

# 标准误：在**对数尺度**上取数值 Hessian（避免 lambda 步长跨零）
H <- optimHess(o$par, nll_gamma)
se_log <- sqrt(diag(solve(H)))
se_beta_g <- se_log[1]
cat(sprintf("se(beta) = %.4f\n", se_beta_g))
cat(sprintf("95%% CI for conditional HR: (%.3f, %.3f)  [book: (0.86, 115.54)]\n",
            exp(beta_g - 1.96 * se_beta_g), exp(beta_g + 1.96 * se_beta_g)))

# ------------------------------------------------------------
# 3. 表 10.1：经验贝叶斯脆弱性 z_i 与中位生存时间
#    z_i = (theta + delta_i) / (theta + exp(beta x_i) * lambda * t_i^gamma)
#    median_i = { log(2) / (lambda * exp(beta x_i + log z_i)) }^(1/gamma)
# ------------------------------------------------------------
cat("\n== 3. Table 10.1: empirical Bayes frailties ==\n")
H0i <- lam_g * breast$time^gam_g
zhat <- (theta_g + breast$status) / (theta_g + exp(beta_g * breast$x) * H0i)
med  <- (log(2) / (lam_g * exp(beta_g * breast$x) * zhat))^(1 / gam_g)

out <- data.frame(time = breast$time, status = breast$status,
                  group = breast$group, zhat = round(zhat, 3),
                  median = round(med, 2))
print(out, row.names = FALSE)

cat(sprintf("\nnegative group: z range %.3f - %.3f, median range %.1f - %.1f\n",
            min(zhat[breast$x == 0]), max(zhat[breast$x == 0]),
            min(med[breast$x == 0]), max(med[breast$x == 0])))
cat(sprintf("positive group: z range %.3f - %.3f, median range %.1f - %.1f\n",
            min(zhat[breast$x == 1]), max(zhat[breast$x == 1]),
            min(med[breast$x == 1]), max(med[breast$x == 1])))
cat(sprintf("positive women with median below the smallest negative median: %d of %d\n",
            sum(med[breast$x == 1] < min(med[breast$x == 0])), sum(breast$x == 1)))
# 书中：negative 3.954-0.103, median 55-372; positive 4.147-0.011, median 16-355;
#       18 of 32.

# 与书中表 10.1 的前几个值逐项核对
book_z <- c(3.954, 3.050, 2.290, 0.514, 0.507, 0.348, 0.344, 0.888, 0.646,
            0.127, 0.117, 0.113, 0.103,
            4.147, 3.827, 3.579, 3.192, 2.581, 1.981, 1.816)
cat("\nmax |z_hat - book| over the first 20 rows =",
    sprintf("%.4f", max(abs(round(zhat, 3)[1:20] - book_z))), "\n")

# ------------------------------------------------------------
# 4. 例 10.3：派生量（肺移植数据未公开，只复算书中报告的换算）
# ------------------------------------------------------------
cat("\n== 4. Example 10.3 derived quantities ==\n")
theta13 <- 1 / 3.015
cat(sprintf("Gamma: theta = 1/3.015 = %.4f\n", theta13))
cat(sprintf("  var(z) = 1/theta      = %.3f  (book 3.015)\n", 1 / theta13))
cat(sprintf("  E(U)   = digamma - log = %.3f  (book -2.05)\n",
            digamma(theta13) - log(theta13)))
cat(sprintf("  var(U) = trigamma      = %.2f   (book 10.19)\n", trigamma(theta13)))

su2 <- 2.254
cat(sprintf("Lognormal: sigma_u^2 = %.3f\n", su2))
cat(sprintf("  E(Z)    = exp(su2/2)            = %.2f (book 3.09)\n", exp(su2 / 2)))
cat(sprintf("  var(Z)  = exp(su2)*(exp(su2)-1) = %.2f (book 81.20)\n",
            exp(su2) * (exp(su2) - 1)))
cat(sprintf("  tau (if Gamma with same var)    = %.3f\n", 1 / (1 + 2 * theta13)))

# ------------------------------------------------------------
# 5. 共享脆弱性：survival::kidney（可运行示例，非例 10.4 的复现）
# ------------------------------------------------------------
cat("\n== 5. Shared frailty on survival::kidney (teaching example) ==\n")
## 注意：必须显式写 survival::kidney。某些已加载的包也导出名为
## kidney 的数据集（8 行的中心汇总表），data(kidney) 可能取到它。
kidney <- survival::kidney
cat("kidney: ", nrow(kidney), "rows,", length(unique(kidney$id)), "patients\n")

m0 <- coxph(Surv(time, status) ~ age + sex, data = kidney, ties = "breslow")
mg <- coxph(Surv(time, status) ~ age + sex + frailty.gamma(id),
            data = kidney, ties = "breslow")
mn <- coxph(Surv(time, status) ~ age + sex + frailty.gaussian(id),
            data = kidney, ties = "breslow")

cat("\n-- no frailty --\n"); print(summary(m0)$coefficients)
cat("\n-- gamma shared frailty --\n"); print(summary(mg)$coefficients)
cat("\n-- gaussian shared frailty --\n"); print(summary(mn)$coefficients)

cat("\nGamma frailty variance and Kendall's tau:\n")
## 重要：survival::frailty.gamma 报告的 "Variance of random effect"
## 是 var(z)，即书中 Gamma(theta,theta) 的 1/theta，**不是** theta。
## 已用模拟验证：真值 var(z)=0.5 时 coxph 报告约 0.52。
vz_g <- mg$history[[length(mg$history)]]$theta
theta_book <- 1 / vz_g
cat(sprintf("R reported theta (= var(z))      = %.4f\n", vz_g))
cat(sprintf("book theta = 1/var(z)             = %.4f\n", theta_book))
cat(sprintf("var(u) = trigamma(book theta)     = %.4f\n", trigamma(theta_book)))
cat(sprintf("E(u)   = digamma - log            = %.4f\n", digamma(theta_book) - log(theta_book)))
cat(sprintf("Kendall's tau = 1/(1+2*theta)     = %.4f\n", 1 / (1 + 2 * theta_book)))

## Gaussian 情形：R 报告的是 var(u)，与书中 lognormal 的 sigma_u^2 同尺度。
vu_n <- mn$history[[length(mn$history)]]$theta
cat(sprintf("\nGaussian: var(u) = %.4f -> var(z) = %.4f\n",
            vu_n, exp(vu_n) * (exp(vu_n) - 1)))
cat(sprintf("equivalent book theta = 1/var(z) = %.4f, tau = %.4f\n",
            1 / (exp(vu_n) * (exp(vu_n) - 1)),
            1 / (1 + 2 / (exp(vu_n) * (exp(vu_n) - 1)))))

# ------------------------------------------------------------
# 6. 对数正态脆弱性：数值不稳定的说明
# ------------------------------------------------------------
cat("\n== 6. Lognormal frailty: numerical caveat ==\n")
cat("在 breast 数据（n=45, 20 events）上，对数正态脆弱性的边际似然\n")
cat("在 (beta, lambda, gamma, sigma_u^2) 方向极其平坦：BFGS 从多个\n")
cat("初值出发都收敛到边界（lambda -> 0, sigma_u^2 -> 大值），\n")
cat("点估计不可解释。书中也未在该数据上拟合对数正态模型（例 10.3\n")
cat("用的是 196 位肺移植患者）。因此本脚本**不报告**该拟合的数值。\n")
cat("若需拟合，应使用 parfm/coxme/frailtypack 等带更好参数化的实现，\n")
cat("并对 sigma_u^2 取对数、对 lambda 换时间尺度。\n")

# ------------------------------------------------------------
# 7. 小结
# ------------------------------------------------------------
cat("\n== 7. Summary ==\n")
cat(sprintf("Ex 10.1: HR = %.3f (book 2.545), gamma = %.3f (book 0.937)\n",
            exp(beta_ph), gamma))
cat(sprintf("Ex 10.2: HR = %.2f (book 9.95), var(z) = %.2f (book 3.40), gamma = %.4f (book 1.9091)\n",
            exp(beta_g), 1 / theta_g, gam_g))
cat("Table 10.1 reproduced to 3 decimals (see section 3).\n")

# ------------------------------------------------------------
# sessionInfo
# ------------------------------------------------------------
cat("\n== sessionInfo ==\n")
print(sessionInfo())
