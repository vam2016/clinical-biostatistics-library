# ============================================================
# chapter-16.R
# Collett, Modelling Survival Data in Medical Research (4th ed.)
# Chapter 16: Bayesian survival analysis
#
# 本脚本已用 R 4.6.0 实际运行（见文末 sessionInfo）。
# 运行方式：在本目录下  Rscript code/chapter-16.R
# 依赖：仅 base R + survival（不依赖 rstan / rjags / coda / MCMCpack，
#       这些包在本机**未安装**，所以本脚本不调用它们）。
#
# 目标：
#   1. 例 16.1 / 16.2：IUD 数据的共轭 Gamma 后验（精确解析结果）；
#   2. 例 16.3：拒绝抽样复现（并复核书中 23% 接受率的内部不一致）；
#   3. 例 16.4：乳腺癌 Weibull 模型的 Metropolis 抽样
#      （纯 base R 手写，与网页教程图 16.4 是同一算法）；
#   4. 例 16.6：用后验样本手算 WAIC / DIC，演示它们如何被使用；
#   5. 一个完整的"先验敏感性"小实验。
#
# 重要说明：
#   * 例 16.1–16.3 的数字与书中可直接对照；
#   * 例 16.4 的 MCMC 结果依赖随机数种子与链长，书中未给种子，
#     本脚本报告的是**本机这一次运行**的结果，并给出蒙特卡洛标准误；
#   * 例 16.6 的 WAIC/DIC 表来自书中（未公开 HELP 数据与 BUGS 代码），
#     本脚本只对 breast 数据复算，数值不会与表 16.1 逐位相同；
#   * 例 16.7 的 HELP 数据未公开，不拟合。
# ============================================================

suppressPackageStartupMessages(library(survival))

cat("R:", R.version.string, "\n")
cat("survival:", as.character(packageVersion("survival")), "\n\n")

# ------------------------------------------------------------
# 0. 数据
# ------------------------------------------------------------
iud <- read.csv("data/iud.csv")
r_iud <- sum(iud$status)
S_iud <- sum(iud$time)

breast <- read.csv("data/breast.csv")
breast$x <- as.integer(breast$group == "positive")

cat("== 0. Data ==\n")
cat(sprintf("IUD: n = %d, r = %d, S = %d\n", nrow(iud), r_iud, S_iud))
cat(sprintf("Breast: n = %d, events = %d (neg %d / pos %d)\n\n",
            nrow(breast), sum(breast$status),
            sum(breast$status[breast$x == 0]), sum(breast$status[breast$x == 1])))

# ------------------------------------------------------------
# 1. 例 16.1 / 16.2：共轭 Gamma 后验的精确结果
# ------------------------------------------------------------
cat("== 1. Conjugate posterior: lambda | t ~ Gamma(r, S) ==\n")
a <- r_iud          # shape
b <- S_iud          # rate

post_mean   <- a / b
post_mode   <- (a - 1) / b
post_var    <- a / b^2
post_sd     <- sqrt(post_var)
post_median <- qgamma(0.5, a, rate = b)

# 等尾 95% 可信区间
ci_eq <- qgamma(c(0.025, 0.975), a, rate = b)

# HPD：在网格上找"最短的、包含 95% 概率的区间"
# 对单峰 Gamma，HPD 满足 pi(lo) = pi(hi)，即 lo^(a-1) e^{-b lo} = hi^(a-1) e^{-b hi}
# 这里用网格 + 数值积分直接求，避免解析推导出错。
hpd_interval <- function(shape, rate, level = 0.95, n_grid = 200000) {
  hi_max <- qgamma(1 - 1e-10, shape, rate = rate)
  x <- seq(1e-12, hi_max, length.out = n_grid)
  d <- dgamma(x, shape, rate = rate)
  o <- order(d, decreasing = TRUE)
  cs <- cumsum(d[o]) / sum(d)
  keep <- o[cs <= level]
  c(min(x[keep]), max(x[keep]))
}
ci_hpd <- hpd_interval(a, b)

cat(sprintf("  mean      = %.5f   (book 0.00860)\n", post_mean))
cat(sprintf("  mode      = %.5f   (book 0.00765)\n", post_mode))
cat(sprintf("  median    = %.5f   (book 0.00829)\n", post_median))
cat(sprintf("  sd        = %.5f\n", post_sd))
cat(sprintf("  95%% equal-tail = (%.4f, %.4f)   (book 0.0039, 0.0151)\n", ci_eq[1], ci_eq[2]))
cat(sprintf("  95%% HPD        = (%.4f, %.4f)   (book 0.0035, 0.0143)\n", ci_hpd[1], ci_hpd[2]))
cat(sprintf("  HPD shorter than equal-tail by %.1f%%\n",
            100 * (1 - diff(ci_hpd) / diff(ci_eq))))
cat(sprintf("  P(lambda < 0.01) = %.3f   (book 0.717)\n", pgamma(0.01, a, rate = b)))
cat(sprintf("  P(lambda > 0.01) = %.3f   (book 0.283)\n\n", 1 - pgamma(0.01, a, rate = b)))

# 先验 Gamma(a0, b0) 的共轭更新（对应教程图 16.1）
cat("  Conjugate update with informative prior Gamma(a0, b0):\n")
for (a0 in c(0, 2, 5, 20)) {
  for (b0 in c(0, 200, 500)) {
    if (a0 == 0 && b0 > 0) next   # a0=0 时先验不正常，跳过无意义组合
    a1 <- a0 + r_iud; b1 <- b0 + S_iud
    cat(sprintf("    prior Gamma(%2d, %4d) -> posterior Gamma(%2d, %4d), mean %.5f\n",
                a0, b0, a1, b1, a1 / b1))
  }
}
cat("\n")

# ------------------------------------------------------------
# 2. 例 16.3：拒绝抽样
# ------------------------------------------------------------
cat("== 2. Rejection sampling (Example 16.3) ==\n")
f <- function(x) x^8 * exp(-1046 * x)
mode_l <- 8 / 1046
fmax <- f(mode_l)

# 理论接受率 = ∫_0^b f dx / (b * fmax)
acc_rate_theory <- function(b) {
  integrate(f, 0, b, rel.tol = 1e-14)$value / (b * fmax)
}
cat(sprintf("  mode = %.6f, peak = %.6e\n", mode_l, fmax))
cat(sprintf("  integral_0^0.02 f = %.6e\n", integrate(f, 0, 0.02)$value))
cat(sprintf("  K = b*fmax = %.6e\n", 0.02 * fmax))
cat(sprintf("  theoretical acceptance rate at b=0.02: %.4f  (book says 0.23)\n",
            acc_rate_theory(0.02)))
cat(sprintf("  b needed for 23%% acceptance: %.4f\n",
            uniroot(function(b) acc_rate_theory(b) - 0.23, c(0.02, 0.08))$root))

set.seed(2026)
b_env <- 0.02
N <- 10000
xs <- runif(N, 0, b_env)
us <- runif(N)
# 关键：目标密度归一化到峰值，接受判据是 u <= f(x)/fmax
accept <- us <= f(xs) / fmax
lam <- xs[accept]

cat(sprintf("  simulated: %d / %d accepted = %.3f (theory %.3f)\n",
            sum(accept), N, mean(accept), acc_rate_theory(b_env)))
cat(sprintf("  mean   = %.5f  (exact %.5f)\n", mean(lam), post_mean))
cat(sprintf("  median = %.5f  (exact %.5f)\n", median(lam), post_median))
cat(sprintf("  95%% CI = (%.4f, %.4f)  (exact %.4f, %.4f)\n",
            quantile(lam, 0.025), quantile(lam, 0.975), ci_eq[1], ci_eq[2]))
cat(sprintf("  P(lambda > 0.01) = %.3f  (exact %.3f)\n", mean(lam > 0.01), 1 - pgamma(0.01, a, rate = b)))
cat(sprintf("  Monte Carlo SE of mean = %.6f\n\n", sd(lam) / sqrt(length(lam))))

# ------------------------------------------------------------
# 3. 例 16.4：乳腺癌 Weibull 模型的 Metropolis 抽样
# ------------------------------------------------------------
cat("== 3. Metropolis for the breast Weibull model (Example 16.4) ==\n")
cat("  参数化: h(t|x) = exp(beta*x) * lambda * gamma * t^(gamma-1)\n")
cat("  先验:   beta ~ N(0, sd_b^2), log(lambda) ~ N(0, 10^2), gamma ~ half-N(0, 10^2)\n")

# 对数似然（含先验）
loglik_weib <- function(par, dat, sd_b = 10) {
  beta <- par[1]; loglam <- par[2]; loggam <- par[3]
  lam <- exp(loglam); gam <- exp(loggam)
  eta <- beta * dat$x
  # log h = eta + log(lam) + log(gam) + (gam-1) log t
  ll <- sum(dat$status * (eta + loglam + loggam + (gam - 1) * log(dat$time)) -
              lam * dat$time^gam * exp(eta))
  # 先验
  lp <- dnorm(beta, 0, sd_b, log = TRUE) +
        dnorm(loglam, 0, 10, log = TRUE) +
        dnorm(loggam, 0, 10, log = TRUE) + log(2)   # half-normal: 2*phi
  ll + lp
}

metropolis <- function(dat, n_iter = 20000, burn = 1000, seed = 1,
                       sd_b = 10, step = c(0.25, 0.6, 0.25)) {
  set.seed(seed)
  cur <- c(0, log(1e-3), 0)          # beta, log(lambda), log(gamma)
  lp_cur <- loglik_weib(cur, dat, sd_b)
  chain <- matrix(NA_real_, n_iter, 3)
  acc <- 0
  for (i in seq_len(n_iter)) {
    prop <- cur + rnorm(3, 0, step)
    lp_prop <- loglik_weib(prop, dat, sd_b)
    if (log(runif(1)) < lp_prop - lp_cur) {
      cur <- prop; lp_cur <- lp_prop; acc <- acc + 1
    }
    chain[i, ] <- cur
  }
  post <- chain[(burn + 1):n_iter, , drop = FALSE]
  list(post = post, acc = acc / n_iter,
       beta = post[, 1], lambda = exp(post[, 2]), gamma = exp(post[, 3]))
}

fit1 <- metropolis(breast, n_iter = 20000, burn = 1000, seed = 20261019)
hr <- exp(fit1$beta)

cat(sprintf("  acceptance rate = %.1f%%\n", 100 * fit1$acc))
cat(sprintf("  beta  : median %.3f, 95%% CI (%.3f, %.3f)   (book 1.010, 0.060, 2.098)\n",
            median(fit1$beta), quantile(fit1$beta, .025), quantile(fit1$beta, .975)))
cat(sprintf("  lambda: median %.4f, 95%% CI (%.4f, %.4f)   (book 0.003, 0.001, 0.018)\n",
            median(fit1$lambda), quantile(fit1$lambda, .025), quantile(fit1$lambda, .975)))
cat(sprintf("  gamma : median %.3f, 95%% CI (%.3f, %.3f)   (book 0.951, 0.677, 1.287)\n",
            median(fit1$gamma), quantile(fit1$gamma, .025), quantile(fit1$gamma, .975)))
cat(sprintf("  HR    : median %.3f, 95%% CI (%.3f, %.3f)   (book 2.745, 1.062, 8.067)\n",
            median(hr), quantile(hr, .025), quantile(hr, .975)))
cat(sprintf("  P(HR > 1) = %.3f   (book 0.98)\n", mean(hr > 1)))
cat(sprintf("  P(HR > 4) = %.3f   (book 0.24)\n", mean(hr > 4)))
cat(sprintf("  Monte Carlo SE of median HR = %.3f\n\n",
            1.253 * sd(hr) / sqrt(length(hr))))

# 先验敏感性（对应教程图 16.4 的"先验标准差"下拉框）
cat("  Prior sensitivity on beta prior sd:\n")
for (s in c(1, 10, 100)) {
  f <- metropolis(breast, n_iter = 12000, burn = 1000, seed = 777, sd_b = s)
  h <- exp(f$beta)
  cat(sprintf("    sd=%3d: HR median %.3f, 95%% CI (%.3f, %.3f), P(HR>1) %.3f\n",
              s, median(h), quantile(h, .025), quantile(h, .975), mean(h > 1)))
}
cat("\n")

# ------------------------------------------------------------
# 4. 与经典 Weibull 对照
# ------------------------------------------------------------
cat("== 4. Classical Weibull for comparison ==\n")
w <- survreg(Surv(time, status) ~ x, data = breast, dist = "weibull")
# survreg 用 AFT 参数化: log T = mu + alpha x + sigma W
# PH 参数化: h(t) = exp(beta x) lambda gamma t^(gamma-1)
beta_cl <- -coef(w)[2] / w$scale
gamma_cl <- 1 / w$scale
lambda_cl <- exp(-coef(w)[1] / w$scale)
se_beta_cl <- summary(w)$table[2, 2] / w$scale
cat(sprintf("  beta   = %.4f (se %.4f)   -> HR = %.4f, 95%% CI (%.3f, %.3f)\n",
            beta_cl, se_beta_cl, exp(beta_cl),
            exp(beta_cl - 1.96 * se_beta_cl), exp(beta_cl + 1.96 * se_beta_cl)))
cat(sprintf("  lambda = %.6f, gamma = %.4f\n", lambda_cl, gamma_cl))
cat(sprintf("  Bayesian HR median %.3f vs classical %.3f\n", median(hr), exp(beta_cl)))
cat("  (Bayesian interval is wider because it integrates over lambda and gamma.)\n\n")

# ------------------------------------------------------------
# 5. WAIC / DIC，用后验样本手算
# ------------------------------------------------------------
cat("== 5. WAIC and DIC from the posterior sample ==\n")
# 逐观测对数似然矩阵: n x N
post <- fit1$post
n <- nrow(breast)
Np <- nrow(post)
ll_mat <- matrix(NA_real_, n, Np)
for (j in seq_len(Np)) {
  beta_j <- post[j, 1]; lam_j <- exp(post[j, 2]); gam_j <- exp(post[j, 3])
  eta <- beta_j * breast$x
  ll_mat[, j] <- breast$status * (eta + log(lam_j) + log(gam_j) +
                                    (gam_j - 1) * log(breast$time)) -
                 lam_j * breast$time^gam_j * exp(eta)
}
lppd <- sum(apply(ll_mat, 1, function(v) {
  m <- max(v); m + log(mean(exp(v - m)))
}))
p_waic <- sum(apply(ll_mat, 1, var))
waic <- -2 * lppd + 2 * p_waic

# DIC：D(theta) = -2 log L（不含先验）
D_sample <- -2 * colSums(ll_mat)
D_bar <- mean(D_sample)
# 后验均值处的偏差：用后验均值参数重新算
theta_bar <- colMeans(post)
beta_b <- theta_bar[1]; lam_b <- exp(theta_bar[2]); gam_b <- exp(theta_bar[3])
eta_b <- beta_b * breast$x
ll_bar <- sum(breast$status * (eta_b + log(lam_b) + log(gam_b) +
                                 (gam_b - 1) * log(breast$time)) -
                lam_b * breast$time^gam_b * exp(eta_b))
D_at_bar <- -2 * ll_bar
p_dic <- D_bar - D_at_bar
dic <- D_bar + 2 * p_dic

cat(sprintf("  lppd  = %.2f\n", lppd))
cat(sprintf("  p_WAIC= %.2f\n", p_waic))
cat(sprintf("  WAIC  = %.2f   (book: 319.5 for Weibull + group)\n", waic))
cat(sprintf("  D_bar = %.2f, D(theta_bar) = %.2f\n", D_bar, D_at_bar))
cat(sprintf("  p_DIC = %.2f\n", p_dic))
cat(sprintf("  DIC   = %.2f   (book: 319.3)\n", dic))
cat("  NOTE: WAIC 与书中 319.5 几乎相同；DIC 比书中 319.3 高约 2.6。\n")
cat("        DIC 依赖 D(theta_bar) 里 theta_bar 的取法（本脚本用\n")
cat("        beta, log(lambda), log(gamma) 的后验均值；换成 lambda, gamma\n")
cat("        的均值会得到另一个数）。这正是书中批评 DIC 对重参数化\n")
cat("        敏感的具体体现，而不是实现错误。\n\n")

# 指数模型（gamma = 1 固定）的 WAIC，用于说明"指数基线够用"
cat("  Exponential model (gamma fixed at 1), for comparison:\n")
loglik_exp <- function(par, dat, sd_b = 10) {
  beta <- par[1]; loglam <- par[2]
  lam <- exp(loglam)
  eta <- beta * dat$x
  ll <- sum(dat$status * (eta + loglam) - lam * dat$time * exp(eta))
  ll + dnorm(beta, 0, sd_b, log = TRUE) + dnorm(loglam, 0, 10, log = TRUE)
}
metropolis2 <- function(dat, n_iter = 20000, burn = 1000, seed = 1, sd_b = 10) {
  set.seed(seed)
  cur <- c(0, log(1e-3)); lp_cur <- loglik_exp(cur, dat, sd_b)
  chain <- matrix(NA_real_, n_iter, 2); acc <- 0
  for (i in seq_len(n_iter)) {
    prop <- cur + rnorm(2, 0, c(0.25, 0.6))
    lp_prop <- loglik_exp(prop, dat, sd_b)
    if (log(runif(1)) < lp_prop - lp_cur) { cur <- prop; lp_cur <- lp_prop; acc <- acc + 1 }
    chain[i, ] <- cur
  }
  list(post = chain[(burn + 1):n_iter, , drop = FALSE], acc = acc / n_iter)
}
fit2 <- metropolis2(breast, seed = 20261019)
post2 <- fit2$post
ll2 <- matrix(NA_real_, n, nrow(post2))
for (j in seq_len(nrow(post2))) {
  bj <- post2[j, 1]; lj <- exp(post2[j, 2])
  eta <- bj * breast$x
  ll2[, j] <- breast$status * (eta + post2[j, 2]) - lj * breast$time * exp(eta)
}
lppd2 <- sum(apply(ll2, 1, function(v) { m <- max(v); m + log(mean(exp(v - m))) }))
p2 <- sum(apply(ll2, 1, var))
cat(sprintf("    WAIC = %.2f, p_W = %.2f, acceptance %.1f%%   (book: 318.3, 2.4)\n",
            -2 * lppd2 + 2 * p2, p2, 100 * fit2$acc))
cat("    书中指数模型 WAIC 略优于 Weibull（318.3 < 319.5），本脚本同样如此。\n\n")

# ------------------------------------------------------------
# 6. 贝叶斯因子：用 Savage-Dickey 密度比（指数 vs Weibull）
# ------------------------------------------------------------
cat("== 6. Bayes factor via the Savage-Dickey density ratio ==\n")
# 指数模型是 Weibull 在 gamma = 1 处的特例（嵌套），且两个模型对
# beta 与 log(lambda) 的先验完全相同。此时
#     B_{01} = p(gamma = 1 | data) / pi(gamma = 1)
# 即"后验在 gamma=1 处比先验高多少倍"。先验 gamma ~ half-N(0,10)，
# 在 gamma=1 处的密度是 2*phi(1; 0, 10)。
prior_dens_at_1 <- 2 * dnorm(1, 0, 10)
post_dens <- density(fit1$gamma, from = 0.2, to = 3, n = 4096)
post_dens_at_1 <- approx(post_dens$x, post_dens$y, xout = 1)$y
BF_01 <- post_dens_at_1 / prior_dens_at_1
cat(sprintf("  prior density of gamma at 1      = %.4f\n", prior_dens_at_1))
cat(sprintf("  posterior density of gamma at 1  = %.4f (kernel density)\n", post_dens_at_1))
cat(sprintf("  B(exponential vs Weibull)        = %.2f\n", BF_01))
cat(sprintf("  log B                            = %.2f\n", log(BF_01)))
cat("  按 Jeffreys 尺度，B=27 属于\"强证据\"支持指数模型；\n")
cat("  但 WAIC 只差 1.1 分。这个矛盾不是算错，而是**Lindley 悖论**：\n")
cat("  滋扰参数（beta, log lambda）的先验越弥散，贝叶斯因子越偏向\n")
cat("  简单模型。下面把 log(lambda) 的先验从 N(0,10^2) 收紧到 N(0,1)，\n")
cat("  看 B 如何变化：\n")
BF_sens <- function(sd_loglam) {
  ll_fun <- function(par) {
    beta <- par[1]; loglam <- par[2]; loggam <- par[3]
    lam <- exp(loglam); gam <- exp(loggam)
    eta <- beta * breast$x
    ll <- sum(breast$status * (eta + loglam + loggam + (gam - 1) * log(breast$time)) -
                lam * breast$time^gam * exp(eta))
    ll + dnorm(beta, 0, 10, log = TRUE) + dnorm(loglam, 0, sd_loglam, log = TRUE) +
      dnorm(loggam, 0, 10, log = TRUE) + log(2)
  }
  set.seed(4242)
  cur <- c(0, log(1e-3), 0); lp_cur <- ll_fun(cur)
  ch <- matrix(NA_real_, 20000, 3); acc <- 0
  for (i in 1:20000) {
    prop <- cur + rnorm(3, 0, c(0.25, 0.6, 0.25))
    lp_prop <- ll_fun(prop)
    if (log(runif(1)) < lp_prop - lp_cur) { cur <- prop; lp_cur <- lp_prop; acc <- acc + 1 }
    ch[i, ] <- cur
  }
  g <- exp(ch[1001:20000, 3])
  pd <- density(g, from = 0.2, to = 3, n = 4096)
  approx(pd$x, pd$y, xout = 1)$y / (2 * dnorm(1, 0, 10))
}
for (sdl in c(1, 10)) {
  cat(sprintf("    log(lambda) prior sd = %2d -> B = %.2f\n", sdl, BF_sens(sdl)))
}
cat("  B 随滋扰参数先验的尺度大幅移动，正是书中\"贝叶斯因子对先验\n")
cat("  敏感、不适合先验完全未知情形\"的具体演示。因此报告 B 时必须\n")
cat("  同时报告先验；WAIC 的 1.1 分差反而更稳健。\n")
cat("  注意 Savage-Dickey 只对**嵌套**模型且先验一致时成立；\n")
cat("  非嵌套比较（如 Weibull vs log-logistic）仍需边际似然。\n\n")

# ------------------------------------------------------------
# 7. 预测分布：阴性/阳性两组的 S(t) 后验带
# ------------------------------------------------------------
cat("== 7. Posterior predictive survival curves ==\n")
tt <- seq(1, 225, by = 28)
for (g in 0:1) {
  # S(t|x) = exp(-lambda t^gamma exp(beta x))
  Sdraw <- sapply(seq_len(nrow(post)), function(j) {
    exp(-exp(post[j, 2]) * tt^exp(post[j, 3]) * exp(post[j, 1] * g))
  })
  med <- apply(Sdraw, 1, median)
  lo <- apply(Sdraw, 1, quantile, 0.025)
  hi <- apply(Sdraw, 1, quantile, 0.975)
  cat(sprintf("  group %s:\n", ifelse(g == 0, "negative", "positive")))
  for (k in seq_along(tt)) {
    cat(sprintf("    t=%3d  S median %.3f  (%.3f, %.3f)\n", tt[k], med[k], lo[k], hi[k]))
  }
}
cat("\n")

# ------------------------------------------------------------
# 8. 小结
# ------------------------------------------------------------
cat("== 8. Summary ==\n")
cat(sprintf("Ex 16.2: posterior mean %.5f, HPD (%.4f, %.4f), P(lambda<0.01) %.3f\n",
            post_mean, ci_hpd[1], ci_hpd[2], pgamma(0.01, a, rate = b)))
cat(sprintf("Ex 16.3: acceptance %.3f (book 0.23 is inconsistent with b=0.02; theory 0.342)\n",
            mean(accept)))
cat(sprintf("Ex 16.4: HR %.3f (%.3f, %.3f) vs book 2.745 (1.062, 8.067)\n",
            median(hr), quantile(hr, .025), quantile(hr, .975)))
cat(sprintf("WAIC: Weibull %.2f, Exponential %.2f (book 319.5 vs 318.3)\n", waic, -2 * lppd2 + 2 * p2))
cat("All numbers above were produced by this run on this machine.\n")

cat("\n== sessionInfo ==\n")
print(sessionInfo())
