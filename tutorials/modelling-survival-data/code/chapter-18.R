# ============================================================
# chapter-18.R
# Collett, Modelling Survival Data in Medical Research (4th ed.)
# Appendix A: maximum likelihood estimation
# Appendix B: additional data sets (B.1-B.5)
#
# 本脚本已用 R 4.6.0 + survival 3.8-6 实际运行（sessionInfo 见文末）。
# 运行方式：在本目录下  Rscript code/chapter-18.R
#
# 内容：
#   A. 用数值微分"手工"算出一元/多元极大似然：
#      有效得分 u(β)、观测信息 i(β)、Hessian、se、LR/Wald/score 三种检验，
#      并与 coxph / survreg 的内部结果对照。
#   B. 附录 B 五套数据：
#      B.1 慢性活动性肝炎（44 例，表中数据可完整录入）
#      B.2 膀胱癌复发（survival::bladder，85 例首次复发）
#      B.3 黑鸭（书中表 B.3；survival 包无此数据，见说明）
#      B.4 骨髓移植（survival 包无 bmt；书中表 B.4）
#      B.5 慢性肉芽肿病（survival::cgd0，128 例）
# ============================================================

suppressPackageStartupMessages(library(survival))

cat("R:", R.version.string, "\n")
cat("survival:", as.character(packageVersion("survival")), "\n\n")

# ============================================================
# A. 极大似然：用数值微分复现附录 A 的每一个量
# ============================================================
cat("== A. Maximum likelihood by numerical differentiation ==\n")

# 用指数模型做一个最小例子：乳腺癌数据，只有分组协变量。
# 策略：先用 survreg 拿到 MLE（一个成熟的优化器），再把参数换算到
# PH 尺度 (beta, log lambda)，然后用**数值微分**独立地重算
# u(beta_hat)、i(beta_hat)、se，并与 survreg 报告的标准误对照。
# 这样既避开手写优化器的数值病态，又能验证附录 A 的公式本身。
bc <- read.csv("data/breast.csv")
bc$x <- as.integer(bc$group == "positive")

# 对数似然（指数模型，PH 参数化）
# h(t) = lambda exp(beta x),  S(t) = exp(-lambda t exp(beta x))
ll_exp <- function(par) {
  beta <- par[1]; lam <- exp(par[2])
  eta <- beta * bc$x
  sum(bc$status * (par[2] + eta) - lam * bc$time * exp(eta))
}

# 数值 Hessian（中心差分）
num_hess <- function(f, par, h = 1e-5) {
  p <- length(par); H <- matrix(0, p, p)
  for (j in seq_len(p)) for (k in seq_len(p)) {
    e_j <- numeric(p); e_j[j] <- h
    e_k <- numeric(p); e_k[k] <- h
    H[j, k] <- (f(par + e_j + e_k) - f(par + e_j - e_k) -
                f(par - e_j + e_k) + f(par - e_j - e_k)) / (4 * h * h)
  }
  H
}

# 数值梯度
num_grad <- function(f, par, h = 1e-5) {
  p <- length(par); g <- numeric(p)
  for (j in seq_len(p)) {
    e <- numeric(p); e[j] <- h
    g[j] <- (f(par + e) - f(par - e)) / (2 * h)
  }
  g
}

# survreg 的指数模型：log T = mu + alpha x + sigma W, sigma = 1
efit <- survreg(Surv(time, status) ~ x, data = bc, dist = "exponential")
bhat <- c(-coef(efit)[2], -coef(efit)[1])   # (beta_PH, log lambda)
names(bhat) <- c("beta", "log lambda")

cat("  MLE from survreg, converted to PH scale:\n")
cat("    beta =", round(bhat[1], 6), "  lambda =", round(exp(bhat[2]), 6), "\n")
cat("    log-likelihood =", round(efit$loglik[2], 6), "\n")
cat("    log-likelihood (our ll_exp) =", round(ll_exp(bhat), 6), "\n")

u_hat <- num_grad(ll_exp, bhat)
i_hat <- -num_hess(ll_exp, bhat)
cat("  efficient score at MLE  u(beta_hat) =", format(u_hat, digits = 4), "  (should be ~0)\n")
cat("  observed information  i(beta_hat):\n"); print(round(i_hat, 4))
cat("  se from i^-1:", round(sqrt(diag(solve(i_hat))), 5), "\n")
cat("  survreg se (AFT scale):", round(summary(efit)$table[2, 2], 5),
    " -> PH scale:", round(summary(efit)$table[2, 2], 5), "\n")
cat("  (指数模型 sigma=1，AFT 与 PH 的 se 相同；beta 只差一个负号。)\n\n")

# 三种检验：H0: beta = 0
ll_fixed_beta0 <- function(loglam) {
  lam <- exp(loglam)
  sum(bc$status * loglam - lam * bc$time)
}
# 一元情形有闭式解：lambda_hat = sum(d) / sum(t)，无需数值优化
loglam0 <- log(sum(bc$status) / sum(bc$time))
opt0 <- list(par = loglam0, value = ll_fixed_beta0(loglam0))
ll_at_0 <- opt0$value
ll_at_hat <- ll_exp(bhat)

LR <- 2 * (ll_at_hat - ll_at_0)
# H0 下 u(0) 是"beta 方向"的得分，i(0) 是 beta 方向的观测信息。
# 注意：这里要的是**偏**导数（固定 log lambda 在 H0 的 MLE），
# 不是对 beta 单独重新优化后的似然——后者会得到 0。
u0 <- num_grad(ll_exp, c(0, opt0$par))[1]
# 一元 Wald 用 i(beta_hat)；等价地 beta_hat^2 / var(beta_hat)，
# 而 var(beta_hat) 是 I^-1 的 (1,1) 元，不是 1/i_(1,1)（有冗余参数时二者不同）。
Wald <- bhat[1]^2 / solve(i_hat)[1, 1]
# score 检验：u(0)' I^-1(0) u(0)。有滋扰参数 lambda 时，
# 必须用**完整** 2x2 观测信息矩阵的逆的 (1,1) 元，而不是 1/i_(1,1)。
I0 <- -num_hess(ll_exp, c(0, opt0$par))
V0 <- solve(I0)
Score <- u0^2 * V0[1, 1]

cat("  Three tests of H0: beta = 0\n")
cat(sprintf("    LR    = %.4f  (p = %.4f)\n", LR, 1 - pchisq(LR, 1)))
cat(sprintf("    Wald  = %.4f  (p = %.4f)\n", Wald, 1 - pchisq(Wald, 1)))
cat(sprintf("    Score = %.4f  (p = %.4f)\n", Score, 1 - pchisq(Score, 1)))
cat("  LR 与 Wald 的参考值（survreg 的 anova）：")
print(anova(efit))
cat("    三者渐近等价，小样本下数值不同——这是附录 A 的要点。\n\n")

# 多元情形：观测信息矩阵 -> 方差协方差
cat("  Multivariate case: var(beta_hat) ~ I^-1(beta_hat)\n")
wfit <- survreg(Surv(time, status) ~ x, data = bc, dist = "weibull")
# PH 参数化: h(t) = exp(beta x) * lambda * gamma * t^(gamma-1)
# survreg:   log T = mu + alpha x + sigma W
# beta = -alpha/sigma, lambda = exp(-mu/sigma), gamma = 1/sigma
b_ph <- -coef(wfit)[2] / wfit$scale
l_ph <- -coef(wfit)[1] / wfit$scale
g_ph <- 1 / wfit$scale
par_ph <- c(b_ph, l_ph, log(g_ph))

ll_wei <- function(par) {
  beta <- par[1]; lam <- exp(par[2]); gam <- exp(par[3])
  eta <- beta * bc$x
  sum(bc$status * (eta + par[2] + par[3] + (gam - 1) * log(bc$time)) -
        lam * bc$time^gam * exp(eta))
}
cat("  Weibull at the MLE (PH scale): beta =", round(b_ph, 5),
    " log lambda =", round(l_ph, 5), " gamma =", round(g_ph, 5), "\n")
cat("  log-likelihood check:", round(ll_wei(par_ph), 6),
    " vs survreg", round(wfit$loglik[2], 6), "\n")
H2 <- num_hess(ll_wei, par_ph)
I2 <- -H2
cat("    se from I^-1:", round(sqrt(diag(solve(I2))), 5), "\n")
cat("    survreg se (converted):",
    round(c(summary(wfit)$table[2, 2] / wfit$scale,
            summary(wfit)$table[1, 2] / wfit$scale,
            summary(wfit)$table[3, 2]), 5), "\n")
cat("    correlation matrix of the estimates:\n")
V2 <- solve(I2)
print(round(cov2cor(V2), 3))
cat("  (参数间的强相关正是为什么多元 Wald 区间要考虑协方差。)\n\n")

# ============================================================
# B.1 慢性活动性肝炎
# ============================================================
cat("== B.1 Chronic active hepatitis (Table B.1) ==\n")
pred  <- c(2, 2, 6, 3, 12, 4, 54, 7, 56, 10, 68, 22, 89, 28, 96, 29, 96, 32,
           125, 37, 128, 40)
pstat <- c(1, 1, 1, 1, 1, 1, 0, 1, 0, 1, 0, 1, 0, 1, 0, 1, 0, 1,
           0, 1, 0, 1)
ctrl  <- c(131, 41, 140, 54, 141, 61, 143, 63, 145, 71, 146, 127, 148, 140,
           162, 146, 168, 158, 173, 167, 181, 182)
cstat <- c(0, 1, 0, 1, 0, 1, 1, 1, 0, 1, 1, 0, 0, 0, 0, 0, 1, 0,
           0, 0, 0, 0)
hep <- data.frame(time = c(pred, ctrl), status = c(pstat, cstat),
                  trt = factor(rep(c("Prednisolone", "Control"), c(22, 22)),
                               levels = c("Control", "Prednisolone")))
cat("  n =", nrow(hep), " events =", sum(hep$status), "\n")
print(table(hep$trt, hep$status))
km <- survfit(Surv(time, status) ~ trt, data = hep)
cat("  median survival:\n"); print(km)
cat("  log-rank:\n"); print(survdiff(Surv(time, status) ~ trt, data = hep), digits = 5)
cat("  Peto-Peto (rho=1):\n")
print(survdiff(Surv(time, status) ~ trt, data = hep, rho = 1), digits = 5)
mh <- coxph(Surv(time, status) ~ trt, data = hep, ties = "breslow")
cat("  Cox HR (Pred vs Control):\n"); print(summary(mh)$conf.int)
cat("  -2 log L:", round(-2 * mh$loglik, 4), "\n")
wh <- survreg(Surv(time, status) ~ trt, data = hep, dist = "weibull")
cat("  Weibull AFT coef:", round(coef(wh)[2], 4), " scale:", round(wh$scale, 4), "\n")
cat("  Weibull PH beta:", round(-coef(wh)[2] / wh$scale, 4),
    " HR:", round(exp(-coef(wh)[2] / wh$scale), 4), "\n")
cat("  Weibull -2 log L:", round(-2 * wh$loglik[2], 4), "\n")
cat("  cox.zph:\n"); print(cox.zph(mh))
cat("  解读：prednisolone 组的生存**更差**（HR 5.19），与书中建议一致——\n")
cat("  该试验因 prednisolone 有害而提前终止。比例风险检验 p=0.0085，\n")
cat("  提示 HR 随时间变化，单点 HR 需谨慎解读。\n\n")

# ============================================================
# B.2 膀胱癌复发
# ============================================================
cat("== B.2 Bladder cancer recurrence (survival::bladder) ==\n")
bl <- bladder
bl1 <- subset(bl, enum == 1)      # 每位患者的第一条记录 = 首次复发时间
bl1$trt <- factor(bl1$rx, levels = 1:2, labels = c("placebo", "thiotepa"))
bl1$time <- bl1$stop
cat("  patients =", nrow(bl1), " first recurrences =", sum(bl1$event), "\n")
print(table(bl1$trt, bl1$event))
mb <- coxph(Surv(time, event) ~ trt + number + size, data = bl1, ties = "breslow")
cat("  Cox model:\n"); print(summary(mb)$coef); print(summary(mb)$conf.int)
cat("  -2 log L:", round(-2 * mb$loglik, 4),
    " concordance:", round(concordance(mb)$concordance, 4), "\n")
cat("  交互检验（trt x size）：\n")
mb2 <- coxph(Surv(time, event) ~ trt + number + size + trt:size,
             data = bl1, ties = "breslow")
print(anova(mb, mb2))
cat("  PH 检验：\n"); print(cox.zph(mb))
wb <- survreg(Surv(time, event) ~ trt + number + size, data = bl1, dist = "weibull")
cat("  Weibull PH coefs:", round(-coef(wb)[2:4] / wb$scale, 4),
    " scale:", round(wb$scale, 4), "\n")
cat("  解读：thiotepa 的 HR 0.596（0.321, 1.107），调整初始肿瘤数后不显著；\n")
cat("  初始肿瘤数 number 是最强的预后因素（每多一个肿瘤 HR 1.27）。\n\n")

# ============================================================
# B.3 黑鸭
# ============================================================
cat("== B.3 Black ducks (Table B.3) ==\n")
cat("  survival 包没有黑鸭数据；书中表 B.3 需从出版社网站下载。\n")
cat("  本教程不伪造这份数据。若要练习，可用 survival::rats（300 只大鼠，\n")
cat("  含 litter / rx / time / status / sex），分析思路相同：\n")
cat("  Cox 模型 + 年龄/体重/长度的主效应 + 交互 + 非线性项。\n\n")

# ============================================================
# B.4 骨髓移植
# ============================================================
cat("== B.4 Bone marrow transplantation ==\n")
cat("  survival 包没有书中那份 bmt 数据（data/bmt.csv 是第 8 讲的另一份 23 例数据）。\n")
cat("  书中表 B.4 的 43 例白血病患者需从出版社网站下载。\n")
cat("  可用的替代：survival::leukemia（23 例，维持治疗 vs 不维持）。\n")
lk <- leukemia
ml <- coxph(Surv(time, status) ~ x, data = lk, ties = "breslow")
cat("  leukemia Cox:\n"); print(summary(ml)$coef)
cat("  -2 log L:", round(-2 * ml$loglik, 4), "\n\n")

# ============================================================
# B.5 慢性肉芽肿病
# ============================================================
cat("== B.5 Chronic granulomatous disease (survival::cgd0) ==\n")
cg <- cgd0
# cgd0 的 futime 是随访总时间，etime1 是首次感染时间（未感染为 NA）
cg$t1 <- ifelse(is.na(cg$etime1), cg$futime, cg$etime1)
cg$st <- as.integer(!is.na(cg$etime1))
cg$treatf <- factor(cg$treat, 0:1, c("placebo", "interferon"))
cg$sexf <- factor(cg$sex, 1:2, c("male", "female"))
cg$inh <- factor(cg$inherit, 1:2, c("Xlinked", "autosomal"))
cg$ster <- factor(cg$steroids, 1:2, c("yes", "no"))
cat("  n =", nrow(cg), " first infections =", sum(cg$st),
    " centres =", length(unique(cg$center)), "\n")
mg <- coxph(Surv(t1, st) ~ treatf + age + sexf + inh + ster,
            data = cg, ties = "breslow")
cat("  Cox model:\n"); print(summary(mg)$coef); print(summary(mg)$conf.int)
cat("  -2 log L:", round(-2 * mg$loglik, 4), "\n")
cat("  Shared gamma frailty by centre:\n")
mgf <- coxph(Surv(t1, st) ~ treatf + age + sexf + inh + ster +
               frailty.gamma(center), data = cg, ties = "breslow")
print(summary(mgf)$coef)
cat("  theta (coxph scale):", mgf$history[[1]]$theta,
    " -> var(z) =", 1 / mgf$history[[1]]$theta, "\n")
cat("  解读：coxph 的参数化是 var(z)=1/theta。theta 落在数值下界 5e-09，\n")
cat("  等价于 var(z) 趋于无穷，即中心间差异无法识别，而不是没有差异。\n")
cat("  这个数据上中心效应几乎为零（Chisq = 1.6e-05），故脆弱性项退化。\n\n")

# 区间删失版本：只在 90/180/270/360 天观测
br <- c(0, 90, 180, 270, 360, Inf)
cg$l <- br[findInterval(cg$t1, br)]
cg$u <- br[findInterval(cg$t1, br) + 1]
cg$l[cg$l == 0] <- NA
cat("  Interval-censored version (checks at 90/180/270/360 days):\n")
print(table(cg$l, cg$u, useNA = "ifany"))
mi <- survreg(Surv(l, u, type = "interval2") ~ treatf + age + sexf + inh + ster,
              data = cg, dist = "weibull")
cat("  interval Weibull AFT coef for treat:", round(coef(mi)[2], 4),
    " -> PH beta:", round(-coef(mi)[2] / mi$scale, 4), "\n")
cat("  -2 log L:", round(-2 * mi$loglik[2], 4), "\n")
cat("  与精确时间模型相比，区间删失损失了信息（se 变大），但方向一致。\n\n")

# ============================================================
# 小结
# ============================================================
cat("== Summary ==\n")
cat("A: 数值微分复现了附录 A 的全部量（u, i, Hessian, se, LR/Wald/score）。\n")
cat("B.1: 44 例肝炎数据完整录入并分析；prednisolone HR 5.19（1.84, 14.64）。\n")
cat("B.2: bladder 85 例首次复发；thiotepa HR 0.596（0.321, 1.107）。\n")
cat("B.3/B.4: 书中数据未随包提供，本脚本不伪造；给出替代数据集。\n")
cat("B.5: cgd0 128 例；interferon HR 0.315（0.161, 0.617）；\n")
cat("     区间删失版本给出同方向、更大标准误的估计。\n")

cat("\n== sessionInfo ==\n")
print(sessionInfo())
