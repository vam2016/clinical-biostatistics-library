# 第 3 章 广义线性模型 —— 复现脚本
# 只用 R 基础包（含 stats::glm）；固定种子；数据均为教学构造，非原书数据。
# 对应讲义：图 3.1（联接逆映射）、图 3.2（Logistic MLE/信息）、
#           图 3.3（IRLS）、图 3.4（2x2 表 OR）、练习 3.4 / 3.7 / 3.8。

cat("R:", R.version.string, "\n")
set.seed(20261203)

## ---- 1. 联接函数逆映射数值（图 3.1） ----
cat("\n[1] 联接函数逆映射 mu = g^-1(eta)\n")
for (eta in c(-2, 0, 2)) {
  cat("  eta=", eta,
      " logit=", round(1 / (1 + exp(-eta)), 4),
      " probit=", round(pnorm(eta), 4),
      " log=", round(exp(eta), 4),
      " identity=", eta, "\n", sep = "")
}

## ---- 2. 2x2 表 logit / OR / se（图 3.4、练习 3.7） ----
a <- 12; b <- 18; c <- 6; d <- 24
pT <- a / (a + b); pC <- c / (c + d)
lor <- log((a * d) / (b * c))
se_lor <- sqrt(1 / a + 1 / b + 1 / c + 1 / d)
or_ci <- exp(c(lor - 1.96 * se_lor, lor + 1.96 * se_lor))
cat("\n[2] 2x2 表 试验 12/30, 对照 6/30\n")
cat("pT=", round(pT, 3), " pC=", round(pC, 3),
    " lnOR=", round(lor, 4), " OR=", round(exp(lor), 4), "\n")
cat("se(lnOR)=", round(se_lor, 4),
    " 95% CI for OR = [", round(or_ci[1], 4), ", ", round(or_ci[2], 4), "]\n", sep = "")

## ---- 3. 单参数 Logistic MLE、Fisher 信息、Delta 方法（图 3.2、练习 3.4） ----
n <- 20; x <- 6; phat <- x / n
bhat <- log(phat / (1 - phat))
info <- n * phat * (1 - phat)
se_fisher <- 1 / sqrt(info)
se_delta <- sqrt(phat * (1 - phat) / n) / (phat * (1 - phat))
cat("\n[3] 单参数 Logistic n=20, x=6\n")
cat("phat=", phat, " betahat=logit(phat)=", round(bhat, 4), "\n")
cat("Fisher 信息 I=", round(info, 4), " se(Fisher)=", round(se_fisher, 4),
    " se(Delta)=", round(se_delta, 4), "\n")

## ---- 4. 手写 IRLS 6 步与 glm() 对照（图 3.3、练习 3.8） ----
beta <- 2
hist <- beta
for (t in seq_len(6)) {
  p <- 1 / (1 + exp(-beta))
  w <- n * p * (1 - p)
  z <- beta + (x / n - p) / (p * (1 - p))
  beta <- z  # 单参数饱和模型：加权最小二乘解即工作响应
  hist <- c(hist, beta)
}
cat("\n[4] IRLS 从 beta0=2 出发\n")
cat("迭代轨迹 =", paste(round(hist, 4), collapse = " -> "), "\n")
fit <- glm(cbind(x, n - x) ~ 1, family = binomial())
cat("glm(): betahat=", round(coef(fit), 4),
    " se=", round(summary(fit)$coefficients[2], 4), "\n")

## ---- 5. 过离散下标准误修正演示（练习 3.6） ----
cat("\n[5] 过离散：Poisson 模型-based se 与准 Poisson 修正\n")
# 教学构造：均值 2、实际方差 8（phi=4）
phi_hat <- 4
se_model <- 0.25  # 假设模型-based se
cat("phi_hat=", phi_hat, " se(准 Poisson)=se*sqrt(phi)=",
    round(se_model * sqrt(phi_hat), 4), "（原 ", se_model, "）\n", sep = "")

cat("\n完成。\n")
