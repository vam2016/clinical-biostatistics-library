# ============================================================
# 第 11 讲：测量误差与误分类的多重填补
# 教学实现，不是原书代码；模拟数据为教学构造，非原书数据。
# 运行：Rscript code/chapter-11.R
# ============================================================

local_lib <- "/Users/lerist/work/Rlib"
if (dir.exists(local_lib)) .libPaths(c(local_lib, .libPaths()))

set.seed(20261201)

rubin <- function(est, se) {
  K <- length(est)
  qbar <- mean(est)
  ubar <- mean(se^2)
  b <- var(est)
  Tv <- ubar + (1 + 1 / K) * b
  c(est = qbar, se = sqrt(Tv), df = (K - 1) * (1 + ubar / ((1 + 1 / K) * b))^2)
}

# ------------------------------------------------------------
cat("=== 1. 验证数据 + 连续 X：衰减偏倚与 MI 恢复 ===\n")
cat("教学构造：n = 2000，Z ~ N(0,1)，X = 0.5 Z + sqrt(0.75) e_X（Var X = 1），\n")
cat("W = X + U，U ~ N(0,1)；Y = 0.5 + 1.0 X + 0.8 Z + e_Y，e_Y ~ N(0,1)。\n")
cat("10% 随机子样本（内部验证数据）观测到真实 X，其余只有 W。K = 100。\n\n")

n <- 2000
Z <- rnorm(n)
X <- 0.5 * Z + sqrt(0.75) * rnorm(n)
W <- X + rnorm(n)
Y <- 0.5 + 1.0 * X + 0.8 * Z + rnorm(n)
valid <- rbinom(n, 1, 0.10) == 1
dat <- data.frame(Y = Y, X = X, W = W, Z = Z)

fmt <- function(e, s) sprintf("%.3f (%.3f)", e, s)
row <- function(lab, e, s) cat(sprintf("%-30s %s\n", lab, fmt(e, s)))

cat("真实系数：X = 1.000，Z = 0.800\n")
fit_full <- lm(Y ~ X + Z, data = dat)
row("完整数据（基准）", coef(fit_full)["X"], summary(fit_full)$coefficients["X", 2])
fit_naive <- lm(Y ~ W + Z, data = dat)
row("天真分析 Y ~ W + Z", coef(fit_naive)["W"], summary(fit_naive)$coefficients["W", 2])
cat(sprintf("%-30s %s\n", "  （同上，Z 的系数）", fmt(coef(fit_naive)["Z"], summary(fit_naive)$coefficients["Z", 2])))
fit_val <- lm(Y ~ X + Z, data = dat[valid, ])
row("验证子样本 Y ~ X + Z", coef(fit_val)["X"], summary(fit_val)$coefficients["X", 2])

# 在验证子样本上拟合 f(X|W,Y,Z)，对全样本做正态填补
mi_norm <- function(K, rhs = "W + Y + Z") {
  d <- dat[valid, ]
  f <- lm(as.formula(paste("X ~", rhs)), data = d)
  bhat <- coef(f); s2 <- summary(f)$sigma^2
  V <- s2 * solve(crossprod(model.matrix(f)))
  p <- length(bhat); nobs <- nrow(d)
  Xm <- model.matrix(as.formula(paste("~", rhs)), data = dat[!valid, ])
  est <- se <- numeric(K)
  for (k in 1:K) {
    s2k <- s2 * (nobs - p) / rchisq(1, nobs - p)
    bk <- MASS::mvrnorm(1, bhat, s2k * solve(crossprod(model.matrix(f))))
    xstar <- as.vector(Xm %*% bk) + rnorm(nrow(Xm), 0, sqrt(s2k))
    Xc <- dat$X; Xc[!valid] <- xstar
    fk <- lm(Y ~ Xc + Z, data = dat)
    est[k] <- coef(fk)["Xc"]; se[k] <- summary(fk)$coefficients["Xc", 2]
  }
  rubin(est, se)
}
ans <- mi_norm(100)
cat(sprintf("%-30s %s\n", "MI：X ~ W + Y + Z", fmt(ans["est"], ans["se"])))
ans2 <- mi_norm(100, rhs = "W + Z")
cat(sprintf("%-30s %s\n", "MI：X ~ W + Z（不含 Y）", fmt(ans2["est"], ans2["se"])))
cat("\n读法：W 的系数被稀释到约 0.43——衰减因子 Var(X|Z)/(Var(X|Z)+Var(U))\n")
cat("= 0.75/1.75 = 0.429。同时 Z 的系数从 0.8 被推到约 1.08（理论 1.05）：\n")
cat("测量误差不只稀释暴露，也让正确测量的混杂系数产生偏倚。\n")
cat("MI 用 W、Y、Z 填补 X 后，X 与 Z 的系数都回到真值附近；\n")
cat("不含 Y 的填补模型仍可近似无偏（W 很强），但少了 Y 提供的信息，标准误略大。\n\n")

# ------------------------------------------------------------
cat("=== 2. 验证数据 + 二元 X：误分类与 logistic 填补 ===\n")
cat("教学构造：n = 4000，X ~ Bernoulli(0.4)，灵敏度 0.80，特异度 0.85；\n")
cat("Y = 0.5 + 1.0 X + 0.5 Z + e；10% 子样本观测到真实 X。K = 100。\n\n")

n2 <- 4000
Xb <- rbinom(n2, 1, 0.4)
Zb <- rnorm(n2)
sens <- 0.80; spec <- 0.85
Wb <- ifelse(Xb == 1, rbinom(n2, 1, sens), rbinom(n2, 1, 1 - spec))
Yb <- 0.5 + 1.0 * Xb + 0.5 * Zb + rnorm(n2)
val2 <- rbinom(n2, 1, 0.10) == 1
dat2 <- data.frame(Y = Yb, X = Xb, W = Wb, Z = Zb)

cat("真实系数：X = 1.000，Z = 0.500\n")
f2 <- lm(Y ~ X + Z, data = dat2)
row("完整数据（基准）", coef(f2)["X"], summary(f2)$coefficients["X", 2])
f2n <- lm(Y ~ W + Z, data = dat2)
row("天真分析 Y ~ W + Z", coef(f2n)["W"], summary(f2n)$coefficients["W", 2])
f2v <- lm(Y ~ X + Z, data = dat2[val2, ])
row("验证子样本 Y ~ X + Z", coef(f2v)["X"], summary(f2v)$coefficients["X", 2])

K <- 100
d2 <- dat2[val2, ]
fimp <- glm(X ~ W + Y + Z, data = d2, family = binomial)
bhat <- coef(fimp); V <- vcov(fimp)
Xm2 <- model.matrix(~ W + Y + Z, data = dat2[!val2, ])
est <- se <- numeric(K)
for (k in 1:K) {
  bk <- MASS::mvrnorm(1, bhat, V)
  pr <- plogis(as.vector(Xm2 %*% bk))
  xstar <- rbinom(nrow(Xm2), 1, pr)
  Xc <- dat2$X; Xc[!val2] <- xstar
  fk <- lm(Y ~ Xc + Z, data = dat2)
  est[k] <- coef(fk)["Xc"]; se[k] <- summary(fk)$coefficients["Xc", 2]
}
ans2b <- rubin(est, se)
cat(sprintf("%-30s %s\n", "MI：logistic 填补 X", fmt(ans2b["est"], ans2b["se"])))
cat("\n读法：非差异误分类把 W 的系数压到约 0.6（信号只有 sens + spec - 1 = 0.65 倍，\n")
cat("再被误分类产生的额外方差稀释）；MI 用 P(X=1|W,Y,Z) 的 logistic 模型填补，\n")
cat("恢复 X 的效应。填补模型必须包含结局 Y——这正是 (11.1) 的分解所要求的。\n\n")

# ------------------------------------------------------------
cat("=== 3. 复制数据：Var(W1-W2)/2 识别测量误差方差 ===\n")
cat("教学构造：n = 1500，X ~ N(0,1)，W1 = X + U1，W2 = X + U2，sigma_U = 0.8；\n")
cat("20% 随机子样本有第二次测量；Y = 0.5 + 1.0 X + 0.8 Z + e，Z ~ N(0,1)。\n")
cat("X 对所有个体都不可见。K = 100。\n\n")

n3 <- 1500; sigU <- 0.8
X3 <- rnorm(n3); Z3 <- rnorm(n3)
W1 <- X3 + rnorm(n3, 0, sigU)
W2 <- ifelse(rbinom(n3, 1, 0.2) == 1, X3 + rnorm(n3, 0, sigU), NA)
Y3 <- 0.5 + 1.0 * X3 + 0.8 * Z3 + rnorm(n3)
dat3 <- data.frame(Y = Y3, X = X3, W1 = W1, W2 = W2, Z = Z3)

cat("真实 sigma_U^2 = 0.640\n")
cat(sprintf("复制子样本 Var(W1-W2)/2 = %.3f（n_rep = %d）\n",
            var(W1 - W2, na.rm = TRUE) / 2, sum(!is.na(W2))))
cat(sprintf("天真分析 Y ~ W1 + Z：beta_W1 = %.3f (%.3f)，真实 1.000\n\n",
            coef(lm(Y ~ W1 + Z, data = dat3))["W1"],
            summary(lm(Y ~ W1 + Z, data = dat3))$coefficients["W1", 2]))

# 长格式：随机截距模型 W ~ Y + Z + (1|id)
long <- rbind(
  data.frame(id = 1:n3, W = W1, Y = Y3, Z = Z3),
  data.frame(id = (1:n3)[!is.na(W2)], W = W2[!is.na(W2)],
             Y = Y3[!is.na(W2)], Z = Z3[!is.na(W2)])
)
fit_lmm <- nlme::lme(W ~ Y + Z, random = ~ 1 | id, data = long, method = "REML")
vc <- nlme::VarCorr(fit_lmm)
s2b <- as.numeric(vc[1, "Variance"]); s2u <- as.numeric(vc[2, "Variance"])
cat(sprintf("混合模型：随机截距方差（Var(X|Y,Z)）= %.3f；残差方差（sigma_U^2）= %.3f\n",
            s2b, s2u))
cat(sprintf("固定效应：%s\n\n", paste(sprintf("%.3f", nlme::fixef(fit_lmm)), collapse = "  ")))

bhat <- nlme::fixef(fit_lmm); Vb <- vcov(fit_lmm)
np <- n3; nm <- nrow(long)
est <- se <- numeric(K)
for (k in 1:K) {
  bk <- MASS::mvrnorm(1, bhat, Vb)
  s2bk <- s2b * (np - 1) / rchisq(1, np - 1)
  s2uk <- s2u * (nm - np - 2) / rchisq(1, nm - np - 2)
  mu <- bk[1] + bk[2] * Y3 + bk[3] * Z3
  post_b <- post_v <- numeric(n3)
  rep_i <- !is.na(W2)
  # 有复制测量：b | W1,W2
  vv <- s2bk * (s2uk / 2) / (s2bk + s2uk / 2)
  post_v[rep_i] <- vv
  post_b[rep_i] <- (s2bk / (s2bk + s2uk / 2)) * ((W1[rep_i] + W2[rep_i]) / 2 - mu[rep_i])
  # 无复制测量：b | W1
  vv1 <- s2bk * s2uk / (s2bk + s2uk)
  post_v[!rep_i] <- vv1
  post_b[!rep_i] <- (s2bk / (s2bk + s2uk)) * (W1[!rep_i] - mu[!rep_i])
  Xstar <- mu + post_b + rnorm(n3, 0, sqrt(post_v))
  fk <- lm(Y ~ Xstar + Z, data = dat3)
  est[k] <- coef(fk)["Xstar"]; se[k] <- summary(fk)$coefficients["Xstar", 2]
}
ans3 <- rubin(est, se)
f3 <- lm(Y ~ X + Z, data = dat3)
cat(sprintf("%-34s %s\n", "完整数据（基准）", fmt(coef(f3)["X"], summary(f3)$coefficients["X", 2])))
cat(sprintf("%-34s %s\n", "复制数据 MI（混合模型填补）", fmt(ans3["est"], ans3["se"])))
cat("\n读法：X 从未被观测，但 Var(W1-W2) = 2 sigma_U^2，所以复制测量把误差方差识别出来；\n")
cat("在非差异误差下，(W1,W2) 对 (Y,Z) 的联合模型是带随机截距的线性混合模型，\n")
cat("随机截距方差就是 Var(X|Y,Z)。用该模型的条件后验抽 b_i，再加上 mu_i，即得 X 的填补。\n")
cat("MI 把 W1 的衰减系数 0.61 拉回真值 1.00。\n\n")

# ------------------------------------------------------------
cat("=== 4. 外部信息与 Reiter 嵌套两阶段填补 ===\n")
cat("教学构造：外部 n_ext = 100，内部 n_int = 200；X ~ N(0,1)，W = X + U，\n")
cat("U ~ N(0,1)，Y = 0.5 + 0.8 X + e。外部数据有 (X,W,Y)，内部只有 (W,Y)。\n")
cat("K1 = 10 组外部后验参数，每组 K2 = 5 次填补；1000 次重复。\n\n")

one_rep <- function(K1 = 10, K2 = 5) {
  ext <- data.frame(X = rnorm(100)); ext$W <- ext$X + rnorm(100)
  ext$Y <- 0.5 + 0.8 * ext$X + rnorm(100)
  f <- lm(X ~ W + Y, data = ext)
  bhat <- coef(f); s2 <- summary(f)$sigma^2
  V <- s2 * solve(crossprod(model.matrix(f)))
  p <- 3; n_ext <- 100
  int <- data.frame(W = rnorm(200)); int$Y <- rnorm(200)  # 占位，下面重生成
  Xi <- rnorm(200)
  int$W <- Xi + rnorm(200)
  int$Y <- 0.5 + 0.8 * Xi + rnorm(200)
  Xm <- model.matrix(~ W + Y, data = int)
  beta_bar_k <- numeric(K1)
  bkl <- matrix(NA_real_, K1, K2)
  vkl <- matrix(NA_real_, K1, K2)
  for (k in 1:K1) {
    s2k <- s2 * (n_ext - p) / rchisq(1, n_ext - p)
    bk <- MASS::mvrnorm(1, bhat, s2k * solve(crossprod(model.matrix(f))))
    for (l in 1:K2) {
      xstar <- as.vector(Xm %*% bk) + rnorm(200, 0, sqrt(s2k))
      fk <- lm(int$Y ~ xstar)
      bkl[k, l] <- coef(fk)[2]
      vkl[k, l] <- summary(fk)$coefficients[2, 2]^2
    }
    beta_bar_k[k] <- mean(bkl[k, ])
  }
  bbar <- mean(bkl)
  Wbar <- mean(vkl)
  B_K2 <- mean(apply(bkl, 1, var))
  B_K1 <- var(beta_bar_k)
  T_reiter <- Wbar - B_K2 + (1 + 1 / K1) * B_K1 - B_K2 / K2
  T_rubin <- Wbar + (1 + 1 / (K1 * K2)) * var(as.vector(bkl))
  c(est = bbar, reiter = T_reiter, rubin = T_rubin,
    Wbar = Wbar, B_K2 = B_K2, B_K1 = B_K1)
}

R <- 1000
res <- do.call(rbind, replicate(R, one_rep(), simplify = FALSE))
ve <- var(res[, 1])
cat(sprintf("真实 beta_X = 0.800；重复 %d 次，点估计均值 %.3f\n\n", R, mean(res[, 1])))
cat("方差成分（重复平均）：Wbar = ", sprintf("%.5f", mean(res[, "Wbar"])),
    "，B_K2 = ", sprintf("%.5f", mean(res[, "B_K2"])),
    "，B_K1 = ", sprintf("%.5f", mean(res[, "B_K1"])), "\n\n")
cat(sprintf("%-38s %10s %10s\n", "方差估计", "均值", "与经验方差比"))
cat(sprintf("%-38s %10.5f %10.2f\n", "经验方差（基准）", ve, 1.00))
cat(sprintf("%-38s %10.5f %10.2f\n", "Reiter 嵌套方差", mean(res[, 2]), mean(res[, 2]) / ve))
cat(sprintf("%-38s %10.5f %10.2f\n", "Rubin（把 K1K2 当独立）", mean(res[, 3]), mean(res[, 3]) / ve))
cat("\n读法：把 K1K2 次嵌套填补当成互相独立，Rubin 方差高估约五成——\n")
cat("因为 K1 组参数抽样的变异性被重复计入了 B。Reiter 的估计量减去 B_K2、\n")
cat("对 B_K1 用 (1+1/K1)，把「外部参数不确定性」与「填补噪声」分开，\n")
cat("与经验方差之比接近 1。注意：该估计量可能为负，此时按原书改用 (1+1/K1) B_K1。\n")
