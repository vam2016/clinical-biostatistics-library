# 第 14 章 R 复算：多水平多重填补
# 教学实现，不是原书代码。所有模拟与数值均为教学构造，非原书数据。
# 本章使用 R 4.6.0 + mice 3.19.0（2l.pan / 2lonly.norm）；不依赖 Stata/SAS，
# 也不使用原书的 REALCOM 软件。第 2、3 节的 MCMC 为自写教学实现。

.libPaths(c("/Users/lerist/work/Rlib", .libPaths()))
set.seed(14)
suppressMessages(library(mice))

# Rubin 规则合并（与第 12 章同一函数）
pool_rub <- function(ests, ses, m) {
  qbar <- mean(ests); Vbar <- mean(ses^2); B <- var(ests)
  Tvar <- Vbar + (1 + 1/m) * B
  r <- if (B > 0) (1 + 1/m) * B / Vbar else 0
  nu <- if (B > 0) (m - 1) * (1 + 1/r)^2 else Inf
  c(qbar = qbar, se = sqrt(Tvar), df = nu)
}

# 打印 lm 的系数与标准误
show_lm <- function(label, fit) {
  cf <- summary(fit)$coefficients
  cat(sprintf("%-18s", label))
  for (i in seq_len(nrow(cf))) {
    cat(sprintf(" %9.3f (%6.3f)", cf[i, 1], cf[i, 2]))
  }
  cat("\n")
}

cat("== 1. 多水平结构：把学校层面的变量当个体层面变量填补会怎样 ==\n")
# 教学构造：J=100 所学校、每校 n=20 名学生，N=2000。
# w 是学校层面变量（校内恒定）；y 依赖 x、w 与学校随机效应 u。
J <- 100; n <- 20; N <- J * n
school <- rep(1:J, each = n)
x <- rnorm(N)
wj <- rnorm(J)
u <- rnorm(J, 0, 0.5)
y <- 1 + 0.6 * x + 0.5 * wj[school] + u[school] + rnorm(N)

# y 缺失 30%（MAR：依赖 x 与 w）；w 在 20 所学校整校缺失。
a0 <- uniroot(function(a) mean(plogis(a + 0.5 * x + 0.4 * wj[school])) - 0.70,
              c(-20, 20))$root
Ry <- rbinom(N, 1, plogis(a0 + 0.5 * x + 0.4 * wj[school]))
ym <- y; ym[Ry == 0] <- NA
miss_s <- sample(J, 20)
wm <- wj; wm[miss_s] <- NA
d <- data.frame(school = school, x = x, w = wm[school], y = ym)
cat(sprintf("y 缺失 %.3f；w 整校缺失 %d/%d 所\n", mean(is.na(d$y)), length(miss_s), J))

cat("\n分析模型 y ~ x + w（真值：截距 1，x 0.6，w 0.5）\n")
cat(sprintf("%-18s %15s %15s %15s\n", "方法", "截距 (SE)", "x (SE)", "w (SE)"))
show_lm("完整数据", lm(y ~ x + wj[school]))
show_lm("完整病例", lm(y ~ x + w, data = d[!is.na(d$y) & !is.na(d$w), ]))

# 多水平 MI：y 用 2l.pan（随机截距），w 用 2lonly.norm（学校层面）
pred2 <- make.predictorMatrix(d)
pred2[, "school"] <- -2
pred2["school", ] <- 0
imp2 <- mice(d, m = 20, maxit = 15,
             method = c(school = "", x = "", w = "2lonly.norm", y = "2l.pan"),
             predictorMatrix = pred2, printFlag = FALSE, seed = 1402)
f2 <- pool(with(imp2, lm(y ~ x + w)))
show_mi <- function(label, f) {
  p <- f$pooled
  cat(sprintf("%-18s %9.3f (%6.3f) %9.3f (%6.3f) %9.3f (%6.3f)\n", label,
              p$estimate[1], sqrt(p$t[1]), p$estimate[2], sqrt(p$t[2]),
              p$estimate[3], sqrt(p$t[3])))
}
show_mi("多水平 MI", f2)
cat(sprintf("  w 的合并 df：%.1f\n", f2$pooled$df[3]))

# 单水平 MI：把 school 列排除，w 当个体层面变量用 norm 填补
pred1 <- make.predictorMatrix(d)
pred1[, "school"] <- 0
pred1["school", ] <- 0
imp1 <- mice(d, m = 20, maxit = 15,
             method = c(school = "", x = "", w = "norm", y = "norm"),
             predictorMatrix = pred1, printFlag = FALSE, seed = 1402)
f1 <- pool(with(imp1, lm(y ~ x + w)))
show_mi("单水平 MI", f1)
cat(sprintf("  w 的合并 df：%.1f\n", f1$pooled$df[3]))

# 结构检查：填补后的 w 在校内是否恒定？
cp1 <- complete(imp1, 1); cp2 <- complete(imp2, 1)
sd_within <- function(dat) {
  s <- tapply(dat$w[dat$school %in% miss_s], dat$school[dat$school %in% miss_s], sd)
  mean(s, na.rm = TRUE)
}
cat(sprintf("\n校内 w 的标准差（真实应为 0）：单水平 MI %.3f；多水平 MI %.3f\n",
            sd_within(cp1), sd_within(cp2)))
cat("说明：单水平 MI 把学校层面的 w 当成 2000 个个体观测来填补，凭空制造了校内变异；\n")
cat("      它的 w 标准误更小、df 更大，把 100 所学校的信息当成了 2000 名学生的信息。\n")
cat("      多水平 MI 保持 w 在校内恒定，标准误更大，反映学校层面的不确定性。\n")

cat("\n== 2. 与非线性实质模型相容的填补（14.4 节） ==\n")
# 教学构造：Y = 1 + 0.5 X + 0.8 X^2 + e；X 缺失 35%（MAR：依赖 Y）。
# 比较：完整病例；线性填补 X~Y（与实质模型不相容）；乘积分解 f(Y|X)f(X) 的 MCMC。
N2 <- 600
X <- rnorm(N2)
Y <- 1 + 0.5 * X + 0.8 * X^2 + rnorm(N2, 0, 0.7)
aX <- uniroot(function(a) mean(plogis(a + 0.8 * Y)) - 0.65, c(-30, 30))$root
RX <- rbinom(N2, 1, plogis(aX + 0.8 * Y))
Xobs <- X; Xobs[RX == 0] <- NA
cat(sprintf("X 缺失 %.3f\n", mean(is.na(Xobs))))

cat("\n实质模型 Y ~ X + X^2（真值：截距 1，X 0.5，X^2 0.8）\n")
cat(sprintf("%-22s %18s %18s\n", "方法", "X (SE)", "X^2 (SE)"))
cf <- summary(lm(Y ~ X + I(X^2)))$coefficients
cat(sprintf("%-22s %9.3f (%6.3f) %9.3f (%6.3f)\n", "完整数据",
            cf[2, 1], cf[2, 2], cf[3, 1], cf[3, 2]))
cf <- summary(lm(Y ~ Xobs + I(Xobs^2)))$coefficients
cat(sprintf("%-22s %9.3f (%6.3f) %9.3f (%6.3f)\n", "完整病例",
            cf[2, 1], cf[2, 2], cf[3, 1], cf[3, 2]))

# 线性填补：X ~ Y（忽略 X^2），m=20
imp_lin <- mice(data.frame(X = Xobs, Y = Y), m = 20,
                method = c(X = "norm", Y = ""), printFlag = FALSE, seed = 1403)
fl <- pool(with(imp_lin, lm(Y ~ X + I(X^2))))
show_mi2 <- function(label, f) {
  p <- f$pooled
  cat(sprintf("%-22s %9.3f (%6.3f) %9.3f (%6.3f)\n", label,
              p$estimate[2], sqrt(p$t[2]), p$estimate[3], sqrt(p$t[3])))
}
show_mi2("线性填补 X~Y", fl)

# 相容的 MCMC：f(Y|X) f(X)，Metropolis 更新缺失 X（式 (14.7)-(14.9)）
congenial_draws <- function(Y, Xobs, m = 20, burn = 300, between = 30) {
  X <- Xobs; mis <- is.na(X); X[mis] <- sample(X[!mis], sum(mis), TRUE)
  n <- length(Y); Xm <- function(z) cbind(1, z, z^2)
  fit <- lm.fit(Xm(X), Y); s2 <- sum(fit$residuals^2) / (n - 3)
  b <- fit$coefficients; mu <- mean(X); tau2 <- var(X)
  out <- matrix(NA, m, n); k <- 0
  for (t in seq_len(burn + m * between)) {
    Xmat <- Xm(X); fit <- lm.fit(Xmat, Y)
    s2 <- sum(fit$residuals^2) / rchisq(1, n - 3)
    b <- fit$coefficients + drop(chol(s2 * solve(crossprod(Xmat))) %*% rnorm(3))
    for (i in which(mis)) {
      xc <- X[i]; prop <- rnorm(1, xc, 0.5 * sqrt(tau2))
      lf <- function(z) dnorm(Y[i], b[1] + b[2] * z + b[3] * z^2, sqrt(s2), TRUE) +
                        dnorm(z, mu, sqrt(tau2), TRUE)
      if (log(runif(1)) < lf(prop) - lf(xc)) X[i] <- prop
    }
    mu <- rnorm(1, mean(X), sqrt(tau2 / n))
    tau2 <- (n - 1) * var(X) / rchisq(1, n - 1)
    if (t > burn && (t - burn) %% between == 0) { k <- k + 1; out[k, ] <- X }
  }
  out
}
set.seed(1404)
draws <- congenial_draws(Y, Xobs)
ests <- ses <- matrix(NA, 20, 2)
for (k in 1:20) {
  f <- lm(Y ~ draws[k, ] + I(draws[k, ]^2))
  ests[k, ] <- coef(f)[2:3]
  ses[k, ] <- summary(f)$coefficients[2:3, 2]
}
pr1 <- pool_rub(ests[, 1], ses[, 1], 20)
pr2 <- pool_rub(ests[, 2], ses[, 2], 20)
cat(sprintf("%-22s %9.3f (%6.3f) %9.3f (%6.3f)\n", "相容 MCMC 填补",
            pr1["qbar"], pr1["se"], pr2["qbar"], pr2["se"]))
cat("说明：线性填补把 X|Y 当成线性，与含 X^2 的实质模型不相容，X^2 系数被严重压低；\n")
cat("      按 f(Y|X)f(X) 分解、用 Metropolis 对缺失 X 抽样的相容填补恢复了大样本结果。\n")

cat("\n== 3. 粗化数据：只观测到 Y2 的符号（14.5 节情形 I） ==\n")
# 教学构造：Y2 ~ N(0,1)，Y1 = 1 + 0.8 Y2 + e；60% 的 Y2 只知道正负号。
N3 <- 800
Y2 <- rnorm(N3)
Y1 <- 1 + 0.8 * Y2 + rnorm(N3, 0, 0.5)
coarse <- sample(N3, round(0.6 * N3))
Z <- as.integer(Y2 > 0)
Y2obs <- Y2; Y2obs[coarse] <- NA
cat(sprintf("精确观测 Y2：%d；只有符号：%d\n", sum(!is.na(Y2obs)), length(coarse)))

cat("\n实质模型 Y1 ~ Y2（真值斜率 0.8）\n")
cat(sprintf("%-24s %10s %10s\n", "方法", "斜率", "SE"))
show_slope <- function(label, est, se) {
  cat(sprintf("%-24s %10.3f %10.4f\n", label, est, se))
}
cf <- summary(lm(Y1 ~ Y2))$coefficients
show_slope("完整数据", cf[2, 1], cf[2, 2])
cf <- summary(lm(Y1 ~ Y2obs))$coefficients
show_slope("完整病例", cf[2, 1], cf[2, 2])
cf <- summary(lm(Y1 ~ Z))$coefficients
show_slope("把 0/1 指示当连续", cf[2, 1], cf[2, 2])
# 条件均值单填补：E[Y2|Y2>0] = sqrt(2/pi) = 0.798
Y2cm <- Y2obs
Y2cm[is.na(Y2cm)] <- ifelse(Z[is.na(Y2cm)] == 1, sqrt(2 / pi), -sqrt(2 / pi))
cf <- summary(lm(Y1 ~ Y2cm))$coefficients
show_slope("条件均值单填补", cf[2, 1], cf[2, 2])

# 截断正态 MI：已知符号时的 Gibbs 抽样
trunc_draw <- function(mu, sd, lower, upper) {
  pl <- if (is.finite(lower)) pnorm(lower, mu, sd) else 0
  ph <- if (is.finite(upper)) pnorm(upper, mu, sd) else 1
  qnorm(runif(1, pl, ph), mu, sd)
}
mi_coarse <- function(Y1, Y2obs, Z, m = 20, burn = 200, between = 30) {
  n <- length(Y1); Y2 <- Y2obs; mis <- is.na(Y2)
  Y2[mis] <- rnorm(sum(mis), mean(Y2[!mis]), sd(Y2[!mis]))
  out <- matrix(NA, m, n); k <- 0
  for (t in seq_len(burn + m * between)) {
    Xmat <- cbind(1, Y2)
    fit <- lm.fit(Xmat, Y1); s2 <- sum(fit$residuals^2) / rchisq(1, n - 2)
    b <- fit$coefficients + drop(chol(s2 * solve(crossprod(Xmat))) %*% rnorm(2))
    mu <- mean(Y2); tau2 <- var(Y2)
    cm <- mu + tau2 * b[2] / (s2 + b[2]^2 * tau2) *
          (Y1[mis] - b[1] - b[2] * mu)
    cs <- sqrt(tau2 * s2 / (s2 + b[2]^2 * tau2))
    idx <- which(mis)
    for (j in seq_along(idx)) {
      i <- idx[j]
      Y2[i] <- trunc_draw(cm[j], cs,
                          if (Z[i] == 1) 0 else -Inf,
                          if (Z[i] == 1) Inf else 0)
    }
    mu <- rnorm(1, mean(Y2), sqrt(tau2 / n))
    tau2 <- (n - 1) * var(Y2) / rchisq(1, n - 1)
    if (t > burn && (t - burn) %% between == 0) { k <- k + 1; out[k, ] <- Y2 }
  }
  out
}
set.seed(1405)
draws3 <- mi_coarse(Y1, Y2obs, Z)
ests <- ses <- numeric(20)
for (k in 1:20) {
  f <- lm(Y1 ~ draws3[k, ])
  ests[k] <- coef(f)[2]; ses[k] <- summary(f)$coefficients[2, 2]
}
pr <- pool_rub(ests, ses, 20)
show_slope("截断正态 MI", pr["qbar"], pr["se"])
cat(sprintf("  MI 的合并 df：%.1f\n", pr["df"]))
cat("说明：0/1 指示的系数 1.227 是「Y2>0 与 Y2<=0 两组均值之差」，不是 Y2 的斜率，\n")
cat("      两者不是同一个估计量，不能直接与 0.8 比较。条件均值单填补的斜率 0.776\n")
cat("      看似接近，但标准误 0.025 小于 MI 的 0.028：它把 Y2 当成已知，忽略了区间内\n")
cat("      的不确定性，因而过度自信。截断正态 MI 用 480 条只有符号的记录恢复斜率，\n")
cat("      标准误与完整病例接近（本例中符号信息对斜率的额外贡献有限），但估计量\n")
cat("      用了全部 800 条记录，且不必把 0/1 当连续变量。\n")
