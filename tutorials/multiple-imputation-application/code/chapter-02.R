# ============================================================
# 第 02 讲：多重填补程序、鲁宾规则与理据
# 教学实现，不是原书代码；模拟数据为教学构造，非原书数据。
# 运行：Rscript code/chapter-02.R
# ============================================================

local_lib <- "/Users/lerist/work/Rlib"
if (dir.exists(local_lib)) .libPaths(c(local_lib, .libPaths()))

cat("=== 1. 一个简单例子：Y ~ X，Y 在 X > 5 时缺失 ===\n")
cat("教学构造：n = 10，X = 1,...,10，Y = 2 + 0.8 X + N(0,1)。\n")
cat("缺失机制：X > 5 时 Y 缺失（MAR，依赖 X）。\n\n")

set.seed(20261119)
x <- 1:10
y <- 2 + 0.8 * x + rnorm(10)
miss <- x > 5
cat("完整数据均值 = ", sprintf("%.3f", mean(y)), "；观测值均值 = ",
    sprintf("%.3f", mean(y[!miss])), "\n", sep = "")
cat("观测：", paste(ifelse(miss, "NA", sprintf("%.2f", y)), collapse = " "), "\n\n")

fit <- lm(y ~ x, subset = !miss)
bhat <- unname(coef(fit)); V <- vcov(fit)
s2 <- sum(resid(fit)^2) / df.residual(fit); dres <- df.residual(fit)

proper_mi <- function(K, seed = 1) {
  set.seed(seed)
  q <- numeric(K); u <- numeric(K)
  for (k in 1:K) {
    s2k <- dres * s2 / rchisq(1, dres)
    bk <- bhat + t(chol(s2k * V)) %*% rnorm(2)
    ycom <- y
    ycom[miss] <- bk[1] + bk[2] * x[miss] + rnorm(sum(miss), 0, sqrt(s2k))
    q[k] <- mean(ycom)
    u[k] <- var(ycom) / length(ycom)
  }
  qbar <- mean(q); ubar <- mean(u); b <- var(q)
  Tvar <- ubar + (1 + 1/K) * b
  fmi <- (1 + 1/K) * b / Tvar
  df <- (K - 1) / fmi^2
  c(mean = qbar, se = sqrt(Tvar), W = ubar, B = b, T = Tvar,
    fmi = fmi, df = df, lo = qbar - qt(0.975, df) * sqrt(Tvar),
    hi = qbar + qt(0.975, df) * sqrt(Tvar))
}

cat("K = 4 的 proper MI（一次实现）：\n")
print(round(proper_mi(4, 20261119), 4))
cat("\n注：这是教学构造的数据，不是原书表 2.1 的数值；\n")
cat("原书例 2.1 的完整数据均值 6.99、SE 1.02、FMI 3.8% 请对照印刷页。\n\n")

cat("=== 2. 方差分解随 K 的变化（每个 K 平均 200 次） ===\n")
Kgrid <- c(2, 5, 10, 20, 50, 100, 200)
tab <- t(vapply(Kgrid, function(K) {
  r <- t(vapply(1:200, function(i) proper_mi(K, 20261119 + i), numeric(9)))
  cm <- colMeans(r)
  c(W = unname(cm["W"]), B = unname(cm["B"]), T = unname(cm["T"]),
    fmi = unname(cm["fmi"]), df = (K - 1) / unname(cm["fmi"])^2)
}, numeric(5)))
tab <- data.frame(K = Kgrid, round(tab, 4))
print(tab, row.names = FALSE, right = FALSE, digits = 4)
cat("\n读法：W 基本不随 K 变；B 本身大致稳定，但 (1+1/K)B 随 K 减小；\n")
cat("T 趋向 W；FMI 本身在 K 小时波动较大（B 的估计很噪）；自由度随 K 增大。\n\n")

cat("=== 3. 鲁宾规则的频率学覆盖：不同 K 的模拟 ===\n")
cat("重复 2000 次；真实均值 = 完整数据的总体均值（用大样本近似 7.0）。\n")
cat("每次重新生成 Y、重新缺失、重新做 proper MI。\n\n")

one_rep <- function(seed, K) {
  set.seed(seed)
  y <- 2 + 0.8 * x + rnorm(10)
  fit <- lm(y ~ x, subset = !miss)
  bhat <- unname(coef(fit)); V <- vcov(fit)
  s2 <- sum(resid(fit)^2) / df.residual(fit); dres <- df.residual(fit)
  q <- numeric(K); u <- numeric(K)
  for (k in 1:K) {
    s2k <- dres * s2 / rchisq(1, dres)
    bk <- bhat + t(chol(s2k * V)) %*% rnorm(2)
    ycom <- y
    ycom[miss] <- bk[1] + bk[2] * x[miss] + rnorm(sum(miss), 0, sqrt(s2k))
    q[k] <- mean(ycom); u[k] <- var(ycom) / length(ycom)
  }
  qbar <- mean(q); ubar <- mean(u); b <- var(q)
  Tvar <- ubar + (1 + 1/K) * b
  fmi <- (1 + 1/K) * b / Tvar
  df <- (K - 1) / fmi^2
  c(est = qbar, lo = qbar - qt(0.975, df) * sqrt(Tvar),
    hi = qbar + qt(0.975, df) * sqrt(Tvar), fmi = fmi)
}

truth <- 2 + 0.8 * mean(x)  # 7.0
Kcov <- c(3, 5, 10, 20, 50, 100)
cov_tab <- t(vapply(Kcov, function(K) {
  r <- t(vapply(1:2000, function(i) one_rep(20261119 + i, K), numeric(4)))
  c(K = K, coverage = mean(r[, "lo"] <= truth & r[, "hi"] >= truth),
    mean_width = mean(r[, "hi"] - r[, "lo"]),
    mean_fmi = mean(r[, "fmi"]))
}, numeric(4)))
print(data.frame(cov_tab), row.names = FALSE, right = FALSE, digits = 4)
cat("\n读法：K = 3–5 时覆盖率已经接近 95%，但区间略宽；\n")
cat("K 增大后覆盖率稳定，宽度趋近完整数据的理论宽度。\n\n")

cat("=== 4. 相对效率 (1 + gamma/K)^(-1) ===\n")
gammas <- c(0.1, 0.3, 0.5, 0.7, 0.9)
Ks <- c(3, 5, 10, 20, 50, 100)
RE <- outer(gammas, Ks, function(g, K) 1 / (1 + g / K))
dimnames(RE) <- list(paste0("gamma=", gammas), paste0("K=", Ks))
print(round(RE, 4))
cat("\n读法：gamma 是信息缺失比例；K = 20 时即使 gamma = 0.9，\n")
cat("相对效率也已超过 95%。但 p 值与 FMI 的估计需要更多次填补。\n")
