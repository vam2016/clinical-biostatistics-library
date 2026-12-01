# ============================================================
# 第 01 讲：缺失机制与完整记录分析
# 教学实现，不是原书代码；模拟数据为教学构造，非原书数据。
# 运行：Rscript code/chapter-01.R
# ============================================================

local_lib <- "/Users/lerist/work/Rlib"
if (dir.exists(local_lib)) .libPaths(c(local_lib, .libPaths()))

cat("=== 1. 缺失响应：三种机制下完整记录回归的偏倚 ===\n")
cat("真模型：Y = 5 + 1 * X + N(0, 4^2)，X ~ N(0, 1)，n = 300。\n")
cat("每种机制重复 1000 次；报告完整记录回归 Y ~ X 的平均估计。\n\n")

n <- 300; nrep <- 1000
b0 <- 5; b1 <- 1; sigma <- 4

# 校准缺失模型，使边际缺失率约为 0.35
calib <- function(f, target = 0.35) {
  uniroot(function(a) mean(f(a)) - target, c(-8, 8))$root
}

one_rep <- function(seed, mechanism) {
  set.seed(seed)
  x <- rnorm(n)
  y <- b0 + b1 * x + rnorm(n, 0, sigma)
  if (mechanism == "MCAR") {
    miss <- runif(n) < 0.35
  } else if (mechanism == "MAR") {
    a0 <- calib(function(a) plogis(a + 1.2 * x))
    miss <- runif(n) < plogis(a0 + 1.2 * x)
  } else {
    a0 <- calib(function(a) plogis(a + 0.25 * y))
    miss <- runif(n) < plogis(a0 + 0.25 * y)
  }
  fit <- lm(y ~ x, subset = !miss)
  c(intercept = unname(coef(fit)[1]), slope = unname(coef(fit)[2]),
    miss_rate = mean(miss), n_obs = sum(!miss))
}

mech <- c("MCAR", "MAR (依赖 X)", "MNAR (依赖 Y)")
mech_code <- c("MCAR", "MAR", "MNAR")
res <- lapply(seq_along(mech), function(k) {
  t(vapply(seq_len(nrep), function(i) one_rep(20261119 + i, mech_code[k]), numeric(4)))
})
tab <- data.frame(
  mechanism = mech,
  intercept = vapply(res, function(r) mean(r[, "intercept"]), 0),
  slope = vapply(res, function(r) mean(r[, "slope"]), 0),
  bias_intercept = vapply(res, function(r) mean(r[, "intercept"]), 0) - b0,
  bias_slope = vapply(res, function(r) mean(r[, "slope"]), 0) - b1,
  miss_rate = vapply(res, function(r) mean(r[, "miss_rate"]), 0),
  mean_n = vapply(res, function(r) mean(r[, "n_obs"]), 0)
)
print(tab, row.names = FALSE, right = FALSE, digits = 4)
cat("\n读法：响应缺失只依赖 X 时，Y ~ X 的完整记录回归仍无偏；\n")
cat("依赖 Y 本身（MNAR）时，斜率被拉低、截距被压低。\n")
cat("注意：若模型漏掉 X，MAR 也会使边际均值有偏——偏倚取决于分析模型，不只取决于机制。\n\n")

cat("=== 2. 缺失协变量：三种机制下 Y ~ X 完整记录回归 ===\n")
cat("真模型同上；X 的缺失机制不同。重复 1000 次。\n\n")

one_cov <- function(seed, mechanism) {
  set.seed(seed)
  x <- rnorm(n)
  y <- b0 + b1 * x + rnorm(n, 0, sigma)
  if (mechanism == "X only") {
    miss <- x >= 1.0
  } else if (mechanism == "Y only") {
    miss <- y >= 7.0
  } else {
    miss <- x >= 1.0 | y >= 7.0
  }
  fit <- lm(y ~ x, subset = !miss)
  c(intercept = unname(coef(fit)[1]), slope = unname(coef(fit)[2]),
    x_min = min(x[!miss]), x_max = max(x[!miss]), n_obs = sum(!miss))
}
cov_mech <- c("X only", "Y only", "X and Y")
cres <- lapply(seq_along(cov_mech), function(k) {
  t(vapply(seq_len(nrep), function(i) one_cov(20261119 + i, cov_mech[k]), numeric(5)))
})
ctab <- data.frame(
  mechanism = cov_mech,
  intercept = vapply(cres, function(r) mean(r[, "intercept"]), 0),
  slope = vapply(cres, function(r) mean(r[, "slope"]), 0),
  bias_slope = vapply(cres, function(r) mean(r[, "slope"]), 0) - b1,
  mean_xmin = vapply(cres, function(r) mean(r[, "x_min"]), 0),
  mean_xmax = vapply(cres, function(r) mean(r[, "x_max"]), 0),
  mean_n = vapply(cres, function(r) mean(r[, "n_obs"]), 0)
)
print(ctab, row.names = FALSE, right = FALSE, digits = 4)
cat("\n读法：缺失只依赖 X 时，Y|X 的条件关系不变，斜率仍无偏，但 X 的范围变窄、\n")
cat("斜率的标准误变大；缺失依赖 Y 时，完整记录回归有偏（本例斜率被拉低）。\n\n")

cat("=== 3. 哮喘试验：从 MAR 出发的 delta 调整 ===\n")
cat("12 周 FEV1（升）：安慰剂组观测均值 2.05（37/90），低剂量组 2.23（71/90）。\n")
cat("MAR 下差值 = 0.18 升。设 delta = 观测者均值 - 未观测者均值，\n")
cat("则真实组均值 = 观测均值 - (n_miss/n) * delta。\n\n")
mP <- 2.05; mA <- 2.23; nP <- 90; nA <- 90; obsP <- 37; obsA <- 71
fP <- (nP - obsP) / nP; fA <- (nA - obsA) / nA
cat("缺失比例：安慰剂 ", sprintf("%.3f", fP), "，低剂量 ", sprintf("%.3f", fA), "。\n", sep = "")
cat("真实差值 = (mA - fA * deltaA) - (mP - fP * deltaP)\n")
cat("         = 0.18 - ", sprintf("%.3f", fA), " * deltaA + ", sprintf("%.3f", fP), " * deltaP\n\n", sep = "")
grid <- expand.grid(deltaP = c(0, 0.1, 0.2), deltaA = c(0, 0.1, 0.2))
grid$effect <- 0.18 - fA * grid$deltaA + fP * grid$deltaP
grid$change <- grid$effect - 0.18
print(grid, row.names = FALSE, right = FALSE, digits = 3)
cat("\n读法：安慰剂组缺失更多，所以 deltaP 对结论的影响约为 deltaA 的 ",
    sprintf("%.1f", fP / fA), " 倍。\n", sep = "")
cat("delta 不能由观测数据估计；这就是第 10 章敏感性分析的起点。\n")
