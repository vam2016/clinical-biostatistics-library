# ============================================================
# 第 09 讲：多水平多重填补
# 教学实现，不是原书代码；模拟数据为教学构造，非原书数据。
# 运行：Rscript code/chapter-09.R
# ============================================================

local_lib <- "/Users/lerist/work/Rlib"
if (dir.exists(local_lib)) .libPaths(c(local_lib, .libPaths()))

suppressMessages({
  library(MASS)
  library(lme4)
  library(mice)
  library(jomo)
})

rubin <- function(est, se) {
  K <- nrow(est)
  qbar <- colMeans(est)
  ubar <- colMeans(se^2)
  b <- apply(est, 2, var)
  Tv <- ubar + (1 + 1 / K) * b
  cbind(est = qbar, se = sqrt(Tv))
}

# ------------------------------------------------------------
cat("=== 1. 忽略多水平结构的代价：单水平 MI vs 多水平 MI ===\n")
cat("真值：y1 = 1 + 0.5 x + u1 + e1，y2 = 0.5 + 0.7 x + u2 + e2；\n")
cat("(u1,u2) ~ N(0, [[1.0,0.4],[0.4,0.6]])，(e1,e2) ~ N(0, [[1,0.5],[0.5,1]])；\n")
cat("J = 40 个簇、每簇 20 人；y1 按 logit(-1+0.8(y2-mean)) 缺失（约 30%，MAR）。\n")
cat("K = 10 次填补；实质模型 y1 ~ x + (1|cluster)。\n\n")

set.seed(20261126)
J <- 40; nj <- 20; n <- J * nj
cl <- rep(1:J, each = nj)
x <- rep(rbinom(J, 1, 0.5), each = nj)
u <- mvrnorm(J, c(0, 0), matrix(c(1.0, 0.4, 0.4, 0.6), 2))
e <- mvrnorm(n, c(0, 0), matrix(c(1, 0.5, 0.5, 1), 2))
y1 <- 1 + 0.5 * x + u[cl, 1] + e[, 1]
y2 <- 0.5 + 0.7 * x + u[cl, 2] + e[, 2]
p <- plogis(-1 + 0.8 * (y2 - mean(y2)))
y1m <- y1
y1m[runif(n) < p] <- NA
dat <- data.frame(y1 = y1m, y2 = y2, x = x, cl = cl)
dat_full <- data.frame(y1 = y1, y2 = y2, x = x, cl = cl)
cat("缺失比例：", round(mean(is.na(y1m)), 3), "\n\n")

fit_lmm <- function(d) lmer(y1 ~ x + (1 | cl), data = d, REML = TRUE)
summ <- function(f) {
  vc <- as.data.frame(VarCorr(f))$vcov
  c(fixef(f), sqrt(diag(vcov(f))), vc)
}

# 完整数据
f_full <- fit_lmm(dat_full)
cr <- fit_lmm(dat[complete.cases(dat), ])
cat("完整数据：beta0 =", round(fixef(f_full)[1], 3),
    "，beta1 =", round(fixef(f_full)[2], 3),
    "；sigma_u^2 =", round(as.data.frame(VarCorr(f_full))$vcov[1], 3),
    "，sigma_e^2 =", round(as.data.frame(VarCorr(f_full))$vcov[2], 3), "\n")
cat("完整记录：beta0 =", round(fixef(cr)[1], 3),
    "，beta1 =", round(fixef(cr)[2], 3),
    "；sigma_u^2 =", round(as.data.frame(VarCorr(cr))$vcov[1], 3),
    "，sigma_e^2 =", round(as.data.frame(VarCorr(cr))$vcov[2], 3), "\n\n")

# 单水平 MI
K <- 10
imp <- mice(dat[, c("y1", "y2", "x", "cl")], m = K, maxit = 5,
            method = c(y1 = "norm", y2 = "", x = "", cl = ""), printFlag = FALSE)
fits1 <- lapply(1:K, function(k) fit_lmm(complete(imp, k)))
A1 <- t(sapply(fits1, summ))
r1 <- rubin(A1[, 1:2], A1[, 3:4])

# 多水平 MI（jomo）
res <- jomo(Y = dat[, c("y1", "y2")], X = data.frame(x = dat$x),
            Z = data.frame(one = rep(1, n)), clus = dat$cl,
            nburn = 500, nbetween = 200, nimp = K, output = 0)
fits2 <- lapply(1:K, function(k) {
  d <- res[res$Imputation == k, c("y1", "y2", "x")]
  d$cl <- dat$cl
  fit_lmm(d)
})
A2 <- t(sapply(fits2, summ))
r2 <- rubin(A2[, 1:2], A2[, 3:4])

cat("方法             beta0(SE)        beta1(SE)      sigma_u^2   sigma_e^2\n")
cat(sprintf("完整记录      %.3f (%.3f)   %.3f (%.3f)   %.3f      %.3f\n",
            fixef(cr)[1], sqrt(vcov(cr)[1, 1]), fixef(cr)[2], sqrt(vcov(cr)[2, 2]),
            as.data.frame(VarCorr(cr))$vcov[1], as.data.frame(VarCorr(cr))$vcov[2]))
cat(sprintf("单水平 MI     %.3f (%.3f)   %.3f (%.3f)   %.3f      %.3f\n",
            r1[1, 1], r1[1, 2], r1[2, 1], r1[2, 2],
            mean(A1[, 5]), mean(A1[, 6])))
cat(sprintf("多水平 MI     %.3f (%.3f)   %.3f (%.3f)   %.3f      %.3f\n",
            r2[1, 1], r2[1, 2], r2[2, 1], r2[2, 2],
            mean(A2[, 5]), mean(A2[, 6])))
cat("\n读法：单水平 MI 把簇间方差填进簇内，sigma_u^2 明显低估、\n")
cat("sigma_e^2 明显高估；多水平 MI 的方差分量接近完整数据。\n")
cat("固定效应点估计的差异取决于缺失机制与群内/群间信息比例，\n")
cat("但标准误的结构性错误是确定的：群间效应（截距）的 SE 偏小，\n")
cat("群内效应（斜率）的 SE 偏大。\n\n")
