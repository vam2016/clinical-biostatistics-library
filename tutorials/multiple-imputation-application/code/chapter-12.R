# ============================================================
# 第 12 讲：加权多重填补
# 教学实现，不是原书代码；模拟数据为教学构造，非原书数据。
# 运行：Rscript code/chapter-12.R
# ============================================================

local_lib <- "/Users/lerist/work/Rlib"
if (dir.exists(local_lib)) .libPaths(c(local_lib, .libPaths()))

set.seed(20261202)

rubin <- function(est, se) {
  K <- length(est)
  qbar <- mean(est)
  ubar <- mean(se^2)
  b <- var(est)
  Tv <- ubar + (1 + 1 / K) * b
  c(est = qbar, se = sqrt(Tv))
}

fmt <- function(e, s) sprintf("%.3f (%.3f)", e, s)

# ------------------------------------------------------------
cat("=== 1. 设计权重改变估计目标：加权 vs 不加权 ===\n")
cat("教学构造（仿原书练习 2）：4 层，每层 40 人，共 n = 160；\n")
cat("X ~ N(0, 2)；Y = j X + e，第 j 层斜率 beta_j = j，e ~ N(0,1)；\n")
cat("层权重 w = (2, 1.6, 1.3, 1)。实质模型为 Y = alpha0 + alpha1 X。\n")
cat("加权估计目标是 sum(w_j beta_j)/sum(w_j)，不是 beta_j 的简单平均。\n\n")

J <- 4; nj <- 40; n <- J * nj
stratum <- rep(1:J, each = nj)
wt <- rep(c(2, 1.6, 1.3, 1), each = nj)
X <- rnorm(n, 0, sqrt(2))
Y <- stratum * X + rnorm(n)
dat <- data.frame(Y = Y, X = X, wt = wt, stratum = stratum)

alpha1_true <- sum(c(2, 1.6, 1.3, 1) * (1:4)) / sum(c(2, 1.6, 1.3, 1))
cat(sprintf("真实加权斜率 alpha1 = sum(w_j j)/sum(w_j) = %.4f\n", alpha1_true))
cat(sprintf("不加权斜率 beta_j 的简单平均 = %.4f\n\n", mean(1:4)))

f_un <- lm(Y ~ X, data = dat)
f_w <- lm(Y ~ X, weights = wt, data = dat)
cat(sprintf("%-28s %s\n", "不加权回归 Y ~ X",
            fmt(coef(f_un)["X"], summary(f_un)$coefficients["X", 2])))
cat(sprintf("%-28s %s\n", "加权回归 Y ~ X（权重 wt）",
            fmt(coef(f_w)["X"], summary(f_w)$coefficients["X", 2])))
cat("\n读法：不加权回归的期望是层斜率的等权平均 2.5；加权回归的期望是\n")
cat("总体加权目标 2.22。本次实现的估计为 2.341 与 2.114，两个 95% CI 都覆盖\n")
cat("各自的期望值。二者都不是「错误」，但回答的是不同问题；若目标是总体\n")
cat("加权参数却用不加权估计，长期偏倚约 0.28。\n\n")

# ------------------------------------------------------------
cat("=== 2. 权重依赖的条目缺失：六种方法比较 ===\n")
cat("改用 10 层、每层 40 人（n = 400），权重 w_j = 11 - j（10, 9, ..., 1），\n")
cat("beta_j = j；X ~ N(0,2)；Y = j X + e。真实加权 alpha1 = 220/55 = 4.000，\n")
cat("不加权平均 = 5.500。X 的缺失概率 p_miss,j = 2 w_j / 55（给定层为 MAR），\n")
cat("即高权重层缺失更多。K = 20 次填补，R = 200 次重复。方法：\n")
cat("完整记录；MI-noW（X ~ Y）；MI-W（X ~ Y + wt）；MI-xW（X ~ Y * wt）；\n")
cat("MI-S（层内 X ~ Y）；MLMI-Hom（jomo1rancon，层为第二水平）。\n\n")

library(jomo)

J2 <- 10; nj2 <- 40; n2 <- J2 * nj2
stratum2 <- rep(1:J2, each = nj2)
wt2 <- rep(11 - (1:J2), each = nj2)
alpha1_true2 <- sum((11 - (1:J2)) * (1:J2)) / sum(11 - (1:J2))
cat(sprintf("核对：真实加权 alpha1 = %.4f，不加权平均 = %.4f\n\n",
            alpha1_true2, mean(1:J2)))

gen_data <- function() {
  X <- rnorm(n2, 0, sqrt(2))
  Y <- stratum2 * X + rnorm(n2)
  p <- 2 * wt2 / sum(11 - (1:J2))
  X[runif(n2) < p] <- NA
  data.frame(Y = Y, X = X, wt = wt2, stratum = stratum2)
}

analyze <- function(x, d) {
  f <- lm(d$Y ~ x, weights = d$wt)
  c(coef(f)[2], summary(f)$coefficients[2, 2])
}

complete_norm <- function(d, rhs, K) {
  obs <- !is.na(d$X)
  f <- lm(as.formula(paste("X ~", rhs)), data = d[obs, ])
  bhat <- coef(f); s2 <- summary(f)$sigma^2
  p <- length(bhat); nobs <- sum(obs)
  Xm <- model.matrix(as.formula(paste("~", rhs)), data = d[!obs, ])
  out <- matrix(NA_real_, nrow(d), K)
  out[obs, ] <- d$X[obs]
  for (k in 1:K) {
    s2k <- s2 * (nobs - p) / rchisq(1, nobs - p)
    bk <- MASS::mvrnorm(1, bhat, s2k * solve(crossprod(model.matrix(f))))
    out[!obs, k] <- as.vector(Xm %*% bk) + rnorm(nrow(Xm), 0, sqrt(s2k))
  }
  out
}

complete_stratum <- function(d, K) {
  out <- matrix(NA_real_, nrow(d), K)
  for (j in sort(unique(d$stratum))) {
    idx <- d$stratum == j
    sub <- d[idx, ]
    if (all(!is.na(sub$X))) {
      out[idx, ] <- sub$X
    } else {
      out[idx, ] <- complete_norm(sub, "Y", K)
    }
  }
  out
}

one_rep <- function(K = 20) {
  d <- gen_data()
  est <- se <- matrix(NA_real_, 6, K)
  # 完整记录
  obs <- !is.na(d$X)
  f <- lm(Y ~ X, data = d[obs, ], weights = wt)
  cr_est <- coef(f)["X"]; cr_se <- summary(f)$coefficients["X", 2]
  # 各种 MI
  mats <- list(
    complete_norm(d, "Y", K),
    complete_norm(d, "Y + wt", K),
    complete_norm(d, "Y * wt", K),
    complete_stratum(d, K)
  )
  for (m in 1:4) {
    for (k in 1:K) {
      a <- analyze(mats[[m]][, k], d)
      est[m, k] <- a[1]; se[m, k] <- a[2]
    }
  }
  # MLMI-Hom：jomo1rancon
  jm <- jomo1rancon(Y = data.frame(X = d$X, Y = d$Y),
                    X = data.frame(wt = d$wt),
                    clus = data.frame(clus = d$stratum),
                    nburn = 100, nbetween = 50, nimp = K, output = 0)
  for (k in 1:K) {
    dd <- jm[jm$Imputation == k, ]
    a <- analyze(dd$X, d)
    est[5, k] <- a[1]; se[5, k] <- a[2]
  }
  c(cr_est, cr_se,
    rubin(est[1, ], se[1, ]),
    rubin(est[2, ], se[2, ]),
    rubin(est[3, ], se[3, ]),
    rubin(est[4, ], se[4, ]),
    rubin(est[5, ], se[5, ]))
}

R <- 200
res <- do.call(rbind, replicate(R, one_rep(), simplify = FALSE))
methods <- c("完整记录", "MI-noW", "MI-W", "MI-xW", "MI-S", "MLMI-Hom")
cat(sprintf("%-12s %8s %8s %9s %9s %8s\n", "方法", "均值", "偏倚", "经验SE", "平均MI SE", "覆盖率"))
for (m in 1:6) {
  e <- res[, 2 * m - 1]; s <- res[, 2 * m]
  cat(sprintf("%-12s %8.3f %8.3f %9.3f %9.3f %8.3f\n",
              methods[m], mean(e), mean(e) - alpha1_true2, sd(e),
              sqrt(mean(s^2)),
              mean(abs(e - alpha1_true2) <= 1.96 * s)))
}
cat("\n读法：完整记录与 MI-noW 的偏倚约 0.27，覆盖率只有 0.57–0.58；\n")
cat("前者丢掉了缺失层的信息，后者的填补模型不含权重。\n")
cat("MI-W 把权重作为线性项，但 X|Y 与权重的关系是非线性的，偏倚几乎不变；\n")
cat("MI-xW 加入权重×Y 交互后降到约 0.22，仍不够。\n")
cat("MI-S 在层内填补，偏倚 −0.05，是唯一接近无偏的方法；\n")
cat("但层内样本小、缺失多，MI SE 偏低，覆盖率 0.88 仍不足。\n")
cat("MLMI-Hom 用共同协方差与随机截距，无法容纳层间斜率差异，\n")
cat("偏倚 0.24、覆盖率 0.62——这正是原书主张 MLMI-Het/MLMI-SMC 的原因。\n\n")

# ------------------------------------------------------------
cat("=== 3. jomo 多水平填补的实跑细节（单个数据集） ===\n")
cat("同一生成机制，取一个数据集，K = 20，展示 jomo1rancon 的输出结构。\n\n")

set.seed(99)
d <- gen_data()
jm <- jomo1rancon(Y = data.frame(X = d$X, Y = d$Y),
                  X = data.frame(wt = d$wt),
                  clus = data.frame(clus = d$stratum),
                  nburn = 100, nbetween = 50, nimp = 20, output = 0)
cat("jomo 返回数据框：行数 =", nrow(jm), "，Imputation 取值：",
    paste(sort(unique(jm$Imputation)), collapse = " "), "\n")
cat("其中 Imputation = 0 是原始数据（含缺失），1–20 是 20 份填补数据。\n")
cat("第 1 份填补中前 5 个缺失 X 的填补值：\n")
cat(sprintf("  %.3f", head(jm$X[jm$Imputation == 1 & is.na(d$X)], 5)), "\n")
est <- se <- numeric(20)
for (k in 1:20) {
  dd <- jm[jm$Imputation == k, ]
  a <- analyze(dd$X, d)
  est[k] <- a[1]; se[k] <- a[2]
}
ans <- rubin(est, se)
cat(sprintf("\nMLMI-Hom：alpha1 = %.3f (%.3f)\n", ans["est"], ans["se"]))
ms <- complete_stratum(d, 20)
est_s <- se_s <- numeric(20)
for (k in 1:20) {
  a <- analyze(ms[, k], d)
  est_s[k] <- a[1]; se_s[k] <- a[2]
}
ans_s <- rubin(est_s, se_s)
cat(sprintf("层内 MI-S：alpha1 = %.3f (%.3f)\n", ans_s["est"], ans_s["se"]))
cat("\n读法：jomo1rancon 对应 MLMI-Hom（各层共同的第一水平协方差矩阵）；\n")
cat("本机 jomo 的 meth = \"random\"（MLMI-Het）接口在 R 4.6.0 下崩溃，\n")
cat("因此本讲没有实跑 MLMI-Het，只在正文中给出其模型 (12.14)。\n")
cat("实务上若 MLMI-Het 可用，按原书表 12.1 它通常比 MLMI-Hom 更稳。\n")
