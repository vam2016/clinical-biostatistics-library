# ============================================================
# 第 13 讲：因果推断的多重填补
# 教学实现，不是原书代码；模拟数据为教学构造，非原书数据。
# 运行：Rscript code/chapter-13.R
# ============================================================

local_lib <- "/Users/lerist/work/Rlib"
if (dir.exists(local_lib)) .libPaths(c(local_lib, .libPaths()))

set.seed(20261301)

fmt <- function(e, s) sprintf("%.3f (%.3f)", e, s)

rubin <- function(est, se) {
  K <- length(est)
  qbar <- mean(est)
  ubar <- mean(se^2)
  b <- var(est)
  Tv <- ubar + (1 + 1 / K) * b
  c(est = qbar, se = sqrt(Tv))
}

# ------------------------------------------------------------
cat("=== 1. G 公式与 MI 的等价性（连续结局、X 完全观测） ===\n")
cat("教学构造：n = 2000，X ~ N(0,1)，P(Z=1|X) = expit(0.7 X)，\n")
cat("Y = 0.5 + 1.0 Z + 1.5 X + e，e ~ N(0,1)。真实 ATE = 1.000。\n")
cat("目标 E(Y^1)：g 公式用接受治疗者的结局模型对所有人预测；\n")
cat("MI 用同一模型对 Z=0 者填补 Y^1，再取全样本均值（K = 500）。\n\n")

n <- 2000
X <- rnorm(n)
pz <- plogis(0.7 * X)
Z <- rbinom(n, 1, pz)
Y <- 0.5 + 1.0 * Z + 1.5 * X + rnorm(n)
dat <- data.frame(Y = Y, Z = Z, X = X)

f1 <- lm(Y ~ X, data = dat[Z == 1, ])
f0 <- lm(Y ~ X, data = dat[Z == 0, ])
mu1_g <- mean(predict(f1, newdata = data.frame(X = X)))
mu0_g <- mean(predict(f0, newdata = data.frame(X = X)))
ate_g <- mu1_g - mu0_g

K <- 500
mu1_k <- mu0_k <- numeric(K)
b1 <- coef(f1); s1 <- summary(f1)$sigma
b0 <- coef(f0); s0 <- summary(f0)$sigma
for (k in 1:K) {
  Y1 <- Y
  Y1[Z == 0] <- b1[1] + b1[2] * X[Z == 0] + rnorm(sum(Z == 0), 0, s1)
  Y0 <- Y
  Y0[Z == 1] <- b0[1] + b0[2] * X[Z == 1] + rnorm(sum(Z == 1), 0, s0)
  mu1_k[k] <- mean(Y1); mu0_k[k] <- mean(Y0)
}
mu1_mi <- mean(mu1_k); mu0_mi <- mean(mu0_k)
ate_mi <- mu1_mi - mu0_mi

cat(sprintf("天真差：mean(Y|Z=1) - mean(Y|Z=0) = %.4f\n",
            mean(Y[Z == 1]) - mean(Y[Z == 0])))
cat(sprintf("g 公式：E(Y^1) = %.4f，E(Y^0) = %.4f，ATE = %.4f\n",
            mu1_g, mu0_g, ate_g))
cat(sprintf("MI：    E(Y^1) = %.4f，E(Y^0) = %.4f，ATE = %.4f\n",
            mu1_mi, mu0_mi, ate_mi))
cat(sprintf("MI 与 g 公式的差：%.4f（K = 500 的蒙特卡洛误差）\n\n",
            ate_mi - ate_g))

cat("正则链接恒等式核对：治疗组拟合值的均值 = 治疗组 Y 的均值\n")
cat(sprintf("  mean(fitted | Z=1) = %.4f，mean(Y | Z=1) = %.4f\n",
            mean(fitted(f1)), mean(Y[Z == 1])))
cat("这正是 (13.2) 与 (13.3) 相等的关键。\n\n")

# ------------------------------------------------------------
cat("=== 2. 倾向评分 + 混杂因素缺失：填补模型漏掉 Y 的后果 ===\n")
cat("教学构造：n = 3000，X ~ N(0,1)，P(Z=1|X) = expit(0.8 X)，\n")
cat("Y = 1.0 Z + 1.5 X + e。真实 ATE = 1.000。X 以 50% 概率完全随机缺失。\n")
cat("R = 300 次重复，K = 10。方法：完整记录回顾（有 X 者）、\n")
cat("完整记录 IPW（仅用观测到 X 的人）、MI-Z（X ~ Z）、MI-ZY（X ~ Z + Y），\n")
cat("后者在每个填补数据集内拟合倾向评分并做 IPW（Hajek 形式）。\n\n")

n2 <- 3000; R2 <- 300; K2 <- 10
ate2 <- 1.0
res2 <- matrix(NA_real_, R2, 6)  # 点估计与 SE 交错：CR-IPW, MI-Z, MI-ZY
colnames(res2) <- c("cr_e", "cr_s", "mz_e", "mz_s", "mzy_e", "mzy_s")

ipw_ate <- function(z, y, x) {
  f <- glm(z ~ x, family = binomial)
  ps <- fitted(f)
  w <- ifelse(z == 1, 1 / ps, 1 / (1 - ps))
  Xd <- cbind(1, z)
  A <- crossprod(Xd * w, Xd)
  beta <- solve(A, crossprod(Xd * w, y))
  e <- as.vector(y - Xd %*% beta)
  B <- crossprod(Xd * (w^2 * e^2), Xd)
  V <- solve(A, B) %*% solve(A)
  c(est = beta[2], se = sqrt(V[2, 2]))
}

for (r in 1:R2) {
  X2 <- rnorm(n2)
  Z2 <- rbinom(n2, 1, plogis(0.8 * X2))
  Y2 <- 1.0 * Z2 + 1.5 * X2 + rnorm(n2)
  miss <- runif(n2) < 0.5
  Xobs <- X2; Xobs[miss] <- NA

  # 完整记录 IPW
  ok <- !miss
  res2[r, 1:2] <- ipw_ate(Z2[ok], Y2[ok], X2[ok])

  est <- se <- matrix(NA_real_, 2, K2)
  for (k in 1:K2) {
    # MI-Z：X ~ Z
    fit_z <- lm(Xobs ~ Z2)
    Xz <- Xobs
    Xz[miss] <- coef(fit_z)[1] + coef(fit_z)[2] * Z2[miss] +
      rnorm(sum(miss), 0, summary(fit_z)$sigma)
    a <- ipw_ate(Z2, Y2, Xz)
    est[1, k] <- a[1]; se[1, k] <- a[2]
    # MI-ZY：X ~ Z + Y
    fit_zy <- lm(Xobs ~ Z2 + Y2)
    dm <- data.frame(Z2 = Z2[miss], Y2 = Y2[miss])
    Xzy <- Xobs
    Xzy[miss] <- predict(fit_zy, newdata = dm) +
      rnorm(sum(miss), 0, summary(fit_zy)$sigma)
    a <- ipw_ate(Z2, Y2, Xzy)
    est[2, k] <- a[1]; se[2, k] <- a[2]
  }
  res2[r, 3:4] <- rubin(est[1, ], se[1, ])
  res2[r, 5:6] <- rubin(est[2, ], se[2, ])
}

lab2 <- c("完整记录 IPW", "MI-Z（漏掉 Y）", "MI-ZY（含 Y）")
cat(sprintf("%-18s %8s %8s %9s %9s %8s\n", "方法", "均值", "偏倚", "经验SE", "平均SE", "覆盖率"))
for (m in 1:3) {
  e <- res2[, 2 * m - 1]; s <- res2[, 2 * m]
  cat(sprintf("%-18s %8.3f %8.3f %9.3f %9.3f %8.3f\n",
              lab2[m], mean(e), mean(e) - ate2, sd(e), sqrt(mean(s^2)),
              mean(abs(e - ate2) <= 1.96 * s)))
}
cat("\n读法：完整记录 IPW 在 MCAR 下无偏但有效率损失；MI-Z 的填补值只保留\n")
cat("了 X|Z 的边际分布，个体层面的 X 被重新随机化，倾向评分无法再平衡真实 X，\n")
cat("偏倚约 0.5（未调整的天真差约 1.9）；MI-ZY 以 (Z,Y) 为条件，填补值携带结局信息，\n")
cat("在每个填补数据集内恢复条件可交换性，偏倚回到 0 附近。\n")
cat("这正是 Leyrat et al. (2019) 与 13.2.2 节结论的模拟版本：\n")
cat("填补混杂因素必须以观测混杂、Z 和 Y 同时为条件。\n\n")

# ------------------------------------------------------------
cat("=== 3. 主要分层：朴素估计与 MI 估计（模拟练习 4） ===\n")
cat("教学构造：n = 800，X ~ N(0,1)；潜在生存 D0 ~ Bern(expit(-1.2+1.8X))，\n")
cat("D1 ~ Bern(expit(1.0+1.8X))，给定 X 独立；Y0 ~ N(1+1.2X,1)，\n")
cat("Y1 ~ N(2+1.2X,1)。真实总是生存者效应 = 1.000。随机分配 Z（各半）。\n")
cat("R = 300 次重复，K = 20。比较：全数据、朴素（D=1 者中按 Z 比较）、\n")
cat("MI（logistic D ~ Z + X，按 (13.6)）、MI-noX（只用 Z）。\n\n")

n3 <- 800; R3 <- 300; K3 <- 20

res3_all <- lapply(1:R3, function(r) {
  X3 <- rnorm(n3)
  D0 <- rbinom(n3, 1, plogis(-1.2 + 1.8 * X3))
  D1 <- rbinom(n3, 1, plogis(1.0 + 1.8 * X3))
  Y0 <- 1 + 1.2 * X3 + rnorm(n3)
  Y1 <- 2 + 1.2 * X3 + rnorm(n3)
  Z3 <- rbinom(n3, 1, 0.5)
  D <- ifelse(Z3 == 1, D1, D0)
  Y <- ifelse(D == 1, ifelse(Z3 == 1, Y1, Y0), NA_real_)
  alw <- D0 == 1 & D1 == 1
  full_est <- mean(Y1[alw] - Y0[alw])
  full_se <- sd(Y1[alw] - Y0[alw]) / sqrt(sum(alw))
  ok <- D == 1
  nv <- mean(Y[ok & Z3 == 1]) - mean(Y[ok & Z3 == 0])
  nv_se <- sqrt(var(Y[ok & Z3 == 1]) / sum(ok & Z3 == 1) +
                  var(Y[ok & Z3 == 0]) / sum(ok & Z3 == 0))
  mi_fun <- function(withX) {
    est <- se <- numeric(K3)
    for (k in 1:K3) {
      if (withX) {
        fit <- glm(D ~ Z3 + X3, family = binomial)
        a <- MASS::mvrnorm(1, coef(fit), vcov(fit))
        p0 <- plogis(a[1] + a[3] * X3)
        p1 <- plogis(a[1] + a[2] + a[3] * X3)
      } else {
        fit <- glm(D ~ Z3, family = binomial)
        a <- MASS::mvrnorm(1, coef(fit), vcov(fit))
        p0 <- rep(plogis(a[1]), n3)
        p1 <- rep(plogis(a[1] + a[2]), n3)
      }
      D0s <- D0; D1s <- D1
      D0s[Z3 == 1] <- rbinom(sum(Z3 == 1), 1, p0[Z3 == 1])
      D1s[Z3 == 0] <- rbinom(sum(Z3 == 0), 1, p1[Z3 == 0])
      s1 <- Z3 == 1 & D0s == 1 & D1 == 1
      s0 <- Z3 == 0 & D0 == 1 & D1s == 1
      est[k] <- mean(Y[s1]) - mean(Y[s0])
      se[k] <- sqrt(var(Y[s1]) / sum(s1) + var(Y[s0]) / sum(s0))
    }
    rubin(est, se)
  }
  mi <- mi_fun(TRUE); nox <- mi_fun(FALSE)
  c(full_est, full_se, nv, nv_se, mi, nox)
})

res3 <- do.call(rbind, res3_all)
lab3 <- c("全数据（不可得）", "朴素（仅 D=1）", "MI：D ~ Z + X", "MI：D ~ Z（无 X）")
cat(sprintf("%-20s %8s %8s %9s %8s\n", "方法", "均值", "偏倚", "经验SE", "覆盖率"))
truth3 <- 1.0
for (m in 1:4) {
  e <- res3[, 2 * m - 1]; s <- res3[, 2 * m]
  cat(sprintf("%-20s %8.3f %8.3f %9.3f %8.3f\n",
              lab3[m], mean(e), mean(e) - truth3, sd(e),
              mean(abs(e - truth3) <= 1.96 * s)))
}
cat("\n读法：朴素比较只用到 D=1 的人，但两种治疗下存活下来的人群在 X 上不同，\n")
cat("偏倚很大；MI 用 X 填补未被观测的 D^{1-Z}，(13.6) 的加权差回到真值附近；\n")
cat("去掉 X 后（仅 D ~ Z），D0 与 D1 的跨世界独立假定退化为无条件独立，\n")
cat("填补模型无法区分不同 X 的个体，偏倚重新出现——与练习 4(g) 一致。\n\n")

# ------------------------------------------------------------
cat("=== 4. 工具变量：ITT、接受治疗者比较与 IV 比率 ===\n")
cat("教学构造：n = 2000，Z 随机分配；依从类型依赖 X：\n")
cat("P(总是接受|X) = expit(-1.5+0.8X)，P(从不接受|X) = expit(-1.2-0.5X)，\n")
cat("其余为依从者。Y = 0.5 + 1.0 D + 1.5 X + e。真实 CACE = 1.000。\n")
cat("R = 1000 次重复；另做一个依从者仅约 11% 的弱工具变量设定。\n\n")

gen_iv <- function(n, a1, b1) {
  X <- rnorm(n)
  pa <- plogis(a1[1] + a1[2] * X)
  pn <- plogis(b1[1] + b1[2] * X)
  u <- runif(n)
  type <- ifelse(u < pa, "always", ifelse(u < pa + pn, "never", "adherer"))
  Z <- rbinom(n, 1, 0.5)
  D <- ifelse(type == "always", 1, ifelse(type == "never", 0, Z))
  Y <- 0.5 + 1.0 * D + 1.5 * X + rnorm(n)
  data.frame(X = X, Z = Z, D = D, Y = Y, type = type)
}

run_iv <- function(R, a1, b1) {
  out <- matrix(NA_real_, R, 3)
  for (r in 1:R) {
    d <- gen_iv(2000, a1, b1)
    itt <- mean(d$Y[d$Z == 1]) - mean(d$Y[d$Z == 0])
    nv <- mean(d$Y[d$D == 1]) - mean(d$Y[d$D == 0])
    den <- mean(d$D[d$Z == 1]) - mean(d$D[d$Z == 0])
    out[r, ] <- c(itt, nv, itt / den)
  }
  colnames(out) <- c("ITT", "naive", "IV")
  out
}

iv1 <- run_iv(1000, c(-1.5, 0.8), c(-1.2, -0.5))
cat("设定 A：常规依从比例（真实 ITT ≈ 0.55 = 依从者比例，CACE = 1）\n")
cat(sprintf("%-8s %8s %9s %10s %10s\n", "方法", "均值", "经验SD", "2.5%", "97.5%"))
for (j in 1:3) {
  e <- iv1[, j]
  cat(sprintf("%-8s %8.3f %9.3f %10.3f %10.3f\n",
              colnames(iv1)[j], mean(e), sd(e),
              quantile(e, 0.025), quantile(e, 0.975)))
}
cat(sprintf("平均依从者比例（分母）：%.3f\n\n",
            mean(replicate(200, {
              d <- gen_iv(2000, c(-1.5, 0.8), c(-1.2, -0.5))
              mean(d$D[d$Z == 1]) - mean(d$D[d$Z == 0])
            }))))

iv2 <- run_iv(1000, c(-0.3, 0.7), c(-0.2, -0.5))
cat("设定 B：依从者很少（弱工具变量；真实 ITT ≈ 0.11，CACE 仍为 1）\n")
cat(sprintf("%-8s %8s %9s %10s %10s\n", "方法", "均值", "经验SD", "2.5%", "97.5%"))
for (j in 1:3) {
  e <- iv2[, j]
  cat(sprintf("%-8s %8.3f %9.3f %10.3f %10.3f\n",
              colnames(iv2)[j], mean(e), sd(e),
              quantile(e, 0.025), quantile(e, 0.975)))
}
cat(sprintf("平均依从者比例（分母）：%.3f\n\n",
            mean(replicate(200, {
              d <- gen_iv(2000, c(-0.3, 0.7), c(-0.2, -0.5))
              mean(d$D[d$Z == 1]) - mean(d$D[d$Z == 0])
            }))))

cat("读法：ITT 估计的是『分配』的效应。设定 A 的依从者比例约 0.55，\n")
cat("CACE = 1 被稀释成 ITT 约 0.55；设定 B 的依从者比例约 0.11，ITT 约 0.11。\n")
cat("按实际接受治疗比较（naive）受未测量混杂影响，偏到 1.6–1.8。\n")
cat("IV 比率 = ITT / 依从者比例，两个设定下均值都回到 1 附近；\n")
cat("但设定 B 的经验 SD 从 0.15 涨到 0.70，2.5%–97.5% 分位宽度从 0.58 涨到 2.81——\n")
cat("弱工具变量（小依从层）下标准 IV 极不稳定：Imbens and Rubin (1997) 正是据此\n")
cat("提出改用参数化 CACE 估计。\n")
