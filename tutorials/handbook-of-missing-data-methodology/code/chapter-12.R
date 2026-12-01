# 第 12 章 R 复算：多重填补的视角与历史
# 教学实现，不是原书代码。所有模拟与数值均为教学构造，非原书数据。
# 本章使用 R 4.6.0 + mice 3.19.0；不依赖 Stata/SAS。
.libPaths(c("/Users/lerist/work/Rlib", .libPaths()))
set.seed(2026)
suppressMessages(library(mice))

# 通用：最小二乘（返回系数、XtX、残差方差）
ols <- function(y, X) {
  XtX <- crossprod(X)
  b <- as.vector(solve(XtX, crossprod(X, y)))
  r <- y - X %*% b
  p <- ncol(X); n <- nrow(X)
  list(b = b, XtX = XtX, s2 = sum(r^2) / (n - p), p = p, n = n)
}

# 通用：Rubin 规则合并（式 (12.1)、(12.2)、(12.10)）
pool_rub <- function(ests, ses, m) {
  qbar <- mean(ests)
  Vbar <- mean(ses^2)
  B <- var(ests)
  Tvar <- Vbar + (1 + 1/m) * B
  r <- if (B > 0) (1 + 1/m) * B / Vbar else 0
  nu <- if (B > 0) (m - 1) * (1 + 1/r)^2 else Inf
  c(qbar = qbar, se = sqrt(Tvar), Vbar = Vbar, B = B,
    riv = r, df = nu)
}

cat("== 1. 抗体/年龄 ANCOVA 的模拟版本（对应 12.1.3 的结构） ==\n")
# 教学构造：N=600，两组（1=M，0=E）。E 组年龄偏大：
# age ~ N(44 - 8*grp, 12)；结局 y = 5.2 - 0.25*grp + 0.03*age + N(0, 0.55)。
# 年龄使粗略组间差被放大（与书中例子的结构一致）。
# 50% 的年龄缺失，缺失机制 MAR：logit P(R=1|y,grp) 校准到 0.5。
N <- 600
grp <- rbinom(N, 1, 0.45)
age <- pmax(rnorm(N, 44 - 8 * grp, 12), 1)
y <- 5.2 - 0.25 * grp + 0.03 * age + rnorm(N, 0, 0.55)
a0 <- uniroot(function(a) mean(plogis(a + 0.7 * y + 0.3 * grp)) - 0.5,
              c(-20, 20))$root
R <- rbinom(N, 1, plogis(a0 + 0.7 * y + 0.3 * grp))
age_obs <- age; age_obs[R == 0] <- NA
cat(sprintf("年龄观测比例：%.3f（缺失 %d 人）\n", mean(R), sum(R == 0)))

fit_crude <- lm(y ~ grp)
fit_full <- lm(y ~ grp + age)
fit_cc <- lm(y ~ grp + age_obs)
cat(sprintf("\n未调整组间差：%.4f (SE %.4f)；调整后真值 -0.25\n",
            coef(fit_crude)[2], summary(fit_crude)$coefficients[2, 2]))
cat("完整数据与完整病例（组别系数即调整后组间差，真值 -0.25）：\n")
cat(sprintf("%-10s %10s %10s %10s %10s\n", "方法", "组别", "SE", "年龄", "SE"))
show2 <- function(nm, fit) {
  cf <- summary(fit)$coefficients
  cat(sprintf("%-10s %10.4f %10.4f %10.4f %10.4f\n",
              nm, cf[2, 1], cf[2, 2], cf[3, 1], cf[3, 2]))
}
show2("完整数据", fit_full)
show2("完整病例", fit_cc)
cat("说明：完整病例的组别系数被年龄缺失拉向 0（负偏），因为 y 越大越容易缺年龄。\n")

# 多重填补：m=100，年龄用 norm（贝叶斯线性回归）填补，预测变量为 y 与 grp。
d <- data.frame(y = y, grp = grp, age = age_obs)
imp <- mice(d, m = 100, method = "norm", printFlag = FALSE, seed = 2026)
fit_mi <- with(imp, lm(y ~ grp + age))
pool_mi <- pool(fit_mi)
p_g <- pool_mi$pooled[2, ]; p_a <- pool_mi$pooled[3, ]
cat(sprintf("多重填补 m=100：组别 %.4f (SE %.4f)；年龄 %.4f (SE %.4f)\n",
            p_g$estimate, sqrt(p_g$t), p_a$estimate, sqrt(p_a$t)))

cat("\nRubin 分解与诊断（式 (12.2)、(12.10)-(12.12)）：\n")
cat(sprintf("%-6s %10s %10s %10s %8s %8s %8s %8s\n",
            "参数", "Ubar", "B", "T", "r_m", "gamma", "df(12.10)", "df(mice)"))
for (i in 2:3) {
  p <- pool_mi$pooled[i, ]
  rm <- (1 + 1/100) * p$b / p$ubar
  nu <- 99 * (1 + 1/rm)^2
  cat(sprintf("%-6s %10.6f %10.6f %10.6f %8.4f %8.4f %8.2f %8.2f\n",
              c("组别", "年龄")[i - 1], p$ubar, p$b, p$t,
              rm, p$lambda, nu, p$df))
}
cat("说明：r_m 是相对方差增量，gamma_m 是缺失信息比例；mice 的 df 列是\n")
cat("      Barnard-Rubin (1999) 自由度，与式 (12.10) 的 Rubin 自由度略有差别。\n")

# 相对效率随 m 的变化（式 (12.2) 的推论）
lam <- p_g$lambda
cat(sprintf("\n以组别系数为例（gamma_m = %.4f），相对效率 (1+gamma/m)^{-1}：\n", lam))
for (m in c(2, 5, 10, 20, 50, 100)) {
  cat(sprintf("  m=%3d  %.4f\n", m, 1 / (1 + lam / m)))
}

cat("\n== 2. 若缺失的是分组变量本身（对应 12.2.4 的分组指示变量例子） ==\n")
# 教学构造：同一批年龄与分组，结局改为 y2 = 4.0 + 0.5*grp + 0.05*age + N(0,0.8)；
# 50% 的分组指示变量 MCAR 缺失，年龄与结局完全观测。
# 填补模型：G ~ y2 + age（logistic）；分析模型：y2 ~ G + age。
y2 <- 4.0 + 0.5 * grp + 0.05 * age + rnorm(N, 0, 0.8)
Rg <- rbinom(N, 1, 0.5)
G_obs <- factor(grp); G_obs[Rg == 0] <- NA
cat(sprintf("分组观测比例：%.3f\n", mean(Rg)))
fit_cc2 <- lm(y2 ~ G_obs + age)
d2 <- data.frame(y2 = y2, G = G_obs, age = age)
imp2 <- mice(d2, m = 100, method = c(y2 = "", G = "logreg", age = ""),
             printFlag = FALSE, seed = 2026)
fit_mi2 <- with(imp2, lm(y2 ~ G + age))
pool_mi2 <- pool(fit_mi2)
p2 <- pool_mi2$pooled[2, ]
cat(sprintf("完整病例：组别 %.4f (SE %.4f)\n",
            coef(fit_cc2)[2], summary(fit_cc2)$coefficients[2, 2]))
cat(sprintf("多重填补：组别 %.4f (SE %.4f)；r_m %.4f；gamma_m %.4f\n",
            p2$estimate, sqrt(p2$t),
            (1 + 1/100) * p2$b / p2$ubar, p2$lambda))
cat("说明：把分组指示变量当作被填补变量、用结局和年龄去预测它，\n")
cat("      MI 估计与完整病例非常接近，r_m 约 1.1、gamma_m 约 0.53\n")
cat("      （原书对应例子为 0.88 与 0.48，同一量级），说明此时\n")
cat("      多重填补几乎不能恢复信息：缺失的正是暴露本身。\n")

cat("\n== 3. 适当填补的重复抽样性质：自写贝叶斯填补 + Rubin 规则 ==\n")
# 教学构造：N=800 的中等样本版本。50% 年龄缺失（MAR，依赖 y 与 grp）。
# 按 12.3.1 的四步显式实现：拟合 -> 抽 sigma^2 -> 抽回归系数 -> 抽缺失值。
# 三种做法：
#   proper   抽参数并加残差（贝叶斯填补，式 (12.9) 的近似）
#   fixed    参数固定在 MLE，只加残差（忽略参数不确定性）
#   condmean 抽参数但不加残差（回归均值填补，确定性填补）
N2 <- 800
beta_g <- -0.25
sim_one <- function() {
  g <- rbinom(N2, 1, 0.45)
  ag <- pmax(rnorm(N2, 44 - 8 * g, 12), 1)
  yy <- 5.2 + beta_g * g + 0.03 * ag + rnorm(N2, 0, 0.55)
  aa <- uniroot(function(a) mean(plogis(a + 0.4 * yy + 0.3 * g)) - 0.5,
                c(-20, 20))$root
  rr <- rbinom(N2, 1, plogis(aa + 0.4 * yy + 0.3 * g))
  ao <- ag; ao[rr == 0] <- NA
  list(y = yy, g = g, age = ao)
}

imp_draw <- function(dat, mode = c("proper", "fixed", "condmean")) {
  mode <- match.arg(mode)
  obs <- !is.na(dat$age)
  Z <- cbind(1, dat$y, dat$g)
  fit <- ols(dat$age[obs], Z[obs, , drop = FALSE])
  if (mode == "fixed") {
    s2s <- fit$s2
    gs <- fit$b
  } else {
    s2s <- fit$s2 * (fit$n - fit$p) / rchisq(1, fit$n - fit$p)
    gs <- fit$b + drop(chol(s2s * solve(fit$XtX)) %*% rnorm(fit$p))
  }
  Z1 <- Z[!obs, , drop = FALSE]
  mu <- drop(Z1 %*% gs)
  val <- if (mode == "condmean") mu else mu + rnorm(nrow(Z1), 0, sqrt(s2s))
  age_filled <- dat$age; age_filled[!obs] <- val
  age_filled
}

fit_analysis <- function(dat, age_filled) {
  X <- cbind(1, dat$g, age_filled)
  fit <- ols(dat$y, X)
  list(est = fit$b[2], se = sqrt(fit$s2 * solve(fit$XtX)[2, 2]))
}

run_rep <- function(dat, m, mode) {
  ests <- ses <- numeric(m)
  for (k in 1:m) {
    af <- imp_draw(dat, mode)
    f <- fit_analysis(dat, af)
    ests[k] <- f$est; ses[k] <- f$se
  }
  pool_rub(ests, ses, m)
}

reps <- 300
schemes <- list(list(mode = "proper", m = 2), list(mode = "proper", m = 5),
                list(mode = "proper", m = 20), list(mode = "fixed", m = 20),
                list(mode = "condmean", m = 20))
labels <- c("proper m=2", "proper m=5", "proper m=20",
            "fixed m=20", "condmean m=20")
res <- array(NA, dim = c(reps, 5, length(schemes)),
             dimnames = list(NULL, c("est", "se", "lo", "hi", "df"), labels))
set.seed(1212)
for (r in 1:reps) {
  dat <- sim_one()
  for (j in seq_along(schemes)) {
    pr <- run_rep(dat, schemes[[j]]$m, schemes[[j]]$mode)
    lo <- pr["qbar"] - qt(0.975, pr["df"]) * pr["se"]
    hi <- pr["qbar"] + qt(0.975, pr["df"]) * pr["se"]
    res[r, , labels[j]] <- c(pr["qbar"], pr["se"], lo, hi, pr["df"])
  }
}
cat(sprintf("重复次数 %d，真值 %.2f；95%% 区间的覆盖率：\n", reps, beta_g))
cat(sprintf("%-16s %10s %10s %10s %10s\n",
            "方案", "均值估计", "平均SE", "经验SD", "覆盖率"))
for (j in seq_along(labels)) {
  m <- res[, , labels[j]]
  cover <- mean(m[, "lo"] <= beta_g & beta_g <= m[, "hi"])
  cat(sprintf("%-16s %10.4f %10.4f %10.4f %10.3f\n",
              labels[j], mean(m[, "est"]), mean(m[, "se"]),
              sd(m[, "est"]), cover))
}
cat("说明：proper 的覆盖率接近 0.95；回归均值填补（condmean）把估计拉向 0、\n")
cat("      区间偏窄，覆盖率明显不足（0.69）。fixed 的覆盖率略低于名义\n")
cat("      水平（0.93），因为它没有把参数不确定性计入填补间方差。\n")
cat("      proper 的定义是重复抽样性质，而不是某一次模拟看起来没问题。\n")
