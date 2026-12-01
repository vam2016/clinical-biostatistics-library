# ============================================================
# 第 14 讲：在实践中使用多重填补（含附录 C）
# 教学实现，不是原书代码；模拟数据为教学构造，非原书数据。
# 运行：Rscript code/chapter-14.R
# ============================================================

local_lib <- "/Users/lerist/work/Rlib"
if (dir.exists(local_lib)) .libPaths(c(local_lib, .libPaths()))

set.seed(20261401)

fmt <- function(e, s) sprintf("%.3f (%.3f)", e, s)

# ------------------------------------------------------------
cat("=== 1. 缺失模式、完整记录与一次完整的 mice 分析 ===\n")
cat("教学构造：n = 500，X1 ~ N(0,1)，X2 = 0.6 X1 + e，X3 = 0.5 X1 - 0.3 X2 + e，\n")
cat("Y = 1 + 0.8 X1 + 0.6 X2 - 0.4 X3 + e。\n")
cat("X2 的缺失依赖 X1（MAR），X3 的缺失依赖 Y（MAR），Y 自身缺失 10%。\n")
cat("用 mice 做 m = 20 次 FCS 填补，实质模型 Y ~ X1 + X2 + X3。\n\n")

suppressMessages(library(mice))

n <- 500
X1 <- rnorm(n)
X2 <- 0.6 * X1 + rnorm(n)
X3 <- 0.5 * X1 - 0.3 * X2 + rnorm(n)
Y <- 1 + 0.8 * X1 + 0.6 * X2 - 0.4 * X3 + rnorm(n)
dat <- data.frame(Y = Y, X1 = X1, X2 = X2, X3 = X3)
dat$X2[runif(n) < plogis(-0.3 + 0.8 * X1)] <- NA
dat$X3[runif(n) < plogis(-0.8 + 0.5 * Y)] <- NA
dat$Y[runif(n) < 0.10] <- NA

pct <- colMeans(is.na(dat)) * 100
cat("各变量缺失百分比：\n")
for (v in names(dat)) cat(sprintf("  %-3s %5.1f%%\n", v, pct[v]))
cat(sprintf("完整记录（所有变量均观测）：%d / %d = %.1f%%\n",
            sum(complete.cases(dat)), n, 100 * mean(complete.cases(dat))))
cat(sprintf("至少缺一个变量：%.1f%%\n\n", 100 * mean(!complete.cases(dat))))

imp <- mice(dat, m = 20, seed = 2026, printFlag = FALSE)
fit <- with(imp, lm(Y ~ X1 + X2 + X3))
pl <- pool(fit)
sm <- summary(pl)
fmi_lambda <- pl$pooled[, c("term", "lambda", "fmi")]
cat("mice + Rubin 规则：\n")
print(sm[, c("term", "estimate", "std.error", "df", "p.value")], row.names = FALSE)
cat("\n填补间方差成分：\n")
print(fmi_lambda, row.names = FALSE)

cr <- lm(Y ~ X1 + X2 + X3, data = dat)
cat("\n完整记录分析（供对照）：\n")
print(round(summary(cr)$coefficients, 3))

max_fmi <- max(fmi_lambda$fmi)
pct_incomplete <- 100 * mean(!complete.cases(dat))
cat(sprintf("\n不完全记录比例 = %.1f%%；Bodner 线性规则建议 K >= %.0f。\n",
            pct_incomplete, ceiling(pct_incomplete)))
cat(sprintf("最大 FMI = %.3f；若按 gamma/K <= 0.01 则 K >= %.0f。本次用了 K = 20，两条规则都不满足。\n",
            max_fmi, ceiling(100 * max_fmi)))
cat("读法：X2 与 X3 的缺失都依赖观测信息（X1 或 Y），MAR 可信；\n")
cat("mice 的 FCS 默认对数值变量用预测均值匹配。FMI 与缺失比例不是一回事：\n")
cat("若缺失变量与结局强相关，即使缺失比例不高，FMI 也可能较大。\n\n")

# ------------------------------------------------------------
cat("=== 2. 蒙特卡洛误差：同一数据、两个种子、K = 1..40 ===\n")
cat("教学构造：n = 200，Y ~ N(5,1)，30% MCAR；用正态填补模型（参数后验抽样）。\n")
cat("固定观测数据，重复整套 MI 500 次（不同种子），看估计的波动。\n")
cat("同时报告每次的 sqrt(B/K) —— 14.1.9 的蒙特卡洛误差估计。\n\n")

set.seed(20261402)
n2 <- 200; mu2 <- 5
y2 <- rnorm(n2, mu2, 1)
miss2 <- runif(n2) < 0.30
yobs <- y2; yobs[miss2] <- NA
ybar <- mean(yobs, na.rm = TRUE)
s2 <- var(yobs, na.rm = TRUE)
nobs <- sum(!miss2); nmiss <- sum(miss2)

one_mi <- function(K, seed) {
  set.seed(seed)
  m <- numeric(K); v <- numeric(K)
  for (k in 1:K) {
    s2k <- s2 * (nobs - 1) / rchisq(1, nobs - 1)
    muk <- ybar + rnorm(1, 0, sqrt(s2k / nobs))
    yimp <- yobs
    yimp[miss2] <- rnorm(nmiss, muk, sqrt(s2k))
    m[k] <- mean(yimp)
    v[k] <- var(yimp) / n2
  }
  W <- mean(v); B <- var(m)
  c(est = mean(m), se = sqrt(W + (1 + 1 / K) * B), mcse = sqrt(B / K))
}

K2 <- 10; R2 <- 500
res2 <- t(replicate(R2, one_mi(K2, sample.int(1e6, 1))))
cat(sprintf("K = %d，重复 %d 次：\n", K2, R2))
cat(sprintf("  MI 估计的经验 SD        = %.4f\n", sd(res2[, "est"])))
cat(sprintf("  平均 Rubin SE           = %.4f\n", mean(res2[, "se"])))
cat(sprintf("  平均 sqrt(B/K)（MCSE）  = %.4f\n", mean(res2[, "mcse"])))
cat(sprintf("  MCSE 与经验 SD 之比     = %.3f\n\n",
            mean(res2[, "mcse"]) / sd(res2[, "est"])))

# 两条 K = 1..40 的路径（固定数据，两个种子）
path <- function(seed) {
  set.seed(seed)
  out <- numeric(40); run <- 0
  for (k in 1:40) {
    s2k <- s2 * (nobs - 1) / rchisq(1, nobs - 1)
    muk <- ybar + rnorm(1, 0, sqrt(s2k / nobs))
    yimp <- yobs
    yimp[miss2] <- rnorm(nmiss, muk, sqrt(s2k))
    run <- run + mean(yimp)
    out[k] <- run / k
  }
  out
}
p1 <- path(101); p2 <- path(202)
cat("两个种子在前 10 个 K 的估计：\n")
cat(sprintf("%3s %9s %9s %10s\n", "K", "种子 101", "种子 202", "差值"))
for (k in c(3, 5, 10, 20, 40)) {
  cat(sprintf("%3d %9.4f %9.4f %10.4f\n", k, p1[k], p2[k], p1[k] - p2[k]))
}
cat("读法：Rubin SE（约 0.083）是单次分析的参数不确定性；MCSE（约 0.013）\n")
cat("是重复整套 MI（换种子）带来的模拟波动，二者不是一回事。\n")
cat("K 增大时两条路径的差按 1/sqrt(K) 缩小；K = 10 时仍有约 0.01 的差异，\n")
cat("这就是为什么报告结果时要说明 K，并检查关键统计量的 MCSE。\n\n")

# ------------------------------------------------------------
cat("=== 3. 选择 K：线性规则 vs 二次规则 ===\n")
cat("设控制标准误的 MCSE 目标为 SE 的 tau 倍；若 MCSE(SE) 近似为 gamma/sqrt(K)，\n")
cat("则二次规则 K = (gamma/tau)^2；线性规则 K = 100 * gamma（Bodner 2008）。\n")
cat("同时给出相对效率 RE = 1/(1 + gamma/K)。\n\n")

cat(sprintf("%6s %8s %10s %10s %10s\n", "gamma", "tau", "线性 K", "二次 K", "二次 RE"))
for (g in c(0.1, 0.25, 0.5, 0.75)) {
  for (tau in c(0.05, 0.025)) {
    kl <- ceiling(100 * g); kq <- ceiling((g / tau)^2)
    cat(sprintf("%6.2f %8.3f %10d %10d %10.3f\n",
                g, tau, kl, kq, 1 / (1 + g / kq)))
  }
}
cat("\n读法：gamma 越大、目标越严，二次规则与线性规则的差距越大。\n")
cat("gamma = 0.5、tau = 0.025 时，线性规则只要 K = 50，二次规则要 K = 400。\n")
cat("Bodner 的线性规则对点估计的 MCSE 尚可，但对标准误不够——这正是\n")
cat("von Hippel (2020) 的批评。\n\n")

# ------------------------------------------------------------
cat("=== 4. 模拟研究中的种子陷阱（14.11.1） ===\n")
cat("错误写法：在循环内、生成数据之后重置种子 B。\n")
set.seed(11)
wrong <- matrix(NA_real_, 4, 3)
for (r in 1:4) {
  x <- rnorm(2)
  set.seed(99)
  imp <- rnorm(1)
  wrong[r, ] <- c(x, imp)
}
print(round(wrong, 4))
cat("第 2–4 行完全相同：每次循环都从种子 99 的同一状态重新开始。\n\n")

cat("正确写法：种子只在循环外设一次。\n")
set.seed(11)
right <- matrix(NA_real_, 4, 3)
for (r in 1:4) {
  x <- rnorm(2)
  imp <- rnorm(1)
  right[r, ] <- c(x, imp)
}
print(round(right, 4))
cat("四行互不相同，且整组模拟可由 set.seed(11) 复现。\n\n")

# ------------------------------------------------------------
cat("=== 5. 固定完整数据 vs 重新模拟完整数据（14.11.2） ===\n")
cat("n = 50，真值 mu = 0；固定一份完整数据，重复『分析』1000 次；\n")
cat("再每次重新模拟完整数据，重复 1000 次。比较 95% CI 的覆盖率。\n\n")

set.seed(20261405)
n5 <- 50; mu5 <- 0
xfix <- rnorm(n5, mu5, 1)
ci_fix <- t.test(xfix)$conf.int
cover_fix <- mean(replicate(1000, {
  ci <- t.test(xfix)$conf.int
  ci[1] <= mu5 && ci[2] >= mu5
}))
cover_resim <- mean(replicate(1000, {
  x <- rnorm(n5, mu5, 1)
  ci <- t.test(x)$conf.int
  ci[1] <= mu5 && ci[2] >= mu5
}))
cat(sprintf("固定完整数据：CI = [%.3f, %.3f]，覆盖率 = %.3f\n",
            ci_fix[1], ci_fix[2], cover_fix))
cat(sprintf("重新模拟数据：覆盖率 = %.3f\n", cover_resim))
cat("读法：固定数据时 CI 每次相同，覆盖率只能是 0 或 1；\n")
cat("把完整数据固定后，无法评估任何方法的频率学派性质（覆盖率、效率）。\n")

# ------------------------------------------------------------
cat("\n=== 6. 附录 C：R 与 Stata 的对应命令（对照表） ===\n")
cat("R（mice）：\n")
cat("  suppressMessages(library(mice))\n")
cat("  imp <- mice(dataf, m = 10, seed = 123)\n")
cat("  fit <- with(imp, lm(y ~ x1 + x2))\n")
cat("  pool(fit)\n\n")
cat("Stata：\n")
cat("  mi set wide\n")
cat("  mi register imputed y1\n")
cat("  mi impute regress y1 y0\n")
cat("  mi estimate: regress y1\n")
cat("  mi estimate, mcerror: regress y1\n")
cat("  mi estimate, vartable: regress y1\n")
cat("  mi convert wide, clear\n\n")
cat("本机没有 Stata，以上 Stata 命令按原书附录 C 转录，未实际执行；\n")
cat("R 部分（第 1 节）实际运行，mice 版本：", as.character(packageVersion("mice")), "。\n")
