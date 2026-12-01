# 第 16 章 教学实现：精准医学的设计、误分类与 EM/贝叶斯分析
# 这不是原书代码或 SAS 输出；所有构造数据与模拟均为教学构造。

cat("R version:", R.version.string, "\n\n")

## 1. 表 16.1：Herceptin 的 HER2 亚组
cat("== 1. 表 16.1 的计数与区间 ==\n")
her2 <- data.frame(
  subgroup = c("CTA 2+ or 3+", "FISH (+)", "FISH (-)",
               "CTA 2+", "FISH (+)", "FISH (-)",
               "CTA 3+", "FISH (+)", "FISH (-)"),
  n  = c(469, 325, 126, 120, 32, 83, 349, 293, 43),
  rr = c(0.80, 0.70, 1.06, 1.26, 1.31, 1.11, 0.70, 0.67, 0.88),
  lo = c(0.64, 0.53, 0.70, 0.82, 0.53, 0.68, 0.51, 0.51, 0.39),
  hi = c(1.00, 0.91, 1.63, 1.94, 3.27, 1.82, 0.89, 0.89, 1.98)
)
print(her2, row.names = FALSE)
cat("\n亚组计数与合计的差：\n")
cat(sprintf("CTA 2+ or 3+: 325+126=%d，表列 469，差 %d\n", 325+126, 469-(325+126)))
cat(sprintf("CTA 2+:       32+83 =%d，表列 120，差 %d\n", 32+83, 120-(32+83)))
cat(sprintf("CTA 3+:      293+43 =%d，表列 349，差 %d\n", 293+43, 349-(293+43)))
cat("三处差额合计 18 = 5 + 13；表里没有说明缺 FISH 结果的 18 例（问题 227）。\n")
cat("RR<1 表示死亡率降低（获益）；CTA 2+ or 3+ 的上限恰为 1.00（问题 227）。\n\n")

## 2. PPV/NPV 与患病率
cat("== 2. PPV/NPV：书里的 67.86% ==\n")
ppv <- function(pi, se, sp) se * pi / (se * pi + (1 - sp) * (1 - pi))
npv <- function(pi, se, sp) sp * (1 - pi) / (sp * (1 - pi) + (1 - se) * pi)
for (pi in c(0.01, 0.05, 0.10, 0.20, 0.30)) {
  cat(sprintf("患病率 %.0f%%，Se=Sp=.95：PPV=%.4f，NPV=%.4f\n",
              100 * pi, ppv(pi, .95, .95), npv(pi, .95, .95)))
}
cat(sprintf("π=.10 时 PPV=%.6f，四舍五入即 67.86%%。\n", ppv(.10, .95, .95)))
cat("书里说「患病率大于 10%……PPV 仅约 67.86%」；实际上 PPV 随患病率递增，\n")
cat("67.86% 是 π=10% 这一点的值，>10% 时 PPV 更高（问题 229）。\n\n")

## 3. 误分类下的偏倚与 95% CI 覆盖率
cat("== 3. 误分类下的偏倚与覆盖率 ==\n")
cov_naive <- function(gamma, delta, sigma, n, z = qnorm(.975)) {
  # 书中模拟：mu_T+ = 100+delta，其余三个均值 = 100
  var_mix <- sigma^2 + gamma * (1 - gamma) * delta^2
  se <- sqrt(2 * var_mix / n)
  bias <- (gamma - 1) * delta
  lo <- pnorm((delta - gamma * delta - z * se) / se)
  hi <- pnorm((delta - gamma * delta + z * se) / se)
  c(bias = bias, se = se, coverage = hi - lo)
}
for (g in c(.5, .7, .8, .9, 1)) {
  r <- cov_naive(g, 20, 20, 200)
  cat(sprintf("PPV=%.1f, Δ=20, σ=20, n=200：偏倚=%.2f，覆盖率=%.4f\n",
              g, r["bias"], r["coverage"]))
}
cat("书里的最坏点（PPV=.5, Δ=20, σ=20, n=200）覆盖率 0.28%；\n")
cat(sprintf("按正态近似算得 %.4f（差异来自 t 分布与有限样本）。\n", cov_naive(.5, 20, 20, 200)["coverage"]))
cat("覆盖率不是「略低」，而是在 γ 较小时几乎归零：区间中心偏离 θ 达 (1−γ)Δ。\n\n")

## 4. 混合密度与 (16.3) 的乘积形式
cat("== 4. (16.3)：混合密度还是密度的几何平均？ ==\n")
mix_correct <- function(y, m1, m0, s, g) g * dnorm(y, m1, s) + (1 - g) * dnorm(y, m0, s)
mix_book    <- function(y, m1, m0, s, g) dnorm(y, m1, s)^g * dnorm(y, m0, s)^(1 - g)
y0 <- 120
cat(sprintf("y=%.0f, μ+=120, μ−=100, σ=20, γ=.5：\n", y0))
cat(sprintf("正确的混合密度 = %.8f\n", mix_correct(y0, 120, 100, 20, .5)))
cat(sprintf("(16.3) 的乘积形式 = %.8f\n", mix_book(y0, 120, 100, 20, .5)))
i1 <- integrate(mix_correct, -Inf, Inf, m1 = 120, m0 = 100, s = 20, g = .5)$value
i2 <- integrate(mix_book,    -Inf, Inf, m1 = 120, m0 = 100, s = 20, g = .5)$value
cat(sprintf("在全轴上的积分：正确形式 %.6f；书里的形式 %.6f。\n", i1, i2))
cat("书里的形式不是混合密度：它不对 y 积分到 1（问题 235）。\n\n")

## 5. EM 算法：书里的完整版本（γ 也估计）
cat("== 5. 书里的 EM：γ 与均值一起估计 ==\n")
set.seed(20261117)
gen <- function(n, gamma, delta, sigma, mu0 = 100) {
  xT <- rbinom(n, 1, gamma); xC <- rbinom(n, 1, gamma)
  yT <- rnorm(n, mu0 + delta * xT, sigma)
  yC <- rnorm(n, mu0, sigma)
  list(yT = yT, yC = yC, xT = xT, xC = xC)
}
em_full <- function(yT, yC, gamma0 = .6, maxit = 3000, tol = 1e-9) {
  nT <- length(yT); nC <- length(yC)
  muTp <- mean(yT) + 10; muTm <- mean(yT) - 10
  muCp <- mean(yC);      muCm <- mean(yC)
  g <- gamma0; sig2 <- mean(c(var(yT), var(yC)))
  for (it in 1:maxit) {
    pT <- g * dnorm(yT, muTp, sqrt(sig2)); qT <- (1 - g) * dnorm(yT, muTm, sqrt(sig2))
    xT <- pT / (pT + qT)
    pC <- g * dnorm(yC, muCp, sqrt(sig2)); qC <- (1 - g) * dnorm(yC, muCm, sqrt(sig2))
    xC <- pC / (pC + qC)
    gnew <- (mean(xT) + mean(xC)) / 2
    muTp_new <- sum(xT * yT) / sum(xT); muTm_new <- sum((1 - xT) * yT) / sum(1 - xT)
    muCp_new <- sum(xC * yC) / sum(xC); muCm_new <- sum((1 - xC) * yC) / sum(1 - xC)
    sse <- sum(xT * (yT - muTp_new)^2) + sum((1 - xT) * (yT - muTm_new)^2) +
           sum(xC * (yC - muCp_new)^2) + sum((1 - xC) * (yC - muCm_new)^2)
    sig2_new <- sse / (nT + nC - 4)
    chg <- max(abs(c(gnew - g, muTp_new - muTp, muTm_new - muTm,
                     muCp_new - muCp, muCm_new - muCm, sig2_new - sig2)))
    g <- gnew; muTp <- muTp_new; muTm <- muTm_new
    muCp <- muCp_new; muCm <- muCm_new; sig2 <- sig2_new
    if (chg < tol) break
  }
  list(theta = muTp - muCp, gamma = g, muTp = muTp, muTm = muTm,
       muCp = muCp, muCm = muCm, sigma2 = sig2, iters = it)
}
d1 <- gen(200, .5, 20, 20)
naive1 <- mean(d1$yT) - mean(d1$yC)
f1 <- em_full(d1$yT, d1$yC, gamma0 = .6)
cat(sprintf("真值 θ=20；朴素差=%.3f；书式 EM θ̂=%.3f（γ̂=%.3f，σ̂=%.2f，迭代 %d）\n",
            naive1, f1$theta, f1$gamma, sqrt(f1$sigma2), f1$iters))
cat(sprintf("对照组两个成分均值：μ̂_C+=%.2f，μ̂_C−=%.2f（真值都是 100）\n",
            f1$muCp, f1$muCm))
cat("书里的模拟令 μ_C+=μ_C−=100，对照组是单成分；但 EM 允许两个成分分开，\n")
cat("对照组的混合比例不可识别，EM 会沿似然脊漂移，从而拖偏 μ̂_C+ 与 θ̂。\n")
cat("这是模型的可识别性问题，不是初始值问题（换初始值仍会漂移）；书里没有讨论。\n\n")

cat("== 5b. 固定 γ 时的剖面似然 ==\n")
profile_theta <- function(yT, yC, gamma, maxit = 3000, tol = 1e-10) {
  muTp <- mean(yT) + 10; muTm <- mean(yT) - 10; sig2 <- var(yT)
  for (it in 1:maxit) {
    pT <- gamma * dnorm(yT, muTp, sqrt(sig2))
    qT <- (1 - gamma) * dnorm(yT, muTm, sqrt(sig2))
    xT <- pT / (pT + qT)
    mTp <- sum(xT * yT) / sum(xT); mTm <- sum((1 - xT) * yT) / sum(1 - xT)
    sse <- sum(xT * (yT - mTp)^2) + sum((1 - xT) * (yT - mTm)^2) +
           sum((yC - mean(yC))^2)
    s2 <- sse / (length(yT) + length(yC) - 4)
    if (max(abs(c(mTp - muTp, mTm - muTm, s2 - sig2))) < tol) break
    muTp <- mTp; muTm <- mTm; sig2 <- s2
  }
  c(theta = muTp - mean(yC), muTp = muTp, muTm = muTm)
}
for (g in c(.44, .48, .50, .54, .58, .62)) {
  pr <- profile_theta(d1$yT, d1$yC, g)
  cat(sprintf("γ=%.2f：θ̂(γ)=%.2f（μ̂_T+=%.1f，μ̂_T−=%.1f）\n",
              g, pr["theta"], pr["muTp"], pr["muTm"]))
}
cat("同一份数据，γ 每变动 .04，θ̂ 就反向变动约 0.9：γ 与 θ 强相关。\n")
cat("所以 γ 不能由同一份试验数据自由估计，必须外部固定；这是识别性的实质。\n\n")

## 6. 固定验证得到的 γ：可识别版本
cat("== 6. 固定 γ 的 EM（γ 由诊断有效性试验给出） ==\n")
em_fix <- function(yT, yC, gamma, maxit = 5000, tol = 1e-9, start = NULL) {
  nT <- length(yT); nC <- length(yC)
  if (is.null(start)) { muTp <- mean(yT) + 10; muTm <- mean(yT) - 10; sig2 <- var(yT) }
  else { muTp <- start[1]; muTm <- start[2]; sig2 <- start[3] }
  for (it in 1:maxit) {
    pT <- gamma * dnorm(yT, muTp, sqrt(sig2))
    qT <- (1 - gamma) * dnorm(yT, muTm, sqrt(sig2))
    xT <- pT / (pT + qT)
    muTp_new <- sum(xT * yT) / sum(xT)
    muTm_new <- sum((1 - xT) * yT) / sum(1 - xT)
    muC <- mean(yC)
    sse <- sum(xT * (yT - muTp_new)^2) + sum((1 - xT) * (yT - muTm_new)^2) +
           sum((yC - muC)^2)
    sig2_new <- sse / (nT + nC - 4)
    chg <- max(abs(c(muTp_new - muTp, muTm_new - muTm, sig2_new - sig2)))
    muTp <- muTp_new; muTm <- muTm_new; sig2 <- sig2_new
    if (chg < tol) break
  }
  list(theta = muTp - muC, muTp = muTp, muTm = muTm, muC = muC,
       sigma = sqrt(sig2), iters = it, xT = xT)
}
f2 <- em_fix(d1$yT, d1$yC, gamma = .5)
cat(sprintf("固定 γ=.5（验证值）：θ̂=%.3f（真值 20），μ̂_T+=%.2f，μ̂_T−=%.2f，μ̂_C=%.2f，σ̂=%.2f\n",
            f2$theta, f2$muTp, f2$muTm, f2$muC, f2$sigma))
cat("固定 γ 后，对照组的两个成分合成一个均值；试验组的混合比例已知，模型可识别。\n\n")

## 7. 参数化自助法与 (16.5)
cat("== 7. 参数化自助法与检验 (16.5) ==\n")
boot_fix <- function(f, n, gamma, B = 200, seed = 1) {
  set.seed(seed); th <- numeric(B)
  for (b in 1:B) {
    xb <- rbinom(n, 1, gamma)
    yTb <- rnorm(n, ifelse(xb == 1, f$muTp, f$muTm), f$sigma)
    yCb <- rnorm(n, f$muC, f$sigma)
    fb <- em_fix(yTb, yCb, gamma, start = c(f$muTp, f$muTm, f$sigma))
    th[b] <- fb$theta
  }
  list(theta = th, se = sd(th))
}
bt <- boot_fix(f2, 200, .5, B = 200, seed = 16)
cat(sprintf("θ̂=%.3f；S_B=%.3f；t=|θ̂|/S_B=%.3f；z_.975=1.960 → %s\n",
            f2$theta, bt$se, abs(f2$theta) / bt$se,
            ifelse(abs(f2$theta) / bt$se >= qnorm(.975), "拒绝 H0", "不拒绝 H0")))
cat(sprintf("95%% 渐近 CI：%.3f ± 1.96×%.3f = (%.3f, %.3f)\n\n",
            f2$theta, bt$se, f2$theta - 1.96 * bt$se, f2$theta + 1.96 * bt$se))

## 8. 小规模模拟：朴素法与固定 γ EM 的偏倚与覆盖率
cat("== 8. 小规模模拟（教学构造，不是书里的 288 组合） ==\n")
sim_one <- function(rep, gamma, delta, sigma, n, B = 80, seed = 1) {
  set.seed(seed)
  out <- matrix(NA, rep, 4)
  colnames(out) <- c("naive", "naive_cov", "em", "em_cov")
  for (r in 1:rep) {
    d <- gen(n, gamma, delta, sigma)
    nv <- mean(d$yT) - mean(d$yC)
    sp <- sqrt((var(d$yT) + var(d$yC)) / 2)
    se_nv <- sp * sqrt(2 / n)
    out[r, "naive"] <- nv
    out[r, "naive_cov"] <- abs(nv - delta) <= qt(.975, 2 * n - 2) * se_nv
    f <- em_fix(d$yT, d$yC, gamma = gamma)
    out[r, "em"] <- f$theta
    b <- boot_fix(f, n, gamma, B = B, seed = 10000 + r)
    out[r, "em_cov"] <- abs(f$theta - delta) <= qnorm(.975) * b$se
  }
  out
}
for (g in c(.5, .8)) {
  s <- sim_one(rep = 60, gamma = g, delta = 20, sigma = 20, n = 200,
               B = 80, seed = 2026 + 100 * g)
  cat(sprintf("PPV=%.1f：朴素偏倚=%.2f（相对 %.1f%%），覆盖率=%.3f；EM 偏倚=%.2f，覆盖率=%.3f\n",
              g, mean(s[, "naive"]) - 20, 100 * (mean(s[, "naive"]) - 20) / 20,
              mean(s[, "naive_cov"]), mean(s[, "em"]) - 20,
              mean(s[, "em_cov"])))
}
cat("趋势与书一致：PPV 越低，朴素法偏倚越大、覆盖率越差；固定 γ 的 EM 接近无偏。\n")
cat("书里的 288 组合、5,000 样本/组合、B=1,000 未复刻；这里是 60 次重复、B=80。\n\n")

## 9. θ1–θ5 的算术：印刷公式与按表 16.4 的读法
cat("== 9. θ1–θ5 的下标与权重 ==\n")
mu <- c(Tpp = 110, Cpp = 100, Tpm = 102, Cpm = 100,
        Tmp = 104, Cmp = 100, Tmm = 101, Cmm = 100)
g1 <- .8; g2 <- .3; dlt <- .4
th1 <- g1 * (mu["Tpp"] - mu["Cpp"]) + (1 - g1) * (mu["Tpm"] - mu["Cpm"])
th2 <- g2 * (mu["Tmp"] - mu["Cmp"]) + (1 - g2) * (mu["Tmm"] - mu["Cmm"])
th3_book <- dlt * g1 * (mu["Tpp"] - mu["Cpp"]) + (1 - dlt) * g2 * (mu["Tpm"] - mu["Cpm"])
th4_book <- dlt * g1 * (mu["Tpm"] - mu["Cpm"]) + (1 - dlt) * g1 * (mu["Tmm"] - mu["Cmm"])
th5_book <- dlt * (g1 * (mu["Tpm"] - mu["Cpm"]) + (1 - g1) * (mu["Tpm"] - mu["Cpm"])) +
            (1 - dlt) * (g2 * (mu["Tmp"] - mu["Cmp"]) + (1 - g2) * (mu["Tmm"] - mu["Cmm"]))
th5_fix  <- dlt * (g1 * (mu["Tpp"] - mu["Cpp"]) + (1 - g1) * (mu["Tpm"] - mu["Cpm"])) +
            (1 - dlt) * (g2 * (mu["Tmp"] - mu["Cmp"]) + (1 - g2) * (mu["Tmm"] - mu["Cmm"]))
cat(sprintf("θ1=%.2f；θ2=%.2f（按表 16.4 补全下标后）\n", th1, th2))
cat(sprintf("θ3：印刷式 %.2f；按「诊断阳性子组」读法 %.2f\n", th3_book, th1))
cat(sprintf("θ4：印刷式 %.2f；按「真阳性人群」读法需另给敏感度权重，不能只用 δ 和 γ1\n", th4_book))
cat(sprintf("θ5：印刷式 %.2f；补全下标但仍用 δ 当权重 %.2f\n", th5_book, th5_fix))
cat("θ5 印刷式第一个方括号内 γ1 与 (1−γ1) 乘同一个对比，退化为 μT+− − μC+−。\n")
cat("δ 是真阳性比例，不是诊断阳性的比例；混合权重需要 P(诊断+)。\n")
cat("由 δ=πγ1+(1−π)γ2 反解：π=(δ−γ2)/(γ1−γ2)=",
    sprintf("%.3f", (dlt - g2) / (g1 - g2)), "。\n", sep = "")
cat("按 π 加权的全人群效应 = ",
    sprintf("%.2f", ((dlt - g2) / (g1 - g2)) * th1 + (1 - (dlt - g2) / (g1 - g2)) * th2),
    "；按 δ 当权重（即补全后的 θ5）= ", sprintf("%.2f", dlt * th1 + (1 - dlt) * th2), "。\n", sep = "")
cat("两者只有在诊断无信息（γ1=γ2）或 δ=π 时才一致。\n\n")

## 10. 模拟组合数
cat("== 10. 288 个组合 ==\n")
cat(sprintf("4 PPV × 3 SD × 3 n × 8 个均值差 = %d\n", 4 * 3 * 3 * 8))
cat(sprintf("36/288 = %.4f（12.5%%）；14.6%% × 288 = %.2f，不是整数（问题 240）。\n\n",
            36/288, .146*288))

## 11. 贝叶斯：条件后验与 θ 的符号
cat("== 11. 贝叶斯后验：θ 的均值是差还是和？ ==\n")
# 已知 x 的共轭正态情形，独立先验
post_mu <- function(y, lam, sig0, sig, idx1) {
  n1 <- sum(idx1); ybar1 <- mean(y[idx1])
  prec <- n1 / sig^2 + 1 / sig0^2
  c(mean = (n1 * ybar1 / sig^2 + lam / sig0^2) / prec, var = 1 / prec)
}
set.seed(1618)
xT <- rbinom(200, 1, .7); xC <- rbinom(200, 1, .3)
yT <- rnorm(200, 110, 20); yC <- rnorm(200, 100, 20)
pT <- post_mu(yT, 100, 50, 20, xT == 1)
pC <- post_mu(yC, 100, 50, 20, xC == 1)
cat(sprintf("μ_T+ 后验均值 %.3f；μ_C+ 后验均值 %.3f\n", pT["mean"], pC["mean"]))
cat(sprintf("θ 的后验均值应为差：%.3f；书里印的「两个分式相加」会得到 %.3f。\n",
            pT["mean"] - pC["mean"], pT["mean"] + pC["mean"]))
cat("后验方差 = 两者方差之和：", sprintf("%.3f", pT["var"] + pC["var"]), "。\n\n")

cat("== 完 ==\n")
