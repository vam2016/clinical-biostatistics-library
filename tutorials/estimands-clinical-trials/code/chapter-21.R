# 第 21 章　整合证据规划
# 复算：治疗期间 vs 在研分析下的易感者耗竭（两点脆弱模型）、
#       时间零点与永生时间偏倚（RMST 差）、罕见事件下 OR/RR/HR 的渐近等价
# 仅用 base R。运行环境：R 4.6.0 (2026-04-24)。

# ---------------------------------------------------------------
# 1. 两点脆弱模型：治疗期间分析 vs 在研分析
#    u 以概率 pi 取 k（脆弱），以 1-pi 取 1（健壮）。
#    给定 u：死亡风险 = lambda*u，停药风险 = mu_z*u（同一个 u 驱动两者）。
#    两臂的 lambda 相同（真值 HR = 1），只有停药风险不同。
#    停药后再随访 g 个月仍计入事件（g = 0 即严格治疗期间分析，
#    g -> Inf 即在研分析）。
#
#    在险人数 Y_z(t) = P(Td>t, Tc+g>t)
#    死亡密度 f_z(t) = sum_u P(u) f_Td(t|u) P(Tc>t-g|u)
# ---------------------------------------------------------------
Yfun <- function(t, lambda, mu, k, pi, g) {
  d <- max(0, t - g)
  pi * exp(-lambda * k * t - mu * k * d) + (1 - pi) * exp(-lambda * t - mu * d)
}
ffun <- function(t, lambda, mu, k, pi, g) {
  d <- max(0, t - g)
  pi * lambda * k * exp(-lambda * k * t - mu * k * d) +
    (1 - pi) * lambda * exp(-lambda * t - mu * d)
}
# 治疗期间分析的 log-rank HR：按事件加权（O/E 比）
logrankHR <- function(lambda, mu0, mu1, k, pi, g, tmax = 600, n = 600001) {
  t <- seq(0, tmax, length.out = n); dt <- t[2] - t[1]
  Y0 <- vapply(t, Yfun, 0, lambda, mu0, k, pi, g)
  Y1 <- vapply(t, Yfun, 0, lambda, mu1, k, pi, g)
  f0 <- vapply(t, ffun, 0, lambda, mu0, k, pi, g)
  f1 <- vapply(t, ffun, 0, lambda, mu1, k, pi, g)
  dLam <- (f0 + f1) / (Y0 + Y1)
  O0 <- sum(f0) * dt; O1 <- sum(f1) * dt
  E0 <- sum(Y0 * dLam) * dt; E1 <- sum(Y1 * dLam) * dt
  (O1 / E1) / (O0 / E0)
}
# 治疗期间分析下某臂的累计发生率 = 1 - exp(-∫ h)
cifOnTx <- function(tmax, lambda, mu, k, pi, g) {
  tt <- seq(0, tmax, length.out = 200001)
  h <- vapply(tt, function(s) ffun(s, lambda, mu, k, pi, g) / Yfun(s, lambda, mu, k, pi, g), 0)
  dt <- tt[2] - tt[1]
  1 - exp(-sum(h) * dt)
}

cat("== 1. 易感者耗竭：真值 HR = 1，治疗期间分析却报出超额风险 ==\n")
lambda <- 0.02; k <- 3; pi <- 0.25
cat(sprintf("设定：lambda=%.3f（两臂相同），脆弱倍数 k=%.0f，脆弱比例 pi=%.2f\n", lambda, k, pi))
cat("停药风险与死亡风险由同一个 u 驱动；对照组停药快（mu0 > 0），试验组几乎不停药（mu1 = 0）。\n\n")

cat("停药后仍计入事件的窗口 g（月）  治疗期间 HR\n")
for (g in c(0, 7, 14, 30, 60, 120, 600)) {
  hr <- logrankHR(lambda, 0.15, 0, k, pi, g)
  lab <- if (g == 0) "严格治疗期间（g=0）" else if (g >= 600) "在研（g=600）" else sprintf("g=%d", g)
  cat(sprintf("  %-24s  %.4f\n", lab, hr))
}
cat("停药后随访窗口越短，HR 越偏离 1；把窗口拉长到覆盖全部随访，HR 回到 1。\n\n")

cat("对照组停药风险 mu0 的影响（g = 0）：\n")
cat("  mu0     治疗期间 HR\n")
for (mu0 in c(0.05, 0.10, 0.15, 0.30)) {
  cat(sprintf("  %.2f       %.4f\n", mu0, logrankHR(lambda, mu0, 0, k, pi, 0)))
}
cat("两臂停药风险相同（mu0 = mu1 = 0.15）时，治疗期间 HR = ")
cat(sprintf("%.4f\n", logrankHR(lambda, 0.15, 0.15, k, pi, 0)))

cat("\n时间相依的风险比（mu0 = 0.15, mu1 = 0, g = 0）：\n")
for (tt in c(0, 1, 2, 5, 10, 15, 20, 30)) {
  h0 <- ffun(tt, lambda, 0.15, k, pi, 0) / Yfun(tt, lambda, 0.15, k, pi, 0)
  h1 <- ffun(tt, lambda, 0, k, pi, 0) / Yfun(tt, lambda, 0, k, pi, 0)
  cat(sprintf("  t=%2d 月：h0=%.5f  h1=%.5f  HR(t)=%.4f\n", tt, h0, h1, h1 / h0))
}

# 模拟核对（mu0 = 0.15, mu1 = 0, g = 0）
set.seed(20261021)
n <- 200000
simArm <- function(mu) {
  u <- ifelse(runif(n) < pi, k, 1)
  Td <- rexp(n, lambda * u)
  Tc <- if (mu == 0) rep(Inf, n) else rexp(n, mu * u)
  list(Td = Td, Tc = Tc)
}
a0 <- simArm(0.15); a1 <- simArm(0)
# 治疗期间分析的 KM：事件 = 死亡，删失 = 停药
kmCIF <- function(Td, Tc, tmax) {
  Tobs <- pmin(Td, Tc); ev <- as.integer(Td <= Tc)
  o <- order(Tobs); Tobs <- Tobs[o]; ev <- ev[o]
  n <- length(Tobs); atRisk <- n:1
  keep <- ev == 1 & Tobs <= tmax
  if (!any(keep)) return(0)
  h <- ev[keep] / atRisk[keep]
  1 - prod(1 - h)
}
cat(sprintf("\n模拟（n=20 万/臂）：在研 60 月生存 对照 %.4f 试验 %.4f\n",
            mean(a0$Td > 60), mean(a1$Td > 60)))
cat(sprintf("模拟：治疗期间分析的 KM 累计发生率（60 月） 对照 %.4f 试验 %.4f\n",
            kmCIF(a0$Td, a0$Tc, 60), kmCIF(a1$Td, a1$Tc, 60)))
cat(sprintf("理论（1 - exp(-∫h_d)）                      对照 %.4f 试验 %.4f\n",
            cifOnTx(60, lambda, 0.15, k, pi, 0), cifOnTx(60, lambda, 0, k, pi, 0)))
cat("注意：这是治疗期间分析的「净」累计发生率，不等于实际观察到的死亡比例；\n")
cat(sprintf("      实际观察到的死亡比例只有 对照 %.4f、试验 %.4f，其余被停药删失。\n",
            mean(a0$Td <= 60 & a0$Td < a0$Tc), mean(a1$Td <= 60 & a1$Td < a1$Tc)))

# ---------------------------------------------------------------
# 2. 时间零点与永生时间偏倚
#    所有患者真实生存 ~ Exp(lambda)，两组相同（真值无差异）。
#    试验组从「进展」到「开始治疗」要等 W ~ Exp(nu)；若把时间零点定在进展，
#    则 W 这段时间内不可能死亡（永生时间）。
#    S1(t) = P(W + T* > t) = [nu*exp(-lambda*t) - lambda*exp(-nu*t)]/(nu - lambda)
#    RMST 差 = RMST1 - RMST0
# ---------------------------------------------------------------
rmstImmortal <- function(tau, lambda, nu) {
  rmst0 <- (1 - exp(-lambda * tau)) / lambda
  rmst1 <- (nu * (1 - exp(-lambda * tau)) / lambda -
              lambda * (1 - exp(-nu * tau)) / nu) / (nu - lambda)
  c(rmst0 = rmst0, rmst1 = rmst1, diff = rmst1 - rmst0)
}
cat("\n== 2. 时间零点定在「进展」时的永生时间偏倚 ==\n")
lambda2 <- 0.05; tau <- 24
cat(sprintf("设定：真实中位生存 %.1f 月（lambda=%.2f），观察窗 %.0f 月，两组真实生存相同\n",
            log(2) / lambda2, lambda2, tau))
cat("平均等待时间（月）   RMST 对照   RMST 试验   差值（月）\n")
for (mw in c(0.5, 2, 6, 12, 24)) {
  r <- rmstImmortal(tau, lambda2, 1 / mw)
  cat(sprintf("      %5.1f            %6.2f      %6.2f      %+6.2f\n",
              mw, r[["rmst0"]], r[["rmst1"]], r[["diff"]]))
}
cat("等待时间趋于 0 时差值为 0；等待越长，虚假获益越大。\n")

# 模拟核对（平均等待 6 月）
set.seed(20261021)
n <- 400000
Tctrl <- rexp(n, lambda2)
W <- rexp(n, 1 / 6)
Ttrt <- W + rexp(n, lambda2)
rmst <- function(T, tau) mean(pmin(T, tau))
cat(sprintf("模拟（n=40 万）：RMST 对照 %.3f 试验 %.3f 差 %+.3f（理论 %+.3f）\n",
            rmst(Tctrl, tau), rmst(Ttrt, tau), rmst(Ttrt, tau) - rmst(Tctrl, tau),
            rmstImmortal(tau, lambda2, 1 / 6)[["diff"]]))

# ---------------------------------------------------------------
# 3. 罕见事件下 OR、RR、HR 的渐近等价
# ---------------------------------------------------------------
cat("\n== 3. 罕见安全性事件：OR / RR / HR 的渐近等价（固定 RR = 1.5）==\n")
cat("  p0        p1        OR        RR        HR\n")
for (p0 in c(0.50, 0.20, 0.10, 0.05, 0.01, 0.001)) {
  p1 <- 1.5 * p0
  OR <- (p1 / (1 - p1)) / (p0 / (1 - p0))
  RR <- p1 / p0
  HR <- log(1 - p1) / log(1 - p0)   # 相同随访期下的指数模型
  cat(sprintf("  %.3f     %.4f    %.4f    %.4f    %.4f\n", p0, p1, OR, RR, HR))
}
cat("p0 越小，三者越接近：p0 = 0.001 时 OR = 1.5008、HR = 1.5004，与 RR = 1.5 相差不到 0.1%。\n")
