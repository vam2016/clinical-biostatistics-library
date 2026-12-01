# 第 7 章 一期临床试验设计的统计方法 —— 复现脚本
# 只用 R 基础包；固定种子；数据均为教学构造，非原书数据。
# 对应讲义：图 7.1（CRM 一步更新）、图 7.2（BOIN 三区）、图 7.3（选择率模拟）、
#           图 7.4（BMA 权重）；练习 7.2 / 7.3 / 7.4 / 7.8 / 7.9 / 7.12 / 7.13 / 7.16。

cat("R:", R.version.string, "\n")
set.seed(20261207)

## ---- 1. 3+3 在真实 pi=0.3 时的首组概率（练习 7.2、7.16） ----
pi <- 0.3
p0 <- (1 - pi)^3
p1 <- 3 * pi * (1 - pi)^2
p2 <- 1 - p0 - p1
cat("\n[1] 3+3 首组 3 人，真实 pi=0.3\n")
cat("P(0/3)=", round(p0, 4), " P(1/3)=", round(p1, 4),
    " P(>=2/3)=", round(p2, 4), "\n", sep = "")
cat("真 pi=phi=0.3 本应留，却有 ", round(100 * p0, 1),
    "% 概率直接升（保守设计倾向报低 MTD 的另一面）\n", sep = "")

## ---- 2. CRM 两格教学骨架一步后验更新（图 7.1、练习 7.3） ----
a <- c(0.05, 0.12, 0.25, 0.40, 0.60)
eL <- exp(-0.5); eH <- exp(0.5)
pL <- a^eL; pH <- a^eH
cat("\n[2] CRM 两格骨架（phi=0.3）\n")
cat("theta_L 骨架 p =", paste(round(pL, 3), collapse = ", "), "\n")
cat("theta_H 骨架 p =", paste(round(pH, 3), collapse = ", "), "\n")
j <- 3                       # 当前剂量 d3
y <- 1; n <- 3
lL <- y * log(pL[j]) + (n - y) * log(1 - pL[j])
lH <- y * log(pH[j]) + (n - y) * log(1 - pH[j])
wL <- 1 / (1 + exp(lH - lL))
post <- wL * pL + (1 - wL) * pH
best <- which.min(abs(post - 0.3))
cat("d3 观察 (0,0,1): L_L=", round(exp(lL), 4), " L_H=", round(exp(lH), 4),
    " w_L=", round(wL, 4), "\n", sep = "")
cat("后验均值 p_hat =", paste(round(post, 3), collapse = ", "),
    " -> MTD = d", best, " (p_hat=", round(post[best], 3), ")\n", sep = "")

## ---- 3. BOIN 精确边界与整数区间（图 7.2、练习 7.4、7.11） ----
boin_lambda <- function(phi, phi1 = 0.6 * phi, phi2 = 1.4 * phi) {
  le <- log((1 - phi1) / (1 - phi)) / log(phi * (1 - phi1) / (phi1 * (1 - phi)))
  ld <- log((1 - phi2) / (1 - phi)) / log(phi * (1 - phi2) / (phi2 * (1 - phi)))
  c(lambda_e = le, lambda_d = ld)
}
lam <- boin_lambda(0.3)
cat("\n[3] BOIN 精确边界：phi=0.3, phi1=0.6*phi=0.18, phi2=1.4*phi=0.42\n")
cat("lambda_e =", round(lam["lambda_e"], 4),
    " lambda_d =", round(lam["lambda_d"], 4), "\n")
boin_bounds <- function(nj, le = unname(lam["lambda_e"]), ld = unname(lam["lambda_d"])) {
  c(n = nj, n_le = round(nj * le, 3), m_L = ceiling(nj * le) - 1,
    n_ld = round(nj * ld, 3), m_U = floor(nj * ld) + 1)
}
cat("整数边界 [m_L, m_U]：\n")
for (nj in c(3, 6, 9, 12)) {
  b <- boin_bounds(nj)
  cat("  n=", b["n"], ": n*lambda_e=", b["n_le"], " -> m_L=", b["m_L"],
      "; n*lambda_d=", b["n_ld"], " -> m_U=", b["m_U"], "\n", sep = "")
}
boin_dec <- function(y, n, le = unname(lam["lambda_e"]), ld = unname(lam["lambda_d"])) {
  if (y <= ceiling(n * le) - 1) "升"
  else if (y >= floor(n * ld) + 1) "降" else "留"
}
cat("n=6 的决策：")
for (yy in 1:3) cat("  ", yy, "/6 -> ", boin_dec(yy, 6), sep = "")
cat("\n")

## ---- 4. BMA-CRM 三骨架后验权重（图 7.4、练习 7.8） ----
bma_w <- function(y, n, ps, prior = rep(1 / length(ps), length(ps))) {
  lg <- sapply(seq_along(ps), function(k)
    y * log(ps[k]) + (n - y) * log(1 - ps[k]) + log(prior[k]))
  w <- exp(lg - max(lg)); w / sum(w)
}
ps <- c(0.12, 0.30, 0.55)
cat("\n[4] BMA 三骨架 p =", paste(ps, collapse = ", "), "\n")
for (yn in list(c(2, 6), c(0, 6), c(6, 6), c(9, 30))) {
  w <- bma_w(yn[1], yn[2], ps)
  cat("  y/n=", yn[1], "/", yn[2], ": w = (",
      paste(round(w, 4), collapse = ", "), ")  p_bar = ",
      round(sum(w * ps), 4), "\n", sep = "")
}

## ---- 5. 3+3 / BOIN 教学近似正确选择率（图 7.3、练习 7.9、7.16） ----
# 注意：这是精简的教学模拟，不等于原书或论文的正式比较。
curves <- list(
  c(0.05, 0.12, 0.30, 0.50, 0.70),
  c(0.02, 0.08, 0.18, 0.30, 0.55),
  c(0.10, 0.30, 0.45, 0.60, 0.75),
  c(0.01, 0.03, 0.07, 0.15, 0.30)
)
phi <- 0.3; N <- 24; R <- 300
sim33 <- function(pi, N, R) {
  truth <- which.min(abs(pi - phi)); ok <- 0; over <- 0; totN <- 0
  for (r in seq_len(R)) {
    j <- 1; used <- 0; cnt <- rep(0, 5); last <- 1
    while (used + 3 <= N) {
      y <- sum(runif(3) < pi[j]); cnt[j] <- cnt[j] + 3; used <- used + 3
      if (y >= 2) { last <- max(1, j - 1); break }
      if (y == 0) { last <- j; j <- min(5, j + 1); next }
      y2 <- sum(runif(3) < pi[j]); cnt[j] <- cnt[j] + 3; used <- used + 3
      if (y + y2 <= 1) { last <- j; j <- min(5, j + 1) } else { last <- max(1, j - 1); break }
    }
    if (last == truth) ok <- ok + 1
    over <- over + sum(cnt[pi > phi + 0.15]); totN <- totN + used
  }
  c(ok = ok / R, over = over / R, nbar = totN / R)
}
simBo <- function(pi, N, R, le = lam["lambda_e"], ld = lam["lambda_d"]) {
  truth <- which.min(abs(pi - phi)); ok <- 0; over <- 0; totN <- 0
  for (r in seq_len(R)) {
    j <- 1; used <- 0; cnt <- rep(0, 5); dlt <- rep(0, 5)
    while (used + 3 <= N) {
      yy <- sum(runif(3) < pi[j]); cnt[j] <- cnt[j] + 3; dlt[j] <- dlt[j] + yy; used <- used + 3
      ph <- dlt[j] / cnt[j]
      if (ph >= ld) j <- max(1, j - 1) else if (ph <= le) j <- min(5, j + 1)
    }
    if (j == truth) ok <- ok + 1
    over <- over + sum(cnt[pi > phi + 0.15]); totN <- totN + used
  }
  c(ok = ok / R, over = over / R, nbar = totN / R)
}
cat("\n[5] 教学近似正确选择率（N=24, R=300, 4 条曲线）\n")
for (s in seq_along(curves)) {
  r33 <- sim33(curves[[s]], N, R); rBo <- simBo(curves[[s]], N, R)
  cat("  曲线", s, ": 3+3 ok=", round(r33["ok"], 3), " over=", round(r33["over"], 1),
      " nbar=", round(r33["nbar"], 1),
      " | BOIN ok=", round(rBo["ok"], 3), " over=", round(rBo["over"], 1),
      " nbar=", round(rBo["nbar"], 1), "\n", sep = "")
}
cat("  说明：须同时报正确率、过毒暴露与平均样本量，且跨多条曲线；正式选设计见第 8 章 8.4 事前模拟。\n")

## ---- 6. EWOC：alpha 分位数与不对称损失（练习 7.13） ----
# 教学构造：设 MTD 的后验分布为 Gamma(shape=9, rate=3)（均值 3，右偏）。
shape <- 9; rate <- 3; alpha <- 0.25
m_q <- qgamma(alpha, shape, rate)
loss <- function(m) {
  # L(m,M)=alpha*(M-m)_+ + (1-alpha)*(m-M)_+；用数值积分求期望损失
  integrate(function(M) alpha * pmax(M - m, 0) * dgamma(M, shape, rate),
            lower = 0, upper = Inf)$value +
    integrate(function(M) (1 - alpha) * pmax(m - M, 0) * dgamma(M, shape, rate),
              lower = 0, upper = Inf)$value
}
grid <- seq(0.5, 6, by = 0.01)
m_star <- grid[which.min(sapply(grid, loss))]
cat("\n[6] EWOC 分位数规则（教学后验 Gamma(9,3), alpha=0.25）\n")
cat("Pr(M<=m|y)=alpha 的分位点 qgamma =", round(m_q, 4), "\n")
cat("数值最小化期望损失得到 m* =", round(m_star, 4),
    "；Pr(M<=m*) =", round(pgamma(m_star, shape, rate), 4), "\n")
cat("alpha=0.5 时中位数 =", round(qgamma(0.5, shape, rate), 4),
    "（对称损失退化为中位数）\n")

cat("\n完成。\n")
