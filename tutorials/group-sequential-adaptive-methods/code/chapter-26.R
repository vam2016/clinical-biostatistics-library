# 第 26 章复算：治疗选择与检验——无缝 II/III 期试验
# 运行环境：R 4.6.0（2026-11-05 实际运行）
# 依赖：base R；mvtnorm 仅用于交叉核对 Dunnett 积分。
# 说明：表 26.1 的 P/Z 值取自原书（Jennison & Turnbull, 2007 的教学示例）；
#       其余数值为本讲按原书公式复算。非最大选择算例为教学构造。

## ---- 0. 工具函数 ----
# 等相关（rho=0.5）多元正态的 Dunnett 上尾概率：
# P(max Z_j >= c) = 1 - E[Phi((c - sqrt(rho) U)/sqrt(1-rho))^k]
pd_eq <- function(k, c, rho = 0.5) {
  if (k == 1) return(pnorm(c, lower.tail = FALSE))
  f <- function(u) dnorm(u) * pnorm((c - sqrt(rho) * u) / sqrt(1 - rho))^k
  1 - integrate(f, -8, 8, rel.tol = 1e-10, subdivisions = 500)$value
}

simes <- function(p) min(sort(p) * length(p) / seq_along(p))

invnorm_p <- function(p, w) {
  z <- sum(w * qnorm(1 - p))
  1 - pnorm(z)
}

## ---- 1. 表 26.1 与阶段 1 交集 P 值 ----
p1 <- c(0.20, 0.04, 0.05, 0.03)
z1 <- qnorm(1 - p1)
p2 <- 0.04
z2 <- qnorm(1 - p2)

cat("== 26.2 表 26.1 数据 ==\n")
cat(sprintf("Phase II P: %s\n", paste(sprintf("%.2f", p1), collapse = ", ")))
cat(sprintf("Phase II Z: %s\n", paste(sprintf("%.4f", z1), collapse = ", ")))
cat(sprintf("Phase III P=%.2f, Z=%.4f\n", p2, z2))

subsets <- list()
for (m in 1:4) {
  cmb <- combn(1:3, m - 1)
  for (j in seq_len(ncol(cmb))) subsets[[length(subsets) + 1]] <- sort(c(4, cmb[, j]))
}

tab <- do.call(rbind, lapply(subsets, function(J) {
  data.frame(
    J = paste(J, collapse = ","),
    m = length(J),
    bonf = length(J) * min(p1[J]),
    simes = simes(p1[J]),
    dunnett = pd_eq(length(J), max(z1[J])),
    max_z = max(z1[J])
  )
}))
cat("\n== 26.2 阶段 1 交集 P 值 ==\n")
print(tab, row.names = FALSE, digits = 9)

max_simes <- max(tab$simes)
max_dunnett <- max(tab$dunnett)
cat(sprintf("\nmax Simes = %.9f at J={%s}\n", max_simes,
            tab$J[which.max(tab$simes)]))
cat(sprintf("max Dunnett = %.9f at J={%s}\n", max_dunnett,
            tab$J[which.max(tab$dunnett)]))

## ---- 2. 组合检验 ----
w1 <- sqrt(100 / 600)
w2 <- sqrt(500 / 600)
cat(sprintf("\n== 26.2 组合检验：w1=%.9f, w2=%.9f, w1^2+w2^2=%.12f ==\n",
            w1, w2, w1^2 + w2^2))

comb <- data.frame(
  intersection = c("Simes", "Dunnett"),
  p1 = c(max_simes, max_dunnett),
  p2 = p2
)
comb$invchi_stat <- -2 * log(comb$p1 * comb$p2)
comb$invchi_p <- pchisq(comb$invchi_stat, df = 4, lower.tail = FALSE)
comb$invnorm_Z <- w1 * qnorm(1 - comb$p1) + w2 * qnorm(1 - comb$p2)
comb$invnorm_p <- pnorm(comb$invnorm_Z, lower.tail = FALSE)
comb$reject <- with(comb, invchi_p <= 0.025 & invnorm_p <= 0.025)
print(comb, row.names = FALSE, digits = 9)

cat(sprintf("\nStage-2 only: p=%.4f > 0.025, so Phase II data are decisive here.\n", p2))

## ---- 3. TSE：C2 与示例 ----
## 零假设下，给定对照均值 m0，theta1_i ~ N(-m0, sigma2/n1) 独立；
## 最大值的密度为 p * phi((x+m0)/s1c) * Phi((x+m0)/s1c)^(p-1)。
## T = (n1 x + n2 theta2)/(n1+n2)，给定 x 时
## T ~ N(n1 x/(n1+n2), (sqrt(2 sigma2 n2)/(n1+n2))^2)。
tse_prob <- function(C2, n1 = 100, n2 = 500, n0 = 100,
                     sigma2 = 12.5, p = 4) {
  s1c <- sqrt(sigma2 / n1)
  s0 <- sqrt(sigma2 / n0)
  sT <- sqrt(2 * sigma2 * n2) / (n1 + n2)
  inner <- function(m0) {
    integrate(function(x) {
      p * dnorm(x, -m0, s1c) * pnorm((x + m0) / s1c)^(p - 1) *
        pnorm((C2 - n1 * x / (n1 + n2)) / sT, lower.tail = FALSE)
    }, 0, Inf, rel.tol = 1e-9, subdivisions = 1000)$value
  }
  integrate(function(m0) dnorm(m0, 0, s0) * Vectorize(inner)(m0),
            -8 * s0, 8 * s0, rel.tol = 1e-7, subdivisions = 1000)$value
}

C2 <- uniroot(function(C) tse_prob(C) - 0.025, c(0.40, 0.50), tol = 1e-8)$root
cat(sprintf("\n== 26.3 TSE ==\nC2 = %.9f; check P = %.9f\n", C2, tse_prob(C2)))

theta1_obs <- z1[4] * sqrt(2 * 12.5 / 100)
theta2_obs <- z2 * sqrt(2 * 12.5 / 500)
T_obs <- (100 * theta1_obs + 500 * theta2_obs) / 600
z_pool <- T_obs / sqrt(2 * 12.5 / 600)
z_bound <- C2 / sqrt(2 * 12.5 / 600)
cat(sprintf("theta1_4 = %.6f, theta2_4 = %.6f, T = %.6f\n",
            theta1_obs, theta2_obs, T_obs))
cat(sprintf("pooled Z = %.6f, effective boundary = %.6f, z_alpha = %.6f\n",
            z_pool, z_bound, qnorm(0.975)))
cat(sprintf("reject? %s\n", ifelse(T_obs >= C2, "yes", "no")))

## ---- 4. 表 26.1 的相容上侧置信区间 ----
PD <- function(k, cc) pd_eq(k, cc)
ci_lower <- function(theta2, alpha = 0.025, theta1 = theta1_obs,
                     n1 = 100, n2 = 500, sigma2 = 12.5, p = 4) {
  ww1 <- sqrt(n1 / (n1 + n2))
  ww2 <- sqrt(n2 / (n1 + n2))
  s1 <- sqrt(2 * sigma2 / n1)
  s2 <- sqrt(2 * sigma2 / n2)
  f <- function(theta) {
    pp <- PD(p, (theta1 - theta) / s1)
    ww1 * qnorm(pmax(1e-15, 1 - pp)) + ww2 * ((theta2 - theta) / s2) -
      qnorm(1 - alpha)
  }
  uniroot(f, c(-2, 2), tol = 1e-10)$root
}

ci_obs <- ci_lower(theta2_obs)
ci_med <- ci_lower(theta2_obs, alpha = 0.5)
mle <- (theta1_obs + 5 * theta2_obs) / 6
var_mle <- (1 / 6)^2 * 0.25 + (5 / 6)^2 * (2 * 12.5 / 500)
naive_lower <- mle - qnorm(0.975) * sqrt(var_mle)
cat(sprintf("\n== 26.6.3 置信区间 ==\n"))
cat(sprintf("theta_L = %.9f\n", ci_obs))
cat(sprintf("median-unbiased = %.9f\n", ci_med))
cat(sprintf("MLE = %.9f, var = %.9f, naive lower = %.9f\n",
            mle, var_mle, naive_lower))
cat(sprintf("price of selection = %.9f\n", naive_lower - ci_obs))

## ---- 5. 非最大选择的教学构造 ----
## 治疗 1 的 II 期估计最高（z=2.30），但治疗 2（z=1.90）因安全性进入 III 期；
## III 期 z2=1.52。比较“只检验、不给置信区间”与“同时给置信区间”的分析。
z_nonmax <- c(2.30, 1.90, 1.20, 0.80)
pd_ci <- pd_eq(4, z_nonmax[2])
pd_test <- max(pd_eq(4, z_nonmax[1]), pd_eq(3, z_nonmax[2]))
z2_nonmax <- 1.52
comb_nonmax <- function(pp) {
  Z <- w1 * qnorm(1 - pp) + w2 * z2_nonmax
  c(Z = Z, p = pnorm(Z, lower.tail = FALSE))
}
cat("\n== 26.6.3 非最大选择（教学构造）==\n")
cat(sprintf("PD(4, 2.30)=%.9f, PD(4, 1.90)=%.9f, PD(3, 1.90)=%.9f\n",
            pd_eq(4, 2.30), pd_ci, pd_eq(3, 1.90)))
cat(sprintf("CI analysis p1=%.9f -> Z=%.6f, p=%.9f\n",
            pd_ci, comb_nonmax(pd_ci)["Z"], comb_nonmax(pd_ci)["p"]))
cat(sprintf("test-only p1=%.9f -> Z=%.6f, p=%.9f\n",
            pd_test, comb_nonmax(pd_test)["Z"], comb_nonmax(pd_test)["p"]))
cat(sprintf("z2 threshold: CI %.6f, test-only %.6f\n",
            (qnorm(0.975) - w1 * qnorm(1 - pd_ci)) / w2,
            (qnorm(0.975) - w1 * qnorm(1 - pd_test)) / w2))

## ---- 6. 选择偏倚的直观数字 ----
## 全局零假设下，p 个等相关 Z 的最大值超过 1.96 的概率。
max_z_prob <- function(c, p, rho = 0.5) pd_eq(p, c, rho)
cat(sprintf("\n== 选择偏倚 ==\nP(max of 4 equicorrelated Z >= 1.96) = %.9f\n",
            max_z_prob(1.96, 4)))
cat(sprintf("P(max of 4 independent Z >= 1.96) = %.9f\n",
            1 - pnorm(1.96)^4))

## ---- 7. 导出图数据 ----
dir.create("data", showWarnings = FALSE)
fmt <- function(x, d = 6) paste(sprintf(paste0("%.", d, "f"), x), collapse = ",")

# 组合检验边界曲线
p1_grid <- seq(0.005, 0.20, length.out = 200)
c2_invchi <- exp(-qchisq(0.975, 4) / 2)
p2_invchi <- pmin(0.15, c2_invchi / p1_grid)
p2_invnorm <- 1 - pnorm((qnorm(0.975) - w1 * qnorm(1 - p1_grid)) / w2)

# TSE / CTP 所需阶段 2 Z
z1_grid <- seq(0.20, 3.00, length.out = 200)
z2_tse <- (C2 * 600 / sqrt(2 * 12.5) - z1_grid * sqrt(100)) / sqrt(500)
z2_ctp <- sapply(z1_grid, function(zz) {
  (qnorm(0.975) - w1 * qnorm(pmax(1e-15, 1 - pd_eq(4, zz)))) / w2
})
z2_naive <- rep(qnorm(0.975), length(z1_grid))

# 置信区间曲线
theta2_grid <- seq(0, 1.0, length.out = 1001)
ci_curve <- sapply(theta2_grid, ci_lower)
naive_curve <- (theta1_obs + 5 * theta2_grid) / 6 -
  qnorm(0.975) * sqrt((1 / 6)^2 * 0.25 + (5 / 6)^2 * 0.05)
mle_curve <- (theta1_obs + 5 * theta2_grid) / 6

write.csv(tab, "data/ch26-subsets.csv", row.names = FALSE)
write.csv(comb, "data/ch26-combination.csv", row.names = FALSE)
write.csv(data.frame(theta2 = theta2_grid, adjusted = ci_curve,
                     naive = naive_curve, mle = mle_curve),
          "data/ch26-ci.csv", row.names = FALSE)

js <- c(
  "window.CH26 = {",
  sprintf("  alpha: 0.025, p: [%s], z: [%s], p2: %.9f, z2: %.9f,",
          fmt(p1, 6), fmt(z1, 6), p2, z2),
  sprintf("  w1: %.9f, w2: %.9f, maxSimes: %.9f, maxDunnett: %.9f,",
          w1, w2, max_simes, max_dunnett),
  sprintf("  subsets: [%s],", paste(sprintf(
    "{J:[%s],label:\"{%s}\",m:%d,bonf:%.9f,simes:%.9f,dunnett:%.9f}",
    sapply(subsets, paste, collapse = ","),
    sapply(subsets, paste, collapse = ","),
    tab$m, tab$bonf, tab$simes, tab$dunnett), collapse = ",")),
  sprintf("  combos: {invchiSimes:{stat:%.9f,p:%.9f},invchiDunnett:{stat:%.9f,p:%.9f},invnormSimes:{Z:%.9f,p:%.9f},invnormDunnett:{Z:%.9f,p:%.9f}},",
          comb$invchi_stat[1], comb$invchi_p[1],
          comb$invchi_stat[2], comb$invchi_p[2],
          comb$invnorm_Z[1], comb$invnorm_p[1],
          comb$invnorm_Z[2], comb$invnorm_p[2]),
  sprintf("  tse: {C1:0,C2:%.9f,T:%.9f,zPool:%.9f,zBound:%.9f,theta1:%.9f,theta2:%.9f},",
          C2, T_obs, z_pool, z_bound, theta1_obs, theta2_obs),
  sprintf("  ci: {lower:%.9f,median:%.9f,mle:%.9f,naive:%.9f},",
          ci_obs, ci_med, mle, naive_lower),
  sprintf("  nonmax: {z:[%s],pdCI:%.9f,pdTest:%.9f,z2:%.2f,pCI:%.9f,pTest:%.9f,z2CI:%.9f,z2Test:%.9f},",
          fmt(z_nonmax, 3), pd_ci, pd_test, z2_nonmax,
          comb_nonmax(pd_ci)["p"], comb_nonmax(pd_test)["p"],
          (qnorm(0.975) - w1 * qnorm(1 - pd_ci)) / w2,
          (qnorm(0.975) - w1 * qnorm(1 - pd_test)) / w2),
  sprintf("  curves: {p1:[%s],p2Invchi:[%s],p2Invnorm:[%s],z1:[%s],z2Tse:[%s],z2Ctp:[%s],z2Naive:[%s],theta2:[%s],ci:[%s],naiveCI:[%s],mle:[%s]},",
          fmt(p1_grid, 4), fmt(p2_invchi, 6), fmt(p2_invnorm, 6),
          fmt(z1_grid, 4), fmt(z2_tse, 6), fmt(z2_ctp, 6), fmt(z2_naive, 6),
          fmt(theta2_grid, 4), fmt(ci_curve, 6), fmt(naive_curve, 6),
          fmt(mle_curve, 6)),
  sprintf("  notes: {maxZ4:%.9f, maxZ4indep:%.9f}",
          max_z_prob(1.96, 4), 1 - pnorm(1.96)^4),
  "};"
)
writeLines(js, "assets/ch26-data.js")
cat("\n已写出 data/ch26-subsets.csv、data/ch26-combination.csv、data/ch26-ci.csv 与 assets/ch26-data.js\n")
