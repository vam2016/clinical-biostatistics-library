# chapter-04.R
# Multiple Testing Problems in Pharmaceutical Statistics, Chapter 4
# 临床试验中的多终点分析
# 运行环境：R 4.6.0，mvtnorm（本机已安装）
# 数据取自原书表 4.3、4.4；模拟表 4.1/4.2 不复算，只复算确定性公式。

suppressPackageStartupMessages(library(mvtnorm))

cat("R", paste(R.version$major, R.version$minor, sep = "."),
    "| mvtnorm", as.character(packageVersion("mvtnorm")), "\n\n")

# ---------------------------------------------------------------------------
# 1. 骨关节炎试验：t、OLS、p 值与相关阈值
# ---------------------------------------------------------------------------
cat("== 1. Osteoarthritis: t, OLS, p, correlation threshold ==\n")

n1 <- 88; n2 <- 90
t1 <- (59 - 35) / (96 * sqrt(1 / n1 + 1 / n2))
t2 <- (202 - 111) / (278 * sqrt(1 / n1 + 1 / n2))
cat("t1, t2:                   ", sprintf("%.4f %.4f", t1, t2), "\n")

rho_hat <- 0.36
t_ols <- (t1 + t2) / sqrt(2 + 2 * rho_hat)
nu_lt <- 0.5 * (n1 + n2 - 2) * (1 + 1 / 4)
p_ols <- 1 - pt(t_ols, nu_lt)
cat("t_OLS:                    ", sprintf("%.4f", t_ols), "\n")
cat("df (Logan-Tamhane):       ", sprintf("%.2f", nu_lt), "\n")
cat("one-sided p:              ", sprintf("%.4f", p_ols), "\n")

rho_root <- uniroot(function(r)
  1 - pt((t1 + t2) / sqrt(2 + 2 * r), nu_lt) - 0.025,
  c(0, 0.99))$root
cat("rho at p = 0.025:         ", sprintf("%.4f", rho_root), "\n\n")

# ---------------------------------------------------------------------------
# 2. 阿尔茨海默试验：Tamhane-Logan 的 t 与临界值
# ---------------------------------------------------------------------------
cat("== 2. Alzheimer: superiority and noninferiority t ==\n")

n1 <- 167; n2 <- 161
se1 <- 7.4 * sqrt(1 / n1 + 1 / n2)
se2 <- 1.1 * sqrt(1 / n1 + 1 / n2)

tS <- c((2.5 - 0.5) / se1, (4.4 - 4.2) / se2)
tN <- c((2.5 - 0.5 + 0.8) / se1, (4.4 - 4.2 + 0.1) / se2)
cat("tS:                       ", sprintf("%.3f", tS), "\n")
cat("tN:                       ", sprintf("%.3f", tN), "\n")

cS <- qt(1 - 0.025 / 2, 326)
cN <- qt(1 - 0.025, 326)
cat("cS = t(0.9875, 326):      ", sprintf("%.4f", cS), "\n")
cat("cN = t(0.975, 326):       ", sprintf("%.4f", cN), "\n")
cat("SN reject:                ", max(tS) >= cS && min(tN) >= cN, "\n")
cat("superior endpoints:       ", which(tS >= cN), "\n")
cat("min test reject:          ", min(tS) >= cN, "\n\n")

# ---------------------------------------------------------------------------
# 3. PAAS 与 4A：alpha 分配
# ---------------------------------------------------------------------------
cat("== 3. PAAS and 4A alpha allocation ==\n")

alpha <- 0.05; alpha1 <- 0.045
paas <- 1 - (1 - alpha) / (1 - alpha1)
cat("PAAS alpha2:              ", sprintf("%.5f", paas), "\n")

cond <- alpha1 + alpha1^2 / 1 - alpha1^3 / 1
astar <- if (cond <= alpha) {
  alpha1 * (1 - sqrt(2 - alpha1 / 1 - alpha / alpha1))^2
} else {
  alpha1 * (alpha - alpha1) / (1 - alpha1)
}
cat("4A alpha*:                ", sprintf("%.6f", astar), "\n")
for (p in c(0.05, 0.10, 0.244)) {
  a2 <- if (p <= alpha1) alpha else min(astar / p^2, alpha1)
  cat(sprintf("p1 = %.3f: alpha2 = %.5f\n", p, a2))
}
cat("\n")

# ---------------------------------------------------------------------------
# 4. min 检验的样本量乘子（复算图 4.2）
# ---------------------------------------------------------------------------
cat("== 4. Min test sample size multipliers ==\n")

crit <- qnorm(0.975)
power_min <- function(delta, m, rho) {
  R <- matrix(rho, m, m) + (1 - rho) * diag(m)
  pmvnorm(lower = rep(crit - delta, m), upper = rep(Inf, m),
          mean = rep(0, m), corr = R)
}

multiplier <- function(m, rho) {
  delta <- uniroot(function(d) power_min(d, m, rho) - 0.80, c(0, 10))$root
  (delta / (qnorm(0.975) + qnorm(0.80)))^2
}

for (m in c(2, 4)) {
  for (rho in c(0, 0.2, 0.5)) {
    cat(sprintf("m = %d, rho = %.1f: multiplier = %.3f\n",
                m, rho, multiplier(m, rho)))
  }
}
cat("\n")

# ---------------------------------------------------------------------------
# 5. GLS 权重与操作化效应量（图 4.2 的配置）
# ---------------------------------------------------------------------------
cat("== 5. GLS weights and operational effect sizes ==\n")

lam <- c(0.5, 0.2, 0.2)
for (rho in c(0.5, 0.9)) {
  R <- matrix(c(1, rho, rho,
                rho, 1, 0.1,
                rho, 0.1, 1), 3, 3, byrow = TRUE)
  RinvJ <- solve(R) %*% rep(1, 3)
  w <- as.numeric(RinvJ / sum(RinvJ))
  lam_ols <- sum(lam) / sqrt(sum(R))
  lam_gls <- sum(RinvJ * lam) / sqrt(sum(RinvJ))
  cat(sprintf("rho = %.1f\n", rho))
  cat("  GLS weights:            ", sprintf("%.3f", w), "\n")
  cat("  Lambda_OLS, Lambda_GLS: ", sprintf("%.3f %.3f", lam_ols, lam_gls), "\n")
}
