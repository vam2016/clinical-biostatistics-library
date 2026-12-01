# 第 19 章　主要分层（principal stratification）
# 复算：主要层比例的可识别界、单调性的可检验含义、ER 下的 IV/CACE 恒等式、
#       朴素完成者比较的选择偏倚、敏感性参数与转折点
# 仅用 base R。运行环境：R 4.6.0 (2026-04-24)。

# ---------------------------------------------------------------
# 1. 主要层比例：无假定下的界，与单调性下的点识别
# ---------------------------------------------------------------
# 四层（表 19.1）：pi1 = 两层都发生，pi2 = 仅对照组发生，pi3 = 仅试验组发生，
#                  pi4 = 两层都不发生。和恒为 1。
# 观测到的只有 a = P(S=1|Z=0) = pi1 + pi2，b = P(S=1|Z=1) = pi1 + pi3。
obs_ab <- function(pi1, pi2, pi3, pi4) c(a = pi1 + pi2, b = pi1 + pi3)
bounds_pi4 <- function(pi1, pi2, pi3, pi4) {
  o <- obs_ab(pi1, pi2, pi3, pi4)
  c(a = o[["a"]], b = o[["b"]],
    lo = max(0, 1 - o[["a"]] - o[["b"]]),
    hi = min(1 - o[["a"]], 1 - o[["b"]]))
}

cat("== 1. pi4（两层都不发生）的可识别性 ==\n")
cases <- list(
  list("单调性成立（pi2=0）", 0.20, 0.00, 0.30, 0.50),
  list("单调性违反（pi2=0.2）", 0.20, 0.20, 0.10, 0.50),
  list("四层均衡",             0.25, 0.25, 0.25, 0.25),
  list("pi3 与 pi4 互换",      0.50, 0.00, 0.50, 0.00)
)
for (cs in cases) {
  nm <- cs[[1]]; pi1 <- cs[[2]]; pi2 <- cs[[3]]; pi3 <- cs[[4]]; pi4 <- cs[[5]]
  b <- bounds_pi4(pi1, pi2, pi3, pi4)
  # S(1)>=S(0) 等价于 pi2=0，要求 b>=a，此时 pi4 = 1-b
  # S(0)>=S(1) 等价于 pi3=0，要求 a>=b，此时 pi4 = 1-a
  est13 <- if (b[["b"]] >= b[["a"]]) sprintf("%.2f", 1 - b[["b"]]) else "不相容  "
  est04 <- if (b[["a"]] >= b[["b"]]) sprintf("%.2f", 1 - b[["a"]]) else "不相容  "
  cat(sprintf("%-22s 真值 %.2f | a=%.2f b=%.2f | 无假定界 [%.2f, %.2f]（宽 %.2f）| S(1)>=S(0) 给 %s | S(0)>=S(1) 给 %s\n",
              nm, pi4, b[["a"]], b[["b"]], b[["lo"]], b[["hi"]], b[["hi"]] - b[["lo"]],
              est13, est04))
}

cat("\n单调性的可检验含义：S(1)>=S(0) 要求 b>=a；S(0)>=S(1) 要求 a>=b。\n")
for (cs in cases) {
  b <- bounds_pi4(cs[[2]], cs[[3]], cs[[4]], cs[[5]])
  cat(sprintf("  %-22s a=%.2f b=%.2f -> %s\n", cs[[1]], b[["a"]], b[["b"]],
              ifelse(b[["b"]] >= b[["a"]], "与 S(1)>=S(0) 相容",
                     ifelse(b[["a"]] > b[["b"]], "只与 S(0)>=S(1) 相容", "都不相容"))))
}

# ---------------------------------------------------------------
# 2. ER 下的 IV 恒等式：ITT = pi3 * CACE
# ---------------------------------------------------------------
# 设 pi2 = 0（单调性），ER 下 S1 与 S4 内治疗效应为 0，只有 S3 有效应 tau3。
# 则 ITT = pi3 * tau3，于是 CACE = ITT / pi3；pi3 = P(S=1|Z=1) - P(S=1|Z=0)。
pi1 <- 0.20; pi3 <- 0.30; pi4 <- 0.50; tau3 <- 2.0
P_S1_Z1 <- pi1 + pi3          # 试验组发生 ICE
P_S1_Z0 <- pi1                # 对照组发生 ICE
pi3_hat <- P_S1_Z1 - P_S1_Z0
itt <- pi3 * tau3
cat(sprintf("\n== 2. ER + 单调性下的 CACE ==\n"))
cat(sprintf("pi3 由观测比例差识别：%.2f - %.2f = %.2f\n", P_S1_Z1, P_S1_Z0, pi3_hat))
cat(sprintf("ITT = pi3 * tau3 = %.2f * %.2f = %.2f；CACE = ITT/pi3 = %.2f\n",
            pi3, tau3, itt, itt / pi3_hat))

# 模拟核对
set.seed(20261020)
n <- 400000
stratum <- sample(1:4, n, replace = TRUE, prob = c(pi1, 0, pi3, pi4))
Z <- rbinom(n, 1, 0.5)
S <- as.integer((stratum == 1) | (stratum == 3 & Z == 1))
Y <- 50 + tau3 * Z * (stratum == 3) + rnorm(n, 0, 1)
itt_sim <- mean(Y[Z == 1]) - mean(Y[Z == 0])
pi3_sim <- mean(S[Z == 1] == 1) - mean(S[Z == 0] == 1)
cat(sprintf("模拟：ITT %.4f（真值 %.4f）| pi3 %.4f（真值 %.4f）| CACE %.4f（真值 %.4f）\n",
            itt_sim, itt, pi3_sim, pi3, itt_sim / pi3_sim, tau3))
cat(sprintf("直接比较 S3 层（用真实层别，仅作核对）：%.4f\n",
            mean(Y[stratum == 3 & Z == 1]) - mean(Y[stratum == 3 & Z == 0])))

# ---------------------------------------------------------------
# 3. 朴素「完成者」比较的选择偏倚（图 19-A 的模型）
# ---------------------------------------------------------------
# u ~ U(0,1) 为潜在耐受性；u < p_z 时在 z 组因不耐受中止。
# 单调性由构造保证：p1 >= p0 => S1={u<p0}, S3={p0<=u<p1}, S4={u>=p1}, S2 为空。
# 结局 Y = mu + (tau0 + delta*u)*Z + gamma*u + eps。
# 精确式：
#   ITT          = tau0 + delta/2
#   S4 主层效应  = tau0 + delta*(1+p1)/2
#   朴素完成者   = tau0 + delta*(1+p1)/2 + gamma*(p1-p0)/2
cat("\n== 3. 朴素完成者比较的偏倚 ==\n")
fml <- function(p0, p1, gamma, tau0, delta) {
  c(ITT = tau0 + delta / 2,
    S4 = tau0 + delta * (1 + p1) / 2,
    naive = tau0 + delta * (1 + p1) / 2 + gamma * (p1 - p0) / 2,
    bias = gamma * (p1 - p0) / 2)
}
for (cfg in list(c(0.20, 0.50, 10, 0, 0), c(0.20, 0.50, 10, 0, 4),
                 c(0.20, 0.20, 10, 0, 0), c(0.20, 0.50, 0, 0, 4))) {
  v <- fml(cfg[1], cfg[2], cfg[3], cfg[4], cfg[5])
  cat(sprintf("p0=%.2f p1=%.2f gamma=%.1f tau0=%.1f delta=%.1f -> ITT %.2f | S4 %.2f | 朴素 %.2f | 偏倚 %.2f\n",
              cfg[1], cfg[2], cfg[3], cfg[4], cfg[5], v[["ITT"]], v[["S4"]], v[["naive"]], v[["bias"]]))
}

# 模拟核对（p0=0.2, p1=0.5, gamma=10, delta=4）
p0 <- 0.20; p1 <- 0.50; gamma <- 10; tau0 <- 0; delta <- 4; mu <- 50
set.seed(20261020)
n <- 400000
Z <- rep(0:1, each = n)
u <- runif(2 * n)
pz <- ifelse(Z == 1, p1, p0)
ice <- u < pz
Y <- mu + (tau0 + delta * u) * Z + gamma * u + rnorm(2 * n, 0, 1)
s4 <- u >= p1
cat(sprintf("模拟：ITT %.4f | S4 主层效应 %.4f | 朴素完成者 %.4f\n",
            mean(Y[Z == 1]) - mean(Y[Z == 0]),
            mean(Y[Z == 1 & s4]) - mean(Y[Z == 0 & s4]),
            mean(Y[Z == 1 & !ice]) - mean(Y[Z == 0 & !ice])))
cat(sprintf("层比例：S1 %.3f S3 %.3f S4 %.3f；对照完成者 %.3f，试验完成者 %.3f\n",
            p0, p1 - p0, 1 - p1, mean(!ice[Z == 0]), mean(!ice[Z == 1])))

# ---------------------------------------------------------------
# 4. 敏感性参数与转折点（Chiba & VanderWeele 式）
# ---------------------------------------------------------------
# 朴素差减去敏感性参数 lambda 得调整后估计；求使估计恰为 0 的 lambda。
cat("\n== 4. 敏感性参数与转折点 ==\n")
naive <- 1.5
for (lam in c(0, 0.5, 1.0, 1.5, 2.0)) {
  cat(sprintf("  lambda=%.1f -> 调整后 S4 效应 %.1f\n", lam, naive - lam))
}
cat(sprintf("转折点：lambda = %.1f 时结论翻转为无效应\n", naive))

# ---------------------------------------------------------------
# 5. 主要层的有效样本量
# ---------------------------------------------------------------
cat("\n== 5. S4 层的有效样本比例 ==\n")
for (p1v in c(0.2, 0.5, 0.8)) {
  cat(sprintf("  p1=%.1f -> S4 占 %.0f%%，与全样本相比标准误约放大 %.2f 倍\n",
              p1v, 100 * (1 - p1v), 1 / sqrt(1 - p1v)))
}
