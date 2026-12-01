# 第 17 章　复发事件
# 复算：表 17.2 的粗比值、表 17.3 的区间、治疗策略估计的粗重建、
#       图 17-A 的率比函数、图 17-B 的闭式解与模拟核对
# 仅用 base R。运行环境：R 4.6.0 (2026-04-24)。

# ---------------------------------------------------------------
# 1. 表 17.1 与表 17.2：缺失比例、粗比值、按治疗天数的率比
# ---------------------------------------------------------------
cat("== 表 17.1 / 17.2 ==\n")
n0 <- 609; n1 <- 612; ice0 <- 42; ice1 <- 42; cen0 <- 45; cen1 <- 46
cat(sprintf("伴发事件比例: %.1f%% / %.1f%%\n", 100 * ice0 / n0, 100 * ice1 / n1))
cat(sprintf("行政删失比例: %.1f%% / %.1f%%\n", 100 * cen0 / n0, 100 * cen1 / n1))
cat(sprintf("合计缺失比例: %.1f%% / %.1f%%\n", 100 * (ice0 + cen0) / n0, 100 * (ice1 + cen1) / n1))

m0 <- 0.384; m1 <- 0.294          # 对照组、X 药组的平均加重次数
d0 <- 169;   d1 <- 171            # 平均接受随机化治疗的天数
Tmax <- 26 * 7                    # 26 周 = 182 天
cat(sprintf("粗均值比: %.4f / %.4f = %.4f\n", m1, m0, m1 / m0))
cat(sprintf("按治疗天数的率比: (%.3f/%d) / (%.3f/%d) = %.4f\n",
            m1, d1, m0, d0, (m1 / d1) / (m0 / d0)))
cat(sprintf("每周率: 对照 %.4f, X 药 %.4f\n", m0 / (d0 / 7), m1 / (d1 / 7)))
cat(sprintf("平均暴露占 26 周的比例: 对照 %.1f%%, X 药 %.1f%%\n",
            100 * d0 / Tmax, 100 * d1 / Tmax))

# ---------------------------------------------------------------
# 2. 表 17.3 的三个区间是否跨 1
# ---------------------------------------------------------------
cat("\n== 表 17.3 ==\n")
tab <- data.frame(
  method = c("负二项模型", "多重填补 + 负二项", "IPW"),
  est    = c(0.740, 0.749, 0.780),
  lo     = c(0.562, 0.565, 0.577),
  hi     = c(0.973, 0.992, 1.050)
)
tab$cross1 <- tab$lo < 1 & tab$hi > 1
print(tab, row.names = FALSE)
cat(sprintf("跨 1 的方法: %s\n", paste(tab$method[tab$cross1], collapse = "、")))
cat(sprintf("三个点估计的极差: %.3f\n", max(tab$est) - min(tab$est)))

# ---------------------------------------------------------------
# 3. 治疗策略估计的粗重建（教学补充，不是原书 brms 分析）
# ---------------------------------------------------------------
# 假定缺失的那段暴露按「治疗期间观测到的率」延续：
#   E[N(182)] = 观测均值 + (182 - 平均治疗天数) * 每日观测率
cat("\n== 治疗策略的粗重建 ==\n")
r0 <- m0 / d0; r1 <- m1 / d1
ctrl_full <- m0 + (Tmax - d0) * r0
x_mar     <- m1 + (Tmax - d1) * r1     # X 药缺失全部按本组率外推
x_j2r     <- m1 + (Tmax - d1) * r0     # X 药缺失全部按对照组率外推
x_mix     <- m1 + (Tmax - d1) * (0.5 * r0 + 0.5 * r1)
# 按原书规则加权：42 名停药者按 J2R，46 名行政删失者按 MAR
w_miss    <- (ice1 * r0 + cen1 * r1) / (ice1 + cen1)
x_rule    <- m1 + (Tmax - d1) * w_miss
cat(sprintf("对照: 观测 %.4f -> 补满 26 周 %.4f\n", m0, ctrl_full))
cat(sprintf("X 药: MAR %.4f | J2R %.4f | 各半 %.4f | 按 42:46 加权 %.4f\n",
            x_mar, x_j2r, x_mix, x_rule))
cat(sprintf("比值: MAR %.4f | J2R %.4f | 各半 %.4f | 按 42:46 加权 %.4f\n",
            x_mar / ctrl_full, x_j2r / ctrl_full, x_mix / ctrl_full, x_rule / ctrl_full))
cat(sprintf("原书报告的治疗策略估计 0.766 落在 [%.4f, %.4f] 内: %s\n",
            min(x_mar / ctrl_full, x_j2r / ctrl_full),
            max(x_mar / ctrl_full, x_j2r / ctrl_full),
            ifelse(0.766 > min(x_mar / ctrl_full, x_j2r / ctrl_full) &&
                   0.766 < max(x_mar / ctrl_full, x_j2r / ctrl_full), "是", "否")))

# ---------------------------------------------------------------
# 4. 图 17-A：率比随时间变化时的三个汇总量
# ---------------------------------------------------------------
# 率比函数 RR(t) = exp(b0 + b1 * t/T)，对照 RR0(t) = 1。
# 均值函数 mu_i(T) = lambda * integral_0^T RR_i(t) dt
#                 = lambda * T * exp(b0) * (exp(b1) - 1) / b1   (b1 != 0)
mu <- function(lambda, T, b0, b1) {
  if (abs(b1) < 1e-10) return(lambda * T * exp(b0))
  lambda * T * exp(b0) * (exp(b1) - 1) / b1
}
cat("\n== 图 17-A ==\n")
lambda <- 0.384 / 26; T <- 26
for (cfg in list(c(0.75, 1), c(0.75, 2), c(1.00, 0.6), c(1.00, 1))) {
  b0 <- log(cfg[1]); b1 <- log(cfg[2])
  m_1 <- mu(lambda, T, b0, b1); m_0 <- mu(lambda, T, 0, 0)
  cat(sprintf("RR(0)=%.2f RR(T)=%.2f -> 累计计数比 %.4f（期初 %.2f，期末 %.2f）\n",
              exp(b0), exp(b0 + b1), m_1 / m_0, exp(b0), exp(b0 + b1)))
}
cat("手算核对：0.75 * (2-1)/log(2) =", sprintf("%.4f", 0.75 * (2 - 1) / log(2)), "\n")
cat("手算核对：(0.6-1)/log(0.6) =", sprintf("%.4f", (0.6 - 1) / log(0.6)), "\n")

# 对数平均 >= 几何平均：logmean(a) = (a-1)/log a >= sqrt(a)，等号仅在 a = 1
a <- exp(seq(-3, 3, by = 0.001))
lm <- ifelse(abs(a - 1) < 1e-12, 1, (a - 1) / log(a))
cat(sprintf("对数平均减几何平均：最小 %.3e（a=%.3f），最大 %.4f（a=%.3f）\n",
            min(lm - sqrt(a)), a[which.min(lm - sqrt(a))],
            max(lm - sqrt(a)), a[which.max(lm - sqrt(a))]))
cat(sprintf("a=2（RR 0.75 -> 1.50）时：累计比 %.4f，几何平均 %.4f，差 %.4f\n",
            0.75 * (2 - 1) / log(2), sqrt(0.75 * 1.50),
            0.75 * (2 - 1) / log(2) - sqrt(0.75 * 1.50)))

# ---------------------------------------------------------------
# 5. 图 17-B：治疗期间策略的选择偏倚（闭式解）
# ---------------------------------------------------------------
# 模型：患者脆弱性 u ~ Gamma(shape = 1/phi, scale = phi)，E[u] = 1, Var[u] = phi。
# 给定 u，事件过程是率为 lambda * u 的泊松过程；
# 中止时间是率为 delta * u^kappa 的指数变量，随访截断在 T。
# kappa = 0：中止与脆弱性独立；kappa = 1：中止风险与脆弱性成正比。
EN <- function(lambda, delta, phi, T, kappa) {
  if (kappa == 0) return(lambda / delta * (1 - exp(-delta * T)))
  lambda / delta * (1 - (1 + phi * delta * T)^(-1 / phi))
}
ET <- function(delta, phi, T, kappa) {
  if (kappa == 0) return((1 - exp(-delta * T)) / delta)
  a <- 1 / phi
  if (abs(1 - a) < 1e-8) return(log(1 + phi * delta * T) / (phi * delta))
  ((1 + phi * delta * T)^(1 - a) - 1) / ((1 - a) * phi * delta)
}
PD <- function(delta, phi, T, kappa) {   # 中止概率
  if (kappa == 0) return(1 - exp(-delta * T))
  1 - (1 + phi * delta * T)^(-1 / phi)
}

cat("\n== 图 17-B 的默认参数 ==\n")
lambda0 <- 0.384 / 26; T <- 26; phi <- 0.8; delta0 <- 0.01
for (kappa in c(0, 1)) {
  for (d1 in c(delta0, 0.02, 0.03)) {
    e0 <- EN(lambda0, delta0, phi, T, kappa); e1 <- EN(lambda0, d1, phi, T, kappa)
    t0 <- ET(delta0, phi, T, kappa);          t1 <- ET(d1, phi, T, kappa)
    cat(sprintf("kappa=%d delta1=%.2f | 中止 %.0f%%/%.0f%% | 时间 %.2f/%.2f | 计数比 %.4f | 率比 %.4f\n",
                kappa, d1, 100 * PD(delta0, phi, T, kappa), 100 * PD(d1, phi, T, kappa),
                t0, t1, e1 / e0, (e1 / t1) / (e0 / t0)))
  }
}

cat("\n== 图 17-B：真实率比不等于 1（kappa = 1, delta1 = 0.03）==\n")
for (rr in c(0.75, 1.00, 1.25)) {
  e0 <- EN(lambda0, delta0, phi, T, 1); e1 <- EN(lambda0 * rr, 0.03, phi, T, 1)
  t0 <- ET(delta0, phi, T, 1);          t1 <- ET(0.03, phi, T, 1)
  cat(sprintf("真实率比 %.2f -> 累计计数比 %.4f | 单位时间率比 %.4f\n",
              rr, e1 / e0, (e1 / t1) / (e0 / t0)))
}

# ---------------------------------------------------------------
# 6. 模拟核对闭式解（每组 40 万人）
# ---------------------------------------------------------------
set.seed(20261020)
sim <- function(lambda, delta, phi, T, kappa, n = 400000) {
  u <- rgamma(n, shape = 1 / phi, scale = phi)
  t <- pmin(T, rexp(n, rate = delta * u^kappa))
  ev <- rpois(n, lambda * u * t)
  c(mean_ev = mean(ev), mean_t = mean(t), p_disc = mean(t < T))
}
cat("\n== 模拟核对（每组 400,000 人，种子 20261020）==\n")
for (kappa in c(0, 1)) {
  for (d1 in c(delta0, 0.03)) {
    s0 <- sim(lambda0, delta0, phi, T, kappa)
    s1 <- sim(lambda0, d1, phi, T, kappa)
    cat(sprintf("kappa=%d delta1=%.2f 模拟: 计数比 %.4f 率比 %.4f | 时间 %.2f/%.2f | 中止 %.1f%%/%.1f%%\n",
                kappa, d1, s1[1] / s0[1], (s1[1] / s1[2]) / (s0[1] / s0[2]),
                s0[2], s1[2], 100 * s0[3], 100 * s1[3]))
    cat(sprintf("                          闭式: 计数比 %.4f 率比 %.4f | 时间 %.2f/%.2f | 中止 %.1f%%/%.1f%%\n",
                EN(lambda0, d1, phi, T, kappa) / EN(lambda0, delta0, phi, T, kappa),
                (EN(lambda0, d1, phi, T, kappa) / ET(d1, phi, T, kappa)) /
                  (EN(lambda0, delta0, phi, T, kappa) / ET(delta0, phi, T, kappa)),
                ET(delta0, phi, T, kappa), ET(d1, phi, T, kappa),
                100 * PD(delta0, phi, T, kappa), 100 * PD(d1, phi, T, kappa)))
  }
}

# ---------------------------------------------------------------
# 7. 负二项模型的方差函数
# ---------------------------------------------------------------
cat("\n== 负二项：Var = t*mu*(1 + phi*t*mu) ==\n")
for (ph in c(0.4, 0.8, 1.5)) {
  for (mu in c(0.384, 1, 3)) {
    cat(sprintf("phi=%.1f, t*mu=%.3f: Var=%.4f, Var/Mean=%.3f\n",
                ph, mu, mu * (1 + ph * mu), 1 + ph * mu))
  }
}
