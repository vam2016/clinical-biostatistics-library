# 第 18 章　事件发生时间（TTE）终点
# 复算：分段指数模型的 Cox 风险比、RMST、中位数；竞争风险的 csHR 与 sHR；
#       脆弱性模型下的边际 HR 轨迹
# 仅用 base R（另用 survival 包做一次模拟核对）。运行环境：R 4.6.0 (2026-04-24)。

lam0 <- 0.05   # 对照组风险 0.05/月，中位 13.86 月

# ---------------------------------------------------------------
# 1. 分段指数模型：对照组恒定，试验组在 d 处改变风险
# ---------------------------------------------------------------
S0 <- function(t) exp(-lam0 * t)
S1 <- function(t, d, th1, th2) {
  ifelse(t < d, exp(-lam0 * th1 * t),
         exp(-lam0 * th1 * d - lam0 * th2 * (t - d)))
}
h1 <- function(t, d, th1, th2) ifelse(t < d, lam0 * th1, lam0 * th2)

# Cox 得分方程（两组、无结、大样本极限）：
#   U(b) = ∫ [S1 h1 - (S1 e^b/(S0 + S1 e^b)) (S0 h0 + S1 h1)] dt = 0
coxHR <- function(C, d, th1, th2) {
  f <- function(b) integrate(function(t) {
    s0 <- S0(t); s1 <- S1(t, d, th1, th2)
    hh1 <- h1(t, d, th1, th2)
    s1 * hh1 - (s1 * exp(b) / (s0 + s1 * exp(b))) * (s0 * lam0 + s1 * hh1)
  }, 0, C, rel.tol = 1e-10, subdivisions = 800)$value
  exp(uniroot(f, c(-4, 4), tol = 1e-10)$root)
}
rmstDiff <- function(tau, d, th1, th2) {
  integrate(function(t) S1(t, d, th1, th2) - S0(t), 0, tau,
            rel.tol = 1e-10)$value
}
median1 <- function(d, th1, th2) {
  f <- function(t) S1(t, d, th1, th2) - 0.5
  if (f(400) * f(1e-8) > 0) return(NA_real_)
  uniroot(f, c(1e-8, 400))$root
}

cat("== 四种情形（对照组中位", sprintf("%.2f", log(2) / lam0), "月）==\n")
cfgs <- list(
  list("比例风险", 0,  0.60, 0.60),
  list("延迟起效", 6,  1.00, 0.50),
  list("早期起效", 12, 0.40, 1.00),
  list("曲线交叉", 12, 0.40, 1.60)
)
for (cfg in cfgs) {
  nm <- cfg[[1]]; d <- cfg[[2]]; t1 <- cfg[[3]]; t2 <- cfg[[4]]
  cat(sprintf("%-6s d=%2d 前段 %.2f 后段 %.2f | Cox HR: C=24 %.3f  C=36 %.3f  C=60 %.3f | RMST 差: 24 %.2f  36 %.2f | 中位 %.1f\n",
              nm, d, t1, t2,
              coxHR(24, d, t1, t2), coxHR(36, d, t1, t2), coxHR(60, d, t1, t2),
              rmstDiff(24, d, t1, t2), rmstDiff(36, d, t1, t2), median1(d, t1, t2)))
}
cat(sprintf("对照组中位 %.2f；S0(24)=%.4f，S0(36)=%.4f\n",
            log(2) / lam0, S0(24), S0(36)))

# ---------------------------------------------------------------
# 2. 竞争风险：病因特异性 HR 恒为 th1，亚分布 HR 随竞争事件变化
# ---------------------------------------------------------------
# 指数竞争风险：cause 1 率 a1，cause 2 率 a2，独立。
# CIF_i(t) = a1/(a1+a2) * (1 - exp(-(a1+a2) t))
# 亚分布风险 h_sub(t) = a1 (a1+a2) e^{-(a1+a2)t} / (a2 + a1 e^{-(a1+a2)t})
cif <- function(t, a1, a2) a1 / (a1 + a2) * (1 - exp(-(a1 + a2) * t))
fsub <- function(t, a1, a2) a1 * exp(-(a1 + a2) * t)
# Fine-Gray 极限（等分配、无行政删失）：
#   U(b) = ∫ [f1_1 - (Y1 e^b/(Y0+Y1 e^b))(f1_0+f1_1)] dt = 0，Y_i = 1 - CIF_i
fgHR <- function(a1, a2, b1, b2, tmax = 2000) {
  U <- function(bt) integrate(function(t) {
    y0 <- 1 - cif(t, a1, a2); y1 <- 1 - cif(t, b1, b2)
    n0 <- fsub(t, a1, a2);    n1 <- fsub(t, b1, b2)
    n1 - (y1 * exp(bt) / (y0 + y1 * exp(bt))) * (n0 + n1)
  }, 0, tmax, rel.tol = 1e-9, subdivisions = 2000)$value
  exp(uniroot(U, c(-6, 6), tol = 1e-9)$root)
}

a1 <- 0.05; a2 <- 0.05
cat("\n== 竞争风险（对照组 cause1 0.05、cause2 0.05）==\n")
for (cfg in list(c(0.7, 2.0), c(0.7, 1.0), c(0.7, 0.5), c(0.5, 1.0), c(1.0, 1.0))) {
  b1 <- cfg[1] * a1; b2 <- cfg[2] * a2
  cat(sprintf("csHR=%.2f compHR=%.2f -> sHR=%.3f | CIF 平台 %.3f vs %.3f | CIF 比@24 %.3f | CIF 差@24 %+.3f\n",
              cfg[1], cfg[2], fgHR(a1, a2, b1, b2),
              a1 / (a1 + a2), b1 / (b1 + b2),
              cif(24, b1, b2) / cif(24, a1, a2),
              cif(24, b1, b2) - cif(24, a1, a2)))
}
cat(sprintf("对照 CIF@24 = %.4f，试验组（csHR 0.7、compHR 2.0）CIF@24 = %.4f\n",
            cif(24, a1, a2), cif(24, 0.7 * a1, 2.0 * a2)))

# ---------------------------------------------------------------
# 3. 模拟核对 Fine-Gray 极限（20 万人/组，种子 42）
# ---------------------------------------------------------------
set.seed(42)
n <- 200000
simCR <- function(r1, r2, arm) {
  t1 <- rexp(n, r1); t2 <- rexp(n, r2)
  data.frame(time = pmin(t1, t2), cause = ifelse(t1 < t2, 1L, 2L), arm = arm)
}
d <- rbind(simCR(a1, a2, 0), simCR(0.7 * a1, 2.0 * a2, 1))
d <- d[order(d$time), ]
x <- d$arm; ev1 <- d$cause == 1L
n1ge <- sum(x == 1) - cumsum(x == 1) + (x == 1)
n0ge <- sum(x == 0) - cumsum(x == 0) + (x == 0)
c2a1 <- cumsum(d$cause == 2L & x == 1); c2a0 <- cumsum(d$cause == 2L & x == 0)
idx <- which(ev1)
n1R <- n1ge[idx] + c2a1[idx] - (d$cause[idx] == 2L & x[idx] == 1)
n0R <- n0ge[idx] + c2a0[idx] - (d$cause[idx] == 2L & x[idx] == 0)
U <- function(b) { S1 <- n1R * exp(b); sum(x[idx] - S1 / (n0R + S1)) }
simFG <- exp(uniroot(U, c(-3, 3), tol = 1e-10)$root)
cat(sprintf("\n模拟 FG sHR = %.4f（解析 %.4f）\n", simFG, fgHR(a1, a2, 0.7 * a1, 2.0 * a2)))
suppressMessages(library(survival))
cs <- exp(coef(coxph(Surv(time, cause == 1) ~ arm, data = d)))
cat(sprintf("模拟 csHR   = %.4f（真值 0.7000）\n", cs))
# 无删失时 CIF 的经验估计就是「24 月内因 cause 1 失败的比例」
cifEmp <- function(arm) mean(d$cause[d$arm == arm] == 1L & d$time[d$arm == arm] <= 24)
cat(sprintf("模拟 CIF@24: 对照 %.4f，试验组 %.4f（解析 %.4f / %.4f）\n",
            cifEmp(0), cifEmp(1),
            cif(24, a1, a2), cif(24, 0.7 * a1, 2.0 * a2)))

# ---------------------------------------------------------------
# 4. 脆弱性模型：Cox 的 HR 恒定，人群边际 HR 随时间漂移
# ---------------------------------------------------------------
# u ~ Gamma(1/phi, phi)，给定 u 的风险为 lam0 * u；试验组乘 theta。
# S_i(t) = (1 + phi * lam_i * t)^(-1/phi)，h_i(t) = lam_i (1 + phi lam_i t)^(-1)
phi <- 1; theta <- 0.6
Sf <- function(t, lam) (1 + phi * lam * t)^(-1 / phi)
hf <- function(t, lam) lam * (1 + phi * lam * t)^(-1)
margHR <- function(t) theta * (1 + phi * lam0 * t) / (1 + phi * theta * lam0 * t)
coxFrailty <- function(C) {
  f <- function(b) integrate(function(t) {
    s0 <- Sf(t, lam0); s1 <- Sf(t, theta * lam0)
    s1 * hf(t, theta * lam0) -
      (s1 * exp(b) / (s0 + s1 * exp(b))) * (s0 * hf(t, lam0) + s1 * hf(t, theta * lam0))
  }, 0, C, rel.tol = 1e-11, subdivisions = 1000)$value
  exp(uniroot(f, c(-3, 3), tol = 1e-11)$root)
}
cat("\n== 脆弱性模型（phi=1，真实条件 HR=0.60）==\n")
for (C in c(6, 12, 24, 36, 60)) {
  cat(sprintf("随访到 %2d 月：Cox 估计 HR %.4f | 该时点的人群边际 HR %.4f\n",
              C, coxFrailty(C), margHR(C)))
}
cat("边际 HR 轨迹：")
for (t in c(0, 6, 12, 18, 24, 30, 36)) cat(sprintf(" t=%d %.3f", t, margHR(t)))
cat("\n")

# ---------------------------------------------------------------
# 5. 案例：INO-VATE 的五要素只做结构核对，不复算原书结果
# ---------------------------------------------------------------
cat("\n== INO-VATE 案例 ==\n")
cat("主要估计目标：(b) OS = 全因死亡；(d) 非研究疾病相关死亡用复合策略。\n")
cat("逻辑核对：全因死亡已包含非研究疾病相关死亡，复合策略在此为冗余陈述。\n")
cat("补充 3 用病因特异性 HR、补充 4 用亚分布 HR；两者对同一批数据给出不同的汇总量。\n")
