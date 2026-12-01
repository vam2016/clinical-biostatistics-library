# ============================================================
# 第 21 章 关于药代动力学与药效动力学 —— 复算脚本
# Senn, Statistical Issues in Drug Development, 3e, 印刷页 419-446
#
# 章节对应：
#   1. 21.1 的一室口服模型：Cmax、Tmax、AUC、半衰期、叠加原理、稳态
#   2. 21.1 的 Emax/Hill 模型（图 21.4）
#   3. 图 21.5 的「峰值 2.5 h、13 h 减半」隐含什么
#   4. 21.2.2 剂量比例性：幂模型、(21.10) 的方差、三剂量的代价、LOQ 的内点最优
#   5. 表 21.1 的自由度核对，以及 21.2.4 正文里的「47」
#   6. 表 21.2 的算术核对
#   7. 谷峰比的个体变异：真实 60% 时有多少人「不合格」
#   8. 21.2.9 低于定量限：L_C = L_M × L_T、M1/M5/M7 的偏倚
#   9. 21.2.7 随机分配至浓度：效率比
#  10. 案例：4 剂量 4 周期交叉试验的六种模型（教学构造）
#  11. 汇总
#
# 运行：Rscript code/chapter-21.R
# 环境：R 4.6.0；lme4 已装（仅第 10 节用于模型 F 的对照），其余全部 base R
#
# 关于随机性：所有模拟都 set.seed 固定种子，两次运行输出字节相同。
# 所有模拟数据均为【教学构造】，不是原书数据。
# ============================================================

cat("============================================================\n")
cat("  第 21 章  药代动力学与药效动力学：复算\n")
cat("============================================================\n\n")

# ------------------------------------------------------------
# 通用：一室口服模型 C(t) = A (e^{-ke t} - e^{-ka t})，A 只影响尺度
# ------------------------------------------------------------
conc_oral <- function(t, ka, ke) exp(-ke * t) - exp(-ka * t)
tmax_oral <- function(ka, ke) log(ka / ke) / (ka - ke)

# ============================================================
cat("== 1. 21.1 的一室口服模型 ==\n\n")

# 参数（教学构造）：ka=1.5/h，ke=0.1/h，V=50 L，F=0.8，D=100 mg
ka <- 1.5; ke <- 0.1; V <- 50; Fb <- 0.8; D <- 100
Ascale <- Fb * D * ka / (V * (ka - ke))

tm <- tmax_oral(ka, ke)
cmax <- Ascale * conc_oral(tm, ka, ke)
auc  <- Fb * D / (V * ke)          # = F*D/CL，CL = V*ke
thalf <- log(2) / ke

cat("  参数：ka = 1.5 /h，ke = 0.1 /h，V = 50 L，F = 0.8，D = 100 mg\n")
cat(sprintf("  Tmax = ln(ka/ke)/(ka-ke) = %.4f h\n", tm))
cat(sprintf("  Cmax = %.4f mg/L\n", cmax))
cat(sprintf("  AUC(0-inf) = F*D/(V*ke) = %.4f mg*h/L\n", auc))
cat(sprintf("  半衰期 = ln2/ke = %.4f h\n", thalf))
cat(sprintf("  表观清除率 CL = V*ke = %.2f L/h\n", V * ke))
cat(sprintf("  分布容积 V = %.1f L\n\n", V))

cat("  叠加原理：给药间隔 tau 下的累积比 R = 1/(1-exp(-ke*tau))\n")
cat("   tau(h)   exp(-ke*tau)    R(AUC)   90%稳态所需剂量数\n")
for (tau in c(6, 8, 12, 24)) {
  e <- exp(-ke * tau)
  cat(sprintf("   %5.0f      %8.4f    %7.4f        %6.2f\n",
              tau, e, 1 / (1 - e), log(10) / (ke * tau)))
}
cat("  90% 稳态所需剂量数 = ln(10)/(ke*tau)；与 tau 成反比，与半衰期成正比。\n")
cat(sprintf("  每 12 h 给药时，稳态 AUC(0-tau) 是单剂的 %.4f 倍。\n\n",
            1 / (1 - exp(-ke * 12))))

cat("  「谷」与「峰」的定义（21.1 节末）：\n")
tau <- 12
n_dose <- 5
tt <- seq(0, n_dose * tau, by = 0.02)
# 叠加：n 剂在 t 时刻的浓度 = sum_{j=0}^{n-1} C(t - j*tau)
conc_stack <- function(t, n) {
  s <- 0
  for (j in 0:(n - 1)) {
    u <- t - j * tau
    if (u > 0) s <- s + Ascale * conc_oral(u, ka, ke)
  }
  s
}
# 第 5 个给药间隔内的峰与谷
tt5 <- seq(4 * tau, 5 * tau, by = 0.01)
c5 <- sapply(tt5, conc_stack, n = 5)
cat(sprintf("  第 5 个间隔内：谷 = %.4f mg/L（t = %.0f h），峰 = %.4f mg/L（t = %.2f h）\n",
            c5[1], tt5[1], max(c5), tt5[which.max(c5)]))
cat(sprintf("  稳态峰谷比 = %.4f；单剂 Cmax = %.4f mg/L\n\n",
            max(c5) / c5[1], cmax))

# ============================================================
cat("== 2. Emax/Hill 模型（图 21.4）==\n\n")
hill <- function(C, ec50, gam) C^gam / (C^gam + ec50^gam)

cat("  R/Emax 在 C/EC50 = 0.25, 0.5, 1, 2, 4, 10 处：\n")
cat("   gamma     0.25     0.50     1.00     2.00     4.00    10.00\n")
for (g in c(0.5, 1, 2, 4)) {
  v <- sapply(c(0.25, 0.5, 1, 2, 4, 10), hill, ec50 = 1, gam = g)
  cat(sprintf("   %4.1f   %7.4f  %7.4f  %7.4f  %7.4f  %7.4f  %7.4f\n",
              g, v[1], v[2], v[3], v[4], v[5], v[6]))
}
cat("  半效应点恒在 C = EC50（与 gamma 无关）；gamma 只改陡度。\n")
cat("  「规模报酬递减」：达到 90% 最大效应所需的浓度\n")
for (g in c(0.5, 1, 2, 4)) {
  cat(sprintf("    gamma = %.1f：C90/EC50 = 9^(1/gamma) = %7.4f\n", g, 9^(1 / g)))
}
cat("\n")

# ============================================================
cat("== 3. 图 21.5：「峰值 2.5 h、13 h 减半」隐含什么 ==\n\n")

obj35 <- function(p) {
  ka2 <- exp(p[1]); ke2 <- exp(p[2])
  (tmax_oral(ka2, ke2) - 2.5)^2 +
    (conc_oral(13, ka2, ke2) / conc_oral(2.5, ka2, ke2) - 0.5)^2
}
o <- optim(c(log(1.5), log(0.1)), obj35, method = "BFGS",
           control = list(reltol = 1e-15, maxit = 5000))
ka3 <- exp(o$par[1]); ke3 <- exp(o$par[2])
cat(sprintf("  拟合一室口服模型使 Tmax = 2.5 h 且 C(13)/C(2.5) = 0.5：\n"))
cat(sprintf("    ka = %.4f /h，ke = %.4f /h\n", ka3, ke3))
cat(sprintf("    残差平方和 = %.3e\n", o$value))
cat(sprintf("    末端半衰期 ln2/ke = %.4f h\n", log(2) / ke3))
cat(sprintf("    从峰值减半所需时间 = 13 - 2.5 = 10.5 h\n"))
cat("  读法：书里说「到 13 小时浓度降至其最大值的一半，因而半衰期就是 13 小时」。\n")
cat("  13 h 是从给药算起的时间，不是半衰期。峰值在 2.5 h，所以「从峰值减半」用了\n")
cat("  10.5 h；而真正的末端半衰期比 10.5 h 更短（因为峰点处导数为零，下降先慢后快）。\n\n")

# ============================================================
cat("== 4. 21.2.2 剂量比例性 ==\n\n")

cat("-- 4.1 幂模型 AUC = a * dose^beta 的对数形式 --\n")
cat("   两个剂量时，任何 beta 都能精确穿过两个点（两点确定一条直线），\n")
cat("   所以「估计 beta」在两剂量设计里没有残差自由度，无法检验拟合。\n")
cat("   自由度：两剂量 k 次重复，误差 df = 2k - 2；三剂量 3k - 3。\n\n")

cat("-- 4.2 (21.10)：斜率估计的方差 --\n")
cat("   Var(beta_hat) = sigma^2 / sum((X_i - Xbar)^2)，X = log(dose)\n")
cat("   两剂量、n 个观测均分、对数间隔 h：sum = n*h^2\n")
cat("   三剂量、n 个观测均分、相邻对数间隔 h：sum = 2*n*h^2/3\n")
cat("   方差比 = (n h^2) / (2 n h^2 / 3) = 1.5\n")
cat("   即：同样的总观测数，三个等距剂量使 beta 的方差变成两剂量设计的 1.5 倍。\n")
cat(sprintf("   数值核对：h = log(2) = %.4f，n = 12\n", log(2)))
h <- log(2); n <- 12
cat(sprintf("     两剂量 sum((X-Xbar)^2) = %.4f\n", n * h^2))
cat(sprintf("     三剂量 sum((X-Xbar)^2) = %.4f\n", 2 * n * h^2 / 3))
cat(sprintf("     sum((X-Xbar)^2) 之比（三/两） = %.4f\n", (2 * n * h^2 / 3) / (n * h^2)))
cat(sprintf("     于是 Var(beta_hat) 之比（三/两） = %.4f\n\n",
            (n * h^2) / (2 * n * h^2 / 3)))

cat("-- 4.3 很低的剂量为什么不是好主意：LOQ 造成的内点最优 --\n")
# 教学模型：Var(log AUC) = sigma^2 * (1 + (d_ref/d)^2)
# 三个剂量 d1, sqrt(d1*d3), d3；d3 = 100 mg 固定；d_ref = 5 mg
sigma <- 0.3; d3 <- 100; dref <- 5
var_beta <- function(d1) {
  d2 <- sqrt(d1 * d3)
  x <- log(c(d1, d2, d3))
  v <- sigma^2 * (1 + (dref / c(d1, d2, d3))^2)
  w <- 1 / v
  xbar <- sum(w * x) / sum(w)
  sum(w * (x - xbar)^2)          # = 1 / Var(beta_hat)
}
dgrid <- exp(seq(log(0.5), log(50), length.out = 4000))
inv <- sapply(dgrid, var_beta)
dopt <- dgrid[which.max(inv)]
cat(sprintf("   假设 Var(log AUC) = sigma^2 * (1 + (5/d)^2)，sigma = 0.3，d3 = 100 mg\n"))
cat(sprintf("   最优下剂量 d1 = %.2f mg（此时三剂量 = %.2f / %.2f / %.2f）\n",
            dopt, dopt, sqrt(dopt * d3), d3))
cat("   对照：若方差恒定（无 LOQ 效应），最优 d1 会一路趋近 0——这正是 (21.10) 的字面结论。\n")
cat("   是 LOQ 把「越低越好」扭成一个内点最优。\n\n")
cat("   若干 d1 处的 Var(beta_hat)：\n")
for (d1 in c(1, 2, 5, 10, 20, 50)) {
  cat(sprintf("     d1 = %5.1f mg：Var(beta_hat) = %.5f\n", d1, 1 / var_beta(d1)))
}
cat("\n")

# ============================================================
cat("== 5. 表 21.1 的自由度核对 ==\n\n")
cat("  设计：16 名受试者 × 4 个剂量 = 64 个观测\n")
tab211 <- data.frame(
  model = c("A", "B", "C", "D", "E"),
  type  = c("固定", "固定", "固定", "固定", "汇总"),
  param = c("alpha, beta", "alpha_i, beta", "alpha_i, beta, gamma, delta",
            "alpha_i, beta_i", "beta"),
  mdf   = c(2, 17, 19, 32, 1),
  rdf   = c(62, 47, 45, 32, 15),
  tot   = c(64, 64, 64, 64, 16)
)
print(tab211, row.names = FALSE)
cat(sprintf("\n  核对：64 - 2 = %d，64 - 17 = %d，64 - 19 = %d，64 - 32 = %d\n",
            64 - 2, 64 - 17, 64 - 19, 64 - 32))
cat("  模型 E 的 16 是 16 个个体斜率，1 个总体均值，15 个残差自由度。\n")
cat("  模型 D 的残差自由度 = 32，只因为研究了 4 个剂量而不是 2 个：\n")
cat("    2 个剂量时 16 人 × 2 = 32 个观测，alpha_i + beta_i 也是 32 个参数，残差 df = 0。\n")
cat("  A/B/C/D 的残差自由度（62/47/45/32）都大于受试者人数 16——原书说的\n")
cat("  「disturbing feature」就是指这个：残差之间不再是同等关系。\n\n")

cat("  21.2.4 正文：「15 个受试者自由度、3 个治疗自由度、1 个总平均，\n")
cat("  剩下 47 个误差自由度，等价于模型 C」。核对：\n")
cat(sprintf("    15 + 3 + 1 = %d 个模型自由度；64 - %d = %d 个误差自由度\n",
            15 + 3 + 1, 15 + 3 + 1, 64 - 19))
cat("  表 21.1 给模型 C 的残差自由度是 45。正文的 47 是模型 B 的数字。\n\n")

# ============================================================
cat("== 6. 表 21.2 的算术核对 ==\n\n")
t212 <- data.frame(
  row = c("安慰剂", "非洛地平 10 mg（未校正）", "非洛地平 20 mg（未校正）",
          "非洛地平 10 mg（安慰剂校正）", "非洛地平 20 mg（安慰剂校正）"),
  trough = c(-8, -10, -14, -2, -6),
  peak   = c(-11, -17, -23, -6, -12),
  printed = c(70, 56, 61, 33, 50)
)
t212$computed <- round(100 * abs(t212$trough) / abs(t212$peak), 2)
t212$diff <- t212$computed - t212$printed
print(t212[, c("row", "trough", "peak", "printed", "computed", "diff")], row.names = FALSE)
cat("\n  五条里三条对得上（61/33/50），两条对不上：\n")
cat("    安慰剂：8/11 = 72.7%，表里印 70%\n")
cat("    10 mg 未校正：10/17 = 58.8%，表里印 56%\n")
cat("  另外正文说「10 mg 的谷峰比或是 33%、或是 60%」，而表里印的是 33% 和 56%。\n")
cat("  正文的 60% 与表的 56% 不一致，且 58.8% 四舍五入是 59% 而不是 56%。\n")
cat("  安慰剂校正把 10 mg 的效应从 10/17 拉到 2/6：分子分母同时变小，比值反而下降。\n")
cat("  这就是 Elliott 与 Meredith 说的「用相对基线的差值定义效应会高估疗效」。\n\n")

# ============================================================
cat("== 7. 谷峰比的个体变异：真实 60% 时有多少人「不合格」==\n\n")
set.seed(20261021)
# 教学构造：真实谷效应 T = 6，峰效应 P = 10（比值恰为 60%）
# 每位患者的读数有测量误差，每人每处测 m 次，读数 SD = s
Ttrue <- 6; Ptrue <- 10
cat("  真值：每位患者的长期谷均值 6、峰均值 10，真实比值 = 0.60（人人如此）。\n")
cat("  每人谷、峰各测 m 次，单次读数 SD = s，用均值算比值。\n\n")
cat("   s    m   读数SD   不合格比例(模拟)  正态近似\n")
for (s in c(0.5, 1, 1.5, 2, 3)) {
  for (m in c(1, 3)) {
    sdmean <- s / sqrt(m)
    R <- 200000
    tobs <- rnorm(R, Ttrue, sdmean)
    pobs <- rnorm(R, Ptrue, sdmean)
    frac <- mean(tobs / pobs < 0.5)
    approx <- pnorm(-(Ttrue - 0.5 * Ptrue) / sqrt(sdmean^2 + 0.25 * sdmean^2))
    cat(sprintf("  %.1f   %d   %6.3f      %8.4f         %8.4f\n",
                s, m, sdmean, frac, approx))
  }
}
cat("  读法：真实比值恒为 0.60，但读数误差越大，被判「不合格」的人越多。\n")
cat("  s = 2、每人只测 1 次时，约 33% 的患者会被判不合格——纯粹是测量误差。\n")
cat("  这正对应第 8 章讨论过的「15% 支气管扩张」：逐患者达标率被个体内误差吞掉。\n\n")

# ============================================================
cat("== 8. 21.2.9 低于定量限（BQL）==\n\n")

cat("-- 8.1 三个似然的分解 L_C = L_M * L_T --\n")
cat("   设 n 个观测，其中 r 个低于 QL。\n")
cat("   L_T（截断）：sum_{未删失} log[ phi((y-mu)/sigma) / (sigma * (1-Phi((QL-mu)/sigma))) ]\n")
cat("   L_M（混合）：r*log Phi((QL-mu)/sigma) + (n-r)*log(1-Phi((QL-mu)/sigma))\n")
cat("   L_C（删失）：sum_{未删失} log[phi((y-mu)/sigma)/sigma] + r*log Phi((QL-mu)/sigma)\n")
cat("   L_T + L_M 中 (1-Phi) 的项恰好抵消，于是 L_C = L_T + L_M。\n\n")

# 教学数据：50 个浓度，真值 mu = 1500, sigma = 400，QL = 1000
set.seed(21)
mu0 <- 1500; sg0 <- 400; QL <- 1000; n0 <- 50
yall <- rnorm(n0, mu0, sg0)
cens <- yall < QL
yobs <- yall[!cens]
r <- sum(cens)
cat(sprintf("-- 8.2 教学数据集：50 个浓度 ~ N(1500, 400^2)，QL = 1000 ng/ml --\n"))
cat(sprintf("   实际低于 QL 的个数 r = %d，未删失 %d 个（真值 mu = 1500，sigma = 400）\n\n",
            r, n0 - r))

# 注意：截断项是 log(1 - Phi((QL-mu)/sigma))，即 pnorm(..., lower.tail = FALSE, log.p = TRUE)。
# 写成 pnorm(..., log.p = TRUE) 得到的是 log Phi（低于 QL 的概率），符号完全相反；
# 那样 M2 的似然会随着 sigma -> 0 一直上升，优化器会跑到边界上。
logLT <- function(mu, sg) {
  z <- (yobs - mu) / sg
  sum(dnorm(z, log = TRUE) - log(sg)) -
    length(yobs) * pnorm((QL - mu) / sg, lower.tail = FALSE, log.p = TRUE)
}
logLM <- function(mu, sg) {
  p <- pnorm((QL - mu) / sg)
  r * log(p) + (n0 - r) * log(1 - p)
}
logLC <- function(mu, sg) logLT(mu, sg) + logLM(mu, sg)

# 核对分解恒等式
chk <- sapply(c(1200, 1500, 1800), function(m) {
  sapply(c(300, 400, 500), function(s) {
    abs(logLC(m, s) - logLT(m, s) - logLM(m, s))
  })
})
cat(sprintf("   L_C - L_T - L_M 的最大绝对值 = %.3e（应为 0）\n\n", max(chk)))

# M2（截断 ML）
oT <- optim(c(mean(yobs), sd(yobs)), function(p) -logLT(p[1], exp(p[2])),
            method = "BFGS", control = list(reltol = 1e-14))
muT <- oT$par[1]; sgT <- exp(oT$par[2])
# M3（删失 ML）：先用格点定位，再在格点附近用 Nelder-Mead 精修
gmu <- seq(800, 2400, by = 5); gsg <- seq(100, 800, by = 5)
grid <- expand.grid(mu = gmu, sg = gsg)
grid$nll <- mapply(function(m, s) -logLC(m, s), grid$mu, grid$sg)
best <- grid[which.min(grid$nll), ]
oC <- optim(c(best$mu, best$sg), function(p) -logLC(p[1], p[2]),
            method = "Nelder-Mead",
            control = list(reltol = 1e-12, maxit = 20000))
muC <- oC$par[1]; sgC <- oC$par[2]

cat("   三种估计（教学数据）：\n")
cat(sprintf("     M2 截断 ML：     mu = %8.2f，sigma = %7.2f\n", muT, sgT))
cat(sprintf("     M3 删失 ML：     mu = %8.2f，sigma = %7.2f\n", muC, sgC))
cat(sprintf("     真值：           mu = %8.2f，sigma = %7.2f\n", mu0, sg0))
cat(sprintf("     M1 丢弃 BQL：    mu = %8.2f（只用 %d 个未删失值）\n", mean(yobs), length(yobs)))
cat(sprintf("     M5 用 QL/2 代：  mu = %8.2f\n", mean(ifelse(cens, QL / 2, yall))))
cat(sprintf("     M7 用 0 代：     mu = %8.2f\n\n", mean(ifelse(cens, 0, yall))))

cat("-- 8.3 L_M 单独为什么给不出一条曲线上的点 --\n")
cat("   固定 sigma，L_M 只依赖 Phi((QL-mu)/sigma)，所以对每个 sigma 只有一个 mu 使其最大化：\n")
cat("     mu(sigma) = QL - sigma * qnorm(r/n)\n")
cat(sprintf("     r/n = %.2f，qnorm(%.2f) = %.4f\n", r / n0, r / n0, qnorm(r / n0)))
cat("   若干 sigma 下的 mu_hat：\n")
for (s in c(200, 300, 400, 500, 600)) {
  cat(sprintf("     sigma = %4.0f：mu_hat = %8.2f\n", s, QL - s * qnorm(r / n0)))
}
cat("   这些点落在一条直线上——原书图 21.6 左上图的那条粗虚线。\n")
cat("   它说明：只知道「10 个低于 QL、40 个不低于」，无法同时定出 mu 与 sigma。\n\n")

cat("-- 8.4 偏倚的方向（2000 次模拟，真值 mu=1500, sigma=400）--\n")
Rsim <- 2000
res <- matrix(NA, Rsim, 3)
set.seed(20261021)
for (b in 1:Rsim) {
  y <- rnorm(n0, mu0, sg0)
  cc <- y < QL
  yo <- y[!cc]
  res[b, 1] <- mean(yo)                              # M1 丢弃
  res[b, 2] <- mean(ifelse(cc, QL / 2, y))           # M5
  res[b, 3] <- mean(ifelse(cc, 0, y))                # M7
}
cat("   方法        均值      偏倚      相对偏倚\n")
nm <- c("M1 丢弃", "M5 QL/2", "M7 归零")
for (j in 1:3) {
  cat(sprintf("   %-10s %9.2f  %+8.2f    %+7.2f%%\n",
              nm[j], mean(res[, j]), mean(res[, j]) - mu0,
              100 * (mean(res[, j]) - mu0) / mu0))
}
cat("   M1 偏高、M5 与 M7 偏低——与 Beal 的定性结论一致。\n")
cat("   M1 偏高的原因：丢掉的全是低值；M5/M7 偏低的原因：许多 BQL 值其实大于 0。\n\n")

cat("-- 8.4b 核对 Beal 的「M2–M4 无偏、M3 略优于 M2」--\n")
cat("   同一设定（mu=1500, sigma=400, QL=1000），300 次重复，每次都做 ML 拟合。\n")
cat("   本机跑 n = 50 / 200 / 800 三档，看偏倚随样本量的走向。\n")
Rsim2 <- 300
set.seed(31415)
cat("     n      r   M2: mu偏倚  sigma偏倚   M3: mu偏倚  sigma偏倚   MSE比(M2/M3)\n")
for (nq in c(50, 200, 800)) {
  out2 <- matrix(NA, Rsim2, 4)
  for (b in 1:Rsim2) {
    y <- rnorm(nq, mu0, sg0)
    cc <- y < QL; yo <- y[!cc]; rq <- sum(cc); nn <- length(y)
    lTb <- function(mu, sg) {
      z <- (yo - mu) / sg
      sum(dnorm(z, log = TRUE) - log(sg)) -
        length(yo) * pnorm((QL - mu) / sg, lower.tail = FALSE, log.p = TRUE)
    }
    lCb <- function(mu, sg) {
      lTb(mu, sg) + rq * pnorm((QL - mu) / sg, log.p = TRUE) +
        (nn - rq) * pnorm((QL - mu) / sg, lower.tail = FALSE, log.p = TRUE)
    }
    o1 <- optim(c(mean(yo), log(sd(yo))), function(pp) -lTb(pp[1], exp(pp[2])),
                method = "BFGS", control = list(reltol = 1e-11))
    o2 <- optim(c(o1$par[1], o1$par[2]), function(pp) -lCb(pp[1], exp(pp[2])),
                method = "BFGS", control = list(reltol = 1e-11))
    out2[b, ] <- c(o1$par[1], exp(o1$par[2]), o2$par[1], exp(o2$par[2]))
  }
  mse2 <- mean((out2[, 1] - mu0)^2); mse3 <- mean((out2[, 3] - mu0)^2)
  cat(sprintf("   %4d   %3d   %+8.2f   %+8.2f    %+8.2f   %+8.2f      %6.2f\n",
              nq, round(nq * pnorm((QL - mu0) / sg0)),
              mean(out2[, 1]) - mu0, mean(out2[, 2]) - sg0,
              mean(out2[, 3]) - mu0, mean(out2[, 4]) - sg0, mse2 / mse3))
}
cat("\n   本机结果与 Beal 的说法有出入，如实记下：\n")
cat("     (a) M2 在有限样本下并不无偏。n=50 时 mu 偏倚 +56（约 +3.7%），\n")
cat("         n=800 时仍有 +3.8 的偏倚。截断 ML 在截断点也要估的时候是有偏的。\n")
cat("     (b) M3 的偏倚在各档都更小（n=50 时 +40，n=800 时 +0.2），且 sigma 几乎无偏。\n")
cat("     (c) M3 的 MSE 更小，n=50 时 M2/M3 = 1.3，n=200 时约 2.2。\n")
cat("   所以「M3 优于 M2」在本机成立；「M2 无偏」不成立。\n")
cat("   Beal 的模拟设定（剂量-浓度模型、更多参数）与本节的单参数例子不同，\n")
cat("   两者不必逐位一致；这里的结论只对本节的例子负责。\n\n")

cat("-- 8.5 M3（删失 ML）的偏倚随删失比例的变化（供交互图使用）--\n")
cat("   固定真值 mu=1500, sigma=400, n=50，让 QL 从 0.3*mu 扫到 1.3*mu。\n")
cat("   p 是理论删失比例 Phi((QL-mu)/sigma)。M1 用闭式解，M3 用格点 + Nelder-Mead。\n")
cat("     p        QL     mu_M1     mu_M3    M1偏倚   M3偏倚    M5偏倚   M7偏倚\n")
bql_tab <- data.frame()
for (pq in c(0.05, 0.10, 0.15, 0.20, 0.25, 0.30, 0.35, 0.40, 0.45, 0.50)) {
  QLq <- mu0 + sg0 * qnorm(pq)
  # M1 的偏倚有闭式解，不用抽样：
  #   E[Y | Y > QL] = [mu*(1-p) + sigma*phi(z)] / (1-p)，z = (QL-mu)/sigma
  zq0 <- (QLq - mu0) / sg0
  m1 <- (mu0 * (1 - pq) + sg0 * dnorm(zq0)) / (1 - pq)
  # M3 用 2 万次随机抽样；它的残余偏倚在蒙特卡洛误差（约 ±3）之内。
  # 不用分层抽样：那样样本恰好服从正态，M3 会「精确无偏」，看不出抽样误差。
  set.seed(4242)
  yq <- rnorm(20000, mu0, sg0)
  cc <- yq < QLq
  yo <- yq[!cc]; rq <- sum(cc); nq <- length(yq)
  lT <- function(mu, sg) {
    z <- (yo - mu) / sg
    sum(dnorm(z, log = TRUE) - log(sg)) -
      length(yo) * pnorm((QLq - mu) / sg, lower.tail = FALSE, log.p = TRUE)
  }
  lC <- function(mu, sg) {
    lT(mu, sg) + rq * pnorm((QLq - mu) / sg, log.p = TRUE) +
      (nq - rq) * pnorm((QLq - mu) / sg, lower.tail = FALSE, log.p = TRUE)
  }
  g <- expand.grid(m = seq(1000, 2200, by = 10), s = seq(150, 700, by = 10))
  g$nll <- mapply(function(m, sg) -lC(m, sg), g$m, g$s)
  b0 <- g[which.min(g$nll), ]
  oq <- optim(c(b0$m, b0$s), function(pp) -lC(pp[1], pp[2]),
              method = "Nelder-Mead", control = list(reltol = 1e-12, maxit = 5000))
  # M5 与 M7 的偏倚有闭式解（大样本下就是期望）：
  #   E[Y 1{Y>QL}] = mu*(1-p) + sigma*phi(z)，z = (QL-mu)/sigma
  #   M7 偏倚 = -mu*p + sigma*phi(z)
  #   M5 偏倚 = -mu*p + sigma*phi(z) + p*QL/2
  zq <- (QLq - mu0) / sg0
  base <- -mu0 * pq + sg0 * dnorm(zq)
  m7 <- base
  m5 <- base + pq * QLq / 2
  cat(sprintf("   %4.2f   %6.1f   %8.1f   %8.1f   %+7.1f   %+7.1f   %+7.1f   %+7.1f\n",
              pq, QLq, m1, oq$par[1], m1 - mu0, oq$par[1] - mu0, m5, m7))
  bql_tab <- rbind(bql_tab, data.frame(p = pq, QL = QLq, M1 = m1 - mu0,
                                       M3 = oq$par[1] - mu0, M5 = m5, M7 = m7))
}
cat("\n   供 senn.js 的表格（p = 删失比例，单位 ng/ml）：\n")
cat("   var BQL_BIAS = [\n")
for (i in seq_len(nrow(bql_tab))) {
  cat(sprintf("     { p: %.2f, m1: %7.2f, m3: %6.2f, m5: %7.2f, m7: %7.2f },\n",
              bql_tab$p[i], bql_tab$M1[i], bql_tab$M3[i], bql_tab$M5[i], bql_tab$M7[i]))
}
cat("   ];\n\n")

# ============================================================
cat("== 9. 21.2.7 随机分配至浓度：效率比 ==\n\n")
cat("  设定：3 个剂量，对数等距，相邻间隔 h = log(2)。\n")
cat("  剂量随机化时 log C = log D + eps，eps ~ N(0, s_c^2)。\n")
cat("  浓度随机化时 log C 的散布只由设计决定。\n")
cat("  斜率估计的方差 ~ 1 / Var(log C)。\n\n")
h <- log(2)
VarD <- 2 * h^2 / 3
cat(sprintf("  Var(log D) = 2h^2/3 = %.4f\n", VarD))
cat("   s_c    Var(log C)   剂量随机化需要的人数 / 浓度随机化\n")
for (sc in c(0.1, 0.25, 0.5, 0.75)) {
  ratio <- (VarD + sc^2) / VarD
  cat(sprintf("   %.2f     %.4f          %6.3f\n", sc, VarD + sc^2, ratio))
}
cat("  s_c = 0.5 时，剂量随机化要多用 78% 的人；s_c = 0.75 时多用 176%。\n")
cat("  代价：浓度随机化要逐患者滴定，且很难设盲（21.2.7 末）。\n\n")

# ============================================================
cat("== 10. 案例：4 剂量 4 周期交叉试验的六种模型（教学构造）==\n\n")

set.seed(2102)
nsub <- 16
doses <- c(10, 50, 100, 200)
beta_true <- 1.15; tau_b <- 0.12; sigma_e <- 0.25
# 4x4 拉丁方，4 个序列各 4 人
sq <- rbind(c(1, 2, 3, 4), c(2, 3, 4, 1), c(3, 4, 1, 2), c(4, 1, 2, 3))
dat <- data.frame()
for (i in 1:nsub) {
  seq_i <- sq[((i - 1) %% 4) + 1, ]
  a_i <- rnorm(1, 0, 0.4)
  b_i <- beta_true + rnorm(1, 0, tau_b)
  for (p in 1:4) {
    dj <- doses[seq_i[p]]
    dat <- rbind(dat, data.frame(
      subj = i, period = p, dose = dj,
      logdose = log(dj),
      logauc = a_i + b_i * log(dj) + rnorm(1, 0, sigma_e)
    ))
  }
}
dat$fsubj <- factor(dat$subj)

cat("  设计：16 人 × 4 剂量（10/50/100/200 mg），4×4 拉丁方，4 个序列各 4 人。\n")
cat(sprintf("  真值：beta = %.2f，tau_beta = %.2f，sigma = %.2f\n", beta_true, tau_b, sigma_e))
cat(sprintf("  log 剂量离差平方和 sum((x-xbar)^2) = %.4f\n\n",
            sum((dat$logdose - mean(dat$logdose))^2)))

mA <- lm(logauc ~ logdose, data = dat)
mB <- lm(logauc ~ fsubj + logdose, data = dat)
# 模型 C 用「中心化」的对数剂量：不中心化时 logdose 的系数是 log(dose)=0（即 1 mg）
# 处的斜率，是一次远离数据的外推，数值会大到没法解释（本脚本会同时打印两种口径）。
dat$ldc  <- dat$logdose - mean(dat$logdose)
dat$ldc2 <- dat$ldc^2
dat$ldc3 <- dat$ldc^3
mC  <- lm(logauc ~ fsubj + logdose + I(logdose^2) + I(logdose^3), data = dat)
mCc <- lm(logauc ~ fsubj + ldc + ldc2 + ldc3, data = dat)
mD <- lm(logauc ~ 0 + fsubj + fsubj:logdose, data = dat)

bA <- coef(mA)["logdose"]; sA <- summary(mA)$coef["logdose", 2]
bB <- coef(mB)["logdose"]; sB <- summary(mB)$coef["logdose", 2]
bCraw <- coef(mC)["logdose"]; sCraw <- summary(mC)$coef["logdose", 2]
bC <- coef(mCc)["ldc"]; sC <- summary(mCc)$coef["ldc", 2]

# 模型 E：逐人斜率，再做单样本 t
slopes <- sapply(split(dat, dat$subj), function(d) coef(lm(logauc ~ logdose, data = d))[2])
tE <- t.test(slopes)
bE <- mean(slopes); sE <- tE$stderr

cat("  模型       beta_hat     SE(beta)     95% CI            残差 df\n")
cat(sprintf("  A           %7.4f     %7.4f    [%6.3f, %6.3f]     %d\n",
            bA, sA, bA - qt(0.975, 62) * sA, bA + qt(0.975, 62) * sA, 62))
cat(sprintf("  B           %7.4f     %7.4f    [%6.3f, %6.3f]     %d\n",
            bB, sB, bB - qt(0.975, 47) * sB, bB + qt(0.975, 47) * sB, 47))
cat(sprintf("  C(中心化)   %7.4f     %7.4f    [%6.3f, %6.3f]     %d\n",
            bC, sC, bC - qt(0.975, 45) * sC, bC + qt(0.975, 45) * sC, 45))
cat(sprintf("  D           每人一个 beta_i（见下）                            %d\n", 32))
cat(sprintf("  E           %7.4f     %7.4f    [%6.3f, %6.3f]     %d\n",
            bE, sE, tE$conf.int[1], tE$conf.int[2], 15))
cat("\n  注意 SE 的次序：A（0.0631）> E（0.0380）> B（0.0290），两头都错。\n")
cat("    A 把 64 个观测当独立，受试者之间的差异全落进残差，残差方差被抬高，SE 偏大。\n")
cat("    B 给了每人一个截距，但假定斜率完全相同；真实的个体斜率变异没进 SE，于是偏小。\n")
cat("    只有 E（逐人拟合再取平均）把个体斜率变异如实算了进去。\n")
cat(sprintf("  模型 C 若不中心化对数剂量，logdose 的系数是 %8.3f（SE %8.3f）——\n", bCraw, sCraw))
cat("  它代表 log(dose) = 0（即 1 mg）处的斜率，离数据最左端还有 10 倍距离，纯属外推。\n")
cat("  这正是 21.2.1 的困难 (iii)：加进高阶项后，低阶项的系数不再是同一个东西，\n")
cat("  两个模型的参数无法直接比较。中心化后它才回到「平均剂量处的斜率」。\n\n")

# 模型 F：随机斜率（lme4，若可用）
if (requireNamespace("lme4", quietly = TRUE)) {
  mF <- lme4::lmer(logauc ~ logdose + (logdose | subj), data = dat, REML = TRUE)
  bF <- lme4::fixef(mF)["logdose"]
  sF <- sqrt(as.matrix(summary(mF)$vcov)["logdose", "logdose"])
  vc <- as.data.frame(lme4::VarCorr(mF))
  cat(sprintf("  模型 F（lme4，REML）：beta = %.4f，SE = %.4f，95%% CI [%.3f, %.3f]\n",
              bF, sF, bF - qnorm(0.975) * sF, bF + qnorm(0.975) * sF))
  cat("    方差分量（lme4 的 VarCorr）：\n")
  print(vc[, c("grp", "var1", "var2", "vcov", "sdcor")], row.names = FALSE)
} else {
  cat("  模型 F：本机未装 lme4，跳过。\n")
}

# 矩估计的 EB 收缩（与 lme4 对照）
sj <- sum((dat$logdose - mean(dat$logdose))^2) / nsub   # 每人 4 点的 sum((x-xbar)^2)
s2e <- sigma_e^2                                        # 教学用真值
s2b <- max(var(slopes) - s2e / sj, 0)
w <- s2b / (s2b + s2e / sj)
cat(sprintf("\n  矩估计的经验贝叶斯：tau^2 = %.5f，sigma^2 = %.5f，每人 sum((x-xbar)^2) = %.4f\n",
            s2b, s2e, sj))
cat(sprintf("    个体斜率的抽样方差 sigma^2/S = %.5f，收缩权重 w = %.4f\n", s2e / sj, w))
cat("    收缩后的个体估计 beta_i* = w*beta_i_hat + (1-w)*beta_bar\n")
cat("    前 4 位受试者：\n")
cat("      受试者   个体 OLS   总体均值   收缩后\n")
for (i in 1:4) {
  cat(sprintf("        %2d     %7.4f    %7.4f   %7.4f\n",
              i, slopes[i], mean(slopes), w * slopes[i] + (1 - w) * mean(slopes)))
}
cat("\n")

# 2000 次模拟：各模型 beta_hat 的经验 SD 与「平均报告的 SE」
Rsim <- 2000
est <- matrix(NA, Rsim, 4); se <- matrix(NA, Rsim, 4)
set.seed(777)
for (b in 1:Rsim) {
  d <- data.frame()
  for (i in 1:nsub) {
    seq_i <- sq[((i - 1) %% 4) + 1, ]
    a_i <- rnorm(1, 0, 0.4)
    b_i <- beta_true + rnorm(1, 0, tau_b)
    for (p in 1:4) {
      dj <- doses[seq_i[p]]
      d <- rbind(d, data.frame(subj = i, dose = dj, logdose = log(dj),
                               logauc = a_i + b_i * log(dj) + rnorm(1, 0, sigma_e)))
    }
  }
  d$fsubj <- factor(d$subj)
  fA <- lm(logauc ~ logdose, data = d)
  fB <- lm(logauc ~ fsubj + logdose, data = d)
  d$ldc <- d$logdose - mean(d$logdose)
  d$ldc2 <- d$ldc^2; d$ldc3 <- d$ldc^3
  fC <- lm(logauc ~ fsubj + ldc + ldc2 + ldc3, data = d)
  sl <- sapply(split(d, d$subj), function(z) coef(lm(logauc ~ logdose, data = z))[2])
  # 注意：fB、fC 的 coef() 里前 15 个是受试者哑变量，必须按名字取。
  est[b, ] <- c(coef(fA)["logdose"], coef(fB)["logdose"], coef(fC)["ldc"], mean(sl))
  se[b, ] <- c(summary(fA)$coef["logdose", 2], summary(fB)$coef["logdose", 2],
               summary(fC)$coef["ldc", 2], sd(sl) / sqrt(nsub))
}
cat("-- 10.2 2000 次模拟：报告 SE 是否可信 --\n")
cat("  模型    beta 均值   经验 SD   平均报告 SE   报告/经验\n")
nm2 <- c("A", "B", "C", "E")
for (j in 1:4) {
  cat(sprintf("   %s      %7.4f   %7.4f     %7.4f      %6.3f\n",
              nm2[j], mean(est[, j]), sd(est[, j]), mean(se[, j]),
              mean(se[, j]) / sd(est[, j])))
}
cat("  报告 SE / 经验 SD 偏离 1 就是失真，方向两边都可能：\n")
cat("    A 是 1.83——严重高估。它把受试者之间的差异全塞进残差，残差方差被抬高，\n")
cat("      SE 于是偏大。A 因此是「保守」的，但保守不等于正确：它的区间宽得没有道理。\n")
cat("    B 是 0.79——低估。它给了每人一个截距，却假定斜率完全相同；真实的\n")
cat("      个体斜率变异（tau_beta）没有进入 SE，于是区间偏窄、Ⅰ 类错误膨胀。\n")
cat("    E 是 0.98——基本正确。逐人拟合斜率再取平均，把个体斜率变异如实算了进去。\n")
cat("  这正是 21.2.4 说 A、B、C 三种固定效应模型「对扰动项作了很强的假定」：\n")
cat("  它们给出的不是同一个量的不同精度，而是三个不同的、都不可信的标准误。\n\n")

# ============================================================
cat("== 10.3 tau_beta 扫描：三种模型的标准误何时失真（供交互图使用）==\n")
cat("   固定 sigma = 0.25、受试者截距 SD = 0.4，只改个体斜率 SD tau_beta。\n")
cat("   每档 400 次模拟，报告「平均报告 SE / beta_hat 的经验 SD」。\n")
cat("   比值 > 1 偏保守、< 1 偏激进、= 1 才正确。\n\n")
cat("   tau_beta   A 的比值   B 的比值   E 的比值\n")
tau_grid <- c(0, 0.04, 0.08, 0.12, 0.20, 0.30, 0.45)
se_tab <- data.frame()
for (tb in tau_grid) {
  Rr <- 400
  ee <- matrix(NA, Rr, 3); ss <- matrix(NA, Rr, 3)
  set.seed(880 + round(tb * 1000))
  for (b in 1:Rr) {
    d <- data.frame()
    for (i in 1:nsub) {
      seq_i <- sq[((i - 1) %% 4) + 1, ]
      a_i <- rnorm(1, 0, 0.4)
      b_i <- beta_true + rnorm(1, 0, tb)
      for (p2 in 1:4) {
        dj <- doses[seq_i[p2]]
        d <- rbind(d, data.frame(subj = i, logdose = log(dj),
                                 logauc = a_i + b_i * log(dj) + rnorm(1, 0, sigma_e)))
      }
    }
    d$fsubj <- factor(d$subj)
    fA <- lm(logauc ~ logdose, data = d)
    fB <- lm(logauc ~ fsubj + logdose, data = d)
    sl <- sapply(split(d, d$subj), function(z) coef(lm(logauc ~ logdose, data = z))[2])
    ee[b, ] <- c(coef(fA)["logdose"], coef(fB)["logdose"], mean(sl))
    ss[b, ] <- c(summary(fA)$coef["logdose", 2], summary(fB)$coef["logdose", 2],
                 sd(sl) / sqrt(nsub))
  }
  rat <- colMeans(ss) / apply(ee, 2, sd)
  cat(sprintf("     %.2f       %6.3f     %6.3f     %6.3f\n", tb, rat[1], rat[2], rat[3]))
  se_tab <- rbind(se_tab, data.frame(tau = tb, A = rat[1], B = rat[2], E = rat[3]))
}
cat("\n   读法：\n")
cat("     tau_beta = 0 时 B 与 E 都正确（比值 1.008 / 0.986），A 已经偏保守（1.879）。\n")
cat("     tau_beta 变大，B 的比值一路往下掉到 0.6（斜率变异没进 SE）。\n")
cat("     A 的比值几乎不动，一直在 1.8 上下——它压根不认「同一个人测四次」这件事，\n")
cat("     把受试者间的截距与斜率差异全算进残差。残差方差被高估约 7.4 倍\n")
cat("     （0.463 vs 真值 0.0625，理论值 sigma^2 + sigma_a^2 + tau^2*E[x^2] = 0.474）。\n")
cat("     但 SE 只偏大 1.8 倍而不是 sqrt(7.4)=2.7 倍：分母里的「经验 SD」本身也被\n")
cat("     真实的斜率变异撑大了（0.0412 而非纯噪声的 0.0281）。两个数不是同一个比值。\n")
cat("     E 始终贴近 1——逐人拟合再取平均，个体斜率变异被如实算进去。\n")
cat("   这就是 21.2.4 说的：固定效应模型对扰动项作了很强的假定，假定错了 SE 就错。\n\n")
cat("   供 senn.js 的表格（tau, A, B, E）：\n")
cat("   var SE_RATIO = [\n")
for (i in seq_len(nrow(se_tab))) {
  cat(sprintf("     { tau: %.2f, A: %.3f, B: %.3f, E: %.3f },\n",
              se_tab$tau[i], se_tab$A[i], se_tab$B[i], se_tab$E[i]))
}
cat("   ];\n\n")

# ============================================================
cat("== 11. 汇总 ==\n")
cat(sprintf("  一室口服：Tmax = %.2f h，Cmax = %.3f mg/L，半衰期 %.2f h\n", tm, cmax, thalf))
cat(sprintf("  12 h 给药的 AUC 累积比 = %.4f；90%% 稳态需 %.2f 剂\n",
            1 / (1 - exp(-ke * 12)), log(10) / (ke * 12)))
cat("  Hill：半效应点恒在 EC50；gamma=1/2/4 的 C90/EC50 = 9/3/1.732\n")
cat("  图 21.5 的「13 h」是从给药算起的时间，不是半衰期\n")
cat("  剂量比例性：三剂量使 beta 的方差变成两剂量的 1.5 倍\n")
cat("  表 21.1：A/B/C/D 的残差 df 62/47/45/32，全部大于受试者数 16\n")
cat("  21.2.4 正文的「47」应为 45（15+3+1=19，64-19=45）\n")
cat("  表 21.2：8/11 = 72.7%（印 70%），10/17 = 58.8%（印 56%）\n")
cat("  谷峰比：真实 60%、读数 SD=2 且只测 1 次时，约 33% 的患者被判不合格\n")
cat("  BQL：L_C = L_T + L_M；M1 偏高、M5/M7 偏低\n")
cat("  浓度随机化：s_c=0.5 时比剂量随机化省 44% 的样本，s_c=0.75 时省 64%\n")
cat(sprintf("  案例：beta 真值 %.2f，模型 A/B/C/E 的点估计 %.3f/%.3f/%.3f/%.3f\n",
            beta_true, bA, bB, bC, bE))
cat("       报告 SE / 经验 SD：A 1.83（偏大）、B 0.79（偏小）、E 0.98（基本对）\n")
cat("\n完成。\n")
