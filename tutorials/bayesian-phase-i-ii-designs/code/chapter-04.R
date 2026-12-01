# chapter-04.R — 《Bayesian Designs for Phase I–II Clinical Trials》第 4 章复算
# 内容：EffTox 权衡等值线、FGM copula、先验 ESS 的 delta 近似、
#       Table 4.1–4.6 的加总与一致性检查、三分结局的 CR 模型反解、
#       TTE 设计中 AUSC 比值的数值示例。
# 只使用 base R，不依赖第三方包；所有模拟/积分均为教学复算，不是 EffTox 程序输出。
# 运行：Rscript code/chapter-04.R

cat("============================================================\n")
cat("chapter-04.R  《Bayesian Designs for Phase I-II Clinical Trials》\n")
cat("R ", as.character(getRversion()), "；base R；无第三方包\n", sep = "")
cat("============================================================\n")

## ------------------------------------------------------------------
## 1. 标准化剂量
## ------------------------------------------------------------------
cat("\n== 1. AML/MDS 试验的标准化剂量 ==\n")
d <- c(20, 30, 40, 50)
x <- log(d) - mean(log(d))
cat("d =", paste(d, collapse = ", "), "mg/m2\n")
cat("x =", paste(sprintf("%.4f", x), collapse = ", "), "\n")
cat(sprintf("sum(x) = %.1e（中心化后应为 0）\n", sum(x)))

## ------------------------------------------------------------------
## 2. 权衡等值线：由三对目标概率解 r，并查 Table 4.3
## ------------------------------------------------------------------
cat("\n== 2. 权衡等值线 r 与取值 ==\n")
# 按 (4.1) 的定义，三对点应为
#   pi1 = (p1E, 0), pi2 = (1, p2T), pi3 = (p3E, p3T)
# 原书/Table 4.3 把 pi2 与 pi3 的数值顺序写反；这里按定义重排。
contours <- list(
  C1 = c(p1E = .40, p2T = .75, p3E = .60, p3T = .30),
  C2 = c(p1E = .35, p2T = .60, p3E = .60, p3T = .30),
  C3 = c(p1E = .30, p2T = .50, p3E = .60, p3T = .40),
  C4 = c(p1E = .20, p2T = .45, p3E = .45, p3T = .35)
)

scaled_norm <- function(e, t, p) {
  (((e - 1) / (p["p1E"] - 1))^p["r"] +
   (t / p["p2T"])^p["r"])^(1 / p["r"])
}
solve_r <- function(p) {
  f <- function(r) {
    ((p["p3E"] - 1) / (p["p1E"] - 1))^r +
      (p["p3T"] / p["p2T"])^r - 1
  }
  lo <- 1e-8; hi <- 100
  for (i in 1:200) {
    mid <- (lo + hi) / 2
    if (f(mid) > 0) lo <- mid else hi <- mid
  }
  (lo + hi) / 2
}
phi <- function(e, t, p) 1 - scaled_norm(e, t, p)
for (k in names(contours)) {
  p <- contours[[k]]
  p["r"] <- solve_r(p)
  contours[[k]] <- p
  cat(sprintf("%s: pi1=(%.2f,0), pi2=(1,%.2f), pi3=(%.2f,%.2f), r=%.4f\n",
              k, p["p1E"], p["p2T"], p["p3E"], p["p3T"], p["r"]))
}

cat("\nTable 4.1 情形 1 的真值概率与 C1 的 phi：\n")
true1 <- rbind(c(.20, .25), c(.25, .35), c(.35, .55), c(.60, .60))
tab41_tradeoff <- c(63, 71, 87, 69)
ph <- apply(true1, 1, function(z) phi(z[1], z[2], contours$C1))
cat(sprintf("%6s %8s %10s %12s\n", "dose", "(piT,piE)", "phi", "table trade-off"))
for (j in 1:4) {
  cat(sprintf("%6d (%4.2f,%4.2f) %10.3f %12d\n",
              d[j], true1[j,1], true1[j,2], ph[j], tab41_tradeoff[j]))
}
cat("phi 的排序：", paste(d[order(ph)], collapse = " < "), "\n")
cat("原表 trade-off 的排序：", paste(d[order(tab41_tradeoff)], collapse = " < "), "\n")
cat("两者不是同一个数值尺度；原表分数由 EffTox 程序内部实现给出，\n")
cat("不能由 (4.1) 的三对目标概率直接复现。教程只采用其定性排序。\n")

cat("\nTable 4.3 情形 2：四个目标等值线下最高剂量的选中率 ==\n")
sel_high <- c(C1 = 53, C2 = 33, C3 = 20, C4 = 9)
cat("C1->C4 最高剂量(50 mg/m2)选中率：",
    paste(sprintf("%s=%d%%", names(sel_high), sel_high), collapse = ", "), "\n")
cat(sprintf("C2 相对 C1 下降：%d 个百分点（原书正文说 .53 -> .33）\n",
            sel_high["C1"] - sel_high["C2"]))

## 目标点约束检查（按定义重排后）
cat("\n目标点约束检查（重排后）：\n")
for (k in names(contours)) {
  p <- contours[[k]]
  cat(sprintf("%s: p1E < p3E? %s；p3T < p2T? %s\n", k,
              p["p1E"] < p["p3E"], p["p3T"] < p["p2T"]))
}

## ------------------------------------------------------------------
## 3. FGM copula
## ------------------------------------------------------------------
cat("\n== 3. FGM copula 的四格概率 ==\n")
fgm <- function(pe, pt, psi) {
  k <- (exp(psi) - 1) / (exp(psi) + 1)
  p11 <- pe * pt + k * pe * (1 - pe) * pt * (1 - pt)
  p10 <- pe * (1 - pt) - k * pe * (1 - pe) * pt * (1 - pt)
  p01 <- (1 - pe) * pt - k * pe * (1 - pe) * pt * (1 - pt)
  p00 <- (1 - pe) * (1 - pt) + k * pe * (1 - pe) * pt * (1 - pt)
  c(P11 = p11, P10 = p10, P01 = p01, P00 = p00, kappa = k)
}
for (psi in c(-2, 0, 1.0986, 3)) {
  z <- fgm(.60, .30, psi)
  cat(sprintf("psi=%7.4f kappa=%+.4f  P11=%.4f P10=%.4f P01=%.4f P00=%.4f  和=%.4f\n",
              psi, z["kappa"], z["P11"], z["P10"], z["P01"], z["P00"], sum(z[1:4])))
}
cat("边际检查 psi=1.0986：P(E=1)=",
    sprintf("%.4f", fgm(.60,.30,1.0986)["P11"] + fgm(.60,.30,1.0986)["P10"]),
    "，P(T=1)=",
    sprintf("%.4f", fgm(.60,.30,1.0986)["P11"] + fgm(.60,.30,1.0986)["P01"]), "\n")
cat("kappa 与 psi 一一对应：kappa=(e^psi-1)/(e^psi+1)，psi=0 即独立。\n")

## ------------------------------------------------------------------
## 4. 先验 ESS 的 delta 方法与校准
## ------------------------------------------------------------------
cat("\n== 4. 先验 ESS 的 delta 近似（教学简化：betaE2=0） ==\n")
muT <- c(.20, .25, .35, .60)
muE <- c(.25, .35, .55, .60)
etaT <- qlogis(muT); etaE <- qlogis(muE)
# 端点线性拟合：eta = mu + beta*x
fit_end <- function(eta, x) {
  A <- cbind(1, c(x[1], x[length(x)]))
  solve(A, eta[c(1, length(eta))])
}
bT <- fit_end(etaT, x); bE <- fit_end(etaE, x)
cat(sprintf("毒性端点拟合：muT=%+.4f, betaT=%+.4f\n", bT[1], bT[2]))
cat(sprintf("疗效端点拟合：muE=%+.4f, betaE1=%+.4f\n", bE[1], bE[2]))
cat("四个剂量的专家均值与端点拟合值：\n")
cat(sprintf("%6s %8s %10s %10s %10s %10s\n", "dose", "x", "piT elicit", "piT fit", "piE elicit", "piE fit"))
for (j in 1:4) {
  cat(sprintf("%6d %8.3f %10.3f %10.3f %10.3f %10.3f\n",
              d[j], x[j], muT[j], plogis(bT[1] + bT[2]*x[j]),
              muE[j], plogis(bE[1] + bE[2]*x[j])))
}
# delta 方差与 ESS
ess_delta <- function(mu, beta, xj, sigma) {
  p <- plogis(mu + beta * xj)
  deriv <- p * (1 - p)
  v <- deriv^2 * (sigma^2 + sigma^2 * xj^2)
  p * (1 - p) / v - 1
}
avg_ess <- function(mu, beta, sigma) {
  mean(ess_delta(mu, beta, x, sigma))
}
cat("\nsigma 与平均近似 ESS（毒性 / 疗效）：\n")
cat(sprintf("%8s %12s %12s\n", "sigma", "avg ESS T", "avg ESS E"))
for (s in c(.5, .7, 1, 1.5, 2, 2.8, 4, 6.5, 10)) {
  cat(sprintf("%8.1f %12.3f %12.3f\n", s,
              avg_ess(bT[1], bT[2], s), avg_ess(bE[1], bE[2], s)))
}
# 求解目标 ESS=.9 的 sigma
solve_sigma <- function(mu, beta, target = .9) {
  f <- function(s) avg_ess(mu, beta, s) - target
  lo <- .01; hi <- 50
  for (i in 1:200) {
    mid <- (lo + hi) / 2
    if (f(mid) > 0) lo <- mid else hi <- mid
  }
  (lo + hi) / 2
}
cat(sprintf("delta 近似下 ESS_target=.90 的 sigma：毒性 %.3f，疗效 %.3f\n",
            solve_sigma(bT[1], bT[2]), solve_sigma(bE[1], bE[2])))
cat("原书 p.74 报告 ESS=.90 时 sigma 约 2.8–2.9；\n")
cat("本讲 delta 近似是简化口径，数值不同，只用于演示“sigma 越小先验越强”的方向。\n")

## ------------------------------------------------------------------
## 5. Table 4.1–4.4 的加总与一致性检查
## ------------------------------------------------------------------
cat("\n== 5. Table 4.1–4.4 检查 ==\n")
# Table 4.1
sel1 <- rbind(c(3,20,50,14,13), c(4,22,21,53,0),
              c(83,8,0,0,9), c(5,0,0,0,95))
pat1 <- rbind(c(7,15,21,11,NA), c(6,16,14,24,NA),
              c(46,9,1,0,NA), c(13,2,0,0,NA))
cat("Table 4.1 选中率行和：", paste(rowSums(sel1), collapse = ", "), "\n")
cat("Table 4.1 治疗例数行和（不含 None）：",
    paste(apply(pat1[,1:4], 1, sum, na.rm = TRUE), collapse = ", "), "\n")
cat("注：情景 1、3、4 提前停止，故治疗例数少于 N=60；情景 2 用满 60 例。\n")

# Table 4.2
tab42 <- rbind(
  c(35,38,47,50,52,56),
  c(45,47,47,50,52,53),
  c(78,80,81,83,86,86),
  c(78,88,92,95,95,96)
)
Ns <- c(24,36,48,60,72,84)
cat("Table 4.2 每行随 N 单调不减：",
    paste(apply(tab42, 1, function(z) all(diff(z) >= 0)), collapse = ", "), "\n")
cat("N=48 与 N=60 的差：",
    paste(tab42[,3] - tab42[,4], collapse = ", "), "\n")
cat("N=24 -> N=84 的增量：",
    paste(tab42[,6] - tab42[,1], collapse = ", "), "\n")

# Table 4.3
sel3 <- rbind(c(4,22,21,53), c(5,34,28,33),
              c(4,36,39,20), c(6,47,38,9))
cat("Table 4.3 选中率行和：", paste(rowSums(sel3), collapse = ", "), "\n")
cat("Table 4.3 最高剂量选中率：", paste(sel3[,4], collapse = ", "),
    "（C1 到 C4 依次下降）\n")

# Table 4.4
ess_tab <- list(
  S1 = rbind(c(1,69,30,0,1), c(3,20,50,14,13), c(5,37,37,2,19)),
  S2 = rbind(c(0,46,50,4,0), c(4,22,21,53,0), c(8,43,32,15,3)),
  S3 = rbind(c(99,0,0,0,1), c(83,8,0,0,9), c(88,2,0,0,10)),
  S4 = rbind(c(15,1,0,0,84), c(5,0,0,0,95), c(6,0,0,0,94))
)
cat("Table 4.4 各情景、各 ESS 的选中率行和：\n")
for (s in names(ess_tab)) {
  cat(s, ":", paste(rowSums(ess_tab[[s]]), collapse = ", "), "\n")
}

## ------------------------------------------------------------------
## 6. 三分结局：CR/PO 模型与 Table 4.5
## ------------------------------------------------------------------
cat("\n== 6. 三分结局的 CR 模型与 Table 4.5 ==\n")
# 由 (4.4) 反解 etaT 与 etaE；etaE 是 P(E | E or N) 的 logit
cr_eta <- function(pt, pe) {
  etaT <- qlogis(pt)
  cond <- pe / (1 - pt)
  etaE <- if (cond >= 1) Inf else qlogis(cond)
  c(etaT = etaT, etaE = etaE, cond = cond)
}
true5 <- list(
  S1 = rbind(c(.30,.40), c(.50,.30), c(.70,.20)),
  S2 = rbind(c(.10,.20), c(.15,.50), c(.40,.40)),
  S3 = rbind(c(.10,.10), c(.15,.45), c(.20,.75)),
  S4 = rbind(c(.70,.10), c(.75,.15), c(.80,.20))
)
cat("每个情景的 etaT、etaE 与 P(E|E or N)：\n")
for (s in names(true5)) {
  cat(s, ":\n")
  for (j in 1:3) {
    z <- cr_eta(true5[[s]][j,1], true5[[s]][j,2])
    cat(sprintf("  dose %d: etaT=%+.3f etaE=%+7.3f  P(E|E or N)=%.3f\n",
                j, z["etaT"], z["etaE"], z["cond"]))
  }
}
cat("四个情景中条件概率均随剂量增大，满足 CR 模型的可识别约束。\n")
cat("若条件概率不随剂量增大，按 p.77 的说明不应使用该 CR 模型。\n")

# Table 4.5 行和与目标选择
sel5 <- list(
  S1 = c(88,2,0,1), S2 = c(0,76,21,3),
  S3 = c(0,18,81,1), S4 = c(1,2,0,97)
)
pat5 <- list(
  S1 = c(47.2,6.3,1.4), S2 = c(4.2,34.1,20.2),
  S3 = c(3.0,10.0,46.5), S4 = c(11.4,3.4,0.5)
)
cat("Table 4.5 选中率行和：",
    paste(sapply(sel5, sum), collapse = ", "), "\n")
cat("注意：情景 1 印为 88+2+0+1=91，缺 9 个百分点；原表如此，教程照录并标疑点。\n")
cat("Table 4.5 各情景治疗例数（三剂量之和）：",
    paste(sprintf("%.1f", sapply(pat5, sum)), collapse = ", "), "\n")

## ------------------------------------------------------------------
## 7. TTE 设计：同终点概率、不同风险形状的 AUSC
## ------------------------------------------------------------------
cat("\n== 7. AUSC：毒性概率相同但发生更早 ==\n")
# 两条 Weibull 生存曲线，S(3)=0.40，形状参数不同
tau <- 3
target_surv <- .60   # S(3)=.60，故 pi_T(3)=.40
weib <- function(t, lambda, alpha) exp(-lambda * t^alpha)
# 由 S(tau)=target 解 lambda
lam <- function(alpha, tau, s) (-log(s)) / tau^alpha
alpha_lo <- 1.5   # 低剂量：下降较慢，A_T 较大
alpha_hi <- 0.7   # 高剂量：早期下降更快，A_T 较小
lam_lo <- lam(alpha_lo, tau, target_surv)
lam_hi <- lam(alpha_hi, tau, target_surv)
cat(sprintf("低剂量形状 alpha=%.1f, lambda=%.4f\n", alpha_lo, lam_lo))
cat(sprintf("高剂量形状 alpha=%.1f, lambda=%.4f\n", alpha_hi, lam_hi))
cat(sprintf("两条曲线在 tau=%.1f 处的 S：%.4f / %.4f（相同）\n",
            tau, weib(tau, lam_lo, alpha_lo), weib(tau, lam_hi, alpha_hi)))
A <- function(lambda, alpha, tau) {
  integrate(function(t) weib(t, lambda, alpha), 0, tau,
            rel.tol = 1e-10)$value
}
A_lo <- A(lam_lo, alpha_lo, tau)
A_hi <- A(lam_hi, alpha_hi, tau)
cat(sprintf("A_T（低剂量）=%.4f；A_T（高剂量）=%.4f；高/低=%.4f\n",
            A_lo, A_hi, A_hi / A_lo))
cat("若只看 pi_T(tau)，两剂量完全相同（均为 .40，因为 S(tau)=.60）；\n")
cat("AUSC 能区分：高剂量毒性发生更早，A_T 更小，因而 A_T/A_E 更小、更不理想。\n")
cat("这正是 Figure 4.5(b) 的机制。\n")

# 疗效混合治愈率模型的 AUSC 示例
cat("\n疗效混合治愈率模型示例（omega=.60）：\n")
omega <- .60
alphaE <- 1.5
lamE <- lam(alphaE, tau, .50)
S_E <- function(t) 1 - omega + omega * exp(-lamE * t^alphaE)
A_E <- integrate(S_E, 0, tau, rel.tol = 1e-10)$value
A_T <- A(lam_lo, alpha_lo, tau)
cat(sprintf("A_E=%.4f（包含 %.0f%% 非易感者的平台面积）\n", A_E, 100*(1-omega)))
cat(sprintf("A_T/A_E=%.4f\n", A_T / A_E))

## ------------------------------------------------------------------
## 8. Table 4.6 的加总与目标剂量检查
## ------------------------------------------------------------------
cat("\n== 8. Table 4.6 检查 ==\n")
sel6 <- rbind(
  c(0.4,13.0,74.4,4.2,0.0),
  c(10.4,70.6,10.6,0.2,0.0),
  c(0.0,0.2,0.4,2.6,92.2),
  c(0.0,0.2,0.4,2.4,89.0)
)
rownames(sel6) <- c("S1_dec", "S2_dec", "S3_dec", "S3_inc")
cat("Table 4.6 选中率行和：", paste(rowSums(sel6), collapse = ", "), "\n")
cat("表中没有 None 列；未列出的百分比为提前停止/未选剂量。\n")
ratio6 <- rbind(
  c(1.11,1.24,1.54,2.06,2.44),
  c(1.24,1.31,1.34,1.26,1.02),
  c(1.06,1.20,1.64,2.78,4.36)
)
rownames(ratio6) <- c("S1","S2","S3")
cat("Table 4.6 各情景 A_T/A_E：\n")
for (s in rownames(ratio6)) {
  cat(s, ":", paste(sprintf("%.2f", ratio6[s,]), collapse = "  "), "\n")
}
cat("情景 1、2、3 的 AUSC 最大剂量分别是 ",
    paste(apply(ratio6, 1, function(z) which.max(z)), collapse = ", "),
    "；目标剂量分别为 3, 2, 5。\n", sep = "")
cat("情景 1 的最高原始比值在剂量 5（2.44），但其毒性概率 .72 已超过 .30，\n")
cat("故目标剂量是按可接受性约束后的剂量 3；这正是 AUSC 与门控规则的分工。\n")
cat("\n完成：所有输出均由本次 Rscript 运行产生。\n")
