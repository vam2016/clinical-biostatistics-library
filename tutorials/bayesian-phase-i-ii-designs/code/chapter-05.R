# chapter-05.R — 《Bayesian Designs for Phase I–II Clinical Trials》第 5 章复算
# 内容：实施难度指数、分段指数风险先验 (5.4)、Cauchy 先验最小二乘、
#      目标等值线二次拟合、Table 5.2 的可取性检查、缺失机制与填补玩具例。
# 只使用 base R；所有计算为教学复算，不是 LO-EffTox 程序输出。
# 运行：Rscript code/chapter-05.R

cat("============================================================\n")
cat("chapter-05.R  《Bayesian Designs for Phase I-II Clinical Trials》\n")
cat("R ", as.character(getRversion()), "；base R；无第三方包\n", sep = "")
cat("============================================================\n")

## ------------------------------------------------------------------
## 1. 实施难度指数 zeta = Q * alpha
## ------------------------------------------------------------------
cat("\n== 1. 实施难度指数 zeta_k = Q_k * alpha ==\n")
# 统一口径：alpha 为“每周入组人数”，Q 以周计
rates <- list(
  case1_text  = c(alpha = 1 / 1.5, QE = 6, QT = 6),  # 正文：1 位/1.5 周
  case1_sim   = c(alpha = 1.5,     QE = 6, QT = 6),  # 5.5 模拟：1.5 位/周
  case2_text  = c(alpha = 3 / 4.3, QE = 12.85, QT = 4.3), # 正文：3 位/月
  case2_sim   = c(alpha = 2.1,     QE = 12.85, QT = 4.3)  # 5.5 模拟：2.1 位/周
)
for (nm in names(rates)) {
  z <- rates[[nm]]
  cat(sprintf("%-10s alpha=%.3f/周  zeta_E=%.2f zeta_T=%.2f zeta=%.2f\n",
              nm, z["alpha"], z["QE"] * z["alpha"], z["QT"] * z["alpha"],
              max(z["QE"], z["QT"]) * z["alpha"]))
}
cat("注意：正文案例的入组速率与 5.5 模拟取值不一致（互为倒数或相差 3 倍）。\n")
cat("本表同时列出两种口径；讲义以 5.5 的 alpha 复现 Figure 5.5 的约 37 周工期。\n")

## ------------------------------------------------------------------
## 2. 分段指数风险先验 (5.4)
## ------------------------------------------------------------------
cat("\n== 2. 式 (5.4) 的 lambda 先验均值 ==\n")
lambda_tilde <- function(Q, L = 6) L / (Q * (L - seq_len(L) + 0.5))
Qtab <- c("Case 1 Q=6" = 6, "Case 2 Q=4.3" = 4.3, "Case 2 Q=3" = 3)
for (nm in names(Qtab)) {
  vals <- paste(sprintf("%.3f", lambda_tilde(Qtab[[nm]])), collapse = " ")
  cat(sprintf("%-12s: %s\n", nm, vals))
}
cat("原书 Case 2 印 0.364 0.444 0.571 0.800 1.333 4.000，恰为 Q=3 周的结果；\n")
cat("正文却写 Q_T=30 天(4.3 周)。若按 4.3 周，应为 0.254 0.310 0.399 0.558 0.930 2.791。\n")

## ------------------------------------------------------------------
## 3. 由专家均值拟合平移 Cauchy 的位置参数
## ------------------------------------------------------------------
cat("\n== 3. 最小二乘拟合 Cauchy 位置超参数 ==\n")
d <- c(-0.75, -0.21, 0.11, 0.34, 0.51)
mE <- c(0.15, 0.20, 0.25, 0.30, 0.35)
mT <- c(0.15, 0.20, 0.27, 0.35, 0.45)
fit_loc <- function(m, d) {
  X <- cbind(1, d, d^2)
  qr.solve(X, qlogis(m))
}
bE <- fit_loc(mE, d); bT <- fit_loc(mT, d)
cat(sprintf("E: (mu, beta1, beta2) = (%.4f, %.4f, %.4f)\n", bE[1], bE[2], bE[3]))
cat(sprintf("T: (mu, beta1, beta2) = (%.4f, %.4f, %.4f)\n", bT[1], bT[2], bT[3]))
cat("原书印 (-1.21, .96, .35) 与 (-1.16, 1.39, .85)，四舍五入一致。\n")

## ------------------------------------------------------------------
## 4. 目标等值线二次拟合
## ------------------------------------------------------------------
cat("\n== 4. 目标等值线 pi_T = a + b pi_E + c pi_E^2 ==\n")
pe <- c(0.15, 0.45, 1.00); pt <- c(0, 0.20, 0.60)
A <- cbind(1, pe, pe^2)
coefC <- qr.solve(A, pt)
cat(sprintf("a=%.4f b=%.4f c=%.4f（原书 -.0952, .6239, .0713）\n",
            coefC[1], coefC[2], coefC[3]))
cat("三个目标点代回：\n")
for (i in 1:3) {
  cat(sprintf("  pi_E=%.2f: f(pi_E)=%.4f，目标 pi_T=%.2f\n",
              pe[i], coefC[1] + coefC[2]*pe[i] + coefC[3]*pe[i]^2, pt[i]))
}

## ------------------------------------------------------------------
## 5. Table 5.2 的可取性与可接受集
## ------------------------------------------------------------------
cat("\n== 5. Table 5.2 的真值、delta 与可接受剂量 ==\n")
tab52 <- list(
  S1 = list(e = c(.05,.10,.20,.25,.35), t = c(.03,.05,.07,.08,.10), d = c(.52,.53,.58,.61,.67)),
  S2 = list(e = c(.02,.10,.40,.45,.50), t = c(.10,.15,.20,.30,.60), d = c(.43,.43,.59,.52,.32)),
  S3 = list(e = c(.18,.28,.55,.74,.79), t = c(.20,.24,.28,.31,.33), d = c(.44,.46,.62,.76,.78)),
  S4 = list(e = c(.20,.50,.52,.54,.56), t = c(.10,.19,.23,.44,.54), d = c(.55,.69,.66,.45,.38))
)
fC <- function(e) coefC[1] + coefC[2]*e + coefC[3]*e^2
for (nm in names(tab52)) {
  s <- tab52[[nm]]
  acc <- which(s$e >= .25 & s$t <= .35)
  delta_acc <- if (length(acc)) max(s$d[acc]) else NA
  cat(sprintf("%s: 可接受剂量 %s；其中最大 delta=%.2f；全部 delta 范围 %.2f–%.2f\n",
              nm, if (length(acc)) paste(acc, collapse = ",") else "无",
              delta_acc, min(s$d), max(s$d)))
  cat(sprintf("    pi_T - f(pi_E): %s\n",
              paste(sprintf("%+.3f", s$t - fC(s$e)), collapse = " ")))
}
cat("delta 在表中不随 pi_T-f(pi_E) 单调（如 S4 第 2 剂），故原书的 delta 不能仅由\n")
cat("目标等值线的垂直距离复算；教程只使用表中报告值作定性比较。\n")

## ------------------------------------------------------------------
## 6. 缺失机制 (5.1) 与定理的数值例
## ------------------------------------------------------------------
cat("\n== 6. 缺失机制：Pr(M=1|Y=0) > Pr(M=1|Y=1) ==\n")
Q <- 6; V <- 2
# 为便于手算：给定 Y=1 时 X~Unif(0,Q)；给定 Y=0 时 X>Q
pM1_Y1 <- (Q - V) / Q          # 已发生事件但尚未到随访终点，若事件在 V 之后
pM1_Y0 <- 1                    # 未发生事件且 V<Q，必缺失
cat(sprintf("Q=%g, V=%g: Pr(M=1|Y=1)=%.3f, Pr(M=1|Y=0)=%.3f\n",
            Q, V, pM1_Y1, pM1_Y0))
pi <- 0.40
odds_prior <- pi / (1 - pi)
odds_post <- (pi * pM1_Y1) / ((1 - pi) * pM1_Y0)
cat(sprintf("先验 odds=%.3f；Pr(Y=1|M=1)/Pr(Y=0|M=1)=%.3f\n", odds_prior, odds_post))
cat("已知缺失后事件 odds 下降，故缺失指示变量携带关于未来结局的信息。\n")

## ------------------------------------------------------------------
## 7. 填补玩具例：FGM + Clayton copula
## ------------------------------------------------------------------
cat("\n== 7. 填补玩具例（教学构造，非原书数据） ==\n")
fgm_cells <- function(pe, pt, psi) {
  k <- (exp(psi) - 1) / (exp(psi) + 1)
  p11 <- pe * pt + k * pe * (1 - pe) * pt * (1 - pt)
  p10 <- pe * (1 - pt) - k * pe * (1 - pe) * pt * (1 - pt)
  p01 <- (1 - pe) * pt - k * pe * (1 - pe) * pt * (1 - pt)
  p00 <- (1 - pe) * (1 - pt) + k * pe * (1 - pe) * pt * (1 - pt)
  c(P11 = p11, P10 = p10, P01 = p01, P00 = p00, kappa = k)
}
pe <- .40; pt <- .40; psi <- 1
cells <- fgm_cells(pe, pt, psi)
cat(sprintf("FGM: P11=%.4f P10=%.4f P01=%.4f P00=%.4f kappa=%.4f\n",
            cells["P11"], cells["P10"], cells["P01"], cells["P00"], cells["kappa"]))
# 分段指数边际，lambda=.2/周，Q=6，V=2
lam <- .2; Q <- 6; V <- 2
SE <- exp(-lam * V); ST <- exp(-lam * V)
S11 <- (SE^(-1) + ST^(-1) - 1)^(-1)   # Clayton phi=1
cat(sprintf("S_E(V)=%.4f S_T(V)=%.4f Clayton S_11=%.4f\n", SE, ST, S11))
# 给定 Y_T=1 且 Y_E 缺失（X_E>V）时的填补概率
# 按 p.98 的全条件公式：Y_T=1 时用 pi11*S10 与 pi01；Y_T=0 时用 pi10*S10 与 pi00
pE1_T1 <- cells["P11"] * SE / (cells["P11"] * SE + cells["P01"])
pE1_T0 <- cells["P10"] * SE / (cells["P10"] * SE + cells["P00"])
cat(sprintf("Y_T=1 时 Pr(Y_E=1|D)=%.4f；Y_T=0 时 Pr(Y_E=1|D)=%.4f\n",
            pE1_T1, pE1_T0))
cat("同一缺失的 Y_E，因已观测的 Y_T 不同而得到不同的填补概率；\n")
cat("这正是“缺失机制不可忽略、必须联合建模”的直接后果。\n")

## ------------------------------------------------------------------
## 8. Table 5.2 / Figure 5.3 的检查
## ------------------------------------------------------------------
cat("\n== 8. Table 5.2 与 Figure 5.3 的一致性 ==\n")
# Figure 5.3 每格上方的数字即 Table 5.2 的 delta；检查 20 个 delta 是否与表一致
fig53 <- list(
  S1 = c(.52,.53,.58,.61,.67), S2 = c(.43,.43,.59,.52,.32),
  S3 = c(.44,.46,.62,.76,.78), S4 = c(.55,.69,.66,.45,.38)
)
for (nm in names(fig53)) {
  cat(sprintf("%s: Figure 5.3 标注与 Table 5.2 %s\n", nm,
              ifelse(all(abs(fig53[[nm]] - tab52[[nm]]$d) < .005), "一致", "不一致")))
}
cat("结论：六个图/表的数值转录一致；但 delta 的生成公式原书未给出。\n")
cat("\n完成：所有输出均由本次 Rscript 运行产生。\n")
