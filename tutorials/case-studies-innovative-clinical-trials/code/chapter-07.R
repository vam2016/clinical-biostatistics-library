# ============================================================
# 第 7 章 COVID-19 中的层级复合终点：DARE-19 试验
# 复算脚本（R 4.6.0 实跑）
# 原书数据：表 7.1、7.2、7.3、7.5、A.1–A.3；
# 公式 A4, A7, A8, A12, A23, A24, A25-A26。
# 本脚本不是对 DARE-19 受试者级数据的再分析，只用已发表汇总数。
# ============================================================

cat("== 1. ACTT-1：表 7.1 的 8 类有序分布 ==\n")
rd <- c(99, 158, 11, 23, 34, 16, 60, 33)   # remdesivir
pb <- c(76, 127, 6, 20, 40, 14, 72, 55)    # placebo
stopifnot(sum(rd) == 434, sum(pb) == 410)
cat(sprintf("n_remdesivir=%d, n_placebo=%d, 合计 N=%d\n", sum(rd), sum(pb), sum(rd)+sum(pb)))
# 等级越高越差；主动组患者等级低于对照 = 主动组获胜
W <- 0; L <- 0; T <- 0
for (i in 1:8) for (j in 1:8) {
  if (i < j) W <- W + rd[i] * pb[j]
  if (i > j) L <- L + rd[i] * pb[j]
  if (i == j) T <- T + rd[i] * pb[j]
}
O <- sum(rd) * sum(pb)
WP <- (W + 0.5 * T) / O
WO <- WP / (1 - WP)
NB <- 2 * WP - 1
NNT <- 1 / NB
cat(sprintf("W=%d, L=%d, T=%d, O=%d\n", W, L, T, O))
cat(sprintf("WP=%.4f, WO=%.4f, NB=%.4f, NNT=%.2f（向上取整 %d）\n", WP, WO, NB, NNT, ceiling(NNT)))
cat("表 7.2 报告：WP .56 (.53,.60), WO 1.29 (1.11,1.5), NB .13, NNT 8。\n")

cat("\n== 2. ACTT-1：U 统计量的 SE 与 CI（式 A7、A8、A12）==\n")
# 每个患者的个体获胜比例 p_j（主动组）与 q_i（对照组）；同一类别内取值相同
p <- numeric(8); q <- numeric(8)
for (i in 1:8) p[i] <- (sum(pb[seq_len(i-1)]) + 0.5 * pb[i]) / sum(pb)
for (j in 1:8) q[j] <- (sum(rd[-seq_len(j)]) + 0.5 * rd[j]) / sum(rd)
varp <- sum(rd * (p - WP)^2) / sum(pb)  # 按患者数加权，式 A8
varq <- sum(pb * (q - (1 - WP))^2) / sum(rd)
SE <- sqrt(varp / sum(pb) + varq / sum(rd))
Z <- (WP - 0.5) / SE
pval <- 2 * (1 - pnorm(abs(Z)))
cat(sprintf("SE(WP)=%.4f, Z=%.4f, 双侧 p=%.4f\n", SE, Z, pval))
cat(sprintf("WP 95%% CI = (%.3f, %.3f)\n", WP - 1.96*SE, WP + 1.96*SE))
se_log <- SE / (WP * (1 - WP))
cat(sprintf("WO 95%% CI（对数变换）= (%.3f, %.3f)\n", WO*exp(-1.96*se_log), WO*exp(1.96*se_log)))
cat(sprintf("SE*sqrt(N) = %.4f；表 7.2 的 SE=.0192、SD=.5578（N=844）。\n", SE*sqrt(844)))
cat("读法：WP/WO/NNT 与表 7.2 到两位一致；复算 SE 略大，CI 略宽，不逐位复现原书。\n")

cat("\n== 3. 应答者分析：把 8 类压成二分类 ==\n")
imp_rd <- sum(rd[1:2]); imp_pb <- sum(pb[1:2])
fail_rd <- sum(rd) - imp_rd; fail_pb <- sum(pb) - imp_pb
Wb <- imp_rd * fail_pb; Lb <- fail_rd * imp_pb
Tb <- imp_rd * imp_pb + fail_rd * fail_pb
Ob <- sum(rd) * sum(pb)
WPb <- (Wb + 0.5*Tb)/Ob
WOb <- WPb/(1-WPb)
NNTb <- 1/(2*WPb-1)
RD <- imp_rd/sum(rd) - imp_pb/sum(pb)
cat(sprintf("改善（1-2 类）比例：remdesivir %.1f%%，placebo %.1f%%；风险差 %.3f\n",
            100*imp_rd/sum(rd), 100*imp_pb/sum(pb), RD))
cat(sprintf("WR=%.3f, WO=%.3f, NNT=%.2f（向上取整 %d）；1/RD=%.2f\n", Wb/Lb, WOb, NNTb, ceiling(NNTb), 1/RD))
cat(sprintf("SES（SD=0.50）= %.3f；SES（SD=0.5578）= %.3f\n", (2*WPb-1)/.50, (2*WPb-1)/.5578))
cat("原书：59% vs 50%，WO 1.2，NNT 11；SES 0.2。\n")

cat("\n== 4. NNT 表（表 A.1）==\n")
ks <- c(1.05,1.1,1.15,1.2,1.25,1.3,1.35,1.4,1.45,1.5,2,3)
nnt <- (ks+1)/(ks-1)
cat(paste(sprintf("%.2f→%d", ks, ceiling(nnt - 1e-9)), collapse="; "), "\n")
cat("读法：WO=1.2 时 NNT=11；WO=1.4 时 NNT=6（先算精确值再向上取整）。\n")

cat("\n== 5. 样本量：式 A23/A24，表 A.2/A.3 ==\n")
size_wo <- function(WO, power, alpha, SD=1/sqrt(3)) {
  th <- WO/(WO+1)
  SD^2 * (qnorm(1-alpha/2) + qnorm(power))^2 / (th-0.5)^2
}
for (WO in c(1.10,1.15,1.20,1.25,1.30,1.35,1.40,1.45,1.50)) {
  cat(sprintf("WO=%.2f, WP=%.4f：N80=%d, N90=%d\n", WO, WO/(WO+1),
              ceiling(size_wo(WO,.8,.05)-1e-9), ceiling(size_wo(WO,.9,.05)-1e-9)))
}
cat("表 A.2 给 1.10: 4616/6179；1.25: 848/1135；1.50: 262/351。\n")
cat("\n最小可检测 WO（N 固定，α=.05 双侧，50% 功效，式 A24）：\n")
for (N in c(100,500,1000,1250,1500,2000,3000,4000,7200)) {
  th <- 0.5 + qnorm(.975)/sqrt(3*N)
  wo <- th/(1-th)
  cat(sprintf("N=%4d → WO=%.2f, WP=%.4f\n", N, wo, th))
}
cat("表 A.3 给 N=1250→1.14；3000→1.09；7200→1.05。\n")

cat("\n== 6. ACTT-1 的 816/874/826/850 ==\n")
th <- 1.29/2.29
cat(sprintf("SD=.5578 → N=%.1f（表 7.3 写 816）\n", size_wo(1.29,.9,.05,.5578)))
cat(sprintf("SD=1/sqrt(3)=.5774 → N=%.1f（表 7.3 写 874）\n", size_wo(1.29,.9,.05,1/sqrt(3))))
coef <- 1 - sum(((rd+pb)/844)^3)
cat(sprintf("并列系数 Coef=1-Sum(t_i/N)^3=%.4f（原书 .945）\n", coef))
cat(sprintf("874*Coef=%.1f（表 7.3 写 826）\n", size_wo(1.29,.9,.05,1/sqrt(3))*coef))
# 获胜比公式 A25/A26：并列率 .201，WR=1.37
WR <- 1.37; pties <- .201; k <- .5
sig2 <- 4*(1+pties)/(3*k*(1-k)*(1-pties))
cat(sprintf("WR=1.37, pties=.201：sigma^2=%.3f；N=%.1f（表 7.3 写 850）\n",
            sig2, sig2*(qnorm(.975)+qnorm(.9))^2/(log(WR))^2))

cat("\n== 7. DARE-19 设计与结果 ==\n")
# 设计：WO=1.23，双侧 α=.025，80% 功效
cat(sprintf("DARE-19 设计：WO=1.23, 双侧 α=.025, 80%% 功效 → N=%.0f（原书 1200）\n",
            size_wo(1.23,.8,.025)))
th1200 <- .5 + qnorm(1-.025/2)/sqrt(3*1200)
wo1200 <- th1200/(1-th1200)
nnt1200 <- (wo1200+1)/(wo1200-1)
cat(sprintf("N=1200 时最小可检测 WO=%.3f（原书 1.15），NNT=%.1f→%d\n",
            wo1200, nnt1200, ceiling(nnt1200 - 1e-9)))
cat("实际随机化 1250 例，95 中心，7 国。\n")
cat("主要结果：WO=1.09 (0.97,1.22), p=.14；直接 WO=1.07 (0.94,1.21), p=.33；NNT=24。\n")
cat(sprintf("WP(WO=1.09)=%.3f；NNT=(1.09+1)/(1.09-1)=%.2f→%d\n",
            1.09/2.09, 2.09/.09, ceiling(2.09/.09)))
cat("7.5% ties, 47.8% wins, 44.6% losses；直接 WP=.478+.5*.075=.5155，WO≈1.064。\n")
cat("注意：主分析 WO 来自分层 Cox（1/HR），直接配对 WO 1.07；两者不要混用。\n")

cat("\n== 8. 分布示例（式 4、6）与 PH 关系 ==\n")
cat(sprintf("N(0,1) vs N(1,1)：θ=%.3f；N(0,1) vs N(1,4)：θ=%.3f\n",
            pnorm(1/sqrt(2)), pnorm(1/sqrt(5))))
cat(sprintf("Bernoulli p=.6, q=.3：θ=%.3f, WO=%.3f\n", (0.6-0.3+1)/2, ((0.6-0.3+1)/2)/(1-(0.6-0.3+1)/2)))
cat("PH、无删失、无并列：WO=1/HR；HR=.8 → WO=1.25, θ=.556。\n")

cat("\n== 9. A12 的符号 ==\n")
cat("按原书 A12 上界也写成 exp(-Z*SE/...)，上下界相同，CI 退化为一点；\n")
cat("正确写法应为下界 exp(-Z*...)、上界 exp(+Z*...)。本讲按正确写法使用。\n")

cat("\n完成。所有数值由本脚本计算；表 7.1/7.2/7.3 的转录值用于对照。\n")
