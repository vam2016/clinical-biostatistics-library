# ============================================================
# 第 16 章 荟萃分析 —— 复算脚本
# Senn, Statistical Issues in Drug Development, 3e, 印刷页 307-337
#
# 本章数字分三类：
#   [原书]   直接印在书上的数，逐格核对
#   [复算]   按原书公式算出来的数，书上没印
#   [模拟]   教学构造的模拟，用来把论证跑成数字
#
# 章节对应：
#   1. 16.1   Fisher 合并 P
#   2. 16.2.8 效应量与「观测到优势」的概率（图 16.1）
#   3. 16.2.14 自由度：N-2k 与 N-k-1
#   4. 16.2.25 表 16.1 与表 16.2：四种编码
#   5. 16.2.25 图 16.4：权重扫描
#   6. 16.2.23 I^2 依赖单项研究的规模
#   7. 16.2.13 DerSimonian-Laird 矩估计
#   8. 16.2.20 两试验规则
#   9. 16.2.18 基线风险与回归到均值
#  10. 16.2.17 质量指数：beta^2 + gamma^2
#  11. 16.2.16 方差比 10:1
#  12. 16.2.21 网络荟萃分析的两两对比数
#  13. 汇总
#
# 运行：Rscript code/chapter-16.R
# 环境：R 4.6.0，base R
# ============================================================

cat("R:", R.version.string, "\n\n")

# ------------------------------------------------------------
# 1. 16.1 Fisher 合并 P
# ------------------------------------------------------------
cat("== 1. 16.1 Fisher 合并 P：-2 log P ~ chi^2(2k) ==\n")
pvals <- c(0.04, 0.10, 0.20, 0.30, 0.50)
X <- -2 * sum(log(pvals))
cat(sprintf("  k = %d 项研究的 P 值：%s\n", length(pvals), paste(pvals, collapse = ", ")))
cat("  单项贡献 -2 log P：\n")
for (p in pvals) cat(sprintf("    P = %.2f -> %.4f\n", p, -2 * log(p)))
cat(sprintf("  合计 = %.4f，自由度 2k = %d\n", X, 2 * length(pvals)))
cat(sprintf("  合并 P = %.6f\n", pchisq(X, 2 * length(pvals), lower.tail = FALSE)))
cat("  注意：P = 0.50 的研究（毫无证据）仍贡献 1.386，\n")
cat("        而它与一个 P = 0.50 的「反向」研究贡献完全相同。\n")

# 方向无关性：两个 z 值符号相反、绝对值相同
z_pos <- c(2.5, 1.8, 1.2); z_neg <- c(-2.5, 1.8, 1.2)
p_pos <- 2 * pnorm(-abs(z_pos)); p_neg <- 2 * pnorm(-abs(z_neg))
cat(sprintf("  数据甲 z = (%s)：合并 P = %.6f\n", paste(z_pos, collapse = ", "),
            pchisq(-2 * sum(log(p_pos)), 2 * length(z_pos), lower.tail = FALSE)))
cat(sprintf("  数据乙 z = (%s)：合并 P = %.6f\n", paste(z_neg, collapse = ", "),
            pchisq(-2 * sum(log(p_neg)), 2 * length(z_neg), lower.tail = FALSE)))
cat("  => 第一项研究的效应方向整个翻转，合并 P 一位不差。\n\n")

# ------------------------------------------------------------
# 2. 16.2.8 效应量与「观测到优势」的概率（图 16.1）
# ------------------------------------------------------------
cat("== 2. 16.2.8 效应量与观测到优势的概率（图 16.1）==\n")
cat("  两独立正态、等方差：P(A > B) = Phi(d / sqrt(2))，d 为 Glass 效应量\n")
for (d in c(0, 0.2, 0.5, 0.8, 1.0, 1.5, 2.0)) {
  cat(sprintf("    d = %.1f -> P = %.4f\n", d, pnorm(d / sqrt(2))))
}
cat(sprintf("  d = 1 -> %.4f   （书上 0.76；图 16.1 标注 0.7602）\n", pnorm(1 / sqrt(2))))
cat("  这不是「76% 的患者用 A 更好」。若两药对每位患者的差都是常数 400 ml，\n")
cat("  图 16.2 的两条直方图仍然重叠，且效应量只由组内标准差决定：\n")
cat("  入组标准越严（sigma 越小），效应量越大，而受益人数比例不变。\n\n")

# ------------------------------------------------------------
# 3. 16.2.14 自由度：N-2k 与 N-k-1
# ------------------------------------------------------------
cat("== 3. 16.2.14 自由度：N-2k 与 N-k-1 ==\n")
cat("  荟萃分析：每项试验为方差估计失去 2 个自由度 -> N - 2k\n")
cat("  无交互线性模型：从 N-1 中减去治疗 1 个、试验 k-1 个 -> N - k - 1\n")
for (k in c(2, 5, 10, 20)) {
  N <- 100 * k
  cat(sprintf("    k = %2d, N = %4d：荟萃 N-2k = %4d；线性模型 N-k-1 = %4d；差 = %d\n",
              k, N, N - 2 * k, N - k - 1, (N - k - 1) - (N - 2 * k)))
}
cat("  差恰为 k-1：正是被荟萃分析剔除、随后在固定效应分析中完全忽略的\n")
cat("  治疗-试验交互作用自由度。表 14.1 的例子 N=300, k=2：296 对 297。\n\n")

# ------------------------------------------------------------
# 4. 16.2.25 表 16.1 与表 16.2：四种编码
# ------------------------------------------------------------
cat("== 4. 16.2.25 表 16.1 与表 16.2：四种编码 ==\n")
dat <- data.frame(
  trial = c(1, 1, 2, 2),
  trt   = c("T1", "T2", "T1", "T2"),
  succ  = c(18, 5, 5, 4),
  n     = c(100, 100, 50, 50)
)
print(dat, row.names = FALSE)
cat("  （即表 14.1：试验 1 = 分层 F1，200 例；试验 2 = 分层 F2，100 例）\n\n")

fit_coded <- function(tc, label) {
  d <- dat
  d$trtcode   <- ifelse(d$trt == "T2", 1, 0)
  d$trialcode <- tc[as.character(d$trial)]
  m <- glm(cbind(succ, n - succ) ~ trtcode * trialcode, family = binomial, data = d)
  co <- summary(m)$coefficients
  list(label = label, est = co["trtcode", "Estimate"], se = co["trtcode", "Std. Error"], fit = m)
}
codings <- list(
  A = c(`1` = 0,    `2` = 1),
  B = c(`1` = 1,    `2` = 0),
  C = c(`1` = -1,   `2` = 1),
  E = c(`1` = -1/3, `2` = 2/3)
)
fits <- lapply(names(codings), function(nm) fit_coded(codings[[nm]], nm))
names(fits) <- names(codings)

cat("  统计学家   编码(试验1,试验2)   「治疗效应」估计   SE\n")
book_est <- c(A = -1.428, B = -0.245, C = -0.837, E = -1.034)
book_se  <- c(A = 0.528,  B = 0.703,  C = 0.439,  E = 0.423)
for (nm in names(fits)) {
  f <- fits[[nm]]
  cat(sprintf("    %s        (%5.2f, %5.2f)         %7.4f          %.4f    （书上 %7.3f, %.3f）\n",
              nm, codings[[nm]][1], codings[[nm]][2], f$est, f$se, book_est[nm], book_se[nm]))
}

cat("\n  设计平均的预测差（表 16.1 的 Difference 列，按患者数 2/3、1/3 加权）：\n")
mE <- fits$E$fit
newd <- data.frame(trtcode = c(0, 0, 1, 1), trialcode = c(-1/3, 2/3, -1/3, 2/3))
pr <- predict(mE, newd, type = "link")
cat(sprintf("    试验 1：T1 = %.4f，T2 = %.4f，差 = %.4f   （表 16.2：-1.516, -2.944, -1.428）\n",
            pr[1], pr[3], pr[3] - pr[1]))
cat(sprintf("    试验 2：T1 = %.4f，T2 = %.4f，差 = %.4f   （表 16.2：-2.197, -2.442, -0.245）\n",
            pr[2], pr[4], pr[4] - pr[2]))
cat(sprintf("    按 2/3、1/3 加权 = %.4f，SE = %.4f   （表 16.1：-1.034, 0.423）\n",
            fits$E$est, fits$E$se))

cat("\n  对照：逆方差加权的固定效应荟萃分析\n")
e1 <- fits$A$est; s1 <- fits$A$se
e2 <- fits$B$est; s2 <- fits$B$se
w1 <- 1/s1^2; w2 <- 1/s2^2
est_ma <- (w1*e1 + w2*e2)/(w1 + w2)
se_ma  <- sqrt(1/(w1 + w2))
cat(sprintf("    权重 %.4f / %.4f -> 估计 = %.4f，SE = %.4f\n", w1/(w1+w2), w2/(w1+w2), est_ma, se_ma))
cat("  => 与表 16.1 的 -1.034 不同：一个是「设计平均预测」，一个是「逆方差估计」。\n")
cat("     这正是 16.2.13 的要点：估计与预测不是一回事。\n\n")

# ------------------------------------------------------------
# 5. 16.2.25 图 16.4：权重扫描
# ------------------------------------------------------------
cat("== 5. 图 16.4：估计、SE 与 Wald 统计量随「试验 1 的权重」变化 ==\n")
ws <- seq(0, 1, by = 0.001)
est_w  <- ws * e1 + (1 - ws) * e2
se_w   <- sqrt(ws^2 * s1^2 + (1 - ws)^2 * s2^2)
wald_w <- est_w / se_w
imax <- which.max(abs(wald_w))
cat(sprintf("  %-6s %-6s %9s %9s %9s\n", "标记", "权重w", "估计", "SE", "Wald"))
for (nm in c("A", "B", "C", "E")) {
  w <- if (nm == "A") 1 else if (nm == "B") 0 else if (nm == "C") 0.5 else 2/3
  cat(sprintf("  %-6s %-6.3f %9.4f %9.4f %9.4f\n", nm, w,
              w*e1 + (1-w)*e2, sqrt(w^2*s1^2 + (1-w)^2*s2^2),
              (w*e1 + (1-w)*e2)/sqrt(w^2*s1^2 + (1-w)^2*s2^2)))
}
cat(sprintf("  |Wald| 最大处：w = %.3f，Wald = %.4f（逆方差权重 w = %.3f，Wald = %.4f）\n",
            ws[imax], wald_w[imax], w1/(w1+w2), est_ma/se_ma))
cat("  => 「最显著」的权重不是逆方差权重：估计值本身随 w 变，\n")
cat("     所以可以靠挑编码把 Wald 统计量做大。这正是图 16.4 的告警。\n\n")

# ------------------------------------------------------------
# 6. 16.2.23 I^2 依赖单项研究的规模
# ------------------------------------------------------------
cat("== 6. 16.2.23 I^2 = 100 (Q - DF) / Q ==\n")
I2calc <- function(y, se) {
  w <- 1/se^2
  ybar <- sum(w*y)/sum(w)
  Q <- sum(w*(y - ybar)^2)
  DF <- length(y) - 1
  c(Q = Q, DF = DF, I2 = max(0, 100*(Q - DF)/Q))
}
cat("  (a) 效应固定为 0.4 / 0.5 / 0.6 / 0.5，只改 SE：\n")
cat("      SE      Q       DF    I^2\n")
for (s in c(0.30, 0.20, 0.10, 0.07, 0.05)) {
  r <- I2calc(c(0.4, 0.5, 0.6, 0.5), rep(s, 4))
  cat(sprintf("      %.2f   %7.3f   %2d   %5.1f%%\n", s, r["Q"], r["DF"], r["I2"]))
}
cat("  => 同样的「效应散布」，SE 越小 Q 越大，I^2 就跳一大截。\n")

cat("\n  (b) 同一真实异质性 tau^2 = 0.1、k = 10 项研究，只改每项研究的 SE：\n")
cat("      E[Q] = (k-1)(1 + tau^2/s^2)  （等权重、正态近似）\n")
k <- 10; tau2 <- 0.1
cat("      SE    理论 E[Q]   模拟 E[Q]   模拟 E[I^2]\n")
set.seed(20211016)
for (s in c(0.5, 0.25, 0.1)) {
  EQ <- (k - 1) * (1 + tau2 / s^2)
  sims <- replicate(4000, {
    y <- rnorm(k, 0, sqrt(tau2 + s^2))   # 真实效应 + 抽样误差
    I2calc(y, rep(s, k))[c("Q", "I2")]
  })
  cat(sprintf("      %.2f   %8.3f   %8.3f    %7.1f%%\n", s, EQ, mean(sims["Q", ]), mean(sims["I2", ])))
}
cat("  （模拟值略低于 100(E[Q]-DF)/E[Q]：I^2 在 0 处截断，且 (Q-DF)/Q 是非线性的。）\n")
cat("  => 真实异质性一模一样，I^2 从约 25% 升到约 88%，只因为研究变大。\n")
cat("     I^2 是「手上这批研究」的描述，不是治疗的属性。\n\n")

# ------------------------------------------------------------
# 7. 16.2.13 DerSimonian-Laird 矩估计
# ------------------------------------------------------------
cat("== 7. 16.2.13 DerSimonian-Laird：tau^2 = max(0, (Q-DF)/C) ==\n")
dl <- function(y, se) {
  w <- 1/se^2
  ybar <- sum(w*y)/sum(w)
  Q <- sum(w*(y-ybar)^2)
  DF <- length(y) - 1
  C <- sum(w) - sum(w^2)/sum(w)
  t2 <- max(0, (Q - DF)/C)
  wr <- 1/(se^2 + t2)
  c(Q = Q, DF = DF, C = C, tau2 = t2,
    fixed = sum(w*y)/sum(w), random = sum(wr*y)/sum(wr),
    se_fixed = sqrt(1/sum(w)), se_random = sqrt(1/sum(wr)))
}
ex1 <- list(y = c(0.30, 0.28, 0.33, 0.29), se = c(0.10, 0.12, 0.09, 0.11))
ex2 <- list(y = c(0.55, 0.20, 0.40, 0.10), se = c(0.10, 0.12, 0.09, 0.11))
for (nm in c("例 1（齐同）", "例 2（异质）")) {
  ex <- if (nm == "例 1（齐同）") ex1 else ex2
  r <- dl(ex$y, ex$se)
  cat(sprintf("  %s：Q = %.3f，DF = %d，C = %.2f，tau^2 = %.4f\n", nm, r["Q"], r["DF"], r["C"], r["tau2"]))
  cat(sprintf("    固定效应 %.4f (SE %.4f)；随机效应 %.4f (SE %.4f)\n",
              r["fixed"], r["se_fixed"], r["random"], r["se_random"]))
}
cat("  例 1 的 Q < DF，tau^2 被截断在 0，两法相同。\n")
cat("  例 2 的随机效应 SE 更大——异质性被计入不确定性。\n")
cat("  但随机效应估计的是「平均未来试验」，不是「未来患者」：见 16.2.13。\n\n")

# ------------------------------------------------------------
# 8. 16.2.20 两试验规则
# ------------------------------------------------------------
cat("== 8. 16.2.20 两试验规则 ==\n")
cat(sprintf("  单项试验单侧 2.5%%（1/40）-> 两项都显著 = %.6f = 1/%d\n",
            0.025^2, round(1/0.025^2)))
cat(sprintf("  每项 80%% 效能 -> 两项都显著的概率 = %.4f\n", 0.80^2))
cat(sprintf("  要两项都显著的概率达 80%%，每项需 %.4f 效能\n", sqrt(0.80)))
z_one <- qnorm(0.975) + qnorm(sqrt(0.80))
z_std <- qnorm(0.975) + qnorm(0.80)
cat(sprintf("    z 和：%.4f -> %.4f，样本量比 = %.4f（多 %.1f%%）\n",
            z_std, z_one, (z_one/z_std)^2, 100*((z_one/z_std)^2 - 1)))

cat("\n  情形 A 与情形 B：两项研究、SE 相同、合并 P 相同\n")
zA <- c(1.96, 1.96); zB <- c(3.50, 0.42)
cat(sprintf("    A：z = (%.2f, %.2f)，各自 P = %.4f, %.4f\n", zA[1], zA[2],
            2*pnorm(-zA[1]), 2*pnorm(-zA[2])))
cat(sprintf("    B：z = (%.2f, %.2f)，各自 P = %.4f, %.4f\n", zB[1], zB[2],
            2*pnorm(-zB[1]), 2*pnorm(-zB[2])))
cat(sprintf("    合并 z = %.4f / sqrt(2) = %.4f，P = %.6f\n",
            sum(zA), sum(zA)/sqrt(2), 2*pnorm(-sum(zA)/sqrt(2))))
cat(sprintf("    （B 的 z 和也是 %.2f，合并结果完全相同）\n", sum(zB)))
cat("  => 若荟萃分析真的「用尽全部信息」，A 与 B 就无从区分；\n")
cat("     两试验规则若要有多余价值，只能靠「重复」本身，而非合并后的显著性。\n\n")

# ------------------------------------------------------------
# 9. 16.2.18 基线风险与回归到均值
# ------------------------------------------------------------
cat("== 9. 16.2.18 基线风险：把「效应 ~ 对照率」画出来会发生什么 ==\n")
cat("  模型：真实风险差恒为 Delta = 0.05；对照真实风险 p_i 在试验间可有变异。\n")
cat("  观测：c_i ~ Bin(n, p_i)/n，t_i ~ Bin(n, p_i - Delta)/n。\n")
cat("  理论斜率（RD 对观测对照率回归）= -[p(1-p)/n] / [sigma_p^2 + p(1-p)/n]\n")
p0 <- 0.20; Delta <- 0.05; narm <- 100
cat(sprintf("  p = %.2f，n = %d/组，真实斜率应为 0（效应恒定）\n", p0, narm))
cat("    sigma_p   理论斜率\n")
for (sp in c(0, 0.02, 0.05, 0.10)) {
  v_noise <- p0*(1-p0)/narm
  cat(sprintf("    %.2f      %7.4f\n", sp, -v_noise/(sp^2 + v_noise)))
}
cat("  模拟（30 项试验，sigma_p = 0.05，重复 2000 次）：\n")
set.seed(20211016)
simslope <- replicate(2000, {
  pi_true <- rnorm(30, p0, 0.05)
  pi_true <- pmin(pmax(pi_true, 0.10), 0.60)
  cc <- rbinom(30, narm, pi_true)/narm
  tt <- rbinom(30, narm, pmax(pi_true - Delta, 0.01))/narm
  coef(lm((tt - cc) ~ cc))[2]
})
cat(sprintf("    平均斜率 = %.4f（理论 %.4f）\n", mean(simslope),
            -(p0*(1-p0)/narm)/(0.05^2 + p0*(1-p0)/narm)))
cat("  => 真实效应恒定时，图上的斜率仍然为负：\n")
cat("     对照率高的试验，其「高」有一部分只是噪声，而 RD = t - c 把这个噪声\n")
cat("     原样减掉了。按观测对照率给试验分类，必然造出「重症更有效」的假象。\n")
cat("     正确做法：用治疗前测得的基线风险，或用个体数据。\n\n")

# ------------------------------------------------------------
# 10. 16.2.17 质量指数：beta^2 + gamma^2
# ------------------------------------------------------------
cat("== 10. 16.2.17 质量指数：信息翻倍后该不该继续给低质量研究权重 ==\n")
cat("  高质量方差 vH、无偏；低质量方差 vL、偏倚 beta。权重 w 给低质量。\n")
cat("  MSE(w) = w^2 beta^2 + w^2 vL + (1-w)^2 vH，最优 w* = vH/(vH + beta^2 + vL)\n")
vH <- 0.04; vL <- 0.16; beta <- 0.2
wopt <- function(vH, vL, beta) vH/(vH + beta^2 + vL)
mse <- function(w, vH, vL, beta) w^2*beta^2 + w^2*vL + (1-w)^2*vH
w1o <- wopt(vH, vL, beta)
cat(sprintf("  原始：w* = %.4f，MSE = %.5f（beta^2 = %.4f，方差 = %.4f）\n",
            w1o, mse(w1o, vH, vL, beta), (w1o*beta)^2, mse(w1o, vH, vL, beta) - (w1o*beta)^2))
cat(sprintf("  信息翻倍、沿用旧权重：MSE = %.5f（偏倚不变，方差减半）\n",
            (w1o*beta)^2 + (mse(w1o, vH, vL, beta) - (w1o*beta)^2)/2))
w2o <- wopt(vH/2, vL/2, beta)
cat(sprintf("  信息翻倍、重新优化：w* = %.4f，MSE = %.5f\n", w2o, mse(w2o, vH/2, vL/2, beta)))
cat("  => 信息越多，越该把低质量研究晾在一边；权重不是常数。\n\n")

# ------------------------------------------------------------
# 11. 16.2.16 方差比 10:1
# ------------------------------------------------------------
cat("== 11. 16.2.16 「仅凭偶然就能看到 10 比 1 的方差差异」==\n")
cat("  两个中心内方差估计之比服从 F 分布。单个中心自由度 df：\n")
cat("    df    P(F > 10)    P(F > 10 或 F < 0.1)\n")
for (df in c(4, 6, 10, 20, 40)) {
  pu <- pf(10, df, df, lower.tail = FALSE)
  cat(sprintf("    %2d    %.6f      %.6f\n", df, pu, 2*pu))
}
cat("  单个中心对并不容易。但一项试验有许多中心，看的是 max/min：\n")
set.seed(20211016)
for (df in c(6, 10)) {
  for (kc in c(5, 10, 20)) {
    hit <- replicate(2000, {
      v <- rchisq(kc, df)/df
      max(v)/min(v) > 10
    })
    cat(sprintf("    %2d 个中心、每个 df = %2d：P(max/min > 10) = %.3f\n", kc, df, mean(hit)))
  }
}
cat("  => 「10 比 1」在单个中心对上罕见，在多中心试验里却是家常便饭。\n")
cat("     所以按观测方差给中心（或试验）加权，等于在给噪声加权。\n\n")

# ------------------------------------------------------------
# 12. 16.2.21 网络荟萃分析的两两对比数
# ------------------------------------------------------------
cat("== 12. 16.2.21 网络荟萃分析 ==\n")
cat("  k 种治疗 -> lambda = k(k-1)/2 个两两对比，各自可有一个随机效应方差\n")
for (k in c(2, 3, 4, 10)) cat(sprintf("    k = %2d -> lambda = %d\n", k, k*(k-1)/2))
cat("  Senn et al. (2013) 的糖尿病网络：10 种治疗、26 项研究、53 个治疗组、6646 例\n")
cat(sprintf("    平均每组 %.1f 例；53/26 = %.2f 组/研究（有一项三组试验）\n", 6646/53, 53/26))
cat("    常规网络分析把这 45 个可能方差压成 1 个 —— 它只能被理解为失拟度量。\n\n")

# ------------------------------------------------------------
# 13. 16.A.2 用观测方差加权：估计的方差偏低
# ------------------------------------------------------------
cat("== 13. 16.A.2 用观测方差加权会低估合并估计的方差 ==\n")
cat("  设定：k 项试验，真实组内方差全为 sigma^2 = 1，每组 n = 50。\n")
cat("  真实的治疗估计方差 v = 2 sigma^2 / n = 0.04（各项相同）。\n")
cat("  两种加权：(a) 等权 1/k；(b) 按观测方差逆加权。\n")
cat("  对每种加权，同时看「真实方差」（用已知 v 算）与「估计方差」（用观测 v_i 算）。\n")
set.seed(20211016)
k <- 8; n <- 50; sigma <- 1
v_true <- 2*sigma^2/n
cat(sprintf("  k = %d，n = %d/组，v = %.4f\n\n", k, n, v_true))
cat("  真实方差 = sum(w_i^2) v（v 已知、各项相同）；报告方差 = 1 / sum(1/vhat_i)\n")
cat("  加权方式        真实方差      报告方差（均值）   报告/真实\n")
sim <- replicate(4000, {
  # 观测方差 vhat_i ~ v_true * chi^2(df)/df，df = 2(n-1)
  df <- 2*(n-1)
  vobs <- v_true * rchisq(k, df)/df
  w_iv <- (1/vobs)/sum(1/vobs)
  c(
    true_eq = sum(rep(1/k, k)^2)*v_true,
    rep_eq  = mean(vobs)/k,
    true_iv = sum(w_iv^2)*v_true,
    rep_iv  = 1/sum(1/vobs)
  )
})
cat(sprintf("  等权             %.5f      %.5f        %.3f\n",
            mean(sim["true_eq",]), mean(sim["rep_eq",]), mean(sim["rep_eq",])/mean(sim["true_eq",])))
cat(sprintf("  逆方差（观测）   %.5f      %.5f        %.3f\n",
            mean(sim["true_iv",]), mean(sim["rep_iv",]), mean(sim["rep_iv",])/mean(sim["true_iv",])))
cat("  => 逆方差加权的真实方差高于等权（权重是随机的，达不到最优固定权重的效率），\n")
cat("     但它「报告」的方差反而低于等权：报告方差 / 真实方差 只有约 0.97。\n")
cat("     压低的直接后果是显著性检验过于宽松。这正是 16.A.2 的论证。\n")
cat("     注意：这里 df = 98 已经很大，偏差仍可见；df 小时偏差更大。\n\n")

# ------------------------------------------------------------
# 14. 16.A.3 基线风险：相关即使效应恒定也为负
# ------------------------------------------------------------
cat("== 14. 16.A.3 公式 (16.A.6)：真实风险恒定时 corr = -1/sqrt(2) ==\n")
cat("  设对照组与试验组方差相同 sigma^2、彼此独立，真实风险在各试验间恒定。\n")
cat("  cov(tau_hat, Rc) = -sigma^2，var(Rc) = sigma^2，var(tau_hat) = 2 sigma^2\n")
cat(sprintf("  corr = -sigma^2 / (sigma * sqrt(2) sigma) = %.4f\n", -1/sqrt(2)))
set.seed(20211016)
cors <- replicate(2000, {
  rc <- rnorm(30, 0.20, 0.02)
  re <- rnorm(30, 0.15, 0.02)
  cor(re - rc, rc)
})
cat(sprintf("  模拟（30 项试验、每组真实风险恒定、效应恒为 -0.05）：平均相关 = %.4f\n",
            mean(cors)))
cat("  => 观测到的「效应随基线风险变」的相关，完全可以只是回归到均值的产物。\n\n")

# ------------------------------------------------------------
# 15. 案例：罗非昔布式网络的三种算法
# ------------------------------------------------------------
cat("== 15. 案例：一个「罗非昔布式」网络的三种算法（教学构造数据）==\n")
cat("  三种治疗：R（罗非昔布）、N（萘普生）、P（安慰剂）。\n")
cat("  5 项试验：3 项 R vs N，2 项 R vs P。\n")
cat("  结局：心肌梗死。效应 = log OR（R 相对对照，正 = 危害）。\n\n")

trials <- data.frame(
  id   = c("T1","T2","T3","T4","T5"),
  comp = c("R vs N","R vs N","R vs N","R vs P","R vs P"),
  logOR = c(0.42, 0.30, 0.55, 0.20, 0.48),
  se    = c(0.28, 0.45, 0.22, 0.62, 0.38)
)
print(trials, row.names = FALSE)

cat("\n  【算法一】把 N 与 P 都当作「对照」合并（这就是 Juni 等人的做法）\n")
w <- 1/trials$se^2
est_all <- sum(w*trials$logOR)/sum(w)
se_all  <- sqrt(1/sum(w))
cat(sprintf("    合并 log OR = %.4f，SE = %.4f，z = %.3f，双侧 P = %.4f\n",
            est_all, se_all, est_all/se_all, 2*pnorm(-abs(est_all/se_all))))
cat(sprintf("    95%% CI（OR 尺度）：[%.3f, %.3f]\n", exp(est_all-1.96*se_all), exp(est_all+1.96*se_all)))

cat("\n  【算法二】只用 R vs P 的直接证据\n")
d <- trials[trials$comp == "R vs P", ]
wd <- 1/d$se^2
est_d <- sum(wd*d$logOR)/sum(wd); se_d <- sqrt(1/sum(wd))
cat(sprintf("    合并 log OR = %.4f，SE = %.4f，z = %.3f，双侧 P = %.4f\n",
            est_d, se_d, est_d/se_d, 2*pnorm(-abs(est_d/se_d))))
cat(sprintf("    95%% CI（OR 尺度）：[%.3f, %.3f]\n", exp(est_d-1.96*se_d), exp(est_d+1.96*se_d)))

cat("\n  【算法三】只用 R vs N 的直接证据\n")
n <- trials[trials$comp == "R vs N", ]
wn <- 1/n$se^2
est_n <- sum(wn*n$logOR)/sum(wn); se_n <- sqrt(1/sum(wn))
cat(sprintf("    合并 log OR = %.4f，SE = %.4f，z = %.3f，双侧 P = %.4f\n",
            est_n, se_n, est_n/se_n, 2*pnorm(-abs(est_n/se_n))))

cat("\n  【关键】算法一为什么不能替代算法二？\n")
cat("    算法一的对照是一个混合物：约 ")
cat(sprintf("%.0f%%", 100*sum(wn)/sum(w)), " 的权重来自 N，")
cat(sprintf("%.0f%%", 100*sum(wd)/sum(w)), " 来自 P。\n")
cat("    「R 差于这个混合物」并不等于「R 差于 P」。\n")
cat("    要断言后者，需要辅助假设「N 与 P 相同」，而这一点算法一无法证明。\n")

cat("\n  用辅助假设把 N 拉回 P：设 log OR(N vs P) = 0 且「当成已知」\n")
cat("    则在 R vs N 的试验中，R vs P 的间接估计 = R vs N 的估计 + 0\n")
cat("    间接合并 = 直接用 R vs N 的结果：")
cat(sprintf("log OR = %.4f，SE = %.4f\n", est_n, se_n))
cat("    把直接（R vs P）与间接（经 N）按逆方差合并：\n")
w_ind <- 1/(se_n^2 + 0^2)
w_all <- c(wd, w_ind)
est_all2 <- (sum(wd*d$logOR) + w_ind*est_n)/sum(w_all)
se_all2 <- sqrt(1/sum(w_all))
cat(sprintf("      log OR = %.4f，SE = %.4f，z = %.3f，P = %.4f\n",
            est_all2, se_all2, est_all2/se_all2, 2*pnorm(-abs(est_all2/se_all2))))
cat("    => 与算法一逐位相同。这不是巧合：算法一在代数上就等于\n")
cat("       「网络分析 + 把 N 与 P 相同当成已知事实」。\n")
cat("       也就是说，Juni 等人做的确实是一个网络分析，只是把关键的辅助假设\n")
cat("       藏在了「把 N 和 P 合并成对照」这个操作里。\n")

cat("\n  如果承认 N 与 P 未必相同（设 log OR(N vs P) = 0，SE = 0.25）：\n")
se_np <- 0.25
w_ind2 <- 1/(se_n^2 + se_np^2)
w_all2 <- c(wd, w_ind2)
est_all3 <- (sum(wd*d$logOR) + w_ind2*est_n)/sum(w_all2)
se_all3 <- sqrt(1/sum(w_all2))
cat(sprintf("      间接 log OR = %.4f，SE = sqrt(%.4f^2 + %.2f^2) = %.4f\n",
            est_n, se_n, se_np, sqrt(se_n^2 + se_np^2)))
cat(sprintf("      合并 log OR = %.4f，SE = %.4f，z = %.3f，P = %.4f\n",
            est_all3, se_all3, est_all3/se_all3, 2*pnorm(-abs(est_all3/se_all3))))
cat(sprintf("      SE 从 %.4f 增到 %.4f（增 %.0f%%），结论从 P = %.4f 变成 P = %.4f。\n",
            se_all2, se_all3, 100*(se_all3/se_all2 - 1),
            2*pnorm(-abs(est_all2/se_all2)), 2*pnorm(-abs(est_all3/se_all3))))
cat("    => 这才是诚实的做法：把辅助假设的不确定性计入方差。\n")

cat("\n  【结论】三种算法给出三个不同的答案；差别全部来自「对照是什么」。\n")
cat("    算法一回答的是「R 是否差于它被比较过的那些药的混合」；\n")
cat("    算法二回答的是「R 是否差于安慰剂」；\n")
cat("    算法三回答的是「R 是否差于 N」。三个问题不同，不能互相替代。\n\n")

# ------------------------------------------------------------
# 16. 汇总
# ------------------------------------------------------------
cat("== 16. 汇总：本章复算与书上数字的对照 ==\n")
cat(sprintf("  %-40s %-14s %-14s\n", "量", "书上", "本脚本"))
cat(sprintf("  %-40s %-14s %-14s\n", "效应量 1 的观测优势概率", "0.7602", sprintf("%.4f", pnorm(1/sqrt(2)))))
cat(sprintf("  %-40s %-14s %-14s\n", "两试验规则（每项 1/40）", "1/1600", sprintf("%.0f", 1/0.025^2)))
cat(sprintf("  %-40s %-14s %-14s\n", "编码 A 估计 (SE)", "-1.428 (0.528)", sprintf("%.3f (%.3f)", e1, s1)))
cat(sprintf("  %-40s %-14s %-14s\n", "编码 B 估计 (SE)", "-0.245 (0.703)", sprintf("%.3f (%.3f)", e2, s2)))
cat(sprintf("  %-40s %-14s %-14s\n", "编码 C 估计 (SE)", "-0.837 (0.439)", sprintf("%.3f (%.3f)", fits$C$est, fits$C$se)))
cat(sprintf("  %-40s %-14s %-14s\n", "编码 E 估计 (SE)", "-1.034 (0.423)", sprintf("%.3f (%.3f)", fits$E$est, fits$E$se)))
cat(sprintf("  %-40s %-14s %-14s\n", "表 16.2 试验 1 的差", "-1.428", sprintf("%.3f", pr[3]-pr[1])))
cat(sprintf("  %-40s %-14s %-14s\n", "表 16.2 试验 2 的差", "-0.245", sprintf("%.3f", pr[4]-pr[2])))
cat(sprintf("  %-40s %-14s %-14s\n", "逆方差荟萃估计", "（书未印）", sprintf("%.3f (%.3f)", est_ma, se_ma)))
cat(sprintf("  %-40s %-14s %-14s\n", "k=10 的两两对比数", "45", sprintf("%d", 10*9/2)))

cat("\n完成。\n")
