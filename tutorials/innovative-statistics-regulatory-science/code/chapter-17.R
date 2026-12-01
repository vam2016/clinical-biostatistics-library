# 第 17 章 教学实现（不是原书代码，也不是 SAS 输出）
# 原书 17.6 节说明模拟与数据分析由 SAS 9.4 完成；本书不附程序。
# 这里用 base R 复核可由正文公式直接验证的部分，并做明确标注的教学模拟。

cat("R version:", R.version.string, "\n")

## == 1. 表 17.2 的“检验效能”列 ==
cat("\n== 1. 表 17.2 的检验效能列 ==\n")
n_per <- c(49, 63, 79, 100, 133)
pw_t <- power.t.test(n = n_per, delta = 2, sd = 5, sig.level = .05,
                     type = "two.sample", alternative = "two.sided")$power
pw_z <- pnorm(2/(5*sqrt(2/n_per)) - qnorm(.975))
for (i in seq_along(n_per))
  cat(sprintf("每组 n=%3d：t 检验 power=%.4f；正态近似 power=%.4f\n",
              n_per[i], pw_t[i], pw_z[i]))
cat("表 17.2 的 0.5080/0.6122/0.7102/0.8074/0.9035 与正态近似逐位相符；\n")
cat("而 17.6 节又说阳性/非阳性由 t 检验划分，两处口径略有差别。\n")

## == 2. 表 17.1 的算术 ==
cat("\n== 2. 表 17.1：偏倚 = Δ × (muP - muN) ==\n")
tab1 <- expand.grid(Delta = c(10, 20, 30, 40, 50),
                    diff  = c(20, 30, 40))
tab1$bias <- tab1$Delta * tab1$diff / 100
print(tab1, row.names = FALSE)
cat("15 行全部是乘积；Δ 与差值都以百分数计，乘积再除以 100 得百分数。\n")

## == 3. 符号约定与 (17.1)-(17.2) ==
cat("\n== 3. 符号约定：书里的例子 ==\n")
r_true <- .5; r_obs <- .9; muP <- .45; muN <- .2
Delta <- r_obs - r_true
bias  <- (r_obs - r_true) * (muP - muN)
cat(sprintf("r=%.1f, rhat=%.1f, muP=%.2f, muN=%.2f\n", r_true, r_obs, muP, muN))
cat(sprintf("按例子定义 Δ = rhat - r = %.1f；偏倚 = Δ(muP-muN) = %.2f（即 %.0f%%）\n",
            Delta, bias, 100*bias))
cat(sprintf("若照印刷式 E(rhat)+Δ=r，则 r=%.1f，与 r=%.1f 矛盾；应为 E(rhat)-Δ=r。\n",
            r_obs + Delta, r_true))
cat(sprintf("若照 (17.2) 的 (r-Δ) 展开，偏倚 = %.2f，方向与例子相反。\n",
            -(Delta * (muP - muN))))
cat("结论：例子用的是 Δ=rhat-r，而 (17.2) 的展开用的是 Δ=r-rhat；符号约定前后不一致。\n")

## == 4. 敏感度指数 ==
cat("\n== 4. 敏感度指数 Δ ==\n")
mu0 <- 100; eps <- 10; C <- 1.2
Delta_correct <- (1 + eps/mu0) / C
Delta_printed <- 1 + eps/(mu0*C)
cat(sprintf("mu0=%d, eps=%d, C=%.1f\n", mu0, eps, C))
cat(sprintf("正确式 (1+eps/mu0)/C = %.4f；把括号读成 1+eps/(mu0*C) = %.4f\n",
            Delta_correct, Delta_printed))
cat(sprintf("E1/E0 = %.4f；|1-Delta| = %.4f，若 δ=.2 则可称可推广。\n",
            Delta_correct, abs(1-Delta_correct)))

## == 5. (17.4) 的理论距离 ==
cat("\n== 5. (17.4) 的理论距离 ==\n")
sig <- 5; nP <- 100; nN <- 100; z <- qnorm(.975)
dist <- z * (sig/sqrt(nP) + sig/sqrt(nN))
cat(sprintf("sigma=5, nP=nN=100, z_.975=%.3f：距离 = %.3f\n", z, dist))
cat(sprintf("观测差 1.50 < %.3f：按 Step 2 可调整；观测差 2.50 > %.3f：不调整。\n",
            dist, dist))
cat("注意：这是“两区间恰好不重叠”的边界距离，不是 muP-muN 的估计值。\n")

## == 6. 再现概率 p ==
cat("\n== 6. 再现概率 p（把观测值当真实值算效能） ==\n")
for (d in c(1.5, 2.0, 2.5)) {
  p <- power.t.test(n = 100, delta = d, sd = 5, sig.level = .05,
                    type = "two.sample")$power
  cat(sprintf("n=100/组, 观测差=%.1f, sd=5：p=%.4f\n", d, p))
}
cat("p 是“若真实效应等于观测值、再做一次同规模试验”的效能；\n")
cat("把它当作目标人群中阳性研究的比例 r，需要假定所有研究同设计、同效应、同样本量。\n")

## == 7. 倾向评分匹配的玩具例子（教学构造） ==
cat("\n== 7. 倾向评分匹配（教学构造，不是原书数据） ==\n")
set.seed(20261117)
n <- 600
X1 <- rnorm(n); X2 <- rbinom(n, 1, .4)
lin <- -0.5 + 0.8*X1 + 0.6*X2
ps_true <- plogis(lin)
Trt <- rbinom(n, 1, ps_true)
Y <- 1 + 2*Trt + 1.5*X1 + 1.0*X2 + rnorm(n)
naive <- mean(Y[Trt==1]) - mean(Y[Trt==0])
fit <- glm(Trt ~ X1 + X2, family = binomial)
ps <- fitted(fit)
# 贪心 1:1 最近邻，卡钳 .05，不放回
t_idx <- which(Trt==1); c_idx <- which(Trt==0)
used <- rep(FALSE, length(c_idx)); pairs <- list()
for (i in t_idx) {
  d <- abs(ps[i] - ps[c_idx])
  d[used] <- Inf
  j <- which.min(d)
  if (d[j] <= .05) { used[j] <- TRUE; pairs[[length(pairs)+1]] <- c(i, c_idx[j]) }
}
matched <- do.call(rbind, pairs)
matched_diff <- mean(Y[matched[,1]] - Y[matched[,2]])
cat(sprintf("朴素差 = %.3f；匹配差 = %.3f；真 ATE = 2.000；匹配对数 = %d\n",
            naive, matched_diff, nrow(matched)))
cat("匹配只平衡已观测协变量；未观测混杂仍然存在，不能称为随机化。\n")

## == 8. 荟萃分析：固定效应与 DerSimonian-Laird（教学构造） ==
cat("\n== 8. 荟萃分析（教学构造，不是原书数据） ==\n")
yi  <- c(0.20, 0.45, 0.10, 0.60, 0.35)
sei <- c(0.10, 0.12, 0.15, 0.20, 0.18)
wi  <- 1/sei^2
fe  <- sum(wi*yi)/sum(wi)
Q   <- sum(wi*(yi-fe)^2)
df  <- length(yi)-1
tau2 <- max(0, (Q-df)/(sum(wi)-sum(wi^2)/sum(wi)))
wr  <- 1/(sei^2+tau2)
re  <- sum(wr*yi)/sum(wr)
cat(sprintf("固定效应 = %.4f；Q = %.3f (df=%d)；tau^2 = %.4f；随机效应 = %.4f\n",
            fe, Q, df, tau2, re))
cat(sprintf("随机效应 95%% CI = (%.3f, %.3f)\n",
            re-qnorm(.975)/sqrt(sum(wr)), re+qnorm(.975)/sqrt(sum(wr))))

## == 9. 表 17.2-17.4 的内部核对 ==
cat("\n== 9. 表 17.2-17.4 的内部核对 ==\n")
tab172_r80 <- data.frame(power=c(.5080,.6122,.7102,.8074,.9035),
                         bias=c(.3945,.2573,.1543,.0640,-.0256),
                         EP=c(.3872,.2560,.1589,.0758,-.0076),
                         CB=c(.1388,.0359,-.0383,-.0978,-.1542))
tab172_r80$EP_minus_bias <- tab172_r80$EP - tab172_r80$bias
tab172_r80$CB_minus_bias <- tab172_r80$CB - tab172_r80$bias
print(tab172_r80, row.names = FALSE, digits=4)
cat("r=0.80 这一列：EP 调整幅度很小，有时把 bias 推离 0；CB 调整幅度大，常过冲到负值。\n")

tab173 <- data.frame(power=c(.5080,.6122,.7102,.8074,.9035),
                     bias=c(.6384,.5047,.3602,.2751,.1444),
                     EP=c(.5747,.4597,.3228,.2519,.1283),
                     CB=c(.1704,.1184,.0242,.0064,-.0702))
tab173$red_EP <- tab173$bias - tab173$EP
tab173$red_CB <- tab173$bias - tab173$CB
print(tab173, row.names = FALSE, digits=4)
cat(sprintf("EP 的降幅范围：%.4f 到 %.4f，即 1.6%% 到 6.4%%（与正文一致）。\n",
            min(tab173$red_EP), max(tab173$red_EP)))

tab174 <- data.frame(studies=2:10,
                     bias=c(.2660,.2751,.2663,.2500,.2636,.2625,.2283,.2544,.2483),
                     EP=c(.1988,.2310,.2255,.2109,.2290,.2297,.1911,.2228,.2158),
                     CB=c(-.1577,-.0957,-.0850,-.0898,-.0553,-.0503,-.0942,-.0529,-.0594))
tab174$red_EP <- tab174$bias - tab174$EP
print(tab174, row.names = FALSE, digits=4)
cat(sprintf("表 17.4：EP 始终减小偏倚（降幅 %.3f 到 %.3f）；CB 在 9 行全部为负，属过冲。\n",
            min(tab174$red_EP), max(tab174$red_EP)))

cat("\n组合数：表 17.2 的 5×6 + 表 17.3 的 5 + 表 17.4 的 9 = ",
    5*6+5+9, " 个；每个 100 次重复 = ", (5*6+5+9)*100,
    " 次运行，与正文“共 1,000 次模拟运行”不一致。\n", sep="")

## == 10. 教学模拟：混合“显著/不显著”研究 ==
cat("\n== 10. 教学模拟：选择偏倚的量级（不是原书模拟） ==\n")
set.seed(20261118)
sim_bias <- function(nper, r, reps=100000) {
  se <- 5*sqrt(2/nper)
  z  <- rnorm(reps, mean=2/se, sd=1)
  sig <- abs(z) > qnorm(.975)
  muP <- mean(z[sig])*se; muN <- mean(z[!sig])*se
  c(power=mean(sig), muP=muP, muN=muN,
    bias=r*muP + (1-r)*muN - 2)
}
grid <- expand.grid(nper=c(49,100,133), r=c(.70,.80,.90))
grid$power <- grid$muP <- grid$muN <- grid$bias <- NA
for (i in 1:nrow(grid)) {
  s <- sim_bias(grid$nper[i], grid$r[i])
  grid$power[i] <- s["power"]; grid$muP[i] <- s["muP"]
  grid$muN[i] <- s["muN"]; grid$bias[i] <- s["bias"]
}
grid$bias_rel <- grid$bias/2
print(grid, row.names=FALSE, digits=4)
cat("与表 17.2 对照：方向一致（r 越大偏倚越大；效能越高偏倚越小），\n")
cat("但量级偏小；原书没有说明“阳性研究”的抽样/入选机制，无法逐格复刻。\n")

cat("\n== 完 ==\n")
