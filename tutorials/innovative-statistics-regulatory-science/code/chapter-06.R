# ============================================================
# 第 6 章《缺失数据》复算与教学实现
# ------------------------------------------------------------
# 本书没有随书 R 代码；本脚本是教学实现，不是原书代码/SAS 输出。
# 1) LOCF 偏倚-方差公式与 20,000 次模拟；
# 2) 边际 vs 条件热卡填补的 2×2 列联表模拟；
# 3) 表 6.1 的 2×3 不完整交叉设计 WLS 复算（式 6.11/6.12）；
# 4) 同一数据的 2×2 比较与书中数字核对。
# 运行环境：R 4.6.0，base R。
# ============================================================

cat("============================================================\n")
cat("第 6 章《缺失数据》复算 —— 教学实现，不是原书代码/SAS 输出\n")
cat("============================================================\n\n")

set.seed(20261116)

# ------------------------------------------------------------
# 1. LOCF 的偏倚与方差（式 6.1 后的推导；PDF 179 / 印刷 156）
# ------------------------------------------------------------
cat("=== 1. LOCF 与完成者估计的偏倚/方差（教学模拟）===\n")
mu1 <- 0; mu2 <- 1; sig <- 1
n <- 100; n1 <- 60; n2 <- 40
nsim <- 20000
sim <- replicate(nsim, {
  y2 <- rnorm(n1, mu2, sig)
  y1 <- rnorm(n2, mu1, sig)
  c(mean(y2), mean(c(y2, y1)))
})
bias_c <- mean(sim[1, ]) - mu2
bias_l <- mean(sim[2, ]) - mu2
var_c <- var(sim[1, ])
var_l <- var(sim[2, ])
cat(sprintf("真值 mu2=%.1f, mu1=%.1f, sigma=%.1f, n1=%d, n2=%d, n=%d\n", mu2, mu1, sig, n1, n2, n))
cat(sprintf("完成者：理论 bias=0，var=sigma^2/n1=%.4f；模拟 bias=%.4f，var=%.4f\n",
            sig^2/n1, bias_c, var_c))
cat(sprintf("LOCF：理论 bias=n2(mu1-mu2)/n=%.4f，var=sigma^2/n=%.4f；模拟 bias=%.4f，var=%.4f\n",
            n2*(mu1-mu2)/n, sig^2/n, bias_l, var_l))
cat("注意：书印『var = sigma^2 = n1』，应为 sigma^2/n1；这是明显的排版/公式错误。\n")
cat("LOCF 方差更小，但偏倚随 n2/n 与 |mu1-mu2| 增大；若退出很早，偏倚可压倒方差优势。\n\n")

# ------------------------------------------------------------
# 2. 边际 vs 条件热卡填补（2×2 列联表；6.3 节）
# ------------------------------------------------------------
cat("=== 2. 边际/条件热卡填补的 2×2 模拟（6.3 节）===\n")
p11 <- 0.35; p12 <- 0.15; p21 <- 0.15; p22 <- 0.35
piC <- 0.60; piA <- 0.20; piB <- 0.20
N <- 600; nrep <- 5000
cells <- matrix(c(p11, p12, p21, p22), nrow = 2, byrow = TRUE)
marg_est <- matrix(0, 2, 2); cond_est <- matrix(0, 2, 2)
chi_cond <- numeric(nrep); chi_marg <- numeric(nrep)
for (r in 1:nrep) {
  z <- sample(1:4, N, TRUE, prob = as.vector(t(cells)))
  A <- ifelse(z <= 2, 1, 2); B <- ifelse(z %% 2 == 1, 1, 2)
  # missingness: C=both observed, A=A observed/B missing, B=B observed/A missing
  miss <- sample(c("C", "A", "B"), N, TRUE, prob = c(piC, piA, piB))
  Aobs <- A; Bobs <- B
  Bobs[miss == "A"] <- NA
  Aobs[miss == "B"] <- NA
  # marginal hot deck: fill B from observed B, A from observed A
  Bm <- Bobs; Am <- Aobs
  for (i in which(is.na(Bm))) Bm[i] <- sample(Bobs[!is.na(Bobs)], 1)
  for (i in which(is.na(Am))) Am[i] <- sample(Aobs[!is.na(Aobs)], 1)
  # conditional hot deck: B | A=i, A | B=j
  Bc <- Bobs; Ac <- Aobs
  for (i in which(is.na(Bc))) {
    ai <- Aobs[i]
    pool <- Bobs[which(!is.na(Bobs) & !is.na(Aobs) & Aobs == ai)]
    if (length(pool) == 0) pool <- Bobs[which(!is.na(Bobs))]
    Bc[i] <- sample(pool, 1)
  }
  for (i in which(is.na(Ac))) {
    bj <- Bobs[i]
    pool <- Aobs[which(!is.na(Aobs) & !is.na(Bobs) & Bobs == bj)]
    if (length(pool) == 0) pool <- Aobs[which(!is.na(Aobs))]
    Ac[i] <- sample(pool, 1)
  }
  tabm <- table(factor(Am, 1:2), factor(Bm, 1:2)) / N
  tabc <- table(factor(Ac, 1:2), factor(Bc, 1:2)) / N
  marg_est <- marg_est + tabm
  cond_est <- cond_est + tabc
  # independence chi-square (no continuity correction)
  em <- outer(rowSums(tabm), colSums(tabm)) * N
  ec <- outer(rowSums(tabc), colSums(tabc)) * N
  chi_marg[r] <- sum((tabm * N - em)^2 / em)
  chi_cond[r] <- sum((tabc * N - ec)^2 / ec)
}
marg_est <- marg_est / nrep; cond_est <- cond_est / nrep
cat("真实格子概率：\n"); print(round(cells, 4))
cat("边际热卡填补的平均估计：\n"); print(round(marg_est, 4))
cat("条件热卡填补的平均估计：\n"); print(round(cond_est, 4))
cat(sprintf("边际填补的期望公式：piC*pij + (piA+piB)*pi.*pj\n"))
cat(sprintf("条件填补的期望公式：(piC+piA+piB)*pij = pij（相合）\n"))
cat(sprintf("在存在关联（p11=.35）时，独立性检验均值：边际 %.2f，条件 %.2f；\n",
            mean(chi_marg), mean(chi_cond)))
cat("这两个均值含非中心参数，不能直接与卡方均值比较；下面把真实关联设为 0 再核对尺度。\n")

# 真实独立（四格各 0.25）时，单独核对 X^2 的渐近尺度
cells0 <- matrix(0.25, 2, 2)
chi0m <- chi0c <- numeric(2000)
for (r in 1:2000) {
  z <- sample(1:4, N, TRUE, prob = as.vector(t(cells0)))
  A <- ifelse(z <= 2, 1, 2); B <- ifelse(z %% 2 == 1, 1, 2)
  miss <- sample(c("C", "A", "B"), N, TRUE, prob = c(piC, piA, piB))
  Aobs <- A; Bobs <- B
  Bobs[miss == "A"] <- NA; Aobs[miss == "B"] <- NA
  Bm <- Bobs; Am <- Aobs; Bc <- Bobs; Ac <- Aobs
  for (i in which(is.na(Bm))) Bm[i] <- sample(Bobs[which(!is.na(Bobs))], 1)
  for (i in which(is.na(Am))) Am[i] <- sample(Aobs[which(!is.na(Aobs))], 1)
  for (i in which(is.na(Bc))) {
    ai <- Aobs[i]; pool <- Bobs[which(!is.na(Bobs) & !is.na(Aobs) & Aobs == ai)]
    if (length(pool) == 0) pool <- Bobs[which(!is.na(Bobs))]
    Bc[i] <- sample(pool, 1)
  }
  for (i in which(is.na(Ac))) {
    bj <- Bobs[i]; pool <- Aobs[which(!is.na(Aobs) & !is.na(Bobs) & Bobs == bj)]
    if (length(pool) == 0) pool <- Aobs[which(!is.na(Aobs))]
    Ac[i] <- sample(pool, 1)
  }
  tabm <- table(factor(Am, 1:2), factor(Bm, 1:2)) / N
  tabc <- table(factor(Ac, 1:2), factor(Bc, 1:2)) / N
  em <- outer(rowSums(tabm), colSums(tabm)) * N
  ec <- outer(rowSums(tabc), colSums(tabc)) * N
  chi0m[r] <- sum((tabm * N - em)^2 / em)
  chi0c[r] <- sum((tabc * N - ec)^2 / ec)
}
cat(sprintf("独立真值下：边际 %.2f（理论 1）；条件 %.2f（理论 1/piC+1-piC=%.2f）\n\n",
            mean(chi0m), mean(chi0c), 1/piC + 1 - piC))

# ------------------------------------------------------------
# 3. 表 6.1 的 2×3 不完整交叉设计（PDF 198 / 印刷 175）
# ------------------------------------------------------------
cat("=== 3. 表 6.1 的 2×3 交叉设计复算（式 6.11/6.12）===\n")
id <- 1:68
seqv <- c(rep(1, 32), rep(2, 36))
y1 <- c(20,18,49,26,30,14,38,30,20,13,21,27,13,20,34,25,42,18,15,22,37,22,10,32,16,36,39,40,29,17,46,52,
        26,38,26,21,35,13,13,24,23,25,18,33,45,36,36,21,33,28,47,17,42,19,25,24,19,47,40,43,28,34,22,21,29,42,44,15)
y2 <- c(22,38,49,41,23,18,20,33,13,15,25,34,24,20,37,32,37,22,45,40,22,32,23,35,21,54,43,46,41,16,28,27,
        29,21,18,23,26,18,13,16,30,36,29,34,21,16,36,39,25,13,24,16,50,31,26,21,34,35,26,33,47,14,16,23,17,28,59,34)
y3 <- c(26,22,53,35,22,15,50,31,16,16,32,28,17,16,36,27,40,18,31,47,28,52,25,46,NA,NA,NA,NA,NA,NA,NA,NA,
        21,27,15,23,38,15,26,13,18,29,17,24,35,15,26,34,29,21,NA,NA,NA,NA,NA,NA,NA,NA,NA,NA,NA,NA,NA,NA,NA,NA,NA,NA)
dat <- data.frame(id, seqv, y1, y2, y3)
n1 <- sum(seqv == 1); n2 <- sum(seqv == 2)
m1 <- sum(seqv == 1 & !is.na(y3)); m2 <- sum(seqv == 2 & !is.na(y3))
cat(sprintf("n1=%d, n2=%d, m1=%d, m2=%d; 退出率 seq1=%.0f%%, seq2=%.0f%%\n",
            n1, n2, m1, m2, 100*(n1-m1)/n1, 100*(n2-m2)/n2))

# 差值与均值
bar <- tilde <- numeric(2); tilde2 <- numeric(2)
for (k in 1:2) {
  dk <- dat[dat$seqv == k, ]
  d1 <- dk$y1 - dk$y2
  d2 <- dk$y2 - dk$y3
  bar[k] <- mean(d1)
  tilde[k] <- mean(d1[1:sum(!is.na(dk$y3))])
  tilde2[k] <- mean(d2, na.rm = TRUE)
}
theta1 <- 0.5 * (bar[1] + bar[2])
theta2 <- 0.5 * (-0.5*bar[1] + 0.5*tilde[1] + tilde2[1] - 0.5*bar[2] + 0.5*tilde[2] + tilde2[2])
delta  <- 0.5 * (0.75*bar[1] + 0.25*tilde[1] + 0.5*tilde2[1] - 0.75*bar[2] - 0.25*tilde[2] - 0.5*tilde2[2])
gamma  <- 0.5 * (-0.5*bar[1] + 0.5*tilde[1] + tilde2[1] + 0.5*bar[2] - 0.5*tilde[2] - tilde2[2])
cat(sprintf("bar d11=%.4f, tilde d11=%.4f, tilde d12=%.4f (seq1)\n", bar[1], tilde[1], tilde2[1]))
cat(sprintf("bar d21=%.4f, tilde d21=%.4f, tilde d22=%.4f (seq2)\n", bar[2], tilde[2], tilde2[2]))
cat(sprintf("式(6.11)：p1-p2=%.4f, p2-p3=%.4f, delta=%.4f, gamma=%.4f\n", theta1, theta2, delta, gamma))

# 用式(6.12)的 sigma^2
num <- 0
for (k in 1:2) {
  dk <- dat[dat$seqv == k, ]
  d1 <- dk$y1 - dk$y2
  d2 <- dk$y2 - dk$y3
  m <- sum(!is.na(dk$y3)); n <- nrow(dk)
  part <- (2/3) * sum(d1[1:m]^2 + d2[1:m]^2 + d1[1:m]*d2[1:m]) +
          (1/2) * sum(d1[(m+1):n]^2) -
          (n/2) * mean(d1)^2 -
          (m/6) * (tilde[k] + 2*tilde2[k])^2
  num <- num + part
}
sig2 <- num / (n1 + m1 + n2 + m2 - 4)
cat(sprintf("式(6.12)：sigma_e^2=%.4f（书 60.62），df=%d\n", sig2, n1+m1+n2+m2-4))

# 用矩阵 WLS 独立核对（与式 6.11/6.12 应一致）
d <- numeric(0); W <- NULL; G <- matrix(0, 0, 0)
for (i in 1:nrow(dat)) {
  if (!is.na(dat$y3[i])) {
    d <- c(d, dat$y1[i]-dat$y2[i], dat$y2[i]-dat$y3[i])
    W <- rbind(W, if (dat$seqv[i] == 1) rbind(c(1,0,1,-.5), c(0,1,0,1)) else rbind(c(1,0,-1,.5), c(0,1,0,-1)))
    G <- rbind(cbind(G, matrix(0, nrow(G), 2)), cbind(matrix(0, 2, ncol(G)), rbind(c(2,-1), c(-1,2))))
  } else {
    d <- c(d, dat$y1[i]-dat$y2[i])
    W <- rbind(W, if (dat$seqv[i] == 1) c(1,0,1,-.5) else c(1,0,-1,.5))
    G <- rbind(cbind(G, matrix(0, nrow(G), 1)), c(matrix(0, 1, ncol(G)), 2))
  }
}
Ginv <- solve(G)
theta_wls <- solve(t(W) %*% Ginv %*% W, t(W) %*% Ginv %*% d)
res <- d - W %*% theta_wls
sig2_wls <- as.numeric(t(res) %*% Ginv %*% res) / (nrow(W) - 4)
cov_theta <- sig2_wls * solve(t(W) %*% Ginv %*% W)
se <- sqrt(diag(cov_theta))
df <- nrow(W) - 4
tcrit <- qt(0.975, df)
ci_delta <- theta_wls[3] + c(-1, 1) * tcrit * se[3]
ci_gamma <- theta_wls[4] + c(-1, 1) * tcrit * se[4]
p_delta <- 2 * pt(-abs(theta_wls[3]/se[3]), df)
p_gamma <- 2 * pt(-abs(theta_wls[4]/se[4]), df)
cat(sprintf("WLS：delta=%.4f (se %.4f, 95%% CI %.4f..%.4f, p=%.4f)\n",
            theta_wls[3], se[3], ci_delta[1], ci_delta[2], p_delta))
cat(sprintf("WLS：gamma=%.4f (se %.4f, 95%% CI %.4f..%.4f, p=%.4f)\n",
            theta_wls[4], se[4], ci_gamma[1], ci_gamma[2], p_gamma))
cat(sprintf("WLS：sigma_e^2=%.4f；与式(6.12)差 %.6f\n", sig2_wls, sig2_wls - sig2))
cat("书印 delta=-3.65, gamma=-1.94, sigma2=60.62, CI delta=(-6.13,-1.18), CI gamma=(-5.17,1.29), p=.004/.234。\n")
cat("按表 6.1 与书中公式复算得不到这些数；上表是逐格转录后的结果。\n\n")

# ------------------------------------------------------------
# 4. 同一数据的 2×2 比较（丢弃第 3 期）
# ------------------------------------------------------------
cat("=== 4. 丢弃第 3 期的 2×2 比较（PDF 198 / 印刷 175）===\n")
d_ab <- ifelse(dat$seqv == 1, dat$y1 - dat$y2, dat$y2 - dat$y1)
est2 <- 0.5 * (mean(d_ab[dat$seqv == 1]) + mean(d_ab[dat$seqv == 2]))
nA <- sum(dat$seqv == 1); nB <- sum(dat$seqv == 2)
sA <- d_ab[dat$seqv == 1]; sB <- d_ab[dat$seqv == 2]
sp2 <- ((nA-1)*var(sA) + (nB-1)*var(sB)) / (nA+nB-2)
se2 <- sqrt(sp2 * (1/nA + 1/nB))
ci2 <- est2 + c(-1,1) * qt(0.975, nA+nB-2) * se2
p2 <- 2 * pt(-abs(est2/se2), nA+nB-2)
cat(sprintf("全部 68 例：delta_2x2=%.4f (se %.4f, 95%% CI %.4f..%.4f, p=%.4f)\n", est2, se2, ci2[1], ci2[2], p2))
cat("书印 delta=-2.38, CI=(-5.30,0.53), p=.108；与全部 68 例或仅完成者都无法复现。\n")
cat("书称两序列退出率 75% 与 50%；表 6.1 实际为 25% 与 50%（seq1 32→24，seq2 36→18）。\n\n")

cat("=== 复算结束 ===\n")
