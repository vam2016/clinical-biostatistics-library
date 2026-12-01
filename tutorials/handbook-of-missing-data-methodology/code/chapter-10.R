# 第 10 章 R 复算：不完全数据的伪似然方法
# 教学实现，不是原书代码。所有模拟与数值均为教学构造，非原书数据。
# 本章使用 base R 与 MASS（已安装）；不依赖 Stata/SAS。
.libPaths(c("/Users/lerist/work/Rlib", .libPaths()))
set.seed(2026)

cat("== 1. 完整数据：成对似然与全似然的比较 ==\n")
# 教学构造：n=5 的多元正态，均值 beta0 + beta1*t，方差 1，可交换相关 rho=0.6。
N1 <- 3000; n1 <- 5; t1 <- 1:n1; rho <- 0.6
Sig1 <- matrix(rho, n1, n1); diag(Sig1) <- 1
beta1 <- c(1, 0.5)
X1 <- cbind(1, t1)
Y1 <- MASS::mvrnorm(N1, as.vector(X1 %*% beta1), Sig1)
Si1 <- solve(Sig1)

# 全似然 GLS（按受试者累加信息）
A_full <- matrix(0, 2, 2); B_full <- matrix(0, 2, 1)
for (i in 1:N1) {
  A_full <- A_full + crossprod(X1, Si1 %*% X1)
  B_full <- B_full + crossprod(X1, Si1 %*% Y1[i, ])
}
b_full <- solve(A_full, B_full)
V_full <- solve(A_full)

# 成对似然 GLS：对全部 n(n-1)/2 个配对求和
A_pair <- matrix(0, 2, 2); B_pair <- matrix(0, 2, 1)
for (j in 1:(n1 - 1)) for (k in (j + 1):n1) {
  Xjk <- X1[c(j, k), , drop = FALSE]
  Wjk <- solve(Sig1[c(j, k), c(j, k)])
  A_pair <- A_pair + crossprod(Xjk, Wjk %*% Xjk)
  B_pair <- B_pair + crossprod(Xjk, Wjk %*% colSums(Y1[, c(j, k)]))
}
b_pair <- solve(N1 * A_pair, B_pair)

# 成对估计的三明治方差：按受试者汇总配对得分
score_i <- function(yi) {
  s <- matrix(0, 2, 1)
  for (j in 1:(n1 - 1)) for (k in (j + 1):n1) {
    Xjk <- X1[c(j, k), , drop = FALSE]
    Wjk <- solve(Sig1[c(j, k), c(j, k)])
    s <- s + crossprod(Xjk, Wjk %*% (yi[c(j, k)] - Xjk %*% b_pair))
  }
  s
}
S_pair <- t(sapply(1:N1, function(i) as.vector(score_i(Y1[i, ]))))
V_sand <- solve(A_pair) %*% (crossprod(S_pair) / N1) %*% solve(A_pair) / N1
V_naive <- solve(N1 * A_pair)   # 假定配对独立时的“模型基”方差

cat(sprintf("全似然：beta0 %.4f (SE %.4f)，beta1 %.4f (SE %.4f)\n",
            b_full[1], sqrt(V_full[1, 1]), b_full[2], sqrt(V_full[2, 2])))
cat(sprintf("成对似然：beta0 %.4f (SE %.4f)，beta1 %.4f (SE %.4f)\n",
            b_pair[1], sqrt(V_sand[1, 1]), b_pair[2], sqrt(V_sand[2, 2])))
cat(sprintf("成对似然的“模型基”SE：beta0 %.4f，beta1 %.4f\n",
            sqrt(V_naive[1, 1]), sqrt(V_naive[2, 2])))
cat(sprintf("成对/全似然的方差比（beta1）：%.3f\n", V_sand[2, 2] / V_full[2, 2]))
cat("说明：两个点估计几乎相同；模型基 SE 偏小，因为同一受试者的配对不独立；\n")
cat("      三明治 SE 与全似然接近，说明成对似然在这里损失很少效率。\n")

cat("\n== 2. 不完全数据：CC、CP、AC、IPW 与 DR ==\n")
# 教学构造：n=4 的多元正态，均值 0.5 + 1.0*t，方差 1，可交换相关 0.6。
# 退出（单调缺失）：logit P(R_j=1 | R_{j-1}=1, Y_{j-1}) = a_j + 0.8 Y_{j-1}，
# 每一步保留约 80%。这是 MAR：退出只依赖已观测的历史。
set.seed(2027)
N2 <- 5000; n2 <- 4; t2 <- 1:n2
Sig2 <- matrix(rho, n2, n2); diag(Sig2) <- 1
beta2 <- c(0.5, 1.0); mu2 <- beta2[1] + beta2[2] * t2
Y2 <- MASS::mvrnorm(N2, mu2, Sig2)
R2 <- matrix(1, N2, n2)
for (j in 2:n2) {
  at <- which(R2[, j - 1] == 1)
  a <- uniroot(function(a) mean(plogis(a + 0.8 * Y2[at, j - 1])) - 0.8,
               c(-10, 10))$root
  R2[, j] <- 0
  R2[at, j] <- rbinom(length(at), 1, plogis(a + 0.8 * Y2[at, j - 1]))
}
cat(sprintf("观测比例：时点1 %.3f；时点2 %.3f；时点3 %.3f；时点4 %.3f\n",
            colMeans(R2)[1], colMeans(R2)[2], colMeans(R2)[3], colMeans(R2)[4]))

# 估计离散风险与乘积权重
lamhat <- matrix(1, N2, n2)
for (j in 2:n2) {
  at <- which(R2[, j - 1] == 1)
  fit <- glm(R2[at, j] ~ Y2[at, j - 1], family = binomial)
  lamhat[at, j] <- fitted(fit)
}
Pihat <- matrix(NA, N2, n2); Pihat[, 1] <- 1
for (j in 2:n2) Pihat[, j] <- Pihat[, j - 1] * lamhat[, j]

# 成对估计：mode 取 CC / CP / AC / IPWCC / IPWCP / IPWAC
# 返回 beta、三明治 SE 与“配对独立”模型基 SE。
pair_fit <- function(mode) {
  A <- matrix(0, 2, 2); B <- matrix(0, 2, 1)
  Ai <- vector("list", N2); Ui <- vector("list", N2)
  for (i in 1:N2) {
    obs <- which(R2[i, ] == 1)
    ai <- matrix(0, 2, 2); bi <- matrix(0, 2, 1)
    if (mode %in% c("CC", "IPWCC") && length(obs) < n2) {
      Ai[[i]] <- ai; Ui[[i]] <- bi; next
    }
    if (mode %in% c("CP", "IPWCP") && length(obs) < 2) {
      Ai[[i]] <- ai; Ui[[i]] <- bi; next
    }
    if (mode == "IPWAC") {
      # 式 (10.12)：对所有配对 j<k，分别累计边际得分与条件得分。
      # 正态情形下边际得分 = x_j (y_j - x_j'β)，条件得分 = x_{k|j}(y_k-c y_j - x_{k|j}'β)/(1-ρ²)。
      for (j in 1:(n2 - 1)) for (k in (j + 1):n2) {
        xj <- c(1, t2[j]); xk <- c(1, t2[k]); cjk <- rho
        if (R2[i, j] == 1) {
          w <- 1 / Pihat[i, j]
          ai <- ai + w * tcrossprod(xj, xj)
          bi <- bi + w * xj * Y2[i, j]
        }
        if (R2[i, k] == 1) {
          w <- 1 / Pihat[i, k]; xc <- xk - cjk * xj; sc <- 1 - rho^2
          ai <- ai + w * tcrossprod(xc, xc) / sc
          bi <- bi + w * xc * (Y2[i, k] - cjk * Y2[i, j]) / sc
        }
      }
    } else {
      if (length(obs) >= 2) {
        for (a in 1:(length(obs) - 1)) for (b in (a + 1):length(obs)) {
          j <- obs[a]; k <- obs[b]
          Xjk <- rbind(c(1, t2[j]), c(1, t2[k]))
          Wjk <- solve(matrix(c(1, rho, rho, 1), 2))
          w <- 1
          if (mode == "IPWCC") w <- 1 / Pihat[i, n2]
          if (mode == "IPWCP") w <- 1 / Pihat[i, k]
          ai <- ai + w * crossprod(Xjk, Wjk %*% Xjk)
          bi <- bi + w * crossprod(Xjk, Wjk %*% Y2[i, c(j, k)])
        }
      }
      if (mode == "AC") {
        # 式 (10.9) 的“遗孀”项：每个观测结局按缺失个数 n_i - d_i + 1 加权
        mult <- n2 - length(obs)
        for (j in obs) {
          xj <- c(1, t2[j])
          ai <- ai + mult * tcrossprod(xj, xj)
          bi <- bi + mult * xj * Y2[i, j]
        }
      }
    }
    Ai[[i]] <- ai; Ui[[i]] <- bi
    A <- A + ai; B <- B + bi
  }
  bhat <- solve(A, B)
  U <- t(sapply(1:N2, function(i) as.vector(Ui[[i]] - Ai[[i]] %*% bhat)))
  bread <- A / N2; meat <- crossprod(U) / N2
  Vsand <- solve(bread) %*% meat %*% solve(bread) / N2
  Vnaive <- solve(A)
  list(beta = as.vector(bhat), se_sand = sqrt(diag(Vsand)),
       se_naive = sqrt(diag(Vnaive)))
}

# 完整数据 oracle：用全部 N 个受试者的 GLS
A_or <- matrix(0, 2, 2); B_or <- matrix(0, 2, 1)
for (i in 1:N2) {
  A_or <- A_or + crossprod(cbind(1, t2), solve(Sig2) %*% cbind(1, t2))
  B_or <- B_or + crossprod(cbind(1, t2), solve(Sig2) %*% Y2[i, ])
}
b_or <- solve(A_or, B_or)

cat("成对似然估计（s = 三明治 SE，n = 模型基 SE，即假设配对相互独立）：\n")
cat(sprintf("%-6s %8s %8s   %8s %8s   %8s %8s\n", "方法", "beta0", "beta1",
            "s(b0)", "n(b0)", "s(b1)", "n(b1)"))
for (m in c("CC", "CP", "AC", "IPWCC", "IPWCP", "IPWAC")) {
  r <- pair_fit(m)
  cat(sprintf("%-6s %8.4f %8.4f   %8.4f %8.4f   %8.4f %8.4f\n",
              m, r$beta[1], r$beta[2],
              r$se_sand[1], r$se_naive[1], r$se_sand[2], r$se_naive[2]))
}
cat(sprintf("%-6s %8.4f %8.4f\n", "Oracle", b_or[1], b_or[2]))
cat("说明：CC 与 CP 的 beta0 在 MAR 下明显有偏（0.80、0.72，真值 0.5）；\n")
cat("      AC 的截距 0.47 接近 oracle 0.483，但斜率 1.034 仍偏离 1，\n")
cat("      说明朴素 AC 只在可交换性等特殊设定下才近似有效，不能一般地依赖。\n")
cat("      三个 IPW 版本把 beta0 拉回 0.48–0.50，斜率也回到 1.006–1.009。\n")
cat("      三明治 SE 约为模型基 SE 的两倍，因为同一受试者的配对不独立。\n")

# 目标 mu4 = E(Y4)：CC、IPW、递归 RI、DR
R4 <- R2[, 4]; Y4 <- Y2[, 4]; pi4 <- Pihat[, 4]
cc4 <- mean(Y4[R4 == 1])
ipw4 <- sum(R4 * Y4 / pi4) / sum(R4 / pi4)

# 递归 RI：m3 在 R4=1 中拟合 Y4 ~ Y1+Y2+Y3；m2 在 R2=1 中拟合 m3 ~ Y1+Y2；
# m1 在全部个体中拟合 m2 ~ Y1。
d3 <- data.frame(y4 = Y2[, 4], y1 = Y2[, 1], y2 = Y2[, 2], y3 = Y2[, 3])
m3fit <- lm(y4 ~ y1 + y2 + y3, data = d3, subset = R2[, 4] == 1)
m3hat <- predict(m3fit, newdata = d3)
d2 <- data.frame(m3 = m3hat, y1 = Y2[, 1], y2 = Y2[, 2])
m2fit <- lm(m3 ~ y1 + y2, data = d2, subset = R2[, 2] == 1)
m2hat <- predict(m2fit, newdata = d2)
d1 <- data.frame(m2 = m2hat, y1 = Y2[, 1])
m1fit <- lm(m2 ~ y1, data = d1)
m1hat <- fitted(m1fit)
ri4 <- mean(m1hat)
dr4 <- mean(R4 * Y4 / pi4 + (1 - R4 / pi4) * m1hat)

cat(sprintf("\nmu4 = E(Y4)：真值 %.4f\n", mu2[4]))
cat(sprintf("CC      %.4f\n", cc4))
cat(sprintf("IPW     %.4f\n", ipw4))
cat(sprintf("RI      %.4f（递归 m1hat 的均值）\n", ri4))
cat(sprintf("DR      %.4f（IPW + 递归预测的增广）\n", dr4))

# 错误缺失模型（只含截距）下的 IPW 与 DR：检查 DR 的有限样本表现
lamw <- matrix(1, N2, n2)
for (j in 2:n2) {
  at <- which(R2[, j - 1] == 1)
  lamw[at, j] <- mean(R2[at, j])
}
Piw <- matrix(NA, N2, n2); Piw[, 1] <- 1
for (j in 2:n2) Piw[, j] <- Piw[, j - 1] * lamw[, j]
piw4 <- Piw[, 4]
ipw_w <- sum(R4 * Y4 / piw4) / sum(R4 / piw4)
dr_w <- mean(R4 * Y4 / piw4 + (1 - R4 / piw4) * m1hat)
cat(sprintf("错误 g（只含截距）：IPW %.4f；DR %.4f\n", ipw_w, dr_w))
cat("说明：只含截距的 g 下，IPW 等价于 CC，偏差约 +0.26；DR 把偏差降到约 +0.08，\n")
cat("      但没有完全消除。DR 的相合性是渐近的，权重与预测模型都估计时会有高阶项。\n")

cat("\n== 3. 二元 Bahadur 模型的成对概率 ==\n")
# 教学构造：nu1=0.3, nu2=0.4, rho=0.2；Bahadur 表示
# P(y1,y2) = nu1^y1(1-nu1)^(1-y1) nu2^y2(1-nu2)^(1-y2) [1 + rho e1 e2]
nu1 <- 0.3; nu2 <- 0.4; rho_b <- 0.2
e <- function(y, nu) (y - nu) / sqrt(nu * (1 - nu))
pb <- function(y1, y2) {
  nu1^y1 * (1 - nu1)^(1 - y1) * nu2^y2 * (1 - nu2)^(1 - y2) *
    (1 + rho_b * e(y1, nu1) * e(y2, nu2))
}
P <- outer(0:1, 0:1, Vectorize(pb))
dimnames(P) <- list(Y1 = 0:1, Y2 = 0:1)
cat("2x2 联合概率：\n"); print(round(P, 4))
cat(sprintf("总和：%.4f\n", sum(P)))
cat(sprintf("P(Y2=1 | Y1=0) = %.4f；P(Y2=1 | Y1=1) = %.4f\n",
            P["0", "1"] / sum(P["0", ]), P["1", "1"] / sum(P["1", ])))
cat("说明：DR 版本 (10.25)-(10.28) 用这些条件概率替换缺失的 y_ij、y_ik；\n")
cat("      两两模型只需低维边际，不需要对 ni 维联合分布建模。\n")
