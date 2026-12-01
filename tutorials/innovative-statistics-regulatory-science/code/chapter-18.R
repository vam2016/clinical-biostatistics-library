# chapter-18.R
# 《Innovative Statistics in Regulatory Science》(Chow, 2020)
# 第 18 章 罕见病药物开发：教学实现
# 说明：原书没有随书 R 代码；本脚本是教学实现，不是原书代码或 SAS 输出。
# 运行环境：R 4.6.0，base R + stats（不使用外部包）。

options(digits = 7)

## ---------------------------------------------------------------------------
## 1. 完全 n-of-1 设计：p 个周期、2^p 条序列
## ---------------------------------------------------------------------------
cat("== 1. 完全 n-of-1 设计的序列数 ==\n")
for (p in 2:4) {
  seqs <- expand.grid(rep(list(c("R", "T")), p), stringsAsFactors = FALSE)
  cat(sprintf("p = %d: %d 条序列（2^p = %d），每条 p 个给药周期\n",
              p, nrow(seqs), 2^p))
}
cat("原书 Table 18.1 的 16 条 4 周期序列（按书中行号）：\n")
tab18.1 <- rbind(
  c("R","R","R","R"), c("R","T","R","R"), c("T","T","R","R"), c("T","R","R","R"),
  c("R","R","T","R"), c("R","T","T","T"), c("T","R","T","R"), c("T","T","T","T"),
  c("R","R","R","T"), c("R","R","T","T"), c("R","T","R","T"), c("R","T","T","R"),
  c("T","R","R","T"), c("T","R","T","T"), c("T","T","R","T"), c("T","T","T","R"))
print(tab18.1)

## ---------------------------------------------------------------------------
## 2. 用矩估计重构 Table 18.4 与 Table 18.5 的系数
## ---------------------------------------------------------------------------
## 模型（原书 18.4.1.1）：
## Y_ijk = mu + G_k + S_ik + P_j + D_d(j,k) + C_d(j-1,k) + e_ijk
## 这里用 16 条序列 x 4 周期的单元均值；S_ik 在序列内被消去。
## 为可识别，取 D_R = 0, C_R = 0（即 D 表示 D_T - D_R，C 表示 C_T - C_R）。
## 周期 1 没有前一周期，令携带效应为 0。
K <- 16; J <- 4
cell <- expand.grid(period = 1:J, seq = 1:K)
cell <- cell[order(cell$seq, cell$period), ]
trt <- as.numeric(tab18.1[cbind(cell$seq, cell$period)] == "T")
carry <- numeric(K * J)
for (i in seq_len(K * J)) {
  if (cell$period[i] > 1) {
    carry[i] <- as.numeric(
      tab18.1[cell$seq[i], cell$period[i] - 1] == "T")
  }
}
X <- cbind(
  mu = 1,
  model.matrix(~ factor(cell$seq))[, -1],
  model.matrix(~ factor(cell$period))[, -1],
  D = trt,
  C = carry)
cat("\n== 2. 设计矩阵与秩 ==\n")
cat("X 的维数：", nrow(X), "x", ncol(X), "；秩：", qr(X)$rank, "\n")

## 矩估计：beta = X (X'X)^- L
mm_beta <- function(X, colname) {
  L <- rep(0, ncol(X))
  L[which(colnames(X) == colname)] <- 1
  as.vector(X %*% qr.solve(crossprod(X), L))
}
bD <- mm_beta(X, "D")
bC <- mm_beta(X, "C")
cat("sum(beta_D^2) =", sum(bD^2), " => Var = sigma_e^2 *", sum(bD^2), "/ n\n")
cat("sum(beta_C^2) =", sum(bC^2), " => Var = sigma_e^2 *", sum(bC^2), "/ n\n")
cat("若按原书方差 sigma_e^2/(11n) 与 4sigma_e^2/(33n)，系数应除以 264：\n")
cat("  D: sum((264*beta_D)^2)/264^2 =", sum((264*bD)^2)/264^2, "\n")
cat("  C: sum((264*beta_C)^2)/264^2 =", sum((264*bC)^2)/264^2, "\n")

## 原书表格的 16 行顺序（经比对，不是 Table 18.1 的行顺序）
perm <- c(1, 9, 5, 10, 2, 11, 12, 6, 4, 13, 7, 14, 3, 15, 16, 8)
tabD <- t(matrix(round(264 * bD), nrow = J, ncol = K))
tabC <- t(matrix(round(264 * bC), nrow = J, ncol = K))
cat("\n按原书 Table 18.4 行顺序重排后的 D 系数：\n")
print(tabD[perm, ])
cat("\n按原书 Table 18.5 行顺序重排后的 C 系数：\n")
print(tabC[perm, ])

## 将原书表格逐格录入，检查是否逐位一致
bookD <- rbind(
  c(3,-1,-1,-1), c(-3,-7,-7,17), c(-5,-9,15,-1), c(-11,-15,9,17),
  c(-5,15,-1,-9), c(-11,9,-7,9), c(-13,7,15,-9), c(-19,1,9,9),
  c(19,-1,-9,-9), c(13,-7,-15,9), c(11,-9,7,-9), c(5,-15,1,9),
  c(11,15,-9,-17), c(5,9,-15,1), c(3,7,7,-17), c(-3,1,1,1))
bookC <- rbind(
  c(12,-4,-4,-4), c(10,-6,-6,2), c(2,-14,-6,18), c(0,-16,-8,24),
  c(2,-6,18,-14), c(0,-8,16,-8), c(-8,-16,16,8), c(-10,-18,14,14),
  c(10,18,-14,-14), c(8,16,-16,-8), c(0,8,-16,8), c(-2,6,-18,14),
  c(0,16,8,-24), c(-2,14,6,-18), c(-10,6,6,-2), c(-12,4,4,4))
cat("\nTable 18.4 最大绝对差：", max(abs(tabD[perm, ] - bookD)), "\n")
cat("Table 18.5 最大绝对差：", max(abs(tabC[perm, ] - bookC)), "\n")
cat("Table 18.4/18.5 的 16 行顺序对应 Table 18.1 的行号：\n")
cat(perm, "\n")

## 不含一阶携带效应时的 D 估计
X0 <- X[, colnames(X) != "C"]
bD0 <- mm_beta(X0, "D")
cat("\n不含携带效应：sum(beta_D0^2) =", sum(bD0^2),
    " => Var = sigma_e^2/(12n)\n")

## ---------------------------------------------------------------------------
## 3. 两阶段设计的停止边界：复算 Table 18.6-18.8
## ---------------------------------------------------------------------------
cat("\n== 3. 两阶段停止边界 ==\n")
a2_eff <- function(alpha, a1) {
  if (alpha <= a1) return(NA_real_)
  sqrt(2 * (alpha - a1)) + a1
}
fmt4 <- function(x) ifelse(is.na(x), "—", sprintf("%.4f", x))

## (18.15)：alpha = a1 + a2(b1-a1) - (b1^2-a1^2)/2  (b1 < a2)
## 或 alpha = a1 + (a2-a1)^2/2                    (b1 >= a2)
a2_eff_fut <- function(alpha, a1, b1) {
  cand <- (alpha - a1 + (b1^2 - a1^2)/2) / (b1 - a1)
  if (cand > b1) cand else sqrt(2 * (alpha - a1)) + a1
}

## (18.17)：alpha = a2*b1 - b1^2/2  (b1 < a2)；或 alpha = a2^2/2 (b1 >= a2)
a2_fut <- function(alpha, b1) {
  cand <- (alpha + b1^2/2) / b1
  if (cand > b1) cand else sqrt(2 * alpha)
}

a1grid <- c(0.005, 0.010, 0.015, 0.020, 0.025, 0.030)
cat("Table 18.6 复算（行：单侧 alpha；列：alpha1）：\n")
cat("alpha = 0.025:", fmt4(sapply(a1grid, function(x) a2_eff(0.025, x))), "\n")
cat("alpha = 0.05 :", fmt4(sapply(a1grid, function(x) a2_eff(0.05, x))), "\n")

cat("Table 18.7 复算（b1 = 0.15, alpha = 0.025）：\n")
cat(sprintf("%.4f", sapply(a1grid[1:5],
    function(x) a2_eff_fut(0.025, x, 0.15))), "\n")
cat("Table 18.7 复算（b1 = 0.20, alpha = 0.05）：\n")
cat(sprintf("%.4f", sapply(a1grid[1:5],
    function(x) a2_eff_fut(0.05, x, 0.20))), "\n")

cat("Table 18.8 复算（futility only）：\n")
for (alpha in c(0.025, 0.05)) {
  vals <- sapply(c(0.1, 0.2, 0.3, 0.4),
                 function(b1) a2_fut(alpha, b1))
  cat(sprintf("alpha = %.3f, b1 = 0.1/0.2/0.3/0.4: ",
              alpha), sprintf("%.4f", vals), "\n")
}
cat("注：b1 = 0.3 在 alpha = 0.025 时，第一分支的候选值 0.2333 小于 b1，\n")
cat("    须切换到第二分支 sqrt(2*alpha) = 0.2236；表中数值与此一致。\n")

## ---------------------------------------------------------------------------
## 4. 校正 p 值：三个数值例子
## ---------------------------------------------------------------------------
cat("\n== 4. 两阶段设计的校正 p 值 ==\n")
## (i) 仅提前因有效性停止：alpha=.05, alpha1=.01 => alpha2=.2928
alpha <- 0.05; a1 <- 0.01
a2 <- a2_eff(alpha, a1)
cat(sprintf("仅有效性停止：alpha1 = %.2f, alpha2 = %.4f\n", a1, a2))
for (tt in c(0.04, 0.08, 0.25, 0.30)) {
  padj <- if (tt <= a1) tt else a1 + 0.5 * (tt - a1)^2
  cat(sprintf("  T = %.2f -> 校正 p = %.5f%s\n", tt, padj,
      if (tt > a2) "（因无效性停止）" else ""))
}

## (ii) 有效性与无效性均停止：alpha=.025, alpha1=.01, b1=.15
a1 <- 0.01; b1 <- 0.15
a2 <- a2_eff_fut(0.025, a1, b1)
cat(sprintf("有效性+无效性：alpha1 = %.2f, b1 = %.2f, alpha2 = %.4f\n",
            a1, b1, a2))
tt <- 0.15
padj <- a1 + tt * (b1 - a1) - 0.5 * (b1^2 - a1^2)
cat(sprintf("  T = %.2f -> 校正 p = %.4f（< 0.025）\n", tt, padj))

## (iii) 仅无效性停止：alpha=.05, b1=.20 => alpha2=.35
b1 <- 0.20
a2 <- a2_fut(0.05, b1)
cat(sprintf("仅无效性：b1 = %.2f, alpha2 = %.4f\n", b1, a2))
tt <- 0.30
padj <- tt * b1 - 0.5 * b1^2
cat(sprintf("  T = %.2f -> 校正 p = %.4f（< 0.05）\n", tt, padj))

## ---------------------------------------------------------------------------
## 5. 完全 n-of-1 设计的样本量（±20% 规则）
## ---------------------------------------------------------------------------
cat("\n== 5. 完全 n-of-1 设计的样本量 ==\n")
## n 为每条序列的受试者数；b = 1/11（含携带效应调整），
## 精确式 n >= b [t(alpha,df) + t(beta/2,df)]^2 (CV/nabla)^2，
## df 按原书写 16n-5；总受试者数 = 16n。
n_of_1 <- function(CV, nabla, alpha = 0.05, power = 0.80, b = 1/11) {
  n <- 1
  for (k in 1:200) {
    df <- 16 * n - 5
    val <- b * (qt(1 - alpha, df) + qt(1 - (1 - power)/2, df))^2 *
      (CV / nabla)^2
    nnew <- ceiling(val)
    if (nnew == n) break
    n <- nnew
  }
  c(n_per_sequence = n, df = 16 * n - 5, total_subjects = 16 * n)
}
for (cv in c(0.20, 0.25, 0.30, 0.40)) {
  ans <- n_of_1(cv, 0.20)
  cat(sprintf("CV = %.2f, nabla = 0.20: n = %d/序列, df = %d, 总 N = %d\n",
              cv, ans[1], ans[2], ans[3]))
}
cat("正态近似（不迭代 df）：\n")
for (cv in c(0.20, 0.25, 0.30, 0.40)) {
  n <- (1/11) * (qnorm(0.95) + qnorm(0.90))^2 * (cv / 0.20)^2
  cat(sprintf("  CV = %.2f: n >= %.3f => 总 N = %d\n", cv, n, 16 * ceiling(n)))
}

## 比值假设：delta in (0.8, 1.25)，对数尺度
n_ratio <- function(CV, delta, alpha = 0.05, power = 0.80, b = 1/11) {
  n <- 1
  for (k in 1:200) {
    df <- 16 * n - 5
    val <- b * (qt(1 - alpha, df) + qt(1 - (1 - power)/2, df))^2 *
      (CV / log(1.25 / delta))^2
    nnew <- ceiling(val)
    if (nnew == n) break
    n <- nnew
  }
  c(n_per_sequence = n, total_subjects = 16 * n)
}
cat("比值终点（CV = 0.30）：\n")
for (delta in c(0.90, 0.95, 1.00, 1.10)) {
  ans <- n_ratio(0.30, delta)
  cat(sprintf("  delta = %.2f: n = %d/序列, 总 N = %d\n",
              delta, ans[1], ans[2]))
}

## ---------------------------------------------------------------------------
## 6. PCI 与相对效率（教学构造数据）
## ---------------------------------------------------------------------------
cat("\n== 6. PCI 与相对效率（教学构造）==\n")
n1 <- 12; n2 <- 18; N <- 40
s1 <- 5; s2 <- 4.5; sN <- 4.2
z <- qnorm(0.975)
w1 <- 2 * z * s1 * sqrt(2 / n1)
w2 <- 2 * z * s2 * sqrt(2 / (n1 + n2))
wN <- 2 * z * sN * sqrt(2 / N)
cat(sprintf("CI 宽度：n1 = %d: %.3f；n1+n2 = %d: %.3f；N = %d: %.3f\n",
            n1, w1, n1 + n2, w2, N, wN))
cat(sprintf("宽度比：w1/w2 = %.3f；w1/wN = %.3f\n", w1/w2, w1/wN))
cat(sprintf("方差比（标准相对效率）：(s1/s2)^2 = %.3f；(s1/sN)^2 = %.3f\n",
            (s1/s2)^2, (s1/sN)^2))
cat("注：原书定义 R_ij = sigma_i/sigma_j；按方差比应取平方或倒数。\n")

## ---------------------------------------------------------------------------
## 7. 再现概率与概率监测（教学构造）
## ---------------------------------------------------------------------------
cat("\n== 7. 再现概率（教学构造）==\n")
## 观测到的标准化效应 d/sd = 0.6；未来试验每组 N/2 例，双侧 .05。
for (Nfuture in c(20, 40, 80)) {
  rp <- pnorm(0.6 * sqrt(Nfuture / 2) - qnorm(0.975))
  cat(sprintf("未来总 N = %d（每组 %d）：再现概率 = %.4f\n",
              Nfuture, Nfuture/2, rp))
}

cat("\n== 8. 概率监测：单次安全性边界（教学构造）==\n")
## 可接受的不良事件率 p0 = 0.10；单次监测，控制 P(X >= k | p0) <= 0.05。
p0 <- 0.10
for (n in c(20, 30, 40, 50, 60)) {
  k <- qbinom(0.95, n, p0) + 1
  prob <- pbinom(k - 1, n, p0, lower.tail = FALSE)
  cat(sprintf("n = %d: 边界 k = %d, P(X >= k | p0 = .10) = %.4f\n",
              n, k, prob))
}
cat("注：原书 (18.23) 只给出原则，没有给出边界与序贯监测的具体算法；\n")
cat("    这里是单次监测的教学演示，不是原书例子。\n")

cat("\n== 运行结束 ==\n")

## ---------------------------------------------------------------------------
## 9. 案例 18.1：教学构造的完全 n-of-1 数据
## ---------------------------------------------------------------------------
cat("\n== 9. 案例 18.1（教学构造，非原书数据）==\n")
set.seed(20261117)
n_case <- 3
mu0 <- 10; DT <- 1.5; CT <- 0.4
Pj <- c(0, 0.5, 0.8, 1.0)
Gk <- rnorm(K, 0, 1)
rows <- list()
for (k in 1:K) {
  for (i in 1:n_case) {
    Sik <- rnorm(1, 0, 1.2)
    for (j in 1:J) {
      d <- tab18.1[k, j]
      prev <- if (j > 1) tab18.1[k, j - 1] else "R"
      y <- mu0 + Gk[k] + Sik + Pj[j] +
        (if (d == "T") DT else 0) +
        (if (j > 1 && prev == "T") CT else 0) +
        rnorm(1, 0, 1.5)
      rows[[length(rows) + 1]] <- data.frame(
        seq = k, subject = (k - 1) * n_case + i, period = j,
        trt = d, carry = if (j > 1 && prev == "T") 1 else 0, y = y)
    }
  }
}
dat <- do.call(rbind, rows)
cellmean <- aggregate(y ~ seq + period, data = dat, FUN = mean)
Ybar <- matrix(NA_real_, nrow = K, ncol = J)
for (r in seq_len(nrow(cellmean))) {
  Ybar[cellmean$seq[r], cellmean$period[r]] <- cellmean$y[r]
}
cat("16 条序列的单元均值（行=序列，列=周期）：\n")
print(round(Ybar, 3))

## 表中整数系数 beta 对应估计量 (1/264) * sum(beta * 单元均值)；
## 若用个体层面求和，则写成 (1/(264*n)) * sum(beta * 个体值)。
Dhat <- sum(264 * bD * as.vector(t(Ybar))) / 264
Chat <- sum(264 * bC * as.vector(t(Ybar))) / 264
cat(sprintf("D_tilde = %.4f；C_tilde = %.4f\n", Dhat, Chat))

fit <- lm(y ~ factor(subject) + factor(period) + trt + carry, data = dat)
s2 <- summary(fit)$sigma^2
df_case <- df.residual(fit)
seD <- sqrt(s2 / (11 * n_case))
seC <- sqrt(4 * s2 / (33 * n_case))
theta <- 0.20 * mu0
cat(sprintf("sigma_e^2 = %.4f；df = %d；se(D) = %.4f；se(C) = %.4f\n",
            s2, df_case, seD, seC))
cat(sprintf("90%% CI for D: [%.4f, %.4f]；95%% CI: [%.4f, %.4f]\n",
            Dhat - qt(0.95, df_case) * seD, Dhat + qt(0.95, df_case) * seD,
            Dhat - qt(0.975, df_case) * seD, Dhat + qt(0.975, df_case) * seD))
p_low <- pt((Dhat + theta) / seD, df_case, lower.tail = FALSE)
p_high <- pt((Dhat - theta) / seD, df_case, lower.tail = TRUE)
cat(sprintf("TOST p (lower, upper) = (%.5f, %.5f)；max = %.5f\n",
            p_low, p_high, max(p_low, p_high)))
cat(sprintf("theta = 20%% x mu_R = %.2f；90%% CI 是否完全落在 ±theta 内：%s\n",
            theta, ifelse(max(abs(c(Dhat - qt(0.95, df_case) * seD,
                                    Dhat + qt(0.95, df_case) * seD))) < theta,
                          "是", "否")))
