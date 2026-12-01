# 第 13 章 R 复算：完全条件设定（FCS）
# 教学实现，不是原书代码。所有模拟与数值均为教学构造，非原书数据。
# 本章使用 R 4.6.0 + mice 3.19.0；不依赖 Stata/SAS。
.libPaths(c("/Users/lerist/work/Rlib", .libPaths()))
set.seed(13)
suppressMessages(library(mice))

cat("== 1. 缺失模式的流量度量：式 (13.1)-(13.4) ==\n")
# 教学构造：N=200，6 个变量的缺失示性矩阵 R（1=观测，0=缺失）。
# 用 4 种缺失模式构造非单调缺失；模式与变量名都是教学设定。
vars <- c("age", "income", "educ", "bmi", "health", "smoke")
patterns <- rbind(
  c(1, 1, 1, 1, 1, 1),   # 全部观测
  c(1, 0, 1, 1, 1, 1),   # 收入缺失
  c(1, 0, 0, 1, 1, 0),   # 收入、教育、吸烟缺失
  c(0, 1, 1, 0, 1, 1)    # 年龄、BMI 缺失
)
counts <- c(80, 50, 40, 30)
R <- do.call(rbind, lapply(1:4, function(k) matrix(patterns[k, ], counts[k], 6, byrow = TRUE)))
colnames(R) <- vars
N <- nrow(R)
cat(sprintf("样本量 %d；各变量缺失比例：\n", N))
print(round(1 - colMeans(R), 3))

# 式 (13.1)：I_jk = sum_i (1-r_ij) r_ik / sum_i (1-r_ij)
Ijk <- matrix(NA, 6, 6, dimnames = list(vars, vars))
Ojk <- matrix(NA, 6, 6, dimnames = list(vars, vars))
for (j in 1:6) for (k in 1:6) {
  if (j == k) next
  Ijk[j, k] <- sum((1 - R[, j]) * R[, k]) / sum(1 - R[, j])
  Ojk[j, k] <- sum(R[, j] * (1 - R[, k])) / sum(R[, j])
}
# 式 (13.3)/(13.4)：对 k 求和（用显式循环，避免矩阵方向出错）
Ij <- numeric(6); Oj <- numeric(6)
for (j in 1:6) {
  num_I <- 0; num_O <- 0
  for (k in 1:6) if (j != k) {
    num_I <- num_I + sum((1 - R[, j]) * R[, k])
    num_O <- num_O + sum(R[, j] * (1 - R[, k]))
  }
  Ij[j] <- num_I / sum(R)
  Oj[j] <- num_O / sum(1 - R)
}

cat("\n流量系数（高者更有利于填补/被填补）：\n")
cat(sprintf("%-8s %8s %8s %8s\n", "变量", "缺失%", "流入 I_j", "流出 O_j"))
for (j in 1:6) {
  cat(sprintf("%-8s %8.3f %8.3f %8.3f\n",
              vars[j], 1 - mean(R[, j]), Ij[j], Oj[j]))
}

# 手算校验：对 age（j=1）与 income（k=2），
# 缺失 age 的 30 人中，income 观测的有 30 人 -> I_12 = 1；
# 观测 age 的 170 人中，income 缺失的有 90 人 -> O_12 = 90/170。
cat(sprintf("\n手算校验：I(age,income)=%.3f（应为 1）；O(age,income)=%.3f（应为 %.3f）\n",
            Ijk["age", "income"], Ojk["age", "income"], 90 / 170))

cat("\n== 2. MICE 的迭代轨迹与 FCS vs 全正态 ==\n")
# 教学构造：N=500，X1、X2 连续，X3 二元，Y 连续。
N2 <- 500
X1 <- rnorm(N2)
X2 <- 0.6 * X1 + rnorm(N2)
X3 <- rbinom(N2, 1, plogis(-0.3 + 0.8 * X1))
Y  <- 1 + 0.5 * X1 + 0.3 * X2 + 0.8 * X3 + rnorm(N2)
dat <- data.frame(X1, X2, X3, Y)

# 非单调缺失：X1 依赖 X3，X2 依赖 Y，X3 依赖 X1（MAR）。
dat$X1[rbinom(N2, 1, plogis(0.6 - 0.8 * X3)) == 0] <- NA
dat$X2[rbinom(N2, 1, plogis(0.8 - 0.3 * Y)) == 0] <- NA
dat$X3[rbinom(N2, 1, plogis(0.9 - 0.6 * X1)) == 0] <- NA
cat(sprintf("缺失比例：X1 %.3f；X2 %.3f；X3 %.3f\n",
            mean(is.na(dat$X1)), mean(is.na(dat$X2)), mean(is.na(dat$X3))))

# FCS：X1、X2 用 norm，X3 用 logreg；m=5，maxit=20。
dat_fcs <- dat; dat_fcs$X3 <- factor(dat_fcs$X3)
imp <- mice(dat_fcs, m = 5, maxit = 20,
            method = c(X1 = "norm", X2 = "norm", X3 = "logreg", Y = ""),
            printFlag = FALSE, seed = 1301)
cat("\nchainMean 的维度：", paste(dim(imp$chainMean), collapse = " x "), "\n")
cat("X1 的链均值（5 条链，选取迭代 1,2,3,5,10,20）：\n")
for (t in c(1, 2, 3, 5, 10, 20)) {
  cat(sprintf("  迭代 %2d：%s\n", t,
              paste(sprintf("%7.3f", imp$chainMean[1, t, ]), collapse = " ")))
}
# 链间/链内标准差（以 X1 的最后一次迭代为例）
last <- imp$chainMean[1, 20, ]
cat(sprintf("末次迭代：链均值 %.4f；链间 SD %.4f；链内 SD（各链时序）%.4f\n",
            mean(last), sd(last),
            mean(apply(imp$chainMean[1, , ], 1, sd))))

# 比较 FCS 与“把 X3 当连续变量”的全正态 FCS
imp_fcs <- mice(dat_fcs, m = 20, maxit = 10,
                method = c(X1 = "norm", X2 = "norm", X3 = "logreg", Y = ""),
                printFlag = FALSE, seed = 1302)
imp_norm <- mice(dat, m = 20, maxit = 10,
                 method = c(X1 = "norm", X2 = "norm", X3 = "norm", Y = ""),
                 printFlag = FALSE, seed = 1302)
fit_fcs <- pool(with(imp_fcs, lm(Y ~ X1 + X2 + X3)))
fit_norm <- pool(with(imp_norm, lm(Y ~ X1 + X2 + X3)))
cat("\n分析模型 Y ~ X1 + X2 + X3 的 X3 系数：\n")
cat(sprintf("  FCS(logreg)：%.4f (SE %.4f)\n",
            fit_fcs$pooled$estimate[4], sqrt(fit_fcs$pooled$t[4])))
cat(sprintf("  全正态(norm)：%.4f (SE %.4f)\n",
            fit_norm$pooled$estimate[4], sqrt(fit_norm$pooled$t[4])))
cat(sprintf("  X3 的填补值范围（全正态）：[%.3f, %.3f]；其中 0/1 之外的比例 %.3f\n",
            min(complete(imp_norm, 1)$X3), max(complete(imp_norm, 1)$X3),
            mean(complete(imp_norm, 1)$X3 < 0 | complete(imp_norm, 1)$X3 > 1)))
cat("说明：把二元变量当连续变量填补会产生 0/1 之外的值；本例的系数估计\n")
cat("      恰好接近，但填补值本身已经不合理（负概率、超过 1 的概率），\n")
cat("      在其他设定下也可能带来偏倚。FCS 的 logreg 方法只产生 0/1，\n")
cat("      更符合变量的测量层级（13.5.6、13.6.3 的论点）。\n")

cat("\n== 3. 派生变量：JAV vs 先填补后计算 ==\n")
# 教学构造：身高 height、体重 weight、BMI = weight/(height/100)^2。
# 30% 的 height 与 weight 缺失。比较：
#   (a) JAV：对 height、weight、BMI 各自用年龄/性别为预测变量独立填补；
#   (b) 先填补后计算：只填补 height 与 weight，事后计算 BMI。
N3 <- 400
sex <- rbinom(N3, 1, 0.5)
height <- rnorm(N3, 170 - 10 * sex, 8)
weight <- 0.6 * height - 50 + 8 * sex + rnorm(N3, 0, 6)
bmi <- weight / (height / 100)^2
dat3 <- data.frame(sex, height, weight, bmi)
dat3$height[rbinom(N3, 1, 0.7) == 0] <- NA
dat3$weight[rbinom(N3, 1, 0.7) == 0] <- NA
cat(sprintf("height 缺失 %.3f；weight 缺失 %.3f\n",
            mean(is.na(dat3$height)), mean(is.na(dat3$weight))))

# 简单教学填补：对每个目标变量用 sex 作预测的线性回归 + 残差抽样。
imp_one <- function(y, sex, idx_mis) {
  ok <- !is.na(y)
  fit <- lm(y ~ sex, data = data.frame(y = y, sex = sex), subset = ok)
  s2 <- summary(fit)$sigma^2
  b <- coef(fit)
  pred <- b[1] + b[2] * sex[idx_mis]
  pred + rnorm(length(idx_mis), 0, sqrt(s2))
}
set.seed(1313)
for (k in 1:5) {
  h <- dat3$height; w <- dat3$weight; bmi_jav <- dat3$bmi
  mh <- is.na(h); mw <- is.na(w)
  h[mh] <- imp_one(dat3$height, dat3$sex, mh)
  w[mw] <- imp_one(dat3$weight, dat3$sex, mw)
  # JAV：BMI 也当作“又一个变量”，用性别独立填补
  bmi_jav[is.na(bmi_jav)] <- imp_one(dat3$bmi, dat3$sex, is.na(bmi_jav))
  # 先填补后计算
  bmi_calc <- w / (h / 100)^2
  # 比较：只取 height 或 weight 至少一个缺失的个体
  sel <- which(mh | mw)
  bad <- mean(abs(bmi_jav[sel] - bmi_calc[sel]) / bmi_calc[sel] > 0.1)
  cat(sprintf("第 %d 套：%d 个不一致个体中 JAV 与计算 BMI 相差 >10%% 的比例 %.3f；相关系数 %.3f\n",
              k, length(sel), bad, cor(bmi_jav[sel], bmi_calc[sel])))
}
cat("说明：JAV 把 BMI 当成独立变量，忽略了 BMI = weight/height^2 这条确定性关系，\n")
cat("      会产出彼此不一致的填补值；先填补后计算（或被动填补）则自动保持一致。\n")
