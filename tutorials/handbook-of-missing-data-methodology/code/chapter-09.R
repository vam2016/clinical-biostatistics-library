# 第 9 章 R 复算：双重稳健方法
# 教学实现，不是原书代码。所有模拟与数值均为教学构造，非原书数据。
# 本章使用 base R；不依赖 JM / joineRML / Stata / SAS。
.libPaths(c("/Users/lerist/work/Rlib", .libPaths()))
set.seed(2026)

cat("== 1. 四种模型组合下的 DR、RI 与 IPW ==\n")
# 数据生成（教学构造）：
#   W1, W2 ~ N(0,1)
#   Y = 2.5 + 2 W1 + 3 (W1^2 - 1) + 0.8 W2 + N(0,1)，真实 E[Y] = 2.5
#   logit P(R=1|W) = a + 2 (W1^2 - 1) + 0.5 W2，校准到约 55% 观测
# 分析者的两个工作模型：
#   “正确”模型含 W1^2 - 1； “错误”模型只含 W1, W2（漏掉二次项）
sim4 <- function(N = 4000) {
  W1 <- rnorm(N); W2 <- rnorm(N); W1c <- W1^2 - 1
  Y <- 2.5 + 2 * W1 + 3 * W1c + 0.8 * W2 + rnorm(N)
  a <- uniroot(function(a) mean(plogis(a + 2 * W1c + 0.5 * W2)) - 0.55,
               c(-12, 12))$root
  R <- rbinom(N, 1, plogis(a + 2 * W1c + 0.5 * W2))
  d <- data.frame(Y = Y, R = R, W1 = W1, W2 = W2, W1c = W1c)
  # 强缺失机制下个别拟合概率在数值上接近 0/1，glm 会警告；这里抑制警告，
  # 因为估计量仍可计算，且警告不影响下面的比较。
  p_c <- fitted(suppressWarnings(glm(R ~ W1 + W1c + W2,
                                      family = binomial, data = d)))
  p_w <- fitted(suppressWarnings(glm(R ~ W1 + W2,
                                      family = binomial, data = d)))
  m_c <- predict(lm(Y ~ W1 + W1c + W2, data = d, subset = R == 1), newdata = d)
  m_w <- predict(lm(Y ~ W1 + W2, data = d, subset = R == 1), newdata = d)
  est <- function(p, m) {
    num <- sum(R * Y / p + (R - p) * m / p)
    c(ipw = mean(R * Y / p),
      ipwH = sum(R * Y / p) / sum(R / p),
      ri = mean(m),
      dr = mean(R * Y / p - (R - p) * m / p),
      drH = num / sum(R / p))
  }
  rbind(both_correct = est(p_c, m_c),
        m_ok_g_bad   = est(p_w, m_c),
        g_ok_m_bad   = est(p_c, m_w),
        both_bad     = est(p_w, m_w))
}
B1 <- 300
res4 <- array(NA, dim = c(4, 5, B1),
              dimnames = list(c("both_correct", "m_ok_g_bad", "g_ok_m_bad", "both_bad"),
                              c("ipw", "ipwH", "ri", "dr", "drH"), NULL))
for (b in 1:B1) res4[, , b] <- sim4()
cat("目标 E[Y] = 2.5；300 次重复，N = 4000\n")
cat("估计量均值：\n"); print(round(apply(res4, c(1, 2), mean), 3))
cat("均方误差 MSE：\n"); print(round(apply(res4, c(1, 2), function(x) mean((x - 2.5)^2)), 3))
cat("说明：ipw 为未归一化 IPW；ipwH 为 Hájek 比值形式；ri 为 OLS 回归填补；\n")
cat("      dr 为未归一化 AIPW；drH 为分子分母都除以 N 的归一化 AIPW。\n")

cat("\n== 2. Kang-Schafer 风格的 DR RI 有限样本表现 ==\n")
# 四个协变量经非线性变换后才被分析者看到；两个工作模型都线性于 Z，因而都误设。
# 真实的 p 依赖于标准化 Z 的非线性组合，但分析者只能拟合 Z 的线性 logistic 模型。
simKS <- function(N = 2000) {
  X <- matrix(rnorm(N * 4), N, 4)
  Y <- 210 + 27.4 * X[, 1] + 13.7 * X[, 2] + 13.7 * X[, 3] +
    13.7 * X[, 4] + rnorm(N)
  Z1 <- exp(X[, 1] / 2)
  Z2 <- X[, 2] / (1 + exp(X[, 1])) + 10
  Z3 <- (X[, 1] * X[, 3] / 25 + 0.6)^3
  Z4 <- (X[, 2] + X[, 4] + 20)^2
  Zs <- scale(cbind(Z1, Z2, Z3, Z4))
  a <- uniroot(function(a) mean(plogis(a + 1.2 * Zs[, 1] - 0.8 * Zs[, 2] +
                                        0.6 * Zs[, 3] - 0.4 * Zs[, 4])) - 0.55,
               c(-8, 8))$root
  ptrue <- plogis(a + 1.2 * Zs[, 1] - 0.8 * Zs[, 2] +
                    0.6 * Zs[, 3] - 0.4 * Zs[, 4])
  R <- rbinom(N, 1, ptrue)
  d <- data.frame(Y = Y, R = R, Z1 = Z1, Z2 = Z2, Z3 = Z3, Z4 = Z4)
  phat <- fitted(suppressWarnings(glm(R ~ Z1 + Z2 + Z3 + Z4,
                                      family = binomial, data = d)))
  m_ols <- predict(lm(Y ~ Z1 + Z2 + Z3 + Z4, data = d, subset = R == 1),
                   newdata = d)
  ext <- data.frame(Y = Y[R == 1], Z1 = Z1[R == 1], Z2 = Z2[R == 1],
                    Z3 = Z3[R == 1], Z4 = Z4[R == 1], invp = 1 / phat[R == 1])
  m_ext <- predict(lm(Y ~ Z1 + Z2 + Z3 + Z4 + invp, data = ext),
                   newdata = data.frame(Z1 = Z1, Z2 = Z2, Z3 = Z3,
                                        Z4 = Z4, invp = 1 / phat))
  c(cc = mean(Y[R == 1]),
    ipw = mean(R * Y / phat),
    ipwH = sum(R * Y / phat) / sum(R / phat),
    ri = mean(m_ols),
    dr = mean(R * Y / phat - (R - phat) * m_ols / phat),
    drri = mean(m_ext))
}
B2 <- 300
resKS <- replicate(B2, simKS())
cat("目标 E[Y] = 210；300 次重复，N = 2000\n")
cat("估计量均值：\n"); print(round(rowMeans(resKS), 2))
cat("均方误差 MSE：\n")
print(round(apply(resKS, 1, function(x) mean((x - 210)^2)), 2))
cat("单次重复的最大绝对误差：\n")
print(round(apply(resKS, 1, function(x) max(abs(x - 210))), 1))
cat("说明：drri 使用带 1/pihat 协变量的扩展线性模型（Kang-Schafer 的第二个 DR RI 估计量）。\n")
cat("      两个工作模型都误设时，DR RI 的 MSE 可能大于普通 RI。\n")

cat("\n== 3. 样本有界性与参数空间 ==\n")
# 3a. 构造的小例子：无应答者的 W 远离应答者，线性外推给出负数。
W <- c(0:9, -100, -200)
Y <- c(0, 0, 0, 0, 1, 1, 1, 1, 1, 1, NA, NA)
R <- c(rep(1, 10), 0, 0)
mfit <- lm(Y ~ W, data = data.frame(Y, W), subset = R == 1)
m_lin_small <- predict(mfit, newdata = data.frame(W))
cat(sprintf("小例子：RI = %.4f（Y 的观测范围是 [0, 1]）\n", mean(m_lin_small)))
cat("线性模型的预测值：\n"); print(round(m_lin_small, 3))
cat("说明：RI 的均值 = -3.15，落在参数空间 [0,1] 之外；问题来自对 W=-100,-200 的外推。\n")

# 3b. 二值结局的模拟：线性结果模型会给出 <0 或 >1 的预测；
#     logistic 波动（TMLE）与校准的样本有界 IPW 都落在 [0,1] 内。
N3 <- 3000
W3 <- rnorm(N3)
ptrue_y <- plogis(-0.5 + 3 * W3)
Y3 <- rbinom(N3, 1, ptrue_y)
truth3 <- mean(ptrue_y)
a3 <- uniroot(function(a) mean(plogis(a + 1.5 * W3)) - 0.5, c(-15, 15))$root
R3 <- rbinom(N3, 1, plogis(a3 + 1.5 * W3))
phat3 <- fitted(glm(R3 ~ W3, family = binomial))
m3fit <- lm(Y3 ~ W3, data = data.frame(Y3, W3), subset = R3 == 1)
m3lin <- predict(m3fit, newdata = data.frame(W3))
cc3 <- mean(Y3[R3 == 1])
ipwH3 <- sum(R3 * Y3 / phat3) / sum(R3 / phat3)
ri3 <- mean(m3lin)
aipw3 <- mean(R3 * Y3 / phat3 - (R3 - phat3) * m3lin / phat3)

# logistic 波动：以线性预测的截断值为 offset，用权重 R/pihat 拟合单参数模型
m_init3 <- pmin(pmax(m3lin, 0.001), 0.999)
H3 <- 1 / phat3
fit_tmle <- suppressWarnings(glm(Y3 ~ H3 - 1, family = binomial,
                offset = qlogis(m_init3), weights = R3 / phat3))
eps3 <- coef(fit_tmle)
m_star3 <- plogis(qlogis(m_init3) + eps3 * H3)
tmle3 <- mean(m_star3)

# 校准的样本有界 IPW：式 (9.22)-(9.23)
beta_ri3 <- mean(m_init3)
D3 <- m_init3 - beta_ri3
fcal <- function(phi) sum(D3 * (R3 / plogis(qlogis(phat3) + phi * D3) - 1))
phi3 <- uniroot(fcal, c(-50, 50))$root
pi_ext3 <- plogis(qlogis(phat3) + phi3 * D3)
bcal3 <- sum(R3 * Y3 / pi_ext3) / sum(R3 / pi_ext3)

cat(sprintf("\n二值结局模拟：真实 E[Y] = %.4f\n", truth3))
cat(sprintf("CC        %.4f（偏差 %+.4f）\n", cc3, cc3 - truth3))
cat(sprintf("IPW-H     %.4f（偏差 %+.4f）\n", ipwH3, ipwH3 - truth3))
cat(sprintf("RI-lin    %.4f（偏差 %+.4f；预测范围 [%.3f, %.3f]）\n",
            ri3, ri3 - truth3, min(m3lin), max(m3lin)))
cat(sprintf("AIPW-lin  %.4f（偏差 %+.4f）\n", aipw3, aipw3 - truth3))
cat(sprintf("TMLE      %.4f（偏差 %+.4f；m* 范围 [%.4f, %.4f]）\n",
            tmle3, tmle3 - truth3, min(m_star3), max(m_star3)))
cat(sprintf("校准 IPW  %.4f（偏差 %+.4f；phi = %.4f；pi_ext 范围 [%.2e, %.4f]）\n",
            bcal3, bcal3 - truth3, phi3, min(pi_ext3), max(pi_ext3)))
cat(sprintf("校准方程 (9.23) 在根处的值：%.2e\n", fcal(phi3)))

cat("\n== 4. 纵向退出：IPW、递归 RI 与递归 DR ==\n")
# 教学构造：4 个时点 W, X1, X2, X3；Y = X3；离散风险依赖已观测历史。
# 目标 E[Y] = 0。退出机制为 MAR（给定历史，退出与未来无关）。
set.seed(2027)
N4 <- 50000
W4 <- rnorm(N4)
X1 <- 0.5 * W4 + rnorm(N4)
X2 <- 0.5 * W4 + 0.5 * X1 + rnorm(N4)
X3 <- 0.5 * W4 + 0.5 * X2 + rnorm(N4)
Y4 <- X3
a1 <- uniroot(function(a) mean(plogis(a + 0.6 * W4)) - 0.85, c(-8, 8))$root
lam1 <- plogis(a1 + 0.6 * W4); R1 <- rbinom(N4, 1, lam1)
a2 <- uniroot(function(a) mean(plogis(a + 0.7 * X1 - 0.4 * W4)[R1 == 1]) - 0.85,
              c(-8, 8))$root
lam2 <- plogis(a2 + 0.7 * X1 - 0.4 * W4); R2 <- R1 * rbinom(N4, 1, lam2)
a3 <- uniroot(function(a) mean(plogis(a + 0.7 * X2 - 0.3 * W4)[R2 == 1]) - 0.85,
              c(-8, 8))$root
lam3 <- plogis(a3 + 0.7 * X2 - 0.3 * W4); R3l <- R2 * rbinom(N4, 1, lam3)
cat(sprintf("观测比例：时点1 %.3f；时点2 %.3f；时点3 %.3f\n",
            mean(R1), mean(R2), mean(R3l)))

# 正确/错误的离散风险模型
fit_haz <- function(correct = TRUE) {
  if (correct) {
    l1 <- fitted(glm(R1 ~ W4, family = binomial))
    l2 <- rep(NA, N4); l2[R1 == 1] <- fitted(glm(R2 ~ W4 + X1, family = binomial,
                                                 subset = R1 == 1))
    l3 <- rep(NA, N4); l3[R2 == 1] <- fitted(glm(R3l ~ W4 + X1 + X2,
                                                 family = binomial, subset = R2 == 1))
  } else {
    l1 <- fitted(glm(R1 ~ 1, family = binomial))
    l2 <- rep(NA, N4); l2[R1 == 1] <- fitted(glm(R2 ~ X1, family = binomial,
                                                 subset = R1 == 1))
    l3 <- rep(NA, N4); l3[R2 == 1] <- fitted(glm(R3l ~ X1 + X2,
                                                 family = binomial, subset = R2 == 1))
  }
  l2[is.na(l2)] <- 1; l3[is.na(l3)] <- 1
  list(l1 = l1, l2 = l2, l3 = l3)
}

# 递归 RI 与递归 DR；outcome_correct=FALSE 时，各步回归都漏掉 W4
long_est <- function(h, outcome_correct = TRUE) {
  l1 <- h$l1; l2 <- h$l2; l3 <- h$l3
  pi2 <- l1 * l2; pi3 <- l1 * l2 * l3
  cc <- mean(Y4[R3l == 1])
  ipwH <- sum(R3l * Y4 / pi3) / sum(R3l / pi3)

  if (outcome_correct) {
    m3 <- predict(lm(X3 ~ W4 + X1 + X2, data = data.frame(X3, X1, X2, W4),
                     subset = R3l == 1), newdata = data.frame(W4, X1, X2))
    m2 <- predict(lm(m3 ~ W4 + X1, data = data.frame(m3, W4, X1),
                     subset = R2 == 1), newdata = data.frame(W4, X1))
    m1 <- predict(lm(m2 ~ W4, data = data.frame(m2, W4),
                     subset = R1 == 1), newdata = data.frame(W4))
    d3 <- data.frame(X3, X1, X2, W4, w = 1 / pi3)
    m3h <- predict(lm(X3 ~ W4 + X1 + X2, data = d3, subset = R3l == 1,
                      weights = w), newdata = data.frame(W4, X1, X2))
    Y2 <- ifelse(R3l == 1, Y4 / l3 + (1 - 1 / l3) * m3h, m3h)
    d2 <- data.frame(Y2, W4, X1, w = 1 / pi2)
    m2h <- predict(lm(Y2 ~ W4 + X1, data = d2, subset = R2 == 1,
                      weights = w), newdata = data.frame(W4, X1))
    Y1 <- ifelse(R2 == 1, Y2 / l2 + (1 - 1 / l2) * m2h, m2h)
    d1 <- data.frame(Y1, W4, w = 1 / l1)
    m1h <- predict(lm(Y1 ~ W4, data = d1, subset = R1 == 1,
                      weights = w), newdata = data.frame(W4))
  } else {
    m3 <- predict(lm(X3 ~ X1 + X2, data = data.frame(X3, X1, X2),
                     subset = R3l == 1), newdata = data.frame(X1, X2))
    m2 <- predict(lm(m3 ~ X1, data = data.frame(m3, X1),
                     subset = R2 == 1), newdata = data.frame(X1))
    m1 <- predict(lm(m2 ~ 1, data = data.frame(m2), subset = R1 == 1),
                  newdata = data.frame(row.names = 1:N4))
    d3 <- data.frame(X3, X1, X2, w = 1 / pi3)
    m3h <- predict(lm(X3 ~ X1 + X2, data = d3, subset = R3l == 1,
                      weights = w), newdata = data.frame(X1, X2))
    Y2 <- ifelse(R3l == 1, Y4 / l3 + (1 - 1 / l3) * m3h, m3h)
    d2 <- data.frame(Y2, X1, w = 1 / pi2)
    m2h <- predict(lm(Y2 ~ X1, data = d2, subset = R2 == 1,
                      weights = w), newdata = data.frame(X1))
    Y1 <- ifelse(R2 == 1, Y2 / l2 + (1 - 1 / l2) * m2h, m2h)
    d1 <- data.frame(Y1, w = 1 / l1)
    m1h <- predict(lm(Y1 ~ 1, data = d1, subset = R1 == 1, weights = w),
                   newdata = data.frame(row.names = 1:N4))
  }
  Y0 <- ifelse(R1 == 1, Y1 / l1 + (1 - 1 / l1) * m1h, m1h)
  c(cc = cc, ipwH = ipwH, ri = mean(m1), dr = mean(Y0))
}

haz_ok <- fit_haz(TRUE)
haz_bad <- fit_haz(FALSE)
cat("真实 E[Y] = 0\n")
cat("(a) 风险模型正确、结局回归也正确：\n")
print(round(long_est(haz_ok, TRUE), 4))
cat("(b) 风险模型错误（漏掉 W）、结局回归正确：\n")
print(round(long_est(haz_bad, TRUE), 4))
cat("(c) 风险模型正确、结局回归错误（漏掉 W）：\n")
print(round(long_est(haz_ok, FALSE), 4))
cat("说明：(b) 中 IPW 有偏而 RI/DR 接近 0；(c) 中 RI 有偏而 IPW/DR 接近 0。\n")
cat("      这正是纵向数据中的双重稳健性：两个工作模型只要有一个正确即可。\n")
