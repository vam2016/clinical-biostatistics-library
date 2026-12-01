# 第 2 章 R 复算：LOCF 的偏倚、均值填补与 EM
# 教学实现，不是原书代码。所有模拟均为教学构造，非原书数据。
.libPaths(c("/Users/lerist/work/Rlib", .libPaths()))
set.seed(2026)

cat("== 1. 模拟试验：完整记录、LOCF 与混合模型 ==\n")
n <- 1200
times <- seq(0, 3, by = 0.5)
trt <- rep(0:1, each = n / 2)          # 0=安慰剂，1=FP
b <- rnorm(n, 0, 0.5)
Y <- matrix(NA, n, length(times))
for (i in 1:n) {
  Y[i, ] <- 1.3 + 0.03 * times + 0.10 * trt[i] + b[i] + rnorm(length(times), 0, 0.2)
}

# 单调退出：风险依赖刚观测到的 Y；安慰剂组对低 Y 更敏感（教学构造）
D <- rep(length(times), n)
for (i in 1:n) {
  for (j in 1:(length(times) - 1)) {
    slope <- 1.5 + 1.0 * (1 - trt[i])
    p <- plogis(-1.6 - 0.2 * trt[i] - slope * (Y[i, j] - 1.3 - 0.10 * trt[i]))
    if (runif(1) < p) { D[i] <- j; break }
  }
}
Yobs <- Y
for (i in 1:n) if (D[i] < length(times)) Yobs[i, (D[i] + 1):length(times)] <- NA

cat(sprintf("完成试验（D=7）比例：FP %.1f%%，安慰剂 %.1f%%\n",
            100 * mean(D[trt == 1] == 7), 100 * mean(D[trt == 0] == 7)))

full_diff <- mean(Y[trt == 1, 7]) - mean(Y[trt == 0, 7])
cat(sprintf("真实（全数据）3 年时差异: %+.4f L\n", full_diff))

idx <- which(D == 7)
cr <- t.test(Yobs[idx, 7][trt[idx] == 1], Yobs[idx, 7][trt[idx] == 0])
cat(sprintf("完整记录：FP n=%d, mean=%.3f；安慰剂 n=%d, mean=%.3f；差异=%+.4f，95%% CI (%.3f, %.3f)，p=%.3f\n",
            sum(trt[idx] == 1), cr$estimate[1], sum(trt[idx] == 0), cr$estimate[2],
            cr$estimate[1] - cr$estimate[2], cr$conf.int[1], cr$conf.int[2], cr$p.value))

Ylocf <- Yobs
for (i in 1:n) {
  if (D[i] < length(times)) Ylocf[i, (D[i] + 1):length(times)] <- Yobs[i, D[i]]
}
lo <- t.test(Ylocf[trt == 1, 7], Ylocf[trt == 0, 7])
cat(sprintf("LOCF：FP mean=%.3f；安慰剂 mean=%.3f；差异=%+.4f，95%% CI (%.3f, %.3f)，p=%.3f\n",
            lo$estimate[1], lo$estimate[2],
            lo$estimate[1] - lo$estimate[2], lo$conf.int[1], lo$conf.int[2], lo$p.value))

library(nlme)
long <- data.frame(id = rep(1:n, each = length(times)),
                   time = rep(times, n),
                   trt = rep(trt, each = length(times)),
                   y = as.vector(t(Yobs)))
long <- long[!is.na(long$y), ]
m <- lme(y ~ trt * time, random = ~1 | id, data = long)
beta <- fixef(m); V <- vcov(m)
L <- c(0, 1, 0, 3)                     # trt + 3 * trt:time
est <- sum(L * beta); se <- sqrt(as.numeric(t(L) %*% V %*% L))
cat(sprintf("随机效应模型（3 年时治疗效应）：%+.4f，SE=%.4f，95%% CI (%.3f, %.3f)\n",
            est, se, est - 1.96 * se, est + 1.96 * se))
cat(sprintf("各方法相对真值的偏差：完整记录 %+.4f，LOCF %+.4f，混合模型 %+.4f\n",
            (cr$estimate[1] - cr$estimate[2]) - full_diff,
            (lo$estimate[1] - lo$estimate[2]) - full_diff, est - full_diff))

cat("\n== 2. 边际均值填补 vs 条件均值填补 ==\n")
n2 <- 300
x <- rnorm(n2, 1.3, 0.45)
y <- 0.024 + 0.947 * x + rnorm(n2, 0, 0.30)
mis <- runif(n2) < 0.30
yobs <- y; yobs[mis] <- NA

ymar <- yobs; ymar[mis] <- mean(yobs, na.rm = TRUE)
fit <- lm(yobs ~ x)
ycon <- yobs; ycon[mis] <- predict(fit, newdata = data.frame(x = x[mis]))

cat(sprintf("全数据：sd=%.3f, cor(x,y)=%.3f, 斜率=%.3f\n",
            sd(y), cor(x, y), coef(lm(y ~ x))[2]))
cat(sprintf("边际均值填补：sd=%.3f, cor(x,y)=%.3f, 斜率=%.3f\n",
            sd(ymar), cor(x, ymar), coef(lm(ymar ~ x))[2]))
cat(sprintf("条件均值填补：sd=%.3f, cor(x,y)=%.3f, 斜率=%.3f\n",
            sd(ycon), cor(x, ycon), coef(lm(ycon ~ x))[2]))
cat(sprintf("条件均值填补点上残差 sd：%.4f（观测数据约 %.3f；填补点上残差被完全抹平）\n",
            sd(ycon[mis] - predict(fit, newdata = data.frame(x = x[mis]))), summary(fit)$sigma))

cat("\n== 3. EM 算法：二元正态、Y2 缺失 ==\n")
n3 <- 500
z1 <- rnorm(n3)
z2 <- 0.7 * z1 + sqrt(1 - 0.7^2) * rnorm(n3)
Dat <- cbind(1 + z1, 2 + 0.8 * z1 + 0.6 * z2)
mis3 <- runif(n3) < 0.30
Dat[mis3, 2] <- NA

mu <- c(0, 0); S <- diag(2)            # 故意用粗糙初值，观察迭代
em <- function(mu, S, iter) {
  for (k in 1:iter) {
    y1 <- Dat[, 1]
    b <- S[2, 1] / S[1, 1]
    y2hat <- mu[2] + b * (y1 - mu[1])
    cvar <- S[2, 2] - S[2, 1]^2 / S[1, 1]
    filled <- cbind(y1, ifelse(is.na(Dat[, 2]), y2hat, Dat[, 2]))
    mu_new <- colMeans(filled)
    S_new <- matrix(0, 2, 2)
    for (i in 1:n3) {
      d <- filled[i, ] - mu_new
      S_new <- S_new + outer(d, d)
      if (is.na(Dat[i, 2])) S_new[2, 2] <- S_new[2, 2] + cvar
    }
    S_new <- S_new / n3
    mu <- mu_new; S <- S_new
  }
  list(mu = mu, S = S)
}
for (k in c(1, 2, 5, 10, 20, 50)) {
  r <- em(mu, S, k)
  cat(sprintf("迭代 %2d：mu=(%.4f, %.4f), sigma2=(%.4f, %.4f), rho=%.4f\n",
              k, r$mu[1], r$mu[2], r$S[1, 1], r$S[2, 2], r$S[2, 1] / sqrt(r$S[1, 1] * r$S[2, 2])))
}
cat(sprintf("完整数据真值：mu=(%.4f, %.4f), sigma2=(%.4f, %.4f), rho=%.4f\n",
            mean(1 + z1), mean(2 + 0.8 * z1 + 0.6 * z2), var(1 + z1), var(2 + 0.8 * z1 + 0.6 * z2),
            cor(1 + z1, 2 + 0.8 * z1 + 0.6 * z2)))
cat(sprintf("完整病例估计：mu2=%.4f, sigma22=%.4f, rho=%.4f\n",
            mean(Dat[!mis3, 2]), var(Dat[!mis3, 2]), cor(Dat[!mis3, 1], Dat[!mis3, 2])))
