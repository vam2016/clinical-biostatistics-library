# 第 1 章 R 复算：缺失机制、完整病例偏倚、IPW 与条件均值填补
# 教学实现，不是原书代码。所有模拟均为教学构造，非原书数据。
.libPaths(c("/Users/lerist/work/Rlib", .libPaths()))
set.seed(2026)

cat("== 1. 2x2 列联表的精确计算：三种机制下的完整病例均值 ==\n")
# 四格概率 P(Y1=a,Y2=b)，顺序 (1,1),(1,0),(0,1),(0,0)
p  <- c(0.30, 0.20, 0.15, 0.35)
y1 <- c(1, 1, 0, 0)
y2 <- c(1, 0, 1, 0)
stopifnot(abs(sum(p) - 1) < 1e-12)
mu2 <- sum(p * y2)

a_mnar <- uniroot(function(a) sum(p * plogis(a + 0.8 * y1 + 1.2 * y2)) - 0.7,
                  c(-5, 5))$root
pr <- list(
  MCAR = rep(0.7, 4),
  MAR  = ifelse(y1 == 1, 0.9, 0.5),
  MNAR = plogis(a_mnar + 0.8 * y1 + 1.2 * y2)
)
for (nm in names(pr)) {
  r   <- pr[[nm]]
  num <- sum(p * r * y2)
  den <- sum(p * r)
  cat(sprintf("%-5s: E[Y2]=%.4f  E[Y2|R=1]=%.4f  偏倚=%+.4f  观测比例=%.3f\n",
              nm, mu2, num / den, num / den - mu2, den))
}

cat("\n-- 只用 Y1 的响应模型做 IPW：w = 1/P(R=1|Y1)，每个机制用各自的真实权重 --\n")
for (nm in names(pr)) {
  r   <- pr[[nm]]
  pR1 <- tapply(p * r, y1, sum) / tapply(p, y1, sum)
  w   <- 1 / pR1[as.character(y1)]
  ipw <- sum(p * r * w * y2) / sum(p * r * w)
  cat(sprintf("%-5s: P(R=1|Y1=1)=%.3f, P(R=1|Y1=0)=%.3f  IPW 估计=%.4f  偏倚=%+.4f\n",
              nm, pR1["1"], pR1["0"], ipw, ipw - mu2))
}

cat("\n== 2. 单调退出：可用数据、完整病例与 IPW ==\n")
n  <- 20000
b  <- rnorm(n)
dat <- data.frame(
  Y1 = b + rnorm(n),
  Y2 = 0.5 + b + rnorm(n),
  Y3 = 1.0 + b + rnorm(n)
)
# 退出风险：第 1 与第 2 次测量后，均依赖刚观测到的应答（MAR）
ph2 <- plogis(-2.2 + 0.9 * dat$Y1)
dat$D <- ifelse(runif(n) < ph2, 2L, 4L)
ph3 <- plogis(-2.2 + 0.9 * (dat$Y2 - 0.5))
dat$D[dat$D == 4 & runif(n) < ph3] <- 3L
dat$Y3[dat$D < 4] <- NA

cat("D 的分布（2=第 1 次后退出，3=第 2 次后退出，4=完整）：\n")
print(table(dat$D))

# 依次估计退出倾向
m2 <- glm(I(D == 2) ~ Y1, family = binomial, data = dat)
dat$ph2 <- predict(m2, type = "response")
m3 <- glm(I(D == 3) ~ Y1 + Y2, family = binomial, data = dat, subset = D >= 3)
dat$ph3 <- predict(m3, newdata = dat, type = "response")

cat(sprintf("\n真实（全数据）均值: Y2=%.4f, Y3=%.4f\n",
            mean(dat$Y2), mean(dat$Y3, na.rm = TRUE)))
cat(sprintf("第 2 次：可用数据=%.4f，完整病例=%.4f\n",
            mean(dat$Y2[dat$D >= 3]), mean(dat$Y2[dat$D == 4])))
cat(sprintf("第 3 次：可用数据=%.4f\n",
            mean(dat$Y3, na.rm = TRUE)))

w2 <- 1 / (1 - dat$ph2)
w3 <- 1 / ((1 - dat$ph2) * (1 - dat$ph3))
ipw2 <- weighted.mean(dat$Y2[dat$D >= 3], w2[dat$D >= 3])
ipw3 <- weighted.mean(dat$Y3[dat$D == 4], w3[dat$D == 4])
cat(sprintf("IPW：第 2 次=%.4f，第 3 次=%.4f\n", ipw2, ipw3))
q3 <- quantile(w3[dat$D == 4], c(.5, .9, .99))
cat(sprintf("权重分位数（第 3 次）：50%%=%.2f  90%%=%.2f  99%%=%.2f  最大=%.2f\n",
            q3[1], q3[2], q3[3], max(w3[dat$D == 4])))

cat("\n== 3. EM 的条件均值填补 vs 多重填补 ==\n")
n   <- 300
rho <- 0.7
Y1  <- rnorm(n)
Y2  <- rho * Y1 + sqrt(1 - rho^2) * rnorm(n)
mis <- runif(n) < 0.30
Y2obs <- Y2; Y2obs[mis] <- NA

cat(sprintf("全数据：mean=%.4f, sd=%.4f\n", mean(Y2), sd(Y2)))
cat(sprintf("完整病例：mean=%.4f, sd=%.4f, n=%d\n",
            mean(Y2obs, na.rm = TRUE), sd(Y2obs, na.rm = TRUE), sum(!mis)))

# E 步条件均值（参数已知，教学简化）
fit  <- lm(Y2obs ~ Y1)
yhat <- predict(fit, newdata = data.frame(Y1 = Y1[mis]))
filled <- Y2obs; filled[mis] <- yhat
cat(sprintf("条件均值填补后：mean=%.4f, sd=%.4f（sd 被压低）\n",
            mean(filled), sd(filled)))

# 多重填补：条件正态抽取 + Rubin 规则（m=20）
m <- 20
est <- se <- numeric(m)
for (k in 1:m) {
  yk <- Y2obs
  yk[mis] <- yhat + summary(fit)$sigma * rnorm(sum(mis))
  est[k] <- mean(yk)
  se[k]  <- sd(yk) / sqrt(n)
}
Qbar <- mean(est); Ubar <- mean(se^2); B <- var(est)
Tvar <- Ubar + (1 + 1 / m) * B
cat(sprintf("MI（m=20）：估计=%.4f, SE=%.4f, 95%% CI=[%.4f, %.4f]\n",
            Qbar, sqrt(Tvar), Qbar - 1.96 * sqrt(Tvar), Qbar + 1.96 * sqrt(Tvar)))
cat(sprintf("全数据均值=%.4f；完整病例均值=%.4f\n", mean(Y2), mean(Y2obs, na.rm = TRUE)))
