# 第 12 章 教学实现：多组分药物（中医药）
# 这不是原书代码或 SAS 输出；所有模拟均为教学构造。
cat("R version:", R.version.string, "\n\n")

## 1. 一致性指数 p、B(p)、C(p) 与样本量 (12.1)-(12.7)
pfun <- function(muX, muY, VX, VY, delta) {
  s <- sqrt(VX + VY)
  pnorm((-log(1 - delta) - (muX - muY)) / s) -
    pnorm((log(1 - delta) - (muX - muY)) / s)
}
BC <- function(muX, muY, VX, VY, delta, nX, nY) {
  s <- sqrt(VX + VY)
  z1 <- (log(1 - delta) - (muX - muY)) / s
  z2 <- (-log(1 - delta) - (muX - muY)) / s
  ph <- function(z) dnorm(z)
  dp_mu <- (-1 / s) * (ph(z2) - ph(z1))
  dp_V  <- (-1 / (2 * s)) * (z2 * ph(z2) - z1 * ph(z1))
  d2_mu <- (-1 / (VX + VY)) * (z2 * ph(z2) - z1 * ph(z1))
  d2_V  <- 1 / (4 * (VX + VY)^(3 / 2)) *
    ((2 * z2 - z2^3) * ph(z2) - (2 * z1 - z1^3) * ph(z1))
  B <- 0.5 * (d2_mu * VX / nX + d2_mu * VY / nY +
                d2_V * (2 * VX^2 / nX) + d2_V * (2 * VY^2 / nY))
  C <- dp_mu^2 * VX / nX + dp_mu^2 * VY / nY +
    dp_V^2 * (2 * VX^2 / nX) + dp_V^2 * (2 * VY^2 / nY)
  list(p = pfun(muX, muY, VX, VY, delta), B = B, C = C)
}
Sfun <- function(muX, muY, VX, VY, delta, pQCL) {
  s <- sqrt(VX + VY)
  z1 <- (log(1 - delta) - (muX - muY)) / s
  z2 <- (-log(1 - delta) - (muX - muY)) / s
  ph <- function(z) dnorm(z)
  dp_mu <- (-1 / s) * (ph(z2) - ph(z1))
  dp_V  <- (-1 / (2 * s)) * (z2 * ph(z2) - z1 * ph(z1))
  (dp_mu^2 * VX + dp_mu^2 * VY + dp_V^2 * 2 * VX^2 +
     dp_V^2 * 2 * VY^2) / (pQCL^2)
}
cat("== 1. 一致性指数与抽样方案 ==\n")
cat("例：delta=.2, VX=1, VY=.5, muX-muY=1.0, p-QCL=.05\n")
cat("p =", round(pfun(1, 0, 1, .5, .2), 4),
    " S =", round(Sfun(1, 0, 1, .5, .2, .05), 4),
    " n =", round((qnorm(.8) + qnorm(.975))^2 *
                     Sfun(1, 0, 1, .5, .2, .05), 2), "\n")
cat("书表 12.2 抽样：S=3.024, n=23.74（至少 24）\n\n")
cat("表 12.2 节选（D=p-QCL；行 D，列 VY；delta=.2, muX-muY=1, VX=1）\n")
for (pq in c(.02, .05, .08)) {
  cat(" D=", pq, ": ",
      paste(sprintf("%.3f", sapply(c(.2, .5, 1, 2, 5),
                                   function(vy) Sfun(1, 0, 1, vy, .2, pq))),
            collapse = "  "), "\n", sep = "")
}
cat("书表对应行（delta=.2, muX-muY=1）：\n")
cat(" D=.02: 23.594 18.901 14.761 13.163 18.558\n")
cat(" D=.05: 3.775 3.024 2.362 2.106 2.969\n")
cat(" D=.08: 1.475 1.181 0.923 0.823 1.160\n\n")

## 2. 表 12.3 的可达性检查
cat("== 2. 表 12.3 的 p0 是否可达 ==\n")
for (dd in c(.10, .20)) {
  pmax <- pfun(0, 0, 1, .2, dd)
  cat("delta=", dd, " 在 VX=1, VY=.2, muX=muY 时 p 最大 = ",
      round(pmax, 4), "；VY=5 时 = ",
      round(pfun(0, 0, 1, 5, dd), 4), "\n", sep = "")
}
cat("表 12.3 的 p0 为 .75/.85/.90；在 (12.1) 下不可达。\n")
cat("按 (12.8) 计算临界值（p0=.75, delta=.1, VY=.2, n=15）：\n")
bc <- BC(.5, 0, 1, .2, .1, 15, 15)
cat("p0+B+z_alpha*sqrt(C) =",
    round(.75 + bc$B + qnorm(.9) * sqrt(bc$C), 4),
    "；书表为 .7695。\n")
cat("说明：表 12.3 的参数标度或 p0 小数位与正文不一致，不能按字面复算。\n\n")

## 3. 批次方差分量 (12.9)-(12.10)
cat("== 3. 批次模型与方差分量 ==\n")
set.seed(20261117)
sim_batch <- function(m = 10, n = 5, sb2 = 2, s2 = 1, R = 2000) {
  out <- t(replicate(R, {
    A <- rnorm(m, 0, sqrt(sb2))
    X <- matrix(rnorm(m * n, rep(A, each = n), sqrt(s2)), m, n, byrow = TRUE)
    xb <- mean(X); xi <- rowMeans(X)
    SSA <- n * sum((xi - xb)^2)
    SSE <- sum((X - xi)^2)
    SST <- SSA + SSE
    ok <- (SSA / m) >= SSE / (m * (n - 1))
    sbhat <- if (ok) (SSA / m - SSE / (m * (n - 1))) / n else 0
    s2hat <- if (ok) SSE / (m * (n - 1)) else SST / (m * n)
    c(sb2 = sbhat, s2 = s2hat, VX = SST / (m * n))
  }))
  colMeans(out)
}
cat("sigma_b^2=2, sigma^2=1, m=10, n=5：\n")
print(round(sim_batch(), 4))
cat("sigma_b^2=0（无批次变异）时负估计比例：\n")
out0 <- replicate(2000, {
  m <- 10; n <- 5
  X <- matrix(rnorm(m * n, 0, 1), m, n, byrow = TRUE)
  xi <- rowMeans(X); xb <- mean(X)
  SSA <- n * sum((xi - xb)^2); SSE <- sum((X - xi)^2)
  (SSA / m - SSE / (m * (n - 1))) / n
})
cat("P(sigma_b^2 hat < 0) =", round(mean(out0 < 0), 4), "\n")
cat("说明：MLE 用 SSA/m 而不是 SSA/(m-1)，m=10 时负估计概率约 .61；\n")
cat("若改用无偏 ANOVA 的 SSA/(m-1)，在 sigma_b=0 下约为 .5。\n\n")

## 4. 货架期：因子模型与逐组分对照
cat("== 4. 货架期：因子模型与逐组分对照 ==\n")
tvec <- c(0, 3, 6, 9, 12, 18)
HE <- matrix(c(99.6, 97.5, 96.8, 96.2, 94.8, 95.3,
               99.7, 98.3, 97.0, 96.0, 95.1, 94.8,
               100.2, 99.0, 98.2, 97.1, 95.3, 94.6), nrow = 3, byrow = TRUE)
Bx <- matrix(c(99.5, 98.4, 96.3, 95.4, 93.2, 91.0,
               100.5, 98.5, 97.4, 94.9, 94.5, 92.1,
               99.3, 99.0, 97.3, 95.0, 93.1, 91.5), nrow = 3, byrow = TRUE)
Cx <- matrix(c(100.0, 99.5, 98.9, 98.2, 97.9, 97.5,
               99.8, 99.4, 99.0, 98.5, 98.0, 97.9,
               101.2, 99.9, 100.3, 99.5, 98.9, 98.0), nrow = 3, byrow = TRUE)
Y <- rbind(HE, Bx, Cx)
dat <- data.frame(comp = rep(1:3, each = 18), rep = rep(rep(1:3, each = 6), 3),
                  time = rep(tvec, 9), y = as.vector(t(Y)))
X <- cbind(1, dat$time)
Bhat <- matrix(NA, 3, 2); R <- matrix(NA, nrow(dat), 3)
for (k in 1:3) {
  idx <- dat$comp == k
  Bk <- solve(crossprod(X[idx, ]), crossprod(X[idx, ], dat$y[idx]))
  Bhat[k, ] <- Bk
  R[idx, ] <- dat$y[idx] - X[idx, ] %*% Bk
}
S <- cov(R); eig <- eigen(S)
L <- eig$vectors[, 1, drop = FALSE]
if (sum(L) < 0) L <- -L
gamma <- t(Bhat) %*% L %*% solve(crossprod(L))
w <- solve(crossprod(L)) %*% t(L)
M <- cbind(dat$y - 90, dat$y - 90, dat$y - 90)
dat$z <- as.numeric(M %*% t(w))
fit <- lm(z ~ time, data = dat)
cat("Bhat（截距，斜率）：\n"); print(round(Bhat, 3))
cat("L（第一特征向量）：", round(as.numeric(L), 3), "\n")
cat("gamma：", round(as.numeric(gamma), 3), "\n")
cat("因子得分回归：z =", round(coef(fit)[1], 2), "+",
    round(coef(fit)[2], 3), "* t；残差 SD =", round(summary(fit)$sigma, 3), "\n")
n <- nrow(dat); co <- matrix(NA, n, 2)
for (i in 1:n) co[i, ] <- coef(lm(z ~ time, data = dat[-i, ]))
V <- (n - 1) / n * crossprod(sweep(co, 2, colMeans(co)))
tc <- qt(.95, n - 2)
lt <- sapply(19:28, function(tt) {
  x <- c(1, tt)
  sum(coef(fit) * x) - tc * sqrt(as.numeric(t(x) %*% V %*% x))
})
cat("本讲复算 l(t)（19-28 月）：\n")
print(round(lt, 2))
cat("书表 12.6：4.97 4.36 3.75 3.14 2.52 1.90 1.28 0.66 0.03 -0.60\n")
cat("复算零交叉约在", round(approx(lt, 19:28, 0)$y, 2),
    "月；按整数货架期仍报 27 个月。\n")
# 逐组分 95% 下限（单组分，使用同一 t 分位数与回归 SE）
cat("逐组分 95% 下限穿过 90% 的月份：\n")
for (nm in c("HE", "B", "C")) {
  Mk <- switch(nm, HE = HE, B = Bx, C = Cx)
  dk <- data.frame(time = rep(tvec, 3), y = as.vector(t(Mk)))
  fk <- lm(y ~ time, data = dk)
  nk <- nrow(dk); cok <- matrix(NA, nk, 2)
  for (i in 1:nk) cok[i, ] <- coef(lm(y ~ time, data = dk[-i, ]))
  Vk <- (nk - 1) / nk * crossprod(sweep(cok, 2, colMeans(cok)))
  tck <- qt(.95, nk - 2)
  lo <- sapply(19:28, function(tt) {
    x <- c(1, tt)
    sum(coef(fk) * x) - tck * sqrt(as.numeric(t(x) %*% Vk %*% x))
  })
  cross <- if (all(lo > 90)) NA else approx(lo, 19:28, 90)$y
  cat(nm, "：斜率", round(coef(fk)[2], 3),
      "，l(19)=", round(lo[1], 2), "，l(27)=", round(lo[9], 2),
      "，穿过 90 的月份≈", ifelse(is.na(cross), "未穿过", round(cross, 2)), "\n")
}
cat("要点：因子模型的 l(t) 是加权平均余量，不保证每个组分都≥90%。\n\n")

## 5. 疾病指数与疗效判据 (12.29)-(12.32)
cat("== 5. 疾病指数的教学算例 ==\n")
muH <- c(0, 0); muT <- c(.5, .3)
SH <- diag(c(1, 1)); ST <- diag(c(1.2, 1.2))
sig0 <- 1; eps <- .75
lamH <- max(eigen(SH, symmetric = TRUE, only.values = TRUE)$values)
lamT <- max(eigen(ST, symmetric = TRUE, only.values = TRUE)$values)
theta <- (sum((muT - muH)^2) + lamT - lamH) / max(sig0^2, lamH)
gamma <- (sum((muT - muH)^2) + lamT - lamH) -
  eps * max(sig0^2, lamH)
cat("k=2, muT-muH=(.5,.3), SigmaT=1.2 I, SigmaH=I, sigma0^2=1, eps=.75\n")
cat("theta =", round(theta, 4), "；gamma =", round(gamma, 4),
    "；theta<eps 等价于 gamma<0：", theta < eps, gamma < 0, "\n")
cat("边界 theta=eps 时 gamma=0；检验方向应为 H0: gamma>=0 vs H1: gamma<0。\n")
cat("若 lambda1(SigmaT)<lambda1(SigmaH)，theta/gamma 可能为负；书未讨论。\n\n")
cat("== 完 ==\n")
