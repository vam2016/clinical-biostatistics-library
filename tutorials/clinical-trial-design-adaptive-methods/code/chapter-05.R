# 第 5 章 复现脚本：Gehan、Simon、后验/预测监测、双变量边界、AUSC
# 运行环境：R 4.6.0 (2026-04-24)，base R
# 所有模拟与构造数据均为教学用途，不是原书数据。

t_start <- Sys.time()

## 0. 工具函数 -----------------------------------------------------------
# Pr(p1 > p2 + delta)，p1 ~ Beta(a1,b1)，p2 ~ Beta(a2,b2)，独立
pr_gt <- function(a1, b1, a2, b2, delta = 0) {
  integrate(function(p) dbeta(p, a1, b1) * pbeta(p - delta, a2, b2),
            lower = delta, upper = 1,
            rel.tol = 1e-11, subdivisions = 800)$value
}

# Beta-二项 PMF
bb <- function(x, m, a, b) {
  exp(lchoose(m, x) + lbeta(a + x, b + m - x) - lbeta(a, b))
}

## 1. Gehan 与例 5.1 -----------------------------------------------------
cat("== 1. Gehan 两阶段与例 5.1 ==\n")
n1_gehan <- ceiling(log(0.05) / log(1 - 0.2))
cat("p=0.2 时 n1 =", n1_gehan, "；P(0/14|p=.2) =", round(0.8^14, 6), "\n")
y1 <- 5; p1hat <- y1 / 14; se1 <- sqrt(p1hat * (1 - p1hat) / 14)
phat <- p1hat + 1.15 * se1
n_total <- phat * (1 - phat) / 0.1^2
cat(sprintf("p1hat=%.6f  SE=%.6f  phat=%.6f  n=%.6f  n2=%.6f\n",
            p1hat, se1, phat, n_total, n_total - 14))

## 2. Simon 两阶段：枚举最优/极小极大 ------------------------------------
rej_grid <- function(n1, n2, p) {
  y1 <- 0:n1
  p1 <- dbinom(y1, n1, p)
  F2 <- pbinom(0:n2, n2, p)
  out <- matrix(0, n1 + 1, n1 + n2 + 1)
  for (r in 0:(n1 + n2)) {
    idx <- r - y1
    tail2 <- ifelse(idx < 0, 1,
                    ifelse(idx >= n2, 0,
                           1 - F2[pmax(1, pmin(idx + 1, n2 + 1))]))
    g <- p1 * tail2
    cs <- rev(cumsum(rev(g)))
    out[, r + 1] <- c(cs[-1], 0)
  }
  out
}

search_simon <- function(p0, p1, alpha, beta, nmax = 40) {
  bestopt <- NULL; bestmin <- NULL
  for (n1 in 1:nmax) for (n2 in 1:nmax) {
    n <- n1 + n2
    if (n > 60) next
    A0 <- rej_grid(n1, n2, p0); A1 <- rej_grid(n1, n2, p1)
    F1 <- pbinom(0:n1, n1, p0)
    for (i in 1:(n1 + 1)) for (j in 1:(n1 + n2 + 1)) {
      r1 <- i - 1; r <- j - 1
      if (r < r1) next
      a0 <- A0[i, j]; a1 <- A1[i, j]
      if (a0 <= alpha + 1e-12 && a1 >= 1 - beta - 1e-12) {
        enp <- n1 + n2 * (F1[min(r, n1) + 1] - F1[min(r1, n1) + 1])
        cand <- c(n1 = n1, n2 = n2, r1 = r1, r = r, n = n,
                  en = enp, alpha = a0, power = a1)
        if (is.null(bestopt) || enp < bestopt["en"] - 1e-10 ||
            (abs(enp - bestopt["en"]) < 1e-10 && n < bestopt["n"])) {
          bestopt <- cand
        }
        if (is.null(bestmin) || n < bestmin["n"] - 1e-10 ||
            (n == bestmin["n"] && enp < bestmin["en"] - 1e-10)) {
          bestmin <- cand
        }
      }
    }
  }
  list(optimal = bestopt, minimax = bestmin)
}

cat("\n== 2. Simon 两阶段枚举 ==\n")
for (spec in list(c(0.05, 0.1, 0.1, 0.3), c(0.10, 0.1, 0.2, 0.4))) {
  cat("\n参数 (alpha,beta,p0,p1) =", paste(spec, collapse = ", "), "\n")
  res <- search_simon(spec[3], spec[4], spec[1], spec[2], nmax = 40)
  print(round(res$optimal, 4))
  print(round(res$minimax, 4))
}

## 3. 后验停止边界 --------------------------------------------------------
bounds_L <- function(N, aE, bE, aS, bS, thetaL, delta = 0) {
  out <- rep(NA_integer_, N)
  for (n in 1:N) {
    ys <- 0:n
    pr <- vapply(ys, function(y) pr_gt(aE + y, bE + n - y, aS, bS, delta), numeric(1))
    ok <- ys[pr <= thetaL]
    out[n] <- if (length(ok)) max(ok) else -1L
  }
  out
}
bounds_T <- function(N, aT, bT, aS, bS, thetaT, delta = 0) {
  out <- rep(NA_integer_, N)
  for (n in 1:N) {
    ys <- 0:n
    pr <- vapply(ys, function(y) pr_gt(aT + y, bT + n - y, aS, bS, delta), numeric(1))
    ok <- ys[pr >= thetaT]
    out[n] <- if (length(ok)) min(ok) else NA_integer_
  }
  out
}
changes <- function(x) data.frame(n = which(c(TRUE, diff(x) != 0)), value = x[c(TRUE, diff(x) != 0)])

cat("\n== 3. 例 5.3 与例 5.4 的停止边界 ==\n")
cat("\n例 5.3 设计 1（N=40, pS~Beta(15,35), pE~Beta(.6,1.4), thetaL=.05）\n")
print(changes(bounds_L(40, .6, 1.4, 15, 35, .05, 0)))
cat("\n例 5.3 设计 2（N=30, pS~Beta(10,40), pE~Beta(.4,1.6), thetaL=.05）\n")
print(changes(bounds_L(30, .4, 1.6, 10, 40, .05, 0)))
cat("复核 n=30, y=3:", round(pr_gt(.4 + 3, 1.6 + 27, 10, 40), 4),
    "；y=2:", round(pr_gt(.4 + 2, 1.6 + 28, 10, 40), 4), "\n")
cat("\n例 5.4 疗效边界（N=30, etaE~Beta(3,7), pE~Beta(.6,1.4), thetaL=.05）\n")
print(changes(bounds_L(30, .6, 1.4, 3, 7, .05, 0)))
cat("\n例 5.4 毒性边界（N=30, etaT~Beta(2,8), pT~Beta(.4,1.6), thetaT=.95）\n")
Tt <- bounds_T(30, .4, 1.6, 2, 8, .95, 0)
print(data.frame(n = 1:30, T = Tt))

## 4. 表 5.2：两臂预测概率 ------------------------------------------------
pp2 <- function(N, y1, n1, y2, n2, a = .2, b = .8, theta = .95) {
  m1 <- N / 2 - n1; m2 <- N / 2 - n2
  p1 <- bb(0:m1, m1, a + y1, b + n1 - y1)
  p2 <- bb(0:m2, m2, a + y2, b + n2 - y2)
  pf <- 0; pb <- 0
  for (x1 in 0:m1) for (x2 in 0:m2) {
    Y1 <- y1 + x1; Y2 <- y2 + x2; n <- N / 2
    ph <- (Y1 + Y2) / (2 * n)
    se <- sqrt(ph * (1 - ph) * (2 / n))
    Z <- if (se > 0) (Y1 / n - Y2 / n) / se else 0
    if (abs(Z) >= qnorm(.975)) pf <- pf + p1[x1 + 1] * p2[x2 + 1]
    q <- pr_gt(a + Y1, b + n - Y1, a + Y2, b + n - Y2, 0)
    if (q >= theta) pb <- pb + p1[x1 + 1] * p2[x2 + 1]
  }
  c(freq = pf, bayes = pb)
}
cat("\n== 4. 表 5.2 的复算 ==\n")
rows <- list(c(40,5,10,2,10), c(60,5,10,2,10), c(80,5,10,2,10), c(100,5,10,2,10),
             c(100,10,20,4,20), c(100,15,30,6,30), c(100,20,40,8,40),
             c(100,10,20,8,20), c(100,10,20,9,20))
tab <- t(vapply(rows, function(r) pp2(r[1], r[2], r[3], r[4], r[5]), numeric(2)))
tab <- data.frame(N = sapply(rows, `[`, 1),
                  组1 = sapply(rows, function(r) paste0(r[2], "/", r[3])),
                  组2 = sapply(rows, function(r) paste0(r[4], "/", r[5])),
                  freq = round(tab[, "freq"], 4), bayes = round(tab[, "bayes"], 4))
print(tab, row.names = FALSE)

## 5. AUSC ---------------------------------------------------------------
ausc <- function(aT, etaT, aE, etaE, pi, tau, Z = 0, bT = 0, bE = 0) {
  AT <- (1 / aT) * (etaT * exp(bT * Z))^(-1 / aT) *
        pgamma((etaT * exp(bT * Z)) * tau^aT, 1 / aT) * gamma(1 / aT)
  AE <- (1 - pi) * tau +
        pi * (1 / aE) * (etaE * exp(bE * Z))^(-1 / aE) *
        pgamma((etaE * exp(bE * Z)) * tau^aE, 1 / aE) * gamma(1 / aE)
  c(AT = AT, AE = AE, ratio = AT / AE)
}
cat("\n== 5. AUSC ==\n")
base <- ausc(2, .05, 1.5, .1, .7, 10)
print(round(base, 6))
AT_num <- integrate(function(t) exp(-.05 * t^2), 0, 10)$value
AE_num <- integrate(function(t) .3 + .7 * exp(-.1 * t^1.5), 0, 10)$value
cat(sprintf("数值积分：AT=%.6f AE=%.6f ratio=%.6f\n", AT_num, AE_num, AT_num / AE_num))
cat("eta 减半：", round(ausc(2, .025, 1.5, .05, .7, 10)["ratio"], 6),
    "；eta 加倍：", round(ausc(2, .10, 1.5, .20, .7, 10)["ratio"], 6), "\n")

## 6. 案例数字 -----------------------------------------------------------
cat("\n== 6. 案例：35 例单组试验 ==\n")
path <- function(p) dbinom(4, 18, p) * dbinom(3, 17, p)
cat(sprintf("P(4/18 -> 3/17 | p=.1)=%.6f；| p=.3=%.6f\n", path(.1), path(.3)))
cat("P(stop stage1|p=.1)=", round(pbinom(2, 18, .1), 4),
    "；reject|p=.1=", round(sum(dbinom(3:18, 18, .1) * pbinom(6 - (3:18), 17, .1, lower.tail = FALSE)), 4),
    "；reject|p=.3=", round(sum(dbinom(3:18, 18, .3) * pbinom(6 - (3:18), 17, .3, lower.tail = FALSE)), 4), "\n")
for (y in c(6, 7, 8)) cat("Pr(pE>pS |", y, "/40)=", round(pr_gt(.6 + y, 1.4 + 40 - y, 15, 35, 0), 4), "\n")
cat("Pr(pE>pS | 7/35)=", round(pr_gt(.6 + 7, 1.4 + 28, 15, 35, 0), 4), "\n")

## 7. 练习中的小计算 ------------------------------------------------------
cat("\n== 7. 练习小计算 ==\n")
cat("练习 5.1 (5,6,1,3): p=.2 ->", round(sum(dbinom(2:5, 5, .2) * pbinom(3 - (2:5), 6, .2, lower.tail = FALSE)), 4),
    "；p=.4 ->", round(sum(dbinom(2:5, 5, .4) * pbinom(3 - (2:5), 6, .4, lower.tail = FALSE)), 4), "\n")
cat("练习 5.1 (25,25,8,21): p=.2 ->", signif(sum(dbinom(9:25, 25, .2) * pbinom(21 - (9:25), 25, .2, lower.tail = FALSE)), 4),
    "；p=.4 ->", round(sum(dbinom(9:25, 25, .4) * pbinom(21 - (9:25), 25, .4, lower.tail = FALSE)), 4), "\n")
cat("练习 5.3 P(X=2|m=5,Beta(5,9))=", round(bb(2, 5, 5, 9), 6), "\n")
cat("练习 5.8 lambda=.8,.95,.99 ->",
    round(sqrt(c(.8, .95, .99)) / (sqrt(c(.8, .95, .99)) + sqrt(1 - c(.8, .95, .99))), 4), "\n")
a0 <- 18; aT <- 7; aE <- 8
cov <- -aT * aE / (a0^2 * (a0 + 1))
vT <- aT * (a0 - aT) / (a0^2 * (a0 + 1))
vE <- aE * (a0 - aE) / (a0^2 * (a0 + 1))
cat(sprintf("练习 5.9 均值 T=%.4f E=%.4f cov=%.5f corr=%.4f\n",
            aT / a0, aE / a0, cov, cov / sqrt(vT * vE)))

t_end <- Sys.time()
cat(sprintf("\n运行耗时：%.3f 秒\n", as.numeric(difftime(t_end, t_start, units = "secs"))))
cat(sprintf("R 版本：%s\n", R.version.string))
