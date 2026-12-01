# chapter-06.R — 第 6 章 Ⅲ 期试验设计
# 复算原书例 6.2–6.8、表 6.1–6.4、例 6.10 与案例中的成组序贯/条件效能。
# 仅使用 base R；不依赖 mvtnorm、gsDesign 或 pwr。
# 运行：Rscript code/chapter-06.R

t0 <- Sys.time()
cat("R version:", R.version.string, "\n")
cat("Start:", format(t0, "%Y-%m-%d %H:%M:%S"), "\n\n")
z <- qnorm

## ------------------------------------------------------------------
## 1. 连续终点样本量
## ------------------------------------------------------------------
n_cont <- function(theta, sigma, alpha, power, sides = 2, r = 1) {
  za <- if (sides == 2) z(1 - alpha / 2) else z(1 - alpha)
  zb <- z(power)
  n2 <- (1 + 1 / r) * sigma^2 * (za + zb)^2 / theta^2
  c(total = (1 + r) * n2, n1 = r * n2, n2 = n2)
}

cat("== 例 6.2：连续终点 ==\n")
print(round(n_cont(1, 2, 0.05, 0.9), 3))
print(round(n_cont(1, 2, 0.05, 0.9, r = 2), 3))
cat("例 6.3 等效性 n =",
    round(4 * 1 * (z(0.9) + z(1 - 0.15 / 2))^2 / 0.2^2, 3), "\n\n")

## ------------------------------------------------------------------
## 2. 二分类终点样本量
## ------------------------------------------------------------------
n_bin <- function(p1, p2, alpha, power, r = 1,
                  type = c("eq", "sup", "ni", "eqv"),
                  delta = 0, pooled = TRUE) {
  type <- match.arg(type)
  th <- p1 - p2
  pbar <- (r * p1 + p2) / (1 + r)
  za <- switch(type,
               eq = z(1 - alpha / 2), sup = z(1 - alpha),
               ni = z(1 - alpha), eqv = z(1 - alpha))
  zb <- if (type == "eqv") z(1 - power / 2) else z(power)
  den <- switch(type, eq = th, sup = th, ni = th + delta,
                eqv = delta - abs(th))
  if (pooled) {
    n2 <- (za * sqrt(pbar * (1 - pbar) * (1 + 1 / r)) +
             zb * sqrt(p1 * (1 - p1) / r + p2 * (1 - p2)))^2 / den^2
  } else {
    n2 <- (za + zb)^2 / den^2 *
      (p1 * (1 - p1) / r + p2 * (1 - p2))
  }
  c(total = (1 + r) * n2, n1 = r * n2, n2 = n2)
}

cat("== 例 6.4：二分类相等性 ==\n")
cat("pooled:  "); print(round(n_bin(0.4, 0.3, 0.05, 0.9, type = "eq"), 3))
cat("unpooled:"); print(round(n_bin(0.4, 0.3, 0.05, 0.9, type = "eq",
                                    pooled = FALSE), 3))
cat("== 例 6.5：优效性 ==\n")
cat("1:1: "); print(round(n_bin(0.4, 0.2, 0.025, 0.8, type = "sup"), 3))
cat("3:1: "); print(round(n_bin(0.4, 0.2, 0.025, 0.8, r = 3,
                                type = "sup"), 3))
cat("3:1 若 pbar 取未加权 0.30（书中口径）: n2 =",
    round((1 + 1 / 3) / 0.2^2 *
            (z(0.975) * sqrt(0.21) +
               z(0.8) * sqrt(0.24 / (1 + 1 / 3)))^2, 3), "\n")
cat("== 例 6.6：非劣效性 ==\n")
print(round(n_bin(0.2, 0.2, 0.025, 0.8, type = "ni", delta = 0.08), 3))
cat("\n")

## ------------------------------------------------------------------
## 3. 生存终点：事件数与招募期
## ------------------------------------------------------------------
cat("== 例 6.7：生存终点 ==\n")
lam1 <- log(2) / 8
lam2 <- log(2) / 6
theta_s <- log(lam1 / lam2)
D_target <- 4 * (z(0.975) + z(0.8))^2 / theta_s^2
cat("theta =", round(theta_s, 5), "; D =", round(D_target, 3), "\n")

Dfun <- function(a, ta, tf, l1 = lam1, l2 = lam2) {
  a * (ta -
         (exp(l1 * ta) - 1) / (2 * l1 * exp(l1 * (ta + tf))) -
         (exp(l2 * ta) - 1) / (2 * l2 * exp(l2 * (ta + tf))))
}
for (cfg in list(c(a = 25, tf = 24), c(a = 20, tf = 12))) {
  a <- cfg[1]; tf <- cfg[2]
  ta <- uniroot(function(x) Dfun(a, x, tf) - D_target,
                c(0.1, 200))$root
  cat(sprintf("a=%2.0f, tf=%2.0f -> ta=%6.2f, n=%6.1f\n",
              a, tf, ta, a * ta))
}
a3 <- uniroot(function(a) Dfun(a, 24, 6) - D_target, c(0.1, 200))$root
cat(sprintf("ta=24, tf=6 -> a=%5.2f, n=%6.1f\n\n", a3, a3 * 24))

## ------------------------------------------------------------------
## 4. 相关数据：设计效应
## ------------------------------------------------------------------
cat("== 例 6.8：重复测量 ==\n")
K <- 6; rho <- 0.2; theta_c <- 0.2
n_cl <- 4 * (z(0.975) + z(0.85))^2 * (1 + (K - 1) * rho) /
  (theta_c^2 * K)
cat("clusters =", round(n_cl, 3),
    "; observations =", round(n_cl * K, 1),
    "; independent =", round(4 * (z(0.975) + z(0.85))^2 / theta_c^2, 1),
    "\n\n")

## ------------------------------------------------------------------
## 5. 成组序贯：子密度递推
## ------------------------------------------------------------------
trapz <- function(y, x) sum((y[-1] + y[-length(y)]) / 2 * diff(x))

mass_int <- function(f, x, a, b) {
  if (b <= a) return(0)
  idx <- which(x > a & x < b)
  xx <- c(a, x[idx], b)
  ff <- c(approx(x, f, xout = a, rule = 2)$y,
          f[idx],
          approx(x, f, xout = b, rule = 2)$y)
  trapz(ff, xx)
}

gs_cross <- function(t, b, eta = 0, grid = 801, lo = -8, hi = 8) {
  x <- seq(lo, hi, length = grid)
  f <- dnorm(x - eta * sqrt(t[1]))
  m <- 1
  cross <- numeric(length(t))
  for (k in seq_along(t)) {
    if (k > 1) {
      mu <- sqrt(t[k - 1] / t[k]) * x +
        eta * (1 - t[k - 1] / t[k]) * sqrt(t[k])
      sd <- sqrt(1 - t[k - 1] / t[k])
      M <- outer(x, mu, function(zp, mm) dnorm(zp, mm, sd))
      f <- as.vector(M %*% f) * (x[2] - x[1])
      f[f < 0] <- 0
    }
    cen <- mass_int(f, x, -b[k], b[k])
    cross[k] <- m - cen
    f[x <= -b[k] | x >= b[k]] <- 0
    if (sum(f) > 0) f <- f * (cen / trapz(f, x))
    m <- cen
  }
  cross
}

root_c <- function(t, shape, alpha, eta = 0, grid = 801) {
  f <- function(c) sum(gs_cross(t, c * shape, eta, grid)) - alpha
  uniroot(f, c(0.5, 7), tol = 1e-8)$root
}

root_eta <- function(t, shape, c, power, grid = 801) {
  f <- function(eta) sum(gs_cross(t, shape * c, eta, grid)) - power
  uniroot(f, c(0.01, 8), tol = 1e-8)$root
}

gs_if <- function(t, shape, alpha, power, grid = 801) {
  cK <- root_c(t, shape, alpha, grid = grid)
  eta <- root_eta(t, shape, cK, power, grid = grid)
  c(cK = cK, eta = eta,
    IF = (eta / (z(1 - alpha / 2) + z(power)))^2)
}

cat("== 表 6.1：Pocock 常数（双侧 alpha=0.05） ==\n")
for (K in c(2, 3, 4, 5)) {
  tt <- (1:K) / K
  cat("K =", K, ":", round(root_c(tt, rep(1, K), 0.05), 3), "\n")
}
cat("== 表 6.2：OF 最终常数（双侧 alpha=0.05） ==\n")
for (K in c(2, 3, 4, 5)) {
  tt <- (1:K) / K
  cat("K =", K, ":", round(root_c(tt, 1 / sqrt(tt), 0.05), 3), "\n")
}
cat("== 表 6.3：WT 最终常数（K=5, alpha=0.05） ==\n")
tt5 <- (1:5) / 5
for (g in c(0.1, 0.25, 0.4)) {
  cat("gamma =", g, ":",
      round(root_c(tt5, tt5^(g - 0.5), 0.05), 3), "\n")
}
cat("== 表 6.4：膨胀因子（power=0.90） ==\n")
for (K in c(2, 3, 4, 5)) {
  tt <- (1:K) / K
  po <- gs_if(tt, rep(1, K), 0.05, 0.9)
  of <- gs_if(tt, 1 / sqrt(tt), 0.05, 0.9)
  cat(sprintf("K=%d  Pocock IF=%.3f   OF IF=%.3f\n",
              K, po["IF"], of["IF"]))
}
cat("\n")

## 例 6.10
cat("== 例 6.10 ==\n")
t3 <- (1:3) / 3
po3 <- gs_if(t3, rep(1, 3), 0.05, 0.9)
cat("Pocock K=3: c =", round(po3["cK"], 3),
    ", IF =", round(po3["IF"], 3),
    ", N =", round(168 * po3["IF"], 1), "\n")
t5 <- (1:5) / 5
of5 <- gs_if(t5, 1 / sqrt(t5), 0.05, 0.9)
cat("OF K=5: cK =", round(of5["cK"], 3),
    ", boundaries =", round(of5["cK"] / sqrt(t5), 3),
    ", IF =", round(of5["IF"], 3),
    ", N =", round(168 * of5["IF"], 1), "\n\n")

## 交叉核对 K=2 的相关检验（原书 0.083）
t2 <- c(0.5, 1)
cat("nominal 1.96, K=2, equal spacing: type I =",
    round(sum(gs_cross(t2, rep(1.959964, 2))), 4),
    " (independent: ", round(1 - 0.95^2, 4), ")\n")
for (K in c(3, 5, 10)) {
  tt <- (1:K) / K
  cat("nominal 1.96, K=", K, ": ",
      round(sum(gs_cross(tt, rep(1.959964, K))), 4),
      " (independent: ", round(1 - 0.95^K, 4), ")\n", sep = "")
}
cat("\n")

## ------------------------------------------------------------------
## 6. alpha 消耗函数
## ------------------------------------------------------------------
gs_spend <- function(t, spend, grid = 801, lo = -8, hi = 8) {
  x <- seq(lo, hi, length = grid)
  f <- dnorm(x)
  m <- 1
  b <- numeric(length(t))
  cum <- 0
  for (k in seq_along(t)) {
    if (k > 1) {
      mu <- sqrt(t[k - 1] / t[k]) * x
      sd <- sqrt(1 - t[k - 1] / t[k])
      M <- outer(x, mu, function(zp, mm) dnorm(zp, mm, sd))
      f <- as.vector(M %*% f) * (x[2] - x[1])
      f[f < 0] <- 0
    }
    target <- spend(t[k])
    g <- function(bb) {
      cen <- mass_int(f, x, -bb, bb)
      (m - cen) - (target - cum)
    }
    bb <- uniroot(g, c(0.1, 8))$root
    cen <- mass_int(f, x, -bb, bb)
    cum <- 1 - cen
    b[k] <- bb
    f[x <= -bb | x >= bb] <- 0
    f <- f * (cen / trapz(f, x))
    m <- cen
  }
  b
}
t4 <- (1:4) / 4
cat("== alpha 消耗（K=4） ==\n")
cat("Pocock spending:",
    round(gs_spend(t4, function(t) 0.05 * log(1 + (exp(1) - 1) * t)), 3), "\n")
cat("OF spending:    ",
    round(gs_spend(t4, function(t)
      2 - 2 * pnorm(z(0.975) / sqrt(t))), 3), "\n")
cat("书中 OF 公式在 t=0.25 的值:",
    round(4 - 4 * pnorm(z(0.05 / 4) / sqrt(0.25)), 4), "\n\n")

## ------------------------------------------------------------------
## 7. 案例：条件效能与“偷看后放宽”
## ------------------------------------------------------------------
cp <- function(n1, n2, Z1, theta, sigma, c) {
  1 - pnorm((c * sqrt(n1 + n2) - sqrt(n1) * Z1 -
               n2 * theta / (2 * sigma)) / sqrt(n2))
}
cat("== 案例：OF K=3，2/3 信息处 Z=1.0 ==\n")
of3 <- gs_if(t3, 1 / sqrt(t3), 0.05, 0.9)
cat("OF K=3: cK =", round(of3["cK"], 3),
    ", boundaries =", round(of3["cK"] / sqrt(t3), 3),
    ", IF =", round(of3["IF"], 3),
    ", N =", round(168 * of3["IF"], 1), "\n")
cat("CP (theta=1.00):", round(cp(114, 57, 1.0, 1.0, 2, of3["cK"]), 4), "\n")
cat("CP (theta=0.75):", round(cp(114, 57, 1.0, 0.75, 2, of3["cK"]), 4), "\n")
cat("CP (theta=0.50):", round(cp(114, 57, 1.0, 0.50, 2, of3["cK"]), 4), "\n")
f80 <- function(n2) cp(114, n2, 1.0, 1.0, 2, of3["cK"]) - 0.8
n2_80 <- uniroot(f80, c(2, 2000))$root
cat("n2 for 80% CP:", round(n2_80, 2),
    "; total:", round(114 + n2_80, 1), "\n")
cat("naive extension, final c=1.96, type I:",
    round(sum(gs_cross(t3, c(3.4726, 2.4546, 1.96))), 4), "\n")
cat("Pocock K=3, CP at n1=129,n2=64,Z=1:",
    round(cp(129, 64, 1.0, 1.0, 2, po3["cK"]), 4), "\n\n")

## ------------------------------------------------------------------
## 8. ITT / PP / AT / IV（教学构造）
## ------------------------------------------------------------------
cat("== 6.8.4 不依从例子 ==\n")
yA <- (48 + 6) / 100
yB <- (6 + 27) / 100
cat("ITT:", yA - yB,
    "; PP:", 0.6 - 0.3,
    "; AT:", (48 + 6) / (80 + 10) - (6 + 27) / (20 + 90),
    "; IV:", (yA - yB) / (0.8 - 0.1), "\n\n")

cat("Runtime:", round(as.numeric(difftime(Sys.time(), t0, units = "secs")), 3),
    "s\n")
