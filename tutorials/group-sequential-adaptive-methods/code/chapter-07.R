# 第 7 章复算：等效性与非劣效性
# 运行环境：R 4.6.0（2026-11-04 实际运行）
# 说明：内楔积分函数与第 6 章同源，此处内联以避免重复执行第 6 章脚本。

simpson_w <- function(x) {
  n <- length(x); h <- (x[n] - x[1]) / (n - 1)
  w <- rep(1, n)
  w[seq(2, n - 1, 2)] <- 4
  w[seq(3, n - 2, 2)] <- 2
  w * h / 3
}

oc_iw <- function(a, b, t, n = 401, drift = 0) {
  K <- length(a)
  if (K == 1) {
    m <- drift; s <- 1
    up <- 1 - pnorm((b[1] - m) / s) + pnorm((-b[1] - m) / s)
    lo <- if (a[1] > 0) pnorm((a[1] - m) / s) - pnorm((-a[1] - m) / s) else 0
    return(list(reject = up, accept = lo, stop = up + lo,
                en = 1, cont = 0, stage_rej = up, stage_acc = lo))
  }
  A <- a * sqrt(t); B <- b * sqrt(t)
  x <- seq(-B[1], B[1], length.out = n)
  w <- simpson_w(x)
  dens <- dnorm((x - drift * t[1]) / sqrt(t[1])) / sqrt(t[1])
  if (A[1] > 0) dens[abs(x) < A[1]] <- 0
  m1 <- drift * t[1]; s1 <- sqrt(t[1])
  acc <- if (A[1] > 0) pnorm((A[1] - m1) / s1) - pnorm((-A[1] - m1) / s1) else 0
  rej <- 1 - pnorm((B[1] - m1) / s1) + pnorm((-B[1] - m1) / s1)
  stage_rej <- rej; stage_acc <- acc
  for (k in 2:K) {
    w <- simpson_w(x)
    dt <- t[k] - t[k - 1]
    mu <- drift * dt; s <- sqrt(dt)
    rej_k <- sum(w * dens * (1 - pnorm((B[k] - x - mu) / s) +
                               pnorm((-B[k] - x - mu) / s)))
    acc_k <- if (A[k] > 0)
      sum(w * dens * (pnorm((A[k] - x - mu) / s) -
                        pnorm((-A[k] - x - mu) / s))) else 0
    stage_rej <- c(stage_rej, rej_k)
    stage_acc <- c(stage_acc, acc_k)
    y <- seq(-B[k], B[k], length.out = n)
    phi <- dnorm(outer(y, x, "-") - mu, sd = s)
    nd <- as.vector(phi %*% (dens * w))
    if (A[k] > 0) nd[abs(y) < A[k]] <- 0
    x <- y; dens <- nd
  }
  stop <- stage_rej + stage_acc
  list(reject = sum(stage_rej), accept = sum(stage_acc),
       stop = stop, en = sum(seq_len(K) * stop),
       cont = sum(simpson_w(x) * dens),
       stage_rej = stage_rej, stage_acc = stage_acc)
}

solve_iw <- function(K, alpha, beta, Delta, n = 401,
                     C1lo = 1.75, C1hi = 2.35) {
  tt <- seq_len(K) / K
  bnd <- function(C1, C2) {
    b <- C1 * tt^(Delta - 0.5)
    a <- (C1 + C2) * sqrt(tt) - C2 * tt^(Delta - 0.5)
    list(a = a, b = b)
  }
  oc <- function(C1, C2) {
    bb <- bnd(C1, C2)
    list(o0 = oc_iw(bb$a, bb$b, tt, n, 0),
         o1 = oc_iw(bb$a, bb$b, tt, n, C1 + C2))
  }
  inner <- function(C1) {
    uniroot(function(C2) oc(C1, C2)$o1$reject - (1 - beta),
            c(0.30, 2.60), tol = 1e-8)$root
  }
  outer <- function(C1) oc(C1, inner(C1))$o0$reject - alpha
  C1 <- uniroot(outer, c(C1lo, C1hi), tol = 1e-7)$root
  C2 <- inner(C1)
  bb <- bnd(C1, C2)
  o0 <- oc_iw(bb$a, bb$b, tt, n, 0)
  o1 <- oc_iw(bb$a, bb$b, tt, n, C1 + C2)
  oh <- oc_iw(bb$a, bb$b, tt, n, (C1 + C2) / 2)
  R <- (C1 + C2)^2 / (qnorm(1 - alpha / 2) + qnorm(1 - beta))^2
  c(C1 = C1, C2 = C2, R = R,
    typeI = o0$reject, power = o1$reject,
    en0 = 100 * R * o0$en / K,
    enh = 100 * R * oh$en / K,
    en1 = 100 * R * o1$en / K,
    kstar = min(which(bb$a > 0)))
}

cat("===== 1. 表 7.1 抽查：alpha=.05, power=.975 =====\n")
book <- data.frame(
  K = c(4,4,5,5,10,10),
  D = c(-.5,0,-.5,0,-.5,0),
  C1 = c(1.966,2.005,1.970,2.014,1.983,2.044),
  C2 = c(1.966,1.994,1.969,2.011,1.983,2.038),
  R  = c(1.006,1.041,1.010,1.054,1.024,1.084),
  kstar = c(3,2,4,3,7,5),
  en0 = c(86.1,83.6,86.3,78.7,81.6,76.3),
  enh = c(91.6,87.2,90.5,84.7,86.8,81.9),
  en1 = c(77.7,67.5,75.2,65.4,71.1,61.6)
)
for (i in seq_len(nrow(book))) {
  x <- solve_iw(book$K[i], 0.05, 0.025, book$D[i], n = 401)
  cat(sprintf("K=%2d D=%5.2f | C1 %.3f(%.3f) C2 %.3f(%.3f) R %.3f(%.3f) k* %.0f(%.0f) | E[N]%% %.1f/%.1f/%.1f (书 %.1f/%.1f/%.1f)\n",
              book$K[i], book$D[i], x["C1"], book$C1[i], x["C2"], book$C2[i],
              x["R"], book$R[i], x["kstar"], book$kstar[i],
              x["en0"], x["enh"], x["en1"],
              book$en0[i], book$enh[i], book$en1[i]))
}

cat("\n===== 2. 例 7.4.2：K=4, n4=20 的边界 =====\n")
delta <- log(1.25); sig2 <- 0.115
I_f2 <- (qnorm(.975) + qnorm(.975))^2 / delta^2
R <- 1.041; I_K <- R * I_f2
n4 <- I_K * sig2 / 2
Ik <- 2 * 5 * (1:4) / sig2
a <- delta * sqrt(Ik) - 1.994 * (1:4 / 4)^(-.5)
b <- 2.005 * (1:4 / 4)^(-.5)
cat(sprintf("delta=%.4f  I_f2=%.1f  I_K=%.1f  n4=%.2f -> 20\n", delta, I_f2, I_K, n4))
cat("a =", paste(sprintf("%.2f", a), collapse = ", "), "\n")
cat("b =", paste(sprintf("%.2f", b), collapse = ", "), "\n")
# 期望样本量：用两侧偏移边界做 OC
u <- (1:4) / 4
g <- -1.994 * u^(-.5); h <- -3.999 * u^(.5) + 2.005 * u^(-.5)
aeq <- g + delta * sqrt(Ik); beq <- h + delta * sqrt(Ik)
for (th in c(0, delta/2, delta)) {
  o <- oc_iw(aeq, beq, u, n = 401, drift = th * sqrt(Ik[4]))
  cat(sprintf("theta=%.3f: 接受等效 %.3f, 拒绝等效 %.3f, E[N] %.1f (固定 36)\n",
              th, o$accept, o$reject, sum(o$stop * (5 * (1:4) * 2))))
}

cat("\n===== 3. 表 7.2 抽查：K=5, Delta=0, 功效固定 .975 =====\n")
K <- 5; C1 <- 2.014; C2 <- 2.011
uu <- (1:K) / K
gg <- -C2 * uu^(-.5)
hh <- -(C1 + C2) * uu^(.5) + C1 * uu^(-.5)
for (r in c(0.8, 1.0, 1.25)) {
  for (pi in c(0.9, 1.0, 1.1)) {
    frac <- uu^r
    Imax <- 1.054 * 309.0
    Ik <- pi * frac * Imax
    aa <- gg + delta * sqrt(Ik)
    bb <- hh + delta * sqrt(Ik)
    o0 <- oc_iw(aa, bb, frac, n = 401, drift = 0)
    o1 <- oc_iw(aa, bb, frac, n = 401, drift = delta * sqrt(pi * Imax))
    cat(sprintf("r=%.2f pi=%.2f | I 类错误 %.3f  功效 %.3f\n",
                r, pi, o0$reject, o1$reject))
  }
}

cat("\n===== 4. AUC 例子的 t 统计量 =====\n")
tstat <- function(theta, s2, nx, ny) {
  V <- s2 * (1/nx + 1/ny) / 4
  c(Tplus = (theta - delta) / sqrt(V), Tminus = (theta + delta) / sqrt(V))
}
cat("第一阶段 (8,5):", sprintf("%.3f", tstat(0.0277, 0.0886, 8, 5)), "\n")
cat("最终   (12,12):", sprintf("%.3f", tstat(-0.0286, 0.0745, 12, 12)), "\n")

cat("\n===== 5. 个体等效：B(30,p) 的精确概率 =====\n")
cat(sprintf("p=.75: P(X>=28)=%.4f\n", pbinom(27, 30, .75, lower.tail = FALSE)))
cat(sprintf("p=.98: P(X>=28)=%.4f\n", pbinom(27, 30, .98, lower.tail = FALSE)))
cat(sprintf("p=.95: P(X>=28)=%.4f\n", pbinom(27, 30, .95, lower.tail = FALSE)))
cat(sprintf("80%% 功效所需 p: %.4f\n",
            uniroot(function(p) pbinom(27, 30, p, lower.tail = FALSE) - .8,
                    c(.75, .999))$root))
cat(sprintf("Z1 (9/13): %.3f\n", (9/13 - .75) / sqrt(.75*.25/13)))
cat(sprintf("Z2 (16/24): %.3f\n", (16/24 - .75) / sqrt(.75*.25/24)))
