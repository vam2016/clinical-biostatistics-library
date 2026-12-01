# ============================================================
# 第 6 章 原假设下可提前停止的双侧检验
# Jennison & Turnbull (2026, 2e), Chapter 6, printed pp. 117-131
#
# 本脚本用 base R 复算：
#   1. 幂函数族双侧内楔检验的常数与运行特性（表 6.1-6.3 抽查）；
#   2. 信息增量不等时的实际 I 类错误与功效（表 6.4）；
#   3. 未知方差内楔 t 检验与式 (6.4)-(6.5)（表 6.5、6.2.5 例子）；
#   4. Whitehead 双重三角检验的 R_DT、运行特性与图 6.2 边界（表 6.6）。
#
# 数值方法：B(t)=sqrt(t) Z(t) 尺度上的对称 Armitage 递推，每段 Simpson
# 积分。内楔的接受域 |B|<a_k sqrt(t_k) 在递推中从次密度里剔除。
# 实际运行环境：R 4.6.0 (2026-04-24)。
# ============================================================

options(digits = 7)

# ---------- 数值工具 ----------
simpson_w <- function(x) {
  n <- length(x)
  h <- (x[n] - x[1]) / (n - 1)
  w <- rep(1, n)
  w[seq(2, n - 1, 2)] <- 4
  w[seq(3, n - 2, 2)] <- 2
  w * h / 3
}

# 对称内楔检验的运行特性。
# a, b: Z 尺度边界（a 可负）；t: 信息分数；drift = theta * sqrt(I_K)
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
    mu <- drift * dt
    s <- sqrt(dt)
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

# 由 I 类错误与功效条件反解 C_W1, C_W2。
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

# ---------- 1. 表 6.1-6.3 抽查 ----------
cat("===== 1. 幂函数族内楔检验：表 6.1-6.3 抽查 =====\n")

book <- data.frame(
  K = c(2,3,5,10, 2,4,5,10, 2,5,10,
        2,3,4,5,10, 2,4,5,10, 2,5,10,
        2,3,5,10, 2,4,5,10, 2,5,10),
  pw = c(rep(.8,11), rep(.9,12), rep(.95,11)),
  D = c(rep(-.5,4),rep(0,4),rep(.25,3),
        rep(-.5,5),rep(0,4),rep(.25,3),
        rep(-.5,4),rep(0,4),rep(.25,3)),
  C1 = c(1.949,1.933,1.927,1.928, 1.935,1.953,1.958,1.980, 1.982,2.048,2.088,
         1.960,1.952,1.952,1.952,1.958, 1.958,1.979,1.990,2.013, 2.003,2.073,2.119,
         1.960,1.959,1.964,1.974, 1.970,1.995,2.004,2.032, 2.015,2.088,2.136),
  C2 = c(.867,.901,.932,.964, .948,.995,1.017,1.057, 1.000,1.088,1.156,
         1.282,1.305,1.316,1.326,1.351, 1.336,1.381,1.385,1.428, 1.398,1.477,1.521,
         1.645,1.653,1.666,1.685, 1.667,1.708,1.718,1.753, 1.730,1.799,1.845),
  R = c(1.010,1.023,1.041,1.066, 1.058,1.107,1.128,1.175, 1.133,1.253,1.341,
        1.000,1.010,1.016,1.023,1.042, 1.032,1.075,1.084,1.127, 1.100,1.199,1.261,
        1.000,1.004,1.014,1.030, 1.018,1.055,1.066,1.102, 1.079,1.163,1.220),
  kstar = c(1,2,3,5, 1,2,2,4, 1,2,3,
            2,2,3,3,6, 1,2,3,5, 1,2,4,
            2,2,3,6, 1,2,3,5, 1,2,4),
  en0 = c(90.7,79.6,75.9,73.2, 78.3,72.2,71.0,67.9, 75.9,68.8,65.3,
          100.0,83.4,83.1,80.3,76.9, 85.4,75.8,75.8,71.6, 79.3,71.4,68.6,
          100.0,88.2,85.2,80.2, 92.9,79.8,77.1,73.8, 83.0,74.3,70.5),
  enh = c(94.6,87.1,83.4,80.6, 86.0,80.2,78.8,75.9, 83.9,76.9,73.7,
          99.9,90.9,89.4,87.2,84.1, 91.2,83.6,82.9,79.4, 87.1,79.7,76.8,
          99.8,93.6,89.9,86.1, 94.6,85.9,84.0,80.9, 89.2,81.5,78.2),
  en1 = c(98.1,89.8,85.1,81.6, 88.4,80.2,78.4,75.0, 84.0,74.6,71.0,
          97.4,86.9,84.2,82.0,78.2, 84.8,76.0,74.1,70.6, 79.4,69.3,65.6,
          95.7,83.3,78.4,74.5, 80.3,71.5,69.5,65.8, 74.5,64.0,60.2)
)
res <- matrix(NA_real_, nrow(book), 7)
for (i in seq_len(nrow(book))) {
  x <- solve_iw(book$K[i], 0.05, 1 - book$pw[i], book$D[i], n = 401)
  res[i, ] <- unname(x[c("C1","C2","R","kstar","en0","enh","en1")])
  cat(sprintf("K=%2d pw=%.2f D=%5.2f | C1 %.3f(%.3f) C2 %.3f(%.3f) R %.3f(%.3f) k* %.0f(%.0f) | E[N]%% %.1f/%.1f/%.1f (书 %.1f/%.1f/%.1f)\n",
              book$K[i], book$pw[i], book$D[i],
              x["C1"], book$C1[i], x["C2"], book$C2[i],
              x["R"], book$R[i], x["kstar"], book$kstar[i],
              x["en0"], x["enh"], x["en1"],
              book$en0[i], book$enh[i], book$en1[i]))
}
cat(sprintf("最大绝对差：C1 %.4f, C2 %.4f, R %.4f, E[N]%% %.2f/%.2f/%.2f\n",
            max(abs(res[,1] - book$C1)), max(abs(res[,2] - book$C2)),
            max(abs(res[,3] - book$R)),
            max(abs(res[,5] - book$en0)), max(abs(res[,6] - book$enh)),
            max(abs(res[,7] - book$en1))))

# ---------- 2. 表 6.4：信息增量不等 ----------
cat("\n===== 2. 信息增量不等（表 6.4 复算）=====\n")
apply_iw <- function(K, D, pi, r, C1, C2, n = 401) {
  u <- (1:K)/K
  b <- C1 * u^(D - 0.5)
  a <- (C1 + C2) * sqrt(u) - C2 * u^(D - 0.5)
  tt <- u^r
  d <- (C1 + C2) * sqrt(pi)
  c(typeI = oc_iw(a, b, tt, n, 0)$reject,
    power = oc_iw(a, b, tt, n, d)$reject)
}
for (K in c(2, 5, 10)) for (D in c(-0.5, 0)) {
  x <- solve_iw(K, .05, .1, D, n = 401)
  cat(sprintf("\nK=%d, Delta=%.2f (C1=%.3f, C2=%.3f)\n", K, D, x["C1"], x["C2"]))
  for (r in c(.8, 1, 1.25)) for (pi in c(.9, 1, 1.1)) {
    o <- apply_iw(K, D, pi, r, x["C1"], x["C2"])
    cat(sprintf("  r=%.2f pi=%.1f  Type I=%.3f  power=%.3f\n",
                r, pi, o["typeI"], o["power"]))
  }
}

# ---------- 3. 未知方差内楔 t 检验 ----------
cat("\n===== 3. 内楔 t 检验（表 6.5、6.2.5 例子）=====\n")
C1 <- 2.088; C2 <- 1.799; R <- 1.163; K <- 5
alpha <- 0.05; delta <- 0.6
u <- (1:K)/K
b <- C1 * u^(-0.25)
a <- (C1 + C2) * sqrt(u) - C2 * u^(-0.25)
cat("K=5, Delta=0.25 边界：b =", paste(sprintf("%.3f", b), collapse = ", "),
    "\n                     a =", paste(sprintf("%.3f", a), collapse = ", "), "\n")
If2 <- (qnorm(1 - alpha/2) + qnorm(0.95))^2 / delta^2
IK <- R * If2
cat(sprintf("I_f2=%.4f, I_K=%.4f, 每臂固定 n=%.2f, 每臂最大 n=%.2f, m=%.2f\n",
            If2, IK, 2*If2, 2*IK, IK*2/(K)))

pow64 <- function(m, s2) {
  df <- 2*K*m - 2
  ncp <- delta / sqrt(R * 2 * s2 / (K*m))
  c(df = df, ncp = ncp,
    power = pt(qt(1 - alpha/2, df), df, ncp = ncp, lower.tail = FALSE))
}
cat("式 (6.4)：m=17, sigma^2=1.0 -> ",
    sprintf("df=%.0f, ncp=%.4f, power=%.4f", pow64(17,1)[1],
            pow64(17,1)[2], pow64(17,1)[3]), "\n")
cat("式 (6.4)：m=24, sigma^2=1.4 -> ",
    sprintf("df=%.0f, ncp=%.4f, power=%.4f", pow64(24,1.4)[1],
            pow64(24,1.4)[2], pow64(24,1.4)[3]), "\n")

sim_iw_t <- function(m, s2, theta, nsim = 200000, seed = 20261107) {
  set.seed(seed)
  sa <- sb <- ssa <- ssb <- numeric(nsim)
  stopped <- rej <- logical(nsim)
  for (k in 1:K) {
    xa <- matrix(rnorm(nsim*m, mean = theta, sd = sqrt(s2)), nsim, m)
    xb <- matrix(rnorm(nsim*m, mean = 0,    sd = sqrt(s2)), nsim, m)
    sa <- sa + rowSums(xa); sb <- sb + rowSums(xb)
    ssa <- ssa + rowSums(xa^2); ssb <- ssb + rowSums(xb^2)
    n <- m*k
    s2k <- (ssa - sa^2/n + ssb - sb^2/n) / (2*(n - 1))
    Tk <- (sa - sb) / sqrt(2*n*s2k)
    df <- 2*(n - 1)
    rb <- qt(pnorm(b[k]), df)
    ra <- qt(pnorm(a[k]), df)
    act <- !stopped
    rj <- act & abs(Tk) >= rb
    ac <- act & !rj & abs(Tk) < ra
    stopped <- stopped | rj | ac
    rej <- rej | rj
  }
  mean(rej)
}
cat(sprintf("模拟 m=17, sigma^2=1.0：Type I=%.4f, power=%.4f（20 万次）\n",
            sim_iw_t(17, 1.0, 0), sim_iw_t(17, 1.0, delta, seed = 20261108)))
cat(sprintf("模拟 m=24, sigma^2=1.4：Type I=%.4f, power=%.4f（20 万次）\n",
            sim_iw_t(24, 1.4, 0), sim_iw_t(24, 1.4, delta, seed = 20261109)))

# ---------- 4. Whitehead 双重三角检验 ----------
cat("\n===== 4. Whitehead 双重三角检验（表 6.6、图 6.2）=====\n")
dt_bounds <- function(K, alpha, beta, delta = 1) {
  z1 <- qnorm(1 - alpha/2); z2 <- qnorm(1 - beta)
  dtil <- 2*z1*delta/(z1 + z2)
  Imax <- (sqrt(4*0.583^2/K + 8*log(1/alpha)) - 2*0.583/sqrt(K))^2 / dtil^2
  u <- (1:K)/K
  d <- 2/dtil*log(1/alpha) - 0.583*sqrt(Imax/K) + dtil/4*u*Imax
  c <- -2/dtil*log(1/alpha) + 0.583*sqrt(Imax/K) + 3*dtil/4*u*Imax
  If2 <- (z1 + z2)^2 / delta^2
  list(d = d, c = c, Imax = Imax, R = Imax/If2, dtil = dtil)
}
cat("R_DT 与表 6.6 对照：\n")
bookR <- c(.973,1.115,1.186,1.230,1.261,1.342,1.379,1.402)
for (K in c(1:5, 10, 15, 20)) {
  x <- dt_bounds(K, .05, .1)
  cat(sprintf("  K=%2d  R_DT=%.3f (书 %.3f)\n", K, x$R,
              bookR[which(c(1:5,10,15,20) == K)]))
}

sim_dt <- function(K, beta, theta, nsim = 200000, seed = 20261106) {
  set.seed(seed)
  x <- dt_bounds(K, .05, beta)
  d <- x$d; c <- x$c; dI <- x$Imax/K
  S <- numeric(nsim); pos <- neg <- stopped <- rej <- logical(nsim)
  tt <- integer(nsim)
  for (k in 1:K) {
    S <- S + rnorm(nsim, mean = theta*dI, sd = sqrt(dI))
    act <- !stopped
    rj <- act & abs(S) >= d[k]
    pos <- pos | (act & !rj & S <= c[k])
    neg <- neg | (act & !rj & S >= -c[k])
    ac <- act & !rj & pos & neg
    stopped <- stopped | rj | ac
    rej <- rej | rj
    tt[stopped & tt == 0] <- k
  }
  left <- !stopped
  rej <- rej | (left & abs(S) >= d[K])
  tt[left] <- K
  list(typeI = mean(rej), enpct = 100*x$R*mean(tt)/K)
}
cat("\n表 6.6 抽查（功效 0.9 行，20 万次模拟）：\n")
book_en <- c(80.1, 84.3, 75.9, 74.2, 71.1)
for (K in c(2,3,4,5,10)) {
  s0 <- sim_dt(K, .1, 0)
  s1 <- sim_dt(K, .1, 1, seed = 3000 + K)
  cat(sprintf("  K=%2d  Type I=%.3f  power=%.3f  E[N]%%=%.1f (书 .051/.902/%.1f)\n",
              K, s0$typeI, s1$typeI, s0$enpct,
              book_en[which(c(2,3,4,5,10) == K)]))
}

x5 <- dt_bounds(5, .05, .1, delta = 0.2)
cat(sprintf("\n图 6.2：delta'=%.4f, I_max=%.2f\n", x5$dtil, x5$Imax))
cat("S 上界 d_k：", paste(sprintf("%.2f", x5$d), collapse = ", "), "\n")
cat("S 内边界 c_k：", paste(sprintf("%.2f", x5$c), collapse = ", "), "\n")
cat(sprintf("功率族 Delta=0, K=5 的 I_K=%.2f\n",
            1.084*(qnorm(.975)+qnorm(.9))^2/.04))

# ---------- 5. 案例：K=4, Delta=0 ----------
cat("\n===== 5. 案例：四组内楔设计（教学构造）=====\n")
K <- 4; C1 <- 1.979; C2 <- 1.381; R <- 1.075; delta <- 0.5
u <- (1:K)/K
b <- C1*u^(-0.5)
a <- (C1 + C2)*sqrt(u) - C2*u^(-0.5)
If2 <- (qnorm(.975) + qnorm(.9))^2/delta^2
IK <- R*If2
cat("b =", paste(sprintf("%.3f", b), collapse = ", "), "\n")
cat("a =", paste(sprintf("%.3f", a), collapse = ", "), "\n")
cat(sprintf("I_f2=%.4f, I_K=%.4f, n_fixed=%.2f/arm, n_max=%.2f/arm\n",
            If2, IK, 2*If2, 2*IK))
cat(sprintf("E[N] at 0, delta/2, delta = %.1f, %.1f, %.1f per arm\n",
            0.758*2*If2, 0.836*2*If2, 0.760*2*If2))
cat(sprintf("严格遵循内楔：Type I=%.4f；忽略内楔：Type I=%.4f，power=%.4f\n",
            oc_iw(a, b, u, 401, 0)$reject,
            oc_iw(rep(0, K), b, u, 401, 0)$reject,
            oc_iw(rep(0, K), b, u, 401, C1 + C2)$reject))
