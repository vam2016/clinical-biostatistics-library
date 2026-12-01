# ============================================================
# 第 5 章 单侧检验
# Jennison & Turnbull (2026, 2e), Chapter 5, printed pp. 82-116
#
# 本脚本用 base R 复算：
#   1. 幂函数族单侧检验的常数 C1, C2, R 与运行特性（表 5.1-5.3）；
#   2. 非约束性无效边界：C1', R'，以及带指导边界的 C2*, R*（表 5.5-5.10）；
#   3. 5.4 节三种无效策略的完整例子（表 5.11）；
#   4. 5.5 节不等信息增量与表 5.12；
#   5. 5.6 节成组序贯单侧 t 检验与式 (5.18)-(5.19)；
#   6. 5.7 节 Whitehead 三角检验（表 5.14、5.15）；
#   7. 案例：非约束性无效边界被越过之后（教学构造）。
#
# 数值方法：B(t)=sqrt(t) Z(t) 尺度上的 Armitage 递推，每段 Simpson 积分。
# 单侧检验的上下边界不对称，递推在 (a_k sqrt(t_k), b_k sqrt(t_k)) 上进行，
# 分别累计上穿与下穿概率。
# 实际运行环境：R 4.6.0 (2026-04-24)。
# ============================================================

options(digits = 7)

# ---------- 数值工具 ----------
simpson <- function(y, x) {
  n <- length(x)
  if (n != length(y)) stop("length mismatch")
  if (n %% 2 == 0) { y <- y[-n]; x <- x[-n]; n <- n - 1 }
  h <- (x[n] - x[1]) / (n - 1)
  h / 3 * (y[1] + y[n] +
             4 * sum(y[seq(2, n - 1, 2)]) +
             2 * sum(y[seq(3, n - 2, 2)]))
}
grid <- function(lo, hi, n) seq(lo, hi, length.out = n)
equal_times <- function(K) seq_len(K) / K

# 单侧不对称边界的运行特性。
# a, b 为 Z 尺度边界；t 为信息分数（可不等距）；drift = theta * sqrt(I_K)。
oc_asym <- function(a, b, t, n = 401, drift = 0) {
  K <- length(a)
  if (K == 1) {
    up <- 1 - pnorm(b[1] - drift)
    lo <- pnorm(a[1] - drift)
    return(list(upper = up, lower = lo, stop = up + lo,
                typeI = up, accept = lo, en = 1, cont = 0))
  }
  A <- a * sqrt(t); B <- b * sqrt(t)
  x <- grid(A[1], B[1], n)
  dens <- dnorm((x - drift * t[1]) / sqrt(t[1])) / sqrt(t[1])
  up <- numeric(K); lo <- numeric(K)
  up[1] <- 1 - pnorm((B[1] - drift * t[1]) / sqrt(t[1]))
  lo[1] <- pnorm((A[1] - drift * t[1]) / sqrt(t[1]))
  for (k in 2:K) {
    dt <- t[k] - t[k - 1]
    xn <- grid(A[k], B[k], n)
    nd <- numeric(n)
    for (j in seq_len(n)) {
      nd[j] <- simpson(
        dens * dnorm((xn[j] - x - drift * dt) / sqrt(dt)) / sqrt(dt),
        x
      )
    }
    up[k] <- simpson(dens * (1 - pnorm((B[k] - x - drift * dt) / sqrt(dt))), x)
    lo[k] <- simpson(dens * pnorm((A[k] - x - drift * dt) / sqrt(dt)), x)
    x <- xn; dens <- nd
  }
  stop <- up + lo
  list(upper = up, lower = lo, stop = stop,
       typeI = sum(up), accept = sum(lo),
       en = sum(seq_len(K) * stop), cont = simpson(dens, x))
}

# 只有上边界（无无效边界）的上穿概率。
oc_upper <- function(b, t, n = 401, drift = 0) {
  K <- length(b); B <- b * sqrt(t)
  lo <- -10
  x <- grid(lo, B[1], n)
  dens <- dnorm((x - drift * t[1]) / sqrt(t[1])) / sqrt(t[1])
  up <- 1 - pnorm((B[1] - drift * t[1]) / sqrt(t[1]))
  for (k in 2:K) {
    dt <- t[k] - t[k - 1]
    xn <- grid(lo, B[k], n)
    nd <- numeric(n)
    for (j in seq_len(n)) {
      nd[j] <- simpson(
        dens * dnorm((xn[j] - x - drift * dt) / sqrt(dt)) / sqrt(dt),
        x
      )
    }
    up <- up + simpson(dens * (1 - pnorm((B[k] - x - drift * dt) / sqrt(dt))), x)
    x <- xn; dens <- nd
  }
  up
}

If1 <- function(alpha, power, delta) {
  (qnorm(1 - alpha) + qnorm(power))^2 / delta^2
}

# ---------- 1. 幂函数族：常数与运行特性 ----------
cat("===== 1. 幂函数族：常数与运行特性 =====\n")

pf_bounds <- function(C1, C2, K, Delta) {
  tt <- equal_times(K)
  list(b = C1 * tt^(Delta - 0.5),
       a = (C1 + C2) * sqrt(tt) - C2 * tt^(Delta - 0.5),
       t = tt)
}

pf_oc <- function(C1, C2, K, Delta, n = 401) {
  bb <- pf_bounds(C1, C2, K, Delta)
  d <- C1 + C2
  o0 <- oc_asym(bb$a, bb$b, bb$t, n, 0)
  o1 <- oc_asym(bb$a, bb$b, bb$t, n, d)
  list(typeI = o0$typeI, power = 1 - o1$accept,
       en0 = o0$en, enh = oc_asym(bb$a, bb$b, bb$t, n, d / 2)$en,
       en1 = o1$en)
}

solve_pf <- function(K, alpha, beta, Delta, n = 401,
                     C1lo = 1.80, C1hi = 2.30) {
  inner <- function(C1) {
    uniroot(function(C2) pf_oc(C1, C2, K, Delta, n)$power - (1 - beta),
            c(0.05, 6), tol = 1e-9)$root
  }
  outer <- function(C1) {
    C2 <- inner(C1)
    pf_oc(C1, C2, K, Delta, n)$typeI - alpha
  }
  C1 <- uniroot(outer, c(C1lo, C1hi), tol = 1e-8)$root
  C2 <- inner(C1)
  o <- pf_oc(C1, C2, K, Delta, n)
  c(C1 = C1, C2 = C2,
    R = (C1 + C2)^2 / (qnorm(1 - alpha) + qnorm(1 - beta))^2,
    typeI = o$typeI, power = o$power,
    en0 = o$en0 / K, enh = o$enh / K, en1 = o$en1 / K)
}

# 表 5.2（alpha=.025, power=.9）逐行复算
book52 <- data.frame(
  K = c(2,2,2,2, 3,3,3,3, 4,4,4,4, 5,5,5,5, 10,10,10,10),
  Delta = rep(c(-0.5,-0.25,0,0.25), 5),
  C1 = c(1.958,1.954,1.957,2.002, 1.952,1.953,1.968,2.032,
         1.951,1.956,1.978,2.053, 1.952,1.960,1.987,2.070,
         1.958,1.974,2.011,2.115),
  C2 = c(1.286,1.302,1.338,1.398, 1.305,1.326,1.366,1.449,
         1.317,1.342,1.385,1.481, 1.327,1.353,1.400,1.503,
         1.352,1.383,1.438,1.560),
  R  = c(1.002,1.009,1.033,1.100, 1.010,1.024,1.058,1.153,
         1.017,1.035,1.077,1.189, 1.023,1.044,1.091,1.214,
         1.043,1.072,1.132,1.285),
  en0 = c(80.6,73.4,68.6,67.2, 74.7,70.1,63.7,59.3,
          70.2,66.2,61.1,55.9, 68.6,64.1,59.3,54.0,
          64.9,60.6,55.6,50.1),
  enh = c(96.2,92.5,88.4,85.7, 90.1,87.4,83.9,80.9,
          87.5,84.6,81.4,78.4, 85.8,83.0,79.8,76.8,
          82.5,79.8,76.6,73.5),
  en1 = c(97.3,91.9,84.7,79.4, 86.8,83.4,79.3,73.9,
          84.1,80.2,75.9,71.0, 81.9,78.4,74.0,69.2,
          78.1,74.7,70.4,65.4)
)
cat("表 5.2 复算（alpha=.025, power=.9）：\n")
maxdiff <- c(C1 = 0, C2 = 0, R = 0, en0 = 0, enh = 0, en1 = 0)
for (i in seq_len(nrow(book52))) {
  x <- book52[i, ]
  got <- solve_pf(x$K, 0.025, 0.1, x$Delta)
  # 期望样本量百分比 = R * E[k]/K * 100
  en0 <- 100 * got["R"] * got["en0"]
  enh <- 100 * got["R"] * got["enh"]
  en1 <- 100 * got["R"] * got["en1"]
  d <- c(got["C1"] - x$C1, got["C2"] - x$C2, got["R"] - x$R,
         en0 - x$en0, enh - x$enh, en1 - x$en1)
  maxdiff <- pmax(maxdiff, abs(d))
  cat(sprintf("K=%2d D=%5.2f  C1=%.3f(%.3f) C2=%.3f(%.3f) R=%.3f(%.3f)  EN%%=%.1f/%.1f/%.1f (书 %.1f/%.1f/%.1f)\n",
              x$K, x$Delta, got["C1"], x$C1, got["C2"], x$C2, got["R"], x$R,
              en0, enh, en1, x$en0, x$enh, x$en1))
}
cat(sprintf("最大绝对差：C1 %.4f, C2 %.4f, R %.4f, EN%% %.2f/%.2f/%.2f\n",
            maxdiff[1], maxdiff[2], maxdiff[3], maxdiff[4], maxdiff[5], maxdiff[6]))

# 表 5.1 与 5.3 抽查（power=.8 / .95）
cat("\n表 5.1 / 5.3 抽查：\n")
chk13 <- list(
  list(K = 4, power = 0.8, Delta = -0.5, C1 = 1.928, C2 = 0.921, R = 1.034),
  list(K = 4, power = 0.8, Delta = 0,    C1 = 1.949, C2 = 1.010, R = 1.116),
  list(K = 4, power = 0.95, Delta = 0,   C1 = 1.994, C2 = 1.712, R = 1.057),
  list(K = 5, power = 0.95, Delta = 0.25, C1 = 2.087, C2 = 1.818, R = 1.173)
)
for (x in chk13) {
  got <- solve_pf(x$K, 0.025, 1 - x$power, x$Delta)
  cat(sprintf("K=%d power=%.2f D=%5.2f  C1=%.3f(%.3f) C2=%.3f(%.3f) R=%.3f(%.3f)\n",
              x$K, x$power, x$Delta, got["C1"], x$C1, got["C2"], x$C2,
              got["R"], x$R))
}

# ---------- 2. 非约束性无效边界 ----------
cat("\n===== 2. 非约束性无效边界 =====\n")

c1_prime <- function(K, alpha, Delta, n = 401) {
  uniroot(function(C1) {
    b <- C1 * equal_times(K)^(Delta - 0.5)
    oc_upper(b, equal_times(K), n, 0) - alpha
  }, c(1.90, 3.0), tol = 1e-10)$root
}

# 无无效边界：由功效反解 drift，得到 R'
r_prime <- function(K, alpha, beta, Delta, n = 401) {
  C1 <- c1_prime(K, alpha, Delta, n)
  b <- C1 * equal_times(K)^(Delta - 0.5)
  d <- uniroot(function(d) oc_upper(b, equal_times(K), n, d) - (1 - beta),
               c(0, 10), tol = 1e-10)$root
  c(C1 = C1, R = d^2 / (qnorm(1 - alpha) + qnorm(1 - beta))^2)
}

# 带指导性无效边界：给定 C2，由 a_K=b_K 定 I_K，再由功效定 C2
r_star <- function(K, alpha, beta, Delta1, Delta2, n = 401) {
  C1 <- c1_prime(K, alpha, Delta1, n)
  tt <- equal_times(K)
  inner <- function(C2) {
    bb <- list(b = C1 * tt^(Delta1 - 0.5),
               a = (C1 + C2) * sqrt(tt) - C2 * tt^(Delta2 - 0.5))
    oc_asym(bb$a, bb$b, tt, n, C1 + C2)$accept - beta
  }
  C2 <- uniroot(inner, c(0.05, 5), tol = 1e-10)$root
  c(C1 = C1, C2 = C2,
    R = (C1 + C2)^2 / (qnorm(1 - alpha) + qnorm(1 - beta))^2)
}

cat("表 5.11 的三个设计：\n")
a_design <- solve_pf(4, 0.025, 0.1, 0)
b_design <- r_prime(4, 0.025, 0.1, 0)
c_design <- r_star(4, 0.025, 0.1, 0, 0)
cat(sprintf("(a) binding: C1=%.3f C2=%.3f R=%.3f\n",
            a_design["C1"], a_design["C2"], a_design["R"]))
cat(sprintf("(b) none:    C1'=%.3f R'=%.3f\n",
            b_design["C1"], b_design["R"]))
cat(sprintf("(c) nonbind: C1'=%.3f C2*=%.3f R*=%.3f\n",
            c_design["C1"], c_design["C2"], c_design["R"]))

# 表 5.5/5.6/5.7 抽查
cat("\n表 5.6 / 5.9 抽查：\n")
for (D in c(-0.5, 0)) {
  bb <- r_prime(4, 0.025, 0.1, D)
  cat(sprintf("K=4 D=%5.2f  C1'=%.3f R'=%.3f\n", D, bb["C1"], bb["R"]))
}
for (D in c(-0.5, 0)) {
  cc <- r_star(4, 0.025, 0.1, D, D)
  cat(sprintf("K=4 D=%5.2f  C1'=%.3f C2*=%.3f R*=%.3f\n",
              D, cc["C1"], cc["C2"], cc["R"]))
}

# ---------- 3. 5.4 节三种无效策略的完整例子 ----------
cat("\n===== 3. 5.4 节：三种无效策略（表 5.11）=====\n")

delta <- 5; sigma <- 10; nf <- 85.03  # 每组固定样本
If <- If1(0.025, 0.9, delta)
cat(sprintf("If1=%.4f, 固定样本每组 n=%.2f -> 85\n", If, If * 2 * sigma^2))

run_design <- function(C1, C2, K, n_per_arm, type = c("both", "upper"),
                       Delta = 0, delta = 5, sigma = 10) {
  type <- match.arg(type)
  tt <- equal_times(K)
  b <- C1 * tt^(Delta - 0.5)
  if (type == "both") {
    a <- (C1 + C2) * sqrt(tt) - C2 * tt^(Delta - 0.5)
  } else {
    a <- rep(-10, K); a[K] <- b[K]
  }
  IK <- n_per_arm[K] / (2 * sigma^2)
  t <- (n_per_arm / (2 * sigma^2)) / IK
  drift <- delta * sqrt(IK)
  o0 <- oc_asym(a, b, t, 401, 0)
  oh <- oc_asym(a, b, t, 401, drift / 2)
  o1 <- oc_asym(a, b, t, 401, drift)
  c(b = b, a = a,
    typeI = o0$typeI, power = 1 - o1$accept,
    maxN = n_per_arm[K],
    en0 = sum(n_per_arm * o0$stop),
    enh = sum(n_per_arm * oh$stop),
    en1 = sum(n_per_arm * o1$stop))
}

# 设计 (a)：每组 23，共 92
dA <- run_design(a_design["C1"], a_design["C2"], 4, 23 * (1:4), "both")
cat(sprintf("(a) 边界 b=%s\n    a=%s\n",
            paste(sprintf("%.3f", dA[grep("^b", names(dA))]), collapse = ", "),
            paste(sprintf("%.3f", dA[grep("^a", names(dA))]), collapse = ", ")))
cat(sprintf("    Type I=%.3f, power=%.3f, maxN=%d, E(N)=%.1f/%.1f/%.1f\n",
            dA["typeI"], dA["power"], dA["maxN"], dA["en0"], dA["enh"], dA["en1"]))

# 设计 (b)：每组 22，共 88，无下边界
dB <- run_design(b_design["C1"], 0, 4, 22 * (1:4), "upper")
cat(sprintf("(b) 边界 b=%s\n",
            paste(sprintf("%.3f", dB[grep("^b", names(dB))]), collapse = ", ")))
cat(sprintf("    Type I=%.3f, power=%.3f, maxN=%d, E(N)=%.1f/%.1f/%.1f\n",
            dB["typeI"], dB["power"], dB["maxN"], dB["en0"], dB["enh"], dB["en1"]))

# 设计 (c)：每组 24，共 96，非约束性下边界
dC <- run_design(c_design["C1"], c_design["C2"], 4, 24 * (1:4), "both")
cat(sprintf("(c) 边界 b=%s\n    a=%s\n",
            paste(sprintf("%.3f", dC[grep("^b", names(dC))]), collapse = ", "),
            paste(sprintf("%.3f", dC[grep("^a", names(dC))]), collapse = ", ")))
cat(sprintf("    Type I=%.3f, power=%.3f, maxN=%d, E(N)=%.1f/%.1f/%.1f\n",
            dC["typeI"], dC["power"], dC["maxN"], dC["en0"], dC["enh"], dC["en1"]))

# 若把 (a) 的无效边界当作非约束性、越过仍继续，I 类错误会升到多少？
oA_ignore <- oc_upper(a_design["C1"] * equal_times(4)^(-0.5),
                      equal_times(4), 401, 0)
oC_ignore <- oc_upper(c_design["C1"] * equal_times(4)^(-0.5),
                      equal_times(4), 401, 0)
cat(sprintf("忽略无效边界时的上穿概率：设计 (a) %.4f；设计 (c) %.4f\n",
            oA_ignore, oC_ignore))

# ---------- 4. 5.5 节：不等信息增量与表 5.12 ----------
cat("\n===== 4. 不等信息增量（表 5.12）=====\n")

table512 <- function(K, Delta) {
  des <- solve_pf(K, 0.025, 0.1, Delta)
  b <- des["C1"] * equal_times(K)^(Delta - 0.5)
  a <- (des["C1"] + des["C2"]) * sqrt(equal_times(K)) -
       des["C2"] * equal_times(K)^(Delta - 0.5)
  dplan <- des["C1"] + des["C2"]
  g <- expand.grid(r = c(0.8, 1, 1.25), pi = c(0.9, 1, 1.1))
  out <- matrix(NA_real_, nrow(g), 2,
                dimnames = list(NULL, c("typeI", "power")))
  for (i in seq_len(nrow(g))) {
    tt <- (seq_len(K) / K)^g$r[i]
    o0 <- oc_asym(a, b, tt, 401, 0)
    o1 <- oc_asym(a, b, tt, 401, dplan * sqrt(g$pi[i]))
    out[i, ] <- c(o0$typeI, 1 - o1$accept)
  }
  cbind(g, as.data.frame(out))
}

for (K in c(2, 5, 10)) {
  for (D in c(-0.5, 0)) {
    cat(sprintf("\nK=%d, Delta=%.2f：\n", K, D))
    print(round(table512(K, D), 3), row.names = FALSE)
  }
}

# 5.5.2 的例子：n=(18,44,73,95)
cat("\n5.5.2 例子（n=18,44,73,95）：\n")
tt <- c(18, 44, 73, 95) / 95
b <- c_design["C1"] * (1:4 / 4)^(-0.5)
a <- (c_design["C1"] + c_design["C2"]) * sqrt(1:4 / 4) -
     c_design["C2"] * (1:4 / 4)^(-0.5)
IK <- 95 / 200; drift <- 5 * sqrt(IK)
o0 <- oc_asym(a, b, tt, 401, 0)
o1 <- oc_asym(a, b, tt, 401, drift)
oh <- oc_asym(a, b, tt, 401, drift / 2)
cat(sprintf("  Type I=%.3f, power=%.3f, E(N)=%.1f/%.1f/%.1f（每组）\n",
            o0$typeI, 1 - o1$accept,
            sum(c(18,44,73,95) * o0$stop),
            sum(c(18,44,73,95) * oh$stop),
            sum(c(18,44,73,95) * o1$stop)))

# ---------- 5. 5.6 节：成组序贯单侧 t 检验 ----------
cat("\n===== 5. 成组序贯单侧 t 检验 =====\n")

K <- 4; m <- 23; alpha <- 0.025
bZ <- a_design["C1"] * (1:K / K)^(-0.5)
aZ <- (a_design["C1"] + a_design["C2"]) * sqrt(1:K / K) -
      a_design["C2"] * (1:K / K)^(-0.5)
df <- 2 * m * (1:K) - 2
bT <- qt(pnorm(bZ), df)
aT <- qt(pnorm(aZ), df)
cat(sprintf("Z 上界：%s\n", paste(sprintf("%.3f", bZ), collapse = ", ")))
cat(sprintf("Z 下界：%s\n", paste(sprintf("%.3f", aZ), collapse = ", ")))
cat(sprintf("df：%s\n", paste(df, collapse = ", ")))
cat(sprintf("t 上界：%s\n", paste(sprintf("%.3f", bT), collapse = ", ")))
cat(sprintf("t 下界：%s\n", paste(sprintf("%.3f", aT), collapse = ", ")))

power_t <- function(m, sigma, delta = 5, R = a_design["R"], K = 4,
                    alpha = 0.025) {
  nu <- 2 * m * K - 2
  xi <- unname(delta / sqrt(R * 2 * sigma^2 / (m * K)))
  c(nu = nu, xi = xi,
    power = pt(qt(1 - alpha, nu), nu, ncp = xi, lower.tail = FALSE))
}
cat("\n式 (5.18) 功效：\n")
for (s in c(10, 12)) {
  mm <- if (s == 10) 23 else 33
  p <- power_t(mm, s)
  cat(sprintf("  m=%d, sigma=%d: nu=%d, xi=%.4f, power=%.4f\n",
              mm, s, p["nu"], p["xi"], p["power"]))
}

# 模拟核对 m=23, sigma=10
sim_gs_t1 <- function(nsim = 200000, m = 23, sigma = 10, delta = 5,
                      seed = 20261105) {
  set.seed(seed)
  K <- 4; rej <- logical(nsim)
  bZ <- a_design["C1"] * (1:K / K)^(-0.5)
  aZ <- (a_design["C1"] + a_design["C2"]) * sqrt(1:K / K) -
        a_design["C2"] * (1:K / K)^(-0.5)
  for (s in seq_len(nsim)) {
    xa <- rnorm(K * m, mean = delta, sd = sigma)
    xb <- rnorm(K * m, mean = 0, sd = sigma)
    csa <- cumsum(xa); csb <- cumsum(xb)
    cssa <- cumsum(xa^2); cssb <- cumsum(xb^2)
    for (k in 1:K) {
      n <- m * k
      s2 <- (cssa[n] - csa[n]^2 / n + cssb[n] - csb[n]^2 / n) / (2 * (n - 1))
      Tk <- (csa[n] - csb[n]) / sqrt(2 * n * s2)
      if (Tk >= qt(pnorm(bZ[k]), 2 * (n - 1))) { rej[s] <- TRUE; break }
      if (Tk <= qt(pnorm(aZ[k]), 2 * (n - 1))) break
    }
  }
  mean(rej)
}
cat(sprintf("模拟 m=23：Type I=%.4f, power=%.4f（20 万次）\n",
            sim_gs_t1(delta = 0), sim_gs_t1(delta = 5, seed = 20261106)))

# ---------- 6. Whitehead 三角检验 ----------
cat("\n===== 6. Whitehead 三角检验 =====\n")

whitehead <- function(K, alpha, beta, delta) {
  xi <- 2 * qnorm(1 - alpha) / (qnorm(1 - alpha) + qnorm(1 - beta))
  d <- xi * delta
  Imax <- (sqrt(4 * 0.583^2 / K + 8 * log(1 / (2 * alpha))) -
             2 * 0.583 / sqrt(K))^2 / d^2
  tt <- equal_times(K)
  dk <- 2 / d * log(1 / (2 * alpha)) - 0.583 * sqrt(Imax / K) +
        d / 4 * tt * Imax
  ck <- -2 / d * log(1 / (2 * alpha)) + 0.583 * sqrt(Imax / K) +
        3 * d / 4 * tt * Imax
  list(xi = xi, delta_adj = d, Imax = Imax,
       R = Imax / If1(alpha, 1 - beta, delta),
       bZ = dk / sqrt(tt * Imax), aZ = ck / sqrt(tt * Imax))
}

wh <- whitehead(4, 0.025, 0.1, 0.2)
cat(sprintf("K=4, alpha=.025, power=.9, delta=.2：xi=%.4f, delta'=%.4f\n",
            wh$xi, wh$delta_adj))
cat(sprintf("  Imax=%.2f, R_Wh=%.3f\n", wh$Imax, wh$R))
cat(sprintf("  S 上界 d_k：%s\n",
            paste(sprintf("%.2f", wh$bZ * sqrt(equal_times(4) * wh$Imax)),
                  collapse = ", ")))
cat(sprintf("  S 下界 c_k：%s\n",
            paste(sprintf("%.2f", wh$aZ * sqrt(equal_times(4) * wh$Imax)),
                  collapse = ", ")))

# 连续 2-SPRT 的最大信息
cat(sprintf("连续 2-SPRT Imax = %.2f\n",
            -8 * log(2 * 0.025) / (wh$delta_adj^2)))

# 表 5.14 抽查：K=4, power=.9
wh_oc <- function(K, alpha, beta, delta, drift_mult = 1) {
  w <- whitehead(K, alpha, beta, delta)
  tt <- equal_times(K)
  o0 <- oc_asym(w$aZ, w$bZ, tt, 401, 0)
  o1 <- oc_asym(w$aZ, w$bZ, tt, 401, delta * sqrt(w$Imax))
  oh <- oc_asym(w$aZ, w$bZ, tt, 401, delta * sqrt(w$Imax) / 2)
  c(typeI = o0$typeI, power = 1 - o1$accept,
    en0 = 100 * w$R * o0$en / K,
    enh = 100 * w$R * oh$en / K,
    en1 = 100 * w$R * o1$en / K)
}
cat("\n表 5.14 抽查（K=4）：\n")
for (pw in c(0.8, 0.9, 0.95)) {
  o <- wh_oc(4, 0.025, 1 - pw, 1)
  cat(sprintf("  power=%.2f: Type I=%.3f, power=%.3f, R=%.3f, EN%%=%.1f/%.1f/%.1f\n",
              pw, o["typeI"], o["power"],
              whitehead(4, 0.025, 1 - pw, 1)$R,
              o["en0"], o["enh"], o["en1"]))
}

# 表 5.15 抽查：K=5, power=.9, r/pi 网格
cat("\n表 5.15 抽查（K=5, power=.9）：\n")
w5 <- whitehead(5, 0.025, 0.1, 1)
for (r in c(0.8, 1, 1.25)) {
  for (pi in c(0.9, 1, 1.1)) {
    tt <- (1:5 / 5)^r
    # 一般信息序列的 Whitehead 边界（5.21 的推广）
    I <- pi * tt * w5$Imax
    dk <- 2 / w5$delta_adj * log(1 / (2 * 0.025)) -
          0.583 * sqrt(c(I[1], diff(I))) + w5$delta_adj / 4 * I
    ck <- -2 / w5$delta_adj * log(1 / (2 * 0.025)) +
          0.583 * sqrt(c(I[1], diff(I))) + 3 * w5$delta_adj / 4 * I
    bZ <- dk / sqrt(I); aZ <- ck / sqrt(I)
    # 若 c_K >= d_K，按规则在 K 处用 d_K 判定
    aZ[5] <- bZ[5]
    o0 <- oc_asym(aZ, bZ, tt, 401, 0)
    o1 <- oc_asym(aZ, bZ, tt, 401, 1 * sqrt(pi * w5$Imax))
    cat(sprintf("  r=%.2f pi=%.1f: Type I=%.3f, power=%.3f\n",
                r, pi, o0$typeI, 1 - o1$accept))
  }
}

# ---------- 7. 案例：无效边界被越过之后（教学构造）----------
cat("\n===== 7. 案例：无效边界被越过之后（教学构造）=====\n")
cat("设计 (a) 与 (c) 的上边界相同吗？不相同：(a) 用 C1=1.978，(c) 用 C1'=2.024。\n")
cat(sprintf("严格依从无效边界：设计 (a) Type I=%.4f；设计 (c) Type I=%.4f\n",
            dA["typeI"], dC["typeI"]))
cat(sprintf("完全忽略无效边界：设计 (a) Type I=%.4f；设计 (c) Type I=%.4f\n",
            oA_ignore, oC_ignore))
cat("设计 (c) 的上边界按无下边界构造，所以忽略下边界仍守 0.025；\n")
cat("设计 (a) 的上边界把下边界当作约束性规则来校准，忽略它就会超。\n")
