# ============================================================
# 第 3 章 统一的表述与一般性计算
# Jennison & Turnbull (2026, 2e), Chapter 3, printed pp. 46-61
#
# 本脚本用 base R 复算：
#   1. 四个正态应答例子的典范协方差（平行、单总体、配对、交叉）；
#   2. 正态线性模型：交叉试验的矩阵形式、协变量调整；
#   3. 相关观测：随机斜率纵向模型、GLS 与跨分析协方差；
#   4. Armitage 迭代积分（式 3.10-3.11）与 mvtnorm 的交叉核对；
#   5. 图 3.1 的 Pocock / OBF 信息水平与三尺度边界；
#   6. Emerson-Fleming 似然比恒等式（式 3.12）。
#
# 运行环境：R 4.6.0 (2026-04-24)；mvtnorm 已安装，仅用于核对。
# ============================================================

options(digits = 7)
suppressPackageStartupMessages(library(mvtnorm))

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

# 双侧对称边界下的首次越界概率（B 尺度递推，与第 2 章同）。
cross_prob <- function(bounds, t, n = 401, drift = 0) {
  K <- length(bounds)
  if (K == 1) {
    b <- bounds[1] * sqrt(t[1]); s <- sqrt(t[1])
    return(pnorm((-b - drift * t[1]) / s) +
             1 - pnorm((b - drift * t[1]) / s))
  }
  b1 <- bounds[1] * sqrt(t[1])
  x <- grid(-b1, b1, n)
  dens <- dnorm((x - drift * t[1]) / sqrt(t[1])) / sqrt(t[1])
  for (k in 2:K) {
    dt <- t[k] - t[k - 1]
    bk <- bounds[k] * sqrt(t[k])
    xn <- grid(-bk, bk, n)
    nd <- numeric(n)
    for (j in seq_len(n)) {
      nd[j] <- simpson(
        dens * dnorm((xn[j] - x - drift * dt) / sqrt(dt)) / sqrt(dt),
        x
      )
    }
    x <- xn; dens <- nd
  }
  1 - simpson(dens, x)
}

# 各阶段拒绝/接受概率与终止时组数分布（与第 2 章同）。
stage_probs <- function(bounds, t, n = 401, drift = 0) {
  K <- length(bounds)
  rej <- numeric(K); acc <- numeric(K)
  if (K == 1) {
    b <- bounds[1] * sqrt(t[1]); s <- sqrt(t[1])
    rej[1] <- pnorm((-b - drift * t[1]) / s) +
      1 - pnorm((b - drift * t[1]) / s)
    acc[1] <- 1 - rej[1]
    return(list(reject = rej, accept = acc, stop = 1,
                en = 1, sd = 0, ps = 1))
  }
  b1 <- bounds[1] * sqrt(t[1])
  x <- grid(-b1, b1, n)
  dens <- dnorm((x - drift * t[1]) / sqrt(t[1])) / sqrt(t[1])
  cont <- simpson(dens, x)
  rej[1] <- 1 - cont
  for (k in 2:K) {
    dt <- t[k] - t[k - 1]
    bk <- bounds[k] * sqrt(t[k])
    xn <- grid(-bk, bk, n)
    nd <- numeric(n)
    for (j in seq_len(n)) {
      nd[j] <- simpson(
        dens * dnorm((xn[j] - x - drift * dt) / sqrt(dt)) / sqrt(dt),
        x
      )
    }
    inside <- simpson(nd, xn)
    rej[k] <- cont - inside
    if (k == K) acc[k] <- inside
    x <- xn; dens <- nd; cont <- inside
  }
  ps <- rej + acc
  en <- sum(seq_len(K) * ps)
  en2 <- sum(seq_len(K)^2 * ps)
  list(reject = rej, accept = acc, stop = ps,
       en = en, sd = sqrt(max(0, en2 - en^2)), ps = ps)
}

pocock_const <- function(K, alpha, n = 401) {
  uniroot(function(C) cross_prob(rep(C, K), equal_times(K), n) - alpha,
          c(0.2, 10), tol = 1e-11)$root
}
obf_const <- function(K, alpha, n = 401) {
  tt <- equal_times(K)
  uniroot(function(C) cross_prob(C / sqrt(tt), tt, n) - alpha,
          c(0.2, 10), tol = 1e-11)$root
}

# ---------- 1. 四个正态例子的典范协方差 ----------
cat("===== 1. 典范协方差：四个例子 =====\n")

check_corr <- function(Ik, label) {
  K <- length(Ik)
  C <- outer(seq_len(K), seq_len(K),
             function(a, b) sqrt(pmin(Ik[a], Ik[b]) / pmax(Ik[a], Ik[b])))
  err <- max(abs(C[lower.tri(C)] -
                   sqrt(outer(Ik, Ik, function(a, b) pmin(a, b) / pmax(a, b)))[lower.tri(C)]))
  cat(sprintf("%-12s I = %s ; max |corr - sqrt(I1/I2)| = %.3e\n",
              label, paste(sprintf("%.4f", Ik), collapse = ", "), err))
  invisible(C)
}

# 1.1 平行、不等方差、不等样本量
sA <- 2; sB <- 3
nA <- c(30, 60, 90, 120); nB <- c(40, 70, 100, 130)
IA <- (sA^2 / nA + sB^2 / nB)^(-1)
check_corr(IA, "平行两治疗")
# 直接按协方差定义算，确认与 sqrt(I1/I2) 一致
cov_direct <- function(k1, k2) {
  (nA[k1] * sA^2 / (nA[k1] * nA[k2]) +
     nB[k1] * sB^2 / (nB[k1] * nB[k2])) * sqrt(IA[k1] * IA[k2])
}
cat(sprintf("  直接协方差 (1,4) = %.7f ; sqrt(I1/I4) = %.7f\n",
            cov_direct(1, 4), sqrt(IA[1] / IA[4])))

# 1.2 单总体
sig <- 2; nn <- c(25, 50, 75, 100)
Is <- nn / sig^2
check_corr(Is, "单总体")

# 1.3 配对
st <- 1.5; npair <- c(20, 40, 60, 80)
Ip <- npair / st^2
check_corr(Ip, "配对")

# 1.4 交叉
sc <- 1.2; nX <- c(20, 40, 60, 80); nY <- c(22, 38, 58, 82)
Ic <- 4 / (sc^2 / nX + sc^2 / nY)
check_corr(Ic, "两周期交叉")

# ---------- 2. 正态线性模型 ----------
cat("\n===== 2. 正态线性模型 =====\n")

# 2.1 交叉试验的矩阵形式：小样本手算
x <- c(5.1, 4.8, 5.4); y <- c(4.2, 4.5)
D <- rbind(cbind(rep(1, length(x)), rep(1, length(x))),
           cbind(rep(1, length(y)), rep(-1, length(y))))
X <- matrix(c(x, y), ncol = 1)
beta_hat <- solve(t(D) %*% D, t(D) %*% X)
cat("交叉设计 D'D 的逆：\n"); print(solve(t(D) %*% D))
cat(sprintf("beta_hat = (%.7f, %.7f) ; 直接公式 = (%.7f, %.7f)\n",
            beta_hat[1], beta_hat[2],
            (mean(x) + mean(y)) / 2, (mean(x) - mean(y)) / 2))
I_direct <- 4 / (sc^2 / length(x) + sc^2 / length(y))
I_matrix <- 1 / (solve(t(D) %*% D)[1, 1] * sc^2)
cat(sprintf("I_k：矩阵 = %.7f ; 直接 = %.7f\n", I_matrix, I_direct))

# 2.2 协变量调整：模拟核对 Cov(Z_k1, Z_k2) = sqrt(I_k1/I_k2)
set.seed(20261104)
n <- 120; p <- 3
trt <- rep(0:1, length.out = n)
base <- rnorm(n, 50, 10)
Dfull <- cbind(1, trt, base)
beta_true <- c(0, 0.5, 0.2)
sigma <- 1.5
R <- 4000
Zsim <- matrix(NA_real_, R, 4)
for (r in seq_len(R)) {
  y <- as.vector(Dfull %*% beta_true + rnorm(n, 0, sigma))
  for (k in 1:4) {
    idx <- seq_len(30 * k)
    Dk <- Dfull[idx, , drop = FALSE]
    bhat <- solve(t(Dk) %*% Dk, t(Dk) %*% y[idx])
    Ik <- 1 / (solve(t(Dk) %*% Dk)[2, 2] * sigma^2)
    Zsim[r, k] <- bhat[2] * sqrt(Ik)
  }
}
Icov <- sapply(1:4, function(k) {
  Dk <- Dfull[seq_len(30 * k), , drop = FALSE]
  1 / (solve(t(Dk) %*% Dk)[2, 2] * sigma^2)
})
cat("协变量调整的 I_k =", paste(sprintf("%.4f", Icov), collapse = ", "), "\n")
# 精确核对 (3.8)：Cov(beta_hat^(1), beta_hat^(2)) = Var(beta_hat^(2))
D1 <- Dfull[1:30, , drop = FALSE]; D2 <- Dfull
A1 <- solve(t(D1) %*% D1); A2 <- solve(t(D2) %*% D2)
CovX <- matrix(0, 30, 120); CovX[, 1:30] <- diag(30) * sigma^2
Cov_exact <- A1 %*% t(D1) %*% CovX %*% D2 %*% A2
cat(sprintf("精确核对 max |Cov(beta1,beta2) - Var(beta2)| = %.3e\n",
            max(abs(Cov_exact - sigma^2 * A2))))
cat("模拟相关（下三角）与 sqrt(I1/I2)：\n")
Csim <- cor(Zsim)
for (k1 in 2:3) for (k2 in (k1 + 1):4) {
  cat(sprintf("  (%d,%d): 模拟 %.4f ; 理论 %.4f\n",
              k1, k2, Csim[k1, k2], sqrt(Icov[k1] / Icov[k2])))
}

# ---------- 3. 相关观测：随机斜率纵向模型 ----------
cat("\n===== 3. 相关观测：随机斜率模型 =====\n")

# 两个分析：k=1 有 2 名受试者（A,B），k=2 增加 1 名 A。
# 每名受试者 3 次测量，时间 0, 1, 2；模型
#   X_ij = a_i + mu_T(i) t_ij + delta_i t_ij + eps_ij
# 等价于 X_ij = a_i + b_i t_ij + eps_ij, b_i ~ N(mu_T, sigma_b^2)。
# 边际 Var = t^2 sigma_b^2 + sigma_e^2, Cov = t_j t_j' sigma_b^2。
sb <- 0.8; se <- 1.0
times <- c(0, 1, 2)
make_subject <- function(mu, times) {
  D <- cbind(1, times)                 # 截距 a_i 与斜率 b_i
  S <- matrix(0, length(times), length(times))
  for (j in seq_along(times)) for (l in seq_along(times))
    S[j, l] <- times[j] * times[l] * sb^2
  diag(S) <- diag(S) + se^2
  list(D = D, S = S)
}
# 固定效应参数化：beta = (mu_A, mu_B, a_1, a_2, a_3)
# 对每位受试者，D 的两列：治疗 A 斜率指示 * t，治疗 B 斜率指示 * t，
# 再加上该受试者的截距指示。这里直接构造完整设计。
build <- function(subjects) {
  n <- length(subjects)
  rows <- sum(sapply(subjects, function(s) length(s$times)))
  D <- matrix(0, rows, 2 + n)
  S <- matrix(0, rows, rows)
  r <- 0
  for (i in seq_len(n)) {
    s <- subjects[[i]]
    idx <- r + seq_along(s$times)
    D[idx, 1] <- if (s$trt == "A") s$times else 0
    D[idx, 2] <- if (s$trt == "B") s$times else 0
    D[idx, 2 + i] <- 1
    S[idx, idx] <- s$S
    r <- r + length(s$times)
  }
  list(D = D, S = S)
}
subj1 <- list(list(trt = "A", times = times, S = make_subject(0, times)$S),
              list(trt = "B", times = times, S = make_subject(0, times)$S))
subj2 <- c(subj1, list(list(trt = "A", times = times, S = make_subject(0, times)$S)))
B1 <- build(subj1); B2 <- build(subj2)

gls <- function(B) {
  V <- solve(B$S)
  solve(t(B$D) %*% V %*% B$D, t(B$D) %*% V)
}
# 只用前 6 行（k=1）与全部 9 行（k=2）的 GLS
V1 <- solve(B1$S); A1 <- solve(t(B1$D) %*% V1 %*% B1$D)
V2 <- solve(B2$S); A2 <- solve(t(B2$D) %*% V2 %*% B2$D)
d1 <- c(1, -1, rep(0, 2))   # k=1：2 个治疗斜率 + 2 个截距
d2 <- c(1, -1, rep(0, 3))   # k=2：2 个治疗斜率 + 3 个截距
I1 <- 1 / (t(d1) %*% A1 %*% d1 * se^2)
I2 <- 1 / (t(d2) %*% A2 %*% d2 * se^2)
# 跨分析协方差：Cov(theta1, theta2) = d1' A1 D1' V1 Cov(X1,X2) V2 D2 A2 d2
# 其中 Cov(X1,X2) 是 X1 与 X2 的交叉协方差（前 6 行与全部 9 行的重叠）。
# 直接按随机效应模型构造 9x9 协方差，再取左上 6x9 块。
Sall <- matrix(0, 9, 9)
for (i in 1:3) {
  idx <- ((i - 1) * 3 + 1):(i * 3)
  Sall[idx, idx] <- make_subject(0, times)$S
}
Cov12 <- Sall[1:6, , drop = FALSE]
Cov_theta <- t(d1) %*% A1 %*% t(B1$D) %*% V1 %*% Cov12 %*% V2 %*% B2$D %*% A2 %*% d2
cat(sprintf("I_1 = %.7f ; I_2 = %.7f ; sqrt(I1/I2) = %.7f\n",
            I1, I2, sqrt(I1 / I2)))
cat(sprintf("Cov(theta1,theta2) = %.7f ; Var(theta2) = %.7f\n",
            Cov_theta, t(d2) %*% A2 %*% d2 * se^2))
cat(sprintf("对应 Corr(Z1,Z2) = %.7f\n",
            Cov_theta / sqrt((t(d1) %*% A1 %*% d1 * se^2) *
                               (t(d2) %*% A2 %*% d2 * se^2))))

# ---------- 4. Armitage 迭代积分 ----------
cat("\n===== 4. Armitage 迭代积分 =====\n")

# 在 Z 尺度上按式 (3.10)-(3.11) 计算次密度 g_k(z; theta)。
subdens <- function(bounds, t, theta, n = 401) {
  K <- length(bounds)
  out <- vector("list", K)
  z1 <- grid(-bounds[1], bounds[1], n)
  g1 <- dnorm(z1 - theta * sqrt(t[1]))
  out[[1]] <- list(z = z1, g = g1)
  if (K == 1) return(out)
  for (k in 2:K) {
    dt <- t[k] - t[k - 1]
    zk <- grid(-bounds[k], bounds[k], n)
    gk <- numeric(n)
    for (j in seq_len(n)) {
      integrand <- out[[k - 1]]$g *
        sqrt(t[k] / dt) *
        dnorm((zk[j] * sqrt(t[k]) -
                 out[[k - 1]]$z * sqrt(t[k - 1]) -
                 dt * theta) / sqrt(dt))
      gk[j] <- simpson(integrand, out[[k - 1]]$z)
    }
    out[[k]] <- list(z = zk, g = gk)
  }
  out
}

# 由次密度得到各阶段拒绝/接受概率。
probs_from_subdens <- function(sd, bounds, t) {
  K <- length(bounds)
  inside <- sapply(seq_len(K), function(k) {
    simpson(sd[[k]]$g, sd[[k]]$z)
  })
  rej <- numeric(K); acc <- numeric(K)
  rej[1] <- 1 - inside[1]
  if (K >= 2) for (k in 2:K) rej[k] <- inside[k - 1] - inside[k]
  acc[K] <- inside[K]
  list(reject = rej, accept = acc, inside = inside)
}

K <- 4; alpha <- 0.05
tt <- equal_times(K)
cP <- pocock_const(K, alpha)
bP <- rep(cP, K)
g0 <- subdens(bP, tt, theta = 0)
g1 <- subdens(bP, tt, theta = 1.5)
p0 <- probs_from_subdens(g0, bP, tt)
p1 <- probs_from_subdens(g1, bP, tt)
cat(sprintf("Pocock K=4, c = %.7f\n", cP))
cat("theta=0 阶段拒绝概率：", paste(sprintf("%.7f", p0$reject), collapse = ", "), "\n")
cat("theta=1.5 阶段拒绝概率：", paste(sprintf("%.7f", p1$reject), collapse = ", "), "\n")
cat(sprintf("总 I 类 = %.7f ; 功效(theta=1.5) = %.7f\n",
            sum(p0$reject), sum(p1$reject)))

# mvtnorm 交叉核对：对每个阶段枚举符号，积分矩形。
mv_stage <- function(bounds, t, drift, k) {
  K <- length(bounds)
  mu <- drift * sqrt(t)
  S <- outer(seq_len(K), seq_len(K),
             function(a, b) sqrt(pmin(t[a], t[b]) / pmax(t[a], t[b])))
  # 前 k-1 次继续（|Z_j| < c_j），第 k 次落在两尾。
  lo <- rep(-Inf, K); hi <- rep(Inf, K)
  if (k > 1) for (j in seq_len(k - 1)) {
    lo[j] <- -bounds[j]; hi[j] <- bounds[j]
  }
  lo[k] <- -Inf; hi[k] <- -bounds[k]
  total <- pmvnorm(lo, hi, mean = mu, sigma = S)[1]
  lo[k] <- bounds[k]; hi[k] <- Inf
  total + pmvnorm(lo, hi, mean = mu, sigma = S)[1]
}
mv_rej <- sapply(1:K, function(k) mv_stage(bP, tt, 1.5, k))
cat("mvtnorm 阶段拒绝概率：", paste(sprintf("%.7f", mv_rej), collapse = ", "), "\n")
cat(sprintf("最大绝对差 = %.3e\n", max(abs(mv_rej - p1$reject))))

# ---------- 5. 图 3.1 的信息水平与三尺度边界 ----------
cat("\n===== 5. 图 3.1：K=4, alpha=0.05, delta=0.2, power=0.9 =====\n")

info_for_power <- function(K, alpha, delta, power, type) {
  tt <- equal_times(K)
  if (type == "Pocock") {
    b <- rep(pocock_const(K, alpha), K)
  } else {
    b <- obf_const(K, alpha) / sqrt(tt)
  }
  f <- function(IK) cross_prob(b, tt, 401, delta * sqrt(IK)) - power
  uniroot(f, c(1, 5000), tol = 1e-10)$root
}

for (type in c("Pocock", "OBF")) {
  IK <- info_for_power(K, alpha, 0.2, 0.9, type)
  Ik <- IK * tt
  if (type == "Pocock") {
    ck <- rep(pocock_const(K, alpha), K)
  } else {
    ck <- obf_const(K, alpha) / sqrt(tt)
  }
  cat(sprintf("%s: I_K = %.4f ; I_k = %s\n", type, IK,
              paste(sprintf("%.4f", Ik), collapse = ", ")))
  cat(sprintf("  Z 边界 c_k = %s\n", paste(sprintf("%.4f", ck), collapse = ", ")))
  cat(sprintf("  S 边界 c_k sqrt(I_k) = %s\n",
              paste(sprintf("%.4f", ck * sqrt(Ik)), collapse = ", ")))
  cat(sprintf("  检验功效核对 = %.7f\n",
              cross_prob(ck, tt, 401, 0.2 * sqrt(IK))))
}

# ---------- 6. Emerson-Fleming 似然比恒等式 ----------
cat("\n===== 6. 似然比恒等式（式 3.12）=====\n")
theta <- 0.3
sd0 <- subdens(bP, tt, theta = 0, n = 401)
sd1 <- subdens(bP, tt, theta = theta, n = 401)
err <- numeric(K)
for (k in seq_len(K)) {
  rhs <- sd0[[k]]$g * exp(theta * sd0[[k]]$z * sqrt(tt[k]) -
                             theta^2 * tt[k] / 2)
  err[k] <- max(abs(sd1[[k]]$g - rhs))
}
cat(sprintf("K=4, theta=0.3 时各阶段 max |g_k(z;theta) - g_k(z;0) exp(...)|：\n"))
cat(paste(sprintf("%.3e", err), collapse = ", "), "\n")

# ---------- 7. 案例：纵向斜率终点的信息量与样本量 ----------
cat("\n===== 7. 案例：纵向斜率（教学构造）=====\n")

sb <- 0.8; se <- 1.0; delta <- 0.3; alpha <- 0.05; power <- 0.9; K <- 3
Vfun <- function(times) sb^2 + se^2 / sum((times - mean(times))^2)
If <- ((qnorm(1 - alpha / 2) + qnorm(power)) / delta)^2
cat(sprintf("固定样本所需信息 I_f = %.4f\n", If))

for (sched in list(`0,1,2` = c(0, 1, 2), `0,2,4` = c(0, 2, 4))) {
  V <- Vfun(sched)
  Iper <- 1 / (4 * V)
  nf <- If / Iper
  cat(sprintf("\n测量时点 %s：V_i = %.4f ; 每名受试者信息 = %.7f ; 固定样本 n = %.2f\n",
              paste(sched, collapse = ","), V, Iper, nf))
  for (type in c("Pocock", "OBF")) {
    IK <- info_for_power(K, alpha, delta, power, type)
    nmax <- IK / Iper
    m <- ceiling(nmax / K)
    # 等组、每阶段总样本量 m（两臂各 m/2，取整到偶数）
    m <- 2 * ceiling(m / 2)
    n_actual <- m * K
    b <- if (type == "Pocock") rep(pocock_const(K, alpha), K) else
      obf_const(K, alpha) / sqrt(equal_times(K))
    pw <- cross_prob(b, equal_times(K), 401, delta * sqrt(n_actual * Iper))
    sp <- stage_probs(b, equal_times(K), 401, delta * sqrt(n_actual * Iper))
    cat(sprintf("  %s：I_K = %.4f ; n_max = %.2f -> 每阶段 %d 人、总 %d 人；实际功效 = %.4f；E[阶段] = %.4f；E[人数] = %.1f\n",
                type, IK, nmax, m, n_actual, pw, sp$en, sp$en * m))
  }
}

cat("\n完成。\n")
