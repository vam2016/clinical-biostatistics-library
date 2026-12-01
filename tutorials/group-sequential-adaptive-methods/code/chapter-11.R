# 第 11 章复算：随机截断
# 运行环境：R 4.6.0（2026-11-04 实际运行）
# 方法：B 尺度（按 I_max 归一化）上的 Armitage 递推 + Simpson 积分；不使用模拟。
# 覆盖：式 (11.3)、(11.4)-(11.5)、(11.9)-(11.11)、(11.20)-(11.22)、
#       表 11.1、表 11.2（部分）、表 11.3-11.4 与生存案例。

simpson_w <- function(x) {
  n <- length(x); h <- (x[n] - x[1]) / (n - 1)
  w <- rep(1, n)
  w[seq(2, n - 1, 2)] <- 4
  w[seq(3, n - 2, 2)] <- 2
  w * h / 3
}

# ---------- 1. 条件检验效能 (11.3) ----------
cp_fixed <- function(z, Ik, IK, theta, za = qnorm(0.975)) {
  pnorm((z * sqrt(Ik) - za * sqrt(IK) + theta * (IK - Ik)) / sqrt(IK - Ik))
}

cat("===== 1. 图 11.1：固定样本参照检验的条件检验效能 =====\n")
IK <- 262.7; Ik <- IK / 2; zk <- -0.1 * sqrt(Ik); delta <- 0.2
for (th in c(0, 0.1, 0.2, -0.1)) {
  cat(sprintf("theta=%5.2f  p_k(theta)=%.4f\n", th, cp_fixed(zk, Ik, IK, th)))
}
cat(sprintf("无条件下 theta=delta 的效能 = %.3f\n", cp_fixed(0, 0, IK, delta)))

# ---------- 2. 单侧 SCP 边界 (11.4)-(11.5) ----------
scp_bounds <- function(t, IK, alpha, delta, gamma = 0.8, gp = 0.8) {
  za <- qnorm(1 - alpha)
  upper <- za / sqrt(t) + qnorm(gamma) * sqrt((1 - t) / t)
  lower <- za / sqrt(t) - qnorm(gp) * sqrt((1 - t) / t) -
    delta * sqrt(IK) * (1 - t) / sqrt(t)
  cbind(t = t, upper = upper, lower = lower)
}

cat("\n===== 2. 图 11.2：单侧条件效能 SCP 边界 (K=4) =====\n")
print(round(scp_bounds(1:4 / 4, 262.7, 0.025, 0.2), 3))
cat(sprintf("Type I 上界 alpha/gamma = %.4f\n", 0.025 / 0.8))
cat(sprintf("theta=0.2 处效能下界 1-beta/gamma' = %.3f\n", 1 - 0.1 / 0.8))

# ---------- 3. 预测效能与无参数边界 (11.9)-(11.11) ----------
pred_power <- function(z, Ik, IK, za = qnorm(0.975)) {
  pnorm((z * sqrt(IK) - za * sqrt(Ik)) / sqrt(IK - Ik))
}
pred_bounds <- function(t, IK, alpha, gamma = 0.8, gp = 0.8) {
  za <- qnorm(1 - alpha)
  upper <- za * sqrt(t) + qnorm(gamma) * sqrt(t * (1 - t))
  lower <- za * sqrt(t) - qnorm(gp) * sqrt(t * (1 - t))
  cbind(t = t, upper = upper, lower = lower)
}

cat("\n===== 3. 预测效能边界与条件效能边界对比 (one-sided, K=4) =====\n")
print(round(pred_bounds(1:4 / 4, 262.7, 0.025), 3))
cat(sprintf("案例点 z=0.723, Ik=6.67, IK=11.1 的预测效能（z_alpha=1.96）：%.3f\n",
            pred_power(0.723, 6.67, 11.1)))

# ---------- 4. 成组序贯设计：表 11.1 ----------
# 归一化 B 尺度：B_k = S_k/sqrt(Imax)，Var(B_k)=t_k；Z 边界 b 对应 B=b*sqrt(t)。
upper_bounds <- function(t, alpha, rho, n = 2001) {
  K <- length(t); b <- numeric(K); x <- dens <- mass <- NULL
  for (k in seq_len(K)) {
    inc <- alpha * t[k]^rho - if (k == 1) 0 else alpha * t[k - 1]^rho
    if (k == 1) {
      b[1] <- qnorm(1 - inc)
      x <- seq(-8 * sqrt(t[1]), b[1] * sqrt(t[1]), length = n)
      dens <- dnorm(x / sqrt(t[1])) / sqrt(t[1])
      mass <- sum(simpson_w(x) * dens)
    } else {
      w <- simpson_w(x); s <- sqrt(t[k] - t[k - 1])
      bf <- function(bb) {
        y <- seq(-8 * sqrt(t[k]), bb * sqrt(t[k]), length = n)
        fy <- as.vector((matrix(dnorm(outer(y, x, "-") / s), n, n) / s) %*% (dens * w))
        sum(simpson_w(y) * fy) - (mass - inc)
      }
      b[k] <- uniroot(bf, c(0, 12), tol = 1e-11)$root
      y <- seq(-8 * sqrt(t[k]), b[k] * sqrt(t[k]), length = n)
      dens <- as.vector((matrix(dnorm(outer(y, x, "-") / s), n, n) / s) %*% (dens * w))
      x <- y; mass <- sum(simpson_w(x) * dens)
    }
  }
  b
}

lower_bounds <- function(t, b, beta, rho2, delta, Imax, n = 2001) {
  K <- length(t); a <- numeric(K); cumacc <- 0; x <- dens <- NULL
  for (k in seq_len(K)) {
    gk <- beta * t[k]^rho2
    if (k == 1) {
      a[1] <- delta * sqrt(Imax * t[1]) + qnorm(gk)
      lo <- a[1] * sqrt(t[1]); hi <- b[1] * sqrt(t[1])
      x <- seq(lo, hi, length = n)
      dens <- dnorm((x - delta * sqrt(Imax) * t[1]) / sqrt(t[1])) / sqrt(t[1])
      cumacc <- gk
    } else {
      w <- simpson_w(x); s <- sqrt(t[k] - t[k - 1])
      dmu <- delta * sqrt(Imax) * (t[k] - t[k - 1])
      af <- function(aa) {
        acc <- sum(sapply(seq_along(x), function(i) {
          dens[i] * w[i] * pnorm((aa * sqrt(t[k]) - x[i] - dmu) / s)
        }))
        acc + cumacc - gk
      }
      a[k] <- uniroot(af, c(-10, b[k]), tol = 1e-11)$root
      lo <- a[k] * sqrt(t[k]); hi <- b[k] * sqrt(t[k])
      y <- seq(lo, hi, length = n)
      fy <- numeric(n)
      for (i in seq_along(x)) fy <- fy + dens[i] * w[i] * dnorm((y - x[i] - dmu) / s) / s
      accinc <- sum(sapply(seq_along(x), function(i) {
        dens[i] * w[i] * pnorm((a[k] * sqrt(t[k]) - x[i] - dmu) / s)
      }))
      cumacc <- cumacc + accinc
      dens <- fy; x <- y
    }
  }
  a
}

stop_probs <- function(t, b, a, theta, Imax, n = 2001) {
  K <- length(t); pr <- matrix(0, K, 2); x <- dens <- mass <- NULL
  for (k in seq_len(K)) {
    mu <- theta * sqrt(Imax) * t[k]; s <- sqrt(t[k])
    if (k == 1) {
      pr[k, 1] <- pnorm(b[1] - theta * sqrt(Imax * t[1]), lower.tail = FALSE)
      pr[k, 2] <- if (is.finite(a[1])) pnorm(a[1] - theta * sqrt(Imax * t[1])) else 0
      lo <- if (is.finite(a[1])) a[1] * s else -8 * s
      x <- seq(lo, b[1] * s, length = n)
      dens <- dnorm((x - mu) / s) / s; mass <- sum(simpson_w(x) * dens)
    } else {
      w <- simpson_w(x); s <- sqrt(t[k] - t[k - 1])
      dmu <- theta * sqrt(Imax) * (t[k] - t[k - 1])
      lo <- if (is.finite(a[k])) a[k] * sqrt(t[k]) else -8 * sqrt(t[k])
      y <- seq(lo, b[k] * sqrt(t[k]), length = n)
      fy <- numeric(n)
      for (i in seq_along(x)) fy <- fy + dens[i] * w[i] * dnorm((y - x[i] - dmu) / s) / s
      cont <- sum(simpson_w(y) * fy)
      acc <- if (is.finite(a[k])) sum(sapply(seq_along(x), function(i) {
        dens[i] * w[i] * pnorm((a[k] * sqrt(t[k]) - x[i] - dmu) / s)
      })) else 0
      pr[k, 2] <- acc; pr[k, 1] <- mass - cont - acc
      if (k == K) pr[k, 2] <- pr[k, 2] + cont
      dens <- fy; x <- y; mass <- cont
    }
  }
  pr
}

t5 <- 1:5 / 5
If <- (qnorm(0.975) + qnorm(0.9))^2
cat("\n===== 4. 表 11.1：三种单侧设计 =====\n")
cat(sprintf("If = %.4f；100*Imax/If 与 100*E(I)/If\n", If))
for (design in c("i", "ii", "iii")) {
  Imax <- switch(design, i = 11.1, ii = 11.9, iii = 11.5)
  rho2 <- switch(design, i = NA, ii = 2, iii = 3)
  b <- upper_bounds(t5, 0.025, 2)
  a <- if (design == "i") rep(-Inf, 5) else lower_bounds(t5, b, 0.1, rho2, 1, Imax)
  cat(sprintf("\nDesign (%s): 100 Imax/If = %.1f\n", design, 100 * Imax / If))
  cat("  b =", paste(sprintf("%.3f", b), collapse = ", "), "\n")
  if (design != "i") cat("  a =", paste(sprintf("%.3f", a), collapse = ", "), "\n")
  for (th in c(0, 0.5, 1, 1.5)) {
    pr <- stop_probs(t5, b, a, th, Imax)
    cat(sprintf("  theta=%.1f: reject=%.4f, accept=%.4f, 100 E(I)/If=%.1f\n",
                th, sum(pr[, 1]), sum(pr[, 2]),
                100 * Imax * sum(t5 * rowSums(pr)) / If))
  }
}

# ---------- 5. 式 (11.20)-(11.22)：一个未来分析 ----------
# 在归一化 B 尺度上求 bK；返回 Z 尺度。
bK_one_future <- function(t, bz, k, alpha, rho, n = 3001) {
  x <- seq(-8 * sqrt(t[1]), bz[1] * sqrt(t[1]), length = n)
  dens <- dnorm(x / sqrt(t[1])) / sqrt(t[1])
  if (k >= 2) for (j in 2:k) {
    w <- simpson_w(x); s <- sqrt(t[j] - t[j - 1])
    y <- seq(-8 * sqrt(t[j]), bz[j] * sqrt(t[j]), length = n)
    fy <- numeric(n)
    for (i in seq_along(x)) fy <- fy + dens[i] * w[i] * dnorm((y - x[i]) / s) / s
    dens <- fy; x <- y
  }
  target <- alpha - alpha * t[k]^rho; s <- sqrt(1 - t[k])
  bf <- function(bb) sum(sapply(seq_along(x), function(i) {
    dens[i] * simpson_w(x)[i] * pnorm((bb - x[i]) / s, lower.tail = FALSE)
  }))
  uniroot(function(bb) bf(bb) - target, c(0, 6))$root
}
cp_gs <- function(z, Ik, bK, Imax, theta) {
  pnorm((z * sqrt(Ik) - bK * sqrt(Imax) + theta * (Imax - Ik)) / sqrt(Imax - Ik))
}

cat("\n===== 5. 图 11.7-11.8 的设计与条件效能 =====\n")
bz <- upper_bounds(t5, 0.025, 2)
k <- 3; Ik <- 6.67; Imax <- 11.1; zk <- 0.723
bK <- bK_one_future(t5, bz, k, 0.025, 2)
cat(sprintf("b = %s\n", paste(sprintf("%.3f", bz), collapse = ", ")))
cat(sprintf("按 (11.20) 解得的未来单次分析边界 bK = %.4f（Z 尺度）\n", bK))
for (th in c(0.28, 1, 0)) {
  cat(sprintf("p_3(theta=%.2f) = %.4f\n", th, cp_gs(zk, Ik, bK, Imax, th)))
}
cat("原书图 11.8 标注：p_3(0.28)=0.082, p_3(1)=0.47\n")
cat("若改用设计原有的第 4、5 次边界（两次剩余分析），条件效能约为：\n")
# 两次剩余分析：b4=2.280, b5=2.114
cp_two <- function(th, n = 3001) {
  I4 <- 8.88; I5 <- 11.1; b4 <- 2.280; b5 <- 2.114
  m4 <- zk * sqrt(Ik) + th * (I4 - Ik); s4 <- sqrt(I4 - Ik)
  x <- seq(m4 - 8 * s4, b4 * sqrt(I4), length = n)
  d <- dnorm((x - m4) / s4) / s4
  p4 <- pnorm((b4 * sqrt(I4) - m4) / s4, lower.tail = FALSE)
  m5 <- x + th * (I5 - I4); s5 <- sqrt(I5 - I4)
  p5 <- pnorm((b5 * sqrt(I5) - m5) / s5, lower.tail = FALSE)
  p4 + sum(simpson_w(x) * d * p5)
}
for (th in c(0.28, 1)) cat(sprintf("  p_3(%.2f) = %.4f\n", th, cp_two(th)))

# ---------- 6. 表 11.2 的部分复算 ----------
cat("\n===== 6. 表 11.2：无效边界上的条件效能（用最终边界 b5） =====\n")
for (design in c("ii", "iii")) {
  Imax <- if (design == "ii") 11.9 else 11.5
  rho2 <- if (design == "ii") 2 else 3
  b <- upper_bounds(t5, 0.025, 2)
  a <- lower_bounds(t5, b, 0.1, rho2, 1, Imax)
  cat(sprintf("\nDesign (%s): a = %s\n", design, paste(sprintf("%.3f", a), collapse = ", ")))
  for (kk in 1:4) {
    Ik <- kk / 5 * Imax
    cat(sprintf("  k=%d: p_k(delta)=%.3f, p_k(theta_hat)=%.4f\n",
                kk, cp_gs(a[kk], Ik, b[5], Imax, 1),
                cp_gs(a[kk], Ik, b[5], Imax, a[kk] / sqrt(Ik))))
  }
}

# ---------- 7. 生存数据案例 ----------
cat("\n===== 7. 生存案例（表 11.3-11.4） =====\n")
nA <- 118; xA <- 3896; nB <- 89; xB <- 3943
psihat <- (nB / xB) / (nA / xA)
W <- log(psihat)
seW <- sqrt(1 / nA + 1 / nB)
Z <- W / seW
pval <- 2 * pnorm(-abs(Z))
cat(sprintf("psi_hat=%.7f, W=%.7f, Z=%.7f, two-sided P=%.7f\n", psihat, W, Z, pval))

lambdaA <- 0.0314
lambda_hat <- (nA + nB) / (xA + xB)
surv_cp <- function(psi, sA, sB) {
  DA <- sA * lambda_hat; DB <- sB * lambda_hat
  cc <- qnorm(0.975) * sqrt(1 / (nA + DA) + 1 / (nB + DB))
  muW <- log((nB + psi * lambdaA * sB) / (xB + sB)) -
    log((nA + lambdaA * sA) / (xA + sA))
  varW <- psi * lambdaA * sB / (nB + psi * lambdaA * sB)^2 +
    lambdaA * sA / (nA + lambdaA * sA)^2
  pnorm((-cc - muW) / sqrt(varW)) + pnorm((-cc + muW) / sqrt(varW))
}
sc <- list(c(375, 375), c(815, 815), c(3138, 3139))
for (j in seq_along(sc)) {
  cat(sprintf("Scenario (%d): psi=0.75 -> %.4f, psi=1 -> %.4f\n", j,
              surv_cp(0.75, sc[[j]][1], sc[[j]][2]),
              surv_cp(1, sc[[j]][1], sc[[j]][2])))
}
cat("原书：psi=0.75 为 0.78/0.79/0.90；psi=1 为 0.53/0.41/0.22\n")
