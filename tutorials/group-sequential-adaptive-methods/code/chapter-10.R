# 第 10 章复算：重复置信区间
# 运行环境：R 4.6.0（2026-11-04 实际运行）
# 方法：B 尺度上的 Armitage 递推（Simpson 积分）；不使用模拟。
# 覆盖：表 10.1、表 10.2、表 10.3、表 10.4，以及讲义案例的设计与停止路径。

simpson_w <- function(x) {
  n <- length(x); h <- (x[n] - x[1]) / (n - 1)
  w <- rep(1, n)
  w[seq(2, n - 1, 2)] <- 4
  w[seq(3, n - 2, 2)] <- 2
  w * h / 3
}

spend <- function(t, alpha, rho) pmin(alpha * t^rho, alpha)

# 双侧错误消耗检验：依次解 Z 尺度临界值 c_k
solve_cs <- function(t, alpha, f, n = 1201) {
  K <- length(t); cs <- numeric(K)
  x <- dens <- NULL; mass <- NULL
  for (k in seq_len(K)) {
    pik <- f(t[k]) - f(if (k == 1) 0 else t[k - 1])
    if (k == 1) {
      cs[1] <- qnorm(1 - pik / 2)
      x <- seq(-cs[1] * sqrt(t[1]), cs[1] * sqrt(t[1]), length = n)
      dens <- dnorm(x / sqrt(t[1])) / sqrt(t[1])
      mass <- sum(simpson_w(x) * dens)
    } else {
      w <- simpson_w(x); dt <- t[k] - t[k - 1]; s <- sqrt(dt)
      mfun <- function(cc) {
        y <- seq(-cc * sqrt(t[k]), cc * sqrt(t[k]), length = n)
        M <- dnorm(outer(y, x, "-") / s) / s
        fy <- as.vector(M %*% (dens * w))
        sum(simpson_w(y) * fy)
      }
      cs[k] <- uniroot(function(cc) mfun(cc) - (mass - pik),
                       c(0, 10), tol = 1e-10)$root
      y <- seq(-cs[k] * sqrt(t[k]), cs[k] * sqrt(t[k]), length = n)
      M <- dnorm(outer(y, x, "-") / s) / s
      dens <- as.vector(M %*% (dens * w))
      x <- y; mass <- sum(simpson_w(y) * dens)
    }
  }
  cs
}

# 一般停止边界：B 尺度上界 bup、下界 blo；B_t 的漂移为 drift*t。
# 返回每一阶段拒绝/接受概率与继续质量。
stop_prob <- function(t, bup, blo, drift, n = 1201) {
  K <- length(t); pr <- matrix(0, K, 2)
  x <- dens <- NULL; mass <- NULL
  for (k in seq_len(K)) {
    mu <- drift * t[k]; s <- sqrt(t[k])
    if (k == 1) {
      pr[k, 1] <- pnorm((bup[1] - mu) / s, lower.tail = FALSE)
      pr[k, 2] <- pnorm((blo[1] - mu) / s)
      x <- seq(blo[1], bup[1], length = n)
      dens <- dnorm((x - mu) / s) / s
      mass <- sum(simpson_w(x) * dens)
    } else {
      w <- simpson_w(x); dt <- t[k] - t[k - 1]; s <- sqrt(dt); dmu <- drift * dt
      y <- seq(blo[k], bup[k], length = n)
      M <- dnorm(outer(y, x, "-") - dmu, sd = s)
      fy <- as.vector(M %*% (dens * w))
      cont_new <- sum(simpson_w(y) * fy)
      acc <- sum(vapply(seq_along(x), function(i) {
        dens[i] * w[i] * pnorm((blo[k] - x[i] - dmu) / s)
      }, numeric(1)))
      pr[k, 2] <- acc
      pr[k, 1] <- mass - cont_new - acc
      dens <- fy; x <- y; mass <- cont_new
    }
  }
  list(pr = pr, cont = mass)
}

summ <- function(t, bup, blo, drift, n = 1201) {
  sp <- stop_prob(t, bup, blo, drift, n)
  c(stop1 = sum(sp$pr[, 1]), stop2 = sum(sp$pr[, 2]),
    EI = sum(t * rowSums(sp$pr)))
}

cat("===== 1. 表 10.1 朴素 95% 区间的同时覆盖率 =====\n")
for (K in c(1, 2, 3, 4, 5, 10, 20, 50)) {
  tt <- seq_len(K) / K
  b <- 1.96 * sqrt(tt)
  sp <- stop_prob(tt, b, -b, 0, n = if (K <= 10) 1201 else 801)
  cat(sprintf("K=%2d  coverage=%.3f\n", K, sp$cont))
}

cat("\n===== 2. 表 10.2 RCI 宽度 / 未调整区间宽度 =====\n")
for (K in c(5, 10)) {
  ck_P <- c(5, 10)[K == c(5, 10)]
  cP <- c(2.413, 2.555)[K == c(5, 10)]
  cB <- c(2.040, 2.087)[K == c(5, 10)]
  cat(sprintf("K=%d  Pocock c_k=%.3f: 宽度比 %.3f\n", K, cP, cP / 1.96))
  ck <- cB * sqrt(K / seq_len(K))
  cat("  OBF c_k =", paste(sprintf("%.3f", ck), collapse = ", "), "\n")
  cat("  OBF 宽度比 =", paste(sprintf("%.3f", ck / 1.96), collapse = ", "), "\n")
}

cat("\n===== 3. 表 10.3 单侧对称导出检验（K=5, alpha=beta=0.025）=====\n")
K <- 5; tt <- seq_len(K) / K
for (nm in c("Pocock", "OBF")) {
  ck <- if (nm == "Pocock") rep(2.413, K) else 2.040 * sqrt(K / seq_len(K))
  cK <- ck[K]; D <- 2 * cK
  R <- (cK / qnorm(0.975))^2
  bup <- ck * sqrt(tt); blo <- D * tt - ck * sqrt(tt)
  e0 <- summ(tt, bup, blo, 0)
  ed <- summ(tt, bup, blo, D)
  eh <- summ(tt, bup, blo, D / 2)
  g <- seq(-4, 4, length = 161); wg <- dnorm(g); wg <- wg / sum(wg)
  e3 <- sum(vapply(seq_along(g), function(i) {
    wg[i] * summ(tt, bup, blo, D / 2 + D / 2 * g[i], n = 601)["EI"]
  }, numeric(1)))
  cat(sprintf("%s: R=%.3f, TypeI=%.4f, TypeII=%.4f, E1=%.1f, E2=%.1f, E3=%.1f\n",
              nm, R, e0["stop1"], ed["stop2"], 100 * R * e0["EI"],
              100 * R * eh["EI"], 100 * R * e3))
}

cat("\n===== 4. 表 10.4 单侧非对称导出检验（K=5, alpha=0.025, beta=0.1）=====\n")
t5 <- seq_len(5) / 5
If1 <- (qnorm(0.975) + qnorm(0.9))^2
for (rho in c(2, 3)) {
  cA <- solve_cs(t5, 0.05, function(x) spend(x, 0.05, rho))
  cB <- solve_cs(t5, 0.20, function(x) spend(x, 0.20, rho))
  D <- cA[5] + cB[5]
  R <- D^2 / If1
  bup <- cA * sqrt(t5); blo <- D * t5 - cB * sqrt(t5)
  e0 <- summ(t5, bup, blo, 0); ed <- summ(t5, bup, blo, D); eh <- summ(t5, bup, blo, D / 2)
  g <- seq(-4, 4, length = 161); wg <- dnorm(g); wg <- wg / sum(wg)
  e3 <- sum(vapply(seq_along(g), function(i) {
    wg[i] * summ(t5, bup, blo, D / 2 + D / 2 * g[i], n = 601)["EI"]
  }, numeric(1)))
  cat(sprintf("rho=%d: cA = %s\n", rho, paste(sprintf("%.4f", cA), collapse = ", ")))
  cat(sprintf("       cB = %s\n", paste(sprintf("%.4f", cB), collapse = ", ")))
  cat(sprintf("       R=%.3f, TypeI=%.4f, TypeII=%.4f, E1=%.1f, E2=%.1f, E3=%.1f\n",
              R, e0["stop1"], ed["stop2"], 100 * R * (e0["EI"] + ed["EI"]) / 2,
              100 * R * eh["EI"], 100 * R * e3))
}

cat("\n===== 5. 案例：OBF 双侧 RCI 监查（sigma=9, delta=5, K=5, alpha=0.05）=====\n")
sigma <- 9; delta <- 5; K <- 5
cK <- 2.040
m <- 8 * sigma^2 * cK^2 / (K * delta^2)
cat(sprintf("每组每阶段 m = %.2f -> %d；总样本/臂 = %d\n", m, ceiling(m), ceiling(m) * K))
m_use <- ceiling(m); IK <- m_use * K / (2 * sigma^2)
cat(sprintf("实际 I_K = %.4f；最终半宽 = %.3f；宽度 = %.3f\n",
            IK, cK / sqrt(IK), 2 * cK / sqrt(IK)))
Zobs <- c(0.8, 1.4, 1.9, 2.5, 2.8)
b <- c(4.562, 3.226, 2.634, 2.281, 2.040)
for (k in 1:K) {
  Ik <- m_use * k / (2 * sigma^2)
  th <- Zobs[k] / sqrt(Ik); hw <- b[k] / sqrt(Ik)
  cat(sprintf("k=%d: I=%.4f, theta_hat=%.3f, RCI=(%.3f, %.3f), 边界=%.3f\n",
              k, Ik, th, th - hw, th + hw, b[k]))
}

cat("\n===== 6. 案例：单侧对称导出检验（Pocock 母检验, alpha=beta=0.025）=====\n")
cP <- 2.413; IK2 <- 4 * cP^2 / delta^2
m2 <- 2 * sigma^2 * IK2 / K
cat(sprintf("I_K = %.4f；每组每阶段 m = %.2f -> %d；总样本/臂 = %d\n",
            IK2, m2, ceiling(m2), ceiling(m2) * K))
m2u <- ceiling(m2); IK2u <- m2u * K / (2 * sigma^2)
cat(sprintf("实际 I_K = %.4f，最终 RCI 宽度 = %.3f\n", IK2u, 2 * cP / sqrt(IK2u)))
for (k in 1:K) {
  Ik <- m2u * k / (2 * sigma^2)
  lo <- delta * sqrt(Ik) - cP
  cat(sprintf("k=%d: 拒绝若 Z>%.3f；接受若 Z<%.3f\n", k, cP, lo))
}
