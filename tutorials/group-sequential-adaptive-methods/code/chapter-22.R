# 第 22 章复算：从成组序贯到自适应设计——灵活的样本量重评估
# 运行环境：R 4.6.0（2026-11-05 实际运行）
# 方法：B 尺度 Armitage 次密度递推 + 条件多元正态积分；不使用模拟。
# 依赖：仅 base R（不依赖 mvtnorm）。

simpson_w <- function(x) {
  n <- length(x); h <- (x[n] - x[1]) / (n - 1)
  w <- rep(1, n)
  w[seq(2, n - 1, 2)] <- 4
  w[seq(3, n - 2, 2)] <- 2
  w * h / 3
}

spend <- function(t, alpha, rho) pmin(alpha * t^rho, alpha)

# 单侧、binding futility 的成组序贯边界（B 尺度递推，返回 Z 尺度）
solve_one <- function(t, alpha, beta, rho, drift, final_meet = FALSE, n = 801) {
  K <- length(t); a <- b <- numeric(K)
  x <- d0 <- d1 <- NULL
  for (k in seq_len(K)) {
    p1 <- spend(t[k], alpha, rho) - spend(if (k == 1) 0 else t[k - 1], alpha, rho)
    p2 <- spend(t[k], beta, rho) - spend(if (k == 1) 0 else t[k - 1], beta, rho)
    if (k == 1) {
      b[1] <- qnorm(1 - p1) * sqrt(t[1])
      a[1] <- drift * t[1] + sqrt(t[1]) * qnorm(p2)
      x <- seq(a[1], b[1], length = n)
      d0 <- dnorm(x / sqrt(t[1])) / sqrt(t[1])
      d1 <- dnorm((x - drift * t[1]) / sqrt(t[1])) / sqrt(t[1])
      w <- simpson_w(x)
    } else {
      w <- simpson_w(x); dt <- t[k] - t[k - 1]; s <- sqrt(dt); mu <- drift * dt
      bfun <- function(bb) {
        y <- seq(bb, bb + 9 * s, length = n)
        M <- dnorm(outer(y, x, "-") / s) / s
        sum(simpson_w(y) * as.vector(M %*% (d0 * w)))
      }
      b[k] <- if (bfun(0) < p1) 0 else
        uniroot(function(bb) bfun(bb) - p1, c(0, 9), tol = 1e-10)$root
      if (k == K && final_meet) {
        a[k] <- b[k]
      } else {
        afun <- function(aa) {
          y <- seq(aa - 9 * s, aa, length = n)
          M <- dnorm(outer(y, x, "-") - mu, sd = s)
          sum(simpson_w(y) * as.vector(M %*% (d1 * w)))
        }
        a[k] <- if (afun(b[k]) < p2) b[k] else
          uniroot(function(aa) afun(aa) - p2, c(-30, b[k]), tol = 1e-10)$root
      }
      if (a[k] >= b[k]) {
        a[k] <- b[k]
        if (k < K) for (j in (k + 1):K) { a[j] <- b[j] <- b[k] }
        break
      } else {
        y <- seq(a[k], b[k], length = n)
        M0 <- dnorm(outer(y, x, "-") / s) / s
        M1 <- dnorm(outer(y, x, "-") - mu, sd = s)
        d0 <- as.vector(M0 %*% (d0 * w))
        d1 <- as.vector(M1 %*% (d1 * w))
        x <- y
      }
    }
  }
  list(a = a / sqrt(t), b = b / sqrt(t))
}

# 设计：5 次等距分析，rho=3，alpha=.025，beta=.1，delta=1
If <- (qnorm(0.975) + qnorm(0.9))^2
t <- (1:5) / 5
Imax <- 1.049 * If
bnd <- solve_one(t, 0.025, 0.1, 3, sqrt(Imax))
I2 <- 2 * Imax / 5

# 给定 Z2=z2 的条件概率：在分析 3–5 首次越过上界（拒绝）的概率
# theta 为标准化效应（delta=1）；gamma 通过 theta*sqrt(gamma) 传入
cond_hit <- function(z2, theta, t, aZ, bZ, Imax, start = 2, n = 801) {
  aB <- aZ * sqrt(t); bB <- bZ * sqrt(t)
  total <- 0
  x <- z2 * sqrt(t[start]); dens <- 1; wprev <- 1
  for (k in (start + 1):length(t)) {
    dt <- t[k] - t[k - 1]; sd <- sqrt(dt); mu <- theta * sqrt(Imax) * dt
    if (length(x) == 1) {
      pu <- 1 - pnorm(bB[k], mean = x + mu, sd = sd)
      y <- seq(aB[k], bB[k], length = n)
      dy <- dnorm(y, mean = x + mu, sd = sd)
    } else {
      fu <- 1 - pnorm((bB[k] - x - mu) / sd)
      pu <- sum(wprev * fu * dens)
      y <- seq(aB[k], bB[k], length = n)
      M <- dnorm(outer(y, x, "-") - mu, sd = sd)
      dy <- as.vector(M %*% (dens * wprev))
    }
    total <- total + pu
    if (k == length(t)) break
    x <- y; dens <- dy; wprev <- simpson_w(y)
  }
  total
}

# 修改后设计的条件功效：gamma 为第 3–5 组样本量放大倍数
cond_after <- function(z, theta, g) cond_hit(z, theta * sqrt(g), t, bnd$a, bnd$b, Imax)

# 求 gamma：使 theta_target 下的条件功效达到 target，gamma 上限 cap
gamma_for <- function(z, theta_target, target = 0.9, cap = 3) {
  f <- function(g) cond_after(z, theta_target, g) - target
  if (f(1) >= 0) return(1)
  if (f(cap) <= 0) return(cap)
  uniroot(f, c(1, cap), tol = 1e-8)$root
}

# 原设计的总体功效与 Z2 在继续域内的子密度
gst_probs <- function(theta, t, aZ, bZ, Imax, n = 801, return_z2 = FALSE) {
  aB <- aZ * sqrt(t); bB <- bZ * sqrt(t); K <- length(t)
  rej <- numeric(K)
  mu <- theta * sqrt(Imax) * t[1]; sd <- sqrt(t[1])
  rej[1] <- 1 - pnorm(bB[1], mean = mu, sd = sd)
  x <- seq(aB[1], bB[1], length = n)
  w <- simpson_w(x); dens <- dnorm(x, mean = mu, sd = sd)
  out <- NULL
  for (k in 2:K) {
    dt <- t[k] - t[k - 1]; sd <- sqrt(dt); mu_inc <- theta * sqrt(Imax) * dt
    fu <- 1 - pnorm((bB[k] - x - mu_inc) / sd)
    rej[k] <- sum(w * fu * dens)
    if (aB[k] >= bB[k]) break
    y <- seq(aB[k], bB[k], length = n)
    M <- dnorm(outer(y, x, "-") - mu_inc, sd = sd)
    dy <- as.vector(M %*% (dens * w))
    if (k == 2 && return_z2) out <- list(z = y / sqrt(t[2]), dens = dy * sqrt(t[2]))
    x <- y; dens <- dy; w <- simpson_w(y)
  }
  list(rej = rej, z2 = out)
}

# ---------- 1. 引例：信息量依赖 Z1 时的 I 类错误膨胀 ----------
e_z2 <- integrate(function(z) z / sqrt(3) * dnorm(z), -Inf, 1)$value +
  integrate(function(z) z / sqrt(2) * dnorm(z), 1, Inf)$value
tail_z2 <- integrate(function(z) {
  m <- ifelse(z >= 1, 2, 3)
  pnorm((1.96 - z / sqrt(m)) / sqrt(1 - 1 / m), lower.tail = FALSE) * dnorm(z)
}, -Inf, Inf)$value

cat("== 引例 ==\n")
cat(sprintf("E(Z2)=%.4f, P(Z2>1.96)=%.4f\n", e_z2, tail_z2))

# ---------- 2. 设计边界 ----------
cat("\n== 设计 ==\n")
cat(sprintf("If=%.4f, Imax=%.4f, Imax/If=%.3f\n", If, Imax, Imax / If))
cat("a=", sprintf("%.4f", bnd$a), "\n")
cat("b=", sprintf("%.4f", bnd$b), "\n")
cat(sprintf("分析 2 继续域：(%.4f, %.4f)\n", bnd$a[2], bnd$b[2]))

# ---------- 3. 表 22.1 与表 22.2 ----------
z2s <- c(2.94, 2.52, 2.10, 1.89, 1.68, 1.47, 1.26, 1.05, 0.84, 0.42, 0.00, -0.40)
theta_hat <- z2s / sqrt(I2)

table1 <- data.frame(theta_hat = theta_hat, z2 = z2s,
                     ctype1 = NA_real_, cp_before = NA_real_,
                     gamma = NA_real_, cp_after = NA_real_)
table2 <- table1
for (i in seq_along(z2s)) {
  z <- z2s[i]
  table1$ctype1[i] <- cond_hit(z, 0, t, bnd$a, bnd$b, Imax)
  table1$cp_before[i] <- cond_hit(z, 0.7, t, bnd$a, bnd$b, Imax)
  table1$gamma[i] <- gamma_for(z, 0.7)
  table1$cp_after[i] <- cond_after(z, 0.7, table1$gamma[i])

  table2$ctype1[i] <- table1$ctype1[i]
  table2$cp_before[i] <- cond_hit(z, theta_hat[i], t, bnd$a, bnd$b, Imax)
  table2$gamma[i] <- gamma_for(z, theta_hat[i])
  table2$cp_after[i] <- cond_after(z, theta_hat[i], table2$gamma[i])
}

cat("\n== 表 22.1（外部信息）==\n")
print(format(table1, digits = 4, row.names = FALSE))
cat("\n== 表 22.2（内部信息）==\n")
print(format(table2, digits = 4, row.names = FALSE))

# ---------- 4. 条件功效曲线 ----------
th_grid <- seq(-0.19, 1.40, length.out = 33)
z_grid <- th_grid * sqrt(I2)
cond_curve <- data.frame(theta_hat = th_grid, z2 = z_grid,
                         orig_delta = NA_real_, orig_07 = NA_real_,
                         ext_07 = NA_real_, int_07 = NA_real_)
gamma_curve <- data.frame(theta_hat = th_grid, ext = NA_real_, int = NA_real_)
for (i in seq_along(th_grid)) {
  z <- z_grid[i]
  cond_curve$orig_delta[i] <- cond_hit(z, 1, t, bnd$a, bnd$b, Imax)
  cond_curve$orig_07[i] <- cond_hit(z, 0.7, t, bnd$a, bnd$b, Imax)
  ge <- gamma_for(z, 0.7)
  gi <- gamma_for(z, th_grid[i])
  gamma_curve$ext[i] <- ge; gamma_curve$int[i] <- gi
  cond_curve$ext_07[i] <- cond_after(z, 0.7, ge)
  cond_curve$int_07[i] <- cond_after(z, 0.7, gi)
}

# ---------- 5. 总体功效曲线 ----------
# 非自适应设计：从一开始按 theta=0.7 设计，功效 0.9
If07 <- If / 0.7^2
Imax07 <- 1.049 * If07
bnd07 <- solve_one(t, 0.025, 0.1, 3, 0.7 * sqrt(Imax07))

th_pow <- seq(0, 1.6, length.out = 33)
pow_curve <- data.frame(theta = th_pow, orig = NA_real_, nonadaptive07 = NA_real_,
                        ext = NA_real_, int = NA_real_)
# gamma 在 z2 网格上插值，避免每个 theta 重新求根
g_ext_fun <- approxfun(cond_curve$z2, gamma_curve$ext, rule = 2)
g_int_fun <- approxfun(cond_curve$z2, gamma_curve$int, rule = 2)

for (i in seq_along(th_pow)) {
  th <- th_pow[i]
  pp <- gst_probs(th, t, bnd$a, bnd$b, Imax, n = 401, return_z2 = TRUE)
  zg <- pp$z2$z; dg <- pp$z2$dens; wg <- simpson_w(zg)
  ge <- pmin(pmax(g_ext_fun(zg), 1), 3)
  gi <- pmin(pmax(g_int_fun(zg), 1), 3)
  ce <- mapply(function(z, g) cond_after(z, th, g), zg, ge)
  ci <- mapply(function(z, g) cond_after(z, th, g), zg, gi)
  pow_curve$orig[i] <- sum(pp$rej)
  pow_curve$ext[i] <- sum(pp$rej[1:2]) + sum(wg * dg * ce)
  pow_curve$int[i] <- sum(pp$rej[1:2]) + sum(wg * dg * ci)
  pp07 <- gst_probs(th, t, bnd07$a, bnd07$b, Imax07, n = 401)
  pow_curve$nonadaptive07[i] <- sum(pp07$rej)
}

cat("\n== 总体功效 ==\n")
show_power <- function(th) {
  i <- which.min(abs(th_pow - th))
  cat(sprintf("theta=%.2f: orig=%.4f, nonadaptive07=%.4f, ext=%.4f, int=%.4f\n",
              th_pow[i], pow_curve$orig[i], pow_curve$nonadaptive07[i],
              pow_curve$ext[i], pow_curve$int[i]))
}
show_power(0.7); show_power(1.0)

# 书中 0.880 的来源诊断：把目标条件功效 0.9 当作实际条件功效
pp07 <- gst_probs(0.7, t, bnd$a, bnd$b, Imax, n = 801, return_z2 = TRUE)
cont_mass <- sum(simpson_w(pp07$z2$z) * pp07$z2$dens)
early_rej <- sum(pp07$rej[1:2])
cat(sprintf("诊断：继续概率=%.4f，前两次拒绝=%.4f，0.9*继续+早拒绝=%.4f\n",
            cont_mass, early_rej, 0.9 * cont_mass + early_rej))

# ---------- 6. 两个信息量依赖例子的 Z2 密度（图 22.5） ----------
zden <- seq(-3, 5, length.out = 161)
dens_mix <- sapply(zden, function(z) {
  integrate(function(x) {
    m <- ifelse(x >= 1, 2, 3)
    dnorm(z, mean = x / sqrt(m), sd = sqrt(1 - 1 / m)) * dnorm(x)
  }, -Inf, Inf, rel.tol = 1e-8)$value
})

# ---------- 7. 导出 ----------
dir.create("data", showWarnings = FALSE)
write.csv(table1, "data/ch22-table1.csv", row.names = FALSE)
write.csv(table2, "data/ch22-table2.csv", row.names = FALSE)
write.csv(cond_curve, "data/ch22-conditional-curves.csv", row.names = FALSE)
write.csv(pow_curve, "data/ch22-power-curves.csv", row.names = FALSE)

fmt <- function(x, d = 6) paste(sprintf(paste0("%.", d, "f"), x), collapse = ",")
js <- c(
  "window.CH22 = {",
  sprintf("  design: {t:[%s], a:[%s], b:[%s], If:%.6f, Imax:%.6f, ratio:%.6f},",
          fmt(t), fmt(bnd$a), fmt(bnd$b), If, Imax, Imax / If),
  sprintf("  table1: {thetaHat:[%s], z:[%s], ctype1:[%s], cpBefore:[%s], gamma:[%s], cpAfter:[%s]},",
          fmt(table1$theta_hat), fmt(table1$z2), fmt(table1$ctype1),
          fmt(table1$cp_before), fmt(table1$gamma), fmt(table1$cp_after)),
  sprintf("  table2: {thetaHat:[%s], z:[%s], ctype1:[%s], cpBefore:[%s], gamma:[%s], cpAfter:[%s]},",
          fmt(table2$theta_hat), fmt(table2$z2), fmt(table2$ctype1),
          fmt(table2$cp_before), fmt(table2$gamma), fmt(table2$cp_after)),
  sprintf("  cond: {thetaHat:[%s], z:[%s], origDelta:[%s], orig07:[%s], ext07:[%s], int07:[%s]},",
          fmt(cond_curve$theta_hat), fmt(cond_curve$z2), fmt(cond_curve$orig_delta),
          fmt(cond_curve$orig_07), fmt(cond_curve$ext_07), fmt(cond_curve$int_07)),
  sprintf("  gamma: {thetaHat:[%s], ext:[%s], int:[%s]},",
          fmt(gamma_curve$theta_hat), fmt(gamma_curve$ext), fmt(gamma_curve$int)),
  sprintf("  power: {theta:[%s], orig:[%s], nonadaptive07:[%s], ext:[%s], int:[%s]},",
          fmt(pow_curve$theta), fmt(pow_curve$orig), fmt(pow_curve$nonadaptive07),
          fmt(pow_curve$ext), fmt(pow_curve$int)),
  sprintf("  inflation: {z:[%s], density:[%s], meanZ2:%.6f, tailZ2:%.6f},",
          fmt(zden), fmt(dens_mix), e_z2, tail_z2),
  "  notes: {externalPower:0.842, internalBook:0.880, internalRecomputed:0.828}",
  "};"
)
writeLines(js, "assets/ch22-data.js")

cat("\n已写出 data/ch22-table1.csv、ch22-table2.csv、ch22-conditional-curves.csv、ch22-power-curves.csv 与 assets/ch22-data.js\n")
