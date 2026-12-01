# ============================================================
# 第 31 章  成组序贯检验与自适应检验的数值计算
# Jennison & Turnbull (2026), Chapter 31, 印刷页 563-577
# R 4.6.0, 2026-11-05
#
# 本脚本实现并复算：
#   1. (31.4) 条件密度与 h_k 递推 (31.7)-(31.9)；
#   2. Simpson 非等距网格 (31.10) 与 r=8/16/32 的收敛；
#   3. 给定设计的 I 类、功效、终止时期望信息量 (31.11)-(31.12)；
#   4. Wang-Tsiatis 常数 C_WT 的一维搜索；
#   5. 错误消耗边界 (31.14)、等距/不等距信息、binding 与非 binding；
#   6. 停止后的阶段式 P 值、置信区间、MLE 偏倚 (31.15)；
#   7. 似然比重加权 (31.13) 的数值等价性；
#   8. 计算量随维数/治疗数增长的量级。
# 所有数值由本脚本实际运行产生；随机模拟只用于交叉核对。
# ============================================================

set.seed(20261105)

phi <- function(x) exp(-x^2 / 2) / sqrt(2 * pi)
Phi <- function(x) pnorm(x)

# ------------------------------------------------------------
# 1. 网格与权重 (31.10)
#    x_i 分三段：左尾 r-1 个、中间 4r+1 个、右尾 r-1 个，
#    共 6r-1 个奇数号格点；偶数号取中点；m=12r-3。
# ------------------------------------------------------------
make_grid <- function(mu, r = 16, lo = -Inf, hi = Inf) {
  xs <- numeric(0)
  for (i in 1:(6 * r - 1)) {
    if (i <= r - 1) {
      x <- mu + (-3 - 4 * log(r / i))
    } else if (i <= 5 * r) {
      x <- mu + (-3 + 3 * (i - r) / (2 * r))
    } else {
      x <- mu + (3 + 4 * log(r / (6 * r - i)))
    }
    xs <- c(xs, x)
  }
  if (is.finite(lo) && lo >= xs[1]) {
    j <- max(which(xs < lo)); xs[j] <- lo; xs <- xs[j:length(xs)]
  }
  if (is.finite(hi) && hi <= xs[length(xs)]) {
    j <- min(which(xs > hi)); xs[j] <- hi; xs <- xs[1:j]
  }
  if (length(xs) < 3) xs <- seq(lo, hi, length.out = 4 * r + 1)
  m <- 2 * length(xs) - 1
  z <- numeric(m)
  z[seq(1, m, 2)] <- xs
  if (m > 1) z[seq(2, m, 2)] <- (xs[-length(xs)] + xs[-1]) / 2
  w <- numeric(m)
  w[1] <- (z[3] - z[1]) / 6
  w[m] <- (z[m] - z[m - 2]) / 6
  if (m >= 5) for (i in seq(3, m - 2, 2)) w[i] <- (z[i + 2] - z[i - 2]) / 6
  if (m >= 3) for (i in seq(2, m - 1, 2)) w[i] <- 4 * (z[i + 1] - z[i - 1]) / 6
  list(z = z, w = w)
}

# ------------------------------------------------------------
# 2. h_k 递推与越界概率
# ------------------------------------------------------------
h_rec <- function(a, b, I, theta, r = 16) {
  K <- length(I); dI <- c(I[1], diff(I))
  G <- vector("list", K); H <- vector("list", K)
  G[[1]] <- make_grid(theta * sqrt(I[1]), r, a[1], b[1])
  H[[1]] <- G[[1]]$w * phi(G[[1]]$z - theta * sqrt(I[1]))
  if (K >= 2) for (k in 2:K) {
    G[[k]] <- make_grid(theta * sqrt(I[k]), r, a[k], b[k])
    fk <- outer(G[[k]]$z * sqrt(I[k]), G[[k - 1]]$z * sqrt(I[k - 1]),
                function(x, y) sqrt(I[k] / dI[k]) *
                  phi((x - y - theta * dI[k]) / sqrt(dI[k])))
    H[[k]] <- as.vector(fk %*% H[[k - 1]]) * G[[k]]$w
  }
  list(G = G, H = H, dI = dI)
}

calc <- function(a, b, I, theta, r = 16) {
  K <- length(I); dI <- c(I[1], diff(I)); rec <- h_rec(a, b, I, theta, r)
  psi <- xi <- numeric(K)
  psi[1] <- 1 - Phi(b[1] - theta * sqrt(I[1]))
  xi[1]  <- Phi(a[1] - theta * sqrt(I[1]))
  if (K >= 2) for (k in 2:K) {
    z <- rec$G[[k - 1]]$z
    psi[k] <- sum(rec$H[[k - 1]] *
                    Phi((z * sqrt(I[k - 1]) + theta * dI[k] - b[k] * sqrt(I[k])) / sqrt(dI[k])))
    xi[k]  <- sum(rec$H[[k - 1]] *
                    (1 - Phi((z * sqrt(I[k - 1]) + theta * dI[k] - a[k] * sqrt(I[k])) / sqrt(dI[k]))))
  }
  EI <- sum((psi + xi)[1:(K - 1)] * I[1:(K - 1)]) +
    (1 - sum((psi + xi)[1:(K - 1)])) * I[K]
  list(psi = psi, xi = xi, typeI = sum(psi + xi), power = sum(psi), EI = EI, rec = rec)
}

# ------------------------------------------------------------
# 3. 误差消耗边界：给定信息序列 I 与累计消耗函数 sf
# ------------------------------------------------------------
spend_bounds <- function(I, Imax, sf, r = 16) {
  K <- length(I); tt <- I / Imax; inc <- diff(c(0, sf(tt))); bb <- numeric(K)
  for (k in 1:K) {
    if (k == 1) {
      bb[1] <- uniroot(function(cc) 1 - pnorm(cc) - inc[1] / 2, c(0, 10))$root
    } else {
      rec <- h_rec(-bb[1:(k - 1)], bb[1:(k - 1)], I[1:(k - 1)], 0, r)
      z <- rec$G[[k - 1]]$z
      bb[k] <- uniroot(function(cc) {
        sum(rec$H[[k - 1]] * pnorm((z * sqrt(I[k - 1]) - cc * sqrt(I[k])) /
                                     sqrt(I[k] - I[k - 1]))) - inc[k] / 2
      }, c(0, 10))$root
    }
  }
  list(b = bb, inc = inc, I = I)
}

sf_obf <- function(t, alpha = 0.05) 2 - 2 * pnorm(qnorm(1 - alpha / 2) / sqrt(t))
sf_poc <- function(t, alpha = 0.05) alpha * log(1 + (exp(1) - 1) * t)

# ------------------------------------------------------------
# 4. 阶段式 P 值、置信区间、MLE 偏倚
# ------------------------------------------------------------
pval_upper <- function(zstar, kstar, a, b, I, theta = 0, r = 16) {
  if (kstar == 1) return(1 - Phi(zstar - theta * sqrt(I[1])))
  rec <- h_rec(a[1:(kstar - 1)], b[1:(kstar - 1)], I[1:(kstar - 1)], theta, r)
  z <- rec$G[[kstar - 1]]$z; dIk <- I[kstar] - I[kstar - 1]
  p <- sum(rec$H[[kstar - 1]] *
             Phi((z * sqrt(I[kstar - 1]) + theta * dIk - zstar * sqrt(I[kstar])) / sqrt(dIk)))
  for (j in 1:(kstar - 1)) {
    if (j == 1) {
      p <- p + (1 - Phi(b[1] - theta * sqrt(I[1])))
    } else {
      rj <- h_rec(a[1:(j - 1)], b[1:(j - 1)], I[1:(j - 1)], theta, r)
      zz <- rj$G[[j - 1]]$z
      p <- p + sum(rj$H[[j - 1]] *
                     Phi((zz * sqrt(I[j - 1]) + theta * (I[j] - I[j - 1]) - b[j] * sqrt(I[j])) /
                           sqrt(I[j] - I[j - 1])))
    }
  }
  p
}

pval_lower <- function(zstar, kstar, a, b, I, theta = 0, r = 16) {
  if (kstar == 1) return(Phi(zstar - theta * sqrt(I[1])))
  rec <- h_rec(a[1:(kstar - 1)], b[1:(kstar - 1)], I[1:(kstar - 1)], theta, r)
  z <- rec$G[[kstar - 1]]$z; dIk <- I[kstar] - I[kstar - 1]
  p <- sum(rec$H[[kstar - 1]] *
             (1 - Phi((z * sqrt(I[kstar - 1]) + theta * dIk - zstar * sqrt(I[kstar])) / sqrt(dIk))))
  for (j in 1:(kstar - 1)) {
    if (j == 1) {
      p <- p + Phi(a[1] - theta * sqrt(I[1]))
    } else {
      rj <- h_rec(a[1:(j - 1)], b[1:(j - 1)], I[1:(j - 1)], theta, r)
      zz <- rj$G[[j - 1]]$z
      p <- p + sum(rj$H[[j - 1]] *
                     (1 - Phi((zz * sqrt(I[j - 1]) + theta * (I[j] - I[j - 1]) - a[j] * sqrt(I[j])) /
                                sqrt(I[j] - I[j - 1]))))
    }
  }
  p
}

ci_stagewise <- function(zstar, kstar, a, b, I, alpha = 0.05, r = 16) {
  fL <- function(th) pval_upper(zstar, kstar, a, b, I, th, r) - alpha / 2
  fU <- function(th) pval_lower(zstar, kstar, a, b, I, th, r) - alpha / 2
  c(uniroot(fL, c(-10, 10))$root, uniroot(fU, c(-10, 10))$root)
}

mle_bias <- function(a, b, I, theta, r = 16) {
  K <- length(I); dI <- c(I[1], diff(I)); rec <- h_rec(a, b, I, theta, r)
  val <- 0
  for (k in 1:K) {
    if (k == 1) {
      m <- theta * I[1]; s <- sqrt(I[1]); Ikk <- I[1]
      lo <- m / Ikk * Phi(a[1] - theta * sqrt(I[1])) - s / Ikk * phi(a[1] - theta * sqrt(I[1]))
      up <- m / Ikk * (1 - Phi(b[1] - theta * sqrt(I[1]))) + s / Ikk * phi(b[1] - theta * sqrt(I[1]))
    } else {
      z <- rec$G[[k - 1]]$z; h <- rec$H[[k - 1]]
      m <- z * sqrt(I[k - 1]) + theta * dI[k]; s <- sqrt(dI[k]); Ikk <- I[k]
      ua <- (a[k] * sqrt(I[k]) - m) / s; ub <- (b[k] * sqrt(I[k]) - m) / s
      lo <- sum(h * (m / Ikk * pnorm(ua) - s / Ikk * phi(ua)))
      up <- sum(h * (m / Ikk * (1 - pnorm(ub)) + s / Ikk * phi(ub)))
    }
    val <- val + lo + up
    if (k == K) val <- val + sum(rec$H[[K]] * rec$G[[K]]$z / sqrt(I[K]))
  }
  val - theta
}

# ------------------------------------------------------------
# 5. 似然比重加权 (31.13)
# ------------------------------------------------------------
reweight <- function(theta1, theta2, a, b, I, r = 16) {
  K <- length(I); dI <- c(I[1], diff(I)); rec <- h_rec(a, b, I, theta1, r)
  psi <- xi <- numeric(K)
  psi[1] <- 1 - Phi(b[1] - theta2 * sqrt(I[1]))
  xi[1]  <- Phi(a[1] - theta2 * sqrt(I[1]))
  for (k in 2:K) {
    z <- rec$G[[k - 1]]$z
    l <- exp((theta2 - theta1) * z * sqrt(I[k - 1]) -
               (theta2^2 - theta1^2) * I[k - 1] / 2)
    psi[k] <- sum(rec$H[[k - 1]] * l *
                    Phi((z * sqrt(I[k - 1]) + theta2 * dI[k] - b[k] * sqrt(I[k])) / sqrt(dI[k])))
    xi[k]  <- sum(rec$H[[k - 1]] * l *
                    (1 - Phi((z * sqrt(I[k - 1]) + theta2 * dI[k] - a[k] * sqrt(I[k])) / sqrt(dI[k]))))
  }
  c(power = sum(psi), typeI = sum(psi + xi))
}

# ============================================================
# 计算
# ============================================================
alpha <- 0.05
K <- 5
If <- (qnorm(0.975) + qnorm(0.9))^2          # 10.5074
Imax_poc <- 1.207 * If
Imax_obf <- 1.026 * If
Ieq_poc <- (1:K) / K * Imax_poc
Ieq_obf <- (1:K) / K * Imax_obf
b_poc <- rep(2.4132, K)
b_obf <- c(4.5617, 3.2258, 2.6340, 2.2807, 2.0401)

cat("== 网格与积分精度 ==\n")
for (r in c(4, 8, 16, 32)) {
  g <- make_grid(0, r)
  cat(sprintf("r=%2d  m=%3d  sum(w)=%.6f  ∫φ=%.10f\n",
              r, length(g$z), sum(g$w), sum(g$w * phi(g$z))))
}

cat("\n== 收敛性（Pocock, K=5）==\n")
for (r in c(8, 16, 32)) {
  cat(sprintf("r=%2d  typeI=%.8f  power=%.8f\n", r,
              calc(-b_poc, b_poc, Ieq_poc, 0, r)$typeI,
              calc(-b_poc, b_poc, Ieq_poc, 1, r)$power))
}

cat("\n== 两个标准设计 ==\n")
poc0 <- calc(-b_poc, b_poc, Ieq_poc, 0)
poc1 <- calc(-b_poc, b_poc, Ieq_poc, 1)
obf0 <- calc(-b_obf, b_obf, Ieq_obf, 0)
obf1 <- calc(-b_obf, b_obf, Ieq_obf, 1)
cat(sprintf("Pocock: typeI=%.6f power=%.6f EI(0)=%.4f EI(1)=%.4f\n",
            poc0$typeI, poc1$power, poc0$EI, poc1$EI))
cat(sprintf("OBF:    typeI=%.6f power=%.6f EI(0)=%.4f EI(1)=%.4f\n",
            obf0$typeI, obf1$power, obf0$EI, obf1$EI))
cat("Pocock psi(0):", sprintf("%.6f", poc0$psi), "\n")
cat("OBF psi(0):   ", sprintf("%.6f", obf0$psi), "\n")

cat("\n== Wang-Tsiatis 常数 C_WT(K, alpha, Delta) ==\n")
wt <- expand.grid(K = c(2, 3, 5, 10), Delta = c(0, 0.25, 0.5))
wt$C <- NA
for (i in 1:nrow(wt)) {
  Kk <- wt$K[i]; D <- wt$Delta[i]; Ik <- (1:Kk) / Kk * If
  bf <- function(cc) cc * (1:Kk / Kk)^(D - 0.5)
  wt$C[i] <- uniroot(function(cc) calc(-bf(cc), bf(cc), Ik, 0)$typeI - alpha,
                     c(1.5, 4.5))$root
}
print(wt, row.names = FALSE, digits = 4)

cat("\n== 错误消耗边界 ==\n")
Iuneq <- c(0.40, 0.55, 0.70, 0.85, 1.00) * Imax_obf
sp_eq_obf <- spend_bounds(Ieq_obf, Imax_obf, sf_obf)
sp_eq_poc <- spend_bounds(Ieq_poc, Imax_poc, sf_poc)
sp_un_obf <- spend_bounds(Iuneq, Imax_obf, sf_obf)
sp_un_poc <- spend_bounds(Iuneq, Imax_obf, sf_poc)
cat("等距 OBF 消耗边界:", sprintf("%.4f", sp_eq_obf$b), "\n")
cat("等距 Pocock 消耗边界:", sprintf("%.4f", sp_eq_poc$b), "\n")
cat("不等距 OBF 消耗边界:", sprintf("%.4f", sp_un_obf$b), "\n")
cat("不等距 Pocock 消耗边界:", sprintf("%.4f", sp_un_poc$b), "\n")
cat(sprintf("等距 OBF 实际 typeI=%.6f\n", calc(-sp_eq_obf$b, sp_eq_obf$b, Ieq_obf, 0)$typeI))
cat(sprintf("等距 Pocock 实际 typeI=%.6f\n", calc(-sp_eq_poc$b, sp_eq_poc$b, Ieq_poc, 0)$typeI))
cat(sprintf("不等距 OBF 实际 typeI=%.6f\n", calc(-sp_un_obf$b, sp_un_obf$b, Iuneq, 0)$typeI))
cat(sprintf("不等距 Pocock 实际 typeI=%.6f\n", calc(-sp_un_poc$b, sp_un_poc$b, Iuneq, 0)$typeI))
cat(sprintf("把经典 OBF 边界用于不等距信息 typeI=%.6f\n",
            calc(-b_obf, b_obf, Iuneq, 0)$typeI))

cat("\n== 停止后的推断（OBF, k*=3, z*=2.8）==\n")
kstar <- 3; zstar <- 2.8
p_up <- pval_upper(zstar, kstar, -b_obf, b_obf, Ieq_obf, 0)
ci <- ci_stagewise(zstar, kstar, -b_obf, b_obf, Ieq_obf)
mle <- zstar / sqrt(Ieq_obf[kstar])
bc <- uniroot(function(th) th - (mle - mle_bias(-b_obf, b_obf, Ieq_obf, th)),
              c(0, 2))$root
cat(sprintf("P(上侧)=%.6f  MLE=%.4f  bias(MLE)=%.4f  偏差校正=%.4f\n",
            p_up, mle, mle_bias(-b_obf, b_obf, Ieq_obf, mle), bc))
cat(sprintf("95%% 阶段式 CI=(%.4f, %.4f)\n", ci[1], ci[2]))

cat("\n== 似然比重加权 (31.13) ==\n")
th2 <- seq(-1, 2, by = 0.1)
rw_err <- numeric(0)
for (t1 in c(0, 0.5, 1)) {
  pw <- sapply(th2, function(t2) reweight(t1, t2, -b_obf, b_obf, Ieq_obf)["power"])
  pw0 <- sapply(th2, function(t2) calc(-b_obf, b_obf, Ieq_obf, t2)$power)
  cat(sprintf("theta1=%.1f  max|diff|=%.2e  at theta2=%.1f\n",
              t1, max(abs(pw - pw0)), th2[which.max(abs(pw - pw0))]))
  rw_err <- c(rw_err, max(abs(pw - pw0)))
}

cat("\n== 计算量量级（m=100）==\n")
for (J in 1:6) cat(sprintf("J=%d  m^(2J)=%.1e  log10=%.1f\n", J, 100^(2 * J), 2 * J * 2))
for (Kk in 2:4) cat(sprintf("MAMS K=%d  m^(K+2)=%.1e\n", Kk, 100^(Kk + 2)))

# ============================================================
# 导出 CSV 与 JSON
# ============================================================
dir.create("data", showWarnings = FALSE)
write.csv(data.frame(K = wt$K, Delta = wt$Delta, C = wt$C),
          "data/ch31-wt.csv", row.names = FALSE)
write.csv(data.frame(stage = 1:K,
                     pocock_b = b_poc, obf_b = b_obf,
                     obf_spend_eq = sp_eq_obf$b,
                     obf_spend_uneq = sp_un_obf$b),
          "data/ch31-boundaries.csv", row.names = FALSE)
write.csv(data.frame(theta = th2,
                     direct = sapply(th2, function(t2) calc(-b_obf, b_obf, Ieq_obf, t2)$power),
                     rw0 = sapply(th2, function(t2) reweight(0, t2, -b_obf, b_obf, Ieq_obf)["power"]),
                     rw05 = sapply(th2, function(t2) reweight(0.5, t2, -b_obf, b_obf, Ieq_obf)["power"])),
          "data/ch31-reweight.csv", row.names = FALSE)

# 子密度：每个 theta、每个设计、每个阶段的 z 与 g
subdens <- list(theta = c(0, 0.5, 1), pocock = list(), obf = list())
for (ti in seq_along(subdens$theta)) {
  th <- subdens$theta[ti]
  subdens$pocock[[ti]] <- list(); subdens$obf[[ti]] <- list()
  for (design in c("pocock", "obf")) {
    bb <- if (design == "pocock") b_poc else b_obf
    II <- if (design == "pocock") Ieq_poc else Ieq_obf
    rec <- h_rec(-bb, bb, II, th)
    for (k in 1:K) {
      idx <- seq(1, length(rec$G[[k]]$z), by = 2)
      gk <- rec$H[[k]][idx] / rec$G[[k]]$w[idx]
      subdens[[design]][[ti]][[k]] <- list(z = round(rec$G[[k]]$z[idx], 4),
                                           g = round(gk, 6))
    }
  }
}

# 运行特性随 theta
th_grid <- seq(-0.5, 2, by = 0.1)
oc <- list(theta = th_grid, pocock = list(psi = list(), xi = list()),
           obf = list(psi = list(), xi = list()))
for (design in c("pocock", "obf")) {
  bb <- if (design == "pocock") b_poc else b_obf
  II <- if (design == "pocock") Ieq_poc else Ieq_obf
  for (ti in seq_along(th_grid)) {
    rr <- calc(-bb, bb, II, th_grid[ti])
    oc[[design]]$psi[[ti]] <- round(rr$psi, 6)
    oc[[design]]$xi[[ti]]  <- round(rr$xi, 6)
  }
}

# 消耗边界与累计错误
cum_sp <- function(b, I) {
  rr <- calc(-b, b, I, 0)
  cumsum(rr$psi + rr$xi)
}

js <- c(
  "/* 由 code/chapter-31.R 生成；2026-11-05；数值复算，非原书数据 */",
  "window.CH31 = {",
  sprintf("  alpha: %.4f, K: %d, If: %.4f,", alpha, K, If),
  sprintf("  pocock: {b: %.4f, typeI: %.6f, power: %.6f, EI0: %.4f, EI1: %.4f},",
          b_poc[1], poc0$typeI, poc1$power, poc0$EI, poc1$EI),
  sprintf("  obf: {b: %s, typeI: %.6f, power: %.6f, EI0: %.4f, EI1: %.4f},",
          jsonlite::toJSON(round(b_obf, 4)), obf0$typeI, obf1$power, obf0$EI, obf1$EI),
  sprintf("  wt: %s,", jsonlite::toJSON(wt, auto_unbox = TRUE, digits = 6)),
  sprintf("  subdens: %s,", jsonlite::toJSON(subdens, auto_unbox = TRUE, digits = 6)),
  sprintf("  oc: %s,", jsonlite::toJSON(oc, auto_unbox = TRUE, digits = 6)),
  sprintf("  spend: %s,", jsonlite::toJSON(list(
    equal = list(t = (1:K) / K,
                 obf = list(b = round(sp_eq_obf$b, 4), cum = round(cum_sp(sp_eq_obf$b, Ieq_obf), 6)),
                 pocock = list(b = round(sp_eq_poc$b, 4), cum = round(cum_sp(sp_eq_poc$b, Ieq_poc), 6)),
                 classic_obf = list(b = b_obf, cum = round(cum_sp(b_obf, Ieq_obf), 6))),
    unequal = list(t = Iuneq / Imax_obf,
                   obf = list(b = round(sp_un_obf$b, 4), cum = round(cum_sp(sp_un_obf$b, Iuneq), 6)),
                   pocock = list(b = round(sp_un_poc$b, 4), cum = round(cum_sp(sp_un_poc$b, Iuneq), 6)),
                   classic_obf = list(b = b_obf, cum = round(cum_sp(b_obf, Iuneq), 6)))
  ), auto_unbox = TRUE, digits = 6)),
  sprintf("  example: %s,", jsonlite::toJSON(list(
    k = kstar, z = zstar, p = p_up, mle = mle, bc = bc,
    ci = ci, bias = mle_bias(-b_obf, b_obf, Ieq_obf, mle)
  ), auto_unbox = TRUE, digits = 6)),
  sprintf("  reweight: %s", jsonlite::toJSON(list(
    theta = th2,
    direct = round(sapply(th2, function(t2) calc(-b_obf, b_obf, Ieq_obf, t2)$power), 9),
    rw0 = round(sapply(th2, function(t2) reweight(0, t2, -b_obf, b_obf, Ieq_obf)["power"]), 9),
    rw05 = round(sapply(th2, function(t2) reweight(0.5, t2, -b_obf, b_obf, Ieq_obf)["power"]), 9),
    rw1 = round(sapply(th2, function(t2) reweight(1, t2, -b_obf, b_obf, Ieq_obf)["power"]), 9)
  ), auto_unbox = TRUE, digits = 10)),
  "};"
)
writeLines(js, "assets/ch31-data.js")
cat("\n已写出 data/ch31-wt.csv、ch31-boundaries.csv、ch31-reweight.csv 与 assets/ch31-data.js\n")
