# 第 8 章复算：错误消耗与信息监查
# 运行环境：R 4.6.0（2026-11-04 实际运行）
# 方法：B 尺度上的 Armitage 递归（次密度积分），不使用模拟。

simpson_w <- function(x) {
  n <- length(x); h <- (x[n] - x[1]) / (n - 1)
  w <- rep(1, n)
  w[seq(2, n - 1, 2)] <- 4
  w[seq(3, n - 2, 2)] <- 2
  w * h / 3
}

spend <- function(t, alpha, rho) pmin(alpha * t^rho, alpha)

# 双侧：给定信息分数 t 与消耗函数 f，依次解 c_k（Z 尺度）
solve_cs <- function(t, alpha, f, n = 801, t_info = NULL) {
  K <- length(t); cs <- numeric(K)
  if (is.null(t_info)) t_info <- t
  x <- dens <- NULL; mass <- NULL
  for (k in seq_len(K)) {
    pik <- f(t[k]) - f(if (k == 1) 0 else t[k - 1])
    if (k == 1) {
      cs[1] <- qnorm(1 - pik / 2)
      x <- seq(-cs[1] * sqrt(t_info[1]), cs[1] * sqrt(t_info[1]), length = n)
      dens <- dnorm(x / sqrt(t_info[1])) / sqrt(t_info[1])
      mass <- sum(simpson_w(x) * dens)
    } else {
      w <- simpson_w(x); dt <- t_info[k] - t_info[k - 1]; s <- sqrt(dt)
      mfun <- function(cc) {
        y <- seq(-cc * sqrt(t_info[k]), cc * sqrt(t_info[k]), length = n)
        M <- dnorm(outer(y, x, "-") / s) / s
        fy <- as.vector(M %*% (dens * w))
        sum(simpson_w(y) * fy)
      }
      target <- mass - pik
      cs[k] <- uniroot(function(cc) mfun(cc) - target, c(0, 9), tol = 1e-10)$root
      y <- seq(-cs[k] * sqrt(t_info[k]), cs[k] * sqrt(t_info[k]), length = n)
      M <- dnorm(outer(y, x, "-") / s) / s
      dens <- as.vector(M %*% (dens * w))
      x <- y; mass <- sum(simpson_w(y) * dens)
    }
  }
  cs
}

# 给定 Z 边界，计算总拒绝概率
power_cs <- function(cs, t, drift, n = 801) {
  K <- length(t); total <- 0
  x <- dens <- NULL; mass <- NULL
  for (k in seq_len(K)) {
    if (k == 1) {
      x <- seq(-cs[1] * sqrt(t[1]), cs[1] * sqrt(t[1]), length = n)
      dens <- dnorm((x - drift * t[1]) / sqrt(t[1])) / sqrt(t[1])
      mass <- sum(simpson_w(x) * dens)
      total <- total + (1 - mass)
    } else {
      w <- simpson_w(x); dt <- t[k] - t[k - 1]; s <- sqrt(dt); mu <- drift * dt
      y <- seq(-cs[k] * sqrt(t[k]), cs[k] * sqrt(t[k]), length = n)
      M <- dnorm(outer(y, x, "-") - mu, sd = s)
      fy <- as.vector(M %*% (dens * w))
      mass_new <- sum(simpson_w(y) * fy)
      total <- total + (mass - mass_new)
      x <- y; dens <- fy; mass <- mass_new
    }
  }
  total
}

# 双侧 R_LD：delta=1, If2=(z_{alpha/2}+z_beta)^2
r_ld <- function(K, alpha, beta, rho, n = 801) {
  t <- seq_len(K) / K
  cs <- solve_cs(t, alpha, function(x) spend(x, alpha, rho), n)
  If2 <- (qnorm(1 - alpha / 2) + qnorm(1 - beta))^2
  root <- uniroot(function(Imax) power_cs(cs, t, sqrt(Imax), n) - (1 - beta),
                  c(If2 * 0.9, If2 * 2), tol = 1e-8)$root
  c(R = root / If2, c1 = cs[1], cK = cs[K])
}

# 单侧：给定 t、drift = delta*sqrt(Imax)，解 (a_k,b_k)（B 尺度）
# final_meet=TRUE 时最后一次令 a_K=b_K。
solve_one <- function(t, alpha, beta, rho, drift, final_meet = TRUE, n = 801) {
  K <- length(t); a <- b <- numeric(K)
  x <- d0 <- d1 <- NULL; m0 <- m1 <- NULL
  for (k in seq_len(K)) {
    p1 <- spend(t[k], alpha, rho) - spend(if (k == 1) 0 else t[k - 1], alpha, rho)
    p2 <- spend(t[k], beta, rho) - spend(if (k == 1) 0 else t[k - 1], beta, rho)
    if (k == 1) {
      b[1] <- qnorm(1 - p1) * sqrt(t[1])
      a[1] <- drift * t[1] + sqrt(t[1]) * qnorm(p2)
      x <- seq(a[1], b[1], length = n)
      d0 <- dnorm(x / sqrt(t[1])) / sqrt(t[1])
      d1 <- dnorm((x - drift * t[1]) / sqrt(t[1])) / sqrt(t[1])
      w <- simpson_w(x); m0 <- sum(w * d0); m1 <- sum(w * d1)
    } else {
      w <- simpson_w(x); dt <- t[k] - t[k - 1]; s <- sqrt(dt); mu <- drift * dt
      bfun <- function(bb) {
        y <- seq(bb, bb + 9 * s, length = n)
        M <- dnorm(outer(y, x, "-") / s) / s
        fy <- as.vector(M %*% (d0 * w))
        sum(simpson_w(y) * fy)
      }
      if (bfun(0) < p1) {
        b[k] <- 0
      } else {
        b[k] <- uniroot(function(bb) bfun(bb) - p1, c(0, 9), tol = 1e-10)$root
      }
      if (k == K && final_meet) {
        a[k] <- b[k]
      } else {
        afun <- function(aa) {
          y <- seq(aa - 9 * s, aa, length = n)
          M <- dnorm(outer(y, x, "-") - mu, sd = s)
          fy <- as.vector(M %*% (d1 * w))
          sum(simpson_w(y) * fy)
        }
        if (afun(b[k]) < p2) {
          a[k] <- b[k]
        } else {
          a[k] <- uniroot(function(aa) afun(aa) - p2, c(-30, b[k]), tol = 1e-10)$root
        }
      }
      if (a[k] >= b[k]) { a[k] <- b[k]; x <- b[k]; d0 <- d1 <- 0
      } else {
        y <- seq(a[k], b[k], length = n)
        M0 <- dnorm(outer(y, x, "-") / s) / s
        M1 <- dnorm(outer(y, x, "-") - mu, sd = s)
        d0 <- as.vector(M0 %*% (d0 * w)); d1 <- as.vector(M1 %*% (d1 * w))
        x <- y; w <- simpson_w(x); m0 <- sum(w * d0); m1 <- sum(w * d1)
      }
    }
  }
  list(a = a / sqrt(t), b = b / sqrt(t))  # 转回 Z 尺度
}

# 给定 Z 边界，计算单侧功效
power_one <- function(bnd, t, drift, n = 801) {
  K <- length(t); total <- 0
  x <- d <- NULL; mass <- NULL
  for (k in seq_len(K)) {
    if (k == 1) {
      x <- seq(-8, 8, length = n)
      d <- dnorm((x - drift * t[1]) / sqrt(t[1])) / sqrt(t[1])
      total <- total + (1 - pnorm(bnd$b[1], mean = drift * t[1] / sqrt(t[1])))
      # 上面用 Z 尺度；B 尺度的均值是 drift*t，标准化后为 drift*t/sqrt(t)
    } else {
      # 直接在 Z 尺度递推：Z_k | Z_{k-1}=z 的均值与方差
      # 用 B 尺度更稳；重写为 B 尺度
    }
  }
  # 简化：用 B 尺度重新积分
  total <- 0; x <- d <- NULL
  for (k in seq_len(K)) {
    if (k == 1) {
      lo <- bnd$a[1] * sqrt(t[1]); hi <- bnd$b[1] * sqrt(t[1])
      x <- seq(lo, hi, length = n)
      d <- dnorm((x - drift * t[1]) / sqrt(t[1])) / sqrt(t[1])
      total <- total + (1 - pnorm(hi, mean = drift * t[1], sd = sqrt(t[1])))
      w <- simpson_w(x)
    } else {
      w <- simpson_w(x); dt <- t[k] - t[k - 1]; s <- sqrt(dt); mu <- drift * dt
      lo <- bnd$a[k] * sqrt(t[k]); hi <- bnd$b[k] * sqrt(t[k])
      y <- seq(lo, hi, length = n)
      M <- dnorm(outer(y, x, "-") - mu, sd = s)
      fy <- as.vector(M %*% (d * w))
      # 上尾：从 hi 到 hi+9s
      yu <- seq(hi, hi + 9 * s, length = n)
      Mu <- dnorm(outer(yu, x, "-") - mu, sd = s)
      fu <- as.vector(Mu %*% (d * w))
      total <- total + sum(simpson_w(yu) * fu)
      x <- y; d <- fy
    }
  }
  total
}

cat("===== 1. 表 8.1：双侧 R_LD 抽查 =====\n")
book_ld <- data.frame(K = c(2,5,10,2,5,10), beta = c(.2,.2,.2,.1,.1,.1),
                      R = c(1.028,1.063,1.081,1.025,1.058,1.075))
for (i in seq_len(nrow(book_ld))) {
  x <- r_ld(book_ld$K[i], .05, book_ld$beta[i], 2)
  cat(sprintf("K=%2d power=%.1f rho=2 | R %.4f (书 %.3f), c1 %.3f, cK %.3f\n",
              book_ld$K[i], 1 - book_ld$beta[i], x["R"], book_ld$R[i], x["c1"], x["cK"]))
}
cat(sprintf("rho=1, K=5: R %.4f (书 1.136)\n", r_ld(5,.05,.1,1)["R"]))
cat(sprintf("rho=3, K=5: R %.4f (书 1.030)\n", r_ld(5,.05,.1,3)["R"]))

cat("\n===== 2. 例 1：K=10, rho=2, power .9 =====\n")
t10 <- (1:10)/10
cs10 <- solve_cs(t10, .05, function(x) spend(x, .05, 2))
cat("c =", paste(sprintf("%.3f", cs10), collapse = ", "), "\n")
If2 <- (qnorm(.975) + qnorm(.9))^2
cat(sprintf("If2=%.2f  Imax=1.075*If2=%.2f  n/arm=%.1f -> 91\n", If2, 1.075*If2, 1.075*If2*8))

cat("\n===== 3. 单侧：表 8.6 的 R 值下边界与功效 =====\n")
If1 <- (qnorm(.975) + qnorm(.9))^2
for (K in c(4,5)) {
  for (rr in c(2,3)) {
    Rbook <- if (rr == 2) c(1.089,1.100)[match(K,c(4,5))] else c(1.042,1.049)[match(K,c(4,5))]
    bnd <- solve_one((1:K)/K, .025, .1, rr, sqrt(Rbook*If1), TRUE, 801)
    cat(sprintf("K=%d rho=%d R=%.3f | a=(%s) b=(%s)\n", K, rr, Rbook,
                paste(sprintf("%.2f", bnd$a), collapse=","),
                paste(sprintf("%.2f", bnd$b), collapse=",")))
  }
}

cat("\n===== 4. 例 2：t 检验的观测边界 =====\n")
nobs <- c(10,21,31,40); s2 <- c(4.5,4.4,4.1,4.6)
Ihat <- nobs/(2*s2); t2 <- Ihat/11.30
cs2 <- solve_cs(t2, .05, function(x) spend(x, .05, 2))
cat("t =", paste(sprintf("%.3f", t2), collapse=", "), "\n")
cat("c =", paste(sprintf("%.2f", cs2), collapse=", "), "\n")
cat("书 c = 3.49, 3.11, 2.87, 2.86\n")

cat("\n===== 5. BHAT：日历时间消耗 =====\n")
Tk <- c(11,16,21,28,34,40)
csB <- solve_cs(Tk/48, .05, function(x) .05*pmin(x,1), 801, t_info = c(56,77,126,177,247,318)/318)
cat("c =", paste(sprintf("%.2f", csB), collapse=", "), "\n")
cat("书 c = 2.53, 2.59, 2.63, 2.50, 2.51, 2.47\n")

cat("\n===== 6. 例 3：二分类的 Z 与信息分数 =====\n")
nA <- c(310,612,955); nB <- c(306,602,950); yA <- c(73,152,240); yB <- c(70,147,232)
pA <- yA/nA; pB <- yB/nB; theta <- pA-pB
se <- sqrt(pA*(1-pA)/nA + pB*(1-pB)/nB)
cat("theta =", sprintf("%.4f", theta), "\n")
cat("Z =", sprintf("%.3f", theta/se), "\n")
cat("Ihat =", sprintf("%.1f", 1/se^2), " t =", sprintf("%.3f", (1/se^2)/4409.9), "\n")
bnd3 <- solve_one((1/se^2)/4409.9, .025, .1, 3, .05*sqrt(4409.9), FALSE, 801)
cat("观测边界 a =", paste(sprintf("%.3f", bnd3$a), collapse=","), "\n")
cat("观测边界 b =", paste(sprintf("%.3f", bnd3$b), collapse=","), "\n")
cat("书 表 8.15: a = -1.704, -0.577, 0.417; b = 3.556, 3.048, 2.636\n")

cat("\n===== 7. 例 6：生存设计 =====\n")
If1s <- (qnorm(.975) + qnorm(.9))^2 / log(1.25)^2
cat(sprintf("If1=%.1f  Imax=1.089*If1=%.1f  events=%.0f  person-months=%.0f\n",
            If1s, 1.089*If1s, 4*1.089*If1s, 4*1.089*If1s/0.00135))
