#!/usr/bin/env Rscript
# ============================================================================
# chapter-03.R —— 第 3 章《各阶段规模不同的设计》复算
#
# 教学实现，不是原书代码。
#   - 任意信息分数 t_k 的相关矩阵 Corr(Z_i,Z_j)=sqrt(t_i/t_j)（i<j）；
#   - 多维矩形概率用 mvtnorm::pmvnorm(Miwa(steps=128))；
#   - 不产生受试者级数据；所有数值为公式复算。
#
# 对应原书：第 3 章（EPUB 目录章起点印刷页 79；未用 PDF 复核）。
# 运行：Rscript chapter-03.R
# ============================================================================

cat("=====================================================================\n")
cat(" chapter-03.R  第 3 章 各阶段规模不同的设计  复算脚本\n")
cat(" 教学实现，不是原书代码；无模拟数据\n")
cat("=====================================================================\n\n")

suppressPackageStartupMessages(library(mvtnorm))
cat("== 0. 环境 ==\n")
cat(R.version.string, "\n")
cat("mvtnorm", as.character(packageVersion("mvtnorm")), "\n")
cat("rpact / gsDesign 未安装：全部用 base R + mvtnorm 手写\n\n")

# ---------------------------------------------------------------------------
# 工具函数
# ---------------------------------------------------------------------------

corr_t <- function(t) {
  K <- length(t)
  outer(1:K, 1:K, function(i, j) sqrt(pmin(t[i], t[j]) / pmax(t[i], t[j])))
}

# P(所有 |Z_k| < u_k) 与 P(所有 Z_k < u_k)，Z ~ N(mean, corr_t(t))
prob_inside2 <- function(u, t, mean = rep(0, length(t))) {
  if (length(t) == 1) return(pnorm(u, mean = mean) - pnorm(-u, mean = mean))
  suppressWarnings(as.numeric(mvtnorm::pmvnorm(lower = -u, upper = u, mean = mean,
                              corr = corr_t(t), algorithm = mvtnorm::Miwa(steps = 128))))
}
prob_inside1 <- function(u, t, mean = rep(0, length(t))) {
  if (length(t) == 1) return(pnorm(u, mean = mean))
  suppressWarnings(as.numeric(mvtnorm::pmvnorm(lower = rep(-Inf, length(t)), upper = u, mean = mean,
                              corr = corr_t(t), algorithm = mvtnorm::Miwa(steps = 128))))
}

# 各阶段首次越界概率（双侧 / 单侧）
exit2 <- function(u, t, mean = rep(0, length(t))) {
  K <- length(u); out <- numeric(K); prev <- 1
  for (k in 1:K) {
    cur <- prob_inside2(u[1:k], t[1:k], mean[1:k])
    out[k] <- prev - cur; prev <- cur
  }
  out
}
exit1 <- function(u, t, mean = rep(0, length(t))) {
  K <- length(u); out <- numeric(K); prev <- 1
  for (k in 1:K) {
    cur <- prob_inside1(u[1:k], t[1:k], mean[1:k])
    out[k] <- prev - cur; prev <- cur
  }
  out
}

# 在继续域 (u0,u1) 内的首次下/上越界概率（用于 alpha/beta 消耗）
exit_at_lower <- function(k, u0, u1, t, mean = rep(0, length(t))) {
  if (k == 1) return(pnorm(u0[1], mean = mean[1]))
  lower <- c(u0[1:(k-1)], -Inf); upper <- c(u1[1:(k-1)], u0[k])
  suppressWarnings(as.numeric(mvtnorm::pmvnorm(lower = lower, upper = upper, mean = mean[1:k],
                              corr = corr_t(t[1:k]), algorithm = mvtnorm::Miwa(steps = 128))))
}
exit_at_upper <- function(k, u0, u1, t, mean = rep(0, length(t))) {
  if (k == 1) return(1 - pnorm(u1[1], mean = mean[1]))
  lower <- c(u0[1:(k-1)], u1[k]); upper <- c(u1[1:(k-1)], Inf)
  suppressWarnings(as.numeric(mvtnorm::pmvnorm(lower = lower, upper = upper, mean = mean[1:k],
                              corr = corr_t(t[1:k]), algorithm = mvtnorm::Miwa(steps = 128))))
}
cum_lower <- function(u0, u1, t, mean = rep(0, length(t))) {
  sapply(seq_along(t), function(k) sum(sapply(1:k, function(j) exit_at_lower(j, u0, u1, t, mean))))
}
cum_upper <- function(u0, u1, t, mean = rep(0, length(t))) {
  sapply(seq_along(t), function(k) sum(sapply(1:k, function(j) exit_at_upper(j, u0, u1, t, mean))))
}

# 由累计消耗函数求边界：依次解 P(前 k-1 未越界, |Z_k|>=u_k) = a_k - a_{k-1}
solve_spend1 <- function(t, cum) {
  K <- length(t); u <- numeric(K)
  for (k in 1:K) {
    target <- if (k == 1) cum[1] else cum[k] - cum[k - 1]
    f <- function(x) {
      if (k == 1) return(1 - pnorm(x) - target)
      (1 - prob_inside1(c(u[1:(k - 1)], x), t[1:k])) - cum[k]
    }
    u[k] <- uniroot(f, c(0.001, 9), tol = 1e-11)$root
  }
  u
}

solve_spend2 <- function(t, cum) {
  K <- length(t); u <- numeric(K)
  for (k in 1:K) {
    target <- if (k == 1) cum[1] else cum[k] - cum[k - 1]
    f <- function(x) {
      if (k == 1) return(2 * (1 - pnorm(x)) - target)
      (1 - prob_inside2(c(u[1:(k-1)], x), t[1:k])) - cum[k]
    }
    u[k] <- uniroot(f, c(0.001, 9), tol = 1e-11)$root
  }
  u
}

# ---------------------------------------------------------------------------
# 1. 表 3.1：把等规模边界用于不等规模阶段
# ---------------------------------------------------------------------------
cat("== 1. 表 3.1：等规模边界的稳健性（K=4, alpha=0.05, N=80）==\n")
uOF <- c(4.0486, 2.8628, 2.3375, 2.0243)
uP  <- rep(2.3613, 4)
alloc <- list(c(20,20,20,20), c(18,18,18,26), c(16,16,16,32),
              c(22,22,22,14), c(24,24,22,10), c(10,10,10,50), c(40,20,10,10))
# 由等规模、power=0.80 反解 delta
delta_for <- function(u, N = 80, power = .8, one_sided = FALSE) {
  t <- (1:4)/4
  f <- function(d) {
    m <- d * sqrt(t * N)
    p <- if (one_sided) sum(exit1(u, t, m)) else sum(exit2(u, t, m))
    p - power
  }
  uniroot(f, c(1e-4, 3))$root
}
dOF_root <- delta_for(uOF); dP_root <- delta_for(uP)
cat(sprintf("  反解 delta_OF = %.4f、delta_P = %.4f；表中按书取 0.317 与 0.344\n", dOF_root, dP_root))
dOF <- 0.317; dP <- 0.344
cat("  n1,n2,n3,n4        OF规模  OF效能   P规模  P效能   （书 OF 规模/效能；P 规模/效能）\n")
for (a in alloc) {
  t <- cumsum(a) / sum(a); N <- sum(a)
  mOF <- dOF * sqrt(t * N); mP <- dP * sqrt(t * N)
  sOF <- sum(exit2(uOF, t, mOF)); sP <- sum(exit2(uP, t, mP))
  sOF0 <- sum(exit2(uOF, t));      sP0 <- sum(exit2(uP, t))
  cat(sprintf("  %-18s %.3f  %.3f   %.3f  %.3f\n",
              paste(a, collapse=","), sOF0, sOF, sP0, sP))
}

# ---------------------------------------------------------------------------
# 2. 表 3.2：最坏情形（独立性）调整常数
# ---------------------------------------------------------------------------
cat("\n== 2. 表 3.2：最坏情形调整常数（独立性假定）==\n")
wc_const <- function(K, alpha, shape = c("OF", "P"), one_sided = FALSE) {
  shape <- match.arg(shape)
  if (shape == "OF") {
    f <- function(c) {
      u <- c / sqrt(1:K)
      p <- if (one_sided) 1 - prod(pnorm(u)) else 1 - prod(2 * pnorm(u) - 1)
      p - alpha
    }
  } else {
    f <- function(c) {
      u <- rep(c, K)
      p <- if (one_sided) 1 - prod(pnorm(u)) else 1 - prod(2 * pnorm(u) - 1)
      p - alpha
    }
  }
  uniroot(f, c(0.5, 15), tol = 1e-10)$root
}
for (K in c(2, 3, 4, 5, 10)) {
  cat(sprintf("  K=%2d  OF 双侧: %s\n", K,
              paste(sprintf("%.3f", sapply(c(.001,.01,.05,.10), function(a) wc_const(K,a,"OF"))), collapse=", ")))
  cat(sprintf("        P  双侧: %s\n",
              paste(sprintf("%.3f", sapply(c(.001,.01,.05,.10), function(a) wc_const(K,a,"P"))), collapse=", ")))
}

# ---------------------------------------------------------------------------
# 3. alpha 消耗函数 alpha1*：依次求边界
# ---------------------------------------------------------------------------
cat("\n== 3. alpha1*（O'Brien-Fleming 型）示例：alpha=0.05 双侧 ==\n")
a1 <- function(t, alpha = .05) 4 * (1 - pnorm(qnorm(1 - alpha / 4) / sqrt(t)))
spend <- function(t, alpha = .05) cum <- a1(t, alpha)
for (tt in list(c(.30,.60,1), c(.30,.60,.90,1))) {
  u <- solve_spend2(tt, a1(tt))
  cat(sprintf("  t = (%s)：alpha* = (%s)；u = (%s)\n",
              paste(tt, collapse=","),
              paste(sprintf("%.5f", a1(tt)), collapse=", "),
              paste(sprintf("%.4f", u), collapse=", ")))
}
# 随机超量/欠量：重新标定信息分数
u_over <- solve_spend2(c(30/120, 60/120, 1), c(a1(.30), a1(.60), .05))
u_under <- solve_spend2(c(30/80, 60/80, 1), c(a1(.30), a1(.60), .05))
cat(sprintf("  超量 120：u = (%s)（书 3.929, 2.670, 1.989）\n", paste(sprintf("%.4f", u_over), collapse=", ")))
cat(sprintf("  欠量  80：u = (%s)（书 3.929, 2.670, 1.969）\n", paste(sprintf("%.4f", u_under), collapse=", ")))

# ---------------------------------------------------------------------------
# 4. alpha 与 beta 消耗：三阶段 KD gamma=2
# ---------------------------------------------------------------------------
cat("\n== 4. alpha/beta 消耗（KD gamma=2, K=3, alpha=0.025, beta=0.10）==\n")
K <- 3; alpha <- .025; beta <- .10; gam <- 2
t3 <- (1:3)/3
a_cum <- alpha * t3^gam
b_cum <- beta * t3^gam

# 非约束性：先由 alpha 消耗求 u1（无无效边界）
u1 <- numeric(K)
for (k in 1:K) {
  f <- function(x) {
    uu <- c(u1[1:(k-1)], x)
    if (k == 1) return(1 - pnorm(x) - a_cum[1])
    (1 - prob_inside1(uu, t3[1:k])) - a_cum[k]
  }
  u1[k] <- uniroot(f, c(0.001, 9), tol = 1e-11)$root
}
# 给定 N 与 u1，求接受边界 u0 使累计接受概率 = beta 消耗
u0_given <- function(N, u1) {
  m <- sqrt(t3 * N); u0 <- numeric(K)
  for (k in 1:K) {
    f <- function(x) {
      u0[k] <- x
      sum(sapply(1:k, function(j) exit_at_lower(j, u0, u1, t3, m))) - b_cum[k]
    }
    u0[k] <- tryCatch(uniroot(f, c(-8, u1[k] - 1e-6), tol = 1e-10)$root,
                      error = function(e) u1[k] + 1)
  }
  u0
}
rootN <- function(N, u1) { u0 <- u0_given(N, u1); u0[K] - u1[K] }
N_nb <- uniroot(rootN, c(8, 20), u1 = u1)$root
u0 <- u0_given(N_nb, u1)
cat(sprintf("  非约束性：IF = %.3f（书 1.093），N = %.3f（书 11.481）\n", N_nb / (qnorm(.975)+qnorm(.9))^2, N_nb))
cat(sprintf("    u0 = (%s)（书 -0.330, 1.010, 2.062）\n", paste(sprintf("%.3f", u0), collapse=", ")))
cat(sprintf("    u1 = (%s)（书 2.773, 2.347, 2.062）\n", paste(sprintf("%.3f", u1), collapse=", ")))
m <- sqrt(t3 * N_nb)
cat(sprintf("    H1 接受概率: %s（书 0.0111, 0.0333, 0.0555）\n",
            paste(sprintf("%.4f", sapply(1:K, function(j) exit_at_lower(j, u0, u1, t3, m))), collapse=", ")))
cat(sprintf("    H0 拒绝概率（不计无效停止，即设计保证的水平）: %s（书 0.0028, 0.0083, 0.0139）\n",
            paste(sprintf("%.4f", sapply(1:K, function(j) exit_at_upper(j, rep(-Inf,K), u1, t3))), collapse=", ")))
cat(sprintf("    H0 实际拒绝（含无效停止）: %s，合计 %.4f\n",
            paste(sprintf("%.4f", sapply(1:K, function(j) exit_at_upper(j, u0, u1, t3))), collapse=", "),
            sum(sapply(1:K, function(j) exit_at_upper(j, u0, u1, t3)))))

# 约束性：迭代 u1（考虑 u0 的提前接受）与 u0（考虑 u1）
u0b <- u0; u1b <- u1
for (iter in 1:40) {
  # 在 u0b 下重算 u1b，使累计拒绝 = alpha 消耗
  for (k in 1:K) {
    f <- function(x) {
      u1b[k] <- x
      sum(sapply(1:k, function(j) exit_at_upper(j, u0b, u1b, t3))) - a_cum[k]
    }
    u1b[k] <- uniroot(f, c(0.001, 9), tol = 1e-10)$root
  }
  # 在 u1b 下重算 N 与 u0b
  N_b <- uniroot(function(N) { u0b <<- u0_given(N, u1b); u0b[K] - u1b[K] },
                 c(8, 20), tol = 1e-9)$root
  u0b <- u0_given(N_b, u1b)
  if (iter > 2 && abs(N_b - N_prev) < 1e-8) break
  N_prev <- N_b
}
cat(sprintf("  约束性：IF = %.3f（书 1.072），N = %.3f（书 11.263）\n", N_b / (qnorm(.975)+qnorm(.9))^2, N_b))
cat(sprintf("    u0 = (%s)（书 -0.349, 0.984, 2.026）\n", paste(sprintf("%.3f", u0b), collapse=", ")))
cat(sprintf("    u1 = (%s)（书 2.773, 2.347, 2.026）\n", paste(sprintf("%.3f", u1b), collapse=", ")))
mb <- sqrt(t3 * N_b)
cat(sprintf("    H1 接受概率: %s（书 0.0111, 0.0333, 0.0555）\n",
            paste(sprintf("%.4f", sapply(1:K, function(j) exit_at_lower(j, u0b, u1b, t3, mb))), collapse=", ")))
cat(sprintf("    H0 拒绝概率: %s（书 0.0028, 0.0083, 0.0139）\n",
            paste(sprintf("%.4f", sapply(1:K, function(j) exit_at_upper(j, u0b, u1b, t3))), collapse=", ")))

# ---------------------------------------------------------------------------
# 5. 延迟应答：决策临界值 c1, c2
# ---------------------------------------------------------------------------
cat("\n== 5. 延迟应答（Hampson-Jennison）：t_eps=0.10 ==\n")
te <- .10
u0d <- c(-0.349, 0.984, 2.026); u1d <- c(2.773, 2.347, 2.026)
t1 <- 1/3; t2 <- 2/3
tt1 <- t1 + te; tt2 <- t2 + te
r1 <- sqrt(t1/tt1)
# c1: P(Z1>=u1_1, Zt1<c1) = P(Z1<=u0_1, Zt1>=c1)
f1 <- function(c) {
  hi <- suppressWarnings(as.numeric(mvtnorm::pmvnorm(lower=c(u1d[1],-Inf), upper=c(Inf,c),
        mean=c(0,0), corr=matrix(c(1,r1,r1,1),2), algorithm=mvtnorm::Miwa(steps=128))))
  lo <- suppressWarnings(as.numeric(mvtnorm::pmvnorm(lower=c(-Inf,c), upper=c(u0d[1],Inf),
        mean=c(0,0), corr=matrix(c(1,r1,r1,1),2), algorithm=mvtnorm::Miwa(steps=128))))
  hi - lo
}
c1 <- uniroot(f1, c(-1, 3), tol=1e-11)$root
# c2: 3 维，Z1 在继续域外
r12 <- sqrt(t1/t2); r1t <- sqrt(t1/tt2); r2t <- sqrt(t2/tt2)
C2 <- matrix(c(1,r12,r1t, r12,1,r2t, r1t,r2t,1),3)
inside <- function(mat) suppressWarnings(as.numeric(mvtnorm::pmvnorm(
  lower=c(u0d[1],u0d[2],-Inf), upper=c(u1d[1],u1d[2],mat), mean=rep(0,3),
  corr=C2, algorithm=mvtnorm::Miwa(steps=128))))
f2 <- function(c) {
  a_up <- suppressWarnings(as.numeric(mvtnorm::pmvnorm(lower=c(-Inf,u1d[2],-Inf),
           upper=c(Inf,Inf,c), mean=rep(0,3), corr=C2, algorithm=mvtnorm::Miwa(steps=128))))
  a_lo <- suppressWarnings(as.numeric(mvtnorm::pmvnorm(lower=c(-Inf,-Inf,c),
           upper=c(Inf,u0d[2],Inf), mean=rep(0,3), corr=C2, algorithm=mvtnorm::Miwa(steps=128))))
  a_up - inside(c) - (a_lo - inside(c))
}
c2 <- uniroot(f2, c(-1, 3), tol=1e-11)$root
cat(sprintf("  c1 = %.3f（书 1.355），c2 = %.3f（书 1.750）\n", c1, c2))

# ---------------------------------------------------------------------------
# 6. 表 3.3 实例：K=4、alpha=0.05、power=0.80 的最优设计
# ---------------------------------------------------------------------------
cat("\n== 6. 表 3.3 实例：四阶段最优设计（据 (3.7) 与表 3.3）==\n")
topt <- c(0.35, 0.54, 0.74, 1); Dopt <- 0.35; copt <- 2.562
uopt <- copt * (topt / topt[1])^(Dopt - 0.5)
cat(sprintf("  u = (%.3f, %.3f, %.3f, %.3f)（书 2.562, 2.401, 2.290, 2.189）\n",
            uopt[1], uopt[2], uopt[3], uopt[4]))
cat(sprintf("  设计水平 = %.5f（应为 0.05）\n", sum(exit2(uopt, topt))))
nf <- (qnorm(0.975) + qnorm(0.8))^2
pow_th <- function(th) sum(exit2(uopt, topt, th * sqrt(topt / topt[1])))
th <- uniroot(function(x) pow_th(x) - 0.8, c(0.5, 4), tol = 1e-11)$root
Nopt <- th^2 / topt[1]
ex <- exit2(uopt, topt, th * sqrt(topt / topt[1]))
cont <- c(1, 1 - cumsum(ex)[1:3])
Nbook <- 76 * Nopt / nf            # 书例取 n_f = 76，折算到同一设计
nst <- diff(c(0, topt)) * Nbook
ASN <- sum(nst * cont)
cat(sprintf("  theta* = %.3f，N = %.1f（n_f = %.2f，IF = %.3f，书 1.103）\n",
            th, Nopt, nf, Nopt / nf))
cat(sprintf("  按书例 n_f = 76 折算：N = %.1f（书 83.8）\n", Nbook))
cat(sprintf("  n_k = (%.1f, %.1f, %.1f, %.1f)（书 29.3, 15.9, 16.8, 21.8）\n",
            nst[1], nst[2], nst[3], nst[4]))
cat(sprintf("  ASN = %.1f，ASN/n_f = %.3f（书 59.7 与 0.786）\n", ASN, ASN / 76))

# ---------------------------------------------------------------------------
# 7. 表 3.6 抽查：K=4、alpha=0.05 双侧、power=0.80、等距信息分数
# ---------------------------------------------------------------------------
cat("\n== 7. 表 3.6 抽查（K=4, alpha=0.05, power=0.80, 等距）==\n")
a <- 0.05; K4 <- 4; t4 <- (1:K4)/K4
a1fun <- function(t) 4 * (1 - pnorm(qnorm(1 - a/4) / sqrt(t)))
a2fun <- function(t) a * log(1 + (exp(1) - 1) * t)
a3fun <- function(t, g) a * t^g
tab36 <- function(cum, lab, bookIF, bookASN) {
  u <- solve_spend2(t4, cum)
  pth <- function(th) sum(exit2(u, t4, th * sqrt(t4)))
  th <- uniroot(function(x) pth(x) - 0.8, c(0.5, 6), tol = 1e-11)$root
  N <- th^2; ik <- N / nf
  ex <- exit2(u, t4, th * sqrt(t4))
  cont <- c(1, 1 - cumsum(ex)[1:3])
  asn <- sum((diff(c(0, t4)) * N) * cont)
  cat(sprintf("  %-10s IF = %.3f（书 %.3f），ASN/n_f = %.3f（书 %.3f）\n",
              lab, ik, bookIF, asn / nf, bookASN))
}
tab36(a1fun(t4), "alpha1*", 1.020, 0.839)
tab36(a2fun(t4), "alpha2*", 1.196, 0.804)
tab36(a3fun(t4, 2), "KD g=2", 1.056, 0.801)
tab36(a3fun(t4, 3), "KD g=3", 1.027, 0.821)
tab36(a3fun(t4, 1), "KD g=1", 1.137, 0.795)

# ---------------------------------------------------------------------------
# 8. 案例 3.1：事件驱动三阶段肿瘤试验（教学构造）
# ---------------------------------------------------------------------------
cat("\n== 8. 案例 3.1：事件驱动三阶段（教学构造，非原书数据）==\n")
aC <- 0.025; bC <- 0.10
a1C <- function(t) 2 * (1 - pnorm(qnorm(1 - aC/2) / sqrt(t)))
tC <- c(0.25, 0.50, 1)
uC <- solve_spend1(tC, a1C(tC))
cat(sprintf("  计划边界 u = (%.3f, %.3f, %.3f)；消耗 %.2e, %.2e, 0.025\n",
            uC[1], uC[2], uC[3], a1C(tC[1]), a1C(tC[2])))
powC <- function(th) sum(exit2(uC, tC, th * sqrt(tC)))
thC <- uniroot(function(x) powC(x) - 0.9, c(1, 8), tol = 1e-11)$root
Nf <- (qnorm(1 - aC) + qnorm(1 - bC))^2
exC <- exit2(uC, tC, thC * sqrt(tC))
contC <- c(1, 1 - cumsum(exC)[1:2])
asnC <- sum((diff(c(0, tC)) * thC^2) * contC)
cat(sprintf("  theta* = %.3f，N = %.2f（n_f = %.3f，IF = %.3f），ASN/n_f = %.3f\n",
            thC, thC^2, Nf, thC^2 / Nf, asnC / Nf))
# 实际第 1 次在 90 事件、计划 N=320：t1=0.281；第 2 次 176 事件 t2=0.55
tAct <- c(90/320, 176/320, 1)
uAct <- solve_spend1(tAct, c(a1C(tAct[1]), a1C(tAct[2]), 0.025))
cat(sprintf("  实际 t=(%.3f, %.3f, 1)：u = (%.3f, %.3f, %.3f)\n",
            tAct[1], tAct[2], uAct[1], uAct[2], uAct[3]))
# 末次超量到 340 事件：重新标定
tOver <- c(90/340, 176/340, 1)
uOver <- solve_spend1(tOver, c(a1C(tOver[1]), a1C(tOver[2]), 0.025))
cat(sprintf("  末次超量 340：t'=(%.3f, %.3f, 1)，u' = (%.3f, %.3f, %.3f)\n",
            tOver[1], tOver[2], uOver[1], uOver[2], uOver[3]))

cat("\n完成。\n")
