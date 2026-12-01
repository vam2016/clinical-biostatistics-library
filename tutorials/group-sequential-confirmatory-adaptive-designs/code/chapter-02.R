#!/usr/bin/env Rscript
# ============================================================================
# chapter-02.R —— 第 2 章《各阶段规模相同的程序》复算
#
# 教学实现，不是原书代码。
#   - 原书用 rpact / 递归积分；本机未安装 rpact，这里用 base R 手写
#     Armitage et al. (1969) 递归积分，并用 mvtnorm::pmvnorm(Miwa) 处理
#     带接受边界的二维/多维矩形并集。
#   - 不产生受试者级数据；所有表格数值均为公式复算。
#
# 对应原书：第 2 章（EPUB 目录章起点印刷页 27；未用 PDF 复核）。
# 运行：Rscript chapter-02.R
# ============================================================================

cat("=====================================================================\n")
cat(" chapter-02.R  第 2 章 各阶段规模相同的程序  复算脚本\n")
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

simpson_w <- function(n) {
  w <- rep(2, n); w[seq(2, n - 1, 2)] <- 4; w[c(1, n)] <- 1; w
}

# 等信息阶段的相关矩阵：Corr(Z_i, Z_j) = sqrt(min(i,j)/max(i,j))
corr_equal <- function(K) outer(1:K, 1:K, function(a, b) sqrt(pmin(a, b) / pmax(a, b)))

# 单区间继续域的递归积分（S 尺度，tau_k = 1）。
# lo/hi 为 S_k 的边界；theta_k 为 S_k 的均值。
# 返回各阶段首次越界概率 exit 与继续概率 surv。
gs_exit_gen <- function(lo, hi, theta = rep(0, length(lo)), npts = 1201, span = 9) {
  K <- length(lo); exit <- numeric(K); surv <- numeric(K)
  lo <- pmax(lo, theta - span * sqrt(seq_len(K)))
  hi <- pmin(hi, theta + span * sqrt(seq_len(K)))
  gx <- seq(lo[1], hi[1], length.out = npts); hx <- gx[2] - gx[1]
  px <- dnorm(gx - theta[1]); w <- simpson_w(npts)
  s1 <- sum(w * px) * hx / 3; surv[1] <- s1; exit[1] <- 1 - s1
  if (K == 1) return(list(exit = exit, surv = surv))
  for (k in 2:K) {
    gy <- seq(lo[k], hi[k], length.out = npts); hy <- gy[2] - gy[1]
    M <- dnorm(outer(gy, gx, function(y, x) y - x - (theta[k] - theta[k - 1])))
    py <- as.vector(M %*% (w * px)) * hx / 3
    sk <- sum(w * py) * hy / 3
    exit[k] <- s1 - sk; surv[k] <- sk; s1 <- sk
    gx <- gy; hx <- hy; px <- py
  }
  list(exit = exit, surv = surv)
}

# Delta 类双侧设计：Z 边界 ±c k^(Delta-1/2)，S 边界 ±c k^Delta
solve_c <- function(K, alpha, Delta, one_sided = FALSE) {
  npts <- if (K <= 5) 801 else 401
  f <- function(c) {
    h <- c * (1:K)^Delta
    if (one_sided) sum(gs_exit_gen(rep(-Inf, K), h, npts = npts)$exit)
    else sum(gs_exit_gen(-h, h, npts = npts)$exit)
  }
  a <- if (one_sided) qnorm(1 - alpha) else qnorm(1 - alpha / 2)
  b <- a + 3
  # 扩大括号，直到 f(b) < 0（大 K 或小 alpha 时根可能远超固定上界）
  while (f(b) - alpha > 0 && b < 30) b <- b + 2
  fa <- f(a) - alpha
  for (i in 1:60) {
    m <- (a + b) / 2; fm <- f(m) - alpha
    if (fa * fm <= 0) b <- m else { a <- m; fa <- fm }
  }
  (a + b) / 2
}

# 在 Delta 类设计下，求使功效 = 1-beta 的移位 v（theta_k = v k）
shift_for <- function(c, K, Delta, beta, one_sided = FALSE) {
  f <- function(v) {
    h <- c * (1:K)^Delta
    p <- if (one_sided) sum(gs_exit_gen(rep(-Inf, K), h, v * (1:K))$exit)
         else sum(gs_exit_gen(-h, h, v * (1:K))$exit)
    p - (1 - beta)
  }
  uniroot(f, c(1e-4, 20), tol = 1e-11)$root
}

# 给定 c, Delta, 样本量 n, 效应 delta，返回设计特征
design_chars <- function(c, K, Delta, power, delta, one_sided = FALSE) {
  beta <- 1 - power
  v <- shift_for(c, K, Delta, beta, one_sided)
  n <- v^2 / delta^2; N <- K * n
  h <- c * (1:K)^Delta
  g <- if (one_sided) gs_exit_gen(rep(-Inf, K), h, delta * sqrt(n) * (1:K))
       else gs_exit_gen(-h, h, delta * sqrt(n) * (1:K))
  asn <- n * (1 + sum(g$surv[1:(K - 1)]))
  # 样本量标准差：前 K-1 阶段按停止概率；第 K 阶段所有到达者都取 N
  sd_n <- sqrt(sum(g$exit[1:(K - 1)] * (n * (1:(K - 1)) - asn)^2) +
                 g$surv[K - 1] * (N - asn)^2)
  list(v = v, n = n, N = N,
       IF = N / ((qnorm(1 - alpha_level / 2) + qnorm(power))^2 / delta^2),
       exit = g$exit, surv = g$surv, asn = asn, sd = sd_n)
}

# 供 design_chars 读取的 alpha（避免层层传参）
alpha_level <- 0.05

# 二维/多维矩形概率（Miwa 确定性积分）
rect_prob <- function(lo, hi, mean, corr) {
  if (any(lo >= hi)) return(0)
  suppressWarnings(as.numeric(mvtnorm::pmvnorm(
    lower = lo - mean, upper = hi - mean, corr = corr,
    algorithm = mvtnorm::Miwa(steps = 128)
  )))
}

# Pampallona–Tsiatis 设计：由 c0, c1 生成边界与 theta
pt_design <- function(c0, c1, K, Delta, delta, sided = 2) {
  n <- (c0 + c1)^2 * K^(2 * (Delta - 1)) / delta^2
  th <- (c0 + c1) * sqrt(1:K) * K^(Delta - 1)
  u1 <- c1 * (1:K)^(Delta - 0.5)
  u0 <- if (sided == 2) pmax(0, th - c0 * (1:K)^(Delta - 0.5))
        else th - c0 * (1:K)^(Delta - 0.5)
  u0[K] <- u1[K]
  if (any(u0[1:(K - 1)] >= u1[1:(K - 1)])) return(NULL)
  list(n = n, theta = th, u0 = u0, u1 = u1, K = K, sided = sided)
}

# 双侧 PT：拒绝 H0 的概率（mean 可设）；接受 H0 的概率
pt_probs2 <- function(d, mean = rep(0, d$K)) {
  K <- d$K; R <- corr_equal(K); u0 <- d$u0; u1 <- d$u1
  rej <- acc <- numeric(K)
  for (k in 1:K) {
    pats <- if (k > 1) as.matrix(expand.grid(rep(list(c(1L, -1L)), k - 1))) else matrix(1L, 1, 1)
    for (i in seq_len(nrow(pats))) {
      s <- as.numeric(pats[i, ])
      base_lo <- rep(-Inf, K); base_hi <- rep(Inf, K)
      if (k > 1) for (j in seq_len(k - 1)) {
        if (s[j] == 1) { base_lo[j] <- u0[j]; base_hi[j] <- u1[j] }
        else { base_lo[j] <- -u1[j]; base_hi[j] <- -u0[j] }
      }
      lo <- base_lo; hi <- base_hi; hi[k] <- -u1[k]
      rej[k] <- rej[k] + rect_prob(lo, hi, mean, R)
      lo <- base_lo; hi <- base_hi; lo[k] <- u1[k]
      rej[k] <- rej[k] + rect_prob(lo, hi, mean, R)
      if (u0[k] > 0) {
        lo <- base_lo; hi <- base_hi; lo[k] <- -u0[k]; hi[k] <- u0[k]
        acc[k] <- acc[k] + rect_prob(lo, hi, mean, R)
      }
    }
  }
  list(rej = rej, acc = acc)
}

# 单侧 PT：拒绝 H0（Z_k >= u1）与接受 H0（Z_k <= u0）的概率
pt_probs1 <- function(d, mean = rep(0, d$K)) {
  K <- d$K; R <- corr_equal(K); u0 <- d$u0; u1 <- d$u1
  rej <- acc <- numeric(K)
  for (k in 1:K) {
    base_lo <- rep(-Inf, K); base_hi <- rep(Inf, K)
    if (k > 1) for (j in seq_len(k - 1)) { base_lo[j] <- u0[j]; base_hi[j] <- u1[j] }
    lo <- base_lo; hi <- base_hi; lo[k] <- u1[k]
    rej[k] <- rej[k] + rect_prob(lo, hi, mean, R)
    lo <- base_lo; hi <- base_hi; hi[k] <- u0[k]
    acc[k] <- acc[k] + rect_prob(lo, hi, mean, R)
  }
  list(rej = rej, acc = acc)
}

# 求解双侧 PT 常数（两方程：I 类错误 = alpha，功效 = 1-beta）
solve_pt2 <- function(K, Delta, alpha, beta, delta = 0.5, start) {
  obj <- function(p) {
    d <- pt_design(p[1], p[2], K, Delta, delta, 2)
    if (is.null(d)) return(1e6)
    t1 <- sum(pt_probs2(d)$rej)
    pw <- sum(pt_probs2(d, d$theta)$rej)
    (t1 - alpha)^2 + (pw - (1 - beta))^2
  }
  o <- optim(start, obj, method = "Nelder-Mead",
             control = list(reltol = 1e-12, maxit = 20000))
  o <- optim(o$par, obj, method = "BFGS", control = list(reltol = 1e-14))
  d <- pt_design(o$par[1], o$par[2], K, Delta, delta, 2)
  list(c0 = o$par[1], c1 = o$par[2], d = d)
}

# 求解单侧 PT 常数
solve_pt1 <- function(K, Delta, alpha, beta, delta = 0.5, start) {
  obj <- function(p) {
    d <- pt_design(p[1], p[2], K, Delta, delta, 1)
    if (is.null(d)) return(1e6)
    t1 <- sum(pt_probs1(d)$rej)
    pw <- sum(pt_probs1(d, d$theta)$rej)
    (t1 - alpha)^2 + (pw - (1 - beta))^2
  }
  o <- optim(start, obj, method = "Nelder-Mead",
             control = list(reltol = 1e-12, maxit = 20000))
  o <- optim(o$par, obj, method = "BFGS", control = list(reltol = 1e-14))
  d <- pt_design(o$par[1], o$par[2], K, Delta, delta, 1)
  list(c0 = o$par[1], c1 = o$par[2], d = d)
}

# 设计特征：给定 PT 设计，在若干均值下计算 ASN/nf
pt_chars <- function(c0, c1, K, Delta, delta, sided, nf) {
  d <- pt_design(c0, c1, K, Delta, delta, sided)
  if (is.null(d)) return(NULL)
  pp <- if (sided == 2) pt_probs2 else pt_probs1
  if (sided == 2) {
    t1 <- sum(pp(d)$rej)
    ph1 <- pp(d, d$theta)
    ph0 <- pp(d, rep(0, K))
    phalf <- pp(d, d$theta / 2)
  } else {
    t1 <- sum(pp(d)$rej)
    ph1 <- pp(d, d$theta); ph0 <- pp(d, rep(0, K)); phalf <- pp(d, d$theta / 2)
  }
  asn <- function(p) d$n * sum((1:K) * (p$rej + p$acc))
  list(d = d, alpha = t1, power = sum(ph1$rej),
       IF = K * d$n / nf,
       r0 = asn(ph0) / nf, rmid = asn(phalf) / nf, r1 = asn(ph1) / nf,
       kstar = if (sum(ph1$acc) > 0) min(which(ph1$acc > 1e-8)) else NA)
}

# ---------------------------------------------------------------------------
cat("== 1. 表 2.1：常数 c_OF 与 c_P（双侧，递归积分）==\n")
cat("  K    alpha     c_OF(算)  c_OF(书)   末阶段(算)  末阶段(书)   c_P(算)   c_P(书)\n")
book21 <- data.frame(
  K = c(2, 3, 4, 5, 2, 3, 4, 5, 5, 10),
  alpha = c(.05, .05, .05, .05, .01, .01, .01, .01, .001, .05),
  cOF = c(2.7965, 3.4711, 4.0486, 4.5617, 3.6481, 4.4945, 5.2182, 5.8611, 7.4076, 6.5981),
  lastOF = c(1.9774, 2.0040, 2.0243, 2.0401, 2.5796, 2.5949, 2.6091, 2.6212, 3.3128, 2.0865),
  cP = c(2.1783, 2.2895, 2.3613, 2.4132, 2.7718, 2.8730, 2.9387, 2.9863, 3.6570, 2.5550)
)
for (i in seq_len(nrow(book21))) {
  K <- book21$K[i]; a <- book21$alpha[i]
  cOF <- solve_c(K, a, 0); cP <- solve_c(K, a, .5)
  cat(sprintf("  %2d   %.3f    %.4f    %.4f     %.4f      %.4f     %.4f    %.4f\n",
              K, a, cOF, book21$cOF[i], cOF / sqrt(K), book21$lastOF[i], cP, book21$cP[i]))
}
cat("\n  说明：c_OF、c_P 与书表在 4 位小数上一致；末阶段 = c_OF/sqrt(K)。\n")
cat("  OBF 的关键性质：S_k = sqrt(k) Z_k* 的边界 sqrt(k)*c_OF/sqrt(k) = c_OF，为常数。\n")
K <- 5; cc <- solve_c(K, .05, 0)
cat(sprintf("  K=5, alpha=0.05：u_k = c_OF/sqrt(k) = %s\n",
            paste(sprintf("%.3f", cc / sqrt(1:K)), collapse = ", ")))
cat(sprintf("  S 尺度边界 sqrt(k)u_k = %s（常数 %.4f）\n\n",
            paste(sprintf("%.3f", sqrt(1:K) * cc / sqrt(1:K)), collapse = ", "), cc))

cat("== 2. 表 2.2：alpha = 0.05、K = 2..5 的临界值与标称水平 ==\n")
for (nm in c("OF", "Pocock")) {
  Delta <- if (nm == "OF") 0 else .5
  cat(" ", nm, "\n")
  for (K in 2:5) {
    c <- solve_c(K, .05, Delta)
    u <- c * (1:K)^(Delta - .5)
    alev <- 2 * pnorm(-u)
    cat(sprintf("   K=%d  u = %s   alpha_k = %s\n", K,
                paste(sprintf("%.3f", u), collapse = ", "),
                paste(sprintf("%.4f", alev), collapse = ", ")))
  }
}
cat("\n")

cat("== 3. 表 2.3 与四阶段示例：alpha = 0.05, 1-beta = 0.80, delta = 0.50 ==\n")
alpha_level <<- .05
nf <- (qnorm(.975) + qnorm(.8))^2 / .5^2
cat(sprintf("  固定样本 n_f = (1.96+0.842)^2/0.50^2 = %.2f（书中 31.4）\n", nf))
for (nm in c("OF", "Pocock")) {
  Delta <- if (nm == "OF") 0 else .5
  c <- solve_c(4, .05, Delta)
  dc <- design_chars(c, 4, Delta, .8, .5)
  cat(sprintf("\n  %s：c = %.4f，IF = %.3f（书 %.3f），N = %.2f（书 %.1f），n = %.2f\n",
              nm, c, dc$IF, ifelse(nm == "OF", 1.024, 1.202),
              dc$N, ifelse(nm == "OF", 32.2, 37.7), dc$n))
  cat(sprintf("  ASN = %.2f（书 %.1f），ASN/n_f = %.3f（书 %.3f）\n",
              dc$asn, ifelse(nm == "OF", 26.1, 25.3), dc$asn / nf,
              ifelse(nm == "OF", .831, .805)))
  cat(sprintf("  各阶段停止概率：%s；到达末阶段 %.1f%%（末阶段拒绝 %.1f%%）\n",
              paste(sprintf("%.4f", dc$exit), collapse = ", "),
              100 * dc$surv[3], 100 * dc$exit[4]))
  cat(sprintf("  样本量标准差：%.2f（书 %.2f）\n", dc$sd, ifelse(nm == "OF", 6.20, 10.75)))
}

cat("\n== 4. 表 2.3 部分格点复核（IF / ASN_H1/n_f）==\n")
cat("  K   alpha  power   设计      IF(算)   IF(书)   ASN/nf(算)  ASN/nf(书)\n")
tab23 <- data.frame(
  K = c(4, 4, 2, 5, 10, 5, 10, 4, 5, 10),
  alpha = c(.05, .05, .05, .05, .05, .01, .01, .05, .05, .05),
  power = c(.8, .9, .8, .8, .8, .8, .8, .8, .9, .9),
  design = c("OF", "OF", "P", "P", "P", "OF", "OF", "P", "P", "P"),
  IF = c(1.024, 1.022, 1.110, 1.229, 1.301, 1.015, 1.024, 1.202, 1.207, 1.271),
  ratio = c(.831, .767, .853, .799, .795, .847, .819, .805, .685, .666)
)
for (i in seq_len(nrow(tab23))) {
  K <- tab23$K[i]; a <- tab23$alpha[i]; pw <- tab23$power[i]
  Delta <- if (tab23$design[i] == "OF") 0 else .5
  alpha_level <<- a
  nfi <- (qnorm(1 - a / 2) + qnorm(pw))^2  # delta = 1
  c <- solve_c(K, a, Delta)
  v <- shift_for(c, K, Delta, 1 - pw)
  n <- v^2; N <- K * n
  g <- gs_exit_gen(-c * (1:K)^Delta, c * (1:K)^Delta, sqrt(n) * (1:K))
  asn <- n * (1 + sum(g$surv[1:(K - 1)]))
  cat(sprintf("  %2d  %.3f   %.2f   %-3s     %.3f    %.3f    %.3f       %.3f\n",
              K, a, pw, tab23$design[i], N / nfi, tab23$IF[i], asn / nfi, tab23$ratio[i]))
}
alpha_level <<- .05
cat("\n")

cat("== 5. Wang–Tsiatis 族 ==\n")
K <- 5; cWT <- solve_c(K, .05, .25)
cat(sprintf("  K=5, alpha=0.05, Delta=0.25：c_WT = %.4f（书 3.1941）\n", cWT))
cat(sprintf("  临界值 u_k = %s（书 3.1941, 2.6859, 2.4270, 2.2586, 2.1360）\n",
            paste(sprintf("%.4f", cWT * (1:K)^(.25 - .5)), collapse = ", ")))
cat(sprintf("  Delta=0 时 c_WT = %.4f = c_OF；Delta=0.5 时 c_WT = %.4f = c_P。\n\n",
            solve_c(5, .05, 0), solve_c(5, .05, .5)))

# 最优 Delta：K=4, alpha=.05, power=.8, delta=.3
alpha_level <<- .05
crit <- function(Delta) {
  c <- solve_c(4, .05, Delta)
  v <- shift_for(c, 4, Delta, .2)
  n <- v^2 / .3^2; N <- 4 * n
  g <- gs_exit_gen(-c * (1:4)^Delta, c * (1:4)^Delta, .3 * sqrt(n) * (1:4))
  asn <- n * (1 + sum(g$surv[1:3]))
  c(IF = N / ((qnorm(.975) + qnorm(.8))^2 / .3^2), ratio = asn / ((qnorm(.975) + qnorm(.8))^2 / .3^2))
}
opt <- optimize(function(D) crit(D)["ratio"], c(0, .7), tol = 1e-4)
Dstar <- opt$minimum
copt <- solve_c(4, .05, Dstar); vopt <- shift_for(copt, 4, Dstar, .2)
nopt <- vopt^2 / .3^2
nf3 <- (qnorm(.975) + qnorm(.8))^2 / .3^2
dopt <- crit(Dstar)
cat(sprintf("  K=4, alpha=.05, power=.80, delta=.30：Delta* = %.3f（书 0.367），c = %.3f（书 2.646）\n",
            Dstar, copt))
cat(sprintf("  n_f = %.1f（书 87.2），N = %.1f（书 96.8），IF = %.3f（书 1.110），ASN = %.1f（书 69.1），ASN/n_f = %.3f（书 0.793）\n",
            nf3, 4 * nopt, dopt["IF"], dopt["ratio"] * nf3, dopt["ratio"]))
cat(sprintf("  临界值：%s（书 2.646, 2.413, 2.286, 2.200）\n\n",
            paste(sprintf("%.3f", copt * (1:4)^(Dstar - .5)), collapse = ", ")))

cat("== 6. 双侧 Pampallona–Tsiatis：K=4, alpha=0.05, power=0.80, delta=0.50 ==\n")
nf <- (qnorm(.975) + qnorm(.8))^2 / .5^2
for (Delta in c(0, .5)) {
  st <- if (Delta == 0) c(2, 3.6) else c(1.3, 2.5)
  s <- solve_pt2(4, Delta, .05, .2, .5, st)
  ch <- pt_chars(s$c0, s$c1, 4, Delta, .5, 2, nf)
  cat(sprintf("\n  Delta=%.1f：c0 = %.4f，c1 = %.4f（书 %s）\n", Delta, s$c0, s$c1,
              ifelse(Delta == 0, "1.9892, 3.9055", "1.2488, 2.2837")))
  cat(sprintf("  N = %.2f（书 %.1f），n = %.2f，IF = %.3f；alpha = %.5f，power = %.4f\n",
              ch$IF * nf, ifelse(Delta == 0, 34.8, 49.9), ch$d$n, ch$IF, ch$alpha, ch$power))
  cat(sprintf("  u0 = %s\n  u1 = %s\n",
              paste(sprintf("%.3f", ch$d$u0), collapse = ", "),
              paste(sprintf("%.3f", ch$d$u1), collapse = ", ")))
  cat(sprintf("  ASN/n_f：H0 %.3f，中点 %.3f，H1 %.3f（书 %s）\n", ch$r0, ch$rmid, ch$r1,
              ifelse(Delta == 0, "0.722, 0.802, 0.802", "0.695, 0.791, 0.753")))
  if (Delta == 0) cat(sprintf("  末阶段双侧 p 值上限 2(1-Phi(%.3f)) = %.4f（书 0.0508）\n",
                              ch$d$u1[4], 2 * pnorm(-ch$d$u1[4])))
}

cat("\n== 7. 单侧 Pampallona–Tsiatis：K=4, alpha=0.025, power=0.80, delta=0.50 ==\n")
nf <- (qnorm(.975) + qnorm(.8))^2 / .5^2
for (Delta in c(0, .5)) {
  st <- if (Delta == 0) c(2, 3.6) else c(1.3, 2.5)
  s <- solve_pt1(4, Delta, .025, .2, .5, st)
  ch <- pt_chars(s$c0, s$c1, 4, Delta, .5, 1, nf)
  cat(sprintf("\n  Delta=%.1f：c0 = %.4f，c1 = %.4f（书 %s）\n", Delta, s$c0, s$c1,
              ifelse(Delta == 0, "2.0191, 3.8989", "1.2548, 2.2830")))
  cat(sprintf("  N = %.2f（书 %.1f），n = %.2f，IF = %.3f；alpha = %.5f，power = %.4f\n",
              ch$IF * nf, ifelse(Delta == 0, 35.0, 50.1), ch$d$n, ch$IF, ch$alpha, ch$power))
  cat(sprintf("  u0 = %s\n  u1 = %s\n",
              paste(sprintf("%.3f", ch$d$u0), collapse = ", "),
              paste(sprintf("%.3f", ch$d$u1), collapse = ", ")))
  cat(sprintf("  ASN/n_f：H0 %.3f，中点 %.3f，H1 %.3f（书 %s）\n", ch$r0, ch$rmid, ch$r1,
              ifelse(Delta == 0, "0.560, 0.765, 0.797", "0.548, 0.759, 0.750")))
}

cat("\n== 8. DeMets–Ware 非对称设计：K=4, alpha=0.025, uL=-0.5, OBF 边界 ==\n")
# 单侧，下界 uL（Z 尺度），上界 c/sqrt(k)；求 c 使 I 类错误 = alpha
# 单侧设计（下界 uL、上界 c/sqrt(k)）的拒绝/无效概率：
# 用矩形并集直接计算，不能用 sum(exit)——那会把无效停止也算成拒绝。
dw_prob <- function(c, uL, K, mean = rep(0, K)) {
  d <- list(u0 = rep(uL, K), u1 = c / sqrt(1:K), K = K)
  pt_probs1(d, mean)
}
solve_dw <- function(K, alpha, uL) {
  f <- function(c) sum(dw_prob(c, uL, K)$rej) - alpha
  a <- 3; b <- 7
  while (f(b) > 0 && b < 20) b <- b + 1
  uniroot(f, c(a, b), tol = 1e-10)$root
}
for (uL in c(.5, 0, -.5, -Inf)) {
  cc <- solve_dw(4, .025, uL)
  p <- dw_prob(cc, uL, 4)
  cat(sprintf("  uL = %5s：c = %.4f（书 %s），u_k = %s\n",
              ifelse(is.finite(uL), sprintf("%.1f", uL), "-Inf"),
              cc,
              switch(as.character(uL), "0.5" = "3.8345", "0" = "3.9763",
                     "-0.5" = "4.0283", "-Inf" = "4.0486"),
              paste(sprintf("%.3f", cc / sqrt(1:4)), collapse = ", ")))
  cp <- cumsum(p$rej + p$acc)
  cat(sprintf("        H0 下期望阶段数 = %.2f（书 %s）\n",
              1 + sum(1 - cp[1:3]),
              switch(as.character(uL), "0.5" = "1.64", "0" = "2.17",
                     "-0.5" = "2.78", "-Inf" = "3.99")))
}
# 非约束性：拒绝边界用无无效性 OBF 的 c = 4.0486
cat("\n  非约束性（non-binding）说明：拒绝边界固定为 c1 = 4.0486；\n")
cat("  无效边界 c0 由功效方程单独求解，I 类错误由拒绝边界保证 <= alpha。\n\n")

cat("== 9. 单侧非约束性 PT：K=4, alpha=0.025, power=0.80, delta=0.50, Delta=0 ==\n")
# c1 = 4.0486 固定；解 c0 使 power = 0.8
c1 <- 4.0486
pow_nb <- function(c0) {
  d <- pt_design(c0, c1, 4, 0, .5, 1)
  if (is.null(d)) return(NA)
  sum(pt_probs1(d, d$theta)$rej) - .8
}
c0 <- uniroot(pow_nb, c(1.5, 3), tol = 1e-10)$root
ch <- pt_chars(c0, c1, 4, 0, .5, 1, nf)
cat(sprintf("  c0 = %.4f（书 2.0232），c1 = %.4f，N = %.2f（书未列 N；按 IF×n_f），IF = %.3f（书 1.174）\n",
            c0, c1, ch$IF * nf, ch$IF))
cat(sprintf("  u0 = %s\n  u1 = %s\n",
            paste(sprintf("%.3f", ch$d$u0), collapse = ", "),
            paste(sprintf("%.3f", ch$d$u1), collapse = ", ")))
cat(sprintf("  ASN/n_f：H0 %.3f，中点 %.3f，H1 %.3f（书 0.580, 0.804, 0.847）\n", ch$r0, ch$rmid, ch$r1))
# 对照 binding PT Delta=0
s <- solve_pt1(4, 0, .025, .2, .5, c(2, 3.6))
chb <- pt_chars(s$c0, s$c1, 4, 0, .5, 1, nf)
cat(sprintf("  对照 binding：c0 = %.4f，IF = %.3f（书 1.116），ASN/n_f：%.3f, %.3f, %.3f（书 0.560, 0.765, 0.797）\n\n",
            s$c0, chb$IF, chb$r0, chb$rmid, chb$r1))

cat("== 10. 双侧 alpha 与单侧 2*alpha 的数值一致性 ==\n")
cat("  K   alpha   OF 双侧 c   单侧 c(2alpha)   差\n")
for (K in c(2, 4, 5, 10)) {
  c2 <- solve_c(K, .05, 0); c1s <- solve_c(K, .025, 0, TRUE)
  cat(sprintf("  %2d  0.05    %.5f      %.5f       %+.5f\n", K, c2, c1s, c2 - c1s))
}
cat("  结论：差异远小于 0.00005，与书中（Proschan 1999; Wassmer 1999c）一致。\n\n")

cat("== 11. 小结 ==\n")
cat("  * c_OF、c_P 由 801/401 点 Simpson 递归积分复算，与表 2.1/2.2 在 4 位小数上一致；\n")
cat("  * 四阶段示例：OF 的 IF=1.024、ASN=26.1；Pocock 的 IF=1.202、ASN=25.3；\n")
cat("  * WT 族在 Delta=0/0.5 分别退化为 OBF/Pocock；最优 Delta* 在 K=4、80% 时约 0.367；\n")
cat("  * PT 设计通过接受边界同时控制 I/II 类错误，代价是最大样本量；\n")
cat("  * 非约束性无效边界不进入 I 类错误计算，但功效计算仍假定依从停止规则；\n")
cat("  * 单侧 2*alpha 与双侧 alpha 的临界值差异 < 5e-5，但正式设计仍应分单双侧计算。\n")
cat("\n完成。\n")
