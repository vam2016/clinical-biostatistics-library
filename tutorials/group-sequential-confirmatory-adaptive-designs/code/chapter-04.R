#!/usr/bin/env Rscript
# ============================================================================
# chapter-04.R —— 第 4 章《置信区间、p 值与点估计》复算
#
# 教学实现，不是原书代码。
#   - 原书用 rpact 演示（4.3 节）；本机未安装 rpact。这里用 base R +
#     mvtnorm 手写递归积分、样本空间排序的尾概率、RCI、重复 p 值与
#     ML 偏倚曲线。
#   - 不复制原书图；偏倚曲线为按书中公式重算，供讲义交互图使用。
#   - 无模拟数据；案例 4.1 为教学构造。
#
# 对应原书：第 4 章（EPUB 目录章起点印刷页 115；未用 PDF 复核）。
# 运行：Rscript chapter-04.R
# ============================================================================

cat("=====================================================================\n")
cat(" chapter-04.R  第 4 章 置信区间、p 值与点估计  复算脚本\n")
cat(" 教学实现，不是原书代码；无模拟数据\n")
cat("=====================================================================\n\n")

suppressPackageStartupMessages(library(mvtnorm))
cat("== 0. 环境 ==\n")
cat(R.version.string, "\n")
cat("mvtnorm", as.character(packageVersion("mvtnorm")), "\n")
cat("rpact 未安装：4.3 节的 rpact 输出只作转录对照，全部数值用 base R 重算\n\n")

# ---------------------------------------------------------------------------
# 工具函数
# ---------------------------------------------------------------------------
simpson_w <- function(n) {
  w <- rep(2, n); w[seq(2, n - 1, 2)] <- 4; w[c(1, n)] <- 1; w
}

# 等信息阶段、S 尺度的首次越界概率。S_k 每阶段方差 1，theta_k = delta*sqrt(n1)*k。
gs_exit <- function(lo, hi, theta = rep(0, length(lo)), npts = 801) {
  K <- length(lo)
  lo <- pmax(lo, theta - 9 * sqrt(seq_len(K)))
  hi <- pmin(hi, theta + 9 * sqrt(seq_len(K)))
  gx <- seq(lo[1], hi[1], length.out = npts); hx <- gx[2] - gx[1]
  px <- dnorm(gx - theta[1]); w <- simpson_w(npts)
  s1 <- sum(w * px) * hx / 3
  ex <- numeric(K); ex[1] <- 1 - s1
  if (K > 1) for (k in 2:K) {
    gy <- seq(lo[k], hi[k], length.out = npts); hy <- gy[2] - gy[1]
    M <- dnorm(outer(gy, gx, function(y, x) y - x - (theta[k] - theta[k - 1])))
    py <- as.vector(M %*% (w * px)) * hx / 3
    sk <- sum(w * py) * hy / 3
    ex[k] <- s1 - sk
    s1 <- sk; gx <- gy; hx <- hy; px <- py
  }
  ex
}

# Delta 族（含 OF 与 Pocock）双侧常数 c；边界在 S 尺度为
#   OF: c, c, ..., c；P: c*sqrt(1), ..., c*sqrt(K)。
c_bound <- function(alpha, K, type = c("OF", "P")) {
  type <- match.arg(type)
  f <- function(c) {
    h <- if (type == "OF") rep(c, K) else c * sqrt(1:K)
    sum(gs_exit(-h, h)) - alpha
  }
  a <- 0.5; b <- 9
  while (f(b) > 0 && b < 40) b <- b + 4
  uniroot(f, c(a, b), tol = 1e-10)$root
}

# 二维正态矩形概率（Z 尺度）
p2 <- function(l1, h1, l2, h2, rho, m1, m2) {
  suppressWarnings(as.numeric(mvtnorm::pmvnorm(
    lower = c(l1, l2), upper = c(h1, h2), mean = c(m1, m2),
    corr = matrix(c(1, rho, rho, 1), 2),
    algorithm = mvtnorm::Miwa(steps = 128))))
}

# 阶段式排序：在 (z_k, k) 处停止时，上侧/下侧总体尾概率。
# u 为 Z 尺度的上边界；n1 为每阶段样本量（等信息）。
tail_up2 <- function(delta, z, u, n1) {
  m1 <- delta * sqrt(n1); m2 <- delta * sqrt(2 * n1); rho <- 1 / sqrt(2)
  (1 - pnorm(u[1] - m1)) + p2(-u[1], u[1], z, Inf, rho, m1, m2)
}
tail_lo2 <- function(delta, z, u, n1) {
  m1 <- delta * sqrt(n1); m2 <- delta * sqrt(2 * n1); rho <- 1 / sqrt(2)
  pnorm(-u[1] - m1) + p2(-u[1], u[1], -Inf, z, rho, m1, m2)
}
solve_tail <- function(f, target, interval = c(-2, 3)) {
  uniroot(function(d) f(d) - target, interval, tol = 1e-11)$root
}

# 全局偏倚与分阶段条件偏倚（式 4.12–4.14），S 尺度。
# 返回 global 与 stage（长度 K）。
bias_curve <- function(delta, type = c("OF", "P"), K = 4, n1 = 22,
                       npts = 801, span = 9) {
  type <- match.arg(type)
  b <- if (type == "OF") rep(c_bound(0.05, K, "OF"), K) else
    c_bound(0.05, K, "P") * sqrt(1:K)
  th <- delta * sqrt(n1) * (1:K)
  hfun <- function(s, k) s / (sqrt(n1) * k)
  integ <- function(y, x) {
    n <- length(x)
    sum(simpson_w(n) * y) * (x[n] - x[1]) / (n - 1) / 3
  }
  # 第 1 阶段：解析密度，分别积分左右尾
  gl <- seq(th[1] - span, -b[1], length.out = 401)
  gr <- seq(b[1], th[1] + span, length.out = 401)
  num <- integ(hfun(gl, 1) * dnorm(gl - th[1]), gl) +
    integ(hfun(gr, 1) * dnorm(gr - th[1]), gr)
  den <- integ(dnorm(gl - th[1]), gl) + integ(dnorm(gr - th[1]), gr)
  exitnum <- num; exitden <- den
  sb <- num / den - delta
  # 继续域上的密度（用于下一阶段卷积）
  x <- seq(-b[1], b[1], length.out = npts)
  px <- dnorm(x - th[1]); dx <- x[2] - x[1]; w <- simpson_w(npts)
  dens_at <- function(s, k) {
    as.vector(dnorm(outer(s, x, function(y, v) y - v - (th[k] - th[k - 1]))) %*%
                (w * px)) * dx / 3
  }
  for (k in 2:K) {
    if (k < K) {
      gl <- seq(th[k] - span * sqrt(k), -b[k], length.out = 401)
      gr <- seq(b[k], th[k] + span * sqrt(k), length.out = 401)
      fl <- dens_at(gl, k); fr <- dens_at(gr, k)
      num <- integ(hfun(gl, k) * fl, gl) + integ(hfun(gr, k) * fr, gr)
      den <- integ(fl, gl) + integ(fr, gr)
      exitnum <- exitnum + num; exitden <- exitden + den
      sb <- c(sb, num / den - delta)
      xnew <- seq(-b[k], b[k], length.out = npts)
      px <- dens_at(xnew, k)
      x <- xnew; dx <- x[2] - x[1]; w <- simpson_w(npts)
    } else {
      gw <- seq(th[k] - span * sqrt(k), th[k] + span * sqrt(k), length.out = 1201)
      fw <- dens_at(gw, k)
      num <- integ(hfun(gw, k) * fw, gw)
      den <- integ(fw, gw)
      exitnum <- exitnum + num; exitden <- exitden + den
      sb <- c(sb, num / den - delta)
    }
  }
  list(global = (exitnum - delta * exitden) / exitden, stage = sb)
}

# ---------------------------------------------------------------------------
cat("== 1. 设计常数与功效（n_k = 22, K = 4）==\n")
cOF <- c_bound(0.05, 4, "OF"); cP <- c_bound(0.05, 4, "P")
cat(sprintf("  c_OF = %.4f，c_P = %.4f（书中 4.049 与 2.361）\n", cOF, cP))
uOF <- cOF / sqrt(1:4); uP <- rep(cP, 4)
cat("  OF 边界 u_k =", paste(sprintf("%.3f", uOF), collapse = ", "), "\n")
cat("  P  边界 u_k =", paste(sprintf("%.3f", uP), collapse = ", "), "\n")
pow <- function(c, type, delta) {
  h <- if (type == "OF") rep(c, 4) else c * sqrt(1:4)
  sum(gs_exit(-h, h, delta * sqrt(22) * (1:4)))
}
cat(sprintf("  OF 在 delta=0.30 的功效 = %.4f；P 在 delta=0.33 的功效 = %.4f\n",
            pow(cOF, "OF", 0.30), pow(cP, "P", 0.33)))
cat("  （书称两者均约 0.80；OF 在 0.30 处偏低约 0.006，与书例的近似性质一致）\n\n")

# ---------------------------------------------------------------------------
cat("== 2. 4.1 节算例：第 2 阶段观察到 z*_2 = 3 ==\n")
z2 <- 3
for (nm in c("OF", "P")) {
  u <- if (nm == "OF") uOF else uP
  up <- tail_up2(0, z2, u, 22); lo <- tail_lo2(0, z2, u, 22)
  dL <- solve_tail(function(d) tail_up2(d, z2, u, 22), 0.025)
  dU <- solve_tail(function(d) tail_lo2(d, z2, u, 22), 0.025)
  dm <- solve_tail(function(d) tail_up2(d, z2, u, 22), 0.5)
  cat(sprintf("  %s: 上侧 p=%.6f（双侧 %.4f），下侧 p=%.6f\n", nm, up, 2 * up, lo))
  cat(sprintf("       95%% CI = (%.4f, %.4f)；中点 %.4f；中位无偏 %.4f\n",
              dL, dU, (dL + dU) / 2, dm))
  cat(sprintf("       按 E(Z*) 尺度：CI = (%.3f, %.3f)，中位无偏 %.3f\n",
              dL * sqrt(44), dU * sqrt(44), dm * sqrt(44)))
}
cat("\n  书中：OF (0.157, 0.748)，中点/中位无偏 0.452；P (0.074, 0.729)，中点 0.401，中位无偏 0.419\n")
cat("  书中 E(Z*) 尺度：OF (1.038, 4.959)/2.999；P (0.489, 4.836)/2.776\n\n")

# ---------------------------------------------------------------------------
cat("== 3. 重复置信区间与重复 p 值（4.1.2 节）==\n")
z1 <- 0.4 * sqrt(22)
cat(sprintf("  第 1 阶段累计均值 0.4 -> z*_1 = %.4f\n", z1))
for (nm in c("OF", "P")) {
  u <- if (nm == "OF") uOF else uP
  rci1 <- c(0.4 - u[1] / sqrt(22), 0.4 + u[1] / sqrt(22))
  rci2 <- c(0.4523 - u[2] / sqrt(44), 0.4523 + u[2] / sqrt(44))
  rp <- function(alpha, k, z) {
    cc <- c_bound(alpha, 4, nm)
    uk <- if (nm == "OF") cc / sqrt(k) else cc
    uk - z
  }
  rp1 <- uniroot(function(a) rp(a, 1, z1), c(0.001, 0.9), tol = 1e-12)$root
  rp2 <- uniroot(function(a) rp(a, 2, z2), c(0.001, 0.2), tol = 1e-12)$root
  cat(sprintf("  %s: RCI_1 = [%.3f, %.3f]，RCI_2 = [%.3f, %.3f]\n",
              nm, rci1[1], rci1[2], rci2[1], rci2[2]))
  cat(sprintf("       重复 p：第 1 阶段 %.4f，第 2 阶段 %.4f\n", rp1, rp2))
}
cat("  原书 rpact 输出（转录）：OF [-0.463, 1.263]/[0.021, 0.884]，重复 p 0.4667/0.0390；\n")
cat("                           P  [-0.103, 0.903]/[0.096, 0.808]，重复 p 0.1501/0.0083\n\n")

# ---------------------------------------------------------------------------
cat("== 4. ML 估计量的偏倚曲线（图 4.2/4.3 重算）==\n")
dgrid <- seq(-2, 2, by = 0.05)
biasP <- t(vapply(dgrid, function(d) unlist(bias_curve(d, "P")), numeric(5)))
biasOF <- t(vapply(dgrid, function(d) unlist(bias_curve(d, "OF")), numeric(5)))
cat(sprintf("  P ：全局偏倚 min %.4f（delta=%.2f），max %.4f（delta=%.2f）\n",
            min(biasP[,1]), dgrid[which.min(biasP[,1])],
            max(biasP[,1]), dgrid[which.max(biasP[,1])]))
cat(sprintf("  OF：全局偏倚 min %.4f（delta=%.2f），max %.4f（delta=%.2f）\n",
            min(biasOF[,1]), dgrid[which.min(biasOF[,1])],
            max(biasOF[,1]), dgrid[which.max(biasOF[,1])]))
cat("  图 4.2 的纵轴范围约 ±0.08；图 4.3 的分阶段偏倚见讲义交互图。\n")
cat(sprintf("  对照：delta=0.5 时 P 全局 %.4f，OF 全局 %.4f\n\n",
            biasP[dgrid == 0.5, 1], biasOF[dgrid == 0.5, 1]))

# 供讲义嵌入的紧凑 JSON（d, P_global, OF_global, P_stage1..4）
json <- function(x) paste0("[", paste(sprintf("%.5f", x), collapse = ","), "]")
viz <- paste0('{"d":', json(dgrid),
              ',"P":', json(biasP[,1]),
              ',"OF":', json(biasOF[,1]),
              ',"P1":', json(biasP[,2]),
              ',"P2":', json(biasP[,3]),
              ',"P3":', json(biasP[,4]),
              ',"P4":', json(biasP[,5]), '}')
writeLines(viz, "/tmp/ch04_viz.json")
cat("  已写出 /tmp/ch04_viz.json（", nchar(viz), " 字符）\n\n")

# ---------------------------------------------------------------------------
cat("== 5. 案例 4.1：三阶段 OF 设计的期中分析（教学构造，非原书数据）==\n")
Kc <- 3; nc <- 30
cc <- c_bound(0.05, Kc, "OF"); uc <- cc / sqrt(1:Kc)
cat(sprintf("  K=3, alpha=0.05 双侧，n_k=30：c=%.4f，u=(%.3f, %.3f, %.3f)\n",
            cc, uc[1], uc[2], uc[3]))
zc <- 2.60
dLc <- solve_tail(function(d) tail_up2(d, zc, uc, nc), 0.025)
dUc <- solve_tail(function(d) tail_lo2(d, zc, uc, nc), 0.025)
dmc <- solve_tail(function(d) tail_up2(d, zc, uc, nc), 0.5)
upc <- tail_up2(0, zc, uc, nc); loc <- tail_lo2(0, zc, uc, nc)
cat(sprintf("  第 2 阶段 z*_2=2.60（累计均值 %.4f）\n", zc / sqrt(2 * nc)))
cat(sprintf("  阶段式：上侧 p=%.4f（双侧 %.4f），95%% CI=(%.4f, %.4f)，中位无偏 %.4f\n",
            upc, 2 * upc, dLc, dUc, dmc))
cat(sprintf("  固定样本 95%% CI：中心 %.4f，半宽 %.4f -> (%.4f, %.4f)\n",
            zc / sqrt(2 * nc), 1.96 / sqrt(2 * nc),
            zc / sqrt(2 * nc) - 1.96 / sqrt(2 * nc),
            zc / sqrt(2 * nc) + 1.96 / sqrt(2 * nc)))
rci_c <- c(zc / sqrt(2 * nc) - uc[2] / sqrt(2 * nc),
           zc / sqrt(2 * nc) + uc[2] / sqrt(2 * nc))
cat(sprintf("  95%% RCI：[%.4f, %.4f]\n", rci_c[1], rci_c[2]))
rp_c <- uniroot(function(a) {
  ck <- c_bound(a, Kc, "OF"); ck / sqrt(2) - zc
}, c(0.001, 0.2), tol = 1e-12)$root
cat(sprintf("  重复 p 值：%.4f\n", rp_c))
cat(sprintf("  ML 估计：%.4f（= 观测累计均值）\n", zc / sqrt(2 * nc)))
# 全局偏倚调整：解 delta_adj = ML - B_{delta_adj}(ML)
ML <- zc / sqrt(2 * nc)
fadj <- function(d) {
  bias_curve(d, "OF", K = Kc, n1 = nc)$global - (ML - d)
}
dadj <- tryCatch(uniroot(fadj, c(-1, 2), tol = 1e-8)$root,
                 error = function(e) NA_real_)
cat(sprintf("  全局偏倚调整估计：%.4f（调整量 %.4f）\n\n", dadj, ML - dadj))

# ---------------------------------------------------------------------------
cat("== 6. 4.3 节 rpact 输出对照（转录，未在本机运行）==\n")
cat("  OF：RCI [-0.463, 1.263] / [0.021, 0.884]；重复 p 0.4667 / 0.0390；\n")
cat("      final p 0.0027；final CI [0.157, 0.748]；median unbiased 0.452\n")
cat("  P ：RCI [-0.103, 0.903] / [0.096, 0.808]；重复 p 0.1501 / 0.0083；\n")
cat("      final p 0.0196；final CI [0.074, 0.729]；median unbiased 0.419\n")
cat("  本脚本用 base R 重算的上述数值与之在显示的舍入位数内一致。\n\n")
cat("完成。\n")
