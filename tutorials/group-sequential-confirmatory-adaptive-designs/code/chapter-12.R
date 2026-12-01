# =====================================================================
# chapter-12.R  第 12 章 应用与案例研究（含软件附录）  复算脚本
# 教学实现，不是原书代码
#
# 依赖：base R + mvtnorm（只用于多元 t 分布的累积概率）。
# 第 8 节的富集设计模拟为教学构造，不是原书表 12.3 的复现。
# 原书表 12.1/12.2 的数值例子、整体 p 值与重复置信区间在本脚本中复算；
# 表 12.3 的 rpact 模拟结果未复现，正文按原书数值引用。
# =====================================================================

cat("=====================================================================\n")
cat(" chapter-12.R  第 12 章 应用与案例研究（含软件附录）  复算脚本\n")
cat(" 教学实现，不是原书代码\n")
cat("=====================================================================\n\n")

suppressMessages(library(mvtnorm))

## == 0. 环境 ==========================================================
cat("== 0. 环境 ==\n")
cat(R.version.string, "\n")
cat("mvtnorm", as.character(packageVersion("mvtnorm")), "（多元 t 累积概率）\n")
cat("第 8 节模拟固定种子 20261119；其余各节为确定性计算。\n\n")

## == 1. Wang-Tsiatis 设计常数（Delta=0.25，K=2，单侧 alpha=0.025）===
cat("== 1. Wang-Tsiatis 设计常数（Delta=0.25，K=2，单侧 alpha=0.025）==\n")
alpha <- 0.025; Delta <- 0.25; K <- 2
wtC <- function(a, Delta = 0.25, K = 2) {
  f <- function(C) {
    u <- C * (1:K)^(Delta - 0.5)
    1 - as.numeric(pmvnorm(upper = u,
      corr = outer(1:K, 1:K, function(i, j) sqrt(pmin(i, j) / pmax(i, j)))))
  }
  uniroot(function(C) f(C) - a, c(0.5, 10))$root
}
C0 <- wtC(alpha)
u  <- C0 * (1:2)^(Delta - 0.5)
alpha1 <- 1 - pnorm(u[1]); c2 <- 1 - pnorm(u[2])
cat(sprintf("  边界 u_k = C*k^(Delta-0.5)：C = %.4f\n", C0))
cat(sprintf("  u1 = %.3f，u2 = %.3f\n", u[1], u[2]))
cat(sprintf("  alpha1 = 1-Phi(u1) = %.5f，c = 1-Phi(u2) = %.4f\n", alpha1, c2))
cat("  原书：alpha1=0.00768，c=0.0208（即 u1=2.424，u2=2.038）。\n\n")

## == 2. 表 12.1：第一阶段 =============================================
cat("== 2. 表 12.1：第一阶段（三臂 + 对照，方差未知）==\n")
x  <- c(1.1, 1.4, 2.7, 2.6)          # 对照、臂1、臂2、臂3
s  <- c(1.8, 2.1, 2.5, 2.3)
n  <- c(22, 18, 23, 21)
df1 <- sum(n - 1)
sh1 <- sqrt(sum((n - 1) * s^2) / df1)
t1 <- (x[-1] - x[1]) / (sh1 * sqrt(1 / n[1] + 1 / n[-1]))
p1 <- 1 - pt(t1, df1)
r  <- n[-1] / n[1]
cat(sprintf("  合并标准差 sigma_hat = %.3f，df = %d\n", sh1, df1))
cat("  t_j：", sprintf("%.3f", t1), "\n")
cat("  p_j：", sprintf("%.4f", p1), "\n")
cat("  r_j = n_j/n_0：", sprintf("%.4f", r), "\n")

SIG <- function(rr) { v <- sqrt(rr / (1 + rr)); M <- outer(v, v); diag(M) <- 1; M }
dun1 <- function(maxz, rr, df)
  1 - as.numeric(pmvt(lower = rep(-Inf, length(rr)), upper = rep(maxz, length(rr)),
                      df = df, corr = SIG(rr), algorithm = "TVPACK"))
pg <- dun1(max(t1), r, df1)
cat(sprintf("  Dunnett 全局 p（(12.3)/(12.4)，max t = %.3f）：%.5f（原书 0.0224）\n", max(t1), pg))
cat(sprintf("  Phi^{-1}(1-p) = %.3f < u1 = %.3f：第一阶段不拒绝全局假设\n",
            qnorm(1 - pg), u[1]))
p12 <- dun1(max(t1[1:2]), r[1:2], df1)
p13 <- dun1(max(t1[c(1, 3)]), r[c(1, 3)], df1)
p23 <- dun1(max(t1[2:3]), r[2:3], df1)
cat(sprintf("  第一阶段交集 p：{1,2}=%.4f  {1,3}=%.4f  {2,3}=%.4f\n", p12, p13, p23))
ps <- sort(p1)
cat(sprintf("  全局假设的其他检验：Bonferroni=%.4f  Sidak=%.4f  Simes=%.4f\n",
            min(1, 3 * min(p1)), 1 - (1 - min(p1))^3,
            min(3 * ps[1], 3 / 2 * ps[2], ps[3])))
cat("  都大于 alpha1=0.00768（等价地反正态变换值都小于 u1），第一阶段均不显著。\n\n")

## == 3. 表 12.2：第二阶段 =============================================
cat("== 3. 表 12.2：第二阶段（臂 1 被剔除，只保留对照、臂 2、臂 3）==\n")
x2 <- c(1.3, NA, 2.3, 2.1); s2 <- c(2.1, NA, 2.2, 1.8); n2 <- c(17, NA, 19, 22)
ii <- c(1, 3, 4)
df2 <- sum(n2[ii] - 1)
sh2 <- sqrt(sum((n2[ii] - 1) * s2[ii]^2) / df2)
t2 <- (x2[ii][-1] - x2[1]) / (sh2 * sqrt(1 / n2[1] + 1 / n2[ii][-1]))
p2 <- 1 - pt(t2, df2)
r2 <- n2[ii][-1] / n2[1]
cat(sprintf("  合并标准差 sigma_hat = %.3f，df = %d\n", sh2, df2))
cat("  t_j：", sprintf("%.3f", t2), "\n")
cat("  p_j：", sprintf("%.4f", p2), "\n")
cat("  r_j：", sprintf("%.4f", r2), "\n")
pg2 <- dun1(max(t2), r2, df2)
cat(sprintf("  仅第二阶段数据的 Dunnett p（max t = %.3f）：%.4f\n\n", max(t2), pg2))

## == 4. 反正态组合检验（闭合系统）====================================
cat("== 4. 反正态组合检验（非加权，w1=w2=1/sqrt(2)）==\n")
z <- function(p) qnorm(1 - p)
zgl <- (z(pg) + z(pg2)) / sqrt(2)
z12 <- (z(p12) + z(p2[1])) / sqrt(2)
z13 <- (z(p13) + z(p2[2])) / sqrt(2)
z23 <- (z(p23) + z(pg2)) / sqrt(2)
zH2 <- (z(p1[2]) + z(p2[1])) / sqrt(2)
zH3 <- (z(p1[3]) + z(p2[2])) / sqrt(2)
cat(sprintf("  全局 {1,2,3}：(% .3f + % .3f)/sqrt(2) = %.3f\n", z(pg), z(pg2), zgl))
cat(sprintf("  {1,2}：%.3f；{1,3}：%.3f；{2,3}：%.3f\n", z12, z13, z23))
cat(sprintf("  H0^2 自身：%.3f；H0^3 自身：%.3f\n", zH2, zH3))
cat(sprintf("  第二阶段边界 u2 = %.3f；上面六条组合统计量都超过它。\n", u[2]))
cat("  闭合原则：H0^2 需 {1,2},{2,3},{1,2,3},{2} 全拒绝；H0^3 需 {1,3},{2,3},{1,2,3},{3} 全拒绝。\n")
cat("  结论：拒绝 H0^2 与 H0^3；H0^1 因臂 1 已剔除、没有第二阶段数据，不作检验。\n\n")

## 核对书中练习：换用 Bonferroni / Sidak / Simes 交集检验，决策是否相同
bon <- function(ps) min(1, length(ps) * min(ps))
sidak <- function(ps) 1 - (1 - min(ps))^length(ps)
simesp <- function(ps) { o <- sort(ps); min(length(ps) / seq_along(o) * o) }
cat("  核对（选臂 2、3；第二阶段按 |J∩S| 调整）：\n")
p2arm <- c(NA, p2[1], p2[2])   # 按臂号 1..3 索引；臂 1 无第二阶段数据
for (S in list(c(1,2), c(1,3), c(2,3))) {
  J2 <- intersect(S, c(2,3))
  if (!length(J2)) next
  q2 <- p2arm[J2]
  vals <- c(
    Bonf = (z(bon(p1[S])) + z(bon(q2))) / sqrt(2),
    Sidak = (z(sidak(p1[S])) + z(sidak(q2))) / sqrt(2),
    Simes = (z(simesp(p1[S])) + z(simesp(q2))) / sqrt(2)
  )
  cat(sprintf("    J={%s}：Bonf %.3f，Sidak %.3f，Simes %.3f（边界 2.038）\n",
              paste(S, collapse = ","), vals[1], vals[2], vals[3]))
}
cat("  三种交集检验的组合统计量也都超过 2.038，拒绝决策与 Dunnett 相同。\n\n")

## == 5. 整体（重复）p 值 ==============================================
cat("== 5. 整体（重复）p 值：对 alpha 做二分搜索 ==\n")
overall_p <- function(zs) {
  f <- function(a) {
    uu <- wtC(a) * (1:2)^(Delta - 0.5)
    as.numeric(all(zs > uu[2]))
  }
  if (!f(0.2)) return(NA_real_)
  uniroot(function(a) f(a) - 0.5, c(1e-8, 0.2))$root
}
pov2 <- overall_p(c(z12, z23, zgl, zH2))
pov3 <- overall_p(c(z13, z23, zgl, zH3))
cat(sprintf("  H0^2 的整体 p = %.5f -> %.4f（最紧的一条是全局：%.3f）\n", pov2, pov2,
            min(c(z12, z23, zgl, zH2))))
cat(sprintf("  H0^3 的整体 p = %.5f -> %.4f（最紧的一条是 {1,3}：%.3f）\n", pov3, pov3,
            min(c(z13, z23, zgl, zH3))))
cat(sprintf("  核对：alpha=%.5f 时 u2=%.3f；alpha=%.5f 时 u2=%.3f（原书 2.242 与 2.228）。\n",
            pov2, wtC(pov2) * 2^(-0.25), pov3, wtC(pov3) * 2^(-0.25)))
cat("  两者都小于 0.025，与拒绝决策完全一致。\n\n")

## == 6. 重复置信区间（rpact 风格的单步校正反演）=====================
cat("== 6. 重复置信区间（单步校正 p 值 + 反正态组合 + 二分）==\n")
cat("  对 H0^j(delta)：第一阶段用 |t_j(delta)| 代入全等参数的 Dunnett cdf，\n")
cat("  第二阶段用所选集合（臂 2、3）的同一形式；组合统计量低于 u2 的 delta 集合即 CI。\n")
Fd <- function(v, rr, df)
  as.numeric(pmvt(lower = rep(-Inf, length(rr)), upper = rep(v, length(rr)),
                  df = df, corr = SIG(rr), algorithm = "TVPACK"))
zabs <- function(delta, j) {
  tA <- (x[j + 1] - x[1] - delta) / (sh1 * sqrt(1 / n[1] + 1 / n[j + 1]))
  tB <- (x2[j + 1] - x2[1] - delta) / (sh2 * sqrt(1 / n2[1] + 1 / n2[j + 1]))
  pA <- 1 - Fd(abs(tA), r, df1)
  pB <- 1 - Fd(abs(tB), r2, df2)
  (z(pA) + z(pB)) / sqrt(2)
}
crossings <- function(f, lo, hi, n = 600) {
  g <- seq(lo, hi, length.out = n)
  v <- sapply(g, f)
  idx <- which(v[-1] * v[-length(v)] < 0)
  sapply(idx, function(k) uniroot(f, c(g[k], g[k + 1]))$root)
}
for (j in 2:3) {
  rr <- crossings(function(d) zabs(d, j) - u[2], -2, 6)
  cat(sprintf("  臂 %d 的 95%% 重复 CI：(%.3f; %.3f)\n", j, min(rr), max(rr)))
}
cat("  原书：臂 2 (0.092; 2.534)，臂 3 (-0.060; 2.373)。\n")
cat("  注意：臂 3 的 CI 含 0，尽管 H0^3 被拒绝；这是单步调整 RCI 的已知不良性质。\n")
## 对照：书上明确写出的 Bonferroni 单臂公式（第一阶段乘 G=3，第二阶段不校正）
zbon <- function(delta, j) {
  ta <- (x[j + 1] - x[1] - delta) / (sh1 * sqrt(1 / n[1] + 1 / n[j + 1]))
  tb <- (x2[j + 1] - x2[1] - delta) / (sh2 * sqrt(1 / n2[1] + 1 / n2[j + 1]))
  pa <- min(1, 3 * 2 * (1 - pt(abs(ta), df1)))   # 第一阶段：双侧边际 p 乘 3
  pb <- 2 * (1 - pt(abs(tb), df2))               # 第二阶段：不校正
  (z(pa) + z(pb)) / sqrt(2)
}
for (j in 2:3) {
  rr <- crossings(function(d) zbon(d, j) - u[2], -2, 6)
  cat(sprintf("  Bonferroni 双侧单步校正的 CI（对照，本讲义变体）：臂 %d (%.3f; %.3f)\n",
              j, min(rr), max(rr)))
}
cat("  两种单步形式并不等价：rpact 用全等参数 Dunnett cdf 的绝对值，\n")
cat("  上面的对照改用 3*双侧边际 t 概率，区间明显更宽。\n")
cat("  书中明确提醒：Bonferroni 与反正态组合联用时校正 p 可能被截到 1，\n")
cat("  从而产生隐含的无效性停止（第 12.1.1 节），置信区间也随之退化。\n\n")

## == 7. I-SPY 2 的样本量（式 (5.14)）=================================
cat("== 7. I-SPY 2 富集设计的样本量（式 (5.14)）==\n")
pi1 <- 0.3 + 0.2; pi2 <- 0.3; pbar <- (pi1 + pi2) / 2
n1f <- (qnorm(1 - 0.0125) * sqrt(2 * pbar * (1 - pbar)) +
        qnorm(0.9) * sqrt(pi1 * (1 - pi1) + pi2 * (1 - pi2)))^2 / (pi1 - pi2)^2
cat(sprintf("  对照 pCR=0.30，试验组 pCR=0.50，单侧 alpha=0.0125，power=90%%\n"))
cat(sprintf("  每组 n = %.2f，取整后两组共 %d 人（原书 294）。\n\n",
            n1f, 2 * ceiling(n1f)))

## == 8. 教学模拟：富集设计（不是表 12.3 的复现）=====================
cat("== 8. 教学模拟：带一个亚群的富集设计（教学构造，非原书数据）==\n")
cat("  全人群 F（HER2-）300 人，期中 150 人；S=TNBC，占 54%；\n")
cat("  对照 pCR：S 0.34，Sbar 0.23；epsilon=0.1 的三向选择规则；\n")
cat("  Simes 交集检验 + 非加权反正态组合；B=4000；种子 20261119。\n")
cat("  注意：选择规则与 rpact 的实现不完全相同，数值不可与表 12.3 逐行对照。\n\n")
set.seed(20261119)
B <- 4000; pS <- 0.54
simes <- function(p) { m <- length(p); ps <- sort(p); min(m / seq_len(m) * ps) }
combz <- function(p1, p2) (qnorm(1 - p1) + qnorm(1 - p2)) / sqrt(2)
zfun <- function(y1, n1, y0, n0) {
  p1 <- y1 / n1; p0 <- y0 / n0; pp <- (y1 + y0) / (n1 + n0)
  (p1 - p0) / sqrt(pp * (1 - pp) * (1 / n1 + 1 / n0))
}
run_enrich <- function(dS, dSb) {
  nSt <- rbinom(B, 75, pS); nSc <- rbinom(B, 75, pS)
  nSbt <- 75 - nSt; nSbc <- 75 - nSc
  ySt <- rbinom(B, nSt, 0.34 + dS); ySc <- rbinom(B, nSc, 0.34)
  ySbt <- rbinom(B, nSbt, 0.23 + dSb); ySbc <- rbinom(B, nSbc, 0.23)
  zS <- zfun(ySt, nSt, ySc, nSc); zF <- zfun(ySt + ySbt, 75, ySc + ySbc, 75)
  pS1 <- 1 - pnorm(zS); pF1 <- 1 - pnorm(zF)
  dSobs <- ySt / nSt - ySc / nSc; dSobs[is.nan(dSobs)] <- 0
  dSbobs <- ySbt / nSbt - ySbc / nSbc; dSbobs[is.nan(dSbobs)] <- 0
  diff <- dSobs - dSbobs
  selS <- diff >= 0.1; selF <- diff <= -0.1; both <- abs(diff) < 0.1
  nSt2 <- rbinom(B, 75, pS); nSc2 <- rbinom(B, 75, pS)
  nSbt2 <- 75 - nSt2; nSbc2 <- 75 - nSc2
  ySt2 <- rbinom(B, nSt2, 0.34 + dS); ySc2 <- rbinom(B, nSc2, 0.34)
  ySbt2 <- rbinom(B, nSbt2, 0.23 + dSb); ySbc2 <- rbinom(B, nSbc2, 0.23)
  zS2 <- zfun(ySt2, nSt2, ySc2, nSc2); zF2 <- zfun(ySt2 + ySbt2, 75, ySc2 + ySbc2, 75)
  pS2 <- 1 - pnorm(zS2); pF2 <- 1 - pnorm(zF2)
  p1SF <- apply(cbind(pS1, pF1), 1, simes)
  p2SF <- numeric(B)
  p2SF[both] <- apply(cbind(pS2, pF2)[both, , drop = FALSE], 1, simes)
  p2SF[selS] <- pS2[selS]; p2SF[selF] <- pF2[selF]
  zS_el <- combz(pS1, pS2); zF_el <- combz(pF1, pF2); zSF <- combz(p1SF, p2SF)
  rejS <- (both | selS) & (zS_el >= u[2]) & (zSF >= u[2])
  rejF <- (both | selF) & (zF_el >= u[2]) & (zSF >= u[2])
  c(power = mean(rejS | rejF), rF = mean(rejF), rS = mean(rejS),
    selF = mean(both | selF), selS = mean(both | selS),
    sel1 = mean(selS | selF))
}
cat("  dS    dSbar   power  P(拒F)  P(拒S)  P(选F)  P(选S)  P(只选1集)\n")
grid <- expand.grid(dS = seq(0, 0.30, by = 0.05), dSb = c(0, 0.10, 0.20))
simt <- matrix(NA_real_, nrow(grid), 6)
for (i in seq_len(nrow(grid))) {
  rr <- run_enrich(grid$dS[i], grid$dSb[i])
  simt[i, ] <- rr
  cat(sprintf("  %.2f  %.2f    %.3f  %.3f   %.3f   %.3f   %.3f   %.3f\n",
              grid$dS[i], grid$dSb[i], rr[1], rr[2], rr[3], rr[4], rr[5], rr[6]))
}
cat("  读法：全局零配置下 power≈0.02，P(拒S) 与 P(拒F) 都在 0.025 以内（强控制）；\n")
cat("        效应增大时效能上升；本教学模拟的选择概率与表 12.3 不同，仅作结构示意。\n")
cat("  图形用数据（power，按 dSbar 分组）：\n")
for (b in c(0, 0.10, 0.20)) {
  sub <- simt[grid$dSb == b, 1]
  cat(sprintf("    dSbar=%.2f: %s\n", b, paste(sprintf("%.3f", sub), collapse = " ")))
}
cat("    dS 网格：", paste(sprintf("%.2f", seq(0, 0.30, by = 0.05)), collapse = " "), "\n\n")

## == 9. 软件说明 ======================================================
cat("== 9. 软件说明 ==\n")
cat("  原书第 12 章的计算主要用 rpact（getDesignInverseNormal、getDataset、\n")
cat("  getAnalysisResults、getConditionalDunnett、getSimulationMultiArmMeans、\n")
cat("  getSimulationEnrichmentMeans 等）。本脚本没有安装 rpact，而是用 base R + \n")
cat("  mvtnorm 独立复算；表 12.3 的 10,000 次 rpact 模拟未复现。\n")
cat("  软件附录列出的包：adaptTest、ADCT、adestr、adoptr、asd、gMCP、GroupSeq、\n")
cat("  gsbDesign、gsDesign/gsDesign2、ldbounds、Mediana、PwrGSD、rpact、seqmon；\n")
cat("  SAS 有 SEQ/SEQSCALE/SEQSHIFT（SAS/IML）与 SEQDESIGN/SEQTEST；\n")
cat("  商业软件有 ADDPLAN、East、nQuery、PASS；RCTDesign 不在 CRAN。\n\n")

cat("完成。\n")
