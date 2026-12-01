# =====================================================================
# chapter-11.R  第 11 章 自适应设计中的多重检验  复算脚本
# 教学实现，不是原书代码
#
# 依赖：base R。第 3 节的模拟为教学构造，不是原书数据。
# 原书第 11 章没有数值算例；本脚本用构造的 p 值与模拟演示闭合原则
# 与自适应闭合检验的运行方式。
# =====================================================================

cat("=====================================================================\n")
cat(" chapter-11.R  第 11 章 自适应设计中的多重检验  复算脚本\n")
cat(" 教学实现，不是原书代码\n")
cat("=====================================================================\n\n")

## == 0. 环境 ==========================================================
cat("== 0. 环境 ==\n")
cat(R.version.string, "\n")
cat("本脚本只用 base R；模拟部分固定种子 20261119\n\n")

## == 1. 闭合原则：G=3 的算例 =========================================
cat("== 1. 闭合原则（G=3，局部 Bonferroni 检验，单侧 alpha=0.025）==\n")
G <- 3
alpha <- 0.025
p <- c(0.004, 0.018, 0.300)
subsets <- list()
for (m in 1:(2^G - 1)) subsets[[m]] <- which(bitwAnd(m, 2^(0:(G - 1))) > 0)
pJ <- sapply(subsets, function(S) min(1, length(S) * min(p[S])))
names(pJ) <- sapply(subsets, function(S) paste0("{", paste(S, collapse = ","), "}"))
cat("  元素 p 值：", sprintf("%.3f", p), "\n")
cat("  交集假设的局部 p 值：\n")
for (nm in names(pJ)) cat(sprintf("    H0^%s: %.4f%s\n", nm, pJ[nm],
                                  ifelse(pJ[nm] <= alpha, "  <- 拒绝", "")))

# 闭合决策：H_j 要求所有包含 j 的超集都被拒绝
rej_elem <- sapply(1:G, function(j) {
  js <- which(sapply(subsets, function(S) j %in% S))
  all(pJ[js] <= alpha)
})
cat("  元素假设决策：", ifelse(rej_elem, "拒绝", "保留"), "\n")
cat("  与 Holm 对照：\n")
o <- order(p)
thr <- alpha / (G:1)
holm <- logical(G); stop <- FALSE
for (k in 1:G) {
  if (!stop && p[o[k]] <= thr[k]) holm[o[k]] <- TRUE else stop <- TRUE
}
cat("    Holm 调整后拒绝：", ifelse(holm, "拒绝", "保留"), "\n")
cat("    与闭合 + Bonferroni 是否一致：", identical(rej_elem, holm), "\n")
cat("  注：闭合原则允许每个交集用不同检验；用 Bonferroni 时恰为 Holm。\n\n")

## == 2. 自适应闭合检验：G=2 =========================================
cat("== 2. 自适应闭合检验（G=2，Fisher 组合，单侧 alpha=0.025）==\n")
cF <- exp(-qchisq(1 - alpha, 4) / 2)
cat(sprintf("  Fisher 临界值 c = exp(-chi2_{4,0.975}/2) = %.6f\n", cF))

ada2 <- function(p11, p21, p12, p22, remove = FALSE, alpha1 = cF, alpha0 = 1, c = cF) {
  pI1 <- min(1, 2 * min(p11, p21))
  pI2 <- min(1, 2 * min(p12, p22))
  C11 <- p11 * p12; C22 <- p21 * p22; CI <- pI1 * pI2
  # Fisher 组合的拒绝规则：p1<=alpha1 期中拒绝；p1>=alpha0 保留；
  # 否则 p1*p2<=c 时拒绝。alpha0=1 时最后一条覆盖 p1<1 的全部情形。
  test <- function(a, b) (a <= alpha1) || (a < alpha0 && a * b <= c)
  if (remove) {
    # H1 被移除；H2 的交集检验在第二阶段用 p22（(11.1) 的 J\E = {2}）
    h2 <- test(p21, p22) && test(pI1, p22)
    h1 <- NA
  } else {
    h1 <- test(p11, p12) && test(pI1, pI2)
    h2 <- test(p21, p22) && test(pI1, pI2)
  }
  list(pI1 = pI1, pI2 = pI2, C11 = C11, C22 = C22, CI = CI,
       h1 = h1, h2 = h2)
}
cat("\n  例 2.1（不移除）：p11=0.010, p21=0.050, p12=0.020, p22=0.100\n")
r <- ada2(0.010, 0.050, 0.020, 0.100)
cat(sprintf("    pI1=%.3f, pI2=%.3f; C11=%.6f, C22=%.6f, CI=%.6f\n",
            r$pI1, r$pI2, r$C11, r$C22, r$CI))
cat(sprintf("    H1: C11<=c 且 CI<=c -> %s；H2: C22<=c 且 CI<=c -> %s\n",
            ifelse(r$h1, "拒绝", "保留"), ifelse(r$h2, "拒绝", "保留")))
cat("    条件错误函数核对：A(p11)=c/p11=", sprintf("%.4f", cF / 0.010),
    "，p12=0.020 <= A -> ", r$h1, "\n")

cat("\n  例 2.2（在期中移除 H1）：p11=0.020, p21=0.020, p12=0.300, p22=0.050\n")
r2 <- ada2(0.020, 0.020, 0.300, 0.050, remove = TRUE)
cat(sprintf("    H1 自身：C11=%.6f > c，H1 不拒绝；期中移除之\n", 0.020 * 0.300))
cat(sprintf("    H2 的交集条件用 p22：pI1*p22 = %.6f <= c -> %s\n",
            r2$pI1 * 0.050, ifelse(r2$h2, "拒绝", "保留")))
pI2x <- min(1, 2 * min(0.300, 0.050))
cat(sprintf("    若不移除、仍用交集 pI2=%.3f：pI1*pI2 = %.6f -> %s\n",
            pI2x, r2$pI1 * pI2x,
            ifelse(ada2(0.020, 0.020, 0.300, 0.050)$h2, "拒绝", "保留")))
cat("    移除后交集检验更宽（p22 < pI2），这正是 (11.1) 的效能来源。\n")

cat("\n  例 2.3（期中早期拒绝）：p11=0.0015, p21=0.300\n")
r3 <- ada2(0.0015, 0.300, 0.500, 0.500)
cat(sprintf("    pI1=%.4f <= c -> 交集假设期中拒绝，A(pI1)=1；\n", r3$pI1))
cat(sprintf("    p11=%.4f <= c -> H1 自身也期中拒绝；\n", 0.0015))
cat(sprintf("    H1: C11=%.6f, CI=%.6f -> %s（自身与交集都在期中过线）\n",
            r3$C11, r3$CI, ifelse(r3$h1, "拒绝", "保留")))
cat("    H2: H1 的早期拒绝不自动拒绝 H2；H2 仍需自身与交集都显著。\n")
cat(sprintf("      C22=%.6f, CI=%.6f -> %s\n", r3$C22, r3$CI,
            ifelse(r3$h2, "拒绝", "保留")))
cat("\n  例 2.3b（反例对照）：p11=0.006, p21=0.300\n")
r3b <- ada2(0.006, 0.300, 0.500, 0.500)
cat(sprintf("    pI1=%.4f > c -> 交集未在期中过线；\n", r3b$pI1))
cat(sprintf("    H1: C11=%.6f > c, CI=%.6f > c -> %s；\n",
            r3b$C11, r3b$CI, ifelse(r3b$h1, "拒绝", "保留")))
cat("      注意 p11=0.006 若单独检验远小于 0.025，但闭合原则要求交集也显著。\n")
cat("      这正是老话「先看全局」：元素假设被多重性调整「扣住」了。\n")

cat("\n  例 2.4（交集显著但元素自身不显著）p11=0.010, p21=0.005,\n")
cat("        p12=0.500, p22=0.001\n")
r4 <- ada2(0.010, 0.005, 0.500, 0.001)
cat(sprintf("    pI1=%.4f, pI2=%.4f; CI=%.6f <= c（交集拒绝）\n",
            r4$pI1, r4$pI2, r4$CI))
cat(sprintf("    H1: C11=%.6f > c -> %s（闭合不允许仅凭交集拒绝 H1）\n",
            r4$C11, ifelse(r4$h1, "拒绝", "保留")))
cat(sprintf("    H2: C22=%.6f <= c 且 CI<=c -> %s\n",
            r4$C22, ifelse(r4$h2, "拒绝", "保留")))
cat("    读法：闭合原则要求元素假设自身也被拒绝；不能只看交集。\n\n")

## == 3. 模拟：选择后的 FWER 与效能 =================================
cat("== 3. 模拟（G=3，两阶段，教学构造）==\n")
cat("  设计：alpha=0.025，Fisher c=0.003804，期中选 p1 最小的臂，\n")
cat("  第二阶段只检验所选臂；剩余假设按 (11.1) 从交集检验中移除。\n")
cat("  比较：naive（对所选臂用合并 z 的普通检验）、adaptive closed、\n")
cat("        no-selection closure、Holm、Bonferroni。B=20000。\n\n")
B <- 20000
set.seed(20261119)
subs <- list(); for (m in 1:(2^G - 1)) subs[[m]] <- which(bitwAnd(m, 2^(0:(G - 1))) > 0)
SZ <- sapply(subs, length)
IND <- sapply(subs, function(S) as.numeric(1:G %in% S))

closure_rej <- function(p1, p2, c = cF) {
  pJ1 <- matrix(0, nrow(p1), length(subs))
  pJ2 <- pJ1
  for (m in seq_along(subs)) {
    S <- subs[[m]]
    pJ1[, m] <- pmin(1, length(S) * apply(p1[, S, drop = FALSE], 1, min))
    pJ2[, m] <- pmin(1, length(S) * apply(p2[, S, drop = FALSE], 1, min))
  }
  Cok <- pJ1 * pJ2 <= c
  R <- matrix(FALSE, nrow(p1), G)
  for (j in 1:G) {
    js <- which(IND[j, ] == 1)
    R[, j] <- rowSums(Cok[, js, drop = FALSE]) == length(js)
  }
  R
}

run_sim <- function(delta) {
  z1 <- matrix(rnorm(B * G), B, G) + matrix(delta, B, G, byrow = TRUE)
  z2 <- matrix(rnorm(B * G), B, G) + matrix(delta, B, G, byrow = TRUE)
  p1 <- 1 - pnorm(z1); p2 <- 1 - pnorm(z2)
  s <- max.col(-p1)
  Rns <- closure_rej(p1, p2)
  pJ1 <- matrix(0, B, length(subs))
  for (m in seq_along(subs)) {
    S <- subs[[m]]
    pJ1[, m] <- pmin(1, length(S) * apply(p1[, S, drop = FALSE], 1, min))
  }
  Rad <- matrix(FALSE, B, G)
  for (j in 1:G) {
    rows <- which(s == j)
    if (!length(rows)) next
    js <- which(IND[j, ] == 1)
    mx <- apply(pJ1[rows, js, drop = FALSE], 1, max)
    Rad[rows, j] <- mx * p2[rows, j] <= cF
  }
  zc <- (z1 + z2) / sqrt(2); pc <- 1 - pnorm(zc)
  Rnaive <- matrix(FALSE, B, G)
  Rnaive[cbind(1:B, s)] <- pc[cbind(1:B, s)] <= alpha
  o <- t(apply(pc, 1, order)); ps <- t(apply(pc, 1, sort))
  thr <- alpha / (G:1)
  Rh <- matrix(FALSE, B, G); prev <- rep(TRUE, B)
  for (k in 1:G) {
    ok <- prev & (ps[, k] <= thr[k])
    Rh[cbind(1:B, o[, k])] <- ok
    prev <- ok
  }
  Rb <- pc <= alpha / G
  list(Rns = Rns, Rad = Rad, Rnaive = Rnaive, Rh = Rh, Rb = Rb)
}

fwer <- function(R, true) {
  if (any(!true)) mean(rowSums(R[, !true, drop = FALSE]) > 0) else mean(rowSums(R) > 0)
}
powr <- function(R, true) {
  if (any(true)) mean(rowSums(R[, true, drop = FALSE]) > 0) else mean(rowSums(R) > 0)
}

cat("  delta         FWER: naive  adacl  nosel  Holm   Bonf | Power: naive  adacl  nosel  Holm   Bonf\n")
for (delta in list(c(0, 0, 0), c(2, 0, 0), c(2.5, 0, 0), c(2.5, 2.5, 0))) {
  r <- run_sim(delta); true <- delta != 0
  cat(sprintf("  (%s)%s  %.4f %.4f %.4f %.4f %.4f |  %.4f %.4f %.4f %.4f %.4f\n",
              paste(delta, collapse = ","),
              paste(rep(" ", max(0, 12 - nchar(paste(delta, collapse = ",")))), collapse = ""),
              fwer(r$Rnaive, true), fwer(r$Rad, true), fwer(r$Rns, true),
              fwer(r$Rh, true), fwer(r$Rb, true),
              powr(r$Rnaive, true), powr(r$Rad, true), powr(r$Rns, true),
              powr(r$Rh, true), powr(r$Rb, true)))
}
cat("  读法：全局原假设下 naive 的 FWER 约 0.064，超过 0.025；\n")
cat("        自适应闭合检验约 0.024，控制住；代价是效能低于 naive。\n")
cat("        Holm/Bonferroni 也控制，但自适应闭合允许期中选臂与移除假设。\n\n")

## == 4. 案例 11.1：三臂选择 =========================================
cat("== 4. 案例 11.1（三臂 vs 对照，期中选臂，教学构造）==\n")
p1c <- c(0.010, 0.025, 0.400)
p2c <- 0.100
pJ1c <- sapply(subs, function(S) min(1, length(S) * min(p1c[S])))
names(pJ1c) <- sapply(subs, function(S) paste0("{", paste(S, collapse = ","), "}"))
cat("  第一阶段 p：", sprintf("%.3f", p1c), "；选臂 1（p 最小）\n")
cat("  第一阶段交集 p（Bonferroni）：\n")
for (nm in names(pJ1c)) cat(sprintf("    %s: %.3f\n", nm, pJ1c[nm]))
cat(sprintf("  第二阶段所选臂 p2 = %.3f\n", p2c))
cond <- c("J={1}" = unname(p1c[1] * p2c),
          "J={1,2}" = unname(pJ1c["{1,2}"] * p2c),
          "J={1,3}" = unname(pJ1c["{1,3}"] * p2c),
          "J={1,2,3}" = unname(pJ1c["{1,2,3}"] * p2c))
cat("  对 H1 的四条组合检验（(11.1) 的 J 取所有含 1 的集合）：\n")
for (nm in names(cond)) cat(sprintf("    %s: C = %.6f %s c=%.6f\n", nm, cond[nm],
                                    ifelse(cond[nm] <= cF, "<=", ">"), cF))
cat("  结论：", ifelse(all(cond <= cF), "拒绝 H1", "不拒绝 H1"), "\n")
cat("  拆开看（p2=0.100）：元素自身 C=p11*p2=", sprintf("%.6f", 0.010 * 0.100),
    "；最紧的一条是全局交集 C=pJ1*p2=", sprintf("%.6f", pJ1c["{1,2,3}"] * 0.100),
    "。\n")
cat("    四条都 <= c，故 H1 拒绝；若最大的一条 > c，闭合原则就不允许拒绝 H1。\n")
cat("    换句话说，多重性调整把「全局交集必须显著」作为元素拒绝的前提。\n")
cat("  若第二阶段 p2=0.020：\n")
cond2 <- unname(cond) / 0.100 * 0.020
names(cond2) <- names(cond)
for (nm in names(cond2)) cat(sprintf("    %s: C = %.6f %s c=%.6f\n", nm, cond2[nm],
                                     ifelse(cond2[nm] <= cF, "<=", ">"), cF))
cat("  结论：", ifelse(all(cond2 <= cF), "拒绝 H1", "不拒绝 H1"), "\n")
cat("  p2 更小，四条余量更大；若把 p2 调到 0.300，元素自身 C=0.0030，\n")
cat("  仍 <= c，但全局交集 C=0.0090 > c，H1 会被保留。\n\n")

## == 4b. 与 Holm 的数值对照 ==========================================
cat("== 4b. 同一组第一阶段 p 值的固定样本 Holm 对照 ==\n")
cat("  若把两阶段当作单次分析（假设 p = p1 用于演示），Holm 的逐步阈值：\n")
ord <- order(p1c)
for (k in 1:G) cat(sprintf("    第 %d 步：p=%.3f 对 %.4f\n", k, p1c[ord[k]], alpha / (G - k + 1)))
cat("  本组数据：p1=0.010 <= 0.00833? ", p1c[ord[1]] <= alpha/G, "；若第一步失败则全部保留。\n")
cat("  自适应闭合检验不要求第一步跨过 Bonferroni 阈值；它用组合函数与\n")
cat("  第一阶段的信息共同判断，因此期中看到强效应时仍有机会最终拒绝。\n\n")

## == 5. 软件说明 ====================================================
cat("== 5. 软件说明 ==\n")
cat("  原书第 11 章没有数值算例，也没有 rpact 代码；本脚本的 p 值与模拟\n")
cat("  均为教学构造。实际分析可用 rpact 的 getDesignGroupSequential() 与\n")
cat("  getAnalysisResults() 处理单个假设，多重性需自行按闭合原则组织。\n")
cat("  第 12 章会给出多臂与富集设计的软件示例。\n\n")
cat("完成。\n")
