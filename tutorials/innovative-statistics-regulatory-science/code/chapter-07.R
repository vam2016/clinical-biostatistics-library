# ============================================================
# 第 7 章《多重性》复算与教学实现
# ------------------------------------------------------------
# 本书没有随书 R 代码；本脚本是教学实现，不是原书代码/SAS 输出。
# 数字分三类：
#   1) 原书数字：式 (7.1)–(7.6)、表 7.1–7.2，逐项复算并注明印刷页；
#   2) 教学构造：FWER 曲线、Bonferroni/Holm/Hochberg 调整 p 值、
#      表 7.1 决策矩阵的算例；
#   3) 模拟：全局原假设下的 FWER、Dunnett 临界值 c1。
# 运行环境：R 4.6.0，base R。
# ============================================================

cat("============================================================\n")
cat("第 7 章《多重性》复算 —— 教学实现，不是原书代码/SAS 输出\n")
cat("============================================================\n\n")

alpha <- 0.05

# ------------------------------------------------------------
# 1. CWE 与 FWER：独立假定下的膨胀（原书印刷 180 / PDF 203）
# ------------------------------------------------------------
cat("=== 1. CWE 与 FWER（式 FWER=1-(1-alpha)^k；原书印刷 180 / PDF 203）===\n")
cat("原书在 k 个比较、每个 CWE=alpha 时直接写 FWER=1-(1-alpha)^k。\n")
cat("该等式只在各检验独立时成立；相依时 FWER 一般小于该值（Bonferroni 上界仍成立）。\n\n")
ks <- c(1, 2, 5, 10, 20, 50)
tab <- data.frame(k = ks, FWER_indep = 1 - (1 - alpha)^ks)
print(tab, digits = 4, row.names = FALSE)
cat(sprintf("alpha=%.2f、k=20 时，独立假定下 FWER=%.4f（约 %.1f%%）。\n\n",
            alpha, 1 - (1 - alpha)^20, 100 * (1 - (1 - alpha)^20)))

# ------------------------------------------------------------
# 2. Bonferroni / Holm / Hochberg 的调整 p 值（教学构造）
# ------------------------------------------------------------
cat("=== 2. 三种 p 值调整（m=4，alpha=0.05；教学构造）===\n")
pvec <- c(0.001, 0.012, 0.030, 0.049)
m <- length(pvec)
p_sort <- sort(pvec)
bonf <- pmin(1, m * p_sort)
holm_raw <- (m - seq_len(m) + 1) * p_sort
holm <- cummax(holm_raw)
hoch_raw <- (m - seq_len(m) + 1) * p_sort
hoch <- rev(cummin(rev(hoch_raw)))
out <- data.frame(
  p_ordered = p_sort,
  Bonferroni = bonf,
  Holm = holm,
  Hochberg = hoch
)
print(out, digits = 4, row.names = FALSE)
cat(sprintf("拒绝个数：Bonferroni=%d，Holm=%d，Hochberg=%d（alpha=%.2f）。\n",
            sum(bonf <= alpha), sum(holm <= alpha), sum(hoch <= alpha), alpha))
cat("Hochberg 在这个算例中多拒绝两个，说明 step-up 在独立/正相依时通常比 Holm 更有力；\n")
cat("但 Hochberg 在任意相依下不保证 FWER，不能无条件替代 Holm。\n\n")

# ------------------------------------------------------------
# 3. 全局原假设下的 FWER 模拟（m=4，独立 p 值）
# ------------------------------------------------------------
cat("=== 3. 全局原假设下的 FWER 模拟（m=4，100,000 次）===\n")
set.seed(20261116)
nsim <- 100000
pmat <- matrix(runif(nsim * m), ncol = m)
thr <- alpha / (m - seq_len(m) + 1)
bonf_any <- rowSums(pmat <= alpha / m) > 0
holm_any <- apply(pmat, 1, function(pp) min(pp) <= alpha / m)
hoch_any <- apply(pmat, 1, function(pp) {
  ps <- sort(pp)
  any(ps <= thr)
})
cat(sprintf("Bonferroni 至少拒绝一个：%.4f\n", mean(bonf_any)))
cat(sprintf("Holm 至少拒绝一个：    %.4f（全局层面与 Bonferroni 同一事件）\n", mean(holm_any)))
cat(sprintf("Hochberg 至少拒绝一个： %.4f\n", mean(hoch_any)))
cat("三者都接近 0.05；Bonferroni/Holm 的全局事件相同，差别在逐步拒绝后能多拒绝几个。\n\n")

# ------------------------------------------------------------
# 4. 表 7.1 的决策矩阵：一个教学算例（非原书数据）
# ------------------------------------------------------------
cat("=== 4. 表 7.1 决策矩阵的算例（t 与 c 为教学构造，非原书数据）===\n")
c1 <- 2.249; c2 <- 2.291; c3 <- 1.988
t11 <- 2.6; t12 <- 2.0; t21 <- 2.4; t22 <- 2.0
cat(sprintf("输入：t11=%.3f, t12=%.3f, t21=%.3f, t22=%.3f；c=(%.3f,%.3f,%.3f)\n",
            t11, t12, t21, t22, c1, c2, c3))

# 用 4 位掩码表示交集：H11=1, H12=2, H21=4, H22=8。
# 规则逐行对应表 7.1（PDF 213 / 印刷 190）。
rule <- function(mask) {
  h11 <- bitwAnd(mask, 1) > 0
  h12 <- bitwAnd(mask, 2) > 0
  h21 <- bitwAnd(mask, 4) > 0
  h22 <- bitwAnd(mask, 8) > 0
  if (h11 && h12) return(t11 > c1 || t12 > c1)
  if (h11 && h21 && h22) return(t11 > c1 || t22 > c2)
  if (h11 && h21) return(t11 > c1)
  if (h11 && h22) return(t11 > c1 || t22 > c2)
  if (h11) return(t11 > c1)
  if (h12 && h21 && h22) return(t12 > c1 || t21 > c2)
  if (h12 && h21) return(t12 > c1 || t21 > c2)
  if (h12 && h22) return(t12 > c1)
  if (h12) return(t12 > c1)
  if (h21 && h22) return(t21 > c1 || t22 > c1)
  if (h21) return(t21 > c3)
  if (h22) return(t22 > c3)
  FALSE
}
masks <- 1:15
rej <- vapply(masks, rule, logical(1))
names(rej) <- sprintf("%04d", masks)
cat("15 个交集假设的拒绝结果（1=拒绝，0=保留）：\n")
print(as.integer(rej))
elem <- c(H11 = 1, H12 = 2, H21 = 4, H22 = 8)
for (nm in names(elem)) {
  b <- elem[[nm]]
  supersets <- masks[bitwAnd(masks, b) > 0]
  cat(sprintf("%s：包含它的 %d 个交集全部拒绝？%s\n",
              nm, length(supersets),
              ifelse(all(rej[supersets]), "是 -> 拒绝", "否 -> 保留")))
}
cat("读法：H21（次要低剂量）被拒绝，因为它对应的主要低剂量 H11 已被拒绝；\n")
cat("H22 的 t 值 2.000 虽超过 c3=1.988，但交集 H12∩H22 的规则 t12>c1 不成立，\n")
cat("因此 H22 仍保留。这正是门控：次要检验依赖对应的主要检验。\n\n")

# ------------------------------------------------------------
# 5. Dunnett 临界值 c1 的模拟核对（表 7.2 第一列）
# ------------------------------------------------------------
cat("=== 5. 表 7.2 的 c1 模拟核对（2 个剂量-对照比较，每组 n=30，df=87）===\n")
set.seed(20261117)
nsim2 <- 200000
z1 <- rnorm(nsim2)
z2 <- 0.5 * z1 + sqrt(1 - 0.5^2) * rnorm(nsim2)
chi <- rchisq(nsim2, df = 87)
Tmax <- pmax(z1, z2) / sqrt(chi / 87)
c1_sim <- as.numeric(quantile(Tmax, 0.975))
cat(sprintf("模拟的单侧 97.5%% 分位数 = %.3f；表 7.2 的 c1 = 2.249，差 %.3f。\n",
            c1_sim, abs(c1_sim - 2.249)))
cat("模拟用相关 0.5、df=87 的二元 t（共享对照的分组结构），与 Dunnett 设定一致；\n")
cat("c2、c3 需要终点间相关 rho 与更复杂的联合分布，本脚本不模拟，只转录表 7.2。\n\n")

cat("=== 复算结束 ===\n")
