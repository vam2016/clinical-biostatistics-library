# ============================================================
# 第 15 章 阳性对照等效性研究 —— 复算脚本
# Senn, Statistical Issues in Drug Development, 3e, 印刷页 289-305
#
# 章节对应：
#   1. 图 15.1 的七种情形（构造示例）
#   2. 15.2.1 两个单侧检验与 1-2α 置信区间
#   3. 15.2.6 样本量：48 / 53 / 69
#   4. 15.2.12 表 15.1 与表 15.2（含原书排版核对）
#   5. 15.2.12 风险差与比值比的换算、0.82 界值
#   6. 15.2.2 够格性：等效试验检出差异的效能
#   7. 汇总
#
# 运行：Rscript code/chapter-15.R
# 环境：R 4.6.0，base R
# ============================================================

cat("R:", R.version.string, "\n\n")

# ------------------------------------------------------------
# 1. 图 15.1 的七种情形
# ------------------------------------------------------------
cat("== 1. 图 15.1 的七种情形（教学构造，用于说明几何）==\n")
cat("  等效区 [-50, 50]，零线 0；下列为构造的点估计与 95% CI。\n")
cases <- data.frame(
  case = LETTERS[1:7],
  est  = c(-60, 45, 2, 5, 0, 40, 80),
  lo   = c(-120, 5, -45, -25, -30, 15, 40),
  hi   = c(5, 90, 55, 40, 30, 65, 120)
)
cases$verdict <- with(cases, ifelse(lo > -50 & hi < 50, "等效成立",
                             ifelse(lo > 0 | hi < 0, "显著差异", "证据不足")))
print(cases, row.names = FALSE)
cat("  对照书上：A 点估计在外、CI 宽到含零；B 显著但含等效区；C 无差异但 CI 太宽；\n")
cat("            D/E/F 均「证明」等效（E 是零差异，F 是显著差异但 CI 全在等效区内）；\n")
cat("            G 显著差异，等效被拒。\n\n")

# ------------------------------------------------------------
# 2. 15.2.1 两个单侧检验与 1-2α 置信区间
# ------------------------------------------------------------
cat("== 2. 两个单侧检验：TOST ==\n")
cat("  H0A: tau <= -delta vs H1A: tau > -delta\n")
cat("  H0B: tau >= +delta vs H1B: tau < +delta\n")
cat("  两者都拒绝 <=> 双侧 (1-2alpha) 置信区间落在 (-delta, delta) 内。\n")
cat("  每个检验在 alpha 水平 -> 合起来对应 1-2alpha 置信区间。\n")
delta <- 50
for (alpha in c(0.05, 0.025)) {
  cat(sprintf("  alpha = %.3f：每个单侧检验用 %.1f%%，对应 %.0f%% 置信区间\n",
              alpha, 100*(1-alpha), 100*(1-2*alpha)))
}
cat("  => 常规 5% 的两个单侧检验 = 90% 置信区间，不是 95%。\n")
cat("     这就是「偏保守」的来源：若用 95% CI 会得到 alpha=0.025 的合取检验。\n\n")

# ------------------------------------------------------------
# 3. 15.2.6 样本量
# ------------------------------------------------------------
cat("== 3. 15.2.6 样本量：delta=200 ml，sigma=350 ml，alpha=0.05，beta=0.2 ==\n")

n_sup <- 2 * 350^2 * (qnorm(0.975) + qnorm(0.80))^2 / 200^2
cat(sprintf("  常规优效性试验（双侧 5%%，80%% 效能）：n = %.2f   （书上 48）\n", n_sup))

zsum_eq <- qnorm(0.95) + qnorm(0.90)
cat(sprintf("  等效试验：每个检验需约 90%% 效能，z 和 = %.4f + %.4f = %.4f   （书上 2.93）\n",
            qnorm(0.95), qnorm(0.90), zsum_eq))
n_eq_same <- 2 * 350^2 * zsum_eq^2 / 200^2
cat(sprintf("  两药完全相同（gamma=0）：n = %.2f   （书上 53）\n", n_eq_same))

n_eq_50 <- 2 * 350^2 * (qnorm(0.95) + qnorm(0.80))^2 / 150^2
cat(sprintf("  容许 50 ml 真实差异（binding 检验 80%%）：n = %.2f   （书上 69）\n", n_eq_50))
n_eq_50b <- 2 * 350^2 * zsum_eq^2 / 150^2
cat(sprintf("    若两个检验都按 90%%：n = %.2f（过严——另一侧几乎必然显著）\n", n_eq_50b))

cat(sprintf("  z 和之比平方 = (%.4f/%.4f)^2 = %.4f   （书上「约 1.1」）\n",
            zsum_eq, qnorm(0.975)+qnorm(0.80), (zsum_eq/(qnorm(0.975)+qnorm(0.80)))^2))
cat(sprintf("  样本量之比 = %.2f/%.2f = %.4f   （书上「约 10%%」）\n\n", n_eq_same, n_sup, n_eq_same/n_sup))

# ------------------------------------------------------------
# 4. 15.2.12 表 15.1 与表 15.2
# ------------------------------------------------------------
cat("== 4. 表 15.1 与 15.2：原书排版核对 ==\n")

check_table <- function(name, std_cure, std_fail, exp_cure, exp_fail, book_total_row) {
  cat(sprintf("\n  %s：\n", name))
  cat(sprintf("    标准组 %d 治愈 + %d 失败 = %d（书上合计 1500）\n",
              std_cure, std_fail, std_cure + std_fail))
  cat(sprintf("    试验组 %d 治愈 + %d 失败 = %d\n", exp_cure, exp_fail, exp_cure + exp_fail))
  cat(sprintf("    治愈合计 %d + %d = %d（书上 %d）\n",
              std_cure, exp_cure, std_cure + exp_cure, book_total_row[1]))
  cat(sprintf("    失败合计 %d + %d = %d（书上 %d）\n",
              std_fail, exp_fail, std_fail + exp_fail, book_total_row[2]))
}

cat("  书上表 15.1：标准 1050/490，试验 1008/492，合计 1500/1500，治愈 2058，失败 942\n")
check_table("原样（490）", 1050, 490, 1008, 492, c(2058, 942))
check_table("修正（450）", 1050, 450, 1008, 492, c(2058, 942))
cat("  => 490 与任何合计都不相容；450 使四个边缘全部对上。\n")

cat("\n  书上表 15.2：标准 1350/350，试验 1335/165，合计 1500/1500，治愈 2685，失败 315\n")
check_table("原样（350）", 1350, 350, 1335, 165, c(2685, 315))
check_table("修正（150）", 1350, 150, 1335, 165, c(2685, 315))
cat("  => 350 与合计不相容；150 使边缘全部对上。\n")

# 用修正后的表算精确置信区间
cat("\n  修正后的精确（Fisher）与渐近置信区间：\n")
tab1 <- matrix(c(1050, 450, 1008, 492), nrow = 2, byrow = TRUE)
tab2 <- matrix(c(1350, 150, 1335, 165), nrow = 2, byrow = TRUE)

report <- function(name, tab, book_lo, book_rate, book_rd) {
  ft <- fisher.test(tab)$conf.int
  # Fisher 给的是「第 1 行对第 2 行」的 OR，取倒数得试验对标准
  lo <- 1 / ft[2]; hi <- 1 / ft[1]
  p0 <- tab[1,1] / sum(tab[1,])
  or_hat <- (tab[2,1]/tab[2,2]) / (tab[1,1]/tab[1,2])
  # 精确下限对应的风险差
  p1 <- lo * p0 / (1 - p0 + lo * p0)
  cat(sprintf("    %s：OR = %.4f，精确 95%% CI = [%.4f, %.4f]   （书上下限 %.4f）\n",
              name, or_hat, lo, hi, book_lo))
  cat(sprintf("      对照组率 = %.4f   （书上 %.2f）\n", p0, book_rate))
  cat(sprintf("      在下限 OR 处，风险差 = %.4f   （书上 %.3f）\n", p0 - p1, book_rd))
}
report("表 15.1（修正）", tab1, 0.7502, 0.51, 0.071)
report("表 15.2（修正）", tab2, 0.7064, 0.90, 0.027)

cat("\n  注：表 15.1 修正后对照组率是 0.70，不是正文的 0.51；\n")
cat("      正文的 0.071 正是 0.51 与 OR=0.7502 算出的风险差（复算 0.0715），\n")
cat("      所以 0.51 与 0.70 之间还有一处不一致。表 15.2 的 0.9 与 0.7064 都对，\n")
cat("      但风险差 0.027 与精确值 0.036 不符（0.027 是线性近似 (OR-1)p0(1-p0)）。\n\n")

# ------------------------------------------------------------
# 5. 15.2.12 风险差与比值比的换算
# ------------------------------------------------------------
cat("== 5. 风险差与比值比的换算 ==\n")
rd_from_or <- function(p0, or) {
  p1 <- or * p0 / (1 - p0 + or * p0)
  p0 - p1
}
cat("  给定 p0 与 OR，风险差 = p0 - OR*p0/(1-p0+OR*p0)\n")
for (p0 in c(0.3, 0.51, 0.7, 0.8, 0.9)) {
  cat(sprintf("    p0=%.2f, OR=0.75 -> 风险差 = %.4f\n", p0, rd_from_or(p0, 0.75)))
}

cat("\n  「无论对照组率多少，风险差都不超过 0.05」的 OR 界值：\n")
max_rd <- function(or, lo = 0.01, hi = 0.99) {
  p <- seq(lo, hi, by = 0.001)
  max(rd_from_or(p, or))
}
target <- 0.05
lo_or <- 0.5; hi_or <- 1
for (i in 1:40) {
  mid <- (lo_or + hi_or)/2
  if (max_rd(mid) > target) lo_or <- mid else hi_or <- mid
}
cat(sprintf("    解出 OR = %.4f   （书上 0.82）\n", (lo_or+hi_or)/2))
cat(sprintf("    该 OR 在 p0 = 0.525 处达到最大风险差 %.4f   （书上 0.525 与 0.05）\n",
            max_rd(0.82)))
cat(sprintf("    校验：OR=0.82 在 p0=0.525 处风险差 = %.4f\n\n", rd_from_or(0.525, 0.82)))

# ------------------------------------------------------------
# 6. 15.2.2 够格性：等效试验的「分辨力」
# ------------------------------------------------------------
cat("== 6. 够格性：一项按 delta=200 规划的等效试验能分辨多大的差异？==\n")
cat("  用 15.2.6 的样本量：n=53/组，sigma=350，等效界 delta=200，两个单侧 5%。\n")
n_eq <- 53
se_eq <- 350 * sqrt(2/n_eq)
cat(sprintf("  SE = %.2f ml\n", se_eq))
cat("  TOST 的拒绝边界：|gamma| 超过 delta - z_0.95 * SE 时才拒绝等效\n")
cat(sprintf("    边界 = 200 - 1.6449 * %.2f = %.2f ml\n", se_eq, 200 - qnorm(0.95)*se_eq))
cat("  => 这项试验只能分辨「差异是否大于约 90 ml」，也就是等效界的 45%。\n")
cat("     若真实差异是 50 ml，试验几乎必然「证明」等效；\n")
cat("     若真实差异是 90 ml，也还有大约一半的机会「证明」等效。\n\n")

cat("  真实差异 gamma    TOST 判定等效的概率（近似）\n")
for (g in c(0, 50, 88, 100, 150, 200)) {
  pA <- pnorm((g + 200)/se_eq - qnorm(0.95))
  pB <- pnorm((200 - g)/se_eq - qnorm(0.95))
  cat(sprintf("  %-16d %.4f\n", g, min(pA, pB)))
}
cat("  => 这就是 15.2.2 的「够格性」问题在数字上的样子：\n")
cat("     「证明等效」并不等于「证明没有差异」——它只证明差异小于这个试验能分辨的尺度。\n")
cat("     而这个尺度由 delta 与 n 共同决定，且永远无法从事后数据中验证。\n\n")

# ------------------------------------------------------------
# 7. 汇总
# ------------------------------------------------------------
cat("== 7. 汇总 ==\n")
cat(sprintf("  %-34s %-14s %-14s\n", "量", "书上", "本脚本"))
cat(sprintf("  %-34s %-14s %-14s\n", "优效性试验 n", "48", sprintf("%.1f", n_sup)))
cat(sprintf("  %-34s %-14s %-14s\n", "等效试验 n（完全相同）", "53", sprintf("%.1f", n_eq_same)))
cat(sprintf("  %-34s %-14s %-14s\n", "等效试验 n（差 50 ml）", "69", sprintf("%.1f", n_eq_50)))
cat(sprintf("  %-34s %-14s %-14s\n", "z 和（每检验 90%）", "2.93", sprintf("%.4f", zsum_eq)))
cat(sprintf("  %-34s %-14s %-14s\n", "样本量增幅", "约 10%", sprintf("%.1f%%", 100*(n_eq_same/n_sup-1))))
cat(sprintf("  %-34s %-14s %-14s\n", "表 15.1 精确下限", "0.7502", sprintf("%.4f", 1/fisher.test(tab1)$conf.int[2])))
cat(sprintf("  %-34s %-14s %-14s\n", "表 15.2 精确下限", "0.7064", sprintf("%.4f", 1/fisher.test(tab2)$conf.int[2])))
cat(sprintf("  %-34s %-14s %-14s\n", "保证风险差 <= 0.05 的 OR", "0.82", sprintf("%.4f", (lo_or+hi_or)/2)))

cat("\n完成。\n")
