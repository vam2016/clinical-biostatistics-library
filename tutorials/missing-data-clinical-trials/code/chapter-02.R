#!/usr/bin/env Rscript
# ============================================================
# 第 2 章　缺失数据的预防
# 复算脚本：
#   1. 表 2.1 的加总与「可避免/不可避免」分类核对
#   2. 表 2.2 的非劣效性样本量与检验效能（验证 395 / 337 / 268）
#   3. 表 2.4 与表 2.3 的一致性检查（隐含风险比）
#   4. 跨试验比较的上限效应
#   5. 「预防悖论」：可避免退出减少后，剩余缺失的信息性占比
#
# 数据来源：表 2.1–2.4 逐格转录自原书印刷页 42–46（PDF 74–78）。
# 本脚本只用 base R，不需要额外包。
# 实际运行日期：2026-10-20
# ============================================================

cat("R:", R.version.string, "\n")

# ---------- 1. 表 2.1 加总核对 ----------
# 每行：试验, N, 完成%, AE%, 病毒学失败%, 应答不足%, 疾病进展%,
#       失访%, 受试者决定%, 不依从%, 方案违背%, 其他%
tab21 <- data.frame(
  study = c("ARIES", "HEAT", "KLEAN", "APV109141"),
  N     = c(515, 688, 875, 212),
  completed = c(.86, .66, .76, .85),
  ae = c(.03, .06, .06, .06),
  vf = c(.005, .02, .02, .005),
  ir = c(.02, 0, .005, 0),
  dp = c(0, .005, 0, 0),
  ltfu = c(.03, .14, .06, .04),
  sd = c(.01, .05, .03, .02),
  nc = c(.02, .03, .03, 0),
  pv = c(0, .005, .005, .005),
  other = c(.02, .03, .03, .02)
)

cat("\n=== 1. 表 2.1：各试验百分比之和 ===\n")
cat("（<1% 按 0.5% 计，所以合计未必正好 100%）\n")
for (i in 1:4) {
  s <- sum(tab21[i, 3:12])
  cat(sprintf("%-10s N=%4d   合计 %5.1f%%\n", tab21$study[i], tab21$N[i], s * 100))
}

cat("\n=== 1b. 表 2.1：按人数核对（Total 行）===\n")
counts <- c(completed = 1738, ae = 125, vf = 36, ir = 17, dp = 1,
            ltfu = 178, sd = 74, nc = 53, pv = 9, other = 59)
Ntot <- 2290
unavoid <- sum(counts[c("ae", "vf", "ir", "dp")])
avoid   <- sum(counts[c("ltfu", "sd", "nc", "pv", "other")])
cat(sprintf("各项人数之和        %d   （表列 N = %d）\n", sum(counts), Ntot))
cat(sprintf("完成                %d  (%4.1f%%)\n", counts["completed"], 100 * counts["completed"] / Ntot))
cat(sprintf("治疗相关/不可避免   %d  (%4.1f%%)  ← 原书 8%%\n", unavoid, 100 * unavoid / Ntot))
cat(sprintf("可潜在避免          %d  (%4.1f%%)  ← 原书 16%%\n", avoid, 100 * avoid / Ntot))
cat(sprintf("总退出              %d  (%4.1f%%)  ← 原书 24%%\n",
            sum(counts) - counts["completed"], 100 * (sum(counts) - counts["completed"]) / Ntot))
cat(sprintf("退出者中可避免占比  %4.1f%%      ← 原书「约三分之二」\n",
            100 * avoid / (unavoid + avoid)))

# ---------- 2. 表 2.2 非劣效性样本量与效能 ----------
# 两比例非劣效，单侧 alpha = 0.025，把握度 90%，界值 10 个百分点。
# 假定两组真实应答率相同 = p：
#   n/组  = (z_{1-a} + z_{1-b})^2 * 2p(1-p) / margin^2
#   效能  = Phi( sqrt(n) * margin / sqrt(2p(1-p)) - z_{1-a} )
n_per_group <- function(p, margin = 0.10) {
  ceiling((qnorm(0.975) + qnorm(0.90))^2 * 2 * p * (1 - p) / margin^2)
}
power_fixed <- function(p, n, margin = 0.10) {
  pnorm(sqrt(n) * margin / sqrt(2 * p * (1 - p)) - qnorm(0.975))
}

cat("\n=== 2. 表 2.2：保留改善对效能与样本量的影响 ===\n")
cat("（界值 10%，单侧 alpha = 0.025，每组 N 固定为 395 时算效能）\n\n")
cat(sprintf("%-8s %-12s %-16s %-18s\n", "保留改善", "应答率", "固定N=395的效能", "90%效能所需N/组"))
for (k in 0:2) {
  p <- 0.75 + 0.05 * k
  cat(sprintf("%-8s %-12s %-16s %-18s\n",
              paste0(5 * k, " pp"),
              sprintf("%.0f%%", p * 100),
              sprintf("%.1f%%", 100 * power_fixed(p, 395)),
              sprintf("%d", n_per_group(p))))
}
cat("\n原书表 2.2：效能 90% / 94% / 98%；N 395 / 337 / 268\n")
cat(sprintf("降幅：5 pp 保留改善 → 样本量降 %.1f%%（原书 15%%）；10 pp → 降 %.1f%%（原书 32%%）\n",
            100 * (1 - n_per_group(0.80) / 395), 100 * (1 - n_per_group(0.85) / 395)))

# ---------- 3. 表 2.4 与表 2.3 的一致性检查 ----------
# Cox 模型下，一年风险 = 1 - (1 - 参照风险)^HR。
# 于是可由两组的风险反解隐含 HR：
#   HR = log(1 - r1) / log(1 - r0)
# 若表 2.4 来自表 2.3 的主效应模型，同一因素在各层的隐含 HR 应大致相同。
implied_hr <- function(r0, r1) log(1 - r1) / log(1 - r0)

cat("\n=== 3. 表 2.4 隐含的 IVDU 风险比 ===\n")
cat("（由 1 - (1-r0)^HR = r1 反解；r0 = 非 IVDU，r1 = IVDU）\n\n")
cat(sprintf("%-14s %-8s %-8s %-10s\n", "层", "非IVDU", "IVDU", "隐含HR"))
rows <- list(
  c("白人 ≤31 同性",   0.10, 0.24),
  c("白人 32-44 同性", 0.08, 0.19),
  c("白人 >44 同性",   0.07, 0.18),
  c("非白人 ≤38 同性", 0.18, 0.21),
  c("非白人 39-44 同性", 0.12, 0.15),
  c("非白人 >44 同性", 0.09, 0.11)
)
for (r in rows) {
  cat(sprintf("%-16s %-8s %-8s %-10s\n", r[1],
              sprintf("%.0f%%", as.numeric(r[2]) * 100),
              sprintf("%.0f%%", as.numeric(r[3]) * 100),
              sprintf("%.2f", implied_hr(as.numeric(r[2]), as.numeric(r[3])))))
}
cat("\n表 2.3 报告的 IVDU 主效应 HR = 1.92 (1.34, 2.74)\n")
cat("白人各层隐含 HR 约 2.5–2.7，非白人各层约 1.2–1.3——两者都不等于 1.92，\n")
cat("且彼此相差一倍以上。主效应模型无法同时生成这两组数。\n")

cat("\n=== 3b. 对照：同一检查用于异性性接触 ===\n")
cat(sprintf("%-14s %-8s %-8s %-10s\n", "层", "同性", "异性", "隐含HR"))
rows2 <- list(
  c("白人 ≤31 非IVDU",   0.10, 0.13),
  c("白人 32-44 非IVDU", 0.08, 0.10),
  c("白人 >44 非IVDU",   0.07, 0.10),
  c("非白人 ≤38 非IVDU", 0.18, 0.24),
  c("非白人 39-44 非IVDU", 0.12, 0.16),
  c("非白人 >44 非IVDU", 0.09, 0.12)
)
for (r in rows2) {
  cat(sprintf("%-18s %-8s %-8s %-10s\n", r[1],
              sprintf("%.0f%%", as.numeric(r[2]) * 100),
              sprintf("%.0f%%", as.numeric(r[3]) * 100),
              sprintf("%.2f", implied_hr(as.numeric(r[2]), as.numeric(r[3])))))
}
cat("\n表 2.3 报告的异性性接触主效应 HR = 1.43 (1.14, 1.79)\n")
cat("各层隐含 HR 集中在 1.3–1.45，与 1.43 一致。\n")
cat("结论：不一致集中在 IVDU 这一维，不是表格整体的计算口径问题。\n")

cat("\n=== 3c. 表 2.4 隐含的种族效应（非白人 vs 白人）===\n")
cat("表 2.3 报告 White vs Other 的 HR = 0.61，即非白人 vs 白人 = 1.64。\n\n")
cat(sprintf("%-22s %-8s %-8s %-10s\n", "层（年龄带对齐情况）", "白人", "非白人", "隐含HR"))
rows3 <- list(
  c("非IVDU 同性（年龄带不同）", 0.10, 0.18),
  c("非IVDU 异性（年龄带不同）", 0.13, 0.24),
  c("IVDU 同性（年龄带不同）",   0.24, 0.21),
  c("IVDU 异性（年龄带不同）",   0.31, 0.28),
  c("非IVDU 同性 >44（对齐）",   0.07, 0.09),
  c("非IVDU 异性 >44（对齐）",   0.10, 0.12),
  c("IVDU 同性 >44（对齐）",     0.18, 0.11),
  c("IVDU 异性 >44（对齐）",     0.24, 0.14)
)
for (r in rows3) {
  cat(sprintf("%-26s %-8s %-8s %-10s\n", r[1],
              sprintf("%.0f%%", as.numeric(r[2]) * 100),
              sprintf("%.0f%%", as.numeric(r[3]) * 100),
              sprintf("%.2f", implied_hr(as.numeric(r[2]), as.numeric(r[3])))))
}
cat("\n注意 >44 岁这四行：年龄带完全对齐，可以直接比。\n")
cat("非静脉吸毒时，非白人 9% > 白人 7%（非白人风险更高，HR > 1）；\n")
cat("静脉吸毒时，  非白人 11% < 白人 18%（非白人风险更低，HR < 1）。\n")
cat("同一份数据里，种族效应的方向随 IVDU 状态翻转。单一主效应 1.64 表达不了这一点。\n")
cat("另注：IVDU 组总共只有 138 人，拆成 6 个层后每层样本很小，这些绝对风险本身不确定性很大——\n")
cat("而表 2.4 恰恰没有置信区间（原书作者自己承认「违背了统计学的一条基本规则」）。\n")

# ---------- 4. 跨试验比较的上限效应 ----------
cat("\n=== 4. 跨试验比较：失访率如何给应答率设上限 ===\n")
cat("（假定四种药物真实疗效相同，全部失访者被判为失败）\n\n")
cat(sprintf("%-10s %-10s %-14s %-18s\n", "失访率", "应答率上限", "与 5% 组的差距", "看起来的疗效差"))
for (ltfu in c(0.05, 0.10, 0.15, 0.20)) {
  cat(sprintf("%-10s %-10s %-14s %-18s\n",
              sprintf("%.0f%%", ltfu * 100),
              sprintf("%.0f%%", (1 - ltfu) * 100),
              ifelse(ltfu == 0.05, "—", sprintf("%.0f pp", (ltfu - 0.05) * 100)),
              ifelse(ltfu == 0.05, "—", sprintf("低 %.0f pp", (ltfu - 0.05) * 100))))
}

# ---------- 5. 预防悖论 ----------
cat("\n=== 5. 预防悖论：可避免退出减少后，剩余缺失的构成 ===\n")
cat("（假设被避免的退出恰好是治疗无关的那部分）\n\n")
cat(sprintf("%-12s %-14s %-16s %-18s\n", "避免比例", "剩余总退出", "剩余治疗相关", "治疗相关占比"))
for (f in seq(0, 1, by = 0.25)) {
  avoid_left <- 16 * (1 - f)
  total_left <- 8 + avoid_left
  cat(sprintf("%-12s %-14s %-16s %-18s\n",
              sprintf("%.0f%%", f * 100),
              sprintf("%.1f%%", total_left),
              sprintf("%.1f%%", 8),
              sprintf("%.1f%%", 100 * 8 / total_left)))
}
cat("\n总缺失率从 24% 降到 8%，但剩余缺失中治疗相关的占比从 33% 升到 100%。\n")
cat("「缺失率」这个指标变好看了，偏倚却未必同比例下降。\n")

cat("\n=== 会话信息 ===\n")
cat(R.version.string, "；base R only。\n")
