#!/usr/bin/env Rscript
# ============================================================
# 第 3 章　监管指南速览
# 复算脚本：
#   1. 时间线核对：ICH E9 (1998) 与 NRC/EMA (2010) 相隔几年
#   2. 表 3.1 / 3.2 的页码引用是否落在文件长度之内
#   3. LOCF 保守性方向盘：疾病轨迹 × 谁退出更多 × 方法
#   4. EMA 准则的压力测试：需要多大的 δ 才会翻转结论
#
# 本章没有受试者级数据，脚本做的是对文本内部一致性的核对，
# 以及把原书用文字描述的「保守性」逻辑形式化。
# 本脚本只用 base R。
# 实际运行日期：2026-10-20
# ============================================================

cat("R:", R.version.string, "\n")

# ---------- 1. 时间线 ----------
cat("\n=== 1. 时间线核对 ===\n")
e9  <- 1998
nrc <- 2010
ema <- 2010
cat(sprintf("ICH E9           %d 年\n", e9))
cat(sprintf("NRC 报告         %d 年 7 月\n", nrc))
cat(sprintf("EMA 指导原则     %d 年 7 月\n", ema))
cat(sprintf("相隔             %d 年   （原书称「12 年之前」）\n", nrc - e9))
cat(sprintf("NRC 与 EMA 相隔  %d 个月（原书称「几乎同时」）\n", (ema - nrc) * 12))
cat("\n原书说 E9「比那两份文件的发布早了 12 年」——算术成立。\n")

# ---------- 2. 页码引用核对 ----------
# 表 3.1 / 表 3.2 引用的页码必须落在各自文件的页数之内。
nrc_pages <- 145
ema_pages <- 12

cat("\n=== 2. 表 3.1 的页码引用是否在文件长度之内 ===\n")
t31 <- data.frame(
  point = c("缺失数据的重要性", "预防缺失数据", "假定无法检验",
            "没有普适方法", "需要敏感性分析", "预先规定缺失处理方法",
            "预先规定敏感性分析", "不能只用观测数据", "谨慎对待 MAR",
            "退出后数据帮助有限", "记录退出原因"),
  nrc = c("114", "21–46", "52", "48", "49", "110", "17", "55", "55", "9", "49"),
  ema = c("3", "6", "3", "8", "11", "6", "12", "5", "10", "6", "7"),
  stringsAsFactors = FALSE
)
parse_max <- function(x) {
  # 「21–46」取上界，「114」取自身
  parts <- as.numeric(strsplit(gsub("–", "-", x), "-")[[1]])
  max(parts)
}
bad <- 0
for (i in seq_len(nrow(t31))) {
  n <- parse_max(t31$nrc[i]); e <- parse_max(t31$ema[i])
  ok_n <- n <= nrc_pages; ok_e <- e <= ema_pages
  if (!ok_n || !ok_e) bad <- bad + 1
  cat(sprintf("%-22s NRC p.%-7s %s   EMA p.%-4s %s\n",
              t31$point[i], t31$nrc[i], ifelse(ok_n, "ok", "越界"),
              t31$ema[i], ifelse(ok_e, "ok", "越界")))
}
cat(sprintf("\n越界条目：%d / %d\n", bad, nrow(t31)))

cat("\n=== 2b. 表 3.2 的页码引用 ===\n")
t32 <- data.frame(
  point = c("保守方法", "LOCF", "事后分析", "非单调缺失",
            "假定应可被临床医生理解", "研究报告", "培训"),
  nrc = c("19", "66", "17", "103", "76", "106, 112", "113"),
  ema = c("4", "9", "7", "10", "—", "7", "—"),
  stringsAsFactors = FALSE
)
bad2 <- 0
for (i in seq_len(nrow(t32))) {
  ns <- as.numeric(unlist(strsplit(t32$nrc[i], ",\\s*")))
  ok_n <- all(ns <= nrc_pages)
  if (t32$ema[i] == "—") {
    cat(sprintf("%-26s NRC p.%-9s %s   EMA  未提及\n",
                t32$point[i], t32$nrc[i], ifelse(ok_n, "ok", "越界")))
  } else {
    e <- parse_max(t32$ema[i])
    ok_e <- e <= ema_pages
    if (!ok_n || !ok_e) bad2 <- bad2 + 1
    cat(sprintf("%-26s NRC p.%-9s %s   EMA p.%-4s %s\n",
                t32$point[i], t32$nrc[i], ifelse(ok_n, "ok", "越界"),
                t32$ema[i], ifelse(ok_e, "ok", "越界")))
  }
}
cat(sprintf("\n越界条目：%d / %d\n", bad2, nrow(t32)))
cat("\n注意：页码在范围内只说明引用自洽，不能证明引文内容准确——\n")
cat("      两份原始文件都不在本书里，本教程无法核对原文措辞。\n")

# ---------- 3. LOCF 保守性方向盘 ----------
# 设定：
#   trajectory = "worsen"（疾病随时间恶化，评分升高）
#              = "improve"（疾病随时间改善，评分降低）
#   arm = 退出更多的那一组："experimental" 或 "control"
#   method = "LOCF"（冻结末次观测）或 "BOCF"（回填基线）
#
# LOCF 的偏倚来自「冻结值」与「若继续随访会得到的值」之差。
# 若疾病恶化，未观测的真实值比冻结值更差 → 该组被高估（显得更好）。
# 若疾病改善，未观测的真实值比冻结值更好 → 该组被低估（显得更差）。
# 偏倚量随该组的退出比例放大，所以退出更多的组承受更大的同向偏倚。

cat("\n=== 3. LOCF 的保守性方向盘 ===\n")
cat("「保守」定义为：结果对试验组不利（不容易得出优效结论）。\n\n")
cat(sprintf("%-12s %-16s %-14s %-14s %-12s\n",
            "疾病轨迹", "谁退出更多", "该组被", "对试验组", "结论"))

grid <- expand.grid(
  trajectory = c("worsen", "improve"),
  arm = c("experimental", "control"),
  stringsAsFactors = FALSE
)
for (i in seq_len(nrow(grid))) {
  tr <- grid$trajectory[i]; ar <- grid$arm[i]
  # 退出更多的组被高估（恶化）或低估（改善）
  over <- (tr == "worsen")
  # 若被高估的是试验组 → 有利于试验组 → 反保守
  favours_exp <- if (over) (ar == "experimental") else (ar == "control")
  cat(sprintf("%-12s %-16s %-14s %-14s %-12s\n",
              ifelse(tr == "worsen", "恶化", "改善"),
              ifelse(ar == "experimental", "试验组", "对照组"),
              ifelse(over, "高估", "低估"),
              ifelse(favours_exp, "有利", "不利"),
              ifelse(favours_exp, "反保守", "保守")))
}

cat("\n对照原书的两句话：\n")
cat("  NRC  (p.66)：「LOCF 是反保守的，当停止试验治疗的受试者总体随时间表现更差」\n")
cat("               → 恶化 → 退出者被高估。NRC 这句话没有限定「谁退出更多」，\n")
cat("                 它成立的前提是退出者主要来自试验组（多数试验的常见情形）。\n")
cat("                 若对照组退出更多，同样的恶化型疾病会让 LOCF 变保守（第 3 行）。\n")
cat("  EMA  (p.9) ：「LOCF 可能是保守的，当病情随时间改善、且试验组倾向更早退出」\n")
cat("               → 改善 + 试验组退出更多 → 低估 → 保守。对应上表第 2 行。\n")
cat("                 注意 EMA 把「试验组更早退出」写进了条件，NRC 没有写这一条。\n")
cat("\n两句话不矛盾：它们描述的是方向盘里不同的格子。\n")
cat("真正的分歧只在措辞：NRC 把「保守」当作需要论证的性质，EMA 把「保守」当作可接受的默认。\n")

# ---------- 4. BOCF 的方向与幅度 ----------
cat("\n=== 3b. BOCF：方向与 LOCF 相同，幅度更大 ===\n")
cat("BOCF 把所有退出者回填到基线值，不论其退出时间。\n")
cat("偏倚方向仍然取决于「疾病轨迹 × 谁退出更多」——这一点与 LOCF 完全一样，\n")
cat("因为被回填的仍然是「退出更多的那个组」，方向不会因为换了回填值而改变。\n\n")
cat("真正不同的是幅度：基线比末次观测离真实终点更远。\n\n")
cat(sprintf("%-10s %-22s %-22s %-22s\n",
            "疾病轨迹", "真实终点", "LOCF 回填值", "BOCF 回填值"))
cat(sprintf("%-10s %-22s %-22s %-22s\n",
            "恶化", "最差", "末次观测（居中）", "基线（最好）"))
cat(sprintf("%-10s %-22s %-22s %-22s\n",
            "改善", "最好", "末次观测（居中）", "基线（最差）"))
cat("\n恶化型：基线 > 末次观测 > 真实终点，所以 BOCF 的高估比 LOCF 更大。\n")
cat("改善型：基线 < 末次观测 < 真实终点，所以 BOCF 的低估比 LOCF 更大。\n\n")

cat(sprintf("%-12s %-16s %-14s %-14s %-12s\n",
            "疾病轨迹", "谁退出更多", "该组被", "对试验组", "结论"))
for (i in seq_len(nrow(grid))) {
  tr <- grid$trajectory[i]; ar <- grid$arm[i]
  over <- (tr == "worsen")
  favours_exp <- if (over) (ar == "experimental") else (ar == "control")
  cat(sprintf("%-12s %-16s %-14s %-14s %-12s\n",
              ifelse(tr == "worsen", "恶化", "改善"),
              ifelse(ar == "experimental", "试验组", "对照组"),
              ifelse(over, "高估", "低估"),
              ifelse(favours_exp, "有利", "不利"),
              ifelse(favours_exp, "反保守", "保守")))
}
cat("\n所以 BOCF 在疼痛（通常改善）试验里常被视为保守，前提是试验组退出更多。\n")
cat("若对照组退出更多，BOCF 同样会偏袒试验组——方向不由方法单独决定。\n")
cat("BOCF 与 LOCF 真正的区别在临床含义：它把「退出」直接编码为「没有获益」，\n")
cat("这是一个临床判断，不只是统计处理。原书引 EMA：BOCF 可作为「患者未能从治疗中\n")
cat("获益」这一事实的定量表达，适用于慢性疼痛这类预期改善的适应症。\n")

# ---------- 5. EMA 准则的压力测试 ----------
# EMA 准则要求：处理方式「在合理假定下不太可能相当程度地偏向试验治疗」，
# 且置信区间「不会低估变异性」。
# 这里把它操作化为：给定主分析的估计与 CI，需要多大的不利偏移 δ
# 才能让结论（优效）翻转？

cat("\n=== 4. EMA 准则的压力测试：需要多大的 δ 才翻转结论 ===\n")
cat("（教学构造。假设主分析为优效性检验，δ 为施加在试验组上的不利偏移）\n\n")

scenarios <- data.frame(
  label = c("强效应、窄 CI", "强效应、宽 CI", "弱效应、窄 CI", "弱效应、宽 CI"),
  est = c(-4.0, -4.0, -1.2, -1.2),
  se  = c(0.8, 1.8, 0.5, 1.2),
  stringsAsFactors = FALSE
)
cat(sprintf("%-16s %-8s %-18s %-10s %-12s\n",
            "情形", "估计", "95% CI", "δ* 临界点", "判读"))
for (i in seq_len(nrow(scenarios))) {
  s <- scenarios[i, ]
  lo <- s$est - 1.96 * s$se
  hi <- s$est + 1.96 * s$se
  # 加 δ 后 CI 上界首次 ≥ 0 的 δ
  delta_star <- -hi
  cat(sprintf("%-16s %-8.2f %-18s %-10.2f %-12s\n",
              s$label, s$est,
              sprintf("%.2f 至 %.2f", lo, hi),
              delta_star,
              ifelse(delta_star > 2, "稳健", ifelse(delta_star > 1, "中等", "脆弱"))))
}
cat("\nδ* = 使 95% CI 上界刚好触及 0 的不利偏移量。\n")
cat("δ* 越大，结论越能承受「对试验组不利的缺失机制」。\n")
cat("δ* 为负表示：即使不作任何不利调整（δ=0），CI 已经跨过 0——该情形本来就不显著。\n")
cat("这正是第 7 章临界点分析（tipping point）的雏形，也是 EMA 准则的可操作形式。\n")

cat("\n=== 会话信息 ===\n")
cat(R.version.string, "；base R only。\n")
