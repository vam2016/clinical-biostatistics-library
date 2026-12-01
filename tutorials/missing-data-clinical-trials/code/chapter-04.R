#!/usr/bin/env Rscript
# ============================================================
# 第 4 章　缺失数据的规划指南
# 复算脚本：
#   1. 表 4.1 / 4.2 / 4.3 的退出原因是否加总到「总体」
#   2. 表 4.4 的复发率与应答率结构
#   3. 表 4.5 的应答率：按书里给的公式重算
#   4. δ 调整的累积效应：逐次访视施加 δ，终点处的累计偏移
#
# 本章没有受试者级数据，脚本做的是对原书表格的独立核对，
# 以及把附录 4.A 里一句话（「累积 δ 小于各次 δ 之和」）算清楚。
# 本脚本只用 base R。
# 实际运行日期：2026-10-20
# ============================================================

cat("R:", R.version.string, "\n")

# ---------- 1. 表 4.1 帕金森病研究的退出原因 ----------
cat("\n=== 1. 表 4.1：退出原因之和 vs 报告的「总体」 ===\n")
t41 <- data.frame(
  study = c("Rivastigmine", "Rivastigmine", "Rasagiline", "Rasagiline",
            "Levodopa", "Levodopa"),
  arm   = c("Active", "Control", "Active", "Control", "Active", "Control"),
  n     = c(362, 179, 266, 138, 271, 90),
  loe   = c(0.6, 2.2, NA, NA, 3.0, 14.4),
  ae    = c(18.2, 11.7, NA, NA, 1.8, 3.3),
  other = c(8.9, 5.1, NA, NA, 6.2, 4.5),
  overall = c(27.3, 17.9, 6.4, 3.6, 11.0, 22.2),
  stringsAsFactors = FALSE
)
cat(sprintf("%-14s %-9s %5s %7s %7s %7s %8s %8s\n",
            "研究", "组", "N", "缺乏疗效", "AE/死亡", "其他", "分项之和", "总体"))
for (i in seq_len(nrow(t41))) {
  if (is.na(t41$loe[i])) {
    cat(sprintf("%-14s %-9s %5d %7s %7s %7s %8s %8.1f\n",
                t41$study[i], t41$arm[i], t41$n[i], "N/A", "N/A", "N/A", "N/A",
                t41$overall[i]))
  } else {
    s <- t41$loe[i] + t41$ae[i] + t41$other[i]
    cat(sprintf("%-14s %-9s %5d %7.1f %7.1f %7.1f %8.1f %8.1f  %s\n",
                t41$study[i], t41$arm[i], t41$n[i], t41$loe[i], t41$ae[i],
                t41$other[i], s, t41$overall[i],
                ifelse(abs(s - t41$overall[i]) < 0.05, "一致",
                       sprintf("差 %+.1f", s - t41$overall[i]))))
  }
}
cat("\n雷沙吉兰研究只报告了总体退出率，未按原因拆分。\n")

# ---------- 2. 表 4.2 失眠研究的退出原因 ----------
cat("\n=== 2. 表 4.2：退出原因之和 vs 报告的「总体」 ===\n")
t42 <- data.frame(
  study = c("Zolpidem", "Zolpidem", "Eszopiclone", "Eszopiclone"),
  arm   = c("Active", "Control", "Active", "Control"),
  n     = c(669, 349, 593, 195),
  loe   = c(4.8, 23.5, NA, NA),
  ae    = c(8.2, 4.6, 12.8, 7.1),
  vol   = c(9.6, 6.0, 13.8, 26.0),
  other = c(13.0, 18.6, 12.9, 10.3),
  overall = c(35.6, 52.7, 39.5, 43.4),
  stringsAsFactors = FALSE
)
cat(sprintf("%-12s %-9s %5s %7s %7s %7s %7s %8s %8s\n",
            "研究", "组", "N", "缺乏疗效", "AE/死亡", "自愿退出", "其他", "分项之和", "总体"))
for (i in seq_len(nrow(t42))) {
  parts <- c(t42$loe[i], t42$ae[i], t42$vol[i], t42$other[i])
  s <- sum(parts, na.rm = TRUE)
  cat(sprintf("%-12s %-9s %5d %7s %7.1f %7.1f %7.1f %8.1f %8.1f  %s\n",
              t42$study[i], t42$arm[i], t42$n[i],
              ifelse(is.na(t42$loe[i]), "N/A", sprintf("%.1f", t42$loe[i])),
              t42$ae[i], t42$vol[i], t42$other[i], s, t42$overall[i],
              ifelse(abs(s - t42$overall[i]) < 0.05, "一致",
                     sprintf("差 %+.1f", s - t42$overall[i]))))
}
cat("\n右佐匹克隆研究未单列「缺乏疗效」；四项之和仍与总体一致。\n")

# ---------- 3. 表 4.3 躁狂研究的退出原因 ----------
cat("\n=== 3. 表 4.3：退出原因之和 vs 报告的「总体」 ===\n")
t43 <- data.frame(
  study = c("Valproate (12 mo)", "Valproate (12 mo)",
            "Olanzapine (12 wk)", "Olanzapine (12 wk)"),
  arm   = c("Active", "Lithium", "Active", "Lithium"),
  n     = c(132, 138, 217, 214),
  loe   = c(9.8, 9.4, 18.9, 25.7),
  ae    = c(6.1, 6.5, 14.3, 15.9),
  cons  = c(5.3, 5.1, 12.9, 15.9),
  ltf   = c(8.3, 6.5, 0.9, 0.5),
  other = c(2.3, 1.4, 6.5, 9.3),
  overall = c(25.8, 20.7, 53.5, 67.3),
  stringsAsFactors = FALSE
)
cat(sprintf("%-18s %-8s %5s %7s %8s %8s %8s %7s %8s %8s\n",
            "研究", "组", "N", "缺乏疗效", "AE/死亡", "撤回同意", "失访", "其他",
            "分项之和", "总体"))
for (i in seq_len(nrow(t43))) {
  s <- t43$loe[i] + t43$ae[i] + t43$cons[i] + t43$ltf[i] + t43$other[i]
  cat(sprintf("%-18s %-8s %5d %7.1f %8.1f %8.1f %8.1f %7.1f %8.1f %8.1f  %s\n",
              t43$study[i], t43$arm[i], t43$n[i], t43$loe[i], t43$ae[i],
              t43$cons[i], t43$ltf[i], t43$other[i], s, t43$overall[i],
              ifelse(abs(s - t43$overall[i]) < 0.05, "一致",
                     sprintf("差 %+.1f", s - t43$overall[i]))))
}
cat("\n丙戊酸盐研究的两个组都对不上：分项之和比「总体」高出 6.0 与 8.2 个百分点。\n")
cat("奥氮平研究的两个组则完全一致。同一张表里一半对一半不对，不是四舍五入。\n")
cat("把百分比折回人数（活动组 132 人）：13+8+7+11+3 = 42 人，而 25.8% 对应约 34 人；\n")
cat("锂盐组 138 人：13+9+7+9+2 = 40 人，而 20.7% 对应约 29 人。\n")
cat("最可能的解释是丙戊酸盐研究的退出原因可重叠（一名受试者同时计入多个原因），\n")
cat("其次是「总体」用了不同的分母。原书未说明是哪种。\n")
cat("本教程按原书数字转录，不做调和。\n")

# ---------- 4. 表 4.4 复发与应答 ----------
cat("\n=== 4. 表 4.4：复发率与应答率 ===\n")
t44 <- data.frame(
  study = c("Tohen et al., 2004", "Bowden et al., 2010", "Lipkovich et al., 2008"),
  n     = c(68, 255, 222),
  relapsed = c(49.2, NA, 45.0),
  response = c(NA, 54.1, 55.0),
  stringsAsFactors = FALSE
)
for (i in seq_len(nrow(t44))) {
  cat(sprintf("%-24s N=%3d  复发 %5s  应答 %5s\n", t44$study[i], t44$n[i],
              ifelse(is.na(t44$relapsed[i]), "—", sprintf("%.1f%%", t44$relapsed[i])),
              ifelse(is.na(t44$response[i]), "—", sprintf("%.1f%%", t44$response[i]))))
}
cat("\n原书注：有些作者只报告复发者，有些只报告应答者。\n")
cat("所以这张表不能按行相加，也不能跨行比较——只有 Lipkovich 那一行两者都有，\n")
cat("且 45.0 + 55.0 = 100.0，说明该研究的这两个类别是互斥且穷尽的。\n")

# ---------- 5. 表 4.5 应答率重算 ----------
cat("\n=== 5. 表 4.5：按书里的公式重算 ===\n")
# 书中的假定
p_disc_exp <- 0.30   # 试验组退出
p_disc_ctl <- 0.50   # 对照组退出
r_comp_exp <- 0.60   # 完成者应答率
r_comp_ctl <- 0.40
last_succ_exp <- 0.25  # 退出者中末次观测为成功的比例
last_succ_ctl <- 0.15
pp_bonus <- 0.10

wc_exp <- (1 - p_disc_exp) * r_comp_exp
wc_ctl <- (1 - p_disc_ctl) * r_comp_ctl
locf_exp <- wc_exp + p_disc_exp * last_succ_exp
locf_ctl <- wc_ctl + p_disc_ctl * last_succ_ctl
pp_exp <- locf_exp * (1 + pp_bonus)
pp_ctl <- locf_ctl * (1 + pp_bonus)
improve <- function(e, c) (e - c) / c * 100

cat(sprintf("%-14s %10s %10s %12s\n", "方法", "试验组 %", "对照组 %", "改善 %"))
cat(sprintf("%-14s %10.1f %10.1f %12.1f\n", "可用数据", r_comp_exp*100, r_comp_ctl*100,
            improve(r_comp_exp, r_comp_ctl)))
cat(sprintf("%-14s %10.1f %10.1f %12.1f\n", "最差情形", wc_exp*100, wc_ctl*100,
            improve(wc_exp, wc_ctl)))
cat(sprintf("%-14s %10.1f %10.1f %12.1f\n", "LOCF", locf_exp*100, locf_ctl*100,
            improve(locf_exp, locf_ctl)))
cat(sprintf("%-14s %10.1f %10.1f %12.1f\n", "PP+LOCF", pp_exp*100, pp_ctl*100,
            improve(pp_exp, pp_ctl)))

cat("\n原书表 4.5 印的是：\n")
cat(sprintf("%-14s %10s %10s %12s\n", "方法", "试验组", "对照组", "改善"))
book <- data.frame(
  method = c("可用数据", "最差情形", "LOCF", "PP+LOCF"),
  exp = c(60, 42, 50, 55), ctl = c(40, 20, 25, 27), imp = c(50, 110, 100, 100)
)
for (i in seq_len(nrow(book))) {
  cat(sprintf("%-14s %10d %10d %12d\n", book$method[i], book$exp[i], book$ctl[i], book$imp[i]))
}

cat("\n逐行比对（重算 / 原书）：\n")
cat(sprintf("  可用数据  %.1f / %.1f   书 60 / 40    一致（这两个数是给定的输入）\n",
            r_comp_exp*100, r_comp_ctl*100))
cat(sprintf("  最差情形  %.1f / %.1f   书 42 / 20    一致\n", wc_exp*100, wc_ctl*100))
cat(sprintf("  LOCF      %.1f / %.1f   书 50 / 25    试验组一致，对照组差 %.1f 个百分点\n",
            locf_exp*100, locf_ctl*100, locf_ctl*100 - 25))
cat(sprintf("  PP+LOCF   %.1f / %.1f   书 55 / 27    同上，对照组差 %.1f 个百分点\n",
            pp_exp*100, pp_ctl*100, pp_ctl*100 - 27))
cat("\n对照组 LOCF：按给定的 15% 末次成功比例应为 0.20 + 0.50*0.15 = 27.5%，不是 25%。\n")
cat("要让 25% 成立，末次成功比例必须是 10%：0.20 + 0.50*0.10 = 0.25。\n")
cat("另外，原书 LOCF 行的「改善 100%」由 (50-25)/25 得来，内部自洽；\n")
cat("但这两个数与本表自己给出的 15% 假定不自洽——输入是 15%，算出来的却是 10% 的结果。\n")
cat("PP+LOCF 的改善率，按原书数字是 (55-27)/27 = 103.7%，原书印的是「∼100」；\n")
cat("按重算数字是 (54.4-30.3)/30.3 = 79.5%。两边都不是精确的 100%。\n")
cat("本教程按原书数字转录，并在讲义与 README 中记录这一差异。\n")

# ---------- 6. δ 的累积效应 ----------
cat("\n=== 6. δ 调整的累积：附录 4.A 那句话到底有多大影响 ===\n")
cat("附录 4.A：对退出者每次访视施加 δ = 2 分；并说「研究结束时的累积 δ\n")
cat("小于或等于各次 δ 之和，因为只有在访视相关时 δ 才会传递到下一次」。\n\n")
cat("设相邻访视的相关系数为 ρ，逐次访视的序贯填补为\n")
cat("  Y_t = ρ·Y_{t-1} + δ\n")
cat("则相对「不加 δ」的轨迹，第 k 次访视处的累计偏移为\n")
cat("  δ·(1 + ρ + ρ² + … + ρ^(k-1)) = δ·(1-ρ^k)/(1-ρ)\n\n")

delta <- 2
k <- 6   # 第 4、8、12、16、20、24 周，共 6 次基线后访视
cat(sprintf("δ = %.0f 分/次，基线后访视 %d 次，各次之和 = %.0f 分\n\n",
            delta, k, delta * k))
cat(sprintf("%-8s %14s %14s %12s\n", "ρ", "第 24 周累计 δ", "占各次之和", "等效 CID 倍数"))
for (rho in c(0, 0.3, 0.5, 0.7, 0.8, 0.9, 0.95)) {
  cum <- delta * (1 - rho^k) / (1 - rho)
  cat(sprintf("%-8.2f %14.2f %13.1f%% %12.2f\n",
              rho, cum, cum / (delta * k) * 100, cum / 2.5))
}
cat("\n（CID 按 Shulman et al. (2010) 的最小值 2.5 分折算）\n")
cat("ρ = 0.5 时累计只有 3.9 分，不到各次之和 12 分的三分之一。\n")
cat("这就是为什么附录 4.A 说「2 分/次」不等于「终点处差 12 分」——\n")
cat("每施加一次 δ，只有 ρ 那一部分会被带到下一次访视。\n")
cat("实践含义：逐次施加的 δ 与终点处的总偏移不是一回事，\n")
cat("报告敏感性分析时必须说清是「每次访视的 δ」还是「终点的累计偏移」。\n")

cat("\n=== 会话信息 ===\n")
cat(R.version.string, "；base R only。\n")
