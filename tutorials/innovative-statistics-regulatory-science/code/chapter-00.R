# chapter-00.R —— 全书页码地图与结构核算（教学实现，不是原书代码/SAS 输出）
# 数据来源：原书目录与本教程逐章核对的印刷页范围；不涉及任何受试者级数据。
# 目的：把 00 讲里出现的页数、百分比、图/表总数算一遍，避免手抄出错。

offset <- 23  # PDF 物理页 = 印刷页 + 23

chapters <- data.frame(
  num = 1:18,
  short = c("导论", "证据总体", "假设与区间", "终点选择", "NI/EQ 界值",
            "缺失数据", "多重性", "样本量", "可重复性", "外推",
            "一致性评价", "TCM", "自适应设计", "剂量选择",
            "仿制药/生物类似药", "精准医学", "大数据", "罕见病"),
  part = c(rep("概念底座", 5), rep("证据质量", 6), rep("产品设计", 4), rep("前沿人群", 3)),
  printed_start = c(1, 47, 65, 93, 123, 153, 179, 195, 219, 241, 263, 293, 341, 367, 387, 411, 433, 457),
  printed_end   = c(46, 64, 92, 122, 152, 178, 194, 218, 240, 262, 292, 340, 366, 386, 410, 432, 456, 482),
  blank_end = c(TRUE, TRUE, FALSE, FALSE, FALSE, TRUE, TRUE, FALSE, FALSE, FALSE,
                TRUE, FALSE, TRUE, FALSE, TRUE, TRUE, FALSE, FALSE),
  figures = c(15, 6, 14, 14, 28, 2, 3, 2, 5, 2, 20, 7, 7, 9, 4, 9, 6, 9),
  tables  = c( 9, 3, 12, 13,  4, 1, 2, 1, 5, 2, 18, 7, 1, 9, 1, 4, 4, 8)
)

chapters$pages <- chapters$printed_end - chapters$printed_start + 1
chapters$pdf_start <- chapters$printed_start + offset
chapters$pdf_end   <- chapters$printed_end + offset

cat("=== 1. 全书总量 ===\n")
cat("章数：", nrow(chapters), "\n", sep = "")
cat("正文印刷页：1–", max(chapters$printed_end), "，合计 ", sum(chapters$pages), " 页\n", sep = "")
cat("其中章末空白页：", sum(chapters$blank_end), " 页；有正文：",
    sum(chapters$pages) - sum(chapters$blank_end), " 页\n", sep = "")
cat("图（译本 <figure>）合计：", sum(chapters$figures), "；表（译本 <table>）合计：", sum(chapters$tables), "\n", sep = "")

cat("\n=== 2. 四条线索 ===\n")
parts <- unique(chapters$part)
for (p in parts) {
  d <- chapters[chapters$part == p, ]
  cat(sprintf("%-8s 章 %2d–%2d（%d 章） 页 %3d（%4.1f%%） 图 %2d 表 %2d\n",
              p, min(d$num), max(d$num), nrow(d), sum(d$pages),
              100 * sum(d$pages) / sum(chapters$pages), sum(d$figures), sum(d$tables)))
}

cat("\n=== 3. 最长与最短 ===\n")
cat("最长：第 ", chapters$num[which.max(chapters$pages)], " 章（",
    max(chapters$pages), " 页）；最短：第 ", chapters$num[which.min(chapters$pages)],
    " 章（", min(chapters$pages), " 页）\n", sep = "")
cat("正文 > 25 页的章：", paste(chapters$num[chapters$pages > 25], collapse = "、"), "\n", sep = "")

cat("\n=== 4. 页码偏移锚点复核（印刷 -> PDF）===\n")
anchors_printed <- c(1, 47, 65, 93, 123, 153, 179, 195, 219, 241, 263, 293,
                     341, 367, 387, 411, 433, 457, 483, 517, 530)
anchors_pdf <- anchors_printed + offset
stopifnot(all(anchors_pdf == c(24, 70, 88, 116, 146, 176, 202, 218, 242, 264,
                               286, 316, 364, 390, 410, 434, 456, 480,
                               506, 540, 553)))
cat("21 个锚点全部满足 PDF = 印刷 + 23：", all(anchors_pdf == anchors_printed + offset), "\n")
cat("参考文献：印刷 483–516 -> PDF 506–539；索引：印刷 517–530 -> PDF 540–553\n")

cat("\n=== 5. 章末空白页（印刷 / PDF）===\n")
b <- chapters[chapters$blank_end, ]
cat(paste0("第 ", b$num, " 章：印刷 ", b$printed_end, " / PDF ", b$pdf_end), sep = "\n")

cat("\n=== 6. 每章页数与图/表（供 00 讲表格核对）===\n")
for (i in 1:nrow(chapters)) {
  cat(sprintf("%02d %-12s 印刷 %3d-%3d (%2d pp)  PDF %3d-%3d  图 %2d  表 %2d\n",
              chapters$num[i], chapters$short[i], chapters$printed_start[i],
              chapters$printed_end[i], chapters$pages[i], chapters$pdf_start[i],
              chapters$pdf_end[i], chapters$figures[i], chapters$tables[i]))
}

cat("\n=== 7. 学习负担粗算 ===\n")
cat("每讲按 3–6 小时（读原文 + 讲义 + 练习）估算：19 讲合计 ",
    19 * 3, "–", 19 * 6, " 小时；若每周 1 讲，约 ",
    round(19 / 4.3, 1), " 个月（每月按 4.3 周）。\n", sep = "")

cat("\n=== 8. 一个与正文有关的数值检查：95% vs 90% 区间的尾面积 ===\n")
cat("新药双侧 95%：每尾面积 ",
    sprintf("%.4f", 1 - pnorm(qnorm(0.975))),
    "；仿制药/生物类似药双侧 90%：每尾面积 ",
    sprintf("%.4f", 1 - pnorm(qnorm(0.95))), "\n", sep = "")
cat("单侧 5% 临界值 z = ", sprintf("%.4f", qnorm(0.95)),
    "；双侧 5% 的临界值 z = ", sprintf("%.4f", qnorm(0.975)),
    "；两者平方 = ", sprintf("%.4f", qnorm(0.975)^2), " 与 ",
    sprintf("%.4f", qnorm(0.95)^2), "\n", sep = "")
