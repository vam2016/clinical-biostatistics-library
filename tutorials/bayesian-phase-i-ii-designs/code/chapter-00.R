# chapter-00.R — 《Bayesian Designs for Phase I–II Clinical Trials》学习规划核算
# 只做页码、篇幅、图表密度与学习负担的算术核对；不依赖任何第三方 R 包。
# 运行：Rscript code/chapter-00.R

chapters <- data.frame(
  num = 1:14,
  short = c("为什么合并", "Ⅰ–Ⅱ 期范式", "设定先验", "疗效–毒性权衡",
            "迟发结局", "效用设计", "个体化剂量", "联合试验",
            "分子靶向", "两个周期", "剂量与方案", "处理退出",
            "动脉内 tPA", "早产儿镇静"),
  part = c(rep("基础与动机", 3), rep("疗效–毒性权衡的核心", 3),
           rep("个体化与联合", 2), rep("靶向、周期与方案", 3),
           rep("退出与临床案例", 3)),
  start = c(1, 29, 43, 59, 89, 105, 129, 149, 179, 203, 223, 245, 253, 267),
  end   = c(28, 42, 58, 88, 104, 128, 148, 178, 202, 222, 244, 252, 266, 282),
  blank_end = c(NA, NA, 58, 88, NA, NA, NA, NA, NA, NA, NA, NA, 266, NA),
  figures = c(6, 2, 1, 17, 10, 10, 17, 15, 8, 4, 7, 6, 13, 14),
  tables  = c(5, 2, 1, 6, 1, 7, 6, 9, 5, 4, 6, 1, 3, 7)
)
chapters$pages <- chapters$end - chapters$start + 1
chapters$share <- 100 * chapters$pages / sum(chapters$pages)

cat("== 1. 14 章页数与占比 ==\n")
print(chapters[, c("num", "short", "part", "start", "end", "pages", "share", "figures", "tables")],
      row.names = FALSE, digits = 2)

cat("\n正文合计页数：", sum(chapters$pages), "\n")
cat("其中章末空白页数：", sum(!is.na(chapters$blank_end)), "（印刷 ",
    paste(chapters$blank_end[!is.na(chapters$blank_end)], collapse = "、"), "）\n", sep = "")
cat("有正文的页数：", sum(chapters$pages) - sum(!is.na(chapters$blank_end)), "\n")
cat("最短章：第 ", chapters$num[which.min(chapters$pages)], " 章（",
    min(chapters$pages), " 页）；最长章：第 ",
    paste(chapters$num[chapters$pages == max(chapters$pages)], collapse = "、"),
    " 章（", max(chapters$pages), " 页）\n", sep = "")

cat("\n== 2. 五段结构 ==\n")
part_levels <- c("基础与动机", "疗效–毒性权衡的核心", "个体化与联合",
                 "靶向、周期与方案", "退出与临床案例")
chapters$part <- factor(chapters$part, levels = part_levels)
parts <- split(chapters, chapters$part)
part_tab <- data.frame(
  part = names(parts),
  chapters = sapply(parts, function(x) paste(x$num, collapse = "、")),
  pages = sapply(parts, function(x) sum(x$pages)),
  figures = sapply(parts, function(x) sum(x$figures)),
  tables = sapply(parts, function(x) sum(x$tables)),
  share = sapply(parts, function(x) round(100 * sum(x$pages) / 282, 1))
)
print(part_tab, row.names = FALSE)
cat("五段页数合计：", sum(part_tab$pages), "；占比合计：",
    sum(part_tab$share), "%\n", sep = "")

cat("\n== 3. 图表密度 ==\n")
cat("正文 <table>：", sum(chapters$tables), "\n", sep = "")
cat("正文 <figure>：", sum(chapters$figures), "（每个 figure 含 1 个 <img>）\n", sep = "")
cat("按图/图片元素计：", 2 * sum(chapters$figures), "；再加封面/封底各 1 对：",
    2 * sum(chapters$figures) + 4, "\n", sep = "")
cat("图最多的章：第 ", chapters$num[which.max(chapters$figures)], " 章（",
    max(chapters$figures), " 图）；表最多的章：第 ",
    chapters$num[which.max(chapters$tables)], " 章（", max(chapters$tables), " 表）\n", sep = "")
cat("平均每章：", round(mean(chapters$figures), 2), " 图、",
    round(mean(chapters$tables), 2), " 表\n", sep = "")

cat("\n== 4. 页码偏移锚点核对 ==\n")
anchors <- data.frame(
  printed = c(1, 29, 43, 59, 89, 105, 129, 149, 179, 203, 223, 245, 253, 267, 283, 300),
  pdf     = c(16, 44, 58, 74, 104, 120, 144, 164, 194, 218, 238, 260, 268, 282, 298, 315),
  label   = c(paste("第", 1:14, "章首页"), "参考文献首页", "参考文献末页")
)
anchors$offset <- anchors$pdf - anchors$printed
print(anchors, row.names = FALSE)
stopifnot(all(anchors$offset == 15))
cat("全部 ", nrow(anchors), " 个锚点偏移为 +15：通过\n", sep = "")

cat("\n== 5. 译本文件号换算 ==\n")
tr <- data.frame(
  chapter = 1:14,
  file = sprintf("chapter%02d.html", 1:14 + 3)
)
print(tr, row.names = FALSE)
cat("前置：chapter01 封面、chapter02 目录、chapter03 前言；",
    "后置：chapter18 参考文献、chapter19 封底\n", sep = "")

cat("\n== 6. 学习负担（按每讲 3–6 小时）==\n")
cat("15 讲：", 15 * 3, "–", 15 * 6, " 小时\n", sep = "")
cat("14 章：", 14 * 3, "–", 14 * 6, " 小时\n", sep = "")
cat("每周 1 讲：约 ", 15, " 周；每周 2 讲：约 ", ceiling(15 / 2), " 周\n", sep = "")

cat("\n== 7. 三项一致性检查 ==\n")
cat("页数和 = 282：", sum(chapters$pages) == 282, "\n", sep = "")
cat("参考文献 283–300 共 ", 300 - 283 + 1, " 页；正文末页 282 + 1 = 283：",
    283 == 282 + 1, "\n", sep = "")
cat("图元素计数 2×130 + 4 = 264：", 2 * sum(chapters$figures) + 4 == 264, "\n", sep = "")
