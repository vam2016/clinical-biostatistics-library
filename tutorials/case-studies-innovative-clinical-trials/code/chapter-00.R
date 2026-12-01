# 第 00 讲：学习规划与工作流 —— 页码、篇幅与学习负担的复算
# 运行：Rscript code/chapter-00.R
# 数据来源：chapters.json 与 progress.json 的 page_offset（2026-11-08 用 PDF 逐章首核实）

# ---- 1. 16 章的印刷页范围 ----
ch <- data.frame(
  num   = 1:16,
  start = c(1, 19, 28, 45, 56, 68, 95, 149, 156, 173, 191, 205, 221, 237, 248, 274),
  end   = c(18, 27, 44, 55, 67, 94, 148, 155, 172, 190, 204, 220, 236, 247, 273, 282),
  thread = c("overview", "bayes", "early", "bayes", "endpoint", "endpoint", "endpoint",
             "data", "data", "data", "endpoint", "data", "early", "bayes", "early", "early")
)
ch$pages <- ch$end - ch$start + 1

cat("== 1. 章数与总页数 ==\n")
cat("chapters:", nrow(ch), "  total printed pages:", sum(ch$pages), "\n")
cat("body end (printed):", max(ch$end), "  index pages:", 283:292, "\n\n")

cat("== 2. 每章页数 ==\n")
print(ch[, c("num", "start", "end", "pages")], row.names = FALSE)

cat("\n== 3. 最长与最短 ==\n")
cat("longest : ch", ch$num[which.max(ch$pages)], " ", ch$pages[which.max(ch$pages)], "pp\n")
cat("shortest: ch", ch$num[which.min(ch$pages)], " ", ch$pages[which.min(ch$pages)], "pp\n")
top3 <- ch[order(-ch$pages)[1:3], ]
cat("top-3   : ch", paste(top3$num, collapse = ", "), " total", sum(top3$pages), "pp =",
    round(100 * sum(top3$pages) / sum(ch$pages), 1), "% of body\n")
cat("ch7 share:", round(100 * ch$pages[7] / sum(ch$pages), 1), "%\n\n")

cat("== 4. 四条主线 ==\n")
for (th in c("bayes", "endpoint", "data", "early")) {
  s <- subset(ch, thread == th)
  cat(sprintf("%-9s chapters %-14s pages %3d  (%4.1f%%)\n", th,
              paste(s$num, collapse = ","), sum(s$pages),
              100 * sum(s$pages) / sum(ch$pages)))
}
ov <- subset(ch, thread == "overview")
cat(sprintf("%-9s chapters %-14s pages %3d  (%4.1f%%)\n", "overview",
            paste(ov$num, collapse = ","), sum(ov$pages),
            100 * sum(ov$pages) / sum(ch$pages)))
cat("sum check:", sum(ch$pages), "=", 282, "\n\n")

# ---- 5. 页码偏移锚点 ----
printed <- c(1, 19, 28, 45, 56, 68, 95, 149, 156, 173, 191, 205, 221, 237, 248, 274, 283, 292)
pdf     <- c(12, 30, 39, 56, 67, 79, 106, 160, 167, 184, 202, 216, 232, 248, 259, 285, 294, 303)
off <- pdf - printed
cat("== 5. 页码偏移 ==\n")
cat("anchors:", length(off), "  unique offsets:", unique(off), "\n")
cat("all +11:", all(off == 11), "\n\n")

# ---- 6. 译本文件头标的是 PDF 物理页 ----
trans <- data.frame(
  file   = sprintf("chapter%02d.html", 9:24),
  ch     = 1:16,
  pdf_a  = c(12, 30, 39, 56, 67, 79, 106, 160, 167, 184, 202, 216, 232, 248, 259, 285),
  pdf_b  = c(29, 38, 55, 66, 78, 105, 159, 166, 183, 201, 215, 231, 247, 258, 284, 293)
)
trans$printed_a <- trans$pdf_a - 11
trans$printed_b <- trans$pdf_b - 11
cat("== 6. 译本页标换算（PDF -> 印刷）==\n")
print(trans, row.names = FALSE)
cat("\nchapter09 标 12-29 => 印刷", trans$printed_a[1], "-", trans$printed_b[1],
    "；chapter15 标 106-159 => 印刷", trans$printed_a[7], "-", trans$printed_b[7],
    "；chapter24 标 285-293 => 印刷", trans$printed_a[16], "-", trans$printed_b[16], "\n\n")

# ---- 7. 学习负担 ----
cat("== 7. 学习负担估算 ==\n")
cat("17 lectures at 3/4/6 h:", 17 * c(3, 4, 6), "hours\n")
cat("16 chapters at 3/4/6 h:", 16 * c(3, 4, 6), "hours\n")
cat("1 lecture/week  :", 17, "weeks\n")
cat("2 lectures/week:", 17 / 2, "weeks\n")
cat("pages per lecture (average, body only):", round(282 / 16, 1), "\n")
cat("pages per hour at 4 h/lecture (average):", round(282 / (16 * 4), 1), "\n")

# ---- 8. 两个长章的学习单元 ----
cat("\n== 8. 长章单元 ==\n")
cat("ch6 : 6.1-6.4 printed 68-86 (", 86 - 68 + 1, "pp); 6.5 appendix 87-92 (", 92 - 87 + 1, "pp)\n")
cat("ch7 : 7.1 printed 96-107 (", 107 - 96 + 1, "pp); 7.2 108-115 (", 115 - 108 + 1,
    "pp); App A 116-144 (", 144 - 116 + 1, "pp)\n")
cat("ch15: 15.1-15.2 printed 248-259 (", 259 - 248 + 1, "pp); 15.3-15.5 260-272 (",
    272 - 260 + 1, "pp)\n")
