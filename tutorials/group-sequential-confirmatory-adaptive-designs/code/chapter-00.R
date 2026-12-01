# ============================================================
# 第 00 讲：学习规划与工作流
# 教学实现，不是原书代码。原书没有随书 R 脚本。
# 运行环境：R 4.6.0；用到 mvtnorm 做多元正态积分交叉核对。
# ============================================================

cat("=== 1. 全书结构 ===\n")
chapters <- data.frame(
  num = 1:12,
  title = c("重复显著性检验", "各阶段规模相同的程序", "各阶段规模不同的设计",
            "置信区间、p 值与点估计", "应用", "自适应成组序贯检验",
            "自适应设计的决策工具", "最优自适应设计",
            "两阶段自适应设计的估计与 p 值", "生存数据下的自适应设计",
            "自适应设计中的多重检验", "应用与案例研究"),
  part = c(rep("I", 5), rep("II", 5), rep("III", 2)),
  start = c(3, 27, 79, 115, 137, 193, 237, 261, 277, 313, 327, 335),
  sections = c(4, 5, 5, 3, 4, 5, 5, 4, 4, 4, 3, 4)
)
print(chapters, row.names = FALSE)

cat("\n章数：", nrow(chapters), "\n", sep = "")
cat("一级小节合计：", sum(chapters$sections), "\n", sep = "")
cat("三部分的章数：I =", sum(chapters$part == "I"),
    "，II =", sum(chapters$part == "II"),
    "，III =", sum(chapters$part == "III"), "\n")
cat("13 讲 = 00 + 12 章；软件附录并入第 12 讲。\n")

cat("\n=== 2. 章起点与相邻间隔 ===\n")
starts <- c(chapters$start, 377)   # 377 = 软件附录起点
gaps <- diff(starts)
out <- data.frame(
  from = c(paste0("第 ", 1:12, " 章"), "附录"),
  start = starts,
  next_start = c(starts[-1], 383),  # 附录之后是 References 383
  gap = c(gaps, 383 - 377)
)
print(out, row.names = FALSE)
cat("注意：gap 是相邻结构起点的差，含章间分隔页/空白页，不是精确章长。\n")
cat("EPUB 目录不给章末页，因此本教程只引用章起点。\n")

cat("\n=== 3. 三部分的起点范围（只按章起点）===\n")
for (p in c("I", "II", "III")) {
  sub <- chapters[chapters$part == p, ]
  cat("Part ", p, "：第 ", min(sub$num), "–", max(sub$num), " 章，起点 ",
      min(sub$start), "–", max(sub$start), "（", nrow(sub), " 章）\n", sep = "")
}

cat("\n=== 4. 译本 26 个 HTML 的构成 ===\n")
translation_kind <- c(rep("前置", 8), rep("Part 分隔页", 3), rep("正文章", 12),
                      "软件附录", "References", "Index")
print(table(translation_kind))
cat("合计：", length(translation_kind), " 个文件 = 8 + 3 + 12 + 1 + 1 + 1\n", sep = "")
cat("正文只有 12 章：chapter10–chapter23。\n")

cat("\n=== 5. 讲次与学习负担 ===\n")
cat("讲次：", 1 + 12, "（00 + 12 章）\n", sep = "")
cat("每讲按 3–6 小时估算：", 13 * 3, "–", 13 * 6, " 小时；",
    "按每周 1 讲约 ", round(13 / 4.3, 1), " 个月（每月 4.3 周）。\n", sep = "")

cat("\n=== 6. 主色 #554a6b 的 WCAG 对比度 ===\n")
srgb <- function(hex) {
  hex <- sub("^#", "", hex)
  strtoi(substring(hex, c(1, 3, 5), c(2, 4, 6)), 16L) / 255
}
lin <- function(c) ifelse(c <= 0.04045, c / 12.92, ((c + 0.055) / 1.055)^2.4)
lum <- function(hex) sum(c(0.2126, 0.7152, 0.0722) * lin(srgb(hex)))
contrast <- function(a, b) {
  la <- lum(a); lb <- lum(b)
  (max(la, lb) + 0.05) / (min(la, lb) + 0.05)
}
cat("浅色主题：accent #554a6b 对 surface #fdfefe = ",
    round(contrast("#554a6b", "#fdfefe"), 2), ":1\n", sep = "")
cat("浅色主题：accent #554a6b 对背景 #f4f7f8 = ",
    round(contrast("#554a6b", "#f4f7f8"), 2), ":1\n", sep = "")
cat("反白：白字 #ffffff 对 accent #554a6b = ",
    round(contrast("#ffffff", "#554a6b"), 2), ":1\n", sep = "")
cat("深色主题：accent #c3b8d9 对 surface #161d21 = ",
    round(contrast("#c3b8d9", "#161d21"), 2), ":1\n", sep = "")
cat("深色主题：accent #c3b8d9 对背景 #0f1417 = ",
    round(contrast("#c3b8d9", "#0f1417"), 2), ":1\n", sep = "")
cat("对照 WCAG AA：正文 ≥ 4.5:1，大字号 ≥ 3:1；以上均通过。\n")

cat("\n=== 7. 预告：重复检验为什么需要更大的临界值 ===\n")
suppressPackageStartupMessages(library(mvtnorm))
K <- 5
# 等信息阶段的独立增量结构：corr(Z_i, Z_j) = sqrt(i / j)，i < j
R <- outer(1:K, 1:K, function(i, j) sqrt(pmin(i, j) / pmax(i, j)))
fwer <- function(c) {
  # Miwa 算法在低维下是确定性的，避免随机积分让输出不可复现
  as.numeric(1 - pmvnorm(upper = rep(c, K), mean = rep(0, K), corr = R,
                         algorithm = Miwa(steps = 128)))
}
cat("K = 5 个等信息阶段，单侧 α = 0.025。\n")
cat("若每个阶段都用固定样本临界值 1.96：I 类错误 = ",
    sprintf("%.4f", fwer(1.96)), "（名义 0.025，膨胀 ",
    sprintf("%.1f", fwer(1.96) / 0.025), " 倍）\n", sep = "")
cstar <- uniroot(function(c) fwer(c) - 0.025, interval = c(1.5, 4))$root
cat("把每阶段临界值统一提高到 c = ", sprintf("%.4f", cstar),
    "，I 类错误 = ", sprintf("%.4f", fwer(cstar)), "。\n", sep = "")
cat("这是 Pocock 型常数边界（等信息阶段）的一个数值预览；\n")
cat("第 1–2 章会给出正式定义、递推积分与设计比较。\n")

cat("\n=== 8. 一个 R 环境事实 ===\n")
cat("R 版本：", R.version.string, "\n", sep = "")
cat("mvtnorm 可用：", requireNamespace("mvtnorm", quietly = TRUE), "\n", sep = "")
cat("rpact 可用：", requireNamespace("rpact", quietly = TRUE), "\n", sep = "")
cat("gsDesign 可用：", requireNamespace("gsDesign", quietly = TRUE), "\n", sep = "")
cat("原书附录介绍 rpact 与 gsDesign，但本机未安装；教程用 base R 手写实现。\n")
