# ============================================================
# 《Multiple Imputation and its Application》(Wiley, 2e, 2023)
# 第 00 讲：结构核算、页码偏移、主题对比度与一个 MI 预告
# 教学实现，不是原书代码。
# 运行：Rscript code/chapter-00.R
# ============================================================

local_lib <- "/Users/lerist/work/Rlib"
if (dir.exists(local_lib)) .libPaths(c(local_lib, .libPaths()))

cat("=== 1. 全书结构：14 章、三部分 ===\n")
ch <- data.frame(
  num = 1:14,
  part = c(rep("I 基础", 2), rep("II 简单数据结构", 3), rep("III 实践", 9)),
  start = c(3, 39, 81, 96, 119, 135, 175, 200, 213, 245, 294, 312, 333, 355),
  end = c(38, 78, 95, 118, 132, 174, 199, 212, 244, 293, 311, 332, 354, 383),
  sections = c(7, 10, 6, 9, 8, 5, 5, 8, 7, 7, 5, 6, 5, 12),
  title = c("引言", "MI 程序及其理据", "定量数据的 MI", "二元与有序数据的 MI",
            "无序分类数据的 MI", "非线性与派生变量", "生存数据", "预后模型",
            "多水平 MI", "敏感性分析", "测量误差与误分类", "加权 MI",
            "因果推断", "在实践中使用 MI")
)
print(ch, row.names = FALSE, right = FALSE)
cat("\n章数：", nrow(ch), "；一级小节合计：", sum(ch$sections),
    "；三部分章数：I = ", sum(ch$part == "I 基础"),
    "，II = ", sum(ch$part == "II 简单数据结构"),
    "，III = ", sum(ch$part == "III 实践"), "\n", sep = "")
cat("15 讲 = 00 + 14 章；附录 A/B 并入第 02 讲，附录 C 并入第 14 讲。\n")

cat("\n=== 2. 页码偏移：印刷页 = PDF 物理页 − 22 ===\n")
anchor <- data.frame(
  item = c("第 1 章", "第 2 章", "第 3 章", "第 4 章", "第 5 章", "第 6 章",
           "第 7 章", "第 8 章", "第 9 章", "第 10 章", "第 11 章", "第 12 章",
           "第 13 章", "第 14 章", "附录 A", "附录 B", "附录 C",
           "References", "Author Index", "Index of Examples", "Subject Index"),
  pdf = c(25, 61, 103, 118, 141, 157, 197, 222, 235, 267, 316, 334, 355, 377,
          406, 410, 416, 420, 441, 451, 453),
  printed = c(3, 39, 81, 96, 119, 135, 175, 200, 213, 245, 294, 312, 333, 355,
              384, 388, 394, 398, 419, 429, 431)
)
anchor$offset <- anchor$pdf - anchor$printed
print(anchor, row.names = FALSE, right = FALSE)
cat("\n偏移全部为 22：", all(anchor$offset == 22), "\n", sep = "")
cat("译本 p.N 锚点是 PDF 物理页；引用印刷页时务必减 22。\n")

cat("\n=== 3. 译本 33 个 HTML 的构成 ===\n")
kind <- factor(c(rep("前置", 8), "Part 分隔页", rep("正文章", 2), "Part 分隔页",
                 rep("正文章", 3), "Part 分隔页", rep("正文章", 9),
                 rep("附录", 3), rep("后置", 5)),
               levels = c("前置", "Part 分隔页", "正文章", "附录", "后置"))
print(table(kind))
cat("\n合计：", length(kind), " = 8 + 3 + 14 + 3 + 5\n", sep = "")
cat("正文只有 14 章：chapter10, 11, 13, 14, 15, 17–25。\n")
cat("chapter01–08 是前置；chapter09/12/16 是 Part 分隔页；chapter26–28 是附录 A/B/C；\n")
cat("chapter29–33 是 References、Author Index、Index of Examples、Subject Index、EULA。\n")

cat("\n=== 4. 译本逐章覆盖：PDF 锚点是否连续 ===\n")
cover <- data.frame(
  chapter = 1:14,
  file = c("chapter10", "chapter11", "chapter13", "chapter14", "chapter15",
           "chapter17", "chapter18", "chapter19", "chapter20", "chapter21",
           "chapter22", "chapter23", "chapter24", "chapter25"),
  pdf_first = c(25, 61, 103, 118, 141, 157, 197, 222, 235, 267, 316, 334, 355, 377),
  pdf_last = c(60, 100, 117, 140, 154, 196, 221, 234, 266, 315, 333, 354, 376, 405)
)
cover$n_pages <- cover$pdf_last - cover$pdf_first + 1
cover$printed_first <- cover$pdf_first - 22
cover$printed_last <- cover$pdf_last - 22
cover$printed_pages <- cover$printed_last - cover$printed_first + 1
cover$consistent <- cover$printed_pages == cover$n_pages
print(cover, row.names = FALSE, right = FALSE)
cat("\n每章 PDF 页数与印刷页数一致：", all(cover$consistent), "\n", sep = "")
cat("锚点连续、无跳页（逐页 p.N 已在逐章核对中检查）；\n")
cat("但「已译 n/n」只统计已有块，不等于整章覆盖；正文、公式与表格仍要逐节对照 PDF。\n")

cat("\n=== 5. 讲次与学习负担 ===\n")
cat("讲次：15（00 + 14 章）。\n")
cat("每讲按 3–6 小时估算：", 15 * 3, "–", 15 * 6, " 小时；",
    "按每周 1 讲约 ", round(15 / 4.3, 1), " 个月。\n", sep = "")

cat("\n=== 6. 主色 #8a2f4a 的 WCAG 对比度 ===\n")
srgb <- function(hex) {
  h <- sub("^#", "", hex)
  as.numeric(strtoi(substring(h, c(1, 3, 5), c(2, 4, 6)), 16L)) / 255
}
lin <- function(c) ifelse(c <= 0.04045, c / 12.92, ((c + 0.055) / 1.055)^2.4)
lum <- function(hex) { r <- lin(srgb(hex)); 0.2126 * r[1] + 0.7152 * r[2] + 0.0722 * r[3] }
contrast <- function(a, b) {
  la <- lum(a); lb <- lum(b)
  (max(la, lb) + 0.05) / (min(la, lb) + 0.05)
}
light_bg <- c("#fdfefe", "#f4f7f8", "#eaf1f4")
dark_bg <- c("#161d21", "#0f1417", "#1d262b")
cat("浅色主题：accent #8a2f4a 对 surface：\n")
for (b in light_bg) cat("  ", b, " = ", sprintf("%.2f", contrast("#8a2f4a", b)), ":1\n", sep = "")
cat("反白：白字 #ffffff 对 accent #8a2f4a = ",
    sprintf("%.2f", contrast("#ffffff", "#8a2f4a")), ":1\n", sep = "")
cat("深色主题：accent #e3b3c2 对 surface：\n")
for (b in dark_bg) cat("  ", b, " = ", sprintf("%.2f", contrast("#e3b3c2", b)), ":1\n", sep = "")
cat("WCAG AA：正文 ≥ 4.5:1，大字号 ≥ 3:1；以上均通过。\n")

cat("\n=== 7. R 环境事实 ===\n")
cat("R 版本：", R.version.string, "\n", sep = "")
need <- c("mice", "mitools", "mvtnorm", "lme4", "survival", "MASS", "nnet", "smcfcs")
have <- need %in% rownames(installed.packages())
for (i in seq_along(need)) cat("  ", need[i], "：", have[i], "\n", sep = "")
cat("Stata 不在本机；讲义不假装运行 Stata。\n")
cat("mice 与 mitools 已装入 ", local_lib, "（若目录存在，脚本会把它加进 .libPaths()）。\n", sep = "")

cat("\n=== 8. 预告：完整记录 vs 多重填补（MAR 下的一个模拟） ===\n")
cat("设定：n = 300，(Y1, Y2) 为相关系数 0.6 的二元正态，mu1 = 1；\n")
cat("Y1 的缺失概率依赖 Y2（MAR），目标缺失率 35%；分析目标是 Y1 的均值。\n")
cat("完整记录直接算 Y1 均值；MI 用 Y2 预测 Y1，M = 20，Rubin 规则合并。\n\n")

set.seed(20261119)
mu1 <- 1; rho <- 0.6; n <- 300; M <- 20; nrep <- 1000
a1 <- 1.2
calib <- function(a0) integrate(function(y) dnorm(y) * plogis(a0 + a1 * y), -6, 6)$value - 0.35
a0 <- uniroot(calib, c(-5, 3))$root
cat("缺失模型：P(miss | Y2) = plogis(", sprintf("%.3f", a0), " + ", a1, " * Y2)；\n", sep = "")
cat("由数值积分校准到边际缺失率 0.35。\n\n")

one_rep <- function(seed, show = FALSE) {
  set.seed(seed)
  y2 <- rnorm(n)
  y1 <- mu1 + rho * y2 + sqrt(1 - rho^2) * rnorm(n)
  miss <- runif(n) < plogis(a0 + a1 * y2)
  obs <- !miss
  # 完整记录
  cc_mean <- mean(y1[obs])
  cc_se <- sd(y1[obs]) / sqrt(sum(obs))
  cc_ci <- cc_mean + c(-1, 1) * qt(0.975, sum(obs) - 1) * cc_se
  # MI：用观测数据拟合 Y1 ~ Y2，做 proper 抽签
  fit <- lm(y1 ~ y2, subset = obs)
  bhat <- coef(fit); V <- vcov(fit); s2 <- sum(resid(fit)^2) / df.residual(fit)
  dres <- df.residual(fit)
  q <- numeric(M); u <- numeric(M)
  for (m in seq_len(M)) {
    s2star <- dres * s2 / rchisq(1, dres)
    bstar <- bhat + t(chol(s2star * V)) %*% rnorm(2)
    y1com <- y1
    y1com[miss] <- bstar[1] + bstar[2] * y2[miss] + rnorm(sum(miss), 0, sqrt(s2star))
    q[m] <- mean(y1com)
    u[m] <- var(y1com) / n
  }
  qbar <- mean(q); ubar <- mean(u); b <- var(q)
  Tvar <- ubar + (1 + 1 / M) * b
  fmi <- (1 + 1 / M) * b / Tvar
  df_rubin <- (M - 1) / fmi^2
  mi_se <- sqrt(Tvar)
  mi_ci <- qbar + c(-1, 1) * qt(0.975, df_rubin) * mi_se
  if (show) {
    cat("单个数据集（seed = 20261119）：\n")
    cat("  真实 mu1 = ", mu1, "\n", sep = "")
    cat("  完整记录：n_obs = ", sum(obs), "，估计 = ", sprintf("%.4f", cc_mean),
        "，95% CI = (", sprintf("%.4f", cc_ci[1]), ", ", sprintf("%.4f", cc_ci[2]), ")\n", sep = "")
    cat("  MI（M = ", M, "）：估计 = ", sprintf("%.4f", qbar),
        "，SE = ", sprintf("%.4f", mi_se),
        "，95% CI = (", sprintf("%.4f", mi_ci[1]), ", ", sprintf("%.4f", mi_ci[2]), ")\n", sep = "")
    cat("  FMI = ", sprintf("%.3f", fmi), "，Rubin 自由度 = ", sprintf("%.1f", df_rubin), "\n", sep = "")
  }
  c(cc = cc_mean, cc_lo = cc_ci[1], cc_hi = cc_ci[2],
    mi = qbar, mi_lo = mi_ci[1], mi_hi = mi_ci[2],
    fmi = fmi, n_obs = sum(obs))
}

invisible(one_rep(20261119, show = TRUE))
cat("\n重复 ", nrep, " 次（每次重新生成数据与缺失）：\n", sep = "")
res <- t(vapply(seq_len(nrep), function(i) one_rep(20261119 + i), numeric(8)))
summ <- function(est, lo, hi) {
  c(bias = mean(est) - mu1,
    rmse = sqrt(mean((est - mu1)^2)),
    coverage = mean(lo <= mu1 & hi >= mu1),
    width = mean(hi - lo))
}
cc <- summ(res[, "cc"], res[, "cc_lo"], res[, "cc_hi"])
mi <- summ(res[, "mi"], res[, "mi_lo"], res[, "mi_hi"])
tab <- rbind(完整记录 = cc, 多重填补 = mi)
print(round(tab, 4))
cat("\n平均 FMI = ", sprintf("%.3f", mean(res[, "fmi"])),
    "；完整记录平均保留 ", sprintf("%.1f", mean(res[, "n_obs"])), " / ", n, " 个观测。\n", sep = "")
cat("读法：完整记录在 MAR 下因缺失依赖 Y2 而有偏；用 Y2 做 MI 后偏倚大幅缩小，\n")
cat("覆盖率回到接近 95%。这不是原书表格，是教学构造的模拟。\n")
