## 第 12 章 分类数据分析的历史巡览
## 原书第 12 章没有数据集；本脚本只做两项教学复算：
##   (1) 模拟 Fisher 1926 年的 11,688 张 2×2 表，检查 E(X^2) ≈ df
##   (2) 复算肾结石例子的分层/合并优势比（Simpson 悖论）
## 本机 R 4.6.0 实跑。所有数字均为教学模拟，不是原书数据。

cat("R 版本：", R.version.string, "\n")

## 1. Fisher 的 11,688 张表：固定边际下的卡方均值
cat("\n================ 1. E(X^2) 与自由度 ================\n")
cat("原书叙述：Fisher 1926 年用 E.S. Pearson 随机生成的 11,688 张表，\n")
cat("得到样本平均 X^2 = 1.00001（df = 1），而 Pearson 的 rc - 1 = 3。\n")
cat("下面用 r2dtable 做同类模拟。边际相同（每行每列合计 = m）时，\n")
cat("2×2 表只有一个自由格，理论 df = 1。\n\n")

set.seed(1)
B <- 11688
margins <- c(5, 10, 20, 50, 100)
res <- data.frame(margin = margins, mean_X2 = NA_real_, var_X2 = NA_real_)
for (i in seq_along(margins)) {
  m <- margins[i]
  tabs <- r2dtable(B, c(m, m), c(m, m))
  X2 <- vapply(tabs, function(tab) {
    E <- outer(rowSums(tab), colSums(tab)) / sum(tab)
    sum((tab - E)^2 / E)
  }, numeric(1))
  res$mean_X2[i] <- mean(X2)
  res$var_X2[i]  <- var(X2)
  cat(sprintf("边际 m = %3d：mean(X^2) = %.4f，var(X^2) = %.4f\n",
              m, mean(X2), var(X2)))
}
cat("\n说明：m 增大时 mean(X^2) 趋近 df = 1；m=5 时离散性强，偏离较大。\n")
cat("本机结果不是 1.00001；精确到小数点后五位依赖 Fisher 当年的表生成方式，\n")
cat("无法用今天的 r2dtable 逐位复现。\n")
write.csv(res, "data/ch12-x2-simulation.csv", row.names = FALSE)
cat("已写 data/ch12-x2-simulation.csv\n")

## 2. 肾结石数据：Simpson 悖论
cat("\n================ 2. 肾结石：分层与合并 OR ================\n")
## 表：治疗 A / 治疗 B，成功 / 失败
tab_small <- matrix(c(81, 6, 234, 36), nrow = 2, byrow = TRUE,
                   dimnames = list(c("A", "B"), c("success", "failure")))
tab_large <- matrix(c(192, 71, 55, 25), nrow = 2, byrow = TRUE,
                    dimnames = list(c("A", "B"), c("success", "failure")))
tab_comb  <- tab_small + tab_large
print(tab_small); print(tab_large); print(tab_comb)

or_sample <- function(tab) {
  (tab[1, 1] / tab[1, 2]) / (tab[2, 1] / tab[2, 2])
}
cat("\n样本 OR（A vs B）：\n")
cat("  小结石 =", round(or_sample(tab_small), 4), "\n")
cat("  大结石 =", round(or_sample(tab_large), 4), "\n")
cat("  合并   =", round(or_sample(tab_comb), 4), "\n")

cat("\nFisher 精确检验（条件 OR 与 P 值）：\n")
for (nm in c("小结石", "大结石", "合并")) {
  tab <- switch(nm, "小结石" = tab_small, "大结石" = tab_large, "合并" = tab_comb)
  ft <- fisher.test(tab)
  cat(sprintf("  %s：条件 OR = %.4f，95%% CI = [%.4f, %.4f]，P = %.4g\n",
              nm, ft$estimate, ft$conf.int[1], ft$conf.int[2], ft$p.value))
}

cat("\n结论：两层内 A 都优于 B（OR > 1），合并后 B 优于 A（OR < 1）。\n")
cat("原因：A 更多用于大结石（263/350），B 更多用于小结石（270/350）；\n")
cat("结石大小与治疗选择、成功率都相关，是混杂因素。\n")

## 3. 分层权重：为什么合并 OR 会反转
cat("\n================ 3. 分层构成 ================\n")
cat("A 组大结石占比 =", 263/350, "；B 组大结石占比 =", 55/350, "\n")
cat("小结石成功率（A, B）=", 81/87, 234/270, "\n")
cat("大结石成功率（A, B）=", 192/263, 55/80, "\n")
cat("合并成功率（A, B）=", 273/350, 289/350, "\n")
cat("A 在大结石上的成功率较低，而 A 的大结石病例更多，\n")
cat("因此合并成功率被拉低——这是加权构成造成的，不是治疗效果的因果证据。\n")

## 4. 自由度公式的算术核对
cat("\n================ 4. 自由度公式 ================\n")
for (r in 2:4) for (c in 2:4) {
  cat(sprintf("r=%d, c=%d：rc-1 = %2d，Fisher df = %2d，差额 = %d\n",
              r, c, r*c - 1, (r-1)*(c-1), (r-1)+(c-1)))
}
