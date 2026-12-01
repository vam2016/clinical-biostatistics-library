# 第 2 章 图 2.1：同一份数据，三种可计算的策略给出三个不同的组间差
# 数据逐格转录自原书图 2.1（印刷页 20），见 data/fig21.csv。
# 运行：Rscript code/chapter-02.R
# 仅用 base R；原书未提供代码，本脚本为教程的复算。

d <- read.csv("data/fig21.csv", stringsAsFactors = FALSE)
d$rescue_after[is.na(d$rescue_after)] <- Inf

## 1. 治疗策略：第 24 周观测值，无论是否用过补救用药
tp <- subset(d, week == 24)
tp_mean <- tapply(tp$change, tp$arm, mean)
tp_diff <- tp_mean[["A"]] - tp_mean[["B"]]

## 2. 复合变量策略：用过补救用药者记为一个预先规定的不利变化值
bad <- 0                      # 教学取值：补救者记为「无变化」；原书用的是 86 mmol/mol 的水平值
cp <- subset(d, week == 24)
cp$value <- ifelse(is.finite(cp$rescue_after), bad, cp$change)
cp_mean <- tapply(cp$value, cp$arm, mean)
cp_diff <- cp_mean[["A"]] - cp_mean[["B"]]

## 3. 治疗期间策略：补救用药之前的测量值的平均
wt <- subset(d, week > 0 & week <= pmin(rescue_after, 24))
wt_mean_subject <- tapply(wt$change, wt$subject, mean)
arm_of <- tapply(d$arm, d$subject, function(x) x[1])
wt_mean <- tapply(wt_mean_subject, arm_of[names(wt_mean_subject)], mean)
wt_diff <- wt_mean[["A"]] - wt_mean[["B"]]

cat("每位受试者在治疗期间策略下的变量值：\n")
print(round(wt_mean_subject, 3))

cat("\n组均值与组间差（A - B）：\n")
res <- data.frame(
  strategy = c("治疗策略", "复合变量策略 (bad = 0)", "治疗期间策略"),
  mean_A = c(tp_mean[["A"]], cp_mean[["A"]], wt_mean[["A"]]),
  mean_B = c(tp_mean[["B"]], cp_mean[["B"]], wt_mean[["B"]]),
  diff   = c(tp_diff, cp_diff, wt_diff)
)
print(res, row.names = FALSE, digits = 3)
