## 附录：软件附录
## 原书附录（印刷页 331–348）没有数据集；本脚本只做 R 侧的示例复算：
##   表 A.1 的单个比例区间、表 A.2 的政党数据卡方、表 A.3 的品茶表
## SAS / Stata / SPSS 本机未安装，脚本中不伪造它们的运行结果。

cat("R 版本：", R.version.string, "\n")

## 1. 单个比例的检验与四种区间（对应 SAS 表 A.1，9/10）
cat("\n================ 1. 单个比例：9/10 ================\n")
cat("Wald（未截断）:",
    round(0.9 + c(-1, 1) * qnorm(0.975) * sqrt(0.9 * 0.1 / 10), 4), "\n")
print(prop.test(9, 10, correct = FALSE))       # Wilson 得分区间
print(binom.test(9, 10))                        # Clopper–Pearson
cat("Jeffreys:", round(qbeta(c(0.025, 0.975), 9 + 0.5, 1 + 0.5), 4), "\n")
n <- 10; x <- 9; z <- qnorm(0.975)
nt <- n + z^2; pt <- (x + z^2/2)/nt; se <- sqrt(pt*(1-pt)/nt)
cat("Agresti–Coull:", round(pt + c(-1, 1) * z * se, 4), "\n")

## 2. 政党认同与性别（对应 SAS 表 A.2，表 2.4）
cat("\n================ 2. 政党认同 × 性别 ================\n")
pol <- matrix(c(495, 272, 590, 330, 265, 498), nrow = 2, byrow = TRUE,
              dimnames = list(gender = c("female", "male"),
                              party = c("dem", "indep", "rep")))
print(pol)
ct <- chisq.test(pol, correct = FALSE)
cat("Pearson X^2 =", round(ct$statistic, 4), "；df =", ct$parameter,
    "；P =", signif(ct$p.value, 4), "\n")
cat("期望频数：\n"); print(round(ct$expected, 2))
cat("标准化残差：\n"); print(round(ct$stdres, 3))
cat("对数线性（独立性）拟合的偏差 =",
    round(deviance(glm(Freq ~ gender + party, family = poisson,
        data = as.data.frame.table(pol, responseName = "Freq"))), 4), "\n")

## 3. 品茶表（对应 SAS 表 A.3，表 2.7）
cat("\n================ 3. 品茶表 ================\n")
tea <- matrix(c(3, 1, 1, 3), 2, byrow = TRUE,
              dimnames = list(poured = c("tea", "milk"),
                              guess = c("tea", "milk")))
print(tea)
cat("样本 OR =", (3 * 3) / (1 * 1), "\n")
ft <- fisher.test(tea)
cat("条件 MLE OR =", round(ft$estimate, 4),
    "；95% CI = [", round(ft$conf.int[1], 4), ",",
    round(ft$conf.int[2], 2), "]；P =", round(ft$p.value, 4), "\n")
cat("卡方（无连续性校正）P =",
    round(chisq.test(tea, correct = FALSE)$p.value, 4), "\n")

## 4. 三种编码的对照（R 侧）
cat("\n================ 4. 因子编码 ================\n")
cat("contr.treatment(3)：\n"); print(contr.treatment(3))
cat("contr.sum(3)：\n"); print(contr.sum(3))
cat("注：SAS GENMOD 默认相当于 treatment（末类为参照）；\n")
cat("    SAS LOGISTIC 默认相当于 sum-to-zero；R 的 glm 默认 treatment。\n")

## 5. 分组计数与个体记录给出同一张表
cat("\n================ 5. 数据形状 ================\n")
grp <- data.frame(poured = c("tea","tea","milk","milk"),
                  guess  = c("tea","milk","tea","milk"),
                  count  = c(3, 1, 1, 3))
tab_grp <- xtabs(count ~ poured + guess, data = grp)
long <- grp[rep(1:4, grp$count), c("poured", "guess")]
tab_long <- table(long$poured, long$guess)
print(tab_grp); print(tab_long)
cat("两表的格计数相同：", identical(as.numeric(tab_grp), as.numeric(tab_long)), "\n")
cat("Fisher P（分组）=", round(fisher.test(tab_grp)$p.value, 4),
    "；（个体）=", round(fisher.test(tab_long)$p.value, 4), "\n")
