# 第 4 章 logistic 回归
# 全部用 R 实跑（R 4.6.0）。原书数据按 PDF 印刷页 89–122 转录/核对。
# 说明：
# - 鲎（Crabs）完整 173 行数据取自 R 包 glmbb 的 crabs 数据集（本次从 CRAN 安装）。
#   glmbb 文档说明其颜色缩写与 Agresti 原书类别的对应关系：
#     light  = medium light（第 1 类）
#     medium = medium（第 2 类）
#     dark   = medium dark（第 3 类）
#     darker = dark（第 4 类）
#   下面重新命名为颜色 1–4，以免按英文单词误读。
# - Table 4.2（大麻）、习题 4.1（缓解）、习题 4.5（航天飞机）按书中数值录入。
# - mfx、pROC 本次从 CRAN 安装；书中 logitmfx / auc 的输出已实跑复核。
#   自写的 ROC/AUC、平均边际效应（数值导数）保留为「教学实现」，用于对照。

cat("R 版本：", R.version.string, "\n")
cat("开始时间：", format(Sys.time()), "\n\n")

cat("== 0. 数据准备 ==\n")
library(glmbb)   # 只用于 crabs 数据
data(crabs)
crabs$color4 <- factor(crabs$color,
  levels = c("light", "medium", "dark", "darker"),
  labels = c("1_medium_light", "2_medium", "3_medium_dark", "4_dark"))
crabs$y <- as.integer(crabs$satell > 0)
crabs$c <- as.integer(substr(as.character(crabs$color4), 1, 1))
crabs$dark <- as.integer(crabs$c == 4)
cat("行数：", nrow(crabs), "\n")
print(with(crabs, tapply(y, color4, function(z) c(n = length(z), prop = mean(z)))))
cat("\n颜色按 1–4 计分后的样本量：\n"); print(table(crabs$c))
cat("宽度范围：", range(crabs$width), "；均值：", sprintf("%.4f", mean(crabs$width)),
    "；标准差：", sprintf("%.4f", sd(crabs$width)), "\n")
cat("体重范围（kg）：", sprintf("%.3f", range(crabs$weight / 1000)),
    "；均值：", sprintf("%.4f", mean(crabs$weight / 1000)), "\n")

cat("\n== 1. 单变量：宽度与是否拥有卫星鲎 ==\n")
fit_w <- glm(y ~ width, family = binomial, data = crabs)
print(summary(fit_w))
b <- coef(fit_w); se <- summary(fit_w)$coefficients[, 2]
cat("\n预测方程：logit = ", sprintf("%.4f", b[1]), " + ", sprintf("%.4f", b[2]), " x\n", sep = "")
cat("空偏差 = ", sprintf("%.4f", fit_w$null.deviance), "（df = ", fit_w$df.null,
    "），残差偏差 = ", sprintf("%.4f", deviance(fit_w)), "（df = ", fit_w$df.residual, "）\n", sep = "")
lr <- fit_w$null.deviance - deviance(fit_w)
cat("LR = ", sprintf("%.4f", lr), "，df = 1，P = ", sprintf("%.4g", pchisq(lr, 1, lower.tail = FALSE)), "\n", sep = "")
cat("z = ", sprintf("%.4f", b[2] / se[2]), "，z^2 = ", sprintf("%.4f", (b[2] / se[2])^2), "\n", sep = "")
cat("Wald 95% CI：", sprintf("%.4f", b[2] + c(-1, 1) * qnorm(0.975) * se[2]), "\n")
cat("profile 95% CI：\n"); print(confint(fit_w))
cat("exp(beta) = ", sprintf("%.4f", exp(b[2])), "；profile 区间的 exp：",
    sprintf("%.4f", exp(confint(fit_w)[2, ])), "\n", sep = "")

cat("\n-- 若干 x 处的拟合概率 --\n")
nd <- data.frame(width = c(21.0, 26.3, 26.5, 33.5))
nd$fit <- predict(fit_w, newdata = nd, type = "response")
print(round(nd, 5))
cat("x=26.5 处样本比例：", sum(crabs$y[crabs$width == 26.5]),
    "/", sum(crabs$width == 26.5),
    " = ", sprintf("%.4f", mean(crabs$y[crabs$width == 26.5])), "\n", sep = "")
cat("比例的标准误：", sprintf("%.4f", sqrt(mean(crabs$y[crabs$width == 26.5]) *
    (1 - mean(crabs$y[crabs$width == 26.5])) / sum(crabs$width == 26.5))), "\n", sep = "")

cat("\n-- x=26.5 处拟合概率的 95% CI --\n")
pr <- predict(fit_w, newdata = data.frame(width = 26.5), type = "link", se.fit = TRUE)
cat("logit = ", sprintf("%.5f", pr$fit), "，SE = ", sprintf("%.5f", pr$se.fit),
    "，P = ", sprintf("%.5f", plogis(pr$fit)), "\n", sep = "")
cat("CI（链接尺度直接正态近似）：",
    sprintf("%.5f", plogis(pr$fit + c(-1, 1) * qnorm(0.975) * pr$se.fit)), "\n")

cat("\n-- 中位有效水平、切线斜率 --\n")
cat("中位有效水平 -alpha/beta = ", sprintf("%.4f", -b[1] / b[2]), "\n", sep = "")
pbar <- plogis(b[1] + b[2] * mean(crabs$width))
cat("平均宽度处 pi = ", sprintf("%.4f", pbar),
    "，切线斜率 beta*pi*(1-pi) = ", sprintf("%.4f", b[2] * pbar * (1 - pbar)), "\n", sep = "")
cat("pi=0.5 处斜率 0.25*beta = ", sprintf("%.4f", 0.25 * b[2]), "\n", sep = "")
cat("0.25*profile CI = ", sprintf("%.4f", 0.25 * confint(fit_w)[2, ]), "\n", sep = "")

cat("\n== 2. 大麻使用：性别与种族（表 4.2）==\n")
mari <- data.frame(
  race = factor(c("white", "white", "other", "other"),
                levels = c("other", "white")),
  gender = factor(c("female", "male", "female", "male"),
                  levels = c("female", "male")),
  yes = c(420, 483, 25, 32),
  no = c(620, 579, 55, 62)
)
mari$n <- mari$yes + mari$no
mari$prop <- mari$yes / mari$n
print(mari)
mfit <- glm(yes / n ~ gender + race, family = binomial,
            weights = n, data = mari)
print(summary(mfit))
cat("\n以 female、other 为参照：\n")
cat("alpha = ", sprintf("%.5f", coef(mfit)[1]),
    "，gender(male) = ", sprintf("%.5f", coef(mfit)[2]),
    "，race(white) = ", sprintf("%.5f", coef(mfit)[3]), "\n", sep = "")
cat("空偏差 = ", sprintf("%.4f", mfit$null.deviance),
    "，残差偏差 = ", sprintf("%.4f", deviance(mfit)), "\n", sep = "")
lr_all <- mfit$null.deviance - deviance(mfit)
cat("总体 LR = ", sprintf("%.4f", lr_all), "，df = 2，P = ",
    sprintf("%.4g", pchisq(lr_all, 2, lower.tail = FALSE)), "\n", sep = "")
# 逐项 LR（按偏差差）
m_no_gender <- glm(yes / n ~ race, family = binomial, weights = n, data = mari)
m_no_race <- glm(yes / n ~ gender, family = binomial, weights = n, data = mari)
cat("gender 的 LR = ", sprintf("%.4f", deviance(m_no_gender) - deviance(mfit)),
    "，P = ", sprintf("%.4g", pchisq(deviance(m_no_gender) - deviance(mfit), 1,
                                     lower.tail = FALSE)), "\n", sep = "")
cat("race 的 LR = ", sprintf("%.4f", deviance(m_no_race) - deviance(mfit)),
    "，P = ", sprintf("%.4g", pchisq(deviance(m_no_race) - deviance(mfit), 1,
                                     lower.tail = FALSE)), "\n", sep = "")
cat("gender OR = ", sprintf("%.4f", exp(coef(mfit)[2])),
    "，race OR = ", sprintf("%.4f", exp(coef(mfit)[3])), "\n", sep = "")

cat("\n== 3. 宽度 + 颜色（因子）==\n")
fit_cf <- glm(y ~ width + color4, family = binomial, data = crabs)
print(summary(fit_cf))
cat("残差偏差 = ", sprintf("%.4f", deviance(fit_cf)),
    "，df = ", df.residual(fit_cf), "\n", sep = "")
cat("颜色 LR = ", sprintf("%.4f", deviance(fit_w) - deviance(fit_cf)),
    "，df = 3，P = ",
    sprintf("%.4g", pchisq(deviance(fit_w) - deviance(fit_cf), 3, lower.tail = FALSE)), "\n", sep = "")
cc <- coef(fit_cf)
cat("\n各颜色在平均宽度 26.3 处的拟合概率：\n")
nn <- data.frame(width = 26.3, color4 = levels(crabs$color4))
nn$fit <- predict(fit_cf, newdata = nn, type = "response")
print(nn)
cat("颜色 1 与颜色 4 的 logit 差 = ", sprintf("%.4f", -cc[5]),
    "，exp = ", sprintf("%.4f", exp(-cc[5])), "\n", sep = "")
cat("颜色 4 相对颜色 1 的概率差 = ", sprintf("%.4f", nn$fit[4] - nn$fit[1]), "\n", sep = "")

cat("\n== 4. 颜色作为定量变量或二元变量 ==\n")
fit_cq <- glm(y ~ width + c, family = binomial, data = crabs)
print(summary(fit_cq))
cat("定量颜色：", paste(sprintf("%.4f", coef(fit_cq)), collapse = ", "),
    "；偏差 = ", sprintf("%.4f", deviance(fit_cq)),
    "，df = ", df.residual(fit_cq), "\n", sep = "")
cat("与因子模型的 LR = ", sprintf("%.4f", deviance(fit_cq) - deviance(fit_cf)),
    "，df = 2，P = ",
    sprintf("%.4g", pchisq(deviance(fit_cq) - deviance(fit_cf), 2, lower.tail = FALSE)), "\n", sep = "")
cat("exp(-0.509) = ", sprintf("%.4f", exp(coef(fit_cq)[3])),
    "，exp(3*(-0.509)) = ", sprintf("%.4f", exp(3 * coef(fit_cq)[3])), "\n", sep = "")

fit_cb <- glm(y ~ width + dark, family = binomial, data = crabs)
print(summary(fit_cb))
cat("二元深色：", paste(sprintf("%.4f", coef(fit_cb)), collapse = ", "),
    "；偏差 = ", sprintf("%.4f", deviance(fit_cb)),
    "，df = ", df.residual(fit_cb), "\n", sep = "")
cat("与因子模型的 LR = ", sprintf("%.4f", deviance(fit_cb) - deviance(fit_cf)),
    "，df = 2，P = ",
    sprintf("%.4g", pchisq(deviance(fit_cb) - deviance(fit_cf), 2, lower.tail = FALSE)), "\n", sep = "")
cat("exp(-1.3005) = ", sprintf("%.4f", exp(coef(fit_cb)[3])), "\n", sep = "")

cat("\n== 5. 宽度 × 深色交互 ==\n")
fit_int <- glm(y ~ width * dark, family = binomial, data = crabs)
print(summary(fit_int))
bi <- coef(fit_int)
cat("预测方程：", sprintf("%.4f", bi[1]), " + ", sprintf("%.4f", bi[2]),
    "x + ", sprintf("%.4f", bi[3]), "c4 + ", sprintf("%.4f", bi[4]), "x:c4\n", sep = "")
cat("两条线交点 x = ", sprintf("%.4f", -bi[3] / bi[4]), "\n", sep = "")
cat("交互 LR = ", sprintf("%.4f", deviance(fit_cb) - deviance(fit_int)),
    "，df = 1，P = ",
    sprintf("%.4g", pchisq(deviance(fit_cb) - deviance(fit_int), 1, lower.tail = FALSE)), "\n", sep = "")
cat("深色样本量：", sum(crabs$dark), "\n", sep = "")

cat("\n== 6. 汇总效应：概率尺度、边际效应、标准化系数 ==\n")
fit_cb2 <- fit_cb
cat("平均宽度和颜色下的概率：\n")
for (d in 0:1) {
  nd <- data.frame(width = mean(crabs$width), dark = d)
  cat("  dark=", d, "：", sprintf("%.5f", predict(fit_cb2, newdata = nd, type = "response")), "\n", sep = "")
}
qs <- quantile(crabs$width, c(0, .25, .5, .75, 1))
cat("宽度分位数：", sprintf("%.3f", qs), "\n")
nd <- data.frame(width = qs, dark = mean(crabs$dark))
prq <- predict(fit_cb2, newdata = nd, type = "response")
cat("颜色指示变量取均值（", sprintf("%.4f", mean(crabs$dark)),
    "）时各分位数的概率：", paste(sprintf("%.5f", prq), collapse = ", "), "\n", sep = "")
cat("全距概率差 = ", sprintf("%.4f", prq[5] - prq[1]),
    "，四分位距概率差 = ", sprintf("%.4f", prq[4] - prq[2]), "\n", sep = "")
cat("颜色（dark 0→1）在平均宽度处的概率差 = ",
    sprintf("%.4f", predict(fit_cb2, newdata = data.frame(width = mean(crabs$width), dark = 1),
                            type = "response") -
                    predict(fit_cb2, newdata = data.frame(width = mean(crabs$width), dark = 0),
                            type = "response")), "\n", sep = "")

# 平均边际效应（AME）：教学实现
# width 是连续变量：AME = mean(beta1 * pi_i * (1-pi_i))
# dark 是二元变量：mfx 报告的是离散变化 mean(pi_i(dark=1) - pi_i(dark=0))
p_hat <- fitted(fit_cb2)
ame_width <- mean(coef(fit_cb2)[2] * p_hat * (1 - p_hat))
cat("平均边际效应（连续变化）width = ", sprintf("%.5f", ame_width), "\n", sep = "")
X <- model.matrix(fit_cb2)
V <- vcov(fit_cb2)
X0 <- X; X0[, "dark"] <- 0
X1 <- X; X1[, "dark"] <- 1
ame_fun <- function(bb) {
  eta <- as.vector(X %*% bb); p <- plogis(eta)
  c(width = mean(bb[2] * p * (1 - p)),
    dark = mean(plogis(as.vector(X1 %*% bb)) - plogis(as.vector(X0 %*% bb))))
}
cat("dark 的平均离散变化 = ", sprintf("%.5f", ame_fun(coef(fit_cb2))[2]), "\n", sep = "")
# delta 法标准误（教学实现，数值导数）
h <- 1e-6
J <- matrix(0, 2, length(coef(fit_cb2)))
for (j in seq_along(coef(fit_cb2))) {
  bp <- coef(fit_cb2); bp[j] <- bp[j] + h
  bm <- coef(fit_cb2); bm[j] <- bm[j] - h
  J[, j] <- (ame_fun(bp) - ame_fun(bm)) / (2 * h)
}
se_ame <- sqrt(diag(J %*% V %*% t(J)))
cat("AME 的 delta 法 SE：width = ", sprintf("%.5f", se_ame[1]),
    "，dark = ", sprintf("%.5f", se_ame[2]), "\n", sep = "")

cat("标准化系数（教学实现）：\n")
cat("  width: beta * sd(x) = ", sprintf("%.4f", coef(fit_cq)[2] * sd(crabs$width)),
    "；颜色: beta * sd(c) = ", sprintf("%.4f", coef(fit_cq)[3] * sd(crabs$c)), "\n", sep = "")

cat("\n== 7. 预测能力：分类表、ROC/AUC、多重相关 ==\n")
pi_hat <- fitted(fit_cf)   # 使用 width + 颜色因子模型（书中 ROC 用该模型）
yobs <- crabs$y
pi0 <- mean(yobs)
cat("样本中 y=1 的比例 pi0 = ", sprintf("%.4f", pi0), "\n", sep = "")
cat("\n以 pi0 为阈值：\n")
tab <- table(fitted = as.integer(pi_hat >= pi0), observed = yobs)
print(tab)
TP <- tab["1", "1"]; FN <- tab["0", "1"]
FP <- tab["1", "0"]; TN <- tab["0", "0"]
cat("敏感度 = ", sprintf("%.4f", TP / (TP + FN)),
    "，特异度 = ", sprintf("%.4f", TN / (TN + FP)),
    "，总正确率 = ", sprintf("%.4f", (TP + TN) / length(yobs)), "\n", sep = "")
cat("单元计数（书中顺序）：\n")
cat("  y=1, yhat=1: ", TP, "  y=1, yhat=0: ", FN,
    "  y=0, yhat=1: ", FP, "  y=0, yhat=0: ", TN, "\n", sep = "")
cat("\n以 0.50 为阈值：\n")
tab50 <- table(fitted = as.integer(pi_hat >= 0.5), observed = yobs)
print(tab50)
TP <- tab50["1", "1"]; FN <- tab50["0", "1"]
FP <- tab50["1", "0"]; TN <- tab50["0", "0"]
cat("敏感度 = ", sprintf("%.4f", TP / (TP + FN)),
    "，特异度 = ", sprintf("%.4f", TN / (TN + FP)),
    "，总正确率 = ", sprintf("%.4f", (TP + TN) / length(yobs)), "\n", sep = "")

cat("\n-- 留一交叉验证的分类正确率（教学实现）--\n")
loo_correct <- numeric(nrow(crabs))
for (i in 1:nrow(crabs)) {
  f <- glm(y ~ width + color4, family = binomial, data = crabs[-i, ])
  p_i <- predict(f, newdata = crabs[i, ], type = "response")
  loo_correct[i] <- as.integer(p_i >= pi0) == yobs[i]
}
cat("留一正确率 = ", sprintf("%.4f", mean(loo_correct)), "\n", sep = "")

cat("\n-- ROC 曲线与 AUC（教学实现：遍历阈值）--\n")
roc_fun <- function(p, y) {
  th <- sort(unique(c(0, 1, p)))
  sens <- sapply(th, function(t) mean(p[y == 1] >= t))
  spec <- sapply(th, function(t) mean(p[y == 0] < t))
  # 去掉重复点，按 1-spec 排序
  o <- order(1 - spec, sens)
  data.frame(thr = th[o], fpr = (1 - spec)[o], tpr = sens[o])
}
auc_fun <- function(p, y) {
  # Mann–Whitney 形式
  mean(outer(p[y == 1], p[y == 0], ">") + 0.5 * outer(p[y == 1], p[y == 0], "=="))
}
fit_wq <- glm(y ~ width + c, family = binomial, data = crabs)
fit_col <- glm(y ~ color4, family = binomial, data = crabs)
for (nm in c("color only", "width only", "width+color factor",
             "width+dark indicator", "width+color quantitative")) {
  p <- switch(nm,
    "color only" = fitted(fit_col),
    "width only" = fitted(fit_w),
    "width+color factor" = fitted(fit_cf),
    "width+dark indicator" = fitted(fit_cb),
    "width+color quantitative" = fitted(fit_wq))
  cat(sprintf("%-28s AUC = %.4f\n", nm, auc_fun(p, yobs)))
}
roc_f <- roc_fun(fitted(fit_cf), yobs)
cat("ROC 曲线点数：", nrow(roc_f), "\n")
# 报告若干阈值下的敏感度/特异度
for (t in c(0.50, pi0, 0.80)) {
  cat("阈值 ", sprintf("%.4f", t), "：敏感度 ",
      sprintf("%.4f", mean(fitted(fit_cf)[yobs == 1] >= t)),
      "，特异度 ", sprintf("%.4f", mean(fitted(fit_cf)[yobs == 0] < t)), "\n", sep = "")
}

cat("\n-- 使用 mfx 包（本次从 CRAN 安装）复核平均边际效应 --\n")
cat("注：mfx 的 logitmfx 默认 atmean=TRUE；书中用 atmean=FALSE。\n")
if (requireNamespace("mfx", quietly = TRUE)) {
  suppressPackageStartupMessages(library(mfx))
  print(mfx::logitmfx(fit_cb2, atmean = FALSE, data = crabs))
} else {
  cat("mfx 未安装，跳过。\n")
}

cat("\n-- 使用 pROC 包（本次从 CRAN 安装）复核 AUC --\n")
if (requireNamespace("pROC", quietly = TRUE)) {
  suppressPackageStartupMessages(library(pROC))
  roc_obj <- roc(yobs ~ fitted(fit_cf))
  cat("pROC 的 auc（width + 颜色因子）= ", sprintf("%.4f", as.numeric(auc(roc_obj))),
      "\n", sep = "")
} else {
  cat("pROC 未安装。\n")
}

cat("\n-- 多重相关系数 R（响应与拟合概率的相关系数）--\n")
for (nm in c("width only", "width+color factor", "width+dark indicator",
             "width+color quantitative")) {
  fit <- switch(nm,
    "width only" = fit_w,
    "width+color factor" = fit_cf,
    "width+dark indicator" = fit_cb,
    "width+color quantitative" = fit_wq)
  cat(sprintf("%-28s R = %.5f\n", nm, cor(yobs, fitted(fit))))
}

cat("\n== 8. 习题复算 ==\n")

cat("\n-- 4.1 癌症缓解：LI 与 y --\n")
LI <- c(8, 8, 10, 10, 12, 12, 12, 14, 14, 14, 16, 16, 16, 18, 20, 20, 20,
        22, 22, 24, 26, 28, 32, 34, 38, 38, 38)
yrem <- c(0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 1, 1, 1, 0,
          1, 0, 0, 1, 1, 0, 1, 1, 1, 0)
rem <- data.frame(LI = LI, y = yrem)
rf <- glm(y ~ LI, family = binomial, data = rem)
print(summary(rf))
cat("预测方程：logit = ", sprintf("%.5f", coef(rf)[1]),
    " + ", sprintf("%.5f", coef(rf)[2]), " LI\n", sep = "")
cat("P(LI=26) = ", sprintf("%.5f", plogis(coef(rf)[1] + coef(rf)[2] * 26)), "\n", sep = "")
cat("odds 乘数 exp(beta) = ", sprintf("%.5f", exp(coef(rf)[2])), "\n", sep = "")
cat("LI=8 处斜率 = ", sprintf("%.5f",
    coef(rf)[2] * plogis(coef(rf)[1] + coef(rf)[2] * 8) *
    (1 - plogis(coef(rf)[1] + coef(rf)[2] * 8))), "\n", sep = "")
q <- quantile(LI, c(.25, .75)); cat("LI 四分位数：", q, "，IQR = ", q[2] - q[1], "\n", sep = "")
prq <- plogis(coef(rf)[1] + coef(rf)[2] * q)
cat("四分位点概率：", paste(sprintf("%.4f", prq), collapse = ", "),
    "，差 = ", sprintf("%.4f", diff(prq)), "\n", sep = "")
cat("LI 全距概率：", paste(sprintf("%.4f", plogis(coef(rf)[1] + coef(rf)[2] * range(LI))),
    collapse = ", "),
    "，差 = ", sprintf("%.4f", diff(plogis(coef(rf)[1] + coef(rf)[2] * range(LI)))), "\n", sep = "")
ame_rem <- mean(coef(rf)[2] * fitted(rf) * (1 - fitted(rf)))
cat("平均边际效应 = ", sprintf("%.5f", ame_rem), "\n", sep = "")

cat("\n-- 4.4 打鼾模型的解释 --\n")
cat("exp(0.397) = ", sprintf("%.4f", exp(0.397)), "\n", sep = "")

cat("\n-- 4.5 航天飞机热损伤 --\n")
shuttle <- data.frame(
  flight = 1:23,
  temp = c(66, 70, 69, 68, 67, 72, 73, 70, 57, 63, 70, 78, 67, 53, 67,
           75, 70, 81, 76, 79, 75, 76, 58),
  td = c(0, 1, 0, 0, 0, 0, 0, 0, 1, 1, 1, 0, 0, 1, 0,
         0, 0, 0, 0, 0, 1, 0, 1)
)
sf <- glm(td ~ temp, family = binomial, data = shuttle)
print(summary(sf))
cat("预测方程：logit = ", sprintf("%.4f", coef(sf)[1]),
    " + ", sprintf("%.4f", coef(sf)[2]), " temp\n", sep = "")
cat("P(31F) = ", sprintf("%.4f", plogis(coef(sf)[1] + coef(sf)[2] * 31)), "\n", sep = "")
cat("P=0.5 的温度 = ", sprintf("%.2f", -coef(sf)[1] / coef(sf)[2]), "\n", sep = "")
cat("该温度处斜率 = ", sprintf("%.5f", 0.25 * coef(sf)[2]), "\n", sep = "")
cat("exp(beta) = ", sprintf("%.4f", exp(coef(sf)[2])), "\n", sep = "")
cat("LR = ", sprintf("%.4f", sf$null.deviance - deviance(sf)),
    "，P = ", sprintf("%.4g", pchisq(sf$null.deviance - deviance(sf), 1,
                                     lower.tail = FALSE)), "\n", sep = "")

cat("\n-- 4.8 体重预测卫星鲎 --\n")
crabs$wt <- crabs$weight / 1000
fit_wt <- glm(y ~ wt, family = binomial, data = crabs)
print(summary(fit_wt))
cat("预测方程：logit = ", sprintf("%.4f", coef(fit_wt)[1]),
    " + ", sprintf("%.4f", coef(fit_wt)[2]), " wt\n", sep = "")
pbar <- plogis(coef(fit_wt)[1] + coef(fit_wt)[2] * mean(crabs$wt))
slope <- coef(fit_wt)[2] * pbar * (1 - pbar)
cat("平均体重处斜率（每 kg）= ", sprintf("%.4f", slope),
    "；每 0.10 kg = ", sprintf("%.4f", slope / 10),
    "；每 0.58 kg = ", sprintf("%.4f", slope * 0.58), "\n", sep = "")
ame_wt <- mean(coef(fit_wt)[2] * fitted(fit_wt) * (1 - fitted(fit_wt)))
cat("每 0.10 kg 的平均边际效应 = ", sprintf("%.5f", ame_wt / 10), "\n", sep = "")

cat("\n-- 4.10 AZT 与 AIDS 症状 --\n")
aids <- data.frame(
  race = factor(c("white", "white", "black", "black"),
                levels = c("black", "white")),
  azt = factor(c("yes", "no", "yes", "no"), levels = c("no", "yes")),
  yes = c(14, 32, 11, 12),
  no = c(93, 81, 52, 43)
)
aids$n <- aids$yes + aids$no
af <- glm(yes / n ~ azt + race, family = binomial, weights = n, data = aids)
print(summary(af))
cat("系数：", sprintf("%.5f", coef(af)), "\n")
cat("空偏差 = ", sprintf("%.4f", af$null.deviance),
    "，残差偏差 = ", sprintf("%.4f", deviance(af)), "\n", sep = "")
cat("LR = ", sprintf("%.4f", af$null.deviance - deviance(af)),
    "，df = 2，P = ",
    sprintf("%.4g", pchisq(af$null.deviance - deviance(af), 2, lower.tail = FALSE)), "\n", sep = "")

cat("\n-- 4.13 死刑判决 --\n")
dp <- data.frame(
  d = c(0, 0, 1, 1),
  v = c(0, 1, 0, 1),
  yes = c(3, 0, 9, 11),
  no = c(22, 3, 21, 121)
)
dp$n <- dp$yes + dp$no
dfit <- glm(yes / n ~ d + v, family = binomial, weights = n, data = dp)
print(summary(dfit))
cat("系数：", paste(sprintf("%.4f", coef(dfit)), collapse = ", "), "；残差偏差 = ",
    sprintf("%.5f", deviance(dfit)), "\n", sep = "")

cat("\n全部完成。\n")
cat("结束时间：", format(Sys.time()), "\n")

cat("\n== 9. 补充习题复算 ==\n")

cat("\n-- 4.2 缓解数据：Wald、LR、profile --\n")
b2 <- coef(rf); se2 <- summary(rf)$coefficients[2, 2]
cat("beta = ", sprintf("%.5f", b2[2]), "，SE = ", sprintf("%.5f", se2),
    "，Wald z = ", sprintf("%.4f", b2[2] / se2), "\n", sep = "")
cat("Wald 95% CI（beta）：", paste(sprintf("%.5f", b2[2] + c(-1, 1) * qnorm(.975) * se2), collapse = ", "), "\n")
cat("Wald 95% CI（OR）：", paste(sprintf("%.4f", exp(b2[2] + c(-1, 1) * qnorm(.975) * se2)), collapse = ", "), "\n")
cat("LR = ", sprintf("%.4f", rf$null.deviance - deviance(rf)),
    "，P = ", sprintf("%.4g", pchisq(rf$null.deviance - deviance(rf), 1, lower.tail = FALSE)), "\n", sep = "")
cat("profile 95% CI（beta）：", paste(sprintf("%.5f", confint(rf)[2, ]), collapse = ", "),
    "；OR：", paste(sprintf("%.4f", exp(confint(rf)[2, ])), collapse = ", "), "\n", sep = "")

cat("\n-- 4.3 缓解数据：分组与未分组 --\n")
remg <- aggregate(y ~ LI, data = rem, FUN = sum)
remg$n <- as.vector(table(rem$LI))
remg$fail <- remg$n - remg$y
print(remg)
rg <- glm(cbind(y, fail) ~ LI, family = binomial, data = remg)
cat("分组系数：", paste(sprintf("%.5f", coef(rg)), collapse = ", "), "\n")
cat("未分组系数：", paste(sprintf("%.5f", coef(rf)), collapse = ", "), "\n")
cat("分组偏差 = ", sprintf("%.5f", deviance(rg)), "，df = ", df.residual(rg),
    "；未分组偏差 = ", sprintf("%.5f", deviance(rf)), "，df = ", df.residual(rf), "\n", sep = "")

cat("\n-- 4.8 体重模型：分类与 ROC --\n")
pwt <- fitted(fit_wt)
tabw <- table(fitted = as.integer(pwt >= mean(yobs)), observed = yobs)
print(tabw)
cat("敏感度 = ", sprintf("%.4f", tabw["1", "1"] / sum(tabw[, "1"])),
    "，特异度 = ", sprintf("%.4f", tabw["0", "0"] / sum(tabw[, "0"])),
    "，总正确率 = ", sprintf("%.4f", sum(diag(tabw)) / sum(tabw)), "\n", sep = "")
cat("体重模型 AUC = ", sprintf("%.4f", auc_fun(pwt, yobs)),
    "，R = ", sprintf("%.4f", cor(yobs, pwt)), "\n", sep = "")

cat("\n-- 4.9 仅颜色 --\n")
fit_colfac <- glm(y ~ color4, family = binomial, data = crabs)
print(summary(fit_colfac))
cat("因子模型偏差 = ", sprintf("%.4f", deviance(fit_colfac)),
    "，df = ", df.residual(fit_colfac), "\n", sep = "")
cat("颜色因子 LR = ", sprintf("%.4f", fit_colfac$null.deviance - deviance(fit_colfac)),
    "，df = 3，P = ", sprintf("%.4g", pchisq(fit_colfac$null.deviance - deviance(fit_colfac), 3, lower.tail = FALSE)), "\n", sep = "")
fit_colq <- glm(y ~ c, family = binomial, data = crabs)
cat("定量颜色：", paste(sprintf("%.4f", coef(fit_colq)), collapse = ", "),
    "；偏差 = ", sprintf("%.4f", deviance(fit_colq)),
    "，LR = ", sprintf("%.4f", fit_colq$null.deviance - deviance(fit_colq)),
    "，P = ", sprintf("%.4g", pchisq(fit_colq$null.deviance - deviance(fit_colq), 1, lower.tail = FALSE)), "\n", sep = "")

cat("\n-- 4.11 死刑数据：各项 LR --\n")
dp_no_v <- glm(yes / n ~ d, family = binomial, weights = n, data = dp)
dp_no_d <- glm(yes / n ~ v, family = binomial, weights = n, data = dp)
cat("受害者种族的 LR = ", sprintf("%.4f", deviance(dp_no_v) - deviance(dfit)),
    "，df = 1，P = ", sprintf("%.4g", pchisq(deviance(dp_no_v) - deviance(dfit), 1, lower.tail = FALSE)), "\n", sep = "")
cat("被告种族的 LR = ", sprintf("%.4f", deviance(dp_no_d) - deviance(dfit)),
    "，df = 1，P = ", sprintf("%.4g", pchisq(deviance(dp_no_d) - deviance(dfit), 1, lower.tail = FALSE)), "\n", sep = "")
cat("四个格子的拟合概率：\n")
dp$fit <- fitted(dfit)
print(dp[, c("d", "v", "yes", "n", "fit")])
cat("OR（d）：", sprintf("%.4f", exp(coef(dfit)[2])),
    "；OR（v）：", sprintf("%.4f", exp(coef(dfit)[3])), "\n", sep = "")

cat("\n-- 4.22 Facebook 例：由两点反推 beta --\n")
b22 <- (qlogis(0.80) - qlogis(0.20)) / (18 - 65)
cat("beta = ", sprintf("%.5f", b22), "\n", sep = "")
within <- remg$y * log(remg$y / remg$n) +
  (remg$n - remg$y) * log((remg$n - remg$y) / remg$n)
within[is.nan(within)] <- 0
cat("偏差差 = ", sprintf("%.5f", deviance(rf) - deviance(rg)),
    "；2*sum(组内比例项) = ", sprintf("%.5f", -2 * sum(within)), "\n", sep = "")
