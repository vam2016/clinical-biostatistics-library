## 第 11 章 分类与平滑
## 依赖：glmbb（Crabs 数据）、MASS、rpart、gam、glmnet、gplots（可选）
## 本机 R 4.6.0 实跑。表 11.1、11.2、11.3 与图 11.1 按 PDF 印刷页 299–324 转录。
## 注意：原书 Kyphosis.dat（n=40）与 Students.dat 本机不可得。
##       第 3 节用 gam::kyphosis（n=81）做同构演示；第 4 节的 lasso 用教学构造数据。
##       凡不可直接比对原书数值之处，均在输出中注明。

cat("R 版本：", R.version.string, "\n")

## 0. 表 11.1：螃蟹数据的线性判别分析与 logistic 回归
cat("\n================ 0. 表 11.1 LDA 与 logistic ================\n")
library(glmbb)
data(crabs, package = "glmbb")
## glmbb 的 color 是因子，按 Agresti 的 1–4 暗度评分重编码
## 1 = light, 2 = medium, 3 = dark, 4 = darker
crabs$cnum <- as.numeric(factor(as.character(crabs$color),
                               levels = c("light", "medium", "dark", "darker")))
cat("颜色频数（按 1–4 评分）：\n"); print(table(crabs$cnum, crabs$y))
cat("样本量 =", nrow(crabs), "；有卫星 =", sum(crabs$y), "\n")

library(MASS)
fit_lda <- lda(y ~ width + cnum, data = crabs)
cat("\nFisher 线性判别函数（LD1 系数）：\n"); print(fit_lda$scaling)
cat("组均值：\n"); print(fit_lda$means)

## 线性概率模型的 OLS 拟合（与 LDA 的分类边界等价）
lpm <- lm(y ~ width + cnum, data = crabs)
cat("\n线性概率模型 OLS：\n"); print(coef(lpm))
cat("LDA 边界对应的 LPM 拟合值阈值 =",
    (predict(lpm, data.frame(width = fit_lda$means[1,1],
                             cnum = fit_lda$means[1,2])) +
     predict(lpm, data.frame(width = fit_lda$means[2,1],
                             cnum = fit_lda$means[2,2])))/2, "\n")

## 留一交叉验证
fit_cv <- lda(y ~ width + cnum, prior = c(0.5, 0.5), CV = TRUE, data = crabs)
tab_lda <- table(actual = crabs$y, predicted = fit_cv$class)
cat("\nLDA 留一交叉验证分类表：\n"); print(tab_lda)
cat("LDA 正确率 =", sum(diag(tab_lda))/sum(tab_lda), "\n")

## logistic 回归；书中用同一个 0.614 阈值
fit_glm <- glm(y ~ width + cnum, family = binomial, data = crabs)
cat("\nlogistic 回归系数：\n"); print(round(summary(fit_glm)$coef, 4))
phat <- fitted(fit_glm)
for (cut in c(0.5, 0.614)) {
  pred <- as.integer(phat > cut)
  tab <- table(actual = crabs$y, predicted = pred)
  cat("\nlogistic 分类表（阈值", cut, "）：\n"); print(tab)
  cat("正确率 =", sum(diag(tab))/sum(tab), "\n")
}
cat("\n说明：0.614 是使 LDA 边界与线性概率模型预测值对应的阈值，\n")
cat("不是 LDA 预测概率本身的 0.5 阈值；LDA 不输出校准概率。\n")

## 1. 图 11.1 的分类树：按书中四个问题手工分区并核对表 11.1 之外的准确率
cat("\n================ 1. 图 11.1 的分类树 ================\n")
## 书中树叶区域：yhat=1 当
##   (width >= 25.85 且 color < 3.5) 或
##   (width < 25.85 且 color < 2.5 且 width < 25.55)
pred_book <- with(crabs, (width >= 25.85 & cnum < 3.5) |
                         (width < 25.85 & cnum < 2.5 & width < 25.55))
tab_tree <- table(actual = crabs$y, predicted = pred_book)
cat("图 11.1 树（未剪枝、未交叉验证）分类表：\n"); print(tab_tree)
cat("灵敏度 =", tab_tree["1","TRUE"]/sum(tab_tree["1",]),
    "；特异度 =", tab_tree["0","FALSE"]/sum(tab_tree["0",]), "\n")
cat("总体正确率 =", sum(diag(tab_tree))/sum(tab_tree), "\n")

## 书中四个问题的计数
cat("\nQ1 width < 25.85：", sum(crabs$width < 25.85), "是 /",
    sum(crabs$width >= 25.85), "否\n")
s2 <- subset(crabs, width >= 25.85)
cat("Q2（width>=25.85 中）color >= 3.5：", sum(s2$cnum >= 3.5), "是 /",
    sum(s2$cnum < 3.5), "否\n")
s3 <- subset(crabs, width < 25.85)
cat("Q3（width<25.85 中）color 为 3 或 4：", sum(s3$cnum >= 2.5), "是 /",
    sum(s3$cnum < 2.5), "否\n")
s4 <- subset(crabs, width < 25.85 & cnum < 2.5)
cat("Q4（width<25.85 且 color<2.5 中）width >= 25.55：", sum(s4$width >= 25.55),
    "是 /", sum(s4$width < 25.55), "否\n")

## rpart 复现（算法实现与书中可能不同，阈值/叶结点会有差异）
library(rpart)
cat("\nrpart cp = 0.02：\n")
fit02 <- rpart(y ~ width + cnum, data = crabs, method = "class",
               cp = 0.02, minsplit = 2, minbucket = 1)
print(fit02)
cat("\nrpart cp = 0.07（更简单）：\n")
fit07 <- rpart(y ~ width + cnum, data = crabs, method = "class",
               cp = 0.07, minsplit = 2, minbucket = 1)
print(fit07)
cat("\nrpart 的 cp 表（xerror 为交叉验证误差）：\n")
print(fit02$cptable)
cat("注：rpart 在 color<2.5 与 width<25.85 处选择了 25.75 而非书中的 25.55，\n")
cat("故叶结点计数为 5/36，而书中为 8/33；根结点与两层主分裂一致。\n")

## 2. 表 11.3 / 图 11.2：14 个州的总统选举聚类
cat("\n================ 2. 表 11.3 选举聚类 ================\n")
E <- data.frame(
  state = c("Arizona","California","Colorado","Florida","Illinois","Massachusetts",
            "Minnesota","Missouri","NewMexico","NewYork","Ohio","Texas",
            "Virginia","Wyoming"),
  e1  = c(0,0,0,0,0,0,1,0,0,0,0,0,0,0),
  e2  = c(0,0,0,0,0,0,1,0,0,0,0,0,0,0),
  e3  = c(0,0,0,0,0,1,1,0,0,1,0,0,0,0),
  e4  = c(0,1,1,0,1,1,1,1,1,1,1,0,0,0),
  e5  = c(1,1,0,1,1,1,1,1,1,1,1,0,0,0),
  e6  = c(0,1,0,0,1,1,1,0,1,1,0,0,0,0),
  e7  = c(0,1,0,0,1,1,1,0,0,1,0,0,0,0),
  e8  = c(0,1,1,1,1,1,1,0,1,1,1,0,1,0),
  e9  = c(0,1,1,1,1,1,1,0,1,1,1,0,1,0),
  e10 = c(0,1,1,0,1,1,1,0,1,1,0,0,1,0)
)
## 0 = Republican, 1 = Democratic
D <- as.matrix(dist(E[, 2:11], method = "manhattan"))
dimnames(D) <- list(E$state, E$state)
h <- hclust(as.dist(D), method = "average")
cat("Arizona–California 的相异度 =", D["Arizona","California"], "（书中为 6）\n")
cat("Massachusetts–New York =", D["Massachusetts","NewYork"], "（书中为 0）\n")
cat("Minnesota 与同簇五州的平均相异度 =",
    mean(D["Minnesota", c("NewMexico","California","Illinois",
                          "Massachusetts","NewYork")]), "（书中为 2.8）\n")
cat("\n合并高度（最后 5 次）：\n"); print(tail(h$height, 5))
cat("两簇解：\n"); print(split(E$state, cutree(h, 2)))
cat("\n邻近矩阵（相异度）：\n"); print(D)

## 3. GAM：驼背数据（同构演示，n=81）
cat("\n================ 3. GAM 驼背数据 ================\n")
cat("原书 Kyphosis.dat 为 n=40；本机不可得。\n")
cat("这里用 gam::kyphosis（n=81，Hastie–Tibshirani 同一研究）做方法演示，\n")
cat("数值不能与书中 n=40 的 54.504/49.216/48.231 直接比对。\n")
library(gam)
data(kyphosis, package = "gam")
ky <- data.frame(x = kyphosis$Age,
                 y = as.numeric(kyphosis$Kyphosis == "present"))
cat("n =", nrow(ky), "；事件数 =", sum(ky$y), "\n")
g1 <- gam(y ~ s(x, df = 1), family = binomial, data = ky)
g2 <- gam(y ~ s(x, df = 2), family = binomial, data = ky)
g3 <- gam(y ~ s(x, df = 3), family = binomial, data = ky)
cat("\n线性、二次、三次平滑的方差分析：\n")
print(anova(g1, g2, g3))
cat("\n残差偏差：", deviance(g1), deviance(g2), deviance(g3), "\n")
lg1 <- glm(y ~ x, family = binomial, data = ky)
lg2 <- glm(y ~ x + I(x^2), family = binomial, data = ky)
cat("logistic 二次项的 LR 检验 P =",
    pchisq(deviance(lg1) - deviance(lg2), 1, lower.tail = FALSE), "\n")
cat("（书中 n=40：二次 vs 线性 P=0.0215，三次 vs 二次 P=0.3210；\n")
cat("  二次项加入 logistic 的 P=0.012。）\n")

## 导出图 11.4 用的平滑曲线网格
grid <- seq(min(ky$x), max(ky$x), length.out = 101)
curves <- data.frame(
  x = grid,
  df1 = predict(g1, newdata = data.frame(x = grid), type = "response"),
  df2 = predict(g2, newdata = data.frame(x = grid), type = "response"),
  df3 = predict(g3, newdata = data.frame(x = grid), type = "response")
)
write.csv(curves, "data/kyphosis-gam-81.csv", row.names = FALSE)
cat("已写 data/kyphosis-gam-81.csv（101 行预测网格）\n")

## 4. lasso：教学构造数据（Students.dat 不可得）
cat("\n================ 4. lasso 教学构造演示 ================\n")
cat("原书 Students.dat（n=60, p=14）本机不可得，未复现其 -1.638/-0.725/1.387 等。\n")
cat("以下数据为教学构造，仅演示 lasso 路径与交叉验证。\n")
set.seed(3)
n <- 80; p <- 14
X <- matrix(rnorm(n * p), n, p)
colnames(X) <- paste0("X", 1:p)
beta <- c(-1.3, -0.65, 1.0, rep(0, p - 3))
eta <- -0.2 + drop(X %*% beta)
y <- rbinom(n, 1, plogis(eta))
cat("事件数 =", sum(y), "/", n, "\n")
library(glmnet)
fit_las <- glmnet(X, y, alpha = 1, family = "binomial")
set.seed(14)
cv_las <- cv.glmnet(X, y, alpha = 1, family = "binomial",
                    type.measure = "class")
cat("lambda.min =", cv_las$lambda.min, "；lambda.1se =", cv_las$lambda.1se, "\n")
for (lam in c(cv_las$lambda.min, cv_las$lambda.1se)) {
  b <- as.matrix(coef(fit_las, s = lam))
  cat("\nlambda =", lam, "的非零系数：\n")
  print(b[abs(b[, 1]) > 1e-8, , drop = FALSE])
}
full <- glm(y ~ X, family = binomial)
cat("\n全模型 logistic 的系数（对照）：\n")
print(round(coef(full), 3))
cat("全模型是否收敛：", full$converged,
    "；但出现拟合概率 0/1 的警告，系数被准分离放大。\n")

## 导出 lasso 路径（抽样 50 个 lambda）
lam <- fit_las$lambda
idx <- unique(round(seq(1, length(lam), length.out = 50)))
B <- as.matrix(fit_las$beta)[, idx, drop = FALSE]
path <- data.frame(loglambda = log(lam[idx]), t(round(B, 4)))
write.csv(path, "data/lasso-path-teaching.csv", row.names = FALSE)
cat("已写 data/lasso-path-teaching.csv（50 个 lambda × 14 个系数）\n")

## 5. FDR：Benjamini–Hochberg 例子
cat("\n================ 5. FDR 与 Bonferroni ================\n")
pvals <- c(0.0001, 0.0004, 0.0019, 0.0095, 0.020, 0.028, 0.030, 0.034,
           0.046, 0.32, 0.43, 0.57, 0.65, 0.76, 1.00)
cat("Bonferroni 校正：\n"); print(p.adjust(pvals, method = "bonferroni"))
cat("FDR（BH）校正：\n"); print(p.adjust(pvals, method = "fdr"))
for (al in c(0.05, 0.10)) {
  j <- which(pvals <= (1:length(pvals)) * al / length(pvals))
  cat("alpha =", al, "：j* =", if (length(j)) max(j) else 0,
      "；Bonferroni 拒绝数 =", sum(pvals <= al/length(pvals)), "\n")
}
cat("\n手算：j=4 时 P(4)=0.0095 <= 4*0.05/15 =", 4*0.05/15, "\n")
cat("j=5 时 P(5)=0.020 > 5*0.05/15 =", 5*0.05/15, "\n")

## 6. 主成分分析（可选）：螃蟹四个预测变量
cat("\n================ 6. PCA 演示（螃蟹预测变量） ================\n")
Xp <- crabs[, c("width", "cnum", "weight")]
Xp$spine <- as.numeric(crabs$spine)
pc <- prcomp(Xp, scale. = TRUE)
cat("标准差与方差解释比例：\n")
print(summary(pc))
