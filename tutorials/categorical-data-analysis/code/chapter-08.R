## 第 8 章 配对数据模型
## 所有分析在 R 4.6.0 实跑；MASS、nnet、survival、sandwich、lmtest 本机已有。
## multgee、BradleyTerry2、psych 未安装；相应点估计用 nnet/手写似然复算，
## 稳健标准误只在可用 sandwich 的二元情形复算，其余引用原书输出并明确标注。

options(width = 100, digits = 7)
suppressMessages(library(sandwich))
suppressMessages(library(lmtest))
suppressMessages(library(survival))
suppressMessages(library(nnet))

## 0.1 表 8.1：环境态度（1144 人，两个二元问题）
Env1 <- matrix(c(227,132,107,678), 2, 2, byrow = TRUE,
               dimnames = list("提高税收" = c("是","否"), "降低生活水平" = c("是","否")))
cat("表 8.1 合计 =", sum(Env1), "\n"); print(Env1)

## 0.2 表 8.3：出生体重病例对照配对
Birth <- matrix(c(159,22,8,14), 2, 2, byrow = TRUE,
                dimnames = list("病例" = c("不吸烟","吸烟"), "对照" = c("不吸烟","吸烟")))
print(Birth)

## 0.3 表 8.5：咖啡品牌两次购买（5×5）
Coffee <- matrix(c(93,17,44,7,10,
                   9,46,11,0,9,
                   17,11,155,9,12,
                   6,4,9,15,2,
                   10,4,12,2,27), 5, 5, byrow = TRUE,
                 dimnames = list(c("High Point","Taster's","Sanka","Nescafe","Brim"),
                                 c("High Point","Taster's","Sanka","Nescafe","Brim")))
cat("\n表 8.5 合计 =", sum(Coffee), "\n"); print(Coffee)
cat("首次购买边际比例：\n"); print(round(rowSums(Coffee)/sum(Coffee), 2))
cat("再次购买边际比例：\n"); print(round(colSums(Coffee)/sum(Coffee), 2))

## 0.4 表 8.6：回收与少开车（4×4，有序）
Recycle <- matrix(c(12,43,163,233,
                    4,21,99,185,
                    4,8,77,230,
                    0,1,18,132), 4, 4, byrow = TRUE,
                  dimnames = list("回收" = c("总是","经常","有时","从不"),
                                  "少开车" = c("总是","经常","有时","从不")))
cat("\n表 8.6 合计 =", sum(Recycle), "\n"); print(Recycle)

## 0.5 表 8.7：两位病理学家的诊断（4×4）
Path <- matrix(c(22,2,2,0,
                 5,7,14,0,
                 0,2,36,0,
                 0,1,17,10), 4, 4, byrow = TRUE)
cat("\n表 8.7 合计 =", sum(Path), "\n"); print(Path)

## 0.6 表 8.8：男子网球比赛（胜者行 × 负者列）
Tennis <- matrix(c(NA,9,14,9,4,
                   6,NA,5,5,7,
                   3,0,NA,2,2,
                   2,1,4,NA,4,
                   3,2,2,3,NA), 5, 5, byrow = TRUE,
                 dimnames = list(c("Djokovic","Federer","Murray","Nadal","Wawrinka"),
                                 c("Djokovic","Federer","Murray","Nadal","Wawrinka")))
print(Tennis)

## 1. 表 8.1：McNemar 检验与比例差
cat("\n================ 1. 环境态度的配对比例 ================\n")
cat("问题1 是比例 =", (227+132)/1144, "；问题2 是比例 =", (227+107)/1144,
    "；差 =", (227+132)/1144 - (227+107)/1144, "\n")
print(mcnemar.test(Env1, correct = FALSE))
cat("z =", (132-107)/sqrt(132+107), "，双侧 P =",
    2*pnorm(-abs((132-107)/sqrt(132+107))), "\n")
cat("差值标准误 =", sqrt((132+107) - (132-107)^2/1144)/1144, "\n")
cat("Wald 95% 区间 =", 0.02185315 + c(-1,1)*1.96*0.0134982, "\n")
cat("样本优势比 =", 227*678/(132*107), "\n")
## 精确二项检验（n12=132, n*=239）
cat("精确二项（双侧，含更极端）P =", binom.test(132, 239, 0.5)$p.value, "\n")

## 2. 边际模型与个体特定模型
cat("\n================ 2. 边际模型与个体特定模型 ================\n")
long <- data.frame(person = rep(1:1144, each = 2), question = rep(c(1,0), 1144))
long$y <- c(rep(c(1,1),227), rep(c(1,0),132), rep(c(0,1),107), rep(c(0,0),678))
fit_logit <- glm(y ~ question, family = binomial, data = long)
cat("朴素 logistic（把两行当独立）：\n"); print(summary(fit_logit)$coefficients)
V <- vcovCL(fit_logit, cluster = ~ person, type = "HC0")
cat("聚类稳健：\n"); print(coeftest(fit_logit, vcov = V))
fit_id <- glm(y ~ question, family = gaussian(link = "identity"), data = long)
cat("恒等链接（比例差）：\n"); print(coeftest(fit_id, vcov = vcovCL(fit_id, cluster = ~ person, type = "HC0")))
cat("边际 log OR =", log((359/785)/(334/810)), "\n")
## 条件 logistic（个体特定）
fit_cl <- clogit(y ~ question + strata(person), data = long)
cat("条件 logistic：\n"); print(summary(fit_cl)$coefficients)
cat("条件 OR = n12/n21 =", 132/107, "\n")

## 3. 表 8.3：配对病例对照
cat("\n================ 3. 出生体重病例对照 ================\n")
print(mcnemar.test(Birth, correct = FALSE))
cat("条件 OR = 22/8 =", 22/8, "\n")
cat("精确二项 P =", binom.test(22, 30, 0.5)$p.value, "\n")

## 4. 表 8.5：咖啡品牌的边际齐性
cat("\n================ 4. 咖啡品牌 ================\n")
## 逐品牌折叠成 2×2，用 McNemar 检验
for (b in 1:5) {
  tab <- matrix(c(Coffee[b,b], rowSums(Coffee)[b]-Coffee[b,b],
                  colSums(Coffee)[b]-Coffee[b,b],
                  sum(Coffee)-rowSums(Coffee)[b]-colSums(Coffee)[b]+Coffee[b,b]), 2, 2, byrow = TRUE)
  z <- (tab[1,2]-tab[2,1])/sqrt(tab[1,2]+tab[2,1])
  cat(rownames(Coffee)[b], ": 2x2 计数 =", paste(tab, collapse = ","),
      "；z =", round(z,3), "；P =", round(2*pnorm(-abs(z)),4), "\n")
}
## 对称模型与准对称模型（成对二项）
idx <- which(upper.tri(Coffee), arr.ind = TRUE)
d <- data.frame(i = idx[,1], j = idx[,2], nij = Coffee[idx], nji = t(Coffee)[idx])
sym <- glm(cbind(nij,nji) ~ -1, family = binomial, data = d)
cat("对称模型偏差 =", deviance(sym), " df =", df.residual(sym), "\n")
d$H <- as.numeric(d$i==1)-as.numeric(d$j==1)
d$T <- as.numeric(d$i==2)-as.numeric(d$j==2)
d$S <- as.numeric(d$i==3)-as.numeric(d$j==3)
d$N <- as.numeric(d$i==4)-as.numeric(d$j==4)
d$B <- as.numeric(d$i==5)-as.numeric(d$j==5)
qs <- glm(cbind(nij,nji) ~ -1 + H + T + S + N + B, family = binomial, data = d)
cat("准对称模型偏差 =", deviance(qs), " df =", df.residual(qs), "\n")
print(summary(qs)$coefficients)
cat("对称模型 r13 =", (44-17)/sqrt(44+17), "\n")

## 5. 表 8.6：有序配对
cat("\n================ 5. 回收与少开车（有序） ================\n")
idx2 <- which(upper.tri(Recycle), arr.ind = TRUE)
d2 <- data.frame(i = idx2[,1], j = idx2[,2], nij = Recycle[idx2], nji = t(Recycle)[idx2])
d2$x <- d2$j - d2$i
print(d2)
sym2 <- glm(cbind(nij,nji) ~ -1, family = binomial, data = d2)
cat("对称模型偏差 =", deviance(sym2), " df =", df.residual(sym2), "\n")
oqs <- glm(cbind(nij,nji) ~ -1 + x, family = binomial, data = d2)
cat("有序准对称偏差 =", deviance(oqs), " df =", df.residual(oqs),
    "；beta =", coef(oqs), "\n")
## 名义准对称（作为有序模型的对照）
for (k in 1:3) d2[[paste0("M", k)]] <- as.numeric(d2$i == k) - as.numeric(d2$j == k)
qs2 <- glm(cbind(nij,nji) ~ -1 + M1 + M2 + M3, family = binomial, data = d2)
cat("（名义）准对称偏差 =", deviance(qs2), " df =", df.residual(qs2), "\n")
cat("边际均值：回收 =", sum(rowSums(Recycle)*(1:4))/sum(Recycle),
    "；少开车 =", sum(colSums(Recycle)*(1:4))/sum(Recycle), "\n")
## 累积 logit 边际模型的点估计（把配对当独立；标准误不可用）
yy <- c(); qq <- c()
for (i in 1:4) for (j in 1:4) if (Recycle[i,j] > 0) {
  yy <- c(yy, rep(i, Recycle[i,j]), rep(j, Recycle[i,j]))
  qq <- c(qq, rep(1, Recycle[i,j]), rep(0, Recycle[i,j]))
}
D2 <- data.frame(y = yy, question = qq)
suppressMessages(library(VGAM))
fit_cum <- vglm(ordered(y) ~ question, family = cumulative(parallel = TRUE), data = D2)
cat("累积 logit 点估计：\n"); print(coef(fit_cum))
cat("累积优势比 =", exp(coef(fit_cum)["question"]), "\n")

## 6. 表 8.7：评定者一致性
cat("\n================ 6. 病理学家诊断一致性 ================\n")
rows <- expand.grid(Y = 1:4, X = 1:4)
rows$count <- as.vector(t(Path))
ind <- glm(count ~ factor(X) + factor(Y), family = poisson, data = rows)
cat("独立性模型偏差 =", deviance(ind), " df =", df.residual(ind), "\n")
print(round(matrix(rstandard(ind, type = "pearson"), 4, 4, byrow = TRUE), 2))
rows$diag <- ifelse(rows$X == rows$Y, rows$X, 0)
qi <- glm(count ~ factor(X) + factor(Y) + factor(diag), family = poisson, data = rows)
cat("准独立模型偏差 =", deviance(qi), " df =", df.residual(qi), "\n")
print(summary(qi)$coefficients)
## 准对称
idx3 <- which(upper.tri(Path), arr.ind = TRUE)
d3 <- data.frame(i = idx3[,1], j = idx3[,2], nij = Path[idx3], nji = t(Path)[idx3])
d3 <- d3[!(d3$nij == 0 & d3$nji == 0), ]
d3$X1 <- as.numeric(d3$i==1)-as.numeric(d3$j==1)
d3$X2 <- as.numeric(d3$i==2)-as.numeric(d3$j==2)
d3$X3 <- as.numeric(d3$i==3)-as.numeric(d3$j==3)
sym3 <- glm(cbind(nij,nji) ~ -1, family = binomial, data = d3)
qs3 <- glm(cbind(nij,nji) ~ -1 + X1 + X2 + X3, family = binomial, data = d3)
cat("对称偏差 =", deviance(sym3), " df =", df.residual(sym3),
    "；准对称偏差 =", deviance(qs3), " df =", df.residual(qs3), "\n")
## kappa
n <- sum(Path); po <- sum(diag(Path))/n
pe <- sum(rowSums(Path)*colSums(Path))/n^2
cat("观察一致 =", po, "；独立性期望一致 =", pe, "；kappa =", (po-pe)/(1-pe), "\n")
w <- outer(1:4,1:4,function(a,b)(a-b)^2)
obs <- sum(w*Path)/n; expw <- sum(w*outer(rowSums(Path),colSums(Path))/n^2)
cat("二次加权 kappa =", 1-obs/expw, "\n")

## 7. 表 8.8：Bradley–Terry
cat("\n================ 7. 男子网球 Bradley–Terry ================\n")
idx4 <- which(upper.tri(Tennis), arr.ind = TRUE)
d4 <- data.frame(i = idx4[,1], j = idx4[,2])
d4$nij <- Tennis[cbind(d4$i,d4$j)]
d4$nji <- Tennis[cbind(d4$j,d4$i)]
print(d4)
d4$Djokovic <- as.numeric(d4$i==1)-as.numeric(d4$j==1)
d4$Federer  <- as.numeric(d4$i==2)-as.numeric(d4$j==2)
d4$Murray   <- as.numeric(d4$i==3)-as.numeric(d4$j==3)
d4$Nadal    <- as.numeric(d4$i==4)-as.numeric(d4$j==4)
bt <- glm(cbind(nij,nji) ~ -1 + Djokovic + Federer + Murray + Nadal,
          family = binomial, data = d4)
cat("BT 偏差 =", deviance(bt), " df =", df.residual(bt), "\n")
print(summary(bt)$coefficients)
cat("Federer 胜 Murray 的估计概率 =",
    exp(1.1358+0.5685)/(1+exp(1.1358+0.5685)), "\n")
cat("Federer 胜 Djokovic 的估计概率 =",
    exp(1.1358-1.1761)/(1+exp(1.1358-1.1761)), "\n")

## 8. 导出图数据
write.csv(Coffee, "/tmp/ch08_coffee.csv")
cat("\n已导出 /tmp/ch08_coffee.csv\n")
