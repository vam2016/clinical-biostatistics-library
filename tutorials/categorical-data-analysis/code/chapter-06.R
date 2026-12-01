## 第 6 章 多分类 logit 模型
## 所有分析在 R 4.6.0 实跑。VGAM 1.1.14 本次从 CRAN 安装。
## 书网站数据文件多已失效；表 6.1、6.2、6.3、6.4、6.9 按 PDF 转录。
## 表 6.5 用 brglm2::alligators 核对（80 行分组计数，变量名不同）。
## Mental 数据（40 行个体）本机不可得；涉及它的数值只引用原书输出，未冒充复算。

options(width = 100, digits = 7)
suppressMessages(library(VGAM))
suppressMessages(library(MASS))
suppressMessages(library(nnet))

## 0.1 表 6.1：59 条短吻鳄的体长与主要食物
gator_x <- c(1.24,1.30,1.30,1.32,1.32,1.40,1.42,1.42,1.45,1.45,
             1.47,1.47,1.50,1.52,1.55,1.60,1.63,1.65,1.65,1.65,
             1.65,1.68,1.70,1.73,1.78,1.78,1.78,1.80,1.80,1.85,
             1.88,1.93,1.98,2.03,2.03,2.16,2.26,2.31,2.31,2.36,
             2.36,2.39,2.41,2.44,2.46,2.56,2.67,2.72,2.79,2.84,
             3.25,3.28,3.33,3.56,3.58,3.66,3.68,3.71,3.89)
gator_y <- c("I","I","I","F","F","F","I","F","I","O",
             "I","F","I","I","I","I","I","O","I","F",
             "F","F","I","O","I","I","O","I","F","F",
             "I","I","I","F","F","F","F","F","F","F",
             "F","F","F","F","F","O","F","I","F","F",
             "O","O","F","F","F","F","O","F","F")
Gators <- data.frame(x = gator_x,
                     y = factor(gator_y, levels = c("F","I","O")))
cat("表 6.1 行数 =", nrow(Gators), "；食物计数：\n"); print(table(Gators$y))

## 0.2 表 6.2：死后世界信仰
Afterlife <- data.frame(
  race   = factor(c("white","white","black","black"), levels = c("black","white")),
  gender = factor(c("female","male","female","male"), levels = c("female","male")),
  yes = c(371,250,64,25), undecided = c(49,45,9,5), no = c(74,71,15,13))

## 0.3 表 6.3：政治意识形态
Polviews <- data.frame(
  gender = factor(c("female","female","male","male"), levels = c("female","male")),
  party  = factor(c("dem","repub","dem","repub"), levels = c("dem","repub")),
  y1 = c(25,0,20,0), y2 = c(105,5,73,1), y3 = c(86,15,43,14),
  y4 = c(28,83,20,72), y5 = c(4,32,3,32))

## 0.4 表 6.4：幸福感与收入（黑人样本）
Happy <- data.frame(income = 1:3,
                    y1 = c(37,25,6), y2 = c(90,93,18), y3 = c(45,56,13))

## 0.5 表 6.9：扁桃体大小与链球菌
Tonsils <- data.frame(
  carrier = factor(c("yes","no"), levels = c("no","yes")),
  y1 = c(19,497), y2 = c(29,560), y3 = c(24,269))

## 0.6 表 6.5：Alligators2（8 个「湖 × 体长」组合，5 个食物类别）
Alligators2 <- data.frame(
  lake = factor(rep(c("Hancock","Oklawaha","Trafford","George"), each = 2),
                levels = c("Hancock","Oklawaha","Trafford","George")),
  size = factor(rep(c("<=2.3",">2.3"), 4), levels = c("<=2.3",">2.3")),
  Fish = c(23,7,5,13,5,8,16,17),
  Invertebrate = c(4,0,11,8,11,7,19,1),
  Reptile = c(2,1,1,6,2,6,1,0),
  Bird = c(2,3,0,1,1,3,2,1),
  Other = c(8,5,3,0,5,5,3,3))
cat("\n表 6.5 合计 =", sum(Alligators2[, 3:7]), "\n")

## 1. 短吻鳄：基线类别 logit
fit_gator <- vglm(y ~ x, family = multinomial(refLevel = "O"), data = Gators)
cat("\n================ 1. 短吻鳄基线类别 logit ================\n")
print(summary(fit_gator))
cat("残差偏差 =", deviance(fit_gator), " df =", df.residual(fit_gator), "\n")
fit_gator0 <- vglm(y ~ 1, family = multinomial(refLevel = "O"), data = Gators)
cat("空模型偏差 =", deviance(fit_gator0), "；LR =", deviance(fit_gator0) - deviance(fit_gator),
    " df =", df.residual(fit_gator0) - df.residual(fit_gator), "\n")
cat("P =", pchisq(deviance(fit_gator0) - deviance(fit_gator),
                   df.residual(fit_gator0) - df.residual(fit_gator), lower.tail = FALSE), "\n")
# 以 Invertebrate 为基线的系数与轮廓区间
fit_gator_I <- vglm(y ~ x, family = multinomial(refLevel = "I"), data = Gators)
cat("\n以 I 为基线的系数：\n"); print(coef(fit_gator_I))
cat("轮廓区间：\n"); print(confint(fit_gator_I, method = "profile"))
# 预测概率：最大体长
cat("\nx=3.89 的预测概率：\n")
print(predict(fit_gator, newdata = data.frame(x = 3.89), type = "response"))
# 导出图 6.1 数据
grid <- seq(1.2, 3.95, length.out = 120)
pr <- predict(fit_gator, newdata = data.frame(x = grid), type = "response")
write.csv(data.frame(x = grid, Fish = pr[, "F"], Invertebrate = pr[, "I"], Other = pr[, "O"]),
          "/tmp/ch06_gator_fit.csv", row.names = FALSE)

## 2. 死后世界：基线类别 logit
fit_after <- vglm(cbind(yes, undecided, no) ~ gender + race,
                  family = multinomial(refLevel = "no"), data = Afterlife)
cat("\n================ 2. 死后世界信仰 ================\n")
print(summary(fit_after))
cat("残差偏差 =", deviance(fit_after), " df =", df.residual(fit_after), "\n")
fit_after_g <- vglm(cbind(yes, undecided, no) ~ race,
                    family = multinomial(refLevel = "no"), data = Afterlife)
fit_after_r <- vglm(cbind(yes, undecided, no) ~ gender,
                    family = multinomial(refLevel = "no"), data = Afterlife)
cat("删性别：偏差 =", deviance(fit_after_g), " df =", df.residual(fit_after_g),
    "；LR =", deviance(fit_after_g) - deviance(fit_after), " df =",
    df.residual(fit_after_g) - df.residual(fit_after), "\n")
cat("删种族：偏差 =", deviance(fit_after_r), " df =", df.residual(fit_after_r),
    "；LR =", deviance(fit_after_r) - deviance(fit_after), " df =",
    df.residual(fit_after_r) - df.residual(fit_after), "\n")
cat("拟合概率：\n"); print(data.frame(Afterlife[, 1:2], fitted(fit_after)))

## 3. 政治意识形态：累积 logit
fit_pol <- vglm(cbind(y1,y2,y3,y4,y5) ~ party + gender,
                family = cumulative(parallel = TRUE), data = Polviews)
cat("\n================ 3. 政治意识形态累积 logit ================\n")
print(summary(fit_pol))
cat("残差偏差 =", deviance(fit_pol), " df =", df.residual(fit_pol), "\n")
fit_pol_no_party <- vglm(cbind(y1,y2,y3,y4,y5) ~ gender,
                  family = cumulative(parallel = TRUE), data = Polviews)
fit_pol_no_gender <- vglm(cbind(y1,y2,y3,y4,y5) ~ party,
                  family = cumulative(parallel = TRUE), data = Polviews)
cat("删政党：偏差 =", deviance(fit_pol_no_party), " df =", df.residual(fit_pol_no_party),
    "；LR =", deviance(fit_pol_no_party) - deviance(fit_pol), "\n")
cat("删性别：偏差 =", deviance(fit_pol_no_gender), " df =", df.residual(fit_pol_no_gender),
    "；LR =", deviance(fit_pol_no_gender) - deviance(fit_pol), "\n")
cat("拟合概率：\n"); print(data.frame(Polviews[, 1:2], fitted(fit_pol)))
cat("轮廓区间：\n"); print(confint(fit_pol, method = "profile"))
# 非比例优势模型
fit_pol_np <- vglm(cbind(y1,y2,y3,y4,y5) ~ party + gender,
                   family = cumulative(parallel = FALSE), data = Polviews)
cat("非比例优势：偏差 =", deviance(fit_pol_np), " df =", df.residual(fit_pol_np), "\n")
cat("LR 比例优势 =", deviance(fit_pol) - deviance(fit_pol_np), " df =",
    df.residual(fit_pol) - df.residual(fit_pol_np), "\n")

## 4. 幸福感：累积 logit 与基线 logit
fit_happy <- vglm(cbind(y1,y2,y3) ~ income,
                  family = cumulative(parallel = TRUE), data = Happy)
cat("\n================ 4. 幸福感与收入 ================\n")
print(summary(fit_happy))
cat("残差偏差 =", deviance(fit_happy), " df =", df.residual(fit_happy), "\n")
fit_happy0 <- vglm(cbind(y1,y2,y3) ~ 1,
                   family = cumulative(parallel = TRUE), data = Happy)
cat("空模型偏差 =", deviance(fit_happy0), "；LR =", deviance(fit_happy0) - deviance(fit_happy),
    " df =", df.residual(fit_happy0) - df.residual(fit_happy), "\n")
cat("双侧 P =", pchisq(deviance(fit_happy0) - deviance(fit_happy), 1, lower.tail = FALSE),
    "；单侧 P =", pchisq(deviance(fit_happy0) - deviance(fit_happy), 1, lower.tail = FALSE)/2, "\n")
fit_happy_nom <- vglm(cbind(y1,y2,y3) ~ factor(income),
                      family = multinomial(refLevel = "y3"), data = Happy)
cat("名义模型偏差 =", deviance(fit_happy_nom), " df =", df.residual(fit_happy_nom),
    "；LR =", deviance(fit_happy0) - deviance(fit_happy_nom), " df =",
    df.residual(fit_happy0) - df.residual(fit_happy_nom), "\n")

## 5. 扁桃体：序贯 logit
fit_tons <- vglm(cbind(y1,y2,y3) ~ carrier,
                 family = sratio(parallel = TRUE), data = Tonsils)
cat("\n================ 5. 扁桃体序贯 logit ================\n")
print(summary(fit_tons))
cat("残差偏差 =", deviance(fit_tons), " df =", df.residual(fit_tons), "\n")

## 6. 表 6.5：短吻鳄2 的基线类别 logit
fit_gator2 <- vglm(cbind(Fish, Invertebrate, Reptile, Bird, Other) ~ size + lake,
                   family = multinomial(refLevel = "Fish"), data = Alligators2)
cat("\n================ 6. 表 6.5 基线类别 logit ================\n")
print(summary(fit_gator2))
cat("残差偏差 =", deviance(fit_gator2), " df =", df.residual(fit_gator2), "\n")
fit_gator2_s <- vglm(cbind(Fish, Invertebrate, Reptile, Bird, Other) ~ lake,
                     family = multinomial(refLevel = "Fish"), data = Alligators2)
fit_gator2_l <- vglm(cbind(Fish, Invertebrate, Reptile, Bird, Other) ~ size,
                     family = multinomial(refLevel = "Fish"), data = Alligators2)
cat("删 size：LR =", deviance(fit_gator2_s) - deviance(fit_gator2), " df =",
    df.residual(fit_gator2_s) - df.residual(fit_gator2), "\n")
cat("删 lake：LR =", deviance(fit_gator2_l) - deviance(fit_gator2), " df =",
    df.residual(fit_gator2_l) - df.residual(fit_gator2), "\n")

## 7. 图 6.2/6.3 用数据：政治意识形态的累积概率与类别概率
newp <- expand.grid(party = factor(c("dem","repub"), levels = c("dem","repub")),
                    gender = factor("female", levels = c("female","male")))
pr_pol <- predict(fit_pol, newdata = newp, type = "response")
cum <- t(apply(pr_pol, 1, cumsum))
write.csv(data.frame(party = newp$party, y1 = pr_pol[,1], y2 = pr_pol[,2],
                     y3 = pr_pol[,3], y4 = pr_pol[,4], y5 = pr_pol[,5],
                     c1 = cum[,1], c2 = cum[,2], c3 = cum[,3], c4 = cum[,4]),
          "/tmp/ch06_pol_fit.csv", row.names = FALSE)

## 8. 精神受损：原书输出（数据不可得，未复算）
cat("\n================ 8. 精神受损（原书数值，未复算） ================\n")
cat("polr: life = 0.3189 (SE 0.1210), ses = -1.1112 (SE 0.6109)\n")
cat("P(Y=4 | life=4.3, ses=0) = 0.300; ses=1 时 = 0.124\n")
cat("P(Y=1 | life=4.3, ses=0) = 0.162; ses=1 时 = 0.370\n")
cat("life 从 0 到 9：低 SES P(Y=4) 0.099 -> 0.659；高 SES 0.035 -> 0.389\n")
cat("AME: life 对 P(Y=1) -0.057，对 P(Y=4) +0.048；SES 对 P(Y=4) -0.171\n")

## 9. 习题 6.6/6.7：婚姻幸福
Marital <- data.frame(
  income = 1:3,
  y1 = c(6,6,6), y2 = c(43,113,57), y3 = c(75,178,117))
cat("\n================ 9. 婚姻幸福 ================\n")
fit_mar_nom <- vglm(cbind(y1,y2,y3) ~ income,
                    family = multinomial(refLevel = "y3"), data = Marital)
cat("基线类别（非常幸福为基线）：\n"); print(summary(fit_mar_nom))
cat("偏差 =", deviance(fit_mar_nom), " df =", df.residual(fit_mar_nom), "\n")
cat("拟合概率：\n"); print(fitted(fit_mar_nom))
fit_mar_cum <- vglm(cbind(y1,y2,y3) ~ income,
                    family = cumulative(parallel = TRUE), data = Marital)
cat("\n累积 logit（收入得分 1,2,3）：\n"); print(summary(fit_mar_cum))
cat("偏差 =", deviance(fit_mar_cum), " df =", df.residual(fit_mar_cum), "\n")
fit_mar_null <- vglm(cbind(y1,y2,y3) ~ 1,
                     family = cumulative(parallel = TRUE), data = Marital)
cat("空模型偏差 =", deviance(fit_mar_null), "；LR =",
    deviance(fit_mar_null) - deviance(fit_mar_cum), " df = 1；P =",
    pchisq(deviance(fit_mar_null) - deviance(fit_mar_cum), 1, lower.tail = FALSE), "\n")

## 10. 习题 6.8：小细胞肺癌治疗
Lung <- data.frame(
  trt = factor(c("seq","seq","alt","alt"), levels = c("seq","alt")),
  gender = factor(c("male","female","male","female"), levels = c("female","male")),
  y1 = c(28,4,41,12), y2 = c(45,12,44,7),
  y3 = c(29,5,20,3), y4 = c(26,2,20,1))
cat("\n================ 10. 小细胞肺癌 ================\n")
fit_lung <- vglm(cbind(y1,y2,y3,y4) ~ trt + gender,
                 family = cumulative(parallel = TRUE), data = Lung)
print(summary(fit_lung))
cat("偏差 =", deviance(fit_lung), " df =", df.residual(fit_lung), "\n")
fit_lung_int <- vglm(cbind(y1,y2,y3,y4) ~ trt * gender,
                     family = cumulative(parallel = TRUE), data = Lung)
cat("交互模型偏差 =", deviance(fit_lung_int), " df =", df.residual(fit_lung_int),
    "；LR =", deviance(fit_lung) - deviance(fit_lung_int), " df =",
    df.residual(fit_lung) - df.residual(fit_lung_int), " P =",
    pchisq(deviance(fit_lung) - deviance(fit_lung_int),
           df.residual(fit_lung) - df.residual(fit_lung_int), lower.tail = FALSE), "\n")
cat("拟合概率（按治疗与性别）：\n")
print(data.frame(Lung[, 1:2], fitted(fit_lung)))

## 11. 习题 6.14：环境威胁
Environ <- data.frame(
  party = factor(c("Republican","Democrat"), levels = c("Democrat","Republican")),
  agree = c(172,111), neutral = c(57,78), disagree = c(82,283))
fit_env <- vglm(cbind(agree, neutral, disagree) ~ party,
                family = multinomial(refLevel = "disagree"), data = Environ)
cat("\n================ 11. 环境威胁 ================\n")
print(summary(fit_env))
cat("偏差 =", deviance(fit_env), " df =", df.residual(fit_env), "\n")
cat("拟合概率：\n"); print(data.frame(Environ$party, fitted(fit_env)))

## 12. 习题 6.15：死后世界的三种有序模型
fit_after_cum <- vglm(cbind(yes, undecided, no) ~ gender + race,
                      family = cumulative(parallel = TRUE), data = Afterlife)
fit_after_acat <- vglm(cbind(yes, undecided, no) ~ gender + race,
                       family = acat(parallel = TRUE, reverse = TRUE), data = Afterlife)
fit_after_sratio <- vglm(cbind(yes, undecided, no) ~ gender + race,
                         family = sratio(parallel = TRUE), data = Afterlife)
cat("\n================ 12. 死后世界三种模型 ================\n")
cat("累积 logit：偏差 =", deviance(fit_after_cum), " df =", df.residual(fit_after_cum), "\n")
print(coef(fit_after_cum))
cat("相邻类别 logit：偏差 =", deviance(fit_after_acat), " df =", df.residual(fit_after_acat), "\n")
print(coef(fit_after_acat))
cat("序贯 logit：偏差 =", deviance(fit_after_sratio), " df =", df.residual(fit_after_sratio), "\n")
print(coef(fit_after_sratio))

## 13. 习题 6.17：毒性研究的序贯 logit
Tox <- data.frame(conc = c(0,62.5,125,250,500),
                  dead = c(15,17,22,38,144),
                  malformation = c(1,0,7,59,132),
                  normal = c(281,225,283,202,9))
fit_tox <- vglm(cbind(dead, malformation, normal) ~ conc,
                family = sratio(parallel = FALSE), data = Tox)
cat("\n================ 13. 毒性研究 ================\n")
print(summary(fit_tox))
cat("偏差 =", deviance(fit_tox), " df =", df.residual(fit_tox), "\n")

## 14. 习题 6.15：机动车事故严重程度
Acc <- data.frame(
  gender = factor(c("female","female","female","female","male","male","male","male"),
                  levels = c("female","male")),
  location = factor(c("urban","urban","rural","rural","urban","urban","rural","rural"),
                    levels = c("urban","rural")),
  seatbelt = factor(c("no","yes","no","yes","no","yes","no","yes"),
                    levels = c("no","yes")),
  n1 = c(7287,11587,3246,6134,10381,10969,6123,6693),
  n2 = c(175,126,73,94,136,83,141,74),
  n3 = c(720,577,710,564,566,259,710,353),
  n4 = c(91,48,159,82,96,37,188,74),
  n5 = c(10,8,31,17,14,1,45,12))
cat("\n================ 14. 事故严重程度 ================\n")
fit_acc <- vglm(cbind(n1,n2,n3,n4,n5) ~ gender + location + seatbelt,
                family = cumulative(parallel = TRUE), data = Acc)
print(summary(fit_acc))
cat("比例优势偏差 =", deviance(fit_acc), " df =", df.residual(fit_acc), "\n")
fit_acc_np <- vglm(cbind(n1,n2,n3,n4,n5) ~ gender + location + seatbelt,
                   family = cumulative(parallel = FALSE), data = Acc)
cat("非比例优势偏差 =", deviance(fit_acc_np), " df =", df.residual(fit_acc_np),
    "；LR =", deviance(fit_acc) - deviance(fit_acc_np), " df =",
    df.residual(fit_acc) - df.residual(fit_acc_np), "\n")
cat("非比例优势系数：\n"); print(coef(fit_acc_np))
cat("非比例优势 OR：\n"); print(exp(coef(fit_acc_np)[-(1:4)]))
cat("累积概率是否单调：",
    all(apply(t(apply(fitted(fit_acc_np), 1, cumsum)), 1, function(z) all(diff(z) >= 0))), "\n")
fit_acc_m <- vglm(cbind(n1,n2,n3,n4,n5) ~ gender + location + seatbelt,
                  family = multinomial(refLevel = "n5"), data = Acc)
cat("基线类别模型偏差 =", deviance(fit_acc_m), " df =", df.residual(fit_acc_m), "\n")

## 15. 政治意识形态：相邻类别 logit
fit_pol_acat <- vglm(cbind(y1,y2,y3,y4,y5) ~ party + gender,
                     family = acat(parallel = TRUE, reverse = TRUE), data = Polviews)
cat("\n================ 15. 政治意识形态相邻类别 logit ================\n")
print(summary(fit_pol_acat))
cat("偏差 =", deviance(fit_pol_acat), " df =", df.residual(fit_pol_acat), "\n")

## 16. 政治意识形态：交互、probit 与潜在 R2
fit_pol_int <- vglm(cbind(y1,y2,y3,y4,y5) ~ party * gender,
                    family = cumulative(parallel = TRUE), data = Polviews)
cat("\n================ 16. 政治意识形态交互与 probit ================\n")
cat("交互模型偏差 =", deviance(fit_pol_int), " df =", df.residual(fit_pol_int),
    "；LR =", deviance(fit_pol) - deviance(fit_pol_int), " df =",
    df.residual(fit_pol) - df.residual(fit_pol_int), "\n")
idx <- rep(1:4, times = rowSums(Polviews[, 3:7]))
long <- Polviews[idx, 1:2]
long$ideol <- factor(unlist(lapply(1:4, function(i)
  rep(1:5, times = as.numeric(Polviews[i, 3:7])))), levels = 1:5)
fit_pol_probit <- polr(ideol ~ party + gender, data = long, method = "probit", Hess = TRUE)
cat("polr probit 系数：\n"); print(coef(fit_pol_probit))
X <- model.matrix(~ party + gender, data = Polviews)[, -1]
eta <- drop(X %*% coef(fit_pol)[c("partyrepub", "gendermale")])
w <- rowSums(Polviews[, 3:7]); m <- weighted.mean(eta, w)
v <- sum(w * (eta - m)^2) / sum(w)
cat("潜在 R2 =", v / (v + pi^2/3), "；多重相关 =", sqrt(v / (v + pi^2/3)), "\n")

## 17. 完整案例的敏感性分析：强行把短吻鳄食物排成有序
GatorOrd <- data.frame(x = gator_x,
                       y = ordered(gator_y, levels = c("I","O","F")))
fit_gator_ord <- vglm(y ~ x, family = cumulative(parallel = TRUE), data = GatorOrd)
cat("\n================ 17. 短吻鳄的有序敏感性分析 ================\n")
print(summary(fit_gator_ord))
cat("偏差 =", deviance(fit_gator_ord), " df =", df.residual(fit_gator_ord),
    "；OR =", exp(coef(fit_gator_ord)["x"]), "\n")
fit_gator_ord_np <- vglm(y ~ x, family = cumulative(parallel = FALSE), data = GatorOrd)
cat("非比例优势偏差 =", deviance(fit_gator_ord_np), " df =", df.residual(fit_gator_ord_np),
    "；系数 =", paste(round(coef(fit_gator_ord_np), 4), collapse = ", "), "\n")
