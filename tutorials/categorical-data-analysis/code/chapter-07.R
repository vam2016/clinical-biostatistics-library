## 第 7 章 列联表与计数的对数线性模型
## 所有分析在 R 4.6.0 实跑；MASS、car、MCMCpack 均为本机已安装。
## 书网站数据文件多已失效；表 7.1、7.5、7.8、7.10、7.11 按 PDF 转录。
## 表 7.9 的模型标签与原书给出的偏差不一致，见第 3 节注释与讲稿「原书问题记录」。

options(width = 100, digits = 7)
suppressMessages(library(MASS))
suppressMessages(library(car))

## 0.1 表 7.1：高中生的酒精（A）、香烟（C）与大麻（M）使用
Drugs <- data.frame(
  alcohol    = factor(c("yes","yes","yes","yes","no","no","no","no"), levels = c("no","yes")),
  cigarettes = factor(c("yes","yes","no","no","yes","yes","no","no"), levels = c("no","yes")),
  marijuana  = factor(c("yes","no","yes","no","yes","no","yes","no"), levels = c("no","yes")),
  count      = c(911,538,44,456,3,43,2,279))
cat("表 7.1 合计 =", sum(Drugs$count), "\n")

## 0.2 表 7.5：缅因州汽车事故（16 个格）
Accidents <- data.frame(
  gender   = factor(rep(c("female","male"), each = 8), levels = c("female","male")),
  location = factor(rep(rep(c("rural","urban"), each = 4), 2), levels = c("rural","urban")),
  seatbelt = factor(rep(rep(c("no","yes"), each = 2), 4), levels = c("no","yes")),
  injury   = factor(rep(c("no","yes"), 8), levels = c("no","yes")),
  count    = c(3246,973,6134,757,7287,996,11587,759,
               6123,1084,6693,513,10381,812,10969,380))

## 0.3 表 7.8：按性别（G）与种族（R）分列的五维表（32 个格）
Substance2 <- expand.grid(
  M = factor(c("yes","no"), levels = c("no","yes")),
  C = factor(c("yes","no"), levels = c("no","yes")),
  A = factor(c("yes","no"), levels = c("no","yes")),
  R = factor(c("white","other"), levels = c("other","white")),
  G = factor(c("female","male"), levels = c("female","male")))
Substance2$count <- c(
  405,268, 13,218,   1,17, 1,117,   # 白人女性
  453,228, 28,201,   1,17, 1,133,   # 白人男性
  23,23,   2,19,    0,1,  0,12,    # 其他种族女性
  30,19,   1,18,    1,8,  0,17)    # 其他种族男性
cat("表 7.8 合计 =", sum(Substance2$count), "\n")

## 0.4 表 7.10：婚前性行为与青少年避孕（4×4）
Teenagers <- expand.grid(birth = 1:4, sex = 1:4)
Teenagers$count <- c(81,68,60,38, 24,26,29,14, 18,41,74,42, 36,57,161,157)

## 0.5 表 7.11：肺癌死亡数与风险月数（7 个时间区间 × 3 组织型 × 3 分期 = 63 格）
Cancer <- expand.grid(stage = 1:3, histology = 1:3, time = 1:7)
Cancer$count <- c(
  9,12,42, 5,4,28, 1,1,19,
  2,7,26, 2,3,19, 1,1,11,
  9,5,12, 3,5,10, 1,3,7,
  10,10,10, 2,4,5, 1,1,6,
  1,4,5, 2,2,0, 0,0,3,
  3,3,4, 2,1,3, 1,0,3,
  1,4,1, 2,4,2, 0,2,3)
Cancer$risktime <- c(
  157,134,212, 77,71,130, 21,22,101,
  139,110,136, 68,63,72, 17,18,63,
  126,96,90, 63,58,42, 14,14,43,
  102,86,64, 55,42,21, 12,10,32,
  88,66,47, 50,35,14, 10,8,21,
  82,59,39, 45,32,13, 8,8,14,
  76,51,29, 42,28,7, 6,6,10)
cat("表 7.11 死亡合计 =", sum(Cancer$count), "；风险月数合计 =", sum(Cancer$risktime), "\n")

## 1. 幸福感与天堂信仰：独立性模型与饱和模型
HappyHeaven <- data.frame(
  happy  = factor(c("not","not","pretty","pretty","very","very"),
                  levels = c("not","pretty","very")),
  heaven = factor(c("no","yes","no","yes","no","yes"), levels = c("no","yes")),
  count  = c(32,190,113,611,51,326))
cat("\n================ 1. 幸福感与天堂信仰 ================\n")
fit_hh <- glm(count ~ happy + heaven, family = poisson, data = HappyHeaven)
print(summary(fit_hh))
cat("独立性模型偏差 =", deviance(fit_hh), " df =", df.residual(fit_hh), "\n")
cat("天堂优势 = exp(1.74920) =", exp(coef(fit_hh)["heavenyes"]), "\n")
fit_hh_sat <- glm(count ~ happy * heaven, family = poisson, data = HappyHeaven)
cat("饱和模型偏差 =", deviance(fit_hh_sat), " df =", df.residual(fit_hh_sat), "\n")
print(summary(fit_hh_sat)$coefficients)

## 2. 学生物质使用：三个模型、拟合值、残差与区间
cat("\n================ 2. 学生物质使用 ================\n")
fit_ind <- glm(count ~ alcohol + cigarettes + marijuana, family = poisson, data = Drugs)
fit_amcm <- glm(count ~ alcohol*marijuana + cigarettes*marijuana, family = poisson, data = Drugs)
fit_hom <- glm(count ~ alcohol*cigarettes + alcohol*marijuana + cigarettes*marijuana,
               family = poisson, data = Drugs)
fit_sat <- glm(count ~ alcohol*cigarettes*marijuana, family = poisson, data = Drugs)
cat("模型 (A,C,M) 偏差 =", deviance(fit_ind), " df =", df.residual(fit_ind), "\n")
cat("模型 (AM,CM) 偏差 =", deviance(fit_amcm), " df =", df.residual(fit_amcm), "\n")
cat("模型 (AC,AM,CM) 偏差 =", deviance(fit_hom), " df =", df.residual(fit_hom), "\n")
cat("饱和模型偏差 =", deviance(fit_sat), "\n")
cat("\n四个模型的拟合值（按数据行顺序）：\n")
print(round(data.frame(obs = Drugs$count, ind = fitted(fit_ind), amcm = fitted(fit_amcm),
                       hom = fitted(fit_hom), sat = fitted(fit_sat)), 3))
cat("\n同质关联模型系数：\n"); print(summary(fit_hom)$coefficients)
cat("\n标准化残差：\n")
print(round(data.frame(obs = Drugs$count, fit_hom = fitted(fit_hom),
                       res_hom = rstandard(fit_hom, type = "pearson"),
                       fit_amcm = fitted(fit_amcm),
                       res_amcm = rstandard(fit_amcm, type = "pearson")), 3))
cat("\n条件关联的 LR 检验（car::Anova）：\n"); print(Anova(fit_hom))
cat("\n条件优势比的轮廓似然区间：\n"); print(exp(confint(fit_hom)))
## 边际 AC 优势比
tab_ac <- xtabs(count ~ alcohol + cigarettes, data = Drugs)
cat("\nAC 边际表：\n"); print(tab_ac)
cat("AC 边际优势比 =", (tab_ac[2,2]*tab_ac[1,1])/(tab_ac[2,1]*tab_ac[1,2]), "\n")
## AM、CM 的边际优势比
tab_am <- xtabs(count ~ alcohol + marijuana, data = Drugs)
tab_cm <- xtabs(count ~ cigarettes + marijuana, data = Drugs)
cat("AM 边际优势比 =", (tab_am[2,2]*tab_am[1,1])/(tab_am[2,1]*tab_am[1,2]), "\n")
cat("CM 边际优势比 =", (tab_cm[2,2]*tab_cm[1,1])/(tab_cm[2,1]*tab_cm[1,2]), "\n")

## 3. 五维表的后向剔除
cat("\n================ 3. 五维物质使用表的后向剔除 ================\n")
fit5_hom <- glm(count ~ (A + C + M + G + R)^2, family = poisson, data = Substance2)
cat("同质关联模型偏差 =", deviance(fit5_hom), " df =", df.residual(fit5_hom), "\n")
## 按原书数值复原的剔除顺序：CG → CR → GM
t4 <- c("A:C","A:M","C:M","A:G","A:R","C:R","G:M","G:R","M:R")  # 去掉 CG
t5 <- c("A:C","A:M","C:M","A:G","A:R","G:M","G:R","M:R")        # 去掉 CG、CR
t6 <- c("A:C","A:M","C:M","A:G","A:R","G:R","M:R")              # 再去掉 GM
fit4 <- glm(as.formula(paste("count ~", paste(t4, collapse = "+"))), family = poisson, data = Substance2)
fit5 <- glm(as.formula(paste("count ~", paste(t5, collapse = "+"))), family = poisson, data = Substance2)
fit6 <- glm(as.formula(paste("count ~", paste(t6, collapse = "+"))), family = poisson, data = Substance2)
cat("去掉 CG 后偏差 =", deviance(fit4), " df =", df.residual(fit4), "\n")
cat("再去掉 CR 后偏差 =", deviance(fit5), " df =", df.residual(fit5), "\n")
cat("再去掉 GM 后偏差 =", deviance(fit6), " df =", df.residual(fit6), "\n")
cat("注意：原书表 7.9 第 4 行标签为「去掉 CR」、第 6 行标签为「去掉 MR」，\n")
cat("      但与表中 15.78、19.91 两个偏差对应的实际模型分别是去掉 CG 与去掉 GM。\n")
cat("      正文所述的 CR、MR 也随之错位；复算以偏差数值为准。\n")
cat("\n模型 6 的系数：\n"); print(summary(fit6)$coefficients)

## 4. 汽车事故：同质模型、三因子模型、相异指数、logistic 等价
cat("\n================ 4. 汽车事故 ================\n")
fit_acc_h <- glm(count ~ gender*location + gender*seatbelt + location*seatbelt +
                   gender*injury + location*injury + seatbelt*injury,
                 family = poisson, data = Accidents)
fit_acc_3 <- glm(count ~ gender*location*seatbelt + gender*injury + location*injury + seatbelt*injury,
                 family = poisson, data = Accidents)
cat("同质关联偏差 =", deviance(fit_acc_h), " df =", df.residual(fit_acc_h),
    " AIC =", AIC(fit_acc_h), "\n")
cat("(GLS,GI,LI,SI) 偏差 =", deviance(fit_acc_3), " df =", df.residual(fit_acc_3),
    " AIC =", AIC(fit_acc_3), "\n")
cat("三因子项 LR =", deviance(fit_acc_h) - deviance(fit_acc_3), " df =",
    df.residual(fit_acc_h) - df.residual(fit_acc_3), "\n")
print(summary(fit_acc_3)$coefficients)
cat("相异指数 D（同质）= ", sum(abs(Accidents$count - fitted(fit_acc_h)))/(2*sum(Accidents$count)), "\n")
cat("相异指数 D（三因子）= ", sum(abs(Accidents$count - fitted(fit_acc_3)))/(2*sum(Accidents$count)), "\n")
## logistic 等价
wide <- data.frame(
  gender   = factor(rep(c("female","male"), each = 4), levels = c("female","male")),
  location = factor(rep(rep(c("rural","urban"), each = 2), 2), levels = c("rural","urban")),
  seatbelt = factor(rep(c("no","yes"), 4), levels = c("no","yes")),
  yes = c(973,757,996,759,1084,513,812,380),
  no  = c(3246,6134,7287,11587,6123,6693,10381,10969))
fit_logit <- glm(cbind(yes, no) ~ gender + location + seatbelt, family = binomial, data = wide)
cat("\nlogistic 模型偏差 =", deviance(fit_logit), " df =", df.residual(fit_logit), "\n")
print(summary(fit_logit)$coefficients)

## 5. 有序关联：线性—线性模型
cat("\n================ 5. 婚前性行为与避孕意见 ================\n")
fit_teen_ind <- glm(count ~ factor(sex) + factor(birth), family = poisson, data = Teenagers)
fit_teen_ll <- glm(count ~ factor(sex) + factor(birth) + sex:birth, family = poisson, data = Teenagers)
cat("独立性偏差 =", deviance(fit_teen_ind), " df =", df.residual(fit_teen_ind), "\n")
cat("L×L 偏差 =", deviance(fit_teen_ll), " df =", df.residual(fit_teen_ll), "\n")
print(summary(fit_teen_ll)$coefficients["sex:birth", ])
cat("局部优势比 exp(beta) =", exp(coef(fit_teen_ll)["sex:birth"]), "\n")
cat("角格优势比 exp(9 beta) =", exp(9*coef(fit_teen_ll)["sex:birth"]), "\n")
cat("LR 独立性检验 =", deviance(fit_teen_ind) - deviance(fit_teen_ll), " df = 1\n")
Teenagers$u <- c(1,2,4,5)[Teenagers$sex]
Teenagers$v <- c(1,2,4,5)[Teenagers$birth]
fit_teen_ll2 <- glm(count ~ factor(sex) + factor(birth) + u:v, family = poisson, data = Teenagers)
cat("得分 {1,2,4,5} 的 L×L 偏差 =", deviance(fit_teen_ll2), " df =", df.residual(fit_teen_ll2), "\n")
print(summary(fit_teen_ll2)$coefficients["u:v", ])
cat("\nL×L 拟合值（4×4，行=性观念，列=避孕态度）：\n")
print(matrix(round(fitted(fit_teen_ll), 1), 4, 4, byrow = TRUE))

## 6. 肺癌死亡率：率模型与 offset
cat("\n================ 6. 肺癌死亡率 ================\n")
fit_cancer <- glm(count ~ factor(histology) + factor(stage) + factor(time),
                  family = poisson, offset = log(risktime), data = Cancer)
print(summary(fit_cancer)$coefficients)
cat("偏差 =", deviance(fit_cancer), " df =", df.residual(fit_cancer),
    "；空模型偏差 =", fit_cancer$null.deviance, "\n")
print(Anova(fit_cancer))
cat("第三期相对第一期的死亡率比 =", exp(coef(fit_cancer)["factor(stage)3"]), "\n")
print(exp(cbind(est = coef(fit_cancer)["factor(stage)3"],
                confint(fit_cancer)["factor(stage)3", ])))
fit_cancer_int <- glm(count ~ factor(histology) + factor(stage) + factor(time) +
                        factor(stage):factor(time),
                      family = poisson, offset = log(risktime), data = Cancer)
cat("加入 stage×time 的 LR =", deviance(fit_cancer) - deviance(fit_cancer_int),
    " df =", df.residual(fit_cancer) - df.residual(fit_cancer_int), "\n")
fit_cancer_nohist <- glm(count ~ factor(stage) + factor(time),
                         family = poisson, offset = log(risktime), data = Cancer)
cat("去掉组织型的偏差 =", deviance(fit_cancer_nohist), " df =", df.residual(fit_cancer_nohist), "\n")

## 7. 贝叶斯拟合（MCMCpack）
cat("\n================ 7. 贝叶斯拟合 ================\n")
suppressMessages(library(MCMCpack))
set.seed(7)
fit_bayes <- MCMCpoisson(count ~ alcohol + cigarettes + marijuana +
                           alcohol:cigarettes + alcohol:marijuana + cigarettes:marijuana,
                         b0 = 0, B0 = 0.01, mcmc = 500000, burnin = 5000,
                         data = Drugs, verbose = FALSE)
nm <- c("alcoholyes:cigarettesyes", "alcoholyes:marijuanayes", "cigarettesyes:marijuanayes")
print(summary(fit_bayes)$statistics[nm, c("Mean", "SD")])
print(quantile(fit_bayes[, nm[2]], c(.025, .975)))
cat("AM 对数优势比为负的后验概率 =", mean(fit_bayes[, nm[2]] < 0), "\n")
cat("AM 条件优势比的 95% 后验区间 =", exp(quantile(fit_bayes[, nm[2]], c(.025, .975))), "\n")

## 8. 负二项：教学构造的模拟（不是原书数据）
cat("\n================ 8. 负二项模拟（教学构造） ================\n")
set.seed(2024)
n <- 400
x <- runif(n, 0, 2)
mu <- exp(0.5 + 0.7*x)
D <- 1.2
y <- rnbinom(n, size = 1/D, mu = mu)
sim <- data.frame(y = y, x = x)
fit_pois_sim <- glm(y ~ x, family = poisson, data = sim)
fit_nb_sim <- glm.nb(y ~ x, data = sim)
cat("Poisson：beta =", coef(fit_pois_sim)["x"], " SE =",
    summary(fit_pois_sim)$coefficients["x","Std. Error"], "\n")
cat("NB：beta =", coef(fit_nb_sim)["x"], " SE =",
    summary(fit_nb_sim)$coefficients["x","Std. Error"],
    "；theta =", fit_nb_sim$theta, "，D = 1/theta =", 1/fit_nb_sim$theta, "\n")

## 9. 导出图数据
grid <- expand.grid(birth = 1:4, sex = 1:4)
grid$count <- fitted(fit_teen_ll)
write.csv(grid, "/tmp/ch07_teen_fit.csv", row.names = FALSE)
## 肺癌：按分期与时间汇总的观测率与拟合率
agg <- aggregate(cbind(count, risktime) ~ stage + time, data = Cancer, sum)
agg$obs_rate <- agg$count/agg$risktime*100
newd <- expand.grid(stage = 1:3, time = 1:7, histology = 1)
newd$risktime <- 1
agg$fit_rate <- predict(fit_cancer, newdata = newd, type = "response")*100
write.csv(agg, "/tmp/ch07_lung_rates.csv", row.names = FALSE)
cat("\n已导出 /tmp/ch07_teen_fit.csv 与 /tmp/ch07_lung_rates.csv\n")
