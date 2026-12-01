# ============================================================
# 第 5 章  logistic 回归模型的建立与应用
# Agresti, An Introduction to Categorical Data Analysis, 3e
# 本脚本在本机 R 4.6.0 实跑；所有输出均来自本次运行。
# 数据：glmbb::crabs（原书 Crabs 数据，173 行）、brglm2::endometrial
#       （原书 Endometrial 数据，79 行）；其余小表按原书表 5.1–5.9 录入。
# ============================================================

options(width = 100, digits = 7)
suppressWarnings(library(detectseparation))
set.seed(20261120)

cat("\n================ 0. 数据准备 ================\n")

## 0.1 鲎数据：把因子水平排成原书顺序
data(crabs, package = "glmbb")
crabs$color4 <- factor(crabs$color,
  levels = c("light", "medium", "dark", "darker"),
  labels = c("1_medium_light", "2_medium", "3_medium_dark", "4_dark"))
crabs$weight_kg <- crabs$weight / 1000
crabs$spine3 <- factor(crabs$spine,
  levels = c("good", "middle", "bad"),
  labels = c("1_good", "2_middle", "3_bad"))
cat("Crabs: n =", nrow(crabs), "；颜色四类：\n"); print(table(crabs$color4))
cat("棘刺三类：\n"); print(table(crabs$spine3))

## 0.2 大麻数据（原书表 4.2）
mari <- data.frame(
  race = factor(c("white","white","other","other"), levels = c("other","white")),
  gender = factor(c("female","male","female","male"), levels = c("female","male")),
  yes = c(420, 483, 25, 32),
  no  = c(620, 579, 55, 62))
mari$n <- mari$yes + mari$no

## 0.3 佛罗里达大学研究生录取（原书表 5.2，23 个系）
adm <- data.frame(
  dept = c("anth","astr","chem","clas","comm","comp","engl","geog","geol","germ",
           "hist","lati","ling","math","phil","phys","poli","psyc","reli","roma",
           "soci","stat","zool"),
  fyes = c(32,6,12,3,52,8,35,9,6,17,9,26,21,25,3,10,25,2,3,29,16,23,4),
  fno  = c(81,0,43,1,149,7,100,1,3,0,9,7,10,18,0,11,34,123,3,13,33,9,62),
  myes = c(21,3,34,4,5,6,30,11,15,4,21,25,7,31,9,25,39,4,0,6,7,36,10),
  mno  = c(41,8,110,0,10,12,112,11,6,1,19,16,8,37,6,53,49,41,2,3,17,14,54))
adm$fyes <- as.integer(adm$fyes); adm$fno <- as.integer(adm$fno)
adm$myes <- as.integer(adm$myes); adm$mno <- as.integer(adm$mno)
adm$dept <- factor(adm$dept, levels = adm$dept)

## 0.4 心脏病与血压（原书表 5.3）
heartbp <- data.frame(
  bp = c(111.5,121.5,131.5,141.5,151.5,161.5,176.5,191.5),
  n  = c(156,252,284,271,139,85,99,43),
  y  = c(3,17,12,16,12,8,16,8))
heartbp$prop <- heartbp$y / heartbp$n

## 0.5 子宫内膜癌（brglm2 与原书数据一致，n = 79）
data(endometrial, package = "brglm2")
endo <- endometrial
endo$NV2 <- endo$NV - 0.5
endo$PI2 <- as.numeric(scale(endo$PI))
endo$EH2 <- as.numeric(scale(endo$EH))
cat("Endometrial: n =", nrow(endo), "\n"); print(table(endo$NV, endo$HG))

## 0.6 进化论信仰（原书 3.4.2 的分组数据）
evo <- data.frame(ideology = 1:7,
  true = c(11,46,70,241,78,89,36),
  false = c(37,104,72,214,36,24,6))
evo$n <- evo$true + evo$false

## 0.7 打鼾与心脏病（原书表 3.1）
snore <- data.frame(x = c(0,2,4,5),
  yes = c(24,35,21,30), no = c(1355,603,192,224))
snore$n <- snore$yes + snore$no

## 0.8 完全分离玩具数据（原书图 5.2）
toy <- data.frame(x = c(10,20,30,40,60,70,80,90),
                  y = c(0,0,0,0,1,1,1,1))

## 0.9 伯克利录取（习题 5.9 表 5.7）
berk <- data.frame(
  dept = factor(1:6),
  myes = c(512,353,120,138,53,22), mno = c(313,207,205,279,138,351),
  fyes = c(89,17,202,131,94,24),  fno = c(19,8,391,244,299,317))

## 0.10 死刑判决（表 2.9）
dp <- data.frame(
  def = factor(c("white","black","white","black"), levels = c("white","black")),
  vic = factor(c("white","white","black","black"), levels = c("white","black")),
  yes = c(53,11,0,4), no = c(414,37,16,139))

## 0.11 骨肉瘤（习题 5.14 表 5.8）
osteo <- data.frame(
  lymph = factor(c("High","High","High","High","Low","Low","Low","Low"),
                 levels = c("Low","High")),
  sex = factor(c("Female","Female","Male","Male","Female","Female","Male","Male"),
               levels = c("Female","Male")),
  path = factor(c("No","Yes","No","Yes","No","Yes","No","Yes"),
                levels = c("No","Yes")),
  yes = c(3,2,4,1,5,3,5,6), no = c(0,0,0,0,0,2,4,11))

## 0.12 五个中心临床试验（习题 5.15 表 5.9）
trial <- data.frame(
  center = factor(rep(1:5, each = 2)),
  trt = factor(rep(c("active","placebo"), 5), levels = c("placebo","active")),
  yes = c(0,0, 1,0, 0,0, 6,2, 5,2),
  no  = c(5,9, 12,10, 7,5, 3,6, 9,12))

cat("\n================ 1. 全主效应模型与多重共线性 ================\n")
fit_full <- glm(y ~ weight_kg + width + color4 + spine3, family = binomial, data = crabs)
print(summary(fit_full))
cat("\n变量间的相关（weight, width）：", round(cor(crabs$weight, crabs$width), 4), "\n")
cat("\n各自单独的模型：\n")
fit_w <- glm(y ~ width, family = binomial, data = crabs)
fit_wt <- glm(y ~ weight_kg, family = binomial, data = crabs)
cat("width only : beta =", coef(fit_w)["width"], " SE =",
    summary(fit_w)$coefficients["width","Std. Error"], "\n")
cat("weight only: beta =", coef(fit_wt)["weight_kg"], " SE =",
    summary(fit_wt)$coefficients["weight_kg","Std. Error"], "\n")
cat("两者同时 : width beta =", coef(fit_full)["width"], " SE =",
    summary(fit_full)$coefficients["width","Std. Error"], "\n")
cat("两者同时 : weight_kg beta =", coef(fit_full)["weight_kg"], " SE =",
    summary(fit_full)$coefficients["weight_kg","Std. Error"], "\n")
cat("\n全模型似然比检验（car::Anova）：\n")
print(car::Anova(fit_full))
cat("\n联合检验：空偏差 - 残差偏差 =", deviance(update(fit_full, . ~ 1)) - deviance(fit_full),
    " df =", df.residual(update(fit_full, . ~ 1)) - df.residual(fit_full), "\n")

cat("\n================ 2. 表 5.1 的七个模型 ================\n")
m1 <- glm(y ~ 1, family = binomial, data = crabs)
m2 <- glm(y ~ color4, family = binomial, data = crabs)
m3 <- glm(y ~ spine3, family = binomial, data = crabs)
m4 <- glm(y ~ width, family = binomial, data = crabs)
m5 <- glm(y ~ color4 + width, family = binomial, data = crabs)
m6 <- glm(y ~ color4 + width + spine3, family = binomial, data = crabs)
m7 <- glm(y ~ color4 * width, family = binomial, data = crabs)
mods <- list(m1,m2,m3,m4,m5,m6,m7)
desc <- c("None","C","S","W","C+W","C+W+S","C+W+C*W")
tab51 <- data.frame(model = desc,
  deviance = sapply(mods, deviance),
  df = sapply(mods, df.residual),
  AIC = sapply(mods, AIC))
print(tab51, digits = 4)
cat("\n两两比较（后一模型 - 前一模型）：\n")
cat("(2)-(1):", deviance(m1)-deviance(m2), " df", df.residual(m1)-df.residual(m2), "\n")
cat("(3)-(1):", deviance(m1)-deviance(m3), " df", df.residual(m1)-df.residual(m3), "\n")
cat("(4)-(1):", deviance(m1)-deviance(m4), " df", df.residual(m1)-df.residual(m4), "\n")
cat("(5)-(2):", deviance(m5)-deviance(m2), " df", df.residual(m5)-df.residual(m2), "\n")
cat("(5)-(4):", deviance(m5)-deviance(m4), " df", df.residual(m5)-df.residual(m4), "\n")
cat("(6)-(5):", deviance(m6)-deviance(m5), " df", df.residual(m6)-df.residual(m5), "\n")
cat("(7)-(5):", deviance(m7)-deviance(m5), " df", df.residual(m7)-df.residual(m5),
    " P =", pchisq(deviance(m5)-deviance(m7), df.residual(m5)-df.residual(m7), lower.tail = FALSE), "\n")
cat("\n逐步 AIC（MASS::stepAIC）：\n")
fit_all <- glm(y ~ weight_kg + width + color4 + spine3, family = binomial, data = crabs)
print(MASS::stepAIC(fit_all, trace = TRUE))

cat("\n================ 3. 大麻数据的拟合优度与残差 ================\n")
fit_mari <- glm(yes/n ~ gender + race, weights = n, family = binomial, data = mari)
print(summary(fit_mari))
cat("残差偏差 =", deviance(fit_mari), " df =", df.residual(fit_mari),
    " P =", pchisq(deviance(fit_mari), df.residual(fit_mari), lower.tail = FALSE), "\n")
cat("拟合概率：\n"); print(fitted(fit_mari))
cat("拟合成功数 / 失败数：\n")
print(data.frame(mari[,c("race","gender","yes","no")],
                 fit.yes = mari$n*fitted(fit_mari),
                 fit.no  = mari$n*(1-fitted(fit_mari))))
cat("\n四种残差对照：\n")
print(cbind(std.pearson = rstandard(fit_mari, type = "pearson"),
            pearson = residuals(fit_mari, type = "pearson"),
            deviance = residuals(fit_mari, type = "deviance"),
            std.deviance = rstandard(fit_mari, type = "deviance")))
cat("Pearson X2 =", sum(residuals(fit_mari, type = "pearson")^2), "\n")
cat("标准化 Pearson 残差平方 =", sum(rstandard(fit_mari, type = "pearson")^2), "\n")

cat("\n================ 4. 佛罗里达大学录取 ================\n")
# 把每个系展开成 2x2 的分组数据，拟合“仅学系”模型
long_adm <- rbind(
  data.frame(dept = adm$dept, gender = "female", yes = adm$fyes, no = adm$fno),
  data.frame(dept = adm$dept, gender = "male",   yes = adm$myes, no = adm$mno))
long_adm$n <- long_adm$yes + long_adm$no
long_adm$gender <- factor(long_adm$gender, levels = c("female","male"))
fit_dept <- glm(cbind(yes, no) ~ dept, family = binomial, data = long_adm)
cat("仅学系模型：残差偏差 =", deviance(fit_dept), " df =", df.residual(fit_dept),
    " P =", pchisq(deviance(fit_dept), df.residual(fit_dept), lower.tail = FALSE), "\n")
cat("女性 yes 格的标准化残差：\n")
sr <- rstandard(fit_dept, type = "pearson")
fem <- long_adm$gender == "female"
print(data.frame(dept = long_adm$dept[fem], stdres = sr[fem]), row.names = FALSE)
cat("\n去掉 anth? 不，原书去掉 astr, geog, psyc 三个系：\n")
keep <- !(long_adm$dept %in% c("astr","geog","psyc"))
fit_dept2 <- glm(cbind(yes, no) ~ dept, family = binomial,
                 data = long_adm, subset = keep)
cat("残差偏差 =", deviance(fit_dept2), " df =", df.residual(fit_dept2), "\n")
fit_dept_g <- glm(cbind(yes, no) ~ dept + gender, family = binomial, data = long_adm)
cat("\n加入性别：残差偏差 =", deviance(fit_dept_g), " df =", df.residual(fit_dept_g),
    "；性别系数 =", coef(fit_dept_g)["gendermale"],
    "；条件优势比 =", exp(coef(fit_dept_g)["gendermale"]), "\n")
# 边际表
marg <- aggregate(cbind(yes,no) ~ gender, data = long_adm, sum)
marg$or <- (marg$yes[1]/marg$no[1])/(marg$yes[2]/marg$no[2])
print(marg)
cat("边际优势比（女 vs 男）=", marg$or[1], "\n")

cat("\n================ 5. 心脏病与血压的诊断 ================\n")
fit_hb <- glm(cbind(y, n-y) ~ bp, family = binomial, data = heartbp)
print(summary(fit_hb))
cat("残差偏差 =", deviance(fit_hb), " df =", df.residual(fit_hb), "\n")
inf <- influence.measures(fit_hb)
d0 <- deviance(fit_hb)
ddec <- sapply(1:nrow(heartbp), function(i) {
  fi <- glm(cbind(y, n-y) ~ bp, family = binomial, data = heartbp[-i,])
  d0 - deviance(fi)
})
cat("标准化残差、Dfbeta、偏差减少：\n")
print(data.frame(bp = heartbp$bp, n = heartbp$n, y = heartbp$y,
                 fitted = fitted(fit_hb)*heartbp$n,
                 stdres = rstandard(fit_hb, type = "pearson"),
                 dfbeta = inf$infmat[,"dfb.bp"],
                 ddev = ddec))
cat("删除第 2 个观测后的系数变化：\n")
fit_hb2 <- glm(cbind(y, n-y) ~ bp, family = binomial, data = heartbp[-2,])
print(coef(fit_hb2) - coef(fit_hb))

cat("\n================ 6. 完全分离玩具数据 ================\n")
fit_toy <- suppressWarnings(glm(y ~ x, family = binomial, data = toy))
print(summary(fit_toy))
cat("空偏差 =", fit_toy$null.deviance, " 残差偏差 =", deviance(fit_toy),
    " LR =", fit_toy$null.deviance - deviance(fit_toy), "\n")
cat("LR 检验 P =", pchisq(fit_toy$null.deviance - deviance(fit_toy), 1, lower.tail = FALSE), "\n")
cat("轮廓似然 CI（profileModel）：\n")
print(profileModel::confintModel(fit_toy, objective = "ordinaryDeviance",
      method = "zoom", endpoint.tolerance = 1e-08))
cat("brglm2 分离检测：\n")
print(glm(y ~ x, family = binomial, data = toy, method = "detect_separation"))

cat("\n================ 7. 子宫内膜癌：ML、profile、Bayes、Firth ================\n")
fit_endo <- glm(HG ~ NV + PI + EH, family = binomial, data = endo)
print(summary(fit_endo))
cat("\ncar::Anova：\n"); print(car::Anova(fit_endo))
cat("\nprofile 置信区间：\n")
print(profileModel::confintModel(fit_endo, objective = "ordinaryDeviance",
      method = "zoom", endpoint.tolerance = 1e-08))
cat("\n分离检测：\n")
print(glm(HG ~ NV + PI + EH, family = binomial, data = endo,
                 method = "detect_separation"))

cat("\n-- 标准化变量后的 ML --\n")
fit_endo2 <- glm(HG ~ NV2 + PI2 + EH2, family = binomial, data = endo)
print(summary(fit_endo2))

cat("\n-- Bayes：sigma = 10（先验方差 100）--\n")
fit_bayes10 <- MCMCpack::MCMClogit(HG ~ NV2 + PI2 + EH2, mcmc = 10000000,
  b0 = 0, B0 = 0.01, data = endo)
print(summary(fit_bayes10))
cat("P(beta_NV2 <= 0) =", mean(fit_bayes10[,2] <= 0), "\n")

cat("\n-- Bayes：sigma = 1（先验方差 1）--\n")
fit_bayes1 <- MCMCpack::MCMClogit(HG ~ NV2 + PI2 + EH2, mcmc = 10000000,
  b0 = 0, B0 = 1, data = endo)
print(summary(fit_bayes1))
cat("P(beta_NV2 <= 0) =", mean(fit_bayes1[,2] <= 0), "\n")

cat("\n-- Firth 惩罚似然（logistf）--\n")
fit_firth <- logistf::logistf(HG ~ NV2 + PI2 + EH2, family = binomial, data = endo)
print(summary(fit_firth))

cat("\n-- 归一化 profile 对数似然（NV2 效应）--\n")
Lmax <- as.numeric(logLik(fit_endo2))
grid <- c(seq(-1, 8, by = 0.05), seq(8.2, 20, by = 0.2))
prof <- sapply(grid, function(b1) {
  fitp <- glm(HG ~ offset(b1*NV2) + PI2 + EH2, family = binomial, data = endo)
  as.numeric(logLik(fitp)) - Lmax
})
cat("beta=0 时 2*(Lmax-L) =", -2*prof[which.min(abs(grid-0))], "\n")
cat("beta=1.28 时 2*(Lmax-L) =", -2*prof[which.min(abs(grid-1.28))], "\n")
cat("Lmax =", Lmax, "\n")
write.csv(data.frame(beta = grid, normprof = prof), "/tmp/endo_profile.csv", row.names = FALSE)

cat("\n================ 8. 线性概率、logit 与 probit ================\n")
cat("\n-- 进化论：线性概率模型（未分组与分组）--\n")
evo_long <- data.frame(ideology = rep(evo$ideology, evo$n),
                       y = c(rep(1, evo$true[1]), rep(0, evo$false[1]),
                             rep(1, evo$true[2]), rep(0, evo$false[2]),
                             rep(1, evo$true[3]), rep(0, evo$false[3]),
                             rep(1, evo$true[4]), rep(0, evo$false[4]),
                             rep(1, evo$true[5]), rep(0, evo$false[5]),
                             rep(1, evo$true[6]), rep(0, evo$false[6]),
                             rep(1, evo$true[7]), rep(0, evo$false[7])))
fit_lpm <- glm(y ~ ideology, family = quasi(link = identity, variance = "mu(1-mu)"),
               data = evo_long)
print(summary(fit_lpm, dispersion = 1))
fit_lpm_g <- glm(true/n ~ ideology, weights = n,
                 family = quasi(link = identity, variance = "mu(1-mu)"), data = evo)
cat("分组 LPM 偏差 =", deviance(fit_lpm_g), " df =", df.residual(fit_lpm_g), "\n")
fit_evo_logit <- glm(true/n ~ ideology, weights = n, family = binomial, data = evo)
print(summary(fit_evo_logit))
cat("logit 偏差 =", deviance(fit_evo_logit), " df =", df.residual(fit_evo_logit), "\n")
cat("LPM 拟合概率范围：", range(fitted(fit_lpm)), "\n")
cat("logit 模型平均边际效应：\n")
b <- coef(fit_evo_logit); p <- fitted(fit_evo_logit)
cat("AME（按样本量加权）=", sum(evo$n*b["ideology"]*p*(1-p))/sum(evo$n), "\n")

cat("\n-- 打鼾：logit 与 probit --\n")
fit_sn_logit <- glm(cbind(yes,no) ~ x, family = binomial, data = snore)
fit_sn_probit <- glm(cbind(yes,no) ~ x, family = binomial(link = "probit"), data = snore)
print(summary(fit_sn_probit))
cat("logit 偏差 =", deviance(fit_sn_logit), "；probit 偏差 =", deviance(fit_sn_probit), "\n")
cat("probit 拟合概率：\n"); print(fitted(fit_sn_probit))
cat("probit 参数与正态 cdf 参数：mu =", -coef(fit_sn_probit)[1]/coef(fit_sn_probit)[2],
    " sigma =", 1/abs(coef(fit_sn_probit)[2]), "\n")
cat("logit 参数 / probit 参数 =", coef(fit_sn_logit)[2]/coef(fit_sn_probit)[2], "\n")

cat("\n================ 9. 样本量与检验效能 ================\n")
n2prop <- function(p1, p2, alpha, power) {
  za <- qnorm(1-alpha/2); zb <- qnorm(power)
  (za+zb)^2*(p1*(1-p1)+p2*(1-p2))/(p1-p2)^2
}
cat("pi1=.2, pi2=.3, alpha=.05, power=.90: n per group =",
    n2prop(.2,.3,.05,.90), "-> ceiling", ceiling(n2prop(.2,.3,.05,.90)), "\n")
cat("同一公式用于 95% CI（alpha=.05, power=.90）约 =", ceiling(n2prop(.2,.3,.05,.90)), "\n")
cat("习题 5.19 90% CI, 80% power =", ceiling(n2prop(.2,.3,.10,.80)), "\n")
cat("习题 5.19 90% CI, 90% power =", ceiling(n2prop(.2,.3,.10,.90)), "\n")
cat("习题 5.19 95% CI, 80% power =", ceiling(n2prop(.2,.3,.05,.80)), "\n")
# Hsieh 公式
hsieh_n <- function(pbar, theta, alpha, power) {
  lambda <- log(theta)
  delta <- (1 + (1+lambda^2)*exp(5*lambda^2/4))/(1+exp(-lambda^2/4))
  (qnorm(1-alpha) + qnorm(power)*exp(-lambda^2/4))^2*(1+2*pbar*delta)/(pbar*lambda^2)
}
cat("\n心脏病胆固醇例子：pbar=.08, theta=1.57, alpha=.05, power=.90: n =",
    hsieh_n(.08, 1.57, .05, .90), "\n")
# 习题 5.20：用第 4 章拟合方程
b0 <- -12.3508; b1 <- 0.4972; mx <- 26.3; sdx <- 2.1
pbar <- plogis(b0 + b1*mx); p1sd <- plogis(b0 + b1*(mx+sdx))
theta <- (p1sd/(1-p1sd))/(pbar/(1-pbar))
cat("习题 5.20：pbar =", pbar, " p(+1sd) =", p1sd, " theta =", theta,
    " lambda =", b1*sdx, "\n")
cat("n =", hsieh_n(pbar, theta, .05, .90), "\n")

cat("\n================ 10. 习题复算 ================\n")
cat("\n-- 习题 5.1：weight + width --\n")
f51 <- glm(y ~ weight_kg + width, family = binomial, data = crabs)
print(summary(f51))
cat("LR 联合检验：", f51$null.deviance - deviance(f51), " df",
    df.residual(update(f51,.~1)) - df.residual(f51), "\n")
print(car::Anova(f51))

cat("\n-- 习题 5.5/5.6：AIC 算术 --\n")
cat("5.5b AIC: 642.1 (4 main + 6 int), 637.5 (4 main), 648.8 (null)\n")
cat("5.6b AIC: null =", 1130.23 + 2*1, "; main =", 1124.86 + 2*5,
    "; interactions =", 1119.87 + 2*11, "\n")

cat("\n-- 习题 5.8：死刑判决 --\n")
f58 <- glm(cbind(yes,no) ~ def + vic, family = binomial, data = dp)
print(summary(f58))
cat("偏差 =", deviance(f58), " df =", df.residual(f58), "\n")
print(car::Anova(f58))
cat("标准化残差：\n"); print(rstandard(f58, type = "pearson"))
cat("条件优势比（black vs white）=", exp(coef(f58)["defblack"]), "\n")
cat("边际优势比（black vs white）=", (sum(dp$yes[dp$def=="black"])/sum(dp$no[dp$def=="black"]))/(sum(dp$yes[dp$def=="white"])/sum(dp$no[dp$def=="white"])), "\n")
cat("边际表：\n"); print(aggregate(cbind(yes,no) ~ def, data = dp, sum))

cat("\n-- 习题 5.9：伯克利 --\n")
berk_long <- rbind(
  data.frame(dept = berk$dept, gender = "male", yes = berk$myes, no = berk$mno),
  data.frame(dept = berk$dept, gender = "female", yes = berk$fyes, no = berk$fno))
berk_long$gender <- factor(berk_long$gender, levels = c("female","male"))
f59 <- glm(cbind(yes,no) ~ dept, family = binomial, data = berk_long)
cat("仅学系：偏差 =", deviance(f59), " df =", df.residual(f59),
    " P =", pchisq(deviance(f59), df.residual(f59), lower.tail = FALSE), "\n")
sr59 <- rstandard(f59, type="pearson")
fem59 <- berk_long$gender == "female"
print(data.frame(dept = berk_long$dept[fem59], stdres_f = sr59[fem59]))
f59g <- glm(cbind(yes,no) ~ dept + gender, family = binomial, data = berk_long)
cat("加性别：gender(male) =", coef(f59g)["gendermale"],
    " 条件 OR =", exp(coef(f59g)["gendermale"]), "\n")
print(aggregate(cbind(yes,no) ~ gender, data = berk_long, sum))
mt <- aggregate(cbind(yes,no) ~ gender, data = berk_long, sum)
cat("边际 OR（男 vs 女）=", (mt$yes[2]/mt$no[2])/(mt$yes[1]/mt$no[1]), "\n")

cat("\n-- 习题 5.12：分离的三种变体 --\n")
toy2 <- rbind(toy, data.frame(x = c(50,50), y = c(1,0)))
toy3 <- rbind(toy, data.frame(x = c(49.9,50.1), y = c(1,0)))
for (nm in c("toy","toy2","toy3")) {
  d <- get(nm)
  fit <- suppressWarnings(glm(y ~ x, family = binomial, data = d))
  cat(nm, ": beta =", coef(fit)["x"], " SE =",
      summary(fit)$coefficients["x","Std. Error"], "\n")
}

cat("\n-- 习题 5.14：骨肉瘤 --\n")
for (v in c("lymph","sex","path")) {
  f <- glm(cbind(yes,no) ~ get(v), family = binomial, data = osteo)
  cat(v, ": beta =", coef(f)[2], " Wald P =", summary(f)$coefficients[2,4],
      " LR P =", anova(f, test = "LRT")[2,5], "\n")
}
f514 <- suppressWarnings(glm(cbind(yes,no) ~ lymph + sex + path,
                             family = binomial, data = osteo))
print(summary(f514))
cat("分离检测：\n")
print(glm(cbind(yes,no) ~ lymph + sex + path, family = binomial,
          data = osteo, method = "detect_separation"))
osteo_ind <- do.call(rbind, lapply(1:nrow(osteo), function(i) {
  data.frame(osteo[i, c("lymph","sex","path")],
             outcome = c(rep(1, osteo$yes[i]), rep(0, osteo$no[i])))
}))
f514f <- logistf::logistf(outcome ~ lymph + sex + path,
                          family = binomial, data = osteo_ind)
print(summary(f514f))

cat("\n-- 习题 5.15：五个中心 --\n")
# 分组数据直接拟合“无截距 + 中心 + 处理”
f515 <- suppressWarnings(glm(cbind(yes,no) ~ 0 + center + trt,
                             family = binomial, data = trial))
print(summary(f515))
cat("中心 1、3 的系数：\n"); print(coef(f515)[c("center1","center3")])
# 条件 logistic：按个体展开，中心作分层
suppressWarnings(library(survival))
trial_ind <- do.call(rbind, lapply(1:nrow(trial), function(i) {
  data.frame(center = trial$center[i], trt = trial$trt[i],
             outcome = c(rep(1, trial$yes[i]), rep(0, trial$no[i])))
}))
f515c <- clogit(outcome ~ trt + strata(center), data = trial_ind)
cat("条件 logistic（全部中心）：log OR =", coef(f515c),
    " OR =", exp(coef(f515c)), "\n")
f515c2 <- clogit(outcome ~ trt + strata(center),
                 data = subset(trial_ind, center %in% c("2","4","5")))
cat("删除中心 1、3 后：log OR =", coef(f515c2), " OR =", exp(coef(f515c2)), "\n")
cat("边际 2x2 表：\n"); print(aggregate(cbind(yes,no) ~ trt, data = trial, sum))

cat("\n-- 习题 5.16：癌症缓解 probit --\n")
b <- c(-2.31777, 0.08785)
cat("P=0.50 时 LI =", -b[1]/b[2], "\n")
cat("P(LI=14) =", pnorm(b[1]+b[2]*14), "；P(LI=28) =", pnorm(b[1]+b[2]*28),
    "；差 =", pnorm(b[1]+b[2]*28)-pnorm(b[1]+b[2]*14), "\n")
cat("潜在变量：mu =", -b[1]/b[2], " sd =", 1/abs(b[2]), "\n")

cat("\n-- 习题 5.18：鲎的线性概率模型 --\n")
f518 <- lm(y ~ width, data = crabs)
print(summary(f518))
cat("宽度 21–33.5 的拟合概率范围：", range(predict(f518, newdata = data.frame(width = c(21,33.5)))), "\n")
cat("超过 1 的拟合值个数：", sum(fitted(f518) > 1), "\n")

cat("\n================ 11. 图形用数据导出 ================\n")
# 表 5.1
write.csv(tab51, "/tmp/ch05_tab51.csv", row.names = FALSE)
# 大麻拟合计数
write.csv(data.frame(race = mari$race, gender = mari$gender,
                     fit.yes = mari$n*fitted(fit_mari),
                     fit.no = mari$n*(1-fitted(fit_mari)),
                     stdres = rstandard(fit_mari, type="pearson")),
          "/tmp/ch05_mari_fit.csv", row.names = FALSE)
# 录取标准化残差
write.csv(data.frame(dept = adm$dept, stdres = sr[fem]),
          "/tmp/ch05_adm_stdres.csv", row.names = FALSE)
# 心脏病的观察与拟合
write.csv(data.frame(bp = heartbp$bp, obs = heartbp$prop,
                     fit = fitted(fit_hb),
                     stdres = rstandard(fit_hb, type="pearson")),
          "/tmp/ch05_heartbp.csv", row.names = FALSE)
# 进化的 LPM 与 logit 拟合
write.csv(data.frame(ideology = evo$ideology, prop = evo$true/evo$n,
                     lpm = fitted(fit_lpm_g), logit = fitted(fit_evo_logit)),
          "/tmp/ch05_evo_fit.csv", row.names = FALSE)
# 打鼾的三种拟合
write.csv(data.frame(x = snore$x, prop = snore$yes/snore$n,
                     logit = fitted(fit_sn_logit), probit = fitted(fit_sn_probit)),
          "/tmp/ch05_snore_fit.csv", row.names = FALSE)
# 子宫内膜 profile
write.csv(data.frame(beta = grid, normprof = prof), "/tmp/ch05_endo_profile.csv", row.names = FALSE)

cat("\n================ 完成 ================\n")
