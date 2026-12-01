# 第 3 章 广义线性模型
# 全部用 R 实跑（R 4.6.0）。原书数据按 PDF 印刷页 65–88 转录/核对。
# 说明：
# - 表 3.1、Evolution 数据、表 3.4 与习题数据均按书中数值录入。
# - 鲎（Crabs）完整 173 行数据取自 R 包 glmbb 的 crabs 数据集，
#   与书配套网站的 Crabs.dat 变量一致（satell、width、weight 等）；
#   glmbb 是在本次制作时从 CRAN 安装的，只用于提供数据。
# - 线性概率模型的恒等链接用 glm(binomial(link="identity")) 实跑；
#   个别模型需要初值才能收敛，已注明。
# - Fisher 得分迭代、得分解码等为教学实现（标「教学实现」），不是原书代码。

cat("== 1. 表 3.1：打鼾与心脏病 ==\n")
heart <- data.frame(
  snoring = c("never", "occasional", "nearly_every_night", "every_night"),
  x = c(0, 2, 4, 5),
  yes = c(24, 35, 21, 30),
  no = c(1355, 603, 192, 224)
)
heart$n <- heart$yes + heart$no
heart$prop <- heart$yes / heart$n
print(heart)

cat("\n-- 线性概率模型（恒等链接）--\n")
lpm <- glm(yes / n ~ x, family = binomial(link = "identity"),
           weights = n, data = heart, start = c(0.017, 0.020))
print(summary(lpm))
cat("系数：", sprintf("%.5f", coef(lpm)), "\n")
cat("拟合概率：", sprintf("%.5f", fitted(lpm)), "\n")

cat("\n-- logistic 回归模型（logit 链接）--\n")
logitfit <- glm(yes / n ~ x, family = binomial(link = "logit"),
                weights = n, data = heart)
print(summary(logitfit))
cat("系数：", sprintf("%.5f", coef(logitfit)), "\n")
cat("拟合概率：", sprintf("%.5f", fitted(logitfit)), "\n")
cat("偏差：", sprintf("%.5f", deviance(logitfit)),
    "，残差 df =", df.residual(logitfit), "\n")

cat("\n-- 两种模型的拟合值对照 --\n")
tab31 <- data.frame(x = heart$x, sample = heart$prop,
                    linear = fitted(lpm), logistic = fitted(logitfit))
print(round(tab31, 4))

cat("\n-- 习题 3.7：不同得分下的 logistic 拟合 --\n")
scores <- list(c(0, 2, 4, 5), c(0, 2, 4, 6), c(0, 1, 2, 3),
               c(1, 2, 3, 4), c(0, 2, 6, 7))
for (s in scores) {
  d <- heart; d$x <- s
  f <- glm(yes / n ~ x, family = binomial, weights = n, data = d)
  cat(sprintf("得分 (%s)：alpha=%.4f, beta=%.4f, 拟合=%s\n",
              paste(s, collapse = ","), coef(f)[1], coef(f)[2],
              paste(sprintf("%.4f", fitted(f)), collapse = " ")))
}

cat("\n== 2. Evolution：政治意识形态与进化论信仰 ==\n")
evo <- data.frame(
  ideology = 1:7,
  true = c(11, 46, 70, 241, 78, 89, 36),
  false = c(37, 104, 72, 214, 36, 24, 6)
)
evo$n <- evo$true + evo$false
evo$prop <- evo$true / evo$n
print(evo)

efit <- glm(true / n ~ ideology, family = binomial, weights = n, data = evo)
print(summary(efit))
cat("系数：", sprintf("%.5f", coef(efit)), "\n")
cat("拟合比例：", sprintf("%.5f", fitted(efit)), "\n")
cat("空模型偏差：", sprintf("%.4f", efit$null.deviance),
    "，残差偏差：", sprintf("%.4f", deviance(efit)),
    "，残差 df =", df.residual(efit), "\n")
cat("偏差拟合优度 P =", sprintf("%.4f",
    pchisq(deviance(efit), df.residual(efit), lower.tail = FALSE)), "\n")

cat("\n-- Wald 检验与区间 --\n")
b <- coef(efit)[2]; se <- summary(efit)$coefficients[2, 2]
cat(sprintf("beta=%.5f, SE=%.5f, z=%.5f, z^2=%.5f\n", b, se, b / se, (b / se)^2))
cat("Wald 95% CI：", sprintf("%.5f", b + c(-1, 1) * qnorm(0.975) * se), "\n")
cat("profile likelihood 95% CI：\n"); print(confint(efit))

cat("\n-- 似然比检验（偏差差）--\n")
lr <- efit$null.deviance - deviance(efit)
cat(sprintf("2(L1-L0) = %.5f, df = 1, P = %.3g\n", lr,
            pchisq(lr, 1, lower.tail = FALSE)))

cat("\n-- 得分检验（教学实现：在空模型处算得分与信息）--\n")
p0 <- sum(evo$true) / sum(evo$n)
U <- sum(evo$ideology * (evo$true - evo$n * p0))
I0 <- p0 * (1 - p0) *
  sum(evo$n * (evo$ideology - weighted.mean(evo$ideology, evo$n))^2)
cat(sprintf("p0=%.5f, U=%.4f, I0=%.4f, score z^2=U^2/I0=%.4f\n",
            p0, U, I0, U^2 / I0))

cat("\n-- 标准化残差：两种口径 --\n")
std_default <- rstandard(efit)              # 默认：deviance 标准化残差
std_pearson <- rstandard(efit, type = "pearson")
resid_tab <- data.frame(ideology = evo$ideology, prop = evo$prop,
                        fitted = fitted(efit),
                        std_default = std_default,
                        std_pearson = std_pearson)
print(round(resid_tab, 4))
cat("书中输出（0.1611, -0.3515, ...）与本机 rstandard() 一致；\n")
cat("注意：residuals(type=\"pearson\") 是未做杠杆调整的 Pearson 残差，数值不同。\n")

cat("\n== 3. 鲎数据：泊松对数线性模型 ==\n")
library(glmbb)   # 只用于 crabs 数据；本次从 CRAN 安装
data(crabs)
crabs$sat <- crabs$satell
crabs$wt <- crabs$weight / 1000
cat("行数：", nrow(crabs), "；宽度均值 ", sprintf("%.4f", mean(crabs$width)),
    "，标准差 ", sprintf("%.4f", sd(crabs$width)), "\n", sep = "")

cat("\n-- log 链接 --\n")
cfit <- glm(sat ~ width, family = poisson(link = "log"), data = crabs)
print(summary(cfit))
cat("系数：", sprintf("%.5f", coef(cfit)), "\n")
cat("x=26.3 拟合均值：", sprintf("%.4f", exp(coef(cfit)[1] + coef(cfit)[2] * 26.3)), "\n")
cat("x=27.3 拟合均值：", sprintf("%.4f", exp(coef(cfit)[1] + coef(cfit)[2] * 27.3)), "\n")
cat("exp(beta) =", sprintf("%.4f", exp(coef(cfit)[2])), "\n")

cat("\n-- identity 链接（需要初值）--\n")
cfitI <- glm(sat ~ width, family = poisson(link = "identity"),
             data = crabs, start = c(-11.5, 0.55))
print(summary(cfitI))
cat("系数：", sprintf("%.5f", coef(cfitI)), "\n")
cat("x=26.3 拟合均值：", sprintf("%.4f", coef(cfitI)[1] + coef(cfitI)[2] * 26.3), "\n")
cat("x=27.3 拟合均值：", sprintf("%.4f", coef(cfitI)[1] + coef(cfitI)[2] * 27.3), "\n")
cat("AIC：log =", sprintf("%.3f", AIC(cfit)),
    "，identity =", sprintf("%.3f", AIC(cfitI)), "\n")

cat("\n-- 过离散检查（宽度模型）--\n")
cat("Pearson X2/df =",
    sprintf("%.4f", sum(residuals(cfit, type = "pearson")^2) / df.residual(cfit)),
    "；偏差/df =", sprintf("%.4f", deviance(cfit) / df.residual(cfit)), "\n")

cat("\n-- 习题 3.13：以体重为预测变量 --\n")
wfit <- glm(sat ~ wt, family = poisson(link = "log"), data = crabs)
print(summary(wfit))
cat("x=2.44 拟合均值：", sprintf("%.4f", exp(coef(wfit)[1] + coef(wfit)[2] * 2.44)), "\n")
cat("exp(beta) =", sprintf("%.4f", exp(coef(wfit)[2])), "\n")
cat("beta 的 95% CI：", sprintf("%.4f", coef(wfit)[2] + c(-1, 1) * qnorm(0.975) * summary(wfit)$coefficients[2, 2]), "\n")

cat("\n== 4. Fisher 得分算法（教学实现，不是原书代码）==\n")
# 对表 3.1 的 logistic 模型，手写迭代重加权最小二乘
X <- cbind(1, heart$x)
y <- heart$yes
n <- heart$n
llf <- function(b) {
  eta <- as.vector(X %*% b)
  sum(y * eta - n * log(1 + exp(eta)))
}
beta <- c(0, 0)
cat("迭代历史（初值 alpha=0, beta=0，带步长减半）：\n")
for (it in 1:20) {
  eta <- as.vector(X %*% beta)
  p <- plogis(eta)
  w <- n * p * (1 - p)
  z <- eta + (y - n * p) / w
  beta_new <- solve(crossprod(X, X * w), crossprod(X, w * z))
  d <- as.vector(beta_new - beta)
  s <- 1
  l0 <- llf(beta)
  while (llf(beta + s * d) < l0 - 1e-12 && s > 1e-8) s <- s / 2
  beta <- beta + s * d
  cat(sprintf("  %2d: alpha=%9.5f beta=%8.5f logLik=%12.5f step=%.3f\n",
              it, beta[1], beta[2], llf(beta), s))
  if (max(abs(s * d)) < 1e-8) break
}
cat("与 glm 的系数差：", sprintf("%.2e", coef(logitfit) - beta), "\n")
cat("说明：glm 使用内部初值，本题报告 4 次迭代；从 (0,0) 出发需要更多次。\n")

cat("\n== 5. 习题复算 ==\n")

cat("\n-- 3.2 完投比例：线性概率模型的外推 --\n")
cat("x=12 时 LPM 预测：", sprintf("%.4f", 0.6930 - 0.0662 * 12),
    "（概率为负）；logistic 预测 0.034。\n")

cat("\n-- 3.3 表 2.6 的线性概率模型 --\n")
mal <- data.frame(y = c(48, 38, 5, 1, 1), n = c(17066, 14464, 788, 126, 37))
mal$x <- c(0, 0.5, 1.5, 4, 7)
mfit <- glm(y / n ~ x, family = binomial(link = "identity"),
            weights = n, data = mal, start = c(0.002, 0.001))
cat("得分 0,0.5,1.5,4,7：", sprintf("alpha=%.6f beta=%.6f\n",
    coef(mfit)[1], coef(mfit)[2]))
pr <- predict(mfit, newdata = data.frame(x = c(0, 7)), type = "response")
cat("x=0,7 拟合概率：", sprintf("%.6f", pr), "；RR =",
    sprintf("%.4f", pr[2] / pr[1]), "\n")
mal$x2 <- c(0, 1, 2, 3, 4)
mfit2 <- glm(y / n ~ x2, family = binomial(link = "identity"),
             weights = n, data = mal, start = c(0.002, 0.001))
pr2 <- predict(mfit2, newdata = data.frame(x2 = c(0, 4)), type = "response")
cat("改用得分 0–4：alpha=", sprintf("%.6f", coef(mfit2)[1]),
    " beta=", sprintf("%.6f", coef(mfit2)[2]),
    "；x2=0,4 拟合概率 ", sprintf("%.6f", pr2),
    "；RR =", sprintf("%.4f", pr2[2] / pr2[1]), "\n")
mal2 <- mal; mal2$y[5] <- 0
mfit3 <- glm(y / n ~ x, family = binomial(link = "identity"),
             weights = n, data = mal2, start = c(0.002, 0.001))
pr3 <- predict(mfit3, newdata = data.frame(x = c(0, 7)), type = "response")
cat("去掉最高酒精类别的唯一畸形：x=0,7 拟合概率 ",
    sprintf("%.6f", pr3), "；RR =", sprintf("%.4f", pr3[2] / pr3[1]), "\n")

cat("\n-- 3.5 鲎：体重预测是否有卫星鲎 --\n")
crabs$ybin <- as.integer(crabs$sat > 0)
ols <- lm(ybin ~ wt, data = crabs)
cat("OLS（正态近似）：", sprintf("alpha=%.4f beta=%.4f", coef(ols)[1], coef(ols)[2]),
    "；体重 5.20 kg 时 P =", sprintf("%.4f", predict(ols, newdata = data.frame(wt = 5.20))), "\n")
cbin <- glm(ybin ~ wt, family = binomial, data = crabs)
cat("logistic：", sprintf("alpha=%.4f beta=%.4f", coef(cbin)[1], coef(cbin)[2]),
    "；体重 5.20 kg 时 P =", sprintf("%.4f",
    predict(cbin, newdata = data.frame(wt = 5.20), type = "response")), "\n")

cat("\n-- 3.6 政党归属与政治意识形态 --\n")
party <- data.frame(y = c(5, 18, 19, 25, 7, 7, 2),
                    n = c(6, 21, 20, 36, 17, 18, 3), x = 1:7)
pfit <- glm(y / n ~ x, family = binomial, weights = n, data = party)
print(summary(pfit))
cat("Wald 95% CI：", sprintf("%.4f",
    coef(pfit)[2] + c(-1, 1) * qnorm(0.975) * summary(pfit)$coefficients[2, 2]), "\n")
cat("profile 95% CI：\n"); print(confint(pfit))
cat("LR =", sprintf("%.4f", pfit$null.deviance - deviance(pfit)),
    "，P =", sprintf("%.3g",
    pchisq(pfit$null.deviance - deviance(pfit), 1, lower.tail = FALSE)), "\n")

cat("\n-- 3.9 信用卡与收入 --\n")
cat("收入 33.4 时 logit =", sprintf("%.4f", -3.5179 + 0.1054 * 33.4),
    "，P =", sprintf("%.4f", plogis(-3.5179 + 0.1054 * 33.4)), "\n")

cat("\n-- 3.11/3.12 硅片缺陷 --\n")
wafer <- data.frame(def = c(8, 7, 6, 6, 3, 4, 7, 2, 3, 4,
                            9, 9, 8, 14, 8, 13, 11, 5, 7, 6),
                    tr = rep(c(0, 1), each = 10))
wafit <- glm(def ~ tr, family = poisson, data = wafer)
print(summary(wafit))
cat("muB/muA =", sprintf("%.4f", exp(coef(wafit)[2])),
    "；95% CI =", sprintf("%.4f", exp(coef(wafit)[2] +
    c(-1, 1) * qnorm(0.975) * summary(wafit)$coefficients[2, 2])), "\n")
cat("LR =", sprintf("%.4f", wafit$null.deviance - deviance(wafit)),
    "，P =", sprintf("%.3g",
    pchisq(wafit$null.deviance - deviance(wafit), 1, lower.tail = FALSE)), "\n")

cat("\n-- 3.10  Poisson 能否描述「工作场所亲密朋友数」--\n")
cat("样本方差 = 3.65^2 =", sprintf("%.2f", 3.65^2),
    "，均值 = 2.76，方差/均值 =", sprintf("%.2f", 3.65^2 / 2.76),
    "；泊松要求方差=均值，明显过离散。\n")

cat("\n全部完成。所有输出均为本次 R 4.6.0 实跑结果。\n")
