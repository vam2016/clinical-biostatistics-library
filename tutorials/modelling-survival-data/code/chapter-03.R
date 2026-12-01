# 第 3 章　Cox 回归模型：可复现的计算
#
# 运行环境：R 4.6.0，survival 3.8.6（随 R 发行版）。
# 本脚本已实际运行；cat() 的输出与讲义正文中的数字一一对应。
# 全书结果用 Breslow 结处理，这里统一写 ties = "breslow"，
# 因为 coxph() 的默认是 Efron，不写会与书上的数字对不上。
#
# 数据：data/breast.csv、data/myeloma.csv、data/hypernephroma.csv、data/prostate.csv
# 由原书表 1.1–1.4 提取，已与 PDF 逐行核对。

suppressMessages(library(survival))

breast <- read.csv("data/breast.csv")
breast$group <- factor(breast$group, levels = c("negative", "positive"))
myeloma <- read.csv("data/myeloma.csv")
hyper <- read.csv("data/hypernephroma.csv")
hyper$agegp <- factor(hyper$agegp, levels = 1:3)
hyper$neph <- factor(hyper$neph)
prostate <- read.csv("data/prostate.csv")
prostate$trt <- factor(prostate$trt)

## ---- 1. 单协变量模型：乳腺癌，染色结果（例 3.1、表 3.4 之前的讨论） ----
fit_b <- coxph(Surv(time, status) ~ group, data = breast, ties = "breslow")
cat("== 乳腺癌：染色结果 ==\n")
print(round(summary(fit_b)$coefficients, 4))
cat("-2logL =", round(-2 * fit_b$loglik[2], 3),
    "  HR =", round(exp(coef(fit_b)), 4),
    "  95% CI =", round(exp(confint(fit_b)), 4), "\n\n")

## ---- 2. 骨髓瘤：七变量全模型（表 3.4） ----
# 注意：coxph 默认 ties="efron"，与本书不一致，必须显式指定
fit_full <- coxph(Surv(time, status) ~ age + sex + bun + ca + hb + pcells + protein,
                  data = myeloma, ties = "breslow")
cat("== 骨髓瘤：全模型（表 3.4） ==\n")
print(round(summary(fit_full)$coefficients, 3))
cat("-2logL =", round(-2 * fit_full$loglik[2], 3), "\n\n")

## ---- 3. 似然比检验（例 3.3） ----
# 嵌套模型：去掉 protein
fit_red <- update(fit_full, . ~ . - protein)
lr <- -2 * (fit_red$loglik[2] - fit_full$loglik[2])
cat("== 似然比检验：protein 是否可省 ==\n")
cat("-2logL(减 protein) =", round(-2 * fit_red$loglik[2], 3),
    " Δ =", round(lr, 3),
    " df = 1  P =", round(pchisq(lr, 1, lower.tail = FALSE), 4), "\n\n")

## ---- 4. AIC 与 BIC（式 3.14） ----
# BIC 的自由度用事件数 d，不是样本量 n
q <- length(coef(fit_full)); d <- sum(myeloma$status == 1)
cat("== AIC / BIC ==\n")
cat("AIC =", round(AIC(fit_full), 3),
    "  BIC（d =", d, "事件）=", round(AIC(fit_full, k = log(d)), 3), "\n\n")

## ---- 5. 肾上腺样瘤：年龄组 + 肾切除术（例 3.14） ----
fit_h <- coxph(Surv(time, status) ~ agegp + neph, data = hyper, ties = "breslow")
cat("== 肾上腺样瘤：年龄组 + 肾切除术 ==\n")
print(round(summary(fit_h)$coefficients, 3))
cat("HR 及 95% CI：\n")
print(round(exp(cbind(HR = coef(fit_h), confint(fit_h))), 3))

## ---- 6. 基线生存函数：KP vs Breslow（表 3.19 与 §3.10 的核对） ----
# stype = 1 是 Kalbfleisch–Prentice，与本书表 3.19 一致；
# stype = 2 是 survfit 的默认（Breslow 型），两者在并列多时有差别
cat("\n== 基线生存率 S0(t)：KP 与 Breslow ==\n")
for (st in c(1, 2)) {
  sf <- survfit(fit_h, stype = st)
  s <- summary(sf, times = c(12, 36, 60))$surv
  cat(if (st == 1) "KP      " else "Breslow ", round(s, 4), "\n")
}
cat("（讲义表 3.19 用 KP：0.486 / 0.051 / 0.007）\n\n")

## ---- 7. 个体生存曲线（式 3.26） ----
# 基线：<60 岁、未手术。S_i(t) = S_0(t)^{exp(eta_i)}
sf_kp <- survfit(fit_h, stype = 1)
S0 <- summary(sf_kp, times = c(12, 36, 60))$surv
eta_surg_young <- unname(coef(fit_h)["neph1"])          # <60 且手术
eta_old_nosurg <- unname(coef(fit_h)["agegp3"])         # >70 且未手术
cat("== 个体生存率（12/36/60 月） ==\n")
cat("<60 未手术：", round(S0, 4), "\n")
cat("<60 手术  ：", round(S0^exp(eta_surg_young), 4), "\n")
cat(">70 未手术：", round(S0^exp(eta_old_nosurg), 4), "\n\n")

## ---- 8. 分层 Cox：按治疗分层（例 3.16，§3.11.2 方法 B） ----
# 每层有自己的基线，beta（Size、Index）在层间共用；分层模型不估计治疗效应
fit_str <- coxph(Surv(time, status) ~ size + gleason + strata(trt),
                 data = prostate, ties = "breslow")
cat("== 分层 Cox（按治疗分层，例 3.16） ==\n")
print(round(summary(fit_str)$coefficients, 4))
cat("对比不分层模型（例 3.12 的 Size、Index）：\n")
print(round(summary(coxph(Surv(time, status) ~ size + gleason + trt,
                          data = prostate, ties = "breslow"))$coefficients, 4))
cat("\n")

## ---- 9. 前列腺癌：治疗效应的校正（例 3.12） ----
cat("== 前列腺癌：治疗效应 ==\n")
f_t <- coxph(Surv(time, status) ~ trt, data = prostate, ties = "breslow")
cat("只含 Treat：beta =", round(coef(f_t), 3), " HR =", round(exp(coef(f_t)), 3), "\n")
f_adj <- coxph(Surv(time, status) ~ trt + size + gleason, data = prostate, ties = "breslow")
cat("加 Size + Gleason：beta =", round(coef(f_adj)["trt2"], 3),
    " HR =", round(exp(coef(f_adj)["trt2"]), 3), "\n\n")

## ---- 10. 预测能力：c、Gönen–Heller、Royston–Sauerbrei D、RP² ----
# survival 包直接给 c 与 Rsquare（Rsquare 是 Nagelkerke 型，不是 RP²）
cat("== 预测能力（骨髓瘤：Hb + Bun） ==\n")
f_hb <- coxph(Surv(time, status) ~ hb + bun, data = myeloma, ties = "breslow")
s <- summary(f_hb)
cat("c =", round(s$concordance[1], 3),
    "  se =", round(s$concordance[2], 3),
    "  Nagelkerke R² =", round(s$rsq[1], 3), "\n")

# Royston–Sauerbrei D：用 Blom 正态得分替换风险评分，再除以 sqrt(pi/8) 的反向
# D = beta_ns * sqrt(8/pi)，其中 ns 是风险评分的 Blom 得分
eta <- predict(f_hb, type = "lp")
n <- length(eta)
z <- qnorm((rank(eta) - 3/8) / (n + 1/4))
f_ns <- coxph(Surv(myeloma$time, myeloma$status) ~ z, ties = "breslow")
D <- coef(f_ns) * sqrt(8 / pi)
cat("D =", round(D, 3), "  se =", round(summary(f_ns)$coefficients[1, 3] * sqrt(8/pi), 3), "\n")

# RP²（Kent–O'Quigley）：var(eta) / (var(eta) + pi²/6)
RP2 <- var(eta) / (var(eta) + pi^2 / 6)
cat("RP² =", round(RP2, 3), "\n\n")

## ---- 11. 比例风险与 log-rank 的等价（§3.14） ----
# 两组、无协变量时，Cox 得分检验 = log-rank（结处理一致时）
cat("== Cox 得分检验 vs log-rank ==\n")
sd_cox <- coxph(Surv(time, status) ~ group, data = breast, ties = "breslow")
lr_test <- survdiff(Surv(time, status) ~ group, data = breast, rho = 0)
cat("Cox 得分检验 P =", round(summary(sd_cox)$sctest["pvalue"], 5),
    "  log-rank P =", round(1 - pchisq(lr_test$chisq, 1), 5), "\n")
cat("（结处理不同时两者略有差别，见讲义 §3.3.2）\n\n")

## ---- 12. 说明：本脚本未覆盖的内容 ----
# lasso（3.7 节）需要 glmnet 包，本机未安装，讲义中的 lasso 结果由浏览器内
# 的坐标下降实现复算；分数多项式（3.8 节）在讲义交互图中逐个拟合；
# 时间依赖 ROC（3.13 节）需要 timeROC 等包，讲义中的 AUC 由生存函数
# 直接计算，属于教学复算，不追求与商业软件逐位一致。
cat("== 说明 ==\n")
cat("lasso 与时间依赖 ROC 见讲义交互图；本脚本只覆盖 survival 包可复现的部分。\n")
