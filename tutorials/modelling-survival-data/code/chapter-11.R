# =============================================================================
# 第 11 章　非比例风险与机构间比较 —— R 复算脚本
#
# 对应 Collett《Modelling Survival Data in Medical Research》(4th ed.) 第 11 章。
# 全部代码已在本机实际运行（R 4.6.0，survival 3.8.6，lme4）。
#
# 数据：
#   data/ulcer.csv    表 9.1（例 11.1 复用，40 例）
#   data/gastric.csv  表 11.2（90 例胃癌，例 11.2 / 11.3）
#   data/kidney.csv   表 11.5 / 11.6 的 8 个移植中心汇总（例 11.4–11.8）
#
# 说明：书中肾移植分析基于 1439 例个体记录，原书只印了前 30 例（表 11.4）。
#       本脚本用书中表 11.5/11.6 的**汇总计数**复算 RAFR、区间估计与随机效应，
#       无法重拟合 Cox 风险校正模型本身——讲义中已注明。
# =============================================================================

library(survival)

# =============================================================================
# 1. 例 11.1　溃疡复发：12 个月内复发的互补 log-log 模型
# =============================================================================
ul <- read.csv("data/ulcer.csv")
ul$event <- as.integer(ul$result == 2)
ul$treat <- as.integer(ul$treat == "B")
ul$dur   <- as.integer(ul$duration >= 2)      # 病程 >=5 年记 1

# 三名 6 个月时检查阴性、此后失访的患者（16、28、34）无法判定 12 个月内
# 是否复发，书中将其剔除 -> 40 例
d <- subset(ul, !(event == 0 & lastvisit < 12))
cat("=== 例 11.1：n =", nrow(d), "，12 个月内复发 =", sum(d$event), "===\n")
cat("被剔除的患者：", paste(setdiff(ul$patient, d$patient), collapse = ", "), "\n")

clog <- function(form) glm(form, data = d, family = binomial(link = "cloglog"))

cat("\n--- 表 11.1 偏差 ---\n")
models <- list(
  "常数项"                    = clog(event ~ 1),
  "Dur"                       = clog(event ~ dur),
  "Age"                       = clog(event ~ age),
  "Treat"                     = clog(event ~ treat),
  "Dur + Age"                 = clog(event ~ dur + age),
  "Dur + Treat"               = clog(event ~ dur + treat),
  "Age + Treat"               = clog(event ~ age + treat),
  "Dur + Age + Treat"         = clog(event ~ dur + age + treat),
  "Dur+Age+Treat+Treat×Dur"   = clog(event ~ dur + age + treat + treat:dur),
  "Dur+Age+Treat+Treat×Age"   = clog(event ~ dur + age + treat + treat:age)
)
tab11.1 <- data.frame(
  变量 = names(models),
  偏差 = sapply(models, deviance),
  自由度 = sapply(models, df.residual)
)
print(tab11.1, row.names = FALSE, digits = 4)
# 书中：47.054/39, 47.012, 46.774, 46.969, 46.754, 46.927, 46.676, 46.652,
#       46.646/35, 46.382/35。Age 一项本机得 46.780（书 46.774），
#       差 0.006 来自 Age 的记录精度，其余全部一致。

mt <- models[["Treat"]]
b  <- coef(mt); se <- sqrt(diag(vcov(mt)))
cat(sprintf("\nTreat 系数 = %.3f (se %.3f)，HR = %.2f，95%% CI (%.2f, %.2f)\n",
            b["treat"], se["treat"], exp(b["treat"]),
            exp(b["treat"] - 1.96 * se["treat"]), exp(b["treat"] + 1.96 * se["treat"])))
S0 <- exp(-exp(b["(Intercept)"]))
cat(sprintf("常数项 = %.3f -> S0(12) = %.2f\n", b["(Intercept)"], S0))
cat(sprintf("12 个月内复发概率：A = %.2f，B = %.2f\n",
            1 - S0, 1 - S0^exp(b["treat"])))

# =============================================================================
# 2. 例 11.2　胃癌：普通 Cox vs 分段 Cox
# =============================================================================
gc <- read.csv("data/gastric.csv")
cat("\n=== 例 11.2：n =", nrow(gc), "，死亡 =", sum(gc$status),
    "，每组", paste(table(gc$treat), collapse = "/"), "===\n")

# 2.1 普通 Cox（书中用 Breslow 处理结，-2logL = 614.946）
f1 <- coxph(Surv(time, status) ~ treat, data = gc, ties = "breslow")
cat(sprintf("普通 Cox：HR = %.2f，P = %.2f，-2logL = %.3f\n",
            exp(coef(f1)), summary(f1)$coefficients[, "Pr(>|z|)"], 2 * f1$loglik[2]))

# 2.2 分段 Cox：四个区间 (0,360], (360,720], (720,1080], (1080,Inf)
gc2 <- survSplit(Surv(time, status) ~ ., data = gc,
                 cut = c(360, 720, 1080), episode = "per")
for (k in 1:4) gc2[[paste0("td", k)]] <- as.integer(gc2$treat == 1 & gc2$per == k)
f2 <- coxph(Surv(tstart, time, status) ~ td1 + td2 + td3 + td4,
            data = gc2, ties = "breslow")
cat(sprintf("分段 Cox：-2logL = %.3f，与普通 Cox 相差 %.2f（3 df，P = %.3f）\n",
            2 * f2$loglik[2], 2 * f2$loglik[2] - 2 * f1$loglik[2],
            pchisq(2 * f2$loglik[2] - 2 * f1$loglik[2], 3, lower.tail = FALSE)))
tab11.3 <- data.frame(
  区间 = c("1–360", "361–720", "721–1080", "1081–"),
  HR = round(exp(coef(f2)), 2),
  lo = round(exp(confint(f2))[, 1], 2),
  hi = round(exp(confint(f2))[, 2], 2)
)
print(tab11.3, row.names = FALSE)
# 书中表 11.3：2.40 (1.25,4.64) / 0.78 (0.34,1.76) / 0.33 (0.07,1.60) / 0.31 (0.08,1.24)

# =============================================================================
# 3. 例 11.3　受限平均生存时间（RMST）与伪值
# =============================================================================
# 3.1 KM 曲线下面积：mu(t0) = ∫_0^{t0} S(u) du，式 (11.4) 前的求和
rmst_km <- function(time, status, tau) {
  s <- summary(survfit(Surv(time, status) ~ 1), censored = TRUE)
  keep <- s$time < tau
  sum(c(1, s$surv[keep]) * diff(c(0, s$time[keep], tau)))
}
tau <- 1826
muA <- rmst_km(gc$time[gc$treat == 0], gc$status[gc$treat == 0], tau)
muB <- rmst_km(gc$time[gc$treat == 1], gc$status[gc$treat == 1], tau)
cat(sprintf("\n=== 例 11.3：RMST(1826) = %.2f（单纯化疗）/ %.2f（联合治疗）===\n", muA, muB))

# 3.2 标准误：Greenwood 型公式（式 (11.4) 下方），A_j 含 (t_r, tau] 尾段
rmst_se <- function(time, status, tau) {
  s <- summary(survfit(Surv(time, status) ~ 1), censored = TRUE)
  tt <- s$time; ss <- s$surv; nn <- s$n.risk; dd <- s$n.event
  keep <- tt < tau
  tt <- tt[keep]; ss <- ss[keep]; nn <- nn[keep]; dd <- dd[keep]
  r <- length(tt)
  A <- sapply(seq_len(r - 1), function(j) {
    mid <- if (j < r) sum(ss[j:(r - 1)] * (tt[(j + 1):r] - tt[j:(r - 1)])) else 0
    mid + ss[r] * (tau - tt[r])
  })
  v <- sum(A^2 * dd[1:(r - 1)] / (nn[1:(r - 1)] * (nn[1:(r - 1)] - dd[1:(r - 1)])))
  sqrt(v)
}
cat(sprintf("Greenwood 型 SE = %.2f / %.2f（书中 74.45 / 94.04）\n",
            rmst_se(gc$time[gc$treat == 0], gc$status[gc$treat == 0], tau),
            rmst_se(gc$time[gc$treat == 1], gc$status[gc$treat == 1], tau)))

# 3.3 伪值（式 11.4）：z_i = n mu_hat - (n-1) mu_hat_{(-i)}
n <- nrow(gc)
mu_all <- rmst_km(gc$time, gc$status, tau)
z <- sapply(seq_len(n), function(i) {
  n * mu_all - (n - 1) * rmst_km(gc$time[-i], gc$status[-i], tau)
})
cat(sprintf("全样本 RMST = %.2f（书中 616.60）\n", mu_all))
cat("伪值：前 6 个 =", paste(round(z[1:6], 1), collapse = ", "), "\n")
cat("删失观测的伪值 =", unique(round(z[gc$status == 0], 3)), "（= 1826）\n")

# 3.4 对数线性模型 + F 检验
m0 <- glm(z ~ 1, family = gaussian(link = "log"))
m1 <- glm(z ~ gc$treat, family = gaussian(link = "log"))
Fstat <- ((deviance(m0) - deviance(m1)) / 1) / (deviance(m1) / 88)
cat(sprintf("对数线性模型：偏差 %.0f -> %.0f，F = %.2f，P = %.2f\n",
            deviance(m0), deviance(m1), Fstat,
            pf(Fstat, 1, 88, lower.tail = FALSE)))
# 书中：28591297 -> 28411380，F = 0.56，P = 0.46

# =============================================================================
# 4. 例 11.4–11.8　肾移植中心：RAFR、Poisson 回归、随机效应
# =============================================================================
k <- read.csv("data/kidney.csv")
overall <- 0.0962                       # 1 - 0.9038，全书统一取 0.096
k$rafr <- k$y / k$e * overall

cat("\n=== 例 11.5 / 表 11.6：RAFR = 观察数/期望数 × 总体失败率 ===\n")
print(data.frame(centre = k$centre, n = k$n, y = k$y, e = k$e,
                 RAFR = round(k$rafr, 4)), row.names = FALSE)

# 4.1 近似区间：log y 近似 N(log mu, 1/mu)
lo <- exp(log(k$y) - 1.96 / sqrt(k$y))
hi <- exp(log(k$y) + 1.96 / sqrt(k$y))
cat("\n--- 表 11.7 近似限（失败数 -> RAFR）---\n")
print(data.frame(centre = k$centre,
                 lo = round(lo / k$e * overall, 3),
                 hi = round(hi / k$e * overall, 3)), row.names = FALSE)

# 4.2 精确限：Gamma 分位点（式 11.9 及其后）
xl <- qgamma(0.025, shape = k$y, rate = 1)
xu <- qgamma(0.975, shape = k$y + 1, rate = 1)
cat("\n--- 表 11.7 精确限 ---\n")
print(data.frame(centre = k$centre,
                 lo = round(xl / k$e * overall, 3),
                 hi = round(xu / k$e * overall, 3)), row.names = FALSE)

# 4.3 对数线性模型（式 11.11）：完全拟合，c_j = log RAFR
m <- glm(y ~ factor(centre) - 1 + offset(log(e / overall)),
         family = poisson, data = k)
b <- coef(m); se <- sqrt(diag(vcov(m)))
cat("\n--- 表 11.8：c_j、se、Wald 区间 ---\n")
print(data.frame(centre = k$centre, c = round(b, 3), se = round(se, 3),
                 RAFR = round(exp(b), 4),
                 lo = round(exp(b - 1.96 * se), 3),
                 hi = round(exp(b + 1.96 * se), 3)), row.names = FALSE)

# 4.4 随机中心效应（式 11.11 之后）：Poisson + N(alpha, sigma_c^2)
if (requireNamespace("lme4", quietly = TRUE)) {
  library(lme4)
  mr <- glmer(y ~ 1 + offset(log(e / overall)) + (1 | centre),
              family = poisson, data = k)
  cat(sprintf("\n--- 表 11.9：alpha = %.3f（exp = %.3f），sigma_c^2 = %.3f ---\n",
              fixef(mr), exp(fixef(mr)), as.numeric(VarCorr(mr))))
  cat("随机效应 RAFR（收缩后）：",
      paste(round(exp(ranef(mr)$centre[, 1] + fixef(mr)), 3), collapse = ", "), "\n")
  # 书中：alpha = -2.341, sigma_c^2 = 0.054,
  #       RAFR = 0.084 0.105 0.104 0.085 0.094 0.079 0.097 0.135
}

# =============================================================================
# 5. 小结：本章三套方法各自回答什么问题
# =============================================================================
cat("\n=== 方法对照 ===\n")
cat("cloglog(11.2)      : 固定时点 tau 的事件概率，协变量效应是 log-hazard ratio\n")
cat("分层 Cox           : 层间基线任意不同，层内 PH；等价于分层 log-rank\n")
cat("分段 Cox (11.3)    : 区间内 PH、区间之间可不同；用 X_j(t) 实现\n")
cat("RMST + 伪值        : 不依赖 PH 的效应概括，单位是\"时间\"\n")
cat("RAFR (11.5/11.7)   : 机构层面的风险校正失败率，Poisson 框架给区间估计\n")
cat("随机机构效应       : 机构数多时的收缩估计，区间更短\n")
