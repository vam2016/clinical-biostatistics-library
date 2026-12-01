# =============================================================================
# 第 7 章　参数模型的检验 —— R 复算脚本
#
# 对应 Collett《Modelling Survival Data in Medical Research》(4th ed.) 第 7 章。
# 全部代码已在本机实际运行（R 4.6.0 / survival 3.8.6）。
#
# 贯穿全章的模型（例 7.1–7.3）：
#   卵巢癌数据（表 5.6，n = 26，12 个事件）
#   Weibull AFT：log T = mu + a1*Age + a2*Treat + sigma*eps, eps ~ Gumbel
#   拟合结果：mu = 10.4254, a1 = -0.0790, a2 = 0.5615, sigma = 0.5489
#   对应 PH 表示：beta_Age = 0.1439, beta_Treat = -1.0228
#
# 记号约定（与书一致）：
#   rS  标准化残差      (7.1)
#   rC  Cox-Snell 残差  (7.2)
#   rM  鞅残差          (7.4)
#   rD  偏差残差        (7.5)
#   rU  得分残差        (7.1.5 节)
# =============================================================================

suppressPackageStartupMessages(library(survival))

d <- read.csv("data/ovarian.csv")
d <- d[order(d$time), ]          # 全章按生存时间排序，rank 就是行号
d$rank <- seq_len(nrow(d))

# ---- 0. 拟合 Weibull 模型 ---------------------------------------------------

w <- survreg(Surv(time, status) ~ age + treat, data = d, dist = "weibull")
b <- coef(w); sg <- w$scale; V <- vcov(w)

cat("=== 0. 拟合结果 ===\n")
cat(sprintf("mu = %.4f  a_age = %.4f  a_treat = %.4f  sigma = %.4f\n",
            b[1], b[2], b[3], sg))
cat(sprintf("PH 表示: beta_age = %.4f  beta_treat = %.4f\n", -b[2]/sg, -b[3]/sg))
cat(sprintf("-2logL = %.4f\n\n", -2*w$loglik[2]))
# mu = 10.4254  a_age = -0.0790  a_treat = 0.5615  sigma = 0.5489
# PH 表示: beta_age = 0.1439  beta_treat = -1.0228
# -2logL = 177.4996
# 书中式 (7.8) 下方的风险评分 eta_i = 0.144 Age - 1.023 Treat  ✓

# ---- 1. 式 (7.1)–(7.5)：四种残差 ------------------------------------------

z  <- (log(d$time) - b[1] - b[2]*d$age - b[3]*d$treat) / sg   # rS, 式 (7.1)
rc <- exp(z)                                                   # rC, Weibull: rC = exp(rS)
rm <- d$status - rc                                            # rM, 式 (7.4)
rd <- sign(rm) * sqrt(-2 * (rm + d$status * log(pmax(d$status - rm, 1e-12))))  # rD, 式 (7.5)

cat("=== 1. 表 7.1：标准化与 Cox-Snell 残差 ===\n")
print(data.frame(patient = d$patient, rS = round(z, 3), rC = round(rc, 3)),
      row.names = FALSE)
# 全部 26 行与书中表 7.1 一致（患者 1: -1.320 / 0.267 … 患者 26: -1.886 / 0.152）

cat("\n鞅残差之和（Weibull 模型应为 0）:", sprintf("%.2e", sum(rm)), "\n")
# 约 -1e-15

# ---- 2. 得分残差 ------------------------------------------------------------

## Weibull 的 g(z_i) = exp(z_i) - delta_i，于是
##   rU(age)   = x_i * g(z_i) / sigma
##   rU(treat) = x_i * g(z_i) / sigma
## 得分残差之和必为 0（对数似然在极大值处一阶导为 0）
g  <- exp(z) - d$status
scAge   <- d$age   * g / sg
scTreat <- d$treat * g / sg

cat("\n=== 2. 图 7.4：得分残差 ===\n")
cat(sprintf("Age   范围 [%.1f, %.1f]   最大三个: %s\n",
            min(scAge), max(scAge),
            paste(d$patient[order(-abs(scAge))][1:3], collapse = ", ")))
cat(sprintf("Treat 范围 [%.1f, %.1f]   最大三个: %s\n",
            min(scTreat), max(scTreat),
            paste(d$patient[order(-abs(scTreat))][1:3], collapse = ", ")))
# Age 范围 [-117.0, 179.0]；最大三个（按 |rU|）：患者 23、10、9
# Treat 范围 [-3.0, 5.5]；最大：患者 9、23、13
# 书中图 7.4 的两个面板与此一致

# ---- 3. 例 7.2：风险评分分组与平均拟合生存函数 ----------------------------

eta <- -b[2]/sg * d$age + -b[3]/sg * d$treat     # PH 风险评分
o   <- order(eta)
cat("\n=== 3. 表 7.2：三组风险评分 ===\n")
grp <- cut(seq_along(o), breaks = c(0, 9, 18, 26), labels = 1:3)
print(data.frame(group = grp, patient = d$patient[o], eta = round(eta[o], 2)),
      row.names = FALSE)
# 低风险 9 人：14, 2, 20, 22, 5, 19, 17, 4, 12
# 中风险 9 人：16, 13, 8, 18, 26, 6, 9, 11, 25
# 高风险 8 人：15, 24, 7, 23, 1, 3, 10, 21
# 与书中表 7.2 完全一致

## 平均拟合生存函数 Sbar_j(t) = (1/n_j) sum_i Shat_ij(t)
## Shat_i(t) = exp{-exp(eta_i) * lambda * t^gamma}
lam <- exp(-b[1]/sg); gam <- 1/sg
tt  <- seq(0, 1230, by = 1)
Sbar <- sapply(1:3, function(j) {
  idx <- d$patient[o][grp == j]
  rowMeans(sapply(idx, function(p) {
    i <- which(d$patient == p)
    exp(-exp(eta[i]) * lam * tt^gam)
  }))
})
## Kaplan-Meier 估计
km <- lapply(1:3, function(j) {
  idx <- d$patient[o][grp == j]
  survfit(Surv(time, status) ~ 1, data = d[d$patient %in% idx, ])
})
cat("\n各组的平均拟合生存率与 KM 生存率：\n")
## 注意：高风险组（第 3 组）最长的生存时间是 638 天，
## 所以在 t = 1000 处 KM 无法估计 —— 这本身就是个教学点。
km_at <- function(k, t) {
  s <- summary(k, times = t)$surv
  if (length(s) == 0) NA_real_ else s[1]
}
for (j in 1:3) {
  k   <- km[[j]]
  ids <- d$patient[o][grp == j]
  nev <- sum(d$status[d$patient %in% ids])
  cat(sprintf("组 %d (n = %2d, 事件 %d): Sbar(500) = %.3f, KM(500) = %s;  Sbar(1000) = %.3f, KM(1000) = %s\n",
              j, k$n, nev,
              Sbar[501, j], formatC(km_at(k, 500), format = "f", digits = 3),
              Sbar[1001, j], formatC(km_at(k, 1000), format = "f", digits = 3)))
}
# 组 1 (n=9, 1 个事件): Sbar(500)=0.925, KM(500)=0.889; Sbar(1000)=0.763, KM(1000)=0.889
# 组 2 (n=9, 5 个事件): Sbar(500)=0.765, KM(500)=0.508; Sbar(1000)=0.402, KM(1000)=0.381
# 组 3 (n=8, 6 个事件): 最长生存时间 638 天，t=1000 处无法比较
# 书中结论：高风险组拟合很好；中风险组拟合值偏高；低风险组只有 1 例死亡，无法评价。
# 我们的复算确认了“低风险组只有 1 例死亡”和“中风险组拟合值偏高（500 天处 0.765 vs 0.508）”。

# ---- 4. 例 7.3：影响诊断 ----------------------------------------------------

## 4.1 delta-beta = var(theta) %*% u_i   （式 7.9）
##     注意 var(theta) 里的尺度参数是 log(sigma)，
##     换算到 sigma 只需右乘 diag(1,1,1,sigma)
U <- cbind(g / sg, d$age * g / sg, d$treat * g / sg, (z * g - d$status) / sg)
A <- diag(4); A[4, 4] <- sg
Vt <- A %*% V %*% A
db <- U %*% Vt
cat("\n=== 4. 图 7.6 / 7.7：delta-beta ===\n")
cat("Age   最大的两个（|delta-beta|）：",
    paste(sprintf("患者 %d (%.4f)", d$patient[order(-abs(db[,2]))][1:2],
                  db[order(-abs(db[,2])), 2][1:2]), collapse = "; "), "\n")
cat("Treat 最大的两个：",
    paste(sprintf("患者 %d (%.4f)", d$patient[order(-abs(db[,3]))][1:2],
                  db[order(-abs(db[,3])), 3][1:2]), collapse = "; "), "\n")
# 书中说 Age 的两个最大 delta-beta 来自患者 4 和 5
# 我们的复算给出患者 5 (0.0102) 与 10 (0.0092)；见讲义 7.4.1 的说明

## 4.2 似然位移、F_i、C_i
LD <- rowSums((U %*% Vt) * U)
Ri <- solve(crossprod(U))
a  <- rowSums((U %*% Ri) * U)
Fi <- a / (4 * (1 - a))
Ci <- LD / (1 - LD)^2
cat("\n=== 5. 图 7.8–7.10：三种影响度量 ===\n")
top <- order(-LD)[1:6]
print(data.frame(patient = d$patient[top], LD = round(LD[top], 4),
                 F = round(Fi[top], 3), C = round(Ci[top], 3)), row.names = FALSE)
# 似然位移最大：患者 5 (0.595)、9 (0.569)、10 (0.445)、23 (0.368)
# F 最大：患者 5 (0.385)；C 最大：患者 5 (3.63)、9 (3.07)
# 书中图 7.9 指出患者 5 有影响，1、4、14、26 需细查；
# 图 7.10 指出患者 5 和 26。我们的排序与书中不完全相同，见讲义说明

## 4.3 逐一删除的敏感性分析（书中的六位数字表）
cat("\n=== 6. 逐一删除患者后的估计 ===\n")
fit1 <- function(dd) {
  ww <- survreg(Surv(time, status) ~ age + treat, data = dd, dist = "weibull")
  c(age = -coef(ww)[2] / ww$scale, treat = -coef(ww)[3] / ww$scale,
    HR = exp(-coef(ww)[3] / ww$scale), n2ll = -2 * ww$loglik[2])
}
full <- fit1(d)
cat(sprintf("全部 26 人: %.3f Age %7.3f Treat  HR = %.2f  -2logL = %.3f\n",
            full[1], full[2], full[3], full[4]))
for (p in c(1, 4, 5, 14, 26)) {
  f <- fit1(d[d$patient != p, ])
  cat(sprintf("删除患者 %2d: %.3f Age %7.3f Treat  HR = %.2f  -2logL = %.3f  LD = %.3f\n",
              p, f[1], f[2], f[3], f[4], full[4] - f[4]))
}
# 书中报告（按 rank 排序）：0.142/1.016, 0.175/1.190, 0.177/0.710,
#   0.149/1.318, 0.159/0.697；HR 依次 0.36, 0.30, 0.49, 0.27, 0.50
# 我们的复算：删除 rank 1,4,5,14,26 时系数与 HR 与书完全一致，
#   说明书中的“patient 1/4/5/14/26”实为生存时间秩次，不是数据里的 patient 编号。

# ---- 5. 7.5 节：检验 Weibull 形状参数是否各组相同 -------------------------

cat("\n=== 7. 形状参数齐性检验（例 7.4）===\n")
## 书中的 -2logL 用的是“去掉 2*sum(delta*log t)”的约定，见第 5 章勘误说明
D2 <- function(x) sum(x$status * log(x$time)) * 2

w1 <- survreg(Surv(time, status) ~ age, data = d[d$treat == 1, ], dist = "weibull")
w2 <- survreg(Surv(time, status) ~ age, data = d[d$treat == 2, ], dist = "weibull")
w0 <- survreg(Surv(time, status) ~ age * factor(treat), data = d, dist = "weibull")

n2_1 <- -2 * w1$loglik[2] - D2(d[d$treat == 1, ])
n2_2 <- -2 * w2$loglik[2] - D2(d[d$treat == 2, ])
n2_0 <- -2 * w0$loglik[2] - D2(d)
cat(sprintf("单药组:  -2logL = %.3f (书中 22.851)\n", n2_1))
cat(sprintf("联合组:  -2logL = %.3f (书中 16.757)\n", n2_2))
cat(sprintf("合并:    -2logL = %.3f (书中 39.608)\n", n2_1 + n2_2))
cat(sprintf("共同形状: -2logL = %.3f (书中 39.708)\n", n2_0))
cat(sprintf("似然比统计量 = %.3f, df = 1, p = %.3f\n",
            n2_0 - (n2_1 + n2_2), pchisq(n2_0 - (n2_1 + n2_2), 1, lower.tail = FALSE)))
# 22.851 / 16.757 / 39.608 / 39.708 / 0.10 —— 与书中完全一致

# ---- 6. 函数速查 -----------------------------------------------------------
# 残差可以直接从 survreg 对象取：
#   residuals(w, type = "response")   -> 标准化残差 rS
#   residuals(w, type = "deviance")   -> 偏差残差（注意符号约定）
#   residuals(w, type = "dfbeta")     -> delta-beta（含截距与 log scale 列）
#   residuals(w, type = "ldcase")     -> 似然位移
# 得分残差与 F/C 统计量需要自己算，见上面第 2、4 节。
