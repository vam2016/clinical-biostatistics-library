# =============================================================================
# 第 8 章　时变变量 —— R 复算脚本
#
# 对应 Collett《Modelling Survival Data in Medical Research》(4th ed.) 第 8 章。
# 全部代码已在本机实际运行（R 4.6.0 / survival 3.8.6 / nlme 3.1）。
#
# 本章用到的三组数据：
#   表 8.2  骨髓移植（St Vincent's，n = 23）          data/bmt.csv
#   表 5.6  卵巢癌（n = 26）                          data/ovarian.csv
#   表 8.4  肝硬化（人工数据，n = 12）                data/cirrhosis.csv
#   表 8.5  肝硬化的纵向 log(bilirubin)              data/cirrhosis_long.csv
#
# 记号约定（与书一致）：
#   x_{ji}(t)  第 j 个变量在第 i 个个体、时刻 t 的取值       式 (8.1)
#   R(t_i)     时刻 t_i 的风险集
#   H~_0(t)    式 (8.3) 的 Nelson–Aalen 型基线累积风险
#   P~_i(t,t+h) 式 (8.5) 的条件生存概率
#
# 时变 Cox 模型在 R 中的标准写法：
#   coxph(Surv(start, stop, status) ~ x, data = 长格式数据)
# 每个个体被拆成若干行 (start, stop]，status 只在最后一行可能为 1。
# =============================================================================

suppressPackageStartupMessages(library(survival))

# ---- 0. 计数过程格式：把宽数据拆成 (start, stop, status) --------------------

## 0.1 表 8.1 的单个患者：白蛋白在 88/172/245/357 天复测
alb <- data.frame(
  start  = c(0, 88, 172, 245, 357),
  stop   = c(88, 172, 245, 357, 379),
  status = c(0, 0, 0, 0, 1),
  albumin = c(3.8, 3.4, 2.9, 3.0, 2.3)
)
cat("=== 表 8.1 计数过程格式 ===\n")
print(alb)
# 与书中表 8.1 完全一致：5 行，(0,88] 用 3.8，(88,172] 用 3.4，……

## 0.2 一般函数：baseline + 一个在 ptime 处切换的 0/1 时变变量
##     若个体在 ptime 之前死亡（precovery = 0），全程取 0。
make_cp <- function(d, switch_time, tvar_name = "plate") {
  out <- vector("list", nrow(d))
  for (i in seq_len(nrow(d))) {
    r <- d[i, ]
    st <- switch_time[i]
    if (is.na(st) || st >= r$time) {
      out[[i]] <- data.frame(
        id = r$patient, start = 0, stop = r$time, status = r$status,
        group = r$group, page = r$page, dage = r$dage,
        plate = 0, row.names = NULL
      )
    } else {
      out[[i]] <- rbind(
        data.frame(id = r$patient, start = 0, stop = st, status = 0,
                   group = r$group, page = r$page, dage = r$dage, plate = 0),
        data.frame(id = r$patient, start = st, stop = r$time, status = r$status,
                   group = r$group, page = r$page, dage = r$dage, plate = 1)
      )
    }
  }
  ans <- do.call(rbind, out)
  names(ans)[names(ans) == "plate"] <- tvar_name
  ans
}

bmt <- read.csv("data/bmt.csv")
bmt$group <- factor(bmt$group, levels = 1:3,
                    labels = c("ALL", "AML low", "AML high"))
bmtL <- make_cp(bmt, bmt$ptime)
cat("\n=== 表 8.2 展开后的行数 ===\n")
cat("原始 23 行 -> 计数过程", nrow(bmtL), "行\n")
# 23 人中有 21 人血小板恢复，各拆成 2 行；患者 7、21 未恢复，各 1 行
# 21*2 + 2 = 44 行

# ---- 1. 例 8.2：骨髓移植 -----------------------------------------------------

cat("\n=== 例 8.2：骨髓移植 ===\n")
n2 <- function(f) -2 * tail(f$loglik, 1)

m0 <- coxph(Surv(start, stop, status) ~ 1, data = bmtL)
cat(sprintf("空模型            -2logL = %.2f（书中 67.13）\n", n2(m0)))

for (v in c("page", "dage")) {
  f <- coxph(as.formula(paste("Surv(start, stop, status) ~", v)), data = bmtL)
  cat(sprintf("%-5s             -2logL = %.2f\n", v, n2(f)))
}
f2 <- coxph(Surv(start, stop, status) ~ page + dage, data = bmtL)
cat(sprintf("page + dage       -2logL = %.2f\n", n2(f2)))
# 患者年龄与供者年龄，单独或联合加入都不显著（书中结论一致）

fP <- coxph(Surv(start, stop, status) ~ plate, data = bmtL)
cat(sprintf("\nPlate(t)          -2logL = %.2f（书中 62.21）\n", n2(fP)))
cat(sprintf("似然比 = %.2f, df = 1, p = %.3f（书中 4.92, p = 0.026）\n",
            n2(m0) - n2(fP), pchisq(n2(m0) - n2(fP), 1, lower.tail = FALSE)))
cat(sprintf("beta = %.3f（书中 -2.696），HR = %.3f（书中 0.067）\n",
            coef(fP), exp(coef(fP))))
cat(sprintf("HR 的 95%% CI = (%.3f, %.3f)（书中 0.006, 0.751）\n",
            exp(coef(fP) - 1.96 * sqrt(vcov(fP))),
            exp(coef(fP) + 1.96 * sqrt(vcov(fP)))))

fPG <- coxph(Surv(start, stop, status) ~ plate + group, data = bmtL)
cat(sprintf("\nPlate(t) + Group  -2logL = %.2f（书中 55.72）\n", n2(fPG)))
cat(sprintf("Group 的似然比 = %.2f, df = 2, p = %.3f（书中 6.49, p = 0.039）\n",
            n2(fP) - n2(fPG), pchisq(n2(fP) - n2(fPG), 2, lower.tail = FALSE)))
cat("以 ALL 为基准的系数（groupAML low, groupAML high）：\n")
print(round(coef(fPG), 4))
## 书中把低危 AML 作为参照组报告：
##   ALL vs 低危 = exp(-(-2.0761)) = 7.97；高危 vs 低危 = exp(0.3894+2.0761) = 11.77
cat(sprintf("ALL vs 低危 AML: HR = %.2f；高危 vs 低危 AML: HR = %.2f\n",
            exp(-coef(fPG)[2]), exp(coef(fPG)[3] - coef(fPG)[2])))
# 书中：ALL 相对低危 7.97，高危相对低危 11.77 —— 与上面一致
# 注：以 ALL 为参照时，低危 AML 的 HR = 0.13，是同一组对比的倒数

## 1.1 表 8.3：基线累积风险与两个生存函数
bh <- basehaz(fPG, centered = FALSE)   # 对应式 (8.3)，Group = ALL、Plate = 0
tq <- c(0, 63, 86, 97, 110, 153, 222, 243, 262, 363, 392, 466, 1279)
H0 <- sapply(tq, function(t) {
  h <- bh$hazard[bh$time <= t]
  if (length(h)) max(h) else 0
})
S0 <- exp(-H0)
S1 <- exp(-H0 * exp(coef(fPG)[1]))     # ALL 且 Plate(t) = 1
cat("\n=== 表 8.3 ===\n")
print(data.frame(t = tq, H0 = round(H0, 4), S0 = round(S0, 4), S1 = round(S1, 4)),
      row.names = FALSE)
# 与书中表 8.3 逐行一致（63 天 0.1953 / 0.8226 / 0.9810 … 1279 天 13.0700 / 0 / 0.2766）

## 1.2 敏感性：删掉患者 7 和 21
bmtL2 <- bmtL[!bmtL$id %in% c(7, 21), ]
m0b <- coxph(Surv(start, stop, status) ~ 1, data = bmtL2)
fPb <- coxph(Surv(start, stop, status) ~ plate, data = bmtL2)
lr <- n2(m0b) - n2(fPb)
cat(sprintf("\n删去患者 7、21：LR = %.3f, p = %.3f（书中 P = 0.755）\n",
            lr, pchisq(lr, 1, lower.tail = FALSE)))
# 结论完全反转：两个在血小板恢复前死亡的患者撑起了整个“血小板恢复”效应

# ---- 2. 例 8.3：卵巢癌，Age 的时变系数 --------------------------------------

cat("\n=== 例 8.3：卵巢癌 ===\n")
ov <- read.csv("data/ovarian.csv")
fa <- coxph(Surv(time, status) ~ age + treat, data = ov)
fb <- coxph(Surv(time, status) ~ age + treat + tt(age), data = ov,
            tt = function(x, t, ...) x * t)
cat(sprintf("Age + Treat        -2logL = %.3f（书中 54.148）\n", n2(fa)))
cat(sprintf("  beta_Age = %.3f, beta_Treat = %.3f\n", coef(fa)[1], coef(fa)[2]))
cat(sprintf("Age + Treat + Tage -2logL = %.3f（书中 53.613）\n", n2(fb)))
cat(sprintf("  beta = (%.3f, %.3f, %.6f)（书中 0.216, -0.664, -0.0002）\n",
            coef(fb)[1], coef(fb)[2], coef(fb)[3]))
cat(sprintf("似然比 = %.3f, p = %.3f（书中 0.53, p = 0.465）\n",
            n2(fa) - n2(fb), pchisq(n2(fa) - n2(fb), 1, lower.tail = FALSE)))
# tt() 是 survival 包处理“显式时间函数”的简便写法；
# 等价的写法是展开成计数过程，令 Tage = age * stop。

# ---- 3. 年龄的线性项在偏似然中抵消 ------------------------------------------

cat("\n=== 8.2.1 节：X(t) = X + t 的抵消 ===\n")
f1 <- coxph(Surv(time, status) ~ age, data = ov)
f2 <- coxph(Surv(time, status) ~ age + tt(age), data = ov,
            tt = function(x, t, ...) x + t)
cat(sprintf("只有基线年龄：      beta = %.6f, logL = %.6f\n", coef(f1)[1], tail(f1$loglik, 1)))
cat(sprintf("基线年龄 + 当前年龄：beta = %.6f, logL = %.6f\n", coef(f2)[1], tail(f2$loglik, 1)))
cat("第二个模型里 (age + t) 的系数为 NA —— 完全共线，偏似然无法识别它。\n")
# 这不是数值问题，是代数恒等式：exp{β(x_l + t_i)} 中的 t_i 对风险集内所有人相同，
# 在 log 分子分母中相消。见讲义 8.2.4。

# ---- 4. 例 8.4：肝硬化，基线 vs 时变 log(bilirubin) -------------------------

cat("\n=== 例 8.4：肝硬化 ===\n")
cd <- read.csv("data/cirrhosis.csv")
cl <- read.csv("data/cirrhosis_long.csv")

cat("\n-- 表 8.6：基线 Lbr --\n")
tab86 <- c(
  null    = n2(coxph(Surv(time, status) ~ 1, data = cd)),
  Age     = n2(coxph(Surv(time, status) ~ age, data = cd)),
  Lbr     = n2(coxph(Surv(time, status) ~ lbr, data = cd)),
  `Age,Lbr` = n2(coxph(Surv(time, status) ~ age + lbr, data = cd))
)
print(round(tab86, 3))
# 25.121 / 22.135 / 21.662 / 18.475 —— 与表 8.6 完全一致

fB <- coxph(Surv(time, status) ~ age + lbr + treat, data = cd)
cat(sprintf("加入 Treat：-2logL = %.3f，减少 %.3f，p = %.3f（书中 5.182, p = 0.023）\n",
            n2(fB), tab86["Age,Lbr"] - n2(fB),
            pchisq(tab86["Age,Lbr"] - n2(fB), 1, lower.tail = FALSE)))
cat(sprintf("beta_Treat = %.3f（书中 -3.052），HR = %.3f（书中 0.047）\n",
            coef(fB)[3], exp(coef(fB)[3])))

## 4.1 把 Lbr 展开成阶梯函数：值在“读数之后”立即改变
##     患者 1：0–47 用 3.2；47–184 用 3.8；184–251 用 4.9；251–281 用 5.0
mk_step <- function(d, long, tvar = "lbrt") {
  out <- vector("list", nrow(d))
  for (i in seq_len(nrow(d))) {
    r <- d[i, ]
    v <- long[long$patient == r$patient, ]
    cuts <- c(0, v$time)
    vals <- c(r$lbr, v$lbr)
    rows <- vector("list", length(cuts))
    for (k in seq_along(cuts)) {
      st <- cuts[k]
      sp <- if (k < length(cuts)) cuts[k + 1] else r$time
      if (sp <= st) { rows[[k]] <- NULL; next }
      rows[[k]] <- data.frame(
        id = r$patient, start = st, stop = sp,
        status = if (k == length(cuts)) r$status else 0,
        treat = r$treat, age = r$age, lbrt = vals[k]
      )
    }
    out[[i]] <- do.call(rbind, rows)
  }
  ans <- do.call(rbind, out)
  names(ans)[names(ans) == "lbrt"] <- tvar
  ans
}
cdL <- mk_step(cd, cl)
cat("\n计数过程行数（12 人）：", nrow(cdL), "\n")
# 52 行：基线 1 行 + 每次随访 1 行，患者 7 最长（5 次随访）

cat("\n-- 表 8.7：时变 Lbrt --\n")
tab87 <- c(
  null     = n2(coxph(Surv(start, stop, status) ~ 1, data = cdL)),
  Age      = n2(coxph(Surv(start, stop, status) ~ age, data = cdL)),
  Lbrt     = n2(coxph(Surv(start, stop, status) ~ lbrt, data = cdL)),
  `Age,Lbrt` = n2(coxph(Surv(start, stop, status) ~ age + lbrt, data = cdL))
)
print(round(tab87, 3))
# 25.121 / 22.135 / 12.050 / 11.145 —— 与表 8.7 完全一致

fT <- coxph(Surv(start, stop, status) ~ lbrt + treat, data = cdL)
cat(sprintf("Lbrt + Treat：-2logL = %.3f，减少 %.3f，p = %.3f（书中 1.374, p = 0.241）\n",
            n2(fT), tab87["Lbrt"] - n2(fT),
            pchisq(tab87["Lbrt"] - n2(fT), 1, lower.tail = FALSE)))
cat(sprintf("beta_Lbrt = %.3f, beta_Treat = %.3f（书中 3.605, -1.479）\n",
            coef(fT)[1], coef(fT)[2]))
cat(sprintf("Lbr 相差 0.1 的 HR = %.3f（书中 1.43）\n", exp(0.1 * coef(fT)[1])))

## 4.2 表 8.8：基线累积风险
bhT <- basehaz(fT, centered = FALSE)
t8 <- c(281, 384, 457, 814, 842, 1071, 1121, 1514)
H8 <- sapply(t8, function(t) max(bhT$hazard[bhT$time <= t]))
cat("\n=== 表 8.8（×10^-6）===\n")
print(data.frame(t = t8, H0 = sprintf("%.3f", H8 * 1e6)), row.names = FALSE)
# 0.009 / 0.012 / 0.541 / 0.908 / 1.577 / 3.318 / 6.007 / 6.053 —— 与表 8.8 一致

## 4.3 表 8.9：条件生存概率 P~(t, t+360)
H0f <- function(t) {
  h <- bhT$hazard[bhT$time <= t]
  if (length(h)) max(h) else 0
}
lbr_at <- function(id, t) {
  v <- cl[cl$patient == id, ]
  tt <- c(0, v$time)
  vv <- c(cd$lbr[cd$patient == id], v$lbr)
  vv[findInterval(t, tt)]
}
ints <- c(0, 360, 720, 1080, 1440)
cond <- function(id, t) {
  lp <- coef(fT)[1] * lbr_at(id, t) + coef(fT)[2] * cd$treat[cd$patient == id]
  exp(-(H0f(t + 360) - H0f(t)) * exp(lp))
}
## 书中表 8.9 与期望死亡数都是用表 8.8 的**四舍五入阶梯值**算的，
## 所以这里同时给出两种口径：精确 H0 与表 8.8 阶梯 H0。
Htab_t <- c(0, 281, 384, 457, 814, 842, 1071, 1121, 1514)
Htab_v <- c(0, 0.009e-6, 0.012e-6, 0.541e-6, 0.908e-6, 1.577e-6,
            3.318e-6, 6.007e-6, 6.053e-6)
Htabf <- function(t) Htab_v[findInterval(t, Htab_t)]
cond_tab <- function(id, t) {
  lp <- coef(fT)[1] * lbr_at(id, t) + coef(fT)[2] * cd$treat[cd$patient == id]
  exp(-(Htabf(t + 360) - Htabf(t)) * exp(lp))
}
tab89 <- sapply(c(1, 7), function(id) sapply(ints, function(t) cond_tab(id, t)))
cat("\n=== 表 8.9 ===\n")
print(data.frame(interval = paste0(ints, "-"),
                 P1 = round(tab89[, 1], 3), P7 = round(tab89[, 2], 3)),
      row.names = FALSE)
# 与书中表 8.9 完全一致：0.999/1.000, 0/0.994, 0/0.969, 0/0.458, 0.045/0.364
# 关键：书中用表 8.8 的阶梯值（1440 处取 6.007e-6，1800 处沿用 6.053e-6），
# 而不是精确的 Nelson–Aalen 值。用精确值时末行为 0.047/0.368。见讲义 8.6.4。

## 4.3b 若用表 8.8 的“四舍五入值 + 阶梯”重算，末行差异消失


## 4.4 期望死亡数 vs 观测死亡数
expd <- sapply(ints, function(t) {
  sum(sapply(1:12, function(id) 1 - cond_tab(id, t)))
})
obsd <- sapply(ints, function(t) {
  sum(cd$status == 1 & cd$time > t & cd$time <= t + 360)
})
cat("\n区间内期望死亡数：", sprintf("%.2f", expd), "\n")
cat("区间内观测死亡数：", obsd, "\n")
# 期望 0.02 2.46 5.63 6.70 3.16；观测 1 2 3 1 1
# 书中为 0.02 2.46 5.64 6.53 3.16。
# 第 1、2、5 个区间完全一致，第 3 个差 0.01；第 4 个区间（1080–1440）
# 我们得到 6.70，书中 6.53，差 0.17。用精确 H0 时该区间为 6.70，
# 用表 8.8 阶梯值仍是 6.70，所以差异不是 H0 口径造成的。
# 可能的来源：该区间 Lbr 的取值时点约定不同（表 8.5 中有些随访点
# 恰在 1080 附近），或书中对该区间的 H0 增量另有处理。
# 我们没有强行凑出 6.53，讲义 8.6.4 如实说明。

# ---- 5. 联合模型：为什么需要随机效应（模拟演示，非书中数据） --------------

cat("\n=== 8.7.1 随机效应收缩（模拟，仅作教学演示）===\n")
suppressPackageStartupMessages(library(nlme))
set.seed(20240501)
n_id <- 60; n_t <- 5
id <- rep(1:n_id, each = n_t)
tt <- rep(seq(0, 8, length.out = n_t), n_id)
u0 <- rep(rnorm(n_id, 0, 55), each = n_t)
u1 <- rep(rnorm(n_id, 0, 7), each = n_t)
y  <- 165 - 1.5 * tt + u0 + u1 * tt + rnorm(n_id * n_t, 0, 32)
sim <- data.frame(id = factor(id), tt = tt, y = y)
mix <- lme(y ~ tt, random = ~ tt | id, data = sim)
print(summary(mix)$tTable)
print(VarCorr(mix))
# 固定效应斜率被拉向总体均值；个体斜率（ranef）比逐人 OLS 更接近 0
ols <- t(sapply(split(sim, sim$id), function(d) coef(lm(y ~ tt, data = d))))
re  <- ranef(mix)
cat(sprintf("OLS 斜率标准差 = %.2f；随机效应斜率标准差 = %.2f\n",
            sd(ols[, 2]), sd(re[, 2])))
# 收缩（shrinkage）：极端斜率被压向总体均值，这是随机效应模型的特征
# 注意：这组模拟数据与书中 heart.valve 数据无关，只用来演示“收缩”这一机制。

# ---- 6. 本章没有复现的部分 ------------------------------------------------
#
# 例 8.5–8.9 与表 8.10、8.11、图 8.6–8.9 使用 joineR 包的 heart.valve 数据
# （256 位主动脉瓣置换患者）。本机没有 joineR / JM / joineRML，也没有该数据集，
# 因此表 8.11 的联合模型结果没有独立复现。讲义中引用这些数字时均注明
# “书中报告”，并把联合模型的似然结构、积分与比较方法讲清楚。
#
# 若要复现，安装 joineR 后：
#   library(joineR); data(heart.valve)
#   jointmodel(...)   # 或 JM 包的 jointModel()
