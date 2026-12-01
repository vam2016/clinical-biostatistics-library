# ------------------------------------------------------------------------
# 《Modelling Survival Data in Medical Research》(4th ed.) 第 4 章
# Cox 模型的检验：残差、影响点与比例风险
#
# 运行环境：R 4.6.0，survival 3.8.6
#   install.packages(c("survival", "survminer"))   # survminer 仅用于画图，可选
#
# 本脚本按讲义的顺序组织，每一节对应讲义中的一节。
# 全部数值都已实际运行，并与书中表 4.2–4.5、例 4.1–4.12 逐项核对。
#
# 数据来源：书中的表 4.1（透析患者导管拔除时间）与表 1.3（骨髓瘤），
# 已整理为 data/dialysis.csv 与 data/myeloma.csv（由 PDF 逐行核对）。
# ------------------------------------------------------------------------

library(survival)

# ========================================================================
# 0. 数据
# ========================================================================

# --- 表 4.1：13 名透析患者（data/dialysis.csv）-------------------------
# time   = 导管拔除（或删失）时间，天
# status = 1 事件，0 删失（只有 6 号患者删失）
# age    = 年龄
# sex    = 1 男，2 女
dialysis <- read.csv("data/dialysis.csv")

# --- 表 1.3：48 名多发性骨髓瘤患者（data/myeloma.csv）-----------------
# 本章只用到 hb 与 bun
myeloma <- read.csv("data/myeloma.csv")


# ========================================================================
# 1. 拟合 Cox 模型
# ========================================================================

fit <- coxph(Surv(time, status) ~ age + sex, data = dialysis,
             ties = "breslow")
summary(fit)
# 期望：beta = 0.0304, -2.7108；se = 0.0262, 1.0959；-2 log L = 34.468

-2 * fit$loglik[2]          # 34.468
exp(coef(fit))              # 1.0309, 0.0665
exp(confint(fit))           # 95% CI

# 风险评分（线性组件）
dialysis$eta <- predict(fit, type = "lp")
# 等价于 0.0304 * age - 2.7108 * sex

# 基线累积风险：书中明确用 Nelson-Aalen 型（Breslow）估计
H0 <- basehaz(fit, centered = FALSE)
# basehaz() 默认给出 exp(beta'x) 在均值处的基线；centered = FALSE 给出 H0(t)

# ========================================================================
# 2. 六种残差（对应讲义 4.1）
# ========================================================================

# survival 包的 resid() 对 coxph 对象支持：
#   type = "martingale"  -> 鞅残差 r_Mi = delta_i - r_Ci
#   type = "deviance"    -> 偏差残差 r_Di
#   type = "schoenfeld"  -> Schoenfeld 残差（每个协变量一列，只对事件有值）
#   type = "score"       -> 得分残差（每个协变量一列）
#   type = "dfbeta"      -> 近似 delta-beta
#   type = "dfbetas"     -> 标准化 delta-beta
#   type = "scaledsch"   -> 缩放 Schoenfeld 残差
# Cox-Snell 残差没有直接的类型，要自己算。

rM <- resid(fit, type = "martingale")
rD <- resid(fit, type = "deviance")
rS <- resid(fit, type = "schoenfeld")   # 只含事件行
rU <- resid(fit, type = "score")

# --- Cox-Snell 残差：r_Ci = exp(beta'x_i) * H0(t_i) ----------------------
# 用 Breslow 基线（与书中一致）
H0fun <- approxfun(H0$time, H0$hazard, method = "constant", f = 0,
                   rule = 2, yleft = 0)
# 注意：predict(fit, type = "lp") 默认把线性组件中心化（减去均值），
# 算 Cox-Snell 残差必须用未中心化的 exp(beta'x)，即 reference = "zero"。
rC <- exp(predict(fit, type = "lp", reference = "zero")) * H0fun(dialysis$time)

# 修正版
rC1 <- rC + (1 - dialysis$status)          # 删失加 1，式 (4.3)/(4.4)
rC2 <- rC + (1 - dialysis$status) * log(2) # 删失加 0.693，式 (4.5)

# resid(type = "schoenfeld") 只返回 d 行（事件行），按事件时间排序，
# 不带患者编号；要放回表 4.2 必须先按事件顺序对回 id。
ev_order <- order(dialysis$time[dialysis$status == 1])
ev_id <- dialysis$id[dialysis$status == 1][ev_order]
rS_ev <- rS[ev_order, , drop = FALSE]

# 缩放 Schoenfeld 残差：书中定义是 r*_S = d * var(beta) %*% r_S（式 4.18 前）。
# 注意 survival 包的 resid(type = "scaledsch") 用的是另一种缩放
# （d * V %*% rS 再乘一个与时间有关的因子），与书中的表 4.2 对不上，
# 所以这里按书中定义自己算。
Vfit <- vcov(fit)
dN <- sum(dialysis$status)
rSs_book <- dN * (Vfit %*% t(rS_ev))   # p x d，转置后每行一个事件
rSs_book <- t(rSs_book)

rS1 <- rS2 <- rSs1 <- rSs2 <- rep(NA_real_, nrow(dialysis))
rS1[ev_id]  <- rS_ev[, 1]
rS2[ev_id]  <- rS_ev[, 2]
rSs1[ev_id] <- rSs_book[, 1]
rSs2[ev_id] <- rSs_book[, 2]

resid_tab <- data.frame(
  id = dialysis$id,
  rC = round(rC, 3),
  rM = round(rM, 3),
  rD = round(rD, 3),
  rS1 = round(rS1, 3),
  rS2 = round(rS2, 3),
  rSs1 = round(rSs1, 3),
  rSs2 = round(rSs2, 3),
  rU1 = round(rU[, 1], 3),
  rU2 = round(rU[, 2], 3)
)
print(resid_tab)
# 应与书中表 4.2 逐位一致

# 结构性检查
sum(rM)                 # 0
colSums(rU)             # 0, 0
colSums(rS, na.rm = TRUE)  # 0, 0
sum(rD)                 # 2.772（不为 0，正常）

# 6 号患者的两种修正残差
round(rC1[6], 3)        # 1.265
round(rC2[6], 3)        # 0.958

# 为什么 Sex 的 Schoenfeld 残差有一串 0？
subset(dialysis, time > 30)$sex   # 全是 2
# 30 天后风险集里没有男性，a_hat = x = 2，残差为 0


# ========================================================================
# 3. Cox-Snell 累积风险图（讲义 4.2.1，例 4.2）
# ========================================================================

km_r <- survfit(Surv(rC, dialysis$status) ~ 1)
# 注意：这里把 rC 当作"时间"，原 status 当作"事件指示"

H_r <- -log(km_r$surv)
# 只保留事件行：删失（6 号，rC = 0.265）不产生 S/H 的台阶，
# survfit 会在删失时刻重复上一行的 S，书中表 4.3 把这一行记为 "—"。
is_event <- km_r$n.event > 0
tab43 <- data.frame(
  rC = round(km_r$time[is_event], 3),
  S  = round(km_r$surv[is_event], 4),
  H  = round(ifelse(is.finite(H_r[is_event]), H_r[is_event], NA), 3)
)
print(tab43)
# 与书中表 4.3 对照

plot(km_r$time[is_event], H_r[is_event], type = "s",
     xlim = c(0, 2.4), ylim = c(0, 2.4),
     xlab = expression(r[Ci]), ylab = expression(hat(H)(r[Ci])),
     main = "Cox-Snell cumulative hazard plot")
abline(0, 1, lty = 2, col = "grey40")

# 空模型也会落在 y = x 上——这不是"拟合好"，是同义反复
fit0 <- coxph(Surv(time, status) ~ 1, data = dialysis, ties = "breslow")
rC0 <- exp(predict(fit0, type = "lp")) * H0fun(dialysis$time)
km0 <- survfit(Surv(rC0, dialysis$status) ~ 1)
lines(km0$time, -log(km0$surv), type = "s", col = "tomato")


# ========================================================================
# 4. 偏差残差对风险评分（讲义 4.2.2，例 4.3）
# ========================================================================

plot(predict(fit, type = "lp"), rD,
     xlab = "Risk score", ylab = "Deviance residual",
     pch = 19, col = ifelse(abs(rD) > 1.5, "tomato", "steelblue"))
text(predict(fit, type = "lp"), rD, labels = dialysis$id,
     pos = 3, cex = 0.7, col = "grey40")
abline(h = 0, lty = 2, col = "grey40")


# ========================================================================
# 5. 检查协变量的函数形式（讲义 4.2.3，例 4.4、4.5）
# ========================================================================
# 做法：空模型的鞅残差对协变量作图，加 LOWESS。
# 直线 -> 线性项够用；弯曲 -> 需要变换。

fit_m0 <- coxph(Surv(time, status) ~ 1, data = myeloma, ties = "breslow")
rM0 <- resid(fit_m0, type = "martingale")

# Hb
plot(myeloma$hb, rM0, pch = 19, col = "grey30",
     xlab = "Hb", ylab = "Martingale residual (null model)")
lines(lowess(myeloma$hb, rM0, f = 0.8), col = "tomato", lwd = 2)

# Bun
plot(myeloma$bun, rM0, pch = 19, col = "grey30",
     xlab = "Bun", ylab = "Martingale residual (null model)")
lines(lowess(myeloma$bun, rM0, f = 0.8), col = "tomato", lwd = 2)

# log Bun
plot(log(myeloma$bun), rM0, pch = 19, col = "grey30",
     xlab = "log Bun", ylab = "Martingale residual (null model)")
lines(lowess(log(myeloma$bun), rM0, f = 0.8), col = "tomato", lwd = 2)

# 三种尺度的模型比较（例 4.5 的结论）
# coxph() 的默认结处理是 Efron，全书用的是 Breslow，三个模型都要显式写
m_hb_bun   <- coxph(Surv(time, status) ~ hb + bun, data = myeloma,
                    ties = "breslow")
m_hb_logb  <- coxph(Surv(time, status) ~ hb + log(bun), data = myeloma,
                    ties = "breslow")
m_hb_logb2 <- coxph(Surv(time, status) ~ hb + log(bun) + I(log(bun)^2),
                    data = myeloma, ties = "breslow")
c(`Hb + Bun` = -2 * m_hb_bun$loglik[2],
  `Hb + logBun` = -2 * m_hb_logb$loglik[2],
  `Hb + logBun + logBun^2` = -2 * m_hb_logb2$loglik[2])
# 202.938, 208.175, 201.458
# 二次项显著，但总量只比原始尺度小 1.48 —— 实用上可忽略，仍用原始尺度

# 透析数据的 Age（例 4.4）
rM0_d <- resid(coxph(Surv(time, status) ~ 1, data = dialysis,
                     ties = "breslow"), type = "martingale")
plot(dialysis$age, rM0_d, pch = 19, xlab = "Age", ylab = "Martingale residual (null model)")
lines(lowess(dialysis$age, rM0_d, f = 0.8), col = "tomato", lwd = 2)


# ========================================================================
# 6. 强影响观测（讲义 4.3，例 4.6–4.8）
# ========================================================================

# --- delta-beta --------------------------------------------------------
db  <- resid(fit, type = "dfbeta")    # 近似 delta-beta（未标准化）
dbs <- resid(fit, type = "dfbetas")   # 标准化

tab_db <- data.frame(
  id = dialysis$id,
  db_age = round(db[, 1], 4),
  db_sex = round(db[, 2], 4)
)
print(tab_db)
# Age: 0.0020 0.0004 -0.0011 -0.0119 0.0049 ... 0.0122
# Sex: -0.1977 0.5433 0.0741 0.5943 ... -0.3157

# 近似 vs 真实删除（例 4.6）
real_change <- function(dat, id_out, covs = c("age", "sex")) {
  f1 <- coxph(as.formula(paste("Surv(time, status) ~",
                               paste(covs, collapse = " + "))),
              data = dat, ties = "breslow")
  f2 <- coxph(as.formula(paste("Surv(time, status) ~",
                               paste(covs, collapse = " + "))),
              data = dat[dat$id != id_out, ], ties = "breslow")
  f1$coefficients - f2$coefficients
}
for (k in c(2, 4, 13)) {
  cat("剔除", k, "号：", round(real_change(dialysis, k), 4), "\n")
}
# 2 号: -0.0007  0.8196
# 4 号: -0.0143  0.8184
# 13 号: 0.0195 -0.4771
# 与近似值比较：Sex 的近似系统性偏小约 0.276（2 号）

# --- 似然位移 LD_i（式 4.15）------------------------------------------
# LD_i = r_Ui' var(beta) r_Ui
V <- vcov(fit)
LD <- apply(rU, 1, function(r) as.numeric(t(r) %*% V %*% r))
round(LD, 3)
# 0.033 0.339 0.005 0.338 0.050 0.019 0.136 0.027 0.133 0.035 0.061 0.043 0.219

# --- B = U V U' 的最大特征向量（式 4.16）-------------------------------
B <- rU %*% V %*% t(rU)
eig <- eigen(B, symmetric = TRUE)
lmax <- abs(eig$vectors[, 1])
# 特征值方向不确定，取绝对值
round(lmax, 3)
# 0.161 0.309 0.068 0.621 0.104 0.058 0.291 0.054 0.124 0.193 0.264 0.224 0.464

sum(lmax^2)             # 1.000
sum(lmax[c(2, 4, 13)]^2)  # 0.696 ~ 0.70

plot(rank(dialysis$time), LD, pch = 19, xlab = "Rank of survival time", ylab = "LD_i")
plot(rank(dialysis$time), lmax, pch = 19,
     xlab = "Rank of survival time", ylab = "|l_max|_i")

# --- 删除拟合：线性组件（例 4.7）--------------------------------------
for (k in c(2, 4, 13)) {
  fk <- coxph(Surv(time, status) ~ age + sex, data = dialysis[dialysis$id != k, ],
              ties = "breslow")
  cat("剔除", k, "号：", round(fk$coefficients, 4), "\n")
}
# 2 号:  0.0311 -3.5304
# 4 号:  0.0447 -3.5292
# 13 号: 0.0109 -2.2337

# --- 风险比的变化（例 4.8 的讨论）-------------------------------------
# 50 岁 vs 40 岁
for (k in c(0, 2, 4, 13)) {
  d <- if (k == 0) dialysis else dialysis[dialysis$id != k, ]
  fk <- coxph(Surv(time, status) ~ age + sex, data = d, ties = "breslow")
  cat(sprintf("剔除 %2d 号：Age HR(10y) = %.3f，Sex HR(男/女) = %.3f\n",
              k, exp(10 * fk$coefficients["age"]),
              exp(-fk$coefficients["sex"])))
}
# 全数据 1.355 / 15.041；剔除 2 号 1.365 / 34.138；
# 剔除 4 号 1.564 / 34.097；剔除 13 号 1.115 / 9.334

# 剔除 13 号后 Sex 的置信区间：注意方向
f13 <- coxph(Surv(time, status) ~ age + sex,
             data = dialysis[dialysis$id != 13, ], ties = "breslow")
b <- coef(f13)["sex"]; s <- sqrt(vcov(f13)["sex", "sex"])
exp(c(b - 1.96 * s, b + 1.96 * s))     # 0.0121  0.9521  （女/男）
exp(c(-b - 1.96 * s, -b + 1.96 * s))   # 1.0503 82.9518  （男/女）
# 书中把两个方向的端点拼成了 "0.012 到 82.96"，英文原版第 154 页同样如此。

# --- 骨髓瘤：delta-beta 与 lmax（例 4.8）------------------------------
fit_my <- coxph(Surv(time, status) ~ hb + bun, data = myeloma, ties = "breslow")
db_my <- resid(fit_my, type = "dfbeta")
V_my <- vcov(fit_my)
rU_my <- resid(fit_my, type = "score")
LD_my <- apply(rU_my, 1, function(r) as.numeric(t(r) %*% V_my %*% r))
B_my <- rU_my %*% V_my %*% t(rU_my)
lmax_my <- abs(eigen(B_my, symmetric = TRUE)$vectors[, 1])

cbind(id = myeloma$id, round(db_my, 4))[order(-abs(db_my[, 2])), ][1:5, ]
# Bun 的 delta-beta：38 号 (-0.00197)、32 号 (+0.00125)
cbind(id = myeloma$id, lmax = round(lmax_my, 3))[order(-lmax_my), ][1:5, ]
# 13 号最大

# 删除拟合
for (k in c(13, 32, 38)) {
  fk <- coxph(Surv(time, status) ~ hb + bun,
              data = myeloma[myeloma$id != k, ], ties = "breslow")
  cat("剔除", k, "号：", round(fk$coefficients, 4), "\n")
}
# 13 号: -0.1571  0.0186
# 32 号: -0.1329  0.0167
# 38 号: -0.1177  0.0208


# ========================================================================
# 7. 比例风险：对数累积风险图（讲义 4.4.1，例 4.9）
# ========================================================================

myeloma$hbg <- cut(myeloma$hb,
                   breaks = c(-Inf, 7, 10, 13, Inf),
                   labels = c("<=7", "7-10", "10-13", ">13"),
                   right = TRUE)
km_hb <- survfit(Surv(time, status) ~ hbg, data = myeloma)

plot(km_hb, fun = "cumhaz", log = "xy",
     xlab = "log t", ylab = "log H(t)",
     main = "Log-cumulative hazard plot by Hb")
# log = "xy" 把两轴都取对数，等价于 log H 对 log t
# 曲线平行 -> 比例风险

# 或者手工算，控制得更细
for (g in levels(myeloma$hbg)) {
  sub <- myeloma[myeloma$hbg == g, ]
  kmg <- survfit(Surv(time, status) ~ 1, data = sub)
  lines(log(kmg$time), log(-log(kmg$surv)), type = "s")
}


# ========================================================================
# 8. 比例风险：Schoenfeld 残差与 GT 检验（讲义 4.4.2–4.4.3）
# ========================================================================

# --- 缩放 Schoenfeld 残差图 -------------------------------------------
# cox.zph() 直接给出图；也可以用 resid(type="scaledsch") 自己画
zph <- cox.zph(fit, transform = "km")   # km 是默认
print(zph)
plot(zph)

# 手工画：缩放 Schoenfeld 残差对事件时间（用上面按书中定义算的 rSs_book）
tt <- sort(dialysis$time[dialysis$status == 1])
rSs_ev <- rSs_book
for (j in 1:2) {
  plot(tt, rSs_ev[, j], pch = 19,
       xlab = "Event time", ylab = paste("Scaled Schoenfeld residual", j))
  lines(lowess(tt, rSs_ev[, j], f = 0.85), col = "tomato", lwd = 2)
  abline(h = 0, lty = 2, col = "grey40")
}

# --- 书中式 (4.19)/(4.20) 的 GT 检验 ----------------------------------
# 注意：这不是 cox.zph 的算法，见下面的对照。
gt_book <- function(fit, dat, transform = c("identity", "log", "rank", "km")) {
  transform <- match.arg(transform)
  status <- dat$status
  # resid(type = "schoenfeld") 只含事件行，且按事件时间升序排列；
  # 事件时间向量必须按同样的顺序取，否则残差与时间对不上。
  ev_time <- sort(dat$time[status == 1])
  rS <- resid(fit, type = "schoenfeld")
  V  <- vcov(fit)
  d  <- length(ev_time)

  tau <- switch(transform,
    identity = ev_time,
    log      = log(ev_time),
    rank     = rank(ev_time),
    km       = {
      km <- survfit(Surv(dat$time, status) ~ 1)
      # 1 - S(t^-)：严格小于 t 的最后一个生存概率
      sapply(ev_time, function(t) {
        idx <- which(km$time < t)
        if (!length(idx)) 0 else 1 - km$surv[max(idx)]
      })
    })
  u  <- tau - mean(tau)
  ss <- sum(u^2)

  # 式 (4.19)：chi_j = d * (sum u * r_Sj)^2 / (V_jj * ss)
  # （书中分子用 r*_S = d V r_S，与分母的 d 约掉，等价于本式）
  per <- sapply(seq_len(ncol(rS)), function(j) {
    # 分子是 sum_i u_i * (V r_S)_ji，不是 sum_i u_i * r_Sji
    vrs <- as.numeric(V[j, ] %*% t(rS))
    num <- sum(u * vrs)
    d * num^2 / (V[j, j] * ss)
  })
  # 式 (4.20)：w = S' u，统计量 = w' V w / (ss / d)
  w <- as.numeric(crossprod(rS, u))
  glob <- as.numeric(t(w) %*% V %*% w) / (ss / d)

  list(per = per, global = glob,
       df = c(rep(1, ncol(rS)), ncol(rS)))
}

for (tr in c("identity", "log", "rank", "km")) {
  g <- gt_book(fit, dialysis, tr)
  cat(sprintf("%-9s Age=%.3f Sex=%.3f 全局=%.3f\n",
              tr, g$per[1], g$per[2], g$global))
}
# identity 0.811 0.224 0.811   <- 与书中例 4.11 一致
# log      0.445 0.174 0.454
# rank     0.460 0.293 0.514
# km       0.524 0.302 0.571

# --- R 的 cox.zph：不同构造，不同数值 --------------------------------
for (tr in c("identity", "log", "rank", "km")) {
  z <- cox.zph(fit, transform = tr)
  cat(sprintf("cox.zph %-9s Age=%.3f Sex=%.3f 全局=%.3f\n",
              tr, z$table[1, 1], z$table[2, 1], z$table[3, 1]))
}
# identity 2.139 0.388 2.355
# log      0.549 0.096 0.659
# rank     0.499 0.343 0.919
# km       0.650 0.343 1.125
# 两套数都对，只是问的问题略有不同；报告时要写清用的是哪一种。


# ========================================================================
# 9. 时变变量（讲义 4.4.4，例 4.12）
# ========================================================================
# 关键：不能直接用观测生存时间构造 X * time。
# 必须把数据展开成计数过程格式 (tstart, tstop]，每段用该段的 tstop。

cuts <- sort(unique(dialysis$time[dialysis$time < max(dialysis$time)]))
sp <- survSplit(Surv(time, status) ~ ., data = dialysis,
                cut = cuts, episode = "interval")
head(sp)

# 注意 survSplit 保留原列名 time 作为 tstop，并新增 tstart
sp$Tage <- sp$age * sp$time
sp$Tsex <- sp$sex * sp$time

fit_tage <- coxph(Surv(tstart, time, status) ~ age + sex + Tage,
                  data = sp, ties = "breslow")
fit_tsex <- coxph(Surv(tstart, time, status) ~ age + sex + Tsex,
                  data = sp, ties = "breslow")

-2 * fit_tage$loglik[2]   # 32.006
-2 * fit_tsex$loglik[2]   # 34.104

# 与基准模型 34.468 比较。
# 注意：不能用 anova(fit, fit_tage) —— 两个模型的 Surv() 响应形式不同
# （一个是 (time, status)，一个是 (tstart, time, status)），
# anova.coxph 会拒绝比较。手工算似然比：
ll0 <- fit$loglik[2]
lrt <- function(f, ll0) {
  chi <- 2 * (f$loglik[2] - ll0)
  c(chisq = chi, df = 1, p = pchisq(chi, 1, lower.tail = FALSE))
}
lrt(fit_tage, ll0)   # chi2 = 2.462, p = 0.117
lrt(fit_tsex, ll0)   # chi2 = 0.364, p = 0.546

# 数值上更稳的写法：中心化在 t0 = 事件时间均值
t0 <- mean(dialysis$time[dialysis$status == 1])
sp$Tage_c <- sp$age * (sp$time - t0)
fit_tage_c <- coxph(Surv(tstart, time, status) ~ age + sex + Tage_c,
                    data = sp, ties = "breslow")
-2 * fit_tage_c$loglik[2]   # 仍是 32.006，似然不变
coef(fit_tage_c)["Tage_c"]  # 与未中心化时相同：0.000447
# 变化的是 age 的系数：未中心化时是"t = 0 处"的效应，
# 中心化后是"t = t0 处"的效应（0.0656），与 Tage_c 的相关性更低，迭代更稳

# 错误做法的对照（会得到荒谬结果）：
# dialysis$Tage_bad <- dialysis$age * dialysis$time
# coxph(Surv(time, status) ~ age + sex + Tage_bad, data = dialysis)
# 这相当于假设每个人的时变变量在整个随访期都等于终点值。


# ========================================================================
# 10. 一张图总结：偏差残差 vs 风险评分（讲义 4.5 推荐的常规诊断）
# ========================================================================

par(mfrow = c(1, 1))
plot(predict(fit_my, type = "lp"), resid(fit_my, type = "deviance"),
     pch = 19, col = "grey30",
     xlab = "Risk score", ylab = "Deviance residual",
     main = "Myeloma: deviance residuals vs risk score")
abline(h = 0, lty = 2, col = "grey40")
text(predict(fit_my, type = "lp"), resid(fit_my, type = "deviance"),
     labels = myeloma$id, pos = 3, cex = 0.6, col = "grey50")
# 41 号与 38 号的偏差残差最大；风险评分最高的三人（12、32、28）残差接近 0


# ========================================================================
# 附：本章用到的 survival 包函数速查
# ========================================================================
# resid(fit, type = "...")   martingale / deviance / schoenfeld / score /
#                            dfbeta / dfbetas / scaledsch
# cox.zph(fit, transform=)   PH 检验，transform = "km"(默认) / "identity" /
#                            "log" / "rank"
# survSplit()                展开成计数过程格式
# basehaz(fit, centered=)    基线累积风险
# lowess(x, y, f=)           局部加权平滑
