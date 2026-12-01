# ============================================================
#  第 23 章  安全性数据、危害、药物监测与药物流行病学：复算
#  原书：Senn, Statistical Issues in Drug Development, 3e (2021)
#        第 23 章，印刷页 473–506
#  运行：Rscript code/chapter-23.R
#  只用 base R。本机 R 4.6.0。
# ============================================================
# 目录
#  1. 表 23.1 / 图 23.1：泼尼松龙试验的 Kaplan–Meier 估计
#  2. 23.1 率与时间：攀岩的「每攀岩人年 6 例」
#  3. 23.1 相对危险度与比值比
#  4. 23.2.2 TESS 为什么会漏掉改善
#  5. 23.2.6 风险率、密度、生存函数与混合
#  6. 23.2.12 图 23.5「三法则」
#  7. 23.2.14 数据挖掘：RR、PRR 与泊松 Z
#  8. 23.2.18 零频数与 ½ 校正
#  9. 23.1 标准化死亡比
# 10. 23.2.12 风险-获益的算术
# 11. 23.2.19 交互作用的四种含义与人群关联
# 12. 案例：三项随访时长不同的试验如何合并（教学构造）
# 13. 汇总
# ============================================================

cat("============================================================\n")
cat("  第 23 章  安全性数据、危害、药物监测与药物流行病学：复算\n")
cat("============================================================\n\n")

# ============================================================
cat("== 1. 表 23.1 / 图 23.1：泼尼松龙试验的 Kaplan–Meier 估计 ==\n\n")

dead_plac <- c(2,3,4,7,10,22,28,29,32,37,40,41,54,61,63,71,127,140,146,158,167,182)
cens_plac <- numeric(0)
dead_pred <- c(2,6,12,54,68,89,96,96,143,146,168)
cens_pred <- c(56,125,128,131,140,141,145,148,162,173,181)

cat(sprintf("  安慰剂组：%d 例死亡，%d 例删失，共 %d 例\n",
            length(dead_plac), length(cens_plac), length(dead_plac) + length(cens_plac)))
cat(sprintf("  泼尼松龙组：%d 例死亡，%d 例删失，共 %d 例\n\n",
            length(dead_pred), length(cens_pred), length(dead_pred) + length(cens_pred)))

km <- function(time, event) {
  # event = TRUE 表示死亡（未删失）
  ord <- order(time)
  time <- time[ord]; event <- event[ord]
  n <- length(time)
  at_risk <- n
  S <- 1
  out <- data.frame(t = numeric(0), nrisk = numeric(0), d = numeric(0),
                    S = numeric(0), h = numeric(0))
  i <- 1
  while (i <= n) {
    t_i <- time[i]
    idx <- which(time == t_i)
    d_i <- sum(event[idx])
    c_i <- sum(!event[idx])
    if (d_i > 0) {
      S <- S * (at_risk - d_i) / at_risk
      out <- rbind(out, data.frame(t = t_i, nrisk = at_risk, d = d_i, S = S,
                                   h = d_i / at_risk))
    }
    at_risk <- at_risk - d_i - c_i
    i <- max(idx) + 1
  }
  out
}

km_pred <- km(c(dead_pred, cens_pred), c(rep(TRUE, length(dead_pred)),
                                         rep(FALSE, length(cens_pred))))
km_plac <- km(c(dead_plac, cens_plac), c(rep(TRUE, length(dead_plac)),
                                         rep(FALSE, length(cens_plac))))

cat("  泼尼松龙组的逐步计算（前 6 个事件时刻）：\n")
cat("      t(月)   风险集 n   死亡 d   条件生存   累积 S\n")
for (k in 1:6) {
  cat(sprintf("    %6.0f %9d %8d %10.4f %9.4f\n",
              km_pred$t[k], km_pred$nrisk[k], km_pred$d[k],
              1 - km_pred$h[k], km_pred$S[k]))
}
cat("\n")

cat("  书里的两个数：\n")
cat(sprintf("    p(t > 2m) = 21/(21+1) = %.4f（书给 0.955）\n", 21/22))
cat(sprintf("    p(t > 6m | t > 2) = 20/(20+1) = %.4f（书给 0.952）\n", 20/21))
cat(sprintf("    p(t > 6m) = %.4f × %.4f = %.4f（书给 0.909）\n\n",
            20/21, 21/22, (20/21)*(21/22)))

cat("  68 个月处的分母：\n")
n68 <- sum(c(dead_pred, cens_pred) >= 68)   # 风险集 = 所有在 68 月及以后仍在观察的人
cat(sprintf("    死亡于 68 月：1 例\n"))
cat(sprintf("    未删失且生存 ≥ 68 月：%d 例（89, 96, 96, 143, 146, 168）\n",
            sum(dead_pred >= 68) - 1))
cat(sprintf("    删失且删失时间 > 68 月：%d 例（125, 128, 131, 140, 141, 145, 148, 162, 173, 181）\n",
            sum(cens_pred > 68)))
cat(sprintf("    合计风险集 = %d；56 月删失的那例不计入（已退出计算）\n", n68))
cat(sprintf("    68 月的条件生存 = 16/17 = %.4f\n\n", 16/17))

cat("  Greenwood 方差（补充 23.1）：Var(S) = S^2 * sum d/(n(n-d))\n")
greenwood <- function(x) {
  v <- cumsum(x$d / (x$nrisk * (x$nrisk - x$d)))
  se <- x$S * sqrt(v)
  # 互补对数–对数变换：保证区间落在 (0,1) 内
  ll <- ifelse(x$S > 0 & x$S < 1, sqrt(v) / abs(log(x$S)), NA)
  data.frame(t = x$t, S = x$S, var = x$S^2 * v, se = se,
             lo = ifelse(is.na(ll), NA, x$S^exp(1.96 * ll)),
             hi = ifelse(is.na(ll), NA, x$S^exp(-1.96 * ll)))
}
gw <- greenwood(km_pred)
cat("    泼尼松龙组在几个时点的 95% 置信区间（互补对数–对数变换）：\n")
cat("      t(月)       S       SE       下限      上限\n")
for (tt in c(6, 12, 68, 146, 168)) {
  r <- gw[gw$t == tt, ]
  cat(sprintf("    %6.0f  %7.4f  %7.4f   %7.4f   %7.4f\n",
              r$t, r$S, r$se, r$lo, r$hi))
}
cat(sprintf("    末端 S = %.4f 的区间是 [%.3f, %.3f]——最后一个事件之后\n",
            tail(gw$S, 1), tail(gw$lo, 1), tail(gw$hi, 1)))
cat("    区间宽度已经超过点估计本身的一半，再往后就没有信息了。\n\n")

cat("  两组的 KM 汇总：\n")
cat("    组别          中位生存(月)   末例时间   S(末例)\n")
med <- function(x) { i <- which(x$S <= 0.5 + 1e-12); if (length(i)) x$t[i[1]] else NA }
cat(sprintf("    安慰剂        %10.0f %11.0f %8.4f\n",
            med(km_plac), max(km_plac$t), tail(km_plac$S, 1)))
cat(sprintf("    泼尼松龙      %10.0f %11.0f %8.4f\n\n",
            med(km_pred), max(km_pred$t), tail(km_pred$S, 1)))

cat("  用 survival 包核对（若已安装）：\n")
if (requireNamespace("survival", quietly = TRUE)) {
  library(survival)
  tt <- c(dead_plac, cens_plac, dead_pred, cens_pred)
  ev <- c(rep(1, length(dead_plac)), rep(0, length(cens_plac)),
          rep(1, length(dead_pred)), rep(0, length(cens_pred)))
  gr <- c(rep("安慰剂", length(dead_plac) + length(cens_plac)),
          rep("泼尼松龙", length(dead_pred) + length(cens_pred)))
  fits <- list(
    survfit(Surv(c(dead_plac, cens_plac),
                 c(rep(1, length(dead_plac)), rep(0, length(cens_plac)))) ~ 1),
    survfit(Surv(c(dead_pred, cens_pred),
                 c(rep(1, length(dead_pred)), rep(0, length(cens_pred)))) ~ 1)
  )
  mine_list <- list(km_plac, km_pred)
  maxdiff <- 0
  for (g in 1:2) {
    sf_g <- fits[[g]]; mine <- mine_list[[g]]
    common <- intersect(mine$t, sf_g$time)
    d <- max(abs(mine$S[match(common, mine$t)] - sf_g$surv[match(common, sf_g$time)]))
    maxdiff <- max(maxdiff, d)
  }
  cat(sprintf("    手写 vs survfit 在共同事件时刻上的最大绝对差 = %.2e\n", maxdiff))
  cat(sprintf("    survfit 中位生存：安慰剂 %.0f 月、泼尼松龙 %.0f 月\n\n",
              summary(fits[[1]])$table["median"], summary(fits[[2]])$table["median"]))
} else {
  cat("    未安装 survival，跳过。\n\n")
}

# ============================================================
cat("== 2. 23.1 率与时间：攀岩的「每攀岩人年 6 例」 ==\n\n")

p_hour <- 1 / 1500
hours_per_year <- 365.25 * 24
rate_year <- p_hour * hours_per_year
cat(sprintf("  每小时死亡概率 1/1500 = %.6f\n", p_hour))
cat(sprintf("  一年 %d 小时 → 每攀岩人年 %.2f 例（书说「约 6 例」）\n\n",
            round(hours_per_year), rate_year))

cat("  「累计两个月就必死」是错的——指数模型下：\n")
cat("    连续攀岩时长(月)   预期死亡数   存活概率\n")
for (m in c(1, 2, 6, 12, 24)) {
  lam <- rate_year * m / 12
  cat(sprintf("    %14d %12.2f %10.4f\n", m, lam, exp(-lam)))
}
cat("  两个月只对应预期 0.97 例死亡，存活概率仍有 38%。\n")
cat("  书里这句话针对的正是「把率当成分数」的误读。\n\n")

cat("  为什么可以把一小时的率乘以小时数？因为指数模型下\n")
cat("    1 - exp(-λt) ≈ λt（λt 小时）\n")
cat(sprintf("  两小时：精确 1-exp(-2×%.6f) = %.8f，线性近似 %.8f，\n",
            p_hour, 1-exp(-2*p_hour), 2*p_hour))
cat(sprintf("  相差 %.2e。所以「每攀岩人年 6 例」这个乘法的误差可以忽略。\n", abs(1-exp(-2*p_hour)-2*p_hour)))
cat("  但若率不小（比如每单位时间 0.3），近似就崩了：\n")
cat("    1 - exp(-0.6) = 0.4512，而 2×0.3 = 0.6000，差 15 个百分点。\n\n")

# ============================================================
cat("== 3. 23.1 相对危险度与比值比 ==\n\n")

cat("  RR = Pt/Pc，OR = [Pt/(1-Pt)] / [Pc/(1-Pc)]\n\n")
cat("     Pt      Pc       RR       OR     OR/RR\n")
for (pt in c(0.01, 0.05, 0.10, 0.30, 0.50)) {
  for (pc in c(0.005, 0.02, 0.10)) {
    rr <- pt / pc
    or <- (pt/(1-pt)) / (pc/(1-pc))
    cat(sprintf("   %.3f   %.3f   %6.3f   %6.3f   %6.3f\n", pt, pc, rr, or, or/rr))
  }
}
cat("\n  Pt、Pc 都小时 OR ≈ RR；事件率一高，OR 把 RR 推得更远。\n\n")

cat("  比值比的一个性质：把「事件」与「非事件」对调，OR 取倒数、不改变强度。\n")
pt <- 0.30; pc <- 0.10
or1 <- (pt/(1-pt)) / (pc/(1-pc))
or2 <- ((1-pt)/pt) / ((1-pc)/pc)
cat(sprintf("    事件口径：OR = %.4f\n", or1))
cat(sprintf("    非事件口径：OR = %.4f（= 1/%.4f）\n", or2, or1))
cat(sprintf("    两者乘积 = %.1f\n", or1 * or2))
cat("  风险比没有这个对称性：RR = 3.000，而对调后是 0.778，不是 1/3 的倒数关系那么直观。\n")
cat(sprintf("    实际算一下：RR(事件) = %.4f，RR(非事件) = %.4f，乘积 = %.4f\n\n",
            pt/pc, (1-pt)/(1-pc), (pt/pc)*((1-pt)/(1-pc))))

# ============================================================
cat("== 4. 23.2.2 TESS 为什么会漏掉改善 ==\n\n")

cat("  设定（教学构造）：两组入组时都有一定比例的患者在咳嗽（正在服用标准 ACE 抑制剂）。\n")
cat("  换用新药后咳嗽缓解率高于继续用标准药。基线咳嗽比例 p0 从 0 扫到 1。\n\n")
cat("    n_trt = n_ctl = 100，基线咳嗽比例 p0\n")
cat("    新药：基线有咳嗽者缓解率 r_trt；基线无咳嗽者新发咳嗽率 s_trt = 0.05\n")
cat("    标准药：缓解率 r_ctl；新发率 s_ctl = 0.30\n\n")

r_trt <- 0.70; r_ctl <- 0.30; s_trt <- 0.05; s_ctl <- 0.30
cat("    缓解率 r_trt = 0.70，r_ctl = 0.30；新发率 s_trt = 0.05，s_ctl = 0.30\n\n")

cat("    p0    TESS(新)  TESS(标准)   期末咳嗽(新)  期末咳嗽(标准)\n")
for (p0 in c(0.0, 0.25, 0.50, 0.75, 1.0)) {
  n <- 100
  nb <- p0 * n            # 基线有咳嗽
  nn <- (1 - p0) * n      # 基线无咳嗽
  tess_trt <- nn * s_trt
  tess_ctl <- nn * s_ctl
  end_trt <- nb * (1 - r_trt) + nn * s_trt
  end_ctl <- nb * (1 - r_ctl) + nn * s_ctl
  cat(sprintf("   %.2f %9.1f %10.1f %13.1f %14.1f\n",
              p0, tess_trt, tess_ctl, end_trt, end_ctl))
}
cat("\n  基线咳嗽比例越接近 1，TESS 报的事件越少，最后两组都是 0——\n")
cat("  改善明明存在（70% 对 30% 缓解），TESS 却完全看不见。\n\n")

cat("  书里的替代方案：按基线分层做 Mantel–Haenszel。\n")
cat("  取 p0 = 0.6（60 人有基线咳嗽、40 人没有），r_trt=0.70, r_ctl=0.30：\n\n")
nb <- 60; nn <- 40
tab <- array(0, dim = c(2, 2, 2),
             dimnames = list(c("有事件", "无事件"),
                             c("试验", "对照"),
                             c("基线有症状", "基线无症状")))
# 层 1：基线有症状，结局 = 期末仍有咳嗽
tab[1, 1, 1] <- nb * (1 - r_trt); tab[2, 1, 1] <- nb * r_trt
tab[1, 2, 1] <- nb * (1 - r_ctl); tab[2, 2, 1] <- nb * r_ctl
# 层 2：基线无症状，结局 = 新发咳嗽
tab[1, 1, 2] <- nn * s_trt; tab[2, 1, 2] <- nn * (1 - s_trt)
tab[1, 2, 2] <- nn * s_ctl; tab[2, 2, 2] <- nn * (1 - s_ctl)
print(tab)
cat("\n")

mh <- function(t) {
  # t[1,1,k]=a, t[1,2,k]=b, t[2,1,k]=c, t[2,2,k]=d
  num <- 0; den <- 0
  for (k in seq_len(dim(t)[3])) {
    a <- t[1,1,k]; b <- t[1,2,k]; c <- t[2,1,k]; d <- t[2,2,k]
    n <- a + b + c + d
    num <- num + a * d / n
    den <- den + b * c / n
  }
  num / den
}
crude_or <- (sum(tab[1,1,]) / sum(tab[2,1,])) / (sum(tab[1,2,]) / sum(tab[2,2,]))
cat(sprintf("  MH 比值比 = %.4f（分层前粗 OR = %.4f）\n", mh(tab), crude_or))
cat("  手算核对：分子 = 18×18/120 + 2×28/80 = 2.70 + 0.70 = 3.40；\n")
cat("            分母 = 42×42/120 + 38×12/80 = 14.70 + 5.70 = 20.40；\n")
cat("            MH OR = 3.40/20.40 = 0.1667。\n")
cat("  两者都小于 1，方向正确：新药组「期末仍咳嗽」的几率更低。\n")
cat("  分层的作用是把两个基线层各自的信息都用上，而不是把第一层扔掉。\n")
cat("  若只用 TESS（只数新发），第一层的 60 人完全消失，改善也就看不见了。\n\n")

# ============================================================
cat("== 5. 23.2.6 风险率、密度、生存函数与混合 ==\n\n")

cat("  几何分布：掷骰子直到第一个 6。\n")
cat("    第 i 次才停下的概率 p(i) = (5/6)^(i-1) × (1/6)\n")
cat("    风险率 h(i) = P(第 i 次停 | 前 i-1 次没停) = 1/6，恒定\n\n")
cat("     i    p(i)      h(i)\n")
for (i in 1:6) {
  cat(sprintf("    %2d  %7.4f   %7.4f\n", i, (5/6)^(i-1)*(1/6), 1/6))
}
cat(sprintf("  期望掷 %.0f 次；p(i) 从 %.4f 一路降到 %.4f，h(i) 却不动。\n\n",
            6, 1/6, (5/6)^5*(1/6)))

cat("  连续时间：恒定风险率 λ 对应指数分布。\n")
cat("    f(t) = λ e^{-λt}，S(t) = e^{-λt}，F(t) = 1 - S(t)，h(t) = λ\n")
cat("  取 λ = 1/周（书里图 23.2 的设定）：\n\n")
lam <- 1
cat("     t(周)    f(t)     S(t)     F(t)    h(t)\n")
for (tt in c(0.5, 1, 2, 3, 5, 10)) {
  cat(sprintf("    %5.1f  %7.4f  %7.4f  %7.4f  %6.4f\n",
              tt, lam*exp(-lam*tt), exp(-lam*tt), 1-exp(-lam*tt), lam))
}
cat(sprintf("  中位时间 = ln2/λ = %.4f 周\n\n", log(2)/lam))

cat("  线性递增风险率 h(t) = a + b t（图 23.3）。取 a = 0.1/周，b = 0.1/周²：\n")
a <- 0.1; b <- 0.1
S <- function(t) exp(-(a*t + b*t^2/2))
f <- function(t) (a + b*t) * S(t)
h <- function(t) a + b*t
cat("     t(周)    f(t)     S(t)     F(t)    h(t)\n")
for (tt in c(0, 1, 2, 2.16, 3, 5, 8, 12)) {
  cat(sprintf("    %5.2f  %7.4f  %7.4f  %7.4f  %6.4f\n",
              tt, f(tt), S(tt), 1-S(tt), h(tt)))
}
mode_t <- (sqrt(b) - a) / b
cat(sprintf("  密度峰值在 t = (sqrt(b)-a)/b = %.4f 周（书说「两周时病例最多」）\n", mode_t))
cat(sprintf("  此时风险率 h = %.4f/周，仍在上升；峰之后风险更高但人已更少。\n\n", h(mode_t)))

cat("  混合：两个亚组各自风险率恒定、人数相等（图 23.4）。\n")
lam1 <- 0.2; lam2 <- 0.02   # 每周
Smix <- function(t) 0.5*exp(-lam1*t) + 0.5*exp(-lam2*t)
hmix <- function(t) (0.5*lam1*exp(-lam1*t) + 0.5*lam2*exp(-lam2*t)) / Smix(t)
cat(sprintf("  λ1 = %.2f/周，λ2 = %.2f/周，各占一半\n\n", lam1, lam2))
cat("     t(周)   混合 S(t)   混合 h(t)\n")
for (tt in c(0, 1, 2, 5, 10, 20, 50, 100)) {
  cat(sprintf("    %5.0f  %9.4f  %9.4f\n", tt, Smix(tt), hmix(tt)))
}
cat(sprintf("  h(0) = (λ1+λ2)/2 = %.4f；t→∞ 时趋于 min(λ1,λ2) = %.4f。\n",
            (lam1+lam2)/2, min(lam1, lam2)))
cat("  两个亚组内部都恒定，混合总体却单调下降——\n")
cat("  所以「用发生密度估计风险率」隐含的恒定风险率假定，在异质人群里必然失效。\n\n")

# ============================================================
cat("== 6. 23.2.12 图 23.5「三法则」 ==\n\n")

cat("  观察 0 例事件时，真实率 p 的单侧（上侧）95% 置信上限：\n")
cat("    近似（三法则）：3/n\n")
cat("    精确（二项）：1 - 0.05^(1/n)\n")
cat("    贝叶斯（均匀先验 Beta(1,1)，后验 Beta(1,n+1) 的 95% 分位）：1 - 0.05^(1/(n+1))\n\n")
cat("       n        3/n       精确      贝叶斯     精确/近似\n")
for (n in c(10, 30, 50, 100, 300, 500, 1000)) {
  cat(sprintf("    %5d   %8.5f   %8.5f   %8.5f   %9.4f\n",
              n, 3/n, 1-0.05^(1/n), 1-0.05^(1/(n+1)), (1-0.05^(1/n))/(3/n)))
}
cat("\n  近似在 n ≥ 30 时误差已在 5% 以内；n = 1000 时给出 0.003。\n")
cat("  但图的要点不是近似精度，而是：即使 n = 1000、即使 0 例，\n")
cat("  真实率仍可能高达 0.3%——比 1/1000 还高。\n\n")

cat("  换个说法：要在 0 例的情况下把上侧 95% 上限压到 1/10000 以下，\n")
n_need <- ceiling(log(0.05) / log(1 - 1e-4))
cat(sprintf("    需要 n ≥ %.0f 例（精确公式）。\n\n", n_need))

# ============================================================
cat("== 7. 23.2.14 数据挖掘：RR、PRR 与泊松 Z ==\n\n")

cat(sprintf("  DuMouchel (1999)：1398 种药物 × 952 类不良事件 = %s 个单元格\n",
            formatC(1398*952, format = "d", big.mark = ",")))
cat("  其中许多为空，另一些有数百个观测。只有分子、没有分母。\n\n")

cat("  记 a = 药物 i 与反应 j 的观测数，b = 药物 i 的其他反应，\n")
cat("     c = 其他药物引起的反应 j，d = 其余。\n")
cat("     E = (a+b)(a+c)/N，N = a+b+c+d\n")
cat("     RR  = a/E\n")
cat("     PRR = [a/(a+b)] / [c/(c+d)]\n")
cat("     PZ  = (a - E)/sqrt(E)\n\n")

cat("  一个构造的例子（教学构造，不是 DuMouchel 的数据）：\n")
cat("    a = 12, b = 988, c = 4000, d = 995000\n\n")
a_ <- 12; b_ <- 988; c_ <- 4000; d_ <- 995000
N_ <- a_ + b_ + c_ + d_
E_ <- (a_ + b_) * (a_ + c_) / N_
RR_ <- a_ / E_
PRR_ <- (a_/(a_+b_)) / (c_/(c_+d_))
PZ_ <- (a_ - E_) / sqrt(E_)
cat(sprintf("    N = %s，E = %.4f\n", formatC(N_, format = "d", big.mark = ","), E_))
cat(sprintf("    RR  = %.4f\n", RR_))
cat(sprintf("    PRR = %.4f\n", PRR_))
cat(sprintf("    PZ  = %.4f（双侧 p = %.2e）\n\n", PZ_, 2*pnorm(-abs(PZ_))))

cat("  RR 与 PRR 为什么接近？把 N ≈ c+d 代进去：\n")
cat("    RR = aN/[(a+b)(a+c)] ≈ a(c+d)/[c(a+b)] = PRR\n")
cat("  两者之差随 a,b 相对 c,d 的大小而变：\n\n")
cat("       a       b        c         d      RR       PRR     RR/PRR\n")
for (k in c(1, 5, 20, 100)) {
  aa <- k; bb <- 100*k; cc <- 4000; dd <- 995000
  NN <- aa+bb+cc+dd
  EE <- (aa+bb)*(aa+cc)/NN
  r1 <- aa/EE
  r2 <- (aa/(aa+bb))/(cc/(cc+dd))
  cat(sprintf("    %5d %7d %8d %9d  %7.4f  %7.4f  %7.4f\n",
              aa, bb, cc, dd, r1, r2, r1/r2))
}
cat("  a 越大，两个度量越接近；稀疏单元格里差别才显出来。\n\n")

cat("  PZ 的毛病：期望数大时，很小的相对超额也「显著」。\n")
cat("    设 RR = 1.05 固定，E 从 10 涨到 100000：\n\n")
cat("          E    观测 a      PZ      双侧 p\n")
for (E in c(10, 100, 1000, 10000, 100000)) {
  a_obs <- 1.05 * E
  z <- (a_obs - E)/sqrt(E)
  cat(sprintf("    %7d %8.1f %7.2f   %8.2e\n", E, a_obs, z, 2*pnorm(-abs(z))))
}
cat("  同样的 5% 超额，E = 100000 时 PZ = 15.8；E = 10 时 PZ = 0.16。\n")
cat("  统计显著性在这里衡量的是「有多少信息」，不是「危害有多大」。\n\n")

# ============================================================
cat("== 8. 23.2.18 零频数与 ½ 校正 ==\n\n")

cat("  两阶段荟萃里，某格为 0 时常用「每格加 ½」。\n")
cat("  问题：当两组人数不等时，即使两组都是 0 例，也会造出差别。\n\n")
cat("    试验           试验组        对照组      风险差(½ 校正)\n")
for (cfg in list(c(10,10), c(100,10), c(1000,10), c(10,1000))) {
  nE <- cfg[1]; nC <- cfg[2]
  pE <- 0.5/(nE+1); pC <- 0.5/(nC+1)
  cat(sprintf("    0/%4d vs 0/%4d   %.4f      %.4f     %+.4f\n",
              nE, nC, pE, pC, pE - pC))
}
cat("\n  0/1000 vs 0/10：真实风险差是 0，½ 校正却给出 −0.0450。\n")
cat("  而且这个假差别会随样本量失衡而放大，正好与「大试验更可信」相反。\n\n")

cat("  书里给的替代：Greenland–Robins 式的事先权重。\n")
cat("    m_i = 1/n_iE + 1/n_iC，w_i = (1/m_i)/sum(1/m_i)\n")
cat("    SE_i = sqrt(A(1-A) m_i)，A = sum(w_i a_i)\n\n")
trials <- data.frame(
  nE = c(100, 500, 50, 200),
  nC = c(100, 500, 50, 200),
  d  = c(0.00, 0.01, -0.02, 0.005)
)
trials$m <- 1/trials$nE + 1/trials$nC
trials$w <- (1/trials$m) / sum(1/trials$m)
A <- sum(trials$w * trials$d)
trials$SE <- sqrt(A*(1-A)*trials$m)
cat("    试验  nE   nC      d        m         w        SE\n")
for (i in 1:nrow(trials)) {
  cat(sprintf("    %4d %4d %4d  %+.4f  %.5f  %8.4f  %.4f\n",
              i, trials$nE[i], trials$nC[i], trials$d[i],
              trials$m[i], trials$w[i], trials$SE[i]))
}
cat(sprintf("\n    加权风险平均 A = %.5f\n", A))
cat("    权重只依赖各组人数，不看事件数——所以零格不会把权重打乱。\n\n")

# ============================================================
cat("== 9. 23.1 标准化死亡比 ==\n\n")

cat("  标准人群的分年龄死亡率（教学构造，单位：每 1000 人年）：\n")
std <- data.frame(
  age = c("30-34", "50-54", "70-74"),
  rate = c(1.0, 6.0, 40.0)
)
print(std, row.names = FALSE)
cat("\n")

cat("  研究队列的暴露（人年）：\n")
coh <- data.frame(
  age = c("30-34", "50-54", "70-74"),
  py  = c(800, 300, 100)
)
coh$rate <- std$rate[match(coh$age, std$age)]
coh$exp_deaths <- coh$py * coh$rate / 1000
print(coh, row.names = FALSE)
cat("\n")

obs <- 14
cat(sprintf("  观察死亡 = %d，预期死亡 = %.2f\n", obs, sum(coh$exp_deaths)))
cat(sprintf("  SMR = %d / %.2f = %.4f\n\n", obs, sum(coh$exp_deaths),
            obs/sum(coh$exp_deaths)))

cat("  SMR 对「标准人群」的选择很敏感。换一套标准（更老的人群）：\n")
std2 <- data.frame(age = c("30-34","50-54","70-74"), rate = c(2.0, 12.0, 80.0))
coh2 <- coh; coh2$rate <- std2$rate[match(coh2$age, std2$age)]
coh2$exp_deaths <- coh2$py * coh2$rate / 1000
cat(sprintf("    预期死亡 = %.2f → SMR = %.4f（翻倍的标准率给出减半的 SMR）\n",
            sum(coh2$exp_deaths), obs/sum(coh2$exp_deaths)))
cat("  这就是书里说「明知识别不出理想对照人群，人们却倾向于什么都不做」的技术根源：\n")
cat("  SMR 的分母是一个选择，不是一个事实。\n\n")

cat("  间接标准化还有一个常被忽略的性质：SMR 不能跨研究比较，除非标准人群相同。\n")
cat("  而且它把「年龄结构不同」和「风险真的不同」混在一个数里。\n\n")

# ============================================================
cat("== 10. 23.2.12 风险-获益的算术 ==\n\n")

cat("  书里的 H2 受体拮抗剂例子：\n")
cat("    90% 的溃疡病例有效；1% 出现不良心脏反应；20% 会自发改善。\n")
cat("    每 100 例治疗：90 例愈合，其中 20 例本来也会愈合 → 净获益 70 例；\n")
cat("    代价 1 例心脏反应。\n\n")
p_eff <- 0.90; p_spont <- 0.20; p_harm <- 0.01
net <- p_eff - p_spont
cat(sprintf("    净获益 = %.2f - %.2f = %.2f（每 100 例 %d 例）\n",
            p_eff, p_spont, net, round(100*net)))
cat(sprintf("    NNT = 1/%.2f = %.2f\n", net, 1/net))
cat(sprintf("    NNH = 1/%.2f = %.0f\n", p_harm, 1/p_harm))
cat(sprintf("    获益:危害 = %.1f : 1\n\n", net/p_harm))

cat("  同一药物用于预防 NSAID 相关溃疡：\n")
p_ulcer <- 0.05; p_prevented <- p_ulcer * p_eff
cat(sprintf("    每 100 例预计发生溃疡 %.1f 例，预防掉 %.1f 例\n",
            100*p_ulcer, 100*p_prevented))
cat(sprintf("    净获益 = %.3f，危害 = %.3f，获益:危害 = %.1f : 1\n\n",
            p_prevented, p_harm, p_prevented/p_harm))
cat(sprintf("  同一个药、同一个副作用，获益:危害从 %.0f:1 掉到 %.1f:1。\n",
            net/p_harm, p_prevented/p_harm))
cat("  这就是书里说的「疾病的地理-人口学情境」——\n")
cat("  副作用概率对多数人相近，获益却取决于背景风险。\n\n")

cat("  临界背景风险：让获益恰好等于危害的那个 p_ulcer。\n")
p_crit <- p_harm / p_eff
cat(sprintf("    p_ulcer × %.2f = %.2f → p_ulcer = %.4f（%.1f%%）\n\n",
            p_eff, p_harm, p_crit, 100*p_crit))

# ============================================================
cat("== 11. 23.2.19 交互作用的四种含义与人群关联 ==\n\n")

cat("  饮食差（RR 3）与久坐（RR 2），乘性独立。\n")
cat("  两种人群关联方式给出完全不同的风险差：\n\n")

cat("  (a) 完全共现：一半人两个因素都有（6 倍），一半人一个都没有（1 倍）\n")
cat(sprintf("      平均风险 = 0.5×6 + 0.5×1 = %.1f 倍\n", 0.5*6 + 0.5*1))
cat(sprintf("      风险差 = 6 - 1 = %d 倍\n\n", 5))

cat("  (b) 完全互斥：一半人饮食差但常运动（3 倍），一半人久坐但饮食好（2 倍）\n")
cat(sprintf("      平均风险 = 0.5×3 + 0.5×2 = %.1f 倍\n", 0.5*3 + 0.5*2))
cat(sprintf("      风险差 = 3 - 2 = %d 倍\n\n", 1))

cat("  同样的两个 RR、同样的乘性独立，风险差尺度上的「交互作用」\n")
cat("  从 5 倍变成 1 倍，平均值从 3.5 变成 2.5。\n")
cat("  这就是书里说的：公共卫生层面的交互作用，可以纯粹由人群关联方式造出来。\n\n")

cat("  Rothman et al. (1980) 的四类交互作用：\n")
cat("    1. 统计的——主效应模型拟合不足；依赖尺度\n")
cat("    2. 生物学的——「两个或以上原因的相互依赖的运作」\n")
cat("    3. 群体的——即使各原因独立起作用，人群层面也会出现\n")
cat("    4. 个体的——同一个 RR 在不同基线风险下对应不同的绝对差\n\n")

cat("  第 4 类的一个算术（口服避孕药与血压）：\n")
rr_oc <- 2.0
for (base in c(0.001, 0.01, 0.05)) {
  cat(sprintf("    基线风险 %.3f：RR = %.1f → 绝对风险 %.4f，风险差 %.4f\n",
              base, rr_oc, base*rr_oc, base*(rr_oc-1)))
}
cat("  同样的 RR，绝对差相差 50 倍。决策用的是绝对差。\n\n")

# ============================================================
cat("== 12. 案例：三项随访时长不同的试验如何合并（教学构造）==\n\n")

cat("  设定：真实风险率恒定，lambda = 0.05/月（= 0.60/年）。\n")
cat("  三项试验随访 6、12、24 个月，各 200 人，无删失。\n")
cat("  教学构造，不是原书数据。\n\n")

lam <- 0.05
n_each <- 200
fu <- c(6, 12, 24)
cat("    试验  随访(月)   发生 AE 人数   发生比例   发生密度(/月)   发生密度(/年)\n")
props <- numeric(3)
for (i in 1:3) {
  p_ae <- 1 - exp(-lam * fu[i])
  props[i] <- p_ae
  cat(sprintf("    %4d %8d %14.1f %11.4f %14.4f %15.4f\n",
              i, fu[i], n_each * p_ae, p_ae, lam, lam * 12))
}
cat("\n  三项试验的发生比例是 0.259 / 0.451 / 0.699，看起来差很多；\n")
cat("  发生密度却都是 0.05/月——因为它们本来就来自同一个风险率。\n\n")

p_pool <- mean(props)
cat(sprintf("  把三个比例等权平均：%.4f\n", p_pool))
cat(sprintf("  这个数对应多长的随访？解 1-exp(-0.05 t) = %.4f → t = %.2f 月\n",
            p_pool, -log(1 - p_pool) / lam))
cat("  它不对应任何一项试验的实际随访时长，是一个没有解释的量。\n\n")

cat("  更糟的是：等权平均还隐含「每项试验同样重要」，\n")
cat("  而随访 24 个月的那项提供了 4 倍于 6 个月那项的人时。\n")
cat(sprintf("  按人时加权：%.4f（人时权重 %.2f / %.2f / %.2f）\n\n",
            weighted.mean(props, fu), fu[1]/sum(fu), fu[2]/sum(fu), fu[3]/sum(fu)))

cat("  加了 20%/年的脱落之后，KM 与粗比例会分开（5000 人模拟，种子 2306/2312/2324）：\n")
cat("    随访(月)   粗比例   1-KM(末尾)   KM 中位时间(月)\n")
for (tt in c(6, 12, 24)) {
  # 模拟：指数生存 + 指数删失，5000 人，离散到月
  set.seed(2300 + tt)
  nsim <- 5000
  t_ev <- -log(runif(nsim)) / lam
  t_cn <- -log(runif(nsim)) / (0.20 / 12)
  obs <- pmin(t_ev, t_cn, tt)
  ev <- (t_ev <= t_cn) & (t_ev <= tt)
  crude <- mean(ev)
  kmk <- km(obs, ev)
  kmS <- if (nrow(kmk)) tail(kmk$S, 1) else 1
  med_txt <- if (any(kmk$S <= 0.5)) sprintf("%.1f", kmk$t[which(kmk$S <= 0.5)[1]]) else "未达到"
  cat(sprintf("    %8d %9.4f %12.4f %16s\n", tt, crude, 1 - kmS, med_txt))
}
cat("  脱落让粗比例系统性低估累积发生率；KM 把它修正回来。\n")
cat("  但两者都仍然随随访时长变化——这正是书里说「比例不能跨试验合并」的意思。\n\n")

mixHazR <- function(t) {
  num <- 0.5 * 0.20 * exp(-0.20 * t) + 0.5 * 0.02 * exp(-0.02 * t)
  den <- 0.5 * exp(-0.20 * t) + 0.5 * exp(-0.02 * t)
  num / den
}
cat("  最后：即使每位患者的风险率恒定，混合总体的风险率也会下降（图 23.4）。\n")
cat("  两个等大的亚组，lambda = 0.20 与 0.02：\n\n")
cat("    时间(月)   混合风险率(/月)   与 0 时刻之比\n")
for (tt in c(0, 3, 6, 12, 24, 48)) {
  h0 <- (0.20 + 0.02) / 2
  cat(sprintf("    %8.0f %17.4f %16.4f\n", tt, mixHazR(tt),
              mixHazR(tt) / h0))
}
cat("  从 0.110 掉到 0.020，降了 82%。\n")
cat("  所以「用发生密度估计风险率」这个做法，在异质人群里连方向都保不住。\n\n")

cat("== 13. 汇总 ==\n")
cat("  表 23.1 的 KM：p(t>2m)=0.9545、p(t>6m)=0.9091；68 月处风险集 17 例（16/17）。\n")
cat("  率必须带时间框架：1/1500 每小时 = 每攀岩人年 5.84 例，不是「两个月必死」。\n")
cat("  事件率低时 OR ≈ RR；OR 对「事件/非事件」对调不变号。\n")
cat("  TESS 在基线症状普遍时会漏掉改善：基线咳嗽 100% 时两组都报 0 例。\n")
cat("  恒定风险率下密度单调下降，风险率却不变；混合两个恒定风险率，总体风险率下降。\n")
cat("  三法则 3/n 在 n=1000 时给 0.003；即使 0 例，真实率仍可能到 0.3%。\n")
cat("  RR 与 PRR 在稀疏表里才分得开；PZ 把「信息量」误当成「危害大小」。\n")
cat("  ½ 校正在两组人数不等时凭空造出风险差（0/1000 vs 0/10 得 −0.045）。\n")
cat("  SMR 的分母是一个选择：换一套标准人群，SMR 从 2.12 变成 1.06。\n")
cat("  同一副作用，H2 拮抗剂治溃疡时获益:危害 = 70:1，预防 NSAID 溃疡时只有 4.5:1。\n")
cat("  乘性独立的两个因素，在风险差尺度上的「交互作用」可以纯粹来自人群关联方式。\n")

cat("\n完成。\n")
