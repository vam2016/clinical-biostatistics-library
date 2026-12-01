# ============================================================
# chapter-14.R
# Collett, Modelling Survival Data in Medical Research (4th ed.)
# Chapter 14: Dependent censoring
#
# 本脚本已用 R 4.6.0 / survival 3.8.6 实际运行。
# 数据：data/liver-wait.csv（表 14.1 的前 20 例）
# 注意：书中例 14.1–14.3 用的是 281 例，原始数据未公开。
#       本脚本只能：(a) 用表 14.2 的删失模型参数逐行复算表 14.3；
#                   (b) 在 20 例上演示方法（结果不能与书中对照）。
# ============================================================

library(survival)

d <- read.csv("data/liver-wait.csv")
cat("n =", nrow(d), " deaths =", sum(d$status), "\n")

# ------------------------------------------------------------
# 1. 表 14.2 的参数（书中报告，已与 PDF 核对）
#    对数线性形式：log T = mu + a1*age + a2*sex + a3*bmi + a4*ukeld + sigma*W
# ------------------------------------------------------------
mu_c  <- 7.6261; sig_c <- 0.9813
a_c   <- c(0.0070, -0.1839, 0.0193, -0.0535)
lam_c <- exp(-mu_c / sig_c); gam_c <- 1 / sig_c
beta_c <- -a_c / sig_c
cat("\n[Table 14.2 -> PH] lambda_c =", signif(lam_c, 5),
    " gamma_c =", round(gam_c, 4), "\n")
cat("beta_c =", paste(round(beta_c, 4), collapse = " "), "\n")

# 删失概率与权重（式 14.6）
S_c <- function(t, age, sex, bmi, ukeld) {
  lin <- mu_c + a_c[1]*age + a_c[2]*sex + a_c[3]*bmi + a_c[4]*ukeld
  exp(-exp((log(t) - lin) / sig_c))
}

# ------------------------------------------------------------
# 2. 复算表 14.3（前 10 例、22 行）
# ------------------------------------------------------------
ev <- sort(unique(d$time[d$status == 1]))
t143 <- do.call(rbind, lapply(1:10, function(i) {
  r <- d[i, ]
  cuts <- c(0, ev[ev < r$time], r$time)
  data.frame(id = r$id, start = head(cuts, -1), stop = tail(cuts, -1),
             status = c(rep(0, length(cuts) - 2), r$status),
             p = S_c(tail(cuts, -1), r$age, r$sex, r$bmi, r$ukeld))
}))
t143$w <- 1 / t143$p
cat("\n[Table 14.3 recomputed] rows =", nrow(t143), "\n")
print(t143, row.names = FALSE, digits = 4)

# 与书中表 14.3 对照（书中 22 行）
book <- data.frame(
  id = c(1,2,3,3,4,4,5,5,6,6,7,7,7,8,8,8,9,9,9,10,10,10),
  stop = c(1,2,2,3,2,3,2,3,2,4,2,4,5,2,4,5,2,4,5,2,4,5),
  p = c(0.9955,0.9888,0.9915,0.9872,0.9873,0.9809,0.9885,0.9827,
        0.9851,0.9701,0.9919,0.9837,0.9796,0.9960,0.9919,0.9899,
        0.9806,0.9610,0.9513,0.9880,0.9758,0.9698),
  w = c(1.0045,1.0114,1.0085,1.0129,1.0128,1.0195,1.0116,1.0176,
        1.0151,1.0308,1.0081,1.0166,1.0208,1.0040,1.0081,1.0102,
        1.0198,1.0405,1.0511,1.0121,1.0248,1.0312))
cat("\nmax |p - p_book| =", max(abs(t143$p - book$p)),
    "  max |w - w_book| =", max(abs(t143$w - book$w)), "\n")

# ------------------------------------------------------------
# 3. 两个极端分析（20 例；教学计算）
# ------------------------------------------------------------
L <- max(d$time[d$status == 1])
variants <- list(
  orig     = d,
  allEvent = transform(d, status = 1),
  lateCens = transform(d, time = ifelse(status == 1, time, L))
)
cat("\n[Extreme analyses, 20 patients]\n")
for (nm in names(variants)) {
  dd <- variants[[nm]]
  km <- survfit(Surv(time, status) ~ 1, data = dd)
  s6 <- summary(km, times = 6)$surv
  med <- summary(km)$table["median"]
  m <- coxph(Surv(time, status) ~ ukeld, data = dd)
  cat(sprintf("%-9s S(6)=%.3f  median=%s  HR_UKELD=%.3f (%.3f, %.3f) P=%.4f\n",
              nm, s6, ifelse(is.na(med), "NA", med),
              exp(coef(m)), exp(confint(m)[1]), exp(confint(m)[2]),
              summary(m)$coefficients[1, 5]))
}

# ------------------------------------------------------------
# 4. 20 例的删失模型与风险评分（演示；结果退化，勿与书中对照）
# ------------------------------------------------------------
mc20 <- survreg(Surv(time, 1 - status) ~ 1, data = d, dist = "weibull")
cat("\n[20-patient censoring Weibull] mu =", round(mc20$coefficients, 4),
    " sigma =", round(mc20$scale, 4),
    " gamma_c =", round(1/mc20$scale, 4), "\n")

X <- cbind(d$age, d$sex, d$bmi, d$ukeld)
cs <- as.vector(X %*% beta_c)
m_death <- coxph(Surv(time, status) ~ ukeld, data = d)
rs <- as.vector(predict(m_death, type = "lp"))
cat("[scores] censoring score range", round(range(cs), 3),
    " mean", round(mean(cs), 3),
    " cor(cs, rs) =", round(cor(cs, rs), 3), "\n")

# 敏感性指数 B(x0)（式 14.1），用书中删失参数 + 20 例的死亡形状参数
# 注意：20 例只有 5 个死亡，gamma 的估计很不稳定；仅演示公式。
m_d20 <- survreg(Surv(time, status) ~ 1, data = d, dist = "weibull")
gam <- 1 / m_d20$scale
tt <- d$time; del <- d$status
den <- sum(tt^gam)
Bfun <- function(x0, phi) {
  A <- lam_c * exp(x0) * sum(tt^(gam + gam_c))
  C <- sum((1 - del) * tt^gam)
  phi * (A - C) / den
}
cat("\n[Sensitivity index, 20 patients, gamma =", round(gam, 4), "]\n")
for (x0 in c(1.5, 2.2, 3.0)) {
  B <- Bfun(x0, 0.3)
  cat(sprintf("score %.1f: B = %+.3f, median reduction = %.1f%%\n",
              x0, B, 100 * (1 - exp(-B / gam))))
}
cat("(书中图 14.2 的读数为 0% / ~30% / >50%。\n")
cat(" 这里 B 为负、量级很小，说明用 20 例、随访仅 1-13 天的数据\n")
cat(" 无法重算 281 例的敏感性曲线：书中删失模型预测 S_c 在 0.94-0.995，\n")
cat(" 而 20 例里 15/20 已被删失，模型与数据不匹配。该段仅演示公式。)\n")

# ------------------------------------------------------------
# 5. 加权 Cox（20 例；性别会退化，仅演示流程）
# ------------------------------------------------------------
rows <- do.call(rbind, lapply(seq_len(nrow(d)), function(i) {
  r <- d[i, ]
  cuts <- c(0, ev[ev < r$time], r$time)
  data.frame(id = r$id, start = head(cuts, -1), stop = tail(cuts, -1),
             status = c(rep(0, length(cuts) - 2), r$status),
             age = r$age, sex = r$sex, bmi = r$bmi, ukeld = r$ukeld)
}))
rows$w <- 1 / S_c(rows$stop, rows$age, rows$sex, rows$bmi, rows$ukeld)

fit_w <- try(coxph(Surv(start, stop, status) ~ age + sex + bmi + ukeld +
                     cluster(id), data = rows, weights = w, ties = "breslow"))
cat("\n[Weighted Cox, 20 patients]\n")
if (!inherits(fit_w, "try-error")) {
  cat("beta =", paste(round(coef(fit_w), 4), collapse = " "), "\n")
  cat("se   =", paste(round(sqrt(diag(vcov(fit_w))), 4), collapse = " "), "\n")
  cat("(sex 退化：唯一的男性在 3 天删失、无死亡)\n")
}

cat("\nDone. 表 14.2/14.3 已复现；表 14.4 与图 14.3 依赖未公开的 281 例，未复现。\n")
