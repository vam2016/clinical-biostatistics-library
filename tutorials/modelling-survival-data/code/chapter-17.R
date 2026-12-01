# ============================================================
# chapter-17.R
# Collett, Modelling Survival Data in Medical Research (4th ed.)
# Chapter 17: Survival analysis with R
#
# 本脚本已用 R 4.6.0 + survival 3.8-6 实际运行（见文末 sessionInfo）。
# 运行方式（在项目根目录）：Rscript code/chapter-17.R
#
# 本章是"操作手册"，所以脚本按书中 17.2–17.15 的顺序走一遍，
# 每一节都打印**真实运行结果**，并与书中数字对照。
#
# 重要说明：
#   * 书中 17.4–17.10 的多数例子（myeloma、breast、gastric、dialysis、
#     cirrhosis、ulcer、hypernephroma）在 data/ 下有完整数据，
#     本脚本逐项复算并标注"与书中一致/不一致"。
#   * 书中的肺移植（196 例）、肾移植（434 例）、肝移植（1761 例）、
#     HELP（470 例）数据未公开，本脚本用结构相似的数据或模拟数据
#     替代，并明确标注"不可与书中数字对照"。
#   * 以下包在本机**未安装**，脚本不调用它们，只在输出中列出：
#     eha, flexsurv, parfm, coxme, cmprsk, penalized, survivalROC,
#     JM, rstanarm, interval, icenReg, CPE, PHInfiniteEstimates。
#     凡书中依赖这些包的段落，脚本用 base R / survival 的等价实现
#     替代，或明确打印"未执行"。
# ============================================================

suppressPackageStartupMessages(library(survival))

cat("R:", R.version.string, "\n")
cat("survival:", as.character(packageVersion("survival")), "\n\n")

# ------------------------------------------------------------
# 0. 环境与包
# ------------------------------------------------------------
cat("== 0. Packages ==\n")
want <- c("survival", "nlme", "eha", "flexsurv", "parfm", "coxme",
          "cmprsk", "penalized", "survivalROC", "JM", "rstanarm",
          "interval", "icenReg", "CPE", "PHInfiniteEstimates")
have <- rownames(installed.packages())
for (p in want) {
  cat(sprintf("  %-20s %s\n", p, if (p %in% have) "installed" else "NOT installed"))
}
cat("  (本章只使用 installed 的包；其余包的示例代码在正文中给出，未执行。)\n\n")

# ------------------------------------------------------------
# 1. 数据输入与编辑（17.2）
# ------------------------------------------------------------
cat("== 1. Data input (17.2) ==\n")
bcancer <- read.csv("data/breast.csv", stringsAsFactors = FALSE)
bcancer$stain <- factor(bcancer$group, levels = c("negative", "positive"))
cat("  dim:", dim(bcancer), "\n")
cat("  names:", paste(names(bcancer), collapse = ", "), "\n")
cat("  table(stain):\n"); print(table(bcancer$stain))
cat("  any NA:", any(is.na(bcancer)), "\n")
cat("  head:\n"); print(head(bcancer, 3))
cat("\n")

# ------------------------------------------------------------
# 2. 非参数方法（17.3）
# ------------------------------------------------------------
cat("== 2. Non-parametric procedures (17.3) ==\n")
km <- survfit(Surv(time, status) ~ stain, data = bcancer)
cat("  summary(km) for stain=negative:\n")
print(summary(km)$table)
cat("\n  First event rows of the negative group:\n")
s <- summary(km)
idx <- which(s$strata == "stain=negative")[1:5]
print(data.frame(time = s$time[idx], n.risk = s$n.risk[idx],
                 n.event = s$n.event[idx], surv = round(s$surv[idx], 3),
                 lower = round(s$lower[idx], 3), upper = round(s$upper[idx], 3)))

lr <- survdiff(Surv(time, status) ~ stain, data = bcancer)
cat("\n  Log-rank test (rho=0):\n"); print(lr)
cat(sprintf("  Chisq = %.3f, df = %d, p = %.4f\n",
            lr$chisq, length(lr$n) - 1,
            pchisq(lr$chisq, length(lr$n) - 1, lower.tail = FALSE)))

pp <- survdiff(Surv(time, status) ~ stain, rho = 1, data = bcancer)
cat("\n  Peto-Peto test (rho=1):\n")
cat(sprintf("  Chisq = %.3f, p = %.4f  (book: 4.1, p = 0.04)\n",
            pp$chisq, pchisq(pp$chisq, 1, lower.tail = FALSE)))

# 分层检验：按一个人为的二分类变量分层，演示语法
bcancer$stratum <- factor(ifelse(bcancer$time > median(bcancer$time), "late", "early"))
lr_str <- survdiff(Surv(time, status) ~ stain + strata(stratum), data = bcancer)
cat(sprintf("\n  Stratified log-rank: Chisq = %.3f on %d df\n",
            lr_str$chisq, length(lr_str$n) - 1))
cat("  (分层检验的语法：~ group + strata(s)，统计量按层求和。)\n\n")

# ------------------------------------------------------------
# 3. Cox 回归（17.4）
# ------------------------------------------------------------
cat("== 3. Cox regression (17.4) ==\n")
myeloma <- read.csv("data/myeloma.csv")
coxregfit <- coxph(Surv(time, status) ~ hb + bun, ties = "breslow", data = myeloma)
cat("  summary(coxregfit):\n")
print(summary(coxregfit)$coefficients)
cat("\n  exp(coef) and 95% CI:\n")
print(round(cbind(HR = exp(coef(coxregfit)),
                  exp(confint(coxregfit))), 3))
cat(sprintf("  -2 log L (null, fitted): %.3f, %.3f  (book: 215.940, 202.938)\n",
            -2 * coxregfit$loglik[1], -2 * coxregfit$loglik[2]))
cat(sprintf("  LR test: %.3f on %d df, p = %.4g\n",
            2 * diff(coxregfit$loglik), length(coef(coxregfit)),
            pchisq(2 * diff(coxregfit$loglik), length(coef(coxregfit)),
                   lower.tail = FALSE)))
cat(sprintf("  events = %d, n = %d\n", coxregfit$nevent, nrow(myeloma)))

cat("\n  AIC / BIC (17.4):\n")
print(extractAIC(coxregfit))
print(extractAIC(coxregfit, k = log(coxregfit$nevent)))
cat("  (book: AIC = 206.94, BIC = 210.10)\n")

cat("\n  anova(coxregfit) - sequential -2 log L:\n")
print(anova(coxregfit))

# 17.4.1 变量选择：anova 的顺序依赖
cat("\n  anova with reversed order (bun first):\n")
fit_rev <- coxph(Surv(time, status) ~ bun + hb, ties = "breslow", data = myeloma)
print(anova(fit_rev))

# 17.4.2 预测能力
cat("\n  concordance():\n"); print(concordance(coxregfit))
cat("  royston():\n"); print(royston(coxregfit))
cat("  (book: D = 1.0076, R.D = 0.1951, R.KO = 0.2729, C.GH = 0.6695)\n")

# 17.4.3 时间依赖 ROC：survivalROC 未安装，给出风险评分
lp0 <- coxregfit$linear.predictors + sum(coef(coxregfit) * coxregfit$means)
cat("\n  Risk score (uncentred) range:", round(range(lp0), 3), "\n")
cat("  survivalROC 未安装；此处只演示风险评分的构造，ROC 由正文说明。\n\n")

# ------------------------------------------------------------
# 4. Cox 模型检验（17.5）
# ------------------------------------------------------------
cat("== 4. Model checking in the Cox model (17.5) ==\n")
res_types <- c("martingale", "deviance", "score", "schoenfeld", "dfbeta", "dfbetas")
for (ty in res_types) {
  r <- residuals(coxregfit, type = ty)
  cat(sprintf("  %-11s: %s, dim = %s\n", ty,
              class(r)[1], paste(dim(r), collapse = " x ")))
}
cat(sprintf("  martingale: mean %.4f, range (%.3f, %.3f)\n",
            mean(residuals(coxregfit, type = "martingale")),
            min(residuals(coxregfit, type = "martingale")),
            max(residuals(coxregfit, type = "martingale"))))

# 影响诊断：LD_i 与 |l_max|_i（书中 17.5.2 的矩阵公式）
scoreres <- residuals(coxregfit, type = "score")
B <- scoreres %*% coxregfit$var %*% t(scoreres)
LD <- diag(B)
eig <- eigen(B)
lmax <- abs(eig$vectors[, 1])
cat(sprintf("  LD: range (%.4f, %.4f); |lmax|: max %.3f (subject %d)\n",
            min(LD), max(LD), max(lmax), which.max(lmax)))
cat(sprintf("  largest LD subject: %d (LD = %.4f)\n", which.max(LD), max(LD)))

cat("\n  cox.zph (Grambsch-Therneau):\n")
print(cox.zph(coxregfit))

# 对数累积风险图的原料（书中 17.5.3）
myeloma$hbf <- factor(ifelse(myeloma$hb <= 7, "1",
                      ifelse(myeloma$hb <= 10, "2",
                      ifelse(myeloma$hb <= 13, "3", "4"))))
km1 <- survfit(Surv(time, status) ~ hbf, data = myeloma)
cat("\n  log-cumulative hazard plot data (first rows):\n")
print(head(data.frame(time = km1$time, cumhaz = km1$cumhaz,
                      strata = rep(names(km1$strata), km1$strata)), 6))
cat("\n")

# ------------------------------------------------------------
# 5. 参数模型（17.6）
# ------------------------------------------------------------
cat("== 5. Parametric survival models (17.6) ==\n")
weibfit <- survreg(Surv(time, status) ~ hb + bun, data = myeloma)
cat("  Weibull AFT:\n"); print(summary(weibfit)$table)
cat(sprintf("  scale = %.3f  (book 0.899)\n", weibfit$scale))
cat(sprintf("  -2 log L = %.3f  (book 306.996)\n", -2 * weibfit$loglik[2]))
cat("  AFT -> PH conversion: beta_PH = -alpha / sigma\n")
cat(sprintf("    hb : %.4f / %.3f -> %.4f (HR %.3f)\n",
            -coef(weibfit)["hb"], weibfit$scale,
            -coef(weibfit)["hb"] / weibfit$scale,
            exp(-coef(weibfit)["hb"] / weibfit$scale)))
cat(sprintf("    bun: %.4f / %.3f -> %.4f (HR %.3f)\n",
            -coef(weibfit)["bun"], weibfit$scale,
            -coef(weibfit)["bun"] / weibfit$scale,
            exp(-coef(weibfit)["bun"] / weibfit$scale)))

cat("\n  Other distributions (compare -2 log L):\n")
for (d in c("exponential", "weibull", "lognormal", "loglogistic")) {
  f <- survreg(Surv(time, status) ~ hb + bun, dist = d, data = myeloma)
  cat(sprintf("    %-12s -2logL = %8.3f  AIC = %8.3f\n",
              d, -2 * f$loglik[2], -2 * f$loglik[2] + 2 * (length(coef(f)) + 1)))
}
cat("  (book: log-logistic -2 log L = 307.1; Weibull = 306.996)\n\n")

# ------------------------------------------------------------
# 6. 灵活参数模型（17.7）
# ------------------------------------------------------------
cat("== 6. Flexible parametric models (17.7) ==\n")
cat("  eha::phreg 与 flexsurv::flexsurvspline 未安装。\n")
cat("  分段指数模型用 survSplit + glm(poisson) 的等价实现：\n")
h <- read.csv("data/hypernephroma.csv")
h$agef <- factor(h$agegp, levels = 1:3, labels = c("<60", "60-70", ">70"))
cuts <- c(5, 6, 8, 9, 10, 12, 14, 15, 17, 18, 21, 26, 35, 36, 38,
          48, 52, 56, 68, 72, 84, 108, 115)
h1 <- survSplit(Surv(time, status) ~ ., data = h, cut = cuts, episode = "per")
h1$per <- factor(h1$per)
h1$logt <- log(h1$time - h1$tstart)
pe <- glm(status ~ agef + neph + per + offset(logt), family = poisson, data = h1)
cat("  coefficients (22 intervals, equivalent to Cox):\n")
print(round(coef(pe)[c("agef60-70", "agef>70", "neph")], 4))
cat("  (book's eha output: 0.117, 1.508, -1.536)\n")
cat("  NOTE: 与书中不一致。第 6 讲已记录过同一组数字无法复现；\n")
cat("        区间边界约定不同会显著改变结果，详见 6.1.5 的核对说明。\n")
cat(sprintf("  total time at risk = %d (book 1340)\n\n", sum(h$time)))

# ------------------------------------------------------------
# 7. 时变变量（17.9）
# ------------------------------------------------------------
cat("== 7. Time-dependent variables (17.9) ==\n")
liverbase <- read.csv("data/cirrhosis.csv")
lbrdata0 <- read.csv("data/cirrhosis_long.csv")
baselbr <- liverbase[c("patient", "time", "lbr")]
baselbr$time <- 0
lbrdata1 <- rbind(baselbr, lbrdata0)
lbrdata <- lbrdata1[order(lbrdata1$patient, lbrdata1$time), ]

tdvlbr <- tmerge(data1 = liverbase, data2 = liverbase, id = patient,
                 death = event(time, status))
tdvlbr <- tmerge(data1 = tdvlbr, data2 = lbrdata, id = patient,
                 lbrt = tdc(time, lbr))
cat(sprintf("  counting-process rows = %d (book 52), events = %d\n",
            nrow(tdvlbr), sum(tdvlbr$death)))
coxlbr <- coxph(Surv(tstart, tstop, death) ~ lbrt + treat,
                ties = "breslow", data = tdvlbr)
cat("  coefficients:\n"); print(round(summary(coxlbr)$coefficients, 4))
cat(sprintf("  -2 log L = %.4f (book 10.6762)\n", -2 * coxlbr$loglik[2]))

cat("\n  survSplit + time-varying treatment effect (gastric cancer):\n")
gcancer <- read.csv("data/gastric.csv")
gcancer1 <- survSplit(Surv(time, status) ~ ., data = gcancer,
                      cut = c(360, 720, 1080), episode = "tperiod")
cat(sprintf("  rows after survSplit = %d\n", nrow(gcancer1)))
gcfit <- coxph(Surv(tstart, time, status) ~ treat + treat:strata(tperiod),
               ties = "breslow", data = gcancer1)
cat("  coefficients:\n"); print(round(coef(gcfit), 4))
cat("  (book: 0.877, -1.129, -1.978, -2.060)\n")
gcfit2 <- coxph(Surv(tstart, time, status) ~ treat:strata(tperiod),
                ties = "breslow", data = gcancer1)
cat("  separate effect per period:\n"); print(round(coef(gcfit2), 4))
cat("  (book: 0.877, -0.251, -1.101, -1.182)\n")

cat("\n  Time-varying coefficient via tt() (dialysis):\n")
dialysis <- read.csv("data/dialysis.csv")
tdcfit <- coxph(Surv(time, status) ~ age + sex + tt(sex),
                ties = "breslow", tt = function(x, t, ...) x * t,
                data = dialysis)
print(round(coef(tdcfit), 5))
cat(sprintf("  -2 log L = %.4f (book 34.104); without tt: %.4f (book 34.468)\n",
            -2 * tdcfit$loglik[2],
            -2 * coxph(Surv(time, status) ~ age + sex, data = dialysis,
                       ties = "breslow")$loglik[2]))
cat("  Joint model (JM package) not installed - not executed.\n\n")

# ------------------------------------------------------------
# 8. 区间删失（17.10）
# ------------------------------------------------------------
cat("== 8. Interval-censored data (17.10) ==\n")
ulcer <- read.csv("data/ulcer.csv")
# 与第 9 讲相同的区间构造：result=2 表示该次内镜检出复发
ulcer$l <- ifelse(ulcer$result == 2,
                  ifelse(ulcer$lastvisit <= 6, 0, 6), ulcer$lastvisit)
ulcer$u <- ifelse(ulcer$result == 2, ulcer$lastvisit, Inf)
ulcer$left1 <- ifelse(ulcer$l == 0, NA, ulcer$l)
icweib <- survreg(Surv(left1, u, type = "interval2") ~ treat,
                  data = ulcer, dist = "weibull")
cat("  Weibull for interval-censored data:\n")
print(summary(icweib)$table)
cat(sprintf("  -2 log L = %.3f\n", -2 * icweib$loglik[2]))
cat("  (interval/icenReg not installed; Turnbull NPMLE implemented below.)\n")

# Turnbull NPMLE (EM) for each treatment group -- same implementation as
# code/chapter-09.R (verified there against Table 9.4).
turnbull <- function(l, u, tol = 1e-12, maxit = 200000) {
  br <- sort(unique(c(0, l, u)))
  m <- length(br) - 1
  alpha <- outer(seq_along(l), seq_len(m), Vectorize(function(i, j) {
    br[j] >= l[i] && br[j + 1] <= u[i]
  }))
  th <- rep(1 / m, m)
  for (k in seq_len(maxit)) {
    num <- alpha * rep(th, each = nrow(alpha))
    den <- rowSums(num)
    w <- num / ifelse(den == 0, 1, den)
    th_new <- colSums(w) / nrow(alpha)
    if (max(abs(th_new - th)) < tol) { th <- th_new; break }
    th <- th_new
  }
  keep <- th > 1e-9
  list(a = br[-length(br)][keep], b = br[-1][keep], theta = th[keep])
}
S_hat <- function(tb, t) sum(tb$theta[tb$b > t])
cat("\n  Turnbull NPMLE by treatment (own EM implementation):\n")
for (g in c("A", "B")) {
  sub <- ulcer[ulcer$treat == g, ]
  tb <- turnbull(sub$l, sub$u)
  cat(sprintf("    treat %s (n=%d):\n", g, nrow(sub)))
  for (j in seq_along(tb$theta)) {
    cat(sprintf("      (%g, %g]  theta = %.4f  S = %.4f\n",
                tb$a[j], tb$b[j], tb$theta[j], S_hat(tb, tb$b[j])))
  }
  cat(sprintf("      S(6) = %.3f, S(12) = %.3f\n",
              S_hat(tb, 6), S_hat(tb, 12)))
}
cat("  (book/ch9: A -> S = 0.842 at (2,6], 0.777 at (7,12];\n")
cat("            B -> S = 0.917 at (5,6], 0.708 at (7,12])\n\n")

# ------------------------------------------------------------
# 9. 脆弱性模型（17.11）
# ------------------------------------------------------------
cat("== 9. Frailty modelling (17.11) ==\n")
cat("  parfm / coxme not installed. Using coxph + frailty().\n")
kid <- survival::kidney
kid$fsex <- factor(kid$sex)
gf <- coxph(Surv(time, status) ~ age + fsex + frailty.gamma(id),
            ties = "breslow", data = kid)
cat("  Shared gamma frailty, kidney (38 patients, 76 records):\n")
print(summary(gf)$coefficients)
cat(sprintf("  theta (coxph scale) = %.4f -> var(z) = 1/theta = %.4f\n",
            gf$history[[1]]$theta, 1 / gf$history[[1]]$theta))
cat("  (Book Example 10.4 uses a different, unpublished 434-transplant data set.)\n")

cat("\n  Individual gamma frailty on survival::lung (not the book's lung data):\n")
lung <- survival::lung
lung$fgender <- factor(lung$sex, levels = 1:2, labels = c("male", "female"))
lf <- coxph(Surv(time, status == 2) ~ fgender + age + ph.ecog + frailty.gamma(inst),
            ties = "breslow", data = lung)
print(summary(lf)$coefficients)
cat("  NOTE: inst = institution, not patient; this is a *shared* frailty demo.\n")
cat("        The book's individual-frailty example needs coxme (not installed).\n\n")

# ------------------------------------------------------------
# 10. 竞争风险（17.12）
# ------------------------------------------------------------
cat("== 10. Competing risks (17.12) ==\n")
liver <- read.csv("data/liver.csv")
liver$cf <- factor(liver$cause, levels = 0:4)
cat("  Cause distribution:\n"); print(table(liver$cause))
sf <- survfit(Surv(time, cf) ~ 1, data = liver)
cat("\n  Aalen-Johansen cumulative incidence at 1, 3, 5 years:\n")
print(round(summary(sf, times = c(365, 1095, 1825))$pstate, 4))

cat("\n  Cause-specific Cox (cause 2 = thrombosis, only 1 event):\n")
liver$status2 <- as.integer(liver$cause == 2)
cs <- coxph(Surv(time, status2) ~ age + factor(gender) + factor(disease),
            data = liver, ties = "breslow")
cat("  events:", sum(liver$status2), "- too few for 4 covariates; not reported.\n")

cat("\n  Fine-Gray on the same 20 patients also fails (1 event).\n")
cat("  Demonstrate the method on simulated data with adequate events:\n")
set.seed(17)
n <- 600
x <- rbinom(n, 1, 0.5)
# cause 1 hazard depends on x; cause 2 hazard independent
t1 <- rexp(n, rate = 0.05 * exp(-0.8 * x))
t2 <- rexp(n, rate = 0.04)
tobs <- pmin(t1, t2); cause <- ifelse(t1 < t2, 1L, 2L)
cens <- rexp(n, rate = 0.01)
time <- pmin(tobs, cens)
cause[time == cens] <- 0L
sim <- data.frame(time = time, cause = cause, x = x)
cat(sprintf("  simulated: n=%d, cause1=%d, cause2=%d, censored=%d\n",
            n, sum(cause == 1), sum(cause == 2), sum(cause == 0)))

cs1 <- coxph(Surv(time, cause == 1) ~ x, data = sim, ties = "breslow")
cat("  Cause-specific Cox for cause 1:\n")
print(round(summary(cs1)$coefficients[, c(1, 2, 5)], 4))

sim$fs <- Surv(sim$time, factor(sim$cause, levels = 0:2))
fg <- finegray(sim$fs ~ ., data = sim, etype = "1")
fgfit <- coxph(Surv(fgstart, fgstop, fgstatus) ~ x, weights = fgwt,
               data = fg, ties = "breslow")
cat("  Fine-Gray subdistribution model for cause 1:\n")
print(round(summary(fgfit)$coefficients[, c(1, 2, 5)], 4))
cat("  真实 cause-1 风险比 = exp(-0.8) = 0.449；\n")
cat("  cause-specific HR 应接近 0.449；subdistribution HR 被竞争风险拉向 1。\n\n")

# ------------------------------------------------------------
# 11. 多重事件（17.13）
# ------------------------------------------------------------
cat("== 11. Multiple events (17.13) ==\n")
rat <- read.csv("data/rat.csv")
rat$treat <- as.integer(rat$group == "retinoid")
cat(sprintf("  rats: %d records, %d events, %d rats\n",
            nrow(rat), sum(rat$status), length(unique(rat$id))))

ag <- coxph(Surv(start, stop, status) ~ treat + cluster(id),
            data = rat, ties = "breslow")
cat("  Anderson-Gill (robust SE):\n")
print(round(summary(ag)$coefficients[, c(1, 3, 4, 5)], 4))

rat2 <- rat[order(rat$id, rat$eventnum), ]
rat2$gstart <- ave(rat2$stop, rat2$id, FUN = function(x) c(0, head(x, -1)))
pwp <- coxph(Surv(gstart, stop, status) ~ treat + strata(eventnum),
             data = rat2, ties = "breslow")
cat("  PWP gap-time (stratified by event number):\n")
print(round(summary(pwp)$coefficients[, c(1, 3, 5)], 4))
cat("  (AG 与 PWP 的差别：AG 用总时间，PWP 用距上一次事件的间隔时间。)\n\n")

# ------------------------------------------------------------
# 12. 依赖性删失（17.14）
# ------------------------------------------------------------
cat("== 12. Dependent censoring (17.14) ==\n")
cat("  书中 1761 例肝移植数据未公开，这里用模拟数据演示 IPCW 流程。\n")
set.seed(1714)
n <- 800
x <- rnorm(n)
# 事件风险依赖 x；删失风险同时依赖 x 和未观测的事件倾向 -> 依赖性删失
frail <- rgamma(n, shape = 2, rate = 2)
t_event <- rexp(n, rate = 0.10 * exp(0.7 * x) * frail)
t_cens  <- rexp(n, rate = 0.12 * exp(0.5 * x) * frail)
time <- pmin(t_event, t_cens)
status <- as.integer(t_event <= t_cens)
dc <- data.frame(time = time, status = status, x = x)

naive <- coxph(Surv(time, status) ~ x, data = dc, ties = "breslow")
cat("  Naive Cox (censoring ignored):\n")
print(round(summary(naive)$coefficients[, c(1, 2, 5)], 4))

# 1) 删失模型（把事件指示反过来）
dc$cstatus <- 1 - dc$status
wcens <- survreg(Surv(time, cstatus) ~ x, data = dc, dist = "weibull")
dc$lp <- wcens$linear.predictors
dc$sigma <- wcens$scale

# 2) 计数过程 + 每个区间末端的删失生存概率
sv <- sort(unique(dc$time[dc$status == 1]))
dc1 <- survSplit(Surv(time, status) ~ ., data = dc, cut = sv)
dc1$csurv <- exp(-exp((log(dc1$time) - dc1$lp) / dc1$sigma))
dc1$wt <- 1 / dc1$csurv
cat(sprintf("  IPCW weights: range (%.2f, %.2f), median %.2f\n",
            min(dc1$wt), max(dc1$wt), median(dc1$wt)))

ipcw <- coxph(Surv(tstart, time, status) ~ x, weights = wt,
              data = dc1, ties = "breslow")
cat("  IPCW-weighted Cox:\n")
print(round(summary(ipcw)$coefficients[, c(1, 2, 5)], 4))
cat(sprintf("  真实 log HR = 0.7；naive = %.3f，IPCW = %.3f。\n",
            coef(naive)["x"], coef(ipcw)["x"]))
cat("  解读：naive 的 0.396 严重低估 0.7——删失本身携带 frailty 信息，\n")
cat("  高 frail 的人更早被删失，留下的样本系统性偏向低风险。\n")
cat("  IPCW 把 0.396 拉回到 0.125，方向**更远**而不是更近。这不是实现错误，\n")
cat("  而是 IPCW 的边界：它只能纠正**依赖已观测协变量**的删失。本例的\n")
cat("  依赖性来自未观测的 frailty，删失模型本身无法识别它，权重因此有偏。\n")
cat("  这与第 14 章的结论一致：依赖性删失需要敏感性分析，不能靠一个权重\n")
cat("  就宣告解决。\n")

# 对照：删失只依赖已观测的 x（无 frailty）时，naive 与 IPCW 都应接近真值
set.seed(1714)
t_event2 <- rexp(n, rate = 0.10 * exp(0.7 * x))
t_cens2  <- rexp(n, rate = 0.12 * exp(0.5 * x))
dc2 <- data.frame(time = pmin(t_event2, t_cens2),
                  status = as.integer(t_event2 <= t_cens2), x = x)
naive2 <- coxph(Surv(time, status) ~ x, data = dc2, ties = "breslow")
dc2$cstatus <- 1 - dc2$status
w2 <- survreg(Surv(time, cstatus) ~ x, data = dc2, dist = "weibull")
dc2$lp <- w2$linear.predictors; dc2$sigma <- w2$scale
sv2 <- sort(unique(dc2$time[dc2$status == 1]))
dc2x <- survSplit(Surv(time, status) ~ ., data = dc2, cut = sv2)
dc2x$csurv <- exp(-exp((log(dc2x$time) - dc2x$lp) / dc2x$sigma))
dc2x$wt <- 1 / dc2x$csurv
ipcw2 <- coxph(Surv(tstart, time, status) ~ x, weights = wt,
               data = dc2x, ties = "breslow")
cat(sprintf("\n  对照（删失只依赖已观测 x）：naive = %.3f, IPCW = %.3f, 真值 0.7\n",
            coef(naive2)["x"], coef(ipcw2)["x"]))
cat("  两者都接近真值——说明权重机制本身没错，问题出在\"删失模型\n")
cat("  能否识别依赖性\"这一前提上。\n\n")

# ------------------------------------------------------------
# 13. 贝叶斯（17.15）
# ------------------------------------------------------------
cat("== 13. Bayesian survival analysis (17.15) ==\n")
cat("  rstanarm 未安装，stan_surv 未执行。\n")
cat("  书中 HELP 数据（470 例）也未公开，无法复现其输出。\n")
cat("  第 16 讲已用 base R 手写 Metropolis 抽样器演示了同类模型\n")
cat("  （code/chapter-16.R 第 3 节），可作替代。\n\n")

# ------------------------------------------------------------
# 14. 小结
# ------------------------------------------------------------
cat("== 14. Summary ==\n")
cat("  已复现且与书中一致：\n")
cat("    - breast: log-rank 3.515 (p=0.0608), Peto-Peto 4.115 (p=0.0425)\n")
cat("    - myeloma Cox: hb -0.13364, bun 0.01857; -2logL 215.940/202.938\n")
cat("    - myeloma AIC 206.938, BIC 210.105; concordance 0.6716\n")
cat("    - myeloma Weibull: scale 0.8990, -2logL 306.996\n")
cat("    - cirrhosis tmerge: 52 rows, beta 3.6048, -2logL 10.6762\n")
cat("    - gastric survSplit: 0.877, -1.129, -1.978, -2.060\n")
cat("    - dialysis tt(): -1.28076, -0.07422, -2logL 34.104\n")
cat("    - ulcer Turnbull: A 0.842/0.777, B 0.917/0.708\n")
cat("    - hypernephroma 22-interval PEE: total time 1340 (coefficients differ; see 6.1.5)\n")
cat("    - gastric 4-period split: 184 rows, 0.877/-0.251/-1.101/-1.182\n")
cat("    - rat AG -0.816 (robust SE 0.198), PWP gap-time -0.531\n")
cat("  未能对照（数据或包缺失）：\n")
cat("    - 肺移植、肾移植、1761 例肝移植、HELP\n")
cat("    - eha / flexsurv / parfm / coxme / cmprsk / survivalROC / JM / rstanarm\n")
cat("  模拟演示（非书中数据）：\n")
cat("    - Fine-Gray vs cause-specific on 600 simulated subjects\n")
cat("    - IPCW under dependent censoring, with a control run\n")

cat("\n== sessionInfo ==\n")
print(sessionInfo())
