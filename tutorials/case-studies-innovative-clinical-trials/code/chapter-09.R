# ============================================================
# 第 9 章 借助 BART 扩展纳入历史数据预测 Ⅲ 期结果
# 复算脚本（R 4.6.0 实跑）
#
# 原书数据：表 9.1（印刷 166）、案例中位数（印刷 169）。
# 本脚本做五件事：
#   1. 逐格转录表 9.1，并核对“每列最好=1.00”；
#   2. 复算 BART/CoxBART 的 log-Gamma 叶值先验算术；
#   3. 实现 S1/S2/S3 的真实风险，检查 S3 的风险比是否随时间变；
#   4. 用“Cox 线性 + 样条”作为教学代理，演示非线性协变量
#      效应下线性 Cox 的 IMSE 退化；
#   5. 复算案例的 281/69 对、5000 样本、12.2/22.0、9.8、80.3%。
#
# 重要声明：
#   原书没有给出 CoxBART/BART 代码、模拟种子、S2 的基线 h(t)、
#   受试者级数据；本机也没有 BART/dbarts/randomForestSRC。
#   第 3、4 部分是教学复算/代理，不是原书表 9.1 的复现；
#   表 9.1 的数字只做转录与相对差值核对。
# ============================================================

cat("== 1. 表 9.1：积分 MSE（相对最好者）与平均时间 ==\n")
# 印刷 166。列：平均时间（分钟）、治疗 IMSE 均值/中位、对照 IMSE 均值/中位
t91 <- data.frame(
  scenario = rep(c("S1","S2","S3"), each = 4),
  method   = rep(c("CoxBART","RSF","CoxLinear0","CoxLinear"), 3),
  time     = c(2.45, 5.03, 0.06, 0.06,
               3.31, 2.66, 0.01, 0.01,
               3.38, 2.75, 0.01, 0.02),
  trt_mean = c(1.04, 1.25, 1.00, 1.46,
               1.05, 1.04, 1.00, 1.58,
               1.00, 1.21, 2.36, 1.24),
  trt_med  = c(1.00, 1.54, 1.26, 1.83,
               1.00, 1.26, 1.25, 2.00,
               1.00, 1.20, 2.40, 1.36),
  ctl_mean = c(1.00, 1.44, 2.27, 1.15,
               1.00, 1.45, 2.55, 1.79,
               1.27, 1.00, 1.88, 1.23),
  ctl_med  = c(1.00, 1.45, 2.33, 1.20,
               1.00, 1.50, 2.67, 1.81,
               1.19, 1.00, 1.93, 1.92)
)
cat("完整转录：\n")
print(t91, row.names = FALSE)

cat("\n核对每列最小值（应全为 1.00）：\n")
for (sc in c("S1","S2","S3")) {
  d <- subset(t91, scenario == sc)
  mins <- sapply(d[c("trt_mean","trt_med","ctl_mean","ctl_med")], min)
  cat(sprintf("  %s：治疗均值 %.2f（%s）；治疗中位 %.2f（%s）；",
              sc, mins["trt_mean"], d$method[which.min(d$trt_mean)],
              mins["trt_med"],  d$method[which.min(d$trt_med)]))
  cat(sprintf("对照均值 %.2f（%s）；对照中位 %.2f（%s）\n",
              mins["ctl_mean"], d$method[which.min(d$ctl_mean)],
              mins["ctl_med"],  d$method[which.min(d$ctl_med)]))
}
cat("\n关键格的 nuance：\n")
cat(sprintf("  S1 治疗均值：CoxBART %.2f vs CoxLinear0 %.2f（CoxBART 不是第一）\n",
            t91$trt_mean[1], t91$trt_mean[3]))
cat(sprintf("  S2 治疗均值：CoxBART %.2f vs CoxLinear0 %.2f；RSF %.2f\n",
            t91$trt_mean[5], t91$trt_mean[7], t91$trt_mean[6]))
cat(sprintf("  S3 对照均值：RSF %.2f，CoxBART %.2f；对照中位 RSF %.2f，CoxBART %.2f\n",
            t91$ctl_mean[10], t91$ctl_mean[9], t91$ctl_med[10], t91$ctl_med[9]))
cat("  读法：1.00 是“该列最好”的基准，不是 100% 准确率；>1 是更差的倍数。\n")

cat("\n== 2. BART / CoxBART 的叶值先验算术 ==\n")
M <- 50
sigma_mu <- 1.5 / sqrt(M)
alpha0 <- 1 / sigma_mu^2 + 0.5
beta0  <- 1 / sigma_mu^2
cat(sprintf("M=%d：sigma_mu=1.5/sqrt(M)=%.4f\n", M, sigma_mu))
cat(sprintf("近似：alpha=%.3f，beta=%.3f；E[log mu]=%.4f，Var=%.4f\n",
            alpha0, beta0, digamma(alpha0) - log(beta0), trigamma(alpha0)))
# 精确解：trigamma(alpha)=sigma_mu^2, beta=exp(digamma(alpha))
f <- function(a) trigamma(a) - sigma_mu^2
alpha_ex <- uniroot(f, c(1.1, 200))$root
beta_ex  <- exp(digamma(alpha_ex))
cat(sprintf("精确：alpha=%.4f，beta=%.4f；E[log mu]=%.4f，Var=%.4f\n",
            alpha_ex, beta_ex, digamma(alpha_ex) - log(beta_ex), trigamma(alpha_ex)))
cat(sprintf("M*sigma_mu^2=%.3f；log 风险尺度 95%% 范围约 %.2f 到 %.2f，HR %.3f 到 %.2f\n",
            M * sigma_mu^2, -1.96 * sqrt(M) * sigma_mu, 1.96 * sqrt(M) * sigma_mu,
            exp(-1.96 * sqrt(M) * sigma_mu), exp(1.96 * sqrt(M) * sigma_mu)))
cat("注意：log-Gamma 的支撑为正，E[mu]>0；log(beta)=digamma(alpha) 实际是 E[log mu]=0，\n")
cat("      不是 E[mu]=0。原书“mean 0”的表述不严谨。\n")

cat("\n== 3. S1/S2/S3 的真实风险与 S3 的 PH 检查 ==\n")
# 特征生成（印刷 163–164）
gen_x <- function(n, seed = NULL) {
  if (!is.null(seed)) set.seed(seed)
  x1 <- runif(n); x2 <- runif(n); x3 <- runif(n)
  px <- plogis(0.1 * x1 * x3 + abs(x2 - 1) - 0.5)
  x4 <- rbinom(n, 1, px)
  x5 <- rbinom(n, 1, 0.5)
  x6 <- runif(n); x7 <- runif(n); x8 <- runif(n); x9 <- runif(n); x10 <- runif(n)
  data.frame(x1, x2, x3, x4, x5, x6, x7, x8, x9, x10)
}
set.seed(20260909)
chk <- gen_x(200000)
cat(sprintf("p_x 模拟范围：%.2f 到 %.2f（原书约 0.38–0.64）\n",
            min(plogis(0.1 * chk$x1 * chk$x3 + abs(chk$x2 - 1) - 0.5)),
            max(plogis(0.1 * chk$x1 * chk$x3 + abs(chk$x2 - 1) - 0.5))))

f_ctr <- function(x) {
  sin(pi * x$x1 * x$x2) + 2 * (x$x3 - 0.5)^2 + x$x4 + 0.5 * x$x5
}
f_trt <- function(x) {
  0.5 * (sin(pi * x$x1) + sin(pi * x$x2)) -
    2.5 * (x$x3 - 0.5)^2 - 1.2 * x$x4 + 0.5 * x$x5 * x$x2^2
}
xone <- gen_x(1, seed = 99)
cat(sprintf("示例 x 的 f_ctr=%.3f，f_trt=%.3f\n", f_ctr(xone), f_trt(xone)))

# S3：按“rate=kappa、第二参数=shape”的读法（与“强违背 PH”一致）
x7 <- 0.3
kap <- 0.7 + 1.3 * x7
s_ctr <- 1 + 0.25 * sum(as.numeric(xone[1, 1:6])) + 2.5 * x7
s_trt <- 1.25 + 0.25 * (xone$x1 + 0.4 * xone$x2 + 1.5 * xone$x3 +
                        1.2 * xone$x4 + xone$x5 + xone$x6) + 4 * x7
cat(sprintf("S3 示例：kappa=%.3f，shape_ctr=%.3f，shape_trt=%.3f\n",
            kap, s_ctr, s_trt))
cat("S3 风险比 h_trt/h_ctr（rate=kappa, shape=第二参数）：\n")
for (tt in c(1, 5, 10, 20)) {
  h_ctr <- kap * s_ctr * tt^(s_ctr - 1)
  h_trt <- kap * s_trt * tt^(s_trt - 1)
  cat(sprintf("  t=%2d：%.3f\n", tt, h_trt / h_ctr))
}
cat("若把第二参数当真正的 scale、两臂 shape 都是 kappa，则风险比恒为\n")
cat(sprintf("  (s_ctr/s_trt)^kappa = %.3f，不随时间变（PH 反而成立）。\n",
            (s_ctr / s_trt)^kap))
cat("这正是原书参数命名的歧义；按作者“strongly violates PH”的意图，\n")
cat("本脚本采用 rate=kappa、第二参数=shape 的读法。\n")

cat("\n== 4. 教学代理：S1 下线性 Cox vs 样条 Cox（不是 CoxBART）==\n")
suppressPackageStartupMessages({library(survival); library(splines)})

sim_s1_arm <- function(arm, n = 300, cens_rate = 0.08, seed = NULL) {
  if (!is.null(seed)) set.seed(seed)
  x <- gen_x(n)
  f <- if (arm == "ctr") f_ctr(x) else f_trt(x)
  T <- rexp(n, rate = exp(f))
  C <- rexp(n, rate = cens_rate)
  Y <- pmin(T, C); delta <- as.integer(T <= C)
  list(data = cbind(Y = Y, delta = delta, x), f = f, x = x)
}

fit_three <- function(d) {
  f0 <- coxph(Surv(Y, delta) ~ x4, data = d)
  f1 <- coxph(Surv(Y, delta) ~ x1 + x2 + x3 + x4 + x5 + x6 + x7 + x8 + x9 + x10,
               data = d)
  # 只对强非线性的 x1–x3 用样条，其余保持线性；全部变量都上样条会过拟合
  fs <- coxph(Surv(Y, delta) ~ ns(x1, 3) + ns(x2, 3) + ns(x3, 3) + x4 + x5 +
                x6 + x7 + x8 + x9 + x10,
               data = d)
  list(lin0 = f0, lin = f1, spl = fs)
}

pred_surv <- function(fit, newx, grid) {
  bh <- basehaz(fit, centered = FALSE)
  idx <- findInterval(grid, bh$time)
  H0 <- ifelse(idx == 0, 0, bh$hazard[pmax(1, idx)])
  lp <- predict(fit, newdata = newx, type = "lp", reference = "zero")
  exp(-outer(exp(lp), H0))
}

run_arm <- function(arm, R = 80, n = 300, n_test = 100) {
  imse <- matrix(NA_real_, R, 3)
  colnames(imse) <- c("CoxLinear0", "CoxLinear", "CoxSpline")
  for (r in 1:R) {
    seed <- 10000 + 100 * (arm == "trt") + r
    d <- sim_s1_arm(arm, n, seed = seed)
    test <- sim_s1_arm(arm, n_test, seed = seed + 5000)
    grid <- seq(0, max(d$data[, "Y"]), length.out = 500)
    fits <- fit_three(as.data.frame(d$data))
    truth <- exp(-outer(exp(test$f), grid))
    for (j in 1:3) {
      fit <- fits[[j]]
      Shat <- pred_surv(fit, test$x, grid)
      diffsq <- (Shat - truth)^2
      imse[r, j] <- mean(apply(diffsq, 1, function(z) {
        sum((z[-1] + z[-length(z)]) / 2 * diff(grid))
      }))
    }
  }
  data.frame(
    method = colnames(imse),
    mean = colMeans(imse),
    median = apply(imse, 2, median)
  )
}

cat("运行 S1 代理模拟（每臂 80 次重复，N=300，测试 N'=100，网格 500）……\n")
set.seed(20260909)
res_ctr <- run_arm("ctr")
res_trt <- run_arm("trt")
for (nm in c("对照", "治疗")) {
  rr <- if (nm == "对照") res_ctr else res_trt
  rr$rel_mean <- rr$mean / min(rr$mean)
  rr$rel_median <- rr$median / min(rr$median)
  cat(sprintf("S1 %s组（相对最好者，最好=1.00）：\n", nm))
  print(rr[, c("method", "mean", "rel_mean", "median", "rel_median")],
        row.names = FALSE, digits = 3)
}
cat("说明：这是“线性 Cox + 自然样条”的教学代理，不是 CoxBART/RSF；\n")
cat("      它只演示：真实 f 含交互/二次/三角函数时，线性 Cox 的 IMSE 会退化，\n")
cat("      灵活的非线性模型能改善。代理数字不能与表 9.1 逐格对照。\n")

cat("\n== 5. 案例算术与教学分位数 ==\n")
n_hist_pair <- 281; n_int_pair <- 69
cat(sprintf("历史：%d 对 = %d 人；内部：%d 对 = %d 人；总计 %d 对 = %d 人\n",
            n_hist_pair, 2 * n_hist_pair, n_int_pair, 2 * n_int_pair,
            n_hist_pair + n_int_pair, 2 * (n_hist_pair + n_int_pair)))
cat("每位患者 5000 个后验样本；97.5% 质量在 0 以上是后验预测描述，不是 p 值。\n")
med_ctl <- 12.2; med_trt <- 22.0
cat(sprintf("中位生存：对照 %.1f，治疗 %.1f；差值 %.1f 个月；相对提高 %.1f%%\n",
            med_ctl, med_trt, med_trt - med_ctl,
            100 * (med_trt - med_ctl) / med_ctl))

cat("\n教学 Weibull 分位数（仅中位数 12.2/22.0 是原书数字）：\n")
qs <- c(0.9, 0.75, 0.5, 0.25, 0.1)
shape_ctl <- 1.8; shape_trt <- 1.2
weib_quant <- function(med, k, q) {
  lam <- med / (log(2))^(1 / k)
  lam * (-log(q))^(1 / k)
}
q_ctl <- weib_quant(med_ctl, shape_ctl, qs)
q_trt <- weib_quant(med_trt, shape_trt, qs)
qtab <- data.frame(分位 = paste0((1 - qs) * 100, "%"),
                   对照月 = round(q_ctl, 1),
                   治疗月 = round(q_trt, 1),
                   差值月 = round(q_trt - q_ctl, 1))
print(qtab, row.names = FALSE)
cat("注意：除 50% 行的 12.2/22.0 外，其余分位点是教学重建，不是原书数值；\n")
cat("      原书只对 10%/25%/50%/75%/90% 做定性描述。\n")

cat("\n完成。表 9.1 为原书转录；先验算术、S3 PH 检查、Cox 代理与教学分位数均明确标注。\n")
