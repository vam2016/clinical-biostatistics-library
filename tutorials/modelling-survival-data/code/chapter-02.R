# 第 2 章　非参数方法：可复现的计算
#
# 运行环境：R 4.6.0，survival 包（随 R 发行版）。
# 本脚本已实际运行；下面每条 cat() 的输出与讲义正文中的数字一一对应。
#
# 数据：data/iud.csv、data/breast.csv、data/myeloma.csv
# 由原书表 1.1–1.4 提取，已与 PDF 逐行核对。

suppressMessages(library(survival))

iud <- read.csv("data/iud.csv")
breast <- read.csv("data/breast.csv")
breast$group <- factor(breast$group, levels = c("negative", "positive"))
myeloma <- read.csv("data/myeloma.csv")

## ---- 1. Kaplan-Meier 与 Greenwood 标准误（例 2.3、2.5） ----
fit_iud <- survfit(Surv(time, status) ~ 1, data = iud)
cat("== IUD: KM 跳跃点 ==\n")
print(summary(fit_iud))

cat("\nS(30) =", round(summary(fit_iud, times = 30)$surv, 4),
    " se =", round(summary(fit_iud, times = 30)$std.err, 4), "\n")
cat("S(59) =", round(summary(fit_iud, times = 59)$surv, 4),
    " se =", round(summary(fit_iud, times = 59)$std.err, 4), "\n")
cat("中位数 =", summary(fit_iud)$table["median"], "\n")

## ---- 2. 寿命表估计（例 2.2，表 2.1） ----
# 按 0-12, 12-24, ..., 60-96 月分组
brk <- c(0, 12, 24, 36, 48, 60, 96)
grp <- cut(myeloma$time, breaks = brk, right = FALSE, include.lowest = TRUE)
d <- tapply(myeloma$status == 1, grp, sum)
c_ <- tapply(myeloma$status == 0, grp, sum)
n <- length(myeloma$time) - c(0, cumsum(d + c_)[-length(d)])
nprime <- n - c_ / 2
Sstar <- c(1, cumprod((nprime - d) / nprime))[seq_along(d)]
cat("\n== 骨髓瘤: 寿命表 ==\n")
print(data.frame(interval = levels(grp), d = as.integer(d), c = as.integer(c_),
                 n = as.integer(n), nprime = nprime,
                 q = round((nprime - d) / nprime, 4), S = round(Sstar, 4)),
      row.names = FALSE)

## ---- 3. log-rank / Wilcoxon / Peto-Peto（例 2.12–2.14） ----
cat("\n== 乳腺癌: 三种检验 ==\n")
for (rho in c(0, 1)) {
  sd <- survdiff(Surv(time, status) ~ group, data = breast, rho = rho)
  cat(sprintf("rho = %.0f : W = %.3f, P = %.4f\n", rho, sd$chisq,
              pchisq(sd$chisq, 1, lower.tail = FALSE)))
}
cat("观察死亡数（阴性, 阳性）:", survdiff(Surv(time, status) ~ group, data = breast)$obs, "\n")
cat("期望死亡数（阴性, 阳性）:",
    round(survdiff(Surv(time, status) ~ group, data = breast)$exp, 3), "\n")

## ---- 4. 中位数与百分位数（2.5 节） ----
# survfit 的 summary() 只给中位数；其他百分位数用 quantile() 从 KM 曲线读出
cat("\n== IUD: 百分位数 ==\n")
q <- quantile(fit_iud, probs = c(0.25, 0.5, 0.75))
print(round(q$quantile, 1))

## ---- 5. 风险函数估计（2.4.2 节） ----
# h(t_j) = d_j / (n_j * tau_j)，tau_j 为到下一个事件时间的间隔
km <- summary(fit_iud)
h <- km$n.event / (km$n.risk * c(diff(km$time), NA))
cat("\n== IUD: KM 型风险估计（最后一行 NA，因最后区间开放）==\n")
print(data.frame(t = km$time, n = km$n.risk, d = km$n.event,
                 h = round(h, 4)), row.names = FALSE)
