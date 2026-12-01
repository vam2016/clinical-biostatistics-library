# chapter-03.R — 《Bayesian Designs for Phase I–II Clinical Trials》第 3 章复算
# 内容：病态先验的诱导分布、beta 后验概率、由专家取值反解超均值、
#       近似 ESS 的 beta 矩匹配、伪抽样算法的教学实现、表 3.1 的行和检查。
# 只使用 base R，不依赖第三方包。
# 运行：Rscript code/chapter-03.R

cat("== 1. beta(.10,.90) 先验 + 3/3 毒性：后验概率 ==\n")
cat(sprintf("Pr(pi > .10 | 3/3) = %.3f\n", 1 - pbeta(.10, 3.1, .90)))
cat(sprintf("Pr(pi > .20 | 3/3) = %.3f\n", 1 - pbeta(.20, 3.1, .90)))
cat(sprintf("Pr(pi > .30 | 3/3) = %.3f\n", 1 - pbeta(.30, 3.1, .90)))
cat("与原书 p.45 的 .999 / .994 / .98 一致。\n")

cat("\n== 2. 诱导先验：pi_T(x) 在 0 与 1 附近的概率质量 ==\n")
set.seed(20261114)
M <- 1e6
induced <- function(ma, mb, va, vb, x) {
  a <- rnorm(M, ma, sqrt(va))
  b <- exp(rnorm(M, mb, sqrt(vb)))
  p <- plogis(a + b * x)
  c(mean = mean(p), sd = sd(p),
    lo = mean(p < .01), hi = mean(p > .99),
    mid = mean(p > .10 & p < .90))
}
cat("x = -2 处，三种 sigma^2（先验均值取 0）：\n")
cat(sprintf("%10s %8s %8s %10s %10s %10s\n",
            "sigma^2", "mean", "sd", "P(<.01)", "P(>.99)", "P(.1-.9)"))
for (s2 in c(.25, 9, 10000)) {
  v <- induced(0, 0, s2, s2, -2)
  cat(sprintf("%10.2f %8.3f %8.3f %10.3f %10.3f %10.3f\n",
              s2, v[1], v[2], v[3], v[4], v[5]))
}
cat("\n「三只小熊」先验 alpha~N(-1.51,9), log(beta)~N(-.44,9)：\n")
for (x in c(-2, 0, 2)) {
  v <- induced(-1.51, -.44, 9, 9, x)
  cat(sprintf("x=%2d: mean=%.3f sd=%.3f P(<.01)=%.3f P(>.99)=%.3f P(.1-.9)=%.3f\n",
              x, v[1], v[2], v[3], v[4], v[5]))
}
cat("要点：sigma^2=10000 时，x=-2 处约 73% 质量在 .01 以下、25% 在 .99 以上，\n")
cat("只有约 1% 落在 (.10,.90)；所谓「无信息」在概率尺度上远非无信息。\n")

cat("\n== 3. 由两个专家取值反解 logistic 超均值（plug-in） ==\n")
solve_logit <- function(x1, p1, x2, p2) {
  A <- rbind(c(1, x1), c(1, x2))
  solve(A, qlogis(c(p1, p2)))
}
tox <- solve_logit(2, .25, 5, .75)
eff <- solve_logit(2, .10, 5, .40)
cat(sprintf("毒性(.25 at x=2, .75 at x=5): alpha = %.4f, beta = %.4f\n", tox[1], tox[2]))
cat(sprintf("疗效(.10 at x=2, .40 at x=5): alpha = %.4f, beta = %.4f\n", eff[1], eff[2]))
cat(sprintf("毒性曲线在 x=2/5 的取值: %.3f / %.3f\n",
            plogis(tox[1] + tox[2] * 2), plogis(tox[1] + tox[2] * 5)))
cat(sprintf("疗效曲线在 x=2/5 的取值: %.3f / %.3f\n",
            plogis(eff[1] + eff[2] * 2), plogis(eff[1] + eff[2] * 5)))
cat("原书 p.50 把毒性的 alpha 印成 +2.56234；按方程应为 -2.5634（见问题记录）。\n")

cat("\n== 4. ESS 例子：中心化对数剂量与近似 ESS ==\n")
d <- c(100, 200, 300, 400, 500, 600)
x <- log(d) - mean(log(d))
cat("中心化对数剂量 x:", paste(sprintf("%.4f", x), collapse = "  "), "\n")
pl <- solve_logit(x[2], .25, x[5], .75)
cat(sprintf("plug-in 超均值: alpha = %.4f, beta = %.4f（原书印 -0.1313 / 2.3890）\n", pl[1], pl[2]))

# 精确的 E[pi]（把 alpha, beta 的方差 4 积分进去）用 Gauss-Hermite 求积
gh <- function(n = 80) {
  i <- 1:(n - 1); bb <- sqrt(i / 2)
  J <- diag(0, n); J[cbind(i, i + 1)] <- bb; J[cbind(i + 1, i)] <- bb
  e <- eigen(J, symmetric = TRUE)
  list(x = e$values, w = e$vectors[1, ]^2 * sqrt(pi))
}
Q <- gh(80)
epi <- function(ma, mb, xx, va = 4, vb = 4) {
  a <- ma + sqrt(2 * va) * Q$x
  b <- mb + sqrt(2 * vb) * Q$x
  sum(Q$w * outer(a, b, function(aa, bb) plogis(aa + bb * xx)) %*% Q$w) / sqrt(pi)
}
obj <- function(p) sum(c(epi(p[1], p[2], x[2]) - .25,
                         epi(p[1], p[2], x[5]) - .75)^2)
o <- optim(c(0, 2), obj, method = "BFGS", control = list(reltol = 1e-14))
cat(sprintf("精确 E[pi]=.25/.75 的解: alpha = %.4f, beta = %.4f\n", o$par[1], o$par[2]))

ess_mc <- function(ma, mb, va, vb, K = 2e6) {
  a <- rnorm(K, ma, sqrt(va)); b <- rnorm(K, mb, sqrt(vb))
  apply(sapply(x, function(xx) {
    p <- plogis(a + b * xx)
    c(mu = mean(p), v = var(p))
  }), 2, function(z) z["mu"] * (1 - z["mu"]) / z["v"] - 1)
}
cat("按 plug-in 超均值、方差 4 的逐剂量近似 ESS：\n")
print(round(ess_mc(pl[1], pl[2], 4, 4), 3))
cat(sprintf("平均近似 ESS = %.3f（原书用 Morita 完整构造报告 2.3）\n",
            mean(ess_mc(pl[1], pl[2], 4, 4))))
cat("按精确 E[pi] 超均值的平均近似 ESS：\n")
cat(sprintf("%.3f（与 plug-in 口径不同，见问题记录）\n",
            mean(ess_mc(o$par[1], o$par[2], 4, 4))))

cat("\n== 5. 四参数 I–II 模型：方差 3 时的平均近似 ESS ==\n")
set.seed(7)
x6 <- 1:6
pars <- list(T = c(-2.5634, .7324), E = c(-3.3917, .5972))
ess4 <- c()
for (k in names(pars)) {
  a <- rnorm(1e6, pars[[k]][1], sqrt(3))
  b <- rnorm(1e6, pars[[k]][2], sqrt(3))
  for (xx in x6) {
    p <- plogis(a + b * xx)
    ess4 <- c(ess4, mean(p) * (1 - mean(p)) / var(p) - 1)
  }
}
cat("12 个 ESS 值:", paste(sprintf("%.3f", ess4), collapse = "  "), "\n")
cat(sprintf("平均近似 ESS = %.3f（原书报告 .72；差异见问题记录）\n", mean(ess4)))

cat("\n== 6. 伪抽样算法：教学实现（用 glm 的 MLE 近似扩散先验下的后验均值） ==\n")
set.seed(20261114)
xs <- -2:2
pe <- c(.05, .10, .20, .30, .45)
Mp <- 500; nper <- 100
res <- matrix(NA_real_, Mp, 2)
for (m in 1:Mp) {
  y <- rbinom(length(xs), nper, pe)
  fit <- glm(cbind(y, nper - y) ~ xs, family = binomial)
  res[m, ] <- coef(fit)
}
cat(sprintf("M=%d 个伪数据集，每个剂量 %d 例：\n", Mp, nper))
cat(sprintf("alpha 的伪后验均值平均 = %.3f（原书 -1.51）\n", mean(res[, 1])))
cat(sprintf("log(beta) 的伪后验均值平均 = %.3f（原书 -.44）\n", mean(log(res[, 2]))))
cat("注意：本实现用 glm 的 MLE 代替「扩散伪先验 + 大样本后验均值」，\n")
cat("是教学近似，不是 Morita/Thall 原算法，也不冒充作者程序输出。\n")

cat("\n== 7. 用平均近似 ESS 校准超方差（三只小熊先验） ==\n")
set.seed(1)
ma <- mean(res[, 1]); mb <- mean(log(res[, 2]))
for (s2 in c(3, 5, 7, 9, 12)) {
  a <- rnorm(2e5, ma, sqrt(s2)); b <- exp(rnorm(2e5, mb, sqrt(s2)))
  e <- sapply(xs, function(xx) {
    p <- plogis(a + b * xx)
    mean(p) * (1 - mean(p)) / var(p) - 1
  })
  cat(sprintf("sigma^2=%2d: 平均近似 ESS = %.3f\n", s2, mean(e)))
}
cat("按本讲的 beta 矩匹配，ESS=.7 大致对应 sigma^2 约 7–8；\n")
cat("原书报告 sigma^2=9 时 ESS=.7。两种口径不可混用。\n")

cat("\n== 8. 表 3.1 的行和检查（百分比四舍五入，行和不必恰为 100） ==\n")
tab31 <- list(
  S1 = rbind(`10,000` = c(29, 16, 6, 4, 14, 32),
             `.25` = c(5, 2, 2, 4, 87, 0),
             `9` = c(25, 37, 20, 6, 2, 11)),
  S2 = rbind(`10,000` = c(31, 8, 3, 1, 6, 50),
             `.25` = c(12, 5, 5, 6, 72, 0),
             `9` = c(35, 27, 8, 2, 1, 28)),
  S3 = rbind(`10,000` = c(4, 0, 0, 0, 0, 95),
             `.25` = c(53, 5, 5, 4, 12, 21),
             `9` = c(11, 1, 0, 0, 0, 88))
)
for (s in names(tab31)) {
  cat(s, ":\n", sep = "")
  print(cbind(tab31[[s]], sum = rowSums(tab31[[s]])))
}
cat("表 3.1 是原书模拟结果，本机没有 dfcrm 与作者模拟程序，未复跑；\n")
cat("这里只转录并对每行求和，提醒读者不要把行和 99/101 当成错误。\n")
