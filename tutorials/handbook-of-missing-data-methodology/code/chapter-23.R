# 第 23 章 抽样调查中的缺失数据
# 教学实现，不是原书代码。原书不附调查数据，本章也没有可复现的数值示例；
# 本脚本用三个教学构造检查本章的机制：
#   1. 简单随机 / 调整格 / 最近邻热卡的偏倚与 RMSE（MAR，应答依赖 X）；
#   2. 调整格随协变量数目增加而稀疏（Poisson 近似）；
#   3. Rubin 规则的 T/W 随填补间方差占比与填补次数 M 的变化。
.libPaths(c("/Users/lerist/work/Rlib", .libPaths()))

cat("== 1. 热卡填补的偏倚与 RMSE（教学构造，非原书数据）==\n")
set.seed(20261120)
N <- 20000; n <- 300; R <- 400
xpop <- runif(N)
ypop <- 2 + 4 * xpop + rnorm(N)
p_resp <- function(x) plogis(-0.6 + 2.2 * x)
cat(sprintf("总体：Y = 2 + 4X + N(0,1)，X ~ U(0,1)；平均应答概率 %.3f\n",
            mean(p_resp(xpop))))
res <- matrix(NA_real_, R, 4)
miss <- numeric(R)
for (b in 1:R) {
  idx <- sample.int(N, n)
  x <- xpop[idx]; y <- ypop[idx]
  target <- mean(y)                    # 以样本均值为目标，隔离填补偏倚
  r <- runif(n) < p_resp(x)
  if (sum(r) < 30 || sum(!r) < 10) { next }
  obs <- which(r); mis <- which(!r)
  yobs <- y[obs]; xobs <- x[obs]

  cc <- mean(yobs)

  hd <- mean(c(yobs, sample(yobs, length(mis), replace = TRUE)))

  q <- cut(x, breaks = quantile(x, probs = 0:4/4), include.lowest = TRUE)
  imp_cell <- numeric(length(mis))
  for (k in seq_along(mis)) {
    donors <- which(r & q == q[mis[k]])
    if (!length(donors)) donors <- obs
    imp_cell[k] <- y[sample(donors, 1)]
  }
  cell <- mean(c(yobs, imp_cell))

  imp_nn <- numeric(length(mis))
  for (k in seq_along(mis)) {
    d <- abs(xobs - x[mis[k]])
    imp_nn[k] <- yobs[which.min(d)]
  }
  nn <- mean(c(yobs, imp_nn))

  res[b, ] <- c(cc, hd, cell, nn) - target
  miss[b] <- mean(!r)
}
ok <- complete.cases(res)
res <- res[ok, ]
methods <- c("完整病例 CC", "简单随机热卡", "调整格热卡", "最近邻热卡")
cat(sprintf("有效重复 %d 次；平均缺失比例 %.1f%%\n", nrow(res),
            100 * mean(miss[ok])))
cat(sprintf("%-24s %10s %10s\n", "方法", "偏倚", "RMSE"))
for (j in 1:4) {
  cat(sprintf("%-24s %10.3f %10.3f\n", methods[j],
              mean(res[, j]), sqrt(mean(res[, j]^2))))
}
cat("读法：CC 与简单随机热卡都被应答机制拉向高 X（高 Y）的应答者；\n")
cat("调整格用 X 分层后偏倚大幅下降；最近邻在每个无应答者附近借值，偏倚接近 0。\n\n")

cat("== 2. 调整格的组合爆炸（Poisson 近似，教学构造）==\n")
cat("假设 n = 300、应答率 60%、每个协变量二分类且独立。\n")
cat(sprintf("%6s %10s %12s %12s\n", "协变量数", "格数", "每格期望应答", "空格概率"))
for (p in c(2, 4, 6, 8, 10)) {
  cells <- 2^p
  lambda <- 300 * 0.6 / cells
  cat(sprintf("%6d %10d %12.2f %12.3f\n", p, cells, lambda, exp(-lambda)))
}
cat("读法：10 个二分类协变量就有 1024 格，平均每格 0.18 个应答者，\n")
cat("大多数无应答者所在格没有供体；这正是 23.6.1 的稀疏问题。\n\n")

cat("== 3. Rubin 规则：T/W 随填补间方差占比与 M 的变化 ==\n")
cat("设 W = 1，b = B/(W+B) 为填补间方差占总方差的比例；\n")
cat("T/W = 1 + (1 + 1/M) * b/(1 - b)。\n")
cat(sprintf("%8s %10s %10s %10s %10s\n", "b", "M=5", "M=10", "M=20", "M=Inf"))
for (b in c(0.1, 0.3, 0.5)) {
  vals <- sapply(c(5, 10, 20, Inf), function(M) {
    if (is.infinite(M)) 1 + b / (1 - b) else 1 + (1 + 1/M) * b / (1 - b)
  })
  cat(sprintf("%8.2f %10.3f %10.3f %10.3f %10.3f\n", b, vals[1], vals[2], vals[3], vals[4]))
}
cat("读法：b 越大，填补间方差越重要；M 从 5 增到 10 的收益远大于 10 增到 20；\n")
cat("M=Inf 时 T/W = 1/(1-b)，是 M 有限时永远达不到的下界。\n\n")

cat("== 4. 一个手算的 Rao–Shao 均值（教学构造）==\n")
r <- 6; n2 <- 10
ybar_r <- 3.5
ybar_nr <- 4.25
ybar_hd <- (r * ybar_r + (n2 - r) * ybar_nr) / n2
cat(sprintf("r=%d, n=%d, 应答者均值=%.2f, 填补值均值=%.2f\n", r, n2, ybar_r, ybar_nr))
cat(sprintf("ybar_HD = (6*3.5 + 4*4.25)/10 = %.3f\n", ybar_hd))
cat("读法：这就是公式 ybar_HD = (1/n)(r*ybar_r + (n-r)*ybar_nr) 的直接代入。\n\n")

cat("全部完成。只使用 base R；所有模拟均为教学构造，不是原书数据。\n")
