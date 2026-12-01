# chapter-18.R —— 第 18 章 贝叶斯敏感性分析（Hogan, Daniels & Hu）
#
# 说明：
# 1. 本脚本是「教学实现，不是原书代码」。原书没有给出可运行代码，CTQ 研究的
#    受试者级数据也未公开；本脚本只使用表 18.1、表 18.4 的汇总数字。
# 2. 加法模型（表 18.2）的后验可以精确抽样：给定平坦先验，
#       mu1 | Data ~ Beta(31, 67)，pi | Data ~ Beta(97, 52)，
#    且 Delta | mu1 的后验等于其先验（不可识别），故可直接 Monte Carlo。
# 3. 乘性模型（表 18.3）对 alpha1 的后验用一维网格 + 逆 CDF 抽样；
#    似然为 30*alpha1 - 96*log(1+exp(alpha1))，先验 N(0, 10^6) 近似平坦。
# 4. 第 5 节用 Table 18.4 的汇总统计量核对表 18.5 中「治疗效应后验 SD 放大
#    4-6 倍」的说法：只做先验诱导方差的一阶解析核算，不含抽样变异。
# 5. 运行环境：R 4.6.0，仅用 base R。运行：
#      Rscript code/chapter-18.R > /tmp/out18.txt 2>&1

.libPaths(c("/Users/lerist/work/Rlib", .libPaths()))
set.seed(1801)

B <- 400000
sm <- function(x) c(mean = mean(x), sd = sd(x),
                    lo = unname(quantile(x, 0.025)),
                    hi = unname(quantile(x, 0.975)))

cat("== 1. 表 18.2：加法模型的精确后验（CTQ 对照组，n=147） ==\n")
cat("观测 96 人，其中戒烟 30 人；缺失 51 人。\n")
cat("mu1|Data ~ Beta(31,67)，pi|Data ~ Beta(97,52)；Delta|mu1 的后验=先验。\n")
mu1 <- rbeta(B, 31, 67)
pidraw <- rbeta(B, 97, 52)
cat(sprintf("精确 Beta 分位数核对：mu1 95%% CI = (%.3f, %.3f)，pi 均值 = %.3f\n",
            qbeta(0.025, 31, 67), qbeta(0.975, 31, 67), 97 / 149))

D0 <- rep(0, B)
D2 <- runif(B, -mu1, 1 - mu1)
D3 <- -mu1 * runif(B)
muA <- list(mu1 + (1 - pidraw) * D0, mu1 + (1 - pidraw) * D2, mu1 + (1 - pidraw) * D3)
DA <- list(D0, D2, D3)
names(muA) <- c("Delta=0", "Unif(-mu1,1-mu1)", "Unif(-mu1,0)")
cat("\n先验 p(Delta|mu1)            mu 均值(SD)         mu 95% CI        Delta 均值(SD)     Delta 95% CI\n")
for (k in seq_along(muA)) {
  smu <- sm(muA[[k]]); sd_ <- sm(DA[[k]])
  if (k == 1) {
    cat(sprintf("%-26s %.2f (%.3f)   (%.2f, %.2f)   %-16s %s\n",
                names(muA)[k], smu[1], smu[2], smu[3], smu[4], "—", "—"))
  } else {
    cat(sprintf("%-26s %.2f (%.3f)   (%.2f, %.2f)   %.2f (%.2f)   (%.2f, %.2f)\n",
                names(muA)[k], smu[1], smu[2], smu[3], smu[4],
                sd_[1], sd_[2], sd_[3], sd_[4]))
  }
}
cat("原书表 18.2：\n")
cat("  Delta=0              .32 (.047) (.23,.41)\n")
cat("  Unif(-mu1,1-mu1)     .38 (.106) (.20,.57)  Delta .18 (.29) (-.31,.67)\n")
cat("  Unif(-mu1,0)         .26 (.051) (.17,.37)  Delta -.16 (.10) (-.34,-.01)\n")

cat("\n== 2. 表 18.3：乘性模型（logit 尺度） ==\n")
ag <- seq(-2.5, 1.0, length.out = 7001)
logw <- 30 * ag - 96 * log1p(exp(ag)) - 0.5 * ag^2 / 1e6
w <- exp(logw - max(logw)); w <- w / sum(w)
alpha1 <- sample(ag, B, replace = TRUE, prob = w)
cat(sprintf("alpha1 后验均值 = %.3f，SD = %.3f；logit(30/96) = %.3f\n",
            mean(alpha1), sd(alpha1), qlogis(30 / 96)))
lam <- list(
  "MAR (lambda=0)" = rep(0, B),
  "N(0,1)" = rnorm(B, 0, 1),
  "N(0,2^2)" = rnorm(B, 0, 2),
  "N(0,3^2)" = rnorm(B, 0, 3),
  "N(0,10^2)" = rnorm(B, 0, 10),
  "NMAR (lambda=-1)" = rep(-1, B),
  "N(0,1) (lambda<0)" = -abs(rnorm(B, 0, 1)),
  "N(0,2^2) (lambda<0)" = -abs(rnorm(B, 0, 2)),
  "N(0,3^2) (lambda<0)" = -abs(rnorm(B, 0, 3)),
  "N(0,10^2) (lambda<0)" = -abs(rnorm(B, 0, 10)),
  "NMAR (lambda=-10)" = rep(-10, B))
cat("\n先验 p(lambda)                mu 后验均值   SD      95% CI\n")
for (k in seq_along(lam)) {
  mu <- pidraw * plogis(alpha1) + (1 - pidraw) * plogis(alpha1 + lam[[k]])
  s <- sm(mu)
  cat(sprintf("%-28s %.2f        %.3f   (%.2f, %.2f)\n", names(lam)[k], s[1], s[2], s[3], s[4]))
}
cat("原书表 18.3：MAR .32/.046/(.24,.42)；N(0,3^2) .35/.133/(.17,.59)；\n")
cat("  N(0,10^2) .37/.164/(.16,.62)；lambda=-1 .26/.040/(.19,.34)；\n")
cat("  half-normal N(0,3^2) .24/.050/(.16,.35)；lambda=-10 .21/.033/(.15,.28)。\n")

cat("\n== 3. 部分识别界与不确定区域（18.3.3 节、18.5.2 节末） ==\n")
pihat <- 96 / 147; mu1hat <- 30 / 96
bnd <- c(pihat * mu1hat, 1 - pihat * (1 - mu1hat))
bnd32 <- c(pihat * 0.32, 1 - pihat * (1 - 0.32))
cat(sprintf("pi_hat = %.4f，mu1_hat = %.4f\n", pihat, mu1hat))
cat(sprintf("用精确 mu1_hat 的界：[%.3f, %.3f]\n", bnd[1], bnd[2]))
cat(sprintf("用书中四舍五入 mu1=.32 的界：[%.3f, %.3f]（书中 [.21,.56]）\n", bnd32[1], bnd32[2]))
se_pi  <- sqrt(pihat * (1 - pihat) / 147)
se_mu1 <- sqrt(mu1hat * (1 - mu1hat) / 96)
se_lo  <- sqrt(mu1hat^2 * se_pi^2 + pihat^2 * se_mu1^2)
se_hi  <- sqrt((1 - mu1hat)^2 * se_pi^2 + pihat^2 * se_mu1^2)
unc <- c(bnd[1] - qnorm(0.95) * se_lo, bnd[2] + qnorm(0.95) * se_hi)
cat(sprintf("界的 SE：下界 %.4f，上界 %.4f；单侧 1.645 扩展：\n", se_lo, se_hi))
cat(sprintf("不确定区域 [%.3f, %.3f]（书中 [.15,.62]）\n", unc[1], unc[2]))

cat("\n== 4. 原书图 18.2 的核对：lambda 点质量先验下的 mu ==\n")
lamgrid <- seq(-10, 10, by = 0.25)
fig2 <- t(vapply(lamgrid, function(l) {
  mu <- pidraw * plogis(alpha1) + (1 - pidraw) * plogis(alpha1 + l)
  sm(mu)
}, numeric(4)))
cat(sprintf("lambda=-10：均值 %.3f；lambda=-4：%.3f；lambda=0：%.3f；lambda=4：%.3f；lambda=10：%.3f\n",
            fig2[1, 1], fig2[lamgrid == -4, 1], fig2[lamgrid == 0, 1],
            fig2[lamgrid == 4, 1], fig2[lamgrid == 10, 1]))
cat(sprintf("渐近线：pi*mu1 = %.3f，1-pi*(1-mu1) = %.3f\n", pihat * mu1hat, 1 - pihat * (1 - mu1hat)))

cat("\n== 5. 表 18.5 的 SD 放大核对（只算先验诱导方差） ==\n")
pi0 <- 81 / 145; pi1 <- 80 / 132
s10 <- 4.9; s11 <- 6.2
sd_gamma <- function(sd0, sd1) sqrt((1 - pi1)^2 * sd1^2 + (1 - pi0)^2 * sd0^2)
cat(sprintf("pi0 = %.3f，pi1 = %.3f，sigma10 = %.1f，sigma11 = %.1f\n", pi0, pi1, s10, s11))
cat("先验类型                      SD(Delta0) SD(Delta1) 先验诱导 SD(gamma)  书中 SD(gamma)\n")
rows <- list(
  list("MAR 点质量", 0, 0, 0.89),
  list("Unif(-2sigma,2sigma)", 2 * s10 / sqrt(3), 2 * s11 / sqrt(3), 3.9),
  list("Unif(-ksigma,ksigma), k half-N", s10 * sqrt(1 + pi / 3), s11 * sqrt(1 + pi / 3), 5.0),
  list("N(0,pi*sigma^2/2)", s10 * sqrt(pi / 2), s11 * sqrt(pi / 2), 4.3),
  list("NMAR Unif(0,2sigma)", s10 / sqrt(3), s11 / sqrt(3), 2.0),
  list("NMAR Unif(0,ksigma), k half-N", s10 * sqrt(1 + pi / 3) / 2, s11 * sqrt(1 + pi / 3) / 2, 2.4),
  list("NMAR 半正态 N(0,pi*sigma^2/2)", s10 * sqrt(pi / 2) * sqrt(1 - 2 / pi),
       s11 * sqrt(pi / 2) * sqrt(1 - 2 / pi), 2.7))
for (r in rows) {
  k <- r[[1]]
  cat(sprintf("%-32s %8.2f %10.2f %18.2f %14.1f\n",
              k, r[[2]], r[[3]], sd_gamma(r[[2]], r[[3]]), r[[4]]))
}
cat("说明：最后一列是原书表 18.5 的 gamma 列 SD；本列只含 Delta 先验诱导的方差，\n")
cat("      加上抽样变异后与表中数值同量级，即可解释「放大 4-6 倍」。\n")
cat("      表中 Unif(-2,2) 实际指 Unif(-2sigma1z,2sigma1z)，否则无法产生 3.9 的 SD。\n")

cat("\n== 6. 为原书图 18.2/18.3 写作图数据 ==\n")
grid <- seq(0.02, 0.98, length.out = 101)
dens <- function(x) {
  d <- density(x, from = 0.02, to = 0.98, n = 101, bw = "SJ")
  d$y / max(d$y)
}
scen <- list(
  "pm0"  = plogis(alpha1),
  "pm1"  = pidraw * plogis(alpha1) + (1 - pidraw) * plogis(alpha1 - 1),
  "n3"   = pidraw * plogis(alpha1) + (1 - pidraw) * plogis(alpha1 + rnorm(B, 0, 3)),
  "hn3"  = pidraw * plogis(alpha1) + (1 - pidraw) * plogis(alpha1 - abs(rnorm(B, 0, 3))),
  "pm10" = pidraw * plogis(alpha1) + (1 - pidraw) * plogis(alpha1 - 10))
D <- sapply(scen, dens)
post <- data.frame(mu = grid, D)
write.csv(post, "data/chapter-18-posterior.csv", row.names = FALSE)
lamout <- data.frame(lambda = lamgrid, mean = fig2[, 1], lo = fig2[, 3], hi = fig2[, 4])
write.csv(lamout, "data/chapter-18-lambda.csv", row.names = FALSE)
cat("已写入 data/chapter-18-posterior.csv：", nrow(post), "行\n")
cat("已写入 data/chapter-18-lambda.csv：", nrow(lamout), "行\n")
cat("原书图 18.3 的密度数组与原书图 18.2 的曲线数值已写入上述两个 CSV，\n")
cat("讲义中的交互图直接嵌入由这两个 CSV 读取的数组。\n")
