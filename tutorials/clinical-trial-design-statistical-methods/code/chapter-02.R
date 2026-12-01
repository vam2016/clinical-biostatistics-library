# 第 2 章 贝叶斯统计方法 —— 复现脚本
# 只用 R 基础包；固定种子；数据均为教学构造，非原书数据。
# 对应讲义：图 2.1（Beta-Binomial 更新）、图 2.2（区间对照）、
#           图 2.3（Lindley 悖论）、图 2.4（MH 采样）、练习 2.2 / 2.3 / 2.6 / 2.7。

cat("R:", R.version.string, "\n")
set.seed(20261202)

## ---- 1. Beta-Binomial 共轭更新（图 2.1、练习 2.2） ----
n <- 20; x <- 4; a <- 1; b <- 1
A <- a + x; B <- b + n - x
post_mean <- A / (A + B)
post_var <- A * B / ((A + B)^2 * (A + B + 1))
cri <- qbeta(c(0.025, 0.975), A, B)
cat("\n[1] Beta-Binomial 共轭\n")
cat("先验 Beta(", a, ",", b, ") + x=", x, "/n=", n,
    " -> 后验 Beta(", A, ",", B, ")\n", sep = "")
cat("后验均值 =", round(post_mean, 4), " 方差 =", round(post_var, 5),
    " 95% 可信区间 = [", round(cri[1], 4), ", ", round(cri[2], 4), "]\n", sep = "")
# 强先验对照（练习 2.5）
A2 <- 50 + 0; B2 <- 1 + 20
cat("强先验 Beta(50,1) + x=0/20 -> 后验均值 =", round(A2 / (A2 + B2), 4), "\n")

## ---- 2. 三种区间对照（图 2.2） ----
n2 <- 20; x2 <- 3; a2 <- 1; b2 <- 1
A3 <- a2 + x2; B3 <- b2 + n2 - x2
cri2 <- qbeta(c(0.025, 0.975), A3, B3)
cp2 <- c(qbeta(0.025, x2, n2 - x2 + 1), qbeta(0.975, x2 + 1, n2 - x2))
ph <- x2 / n2; se <- sqrt(ph * (1 - ph) / n2); z <- qnorm(0.975)
wald <- c(max(0, ph - z * se), min(1, ph + z * se))
cat("\n[2] 区间对照 n=20, x=3, 先验 Beta(1,1)\n")
cat("可信区间   = [", round(cri2[1], 4), ", ", round(cri2[2], 4), "]\n", sep = "")
cat("Clopper-Pearson = [", round(cp2[1], 4), ", ", round(cp2[2], 4), "]\n", sep = "")
cat("Wald       = [", round(wald[1], 4), ", ", round(wald[2], 4), "]\n", sep = "")

## ---- 3. p 值 vs 后验概率（练习 2.6） ----
n3 <- 20; x3 <- 8; p0 <- 0.3
pval <- 1 - pbinom(x3 - 1, n3, p0)
post_gt <- 1 - pbeta(p0, 1 + x3, 1 + n3 - x3)
cat("\n[3] p 值与后验概率\n")
cat("单侧 p 值 P(X>=8|p0=0.3) =", round(pval, 4), "\n")
cat("后验 P(p>0.3|x) (Beta(9,13)) =", round(post_gt, 4), "\n")

## ---- 4. Lindley 悖论：BF_01 与后验 P(H0|y) 随 n（图 2.3、练习 2.3） ----
zval <- 1.96; tau <- 1; pi0 <- 0.5
bf01 <- function(nn) {
  sqrt(1 + nn * tau^2) * exp(-zval^2 / 2 * (nn * tau^2) / (1 + nn * tau^2))
}
postH0 <- function(nn) { bf <- bf01(nn); pi0 * bf / (pi0 * bf + (1 - pi0)) }
cat("\n[4] Lindley 悖论 (z=1.96, 双侧 p=", round(2 * (1 - pnorm(zval)), 4), ")\n", sep = "")
for (nn in c(10, 100, 1000, 10000)) {
  cat("  n=", format(nn, width = 5), " BF01=", format(bf01(nn), digits = 4, width = 8),
      " P(H0|y)=", round(postH0(nn), 4), "\n", sep = "")
}
cat("  tau=0.2 时 n=10000 的 P(H0|y) = ",
    round({ bf <- sqrt(1 + 10000 * 0.2^2) * exp(-zval^2 / 2 * (10000 * 0.2^2) / (1 + 10000 * 0.2^2));
            pi0 * bf / (pi0 * bf + 1 - pi0) }, 4), "\n", sep = "")

## ---- 5. 随机游走 MH 从 Beta(3,7) 采样（图 2.4、练习 2.7） ----
logpost <- function(p, a, b) {
  if (p <= 0 || p >= 1) return(-Inf)
  (a - 1) * log(p) + (b - 1) * log(1 - p)
}
mh <- function(step, M = 4000, burn = 500, seed = 9001) {
  set.seed(seed); cur <- 0.5; chain <- numeric(M); acc <- 0
  for (i in seq_len(M)) {
    prop <- cur + runif(1, -step, step)
    if (prop > 0 && prop < 1 && log(runif(1)) < logpost(prop, 3, 7) - logpost(cur, 3, 7)) {
      cur <- prop; acc <- acc + 1
    }
    chain[i] <- cur
  }
  c(mean = mean(chain[(burn + 1):M]), sd = sd(chain[(burn + 1):M]), accept = acc / M)
}
cat("\n[5] MH 采样 Beta(3,7)，解析均值 = 0.3\n")
for (st in c(0.02, 0.15, 0.6)) {
  r <- mh(st, seed = 9001 + round(st * 100))
  cat("  step=", format(st, width = 4), " 采样均值=", round(r[1], 4),
      " SD=", round(r[2], 4), " 接受率=", round(r[3], 4), "\n", sep = "")
}

cat("\n完成。\n")
