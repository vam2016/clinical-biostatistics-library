# chapter-02.R — 《Bayesian Designs for Phase I–II Clinical Trials》第 2 章复算
# 内容：Table 2.2 的 beta 后验与区间、Pr(theta3 > theta5)、Table 2.1 的效用均值、
#       线性权衡函数、后验概率判定标准、贪心 vs 自适应随机化的双臂玩具模拟。
# 只使用 base R，不依赖第三方包。
# 运行：Rscript code/chapter-02.R

cat("== 1. Table 2.2：beta(.5,.5) 后验均值与 95% 可信区间 ==\n")
tabs <- list(
  N48  = data.frame(dose=1:5, r=c(1,3,6,1,2),   n=c(6,12,16,6,8)),
  N480 = data.frame(dose=1:5, r=c(10,30,60,10,20), n=c(60,120,160,60,80))
)
for (nm in names(tabs)) {
  d <- tabs[[nm]]
  d$mean <- (d$r + .5) / (d$n + 1)
  d$lo   <- qbeta(.025, d$r + .5, d$n - d$r + .5)
  d$hi   <- qbeta(.975, d$r + .5, d$n - d$r + .5)
  cat("\n", nm, "\n", sep="")
  print(d, row.names=FALSE, digits=4)
}
cat("\n注意：N480 的 dose 2 印的是 30/120, 均值 .20, 区间 .14-.27；\n")
cat("按 beta(.5,.5) 复算应为均值 .2521, 区间 .1791-.3328。原表该行内部不一致。\n")

cat("\n== 2. Pr(theta3 > theta5) 与 Pr(theta3 < theta5) ==\n")
# N=48: dose3 6/16 -> Beta(6.5,10.5); dose5 2/8 -> Beta(2.5,6.5)
p_gt_48 <- integrate(function(t) dbeta(t, 6.5, 10.5) * pbeta(t, 2.5, 6.5),
                     0, 1)$value
# N=480: dose3 60/160 -> Beta(60.5,100.5); dose5 20/80 -> Beta(20.5,60.5)
p_gt_480 <- integrate(function(t) dbeta(t, 60.5, 100.5) * pbeta(t, 20.5, 60.5),
                      0, 1)$value
cat(sprintf("N=48 : Pr(theta3 > theta5) = %.4f ; Pr(theta3 < theta5) = %.4f\n",
            p_gt_48, 1 - p_gt_48))
cat(sprintf("N=480: Pr(theta3 > theta5) = %.4f ; Pr(theta3 < theta5) = %.4f\n",
            p_gt_480, 1 - p_gt_480))
cat("书中印 Pr(theta3 < theta5) = .724 与 .975；数值对应的是 >，不是 <。\n")

cat("\n== 3. Table 2.1：d1/d2/d3 的平均效用 ==\n")
four <- list(
  d1 = c("00"=.45, "10"=.25, "01"=.25, "11"=.05),
  d2 = c("00"=.45, "10"=.25, "01"=.05, "11"=.25),
  d3 = c("00"=.25, "10"=.35, "01"=.25, "11"=.15)
)
U <- list(
  U1 = c("00"=20, "10"=100, "01"=0, "11"=80),
  U2 = c("00"=50, "10"=100, "01"=0, "11"=50),
  U3 = c("00"=60, "10"=100, "01"=0, "11"=40)
)
for (nm in names(U)) {
  cat(nm, ": ", sep="")
  cat(paste(sprintf("%s=%.1f", names(four), sapply(four, function(p) sum(p * U[[nm]]))),
            collapse="  "), "\n")
}
cat("书中 d1 的三个均值为 38、50、54；上表可复算。\n")

cat("\n== 4. 线性权衡函数 phi = 2 + 2.5*piE - 5*piT ==\n")
phi <- function(E, T) 2 + 2.5 * E - 5 * T
check <- rbind(
  c(.20, .30), c(.40, .30), c(.40, .40),
  c(.30, .30), c(.50, .30), c(.50, .40), c(.70, .55)
)
colnames(check) <- c("piE", "piT")
check <- as.data.frame(check)
check$phi <- phi(check$piE, check$piT)
print(check, row.names=FALSE, digits=3)
cat("前三行分别给出书中写的 1、1.5、1；后四行是 d1-d4 的取值（d4 为教学构造）。\n")
cat("EffTox 的实际 phi 不是这个线性函数；这里只用来解释书中的三个数值例子。\n")

cat("\n== 5. 后验概率判定标准的例子（beta(.5,.5) 先验） ==\n")
cat(sprintf("3/10 毒性：Pr(piT > .40) = %.4f\n", 1 - pbeta(.40, 3.5, 7.5)))
cat(sprintf("5/10 毒性：Pr(piT > .40) = %.4f\n", 1 - pbeta(.40, 5.5, 5.5)))
cat(sprintf("6/10 毒性：Pr(piT > .40) = %.4f\n", 1 - pbeta(.40, 6.5, 4.5)))
cat(sprintf("2/10 应答：Pr(piE < .20) = %.4f\n", pbeta(.20, 2.5, 8.5)))
cat(sprintf("0/10 应答：Pr(piE < .20) = %.4f\n", pbeta(.20, .5, 10.5)))
cat("阈值 .90 是设计参数，不是频率学显著性水平；它要由模拟校准。\n")

cat("\n== 6. 贪心 vs 自适应随机化：双臂玩具模拟 ==\n")
TRUE_P <- c(.50, .30)   # 方案 1 优，方案 2 劣
N <- 40
M <- 10000

run_trial <- function(policy, fixed=FALSE, N=40) {
  r <- c(0L, 0L); n <- c(0L, 0L); cum <- numeric(N)
  if (fixed) {
    # 书中的坏开局：优方案 0/2，劣方案 1/2
    r <- c(0L, 1L); n <- c(2L, 2L)
    cum[1:4] <- c(1, 1, 2/3, .5)
  } else {
    # 每个方案先治 2 例；顺序：优、优、劣、劣
    for (i in c(1L, 1L, 2L, 2L)) {
      y <- rbinom(1, 1, TRUE_P[i]); r[i] <- r[i] + y; n[i] <- n[i] + 1L
    }
    cum[1:4] <- c(1, 1, 2/3, .5)
  }
  bad <- (r[1] == 0L && n[1] == 2L && r[2] == 1L && n[2] == 2L)

  for (tt in 5:N) {
    if (policy == "greedy") {
      e <- r / n
      if (e[1] > e[2]) i <- 1L
      else if (e[2] > e[1]) i <- 2L
      else i <- if (runif(1) < .5) 1L else 2L
    } else if (policy == "empAR") {
      s <- r[1] + r[2]
      p1 <- if (s > 0) r[1] / s else .5
      i <- if (runif(1) < p1) 1L else 2L
    } else { # bayAR: 用 beta(.5,.5) 后验均值
      m <- (r + .5) / (n + 1)
      p1 <- m[1] / (m[1] + m[2])
      i <- if (runif(1) < p1) 1L else 2L
    }
    y <- rbinom(1, 1, TRUE_P[i]); r[i] <- r[i] + y; n[i] <- n[i] + 1L
    cum[tt] <- n[1] / (n[1] + n[2])
  }

  e <- r / n
  sel <- if (e[1] > e[2]) 1L else if (e[2] > e[1]) 2L else if (runif(1) < .5) 1L else 2L
  list(sel=sel, n1=n[1], n2=n[2], r=r, n=n, cum=cum, bad=bad)
}

cat("\n--- 6a. 固定坏开局的一次试验（seed 20261114） ---\n")
for (policy in c("greedy", "empAR", "bayAR")) {
  set.seed(20261114)
  x <- run_trial(policy, fixed=TRUE, N=N)
  cat(sprintf("%-7s 选择 %s方案；优方案 %d 例、劣方案 %d 例；最终经验率 %.3f / %.3f；优方案累计占比 %.3f\n",
              policy,
              ifelse(x$sel == 1, "优", "劣"),
              x$n1, x$n2, x$r[1]/x$n[1], x$r[2]/x$n[2], x$cum[N]))
}

cat("\n--- 6b. 10000 次独立试验（seed 20261114） ---\n")
set.seed(20261114)
for (policy in c("greedy", "empAR", "bayAR")) {
  correct <- integer(M); nsup <- integer(M); bad <- logical(M)
  for (k in 1:M) {
    x <- run_trial(policy, fixed=FALSE, N=N)
    correct[k] <- as.integer(x$sel == 1L)
    nsup[k] <- x$n1
    bad[k] <- x$bad
  }
  phat <- mean(correct)
  se <- sqrt(phat * (1 - phat) / M)
  cat(sprintf("%-7s 选优率 %.1f%% (MC s.e. %.2f 个百分点)；优方案平均 %.2f 例；坏开局 %.2f%%\n",
              policy, 100 * phat, 100 * se, mean(nsup), 100 * mean(bad)))
}
cat("\n解析的坏开局概率：P(优 0/2)*P(劣 1/2) = .25 * .42 = .105（10.5%）。\n")
cat("蒙特卡洛标准误：p=.5、10000 次时 sqrt(.25/10000)=.005（0.5 个百分点）。\n")
cat("注意：在本例中贝叶斯 AR 提高了选优率，但降低了优方案的平均暴露；\n")
cat("AR 的收益不是无条件的，书中那句话应读作经验性目标，而非定理。\n")
