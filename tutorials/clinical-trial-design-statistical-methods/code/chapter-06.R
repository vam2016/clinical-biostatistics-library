# 第 6 章 适应性随机化方法 —— 复现脚本
# 只用 R 基础包；固定种子；数据均为教学构造，非原书数据。
# 对应讲义：图 6.1（不平衡轨迹）、图 6.2（RPW）、图 6.3（Neyman）、
#           图 6.4（贝叶斯分配 gamma 映射）、表 6.1、表 6.3 定性核对；
#           练习 6.6 / 6.7 / 6.14 / 6.15。

cat("R:", R.version.string, "\n")
set.seed(20261206)

## ---- 1. 简单随机化的组人数差（图 6.1、练习 6.6） ----
cat("\n[1] 简单随机化 D_n = N1-N0，n=60\n")
n <- 60
D <- replicate(10000, sum(sample(c(1, -1), n, replace = TRUE)))
cat("理论 sd = sqrt(60) =", round(sqrt(n), 4), " 模拟 sd =", round(sd(D), 4), "\n")
cat("|D| 的 95% 分位数 =", round(quantile(abs(D), 0.95), 4), "\n")

## ---- 2. 三种随机化的最终不平衡（图 6.1） ----
biased <- function(n, p) {
  D <- 0
  for (i in seq_len(n)) {
    pr <- if (D < 0) p else if (D > 0) 1 - p else 0.5
    D <- D + ifelse(runif(1) < pr, 1, -1)
  }
  D
}
blockD <- function(n, m = 4) {
  D <- 0; pool <- integer(0)
  for (i in seq_len(n)) {
    if (length(pool) == 0) pool <- sample(c(1, 1, -1, -1))
    D <- D + pool[1]; pool <- pool[-1]
  }
  D
}
cat("\n[2] 单次轨迹最终不平衡（同一批随机流，示意）\n")
cat("简单 =", sum(sample(c(1, -1), n, replace = TRUE)),
    " 区组(4) =", blockD(n), " 偏币(p=0.67) =", biased(n, 0.67), "\n")
cat("偏币回复力 D>0 时 E(增量) = 1-2p =", round(1 - 2 * 0.67, 3), "\n")
cat("偏币 p=0.95 时 E(增量) =", round(1 - 2 * 0.95, 3), "（更贴 0，但更可预测）\n")

## ---- 3. RPW urn 模拟：分配比例与伦理收益（图 6.2） ----
rpw <- function(n, p1, p0) {
  b1 <- 1; b0 <- 1; n1 <- 0; n0 <- 0; succ <- 0
  for (i in seq_len(n)) {
    pr <- b1 / (b1 + b0)
    arm <- ifelse(runif(1) < pr, 1, 0)
    resp <- if (arm == 1) runif(1) < p1 else runif(1) < p0
    if (arm == 1) {
      n1 <- n1 + 1
      if (resp) { b1 <- b1 + 1; succ <- succ + 1 } else b0 <- b0 + 1
    } else {
      n0 <- n0 + 1
      if (resp) { b0 <- b0 + 1; succ <- succ + 1 } else b1 <- b1 + 1
    }
  }
  c(n1 = n1, n0 = n0, prop = n1 / n, succ = succ)
}
cat("\n[3] RPW urn，n=200\n")
show_rpw <- function(lab, a, b) {
  r <- rpw(200, a, b)
  cat(lab, ":", paste(names(r), round(r, 3), collapse = "  "), "\n")
}
show_rpw("p1=0.6,p0=0.3", 0.6, 0.3)
show_rpw("p1=p0=0.3    ", 0.3, 0.3)
show_rpw("p1=0.9,p0=0.1", 0.9, 0.1)
cat("200 次重复的平均 prop：p1=0.6,p0=0.3 ->",
    round(mean(replicate(200, rpw(200, 0.6, 0.3)["prop"])), 3),
    "；p1=p0=0.3 ->",
    round(mean(replicate(200, rpw(200, 0.3, 0.3)["prop"])), 3), "\n")
cat("（两率相等时平均比例应近 0.5；单次 n=200 波动可很大）\n")

## ---- 4. Neyman 分配与精度收益（图 6.3、练习 6.7） ----
neyman <- function(s1, s2, n) {
  f <- s1 / (s1 + s2); n1 <- n * f; n2 <- n * (1 - f)
  vN <- s1^2 / n1 + s2^2 / n2
  vE <- s1^2 / (n / 2) + s2^2 / (n / 2)
  c(f = f, n1 = n1, n2 = n2, varN = vN, var1to1 = vE, gain = 1 - vN / vE)
}
cat("\n[4] Neyman 分配\n")
for (s in list(c(10, 10), c(30, 10))) {
  r <- neyman(s[1], s[2], 200)
  cat("sigma=", s[1], ",", s[2], ": f*=", round(r["f"], 3),
      " n1=", round(r["n1"], 1), " varN=", round(r["varN"], 4),
      " var(1:1)=", round(r["var1to1"], 4),
      " 缩小=", round(100 * r["gain"], 2), "%\n", sep = "")
}
# 二分类 Neyman 比例（案例）
p1 <- 0.6; p0 <- 0.3
f_bin <- sqrt(p1 * (1 - p1)) / (sqrt(p1 * (1 - p1)) + sqrt(p0 * (1 - p0)))
cat("二分类 p1=0.6,p0=0.3 的 Neyman 比例 =", round(f_bin, 4), "（几乎 1:1）\n")

## ---- 5. 贝叶斯分配：后验概率与 gamma 映射（图 6.4） ----
prob_better <- function(x1, x0, n) {
  a1 <- 1 + x1; b1 <- 1 + n - x1; a0 <- 1 + x0; b0 <- 1 + n - x0
  m1 <- a1 / (a1 + b1); v1 <- a1 * b1 / ((a1 + b1)^2 * (a1 + b1 + 1))
  m0 <- a0 / (a0 + b0); v0 <- a0 * b0 / ((a0 + b0)^2 * (a0 + b0 + 1))
  pnorm((m1 - m0) / sqrt(v1 + v0))
}
pi_alloc <- function(q, g) if (g == 0) 0.5 else q^g / (q^g + (1 - q)^g)
cat("\n[5] 贝叶斯适应性分配（Beta 后验正态近似）\n")
for (xy in list(c(13, 8), c(19, 1), c(10, 10))) {
  q <- prob_better(xy[1], xy[2], 20)
  cat("试验", xy[1], "/20, 对照", xy[2], "/20: P(p1>p0)=", round(q, 4),
      " pi(g=1)=", round(pi_alloc(q, 1), 4),
      " pi(g=5)=", round(pi_alloc(q, 5), 4),
      " 加[0.2,0.8]下界(g=5)=", round(max(0.2, min(0.8, pi_alloc(q, 5))), 4), "\n", sep = "")
}

## ---- 6. 表 6.1 最小化法的 G 值（原书表 6.1，印刷页 130–131） ----
cat("\n[6] 最小化法：第 41 人（男性、黑人、II 期）\n")
# 当前相关差值（新病人所属类别）：男性 2、黑人 1、II 期 3
cat("分配前 G =", 2 + 1 + 3, "\n")
cat("分到 A：3 + 0 + 2 =", 3 + 0 + 2, "\n")
cat("分到 B：1 + 2 + 4 =", 1 + 2 + 4, "\n")
cat("p(A)=0.75, p(B)=0.25；若分期权重 w=2，则 G_A=", 3 + 0 + 2 * 2,
    " G_B=", 1 + 2 + 2 * 4, "\n", sep = "")

## ---- 7. RPW 罐子概率与极限比（6.7） ----
cat("\n[7] RPW 罐子概率：n=1, alpha=2, beta=1\n")
urn_prob <- function(n, alpha, beta, success) {
  if (success) (n + alpha) / (2 * n + alpha + beta)
  else (n + beta) / (2 * n + alpha + beta)
}
cat("成功后的 P(A) =", round(urn_prob(1, 2, 1, TRUE), 4),
    " 失败后的 P(A) =", round(urn_prob(1, 2, 1, FALSE), 4), "\n")
cat("beta=0 时极限比 (1-pB)/(1-pA)：pA=0.6,pB=0.3 ->",
    round((1 - 0.3) / (1 - 0.6), 4), "（A 组约占",
    round(100 * (0.7 / 0.4) / (1 + 0.7 / 0.4), 2), "%）\n")

## ---- 8. 最优分配的各种目标（6.9） ----
cat("\n[8] 最优分配比例\n")
r_bin <- function(p1, p2) sqrt(p1 * (1 - p1)) / sqrt(p2 * (1 - p2))
r_eth <- function(p1, p2) sqrt(p1) / sqrt(p2)
cat("二分类 Neyman p1=0.5,p2=0.6: r=", round(r_bin(0.5, 0.6), 4),
    " 组1占比=", round(r_bin(0.5, 0.6) / (1 + r_bin(0.5, 0.6)), 4), "\n")
cat("伦理最优 p1=0.6,p2=0.4: r=", round(r_eth(0.6, 0.4), 4),
    " 组1占比=", round(r_eth(0.6, 0.4) / (1 + r_eth(0.6, 0.4)), 4), "\n")
cat("伦理最优 p1=0.7,p2=0.2: r=", round(r_eth(0.7, 0.2), 4),
    " 组1占比=", round(r_eth(0.7, 0.2) / (1 + r_eth(0.7, 0.2)), 4), "\n")
r_cont_small <- 1 * sqrt(0.2) / (2 * sqrt(0.1))
r_cont_large <- 1 * sqrt(0.1) / (2 * sqrt(0.2))
cat("连续型 越小越好 mu1=0.1,mu2=0.2,sd=1,2: r=", round(r_cont_small, 4), "\n")
cat("连续型 越大越好 同参数: r=", round(r_cont_large, 4), "\n")
lam1 <- 0.1; lam2 <- 0.2; d1 <- 0.8; d2 <- 0.6
r67 <- sqrt(lam1 * d2) / sqrt(lam2 * d1)
r69 <- sqrt((1 / lam1)^3 * d2) / sqrt((1 / lam2)^3 * d1)
r610 <- lam1 * sqrt(d2 * (1 - exp(-lam2 * 1))) /
  (lam2 * sqrt(d1 * (1 - exp(-lam1 * 1))))
cat("生存式(6.7) r=", round(r67, 4), " 式(6.9) r=", round(r69, 4),
    " 式(6.10,c=1) r=", round(r610, 4), "\n")

## ---- 9. 双重自适应 g(x, rho)（6.10） ----
g_fun <- function(x, rho, gamma) {
  if (x == 0 || x == 1) return(1 - x)
  rho * (rho / x)^gamma /
    (rho * (rho / x)^gamma + (1 - rho) * ((1 - rho) / (1 - x))^gamma)
}
cat("\n[9] 双重自适应 rho=0.7\n")
for (x in c(0.3, 0.5, 0.7, 0.9)) {
  cat("x=", x, " gamma=1:", round(g_fun(x, 0.7, 1), 4),
      " gamma=2:", round(g_fun(x, 0.7, 2), 4), "\n", sep = "")
}

## ---- 10. Yuan-Yin 最大减少比例（6.13.2） ----
yy_reduction <- function(p1, p2, K) {
  num <- K * (sqrt(p1) * (1 - p1) + sqrt(p2) * (1 - p2))^2
  den <- (p1 * (1 - p1) + K * p2 * (1 - p2)) *
    (K * (1 - p1) + 1 - p2)
  1 - num / den
}
cat("\n[10] Yuan-Yin 最大减少比例\n")
for (K in c(1, 2, 3)) {
  cat("p1=0.6,p2=0.4,K=", K, ": ", round(100 * yy_reduction(0.6, 0.4, K), 2),
      "%   p1=0.8,p2=0.4: ", round(100 * yy_reduction(0.8, 0.4, K), 2), "%\n", sep = "")
}

## ---- 11. 固定参照 vs 移动参照（自写模拟，非原书表 6.3 的 1000 次） ----
ar_trial <- function(n, p, mode, draws = 100) {
  y <- c(0, 0, 0); N <- c(0, 0, 0)
  for (i in seq_len(n)) {
    a <- 1 + y; b <- 1 + N - y
    if (mode == "fixed") {
      lam <- c(0.5, NA, NA)
      r1 <- rbeta(draws, a[1], b[1])
      for (k in 2:3) {
        rk <- rbeta(draws, a[k], b[k])
        lam[k] <- mean(rk > r1)
      }
      pi <- lam / sum(lam)
    } else {
      S <- 1:3; pi <- rep(0, 3); left <- 1
      while (length(S) > 1) {
        R <- sapply(S, function(k) rbeta(draws, a[k], b[k]))
        pbar <- rowMeans(R)
        lam <- colMeans(R > pbar)
        j <- which.min(lam)
        ell <- S[j]
        pi[ell] <- lam[j] / sum(lam) * left
        left <- left - pi[ell]
        S <- setdiff(S, ell)
      }
      pi[S] <- left
    }
    arm <- sample(1:3, 1, prob = pi)
    N[arm] <- N[arm] + 1
    y[arm] <- y[arm] + rbinom(1, 1, p[arm])
  }
  N
}
sim_ar <- function(p, mode, reps = 200, n = 100, draws = 100) {
  res <- replicate(reps, ar_trial(n, p, mode, draws))
  rowMeans(res)
}
cat("\n[11] 三臂 n=100, p=(0.1,0.3,0.6)，200 次自写模拟（非原书表 6.3）\n")
set.seed(20261206)
cat("固定参照（组1为参照）:", round(sim_ar(c(0.1, 0.3, 0.6), "fixed"), 1), "\n")
cat("移动参照            :", round(sim_ar(c(0.1, 0.3, 0.6), "moving"), 1), "\n")

cat("\n完成。\n")
