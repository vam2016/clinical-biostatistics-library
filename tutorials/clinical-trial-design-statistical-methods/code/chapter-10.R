# 第 10 章 二期临床试验设计的统计方法 —— 复现脚本
# 只用 R 基础包；固定种子；数据均为教学构造，非原书数据。
# 对应讲义：图 10.1（Simon PET）、图 10.2（后验/条件功效/预测概率）、
#           图 10.3（贝叶斯边界）、图 10.4（二元双边界）、
#           练习 10.2 / 10.3 / 10.4 / 10.5 / 10.8。

cat("R:", R.version.string, "\n")
set.seed(20261210)

p0 <- 0.2; p1 <- 0.4; alpha <- 0.05; power <- 0.8

## ---- 1. Simon 两阶段枚举（图 10.1、练习 10.2 / 10.3 / 10.8） ----
# Pr(拒绝|p) = sum_{x>r1} f(x;n1,p) * P(Y > r-x; n-n1, p)
reject_prob <- function(p, r1, n1, r, n) {
  n2 <- n - n1
  x <- (r1 + 1):n1
  x <- x[x <= r + n2]                       # 更大的 x 不可能被阶段2拉回
  sum(dbinom(x, n1, p) * (1 - pbinom(r - x, n2, p)))
}
enumerate_simon <- function(nmax = 40) {
  res <- NULL
  for (n in 5:nmax) for (n1 in 2:(n - 1)) {
    n2 <- n - n1
    for (r1 in 0:(n1 - 1)) {
      pet0 <- pbinom(r1, n1, p0)
      # 阶段 1 就过不了，r 只可能在 [r1+1, n-1]
      for (r in (r1 + 1):(n - 1)) {
        a0 <- reject_prob(p0, r1, n1, r, n)
        if (a0 > alpha + 1e-9) next
        pw <- reject_prob(p1, r1, n1, r, n)
        if (pw < power - 1e-9) next
        En0 <- n1 + (n - n1) * (1 - pet0)
        res <- rbind(res, data.frame(n1 = n1, r1 = r1, n = n, r = r,
                                    alpha = a0, power = pw, pet0 = pet0,
                                    En0 = En0, nmax = n))
      }
    }
  }
  res
}
cat("\n[1] Simon 枚举（p0=0.2,p1=0.4,alpha=0.05,power=0.8,nmax=40）\n")
designs <- enumerate_simon(40)
if (is.null(designs) || nrow(designs) == 0) {
  cat("  该约束下 nmax=40 内无可行设计（请增大 nmax）\n")
} else {
  opt <- designs[which.min(designs$En0), ]
  mm <- designs[which.min(pmax(designs$En0, designs$n)), ]
  cat("  可行设计数 =", nrow(designs), "\n")
  cat("  最优(最小 E[n|H0])：n1=", opt$n1, " r1=", opt$r1,
      " n=", opt$n, " r=", opt$r, " alpha=", round(opt$alpha, 4),
      " power=", round(opt$power, 4), " PET(p0)=", round(opt$pet0, 4),
      " En0=", round(opt$En0, 2), "\n", sep = "")
  cat("  极小极大(最小 max(En0,n))：n1=", mm$n1, " r1=", mm$r1,
      " n=", mm$n, " r=", mm$r, " En0=", round(mm$En0, 2), "\n", sep = "")
  cat("  参考候选 (3/13, 10/37): PET(p0)=", round(pbinom(3, 13, p0), 4),
      " PET(p1)=", round(pbinom(3, 13, p1), 4), "\n", sep = "")
}

## ---- 2. 贝叶斯后验停止概率（图 10.3、练习 10.4） ----
cat("\n[2] Beta(1,1) 先验下的后验概率\n")
post_gt <- function(x, n, p0 = 0.2) 1 - pbeta(p0, 1 + x, 1 + n - x)
cat("  3/13 响应: Pr(p>0.2|y) =", round(post_gt(3, 13), 4),
    "（下界 0.1 -> ", ifelse(post_gt(3, 13) <= 0.1, "停", "继续"), "）\n", sep = "")
cat("  12/20 响应: Pr(p>0.2|y) =", round(post_gt(12, 20), 4), "\n")
# 贝叶斯边界：给定 c，最小响应数
for (cc in c(0.8, 0.9, 0.95, 0.99)) {
  bx <- function(m) { z <- which(sapply(0:m, function(x) post_gt(x, m)) > cc); if (length(z)) min(z) else NA }
  cat("  c=", cc, ": m=13 需 ", bx(13), " 例, m=37 需 ", bx(37), " 例\n", sep = "")
}

## ---- 3. 条件功效与预测概率（图 10.2、练习 10.5） ----
cat("\n[3] 条件功效 CP 与预测概率 PP\n")
cp_pp <- function(x, m, rem, p0 = 0.2) {
  a <- 1 + x; b <- 1 + m - x; n <- m + rem
  rfin <- floor(n * (p0 + 0.12))
  need <- rfin - x + 1
  succ <- function(p) 1 - pbinom(need - 1, rem, p)
  phat <- a / (a + b)
  cp <- succ(phat)
  grid <- (1:200) / 201
  w <- dbeta(grid, a, b)
  pp <- sum(w * sapply(grid, succ)) / sum(w)
  c(phat = phat, cp = cp, pp = pp, rfin = rfin, need = need)
}
for (cfg in list(c(6, 20, 20), c(6, 20, 0), c(12, 20, 20), c(6, 20, 60))) {
  r <- cp_pp(cfg[1], cfg[2], cfg[3])
  cat("  x/m=", cfg[1], "/", cfg[2], " rem=", cfg[3],
      ": phat=", round(r["phat"], 3), " CP=", round(r["cp"], 3),
      " PP=", round(r["pp"], 3), " 需未来响应>=", r["need"], "\n", sep = "")
}

## ---- 4. 二元疗效-毒性双边界（图 10.4） ----
cat("\n[4] 二元结果（n=20, c=0.8）\n")
dual <- function(ye, yt, n = 20, pE0 = 0.2, pT0 = 0.3, c = 0.8) {
  postE <- post_gt(ye, n, pE0)
  postT <- pbeta(pT0, 1 + yt, 1 + n - yt)
  reg <- if (postE > c && postT > c) "成功" else if (postE < 1 - c || postT < 1 - c) "停止" else "继续"
  c(postE = postE, postT = postT, region = reg)
}
for (cfg in list(c(9, 4), c(15, 1), c(2, 12))) {
  r <- dual(cfg[1], cfg[2])
  cat("  响应/DLT=", cfg[1], "/", cfg[2], ": P(E)=", round(as.numeric(r["postE"]), 3),
      " P(T安全)=", round(as.numeric(r["postT"]), 3), " -> ", r["region"], "\n", sep = "")
}

## ---- 5. 小规模模拟：E[n|H0] 与正确决策率（教学构造） ----
cat("\n[5] 教学模拟：Simon 最优设计在 H0/H1 下的表现\n")
if (exists("opt") && nrow(opt) > 0) {
  sim_one <- function(p, r1, n1, r, n) {
    x1 <- rbinom(1, n1, p)
    if (x1 <= r1) return(c(stop = 1, reject = 0, n = n1))
    x2 <- rbinom(1, n - n1, p)
    c(stop = 0, reject = as.integer(x1 + x2 > r), n = n)
  }
  for (p in c(p0, p1)) {
    s <- replicate(4000, sim_one(p, opt$r1, opt$n1, opt$r, opt$n))
    cat("  p=", p, ": 提前停=", round(mean(s["stop", ]), 3),
        " 拒绝H0=", round(mean(s["reject", ]), 3),
        " 平均 n=", round(mean(s["n", ]), 2), "\n", sep = "")
  }
} else cat("  跳过（无可行设计）\n")

## ---- 6. 原书表 10.1 的设计核验 ----
cat("\n[6] 原书表 10.1 的四个设计核验\n")
design_stats <- function(n1, n, r1, r, p0, p1) {
  rej <- function(p) reject_prob(p, r1, n1, r, n)
  c(alpha = rej(p0), power = rej(p1),
    PET0 = pbinom(r1, n1, p0),
    En0 = n1 + (n - n1) * (1 - pbinom(r1, n1, p0)))
}
cfg <- list(
  c(18, 35, 2, 6, 0.1, 0.3), c(22, 33, 2, 6, 0.1, 0.3),
  c(17, 37, 3, 10, 0.2, 0.4), c(19, 36, 3, 10, 0.2, 0.4)
)
for (v in cfg) {
  st <- design_stats(v[1], v[2], v[3], v[4], v[5], v[6])
  cat(sprintf("  n1=%2d n=%2d r1=%d r=%2d: alpha=%.4f power=%.4f PET0=%.4f En0=%.2f\n",
              v[1], v[2], v[3], v[4], st["alpha"], st["power"], st["PET0"], st["En0"]))
}

## ---- 7. 原书表 10.2 的后验概率（p0=0.1,p1=0.3, 18/35/2/6） ----
cat("\n[7] 原书表 10.2 的后验概率（均匀先验）\n")
cat("  P(H0|r1+1)=", round(pbeta(0.1, 4, 16), 4),
    " P(H1|r1+1)=", round(1 - pbeta(0.3, 4, 16), 4),
    " P(H0|r+1)=", round(pbeta(0.1, 8, 29), 4),
    " P(H1|r+1)=", round(1 - pbeta(0.3, 8, 29), 4), "\n", sep = "")

## ---- 8. Thall-Simon 无效性边界（10.3 原书例子） ----
cat("\n[8] Thall-Simon 无效性边界（Beta(0.6,1.4) vs Beta(15,35), thetaL=0.05）\n")
pr_gt <- function(y, n, aE = 0.6, bE = 1.4, aS = 15, bS = 35) {
  integrate(function(p) (1 - pbeta(p, aE + y, bE + n - y)) * dbeta(p, aS, bS),
            0, 1)$value
}
for (n in c(6, 13, 18, 24, 29, 35, 40)) {
  ys <- 0:n
  ps <- sapply(ys, pr_gt, n = n)
  L <- max(ys[ps <= 0.05])
  cat("  n=", n, ": L_n=", L, " (Pr=", round(ps[L + 1], 4), ")\n", sep = "")
}

cat("\n完成。\n")
