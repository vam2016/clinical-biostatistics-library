# 第 14 章 教学实现：剂量选择标准
# 这不是原书代码或 SAS 输出；所有模拟与构造数据均为教学构造。

cat("R version:", R.version.string, "\n\n")

## 1. 表 14.1 的算术与标签核对
cat("== 1. 表 14.1：总体概率是否等于两个端点概率之积 ==\n")
p1 <- c(0.000, 0.011, 0.989)
p2 <- c(0.070, 0.450, 0.479)
prod_p <- p1 * p2
cat("p1 =", p1, "；p2 =", p2, "\n")
cat("p1*p2 =", round(prod_p, 4), "→ 百分比",
    paste0(round(100 * prod_p, 2), "%"), "\n")
cat("书表总体概率：0.0%、0.5%、47.4%；乘积给出 0%、0.495%、47.37%，",
    "四舍五入后完全吻合。\n")
cat("这说明『总体概率』是在两个端点独立假定下把两个边际概率相乘，",
    "书里没有写这条规则（问题 196）。\n\n")

cat("== 1b. 表 14.1 的『样本标准误』其实是标准差 ==\n")
mean1 <- c(3.37, 3.42, 3.07, 2.56)
se1   <- c(1.61, 2.10, 1.62, 1.53)
mean2 <- c(6.74, 6.17, 5.94, 5.93)
se2   <- c(1.74, 1.76, 1.89, 1.87)
z_sd  <- (mean1[4] - mean1[1]) / sqrt(se1[4]^2 / 100 + se1[1]^2 / 100)
z_se  <- (mean1[4] - mean1[1]) / sqrt(se1[4]^2 + se1[1]^2)
cat("若 1.61/1.53 是标准差（n=100/组），端点 1 的剂量 3 vs 安慰剂 z =",
    round(z_sd, 2), "\n")
cat("若它们真是标准误，z =", round(z_se, 2), "；0.81 的差值相对 1.5-2.1 的",
    "『标准误』几乎不可能产生 98.9% 的成为最佳概率。\n")
cat("端点 2：z(剂量 3 vs 安慰剂) =", round((mean2[4]-mean2[1]) /
      sqrt(se2[4]^2/100 + se2[1]^2/100), 2),
    "；剂量 2 与剂量 3 只差", abs(mean2[3]-mean2[4]),
    "，所以 45.0% vs 47.9% 的近平分是合理的。\n\n")

## 2. 书里的合并标准差公式 vs 标准误
cat("== 2. 书里的 S̃ 公式与标准误的差别 ==\n")
S_book <- function(si, s0, ni, n0) {
  sqrt(((ni - 1) * si^2 / ni + (n0 - 1) * s0^2 / n0) / (ni + n0 - 2))
}
S_std <- function(si, s0, ni, n0) sqrt(si^2 / ni + s0^2 / n0)
cat("等 n=50、等 s=10：S_book =", round(S_book(10, 10, 50, 50), 4),
    "；S_std =", round(S_std(10, 10, 50, 50), 4),
    "；比值 =", round(S_book(10, 10, 50, 50) / S_std(10, 10, 50, 50), 4), "\n")
cat("等 n、等 s 时 S_book = s/sqrt(n)，而差值的标准误是 s*sqrt(2/n)；",
    "书里的公式少了一个 sqrt(2)（问题 186）。\n")
cat("名义 95% 区间的实际覆盖率 =",
    round(2 * pnorm(qnorm(0.975) / sqrt(2)) - 1, 4), "\n")
cat("名义 5% 双侧检验的实际 I 类错误 =",
    round(2 * (1 - pnorm(qnorm(0.975) / sqrt(2))), 4), "\n")
cat("名义 5% 单侧检验的实际 I 类错误 =",
    round(1 - pnorm(qnorm(0.95) / sqrt(2)), 4), "\n\n")

## 3. 四个标准在同一份期中数据上的打分
cat("== 3. 四个标准的教学打分（教学数据，不是表 14.1） ==\n")
pbest <- function(d, s, i) {
  f <- function(zz) {
    val <- dnorm((zz - d[i]) / s[i]) / s[i]
    for (g in seq_along(d)[-i]) val <- val * pnorm((zz - d[g]) / s[g])
    val
  }
  integrate(Vectorize(f), -Inf, Inf, rel.tol = 1e-9)$value
}
crit <- function(means, s, n, Nfinal, alpha = 0.05, dstar = 0, book = TRUE) {
  k <- length(means) - 1
  d <- means[-1] - means[1]
  if (book) {
    S_int  <- sapply(1:k, function(i) S_book(s[i + 1], s[1], n, n))
    S_fin  <- sapply(1:k, function(i) S_book(s[i + 1], s[1], Nfinal, Nfinal))
    S_pred <- S_fin
  } else {
    S_int  <- sqrt(s[-1]^2 / n + s[1]^2 / n)
    S_fin  <- sqrt(s[-1]^2 / Nfinal + s[1]^2 / Nfinal)
    S_pred <- S_fin
  }
  c1 <- 1 - pnorm(qnorm(1 - alpha) - d / S_fin)
  L <- d - qnorm(1 - alpha / 2) * S_int
  U <- d + qnorm(1 - alpha / 2) * S_int
  c2 <- ifelse(L >= 0, 1 - alpha, ifelse(U < 0, 0, pnorm(d / S_int) - alpha / 2))
  c3 <- pnorm((d - dstar) / S_pred)
  c4 <- sapply(1:k, function(i) pbest(d, S_int, i))
  list(d = d, S_int = S_int, S_fin = S_fin, L = L, U = U,
       C1 = c1, C2 = c2, C3 = c3, C4 = c4)
}
means <- c(100, 106, 107, 108)
sds   <- c(10, 2, 15, 15)
n_int <- 20
N_fin <- 50
book <- crit(means, sds, n_int, N_fin, dstar = 5, book = TRUE)
std  <- crit(means, sds, n_int, N_fin, dstar = 5, book = FALSE)
fmt <- function(x) paste0(round(100 * x, 1), "%")
cat("均值 =", means, "；SD =", sds, "；期中 n =", n_int,
    "/组；最终 N =", N_fin, "/组；d* = 5\n")
cat("书公式：d =", round(book$d, 2), "；S_int =", round(book$S_int, 3),
    "；S_fin =", round(book$S_fin, 3), "\n")
cat("  C1 =", fmt(book$C1), "；C2 =", fmt(book$C2),
    "；C3 =", fmt(book$C3), "；C4 =", fmt(book$C4), "\n")
cat("  区间 (L,U)：", paste0("(", round(book$L, 2), ",", round(book$U, 2), ")",
    collapse = " "), "\n")
cat("标准误：S_int =", round(std$S_int, 3), "；S_fin =", round(std$S_fin, 3), "\n")
cat("  C1 =", fmt(std$C1), "；C2 =", fmt(std$C2),
    "；C3 =", fmt(std$C3), "；C4 =", fmt(std$C4), "\n")
cat("选择：书公式 C1→剂量", which.max(book$C1), "，C2→", which.max(book$C2),
    "，C3→", which.max(book$C3), "，C4→", which.max(book$C4), "\n")
cat("标准误 C1→剂量", which.max(std$C1), "，C2→", which.max(std$C2),
    "，C3→", which.max(std$C3), "，C4→", which.max(std$C4), "\n")
cat("C4 的三个概率之和 =", round(sum(book$C4), 6),
    "（积分公式的自洽检查）\n\n")

## 4. 共同主要终点：联合最大 vs 和分数
cat("== 4. 表 14.6 情景 2：联合最大概率不可能接近 50% ==\n")
m1 <- c(0.50, 0.51, 0.52, 0.53)
m2 <- c(0.50, 0.51, 0.53, 0.52)
sd0 <- 0.03
n_arm <- 25
set.seed(20261117)
nsim <- 50000
y1 <- sapply(1:4, function(i) rnorm(nsim, m1[i], sd0 / sqrt(n_arm)))
y2 <- sapply(1:4, function(i) rnorm(nsim, m2[i], sd0 / sqrt(n_arm)))
best1 <- max.col(y1, ties.method = "first")
best2 <- max.col(y2, ties.method = "first")
joint <- sapply(1:4, function(i) mean(best1 == i & best2 == i))
sumscore <- sapply(1:4, function(i) mean(max.col(y1 + y2, ties.method = "first") == i))
marg1 <- sapply(1:4, function(i) mean(best1 == i))
marg2 <- sapply(1:4, function(i) mean(best2 == i))
cat("端点 1 各自最佳：", fmt(marg1), "\n")
cat("端点 2 各自最佳：", fmt(marg2), "\n")
cat("同一剂量在两个端点都最佳（联合最大）：", fmt(joint), "\n")
cat("两终点和分数最大：", fmt(sumscore), "\n")
cat("书表 14.6 的 C4 行（SD1=SD2=.03）：剂量 2/3/4 = 0.3%/50.0%/49.7%",
    "（N=100）\n")
cat("联合最大给不出 50/50；和分数在剂量 3/4 之间约 50/50，",
    "这正是表 14.6 的形状（问题 197）。\n\n")

## 5. 条件功效：非中心 t 与正态近似
cat("== 5. 条件功效：非中心 t 与正态近似 ==\n")
d_obs <- 5; s_pool <- 10; n_fin <- 100
ncp <- d_obs / (s_pool * sqrt(2 / n_fin))
cp_norm <- 1 - pnorm(qnorm(0.95) - ncp)
cp_t <- 1 - pt(qt(0.95, df = 2 * n_fin - 2), df = 2 * n_fin - 2, ncp = ncp)
cat("d =", d_obs, "，s =", s_pool, "，N =", n_fin,
    "/组：ncp =", round(ncp, 3), "\n")
cat("正态近似 =", round(cp_norm, 4), "；非中心 t =", round(cp_t, 4), "\n\n")

## 6. 表 14.2 的 C1 在极小 SD 下为什么是 33.3%
cat("== 6. 条件功效在极小 SD 下的并列 ==\n")
cat("书设定：均值 .50/.51/.52/.53，总 N=100（25/组），期中 20%（5/组）。\n")
cat("用书里的 S̃（等 n、等 s 时为 s/sqrt(n)）算三个剂量的非中心参数与功效：\n")
sdg <- c(.005, .01, .02, .03, .05, .1, .2)
for (s in sdg) {
  Sfin <- s / 5
  d <- c(.01, .02, .03)
  p <- 1 - pnorm(qnorm(.95) - d / Sfin)
  cat(sprintf("SD=%.3f：ncp=%s；power=%s\n", s,
              paste(round(d / Sfin, 2), collapse = "/"),
              paste(round(p, 4), collapse = "/")))
}
cat("SD=.005 与 .01 时三个剂量都接近 100% 功效，argmax 由并列打破规则决定；",
    "书里给出 33.3%/33.3%/33.3%，说明是在三个试验剂量间等概率随机挑一个，",
    "不是条件功效本身有区分力（问题 200）。\n\n")

## 7. p^+ 与后验概率的区别
cat("== 7. 精密度 p^+ 不是后验概率 d>0 ==\n")
z <- 1
cat("z=1, alpha=.05：p^+ = Phi(1)-.025 =", round(pnorm(z) - .025, 4),
    "；平坦先验下 P(d>0|data) = Phi(1) =", round(pnorm(z), 4), "\n")
cat("两者相差 alpha/2；书里的 p^+ 是『d 落在 CI 正部』的后验概率，",
    "不是 P(d>0)，也不是通常的置信水平（问题 189）。\n\n")

cat("== 完 ==\n")
