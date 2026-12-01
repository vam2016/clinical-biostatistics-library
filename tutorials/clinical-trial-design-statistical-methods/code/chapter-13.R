# 第 13 章 适应性试验设计 —— 复现脚本
# 只用 R 基础包；固定种子；数据均为教学构造，非原书数据。
# 对应讲义：图 13.1（Fisher 组合）、图 13.2（条件效能）、图 13.3（alpha 保持）、
#           练习 13.2 / 13.3 / 13.5 / 13.6 / 13.10。

cat("R:", R.version.string, "\n")
set.seed(20261213)

## ---- 1. Fisher 组合检验（图 13.1、练习 13.2 / 13.3） ----
chi2sf_erlang <- function(x, K) {
  u <- x / 2
  exp(-u) * sum(sapply(0:(K - 1), function(j) u^j / factorial(j)))
}
p1 <- 0.04; p2 <- 0.03; K <- 2; alpha <- 0.05
X <- -2 * sum(log(c(p1, p2)))
crit <- qchisq(1 - alpha, 2 * K)
pv <- pchisq(X, 2 * K, lower.tail = FALSE)
pv_erlang <- chi2sf_erlang(X, K)
cat("\n[1] Fisher 组合检验\n")
cat("p1=", p1, " p2=", p2, " -> X =", round(X, 4), "\n", sep = "")
cat("chi2_4 临界值(qchisq) =", round(crit, 4),
    " 组合 p 值(pchisq) =", round(pv, 6),
    " Erlang 闭式 =", round(pv_erlang, 6), "\n", sep = "")
cat("结论:", ifelse(pv < alpha, "拒绝 H0", "不拒绝 H0"), "\n")
cat("Erlang 闭式在 x=crit 处 =", round(chi2sf_erlang(crit, K), 6),
    "（应 = alpha）\n")
for (kk in 1:6) cat("  K=", kk, " 临界值 chi2_", 2 * kk, " = ",
    round(qchisq(0.95, 2 * kk), 3), "\n", sep = "")

## ---- 2. 条件效能与样本量重估（图 13.2、练习 13.5 / 13.6） ----
cp_fun <- function(m, Z1, t1, theta, c = qnorm(0.975)) {
  b1 <- sqrt(t1) * Z1
  if (m <= t1 + 1e-9) return(as.numeric(b1 / sqrt(m) > c))
  1 - pnorm((c * sqrt(m) - b1 - theta * (m - t1)) / sqrt(m - t1))
}
Z1 <- 0.8; t1 <- 0.5; theta <- 2.8
cat("\n[2] 条件效能（Z1=", Z1, ", t1=", t1, ", theta=", theta, "）\n", sep = "")
cat("  CP(m=1, theta) =", round(cp_fun(1, Z1, t1, theta), 4), "\n")
cat("  CP(m=1, theta=0) =", round(cp_fun(1, Z1, t1, 0), 4),
    "  CP(m=1, theta=5) =", round(cp_fun(1, Z1, t1, 5), 4), "\n")
m_need <- uniroot(function(m) cp_fun(m, Z1, t1, theta) - 0.80,
                  c(t1 + 1e-6, 6))$root
cat("  达到 CP=0.80 的最小 m =", round(m_need, 4),
    " -> CP =", round(cp_fun(m_need, Z1, t1, theta), 4), "\n")
cat("  案例：p1=2(1-Phi(0.8)) =", round(2 * (1 - pnorm(0.8)), 4), "\n")
cat("  p1=0.424, p2=0.03 -> X =", round(-2 * sum(log(c(0.424, 0.03))), 3),
    " (临界 ", round(crit, 3), ") -> ",
    ifelse(-2 * sum(log(c(0.424, 0.03))) > crit, "拒绝", "不拒绝"), "\n", sep = "")

## ---- 3. H0 下 alpha 保持模拟（图 13.3、练习 13.10） ----
# 预设规则：阶段1 的 CP 代理低 -> 阶段2 加样；两阶段各用新数据算 p 值。
# 对照：把两阶段数据合并做一次 z 检验（朴素） vs Fisher 组合（保 alpha）。
chi2sf4 <- function(x) exp(-x / 2) * (1 + x / 2)
alpha_sim <- function(n1 = 100, mult = 2, thr = 0.6, R = 20000) {
  rej_naive <- 0; rej_fisher <- 0; n_add <- 0
  for (r in seq_len(R)) {
    s1 <- sum(rnorm(n1) - rnorm(n1))
    z1 <- s1 / sqrt(2 * n1)
    p1s <- 2 * (1 - pnorm(abs(z1)))
    cp_proxy <- pnorm(z1 / 2 + 0.5)          # 冻结的单调代理，仅依赖阶段1
    n2 <- if (cp_proxy < thr) round(n1 * (mult - 1)) else n1
    n2 <- max(n2, n1)                         # 只加不减
    if (n2 > n1) n_add <- n_add + 1
    s2 <- sum(rnorm(n2) - rnorm(n2))
    z2 <- s2 / sqrt(2 * n2)
    p2s <- 2 * (1 - pnorm(abs(z2)))
    z_pool <- (s1 + s2) / sqrt(2 * (n1 + n2))
    if (abs(z_pool) > qnorm(0.975)) rej_naive <- rej_naive + 1
    Xs <- -2 * sum(log(pmax(c(p1s, p2s), 1e-12)))
    if (chi2sf4(Xs) < alpha) rej_fisher <- rej_fisher + 1
  }
  c(naive = rej_naive / R, fisher = rej_fisher / R, add_rate = n_add / R)
}
cat("\n[3] H0 下模拟（目标 alpha=0.05, R=20000）\n")
for (cfg in list(c(100, 2, 0.6), c(100, 4, 0.6), c(100, 2, 0.95))) {
  r <- alpha_sim(cfg[1], cfg[2], cfg[3])
  cat("  n1=", cfg[1], " mult=", cfg[2], " thr=", cfg[3],
      ": 朴素合并=", round(r["naive"], 4), " Fisher=", round(r["fisher"], 4),
      " 加样触发率=", round(r["add_rate"], 3), "\n", sep = "")
}
cat("  说明：Fisher 柱应贴 0.05（剩余为 Monte Carlo 误差）；朴素合并把两阶段\n")
cat("        数据倒在一起用 1.96，等于多做一次未校正检验，alpha 会漂。\n")
cat("        这是教学近似模拟（CP 用单调代理），不冒充原书或论文正式结论。\n")

## ---- 4. Fisher 两阶段设计的 alpha0 表（13.2、原书表 13.1 的读法） ----
cat("\n[4] Fisher 两阶段设计：c_0.05 与 alpha0(alpha1)\n")
c05 <- exp(-qchisq(0.95, 4) / 2)
cat("  c_0.05 = exp(-chi2_4,0.95/2) =", round(c05, 6), "（书值 0.0087）\n")
for (a1 in c(0.1, 0.2, 0.3, 0.4, 0.5, 0.6)) {
  f <- function(a0) a0 + c05 * (log(a1) - log(a0)) - 0.05
  a0 <- uniroot(f, c(c05, a1 - 1e-10))$root
  cat("  alpha1=", a1, " -> alpha0=", round(a0, 4), "\n", sep = "")
}

## ---- 5. 原书 13.3 的两阶段条件效能公式（练习 13.12/13.13） ----
cat("\n[5] 原书 13.3：n2、c 与条件效能\n")
n1 <- 100; Z1b <- 2.0; sig <- 1; theta_b <- 0.4
zF <- qnorm(0.975); zbeta <- qnorm(0.80)
n2b <- ((zF + zbeta) / Z1b)^2 * n1
cb <- (Z1b^2 + zF * (zF + zbeta)) / sqrt(Z1b^2 + (zF + zbeta)^2)
cp_book <- 1 - pnorm((sqrt(n1 + n2b) * cb - sqrt(n1) * Z1b) / sqrt(n2b) -
                       sqrt(n2b) * theta_b / (2 * sig))
cat("  n1=100, Z1=2.0, theta=0.4, zF=1.96, zbeta=0.8416\n")
cat("  n2 =", round(n2b, 2), " c =", round(cb, 4),
    " CP(theta=0.4) =", round(cp_book, 4), "（应 = 0.80）\n")

## ---- 6. 适应性成组序贯的 T_k 结构（13.4） ----
cat("\n[6] 适应性成组序贯：T_k=(1/sqrt(k)) sum Z_j 的矩\n")
set.seed(1313); R <- 100000; K <- 5
Zmat <- matrix(rnorm(R * K), R, K)
Tmat <- t(apply(Zmat, 1, function(z) cumsum(z) / sqrt(seq_len(K))))
cat("  E[T_1]=", round(mean(Tmat[,1]), 3), " SD[T_1]=", round(sd(Tmat[,1]), 3),
    " E[T_5]=", round(mean(Tmat[,5]), 3), " SD[T_5]=", round(sd(Tmat[,5]), 3), "\n")
cat("  Corr(T_2,T_5)=", round(cor(Tmat[,2], Tmat[,5]), 3),
    "（理论 sqrt(2/5)=", round(sqrt(2/5), 3), "）\n")

## ---- 7. 自行设计试验的权重递归（13.5、教学路径） ----
cat("\n[7] 自行设计试验：一条教学路径（n_k=100, theta_hat=0.4, alpha=0.025 单边, power=0.8）\n")
zalpha <- qnorm(0.975); zbeta <- qnorm(0.80); sig <- 1; nk <- 100
S <- c(2.0, 1.6)  # 教学设定的两组 S_k
w <- numeric(2); sumw2 <- 0
for (k in 1:2) {
  zpart <- (zalpha - sum(w[seq_len(k - 1)] * S[seq_len(k - 1)])) /
    sqrt(1 - sumw2)
  Nstar <- 4 * sig^2 / 0.4^2 * (zpart + zbeta)^2
  wk <- sqrt(nk / Nstar * (1 - sumw2))
  cat("  k=", k, ": N_k*=", round(Nstar, 2), " w_k=", round(wk, 4),
      " sum w^2=", round(sumw2 + wk^2, 4), "\n", sep = "")
  if (sumw2 + wk^2 >= 1) {
    w[k] <- sqrt(1 - sumw2)
    cat("  -> sum w^2 达到 1，第 ", k, " 组为最后一组，重设 w_", k, "=",
        round(w[k], 4), "\n", sep = "")
    break
  }
  w[k] <- wk; sumw2 <- sumw2 + wk^2
}
cat("  最终权重 w=", paste(round(w, 4), collapse = ", "),
    "；T_K=", round(sum(w * S), 4), "；z_0.975=", round(zalpha, 4), "\n", sep = "")

cat("\n完成。\n")
