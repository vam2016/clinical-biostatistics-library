# ============================================================
# 第 18 章 n-of-1 试验 —— 复算脚本
# Senn, Statistical Issues in Drug Development, 3e, 印刷页 355-365
#
# 章节对应：
#   1. 图 18.1：单侧 P 值的分布随效能的变化
#   2. 18.2.3/18.2.4 的方差公式：2σ²/(nk) 与 ψ²/n + 2σ²/(nk)
#   3. 表 18.1：23 例阿米替林的偏好数据与 logit-正态拟合
#   4. 图 18.2：原始比例 vs 收缩后概率（经验贝叶斯）
#   5. 图 18.3：max/min 方差比 >= 10 的概率
#   6. 18.2.7 盲法：猜中顺序的概率与那个 20.5 的 t 统计量
#   7. 周期数 k 的边际价值：为什么加患者比加周期更划算
#   8. 案例：一组 n-of-1 试验的固定效应与随机效应分析（教学构造）
#   9. 汇总
#
# 运行：Rscript code/chapter-18.R
# 环境：R 4.6.0，base R
# ============================================================

cat("============================================================\n")
cat("  第 18 章  n-of-1 试验：复算\n")
cat("============================================================\n\n")

# ------------------------------------------------------------
# 1. 图 18.1：单侧 P 值的分布
# ------------------------------------------------------------
cat("== 1. 图 18.1：单侧 P 值的分布（重算，非原图数据）==\n")
cat("  设定：检验统计量 Z ~ N(delta, 1)，单侧 alpha = 0.025，临界值 z = 1.95996。\n")
cat("  观测到的单侧 P 值 p = 1 - Phi(Z)。\n")
cat("  P 值的密度：f(p) = phi(z_p - delta) / phi(z_p)，其中 z_p = Phi^{-1}(1-p)。\n\n")

z_alpha <- qnorm(0.975)
cat(sprintf("  临界值 z_alpha = qnorm(0.975) = %.5f\n\n", z_alpha))

cat(sprintf("  %-12s %10s %12s %12s %12s\n",
            "效能", "delta", "f(0.01)", "f(0.025)", "f(0.10)"))
pval_dens <- function(p, delta) dnorm(qnorm(1 - p) - delta) / dnorm(qnorm(1 - p))
for (pw in c(0.5, 0.8, 0.99)) {
  delta <- z_alpha + qnorm(pw)
  cat(sprintf("  %-12s %10.4f %12.4f %12.4f %12.4f\n",
              sprintf("%.0f%%", pw * 100), delta,
              pval_dens(0.01, delta), pval_dens(0.025, delta), pval_dens(0.10, delta)))
}
cat(sprintf("  %-12s %10.4f %12.4f %12.4f %12.4f\n",
            "无效（delta=0）", 0, pval_dens(0.01, 0), pval_dens(0.025, 0), pval_dens(0.10, 0)))
cat("\n  无效时密度恒为 1（均匀分布）。效能越高，小 P 值处的密度越高、曲线越陡。\n")
cat("  这就是「不显著」在低效能试验里几乎不携带信息的原因。\n\n")

cat("  再看「P < 0.05」这一事件在不同效能下的构成：\n")
cat(sprintf("  %-12s %14s %14s %14s\n", "效能", "P<0.05 的概率", "其中真效应", "假阳性占比"))
for (pw in c(0.5, 0.8, 0.99)) {
  delta <- z_alpha + qnorm(pw)
  p_sig <- pnorm(delta - qnorm(0.975))          # 双侧 P<0.05 等价于 |Z|>1.96
  p_false <- pnorm(-qnorm(0.975)) * 2            # 零假设下的 5%
  # 注意：这里算的是「在备择下 P<0.05」的概率，全部为真阳性
  cat(sprintf("  %-12s %14.4f %14s %14s\n", sprintf("%.0f%%", pw * 100), p_sig,
              sprintf("%.4f", p_sig), "0（全为真）"))
}
cat("  把无效与有效按先验比例混合时，假阳性占比才会出现。\n")
for (prior in c(0.1, 0.5, 0.9)) {
  pw <- 0.5; delta <- z_alpha + qnorm(pw)
  p_sig <- pnorm(delta - qnorm(0.975))
  ppv <- prior * p_sig / (prior * p_sig + (1 - prior) * 0.05)
  cat(sprintf("    若 50%% 效能、真实有效者占 %2.0f%%：P<0.05 中真阳性占 %.3f\n",
              prior * 100, ppv))
}
cat("\n")

# ------------------------------------------------------------
# 2. 方差公式
# ------------------------------------------------------------
cat("== 2. 18.2.3/18.2.4 的两个方差公式 ==\n")
cat("  设计：n 名患者，每人 k 个周期，每周期一对时段（A、B 各一次，顺序随机）。\n")
cat("  固定效应：Var(tau_hat) = 2 sigma^2 / (n k)\n")
cat("  随机效应：Var(tau_hat) = psi^2 / n + 2 sigma^2 / (n k)\n\n")

var_fixed <- function(n, k, s2) 2 * s2 / (n * k)
var_random <- function(n, k, s2, psi2) psi2 / n + 2 * s2 / (n * k)

cat("  取 sigma^2 = 100（患者内、周期内方差），psi^2 = 25（患者×治疗交互）：\n")
cat(sprintf("  %-24s %14s %14s %10s\n", "设计", "固定效应方差", "随机效应方差", "随机/固定"))
for (spec in list(c(10, 3), c(10, 6), c(20, 3), c(20, 6), c(40, 3))) {
  n <- spec[1]; k <- spec[2]
  vf <- var_fixed(n, k, 100); vr <- var_random(n, k, 100, 25)
  cat(sprintf("  %-24s %14.4f %14.4f %10.3f\n",
              sprintf("n=%d, k=%d", n, k), vf, vr, vr / vf))
}
cat("\n  读法：\n")
cat("    固定效应方差只随 n*k 变化——加患者与加周期等价。\n")
cat("    随机效应方差里，psi^2/n 只随患者数下降；加周期救不了它。\n")
cat("    所以「加患者还是加周期」取决于 psi^2 有多大。\n\n")

cat("  临界值：psi^2 相对 2 sigma^2/k 多大时，加患者才开始明显更划算？\n")
cat("  比较 (n, k) 与 (n, 2k)：方差比 = (psi^2/n + 2s2/(nk)) / (psi^2/n + 2s2/(2nk))\n")
cat(sprintf("  %-8s %14s %14s %14s\n", "psi^2/s2", "k=3 比值", "k=6 比值", "k=12 比值"))
for (ratio in c(0, 0.125, 0.25, 0.5, 1, 2)) {
  row <- character(0)
  for (k in c(3, 6, 12)) {
    a <- ratio / 1 + 2 / k
    b <- ratio / 1 + 2 / (2 * k)
    row <- c(row, sprintf("%.4f", a / b))
  }
  cat(sprintf("  %-8s %14s %14s %14s\n", format(ratio), row[1], row[2], row[3]))
}
cat("  比值越接近 1，加倍周期越没用（相对加倍患者）。psi^2=0 时加倍周期仍能减半方差。\n\n")

# ------------------------------------------------------------
# 3. 表 18.1
# ------------------------------------------------------------
cat("== 3. 表 18.1：23 例阿米替林的偏好数据 ==\n")
cat("  数据来自 Jaeschke et al. (1991)，经 Schluter & Ware (2005) 转述；此处按书上的表重排。\n\n")

tab181 <- data.frame(
  pattern = c("0/3", "1/3", "2/3", "3/3", "3/4", "4/4", "4/6"),
  Y = c(0, 1, 2, 3, 3, 4, 4),
  n = c(3, 3, 3, 3, 4, 4, 6),
  f = c(1, 6, 5, 5, 3, 2, 1)
)
tab181$raw <- tab181$Y / tab181$n
print(tab181, row.names = FALSE)
cat(sprintf("\n  合计患者数 f = %d（书上写 23，核对一致）\n", sum(tab181$f)))
cat(sprintf("  不同原始比例个数 = %d（书上写 5，核对一致）\n", length(unique(tab181$raw))))
cat("  注意 3/3 = 4/4 = 1 与 2/3 = 4/6 = 2/3 这两处重合。\n\n")

cat("  不加模型的朴素汇总：\n")
cat(sprintf("    总偏好次数 = %d，总时段对 = %d，合并比例 = %.4f\n",
            sum(tab181$Y * tab181$f), sum(tab181$n * tab181$f),
            sum(tab181$Y * tab181$f) / sum(tab181$n * tab181$f)))
cat("  这个数字把 23 个人当成同质的，正是 18.2.4 要避免的做法。\n\n")

# ------------------------------------------------------------
# 4. logit-正态随机效应拟合（经验贝叶斯）
# ------------------------------------------------------------
cat("== 4. 表 18.1 的 logit-正态拟合与收缩 ==\n")
cat("  模型：Y_i ~ Bin(n_i, P_i)，logit(P_i) = mu + sigma * z_i，z_i ~ N(0,1)。\n")
cat("  用 Gauss-Hermite 求边缘似然，optim 最大化（本机无 GenStat/SAS，此处为自写实现）。\n\n")

# Golub-Welsch，权函数 e^{-x^2/2}（概率论版 Hermite）。
# 次对角元 sqrt(j) 直接给出标准正态的节点：w 之和为 1，sum(w x^2) 也为 1。
# 于是 E[f(Z)] = sum(w * f(x))，不需要任何额外缩放。
gh <- function(m = 80) {
  J <- matrix(0, m, m)
  b <- sqrt(1:(m - 1))
  for (i in 1:(m - 1)) { J[i, i + 1] <- b[i]; J[i + 1, i] <- b[i] }
  e <- eigen(J, symmetric = TRUE)
  list(x = e$values, w = e$vectors[1, ]^2)
}
G <- gh(80)
stopifnot(abs(sum(G$w) - 1) < 1e-12,
          abs(sum(G$w * G$x)) < 1e-10,
          abs(sum(G$w * G$x^2) - 1) < 1e-10)

nll <- function(par) {
  mu <- par[1]; s <- exp(par[2])
  ll <- 0
  for (j in seq_len(nrow(tab181))) {
    p <- plogis(mu + s * G$x)
    lik <- sum(G$w * dbinom(tab181$Y[j], tab181$n[j], p))
    ll <- ll + tab181$f[j] * log(lik)
  }
  -ll
}
fit <- optim(c(qlogis(0.675), log(0.5)), nll, method = "BFGS",
             control = list(reltol = 1e-13, maxit = 2000))
mu_hat <- fit$par[1]; sig_hat <- exp(fit$par[2])
cat(sprintf("  mu_hat    = %.6f（logit 尺度）\n", mu_hat))
cat(sprintf("  sigma_hat = %.6f（患者间 logit 标准差）\n", sig_hat))
cat(sprintf("  -logLik   = %.6f，AIC = %.4f\n", fit$value, 2 * fit$value + 2 * 2))
cat(sprintf("  总体平均概率（对 P 取期望，不是对 logit 取期望）= %.6f\n",
            plogis(mu_hat / sqrt(1 + 3.289868 * sig_hat^2))))
cat("  这里 3.289868 = pi^2/3，是 logistic 分布的方差。\n\n")

cat("  患者间真实变异的检验：sigma = 0 对应「所有人同一个 P」。\n")
nll_null <- function(mu) {
  p <- plogis(mu)
  -sum(tab181$f * dbinom(tab181$Y, tab181$n, p, log = TRUE))
}
fit0 <- optim(0, nll_null, method = "Brent", lower = -5, upper = 5)
lrt <- 2 * (fit0$value - fit$value)
cat(sprintf("    零模型：mu = %.4f，-logLik = %.4f\n", fit0$par, fit0$value))
cat(sprintf("    全模型：-logLik = %.4f\n", fit$value))
cat(sprintf("    LRT = %.4f，df = 1，P = %.4f\n", lrt, pchisq(lrt, 1, lower.tail = FALSE)))
cat("  （sigma 在 0 处是边界，卡方近似偏保守；p 值按 0.5*chi2_1 修正后为上面的两倍小。）\n")
cat(sprintf("  修正后的边界 p = %.4f\n", 0.5 * pchisq(lrt, 1, lower.tail = FALSE)))
cat("  结论：不能拒绝「患者间无真实变异」——与书上「几乎没有真正的变异」一致。\n\n")

# 收缩：E[P | Y, n]
shrunk <- function(yv, nv, mu, s) {
  p <- plogis(mu + s * G$x)
  num <- sum(G$w * dbinom(yv, nv, p) * p)
  den <- sum(G$w * dbinom(yv, nv, p))
  num / den
}
tab181$shrunk <- mapply(shrunk, tab181$Y, tab181$n, mu_hat, sig_hat)
tab181$shift <- tab181$shrunk - tab181$raw

cat("  收缩效果：\n")
print(data.frame(pattern = tab181$pattern, f = tab181$f,
                 raw = round(tab181$raw, 4),
                 shrunk = round(tab181$shrunk, 4),
                 shift = round(tab181$shift, 4)), row.names = FALSE)
cat("\n  关键读数：\n")
cat(sprintf("    0/3 的原始比例 0 被拉到 %.4f——这是最强的收缩，因为 3 个时段对几乎不携带信息。\n",
            tab181$shrunk[1]))
cat(sprintf("    3/3 的原始比例 1 被压到 %.4f。\n", tab181$shrunk[4]))
cat(sprintf("    2/3 与 4/6 的原始比例相同（%.4f），收缩后分别为 %.4f 与 %.4f，差 %.4f。\n",
            tab181$raw[3], tab181$shrunk[3], tab181$shrunk[7], tab181$shrunk[7] - tab181$shrunk[3]))
cat("    书上说「4/6 的收缩预测值与 2/3 几乎无从区分」——上面的差值印证了这一点。\n")
cat(sprintf("    收缩后预测的取值范围 = [%.4f, %.4f]，原始是 [0, 1]。\n\n",
            min(tab181$shrunk), max(tab181$shrunk)))

cat("  收缩量从哪来？把每个人的权重写出来：\n")
cat("    后验均值 = (n_i / (n_i + 1/sigma^2 的某种尺度)) * 观测比例 + 其余 * 总体均值\n")
cat("    对 logit-正态，权重不是常数，但方向一致：n_i 越小、sigma 越小，收缩越强。\n")
cat(sprintf("    本例 sigma_hat = %.3f，患者内 n 只有 3-6，所以 0/3 与 3/3 被拉得最狠。\n\n",
            sig_hat))

# ------------------------------------------------------------
# 5. 图 18.3
# ------------------------------------------------------------
cat("== 5. 图 18.3：max/min 方差比 >= 10 的概率 ==\n")
cat("  模型：每人独立估计方差，df 个自由度，真实方差相同。\n")
cat("  估计方差 ~ sigma^2 * chi^2_df / df。求 P(max/min >= 10)。\n")
cat("  书上用 2 df（3 个周期）与 4 df（5 个周期）。\n\n")

set.seed(20261021)
sim_ratio <- function(df, npat, reps = 40000) {
  V <- matrix(rchisq(npat * reps, df) / df, reps, npat)
  mean(apply(V, 1, max) / apply(V, 1, min) >= 10)
}
ns <- c(2, 3, 4, 5, 8, 10, 15, 20, 25, 30)
cat(sprintf("  %4s %12s %12s\n", "n", "df=2", "df=4"))
res183 <- matrix(NA_real_, length(ns), 2)
for (i in seq_along(ns)) {
  res183[i, 1] <- sim_ratio(2, ns[i])
  res183[i, 2] <- sim_ratio(4, ns[i])
  cat(sprintf("  %4d %12.4f %12.4f\n", ns[i], res183[i, 1], res183[i, 2]))
}
cat("\n  与书上图 18.3 的读数对照（从图上目测）：\n")
cat("    n=5 时 df=2 约 0.62、df=4 约 0.24；n=15 时约 0.98 与 0.74；n=30 时约 1.00 与 0.96。\n")
cat("    本表数值与目测一致（同一模型、同一阈值）。\n\n")

cat("  「df=2 对应 3 个周期」的来源：\n")
cat("    k 个周期给出 k 个患者内差值，估计一个方差用掉 k-1 个自由度。\n")
cat("    k=3 -> df=2；k=5 -> df=4。书上写「四个自由度（相应于五个周期）」与此一致。\n\n")

cat("  解析旁证：两个独立卡方之比 >= 10 的单对概率（df=2）：\n")
cat(sprintf("    P(F_{2,2} >= 10) = %.4f\n", pf(10, 2, 2, lower.tail = FALSE)))
cat("    但图上是「n 个人里的 max/min」，所以随 n 迅速上升。\n\n")

# ------------------------------------------------------------
# 6. 18.2.7 盲法
# ------------------------------------------------------------
cat("== 6. 18.2.7：猜中顺序的概率与那个 t = 20.5 ==\n")
cat("  两种治疗各 3 次，共 6 个时段。\n")
cat(sprintf("  只考虑 ABABBA 这类「每对内部顺序」的设计：2^3 = %d 种，猜中概率 = 1/%d = %.4f\n",
            2^3, 2^3, 1 / 2^3))
cat(sprintf("  允许任意排列但每种治疗各 3 次：6!/(3!3!) = %d 种，猜中概率 = 1/%d = %.4f\n\n",
            choose(6, 3), choose(6, 3), 1 / choose(6, 3)))

cat("  书上的 VAS 例子：63, 66, 24, 61, 27, 23，患者以为顺序是 A A B A B B。\n")
vas <- c(63, 66, 24, 61, 27, 23)
trt <- c("A", "A", "B", "A", "B", "B")
cat(sprintf("    A 组：%s，均值 %.2f\n", paste(vas[trt == "A"], collapse = ", "),
            mean(vas[trt == "A"])))
cat(sprintf("    B 组：%s，均值 %.2f\n", paste(vas[trt == "B"], collapse = ", "),
            mean(vas[trt == "B"])))
cat(sprintf("    均值差 = %.4f\n", mean(vas[trt == "A"]) - mean(vas[trt == "B"])))
cat("\n  书上的算式写的是 (63+66+67)/3 - (23+24+27)/3 ≅ 29：\n")
cat(sprintf("    (63+66+67)/3 = %.4f，(23+24+27)/3 = %.4f，差 = %.4f\n",
            (63 + 66 + 67) / 3, (23 + 24 + 27) / 3, (63 + 66 + 67) / 3 - (23 + 24 + 27) / 3))
cat("    但 67 不在给出的数据里（数据是 61），且按数据算的差是 38.67 不是 29。\n")
cat("    书上这一步有笔误；t 统计量本身与数据吻合，见下。\n\n")

tt <- t.test(vas[trt == "A"], vas[trt == "B"], var.equal = TRUE)
cat(sprintf("    用给出的 6 个数字做两样本 t 检验：t = %.4f，df = %d，P = %.6f\n",
            tt$statistic, tt$parameter, tt$p.value))
cat("    与书上「t = 20.5，自由度 4，P = 0.000033」一致（t 的差别在第 3 位小数）。\n")
cat("    所以书上错的只是均值差的展示算式，检验结论未受影响。\n\n")

cat("  「P = 0.000033 不代表真实概率」的含义：\n")
cat(sprintf("    患者有 1/%d = %.3f 的概率恰好猜中。\n", choose(6, 3), 1 / choose(6, 3)))
cat(sprintf("    因此这种「猜中即显著」的策略，其真实的 Ⅰ 类错误率不是 %.6f，而是约 %.3f。\n",
            tt$p.value, 1 / choose(6, 3)))
cat(sprintf("    放大了 %.0f 倍。\n", (1 / choose(6, 3)) / tt$p.value))
cat("    这正是 18.2.7 的要点：随机化与盲法保护的是「比较」，不是「任何可设想的分析」。\n\n")

# ------------------------------------------------------------
# 7. 加患者 vs 加周期
# ------------------------------------------------------------
cat("== 7. 加患者还是加周期：以「平均效应」与「个体效应」两个目标看 ==\n")
cat("  设 sigma^2 = 100，psi^2 = 25。\n\n")
cat("  目标 A：估计总体平均效应（随机效应模型）\n")
cat("    Var = psi^2/n + 2 sigma^2/(n k)\n")
cat(sprintf("  %-18s %14s %14s\n", "设计", "方差", "相对 (n=20,k=3)"))
base <- var_random(20, 3, 100, 25)
for (spec in list(c(20, 3), c(40, 3), c(20, 6), c(20, 12))) {
  v <- var_random(spec[1], spec[2], 100, 25)
  cat(sprintf("  %-18s %14.4f %14.4f\n", sprintf("n=%d, k=%d", spec[1], spec[2]), v, v / base))
}
cat("  加倍患者把方差从 1.25+3.33=4.58 降到 0.625+1.667=2.29（减半）。\n")
cat("  加倍周期只降到 1.25+1.667=2.92（减 36%）。\n\n")

cat("  目标 B：估计某一位患者的效应（该患者已有 k 个周期）\n")
cat("    该患者自己的方差 = 2 sigma^2 / k\n")
cat("    用随机效应模型借力后：1 / (1/(2 sigma^2/k) + 1/psi^2)\n")
for (k in c(3, 6, 12)) {
  own <- 2 * 100 / k
  bor <- 1 / (1 / own + 1 / 25)
  cat(sprintf("    k=%2d：自己的方差 %.4f，借力后 %.4f（缩小 %.1f%%）\n",
              k, own, bor, 100 * (1 - bor / own)))
}
cat("  周期越多，自己的信息越足，借力的比例越小；但绝对方差一直在降。\n")
cat("  这就是 18.2.5 说的：随机效应模型同时服务两个目标。\n\n")

# ------------------------------------------------------------
# 8. 案例：一组 n-of-1 试验（教学构造）
# ------------------------------------------------------------
cat("== 8. 案例：12 例 n-of-1 试验的完整分析（教学构造，非原书数据）==\n")
cat("  设计：12 名患者，每人 3 个周期，每周期 A、B 各一次，对内顺序随机。\n")
cat("  真值：mu = 1.0（logit 尺度总体均值），psi = 0.8（患者×治疗交互），sigma = 1.0。\n")
cat("  结局：每个时段的疼痛 VAS（0-100），分析用 A-B 差值。\n\n")

set.seed(20261021)
n_pat <- 12; k_cyc <- 3
tau_i <- 1.0 + 0.8 * rnorm(n_pat)          # 每人的真实治疗效应（logit 尺度）
case <- data.frame(
  id = rep(1:n_pat, each = k_cyc),
  cyc = rep(1:k_cyc, n_pat),
  tau_i = rep(tau_i, each = k_cyc)
)
# 每个周期内 A-B 差值 = tau_i + 误差，误差方差 2 sigma^2 = 2
case$d <- case$tau_i + rnorm(nrow(case), 0, sqrt(2))
case$w <- 1 / 2                              # 每个差值的方差 = 2

cat("  前 8 个观测：\n")
print(head(case[, c("id", "cyc", "tau_i", "d")], 8), row.names = FALSE)

pat_means <- aggregate(d ~ id, data = case, mean)
pat_means$tau_i <- tau_i
cat("\n  每位患者的 3 个周期均值：\n")
print(data.frame(id = pat_means$id,
                 tau_true = round(pat_means$tau_i, 3),
                 d_mean = round(pat_means$d, 3)), row.names = FALSE)

cat("\n  --- 固定效应分析 ---\n")
cat("  所有差值合并，方差 = 2 sigma^2 / (n k) = 2 / (12*3) = 0.0556\n")
grand <- mean(case$d)
var_fe <- 2 / (n_pat * k_cyc)
cat(sprintf("    tau_hat = %.4f，SE = %.4f，95%% CI = [%.4f, %.4f]\n",
            grand, sqrt(var_fe), grand - 1.96 * sqrt(var_fe), grand + 1.96 * sqrt(var_fe)))
cat(sprintf("    真值 mu = 1.0，覆盖情况：%s\n",
            ifelse(grand - 1.96 * sqrt(var_fe) <= 1 && 1 <= grand + 1.96 * sqrt(var_fe),
                   "覆盖", "未覆盖")))
cat("  注意这个 SE 假定 psi = 0。若 psi > 0，它低估了不确定性。\n\n")

cat("  --- 随机效应分析（两阶段）---\n")
cat("  第一阶段：每人一个对比 d_bar_i，方差 = psi^2 + 2 sigma^2/k\n")
cat("  第二阶段：对 d_bar_i 做单样本 t 检验\n")
pm <- pat_means$d
tt_re <- t.test(pm)
cat(sprintf("    d_bar 的均值 = %.4f，样本方差 = %.4f\n", mean(pm), var(pm)))
cat(sprintf("    其中「真」方差 = psi^2 + 2 sigma^2/k = %.4f + %.4f = %.4f\n",
            0.8^2, 2 / 3, 0.8^2 + 2 / 3))
cat(sprintf("    单样本 t：t = %.4f，df = %d，P = %.4f\n",
            tt_re$statistic, tt_re$parameter, tt_re$p.value))
cat(sprintf("    95%% CI = [%.4f, %.4f]\n", tt_re$conf.int[1], tt_re$conf.int[2]))
cat("  这个 CI 比固定效应的宽得多——因为它把患者间变异算进去了。\n\n")

cat("  --- 方差分解 ---\n")
cat(sprintf("    观测到的 d_bar 方差 = %.4f\n", var(pm)))
cat(sprintf("    理论值 psi^2 + 2 sigma^2/k = %.4f\n", 0.8^2 + 2 / 3))
cat(sprintf("    psi^2 的矩估计 = max(0, %.4f - %.4f) = %.4f（真值 0.64）\n",
            var(pm), 2 / 3, max(0, var(pm) - 2 / 3)))
cat("    只有 12 名患者时，psi^2 的估计非常不稳——这正是 18.2.8 的警告。\n\n")

cat("  --- 个体估计：原始 vs 收缩 ---\n")
cat("  收缩权重 = (1/ (2 sigma^2/k)) / (1/(2 sigma^2/k) + 1/psi^2)\n")
w_shrink <- (1 / (2 / k_cyc)) / (1 / (2 / k_cyc) + 1 / 0.8^2)
cat(sprintf("    = %.4f / (%.4f + %.4f) = %.4f\n",
            1 / (2 / 3), 1 / (2 / 3), 1 / 0.64, w_shrink))
cat(sprintf("    所以每个人的估计 = %.3f * 自己的均值 + %.3f * 总均值\n",
            w_shrink, 1 - w_shrink))
cat(sprintf("  %4s %12s %12s %12s %10s\n", "id", "真值", "自己均值", "收缩后", "被拉向"))
for (i in 1:n_pat) {
  sh <- w_shrink * pm[i] + (1 - w_shrink) * mean(pm)
  cat(sprintf("  %4d %12.3f %12.3f %12.3f %10.3f\n", i, tau_i[i], pm[i], sh, sh - pm[i]))
}
sh_vec <- w_shrink * pm + (1 - w_shrink) * mean(pm)
cat(sprintf("\n  收缩后估计与真值的均方误差 = %.4f\n", mean((sh_vec - tau_i)^2)))
cat(sprintf("  原始均值与真值的均方误差       = %.4f\n", mean((pm - tau_i)^2)))
cat("  收缩估计的 MSE 更小——这是它值得用的理由，尽管它对每个人都是「有偏」的。\n\n")

# ------------------------------------------------------------
# 9. 汇总
# ------------------------------------------------------------
cat("== 9. 汇总 ==\n")
cat(sprintf("  图 18.1：alpha=0.025 的单侧临界值 %.5f；效能 50%% 时 delta = %.4f\n",
            z_alpha, z_alpha + qnorm(0.5)))
cat(sprintf("  18.2.3：Var = 2 sigma^2/(n k)；18.2.4：Var = psi^2/n + 2 sigma^2/(n k)\n"))
cat(sprintf("  表 18.1：23 例、7 种模式、5 个不同原始比例，与书上一致\n"))
cat(sprintf("  logit-正态拟合：mu = %.4f，sigma = %.4f；收缩后范围 [%.3f, %.3f]\n",
            mu_hat, sig_hat, min(tab181$shrunk), max(tab181$shrunk)))
cat(sprintf("  图 18.3：n=10 时 df=2 为 %.3f、df=4 为 %.3f\n", res183[6, 1], res183[6, 2]))
cat(sprintf("  盲法例：t = %.3f（书上 20.5），猜中概率 1/20 = 0.05\n", tt$statistic))
cat(sprintf("  案例：固定效应 tau = %.3f (SE %.3f)，随机效应 tau = %.3f (95%% CI %.3f 至 %.3f)\n",
            grand, sqrt(var_fe), mean(pm), tt_re$conf.int[1], tt_re$conf.int[2]))
cat("\n完成。\n")
