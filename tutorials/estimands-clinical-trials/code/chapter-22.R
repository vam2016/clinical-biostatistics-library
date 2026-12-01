# 第 22 章　在各类试验设计中运用估计目标框架
# 复算：
#   1. 95-95 非劣效界值与「实际保留比例」
#   2. REMoxTB 设计的精度核算（按本章给出的设计参数）
#   3. 治疗转换：假设策略真值、治疗策略、转换即删失（随机删失 vs 信息性删失）
#   4. 多区域试验：区域「点估计有利」的概率与全部区域一致的概率
#   5. 区域估计与总体估计的符号一致率（真实无区域差异时）
# 使用 base R + survival 包。运行环境：R 4.6.0 (2026-04-24)。

# ---------------------------------------------------------------
# 1. 95-95 界值
#    M1 = 历史研究中阳性对照相对安慰剂效应的 95% CI 下限
#    M2 = (1 - f) * M1，f 为要保留的效应比例
#    新试验对照效应为 d_C 时，实际保留比例 f_actual = 1 - M2 / d_C
# ---------------------------------------------------------------
cat("== 1. 95-95 界值 ==\n")
margin95 <- function(dh, sh, f) {
  M1 <- dh - 1.96 * sh
  c(M1 = M1, M2 = (1 - f) * M1)
}
for (dh in c(0.15, 0.20, 0.30)) {
  for (sh in c(0.03, 0.05)) {
    m <- margin95(dh, sh, 0.5)
    cat(sprintf("d_h=%.2f s_h=%.2f f=0.50 -> M1=%.4f M2=%.4f\n",
                dh, sh, m["M1"], m["M2"]))
  }
}

cat("\n固定 d_h=0.20, s_h=0.04, f=0.50：\n")
m <- margin95(0.20, 0.04, 0.5)
cat(sprintf("M1=%.4f M2=%.4f\n", m["M1"], m["M2"]))
for (dC in c(0.25, 0.20, 0.15, 0.10, 0.08, 0.06, 0.04)) {
  fa <- 1 - m["M2"] / dC
  tag <- if (fa <= 0) " [界值超过对照效应本身]" else if (fa < 0.5) " [保留不足]" else ""
  cat(sprintf("  d_C=%.2f -> f_actual=%+.1f%%%s\n", dC, 100 * fa, tag))
}

# ---------------------------------------------------------------
# 2. REMoxTB 设计的精度核算
#    三臂均衡，共 1931 例；主要分析用双侧 97.5% Wald CI
#    （Bonferroni：两个比较，每个 0.025 双侧）
# ---------------------------------------------------------------
cat("\n== 2. REMoxTB 设计的精度核算 ==\n")
n_per <- 1931 / 3
z_two975 <- qnorm(0.9875)   # 字面读法：双侧 97.5%
z_one975 <- qnorm(0.975)    # 单侧 97.5% = 双侧 95%
z80 <- qnorm(0.80)
cat(sprintf("每臂 n = %.1f；z(双侧 97.5%%) = %.4f，z(单侧 97.5%%) = %.4f\n",
            n_per, z_two975, z_one975))
for (p in c(0.10, 0.15, 0.20)) {
  se <- sqrt(2 * p * (1 - p) / n_per)
  cat(sprintf("事件率 p=%.2f：SE=%.4f | 双侧 97.5%% 上界=%.4f，80%% 功效可排除=%.4f | 单侧 97.5%% 上界=%.4f，可排除=%.4f\n",
              p, se, z_two975 * se, (z_two975 + z80) * se,
              z_one975 * se, (z_one975 + z80) * se))
}
cat("（事件率未在原书给出，此处为核算假设；结论只说明设计精度，不是试验结果。）\n")
cat("（原书写「双侧 97.5% 置信区间」，字面对应 alpha=0.025；而两个比较的 Bonferroni\n")
cat("  校正（0.05/2）应为单侧 0.025，即双侧 95%。两种读法相差约 14% 的界值宽度。）\n")

# ---------------------------------------------------------------
# 3. 治疗转换
#    模型：u 以概率 pi 取 k、否则取 1（两点脆弱）
#      对照：死亡风险 lam0*u；转换率 nu*u（或常数 nu）；转换后死亡风险 lam1*u
#      试验：死亡风险 lam1*u
#    假设策略（不转换）的真值 = lam1/lam0（两臂 u 分布相同）
#    「转换即删失」= 在 min(死亡, 转换) 处停止随访
# ---------------------------------------------------------------
cat("\n== 3. 治疗转换 ==\n")
suppressPackageStartupMessages(library(survival))

lam0 <- 0.06; lam1 <- 0.042
cat(sprintf("参数：lam0=%.3f lam1=%.3f（假设策略真值 HR=%.3f）\n",
            lam0, lam1, lam1 / lam0))

simSwitch <- function(N, lam0, lam1, nu, k, pi, switchDependsOnU, seed) {
  set.seed(seed)
  u <- ifelse(runif(N) < pi, k, 1)
  arm <- rbinom(N, 1, 0.5)
  nuI <- if (switchDependsOnU) nu * u else rep(nu, N)
  T0 <- rexp(N, lam0 * u)                 # 对照：未转换时的死亡时间
  C  <- rexp(N, nuI)                      # 转换时间
  # 治疗策略：转换后按 lam1*u 继续随访
  Ttp <- ifelse(arm == 1, rexp(N, lam1 * u),
                ifelse(T0 <= C, T0, C + rexp(N, lam1 * u)))
  # 转换即删失：在 min(死亡, 转换) 处停止
  Tcen <- ifelse(arm == 1, rexp(N, lam1 * u), pmin(T0, C))
  evC <- ifelse(arm == 1, 1L, as.integer(T0 <= C))
  data.frame(u = u, arm = arm, Ttp = Ttp, Tcen = Tcen, evC = evC,
             switched = (arm == 0 & C < T0))
}

coxHR <- function(time, event, arm, strata = NULL) {
  m <- if (is.null(strata)) coxph(Surv(time, event) ~ arm)
       else coxph(Surv(time, event) ~ arm + strata(strata))
  exp(unname(coef(m)["arm"]))
}

cat("\n-- 3a. 无脆弱性（k=1）、转换与死亡独立：删失是随机删失 --\n")
d <- simSwitch(600000, lam0, lam1, 0.05, 1, 0, FALSE, 20261022)
cat(sprintf("  条件 HR（= 边际 HR，无脆弱性）= %.4f\n", lam1 / lam0))
cat(sprintf("  治疗策略 Cox HR           = %.4f\n", coxHR(d$Ttp, rep(1, nrow(d)), d$arm)))
cat(sprintf("  转换即删失 Cox HR         = %.4f\n", coxHR(d$Tcen, d$evC, d$arm)))
cat(sprintf("  对照组转换比例            = %.3f\n", mean(d$switched)))
cat("  解读：随机删失下，删失不引入偏倚；治疗策略与假设策略的差是估计目标之差。\n")

cat("\n-- 3b. 有脆弱性（k=3）、转换率与死亡风险共享 u：信息性删失 --\n")
d <- simSwitch(600000, lam0, lam1, 0.05, 3, 0.3, TRUE, 20261022)
# 无转换时的边际 HR：同一批 u 上直接比较两个方案
set.seed(20261024)
u0 <- ifelse(runif(600000) < 0.3, 3, 1)
arm0 <- rbinom(600000, 1, 0.5)
T0n <- ifelse(arm0 == 1, rexp(600000, lam1 * u0), rexp(600000, lam0 * u0))
cat(sprintf("  条件 HR（给定 u）          = %.4f\n", lam1 / lam0))
cat(sprintf("  边际 HR（无转换数据的 Cox 极限）= %.4f\n",
            coxHR(T0n, rep(1, length(T0n)), arm0)))
cat(sprintf("  治疗策略 Cox HR           = %.4f\n", coxHR(d$Ttp, rep(1, nrow(d)), d$arm)))
cat(sprintf("  转换即删失 Cox HR（不分层）= %.4f\n", coxHR(d$Tcen, d$evC, d$arm)))
cat(sprintf("  转换即删失 Cox HR（按 u 分层）= %.4f\n",
            coxHR(d$Tcen, d$evC, d$arm, d$u)))
cat(sprintf("  对照组转换比例            = %.3f\n", mean(d$switched)))
cat("  解读：条件 HR 0.70，边际 HR 0.73——这是 HR 的不可合并性（见第 20 讲），\n")
cat("        不是偏倚。转换即删失把高危者移出风险集，HR 被进一步拉向 1；\n")
cat("        按真实脆弱度分层即可恢复条件 HR。实际分析中 u 不可观测，只能用 IPCW/RPSFT 等。\n")

# ---------------------------------------------------------------
# 4. 多区域试验：区域「点估计有利」的概率
#    区域估计 theta_j ~ N(theta, sigma^2/n_j)，theta = log(0.75)
#    「有利」= 点估计落在有利一侧（theta_j < 0）
# ---------------------------------------------------------------
cat("\n== 4. 多区域试验：单个区域「点估计有利」的概率 ==\n")
theta <- log(0.75); sigma <- 2
for (n in c(25, 50, 100, 200, 400, 800)) {
  p <- pnorm(-theta * sqrt(n) / sigma)
  cat(sprintf("n=%3d：%.4f\n", n, p))
}
cat("\n每个区域 n=100 时，m 个区域全部有利的概率：\n")
p100 <- pnorm(-theta * sqrt(100) / sigma)
for (m in c(2, 3, 5, 8)) {
  cat(sprintf("m=%d：%.4f\n", m, p100^m))
}

# ---------------------------------------------------------------
# 5. 一致性评价：区域估计与总体估计的符号一致率
#    真实区域间无差异（theta_j = theta），但区域样本小
# ---------------------------------------------------------------
cat("\n== 5. 「区域估计 vs 总体估计」的符号一致率（真实无区域差异）==\n")
# 区域样本是总样本的一部分：区域均值与总体均值相关，相关系数 rho = sqrt(nR/nO)
set.seed(20261023)
theta <- log(0.75); sigma <- 2
B <- 60000
for (spec in list(c(400, 100), c(800, 25), c(200, 50))) {
  nO <- spec[1]; nR <- spec[2]
  rho <- sqrt(nR / nO)
  seO <- sigma / sqrt(nO); seR <- sigma / sqrt(nR)
  hit <- 0
  for (b in seq_len(B)) {
    z1 <- rnorm(1); z2 <- rnorm(1)
    thO <- theta + seO * z1
    thR <- theta + seR * (rho * z1 + sqrt(1 - rho^2) * z2)
    if (sign(thR) == sign(thO)) hit <- hit + 1
  }
  cat(sprintf("总样本 n=%d、区域 n=%d：符号一致率 %.4f\n", nO, nR, hit / B))
}
cat("（真实区域间毫无差异，仅因抽样误差就会出现不一致；区域越小越常见。\n")
cat("  区域估计与总体估计相关，若误当作独立抽样，一致率会被低估。）\n")

# ---------------------------------------------------------------
# 6. 非劣效性判定：对照反应变化时同一个界值的实际表现
#    场景：历史对照-安慰剂差 0.20（95-95、保留 50% 后 M2 = 0.0608 或取 M = 0.1216）
#    新试验的真实差 delta = p_T - p_C；非劣效判定：双侧 97.5% CI 上界 < M
# ---------------------------------------------------------------
cat("\n== 6. 非劣效判定率随真实差与对照反应的变化 ==\n")
set.seed(20261025)
nNI <- 700
z975 <- qnorm(0.9875)
niRate <- function(pT, pC, M, B = 40000) {
  hit <- 0
  for (b in seq_len(B)) {
    z <- rbinom(nNI, 1, 0.5)
    y <- rbinom(nNI, 1, ifelse(z == 1, pT, pC))
    d <- mean(y[z == 1]) - mean(y[z == 0])
    se <- sqrt(var(y[z == 1]) / sum(z == 1) + var(y[z == 0]) / sum(z == 0))
    hit <- hit + (d + z975 * se < M)
  }
  hit / B
}
M <- 0.1216
cat("真实差 delta = p_T - p_C（p_C = 0.30，M = 0.1216）：\n")
for (d in c(0, 0.03, 0.06, 0.09, 0.12)) {
  cat(sprintf("  delta=%.2f -> 判定非劣效的比例 %.4f\n", d, niRate(0.30 + d, 0.30, M)))
}
cat("\n真实无差异（delta = 0），对照事件率变化：\n")
for (pC in c(0.40, 0.30, 0.20, 0.10)) {
  cat(sprintf("  p_C=%.2f -> 判定非劣效的比例 %.4f\n", pC, niRate(pC, pC, M)))
}
cat("（同一界值下，判定率随对照反应降低而升高：界值是绝对差，而抽样误差随 p 接近 0.5 增大。）\n")

# ---------------------------------------------------------------
# 7. 适应性设计：期中选臂后的「赢家诅咒」
#    k 个臂，期中每臂 n1 例，选出均值最大的臂，继续 n2 例
#    对比：只用被选臂的最终均值（有偏） vs 用全部臂的均值（无偏）
# ---------------------------------------------------------------
cat("\n== 7. 期中选臂的选择偏倚 ==\n")
selBias <- function(k, n1, n2, delta = 0.3, sd = 1, B = 40000, seed = 20261026) {
  set.seed(seed)
  bs <- ba <- numeric(B)
  for (b in seq_len(B)) {
    x1 <- matrix(rnorm(k * n1, delta, sd), k, n1)
    j <- which.max(rowMeans(x1))
    x2 <- rnorm(n2, delta, sd)
    bs[b] <- mean(c(x1[j, ], x2)) - delta
    ba[b] <- mean(c(rowMeans(x1), mean(x2))) - delta
  }
  c(bias_selected = mean(bs), sd_selected = sd(bs),
    bias_pooled = mean(ba), sd_pooled = sd(ba))
}
for (k in c(2, 3, 4, 6)) {
  r <- selBias(k, 30, 100)
  cat(sprintf("k=%d：选中的臂 偏倚 %+.4f（SD %.4f）| 全部臂合并 偏倚 %+.4f（SD %.4f）\n",
              k, r[1], r[2], r[3], r[4]))
}
cat("（真值 delta = 0.30。选择偏倚随臂数增加；合并全部臂无偏但方差更大。）\n")

# ---------------------------------------------------------------
# 8. 样本量调整：估计目标不变，但朴素 z 检验的 I 类错误会升高
#    两阶段：第一阶段每臂 n1；按 d1 重估总样本量；最终用固定临界值 z_{0.975}
# ---------------------------------------------------------------
cat("\n== 8. 样本量重估后的 I 类错误（H0 为真，名义 5%）==\n")
ssr <- function(n1, nmax, B = 40000, seed = 20261027) {
  set.seed(seed)
  zc <- qnorm(0.975); zb <- qnorm(0.80)
  rej <- 0; nfinal <- numeric(B)
  for (b in seq_len(B)) {
    x1 <- rnorm(n1); y1 <- rnorm(n1)          # 两臂，真值均为 0
    d1 <- mean(x1) - mean(y1)
    if (!is.finite(d1) || abs(d1) < 1e-6) d1 <- 1e-6 * sign(d1 + 1e-12)
    need <- 2 * (zc + zb)^2 * 2 / d1^2        # 总样本量（两臂合计）
    n2 <- max(0, min(nmax, ceiling(need)) - 2 * n1)
    x2 <- rnorm(n2); y2 <- rnorm(n2)
    dF <- mean(c(x1, x2)) - mean(c(y1, y2))
    seF <- sqrt(var(c(x1, x2)) / (n1 + n2) + var(c(y1, y2)) / (n1 + n2))
    rej <- rej + (abs(dF / seF) > zc)
    nfinal[b] <- 2 * n1 + n2
  }
  c(rej = rej / B, mean_n = mean(nfinal))
}
for (cfg in list(c(50, 400), c(50, 1000), c(100, 800), c(100, 2000))) {
  r <- ssr(cfg[1], cfg[2])
  cat(sprintf("n1=%3d/臂，总样本上限 %4d：实际拒绝率 %.4f，平均总样本 %.0f\n",
              cfg[1], cfg[2], r[1], r[2]))
}
cat("（估计目标不因样本量调整而改变；但若最终仍用固定样本量的临界值，\n")
cat("  I 类错误会高于名义水平。需用组合检验、alpha 消耗或条件功效方法。）\n")

# ---------------------------------------------------------------
# 9. 去中心化：两臂缺失机制不同时，完成者分析的偏倚
#    结局 Y ~ N(0,1)（真值 0）；观测概率 logit(p) = a0 + beta*Y
#    试验组 a0 - gamma，即观测率更低；完成者均值之差 = 偏倚
# ---------------------------------------------------------------
cat("\n== 9. 去中心化导致两臂缺失机制不同时的偏倚 ==\n")
a0C <- qlogis(0.80)
obsMean <- function(a0, beta) {
  num <- integrate(function(y) y * plogis(a0 + beta * y) * dnorm(y),
                   -8, 8, rel.tol = 1e-10)$value
  den <- integrate(function(y) plogis(a0 + beta * y) * dnorm(y),
                   -8, 8, rel.tol = 1e-10)$value
  num / den
}
cat(sprintf("对照组观测率 80%%，gamma = 两臂 logit 观测率之差\n"))
cat(sprintf("%8s %10s %10s %10s\n", "gamma", "beta=0.5", "beta=1.0", "beta=2.0"))
for (g in c(0, 0.5, 1.0, 1.5)) {
  v <- sapply(c(0.5, 1.0, 2.0), function(bt) obsMean(a0C - g, bt) - obsMean(a0C, bt))
  cat(sprintf("%8.1f %+10.4f %+10.4f %+10.4f\n", g, v[1], v[2], v[3]))
}
cat("（beta = 0 时两臂缺失完全随机，偏倚为 0；beta > 0 且 gamma > 0 时，\n")
cat("  观测率更低的臂被更强地按结局筛选，完成者均值之差即为偏倚。）\n")
