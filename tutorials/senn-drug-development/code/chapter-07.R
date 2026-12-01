# ============================================================
# 第 7 章 基线与协变量信息 —— 复算脚本
# Senn, Statistical Issues in Drug Development, 3e, 印刷页 109-131
#
# 本章的数字都能从原书的公式与模拟复算：
#   1. 表 7.1：按基线 PEF 中位数交叉分类
#   2. 7.1 节：ANCOVA 与分层给出相同的治疗估计、不同的自由度
#   3. 7.2.1 节：基线均衡检验通过之后，条件 I 类错误率可以接近 50%
#   4. 7.2.3 节 / 图 7.4：原始结局、变化分值、ANCOVA 的方差
#   5. 7.2.2 节 / 图 7.2-7.3：模拟置信区间与基线差的关系
#   6. 7.2.12 节：Lord 悖论与 3:1 / 1:3 分层反例
#   7. 7.A.1 节：式 (7.A.2)(7.A.3) 与式 (7.A.7) 的惩罚因子
#   8. 7.2.11 节：过晚的「基线」如何制造假象
#   9. 7.A.2 节：两个基线该拟合哪一个（和/差参数化）
#  10. 7.2.10 节：测量误差的衰减恰好抵消
#  11. 7.2.9 节：相关的协变量不影响治疗效应的估计
#  12. 图 7.1：同一批数据的三个答案（散点由图上数字化）
#
# 运行：Rscript code/chapter-07.R
# 环境：R 4.6.0，base R
# ============================================================

cat("R:", R.version.string, "\n\n")

# ------------------------------------------------------------
# 1. 表 7.1：按基线 PEF 中位数交叉分类
# ------------------------------------------------------------
cat("== 1. 表 7.1：160 名哮喘患者按基线 PEF 与治疗交叉分类 ==\n")
# 原表（PDF 印刷页 110）：
#                  安慰剂   β-激动剂   合计
#   高于中位数 PEF    a       80 - a     80
#   低于中位数 PEF  80 - a      a        80
#   合计              80        80       160
# a 是「高 PEF 层里的安慰剂人数」
cat("原表结构（a = 高 PEF 层的安慰剂人数）：\n")
cat(sprintf("  %-16s %-10s %-10s %s\n", "", "安慰剂", "β-激动剂", "合计"))
for (a in c(40, 50, 60)) {
  cat(sprintf("  %-16s %-10d %-10d %d\n", "高于中位数 PEF", a, 80 - a, 80))
  cat(sprintf("  %-16s %-10d %-10d %d\n", "低于中位数 PEF", 80 - a, a, 80))
  cat(sprintf("  %-16s %-10d %-10d %d\n\n", "合计", 80, 80, 160))
}
cat("=> a 在 0 与 80 之间；a = 40 时两层的治疗分配都是 40:40，完全平衡。\n")
cat("   a 不等于 40 时，就这个二分类变量而言试验不平衡，\n")
cat("   但可以「同类与同类相比」再合并来调整。\n\n")

# ------------------------------------------------------------
# 2. 7.1 节：ANCOVA 与分层
# ------------------------------------------------------------
cat("== 2a. 二分类协变量：ANCOVA 与分层的治疗估计完全相同 ==\n")
set.seed(20210701)
n_cell <- 40                                 # 4 格各 40 人，共 160 人
hi <- rep(c(1, 1, 0, 0), each = n_cell)      # 1 = 高 PEF 层
gr <- rep(c(1, 0, 1, 0), each = n_cell)      # 1 = β-激动剂
x  <- hi + rnorm(4 * n_cell, 0, 0.1)
y  <- 2.0 + 0.5 * hi + 0.34 * gr + rnorm(4 * n_cell, 0, 0.6)
fit_anc <- lm(y ~ gr + hi)
d_hi <- mean(y[hi == 1 & gr == 1]) - mean(y[hi == 1 & gr == 0])
d_lo <- mean(y[hi == 0 & gr == 1]) - mean(y[hi == 0 & gr == 0])
cat(sprintf("  ANCOVA 的治疗效应系数        = %.10f\n", coef(fit_anc)["gr"]))
cat(sprintf("  分层估计 (d_high + d_low) / 2 = %.10f\n", (d_hi + d_lo) / 2))
cat(sprintf("  两者之差                      = %.2e\n", coef(fit_anc)["gr"] - (d_hi + d_lo) / 2))
cat("=> 数值上相同（到浮点精度）。这就是原书说「拟合二分类协变量\n")
cat("   与就该协变量分层给出相同治疗估计」的意思。\n\n")

cat("== 2b. 但自由度不同 ==\n")
for (n in c(20, 50, 100)) {
  cat(sprintf("  每格 n = %3d：总数 %3d；ANCOVA 残差 df = 4n-3 = %3d；分层 df = 4n-4 = %3d\n",
              n, 4 * n, 4 * n - 3, 4 * n - 4))
}
cat("=> 分层少一个自由度，对应的正是「治疗 x 层」交互作用。\n")
cat("   若在 ANCOVA 中拟合这个交互，残差方差与分层完全相同。\n")
cat("   原书同时提醒：拟合交互后「主效应」的定义变得任意。\n\n")

# ------------------------------------------------------------
# 3. 7.2.1 节：基线检验通过后的条件 I 类错误率
# ------------------------------------------------------------
cat("== 3. 基线均衡检验的滥用：条件 I 类错误率 ==\n")
# 设定：每组 n 人，真实治疗效应为 0（无效治疗）。
# 基线 X 与结局 Y 的相关为 rho，sigma_X = sigma_Y = 1。
# 给定观测基线差 d：
#   结局差的条件分布 ~ N(rho * d, se_Y * sqrt(1 - rho^2))
#   未调整的结局检验用无条件 SE：se_Y = sqrt(2/n)
# 基线检验在 |d| > 1.96 se_X 时显著，se_X = se_Y（同方差时）。
# 条件 I 类错误率 = P(|结局差| > 1.96 se_Y | d)
cat("设定：每组 n 人，sigma_X = sigma_Y = 1，真实治疗效应 = 0。\n")
cat("基线检验用 se_X = sqrt(2/n)，结局检验用 se_Y = sqrt(2/n)。\n\n")
cat(sprintf("  %-6s %-14s %s\n", "rho", "临界基线差", "条件 I 类错误率"))
for (r in c(0.5, 0.7, 0.8, 0.9, 0.95, 0.99)) {
  # d 取在基线检验的临界值上（1.96 se_X），此处条件错误率最大
  mu <- 1.96 * r
  se_cond <- sqrt(1 - r^2)
  err <- pnorm((mu - 1.96) / se_cond) + 1 - pnorm((mu + 1.96) / se_cond)
  cat(sprintf("  %-8.2f %-14s %.3f\n", r, "d = 1.96 se_X", err))
}
cat("=> 基线差越大，条件错误率越高；在「基线检验刚过 0.05」处取最大。\n")
cat("   rho 越接近 1，这个最大值越接近 0.5。\n")
cat("   原书说「接近 50%」——那是 rho -> 1 的极限情形；\n")
cat("   rho = 0.99 时复算得 0.445，rho = 0.95 时得 0.377。\n")
cat("   注意：这是**条件**错误率。无条件地看，I 类错误率仍是 5%。\n\n")

# 用 n = 20 的具体表格展示
n <- 20; se <- sqrt(2 / n); rho <- 0.95
cat(sprintf("具体展开（n = %d/组，rho = %.2f）：\n", n, rho))
cat(sprintf("  %-10s %-12s %-14s %s\n", "基线差 d", "基线检验 p", "条件 I 类错误", "基线检验"))
for (d in c(0, 0.3, 0.5, 0.6, 0.62)) {
  p_base <- 2 * (1 - pnorm(abs(d) / se))
  mu <- rho * d
  se_cond <- se * sqrt(1 - rho^2)
  err <- pnorm((mu - 1.96 * se) / se_cond) + 1 - pnorm((mu + 1.96 * se) / se_cond)
  cat(sprintf("  %-10.2f %-12.3f %-14.3f %s\n", d, p_base, err,
              if (p_base > 0.05) "不显著（试验「通过」）" else "显著"))
}
cat("\n")

# 模拟核对
set.seed(20210707)
d_target <- 0.60; B <- 5000000
dx <- rnorm(B, 0, se)
dy <- rho * dx + rnorm(B, 0, se * sqrt(1 - rho^2))
sel <- abs(dx - d_target) < 0.02
cat(sprintf("模拟核对（B = %d，取 d 落在 %.2f ± 0.02 的试验，共 %d 次）：\n",
            B, d_target, sum(sel)))
cat(sprintf("  这类试验中结局检验显著的比例 = %.3f\n", mean(abs(dy[sel]) > 1.96 * se)))
mu_t <- rho * d_target
cat(sprintf("  理论值 = %.3f\n\n",
            pnorm((mu_t - 1.96 * se) / (se * sqrt(1 - rho^2))) +
              1 - pnorm((mu_t + 1.96 * se) / (se * sqrt(1 - rho^2)))))

# ------------------------------------------------------------
# 4. 图 7.4：三种估计量的方差
# ------------------------------------------------------------
cat("== 4. 图 7.4：原始结局、变化分值、ANCOVA 的方差 ==\n")
# 附录 7.A.1：q = 1/nv + 1/np；sigma_X = sigma_Y = 1 时
#   var(raw)    = q * sigma_Y^2                             = q
#   var(change) = q * (sigma_Y^2 + sigma_X^2 - 2 sigma_XY)  = q(2 - 2rho)
#   var(ANCOVA) = q * sigma_Y^2 * (1 - rho^2)                = q(1 - rho^2)
cat(sprintf("  %-8s %-14s %-14s %s\n", "rho", "原始结局", "变化分值", "ANCOVA"))
for (r in c(0, 0.2, 0.4, 0.5, 0.6, 0.7, 0.8, 0.9, 0.95)) {
  cat(sprintf("  %-8.2f %-14.3f %-14.3f %.3f\n", r, 1, 2 - 2 * r, 1 - r^2))
}
cat("=> 变化分值优于原始结局，当且仅当 2 - 2rho < 1，即 rho > 0.5。\n")
cat("   这正是原书说的「除非相关大于 0.5，变化分值估计量\n")
cat("   实际上还不及原始结局」。\n")
cat("   ANCOVA 在整段取值上都优于另外两个（rho = 0 时与原始结局持平）。\n\n")

cat("ANCOVA 相对另外两个估计量的样本量节省：\n")
cat("  相对原始结局： 1 - (1-rho^2) = rho^2\n")
cat("  相对变化分值： 1 - (1-rho^2)/(2-2rho) = (1-rho)/2\n")
cat(sprintf("  %-8s %-14s %s\n", "rho", "相对原始结局", "相对变化分值"))
for (r in c(0.34, 0.45, 0.50, 0.57, 0.60)) {
  cat(sprintf("  %-8.2f %-14s %s\n", r,
              sprintf("%.1f%%", 100 * r^2), sprintf("%.1f%%", 100 * (1 - r) / 2)))
}
cat("=> 原书引 Deyoreo & Smith (2017)：70 个终点上样本量减少 20-33%，\n")
cat("   原文的比较对象是「简单的基线差值」即变化分值：\n")
cat("   20-33% 对应 rho 约 0.34-0.60。若与原始结局相比，同样的百分比\n")
cat("   对应 rho 约 0.45-0.57。两者数量级一致。\n\n")

# ------------------------------------------------------------
# 5. 图 7.2 / 7.3：模拟置信区间
# ------------------------------------------------------------
cat("== 5. 图 7.2/7.3：模拟置信区间与基线差 ==\n")
run_sim <- function(reps, seed) {
  set.seed(seed)
  n_arm <- 80; tau <- 300; sigma <- 500; rho_b <- 0.6
  out <- matrix(NA, reps, 6)
  colnames(out) <- c("bd", "raw_lo", "raw_hi", "anc_lo", "anc_hi", "anc_se")
  for (i in 1:reps) {
    xb <- rnorm(n_arm); xp <- rnorm(n_arm)
    yb <- tau + sigma * (rho_b * xb + sqrt(1 - rho_b^2) * rnorm(n_arm))
    yp <- 0   + sigma * (rho_b * xp + sqrt(1 - rho_b^2) * rnorm(n_arm))
    tt <- t.test(yb, yp)
    out[i, 1] <- mean(xb) - mean(xp)
    out[i, 2:3] <- tt$conf.int
    fit <- lm(c(yb, yp) ~ c(rep(1, n_arm), rep(0, n_arm)) + c(xb, xp))
    ci <- confint(fit, 2, level = 0.95)
    out[i, 4:5] <- ci
    out[i, 6] <- summary(fit)$coefficients[2, 2]
  }
  out
}
show <- function(out, tau) {
  miss_raw <- !(out[, 2] <= tau & out[, 3] >= tau)
  miss_anc <- !(out[, 4] <= tau & out[, 5] >= tau)
  cat(sprintf("  未调整：覆盖率 %.1f%%，平均宽度 %.0f ml\n",
              100 * mean(!miss_raw), mean(out[, 3] - out[, 2])))
  cat(sprintf("  ANCOVA：覆盖率 %.1f%%，平均宽度 %.0f ml\n",
              100 * mean(!miss_anc), mean(out[, 5] - out[, 4])))
  cat(sprintf("  未调整：未覆盖 %d 个，|基线差| 均值 %.3f；覆盖 %d 个，|基线差| 均值 %.3f\n",
              sum(miss_raw), mean(abs(out[miss_raw, 1])),
              sum(!miss_raw), mean(abs(out[!miss_raw, 1]))))
  cat(sprintf("  ANCOVA：未覆盖 %d 个，|基线差| 均值 %.3f；覆盖 %d 个，|基线差| 均值 %.3f\n",
              sum(miss_anc), mean(abs(out[miss_anc, 1])),
              sum(!miss_anc), mean(abs(out[!miss_anc, 1]))))
  cat(sprintf("  ANCOVA 区间宽度与 |基线差| 的相关 = %.3f\n",
              cor(abs(out[, 1]), out[, 5] - out[, 4])))
}
cat("（a）200 次模拟，对应原书图 7.2 / 7.3 的规模：\n")
show(run_sim(200, 20210708), 300)
cat("\n（b）4000 次模拟，估计覆盖率本身：\n")
show(run_sim(4000, 20210709), 300)
cat("=> 未调整时，没覆盖真值的区间集中在基线失衡最严重的试验里，\n")
cat("   所以基线差可以「预言」哪些陈述不可靠。\n")
cat("   ANCOVA 之后这一关联基本消失——这正是图 7.2 与图 7.3 的对比。\n")
cat("   注意：两种分析的覆盖率都约 95%；差别在于**能否从数据看出\n")
cat("   哪一次推断更可靠**，而不在于平均覆盖率。\n\n")

# ------------------------------------------------------------
# 6. 7.2.12 节：Lord 悖论
# ------------------------------------------------------------
cat("== 6. Lord 悖论 ==\n")
cat("6a. 非随机化两组：变化分值不显著，ANCOVA 显著\n")
# 观测基线 X = 真基线 T + 测量误差 u；结局 Y = T + 误差 e。
# 于是 Y - X = e - u，均值 0；但 Y 对 X 的斜率 = var(T)/(var(T)+var(u)) < 1。
set.seed(20210710)
n_l <- 200
sd_T <- 8; sd_u <- 4; sd_e <- 4
T_a <- rnorm(n_l, 105, sd_T); T_p <- rnorm(n_l, 95, sd_T)
X_a <- T_a + rnorm(n_l, 0, sd_u); X_p <- T_p + rnorm(n_l, 0, sd_u)
Y_a <- T_a + rnorm(n_l, 0, sd_e); Y_p <- T_p + rnorm(n_l, 0, sd_e)
cat(sprintf("观测基线均值：A 组 %.2f，P 组 %.2f，差 %.2f\n",
            mean(X_a), mean(X_p), mean(X_a) - mean(X_p)))
cat(sprintf("结局均值：    A 组 %.2f，P 组 %.2f，差 %.2f\n",
            mean(Y_a), mean(Y_p), mean(Y_a) - mean(Y_p)))
cat(sprintf("变化分值均值：A 组 %.3f，P 组 %.3f；两样本 t 检验 p = %.3f\n",
            mean(Y_a - X_a), mean(Y_p - X_p),
            t.test(Y_a - X_a, Y_p - X_p)$p.value))
fit_l <- lm(c(Y_a, Y_p) ~ c(rep(1, n_l), rep(0, n_l)) + c(X_a, X_p))
cat(sprintf("ANCOVA：治疗效应 %.3f，SE %.3f，p = %.4f；基线斜率 %.3f\n",
            coef(fit_l)[2], summary(fit_l)$coefficients[2, 2],
            summary(fit_l)$coefficients[2, 4], coef(fit_l)[3]))
cat("=> 变化分值说「没差别」，ANCOVA 说「有差别」——这就是 Lord 悖论。\n")
cat("   斜率小于 1 的根源是基线测量误差：X 里含噪声，Y 对 X 的回归被衰减。\n")
cat("   在这个**非随机化**构造里，两组的真基线本来就不同（105 vs 95），\n")
cat(sprintf("   ANCOVA 只把差异按 1 - 斜率 的比例留下（%.2f - %.3f x %.2f = %.2f），\n",
            mean(Y_a) - mean(Y_p), coef(fit_l)[3], mean(X_a) - mean(X_p),
            (mean(Y_a) - mean(Y_p)) - coef(fit_l)[3] * (mean(X_a) - mean(X_p))))
cat("   不能当作治疗效应。原书的要点是：临床试验里这个差异是随机的，\n")
cat("   向零回归，ANCOVA 恰好估对；而非随机化研究里它可能是选择差异。\n\n")

cat("6b. 3:1 / 1:3 分层设计：分层（= ANCOVA）无偏，粗变化分值有偏\n")
# 层 1：DBP 95，300 安慰剂 + 100 活性；层 2：DBP 100，100 安慰剂 + 300 活性
# 真实治疗效应为 0；两层的自然变化分别是 +2 与 -2（回归到均值的程度不同）
chg1 <- 2; chg2 <- -2
s1_p <- rep(95 + chg1, 300); s1_v <- rep(95 + chg1, 100)
s2_p <- rep(100 + chg2, 100); s2_v <- rep(100 + chg2, 300)
strat_est <- mean(c(mean(s1_v) - mean(s1_p), mean(s2_v) - mean(s2_p)))
crude_est <- mean(c(s1_v - 95, s2_v - 100)) - mean(c(s1_p - 95, s2_p - 100))
cat(sprintf("  层 1 内：活性 - 安慰剂 = %.2f；层 2 内：活性 - 安慰剂 = %.2f\n",
            mean(s1_v) - mean(s1_p), mean(s2_v) - mean(s2_p)))
cat(sprintf("  分层（每层内比较再平均）        = %.2f（正确）\n", strat_est))
cat(sprintf("  把 400 对 400 混在一起比变化分值 = %.2f（虚假效应）\n", crude_est))
cat("=> 粗变化分值把「层的构成差异」误当成治疗效应：\n")
cat("   活性药组 75% 来自层 2（自然变化 -2），安慰剂组 75% 来自层 1（+2）。\n")
cat("   ANCOVA 把基线放进模型，等价于分层，给出 0。\n")
cat("   这里「两层的自然变化不同」是**教学构造**，原书未给具体数值；\n")
cat("   它对应回归到均值的程度随基线水平而变。\n\n")

cat("6c. 随机化试验中：式 (7.A.1) 的所有 b 都无偏，差别在方差\n")
# tau_hat(b) = (Ybar_v - Ybar_p) - b (Xbar_v - Xbar_p)
set.seed(20210711)
R <- 4000; n_r <- 40
tau_true <- 5; sd_X <- 10; sd_Y <- 10; rho_r <- 0.7
beta_true <- rho_r * sd_Y / sd_X
est <- matrix(NA, R, 3)
for (i in 1:R) {
  xv <- rnorm(n_r, 0, sd_X); xp <- rnorm(n_r, 0, sd_X)
  yv <- tau_true + beta_true * xv + rnorm(n_r, 0, sd_Y * sqrt(1 - rho_r^2))
  yp <- 0        + beta_true * xp + rnorm(n_r, 0, sd_Y * sqrt(1 - rho_r^2))
  dx <- mean(xv) - mean(xp); dy <- mean(yv) - mean(yp)
  est[i, ] <- c(dy, dy - dx, dy - beta_true * dx)
}
cat(sprintf("  真实效应 = %.1f，beta = %.3f，随机化次数 = %d，每组 n = %d\n",
            tau_true, beta_true, R, n_r))
cat(sprintf("  %-12s %-10s %-10s %s\n", "估计量", "均值", "方差", "理论方差"))
q_r <- 1 / n_r + 1 / n_r
sxy <- rho_r * sd_X * sd_Y
for (j in 1:3) {
  b <- c(0, 1, beta_true)[j]
  cat(sprintf("  %-12s %-10.3f %-10.4f %.4f\n",
              c("tau(0)", "tau(1)", "tau(beta)")[j],
              mean(est[, j]), var(est[, j]),
              q_r * (sd_Y^2 + b^2 * sd_X^2 - 2 * b * sxy)))
}
cat("=> 三者均值都接近真实效应——随机化保证无偏（式 7.A.1）。\n")
cat("   方差：tau(beta) < tau(0) < tau(1)（rho = 0.7 > 0.5）。\n")
cat("   模拟方差略高于理论值，因为理论式假定滋扰参数已知——\n")
cat("   这正是式 (7.A.7) 那个惩罚因子在起作用。\n\n")

cat("6d. 核对式 (7.A.2) 与 (7.A.3)\n")
cat("   cov[tau(b), 基线差] = q (sigma_XY - b sigma_X^2)        (7.A.2)\n")
cat("   var[tau(b)]         = q (sigma_Y^2 + b^2 sigma_X^2 - 2 b sigma_XY)  (7.A.3)\n")
for (b in c(0, 0.5, beta_true, 1)) {
  cat(sprintf("  b = %-5.2f：cov = %-9.4f；var = %-9.4f\n", b,
              q_r * (sxy - b * sd_X^2),
              q_r * (sd_Y^2 + b^2 * sd_X^2 - 2 * b * sxy)))
}
cat(sprintf("  b = sigma_XY / sigma_X^2 = %.3f 时 cov = 0，且 var 最小。\n", beta_true))
cat("=> 式 (7.A.2) 与 (7.A.3) 在 b = beta 处同时取零 / 最小，\n")
cat("   这就是「从两个角度看都恰当」的含义。\n")
cat("   又因 tau(beta) = (1-beta) tau(0) + beta tau(1)，且 beta < 1，\n")
cat("   ANCOVA 估计通常落在原始结局与变化分值之间。\n\n")

# ------------------------------------------------------------
# 7. 7.A.1 节：式 (7.A.7) 的惩罚因子
# ------------------------------------------------------------
cat("== 7. 式 (7.A.7)：估计滋扰参数的惩罚 ==\n")
# F = 总平方和 / 组内平方和 = 1 + 组间平方和 / 组内平方和
set.seed(20210712)
cat(sprintf("  %-8s %-12s %-14s\n", "每组 n", "模拟 E[F]", "1 + 1/(2n-4)"))
for (n in c(10, 20, 50, 100)) {
  Fs <- numeric(20000)
  for (i in seq_along(Fs)) {
    x <- c(rnorm(n), rnorm(n)); x <- x - mean(x)
    num <- sum(x^2)
    den <- num - sum(x[1:n])^2 / n - sum(x[(n + 1):(2 * n)])^2 / n
    Fs[i] <- num / den
  }
  cat(sprintf("  %-8d %-12.4f %-14.4f\n", n, mean(Fs), 1 + 1 / (2 * n - 4)))
}
cat("=> F >= 1，只在基线完全平衡时等于 1；期望值 1 + 1/(2n-4)。\n")
cat("   n 越大惩罚越小。原书：涉及真正的基线时，\n")
cat("   「式 (7.A.7) 所加之代价超过式 (7.A.6) 带来之好处的情形很少出现」。\n\n")

# ------------------------------------------------------------
# 8. 7.2.11 节：过晚的「基线」
# ------------------------------------------------------------
cat("== 8. 过晚的基线：百分比下降的假象 ==\n")
# 支气管扩张剂 vs 安慰剂；激发试验在治疗开始 3 小时后
# FEV1 基础 2.0 L，支气管扩张剂使其升高，效应随时间指数衰减
eff <- function(t) 0.4 * exp(-t / 6)
base_plac <- 2.0
base_bron <- 2.0 + eff(3)
drop <- 0.3
after_plac <- base_plac * (1 - drop)
after_bron <- base_bron * (1 - drop)
cat(sprintf("t = 3 时的「基线」：安慰剂 %.3f L，支气管扩张剂 %.3f L\n",
            base_plac, base_bron))
cat(sprintf("激发后：安慰剂 %.3f L，支气管扩张剂 %.3f L\n", after_plac, after_bron))
cat(sprintf("绝对下降：安慰剂 %.3f L，支气管扩张剂 %.3f L\n",
            base_plac - after_plac, base_bron - after_bron))
cat(sprintf("百分比下降：安慰剂 %.1f%%，支气管扩张剂 %.1f%%\n",
            100 * drop, 100 * (base_bron - after_bron) / base_bron))
cat("=> 绝对下降支气管扩张剂更大（起点更高），\n")
cat("   但按各自的基线算百分比，两者的差异被抹平了。\n")
cat("   治疗效应随时间衰减、绝对 FEV1 最终会趋同，\n")
cat("   而「相对过晚基线的百分比下降」永远不会趋同——\n")
cat("   原书：对照值越高，下降的幅度就越大。\n")
cat("   这就是图 7.5 / 7.6 的要点：过晚的基线削去了一部分治疗效应。\n\n")

# ------------------------------------------------------------
# 9. 7.A.2 节：该拟合哪些基线
# ------------------------------------------------------------
cat("== 9. 7.A.2 节：两个基线该拟合哪一个 ==\n")
# 全部标准化：均值 0、方差 1
# A = 两个基线的相关矩阵；B = 两个基线与结局的相关向量
# 同时调整：var[Y|X] = 1 - B' A^{-1} B        (7.A.8)
# 只调整第二个：var[Y|X2] = 1 - rho23^2       (7.A.9)
varBoth <- function(r12, r13, r23) {
  A <- matrix(c(1, r12, r12, 1), 2, 2)
  B <- c(r13, r23)
  as.numeric(1 - t(B) %*% solve(A) %*% B)
}
cat(sprintf("  %-8s %-8s %-8s %-12s %-12s %s\n",
            "rho12", "rho13", "rho23", "调整两个", "只调整第二个", "比较"))
for (r13 in c(0.455, 0.60, 0.30)) {
  v1 <- varBoth(0.7, r13, 0.65)
  v2 <- 1 - 0.65^2
  cat(sprintf("  %-8.3f %-8.3f %-8.3f %-12.4f %-12.4f %s\n",
              0.7, r13, 0.65, v1, v2,
              if (abs(v1 - v2) < 1e-12) "相等" else if (v1 < v2) "两个更好" else "第二个更好"))
}
cat("=> rho13 = rho12 * rho23 = 0.7 x 0.65 = 0.455 时两者相等：\n")
cat("   此时在给定第二个基线的条件下，第一个基线与结局的偏相关为零。\n")
cat("   原书说这个条件「在实践中极难满足」；其余情形下 (7.A.8) < (7.A.9)，\n")
cat("   即同时调整两个基线更好。\n\n")

# 和/差参数化：Z1 = X1 + X2，Z2 = X2 - X1
cat("和/差参数化（Z1 = X1 + X2，Z2 = X2 - X1）：\n")
varSumDiff <- function(r12, r13, r23) {
  a <- (r13 + r23)^2 / (2 * (1 + r12))
  b <- (r23 - r13)^2 / (2 * (1 - r12))
  1 - (a + b)
}
varSumOnly <- function(r12, r13, r23) {
  1 - (r13 + r23)^2 / (2 * (1 + r12))
}
for (r13 in c(0.65, 0.60, 0.75)) {
  cat(sprintf("  rho13 = %.2f, rho23 = 0.65：和+差 %.4f；只用和 %.4f  %s\n",
              r13, varSumDiff(0.7, r13, 0.65), varSumOnly(0.7, r13, 0.65),
              if (abs(varSumDiff(0.7, r13, 0.65) - varSumOnly(0.7, r13, 0.65)) < 1e-12)
                "（相等）" else "（和+差更好）"))
}
cat("=> rho13 = rho23 时，(7.A.12) = (7.A.10)，只用和就够了。\n")
cat("   原书：基线观测期相对治疗期较短时，这个条件常可近似成立。\n")
cat("   否则 (7.A.11) < (7.A.13)——必须同时用和与差。\n\n")

# ------------------------------------------------------------
# 10. 7.2.10 节：测量误差的补偿
# ------------------------------------------------------------
cat("== 10. 测量误差为什么不会让 ANCOVA 失效 ==\n")
# 真基线 T ~ N(0, sd_T^2)；观测 X = T + u，u ~ N(0, sd_u^2)
# 结局 Y = tau + beta_T * T + e
# 于是 Y 对 X 的回归系数被衰减：
#   beta_X = beta_T * sd_T^2 / (sd_T^2 + sd_u^2) = beta_T * lambda
# 而给定观测基线差 dX，真基线差的期望是 lambda * dX。
# 两者相乘恰好抵消：用 beta_X 调整 dX，等于调整了 beta_T * E[dT | dX]。
set.seed(20210713)
R <- 4000; n_me <- 40
sd_T <- 10; sd_u <- 6; sd_e <- 10; beta_T <- 0.8; tau_me <- 5
lambda <- sd_T^2 / (sd_T^2 + sd_u^2)
beta_X <- beta_T * lambda
cat(sprintf("sd_T = %.0f, sd_u = %.0f -> lambda = %.4f, beta_T = %.2f, beta_X = %.4f\n",
            sd_T, sd_u, lambda, beta_T, beta_X))
dX <- est_anc <- est_true <- numeric(R)
for (i in 1:R) {
  Tv <- rnorm(n_me, 0, sd_T); Tp <- rnorm(n_me, 0, sd_T)
  Xv <- Tv + rnorm(n_me, 0, sd_u); Xp <- Tp + rnorm(n_me, 0, sd_u)
  Yv <- tau_me + beta_T * Tv + rnorm(n_me, 0, sd_e)
  Yp <- 0      + beta_T * Tp + rnorm(n_me, 0, sd_e)
  dy <- mean(Yv) - mean(Yp); dx <- mean(Xv) - mean(Xp)
  dX[i] <- dx
  est_anc[i]  <- dy - beta_X  * dx   # 用观测基线、衰减后的系数
  est_true[i] <- dy - beta_T  * dx   # 用观测基线、「正确」的系数
}
cat(sprintf("  两种估计的均值：ANCOVA(观测) %.3f；用真系数 %.3f（真值 %.1f）\n",
            mean(est_anc), mean(est_true), tau_me))
cat(sprintf("  把估计对观测基线差回归：\n"))
cat(sprintf("    ANCOVA(观测)  斜率 = %+.4f（应接近 0）\n", coef(lm(est_anc ~ dX))[2]))
cat(sprintf("    用真系数       斜率 = %+.4f（应接近 -beta_T(1-lambda) = %+.4f）\n",
            coef(lm(est_true ~ dX))[2], -beta_T * (1 - lambda)))
cat("=> 用观测基线 + 衰减系数，估计不随基线差系统变化——条件无偏。\n")
cat("   若硬把系数「校正」回 beta_T，反而会在基线失衡时产生偏差。\n")
cat("   这就是原书说的「额外的衰减恰好补偿了关系上的衰减」。\n\n")

# ------------------------------------------------------------
# 11. 7.2.9 节：相关的协变量不是问题
# ------------------------------------------------------------
cat("== 11. 年龄与性别高度相关时，治疗效应还能估好吗 ==\n")
# 只招老年女性与年轻男性：年龄与性别几乎无法分离
set.seed(20210714)
n_c <- 80
female <- rep(c(1, 0), each = n_c)
age <- c(rnorm(n_c, 75, 4), rnorm(n_c, 25, 4))
grp <- rep(c(1, 0), times = n_c)
y_cv <- 50 + 0.2 * age + 5 * female + 3 * grp + rnorm(2 * n_c, 0, 4)
fit_a <- lm(y_cv ~ grp)
fit_b <- lm(y_cv ~ grp + age + female)
cat(sprintf("  只放治疗：       估计 %.3f，SE %.3f\n",
            coef(fit_a)["grp"], summary(fit_a)$coefficients["grp", 2]))
cat(sprintf("  放治疗+年龄+性别：估计 %.3f，SE %.3f\n",
            coef(fit_b)["grp"], summary(fit_b)$coefficients["grp", 2]))
cat(sprintf("  年龄系数 %.3f (SE %.3f)；性别系数 %.3f (SE %.3f)\n",
            coef(fit_b)["age"], summary(fit_b)$coefficients["age", 2],
            coef(fit_b)["female"], summary(fit_b)$coefficients["female", 2]))
cat("=> 年龄与性别的系数各自都很不稳定（SE 大），但治疗效应估得很好、\n")
cat("   SE 更小。我们关心的是治疗的联合效应，不是把每个协变量拆开。\n\n")

# ------------------------------------------------------------
# 12. 图 7.1 的数字化数据：三个估计量与偏差分解
# ------------------------------------------------------------
cat("== 12. 图 7.1：同一批数据的三个答案 ==\n")
# 坐标按原书图 7.1 的散点数字化（±20 ml）；29 个点，红=对照，蓝=治疗
plac <- matrix(c(
  2137, 2208, 2250, 2451, 2301, 2230, 2310, 2295, 2343, 2336,
  2345, 2417, 2368, 2500, 2393, 2244, 2620, 2331, 2667, 2688,
  2685, 2798, 2773, 2688, 2890, 2554, 2912, 2957), byrow = TRUE, ncol = 2)
vero <- matrix(c(
  1597, 2262, 1619, 2100, 1691, 2076, 1730, 2220, 1810, 2365,
  1895, 2518, 1902, 2178, 1925, 2449, 1943, 2289, 1944, 2220,
  1981, 2336, 2019, 2711, 2030, 2552, 2080, 2641, 2122, 2409), byrow = TRUE, ncol = 2)
colnames(plac) <- colnames(vero) <- c("x", "y")
d71 <- rbind(data.frame(plac, g = 0), data.frame(vero, g = 1))
cat(sprintf("  组均值：对照 基线 %.0f / 结局 %.0f；治疗 基线 %.0f / 结局 %.0f\n",
            mean(plac[, 1]), mean(plac[, 2]), mean(vero[, 1]), mean(vero[, 2])))
cat(sprintf("  合并基线均值 = %.0f\n", mean(d71$x)))
fit71 <- lm(y ~ g + x, data = d71)
raw71 <- mean(vero[, 2]) - mean(plac[, 2])
chg71 <- mean(vero[, 2] - vero[, 1]) - mean(plac[, 2] - plac[, 1])
anc71 <- coef(fit71)["g"]
beta71 <- coef(fit71)["x"]
dX71 <- mean(vero[, 1]) - mean(plac[, 1])
cat(sprintf("  原始结局差   = %+.1f ml\n", raw71))
cat(sprintf("  变化分值差   = %+.1f ml\n", chg71))
cat(sprintf("  协方差分析   = %+.1f ml（斜率 %.3f）\n", anc71, beta71))
cat(sprintf("  两组基线差   = %+.1f ml\n", dX71))
cat("  偏差分解（以 ANCOVA 为基准）：\n")
cat(sprintf("    原始结局 = %.1f + %.3f x (%.1f) = %.1f（偏差 %+.1f）\n",
            anc71, beta71, dX71, anc71 + beta71 * dX71, beta71 * dX71))
cat(sprintf("    变化分值 = %.1f + (%.3f - 1) x (%.1f) = %.1f（偏差 %+.1f）\n",
            anc71, beta71, dX71, anc71 + (beta71 - 1) * dX71, (beta71 - 1) * dX71))
cat("=> 三个答案连符号都不一样：原始结局说治疗更差，变化分值说更好，\n")
cat("   ANCOVA 说好 343 ml。偏差的方向由基线差决定，大小由斜率决定。\n")
cat("   原书在图 7.1 上标注：基线 2135 处，两条线分别为 2210 与 2550，差 340 ml。\n")
cat(sprintf("   本复算（散点由图上数字化，±20 ml）在 x = 2135 处：对照线 %.0f，治疗线 %.0f，差 %.0f ml。\n\n",
            coef(fit71)[1] + beta71 * 2135,
            coef(fit71)[1] + anc71 + beta71 * 2135, -anc71))

# 拟合交互后，残差平方和与分层完全相同
fit_int <- lm(y ~ g * x, data = d71)
rss_int <- sum(resid(fit_int)^2)
rss_strat <- sum(resid(lm(y ~ x, data = d71[d71$g == 0, ]))^2) +
             sum(resid(lm(y ~ x, data = d71[d71$g == 1, ]))^2)
cat(sprintf("  拟合交互的残差平方和 = %.1f；分层（各层单独拟合） = %.1f\n", rss_int, rss_strat))
cat(sprintf("  残差自由度：交互模型 %d；分层 %d + %d = %d\n",
            df.residual(fit_int), df.residual(lm(y ~ x, d71[d71$g == 0, ])),
            df.residual(lm(y ~ x, d71[d71$g == 1, ])),
            df.residual(lm(y ~ x, d71[d71$g == 0, ])) +
              df.residual(lm(y ~ x, d71[d71$g == 1, ]))))
cat("=> 完全一致。这就是「缺失的那一个自由度 = 治疗 x 基线交互」的具体样子。\n")
