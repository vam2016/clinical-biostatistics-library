# ============================================================
# 第 9 章 人口学亚组：代表性与分析 —— 复算脚本
# Senn, Statistical Issues in Drug Development, 3e, 印刷页 159-179
#
# 本章的数字来源分三类：
#   [原书]   直接印在书上的数，逐格核对
#   [复算]   按原书公式算出来的数，书上没印
#   [模拟]   教学构造的模拟，用来把论证跑成数字
#
# 章节对应：
#   1. 表 9.1：辛普森悖论的算术
#   2. 表 9.1 的 logistic 回归（9.2.4 节的两个模型）
#   3. 表 9.2：分层 OR = 8/3 与合并 OR = 2.53（非塌缩）
#   4. 图 9.1 / 9.A.1：四种「充分代表」与招募时间
#   5. 图 9.2 / 9.A.3：MSE 随人口学比例
#   6. 图 9.3 / 9.A.4：MSE 随样本量，最优权重
#   7. 图 9.4 / 9.5 / 9.A.5：亚组 P 值
#   8. 模拟：合并、单独与加权估计的 MSE
#   9. 模拟：亚组 P 值与交互作用检验
#  10. 9.A.2：无定性交互时效应差的界限
#  11. 案例：总体 P = 0.01 的试验，两个亚组各说什么
#
# 运行：Rscript code/chapter-09.R
# 环境：R 4.6.0，base R（stats 的 glm）
# ============================================================

cat("R:", R.version.string, "\n\n")

# ------------------------------------------------------------
# 1. 表 9.1：辛普森悖论的算术
# ------------------------------------------------------------
cat("== 1. 表 9.1：总体反转，每个层里都不反转 ==\n")

# 行 = 治疗 A/B；列 = 中度 / 重度
surv <- matrix(c(30, 180,    # A：中度存活 30/60，重度存活 180/600
                 240, 12),   # B：中度存活 240/600，重度存活 12/60
               nrow = 2, byrow = TRUE,
               dimnames = list(c("A", "B"), c("中度", "重度")))
tot  <- matrix(c(60, 600,
                 600, 60),
               nrow = 2, byrow = TRUE,
               dimnames = list(c("A", "B"), c("中度", "重度")))

cat(sprintf("  %-4s %-10s %-10s %-10s\n", "", "中度", "重度", "合计"))
for (tr in c("A", "B")) {
  cat(sprintf("  %-4s %5.1f%%     %5.1f%%     %5.1f%%\n", tr,
              100 * surv[tr, 1] / tot[tr, 1],
              100 * surv[tr, 2] / tot[tr, 2],
              100 * sum(surv[tr, ]) / sum(tot[tr, ])))
}
cat(sprintf("  合计：A 存活 %d/%d = %.1f%%，B 存活 %d/%d = %.1f%%\n",
            sum(surv["A", ]), sum(tot["A", ]), 100 * sum(surv["A", ]) / sum(tot["A", ]),
            sum(surv["B", ]), sum(tot["B", ]), 100 * sum(surv["B", ]) / sum(tot["B", ])))
cat("  => 每个层里 A 都比 B 高 10 个百分点，合计却低 6 个百分点。\n")
cat("     原因：A 有 600/660 落在重度层，B 有 600/660 落在中度层。\n")
cat(sprintf("     层内 OR：中度 (30/30)/(240/360) = %.4f，重度 (180/420)/(12/48) = %.4f\n",
            (30/30)/(240/360), (180/420)/(12/48)))
cat(sprintf("     边际 OR：(210/450)/(252/408) = %.4f，log = %.4f\n",
            (210/450)/(252/408), log((210/450)/(252/408))))
cat("     => 风险差尺度上两层都是 +0.10（纯悖论），OR 尺度上两层并不相同。\n\n")

# 层间分配的"混杂强度"：两组各自落在中度层的比例
cat("  把层间分配当作一个旋钮（流行病学情形，不是随机试验）：\n")
cat(sprintf("  %-8s %-10s %-10s %-10s %-10s\n", "混杂 c", "A 中度比", "B 中度比", "A 存活率", "B 存活率"))
for (cc in c(0, 0.4, 0.6, 0.818, 0.9, 1.0)) {
  pA <- 0.5 - cc / 2      # A 落在中度层的比例
  pB <- 0.5 + cc / 2      # B 落在中度层的比例
  sA <- pA * surv["A", 1] / tot["A", 1] + (1 - pA) * surv["A", 2] / tot["A", 2]
  sB <- pB * surv["B", 1] / tot["B", 1] + (1 - pB) * surv["B", 2] / tot["B", 2]
  cat(sprintf("  %-8.3f %-10.3f %-10.3f %-10.3f %-10.3f\n", cc, pA, pB, sA, sB))
}
cat("  => c = 0.818 时恰好是表 9.1（A 9.1% 在中度层，B 90.9%）。\n")
cat("     分配一变，总体结论就翻；层内的比较始终是 A 好。\n\n")

# ------------------------------------------------------------
# 2. 表 9.1 的 logistic 回归：9.2.4 节的两个模型
# ------------------------------------------------------------
cat("== 2. 表 9.1 的 logistic 回归：0.280 与 0.459 ==\n")

d91 <- data.frame(
  trt     = factor(rep(c("A", "B"), each = 2), levels = c("A", "B")),
  stratum = factor(rep(c("中度", "重度"), 2), levels = c("中度", "重度")),
  surv    = c(surv["A", 1], surv["A", 2], surv["B", 1], surv["B", 2]),
  dead    = c(tot["A", 1] - surv["A", 1], tot["A", 2] - surv["A", 2],
              tot["B", 1] - surv["B", 1], tot["B", 2] - surv["B", 2])
)

fit0 <- glm(cbind(surv, dead) ~ trt, family = binomial, data = d91)
fit1 <- glm(cbind(surv, dead) ~ trt + stratum, family = binomial, data = d91)

show_glm <- function(fit, tag) {
  b <- coef(fit)["trtB"]; s <- sqrt(vcov(fit)["trtB", "trtB"])
  cat(sprintf("  %-24s 估计 %7.3f  SE %6.3f  Wald %5.2f  P = %.4f\n",
              tag, b, s, b / s, 2 * pnorm(-abs(b / s))))
}
show_glm(fit0, "只拟合治疗")
show_glm(fit1, "治疗 + 层主效应")
cat("  （书上印：-0.280 / 0.116 / -2.42 / 0.015；0.459 / 0.209 / 2.20 / 0.028）\n")
cat("  书上以 B 为参照组，报的是 A 相对 B 的对比，所以符号与上面相反；\n")
cat("  绝对值与标准误逐一吻合。第一个 P 的精确值 0.0155，书上印 0.015。\n")
cat("  => 加层之前 A 显著更差，加层之后 A 显著更好——效应方向被层翻转。\n\n")

# 与 Mantel-Haenszel 估计对照
mh_num <- sum(surv["A", ] * (tot["B", ] - surv["B", ]) / (tot["A", ] + tot["B", ]))
mh_den <- sum((tot["A", ] - surv["A", ]) * surv["B", ] / (tot["A", ] + tot["B", ]))
cat(sprintf("  Mantel-Haenszel 合并 OR = %.4f，log = %.4f\n", mh_num / mh_den, log(mh_num / mh_den)))
cat(sprintf("  加层 logistic 系数的绝对值：|%.3f| = %.3f\n",
            coef(fit1)["trtB"], abs(coef(fit1)["trtB"])))
cat("  => 0.459 与 MH 合并 log OR 0.463 吻合（条件 ML 与 MH 略有差别）。\n")
cat("     书上两处都是 A 相对 B 的系数；R 默认以 A 为参照，报的是 B 相对 A，\n")
cat("     所以符号相反、绝对值相同。\n\n")

# ------------------------------------------------------------
# 3. 表 9.2：分层 OR 与合并 OR（非塌缩性）
# ------------------------------------------------------------
cat("== 3. 表 9.2：每层 OR 都等于 8/3，合并 OR 却是 2.53 ==\n")

# 行 = A 成功 / A 失败 / B 成功 / B 失败；列 = 层 1 / 层 2
s2 <- matrix(c(80, 60,
               20, 40,
               60, 36,
               40, 64), nrow = 4, byrow = TRUE,
             dimnames = list(c("A 成功", "A 失败", "B 成功", "B 失败"), c("层 1", "层 2")))

or_stratum <- function(j) (s2[1, j] / s2[2, j]) / (s2[3, j] / s2[4, j])
cat(sprintf("  层 1 的 OR = (%d/%d)/(%d/%d) = %.4f\n",
            s2[1, 1], s2[2, 1], s2[3, 1], s2[4, 1], or_stratum(1)))
cat(sprintf("  层 2 的 OR = (%d/%d)/(%d/%d) = %.4f\n",
            s2[1, 2], s2[2, 2], s2[3, 2], s2[4, 2], or_stratum(2)))
cat(sprintf("  8/3 = %.4f\n", 8 / 3))

A_s <- sum(s2[1, ]); A_f <- sum(s2[2, ]); B_s <- sum(s2[3, ]); B_f <- sum(s2[4, ])
or_marg <- (A_s / A_f) / (B_s / B_f)
cat(sprintf("  忽略层：A %d/%d，B %d/%d，OR = %.4f（书上印 2.53）\n",
            A_s, A_f, B_s, B_f, or_marg))
cat(sprintf("  合并 OR / 分层 OR = %.4f\n", or_marg / (8 / 3)))

# 风险差的可塌缩性
rd1 <- s2[1, 1] / 100 - s2[3, 1] / 100
rd2 <- s2[1, 2] / 100 - s2[3, 2] / 100
rd_m <- A_s / (A_s + A_f) - B_s / (B_s + B_f)
cat(sprintf("\n  风险差：层 1 = %+.3f，层 2 = %+.3f，平均 = %+.3f\n", rd1, rd2, (rd1 + rd2) / 2))
cat(sprintf("  合并风险差 = %+.3f\n", rd_m))
cat("  => 风险差可塌缩（合并值 = 两层值的等权平均），OR 不可塌缩。\n")
cat("     这不是偏倚，是 OR 这个尺度的性质：平衡的试验里也会发生。\n\n")

# ------------------------------------------------------------
# 4. 图 9.1 / 9.A.1：四种「充分代表」与招募时间
# ------------------------------------------------------------
cat("== 4. 图 9.1 / 9.A.1：招募时间 a(f) = max(1/f, 1/(1-f)) ==\n")

a_fun <- function(f) pmax(1 / f, 1 / (1 - f))
cat(sprintf("  %-8s %-10s %-12s %-12s\n", "f", "a(f)", "II 型 tt/tn", "III 型 ti/tn"))
for (f in c(0.1, 0.2, 0.25, 1/3, 0.5, 0.6, 0.75, 0.9)) {
  cat(sprintf("  %-8.3f %-10.3f %-12.3f %-12.3f\n", f, a_fun(f), a_fun(f) / 2, a_fun(f)))
}
cat(sprintf("  书上的例子：f = 3/4 -> a = max[4/3, 4] = %.0f，tt = %.0f，ti = %.0f\n",
            a_fun(0.75), a_fun(0.75) / 2, a_fun(0.75)))
cat("  => 只要男女到达率不同，II 型就要等慢的那一组；III 型还要每人各招满一整套。\n\n")

# 四种试验所需的总样本量（相对常规试验）
cat("  四种试验的总样本量（相对常规试验，按 80% 检验效能、双侧 5%）：\n")
zsum <- qnorm(0.975) + qnorm(0.8)
cat(sprintf("    z(0.975) + z(0.80) = %.4f + %.4f = %.4f\n",
            qnorm(0.975), qnorm(0.8), zsum))
cat("    I  型：与常规相同（配额抽样，不增加人数）        1.00\n")
cat("    II 型：与常规相同（总人数不变，只是抽样比不等）  1.00\n")
cat("    III 型：每一性别都要有常规试验的检验效能          2.00\n")
cat("    IV 型：交互作用对比\n")
cat("            常规试验总人数 N_conv = 4(z_a+z_b)^2 sigma^2/tau^2\n")
cat("            交互对比方差 = 4 sigma^2 / [N f(1-f)]\n")
cat("            所需总人数 N_IV = 4(z_a+z_b)^2 sigma^2 / [delta^2 f(1-f)]\n")
cat("            倍数 = tau^2 / [delta^2 f(1-f)] = 1/[d^2 f(1-f)]\n")
cat(sprintf("  %-8s %-10s %-12s %-12s %-12s\n", "f", "1/[f(1-f)]",
            "d=1 倍数", "d=0.5 倍数", "d=0.25 倍数"))
for (f in c(0.1, 0.2, 0.3, 0.4, 0.5)) {
  mult <- 1 / (f * (1 - f))
  cat(sprintf("  %-8.1f %-10.3f %-12.2f %-12.2f %-12.2f\n",
              f, mult, mult / 1, mult / 0.25, mult / 0.0625))
}
cat("  => 交互作用对比的方差是主效应对比的 1/[f(1-f)] 倍：\n")
cat("     f = 0.5 时 4 倍，f = 0.3 时 4.76 倍，f = 0.1 时 11.1 倍。\n")
cat("     III 型到 IV 型不是「再多招一点」，是数量级的跳跃。\n\n")

# ------------------------------------------------------------
# 5. 图 9.2 / 9.A.3：MSE 随人口学比例
# ------------------------------------------------------------
cat("== 5. 图 9.2 / 9.A.3：MSE 随人口学比例（f = 1/4 时 0.27 与 0.51）==\n")

# 设定：按 tau_f = tau_m = tau 设计，80% 效能、双侧 5%
#       实际 tau_f = tau，tau_m = 1.5 tau，故 delta = tau_f/2
#       gamma = tau_f / 2.8016（80% 效能）
gamma <- 1 / zsum
mse_pool <- function(f, tf = 1, delta = 0.5) (1 - f)^2 * delta^2 + gamma^2
mse_sep  <- function(f, tf = 1, delta = 0.5) gamma^2 / f

cat(sprintf("  gamma = tau_f/2.8 精确值 = 1/%.4f = %.4f\n", zsum, gamma))
cat(sprintf("  %-8s %-12s %-12s %-12s\n", "f", "MSE(合并)", "MSE(单独)", "单独/合并"))
for (f in c(0.1, 0.2, 0.25, 1/3, 0.4, 0.5, 0.6, 0.75, 0.9)) {
  cat(sprintf("  %-8.3f %-12.4f %-12.4f %-12.3f\n",
              f, mse_pool(f), mse_sep(f), mse_sep(f) / mse_pool(f)))
}
cat(sprintf("  f = 1/4：MSE(合并) = %.4f（书上印 0.27），MSE(单独) = %.4f（书上印 0.51）\n",
            mse_pool(0.25), mse_sep(0.25)))
cat(sprintf("  f = 0.99：MSE(合并) = %.4f，MSE(单独) = %.4f\n",
            mse_pool(0.99), mse_sep(0.99)))
cat("  => 在这个偏倚设定下，合并估计在 f < 1 时始终不劣于单独估计；\n")
cat("     两者只在 f = 1 处相等。书上的说法「人口学比例高时两者非常接近」是对的，\n")
cat("     但并没有一个内部交点——偏倚 (1-f)^2 delta^2 永远小于方差的惩罚 gamma^2(1/f-1)。\n\n")

# ------------------------------------------------------------
# 6. 图 9.3 / 9.A.4：MSE 随样本量，最优权重
# ------------------------------------------------------------
cat("== 6. 图 9.3 / 9.A.4：最优权重 w，n = 38 时 w = 0.65 ==\n")

# n = 每一治疗组中的患者总数（两性合计），其中女性占 f
# f = 0.3, psi = tau_f/sigma = 1, d = delta/tau_f = 0.5 -> theta = 0.5
f0 <- 0.3; psi <- 1; d0 <- 0.5; theta <- d0 * psi

w_opt <- function(n, f = f0, th = theta) {
  k <- 2 / n                      # 2 sigma^2 / n，取 sigma = tau_f = 1
  del2 <- th^2
  (f * k + f * del2 * (1 - f)) / (k + f * del2 * (1 - f))
}
mse_p_n <- function(n, f = f0, th = theta) (1 - f)^2 * th^2 + 2 / n
mse_f_n <- function(n, f = f0, th = theta) 2 / (n * f)
mse_w_n <- function(n, f = f0, th = theta) {
  w <- w_opt(n, f, th)
  (1 - w)^2 * th^2 + (2 / n) * (w^2 / f + (1 - w)^2 / (1 - f))
}

cat(sprintf("  %-6s %-8s %-12s %-12s %-12s\n", "n", "w*", "MSE(合并)", "MSE(单独)", "MSE(加权)"))
for (n in c(10, 20, 30, 38, 50, 75, 100, 200, 500)) {
  cat(sprintf("  %-6d %-8.3f %-12.4f %-12.4f %-12.4f\n",
              n, w_opt(n), mse_p_n(n), mse_f_n(n), mse_w_n(n)))
}
cat(sprintf("  n = 38：w* = %.4f（书上印 0.65）\n", w_opt(38)))
cat(sprintf("          MSE(合并) = %.4f，MSE(单独) = %.4f，MSE(加权) = %.4f\n",
            mse_p_n(38), mse_f_n(38), mse_w_n(38)))
cat("          （书上印 0.175 / 0.175 / 0.114）\n")

n_cross <- uniroot(function(n) mse_p_n(n) - mse_f_n(n), c(1, 10000))$root
cat(sprintf("  合并与单独的交点：n = %.3f\n", n_cross))
pw_at_cross <- pnorm(1 / sqrt(2 / n_cross) - qnorm(0.975))
cat(sprintf("  交点处的检验效能（对 tau = 1，每组 n 人）= %.4f\n", pw_at_cross))
cat("  （书上说「约 99% 的效能」，复算吻合。）\n")
cat(sprintf("  d = 0 时合并估计的 参数/标准误 = %.3f（书上说约 4.4）\n",
            1 / sqrt(2 / 38)))
cat("  极限：n -> 无穷时 w* -> 1，最优估计退化为单独估计；\n")
cat(sprintf("        n = 10 时 w* = %.3f，接近合并估计的权重 f = %.1f。\n\n",
            w_opt(10), f0))

# ------------------------------------------------------------
# 7. 图 9.4 / 9.5 / 9.A.5：亚组 P 值
# ------------------------------------------------------------
cat("== 7. 图 9.4 / 9.5 / 9.A.5：亚组 P 值的最小最大值为 0.069 ==\n")

z_of_p <- function(p) qnorm(1 - p / 2)
p_of_z <- function(z) 2 * (1 - pnorm(abs(z)))

cat(sprintf("  P_total = 0.01 -> Z_total = %.4f\n", z_of_p(0.01)))
cat(sprintf("  %-8s %-12s %-12s %-12s\n", "f", "P(亚组 1)", "P(亚组 2)", "max"))
best <- c(Inf, NA)
for (f in c(0.1, 0.2, 0.3, 0.4, 0.5, 0.6, 0.7, 0.8, 0.9)) {
  zt <- z_of_p(0.01)
  p1 <- p_of_z(sqrt(f) * zt); p2 <- p_of_z(sqrt(1 - f) * zt)
  cat(sprintf("  %-8.3f %-12.4f %-12.4f %-12.4f\n", f, p1, p2, max(p1, p2)))
  if (max(p1, p2) < best[1]) best <- c(max(p1, p2), f)
}
cat(sprintf("  => max(P1, P2) 的最小值 = %.4f，在 f = %.1f 处（书上印 0.069）\n", best[1], best[2]))

cat("\n  要让两个亚组都达到 0.05，总体 P 必须小到什么程度？\n")
cat(sprintf("  %-8s %-14s %-14s\n", "f", "需要的 Z_total", "需要的 P_total"))
for (f in c(0.1, 0.2, 0.3, 0.4, 0.5)) {
  zt <- qnorm(0.975) / sqrt(f)
  cat(sprintf("  %-8.3f %-14.4f %-14.3e\n", f, zt, p_of_z(zt)))
}
cat("  => f = 0.5 时是 0.0055（书上印 0.0055）；f = 0.3 时是 3.5e-4。\n\n")

# ------------------------------------------------------------
# 8. 模拟：合并、单独与加权估计的 MSE
# ------------------------------------------------------------
cat("== 8. 模拟：验证 9.A.4 的三个 MSE（n = 100，B = 100000）==\n")

set.seed(9001)
B <- 100000
f_sim <- 0.3; n_sim <- 100
n_w <- round(f_sim * n_sim)      # 30 名女性 / 组
n_m <- n_sim - n_w               # 70 名男性 / 组
tau_f <- 1; tau_m <- 1.5; sig <- 1

# 每行一个试验：先女性两组，再男性两组
rf_p <- matrix(rnorm(B * n_w, 0, sig), B, n_w)
rf_a <- matrix(rnorm(B * n_w, tau_f, sig), B, n_w)
rm_p <- matrix(rnorm(B * n_m, 0, sig), B, n_m)
rm_a <- matrix(rnorm(B * n_m, tau_m, sig), B, n_m)

t_f <- rowMeans(rf_a) - rowMeans(rf_p)
t_m <- rowMeans(rm_a) - rowMeans(rm_p)
t_p <- f_sim * t_f + (1 - f_sim) * t_m
w_hat <- w_opt(n_sim)
t_w <- w_hat * t_f + (1 - w_hat) * t_m

cat(sprintf("  w* = %.4f；每组女性 %d 人、男性 %d 人\n", w_hat, n_w, n_m))
cat(sprintf("  %-14s %-10s %-10s %-10s\n", "估计量", "均值", "方差", "MSE"))
for (nm in c("t_f", "t_p", "t_w")) {
  v <- get(nm)
  cat(sprintf("  %-14s %-10.4f %-10.4f %-10.4f\n",
              nm, mean(v), var(v), mean((v - tau_f)^2)))
}
cat(sprintf("  解析：MSE(合并) = %.4f，MSE(单独) = %.4f，MSE(加权) = %.4f\n",
            mse_p_n(100), mse_f_n(100), mse_w_n(100)))
cat("  => 模拟与解析一致；加权估计同时打败两者。\n\n")

# ------------------------------------------------------------
# 9. 模拟：亚组 P 值与交互作用检验
# ------------------------------------------------------------
cat("== 9. 模拟：两个亚组真实效应相同，亚组检验与交互检验各说什么 ==\n")

set.seed(9002)
B2 <- 40000
f_s <- 0.3
n_arm <- 400                    # 每组 400 人，共 800 人
n_f <- round(f_s * n_arm)       # 每组女性 120
n_m <- n_arm - n_f              # 每组男性 280
tau <- 2.576 * 2 / sqrt(2 * n_arm)   # 让总体 Z 的中心落在 2.576（P = 0.01）

pf_p <- matrix(rnorm(B2 * n_f, 0, 1), B2, n_f)
pf_a <- matrix(rnorm(B2 * n_f, tau, 1), B2, n_f)
pm_p <- matrix(rnorm(B2 * n_m, 0, 1), B2, n_m)
pm_a <- matrix(rnorm(B2 * n_m, tau, 1), B2, n_m)

sf <- sqrt(1 / n_f + 1 / n_f); sm <- sqrt(1 / n_m + 1 / n_m)
sp <- sqrt(1 / n_arm + 1 / n_arm)
tf <- rowMeans(pf_a) - rowMeans(pf_p)
tm <- rowMeans(pm_a) - rowMeans(pm_p)
tp <- (n_f * tf + n_m * tm) / (n_f + n_m)

zf <- tf / sf; zm <- tm / sm; zp <- tp / sp
zint <- (tf - tm) / sqrt(sf^2 + sm^2)
Pf <- 2 * (1 - pnorm(abs(zf))); Pm <- 2 * (1 - pnorm(abs(zm)))
Pt <- 2 * (1 - pnorm(abs(zp))); Pint <- 2 * (1 - pnorm(abs(zint)))

cat(sprintf("  真实效应：两组都是 %.4f；女性每组 %d 人，男性每组 %d 人\n", tau, n_f, n_m))
cat(sprintf("  %-24s %-10s\n", "量", "中位数"))
cat(sprintf("  %-24s %-10.4f\n", "总体 P", median(Pt)))
cat(sprintf("  %-24s %-10.4f\n", "女性亚组 P", median(Pf)))
cat(sprintf("  %-24s %-10.4f\n", "男性亚组 P", median(Pm)))
cat(sprintf("  %-24s %-10.4f\n", "交互作用 P", median(Pint)))

sel <- abs(Pt - 0.01) < 0.001
cat(sprintf("\n  挑出总体 P 在 0.01 附近的 %d 个试验：\n", sum(sel)))
cat(sprintf("    女性亚组 P 的中位数 = %.4f（解析：%.4f）\n",
            median(Pf[sel]), p_of_z(sqrt(f_s) * z_of_p(0.01))))
cat(sprintf("    男性亚组 P 的中位数 = %.4f（解析：%.4f）\n",
            median(Pm[sel]), p_of_z(sqrt(1 - f_s) * z_of_p(0.01))))
cat(sprintf("    两者都 < 0.05 的比例 = %.4f\n", mean(Pf[sel] < 0.05 & Pm[sel] < 0.05)))

cat("\n  全部模拟中，亚组显著性与交互作用显著性的关系：\n")
one <- (Pf < 0.05) != (Pm < 0.05)
both <- (Pf < 0.05) & (Pm < 0.05)
cat(sprintf("    恰好一个亚组显著：%5.1f%%，其中交互作用显著 %.1f%%\n",
            100 * mean(one), 100 * mean(Pint[one] < 0.05)))
cat(sprintf("    两个亚组都显著：  %5.1f%%，其中交互作用显著 %.1f%%\n",
            100 * mean(both), 100 * mean(Pint[both] < 0.05)))
cat(sprintf("    两个亚组都不显著：%5.1f%%\n", 100 * mean(!one & !both)))
cat(sprintf("    交互作用总体显著率 = %.1f%%（真值无差异，应接近 5%%）\n",
            100 * mean(Pint < 0.05)))

cat("\n  两个亚组都显著时，总体 P 有多大？\n")
if (sum(both) > 0) {
  cat(sprintf("    中位数 = %.3e，90%% 分位 = %.3e\n",
              median(Pt[both]), quantile(Pt[both], 0.9)))
}
cat(sprintf("    解析门槛（f = 0.3）：P_total <= %.3e\n\n", p_of_z(qnorm(0.975) / sqrt(f_s))))

# ------------------------------------------------------------
# 10. 9.A.2：无定性交互时效应差的界限
# ------------------------------------------------------------
cat("== 10. 9.A.2：没有定性交互作用时，delta <= max(tau_f, tau_m) ==\n")
cat("  取 tau_f = 1，扫描 tau_m 从 -0.5 到 2.5：\n")
cat(sprintf("  %-10s %-10s %-12s %-10s\n", "tau_m", "delta", "max(tf,tm)", "有定性交互？"))
for (tm in c(-0.5, -0.1, 0, 0.3, 1, 1.5, 2, 2.5)) {
  dlt <- abs(1 - tm)
  qual <- (1 > 0 && tm < 0) || (1 < 0 && tm > 0)
  cat(sprintf("  %-10.2f %-10.2f %-12.2f %-10s\n", tm, dlt, max(1, tm),
              ifelse(qual, "是", "否")))
}
cat("  => 只要两个效应同号，|差| 就不会超过较大的那个；越过这个界限就必有定性交互。\n\n")

# ------------------------------------------------------------
# 11. 案例：总体 P = 0.01 的试验，两个亚组各说什么
# ------------------------------------------------------------
cat("== 11. 案例：总体显著、一个亚组显著、一个不显著（教学构造）==\n")

set.seed(9004)
N_arm <- 400; f_c <- 0.3
n_cf <- round(f_c * N_arm); n_cm <- N_arm - n_cf
tau_c <- 2.576 * 2 / sqrt(2 * N_arm)

yf_p <- rnorm(n_cf, 0, 1); yf_a <- rnorm(n_cf, tau_c, 1)
ym_p <- rnorm(n_cm, 0, 1); ym_a <- rnorm(n_cm, tau_c, 1)

est_f <- mean(yf_a) - mean(yf_p); est_m <- mean(ym_a) - mean(ym_p)
se_f <- sqrt(1 / n_cf + 1 / n_cf); se_m <- sqrt(1 / n_cm + 1 / n_cm)
est_all <- (n_cf * est_f + n_cm * est_m) / (n_cf + n_cm)
se_all <- sqrt(1 / N_arm + 1 / N_arm)
est_int <- est_f - est_m
se_int <- sqrt(se_f^2 + se_m^2)

line <- function(tag, est, se) {
  cat(sprintf("  %-14s 估计 %+7.3f  SE %6.3f  95%% CI [%+.3f, %+.3f]  P = %.4f\n",
              tag, est, se, est - 1.96 * se, est + 1.96 * se,
              2 * (1 - pnorm(abs(est / se)))))
}
cat(sprintf("  设定：每组 %d 人；女性 %d，男性 %d；真实效应两组都是 %.3f\n\n",
            N_arm, n_cf, n_cm, tau_c))
line("总体", est_all, se_all)
line("女性亚组", est_f, se_f)
line("男性亚组", est_m, se_m)
line("交互作用", est_int, se_int)

cat("\n  如果把「女性亚组不显著」读成「药对女性无效」：\n")
# 总体 = w*女性 + (1-w)*男性，故 总体 - 女性 = (1-w)(男性 - 女性)
# Var = (1-w)^2 (se_f^2 + se_m^2)；不能把两者当独立
w_all <- n_cf / (n_cf + n_cm)
se_diff <- (1 - w_all) * sqrt(se_f^2 + se_m^2)
cat(sprintf("    女性亚组估计 %+.3f 与总体 %+.3f 的差 = %+.3f，SE = %.3f\n",
            est_f, est_all, est_f - est_all, se_diff))
cat(sprintf("    这个差本身 P = %.4f——连「有差异」都证明不了。\n",
            2 * (1 - pnorm(abs((est_f - est_all) / se_diff)))))
cat(sprintf("    （等价地，女性与男性之差 %+.3f，SE %.3f，P = %.4f。）\n",
            est_int, se_int, 2 * (1 - pnorm(abs(est_int / se_int)))))

cat("\n  同一批数据：三种估计女性效应的方式\n")
w_c <- w_opt(N_arm, f_c, th = 0.5)
cat(sprintf("    只用女性        ：%+.3f（SE %.3f）\n", est_f, se_f))
cat(sprintf("    用全部患者（合并）：%+.3f（偏倚可能，SE %.3f）\n", est_all, se_all))
cat(sprintf("    最优加权（w=%.2f）：%+.3f\n", w_c, w_c * est_f + (1 - w_c) * est_m))
cat("    偏倚未知时，实践中的默认选择仍是合并估计——前提是先说清它允许多大的偏倚。\n\n")

# ------------------------------------------------------------
# 12. 表 9.1 的恒等链接模型：书上说 P 都约等于 0.02
# ------------------------------------------------------------
cat("== 12. 表 9.1 的线性概率模型（恒等链接）==\n")

ind91 <- data.frame(
  trt = c(rep("A", 660), rep("B", 660)),
  stratum = c(rep("中度", 60), rep("重度", 600),
              rep("中度", 600), rep("重度", 60)),
  y = c(rep(1, 30), rep(0, 30), rep(1, 180), rep(0, 420),
        rep(1, 240), rep(0, 360), rep(1, 12), rep(0, 48))
)
# 恒等链接 + 二项方差：GLM 的拟合值与 OLS 相同，但标准误按 p(1-p) 加权
gl0 <- glm(y ~ trt, family = binomial(link = "identity"), data = ind91)
gl1 <- glm(y ~ trt + stratum, family = binomial(link = "identity"), data = ind91)
for (m in list(list(gl0, "只拟合治疗"), list(gl1, "治疗 + 层"))) {
  fit <- m[[1]]; tag <- m[[2]]
  b <- coef(fit)["trtB"]; se <- sqrt(vcov(fit)["trtB", "trtB"])
  cat(sprintf("  %-16s 估计 %+7.4f  SE %6.4f  z %6.2f  P = %.4f\n",
              tag, b, se, b / se, 2 * pnorm(-abs(b / se))))
}
cat("  （书上说两种情形都 P 约等于 0.02；复算 0.015 与 0.019，\n")
cat("   保留两位小数都写作 0.02，吻合。）\n")
cat("  注意方向：加层后 A 更好，所以 B 的系数变成负的。\n")
cat("  若改用普通最小二乘（等方差假定），第二个 P 会变成 0.027；\n")
cat("  差别来自方差函数的选择，不影响「方向反转」这个结论。\n\n")

# ------------------------------------------------------------
# 13. 对数线性模型：logistic 的主效应 = 对数线性模型的交互作用
# ------------------------------------------------------------
cat("== 13. 对数线性模型：同一个数换了个名字 ==\n")

marg <- matrix(c(210, 450, 252, 408), nrow = 2, byrow = TRUE,
               dimnames = list(c("A", "B"), c("存活", "死亡")))
df_marg <- as.data.frame(as.table(marg))
names(df_marg) <- c("trt", "outcome", "Freq")
ll_marg <- glm(Freq ~ trt * outcome, family = poisson, data = df_marg)

cells <- data.frame(
  trt     = rep(c("A", "B"), each = 4),
  stratum = rep(rep(c("中度", "重度"), each = 2), 2),
  outcome = rep(c("存活", "死亡"), 4),
  Freq    = c(30, 30, 180, 420, 240, 360, 12, 48)
)
ll_cond <- glm(Freq ~ trt * outcome + trt * stratum + stratum * outcome,
               family = poisson, data = cells)

cat(sprintf("  忽略层：对数线性模型 [T][O][TO] 的 T x O 交互 = %.4f\n",
            abs(coef(ll_marg)["trtB:outcome死亡"])))
cat(sprintf("  logistic 回归只拟合治疗的主效应              = %.4f\n", abs(coef(fit0)["trtB"])))
cat(sprintf("  加层：对数线性模型全部两两交互的 T x O 交互  = %.4f\n",
            abs(coef(ll_cond)["trtB:outcome死亡"])))
cat(sprintf("  logistic 回归治疗 + 层的主效应                = %.4f\n", abs(coef(fit1)["trtB"])))
cat("  （符号随参照组编码而变，比较的是绝对值。）\n")
cat("  => 两两相等。logistic 里的「主效应」在对数线性模型里叫「交互作用」；\n")
cat("     这正是书上说的：奇怪的是对数线性模型，不是辛普森悖论。\n\n")

# ------------------------------------------------------------
# 14. 表 9.2：logistic 不可塌缩，线性概率模型可塌缩
# ------------------------------------------------------------
cat("== 14. 表 9.2：换模型，同一个「调整」给出不同的答案 ==\n")

mk <- function(trt, st, ns, nf)
  data.frame(trt = trt, stratum = st, y = c(rep(1, ns), rep(0, nf)))
ind92 <- rbind(mk("A", "层 1", 80, 20), mk("A", "层 2", 60, 40),
               mk("B", "层 1", 60, 40), mk("B", "层 2", 36, 64))

lg0 <- glm(y ~ trt, family = binomial, data = ind92)
lg1 <- glm(y ~ trt + stratum, family = binomial, data = ind92)
cat(sprintf("  logistic：不加层 %+.4f（OR %.4f），加层 %+.4f（OR %.4f）\n",
            coef(lg0)["trtB"], exp(coef(lg0)["trtB"]),
            coef(lg1)["trtB"], exp(coef(lg1)["trtB"])))
cat(sprintf("            系数变了 %.4f，OR 从 %.4f 变到 %.4f\n",
            coef(lg1)["trtB"] - coef(lg0)["trtB"],
            exp(coef(lg0)["trtB"]), exp(coef(lg1)["trtB"])))

lp0 <- lm(y ~ trt, data = ind92)
lp1 <- lm(y ~ trt + stratum, data = ind92)
cat(sprintf("  线性概率：不加层 %+.4f，加层 %+.4f，差 %.2e\n",
            coef(lp0)["trtB"], coef(lp1)["trtB"],
            coef(lp1)["trtB"] - coef(lp0)["trtB"]))
cat("  => 风险差可塌缩（调整前后相同），OR 不可塌缩（忽略层 2.528，分层 2.667）。\n")
cat("     这不是偏倚：试验在基线完全均衡，两性人数一模一样。\n")
cat("     它是 OR 这个尺度的性质——书上的 9.2.5 节说的就是这件事。\n\n")

# ------------------------------------------------------------
# 15. 亚组检验与交互检验的效能差
# ------------------------------------------------------------
cat("== 15. 亚组检验 vs 交互检验：同样的样本量，效能差多少 ==\n")

# 设定：真实 tau_f = 1，tau_m = 1.5，sigma = 1，f = 0.3
# 总样本 N（两治疗组合计），每治疗组 N/2 人
pow_sub <- function(N, f, tau) {
  n_arm <- N / 2
  n_g <- f * n_arm
  pnorm(tau / sqrt(2 / n_g) - qnorm(0.975))
}
pow_int <- function(N, delta, f = 0.3) {
  n_arm <- N / 2
  se <- sqrt(2 / (f * n_arm) + 2 / ((1 - f) * n_arm))
  pnorm(delta / se - qnorm(0.975))
}
cat(sprintf("  %-8s %-14s %-14s %-14s %-14s\n", "总 N",
            "交互作用效能", "女性亚组效能", "男性亚组效能", "两者都显著"))
for (N in c(100, 200, 400, 800, 1600)) {
  pf <- pow_sub(N, 0.3, 1); pm <- pow_sub(N, 0.7, 1.5); pi <- pow_int(N, 0.5)
  cat(sprintf("  %-8d %-14.4f %-14.4f %-14.4f %-14.4f\n",
              N, pi, pf, pm, pf * pm))
}
cat("  => N = 200 时，女性亚组检验的效能 97%，交互作用检验只有 37%。\n")
cat("     你可以高功效地「证明药对女性有效」，同时几乎没有能力证明\n")
cat("     它对男女的效果不同——这正是 9.2.3 与 9.2.6 两节的连接点。\n")

cat("\n  模拟核对（N = 200，B = 20000）：\n")
set.seed(9005)
B3 <- 20000; N3 <- 200
n_arm3 <- N3 / 2
nf3 <- round(0.3 * n_arm3); nm3 <- n_arm3 - nf3
f_p <- matrix(rnorm(B3 * nf3, 0, 1), B3, nf3)
f_a <- matrix(rnorm(B3 * nf3, 1, 1), B3, nf3)
m_p <- matrix(rnorm(B3 * nm3, 0, 1), B3, nm3)
m_a <- matrix(rnorm(B3 * nm3, 1.5, 1), B3, nm3)
tf3 <- rowMeans(f_a) - rowMeans(f_p)
tm3 <- rowMeans(m_a) - rowMeans(m_p)
zf3 <- tf3 / sqrt(2 / nf3); zm3 <- tm3 / sqrt(2 / nm3)
zi3 <- (tf3 - tm3) / sqrt(2 / nf3 + 2 / nm3)
cat(sprintf("    交互作用检验显著率 = %.4f（解析 %.4f）\n",
            mean(abs(zi3) > qnorm(0.975)), pow_int(200, 0.5)))
cat(sprintf("    女性亚组显著率   = %.4f（解析 %.4f）\n",
            mean(abs(zf3) > qnorm(0.975)), pow_sub(200, 0.3, 1)))
cat(sprintf("    男性亚组显著率   = %.4f（解析 %.4f）\n",
            mean(abs(zm3) > qnorm(0.975)), pow_sub(200, 0.7, 1.5)))
cat(sprintf("    两者都显著的比例 = %.4f\n\n", mean(abs(zf3) > qnorm(0.975) & abs(zm3) > qnorm(0.975))))

# ------------------------------------------------------------
# 12. 汇总
# ------------------------------------------------------------
cat("== 16. 汇总：本章复算与书上数字的对照 ==\n")
cat(sprintf("  %-34s %-12s %-12s\n", "量", "书上", "本脚本"))
cat(sprintf("  %-34s %-12s %-12s\n", "表 9.1 总体 A / B 存活率", "32% / 38%",
            sprintf("%.1f%% / %.1f%%", 100 * sum(surv["A", ]) / sum(tot["A", ]),
                    100 * sum(surv["B", ]) / sum(tot["B", ]))))
cat(sprintf("  %-34s %-12s %-12s\n", "表 9.1 logistic（不加层）", "0.280 (0.116)",
            sprintf("%.3f (%.3f)", coef(fit0)["trtB"], sqrt(vcov(fit0)["trtB", "trtB"]))))
cat(sprintf("  %-34s %-12s %-12s\n", "表 9.1 logistic（加层，B 对 A）", "0.459 (0.209)",
            sprintf("%.3f (%.3f)", coef(fit1)["trtB"], sqrt(vcov(fit1)["trtB", "trtB"]))))
cat(sprintf("  %-34s %-12s %-12s\n", "表 9.2 分层 OR", "8/3 = 2.67",
            sprintf("%.4f", 8 / 3)))
cat(sprintf("  %-34s %-12s %-12s\n", "表 9.2 合并 OR", "2.53", sprintf("%.4f", or_marg)))
cat(sprintf("  %-34s %-12s %-12s\n", "9.A.1 f=3/4 的 a(f)", "4", sprintf("%.0f", a_fun(0.75))))
cat(sprintf("  %-34s %-12s %-12s\n", "9.A.3 f=1/4 MSE(合并)", "0.27", sprintf("%.4f", mse_pool(0.25))))
cat(sprintf("  %-34s %-12s %-12s\n", "9.A.3 f=1/4 MSE(单独)", "0.51", sprintf("%.4f", mse_sep(0.25))))
cat(sprintf("  %-34s %-12s %-12s\n", "9.A.4 n=38 的 w", "0.65", sprintf("%.4f", w_opt(38))))
cat(sprintf("  %-34s %-12s %-12s\n", "9.A.4 n=38 MSE(加权)", "0.114", sprintf("%.4f", mse_w_n(38))))
cat(sprintf("  %-34s %-12s %-12s\n", "图 9.4 最小最大 P", "0.069", sprintf("%.4f", best[1])))
cat(sprintf("  %-34s %-12s %-12s\n", "图 9.5 总体 P 门槛", "0.0055",
            sprintf("%.4f", p_of_z(qnorm(0.975) * sqrt(2)))))
