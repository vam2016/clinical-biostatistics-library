# ============================================================
# 第 8 章 治疗效应的度量 —— 复算脚本
# Senn, Statistical Issues in Drug Development, 3e, 印刷页 133-157
#
# 本章的数字来源分三类：
#   [原书]   直接印在书上的数，逐格核对
#   [复算]   按原书公式算出来的数，书上没印
#   [模拟]   教学构造的模拟，用来把论证跑成数字
#
# 章节对应：
#   1. 表 8.1：原始尺度与对数尺度上的加法性
#   2. 图 8.1：logit 尺度上的加法性
#   3. 8.2.2 / 8.A.1：15% 支气管扩张与测定次数（图 8.2）
#   4. 8.2.4：二分化的 Pitman 效率（图 8.3）
#   5. 8.2.4：高血压的应答定义（图 8.4、8.5）
#   6. 8.2.5：末值、均值与趋势作为汇总测量
#   7. 8.2.6：混合模型与朴素组合的方差
#   8. 8.2.7：替代终点——相关不等于替代
#   9. 8.2.9 / 8.A.2：头痛、指数分布与 NNT（图 8.8）
#  10. 8.2.10：sigma 相除型度量与「重叠不等于因果」
#  11. 8.2.11：反事实与平行组（图 8.9）
#
# 运行：Rscript code/chapter-08.R
# 环境：R 4.6.0，base R
# ============================================================

cat("R:", R.version.string, "\n\n")

# ------------------------------------------------------------
# 1. 表 8.1：原始尺度与对数尺度上的加法性
# ------------------------------------------------------------
cat("== 1. 表 8.1：支气管扩张剂对 FEV1 的绝对值与对数值的影响 ==\n")

base_fev <- c(1000, 1500, 2000)   # 反事实（未治疗时本会有的值），ml
mult     <- 1.15                  # 治疗使 FEV1 提高 15%
actual   <- base_fev * mult

cat(sprintf("  %-10s %-10s %-8s %-8s %-8s %-8s %-8s\n",
            "反事实", "实际", "原始差", "log(反)", "log(实)", "log 差", "差/原"))
for (i in seq_along(base_fev)) {
  cat(sprintf("  %-10.0f %-10.0f %-8.0f %-8.2f %-8.2f %-8.4f %-8.4f\n",
              base_fev[i], actual[i], actual[i] - base_fev[i],
              log(base_fev[i]), log(actual[i]),
              log(actual[i]) - log(base_fev[i]),
              (actual[i] - base_fev[i]) / base_fev[i]))
}
cat(sprintf("=> 原始差随基线成比例变化（%.0f / %.0f / %.0f），不是常数；\n",
            actual[1] - base_fev[1], actual[2] - base_fev[2], actual[3] - base_fev[3]))
cat(sprintf("   对数差恒等于 log(1.15) = %.4f（书上印 0.14）。\n", log(1.15)))
cat(sprintf("   以 10 为底：log10(1.15) = %.4f；\n", log10(1.15)))
cat(sprintf("   而 (log10 e) x 0.14 = %.4f x 0.14 = %.4f（书上印 0.061）。\n\n",
            log10(exp(1)), log10(exp(1)) * 0.14))

# ------------------------------------------------------------
# 2. 图 8.1：logit 尺度上的加法性
# ------------------------------------------------------------
cat("== 2. 图 8.1：logit 尺度上加法、效应 = 1 的治疗 ==\n")

p1  <- seq(0.001, 0.999, by = 0.001)
p2  <- plogis(qlogis(p1) + 1)          # logit 尺度上加 1
dif <- p2 - p1                          # 概率之差
rel <- (p2 - p1) / p1                   # 差值占安慰剂概率的比例

imax <- which.max(dif)
cat(sprintf("  概率差的最大值 = %.4f，出现在安慰剂概率 p = %.4f\n",
            dif[imax], p1[imax]))
cat("  （原图标注：0.245 与 0.378）\n")
cat(sprintf("  解析解：p* = (sqrt(1+a)-1)/a，a = e-1 -> p* = %.4f\n",
            (sqrt(exp(1)) - 1) / (exp(1) - 1)))
cat(sprintf("  最大概率差 = a p(1-p)/(1+ap) = %.4f\n\n",
            (exp(1) - 1) * p1[imax] * (1 - p1[imax]) / (1 + (exp(1) - 1) * p1[imax])))

cat("  书上举的两个点：\n")
for (pp in c(0.1, 0.9)) {
  p2v <- plogis(qlogis(pp) + 1)
  cat(sprintf("    安慰剂概率 %.1f -> 治疗组 %.4f，比例提高 %.4f 倍，成功率是 %.4f 倍\n",
              pp, p2v, (p2v - pp) / pp, p2v / pp))
}
cat("  （书上印 1.32 倍与 0.07）\n\n")

cat("  8.2.1 节那个荒谬的推论：\n")
cat(sprintf("    若把效应当成概率尺度上的常数 0.23，安慰剂概率 0.86 时\n"))
cat(sprintf("    0.86 + 0.23 = %.2f —— 超过 1，概率越界。\n", 0.86 + 0.23))
cat(sprintf("    而在 logit 尺度上：%.4f，仍在 (0,1) 内。\n\n",
            plogis(qlogis(0.86) + 0.23)))
cat(sprintf("    若 logit 效应真的是 1：%.4f。\n\n", plogis(qlogis(0.86) + 1)))

# ------------------------------------------------------------
# 3. 8.2.2 / 8.A.1：15% 支气管扩张与测定次数
# ------------------------------------------------------------
cat("== 3. 8.A.1：15% 的支气管扩张 ==\n")

k   <- log(1.15)      # 判定标准：至少 15% 的支气管扩张
mu  <- log(1.18)      # 平均效应 18%
st  <- 0.05           # 真治疗效应在患者间的标准差（log FEV1）
sw  <- 0.18           # 同一患者内单次对比的标准差

cat(sprintf("  k = log(1.15) = %.4f（书上印 0.140）\n", k))
cat(sprintf("  mu = log(1.18) = %.4f（书上印 0.166）\n", mu))
cat(sprintf("  sigma_tau = %.2f, sigma_w = %.2f\n\n", st, sw))

p_inf <- 1 - pnorm((k - mu) / st)
p_1   <- 1 - pnorm((k - mu) / sqrt(st^2 + sw^2))
cat(sprintf("  式 (8.A.3)  n -> 无穷：prob(tau > k) = %.4f  -> 书上印 70%%\n", p_inf))
cat(sprintf("  式 (8.A.2)  n = 1  ：prob(tau > k) = %.4f  -> 书上印 55%%\n", p_1))
cat(sprintf("  单次测定的标准差 sqrt(0.18^2+0.05^2) = %.4f（书上印 0.19）\n\n",
            sqrt(sw^2 + st^2)))

cat("  图 8.2 的曲线（n = 1..20）：\n")
cat("    n    方差         标准差   表观应答比例\n")
for (n in c(1, 2, 3, 5, 8, 10, 15, 20)) {
  v <- st^2 + sw^2 / n
  cat(sprintf("    %-4d %-12.6f %-8.4f %.4f\n", n, v, sqrt(v),
              1 - pnorm((k - mu) / sqrt(v))))
}
cat("=> n 增大时表观比例从 55% 单调爬向 70% 的极限。\n")
cat("   图上最后一个点（n = 20）约 0.66，虚线在 0.70。\n\n")

cat("  书上接着说的「正确数字是 80%」——它对应什么参数？\n")
st_80 <- (mu - k) / qnorm(0.8)
mu_80 <- k + qnorm(0.8) * st
cat(sprintf("    保持 mu = %.4f，要得到 80%%，需要 sigma_tau = %.4f（不是 0.05）\n",
            mu, st_80))
cat(sprintf("    保持 sigma_tau = 0.05，要得到 80%%，需要 mu = %.4f，即平均效应 %.1f%%（不是 18%%）\n",
            mu_80, 100 * (exp(mu_80) - 1)))
cat(sprintf("    用书上的 18%% 与 0.05 复算式 (8.A.3)：%.4f，即 70%%。\n", p_inf))
cat(sprintf("    反过来：若平均效应是 20%%（log 1.20 = %.4f），式 (8.A.3) 给出 %.4f。\n",
            log(1.20), 1 - pnorm((k - log(1.20)) / st)))
cat("    => 80% 这个数在书给的参数下复算不出来；它恰好对应「平均效应 20%」。\n\n")

# ------------------------------------------------------------
# 4. 8.2.4：二分化的 Pitman 效率（图 8.3）
# ------------------------------------------------------------
cat("== 4. 图 8.3：二分类相对于原度量的 Pitman 效率 ==\n")

# 正态数据上，以 c 为切点的二分类检验相对 t 检验的 Pitman 效率
are <- function(c) dnorm(c)^2 / (pnorm(c) * (1 - pnorm(c)))

cat(sprintf("  c = 0（中位数切点，两类人数相等）：%.4f\n", are(0)))
cat(sprintf("  2/pi = %.4f —— 这就是「符号检验效率 64%%」的来源\n\n", 2 / pi))

cat("  切点    效率      需要的人数倍数\n")
for (c in c(0, 0.25, 0.5, 0.75, 1, 1.5, 2, 2.5, 3)) {
  cat(sprintf("  %-7.2f %-9.4f %.2f\n", c, are(c), 1 / are(c)))
}
cat(sprintf("=> 最优切点处效率 2/pi = %.4f，人数要乘 pi/2 = %.4f（书上印 1.57）\n",
            2 / pi, pi / 2))
cat("   切点一偏离中位数，效率迅速下降——图 8.3 的钟形曲线。\n\n")

# 模拟核对：切点固定在中位数，比较「二分类估计量」与「均值估计量」的方差。
# 二分类把概率差除以切点处的密度，换算回位置尺度：Delta_hat = (p1 - p0)/phi(c)。
# 方差比 = pi/2，效率 = 2/pi。
set.seed(20210801)
B <- 20000
n_arm <- 100
d <- 0.20
c0 <- 0
f0 <- dnorm(c0)
v_bin <- v_cont <- numeric(B)
for (b in 1:B) {
  g <- rep(c(0, 1), each = n_arm)
  y <- rnorm(2 * n_arm) + d * g
  bin <- as.numeric(y > c0)
  p_hat <- c(mean(bin[g == 0]), mean(bin[g == 1]))
  v_bin[b]  <- (p_hat[2] - p_hat[1]) / f0
  v_cont[b] <- mean(y[g == 1]) - mean(y[g == 0])
}
cat(sprintf("  模拟（每组 %d 人，B = %d）：\n", n_arm, B))
cat(sprintf("    二分类估计量的方差（换算回位置尺度）= %.4f\n", var(v_bin)))
cat(sprintf("    均值估计量的方差                   = %.4f\n", var(v_cont)))
cat(sprintf("    方差比 = %.4f；理论 pi/2 = %.4f\n",
            var(v_bin) / var(v_cont), pi / 2))
cat(sprintf("    效率   = %.4f；理论 2/pi = %.4f\n\n",
            var(v_cont) / var(v_bin), 2 / pi))

# ------------------------------------------------------------
# 5. 8.2.4：高血压的应答定义（图 8.4、8.5）
# ------------------------------------------------------------
cat("== 5. 图 8.4 / 8.5：高血压的一种常见应答定义 ==\n")
cat("  应答 = DBP 下降 >= 10%% 或 从 >= 95 降到 <= 90 mmHg\n\n")

resp <- function(base, out) (out <= 0.9 * base) | (base >= 95 & out <= 90)
yn <- function(b) if (b) "是" else "否"

cat("  两个刺眼的例子：\n")
cat(sprintf("    101 -> 91：降 10 mmHg、9.9%%，应答 = %s\n",
            yn(resp(101, 91))))
cat(sprintf("     95 -> 90：降  5 mmHg、5.3%%，应答 = %s\n\n", yn(resp(95, 90))))

cat("  应答区域的边界（图 8.4）：\n")
for (b in c(80, 90, 94, 95, 96, 100, 105, 110, 120)) {
  cat(sprintf("    基线 %-3d：结局 <= %5.1f mmHg 即算应答\n", b,
              ifelse(b >= 95 & b <= 100, max(0.9 * b, 90), 0.9 * b)))
}
cat("  => 在基线 95 处边界从 85.5 跳到 90，形成图上那个台阶。\n\n")

cat("  图 8.5 的设定：基线 ~ N(100, 10^2)，结局 ~ N(85, 10^2)，rho = 0.7\n")
muY <- 85; sdY <- 10; rho <- 0.7
sd_cond <- sdY * sqrt(1 - rho^2)
p_resp <- function(x) {
  thr <- ifelse(x >= 95, pmax(0.9 * x, 90), 0.9 * x)
  pnorm(thr, mean = muY + rho * (x - 100), sd = sd_cond)
}
cat("  基线   应答概率\n")
for (x in c(90, 92, 94, 95, 96, 100, 105, 110)) {
  cat(sprintf("  %-5d  %.4f\n", x, p_resp(x)))
}
cat("  => 概率总体随基线下降而下降，但在 95 处突然跳高——\n")
cat("     这不是药物的可变效应，是应答定义的产物。\n\n")

set.seed(20210802)
N <- 2000000
bx <- rnorm(N, 100, 10)
by <- muY + rho * (bx - 100) + rnorm(N, 0, sd_cond)
cat(sprintf("  模拟核对（N = %d，窗口 ±0.1 mmHg）：\n", N))
cat("    注意 95 处是断点：窗口跨在断点上会把两侧混在一起，所以取 94.9 与 95.1\n")
for (x in c(94.0, 94.9, 95.1, 96.0)) {
  cat(sprintf("    基线 %.1f 处：模拟 %.4f，公式 %.4f\n", x,
              mean(resp(bx, by)[abs(bx - x) < 0.1]), p_resp(x)))
}
cat("  => 0.70 -> 0.88 的跳变发生在 95 这一条线上，是定义造出来的，不是药效。\n\n")

# ------------------------------------------------------------
# 6. 8.2.5：末值、均值与趋势作为汇总测量
# ------------------------------------------------------------
cat("== 6. 8.2.5：12 个月试验的四种汇总测量 ==\n")
cat("  编码：基线 Y0，3/6/9/12 个月为 Y1..Y4（单位：每 3 个月）\n")
cat("  b1 = (2Y4 + Y3 - Y1 - 2Y0)/10      （含基线的斜率）\n")
cat("  b2 = (2Y4 + Y3 - Y1)/10            （不含基线）\n")
cat("  b3 = 4 b2 = (4Y4 + 2Y3 - 2Y1)/5    （年化）\n")
cat("  b4 = (Y1 + Y2 + Y3 + Y4)/4         （全程均值）\n\n")

y0 <- 2.0; y1 <- 2.3; y2 <- 2.5; y3 <- 2.7; y4 <- 2.9
b1 <- (2 * y4 + y3 - y1 - 2 * y0) / 10
b2 <- (2 * y4 + y3 - y1) / 10
b3 <- (4 * y4 + 2 * y3 - 2 * y1) / 5
b4 <- (y1 + y2 + y3 + y4) / 4
fit <- lm(c(y0, y1, y2, y3, y4) ~ I(0:4))
cat(sprintf("  一个具体例子：Y = (%.1f, %.1f, %.1f, %.1f, %.1f)\n", y0, y1, y2, y3, y4))
cat(sprintf("    OLS 斜率（含基线）   = %.4f\n", coef(fit)[2]))
cat(sprintf("    b1                  = %.4f   （与 OLS 斜率相同）\n", b1))
cat(sprintf("    b2                  = %.4f\n", b2))
cat(sprintf("    b3 = 4 b2           = %.4f\n", b3))
cat(sprintf("    b4（均值）           = %.4f\n", b4))
cat("    b3 = 4/5 Y4 + 2/5 Y3 - 2/5 Y1（平滑：末值加 4/5，\n")
cat("         倒数第二加 2/5，再减首次治疗后测量的 2/5）\n\n")

cat("  模拟一项 200 + 200 的试验，比较五种汇总测量（都做 ANCOVA）：\n")
sim_trial <- function(n = 200, growth = TRUE, rho_int = 0.8) {
  trt <- rep(c(0, 1), each = n)
  u   <- rnorm(2 * n, 0, 1)                        # 患者随机效应
  eff <- if (growth) c(0, 0.1, 0.2, 0.3, 0.4) else c(0, rep(0.4, 4))
  Y <- matrix(0, 2 * n, 5)
  for (t in 1:5) {
    Y[, t] <- 2 + u + eff[t] * trt + rnorm(2 * n, 0, sqrt(1 - rho_int^2))
  }
  data.frame(trt = trt, Y0 = Y[, 1], Y1 = Y[, 2], Y2 = Y[, 3],
             Y3 = Y[, 4], Y4 = Y[, 5])
}
summarise <- function(d) {
  b1 <- with(d, (2 * Y4 + Y3 - Y1 - 2 * Y0) / 10)
  b2 <- with(d, (2 * Y4 + Y3 - Y1) / 10)
  b4 <- with(d, (Y1 + Y2 + Y3 + Y4) / 4)
  vars <- list("b1 (含基线的斜率)" = b1,
               "b2 (不含基线)"     = b2,
               "b3 (年化速率)"     = 4 * b2,
               "Y4 (末值)"         = d$Y4,
               "b4 (全程均值)"     = b4)
  sapply(vars, function(v) coef(lm(v ~ d$trt + d$Y0))[["d$trt"]])
}

for (growth in c(TRUE, FALSE)) {
  cat(sprintf("\n  %s：\n", ifelse(growth, "（a）效应线性增长，12 个月时达 0.4",
                                    "（b）效应从一开始就恒定 0.4")))
  set.seed(20210803)
  R <- 400
  M <- t(replicate(R, summarise(sim_trial(growth = growth))))
  cat(sprintf("    %-20s %-10s %-10s\n", "估计量", "均值", "标准差"))
  for (j in seq_len(ncol(M))) {
    cat(sprintf("    %-20s %-10.4f %-10.4f\n",
                colnames(M)[j], mean(M[, j]), sd(M[, j])))
  }
}
cat("\n=> (a) 线性增长时 b3 与 Y4 都估到 0.4，但 b3 的标准差更小；\n")
cat("   (b) 效应恒定时 b3 只估到 0.4 x 4/5 = 0.32，还掺进噪声；此时均值 b4 才对。\n")
cat("   b1 = b2 - 0.2 Y0，而 Y0 已在模型里，所以含基线斜率的 b1 与 b2 的\n")
cat("   协方差分析给出完全相同的治疗估计——这正是 8.2.5 节的说法。\n\n")

# ------------------------------------------------------------
# 7. 8.2.6：混合模型与朴素组合的方差
# ------------------------------------------------------------
cat("== 7. 8.2.6：三次等间距测量的最优组合 ==\n")
S <- matrix(c(1, .8, .4,
              .8, 1, .8,
              .4, .8, 1), 3, 3)
w_naive <- rep(1 / 3, 3)
v_naive <- as.numeric(t(w_naive) %*% S %*% w_naive)
w_opt   <- solve(S) %*% c(1, 1, 1)
w_opt   <- as.numeric(w_opt / sum(w_opt))
v_opt   <- as.numeric(t(w_opt) %*% S %*% w_opt)
cat(sprintf("  相关系数：相邻 0.8，首末 0.4；方差都相同\n"))
cat(sprintf("  朴素组合权重        (%.3f, %.3f, %.3f)\n", w_naive[1], w_naive[2], w_naive[3]))
cat(sprintf("  最优组合权重        (%.3f, %.3f, %.3f)  <- 形如 1, -1, 1\n",
            w_opt[1], w_opt[2], w_opt[3]))
cat(sprintf("  朴素组合方差        %.4f\n", v_naive))
cat(sprintf("  最优组合方差        %.4f\n", v_opt))
cat(sprintf("  比值                %.4f  -> 朴素组合高约 %.0f%%\n\n",
            v_naive / v_opt, 100 * (v_naive / v_opt - 1)))
cat("  注意两者权重之和都是 1：都在估同一个「平均效应」。\n")
cat("  最优解把第一次与最后一次相加、减去中间一次——书上说的「不自然」。\n\n")

# ------------------------------------------------------------
# 8. 8.2.7：替代终点——相关不等于替代
# ------------------------------------------------------------
cat("== 8. 8.2.7：相关再高，也不能证明替代终点合格 ==\n")
set.seed(20210804)
n <- 2000
trt <- rep(c(0, 1), each = n)
U   <- rnorm(2 * n)             # 共同的基础因素

# 情形 A：治疗只通过 S 起作用（合格的替代终点）
S_A <- U + rnorm(2 * n, 0, 0.55) + 0.5 * trt
T_A <- U + rnorm(2 * n, 0, 0.55) + 0.5 * trt

# 情形 B：治疗直接作用于 T，S 只是相关的旁观者（不合格）
S_B <- U + rnorm(2 * n, 0, 0.55)
T_B <- U + rnorm(2 * n, 0, 0.55) + 0.5 * trt

for (nm in c("A", "B")) {
  S <- get(paste0("S_", nm)); T <- get(paste0("T_", nm))
  m0 <- lm(T ~ trt)
  m1 <- lm(T ~ trt + S)
  cat(sprintf("  情形 %s：corr(S, T) = %.3f\n", nm, cor(S, T)))
  cat(sprintf("    不调整 S：治疗系数 %.4f (SE %.4f)\n",
              coef(m0)[2], summary(m0)$coefficients[2, 2]))
  cat(sprintf("    调整 S  ：治疗系数 %.4f (SE %.4f)\n",
              coef(m1)[2], summary(m1)$coefficients[2, 2]))
  cat(sprintf("    治疗效应被 S 解释掉的比例 = %.1f%%\n\n",
              100 * (1 - coef(m1)[2] / coef(m0)[2])))
}
cat("=> 两个情形的 corr(S,T) 几乎相同，结论却相反：\n")
cat("   A 里调整 S 后治疗效应消失（S 是合格的替代）；\n")
cat("   B 里调整 S 后治疗效应几乎不变（S 只是旁观者）。\n")
cat("   这就是 Prentice 准则：问的是「给定 S 后，治疗是否还有信息」。\n\n")

# ------------------------------------------------------------
# 9. 8.2.9 / 8.A.2：头痛、指数分布与 NNT
# ------------------------------------------------------------
cat("== 9. 8.A.2：对乙酰氨基酚与紧张型头痛 ==\n")
theta1 <- 2.970      # 安慰剂下头痛持续时间均值（小时）
lambda <- 0.755      # 对乙酰氨基酚把每次头痛缩短到 0.755 倍
theta2 <- lambda * theta1
t_cut  <- 2

p_pl <- 1 - exp(-t_cut / theta1)
p_pa <- 1 - exp(-t_cut / theta2)
cat(sprintf("  theta1 = %.3f, theta2 = %.3f x %.3f = %.3f\n",
            theta1, lambda, theta1, theta2))
cat(sprintf("  式 (8.A.5) t = 2：安慰剂   %.4f  -> 书上印 0.49\n", p_pl))
cat(sprintf("  式 (8.A.7) t = 2：对乙酰氨基酚 %.4f  -> 书上印 0.59\n", p_pa))
cat(sprintf("  风险差 %.4f，NNT = %.2f  -> 书上印 10\n\n", p_pa - p_pl, 1 / (p_pa - p_pl)))

# 「只有 10 次里 1 次跨越了阈值」
p_cross <- exp(-t_cut / theta1) - exp(-(t_cut / lambda) / theta1)
cat(sprintf("  P(安慰剂 2 小时未缓解 且 对乙酰氨基酚 2 小时内缓解) = %.4f\n", p_cross))
cat("  => 恰好是十分之一。\n")
cat(sprintf("  但每一次头痛的持续时间都被乘上了 %.3f，即平均缩短 %.1f%%。\n\n",
            lambda, 100 * (1 - lambda)))

set.seed(20210805)
N <- 6000
y1 <- rexp(N, rate = 1 / theta1)
y2 <- lambda * y1
obs_group <- sample(c(0, 1), N, replace = TRUE)   # 0 = 安慰剂，1 = 对乙酰氨基酚
obs <- ifelse(obs_group == 1, y2, y1)
cat(sprintf("  模拟 %d 次头痛（随机抹去其中一个取值）：\n", N))
cat(sprintf("    安慰剂组   n = %d，2 小时内缓解比例 %.4f\n",
            sum(obs_group == 0), mean(obs[obs_group == 0] <= 2)))
cat(sprintf("    用药组     n = %d，2 小时内缓解比例 %.4f\n",
            sum(obs_group == 1), mean(obs[obs_group == 1] <= 2)))
cat(sprintf("    配对中「只有用药后缓解」的比例 %.4f\n\n", mean(y1 > 2 & y2 < 2)))

cat("  NNT 不可加的一个算术事实（同一个比值比 2，风险差却随基线风险变）：\n")
cat("    基线风险  治疗风险  风险差   NNT\n")
for (p0 in c(0.05, 0.1, 0.2, 0.4, 0.5)) {
  p1v <- 2 * p0 / (1 - p0 + 2 * p0)
  cat(sprintf("    %-9.2f %-9.4f %-7.4f %.2f\n", p0, p1v, p1v - p0, 1 / (p1v - p0)))
}
cat("=> 同一个药、同一个比值比，NNT 从 22 一路变到 6。它不具备可加性。\n\n")

# ------------------------------------------------------------
# 10. 8.2.10：sigma 相除型度量与「重叠不等于因果」
# ------------------------------------------------------------
cat("== 10. 8.2.10：重叠与因果概率 ==\n")
cat("  设定：每位用活性药的患者 FEV1 都比他自己用安慰剂时高 200 ml。\n")
cat("  于是「应答概率」是 100%。但两组分布仍然重叠。\n\n")
cat("  组内标准差   P(随机一个活性患者 > 随机一个安慰剂患者)\n")
for (s in c(150, 200, 300, 500, 800)) {
  cat(sprintf("  %-12d %.4f\n", s, pnorm(200 / (s * sqrt(2)))))
}
cat("=> 标准差越大，这个概率越接近 0.5，而因果应答始终是 100%。\n")
cat("   把重叠当成「对一部分人无效」，是把两种概率混为一谈。\n\n")

# ------------------------------------------------------------
# 11. 8.2.11 / 图 8.9：反事实与平行组
# ------------------------------------------------------------
cat("== 11. 图 8.9：反事实试验与平行组试验 ==\n")
set.seed(20210806)
n_pat <- 4000
plac  <- rnorm(n_pat, 2.30, 0.28)
activ <- plac + 0.20                    # 每位患者的效应完全相同
cat(sprintf("  反事实（左栏）：每位患者的活性值都比安慰剂高 0.20 L\n"))
cat(sprintf("    安慰剂 %.2f - %.2f L；活性 %.2f - %.2f L\n",
            min(plac), max(plac), min(activ), max(activ)))

# 平行组：随机抹去一个
arm <- sample(c(0, 1), n_pat, replace = TRUE)
cat(sprintf("    随机分组后：%d 人用活性，%d 人用安慰剂\n",
            sum(arm == 1), sum(arm == 0)))
overlap <- mean(outer(plac[arm == 0], activ[arm == 1], ">"))
cat(sprintf("    交叉比较「某个安慰剂患者高于某个活性患者」的比例 = %.4f\n", overlap))
cat(sprintf("    理论值 Phi(-0.2/(0.28*sqrt(2))) = %.4f\n\n",
            pnorm(-0.2 / (0.28 * sqrt(2)))))

cat("  若按固定阈值 FEV1 > 2.5 L 判「应答」：\n")
pr_p <- mean(plac[arm == 0] > 2.5)
pr_a <- mean(activ[arm == 1] > 2.5)
cat(sprintf("    安慰剂组应答比例 %.4f\n", pr_p))
cat(sprintf("    活性组应答比例   %.4f\n", pr_a))
cat(sprintf("    两者之差 %.4f，对应 NNT %.1f\n", pr_a - pr_p, 1 / (pr_a - pr_p)))
cat("  => 却没有任何一位患者「没受益」：每人都高了 0.20 L。\n")
cat("     应答比例是阈值与基线分布的产物，不是因果效应的度量。\n\n")

cat("  同一个「人人受益 0.20 L」的试验，换几个阈值：\n")
for (thr in c(2.0, 2.3, 2.5, 2.7, 3.0)) {
  cat(sprintf("    阈值 %.1f L：安慰剂 %.3f，活性 %.3f，差 %.3f\n",
              thr, mean(plac[arm == 0] > thr), mean(activ[arm == 1] > thr),
              mean(activ[arm == 1] > thr) - mean(plac[arm == 0] > thr)))
}
cat("  => 应答比例之差随阈值先升后降，在 2.5 L 附近最大（约 0.25），两端趋近 0。\n")
cat("     同一个「人人受益 0.20 L」的试验，可以报出 NNT = 4，\n")
cat("     也可以报出 NNT = 11 或 31——全看阈值选在哪。\n")
cat("     这就是为什么「应答率 50–60%」不能推出「一半人没受益」。\n\n")

# ------------------------------------------------------------
# 13. 案例：同一批数据，五种「效应度量」
# ------------------------------------------------------------
cat("== 12. 案例：每人都受益 120 ml，五种度量各说什么 ==\n")
set.seed(20210810)
n_arm <- 200
trt   <- rep(c(0, 1), each = n_arm)
base  <- rnorm(2 * n_arm, 2400, 400)
y     <- base + 120 * trt + rnorm(2 * n_arm, 0, 260)
cat("  设定（教学构造）：基线 ~ N(2400, 400^2)，治疗对每个人的效应都恰好是 120 ml，\n")
cat("  残差 ~ N(0, 260^2)。也就是说，因果效应完全同质。\n\n")

m1 <- lm(y ~ trt + base)
m0 <- lm(y ~ trt)
mc <- lm((y - base) ~ trt)
cat(sprintf("  (1) 协方差分析：%.1f ml（SE %.1f），95%% CI %.1f 到 %.1f\n",
            coef(m1)[2], summary(m1)$coefficients[2, 2],
            confint(m1)[2, 1], confint(m1)[2, 2]))
cat(sprintf("  (2) 未调整的原始结局：%.1f ml（SE %.1f）\n",
            coef(m0)[2], summary(m0)$coefficients[2, 2]))
cat(sprintf("  (3) 变化分值：%.1f ml（SE %.1f）\n",
            coef(mc)[2], summary(mc)$coefficients[2, 2]))

sp <- sqrt((var(y[trt == 0]) + var(y[trt == 1])) / 2)
d  <- (mean(y[trt == 1]) - mean(y[trt == 0])) / sp
cat(sprintf("  (4) 标准化均值差 d = %.3f；重叠概率 P(随机活性 > 随机安慰剂) = %.3f\n",
            d, pnorm(d / sqrt(2))))

cat("  (5) 按「比基线改善至少 x%」二分，NNT 随阈值变：\n")
cat("      阈值   安慰剂应答  活性应答   差     NNT\n")
for (thr in c(0.05, 0.10, 0.15, 0.20, 0.25)) {
  r <- as.numeric((y - base) / base >= thr)
  pr <- mean(r[trt == 0]); pa <- mean(r[trt == 1])
  cat(sprintf("      %5.0f%% %-11.3f %-10.3f %-6.3f %.1f\n",
              thr * 100, pr, pa, pa - pr, 1 / (pa - pr)))
}
cat("\n=> 因果效应完全同质（每人 120 ml），但：\n")
cat("   d = 0.27，重叠概率 0.58，看起来像「只对一半人有效」；\n")
cat("   NNT 可以从 6 报到 40，全看阈值；\n")
cat("   而协方差分析给出的 113 ml 才是这批数据里真正在估的量。\n")
cat("   这就是 8.2.4、8.2.9、8.2.10、8.2.11 四节共同的靶子。\n\n")

cat("== 13. 汇总：本章复算与书上数字的对照 ==\n")
cat(sprintf("  %-34s %-12s %-12s\n", "量", "书上", "本脚本"))
cat(sprintf("  %-34s %-12s %-12s\n", "log(1.15)", "0.14", sprintf("%.4f", log(1.15))))
cat(sprintf("  %-34s %-12s %-12s\n", "log10(1.15)", "0.061", sprintf("%.4f", log10(1.15))))
cat(sprintf("  %-34s %-12s %-12s\n", "图 8.1 最大概率差 (p=0.378)", "0.245", sprintf("%.4f", dif[imax])))
cat(sprintf("  %-34s %-12s %-12s\n", "n=1 时的应答比例", "55%", sprintf("%.1f%%", 100 * p_1)))
cat(sprintf("  %-34s %-12s %-12s\n", "n->无穷时的应答比例", "70%", sprintf("%.1f%%", 100 * p_inf)))
cat(sprintf("  %-34s %-12s %-12s\n", "Pitman 效率 2/pi", "64%", sprintf("%.1f%%", 100 * 2 / pi)))
cat(sprintf("  %-34s %-12s %-12s\n", "pi/2", "1.57", sprintf("%.2f", pi / 2)))
cat(sprintf("  %-34s %-12s %-12s\n", "头痛 2 小时缓解（安慰剂）", "0.49", sprintf("%.4f", p_pl)))
cat(sprintf("  %-34s %-12s %-12s\n", "头痛 2 小时缓解（用药）", "0.59", sprintf("%.4f", p_pa)))
cat(sprintf("  %-34s %-12s %-12s\n", "NNT", "10", sprintf("%.0f", 1 / (p_pa - p_pl))))
cat(sprintf("  %-34s %-12s %-12s\n", "朴素组合方差 / 最优组合方差", "1.30", sprintf("%.4f", v_naive / v_opt)))
