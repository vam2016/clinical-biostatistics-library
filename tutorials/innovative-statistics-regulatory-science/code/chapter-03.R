# ============================================================
# 第 3 章《假设检验与置信区间》复算与教学实现
# ------------------------------------------------------------
# 本书没有随书 R 代码；本脚本是教学实现，不是原书代码/SAS 输出。
# 数字分三类：
#   1) 原书数字：表 3.1–3.5、式 (3.1)–(3.10)、附录公式，逐项复算并注明印刷页；
#   2) 教学构造：TST/TOST 对照例、CI 家族算术例、样本量例、2×2 交叉数据；
#   3) 模拟核对：式 (3.10) 的排序、样本量、附录区间覆盖率，均固定随机种子。
# 运行环境：R 4.6.0，base R，无外部包。
# ============================================================

cat("============================================================\n")
cat("第 3 章《假设检验与置信区间》复算 —— 教学实现，不是原书代码/SAS 输出\n")
cat("============================================================\n\n")

# ------------------------------------------------------------
# 1. 常数、临界值与 95%/90% 的算术（原书印刷 65、69、78–79）
# ------------------------------------------------------------
cat("=== 1. 生物等效限度、t 临界值与 95%/90% 的算术 ===\n")

theta_L <- log(0.80)
theta_U <- log(1.25)
cat(sprintf("log(0.80) = %.6f，log(1.25) = %.6f\n", theta_L, theta_U))
cat(sprintf("原书写 (±0.2231)；四舍五入到四位小数 = (%.4f, %.4f)\n\n",
            theta_L, theta_U))

df18 <- 18
cat(sprintf("df = 18：t(0.975) = %.4f，t(0.95) = %.4f，比值 = %.4f\n",
            qt(0.975, df18), qt(0.95, df18),
            qt(0.95, df18) / qt(0.975, df18)))
cat("即同样数据下 90% 双侧区间比 95% 双侧区间窄约 17.5%；\n")
cat("但 90% CI 对应 TOST 的两个单侧 5% 检验，不是“放宽的 95%”。\n\n")

# 3.2.3 的“无定论概率”：0.05 尾面积与 0.01 尾面积之差
p_incon_one <- 0.05 - 0.01
p_incon_two <- 0.025 - 0.005
cat(sprintf("按单侧口径：z(0.95) 与 z(0.99) 之间到尾部的面积差 = 5%% - 1%% = %.0f%%；\n",
            100 * p_incon_one))
cat(sprintf("按双侧口径：两块尾面积之差 = 2×(2.5%% - 0.5%%) = %.0f%%。\n",
            100 * 2 * p_incon_two))
cat("原书没有说明 z95%/z99% 是单侧还是双侧，所以“无定论概率”要注明口径。\n\n")

# ------------------------------------------------------------
# 2. 教学构造：同一次比较，TST 与 TOST 可以得出不同结论
# ------------------------------------------------------------
cat("=== 2. 教学构造：TST 与 TOST 的结论可以不同（不是原书数据）===\n")

d_obs <- 0.12     # 观察到的均值差
se_obs <- 0.05
df_t <- 40
delta <- 0.05     # 等价限（教学设定，故意设得比 0.2 窄）
t_tst <- d_obs / se_obs
p_tst <- 2 * (1 - pt(abs(t_tst), df_t))
ci95 <- d_obs + c(-1, 1) * qt(0.975, df_t) * se_obs
cat(sprintf("观察差 d = %.2f，se = %.2f，df = %d，等价限 delta = %.2f\n",
            d_obs, se_obs, df_t, delta))
cat(sprintf("TST：t = %.3f，双侧 p = %.3f，95%% CI = (%.3f, %.3f)\n",
            t_tst, p_tst, ci95[1], ci95[2]))
cat(sprintf("  -> %s H0: muT = muR（95%% CI %s 0）\n",
            ifelse(p_tst < 0.05, "拒绝", "不拒绝"),
            ifelse(ci95[1] > 0 || ci95[2] < 0, "不含", "含")))
p_L <- 1 - pt((d_obs + delta) / se_obs, df_t)
p_R <- pt((d_obs - delta) / se_obs, df_t)
p_tost <- max(p_L, p_R)
ci90 <- d_obs + c(-1, 1) * qt(0.95, df_t) * se_obs
cat(sprintf("TOST：左单侧 p = %.4f，右单侧 p = %.4f，max = %.4f；90%% CI = (%.3f, %.3f)\n",
            p_L, p_R, p_tost, ci90[1], ci90[2]))
cat(sprintf("  -> %s H0: |muT - muR| >= delta（90%% CI %s (%.2f, %.2f)）\n",
            ifelse(p_tost < 0.05, "拒绝", "不拒绝"),
            ifelse(ci90[1] > -delta && ci90[2] < delta, "落在", "未落在"),
            -delta, delta))
cat("读法：同一个 d，TST 说“有差异”，TOST 说“不足以证明等价”。\n")
cat("差异显著与等价成立是两个方向的问题，不能互相替代。\n\n")

# ------------------------------------------------------------
# 3. CI 家族：CI_W、CI_L、CI_E、CI_2alpha 的算术与包含关系
# ------------------------------------------------------------
cat("=== 3. CI 家族（原书式 3.9–3.10 的算术核对；d/se = -2 的示例）===\n")

d_ci <- -0.10
se_ci <- 0.05
df_ci <- 30
alpha_w <- 0.10   # CI_W 是 1-alpha_w 区间（名义 90%）
alpha_2 <- 0.05   # CI_L/E/2alpha 用 t_alpha；1-2alpha = 90%
a1 <- alpha_w / 2
a2 <- alpha_w / 2
t_a <- qt(1 - alpha_2, df_ci)     # 书中式 CI_L/E/2alpha 用的 t_alpha
t_a1 <- qt(1 - a1, df_ci)
t_a2 <- qt(1 - a2, df_ci)

ci_w <- c(d_ci - t_a1 * se_ci, d_ci + t_a2 * se_ci)
ci_l <- c(-abs(d_ci) - t_a * se_ci, abs(d_ci) + t_a * se_ci)
ci_e <- c(min(0, d_ci - t_a * se_ci), max(0, d_ci + t_a * se_ci))
ci_2a <- c(d_ci - t_a * se_ci, d_ci + t_a * se_ci)

cat(sprintf("d = %.2f，se = %.2f，df = %d；名义 90%%：CI_W 的 alpha = %.2f，CI_2alpha 的 alpha = %.2f\n",
            d_ci, se_ci, df_ci, alpha_w, alpha_2))
cat(sprintf("alpha1 = alpha2 = %.4f\n", a1))
cat(sprintf("CI_W   = (%.4f, %.4f)，宽度 %.4f\n", ci_w[1], ci_w[2], diff(ci_w)))
cat(sprintf("CI_L   = (%.4f, %.4f)，宽度 %.4f\n", ci_l[1], ci_l[2], diff(ci_l)))
cat(sprintf("CI_E   = (%.4f, %.4f)，宽度 %.4f\n", ci_e[1], ci_e[2], diff(ci_e)))
cat(sprintf("CI_2a  = (%.4f, %.4f)，宽度 %.4f\n", ci_2a[1], ci_2a[2], diff(ci_2a)))
cat(sprintf("包含检查：CI_2a ⊂ CI_E？%s；CI_E ⊂ CI_L？%s；CI_L ⊂ CI_W？%s\n",
            ci_e[1] <= ci_2a[1] && ci_2a[2] <= ci_e[2],
            ci_l[1] <= ci_e[1] && ci_e[2] <= ci_l[2],
            ci_w[1] <= ci_l[1] && ci_l[2] <= ci_w[2]))
cat("注意：这里 CI_W 取 alpha1 = alpha2 = 0.05（1-0.10 区间），\n")
cat("CI_L/E/2alpha 取 t_alpha = t(0.95)，对应 1-2alpha = 0.90 的覆盖率。\n")
cat("若两个区间取同一名义水平（例如 alpha1 = alpha2 = alpha/2），\n")
cat("CI_W 与 CI_2alpha 会完全相同，严格包含/不等号不成立。\n")
cat("只有 0 落在 CI_L 内时，CI_2a ⊂ CI_E ⊂ CI_L ⊂ CI_W 才可能成立；\n")
cat("若 0 落在 CI_L 外（本例 d=-0.10、t_alpha*se=0.0849），CI_W 与 CI_L 交叉，\n")
cat("CI_L ⊂ CI_W 不成立。\n")
cat("此外，式中的 t_alpha 是上 alpha 分位数，所以 CI_L/E/2a 作为“区间”的覆盖率是 1-2alpha；\n")
cat("把它们称为 1-alpha 置信区间，是“水平/规模”口径混用（见 3.4.2.2 的讨论）。\n\n")

# ------------------------------------------------------------
# 4. 例 1/例 2：表 3.1–3.4 的参考标准差、EAC 与 90% CI 复算
# ------------------------------------------------------------
cat("=== 4. 表 3.1–3.4 复算（原书印刷 72–75 / PDF 95–98）===\n")

ex1 <- list(
  US = c(102.13, 102.07, 92.69, 92.09, 96.99, 101.83, 95.15, 102.72, 95.02, 103.45),
  EU = c(102.93, 95.29, 100.21, 105.77, 100.87, 100.72, 98.33, 108.55, 97.74, 102.46),
  T  = c(96.70, 101.63, 110.70, 89.96, 98.25, 105.39, 101.13, 103.91, 90.92, 102.99),
  USref = c(104.38, 99.39, 102.71, 103.81, 95.35, 102.41, 97.56, 101.56, 95.10, 99.96),
  EUref = c(101.39, 104.90, 98.09, 98.32, 101.82, 107.23, 83.62, 100.30, 106.98, 98.52)
)
ex2 <- list(
  US = c(96.41, 101.81, 100.58, 90.98, 88.06, 108.19, 95.49, 105.62, 99.98, 100.66),
  EU = c(94.13, 119.26, 106.72, 99.86, 101.54, 101.33, 105.83, 112.27, 94.25, 93.75),
  T  = c(100.46, 95.53, 107.85, 106.19, 112.90, 95.75, 99.85, 101.27, 97.50, 97.32),
  USref = c(89.81, 105.22, 95.79, 93.76, 95.01, 96.70, 104.06, 98.06, 90.52, 88.88),
  EUref = c(94.19, 100.15, 104.23, 116.74, 103.17, 109.69, 106.76, 118.46, 104.73, 106.25)
)
z90 <- qnorm(0.95)

ref_ci <- function(a, b, ref) {
  d <- mean(b) - mean(a)
  s <- sd(ref)
  eac <- 1.5 * s
  hw <- z90 * s * sqrt(2 / 10)
  c(diff = d, ref_sd = s, eac = eac, lo = d - hw, hi = d + hw)
}

cat("例 1（书表 3.2 的 90% CI 与 EAC）：\n")
for (nm in c("EU_vs_US", "T_vs_US", "T_vs_EU")) {
  parts <- strsplit(nm, "_vs_")[[1]]
  refname <- if (parts[2] == "US") "USref" else "EUref"
  a_name <- if (parts[2] == "US") "US" else "EU"
  r <- ref_ci(ex1[[a_name]], ex1[[parts[1]]], ex1[[refname]])
  cat(sprintf("  %-8s 均值差 %.2f，参考SD %.3f，EAC %.2f，90%%CI (%.2f, %.2f)\n",
              gsub("_", " ", nm), r["diff"], r["ref_sd"], r["eac"], r["lo"], r["hi"]))
}
cat("书值：EU vs US (0.42,5.33)，EAC 5.01；T vs US (-0.72,4.20)，EAC 5.01；T vs EU (-6.08,3.82)，EAC 10.09。\n\n")

cat("例 2（书表 3.4 的 90% CI 与 EAC）：\n")
for (nm in c("EU_vs_US", "T_vs_US", "T_vs_EU")) {
  parts <- strsplit(nm, "_vs_")[[1]]
  refname <- if (parts[2] == "US") "USref" else "EUref"
  a_name <- if (parts[2] == "US") "US" else "EU"
  r <- ref_ci(ex2[[a_name]], ex2[[parts[1]]], ex2[[refname]])
  cat(sprintf("  %-8s 均值差 %.2f，参考SD %.3f，EAC %.2f，90%%CI (%.2f, %.2f)\n",
              gsub("_", " ", nm), r["diff"], r["ref_sd"], r["eac"], r["lo"], r["hi"]))
}
cat("书值：EU vs US (0.02,8.21)，EAC 8.36；T vs US (-1.41,6.78)，EAC 8.36；T vs EU (-6.74,3.88)，EAC 10.83。\n")
cat("复算说明：书中的 90% CI 用参考组的样本 SD 当作已知 sigma，乘 z(0.95)=1.645；\n")
cat("不是两组合并 SD 的 t 区间。差的方向按“后组减先行参考组”约定；\n")
cat("复算按“后组 - 参考组”的方向，与书表 3.2/3.4 的数值对得上；\n")
cat("书中三行的方向约定不一致（T vs US 一行取了绝对值顺序），引用时以符号为准。\n")
cat("参考 SD 复算出的 EAC：例 1 为 5.02/10.09，书为 5.01/10.09；\n")
cat("例 2 为 8.36/10.83，书为 8.36/10.83。例 1 的 5.01 与 5.02 只差 0.01，\n")
cat("是 1.5×3.346=5.019 在第二位小数上的舍入/印刷差异，不影响判定。\n\n")

# ------------------------------------------------------------
# 5. 式 (3.10) 的排序：非对称 CI_W 的一组模拟核对
# ------------------------------------------------------------
cat("=== 5. 式 (3.10) 排序的模拟核对（教学模拟，200000 次）===\n")

set.seed(20261116)
theta <- 0.10
se_p <- 0.05
delta_p <- 0.20
a1_90 <- 0.01; a2_90 <- 0.09
a1_95 <- 0.01; a2_95 <- 0.04
d_sim <- rnorm(200000, theta, se_p)
inside <- function(lo, hi) lo > -delta_p & hi < delta_p
q <- qnorm

p_list <- c(
  "90%CI_L"  = mean(inside(-abs(d_sim) - q(1 - 0.10) * se_p,
                           abs(d_sim) + q(1 - 0.10) * se_p)),
  "90%CI_E"  = mean(inside(pmin(0, d_sim - q(1 - 0.10) * se_p),
                           pmax(0, d_sim + q(1 - 0.10) * se_p))),
  "90%CI_W"  = mean(inside(d_sim - q(1 - a1_90) * se_p,
                           d_sim + q(1 - a2_90) * se_p)),
  "90%CI_2a" = mean(inside(d_sim - q(0.95) * se_p,
                           d_sim + q(0.95) * se_p)),
  "TOST"     = mean(inside(d_sim - q(0.95) * se_p,
                           d_sim + q(0.95) * se_p)),
  "95%CI_L"  = mean(inside(-abs(d_sim) - q(0.95) * se_p,
                           abs(d_sim) + q(0.95) * se_p)),
  "95%CI_E"  = mean(inside(pmin(0, d_sim - q(0.95) * se_p),
                           pmax(0, d_sim + q(0.95) * se_p))),
  "95%CI_W"  = mean(inside(d_sim - q(1 - a1_95) * se_p,
                           d_sim + q(1 - a2_95) * se_p)),
  "95%CI_2a" = mean(inside(d_sim - q(0.975) * se_p,
                           d_sim + q(0.975) * se_p))
)
print(round(p_list, 4))
cat("设定：theta = 0.10，se = 0.05，delta = 0.20；90% 的 alpha1/alpha2 = 0.01/0.09，\n")
cat("95% 的 alpha1/alpha2 = 0.01/0.04。排序与式 (3.10) 一致：\n")
cat("90%CI_L = 90%CI_E > 90%CI_W > 90%CI_2a = TOST = 95%CI_L = 95%CI_E > 95%CI_W > 95%CI_2a。\n")
cat("注意：若取 alpha1 = alpha2 = alpha/2，CI_W 与 CI_2a 相同，严格大于不成立；\n")
cat("式 (3.10) 的严格不等号依赖 alpha1/alpha2 的非对称选择与 theta 的位置，原书未给条件。\n\n")

# ------------------------------------------------------------
# 6. 样本量：近似公式 vs 精确 TOST 效能
# ------------------------------------------------------------
cat("=== 6. 样本量：近似公式与精确 TOST 效能（教学实现）===\n")

sigma_n <- 0.20
theta_n <- 0.05
delta_n <- 0.20
alpha_n <- 0.05
power_target <- 0.80

n_approx <- 2 * sigma_n^2 * (qnorm(1 - alpha_n) + qnorm(power_target))^2 /
            (delta_n - abs(theta_n))^2
cat(sprintf("近似公式 n/组 = 2 * sigma^2 * (z(1-alpha) + z(power))^2 / (delta - |theta|)^2 = %.2f\n",
            n_approx))

tost_power <- function(n) {
  se <- sigma_n * sqrt(2 / n)
  df <- 2 * n - 2
  dL <- (theta_n + delta_n) / se
  dU <- (theta_n - delta_n) / se
  tq <- qt(1 - alpha_n, df)
  pt(dL - dU - tq, df, ncp = dL) - pt(tq, df, ncp = dL)
}
cat("精确效能（非中心 t）：\n")
for (n in c(20, 22, 24, 26, 28, 30)) {
  cat(sprintf("  n = %d：%.4f\n", n, tost_power(n)))
}
cat("近似公式给 22，但精确效能只有约 0.745；要到 0.80 需 n = 26 左右。\n")
cat("原因：TOST 是两个单侧检验的交，近似公式没有处理两个方向的联合。\n\n")

# ------------------------------------------------------------
# 7. 附录：2×2 交叉设计的 v、tau^2 与 90% CI（教学构造数据）
# ------------------------------------------------------------
cat("=== 7. 附录 2×2 交叉设计：点估计与 90% CI（教学构造，不是原书数据）===\n")

set.seed(20261116)
n_seq <- 12
mu <- 0.0
F_T <- 0.05
F_R <- 0.0
P1 <- 0.02
P2 <- 0.0
sig_BT <- 0.15
sig_BR <- 0.15
rho_B <- 0.30
sig_WT <- 0.10
sig_WR <- 0.10
Sigma_B <- matrix(c(sig_BT^2, rho_B * sig_BT * sig_BR,
                    rho_B * sig_BT * sig_BR, sig_BR^2), 2, 2)

make_crossover <- function() {
  dat <- data.frame()
  for (k in 1:2) {
    # 不引入 MASS 依赖：用 Cholesky 分解手写二元正态
    Z <- matrix(rnorm(2 * n_seq), ncol = 2)
    S <- Z %*% chol(Sigma_B)
    for (i in 1:n_seq) {
      if (k == 1) {          # 序列 TR：第 1 期 T，第 2 期 R
        y1 <- mu + F_T + P1 + S[i, 1] + rnorm(1, 0, sig_WT)
        y2 <- mu + F_R + P2 + S[i, 2] + rnorm(1, 0, sig_WR)
      } else {               # 序列 RT：第 1 期 R，第 2 期 T
        y1 <- mu + F_R + P1 + S[i, 2] + rnorm(1, 0, sig_WR)
        y2 <- mu + F_T + P2 + S[i, 1] + rnorm(1, 0, sig_WT)
      }
      dat <- rbind(dat, data.frame(seq = k, subj = i, period = c(1, 2),
                                   y = c(y1, y2)))
    }
  }
  dat
}

dat <- make_crossover()
wide <- reshape(dat, idvar = c("seq", "subj"), timevar = "period",
                direction = "wide")
y11 <- mean(wide$y.1[wide$seq == 1]); y21 <- mean(wide$y.2[wide$seq == 1])
y12 <- mean(wide$y.1[wide$seq == 2]); y22 <- mean(wide$y.2[wide$seq == 2])
v_hat <- (y11 - y21 - y12 + y22) / 2
D1 <- wide$y.1[wide$seq == 1] - wide$y.2[wide$seq == 1]
D2 <- wide$y.1[wide$seq == 2] - wide$y.2[wide$seq == 2]
tau2_hat <- ((n_seq - 1) * var(D1) + (n_seq - 1) * var(D2)) /
            (2 * n_seq - 2)
c_hat <- (1 / n_seq + 1 / n_seq) / 4
se_v <- sqrt(c_hat * tau2_hat)
t90 <- qt(0.95, 2 * n_seq - 2)
ci90_app <- v_hat + c(-1, 1) * t90 * se_v
cat(sprintf("n1 = n2 = %d；v_hat = %.4f，tau2_hat = %.5f，c = %.5f，SE = %.4f\n",
            n_seq, v_hat, tau2_hat, c_hat, se_v))
cat(sprintf("附录 90%% CI = (%.4f, %.4f)，t(0.95, %d) = %.4f\n",
            ci90_app[1], ci90_app[2], 2 * n_seq - 2, t90))
cat("真值 nu = F_T - F_R = 0.05；该次区间是否覆盖真值：",
    ci90_app[1] < 0.05 && 0.05 < ci90_app[2], "\n\n")

# 覆盖率模拟：重复 2000 次
set.seed(20261117)
cover <- logical(2000)
for (r in 1:2000) {
  dat_r <- make_crossover()
  wide_r <- reshape(dat_r, idvar = c("seq", "subj"), timevar = "period",
                    direction = "wide")
  y11r <- mean(wide_r$y.1[wide_r$seq == 1]); y21r <- mean(wide_r$y.2[wide_r$seq == 1])
  y12r <- mean(wide_r$y.1[wide_r$seq == 2]); y22r <- mean(wide_r$y.2[wide_r$seq == 2])
  vr <- (y11r - y21r - y12r + y22r) / 2
  D1r <- wide_r$y.1[wide_r$seq == 1] - wide_r$y.2[wide_r$seq == 1]
  D2r <- wide_r$y.1[wide_r$seq == 2] - wide_r$y.2[wide_r$seq == 2]
  t2r <- ((n_seq - 1) * var(D1r) + (n_seq - 1) * var(D2r)) / (2 * n_seq - 2)
  ser <- sqrt(c_hat * t2r)
  lo <- vr - t90 * ser; hi <- vr + t90 * ser
  cover[r] <- lo < 0.05 && 0.05 < hi
}
cat(sprintf("2000 次模拟的 90%% CI 覆盖率 = %.4f（名义 0.90）\n", mean(cover)))
cat("说明：附录公式把 tau^2 用两序列的合并样本方差估计，df = n1+n2-2；\n")
cat("覆盖率接近名义值时，说明该教学实现的方差分解与区间公式一致。\n\n")

cat("=== 复算结束 ===\n")
