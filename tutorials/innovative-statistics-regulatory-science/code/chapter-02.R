# ============================================================
# 第 2 章《证据总体》复算与教学实现
# ------------------------------------------------------------
# 本书没有随书 R 代码；本脚本是教学实现，不是原书代码/SAS 输出。
# 所有数字分三类：
#   1) 原书数字：表 2.1–2.3、式 (2.1)–(2.6) 中的常量，逐项复算并注明印刷页；
#   2) 教学构造：ABE 例子、效能网格、加权指数例子，均明确标注；
#   3) 模拟核对：固定随机种子的平行设计 TOST 模拟，用于核对解析式。
# 运行环境：R 4.6.0，base R，无外部包。
# ============================================================

cat("============================================================\n")
cat("第 2 章《证据总体》复算 —— 教学实现，不是原书代码/SAS 输出\n")
cat("============================================================\n\n")

# ------------------------------------------------------------
# 1. ABE 限度的对数尺度与 p0（原书常量复算）
# ------------------------------------------------------------
cat("=== 1. ABE 对数限度与 p0（原书印刷 61、60 / PDF 84、83）===\n")

theta_L <- log(0.80)
theta_U <- log(1.25)
cat(sprintf("log(0.80)  = %.6f\n", theta_L))
cat(sprintf("log(1.25)  = %.6f\n", theta_U))
cat(sprintf("原书写作 (-0.2231, 0.2231)：四舍五入到四位小数 = (%.4f, %.4f)\n\n",
            theta_L, theta_U))

P_RR <- 0.90
p0 <- 0.80 * P_RR
cat(sprintf("R-R 研究 P_RR = %.0f%%；p0 = 80%% × P_RR = %.2f%%\n\n",
            100 * P_RR, 100 * p0))

cat("P_RR 从 80% 到 99% 时 p0 的取值（p0 = 0.8 × P_RR）：\n")
p_rr_grid <- seq(0.80, 0.99, by = 0.01)
for (v in p_rr_grid) {
  cat(sprintf("  P_RR = %.0f%% -> p0 = %.1f%%\n", 100 * v, 100 * 0.8 * v))
}
cat("\n")

# ------------------------------------------------------------
# 2. 表 2.3 的八种情形（原书印刷 57 / PDF 80）
# ------------------------------------------------------------
cat("=== 2. 表 2.3 八种情形与整体评估 ===\n")

# 逐行按原书表 2.3 的顺序转录（印刷 57 / PDF 80）
scenarios <- data.frame(
  analytical = c("Yes", "Yes", "Yes", "No",  "Yes", "No",  "No",  "No"),
  pkpd       = c("Yes", "Yes", "No",  "Yes", "No",  "Yes", "No",  "No"),
  clinical   = c("Yes", "No",  "Yes", "Yes", "No",  "No",  "Yes", "No"),
  stringsAsFactors = FALSE
)
n_fail <- (scenarios$analytical == "No") +
          (scenarios$pkpd == "No") +
          (scenarios$clinical == "No")

# 原书整体评估列：全通过 -> Yes；临床单域失败 -> No；
# 分析或 PK/PD 单域失败 -> *；两个及以上失败 -> No
overall <- c("Yes", "No", "*", "*", "No", "No", "No", "No")

cat(sprintf("%-3s %-11s %-8s %-9s %-8s\n",
            "No.", "Analytical", "PK/PD", "Clinical", "Overall"))
for (i in seq_len(nrow(scenarios))) {
  cat(sprintf("%-3d %-11s %-8s %-9s %-8s\n",
              n_fail[i], scenarios$analytical[i], scenarios$pkpd[i],
              scenarios$clinical[i], overall[i]))
}
cat("\n计数：Yes = ", sum(overall == "Yes"),
    "；No = ", sum(overall == "No"),
    "；* = ", sum(overall == "*"), "\n", sep = "")
cat("原书脚注：* Scientific rationale are necessarily provided.\n")
cat("注意：正文（PDF 80 末–81 首）说“任一相似性检验失败就拒绝”，\n")
cat("      与表中两行 *（分析或 PK/PD 单域失败、需科学论证）不一致。\n\n")

# ------------------------------------------------------------
# 3. 教学构造：ABE 90% CI 与 TOST（平行设计，对数尺度）
# ------------------------------------------------------------
cat("=== 3. 教学构造：ABE 90% CI 与 TOST（不是原书数据）===\n")

# 由变异系数换算对数尺度标准差（对数正态的精确关系）
sigma_from_cv <- function(cv) sqrt(log(1 + cv^2))

abe_case <- function(gmr, cv, n, label) {
  sigma <- sigma_from_cv(cv)
  se    <- sigma * sqrt(2 / n)          # 两组等样本、等方差
  df    <- 2 * n - 2
  diff  <- log(gmr)
  t90   <- qt(0.95, df)                 # 90% 双侧 CI 的临界值
  ci    <- exp(diff + c(-1, 1) * t90 * se)
  # TOST：两个单侧检验各用 5% 水平
  t_L <- (diff - theta_L) / se
  t_U <- (diff - theta_U) / se
  p_L <- 1 - pt(t_L, df)
  p_U <- pt(t_U, df)
  p_tost <- max(p_L, p_U)
  inside <- ci[1] > 0.80 && ci[2] < 1.25
  cat(sprintf("%s：GMR = %.2f，CV = %.0f%%，n/组 = %d，df = %d\n",
              label, gmr, 100 * cv, n, df))
  cat(sprintf("  sigma(log) = %.4f，SE(diff) = %.4f，t(0.95, df) = %.4f\n",
              sigma, se, t90))
  cat(sprintf("  90%% CI（均值比）= (%.3f, %.3f)；ABE 判定：%s\n",
              ci[1], ci[2], ifelse(inside, "通过", "不通过")))
  cat(sprintf("  TOST p 值：左 = %.4f，右 = %.4f，max = %.4f\n\n",
              p_L, p_U, p_tost))
  invisible(list(ci = ci, p = p_tost, inside = inside))
}

abe_case(1.05, 0.20, 30, "例 A（接近、变异小）")
abe_case(1.05, 0.35, 30, "例 B（接近、变异大）")
abe_case(1.08, 0.35, 30, "例 C（偏离、变异大）")
abe_case(1.10, 0.35, 20, "例 D（偏离更大、样本更小）")

# ------------------------------------------------------------
# 4. 平行设计 TOST 效能：相关为 1 的非中心 t 差
# ------------------------------------------------------------
cat("=== 4. 平行设计 TOST 效能（教学实现；对应式 2.3–2.5 的降维）===\n")

# 在相关为 1 的二元非中心 t 下，拒绝域化为
#   t_L < T_L < (delta_L - delta_U) - t_L
# 因而效能 = F_nct(上界; df, delta_L) - F_nct(t_L; df, delta_L)，
# 即两个一元非中心 t 积分之差（原书用 Owen Q 表示，见式 2.5）。
tost_power <- function(gmr, cv, n, alpha = 0.05) {
  sigma <- sigma_from_cv(cv)
  se    <- sigma * sqrt(2 / n)
  df    <- 2 * n - 2
  dL    <- (log(gmr) - theta_L) / se
  dU    <- (log(gmr) - theta_U) / se
  tc    <- qt(1 - alpha, df)
  pt(dL - dU - tc, df, ncp = dL) - pt(tc, df, ncp = dL)
}

grid <- expand.grid(gmr = c(1.00, 1.03, 1.05, 1.08),
                    cv  = c(0.20, 0.30),
                    n   = c(12, 30, 60))
grid$power <- mapply(tost_power, grid$gmr, grid$cv, grid$n)
cat("效能网格（行按 GMR、CV、n 排列）：\n")
for (g in c(1.00, 1.03, 1.05, 1.08)) {
  cat(sprintf("GMR = %.2f\n", g))
  for (cv in c(0.20, 0.30)) {
    vals <- grid$power[grid$gmr == g & grid$cv == cv]
    cat(sprintf("  CV = %.0f%%：n = 12 -> %.3f；n = 30 -> %.3f；n = 60 -> %.3f\n",
                100 * cv, vals[1], vals[2], vals[3]))
  }
}
cat("\n读出：样本量增大、均值比接近 1 -> 效能增大；变异度增大 -> 效能减小。\n")
cat("这与原书 PDF 85 的三条单调性结论一致。\n\n")

# ------------------------------------------------------------
# 5. 复现概率：真实参数、一次研究估计与模拟核对
# ------------------------------------------------------------
cat("=== 5. 复现概率：真实参数 vs 一次研究估计 vs 模拟 ===\n")

set.seed(20261115)
n <- 12
gmr <- 1.05
cv <- 0.20
sigma <- sigma_from_cv(cv)

true_power <- tost_power(gmr, cv, n)
cat(sprintf("设定：GMR = %.2f，CV = %.0f%%，n/组 = %d\n", gmr, 100 * cv, n))
cat(sprintf("真实参数下的效能（式 2.3–2.5 的降维形式）= %.4f\n\n", true_power))

# 从一次“第一项研究”得到估计值，代入式 (2.4) 的 delta 与 Welch df
sim_one <- function(n, gmr, sigma) {
  yT <- rnorm(n, mean = log(gmr), sd = sigma)
  yR <- rnorm(n, mean = 0,          sd = sigma)
  mT <- mean(yT); mR <- mean(yR)
  sT <- sd(yT);   sR <- sd(yR)
  se <- sqrt(sT^2 / n + sR^2 / n)
  df <- (sT^2 / n + sR^2 / n)^2 /
        ((sT^2 / n)^2 / (n - 1) + (sR^2 / n)^2 / (n - 1))
  dL_hat <- (mT - mR - theta_L) / se
  dU_hat <- (mT - mR - theta_U) / se
  tc <- qt(0.95, df)
  p_hat <- pt(dL_hat - dU_hat - tc, df, ncp = dL_hat) -
           pt(tc, df, ncp = dL_hat)
  c(diff = mT - mR, sT = sT, sR = sR, df = df,
    dL_hat = dL_hat, dU_hat = dU_hat, p_hat = p_hat)
}

first_study <- sim_one(n, gmr, sigma)
cat("一次模拟的第一项研究（固定种子）：\n")
cat(sprintf("  均值差 = %.4f，sT = %.4f，sR = %.4f，Welch df = %.2f\n",
            first_study["diff"], first_study["sT"], first_study["sR"],
            first_study["df"]))
cat(sprintf("  delta_L_hat = %.4f，delta_U_hat = %.4f，估计复现概率 = %.4f\n\n",
            first_study["dL_hat"], first_study["dU_hat"], first_study["p_hat"]))

# 模拟核对：固定 GMR/CV/n，重复 20000 次，统计 TOST 通过率
R_sim <- 20000
pass <- logical(R_sim)
for (r in seq_len(R_sim)) {
  yT <- rnorm(n, mean = log(gmr), sd = sigma)
  yR <- rnorm(n, mean = 0,          sd = sigma)
  mT <- mean(yT); mR <- mean(yR)
  sT <- sd(yT);   sR <- sd(yR)
  se <- sqrt(sT^2 / n + sR^2 / n)
  df <- (sT^2 / n + sR^2 / n)^2 /
        ((sT^2 / n)^2 / (n - 1) + (sR^2 / n)^2 / (n - 1))
  tc <- qt(0.95, df)
  pass[r] <- ((mT - mR - theta_L) / se >  tc) &&
             ((mT - mR - theta_U) / se < -tc)
}
cat(sprintf("模拟 TOST 通过率（%d 次，固定种子）= %.4f\n", R_sim, mean(pass)))
cat(sprintf("解析效能之差 = %.4f（模拟 - 解析 = %.4f）\n",
            true_power, mean(pass) - true_power))

# 不同 n 的模拟核对（固定种子延续；n=12 已在上面）
cat("不同 n 的模拟核对（每组 20000 次）：\n")
for (nn in c(30, 60)) {
  pass_n <- logical(R_sim)
  for (r in seq_len(R_sim)) {
    yT <- rnorm(nn, mean = log(gmr), sd = sigma)
    yR <- rnorm(nn, mean = 0,          sd = sigma)
    mT <- mean(yT); mR <- mean(yR)
    sT <- sd(yT);   sR <- sd(yR)
    se <- sqrt(sT^2 / nn + sR^2 / nn)
    df <- (sT^2 / nn + sR^2 / nn)^2 /
          ((sT^2 / nn)^2 / (nn - 1) + (sR^2 / nn)^2 / (nn - 1))
    tc <- qt(0.95, df)
    pass_n[r] <- ((mT - mR - theta_L) / se >  tc) &&
                 ((mT - mR - theta_U) / se < -tc)
  }
  an <- tost_power(gmr, cv, nn)
  cat(sprintf("n = %d：解析 = %.4f，模拟 = %.4f，差 = %.4f\n",
              nn, an, mean(pass_n), mean(pass_n) - an))
}
cat("\n")

# ------------------------------------------------------------
# 6. 跨域加权指数（教学构造）
# ------------------------------------------------------------
cat("=== 6. 跨域加权指数（教学构造，不是原书数据）===\n")

w <- c(analytical = 0.50, pkpd = 0.30, clinical = 0.20)
p_hat_domain <- c(analytical = 0.88, pkpd = 0.84, clinical = 0.78)
se_domain    <- c(analytical = 0.020, pkpd = 0.025, clinical = 0.030)

p_global <- sum(w * p_hat_domain)
se_global <- sqrt(sum((w^2) * (se_domain^2)))
lcl_global <- p_global - qnorm(0.95) * se_global
cat(sprintf("权重：分析 %.2f，PK/PD %.2f，临床 %.2f\n", w[1], w[2], w[3]))
cat(sprintf("各域 p_hat：%.2f，%.2f，%.2f\n",
            p_hat_domain[1], p_hat_domain[2], p_hat_domain[3]))
cat(sprintf("全局 p_hat = %.4f；SE = %.4f；95%% LCL = %.4f\n",
            p_global, se_global, lcl_global))
cat(sprintf("p0 = %.2f；判定：%s\n\n",
            p0, ifelse(lcl_global > p0, "95% LCL > p0，可判全局生物类似性",
                       "95% LCL <= p0，不能判全局生物类似性")))

# ------------------------------------------------------------
# 7. 95% vs 90%：临界值与区间宽度（与第 3 章接口）
# ------------------------------------------------------------
cat("=== 7. 95% 双侧 vs 90% 双侧（同一 df 的算术）===\n")
df_abe <- 2 * 30 - 2
cat(sprintf("df = %d：t(0.975) = %.4f，t(0.95) = %.4f\n",
            df_abe, qt(0.975, df_abe), qt(0.95, df_abe)))
cat(sprintf("90%% CI 的临界值 / 95%% CI 的临界值 = %.4f\n",
            qt(0.95, df_abe) / qt(0.975, df_abe)))
cat("即 90% 区间比 95% 区间窄约 16.5%；对应的是 TOST 的两个单侧 5% 检验，\n")
cat("不是把新药的 95% 标准“放松”为 90%。\n\n")

cat("=== 复算结束 ===\n")
