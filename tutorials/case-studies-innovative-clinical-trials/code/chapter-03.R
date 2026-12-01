# ============================================================
# 第 3 章 让慢性病管理的行为干预试验做到 SMART
# 复算脚本（R 4.6.0 实跑）
# 原书数据：两项预试验 SMART 的样本量与设计（印刷 31–34）；
# 说明性模拟均标「教学构造」，不是原书受试者数据。
# ============================================================

cat("== 1. 两项预试验 SMART 的规模与分配 ==\n")
cvd_n <- 59; cvd_arm1 <- 30; cvd_arm2 <- 29
ct_n <- 48; ct_arm1 <- 25; ct_arm2 <- 23
cat(sprintf("CVD SMART：N=%d，阶段 1 自主导向 %d / 加非专业电话指导 %d\n", cvd_n, cvd_arm1, cvd_arm2))
cat(sprintf("Coping-Together SMART：N=%d 对二元组，阶段 1 自主导向 %d / 加指导 %d\n", ct_n, ct_arm1, ct_arm2))
cat(sprintf("两项合计：%d 名 CVD 患者 + %d 对癌症患者-照护者二元组\n", cvd_n, ct_n))

cat("\n== 2. 阶梯式照护的资源分配（原书引用：10–15% 需要高强度支持）==\n")
for (p in c(0.10, 0.15)) {
  cat(sprintf("若 %d%% 的患者需要高强度支持，则 1000 名患者中约 %d 人升级，%d 人留在低强度层\n",
              p * 100, round(1000 * p), round(1000 * (1 - p))))
}
cat("这是阶梯式照护的资源逻辑：低强度先行，无应答者升级；不是所有患者都需要最强干预。\n")

cat("\n== 3. 阶段 1 两臂比较的样本量（教学换算）==\n")
# 连续结局、两臂等分配、双侧 alpha=0.05、power=80%：
# n/arm = 2*(z_{1-alpha/2}+z_{1-beta})^2 / (effect/SD)^2
n_per_arm <- function(std_effect, alpha = 0.05, power = 0.80) {
  (2 * (qnorm(1 - alpha / 2) + qnorm(power))^2) / std_effect^2
}
for (d in c(0.3, 0.4, 0.5, 0.6)) {
  cat(sprintf("标准化效应量 %.1f SD：约需 %.0f 人/臂，两臂合计 %.0f 人（含 10%% 脱落约 %.0f 人）\n",
              d, n_per_arm(d), 2 * n_per_arm(d), 2 * n_per_arm(d) / 0.9))
}
cat(sprintf("CVD SMART 的阶段 1 每臂约 29–30 人：对 0.5 SD 效应，远低于约 %.0f 人/臂的确证需求；\n", n_per_arm(0.5)))
cat("它是可行性/可接受性预试验，不是确证性疗效试验。\n")

cat("\n== 4. DASS 应答规则的算术 ==\n")
# 规则：T1 到 T2 下降至少 50%，或 T2 < 16。
dass_rule <- function(t1, t2) {
  drop50 <- (t1 - t2) / t1 >= 0.50
  below16 <- t2 < 16
  drop50 | below16
}
examples <- data.frame(
  T1 = c(20, 20, 30, 18, 40, 15),
  T2 = c(10, 15, 16, 10, 19, 14)
)
examples$drop50 <- (examples$T1 - examples$T2) / examples$T1 >= 0.50
examples$below16 <- examples$T2 < 16
examples$responder <- examples$drop50 | examples$below16
print(examples)
cat("注意 OR 规则：T2=15、T1=20 时下降 25% 但低于 16，仍判为应答；T2=16、T1=30 时下降 46.7% 且不低于 16，判为非应答。\n")
cat("规则中的「或」会把两类不同含义的改善合并，读结果时要分开报告。\n")

cat("\n== 5. Coping-Together 二元组应答规则的算术 ==\n")
# 规则：双方都下降≥1；或一方下降≥1且另一方没有「显著上升」。
# 显著上升：T0<5 时上升≥2；T0≥5 时上升≥1。
dyad_rule <- function(p0, p2, c0, c2) {
  dp <- p2 - p0; dc <- c2 - c0
  both_down <- dp <= -1 & dc <= -1
  one_down <- (dp <= -1 & dc <= 0) | (dc <= -1 & dp <= 0)
  # 允许另一方不上升；以下按「没有显著上升」严格判断
  p_sig_up <- ifelse(p0 < 5, dp >= 2, dp >= 1)
  c_sig_up <- ifelse(c0 < 5, dc >= 2, dc >= 1)
  one_down_strict <- (dp <= -1 & !c_sig_up) | (dc <= -1 & !p_sig_up)
  both_down | one_down_strict
}
dyads <- data.frame(
  patient_T0 = c(7, 6, 4, 8, 5),
  patient_T2 = c(5, 6, 2, 9, 4),
  carer_T0 = c(6, 7, 5, 4, 5),
  carer_T2 = c(5, 6, 5, 6, 3)
)
dyads$responder <- mapply(dyad_rule, dyads$patient_T0, dyads$patient_T2, dyads$carer_T0, dyads$carer_T2)
print(dyads)
cat("第 4 对：患者上升 1 分（T0=8≥5，算显著上升），照护者上升 2 分（T0=4<5，算显著上升），判为非应答。\n")
cat("第 5 对：患者下降 1 分、照护者下降 2 分，双方都下降≥1，判为应答。\n")

cat("\n== 6. 假阳性应答的模拟（教学构造）==\n")
set.seed(2026)
N <- 200
# T1 ~ N(20, 5)；T2 = T1 - 真实效应 + 自然波动 + 测量误差。
# 真实效应设为 0（无干预效应），只留下自然波动与测量误差，观察「下降≥50% 或 T2<16」会误判多少。
t1 <- rnorm(N, mean = 20, sd = 5)
t2 <- t1 + rnorm(N, mean = 0, sd = 4)
resp <- (t1 - t2) / t1 >= 0.50 | t2 < 16
cat(sprintf("无真实效应、自然波动 SD=4 时：%d/%d = %.1f%% 被规则判为应答（假阳性）\n",
            sum(resp), N, 100 * mean(resp)))
cat(sprintf("其中仅因 T2<16 判为应答：%d 人；仅因下降≥50%%：%d 人；两者都满足：%d 人\n",
            sum(t2 < 16 & (t1 - t2) / t1 < 0.50),
            sum((t1 - t2) / t1 >= 0.50 & t2 >= 16),
            sum((t1 - t2) / t1 >= 0.50 & t2 < 16)))
cat("这不是原书数据；它只说明：个体层面的应答判定会把自然波动与测量误差当成改善。\n")

cat("\n== 7. 干预提供者更换与退出 ==\n")
cat("Day et al. (2013) 报告：从阶段 1 到阶段 2 更换干预提供者的无应答者退出率 41.7%。\n")
cat(sprintf("若 100 名无应答者更换提供者，按 41.7%% 退出，约 %.0f 人退出、%.0f 人留下。\n", 41.7, 100 - 41.7))
cat("Coping-Together SMART 用阶段 1 与阶段 2 提供者之间的交接会议来缓解这一问题。\n")

cat("\n== 8. 参与时长 ==\n")
stage1_weeks <- 6; total_weeks <- 12
cat(sprintf("阶段 1 干预 6 周，SMART 参与持续 %d 周：是单次干预时长的 %.0f 倍。\n",
            total_weeks, total_weeks / stage1_weeks))
cat("升级者还要学习新干预成分；继续自主干预者需要维持计划，否则容易在阶段 2 退出。\n")

cat("\n完成。所有输出均由本脚本在当前 R 会话计算；模拟部分为教学构造，不是原书受试者数据。\n")
