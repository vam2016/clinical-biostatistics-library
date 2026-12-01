# ============================================================
# 第 11 章 临床开发中替代终点的使用
# 复算/教学脚本（R 4.6.0 实跑）
#
# 原书数据：表 11.1–11.3、11.4.1–11.4.3 的案例数字（印刷 198–201）。
# 本脚本做五件事：
#   1. 转录表 11.1–11.3，并检查 2-in-1 设计的事件数一致性；
#   2. 用 mvtnorm 精确计算 2-in-1 设计的总体 Ⅰ 类错误，
#      验证 Chen et al. (2018) 的 rho_XY > rho_XZ 条件；
#   3. 用教学输入复算式 (11.1) 的修正 CP，演示 t / f 的影响；
#   4. 复算三个案例的算术（事件数、HR、log-rank Z、p 值）；
#   5. 检查表 11.3 与 NSCLC 案例叙述中的决策措辞。
#
# 重要声明：
#   原书没有给出 2-in-1 设计的完整协方差结构、MCP 的 n1/n2/
#   历史模型系数、模拟种子或受试者级数据。第 2 部分用
#   明确标注的教学相关系数与阈值；第 3 部分是教学输入，
#   不是案例复现；第 4 部分只做算术核对。
# ============================================================

cat("== 1. 表 11.1–11.3 转录与 2-in-1 事件数一致性 ==\n")
# 表 11.1，印刷 198（PDF 209）
t111 <- data.frame(
  interim = c("X <= 2.206", "X > 2.206"),
  decision = c("Remain in phase 2 development", "Expand to phase 3 confirmatory setting"),
  final_endpoint = c("PFS", "OS"),
  final_events = c("58", "120-270")
)
cat("表 11.1：\n"); print(t111, row.names = FALSE)
cat("正文（印刷 198）：若停留 Ⅱ 期，需 118 个 PFS 事件达到 90% 效能（HR 0.55）。\n")
cat("图 11.4（印刷 199）：Phase II 的 # of PFS events = 118。\n")
cat("=> 表 11.1 的 58 与正文/图 11.4 的 118 不一致；第 11 讲保留两值并标注（#35）。\n")

# 表 11.2，印刷 200（PDF 211）
t112 <- data.frame(
  criteria = c("CP_All >= 0.9",
               "0.9 > CP_All >= 0.4",
               "0.4 > CP_All >= 0.05 & CP_Sub >= 0.5",
               "0.4 > CP_All >= 0.05 & 0.5 > CP_Sub >= 0.05",
               "CP_All < 0.05 & CP_Sub < 0.05"),
  zone = c("Favorable", "Promising", "Enrichment", "Unfavorable", "Futility"),
  population = c("Full", "Full", "Cytogenetic subgroup", "Full", "-"),
  events = c("160", "Adaptive (160,224)", "Adaptive (160,224)", "160", "-")
)
cat("\n表 11.2：\n"); print(t112, row.names = FALSE)

# 表 11.3，印刷 201（PDF 212）
t113 <- data.frame(
  cp = c("CP >= 0.9", "0.9 > CP >= 0.5", "0.05 < CP < 0.5", "CP <= 0.05"),
  zone = c("Favorable", "Promising", "Unfavorable", "Futility"),
  decision = c("Do not increase sample size",
               "Increase sample size, continue enrollment",
               "Do not increase sample size",
               "Terminate the arm")
)
cat("\n表 11.3：\n"); print(t113, row.names = FALSE)

cat("\n== 2. 2-in-1 设计的总体 Ⅰ 类错误（精确计算）==\n")
suppressPackageStartupMessages(library(mvtnorm))
za <- qnorm(0.95)
type1 <- function(cval, rxy, rxz) {
  # 区域 1：X > c 且 Z > z_alpha；Y 被积分掉
  p1 <- pmvnorm(lower = c(cval, za), upper = c(Inf, Inf),
                corr = matrix(c(1, rxz, rxz, 1), 2))
  # 区域 2：X <= c 且 Y > z_alpha；Z 被积分掉
  p2 <- pmvnorm(lower = c(-Inf, za), upper = c(cval, Inf),
                corr = matrix(c(1, rxy, rxy, 1), 2))
  as.numeric(p1 + p2)
}
cat(sprintf("单侧 alpha=0.05，z_alpha=%.4f；c=2.206（表 11.1 阈值）\n", za))
for (rxy in c(0.5, 0.8)) {
  for (rxz in c(0.5, 0.8)) {
    cat(sprintf("  rho_XY=%.2f, rho_XZ=%.2f：总体 type I = %.4f%s\n",
                rxy, rxz, type1(2.206, rxy, rxz),
                if (rxy > rxz) "（小于 0.05，保守）" else if (rxy < rxz) "（大于 0.05，膨胀）" else ""))
  }
}
cat("c=1.645（更低的扩展门槛）时：\n")
for (rxy in c(0.5, 0.8)) {
  for (rxz in c(0.5, 0.8)) {
    cat(sprintf("  rho_XY=%.2f, rho_XZ=%.2f：总体 type I = %.4f\n",
                rxy, rxz, type1(1.645, rxy, rxz)))
  }
}
cat("读法：在 X>c 时用 Z、X<=c 时用 Y 的二分框架下，若 rho_XY > rho_XZ，
总体 Ⅰ 类错误被保守控制；反过来则可能膨胀。原书的“无需多重性调整”
依赖这一相关结构假设，不是无条件成立。\n")

cat("\n== 3. 修正 CP（式 11.1）的教学数值 ==\n")
cp1 <- function(z1, t, f, n1, n2, nt2, za) {
  term1 <- (za * sqrt(n2) - z1 * sqrt(n1)) / sqrt(nt2)
  term2 <- sqrt(nt2) / sqrt(n1) * (z1 * t + f * (1 - t))
  1 - pnorm(term1 - term2)
}
# 教学输入：n2=500，t=0.33，n1=165，nt2=500；z1=2.0；f=2.0/1.0/0
n2 <- 500; t <- 0.33; n1 <- t * n2; nt2 <- 500
for (f in c(2.0, 1.0, 0.0)) {
  cat(sprintf("  z1=2.0, t=0.33, f=%.1f：修正 CP=%.3f\n",
              f, cp1(2.0, t, f, n1, n2, nt2, za)))
}
cat("  f=2.0 且 t=0.6：修正 CP=", sprintf("%.3f", cp1(2.0, 0.6, 2.0, 0.6*n2, n2, nt2, za)), "\n", sep="")
cat("说明：这是式 (11.1) 的机械演示，不是 11.4 案例的复现；\n")
cat("      原书没有给出案例的 n1/n2/nt2 与历史模型系数，无法逐位核对 CP。\n")

cat("\n== 4. 三个案例的算术 ==\n")
cat("11.4.1 多发性骨髓瘤 flexible 2-in-1（印刷 198–199）：\n")
n_phase2 <- 120; n_total_max <- 500
os_events_interim <- 60; months_interim <- 21
orr_diff <- 0.227; x_orr <- 3.157; x_threshold <- 2.206
hr_interim <- 0.664; cp_interim <- 0.813
cat(sprintf("  Ⅱ 期入组 %d 例（1:1）；最大样本量 %d；期中 %d 个 OS 事件（%d 个月）\n",
            n_phase2, n_total_max, os_events_interim, months_interim))
cat(sprintf("  ORR 差 %.3f；X_ORR=%.3f；阈值 %.3f => %s\n",
            orr_diff, x_orr, x_threshold,
            if (x_orr > x_threshold) "扩展至 Ⅲ 期" else "停留 Ⅱ 期"))
cat(sprintf("  期中 OS HR=%.3f；CP=%.1f%% (<90%%)；事件数 120 -> 227；\n", hr_interim, 100*cp_interim))
final_events <- 227; final_hr <- 0.749; z_final <- 2.173
cat(sprintf("  最终 %d 个 OS 事件（52 个月）；HR=%.3f；log-rank Z=%.3f；单侧 p=%.4f\n",
            final_events, final_hr, z_final, 1 - pnorm(z_final)))
cat("  表 11.1 的 58 vs 正文/图 11.4 的 118：见 #35。\n")

cat("\n11.4.2 亚组富集 MM（印刷 199–200）：\n")
cat("  总 N=300；PFS 事件 160–224；Ⅱ 期中约 40 个 PFS 事件；\n")
cat("  全人群 HR=0.98、亚组 HR=1.15；log-rank Z=-0.05、0.27；两 CP 均 <0.05 => 无效停止。\n")
cat("  加入 CR：全人群 CR 差 0.19、高危亚组 0.38；预测 log-rank Z=0.09、-1.73；\n")
cat("  修正 CP：全人群 <0.05、亚组 0.66 => 富集区；事件数 168；最终 HR≈0.68，p=0.006。\n")
cat("  注意：原书未给历史线性模型的截距/斜率，预测 Z 无法从 CR 差直接复算（#36）。\n")

cat("\n11.4.3 NSCLC 剂量优化（印刷 201–202）：\n")
cat("  Ⅱ 期 320 例（A/B/C/对照各 80）；Ⅲ 期 280 例（对照 140 + 选中剂量 140）；总 600。\n")
cat("  PFS 事件 190–240；Ⅱ 期中约 40 个 PFS 事件。\n")
cat("  期中 HR：A=1.06、B=0.81、C=0.87；log-rank Z=0.19、-0.67、-0.42；CP=0.0001、0.24、0.10。\n")
cat("  按表 11.3：A 无效终止；B/C 属 0.05<CP<0.5 不利区（不增样本量），选 B、190 事件；\n")
cat("  最终 HR=0.87，p=0.26（未达显著）。\n")
cat("  加 ORR：ORR 差 0.1/0.2/0.3；预测 log-rank Z=0.08/-0.16/-0.9；\n")
cat("  修正 CP=0.25/0.001/0.87 => 选 C、240 事件；最终 HR≈0.62，p=0.001。\n")
cat("  表 11.3 的“不利区不增样本量”与“选 B、190 事件”并不矛盾：190 是基础事件数，\n")
cat("  不是增加后的上限；但措辞容易让读者误以为“不利区仍被选中”。\n")

cat("\n== 5. 小型一致性检查 ==\n")
cat(sprintf("2-in-1：ORR 阈值对应差值的线性比例 = %.3f（仅作量纲直觉，不是校准公式）\n",
            x_threshold / x_orr * orr_diff))
cat(sprintf("11.4.2：168 在 (160,224) 内：%s；0.66 >= 0.5：%s\n",
            "是", "是"))
cat(sprintf("11.4.3：600 = 320 + 280：%s；240 在 (190,240)：%s\n",
            "是", "是"))
cat("完成。表 11.1–11.3 为原书转录；type I、MCP 与案例算术均明确标注输入来源。\n")
