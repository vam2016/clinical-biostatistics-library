# ============================================================
# 第 10 章 释放临床试验中数字工具的力量
# 复算/教学脚本（R 4.6.0 实跑）
#
# 原书是系统综述，没有受试者级数据或数值表；本脚本做四件事：
#   1. 复算书中给出的运营时间区间（翻译 12–14 周、应用审批
#      2–3 周、UAT 数月）并给出一个明确标注的教学关键路径；
#   2. 复算 11 小时电池对 24 小时/16 小时佩戴的覆盖比例；
#   3. 用教学模拟演示“设备相关缺失（与终点无关）”与
#      “健康相关缺失（与终点相关）”对完整病例估计的影响，
#      以及 delta 调整的敏感性分析；
#   4. 复算混合采集方式（设备 vs 纸质）在两组切换比例不同
#      时对治疗效应估计的偏倚。
#
# 重要声明：第 1、3、4 部分中的 UAT/需求文档时长、缺失机制、
# 纸质偏移量都是教学假设，不是原书数据；原书没有给出这些数值。
# ============================================================

cat("== 1. 运营时间：书中区间与教学关键路径 ==\n")
trans_w <- c(12, 14)                 # 原书：数字内容翻译 12–14 周
trans_d <- trans_w * 7
app_d   <- c(2, 3) * 7               # 原书：应用需在首批发货前 2–3 周获批
uat_m   <- c(3, 6)                   # 原书只说“数月或更久”；这里取 3–6 月作教学假设
req_d   <- c(4, 8) * 7               # 教学假设：需求文档 4–8 周
cat(sprintf("翻译：%d–%d 周 = %d–%d 天\n", trans_w[1], trans_w[2], trans_d[1], trans_d[2]))
cat(sprintf("应用审批：%d–%d 天（首批发货前）\n", app_d[1], app_d[2]))
cat(sprintf("UAT：教学假设 %d–%d 个月；需求文档：教学假设 %d–%d 周\n",
            uat_m[1], uat_m[2], req_d[1]/7, req_d[2]/7))
# 顺序路径：翻译 -> 需求文档 -> UAT -> 应用审批
seq_d <- c(trans_d[1] + req_d[1] + uat_m[1] * 30.4 + app_d[1],
           trans_d[2] + req_d[2] + uat_m[2] * 30.4 + app_d[2])
# 并行路径：需求文档与翻译并行；应用审批与 UAT 末段并行
par_d <- c(max(trans_d[1], req_d[1]) + uat_m[1] * 30.4,
           max(trans_d[2], req_d[2]) + uat_m[2] * 30.4)
cat(sprintf("顺序关键路径：约 %.1f–%.1f 个月\n", seq_d[1]/30.4, seq_d[2]/30.4))
cat(sprintf("部分并行路径：约 %.1f–%.1f 个月（审批在 UAT 末段完成）\n",
            par_d[1]/30.4, par_d[2]/30.4))
cat("说明：原书只给翻译 12–14 周、应用审批 2–3 周、UAT“数月”；\n")
cat("      3–6 个月 UAT 与 4–8 周需求文档是教学假设，不是原书数字。\n")

cat("\n== 2. 设备电池：11 小时能覆盖多少佩戴时间 ==\n")
for (wear in c(24, 16, 12)) {
  cat(sprintf("要求佩戴 %d 小时/天：11 小时覆盖 %.1f%%，缺 %.1f 小时/天\n",
              wear, 100 * 11 / wear, wear - 11))
}
cat("原书例子：智能手表只有 11 小时续航，却要采集日间活动与睡眠；\n")
cat("若要求 24 小时佩戴，覆盖不到一半，且夜间/活动期缺失可能不是随机的。\n")

cat("\n== 3. 设备纳入的价值–可行性教学坐标 ==\n")
dev <- data.frame(
  设备 = c("eDiary", "可穿戴活动", "ECG 贴片", "eConsent", "TeleVisit", "现场影像"),
  价值 = c(8, 7, 9, 6, 7, 9),
  可行性_规划 = c(7, 8, 5, 6, 5, 3),
  可行性_执行 = c(5, 4, 3, 4, 2, 3)
)
print(dev, row.names = FALSE)
cat("阈值示例（教学）：价值≥8.5 的高价值工具可保留；否则价值≥6 且可行性≥4。\n")
for (ph in c("规划", "执行")) {
  f <- if (ph == "规划") dev$可行性_规划 else dev$可行性_执行
  keep <- (dev$价值 >= 8.5) | (dev$价值 >= 6 & f >= 4)
  cat(sprintf("  %s期保留：%s；重新评估：%s\n", ph,
              paste(dev$设备[keep], collapse = "、"),
              paste(dev$设备[!keep], collapse = "、")))
}
cat("说明：坐标是教学假想，不是原书数值；高价值工具可容忍较低可行性，\n")
cat("      低价值工具只保留最省事者，这是原书文字描述，不是本表的硬规则。\n")

cat("\n== 4. 缺失机制：设备相关 vs 健康相关 ==\n")
set.seed(20261010)
sim_arm <- function(n = 200, mu = 0, b = 0, a = -1.4, M = 20) {
  y <- rnorm(n, mu, 1)
  p <- plogis(a + b * y)
  obs <- rbinom(n, 1, 1 - p) == 1
  cc <- mean(y[obs])
  mi <- replicate(M, {
    yimp <- y
    yimp[!obs] <- rnorm(sum(!obs), mean(y[obs]), sd(y[obs]))
    mean(yimp)
  })
  delta_fun <- function(delta) mean(y[obs]) + delta * mean(!obs)
  c(full = mean(y), cc = cc, mi = mean(mi), miss = mean(!obs),
    d0 = delta_fun(0), d05 = delta_fun(0.5), d10 = delta_fun(1.0))
}
run_scen <- function(b, R = 500) {
  rr <- replicate(R, c(sim_arm(200, 0, b = b), sim_arm(200, -0.3, b = b)))
  # rows: 1 full ctl, 2 cc ctl, 3 mi ctl, 4 miss ctl, 5 d0 ctl, 6 d05 ctl, 7 d10 ctl,
  #       8 full trt, 9 cc trt, 10 mi trt, 11 miss trt, 12 d0 trt, 13 d05 trt, 14 d10 trt
  benefit <- c(
    truth = mean(rr[1, ] - rr[8, ]),
    cc    = mean(rr[2, ] - rr[9, ]),
    mi    = mean(rr[3, ] - rr[10, ]),
    d05   = mean(rr[6, ] - rr[13, ]),
    d10   = mean(rr[7, ] - rr[14, ])
  )
  c(benefit, miss_ctl = mean(rr[4, ]), miss_trt = mean(rr[11, ]))
}
a0 <- run_scen(0)
a1 <- run_scen(1.2)
cat("场景 A：设备相关缺失（与 Y 无关，b=0）\n")
cat(sprintf("  缺失率：对照 %.1f%%，治疗 %.1f%%；真实获益 %.3f\n",
            100 * a0["miss_ctl"], 100 * a0["miss_trt"], a0["truth"]))
cat(sprintf("  完整病例 %.3f；MI %.3f；delta 0.5 %.3f；delta 1.0 %.3f\n",
            a0["cc"], a0["mi"], a0["d05"], a0["d10"]))
cat("场景 B：健康相关缺失（与 Y 相关，b=1.2；Y 越高越差）\n")
cat(sprintf("  缺失率：对照 %.1f%%，治疗 %.1f%%；真实获益 %.3f\n",
            100 * a1["miss_ctl"], 100 * a1["miss_trt"], a1["truth"]))
cat(sprintf("  完整病例 %.3f；MI %.3f；delta 0.5 %.3f；delta 1.0 %.3f\n",
            a1["cc"], a1["mi"], a1["d05"], a1["d10"]))
cat("读法：设备/语言等与终点无关的缺失，完整病例近似无偏；\n")
cat("      健康相关缺失（病情重者漏填）会让完整病例低估治疗获益；\n")
cat("      常规 MI 假设 MAR，不能修复 MNAR；delta 调整给出敏感性范围。\n")
cat("      这对应原书的判断：前者不是 intercurrent event，后者可能是。\n")

cat("\n== 5. 混合采集方式（设备 vs 纸质）的代数 ==\n")
b_paper <- 0.2
p_ctl <- 0.1; p_trt <- 0.4
bias <- b_paper * (p_ctl - p_trt)
cat(sprintf("纸质版本对评分加 %.2f；对照 %.0f%% 用纸质，治疗 %.0f%% 用纸质。\n",
            b_paper, 100 * p_ctl, 100 * p_trt))
cat(sprintf("真实获益 0.300；naive 设备/纸质混合估计约 %.3f；偏倚 %.3f\n",
            0.3 + bias, bias))
cat("若两组纸质比例相同，偏倚相消但方差增大；比例不同则直接偏倚治疗效应。\n")
cat("原书建议：混合方式通常不推荐；若不可避免，评估可比性并做敏感性分析。\n")

cat("\n完成。时间/UAT/缺失机制/纸质偏移均为教学假设；书中区间已标注。\n")
