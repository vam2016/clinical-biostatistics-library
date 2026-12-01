#!/usr/bin/env Rscript
# 第 12 章 R 复算：RWE 平台设计与混合借用
# 仅核对原书表格数字与算术；不做原书没有给出的模拟复现。
# 数据来源：Case Studies in Innovative Clinical Trials (2024), Chapter 12,
# 印刷 205-220 / PDF 216-231；译本 chapter20.html。
# 运行：Rscript code/chapter-12.R

cat("============================================================\n")
cat("第 12 章 R 复算：利用真实世界证据的先进临床试验设计\n")
cat("============================================================\n\n")

# ------------------------------------------------------------
# 1. DLBCL 平台 RWE：匹配流程（图 12.2，印刷 209）
# ------------------------------------------------------------
cat("## 1. DLBCL 平台 RWE 匹配流程\n")
flow <- data.frame(
  cohort = c("TL（治疗组）", "全身治疗", "BR", "R-GemOx"),
  enrolled = c(81, 3454, 3454, 3454),
  eligible = c(76, 961, 282, 235),
  matched_pairs = c(76, 76, 75, 74),
  stringsAsFactors = FALSE
)
flow$eligible_pct <- round(100 * flow$eligible / flow$enrolled, 1)
flow$matched_pct <- round(100 * flow$matched_pairs / flow$eligible, 1)
print(flow, row.names = FALSE)

cat("\n核对：TL 81 -> 76 例符合，匹配 76 对；三个对照从同一 3454 入组池筛选。\n")
cat("符合匹配比例：全身治疗 961/3454=27.8%；BR 282/3454=8.2%；R-GemOx 235/3454=6.8%。\n")
cat("配对/符合比例：全身治疗 7.9%；BR 26.6%；R-GemOx 31.5%。\n\n")

stopifnot(flow$eligible[1] == flow$matched_pairs[1])
stopifnot(all(flow$matched_pairs[-1] == c(76, 75, 74)))

# ------------------------------------------------------------
# 2. 表 12.2：OS/ORR/CR/DOR（印刷 211）
# ------------------------------------------------------------
cat("## 2. 表 12.2 结果转录\n")
res <- data.frame(
  control = c("全身治疗", "BR", "R-GemOx"),
  median_os_tl = c(34.1, 31.6, 31.6),
  median_os_control = c(11.6, 9.9, 11.0),
  hr = c(0.553, 0.418, 0.467),
  hr_lo = c(0.358, 0.272, 0.305),
  hr_hi = c(0.855, 0.644, 0.714),
  p = c("0.0068", "<0.0001", "0.0003"),
  orr_diff = c(18.42, 12.00, 22.91),
  cr_diff = c(17.11, 10.67, 16.22),
  median_dor_tl = c(26.1, 26.1, 26.1),
  median_dor_control = c(6.6, 9.2, 9.5),
  stringsAsFactors = FALSE
)
print(res, row.names = FALSE)

cat("\n核对：三个 OS HR 的 CI 在 log 尺度上应近似对称。\n")
for (i in seq_len(nrow(res))) {
  gm <- sqrt(res$hr_lo[i] * res$hr_hi[i])
  cat(sprintf("%s: sqrt(%.3f * %.3f)=%.4f vs HR=%.3f；log CI 半宽=%.4f\n",
              res$control[i], res$hr_lo[i], res$hr_hi[i], gm, res$hr[i],
              0.5 * (log(res$hr_hi[i]) - log(res$hr_lo[i]))))
}

cat("\n核对 DOR 中位数：TL 26.1 个月；对照 6.6/9.2/9.5 个月。\n")
cat("文本问题：印刷 210 第二组 'ORR difference' 17.11/10.67/16.22 实际是 CR 差异（表 12.2）。\n\n")

# 计算近似的 p 值（仅由 HR + CI 反推，不是原书复算）
cat("由 HR 与 95% CI 反推的近似 p（log 尺度正态）：\n")
for (i in seq_len(nrow(res))) {
  se <- 0.5 * (log(res$hr_hi[i]) - log(res$hr_lo[i])) / 1.96
  z <- abs(log(res$hr[i])) / se
  cat(sprintf("  %s: SE(logHR)=%.3f, Z=%.2f, 近似双侧 p=%.4g（书中 p=%s）\n",
              res$control[i], se, z, 2 * pnorm(-z), res$p[i]))
}
cat("注：书中 p 由原始模型/分层分析得到；反推值只用于核对量级。\n\n")

# ------------------------------------------------------------
# 3. 罕见血液病案例：三种设计的 HR/p（印刷 217-218）
# ------------------------------------------------------------
cat("## 3. 罕见血液病案例：借用前后\n")
case <- data.frame(
  design = c("不借用", "条件性借用", "中间结局辅助借用"),
  hr = c(0.655, 0.629, 0.6141),
  p = c(0.065, 0.0148, 0.0104),
  stringsAsFactors = FALSE
)
print(case, row.names = FALSE)

cat("\nHR 相对不借用的变化：\n")
cat(sprintf("  条件性借用：%.1f%%\n", 100 * (case$hr[2] / case$hr[1] - 1)))
cat(sprintf("  中间结局辅助借用：%.1f%%\n", 100 * (case$hr[3] / case$hr[1] - 1)))
cat("注：HR 变化很小；p 值改善主要来自增强对照增加信息/事件，不是疗效变强。\n\n")

# ------------------------------------------------------------
# 4. 90 例与 115 事件的可行性检查
# ------------------------------------------------------------
cat("## 4. 90 例 vs 115 事件\n")
n_total <- 90
events_required <- 115
alloc <- c(trt = 2, ctl = 1)
n_trt <- n_total * alloc["trt"] / sum(alloc)
n_ctl <- n_total * alloc["ctl"] / sum(alloc)
cat(sprintf("2:1 随机：治疗组 %.0f 例，对照 %.0f 例；总数 %d 例。\n",
            n_trt, n_ctl, n_total))
cat(sprintf("需要事件数 = %d；PFS 通常每人最多 1 个事件，因此 90 例最多 90 个事件。\n",
            events_required))
cat("结论：若 90 是当前试验总数，115 个 PFS 事件不可能来自当前试验本身；\n")
cat("      需理解为合并历史对照后的分析、90 为每组/期中数，或书中另有未说明的样本量。\n")
cat("      第 12 讲标注为原书歧义（#41），不擅自改写。\n\n")

# 若借用 30 例历史对照：
n_aug <- n_total + 30
cat(sprintf("若借 30 例，增强对照总数 = %d 例（当前 90 + 历史 30）；115 事件仍接近全部风险人群。\n\n", n_aug))

# ------------------------------------------------------------
# 5. 68% CI 的教学说明（不是原书复算）
# ------------------------------------------------------------
cat("## 5. 68% CI 与 95% CI 的宽度\n")
cat(sprintf("正态近似：68%% CI ≈ 中位数 ± %.2f SE；95%% CI ≈ 中位数 ± %.2f SE。\n",
            qnorm(0.84), qnorm(0.975)))
cat(sprintf("95%% CI 宽度 / 68%% CI 宽度 = %.2f。\n", qnorm(0.975) / qnorm(0.84)))
cat("书中用 68% CI 判断中位 PFS 可比性；比 95% CI 更宽松，更易通过。\n")
cat("书中未给选择理由/预设依据；第 12 讲标注为非标准选择（#42）。\n\n")

# ------------------------------------------------------------
# 6. 平台多对照的多重性示意（教学）
# ------------------------------------------------------------
cat("## 6. 多对照多重性（教学示意，不是原书分析）\n")
k <- 3
alpha <- 0.05
cat(sprintf("三个独立对照、每个双侧 alpha=%.2f：至少一个假阳性的概率 = 1-(1-alpha)^k = %.3f。\n",
            alpha, 1 - (1 - alpha)^k))
cat(sprintf("Bonferroni 每个比较阈值 = %.4f（仅作示意；平台设计可用更复杂的 α 分配）。\n\n",
            alpha / k))

cat("============================================================\n")
cat("复算结束：以上均为原书表格转录/算术核对或明确标注的教学示意。\n")
cat("============================================================\n")
