# ============================================================
# 第 1 章 复杂创新试验研究进展综述
# 复算脚本（R 4.6.0 实跑）
# 数据来源：原书第 1 章印刷页 1–18；凡标注「教学换算」的，
# 是由书中数字按明确公式推出的中间量，不是原书直接给出的结果。
# ============================================================

cat("== 1. 研发成本与成功率 ==\n")
approval_rate <- 0.11
cost_per_approved_billion <- 2.6
# 若 100 个候选项目中有 11 个获批，2.6 亿美元/获批药物是「含失败」的平均成本。
# 反推每个进入开发的候选项目的平均成本：
cost_per_candidate_million <- cost_per_approved_billion * 1000 * approval_rate
cat(sprintf("获批率 = %.1f%%；含失败的平均成本 = %.1f 亿美元/获批药物\n",
            approval_rate * 100, cost_per_approved_billion * 10))
cat(sprintf("教学换算：每个候选项目的平均成本 ≈ %.1f 百万美元（2.6×10^9 × 0.11）\n",
            cost_per_candidate_million))

cat("\n== 2. 平台试验共享对照的样本量 ==\n")
# 教学构造：k 个试验组，每组 n 人；独立试验各配一个 n 人的对照；
# 平台试验共用一个 n 人的对照。忽略分配比例与重叠入组等细节。
separate_n <- function(k, n) 2 * k * n
platform_n <- function(k, n) (k + 1) * n
for (k in c(3, 4, 5)) {
  for (n in c(100, 200)) {
    sep <- separate_n(k, n); pla <- platform_n(k, n)
    cat(sprintf("k=%d, n=%d/组：独立 %d 人；平台 %d 人；节省 %d 人（%.1f%%）\n",
                k, n, sep, pla, sep - pla, 100 * (sep - pla) / sep))
  }
}

cat("\n== 3. 平台试验的成本与时长节省（原书引用估计：12–15%、13–18%）==\n")
base_cost_million <- 100
base_duration_month <- 24
for (r in c(0.12, 0.15)) {
  cat(sprintf("成本降低 %.0f%%：100 百万美元 → 节省 %.1f 百万美元\n", r * 100, base_cost_million * r))
}
for (r in c(0.13, 0.18)) {
  cat(sprintf("时长缩短 %.0f%%：24 个月 → 节省 %.1f 个月\n", r * 100, base_duration_month * r))
}

cat("\n== 4. 去中心化的两项成本策略 ==\n")
# 原书：居家检测与移动技术分别有望把 III 期成本降低 17% 与 12%。
# 两项同时采用时，不能把 17% 与 12% 直接相加；按乘法叠加计算。
r_home <- 0.17; r_mobile <- 0.12
cat(sprintf("居家检测单独：节省 %.1f%%（相对原成本）\n", r_home * 100))
cat(sprintf("移动技术单独：节省 %.1f%%（相对原成本）\n", r_mobile * 100))
cat(sprintf("两项同时采用的教学换算：1-(1-%.0f%%)(1-%.0f%%) = %.1f%%\n",
            r_home * 100, r_mobile * 100,
            100 * (1 - (1 - r_home) * (1 - r_mobile))))
cat("注意：原书分别报告两项策略，未报告合并效应；乘法叠加只是教学换算。\n")

cat("\n== 5. AI 入组提升 58.4% 对招募时间的影响 ==\n")
improve <- 0.584
base_rate <- 10  # 教学设定：每月 10 人
target_n <- 500
rate_new <- base_rate * (1 + improve)
time_old <- target_n / base_rate
time_new <- target_n / rate_new
cat(sprintf("基线招募 10 人/月，目标 %d 人：原需 %.1f 个月；提升 58.4%% 后需 %.1f 个月\n",
            target_n, time_old, time_new))
cat(sprintf("招募时间缩短 %.1f%%（= 1 - 1/(1+0.584)），不是 58.4%%\n",
            100 * (1 - time_new / time_old)))

cat("\n== 6. DAWN 的期中分析节奏 ==\n")
first_n <- 150; step_n <- 50; max_n <- 500; stop_n <- 200
schedule <- seq(first_n, max_n, by = step_n)
cat(sprintf("从 %d 人开始，每 %d 人一次；若入组到 %d 人，共 %d 次期中分析：%s\n",
            first_n, step_n, max_n, length(schedule), paste(schedule, collapse = ", ")))
cat(sprintf("DAWN 实际在 %d 人时的期中分析因有效性提前停止；从 150 到 200 只走了 %d 个分析间隔。\n",
            stop_n, (stop_n - first_n) / step_n))

cat("\n== 7. 历史对照的规模 ==\n")
trial_n <- 189; historical_n <- 694
cat(sprintf("贝林妥欧单抗单臂试验 %d 人；历史对照 %d 人；历史:试验 = %.2f:1；合计 %d 人\n",
            trial_n, historical_n, historical_n / trial_n, trial_n + historical_n))

cat("\n== 8. RECOVERY 的规模（仅做算术，不还原其多随机化结构）==\n")
recovery_n <- 47000; treatments <- 10
cat(sprintf("随机化 %d 人，评价至少 %d 种治疗；若每人只随机到 1 个治疗组或对照，11 组均分约 %.0f 人/组\n",
            recovery_n, treatments, recovery_n / (treatments + 1)))
cat("实际平台试验可对同一患者进行多次随机化，故上值只是量级换算，不是真实分组人数。\n")

cat("\n== 9. 第 1 章自身的数据 ==\n")
pages <- 18; refs <- 82
cat(sprintf("印刷页 1–18，共 %d 页；参考文献 %d 条；平均 %.2f 条/页\n",
            pages, refs, refs / pages))

cat("\n== 10. 四个数字的出处与性质 ==\n")
facts <- data.frame(
  item = c("11% 最终获批", "2.6 亿美元含失败成本", "平台试验成本降低 12–15%",
           "平台试验时长缩短 13–18%", "AI 使肺癌试验入组增加 58.4%",
           "居家检测/移动技术降成本 17%/12%", "DAWN 200 人时提前停止",
           "RECOVERY 随机化至少 47,000 人"),
  printed_page = c("1", "1", "4", "4", "9", "10", "3", "4"),
  nature = c("原书引用", "原书引用", "原书引用（文献 19 的估计）", "原书引用（文献 19 的估计）",
             "原书引用", "原书引用", "原书事实", "原书事实"),
  stringsAsFactors = FALSE
)
print(facts)

cat("\n完成。所有输出均由本脚本在当前 R 会话计算；没有读取或伪造原书数据文件。\n")
