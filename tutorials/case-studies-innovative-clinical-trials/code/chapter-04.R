# ============================================================
# 第 4 章 TULIP 2 主要终点的适应性调整
# 复算脚本（R 4.6.0 实跑）
# 原书数据：表 4.1 的样本量、表 4.2 的七种设计、正文的 alpha 阈值。
# 保证度积分是教学模型（正态先验/正态近似），不是原书 bootstrap 结果。
# ============================================================

cat("== 1. 三项研究的样本量与权重 ==\n")
muse <- 102 + 99
tulip1 <- 180 + 184
tulip2 <- 182 + 180
cat(sprintf("MUSE = %d；TULIP 1 = %d；TULIP 2 = %d；三项合计 = %d\n",
            muse, tulip1, tulip2, muse + tulip1 + tulip2))
w_t1 <- tulip1 / (tulip1 + muse)
cat(sprintf("按相对样本量给 TULIP 1 的权重 w = %d/(%d+%d) = %.3f；MUSE 权重 %.3f\n",
            tulip1, tulip1, muse, w_t1, 1 - w_t1))
cat("原书图示用虚线标出这个「按样本量导出」的权重；正文展示完整 w∈[0,1] 范围。\n")

cat("\n== 2. 保证度的教学积分 ==\n")
alpha <- 0.025; power <- 0.80
za <- qnorm(1 - alpha); zb <- qnorm(power)
se <- 1 / (za + zb)  # 设计效应 theta=1 时，power=80%
pow <- function(theta) pnorm(theta / se - za)
assurance <- function(m, s) {
  if (s == 0) return(pow(m))
  integrate(function(th) pow(th) * dnorm(th, m, s), -Inf, Inf)$value
}
cat(sprintf("设计假设 theta=1、单侧 alpha=0.025 时，固定 power = %.3f（se=%.3f）\n", pow(1), se))
for (m in c(0.8, 1.0, 1.2)) {
  for (s in c(0, 0.2, 0.3, 0.5)) {
    cat(sprintf("先验均值 %.1f、SD %.1f：assurance = %.1f%%\n", m, s, 100 * assurance(m, s)))
  }
}
cat("读法：先验越悲观（均值<1）或越不确定（SD 大），保证度越低；先验均值=1、SD=0 时，assurance 退化为 80% power。\n")

cat("\n== 3. 单试验 vs 两项试验的 alpha 阈值 ==\n")
cat(sprintf("两项独立试验、每项双侧 0.05：单试验等价阈值 2×0.025^2 = %.6f\n", 2 * 0.025^2))
cat(sprintf("Holm 第一步、每个终点：2×0.025^2/2 = 0.025^2 = %.6f\n", 0.025^2))
cat("原书报告：合并 TULIP 数据 BICLA 双侧标称 p<0.001；TULIP 2 单独 p=0.001。\n")
cat(sprintf("0.001 < 2×0.025^2？%s；0.001 < 0.025^2？%s\n",
            0.001 < 2 * 0.025^2, 0.001 < 0.025^2))
cat("注意：TULIP 2 单独 p=0.001 满足较宽松的 2×0.025^2，但不满足更严的 0.025^2；Holm 第一步的「低于 0.025^2（数据在档）」指的是合并数据，不是 TULIP 2 单独的 0.001。\n")

cat("\n== 4. 七种设计与推荐（定性） ==\n")
designs <- data.frame(
  id = 0:7,
  endpoint = c("SRI-4", "SRI-4", "BICLA", "BICLA", "SRI-4+OCS", "SRI-4+OCS", "BICLA+OCS", "BICLA+OCS"),
  population = c("全部", "IFN-high", "全部", "IFN-high", "全部", "IFN-high", "全部", "IFN-high"),
  note = c("现行设计；TULIP 1 未达标", "作用机制相关亚组；效应更大但人群窄",
           "推荐：BICLA 全人群", "BICLA 亚组", "加入 OCS 减量；先例少", "加入 OCS 减量；亚组",
           "BICLA+OCS 全人群；先例更少", "BICLA+OCS 亚组")
)
print(designs)
cat("原书结论：BICLA 在任意 w 下保证度高于 SRI-4；加 OCS 减量略升，但先例不足；\n")
cat("加权保证度支持全人群而非仅 IFN-high；最终推荐全人群 BICLA。\n")

cat("\n== 5. 加权保证度的教学例子 ==\n")
cat("若只检验 IFN-high 亚组并成功，只有该亚组患者获益；若检验全人群并成功，全部患者获益。\n")
p_ifn <- 0.5
a_ifn <- 0.80; a_all <- 0.60
cat(sprintf("假设 IFN-high 占 %.0f%%，亚组保证度 %.1f%%，全人群保证度 %.1f%%：\n", p_ifn*100, a_ifn*100, a_all*100))
cat(sprintf("亚组策略的加权保证度 = %.1f%% × %.1f%% = %.1f%%；全人群策略 = %.1f%%\n",
            p_ifn*100, a_ifn*100, p_ifn*a_ifn*100, a_all*100))
cat("这说明「亚组效应更大」不等于「亚组策略更好」；要乘以能获益的人群比例。\n")

cat("\n== 6. 数据驱动选择的偏倚调整（示意）==\n")
cat("原书做法：从先前数据估计相关矩阵，模拟八个终点/人群组合；在真实效应相同的原假设下，\n")
cat("比较被选中组合的平均治疗效应与保持原设计的平均效应，再把差值从保证度中减去。\n")
cat("偏差调整后 BICLA 全人群的保证度仍高于 SRI-4；调整幅度不大，因为候选设计高度相关。\n")
cat("这是敏感性分析，不是精确的偏倚校正；原书也提示它可能高估偏倚。\n")

cat("\n完成。所有输出均由本脚本在当前 R 会话计算；保证度积分为教学模型，不是原书 bootstrap 结果。\n")
