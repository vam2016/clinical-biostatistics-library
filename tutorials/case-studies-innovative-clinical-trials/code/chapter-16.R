#!/usr/bin/env Rscript
# 第 16 章 R 复算：创新临床试验设计中的项目管理
# 数据来源：Case Studies in Innovative Clinical Trials (2024), Chapter 16,
# 印刷 274-282 / PDF 285-293；译本 chapter24.html。
#
# 本章是概念/管理章，没有表格、图或受试者数据；原书只给三个匿名化
# 案例速写和若干时间描述（约 2 年、多年/数百万美元、>15 个设计项目、
# 数周到数月、成百至十万次模拟）。本脚本只做三件事：
#   (1) 核对页码偏移与章节结构；
#   (2) 把 12 项原则/六项重点整理成可打印的清单；
#   (3) 复算第 16 讲图 16.2 的教学时间线模型，并给出敏感性表。
# 不伪造项目工期，不把教学模型当项目估算或原书数据。
#
# 运行：Rscript code/chapter-16.R

cat("============================================================\n")
cat("第 16 章 R 复算：创新临床试验设计中的项目管理\n")
cat("============================================================\n\n")

# ------------------------------------------------------------
# 1. 页码与章节结构核对
# ------------------------------------------------------------
cat("## 1. 页码与结构\n")
cat(sprintf("印刷 274-282 对应 PDF 285-293：274+11=%d，282+11=%d。\n", 274 + 11, 282 + 11))
cat("小节：16.1 原则 vs 流程（274-275）；16.2 案例速写（275-282）；\n")
cat("16.3 其他六项原则（280-282）；Conclusion/Notes/Reference（282）。\n")
cat("三个案例速写：小型生物制药（约 2 年）；美国政府平台（多年、数百万美元）；\n")
cat("大型跨国药企（>15 个设计项目）。这些是作者叙述，没有试验名/数据。\n\n")

# ------------------------------------------------------------
# 2. 12 项原则与六项重点
# ------------------------------------------------------------
cat("## 2. PMBOK 第七版的 12 项原则\n")
principles <- data.frame(
  n = 1:12,
  zh = c("管家职责", "团队", "干系人", "价值", "整体思维", "领导力",
         "裁剪", "质量", "复杂性", "机会与威胁", "适应性与韧性", "变更管理"),
  en = c("Stewardship", "Team", "Stakeholders", "Value", "Holistic Thinking",
         "Leadership", "Tailoring", "Quality", "Complexity",
         "Opportunities & Threats", "Adaptability & Resilience", "Change Management"),
  focus = c(TRUE, TRUE, TRUE, FALSE, TRUE, TRUE,
            FALSE, FALSE, TRUE, FALSE, FALSE, FALSE),
  stringsAsFactors = FALSE
)
print(principles, row.names = FALSE)
cat(sprintf("\n重点展开：%d 项（%s）。\n",
            sum(principles$focus), paste(principles$n[principles$focus], collapse = "、")))
cat("原书文字说「六项加粗」，但 PDF 清单实际只有五项加粗（2、3、5、6、9）；\n")
cat("原则一没有加粗，却在案例一中被展开。第 16 讲按内容取 1、2、3、5、6、9（#66）。\n\n")

# ------------------------------------------------------------
# 3. 图 16.2 的教学时间线模型（明确标注为教学补充）
# ------------------------------------------------------------
cat("## 3. 教学时间线模型（不是原书数据/项目估算）\n")
cat("公式：每个选项 = 模拟次数/1000 * 1.2 周 + 2 周评审；\n")
cat("顺序 = 基础 4 周 + 选项数 * 每选项；并行 = 基础 4 周 + ceil(选项数/通道) * 每选项。\n")
cat("假设：1.2 周/1000 次模拟、2 周评审/决策、基础 4 周；仅用于讨论迭代结构。\n\n")

timeline <- function(options, runs, parallel,
                     base = 4, review = 2, weeks_per_1000 = 1.2) {
  per_option <- runs / 1000 * weeks_per_1000 + review
  sequential <- base + options * per_option
  parallel_time <- base + ceiling(options / parallel) * per_option
  effort <- base + options * per_option
  data.frame(options = options, runs = runs, parallel = parallel,
             per_option = per_option, sequential_weeks = sequential,
             parallel_weeks = parallel_time, savings_weeks = sequential - parallel_time,
             total_effort_weeks = effort)
}

scenarios <- rbind(
  timeline(4, 500, 1),
  timeline(4, 2000, 1),
  timeline(4, 2000, 2),
  timeline(6, 5000, 1),
  timeline(6, 5000, 2),
  timeline(8, 10000, 1),
  timeline(8, 10000, 3)
)
print(scenarios, row.names = FALSE, digits = 2)

cat("\n读法：并行减少日历时间，不减少总工作量；总工作量不含返工/监管等待/验证。\n")
cat("默认图 16.2（4 选项、2000 次、1 通道）顺序约 ",
    sprintf("%.1f", timeline(4, 2000, 1)$sequential_weeks), " 周；\n", sep = "")
cat("改为 2 通道约 ",
    sprintf("%.1f", timeline(4, 2000, 2)$parallel_weeks), " 周，但总工作量仍约 ",
    sprintf("%.1f", timeline(4, 2000, 2)$total_effort_weeks), " 人周。\n\n", sep = "")

# ------------------------------------------------------------
# 4. 模拟规模分类：成百/成千/十万
# ------------------------------------------------------------
cat("## 4. 模拟规模（选项数 * 每选项次数）\n")
grid <- expand.grid(options = c(2, 4, 8), runs = c(500, 2000, 10000))
grid$total_runs <- grid$options * grid$runs
grid$scale <- ifelse(grid$total_runs < 1000, "数百",
              ifelse(grid$total_runs < 10000, "数千",
              ifelse(grid$total_runs < 100000, "数万", "十万及以上")))
print(grid, row.names = FALSE)
cat("\n原书说模拟可达成百、成千乃至上十万次（印刷 281-282）；\n")
cat("这张表只做数量级分类，不评价模拟是否充分。\n\n")

# ------------------------------------------------------------
# 5. 项目工具清单（非计算）
# ------------------------------------------------------------
cat("## 5. 12 原则 -> 项目工具（教学综合）\n")
artifacts <- data.frame(
  principle = principles$zh,
  artifact = c("利益冲突声明、防火墙、伦理检查清单、决策日志",
               "RACI、代码库、README、备份/交接计划",
               "干系人登记册、沟通计划、会议节奏、决策记录",
               "价值主张、商业论证摘要",
               "接口图、取舍记录、可行性评审",
               "分层培训计划、模拟走查、外部传播计划",
               "裁剪备忘录、情境日志",
               "QC 计划、代码验证、双编程、复现检查",
               "模拟清单、算力计划、迭代时间线、风险登记册",
               "机会-威胁登记册、竞争/招募分析",
               "触发规则、治理日历、复盘机制",
               "变更控制表、影响评估、团队负荷检查"),
  stringsAsFactors = FALSE
)
print(artifacts, row.names = FALSE)
cat("\n注意：这是本讲的教学综合，不是原书表格；PMBOK 是管理框架，\n")
cat("不替代 GCP、ICH E6/E9(R1)、当地法规与伦理要求。\n\n")

cat("完成。本章无数值数据；所有时间线/模拟规模表均为明确标注的教学模型。\n")
