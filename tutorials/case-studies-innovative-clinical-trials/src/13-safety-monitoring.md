# 第 13 章　统计安全性监测案例研究

> 安全性监测最容易犯的错误，是把「没有发现安全性问题」当成「证明安全」。本章的起点是一个统计事实：**未能拒绝「干预与对照同样安全」的原假设，不等于原假设为真**；小样本尤其如此。作者用去铁胺（deferoxamine）脑出血、ALIAS 白蛋白卒中、SHINE 强化降糖、NET-PD LS-1 肌酸等真实试验，说明安全性问题怎样在 Ⅰ 期、Ⅱ 期、Ⅲ 期甚至上市后才出现，以及安全性监测计划、贝叶斯后验监测、停止规则和图形展示怎样落地。
>
> 作者：Jordan J. Elm、Renee L. Martin（印刷 221–236；13.1 221–222、13.2 223–225、13.3 226–229、13.4 230–234、13.5 235、参考文献 235–236）。
>
> **读法提醒**：安全性监测的目标是**检出危害（detection of harms）**，不是「证明安全」。p 值大、SAE 少、DSMB 没叫停，都不能单独构成安全性证据。书中的监管日期、SAE 报告规则与 DSMB 运作方式是写作时点信息；实际方案要查最新法规与机构要求。

## 学习目标

学完这一讲，你应该能：

1. 解释为什么「p 值大于 0.05」不能证明干预安全；
2. 说出安全性目标与疗效假设的差别，以及为什么安全性假设不总能预先设定；
3. 说出 Ⅰ 期剂量探索的 3+3、Up-and-Down、CRM 与 MTD/DLT 的关系；
4. 复述去铁胺 ICH 案例：CRM 目标 0.4、20 例、MTD 62 mg/kg/day、2/6 DLT、Ⅱ 期 42 例、ARDS 6/21、iDEF 32 mg/kg/day 与 1.4%；
5. 复述 ALIAS 案例：2 g/kg 白蛋白、434 例暂停、非盲审阅、ALIAS Part 2；
6. 复述表 13.1 的安全性监测计划七步；
7. 解释「疾病本身预期」与「干预额外风险」的区分，以及 RR 2/3、绝对 5%/10% 等担忧阈值；
8. 说出被动采集与前瞻性采集的差别，以及 MedDRA 编码的四个常见问题；
9. 说出 SAE 定义，以及为什么只盯 SAE 会漏信号；
10. 说出 DSMB 为什么是唯一能在试验期间看按治疗组汇总事件率的独立团体；
11. 写出安全性分析人群、交叉处理与分母（人年/风险集）的要求；
12. 复述单样本 5%→10%、n=150、80% 效能示例及其检验含义；
13. 解释表 13.3 的 Beta 先验、后验概率 >5%、W=5 与 97% 停止示例；
14. 复述 SHINE 的两条停止规则：严重低血糖风险差 95% CI 下限 >4%、全因死亡 RR 95% CI 下限 >1；
15. 解释为什么小样本安全性比较通常效能不足，以及图 13.1 的最小可检出差异；
16. 解释安全性多重性「不应过保守」的取舍，以及成组序贯/α 消耗的适用场景；
17. 说出火山图、森林图、热图、个体患者档案各自展示什么、局限是什么；
18. 对一项安全性监测计划提出至少十项复核问题。

## 先修检查

| 概念 | 一句话回顾 | 本讲用在哪里 |
|---|---|---|
| 原假设 / p 值 | 原假设为真时观察到当前或更极端结果的概率 | 引言、13.3 |
| 检验效能 | 正确拒绝错误原假设的概率 | 13.3.3 |
| Ⅰ 期 / MTD / DLT | 剂量探索、最大耐受剂量、剂量限制性毒性 | 13.1.1 |
| CRM | 持续重评估法，用模型估计 MTD | 13.1.1 |
| DSMB | 数据安全监查委员会 | 全章 |
| AE / SAE | 不良事件 / 严重不良事件 | 13.2.2 |
| MedDRA | 监管活动医学词典 | 13.2.2 |
| 中央裁定 | 专家统一判定事件是否符合定义 | 13.2.2 |
| 贝叶斯后验 | 先验 + 数据更新后的分布 | 13.3.1 |
| Beta 分布 | 二分类概率的共轭先验 | 13.3.1 |
| 风险差 / RR / OR | 绝对差、相对危险度、比值比 | 13.3.2 |
| 置信区间下限 | 效应估计的不确定性下界 | 13.3.2 |
| 成组序贯 / α 消耗 | 多次期中检验控制 Ⅰ 类错误 | 13.3.4 |
| 火山图 | 风险差 vs −log10 p | 13.4.1 |
| 森林图 | 效应量 + 95% CI | 13.4.1 |
| 热图 | 纵向等级数据的变化 | 13.4.2 |
| 个体患者档案 | 时间线、AE、实验室、用药 | 13.4.3 |
| 人年 / 风险集 | 暴露时间的汇总 | 13.3 |

## 引言：为什么「证明安全」很难

初级临床研究者常把预试验的具体目标写成「demonstrating safety」（印刷 221）。事实上，要证明一项干预安全非常困难，小样本尤其如此。统计上，这个目标对应原假设：

\[
H_0:\ \text{干预与对照同样安全}
\]

但**未能拒绝 $H_0$（例如 p 值大于 0.05）不能证明 $H_0$ 为真，也不能提示干预安全**。最好的结果只是「未发现安全性问题」（no safety concerns were identified）。这句话是整章的基调：安全性研究的目标是**识别潜在危害**，不是给干预发「安全证书」。

安全性监测统计计划的制定，始于对安全性目标的详细讨论（印刷 221）：

- 设计良好的安全性目标聚焦**识别潜在危害**，而不是证明安全；
- 需要仔细考虑特别关注的安全性事件/结局，以及如何测量、呈现、统计检验；
- 与疗效假设不同，安全性假设**不总能预先设定**，因为不良事件可能出乎意料；
- 安全性评估贯穿临床试验全生命周期，不只是 Ⅰ 期或 Ⅱ 期目标；
- 有时直到上市后才发觉安全性问题。

本章结构：

- **13.1** 早期与后期阶段试验中的安全性问题；
- **13.2** 设计恰当的安全性监测计划；
- **13.3** 统计学考虑（监测、停止规则、效能、Ⅰ 类错误）；
- **13.4** 呈现安全性数据的图形方法；
- **13.5** 小结。

## 13.1　早期与后期阶段试验中的安全性问题

### 13.1.1　早期阶段

Ⅰ 期或剂量探索试验——3+3、Up-and-Down、持续重评估法（CRM）——旨在基于**剂量限制性毒性（DLT）**确定**最大耐受剂量（MTD）**（印刷 221）。CRM 比 3+3 更能找到 MTD；这些设计在毒性预期频率较高时（如 1/3 或 1/5 受试者）工作得较好。

**去铁胺（deferoxamine）脑出血（ICH）案例**（印刷 222）：

- Selim 等用 CRM 确定去铁胺在 ICH 的 MTD；
- 研究把 MTD 定义为与 **0.4 的 DLT 概率**相对应的剂量；这个目标概率来自近期 ICH 试验中安慰剂患者的严重不良事件率；
- 20 名参与者按算法入组/治疗后，达到预设收敛准则，估计 MTD 为 **62 mg/kg/day**；
- 在接受 MTD 的 6 名参与者中，**2 名**观察到 DLT。

随后启动 Ⅱ 期试验评估 62 mg/kg/day 的无效性（印刷 222）：

- 42 名受试者随机后，DSMB 发现去铁胺组**急性呼吸窘迫综合征（ARDS）**风险升高：**6/21（28.6%）**；
- 试验终止；
- 虽然 MTD 阈值是 40%，但那是**更宽泛的毒性定义**，不只是 ARDS；
- 研究者修订方案，产生 **iDEF 试验**：评估 **32 mg/kg/day 连用 3 天**的无效性，排除 ARDS 高风险人群；iDEF 去铁胺组 ARDS 仅 **1.4%**。

**教训**（印刷 222）：

- MTD 不等于安全剂量；Ⅰ 期找到的 MTD 可能太高；
- 如果 Ⅰ 期在 MTD 继续入组、积累更多安全性数据，ARDS 信号可能更早发现；
- Ⅱ 期只有 21 例去铁胺组，ARDS 是意外事件，统计学显著不平衡不等于因果确定；
- DSMB 是否应允许继续入组以判断是否偶然？没有唯一答案；
- Ⅱ 期最好设计为**同时探索多个剂量**，而不是只测一个 MTD。

> **统计读法**：6/21 的 ARDS 是 28.6%，而 MTD 的 DLT 目标是 40%——单看数字，28.6% 低于 40%，似乎「可接受」。但 40% 是**广义 DLT**，ARDS 是特定严重事件；目标概率不能直接当作任何单一不良事件的安全阈值。安全性监测必须按**具体事件**定义，而不是只看复合 DLT。

### 13.1.2　后期阶段：ALIAS 案例

后期研究同样可能出现安全性问题（印刷 222–223）。**ALIAS**（Albumin in Acute Stroke）：

- 基于 ALIAS Pilot，ALIAS 评估缺血性卒中后 **5 小时内静脉输注 2 g/kg 25% 人血白蛋白**；
- 主要结局是 **90 天改良 Rankin 量表（mRS）与 NIHSS 的复合指标**；
- ALIAS Pilot 已确定该方案会导致约 **12–14% 的轻中度肺水肿或充血性心力衰竭**风险；
- 但研究启动阶段出现**死亡率**相关的意外安全性问题；
- **434 名**受试者随机后，白蛋白治疗组死亡率升高，研究暂停；
- 对数据进行**广泛的非盲审阅**后，研究者判定：预期内的 CHF/肺水肿可以用利尿剂管理，与早期死亡率升高**没有直接关联**；
- 采用更严格入选标准、加强液体监测与安全性监测后，研究以 **ALIAS Part 2** 重新启动。

**教训**：

- 后期试验也可能出现未预料的安全性信号；
- 非盲审阅可以帮助区分「预期可管理事件」与「真正致命信号」，但非盲本身会引入偏倚，必须由独立 DSMB/统计团队谨慎执行；
- 方案修订（入选标准、监测、液体管理）可以是安全性响应的一部分，而不是只有「停药/终止」一个选项。

## 13.2　设计恰当的安全性监测计划

### 13.2.1　明确预期情形

表 13.1（印刷 223）列出制定安全性监测计划的七步。原文如下（第 1–2 项在译本抽取中缺失，已回 PDF 核对）：

| 步骤 | 内容 |
|---:|---|
| 1 | **预判潜在危害**（Anticipate potential harms） |
| 2 | **定义安全性结局**（Define safety outcomes） |
| 3 | **确定预期发生率**（药物组/对照组） |
| 4 | **定义临床上令人担忧的升高** |
| 5 | **考虑样本量/Ⅰ 类错误率** |
| 6 | **定义监测的统计途径** |
| 7 | **警惕意外事件** |

**第一步：知道什么是疾病本身预期、什么是干预额外带来**（印刷 223）。

- 取决于既往研究已知信息，以及产品是全新还是老药新用；
- 可根据药物靶点/作用机制预判事件；
- 研究者手册/说明书提供预期事件率的起点，但要区分疾病本身与新高人群的基线率；
- 流行病学/自然史数据，或类似患者试验的对照组，可估计对照率；
- 估计对照率后，要问「升高多少才值得担忧」；
- 临床上令人担忧的升高可定义安全性停止规则，例如 **RR 超过 2 或 3**，或**绝对增加 5%、10%**；
- 必须考虑风险/获益：对照率很低（1%）时，1% vs 2% 的 RR=2 但绝对差只有 1%；肿瘤试验可能接受较高毒性以换取生存获益；帕金森病等进展性疾病可能接受其他有害事件以延缓神经退变。

**POINT 例子**（印刷 223）：双联抗血小板 vs 阿司匹林，重大出血 **1% vs 2%**（RR=2），但重大缺血事件 **5% vs 6.5%** 的下降抵消了出血风险。这说明「RR=2 值得担忧」不是绝对规则，必须结合绝对风险与获益。

> **风险/获益不是口号**：安全性监测计划要明确「可接受的最大风险」以及「在什么疗效前提下可接受」。没有这个前提，停止规则只是数字。

### 13.2.2　安全性测量：前瞻性采集与被动采集

**被动采集**（印刷 223–224）：问受试者「自上次访视以来，您经历过哪些异常症状或医学问题？」按方案报告所有 AE，不论关联性。然后：

- 按 MedDRA 等医学词典中心化编码；
- 按身体系统与首选术语（preferred term）分组；
- DSMB 审阅按治疗组频率。

**被动采集的四个问题**：

1. **同一事件被拆成多个体征/症状**：一个诊断可能被报告为恶心、呕吐、消化不良等多个术语；
2. **身体系统分类太宽**：难以密切监测某个担忧的作用机制；
3. **相似事件编码成不同首选术语**：如 Nausea/Vomiting/Dyspepsia 或 Skin reaction/Rash，信号被稀释；
4. **只报 SAE 会漏掉相关但非严重事件**：相关事件未必构成 SAE。

**改进建议**（印刷 224）：

- 培训中心**报告诊断而非体征和症状**；
- 频率表中**合并相近术语**；
- 对关键安全性事件使用**复合指标**；
- 使用标准化操作性定义与中央裁定。

**前瞻性采集**（印刷 224）：针对已预料事件，向受试者提出专门访谈问题，检出（ascertainment）更好，也能避免许多编码问题；但只对预期事件可行。中央裁定员（Central Adjudicators）可以盲态统一评估所有受试者事件是否符合试验定义，但裁定依赖中心报告的内容，所以数据采集时就要有明确定义。

表 13.2（印刷 225）是 POINT 试验 AE CRF 的操作性定义示例，列出：

- 症状性脑内出血（symptomatic ICH）；
- 无症状性脑内出血；
- 其他症状性颅内出血；
- 其他无症状性颅内出血；
- 除颅内出血外的大出血（危及生命/不危及生命）；
- 除颅内出血外的小出血。

以「症状性 ICH」为例，定义要求：

- 脑实质内血管外血液，判定非创伤性，且不在急性/亚急性缺血性梗死区域；
- 是新发神经系统症状（包括头痛）或死亡的主要原因；
- 混合性颅内出血按主要出血部位分类；
- 证据来自头部影像、手术或尸检，且不在潜在急性/亚急性缺血性卒中同一区域。

> **读法**：这些定义看似啰嗦，但它们是**可重复计数**的前提。没有操作性定义，两个中心可能把同一个事件编成不同术语，DSMB 看到的频率就不可比。

**SAE 定义**（印刷 224）：符合 FDA 定义的 AE，导致死亡、危及生命、住院、残疾/永久损伤、先天异常/出生缺陷，或需要医学/外科干预以防止上述结局。关键点：

- **相关事件不一定构成 SAE**；只盯 SAE 频率会漏掉「相关但非严重」的事件；
- FDA/IRB 有 SAE 报告指南，但它们既不能治疗受试者，也不能做汇总分析，很难判定因果；
- FDA 2011 年因过度报告妨碍安全性问题发现而修订报告指南，并提供关联性/可能因果评估建议。

> **时间性提醒**：2011 年 FDA 报告指南是书写作时点的历史；现行 SAE 报告要求（如 FDA、EMA、NMPA）可能已更新，方案必须查最新法规。

### 13.2.3　谁在审查进行中试验的安全性？

书里逐层比较（印刷 224–225）：

- **中心研究者**：只看自己中心的受试者级数据；
- **医学监查员（Medical Monitor）**：逐个事件审查，往往不看累积人时；
- **FDA、EMA、中央 IRB（CIRB）**：只接收符合报告要求的特定事件，实时或年度汇总；
- **DSMB**：通常是**唯一**能在试验期间查看按治疗组汇总事件率的独立科学团体，因此是中途发现安全性问题的关键。

DSMB 的盲态：

- 最初常完全揭盲，或「部分盲态」——表格只显示治疗代码 A/B 而非组名；
- 部分盲态下，DSMB 为完成职责应可**在适当时完全揭盲**；
- 报告频率/会议安排取决于研究风险；**至少每半年**一次报告，与半年度会议对应（印刷 226）。

> **治理要点**：DSMB 的独立性、盲态、章程、会议频率、揭盲权限、与申办方的防火墙，都是安全性监测计划的一部分。只写「有 DSMB」不等于有有效监测。

## 13.3　统计学考虑

### 13.3.1　安全性监测计划与分析人群

设计良好的试验应**预先规定**正式的安全性监测计划（Safety Monitoring Plan / DSMB Monitoring Plan），清楚描述（印刷 226）：

- 监测哪些数据；
- 安全性数据审阅的时机与频率；
- 因安全性提前终止的标准；
- 向 DSMB/FDA/CIRB 报告 SAE 的程序。

**分析人群**（印刷 226）：

- 安全性分析人群只包括**接受了研究干预**的受试者；
- 与 ITT 不同，**交叉者按实际接受的治疗分析**；
- 分母不仅看患者数，还要看**接受干预的时间**（人年或风险集）。

> **为什么不能用 ITT 做安全性主分析**：安全性问的是「暴露于该干预的人发生了什么」。把从未暴露者算进分母会稀释事件率；把交叉者按随机组算会把暴露错分。安全性分析通常用 as-treated / safety population，并用暴露人时处理随访不等。

**目标**：检出危害，而非证明安全；有些试验预设特别关注 AE（AESI），安全性计划应专门定义其预期发生率，给 DSMB 参照框架（印刷 226）。

### 13.3.2　安全性监测：单样本检验示例

考虑抗血栓药用于缺血性卒中：机制可能引起出血，但一定出血风险可接受；关键是「升高是否超过事先商定的阈值」。若对照重大出血 5%，治疗 10%，视为严重安全性问题（印刷 226）。

检验：

\[
H_0:\ p \le 0.05 \quad\text{vs}\quad H_A:\ p \gt 0.05
\]

在 **0.05 单侧**显著性水平下，单样本卡方检验，治疗组 **n=150** 时，对 **p=0.05 vs 0.10** 有 **80% 效能**拒绝原假设（印刷 226）。言下之意：如果真有安全性问题，我们希望在 150 例入组前就识别。

> **计算细节**：上述 80% 是正态近似/特定卡方检验下的说法。用精确二项检验、固定临界值，n=150、p0=.05、p1=.10 的效能约 75%；用双侧 .05 的正态近似则需要约 150 例。第 13 讲在 R 中同时展示，提醒「效能数字依赖检验与近似」；不把 80% 当无条件真值（问题 #47）。

**监测频率**（印刷 226–227）：持续监测应频繁；时机取决于风险，可每月、每季度、每半年、按入组数（如每 10 例）、或每个事件后；早期/探索性研究风险更不确定，需要更频繁。

**贝叶斯后验监测示例**（印刷 227）：

- 每 30 例（或每月）正式监测主要安全性事件；
- 看治疗组事件率**超过预期对照率 5% 的概率**；
- 若概率「过高」，例如 **大于 95%**，可暂停/停止入组；
- DSMB 可审阅患者档案，判断额外临床因素。

表 13.3（印刷 227）给出三次 DSMB 会议的示例：

| 会议 | 组 | 事件 | 入组 | 事件率 | 后验概率事件率 >5% |
|---|---|---:|---:|---:|---:|
| 第一次 | A | 1 | 15 | 7% | 0.49 |
| 第一次 | B | 2 | 15 | 13% | 0.82 |
| 第二次 | A | 2 | 30 | 7% | 0.57 |
| 第二次 | B | 4 | 30 | 13% | 0.93 |
| 第三次 | A | 2 | 45 | 4% | 0.36 |
| 第三次 | B | 6 | 45 | 13% | 0.97 |

先验：加权 Beta(0.05W, 0.95W)，**W=5 名受试者**，使先验与 5% 预期率一致且相对无信息。B 组每次事件率都是 13%，但到第三次会议，数据累积到 **97% 后验概率**认为真实事件率 >5%；DSMB 可建议终止入组。

**先验权重的影响**（印刷 227）：

- 更低权重（W=1 或 3 名受试者）→ 更早检出危害；
- 更高权重 → 淡化早期危害信号；
- 先验影响后验，必须预先设定并在方案/SAP 中说明。

> **与频率学派的关系**：这一做法类似 0.05 单侧单样本检验，但解释更直接（「后验概率 >95%」）；先验会影响结果。它不是「客观无先验」的检验；W=5 只是相对无信息，不是没有信息。

```html
<div class="viz" data-viz id="viz-13-bayes">
  <div class="viz-head">
    <p class="viz-title">图 13.1（本讲）　贝叶斯安全性监测：事件率、入组数与后验概率</p>
    <p class="viz-sub">对应原书表 13.3（印刷 227）。固定观测事件率，拖动入组数 n、选择先验权重 W，看后验概率 P(事件率 &gt; 5%) 怎样随数据累积上升；95% 为暂停/终止参考线。曲线按 Beta-binomial 精确计算，不是原书表格逐点重绘。</p>
  </div>
  <div class="viz-body">
    <div class="viz-controls">
      <div class="ctl">
        <label for="v13-rate">观测事件率：<span id="v13-rate-val">13%</span></label>
        <input id="v13-rate" type="range" min="0.01" max="0.30" step="0.01" value="0.13">
      </div>
      <div class="ctl">
        <label for="v13-n">入组数 n：<span id="v13-n-val">15</span></label>
        <input id="v13-n" type="range" min="5" max="60" step="1" value="15">
      </div>
      <div class="ctl">
        <label for="v13-w">先验权重 W（名受试者）</label>
        <select id="v13-w">
          <option value="1">1（更早检出）</option>
          <option value="3">3</option>
          <option value="5" selected>5（表 13.3）</option>
          <option value="10">10（淡化早期信号）</option>
        </select>
      </div>
    </div>
    <div id="v13-bayes" class="chart-scroll"></div>
    <div class="viz-legend">
      <span class="item"><span class="swatch" style="background:var(--series-1)"></span>W=1</span>
      <span class="item"><span class="swatch" style="background:var(--series-2)"></span>W=3</span>
      <span class="item"><span class="swatch" style="background:var(--series-3)"></span>W=5（选中为实线）</span>
      <span class="item"><span class="swatch" style="background:var(--ink-3)"></span>W=10</span>
    </div>
    <div class="viz-readout prose" id="v13-bayes-readout"></div>
  </div>
</div>
<script>
(function () {
  function logGamma(z) {
    var c = [76.18009172947146, -86.50532032941677, 24.01409824083091,
             -1.231739572450155, 0.1208650973866179e-2, -0.5395239384953e-5];
    var x = z, y = z, tmp = x + 5.5;
    tmp -= (x + 0.5) * Math.log(tmp);
    var ser = 1.000000000190015;
    for (var j = 0; j < 6; j++) ser += c[j] / ++y;
    return -tmp + Math.log(2.5066282746310005 * ser / x);
  }
  function betacf(a, b, x) {
    var MAXIT = 200, EPS = 3e-14, FPMIN = 1e-300;
    var qab = a + b, qap = a + 1, qam = a - 1;
    var c = 1, d = 1 - qab * x / qap;
    if (Math.abs(d) < FPMIN) d = FPMIN;
    d = 1 / d;
    var h = d;
    for (var m = 1; m <= MAXIT; m++) {
      var m2 = 2 * m;
      var aa = m * (b - m) * x / ((qam + m2) * (a + m2));
      d = 1 + aa * d; if (Math.abs(d) < FPMIN) d = FPMIN;
      c = 1 + aa / c; if (Math.abs(c) < FPMIN) c = FPMIN;
      d = 1 / d; h *= d * c;
      aa = -(a + m) * (qab + m) * x / ((a + m2) * (qap + m2));
      d = 1 + aa * d; if (Math.abs(d) < FPMIN) d = FPMIN;
      c = 1 + aa / c; if (Math.abs(c) < FPMIN) c = FPMIN;
      d = 1 / d;
      var del = d * c; h *= del;
      if (Math.abs(del - 1) < EPS) break;
    }
    return h;
  }
  function betai(a, b, x) {
    if (x <= 0) return 0;
    if (x >= 1) return 1;
    var bt = Math.exp(logGamma(a + b) - logGamma(a) - logGamma(b) +
                      a * Math.log(x) + b * Math.log(1 - x));
    if (x < (a + 1) / (a + b + 2)) return bt * betacf(a, b, x) / a;
    return 1 - bt * betacf(b, a, 1 - x) / b;
  }
  function postProb(n, rate, W) {
    // 用期望事件数 n*p 让曲线平滑；表 13.3 的整数计数在读数中另注。
    var x = n * rate;
    var a = 0.05 * W + x, b = 0.95 * W + n - x;
    return { x: x, p: 1 - betai(a, b, 0.05) };
  }
  function init() {
    var host = document.getElementById("viz-13-bayes");
    var canvas = document.getElementById("v13-bayes");
    if (!host || !canvas || !window.Cases) return;
    var C = window.Cases;
    var rateIn = document.getElementById("v13-rate");
    var nIn = document.getElementById("v13-n");
    var wIn = document.getElementById("v13-w");
    var rateVal = document.getElementById("v13-rate-val");
    var nVal = document.getElementById("v13-n-val");
    var read = document.getElementById("v13-bayes-readout");
    var COL = { "1": "var(--series-1)", "3": "var(--series-2)",
                "5": "var(--series-3)", "10": "var(--ink-3)" };
    function draw() {
      var rate = +rateIn.value, n = +nIn.value, W = wIn.value;
      rateVal.textContent = (100 * rate).toFixed(0) + "%";
      nVal.textContent = n;
      var chart = new C.Chart(canvas, {
        height: 340,
        margin: { top: 20, right: 22, bottom: 52, left: 62 },
        xDomain: [5, 60], yDomain: [0, 1],
        xTickValues: [5, 15, 25, 35, 45, 55],
        yTickValues: [0, 0.2, 0.4, 0.6, 0.8, 1],
        xFormat: function (v) { return v.toFixed(0); },
        yFormat: function (v) { return v.toFixed(1); },
        xLabel: "入组数 n →", yLabel: "P(事件率 > 5% | 数据) →"
      }).setScales([], []).axes();
      chart.hline(0.95, { color: "var(--line-strong)", dash: "4 4" });
      ["1", "3", "5", "10"].forEach(function (key) {
        var pts = [];
        for (var m = 5; m <= 60; m++) {
          pts.push([m, postProb(m, rate, +key).p]);
        }
        chart.line(pts, {
          color: COL[key],
          width: key === W ? 2.8 : 1.5,
          dash: key === W ? "none" : "4 4",
          opacity: key === W ? 1 : 0.75
        });
      });
      var cur = postProb(n, rate, +W);
      chart.vline(n, { color: "var(--series-2)", dash: "4 4" });
      chart.dots([[n, cur.p]], { color: "var(--series-2)", r: 5 });
      var stop = cur.p >= 0.95 ? "达到 95% 参考线：DSMB 可考虑暂停/终止入组（仍需临床判断）。" :
        "未达 95%：继续监测；后验概率会随数据累积上升。";
      read.innerHTML = "<b>n=" + n + "，期望事件 " + cur.x.toFixed(1) + " 例（" + (100 * rate).toFixed(0) +
        "%），W=" + W + "。</b> 后验 <b>P(事件率 &gt; 5%)= " + cur.p.toFixed(3) + "</b>。" +
        stop +
        " 表 13.3 的 B 组：n=15/30/45（事件 2/4/6，率 13%，W=5）对应后验约 0.82/0.93/0.97；本图用期望事件数 n*p 画平滑曲线，因而读数与整数计数表略有差异。" +
        " <br><b>读法：</b>同一 13% 事件率下，n 越大后验越接近 1；W 越小，早期后验越极端（更早报警），W 越大越保守。95% 是书中的示例阈值，不是通用法规；实际阈值要与临床/统计/监管共同预设。";
    }
    [rateIn, nIn].forEach(function (s) { s.addEventListener("input", draw); });
    wIn.addEventListener("change", draw);
    draw();
  }
  (window.__viz = window.__viz || []).push(init);
})();
</script>
```

> **图 13.1 读法**：把 n 拖到 15、W=5、率 13%，后验约 0.82；拖到 45，后验约 0.97，跨过 95% 线。把 W 切到 1，早期后验更高；切到 10，早期更低。注意「事件率固定 13%」是教学简化；真实试验的事件率会随数据变化，不能把曲线当作预测。

### 13.3.3　正式安全性停止规则：SHINE 案例

**SHINE 试验**（印刷 227–228）：

- 比较缺血性卒中患者的**强化血糖监测**与**标准滑动量表监测**；入组为入院时高血压或已知 2 型糖尿病；
- 主要疗效终点：90 天改良 Rankin 量表功能结局；
- 除收集 90 天所有 AE 外，密切监测强化组治疗期间**严重低血糖（<40 mg/dL）**与 90 天内**全因死亡**；
- 基于文献：标准组严重低血糖预期 **0**，标准组全因死亡预期 **14%**；
- 不希望强化组严重低血糖超过 **4%**（绝对风险差 4%）；希望全因死亡**无差异**（绝对风险差 0%）；
- 入组前与 DSMB 在安全性监测计划中约定：若任一时刻
  1. 两组严重低血糖风险差的 **95% CI 下限 >4%**，或
  2. 全因死亡未校正 **RR 的 95% CI 下限 >1**，
  
  DSMB 考虑因危害停止。

表 13.4（印刷 228）给出模拟的停止准则事件数：

| 每组 n | 对照组事件 (%) | 试验组事件 (%) | 风险差 Δ | Δ 的 95% CI 下限 |
|---:|---:|---:|---:|---:|
| 50 | 0 (0%) | 7 (14%) | 14% | 4.4% |
| 50 | 1 (2%) | 9 (18%) | 16% | 4.7% |
| 100 | 0 (0%) | 10 (10%) | 10% | 4.1% |
| 100 | 2 (2%) | 14 (14%) | 12% | 4.7% |
| 200 | 0 (0%) | 16 (8%) | 8% | 4.2% |
| 200 | 4 (2%) | 22 (11%) | 9% | 4.2% |
| 500 | 0 (0%) | 31 (6.2%) | 6.2% | 4.1% |
| 500 | 10 (2%) | 45 (9%) | 7% | 4.2% |
| 700 | 0 (0%) | 41 (6%) | 6% | 4.1% |
| 700 | 14 (2%) | 59 (8.4%) | 6.4% | 4.1% |

> **读法**：表中风险差是直接相减（如 7/50=14% vs 0/50=0，Δ=14%）；95% CI 下限用正态近似（未校正）计算。停止规则不是「点估计超过 4%」，而是**置信区间下限**超过 4%——更保守，避免因随机波动过早停止。全因死亡规则同理：RR 的 CI 下限 >1 才触发。

**SHINE 的教训**：

- 停止规则要在入组前与 DSMB 约定，不能看到数据后再定；
- 用 **CI 下限**而不是点估计，降低「随机高点」误停；
- 两条规则分别针对不同事件，不能用一个复合指标替代；
- 模拟表 13.4 帮助 DSMB 预判「需要多少事件才会触发」，但模拟设定要写清楚。

### 13.3.4　安全性分析的检验效能

多数小型试验**不是**为检出组间安全性差异设计的；检出小差异所需样本量不可行（印刷 228）。中小规模研究对主要安全性结局的两组头对头比较很可能效能不足。

图 13.1（印刷 229）展示 **80% 效能、单侧 α=0.05、每组 n=50** 时的最小可检出差异：

- A：两样本比例检验；
- B：单样本比例检验；
- 上排/左轴：最小可检出**绝对差**；下排/右轴：最小可检出**相对危险度**。

书中的例子：

- 两样本、对照 5%，真实治疗 **24%**，绝对增加 **19%**，RR 接近 **5** 才有 80% 效能；
- 单样本、对照 5%，真实治疗 **20%**，绝对增加 **15%**，RR 接近 **4** 才有 80% 效能；
- 这么大幅度的增加在临床上很难接受——所以小试验通常无法「排除」重要危害。

> **计算核对（重要）**：用标准正态近似，一组 n=50、单侧 α=.05、80% 效能：
> - 两样本，p0=.05 → p1≈.213（MDE 16.3%，RR 4.26）；
> - **若按双侧 α=.05（等价单侧 .025）→ p1≈.240（MDE 19.0%，RR 4.80）**，正好对应书里的 24%/19%；
> - 单样本，p0=.05 → p1≈.127（MDE 7.7%，RR 2.53），不是书里的 20%/15%。
>
> 因此图 13.1 的标题写「one-sided」但两样本示例数字更像**双侧 .05**；单样本 20% 也与 n=50 的标准计算不一致。第 13 讲保留书中数字作教学情境，同时用 R/JS 给出标准计算，提醒读者不要盲目复用（问题 #47）。

```html
<div class="viz" data-viz id="viz-13-mde">
  <div class="viz-head">
    <p class="viz-title">图 13.2（本讲）　最小可检出差异：样本量、对照率与检验类型</p>
    <p class="viz-sub">对应原书图 13.1（印刷 229）。拖动每组样本量 n、对照事件率 p0，切换两样本/单样本与单侧/双侧，看 80% 效能下的最小可检出绝对差。曲线为正态近似教学计算，不是原书数据点。</p>
  </div>
  <div class="viz-body">
    <div class="viz-controls">
      <div class="ctl">
        <label for="v13-test">检验类型</label>
        <select id="v13-test">
          <option value="two" selected>两样本比例检验</option>
          <option value="one">单样本比例检验</option>
        </select>
      </div>
      <div class="ctl">
        <label for="v13-side">显著性侧别</label>
        <select id="v13-side">
          <option value="one" selected>单侧 α=0.05</option>
          <option value="two">双侧 α=0.05</option>
        </select>
      </div>
      <div class="ctl">
        <label for="v13-n2">每组 n：<span id="v13-n2-val">50</span></label>
        <input id="v13-n2" type="range" min="10" max="200" step="5" value="50">
      </div>
      <div class="ctl">
        <label for="v13-p0">对照事件率 p0：<span id="v13-p0-val">5%</span></label>
        <input id="v13-p0" type="range" min="0.01" max="0.30" step="0.01" value="0.05">
      </div>
    </div>
    <div id="v13-mde" class="chart-scroll"></div>
    <div class="viz-readout prose" id="v13-mde-readout"></div>
  </div>
</div>
<script>
(function () {
  var Z = { one: 1.6448536269514722, two: 1.959963984540054 };
  var ZB = 0.8416212335729143;
  function powerAt(p1, p0, n, type, side) {
    var se = type === "two"
      ? Math.sqrt((p0 * (1 - p0) + p1 * (1 - p1)) / n)
      : Math.sqrt(p0 * (1 - p0) / n);
    return 0.5 * (1 + erf(((p1 - p0) / se - Z[side]) / Math.sqrt(2)));
  }
  function erf(x) {
    var sign = x < 0 ? -1 : 1; x = Math.abs(x);
    var a1 = 0.254829592, a2 = -0.284496736, a3 = 1.421413741,
        a4 = -1.453152027, a5 = 1.061405429, p = 0.3275911;
    var t = 1 / (1 + p * x);
    var y = 1 - (((((a5 * t + a4) * t + a3) * t + a2) * t + a1) * t) * Math.exp(-x * x);
    return sign * y;
  }
  function mde(p0, n, type, side) {
    var lo = p0 + 0.0001, hi = 0.999;
    var f = function(p1) { return powerAt(p1, p0, n, type, side) - 0.80; };
    if (f(lo) > 0) return null;
    if (f(hi) < 0) return null;
    for (var i = 0; i < 60; i++) {
      var mid = (lo + hi) / 2;
      if (f(mid) >= 0) hi = mid; else lo = mid;
    }
    return (lo + hi) / 2;
  }
  function init() {
    var host = document.getElementById("viz-13-mde");
    var canvas = document.getElementById("v13-mde");
    if (!host || !canvas || !window.Cases) return;
    var C = window.Cases;
    var testIn = document.getElementById("v13-test");
    var sideIn = document.getElementById("v13-side");
    var nIn = document.getElementById("v13-n2");
    var pIn = document.getElementById("v13-p0");
    var nVal = document.getElementById("v13-n2-val");
    var pVal = document.getElementById("v13-p0-val");
    var read = document.getElementById("v13-mde-readout");
    function draw() {
      var type = testIn.value, side = sideIn.value, n = +nIn.value, p0 = +pIn.value;
      nVal.textContent = n;
      pVal.textContent = (100 * p0).toFixed(0) + "%";
      var chart = new C.Chart(canvas, {
        height: 340,
        margin: { top: 20, right: 22, bottom: 52, left: 66 },
        xDomain: [0.01, 0.30], yDomain: [0, 0.50],
        xTickValues: [0.01, 0.05, 0.10, 0.15, 0.20, 0.25, 0.30],
        yTickValues: [0, 0.1, 0.2, 0.3, 0.4, 0.5],
        xFormat: function (v) { return (100 * v).toFixed(0) + "%"; },
        yFormat: function (v) { return (100 * v).toFixed(0) + "%"; },
        xLabel: "对照事件率 p0 →",
        yLabel: "最小可检出绝对差（80% 效能）→"
      }).setScales([], []).axes();
      var pts = [];
      for (var x = 0.01; x <= 0.3001; x += 0.005) {
        var m = mde(x, n, type, side);
        if (m !== null) pts.push([x, m - x]);
      }
      chart.line(pts, { color: "var(--series-1)", width: 2.4 });
      var cur = mde(p0, n, type, side);
      var delta = cur === null ? null : cur - p0;
      if (delta !== null) {
        chart.vline(p0, { color: "var(--series-2)", dash: "4 4" });
        chart.dots([[p0, delta]], { color: "var(--series-2)", r: 5 });
      }
      var p1 = cur;
      var note = "";
      if (n === 50 && Math.abs(p0 - 0.05) < 0.005) {
        note = " 书里图 13.1 A 的示例（n=50、p0=5%）：24%/19%/RR≈5；把侧别切到「双侧 α=.05」时标准计算给 p1≈24.0%、MDE≈19.0%，与书对齐；单侧标准给 p1≈21.3%、MDE≈16.3%。B 的 20%/15% 与 n=50 的标准单样本计算（p1≈12.7%、MDE≈7.7%）不一致。";
      }
      read.innerHTML = "<b>" + (type === "two" ? "两样本" : "单样本") + "，" +
        (side === "one" ? "单侧 α=.05" : "双侧 α=.05") + "，n=" + n + "，p0=" +
        (100 * p0).toFixed(0) + "%。</b> " +
        (cur === null ? "该设定下 80% 效能无法达到（曲线超出图轴）。" :
          "最小可检出绝对差≈<b>" + (100 * delta).toFixed(1) + "%</b>；对应 p1≈<b>" +
          (100 * p1).toFixed(1) + "%</b>，RR≈<b>" + (p1 / p0).toFixed(2) + "</b>。") +
        " <br><b>读法：</b>n 越小、p0 越接近 0 或 1，MDE 越大；单样本通常比两样本更「敏感」（同样的 n 只需更小的绝对差），因为它没有对照组的抽样不确定性，但这只在「对照率被当作固定基准」时成立。" + note;
    }
    [nIn, pIn].forEach(function (s) { s.addEventListener("input", draw); });
    [testIn, sideIn].forEach(function (s) { s.addEventListener("change", draw); });
    draw();
  }
  (window.__viz = window.__viz || []).push(init);
})();
</script>
```

> **图 13.2 读法**：n=50、p0=5%、两样本、单侧，标准 MDE 约 16.3%；切到双侧约 19.0%。单样本曲线更低（约 7.7%），但单样本设计必须有一个可信的外部对照率；否则「省掉的对照」会以偏倚的形式回来。把 n 拉到 200，MDE 明显下降，但仍可能远高于临床上可接受的危害增加。

### 13.3.5　安全性分析的 Ⅰ 类错误率

多次查看数据会增加「即使没有差异也发现统计学显著」的概率（印刷 228–229）。但安全性监测的目标是**量化风险**，多重性顾虑相对较小；因此：

- Ⅰ 类错误膨胀要考虑，但**不应过于保守**；
- 例如所有安全性分析统一用 p=0.01，可缓解多重性顾虑，但不必严格控 familywise error；
- 也可侧重**估计**而非假设检验，帮助识别效能不足的危害；
- 大型试验可用**成组序贯/α 消耗函数**保护预期安全性结局的 Ⅰ 类错误，尤其防止早期「随机高点」导致过早停止；
- 提前停止的试验往往高估真实治疗效应；安全性监测需要**统计 + 临床**共同判断。

> **权衡**：安全性监测不是确证性疗效检验。太保守会漏掉危害，太宽松会因随机波动误停。书里建议「合理调整、不追求严格 FWER」；实际阈值应由 DSMB 章程、事件严重性、风险/获益和监管沟通共同决定。

## 13.4　呈现安全性数据的图形方法

### 13.4.1　火山图与森林图

**火山图**（图 13.2，印刷 231）同时展示安全性数据的多个特征：

- 每个气泡 = 一个按 MedDRA 首选术语分类的 AE；
- 气泡大小 = 试验中该事件总数；
- x 轴 = 两组事件比例之差（风险差）；
- y 轴 = 两组比例比较的**未调整 p 值**，取 **−log10**；
- y=1 等价 p=0.10；气泡越高，p 越小、差异越极端；
- 变体：x 轴用风险比/比值比；p 值做多重性调整；y 轴按原始 p 反向排列；
- SAS/R/Stata 均有火山图代码。

**森林图**（图 13.3，印刷 232）：

- y 轴列出每个 MedDRA 分类 AE；
- x 轴显示**风险差 + 95% CI**；
- 也可用 OR、HR、RR 替代风险差；
- CI 排除垂直参考线（风险差为 0）时，提示统计学显著潜在信号；
- 适合快速看「哪些事件在一组更多、哪些 CI 跨 0」。

> **读法**：火山图和森林图都是**未调整/描述性**展示，不是确证性检验。气泡多、p 小不自动等于因果；多重性、事件定义、报告质量、样本量都要一起看。图形用于 DSMB 发现信号，不是替代临床判断。

```html
<div class="viz" data-viz id="viz-13-volcano">
  <div class="viz-head">
    <p class="viz-title">图 13.3（本讲）　火山图：风险差、p 值与事件总量</p>
    <p class="viz-sub">对应原书图 13.2（火山图）与图 13.3（森林图）的展示逻辑。气泡 = 一个 AE；x = 治疗组−对照组风险差；y = −log10(未调整双侧 p)；气泡大小 = 两组事件总数。数据是明确标注的教学构造（每组 200 例），不是原书示例数据。图中只标注当前选择，其余气泡可用下拉查看。</p>
  </div>
  <div class="viz-body">
    <div class="viz-controls">
      <div class="ctl">
        <label for="v13-ae">查看不良事件</label>
        <select id="v13-ae">
          <option value="0">恶心</option>
          <option value="1">头痛</option>
          <option value="2">头晕</option>
          <option value="3">皮疹</option>
          <option value="4">ALT 升高</option>
          <option value="5">高血压</option>
          <option value="6">疲劳</option>
          <option value="7">呕吐</option>
          <option value="8">贫血</option>
          <option value="9">便秘</option>
        </select>
      </div>
      <div class="ctl">
        <label for="v13-thr">信号阈值（未调整 p）</label>
        <select id="v13-thr">
          <option value="0.10" selected>p &lt; 0.10</option>
          <option value="0.05">p &lt; 0.05</option>
        </select>
      </div>
    </div>
    <div id="v13-volcano" class="chart-scroll"></div>
    <div class="viz-legend">
      <span class="item"><span class="swatch dot" style="background:var(--series-3)"></span>低于阈值（信号）</span>
      <span class="item"><span class="swatch dot" style="background:var(--series-1)"></span>未达阈值</span>
      <span class="item"><span class="swatch dot" style="background:var(--series-2)"></span>当前选择</span>
    </div>
    <div class="viz-readout prose" id="v13-volcano-readout"></div>
  </div>
</div>
<script>
(function () {
  var AE = [
    { name: "恶心", x1: 30, x0: 15 },
    { name: "头痛", x1: 22, x0: 18 },
    { name: "头晕", x1: 12, x0: 10 },
    { name: "皮疹", x1: 14, x0: 6 },
    { name: "ALT↑", x1: 18, x0: 8 },
    { name: "高血压", x1: 10, x0: 12 },
    { name: "疲劳", x1: 25, x0: 20 },
    { name: "呕吐", x1: 12, x0: 5 },
    { name: "贫血", x1: 8, x0: 4 },
    { name: "便秘", x1: 15, x0: 7 }
  ];
  var N = 200;
  function erf(x) {
    var sign = x < 0 ? -1 : 1; x = Math.abs(x);
    var a1 = 0.254829592, a2 = -0.284496736, a3 = 1.421413741,
        a4 = -1.453152027, a5 = 1.061405429, p = 0.3275911;
    var t = 1 / (1 + p * x);
    var y = 1 - (((((a5 * t + a4) * t + a3) * t + a2) * t + a1) * t) * Math.exp(-x * x);
    return sign * y;
  }
  function pTwoProp(x1, x0) {
    var p = (x1 + x0) / (2 * N);
    var se = Math.sqrt(p * (1 - p) * (2 / N));
    if (se === 0) return 1;
    var z = (x1 - x0) / N / se;
    return 2 * (1 - 0.5 * (1 + erf(Math.abs(z) / Math.sqrt(2))));
  }
  function init() {
    var host = document.getElementById("viz-13-volcano");
    var canvas = document.getElementById("v13-volcano");
    if (!host || !canvas || !window.Cases) return;
    var C = window.Cases;
    var aeIn = document.getElementById("v13-ae");
    var thrIn = document.getElementById("v13-thr");
    var read = document.getElementById("v13-volcano-readout");
    var LAB = [
      { dx: 8, dy: -10, anchor: "start" }, { dx: 8, dy: 10, anchor: "start" },
      { dx: 8, dy: 12, anchor: "start" }, { dx: -8, dy: -8, anchor: "end" },
      { dx: 8, dy: -10, anchor: "start" }, { dx: 8, dy: 12, anchor: "start" },
      { dx: 8, dy: -10, anchor: "start" }, { dx: 8, dy: -14, anchor: "start" },
      { dx: 8, dy: -8, anchor: "start" }, { dx: 8, dy: 14, anchor: "start" }
    ];
    function draw() {
      var idx = +aeIn.value, thr = +thrIn.value;
      var chart = new C.Chart(canvas, {
        height: 360,
        margin: { top: 24, right: 26, bottom: 54, left: 62 },
        xDomain: [-0.03, 0.11], yDomain: [0, 2.0],
        xTickValues: [-0.03, 0, 0.03, 0.06, 0.09],
        yTickValues: [0, 0.5, 1.0, 1.5, 2.0],
        xFormat: function (v) { return v.toFixed(2); },
        yFormat: function (v) { return v.toFixed(1); },
        xLabel: "风险差（治疗组 − 对照组）→",
        yLabel: "−log10(未调整 p) →"
      }).setScales([], []).axes();
      chart.vline(0, { color: "var(--line-strong)", dash: "2 4" });
      chart.hline(-Math.log10(thr), { color: "var(--line-strong)", dash: "4 4" });
      chart.text(chart.x(0.108), chart.y(-Math.log10(thr)) - 7,
                 "阈值 p=" + thr.toFixed(2), { anchor: "end", size: 9, color: "var(--ink-3)" });
      AE.forEach(function (d, i) {
        var rd = (d.x1 - d.x0) / N;
        var p = pTwoProp(d.x1, d.x0);
        var y = -Math.log10(p);
        var signal = p < thr;
        var selected = i === idx;
        var color = selected ? "var(--series-2)" : (signal ? "var(--series-3)" : "var(--series-1)");
        chart.dots([[rd, y]], { color: color, r: 3.5 + (d.x1 + d.x0) / 18, opacity: selected ? 1 : 0.85 });
        if (selected) {
          var L = LAB[i];
          chart.text(chart.x(rd) + L.dx, chart.y(y) + L.dy, d.name,
                     { size: 10, color: "var(--series-2)", anchor: L.anchor });
        }
      });
      var d = AE[idx], rd = (d.x1 - d.x0) / N;
      var p = pTwoProp(d.x1, d.x0), y = -Math.log10(p);
      var signal = p < thr;
      read.innerHTML = "<b>" + d.name + "：</b> 治疗组 " + (100 * d.x1 / N).toFixed(1) +
        "%（" + d.x1 + "/" + N + "），对照组 " + (100 * d.x0 / N).toFixed(1) +
        "%（" + d.x0 + "/" + N + "），风险差 <b>" + (100 * rd).toFixed(1) +
        " 个百分点</b>；未调整 p≈<b>" + p.toFixed(3) + "</b>，−log10 p≈" + y.toFixed(2) +
        "，两组事件总数 " + (d.x1 + d.x0) + "。" +
        (signal ? " <b>低于当前阈值，图上标为信号。</b>" : " <b>未达当前阈值。</b>") +
        " <br><b>读法：</b>把阈值切到 p&lt;0.05，皮疹/呕吐/便秘会退出信号区，只剩恶心/ALT 升高。这里 p 是两组比例 z 检验的未调整双侧 p，没有多重性校正、没有协变量调整；气泡大小只是事件总数，不是权重。森林图则把每个 AE 的风险差和 95% CI 画成水平线，CI 不含 0 才提示潜在信号。数据为教学构造，不是原书图 13.2/13.3 的数据。";
    }
    aeIn.addEventListener("change", draw);
    thrIn.addEventListener("change", draw);
    draw();
  }
  (window.__viz = window.__viz || []).push(init);
})();
</script>
```

> **图 13.3 读法**：阈值 p<0.10 时，恶心、皮疹、ALT↑、呕吐、便秘都在线上；切到 p<0.05，只剩恶心与 ALT↑。这正是「阈值选择会改变你看到的信号」；书里强调多重性/调整要合理，不能把未调整 p 当因果。森林图更适合看 CI 是否跨 0；火山图适合同时扫很多 AE。

### 13.4.2　热图

定量安全性数据（实验室值、生命体征、ECG）应按**等级**汇总，重点看**极端观察值**而非组均值（印刷 231–232）：

- 中心实验室提供正常/低/高参考限与警戒值；
- 无标准参考范围时，可用样本分位数（第 5、95 百分位）或临床基准；
- 把定量值转成「低/正常/高/高警戒」等分类，用**变化表/热图**追踪自基线变化；
- 热图适合纵向、等级数据，不必先汇总。

**NET-PD LS-1 案例**（印刷 232）：

- 肌酸 vs 安慰剂；肌酐升高是预期之内；
- 箱须图显示组均值略升，但离群值难分辨（图 13.4A）；
- 热图清楚显示肌酸组大多数患者首次访视肌酐升高（图 13.4B）；
- 分类：High Alert / High / Normal / Low / Low Alert；阴影为正常范围。

> **为什么热图有用**：组均值会把「少数人极端升高」平均掉；热图保留个体/时间格局，更容易看到「同一组、同一时间、同一方向」的移动。

### 13.4.3　个体患者水平档案

NET-PD LS-1 为保护盲态，中心实验室只在肌酐超过警戒值时通知研究者；方案规定受试者层面停止规则：肌酐 **>2** 则停药但继续随访（印刷 232–233）。试验早期，**500 例中 7 例**出现警戒值，全部在同一治疗组。

**哨兵事件**（sentinel event）应触发强化监测（印刷 233）：

- 早期安全性数据触发：DSMB 增补肾脏病学家、增设受试者层面停止准则（如较基线翻倍）、非计划实验室采集、按性别/年龄组监测、权衡肌酐升高是否妨碍真正肾脏问题诊断；
- 图 13.5（印刷 234）是患者档案示例：患者信息、时间线、AE 表、肌酐/eGFR 图、尿检等；
- 档案帮助 DSMB 看「事件发生的时间、严重度、相关性、SAE、实验室趋势」，而不只是计数。

> **读法**：个体患者档案是安全性监测的「显微镜」；汇总表是「望远镜」。两者要配合：汇总发现信号，档案判断信号是否真实、是否与药物相关、是否有可管理的临床路径。

## 13.5　小结

书里的总结（印刷 235）：

- 安全性信号检出与决策贯穿临床试验各阶段，需要周密规划与监测；
- 知道干预预期、疾病预期，预设特别关注事件，权衡风险/获益；
- 改进检出：一致的数据收集（报告诊断而非症状）、医学编码词典；
- AE 表应合并相近事件；关键安全性事件用复合指标提高效能；
- 多重比较调整要合理，避免漏检安全性问题；
- 停止规则一般是**指导原则**，不是强制命令；最终决策结合临床与统计；
- 与研究干预可能相关的意外 SAE 应促使 DSMB 加强对同类事件的监测；
- 书中多个案例显示，意外事件会导致监测活动或方案改变。

> **一句话**：安全性监测不是「算一个 p 值」，而是**持续收集、编码、汇总、看图、判断、行动**的循环；统计方法只占其中一环，但缺了它，其他环就没有可重复的尺度。

## 章节回顾

| 主题 | 关键问题 | 本讲工具 |
|---|---|---|
| 早期剂量 | MTD ≠ 安全剂量；DLT 目标不等于单一事件阈值 | 去铁胺 ICH |
| 后期信号 | 预期可管理事件 vs 真正致命信号 | ALIAS |
| 监测计划 | 七步：预判→定义→预期率→担忧阈值→样本量/α→统计途径→意外事件 | 表 13.1 |
| 采集 | 被动 vs 前瞻；MedDRA；中央裁定 | 表 13.2 |
| 治理 | DSMB 独立、盲态、频率、揭盲 | 13.2.3 |
| 分析人群 | as-treated、人年/风险集 | 13.3.1 |
| 贝叶斯监测 | 后验 P(率 >5%)、W、95% | 表 13.3 |
| 停止规则 | CI 下限而非点估计 | SHINE/表 13.4 |
| 效能 | 小样本 MDE 很大 | 图 13.1 |
| Ⅰ 类错误 | 多次查看；合理调整，不追求严格 FWER | 13.3.5 |
| 图形 | 火山/森林/热图/患者档案 | 13.4 |

## 项目复核清单

1. **安全性目标是否写成「检出危害」而非「证明安全」？** 有没有把 p>0.05 当安全证据？
2. **预期率是否区分疾病 vs 干预？** 对照率来源、人群基线、老药新用/新靶点。
3. **担忧阈值是否预设？** RR 2/3、绝对 5%/10%、风险/获益；是否有临床共识。
4. **安全性结局定义是否可操作？** 表 13.2 式定义、中心裁定、诊断而非症状。
5. **采集方式是否适合事件？** 被动 vs 前瞻；AESI 是否有专门访谈/CRF。
6. **MedDRA 编码是否合并相近术语？** 身体系统太宽、首选术语拆分、复合指标。
7. **SAE 报告是否过度/不足？** 只盯 SAE 会漏相关非严重事件；现行法规是否更新。
8. **DSMB 章程是否完整？** 独立性、盲态/揭盲、会议频率（至少半年）、报告格式、防火墙。
9. **安全性分析人群/分母是否正确？** as-treated、交叉按实际治疗、人年/风险集。
10. **统计监测是否预设？** 单样本/贝叶斯、后验阈值、停止规则、模拟表。
11. **停止规则是否用 CI 下限/后验概率而非点估计？** 是否与 DSMB 预设。
12. **效能是否评估？** 小样本 MDE 是否大到无法接受；是否应侧重估计。
13. **多重性策略是否合理？** 统一 p=.01 / 成组序贯 / α 消耗；是否过保守或过宽松。
14. **图形是否辅助而非替代判断？** 火山/森林/热图/患者档案的未调整性质。
15. **意外事件是否有触发机制？** 哨兵事件 → 强化监测 → 方案修订。
16. **监管沟通是否足够？** FDA/EMA/NMPA 最新要求、SAE 报告、DSMB 章程。

## 练习

<div class="exercise">
<div class="ex-num">练习 13.1　「证明安全」的统计错误</div>
<p>为什么 p 值大于 0.05 不能证明干预安全？安全性目标应该怎样表述？</p>
<details><summary>展开答案</summary>
<div>
<p>p>0.05 只是「未拒绝原假设」，不能证明原假设为真；小样本尤其可能因效能不足而漏掉真实危害。安全性目标应写成「识别潜在危害/检出危害」，最好结果只能声明「未发现安全性问题」，而不是「证明安全」。</p>
</div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 13.2　表 13.1 七步</div>
<p>列出安全性监测计划的七个步骤，并说明「预期率」为什么要区分疾病与干预。</p>
<details><summary>展开答案</summary>
<div>
<p>①预判潜在危害；②定义安全性结局；③确定药物组/对照组预期发生率；④定义临床上令人担忧的升高；⑤考虑样本量/Ⅰ 类错误；⑥定义监测统计途径；⑦警惕意外事件。疾病本身也会产生事件；若把疾病基线当成药物风险，会高估或低估；若忽略新人群基线差异，预期率会错。</p>
</div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 13.3　去铁胺 ICH 案例</div>
<p>CRM 的目标 DLT 概率、20 例、MTD 62 mg/kg/day、2/6 DLT、Ⅱ 期 42 例、ARDS 6/21、iDEF 32 mg/kg/day 与 1.4% 各说明什么？</p>
<details><summary>展开答案</summary>
<div>
<p>CRM 用 0.4 的 DLT 目标概率估计 MTD；20 例后收敛，MTD=62 mg/kg/day；6 例 MTD 中 2 例 DLT。Ⅱ 期 42 例随机后 DSMB 发现 ARDS 6/21（28.6%），试验终止；40% MTD 阈值是广义毒性，不是 ARDS 阈值。iDEF 改为 32 mg/kg/day 连用 3 天、排除 ARDS 高风险，ARDS 降到 1.4%。说明 MTD 不等于安全剂量，Ⅱ 期应探索多剂量。</p>
</div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 13.4　ALIAS 案例</div>
<p>ALIAS 的剂量、主要结局、预期风险、434 例暂停、非盲审阅与 Part 2 各说明什么？</p>
<details><summary>展开答案</summary>
<div>
<p>2 g/kg 25% 人血白蛋白，缺血性卒中 5 小时内；主要结局为 90 天 mRS/NIHSS 复合；预期 12–14% 轻中度肺水肿/CHF；434 例后因白蛋白组死亡率升高暂停；非盲审阅认为 CHF/肺水肿可用利尿剂管理、与早期死亡无直接关联；采用更严格入选、液体监测与安全性监测后以 ALIAS Part 2 重启。说明后期也可能出现意外信号，方案修订可作安全性响应。</p>
</div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 13.5　被动 vs 前瞻采集</div>
<p>被动采集有什么四个问题？MedDRA 编码为什么可能漏信号？表 13.2 的操作性定义有什么作用？</p>
<details><summary>展开答案</summary>
<div>
<p>问题：同一事件拆成多个症状；身体系统分类太宽；相似事件编码成不同首选术语；只盯 SAE 会漏相关非严重事件。MedDRA 编码若中心报告不一致/术语拆分，频率被稀释。表 13.2 通过可重复的 ICH 定义（影像/手术/尸检、症状、部位）标准化计数，减少中心间差异。</p>
</div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 13.6　SAE 与 DSMB</div>
<p>SAE 的定义是什么？为什么只关注 SAE 频率会漏安全性信号？DSMB 为什么是关键？</p>
<details><summary>展开答案</summary>
<div>
<p>SAE 导致死亡、危及生命、住院、残疾/永久损伤、先天异常/出生缺陷，或需医学/外科干预防止上述结局。相关事件不一定构成 SAE；只盯 SAE 会漏掉相关但非严重的事件。DSMB 通常是唯一能在试验期间查看按治疗组汇总事件率的独立科学团体，因此是中途发现信号的关键；它可完全/部分盲态，适当时可揭盲。</p>
</div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 13.7　表 13.3 贝叶斯后验</div>
<p>W=5 的 Beta(0.05W,0.95W) 先验下，B 组第一次 2/15、第二次 4/30、第三次 6/45 的后验概率约为多少？为什么事件率相同但概率上升？W 变小/变大会怎样？</p>
<details><summary>展开答案</summary>
<div>
<p>约 0.82、0.93、0.97。事件率都是 13%，但 n 增大，后验方差变小，P(率>5%) 更接近 1。W 变小（1/3）早期后验更极端、更早报警；W 变大（10）早期信号被淡化。先验必须在方案中预设。</p>
</div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 13.8　SHINE 停止规则</div>
<p>SHINE 的两条停止规则是什么？为什么用 95% CI 下限而不是点估计？表 13.4 的 Δ 与下限如何算？</p>
<details><summary>展开答案</summary>
<div>
<p>①严重低血糖风险差 95% CI 下限 >4%；②全因死亡未校正 RR 的 95% CI 下限 >1。用 CI 下限更保守，降低随机高点误停。表 13.4 的 Δ 是两组事件率直接相减；下限用正态近似（如 7/50 vs 0/50，Δ=14%，下限≈4.4%）。</p>
</div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 13.9　效能与 Ⅰ 类错误</div>
<p>为什么小样本安全性比较通常效能不足？图 13.1 的 24%/19% 与单侧/双侧有什么关系？安全性多重性为什么不应过保守？</p>
<details><summary>展开答案</summary>
<div>
<p>检出小差异所需样本量不可行，n=50/组只能检出很大的绝对差（书例 19%）。标准两样本单侧 α=.05 给 p1≈21.3%（MDE 16.3%），双侧 α=.05 给 p1≈24.0%（MDE 19.0%），书例更接近双侧；单样本 20% 也与 n=50 标准计算不一致（问题 #47）。安全性监测以量化风险为目标，过度保守会漏危害；可用统一 p=.01、估计导向或成组序贯/α 消耗，但需预设。</p>
</div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 13.10　图形与设计复核</div>
<p>火山图、森林图、热图、个体患者档案各展示什么？为一项安全性监测计划列出至少八项复核问题。</p>
<details><summary>展开答案</summary>
<div>
<p>火山图：风险差 vs −log10 p，气泡大小=事件数；森林图：风险差/OR/HR/RR + 95% CI；热图：纵向等级数据（低/正常/高/高警戒）；患者档案：时间线、AE、实验室、用药。复核：目标/预期率、结局定义、采集方式、MedDRA 合并、SAE 报告、DSMB 章程、分析人群/分母、统计监测/停止规则、效能、多重性、图形未调整性质、意外事件触发、监管沟通。</p>
</div>
</details>
</div>

## 英汉术语

| 英文 | 中文 | 一句话 |
|---|---|---|
| safety monitoring | 安全性监测 | 持续识别、评估、回应安全性信号 |
| detection of harms | 危害检出 | 安全性试验的目标，不是证明安全 |
| adverse event (AE) | 不良事件 | 任何不良医学事件 |
| serious adverse event (SAE) | 严重不良事件 | 死亡/危及生命/住院/残疾等 |
| adverse event of special interest (AESI) | 特别关注不良事件 | 需密切监测的预设事件 |
| dose-limiting toxicity (DLT) | 剂量限制性毒性 | 剂量探索的毒性终点 |
| maximum tolerated dose (MTD) | 最大耐受剂量 | Ⅰ 期剂量探索目标 |
| 3+3 design | 3+3 设计 | 传统剂量递增设计 |
| Up-and-Down | 上下法 | 剂量递增/递减设计 |
| Continual Reassessment Method (CRM) | 持续重评估法 | 模型驱动的剂量探索 |
| Data and Safety Monitoring Board (DSMB) | 数据安全监查委员会 | 独立安全性监督 |
| Medical Monitor | 医学监查员 | 逐个事件审查 |
| Central Adjudicator | 中央裁定员 | 盲态统一判定事件 |
| MedDRA | 监管活动医学词典 | AE 编码词典 |
| preferred term (PT) | 首选术语 | MedDRA 编码层级 |
| body system | 身体系统 | AE 分组层级 |
| ascertainment | 检出 | 事件被识别/报告的程度 |
| operational definition | 操作性定义 | 可重复的事件判定标准 |
| passive collection | 被动采集 | 开放询问后报告 |
| prospective collection | 前瞻性采集 | 针对预设事件专门询问 |
| sentinel event | 哨兵事件 | 触发强化监测的事件 |
| safety monitoring plan | 安全性监测计划 | 预设监测数据/频率/停止规则 |
| safety population | 安全性分析人群 | 接受研究干预者 |
| as-treated | 按实际治疗 | 交叉者按实际接受分析 |
| person-years | 人年 | 暴露时间汇总 |
| risk set | 风险集 | 生存分析的风险人群 |
| Beta-binomial | Beta-二项 | 二分类后验模型 |
| posterior probability | 后验概率 | 数据更新后的概率 |
| prior weight | 先验权重 | 先验相当于多少受试者信息 |
| risk difference | 风险差 | 两组比例之差 |
| relative risk (RR) | 相对危险度 | 两组风险之比 |
| odds ratio (OR) | 比值比 | 两组比值之比 |
| confidence interval | 置信区间 | 估计的不确定性范围 |
| lower confidence limit | 置信下限 | 停止规则常用 |
| type I error | Ⅰ 类错误 | 原假设为真时错误拒绝 |
| power | 效能 | 正确拒绝错误原假设的概率 |
| minimum detectable difference (MDD) | 最小可检出差异 | 给定效能下能检出的最小差 |
| group sequential | 成组序贯 | 多次期中检验设计 |
| alpha spending | α 消耗 | 分配期中/最终 α |
| volcano plot | 火山图 | 风险差 vs −log10 p |
| forest plot | 森林图 | 效应量 + CI |
| heat map | 热图 | 纵向等级数据 |
| shift table | 变化表 | 基线→访视分类变化 |
| box-and-whisker plot | 箱须图 | 分布/离群值展示 |
| patient profile | 患者档案 | 个体时间线/事件/实验室 |
| familywise error rate (FWER) | 族错误率 | 多重检验总体 Ⅰ 类错误 |

## 易错点

1. **把 p>0.05 当安全证据**。未拒绝 ≠ 原假设为真；小样本尤其不可靠。
2. **把 MTD 当安全剂量**。MTD 是剂量探索终点，不是安全性保证；去铁胺案例就是反例。
3. **只看 SAE**。相关但非严重事件可能被漏掉；SAE 报告过度也会稀释信号。
4. **只报症状不报诊断**。同一事件拆成多个术语，信号被稀释。
5. **不合并相近 MedDRA 术语**。身体系统太宽、PT 拆分，DSMB 难以看到机制信号。
6. **没有操作性定义/中央裁定**。中心间计数不可比，DSMB 看到的是噪声。
7. **安全性分析用 ITT/随机分组**。暴露错分、分母稀释；应 as-treated + 人年/风险集。
8. **只报患者数不报暴露时间**。随访不等时，事件率不可比。
9. **停止规则用点估计而非 CI 下限/后验概率**。随机高点容易误停。
10. **停止规则看到数据后才定**。事后改规则会破坏完整性。
11. **贝叶斯先验不预设/不说明 W**。W 影响早期报警；不能事后调。
12. **把 95% 后验阈值当法规**。书里是示例，实际阈值需预设/沟通。
13. **忽略安全性多重性**。多次查看会膨胀；但也不能过度保守到漏危害。
14. **小样本安全性比较过度自信**。n=50/组只能检出巨大差异；效能不足。
15. **把火山图/森林图当确证检验**。它们多未调整；p 小 ≠ 因果。
16. **热图只看均值**。组均值会掩盖少数极端升高；等级/个体数据更敏感。
17. **忽略哨兵事件的触发机制**。意外 SAE 应触发强化监测/方案修订。
18. **忽略监管时效性**。2011 FDA 报告指南、SAE 规则、DSMB 要求可能更新。
19. **把 DSMB 当「盖章机构」**。独立性、盲态、章程、会议频率缺一不可。
20. **把书里图 13.1 的效能数字直接复用**。单侧/双侧与检验类型不一致；要自己按设计计算。

## 原书问题记录

1. **图 13.1 / 13.3.3 的效能示例与「单侧」标签不一致**（印刷 226、228–229）：两样本 n=50/组、p0=5%、p1=24%（MDE 19%、RR≈5）在标准单侧 α=.05 下效能约 86%，在双侧 α=.05 下约 80%；单样本 n=50、p1=20%（MDE 15%）在标准计算下远高于 80%（p1≈12.7% 才对应 80%）。另外 n=150 单样本 p0=.05→.10 的 80% 更接近双侧/特定卡方近似，精确二项约 75%。第 13 讲保留书中数字作教学情境，同时用 R/JS 给出标准计算（#47）。
2. **表 13.4 的模拟事件数不可独立复现**（印刷 228）：表只给每组 n、事件数、Δ、95% CI 下限，没有模拟种子、事件生成机制、是否连续性校正；下限与正态近似一致，但事件数组合无法重建。第 13 讲只转录并核对 Δ/CI 算术，不冒充模拟复现（#48）。
3. **监管/报告规则有时效性**（印刷 224–225）：FDA 2011 年 SAE 报告指南、FDA/EMA/CIRB 角色与报告频率是书写作时点信息；现行要求可能更新。第 13 讲标为「书中时间线」，采用前查最新法规（#49）。
4. **图 13.2/13.3 的示例数据来源未说明**（印刷 231–232）：火山图/森林图只标「example」，没有数据文件、事件定义或样本量；读者无法验证气泡/CI。第 13 讲用明确标注的教学构造数据重绘火山图，不把图中数值当原书数据（#50）。
5. **表 13.3 的「W=5 名受试者」是近似说法**（印刷 227）：Beta(0.05W,0.95W) 的 W 是先验浓度/等价样本量，不是严格的「5 名受试者」；书中用它表达相对无信息。第 13 讲保留 W=5 并注明「等价信息量」的近似（#51）。
6. **图 13.1 标题的 N=50/group 与 B 面板单样本不一致**（印刷 229）：B 是单样本检验，却沿用「N=50/group」标题；单样本没有「每组」。第 13 讲把 B 视为单样本 n=50 的假设情境，并标注不一致（#52）。

## 复习清单

- [ ] 能解释 p>0.05 不等于安全
- [ ] 能说出安全性目标与疗效假设的差别
- [ ] 能复述 3+3/Up-and-Down/CRM 与 MTD/DLT
- [ ] 能复述去铁胺 ICH 的关键数字与教训
- [ ] 能复述 ALIAS 的关键数字与教训
- [ ] 能列出表 13.1 七步
- [ ] 能区分疾病预期 vs 干预额外风险
- [ ] 能说出 RR 2/3、绝对 5%/10% 的担忧阈值与风险/获益
- [ ] 能说出被动/前瞻采集与 MedDRA 四问题
- [ ] 能说出 SAE 定义与只盯 SAE 的局限
- [ ] 能说出 DSMB 的独立性/盲态/频率
- [ ] 能说出 as-treated、人年/风险集
- [ ] 能写出单样本 5%→10%、n=150 的假设
- [ ] 能计算/解释表 13.3 后验概率与 W 的影响
- [ ] 能复述 SHINE 两条停止规则
- [ ] 能解释图 13.1 的 MDE 与单侧/双侧差异
- [ ] 能解释安全性多重性的取舍
- [ ] 能说出火山/森林/热图/患者档案的用途与局限
- [ ] 能列出至少十项复核问题

## 下一讲

第 14 章 **贝叶斯动态借用信息与监管考量**（印刷 237–247，PDF 248–258；译本 `chapter22.html`）。第 13 章讨论试验**内部**的安全性监测；第 14 章转向**外部历史信息**的贝叶斯动态借用（幂先验、MAP 先验、监管考量），原书小节编号误写为 13.1–13.3，第 14 讲会保留原编号并注明。两章共同点：**先验/停止规则必须预设，不能看到数据后再调**。

> **读法建议**：先读引言，记住「检出危害而非证明安全」；再读 13.1 的两个案例，问「如果当时监测更早/更晚，会怎样」；然后读 13.2 的七步与采集/编码，把表 13.1/13.2 当成方案模板；最后读 13.3 的贝叶斯后验、SHINE 停止规则和图 13.1 的效能，亲手算一次「n、p0、MDE、CI 下限」再读 13.4 的图形。**这一章最重要的不是记住某个 p 值，而是养成「先定义事件、再定义预期率、再预设停止规则、最后才看数据」的顺序。**
