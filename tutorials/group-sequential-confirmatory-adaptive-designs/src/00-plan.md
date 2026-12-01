# 学习规划与工作流

> 这一讲不讲任何一个具体方法，也不推导任何一条边界公式。它回答四个问题：这本书在讲什么、13 讲怎么排、每一讲怎么用、以及教程里的页码、公式与图表是怎么核对的。**先读这一页，再决定从哪一章开始。**
>
> 本书是 Gernot Wassmer 与 Werner Brannath 的**双作者方法专著**，2025 年第 2 版。它的主张很清楚：允许在期中做数据驱动修改的自适应设计，是带期中阶段的经典设计的推广；**经典成组序贯设计是理解与实现确证性自适应设计的基础**。教程顺着这条主张讲：先把成组序贯的边界、α 消耗与推断学扎实，再进入组合检验、条件错误函数、最优设计与多重假设。
>
> **页码说明**：本书只有 EPUB，没有 PDF。教程只引用 EPUB 目录明示的**章起点印刷页**，不做「PDF 页 = 印刷页 + 23」的换算，也不声明章末页；所有页码都没有用 PDF 复核。

## 学习目标

学完这一讲，你应该能：

1. 说出本书的作者、版次、丛书、出版社、ISBN 与 DOI，并说明它是一本方法专著而不是软件手册或案例集；
2. 用一句话说出全书主张：经典成组序贯设计是确证性自适应设计的基础，自适应是期中阶段设计的推广；
3. 说出三部分与 12 章的标题、章起点印刷页，以及每部分的章数；
4. 列出作者明确排除的主题（自适应剂量探索、反应自适应随机化、贝叶斯设计、自适应回归、盲态样本量重估、DMC 运营细节、basket/umbrella/platform 试验）；
5. 复述教程的「六问主线」：假设、错误率、信息时点、边界/α 消耗、期中改什么、怎样估计与报告；
6. 说出 13 讲（00 + 12 章）的编排，以及软件附录为什么并入第 12 讲；
7. 说出每讲的固定骨架，以及练习、术语、易错点、复习清单的用途；
8. 解释为什么本书不能套用「PDF = 印刷 + 23」，并能正确引用「据 EPUB 目录，第 N 章起于印刷页 X」；
9. 说出 26 个译本 HTML 的实际构成，不拿文件编号当章号；
10. 说出 EPUB 中公式的 MathML 与 SVG 双轨、表格独立成文件、图像 alt 文本不可靠这三件事；
11. 说出本书没有随书代码与数据，复算一律用 base R 手写并标注「教学实现，不是原书代码」；
12. 说出 rpact 与 gsDesign 在书中的角色，以及本机未安装这两个包的事实；
13. 说出每讲 2–3 张自绘交互图、不复制原书图片的规则；
14. 区分 not_started、material_ready、in_progress、review_needed、mastered 五档进度，不把「资料已生成」当成「已掌握」；
15. 用每讲 3–6 小时估算全书 39–78 小时的学习负担，并据此安排节奏。

## 先修检查

这一讲是规划，不需要先修。但后面 12 章会反复用到下面这些概念；哪一项不熟，先补哪一项，不要硬读第 6 章。

| 概念 | 在哪讲过 | 一句话回顾 |
|---|---|---|
| 假设检验、I/II 类错误、p 值、效能 | 《Clinical Trials: A Methodologic Perspective》；《Statistical Issues in Drug Development》 | 显著性回答「若 $H_0$ 为真，观察到这么极端结果的概率」；效能是 $H_1$ 为真时正确拒绝的概率 |
| 固定样本的样本量与临界值 | 同上；《Group Sequential and Adaptive Methods for Clinical Trials》 | 双侧 $\alpha=0.05$ 的固定样本临界值约 1.96；样本量由效应量、方差、$\alpha$、效能共同决定 |
| 正态分布与多元正态 | 任意概率论教材；《Group Sequential and Adaptive Methods》 | 成组序贯的检验统计量联合服从多元正态；相关系数由信息时间决定 |
| 生存分析与对数秩检验 | 《Modelling Survival Data in Medical Research》；《Handbook of Survival Analysis》 | 对数秩检验比较生存曲线；事件数决定信息量；风险比是常用效应量 |
| 多重检验与闭合检验 | 《Multiple Testing Problems in Pharmaceutical Statistics》 | 多个假设一起检验时，不调整会放大假阳性；闭合检验把每个交集假设都检验一次 |
| 条件概率与条件功效 | 《Clinical Trial Design: Bayesian and Frequentist Adaptive Methods》 | 已知期中数据后，按某个假定效应算出的最终拒绝概率 |
| 重复置信区间与期中分析 | 《Statistical Monitoring of Clinical Trials》 | 重复看数据会同时改变停止规则与区间覆盖率 |
| R 基础 | 任意 R 入门 | 会写脚本、用 `qnorm`/`pnorm`/`uniroot`/`optimize`、看懂 `data.frame`；本书不需要专用包 |
| 线性代数与递推 | 任意矩阵代数教材 | 递归积分要按阶段做一元积分递推，不是一次性算高维积分 |

**建议**：如果只熟悉「p 值小于 0.05 就显著」这一层，先读第 1–2 章，再进入第 3 章的 α 消耗函数。第 6 章起会把同一件事放到「期中可以改设计」的语境里重讲。

## 这本书是什么

《Group Sequential and Confirmatory Adaptive Designs in Clinical Trials》（临床试验中的成组序贯与确证性自适应设计）由 Gernot Wassmer（University of Cologne）与 Werner Brannath（University of Bremen）合著，Springer Nature Switzerland 2025 年第 2 版；Springer Series in Pharmaceutical Statistics；ISBN 978-3-031-89668-2（印刷）、978-3-031-89669-9（电子）；DOI 10.1007/978-3-031-89669-9。

### 一本书的两个半部分

书名里有两个关键词，对应两种设计：

- **成组序贯（group sequential）**：预先规定在哪些信息时点看数据，每次看都做一次显著性检验；为了保证整体 I 类错误不超过 $\alpha$，每次的临界值要比固定样本的 1.96 更严。Pocock、O'Brien–Fleming、Wang–Tsiatis 是经典边界；α 消耗函数把「什么时候看」变成「花多少 α」。
- **确证性自适应（confirmatory adaptive）**：不仅可以在期中停止，还可以根据期中数据修改后续设计——样本量、治疗臂、亚组、终点。灵活性更大，但必须用组合检验或条件错误函数把 I 类错误守住。

第 2 版前言把两者的关系说得很直接：**允许在期中做数据驱动修改的设计，是带期中阶段设计的推广；经典成组序贯设计是这类更广设计的基础。** 所以全书先讲 Part I，再讲 Part II–III。教程照这个顺序，不把自适应当成一套脱离成组序贯的独立技巧。

### 第 2 版相对第 1 版的主要变化

据第二版前言，主要增补是：

1. **实用性**：更新并扩写软件介绍；重点加入 R 包 **rpact**（2018 年起在 CRAN），并详细给出可复算书中大部分表格与结果的 rpact 命令；作者说只要求最低限度的 R 知识，另有在线 Shiny 应用。
2. **Part I**：增加约束性与非约束性无效边界；系统介绍 **β 消耗函数**与**延迟应答设计**；补充生存研究的设计特征计算、计数数据的样本量计算与含期中阶段的推广。
3. **Part II**：新增**最优自适应设计**一章（第 8 章），从 Brannath–Bauer（2004）讲起，并纳入 Pilz 等（2019）、Kunzmann 等（2022）、Brannath 等（2024）的推广。
4. **Part III**：统一记号、补充推导，并加入计算结果的软件代码。

作者也承认第 2 版仍有未展开的主题：basket、umbrella、platform 试验，以及盲态样本量重估的内部预试验设计。教程不会把这些当成书里已有的内容。

### 作者明确排除的主题

第一版前言列得很清楚，读的时候要记住这条边界：

- 自适应剂量探索（adaptive dose finding）；
- 反应自适应随机化（response adaptive randomization）；
- 贝叶斯设计方法（Bayesian design methodology）；
- 自适应回归建模（adaptive regression modelling）；
- 盲态样本量重估（blinded sample size reassessment）；
- 数据监查委员会的监管与运营细节（只在全书末尾简要讨论）；
- 第 2 版前言补充：basket / umbrella / platform 试验未展开。

这些主题不是不重要，而是**不属于本书的「确证性假设检验 + I 类错误控制」主线**。教程会在相关处点明边界，不把书外的内容硬塞进来。

### 这本书不是什么

- **不是软件手册。** 原书第 2 版确实讲 rpact，但它是用命令复算书中的设计，不是一本 R 包教程；原书也没有附可执行脚本。
- **不是案例集。** 第 5、12 章有应用与案例，但全书主体是方法与设计性质；案例服务于方法，不是独立的临床叙事。
- **不是序贯分析的百科全书。** 作者自己说，Jennison–Turnbull（2000）与 Proschan 等（2006）对成组序贯的覆盖更深；本书是「入门 + 自适应扩展」。
- **不是监管指南。** 书里讨论监管与运营问题，但作者的立场不是监管条款；引用时要分清作者观点与指南原文。
- **不是数据档案。** 原书没有公开的受试者级数据；示例是设计参数、汇总表或文献值。

### 全书地图

页码为 EPUB 目录（Contents）明示的**章起点印刷页**；图/表数是 EPUB 的 List of Figures / List of Tables 里属于该章的条数。目录不给章末页，所以下表不写页数范围。

| 部分 | 章 | 章起点 | 一级小节 | 图/表 | 一句话 |
|---|---|---|---|---|---|
| I 成组序贯设计 | 1 重复显著性检验 | 3 | 4 | 4/1 | 概念背景；固定检查时间表；效能与平均样本量；递归积分 |
| I | 2 各阶段规模相同的程序 | 27 | 5 | 7/15 | Pocock、O'Brien–Fleming、Wang–Tsiatis；对称/单侧；无效边界 |
| I | 3 各阶段规模不同的设计 | 79 | 5 | 3/8 | 等规模边界的后果；固定样本量；α 消耗；α/β 消耗；延迟应答 |
| I | 4 置信区间、p 值与点估计 | 115 | 3 | 3/0 | 样本空间排序；监查；重复置信区间；点估计偏倚；rpact |
| I | 5 应用 | 137 | 4 | 1/6 | 正态、二分类、生存、计数数据 |
| II 单一假设的自适应 | 6 自适应成组序贯检验 | 193 | 5 | 10/4 | 组合检验；条件错误函数；Proschan–Hunsberger；CRP；双侧/多阶段 |
| II | 7 自适应设计的决策工具 | 237 | 5 | 4/0 | 条件功效；无效停止；样本量修改；效应量选择；案例 |
| II | 8 最优自适应设计 | 261 | 4 | 2/2 | 条件功效约束下的最优条件错误函数；数值比较；信息上下界 |
| II | 9 两阶段自适应设计的估计与 p 值 | 277 | 4 | 4/0 | 整体 p 值；重复 p 值；自适应置信区间；四类点估计 |
| II | 10 生存数据下的自适应设计 | 313 | 4 | 0/0 | 对数秩 p 值组合；独立增量；左截断；信息限制；风险比估计 |
| III 多重假设的自适应 | 11 自适应设计中的多重检验 | 327 | 3 | 4/1 | 多重性来源；闭合检验；自适应闭合检验 |
| III | 12 应用与案例研究 | 335 | 4 | 6/3 | 自适应治疗选择；自适应 Dunnett；富集设计；监管与运营 |
| — | 附录 自适应设计的软件 | 377 | — | 0/0 | rpact、gsDesign 等；并入第 12 讲 |
| — | References | 383 | — | — | 不单独成讲 |
| — | Index | 405 | — | — | 不单独成讲 |

全书 **12 章、三部分**，一级小节合计 **50** 个；List of Figures 共 **48** 条，List of Tables 共 **40** 条。图/表数是按章号从目录里数的，不等于「每讲都要重画」；教程每讲只挑 2–3 张非画不可的图。

**篇幅不等于难度。** 第 2 章一级小节 5 个、表 15 张，是全书表格最密的一章；第 10 章 0 图 0 表，但要把生存数据的信息时间、左截断与风险比估计讲清楚，公式密度并不低；第 11 章只有 3 个一级小节，却要把闭合检验与自适应多重性接起来。

## 三部分与六问主线

### 三部分的分工

| 部分 | 章 | 回答的问题 | 主要工具 | 主要代价 |
|---|---|---|---|---|
| I 成组序贯设计 | 1–5 | 预先定好看几次、每次临界值多大、怎样估计与报告 | 递归积分、Pocock/OF/WT、α/β 消耗、重复置信区间 | 边界必须预先设定；估计与固定样本不同 |
| II 单一假设的自适应 | 6–10 | 期中允许改样本量/设计时，怎样仍控制 I 类错误 | 组合检验、条件错误函数、条件功效、最优设计 | 计算复杂；估计与区间要专门处理 |
| III 多重假设的自适应 | 11–12 | 多个假设/多个治疗臂/亚组时，怎样把闭合检验与自适应接起来 | 闭合检验、交集检验、自适应 Dunnett、富集设计 | 多重性结构与自适应顺序必须预先设定 |

### 六问主线

教程每讲固定回答六个问题。它们不是六段摘要，而是读确证性自适应设计的固定检查表：

1. **要检验什么假设？** 优效、非劣效、等效？单侧还是双侧？主要终点是一个还是多个？假设结构决定后面所有边界。
2. **允许犯多少 I 类错误？** 单次试验的 $\alpha$、全局的 $\alpha$、还是按假设分配的 $\alpha$？是否要控制 FWER？
3. **在哪些信息时点看数据？** 阶段数 $K$、信息时间、等间隔还是不等间隔、是否允许延迟应答？信息时间决定联合分布。
4. **边界或 α 消耗怎么定？** Pocock、O'Brien–Fleming、Wang–Tsiatis、α 消耗函数；无效边界是约束性还是非约束性？边界决定停止规则。
5. **期中允许改什么、依据什么？** 样本量、治疗臂、亚组、终点；用组合检验还是条件错误函数？条件功效用哪个效应量？这决定 I 类错误能否守住。
6. **最后怎样估计与报告？** 整体 p 值、重复置信区间、点估计（MLE、加权、中位数无偏）、多重性调整、监管与运营。估计与报告不是事后附加，而是设计的一部分。

> **一句话**：成组序贯不是「多算几次」，而是**在预先设定的信息时点上，用调整后的边界换取提前停止的机会**；自适应不是「边做边改」，而是**在预先设定的规则下，用数据决定下一步，同时把错误率守住**。

## 13 讲怎么排

| 讲 | 原书章 | 章起点 | 部分 | 核心问题 |
|---|---|---|---|---|
| 00 | — | — | 开始 | 这本书讲什么、怎么读、页码与代码规则 |
| 01 | 1 | 3 | I | 重复检验为什么需要调整临界值 |
| 02 | 2 | 27 | I | 等规模阶段的经典边界怎样构造与比较 |
| 03 | 3 | 79 | I | 阶段规模不等时，α 消耗怎样接管 |
| 04 | 4 | 115 | I | 期中之后，区间、p 值与点估计怎样修正 |
| 05 | 5 | 137 | I | 四类终点分布下，边界与样本量怎样落地 |
| 06 | 6 | 193 | II | 期中改设计，为什么组合检验/条件错误函数能守住错误率 |
| 07 | 7 | 237 | II | 条件功效怎样支持无效停止与样本量重估 |
| 08 | 8 | 261 | II | 在条件功效约束下，什么是最优自适应设计 |
| 09 | 9 | 277 | II | 自适应设计做完后，p 值、区间与点估计怎样算 |
| 10 | 10 | 313 | II | 生存数据的信息时间与左截断有什么特殊 |
| 11 | 11 | 327 | III | 多个假设时，闭合检验怎样与自适应结合 |
| 12 | 12 | 335 | III | 多臂选择、富集设计与监管运营怎样落地 |

**软件附录并入第 12 讲**：附录从印刷页 377 开始，内容是 rpact、gsDesign 等软件与包的评述。它不构成一个独立的统计方法章节，单独设讲会打断第 12 章的案例线索；因此教程把它作为第 12 讲的一节，并在相关章节点明「这里可以用什么软件复算，但教程用 base R 手写」。

### 三条学习路径

| 路径 | 讲次 | 适合谁 | 取舍 |
|---|---|---|---|
| 完整路径 | 00 → 01 → … → 12 | 系统学习 | 13 讲全读；约 39–78 小时 |
| 经典成组序贯 | 00 → 01–05 | 只想做经典期中分析 | 不读自适应；第 4 章的估计问题仍要读 |
| 自适应单假设 | 00 → 01–04 → 06–10 | 要做样本量重估/组合检验 | 略过第 5 章的应用专题；第 6 章前必须懂 α 消耗 |
| 多重假设与案例 | 00 → 01–03 → 06 → 11–12 | 多臂/富集设计 | 最短方法路径；第 9–10 章的估计与生存数据需另补 |

**不要跳第 1–3 章直接读第 6 章。** 组合检验的联合分布、递归积分与 α 消耗是第 6 章的计算基础；跳过它们，第 6 章会变成一串没有来由的公式。

## 每讲的固定骨架

```
# 第 N 章　标题
> 作者、章起点、数据说明
## 学习目标（动词开头，12–15 条）
## 先修检查（表：概念 / 在哪讲过 / 一句话回顾）
## N.1 … N.k（按节讲解，公式给编号、条件、失效情形）
## 教学补充（原书没有的内容，明确标注）
## 案例
## 练习（8–10 题，<details> 折叠答案）
## 英汉术语
## 易错点
## 原书问题记录
## 复习清单（20–25 项）
> 下一讲（页面上加粗）
```

讲义不是原书的逐段翻译，也不是摘要。它按原书小节顺序展开，但每节都要回答：这一节解决哪个设计问题？用了什么假定？公式在什么条件下失效？

## 页码系统：只有 EPUB 目录的章起点

本书**没有 PDF**，只有 EPUB 3。因此教程的页码规则与前面几本不同：

1. **不套用**「PDF 物理页 = 印刷页 + 23」。本书没有 PDF 页可换。
2. 只引用 EPUB 目录（`OEBPS/html/Frontmatter_006.xhtml` 的 Contents）明示的**章起点印刷页**：

| 结构 | 起点印刷页 |
|---|---|
| 第 1 章 重复显著性检验 | 3 |
| 第 2 章 各阶段规模相同的程序 | 27 |
| 第 3 章 各阶段规模不同的设计 | 79 |
| 第 4 章 置信区间、p 值与点估计 | 115 |
| 第 5 章 应用 | 137 |
| 第 6 章 自适应成组序贯检验 | 193 |
| 第 7 章 自适应设计的决策工具 | 237 |
| 第 8 章 最优自适应设计 | 261 |
| 第 9 章 两阶段自适应设计的估计与 p 值 | 277 |
| 第 10 章 生存数据下的自适应设计 | 313 |
| 第 11 章 自适应设计中的多重检验 | 327 |
| 第 12 章 应用与案例研究 | 335 |
| 附录 自适应设计的软件 | 377 |
| References | 383 |
| Index | 405 |

3. **不声明章末页。** EPUB 目录不给章末页，章节内也没有逐页锚点；需要说范围时写成「第 N 章起于印刷页 X」或「下一章起点之前」。教程不会写「第 1 章 3–26」这种看似精确、其实推定的范围。
4. **Part 分隔页没有页码可引。** 目录只给 Part 标题，不给分隔页页码；教程不推定。
5. **译本「已译 n/n」只是块计数。** 它统计 HTML 里已有的块，不等于整章覆盖；公式、表格、图注仍需回 EPUB 英文核对。

**为什么这件事重要**：在别的书里，页码偏移是全书恒定的，可以放心写「印刷页 123 = PDF 页 146」。本书没有 PDF，任何「PDF 页」的说法都是伪造；任何「章末页」的说法都是推定。教程宁可少写一个范围，也不编一个页码。

## 26 个译本 HTML ≠ 12 章

| 译本文件 | 实际内容 | 处理 |
|---|---|---|
| `chapter01.html` | 封面 | 前置，不单独成讲 |
| `chapter02.html` | 丛书页 | 前置，不单独成讲 |
| `chapter03.html` | 扉页与版权页（含 ISBN、DOI、© 2016, 2025） | 前置，不单独成讲 |
| `chapter04.html` | 第二版前言 | 前置，不单独成讲 |
| `chapter05.html` | 第一版前言 | 前置，不单独成讲 |
| `chapter06.html` | 目录（Contents） | 前置，不单独成讲 |
| `chapter07.html` | 图目录（List of Figures） | 前置，不单独成讲 |
| `chapter08.html` | 表目录（List of Tables） | 前置，不单独成讲 |
| `chapter09.html` | 第一部分分隔页 | 分隔页，不单独成讲 |
| `chapter10.html` | 第 1 章 | 第 01 讲 |
| `chapter11.html` | 第 2 章 | 第 02 讲 |
| `chapter12.html` | 第 3 章 | 第 03 讲 |
| `chapter13.html` | 第 4 章 | 第 04 讲 |
| `chapter14.html` | 第 5 章 | 第 05 讲 |
| `chapter15.html` | 第二部分分隔页 | 分隔页，不单独成讲 |
| `chapter16.html` | 第 6 章 | 第 06 讲 |
| `chapter17.html` | 第 7 章 | 第 07 讲 |
| `chapter18.html` | 第 8 章 | 第 08 讲 |
| `chapter19.html` | 第 9 章 | 第 09 讲 |
| `chapter20.html` | 第 10 章 | 第 10 讲 |
| `chapter21.html` | 第三部分分隔页 | 分隔页，不单独成讲 |
| `chapter22.html` | 第 11 章 | 第 11 讲 |
| `chapter23.html` | 第 12 章 | 第 12 讲 |
| `chapter24.html` | 附录——自适应设计的软件 | 第 12 讲内 |
| `chapter25.html` | References | 不单独成讲 |
| `chapter26.html` | Index | 不单独成讲 |

**记住一个等式**：26 = 8 个前置 + 3 个 Part 分隔页 + 12 章 + 1 个软件附录 + 1 个 References + 1 个 Index。正文只有 12 章，对应 `chapter10.html`–`chapter23.html`。拿文件编号当章号，会把第 1 章写成「第 10 章」，把第 12 章写成「第 23 章」。

## EPUB 结构与核对规则

EPUB 解包后的关键结构：

```
OEBPS/html/
  978-3-031-89669-9_1_Chapter.xhtml … _12_Chapter.xhtml   # 英文正文，每章一个 XHTML
  Part_1.xhtml, Part_2.xhtml, Part_3.xhtml                # 三个部分分隔页
  Frontmatter_000.xhtml … _008.xhtml                      # 丛书、扉页、版权、两版前言、目录、图/表目录
  Backmatter_001.xhtml … _003.xhtml                       # 软件附录、References、Index
  Table_XX_YYYY_NNNN.xhtml                                # 表格单独成文件，正文用链接引用
OEBPS/images/<chapter>/..._TeX_Equ*.svg, ..._TeX_IEq*.svg # 公式的 LaTeX 渲染图
OEBPS/images/<chapter>/..._Fig*.png                       # 原书插图
```

**四条核对规则**：

1. **公式以英文正文 + MathML 为准。** 每个章 XHTML 都标 `properties="mathml"`，同一公式常同时有 MathML 与 `TeX_Equ*.svg` / `TeX_IEq*.svg` 图片。图片可能滞后或版式不同，只作对照，不复制。
2. **表格单独成文件。** 正文里的「Table 2.1」是一个链接，指向 `Table_XX_YYYY_0001.xhtml` 之类的表文件；只读章 XHTML 会误以为正文没有表。写讲义时要按链接取表。
3. **图像 alt 文本不可靠。** EPUB 有些 `..._Fig*.png` 的 alt 写成「chemical structure」「electrical circuit」「flow chart」，与成组序贯设计图无关；不能把 alt 当图注，也不能用它理解图意。
4. **译本用于中文对照。** 英文歧义、公式、表头、图注以 EPUB 英文为准；译本读起来顺，不等于数值或条件完整。

## 图表与数据政策

1. **不拷贝原书图片。** 讲义中的交互图与静态图全部重画，图题注明「原书图 X.Y 的重新绘制」或「教学构造」。
2. **每讲 2–3 张图。** 原书 List of Figures 48 条、List of Tables 40 条；全搬会淹没讲解，也涉及版权。其余图表用文字、精简表或章起点概括。
3. **三类数字**：
   - **原书数值**：按 EPUB 英文正文 / MathML 转录并复算，注明章起点；
   - **教学构造**：按书中情景模拟，标「教学构造，非原书数据」；
   - **教学补充**：原书没有的推导或与其他教程的对接，标「教学补充」。
4. **没有受试者级数据。** 原书正文是公式、设计参数表、模拟结果与案例；不能把书中的设计参数当成试验证据，也不能把教学模拟当成监管结论。

## 无随书代码与 base R 教学实现

**已确认**：EPUB 内没有 `.R`、`.SAS`、`.csv`、`.txt`、`.zip` 等代码或数据文件；全盘检索只找到 xhtml、css、svg、png、gif 与 `META-INF`、`package.opf`、`toc.ncx`。原书第 2 版在正文与软件附录里给出 rpact 命令，但那是**印刷文本**，不是可执行脚本。

因此教程的代码政策是：

- 复算以 **base R** 为主：递归积分、α/β 消耗、组合检验、条件功效、样本量重估、多重性程序全部手写；
- 需要多元正态积分时用 `mvtnorm` 交叉核对；本讲的预告用 `Miwa` 算法，保证输出可复现；
- 本机 R 4.6.0，**未安装 rpact 与 gsDesign**；讲义可以引用包名与函数名，但不写「运行了 rpact」，不伪造其输出；
- 所有模拟固定随机种子并给出可复现代码；
- 手写实现一律标「**教学实现，不是原书代码**」；自制数据一律标「**教学构造，非原书数据**」。

## 教学补充：为什么先学成组序贯，再学自适应

这一节不是原书正文，而是帮助你理解全书顺序的理由。

自适应设计看起来更一般：期中可以改样本量、改治疗臂、改亚组。但它能成立，靠的是一条**条件不变性**：给定期中数据，后续检验在 $H_0$ 下的条件错误率必须不超过预先设定的水平。实现这条性质的两条经典路线是：

- **组合检验**：把各阶段的 p 值按预先设定的权重组合成一个整体检验统计量；只要每个阶段的条件分布已知，整体 I 类错误就可控。
- **条件错误函数**：直接规定「期中观察到的数据落在什么范围时，第二阶段最多允许多大的条件错误率」。

当你不做任何自适应修改、只按预先设定的边界停止/继续时，这两条路线就退化成经典成组序贯设计。反过来说，要把自适应设计讲清楚，必须先会算：

- 多元正态的联合分布与递归积分（第 1 章）；
- Pocock / O'Brien–Fleming / α 消耗给出的边界（第 2–3 章）；
- 期中之后的 p 值、区间与点估计（第 4 章）；
- 不同终点分布下的信息时间与样本量（第 5 章）。

所以 Part I 不是「复习课」，而是 Part II–III 的计算底座。第 6 章会反复回到第 1–3 章的公式；第 9 章会反复回到第 4 章的估计问题。**跳过 Part I，后面的公式只能背，不能推。**

## 交互演示

### 图 0.1　12 章与三部分：章起点地图

```html
<div class="viz" data-viz id="viz-00-map">
  <div class="viz-head">
    <p class="viz-title">图 0.1　12 章与三部分：章起点地图</p>
    <p class="viz-sub">每条横条从该章起点画到下一个结构起点之前，颜色按原书三部分。横条长度是「起点之差」，含章间分隔页/空白页，<strong>不是精确章长</strong>；EPUB 目录不给章末页。原书结构图的教学重绘，非原书图片。</p>
  </div>
  <div class="viz-body">
    <div class="viz-controls">
      <div class="ctl">
        <label for="v0-part">只看某一部分</label>
        <select id="v0-part">
          <option value="all">全部</option>
          <option value="seq">第一部分：成组序贯设计（第 1–5 章）</option>
          <option value="single">第二部分：单一假设的自适应（第 6–10 章）</option>
          <option value="multi">第三部分：多重假设（第 11–12 章）</option>
        </select>
      </div>
      <div class="ctl">
        <label for="v0-labels">右侧标签</label>
        <select id="v0-labels">
          <option value="title">章名</option>
          <option value="nums">图/表数</option>
        </select>
      </div>
    </div>
    <p class="viz-scroll-hint">窄屏可左右滑动查看完整图</p>
    <div id="v0-map" class="chart-scroll"></div>
    <div class="viz-readout prose" id="v0-map-readout"></div>
    <div class="viz-legend">
      <span class="item"><span class="swatch" style="background:var(--series-1)"></span>第一部分 成组序贯</span>
      <span class="item"><span class="swatch" style="background:var(--series-2)"></span>第二部分 单假设自适应</span>
      <span class="item"><span class="swatch" style="background:var(--series-3)"></span>第三部分 多重自适应</span>
      <span class="item"><span class="swatch" style="background:var(--ink-3);opacity:.35"></span>附录 / 后置</span>
    </div>
  </div>
</div>
<script>
(function () {
  function init() {
    var host = document.getElementById("v0-map");
    if (!host || !window.GSDesign) return;
    var P = window.GSDesign;
    var sel = document.getElementById("v0-part");
    var labels = document.getElementById("v0-labels");
    var read = document.getElementById("v0-map-readout");

    var rows = P.CHAPTERS.map(function (c) {
      return { kind: "chapter", part: c.part, start: c.start, end: P.NEXT_START[c.num] - 1,
               num: (c.num < 10 ? "0" : "") + c.num, title: c.title, figures: c.figures, tables: c.tables };
    });
    rows.push({ kind: "back", part: "back", start: P.APPENDIX.start, end: P.APPENDIX.next - 1, num: "A", title: "软件附录", figures: 0, tables: 0 });
    rows.push({ kind: "back", part: "back", start: P.REFERENCES.start, end: P.REFERENCES.next - 1, num: "R", title: "References", figures: 0, tables: 0 });
    rows.push({ kind: "back", part: "back", start: P.INDEX.start, end: P.INDEX.start + 1, num: "I", title: "Index（末页未标）", figures: 0, tables: 0 });

    function draw() {
      var chosen = sel.value;
      var chart = new P.Chart(host, {
        height: 600,
        margin: { top: 34, right: 236, bottom: 46, left: 64 },
        xDomain: [0, 410],
        yDomain: [0, rows.length],
        yGrid: false,
        yTickValues: [],
        xTickValues: [0, 50, 100, 150, 200, 250, 300, 350, 400],
        xFormat: function (v) { return v; },
        yFormat: function () { return ""; }
      });
      chart.setScales().axes();
      chart.text((chart.m.left + chart.W - chart.m.right) / 2, chart.H - 8, "印刷页（据 EPUB 目录章起点；章末未标）", { anchor: "middle", color: "var(--ink-3)", size: 12 });

      /* 第二部分、第三部分起点：帮助看三段的边界 */
      [193, 327].forEach(function (x, i) {
        chart.vline(x, { color: "var(--line-strong)", dash: "3 4" });
        chart.text(chart.x(x) + 4, chart.m.top - 14, i === 0 ? "Part II 起点 193" : "Part III 起点 327", { size: 9, color: "var(--ink-3)" });
      });

      for (var i = 0; i < rows.length; i++) {
        var r = rows[i];
        var yTop = rows.length - i;
        var yb = yTop - 0.68;
        var dim = chosen !== "all" && r.part !== chosen;
        var color = r.kind === "chapter" ? P.partColor(r.part) : "var(--ink-3)";
        var op = dim ? 0.10 : (r.kind === "chapter" ? 0.88 : 0.30);
        chart.rect(r.start, yb, Math.max(r.end - r.start + 1, 1.2), 0.56, { color: color, opacity: op, radius: 3 });
        chart.text(8, chart.y(yb + 0.28), r.num, { size: 11, weight: 700, mono: true, color: dim ? "var(--ink-3)" : "var(--accent)", opacity: dim ? 0.4 : 1 });
        var lab = labels.value === "nums"
          ? (r.kind === "chapter" ? (r.figures + " 图 / " + r.tables + " 表") : r.title)
          : r.title;
        chart.text(chart.x(Math.min(r.end, 410)) + 5, chart.y(yb + 0.28), lab,
                   { size: 10, color: dim ? "var(--ink-3)" : "var(--ink-2)", opacity: dim ? 0.4 : 1 });
        if (!dim) chart.text(chart.x(r.start) + 3, chart.y(yb + 0.28) - 13, String(r.start), { size: 8.5, color: "var(--ink-3)" });
      }

      var arr = chosen === "all" ? P.CHAPTERS : P.CHAPTERS.filter(function (c) { return c.part === chosen; });
      var figs = arr.reduce(function (s, c) { return s + c.figures; }, 0);
      var tabs = arr.reduce(function (s, c) { return s + c.tables; }, 0);
      var starts = arr.map(function (c) { return c.start; });
      var msg = "";
      if (chosen === "all") {
        msg += "全书 <b>12 章</b>、三部分：第一部分 5 章（章起点 3–137）、第二部分 5 章（193–313）、第三部分 2 章（327–335）。";
        msg += "List of Figures 共 <b>48</b> 条、List of Tables 共 <b>40</b> 条。";
      } else {
        msg += "这一部分是「<b>" + P.partLabel(chosen) + "</b>」：<b>" + arr.length + "</b> 章（第 " + arr.map(function (c) { return c.num; }).join("、") + " 章），";
        msg += "章起点 <b>" + Math.min.apply(null, starts) + "–" + Math.max.apply(null, starts) + "</b>，图 <b>" + figs + "</b>、表 <b>" + tabs + "</b>。";
      }
      msg += "<br><b>条长不是章长</b>：每条画到下一个结构起点之前（第 5 章到 192 含 Part II 分隔页，第 12 章到 376 含附录前空间）。EPUB 目录不给章末页，教程不声明精确页数。";
      msg += "<br><b>Index 只画起点标记</b>：目录只给 405，末页未标；References 从 383 到 404 是按 Index 起点推的绘图区段，不是目录明示的页数。";
      read.innerHTML = msg;
    }

    sel.addEventListener("change", draw);
    labels.addEventListener("change", draw);
    document.getElementById("viz-00-map").__redraw = draw;
    draw();
  }
  (window.__viz = window.__viz || []).push(init);
})();
</script>
```

**这张图要看三件事**：

1. **三部分的起点是 3、193、327，不是等间距。** 第一部分 5 章、第二部分 5 章、第三部分只有 2 章，但第 12 章含附录和案例，篇幅并不小；不要按章数判断分量。
2. **条长只表示「到下一个结构起点之前」。** 第 5 章到 192、第 12 章到 376，这两个末端含 Part 分隔页或附录前的空间；把它们当成精确章长会多算。
3. **图/表分布很不均。** 第 2 章 15 张表、第 6 章 10 幅图、第 9 章 4 幅图；第 10 章 0 图 0 表，但公式密度高。图/表多不等于难，少也不等于简单。

### 图 0.2　26 个译本文件定位器

```html
<div class="viz" data-viz id="viz-00-files">
  <div class="viz-head">
    <p class="viz-title">图 0.2　26 个译本文件定位器</p>
    <p class="viz-sub">点一个文件，看它实际是什么、对应哪一讲、章起点在哪。HTML 编号不是章号；正文只有 chapter10–chapter23。数据来自本教程逐文件核对。</p>
  </div>
  <div class="viz-body">
    <div class="viz-controls">
      <div class="ctl">
        <label for="v0-kind">只看某一类</label>
        <select id="v0-kind">
          <option value="all">全部 26 个</option>
          <option value="front">前置材料（8）</option>
          <option value="part">Part 分隔页（3）</option>
          <option value="chapter">正文章（12）</option>
          <option value="appendix">软件附录（1）</option>
          <option value="back">References / Index（2）</option>
        </select>
      </div>
    </div>
    <div id="v0-files" class="file-grid"></div>
    <div class="viz-readout prose" id="v0-files-readout"></div>
  </div>
</div>
<script>
(function () {
  function init() {
    var grid = document.getElementById("v0-files");
    if (!grid || !window.GSDesign) return;
    var P = window.GSDesign;
    var sel = document.getElementById("v0-kind");
    var read = document.getElementById("v0-files-readout");
    var current = "chapter10.html";

    function kindClass(t) {
      if (t.kind === "chapter") {
        var c = P.chapterByTranslation(t.file);
        return c ? "kind-chapter" : "kind-chapter";
      }
      return "kind-" + t.kind;
    }

    function render() {
      var chosen = sel.value;
      grid.innerHTML = "";
      P.TRANSLATION.forEach(function (t) {
        if (chosen !== "all" && t.kind !== chosen) return;
        var b = document.createElement("button");
        b.type = "button";
        b.className = "file-chip " + kindClass(t);
        b.setAttribute("data-file", t.file);
        var c = P.chapterByTranslation(t.file);
        if (c) b.style.borderLeftColor = P.partColor(c.part);
        b.innerHTML = '<span class="fname">' + t.file.replace('.html', '') + '</span><span class="fdesc">' + t.label + '</span>';
        b.addEventListener("click", function () { select(t.file); });
        grid.appendChild(b);
      });
      select(current);
    }

    function select(file) {
      current = file;
      var t = P.translationAt(file);
      if (!t) return;
      Array.prototype.forEach.call(grid.children, function (b) {
        b.classList.toggle("active", b.getAttribute("data-file") === file);
      });
      var c = P.chapterByTranslation(file);
      var msg = "<b>" + file + "</b> → <b>" + t.label + "</b>。";
      if (t.printed !== null) msg += "章起点印刷页 <b>" + t.printed + "</b>（据 EPUB 目录，未用 PDF 复核）。";
      else msg += "目录未给这一页的印刷页码。";
      if (t.lecture) msg += "对应第 <b>" + t.lecture + "</b> 讲。";
      else msg += "不单独成讲。";
      if (c) msg += "<br>原书第 <b>" + c.num + "</b> 章；一级小节 <b>" + c.sections + "</b> 个；图 <b>" + c.figures + "</b>、表 <b>" + c.tables + "</b>（据 List of Figures / Tables）。";
      msg += "<br><span class='muted'>" + t.note + "</span>";
      read.innerHTML = msg;
    }

    sel.addEventListener("change", render);
    document.getElementById("viz-00-files").__redraw = render;
    render();
  }
  (window.__viz = window.__viz || []).push(init);
})();
</script>
```

**这张图要看三件事**：

1. **`chapter10.html` 不是第 10 章，是第 1 章。** 点它，读数会写「第 1 章，章起点 3，对应第 01 讲」。所有正文文件都整体前移了 9 个编号。
2. **`chapter09/15/21` 是 Part 分隔页，不是章。** 它们没有一级小节，也不单独成讲；把它们当章会多出三讲。
3. **`chapter24` 是软件附录，`chapter25/26` 是 References/Index。** 附录并入第 12 讲；后两者不单独成讲，但查术语时用。

### 图 0.3　三条学习路径

```html
<div class="viz" data-viz id="viz-00-path">
  <div class="viz-head">
    <p class="viz-title">图 0.3　三条学习路径（加完整路径，共四种走法）</p>
    <p class="viz-sub">选一条路径，亮起的讲次是建议顺序，灰掉的是可以后补的讲次。路径是教学编排，不是原书要求；第 6 章之前至少要读完第 1–3 章。</p>
  </div>
  <div class="viz-body">
    <div class="path-btns" id="v0-path-btns"></div>
    <div class="path-map" id="v0-path-map"></div>
    <div class="viz-readout prose" id="v0-path-readout"></div>
  </div>
</div>
<script>
(function () {
  function init() {
    var map = document.getElementById("v0-path-map");
    if (!map || !window.GSDesign) return;
    var P = window.GSDesign;
    var btns = document.getElementById("v0-path-btns");
    var read = document.getElementById("v0-path-readout");
    var current = "full";

    Object.keys(P.PATHS).forEach(function (key) {
      var b = document.createElement("button");
      b.type = "button";
      b.className = "viz-btn";
      b.textContent = P.PATHS[key].label;
      b.setAttribute("data-path", key);
      b.addEventListener("click", function () { select(key); });
      btns.appendChild(b);
    });

    P.LECTURES.forEach(function (l) {
      var d = document.createElement("div");
      d.className = "path-node";
      d.setAttribute("data-num", l.num);
      d.innerHTML = "<b>" + l.num + "</b>" + l.title + '<span class="part-tag">' + (l.part === "start" ? "开始" : P.partShort(l.part)) + "</span>";
      map.appendChild(d);
    });

    function select(key) {
      current = key;
      var path = P.PATHS[key];
      Array.prototype.forEach.call(btns.children, function (b) {
        b.classList.toggle("is-active", b.getAttribute("data-path") === key);
      });
      P.LECTURES.forEach(function (l) {
        var node = map.querySelector('[data-num="' + l.num + '"]');
        if (!node) return;
        var on = path.lectures.indexOf(l.num) >= 0;
        node.classList.toggle("on", on);
        node.classList.toggle("off", !on);
      });
      read.innerHTML = "<b>" + path.label + "</b>：讲次 " + path.lectures.join(" → ") +
        "，共 <b>" + path.lectures.length + "</b> 讲。<br>" + path.why +
        "<br><span class='muted'>灰掉的讲次不是不重要，而是这条路径暂时不读；完整路径包含全部 13 讲。</span>";
    }

    document.getElementById("viz-00-path").__redraw = function () { select(current); };
    select("full");
  }
  (window.__viz = window.__viz || []).push(init);
})();
</script>
```

**这张图要看三件事**：

1. **完整路径是 13 讲，不是 12 讲。** 00 讲本身算一讲；它不替代任何正文章。
2. **自适应单假设路径要保留第 4 章。** 第 9 章的估计与 p 值直接建立第 4 章的样本空间排序与重复置信区间上；跳过第 4 章，第 9 章会断。
3. **多重假设路径可以跳过第 4–5 章，但不能跳过第 6 章。** 第 11 章的闭合检验要与组合检验/条件错误函数衔接；第 6 章是桥。

## 案例 0.1　把一个期中分析问题拆成六问

> 这是一个**教学构造**的沟通场景，不是原书案例，也不构成监管建议。

**场景**：某 III 期优效性试验，主要终点是连续量表评分的变化。申办方想在第 50% 和 100% 信息时各做一次分析，并希望如果期中结果很好就提前停止；如果期中结果一般，就把样本量从 400 增加到 600。统计师被问：「这样做，I 类错误还守得住吗？要不要用 alpha spending？要不要用组合检验？」

按六问拆：

1. **要检验什么假设？** 优效性，单侧；主要终点一个；$H_0:\mu_T-\mu_C\le 0$ 对 $H_1:\mu_T-\mu_C>0$。如果还要看多个终点，多重性结构必须先说清。
2. **允许犯多少 I 类错误？** 单侧 $\alpha=0.025$（对应双侧 0.05 的常用约定）。期中停止和样本量重估都要花同一笔 $\alpha$；不能「先看一次不调整，再改样本量」。
3. **在哪些信息时点看数据？** 50% 与 100% 两个时点；信息量按计划样本量或事件数定义。若实际入组慢、信息时间偏离计划，要用 α 消耗函数按实际信息比例重新算边界。
4. **边界或 α 消耗怎么定？** 如果只停止/继续，可用 O'Brien–Fleming 或 Pocock 边界；如果还要改样本量，单靠 α 消耗不够，通常用**组合检验**（逆正态或 Fisher）把两阶段 p 值组合起来，或规定**条件错误函数**。
5. **期中允许改什么、依据什么？** 样本量从 400 增到 600；依据可以是条件功效，但条件功效里的效应量要预先规定（MCID、期中估计还是贝叶斯预测）。改样本量的规则必须写进方案，不能看着数据临时决定。
6. **最后怎样估计与报告？** 期中后的点估计有偏（第 4、9 章）；要报告整体 p 值、重复置信区间、调整后的点估计；样本量重估后的实际样本量与信息时间也要报告。

**这个案例的要点**：第 1–4 问决定「能不能提前停止」，第 5 问决定「能不能改样本量」，第 6 问决定「结果怎样解释」。很多方案只写了第 1–3 问，到了第 5 问才发现组合检验与 α 消耗没有预先设定；这时再补，I 类错误已经守不住了。

## R 复算：结构核算、对比度与一个预告

`code/chapter-00.R` 是教学实现，不是原书代码。它做四件事：核算全书结构；列出章起点与相邻间隔；核算译本文件构成与学习负担；检查主色在明暗主题下的 WCAG 对比度；最后用一个多元正态积分预告「重复检验为什么需要更大的临界值」。2026-11-18 在 R 4.6.0 实跑，退出码 0，输出如下（原样贴入）：

```text
=== 1. 全书结构 ===
 num                         title part start sections
   1                重复显著性检验    I     3        4
   2          各阶段规模相同的程序    I    27        5
   3          各阶段规模不同的设计    I    79        5
   4        置信区间、p 值与点估计    I   115        3
   5                          应用    I   137        4
   6            自适应成组序贯检验   II   193        5
   7          自适应设计的决策工具   II   237        5
   8                最优自适应设计   II   261        4
   9 两阶段自适应设计的估计与 p 值   II   277        4
  10        生存数据下的自适应设计   II   313        4
  11       自适应设计中的多重检验  III   327        3
  12                应用与案例研究  III   335        4

章数：12
一级小节合计：50
三部分的章数：I = 5 ，II = 5 ，III = 2 
13 讲 = 00 + 12 章；软件附录并入第 12 讲。

=== 2. 章起点与相邻间隔 ===
     from start next_start gap
  第 1 章     3         27  24
  第 2 章    27         79  52
  第 3 章    79        115  36
  第 4 章   115        137  22
  第 5 章   137        193  56
  第 6 章   193        237  44
  第 7 章   237        261  24
  第 8 章   261        277  16
  第 9 章   277        313  36
 第 10 章   313        327  14
 第 11 章   327        335   8
 第 12 章   335        377  42
     附录   377        383   6
注意：gap 是相邻结构起点的差，含章间分隔页/空白页，不是精确章长。
EPUB 目录不给章末页，因此本教程只引用章起点。

=== 3. 三部分的起点范围（只按章起点）===
Part I：第 1–5 章，起点 3–137（5 章）
Part II：第 6–10 章，起点 193–313（5 章）
Part III：第 11–12 章，起点 327–335（2 章）

=== 4. 译本 26 个 HTML 的构成 ===
translation_kind
       前置    软件附录      正文章       Index Part 分隔页  References 
          8           1          12           1           3           1 
合计：26 个文件 = 8 + 3 + 12 + 1 + 1 + 1
正文只有 12 章：chapter10–chapter23。

=== 5. 讲次与学习负担 ===
讲次：13（00 + 12 章）
每讲按 3–6 小时估算：39–78 小时；按每周 1 讲约 3 个月（每月 4.3 周）。

=== 6. 主色 #554a6b 的 WCAG 对比度 ===
浅色主题：accent #554a6b 对 surface #fdfefe = 8.06:1
浅色主题：accent #554a6b 对背景 #f4f7f8 = 7.57:1
反白：白字 #ffffff 对 accent #554a6b = 8.15:1
深色主题：accent #c3b8d9 对 surface #161d21 = 9.07:1
深色主题：accent #c3b8d9 对背景 #0f1417 = 9.87:1
对照 WCAG AA：正文 ≥ 4.5:1，大字号 ≥ 3:1；以上均通过。

=== 7. 预告：重复检验为什么需要更大的临界值 ===
K = 5 个等信息阶段，单侧 α = 0.025。
若每个阶段都用固定样本临界值 1.96：I 类错误 = 0.0709（名义 0.025，膨胀 2.8 倍）
把每阶段临界值统一提高到 c = 2.4132，I 类错误 = 0.0250。
这是 Pocock 型常数边界（等信息阶段）的一个数值预览；
第 1–2 章会给出正式定义、递推积分与设计比较。

=== 8. 一个 R 环境事实 ===
R 版本：R version 4.6.0 (2026-04-24)
mvtnorm 可用：TRUE
rpact 可用：FALSE
gsDesign 可用：FALSE
原书附录介绍 rpact 与 gsDesign，但本机未安装；教程用 base R 手写实现。
```

第 7 段不是原书表格，而是一个**方向性预告**：5 次等信息阶段、单侧 $\alpha=0.025$，如果每次都拿固定样本的 1.96 当临界值，整体 I 类错误不是 0.025，而是 0.0709；把每阶段临界值统一提高到 2.4132，才回到 0.0250。这个数就是等信息阶段的 Pocock 型常数边界。第 1–2 章会解释它怎么来的、为什么不是唯一选择、以及 O'Brien–Fleming 为什么前期更严、后期更松。

**数值口径**：`mvtnorm::pmvnorm` 用 `Miwa(steps = 128)`，在 5 维下是确定性的；联合分布的相关矩阵为 $\operatorname{corr}(Z_i,Z_j)=\sqrt{i/j}$（$i<j$），对应等信息阶段的独立增量。这里只做方向性核对，正式计算与表格复算在第 1–2 章。

## 练习

<div class="exercise">
<div class="ex-num">练习 0.1</div>
<p>用一句话说出本书的主张，并解释它为什么决定了「先成组序贯、后自适应」的章节顺序。不要照抄前言。</p>
<details><summary>展开答案</summary>
<div><p>要点：允许在期中做数据驱动修改的自适应设计，是带期中阶段的经典设计的<strong>推广</strong>；经典成组序贯设计是理解与实现它的<strong>基础</strong>。因此必须先会算联合分布、递归积分、α 消耗与经典边界（Part I），才能理解组合检验与条件错误函数怎样在「改了设计」之后仍守住 I 类错误（Part II–III）。如果反过来先学自适应，公式里的边界与联合分布会没有来由。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 0.2</div>
<p>本书明确排除哪些「自适应」主题？请至少列出五项，并说明作者为什么把它们排除在确证性框架之外。</p>
<details><summary>展开答案</summary>
<div><p>至少包括：自适应剂量探索、反应自适应随机化、贝叶斯设计方法、自适应回归建模、盲态样本量重估、DMC 的监管与运营细节、basket/umbrella/platform 试验。作者的理由是：本书只处理<strong>确证性假设检验框架下、数据驱动修改设计后仍控制 I 类错误</strong>的自适应；上述主题要么主要在探索性阶段使用，要么 I 类错误不是主要问题，要么属于运营/监管流程而非设计方法。排除不等于不重要，而是边界不同。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 0.3</div>
<p>第 1、4、6、9、12 章的章起点分别是多少？它们各属哪一部分？第 12 章为什么把软件附录并进来？</p>
<details><summary>展开答案</summary>
<div><p>第 1 章 3、第 4 章 115、第 6 章 193、第 9 章 277、第 12 章 335（均据 EPUB 目录，未用 PDF 复核）。第 1、4 章属第一部分；第 6、9 章属第二部分；第 12 章属第三部分。软件附录从 377 开始，内容是 rpact、gsDesign 等软件的评述，不是独立的统计方法章；单独设讲会打断第 12 章的案例线索，所以并入第 12 讲。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 0.4</div>
<p>为什么本书不能写「PDF 页 = 印刷页 + 23」？如果要在讲义里引用第 3 章的位置，正确的写法是什么？</p>
<details><summary>展开答案</summary>
<div><p>因为本书只有 EPUB，没有 PDF；没有 PDF 物理页，就没有「PDF 页」可换算。正确写法是：「据 EPUB 目录，第 3 章起于印刷页 79；章末页目录未列，未用 PDF 复核。」不能写「第 3 章 79–114」这种看似精确的范围，也不能写「PDF 页 102」。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 0.5</div>
<p>26 个译本 HTML 中，哪些是正文 12 章？哪些是前置、分隔页、附录与后置？请给出一个等式。</p>
<details><summary>展开答案</summary>
<div><p>正文 12 章是 <code>chapter10.html</code>–<code>chapter23.html</code>。等式：26 = 8 个前置（chapter01–08）+ 3 个 Part 分隔页（chapter09/15/21）+ 12 章（chapter10–23）+ 1 个软件附录（chapter24）+ 1 个 References（chapter25）+ 1 个 Index（chapter26）。注意 12 章的文件编号与章号相差 9。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 0.6</div>
<p>EPUB 里同一个公式为什么可能既有 MathML 又有 SVG？教程以哪个为准？表格为什么不能只在章 XHTML 里找？</p>
<details><summary>展开答案</summary>
<div><p>MathML 是可访问、可重排的公式标记，SVG 是 LaTeX 渲染出的固定版式图片；两者由不同转换流程产生，可能不同步。教程以<strong>英文正文 + MathML</strong> 为准，SVG 只作版式对照。表格在 EPUB 中被拆成独立的 <code>Table_*.xhtml</code> 文件，正文用链接指向表号；只读章 XHTML 会以为没有表，必须按链接取表文件。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 0.7</div>
<p>为什么教程说「图像 alt 文本不可靠」？举一个你会在第 2 章遇到的例子，并说明正确做法。</p>
<details><summary>展开答案</summary>
<div><p>EPUB 中一些 <code>..._Fig*.png</code> 的 alt 文本被自动写成「chemical structure」「electrical circuit」「flow chart」等与图无关的描述；依赖 alt 会得出错误图意。第 2 章的决策区域图应以英文图注、正文描述与图本身为准，alt 只当辅助；教程重绘时注明「原书图 2.1 的重新绘制」，不引用错误的 alt。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 0.8</div>
<p>本书有没有随书 R 代码或数据？如果没有，教程的复算规则是什么？为什么不能写「运行了 rpact」？</p>
<details><summary>展开答案</summary>
<div><p>EPUB 内没有 .R/.SAS/.csv/.txt/.zip 等代码或数据文件；第 2 版只在正文与附录里<strong>印刷</strong>了 rpact 命令，没有附可执行脚本。教程规则：用 base R 手写递归积分、α/β 消耗、组合检验、条件功效等，必要时用 mvtnorm 核对；所有模拟固定种子；代码标「教学实现，不是原书代码」；数据标「教学构造，非原书数据」。本机未安装 rpact/gsDesign，写「运行了 rpact」就是伪造输出。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 0.9</div>
<p>「已译 116/116」是什么意思？它能不能证明整章完整？为什么？</p>
<details><summary>展开答案</summary>
<div><p>它只是译本 HTML 里已有块的计数（例如 116 个块都已给出译文），不是对原章内容的覆盖审计。它不能证明整章完整：公式、表格、图注、脚注可能在转换中丢失或错位；「已译 n/n」只能说明「已有的块都译了」。教程仍要回 EPUB 英文与 MathML 核对关键内容。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 0.10</div>
<p>把「某试验计划在 50% 和 100% 信息时分析，若期中很好就提前停止，若一般就把样本量从 400 增到 600」拆成六问。哪一问最容易在方案里漏写？漏写会有什么后果？</p>
<details><summary>展开答案</summary>
<div><p>① 假设：优效、单侧、一个主要终点；② 错误率：单侧 0.025，期中停止与样本量重估共用；③ 信息时点：50% 与 100%，按实际信息比例校正；④ 边界/α 消耗：提前停止用 OF 或 Pocock，改样本量则需组合检验或条件错误函数；⑤ 期中改什么、依据什么：样本量 400→600，条件功效的效应量预先规定；⑥ 估计与报告：整体 p 值、重复置信区间、调整点估计、实际信息时间。最容易漏的是第 ⑤ 问的「依据什么」——只写「可增加样本量」而不写条件功效的效应量与阈值，等于允许看着数据临时决定；后果是 I 类错误无法保证、监管不接受、事后分析空间过大。</p></div>
</details>
</div>

## 英汉术语

| English | 中文 | 一句话解释 |
|---|---|---|
| group sequential design | 成组序贯设计 | 预先设定若干信息时点，累积数据分组分析，并按调整边界停止/继续 |
| interim analysis | 期中分析 | 在计划最终分析之前看数据并做决策 |
| repeated significance test | 重复显著性检验 | 对累积数据重复做显著性检验；不调整临界值会膨胀 I 类错误 |
| information time | 信息时间 | 期中信息量占最终信息量的比例；决定联合分布的相关性 |
| independent increments | 独立增量 | 不同信息时点之间的检验统计量增量相互独立 |
| recursive integration | 递归积分 | 利用独立增量结构，把多元正态积分化为一元积分的逐阶段递推 |
| alpha spending function | α 消耗函数 | 用累积信息比例规定到该时点为止最多花掉多少 α |
| beta spending function | β 消耗函数 | 用累积信息比例规定 II 类错误/无效停止的消耗 |
| Pocock design | Pocock 设计 | 各阶段使用相同（常数）临界值的成组序贯设计 |
| O'Brien–Fleming design | O'Brien–Fleming 设计 | 前期临界值很严、后期接近固定样本临界值的设计 |
| Wang–Tsiatis power family | Wang–Tsiatis 幂函数族 | 用参数 $\Delta$ 在 Pocock 与 OF 之间连续过渡的边界族 |
| futility boundary | 无效边界 | 期中结果不够好时停止试验的边界 |
| binding futility | 约束性无效边界 | 越过即必须停止；不停止会破坏 I 类错误控制 |
| nonbinding futility | 非约束性无效边界 | 越过建议停止，但继续试验仍可控制 I 类错误 |
| sample size inflation factor | 样本量膨胀因子 | 为弥补期中分析消耗而增加的最终样本量倍数 |
| average sample size (ASN) | 平均样本量 | 在给定效应量下，按停止规则得到的期望样本量 |
| conditional power | 条件功效 | 已知期中数据、按某个假定效应量算出的最终拒绝概率 |
| stochastic curtailment | 随机截尾 | 基于条件功效提前停止的统称 |
| combination test | 组合检验 | 把各阶段 p 值按预先权重组合成整体检验 |
| Fisher's product test | Fisher 乘积检验 | 用 $-2\sum\log p_k$ 组合各阶段 p 值 |
| inverse normal combination | 逆正态组合 | 用 $\sum w_k\Phi^{-1}(1-p_k)$ 组合各阶段 p 值 |
| conditional error function | 条件错误函数 | 给定期中数据后，第二阶段允许的最大条件 I 类错误 |
| conditional invariance principle | 条件不变性原理 | 自适应设计控制 I 类错误的核心：给定过去，未来的条件错误率不超过预定水平 |
| CRP principle | CRP 原则 | 条件拒绝概率（conditional rejection probability）原则 |
| adaptive design | 自适应设计 | 允许按期中数据修改设计要素，同时控制错误率的设计 |
| sample size reassessment | 样本量重估 | 期中根据数据重新估计并修改样本量 |
| adaptive treatment selection | 自适应治疗选择 | 期中选臂/选剂量，后续只保留被选中的治疗 |
| adaptive enrichment | 自适应富集 | 期中按亚组表现选择人群，后续只入组获益人群 |
| closed testing | 闭合检验 | 对每个交集假设做局部检验，再由交集关系推出全局结论 |
| intersection test | 交集检验 | 对交集假设 $H_I$ 做检验，用于闭合程序 |
| Dunnett test | Dunnett 检验 | 多个治疗臂与同一对照比较的多元检验 |
| overall p-value | 整体 p 值 | 自适应/多阶段设计下，按阶段排序定义的整体显著性 p 值 |
| repeated confidence interval | 重复置信区间 | 在多个期中时点同时保持覆盖率的置信区间 |
| median unbiased estimate | 中位数无偏估计 | 使估计量在真实值两侧的中位概率相等的估计 |
| maximum likelihood estimate (MLE) | 最大似然估计 | 期中停止后直接使用会偏的经典估计 |
| adaptive confidence interval | 自适应置信区间 | 考虑自适应抽样与停止规则后构造的区间 |
| log-rank test | 对数秩检验 | 比较生存曲线的非参数检验 |
| hazard ratio | 风险比 | 两组风险函数之比 |
| left truncation | 左截断 | 第二阶段只纳入更晚入组/更晚事件的患者，导致信息结构变化 |
| multiplicity | 多重性 | 同时检验多个假设造成的错误率膨胀 |
| family-wise error rate (FWER) | 族错误率 | 至少一个真原假设被错误拒绝的概率 |
| platform trial | 平台试验 | 同一疾病下持续加入/移除治疗的主方案试验（本书未展开） |
| rpact | R 包 rpact | Wassmer 等开发的成组序贯与自适应设计 R 包 |
| gsDesign | R 包 gsDesign | Anderson 开发的成组序贯设计 R 包 |

## 易错点

1. **拿 HTML 文件编号当章号。** `chapter10.html` 是第 1 章，不是第 10 章；正文只有 `chapter10`–`chapter23` 共 12 个文件。
2. **把 26 个译本 HTML 当成 26 章。** 其中 8 个前置、3 个分隔页、1 个附录、1 个 References、1 个 Index。
3. **套用「PDF = 印刷 + 23」。** 本书没有 PDF；这个偏移是别的书的，套过来会全体错位。
4. **把章起点当章末页。** EPUB 目录只给起点；「第 2 章 27」不等于「第 2 章 27–78」。
5. **把「条长」当章长。** 图 0.1 的条长是到下一個结构起点之前，含分隔页/空白页；不能拿来算每章页数。
6. **把「已译 n/n」当整章完整。** 它只是块计数；公式、表头、图注仍要回英文核对。
7. **只读章 XHTML 就以为没有表。** 表格在独立的 `Table_*.xhtml` 文件里，正文用链接指向。
8. **把 SVG 公式图当公式原文。** SVG 是版式渲染，可能与 MathML/正文不同步；以 MathML 与英文正文为准。
9. **依赖图像的 alt 文本。** 多处 alt 与图不符（chemical structure、electrical circuit 等）；不能当图注。
10. **以为书里有随书 R 代码。** 没有；只有印刷的 rpact 命令。教程用 base R 手写，标「教学实现」。
11. **以为装了 rpact 才能读这本书。** 不需要；rpact 是复算工具，不是理解方法的前提。本机未安装，教程照常复算。
12. **把「自适应」当成「可以随时改」。** 本书的自适应必须预先设定修改规则，并控制 I 类错误；方案修正不算自适应设计。
13. **把「资料已生成」当成「已掌握」。** `material_ready` 只表示资料可读、可练；掌握状态要等实际作答后再填。
14. **跳过第 1–3 章直接读第 6 章。** 组合检验与条件错误函数的计算基础在 Part I；跳过会变成背公式。

## 原书问题记录

本讲核对的是元信息、结构、页码与文件映射，尚未逐章核对正文数值。已记录：

1. **EPUB 没有 PDF 页码体系。** 目录只给章起点，章内没有逐页锚点；任何「第 X 页到第 Y 页」的精确范围都不能从 EPUB 直接得出。教程只写章起点，并注明未用 PDF 复核。
2. **表格单独成文件。** `Table_*.xhtml` 与章正文分离，正文只用链接指向表号；只读章 XHTML 会误以为正文没有表。
3. **公式双轨制。** 同一公式既有 MathML，又有 `TeX_Equ*.svg` / `TeX_IEq*.svg` 图片；两者可能不完全同步，公式以 MathML/英文正文为准，图片仅作版式对照。
4. **图像 alt 文本疑似自动生成且多处与图不符。** 例：第 2 章若干 `Fig*` 的 alt 描述「chemical structure」「electrical circuit」「flow chart」，与成组序贯设计图无关；不能依赖 alt 理解图意，也不能把 alt 当图注引用。
5. **译本文件数 ≠ 章数。** 26 个 HTML，但正文只有 12 章（`chapter10`–`chapter23`）；`chapter01`–`chapter08` 是前置，`chapter09/15/21` 是 Part 分隔页，`chapter24` 是软件附录，`chapter25` 是 References，`chapter26` 是 Index。
6. **译本「已译 n/n」只是块计数。** 它统计 HTML 里已有的块，不等于整章覆盖；公式、表格、图注仍需回 EPUB 英文核对。
7. **Part 分隔页没有印刷页码可引。** EPUB 目录只给 Part 标题，不给分隔页页码；教程不推定。
8. **第 2 版前言说 rpact 可复算「大部分表格与结果」**，但原书没有随书脚本；教程不能把 rpact 命令当成已运行的代码，也不能假定本机有 rpact。
9. **EPUB 的 `dcterms:modified` 是 2026-07-20，晚于版权页的 2025 年。** 这是电子文件的生成/修订时间，不是出版年；引用版次时用 2025 年第 2 版，不要写 2026。
10. **List of Figures / Tables 的条目数与正文插图数不是一回事。** 目录共 48 条图、40 条表；正文可能还有不编号的图或表，教程不按目录条数推断正文总数。

正文中的印刷错误、表格不一致、公式编号问题从第 01 讲开始逐条积累，按编号追加到 `README.md` 与 `progress.json`。

## 复习清单

- [ ] 能说出作者、版次、丛书、出版社、ISBN 与 DOI
- [ ] 能用一句话说出全书主张
- [ ] 能说出三部分的章数与章起点
- [ ] 能列出作者明确排除的主题（至少五项）
- [ ] 能复述六问主线
- [ ] 能说出 13 讲（00 + 12 章）的编排
- [ ] 能说出软件附录为什么并入第 12 讲
- [ ] 能说出每讲的固定骨架
- [ ] 能写出 `26 = 8 + 3 + 12 + 1 + 1 + 1`
- [ ] 能说出 `chapter10.html` 是第 1 章，不是第 10 章
- [ ] 能说出为什么本书没有「PDF = 印刷 + 23」
- [ ] 能正确引用「据 EPUB 目录，第 N 章起于印刷页 X」
- [ ] 能说出章末页与 Part 分隔页页码为什么不能引
- [ ] 能说出 MathML 与 SVG 的分工
- [ ] 能说出表格为什么在独立文件里
- [ ] 能说出 alt 文本不可靠的一个例子
- [ ] 能说出「已译 n/n」的含义与局限
- [ ] 能说出本书没有随书代码与数据
- [ ] 能说出 base R 复算的标注规则
- [ ] 能说出 rpact 与 gsDesign 的角色，以及本机未安装
- [ ] 能说出每讲 2–3 张自绘图、不复制原图的规则
- [ ] 能区分五档进度
- [ ] 能用 3–6 小时/讲估算学习负担
- [ ] 能说出三条学习路径的取舍
- [ ] 能说出下一讲的主题与位置

## 开工前自检

<div class="check">
<div class="check-q"><span class="label">自检 1</span>为什么本书的页码规则比前面几本更保守？少写页数范围会不会影响学习？</div>
<div class="check-a"><details><summary>展开答案</summary>
<div><p>因为本书只有 EPUB：目录只给章起点，章内没有逐页锚点，也没有 PDF 物理页可换算。保守规则（只写章起点、不写章末、不推定分隔页）是唯一不伪造信息的写法。少写页数范围不影响学习：章标题、节号与英文正文足以定位；真正影响理解的是公式与假设，而不是「这一章多少页」。反过来，如果编一个看似精确的范围，读者回查时会对不上，损失更大。</p></div>
</details></div>
</div>

<div class="check">
<div class="check-q"><span class="label">自检 2</span>第 2 版前言说 rpact 能复算「大部分表格与结果」。既然这样，为什么教程还要用 base R 手写？</div>
<div class="check-a"><details><summary>展开答案</summary>
<div><p>三个理由：① 本机没有安装 rpact，写「运行了 rpact」就是伪造；② 教程的目标是理解算法，不是记忆函数名；手写递归积分、组合检验与条件功效才能看清每一步在做什么；③ rpact 的输出版本会变，书中命令也可能随版本变化；base R 实现更稳定、可审计。rpact 仍然有价值：它可以在你自己的环境里做交叉核对，教程会在相关章节点明对应函数，但不把它当成讲义的计算引擎。</p></div>
</details></div>
</div>

<div class="check">
<div class="check-q"><span class="label">自检 3</span>如果一条学习路径跳过第 4 章，直接读第 9 章，会在哪里卡住？</div>
<div class="check-a"><details><summary>展开答案</summary>
<div><p>第 9 章的整体 p 值依赖<strong>阶段排序</strong>（stage-wise ordering），自适应置信区间依赖第 4 章的重复置信区间与样本空间排序；点估计的偏倚也直接沿用第 4 章的结论。跳过第 4 章，第 9 章会变成一堆没有定义的排序与区间公式。因此「自适应单假设」路径保留了第 4 章；只有「多重假设与案例」这条最短路径才暂时跳过，并注明第 9–10 章需另补。</p></div>
</details></div>
</div>

## 开始学习

准备好了就从第 01 讲：重复显著性检验开始。那一讲会回答本讲预告里的问题：为什么 5 次期中分析不能每次都拿 1.96 当临界值，调整后的边界怎样用递归积分算出来，以及 Pocock 与 O'Brien–Fleming 的设计差异怎样体现在平均样本量上。

如果你只想先判断这本书合不合胃口，可以先读第 1 章的前两节（重复显著性检验与基础知识），再跳到第 2 章的 Pocock / O'Brien–Fleming 对比——那是全书最能说明「边界选择改变试验行为」的一章。

> **下一讲**：第 1 章　重复显著性检验（待生成）—— 重复显著性检验的概念背景；固定检查时间表与调整临界值；检验效能与平均样本量；Armitage–McPherson 递归积分与独立增量结构。
