# 学习规划与工作流

> 这一讲不讲任何一个具体方法，也不推导任何公式。它回答四个问题：这本书在讲什么、19 讲怎么排、每一讲怎么用、以及教程里的页码、图表与数字是怎么核对的。**先读这一页，再决定从哪一章开始。**
>
> 本书是 Shein-Chung Chow 的**单作者专著**，不是监管法规汇编，也不是案例集。它有一条很清楚的主张：监管统计的任务不是把方法做得更复杂，而是让提交给监管机构的证据在审评中**站得住**——无偏、可靠、可重复，且能支撑获益–风险的判断。教程顺着这条主张讲，不把 18 章压成一套统一公式，也不把作者的个人意见写成监管条款。

## 学习目标

学完这一讲，你应该能：

1. 用一句话说出这本书的主题：药品（含生物制品与器械）注册提交审评与批准过程中使用的统计方法、证据标准与监管政策；
2. 说出监管统计（statistics in regulatory science）的定义，以及前言给出的三条原则；
3. 区分「实质性证据（substantial evidence）」与「证据总体（totality-of-the-evidence）」，并说出后者为什么在生物类似药开发中成为核心；
4. 说出全书 18 章的标题、印刷页范围与页数，并指出最长与最短的章；
5. 复述教程的四条线索，以及每一条回答的核心问题与主要代价；
6. 用「监管问题 → 估计/检验目标 → 终点与边界 → 数据缺陷处理 → 可重复/外推/一致性 → 监管可接受性」这条主线复述任一章节；
7. 说出 19 讲（00 + 18 章）的编排，以及每讲的固定骨架；
8. 用全书恒定的 +23 偏移，在印刷页与 PDF 物理页之间双向换算；
9. 说出译本 27 个 HTML 与 18 章正文的对应关系，不拿文件编号当章号；
10. 说出译本「原书第 A–B 页」元信息的错误，以及「已译 n/n」为什么不等于整章覆盖；
11. 说出正文 8 个章末空白页与参考文献末页的空白页，不把它们当缺页；
12. 说出第 3、10 章的随章 Appendix 在哪，为什么不单独设讲；
13. 说出本书没有随书 R 代码、SAS 只出现在第 17 章的说明与参考文献，以及复算的标注规则；
14. 区分「162 个图/图片元素」与「正文实际图数」，并说出每讲只重画 2–3 张图的规则；
15. 区分五档进度，不把「资料已生成」当成「已掌握」，并能估算全书学习负担。

## 先修检查

这一讲是规划，不需要先修。但后面 18 章会反复用到下面这些概念；哪一项不熟，先补哪一项，不要硬读第 3 章。

| 概念 | 在哪讲过 | 一句话回顾 |
|---|---|---|
| 假设检验、I/II 类错误、p 值、效能 | 《Clinical Trials: A Methodologic Perspective》；《Statistical Issues in Drug Development》 | 显著性回答「若 H0 为真，观察到这么极端结果的概率」；效能是 H1 为真时正确拒绝的概率 |
| 置信区间与假设检验的对应 | 《Statistical Issues in Drug Development》；《Estimands in Clinical Trials》 | 双侧 95% 区间不覆盖 0 等价于双侧 5% 检验拒绝；区间的尾面积与检验的单/双侧设定必须对齐 |
| 非劣效、等效与 TOST | 《Statistical Issues in Drug Development》第 15 章；《Group Sequential and Adaptive Methods》相关章 | 非劣效看单侧边界；等效看双侧区间是否整体落在 $[-\delta,\delta]$；TOST 是两个单侧检验的交 |
| 缺失机制 MCAR/MAR/MNAR | 《Clinical Trials with Missing Data》；《Estimands in Clinical Trials》 | 缺失机制决定填补是否有效；LOCF 在 MNAR 下通常有偏 |
| 多重性与 FWER/FDR | 《Multiple Testing Problems in Pharmaceutical Statistics》 | 多个假设一起检验时，不调整会放大假阳性；Bonferroni 控 FWER，BH 控 FDR |
| 样本量与效能函数 | 《Clinical Trials: A Methodologic Perspective》；《Group Sequential and Adaptive Methods》 | 样本量由效应量、方差、α、效能共同决定；非劣效与等效的样本量公式不同 |
| 多区域试验与区域一致性 | 《Group Sequential and Adaptive Methods》相关章；本教程第 11 章 | 整体显著不等于每个区域显著；区域交互与样本分配会影响一致性判断 |
| 生物等效与生物类似性 | 《Statistical Issues in Drug Development》生物等效章；本教程第 15 章 | 仿制药看 PK 参数的平均生物等效；生物类似药看证据总体与相似性，不是简单的平均等效 |
| R 基础 | 任意 R 入门 | 能写脚本、调用 `qnorm`/`pnorm`/`uniroot`/`optimize`、看懂 `data.frame` 即可；本书不需要专用包 |

**建议**：如果只熟悉「P 值大于 0.05 就不显著」这一层，先读第 1、3 章，再进入第 5 章的非劣效界值。第 4、5 章会用区间与边界的语言重讲同一件事。

## 这本书是什么

《Innovative Statistics in Regulatory Science》（监管科学中的创新统计学）由 Shein-Chung Chow（周贤忠）独著，CRC Press / Taylor & Francis Group 2020 年出版；Chapman & Hall/CRC Biostatistics Series；Hardback ISBN 978-0-3672-2476-9。作者是 Duke University School of Medicine 生物统计与生物信息学教授。

### 一本关于「证据能否被接受」的书

前言把主题说得很直接：在美国，药品（包括药物、生物制品与医疗器械）的注册批准，要求申请人在监管提交中提供关于安全性与有效性的**实质性证据**（21 CFR 第 314 节）。统计学的作用是保证这些证据的**准确性、可靠性与可重复性**。

由此，本书把「监管科学中的统计学」（statistics in regulatory science，或称 regulatory statistics）定义为：

> 在药品监管提交的审评与批准过程中所使用的、**有效的**统计学。

这个定义有两层含义：

1. 它不只是「方法清单」，还包括**监管政策、指南与关键临床倡议**的制定；
2. 「有效」（valid）不是数学上成立就算，而是要在审评语境中能支撑结论——这引出前言的三条原则。

### 三条原则

前言的原文可以压成三条，对应教程反复出现的三个问题：

| 原则 | 原文要点 | 对应的审评问题 |
|---|---|---|
| 1. 无偏且可靠 | 对安全性与有效性的实质性证据提供无偏、可靠的评估 | 估计量有没有偏？比较是否公平？ |
| 2. 质量、有效性与完整性 | 确保收集数据的质量、有效性与完整性，以支撑监管批准所需的实质性证据 | 数据是否完整？分析是否预先设定？ |
| 3. 非偶然且可重复 | 观察到的实质性证据不是仅由偶然产生；在相同实验条件下重复研究应可再现 | 结果能否重复？结论能否外推？ |

前言进一步建议遵循 ICH E9 指南中的**良好统计实践**（Good Statistics Practice, GSP）原则。注意：GSP 不是本书新造的缩写体系，而是作者对 ICH E9 统计原则的概括；教程引用时会注明这是作者表述。

### 目标读者与写作定位

作者在前言里列了三类读者：

- 政府监管机构中要对注册提交做关键决策的人；
- 为注册提交的研究提供统计支持的生物统计学家；
- 药代动力学、临床药理学、生物药剂学、临床研究与生物统计方向的研究生。

作者希望这本书成为监管机构、产业界与学术界之间的**桥梁**，并把它定位为「案头参考 + 最新进展综述」。这意味着：

- **不是教材式的从定义到定理**，而是按监管问题组织；
- **不是全面综述**，很多方法只给要点与监管语境，细节要回引文；
- **不是监管指南**，作者观点与 FDA 条款必须分开读。

### 这本书不是什么

- **不是法规汇编。** 它引用 21 CFR、ICH E9、FDA 指南与 FDAMA，但作者明确说「书中观点是作者个人的，不代表 Duke 或 FDA」。
- **不是软件手册。** 本书没有随书 R 代码；SAS 只在第 17 章说明模拟用 SAS 9.4，没有附程序。
- **不是数据档案。** 原书没有公开的受试者级数据；表格多为汇总、文献值或模拟设定。
- **不是 18 个方法的百科。** 它围绕监管可接受性选材，很多同等重要的方法只被提及或略过。

### 全书地图

| 章 | 印刷页 | 页数 | 图/表 | 一句话 |
|---|---|---|---|---|
| 1 导论 | <span class="nowrap">1–46</span> | 46 | 15/9 | 监管统计的定义与三条原则；混杂与交互、假设检验与 p 值、单侧/双侧、临床重要性、再现性与可推广性；复杂创新设计；十二个实际争议问题；全书目标 |
| 2 证据总体 | <span class="nowrap">47–64</span> | 18 | 6/3 | 实质性证据的监管解释；totality-of-the-evidence 与真实世界证据；实操挑战与构建 |
| 3 假设检验与置信区间 | <span class="nowrap">65–92</span> | 28 | 14/12 | 两条路径的对应与差异；TOST 与区间；新药 95% vs 仿制药/生物类似药 90%；样本量；Appendix 91–92 |
| 4 终点选择 | <span class="nowrap">93–122</span> | 30 | 14/13 | 终点的临床策略、终点间转换、策略比较；治疗指数函数的构造 |
| 5 非劣效性/等效性界值 | <span class="nowrap">123–152</span> | 30 | 28/4 | 非劣效 vs 等效；非劣效假设；界值选择方法与基于假阳性率风险的策略 |
| 6 缺失数据 | <span class="nowrap">153–178</span> | 26 | 2/1 | 缺失机制与填补；列联表的边际/条件填补；独立性检验；近年发展（178 为空白页） |
| 7 多重性 | <span class="nowrap">179–194</span> | 16 | 3/2 | 一般概念；监管视角与争议；多重比较调整方法（194 为空白页） |
| 8 样本量 | <span class="nowrap">195–218</span> | 24 | 2/1 | 不同设计下的样本量要求：平行、交叉、非劣效、等效/相似性、多终点与自适应 |
| 9 可重复性研究 | <span class="nowrap">219–240</span> | 22 | 5/5 | 可重复性的定义与监管要求；内部/外部可重复性；报告规范 |
| 10 外推 | <span class="nowrap">241–262</span> | 22 | 2/2 | 目标患者总体迁移；敏感度指数；统计推断与实例；Appendix 260–262 |
| 11 一致性评价 | <span class="nowrap">263–292</span> | 30 | 20/18 | 多区域试验的监管要求；区域间一致性；样本分配与判定局限（292 为空白页） |
| 12 多组分药物——TCM | <span class="nowrap">293–340</span> | 48 | 7/7 | 多组分药物的差异与考量；中医药开发、质量控制、稳定性与货架期；挑战与进展 |
| 13 自适应试验设计 | <span class="nowrap">341–366</span> | 26 | 7/1 | 定义；监管/统计视角；影响、挑战与障碍；示例与开发策略（366 为空白页） |
| 14 剂量选择标准 | <span class="nowrap">367–386</span> | 20 | 9/9 | 剂量选择标准；两阶段无缝设计的实施与示例；临床试验模拟 |
| 15 仿制药与生物类似药 | <span class="nowrap">387–410</span> | 24 | 4/1 | 根本差异；仿制药的定量评价；生物类似药的定量评价；一般评估方法；科学因素与实践问题（410 为空白页） |
| 16 精准医学 | <span class="nowrap">411–432</span> | 22 | 9/4 | 精准 vs 个体化医学；设计与分析；替代富集设计（432 为空白页） |
| 17 大数据分析 | <span class="nowrap">433–456</span> | 24 | 6/4 | 基本考量与类型；大数据分析的偏倚；Δ 与 μP − μN 的估计；模拟研究 |
| 18 罕见病药物开发 | <span class="nowrap">457–482</span> | 26 | 9/8 | 基本考量；创新设计；统计方法；试验评价；提交监管考虑的建议 |

正文 18 章合计 **482 页**，其中 **8 张章末空白页**（印刷 46、64、178、194、292、366、410、432），有正文 **474 页**；参考文献印刷 483–516（34 页，末页 516 空白）；索引印刷 517–530（14 页）。全书印刷页共 530 页，PDF 553 页。

**图/表计数说明**：表中「图/表」是译本正文中 `<figure>` 与 `<table>` 的元素数。每张 `<figure>` 通常含 1 个 `<img>`，所以「图片元素」会把图数翻倍；全书 162 个 `<figure>/<img>` 元素不是 162 张不同的图。教程每讲只重画 2–3 张非画不可的图。

### 篇幅与四条线索

教程把 18 章分成四条线索。**这是教学组织，不是原书分部**；原书没有「第几部分」的标题。

| 线索 | 章 | 页数 | 占正文 | 图/表 | 回答的问题 | 主要代价 |
|---|---|---|---|---|---|---|
| 监管统计的概念底座 | 1–5 | 152 | 31.5% | 77/41 | 什么样的证据算数？假设与区间怎样对应？终点与边界怎么选？ | 概念抽象、法规引用密集、案例少 |
| 证据质量 | 6–11 | 140 | 29.0% | 34/29 | 缺失、多重性、样本量、可重复性、外推、一致性怎样影响结论？ | 每章都要回到具体数据缺陷，不能只背方法 |
| 产品与设计专题 | 12–15 | 118 | 24.5% | 27/18 | 多组分药物、自适应设计、剂量选择、仿制药/生物类似药各走什么路径？ | 产品特异性强，术语与法规背景差异大 |
| 前沿与特殊人群 | 16–18 | 72 | 14.9% | 24/16 | 精准医学、大数据、罕见病的创新设计与监管可接受性怎么衔接？ | 方法仍在演进，书中观点与最新指南可能不同步 |
| **合计** | 1–18 | **482** | **100%** | **162/104** | | |

**页数不等于难度。** 最短的第 7 章只有 16 页，却要把 Bonferroni、Holm、固定序列与监管争议放在一起；第 12 章 48 页最长，但结构是「差异—考量—开发路径—挑战」的综述式，分学习单元后并不比第 5 章难。第 3 章 28 页，公式与区间对应最密；第 11 章 30 页，表格最多（18 张）。

### 这本书的六组张力

读任何一章，都可以把它放回下面六组张力之一：

1. **实质性证据 vs 证据总体**：新药要「substantial evidence」，生物类似药要「totality-of-the-evidence」；两者在法规语言上不同，在统计上却都要求证据链完整。
2. **假设检验 vs 置信区间**：同一结论的两种表达；p 值与区间尾面积必须对齐，否则会把 95% 与 90% 的差别误读成「标准不一」。
3. **统计显著 vs 临床重要**：样本量大时，微小差异也会显著；样本量小时，重大差异也可能不显著。监管要的是两者都成立。
4. **灵活 vs 可重复**：自适应设计给研究者灵活性，但每次修改都可能改变试验的问题；可重复性要求预先设定与完整报告。
5. **整体 vs 区域**：多区域试验的整体效应显著，不代表每个区域都显著；一致性评价要回答「能否外推到本区域」。
6. **创新 vs 可接受**：精准医学、大数据、罕见病要新的设计与证据形式，但监管可接受性仍取决于偏倚控制、预先设定与透明度。

## 监管统计的五问主线

教程每讲固定回答五个问题。它们不是五段摘要，而是读监管统计的固定检查表：

1. **监管问题是什么？** 是批准、标签、桥接、仿制药替代、生物类似性，还是区域注册？问题不同，证据标准不同。
2. **估计/检验目标是什么？** 要估的是均值差、率差、比值、生物等效参数，还是「相似性」这种多维概念？目标不确定，方法一定错位。
3. **终点与边界怎么定？** 主要终点、复合终点、替代终点；非劣效界值、等效界值、相似性界值。边界从哪来，能不能辩护？
4. **数据缺陷怎么处理？** 缺失、多重性、样本量不足、区域异质性、依从性差；处理方式是预先设定还是事后补救？
5. **结论能否外推、能否被监管接受？** 可重复性、一致性、外推、特殊人群；哪些结论是数据支持的，哪些是假设支持的？

> **一句话**：监管统计不是「算出一个 p 值」，而是让证据在**审评的逻辑**里站得住。

## 19 讲怎么排

| 讲 | 原书章 | 印刷页 | 线索 | 核心问题 |
|---|---|---|---|---|
| 00 | — | — | 开始 | 这本书讲什么、怎么读、页码怎么换算 |
| 01 | 1 | 1–46 | 概念底座 | 监管统计的基本概念与全书问题清单 |
| 02 | 2 | 47–64 | 概念底座 | 实质性证据与证据总体 |
| 03 | 3 | 65–92 | 概念底座 | 假设检验与置信区间怎样对应 |
| 04 | 4 | 93–122 | 概念底座 | 终点选择与治疗指数 |
| 05 | 5 | 123–152 | 概念底座 | 非劣效/等效界值怎么选 |
| 06 | 6 | 153–178 | 证据质量 | 缺失数据怎样填补与检验 |
| 07 | 7 | 179–194 | 证据质量 | 多重性怎样调整 |
| 08 | 8 | 195–218 | 证据质量 | 样本量怎样计算 |
| 09 | 9 | 219–240 | 证据质量 | 可重复性研究怎样设计与报告 |
| 10 | 10 | 241–262 | 证据质量 | 外推与敏感度指数 |
| 11 | 11 | 263–292 | 证据质量 | 多区域一致性怎样评价 |
| 12 | 12 | 293–340 | 产品设计 | 多组分药物/TCM 的开发与监管 |
| 13 | 13 | 341–366 | 产品设计 | 自适应设计的监管视角 |
| 14 | 14 | 367–386 | 产品设计 | 剂量选择标准与模拟 |
| 15 | 15 | 387–410 | 产品设计 | 仿制药与生物类似药的评价 |
| 16 | 16 | 411–432 | 前沿人群 | 精准医学与富集设计 |
| 17 | 17 | 433–456 | 前沿人群 | 大数据分析的偏倚与估计 |
| 18 | 18 | 457–482 | 前沿人群 | 罕见病的创新设计与监管建议 |

每讲只对应一个真实章节。第 12 章 48 页仍一讲，在讲义内分学习单元，不拆成两讲。

### 三条学习路径

- **完整路径**：00 → 01 → 02 → … → 18。适合系统学习，约 19 个学习单元。
- **实务路径**：00 → 03（假设/区间）→ 05（界值）→ 06（缺失）→ 07（多重性）→ 08（样本量）→ 11（一致性）→ 15（仿制药/生物类似药）。适合正在准备注册提交的人。
- **方法路径**：00 → 01 → 04（终点）→ 13（自适应）→ 14（剂量）→ 16（精准医学）→ 17（大数据）→ 18（罕见病）。适合做创新设计的人。

### 按工作场景查阅

| 你手上的问题 | 先读 |
|---|---|
| 申办方问「两个 pivotal 试验够不够」 | 第 2 章；第 9 章 |
| 统计师问「P 值和 95% CI 为什么结论不一致」 | 第 3 章 |
| 临床团队问「主要终点选生存还是替代终点」 | 第 4 章 |
| 做 active-control 试验，界值不会选 | 第 5 章 |
| 缺失超过 10%，要不要多重填补 | 第 6 章 |
| 有多个主要终点/多个剂量组 | 第 7 章 |
| 样本量算出来和文献差很多 | 第 8 章 |
| 审评员质疑「结果不可重复」 | 第 9 章 |
| 想把成人数据外推到儿童/老年人 | 第 10 章 |
| 多区域试验，某区域结果相反 | 第 11 章 |
| 中药/植物药申报 | 第 12 章 |
| 想用自适应设计但怕监管不接受 | 第 13、14 章 |
| 仿制药 BE 或生物类似药相似性 | 第 15 章 |
| 生物标志物富集设计 | 第 16 章 |
| RWD/RWE、机器学习 | 第 17 章 |
| 罕见病样本极少 | 第 18 章 |

## 每讲的固定骨架

```
# 第 N 章　标题
> 作者、印刷页/PDF 页、数据说明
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
> **下一讲**
```

讲义不是原书的逐段翻译，也不是摘要。它按原书小节顺序展开，但每节都要回答：这一节解决哪个监管问题？用了什么假设？公式在什么条件下失效？

## 页码系统：全书恒定 +23

**PDF 物理页 = 印刷页 + 23。全书恒定，章界处不跳变。**

锚点（印刷→PDF）：1→24、47→70、65→88、93→116、123→146、153→176、179→202、195→218、219→242、241→264、263→286、293→316、341→364、367→390、387→410、411→434、433→456、457→480、483→506、517→540、530→553。

**三个坑**：

1. **章首页最上方常是两行数字**：第一行是印刷页码，第二行才是章号（例：`1 | 1`、`47 | 2`、`293 | 12`）。不要把章号当页码，也不要拿 PDF 页号直接引用。
2. **译本标的 `p.N` 是 PDF 物理页**，不是印刷页。`chapter08.html` 开头写「原书第 24–69 页」，第 1 章的印刷页是 1–46。印刷页 = PDF 页 − 23。
3. **空白页没有页脚**。章末空白页用相邻页减 23 推算；不要因为译本没有 pagemark 就认定缺页。

### 空白页、Appendix 与索引

- **正文 8 张章末空白页**：印刷 46/64/178/194/292/366/410/432（PDF 69/87/201/217/315/389/433/455）。
- **参考文献末页也空白**：印刷 516（PDF 539）。
- **第 3 章 Appendix**：印刷 91–92（PDF 114–115），紧接 3.7 之后；随第 3 章成讲。
- **第 10 章 Appendix**：印刷 260–262（PDF 283–285），紧接 10.6 之后；随第 10 章成讲。
- **索引**：印刷 517–530（PDF 540–553）。**原书有索引**，但索引不单独设讲，只在查术语时使用。这一点与上一本 Bayesian Designs 不同——那本的索引页缺失。

### 译本的页码标记是否可信

18 个正文文件的 `pagemark` 连续覆盖 PDF 24–505（`chapter08` 24–69、`chapter09` 70–87、…、`chapter25` 480–505）；`chapter26` 506–539、`chapter27` 540–553。**译本页码标记连续，没有缺页号**。但「已译 n/n」只统计 HTML 里已有的块，**不等于整章覆盖**；公式、表格、图题必须回英文 PDF 核对。

## 译本 27 个 HTML ≠ 18 章

| 译本文件 | 实际内容 | PDF 页 |
|---|---|---|
| `chapter01.html` | 封面 | 1 |
| `chapter02.html` | 半扉页 | 2–3 |
| `chapter03.html` | 扉页 | 4 |
| `chapter04.html` | 版权页 | 5 |
| `chapter05.html` | 目录 | 6–16（印刷 v–xv） |
| `chapter06.html` | 前言 | 18–20（印刷 xvii–xix） |
| `chapter07.html` | 作者页 | 22（印刷 xxi） |
| `chapter08.html`–`chapter25.html` | **第 1–18 章** | 24–505 |
| `chapter26.html` | 参考文献 | 506–539（印刷 483–516） |
| `chapter27.html` | 索引 | 540–553（印刷 517–530） |

**前置材料不单独成讲**：`chapter01`–`chapter07` 对应 PDF 1–23；其中 PDF 17、21、23 是空白页。正文从 PDF 24（印刷 1）开始。

## 图表与数据政策

1. **不拷贝原书图片。** 讲义中的交互图与静态图全部重画，图题注明「原书图 X.Y 的重新绘制」或「教学构造」。
2. **每讲 2–3 张图。** 18 章译本共 104 张表、162 个 `<figure>/<img>` 元素；全搬会淹没讲解，也涉及版权。其余图表用文字或精简表概括，并给出原书页码。
3. **三类数字**：
   - **原书数据**：逐格转录并复算，注明印刷页；
   - **教学构造**：按书中情景模拟，标「教学构造，非原书数据」；
   - **教学补充**：原书没有的推导或与其他教程的对接，标「教学补充」。
4. **没有受试者级数据。** 原书正文是公式、汇总表、监管案例与模拟结果；不能把书中的监管案例当成试验证据，也不能把教学模拟当成监管结论。

## 无 R 代码与教学实现

正文文本检索未见 `library(`、`set.seed`、`R code`。SAS 只在第 17 章（印刷 450 / PDF 473）说明「模拟与数据分析用 SAS 9.4 完成」，其余出现均在参考文献（PDF 508、513、521、537）；**本书不附 SAS 程序**。

因此教程的代码政策是：

- 复算以 **base R 为主**：假设检验、置信区间、TOST、非劣效/等效界值手写公式，必要时用 `uniroot`/`optimize` 求解；
- 样本量与效能：手写正态/二项近似，必要时用小规模模拟核对；
- 缺失数据、多重性、可重复性：手写插补/检验程序与固定种子模拟；
- 多元正态或联合分布：可用 `mvtnorm`；
- **所有模拟固定随机种子**并给出可复现代码；**不得写「运行了原书 SAS 程序」或伪造输出**；
- 手写实现一律标「教学实现，不是原书代码/SAS 输出」。

本机 R 4.6.0，已装 `survival`、`mvtnorm`、`ggplot2`、`dplyr`、`knitr`、`MASS`、`nnet`、`lme4`、`boot`、`rpart`、`splines`；本书不需要专用 Bayesian/剂量探索包。

## 教学补充：三条原则与「可重复」的监管含义

这一节不是原书内容，而是帮助你理解为什么前言把「可重复」放在第三条原则。

监管批准要求「实质性证据」，而实质性证据通常来自**至少两项充分且良好对照的研究**。两项研究都显著，才构成 substantial evidence；两项都显著且方向一致，才谈得上可重复。于是：

- 单项研究的 p 值再小，也只是**一项**证据；
- 两项研究的 p 值都接近 0.05，合并起来仍可能很脆弱；
- 一项很大的研究，按 FDAMA 1997 第 115 节，可在特定条件下替代两项 pivotal 研究，但需要**确证性证据**。

本书第 1、9 章反复处理的就是这个张力：**统计显著 ≠ 可重复**。第 9 章会给出可重复性的操作定义与报告规范；第 1 章则用「再现概率」（reproducibility probability）说明，第一次试验 p 值刚过 0.05 时，第二次试验再次显著的概率可能只有五成左右（原书表 1.6：已知 σ² 时 |T|=1.96 对应 0.500；未知 σ²、n=30 时对应 0.473）。

## 交互演示

### 图 0.1　18 章的篇幅与四条线索

```html
<div class="viz" data-viz id="viz-00-map">
  <div class="viz-head">
    <p class="viz-title">图 0.1　18 章的篇幅与四条线索</p>
    <p class="viz-sub">每条横条是一章的印刷页范围（1–482），长度按页数缩放；颜色按教程的四条线索。灰色区是参考文献 483–516 与索引 517–530，红色虚线标出章末空白页。原书页码地图的教学重绘，非原书图片。</p>
  </div>
  <div class="viz-body">
    <div class="viz-controls">
      <div class="ctl">
        <label for="v0-part">只看某一条线索</label>
        <select id="v0-part">
          <option value="all">全部</option>
          <option value="base">监管统计的概念底座（第 1–5 章）</option>
          <option value="quality">证据质量（第 6–11 章）</option>
          <option value="product">产品与设计专题（第 12–15 章）</option>
          <option value="frontier">前沿与特殊人群（第 16–18 章）</option>
        </select>
      </div>
      <div class="ctl">
        <label for="v0-labels">右侧标签</label>
        <select id="v0-labels">
          <option value="pages">章名与页数</option>
          <option value="figs">图/表数量</option>
        </select>
      </div>
      <div class="ctl">
        <label style="font-weight:400;color:var(--ink-2)"><input type="checkbox" id="v0-blank" checked> 显示章末空白页</label>
      </div>
    </div>
    <p class="viz-scroll-hint">窄屏可左右滑动查看完整图</p>
    <div id="v0-map" class="chart-scroll"></div>
    <div class="viz-readout prose" id="v0-map-readout"></div>
    <div class="viz-legend">
      <span class="item"><span class="swatch" style="background:var(--series-1)"></span>概念底座</span>
      <span class="item"><span class="swatch" style="background:var(--series-2)"></span>证据质量</span>
      <span class="item"><span class="swatch" style="background:var(--series-3)"></span>产品设计</span>
      <span class="item"><span class="swatch" style="background:var(--series-4)"></span>前沿人群</span>
      <span class="item"><span class="swatch" style="background:var(--ink-3);opacity:.25"></span>参考文献 / 索引</span>
      <span class="item"><span class="swatch" style="background:var(--danger);opacity:.55"></span>红色虚线 = 章末空白页</span>
    </div>
  </div>
</div>
<script>
(function () {
  function init() {
    var host = document.getElementById("v0-map");
    if (!host || !window.RegStats) return;
    var P = window.RegStats;
    var sel = document.getElementById("v0-part");
    var labels = document.getElementById("v0-labels");
    var blank = document.getElementById("v0-blank");
    var read = document.getElementById("v0-map-readout");
    var blanks = P.CHAPTERS.filter(function (c) { return c.blankEnd; }).map(function (c) { return c.blankEnd; });

    function draw() {
      var chosen = sel.value;
      var chart = new P.Chart(host, {
        height: 620,
        margin: { top: 34, right: 60, bottom: 50, left: 214 },
        xDomain: [0, 532],
        yDomain: [0, 20],
        yGrid: false,
        yTickValues: [],
        xTickValues: [0, 100, 200, 300, 400, 500],
        xFormat: function (v) { return v; },
        yFormat: function () { return ""; }
      });
      chart.setScales().axes();
      chart.text((chart.m.left + chart.W - chart.m.right) / 2, chart.H - 8, "印刷页", { anchor: "middle", color: "var(--ink-3)", size: 12 });

      /* 参考文献与索引：最底部两行（第 19、20 行） */
      chart.rect(483, 1.14, 34, 0.72, { color: "var(--ink-3)", opacity: 0.10, radius: 2 });
      chart.text(chart.x(500), chart.y(1.5), "参考文献 483–516", { anchor: "middle", size: 9, color: "var(--ink-3)" });
      chart.rect(517, 0.14, 14, 0.72, { color: "var(--ink-3)", opacity: 0.10, radius: 2 });
      chart.text(chart.x(524), chart.y(0.5), "索引 517–530", { anchor: "middle", size: 8.5, color: "var(--ink-3)" });

      /* 章末空白页 */
      if (blank.checked) {
        for (var b = 0; b < blanks.length; b++) {
          var bx = chart.x(blanks[b] + 0.5);
          P.el("line", {
            x1: bx, x2: bx, y1: chart.m.top, y2: chart.H - chart.m.bottom,
            stroke: "var(--danger)", "stroke-width": 1, "stroke-dasharray": "3 4", opacity: 0.55,
          }, chart.plotG);
        }
      }

      for (var i = 0; i < P.CHAPTERS.length; i++) {
        var c = P.CHAPTERS[i];
        var rowTop = i;              // 0 = 第 1 章，顶部
        var yb = 20 - (rowTop + 1) + 0.14;
        var cy = chart.y(20 - (rowTop + 1) + 0.5);
        var dim = chosen !== "all" && c.part !== chosen;
        var op = dim ? 0.15 : 0.95;
        chart.rect(c.start, yb, c.end - c.start + 1, 0.72, { color: P.partColor(c.part), opacity: op, radius: 2 });
        var num = (c.num < 10 ? "0" : "") + c.num;
        chart.text(8, cy, num, { size: 11.5, weight: 700, mono: true, color: dim ? "var(--ink-3)" : "var(--accent)", opacity: dim ? 0.45 : 1 });
        var lab = labels.value === "figs"
          ? (c.short + " · " + c.figures + " 图 / " + c.tables + " 表")
          : (c.short + " · " + (c.end - c.start + 1) + " pp");
        chart.text(34, cy, lab, { size: 10.2, color: dim ? "var(--ink-3)" : "var(--ink-2)", opacity: dim ? 0.45 : 1 });
        if (c.blankEnd && blank.checked) {
          chart.text(chart.x(c.blankEnd + 0.5) + 2.5, cy, "空白", { size: 8, color: "var(--danger)", opacity: 0.8 });
        }
      }

      var arr = chosen === "all" ? P.CHAPTERS : P.CHAPTERS.filter(function (c) { return c.part === chosen; });
      var pages = arr.reduce(function (s, c) { return s + (c.end - c.start + 1); }, 0);
      var figs = arr.reduce(function (s, c) { return s + c.figures; }, 0);
      var tabs = arr.reduce(function (s, c) { return s + c.tables; }, 0);
      var longest = arr.reduce(function (a, c) { return (c.end - c.start) > (a.end - a.start) ? c : a; }, arr[0]);
      var shortest = arr.reduce(function (a, c) { return (c.end - c.start) < (a.end - a.start) ? c : a; }, arr[0]);
      var msg = "";
      if (chosen === "all") {
        msg += "全书 <b>18 章</b>、正文 <b>482</b> 页（含 8 张章末空白页，有正文 <b>474</b> 页）。最长的是第 <b>12</b> 章，<b>48</b> 页；最短的是第 <b>7</b> 章，<b>16</b> 页。";
        msg += "<br>四条线索：概念底座 <b>152</b> 页（31.5%）、证据质量 <b>140</b> 页（29.0%）、产品设计 <b>118</b> 页（24.5%）、前沿人群 <b>72</b> 页（14.9%）。";
      } else {
        msg += "这条线索是「<b>" + P.partLabel(chosen) + "</b>」：<b>" + arr.length + "</b> 章（" + arr.map(function (c) { return c.num; }).join("、") + "），";
        msg += "合计 <b>" + pages + "</b> 页，占正文 <b>" + (100 * pages / 482).toFixed(1) + "%</b>；图 <b>" + figs + "</b>、表 <b>" + tabs + "</b>。";
        msg += "<br>最长的是第 <b>" + longest.num + "</b> 章（" + (longest.end - longest.start + 1) + " 页）；最短的是第 <b>" + shortest.num + "</b> 章（" + (shortest.end - shortest.start + 1) + " 页）。";
      }
      if (blank.checked) {
        msg += "<br><b>章末空白页</b>：第 1、2、6、7、11、13、15、16 章的最后一页（印刷 46、64、178、194、292、366、410、432）。它们计入章范围，但没有正文；参考文献末页印刷 516 也空白。";
      } else {
        msg += "<br>空白页已隐藏；不计空白页时正文图 <b>" + figs + "</b>、表 <b>" + tabs + "</b> 不变。";
      }
      read.innerHTML = msg;
    }

    sel.addEventListener("change", draw);
    labels.addEventListener("change", draw);
    blank.addEventListener("change", draw);
    document.getElementById("viz-00-map").__redraw = draw;
    draw();
  }
  (window.__viz = window.__viz || []).push(init);
})();
</script>
```

**这张图要看三件事**：

1. **第 12 章 48 页，比第二名多 18 页。** 它是全书唯一超过 40 页的章；分学习单元，但不要把它当成两章。第 7 章 16 页最短，却要处理最容易被审评员追问的多重性问题。
2. **四条线索并不等宽。** 概念底座 152 页、证据质量 140 页、产品设计 118 页、前沿人群 72 页。**页数少不等于简单**：前沿人群 72 页里，精准医学、大数据、罕见病三章都要跨到设计、政策与分析。
3. **红色虚线标出 8 张章末空白页。** 印刷 46、64、178、194、292、366、410、432 分别是第 1、2、6、7、11、13、15、16 章的最后一页。译本页标跳号时，先确认是不是这些页。

### 图 0.2　印刷页 ↔ PDF 物理页换算器

```html
<div class="viz" data-viz id="viz-00-page">
  <div class="viz-head">
    <p class="viz-title">图 0.2　印刷页 ↔ PDF 物理页换算器</p>
    <p class="viz-sub">拖动或输入印刷页，图上的红线标出位置，读数给出 PDF 物理页、所在章、译本文件与空白页/Appendix 标记。全书偏移恒为 +23；译本标的「原书第 A–B 页」是 PDF 页，不是印刷页。PDF 1–23 是前置材料，图上无法定位，读数栏会单独说明。</p>
  </div>
  <div class="viz-body">
    <div class="viz-controls">
      <div class="ctl">
        <label for="v0-page-num">印刷页</label>
        <input type="number" id="v0-page-num" min="1" max="530" step="1" value="123">
      </div>
      <div class="ctl">
        <label for="v0-pdf-num">PDF 物理页</label>
        <input type="number" id="v0-pdf-num" min="24" max="553" step="1" value="146">
      </div>
      <div class="ctl">
        <label for="v0-page-range">拖动 <output id="v0-page-out">123</output></label>
        <input type="range" id="v0-page-range" min="1" max="530" step="1" value="123">
      </div>
    </div>
    <p class="viz-scroll-hint">窄屏可左右滑动查看完整图</p>
    <div id="v0-page-fig" class="chart-scroll"></div>
    <div class="viz-readout prose" id="v0-page-readout"></div>
  </div>
</div>
<script>
(function () {
  function init() {
    var host = document.getElementById("v0-page-fig");
    if (!host || !window.RegStats) return;
    var P = window.RegStats;
    var inp = document.getElementById("v0-page-num");
    var pdfInp = document.getElementById("v0-pdf-num");
    var range = document.getElementById("v0-page-range");
    var out = document.getElementById("v0-page-out");
    var read = document.getElementById("v0-page-readout");
    var current = 123;

    function draw() {
      var chart = new P.Chart(host, {
        height: 150,
        margin: { top: 30, right: 24, bottom: 34, left: 24 },
        xDomain: [1, 553],
        yDomain: [0, 1],
        yGrid: false,
        yTickValues: [],
        xTickValues: [1, 100, 200, 300, 400, 500, 553],
        xFormat: function (v) { return v; },
        yFormat: function () { return ""; }
      });
      chart.setScales().axes();
      chart.text((chart.m.left + chart.W - chart.m.right) / 2, chart.H - 8, "PDF 物理页", { anchor: "middle", color: "var(--ink-3)", size: 12 });

      /* 前置材料 */
      chart.rect(1, 0.28, 22, 0.44, { color: "var(--ink-3)", opacity: 0.12 });
      chart.text(chart.x(11.5), chart.y(0.5), "前置", { anchor: "middle", size: 9, color: "var(--ink-3)" });

      /* 各章 */
      for (var i = 0; i < P.CHAPTERS.length; i++) {
        var c = P.CHAPTERS[i];
        var x0 = c.start + P.OFFSET;
        var w = c.end - c.start + 1;
        chart.rect(x0, 0.28, w, 0.44, { color: P.partColor(c.part), opacity: 0.75 });
      }

      /* 参考文献与索引：两段太窄，合并成一个标签，避免文字重叠 */
      chart.rect(P.BIB_START + P.OFFSET, 0.28, P.BIB_END - P.BIB_START + 1, 0.44, { color: "var(--ink-3)", opacity: 0.14 });
      chart.rect(P.INDEX_START + P.OFFSET, 0.28, P.INDEX_END - P.INDEX_START + 1, 0.44, { color: "var(--ink-3)", opacity: 0.26 });
      chart.text(chart.x(529.5), chart.y(0.5), "参考文献/索引", { anchor: "middle", size: 8.5, color: "var(--ink-3)" });

      var pdf = current + P.OFFSET;
      chart.vline(pdf, { color: "var(--danger)", dash: "none" });
      chart.text(chart.x(pdf) + 4, chart.m.top - 12, "PDF " + pdf, { size: 9.5, color: "var(--danger)", weight: 700 });

      var info = P.chapterAt(current);
      var msg = "印刷页 <b>" + current + "</b> → PDF 物理页 <b>" + pdf + "</b>（偏移 +23）。";
      if (info && info.kind === "chapter") {
        var c = info.chapter;
        msg += "<br>所在章：<b>第 " + c.num + " 章　" + c.title + "</b>（印刷 " + c.start + "–" + c.end + "，PDF " + (c.start + P.OFFSET) + "–" + (c.end + P.OFFSET) + "）。";
        msg += "<br>译本文件：<b>" + c.translation + "</b>；本页是该章第 <b>" + info.pageInChapter + "</b> / " + info.pages + " 页。";
        if (info.blank) msg += "<br><b>这是章末空白页</b>：计入章范围，但没有正文。";
        if (info.appendix) msg += "<br><b>这是随章 Appendix</b>（" + c.appendix[0] + "–" + c.appendix[1] + "），不单独成讲。";
      } else if (info && info.kind === "bibliography") {
        msg += "<br>所在部分：<b>参考文献</b>（印刷 483–516，PDF 506–539）；本页是第 " + info.pageInChapter + " / " + info.pages + " 页。";
        if (info.blank) msg += "<br><b>这是参考文献末页的空白页</b>。";
      } else if (info && info.kind === "index") {
        msg += "<br>所在部分：<b>索引</b>（印刷 517–530，PDF 540–553）；本页是第 " + info.pageInChapter + " / " + info.pages + " 页。索引不单独成讲。";
      } else {
        msg += "<br>输入超出正文范围，请检查页码。";
      }
      msg += "<br><span class='muted'>PDF 1–23 是封面、目录、前言与作者页（另含空白页 17、21、23），不能按印刷页定位。</span>";
      read.innerHTML = msg;
    }

    function setPage(v) {
      current = Math.max(1, Math.min(530, Math.round(+v || 1)));
      inp.value = current;
      range.value = current;
      out.value = current;
      pdfInp.value = current + 23;
      draw();
    }

    inp.addEventListener("change", function () { setPage(inp.value); });
    pdfInp.addEventListener("change", function () {
      setPage((+pdfInp.value || 24) - 23);
    });
    range.addEventListener("input", function () { setPage(range.value); });
    document.getElementById("viz-00-page").__redraw = draw;
    setPage(123);
  }
  (window.__viz = window.__viz || []).push(init);
})();
</script>
```

**这张图要看三件事**：

1. **红线在图上的位置与读数必须一致。** 输入 123，红线应落在第 5 章（PDF 146）；输入 1，落在全图的左端（PDF 24）。
2. **空白页与 Appendix 有独立标记。** 输入 46、64、178、194、292、366、410、432 会提示章末空白页；输入 91–92 或 260–262 会提示随章 Appendix。
3. **索引不是「正文之外的附录」。** 输入 517–530 会显示索引范围；它不单独成讲，但查术语时用。

## R 复算：页码地图与结构核算

`code/chapter-00.R` 是教学实现，不是原书代码。它把本讲出现的页数、百分比、图/表总数与 21 个偏移锚点算一遍；2026-11-15 在 R 4.6.0 实跑，exit 0，输出如下（原样贴入）：

```text
=== 1. 全书总量 ===
章数：18
正文印刷页：1–482，合计 482 页
其中章末空白页：8 页；有正文：474 页
图（译本 <figure>）合计：162；表（译本 <table>）合计：104

=== 2. 四条线索 ===
概念底座 章  1– 5（5 章） 页 152（31.5%） 图 77 表 41
证据质量 章  6–11（6 章） 页 140（29.0%） 图 34 表 29
产品设计 章 12–15（4 章） 页 118（24.5%） 图 27 表 18
前沿人群 章 16–18（3 章） 页  72（14.9%） 图 24 表 16

=== 3. 最长与最短 ===
最长：第 12 章（48 页）；最短：第 7 章（16 页）
正文 > 25 页的章：1、3、4、5、6、11、12、13、18

=== 4. 页码偏移锚点复核（印刷 -> PDF）===
21 个锚点全部满足 PDF = 印刷 + 23： TRUE 
参考文献：印刷 483–516 -> PDF 506–539；索引：印刷 517–530 -> PDF 540–553

=== 5. 章末空白页（印刷 / PDF）===
第 1 章：印刷 46 / PDF 69
第 2 章：印刷 64 / PDF 87
第 6 章：印刷 178 / PDF 201
第 7 章：印刷 194 / PDF 217
第 11 章：印刷 292 / PDF 315
第 13 章：印刷 366 / PDF 389
第 15 章：印刷 410 / PDF 433
第 16 章：印刷 432 / PDF 455

=== 6. 每章页数与图/表（供 00 讲表格核对）===
01 导论       印刷   1- 46 (46 pp)  PDF  24- 69  图 15  表  9
02 证据总体 印刷  47- 64 (18 pp)  PDF  70- 87  图  6  表  3
03 假设与区间 印刷  65- 92 (28 pp)  PDF  88-115  图 14  表 12
04 终点选择 印刷  93-122 (30 pp)  PDF 116-145  图 14  表 13
05 NI/EQ 界值 印刷 123-152 (30 pp)  PDF 146-175  图 28  表  4
06 缺失数据 印刷 153-178 (26 pp)  PDF 176-201  图  2  表  1
07 多重性    印刷 179-194 (16 pp)  PDF 202-217  图  3  表  2
08 样本量    印刷 195-218 (24 pp)  PDF 218-241  图  2  表  1
09 可重复性 印刷 219-240 (22 pp)  PDF 242-263  图  5  表  5
10 外推       印刷 241-262 (22 pp)  PDF 264-285  图  2  表  2
11 一致性评价 印刷 263-292 (30 pp)  PDF 286-315  图 20  表 18
12 TCM          印刷 293-340 (48 pp)  PDF 316-363  图  7  表  7
13 自适应设计 印刷 341-366 (26 pp)  PDF 364-389  图  7  表  1
14 剂量选择 印刷 367-386 (20 pp)  PDF 390-409  图  9  表  9
15 仿制药/生物类似药 印刷 387-410 (24 pp)  PDF 410-433  图  4  表  1
16 精准医学 印刷 411-432 (22 pp)  PDF 434-455  图  9  表  4
17 大数据    印刷 433-456 (24 pp)  PDF 456-479  图  6  表  4
18 罕见病    印刷 457-482 (26 pp)  PDF 480-505  图  9  表  8

=== 7. 学习负担粗算 ===
每讲按 3–6 小时（读原文 + 讲义 + 练习）估算：19 讲合计 57–114 小时；若每周 1 讲，约 4.4 个月（每月按 4.3 周）。

=== 8. 一个与正文有关的数值检查：95% vs 90% 区间的尾面积 ===
新药双侧 95%：每尾面积 0.0250；仿制药/生物类似药双侧 90%：每尾面积 0.0500
单侧 5% 临界值 z = 1.6449；双侧 5% 的临界值 z = 1.9600；两者平方 = 3.8415 与 2.7055
```

第 8 段不是原书内容，而是为了说明第 3 章的核心张力：**双侧 95% 区间与单侧 5% 检验在尾面积上不是同一件事**。新药常用双侧 95%（每尾 2.5%），仿制药/生物类似药常用双侧 90%（每尾 5%）；这并不自动等于「对仿制药放松要求」，因为对应的检验假设不同（点假设 vs 区间假设）。第 3 章会把这笔账算清。

## 案例 0.1　把一个监管问题拆成五问

> 这是一个**教学构造**的沟通场景，不是原书案例，也不构成监管建议。

**场景**：某公司要为一个已获批的抗体药开发皮下注射（SC）剂型，计划用「SC 剂型 vs 已批准的 IV 剂型」的桥接研究支持新剂型批准。团队问：「能不能只做一个 30 人的 PK 相似性研究？」

按五问拆：

1. **监管问题**：这是新剂型的桥接，不是新分子实体的首次批准。要回答的是「SC 与 IV 在暴露上是否足够相似，使疗效与安全性的既有证据可以沿用」。
2. **估计/检验目标**：PK 参数（AUC、Cmax）的几何均值比，区间假设；不是「两组均值有没有差异」的点假设。
3. **终点与边界**：主要终点是 AUC 与 Cmax 的几何均值比；边界通常是 80%–125% 的等效限（具体取决于监管路径与产品）。30 人是否够，取决于批内变异、预期的比值与目标效能。
4. **数据缺陷**：PK 研究失访少，但采样时间、依从性、抗药抗体可能影响暴露；这些要在分析计划中预先说明。
5. **可接受性**：如果 PK 相似性成立，能否外推到全部适应症？还要看暴露–效应关系、免疫原性与临床安全性数据是否支持。

**这个案例的要点**：五问不是五个独立步骤。第 3 问的边界会反过来决定第 4 问的样本量与缺失处理；第 5 问的可接受性会决定第 1 问的证据范围。任何一章只回答其中一问，都要把它放回整条链。

## 练习

<div class="exercise">
<div class="ex-num">练习 0.1</div>
<p>用一句话定义「监管科学中的统计学」，并说明它与「临床统计方法学」的差别。不要照抄前言。</p>
<details><summary>展开答案</summary>
<div><p>要点：监管统计是**在监管提交的审评与批准过程中使用的、有效的统计学**，还包括监管政策、指南与关键临床倡议的制定。它不只研究「怎样估计与检验」，还要回答「什么样的证据能被接受」；临床统计方法学可以只关心方法性质，监管统计必须同时关心法规语境、证据链与决策后果。差别不在数学难度，而在**评价标准**：方法的无偏性、数据的完整性与结论的可重复性都要同时成立。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 0.2</div>
<p>前言的三条原则分别对应审评中的哪类问题？各举一个本书后面会处理的例子。</p>
<details><summary>展开答案</summary>
<div><p>① 无偏且可靠：估计量是否公平——混杂与交互（第 1 章）、终点选择（第 4 章）；② 质量、有效性与完整性：数据是否完整——缺失数据（第 6 章）、多重性（第 7 章）；③ 非偶然且可重复：结论能否重复——可重复性（第 9 章）、一致性（第 11 章）、外推（第 10 章）。只要例子能对应到原则，且说明「审评问题」即可。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 0.3</div>
<p>substantial evidence 与 totality-of-the-evidence 的区别是什么？为什么生物类似药特别强调后者？</p>
<details><summary>展开答案</summary>
<div><p>substantial evidence 是新药批准的语言：来自充分且良好对照的研究，证明有效性；totality-of-the-evidence 是生物类似药的语言：把分析相似性、PK/PD 相似性、临床相似性等**整条证据链**合起来判断「高度相似、无临床显著差异」。后者的难点是证据链的每一环都要成立（分析相似性能预测 PK/PD、PK/PD 能预测临床），而这些假设在实践中很难验证；因此它不是一个单一的 p 值，而是多维证据的总体判断。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 0.4</div>
<p>为什么第 1 章有 46 页，而第 7 章只有 16 页？页数能说明难度吗？请举两个反例。</p>
<details><summary>展开答案</summary>
<div><p>页数主要反映内容范围与写作密度，不直接表示难度。第 1 章要铺开全部概念与十二个争议问题，所以长；第 7 章只讲多重性，所以短。反例：第 7 章 16 页，但 Bonferroni、Holm、固定序列与监管争议都容易追问；第 12 章 48 页，结构是「差异—考量—开发路径—挑战」的综述，分单元后不一定比第 5 章难。再如第 11 章 30 页、18 张表，信息密度高。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 0.5</div>
<p>把「多区域试验在某区域结果相反」这个监管问题拆成五问。哪一问最难回答？为什么？</p>
<details><summary>展开答案</summary>
<div><p>① 监管问题：整体疗效能否支持本区域注册？② 目标：整体效应与区域效应，可能还要区域间交互；③ 终点与边界：主要终点、区域一致性判定标准；④ 数据缺陷：区域样本量小、区域间基线风险与医疗实践不同、可能的交互；⑤ 可接受性：本区域能否用整体证据。最难通常是第 5 问，因为整体显著与区域一致不是同一件事，区域样本又往往不足以单独检验；第 11 章会给出若干一致性准则与局限。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 0.6</div>
<p>为什么本书第 3 章要同时讲假设检验与置信区间？如果只讲 p 值会漏掉什么？</p>
<details><summary>展开答案</summary>
<div><p>因为监管结论常用区间表达（非劣效、等效、相似性、生物等效），而 p 值只回答「H0 下观察到极端结果的概率」，不直接给出效应大小与方向。只讲 p 值会漏掉：① 区间的尾面积与单/双侧设定是否对齐；② 点假设与区间假设的区别（TST vs TOST）；③ 效应估计与临床重要性；④ 90% 与 95% 区间的监管含义。第 3 章的「A Comparison」就是把这笔账算清。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 0.7</div>
<p>印刷页 200 对应 PDF 哪一页？它在第几章？该页是正文、空白页还是 Appendix？如果译本标「p.223」，印刷页是多少？</p>
<details><summary>展开答案</summary>
<div><p>200 + 23 = PDF 223。第 8 章（样本量，印刷 195–218）第 6 页。该页是正文（不是空白页；第 8 章没有章末空白页）。译本标 p.223 是 PDF 页，印刷页 = 223 − 23 = 200。方向不能反。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 0.8</div>
<p>有人说「译本有 27 个 chapter HTML，所以原书有 27 章」。错在哪里？请给出正确的对应关系（至少说出前置、正文、后置各几个文件）。</p>
<details><summary>展开答案</summary>
<div><p>错在把文件编号当章号。27 个文件中，`chapter01`–`chapter07` 是前置（封面、半扉页、扉页、版权页、目录、前言、作者），`chapter08`–`chapter25` 才是第 1–18 章（18 个文件），`chapter26` 是参考文献，`chapter27` 是索引。正文只有 18 章。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 0.9</div>
<p>为什么本书不能写「运行了原书 SAS 程序」？如果要用 SAS 说明书中的模拟，正确做法是什么？</p>
<details><summary>展开答案</summary>
<div><p>原书不附 SAS 程序，只在第 17 章说明模拟用 SAS 9.4 完成；没有程序就没有可运行的原书代码。正确做法：① 用 base R 手写公式或固定种子的教学模拟；② 在讲义中标注「教学实现，不是原书代码/SAS 输出」；③ 不伪造 SAS 输出，不复述未核实的数值；④ 需要 SAS 时说明「原书只说明使用 SAS 9.4，未附程序」。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 0.10</div>
<p>「162 个图/图片元素」等于「162 张不同的图」吗？为什么？教程每讲只重画 2–3 张图的理由是什么？</p>
<details><summary>展开答案</summary>
<div><p>不等于。162 是 `<figure>` 与 `<img>` 的元素计数（含公式截图与示意图，甚至封面/封底元素），每张 `<figure>` 常含 1 个 `<img>`，所以元素数会把图数翻倍；正文实际图数更少。每讲只重画 2–3 张的理由：① 不拷贝原书图片（版权与准确性）；② 图表密集，全搬会淹没讲解；③ 交互图应服务于一个明确的教学问题，而不是装饰；④ 其余图用表或文字概括并给原书页码，便于回查。</p></div>
</details>
</div>

## 英汉术语

| English | 中文 | 一句话解释 |
|---|---|---|
| statistics in regulatory science | 监管科学中的统计学 / 监管统计 | 审评与批准过程中使用的、有效的统计学，含政策与指南制定 |
| substantial evidence | 实质性证据 | 新药批准的法定证据标准；通常来自两项充分且良好对照的研究 |
| totality-of-the-evidence | 证据总体 | 生物类似药的多维证据链总体判断 |
| adequate and well-controlled study | 充分且良好对照的研究 | 监管对 pivotal 研究的基本要求 |
| Good Statistics Practice (GSP) | 良好统计实践 | 作者对 ICH E9 统计原则的概括 |
| ICH E9 | 人用药品注册技术国际协调会 E9 指南 | 统计原则与 GSP 的国际指南 |
| 21 CFR | 美国联邦法规第 21 篇 | 药品与生物制品监管法规 |
| confounding | 混杂 | 其他因素与处理效应混在一起，无法分离 |
| interaction | 交互作用 | 两个因素的联合贡献不等于各自贡献之和 |
| main effect | 主效应 | 一个因素在另一因素各水平上的平均效应 |
| type I error | I 类错误 | H0 为真却拒绝 |
| type II error | II 类错误 | H1 为真却不拒绝 |
| power | 效能 | H1 为真时正确拒绝的概率；FDA 常要求至少 80% |
| two-sided test (TST) | 双侧检验 | 对立假设为「有差异」，不指定方向 |
| one-sided test | 单侧检验 | 对立假设指定方向（如优效） |
| confidence interval (CI) | 置信区间 | 效应估计的区间表达；尾面积与检验设定必须对齐 |
| clinical significance | 临床重要性 | 差异在临床上值得关注，不等于统计显著 |
| clinical equivalence | 临床等效 | 差异在预设的临床等效限内 |
| reproducibility | 可重复性 | 相同方案与总体下，结果在别处/别次可再现 |
| generalizability | 可推广性 | 结果可外推到相似但不同的患者总体或区域 |
| reproducibility probability | 再现概率 | 已观察到显著结果后，未来同方案试验再次显著的概率 |
| adaptive design | 自适应设计 | 按期中数据预先设定地修改设计要素 |
| prospective adaptation | 预先设定的适应性调整 | 方案内预先规定，如期中停止、样本量重估 |
| concurrent adaptation | 同期适应性调整 | 试验进行中的临时修改，通常经方案修正 |
| retrospective adaptation | 回顾性适应性调整 | 锁库前对分析计划的修改 |
| n-of-1 trial | 单例试验 | 对同一个体多周期交叉给药，比较处理 |
| master protocol | 主方案 | umbrella、basket、platform 等可回答多个问题的统一方案 |
| umbrella trial | 伞式试验 | 同一疾病下研究多种靶向治疗 |
| basket trial | 篮式试验 | 一种治疗用于多种疾病/亚型 |
| platform trial | 平台试验 | 同一疾病下持续加入/移除治疗 |
| Bayesian approach | 贝叶斯方法 | 用先验与历史数据借用信息，需敏感性分析 |
| non-inferiority margin | 非劣效界值 | 可接受的最大劣效程度 |
| equivalence limit | 等效限 | 等效可接受的最大偏离 |
| bioequivalence (BE) | 生物等效 | 仿制药 PK 参数在等效限内 |
| biosimilarity | 生物类似性 | 生物类似药与参照品的整体相似性 |
| totality-of-the-evidence approach | 证据总体路径 | 分析—PK/PD—临床的分步相似性评估 |
| critical quality attribute (CQA) | 关键质量属性 | 影响临床结局的产品质量属性 |
| real-world data / evidence | 真实世界数据/证据 | 常规医疗中产生的数据及其证据 |
| extrapolation | 外推 | 把原总体/区域的结论推广到新总体/区域 |
| sensitivity index | 敏感度指数 | 衡量外推时效应在新总体中保留程度的指标 |
| consistency evaluation | 一致性评价 | 多区域试验中区域结果与整体结果的一致程度 |
| precision medicine | 精准医学 | 按生物标志物等特征界定获益人群 |
| personalized medicine | 个体化医学 | 按个体特征调整治疗，范围更宽 |
| enrichment design | 富集设计 | 用生物标志物筛出更可能获益的人群 |
| big data analytics | 大数据分析 | 对大规模、多源数据的分析，需控制偏倚 |
| rare disease | 罕见病 | 美国 Orphan Drug Act 1983 定义的少见疾病 |
| orphan drug | 孤儿药 | 用于罕见病的药物，有专门监管路径 |
| model-informed drug development (MIDD) | 模型引导的药物开发 | 用模型整合剂量、暴露与结局信息 |
| advisory committee | 顾问委员会 | FDA 的外部专家审评咨询机制 |

## 易错点

1. **拿 HTML 文件编号当章号。** 27 个文件 = 7 个前置 + 18 章 + 参考文献 + 索引；`chapter08.html` 才是第 1 章。
2. **把译本标的 `p.N` 当印刷页。** 它是 PDF 物理页；印刷页 = PDF 页 − 23。方向写反会差 46 页。
3. **以为「已译 n/n」等于整章完整。** 它只是块计数；公式、表格、图注必须回 PDF 核对。
4. **把「162 个图/图片元素」当成 162 张不同的图。** 其中含公式截图、示意图与封面元素，正文图数更少。
5. **以为索引可以当附录单独成讲。** 原书有索引（印刷 517–530），但只是查术语的工具，不单独设讲。
6. **把 8 张章末空白页当缺页。** 印刷 46、64、178、194、292、366、410、432 是空白页；参考文献末页 516 也是空白。
7. **以为第 3、10 章的 Appendix 是独立章节。** 它们是随章附录，包含在该讲内。
8. **把「substantial evidence」与「totality-of-the-evidence」当成同义词。** 前者是新药批准的法定标准，后者是生物类似药的多维证据链；两者的法定语言与假设不同。
9. **把「95% CI vs 90% CI」理解成「对仿制药放松」。** 新药的双侧 95% 与仿制药的双侧 90% 对应不同的假设结构（点假设 vs 区间假设）；要连同检验一起看。
10. **把统计显著当成临床重要，或反过来。** 样本量大时微小差异也显著；样本量小时重大差异也可能不显著。监管要两者都成立。
11. **把自适应设计的「灵活」当成「可以随时改」。** FDA 定义强调预先设定的修改机会；方案修正不算「自适应设计」。
12. **把教学模拟当成原书 SAS 输出或监管结论。** 原书无随书程序、无受试者级数据；所有自写实现与模拟都要标注。

## 原书问题记录

本讲核对的是元信息、页码与图表计数，尚未逐章核对正文数值。已记录：

1. **正文说「本书有 20 章」，但实际只有 18 章。** 印刷 44（PDF 67）的 1.5 节原文为 “This book consists of 20 chapters…”；目录、页码与正文都止于第 18 章（印刷 457–482）。这可能是作者把早期计划或后续版本计入，属于原书计数错误。教程按 **18 章** 编排。
2. **1.5 节的章号引用错位**：同一段写 “Chapter 19 provides an overview of drug products with multiple components…”，但多组分药物/TCM 是**第 12 章**（印刷 293–340）；前言（印刷 xviii）也写的是 Chapter 12。这是 1.5 节的章号笔误，不是章节结构问题。
3. **译本页码元信息**：文件头与标题后缀的「原书第 A–B 页」是 PDF 物理页，不是印刷页（`chapter01`–`chapter27` 全部）。
4. **27 个 HTML ≠ 27 章**：`chapter01` 封面、`chapter02` 半扉页、`chapter03` 扉页、`chapter04` 版权页、`chapter05` 目录、`chapter06` 前言、`chapter07` 作者、`chapter08`–`chapter25` 第 1–18 章、`chapter26` 参考文献、`chapter27` 索引。
5. **空白页**：正文 8 张章末空白页（印刷 46/64/178/194/292/366/410/432）；参考文献末页印刷 516 也空白；前置 PDF 17、21、23 是空白页。
6. **「已译 n/n」只是块计数**：不等于整章覆盖；公式、表格、图题仍需回 PDF 核对。
7. **「162 个图/图片元素」不是 162 张不同图**：含 `<figure>` 与 `<img>`、公式截图与封面元素。
8. **本书无随书 R 代码**：SAS 只在第 17 章（印刷 450 / PDF 473）说明模拟用 SAS 9.4；其余 SAS 提及均在参考文献；不附 SAS 程序。
9. **第 3、10 章有随章 Appendix**（印刷 91–92、260–262），不是独立附录章；不单独设讲。

正文中的印刷错误、表格不一致、公式编号问题从第 01 讲开始逐条积累，按编号追加到 `README.md` 与 `progress.json`。

## 复习清单

- [ ] 能用一句话说出这本书的主题（监管审评与批准中的统计方法、证据标准与政策）
- [ ] 能说出监管统计的定义与三条原则
- [ ] 能区分 substantial evidence 与 totality-of-the-evidence
- [ ] 能说出三条原则各自对应的审评问题
- [ ] 能列出 18 章的标题与印刷页范围
- [ ] 能说出最长与最短的章，以及 8 张章末空白页
- [ ] 能说出四条线索及每段的核心问题与代价
- [ ] 能复述监管统计的五问主线
- [ ] 能说出每讲的固定骨架
- [ ] 能写出 `PDF = 印刷 + 23`，并做三个换算
- [ ] 能说出 27 个译本 HTML 与 18 章正文的对应关系
- [ ] 能说出「已译 n/n」的含义与局限
- [ ] 能说出第 3、10 章 Appendix 的位置与处理方式
- [ ] 能说出索引的范围与用途
- [ ] 能说出 162 个图/图片元素与正文图数的区别
- [ ] 能说出本书没有随书 R 代码、SAS 只出现在哪里
- [ ] 能说出教学实现的标注规则
- [ ] 能在完整路径、实务路径、方法路径之间选择
- [ ] 能按工作场景查表定位章节
- [ ] 能说出三类数字与标注规则
- [ ] 能说出五档进度的含义
- [ ] 能用 19 讲、每讲 3–6 小时估算学习时间
- [ ] 能说出第 12 章为什么不能因页数最长而畏难
- [ ] 能说出第 7 章为什么不能因页数最短而轻视
- [ ] 能说出下一讲的主题与位置

## 开工前自检

<div class="check">
<div class="check-q"><span class="label">自检 1</span>为什么第 1 章 46 页可以让读者先粗读，而第 3 章的 28 页反而要慢读？</div>
<div class="check-a"><details><summary>展开答案</summary>
<div><p>第 1 章是全景与问题清单：概念多、公式少，读第一遍只要抓住「监管统计在问什么」和十二个争议问题，细节可以在后续章节回头查。第 3 章则把假设检验与置信区间逐项对应：尾面积、单/双侧、点假设 vs 区间假设、TOST、样本量都集中在 28 页里，任何一处理解错，后面的非劣效、等效、生物等效都会跟着错。页数少不代表可以快读，信息密度才是阅读速度的依据。</p></div>
</details></div>
</div>

<div class="check">
<div class="check-q"><span class="label">自检 2</span>为什么「监管统计」不能只按数学方法的正确性评价？请用三条原则中的一条说明。</div>
<div class="check-a"><details><summary>展开答案</summary>
<div><p>以第三条原则为例：观察到的实质性证据不能仅由偶然产生，并且在相同实验条件下应可重复。一个检验在数学上可以完全正确，却仍可能因为多次比较、事后选择终点或数据不完整而不可重复；这不是公式错，而是证据链不合格。监管统计的评价标准因此包含数据的质量与完整性、分析的预先设定、结论的可重复性，以及能否支撑获益–风险判断；这些都不是单纯的数学性质。</p></div>
</details></div>
</div>

<div class="check">
<div class="check-q"><span class="label">自检 3</span>如果一本参考书说「本书共 20 章」，但目录只有 18 章，你该信哪个？为什么这类错误值得记录？</div>
<div class="check-a"><details><summary>展开答案</summary>
<div><p>信目录与页码：目录 18 章、正文从印刷 1 到 482、参考文献从 483 开始，三者互相吻合；「20 章」只出现在 1.5 节的一句话里，没有对应的章首、页码或索引。这类错误值得记录，因为：① 它说明原书的元信息不能无条件引用；② 它会影响讲次编排（若按 20 章建 20 讲，后两讲无内容）；③ 它提醒我们，教程中的每个数字都要有可核对的锚点，而不是照抄一句话。</p></div>
</details></div>
</div>

## 开始学习

准备好了就从第 01 讲：导论开始（该讲生成后，页底的「下一讲」会直接连过去）。

如果你只想先判断这本书合不合胃口，可以读第 1 章的前五节（关键统计概念与复杂创新设计），再跳到第 5 章的非劣效界值——那是全书最能把「监管问题 → 边界 → 可接受性」连起来的一章。

> **下一讲**：第 1 章　导论（待生成）—— 监管统计的定义与三条原则；混杂与交互、假设检验与 p 值、单侧/双侧、临床重要性与临床等效、再现性与可推广性；自适应、n-of-1、主方案与贝叶斯；十二个实际争议问题与全书目标。