# 学习规划与工作流

> 这一讲不讲某一种填补模型，也不推导鲁宾规则。它回答四个问题：这本书在讲什么、15 讲怎么排、每一讲怎么用、以及教程里的页码、公式、代码与图表是怎样核对的。**先读这一页，再决定从哪一章开始。**
>
> 本书是 James R. Carpenter、Jonathan W. Bartlett、Tim P. Morris、Angela M. Wood、Matteo Quartagno 与 Michael G. Kenward 六位作者合著的**方法专著**，Wiley 2023 年第 2 版（第 1 版 2013 年，作者为 Carpenter 与 Kenward）。它的主张可以压成一句话：**缺失数据没有简单普适的解法；分析者必须把缺失机制的假定说清楚，在这个假定下做推断上有效的分析，并用敏感性分析考察结论对假定的稳健性。** 多重填补（multiple imputation, MI）是这本书选来承载这条主张的主力方法。
>
> **页码说明**：本书有 PDF 与中文译本。教程写**印刷页**；换算关系是 **印刷页 = PDF 物理页 − 22**，已用 PDF 逐点复核（第 1 章印刷 3 = PDF 25；第 14 章 355 = PDF 377；附录 A 384 = PDF 406；References 398 = PDF 420）。译本的 `p.N` 锚点是 **PDF 物理页**，不是印刷页。

## 学习目标

学完这一讲，你应该能：

1. 说出本书的六位作者、版次、出版社、丛书与三个 ISBN，并说明它是一本方法专著而不是软件手册或数据档案；
2. 用一句话说出全书主张：缺失机制假定不可检验，因此要显式建模、做推断上有效的分析，并做敏感性分析；
3. 说出 MI 的五步流程：定填补模型 → 抽 $M$ 组缺失值 → 得到 $M$ 个完整数据集 → 分别分析 → 用鲁宾规则合并；
4. 说出三部分的章数与主题，以及 14 章各自的章起点、章末页与对应讲次；
5. 区分 MCAR、MAR、MNAR 三个机制，并说明为什么 MAR 叫「可忽略」、它需要哪两个条件；
6. 复述教程的「六问主线」：缺什么/为什么缺、要估计什么、填补模型是什么、抽多少个、怎样合并、假定错了怎么办；
7. 说出 15 讲（00 + 14 章）的编排，以及附录 A/B 为什么并入第 02 讲、附录 C 为什么并入第 14 讲；
8. 说出每讲的固定骨架，以及练习、术语、易错点、复习清单各自的作用；
9. 正确写出「译本 p.267 = 印刷页 245 = 第 10 章」，并说明为什么不能直接引用译本页码；
10. 说出 33 个译本 HTML 的实际构成，不把文件编号当章号：`chapter10.html` 是第 1 章，`chapter25.html` 是第 14 章；
11. 说出「已译 n/n」只统计已有块，不等于整章覆盖；块总数与需译数不相等时，差额多为公式、代码或表块；
12. 说出原书数据的来源与许可，并知道原书不附公开的受试者级数据；
13. 说出本书主页的角色：练习提示与完整解答在 `https://missingdata.lshtm.ac.uk`，教程没有把它当作离线内容，也没有复制其解答；
14. 说出 R 与 Stata 的取材规则：本机没有 Stata；R 以 `mice` 为主，必要时用 base R 写教学实现；
15. 区分 `not_started`、`material_ready`、`in_progress`、`review_needed`、`mastered` 五档进度，不把「资料已生成」当成「已掌握」。

## 先修检查

这一讲是规划，不需要先修。但后面 14 章会反复用到下面这些概念；哪一项不熟，先补哪一项，不要硬读第 2 章。

| 概念 | 在哪讲过 | 一句话回顾 |
|---|---|---|
| 线性回归、logistic 回归与模型矩阵 | 任意回归教材；《Clinical Trials: A Methodologic Perspective》 | 回归系数、残差、设计矩阵、交互项与哑变量；MI 的填补模型与实质模型都写成回归形式 |
| 概率分布、条件分布与贝叶斯公式 | 任意概率论教材；《Statistical Issues in Drug Development》 | 条件分布 $f(Y\mid X)$、后验 $f(\theta\mid Y)\propto f(Y\mid\theta)f(\theta)$；读懂后验预测分布是理解 MI 的前提 |
| 极大似然、抽样分布与置信区间 | 同上 | 估计量的偏倚、方差、覆盖率；MI 的合并规则是在这些概念上再加一层填补不确定性 |
| 缺失数据的基本事实 | 《Clinical Trials with Missing Data》；《Statistical Issues in Drug Development》第 11 章 | 缺失机制、完整记录分析、单一填补、敏感性分析；本书把这些从「议题」推进到「可执行的方法」 |
| 生存分析 | 《Modelling Survival Data in Medical Research》 | 风险函数、删失、部分似然；第 7 章把 MI 用在缺失协变量与删失事件时间上 |
| 多水平/纵向数据 | 《Applied Longitudinal Analysis》 | 随机效应、组内相关、层次结构；第 9 章的多水平填补模型直接建立在这些概念上 |
| 因果推断基础 | 《Estimands in Clinical Trials》；《Clinical Trials: A Methodologic Perspective》 | 潜在结局、估计目标、混杂；第 13 章把缺失数据与因果推断接起来 |
| 测量误差与误分类 | 任意测量误差教材；本书第 11 章 | 经典测量误差、非差异误差、验证数据；MI 可以把测量误差当作「缺失的真值」来处理 |
| 抽样权重 | 调查抽样教材；本书第 12 章 | 设计权重、分层、整群；加权与填补同时出现时，方差的合并会出问题 |
| R 基础 | 任意 R 入门 | 会写脚本、用 `lm`/`glm`、装包与读数据；本书的软件主线是 R（`mice`）与 Stata |

**建议**：如果只熟悉「缺失就删掉」或「用均值补上」，先读第 1 章的 1.3–1.4 节，再进入第 2 章。第 1 章会说明为什么这两种做法在 MAR 下会出问题；第 2 章才给出 MI 的正式理据。

## 这本书是什么

《Multiple Imputation and its Application》（多重填补及其应用）由 James R. Carpenter（London School of Hygiene & Tropical Medicine；MRC Clinical Trials Unit, University College London）、Jonathan W. Bartlett（LSHTM）、Tim P. Morris（MRC Clinical Trials Unit at UCL）、Angela M. Wood（University of Cambridge）、Matteo Quartagno（MRC Clinical Trials Unit at UCL）与 Michael G. Kenward（Ashkirk, UK）合著。Wiley 2023 年第 2 版，Statistics in Practice 丛书。ISBN：978-1-119-75608-8（Hardback）、978-1-119-75609-5（Adobe PDF）、978-1-119-75610-1（ePub）。版权页记第 1 版为 2013 年。

### 一句话主张

作者在第二版前言里把立场说得很直接：

> 任何稍有复杂性的研究，都无法收集到全部预期数据。……分析者必须对导致数据缺失的原因或机制做出一组假定，并在这些假定之下开展一项在推断上有效的分析。……当数据缺失时，我们却无法像在回归分析中那样去检验这些假定的合理性。因此，敏感性分析——考察推断相对于不同缺失原因假定的稳健性——就尤为重要。

这段话决定了全书的结构：**先讲缺失机制与后果（第 1 章），再讲 MI 为什么在给定假定下有效（第 2 章），然后讲不同数据结构的填补模型（第 3–9 章），最后讲假定可能错时怎么办（第 10 章）与各类应用（第 11–14 章）。**

### MI 的五步流程

多重填补不是「把缺失值补成一个数」，而是：

1. **定填补模型**：用一个概率模型描述缺失变量与观测变量、其他缺失变量的关系；模型要与后面的实质分析相容（congenial）。
2. **抽缺失值**：从给定观测数据的后验预测分布中抽 $M$ 组缺失值，得到 $M$ 个完整数据集。抽签要同时反映参数不确定性与缺失值本身的随机性（proper imputation）。
3. **分别分析**：对每个完整数据集做同一个实质分析，得到 $M$ 组点估计与标准误。
4. **合并**：用鲁宾规则（Rubin's rules）把 $M$ 组结果合成一个点估计、一个总方差与一个区间。
5. **诊断与敏感性**：检查填补模型、收敛与蒙特卡洛误差；在 MNAR 假定下重复分析，看结论是否稳健。

第 2 章会把第 2–4 步的贝叶斯理据与频率学性质讲清楚；第 3 章起把第 1 步落到具体数据结构上。

### 全书的三部分

| 部分 | 章 | 印刷页 | 回答的问题 | 主要工具 |
|---|---|---|---|---|
| 第一部分 基础（Part I: Foundations） | 1–2 | 1–78 | 缺失数据为什么是方法问题？MI 为什么在给定假定下有效？ | 缺失机制、可忽略性、贝叶斯后验、鲁宾规则、congeniality |
| 第二部分 面向简单数据结构的多重填补（Part II） | 3–5 | 79–132 | 连续、二元、有序、无序分类数据的填补模型怎样构造？ | 多元正态联合模型、潜正态、一般位置模型、FCS |
| 第三部分 多重填补的实践（Part III） | 6–14 | 133–383 | 非线性、生存、预后、多水平、敏感性、测量误差、权重、因果推断与实际操作怎样做？ | SMC 填补、模式混合、参照臂填补、多水平 MCMC、重要性加权 |

**注意章数分布**：第一部分 2 章、第二部分 3 章、第三部分 9 章。第三部分不是「杂项附录」，而是全书分量最大的一部分；第 2 版把大量应用与扩展放在这里。

### 这本书不是什么

- **不是软件手册。** 附录 C 给出 R（`mice`）与 Stata 的基本命令，但它是印刷文本，不是可执行脚本；全书的方法推导不依赖某个包的函数名。
- **不是缺失数据的百科全书。** 作者自己说，MI 的新应用不断涌现，他们必须在覆盖上有所取舍；Little & Rubin、Molenberghs & Kenward、van Buuren 等著作覆盖更广。
- **不是因果推断专著。** 第 13 章讲 MI 在因果推断中的用法，但前提是读者已经懂潜在结局、倾向评分与工具变量的基本逻辑。
- **不是数据档案。** 原书使用了多个真实研究的数据，但都注明来源与许可；没有随书公开的受试者级数据文件。

### 原书用到的数据

据“数据致谢”，原书在示例中使用了：

- AstraZeneca 的五臂哮喘研究（第 1、3、6、10 章）；
- GlaxoSmithKline 的牙科疼痛研究（第 4 章）；
- 肯尼亚地区医院儿科护理的多层面干预研究（第 9 章）；
- Class Size Study（第 9 章）；
- 改进同行评审质量的研究（第 10 章）；
- Millennium Cohort Study（第 12 章，UK Data Service，研究编号 2000031）；
- Youth Cohort Time Series for England, Wales, and Scotland, 1984–2002（第 1、5、9、10 章，UK Data Archive，SN 5765）；
- Alzheimer's Disease Neuro-imaging Initiative（ADNI）数据库（第 6 章）。

这些数据**不在书内公开**；教程不能复制原书的受试者级数据，也不会假装复现了它们的分析。凡自制数据一律标「**教学构造，非原书数据**」。

### 本书主页

第二版前言给出本书主页：`https://missingdata.lshtm.ac.uk`。主页载有练习提示（包括 R 与 Stata 代码建议）与完整解答。教程把它当作**外部参考**，不当作离线内容；本讲没有联网核对主页当前内容，也没有复制其解答。若后续需要引用主页的某条提示，会另行注明访问日期与链接。

## 三部分与六问主线

### 六问主线

教程每讲固定回答六个问题。它们不是六段摘要，而是读缺失数据分析的固定检查表：

1. **缺了什么、为什么缺？** 缺失发生在哪些变量、什么模式（单调/任意）；机制是 MCAR、MAR 还是 MNAR；缺失比例与后果。这决定后面的分析是否可能有效。
2. **要估计什么？** 实质模型与估计目标是什么：均值、回归系数、风险比、因果效应？分析模型里有哪些变量、交互与非线性项？这决定填补模型必须包含什么。
3. **填补模型是什么？** 联合建模还是 FCS；连续、二元、有序、无序分类、生存、多水平各自用什么模型；填补模型与实质模型是否 congenial / compatible。
4. **抽多少个填补？** $M$ 取多少；信息缺失比例（FMI）多大；蒙特卡洛误差是否可接受；计算成本与收益怎样权衡。
5. **怎样合并与推断？** 鲁宾规则的组内、组间与总方差；自由度；是否合并检验统计量/似然比；怎样做诊断与报告。
6. **假定错了怎么办、怎样报告？** MAR 是否可信；换一个 MNAR 假定（delta 调整、模式混合、参照臂、NAR FCS、重要性加权）结论是否改变；报告哪些敏感性分析。

> **一句话**：多重填补不是「把缺失值补得像真的」，而是**把缺失数据的假定写成一个模型，从模型里抽签，把抽签的不确定性带进最终推断，再用敏感性分析检查假定本身**。

### 三个缺失机制（预告）

第 1 章会正式定义；这里先给出记号，方便后面各讲引用。令 $Y=(Y_{\mathrm{obs}},Y_{\mathrm{mis}})$ 为完整数据，$R$ 为缺失指示矩阵：

- **MCAR（完全随机缺失）**：$f(R\mid Y_{\mathrm{obs}},Y_{\mathrm{mis}})=f(R)$。缺失与任何数据（观测到的或未观测到的）都无关。
- **MAR（随机缺失）**：$f(R\mid Y_{\mathrm{obs}},Y_{\mathrm{mis}})=f(R\mid Y_{\mathrm{obs}})$。给定观测数据后，缺失不再依赖未观测值。
- **MNAR（非随机缺失）**：缺失概率依赖未观测值本身。

**可忽略性（ignorability）** 通常指两个条件同时成立：数据为 MAR，且缺失机制参数与数据参数「相异」（distinct）。在这两个条件下，似然推断可以只基于观测数据的似然，不必对缺失机制建模。MI 的贝叶斯理据正是建立在这个框架上；但「可忽略」不等于「不需要检查」——MAR 本身不可检验，所以第 10 章的敏感性分析是全书不可省略的一部分。

### 鲁宾规则（预告）

设第 $m$ 个完整数据集给出的点估计为 $Q_m$、方差估计为 $U_m$（$m=1,\dots,M$）。则

$$
\bar Q=\frac{1}{M}\sum_{m=1}^{M}Q_m,\qquad
\bar U=\frac{1}{M}\sum_{m=1}^{M}U_m,\qquad
B=\frac{1}{M-1}\sum_{m=1}^{M}(Q_m-\bar Q)^2,
$$

$$
T=\bar U+\left(1+\frac{1}{M}\right)B.
$$

$\bar Q$ 是合并点估计，$T$ 是总方差；$\bar U$ 叫组内方差，$B$ 叫组间方差。信息缺失比例（fraction of missing information, FMI）的常用估计是

$$
\widehat{\mathrm{FMI}}=\frac{(1+1/M)B}{T}.
$$

第 2 章会说明这些式子为什么长这样、在什么条件下有效、$M$ 很小或很大时分别怎样近似。本讲最后用一个教学模拟展示：在 MAR 且填补模型正确时，完整记录分析会有偏、覆盖率会崩，而 MI 能把偏倚拉回来、覆盖率拉回接近 95%。

## 全书地图

页码为**印刷页**，已用 PDF 复核。章末页由下一结构起点减 1 得到；译本对每一 PDF 物理页都有 `p.N` 锚点，逐章覆盖连续，所以这些范围不是推定。

| 部分 | 章 | 印刷页 | 一级小节 | 讲次 | 一句话 |
|---|---|---|---|---|---|
| I 基础 | 1 引言 | 3–38 | 7 | 01 | 缺失机制、模式与回归后果；完整记录何时有效 |
| I | 2 多重填补程序及其理据 | 39–78 | 10 | 02 | MI 流程、贝叶斯理据、鲁宾规则、congeniality |
| II 简单数据结构 | 3 定量数据的多重填补 | 81–95 | 6 | 03 | 回归填补、MVN 联合模型、FCS |
| II | 4 二元与有序数据的多重填补 | 96–118 | 9 | 04 | 潜正态、一般位置模型、FCS 与过拟合 |
| II | 5 无序分类数据的填补 | 119–132 | 8 | 05 | 最大指示模型、一般位置模型、完美预测 |
| III 实践 | 6 非线性关系、交互作用与其他派生变量 | 135–174 | 5 | 06 | 变换/派生变量、PMM、SMC 填补 |
| III | 7 生存数据 | 175–199 | 5 | 07 | 缺失协变量、删失时间、热 deck、病例–队列 |
| III | 8 预后模型、缺失数据与多重填补 | 200–212 | 8 | 08 | 模型构建、表现、验证、实施时缺失 |
| III | 9 多水平多重填补 | 213–244 | 7 | 09 | 多水平模型、MCMC、收敛、IPD 元分析 |
| III | 10 敏感性分析：解放 MI | 245–293 | 7 | 10 | MNAR、模式混合、参照臂、重要性加权 |
| III | 11 测量误差与误分类的多重填补 | 294–311 | 5 | 11 | 验证数据、重复测量、非差异误差 |
| III | 12 加权多重填补 | 312–332 | 6 | 12 | 抽样权重、方差偏倚、多水平方法 |
| III | 13 因果推断的多重填补 | 333–354 | 5 | 13 | 点暴露、倾向评分、主分层、工具变量 |
| III | 14 在实践中使用多重填补 | 355–383 | 12 | 14 | 工作流、报告、诊断、$M$ 的选择、模拟 |
| — | 附录 A Markov Chain Monte Carlo | 384–387 | — | 02 内 | Metropolis–Hastings、Gibbs、缺失数据 |
| — | 附录 B Probability distributions | 388–393 | — | 02 内 | 常用分布、多元正态后验 |
| — | 附录 C Overview of MI in R, Stata | 394–397 | — | 14 内 | `mice` 与 Stata `mi` 的基本命令 |
| — | References | 398–418 | — | — | 不单独成讲 |
| — | Author Index | 419–428 | — | — | 不单独成讲 |
| — | Index of Examples | 429–430 | — | — | 不单独成讲 |
| — | Subject Index | 431 起 | — | — | 不单独成讲；EULA 在 PDF 467，未编号 |

全书 **14 章、三部分、100 个一级小节**（$7+10+6+9+8+5+5+8+7+7+5+6+5+12=100$）。**篇幅不等于难度**：第 2 章只有 10 个一级小节，却把全书的理论底座讲完；第 10 章有 49 页、7 个一级小节，是第三部分最长的一章，因为它要把 MNAR、估计目标、模式混合、参照臂与重要性加权全部接起来；第 14 章 29 页、12 个一级小节，是操作清单，适合当手册反复查。

## 15 讲怎么排

| 讲 | 原书章 | 印刷页 | 部分 | 核心问题 |
|---|---|---|---|---|
| 00 | — | — | 开始 | 这本书讲什么、怎么读、页码与代码规则 |
| 01 | 1 | 3–38 | I | 缺失数据为什么会毁掉一个分析 |
| 02 | 2（+ 附录 A/B） | 39–78 | I | MI 为什么有效；鲁宾规则从哪来 |
| 03 | 3 | 81–95 | II | 连续变量怎样填补；联合模型与 FCS 怎样选 |
| 04 | 4 | 96–118 | II | 二元与有序变量怎样填补；潜正态是什么 |
| 05 | 5 | 119–132 | II | 无序分类变量怎样填补；完美预测怎么办 |
| 06 | 6 | 135–174 | III | 非线性、交互与派生变量怎样与填补相容 |
| 07 | 7 | 175–199 | III | 生存数据的缺失协变量与删失时间怎样处理 |
| 08 | 8 | 200–212 | III | 预后模型的构建、评价与验证怎样做 MI |
| 09 | 9 | 213–244 | III | 多水平/层次数据怎样填补 |
| 10 | 10 | 245–293 | III | MAR 可能错时，怎样做敏感性分析 |
| 11 | 11 | 294–311 | III | 测量误差与误分类怎样当作缺失来处理 |
| 12 | 12 | 312–332 | III | 抽样权重与 MI 怎样同时用 |
| 13 | 13 | 333–354 | III | 因果推断中的缺失数据怎样填补 |
| 14 | 14（+ 附录 C） | 355–383 | III | 一个完整的 MI 分析怎样规划、诊断与报告 |

**附录 A/B 并入第 02 讲**：附录 A 讲 Metropolis–Hastings、Gibbs 与缺失数据，附录 B 汇总常用分布与多元正态后验。它们是第 2 章贝叶斯理据与第 3 章 MVN 填补的数学工具。单独设讲会把「理据」与「工具」拆散；放在第 02 讲的“教学补充”里，读者可以在需要时回查，不打断主线。

**附录 C 并入第 14 讲**：附录 C 是 R（`mice`）与 Stata（`mi`）的软件概览，不是统计方法章。第 14 讲本来就是实践工作流，软件操作放在那里最自然；单独设讲会变成包函数手册，与全书“方法优先”的定位不符。

### 四条学习路径

| 路径 | 讲次 | 适合谁 | 取舍 |
|---|---|---|---|
| 完整路径 | 00 → 01 → … → 14 | 系统学习 | 15 讲全读；约 45–90 小时 |
| 基础与标准回归 | 00 → 01–05 → 14 | 只想把标准回归做对 | 不读复杂数据与专题；第 14 章仍要读 |
| 实践专题 | 00 → 01–03 → 06–10 → 14 | 做生存、预后、多水平与敏感性分析 | 略过二元/有序/无序分类的细节 |
| 进阶专题 | 00 → 02 → 03 → 06–14 | 已熟悉缺失机制与回归 | 从第 2 章理据直接进入复杂数据与专题 |

**不要跳第 1–2 章直接读第 3 章。** 第 3 章的联合模型与 FCS 都建立在「MAR + 可忽略性 + proper imputation + congeniality」上；跳过前两章，第 3 章会变成一串没有条件的算法步骤，遇到真实数据时不知道该检查什么。

## 每讲的固定骨架

```
# 第 N 章　标题
> 作者、印刷页、数据说明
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
> 下一讲
```

讲义不是原书的逐段翻译，也不是摘要。它按原书小节顺序展开，但每节都要回答：这一节解决哪个缺失数据分析问题？用了什么假定？公式在什么条件下失效？

## 页码系统：印刷页 = PDF 物理页 − 22

### 换算关系

本书 PDF 共 **467 页**；纸书正文从印刷页 1 开始，PDF 物理页 23 对应印刷页 1。因此：

$$
\text{印刷页}=\text{PDF 物理页}-22.
$$

已用 PDF 文本逐点复核：

| 结构 | 印刷页 | PDF 物理页 | 差 |
|---|---|---|---|
| 第 1 章 引言 | 3 | 25 | 22 |
| 第 2 章 MI 程序及其理据 | 39 | 61 | 22 |
| 第 3 章 定量数据 | 81 | 103 | 22 |
| 第 4 章 二元与有序 | 96 | 118 | 22 |
| 第 5 章 无序分类 | 119 | 141 | 22 |
| 第 6 章 非线性与派生 | 135 | 157 | 22 |
| 第 7 章 生存数据 | 175 | 197 | 22 |
| 第 8 章 预后模型 | 200 | 222 | 22 |
| 第 9 章 多水平 | 213 | 235 | 22 |
| 第 10 章 敏感性分析 | 245 | 267 | 22 |
| 第 11 章 测量误差 | 294 | 316 | 22 |
| 第 12 章 加权 MI | 312 | 334 | 22 |
| 第 13 章 因果推断 | 333 | 355 | 22 |
| 第 14 章 实践 | 355 | 377 | 22 |
| 附录 A MCMC | 384 | 406 | 22 |
| 附录 B 概率分布 | 388 | 410 | 22 |
| 附录 C R/Stata | 394 | 416 | 22 |
| References | 398 | 420 | 22 |
| Author Index | 419 | 441 | 22 |
| Index of Examples | 429 | 451 | 22 |
| Subject Index | 431 | 453 | 22 |

**21 个锚点的差全部等于 22**（见本讲 R 输出第 2 节）。这不是「大致偏移」，而是可用于逐页引用的固定换算。

### 译本页码是 PDF 物理页

译本每个内容块带一个 `p.N` 锚点，例如 `p.267`。这个 `N` 是 **PDF 物理页**，不是印刷页。译本的章元信息也这样写：「原书第 267–315 页」——指的是 PDF 物理页 267–315，对应印刷页 245–293。**引用时必须减 22**，否则会查到错误的页。

一个例子：

- 译本 `chapter21.html`（第 10 章）的元信息：「原书第 267–315 页」；
- 换算：印刷页 $267-22=245$ 到 $315-22=293$；
- 所以第 10 章在纸书上是 **245–293 页**，不是 267–315 页。

### 章末页是怎样确定的

本书的章末页不是猜的：译本对每一 PDF 物理页都有锚点，且相邻结构（章、Part 分隔页、附录）的起点是连续的。例如第 1 章覆盖 PDF 25–60，第 2 章从 PDF 61 开始；第 2 章覆盖 PDF 61–100，Part II 分隔页在 PDF 101，第 3 章从 PDF 103 开始。译本逐章锚点列表见本讲 R 输出第 4 节：每章「PDF 页数 = 印刷页数」，且首末页与章边界一致。

**前置材料的罗马页码**（Preface xiii、Data acknowledgements xv、Acknowledgements xvii、Glossary xix）是另一套编号，不符合正文的 −22 偏移。教程只在目录表里保留罗马页码，不把它们换算成阿拉伯印刷页。**EULA** 在 PDF 467，纸书未编号，教程不引用它的印刷页。

## 33 个译本 HTML ≠ 14 章

| 译本文件 | 实际内容 | 印刷页 | 处理 |
|---|---|---|---|
| `chapter01.html` | 封面 | 未编号 | 前置，不单独成讲 |
| `chapter02.html` | 扉页 | 未编号 | 前置，不单独成讲 |
| `chapter03.html` | Copyright | 未编号 | 前置，不单独成讲 |
| `chapter04.html` | 目录（Contents） | 未编号 | 前置，不单独成讲 |
| `chapter05.html` | 第二版前言 | xiii | 前置，不单独成讲 |
| `chapter06.html` | 数据致谢 | xv | 前置，不单独成讲 |
| `chapter07.html` | 致谢 | xvii | 前置，不单独成讲 |
| `chapter08.html` | Glossary | xix | 前置，不单独成讲 |
| `chapter09.html` | 第一部分 分隔页 | 1 | 分隔页，不单独成讲 |
| `chapter10.html` | **第 1 章 引言** | 3–38 | 第 01 讲 |
| `chapter11.html` | **第 2 章 MI 程序及其理据** | 39–78 | 第 02 讲 |
| `chapter12.html` | 第二部分 分隔页 | 79 | 分隔页，不单独成讲 |
| `chapter13.html` | **第 3 章 定量数据** | 81–95 | 第 03 讲 |
| `chapter14.html` | **第 4 章 二元与有序** | 96–118 | 第 04 讲 |
| `chapter15.html` | **第 5 章 无序分类** | 119–132 | 第 05 讲 |
| `chapter16.html` | 第三部分 分隔页 | 133 | 分隔页，不单独成讲 |
| `chapter17.html` | **第 6 章 非线性与派生** | 135–174 | 第 06 讲 |
| `chapter18.html` | **第 7 章 生存数据** | 175–199 | 第 07 讲 |
| `chapter19.html` | **第 8 章 预后模型** | 200–212 | 第 08 讲 |
| `chapter20.html` | **第 9 章 多水平** | 213–244 | 第 09 讲 |
| `chapter21.html` | **第 10 章 敏感性分析** | 245–293 | 第 10 讲 |
| `chapter22.html` | **第 11 章 测量误差** | 294–311 | 第 11 讲 |
| `chapter23.html` | **第 12 章 加权 MI** | 312–332 | 第 12 讲 |
| `chapter24.html` | **第 13 章 因果推断** | 333–354 | 第 13 讲 |
| `chapter25.html` | **第 14 章 实践** | 355–383 | 第 14 讲 |
| `chapter26.html` | 附录 A MCMC | 384–387 | 第 02 讲内 |
| `chapter27.html` | 附录 B 概率分布 | 388–393 | 第 02 讲内 |
| `chapter28.html` | 附录 C R/Stata | 394–397 | 第 14 讲内 |
| `chapter29.html` | References | 398–418 | 不单独成讲 |
| `chapter30.html` | Author Index | 419–428 | 不单独成讲 |
| `chapter31.html` | Index of Examples | 429–430 | 不单独成讲 |
| `chapter32.html` | Subject Index | 431 起 | 不单独成讲 |
| `chapter33.html` | EULA | 未编号 | 不单独成讲 |

**记住一个等式**：

$$
33 = 8\ \text{前置} + 3\ \text{Part 分隔页} + 14\ \text{正文} + 3\ \text{附录} + 5\ \text{后置}.
$$

正文只有 14 章，对应 `chapter10`、`chapter11`、`chapter13`–`chapter15`、`chapter17`–`chapter25`。**文件编号与章号不是同一件事**：`chapter10.html` 是第 1 章，`chapter11.html` 是第 2 章，`chapter13.html` 是第 3 章；从第 3 章起，文件编号比章号大 10（`chapter25.html` 是第 14 章）。

### 「已译 n/n」是什么意思，不是什么

译本文件头写着「482 块 · 已译 349/349（需译） · 对照 347 段」这类计数。它只说明：**HTML 里被标记为「需译」的块，都已经有了中文**。它不说明：

- 原章的每一个段落、公式、表格、图注都进入了译本；
- 公式的 LaTeX 与英文原文完全一致；
- 表格的行列没有被压平或错位；
- 代码块没有被省略。

例如第 1 章有 390 块，但「需译 344/344」；差额 46 块不在「需译」队列里，可能是公式、表块或代码块。**差额不能自动当成缺页，也不能自动当成完整。** 写作时逐节对照 PDF，发现真正缺失的内容就记进 `progress.json`。本讲的初步核对结果是：14 章的 PDF 页锚点从首到尾连续、无跳页；各章 TOC 的一级与二级小节全部能在译本中找到对应标题。这不等于逐段完整，正式审计放到每一讲写作时做。

### 章节结构的一个易错点

Part 分隔页是 `chapter09`（Part I）、`chapter12`（Part II）、`chapter16`（Part III）。它们各有 1 块左右的篇幅，**不是章**。把它们当章会多出三讲；把 `chapter26` 当第 15 章会多出一讲。正确做法是先看标题：分隔页只写 `Part I FOUNDATIONS` 之类的字样，没有章号，也没有小节。

## 原书的数据、代码与主页

### 没有随书数据文件

原书 PDF 与译本里没有 `.R`、`.do`、`.csv`、`.dta`、`.zip` 之类的随书代码或数据文件。正文里的 R 与 Stata 命令是**印刷文本**；附录 C 也只是命令概览。原书示例用到的真实数据（哮喘、牙科疼痛、肯尼亚医院、Class Size、同行评审、千年队列、青少年队列、ADNI）都注明来源与许可，但没有附在书内。

### 教程的代码政策

- **R 为主**：本机 R 4.6.0；`mice` 3.19.0 与 `mitools` 2.7 已装入 `/Users/lerist/work/Rlib`，脚本在目录存在时会把它加进 `.libPaths()`；`mvtnorm`、`lme4`、`survival`、`MASS`、`nnet` 可用；`smcfcs` **未安装**。
- **Stata 不在本机**：讲义可以引用 Stata 命令，但不写「运行了 Stata」，不伪造其输出。
- **装不上包时**：用 base R 复现核心公式与算法，代码标「**教学实现，不是原书代码**」。例如朱家规则、proper 抽签、潜正态填补、模式混合与参照臂填补，都可以用 base R 写清楚；不需要假装调用 `mice`。
- **所有模拟固定随机种子**：每讲的模拟都给出种子与可复现代码；模拟数据一律标「**教学构造，非原书数据**」。
- **原书数值**：按英文正文与公式转录，能用 R 复算的就复算；复算不出或与原书不一致的，列差异，不凑数、不调种子。

### 图表政策

- **不复制原书图片。** 每讲 2–3 张自绘交互图，图题注明「原书图 X.Y 的重新绘制」或「教学构造」。
- 原书的表格用精简表或文字概括，不整章搬运；需要展示行列结构时，用教学构造的小表。
- 图的读数必须与 R 输出一致；R 没跑过的数字不写进图里。

## 教学补充：为什么先学缺失机制，再学 MI

这一节不是原书正文，而是帮助你理解全书顺序的理由。

MI 的合法性完全依赖于「给定一组假定」。同样一组数据：

- 若数据是 MCAR，完整记录分析无偏（但损失精度），单一填补与 MI 的差别主要在方差；
- 若数据是 MAR，完整记录分析通常有偏，MI 在填补模型正确时可以修偏；
- 若数据是 MNAR，MAR 下的 MI 也会有偏，必须做敏感性分析。

所以第 1 章不是「背景介绍」，而是后面所有方法的前提。第 2 章才回答：在 MAR + 可忽略性下，为什么从后验预测分布抽签、再用鲁宾规则合并，能得到有效的频率学推断。第 3–9 章把「后验预测分布」落到连续、分类、生存、多水平等具体模型；第 10 章则把「MAR 可能错」这件事本身变成一套可执行的分析。

**一个常见的误解**是「MI 可以替代缺失机制假定」。不是。MI 只是把假定写成一个模型，并把模型的不确定性带进推断；假定本身仍然要由分析者负责，并且要用敏感性分析来检查。

## 交互演示

### 图 0.1　14 章与三部分：章起点地图

```html
<div class="viz" data-viz id="viz-00-map">
  <div class="viz-head">
    <p class="viz-title">图 0.1　14 章与三部分：章起点地图</p>
    <p class="viz-sub">每条横条从该章起点画到章末页（印刷页），颜色按原书三部分。页码已用 PDF 复核：印刷页 = PDF 物理页 − 22。原书结构图的教学重绘，非原书图片。</p>
  </div>
  <div class="viz-body">
    <div class="viz-controls">
      <div class="ctl">
        <label for="v0-part">只看某一部分</label>
        <select id="v0-part">
          <option value="all">全部</option>
          <option value="foundations">第一部分：基础（第 1–2 章）</option>
          <option value="simple">第二部分：简单数据结构（第 3–5 章）</option>
          <option value="practice">第三部分：实践（第 6–14 章）</option>
        </select>
      </div>
      <div class="ctl">
        <label for="v0-labels">右侧标签</label>
        <select id="v0-labels">
          <option value="title">章名</option>
          <option value="nums">小节数 / 页数</option>
        </select>
      </div>
    </div>
    <p class="viz-scroll-hint">窄屏可左右滑动查看完整图</p>
    <div id="v0-map" class="chart-scroll"></div>
    <div class="viz-readout prose" id="v0-map-readout"></div>
    <div class="viz-legend">
      <span class="item"><span class="swatch" style="background:var(--series-1)"></span>第一部分 基础</span>
      <span class="item"><span class="swatch" style="background:var(--series-2)"></span>第二部分 简单数据结构</span>
      <span class="item"><span class="swatch" style="background:var(--series-3)"></span>第三部分 实践</span>
      <span class="item"><span class="swatch" style="background:var(--ink-3);opacity:.35"></span>附录 / 后置</span>
    </div>
  </div>
</div>
<script>
(function () {
  function init() {
    var host = document.getElementById("v0-map");
    if (!host || !window.MI) return;
    var P = window.MI;
    var sel = document.getElementById("v0-part");
    var labels = document.getElementById("v0-labels");
    var read = document.getElementById("v0-map-readout");

    var rows = P.CHAPTERS.map(function (c) {
      return { kind: "chapter", part: c.part, start: c.start, end: c.end,
               num: (c.num < 10 ? "0" : "") + c.num, title: c.title,
               sections: c.sections, pages: c.end - c.start + 1 };
    });
    rows.push({ kind: "back", part: "back", start: 384, end: 387, num: "A", title: "附录 A MCMC", sections: 0, pages: 4 });
    rows.push({ kind: "back", part: "back", start: 388, end: 393, num: "B", title: "附录 B 概率分布", sections: 0, pages: 6 });
    rows.push({ kind: "back", part: "back", start: 394, end: 397, num: "C", title: "附录 C R/Stata", sections: 0, pages: 4 });
    rows.push({ kind: "back", part: "back", start: 398, end: 418, num: "R", title: "References", sections: 0, pages: 21 });

    function draw() {
      var chosen = sel.value;
      var chart = new P.Chart(host, {
        height: 640,
        margin: { top: 34, right: 250, bottom: 46, left: 64 },
        xDomain: [0, 430],
        yDomain: [0, rows.length],
        yGrid: false,
        yTickValues: [],
        xTickValues: [0, 50, 100, 150, 200, 250, 300, 350, 400],
        xFormat: function (v) { return v; },
        yFormat: function () { return ""; }
      });
      chart.setScales().axes();
      chart.text((chart.m.left + chart.W - chart.m.right) / 2, chart.H - 8, "印刷页（已用 PDF 复核：印刷页 = PDF 物理页 − 22）", { anchor: "middle", color: "var(--ink-3)", size: 12 });

      [79, 133].forEach(function (x, i) {
        chart.vline(x, { color: "var(--line-strong)", dash: "3 4" });
        chart.text(chart.x(x) + 4, chart.m.top - 18 + i * 13, i === 0 ? "Part II 起点 79" : "Part III 起点 133", { size: 9, color: "var(--ink-3)" });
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
          ? (r.kind === "chapter" ? (r.sections + " 节 / " + r.pages + " 页") : r.title)
          : r.title;
        chart.text(chart.x(Math.min(r.end, 430)) + 5, chart.y(yb + 0.28), lab,
                   { size: 10, color: dim ? "var(--ink-3)" : "var(--ink-2)", opacity: dim ? 0.4 : 1 });
        if (!dim) chart.text(chart.x(r.start) + 3, chart.y(yb + 0.28) - 13, String(r.start), { size: 8.5, color: "var(--ink-3)" });
      }

      var arr = chosen === "all" ? P.CHAPTERS : P.CHAPTERS.filter(function (c) { return c.part === chosen; });
      var secs = arr.reduce(function (s, c) { return s + c.sections; }, 0);
      var pages = arr.reduce(function (s, c) { return s + (c.end - c.start + 1); }, 0);
      var msg = "";
      if (chosen === "all") {
        msg += "全书 <b>14 章</b>、三部分：第一部分 2 章（印刷页 1–78）、第二部分 3 章（79–132）、第三部分 9 章（133–383）。";
        msg += "一级小节共 <b>100</b> 个；正文合计 <b>381</b> 页（3–383，不含前置与附录）。";
      } else {
        msg += "这一部分是「<b>" + P.partLabel(chosen) + "</b>」：<b>" + arr.length + "</b> 章（第 " +
          arr.map(function (c) { return c.num; }).join("、") + " 章），印刷页 <b>" +
          Math.min.apply(null, arr.map(function (c) { return c.start; })) + "–" +
          Math.max.apply(null, arr.map(function (c) { return c.end; })) + "</b>，一级小节 <b>" + secs + "</b> 个、约 <b>" + pages + "</b> 页。";
      }
      msg += "<br><b>条长是章长</b>：这里用到的章末页由下一结构起点减 1 得到，且译本对每一 PDF 页都有锚点；与前面“只有 EPUB、条长不是章长”的书不同。";
      msg += "<br><b>附录与 References</b>：附录 A 384–387、B 388–393、C 394–397；References 398–418。EULA 在 PDF 467，未编号，不画。";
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

1. **三部分的章数是 2 / 3 / 9，不是平均分配。** 第三部分占 9 章、约 250 页，是全书分量最大的一部分；不要因为第一部分只有 2 章就以为它不重要——第 2 章是后面所有方法的理论底座。
2. **条长是真实章长。** 本书有 PDF，章末页可由下一结构起点减 1 确定，而且译本逐页锚点覆盖连续；这与「只有 EPUB、只能写章起点」的书不同。图上的 3–38、39–78 等范围可以放心引用。
3. **第 10 章是第三部分最长的一章（49 页）。** 敏感性分析不是「附赠一节」，而是与第 1 章的机制讨论首尾呼应的一整章；第 14 章则是操作手册，适合反复查。

### 图 0.2　33 个译本文件定位器

```html
<div class="viz" data-viz id="viz-00-files">
  <div class="viz-head">
    <p class="viz-title">图 0.2　33 个译本文件定位器</p>
    <p class="viz-sub">点一个文件，看它实际是什么、对应哪一讲、印刷页在哪。HTML 编号不是章号；正文只有 14 章。数据来自本教程逐文件核对。</p>
  </div>
  <div class="viz-body">
    <div class="viz-controls">
      <div class="ctl">
        <label for="v0-kind">只看某一类</label>
        <select id="v0-kind">
          <option value="all">全部 33 个</option>
          <option value="front">前置材料（8）</option>
          <option value="part">Part 分隔页（3）</option>
          <option value="chapter">正文章（14）</option>
          <option value="appendix">附录（3）</option>
          <option value="back">References / 索引 / EULA（5）</option>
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
    if (!grid || !window.MI) return;
    var P = window.MI;
    var sel = document.getElementById("v0-kind");
    var read = document.getElementById("v0-files-readout");
    var current = "chapter10.html";

    function render() {
      var chosen = sel.value;
      grid.innerHTML = "";
      P.TRANSLATION.forEach(function (t) {
        if (chosen !== "all" && t.kind !== chosen) return;
        var b = document.createElement("button");
        b.type = "button";
        b.className = "file-chip kind-" + t.kind;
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
      if (t.printed !== null) msg += "印刷页 <b>" + t.printed + "</b>（已用 PDF 复核）。";
      else msg += "没有可引用的印刷页。";
      if (t.lecture) msg += "对应第 <b>" + t.lecture + "</b> 讲。";
      else msg += "不单独成讲。";
      if (c) msg += "<br>原书第 <b>" + c.num + "</b> 章；印刷页 <b>" + c.start + "–" + c.end + "</b>；一级小节 <b>" + c.sections + "</b> 个。";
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

1. **`chapter10.html` 是第 1 章，不是第 10 章。** 点它，读数会写「第 1 章，印刷页 3–38，对应第 01 讲」。正文文件从 `chapter10` 起，到 `chapter25` 止。
2. **`chapter09/12/16` 是 Part 分隔页，不是章。** 它们没有章号，也不单独成讲；把它们当章会多出三讲。
3. **`chapter26–28` 是附录 A/B/C，`chapter29–33` 是 References、三个索引与 EULA。** 附录 A/B 并入第 02 讲，附录 C 并入第 14 讲；后置材料不单独成讲，但查术语与出处时用。

### 图 0.3　四条学习路径

```html
<div class="viz" data-viz id="viz-00-path">
  <div class="viz-head">
    <p class="viz-title">图 0.3　四条学习路径</p>
    <p class="viz-sub">选一条路径，亮起的讲次是建议顺序，灰掉的是可以后补的讲次。路径是教学编排，不是原书要求；第 3 章之前至少要读完第 1–2 章。</p>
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
    if (!map || !window.MI) return;
    var P = window.MI;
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
        "<br><span class='muted'>灰掉的讲次不是不重要，而是这条路径暂时不读；完整路径包含全部 15 讲。</span>";
    }

    document.getElementById("viz-00-path").__redraw = function () { select(current); };
    select("full");
  }
  (window.__viz = window.__viz || []).push(init);
})();
</script>
```

**这张图要看三件事**：

1. **完整路径是 15 讲，不是 14 讲。** 00 讲本身算一讲；它不替代任何正文章。
2. **“基础与标准回归”路径把第 14 章留在最后。** 第 14 章不是高级专题，而是所有做 MI 的人都要读的工作流；先读它，再回头补第 6–13 章，也是一种可行顺序。
3. **“进阶专题”仍保留第 2–3 章。** 你可以跳过第 1 章的机制细节（前提是已经懂），但不能跳过第 2 章的鲁宾规则与第 3 章的填补模型；否则第 6–13 章的公式没有底座。

## 案例 0.1　把一个缺失数据分析问题拆成六问

> 这是一个**教学构造**的沟通场景，不是原书案例，也不构成临床或监管建议。

**场景**：某观察性研究比较两种降压方案，主要终点是 12 个月收缩压（SBP）相对基线的变化。约 30% 的患者缺少 12 个月 SBP；缺失与基线 SBP、年龄、合并用药有关；另有少量患者因不良反应停药，停药者的 12 个月 SBP 往往更差，但研究没有记录停药时的血压。统计师被问：「能不能直接做完整记录分析？要不要用多重填补？填补几次？结论可靠吗？」

按六问拆：

1. **缺了什么、为什么缺？** 主要终点 12 个月 SBP 缺失约 30%，基线协变量基本完整；缺失模式是任意的（不是单调）。缺失与基线 SBP、年龄、合并用药有关，这部分可用 MAR 描述；但停药者的缺失可能依赖未记录的 12 个月血压，这部分是 MNAR。**同一个数据集可以同时有 MAR 与 MNAR 的成分**，不能用一个标签概括。
2. **要估计什么？** 两种方案 12 个月 SBP 变化的平均差异，调整基线 SBP、年龄与合并用药；分析模型是 ANCOVA。估计目标要写清楚：是「若所有人都完成 12 个月随访」的效果，还是「在现行治疗策略下」的效果？不同估计目标对应不同的缺失处理。
3. **填补模型是什么？** 填补模型至少包含结局、基线 SBP、年龄、合并用药、治疗组；如果实质模型有治疗×基线交互，填补模型也要包含它（congeniality）。连续结局可用正态模型或预测均值匹配（PMM）；若担心分布假设，PMM 更稳健。填补模型里**不能漏掉结局**，否则会稀释关联。
4. **抽多少个填补？** 先取 $M=20$–$50$；看 FMI 与蒙特卡洛误差。如果 FMI 很高（比如 >0.3），或者蒙特卡洛误差相对于总方差不可忽略，就增加 $M$。$M$ 不影响偏倚的方向，只影响由抽签带来的额外随机误差。
5. **怎样合并与推断？** 用鲁宾规则合并 ANCOVA 的治疗系数；报告组内方差、组间方差、总方差、FMI 与自由度。若 $M$ 很小，用 Barnard–Rubin 自由度或 t 近似；若 $M$ 很大，正态近似通常够用。还要报告每个完整数据集的分析结果范围，让读者看到填补之间的变异。
6. **假定错了怎么办、怎样报告？** 做 MNAR 敏感性分析：对停药者施加 delta 调整（例如假定他们的 SBP 比 MAR 预测高 5、10、15 mmHg），或用模式混合/参照臂填补；画出「delta → 治疗效应估计与 CI」的 tipping-point 图，报告结论在哪个 delta 下翻转。主分析仍按预先规定的 MAR 假定，敏感性分析作为稳健性证据。

**这个案例的要点**：第 1 问决定「能不能用 MAR 下的 MI」，第 2 问决定「填补模型要包含什么」，第 3–5 问决定「怎样填补与合并」，第 6 问决定「结论能不能站住」。很多分析只做了第 3–5 问，却在第 1 问没有把机制说清楚、在第 6 问没有做敏感性分析；这时 MI 只是一套计算，不是一项推断。

## R 复算：结构、页码、对比度与一个预告

`code/chapter-00.R` 是教学实现，不是原书代码。它做八件事：核算全书结构；核对 21 个页码锚点的偏移；核算译本文件构成；核对逐章 PDF 锚点范围；估算学习负担；检查主色在明暗主题下的 WCAG 对比度；列出 R 环境；最后用一个二元正态模拟预告「完整记录 vs MI」。2026-11-19 在 R 4.6.0 实跑，退出码 0，输出如下（原样贴入）：

```text
=== 1. 全书结构：14 章、三部分 ===
 num part            start end sections title              
  1  I 基础            3    38  7       引言               
  2  I 基础           39    78 10       MI 程序及其理据    
  3  II 简单数据结构  81    95  6       定量数据的 MI      
  4  II 简单数据结构  96   118  9       二元与有序数据的 MI
  5  II 简单数据结构 119   132  8       无序分类数据的 MI  
  6  III 实践        135   174  5       非线性与派生变量   
  7  III 实践        175   199  5       生存数据           
  8  III 实践        200   212  8       预后模型           
  9  III 实践        213   244  7       多水平 MI          
 10  III 实践        245   293  7       敏感性分析         
 11  III 实践        294   311  5       测量误差与误分类   
 12  III 实践        312   332  6       加权 MI            
 13  III 实践        333   354  5       因果推断           
 14  III 实践        355   383 12       在实践中使用 MI    

章数：14；一级小节合计：100；三部分章数：I = 2，II = 3，III = 9
15 讲 = 00 + 14 章；附录 A/B 并入第 02 讲，附录 C 并入第 14 讲。

=== 2. 页码偏移：印刷页 = PDF 物理页 − 22 ===
 item              pdf printed offset
 第 1 章            25   3     22    
 第 2 章            61  39     22    
 第 3 章           103  81     22    
 第 4 章           118  96     22    
 第 5 章           141 119     22    
 第 6 章           157 135     22    
 第 7 章           197 175     22    
 第 8 章           222 200     22    
 第 9 章           235 213     22    
 第 10 章          267 245     22    
 第 11 章          316 294     22    
 第 12 章          334 312     22    
 第 13 章          355 333     22    
 第 14 章          377 355     22    
 附录 A            406 384     22    
 附录 B            410 388     22    
 附录 C            416 394     22    
 References        420 398     22    
 Author Index      441 419     22    
 Index of Examples 451 429     22    
 Subject Index     453 431     22    

偏移全部为 22：TRUE
译本 p.N 锚点是 PDF 物理页；引用印刷页时务必减 22。

=== 3. 译本 33 个 HTML 的构成 ===
kind
       前置 Part 分隔页      正文章        附录        后置 
          8           3          14           3           5 

合计：33 = 8 + 3 + 14 + 3 + 5
正文只有 14 章：chapter10, 11, 13, 14, 15, 17–25。
chapter01–08 是前置；chapter09/12/16 是 Part 分隔页；chapter26–28 是附录 A/B/C；
chapter29–33 是 References、Author Index、Index of Examples、Subject Index、EULA。

=== 4. 译本逐章覆盖：PDF 锚点是否连续 ===
 chapter      file pdf_first pdf_last n_pages printed_first printed_last
       1 chapter10        25       60      36             3           38
       2 chapter11        61      100      40            39           78
       3 chapter13       103      117      15            81           95
       4 chapter14       118      140      23            96          118
       5 chapter15       141      154      14           119          132
       6 chapter17       157      196      40           135          174
       7 chapter18       197      221      25           175          199
       8 chapter19       222      234      13           200          212
       9 chapter20       235      266      32           213          244
      10 chapter21       267      315      49           245          293
      11 chapter22       316      333      18           294          311
      12 chapter23       334      354      21           312          332
      13 chapter24       355      376      22           333          354
      14 chapter25       377      405      29           355          383
 printed_pages consistent
            36       TRUE
            40       TRUE
            15       TRUE
            23       TRUE
            14       TRUE
            40       TRUE
            25       TRUE
            13       TRUE
            32       TRUE
            49       TRUE
            18       TRUE
            21       TRUE
            22       TRUE
            29       TRUE

每章 PDF 页数与印刷页数一致：TRUE
锚点连续、无跳页（逐页 p.N 已在逐章核对中检查）；
但「已译 n/n」只统计已有块，不等于整章覆盖；正文、公式与表格仍要逐节对照 PDF。

=== 5. 讲次与学习负担 ===
讲次：15（00 + 14 章）。
每讲按 3–6 小时估算：45–90 小时；按每周 1 讲约 3.5 个月。

=== 6. 主色 #8a2f4a 的 WCAG 对比度 ===
浅色主题：accent #8a2f4a 对 surface：
  #fdfefe = 8.04:1
  #f4f7f8 = 7.54:1
  #eaf1f4 = 7.11:1
反白：白字 #ffffff 对 accent #8a2f4a = 8.12:1
深色主题：accent #e3b3c2 对 surface：
  #161d21 = 9.33:1
  #0f1417 = 10.15:1
  #1d262b = 8.42:1
WCAG AA：正文 ≥ 4.5:1，大字号 ≥ 3:1；以上均通过。

=== 7. R 环境事实 ===
R 版本：R version 4.6.0 (2026-04-24)
  mice：TRUE
  mitools：TRUE
  mvtnorm：TRUE
  lme4：TRUE
  survival：TRUE
  MASS：TRUE
  nnet：TRUE
  smcfcs：FALSE
Stata 不在本机；讲义不假装运行 Stata。
mice 与 mitools 已装入 /Users/lerist/work/Rlib（若目录存在，脚本会把它加进 .libPaths()）。

=== 8. 预告：完整记录 vs 多重填补（MAR 下的一个模拟） ===
设定：n = 300，(Y1, Y2) 为相关系数 0.6 的二元正态，mu1 = 1；
Y1 的缺失概率依赖 Y2（MAR），目标缺失率 35%；分析目标是 Y1 的均值。
完整记录直接算 Y1 均值；MI 用 Y2 预测 Y1，M = 20，Rubin 规则合并。

缺失模型：P(miss | Y2) = plogis(-0.793 + 1.2 * Y2)；
由数值积分校准到边际缺失率 0.35。

单个数据集（seed = 20261119）：
  真实 mu1 = 1
  完整记录：n_obs = 202，估计 = 0.8995，95% CI = (0.7722, 1.0268)
  MI（M = 20）：估计 = 1.0524，SE = 0.0648，95% CI = (0.9247, 1.1801)
  FMI = 0.286，Rubin 自由度 = 232.1

重复 1000 次（每次重新生成数据与缺失）：
            bias   rmse coverage  width
完整记录 -0.1977 0.2091    0.183 0.2723
多重填补 -0.0010 0.0705    0.948 0.2700

平均 FMI = 0.283；完整记录平均保留 194.9 / 300 个观测。
读法：完整记录在 MAR 下因缺失依赖 Y2 而有偏；用 Y2 做 MI 后偏倚大幅缩小，
覆盖率回到接近 95%。这不是原书表格，是教学构造的模拟。
```

### 读这个输出时要抓住的四点

1. **结构不是估计出来的，是数出来的。** 14 章、100 个一级小节、2/3/9 的三部分分布，都来自目录与译本标题；R 只是把表拼起来。页码偏移 21 个锚点全部为 22，说明译本 `p.N` 与纸书印刷页之间是固定换算，不是逐章变化的。
2. **「已译 n/n」与「逐页锚点连续」是两件事。** 前者是块计数，后者说明每一 PDF 页至少有一个内容块。两者都不能证明公式、表格与图注完整；所以每讲仍要逐节对照 PDF。
3. **主色的对比度是在明暗两套底色上分别测的。** 浅色 `#8a2f4a` 对 `#fdfefe` 为 8.04:1，反白 8.12:1；深色 `#e3b3c2` 对 `#161d21` 为 9.33:1。都超过 WCAG AA 的 4.5:1。
4. **预告模拟只证明「在正确模型下 MI 能修偏」，不证明 MAR 成立。** 完整记录偏倚 $-0.198$、覆盖率 0.183；MI 偏倚 $-0.001$、覆盖率 0.948。这里的填补模型恰好是生成数据的模型（$Y_1$ 对 $Y_2$ 的线性回归，正态残差），所以 MI 表现好；真实分析中模型可能错，这正是第 10 章存在的理由。区间宽度几乎没变（0.272 vs 0.270），因为分析模型仍是 $Y_1$ 的边际均值，没有把 $Y_2$ 的预测信息转成更窄的区间；第 3 章会讲怎样让填补模型与分析模型相容，从而既修偏倚又利用信息。

**数值口径**：模拟用 base R 手写 proper 抽签：从 $(\hat\beta,\hat\sigma^2)$ 的后验抽 $\sigma^{2*}$ 与 $\beta^*$，再用 $Y_1^*=X\beta^*+\varepsilon^*$ 填补；合并用鲁宾规则，自由度取 $(M-1)/\widehat{\mathrm{FMI}}^2$。这是**教学实现**，不是原书代码；正式公式与更精确的自由度在第 02 讲。所有模拟种子为 20261119，重复 1000 次；数据是**教学构造，非原书数据**。

## 练习

<div class="exercise">
<div class="ex-num">练习 0.1</div>
<p>用一段话说明多重填补与「完整记录分析」「单一填补」的区别。要求写出 MI 的两个关键特征：为什么要抽多组、为什么要把组间变异带进方差。</p>
<details><summary>展开答案</summary>
<div><p>完整记录分析只保留所有变量都观测到的个体，简单但在 MAR 下通常有偏，且浪费信息；单一填补用一个值（均值、回归预测、随机抽取）补每个缺失值，然后把补后的数据当成真实数据做分析，低估了填补本身的不确定性。MI 从缺失数据的后验预测分布中抽 <strong>多组</strong>（$M$ 组）缺失值，得到 $M$ 个完整数据集，分别分析；合并时不仅用组内方差 $\bar U$，还加入组间方差 $B$，总方差 $T=\bar U+(1+1/M)B$。抽多组是为了反映「缺失值不止一种合理可能」；把 $B$ 带进方差是为了不让区间因为「假装知道缺失值」而变窄。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 0.2</div>
<p>写出本书的六位作者、版次、出版社与丛书；给出三个 ISBN。为什么引用时应写 2023 年第 2 版，而不是 2013 年？</p>
<details><summary>展开答案</summary>
<div><p>作者：James R. Carpenter、Jonathan W. Bartlett、Tim P. Morris、Angela M. Wood、Matteo Quartagno、Michael G. Kenward。Wiley，2023 年第 2 版，Statistics in Practice 丛书。ISBN：978-1-119-75608-8（Hardback）、978-1-119-75609-5（Adobe PDF）、978-1-119-75610-1（ePub）。2013 年是第 1 版，作者只有 Carpenter 与 Kenward；第 2 版扩充为六位作者，并增加了第三部分的多个应用主题、练习与 R/Stata 附录。把 2023 年第 2 版写成 2013 年会漏掉这些内容，也会把作者名单写错。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 0.3</div>
<p>本书三部分各有几章？各部分的印刷页范围是多少？为什么第三部分有 9 章？</p>
<details><summary>展开答案</summary>
<div><p>第一部分 2 章（第 1–2 章，印刷页 1–78）；第二部分 3 章（第 3–5 章，79–132）；第三部分 9 章（第 6–14 章，133–383）。第三部分不是「杂项」，而是把 MI 放到真实数据结构与真实问题里：非线性/派生变量、生存、预后模型、多水平、敏感性分析、测量误差、权重、因果推断，最后用第 14 章收口。第 2 版把大量应用与扩展放在第三部分，所以它分量最大。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 0.4</div>
<p>分别给出 MCAR、MAR、MNAR 的定义，并用同一个临床试验场景各举一个例子。</p>
<details><summary>展开答案</summary>
<div><p>记 $R$ 为缺失指示，$Y=(Y_{\mathrm{obs}},Y_{\mathrm{mis}})$。MCAR：$f(R\mid Y_{\mathrm{obs}},Y_{\mathrm{mis}})=f(R)$；MAR：$f(R\mid Y_{\mathrm{obs}},Y_{\mathrm{mis}})=f(R\mid Y_{\mathrm{obs}})$；MNAR：缺失依赖 $Y_{\mathrm{mis}}$。例子：① MCAR——一份问卷在邮寄途中随机丢失，与患者病情无关；② MAR——年轻患者更少回访，而年龄被完整记录，给定年龄后缺失与未观测的血压无关；③ MNAR——血压控制差的患者因症状加重而退出，退出概率依赖未观测的 12 个月血压。注意 MAR 是「给定观测数据后」的条件假定，不是「随机缺失」的字面意思。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 0.5</div>
<p>为什么 MAR 常被称为「可忽略」？它需要哪两个条件？「可忽略」是否意味着不需要做敏感性分析？</p>
<details><summary>展开答案</summary>
<div><p>「可忽略」（ignorability）通常指两个条件同时成立：数据为 MAR，且缺失机制参数与数据参数相异（distinct）。在这两个条件下，观测数据的似然不依赖缺失机制，因此可以只对数据模型做似然/贝叶斯推断，不必显式给缺失机制建模。但「可忽略」是<strong>统计推断层面的可忽略</strong>，不是「假定一定成立」：MAR 本身不可用数据检验，若真实机制是 MNAR，MAR 下的推断会有偏。因此敏感性分析仍然是必需的；第 10 章整章讲这件事。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 0.6</div>
<p>译本 <code>chapter21.html</code> 的元信息写「原书第 267–315 页」，它对应纸书的哪些印刷页？是哪一章？如果译本里出现 <code>p.267</code>，应写成印刷页多少？</p>
<details><summary>展开答案</summary>
<div><p>印刷页 = PDF 物理页 − 22，所以 267–315 对应印刷页 245–293；这是第 10 章「敏感性分析：解放 MI」。<code>p.267</code> 应写成印刷页 245。反过来，若纸书说第 10 章从 245 页开始，其 PDF 物理页是 267。不要把译本页码直接当印刷页引用。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 0.7</div>
<p>写出 33 个译本 HTML 的构成等式，并指出第 1 章、第 14 章、附录 A、References 分别对应哪个文件。</p>
<details><summary>展开答案</summary>
<div><p>$33 = 8$ 个前置（chapter01–08）$+ 3$ 个 Part 分隔页（chapter09/12/16）$+ 14$ 个正文章 $+ 3$ 个附录（chapter26–28）$+ 5$ 个后置（chapter29–33）。第 1 章 = <code>chapter10.html</code>；第 14 章 = <code>chapter25.html</code>；附录 A = <code>chapter26.html</code>；References = <code>chapter29.html</code>。正文文件编号与章号不是同一件事，不能拿文件编号当章号。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 0.8</div>
<p>「已译 482 块 · 已译 349/349」是什么意思？为什么它不能证明整章完整？请举出至少两类可能被漏掉的内容。</p>
<details><summary>展开答案</summary>
<div><p>它表示 HTML 里被标记为「需译」的 349 个块都有中文；482 是块总数，差额 133 块不在「需译」队列里。它只能证明「已有的块都译了」，不能证明整章覆盖：① 公式块可能只保留 LaTeX 而未译（或反之，公式在转换中丢失）；② 表格可能被压平成段落、行列错位；③ 图注、脚注、代码块可能没有进入翻译队列；④ 某些段落可能在 PDF 转 HTML 时被合并或跳过。所以写作时仍要逐节对照 PDF，发现真正缺失的内容记入 <code>progress.json</code>。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 0.9</div>
<p>把「某研究 30% 的 12 个月血压缺失，缺失与基线血压有关，少量患者因不良反应停药」拆成六问。哪一问最容易在方案里漏写？漏写会有什么后果？</p>
<details><summary>展开答案</summary>
<div><p>① 缺什么/为什么缺：结局缺失 30%，协变量基本完整；与基线血压有关的部分可用 MAR，停药者的缺失可能 MNAR；② 要估计什么：12 个月血压变化的组间差异，调整基线；估计目标要写清；③ 填补模型：包含结局、基线、年龄、合并用药、治疗组及必要交互；④ 抽多少个：先 20–50，查 FMI 与蒙特卡洛误差；⑤ 怎样合并：鲁宾规则，报告组内/组间/总方差与 FMI；⑥ 假定错了怎么办：delta 调整、模式混合或参照臂，做 tipping-point 分析。最容易漏的是第 ⑥ 问，或者第 ② 问的估计目标：只写「用 MI」而不写「在什么估计目标下、MAR 是否可信、MNAR 下结论怎样变」，会让主分析看起来精确，实际无法判断稳健性。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 0.10</div>
<p>本讲模拟中，完整记录的 95% 置信区间覆盖率只有 0.183，而 MI 为 0.948。为什么完整记录的区间会这么差？MI 修好了什么、没有修好什么？为什么两者的区间宽度几乎一样？</p>
<details><summary>展开答案</summary>
<div><p>完整记录的估计有约 $-0.198$ 的偏倚，而它的标准误只按完整记录样本量计算；区间围绕一个偏倚的估计，所以很少覆盖真实值，覆盖率崩到 0.183。MI 用 $Y_2$ 预测 $Y_1$，在 MAR 且模型正确时把偏倚拉回约 0，覆盖率回到 0.948。MI 修好的是<strong>偏倚与覆盖率</strong>；它没有修好的是「MAR 是否成立」：如果缺失依赖未观测的 $Y_1$（MNAR），即使用 $Y_2$ 填补也会有偏。区间宽度几乎一样，是因为分析模型仍是 $Y_1$ 的边际均值，没有把 $Y_2$ 的预测信息转成更窄的区间；要利用这部分信息，需要让实质模型与填补模型相容（例如把 $Y_2$ 放进分析模型），第 3 章会讲。</p></div>
</details>
</div>

## 英汉术语

| English | 中文 | 一句话解释 |
|---|---|---|
| missing data | 缺失数据 | 本应观测但未观测到的取值 |
| missingness mechanism | 缺失机制 | 描述缺失指示 $R$ 如何依赖数据的概率模型 |
| MCAR | 完全随机缺失 | 缺失与任何数据（观测或未观测）都无关 |
| MAR | 随机缺失 | 给定观测数据后，缺失不依赖未观测值 |
| MNAR | 非随机缺失 | 缺失依赖未观测值本身 |
| ignorability | 可忽略性 | MAR + 参数相异，使观测数据似然可忽略缺失机制 |
| missing data pattern | 缺失模式 | 哪些变量在哪些个体上缺失的结构；单调/任意 |
| monotone missingness | 单调缺失 | 变量按固定顺序缺失，后一个缺失则前一个必缺失 |
| arbitrary missingness | 任意缺失 | 缺失模式没有单调结构 |
| complete-case analysis | 完整记录分析 | 只分析所有变量都观测到的个体 |
| available-case analysis | 可用记录分析 | 每个分析用当前可用的个体，样本随分析变化 |
| single imputation | 单一填补 | 每个缺失值补一个值，再把补后数据当真 |
| multiple imputation (MI) | 多重填补 | 抽多组缺失值，分别分析，再合并 |
| imputation model | 填补模型 | 描述缺失变量与观测变量关系的概率模型 |
| substantive model | 实质模型 | 回答研究问题的分析模型（回归、生存、因果模型等） |
| congeniality | 相容性 | 填补模型与实质模型在参数与条件上彼此兼容 |
| compatibility | 兼容性 | 给定模型下，填补分布与实质模型不冲突 |
| proper imputation | 恰当填补 | 抽签同时反映参数不确定性与缺失值随机性 |
| Rubin's rules | 鲁宾规则 | 合并 $M$ 组估计与方差的标准公式 |
| within-imputation variance | 组内方差 | $M$ 个完整数据集内方差估计的均值 $\bar U$ |
| between-imputation variance | 组间方差 | $M$ 个点估计之间的方差 $B$ |
| total variance | 总方差 | $T=\bar U+(1+1/M)B$ |
| fraction of missing information (FMI) | 信息缺失比例 | 缺失数据造成的信息损失比例 |
| Monte Carlo error | 蒙特卡洛误差 | 由有限 $M$ 次抽签带来的额外误差 |
| pooling | 合并 | 把 $M$ 组分析结果合成一个推断 |
| Barnard–Rubin degrees of freedom | Barnard–Rubin 自由度 | 小 $M$ 下比经典 Rubin 自由度更精确的近似 |
| fully conditional specification (FCS) | 完全条件设定 | 对每个变量依次用条件模型填补，循环迭代 |
| joint modelling | 联合建模 | 用一个联合分布描述所有变量，再从条件分布填补 |
| multivariate normal (MVN) | 多元正态 | 连续变量联合建模的常用分布 |
| latent normal | 潜正态 | 用潜变量把二元/有序变量写成正态模型 |
| general location model | 一般位置模型 | 连续与分类变量的联合模型 |
| predictive mean matching (PMM) | 预测均值匹配 | 从预测值相近的观测中借一个真实值 |
| substantive model compatible (SMC) | 实质模型相容 | 填补模型以实质模型为条件，保证兼容 |
| NAR FCS | 非随机 FCS | 在 FCS 中显式加入 MNAR 偏离项 |
| pattern mixture model | 模式混合模型 | 按缺失模式分层，再在层内建模 |
| selection model | 选择模型 | 先建完整数据模型，再建缺失选择模型 |
| reference-based imputation | 参照臂填补 | 用参照组的分布填补试验组的缺失值 |
| delta adjustment | delta 调整 | 在 MAR 预测上加减一个偏移量，做敏感性分析 |
| tipping point | 翻转点 | 使结论改变的最小 MNAR 偏离量 |
| inverse probability weighting (IPW) | 逆概率加权 | 用观测概率的倒数加权，校正选择偏倚 |
| propensity score | 倾向评分 | 给定协变量下接受治疗的概率 |
| principal stratification | 主分层 | 按潜在中间变量分层做因果推断 |
| instrumental variable (IV) | 工具变量 | 影响治疗但不直接影响结局的变量 |
| multilevel model | 多水平模型 | 含层次结构/随机效应的模型 |
| measurement error | 测量误差 | 观测值与真值之间的差异 |
| misclassification | 误分类 | 分类变量被分到错误类别 |
| sampling weights | 抽样权重 | 反映抽样设计的选择概率 |
| Monte Carlo Markov chain (MCMC) | 马尔可夫链蒙特卡洛 | 从后验抽样的迭代算法 |
| Metropolis–Hastings | Metropolis–Hastings 算法 | 带接受率的 MCMC 抽样 |
| Gibbs sampler | Gibbs 抽样 | 轮流从全条件分布抽样的 MCMC |
| sensitivity analysis | 敏感性分析 | 考察推断对缺失机制假定的稳健性 |

## 易错点

1. **把 MI 当成「把缺失值补得更像真的」。** MI 的目标不是还原真实缺失值，而是在假定下得到有效的推断；单个填补值本身没有解释意义。
2. **以为填补次数越多越能修偏。** $M$ 主要影响蒙特卡洛误差与方差的稳定性，不改变偏倚的方向；模型错了，$M$ 再大也救不了。
3. **把 MAR 当成「完全随机缺失」。** MAR 是「给定观测数据后」的条件假定；它允许缺失依赖观测到的变量。
4. **以为完整记录分析总是错的。** 在 MCAR 下它无偏；在 MAR 的某些特殊情形（例如缺失只依赖模型中的协变量）也可能有效；第 1 章的 1.6.7 节会给出条件。
5. **填补模型漏掉结局。** 若实质模型是「结局 ~ 治疗 + 协变量」，填补模型通常必须包含结局；漏掉结局会稀释治疗与协变量的关联，导致向零偏。
6. **不考虑 congeniality。** 填补模型包含交互、非线性或派生变量，而实质模型没有（或反过来），合并后的估计可能不是实质模型想要的参数。
7. **把单一填补的结果当 MI。** 单一填补没有组间方差，区间会偏窄；把多个单一填补简单平均也不等于鲁宾规则。
8. **只看点估计，不看 FMI 与蒙特卡洛误差。** 高 FMI 下，$M$ 太小会让结果每次运行都不同；要报告并检查。
9. **把译本 `p.N` 当印刷页。** `p.N` 是 PDF 物理页；印刷页要减 22。
10. **把「已译 n/n」当整章完整。** 它只是已有块的计数；公式、表格、图注与代码块仍要核对。
11. **拿 HTML 文件编号当章号。** `chapter10.html` 是第 1 章；正文只到 `chapter25.html`。
12. **把 Part 分隔页当章。** `chapter09/12/16` 没有章号；把它们算进去会多出三讲。
13. **把附录 C 当统计方法章。** 附录 C 是 R/Stata 命令概览，并入第 14 讲；它的方法内容在第 3–14 章。
14. **以为书里附了数据和代码。** 原书没有公开的受试者级数据；正文与附录 C 的命令是印刷文本，不是可执行脚本。
15. **以为必须装 `mice` 才能读这本书。** `mice` 是复算工具，不是理解方法的前提；本机已装 3.19.0，但讲义在需要时会用 base R 写教学实现，并明确标注。
16. **把 `material_ready` 当成已掌握。** 资料齐备只表示可读、可练；掌握状态要等实际作答后再填。

## 原书问题记录

本讲核对的是元信息、结构、页码与文件映射，尚未逐章核对正文数值。已记录：

1. **译本元信息的页码范围是 PDF 物理页。** 例如 `chapter21.html` 写「原书第 267–315 页」，对应印刷页 245–293；全书固定偏移 22。引用时必须换算。
2. **33 个译本 HTML ≠ 14 章。** 8 个前置、3 个 Part 分隔页、14 章、3 个附录、5 个后置；正文只有 `chapter10`、`chapter11`、`chapter13`–`chapter15`、`chapter17`–`chapter25`。
3. **「已译 n/n」只是块计数。** 块总数与需译数不相等（第 1 章 390 块、需译 344；第 2 章 482 块、需译 349；附录 C 50 块、需译 35），差额多为公式、代码或表块；不能自动当缺页，也不能自动当完整。
4. **`chapter03.html`（Copyright）是 0/0。** 版权页没有进入翻译队列，这是正常的；它不是正文缺口。
5. **附录 C 的「已译 35/35」与 50 块总数差距较大。** 写第 14 讲时要回 PDF/英文核对 R 与 Stata 代码块，确认没有被省略的命令；目前不把它当成完整覆盖。
6. **本书没有独立的 List of Figures / List of Tables。** 图表编号在正文中出现，不能像有独立图目录的书那样按目录条数推断总数；教程不声称全书图表总数。
7. **原书数据不公开。** 正文使用多个研究的真实数据（哮喘、牙科疼痛、肯尼亚医院、Class Size、同行评审、千年队列、青少年队列、ADNI），但都注明来源与许可；书内没有受试者级数据文件。教程的模拟一律标「教学构造，非原书数据」。
8. **书主页的练习解答不在书内。** 第二版前言给出 `https://missingdata.lshtm.ac.uk`，主页有练习提示与完整解答；教程没有把它当作离线内容，也没有复制其解答。若后续引用，需另行注明访问日期。
9. **EULA 未编号。** `chapter33.html` 的 EULA 在 PDF 物理页 467，纸书没有可引用的印刷页；不要把它写成「第 445 页」。
10. **前置材料用罗马页码，不符合 −22 偏移。** Preface xiii、Data acknowledgements xv、Acknowledgements xvii、Glossary xix；教程只保留罗马页码，不换算成阿拉伯印刷页。
11. **Part 分隔页的页码在目录中有，但正文没有页眉页脚可核对。** Part I 1、Part II 79、Part III 133 来自目录（Contents），与相邻章起点一致；教程按目录引用，不另称「已用 PDF 复核分隔页本身」。
12. **译本个别块把英文与中文放在同一表格行。** 一级/二级小节标题可以正常抽取，但三级小节（x.y.z）常以表格行或普通段落出现，不能只按 `<h3>` 统计；判断完整性要按小节号搜正文，不能只数标题标签。

正文中的数值、公式与表格问题从第 01 讲开始逐条积累，按编号追加到 `README.md` 与 `progress.json`。

## 复习清单

- [ ] 能说出六位作者、版次、出版社、丛书与三个 ISBN
- [ ] 能用一句话说出全书主张
- [ ] 能说出 MI 的五步流程
- [ ] 能说出三部分的章数与印刷页范围
- [ ] 能说出 14 章的标题、章起点与对应讲次
- [ ] 能说出 MCAR、MAR、MNAR 的定义与一个临床例子
- [ ] 能说出可忽略性的两个条件
- [ ] 能写出鲁宾规则的 $\bar Q$、$\bar U$、$B$、$T$ 与 FMI
- [ ] 能复述六问主线
- [ ] 能说出 15 讲的编排与四条路径
- [ ] 能说出附录 A/B 为什么并入第 02 讲、附录 C 为什么并入第 14 讲
- [ ] 能写出 `33 = 8 + 3 + 14 + 3 + 5`
- [ ] 能说出 `chapter10.html` 是第 1 章、`chapter25.html` 是第 14 章
- [ ] 能把译本 `p.267` 换算成印刷页 245
- [ ] 能说出为什么章末页可以确定，而前置罗马页码不能套 −22
- [ ] 能说出「已译 n/n」的含义与局限
- [ ] 能说出原书数据不公开、书内没有随书代码
- [ ] 能说出书主页的角色，以及教程为什么没有复制其解答
- [ ] 能说出 R 环境：R 4.6.0、`mice` 3.19.0、`mitools` 2.7、`smcfcs` 未安装、无 Stata
- [ ] 能说出 base R 教学实现的标注规则
- [ ] 能说出每讲 2–3 张自绘图、不复制原图的规则
- [ ] 能区分五档进度
- [ ] 能解释本讲模拟中完整记录覆盖率 0.183、MI 覆盖率 0.948 的原因
- [ ] 能说出 MI 修好了什么、没有修好什么
- [ ] 能说出下一讲的主题与位置

## 开工前自检

<div class="check">
<div class="check-q"><span class="label">自检 1</span>既然 ISBN、页码、章数都能从目录抄到，为什么还要用 PDF 逐点复核？</div>
<div class="check-a"><details><summary>展开答案</summary>
<div><p>因为译本与目录都可能出错：译本页码是 PDF 物理页，目录的章起点与正文页眉可能不一致，扫描/转换还可能把页码标错。逐点复核（第 1 章 3 = PDF 25、第 14 章 355 = PDF 377、附录 A 384 = PDF 406、References 398 = PDF 420、Subject Index 431 = PDF 453）能确认偏移是否恒定；本次 21 个锚点全部为 22，所以可以放心换算。若只抄目录，遇到译本页码与目录不一致时就无法判断谁错。</p></div>
</details></div>
</div>

<div class="check">
<div class="check-q"><span class="label">自检 2</span>本讲模拟里 MI 的覆盖率很好。能不能据此说「只要用 MI，覆盖率就有 95%」？</div>
<div class="check-a"><details><summary>展开答案</summary>
<div><p>不能。模拟里填补模型恰好是生成数据的模型（$Y_1$ 对 $Y_2$ 的线性回归、正态残差、参数抽签 proper），而且缺失是 MAR；这两条在真实分析中都不保证成立。若填补模型漏掉重要变量、函数形式错、分布假设错，或者真实机制是 MNAR，MI 仍可能有偏、覆盖率仍可能低。模拟的作用是展示「在理想条件下 MI 能做什么」，不是给 MI 发一张通用合格证；第 10 章的敏感性分析就是为了处理「理想条件不成立」。此外，$M=20$ 的蒙特卡洛误差、自由度近似与小样本行为也会影响覆盖率，第 2 章会讲。</p></div>
</details></div>
</div>

<div class="check">
<div class="check-q"><span class="label">自检 3</span>如果一条学习路径跳过第 2 章，直接读第 3 章，会在哪里卡住？</div>
<details><summary>展开答案</summary>
<div><p>第 3 章的回归填补、联合模型与 FCS 都以「从后验预测分布抽签」「proper imputation」「congeniality」为前提；不讲第 2 章，读者会不知道为什么要在参数抽签之外再抽缺失值、为什么鲁宾规则要加 $(1+1/M)B$、为什么填补模型要与实质模型相容。结果是把第 3 章当成一套操作步骤，遇到非正态、交互、多水平或 MNAR 时不知道该改哪一层。第 2 章是全书的理论底座，不能跳过。</p></div>
</details></div>
</div>

## 开始学习

准备好了就从第 01 讲：引言开始。那一讲会回答本讲预告里的问题：缺失数据为什么会毁掉一个分析，MCAR/MAR/MNAR 的区别到底落在哪个条件概率上，完整记录分析在什么条件下仍然有效，以及回归中缺失反应与缺失协变量分别会造成什么后果。

如果你只想先判断这本书合不合胃口，可以先读第 1 章的 1.3–1.4 节（缺失模式、三个机制与可忽略性），再跳到第 2 章的 2.2–2.5 节（MI 的直观流程、贝叶斯理据与鲁宾规则）——这两段是全书最能说明「为什么 MI 不是简单填补」的地方。

> **下一讲**：第 1 章　引言（待生成）—— 缺失数据为什么是方法问题；三个示例（哮喘试验、官员俑陈列、青少年队列）；缺失模式；MCAR / MAR / MNAR 与可忽略性；用观测数据审视假定；机制对回归分析的后果与完整记录分析何时有效。
