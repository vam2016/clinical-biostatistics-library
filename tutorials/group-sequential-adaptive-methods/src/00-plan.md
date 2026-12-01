# 学习规划与工作流

> 这一讲不讲具体边界，也不推导任何监测统计量。它回答四个问题：这本书在讲什么、32 讲怎么排、每一讲怎么用、以及这套教程里的数字与页码是怎么核对的。**先读这一页，再决定从哪一章开始。**
>
> 本书是 Jennison 与 Turnbull 两位作者的专著，不是编著。全书按四条主线展开，但四条线共用同一个地基：**Z 统计量与信息水平的典型联合分布**。教程顺着这条地基讲，不把 Pocock、O'Brien–Fleming、错误消耗、组合检验写成互不相干的公式清单。

## 学习目标

学完这一讲，你应该能：

1. 用一句话说出全书的四条主线，并指出每一章落在哪条线上；
2. 写出典型联合分布的三条性质，解释每条性质在说什么；
3. 在参数估计 $\hat\theta^{(k)}$、标准化统计量 $Z_k$ 与得分统计量 $S_k$ 之间互换；
4. 解释信息水平 $I_k$ 与信息分数 $t_k$ 的区别，并说明 $I_k$ 为什么不是样本量；
5. 写出 $Z_{k_1}$ 与 $Z_{k_2}$ 的相关结构，并用它说明「多次查看不是独立检验」；
6. 说明反复查看为什么会推高总 I 类错误，并读出图 0.1 的三条边界；
7. 说出 Pocock 边界与 O'Brien–Fleming 边界各自的形状与代价；
8. 根据手头的工作场景，在完整路径、实务路径与方法学路径之间做选择；
9. 用全书恒定的 +25 偏移把印刷页换算成 PDF 物理页；
10. 说出译本的三处覆盖缺口，以及写第 4、5、31 讲前必须做什么；
11. 说出本教程的三类数字（原书数据、教学构造、教学补充）与五档进度；
12. 判断一讲处于「资料就绪」还是「已掌握」，不把生成资料当成学习完成。

## 先修检查

这一讲是规划，不需要先修；但后面 31 章会用到下面这些概念。哪一项不熟，先补哪一项，不要硬读第 2 章。

| 概念 | 在哪讲过 | 一句话回顾 |
|---|---|---|
| 假设检验、p 值、I/II 类错误 | 基础统计；《Clinical Trials: A Methodologic Perspective》相关章 | 原假设为真时错误拒绝的概率控制在 $\alpha$；效能是备择假设为真时正确拒绝的概率 |
| 正态分布与 z 分数 | 基础统计 | $z=(\text{估计}-\text{原假设值})/\text{标准误}$；双侧 5% 的临界值约为 1.96 |
| 临床试验的基本结构 | 《Clinical Trials: A Methodologic Perspective》 | 随机化保证组间可比，盲法减少实施与判定偏倚，对照提供反事实 |
| 生存分析基础 | 《Modelling Survival Data》《Handbook of Survival Analysis》 | 生存数据是事件时间加删失；风险集随随访变化；logrank 比较风险函数 |
| 布朗运动与信息分数 | 《Statistical Monitoring of Clinical Trials》第 2、5 章 | 带漂移的布朗运动、独立增量、信息分数；那本用 B 值，本书用 Z 统计量与信息水平 |
| R 基础 | 任意 R 入门 | 能写脚本、调用 `dnorm`/`pnorm`/`uniroot`，看懂 `data.frame` 即可 |

## 这本书是什么

《Group Sequential and Adaptive Methods for Clinical Trials》由 Christopher Jennison（英国巴斯大学数学科学系）与 Bruce W. Turnbull（美国康奈尔大学）合写，Chapman & Hall/CRC 2026 年出版第二版，属 *Chapman & Hall/CRC Biostatistics Series*。精装 ISBN 978-1-584-88847-5；DOI 10.1201/9781584888482。

全书 **649 个 PDF 页、624 个印刷页**，正文 **31 章**，印刷页 1–577；书末 References 印刷页 579–618、Index 印刷页 619–624，均不单独成讲。**本书没有编号附录**，第 31 章就是正文最后一章。印刷页 578 是空白页。

第二版前言把这一版的变化说得很清楚：

> “In this new edition, we have made many changes and updates throughout with much new material. As examples, we now include a full discussion of the role of binding and non-binding futility boundaries for decision making, and the chapter on Bayesian approaches to the design and analysis of clinical trials has been updated and expanded. In addition, there are eleven completely new chapters.”
>
> 在这一版中，我们做了大量修改与更新，增加了许多新材料。例如，我们现在完整讨论了约束性与非约束性无效边界在决策中的作用，贝叶斯设计与分析一章也做了更新和扩充。此外，有十一章是全新的。（第二版前言，印刷页 xix）

这 11 章覆盖最优设计、延迟观测、多重比较、样本量重评估、无缝 Ⅱ/Ⅲ 期、MAMS、富集设计与数值计算。**不要拿第一版《Group Sequential Methods with Applications to Clinical Trials》的章节记忆来套第二版**：第一版 2000 年出版，第二版扩充到 31 章，篇幅约为第一版的两倍。

### 全书地图

| 章 | 印刷页 | 页数 | 一句话 |
|---|---|---|---|
| 1 绪论 | <span class="nowrap">1–20</span> | 20 | 为什么要在试验中途看数据；三段历史；六类响应变量；第 1.5 节路线图 |
| 2 双侧检验：引言 | <span class="nowrap">21–45</span> | 25 | 固定样本检验；Pocock 与 O'Brien–Fleming；最大样本量；Wang–Tsiatis 与 Haybittle–Peto |
| 3 统一的表述与一般性计算 | <span class="nowrap">46–61</span> | 16 | 典型联合分布；Z、估计与得分统计量的互换；线性模型；Armitage 迭代积分 |
| 4 双侧检验：一般性应用 | <span class="nowrap">62–81</span> | 20 | 五步法；不等信息增量；二元数据、对数秩、成组序贯 t 检验；显著性水平进路 |
| 5 单侧检验 | <span class="nowrap">82–116</span> | 35 | 效能边界与无效边界；binding / non-binding；幂函数族；单侧 t；Whitehead 三角检验 |
| 6 原假设下可提前停止的双侧检验 | <span class="nowrap">117–131</span> | 15 | 内楔；双侧幂函数族；未知方差；Whitehead 双三角检验 |
| 7 等效性与非劣效性检验 | <span class="nowrap">132–147</span> | 16 | 非劣效的单侧检验；同时检验优效与非劣效；平均与个体生物等效性 |
| 8 信息监查：错误消耗进路 | <span class="nowrap">148–189</span> | 42 | 不可预测的信息序列；α 消耗函数；最大信息与最大时长；数据驱动查看；滋扰参数 |
| 9 序贯检验后的分析 | <span class="nowrap">190–208</span> | 19 | MLE 偏倚；偏差校正；P 值排序；置信区间；中位数无偏估计 |
| 10 重复置信区间 | <span class="nowrap">209–223</span> | 15 | 不依赖停止规则的区间与 P 值；由 RCI 导出的检验 |
| 11 随机截断 | <span class="nowrap">224–247</span> | 24 | 条件效能；预测效能；无参数进路；非约束性无效边界；生存案例 |
| 12 最优成组序贯检验 | <span class="nowrap">248–258</span> | 11 | 固定信息序列上的动态规划；优化信息水平；数据依赖组规模；效率基准 |
| 13 贝叶斯进路 | <span class="nowrap">259–273</span> | 15 | 先验；停止规则；Bayes 决策；校准 Bayes 与频率派有效设计 |
| 14 延迟观测下的成组序贯检验 | <span class="nowrap">274–284</span> | 11 | pipeline data；延迟响应检验；错误消耗版本；短期终点 |
| 15 成组序贯分布的一般理论 | <span class="nowrap">285–296</span> | 12 | 典型分布的来源；正态线性模型；未知方差 t；广义线性模型 |
| 16 二元数据 | <span class="nowrap">297–321</span> | 25 | 小样本精确计算；单个与两个 Bernoulli；优势比；分层 2×2；logistic；Poisson |
| 17 生存数据 | <span class="nowrap">322–339</span> | 18 | 对数秩与分层对数秩；Cox 模型；风险比的 RCI；口咽癌试验；治疗延迟 |
| 18 滋扰参数 | <span class="nowrap">340–357</span> | 18 | 内部预试验；样本量重估；盲态重估；成组序贯中的重估 |
| 19 多元终点 | <span class="nowrap">358–373</span> | 16 | Bonferroni；成组序贯 Hotelling；O'Brien 全局检验；共同主要终点 |
| 20 多重假设 | <span class="nowrap">374–400</span> | 27 | FWER；闭合检验；图方法；调整 P 值；FDR；主要终点停止后检验次要终点 |
| 21 多组多阶段试验 | <span class="nowrap">401–413</span> | 13 | 全局 χ² 与 F；趋势检验；成对比较；Dunnett 与带选择的成组序贯 Dunnett |
| 22 从 GSD 到 AD：灵活的样本量重评估 | <span class="nowrap">414–424</span> | 11 | Cui–Hung–Wang 例子；组合检验统计量；按外部与内部信息调整 |
| 23 自适应组合检验 | <span class="nowrap">425–452</span> | 28 | P 值组合；条件 I 类错误函数；多阶段组合检验；自适应试验后的推断 |
| 24 基于治疗效应期中估计的样本量重评估 | <span class="nowrap">453–471</span> | 19 | Burman–Sonesson 批评；双重检验；50% 规则；效率损失；promising zone |
| 25 检验多重假设的自适应试验 | <span class="nowrap">472–475</span> | 4 | 用自适应组合检验构造闭合检验程序 |
| 26 治疗选择与检验：无缝 Ⅱ/Ⅲ 期 | <span class="nowrap">476–497</span> | 22 | 闭合检验加组合检验；其他无缝设计；效率；试验后推断；Go/No-Go |
| 27 自适应 MAMS Ⅲ 期试验 | <span class="nowrap">498–515</span> | 18 | 期中加臂与减臂；功效与样本量；累积 MAMS；终止后推断 |
| 28 富集设计 | <span class="nowrap">516–540</span> | 25 | 按亚人群富集；CTP 加组合检验；中间终点；多个亚人群；贝叶斯分层 |
| 29 GATSBY 个案 | <span class="nowrap">541–550</span> | 10 | 生存终点的 CTP 与组合检验；设计考量；规划过程；模拟 |
| 30 应答自适应治疗分配 | <span class="nowrap">551–562</span> | 12 | 应答自适应随机化；多阶段设计；时间趋势；未知方差；完整例子 |
| 31 数值计算 | <span class="nowrap">563–577</span> | 15 | 基本计算；错误概率与样本量分布；消耗函数；停止后分析；最优检验与 MAMS |

章节长短悬殊：最短的第 25 章只有 4 页，最长的第 8 章 42 页、第 5 章 35 页、第 23 章 28 页。**第 3 章只有 16 页，却是全书地基**；教程会在第 03 讲把典型联合分布讲透，后面每讲都回来引用它。

### 这本书不是什么

- **不是方法目录。** 它不追求把每种边界都列一遍，而是反复问：这个方法依赖典型联合分布的哪条性质？它在什么条件下成立？
- **不是软件手册。** 第 31 章讲数值算法，第 1.6 节列了 `seqmon`、`gsDesign`、`rpact` 等 R 包，但全书的重心是「为什么这样算」，不是「点哪个按钮」。
- **不是监管指南。** 作者对 binding / non-binding 无效边界、对自适应设计的适用条件有明确立场；这些是作者观点，教程会逐处标注，不写成监管口吻。
- **不是第一版的修订版记忆。** 第二版新增 11 章，结构重排；按第二版的章序读。
- **不是贝叶斯专著。** 第 13 章把贝叶斯作为一条独立路线讲；全书的主线仍是频率派的错误率控制。

## 四条主线

作者在第 1.5 节自己给了路线图。原文是四条 bullet，值得逐条记住：

> “There are four main threads of development through this book.
> • Essentials of group sequential tests. These include: timing and number of interim analyses; issues of testing (Type I error, power and sample size) and estimation upon termination; handling unknown nuisance parameters such as response variance or baseline incidence rate; futility boundaries (binding or non-binding); accommodating unpredictable group sizes; allowing for delayed (“pipeline”) observations.
> • Application to a wide range of types of response distribution: normal, binary, time-to-event, Poisson, multivariate, etc.
> • Extensions beyond the basic two parallel group comparison paradigm. Multiple endpoints (primary, co-primary, secondary, etc.); multi-arm multi-stage (MAMS) trials; seamless Phase II/III designs.
> • Methods to enable mid-trial changes (adaptations) in the design based on unblinded interim results without compromising statistical validity. These changes could be prospectively planned or unplanned.”
>
> 本书有四条主线：成组序贯检验的基本要素；推广到多种响应分布；超出两组平行比较的扩展；在不破坏统计有效性的前提下做期中改设计。（第 1.5 节，印刷页 15）

四条线不是四个独立部分，而是交织的。教程的讲次按「先地基、再经典、再响应类型、再多重性、最后自适应」排列：

| 主线 | 主要章节 | 教程讲次 |
|---|---|---|
| 基本要素 | 2–14 | 02–14 |
| 响应分布 | 4、15–19、21、30 | 04、15–19、21、30 |
| 超出两组比较 | 19–21、26–28 | 19–21、26–28 |
| 期中改设计 | 22–30 | 22–30 |

**每读一讲，问自己：它落在哪条线上？它依赖典型联合分布的哪条性质？它在什么条件下失效？** 这三个问题能让 31 章不散。

## 一条地基：典型联合分布

这是全书唯一需要一开始就建立的地基。后面的边界、效能、停止后推断、重复置信区间、组合检验，都是它的推论。

### 信息水平与三个统计量

设试验最多做 $K$ 次分析，第 $k$ 次分析时对参数 $\theta$ 的估计记作 $\hat\theta^{(k)}$。定义**信息水平**（information level）

$$I_k=\frac{1}{\operatorname{Var}(\hat\theta^{(k)})},\qquad k=1,\ldots,K. \tag{0.1}$$

它衡量第 $k$ 次分析时估计的精度：$I_k$ 越大，$\hat\theta^{(k)}$ 越精确。**$I_k$ 不是样本量。** 在正态、方差已知的两组比较里，$I_k$ 与样本量成正比；在二元数据里它依赖 $p(1-p)$；在生存数据里它由事件数与风险集决定。第 16、17 章会专门处理。

三个统计量可以互相换算：

$$\hat\theta^{(k)}\sim N\!\left(\theta,\;I_k^{-1}\right),\qquad
Z_k=\hat\theta^{(k)}\sqrt{I_k},\qquad
S_k=Z_k\sqrt{I_k}=\hat\theta^{(k)}I_k. \tag{0.2}$$

- $\hat\theta^{(k)}$ 是参数估计；
- $Z_k$ 是标准化统计量，也叫 Wald 统计量；
- $S_k$ 是得分统计量（score statistic）。

在正态、方差已知、$n_k$ 个观测的简单情形，$\hat\theta^{(k)}=\bar X^{(k)}$，$I_k=n_k/\sigma^2$，$Z_k=(\bar X^{(k)}-\theta_0)\sqrt{n_k}/\sigma$，$S_k=Z_k\sqrt{I_k}$。第 3 章会证明，这一套在平行组、单样本、配对、交叉、线性模型里都成立；第 15 章把它推到一般参数模型与广义线性模型；第 17 章说明生存数据的对数秩统计量也近似服从同一结构。

### 典型联合分布

**定义（典型联合分布，canonical joint distribution）**：若 $(Z_1,\ldots,Z_K)$ 满足

1. $(Z_1,\ldots,Z_K)$ 服从多元正态；
2. $\mathrm{E}(Z_k)=\theta\sqrt{I_k}$，$k=1,\ldots,K$；
3. $\mathrm{Cov}(Z_{k_1},Z_{k_2})=\sqrt{I_{k_1}/I_{k_2}}$，$1\le k_1\le k_2\le K$，

则称 $\{Z_1,\ldots,Z_K\}$ 具有信息水平 $\{I_1,\ldots,I_K\}$ 下的典型联合分布（原书式 3.1，印刷页 46）。

等价地，三个序列的联合分布可以写成（原书式 3.2）：

$$\hat\theta^{(k)}\sim N(\theta,I_k^{-1}),\quad
\mathrm{Cov}(\hat\theta^{(k_1)},\hat\theta^{(k_2)})=I_{k_2}^{-1}; \tag{0.3}$$

$$Z_k\sim N(\theta\sqrt{I_k},1),\quad
\mathrm{Cov}(Z_{k_1},Z_{k_2})=\sqrt{I_{k_1}/I_{k_2}}; \tag{0.4}$$

$$S_k\sim N(\theta I_k,I_k),\quad
\mathrm{Cov}(S_{k_1},S_{k_2})=I_{k_1}. \tag{0.5}$$

**这三行是全书最值钱的三行。** 它们说明：不管结局是连续、二元还是生存，只要信息水平定义对了，反复计算的检验统计量就有同一个联合分布。边界只需要在 $(t,Z)$ 平面上画；不需要为每种结局重新造一套理论。

### 信息分数与 B 尺度

定义**信息分数**（information fraction）

$$t_k=\frac{I_k}{I_K},\qquad 0<t_1<\cdots<t_K=1. \tag{0.6}$$

它衡量「已经积累了试验的多少信息」。在等组、等距查看的简单情形，$t_k=k/K$；在生存试验里，$t_k$ 不等于入组比例，也不等于事件比例——它由信息水平决定。

在 B 尺度上定义

$$B(t_k)=\frac{S_k}{\sqrt{I_K}}=\sqrt{t_k}\,Z_k. \tag{0.7}$$

则 $B(t)\sim N(dt,t)$，其中 $d=\theta\sqrt{I_K}=\mathrm{E}(Z_K)$ 是末次分析的漂移；并且增量独立：

$$B(t_1),\;B(t_2)-B(t_1),\;\ldots,\;B(t_K)-B(t_{K-1})$$

相互独立，第 $k$ 个增量的方差是 $t_k-t_{k-1}$。等价地，

$$\operatorname{corr}\{Z(s),Z(t)\}=\sqrt{\frac{s}{t}},\qquad s<t. \tag{0.8}$$

**B 尺度是布朗运动表示，Z 尺度是本书的主表示。** 原书主要用 $Z_k$ 与 $I_k$ 定义检验，因为应用工作里 Z 统计量更常见；B 尺度在解释独立增量、写 Armitage 迭代积分与做条件效能时更方便。两者可以互换，但**不要把 B 值当 z 分数直接查正态表**：在 $t<1$ 时 $B(t)=\sqrt{t}Z(t)$，数值不同。

### 相关结构意味着什么

以 $K=5$、等距查看为例，$t_k=k/5$。由式 (0.8)：

| 相关 | 数值 |
|---|---|
| $\operatorname{corr}(Z_1,Z_5)$ | 0.447 |
| $\operatorname{corr}(Z_2,Z_5)$ | 0.632 |
| $\operatorname{corr}(Z_3,Z_5)$ | 0.775 |
| $\operatorname{corr}(Z_4,Z_5)$ | 0.894 |

这些数字由 `code/chapter-00.R` 实跑得到。它们说明：**期中与末次的分析结果高度相关，不能当成五次独立检验。** 第一次与末次的相关是 $1/\sqrt{5}=0.447$；相邻两次的相关更高。正因为相关，边界才能在不损失太多效能的前提下把总 I 类错误压回 $\alpha$；也正因为相关，停止后的 p 值与置信区间不能按固定样本公式算（第 9 章）。

### 地基的适用条件与失效情形

典型联合分布不是无条件成立的。用它之前，至少要检查三件事：

1. **信息水平不能依赖已看到的 $Z$ 值。** 如果样本量或查看时机是根据期中疗效数据临时决定的，$I_k$ 就成了随机变量，式 (3.1) 的条件分布不再成立。第 8.5 节讲数据驱动查看的陷阱，第 22–23 章讲自适应设计如何用组合检验修补。
2. **式 (3.1) 是「没有停止规则」时的边际分布。** 一旦试验可能提前停止，实际观察到的 $Z_k$ 是在「继续到第 $k$ 次」的条件下产生的；停止规则改变了样本空间。第 9 章专讲停止后的推断，第 31 章讲计算方法。
3. **渐近近似需要第一组足够大。** 第 3.4 节与第 15 章的一般理论都是大样本结果；第 16 章对二元数据给精确计算，第 17 章说明生存数据的对数秩统计量在比例风险下近似成立。

**把这三条记住，后面每讲都会回来问：这个方法的有效性依赖哪一条？**

### 与《Statistical Monitoring of Clinical Trials》的关系

那本书用 $B(t)=\sqrt{t}Z(t)$ 与信息分数讲布朗运动，本书用 $Z_k$ 与信息水平讲典型联合分布。数学同源，记号不同：

| | Statistical Monitoring（2006） | 本书（2026） |
|---|---|---|
| 主统计量 | B 值 $B(t)$ | Z 统计量 $Z_k$ |
| 时间尺度 | 信息分数 $t=I_n/I_N$ | 信息水平 $I_k$，信息分数 $t_k=I_k/I_K$ |
| 联合结构 | 布朗运动、独立增量 | 多元正态、协方差 $\sqrt{I_{k_1}/I_{k_2}}$ |
| 典型用途 | 边界、条件效能、监测 | 边界、效能、停止后推断、自适应组合检验 |

**不要把两套记号混着写。** 教程在跨书引用时会重复定义；本书内部一律用 $Z_k$ 与 $I_k$，B 尺度只在需要独立增量时出现。

## 三条学习路径

### 路径 A：完整路径（推荐）

按原书顺序：**00 → 01 → 02 → … → 31**。

这条路径的节奏是：先看历史与问题（第 1 章），再在理想情形里认识 Pocock 与 OBF（第 2 章），然后建典型联合分布（第 3 章），用五步法推广到其他响应（第 4 章），处理单侧与无效边界（第 5–7 章），进入错误消耗与停止后推断（第 8–11 章），最后读最优设计、贝叶斯、延迟观测与一般理论（第 12–15 章），再进入响应类型、多重性与自适应设计（第 16–30 章），以数值计算收束（第 31 章）。

**第 3 章是枢纽。** 16 页里有三条逻辑链：典型联合分布的定义（3.1）→ 三个统计量的互换与例子（3.2–3.4）→ Armitage 迭代积分（3.5）。第 03 讲会按这三条链拆学习单元。

### 路径 B：实务最小路径（约四到六周）

目标：能在方案讨论里写出一个站得住的成组序贯方案，并解释它控制了什么、代价是什么。

**00 → 01 → 02 → 03（3.1–3.2）→ 04（4.1–4.2）→ 05（5.1–5.3）→ 08 → 09（9.3–9.5）→ 10 → 22 → 23 → 24**。

这条路径覆盖：监测的动机与历史（01）、Pocock/OBF 与最大样本量（02）、典型联合分布（03）、五步法与不等信息（04）、单侧检验与 binding/non-binding（05）、错误消耗与信息监查（08）、停止后推断（09）、重复置信区间（10）、从 GSD 到 AD（22）、组合检验（23）、样本量重评估（24）。**这几块是方案、DSMB 会议与监管沟通里最常出现的组合。**

### 路径 C：方法学深入

目标：理解「为什么能控制错误率」，而不只是会套公式。

**00 → 03 → 15 → 02 → 05 → 08 → 09 → 12 → 23 → 31**。

先读透第 3 章的典型联合分布，再读第 15 章的一般理论（正态线性模型、未知方差 t、广义线性模型），然后回头看第 2 章的边界、第 5 章的单侧检验、第 8 章的错误消耗、第 9 章的停止后推断、第 12 章的最优设计、第 23 章的组合检验，最后用第 31 章的数值计算把每一步落地。第 6、7、10、11、13、14 章可以第二遍再读。

### 按工作场景查阅

| 你手头的问题 | 先读 |
|---|---|
| 方案要写期中分析计划：看几次、边界怎么定 | 第 2 章；第 5 章 5.1–5.3；第 8 章 |
| DSMB 问「现在停不停」：无效性怎么算 | 第 5 章；第 10、11 章 |
| 试验被提前停了，p 值与置信区间怎么写 | 第 9、10 章 |
| 生存试验：事件数够了，信息水平怎么算 | 第 17 章 |
| 二元数据、小样本、精确检验 | 第 16 章 |
| 方差或基线率估错了，能不能期中重估 | 第 18、22、24 章 |
| 多个主要终点、多个次要终点 | 第 19、20 章 |
| 多臂试验、期中减臂 | 第 21、27 章 |
| 无缝 Ⅱ/Ⅲ 期、期中选治疗 | 第 26 章 |
| 富集设计、亚人群选择 | 第 28 章 |
| 自适应设计的理论核心 | 第 23 章 |
| 表和图是怎么算出来的 | 第 31 章 |

## 每讲的结构

每一讲遵循同一骨架：

| 部分 | 内容 | 用法 |
|---|---|---|
| **学习目标** | 学完能做什么，动词开头、可检验 | 先读，带着问题往下看 |
| **先修检查** | 需要的前置概念，注明在第几讲 | 有不懂的先补，不硬读 |
| **按节讲解** | 对应原书各节，讲清「为什么」 | 主体，配合原书阅读 |
| **交互演示** | 可操作的图，先预测再动手 | 建立不动手就得不到的直觉 |
| **案例** | 用原书示例或明确标注的教学构造走一遍 | 跟着算 |
| **练习** | 8–10 题，答案折叠 | 先独立作答，再展开 |
| **英汉术语** | 中英对照 | 读英文文献、写方案时查 |
| **易错点** | 每条说清错在哪、为什么错 | 复习时优先看 |
| **原书问题记录** | 发现的印刷错误、内部不一致 | 如实记录，不替原书修正 |
| **复习清单** | 20–25 条自检问题 | 能全部回答才算掌握 |

## 交互图怎么用

这套教程的交互图不是装饰，每一个都对应一个**需要动手才能建立直觉**的概念。用法固定三步：

1. **先预测**：看到图和控件，先想「如果我把这个参数调大，结果会往哪走」。
2. **再操作**：拖动滑块或切换选项，观察变化。
3. **后解释**：用文字说出为什么。说不出来，回去读对应的讲解。

本书的图会反复出现在三个地方：

- **边界形状**（第 2、5、8 章）：看多少次、边界画在哪、总 I 类错误怎么被压回 $\alpha$；
- **停止后推断的偏差**（第 9、10 章）：naive p 值与 naive 置信区间为什么系统性偏低或偏窄；
- **自适应设计的代价**（第 23、24、26–28 章）：期中改设计保住了 I 类错误，但效率、估计与解释要付什么代价。

**这些图要观察的不是曲线形状，是「联合分布与停止规则如何改变决策」这件事。**

### 图 0.1　Pocock 与 O'Brien–Fleming：边界画在哪

```html
<div class="viz" data-viz id="viz-00-boundaries">
  <div class="viz-head">
    <p class="viz-title">图 0.1　Pocock 与 O'Brien–Fleming：边界画在哪</p>
    <p class="viz-sub">K 次等距查看，双侧 α。灰虚线是「每次都拿 |Z| 与 z₁₋α/₂ 比」的 naive 边界；蓝线是 Pocock 常数边界；橙线是 O'Brien–Fleming 的 c_k = C/√t_k。曲线由首次越界概率的递推积分实时计算；<strong>原书图 3.1 的教学重绘，非原书图片</strong>。</p>
  </div>
  <div class="viz-body">
    <div class="viz-controls">
      <div class="ctl">
        <label for="v0-k">查看次数 K <output id="v0-k-out">5</output></label>
        <input type="range" id="v0-k" min="2" max="10" step="1" value="5">
      </div>
      <div class="ctl">
        <label for="v0-alpha">目标 α <output id="v0-alpha-out">0.050</output></label>
        <input type="range" id="v0-alpha" min="0.01" max="0.10" step="0.005" value="0.05">
      </div>
    </div>
    <p class="viz-scroll-hint">窄屏可左右滑动查看完整图</p>
    <div id="v0-fig" class="chart-scroll"></div>
    <div class="viz-readout prose" id="v0-readout"></div>
    <div class="viz-legend">
      <span class="item"><span class="swatch" style="background:var(--ink-3)"></span>naive：每次 ±z₁₋α/₂</span>
      <span class="item"><span class="swatch" style="background:var(--series-1)"></span>Pocock：常数 c</span>
      <span class="item"><span class="swatch" style="background:var(--series-2)"></span>O'Brien–Fleming：C/√t</span>
    </div>
  </div>
</div>
<script>
(function () {
  function init() {
    var host = document.getElementById("v0-fig");
    if (!host || !window.Sequential) return;
    var S = window.Sequential;
    var kEl = document.getElementById("v0-k");
    var aEl = document.getElementById("v0-alpha");
    var kOut = document.getElementById("v0-k-out");
    var aOut = document.getElementById("v0-alpha-out");
    var read = document.getElementById("v0-readout");

    function draw() {
      var K = +kEl.value, alpha = +aEl.value;
      kOut.textContent = K;
      aOut.textContent = alpha.toFixed(3);
      var t = S.equalTimes(K);
      var pc = S.pocockBoundary(K, alpha, t);
      var ob = S.obfBoundary(K, alpha, t);
      var naive = S.naiveError(K, alpha, t);
      var cNaive = S.qnorm(1 - alpha / 2);

      var poc = t.map(function (tt) { return [tt, pc]; });
      var obf = t.map(function (tt, i) { return [tt, ob.bounds[i]]; });
      var naiveLine = t.map(function (tt) { return [tt, cNaive]; });
      var ymax = Math.max(5.2, ob.bounds[0] * 1.08, pc * 1.08);

      var chart = new S.Chart(host, {
        height: 370,
        margin: { top: 16, right: 22, bottom: 60, left: 94 },
        xLabel: "信息分数 t = I_k / I_K",
        yLabel: "Z 边界 c_k",
        xDomain: [0, 1],
        yDomain: [0, ymax],
        xTicks: 5,
        yTicks: 5,
        xFormat: function (v) { return v.toFixed(1); },
        yFormat: function (v) { return v.toFixed(1); },
      });
      chart.setScales([0, 1], [0, ymax]).axes();
      chart.line(naiveLine, { color: "var(--ink-3)", width: 1.8, dash: "5 4" });
      chart.line(poc, { color: "var(--series-1)", width: 2.6 });
      chart.line(obf, { color: "var(--series-2)", width: 2.6 });
      chart.dots(t.map(function (tt) { return [tt, pc]; }), { color: "var(--series-1)", r: 4 });
      chart.dots(t.map(function (tt, i) { return [tt, ob.bounds[i]]; }), { color: "var(--series-2)", r: 4 });
      chart.label(0.04, pc + 0.18, "Pocock", { color: "var(--series-1)", anchor: "start" });
      chart.label(0.04, ob.bounds[0] - 0.28, "OBF", { color: "var(--series-2)", anchor: "start" });

      var msg = "K = <b>" + K + "</b>、α = <b>" + alpha.toFixed(3) + "</b>：";
      msg += "若每次都拿 |Z| 与 <b>" + cNaive.toFixed(3) + "</b> 比，总 I 类错误 = <b>" + naive.toFixed(4) + "</b>，是名义水平的 <b>" + (naive / alpha).toFixed(2) + " 倍</b>。";
      msg += "<br>Pocock 把每次边界统一取 <b>c = " + pc.toFixed(3) + "</b>，总错误率正好 <b>" + alpha.toFixed(4) + "</b>。";
      msg += "<br>OBF 取 <b>c_k = " + ob.C.toFixed(3) + " / √t_k</b>：首次 <b>" + ob.bounds[0].toFixed(3) + "</b>，末次 <b>" + ob.bounds[K - 1].toFixed(3) + "</b>，总错误率也是 <b>" + alpha.toFixed(4) + "</b>。";
      msg += "<br>两者的区别不是「谁更严」，而是<strong>错误率预算怎么花</strong>：Pocock 早期松、后期紧，最大样本量更大；OBF 早期严、末次接近固定样本检验，早期停止更难但最大样本量更小。";
      read.innerHTML = msg;
    }

    kEl.addEventListener("input", draw);
    aEl.addEventListener("input", draw);
    document.getElementById("viz-00-boundaries").__redraw = draw;
    draw();
  }
  (window.__viz = window.__viz || []).push(init);
})();
</script>
```

**这张图要看三件事**：

1. **灰虚线离开 α 的速度。** 默认 $\alpha=0.05$ 时，$K=2$ 的 naive 总错误率是 $0.0831$，$K=3$ 是 $0.1073$，$K=5$ 是 $0.1417$，$K=10$ 是 $0.1934$，$K=20$ 是 $0.2479$。**反复查看不是「稍微松一点」，而是把「至少一次假阳性」的概率推到四分之一。**
2. **Pocock 是一条水平线。** 它把每次的边界统一取 $c$，$K=5$ 时 $c=2.4132$。水平线意味着早期与后期的名义水平相同；代价是最大样本量更大、末次边界仍然很高。原书第 2 章那个五组观测的例子（印刷页 32–33）里，固定样本需要 170 例，Pocock 的最大样本量是 210（+23.5%），O'Brien–Fleming 是 180（+5.9%）。
3. **OBF 是一条下降曲线。** 它取 $c_k=C/\sqrt{t_k}$，$K=5$ 时 $C=2.0401$，首次 $4.5617$、末次 $2.0401$。早期极严（很难因为早期噪声停试验），末次接近固定样本的 1.96；代价是早期停止的机会更少，但最大样本量更接近固定样本设计。

**两者的总 I 类错误都精确等于 α**（递推值 0.05000000；`mvtnorm` 交叉核对 0.04999969 与 0.04999946，差约 $3\times10^{-7}$ 与 $5\times10^{-7}$）。它们不是「谁更正确」，而是同一预算下的两种花法。第 2 章会给出完整的样本量计算与效能比较；第 5 章会把这条思路推到单侧检验与无效边界；第 8 章会用消耗函数把「花法」变成连续函数。

> **注意**：这张图只处理「双侧、等距查看、对称边界」。真实的监测方案还有不等距查看、非对称上下边界、生存试验的信息水平问题；第 5–8 章会逐一处理。

## 关于公式与记号

公式用 LaTeX 写在行内与行间的美元定界符里，由 KaTeX 在浏览器离线渲染。编号尽量沿用原书（如式 3.1、式 3.2），方便对照。

本书的记号比一般成组序贯教材更集中，先把核心符号定下来：

| 记号 | 名称 | 含义 | 第一次出现 |
|---|---|---|---|
| $\theta$ | 感兴趣的参数 | 治疗效应、均值差、对数风险比等 | 3.1 |
| $\hat\theta^{(k)}$ | 第 $k$ 次分析的估计 | 参数的最大似然估计 | 3.1 |
| $I_k$ | 信息水平 | $1/\operatorname{Var}(\hat\theta^{(k)})$ | 3.1 |
| $t_k$ | 信息分数 | $I_k/I_K$，已积累的信息比例 | 3.1 |
| $Z_k$ | 标准化 / Wald 统计量 | $\hat\theta^{(k)}\sqrt{I_k}$ | 3.1 |
| $S_k$ | 得分统计量 | $Z_k\sqrt{I_k}=\hat\theta^{(k)}I_k$ | 3.1 |
| $d$ | 漂移 | $\theta\sqrt{I_K}=\mathrm{E}(Z_K)$ | 3.1 |
| $B(t)$ | B 值 | $S_k/\sqrt{I_K}=\sqrt{t}Z(t)$ | 3.1 |
| $\alpha,\beta$ | I / II 类错误 | 双侧检验常用 $\alpha=0.05$；单侧常用 $0.025$ | 2.1 |
| $K$ | 分析次数 | 最多查看几次 | 2.1 |

**译本用「信息量」译 information，用「典范联合分布」译 canonical joint distribution。** 教程统一用「信息水平」与「典型联合分布」，并在首次出现时给出英文；读译本时知道是同一个东西即可。

另一个容易混的地方：$I_k$ 与样本量不是一回事。$I_k=1/\operatorname{Var}(\hat\theta^{(k)})$ 是估计的精度；在正态、方差已知的简单情形它与 $n_k$ 成正比，但在二元、生存、协变量调整的情形里不能互换。第 16、17 章会专门算。

另一个容易混的地方：$Z_k$ 与 $B(t_k)$ 不是同一个量。$B(t_k)=\sqrt{t_k}Z_k$；在 $t_k<1$ 时两者数值不同。**用 Z 设边界，用 B 看独立增量**；不要拿 B 值直接查正态表。

## 关于代码

原书没有受试者级数据，也没有统一的配套软件；第 1.6 节给出作者 R 程序网址与若干 R 包（`seqmon`、`gsDesign`、`rpact`），但教程必须离线可读，不把网络依赖写进讲义。教程的处理原则：

- **只用 R**，不依赖商业软件；East、Addplan、SAS SEQDESIGN/SEQTEST 只作对照，不要求安装。
- **每一讲配 R 复算脚本**，放在 `code/chapter-NN.R`，用来把该讲的例子跑成数字。
- **交互图在浏览器内用 JavaScript 实时计算**，计算库是 `assets/sequential.js`；关键函数用 node 冒烟测试，并与 R 对照。
- **凡依赖未安装包的，要么装、要么手写实现并注明。** 本机 R 4.6.0 的安装情况见 `README.md` 的「环境」一节。
- **绝不伪造输出。** 讲义里写的每个数字，要么来自实际运行，要么明确标注为书中报告值。
- 原书没有受试者级数据，**所有模拟数据都标「教学构造」**，并写清生成参数。

与本书相关、当前**没装**的包：`gsDesign`（第 2、4、5、8、12 章）、`rpact`（第 8、9、10、22–28 章）、`seqmon`（第 8、9、31 章）、`ldbounds`（第 8 章）、`coin`（第 16、17 章）。已装 `mvtnorm`、`survival`、`ggplot2`、`dplyr`、`knitr`。**装不上就手写**：首次越界概率的递推、常数边界搜索、OBF 边界、消耗函数边界、置换分布都不长，手写反而更容易看清每一步。

## 学习产出与进度

建议每讲学完后写一份简短笔记：

1. 这一讲解决的**设计或推断问题**是什么（看几次？停不停？停了怎么推断？能不能改设计？）；
2. 它依赖典型联合分布的**哪一条性质**（多元正态、均值结构、协方差结构、独立增量）；
3. 它的**代价与失效条件**（效能损失、样本量、近似误差、信息水平是否依赖数据）；
4. 练习题中**做错**的题及原因。

第 2、3 点是本书特有的——**它是一本围绕一个联合分布展开的专著，读完后要能说出「这个方法在地基的哪个位置、什么时候地基本身不成立」**。

进度状态分五档：

| 状态 | 含义 |
|---|---|
| `not_started` | 未开始 |
| `material_ready` | 资料已就绪，尚未学习 |
| `in_progress` | 学习中 |
| `review_needed` | 需要复习 |
| `mastered` | 已掌握（有作答或应用证据） |

**生成资料本身不代表掌握。** 只有你实际作答、应用或讨论之后，状态才会从 `material_ready` 往上走。

## 建议的学习节奏

全书 31 章，按每讲 3–6 小时（含练习）估算，完整学习约需 **100–160 小时**。

- **每周 1 讲**：约 7–8 个月，适合工作之余系统学习；
- **每周 2 讲**：约 4 个月，适合有项目驱动时；
- **只读路径 B（十三讲左右）**：约 40–55 小时，四到六周可以读完。

页数不等于难度。第 3 章只有 16 页，却是全书地基，建议分两次读；第 5 章 35 页、第 8 章 42 页、第 23 章 28 页方法分支多，建议先读主线，再回头看细节；第 31 章 15 页计算密集，建议配合 R 脚本逐段复算。

## 这套教程是怎么做出来的

为了让内容可核查，说明制作流程：

1. **章节映射**：中文译本有 47 个 HTML 文件，但**只有 31 章正文**。`chapter01.html`–`chapter11.html` 是封面、半扉页、丛书页、扉页、版权页、题献、目录、两版前言、术语表、作者介绍（PDF 1–25）；`chapter12.html`–`chapter42.html` 是第 1–31 章；`chapter43.html`–`chapter44.html` 是 References；`chapter45.html`–`chapter47.html` 是 Index。**HTML 文件编号不是章号：`chapter12.html` 才是第 1 章。**
2. **页码核对**：用 PyMuPDF 逐页提取 PDF 文本，核对每章首页的章号与标题；31 个章首锚点全部满足 offset = 25。另核对正文末页印刷 577（PDF 602）、空白页印刷 578（PDF 603）、References 首页印刷 579（PDF 604）、Index 首页印刷 619（PDF 644）。
3. **中英对照**：以中文译本为底本，遇歧义回查英文原文；公式、表格、图注回查 PDF。
4. **数值核对**：原书给出的例子逐位复算；原书没有数据的论证，构造教学数据并标注。
5. **代码**：R 脚本实际运行，输出原样贴；交互图在浏览器内用 JavaScript 实时计算，并用可手算的小例子与 R 对照。

### 页码偏移：全书 +25

**PDF 物理页 = 印刷页 + 25。全书没有章界跳变。** 抽样锚点：

| 内容 | 印刷页 | PDF 页 |
|---|---|---|
| 第 1 章首页 | 1 | 26 |
| 第 5 章首页 | 82 | 107 |
| 第 8 章首页 | 148 | 173 |
| 第 20 章首页 | 374 | 399 |
| 第 31 章首页 | 563 | 588 |
| 正文末页 | 577 | 602 |
| References 首页 | 579 | 604 |
| Index 首页 | 619 | 644 |

完整 31 个锚点与核对方法见 `progress.json` 的 `page_offset`。

**注意**：每章 PDF 首页最上方有一个很大的章号（1、2、3…），章首页又常常没有页脚。朴素地取「页首第一个数字」会把它当印刷页，算出 +51、+74 之类的假偏移。**必须看页脚或运行页眉的页码**；章首页没有页脚时，用相邻页减 25 推算。第 31 章正文到印刷 577 结束，印刷 578 是空白页；不要把它算进正文。

### 已核实的译本问题

译本每个文件顶部标注的「原书第 A–B 页」以及标题后缀 `p.N` 都是 **PDF 物理页，不是印刷页**。例如 `chapter12.html` 标「原书第 26–45 页」，而第 1 章的印刷页是 1–20；`chapter42.html` 标「原书第 588–599 页」，而第 31 章的印刷页是 563–577。教程一律用印刷页；这条已记入 `README.md` 的「原书问题记录」。

### 译本覆盖缺口

文件头的「已译 n/n」只统计 HTML 里已有的块，**不代表覆盖整章**。逐文件核对发现三章不完整：

| 原书章 | 译本文件 | 译本头标 PDF 页 | 实际章 PDF 页 | 缺的印刷页 | 缺的内容 |
|---|---|---|---|---|---|
| 4 | `chapter15.html` | 87–101 | 87–106 | 77–81 | §4.6.2 成组序贯 t 检验的实例（两治疗比较、协变量调整） |
| 5 | `chapter16.html` | 107–136 | 107–141 | 112–116 | Whitehead 三角检验的后半段（含表 5.14–5.15 与讨论） |
| 31 | `chapter42.html` | 588–599 | 588–602 | 576–577 | §31.6.2 其他响应分布与本章收尾（译文实际到 PDF 600，即印刷 575） |

**这三讲写讲义时必须打开英文 PDF 补读；不要把「已译 n/n」当作整章完整。**

### 已知的原书问题

本讲没有发现正文的印刷错误。已记录的是译本元信息与覆盖缺口（见上）。另有一处年份差异：版权页写「First edition published by CRC Press 2000」，第二版前言则说第一版「publication ... in 1999」；引用第一版时以版权页 2000 为准，前言署 1999 年 7 月可以解释为写作时间。这条只作版本记录，不影响正文。

正文中的印刷错误、表格不一致、公式编号问题从第 01 讲开始逐条积累。

## 练习

<div class="exercise">
<div class="ex-num">练习 0.1　典型联合分布</div>
<p>设 $K=3$，信息水平 $I_1=50$、$I_2=100$、$I_3=200$，参数 $\theta=0.2$。写出 $(Z_1,Z_2,Z_3)$ 的均值向量与协方差矩阵，并说明为什么对角线都是 1。</p>
<details><summary>展开答案</summary>
<div>
<p>均值：$\mathrm{E}(Z_k)=\theta\sqrt{I_k}$，所以 $0.2\sqrt{50}=1.414$、$0.2\sqrt{100}=2.000$、$0.2\sqrt{200}=2.828$。协方差：$\mathrm{Cov}(Z_{k_1},Z_{k_2})=\sqrt{I_{k_1}/I_{k_2}}$（$k_1\le k_2$），所以</p>
<p>$\mathrm{Cov}(Z_1,Z_2)=\sqrt{50/100}=0.7071$，$\mathrm{Cov}(Z_1,Z_3)=\sqrt{50/200}=0.5000$，$\mathrm{Cov}(Z_2,Z_3)=\sqrt{100/200}=0.7071$。对角线 $\mathrm{Var}(Z_k)=1$，因为 $Z_k$ 是标准化统计量，定义时已经除以了自己的标准误。相关矩阵与协方差矩阵相同（对角线为 1）。</p>
</div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 0.2　信息水平与样本量</div>
<p>两项试验都计划入组 400 例。A 是正态终点、方差已知；B 是二元终点、对照组成功率约 0.2、试验组约 0.3。能不能说两项试验的「信息水平一样大」？还需要什么才能比较？</p>
<details><summary>展开答案</summary>
<div>
<p>不能。信息水平是 $I=1/\operatorname{Var}(\hat\theta)$，不是样本量。A 的信息水平是 $n/\sigma^2$（单样本）或 $(\sigma_A^2/n_A+\sigma_B^2/n_B)^{-1}$（两组）；B 的信息水平依赖 $p_A(1-p_A)$ 与 $p_B(1-p_B)$，同样的 400 例在 $p$ 接近 0 或 1 时信息更少。要比较，必须写出具体的估计量与方差公式，把设计、分配比例与响应率都代进去。生存终点还要看事件数与风险集，不能只看入组数。第 16、17 章会给出这些公式。</p>
</div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 0.3　相关结构</div>
<p>$K=4$、等距查看，$t_k=k/4$。计算 $\operatorname{corr}(Z_1,Z_4)$、$\operatorname{corr}(Z_2,Z_4)$、$\operatorname{corr}(Z_3,Z_4)$，并解释这三个数为什么递增。</p>
<details><summary>展开答案</summary>
<div>
<p>由 $\operatorname{corr}(Z_{k_1},Z_{k_2})=\sqrt{t_{k_1}/t_{k_2}}$：$\sqrt{1/4}=0.5000$、$\sqrt{2/4}=0.7071$、$\sqrt{3/4}=0.8660$。越靠近末次的分析，与末次共享的观测越多，相关越高；第一次与末次只共享四分之一的试验信息，所以相关最低。这正是「不能把四次查看当独立检验」的定量表述。</p>
</div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 0.4　naive 边界的代价</div>
<p>同事说：「我们只做 5 次期中分析，每次都按双侧 5% 的 1.96 判断，应该没问题。」用本讲的数字说明这句话错在哪，并给出一个改正方案。</p>
<details><summary>展开答案</summary>
<div>
<p>$K=5$、$\alpha=0.05$ 时，每次都用 1.96 的实际总 I 类错误是 0.1417，是名义 5% 的 2.83 倍；换句话说，试验有约 14% 的概率在 $H_0$ 为真时至少一次越过 1.96。改正方案：预先指定一个控制总 $\alpha$ 的边界族，例如 Pocock 常数边界 $c=2.4132$，或 OBF 边界 $c_k=2.0401/\sqrt{t_k}$（首次 4.5617、末次 2.0401）；两者都把总错误率校准到 0.05。选哪一种取决于你更看重早期停止还是最大样本量。</p>
</div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 0.5　Pocock 与 OBF 的取舍</div>
<p>$K=5$、$\alpha=0.05$：Pocock 常数 2.4132，OBF 的 $C=2.0401$、首次边界 4.5617。哪一种设计更容易在早期停止？哪一种的最大样本量更小？为什么？</p>
<details><summary>展开答案</summary>
<div>
<p>Pocock 更容易在早期停止：第一次的边界是 2.4132，明显低于 OBF 的 4.5617。OBF 的最大样本量更小、最终效能更接近固定样本检验：它的末次边界 2.0401 接近 1.96，早期又极严，所以不需要像 Pocock 那样把最大样本量放得那么大。代价是 OBF 早期几乎不可能因疗效停止。两者都在总 $\alpha=0.05$ 的约束下，区别是「预算花在早期还是后期」。</p>
</div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 0.6　停止规则与样本空间</div>
<p>为什么试验提前停止后，不能直接用固定样本的公式算 95% 置信区间？请用「样本空间」这个词解释。</p>
<details><summary>展开答案</summary>
<div>
<p>固定样本公式假设我们总是观察到计划的最大样本量，置信区间的覆盖率由这个样本空间上的抽样分布保证。提前停止后，实际观察到的样本量本身是随机的，而且与已看到的 $Z$ 值有关：只有 $|Z_k|$ 没有越过边界时，试验才会继续到第 $k+1$ 次。也就是说，停止规则删掉了样本空间的一部分，剩下的 $Z_k$ 是条件分布，不是边际分布。直接用边际公式算区间，覆盖率会低于 95%。第 9 章用子密度递推与阶段式排序处理；第 10 章的重复置信区间则构造不依赖停止规则的区间。</p>
</div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 0.7　信息水平依赖数据</div>
<p>方案原定在 50%、75%、100% 的事件数时查看。第一次期中后，因为 $Z_1$ 很漂亮，申办方想临时增加一次 60% 的查看。这会破坏什么？如果一定要加，应该用什么方法？</p>
<details><summary>展开答案</summary>
<div>
<p>这会破坏「信息水平 $I_k$ 不依赖已看到的 $Z$ 值」这一条件。增加查看的时机是由 $Z_1$ 触发的，$I_2$ 成了随机变量；典型联合分布 (3.1) 是在给定信息序列下的分布，条件一旦被数据驱动，错误率计算就不再成立，总 I 类错误会膨胀。若确实需要灵活的查看时机，应预先用错误消耗函数（第 8 章）或自适应组合检验（第 22–23 章）来定义规则，使无论何时查看都能控制 $\alpha$；不能事后临时加看。</p>
</div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 0.8　页码换算</div>
<p>译本 `chapter19.html` 标「原书第 173–214 页」。这是第几章？印刷页是多少？如果我要查第 8 章第 8.3 节（印刷页 163），应该翻 PDF 的第几页？</p>
<details><summary>展开答案</summary>
<div>
<p>`chapter19.html` 是第 8 章；它标的 173–214 是 PDF 物理页，对应印刷页 148–189（减 25）。第 8.3 节印刷页 163 对应 PDF 第 188 页（163+25）。注意章首页最上方的大号「8」是章号，不是页码；要看页脚或运行页眉。</p>
</div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 0.9　译本缺口</div>
<p>你准备写第 05 讲（第 5 章）。译本 `chapter16.html` 标「原书第 107–136 页」，文件头写「已译 n/n」。能不能只依据译本写完整讲？还缺什么？</p>
<details><summary>展开答案</summary>
<div>
<p>不能。第 5 章的实际范围是 PDF 107–141（印刷 82–116），译本只到 PDF 136（印刷 111），缺印刷页 112–116：Whitehead 三角检验的后半段，含表 5.14–5.15 与讨论。文件头的「已译 n/n」只统计 HTML 里已有的块，不代表覆盖整章。写第 05 讲前必须打开英文 PDF 补读这 5 页；同理，第 04 讲缺印刷页 77–81，第 31 讲缺 576–577。</p>
</div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 0.10　Z 尺度与 B 尺度</div>
<p>某次分析 $t_4=0.8$，$Z_4=2.00$。计算 $B(t_4)$。若末次 Z 边界是 2.0401，对应的 B 边界是多少？两者为什么不能直接比较？</p>
<details><summary>展开答案</summary>
<div>
<p>$B(t_4)=\sqrt{0.8}\times2.00=1.7889$。末次 Z 边界 2.0401 在 $t=1$ 时对应 $B=2.0401$；如果问的是同一时刻 $t_4$ 的 B 边界，则为 $\sqrt{0.8}\times2.0401=1.8247$。Z 与 B 相差一个 $\sqrt{t}$ 因子，只有在 $t=1$ 时相等；在 $t<1$ 时拿 B 值去查 Z 的正态临界值会得到错误结论。用 Z 设边界，用 B 看独立增量与条件分布。</p>
</div>
</details>
</div>

## 英汉术语

| 英文 | 中文 | 一句话 |
|---|---|---|
| group sequential test (GST) | 成组序贯检验 | 按信息水平成组查看，而不是逐例查看 |
| interim analysis | 期中分析 | 试验正式结束前的分析 |
| information level | 信息水平 | $I_k=1/\operatorname{Var}(\hat\theta^{(k)})$，估计的精度 |
| information fraction | 信息分数 | $t_k=I_k/I_K$，已积累的信息比例 |
| canonical joint distribution | 典型联合分布 | Z 统计量的多元正态联合分布，均值 $\theta\sqrt{I_k}$，协方差 $\sqrt{I_{k_1}/I_{k_2}}$ |
| Wald statistic | Wald 统计量 / 标准化统计量 | $Z_k=\hat\theta^{(k)}\sqrt{I_k}$ |
| score statistic | 得分统计量 | $S_k=Z_k\sqrt{I_k}=\hat\theta^{(k)}I_k$ |
| drift | 漂移 | $d=\theta\sqrt{I_K}=\mathrm{E}(Z_K)$ |
| stopping boundary | 停止边界 | 拒绝或接受 $H_0$ 的临界值序列 |
| futility boundary | 无效边界 | 继续试验也不太可能得到阳性结果的边界 |
| binding / non-binding futility | 约束性 / 非约束性无效边界 | 越过即停 / 只作指导、可以继续 |
| error spending function | 错误消耗函数 | 按信息分数分配总 $\alpha$ 的函数 |
| repeated confidence interval (RCI) | 重复置信区间 | 不依赖停止规则、可在任一期中报告的区间 |
| stochastic curtailment | 随机截断 | 用未来结局的概率决定是否提前停止 |
| conditional power | 条件效能 | 给定期中数据、假定未来效应后算出的效能 |
| predictive power | 预测效能 | 对先验或未来效应积分后的效能 |
| combination test | 组合检验 | 把期中前后的 P 值或统计量组合起来 |
| closed testing procedure (CTP) | 闭合检验程序 | 通过检验所有交集假设控制 FWER |
| multi-arm multi-stage (MAMS) | 多组多阶段 | 同时比较多个治疗臂、分阶段查看 |
| seamless Phase II/III | 无缝 Ⅱ/Ⅲ 期 | 把 Ⅱ 期选择与 Ⅲ 期确证放在一个方案里 |
| enrichment design | 富集设计 | 期中把资源集中到可能获益的亚人群 |
| response adaptive randomization | 应答自适应随机化 | 按已观察的应答调整后续分配概率 |
| sample size re-assessment (SSR) | 样本量重新评估 | 期中根据数据修改最大样本量 |
| average sample number (ASN) | 平均样本量 | 停止规则下样本量的期望 |

## 易错点

1. **把信息水平 $I_k$ 当成样本量。** 在正态、方差已知时两者成正比；在二元、生存、协变量调整时不是。$I_k=1/\operatorname{Var}(\hat\theta^{(k)})$ 是估计的精度。
2. **把 B 值当 z 分数查正态表。** $B(t)=\sqrt{t}Z(t)$；在 $t<1$ 时两者数值不同。用 Z 设边界，用 B 看独立增量。
3. **把多次查看当成独立检验。** $K=5$ 时第一次与末次的相关是 0.447，第四次与末次是 0.894。独立假设会严重高估或低估错误率。
4. **用典型联合分布直接算停止后的 p 值。** 式 (3.1) 是没有停止规则时的边际分布；停止规则改变了样本空间。第 9 章专讲。
5. **让信息水平依赖已看到的 $Z$ 值。** 如果查看时机或样本量按期中疗效临时决定，$I_k$ 变成随机变量，典型分布不再成立。第 8.5 节与第 22–23 章处理。
6. **以为非约束性无效边界是免费的。** 越过后继续试验会增加 I 类错误，上边界必须相应上调。第 5 章会用数值例子展示「同一个下边界，binding 与 non-binding 的上边界不同」。
7. **拿第一版的章节记忆套第二版。** 第二版新增 11 章，结构重排；按第二版章序读。
8. **把译本标注的页码当印刷页。** 译本写的是 PDF 物理页；印刷页 = PDF 页 − 25。
9. **相信「已译 n/n」等于整章完整。** 第 4、5、31 章有缺口，写这三讲前必须回英文 PDF。
10. **把「资料已生成」当成「已掌握」。** `material_ready` 只表示资料可读可练；掌握要有作答或应用证据。

## 复习清单

- [ ] 能用一句话说出全书的四条主线
- [ ] 能列出 31 章的标题与印刷页范围
- [ ] 能写出典型联合分布的三条性质（式 3.1）
- [ ] 能写出 $\hat\theta^{(k)}$、$Z_k$、$S_k$ 的互换关系
- [ ] 能解释 $I_k$ 与样本量的区别
- [ ] 能写出信息分数 $t_k=I_k/I_K$，并说明它在生存试验里为什么不等于事件比例
- [ ] 能写出 $B(t_k)=\sqrt{t_k}Z_k$ 与 $B(t)\sim N(dt,t)$
- [ ] 能写出 $\operatorname{corr}(Z_{k_1},Z_{k_2})=\sqrt{I_{k_1}/I_{k_2}}$
- [ ] 能说出 $K=5$ 时第一次与末次的相关（0.447）
- [ ] 能解释反复查看为什么推高总 I 类错误
- [ ] 能读出图 0.1 的三条边界，并说出 $K=5$ 时的三个数（naive 0.1417、Pocock 2.4132、OBF C 2.0401）
- [ ] 能说出 Pocock 与 OBF 的边界形状与代价
- [ ] 能说出典型联合分布失效的三种情形
- [ ] 能说出第 3 章为什么是全书地基
- [ ] 能说出第 8 章的主题与「数据驱动查看」的陷阱
- [ ] 能说出第 9–11 章各自回答的推断问题
- [ ] 能说出第 22–30 章的主干与「事先定义、控制 I 类错误」的原则
- [ ] 能根据自己的工作场景选择一条学习路径
- [ ] 能用 +25 偏移把印刷页换算成 PDF 页
- [ ] 能说出译本的三处覆盖缺口
- [ ] 能区分原书数据、教学构造与教学补充
- [ ] 能说出五档进度的含义
- [ ] 能说出 R 缺包时的对策
- [ ] 能说出下一讲的主题

## 开工前自检

<div class="check">
<div class="check-q"><span class="label">自检 1</span>为什么第 3 章是全书地基，而不是第 2 章（Pocock 与 OBF）？</div>
<div class="check-a"><details><summary>展开答案</summary>
<div><p>因为 Pocock 与 OBF 只是典型联合分布在「正态、方差已知、等组」这一特例下的两种边界选择。第 3 章说明：连续、二元、生存、线性模型、配对、交叉等情形，只要信息水平定义对了，Z 统计量都近似服从同一个多元正态分布。有了这个结论，第 2 章的边界才能用同一套递推积分算出来；第 4 章的五步法才能把边界搬到其他响应；第 8 章的错误消耗、第 9 章的停止后推断、第 23 章的组合检验才有共同的语言。没有第 3 章，后面每章都要重新造一套理论。</p></div>
</details></div>
</div>

<div class="check">
<div class="check-q"><span class="label">自检 2</span>图 0.1 里，Pocock 是水平线、OBF 是下降曲线。它们各自在优化什么？</div>
<div class="check-a"><details><summary>展开答案</summary>
<div><p>Pocock 把每次的名义水平取成同一个常数，早期与后期的停止机会更均等；代价是最大样本量更大、末次边界仍然很高（2.413）。原书第 2 章那个五组观测的例子中，固定样本 170 例，Pocock 最大 210 例，OBF 最大 180 例。OBF 取 $c_k=C/\sqrt{t_k}$，早期极严、末次接近 1.96；它更接近固定样本检验的临界值，最大样本量更小，但早期因为噪声停止的机会更少。两者都在总 I 类错误 $\alpha$ 的约束下，区别是「把错误率预算花在早期还是后期」。第 2 章会给出样本量与效能的完整比较；第 12 章会把「最优」定义为在给定 $\alpha,\beta$ 下最小化期望样本量。</p></div>
</details></div>
</div>

<div class="check">
<div class="check-q"><span class="label">自检 3</span>为什么不能拿式 (3.1) 的典型联合分布直接算「试验提前停止后的 p 值」？</div>
<div class="check-a"><details><summary>展开答案</summary>
<div><p>式 (3.1) 是<strong>没有停止规则</strong>时的边际分布：它描述的是「如果一直观察到第 $K$ 次，$Z_1,\ldots,Z_K$ 会服从什么分布」。一旦试验可能提前停止，实际观察到的统计量是在「继续到第 $k$ 次」的条件下产生的；停止规则改变了样本空间，也改变了 $Z_k$ 的分布。直接用边际分布算 p 值会系统性偏低，直接用固定样本公式算置信区间会偏窄。第 9 章用子密度 $g_k(z;\theta)$ 的递推来处理；第 10 章的重复置信区间则换一条路，构造不依赖停止规则的区间。</p></div>
</details></div>
</div>

## 开始学习

准备好了就从第 01 讲：绪论开始（该讲生成后，页底的「下一讲」会直接连过去）。

如果你只想先判断这本书合不合胃口，可以读第 1 章的三个历史阶段与第 1.5 节的四条主线，再跳到第 2 章的 Pocock 与 OBF——那是全书技术内容第一次落地的地方。

> **下一讲**：第 1 章　绪论（待生成）—— 为什么要在试验中途看数据，序贯、成组序贯、自适应三段历史，以及六类响应变量如何引出全书路线图。
