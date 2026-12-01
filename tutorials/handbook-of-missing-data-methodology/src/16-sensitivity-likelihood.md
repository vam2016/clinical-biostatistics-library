# 第 16 章　敏感性分析的似然视角

## 学习目标

读完这一讲，你应该能够：

1. 说清「敏感性分析」在本书中的工作定义，以及它与「模型选择」的区别。
2. 复述不完全数据模型评估的五个一般性问题，并解释为什么「观测数据饱和」不等于「完整数据饱和」。
3. 写出 BRD 模型族的似然与缺失机制参数化，说明 α、β、γ 各自控制什么。
4. 用斯洛文尼亚民意调查的 9 个观测格手算 θ 的非参数界、完整病例估计，并解释为什么完整病例估计会越界。
5. 说明「同一个观测拟合、不同的完整数据预测」为什么可能：哪些量是可识别的，哪些量只能靠假定。
6. 按 16.4.5 的步骤构造一个 NMAR 模型的 MAR 对应模型，并说明它的用途与局限。
7. 区分不可知区间、不确定区间、全局影响与局部影响，写出局部影响法曲率 $C_h$ 的表达式。
8. 解释 Diggle–Kenward 选择模型中「完整序列没有直接影响、但可以有间接影响」。
9. 说明 GSPM 中哪些随机效应不可识别、为什么不可识别性反而成为敏感性分析的入口。
10. 复述抑郁试验中 LCMM、SPM、PMM 与两种选择模型的比较结果，并说明哪个结论对模型敏感、哪个不敏感。

## 先修检查

这一讲建立在以下内容上；不熟悉时先回看对应讲次：

- **第 1 讲**：缺失机制 MCAR/MAR/NMAR 的定义，$Y_i=(Y_i^o,Y_i^m)$ 的记号。
- **第 3–4 讲**：选择模型（SEM）、模式混合模型（PMM）、共享参数模型（SPM）三种分解；可忽略性。
- **第 5–6 讲**：贝叶斯可忽略性、纵向联合模型、Diggle–Kenward 选择模型的基本形状。
- **第 15 讲**：敏感性分析的定义、$\delta$ 调整、转折点与无知区间；本讲把那里的直观工具做成似然框架下的正式工具。

需要的线性代数：矩阵分块、二次型、Hessian 与逆。需要的统计背景：多元正态的条件分布、logistic 回归、线性混合模型、列联表的对数线性模型。若这些不熟，本讲会在用到时给出公式，不要求预先记住。

---

## 16.1 引言：为什么「拟合好」还不够

在 MAR 假定下，似然方法、贝叶斯方法与半参数方法已经被接受为不完全数据的主要分析方法。但所有模型都对**预测分布**（predictive distribution）作了假定，即在已观测数据给定的条件下支配缺失数据的分布。这类假定无法从数据本身得到验证，却可能实质性改变推断。因此，任何不完全数据分析都应当追问：结论对这些不可验证的假定有多敏感？

本章把敏感性分析宽泛地定义为：**同时考虑若干统计模型，和/或借助专门工具（诊断指标）对某个统计模型作进一步审视的分析**。这个定义不追求形式化，但覆盖了实践中真正有用的做法：

- 拟合若干都被认为可信的 NMAR 模型，看结论是否稳定；
- 在一个首选的主分析之外，加上若干有针对性的修改；
- 用影响分析找出「把结论推向某个方向」的个体或格；
- 用过度设定的模型构造区间，把「不可知」的量摆到台面上。

最简单的程序是拟合若干选定的模型；结论在这些模型之间保持稳定的程度，提示了它们能承受多大程度的假定偏离。对基本模型的修改可以沿不同方向构造：改变缺失过程对结局和/或协变量的依赖；在选择模型之外补充模式混合模型；改变分布假定；或者改变对缺失机制的具体参数化。

早期文献包括 Nordheim (1984)、Little (1994)、Rubin (1994)、Laird (1994)、Vach and Blettner (1995)、Fitzmaurice, Molenberghs, and Lipsitz (1995)、Molenberghs et al. (1999)、Kenward (1998)、Kenward and Molenberghs (1999)。更正式的框架见 Thijs, Molenberghs, and Verbeke (2000)、Verbeke et al. (2001)、Molenberghs et al. (2001)、Molenberghs, Kenward, and Goetghebeur (2001)、Kenward, Goetghebeur, and Molenberghs (2001)、Van Steen et al. (2001)、Jansen et al. (2006)。另一条线索是量化一个或少数几个观测对结论的影响（Verbeke et al. 2001; Copas and Li 1997; Troxel, Harrington, and Lipsitz 1998）。

本章路线：16.2 介绍五个引例；16.3 回顾记号；16.4 讨论不完全数据建模的特殊问题与两步评估；16.5 讲不可知区间、全局影响、局部影响；16.6 讲共享参数模型下的敏感性分析；16.7 讲潜类别混合模型；16.8 简要综述其他方法。

> **本讲的一个提醒**：本章的五个例子中，斯洛文尼亚民意调查的 9 个格计数和正畸生长数据是公开的，本讲用 R 复算了它们的关键数字；甲真菌病、大鼠、抑郁试验的受试者级数据原书没有给出，本讲只转录原书表格并做方法解释，不假装复算。

## 16.2 五个引例

### 16.2.1 正畸生长数据

Pothoff and Roy (1964) 的数据：11 名女孩、16 名男孩，在 8、10、12、14 岁测量垂体中心到翼上颌裂的距离（mm）。数据是非平衡的——不是每名受试者的测量次数不同，而是男女两组的受试者人数不同。每名受试者恰好有 4 次测量，时间点完全相同。图 16.1 展示个体剖面与按性别分的年龄组均值。

一般线性混合模型写作

$$
\mathbf{Y}_i = X_i\boldsymbol{\beta} + Z_i\mathbf{b}_i + \boldsymbol{\varepsilon}_i, \tag{16.1}
$$

其中 $\mathbf{b}_i\sim N(\mathbf{0},G)$，$\boldsymbol{\varepsilon}_i\sim N(\mathbf{0},V_i)$，二者独立。$X_i$ 是 $4\times p$ 固定效应设计矩阵，$Z_i$ 是 $4\times q$ 随机效应设计矩阵。边际分布为

$$
\mathbf{Y}_i \sim N\bigl(X_i\boldsymbol{\beta},\; Z_iGZ_i' + \Sigma_i\bigr).
$$

因为每名受试者的测量时点相同，误差协方差 $\Sigma_i$ 可以去掉下标 $i$（除非认为性别影响残差协方差）。随机误差同时涵盖受试者内变异与序列相关；均值 $X_i\beta$ 可以是年龄、性别及交互的函数。

Jennrich and Schluchter (1986) 考虑了八个模型，从「无结构均值 + 无结构协方差」（模型 1，18 个参数）逐步简化。表 16.1 的关键结论是：均值剖面最好由**不平行的直线**刻画，协方差结构可简化为**复合对称**（compound symmetry），于是模型 7 成为首选。Little and Rubin (2002) 从 108 个观测中删去 9 个，造成 9 名受试者在 10 岁时缺一个测量；他们的删除机制是「8 岁取值较低者更可能在 10 岁缺失」。对删减后的数据用直接似然拟合同样的八个模型，模型 7 仍被选中。本讲 R 复算第 3 节复现了完整数据下模型 1 与模型 7 的 $-2\log L$：416.51 与 428.64，与原书表 16.1 的 416.5 与 428.6 一致。

### 16.2.2 斯洛文尼亚民意调查

1991 年斯洛文尼亚就脱离南斯拉夫独立举行公投。公投前一个月，政府在三阶段抽样调查（斯洛文尼亚民意调查，SPO）中插入三个问题，样本 2074 名有投票资格的斯洛文尼亚人：

1. 你是否支持斯洛文尼亚独立？
2. 你是否支持斯洛文尼亚脱离南斯拉夫？
3. 你是否会参加投票？

问题 (1) 与 (2) 表面等价，实际不同：独立也可以通过从联邦结构过渡到松散的邦联来实现。问题 (3) 高度相关，因为当时的政治决定是：**不参加投票视为对问题 (1) 的有效 NO**。因此主要估计目标 θ 是「在独立问题与参加投票问题（(1) 与 (3)）上都答 YES 的人群比例」，无论对问题 (2) 如何回答。

只看两个二元问题（独立、出席），完整数据有 $2\times2\times2\times2=16$ 个格；缺失把其中 7 个格合并，剩下 9 个可观测格。原书表 16.3 给出格计数（本讲沿用它的编号）：

| 格 | 含义 | 计数 |
|---|---|---:|
| 1 | 独立 YES，出席 YES，两问都观测 | 1439 |
| 2 | 独立 YES，出席 NO，两问都观测 | 78 |
| 3 | 独立 NO，出席 YES，两问都观测 | 16 |
| 4 | 独立 NO，出席 NO，两问都观测 | 16 |
| 5 | 独立 YES，出席缺失 | 159 |
| 6 | 独立 NO，出席缺失 | 32 |
| 7 | 独立缺失，出席 YES | 144 |
| 8 | 独立缺失，出席 NO | 54 |
| 9 | 两问都缺失 | 136 |
| 合计 | | 2074 |

θ 的完整数据表达式是

$$
\theta=\sum_{r_1=0}^{1}\sum_{r_2=0}^{1}\pi_{r_1r_2,11}
=\sum_{r_1=0}^{1}\sum_{r_2=0}^{1}P(R_1=r_1,R_2=r_2,J_1=1,J_2=1),
$$

其中 $R$ 是缺失示性变量，$J$ 是实际回答。数据完整时，θ 就是四个 $2\times2$ 表中左上角格之和；数据不完全时，必须把合并格拆开，而这些拆分方式正是不可验证的假定。

这里要区分两种不确定性：

- **统计不精确性**（statistical imprecision）：源于有限抽样。即使 2074 人全被纳入，仍会有残余不确定性，因为总有人至少漏答一个问题；这第二种不确定性叫**统计不可知性**（statistical ignorance）。
- 不精确性用标准误、置信区间、相合性、渐近分布等经典工具量化；不可知性需要另一套工具，见 16.5.1。

原书表 16.4 汇总了标准分析与敏感性分析的结果（本讲 R 复算复现了其中的界与 BRD 部分）：

| 方法 | θ |
|---|---:|
| 非参数悲观界 | 0.694 |
| 非参数乐观界 | 0.905 |
| 完整病例 | 0.928 |
| 可用病例 | 0.929 |
| MAR（两问） | 0.892 |
| MAR（三问） | 0.883 |
| NMAR | 0.782 |
| BRD1–BRD9 | [0.741, 0.892] |
| 拟合良好的 BRD6–BRD9 | [0.741, 0.867] |
| 公投实际结果 | 0.885 |

注意：完整病例与可用病例的估计都**越出了非参数界**。这不是错误。政治决定把「不参加投票」当作有效的 NO 票；完整病例分析只看回答了全部三个问题的人，丢掉了「不参加 = NO」这一信息，也丢掉了不完整病例，于是估计可以越界。非参数界只适用于使用全部可用数据的估计量，不适用于基于数据子集的估计量。

### 16.2.3 大鼠数据

50 只雄性 Wistar 大鼠随机分入对照组、低剂量 Decapeptyl 组、高剂量组。治疗从 45 日龄开始，每 10 天测一次，第一次在 50 日龄。反应是麻醉状态下测量的头骨高度。许多大鼠无法在麻醉中存活，只有 22 只（44%）取得了全部 7 次测量。研究者的印象是退出与测量值独立。

为线性化，时间尺度取 $t=\ln(1+(\text{age}-45)/10)$。模型为式 (16.1) 的特例：三组共用一个平均截距 $\beta_0$，三组各有平均斜率 $\beta_1,\beta_2,\beta_3$，协方差为复合对称（共同方差 $\sigma^2+\tau^2$，共同协方差 $\tau^2$）。第 16.5.6 节用这个数据演示局部影响。

### 16.2.4 一项甲真菌病临床试验

随机、双盲、平行组、多中心研究，比较两种口服治疗（A、B）对趾甲皮肤癣菌性甲真菌病（TDO）的疗效。TDO 是常见且难治的趾甲感染，患病率超过 2/100。2×189 名患者分布在 36 个中心，治疗 12 周，随访至 48 周；基线、治疗期间每月一次、此后每 3 个月一次，最多 7 次测量。分析限于靶甲为两片大脚趾甲之一的患者，A 组 146 人、B 组 148 人。

关心的反应是未感染趾甲的长度（mm）。294 名参与者中只有 224 人（76%）在全部 7 个时点都有测量。原书表 16.5 给出每个受试者可用测量次数的分布：较长的序列中，两组的缺失情况相似；较短的序列则不然。这个不对称本身就是敏感性分析的线索。

### 16.2.5 一项抑郁症试验

美国开展的一项随机、双盲精神科临床试验，比较试验性抗抑郁药与非试验性抗抑郁药。回顾性分析取 170 名患者，用 Hamilton 抑郁量表（HAMD17）测量抑郁状态；每名患者有基线评估与第 4–8 次访视的 5 个基线后访视。第 16.7.2 节用这个数据分析潜类别混合模型。

## 16.3 记号与概念

设 $Y_{ij}$ 是第 $i$ 名受试者在 $t_{ij}$ 的响应，$i=1,\dots,N$，$j=1,\dots,n_i$，不同受试者独立。令

$$
\mathbf{Y}_i=(Y_{i1},\dots,Y_{in_i})',\qquad
\mathbf{R}_i=(R_{i1},\dots,R_{in_i})',
$$

其中 $R_{ij}=1$ 表示 $Y_{ij}$ 被观测到，否则为 0。在**退出**（dropout）情形，$R_i$ 可换成退出指示 $D_i=\sum_j R_{ij}$；退出只对时间有序的变量有意义。完整序列有 $R_i=\mathbf{1}$ 且 $D_i=n_i$。把 $Y_i$ 拆成观测部分 $Y_i^o$ 与缺失部分 $Y_i^m$。

缺失机制 MCAR/MAR/NMAR、选择模型（SEM）/模式混合模型（PMM）/共享参数模型（SPM）、可忽略性，均按第 3–4 讲的定义使用。本章不再重复定义，只强调一点：**MAR 与 NMAR 在观测数据上不可区分**，这是全部敏感性分析的出发点。

## 16.4 数据不完全时有什么不同？

在 MAR 下，似然推断与贝叶斯推断有可忽略性作依据，完全有资格作为主要分析。但不完全数据仍带来若干特殊问题，无论 MAR 还是 NMAR 都存在。16.4.1 列出五个问题；16.4.3 给出两步评估策略。

### 16.4.1 不完全数据的模型选择与评估中的五个问题

Molenberghs, Verbeke, and Beunckens (2007) 提出：

1. **观测特征与期望特征的关系变得错综复杂**。我们只部分观测数据，而模型描述的是全部数据；把「模型对观测数据的拟合」与「模型对完整数据的拟合」混为一谈，就会拿苹果比橘子。
2. **（多元）正态分布中均值参数与方差参数的独立性丧失**。完整数据下，正态模型的均值与协方差参数正交；缺失数据下不再如此，敏感性增大，即便在 MAR 下也一样。
3. **OLS 与 ML 的一致性丧失**。正态模型下，完整数据时频率学派的 OLS 与 ML 一致；一旦缺失机制不是 MCAR，这种一致性就消失。非正态情形有相应的结果。
4. **偏差与信息准则不能照搬**。在基于似然的框架中，偏差（deviance）与 AIC/BIC 不能像完整数据那样使用，因为它们不提供模型对未观测数据预测的任何信息。
5. **观测数据饱和不等于完整数据饱和**。若干模型可以使**观测数据**的自由度饱和，却对**完整数据**给出不同的拟合；它们只在描述观测数据的范围内重合。不同的饱和模型可以导出不同的实质推断。

第五点最反直觉，也是本章反复出现的主题。下一小节的 BRD 模型族会给出一个具体例子：BRD6、BRD7、BRD8、BRD9 的 $-2\log L$ 完全相同，参数个数也相同，但 θ 的估计从 0.741 到 0.867。

由这五个问题，模型评估应当分两步：

- **第一步**：仔细评估模型对**观测数据**的拟合；
- **第二步**：评估结论在给定观测数据的条件下对**未观测数据**的敏感性。

### 16.4.2 BRD 模型族

为了分析 SPO 数据，Baker, Rosenberger, and DerSimonian (1992) 提出一个对数线性模型族。把两个结局连同缺失示性变量看作四元分类，格计数记为 $Z_{r_1r_2,j_1j_2}$，其中 $r_1,r_2=0,1$ 表示缺失/观测，$j_1,j_2=1,2$ 表示两个结局的类别。模型写作

$$
\pi_{r_1r_2,j_1j_2}=p_{j_1j_2}\,q_{r_1r_2|j_1j_2},
$$

$$
q_{r_1r_2|j_1j_2}=
\frac{\exp\{\alpha_{j_1j_2}(1-r_1)+\beta_{j_1j_2}(1-r_2)+\gamma(1-r_1)(1-r_2)\}}
{1+\exp(\alpha_{j_1j_2})+\exp(\beta_{j_1j_2})+\exp(\alpha_{j_1j_2}+\beta_{j_1j_2}+\gamma)}. \tag{16.9}
$$

- $\alpha$ 参数描述**独立问题**上的缺失：在给定反应组合 $(j_1,j_2)$ 下，它是该问题上缺失的受试者比例相对于两问都观测的受试者比例的比值。
- $\beta$ 参数描述**出席问题**上的缺失，解释类似。
- $\gamma$ 捕捉两个缺失示性变量之间的交互；它不带下标，因为在任何可识别模型中它都必须与 $j_1,j_2$ 无关。

观测数据的似然为

$$
\ell(\phi)=\sum_{j_1,j_2}Y_{11,j_1j_2}\ln\pi_{11,j_1j_2}
+\sum_{j_1}Y_{10,j_1+}\ln\pi_{10,j_1+}
+\sum_{j_2}Y_{01,+j_2}\ln\pi_{01,+j_2}
+Y_{00,++}\ln\pi_{00,++}. \tag{16.8}
$$

令 $\alpha_{j_1j_2}$ 与 $\beta_{j_1j_2}$ 在一个或多个下标上取常数，得到九个模型：

| 模型 | 结构 | 参数个数 | 缺失机制的含义 |
|---|---|---:|---|
| BRD1 | $(\alpha,\beta)$ | 6 | 两问缺失都不依赖反应 → MCAR |
| BRD2 | $(\alpha,\beta_{j_1})$ | 7 | 出席缺失依赖独立回答 |
| BRD3 | $(\alpha_{j_2},\beta)$ | 7 | 独立缺失依赖出席回答 |
| BRD4 | $(\alpha,\beta_{j_2})$ | 7 | 出席缺失依赖出席回答（自己的未观测值） |
| BRD5 | $(\alpha_{j_1},\beta)$ | 7 | 独立缺失依赖独立回答 |
| BRD6 | $(\alpha_{j_1},\beta_{j_1})$ | 8 | 两问缺失都依赖独立回答 |
| BRD7 | $(\alpha_{j_2},\beta_{j_2})$ | 8 | 两问缺失都依赖出席回答 |
| BRD8 | $(\alpha_{j_1},\beta_{j_2})$ | 8 | 独立缺失依赖独立回答、出席缺失依赖出席回答 |
| BRD9 | $(\alpha_{j_2},\beta_{j_1})$ | 8 | 独立缺失依赖出席回答、出席缺失依赖独立回答 |

BRD4 是「自己的未观测回答驱动自己的缺失」的典型 NMAR 模型；BRD1 是 MCAR；BRD6–BRD9 使观测数据的 8 个自由度饱和，因此对观测数据的拟合完全相同。

> **原书表 16.6 的标签陷阱**：本讲 R 复算按 16.2.2 节正文的约定（$j_1$=独立，$j_2$=出席）拟合，$-2\log L$ 与表 16.6 逐位一致；但表 16.6 的行标签只有把 $j_1$ 与 $j_2$ 对调后才能与 θ 对上。例如表中 BRD2 的 θ=0.884，对应本讲的 $(\alpha,\beta_{j_2})$；表中 BRD4 的 θ=0.765，对应本讲的 $(\alpha,\beta_{j_1})$。这不是本讲实现的问题，而是原书正文与表格的指标约定不一致。详见「原书问题记录」。

原书表 16.6 的要点（按表中行标签转录）：

| 模型 | 结构 | $-2\ell$ | θ | 95% CI | $\hat\theta_{\mathrm{MAR}}$ |
|---|---|---:|---:|---|---:|
| BRD1 | $(\alpha,\beta)$ | 4990.58 | 0.892 | [0.878, 0.906] | 0.8920 |
| BRD2 | $(\alpha,\beta_{j_1})$ | 4934.86 | 0.884 | [0.869, 0.900] | 0.8915 |
| BRD3 | $(\alpha_{j_2},\beta)$ | 4926.20 | 0.881 | [0.866, 0.897] | 0.8915 |
| BRD4 | $(\alpha,\beta_{j_2})$ | 4934.86 | 0.765 | [0.674, 0.856] | 0.8915 |
| BRD5 | $(\alpha_{j_1},\beta)$ | 4926.20 | 0.844 | [0.806, 0.882] | 0.8915 |
| BRD6 | $(\alpha_{j_1},\beta_{j_1})$ | 4862.12 | 0.819 | [0.788, 0.849] | 0.8919 |
| BRD7 | $(\alpha_{j_2},\beta_{j_2})$ | 4862.12 | 0.764 | [0.697, 0.832] | 0.8919 |
| BRD8 | $(\alpha_{j_1},\beta_{j_2})$ | 4862.12 | 0.741 | [0.657, 0.826] | 0.8919 |
| BRD9 | $(\alpha_{j_2},\beta_{j_1})$ | 4862.12 | 0.867 | [0.851, 0.884] | 0.8919 |

BRD1 的 θ=0.892 与 Rubin, Stern, and Vehovar (1995) 的第一个 MAR 估计完全相同。这不奇怪：BRD1 虽是 MCAR，却属于 MAR 族；两者都只用了两个主要问题的信息。BRD6–BRD9 的 $-2\ell$ 完全相同，θ 却跨越 0.741–0.867。**观测数据无法在这四个模型之间作出选择**。

### 交互演示：图 16.1　同一张观测表，不同的 θ

```html
<div class="viz" data-viz>
  <div class="viz-head">
    <p class="viz-title">图 16.1　同一张观测表，不同的 θ</p>
    <p class="viz-sub">横轴是有效 YES 票比例 θ；灰带是非参数界，点与横线是各模型估计与 95% 置信区间。数值取自原书表 16.4 与表 16.6；BRD 模型的 -2logL 与 θ 已由本讲 R 复算核对。</p>
  </div>
  <div class="viz-body">
    <div class="viz-controls">
      <div class="ctl">
        <label for="f161-mode">显示</label>
        <select id="f161-mode">
          <option value="all">全部</option>
          <option value="std">标准分析</option>
          <option value="brd">BRD 模型</option>
          <option value="sat">只看饱和模型 BRD6–9</option>
        </select>
      </div>
      <div class="ctl">
        <label for="f161-hl">高亮</label>
        <select id="f161-hl">
          <option value="">无</option>
          <option value="BRD1">BRD1</option>
          <option value="BRD2">BRD2</option>
          <option value="BRD3">BRD3</option>
          <option value="BRD4">BRD4</option>
          <option value="BRD5">BRD5</option>
          <option value="BRD6">BRD6</option>
          <option value="BRD7">BRD7</option>
          <option value="BRD8">BRD8</option>
          <option value="BRD9">BRD9</option>
        </select>
      </div>
    </div>
    <div id="f161"></div>
    <div class="viz-readout" id="f161-out"></div>
    <div class="viz-legend">
      <span class="item"><span class="swatch" style="background:var(--series-1)"></span>标准分析</span>
      <span class="item"><span class="swatch" style="background:var(--series-2)"></span>BRD 模型</span>
      <span class="item"><span class="swatch" style="background:var(--series-3)"></span>饱和模型 BRD6–9</span>
      <span class="item"><span class="swatch" style="background:var(--series-5)"></span>公投 0.885</span>
    </div>
  </div>
</div>
<script>
(function () {
  function init() {
    var host = document.getElementById("f161");
    if (!host || !window.MDM) return;
    var rows = [
      { id: "bounds", label: "非参数界", lo: 0.694, hi: 0.905, group: "std", kind: "bar" },
      { id: "cc",  label: "完整病例", est: 0.928, group: "std" },
      { id: "ac",  label: "可用病例", est: 0.929, group: "std" },
      { id: "mar2", label: "MAR（两问）", est: 0.892, group: "std" },
      { id: "mar3", label: "MAR（三问）", est: 0.883, group: "std" },
      { id: "nmar", label: "NMAR", est: 0.782, group: "std" },
      { id: "BRD1", label: "BRD1", est: 0.892, lo: 0.878, hi: 0.906, group: "brd", fit: "4990.59" },
      { id: "BRD2", label: "BRD2", est: 0.884, lo: 0.869, hi: 0.900, group: "brd", fit: "4934.86" },
      { id: "BRD3", label: "BRD3", est: 0.881, lo: 0.866, hi: 0.897, group: "brd", fit: "4926.20" },
      { id: "BRD4", label: "BRD4", est: 0.765, lo: 0.674, hi: 0.856, group: "brd", fit: "4934.86" },
      { id: "BRD5", label: "BRD5", est: 0.844, lo: 0.806, hi: 0.882, group: "brd", fit: "4926.20" },
      { id: "BRD6", label: "BRD6", est: 0.819, lo: 0.788, hi: 0.849, group: "brd", fit: "4862.12" },
      { id: "BRD7", label: "BRD7", est: 0.764, lo: 0.697, hi: 0.832, group: "brd", fit: "4862.12" },
      { id: "BRD8", label: "BRD8", est: 0.741, lo: 0.657, hi: 0.826, group: "brd", fit: "4862.12" },
      { id: "BRD9", label: "BRD9", est: 0.867, lo: 0.851, hi: 0.884, group: "brd", fit: "4862.12" }
    ];
    var modeSel = document.getElementById("f161-mode");
    var hlSel = document.getElementById("f161-hl");
    var out = document.getElementById("f161-out");

    function color(r) {
      if (r.group === "std") return "var(--series-1)";
      if (r.id >= "BRD6") return "var(--series-3)";
      return "var(--series-2)";
    }
    function active(r, mode) {
      if (mode === "all") return true;
      if (mode === "std") return r.group === "std";
      if (mode === "brd") return r.group === "brd";
      if (mode === "sat") return r.group === "brd" && r.id >= "BRD6";
      return true;
    }
    function textFor(r) {
      if (r.id === "bounds") return "非参数界 [0.694, 0.905]：不依赖任何缺失机制模型，只使用全部可用数据。";
      if (r.id === "cc") return "完整病例 θ=0.928。它只保留回答了全部三个问题的人，丢掉了「不参加投票 = 有效 NO」的信息，因此越出乐观界 0.905。";
      if (r.id === "ac") return "可用病例 θ=0.929（原书三问口径）。同样越界。";
      if (r.id === "mar2") return "MAR（两问）θ=0.892：与 BRD1 相同，因为两者都只用了两个主要问题的信息。";
      if (r.id === "mar3") return "MAR（三问）θ=0.883：使用三个问题，略低于两问 MAR。";
      if (r.id === "nmar") return "Rubin 等人的 NMAR 模型 θ=0.782：假定某问题的缺失只依赖该问题本身的回答。";
      return r.id + "：θ=" + MDM.fmt(r.est, 3) + "，95% CI [" + MDM.fmt(r.lo, 3) + ", " + MDM.fmt(r.hi, 3) + "]，-2logL=" + r.fit + "。";
    }
    function draw() {
      var mode = modeSel.value, hl = hlSel.value;
      host.innerHTML = "";
      var C = new MDM.Chart(host, {
        height: 620, margin: { top: 26, right: 26, bottom: 44, left: 132 },
        xDomain: [0.65, 0.95], yDomain: [0, rows.length + 0.6],
        xTicks: 7, xTickValues: [0.65, 0.70, 0.75, 0.80, 0.85, 0.90, 0.95],
        yTicks: rows.length, yTickValues: rows.map(function (_, i) { return i + 1; }),
        yFormat: function () { return ""; }, yGrid: false,
        xLabel: "θ　有效 YES 票比例", xFormat: function (v) { return MDM.fmt(v, 2); }
      });
      var ys = rows.map(function (_, i) { return i + 1; });
      C.setScales([0.65, 0.95], [0, rows.length + 0.6]).axes();
      rows.forEach(function (r, i) {
        var y = i + 1, on = active(r, mode), op = on ? 1 : 0.14;
        C.text(C.m.left - 10, C.y(y), r.label, {
          anchor: "end", size: 12, color: on ? "var(--ink)" : "var(--ink-3)",
          weight: (hl === r.id) ? 600 : 400, opacity: on ? 1 : 0.45
        });
        if (r.kind === "bar") {
          C.rect(r.lo, y - 0.17, r.hi - r.lo, 0.34, { color: "var(--line-strong)", opacity: on ? 0.32 : 0.12 });
          C.text(C.x(r.hi) + 6, C.y(y), "[" + MDM.fmt(r.lo, 3) + ", " + MDM.fmt(r.hi, 3) + "]",
            { size: 10, color: "var(--ink-3)", opacity: op });
        } else {
          if (r.lo !== undefined) C.line([[r.lo, y], [r.hi, y]], { color: on ? color(r) : "var(--line-strong)", width: 2.5, opacity: op });
          C.dots([[r.est, y]], { color: on ? color(r) : "var(--line-strong)", r: hl === r.id ? 6.5 : 4.5, ring: true });
          C.text(C.x(r.est), C.y(y) - 11, MDM.fmt(r.est, 3),
            { anchor: "middle", size: 10, color: "var(--ink-2)", opacity: op, mono: true });
        }
      });
      C.vline(0.885, { color: "var(--series-5)", dash: "3 4" });
      C.text(C.x(0.885) + 5, C.m.top + 4, "公投 0.885", { size: 11, color: "var(--series-5)" });
      if (!hl) {
        out.innerHTML = "BRD6–BRD9 的 -2logL 都是 4862.12，θ 却从 0.741 到 0.867。非参数界 [0.694, 0.905] 不使用任何缺失机制模型；BRD 模型的点估计都落在界内，但彼此差得很远。用「显示」过滤，用「高亮」查看单个模型。";
      } else {
        var r = rows.filter(function (x) { return x.id === hl; })[0];
        out.innerHTML = textFor(r);
      }
    }
    modeSel.addEventListener("change", draw);
    hlSel.addEventListener("change", draw);
    draw();
  }
  (window.__viz = window.__viz || []).push(init);
})();
</script>
```

### 16.4.3 不完全数据的模型选择与评估

图 16.5 用四个面板说明问题：

- (a) 不完全数据下，模型评估有**两个维度**：数据与模型的对比，以及完整版本与不完全版本的对比。
- (b) **理想情形**：比较完全在完整数据层面进行。
- (c) **危险情形**：把完整数据层面的模型拟合与不完全数据直接比较。实践中很容易落入这一情形。
- (d) **可操作情形**：在粗化的、可观测的层面上比较数据与模型。

完整数据按定义不可得，所以 (b) 只能作为思想实验；公允的评估应限于 (b) 与 (d)。若把模型 1 对正畸数据「拟合不佳」的结论建立在完整数据层面的期望上，就犯了 (c) 的错误：模型拟合刻画的是 10 岁时的 16 名男孩和 11 名女孩，而数据只代表 10 岁时剩下的 11 名男孩和 7 名女孩。

Gelman et al. (2005) 提出一种 (d)/(b) 之间的完成数据检查：先拟合一个饱和或非饱和模型；在拟合模型下假定可忽略缺失，从模型模拟多组数据，与手头数据比较。为了避免同时模拟缺失过程，可以以观测应答为条件，从拟合模型抽取填补值来增广观测数据，再把增广后的完整数据与多组模拟完整数据比较。比较通常基于汇总特征，例如各时点均值或标准差。这个数据增强步骤可以重复多次，遵循 Rubin (1987) 的多重填补思想。缺失观测数量有限时，填补间变异性远不如多个模拟数据集之间的变异度重要。

### 16.4.4 正畸生长数据的模型评估

第一个模型假定饱和均值结构 + 复合对称协方差（男女共用协方差）。从拟合模型模拟 20 个数据集，把各时点样本均值与增广数据的均值比较。原书报告：与拟合模型下的预期相比，女童在 10 岁时的样本均值相对较低。由于均值结构饱和，这可能表明**协方差结构**拟合不佳。

于是允许性别特异的协方差结构。新模型下，观测数据不再那么极端；似然比检验拒绝第一个模型而支持第二个，$p=0.0003$。女孩的个体间变异远大于男孩，个体内变异则相反。

本讲 R 复算第 3 节用 `nlme::Orthodont` 重建了这个分析：完整数据下模型 1 与模型 7 的 $-2\log L$ 与表 16.1 一致；按「10 岁剩 11 男 7 女」的线索做教学删失后，共同协方差模型与性别特异协方差模型的 LR=18.38，df=2，$p=0.0001$，与原文的 0.0003 同向。但**增广数据检查没有复现原图 16.7(a) 的「女童 10 岁均值明显偏低」**：因为原书没有列出 Little and Rubin 删掉的 9 个观测，本讲的删失方案是教学构造。这一项如实标为「方法可复现，数值不可复现」。

### 16.4.5 斯洛文尼亚民意调查的模型评估与 MAR 对应模型

Molenberghs et al. (2007) 证明：严格说来，备择的 NMAR 模型是否正确，只能就它对观测数据的拟合来验证。因此，支持或反对 NMAR 的证据只能在某个预先定义的参数族内提供，而这个参数族本身的合理性无法仅凭经验验证。这意味着**对 MAR 与 NMAR 作总体评估是不可能的**，因为每个 NMAR 模型都可以配上一个唯一确定的 MAR 对应模型，产生与原 NMAR 模型完全相同的观测拟合。

构造 MAR 对应模型的四步：

1. 对观测数据拟合一个 NMAR 模型；
2. 把拟合模型改写成模式混合形式：
$$
f(\mathbf{y}_i^o\mid\mathbf{r}_i,\hat{\boldsymbol{\theta}},\hat{\boldsymbol{\psi}})
f(\mathbf{r}_i\mid\hat{\boldsymbol{\theta}},\hat{\boldsymbol{\psi}})
f(\mathbf{y}_i^m\mid\mathbf{y}_i^o,\mathbf{r}_i,\hat{\boldsymbol{\theta}},\hat{\boldsymbol{\psi}}); \tag{16.2}
$$
3. 利用 PMM 框架内 MAR 的等价条件
$$
f(\mathbf{y}_i^m\mid\mathbf{y}_i^o,\mathbf{r}_i,\boldsymbol{\theta})
=f(\mathbf{y}_i^m\mid\mathbf{y}_i^o,\boldsymbol{\theta}),
$$
把 $f(\mathbf{y}_i^m\mid\mathbf{y}_i^o,\mathbf{r}_i,\hat{\boldsymbol{\theta}},\hat{\boldsymbol{\psi}})$ 替换为
$$
h(\mathbf{y}_i^m\mid\mathbf{y}_i^o)
=h(\mathbf{y}_i^m\mid\mathbf{y}_i^o)
=f(\mathbf{y}_i^m\mid\mathbf{y}_i^o,\hat{\boldsymbol{\theta}},\hat{\boldsymbol{\psi}}); \tag{16.3}
$$
4. 证明这样的 MAR 对应模型唯一存在。

一整类 NMAR 模型会共享同一个 MAR 对应模型，因此这是一个**多对一映射**（与 Tsiatis 1975 的竞争风险不可识别性思想相关）。关键计算后果是需要得到式 (16.3) 中的 $h(\mathbf{y}_i^m\mid\mathbf{y}_i^o)$：对每种模式，都要从完整测量值组的边际分布中提取「给定观测测量值时未观测测量值的条件密度」。实施建议见 Molenberghs et al. (2007)。

主要结论：**除非对备择模型作出无法验证的假定，否则无法在 NMAR 与 MAR 之间作出检验。**

对 SPO 数据，图 16.5(d) 的原理会得出：BRD6、BRD7、BRD8、BRD9 与 BRD6(MAR)≡BRD7(MAR)≡BRD8(MAR)≡BRD9 都完全拟合观测数据。但它们在完整数据层面的拟合差异巨大，θ 的取值范围为 [0.74, 0.89]。即便模型评估是在较为理想的 (d) 情形下进行，也需要辅以敏感性分析。

对列联表情形，上述方法可以简化为：把模型对完整数据的拟合与「用拟合模型把观测数据扩展成完整数据」得到的表相比较。饱和模型的对应表就是拟合表，因此所有饱和模型都完全拟合；非饱和模型（BRD1–BRD5）的填补表与拟合表不同。原书表 16.9 给出 BRD1、BRD2、BRD7、BRD9 及其 MAR 对应模型的填补表，并指出：BRD1 拟合最差；BRD2 有 7 个自由度，拟合居中；BRD7、BRD9 完全拟合。用 BRD1 填补时，完成者组的数据等于原始数据（没有填补），无观测者的完整数据等于模型拟合，两个部分归类表介于两者之间。

本讲 R 复算按式 (16.2)–(16.3) 构造 MAR 对应模型，得到 BRD1 的 θ 仍为 0.8920，其他模型的对应 θ 在 0.874–0.891 之间。原书表 16.6 的 $\hat\theta_{\mathrm{MAR}}$ 列几乎是常数 0.8915/0.8919，本实现无法逐位复现；差异来自 $h(\cdot)$ 的具体取法，原书没有给出逐步数值细节。表中该列数值按原书转录，不冒充本实现结果。

## 16.5 不可知区间、全局影响与局部影响

本节给出三类工具。先用一个工作定义：敏感性分析是同时考虑若干统计模型、和/或借助诊断度量对某个模型作进一步审视的分析。最简单的程序是拟合若干都被认为合理的模型，或在主分析之外补充若干变体；结论在这些变动范围内保持稳定的程度，提示了它们对缺失机制假定的稳健性。

变体可以沿选择模型的范式构造（改变缺失过程对结局和/或协变量的依赖），也可以改变分布假定（16.5.1 走这条路线）。此外，可以评估一个 NMAR 模型或一组 NMAR 模型，与那些对观测数据拟合相同但具有 MAR 性质的模型集合有何差异（16.4.5 走的正是这条路线）。

敏感性分析也可以在个体观测层面进行：找出把结论推向一个或多个 NMAR 模型的个体。现有技术分两类：**全局影响**（个案删除，Cook and Weisberg 1982; Cook 1979, 1986; Molenberghs et al. 2003; Thijs, Molenberghs, and Verbeke 2000）与**局部影响**（Cook 1986; Verbeke et al. 2001; Thijs et al. 2000; Van Steen et al. 2001）。

### 16.5.1 不可知区间

从表 16.2 的样本得到的经验比例带误差地代表诸 $\pi$。这种不精确性渐近地消失；剩下的是关于「除前四个 $\pi$ 之外的所有质量如何在缺失值上重新分配」的不可知。凡第一个或第二个指标中至少有一个等于 0 的概率都不可知，因而任何有科学意义的导出参数也不可知。

对这样的参数，与观测表相容的可能取值构成的区域叫**不可知区域**（region of ignorance）。对单个参数，该区域成为**不可知区间**（interval of ignorance）。构造方式：

1. 选取尽可能大的可识别参数集合；
2. 其余参数称为**敏感性参数**（sensitivity parameters）；
3. 对敏感性参数的每个取值（实际上是一个足够精细的网格），用极大似然估计可识别参数；
4. 遍历网格，得到估计的区域或区间。

$(1-\alpha)100\%$ **不确定区域**（region of uncertainty）是更大的区域，把不可知区域包进去，旨在同时捕捉不精确性与不可知性。实践上，对不可知区域中的每一点构造一个置信区域，这些区域的并集就是不确定区间。构造方法与渐近性质见 Molenberghs, Kenward, and Goetghebeur (2001)、Kenward, Goetghebeur, and Molenberghs (2001)、Vansteelandt et al. (2006)。

对 SPO 数据，模型 10 定义为 $(\alpha_{j_2},\beta_{j_1j_2})$ 且

$$
\beta_{j_1j_2}=\beta_0+\beta_{j_1}+\beta_{j_2}, \tag{16.4}
$$

模型 11 假定 $(\alpha_{j_1j_2},\beta_{j_1})$ 并使用

$$
\alpha_{j_1j_2}=\alpha_0+\alpha_{j_1}+\alpha_{j_2}, \tag{16.5}
$$

模型 12 是两者的组合 $(\alpha_{j_1j_2},\beta_{j_1j_2})$。原书表 16.10：

| 模型 | 自由度 | 对数似然 | 不可知区间 II | 不确定区间 IU |
|---|---:|---:|---|---|
| 10 | 9 | −2431.06 | [0.762, 0.893] | [0.744, 0.907] |
| 11 | 9 | −2431.06 | [0.766, 0.883] | [0.715, 0.920] |
| 12 | 10 | −2431.06 | [0.694, 0.905] | 原书表未清晰印出 |

模型 10 的不可知区间与 BRD1–BRD9 产生的 [0.741, 0.892] 十分接近；模型 11 略窄，恰好未能覆盖公投值，但其不确定区间包含真值。模型 12 的区间几乎与非参数范围重合，尽管它并未使完整数据的自由度饱和——若要饱和，需要 7 个敏感性参数，而不是 2 个。这说明：相对简单的敏感性分析已足以加深我们对「不完全数据能提供多少关于有效 YES 票比例的信息」的认识。

### 16.5.2 全局影响

全局影响从个案删除出发，基于两个对数似然的差异：拟合于整个数据集的 $\ell(\phi)=\sum_i\ell_i(\phi)$，与减去一个受试者或把一个受试者加倍后的 $\ell_{(\pm i)}(\phi)$。Cook 距离（CD）度量由删除或加倍引起的似然或参数向量差异：

$$
\mathrm{CD}=(\hat\phi-\hat\phi_{(\pm i)})'\ddot L(\hat\phi-\hat\phi_{(\pm i)}),
$$

其中 $\ddot L$ 是 $\ell(\phi)$ 关于 $\phi$ 的二阶导数矩阵在 $\hat\phi$ 处的取值。重点是参数估计的变化，而非似然本身。两种度量都可针对整个参数向量或其子向量构造。对含类别结局的数据，全局影响分析比连续结局省力，因为数据可以归整到格中。

原书图 16.8 报告 SPO 的全局影响：Cook 距离 $CD_{2i}$ 对所有格都近似为零，说明从特定格加入或删除单个个案不产生实质影响；但对 BRD4，向第 3 格添加一个观测、或从第 3 格或第 5 格删除一个观测，会显著影响参数。第 3 格是「出席 NO、独立 YES」；第 5 格是「独立 YES、出席缺失」。对 BRD7 和 BRD8，向第 6 格添加一个观测、或从第 4 格删除一个观测，会显著影响参数。这些发现提示：在独立问题上回答 YES 的受试者具有影响性，很可能与该组的稀疏性有关。

本讲 R 复算用一步近似 $CD_i=U_i'\ddot L^{-1}U_i$（$U_i$ 是第 $i$ 格的得分）排序，第 3、5 格的 Cook 距离最大，与原书方向一致。

### 16.5.3 局部影响

全局影响的缺点是难以追溯影响的具体成因：删除或添加一个受试者，会把它产生的各类影响混在一起。局部影响更适合追溯成因，且常常能得出闭式解。

把特定 BRD 模型的对数似然记为 $\ell(\phi\mid\omega)=\sum_i\ell_i(\phi\mid\omega_i)$，其中 $\phi=(\boldsymbol{\theta},\psi)$ 是 $s$ 维参数向量，$\omega=(\omega_1,\dots,\omega_N)'$ 是定义无穷小扰动的向量，$\omega_o=(0,\dots,0)'$ 对应原模型。记 $\hat\phi$ 为原模型的 MLE，$\hat\phi_\omega$ 为扰动模型的 MLE。**似然位移**定义为

$$
\mathrm{LD}(\omega)=2\bigl[\ell(\hat\phi\mid\omega_o)-\ell(\hat\phi_\omega\mid\omega_o)\bigr].
$$

以 $\omega$ 为横轴、$\mathrm{LD}(\omega)$ 为纵轴的图形叫影响图；它只能在 $N=2$ 时画出。Cook (1986) 提出考虑**局部影响**：$\zeta(\omega)=(\omega',\mathrm{LD}(\omega))'$ 在 $\omega_o$ 处、沿单位向量 $h$ 方向的**法曲率** $C_h$。一般表达式为

$$
C_h=2\left|h'\Delta'(\ddot L)^{-1}\Delta h\right|, \tag{16.6}
$$

其中

$$
\Delta_i=\left.\frac{\partial^2\ell_i(\phi\mid\omega_i)}{\partial\omega_i\partial\phi}\right|_{\phi=\hat\phi,\omega_i=0},
$$

$\Delta$ 是 $s\times N$ 矩阵，第 $i$ 列为 $\Delta_i$；$\ddot L$ 是 $\ell(\phi\mid\omega_o)$ 关于 $\phi$ 的二阶导数矩阵在 $\hat\phi$ 处的取值。

$h_i$ 的一个合理选择是在第 $i$ 个位置取 1、其余取 0 的向量，只扰动第 $i$ 位受试者。另一个重要方向是最大法曲率 $C_{\max}$ 的方向 $h_{\max}$，它表明如何扰动模型才能使似然位移出现最大的局部变化。

在列联表情形，考察预测格计数 $Y_{r_1r_2,j_1j_2}$ 上的影响更有启发。若 $Z(\phi)$ 表示模型参数的某个函数，则

$$
C_h=2\left|h'\Delta'(\ddot L)^{-1}\ddot Z(\ddot L)^{-1}\Delta h\right|, \tag{16.7}
$$

其中

$$
\Delta_{ij}=\left.\frac{\partial^2\ell(\phi\mid\omega)}{\partial\phi_i\partial\omega_j}\right|_{\phi=\hat\phi,\omega=\omega_o},\qquad
\ddot L_{i\ell}=\left.\frac{\partial^2\ell(\phi\mid\omega_o)}{\partial\phi_i\partial\phi_\ell}\right|_{\phi=\hat\phi},\qquad
\ddot Z_{i\ell}=\left.\frac{\partial^2Z(\phi)}{\partial\phi_i\partial\phi_\ell}\right|_{\phi=\hat\phi}.
$$

**这个局部影响度量没有校准**：式 (16.6) 是二阶导数的平方再「除以」另一个二阶导数，改变单位就会改变尺度。与 Lesaffre and Verbeke (1998) 及 Verbeke and Molenberghs (2000) 的混合模型应用不同（那里影响度量之和近似等于样本量的两倍），这里的解释应当是**相对**的而非绝对的。关键问题仍然是「多大才算大？」。没有确切准则；一个经验法则是细查影响值最大的前 5% 受试者（Jansen et al. 2006）。

局部影响在评估「哪些（组）观测最能左右关于缺失机制本质的结论」时很有用。但 Jansen et al. (2006) 强调：不应把这种现象看作证据，更不应看作证明某些观测确实受复杂 NMAR 机制影响。那样会与 MAR 对应模型的结果冲突。影响图的启发价值在于：评估哪些观测有能力把结论推向更复杂的机制；通常的症结是另一些离群特征（异常取值、异常斜率等）造成了关于缺失机制的表面结论。这类分析发出的是警示，告诫人们不要对缺失机制的本质过于自信。

下面考虑沿更精细模型方向的扰动。例如 BRD4 包含 $\beta_{.j_2}$，BRD1 只包含 $\beta_{..}$。在影响分析中，$\omega_i$ 不是参数，而是简单模型朝更复杂模型方向的无穷小扰动，限于单个受试者。对 BRD1 朝 BRD4 方向的扰动，考虑的是 $\beta_{..}$ 与 $\beta_{..}+\omega_i$。BRD 的对数似然是

$$
\ell(\phi\mid\omega)=\sum_{j_1,j_2}Y_{11,j_1j_2}\ln\pi_{11,j_1j_2}
+\sum_{j_1}Y_{10,j_1+}\ln\pi_{10,j_1+}
+\sum_{j_2}Y_{01,+j_2}\ln\pi_{01,+j_2}
+Y_{00,++}\ln\pi_{00,++}, \tag{16.8}
$$

其中 $\pi_{r_1r_2,j_1j_2}=p_{j_1j_2}q_{r_1r_2|j_1j_2}$，$p_{11}=p_1$，$p_{12}=p_2$，$p_{21}=p_3$，$p_{22}=1-p_1-p_2-p_3$，$q$ 由式 (16.9) 给出。对 BRD4，取 $(\alpha_{..},\beta_{j_2})$，式 (16.9) 给出两个不同的退出概率；扰动 $\omega_i$ 在它们之间定义出一个差异，而在 BRD1 之下两个表达式归并为单一退出概率。

原书对 SPO 数据聚焦于模型对 BRD1 vs BRD4、BRD3 vs BRD7、BRD4 vs BRD7。图 16.9 给出 $C_i$ 与 $h_{\max}$ 对第 $i$ 个观测格的作图：

- BRD1 vs BRD4：峰值在第 6 格。原书把它解释为「在出席问题上回答 NO、在独立性问题上取值缺失」的受试者很有影响。
- BRD3 vs BRD7：峰值在「完全缺失」的第 9 格。
- BRD4 vs BRD7：主要也是第 9 格，加上「出席 YES、独立缺失」的第 5 格。

本讲 R 复算第 2 节按式 (16.6) 计算 BRD1→BRD4 的 $C_i$，峰值同样落在第 6 格。但按表 16.3 的编号，第 6 格是**独立 NO、出席缺失**（32 人）；原书正文描述的「出席 NO、独立缺失」是第 8 格（54 人）。图形峰值与表 16.3 的编号一致，正文的格描述与编号不一致。这一点列入「原书问题记录」。

### 交互演示：图 16.2　九格的局部影响与全局影响

```html
<div class="viz" data-viz>
  <div class="viz-head">
    <p class="viz-title">图 16.2　九格的局部影响与全局影响</p>
    <p class="viz-sub">局部影响是 BRD1→BRD4 的法曲率 C_i（式 16.6），全局影响是一步近似 Cook 距离。数值由本讲 R 复算第 2 节给出；局部影响的绝对尺度未校准，只看相对大小与峰值位置。</p>
  </div>
  <div class="viz-body">
    <div class="viz-controls">
      <div class="ctl">
        <label for="f162-mode">影响度量</label>
        <select id="f162-mode">
          <option value="local">局部影响 C_i（BRD1→BRD4）</option>
          <option value="global">全局影响（一步 Cook 距离）</option>
        </select>
      </div>
      <div class="ctl">
        <label for="f162-cell">查看格</label>
        <select id="f162-cell">
          <option value="1">第 1 格</option>
          <option value="2">第 2 格</option>
          <option value="3">第 3 格</option>
          <option value="4">第 4 格</option>
          <option value="5">第 5 格</option>
          <option value="6" selected>第 6 格</option>
          <option value="7">第 7 格</option>
          <option value="8">第 8 格</option>
          <option value="9">第 9 格</option>
        </select>
      </div>
    </div>
    <div id="f162"></div>
    <div class="viz-readout" id="f162-out"></div>
    <div class="viz-legend">
      <span class="item"><span class="swatch" style="background:var(--series-2)"></span>当前查看的格</span>
      <span class="item"><span class="swatch" style="background:var(--series-1)"></span>其余格</span>
    </div>
  </div>
</div>
<script>
(function () {
  function init() {
    var host = document.getElementById("f162");
    if (!host || !window.MDM) return;
    var cells = [
      { id: 1, desc: "两问都观测 YES/YES", n: 1439 },
      { id: 2, desc: "两问都观测 YES/NO", n: 78 },
      { id: 3, desc: "两问都观测 NO/YES", n: 16 },
      { id: 4, desc: "两问都观测 NO/NO", n: 16 },
      { id: 5, desc: "独立 YES、出席缺失", n: 159 },
      { id: 6, desc: "独立 NO、出席缺失", n: 32 },
      { id: 7, desc: "独立缺失、出席 YES", n: 144 },
      { id: 8, desc: "独立缺失、出席 NO", n: 54 },
      { id: 9, desc: "两问都缺失", n: 136 }
    ];
    var local = [0, 0, 0, 0, 0, 0.009, 0, 0, 0];
    var global = [0.322, 0.665, 0.992, 0.930, 0.923, 0.984, 0.665, 0.581, 0.934];
    var modeSel = document.getElementById("f162-mode");
    var cellSel = document.getElementById("f162-cell");
    var out = document.getElementById("f162-out");
    function draw() {
      var mode = modeSel.value, pick = +cellSel.value;
      var vals = mode === "local" ? local : global;
      host.innerHTML = "";
      var maxV = Math.max.apply(null, vals);
      var C = new MDM.Chart(host, {
        height: 350, margin: { top: 26, right: 96, bottom: 50, left: 62 },
        xDomain: [0.4, 9.6], yDomain: [0, maxV * 1.18],
        xTicks: 9, xTickValues: [1, 2, 3, 4, 5, 6, 7, 8, 9],
        yTicks: 4, yFormat: function (v) { return mode === "local" ? MDM.fmt(v, 3) : MDM.fmt(v, 2); },
        xLabel: "观测格（编号见表 16.3）", yLabel: mode === "local" ? "C_i" : "一步 Cook 距离",
        xFormat: function (v) { return String(v); }
      });
      C.setScales([0.4, 9.6], [0, maxV * 1.18]).axes();
      vals.forEach(function (v, i) {
        var id = i + 1, col = id === pick ? "var(--series-2)" : "var(--series-1)";
        C.rect(id - 0.32, 0, 0.64, v, { color: col, opacity: 0.85, radius: 2 });
        C.text(C.x(id), C.y(v) - 8, String(v), { anchor: "middle", size: 10, color: "var(--ink-3)", mono: true });
      });
      var c = cells[pick - 1];
      if (mode === "local") {
        if (pick === 6) {
          out.innerHTML = "第 6 格：" + c.desc + "，" + c.n + " 人。C_6=" + MDM.fmt(local[5], 3) + "，是九格中唯一非零的峰值；原书图 16.9(a) 同样在此格出现峰值。注意：原书正文把这一格描述成「出席 NO、独立缺失」——按表 16.3，那是第 8 格。";
        } else {
          out.innerHTML = "第 " + pick + " 格：" + c.desc + "，" + c.n + " 人。局部影响 C_i=" + MDM.fmt(vals[pick - 1], 3) + "。局部影响的绝对尺度未校准；这里只看相对大小。峰值在第 6 格。";
        }
      } else {
        if (pick === 3 || pick === 5) {
          out.innerHTML = "第 " + pick + " 格：" + c.desc + "，" + c.n + " 人。一步 Cook 距离 " + MDM.fmt(vals[pick - 1], 3) + "，属于最大的两格。原书 16.5.2 节说：向第 3 格加入或从第 3、5 格删除一个观测，对 BRD4 的参数影响很大。";
        } else {
          out.innerHTML = "第 " + pick + " 格：" + c.desc + "，" + c.n + " 人。一步 Cook 距离 " + MDM.fmt(vals[pick - 1], 3) + "。全局影响把所有格的影响混在一起；局部影响更适合追溯具体成因。";
        }
      }
    }
    modeSel.addEventListener("change", draw);
    cellSel.addEventListener("change", draw);
    draw();
  }
  (window.__viz = window.__viz || []).push(init);
})();
</script>
```

### 16.5.4 投「赞成」票者比例的敏感性有多大？

SPO 的推断目标是 θ。表 16.4 汇总了各类方法：

- 非参数界：即使对独立支持最少的情形，仍产生约 70% 的多数；
- 九个 BRD 模型：区间 [0.741, 0.892]；
- 拟合良好的 BRD6–BRD9：区间 [0.741, 0.867]；
- MAR 对应模型：几乎单点 0.892，与真值 0.885 极近；
- 不可知区间：在非参数区间与单一识别模型之间插值；模型 12 重现非参数区间，模型 10、11 收窄。

按学科实质，θ 的估计可分为两类：

- **乐观一类**：MAR 对应模型、BRD1、BRD3、（BRD5）、（BRD6）、BRD9；
- **悲观一类**：BRD4、BRD7、BRD8。

带括号的两个模型不如其余鲜明。全部十二个模型所依据的缺失机制假定可从表 16.6 的第二列读出。引人注目的是：三个完全识别的悲观估计允许独立问题的缺失依赖于独立本身，而另外六个不然。这三个模型支持「存在一大群支持独立、却不会参加公投的人」。

悲观的 BRD7 拟合断言：支持独立却不会参加公投的人数比例为

$$
(78+155.8+44.8+112.5)/2074=18.9\%.
$$

乐观的 BRD9 预测这一比例低至 7.3%，其 MAR 对应模型更低至 6.6%。据此，作者有相当把握推断：在真实公投中，人们表达了自己的意见；压倒性多数赞成独立，支持乐观情形。

过度设定的模型 10–12 还有更多细微之处。虽然模型 10 与 12 也纳入了「独立缺失依赖独立回答」这一悲观关系，其区间却并非悲观；它们同时涵盖极悲观与极乐观两类情形。原因是：与完全识别的模型不同，它们无须为维持可识别性而牺牲某一种依赖。BRD4、BRD7、BRD8 都不允许独立问题的缺失依赖出席应答，而模型 10–12 允许这种依赖；这一特征又为 BRD2、BRD6、BRD9 所共有。乐观一类中，BRD5 与 BRD6 稍欠鲜明：它们允许出席问题的缺失依赖应答者本人的出席立场。

为什么改变假定带来的影响如此显著？影响分析给出线索。首先，总体影响相对较小，BRD4、BRD7、BRD8 例外，即整个悲观一类。全局影响显示：在悲观模型中，那些在独立问题上回答 NO 的（相对较小的）格影响很强；这些计数上的变化能剧烈改变不完全格在假设完整格之间的拆分方式，从而使 $\hat\theta$ 不稳定。局部影响显示：对 BRD1 vs BRD4，第 6 格（不支持独立、又没有申报出席状况的应答者）把结论从空模型引开。一个数目不大却影响很强的计数，既要为走向悲观情形的转变负责，也要为悲观的程度负责。

把各项敏感性分析合起来，再辅以学科实质，可以表明：乐观情形——无论出自 MAR 对应模型还是 BRD 模型中的乐观一类——都是公投过程实际起作用机制的合理描述。影响分析则显示：悲观情形与其乐观对应模型颇为不同，只是由于存在一个或少数几个强影响的格，它们才构成合理情形。

### 16.5.5 高斯数据的局部影响

16.5.3 的方法虽用于交叉分类数据，却完全通用；最早的应用针对高斯重复测量。考虑 Diggle and Kenward (1994) 的选择模型：测量过程用线性混合模型，退出过程用 logistic 回归。

测量模型：

$$
\mathbf{y}_i\sim N(X_i\boldsymbol{\beta},V_i),\qquad V_i=Z_iGZ_i'+\Sigma_i. \tag{16.10}
$$

退出模型：设在第 $j$ 次访视退出的概率为 $g(\mathbf{h}_{ij},y_{ij})$，条件是受试者到第 $j$ 次访视仍留在研究中；$\mathbf{h}_{ij}$ 是历史 $\tilde{\mathbf{h}}_{ij}$ 的子向量，含截至第 $j$ 次（不含）所观测到的全部反应与协变量：

$$
\mathrm{logit}\,[g(\mathbf{h}_{ij},y_{ij})]
=\mathrm{logit}\,[\Pr(D_i=j\mid D_i\ge j,\mathbf{y}_i)]
=\mathbf{h}_{ij}\boldsymbol{\psi}+\omega y_{ij}. \tag{16.11}
$$

当 $\omega=0$ 且模型假定时，退出是随机的，测量模型与退出模型可以分别拟合。若 $\omega\ne0$，退出过程被假定为非随机的。

局部影响需要 $\Delta$ 与 $\ddot L$。直接推导给出（完整序列）：

$$
\left.\frac{\partial^2\ell_{i\omega}}{\partial\boldsymbol{\theta}\partial\omega_i}\right|_{\omega_i=0}=0, \tag{16.12}
$$

$$
\left.\frac{\partial^2\ell_{i\omega}}{\partial\boldsymbol{\psi}\partial\omega_i}\right|_{\omega_i=0}
=-\sum_{j=2}^{n_i}\mathbf{h}_{ij}y_{ij}g(\mathbf{h}_{ij})[1-g(\mathbf{h}_{ij})]; \tag{16.13}
$$

不完整序列：

$$
\left.\frac{\partial^2\ell_{i\omega}}{\partial\boldsymbol{\theta}\partial\omega_i}\right|_{\omega_i=0}
=[1-g(\mathbf{h}_{id})]\frac{\partial\lambda(y_{id}\mid\mathbf{h}_{id})}{\partial\boldsymbol{\theta}}, \tag{16.14}
$$

$$
\left.\frac{\partial^2\ell_{i\omega}}{\partial\boldsymbol{\psi}\partial\omega_i}\right|_{\omega_i=0}
=-\sum_{j=2}^{d-1}\mathbf{h}_{ij}y_{ij}g(\mathbf{h}_{ij})[1-g(\mathbf{h}_{ij})]
-\mathbf{h}_{id}\lambda(y_{id}\mid\mathbf{h}_{id})g(\mathbf{h}_{id})[1-g(\mathbf{h}_{id})], \tag{16.15}
$$

其中 $g(\mathbf{h}_{ij})=g(\mathbf{h}_{ij},y_{ij})|_{\omega_i=0}$ 是退出模型的 MAR 版本，条件均值为

$$
\lambda(y_{id}\mid\mathbf{h}_{id})
=\lambda(y_{id})+V_{i,21}V_{i,11}^{-1}[\mathbf{h}_{id}-\lambda(\mathbf{h}_{id})]. \tag{16.16}
$$

式 (16.16) 对测量模型参数的导数为

$$
\frac{\partial\lambda(y_{id}\mid\mathbf{h}_{id})}{\partial\boldsymbol{\beta}}
=\mathbf{x}_{id}-V_{i,21}V_{i,11}^{-1}X_{i,(d-1)},
$$

$$
\frac{\partial\lambda(y_{id}\mid\mathbf{h}_{id})}{\partial\boldsymbol{\alpha}}
=\left(\frac{\partial V_{i,21}}{\partial\boldsymbol{\alpha}}
-V_{i,21}V_{i,11}^{-1}\frac{\partial V_{i,11}}{\partial\boldsymbol{\alpha}}\right)
V_{i,11}^{-1}[\mathbf{h}_{id}-\lambda(\mathbf{h}_{id})],
$$

其中 $\mathbf{x}_{id}'$ 是 $X_i$ 的第 $d$ 行，$X_{i,(d-1)}$ 是前 $d-1$ 行，$\boldsymbol{\alpha}$ 是协方差参数子向量。

$\ddot L$ 分块对角，块为 $\ddot L(\boldsymbol{\theta})$ 与 $\ddot L(\boldsymbol{\psi})$，因此

$$
C_h=C_h(\boldsymbol{\theta})+C_h(\boldsymbol{\psi}),
$$

$$
C_h(\boldsymbol{\theta})=-2h'\left(\left.\frac{\partial^2\ell_{i\omega}}{\partial\boldsymbol{\theta}\partial\omega_i}\right|_{\omega_i=0}\right)'
\ddot L^{-1}(\boldsymbol{\theta})
\left(\left.\frac{\partial^2\ell_{i\omega}}{\partial\boldsymbol{\theta}\partial\omega_i}\right|_{\omega_i=0}\right)h, \tag{16.17}
$$

$$
C_h(\boldsymbol{\psi})=-2h'\left(\left.\frac{\partial^2\ell_{i\omega}}{\partial\boldsymbol{\psi}\partial\omega_i}\right|_{\omega_i=0}\right)'
\ddot L^{-1}(\boldsymbol{\psi})
\left(\left.\frac{\partial^2\ell_{i\omega}}{\partial\boldsymbol{\psi}\partial\omega_i}\right|_{\omega_i=0}\right)h. \tag{16.18}
$$

由式 (16.12) 与 (16.14) 可见：**直接**影响测量模型参数 $\boldsymbol{\theta}$ 的，只有发生退出的那些测量时点。相应贡献只有在 (1) 退出概率很小而受试者仍然退出、且 (2) 条件均值强烈依赖所关注参数时才很大。完整序列在严格意义上 $C_i(\boldsymbol{\theta})=0$，不完整序列只在真正退出的时点有直接贡献。

但要区分**直接**影响与**间接**影响：完整序列可以通过改变「未观测测量在已观测测量与退出机制给定下的条件期望」来产生影响。一个对退出模型参数冲击很强的完整观测，仍能剧烈改变测量模型参数及其函数。

### 16.5.6 大鼠数据的分析与敏感性分析

大鼠数据用式 (16.10) 分析，退出模型取式 (16.11) 的具体形式：

$$
\mathrm{logit}\,[\Pr(D_i=j\mid D_i\ge j,\mathbf{y}_i)]
=\psi_0+\psi_1y_{i,j-1}+\psi_2y_{ij}. \tag{16.19}
$$

原书表 16.12 给出 MCAR、MAR、NMAR 三种退出模型的 MLE（标准误）：

| 效应 | 参数 | MCAR | MAR | NMAR |
|---|---|---:|---:|---:|
| 截距 | β0 | 68.61 (0.33) | 68.61 (0.33) | 68.60 (0.33) |
| 对照斜率 | β1 | 7.51 (0.22) | 7.51 (0.22) | 7.53 (0.24) |
| 低剂量斜率 | β2 | 6.87 (0.23) | 6.87 (0.23) | 6.89 (0.23) |
| 高剂量斜率 | β3 | 7.31 (0.28) | 7.31 (0.28) | 7.35 (0.30) |
| 随机截距方差 | τ² | 3.44 (0.77) | 3.44 (0.77) | 3.43 (0.77) |
| 测量误差 | σ² | 1.43 (0.14) | 1.43 (0.14) | 1.43 (0.14) |
| 退出截距 | ψ0 | −1.98 (0.20) | −8.48 (4.00) | −10.30 (6.88) |
| 前一次测量 | ψ1 | | 0.08 (0.05) | 0.03 (0.16) |
| 当前测量 | ψ2 | | | 0.07 (0.22) |
| −2logL | | 1100.4 | 1097.6 | 1097.5 |

局部影响的最大 $C_i$ 出现在 10、16、35、41 号大鼠，$C_i(\psi)$ 几乎相同；四只均属低剂量组。原书给出三个原因：剖面相对较高（$y_{ij}$、$\mathbf{h}_{ij}$ 大）；四条剖面完整，大项数目最多；计算得到的 $v_{ij}$ 相对较大。

$C_i(\boldsymbol{\alpha})$ 的峰值在 5 号与 23 号大鼠：均属对照组，且在一次测量后即退出。$C_i(\boldsymbol{\alpha})$ 的相对大小由 $1-g(\mathbf{h}_{id})$ 与 $\mathbf{h}_{id}-\lambda(\mathbf{h}_{id})$ 决定：退出概率小时第一项大；退出发生在序列早期时测量值仍较低，退出概率相当小；残差大则因为这两只大鼠离其组相应时点的均值有些远。由此产生一个实际含义：退出模型的时间恒定性质未必成立。考虑时变版本

$$
\mathrm{logit}=\psi_0+\psi_1y_{i,j-1}+\nu_0t_{ij}+\nu_1t_{ij}y_{i,j-1},
$$

有压倒性证据支持更精细的 MAR 模型（LR=167.4，df=2）。可见局部影响可用于对设定的 MAR（及 NMAR）模型提出质疑，并指导进一步挑选更精细的模型。

稳健性检查：把 10、16、35、41 号大鼠的全部反应值增加 20 个单位，再跑局部影响。$C_i(\boldsymbol{\beta})$ 在这几项观测上没有峰值，而 $C_i(\boldsymbol{\alpha})$ 与 $C_i(\boldsymbol{\psi})$ 的峰值表明四条极端剖面的影响仍被捕捉到。这说明：受试者可能出于与退出模型性质无关的原因而变得有影响；把剖面增加 20 个单位主要改变随机截距的水平，并最终改变随机效应分布的形式，但这一特征仍在局部影响分析中显现。

### 16.5.7 局部影响方法及其表现

Jansen et al. (2006) 研究了敏感性评估工具本身的表现：

- **样本量的影响**：缺失数据下的影响度量未经校准，所有观测影响度量之和并不近似等于 $-2N$（与 Lesaffre and Verbeke 1998 的标准线性混合模型不同），因此「有影响/无影响」的界线难以划定。一个解决办法是构造影响度量在零假设下的分布，用它辅助界定有影响的受试者。
- **缺失机制中异常的影响**：当真实机制是 NMAR 而非 MAR 时，局部影响度量的表现（包括上述经验分布）并不可信。鉴于局部影响的设计初衷是在「其余部分服从模型」的数据中检出一两个异常，这并不意外。
- **测量模型中异常的影响**：测量模型中的异常可能显现，但不是显现于测量模型参数本身的影响分析中，而是显现于缺失机制模型参数的影响分析中。

结论：这套方法有用，但应谨慎使用。出现有影响的受试者应被视为进一步调查的触发信号，并不存在自动化规则说明某个偏离意味着什么。Jansen et al. (2006) 还讨论了用似然比检验比较设定的 MAR 模型与 NMAR 模型时该检验的非标准性质。

## 16.6 共享参数模型的敏感性分析

本节基于 Creemers et al. (2010, 2011) 的 SPM 工作。Creemers et al. (2011) 引入一般共享参数框架（GSPM），使缺失机制可以允许为 MAR；Creemers et al. (2010) 在该框架内发展敏感性分析工具。另见 Tsonaka, Verbeke, and Lesaffre (2008) 对共享参数不作参数性假定的综述，以及 Rizopoulos, Verbeke, and Molenberghs (2008) 对这些参数性假定敏感性的理论评估。

### 16.6.1 一个扩展的共享参数模型

GSPM 假定随机效应向量 $\mathbf{b}_i=(\mathbf{g}_i,\mathbf{h}_i,\mathbf{j}_i,\mathbf{k}_i,\boldsymbol{\ell}_i,\mathbf{m}_i,\mathbf{q}_i)$，按它们所作用的密度分解组成部分刻画：

$$
\begin{aligned}
&f(\mathbf{y}_i,\mathbf{r}_i\mid\mathbf{g}_i,\mathbf{h}_i,\mathbf{j}_i,\mathbf{k}_i,\boldsymbol{\ell}_i,\mathbf{m}_i,\mathbf{q}_i,\boldsymbol{\theta},\boldsymbol{\psi})\\
&\quad=f(\mathbf{y}_i^o\mid\mathbf{g}_i,\mathbf{h}_i,\mathbf{j}_i,\boldsymbol{\ell}_i,\boldsymbol{\theta})\,
f(\mathbf{y}_i^m\mid\mathbf{y}_i^o,\mathbf{g}_i,\mathbf{h}_i,\mathbf{k}_i,\mathbf{m}_i,\boldsymbol{\theta})\,
f(\mathbf{r}_i\mid\mathbf{g}_i,\mathbf{j}_i,\mathbf{k}_i,\mathbf{q}_i,\boldsymbol{\psi}).
\end{aligned} \tag{16.20}
$$

解释：

- $\mathbf{g}_i$ 为三个因子共有；$\mathbf{h}_i,\mathbf{j}_i,\mathbf{k}_i$ 在两两因子之间共享；$\boldsymbol{\ell}_i,\mathbf{m}_i,\mathbf{q}_i$ 各自只限于单个因子。
- $\mathbf{m}_i$ 不可识别，因为它只描述缺失数据；$\mathbf{k}_i$ 与 $\mathbf{q}_i$ 混叠；$\mathbf{j}_i$ 与 $\mathbf{g}_i$ 不可分离。它们只在敏感性分析的语境中有用。
- 传统 SPM 是只保留 $\mathbf{g}_i$ 的特例：
$$
f(\mathbf{y}_i,\mathbf{r}_i\mid\mathbf{g}_i,\boldsymbol{\theta},\boldsymbol{\psi})
=f(\mathbf{y}_i\mid\mathbf{g}_i,\boldsymbol{\theta})f(\mathbf{r}_i\mid\mathbf{g}_i,\boldsymbol{\psi})
=f(\mathbf{y}_i^o\mid\mathbf{g}_i,\boldsymbol{\theta})f(\mathbf{y}_i^m\mid\mathbf{y}_i^o,\mathbf{g}_i,\boldsymbol{\theta})f(\mathbf{r}_i\mid\mathbf{g}_i,\boldsymbol{\psi}). \tag{16.21}
$$
- 最一般的 GSPM 看似把观测分量与缺失分量割裂，但 $\mathbf{g}_i$ 与 $\mathbf{h}_i$ 仍把两个因子捆绑在一起；$\mathbf{j}_i,\mathbf{k}_i,\boldsymbol{\ell}_i,\mathbf{m}_i$ 的作用是从缺失角度修改个体的潜过程。
- 随机效应向量相互独立的假定不构成限制，因为关联已通过至少为两个因子共有的向量捕捉。

缺失机制在三框架中可对称陈述。MCAR 要求测量过程与缺失过程独立：

$$
\begin{aligned}
\text{SeM: }&f(\mathbf{r}_i\mid\mathbf{y}_i,\boldsymbol{\psi})=f(\mathbf{r}_i\mid\boldsymbol{\psi}),\\
\text{PMM: }&f(\mathbf{y}_i\mid\mathbf{r}_i,\boldsymbol{\theta})=f(\mathbf{y}_i\mid\boldsymbol{\theta}),\\
\text{SPM: }&f(\mathbf{y}_i,\mathbf{r}_i\mid\mathbf{b}_i,\boldsymbol{\theta},\boldsymbol{\psi})=f(\mathbf{y}_i\mid\boldsymbol{\theta})f(\mathbf{r}_i\mid\boldsymbol{\psi}).
\end{aligned}
$$

MAR 要求缺失只依赖已观测结局与协变量：

$$
\begin{aligned}
\text{SeM: }&f(\mathbf{r}_i\mid\mathbf{y}_i,\boldsymbol{\psi})=f(\mathbf{r}_i\mid\mathbf{y}_i^o,\boldsymbol{\psi}),\\
\text{PMM: }&f(\mathbf{y}_i^m\mid\mathbf{y}_i^o,\mathbf{r}_i,\boldsymbol{\theta})=f(\mathbf{y}_i^m\mid\mathbf{y}_i^o,\boldsymbol{\theta}),\\
\text{SPM: }&\int f(\mathbf{y}_i^o,\mathbf{r}_i,\mathbf{b}_i)\{f(\mathbf{y}_i^m\mid\mathbf{y}_i^o,\mathbf{b}_i)-f(\mathbf{y}_i^m\mid\mathbf{y}_i^o)\}\,d\mathbf{b}_i=0.
\end{aligned} \tag{16.22}
$$

GSPM 的 MAR 子类为

$$
f(\mathbf{y}_i^o\mid\mathbf{j}_i,\boldsymbol{\ell}_i)\,
f(\mathbf{y}_i^m\mid\mathbf{y}_i^o,\mathbf{m}_i)\,
f(\mathbf{r}_i\mid\mathbf{j}_i,\mathbf{q}_i), \tag{16.23}
$$

其中 $\mathbf{g}_i,\mathbf{h}_i,\mathbf{k}_i$ 消失。该子类不包含所有 MAR 模型，但有直观吸引力。传统 SPM 的 MAR 子类为

$$
f(\mathbf{y}_i^m\mid\mathbf{y}_i^o,\mathbf{b}_i)=f(\mathbf{y}_i^m\mid\mathbf{y}_i^o). \tag{16.24}
$$

每个 NMAR 模型都可配上 MAR 对应模型。把式 (16.20) 中的 $f(\mathbf{y}_i^m\mid\mathbf{y}_i^o,\mathbf{g}_i,\mathbf{h}_i,\mathbf{k}_i,\mathbf{m}_i,\boldsymbol{\theta})$ 替换为

$$
h(\mathbf{y}_i^m\mid\mathbf{y}_i^o,\mathbf{m}_i)
=\int\!\!\int\!\!\int
f(\mathbf{y}_i^m\mid\mathbf{y}_i^o,\mathbf{g}_i,\mathbf{h}_i,\mathbf{k}_i,\mathbf{m}_i)
\,d\mathbf{g}_i\,d\mathbf{h}_i\,d\mathbf{k}_i, \tag{16.25}
$$

即得 MAR 对应模型。这个边际化只改变对未观测数据的预测，不改变模型对观测部分的拟合。

### 16.6.2 甲真菌病数据的 SPM 模型组

用式 (16.20) 的若干子模型分析未感染趾甲长度的纵向剖面，通过去掉随机效应的某些部分得到。原书表 16.13 给出十种形式及其 MAR 对应模型。面对一组模型，可以有两种取向：出于可解释性选取某个特定模型，或把诸模型一并考虑作敏感性分析。作者主要采取后一种。

所有情形下，均值结构包含治疗效应 $T_i$、时间效应 $t_j$、二者交互以及一个随机效应；协方差取 $\sigma^2I_7$。十个情形的完整设定见原书表 16.14。缺失机制用 logistic 回归，参数结构与均值结构相同；原书表 16.15 列出各种形式。$\gamma_g,\gamma_k,\gamma_j$ 是缺失模型中共享随机效应的尺度因子，用以避免测量模型与退出模型的方差被迫相等：

$$
\gamma_g g_i\sim N(0,\gamma_g^2d_g^2),\quad
\gamma_k k_i\sim N(0,\gamma_k^2d_k^2),\quad
\gamma_j j_i\sim N(0,\gamma_j^2d_j^2).
$$

情形 1 与传统 SPM (16.21) 一致。模型用 SAS 程序 NLMIXED 拟合；所有情形的参数估计（标准误）见原书表 16.16。均值结构参数的估计差别不大；方差-协方差参数的估计随情形有相当程度的变化。总方差约 13.5，被分摊到残差方差与随机效应方差中。尺度参数的估计全为负，但不显著。注意：

- $\gamma_k$ 绝不可识别，因为随机效应 $k_i$ 是缺失过程与「在观测值给定条件下的缺失观测值」之间的联系，而后者永远无法被观测到。
- 当随机效应 $g_i$ 与 $j_i$ 同时纳入模型时，$\gamma_j$ 也不可识别。这些分析中它们被固定为 1。
- 正是这种不可识别性提供了敏感性分析的机会：这些参数随后发挥敏感性参数的作用。

负的尺度估计意味：随着未受累趾甲长度增加，患者继续留在研究中的意愿越低。这并不反直觉：试验药物起效的时期只有前三个月，此后是维持性访视；已完全治愈的患者不太可能继续遵循试验的时间安排。

利用经验贝叶斯估计，可以得到不完全剖面的预测。MAR 对应模型把所有预测归结为同一个剖面，而多数情形下 NMAR 预测对各个受试者给出不同的演变：MAR 下 $Y_i^m$ 的预测只依赖 $y_i^o$，NMAR 下 $g_i,h_i,k_i$ 也介入。各情形产生的预测十分接近，这增强了对「趾甲感染演变与两治疗组差异」这一结论的信心。

情形 6、9、10 下 NMAR 预测与 MAR 预测重合。情形 9 显然是因为 NMAR 模型与其 MAR 对应模型相同；情形 6 与 10 可由随机效应 $k$ 的方差很小（且远不显著）来解释。情形 10 的固定效应估计与其他情形略有出入，但考虑到精密度，差异仍轻微；不过情形 10 假定观测序列内的随机效应相互独立，这一点相当不现实。

### 16.6.3 共享参数框架下的敏感性分析

敏感性分析可以采取多种形式。其一，与上一节类似，考虑一组子模型并比较推断的稳定性。其二，本节采用的做法：置于某一特定模型之内，利用该模型的不可识别性展开。从技术上说，这意味着一个模型实际上对应无穷多个模型。

以情形 6 为例：它只包含随机效应 $j$ 与 $k$。由于式 (16.20) 的第二项从未被观测到，敏感性参数 $\gamma_k$ 不可识别；只有把 $\gamma_k$ 固定下来，模型才能拟合。原理是让 $\gamma_k$ 取不同的值，比较各次拟合的推断：

1. 在敏感性参数空间中定义一个网格；
2. 对每个网格点，先拟合模型；
3. 基于该模型对 $y_i^m$ 进行多次填补（按常规多重填补）；
4. 用填补后的数据重新拟合模型；
5. 把不同填补产生的推断汇总为一组推断。

作者检验治疗效应、时间效应、治疗×时间交互的显著性，以及方差参数 $\sigma^2$ 与 $d_g^2$。图 16.12 给出最后时间点（第 7 次测量，第 12 个月）治疗效应检验的结果：左图是检验统计量，右图是 $p$ 值；点对应数据集特异的取值（每个网格点 5 个），线对应多重填补汇总后的总体取值。代表总体 $p$ 值的那条线位于 0.05 之上，表明不存在显著的治疗差异。当 $\gamma_k$ 取较大负值时，一些数据集特异的 $p$ 值低于 0.05；这表明 $p$ 值会随 $\gamma_k$ 波动，但总体不显著。

图 16.13 与 16.14 给出参数估计及其 $p$ 值。方差参数 $\sigma^2$ 与 $d_g^2$ 的 $p$ 值量级分别为 $10^{-5}$ 与 $10^{-4}$，高度显著。均值结构参数 $\beta_1$（治疗效应）与 $\beta_3$（交互）不显著；改变 $\gamma_k$ 会左右治疗效应的证据强度（就治疗效应由治疗×时间交互捕捉的那部分而言），但在整个敏感性参数范围内，$\beta_3$ 的 $p$ 值始终与「演变不存在强差异」一致。鉴于这是主要科学参数，这一分析大大提升了对结论的信心。时间效应 $\beta_2$ 明显（$p$ 量级 $10^{-5}$），且其估计随 $\gamma_k$ 增大而增大；敏感性参数越大，时间效应越大。尽管 $\gamma_k$ 在各模型之间变化，主要结果在性质上保持不变。$p$ 值推断只对 $\gamma_k$ 有中等程度的敏感性，可以放心解释；置信陈述传递的信息则更微妙。

## 16.7 不完全纵向高斯数据的潜在亚组混合模型

Beunckens et al. (2008) 提出 SPM 框架的一个扩展，用潜变量刻画受试者之间未通过协变量测得的异质性，称为**潜在亚组混合模型**（latent-class mixture model, LCMM）。除共享参数 $\mathbf{b}_i$ 外，模型含潜变量 $Q_i$，把总体划分为 $g$ 个亚组。$Q_i=(Q_{i1},\dots,Q_{ig})$，$Q_{ik}=1$ 表示受试者 $i$ 属于第 $k$ 组。$Q_i$ 的分布为多项分布：

$$
P(Q_{ik}=1)=\pi_k,\qquad \sum_{k=1}^{g}\pi_k=1,
$$

$\pi_k$ 称为组别/成分概率，或先验概率。测量过程与退出过程都依赖 $Q_i$，既直接依赖，也通过 $\mathbf{b}_i$ 依赖。

测量过程用异质性线性混合模型：给定 $Q_{ik}=1$，

$$
\mathbf{Y}_i\mid q_{ik}=1,\mathbf{b}_i\sim N(X_i\boldsymbol{\beta}_k+Z_i\mathbf{b}_i,\Sigma_i^{(k)}),
$$

其中 $\mathbf{b}_i\mid q_{ik}=1\sim N(\boldsymbol{\mu}_k,D_k)$，于是

$$
\mathbf{b}_i\sim\sum_{k=1}^{g}\pi_k N(\boldsymbol{\mu}_k,D_k).
$$

在 $\sum_k\pi_k\boldsymbol{\mu}_k=\mathbf{0}$ 的校准下，$Y_i$ 的均值与方差有标准形式。测量误差 $\boldsymbol{\varepsilon}_i$ 服从均值为零、协方差 $\Sigma_i^{(k)}$ 的正态分布，并与共享参数独立。

退出过程用 logistic 回归：

$$
g_{ij}(\mathbf{w}_{ij},\mathbf{b}_i,q_{ik})
=P(D_i=j\mid D_i\ge j,\mathbf{w}_{ij},\mathbf{b}_i,Q_{ik}=1),
$$

$$
\mathrm{logit}\,[g_{ij}(\mathbf{w}_{ij},\mathbf{b}_i,q_{ik})]
=\mathbf{w}_{ij}\boldsymbol{\gamma}_k+\lambda\mathbf{b}_i.
$$

联合似然为

$$
\prod_{i=1}^{N}\sum_{k=1}^{g}\pi_k
\int f(\mathbf{y}_i\mid q_{ik}=1,\mathbf{b}_i,X_i,Z_i)\,
f_k(\mathbf{b}_i)\,f(d_i\mid q_{ik}=1,\mathbf{b}_i,\mathbf{w}_i)\,d\mathbf{b}_i,
$$

其中 $f(d_i\mid q_{ik}=1,\mathbf{b}_i,\mathbf{w}_i)$ 是退出模式的概率（不完整序列为退出时点概率乘以前面各时点未退出的概率；完整序列为各时点未退出的概率之积）。退出模型不仅可以依赖结局，还可以依赖治疗分配、时间、性别、年龄等协变量。并非所有模型都可识别，可能需要施加限制。Beunckens et al. (2007) 提出基于 EM 的估计策略，并通过模拟发现它在数值上非常令人满意且稳定。

### 16.7.1 分类

可以把受试者归入拟合模型的各个潜在亚组。由 LCMM 的结构决定，总体按潜在亚组的划分依赖于观测测量值的个数。后验概率为

$$
\pi_{ik}=\frac{\pi_k f_{ik}(\mathbf{y}_i^o,d_i\mid\boldsymbol{\theta},\boldsymbol{\psi},\boldsymbol{\alpha})}
{\sum_{k=1}^{g}\pi_k f_{ik}(\mathbf{y}_i^o,d_i\mid\boldsymbol{\theta},\boldsymbol{\psi},\boldsymbol{\alpha})},
$$

受试者被归入后验概率最大的成分。分类要谨慎：若两个或更多后验概率几乎相等，其中一个是最大值，分类就近乎随机，误分类很可能发生。因此，与其只看分类结果，不如完整检视后验概率；此外可以改变 $g$，考察分类对亚组数目的敏感性。

### 16.7.2 抑郁试验的分析

Beunckens et al. (2007) 用含固定截距、治疗指示、基线 HAMD17、时间线性项与二次项、治疗×时间交互的模型。两成分 LCMM 中，这些固定效应对两个潜在亚组相等。测量误差独立，均值为 0、方差为 $\sigma^2$。测量模型含共享截距 $b_i$，它服从 $g$ 个正态分布的混合，均值不同（$\mu_1,\dots,\mu_g$）、方差相等（$d^2$）。

退出模型两个版本：

$$
\mathrm{logit}\,[g_{ij}(\mathbf{w}_{ij},b_i,q_{ik})]
=\gamma_{0,k}+\gamma_{1,k}t_j, \tag{16.26}
$$

$$
\mathrm{logit}\,[g_{ij}(\mathbf{w}_{ij},b_i,q_{ik})]
=\gamma_{0,k}+\gamma_{1,k}t_j+\lambda b_i. \tag{16.27}
$$

$t_j$ 是第 $j$ 次访视。由于混合模型框架下经典似然比检验评估成分数目并不有效（McLachlan and Peel 2000），用 AIC 与 BIC 作非正式评估。原书表 16.17：

| 模型 | 退出模型 | $g$ | 参数个数 | $-2\ell$ | AIC | BIC |
|---|---|---:|---:|---:|---:|---:|
| 1 | (16.26) | 1 | 10 | 4676.07 | 4696.08 | 4727.44 |
| 2 | (16.26) | 2 | 14 | 4662.37 | 4690.37 | 4734.27 |
| 3 | (16.26) | 3 | 18 | 4662.03 | 4698.03 | 4754.48 |
| 4 | (16.27) | 1 | 11 | 4669.12 | 4691.12 | 4725.61 |
| 5 | (16.27) | 2 | 15 | 4662.02 | 4692.02 | 4739.06 |

当退出模型为 (16.26) 时，AIC 选取两潜在亚组（模型 2），BIC 偏爱共享参数模型（模型 1）。当退出模型为 (16.27) 时，两个信息准则都选择共享参数模型（模型 4）。模型 1 的退出模型不依赖共享截距，退出与测量独立，得到 MCAR；模型 2 通过潜在亚组把退出与测量联系起来（NMAR）。总体而言，AIC 偏爱模型 2，BIC 选中模型 4。

两成分 LCMM 的参数估计（标准误）见原书表 16.18。170 名患者分成 79 与 91 两组（图 16.15）。第一组 HAMD17 较低，且随时间继续下降（改善）；第二组相对基线的变化高于第一组，变化在 0 上下波动，剖面大致时间恒定。两组在平均基线 HAMD17 上无差别，也不随治疗变化。Beunckens et al. (2007) 把两组标为**急性抑郁**与**慢性抑郁**。两组在退出模式上不同：第一组主要包含完成研究者（62 人），另一组有 17 人较晚退出；第二组有 44 人退出，许多人较早退出。急性组患者较年轻。

分类稳定性按表 16.19 的准则评估：只有 8 名患者属于「无法确定」；152 名患者的最大后验概率高于 0.60。

### 16.7.3 抑郁试验的敏感性分析

把 LCMM 用作敏感性分析工具。除两成分 LCMM 外，还考虑：

- BIC 选出的 SPM：共享截距，测量模型正态，退出基于式 (16.27)；
- Diggle–Kenward（DK）模型：多元正态测量 + logistic 退出，一次 MAR（$\psi_2=0$），一次允许 NMAR；
- PMM：与 DK 同形式，但对每个退出模式各有截距和斜率。

注意：LCMM 的分组是数据驱动的，PMM 则事先从退出分组出发。

主要关注末次访视的治疗效应。原书表 16.20：

| 模型 | 末次治疗效应（SE） | p | 治疗×时间（SE） | p |
|---|---:|---:|---:|---:|
| 潜类别混合模型 | −1.44 (0.91) | 0.114 | −0.52 (0.23) | 0.028 |
| 共享参数模型 | −1.69 (0.93) | 0.069 | −0.50 (0.24) | 0.035 |
| 模式混合模型 | −2.01 (1.20) | 0.096 | −0.55 (0.31) | 0.077 |
| MCAR≡MAR 选择模型 | −2.17 (1.25) | 0.082 | −0.58 (0.32) | 0.068 |
| NMAR 选择模型 | −2.16 (1.24) | 0.081 | −0.57 (0.31) | 0.068 |

末次治疗效应的 $p$ 值十分接近，介于 0.07 与 0.11 之间（表中 LCMM 为 0.114，略超出这一说法），对第 8 次访视的治疗效应得出相同结论。因此，这里的显著性结果对模型不敏感，结论更可信赖。但仍应注意：与任一选择模型或 PMM 相比，LCMM 与 SPM 的标准误减小了约 0.3 个单位，从而给出更准确的置信区间。

治疗×时间交互的敏感性更明显：各 $p$ 值在 0.05 上下摆动——LCMM 与 SPM 约 0.03，两个 DK 模型与 PMM 约 0.07。对 $p$ 值不应过度解读，但确实存在监管试验这类执行严格决策规则的场合。若治疗×时间交互是主要效应，LCMM 与 SPM 会宣称显著，而 SEM 与 PMM 都不足以支持这样的宣称。

### 交互演示：图 16.3　抑郁试验：五个模型的两类效应

```html
<div class="viz" data-viz>
  <div class="viz-head">
    <p class="viz-title">图 16.3　抑郁试验：五个模型的两类效应</p>
    <p class="viz-sub">点是估计值，横线是 95% 置信区间（估计 ± 1.96 SE）。绿色表示 p&lt;0.05，蓝色表示 p≥0.05。数值取自原书表 16.20（原书数值，本讲转录）。</p>
  </div>
  <div class="viz-body">
    <div class="viz-controls">
      <div class="ctl">
        <label for="f163-end">结局</label>
        <select id="f163-end">
          <option value="end">第 8 次访视治疗效应</option>
          <option value="int">治疗×时间交互</option>
        </select>
      </div>
    </div>
    <div id="f163"></div>
    <div class="viz-readout" id="f163-out"></div>
    <div class="viz-legend">
      <span class="item"><span class="swatch" style="background:var(--series-3)"></span>p &lt; 0.05</span>
      <span class="item"><span class="swatch" style="background:var(--series-1)"></span>p ≥ 0.05</span>
      <span class="item"><span class="swatch" style="background:var(--line-strong)"></span>零线</span>
    </div>
  </div>
</div>
<script>
(function () {
  function init() {
    var host = document.getElementById("f163");
    if (!host || !window.MDM) return;
    var names = ["潜类别混合模型", "共享参数模型", "模式混合模型", "MCAR≡MAR 选择模型", "NMAR 选择模型"];
    var data = {
      end: [
        { est: -1.44, se: 0.91, p: 0.114 },
        { est: -1.69, se: 0.93, p: 0.069 },
        { est: -2.01, se: 1.20, p: 0.096 },
        { est: -2.17, se: 1.25, p: 0.082 },
        { est: -2.16, se: 1.24, p: 0.081 }
      ],
      int: [
        { est: -0.52, se: 0.23, p: 0.028 },
        { est: -0.50, se: 0.24, p: 0.035 },
        { est: -0.55, se: 0.31, p: 0.077 },
        { est: -0.58, se: 0.32, p: 0.068 },
        { est: -0.57, se: 0.31, p: 0.068 }
      ]
    };
    var sel = document.getElementById("f163-end");
    var out = document.getElementById("f163-out");
    function draw() {
      var key = sel.value, rows = data[key];
      host.innerHTML = "";
      var xdom = key === "end" ? [-4.8, 0.6] : [-1.35, 0.12];
      var C = new MDM.Chart(host, {
        height: 330, margin: { top: 22, right: 26, bottom: 48, left: 170 },
        xDomain: xdom, yDomain: [0, 6], xTicks: 6,
        yTicks: 5, yTickValues: [1, 2, 3, 4, 5],
        yFormat: function () { return ""; }, yGrid: false,
        xLabel: key === "end" ? "末次治疗效应（HAMD17 变化）" : "治疗×时间交互",
        xFormat: function (v) { return MDM.fmt(v, 1); }
      });
      C.setScales(xdom, [0, 6]).axes();
      rows.forEach(function (r, i) {
        var y = i + 1, lo = r.est - 1.96 * r.se, hi = r.est + 1.96 * r.se;
        var col = r.p < 0.05 ? "var(--series-3)" : "var(--series-1)";
        C.text(C.m.left - 10, C.y(y), names[i], { anchor: "end", size: 12, color: "var(--ink)" });
        C.line([[lo, y], [hi, y]], { color: col, width: 2.5 });
        C.dots([[r.est, y]], { color: col, r: 5 });
        C.text(C.x(hi) + 6, C.y(y), "p=" + MDM.fmt(r.p, 3), { size: 10, color: "var(--ink-2)", mono: true });
      });
      C.vline(0, { color: "var(--line-strong)", dash: "4 4" });
      if (key === "end") {
        out.innerHTML = "末次治疗效应：五个估计都在 −2.2 到 −1.4 之间，p 值 0.069–0.114，全部大于 0.05。结论对模型不敏感；但 LCMM/SPM 的标准误约 0.9，选择模型约 1.25，前者的置信区间更窄。";
      } else {
        out.innerHTML = "治疗×时间交互：LCMM 与 SPM 的 p<0.05（绿色），PMM 与两个选择模型的 p>0.05（蓝色）。同一个数据、同一族模型，结论在 0.05 两侧摆动——这是本图要展示的模型敏感性。";
      }
    }
    sel.addEventListener("change", draw);
    draw();
  }
  (window.__viz = window.__viz || []).push(init);
})();
</script>
```

## 16.8 进一步的方法

模式混合模型可以就其自身价值考虑，也常被看作与选择模型形成有用对比的工具：或基于两种建模策略回答同一科学问题，或用 PMM 结果补充选择模型结果。PMM 在某些基于多重填补的敏感性分析中也起特殊作用。

PMM 的优点是严格说来只需对观测数据建模。但只要关注结局边际分布的某个方面（例如随时间的边际演变），就必须把未观测测量与观测测量放在一起建模。文献中的方法都建立在「缺失结局在观测结局条件下的条件分布」的极为具体的假定上，这指向 **PMM 的欠识别**（under-identification）：在一个模式内部，给定观测结局时不存在关于未观测结局的任何信息。出路有几条：

1. **参数外推**：认为拟合于观测数据的模型对同一模式中的缺失数据也成立；
2. **识别性限制**（Little 1993, 1994）：把不完全模式中不可估计的参数设为等于描述完成者分布的参数或其函数。

一些作者把欠识别视为缺点，但它也带来优点：假定必须表述得极为明确；PMM 有助于理解选择模型中敏感性的确切性质；PMM 能在敏感性分析中发挥重要作用。

连续结局的应用见 Verbeke, Lesaffre, and Spiessens (2001)、Michiels et al. (2002)；分类结局见 Michiels, Molenberghs, and Lipsitz (1999)。进一步文献包括 Cohen and Cohen (1983)、Muthén, Kaplan, and Hollis (1987)、Allison (1987)、McArdle and Hamagami (1992)、Little and Wang (1996)、Little and Yau (1996)、Hedeker and Gibbons (1997)、Hogan and Laird (1997)、Ekholm and Skinner (1998)、Molenberghs, Michiels, and Kenward (1998)、Verbeke and Molenberghs (2000)、Thijs et al. (2002)、Molenberghs and Verbeke (2005)。Rizopoulos, Verbeke, and Lesaffre (2007) 给出贝叶斯框架内的示例。Molenberghs, Michiels, Kenward, and Diggle (1998) 与 Kenward, Molenberghs, and Thijs (2003) 研究了选择模型与 PMM 的关系：前者给出 MAR 的 PMM 对应形式，后者说明如何构造使退出不依赖未来时间点的 PMM。

> **原书交叉引用错位**：16.8 节说「第 18 章讨论半参数、第 19 章贝叶斯、第 20 章多重填补、第 21 章专家意见」，但本书第 5 部分实际是第 16–20 章（17 半参数、18 贝叶斯、19 MI、20 专家意见）。16.1 节的交叉引用是正确的。这是原书内部编号不一致，列入问题记录。

## 16.9 结语

第一，本章强调不完全数据建模的复杂性。五个一般性问题早在 MAR 之下就会出现：

1. 观测特征与期望特征的关系变得纷乱，因为我们只部分观测数据，而模型描述全部数据；
2. 正态分布中均值参数与方差参数的独立性丧失，敏感性增大；
3. 一旦缺失机制不是 MCAR，OLS 与 ML 的一致性丧失；
4. 偏差与信息准则不能像完整数据那样使用；
5. 若干模型可以使观测数据的自由度饱和，却对完整数据给出不同拟合，从而导出不同推断。

第二，模型评估应分两步：先仔细评估模型对观测数据的拟合，再处理结论对未观测数据的敏感性。第一步应确保评估在允许的情形 (b) 或 (d) 下完成，避开 (c) 的「拿苹果比橘子」。不完全数据建模必然包含无法从观测数据评估的部分；一个退出模型是否可接受，不能仅靠机械的模型构建练习判定。仔细考虑模型的合理程度可以部分消除随意性；应尽可能利用背景信息、先验知识与协变量信息。没有任何单一分析能给出完全不以任何方式依赖不可检验假定的结论。

第三，任何不完全数据分析都应辅以精心设计且与背景相关的敏感性分析。这与 ICH E9 指南（1999）以及 NRC 关于临床试验中不完全数据的报告（Little et al. 2010）的立场一致。第一类敏感性分析考察一组模型：非参数界、一族已识别模型、或过度设定模型得到的区间。随后是无可知区间、全局影响与局部影响；共享参数框架下的敏感性分析；以及用 LCMM 这类灵活模型评估常规子模型的敏感性。这一汇集并不穷尽；第 17–20 章在不同范式下继续讨论。

## 教学补充 16.A　为什么「拟合相同、预测不同」是可能的

这一节把 16.4–16.5 的核心代数摊开。只看两个二元问题。完整数据有 16 个格，观测数据只有 9 个格，因为：

- 两问都缺失的格把 4 个完整格合并成 1 个；
- 只缺一个问题的格各把 2 个完整格合并成 1 个（两问各 2 个格）。

θ 只用到完整格中 $J_1=1,J_2=1$ 的那些格。用表 16.3 的计数，θ 可以写成

$$
\theta=\frac{1}{2074}\Bigl(1439+159\,u_5+144\,u_7+136\,u_9\Bigr),
$$

其中：

- $u_5=\Pr(\text{出席 YES}\mid\text{独立 YES、出席缺失})$；
- $u_7=\Pr(\text{独立 YES}\mid\text{出席 YES、独立缺失})$；
- $u_9=\Pr(\text{两问都 YES}\mid\text{两问都缺失})$。

这三个 $u$ 就是**敏感性参数**的雏形。观测数据只告诉你们它们的取值范围是 $[0,1]$，不告诉你们具体值。不同的模型给出不同的 $u$：

- **非参数界**：令 $u_5,u_7,u_9$ 取 0 或 1。悲观界 $1439/2074=0.694$；乐观界 $(1439+159+144+136)/2074=0.905$。
- **MCAR / BRD1**：$u_5,u_7,u_9$ 由观测到的条件分布决定。观测数据中，两问都观测者的独立 YES 比例是 $(1439+78)/1549=0.979$，出席 YES 比例是 $(1439+16)/1549=0.939$。若把这两个条件分布外推到缺失格，就得到接近 0.892 的估计。
- **BRD4 / BRD7 / BRD8**：允许缺失依赖未观测回答，$u$ 可以远离观测条件分布。例如 BRD8 给出 θ=0.741，对应更小的 $u_5$（出席缺失者更可能不投票）。
- **BRD6–BRD9**：都是饱和模型，观测拟合完全相同，但通过不同的 $u$ 组合给出 0.741–0.867 的 θ。

这就是「同一个观测拟合、不同的完整数据预测」的全部秘密：**观测似然只约束 9 个格，而 θ 依赖 16 个格；模型用不同的假定把 9 个格拆成 16 个格**。MAR 是一种特定的拆法，NMAR 是另一种。数据不能在这些拆法之间作出选择。

> **教学补充，不是原书内容**：原书没有把 $u_5,u_7,u_9$ 单独写出来；这里为了把「不可知」变成可手算的量，做了这个分解。它不改变原书的任何结论，只是把 16.5.1 的敏感性参数具体化。

## 教学补充 16.B　三条敏感性分析路线的位置

| 路线 | 代表工具 | 需要的输入 | 输出 | 本讲对应 |
|---|---|---|---|---|
| 多个 NMAR 模型并列 | BRD1–BRD9、GSPM 子模型 | 一族可解释的缺失机制 | 估计的范围 | 16.4–16.6 |
| 主模型 + 扰动 | 模式混合、识别性限制、$\delta$ 调整 | 一个主模型 + 偏离方向 | 转折点、区间 | 第 15 讲、16.8 |
| 过度设定模型 / 区间 | 模型 10–12、不可知区间 | 敏感性参数网格 | II / IU | 16.5.1 |
| 个体影响 | 全局/局部影响 | 拟合模型 + 扰动方向 | $C_i$、$h_{\max}$、Cook 距离 | 16.5.2–16.5.7 |

三条路线不是互斥的。原书在 SPO 案例上把四条都用了一遍，结论互相印证：乐观情形更合理，悲观情形由少数强影响格驱动。

## 案例：斯洛文尼亚民意调查的完整敏感性分析

这个案例把本章的主要工具串起来。

**背景与估计目标**：2074 名受访者，θ = 在独立与出席两问上都答 YES 的比例。政治决定把「不参加投票」视为有效 NO。

**第一步：非参数界与标准分析**。悲观界 0.694，乐观界 0.905；完整病例 0.928，可用病例 0.929——两者都越界，因为它们丢掉了「不参加 = NO」的信息。MAR（两问）0.892，MAR（三问）0.883，NMAR 0.782。公投实际结果 0.885。

**第二步：BRD 模型族**。九个模型的 θ 从 0.741 到 0.892。BRD6–BRD9 的观测拟合完全相同（$-2\ell=4862.12$），θ 却从 0.741 到 0.867。这说明：观测数据无法区分这些模型；必须看它们对完整数据的预测。

**第三步：MAR 对应模型**。每个 NMAR 模型都有一个 MAR 对应模型，观测拟合相同，θ 接近 0.892。因此「NMAR 模型拟合得好」不能作为支持 NMAR 的证据；反过来，「MAR 对应模型也拟合得好」也不能作为支持 MAR 的证据。

**第四步：不可知区间**。模型 10–12 的 II 分别为 [0.762,0.893]、[0.766,0.883]、[0.694,0.905]；IU 分别为 [0.744,0.907]、[0.715,0.920] 等。模型 12 几乎重现非参数区间，尽管只用了 2 个敏感性参数（饱和需要 7 个）。

**第五步：影响分析**。全局影响显示 BRD4 对第 3、5 格敏感；局部影响显示 BRD1→BRD4 的峰值在第 6 格（独立 NO、出席缺失，32 人）。一个数目不大却影响很强的格，既要为走向悲观情形负责，也要为悲观的程度负责。

**结论**：乐观情形（MAR 对应模型或 BRD 中的乐观一类）是公投过程实际起作用机制的合理描述；悲观情形与其乐观对应模型颇为不同，只是由于一个或少数几个强影响格才构成合理情形。公投结果 0.885 落在乐观情形附近，支持这一判断。

## R 复算

以下输出由 `code/chapter-16.R` 在 R 4.6.0 + nlme 下实际运行（exit 0）。第 1、2 节使用原书表 16.3 的 9 个格计数；第 3 节使用 `nlme::Orthodont`（Pothoff–Roy 原始数据），删失方案是教学构造。原书部分拟合用 SAS NLMIXED，本机没有 SAS，讲义不假装运行。

```text
== 1. 斯洛文尼亚民意调查：非参数界、完整病例与 BRD 模型 ==
总样本 2074；两问都观测 1549；只观测独立 191；只观测出席 198；两问都缺失 136

完整病例 theta = 0.9290（1439/1549）
可用病例 theta = 0.9290（在只含两问的表中与完整病例相同；原书 0.929 的三问口径无法由此表复算）
非参数悲观界 0.6938、乐观界 0.9055（原书 [0.694, 0.905]）

BRD 模型：结构、参数个数、-2logL、theta、delta 法 95% CI
模型 结构（按正文 j1=独立, j2=出席） #par     -2logL    theta             95% CI
BRD1   (alpha, beta)                 6    4990.59   0.8920  [0.878, 0.906]
BRD2   (alpha, beta_j1)              7    4934.86   0.7651  [0.674, 0.856]
BRD3   (alpha_j2, beta)              7    4926.20   0.8439  [0.806, 0.882]
BRD4   (alpha, beta_j2)              7    4934.86   0.8843  [0.869, 0.900]
BRD5   (alpha_j1, beta)              7    4926.20   0.8814  [0.866, 0.897]
BRD6   (alpha_j1, beta_j1)           8    4862.12   0.7643  [0.703, 0.825]
BRD7   (alpha_j2, beta_j2)           8    4862.12   0.8185  [0.788, 0.849]
BRD8   (alpha_j1, beta_j2)           8    4862.12   0.8674  [0.850, 0.885]
BRD9   (alpha_j2, beta_j1)           8    4862.12   0.7414  [0.671, 0.812]
说明：BRD6-BRD9 的 -2logL 完全相同（4862.12），参数个数也相同，
      但 theta 从 0.741 到 0.867 —— 这就是「拟合相同、实质结论不同」。
      与原书表 16.6 对读时要注意：表中行标签的 j1/j2 与 16.2.2 节正文相反，
      把表中 (alpha_{j1},beta_{j1}) 等标签按 j1<->j2 对调后才能与本表对上。

MAR 对应模型（式 16.2-16.3 的 PMM 替换；教学实现）：
模型   原 theta   MAR 对应 theta
BRD1     0.8920       0.8920
BRD2     0.7651       0.8742
BRD3     0.8439       0.8871
BRD4     0.8843       0.8907
BRD5     0.8814       0.8901
BRD6     0.7643       0.8741
BRD7     0.8185       0.8843
BRD8     0.8674       0.8893
BRD9     0.7414       0.8749
说明：原书表 16.6 的 theta_MAR 列几乎是常数 0.8915/0.8919；本实现给出
      0.874-0.891 的范围，无法逐位复现。差异来自 h(.) 的具体取法，原书没有
      给出逐步数值细节；表中 theta_MAR 数值按原书转录，不冒充本实现结果。

== 2. 局部影响：把 BRD1 沿 BRD4 方向扰动 ==
格   组成                     C_i
1    1 两问都观测 YES/YES    0.000
2    2 两问都观测 YES/NO    0.000
3    3 两问都观测 NO/YES    0.000
4    4 两问都观测 NO/NO     0.000
5    5 独立 YES、出席缺失    0.000
6    6 独立 NO、出席缺失    0.009
7    7 独立缺失、出席 YES    0.000
8    8 独立缺失、出席 NO     0.000
9    9 两问都缺失           0.000
峰值在第 6 格（6 独立 NO、出席缺失），与原书图 16.9(a) 的峰值位置一致。
注意：原书正文把该格描述成「出席 NO、独立缺失」（第 8 格），
      与表 16.3 的编号和图形峰值不一致；本复算按表 16.3 的编号。

全局影响一步近似（BRD4，按格计）：
  格 1  CD*.n =  0.322
  格 2  CD*.n =  0.665
  格 3  CD*.n =  0.992
  格 4  CD*.n =  0.930
  格 5  CD*.n =  0.923
  格 6  CD*.n =  0.984
  格 7  CD*.n =  0.665
  格 8  CD*.n =  0.581
  格 9  CD*.n =  0.934
说明：第 3、5 格的一步 Cook 距离最大，与原书 16.5.2 节「向第 3 格加入或从
      第 3、5 格删除一个观测对 BRD4 影响很大」的方向一致。

== 3. 正畸生长数据：模型比较与增广数据检查 ==
完整数据：模型 1  -2logL 416.51（18 参数，原书 416.5，18 参数）
          模型 7  -2logL 428.64（6 参数，原书 428.6，6 参数）
          AIC：模型 1 452.51，模型 7 440.64；BIC：模型 1 500.79，模型 7 456.73
模型 7 的固定效应（SE）：
               Value Std.Error t-value p-value
(Intercept)   16.341     0.981  16.650   0.000
age            0.784     0.078  10.057   0.000
SexFemale      1.032     1.538   0.671   0.504
age:SexFemale -0.305     0.122  -2.495   0.014

教学删失：9 个年龄 10 观测缺失（5 男 + 4 女）；10 岁时剩 11 男、7 女
共同 CS 协方差（模型 1a）：-2logL 398.18，10 参数
性别特异 CS 协方差（模型 1b）：-2logL 379.80，12 参数
LR = 18.38，df = 2，p = 0.0001（原书 p = 0.0003）

增广数据均值：男 22.88/23.54/25.72/27.47，女 21.18/21.97/23.09/24.09
20 个模拟完整数据集的均值：女 10 岁 mean 21.82，range [20.77, 23.30]
增广数据的女 10 岁均值 21.97 在模拟分布中的位置：13/20 低于它
说明：本删失方案是教学构造，不是原书删掉的 9 个观测；因此女童 10 岁均值
      没有像原书图 16.7(a) 那样明显偏低。可复现的是方法链条与 LR 结论，
      不是原图的数值。
```

### 结果解读

1. **BRD 模型的 $-2\log L$ 与 θ 对上了表 16.6**，但行标签需要对调。这是本讲最值得记住的「对表」教训：不要假设书中的下标约定在你读到的地方与表格一致。
2. **BRD6–BRD9 的 $-2\ell$ 完全相同**，θ 却跨越 0.741–0.867。这不是数值巧合，而是「观测数据饱和」的必然结果：四个模型都完美拟合 9 个观测格，但它们对 16 个完整格的拆分方式不同。
3. **MAR 对应模型**的构造在本实现中给出 0.874–0.891，而不是表中的常数 0.8915/0.8919。原书没有给出 $h(\cdot)$ 的逐步数值细节；本讲如实标为「不可逐位复现」，不拿自己的数值冒充原书数值。
4. **局部影响的峰值在第 6 格**，与原书图 16.9(a) 一致；但原书正文把第 6 格描述成「出席 NO、独立缺失」，按表 16.3 那是第 8 格。图形、表格、正文三者中，前两者一致，正文的格描述有误。
5. **正畸数据的模型 1/7 复算与表 16.1 完全一致**，说明数据与模型口径正确；删失后的 LR 检验与原文同向（$p=0.0001$ vs 0.0003），但增广数据检查没有复现图 16.7(a)。原因是我们不知道原书删掉的 9 个观测；这一项只能标为「方法可复现、数值不可复现」。

## 练习

<div class="exercise">
<div class="ex-num">练习 16.1　手算非参数界</div>
<p>用表 16.3 的 9 个格计数，写出 θ 的非参数悲观界与乐观界，并说明哪些格对乐观界有贡献、哪些没有。为什么第 6 格（独立 NO、出席缺失）不能对乐观界有贡献？</p>
<details><summary>展开答案</summary>
<div><p>悲观界把所有不确定格都当作 NO：θ_min = 1439/2074 = 0.6938。乐观界把所有「可能是 YES」的不确定格都当作 YES：第 5 格（独立 YES、出席缺失，159）、第 7 格（独立缺失、出席 YES，144）、第 9 格（两问都缺失，136）可以贡献；第 6 格（独立 NO、出席缺失，32）与第 8 格（独立缺失、出席 NO，54）不可能贡献，因为独立或出席已经是否。θ_max = (1439+159+144+136)/2074 = 1878/2074 = 0.9055。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 16.2　完整病例为什么越界</div>
<p>完整病例估计 θ=0.928，可用病例 0.929（原书三问口径），都高于乐观界 0.905。这是否说明计算错了？请用「政治决定把不参加投票视为有效 NO」解释。</p>
<details><summary>展开答案</summary>
<div><p>没有算错。完整病例只保留回答了全部三个问题的人，丢掉了「不参加投票」的人；而政治决定把不参加视为有效 NO。丢掉这些人相当于把一部分本应算作 NO 的票从分母中删除，剩下的人中 YES 比例自然偏高，因此可以越出「使用全部可用数据」的非参数界。非参数界只适用于使用全部可用数据的估计量，不适用于基于数据子集的估计量。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 16.3　写出 9 格似然</div>
<p>设 $p_{j_1j_2}$ 是完整数据中两个反应的联合概率，$q_{r_1r_2|j_1j_2}$ 是给定反应时的缺失模式概率。写出 9 个观测格各自的概率表达式，并说明为什么第 5 格是 $\sum_{j_2}p_{1j_2}q_{10|1j_2}$。</p>
<details><summary>展开答案</summary>
<div><p>两问都观测的 4 个格：$p_{j_1j_2}q_{11|j_1j_2}$。第 5 格（独立 YES、出席缺失）：独立回答已知为 $j_1=1$，出席回答 $j_2$ 未观测，因此对 $j_2$ 求和：$\sum_{j_2}p_{1j_2}q_{10|1j_2}$。第 6 格类似，$j_1=2$。第 7、8 格对 $j_1$ 求和。第 9 格对 $j_1,j_2$ 都求和：$\sum_{j_1,j_2}p_{j_1j_2}q_{00|j_1j_2}$。θ = $p_{11}$。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 16.4　饱和模型的同一拟合</div>
<p>解释为什么 BRD6、BRD7、BRD8、BRD9 的 $-2\log L$ 完全相同，但 θ 不同。这里「饱和」饱和的是观测数据还是完整数据？</p>
<details><summary>展开答案</summary>
<div><p>这四个模型都有 8 个参数，而观测数据有 9 个格、8 个自由度，因此都能完美拟合观测数据，$-2\ell$ 相同。它们饱和的是**观测数据**，不是完整数据；完整数据有 16 个格、15 个自由度。四个模型用不同的缺失机制参数化把 9 个观测格拆成 16 个完整格，所以 θ 不同。这正是 16.4.1 第五个问题。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 16.5　构造一个 MAR 对应模型</div>
<p>考虑一个 $2\times2$ 表，$Y_1,Y_2$ 都是二元，只有 $Y_2$ 可能缺失。设观测到：$(Y_1,Y_2)=(1,1)$ 有 60 人，$(1,0)$ 有 20 人，$(0,1)$ 有 15 人，$(0,0)$ 有 5 人；另有 30 人 $Y_1=1$、$Y_2$ 缺失。写出一个 MAR 模型下的完整表，并说明为什么 MAR 假定把「$Y_2$ 缺失者的 $Y_2$ 分布」固定为观测到的条件分布。</p>
<details><summary>展开答案</summary>
<div><p>观测到的 $Y_2=1$ 的条件概率（在 $Y_1=1$ 中）是 $60/(60+20)=0.75$；在 $Y_1=0$ 中是 $15/(15+5)=0.75$。MAR 假定缺失不依赖未观测的 $Y_2$，所以 30 名 $Y_1=1$、$Y_2$ 缺失者按 0.75/0.25 拆分：22.5 人补为 $Y_2=1$，7.5 人补为 $Y_2=0$。完整表中 $Y_1=1,Y_2=1$ 为 82.5，$Y_1=1,Y_2=0$ 为 27.5。注意：这是一个假定，不是数据能验证的事实；若缺失依赖 $Y_2$，同样的观测数据会给出不同的拆分。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 16.6　局部影响的峰值</div>
<p>本讲 R 复算中 BRD1→BRD4 的局部影响峰值在第 6 格（独立 NO、出席缺失，32 人），而不是人数更多的第 5 格（独立 YES、出席缺失，159 人）。为什么人数少反而影响大？</p>
<details><summary>展开答案</summary>
<div><p>局部影响度量的不是「人数多少」，而是「这一格的对数似然对扰动方向有多敏感」。BRD4 允许出席缺失依赖出席回答；第 6 格的人独立回答是 NO，人数虽少，但其似然贡献在 β 方向上的曲率大，因此对把 BRD1 推向 BRD4 的作用强。第 5 格人数多，但它的反应组合与整体模式更一致，扰动方向上的相对敏感度反而小。原书也强调：影响分析要找的是「有能力把结论推向更复杂机制」的观测，不是简单的频数排序。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 16.7　II 与 IU 的区别</div>
<p>用一句话区分不可知区间（II）与不确定区间（IU）。为什么模型 12 的 II 几乎等于非参数界，而它的 IU 可能更宽？</p>
<details><summary>展开答案</summary>
<div><p>II 只反映「不可知」：在给定模型与敏感性参数网格下，与观测数据相容的 θ 的取值范围，不含抽样误差。IU 把「不精确性」也包进来：对 II 中每一点构造置信区间，再取并集。模型 12 的敏感性参数取得足够大，使 II 接近非参数界；但每个网格点上的估计仍有抽样误差，所以 IU 会更宽。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 16.8　完整序列的间接影响</div>
<p>Diggle–Kenward 模型中，完整序列（没有退出）的 $C_i(\theta)=0$，但原书说完整序列仍可以有间接影响。请解释「直接」与「间接」的区别，并举出大鼠数据中的一个例子。</p>
<details><summary>展开答案</summary>
<div><p>直接影响来自式 (16.14)：只有发生退出的时点才会在 $\partial^2\ell/\partial\theta\partial\omega$ 中产生非零项，所以完整序列对 θ 的直接影响为零。间接影响是：完整序列可以强烈影响退出模型参数 $\psi$，而 $\psi$ 又通过条件期望 $\lambda(y_{id}\mid h_{id})$ 改变未观测测量的预测，进而改变测量模型参数及其函数。大鼠数据中，10、16、35、41 号大鼠的剖面完整、数值较高，$C_i(\psi)$ 很大；把它们的反应值整体上移 20 个单位后，$C_i(\alpha)$ 与 $C_i(\psi)$ 仍能捕捉到它们。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 16.9　为什么 γ_k 不可识别</div>
<p>在甲真菌病的 GSPM 情形 6 中，$\gamma_k$ 不可识别。请说明它连接的是哪两个量，为什么这两个量之间的关系永远无法从数据观测到。把 $\gamma_k$ 当作敏感性参数使用，具体怎么做？</p>
<details><summary>展开答案</summary>
<div><p>$\gamma_k$ 是随机效应 $k_i$ 的尺度因子；$k_i$ 连接缺失过程与「在观测值给定条件下的缺失观测值」。后者永远未被观测到，因此 $\gamma_k$ 无法从数据识别。敏感性分析的做法：在 $\gamma_k$ 的网格上取值，对每个值拟合模型，基于拟合模型对缺失值做多重填补，再用填补数据重新拟合，最后把不同填补的推断汇总；看主要结论（治疗效应、时间效应、交互）的 $p$ 值是否随 $\gamma_k$ 大幅变化。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 16.10　向监管者报告哪个结论</div>
<p>抑郁试验中，末次治疗效应的 $p$ 值在 0.069–0.114 之间，治疗×时间交互的 $p$ 值在 0.028–0.077 之间。假设你是申办方的统计师，主要终点是末次治疗效应，交互作用是次要终点。你会如何向监管者报告？请分别讨论「模型选择」与「敏感性分析」的角色。</p>
<details><summary>展开答案</summary>
<div><p>末次治疗效应在五个模型下都不显著（$p>0.05$），结论对模型不敏感，可以作为主分析报告，并说明标准误在 LCMM/SPM 下更小、在选择模型/PMM 下更大。交互作用在 LCMM/SPM 下显著、在 PMM/选择模型下不显著，属于模型敏感结论；不应把某一个模型的 $p<0.05$ 当作确证，而应把五个模型的结果一并报告，说明结论依赖模型对缺失机制的假定。监管沟通中，敏感性分析不是「挑一个显著的模型」，而是展示结论在合理模型范围内的稳定性；这里交互作用不满足稳定性，应谨慎表述。</p></div>
</details>
</div>

## 英汉术语

| 中文 | English | 说明 |
|---|---|---|
| 敏感性分析 | sensitivity analysis | 同时考虑多个模型和/或使用诊断工具审视模型 |
| 预测分布 | predictive distribution | 给定观测数据后缺失数据的分布 |
| 统计不精确性 | statistical imprecision | 有限抽样带来的不确定性 |
| 统计不可知性 | statistical ignorance | 不完全性带来的残余不确定性 |
| 不可知区间 | interval of ignorance | 与观测数据相容的参数取值范围 |
| 不确定区间 | interval of uncertainty | 把不可知与不精确性合并的区间 |
| 敏感性参数 | sensitivity parameter | 不可识别、需在网格上取值的参数 |
| BRD 模型 | Baker–Rosenberger–DerSimonian model | 两个二元结局缺失数据的对数线性模型族 |
| MAR 对应模型 | MAR counterpart | 与给定 NMAR 模型观测拟合相同的 MAR 模型 |
| 全局影响 | global influence | 基于个案删除/加倍的 Cook 距离 |
| 局部影响 | local influence | 基于扰动方向法曲率的影响度量 |
| 似然位移 | likelihood displacement | 扰动前后对数似然之差的两倍 |
| 法曲率 | normal curvature | 影响图在扰动方向上的曲率 |
| 最大曲率方向 | $h_{\max}$ | 使局部影响最大的扰动方向 |
| Cook 距离 | Cook's distance | 参数估计变化的二次型度量 |
| 广义共享参数模型 | generalized shared-parameter model (GSPM) | 含多组随机效应的 SPM 框架 |
| 共享参数 | shared parameter | 同时进入测量与缺失过程的随机效应 |
| 潜类别混合模型 | latent-class mixture model (LCMM) | 用潜变量划分亚组的混合模型 |
| 后验分类 | posterior classification | 按后验概率把受试者归入亚组 |
| 模式混合模型 | pattern-mixture model (PMM) | 按缺失模式分层建模 |
| 选择模型 | selection model (SEM) | 对缺失机制直接建模 |
| 识别性限制 | identifying restriction | 把不可估计参数设为完成者参数的函数 |
| 参数外推 | extrapolation | 把观测数据的模型外推到缺失部分 |
| 完成数据检查 | completed-data check | Gelman et al. 的模拟-增广比较方法 |
| 观测数据饱和 | saturation at the observed level | 模型完美拟合观测格但对完整数据不同 |

## 易错点

- **把「模型对观测数据拟合好」当成「模型对缺失数据预测好」**。BRD6–9 都完美拟合观测数据，θ 却差 0.13。正确做法：把观测拟合与完整数据预测分开评估。
- **用 AIC/BIC 在饱和模型之间选模型**。当多个模型都饱和观测数据、$-2\ell$ 相同，AIC/BIC 无法区分它们对未观测数据的预测。正确做法：看完整数据层面的拟合或做敏感性分析。
- **把完整数据层面的模型期望与不完整数据直接比较**（图 16.5(c)）。这会把「样本量缩减」误当成「模型拟合差」。
- **直接检验 NMAR vs MAR**。每个 NMAR 模型都有观测拟合相同的 MAR 对应模型；没有额外假定时，二者不可检验。
- **把局部影响的大值当成 NMAR 的证据**。局部影响只说明「这些观测有能力把结论推向某个方向」，不说明真实机制就是 NMAR。
- **给未校准的影响度量设定绝对阈值**。式 (16.6) 改变单位就改变尺度；只能做相对比较，或用零假设分布辅助。
- **忘记完整病例/可用病例可能越出非参数界**。当估计量没有使用全部可用信息时，界不适用。
- **把统计不精确性与统计不可知性混为一谈**。前者随样本量消失，后者不会。
- **假设 MAR 对应模型在所有软件实现中逐位相同**。原书没有给出 $h(\cdot)$ 的数值细节；本讲实现给出 0.874–0.891，而表中是 0.8915/0.8919。
- **按表 16.6 的行标签直接对应 16.2.2 节的下标**。表里的 $j_1/j_2$ 与正文相反；θ 只有对调后才能对上。
- **按 16.5.3 的正文描述找「第 6 格」**。正文说「出席 NO、独立缺失」，按表 16.3 那是第 8 格；图 16.9(a) 的峰值确实在第 6 格，但第 6 格是「独立 NO、出席缺失」。
- **把 $\gamma_k$ 的估计当成可识别的参数估计**。它不可识别；只能作为敏感性参数在网格上取值。
- **在 LCMM 中只看分类、不看后验概率**。后验概率接近相等时分类近乎随机；应报告后验概率分布并改变 $g$ 检查稳定性。
- **把 16.8 节的章节交叉引用当真**。那里说第 18/19/20/21 章，实际应为第 17/18/19/20 章。

## 原书问题记录

1. **译本页眉用 PDF 物理页**：本章译本元信息写「原书第 350–403 页」，这是 PDF 物理页；纸书印刷页是 325–378（偏移 25）。本讲引用一律用印刷页。
2. **表 16.6 的下标约定与正文相反**：16.2.2 节正文定义 $j_1$=独立、$j_2$=出席；表 16.6 的行标签只有把 $j_1/j_2$ 对调后才能与 θ 对上。本讲 R 复算的 $-2\log L$ 与表逐位一致，证明是标签问题而非数据问题。
3. **16.5.3 的格描述与表 16.3 不一致**：正文说 BRD1 vs BRD4 的峰值格是「出席 NO、独立缺失」，但表 16.3 中那是第 8 格；图 16.9(a) 的峰值在第 6 格，第 6 格是「独立 NO、出席缺失」。同一段还说「出席 YES、独立缺失（第 5 格）」，按表 16.3 那是第 7 格。
4. **16.1 说「四个引例」，16.2 实际有五个**：PDF 原文 "four motivating datasets"，但 16.2.1–16.2.5 列了正畸、SPO、大鼠、甲真菌病、抑郁五个。
5. **16.8 的章节交叉引用整体错位一位**：说半参数是第 18 章、贝叶斯第 19 章、MI 第 20 章、专家意见第 21 章；实际应为 17、18、19、20。16.1 的引用是正确的，同一章内自相矛盾。
6. **表 16.10 模型 12 的 IU 列在 PDF 文本中缺失**：提取文本只到 II [0.694, 0.905]，IU 值未印出/未提取。本讲不补造该数值。
7. **表 16.20 的 LCMM $p$ 值与正文范围不符**：正文说末次治疗效应 $p$ 值「介于 0.07 与 0.11 之间」，表中 LCMM 为 0.114，略高于 0.11。
8. **表 16.18 的组别标签疑似笔误**：第二组的「Time Group 1 : $\gamma_{1,2}$」被标成 Group 1，按上下文应为 Group 2。
9. **参考文献卷号问题**：Kenward and Molenberghs (1998) 标 "Statistical Science 12, 236–247"；Statistical Science 第 12 卷对应 1997 年，1998 年应为第 13 卷。未逐页核对原刊，仅记录疑点。
10. **Vach and Blettner (1995) 的卷号问题**：标 "Statistics in Medicine 12, 1315–1330"；第 12 卷对应 1993 年。第 15 讲也记录过同一疑点。
11. **Tsonaka, Verbeke, and Lesaffre (2008) 的卷号问题**：标 "Biometrics 65, 81–87"；2008 年与第 65 卷（2009）不一致。未核对原刊。
12. **原书图未复制**：本讲所有图都是自绘；图 16.1、16.2、16.4、16.5、16.7、16.8、16.9、16.12–16.15 均未复制原图，只重绘关键数值或示意。
13. **受试者级数据未给出**：甲真菌病、大鼠、抑郁试验的数据原书没有附；本讲只转录表格，R 复算只覆盖 SPO 与正畸数据。
14. **正畸删失的 9 个观测未列出**：Little and Rubin (2002) 删掉哪 9 个观测原书没有给出；本讲按「10 岁剩 11 男 7 女」的线索构造删失，因此图 16.7(a) 的数值不可复现。
15. **局部影响 $C_i$ 的绝对尺度未校准**：原书图 16.9 的纵轴到 9 或 18，本讲 R 复算的 $C_i$ 最大约 0.009；两者不能直接比数值，只能比峰值位置与相对排序。原书自己也在 16.5.3 节说明该度量未校准。
16. **「五个模型 BRD6, BRD7, BRD8, BRD9, 与 BRD6(MAR)≡…」的措辞**：严格说是四个 BRD 模型加一个 MAR 对应类，原书写成「五个模型」，措辞不精确。

## 复习清单

- [ ] 我能用自己的话定义敏感性分析，并区分它与模型选择。
- [ ] 我能列出不完全数据模型评估的五个问题。
- [ ] 我能解释「观测数据饱和」与「完整数据饱和」的区别。
- [ ] 我能写出 BRD 模型的 $q_{r_1r_2|j_1j_2}$ 与 9 格似然。
- [ ] 我能手算 SPO 的非参数界、完整病例估计，并解释越界原因。
- [ ] 我能说明为什么 BRD6–9 的 $-2\ell$ 相同而 θ 不同。
- [ ] 我能按四步构造一个 MAR 对应模型。
- [ ] 我能区分不可知区间与不确定区间。
- [ ] 我能写出局部影响法曲率 $C_h$，并解释 $\Delta$、$\ddot L$、$h_{\max}$。
- [ ] 我能解释为什么完整序列没有直接影响、但可以有间接影响。
- [ ] 我能说明全局影响与局部影响各自的优缺点。
- [ ] 我能解释 GSPM 中哪些随机效应不可识别、为什么不可识别性有用。
- [ ] 我能描述甲真菌病敏感性分析的 $\gamma_k$ 网格 + 多重填补流程。
- [ ] 我能复述抑郁试验中 LCMM、SPM、PMM、SEM 的比较结果。
- [ ] 我能解释 AIC 与 BIC 在 LCMM 选择上的分歧。
- [ ] 我能说出 LCMM 分类为什么要看后验概率、为什么要改变 $g$。
- [ ] 我能指出表 16.6 的下标陷阱与 16.5.3 的格描述错误。
- [ ] 我能说明本讲 R 复算中哪些数字复现了原书、哪些没有，以及为什么。
- [ ] 我能用「9 格拆 16 格」的代数解释「拟合相同、预测不同」。
- [ ] 我能把本章工具放回第 15 讲的 $\delta$ 调整与第 19 讲的 MI 敏感性分析之间。

> **下一讲**：[第 17 章　敏感性分析：半参数视角](17-sensitivity-semi-parametric.html) —— 离开完全参数化的似然，改用影响函数、加权与双稳健工具，在更弱的模型假定下评估敏感性。
