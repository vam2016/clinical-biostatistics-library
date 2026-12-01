# 第 4 章　终点选择

> 第 3 章把「检验什么」与「用哪种推断语言」拆开了：点假设检验相等，区间假设检验落在可接受范围内；TST 对应 95% CI，TOST 对应 90% CI。第 4 章往前再走一步：**即使假设与区间都选对了，选哪个终点仍然会改变结论**。同一个数据集，按基线绝对变化、基线相对变化、绝对差应答者率或相对差应答者率分析，会得到不同的效应量、不同的方差、不同的非劣效界值，最终得到不同的样本量与检验效能。作者把这个问题概括为两句：哪一个终点在说真话？同一批受试者的数据，如何在不同的派生终点之间转化？
>
> 本章印刷 93–122 / PDF 116–145，译本 `chapter11.html`；没有随章 Appendix。原书有 1 幅图（Figure 4.1）与 12 张表（Tables 4.1–4.12）。本讲只重画 **3 幅教学图**，其余以表格转录、节选与文字说明为主。原书没有随书数据或程序；`code/chapter-04.R` 是教学实现，不是原书代码/SAS 输出。

**建议分三遍读**：第一遍读 4.1–4.3（问题是什么、四类派生终点、对数正态模型与六个假设）；第二遍读 4.4（检验统计量、效能、样本量、界值换算、表 4.4–4.9 的数值研究）；第三遍读 4.5–4.6（复合终点、治疗指数函数、条件概率与表 4.12）。4.5.2.3 的二元正态推导是全章数学密度最高的一段；如果第一次只读懂「p1 高、p2 可以低」，也算抓住了要点，公式可在第二遍补。

**图号提醒**：本讲的**图 4.1–4.3 是教程重画的教学图**，与原书 Figure 4.1 不对应。原书 Figure 4.1 是 2008–2016 年 FDA 肿瘤药物按终点批准的柱状图；本讲只用表 4.10 的文字与数字概括，并在图号处写「原书 Figure 4.1」，不复制原图。**表 4.1–4.12 是原书表格的转录或节选**；节选处会注明列数。

## 学习目标

学完这一讲，你应该能：

1. 区分**主要终点、派生终点**与**复合终点**，说出四类派生终点（绝对变化、相对变化、绝对差应答者率、相对差应答者率）；
2. 写出表 4.3 的 4×2 策略网格（I–VIII），并说明「终点 × 界值尺度」为什么会产生八个可预先指定的分析方案；
3. 写出对数正态模型，推出 $X_{ij}=\log(W_{2ij}-W_{1ij})$ 与 $Y_{ij}=\log((W_{2ij}-W_{1ij})/W_{1ij})$ 的正态分布；
4. 写出六个非劣效假设 (4.1)–(4.6)，指出 (4.1) 在印刷版中把 $\mu_{\Delta}$ 的符号写反；
5. 写出连续终点的检验统计量、效能函数与样本量公式 (4.7)–(4.12)，并说明单侧 $\alpha$ 与双侧 $\alpha$ 的差别；
6. 写出二分类应答者率的四个公式 (4.13)–(4.19)，理解 Slutsky 定理在这里做了什么；
7. 复算表 4.4 与表 4.5 的代表性单元格，解释「用 X 的样本量做 Y 的检验」为什么会让效能从 80% 掉到 40%–60%；
8. 用式 (4.20) 做界值换算：给定绝对差界值 $\delta_1$，求出使两个检验等效能的相对差界值 $\delta_2$；
9. 读懂表 4.6–4.9 的设计：样本量由哪个终点算、效能按哪个终点算，以及正文公式引用错位；
10. 说出肿瘤试验中 OS、RR、TTP、TSS 的 15 种复合终点组合，以及表 4.10 与 Figure 4.1 的监管含义；
11. 用表 4.11 说明不同终点导致的样本量差异（6213 vs 45 vs 351），并指出该表的假设方向问题；
12. 定义治疗指数 $I_i=f_i(\omega_i,e)$，写出用 p 值构造权重、线性指数、条件概率 $p_{1ij},p_{2ij}$ 的公式；
13. 推导 $p_{2ij}/p_{1ij}<1$ 的等价条件，并解释 $\rho=1,\sigma_1=\sigma_2/\tau$ 时「只取决于效应量、与权重无关」的结论；
14. 识别本章的原书问题：符号、阈值、表号、公式引用、表 4.10 的计数结构与 Figure 4.1 的年份/数量。

## 先修检查

这一讲假定你已经掌握第 1–3 讲的假设检验、区间估计与样本量语言，以及基本的对数正态、二项分布和多元正态。下面八项里哪一项不熟，先补哪一项。

| 概念 | 在哪讲过 | 一句话回顾 |
|---|---|---|
| 单侧检验与 $z_\alpha$ | 第 01 讲 1.2、第 03 讲 3.4 | 非劣效/等效默认单侧；$\alpha=5\%$ 时 $z_{0.95}=1.645$ |
| 效能与 $z_\beta$ | 第 01 讲 1.2.4 | 80% 效能对应 $z_{0.80}=0.842$；90% 对应 $z_{0.90}=1.282$ |
| 两样本样本量公式 | 第 01 讲、第 03 讲 3.6 | $n$ 与方差成正比、与效应量平方成反比 |
| 非劣效界值 | 第 02 讲 2.4.3、第 03 讲 3.2 | $H_0$ 把「差到不可接受」放在原假设一侧 |
| 对数正态分布 | 概率论基础 | 若 $X\sim\mathrm{lognormal}(\mu,\sigma^2)$，则 $\log X\sim N(\mu,\sigma^2)$ |
| 二项比例的正态近似 | 第 02 讲 2.5 | $\hat p$ 的方差 $p(1-p)/n$；大样本用 Slutsky |
| 二元正态与相关系数 | 概率论基础 | 条件分布仍是正态；相关系数 $\rho^*$ 不是原终点的 $\rho$ |
| 多重终点与 multiplicity | 第 01 讲 1.5、第 07 讲（后续） | 多个主要终点要控总体 I 类错误；本讲先不展开 |

**术语约定**：本讲把 **derived study endpoint** 译「派生研究终点」，把 **responder** 译「应答者」，把 **non-inferiority margin** 译「非劣效性界值」，把 **therapeutic index** 译「治疗指数」。注意「治疗指数」在本章不是毒理学的 therapeutic index（安全性与有效性的比值），而是作者构造的一个**多终点效用函数**；两者同名不同义，读文献时要看定义。

## 4.1 引言：同一批数据，四种「终点」

（印刷 93–95 / PDF 116–118）

### 4.1.1 问题从样本量开始

临床试验首先要有主要反应变量（primary response variable），也就是主要终点。终点一旦选定，治疗的可能结局、效应量、方差、界值和样本量就随之确定。作者指出一个常见但不被重视的做法：

- 样本量按**基线绝对变化**的预期效应计算；
- 数据收集后却按**基线相对变化**（百分比变化）分析；
- 或者按**应答者比例**分析（例如体重下降超过 5 lb 或 5% 的患者比例）。

这三种分析对象的尺度不同、方差不同、界值不同。若在一个终点上显著、在另一个终点上不显著，申办方与审评者就会争论「哪个终点在说真话」。作者没有给出判定真假的科学标准，而是把问题转化为：**不同终点之间能否转化？转化后效能与样本量如何变化？**

### 4.1.2 表 4.1：10 名女性受试者的体重数据

**表 4.1**（原书印刷 94 / PDF 117）：10 名女性受试者的治疗前、治疗后体重，以及绝对变化与相对变化。

| 受试者 | 治疗前 | 治疗后 | 绝对变化（lb） | 相对变化（%） |
|---|---:|---:|---:|---:|
| 1 | 110 | 106 | 4 | 3.6 |
| 2 | 90 | 80 | 10 | 11.1 |
| 3 | 105 | 100 | 5 | 4.8 |
| 4 | 95 | 93 | 2 | 2.2 |
| 5 | 170 | 163 | 7 | 4.1 |
| 6 | 90 | 84 | 8 | 8.9 |
| 7 | 150 | 145 | 5 | 3.3 |
| 8 | 135 | 131 | 4 | 3.0 |
| 9 | 160 | 159 | 1 | 0.6 |
| 10 | 100 | 91 | 9 | 9.0 |
| 均值 | 120.5 | 115.2 | 5.3 | 5.1 |
| SD | (30.5) | (31.53) | — | — |

按表 4.1 的印刷值：

- 平均绝对变化为 **5.3 lb**，平均相对变化为 **5.1%**；
- 若「体重下降超过 5 lb」定义为应答，应答率为 **40%**（4/10）；
- 若「体重下降超过 5%」定义为应答，应答率为 **30%**（3/10）。

**表 4.1 自身的算术不一致（原书问题第 59 条）**：第 6 名受试者印为 90→84，绝对变化应为 6，但表中印成 **8**；相对变化印成 **8.9%**，按 6/90 应为 **6.7%**。这一行的「8 / 8.9%」与同一行的治疗前/治疗后值不能同时成立。后果是：
- 末行平均绝对变化 5.3 lb 只能由前/后差值（第 6 行按 6 计）得到，逐行印出的变化之和却是 55（5.5 lb）；
- 末行平均相对变化 5.1% 只能由印出的 8.9% 得到，按前/后差值计算则为 **4.8%**（R 输出即为此值）。
所以 5.3 与 5.1 不是同一套逐行数值的汇总。本讲保留原书印刷值以便对照，但复算时以治疗前/治疗后原始值为准，并把 4.8% 作为可复算结果。

**阈值敏感性**：若把「超过 5 lb」改成「至少 5 lb」，绝对差应答者变成 6/10 = **60%**。表 4.2 的脚注正是写「基于绝对变化大于 5 lb 的应答率为 60%」，与正文的 40% 冲突。这不是算术错误，而是 **> 与 ≥ 的阈值没有写清**；本讲把它记作原书问题第 47 条。

### 4.1.3 表 4.2：样本量计算

**表 4.2**（原书印刷 95 / PDF 118）转录如下：

| 研究终点 | 临床有意义差异 | 所需样本量 |
|---|---|---:|
| 绝对变化 | 5 lb | 262 |
| 相对变化 | 5% | 146 |
| 应答者（基于绝对变化）¹ | > 5 lb | 12 |
| 应答者（基于相对变化）² | > 5% | 19 |

¹ 原书脚注写「基于绝对变化大于 5 lb 的应答率为 60%」。  
² 原书脚注写「基于相对变化大于 5% 的应答率为 30%」。

**可复算性警告**：表 4.2 没有给出计算所用的标准差、效应量、单/双侧口径、检验类型（平行 vs 配对）与分配比。仅凭本章文字无法逐格复算；本讲不把这些数字当作可核验的原书结果。用表 4.1 的绝对变化 SD≈2.83、δ=5.5、双侧 5%、80% 效能做两样本平行设计，每组只需约 4 例，与 262 相差一个数量级——说明表 4.2 背后是另一套未写出的参数。这是原书问题第 47 条之外的第二个缺口：**表 4.2 不可复现**。

### 4.1.4 本章路线与三个问题

作者在 4.1 末列出全章路线，但印刷版的节号引用有误（原书问题第 49 条）：

- 4.2 终点选择的临床策略；
- 4.3 不同终点之间的转化模型；
- 4.4 不同策略的比较（检验统计量、效能、样本量、界值换算、数值研究）；
- 4.5 治疗指数函数；
- 4.6 结语。

印刷版把数值研究写成 4.5、把治疗指数写成 4.6，实际是 4.4.3、4.5。读原文时以实际节号为准，不要按引言里的编号找。

本章反复问三件事：

1. **哪一个终点在说真话？** 作者没有给出科学判定，只指出监管要求预先指定主要终点，其他终点的阳性结果不能作为主要分析结果。
2. **同一批数据能否在不同终点之间转化？** 4.3 给出模型，4.4 给出界值换算。
3. **换终点后效能与样本量如何变化？** 4.4.3 的数值研究与 4.5 的治疗指数都是回答这个问题。

## 4.2 终点选择的临床策略

（印刷 95–96 / PDF 118–119）

### 4.2.1 四类派生终点

对同一个主要反应变量，常见的派生终点有四类：

1. **绝对变化**：$X_{ij}$，例如基线到终点的差值（endpoint change from baseline）；
2. **相对变化**：$Y_{ij}$，例如百分比变化；
3. **基于绝对变化的应答者比例**：$r_{A_j}$；
4. **基于相对变化的应答者比例**：$r_{R_j}$。

作者称它们为 **derived study endpoints**（派生研究终点），因为它们都由同一患者群体的原始数据派生。派生终点不是独立的新数据，但**不是同一个统计对象**：尺度、方差、界值、样本量都不同。

### 4.2.2 非劣效试验中的两种界值

若试验要确立试验治疗 T 相对阳性对照 R 的非劣效性，样本量还取决于非劣效界值。界值可以定义在：

- **绝对差尺度**：$\delta_1$；
- **相对差尺度**：$\delta_2$。

于是「4 类终点 × 2 类界值」产生 8 种临床策略。**表 4.3**（原书印刷 96 / PDF 119）转录如下（原书最后一个单元格印成 VII，按编号应为 VIII；见原书问题第 48 条）：

| 研究终点 | 绝对差界值 $\delta_1$ | 相对差界值 $\delta_2$ |
|---|---|---|
| 绝对变化 $E_1$ | I $=E_1\delta_1$ | II $=E_1\delta_2$ |
| 相对变化 $E_2$ | III $=E_2\delta_1$ | IV $=E_2\delta_2$ |
| 基于绝对变化的应答者 $E_3$ | V $=E_3\delta_1$ | VI $=E_3\delta_2$ |
| 基于相对变化的应答者 $E_4$ | VII $=E_4\delta_1$ | **VIII** $=E_4\delta_2$ |

作者对这张表的评论是：申办方会在方案阶段评估所有策略，选择最有利于成功的组合；监管机构则要求预先指定主要终点，其他终点的阳性结果不能替代。由此产生两个未解问题：

- 哪一个终点反映真实疗效？
- 同一批数据的不同派生终点之间，临床信息如何转化？

### 4.2.3 预先指定与「挑终点」

作者的态度很明确：**监管要求预先指定主要终点，本身没有科学或统计学论证**。从统计学看，预先指定是为了控制「先看结果再选终点」的 operating characteristic；但本章没有展开多重性代价，只把它作为一个制度事实。教学上要补一句：**预先指定主要终点是控制 I 类错误与防止 cherry-picking 的最低要求**；如果允许在四个派生终点与两种界值之间事后挑选，实际 α 会膨胀，不能再用单次检验的 5%。

## 4.3 终点之间的转化模型

（印刷 96–98 / PDF 119–121）

### 4.3.1 对数正态模型

设第 $j$ 组（$j=T,R$）第 $i$ 名受试者治疗前、治疗后的测量为 $W_{1ij},W_{2ij}$。作者假设：

$$
W_{1ij}\sim \mathrm{lognormal}(\mu_j,\sigma_{1j}^2),
$$

$$
W_{2ij}=W_{1ij}(1+\Delta_{ij}),\qquad
\Delta_{ij}\sim \mathrm{lognormal}(\mu_{\Delta j},\sigma_{\Delta j}^2).
$$

于是：

$$
W_{2ij}-W_{1ij}=W_{1ij}\Delta_{ij}
\sim \mathrm{lognormal}(\mu_j+\mu_{\Delta j},\ \sigma_j^2+\sigma_{\Delta j}^2),
$$

$$
\frac{W_{2ij}-W_{1ij}}{W_{1ij}}=\Delta_{ij}
\sim \mathrm{lognormal}(\mu_{\Delta j},\sigma_{\Delta j}^2).
$$

取对数：

$$
X_{ij}=\log(W_{2ij}-W_{1ij})\sim N(\mu_j+\mu_{\Delta j},\ \sigma_j^2+\sigma_{\Delta j}^2),
$$

$$
Y_{ij}=\log\!\left(\frac{W_{2ij}-W_{1ij}}{W_{1ij}}\right)\sim N(\mu_{\Delta j},\ \sigma_{\Delta j}^2).
$$

这里 $\sigma_j^2$ 在原书里是 $\sigma_{1j}^2$ 的简写；模型假设 $W_{1ij}$ 与 $\Delta_{ij}$ 独立，所以方差相加。**关键点**：绝对变化的均值包含治疗前的水平 $\mu_j$，相对变化的均值只包含变化参数 $\mu_{\Delta j}$。这就是「同一批数据、不同终点」的数学来源。

### 4.3.2 应答者比例

定义：

$$
r_{A_j}=\frac{\#\{x_{ij}>c_1,\ i=1,\dots,n_j\}}{n_j},
\qquad
r_{R_j}=\frac{\#\{y_{ij}>c_2,\ i=1,\dots,n_j\}}{n_j},
$$

其中 $c_1,c_2$ 是预先指定的应答阈值。令

$$
p_{A_j}=E(r_{A_j}),\qquad p_{R_j}=E(r_{R_j}).
$$

在模型下：

$$
p_{A_j}=1-\Phi\!\left(\frac{c_1-(\mu_j+\mu_{\Delta j})}
{\sqrt{\sigma_j^2+\sigma_{\Delta j}^2}}\right),
$$

$$
p_{R_j}=1-\Phi\!\left(\frac{c_2-\mu_{\Delta j}}{\sigma_{\Delta j}}\right).
$$

这两个公式说明了阈值 $c_1,c_2$ 如何把连续变化转成比例；也说明**阈值改变会改变应答率，进而改变样本量**。

### 4.3.3 六个非劣效假设

作者给出六种比较（原书 (4.1)–(4.6)）：

1. 绝对差：
$$
H_0:(\mu_R-\mu_{\Delta R})-(\mu_T-\mu_{\Delta T})\ge\delta_1
\quad\text{vs}\quad
H_a:\cdots<\delta_1. \tag{4.1}
$$
2. 相对差：
$$
H_0:(\mu_{\Delta R}-\mu_{\Delta T})\ge\delta_2
\quad\text{vs}\quad
H_a:\cdots<\delta_2. \tag{4.2}
$$
3. 基于绝对差的应答者率之差：
$$
H_0:p_{A_R}-p_{A_T}\ge\delta_3
\quad\text{vs}\quad
H_a:\cdots<\delta_3. \tag{4.3}
$$
4. 基于绝对差的应答者率的相对差：
$$
H_0:\frac{p_{A_R}-p_{A_T}}{p_{A_R}}\ge\delta_4
\quad\text{vs}\quad
H_a:\cdots<\delta_4. \tag{4.4}
$$
5. 基于相对差的应答者率之差：
$$
H_0:p_{R_R}-p_{R_T}\ge\delta_5
\quad\text{vs}\quad
H_a:\cdots<\delta_5. \tag{4.5}
$$
6. 基于相对差的应答者率的相对差：
$$
H_0:\frac{p_{R_R}-p_{R_T}}{p_{R_R}}\ge\delta_6
\quad\text{vs}\quad
H_a:\cdots<\delta_6. \tag{4.6}
$$

> **原书问题（第 46 条）**：(4.1) 在印刷版里写成 $(\mu_R-\mu_{\Delta R})-(\mu_T-\mu_{\Delta T})\ge\delta_1$，即 $\mu_{\Delta}$ 前是**减号**。但按 4.3.1 的模型，$X_{ij}$ 的均值是 $\mu_j+\mu_{\Delta j}$，且 (4.7)/(4.9) 的检验统计量与样本量公式都用加号。因此 (4.1) 的减号是印刷错误，正确形式应为
> $$
> H_0:(\mu_R+\mu_{\Delta R})-(\mu_T+\mu_{\Delta T})\ge\delta_1.
> $$
> (4.2)–(4.6) 的相对差/比例形式没有这个问题。引用 (4.1) 时不要照抄减号。

**方向解释**：以体重下降为例，$X$ 越大表示下降越多，T 越好。非劣效的 $H_0$ 是「R 比 T 好出至少 $\delta_1$」，即 R 的绝对变化减 T 的绝对变化 ≥ δ1；备择是「T 没有差到不可接受」。所以拒绝 $H_0$ 才能宣称 T 非劣于 R。这与第 3 章的 TOST 方向一致。

## 4.4 不同临床策略的比较

（印刷 99–109 / PDF 122–132）

### 4.4.1 检验统计量、效能与样本量

#### 连续绝对差 $X$

记 $\bar x_{\cdot j}$ 为第 $j$ 组的 $X$ 样本均值。基于正态分布，检验 (4.1) 在水平 $\alpha$ 下拒绝，若

$$
\frac{\bar x_{\cdot R}-\bar x_{\cdot T}+\delta_1}
{\sqrt{\left(\frac1{n_T}+\frac1{n_R}\right)
\left[(\sigma_T^2+\sigma_{\Delta T}^2)+(\sigma_R^2+\sigma_{\Delta R}^2)\right]}}
>z_\alpha. \tag{4.7}
$$

> **原书问题（第 60 条）**：(4.7) 的左侧是 $\bar x_{\cdot R}-\bar x_{\cdot T}+\delta_1$，而 (4.8)/(4.9) 的效能与样本量公式对应的是 $\bar x_{\cdot T}-\bar x_{\cdot R}+\delta_1$。按 (4.1) 的 $H_0:\theta=(\mu_R+\mu_{\Delta R})-(\mu_T+\mu_{\Delta T})\ge\delta_1$，拒绝域应落在 $\theta$ 较小的一侧；若用 $\bar x_{\cdot R}-\bar x_{\cdot T}+\delta_1>z_\alpha$，拒绝概率会随 $\theta$ 增大而增大，方向与备择假设相反。书中把 R/T 的组序写反；表 4.4 的数值按 (4.8)/(4.9) 计算，不受影响。按 (4.8) 反推，正确统计量应为
> $$
> \frac{\bar x_{\cdot T}-\bar x_{\cdot R}+\delta_1}
> {\sqrt{\left(\frac1{n_T}+\frac1{n_R}\right)\left[(\sigma_T^2+\sigma_{\Delta T}^2)+(\sigma_R^2+\sigma_{\Delta R}^2)\right]}}>z_\alpha.
> $$

相应效能为

$$
\Phi\!\left(
\frac{(\mu_T+\mu_{\Delta T})-(\mu_R+\mu_{\Delta R})+\delta_1}
{\sqrt{\left(n_T^{-1}+n_R^{-1}\right)
\left[(\sigma_T^2+\sigma_{\Delta T}^2)+(\sigma_R^2+\sigma_{\Delta R}^2)\right]}}
-z_\alpha
\right). \tag{4.8}
$$

令 $n_R=\rho n_T$，达到 $1-\beta$ 效能所需的每组样本量为

$$
n_T=\frac{(z_\alpha+z_\beta)^2
\left[(\sigma_T^2+\sigma_{\Delta T}^2)+(\sigma_R^2+\sigma_{\Delta R}^2)\right](1+1/\rho)}
{\left[(\mu_R+\mu_{\Delta R})-(\mu_T+\mu_{\Delta T})-\delta_1\right]^2}. \tag{4.9}
$$

$n_R=\rho n_T$；$z_u$ 是标准正态的 $1-u$ 分位数。**注意**：
- 这里用的是**单侧** $z_\alpha=1.645$（$\alpha=0.05$）；若误用双侧 1.96，样本量会偏大。
- 分母是「效应量减界值」的平方；效应量越大、界值越小，样本量越小。
- 表 4.4 的 $\rho=1$，所以 $1+1/\rho=2$。

#### 连续相对差 $Y$

检验 (4.2) 的统计量与效能为

$$
\frac{\bar y_{\cdot T}-\bar y_{\cdot R}+\delta_2}
{\sqrt{\left(\frac1{n_T}+\frac1{n_R}\right)
\left(\sigma_{\Delta T}^2+\sigma_{\Delta R}^2\right)}}>z_\alpha, \tag{4.10}
$$

$$
\Phi\!\left(
\frac{\mu_{\Delta T}-\mu_{\Delta R}+\delta_2}
{\sqrt{\left(n_T^{-1}+n_R^{-1}\right)
\left(\sigma_{\Delta T}^2+\sigma_{\Delta R}^2\right)}}-z_\alpha
\right). \tag{4.11}
$$

样本量为

$$
n_T=\frac{(z_\alpha+z_\beta)^2
\left(\sigma_{\Delta T}^2+\sigma_{\Delta R}^2\right)(1+1/\rho)}
{\left[(\mu_{\Delta R}-\mu_{\Delta T})-\delta_2\right]^2}. \tag{4.12}
$$

> **原书问题（第 50 条）**：印刷版 (4.12) 的分母写成
> $[(\mu_R+\mu_{\Delta R})-(\mu_T+\mu_{\Delta T})-\delta_2]^2$，
> 即把 $X$ 的均值差放进了 $Y$ 的样本量公式。$Y$ 的效应量是 $\mu_{\Delta R}-\mu_{\Delta T}$，正确分母应为
> $[(\mu_{\Delta R}-\mu_{\Delta T})-\delta_2]^2$。
> 表 4.4 的数值实际按正确形式计算（本讲 R 复算逐格对上），说明这是公式印刷错误，不是表格错误。

#### 二分类绝对差应答者率

对充分大的 $n_j$，$r_{A_j}$ 渐近正态，均值 $p_{A_j}$，方差 $p_{A_j}(1-p_{A_j})/n_j$。由 Slutsky 定理，检验 (4.3) 近似在 $\alpha$ 水平拒绝，若

$$
\frac{r_{A_T}-r_{A_R}+\delta_3}
{\sqrt{\frac1{n_T}r_{A_T}(1-r_{A_T})+
\frac1{n_R}r_{A_R}(1-r_{A_R})}}>z_\alpha. \tag{4.13}
$$

效能近似为

$$
\Phi\!\left(
\frac{p_{A_T}-p_{A_R}+\delta_3}
{\sqrt{n_T^{-1}p_{A_T}(1-p_{A_T})+
n_R^{-1}p_{A_R}(1-p_{A_R})}}-z_\alpha
\right). \tag{4.14}
$$

样本量为

$$
n_T=\frac{(z_\alpha+z_\beta)^2
\left[p_{A_T}(1-p_{A_T})+p_{A_R}(1-p_{A_R})/\rho\right]}
{\left(p_{A_R}-p_{A_T}-\delta_3\right)^2}. \tag{4.15}
$$

若 $n_R=\rho n_T$，总样本量为 $(1+\rho)n_T$。$p_{A_j}$ 由 4.3.2 的正态公式给出。

#### 二分类相对差应答者率

(4.4) 等价于

$$
H_0:(1-\delta_4)p_{A_R}-p_{A_T}\ge0
\quad\text{vs}\quad
H_1:(1-\delta_4)p_{A_R}-p_{A_T}<0. \tag{4.16}
$$

检验统计量为

$$
\frac{r_{A_T}-(1-\delta_4)r_{A_R}}
{\sqrt{\frac1{n_T}r_{A_T}(1-r_{A_T})+
\frac{(1-\delta_4)^2}{n_R}r_{A_R}(1-r_{A_R})}}>z_\alpha, \tag{4.17}
$$

效能为

$$
\Phi\!\left(
\frac{p_{A_T}-(1-\delta_4)p_{A_R}}
{\sqrt{n_T^{-1}p_{A_T}(1-p_{A_T})+
n_R^{-1}(1-\delta_4)^2p_{A_R}(1-p_{A_R})}}-z_\alpha
\right), \tag{4.18}
$$

样本量为

$$
n_T=\frac{(z_\alpha+z_\beta)^2
\left[p_{A_T}(1-p_{A_T})+
(1-\delta_4)^2p_{A_R}(1-p_{A_R})/\rho\right]}
{\left[p_{A_T}-(1-\delta_4)p_{A_R}\right]^2}. \tag{4.19}
$$

(4.17)–(4.19) 同样适用于 (4.6)，只需把 $p_{A_j}$ 换成 $p_{R_j}$、$\delta_4$ 换成 $\delta_6$。

**读法**：二分类的「相对差」不是比值的差，而是**相对于对照应答率的比例差**。$p_{A_T}-(1-\delta_4)p_{A_R}$ 的分母不是 $p_{A_R}$ 而是方差，这是 (4.4) 的等价变形；这也是为什么 (4.17) 的检验统计量与 (4.13) 长得不一样。

### 4.4.2 非劣效性界值的换算

若希望基于 $X$ 的检验与基于 $Y$ 的检验具有**相同效能**，令 (4.8) 与 (4.11) 的效能函数相等，得到

$$
\frac{(\sigma_T^2+\sigma_{\Delta T}^2)+(\sigma_R^2+\sigma_{\Delta R}^2)}
{\left[(\mu_T+\mu_{\Delta T})-(\mu_R+\mu_{\Delta R})+\delta_1\right]^2}
=
\frac{\sigma_{\Delta T}^2+\sigma_{\Delta R}^2}
{\left[(\mu_{\Delta T}-\mu_{\Delta R})+\delta_2\right]^2}. \tag{4.20}
$$

用效应量记号 $d_X=(\mu_R+\mu_{\Delta R})-(\mu_T+\mu_{\Delta T})$、$d_Y=\mu_{\Delta R}-\mu_{\Delta T}$、$V_X$、$V_Y$，可写成更直观的

$$
\frac{V_X}{(\delta_1-d_X)^2}=\frac{V_Y}{(\delta_2-d_Y)^2}. \tag{T4.1}
$$

在 $0<\delta_2$、$d_Y<\delta_2$ 的条件下取正根：

$$
\delta_2=d_Y+\sqrt{\frac{V_Y}{V_X}}\,(\delta_1-d_X). \tag{T4.2}
$$

这就是「绝对差界值换相对差界值」的闭式解。**注意**：只有当两个检验的效应方向、方差结构、单侧 $\alpha$ 与分配比都一致时，这个换算才有意义；否则只是把一组参数凑成同一条效能曲线，不是科学等价。

对二分类的 (4.3)–(4.4) 与 (4.5)–(4.6)，作者给出类似的等式 (4.21)–(4.22)，但没有闭式解，需要数值求解。本讲不展开逐项推导，只强调：**界值换算不是把 δ 换个单位，而是重新定义「不可接受」的边界**。

### 4.4.3 数值研究：换终点后的效能

#### 表 4.4：绝对差与相对差的样本量

原书表 4.4（印刷 104 / PDF 127）设定：单侧 $\alpha=0.05$、效能 80%、$\rho=1$；效应量 $d_X=0.20$ 或 $0.30$；$\delta_1=.50$–$.70$；$\delta_2=.40$–$.60$；$V_X$ 由 $(\sigma_T^2+\sigma_R^2)$ 与 $(\sigma_{\Delta T}^2+\sigma_{\Delta R}^2)$ 两个分量相加，表中九个列对应两个分量各取 1.0/1.5/2.0 的交叉；$V_Y$ 取 1.0/1.5/2.0。表 4.4 的第一个 $3\times3$ 区块（$d_X=0.20$；$V_X=2.0/2.5/3.0$，对应两个分量 $(1,1),(1,1.5),(1,2)$）转录为：

| $\delta_1$ | $V_X=2.0$（1+1） | $V_X=2.5$（1+1.5） | $V_X=3.0$（1+2） |
|---|---:|---:|---:|
| .50 | 275 | 344 | 413 |
| .55 | 202 | 253 | 303 |
| .60 | 155 | 194 | 232 |
| .65 | 123 | 153 | 184 |
| .70 | 99 | 124 | 149 |

相对差区块（$d_Y=0.20$、$V_Y=1.0/1.5/2.0$）：

| $\delta_2$ | $V_Y=1.0$ | $V_Y=1.5$ | $V_Y=2.0$ |
|---|---:|---:|---:|
| .40 | 310 | 464 | 619 |
| .50 | 138 | 207 | 275 |
| .60 | 78 | 116 | 155 |

复算用 (4.9)/(4.12) 的正确形式，单侧 $z_{0.95}=1.645$、$z_{0.80}=0.842$；结果与书表逐格一致（个位差 1 为舍入）。**注意**：表中的 $n$ 是**每组**样本量，不是总数；原书表头没有明说，读表时容易误用。

#### 表 4.5：用 X 的样本量做 Y 的检验

表 4.5（印刷 105 / PDF 128）的设计是：先用 (4.9) 以 $X$ 的效应与界值确定 $n$，再用 (4.11) 计算 $Y$ 的效能。取 $d_X=0.20$、$V_X=2$、$V_Y=1$，节选如下：

| $\delta_1$ | $n$/组 | $\delta_2=.40$ | $\delta_2=.50$ | $\delta_2=.60$ |
|---|---:|---:|---:|---:|
| .50 | 275 | 75.8% | 96.9% | 99.9% |
| .55 | 202 | 64.2% | 91.5% | 99.1% |
| .60 | 155 | 54.5% | 84.0% | 96.9% |
| .65 | 123 | 47.0% | 76.0% | 93.2% |
| .70 | 99 | 40.6% | 67.9% | 87.9% |

读法：
- 横向看，$\delta_2$ 越大，效能越高；这是显然的。
- 纵向看，$\delta_1$ 越大，用 $X$ 算出的 $n$ 越小，导致 $Y$ 的效能越低。**界值越宽松，样本量越小，换终点后的效能越差**——这与「放宽界值更容易成功」的直觉相反。
- 若 $Y$ 的界值固定在 $\delta_2=.40$，而 $X$ 的界值从 .50 放宽到 .70，效能从 75.8% 掉到 40.6%。这不是数据变了，而是**样本量按另一个终点算**。

#### 表 4.6–4.9：应答者率的版本

表 4.6（样本量）与表 4.7（效能）的结构与表 4.4/4.5 相同，只是把连续变化换成基于 $X$ 或 $Y$ 的应答者率。表 4.6 的第一个区块（$c_1-(\mu_T+\mu_{\Delta T})=0$、$c_1-(\mu_R+\mu_{\Delta R})=-0.60$）转录为：

| $\delta_3$ | $V_X=2.0$（1+1） | $V_X=2.5$（1+1.5） | $V_X=3.0$（1+2） |
|---|---:|---:|---:|
| .25 | 399 | 284 | 228 |
| .30 | 159 | 128 | 111 |
| .35 | 85 | 73 | 65 |
| .40 | 53 | 47 | 43 |
| .45 | 36 | 33 | 31 |

表 4.7 的效能（$\delta_3=.25$、首格）为：

| $\delta_4$ | 效能 |
|---|---:|
| .35 | 75.1% |
| .40 | 97.0% |
| .45 | 99.9% |

表 4.8/4.9 属于 $E_4$（基于相对差的应答者率）。表 4.8 摘录（$c_2-\mu_{\Delta R}=-0.30$、方差 1.0）：

| 绝对差界值 $\delta_5$ | $n$/组 | 相对差界值 $\delta_6$ | $n$/组 |
|---|---:|---|---:|
| .25 | 173 | .35 | 224 |
| .30 | 91 | .40 | 124 |
| .35 | 56 | .45 | 78 |

表 4.9 用表 4.8 的 $n$ 计算效能；例如 $\delta_5=.25$、$\delta_6=.35$、$c_2-\mu_{\Delta R}=-0.30$ 时效能约 70.6%，而 $c_2-\mu_{\Delta R}=-0.60$ 时约 95.7%。读表时先确认 $n$ 来自哪一个界值尺度。

> **原书问题（第 51 条）**：4.4.3.2 的正文说表 4.7 的效能「用 (4.14) 计算」。但 (4.14) 是**绝对差**应答者率的效能，表 4.7 是**相对差**应答者率的效能，应该用 (4.18)。本讲复算用 (4.18)，与书表一致；若照 (4.14) 算，数值对不上。
>
> **原书问题（第 52 条，表述歧义）**：4.4.3.3 说表 4.9 的样本量「由基于绝对差应答者率的效能确定」，但表 4.9 的样本量来自表 4.8 的 $\delta_5$（同属 $E_4$ 相对差应答者率，只是界值取绝对差尺度）。这句话没有说明「绝对差/相对差」指的是**同一个 $E_4$ 终点下的两种界值尺度**，很容易被误读为「从 $E_3$ 切换到 $E_4$」。比较表 4.6 与表 4.8 的数值可以确认：表 4.9 的 $n$ 不是表 4.6 的 $E_3$ 样本量。

表 4.8/4.9 属于 $E_4$（基于相对差的应答者率）：表 4.8 的样本量由 $\delta_5$（绝对差尺度）或 $\delta_6$（相对差尺度）确定，表 4.9 的效能按 $\delta_6$ 计算。读表时要区分「同一个 $E_4$ 终点下的两个界值尺度」与「$E_3$ 到 $E_4$ 的终点切换」，两者不是同一件事。

### 4.4.4 教学图：切换终点的效能代价

**图 4.1** 把表 4.4/4.5 的机制画出来：固定 $V_X=2$、$V_Y=1$，先用绝对差 $X$ 的效应与 $\delta_1$ 算每组 $n$，再计算相对差 $Y$ 在 $\delta_2=.40/.50/.60$ 下的效能。拖动 $\delta_1$ 或切换效应量，观察三条效能曲线如何随样本量变化。**这是教学图，不是原书图片的复制。**

```html
<div class="viz" data-viz id="viz-04-power">
  <div class="viz-head">
    <p class="viz-title">图 4.1　换终点后的效能代价（据表 4.4/4.5 重绘）</p>
    <p class="viz-sub">固定 V_X=2、V_Y=1；样本量由绝对差 X 的效应与 δ₁ 决定，效能按相对差 Y 的 δ₂ 计算。横轴是 δ₁，纵轴是效能；虚线是名义 80%。数据来自表 4.4/4.5 的公式复算，图是重绘。</p>
  </div>
  <div class="viz-body">
    <div class="viz-controls">
      <div class="ctl">
        <label for="v4p-eff">效应量 d_X</label>
        <select id="v4p-eff">
          <option value="0.20">0.20</option>
          <option value="0.30">0.30</option>
        </select>
      </div>
      <div class="ctl">
        <label for="v4p-d1">绝对差界值 δ₁</label>
        <input type="range" id="v4p-d1" min="0.50" max="0.70" step="0.01" value="0.50">
        <span class="ctl-val" id="v4p-d1-val">0.50</span>
      </div>
    </div>
    <p class="viz-scroll-hint">窄屏可左右滑动查看完整图</p>
    <div id="v4p-fig" class="chart-scroll"></div>
    <div class="viz-readout prose" id="v4p-readout"></div>
  </div>
</div>
<script>
(function () {
  function Phi(x) {
    var t = 1 / (1 + 0.2316419 * Math.abs(x));
    var d = 0.3989423 * Math.exp(-x * x / 2);
    var p = d * t * (0.3193815 + t * (-0.3565638 + t * (1.781478 + t * (-1.821256 + t * 1.330274))));
    return x > 0 ? 1 - p : p;
  }
  function init() {
    var host = document.getElementById("v4p-fig");
    if (!host || !window.RegStats) return;
    var P = window.RegStats;
    var effIn = document.getElementById("v4p-eff");
    var d1In = document.getElementById("v4p-d1");
    var d1Val = document.getElementById("v4p-d1-val");
    var read = document.getElementById("v4p-readout");
    var Z95 = 1.6448536269514722, Z80 = 0.8416212335729143;

    function nAbs(eff, d1) {
      return Math.pow(Z95 + Z80, 2) * 2 * 2 / Math.pow(eff - d1, 2);
    }
    function powerRel(eff, d2, n) {
      var se = Math.sqrt(2 / n);
      return Phi((d2 - eff) / se - Z95);
    }

    function draw() {
      var eff = +effIn.value;
      var d1 = +d1In.value;
      d1Val.textContent = d1.toFixed(2);
      var xs = [];
      for (var k = 0; k <= 20; k++) xs.push(0.50 + 0.01 * k);
      var series = [
        { d2: 0.40, color: "var(--series-1)", name: "δ₂=.40" },
        { d2: 0.50, color: "var(--series-2)", name: "δ₂=.50" },
        { d2: 0.60, color: "var(--series-3)", name: "δ₂=.60" }
      ];
      var chart = new P.Chart(host, {
        height: 300,
        margin: { top: 34, right: 24, bottom: 48, left: 66 },
        xDomain: [0.49, 0.71], yDomain: [0, 1.02],
        xTicks: 5, yTicks: 5,
        yFormat: function (v) { return (100 * v).toFixed(0) + "%"; },
        xFormat: function (v) { return v.toFixed(2); },
        xLabel: "δ₁（绝对差界值）", yLabel: "效能"
      });
      chart.setScales().axes();
      chart.hline(0.8, { color: "var(--line-strong)", dash: "4 4" });
      chart.text(chart.x(0.505), chart.y(0.8) - 7, "名义 80%", { size: 10, color: "var(--ink-3)", anchor: "start" });

      series.forEach(function (s) {
        var pts = xs.map(function (x) {
          return [x, powerRel(eff, s.d2, nAbs(eff, x))];
        });
        chart.line(pts, { color: s.color, width: 2 });
        chart.dots(pts, { color: s.color, r: 3.2 });
        var last = pts[pts.length - 1];
        chart.text(chart.x(last[0]) + 6, chart.y(last[1]), s.name, { size: 10, color: s.color });
      });

      var n = nAbs(eff, d1);
      chart.vline(d1, { color: "var(--ink-2)", dash: "2 4" });
      var msg = "<b>d_X = " + eff.toFixed(2) + "，δ₁ = " + d1.toFixed(2) + "</b>；按式 (4.9) 得 n/组 = "
        + n.toFixed(1) + "（取整 " + Math.round(n) + "）。<br>";
      msg += "按式 (4.11) 计算 Y 的效能：δ₂=.40 → <b>" + (100 * powerRel(eff, .40, n)).toFixed(1)
        + "%</b>；δ₂=.50 → " + (100 * powerRel(eff, .50, n)).toFixed(1)
        + "%；δ₂=.60 → " + (100 * powerRel(eff, .60, n)).toFixed(1) + "%。<br>";
      msg += "<span class='muted'>纵向比较：δ₁ 放宽 → n 变小 → Y 的效能下降。切换终点不是换说法，而是换了样本量所服务的对象。</span>";
      read.innerHTML = msg;
    }
    effIn.addEventListener("change", draw);
    d1In.addEventListener("input", draw);
    document.getElementById("viz-04-power").__redraw = draw;
    draw();
  }
  if (document.readyState === "loading") document.addEventListener("DOMContentLoaded", init);
  else init();
})();
</script>
```

### 4.4.5 教学图：界值换算

**图 4.2** 是式 (4.20)/(T4.2) 的可视化：给定绝对差界值 $\delta_1$，把等效能条件换算成相对差界值 $\delta_2$。固定 $d_X=d_Y=0.20$，拖动 $\delta_1$，切换方差比 $V_Y/V_X$；曲线给出对应的 $\delta_2$。**这是教学图，不是原书图片的复制。**

```html
<div class="viz" data-viz id="viz-04-margin">
  <div class="viz-head">
    <p class="viz-title">图 4.2　界值换算：δ₁ ↔ δ₂（式 4.20 的教学图）</p>
    <p class="viz-sub">固定 d_X=d_Y=0.20；三条曲线对应 V_Y/V_X = 0.5、1、2。给定 δ₁，曲线读出使两个检验等效能的 δ₂；虚线标出当前 δ₁。</p>
  </div>
  <div class="viz-body">
    <div class="viz-controls">
      <div class="ctl">
        <label for="v4m-ratio">方差比 V_Y/V_X</label>
        <select id="v4m-ratio">
          <option value="0.5">0.5</option>
          <option value="1" selected>1.0</option>
          <option value="2">2.0</option>
        </select>
      </div>
      <div class="ctl">
        <label for="v4m-d1">绝对差界值 δ₁</label>
        <input type="range" id="v4m-d1" min="0.30" max="0.70" step="0.01" value="0.50">
        <span class="ctl-val" id="v4m-d1-val">0.50</span>
      </div>
    </div>
    <p class="viz-scroll-hint">窄屏可左右滑动查看完整图</p>
    <div id="v4m-fig" class="chart-scroll"></div>
    <div class="viz-readout prose" id="v4m-readout"></div>
  </div>
</div>
<script>
(function () {
  function init() {
    var host = document.getElementById("v4m-fig");
    if (!host || !window.RegStats) return;
    var P = window.RegStats;
    var ratioIn = document.getElementById("v4m-ratio");
    var d1In = document.getElementById("v4m-d1");
    var d1Val = document.getElementById("v4m-d1-val");
    var read = document.getElementById("v4m-readout");
    var EFF = 0.20;

    function delta2(d1, ratio) { return EFF + Math.sqrt(ratio) * (d1 - EFF); }

    function draw() {
      var ratio = +ratioIn.value;
      var d1 = +d1In.value;
      d1Val.textContent = d1.toFixed(2);
      var xs = [];
      for (var k = 0; k <= 20; k++) xs.push(0.30 + 0.02 * k);
      var ratios = [
        { r: 0.5, color: "var(--series-1)", name: "V_Y/V_X=.5" },
        { r: 1.0, color: "var(--series-2)", name: "V_Y/V_X=1" },
        { r: 2.0, color: "var(--series-3)", name: "V_Y/V_X=2" }
      ];
      var chart = new P.Chart(host, {
        height: 290,
        margin: { top: 30, right: 26, bottom: 48, left: 66 },
        xDomain: [0.29, 0.71], yDomain: [0, 1.0],
        xTicks: 5, yTicks: 5,
        yFormat: function (v) { return v.toFixed(2); },
        xFormat: function (v) { return v.toFixed(2); },
        xLabel: "δ₁（绝对差界值）", yLabel: "δ₂（相对差界值）"
      });
      chart.setScales().axes();
      ratios.forEach(function (s) {
        var pts = xs.map(function (x) { return [x, delta2(x, s.r)]; });
        chart.line(pts, { color: s.color, width: 2 });
        chart.text(chart.x(xs[xs.length - 1]) + 5, chart.y(delta2(xs[xs.length - 1], s.r)),
          s.name, { size: 9.5, color: s.color });
      });
      var d2 = delta2(d1, ratio);
      chart.vline(d1, { color: "var(--ink-2)", dash: "2 4" });
      chart.dots([[d1, d2]], { color: "var(--ink-1)", r: 4.5 });
      var msg = "<b>δ₁ = " + d1.toFixed(2) + "，V_Y/V_X = " + ratio.toFixed(1)
        + "</b>；式 (T4.2) 得 δ₂ = <b>" + d2.toFixed(3) + "</b>。<br>";
      msg += "<span class='muted'>等效能条件 V_X/(δ₁−d_X)² = V_Y/(δ₂−d_Y)²；这里 d_X=d_Y=0.20。δ₂ 随 δ₁ 线性增加，斜率是 √(V_Y/V_X)。</span>";
      read.innerHTML = msg;
    }
    ratioIn.addEventListener("change", draw);
    d1In.addEventListener("input", draw);
    document.getElementById("viz-04-margin").__redraw = draw;
    draw();
  }
  if (document.readyState === "loading") document.addEventListener("DOMContentLoaded", init);
  else init();
})();
</script>
```

## 4.5 治疗指数函数的发展

（印刷 110–121 / PDF 133–144）

### 4.5.1 多个终点与肿瘤试验

4.5.1 先给背景：肿瘤试验常用 OS、RR、TTP 作为主要终点。Williams et al. (2004) 统计 1990–2002 年 FDA 批准的 57 项肿瘤药物申请，按终点分类；Zhou et al. (2019) 统计 2008–2016 年 12 种基于多终点批准的药物。**表 4.10**（印刷 111 / PDF 134）转录：

| 终点类别（按原书排版） | 申请数 |
|---|---:|
| 总计 | 57 |
| 生存（survival） | 18 |
| 仅 RR 和/或 TTP | 18 |
| （主要为乳腺癌或血液系统恶性肿瘤的激素治疗） | 13 |
| 　↳ 该行下的括号计数 | （9） |
| 　↳ 该行下的括号计数 | （4） |
| RR + 肿瘤相关症状与体征 | 2 |
| 仅肿瘤相关症状与体征 | 2 |
| 无病生存（辅助治疗） | 2 |
| 恶性胸腔积液复发 | 1 |
| 新发乳腺癌发生率降低 | 1 |

**57 的凑法**：只把 13 加一次，18（生存）+18（RR/TTP）+13（激素/血液）+2（RR+TSS）+2（仅 TSS）+2（DFS）+1（胸膜积液）+1（新发乳腺癌）= **57**。9+4=13，说明括号里的 (9) 与 (4) 很可能是 13 的**子计数**，不能再相加；若把 (9)、(4) 也独立加，会得到 70。

> **原书问题（第 53 条）**：表 4.10 的计数结构不清晰。13 那一行下面紧跟 (9) 与 (4)，且 9+4=13，暗示 13 被分解为 9 与 4；但正文说「约 9 项基于 RR 加 TSS（共同主要终点）获批」，而表中另有 RR+TSS=2、仅 TSS=2。若 (9)/(4) 是 13 的子类，就与后面的 2/2 重复；若它们是独立项，则 57 无法由 13+(9)+(4)+… 加出。**9 与 2 的错位、13 与 (9)/(4) 的层级不明**是本章最明显的计数问题之一。
>
> **原书问题（第 54 条）**：Figure 4.1 的图注写「during 2008 and 2016」，应为 between 2008 and 2016。原图 Multiple 柱为 **12 项申请**（标签 1/12，加速批准占 8.1%），正文说「12 种药物基于多个终点获批」；数字相同，但「药物数」与「申请数/适应证数」不是同一计数单位，不能直接互换。

复合终点：OS、RR、TTP、TSS 四个终点中任取一个到四个，共

$$
\binom41+\binom42+\binom43+\binom44=4+6+4+1=15
$$

种组合。作者列举了 1 个终点的 4 种、2 个终点的 6 种、3 个终点的 4 种、4 个终点的 1 种。采用复合终点的理由通常是主要终点是罕见事件、需要长时间观察，或单一终点不足以刻画获益。

**表 4.11**（印刷 113 / PDF 136）给出 OS/RR/TTP 的样本量：

| 终点 | OS | RR | TTP |
|---|---:|---:|---:|
| $H_a$ | $\theta>\delta$ | $p_2-p_1>\delta$ | $\theta>\delta$ |
| 界值 $\delta$ | 0.82 | 0.29 | 0.61 |
| 其他参数 | $p_o=0.14,\theta^*=1$ | $p_1=.26,p_2=.55,p_2^*-p_1^*=0$ | $p_t=0.4,\theta^*=1$ |
| 样本量 | **6213** | **45** | **351** |

> **原书问题（第 55 条）**：表 4.11 标题说「one-sided test of non-inferiority」，但 $H_a$ 写的是 $\theta>\delta$（优效性方向）；表注又把 $\pi_1=\pi_1=\frac12$ 印成重复下标，应为 $\pi_1=\pi_2=\frac12$。此外，表 4.11 的 OS 公式用 $\theta^*$ 与 $\delta$，但正文没有解释 $\theta^*$ 的定义；本讲按「$\theta^*=1$ 为真实风险比、$\delta$ 为非劣效界值」复算，样本量与书表一致（6212.9/44.8/350.5）。

### 4.5.2 治疗指数函数

#### 定义与权重

设基线临床终点向量 $e=(e_1,\dots,e_J)'$。治疗指数定义为

$$
I_i=f_i(\omega_i,e),\qquad i=1,\dots,K, \tag{4.23}
$$

其中 $\omega_i=(\omega_{i1},\dots,\omega_{iJ})'$ 是权重向量，$\omega_{ij}$ 是 $e_j$ 对第 $i$ 个指数的权重，$f_i(\cdot)$ 是治疗指数函数。$e_j$ 可以是连续、二分类或事件时间型；$\omega_{ij}$ 预先给定（或由预先给定的准则计算），不同 $I_i$ 可以不同。若 $K=1$，就退化为单一复合指数。

最简单的例子是线性组合：

$$
I_i=\sum_{j=1}^J\omega_{ij}e_j. \tag{4.28}
$$

若 $\omega_i=(1/J,\dots,1/J)'$，就是所有终点的平均。

作者关心的两个条件概率是

$$
p_{1ij}=\Pr(I_i\mid e_j),\qquad i=1,\dots,K;\ j=1,\dots,J, \tag{4.24}
$$

$$
p_{2ij}=\Pr(e_j\mid I_i),\qquad i=1,\dots,K;\ j=1,\dots,J. \tag{4.25}
$$

直观上，$e_j$ 有信息时 $p_{1ij}$ 应该较大，因为 $I_i$ 是 $e_j$ 的函数；但 $p_{2ij}$ 可以很小，即使 $I_i$ 有预测性，因为 $I_i$ 的信息可能来自另一个终点 $e_{j'}$。这两个条件概率不是对称的。

#### 用 p 值构造权重

对每个终点 $e_j$ 检验

$$
H_{0j}:\theta_j\le\delta_j
\quad\text{vs}\quad
H_{aj}:\theta_j>\delta_j, \tag{4.26}
$$

得到 p 值 $p_j$。权重可构造为 $p=(p_1,\dots,p_J)'$ 的函数：

$$
\omega_{ij}=\omega_{ij}(p). \tag{4.27}
$$

一个自然的做法是让 p 值越小、权重越大：

$$
\omega_{ij}=\frac{1/p_j}{\sum_{k=1}^J 1/p_k}. \tag{T4.3}
$$

**教学评注**：用观测到的 p 值构造权重，会让权重依赖同一批数据；这不是预先指定的固定权重，也不是独立的多重性校正。作者的框架把它作为「利用全部信息」的方法，但监管上要问：**权重是否在方案中预先固定？如果由 p 值决定，是否改变了检验的 I 类错误？** 本章没有回答。本讲把这一点列为教学补充，不当作原书结论。

#### 线性指数与正态模型

取线性 $f_i$ 后：

$$
I_i=\sum_{j=1}^J\omega_{ij}(p)e_j. \tag{4.28}
$$

假设 $e\sim N(\theta,\Sigma)$，其中 $\theta=(\theta_1,\dots,\theta_J)'$，$\Sigma=(\sigma_{jj'}^2)_{J\times J}$，

$$
\sigma_{jj'}^2=\sigma_j^2\ (j'=j),\qquad
\sigma_{jj'}^2=\rho_{jj'}\sigma_j\sigma_{j'}\ (j'\ne j).
$$

设 $\hat e$ 是样本均值向量，则 $\hat e\sim N(\theta,\Sigma/n)$。治疗指数估计为

$$
\hat I_i=\omega_i'\hat e=\sum_{j=1}^J\omega_{ij}\hat e_j, \tag{4.29}
$$

$$
\hat I_i\sim N(\varphi_i,\eta_i^2/n),\qquad
\varphi_i=\omega_i'\theta,\quad \eta_i^2=\omega_i'\Sigma\omega_i.
$$

「$e_j$ 有信息」定义为 $\hat e_j>c_j$；「$I_i$ 有信息」定义为 $\hat I_i>d_i$。于是

$$
p_{1ij}=\Pr(\hat I_i>d_i\mid\hat e_j>c_j), \tag{4.30}
$$

$$
p_{2ij}=\Pr(\hat e_j>c_j\mid\hat I_i>d_i). \tag{4.31}
$$

#### 二元正态与条件概率公式

$(\hat e_j,\hat I_i)'$ 联合服从二元正态：

$$
\mu=(\theta_j,\varphi_i)',\qquad
\Gamma=\begin{pmatrix}
\sigma_j^2 & \rho_{ji}^*\sigma_j\eta_i\\
\rho_{ji}^*\sigma_j\eta_i & \eta_i^2
\end{pmatrix},
$$

$$
\rho_{ji}^*=\frac{1_j'\Sigma\omega_i}{\sigma_j\eta_i}
=\frac{1}{\eta_i}\sum_{j'=1}^J\omega_{ij'}\rho_{jj'}\sigma_{j'}. \tag{T4.4}
$$

令

$$
a=\frac{\sqrt n(c_j-\theta_j)}{\sigma_j},\qquad
b=\frac{\sqrt n(d_i-\varphi_i)}{\eta_i}.
$$

则

$$
p_{1ij}=\frac{1-\Phi(a)-\Phi(b)+\Psi(a,b,\rho_{ji}^*)}{1-\Phi(a)}, \tag{4.32}
$$

$$
p_{2ij}=\frac{1-\Phi(a)-\Phi(b)+\Psi(a,b,\rho_{ji}^*)}{1-\Phi(b)}, \tag{4.33}
$$

其中 $\Phi$ 是标准正态 CDF，$\Psi$ 是二元标准正态 CDF。两式分子相同，所以

$$
\frac{p_{2ij}}{p_{1ij}}
=\frac{1-\Phi(a)}{1-\Phi(b)}. \tag{4.34}
$$

因为 $\Phi$ 单调递增，

$$
\frac{p_{2ij}}{p_{1ij}}<1
\iff a>b
\iff
\frac{c_j-\theta_j}{\sigma_j}>\frac{d_i-\varphi_i}{\eta_i}. \tag{4.35}
$$

#### 阈值与简化

按惯例取

$$
c_j=\delta_j+z_\alpha\frac{\sigma_j}{\sqrt n}, \tag{4.36}
$$

并令 $d_i$ 是 $c_j$ 的线性组合：

$$
d_i=\sum_{j=1}^J\omega_{ij}c_j
=\sum_{j=1}^J\omega_{ij}\delta_j
+\frac{z_\alpha}{\sqrt n}\sum_{j=1}^J\omega_{ij}\sigma_j. \tag{4.36b}
$$

把 (4.36) 代入 (4.35)，得到

$$
\frac{p_{2ij}}{p_{1ij}}<1
\iff
\left(1-\frac{\sigma_j}{\eta_i}\omega_{ij}\right)
\left(\Delta\theta_j-\frac{z_\alpha}{\sqrt n}\sigma_j\right)
<
\frac{\sigma_j}{\eta_i}
\left(\Delta\theta_i^{(-j)}-\frac{z_\alpha}{\sqrt n}\sigma_i^{(-j)}\right), \tag{4.37}
$$

其中 $\Delta\theta_j=\theta_j-\delta_j$，

$$
\Delta\theta_i^{(-j)}=\sum_{j'\ne j}\omega_{ij'}\Delta\theta_{j'},
\qquad
\sigma_i^{(-j)}=\sum_{j'\ne j}\omega_{ij'}\sigma_{j'}.
$$

$\omega_i^{(-j)}$ 是把第 $j$ 个分量置 0 后的权重向量（原书写成「第 i 个分量」，见原书问题第 57 条）。

#### 两个终点、一个指数的特例

取 $J=2,K=1,j=1$，令 $\omega_1+\omega_2=1$，

$$
\eta=\sqrt{\omega_1^2\sigma_1^2+2\rho\omega_1\omega_2\sigma_1\sigma_2+\omega_2^2\sigma_2^2}.
$$

则 (4.37) 简化为

$$
\left(1-\frac{\sigma_1}{\eta}\omega_1\right)
\left(\Delta\theta_1-\frac{z_\alpha}{\sqrt n}\sigma_1\right)
<
\frac{\sigma_1}{\eta}\omega_2
\left(\Delta\theta_2-\frac{z_\alpha}{\sqrt n}\sigma_2\right). \tag{4.38}
$$

**表 4.12**（印刷 119–120 / PDF 142–143）列出若干特殊情形。这里只转录两行：

| 参数设定 | 简化后的条件 |
|---|---|
| $\omega_1=\omega_2=1/2$ | $\left(1-\frac{\sigma_1}{\sqrt{\sigma_1^2+2\rho\sigma_1\sigma_2+\sigma_2^2}}\right)\left(\Delta\theta_1-\frac{z_\alpha}{\sqrt n}\sigma_1\right)<\frac{\sigma_1}{\sqrt{\sigma_1^2+2\rho\sigma_1\sigma_2+\sigma_2^2}}\left(\Delta\theta_2-\frac{z_\alpha}{\sqrt n}\sigma_2\right)$ |
| $\rho=1,\ \sigma_1=\sigma_2/\tau$ | $\Delta\theta_1<\frac{1}{\tau}\Delta\theta_2$ |

（表中只转录两行代表性情形；原书表 4.12 还列有 $\omega_1\to1$、$\omega_2\to0$ 等极限情形。第二行把 $\sigma_2=\tau\sigma_1$ 代入 $\eta=\omega_1\sigma_1+\omega_2\sigma_2$ 后，$\omega$ 被消去，$z_\alpha$ 项也相消，故只剩效应量之比。）

> **原书问题（第 56 条）**：4.5.2.3 的正文把 (4.38) 说成「(4.15) depends on…」，把 (4.37) 说成「the last inequation in (15)」；表 4.12 的标题又把 (4.38) 说成「Inequation (16)」。三处编号都错位。正确引用是 (4.37)/(4.38)，不是 (4.15)/(16)。
>
> **原书问题（第 57 条）**：$\omega_i^{(-j)}$ 的说明写成「equals $\omega_i$ except the ith item equals 0」，应为第 **j** 个分量置 0；$i$ 是治疗指数的编号，不是终点编号。

**特殊情形的读法**：当 $\rho=1$ 且 $\sigma_1=\sigma_2/\tau$ 时，(4.38) 两边含 $z_\alpha$ 的项相互抵消，只剩

$$
\Delta\theta_1<\frac{1}{\tau}\Delta\theta_2,
$$

与权重 $\omega_1,\omega_2$ 无关。这说明在完全相关、方差成比例的极端情形下，**哪个条件概率更大只由两个终点的效应量之比决定**，加权方式不影响方向。作者用这个结果提醒：不要以为调整权重就能任意改变治疗指数的预测性；在某些相关结构下，权重是无效的。

### 4.5.3 教学图：两个条件概率

**图 4.3** 用 4.5.2.3 的公式画 $p_{1ij}$ 与 $p_{2ij}$：固定 $J=2$、$n=25$、$\sigma_1=\sigma_2=1$、$\theta=(0.4,0)$、$\delta=(0.2,0.2)$、$\alpha=0.05$，横轴是 $\omega_1$，四条线分别是 $p_1(e_1),p_2(e_1),p_1(e_2),p_2(e_2)$。拖动权重、切换 $\rho$，观察条件概率如何变化。**这是教学图，不是原书图片的复制。**

```html
<div class="viz" data-viz id="viz-04-ti">
  <div class="viz-head">
    <p class="viz-title">图 4.3　治疗指数的条件概率（式 4.30–4.34 的教学计算）</p>
    <p class="viz-sub">固定 n=25、σ₁=σ₂=1、θ=(0.4,0)、δ=(0.2,0.2)、α=0.05；横轴是 ω₁，实线是 p₁、虚线是 p₂，蓝色为 e₁、橙色为 e₂。拖动权重或切换 ρ 查看条件概率。</p>
  </div>
  <div class="viz-body">
    <div class="viz-controls">
      <div class="ctl">
        <label for="v4t-w">权重 ω₁</label>
        <input type="range" id="v4t-w" min="0.10" max="0.90" step="0.05" value="0.50">
        <span class="ctl-val" id="v4t-w-val">0.50</span>
      </div>
      <div class="ctl">
        <label for="v4t-rho">相关系数 ρ</label>
        <select id="v4t-rho">
          <option value="0.2">0.2</option>
          <option value="0.5" selected>0.5</option>
          <option value="0.9">0.9</option>
        </select>
      </div>
    </div>
    <p class="viz-scroll-hint">窄屏可左右滑动查看完整图</p>
    <div id="v4t-fig" class="chart-scroll"></div>
    <div class="viz-readout prose" id="v4t-readout"></div>
  </div>
</div>
<script>
(function () {
  function Phi(x) {
    var t = 1 / (1 + 0.2316419 * Math.abs(x));
    var d = 0.3989423 * Math.exp(-x * x / 2);
    var p = d * t * (0.3193815 + t * (-0.3565638 + t * (1.781478 + t * (-1.821256 + t * 1.330274))));
    return x > 0 ? 1 - p : p;
  }
  function bivUpper(a, b, rho) {
    if (rho >= 1) rho = 0.999999;
    if (rho <= -1) rho = -0.999999;
    var n = 240, lo = a, hi = a + 12, h = (hi - lo) / n, sum = 0;
    for (var i = 0; i <= n; i++) {
      var x = lo + i * h;
      var w = (i === 0 || i === n) ? 1 : (i % 2 ? 4 : 2);
      var z = (b - rho * x) / Math.sqrt(1 - rho * rho);
      sum += w * Math.exp(-0.5 * x * x) * (1 - Phi(z));
    }
    return Math.max(0, Math.min(1, sum * h / 3 / Math.sqrt(2 * Math.PI)));
  }
  function init() {
    var host = document.getElementById("v4t-fig");
    if (!host || !window.RegStats) return;
    var P = window.RegStats;
    var wIn = document.getElementById("v4t-w");
    var rhoIn = document.getElementById("v4t-rho");
    var wVal = document.getElementById("v4t-w-val");
    var read = document.getElementById("v4t-readout");
    var N = 25, TH = [0.4, 0], DE = [0.2, 0.2], ZA = 1.6448536269514722;
    var C = [DE[0] + ZA / Math.sqrt(N), DE[1] + ZA / Math.sqrt(N)];

    function probs(w1, rho) {
      var w2 = 1 - w1;
      var eta = Math.sqrt(w1 * w1 + w2 * w2 + 2 * rho * w1 * w2);
      var d = w1 * C[0] + w2 * C[1];
      var phi = w1 * TH[0] + w2 * TH[1];
      var out = [];
      for (var j = 0; j < 2; j++) {
        var a = (C[j] - TH[j]) * Math.sqrt(N);
        var b = (d - phi) * Math.sqrt(N) / eta;
        var rhoj = (j === 0 ? w1 + rho * w2 : w2 + rho * w1) / eta;
        var num = bivUpper(a, b, rhoj);
        out.push({ p1: num / (1 - Phi(a)), p2: num / (1 - Phi(b)), a: a, b: b });
      }
      return { out: out, eta: eta, d: d, phi: phi };
    }

    function draw() {
      var w1 = +wIn.value, rho = +rhoIn.value;
      wVal.textContent = w1.toFixed(2);
      var xs = [];
      for (var k = 1; k <= 17; k++) xs.push(k / 18);
      var chart = new P.Chart(host, {
        height: 310,
        margin: { top: 42, right: 24, bottom: 48, left: 68 },
        xDomain: [0.05, 0.95], yDomain: [0, 1.04],
        xTicks: 5, yTicks: 5,
        yFormat: function (v) { return v.toFixed(1); },
        xFormat: function (v) { return v.toFixed(1); },
        xLabel: "ω₁（e₁ 的权重）", yLabel: "条件概率"
      });
      chart.setScales().axes();
      var curves = [
        { j: 0, key: "p1", color: "var(--series-1)", dash: "none", name: "p₁(e₁)" },
        { j: 0, key: "p2", color: "var(--series-1)", dash: "4 4", name: "p₂(e₁)" },
        { j: 1, key: "p1", color: "var(--series-2)", dash: "none", name: "p₁(e₂)" },
        { j: 1, key: "p2", color: "var(--series-2)", dash: "4 4", name: "p₂(e₂)" }
      ];
      curves.forEach(function (c) {
        var pts = xs.map(function (x) {
          var r = probs(x, rho);
          return [x, r.out[c.j][c.key]];
        });
        chart.line(pts, { color: c.color, width: 2, dash: c.dash });
      });
      var cur = probs(w1, rho);
      chart.vline(w1, { color: "var(--ink-2)", dash: "2 4" });
      for (var j = 0; j < 2; j++) {
        chart.dots([[w1, cur.out[j].p1]], { color: j === 0 ? "var(--series-1)" : "var(--series-2)", r: 4 });
        chart.dots([[w1, cur.out[j].p2]], { color: j === 0 ? "var(--series-1)" : "var(--series-2)", r: 3 });
      }
      chart.text(60, 14, "实线 p₁；虚线 p₂；蓝 e₁；橙 e₂", { size: 10, color: "var(--ink-2)" });
      var msg = "<b>ω₁ = " + w1.toFixed(2) + "，ρ = " + rho.toFixed(1) + "</b>；η = "
        + cur.eta.toFixed(3) + "，d = " + cur.d.toFixed(3) + "。<br>";
      msg += "e₁：p₁ = <b>" + cur.out[0].p1.toFixed(3) + "</b>，p₂ = <b>" + cur.out[0].p2.toFixed(3)
        + "</b>；e₂：p₁ = " + cur.out[1].p1.toFixed(3) + "，p₂ = " + cur.out[1].p2.toFixed(3) + "。<br>";
      msg += "<span class='muted'>p₂ 可以很低而 p₁ 很高：复合指数的信息可能主要来自另一个终点。条件概率不是检验的 I 类错误，也不是效能。</span>";
      read.innerHTML = msg;
    }
    rhoIn.addEventListener("change", draw);
    wIn.addEventListener("input", draw);
    document.getElementById("viz-04-ti").__redraw = draw;
    draw();
  }
  if (document.readyState === "loading") document.addEventListener("DOMContentLoaded", init);
  else init();
})();
</script>
```

## 4.6 结语

（印刷 121–122 / PDF 144–145）

作者在 4.6 回收三条结论：

1. 临床试验常见的做法是「样本量按绝对变化算、分析按相对变化或应答者比例做」，这会导致显著的效能损失；
2. 换终点时，一个可行补救是**修改相应的非劣效界值**，使两个检验回到同一条效能曲线（4.4.2 的换算）；
3. 多个终点时，治疗指数可以综合全部信息，但不同终点不能因为高度相关就自动相互转化；哪个终点在说真话，仍没有简单答案。

**教学评注（不是原书结论）**：本章的「终点选择」在今天的监管语言里更接近 **estimand 的选择**。终点不只是变量，它同时定义了：

- 目标人群（treatment policy vs hypothetical）；
- 变量类型（连续 vs 二分类 vs 事件时间）；
- 汇总方式（change from baseline vs percent change vs responder）；
- 缺失数据的处理策略；
- 非劣效界值的尺度。

一旦终点换了，estimand 通常也换了。第 4 章的界值换算只解决了「效能曲线」这一层，没有解决「临床问题是否还是同一个」这一层。读这一章时不要把「换算后效能相同」误读成「两种分析等价」。

## 教学补充

1. **终点切换不是「换个说法」**：绝对变化、相对变化、应答者比例分别对应不同的 estimand、不同的方差和不同的界值。表 4.5 的效能下降是结构性的，不是随机波动。
2. **先看样本量为谁服务**：表 4.4 的 $n$ 由 $X$ 算，表 4.5 的效能却按 $Y$ 算；两张表必须成对读。只看表 4.4 会以为「样本量够大」，只看表 4.5 会以为「效能怎么这么低」。
3. **界值换算有前提**：式 (4.20) 假设两个检验的效应方向、方差结构、单侧 α、分配比相同；换终点若同时换了人群或缺失处理，换算就失去意义。
4. **p 值权重不是免费的**：用观测 p 值构造 $\omega_{ij}$ 会让权重依赖数据。作者的目的是「利用全部信息」，但监管上要预先固定权重或说明其对 I 类错误的影响。
5. **条件概率不是错误率**：$p_{1ij},p_{2ij}$ 是「信息性」的条件概率，不是检验的 size/power；不能把 $p_2$ 低直接解释为「治疗指数无效」。

## R 复算

`code/chapter-04.R` 用 R 4.6.0 实跑，exit 0；下面原样贴入输出。脚本覆盖：表 4.1 的算术与阈值敏感性、表 4.2 的可复算性说明、表 4.3 的策略计数、表 4.4/4.5 的样本量与效能、表 4.6/4.7 的应答者率、表 4.11 的三终点样本量、治疗指数的条件概率（含 200,000 次模拟核对）、式 (4.20) 的界值换算。**这是教学实现，不是原书代码/SAS 输出。**

```text
============================================================
第 4 章《终点选择》复算 —— 教学实现，不是原书代码/SAS 输出
============================================================

=== 1. 表 4.1 的算术与应答者定义（原书印刷 94 / PDF 117）===
治疗前均值 = 120.5（SD = 30.50）
治疗后均值 = 115.2（SD = 31.53）
绝对变化均值 = 5.3（SD = 2.83）
相对变化均值 = 4.8%（SD = 3.21%）
原书表 4.1 末行：120.5 (30.5) / 115.2 (31.53)，变化 5.3 / 5.1%

应答者定义对阈值很敏感：
  绝对变化 > 5 lb：4/10 = 40%
  绝对变化 >= 5 lb：6/10 = 60%
  相对变化 > 5%：3/10 = 30%
  相对变化 >= 5%：3/10 = 30%
原书正文用“超过 5 lb / 超过 5%”，得到 40% / 30%；
表 4.2 脚注却写“基于绝对变化大于 5 lb 的应答率为 60%”。
60% 只有在 >= 5 lb（含 5 lb）时才成立（6/10），与正文的 > 5 lb 不是同一阈值。
表 4.1 第 6 行印 90 -> 84（差应为 6），却把绝对变化印成 8、相对变化印成 8.9%；
按 6/90 应为 6.7%。末行 5.3 lb 与 5.1% 因而来自两套不相容的逐行数值；
按治疗前/治疗后原始值复算，平均绝对变化 5.3、平均相对变化 4.8%。

=== 2. 表 4.2 的转录与可复算性（原书印刷 95 / PDF 118）===
表 4.2 数值：绝对变化 5 lb -> 262；相对变化 5% -> 146；
  应答者（绝对变化 >5 lb）-> 12；应答者（相对变化 >5%）-> 19。
表 4.2 没有给出计算所用的 SD、效应量、单/双侧口径与检验类型，
仅凭本章文字无法逐格复算；本讲不把这些数当作可核验的原书结果。
若用表 4.1 的绝对变化 SD = 2.83、δ = 5.5、双侧 5%、80% 效能，
两样本平行设计的每组样本量约为：
  n/组 = 2*(z0.975+z0.80)^2*sd^2/5.5^2 = 4.16
与 262/146 相差一个数量级，说明表 4.2 用的是另一套未写出的参数。

=== 3. 表 4.3：4 类终点 × 2 类界值的策略表（原书印刷 96 / PDF 119）===
        endpoint         margin cell
     E1 绝对变化 δ1 绝对差界值    I
     E2 相对变化 δ1 绝对差界值   II
 E3 绝对差应答者 δ1 绝对差界值  III
 E4 相对差应答者 δ1 绝对差界值   IV
     E1 绝对变化 δ2 相对差界值    V
     E2 相对变化 δ2 相对差界值   VI
 E3 绝对差应答者 δ2 相对差界值  VII
 E4 相对差应答者 δ2 相对差界值 VIII
注意：原书表 4.3 把 E4×δ2 也印成 VII（与 E4×δ1 重号），按 I–VIII 的编号应为 VIII。

=== 4. 表 4.4：绝对差与相对差的样本量（原书印刷 104 / PDF 127）===
设定：单侧 α = 0.05（z0.95 = 1.645），效能 80%（z0.80 = 0.842），ρ = 1。
式 (4.9) 的 n/组 = (zα+zβ)^2*(V_T+V_R)*(1+1/ρ)/(effect-δ1)^2，
其中 V_T+V_R = (σT^2+σΔT^2)+(σR^2+σΔR^2)，按表中两个方差和相加。

绝对差（effect = 0.20，δ1 = .50/.60/.70）与相对差（δ2 = .40/.50/.60）：
  δ1=0.50：复算 275 343 412 412 481 550 550 618 687；书表 275 344 413 413 481 550 550 619 687
  δ1=0.60：复算 155 193 232 232 270 309 309 348 386；书表 155 194 232 232 271 310 310 348 387
  δ1=0.70：复算 99 124 148 148 173 198 198 223 247；书表 99 124 149 149 174 198 198 223 248
  δ2=0.40：复算 309 464 618；书表 310 464 619
  δ2=0.50：复算 137 206 275；书表 138 207 275
  δ2=0.60：复算 77 116 155；书表 78 116 155
复算与书表逐格一致（个位差 1 为舍入）；表 4.4 的 n 是每组样本量，不是总数。

=== 5. 表 4.5：用 X 的样本量做 Y 的检验（原书印刷 105 / PDF 128）===
先用式 (4.9) 以绝对差确定 n，再用式 (4.11) 以相对差计算效能。
式 (4.11)：power = Φ((δ2-effect_Y)/se - zα)，se = sqrt((1/nT+1/nR)*V_Y)。

effect = 0.20（取 V_X = 2、V_Y = 1）：
  δ1=0.50，n/组=275：δ2=.40 -> 75.8%，δ2=.50 -> 96.9%，δ2=.60 -> 99.9%
  δ1=0.60，n/组=155：δ2=.40 -> 54.5%，δ2=.50 -> 84.0%，δ2=.60 -> 96.9%
  δ1=0.70，n/组=99：δ2=.40 -> 40.6%，δ2=.50 -> 67.9%，δ2=.60 -> 87.9%
effect = 0.30（取 V_X = 2、V_Y = 1）：
  δ1=0.50，n/组=618：δ2=.40 -> 54.5%，δ2=.50 -> 96.9%，δ2=.60 -> 100.0%
  δ1=0.60，n/组=275：δ2=.40 -> 31.8%，δ2=.50 -> 75.8%，δ2=.60 -> 96.9%
  δ1=0.70，n/组=155：δ2=.40 -> 22.2%，δ2=.50 -> 54.5%，δ2=.60 -> 84.0%
书表首行（effect .20、δ1 .50、V_X=2、V_Y=1）：75.8 / 96.9 / 99.9，与复算一致。
读法：δ2 不变时，δ1 越宽 -> 用 X 算出的 n 越小 -> Y 的效能越低；
切换终点不是换一个“说法”，而是换了效应尺度、方差和界值，效能会显著改变。

=== 6. 表 4.6/4.7：应答者率的样本量与效能（原书印刷 106–107）===
c1 - (µT+µΔT) = 0 -> p_AT = 0.5；c1 - (µR+µΔR) = -0.60 或 -0.80。
c1-(µR+µΔR) = -0.60：
  δ3=0.25：复算 398/283/227/227/194/172；书表 399/284/228/228/195/173
  δ3=0.35：复算 85/72/65/65/60/56；书表 85/73/65/65/60/56
  δ3=0.45：复算 36/32/30/30/28/27；书表 36/33/31/31/29/28
c1-(µR+µΔR) = -0.80：
  δ3=0.25：复算 2190/898/557/557/410/329；书表 2191/898/558/558/410/329
  δ3=0.35：复算 152/117/98/98/86/78；书表 153/117/98/98/86/78
  δ3=0.45：复算 50/43/39/39/36/34；书表 51/44/40/40/37/34
表 4.7 的效能（取 δ3=.25、c1 差 -.60、V_X=V_Y 首格）：
  δ4=0.35：复算 75.0%；书表 75.1%
  δ4=0.40：复算 97.0%；书表 97.0%
  δ4=0.45：复算 99.9%；书表 99.9%
复算与书表一致；表 4.7 用的是式 (4.18)（相对差应答者效能），不是正文写的 (4.14)。

=== 7. 表 4.11：OS/RR/TTP 的样本量（原书印刷 113 / PDF 136）===
单侧 α = 0.05，效能 90%（z0.90 = 1.282），均衡设计。
OS：6212.9（书 6213）
RR：44.8（书 45）
TTP：350.5（书 351）
公式按 Chow et al. (2018) 的样本量公式；表中数值可复算。
注意表 4.11 的 H_a 写 θ>δ，表注未说明 θ=h1/h2 中哪一组是分子；只有约定 h1=对照、h2=试验时才是非劣效方向。表注 π1=π1 应为 π1=π2。

=== 8. 治疗指数条件概率（式 4.30–4.34；教学构造参数）===
设定：J=2，K=1，n=25，σ1=σ2=1，ρ=0.5，θ=(0.4, 0)，δ=(0.2, 0.2)，α=0.05。
c_j = δ_j + zα σ_j/√n；d = Σω_j c_j；φ = Σω_j θ_j；η² = ω'Σω。

ω1 = 0.20：
      p1    p2
e1 0.026 0.934
e2 0.944 0.539
ω1 = 0.50：
      p1    p2
e1 0.110 0.992
e2 0.885 0.126
ω1 = 0.80：
      p1    p2
e1 0.490 0.999
e2 0.846 0.027
读法：p1 是“已知单个终点有信息时，复合指数也有信息”的概率；
p2 是反向条件概率。p2 可以很低，即使 p1 很高——复合指数的信息可能来自另一个终点。

模拟（200000 次，ω1=0.5）：
  e1：公式 p1=0.110、p2=0.992；模拟 p1=0.109、p2=0.992
  e2：公式 p1=0.885、p2=0.126；模拟 p1=0.882、p2=0.127

=== 9. 界值换算（式 4.20 的教学算例）===
等效能条件：V_X/(δ1-effect_X)^2 = V_Y/(δ2-effect_Y)^2。
取 effect_X=effect_Y=0.20、V_X=2、V_Y=1：
  δ1=0.50 -> δ2=0.412
  δ1=0.55 -> δ2=0.447
  δ1=0.60 -> δ2=0.483
  δ1=0.65 -> δ2=0.518
  δ1=0.70 -> δ2=0.554
δ1=.50 对应 δ2≈.412，接近表 4.5 的 δ2=.40；换算后两组策略才在同一条效能曲线上比较。

=== 复算结束 ===
```

## 案例 4.1　体重下降试验的终点选择（教学构造，不是原书数据）

**背景**：某女性体重管理试验，10 名受试者的治疗前、治疗后体重如表 4.1。申办方要在「绝对变化 5 lb」「相对变化 5%」「绝对差应答者率」「相对差应答者率」四个终点中选一个作为主要终点。

**步骤 1：算描述量**。平均绝对变化 5.3 lb；平均相对变化印刷值 5.1%，按前/后原始值复算为 4.8%（见原书问题第 59 条）；>5 lb 的应答率 40%，>5% 的应答率 30%。若把阈值改成 ≥5 lb，绝对差应答率变成 60%。**阈值必须先写进方案**，否则同一批数据可以报 40% 或 60%。

**步骤 2：选效应量与界值**。假设申办方希望检出 5.5 lb 的绝对变化，非劣效界值 δ1=0.50（标准化后）；相对差终点希望检出 5.5%，δ2=0.40。用表 4.4 的公式（单侧 5%、80% 效能、V_X=2、V_Y=1）：

- 绝对差：$n/组≈275$（V_X=2、δ1=.50、d_X=.20）；
- 相对差：$n/组≈310$（V_Y=1、δ2=.40、d_Y=.20）。

**步骤 3：检查切换后的效能**。若样本量按绝对差 275 例/组来定，却用相对差终点分析、δ2=0.40，则表 4.5 给出效能约 **75.8%**，低于名义 80%。若把 δ1 放宽到 0.70，n 降到 99 例/组，Y 的效能只剩 **40.6%**。这不是数据变差，而是样本量服务于另一个终点。

**步骤 4：换算界值**。若坚持用相对差终点，又要保持 80% 效能，可把 δ2 调到式 (T4.2) 的值：$δ2=0.20+\sqrt{1/2}(0.50-0.20)=0.412$。这样两个检验在同一条效能曲线上；但 δ2=0.412 是否仍是临床上可接受的「不可接受边界」，必须由临床与监管判断，不能由统计换算单独决定。

**结论**：终点选择不是「哪个 p 值小选哪个」。先固定阈值与界值的临床含义，再算样本量，再做界值换算；若换算后的界值失去临床意义，就不能用「效能相同」来辩护。

## 练习（10 道，答案折叠）

<details>
<summary>练习 4.1　表 4.1 的描述量与应答率</summary>

用表 4.1 计算：(a) 平均绝对变化；(b) 平均相对变化；(c) >5 lb 与 >5% 的应答率；(d) 为什么表 4.2 脚注写 60%。

**答案**：(a) 5.3 lb（按前/后原始值）；(b) 4.8%（按前/后原始值；书中 5.1% 用了第 6 行印错的 8.9%）；(c) 40%（4/10）与 30%（3/10）；(d) 60% 是「≥5 lb」的应答率（6/10），不是「>5 lb」；表 4.2 脚注与正文阈值不一致。
</details>

<details>
<summary>练习 4.2　六个假设与 (4.1) 的符号</summary>

写出 (4.1)–(4.6)，并指出 (4.1) 印刷版的符号错误。

**答案**：(4.1) 绝对差、(4.2) 相对差、(4.3) 绝对差应答者率之差、(4.4) 绝对差应答者率的相对差、(4.5) 相对差应答者率之差、(4.6) 相对差应答者率的相对差。(4.1) 印刷版把 $\mu_{\Delta R},\mu_{\Delta T}$ 前写成减号，正确应为加号；否则与 (4.7)/(4.9) 的 $X$ 均值 $\mu_j+\mu_{\Delta j}$ 不一致。
</details>

<details>
<summary>练习 4.3　推导 X 与 Y 的分布</summary>

从 $W_1\sim\mathrm{lognormal}(\mu,\sigma_1^2)$、$W_2=W_1(1+\Delta)$、$\Delta\sim\mathrm{lognormal}(\mu_\Delta,\sigma_\Delta^2)$ 出发，推导 $X=\log(W_2-W_1)$ 与 $Y=\log((W_2-W_1)/W_1)$ 的分布。

**答案**：$W_2-W_1=W_1\Delta$，对数正态的乘积均值为 $\mu+\mu_\Delta$、方差为 $\sigma_1^2+\sigma_\Delta^2$（独立），故 $X\sim N(\mu+\mu_\Delta,\sigma_1^2+\sigma_\Delta^2)$；$(W_2-W_1)/W_1=\Delta$，故 $Y\sim N(\mu_\Delta,\sigma_\Delta^2)$。
</details>

<details>
<summary>练习 4.4　复算表 4.4 一格</summary>

取 $d_X=0.20$、$\delta_1=0.55$、$V_X=2.0$（两个分量各 1.0）、单侧 5%、80% 效能、$\rho=1$，用 (4.9) 求每组样本量，并与表 4.4 的 202 比较。

**答案**：$n_T=(1.645+0.842)^2\times(1.0)\times2/(0.20-0.55)^2=6.183\times2/0.1225≈201.8$，取整 202，与书表一致。
</details>

<details>
<summary>练习 4.5　切换终点的效能</summary>

若用 $d_X=0.20$、$\delta_1=0.60$ 算出 $n=155$/组，却按 $Y$、$\delta_2=0.40$ 分析，效能是多少？用 (4.11) 计算并解释。

**答案**：$se=\sqrt{2/155}=0.1136$；$z=(0.40-0.20)/0.1136-1.645=1.761-1.645=0.116$；$\Phi(0.116)≈54.5\%$。效能远低于 80%，因为样本量按 $X$ 的界值算，而 $Y$ 的界值更严。
</details>

<details>
<summary>练习 4.6　界值换算</summary>

取 $d_X=d_Y=0.20$、$V_X=2$、$V_Y=1$、$\delta_1=0.60$，求等效能的 $\delta_2$。

**答案**：$\delta_2=0.20+\sqrt{1/2}(0.60-0.20)=0.20+0.2828=0.483$。
</details>

<details>
<summary>练习 4.7　表 4.6 的应答率</summary>

取 $c_1-(\mu_T+\mu_{\Delta T})=0$、$c_1-(\mu_R+\mu_{\Delta R})=-0.60$、$V_X=2$，求 $p_{A_T},p_{A_R}$，并计算 $\delta_3=0.25$ 时的每组样本量。

**答案**：$p_{A_T}=1-\Phi(0)=0.5$；$p_{A_R}=1-\Phi(-0.60/\sqrt2)=1-\Phi(-0.4243)=0.664$。$n=(1.645+0.842)^2[0.25+0.664(0.336)]/(0.664-0.5-0.25)^2=6.183(0.473)/( -0.086)^2≈398$，与书表 399 一致（舍入）。
</details>

<details>
<summary>练习 4.8　表 4.7 的效能公式</summary>

为什么表 4.7 的效能不能用 (4.14) 算？应使用哪个公式？

**答案**：(4.14) 是绝对差应答者率的效能，表 4.7 分析的是相对差应答者率（(4.4)/(4.16)），应使用 (4.18)，把 $p_{A_j}$ 与 $\delta_4$ 代入；若误用 (4.14)，分子与方差都不对。
</details>

<details>
<summary>练习 4.9　表 4.11 的 OS 样本量</summary>

用 $z_{0.95}=1.645$、$z_{0.90}=1.282$、$p_o=0.14$、$\theta^*=1$、$\delta=0.82$，复算 OS 的 6213。

**答案**：$n=(1/(0.25\times0.14))(1.645+1.282)^2/(\ln1-\ln0.82)^2=28.571\times8.567/0.0394≈6213$。
</details>

<details>
<summary>练习 4.10　治疗指数的条件概率</summary>

在 $J=2$、$\theta=(0.4,0)$、$\delta=(0.2,0.2)$、$n=25$、$\sigma_1=\sigma_2=1$、$\rho=0.5$、$\omega_1=0.5$ 下，用 (4.32)/(4.33) 求 $p_{1,1},p_{2,1}$ 并解释非对称性。

**答案**：$c_1=c_2=0.529$，$d=0.529$，$\varphi=0.2$，$\eta=0.866$；$a=(0.529-0.4)\times5=0.645$，$b=(0.529-0.2)\times5/0.866=1.90$，$\rho^*=0.866$。$p_{1,1}≈0.110$，$p_{2,1}≈0.992$。$p_1$ 小是因为「e1 有信息」时 I 仍可能不超过阈值；$p_2$ 大是因为 I 一旦有信息，e1 很可能也有信息。两者不是同一个条件事件。
</details>

<details>
<summary>自检 A　为什么「预先指定主要终点」是监管要求</summary>

用多重性语言解释：如果允许在四个派生终点与两种界值之间事后挑选，实际 I 类错误会怎样？

**答案**：每个检验各有 5% 的拒绝概率；在多个相关终点/界值中取「最有利」的结果，等于对多个机会取最大值，整体拒绝概率大于 5%。预先指定主要终点把比较次数固定为一次，是控制总体 I 类错误的最低要求。
</details>

<details>
<summary>自检 B　单侧与双侧的样本量</summary>

为什么本章的非劣效样本量用 $z_{0.95}=1.645$，而不是 $z_{0.975}=1.96$？若误用 1.96，样本量会偏大还是偏小？

**答案**：非劣效是单侧检验，H0 只在一侧；用单侧 5% 分位数 1.645。误用双侧 1.96 会把 α 当成双侧 5%，样本量偏大（约 20%–30%），效能高于名义值但代价是更多受试者。
</details>

<details>
<summary>自检 C　p1/p2 不是 size/power</summary>

为什么不能把 $p_{2ij}$ 低解释为「治疗指数没有预测性」？

**答案**：$p_{2ij}=\Pr(e_j\text{ 有信息}\mid I_i\text{ 有信息})$ 是条件概率，不是 H0 下的拒绝概率；$I_i$ 的信息可能来自其他终点，$e_j$ 本身仍可能有信息。把条件概率当作检验的 size/power 会混淆「信息性」与「错误率」。
</details>

## 英汉术语

| English | 中文 | 读法 |
|---|---|---|
| primary endpoint | 主要终点 | 方案预先指定，用于主要分析 |
| derived endpoint | 派生终点 | 由同一批数据派生的变化/比例 |
| absolute change | 绝对变化 | 基线到终点的差值 |
| relative change | 相对变化 | 差值除以基线，常以百分比表示 |
| responder | 应答者 | 变化超过预设阈值的受试者 |
| responder analysis | 应答者分析 | 用比例代替连续变化 |
| non-inferiority margin | 非劣效性界值 | H0 侧的「不可接受」边界 |
| lognormal | 对数正态 | 取对数后为正态 |
| Slutsky theorem | Slutsky 定理 | 用相合估计替代未知参数后极限分布不变 |
| allocation ratio | 分配比 | $n_R/n_T=\rho$ |
| one-sided test | 单侧检验 | 非劣效/优效默认单侧 |
| composite endpoint | 复合终点 | 多个结局合并为一个终点 |
| co-primary endpoint | 共同主要终点 | 多个终点都须显著 |
| overall survival (OS) | 总生存 | 肿瘤试验常用终点 |
| progression-free survival (PFS) | 无进展生存 | 到进展或死亡的时间 |
| objective response rate (ORR) | 客观缓解率 | 肿瘤缩小达阈值的比例 |
| time to progression (TTP) | 疾病进展时间 | 到进展的时间 |
| tumor-related signs and symptoms (TSS) | 肿瘤相关症状与体征 | 症状获益终点 |
| therapeutic index | 治疗指数（本章） | 多终点效用函数，不是毒理学比值 |
| utility function | 效用函数 | 把多个终点合成为一个分数 |
| weight vector | 权重向量 | 各终点在指数中的权重 |
| conditional probability | 条件概率 | $p_1=\Pr(I\mid e)$、$p_2=\Pr(e\mid I)$ |
| bivariate normal | 二元正态 | $(e_j,I_i)$ 的联合分布 |
| correlation | 相关系数 | $\rho$ 与 $\rho^*$ 不是同一个量 |
| informative | 有信息的 | 超过预设阈值 $c_j$ 或 $d_i$ |
| threshold | 阈值 | $c_j,d_i$ 由界值、α、方差决定 |
| predictability | 可预测性 | 一个量能否由另一个量推出 |
| principal stratum | 主层 | 与 estimand 有关的亚群（教学补充） |
| estimand | 估计目标 | 终点切换会改变估计目标（教学补充） |

## 易错点（20 条）

1. **把绝对变化与相对变化当成同一件事**：它们的均值、方差、界值都不同。
2. **把应答者阈值写成「5 lb」而不写 > 或 ≥**：40% 与 60% 只差一个等号。
3. **直接引用表 4.2 的 262/146/12/19**：本章没有给计算参数，不能当作可复算的原书结果。
4. **把表 4.4 的 n 当成总样本量**：它是每组样本量；总样本量是 $(1+\rho)n_T$。
5. **非劣效用双侧 1.96**：本章用单侧 1.645；误用会让样本量偏大。
6. **把 (4.12) 的分母照抄成 $X$ 的均值差**：$Y$ 的效应量是 $\mu_{\Delta R}-\mu_{\Delta T}$。
7. **把表 4.5 的效能当成 80%**：它按 $Y$ 的界值计算，常常远低于 80%。
8. **以为放宽 δ1 总会提高效能**：δ1 越大，n 越小，切换终点后的效能反而下降。
9. **把界值换算当成科学等价**：式 (4.20) 只保证同一条效能曲线，不保证同一个临床问题。
10. **把表 4.7 用 (4.14) 复算**：表 4.7 是相对差应答者，应用 (4.18)。
11. **把表 4.8/4.9 的「绝对差/相对差」当成 $E_3/E_4$ 的终点切换**：它们同属 $E_4$，只是界值尺度不同。
12. **在应答者比例很小时使用正态近似**：$np$ 或 $n(1-p)$ 太小时，Slutsky 近似不可靠。
13. **把 15 种复合终点组合当成 15 个独立检验**：组合是构造方式，不是 15 次比较。
14. **把表 4.10 的 13 与 (9) 当成 18 的子类相加**：13+(9)=22>18，结构不成立。
15. **把 Figure 4.1 的申请数当成药物数**：柱高是申请/适应证计数，不是药物数。
16. **把表 4.11 的 $H_a$ 当成非劣效方向**：表写的是 $\theta>\delta$，是优效性方向。
17. **用观测 p 值构造权重却不说明**：权重依赖数据，可能影响 I 类错误。
18. **把 $p_{1ij}$ 与 $p_{2ij}$ 当成对称的**：分子相同，但分母是不同条件概率。
19. **把 $\rho^*$ 当成原终点的 $\rho$**：$\rho^*$ 是 $e_j$ 与复合指数的相关，含权重与所有分量。
20. **把治疗指数当成毒理学的 therapeutic index**：本章是效用函数，不是安全性与有效性的比值。

## 原书问题记录（第 46–60 条）

46. **(4.1) 的 $\mu_\Delta$ 符号**：印刷版 $(\mu_R-\mu_{\Delta R})-(\mu_T-\mu_{\Delta T})\ge\delta_1$ 与 $X$ 均值 $\mu_j+\mu_{\Delta j}$ 及 (4.7)/(4.9) 不一致；应为加号（PDF 120 / 印刷 97–98）。
47. **表 4.2 的 60% 脚注**：正文与表 4.1 给 >5 lb 的应答率 40%，脚注写 60%；60% 只在 ≥5 lb 时成立（PDF 117–118 / 印刷 94–95）。表 4.2 的样本量还缺少计算参数，无法复算。
48. **表 4.3 的 VII 重号**：$E_4\times\delta_2$ 应为 VIII，书中印成 VII（PDF 119 / 印刷 96）。
49. **4.1 的节号引用错位**：数值研究是 4.4.3，治疗指数是 4.5，结语是 4.6；引言写成 4.5/4.6/last（PDF 118 / 印刷 95）。
50. **(4.12) 的分母尺度**：用 $X$ 的均值差代替 $Y$ 的效应量；应为 $\mu_{\Delta R}-\mu_{\Delta T}-\delta_2$（PDF 123 / 印刷 100）。
51. **表 4.7 的公式引用**：正文说用 (4.14)，实际应用 (4.18)（PDF 126 / 印刷 103）。
52. **表 4.9 的样本量来源**：正文说样本量由绝对差应答者率确定，实际用表 4.8 的相对差应答者率样本量（PDF 126 / 印刷 103）。
53. **表 4.10 的计数结构**：13 下面紧跟 (9) 与 (4)，且 9+4=13；正文说 9 项 RR+TSS，表里 RR+TSS=2、仅 TSS=2。(9)/(4) 若为 13 的子计数，则与后面的 2/2 重复；若为独立项，57 加不出来（PDF 134 / 印刷 111）。
54. **Figure 4.1 的年份与计数单位**：图注 “during 2008 and 2016” 应为 between；图中 Multiple 柱是 12 项申请（1 项加速批准），正文说 12 种药物，数字相同但单位不同（PDF 134 / 印刷 111）。
55. **表 4.11 的方向与下标**：表题非劣效，$H_a$ 却是 $\theta>\delta$；表注 $\pi_1=\pi_1$ 应为 $\pi_1=\pi_2$（PDF 136 / 印刷 113）。
56. **(4.38) 的编号引用**：正文把 (4.38) 写成 (4.15)，把 (4.37) 写成 (15)，表 4.12 标题写成 (16)（PDF 141–142 / 印刷 118–119）。
57. **$\omega_i^{(-j)}$ 的说明**：应把第 $j$ 个分量置 0，书中写第 $i$ 个（PDF 141 / 印刷 118）。
58. **(4.21) 的绝对值符号**：等式两侧被一对大绝对值符号包住，数学上不成立；应为普通等式或分段条件（PDF 125 / 印刷 102）。
59. **表 4.1 第 6 行的算术不一致**：90→84 的差为 6，表中印 8；相对变化印 8.9%，按 6/90 应为 6.7%。末行 5.3 lb 与 5.1% 来自两套不相容的逐行数值：5.3 对应前/后差值的 53，5.1% 对应印出的 8.9%；按原始值复算相对变化均值为 4.8%（PDF 117 / 印刷 94，R 输出第 1 节）。
60. **(4.7) 的组序与方向**：(4.7) 用 $\bar x_{\cdot R}-\bar x_{\cdot T}+\delta_1$，但 (4.8)/(4.9) 对应 $\bar x_{\cdot T}-\bar x_{\cdot R}+\delta_1$；按 H0 的方向，拒绝域应落在 R−T 较小的一侧，书中 R/T 写反（PDF 122 / 印刷 99）。

> 说明：第 46–59 条是本讲核对英文 PDF 后新增的记录；第 30–45 条见第 03 讲。另有排版层面的 `ABLE 4.`、`LE 4.12` 等表题截断，属 PDF 提取/排版问题，不单列。

## 复习验收清单（28 项）

- [ ] 能说出四类派生终点与两类界值，画出 4×2 策略表；
- [ ] 能写出对数正态模型，推出 $X,Y$ 的分布；
- [ ] 能写出六个假设，指出 (4.1) 的符号错误；
- [ ] 能写出 (4.7)–(4.12)，说明单侧 $z_\alpha$ 与分配比 $\rho$；
- [ ] 能写出 (4.13)–(4.19)，解释 $p_{A_j}$ 与 Slutsky；
- [ ] 能复算表 4.4 的至少三个单元格；
- [ ] 能复算表 4.5 的至少三个单元格；
- [ ] 能解释「放宽 δ1 → n 变小 → 切换终点效能下降」；
- [ ] 能用式 (4.20)/(T4.2) 做界值换算；
- [ ] 能说出界值换算的前提与局限；
- [ ] 能区分表 4.6 与表 4.7 的「样本量终点/效能终点」；
- [ ] 能指出表 4.7 的公式引用错误；
- [ ] 能列出 OS/RR/TTP/TSS 的 15 种复合组合；
- [ ] 能读出表 4.10 的 57 例结构与 9/2 错位；
- [ ] 能说出 Figure 4.1 的申请数/药物数区别；
- [ ] 能复算表 4.11 的 6213/45/351；
- [ ] 能指出表 4.11 的 $H_a$ 方向问题；
- [ ] 能定义治疗指数 (4.23) 与权重 (4.27)；
- [ ] 能写出线性指数 (4.28)；
- [ ] 能写出 $p_1,p_2$ 的 (4.30)–(4.33)；
- [ ] 能推导 $p_2/p_1<1$ 的条件 (4.35)；
- [ ] 能解释 $\rho=1,\sigma_1=\sigma_2/\tau$ 的特殊结论；
- [ ] 能说出 $p_1,p_2$ 不是 size/power；
- [ ] 能指出用 p 值构造权重的监管问题；
- [ ] 能复述 (4.1)–(4.6) 的六个临床策略；
- [ ] 能说出终点选择与 estimand 的关系（教学补充）；
- [ ] 能列举本章至少六条原书问题（46–60）；
- [ ] 能用自己的话回答「哪个终点在说真话」为什么没有简单答案。

## 下一讲

**第 5 章　非劣效性/等效性界值**（印刷 123–152 / PDF 146–175，译本 `chapter12.html`）。第 4 章已经反复用到非劣效界值 δ1/δ2，但没有回答「δ 应该定多大」。第 5 章专门讨论界值的类型、非劣效假设、历史数据法与假阳性率风险法。预习时先回看第 2 章 2.4.3 与第 3 章 3.2 的区间假设，把「δ 是临床可接受边界，不是 α」这句话带进去。
