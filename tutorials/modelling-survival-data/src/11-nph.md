# 第 11 章　非比例风险与机构间比较

## 学习目标

读完这一讲，你应该能够：

1. 说清**非比例风险**（non-proportional hazards）的两种典型形态——**早期交叉**与**延迟分离**——并解释为什么这两种情形下"某时点的生存率"和"整条曲线的单一 HR"都不足以概括治疗效应；
2. 从 Cox 模型 (11.1) 推导**互补 log-log 模型** (11.2)，说明 $\beta_0=\log\{-\log S_0(\tau)\}$ 的含义，以及为什么这个链接函数（而不是 logit）与"到 $\tau$ 为止的事件概率"自然对应；
3. 用二元回归拟合 (11.2)，读懂偏差表（表 11.1），并复述例 11.1 的结论：治疗对 12 个月内复发概率没有显著影响（HR 1.20，95% CI 0.35–4.11）；
4. 写出**分层比例风险模型** $h_{ij}(t)=\exp(\beta'x_{ij})h_{0j}(t)$，说明它与分层 log-rank 的等价性，以及"分层变量不能进入线性部分"这一限制；
5. 构造**分段 Cox 模型** (11.3) 的时变变量 $X_j(t)$，说明它如何把"区间内 PH、区间之间不同"变成一次普通的 Cox 拟合；
6. 复述例 11.2：普通 Cox 得 HR 1.11（P = 0.64），分段 Cox 的 $-2\log\hat L$ 从 614.946 降到 602.372（12.57，3 df，P ≈ 0.006），四个区间的 HR 为 2.40 / 0.78 / 0.33 / 0.31；
7. 定义**受限平均生存时间** $\mu(t_0)=\mathrm{E}(\min\{T,t_0\})=\int_0^{t_0}S(u)\,\mathrm{d}u$，用 KM 曲线下面积估计它，并写出它的 Greenwood 型标准误；
8. 用**伪值** (11.4) 把 RMST 变成一个个体的"观测值"，再用对数线性模型做回归；解释为什么删失个体的伪值会等于 $t_0$；
9. 复述例 11.3：胃癌两组 5 年 RMST 为 661.31（se 74.45）与 571.89（se 94.04），差 89.4 天，但 F = 0.56、P = 0.46，没有显著差异；
10. 定义 **RAFR** (11.5)/(11.7)，说清"观察失败率 / 期望失败率 × 总体失败率"里三个量各从哪里来，以及风险校正生存函数 (11.6) 的作用；
11. 用 Poisson 分布给失败数构造**近似与精确区间**（式 11.9 的 gamma 关系），并说明为什么观察数 $\ge 9$ 时两者几乎一致；
12. 用带 offset 的 **Poisson 对数线性模型** (11.11) 复现表 11.8，并解释**随机机构效应**带来的两个后果——收缩与更短的区间。

## 先修检查

- 第 2 讲：Kaplan–Meier、Nelson–Aalen、log-rank、分层 log-rank、Greenwood 公式；
- 第 3 讲：Cox 模型、偏似然、Breslow 基线、$S_i(t)=\{S_0(t)\}^{\exp(\beta'x_i)}$（式 3.26）、风险校正生存函数（3.11.1 节）；
- 第 4 讲：比例风险检验、Schoenfeld 残差（本章 12 章会再用到）；
- 第 6 讲：分段指数模型、用切点把时间轴切开；
- 第 8 讲：时变变量、计数过程格式 $(Start,Stop]$、`survSplit` 式的数据展开；
- 第 10 讲（若已读）：脆弱性模型、随机效应、收缩；
- 基础：二元回归的偏差（deviance）、Poisson 回归、offset、gamma 分布与 Poisson 的关系。

> **一句话路线图**：11.1 处理"风险比随时间变"的**时点**问法（cloglog）；11.2 处理"层内 PH、层间不 PH"的**分层**问法与**分段**问法；11.3 给出不依赖 PH 的**效应概括**（RMST 与伪值）；11.4 把这套思路搬到**机构比较**（RAFR、Poisson、随机效应）；11.5 是延伸阅读。

> **本章的贯穿问题**：前六讲的所有推断都建立在"HR 是一个常数"上。本章要回答的是——**当 HR 不是常数时，我们还能说什么？** Collett 给了三条出路：把问题降维成一个时点的概率（11.1）、把时间切成几段各给一个 HR（11.2）、换一个不依赖 PH 的概括量（11.3）。11.4 则是这三条思路在"医院排名"这个高频场景下的落地。

---

## 11.1 非比例风险

### 11.1.1 两种典型形态

Collett 用两个假想的临床试验开场，这两个图景值得记住，因为它们对应着完全不同的临床叙事。

**图景一：手术 vs 化疗（图 11.1）**。手术有**围手术期风险**——麻醉、感染、并发症，所以早期死亡风险高；但挺过手术的人预后更好。于是两条生存曲线在早期分开（手术组更低），大约两年后交叉，之后手术组一路领先。这就是**长期优势以短期超额死亡为代价**。

**图景二：手术 + 化疗 vs 单纯手术（图 11.2）**。化疗的毒性集中在用药期，早期风险高；但化疗带来的获益是持续的。于是曲线在早期分开、之后逐渐拉开，两年时的生存率差异**可能反而不明显**——因为差异主要体现在曲线的中段，而不是终点。

这两个图景说明同一件事：**"HR 是常数"这个假定，在这两种情形下都不成立**。而它们对分析的后果不同：

- 图景一里，**两年生存率**是一个合理的概括——因为两年后差异大致恒定，问题变成"能否活过两年"；
- 图景二里，**两年生存率会掩盖治疗差异**——因为两条曲线在两年时可能几乎重合，但整条曲线的形状完全不同。

Collett 的结论是：**先看图，再决定问什么问题**。不要一上来就拟合 Cox 模型。

### 11.1.2 为什么"某时点的生存率"是个不完整的答案

把终点定义成"到 $\tau$ 为止是否发生事件"，有几个明显的代价（Collett 在 11.1 节明确列出）：

1. **所有人都必须随访到 $\tau$**，否则无法判定；在此之前死亡的数据都不能用；
2. **浪费信息**——一个在 3 个月死亡的人和一个在 23 个月死亡的人，在"24 个月生存率"这个终点下都是 0，但他们的临床含义完全不同；
3. **$\tau$ 的选择会影响结论**。如果 $\tau$ 选在曲线交叉点附近，你会得出"没有差异"；选在交叉点之后，你会得出"新疗法更好"；
4. **$\tau$ 必须是事先指定的**。用数据挑一个"好看的" $\tau$，显著性检验就失效了。Collett 在例 11.1 之后专门强调了这一点：

> 严格地说，只有当那个时刻在研究开始时就已指定时，基于特定时刻生存概率的分析才是有效的……若利用数据来提示诸如两年后仍生存的概率这样的终点，则在解释显著性检验的结果时需要有所谨慎。（原书 11.1.1 节末）

### 11.1.3 从 Cox 模型推出互补 log-log 模型

设第 $i$ 个患者在时刻 $\tau$ 的风险服从 Cox 模型

$$
h_i(\tau)=\exp(\eta_i)\,h_0(\tau),\qquad \eta_i=\beta'x_i=\beta_1x_{1i}+\cdots+\beta_px_{pi}.
$$

由第 3 讲的式 (3.26)，生存函数是

$$
S_i(\tau)=\{S_0(\tau)\}^{\exp(\eta_i)}. \tag{11.1}
$$

记 $p_i(\tau)$ 为"事件在 $\tau$ 之前（含 $\tau$）发生"的概率，则 $p_i(\tau)=1-S_i(\tau)$，即

$$
p_i(\tau)=1-\{S_0(\tau)\}^{\exp(\eta_i)}.
$$

两边取两次对数：

$$
\log[-\log\{1-p_i(\tau)\}]=\eta_i+\log\{-\log S_0(\tau)\}.
$$

记 $\beta_0=\log\{-\log S_0(\tau)\}$，就得到**互补 log-log 模型**：

$$
\log[-\log\{1-p_i(\tau)\}]=\beta_0+\beta_1x_{1i}+\beta_2x_{2i}+\cdots+\beta_px_{pi}. \tag{11.2}
$$

这个推导里有两件事值得停下来看：

**第一，链接函数不是随手选的。** logit 链接对应**比例优势**（odds 成比例），cloglog 链接对应**比例风险**。具体地，$\log[-\log\{1-p\}]$ 是 $p$ 的 cloglog 变换；对它做线性建模，等价于对生存函数做幂变换，也就等价于 PH。所以 (11.2) 不是"另一种二元回归"，它是 **Cox 模型在固定时点上的重新参数化**。$\beta$ 仍然是 log-hazard ratio。

**第二，$\beta_0$ 携带了基线生存函数的信息。** $\beta_0=\log\{-\log S_0(\tau)\}$，所以

$$
\hat S_0(\tau)=\exp\{-e^{\hat\beta_0}\}.
$$

这就是例 11.1 里 $S_0(12)=0.75$ 的来源。

**拟合方式**：构造二元反应变量 $Y_i=1$ 若个体在 $\tau$ 前发生事件，否则 $0$；用 cloglog 链接的二元回归拟合。比较模型仍用 $-2\log\hat L$（这里叫**偏差**，deviance），嵌套模型之差渐近 $\chi^2$。

**一个容易忽略的条件**：这个模型只用到"$\tau$ 之前是否发生事件"，所以**随访不足 $\tau$ 且未发生事件的人无法判定**，必须剔除或做特殊处理。例 11.1 剔除的三位患者正是这种情况。

### 11.1.4 例 11.1　溃疡复发

数据来自第 9 章的溃疡试验（表 9.1）：43 位患者，比较治疗 A 与 B，随访 12 个月。

**第一步：确定事件与剔除**。

- 12 个月内复发：11 人（患者 1, 10, 14, 15, 17, 18, 26, 27, 30, 32, 37）；
- 6 个月时检查阴性、此后失访：3 人（患者 16, 28, 34）。他们的 12 个月状态**未知**，剔除；
- 剩下 $43-3=40$ 人，其中 11 人复发。

**第二步：定义协变量**。

- `Treat`：A = 0，B = 1；
- `Dur`：病程 < 5 年 = 0，≥ 5 年 = 1；
- `Age`：连续。

**第三步：拟合一系列 cloglog 模型**，得到表 11.1。

| 模型中的变量 | 偏差 | 自由度 |
|---|---|---|
| 常数项 | 47.054 | 39 |
| Dur | 47.012 | 38 |
| Age | 46.774 | 38 |
| Treat | 46.969 | 38 |
| Dur + Age | 46.754 | 37 |
| Dur + Treat | 46.927 | 37 |
| Age + Treat | 46.676 | 37 |
| Dur + Age + Treat | 46.652 | 36 |
| Dur + Age + Treat + Treat × Dur | 46.646 | 35 |
| Dur + Age + Treat + Treat × Age | 46.382 | 35 |

**怎么读这张表**：

- 空模型偏差 47.054，39 df。加入 `Dur` 只降到 47.012，**降 0.042**，1 df，远不显著；
- 加入 `Age` 降到 46.774，降 0.280，也不显著；
- 加入 `Treat` 降到 46.969，降 0.084，**不显著**；
- 在 `Dur + Age` 上再加 `Treat`：46.754 → 46.652，降 0.102，仍不显著；
- 两个交互项分别只降 0.006 与 0.270，也都不显著。

所以结论是：**没有任何一个变量对 12 个月内复发的概率有显著影响**。

> **原书勘误（重要）**：英文原文与中译本在此处都写作 "This leads to the conclusion that the treatment to which a patient has been randomised **does affect** the probability of an ulcer recurrence in the first year."（中译："由此得出的结论是，患者被随机分配所接受的治疗**确实会**影响第一年内溃疡复发的概率。"）但这句话与它前面的三句（"not significant"、"nowhere near significant"）以及紧随其后的段落（"this hazard ratio is not significantly different from unity"）**直接矛盾**。从上下文看，原意应为 **does not affect**。本讲义按"无显著影响"讲解，并在此标明原文的这处笔误。

**第四步：只含 Treat 的模型**。

| 量 | 估计 | 标准误 |
|---|---|---|
| $\hat\beta_{\text{Treat}}$ | 0.181 | 0.629 |
| $\hat\beta_0$ | −1.246 | — |

- HR $=e^{0.181}=1.20$，即治疗 B 的复发风险比 A 高 20%；
- 95% CI：$0.181\pm1.96\times0.629$，即 $(-1.052,\,1.414)$，取指数得 $(0.35,\,4.11)$；
- 区间包含 1，与"不显著"一致。

**第五步：还原概率**。

$$
\hat S_0(12)=\exp\{-e^{-1.246}\}=0.750,
$$

所以治疗 A 的 12 个月复发概率是 $1-0.750=0.25$；治疗 B 是

$$
1-\hat S_0(12)^{\exp(0.181)}=1-0.750^{1.198}=0.29.
$$

**这里有一个必须讲清楚的细节**。Collett 先写"治疗 A 的复发概率估计为 $\exp(-e^{-1.246})=0.75$"，然后说"这些估计假定所有患者最终都会复发，因而并无意义"。这句话的意思是：

- $0.75$ 是 $\hat S_0(12)$，不是复发概率；
- 如果把它当成"最终不复发概率"，就等于假定 $S_0(\infty)=0.75>0$，即 25% 的人**永远不复发**——这在生物学上并非不可能，但**这个模型无法估计它**，因为数据只观察到 12 个月；
- 模型能说的只是"12 个月内复发的概率"，即 $1-S_0(12)=0.25$。

这是一个很好的例子：**同一个参数，在不同的外推假设下有不同的解释**。cloglog 模型只对 $\tau$ 负责。

**教学补充（cloglog 与 logit 的数值差别）**：当 $p$ 很小（< 0.1）时，$\log[-\log(1-p)]\approx\log p$，而 $\log\{p/(1-p)\}\approx\log p$，两者几乎相同；当 $p$ 接近 0.5 时，cloglog 的系数会比 logit 的系数绝对值略小。本例 $p\approx0.25$，两种链接给出的 Treat 系数差别在 10% 以内。**但解释不同**：logit 给的是优势比，cloglog 给的是风险比。不能混用。

---

## 11.2 分层比例风险模型

### 11.2.1 模型与解释

有时**整体上**风险不成比例，但在**每个亚组内**成比例。Collett 的例子：两个中心比较新药与标准药，每个中心里新药都把死亡风险减半，但两个中心的标准药基线风险不同。此时"中心"这个变量与治疗之间没有交互（HR 都是 0.5），但把两个中心合并后，整体 HR 会被中心的构成比污染。

**分层比例风险模型**假定第 $j$ 层有自己的基线风险 $h_{0j}(t)$，但协变量的效应在各层内相同：

$$
h_{ij}(t)=\exp(\beta'x_{ij})\,h_{0j}(t),\qquad j=1,\dots,g. \tag{11.3 前}
$$

其中 $x_{ij}$ 是第 $j$ 层第 $i$ 个个体的协变量向量。

**三个要点**：

1. **基线风险完全不设约束**。每层一个任意的 $h_{0j}(t)$，层间可以任意不同——这正是它比"加一个中心哑变量"更灵活的地方；
2. **$\beta$ 在各层间相同**。这是模型的核心假定，也是它比"每层单独拟合"更有效率的地方；
3. **分层变量不能进入线性部分**。因为它的效应已经被 $h_{0j}(t)$ 完全吸收；再放进去会共线。

**与分层 log-rank 的关系**：当只有分组变量、没有其他协变量时，分层 PH 模型的得分检验**就是**分层 log-rank 检验。Collett 在 11.2 节明确说了这一点。这解释了为什么第 2 讲的分层 log-rank 可以看作本章模型的特例。

**拟合**：标准软件（`coxph(..., strata=...)`）直接支持；嵌套模型用 $-2\log\hat L$ 比较。

### 11.2.2 治疗之间的非比例风险：分段 Cox 模型

分层解决的是"层间不 PH"，但**治疗组之间的不 PH** 它管不了——因为治疗正是我们想估计的那个 $\beta$。

Collett 的处理办法是**分段**：把时间轴切成若干区间，假定**每个区间内** PH 成立，但 HR 可以逐段不同。这就是**分段 Cox 模型**（piecewise Cox model），它与第 6 章的分段指数模型是同一个思想，只是基线风险仍保持非参数。

设 $X$ 是治疗指示变量（标准 = 0，新 = 1），把时间轴切成 $(0,t_1]$、$(t_1,t_2]$、$(t_2,t_3]$。定义两个时变变量

$$
X_2(t)=\begin{cases}1 & t\in(t_1,t_2]\ \text{且}\ X=1,\\ 0 & \text{其他;}\end{cases}
\qquad
X_3(t)=\begin{cases}1 & t\in(t_2,t_3]\ \text{且}\ X=1,\\ 0 & \text{其他.}\end{cases}
$$

模型写成

$$
h_i(t)=\exp\{\beta_1x_i+\beta_2x_{2i}(t)+\beta_3x_{3i}(t)\}\,h_0(t). \tag{11.3}
$$

于是新治疗相对于标准治疗的 log-HR 是：

- $t\in(0,t_1]$：$\beta_1$；
- $t\in(t_1,t_2]$：$\beta_1+\beta_2$；
- $t\in(t_2,t_3]$：$\beta_1+\beta_3$。

**检验 PH**：把 $x_{2i}(t),x_{3i}(t)$ 加入只含 $x_i$ 的模型，若 $-2\log\hat L$ 显著下降，就说明 HR 不恒定。

**一个更实用的等价参数化**：不定义"增量"，而是定义三个**区间专属**的指示变量

$$
X_1(t)=\begin{cases}1 & t\in(0,t_1]\ \text{且}\ X=1,\\ 0 & \text{其他,}\end{cases}
$$

再配合 $X_2(t),X_3(t)$，拟合含三个变量的模型。这时三个系数**直接就是三个区间的 log-HR**，置信区间可以从软件输出直接读，不需要做线性组合。Collett 明确推荐这个版本用于报告。

> **教学补充（为什么必须用计数过程格式）**：$X_j(t)$ 随 $t$ 变，所以一个人在跨越切点时，他的协变量值会变。Cox 偏似然要求每个事件时刻的风险集里，每个人的协变量取**该时刻**的值。实现上就是把一个人拆成多行 $(Start,Stop]$，每行协变量固定。这正是第 8 讲的计数过程格式；`survival::survSplit()` 一行就能做完。第 8 讲讲过而没有亲手做过的读者，本章的 R 脚本给了完整例子。

### 11.2.3 例 11.2　胃癌的生存

**数据**：Gastrointestinal Tumor Study Group 的随机对照试验，90 例局部进展期胃癌，随机分到单纯化疗（5-FU + methyl CCNU）或化疗 + 5000 rad 放疗，每组 45 例。终点是随机化到死于胃癌的天数。数据见表 11.2，随访超过 8 年。

**先看描述**：图 11.5 的 KM 曲线显示，**前两年联合治疗组的生存率反而更低**；两年之后联合治疗组领先。图 11.6 的对数累积风险图（$\log H(t)$ vs $\log t$）两条线**不平行**，再次说明 HR 随时间变。

**若无视这一点，直接拟合 Cox**：

$$
\hat{\text{HR}}=1.11,\qquad P=0.64.
$$

结论会是"没有治疗效应"。**这个结论是错的**——不是计算错，而是模型假定错。

**分段 Cox**：把时间轴切成四段：1–360、361–720、721–1080、1081– 天。定义四个时变变量 $X_1(t),\dots,X_4(t)$，每个在对应区间内、对联合治疗组取 1。

拟合结果：

| 量 | 值 |
|---|---|
| 分段模型 $-2\log\hat L$ | 602.372 |
| 仅治疗效应（PH）$-2\log\hat L$ | 614.946 |
| 差值 | 12.57，3 df，$P\approx0.006$ |

差值高度显著，**正式确认了非比例性**。四个区间的 HR：

| 时间区间 | 风险比 | 95% 置信限 |
|---|---|---|
| 1–360 | 2.40 | (1.25, 4.64) |
| 361–720 | 0.78 | (0.34, 1.76) |
| 721–1080 | 0.33 | (0.07, 1.60) |
| 1081– | 0.31 | (0.08, 1.24) |

**怎么读**：

- 第一年，联合治疗的死亡风险是单纯化疗的 **2.4 倍**，且 CI 不包含 1——这是**确凿的早期危害**；
- 第二年起 HR 降到 1 以下，但三个区间的 CI 都包含 1——**后期获益存在，但样本量不足以确认**；
- 这正是 Collett 在例 11.2 结尾的总结：数据提示"挺过最初 18 个月后有长期获益"，但"五年随访期内平均而言没有生存获益"。

**复现说明**：本讲用 R 的 `survival` 包（Breslow 处理结）复现了全部数字：$-2\log\hat L$ = 614.946 / 602.372，差值 12.57，四个 HR 与 CI 与表 11.3 逐位一致。书中把 $P$ 记为 0.005，按 $\chi^2_3$ 精确计算是 0.0057，四舍五入应为 0.006——这是原书的舍入，不影响结论。

```html
<div class="viz" data-viz>
  <div class="viz-head">
    <p class="viz-title">教程图 11.1　同一份数据，两种问法：KM 曲线与分段风险比</p>
    <p class="viz-sub">切到"KM 曲线"看例 11.2 的 Kaplan–Meier 估计；切到"分段 HR"，时间轴按滑杆切成若干段，每段单独拟合一个 Cox 风险比。拖动滑杆改变切点个数，看"整段平均 HR = 1.11"是怎么把方向相反的效应抵消掉的。</p>
  </div>
  <div class="viz-body">
    <div class="viz-controls">
      <div class="ctl" style="min-width:300px">
        <label for="pw-ncut">切点个数</label>
        <input type="range" id="pw-ncut" min="0" max="3" step="1" value="3">
        <output id="pw-ncut-val">3（1–360 / 361–720 / 721–1080 / 1081–）</output>
      </div>
      <div class="ctl">
        <label for="pw-view">显示</label>
        <select id="pw-view">
          <option value="km" selected>KM 曲线</option>
          <option value="hr">分段 HR</option>
        </select>
      </div>
    </div>
    <div id="pw-chart"></div>
    <div class="viz-readout" id="pw-readout"></div>
  </div>
</div>
<script>
(function () {
  function init() {
    var host = document.getElementById("pw-chart");
    if (!host) return;
    var D = window.SurvData && window.SurvData.ch11;
    if (!D) return;

    var slider = document.getElementById("pw-ncut");
    var sliderOut = document.getElementById("pw-ncut-val");
    var sel = document.getElementById("pw-view");
    var readout = document.getElementById("pw-readout");

    // 预先用 R 算好的分段 Cox 结果（Breslow 处理结）
    var GRID = {
      0: { cuts: [], hr: [1.112], lo: [0.706], hi: [1.752], nll: 614.946,
           labels: ["全程"] },
      1: { cuts: [360], hr: [2.405, 0.536], lo: [1.247, 0.281], hi: [4.638, 1.023],
           nll: 604.170, labels: ["1–360", "361–"] },
      2: { cuts: [360, 720], hr: [2.405, 0.778, 0.318], lo: [1.247, 0.344, 0.112],
           hi: [4.638, 1.760, 0.904], nll: 602.377,
           labels: ["1–360", "361–720", "721–"] },
      3: { cuts: [360, 720, 1080], hr: [2.405, 0.778, 0.333, 0.307],
           lo: [1.247, 0.344, 0.069, 0.076], hi: [4.638, 1.760, 1.603, 1.236],
           nll: 602.372, labels: ["1–360", "361–720", "721–1080", "1081–"] }
    };

    function drawKM() {
      host.innerHTML = "";
      var c = new Surv.Chart(host, {
        height: 320, xLabel: "随机化后天数", yLabel: "生存率",
        yDomain: [0, 1.02], xDomain: [0, 2600], xTicks: 6
      });
      var A = D.kmA.map(function (r) { return [r.time, r.surv]; });
      var B = D.kmB.map(function (r) { return [r.time, r.surv]; });
      c.setScales([0, 2600], [0, 1]).axes();
      c.step(A, { color: "var(--series-1)", width: 2.2 });
      c.step(B, { color: "var(--series-2)", width: 2.2, dash: "6 4" });
      c.hline(0.5, { color: "var(--line-strong)", dash: "2 4" });
      // 图例：短线色块 + 文字
      c.line([[1520, 0.88], [1620, 0.88]], { color: "var(--series-1)", width: 2.6 });
      c.label(1640, 0.88, "单纯化疗", { color: "var(--ink-2)" });
      c.line([[1520, 0.81], [1620, 0.81]], { color: "var(--series-2)", width: 2.6, dash: "6 4" });
      c.label(1640, 0.81, "化疗 + 放疗", { color: "var(--ink-2)" });
      readout.innerHTML = '<div>整段 Cox 的 HR = 1.11（95% CI 0.71–1.75），P = 0.64。' +
        '两条曲线在 <b>前两年交叉</b>：联合治疗早期更差、后期更好。</div>';
    }

    function drawHR() {
      host.innerHTML = "";
      var k = +slider.value;
      var G = GRID[k];
      // 森林图：y 轴是区间（分类），x 轴是 HR（对数刻度）
      var lo = Math.log(0.06), hi = Math.log(7);
      var c = new Surv.Chart(host, {
        height: 320, xLabel: "风险比（对数刻度，横线为 95% CI）",
        yDomain: [0, G.hr.length + 1], xDomain: [lo, hi], xTicks: 6, yTicks: G.hr.length,
        xFormat: function (v) { var e = Math.exp(v); return e < 1 ? e.toFixed(2) : e.toFixed(1); },
        yFormat: function () { return ""; }
      });
      c.setScales([lo, hi], [0, G.hr.length + 1]);
      c.m.left = 76;      // 给分类标签留位置
      c.setScales([lo, hi], [0, G.hr.length + 1]);
      c.axes();
      // 分类 y 轴标签（第一段在最上面）
      for (var r = 0; r < G.hr.length; r++) {
        var t = document.createElementNS("http://www.w3.org/2000/svg", "text");
        t.setAttribute("x", 62);
        t.setAttribute("y", c.y(r + 1) + 4);
        t.setAttribute("text-anchor", "end");
        t.setAttribute("fill", "var(--ink-2)");
        t.setAttribute("font-size", "12");
        t.textContent = G.labels[G.hr.length - 1 - r];
        c.svg.appendChild(t);
      }
      // HR = 1 参考线
      c.vline(0, { color: "var(--line-strong)", dash: "4 4" });
      // 整段平均 HR 参考线
      c.vline(Math.log(1.112), { color: "var(--series-3)", dash: "2 3" });
      c.label(0, G.hr.length + 0.82, "HR = 1", { color: "var(--ink-3)", dx: -4, anchor: "end" });
      c.label(Math.log(1.112), G.hr.length + 0.42, "整段 1.11", { color: "var(--series-3)", dx: 5 });
      var order = G.hr.map(function (_, i) { return i; }).reverse();  // 第一段在最上面
      order.forEach(function (i, row) {
        var yy = row + 1;
        var col = i === 0 ? "var(--series-1)" : "var(--series-2)";
        // 误差线：横向
        c.line([[Math.log(G.lo[i]), yy], [Math.log(G.hi[i]), yy]], { color: col, width: 2 });
        c.line([[Math.log(G.lo[i]), yy - 0.13], [Math.log(G.lo[i]), yy + 0.13]], { color: col, width: 2 });
        c.line([[Math.log(G.hi[i]), yy - 0.13], [Math.log(G.hi[i]), yy + 0.13]], { color: col, width: 2 });
        c.dots([[Math.log(G.hr[i]), yy]], { color: col, r: 5 });
        c.label(Math.log(G.hi[i]), yy, G.hr[i].toFixed(2), { dx: 8, dy: 4, color: "var(--ink-2)" });
      });
      var drop = 614.946 - G.nll;
      var head = G.cuts.length === 0
        ? '<div>不分段（假定全程 PH）：−2logL = ' + G.nll.toFixed(3) + '，这就是"整段平均"的模型。</div>'
        : '<div>切 ' + G.cuts.length + ' 个点：−2logL = ' + G.nll.toFixed(3) +
          '，相对全程模型下降 <b>' + drop.toFixed(2) + '</b>（' + G.cuts.length + ' df）。' +
          (G.cuts.length === 3 ? ' 这就是书中表 11.3 的模型。' : '') + '</div>';
      readout.innerHTML = head;
    }

    function draw() {
      var k = +slider.value;
      var names = ["全程（PH）", "1 个切点（360）", "2 个切点（360, 720）", "3 个切点（360, 720, 1080）"];
      sliderOut.textContent = names[k];
      if (sel.value === "km") drawKM(); else drawHR();
    }

    slider.addEventListener("input", draw);
    sel.addEventListener("change", draw);
    draw();
  }
  if (document.readyState === "loading") document.addEventListener("DOMContentLoaded", init);
  else init();
})();
</script>
```

---

## 11.3 受限平均生存时间

### 11.3.1 定义与推导

当 HR 随时间变时，**HR 本身不再是效应的恰当概括**。Collett 提出的替代量是**受限平均生存时间**（restricted mean survival time, RMST）：

$$
\mu(t_0)=\mathrm{E}\big(\min\{T,t_0\}\big).
$$

它的意思是：在 $t_0$ 这段时间内，一个人**平均能活多久**。若时间单位是月、$t_0=24$，则 $\mu(24)$ 就是"两年内的平均生存月数"，也就是**两年期望寿命**。

**推导**（Collett 在 11.3 节给了完整过程，值得跟着走一遍）：

$$
\mathrm{E}(\min\{T,t_0\})=\mathrm{E}(T;T\le t_0)+t_0\,\mathrm{P}(T>t_0).
$$

第一项是

$$
\mathrm{E}(T;T\le t_0)=\int_0^{t_0}uf(u)\,\mathrm{d}u.
$$

分部积分：

$$
\int_0^{t_0}uf(u)\,\mathrm{d}u=t_0F(t_0)-\int_0^{t_0}F(u)\,\mathrm{d}u.
$$

用 $F=1-S$：

$$
=t_0\{1-S(t_0)\}-\int_0^{t_0}\{1-S(u)\}\,\mathrm{d}u
=\int_0^{t_0}S(u)\,\mathrm{d}u-t_0S(t_0).
$$

再加上 $t_0S(t_0)$，两项抵消，得到

$$
\boxed{\ \mu(t_0)=\int_0^{t_0}S(u)\,\mathrm{d}u\ } \tag{11.4 前}
$$

**这个结果的美妙之处**：RMST 就是**生存曲线在 $[0,t_0]$ 上的面积**。不需要任何分布假定，只要 $S$ 可积。

**KM 下的估计**：把面积按事件时间切成矩形条，

$$
\hat\mu(t_{(r)})=\sum_{j=1}^{r}\hat S(t_{(j-1)})\,(t_{(j)}-t_{(j-1)}),\qquad t_{(0)}=0. \tag{11.4 前}
$$

注意每条矩形的高是**区间左端点**的生存率 $\hat S(t_{(j-1)})$，宽是区间长度。这是阶梯函数积分的标准写法。

**标准误**：Collett 给出

$$
\mathrm{se}\{\hat\mu(t_{(r)})\}=\left(\sum_{j=1}^{r-1}A_j^2\,\frac{d_j}{n_j(n_j-d_j)}\right)^{1/2},
\qquad
A_j=\sum_{i=j}^{r-1}\hat S(t_{(i)})\,(t_{(i+1)}-t_{(i)}).
$$

$A_j$ 的几何意义是：**第 $j$ 个事件之后，曲线下还剩多少面积**。所以整个公式就是"每个事件时刻的不确定性 × 它影响到的剩余面积"的加权和——与 Greenwood 公式同源。

**当 $t_0$ 不是事件时间**时，需要做一处小修改：最后一段 $(t_{(r)},t_0]$ 也要计入 $A_j$。本讲的 R 脚本处理了这个细节，否则 SE 会偏小约 4%。

**两组比较**：分别算 $\hat\mu_1(t_0)$ 与 $\hat\mu_2(t_0)$，差值就是**未校正的总体治疗效应**，单位是时间。它不依赖 PH，也不依赖某个时点的选择（只依赖 $t_0$）。

**更灵活的建模**：若想要校正协变量，可以用参数模型（如两组不同形状参数的 Weibull），或 Royston–Parmar 模型（第 6 章 6.4 节）——对拟合的 $S(t)$ 积分即可。Collett 提到这两条路，但没有展开。

### 11.3.2 例 11.3　胃癌的 RMST

对例 11.2 的数据，取 $t_0=1826$ 天（5 年）：

| 组 | $\hat\mu(1826)$ | se | 95% CI |
|---|---|---|---|
| 单纯化疗 | 661.31 | 74.45 | (515.39, 807.23) |
| 联合治疗 | 571.89 | 94.04 | (387.57, 756.21) |

**解释**：五年内，单纯化疗患者平均存活 661 天（约 1.8 年），联合治疗患者平均存活 572 天（约 1.6 年）。差值 89.4 天，但两个 CI 大幅重叠，**没有证据表明两组 RMST 不同**。

这个结论与分段 Cox 的结论**并不矛盾**：分段 Cox 说"第一年联合治疗更危险、之后可能更好"，RMST 说"五年平均下来两者打平"——因为早期的危害抵消了后期的获益。**两个分析回答的是不同的问题**：

- 分段 Cox 回答"在每一段时间里，哪个治疗更危险"；
- RMST 回答"五年内平均能活多久"。

**复现说明**：$\hat\mu$ 的两个值与书中完全一致（661.31 / 571.89）。SE 我们用 Collett 给的 Greenwood 型公式算得 73.54 / 92.68，比书中略小；改用伪值的经验标准误得 74.41 / 93.87，与书中 74.45 / 94.04 的差距在 0.2% 以内。**书中很可能用的是伪值（或等价的 infinitesimal jackknife）方差**，而不是它印出的那个求和式。这一点讲义如实标出，不强行凑数。

```html
<div class="viz" data-viz>
  <div class="viz-head">
    <p class="viz-title">教程图 11.2　RMST 就是曲线下面积，伪值就是"每个人的贡献"</p>
    <p class="viz-sub">上图是例 11.3 两条 KM 曲线，阴影是 $[0,t_0]$ 的面积——也就是 RMST。拖动滑杆改变 $t_0$，看两组的 RMST 与差值怎么变。下图是 90 个伪值对治疗组的散点；在 $t_0$ 之前没有删失，所以对 $t_i &lt; t_0$ 的死者，伪值恰好等于其生存时间；右侧齐平的 10 个点是随访超过 5 年的人（2 人此后死亡、8 人删失），伪值都等于 $t_0$。</p>
  </div>
  <div class="viz-body">
    <div class="viz-controls">
      <div class="ctl" style="min-width:320px">
        <label for="rm-tau">截断时点 t₀（天）</label>
        <input type="range" id="rm-tau" min="180" max="2400" step="1" value="1826">
        <output id="rm-tau-val">1826（5 年）</output>
      </div>
      <div class="ctl">
        <label for="rm-view">下图显示</label>
        <select id="rm-view">
          <option value="pseudo" selected>伪值</option>
          <option value="diff">RMST 差随 t₀ 变化</option>
        </select>
      </div>
    </div>
    <div id="rm-chart"></div>
    <div id="rm-chart2"></div>
    <div class="viz-readout" id="rm-readout"></div>
  </div>
</div>
<script>
(function () {
  function init() {
    var host = document.getElementById("rm-chart");
    var host2 = document.getElementById("rm-chart2");
    if (!host) return;
    var D = window.SurvData && window.SurvData.ch11;
    if (!D) return;

    var slider = document.getElementById("rm-tau");
    var sliderOut = document.getElementById("rm-tau-val");
    var sel = document.getElementById("rm-view");
    var readout = document.getElementById("rm-readout");

    // 由 KM 阶梯点算 RMST：sum S(t_{j-1}) * (t_j - t_{j-1})
    function rmstAt(km, tau) {
      var mu = 0;
      for (var i = 0; i < km.length; i++) {
        var t0 = km[i].time, s0 = km[i].surv;
        var t1 = (i + 1 < km.length) ? km[i + 1].time : tau;
        if (t0 >= tau) break;
        if (t1 > tau) t1 = tau;
        mu += s0 * (t1 - t0);
      }
      return mu;
    }
    // 曲线下面积的阶梯路径（截到 tau）
    function areaPath(km, tau) {
      var pts = [];
      for (var i = 0; i < km.length; i++) {
        var t = km[i].time;
        if (t >= tau) break;
        pts.push([t, km[i].surv]);
      }
      pts.push([tau, pts.length ? pts[pts.length - 1][1] : 1]);
      return pts;
    }

    function drawTop(tau) {
      host.innerHTML = "";
      var c = new Surv.Chart(host, {
        height: 300, xLabel: "随机化后天数", yLabel: "生存率",
        yDomain: [0, 1.02], xDomain: [0, 2400], xTicks: 6
      });
      c.setScales([0, 2400], [0, 1]).axes();
      var pa = areaPath(D.kmA, tau), pb = areaPath(D.kmB, tau);
      c.area(pa, { color: "var(--series-1)", opacity: 0.13, baseline: 0 });
      c.area(pb, { color: "var(--series-2)", opacity: 0.13, baseline: 0 });
      c.step(D.kmA.map(function (r) { return [r.time, r.surv]; }), { color: "var(--series-1)", width: 2 });
      c.step(D.kmB.map(function (r) { return [r.time, r.surv]; }), { color: "var(--series-2)", width: 2, dash: "6 4" });
      c.vline(tau, { color: "var(--ink-3)", dash: "3 3" });
      c.label(tau, 0.06, "t₀", { dx: 4, color: "var(--ink-3)" });
      var mA = rmstAt(D.kmA, tau), mB = rmstAt(D.kmB, tau);
      c.label(1180, 0.92, "单纯化疗：面积 " + mA.toFixed(0) + " 天", { color: "var(--series-1)" });
      c.label(1180, 0.84, "联合治疗：面积 " + mB.toFixed(0) + " 天", { color: "var(--series-2)" });
      return { a: mA, b: mB };
    }

    function drawPseudo(tau) {
      host2.innerHTML = "";
      var c = new Surv.Chart(host2, {
        height: 280, xLabel: "患者（左：单纯化疗 45 人；右：联合治疗 45 人）",
        yLabel: "伪值 z_i（天）", yDomain: [0, 2600], xDomain: [0, 91], xTicks: 6
      });
      c.setScales([0, 91], [0, 2600]).axes();
      c.hline(tau, { color: "var(--series-3)", dash: "3 3", label: "t₀ = " + tau });
      var z = D.pseudo, tr = D.pseudoTreat;
      for (var i = 0; i < z.length; i++) {
        var x = tr[i] === 0 ? (i + 1) : (i + 46);
        var col = tr[i] === 0 ? "var(--series-1)" : "var(--series-2)";
        c.dots([[x, z[i]]], { color: col, r: 3.2 });
      }
      // 组均值与组内非删失者
      var s0 = 0, n0 = 0, s1 = 0, n1 = 0;
      for (var k = 0; k < z.length; k++) {
        if (tr[k] === 0) { s0 += z[k]; n0++; } else { s1 += z[k]; n1++; }
      }
      c.hline(s0 / n0, { color: "var(--series-1)", dash: "2 3" });
      c.hline(s1 / n1, { color: "var(--series-2)", dash: "2 3" });
      // 视觉上标出两组
      c.label(22, 2450, "单纯化疗", { color: "var(--series-1)", anchor: "middle" });
      c.label(68, 2450, "联合治疗", { color: "var(--series-2)", anchor: "middle" });
      return { m0: s0 / n0, m1: s1 / n1 };
    }

    function drawDiff() {
      host2.innerHTML = "";
      var c = new Surv.Chart(host2, {
        height: 280, xLabel: "截断时点 t₀（天）", yLabel: "RMST 差：单纯 − 联合（天）",
        yDomain: [-250, 350], xDomain: [0, 2500], xTicks: 6,
        yFormat: function (v) { return v.toFixed(0); }
      });
      c.setScales([0, 2500], [-250, 350]).axes();
      c.hline(0, { color: "var(--line-strong)", dash: "4 4" });
      var pts = [];
      for (var i = 0; i < D.taus.length; i++) {
        pts.push([D.taus[i], D.rmstA[i] - D.rmstB[i]]);
      }
      c.line(pts, { color: "var(--series-3)", width: 2.4 });
      var cur = rmstAt(D.kmA, +slider.value) - rmstAt(D.kmB, +slider.value);
      c.vline(+slider.value, { color: "var(--ink-3)", dash: "3 3" });
      c.dots([[+slider.value, cur]], { color: "var(--series-3)", r: 5 });
      c.label(+slider.value, cur, cur.toFixed(0) + " 天", { dx: 8, dy: -6, color: "var(--ink-2)" });
      readout.innerHTML = '<div>当前 t₀ = ' + slider.value + ' 天：差 = <b>' + cur.toFixed(1) +
        '</b> 天。差值在 t₀ ≈ 1000 天附近达到最大（约 135 天）；之后曲线仍在下降，因为联合治疗组的后期生存更好，继续累加会把这个早期优势逐步抵消。</div>';
    }

    function draw() {
      var tau = +slider.value;
      sliderOut.textContent = tau + " 天" + (tau === 1826 ? "（5 年）" : "");
      var m = drawTop(tau);
      if (sel.value === "pseudo") {
        var p = drawPseudo(tau);
        readout.innerHTML = '<div>t₀ = ' + tau + '：RMST 单纯 <b>' + m.a.toFixed(1) +
          '</b> 天，联合 <b>' + m.b.toFixed(1) + '</b> 天，差 <b>' + (m.a - m.b).toFixed(1) +
          '</b> 天。伪值均值：' + p.m0.toFixed(1) + ' / ' + p.m1.toFixed(1) +
          '（与 RMST 相等是伪值的恒等式）。</div>';
      } else {
        drawDiff();
      }
    }

    slider.addEventListener("input", draw);
    sel.addEventListener("change", draw);
    draw();
  }
  if (document.readyState === "loading") document.addEventListener("DOMContentLoaded", init);
  else init();
})();
</script>
```

### 11.3.3 伪值：把 RMST 变成"每个人一个观测"

RMST 是一个**总体**量，怎么把它放进回归模型？Collett 介绍 **伪值**（pseudo-value）方法。

**构造**：

1. 用全部 $n$ 个个体算 $\hat\mu(t_0)$；
2. 依次删掉第 $i$ 个个体，用剩下的 $n-1$ 个算 $\hat\mu_{(-i)}(t_0)$；
3. 第 $i$ 个伪值定义为

$$
z_i=n\,\hat\mu(t_0)-(n-1)\,\hat\mu_{(-i)}(t_0). \tag{11.4}
$$

**直觉**：如果第 $i$ 个人对总体 RMST 贡献大，删掉他之后 $\hat\mu_{(-i)}$ 会明显下降，于是 $z_i$ 会明显**大于** $\hat\mu$。所以 $z_i$ 度量的是"第 $i$ 个人对总体估计的贡献"。可以证明 $\sum_i z_i/n=\hat\mu(t_0)$（留一法的线性化恒等式）。

**关键性质**：**不论是否删失，每个个体都有伪值**。这正是它比"只对死亡者定义生存时间"优越的地方。

**回归**：把 $z_i$ 当作观测值，拟合

$$
\log\mathrm{E}(Z_i)=\beta_0+\beta'x_i,
$$

或直接用线性模型 $\mathrm{E}(Z_i)=\beta_0+\beta'x_i$。Collett 说两者通常给出相似结果。

**例 11.3 的伪值**：

- 90 个观测，全样本 $\hat\mu(1826)=616.60$；
- 在 1826 天前死亡的患者，**伪值恰好等于其观测生存时间**；
- 随访超过 1826 天的 10 位患者（其中 2 人此后死亡、8 人删失），**伪值全部等于 1826**。

**后一条性质值得推导**。设第 $i$ 个人的随访时间 $t_i\ge t_0$。删掉他后，$[0,t_0]$ 内的每一个事件时刻的风险集都少 1 人，但事件数不变。可以证明

$$
\hat\mu_{(-i)}(t_0)=\frac{n\hat\mu(t_0)-t_0}{n-1},
$$

代回 (11.4)：

$$
z_i=n\hat\mu(t_0)-(n-1)\cdot\frac{n\hat\mu(t_0)-t_0}{n-1}=t_0.
$$

**直觉**：$t_i\ge t_0$ 的人对 $[0,t_0]$ 这段曲线只贡献"人-时间"，不贡献事件。删掉他，曲线在每个事件时刻的下降幅度按比例变大，而这个变化恰好可以用"把他那 $t_0$ 天整段拿走"来补偿——所以他的边际贡献就是 $t_0$ 本身。

**这个性质的成立条件**：$t_i\ge t_0$，且**没有人在 $t_0$ 之前删失**。本讲用 200 组随机数据验证过：只要 $t_0$ 前无删失，所有 $t_i>t_0$ 的观测伪值都精确等于 $t_0$。若有人在 $t_0$ 前删失，伪值会落在观测时间与 $t_0$ 之间（见练习 11.5 的数值例子）。

**检验治疗效应**：

| 模型 | 偏差 | df |
|---|---|---|
| 常数项 | 28 591 297 | 89 |
| + Treat | 28 411 380 | 88 |

$$
F=\frac{(28591297-28411380)/1}{28411380/88}=0.56,\qquad P=0.46.
$$

结论：**五年 RMST 不受治疗影响**。用线性模型（等价于两样本 $t$ 检验）得到几乎相同的结果（$P=0.457$）。

**复现说明**：我们的偏差是 28 591 298 与 28 411 380，F = 0.557，P = 0.457；与书中差 1 个单位是舍入。伪值的前 6 个为 1, 63, 105, 129, 182, 216，与对应的死亡时间完全一致。

> **教学补充（伪值为什么有效）**：伪值本质上是**影响函数**（influence function）的样本版本。对任何"可以写成 $U$ 统计量或经验过程泛函"的统计量，留一法构造的伪值满足 $\frac1n\sum z_i=\hat\mu$，且 $z_i$ 的样本方差给出 $\hat\mu$ 的稳健方差。这套思路（Andersen–Perme）可以推广到 CIF、中位生存时间、受限分位数等几乎任何概括量——**凡是"不好直接回归"的生存指标，都可以用伪值变成普通回归问题**。

---

## 11.4 机构间的比较

### 11.4.1 为什么需要风险校正

卫生服务问责要求比较不同医院的治疗质量。但**直接比较死亡率是不公平的**：收治重症多的医院死亡率自然高。所以需要**风险校正**（risk adjustment）：先按患者的特征算出"这家医院**应该**死多少人"，再与实际死亡数比较。

**风险校正失败率**（risk-adjusted failure rate, RAFR）定义为

$$
\text{RAFR}=\frac{\text{观察失败率}}{\text{期望失败率}}\times\text{总体失败率}. \tag{11.5}
$$

三个量的来源：

- **观察失败率**：该机构自己的 KM 估计在 $t$ 处的 $1-\hat S_j(t)$；
- **期望失败率**：该机构患者的**风险校正生存函数**在 $t$ 处的 $1-\hat S_j^{\text{adj}}(t)$；
- **总体失败率**：全部机构合并的 KM 在 $t$ 处的 $1-\hat S(t)$。

**风险校正生存函数**（第 3 章 3.11.1 节）：对第 $j$ 个机构的第 $i$ 个患者，

$$
\hat S_{ij}(t)=\{\hat S_0(t)\}^{\exp(\hat\eta_{ij})}, \tag{11.6}
$$

其中 $\hat\eta_{ij}$ 由 Cox 模型给出。机构的平均生存函数是

$$
\hat S_j(t)=\frac{1}{n_j}\sum_{i=1}^{n_j}\hat S_{ij}(t).
$$

**RAFR 的读法**：

- RAFR = 1：该机构的失败率与"按病例组合应该有的"完全一致；
- RAFR > 1：失败**多于**预期，质量可能有问题；
- RAFR < 1：失败**少于**预期。

**风险校正生存率**：$\text{RASR}=1-\text{RAFR}$。

### 11.4.2 例 11.4　八个肾移植中心

**数据**：英国 8 个肾移植中心，2009–2011 年间的 1439 例成人首次择期尸体肾移植，随访到 2012 年底。变量：

| 变量 | 含义 |
|---|---|
| Tsurv | 移植生存时间（天） |
| Tcens | 事件指示（0 = 删失，1 = 移植失败） |
| Dage | 供者年龄 |
| Dtype | 供者类型（0 = DBD，1 = DCD） |
| Rage | 受者年龄 |
| Diab | 受者糖尿病（0 = 无，1 = 有） |
| CIT | 冷缺血时间（小时） |

**注意**：移植生存时间定义为"移植物失败与患者死亡两者中较早者"。有 261 例（15%）移植失败，另有 211 例在移植物功能正常时死亡——后者的时间按**删失**处理。

**Cox 模型**：

$$
\hat\eta_{ij}=0.023\,\text{Dage}+0.191\,\text{Dtype}+0.002\,\text{Rage}-0.133\,\text{Diab}+0.016\,\text{CIT}.
$$

**读系数**：

- 供者年龄每增 1 岁，风险增 2.3%；
- DCD 供者（相比 DBD）风险增 21%；
- 受者年龄每增 1 岁，风险增 0.2%（几乎可忽略）；
- 糖尿病受者风险**低** 12.5%（这个方向有点意外，可能是病例选择或混杂）；
- 冷缺血时间每增 1 小时，风险增 1.6%。

**表 11.5**（一年失败率）：

| 中心 | 患者数 | 未调整一年生存率 | 校正后一年生存率 | RAFR |
|---|---|---|---|---|
| 1 | 267 | 0.9138 | 0.8920 | 0.0768 |
| 2 | 166 | 0.8887 | 0.9084 | 0.1170 |
| 3 | 148 | 0.8986 | 0.9150 | 0.1148 |
| 4 | 255 | 0.9254 | 0.9061 | 0.0764 |
| 5 | 164 | 0.9024 | 0.9002 | 0.0941 |
| 6 | 160 | 0.9438 | 0.9068 | 0.0581 |
| 7 | 102 | 0.8922 | 0.8947 | 0.0985 |
| 8 | 177 | 0.8475 | 0.9128 | 0.1682 |

**中心 1 的算法**：

$$
\frac{1-0.9138}{1-0.8920}\times0.096=\frac{0.0862}{0.1080}\times0.096=0.0766\approx0.077.
$$

**看表的方式**：

- 中心 8 的**未调整**生存率最低（0.8475），但**校正后**升到 0.9128——说明它的病例更重，低生存率有一部分是病例组合造成的；
- 即便如此，中心 8 的 RAFR 仍是 0.168，最高；中心 6 最低（0.058）；
- 八个中心的校正失败率在 6%–17% 之间。

**复现说明**：完整 1439 例个体数据未公开（书中只印了前 30 例，表 11.4）。本讲的 R 脚本用表 11.5/11.6 的**汇总计数**复算 RAFR、区间与随机效应；**风险校正 Cox 模型本身无法重拟合**，$\hat\eta$ 的系数是书中报告的。这一点在讲义与脚本里都明确标注。

### 11.4.3 换一个算法：用观察数与期望数

(11.5) 需要估计生存率；(11.7) 改用**计数**：

$$
\text{RAFR}=\frac{\text{观察失败数}}{\text{期望失败数}}\times\text{总体失败率}. \tag{11.7}
$$

**期望失败数怎么算**：由第 1 章 1.4 节，累积风险 $H(t)$ 是"到 $t$ 为止的期望失败数（给定此前未失败）"。所以第 $j$ 个机构第 $i$ 个患者的期望失败数是 $\hat H_{ij}(t_{ij})$，机构层面求和：

$$
\hat e_j=\sum_{i=1}^{n_j}\hat H_{ij}(t_{ij})=-\sum_{i=1}^{n_j}\log\hat S_{ij}(t_{ij}), \tag{11.8}
$$

其中 $t_{ij}$ 取 $\min(\text{Tsurv}_{ij},365)$——随访超过一年的，只算到 365 天。

**例 11.5 的结果**（表 11.6）：

| 中心 | 患者数 | 观察失败数 | 期望失败数 | RAFR |
|---|---|---|---|---|
| 1 | 267 | 23 | 28.96 | 0.0764 |
| 2 | 166 | 18 | 14.93 | 0.1160 |
| 3 | 148 | 15 | 12.48 | 0.1157 |
| 4 | 255 | 19 | 24.23 | 0.0755 |
| 5 | 164 | 16 | 16.68 | 0.0923 |
| 6 | 160 | 9 | 15.38 | 0.0563 |
| 7 | 102 | 11 | 10.67 | 0.0992 |
| 8 | 177 | 27 | 14.66 | 0.1772 |

中心 1：$23/28.96\times0.096=0.0762$。与表 11.5 的 0.0768 只差 0.0006——两种算法高度一致，这是 Collett 想说明的：**RAFR 对"用率还是用计数"不敏感**。

**为什么这个版本更方便**：它只需要每个机构的**观察数与期望数**，不需要每个机构的完整 KM 曲线。而且期望数可以通过 Cox 模型的线性预测子逐人累加，软件实现简单。

### 11.4.4 区间估计

**近似法**：把观察失败数 $Y_j$ 看作 Poisson 随机变量，均值 $\mu_j$。由第 2 章式 (2.8) 的 delta 方法，

$$
\operatorname{var}(\log Y_j)\approx\frac{1}{\mu_j^2}\operatorname{var}(Y_j)=\frac{1}{\mu_j},
$$

用 $y_j$ 估计 $\mu_j$，得 $\operatorname{se}(\log Y_j)\approx1/\sqrt{y_j}$。于是 95% 区间

$$
\exp\{\log y_j\pm1.96/\sqrt{y_j}\}.
$$

**精确法**：利用 Poisson 与 gamma 的关系。若 $Y\sim P(\mu)$、$X\sim\Gamma(y+1,1)$，则

$$
\mathrm{P}(Y\le y)=1-\mathrm{P}(X\le\mu), \tag{11.9}
$$

即

$$
\sum_{k=0}^{y}\frac{e^{-\mu}\mu^k}{k!}=1-\int_0^\mu\frac{e^{-x}x^y}{\Gamma(y+1)}\,\mathrm{d}x.
$$

由此：

- **下限** $y_L$ 是 $\Gamma(y,1)$ 的下 2.5% 分位点；
- **上限** $y_U$ 是 $\Gamma(y+1,1)$ 的上 2.5% 分位点。

**例 11.6**：中心 6 观察 9 例失败。

- 下限：$\Gamma(9,1)$ 的 2.5% 分位点 = 4.12；
- 上限：$\Gamma(10,1)$ 的 97.5% 分位点 = 17.08。

即失败数的 95% 区间是 $(4.12,17.08)$。这两个 gamma 分布画在图 11.7 里：均值 4.12 的 Poisson 在 $y=9$ 右侧的尾部面积是 0.025，均值 17.08 的 Poisson 在 $y=9$ 左侧的尾部面积也是 0.025。

**RAFR 的区间**：把失败数的区间端点代入 (11.7)：

$$
\left(\frac{y_L}{e_j}\times\text{总体失败率},\ \frac{y_U}{e_j}\times\text{总体失败率}\right).
$$

**表 11.7**：

| 中心 | RAFR | 近似下限 | 近似上限 | 精确下限 | 精确上限 |
|---|---|---|---|---|---|
| 1 | 0.0764 | 0.051 | 0.115 | 0.048 | 0.115 |
| 2 | 0.1160 | 0.073 | 0.184 | 0.069 | 0.183 |
| 3 | 0.1157 | 0.070 | 0.192 | 0.065 | 0.191 |
| 4 | 0.0755 | 0.048 | 0.118 | 0.045 | 0.118 |
| 5 | 0.0923 | 0.057 | 0.151 | 0.053 | 0.150 |
| 6 | 0.0563 | 0.029 | 0.108 | 0.026 | 0.107 |
| 7 | 0.0992 | 0.055 | 0.179 | 0.050 | 0.178 |
| 8 | 0.1772 | 0.122 | 0.258 | 0.117 | 0.258 |

**观察**：观察数 $\ge9$ 时，近似与精确几乎一致（差 ≤0.006）。观察数越小，近似越不可靠——中心 6 只有 9 例，两种方法的下限差 0.003；若只有 3–4 例，差别会明显。

**中心 1 的手算**：

- $y_1=23$，$e_1=28.96$；
- $\operatorname{se}(\log y_1)=1/\sqrt{23}=0.209$；
- $y_1$ 的 95% CI：$\exp(\log23\pm1.96\times0.209)=(15.28,34.61)$；
- RAFR 的 CI：$(15.28/28.96\times0.096,\ 34.61/28.96\times0.096)=(0.051,0.115)$；
- 精确限：$\Gamma(23,1)$ 的 2.5% 分位点 = 14.58，$\Gamma(24,1)$ 的 97.5% 分位点 = 34.51，得 $(0.048,0.115)$。

### 11.4.5 Poisson 回归：把区间估计变成模型输出

(11.7) 可以写成对数线性模型。令 $F_j$ 为风险校正失败率，$e_j$ 为期望失败数，则

$$
\mathrm{E}(F_j)=\frac{\mu_j}{e_j}\times\text{总体失败率}. \tag{11.10}
$$

取 $\log\mathrm{E}(F_j)=c_j$（$c_j$ 是机构效应），整理得

$$
\log\mu_j=c_j+\log\left\{\frac{e_j}{\text{总体失败率}}\right\}. \tag{11.11}
$$

**关键**：$\log\{e_j/(\text{总体失败率})\}$ 的系数**已知为 1**——这叫**偏移项**（offset）。在 R 里写 `offset(log(e/overall))`。

**为什么这个模型是"完全拟合"**：8 个机构，8 个参数 $c_j$，8 个观测 $y_j$。模型饱和，$\hat\mu_j=y_j$ 恒成立，$\hat c_j=\log\text{RAFR}_j$。所以它不提供"模型检验"，只提供**标准误**。

**例 11.7**（表 11.8）：

| 中心 | $\hat c_j$ | se | RAFR | 95% 下限 | 95% 上限 |
|---|---|---|---|---|---|
| 1 | −2.571 | 0.209 | 0.0764 | 0.051 | 0.115 |
| 2 | −2.154 | 0.236 | 0.1160 | 0.073 | 0.184 |
| 3 | −2.157 | 0.258 | 0.1157 | 0.070 | 0.192 |
| 4 | −2.584 | 0.229 | 0.0755 | 0.048 | 0.118 |
| 5 | −2.382 | 0.250 | 0.0923 | 0.057 | 0.151 |
| 6 | −2.877 | 0.333 | 0.0563 | 0.029 | 0.108 |
| 7 | −2.310 | 0.302 | 0.0992 | 0.055 | 0.179 |
| 8 | −1.730 | 0.192 | 0.1772 | 0.122 | 0.258 |

**与表 11.7 完全一致**——这不是巧合：Poisson 模型中 $\hat c_j$ 的方差就是 $1/y_j$，Wald 区间 $\exp(\hat c_j\pm1.96\operatorname{se})$ 正是近似法的公式。Collett 在例 11.7 明确说"这也正是应有的结果"。

**复现说明**：本讲用 `glm(y ~ factor(centre) - 1 + offset(log(e/overall)), family=poisson)` 复现，$\hat c_j$ 与 SE 与表 11.8 逐位一致（差 ≤0.001）。

### 11.4.6 随机机构效应

8 个机构时，把机构效应当**固定效应**完全合适。但如果是 200 家医院，就会有 200 个参数，且"排名"会过度拟合噪声。

**随机效应模型**：设

$$
c_j\sim N(\alpha,\sigma_c^2),
$$

模型写成

$$
\log\mu_j=\alpha+c_j+\log\left\{\frac{e_j}{\text{总体失败率}}\right\}. \tag{11.11 后}
$$

**两个后果**（Collett 明确列出）：

1. **收缩**（shrinkage）：$\tilde c_j$ 被拉向总体均值 $\tilde\alpha$，**越极端拉得越狠**；
2. **区间更短**：随机效应模型的区间比固定效应窄，因为"借用"了其他机构的信息。

**例 11.8**（表 11.9）：

| 中心 | $\tilde c_j$ | se | RAFR | 95% 下限 | 95% 上限 |
|---|---|---|---|---|---|
| 1 | −2.471 | 0.170 | 0.084 | 0.061 | 0.118 |
| 2 | −2.252 | 0.186 | 0.105 | 0.073 | 0.151 |
| 3 | −2.261 | 0.194 | 0.104 | 0.071 | 0.152 |
| 4 | −2.468 | 0.179 | 0.085 | 0.060 | 0.120 |
| 5 | −2.360 | 0.181 | 0.094 | 0.066 | 0.135 |
| 6 | −2.537 | 0.228 | 0.079 | 0.051 | 0.124 |
| 7 | −2.330 | 0.199 | 0.097 | 0.066 | 0.144 |
| 8 | −2.000 | 0.232 | 0.135 | 0.086 | 0.214 |

**总体参数**：$\tilde\alpha=-2.341$，$\exp(\tilde\alpha)=0.096$（与 KM 的总体失败率一致）；$\tilde\sigma_c^2=0.054$，se = 0.054——**没有显著的中心间变异**。

**收缩有多明显**：

- 中心 8：0.1772 → 0.135（向 0.096 靠拢了 0.042）；
- 中心 6：0.0563 → 0.079（向上靠拢了 0.023）。

极端值收缩更多，这正是经验贝叶斯估计的典型行为。


**一张图看清收缩**。把表 11.8 与表 11.9 画在一起，横轴是 RAFR，每行一个机构，灰线连接同一个机构的固定效应估计与随机效应估计——线的长度就是收缩量。

```html
<div class="viz" data-viz>
  <div class="viz-head">
    <p class="viz-title">教程图 11.3　固定效应 vs 随机效应：收缩把极端机构拉回中间</p>
    <p class="viz-sub">每行一个机构。蓝色是固定效应 RAFR、橙色是随机效应 RAFR，灰色连线是同一个机构的两个估计——线越长，收缩越狠。竖虚线是总体失败率 0.096。切到"只看收缩"，把置信区间藏起来，单看点怎么移动。</p>
  </div>
  <div class="viz-body">
    <div class="viz-controls">
      <div class="ctl">
        <label for="rafr-view">显示</label>
        <select id="rafr-view">
          <option value="both" selected>两者 + 区间</option>
          <option value="shrink">只看收缩</option>
          <option value="fix">只看固定效应</option>
          <option value="rand">只看随机效应</option>
        </select>
      </div>
      <div class="ctl">
        <label for="rafr-sort">排序</label>
        <select id="rafr-sort">
          <option value="num" selected>按机构编号</option>
          <option value="rafr">按固定效应 RAFR</option>
        </select>
      </div>
    </div>
    <div id="rafr-chart"></div>
    <div class="viz-legend" style="margin-top:2px">
      <span class="item"><span class="swatch" style="background:var(--series-1)"></span>固定效应（表 11.8）</span>
      <span class="item"><span class="swatch" style="background:var(--series-2)"></span>随机效应（表 11.9）</span>
      <span class="item"><span class="swatch dash" style="color:var(--ink-3)"></span>总体失败率 0.096</span>
    </div>
    <div class="viz-readout" id="rafr-readout"></div>
  </div>
</div>
<script>
(function () {
  function init() {
    var host = document.getElementById("rafr-chart");
    if (!host) return;
    var D = window.SurvData && window.SurvData.ch11;
    if (!D || !D.centreFix) return;
    var selView = document.getElementById("rafr-view");
    var selSort = document.getElementById("rafr-sort");
    var readout = document.getElementById("rafr-readout");
    var F = D.centreFix, R = D.centreRand;
    var OVERALL = 0.096;

    function mean(a) { var s = 0; for (var i = 0; i < a.length; i++) s += a[i]; return s / a.length; }
    function sd(a) {
      var m = mean(a), s = 0;
      for (var i = 0; i < a.length; i++) s += (a[i] - m) * (a[i] - m);
      return Math.sqrt(s / (a.length - 1));
    }
    function widths(X) {
      return X.hi.map(function (h, i) { return h - X.lo[i]; });
    }

    function draw() {
      host.innerHTML = "";
      var view = selView.value;
      var order = [0, 1, 2, 3, 4, 5, 6, 7];
      if (selSort.value === "rafr") {
        order = order.slice().sort(function (a, b) { return F.rafr[a] - F.rafr[b]; });
      }
      var n = order.length;
      var xLo = 0.02, xHi = 0.30;

      var c = new Surv.Chart(host, {
        height: 100 + n * 44,
        xLabel: "风险校正失败率（RAFR）",
        yDomain: [0, n + 0.9], xDomain: [xLo, xHi], xTicks: 6,
        xFormat: function (v) { return v.toFixed(2); },
        yFormat: function () { return ""; }
      });
      c.m.left = 104;
      c.setScales([xLo, xHi], [0, n + 0.9]);
      c.axes();
      c.vline(OVERALL, { color: "var(--ink-3)", dash: "4 4" });
      c.label(OVERALL + 0.006, n + 0.62, "总体 0.096", { color: "var(--ink-3)" });

      order.forEach(function (ci, r) {
        var y = n - r;
        var fx = F.rafr[ci], rx = R.rafr[ci];

        var tx = document.createElementNS("http://www.w3.org/2000/svg", "text");
        tx.setAttribute("x", 96);
        tx.setAttribute("y", c.y(y) + 4);
        tx.setAttribute("text-anchor", "end");
        tx.setAttribute("fill", "var(--ink-2)");
        tx.setAttribute("font-size", "11.5");
        tx.textContent = "中心 " + (ci + 1);
        c.svg.appendChild(tx);

        if (view === "both" || view === "shrink") {
          c.line([[fx, y], [rx, y]], { color: "var(--line-strong)", width: 1.6 });
        }
        if (view === "both" || view === "fix") {
          c.errorBar(fx, F.lo[ci], F.hi[ci], y, { color: "var(--series-1)", width: 1.8, cap: 4, size: 3.4 });
        }
        if (view === "both" || view === "rand") {
          c.errorBar(rx, R.lo[ci], R.hi[ci], y, { color: "var(--series-2)", width: 1.8, cap: 4, size: 3.4 });
        }
        if (view === "shrink") {
          c.dots([[fx, y]], { color: "var(--series-1)", r: 4 });
          c.dots([[rx, y]], { color: "var(--series-2)", r: 4 });
          var d = rx - fx;
          c.label(Math.max(fx, rx) + 0.006, y, (d >= 0 ? "+" : "−") + Math.abs(d).toFixed(3),
            { color: "var(--ink-3)", dy: -6 });
        }
      });

      /* 读数 */
      var fSd = sd(F.rafr), rSd = sd(R.rafr);
      var fW = mean(widths(F)), rW = mean(widths(R));
      var biggest = 0, up = 0;
      for (var i = 1; i < 8; i++) {
        if (Math.abs(R.rafr[i] - F.rafr[i]) > Math.abs(R.rafr[biggest] - F.rafr[biggest])) biggest = i;
        if (R.rafr[i] - F.rafr[i] > R.rafr[up] - F.rafr[up]) up = i;
      }
      function pull(i) {
        var den = F.rafr[i] - OVERALL;
        if (Math.abs(den) < 1e-9) return "—";
        return (100 * (F.rafr[i] - R.rafr[i]) / den).toFixed(0) + "%";
      }
      var lines = [];
      lines.push('<div>跨机构 SD：固定效应 <b>' + fSd.toFixed(3) + '</b> → 随机效应 <b>' +
        rSd.toFixed(3) + '</b>（方差压掉约 ' + (100 * (1 - (rSd * rSd) / (fSd * fSd))).toFixed(0) +
        '%）。平均区间宽：<b>' + fW.toFixed(3) + '</b> → <b>' + rW.toFixed(3) + '</b>（窄 ' +
        (100 * (1 - rW / fW)).toFixed(0) + '%）。</div>');
      var pulls = [];
      for (var k = 0; k < 8; k++) pulls.push(100 * (F.rafr[k] - R.rafr[k]) / (F.rafr[k] - OVERALL));
      var pLo = Math.min.apply(null, pulls), pHi = Math.max.apply(null, pulls);
      lines.push('<div>移动最多：中心 <b>' + (biggest + 1) + '</b>，' + F.rafr[biggest].toFixed(3) +
        ' → ' + R.rafr[biggest].toFixed(3) + '（' + pull(biggest) + '）；' +
        '被抬高最多：中心 <b>' + (up + 1) + '</b>，' + F.rafr[up].toFixed(3) + ' → ' +
        R.rafr[up].toFixed(3) + '（' + pull(up) + '）。</div>');
      lines.push('<div>八个机构被拉回总体的比例在 <b>' + pLo.toFixed(0) + '%–' + pHi.toFixed(0) +
        '%</b> 之间，并不是同一个数：收缩权重是 ' +
        '<i>σ</i><sub>c</sub><sup>2</sup> / (<i>σ</i><sub>c</sub><sup>2</sup> + ' +
        '<i>s</i><sub>j</sub><sup>2</sup>)，自身标准误越大的机构（如中心 6，se = 0.333）被拉得越狠。</div>');
      readout.innerHTML = lines.join("");
    }

    selView.addEventListener("change", draw);
    selSort.addEventListener("change", draw);
    draw();
    host.closest("[data-viz]").__redraw = draw;
  }
  if (document.readyState === "loading") document.addEventListener("DOMContentLoaded", init);
  else init();
})();
</script>
```


**什么时候用哪个**：

- 机构数少、且你关心的是**这 8 家**的具体表现 → 固定效应；
- 机构数多、且你关心的是**整体的变异**、或要预测**新机构** → 随机效应；
- 要做"异常机构筛查" → 随机效应 + 漏斗图（Spiegelhalter 2005，见 11.5 节）。

**复现说明**：本讲用 `lme4::glmer(y ~ 1 + offset(...) + (1|centre), family=poisson)` 复现：$\tilde\alpha=-2.342$，$\tilde\sigma_c^2=0.0538$，八个收缩后的 RAFR 为 0.084 / 0.105 / 0.104 / 0.085 / 0.094 / 0.079 / 0.097 / 0.135，与表 11.9 完全一致。

---

## 11.5 延伸阅读（原书 11.5 节）

Collett 列的文献可以分成四组：

**非比例风险的早期例子与综述**

- Stablein, Carter & Novak (1981)、Gore, Pocock & Kerr (1984)：PH 不适用的实例；
- Kalbfleisch & Prentice (2002)、Lawless (2002)：分层 PH 模型的细节；
- Schemper (1992)：Cox 模型中处理非比例风险的综述；
- Therneau & Grambsch (2000) 第 6 章：实用策略。

**RMST 与伪值**

- Royston & Parmar (2011)：用 RMST 概括非 PH 下的治疗差异；
- Schemper, Wakounig & Heinze (2009)：平均 HR；
- Andersen, Hansen & Klein (2004)：伪值用于 RMST 建模；
- Andersen & Perme (2010)：伪值在生存分析中的综述；
- Klein et al. (2008)：SAS 宏与 R 包。

**机构比较**

- Thomas, Longford & Rolph (1994)、Goldstein & Spiegelhalter (1996)：方法综述；
- Spiegelhalter et al. (2002)：小儿心脏手术的医院比较；
- Sun, Ono & Takeuchi (1996)：用 Poisson–gamma 关系求精确限；
- Spiegelhalter (2005)：**漏斗图**（funnel plot）；
- Ohlssen, Sharples & Spiegelhalter (2007)：识别异常机构；
- Spiegelhalter et al. (2012)：医疗监管中的统计方法综述。

**给统计师的阅读建议**：

1. 先读 Royston & Parmar (2011)，把"什么时候该用 RMST 而不是 HR"的判断建立起来；
2. 再读 Andersen & Perme (2010)，理解伪值的通用性；
3. 机构比较部分，Spiegelhalter (2005) 的漏斗图最实用——它把"排名"变成"是否超出共同均值的控制限"；
4. 精确 Poisson 限的推导（Sun et al. 1996）值得一看，它是 gamma–Poisson 对偶的经典应用。

---

## 练习

> 标注"书中"的题目答案可在原书对应例题中找到；标注"补充"的是教学扩展，答案需要自己推导或计算。

<div class="exercise">
<div class="ex-num">练习 11.1　书中，11.1 节</div>
<div>
说明为什么在"手术 vs 化疗"（图 11.1）和"手术+化疗 vs 手术"（图 11.2）两种情形下，两年生存率作为终点分别会得到什么后果。
</div>
<details><summary>展开答案</summary>
<div>
**图 11.1（手术早期风险高、长期更好）**：两条曲线大约两年后交叉并保持恒定差距。两年生存率大致能反映"是否挺过围手术期"，是一个合理的概括——但前提是两年这个时点事先指定，且所有患者随访满两年。

**图 11.2（化疗早期风险高、获益持续）**：两条曲线在早期分开，之后逐渐拉开，但两年时可能几乎重合。此时两年生存率会**掩盖**治疗差异，得出"无效应"的错误结论。

共同点：两者都违反 PH；不同点：前者"某时点"够用，后者不够用。所以 Collett 说"先看图再决定问什么问题"。
</div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 11.2　书中，例 11.1</div>
<div>
用 (11.2) 的拟合结果 $\hat\beta_0=-1.246$、$\hat\beta_{\text{Treat}}=0.181$，计算治疗 A 与 B 在 12 个月内复发的概率，并解释为什么不能把 $0.75$ 解释为"最终不复发概率"。
</div>
<details><summary>展开答案</summary>
<div>
由 $\beta_0=\log\{-\log S_0(12)\}$ 得

$$S_0(12)=\exp(-e^{-1.246})=\exp(-0.2878)=0.750.$$

治疗 A：$p_A=1-0.750=0.250$。

治疗 B：$S_B(12)=S_0(12)^{\exp(0.181)}=0.750^{1.198}=0.708$，$p_B=1-0.708=0.292\approx0.29$。

**为什么 0.75 不能当"最终不复发"**：$S_0(12)$ 只是 12 个月这个时点的生存率。把它外推到 $\infty$ 需要额外假定"此后不再复发"，而数据没有提供这个信息。cloglog 模型 (11.2) 只对指定的 $\tau$ 负责，$\beta_0$ 随 $\tau$ 变。Collett 说"这些估计假定所有患者最终都会复发，因而并无意义"，指的就是这种越界外推。
</div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 11.3　书中，例 11.2</div>
<div>
普通 Cox 得 HR = 1.11、P = 0.64；分段 Cox 得四个 HR 为 2.40 / 0.78 / 0.33 / 0.31，$-2\log\hat L$ 差 12.57（3 df）。为什么这两个分析不矛盾？分段模型告诉我们什么普通 Cox 没告诉我们的东西？
</div>
<details><summary>展开答案</summary>
<div>
不矛盾，因为两者回答的问题不同。

普通 Cox 假定 HR 恒定，估计的是**整个随访期的某种加权平均 HR**。当真实 HR 从 2.4 降到 0.3 时，加权平均可能落在 1.1 附近——**平均值掩盖了方向的反转**。P = 0.64 只说明"平均 HR 与 1 无显著差异"，不说明"HR 恒等于 1"。

分段 Cox 允许每段有自己的 HR，于是揭示出：第一年联合治疗**显著更危险**（2.40，CI 1.25–4.64），之后转为**可能更安全**（0.78 / 0.33 / 0.31，但 CI 都含 1）。$-2\log\hat L$ 差 12.57 是对"HR 恒定"这一假定的正式检验，P ≈ 0.006，拒绝恒定。

**临床含义**：联合治疗有一个**早期危害窗口**；若患者能挺过约 18 个月，长期可能获益。这个信息在普通 Cox 里完全看不到。
</div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 11.4　书中，例 11.3</div>
<div>
证明 $\mu(t_0)=\int_0^{t_0}S(u)\,\mathrm{d}u$，并说明为什么这个量不依赖比例风险假定。
</div>
<details><summary>展开答案</summary>
<div>
从 $\mathrm{E}(\min\{T,t_0\})=\mathrm{E}(T;T\le t_0)+t_0P(T>t_0)$ 出发。

第一项用分部积分：

$$\int_0^{t_0}uf(u)\,\mathrm{d}u=t_0F(t_0)-\int_0^{t_0}F(u)\,\mathrm{d}u.$$

代入 $F=1-S$：

$$=t_0\{1-S(t_0)\}-\int_0^{t_0}\{1-S(u)\}\,\mathrm{d}u=\int_0^{t_0}S(u)\,\mathrm{d}u-t_0S(t_0).$$

加上 $t_0P(T>t_0)=t_0S(t_0)$，两项抵消，得 $\mu(t_0)=\int_0^{t_0}S(u)\,\mathrm{d}u$。

**不依赖 PH 的理由**：整个推导只用到 $S(t)=P(T>t)$ 的定义和分部积分，没有出现任何"两组风险成比例"的假定。KM 估计 $\hat S$ 也不依赖 PH。所以 $\hat\mu$ 与两组 $\hat\mu$ 之差都是**无模型**的概括量——这正是它在非比例风险下的价值。
</div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 11.5　书中，例 11.3</div>
<div>
90 例胃癌患者，全样本 $\hat\mu(1826)=616.60$。已知随访超过 1826 天的 10 位患者伪值都等于 1826，验证这一点与 (11.4) 一致，并说明需要什么条件。
</div>
<details><summary>展开答案</summary>
<div>
设第 $i$ 位患者随访 $t_i\ge t_0$。删掉他后，$[0,t_0]$ 内每个事件时刻的风险集少 1 人、事件数不变。可以证明

$$\hat\mu_{(-i)}(t_0)=\frac{n\hat\mu(t_0)-t_0}{n-1}.$$

代入 (11.4)：

$$z_i=n\hat\mu(t_0)-(n-1)\cdot\frac{n\hat\mu(t_0)-t_0}{n-1}=t_0=1826.$$

**数值核对**：$n=90$，$\hat\mu=616.60$，

$$\hat\mu_{(-i)}=\frac{90	imes616.60-1826}{89}=\frac{53668}{89}=603.01.$$

即删掉一个这样的人后 RMST 从 616.60 降到 603.01，降 13.59 天——正好等于"把他那 1826 天整段拿走"的平均效应。

**所需条件**：$t_i\ge t_0$，且**没有人在 $t_0$ 之前删失**。若有人在 $t_0$ 前删失，该人的伪值会落在观测时间与 $t_0$ 之间。例如 $t=(1,2,3,4,6)$、$s=(1,1,0,1,1)$、$t_0=5$ 时，$t_3=3$ 的删失者伪值是 4.5，而不是 5。

**教学要点**：不要试图用"风险集少一个人"的粗略直觉去推伪值；留一法对 KM 的影响是逐事件时刻累积的，必须实际重算。
</div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 11.6　书中，例 11.4</div>
<div>
中心 1 的未调整一年生存率是 0.9138，校正后是 0.8920，总体失败率 0.096。算 RAFR，并解释为什么校正后的生存率**更低**。
</div>
<details><summary>展开答案</summary>
<div>
$$\text{RAFR}=\frac{1-0.9138}{1-0.8920}\times0.096=\frac{0.0862}{0.1080}\times0.096=0.0766.$$

（书中表 11.5 记 0.0768，差异来自总体失败率取 0.096 还是 0.0962。）

**为什么校正后生存率更低**：校正后的 0.8920 是"如果这家中心的患者按**全体患者的平均病例组合**来治，生存率会是多少"。它低于未调整的 0.9138，说明这家中心的患者**预后更好**（病例更轻）——按平均病例组合校正后，预期生存率反而下降。RAFR < 1 表示实际失败**少于**预期，质量较好。

**注意方向**：未调整生存率高，可能是"治得好"，也可能是"病人轻"。风险校正的目的正是把后者剥离掉。
</div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 11.7　书中，例 11.6</div>
<div>
中心 6 观察 9 例失败，期望 15.38 例。用近似法与精确法分别算失败数的 95% 区间，并比较。
</div>
<details><summary>展开答案</summary>
<div>
**近似法**：$\operatorname{se}(\log9)=1/3=0.333$。

$$\exp(\log9\pm1.96\times0.333)=\exp(2.197\pm0.653)=(4.68,\ 17.30).$$

**精确法**：$\Gamma(9,1)$ 的 2.5% 分位点 = 4.12；$\Gamma(10,1)$ 的 97.5% 分位点 = 17.08。区间 $(4.12,17.08)$。

**比较**：近似区间 $(4.68,17.30)$ 比精确区间 $(4.12,17.08)$ 略窄且整体右移。原因是 $\log Y$ 的正态近似在 $\mu$ 小时不对称——Poisson 分布右偏，取对数后仍有残余偏度。观察数 $\ge9$ 时差别已经不大（端点差 ≤0.56），但若 $y=3$，近似会明显失真。

**RAFR 区间**（若需要）：把端点除以 $e_j=15.38$、乘 0.096，得近似 $(0.029,0.108)$、精确 $(0.026,0.107)$——与表 11.7 一致。
</div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 11.8　书中，11.4.2 节</div>
<div>
写出 (11.11) 的 offset 项，并解释为什么这个模型的参数个数等于观测个数、拟合值必然等于观察值。
</div>
<details><summary>展开答案</summary>
<div>
模型：

$$\log\mu_j=c_j+\log\left\{\frac{e_j}{\text{总体失败率}}\right\}.$$

offset 是 $\log\{e_j/(\text{总体失败率})\}$，系数固定为 1，不参与估计。

**为什么饱和**：$j=1,\dots,8$，有 8 个未知参数 $c_1,\dots,c_8$，也有 8 个观测 $y_1,\dots,y_8$。Poisson 回归的得分方程是

$$\sum_j\left(y_j-\mu_j\right)\frac{\partial\log\mu_j}{\partial c_k}=y_k-\mu_k=0,$$

因为 $\partial\log\mu_j/\partial c_k=1$ 当 $j=k$、否则 0。所以 $\hat\mu_k=y_k$ 对每个 $k$ 都成立。

于是 $\hat c_k=\log y_k-\log\{e_k/\text{总体失败率}\}=\log(y_k/e_k\times\text{总体失败率})=\log\text{RAFR}_k$。

**这意味着**：模型不提供任何拟合优度信息（偏差为 0，残差为 0），只提供 $\hat c_k$ 的方差——而 $\operatorname{var}(\hat c_k)=1/y_k$，正是近似法的公式。
</div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 11.9　书中，例 11.8</div>
<div>
比较表 11.8 与表 11.9 中中心 8 与中心 6 的 RAFR 与区间宽度，说明"收缩"的两个方向。
</div>
<details><summary>展开答案</summary>
<div>
| 中心 | 固定效应 RAFR | 固定区间宽 | 随机效应 RAFR | 随机区间宽 |
|---|---|---|---|---|
| 8 | 0.1772 | 0.136 | 0.135 | 0.128 |
| 6 | 0.0563 | 0.079 | 0.079 | 0.073 |

**方向**：中心 8 的 RAFR 高于总体 0.096，收缩把它**拉低**（0.177 → 0.135）；中心 6 低于总体，收缩把它**拉高**（0.056 → 0.079）。两者都向 0.096 靠拢。

**幅度**：中心 8 偏离总体 0.081，收缩掉 0.042（约 52%）；中心 6 偏离 −0.040，收缩掉 −0.023（约 58%）。**偏离越大，收缩比例越高**——这是经验贝叶斯估计的一般规律。

**区间**：两个中心的随机效应区间都更窄（0.136 → 0.128，0.079 → 0.073）。这是因为随机效应模型假定了 $c_j$ 来自共同分布，从而"借用"了其他中心的信息。

**代价**：如果真实情况是各中心效应差异很大（$\sigma_c^2$ 大），收缩会把真正的异常"抹平"。所以 $\sigma_c^2$ 的估计很关键——本例 $\hat\sigma_c^2=0.054$（se 0.054），没有显著的中心间变异，收缩是合理的。
</div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 11.10　补充</div>
<div>
某研究比较两种手术方式，随访 5 年。Kaplan–Meier 曲线在第 8 个月交叉，之后新术式一直更好。研究者拟合 Cox 模型得 HR = 0.92（P = 0.41），于是结论"两种术式无差异"。请指出这个结论的问题，并给出至少两种更合适的分析。
</div>
<details><summary>展开答案</summary>
<div>
**问题**：曲线交叉意味着 HR 随时间**变号**——前 8 个月新术式更危险（HR > 1），之后更安全（HR < 1）。Cox 模型估计的是加权平均，正负相抵后接近 1，P 值自然不显著。这不是"没有效应"，而是"效应方向随时间变"，平均 HR 是**错误的概括量**。

**更合适的分析**：

1. **分段 Cox**：以 8 个月（或结合临床知识选几个切点）分段，报告每段的 HR 与 CI。这能直接显示"早期危害、后期获益"。
2. **RMST**：取 $t_0=5$ 年，比较两组的受限平均生存时间。RMST 不依赖 PH，且单位是"时间"，临床易解释。
3. **RMST 差随 $t_0$ 的曲线**：画出 $\hat\mu_{\text{新}}(t_0)-\hat\mu_{\text{旧}}(t_0)$ 随 $t_0$ 变化的曲线，可以看出获益从何时开始、何时最大。
4. **cloglog at fixed $\tau$**：若临床关心"5 年生存率"，可直接建模 $p(5)$。
5. **加权 log-rank**（如 Peto–Peto 或 Fleming–Harrington 的 $G^{\rho,\gamma}$ 检验）：给早期或晚期差异不同权重，但需事先指定。

**报告建议**：不要只报一个 HR。至少给出 KM 曲线、分段 HR 或 RMST 差，并说明交叉的存在。
</div>
</details>
</div>

---

## 英汉术语对照

| 英文 | 中文 | 说明 |
|---|---|---|
| non-proportional hazards | 非比例风险 | HR 随时间变化 |
| crossing hazards | 交叉风险 | 两条生存曲线相交 |
| delayed separation | 延迟分离 | 曲线早期重合、后期分开 |
| complementary log-log model | 互补 log-log 模型 | 式 (11.2)，cloglog 链接 |
| cloglog link | 互补 log-log 链接 | $\log[-\log(1-p)]$ |
| deviance | 偏差 | 二元/泊松模型的 $-2\log\hat L$ |
| stratified proportional hazards model | 分层比例风险模型 | 每层一个基线风险 |
| stratum | 层 | 分层的单位 |
| stratified log-rank test | 分层对数秩检验 | 分层 PH 模型的特例 |
| piecewise Cox model | 分段 Cox 模型 | 区间内 PH、区间间可变 |
| time-dependent variable | 时变变量 | $X_j(t)$ |
| counting process format | 计数过程格式 | $(Start,Stop]$ 数据展开 |
| restricted mean survival time (RMST) | 受限平均生存时间 | $\mu(t_0)=\int_0^{t_0}S$ |
| pseudo-value | 伪值 | 留一法构造的个体贡献 |
| influence function | 影响函数 | 伪值的理论来源 |
| risk-adjusted failure rate (RAFR) | 风险校正失败率 | 观察/期望 × 总体 |
| risk-adjusted survival rate (RASR) | 风险校正生存率 | $1-\text{RAFR}$ |
| risk adjustment | 风险校正 | 按病例组合调整 |
| expected number of failures | 期望失败数 | 式 (11.8) |
| offset | 偏移项 | 系数固定为 1 的变量 |
| Poisson log-linear model | Poisson 对数线性模型 | 式 (11.11) |
| exact Poisson limits | 精确 Poisson 限 | 用 gamma 分位点 |
| random institution effects | 随机机构效应 | $c_j\sim N(\alpha,\sigma_c^2)$ |
| shrinkage | 收缩 | 向总体均值靠拢 |
| empirical Bayes | 经验贝叶斯 | 收缩估计的理论框架 |
| funnel plot | 漏斗图 | 机构比较的图形工具 |
| case-mix | 病例组合 | 患者特征的构成 |
| standardised mortality ratio (SMR) | 标准化死亡比 | RAFR 的近亲 |

---

## 易错点

1. **把 cloglog 的系数当优势比**。cloglog 给的是 log-hazard ratio，logit 给的是 log-odds ratio。两者数值接近但解释不同，不能混用。

2. **把 $\hat S_0(\tau)$ 当"最终不复发概率"**。它只是 $\tau$ 时点的生存率。外推到 $\infty$ 需要额外假定，数据不支持。

3. **忽略 cloglog 分析要求所有人随访到 $\tau$**。随访不足 $\tau$ 且未发生事件的人必须剔除，否则事件状态未知。例 11.1 剔除的 3 人就是这种情况。

4. **用数据挑 $\tau$**。$\tau$ 必须事先指定；用数据挑一个"显著"的时点，P 值失效。

5. **把分层变量放进线性部分**。分层变量已被 $h_{0j}(t)$ 吸收，再放进去会共线，软件会报错或给出无意义的系数。

6. **以为分层能解决治疗组之间的非 PH**。分层解决的是"层间基线不同"，不是"治疗效应随时间变"。后者要用分段 Cox 或 RMST。

7. **分段 Cox 忘记展开数据**。$X_j(t)$ 随 $t$ 变，必须用计数过程格式；直接在人层面加一个固定变量是错的。

8. **分段 Cox 的切点用数据挑**。切点应基于临床知识或事先指定；用数据挑切点会使 $-2\log\hat L$ 的 $\chi^2$ 检验偏乐观（且自由度不再是段数减 1）。

9. **把 RMST 差当 HR 报告**。RMST 差的单位是**时间**（天、月、年），不是无量纲的比值。说"RMST 差 89 天"和说"HR 1.1"是两件事。

10. **RMST 的 $t_0$ 选得超过最长随访**。超过最长随访后 $S(t)$ 不可估计，$\hat\mu$ 会依赖不可检验的外推。$t_0$ 应取接近最长事件时间。

11. **伪值回归不做稳健标准误**。伪值之间不独立（都依赖同一个 KM 曲线），普通 OLS 的 SE 会偏小。应使用基于伪值方差的稳健 SE（软件通常已处理）。

12. **把删失者的伪值 = $t_0$ 当普遍规律**。这只在"所有删失都在 $t_0$ 之后"时成立。有人在 $t_0$ 前删失时，伪值介于观测时间与 $t_0$ 之间。

13. **RAFR 的分子分母搞反**。是"观察/期望"，不是"期望/观察"。RAFR > 1 表示失败**多于**预期。

14. **把 RAFR 的区间当"机构排名的置信区间"**。RAFR 区间宽窄主要取决于**事件数**，事件少的机构区间宽，排名不确定性大。不能只看点估计排名。

15. **随机效应模型里忘了 offset**。offset 是 $\log\{e_j/\text{总体失败率}\}$，漏掉它模型就完全错了。

16. **以为 $\sigma_c^2$ 大就说明机构有差异**。要看 $\hat\sigma_c^2$ 与其标准误的比值。本例 0.054/0.054 ≈ 1，没有显著变异。

17. **把"收缩"当"修正"**。收缩是估计方法的选择，不是对真实值的纠正。若真实分布是重尾的，收缩会系统性地低估极端值。

18. **机构比较里忽略"人-时间"**。RAFR 用的是**失败数**，不是**失败率**；不同机构随访长度不同，必须用期望数（已经内含人-时间）做分母。

---

## 复习验收清单

- [ ] 我能画出并解释"交叉"与"延迟分离"两种非比例风险形态，并说明各自该用什么概括量；
- [ ] 我能从 Cox 模型 (11.1) 推出 cloglog 模型 (11.2)，并解释 $\beta_0$ 的含义；
- [ ] 我能读懂表 11.1 的偏差表，指出哪个变量显著、哪个不显著；
- [ ] 我能复述例 11.1 的 HR 1.20（0.35, 4.11）与 $p_A=0.25$、$p_B=0.29$，并说明原书"does affect"的笔误；
- [ ] 我能写出分层 PH 模型，说明它与分层 log-rank 的等价性；
- [ ] 我能构造分段 Cox 的 $X_j(t)$，并用计数过程格式展开数据；
- [ ] 我能复述例 11.2 的 614.946 / 602.372 / 12.57（3 df）与四个区间 HR；
- [ ] 我能证明 $\mu(t_0)=\int_0^{t_0}S(u)\,\mathrm{d}u$；
- [ ] 我能用 KM 曲线下面积手算简单的 RMST；
- [ ] 我能写出 RMST 的 Greenwood 型 SE，并说明 $A_j$ 的含义；
- [ ] 我能用伪值 (11.4) 做 RMST 回归，并解释删失者伪值 = $t_0$ 的条件；
- [ ] 我能复述例 11.3 的 661.31 / 571.89 与 F = 0.56、P = 0.46；
- [ ] 我能定义 RAFR，并说清 (11.5) 与 (11.7) 两种算法为什么一致；
- [ ] 我能用 Poisson–gamma 关系算精确限，并解释为什么 $y\ge9$ 时近似够用；
- [ ] 我能写出 (11.11) 的 offset，并说明模型为什么饱和；
- [ ] 我能解释随机机构效应的收缩与区间变窄，并说出各自的代价；
- [ ] 我能识别本章的至少 10 个易错点。

---

> **下一讲**：第 12 章把"一个事件"扩展成"多种互斥的终点"。届时会发现，本章的"病因特异性风险"与"累积发病率"的关系，正是竞争风险的核心；而 Fine–Gray 模型可以看作本章分段 Cox 与伪值思想之外的第三条路——直接对**累积发病率**建 Cox 模型。

<p class="muted">本讲依据 Collett《Modelling Survival Data in Medical Research》(4th ed.) 第 11 章编写。全部数值已用 R 4.6.0 / survival 3.8.6 / lme4 复算，复现情况见文中的"复现说明"与 README。</p>
