# 第 20 讲　多重假设：主要终点与次要终点

> **本讲依据**：原书第 20 章，印刷页 374–400（PDF 物理页 399–425）。译本 `chapter31.html` 页首标的「原书第 399–425 页」是 PDF 物理页，不是印刷页；本讲引用一律用印刷页。
>
> 书中定理、例子与表 20.1–20.8 的数值按原书转述并独立复算；凡标「教学构造」的模拟、图表与案例，都是讲解需要而构造，不是原书数据。作者观点、领域共识与教学补充在文中分开标注。

## 学习目标

读完这一讲，你应该能够：

1. 区分主要、次要、三级终点，说明为什么「主要终点显著后再看次要终点」仍然需要多重性控制。
2. 写出族错误率（FWER）的强控制定义，解释弱控制为什么不足以支持监管结论。
3. 陈述并证明闭合检验原理（定理 20.1），说明「所有包含 $j$ 的交集假设都被拒绝」这一条件的来源。
4. 用 Bonferroni 与 Simes 检验构造交集检验，写出 Simes 公式 (20.1)，说明它为什么需要正相关或总正性条件。
5. 实现 Holm 逐步下降程序，写出它的 CTP 形式，并用图 20.2 的 $\alpha$ 回收解释「为什么 Holm 比 Bonferroni 更有力而仍控制 FWER」。
6. 解释加权 Bonferroni、门控（gatekeeping）、回退（fallback）与层次终点族的区别，能画出 $\alpha$ 的流动。
7. 对「多个主要终点 + 次要终点」的图网络，写出每个交集假设的检验，并判断整体拒绝集合。
8. 用 Wright 简化计算 Simes CTP 的调整 P 值，复现表 20.1–20.2。
9. 定义调整 P 值，比较 Bonferroni、Holm、Simes CTP、Hochberg 与 BH 的调整 P 值与拒绝集合。
10. 说明 FDR 的定义、BH 程序 (20.3) 与适用场景，解释为什么 BH 在探索性试验中可以比 FWER 程序多拒绝。
11. 解释主要终点经成组序贯检验后「直接检验次要终点」为什么会膨胀 Ⅰ 类错误（Hung–Wang–O'Neill），并说明相关性与停止时点的作用。
12. 用 Tang–Geller/Maurer–Bretz 的层次 GST 正确检验次要终点，说明为什么推荐 $\rho=1$ 的错误消耗边界。
13. 对多个主要终点实现成组序贯 Holm 与 Simes CTP，理解良序条件、序贯 P 值 (20.8) 与表 20.4–20.8 的计算。

## 先修检查

这一讲默认你已经掌握：

- **第 19 讲 §19.1–19.2**：Bonferroni 的基本思想、FWER 的初步定义、共同主要终点与「任一显著即可」的区别。
- **第 05 讲 §5.3**：单侧检验的幂函数族边界、非约束性无效边界、$C_1'$ 与 $C_2^*$ 的含义。
- **第 08 讲 §8.2–8.3**：错误消耗函数、$\rho$ 族 $f(t)=\min\{\alpha t^\rho,\alpha\}$、膨胀因子 $R$。
- **第 09 讲 §9.3.4**：按主要终点停止后，次要终点治疗效应的 MLE 偏倚。
- **第 15 讲 §15.1**：典范联合分布：$Z_k$ 均值为 $\theta\sqrt{\mathcal I_k}$，相关系数为 $\sqrt{\mathcal I_i/\mathcal I_j}$。

**快速自检**（能答出再往下读）：

1. 在 $\theta=0$ 下，$K$ 次分析的 $Z$ 统计量为什么不是独立的？
2. 写出 $\rho$ 族错误消耗函数，并说明 $\rho=1,2,3$ 各接近哪种经典边界。
3. 非约束性无效边界下，功效边界应当按什么水平校准？实际 Ⅰ 类错误会高于还是低于标称值？

> 答案要点：(1) 它们共享累积信息，$\operatorname{Corr}(Z_i,Z_j)=\sqrt{\mathcal I_i/\mathcal I_j}$；(2) $f(t)=\min\{\alpha t^\rho,\alpha\}$，$\rho=1$ 接近 Pocock，$\rho=3$ 接近 O'Brien–Fleming，$\rho=2$ 居中；(3) 按无无效边界的水平 $\alpha$ 校准，实际 Ⅰ 类错误只会因提前无效停止而降低。

---

## 20.1 两类终点，三种问题

设试验有 $p$ 个感兴趣的结局变量，称为**终点**（endpoints）。第 $j$ 个终点上的治疗效应记为 $\theta_j$，检验

$$
H_j:\theta_j\le 0
\quad\text{对}\quad
\theta_j>0,
\qquad j=1,\ldots,p.
$$

终点通常按临床重要性分层：

- **主要终点**（primary endpoint）：支持注册宣称所必需的那个（或那些）终点。Ⅲ 期试验要在主要终点上证明显著获益，才谈得上批准。
- **次要终点**（secondary endpoint）：支持说明书、支持临床采用、或构成关键次要证据的终点。它们可以写进 label，但通常不能单独支撑批准。
- **三级终点**（tertiary endpoint）：探索性的、机制性的或生活质量类的终点。

一个典型例子是肿瘤试验：总生存（OS）是主要终点，无进展生存（PFS）是次要终点；在辅助结肠癌试验中，由于死亡率低、随访长，PFS 可能反过来成为主要终点，OS 成为次要终点。FDA (2022) 的 *Multiple Endpoints in Clinical Trials* 与 CHMP (2016) 的 *Guideline on Multiplicity Issues in Clinical Trials* 都把这类结构作为多重性问题的核心场景。

### 20.1.1 与第 19 章的区别

第 19 章讨论的是：停止规则本身可以依赖多个终点，例如共同主要终点要求所有终点都显著，或用 Hotelling $T^2$、O'Brien GLS 把多个终点合成一个全局统计量。那里，**停止决定与推断对象是同一组终点**。

本章的情形不同：

> 停止规则只基于一个（或一组）主要终点；但试验停止后，我们还想对其他终点作出推断。

这会产生一个微妙的选择性推断问题。试验之所以在某个时间点停止，是因为主要终点的数据「好看」；而主要终点与次要终点往往正相关。于是，停止时的数据不仅携带次要终点的信息，还携带「主要终点刚好越过了边界」这一选择事件的信息。若直接用固定样本的 $\alpha$ 水平检验次要终点，就会把选择效应算漏，导致 Ⅰ 类错误膨胀。

本章按「固定样本 → 成组序贯」的顺序处理三种问题：

1. **多重性**：$p$ 个假设一起检验时，如何控制至少一个假阳性的概率（FWER）？
2. **结构**：这些假设之间是平行的、有顺序的、还是门控/回退的？结构决定 $\alpha$ 如何分配与回收。
3. **序贯**：主要终点经过成组序贯检验后，次要终点的检验要做什么修正？

### 20.1.2 一张表看清四种情形

| 情形 | 停止规则 | 推断对象 | 主要工具 |
|---|---|---|---|
| 固定样本，单个主要终点 | 无期中分析 | 一个 $H_1$ | 普通单侧检验 |
| 固定样本，多个主要/次要终点 | 无期中分析 | $H_1,\ldots,H_p$ | Bonferroni、Holm、Simes CTP、图网络 |
| 成组序贯，单个主要终点 | 基于 $H_1$ | 先 $H_1$，后 $H_2,\ldots$ | 层次 GST、Tang–Geller/Maurer–Bretz |
| 成组序贯，多个主要终点 | 基于多个 $H_j$ | 多个 $H_j$ | GST Holm、GST Simes CTP |

这张表是本章的路线图。前三节先把固定样本的多重性工具建好；第 20.10 节处理「单个主要终点 + 次要终点」的序贯问题；第 20.11–20.13 节处理「多个主要终点」的序贯问题。

> **作者观点**：本书把多重性问题视为「假设结构 + 误差分配」的问题，而不是一张方法清单。Bonferroni、Holm、Hochberg、BH、图网络，都是同一套闭合检验思想在不同结构下的实现。这个视角在第 20.3 节的定理之后会变得很清楚。

---

## 20.2 族错误率：强控制与弱控制

### 20.2.1 定义

设 $\mathcal H=\{H_1,\ldots,H_p\}$ 是一族原假设，每个 $H_j$ 对应一个治疗效应参数 $\theta_j$。一个**多重比较程序**（multiple comparisons procedure, MCP）是一条规则：根据观测数据决定拒绝哪些 $H_j$、不拒绝哪些。

**强控制**（strong control）族错误率于水平 $\alpha$，是指对**所有**参数配置 $\theta=(\theta_1,\ldots,\theta_p)$，

$$
\Pr_\theta\left\{\text{拒绝某个 }H_j,\ j\text{ 满足 }\theta_j\le 0\right\}\le\alpha.
\tag{20.2.1}
$$

注意这里的「某个」是对所有真假设取的并集：只要有一个真假设被拒绝，就算一次族错误。$\theta_j\le0$ 表示 $H_j$ 为真；$\theta_j>0$ 表示 $H_j$ 为假。

**弱控制**（weak control）只要求在上式在**全局原假设**

$$
\theta_1=\cdots=\theta_p=0
$$

下成立。也就是说，弱控制只保证「所有处理都没有效果时，至少一个假阳性的概率不超过 $\alpha$」；一旦有一部分处理真的有效，它就不再提供保证。

### 20.2.2 为什么弱控制不够

考虑两个独立终点，各自用未校正的 $\alpha=0.05$ 水平检验。若两个原假设都真，至少一个假阳性的概率是

$$
1-(1-0.05)^2=0.0975>0.05.
$$

这已经说明「逐次检验」不控制 FWER。但更严重的问题在部分真假设的情形：假设 $H_1$ 为假（治疗真的有效），$H_2$ 为真。若我们只在 $H_1$ 显著时才检验 $H_2$，并且 $H_1$ 的功效很高，那么 $H_2$ 被检验的机会就很大；此时 $H_2$ 的假阳性概率仍接近 $0.05$，但「至少一个假阳性」的总体概率被 $H_1$ 的检验「消耗」了吗？没有——因为 $H_1$ 为假，它的拒绝不是错误。真正需要控制的，是在 $H_2$ 这个真假设上的错误，而它仍然可以发生。

弱控制只检查了 $\theta_1=\theta_2=0$ 这一行；强控制要求对**每一行**参数配置都成立。监管关心的是后者：无论哪些终点有效、哪些无效，都不能对无效终点作出假阳性宣称。

> **教学补充**：FWER 是**程序**的性质，不是单个检验的性质。一个检验在 $\alpha$ 水平上显著，不等于它在多重程序中的 FWER 贡献是 $\alpha$；后者取决于程序如何在假设之间分配错误预算。

### 20.2.3 一个常见的误解

「我只检验了一个次要终点，所以不需要校正。」这句话只有在**这个终点是预先指定的、且检验不依赖于其他终点的结果**时才成立。若次要终点是在主要终点显著之后才检验的，检验的存在本身依赖于主要终点的结果；这就是选择性推断，固定样本的 $\alpha$ 不再适用。第 20.10 节会用具体数字展示这种膨胀。

---

## 20.3 闭合检验：把「多重」化成「交集」

### 20.3.1 交集假设

对每个子集 $J\subseteq\{1,\ldots,p\}$，定义**交集假设**

$$
H_J=\bigcap_{j\in J}H_j.
$$

例如 $H_{12}=H_1\cap H_2$ 表示「$H_1$ 与 $H_2$ 都真」，$H_{123}$ 表示三个都真。所有这样的假设构成一个闭集：任意两个的交仍是其中的成员。

**闭合检验程序**（closed testing procedure, CTP）的构造分两步：

1. 对每个交集假设 $H_J$，构造一个水平 $\alpha$ 的检验。也就是说，只要 $H_J$ 为真，拒绝 $H_J$ 的概率不超过 $\alpha$。
2. 在整体程序中，拒绝 $H_j$ **当且仅当**对所有包含 $j$ 的 $J$，$H_J$ 都在水平 $\alpha$ 下被拒绝。

第二步是关键的「闭合」：不是只看 $H_j$ 本身，而是看所有「包含 $H_j$ 的更大交集」。这看起来更严格，但它换来一个很强的性质。

### 20.3.2 定理 20.1 与证明

> **定理 20.1**（Marcus–Peritz–Gabriel, 1976）。若对每个交集假设 $H_J$ 都有一个水平 $\alpha$ 的检验，且整体程序按上述方式拒绝 $H_j$，则该程序强控制 FWER 于水平 $\alpha$。

**证明。** 固定一组参数 $\theta$。令

$$
\tilde J=\{j:H_j\text{ 为真}\}
$$

为所有真假设的下标集合。若发生族错误，则整体程序拒绝了某个 $j\in\tilde J$ 的 $H_j$。按定义，这要求所有包含 $j$ 的交集假设都被拒绝，特别是 $H_{\tilde J}$ 被拒绝。但 $H_{\tilde J}$ 是「所有真假设的交集」，它本身为真。由于 $H_{\tilde J}$ 的检验水平为 $\alpha$，

$$
\Pr_\theta\{\text{拒绝 }H_{\tilde J}\}\le\alpha.
$$

族错误必然导致 $H_{\tilde J}$ 被拒绝，所以族错误概率不超过 $\alpha$。$\square$

这个证明短得几乎不像一个定理，但它的力量在于：**它不要求各个检验之间独立，也不要求交集检验之间有任何一致性**。只要每个交集检验各自水平 $\alpha$，闭合程序就强控制 FWER。

### 20.3.3 一个 $p=3$ 的例子

设三个假设 $H_1,H_2,H_3$。要拒绝 $H_1$，需要同时拒绝

$$
H_1,\quad H_{12},\quad H_{13},\quad H_{123}.
$$

要拒绝 $H_2$，需要拒绝

$$
H_2,\quad H_{12},\quad H_{23},\quad H_{123}.
$$

注意 $H_{123}$ 是两者共同的门槛：如果三个假设的联合检验不显著，那么谁也拒绝不了。这体现了「闭合」的保守性：整体证据不足时，不允许逐个「挑」显著的。

反过来，如果 $H_{123}$ 被拒绝，而 $H_{12}$、$H_{13}$ 也被拒绝，那么 $H_1$ 就可以被拒绝，即使 $H_2$ 或 $H_3$ 本身没有被拒绝。这正是 Holm 与 Simes CTP 比 Bonferroni 更有力的来源。

### 20.3.4 代价与简化

CTP 的理论代价是 $2^p-1$ 个交集检验。$p=10$ 时是 1023 个，$p=20$ 时超过一百万。实际使用时有两条出路：

1. **利用结构**：Holm、Hochberg、BH、图网络都是 CTP 的特例，它们的交集检验有闭式形式，不需要枚举。
2. **利用简化**：Wright (1992) 与 Hommel (1988) 证明，在 Simes CTP 中，对固定的 $j$，只需检查每个「大小」下最具挑战性的那个交集假设；第 20.6 节会给出 $p=4$ 的例子。

> **作者观点**：Burnett & Jennison (2021) 证明，**每一个控制 FWER 的多重检验程序都可以写成某个 CTP**。因此 CTP 不只是一类方法，而是 FWER 控制的一般语言。理解它，比记住每个程序的公式更重要。

> **教学补充**：CTP 也解释了为什么「先看主要终点，显著后再看次要终点」的层次程序能控制 FWER：它等价于对每个交集假设使用「最上游那个假设」的检验。第 20.5.3 节会把这个等价关系写出来。

---

## 20.4 交集检验：Bonferroni 与 Simes

要把 CTP 落地，需要为每个交集假设 $H_J$ 构造一个水平 $\alpha$ 的检验。设 $H_J$ 是 $m$ 个假设的交集，$1\le m\le p$，对应的未校正 P 值从小到大排为

$$
P_{(1)}\le\cdots\le P_{(m)}.
$$

### 20.4.1 Bonferroni 交集检验

Bonferroni 检验在

$$
mP_{(1)}\le\alpha
$$

时拒绝 $H_J$。这是最保守、也最稳健的交集检验：它对 $P_1,\ldots,P_m$ 的联合分布没有任何要求，由并集界

$$
\Pr\left\{\bigcup_{j\in J}\{P_j\le\alpha/m\}\right\}
\le\sum_{j\in J}\Pr\{P_j\le\alpha/m\}
=m\cdot\frac{\alpha}{m}=\alpha
$$

即可得到水平 $\alpha$。

### 20.4.2 Simes 交集检验

Simes (1986) 检验在

$$
\min_{j=1,\ldots,m}\frac{mP_{(j)}}{j}\le\alpha
\tag{20.1}
$$

时拒绝 $H_J$。等价地，存在某个 $j$ 使得

$$
P_{(j)}\le\frac{j\alpha}{m}.
$$

第 $j$ 小的 P 值只需要不超过 $j\alpha/m$，而不是 $\alpha/m$。这允许「几个中等显著」的终点合起来拒绝交集假设。

**Simes 比 Bonferroni 更有力。** 若 Bonferroni 条件成立，$mP_{(1)}\le\alpha$，则 Simes 条件中的第一项就 $\le\alpha$，所以 Simes 一定也拒绝。反过来不成立。例如 $m=4$，$P=(0.02,0.03,0.04,0.05)$：

- Bonferroni：$4\times0.02=0.08>0.05$，不拒绝；
- Simes：$\min(0.08,\ 0.06,\ 0.0533,\ 0.05)=0.05\le0.05$，拒绝。

### 20.4.3 Simes 的适用条件

Simes 不是无条件有效的。它的水平 $\alpha$ 性质在以下情形成立：

- 各 $P_j$ 相互独立；
- 检验统计量服从多元正态，且相关系数非负；
- 更一般地，检验统计量具有**二阶总正性**（total positivity of order 2, TP2）。

后一个条件在「多个终点测量的是同一个总体改善」时通常成立，例如 PFS 与肿瘤应答；也在终点定义有重叠时成立，例如核心 MACE（心血管死亡、非致死性卒中、非致死性心肌梗死）与扩展 MACE（再加上不稳定心绞痛住院或冠脉血运重建）。

> **教学补充**：Simes 的证明依赖于「P 值之间的正依赖」。若终点之间存在强负相关，Simes 可以膨胀。一个直观的理解是：Simes 假设「第 $j$ 小的 P 值特别小」是一个局部事件，不会同时伴随其他 P 值系统性地变大；负相关会破坏这个假设。实际应用中，若不能论证正相关，应退回 Bonferroni 或使用保稳健的程序。

> **作者观点**：Bonferroni 牺牲功效换取对任意联合分布的稳健性；Simes 用正相关假设换取功效。这个取舍贯穿整章：越利用结构，越有力，但适用条件越窄。

第 21.4 节还会介绍 Dunnett 检验。它本来是为「多个治疗组对一个共同对照」设计的，不属于多终点的典型工具，但在其他多重检验问题中很有用。

---

## 20.5 单阶段程序：结构比公式重要

这一节用 $p=3$ 的例子展示四种基本结构：平行主要终点、有序层次、门控/回退、多个主要 + 次要。它们像积木一样可以组合成复杂网络。

### 20.5.1 多个主要假设：Bonferroni 与 Holm

**LOFT 试验**（Long-Term Odanacatib Fracture Trial）是一个真实例子。它有三个主要终点：

- 影像学确定的椎体骨折；
- 临床髋部骨折；
- 临床非椎体骨折。

这里「有效」的定义是**任何一种骨折减少**，所以三个终点是平行的：任何一个阳性都可能支持治疗推荐，不要求三个都阳性。这与第 19 章的共同主要终点（要求所有终点都阳性）正好相反。

#### Bonferroni

若 $p$ 个假设同等重要，Bonferroni 在

$$
P_j\le\frac{\alpha}{p}
$$

时拒绝 $H_j$。若所有 $p$ 个原假设都真，

$$
\Pr\{\text{至少拒绝一个}\}
\le\sum_{j=1}^p\Pr\{P_j\le\alpha/p\}
=p\cdot\frac{\alpha}{p}=\alpha.
$$

若只有一部分原假设为真，并集界只会更小，所以 Bonferroni 强控制 FWER。调整 P 值是 $pP_j$。

**加权 Bonferroni**：若某些假设更重要，给它们分配显著性水平 $\alpha_j$，满足

$$
\alpha_1+\cdots+\alpha_p=\alpha,
$$

并在 $P_j\le\alpha_j$ 时拒绝 $H_j$。证明同样用并集界。图 20.1（原书图）用节点和箭头表示这个分配：每个节点 $H_j$ 上方标着 $\alpha_j$。

#### Holm 逐步下降

Bonferroni 的保守性来自「所有假设都按最坏情况收费」。Holm (1979) 提出「带回收的 Bonferroni」：

1. 若 $\min\{P_1,P_2,P_3\}>\alpha/3$，停止，不拒绝任何假设。
2. 否则，拒绝 P 值最小的那个假设，把它从族中移除。
3. 对其余两个假设，若 $\min\{P_{j_1},P_{j_2}\}>\alpha/2$，停止；否则拒绝较小的那个。
4. 对最后一个假设，若 $P_k\le\alpha$，拒绝；否则不拒绝。

对一般的 $p$：把 P 值排序为 $P_{(1)}\le\cdots\le P_{(p)}$，依次检查

$$
P_{(j)}\le\frac{\alpha}{p-j+1},\qquad j=1,\ldots,p.
$$

一旦某个 $j$ 不满足，就停止，不再拒绝后面的假设。

**为什么 Holm 控制 FWER。** 书里给了两种证明。

*第一种：分情况。* 对 $p=3$，枚举 $2^3=8$ 种真假组合。若三个都真，族错误概率至多 $3\times(\alpha/3)=\alpha$；若只有一个为真，比方说 $H_3$ 真、$H_1,H_2$ 假，则只有当 $H_3$ 被拒绝时才算错误，而 $H_3$ 的检验水平至多 $\alpha$；其余情形类似。

*第二种：写成 CTP。* 对每个交集假设，规定

| 交集假设 | 拒绝条件 |
|---|---|
| $H_1$ | $P_1\le\alpha$ |
| $H_2$ | $P_2\le\alpha$ |
| $H_3$ | $P_3\le\alpha$ |
| $H_{12}$ | $P_1\le\alpha/2$ 或 $P_2\le\alpha/2$ |
| $H_{13}$ | $P_1\le\alpha/2$ 或 $P_3\le\alpha/2$ |
| $H_{23}$ | $P_2\le\alpha/2$ 或 $P_3\le\alpha/2$ |
| $H_{123}$ | $P_1\le\alpha/3$ 或 $P_2\le\alpha/3$ 或 $P_3\le\alpha/3$ |

这些交集检验都是水平 $\alpha$ 的（对 $m$ 个假设用 $\alpha/m$ 的 Bonferroni）。按 CTP 拒绝 $H_1$，需要 $H_1,H_{12},H_{13},H_{123}$ 都被拒绝。书里列出了这等价于以下五种情形之一：

1. $P_1\le\alpha/3$；
2. $P_1\le\alpha/2$ 且 $P_2\le\alpha/3$；
3. $P_1\le\alpha/2$ 且 $P_3\le\alpha/3$；
4. $P_1\le\alpha$ 且 $P_2\le\alpha/3$ 且 $P_3\le\alpha/2$；
5. $P_1\le\alpha$ 且 $P_2\le\alpha/2$ 且 $P_3\le\alpha/3$。

这正好是 Holm 逐步下降的拒绝条件。

**Holm 一定比 Bonferroni 有力。** 若 Bonferroni 拒绝了 $H_{(1)}$，则 $pP_{(1)}\le\alpha$，即 $P_{(1)}\le\alpha/p$，Holm 的第一步也会拒绝它。Holm 还可能继续拒绝第二个、第三个，所以它的拒绝集合总是包含 Bonferroni 的拒绝集合。

### 20.5.2 Holm 的图表示：$\alpha$ 的回收

把 Holm 画成图，会看到「回收」的机制。原书图 20.2(a) 是 $p=3$ 的初始图：三个节点各带 $\alpha/3$，两两之间有双向箭头，每条箭头上标着 $1/2$。当 $H_3$ 被拒绝时，节点 $H_3$ 被移除，它的 $\alpha/3$ 沿两条边各分一半（$\alpha/6$）给 $H_1$ 和 $H_2$。于是 $H_1,H_2$ 各自从 $\alpha/3$ 变成

$$
\frac{\alpha}{3}+\frac{\alpha}{6}=\frac{\alpha}{2}.
$$

如果 $H_1$ 再被拒绝，它的 $\alpha/2$ 全部传给唯一的邻节点 $H_2$，$H_2$ 的显著性水平变成 $\alpha$。这正是 Holm 的 $\alpha/3\to\alpha/2\to\alpha$ 阶梯。

**一般规则**：

- 每个节点有一个当前显著性水平；
- 节点被拒绝后，从图中移除，其水平按出边权重分给仍在图中的邻节点；
- 若有多条出边，权重之和为 1；
- 继续，直到没有节点能被拒绝。

这个「$\alpha$ 账本」的观点比公式更容易推广到复杂网络。下面的交互图把账本展开：每拒绝一个节点，看它的 $\alpha$ 怎样被均分。

### 交互演示：图 20.1　Holm 的 $\alpha$ 账本

```html
<div class="viz" data-viz>
  <div class="viz-head">
    <p class="viz-title">图 20.1　Holm 的 $\alpha$ 账本</p>
    <p class="viz-sub">初始每个节点 $\alpha/p$；拒绝一个节点后，它的 $\alpha$ 均分给仍在图中的节点。选择不同的 P 向量，观察回收如何让后面的检验「变宽」。数据为教学构造。</p>
  </div>
  <div class="viz-body">
    <div class="viz-controls">
      <div class="ctl">
        <label for="f201-ex">P 向量</label>
        <select id="f201-ex">
          <option value="0">A：(.012, .020, .030, .080)</option>
          <option value="1">B：(.005, .010, .030, .060)</option>
          <option value="2">C：(.004, .008, .012, .030)</option>
        </select>
      </div>
      <div class="ctl">
        <button id="f201-step" type="button">下一步</button>
        <button id="f201-reset" type="button">重置</button>
      </div>
    </div>
    <div id="f201"></div>
    <div class="viz-readout" id="f201-readout"></div>
    <div class="viz-legend">
      <span class="item"><span class="swatch" style="background:var(--series-1)"></span>仍在检验</span>
      <span class="item"><span class="swatch" style="background:var(--ink-3)"></span>已拒绝</span>
      <span class="item"><span class="swatch" style="background:var(--surface-2);border:1px solid var(--line)"></span>该节点之外的 α</span>
    </div>
  </div>
</div>
<script>
(function () {
  function init() {
    var host = document.getElementById("f201");
    var sel = document.getElementById("f201-ex");
    var btn = document.getElementById("f201-step");
    var rst = document.getElementById("f201-reset");
    var ro = document.getElementById("f201-readout");
    if (!host || !sel) return;
    var alpha = 0.05;
    var examples = [
      [0.012, 0.020, 0.030, 0.080],
      [0.005, 0.010, 0.030, 0.060],
      [0.004, 0.008, 0.012, 0.030]
    ];
    var state = null;

    function reset() {
      var p = examples[+sel.value];
      state = {
        p: p.slice(),
        w: p.map(function () { return alpha / p.length; }),
        alive: p.map(function (_, i) { return i; }),
        rejected: [],
        done: false,
        log: []
      };
      render();
    }

    function step() {
      if (!state || state.done) return;
      var alive = state.alive;
      if (!alive.length) { state.done = true; render(); return; }
      var best = alive[0];
      for (var i = 1; i < alive.length; i++) {
        if (state.p[alive[i]] < state.p[best]) best = alive[i];
      }
      var wBest = state.w[best];
      if (state.p[best] <= wBest + 1e-12) {
        state.rejected.push(best);
        state.alive = alive.filter(function (j) { return j !== best; });
        var share = wBest / Math.max(1, state.alive.length);
        state.alive.forEach(function (j) { state.w[j] += share; });
        state.log.push("H" + (best + 1) + "：P=" + state.p[best].toFixed(3) +
          " ≤ " + wBest.toFixed(4) + "，拒绝；把 " + wBest.toFixed(4) +
          " 均分给 " + state.alive.length + " 个节点，各 +" + share.toFixed(4) + "。");
        if (!state.alive.length) state.done = true;
      } else {
        state.log.push("H" + (best + 1) + "：最小 P=" + state.p[best].toFixed(3) +
          " > 当前 α=" + wBest.toFixed(4) + "，停止。");
        state.done = true;
      }
      render();
    }

    function render() {
      var rows = state.p.map(function (p, j) {
        var alive = state.alive.indexOf(j) >= 0;
        var rej = state.rejected.indexOf(j) >= 0;
        var w = state.w[j];
        var pct = Math.max(0, Math.min(100, 100 * w / alpha));
        var cls = alive ? "series-1" : (rej ? "ink-3" : "surface-2");
        var color = alive ? "var(--series-1)" : (rej ? "var(--ink-3)" : "var(--surface-2)");
        return '<div style="display:flex;align-items:center;gap:10px;margin:6px 0">' +
          '<div style="width:34px;font-weight:600">H' + (j + 1) + '</div>' +
          '<div style="flex:1;background:var(--surface-2);height:22px;border-radius:4px;overflow:hidden;border:1px solid var(--line)">' +
          '<div style="width:' + pct + '%;height:100%;background:' + color + '"></div></div>' +
          '<div style="width:120px;font-variant-numeric:tabular-nums;font-size:.86rem">' +
          'P=' + p.toFixed(3) + '，α=' + w.toFixed(4) + '</div>' +
          '<div style="width:54px;font-size:.86rem;color:' + (alive ? "var(--ink-2)" : "var(--ink-3)") + '">' +
          (alive ? "检验中" : (state.rejected.indexOf(j) >= 0 ? "已拒绝" : "—")) + '</div></div>';
      }).join("");
      host.innerHTML = rows +
        '<div style="margin-top:10px;font-size:.84rem;color:var(--ink-2)">当前总权重：' +
        state.alive.reduce(function (s, j) { return s + state.w[j]; }, 0).toFixed(4) +
        '（应等于 α=0.0500）</div>';
      ro.innerHTML = state.log.length ? state.log[state.log.length - 1] : "点击「下一步」开始。";
      btn.disabled = state.done;
    }

    sel.addEventListener("change", reset);
    btn.addEventListener("click", step);
    rst.addEventListener("click", reset);
    reset();
  }
  (window.__viz = window.__viz || []).push(init);
})();
</script>
```

**读图提示**：例 A 只拒绝 $H_1$，因为 $P_2=0.020$ 已超过回收后的 $\alpha/3=0.0167$。例 B 拒绝 $H_1,H_2$：$H_1$ 拒绝后，$H_2$ 的 $\alpha$ 从 $0.0125$ 升到 $0.0167$，刚好容纳 $P_2=0.010$；但 $H_3$ 的 $P=0.030$ 又超过新的 $\alpha/2=0.025$。例 C 四个全拒绝：每次回收都把下一个门槛抬高，$0.0125\to0.0167\to0.025\to0.05$。注意总权重始终是 $\alpha$：回收不是「凭空造出错误率」，只是把已拒绝节点不再需要的预算转给仍在检验的节点。

### 20.5.3 层次终点：门控与回退

有些终点天然有顺序：主要 → 次要 → 三级。这时不需要 Holm 的「按 P 值排序」，而是按临床重要性排序。COPD 试验是一个例子：

1. 主要：全因死亡时间；
2. 次要：首次 COPD 加重时间；
3. 三级：COPD 加重次数。

#### 门控程序（gatekeeping）

最简单的方式是**串联门控**：

- 检验 $H_1$ 于水平 $\alpha$；
- 只有当 $H_1$ 被拒绝时，才检验 $H_2$ 于水平 $\alpha$；
- 只有当 $H_1,H_2$ 都被拒绝时，才检验 $H_3$ 于水平 $\alpha$。

一般地，拒绝 $H_j$ 需要 $H_1,\ldots,H_{j-1}$ 都已被拒绝，且 $P_j\le\alpha$。

**FWER 证明。** 令 $j^*$ 是最小的真假设下标。族错误发生当且仅当 $H_{j^*}$ 被拒绝（因为所有更早的假设都为假，拒绝它们不是错误；所有更晚的假设若为真，其检验被 $H_{j^*}$ 阻断）。而 $H_{j^*}$ 被拒绝要求 $P_{j^*}\le\alpha$，概率至多 $\alpha$。

**CTP 等价。** 对交集假设 $H_J$，令 $j^*=\min\{j\in J\}$，规定 $H_J$ 在 $P_{j^*}\le\alpha$ 时被拒绝。若 $H_J$ 为真，则 $H_{j^*}$ 为真，故拒绝概率 $\le\alpha$。按 CTP，拒绝 $H_j$ 需要所有包含 $j$ 的 $H_J$ 被拒绝；这正好等价于 $P_1,\ldots,P_j$ 都 $\le\alpha$，即门控程序。

#### 回退程序（fallback）

门控太严：若 $H_1$ 不显著，后面的终点一律不能检验。**回退**把一小部分 $\alpha$ 预留出来，让后面的假设即使在前面的假设失败时也能检验。原书图 20.4 的 $p=3$ 结构是：

- $H_1$ 分到 $(1-\epsilon_1-\epsilon_2)\alpha$；
- $H_2$ 分到 $\epsilon_1\alpha$；
- $H_3$ 分到 $\epsilon_2\alpha$；
- 边 $H_1\to H_2$ 与 $H_2\to H_3$ 的权重都是 1。

于是：

- $H_1$ 在 $(1-\epsilon_1-\epsilon_2)\alpha$ 检验；
- $H_2$ 先在 $\epsilon_1\alpha$ 检验；若 $H_1$ 被拒绝，它的全部权重也传给 $H_2$，所以 $H_2$ 的水平变成 $\epsilon_1\alpha+(1-\epsilon_1-\epsilon_2)\alpha$；
- $H_3$ 先在 $\epsilon_2\alpha$ 检验；若 $H_2$ 被拒绝，它的全部累计权重传给 $H_3$。

**FWER 证明**分三种情形：$H_1$ 真；$H_1$ 假、$H_2$ 真；$H_1,H_2$ 假、$H_3$ 真。每种情形下，真假设可用的总 $\alpha$ 不超过 $\alpha$，细节留作练习 20.9。

**门控与回退的区别**：门控是「全有或全无」的预算传递；回退是「先留一小份给后面，前面成功了再把剩下的传下去」。前者更保守，后者更灵活，但都需要预先在方案中写清楚 $\epsilon_1,\epsilon_2$。

### 交互演示：图 20.2　门控与回退的 $\alpha$ 账本

```html
<div class="viz" data-viz>
  <div class="viz-head">
    <p class="viz-title">图 20.2　门控与回退的 $\alpha$ 账本</p>
    <p class="viz-sub">同一组 P 值，两种预算规则。门控只在前面显著时才把整个 $\alpha$ 传下去；回退先给后面留 $\epsilon_1\alpha,\epsilon_2\alpha$。数据为教学构造。</p>
  </div>
  <div class="viz-body">
    <div class="viz-controls">
      <div class="ctl">
        <label for="f202-e1">$\epsilon_1$ <output id="f202-e1o">0.10</output></label>
        <input type="range" id="f202-e1" min="0" max="0.4" step="0.01" value="0.10">
      </div>
      <div class="ctl">
        <label for="f202-e2">$\epsilon_2$ <output id="f202-e2o">0.05</output></label>
        <input type="range" id="f202-e2" min="0" max="0.4" step="0.01" value="0.05">
      </div>
      <div class="ctl">
        <label for="f202-p1">$P_1$ <output id="f202-p1o">0.080</output></label>
        <input type="range" id="f202-p1" min="0" max="0.2" step="0.001" value="0.080">
      </div>
      <div class="ctl">
        <label for="f202-p2">$P_2$ <output id="f202-p2o">0.004</output></label>
        <input type="range" id="f202-p2" min="0" max="0.2" step="0.001" value="0.004">
      </div>
      <div class="ctl">
        <label for="f202-p3">$P_3$ <output id="f202-p3o">0.002</output></label>
        <input type="range" id="f202-p3" min="0" max="0.2" step="0.001" value="0.002">
      </div>
    </div>
    <div id="f202"></div>
    <div class="viz-readout" id="f202-readout"></div>
    <div class="viz-legend">
      <span class="item"><span class="swatch" style="background:var(--series-3)"></span>拒绝</span>
      <span class="item"><span class="swatch" style="background:var(--series-2)"></span>不拒绝</span>
      <span class="item"><span class="swatch" style="background:var(--surface-2);border:1px solid var(--line)"></span>未检验</span>
    </div>
  </div>
</div>
<script>
(function () {
  function init() {
    var host = document.getElementById("f202");
    var ro = document.getElementById("f202-readout");
    var e1 = document.getElementById("f202-e1");
    var e2 = document.getElementById("f202-e2");
    var p1 = document.getElementById("f202-p1");
    var p2 = document.getElementById("f202-p2");
    var p3 = document.getElementById("f202-p3");
    if (!host || !e1) return;
    var alpha = 0.05;

    function fmt(x) { return x.toFixed(4); }
    function cell(txt, kind) {
      var bg = kind === "rej" ? "var(--series-3)" :
               kind === "nrej" ? "var(--series-2)" :
               kind === "na" ? "var(--surface-2)" : "transparent";
      var fg = kind === "na" ? "var(--ink-3)" : "#fff";
      return '<td style="padding:5px 8px;text-align:center;background:' + bg +
        ';color:' + fg + ';border:1px solid var(--line)">' + txt + '</td>';
    }

    function draw() {
      var a = +e1.value, b = +e2.value;
      if (a + b > 0.8) { b = 0.8 - a; e2.value = b; }
      var P = [+p1.value, +p2.value, +p3.value];
      document.getElementById("f202-e1o").textContent = a.toFixed(2);
      document.getElementById("f202-e2o").textContent = b.toFixed(2);
      document.getElementById("f202-p1o").textContent = P[0].toFixed(3);
      document.getElementById("f202-p2o").textContent = P[1].toFixed(3);
      document.getElementById("f202-p3o").textContent = P[2].toFixed(3);

      // Gatekeeping
      var g1 = alpha;
      var g1r = P[0] <= g1;
      var g2r = g1r && P[1] <= alpha;
      var g3r = g2r && P[2] <= alpha;

      // Fallback
      var w1 = (1 - a - b) * alpha, w2 = a * alpha, w3 = b * alpha;
      var f1r = P[0] <= w1;
      var a2 = w2 + (f1r ? w1 : 0);
      var f2r = P[1] <= a2;
      var a3 = w3 + (f2r ? a2 : 0);
      var f3r = P[2] <= a3;

      function dec(ok, tested) {
        if (!tested) return cell("未检验", "na");
        return cell(ok ? "拒绝" : "不拒绝", ok ? "rej" : "nrej");
      }

      var html = '<table style="width:100%;border-collapse:collapse;font-size:.9rem">' +
        '<thead><tr><th style="text-align:left;padding:6px">假设</th>' +
        '<th>门控 α</th><th>门控决定</th><th>回退 α</th><th>回退决定</th></tr></thead><tbody>' +
        '<tr><td style="padding:6px">H1</td><td style="text-align:center">' + fmt(g1) + '</td>' +
        dec(g1r, true) + '<td style="text-align:center">' + fmt(w1) + '</td>' + dec(f1r, true) + '</tr>' +
        '<tr><td style="padding:6px">H2</td><td style="text-align:center">' +
        (g1r ? fmt(alpha) : "—") + '</td>' + dec(g2r, g1r) +
        '<td style="text-align:center">' + fmt(a2) + '</td>' + dec(f2r, true) + '</tr>' +
        '<tr><td style="padding:6px">H3</td><td style="text-align:center">' +
        (g2r ? fmt(alpha) : "—") + '</td>' + dec(g3r, g2r) +
        '<td style="text-align:center">' + fmt(a3) + '</td>' + dec(f3r, true) + '</tr>' +
        '</tbody></table>';
      host.innerHTML = html;

      ro.innerHTML = '门控：H1 ' + (g1r ? "过" : "不过") + '，H2 ' + (g2r ? "过" : (g1r ? "不过" : "未检验")) +
        '，H3 ' + (g3r ? "过" : (g2r ? "不过" : "未检验")) + '。' +
        '回退：H1 的 α=' + fmt(w1) + '，H2 累计 α=' + fmt(a2) + '，H3 累计 α=' + fmt(a3) +
        '。回退允许后面的假设在前面的假设失败时仍被检验，代价是 H1 的初始预算被削小。';
    }

    [e1, e2, p1, p2, p3].forEach(function (el) { el.addEventListener("input", draw); });
    draw();
  }
  (window.__viz = window.__viz || []).push(init);
})();
</script>
```

**读图提示**：默认值 $P=(0.080,0.004,0.002)$，$\epsilon_1=0.10$，$\epsilon_2=0.05$。门控下 $H_1$ 的 $P=0.080>0.05$，所以 $H_2,H_3$ 根本不被检验；回退下 $H_1$ 在 $0.0425$ 上失败，但 $H_2$ 在 $0.005$ 上显著、$H_3$ 在 $0.0075$ 上显著，两个都能拒绝。把 $\epsilon_1,\epsilon_2$ 调大，回退的「后门」更宽，但 $H_1$ 的预算更小；把 $P_1$ 调到 $0.04$ 以下，门控也能启动。这个取舍就是方案设计时要写清楚的。

### 20.5.4 多个主要终点与一个次要终点

更复杂的结构可以把「平行」与「层次」组合起来。原书图 20.5 是两主要 + 一次要：

- $H_1,H_2$ 是主要终点，各分到 $\alpha/2$；
- $H_3$ 是次要终点；
- 若 $H_1,H_2$ 中只有一个被拒绝，$H_3$ 在 $\alpha/2$ 检验；
- 若两个都被拒绝，$H_3$ 在 $\alpha$ 检验。

对应的 CTP 交集检验是：

| 交集假设 | 拒绝条件 |
|---|---|
| $H_1$ | $P_1\le\alpha/2$ |
| $H_2$ | $P_2\le\alpha/2$ |
| $H_3$ | $P_3\le\alpha$ |
| $H_{12}$ | $\min(P_1,P_2)\le\alpha/2$ |
| $H_{13}$ | $\min(P_1,P_3)\le\alpha/2$ |
| $H_{23}$ | $\min(P_2,P_3)\le\alpha/2$ |
| $H_{123}$ | $\min(P_1,P_2)\le\alpha/2$ |

注意 $H_{123}$ 的检验只用 $P_1,P_2$：因为 $H_3$ 是次要终点，交集 $H_1\cap H_2\cap H_3$ 为真时，$H_1\cap H_2$ 必为真；对 $H_1\cap H_2$ 用 $\alpha/2$ 的 Bonferroni 就足以控制这个交集。这也解释了为什么 $H_3$ 的检验可以「等到」主要终点之后再谈。

**更多的回收。** 图 20.5 的结构还有改进空间：若 $H_1$ 被拒绝而 $H_2$ 没有，$H_2$ 其实可以从 $H_3$ 的检验中「借」回一些错误率。原书图 20.6 增加了两条反向边：

- 若 $P_1\le\alpha/2$ 且 $P_3\le\alpha/2$，则 $H_2$ 在 $\alpha$ 检验（而不是 $\alpha/2$）；
- 若 $P_2\le\alpha/2$ 且 $P_3\le\alpha/2$，则 $H_1$ 在 $\alpha$ 检验。

这相当于把 $H_3$ 的部分错误率回传给尚未拒绝的主要终点。图 20.7 则先在两个主要终点之间回收，再把剩余部分传给 $H_3$：虚线表示一半 $\alpha$ 经 $H_1\to H_2\to H_3$ 流动，实线表示另一半经 $H_2\to H_1\to H_3$ 流动。

> **教学补充**：这些图不是「画着好看」。每个节点上的数字就是它当前的显著性水平；每条边上的分数就是该节点被拒绝时预算的分配比例。设计网络时有两个守恒条件：所有节点权重之和为 $\alpha$；每个节点的出边权重之和为 1。只要满足这两条，并按「拒绝—移除—分配」的顺序执行，FWER 就被控制。Bretz–Maurer–Brannath–Posch (2009) 与 Burman–Sonesson–Guilbaud (2009) 给出了完整证明。

### 20.5.5 一般网络

原书图 20.8 是一个更一般的例子：

- $H_1,H_2,H_3$ 是三个主要终点，初始权重 $w_1\alpha,w_2\alpha,w_3\alpha$，$w_1+w_2+w_3=1$；
- $H_4,H_5$ 是次要终点，只有当 $H_1$ 或 $H_2$ 被拒绝时才进入检验；
- $H_6$ 是次要终点，只有当 $H_3$ 被拒绝时才进入检验；
- $H_7$ 是三级终点，与 $H_4,H_5$ 相连；
- $H_8$ 是三级终点，与 $H_6$ 相连。

图算法的执行顺序是：

1. 检验当前权重非零的节点；
2. 若某节点被拒绝，删除它，把它的权重沿出边分给邻节点；
3. 若某节点没有入边、且所有前驱都被拒绝，它才「激活」；
4. 重复，直到没有新的拒绝。

实际计算时，图的规模一大，手算就不现实；但结构本身仍然是「预先写进方案」的。监管沟通的关键不是图有多复杂，而是每个节点的 $\alpha$、每条边的权重、以及检验顺序都能在方案中复现。

---

## 20.6 Simes CTP 与 Wright 简化

### 20.6.1 $p=4$ 的例子

设 $p=4$，P 值恰好随下标递增：

$$
P_1=0.012,\quad P_2=0.020,\quad P_3=0.030,\quad P_4=0.080,
\qquad \alpha=0.05.
$$

若用 Bonferroni CTP（即 Holm），只有 $P_1<0.05/4=0.0125$，所以只拒绝 $H_1$。若用 Simes CTP，情况不同。

要拒绝 $H_1$，需要所有包含 1 的交集假设都被拒绝。按定义，有 $2^{3}=8$ 个这样的交集：$H_1,H_{12},H_{13},H_{14},H_{123},H_{124},H_{134},H_{1234}$。但 Wright (1992) 指出，不必逐个检查：对每个「大小」$m$，只需检查最具挑战性的那个，也就是把最大的 $m-1$ 个其他 P 值放进来。对 $H_1$：

- 大小 1：$H_1$，Simes P $=0.012$；
- 大小 2：$H_{14}$（不是 $H_{12}$ 或 $H_{13}$），Simes P $=\min(2\times0.012,0.080)=0.024$；
- 大小 3：$H_{134}$，Simes P $=\min(3\times0.012,\ 3\times0.030/2,\ 0.080)=0.036$；
- 大小 4：$H_{1234}$，Simes P $=\min(0.048,0.040,0.040,0.080)=0.040$。

四个都 $\le0.05$，所以 $H_1$ 被拒绝。对 $H_2$，类似地检查 $H_2,H_{24},H_{234},H_{1234}$，得到 $0.020,0.040,0.045,0.040$，也都 $\le0.05$，所以 $H_2$ 也被拒绝。

对 $H_3$，需要检查 $H_3,H_{34},H_{134},H_{1234}$，得到 $0.030,0.060,0.036,0.040$。其中 $H_{34}$ 的 Simes P $=0.060>0.05$，所以 $H_3$ 不能被拒绝。对 $H_4$，$H_{34}$ 同样挡路，$H_4$ 也不能拒绝。

表 20.1 列出了这些「关键交集」的 Simes P 值。注意表中没有 $H_{12},H_{13},H_{23},H_{123},H_{124}$：它们要么被更大的交集支配，要么不是最具挑战性的那个。

| 交集假设 | $mP_{(j)}/j$ | Simes P |
|---|---|---|
| $H_1$ | 0.012 | 0.012 |
| $H_2$ | 0.020 | 0.020 |
| $H_3$ | 0.030 | 0.030 |
| $H_4$ | 0.080 | 0.080 |
| $H_{14}$ | 0.024, 0.080 | 0.024 |
| $H_{24}$ | 0.040, 0.080 | 0.040 |
| $H_{34}$ | 0.060, 0.080 | 0.060 |
| $H_{134}$ | 0.036, 0.045, 0.080 | 0.036 |
| $H_{234}$ | 0.060, 0.045, 0.080 | 0.045 |
| $H_{1234}$ | 0.048, 0.040, 0.040, 0.080 | 0.040 |

### 20.6.2 Wright 简化为什么成立

设 $P_1\le\cdots\le P_p$，固定 $j$ 与交集大小 $m$。在所有包含 $j$、大小为 $m$ 的子集 $J$ 中，Simes P 值

$$
\min_{i=1,\ldots,m}\frac{mP_{(i)}(J)}{i}
$$

在 $J$ 包含的 P 值「越大」时越大。原因是：把 $J$ 中某个较小的 P 值换成 $J$ 外某个较大的 P 值，排序后的每个 $P_{(i)}$ 都不会变小，因此每一项 $mP_{(i)}/i$ 都不会变小，最小值也不会变小。所以最具挑战性的子集，就是包含 $j$ 与「最大的 $m-1$ 个其他 P 值」的那个。对每个 $m=1,\ldots,p$ 只需检查一个子集，总共 $p$ 个，而不是 $2^{p-1}$ 个。

这就是为什么表 20.1 只有 10 行，而不是 15 行；也是为什么 Simes CTP 的计算量是 $O(p^2)$，而不是指数级。

### 20.6.3 调整 P 值

把「拒绝」反演成「最小的 $\alpha$」，就得到**调整 P 值**。对 Simes CTP，$H_j$ 的调整 P 值是所有包含 $j$ 的交集假设的 Simes P 值的最大值：

$$
\tilde P_j=\max_{J:\,j\in J}\tilde P_J,
\qquad
\tilde P_J=\min_{i=1,\ldots,|J|}\frac{|J|P_{(i)}(J)}{i}.
$$

在例子里：

$$
\begin{aligned}
\tilde P_1&=\max(0.012,0.024,0.036,0.040)=0.040,\\
\tilde P_2&=\max(0.020,0.040,0.045,0.040)=0.045,\\
\tilde P_3&=\max(0.030,0.060,0.045,0.040)=0.060,\\
\tilde P_4&=\max(0.080,0.060,0.045,0.040)=0.080.
\end{aligned}
$$

与 Bonferroni 的 $4P_j=(0.048,0.080,0.120,0.320)$、Holm 的 $(0.048,0.060,0.060,0.080)$ 相比，Simes CTP 的调整 P 值在 $H_1,H_2$ 上更小，因此更有力。表 20.2 汇总了这三种方法。

| 假设 | $P_{(j)}$ | Bonferroni | Holm | CTP with Simes |
|---|---|---|---|---|
| $H_1$ | 0.012 | 0.048 | 0.048 | 0.040 |
| $H_2$ | 0.020 | 0.080 | 0.060 | 0.045 |
| $H_3$ | 0.030 | 0.120 | 0.060 | 0.060 |
| $H_4$ | 0.080 | 0.320 | 0.080 | 0.080 |

当每种方法都写成 CTP 时，可以推出功效排序

$$
\text{CTP with Simes} > \text{Holm} > \text{Bonferroni}.
$$

这不是说 Simes 永远最好：它要求正相关。若终点之间不能论证正相关，Holm 是更稳健的选择。

> **作者观点**：Wright 简化与调整 P 值是「把 CTP 从定义变成算法」的关键。没有它们，Simes CTP 只是一个存在性定理；有了它们，才能在 $p$ 较大的实际试验中计算。

---

## 20.7 调整 P 值

### 20.7.1 定义

设某多重程序在 FWER 水平 $\alpha$ 下拒绝 $H_j$。$H_j$ 的**调整 P 值**（adjusted P-value）$\tilde P_j$ 是使该程序刚好拒绝 $H_j$ 的最小 $\alpha$。因此，$\tilde P_j$ 可以直接与任何给定的 $\alpha$ 比较：

$$
H_j\text{ 被拒绝}\quad\Longleftrightarrow\quad \tilde P_j\le\alpha.
$$

调整 P 值不是「$H_j$ 为真的概率」，也不是原始 P 值的某种概率变换；它是**程序反演**得到的显著性尺度。它的好处是：不同假设、不同程序可以在同一把尺子上比较。

### 20.7.2 Bonferroni 与 Holm

Bonferroni 的调整 P 值最简单：

$$
\tilde P_j=pP_j.
$$

Holm 的调整 P 值有递推形式。把 P 值排序为 $P_{(1)}\le\cdots\le P_{(p)}$，对应假设 $H_{(1)},\ldots,H_{(p)}$。要拒绝 $H_{(j)}$，需要 $H_{(1)},\ldots,H_{(j-1)}$ 都已被拒绝，且

$$
P_{(j)}\le\frac{\alpha}{p-j+1}.
$$

因此最小的 $\alpha$ 是

$$
\tilde P_{(1)}=pP_{(1)},
\qquad
\tilde P_{(j)}=\max\left\{\tilde P_{(j-1)},\ (p-j+1)P_{(j)}\right\},
\quad j=2,\ldots,p.
\tag{20.7.1}
$$

在表 20.1 的例子里：

$$
\begin{aligned}
\tilde P_{(1)}&=4\times0.012=0.048,\\
\tilde P_{(2)}&=\max(0.048,\ 3\times0.020)=0.060,\\
\tilde P_{(3)}&=\max(0.060,\ 2\times0.030)=0.060,\\
\tilde P_{(4)}&=\max(0.060,\ 1\times0.080)=0.080.
\end{aligned}
$$

若规定 FWER 为 $0.05$，只有 $H_1$ 显著，与前面的分析一致。

### 20.7.3 Hochberg 的逐步上升

Holm 是**逐步下降**（step-down）：从最小的 P 值开始，遇到第一个不满足就停止。Hochberg (1988) 提出**逐步上升**（step-up）：从最大的 P 值开始，找到最大的 $j'$ 使得

$$
P_{(j)}\le\frac{\alpha}{p-j+1},
\tag{20.2}
$$

然后拒绝 $H_{(1)},\ldots,H_{(j')}$。若没有这样的 $j'$，一个也不拒绝。

在 $p=5$、$\alpha=0.05$、$P=(0.011,0.012,0.036,0.039,0.410)$ 的例子里（表 20.3）：

- $j=5$：$0.410\le0.05$？否；
- $j=4$：$0.039\le0.025$？否；
- $j=3$：$0.036\le0.0167$？否；
- $j=2$：$0.012\le0.0125$？是。

所以 $j'=2$，拒绝 $H_{(1)},H_{(2)}$。Bonferroni 在这个例子里一个也不拒绝（所有 P 都大于 $0.01$）。

Hochberg 的调整 P 值是

$$
\tilde P_{(j)}=\min_{k\ge j}(p-k+1)P_{(k)}.
$$

它与 Holm 的差别是「取后缀最小值」而不是「取前缀最大值」。在独立或正相关（PRDS）下，Hochberg 比 Holm 更有力；在任意依赖下，Hochberg 不一定控制 FWER，而 Holm 总是控制。实际方案中若不能论证正相关，Holm 更安全。

> **教学补充**：Hochberg 的 step-up 逻辑容易被误解为「从大到小逐个检验」。正确的读法是：先找**最大的**满足条件的 $j'$，然后**一次性**拒绝前 $j'$ 个。中间的 $j$ 不满足条件并不妨碍它被拒绝——只要后面有更大的 $j'$ 满足。这一点在 BH 中同样重要。

---

## 20.8 若干假设族的层次检验

### 20.8.1 家族之间的门控

有时假设天然分成几个**家族**（families）：$F_1$ 是主要终点，$F_2$ 是次要终点，$F_3$ 是三级终点。原书图 20.9 用一条链表示：

$$
F_1 \xrightarrow{1} F_2 \xrightarrow{1} F_3 \to\cdots
$$

有两种处理方式。

**(a) 全有或全无。** 若方案规定「$F_\ell$ 中所有假设都被拒绝，才考虑 $F_{\ell+1}$」，则：

- 每个家族内部用一个 FWER 为 $\alpha$ 的 MCP（Bonferroni、Holm、Simes CTP 等）；
- 若 $F_\ell$ 全部被拒绝，整个 $\alpha$ 传给 $F_{\ell+1}$；
- 若 $F_\ell$ 中有一个没被拒绝，过程停止，$F_{\ell+1}$ 不检验。

这时，$F_{\ell+1}$ 中任何假设的调整 P 值至少等于 $F_\ell$ 中最大的调整 P 值。因为要越过家族门槛，必须先越过前面所有假设。

**(b) 部分传递。** 更一般地，图网络是 CTP 的特例，其交集检验用**加权 Bonferroni**。注意：在这个框架里不能随便换成 Simes 交集检验；图的合法性依赖于加权 Bonferroni 的并集界。若 $F_\ell$ 中只有部分假设被拒绝，它们的显著性水平可以传给 $F_{\ell+1}$。Holm 可以表示成图，所以可以在这个框架中使用。

原书图 20.10 是一个例子：$F_1$ 只有一个主要假设 $H_1$，$F_2$ 有三个次要假设 $H_2,H_3,H_4$。$H_1$ 在 $\alpha$ 检验；若拒绝，整个 $\alpha$ 传给 $F_2$，$F_2$ 内部再用 Bonferroni、Holm 或 Simes CTP。

### 20.8.2 一个容易忽略的点

家族结构不是「事后把显著的挑出来」的借口。它必须在方案中预先规定：哪些假设属于哪个家族、家族之间是全有或全无还是部分传递、家族内部用什么 MCP。否则，所谓的「层次检验」只是把数据 dredging 包装成一张图。

> **作者观点**：图网络的价值在于把「先验的临床重要性」与「错误率的分配」绑定在一起。一个节点分到多少 $\alpha$，就是它在方案中被赋予多少「证据预算」。这比事后争论「这个终点重不重要」要可审计得多。

---

## 20.9 FDR 与 BH：当终点很多时

### 20.9.1 为什么需要 FDR

有些研究有几十个终点：一项创伤性脑损伤的 Ⅱ 期康复试验可能有 30 多个评估量表，涵盖临床、心理、躯体与生活质量。若用 FWER，每个假设的阈值可能小到 $0.05/30\approx0.0017$，即使某个终点真的有效，也很难显著。

Benjamini & Hochberg (1995) 提出**错误发现率**（false discovery rate, FDR）：

$$
\mathrm{FDR}=\mathbb E\left[\frac{V}{\max(R,1)}\right],
$$

其中 $V$ 是被错误拒绝的真原假设数，$R$ 是总拒绝数。若 $R=0$，规定 $V/\max(R,1)=0$。FWER 控制的是「至少一个假阳性」的概率；FDR 控制的是「在所有宣称的阳性中，假阳性占多大比例」的期望。

FDR 适合**探索性**试验：当终点很多、且后续还有确证性试验时，允许一定比例的假阳性可以换取更高的发现功效。确证性试验、注册宣称、说明书标签仍然需要 FWER。

### 20.9.2 BH 程序

把 P 值排序为 $P_{(1)}\le\cdots\le P_{(p)}$，对应假设 $H_{(1)},\ldots,H_{(p)}$。给定 FDR 水平 $d\in(0,1)$，定义

$$
j'=\max\left\{j:\ P_{(j)}\le\frac{dj}{p}\right\}.
\tag{20.3}
$$

若没有 $j$ 满足，$j'=0$，不拒绝任何假设；否则拒绝 $H_{(1)},\ldots,H_{(j')}$。

BH 在独立性下控制 FDR 于 $d$；Benjamini & Yekutieli (2001) 把条件放宽到正依赖（PRDS），与 Simes 的有效性条件类似。

### 20.9.3 表 20.3 的例子

设 $p=5$，$\alpha=d=0.05$，P 值为

$$
0.011,\ 0.012,\ 0.036,\ 0.039,\ 0.410.
$$

| $j$ | $P_{(j)}$ | Bonferroni $\alpha/p$ | Hochberg $\alpha/(p-j+1)$ | BH $dj/p$ |
|---|---|---|---|---|
| 1 | 0.011 | 0.010 | 0.0100 | 0.010 |
| 2 | 0.012 | 0.010 | 0.0125 | 0.020 |
| 3 | 0.036 | 0.010 | 0.0167 | 0.030 |
| 4 | 0.039 | 0.010 | 0.0250 | 0.040 |
| 5 | 0.410 | 0.010 | 0.0500 | 0.050 |

- **Bonferroni**：没有 P 值 $\le0.010$，一个也不拒绝。
- **Hochberg**：$j'=2$（$0.012\le0.0125$），拒绝 $H_{(1)},H_{(2)}$。
- **BH**：$j'=4$（$0.039\le0.040$），拒绝 $H_{(1)},\ldots,H_{(4)}$。

注意 $P_{(3)}=0.036$ 不满足 $j=3$ 的 BH 临界值 $0.030$，但它仍然被拒绝，因为 $j'=4$ 覆盖了它。这不是错误：BH 是 step-up，先找最大的满足者，再一次性拒绝前面的所有假设。它控制的是 FDR，不是 FWER；允许在四个宣称中有一个假阳性，只要期望比例不超过 $d$。

### 20.9.4 BH 与 Hochberg 的关系

Hochberg 的临界值是 $\alpha/(p-j+1)$，BH 的是 $dj/p$。当 $d=\alpha$ 时：

- $j=1$：两者都是 $\alpha/p$；
- $j=p$：两者都是 $\alpha$；
- $2\le j\le p-1$：BH 的临界值更高（因为 $j/p > 1/(p-j+1)$ 等价于 $j(p-j+1)>p$，对中间的 $j$ 成立）。

所以 BH 的拒绝集合总是包含 Hochberg 的；但 BH 控制 FDR，Hochberg 控制 FWER。两者不是同一个错误度量下的竞争关系。

> **教学补充**：若 P 值之间存在任意依赖，BH 不一定控制 FDR。Benjamini–Yekutieli 修正把 $d$ 换成
> $$
> d_{\mathrm{BY}}=\frac{d}{\sum_{j=1}^p 1/j},
> $$
> 从而在任意依赖下控制 FDR。这个修正比 BH 保守，但在无法论证正依赖时是稳妥的退路。原书没有展开 BY，这里作为延伸。

### 交互演示：图 20.3　五种程序的调整 P 值与拒绝集合

```html
<div class="viz" data-viz>
  <div class="viz-head">
    <p class="viz-title">图 20.3　五种程序的调整 P 值与拒绝集合</p>
    <p class="viz-sub">拖动四个原始 P 值与 $\alpha$，比较 Bonferroni、Holm、Simes CTP、Hochberg、BH 的调整 P 值与拒绝集合。默认值复现表 20.2；数据为教学构造。</p>
  </div>
  <div class="viz-body">
    <div class="viz-controls">
      <div class="ctl">
        <label for="f203-p1">$P_1$ <output id="f203-p1o">0.012</output></label>
        <input type="range" id="f203-p1" min="0.001" max="0.2" step="0.001" value="0.012">
      </div>
      <div class="ctl">
        <label for="f203-p2">$P_2$ <output id="f203-p2o">0.020</output></label>
        <input type="range" id="f203-p2" min="0.001" max="0.2" step="0.001" value="0.020">
      </div>
      <div class="ctl">
        <label for="f203-p3">$P_3$ <output id="f203-p3o">0.030</output></label>
        <input type="range" id="f203-p3" min="0.001" max="0.2" step="0.001" value="0.030">
      </div>
      <div class="ctl">
        <label for="f203-p4">$P_4$ <output id="f203-p4o">0.080</output></label>
        <input type="range" id="f203-p4" min="0.001" max="0.2" step="0.001" value="0.080">
      </div>
      <div class="ctl">
        <label for="f203-a">$\alpha$ <output id="f203-ao">0.050</output></label>
        <input type="range" id="f203-a" min="0.005" max="0.10" step="0.005" value="0.05">
      </div>
    </div>
    <div id="f203" style="overflow-x:auto"></div>
    <div class="viz-readout" id="f203-readout"></div>
    <div class="viz-legend">
      <span class="item"><span class="swatch" style="background:var(--accent-soft);border:1px solid var(--accent)"></span>调整 P ≤ α（拒绝）</span>
      <span class="item"><span class="swatch" style="background:var(--surface-2)"></span>调整 P > α（不拒绝）</span>
    </div>
  </div>
</div>
<script>
(function () {
  function init() {
    var host = document.getElementById("f203");
    var ro = document.getElementById("f203-readout");
    var ids = ["f203-p1", "f203-p2", "f203-p3", "f203-p4"];
    var outs = ["f203-p1o", "f203-p2o", "f203-p3o", "f203-p4o"];
    var aEl = document.getElementById("f203-a");
    if (!host || !aEl) return;
    var m = 4;

    function order(p) {
      return p.map(function (v, i) { return i; }).sort(function (i, j) { return p[i] - p[j]; });
    }
    function simes(arr) {
      var s = arr.slice().sort(function (a, b) { return a - b; });
      var best = 1;
      for (var i = 0; i < s.length; i++) best = Math.min(best, s.length * s[i] / (i + 1));
      return Math.min(1, best);
    }
    function adjBonf(p) { return p.map(function (x) { return Math.min(1, m * x); }); }
    function adjHolm(p) {
      var o = order(p), out = new Array(m), run = 0;
      for (var j = 0; j < m; j++) {
        var i = o[j];
        run = Math.max(run, (m - j) * p[i]);
        out[i] = Math.min(1, run);
      }
      return out;
    }
    function adjSimes(p) {
      var out = [];
      for (var j = 0; j < m; j++) {
        var worst = 0;
        for (var mask = 1; mask < (1 << m); mask++) {
          if (!(mask & (1 << j))) continue;
          var arr = [];
          for (var i = 0; i < m; i++) if (mask & (1 << i)) arr.push(p[i]);
          worst = Math.max(worst, simes(arr));
        }
        out.push(Math.min(1, worst));
      }
      return out;
    }
    function adjHoch(p) {
      var o = order(p), out = new Array(m), run = 1;
      for (var j = m - 1; j >= 0; j--) {
        var i = o[j];
        run = Math.min(run, (m - j) * p[i]);
        out[i] = Math.min(1, run);
      }
      return out;
    }
    function adjBH(p) {
      var o = order(p), out = new Array(m), run = 1;
      for (var j = m - 1; j >= 0; j--) {
        var i = o[j];
        run = Math.min(run, m * p[i] / (j + 1));
        out[i] = Math.min(1, run);
      }
      return out;
    }

    function draw() {
      var p = ids.map(function (id) { return +document.getElementById(id).value; });
      var alpha = +aEl.value;
      ids.forEach(function (id, i) {
        document.getElementById(outs[i]).textContent = (+document.getElementById(id).value).toFixed(3);
      });
      document.getElementById("f203-ao").textContent = alpha.toFixed(3);

      var methods = [
        ["Bonferroni", adjBonf(p)],
        ["Holm", adjHolm(p)],
        ["Simes CTP", adjSimes(p)],
        ["Hochberg", adjHoch(p)],
        ["BH (d=α)", adjBH(p)]
      ];

      var html = '<table style="width:100%;border-collapse:collapse;font-size:.88rem">' +
        '<thead><tr><th style="text-align:left;padding:6px">方法</th>' +
        ['H1', 'H2', 'H3', 'H4'].map(function (h) { return '<th style="padding:6px">' + h + '</th>'; }).join("") +
        '<th style="padding:6px">拒绝</th></tr></thead><tbody>';
      methods.forEach(function (row) {
        var rej = [];
        html += '<tr><td style="padding:6px;font-weight:600">' + row[0] + '</td>';
        row[1].forEach(function (q, i) {
          var hit = q <= alpha + 1e-12;
          if (hit) rej.push("H" + (i + 1));
          html += '<td style="padding:6px;text-align:center;background:' +
            (hit ? "var(--accent-soft)" : "var(--surface-2)") +
            ';border:1px solid var(--line);font-variant-numeric:tabular-nums">' +
            q.toFixed(3) + (hit ? ' <span style="color:var(--accent)">✓</span>' : '') + '</td>';
        });
        html += '<td style="padding:6px;text-align:center">' + (rej.length ? rej.join(", ") : "—") + '</td></tr>';
      });
      html += '</tbody></table>';
      host.innerHTML = html;

      ro.innerHTML = '原始 P：(' + p.map(function (x) { return x.toFixed(3); }).join(", ") +
        ')，α=' + alpha.toFixed(3) + '。Bonferroni 与 Holm 只在第一个 P 值足够小时启动；' +
        'Simes CTP 利用交集结构，Hochberg 与 BH 从大到小找 cutoff。BH 控制 FDR，' +
        '在同一个 α 下通常比 FWER 程序多拒绝。';
    }

    ids.concat(["f203-a"]).forEach(function (id) {
      document.getElementById(id).addEventListener("input", draw);
    });
    draw();
  }
  (window.__viz = window.__viz || []).push(init);
})();
</script>
```

**读图提示**：默认值下，Bonferroni 与 Holm 只拒绝 $H_1$，Simes CTP 拒绝 $H_1,H_2$，Hochberg 只拒绝 $H_1$，BH 拒绝 $H_1,H_2,H_3$。把 $P_4$ 拉到 $0.04$ 以下，BH 可能拒绝全部四个；把 $P_2$ 拉到 $0.05$ 以上，Holm 与 Simes CTP 都会退回到只拒绝 $H_1$。注意 Hochberg 与 BH 的差别只在中间几个临界值，但足以改变拒绝集合。

### 交互演示：图 20.4　FWER 与 FDR 的临界值

```html
<div class="viz" data-viz>
  <div class="viz-head">
    <p class="viz-title">图 20.4　Bonferroni、Hochberg 与 BH 的临界值</p>
    <p class="viz-sub">横轴是排序后的假设 $j$，纵轴是临界值；圆点是表 20.3 的 $P_{(j)}$。调整 $\alpha$ 与 $d$，看三条临界线如何移动、拒绝集合如何变化。原书表 20.3 数据。</p>
  </div>
  <div class="viz-body">
    <div class="viz-controls">
      <div class="ctl">
        <label for="f204-a">$\alpha$（Hochberg/Bonferroni） <output id="f204-ao">0.050</output></label>
        <input type="range" id="f204-a" min="0.01" max="0.10" step="0.005" value="0.05">
      </div>
      <div class="ctl">
        <label for="f204-d">$d$（BH） <output id="f204-do">0.050</output></label>
        <input type="range" id="f204-d" min="0.01" max="0.20" step="0.01" value="0.05">
      </div>
    </div>
    <div id="f204"></div>
    <div class="viz-readout" id="f204-readout"></div>
    <div class="viz-legend">
      <span class="item"><span class="swatch" style="background:var(--ink-3)"></span>Bonferroni $\alpha/p$</span>
      <span class="item"><span class="swatch" style="background:var(--series-2)"></span>Hochberg $\alpha/(p-j+1)$</span>
      <span class="item"><span class="swatch" style="background:var(--series-1)"></span>BH $dj/p$</span>
      <span class="item"><span class="swatch" style="background:var(--series-3)"></span>$P_{(j)}$</span>
    </div>
  </div>
</div>
<script>
(function () {
  function init() {
    var host = document.getElementById("f204");
    var ro = document.getElementById("f204-readout");
    var aEl = document.getElementById("f204-a");
    var dEl = document.getElementById("f204-d");
    if (!host || !aEl || !window.Sequential) return;
    var S = window.Sequential;
    var P = [0.011, 0.012, 0.036, 0.039, 0.410];

    function draw() {
      var a = +aEl.value, d = +dEl.value;
      document.getElementById("f204-ao").textContent = a.toFixed(3);
      document.getElementById("f204-do").textContent = d.toFixed(2);
      var opts = {
        height: 340,
        margin: { top: 22, right: 26, bottom: 48, left: 62 },
        xDomain: [1, 5], yDomain: [0, 0.055],
        xTickValues: [1, 2, 3, 4, 5],
        yTickValues: [0, 0.01, 0.02, 0.03, 0.04, 0.05],
        xLabel: "排序后的假设 j", yLabel: "临界值",
        xFormat: function (v) { return v.toFixed(0); },
        yFormat: function (v) { return v.toFixed(2); }
      };
      var chart = new S.Chart(host, opts);
      chart.setScales([1, 5], [0, 0.055]).axes();
      chart.hline(0.05, { color: "var(--line-strong)", dash: "3 4" });

      var bonf = [[1, a / 5], [5, a / 5]];
      var hoch = [], bh = [];
      for (var j = 1; j <= 5; j++) {
        hoch.push([j, a / (5 - j + 1)]);
        bh.push([j, d * j / 5]);
      }
      chart.line(bonf, { color: "var(--ink-3)", width: 1.6, dash: "5 4" });
      chart.line(hoch, { color: "var(--series-2)", width: 2.2 });
      chart.line(bh, { color: "var(--series-1)", width: 2.2 });

      var dots = P.slice(0, 4).map(function (v, i) { return [i + 1, v]; });
      chart.dots(dots, { color: "var(--series-3)", r: 5 });

      var jH = 0, jB = 0;
      for (var k = 1; k <= 5; k++) {
        if (P[k - 1] <= a / (5 - k + 1) + 1e-12) jH = k;
        if (P[k - 1] <= d * k / 5 + 1e-12) jB = k;
      }
      var bonfRej = P.filter(function (x) { return x <= a / 5 + 1e-12; }).length;
      ro.innerHTML = 'Bonferroni：' + (bonfRej ? "拒绝 " + bonfRej + " 个" : "无拒绝") +
        '；Hochberg：' + (jH ? "拒绝 H(1)–H(" + jH + ")" : "无拒绝") +
        '；BH：' + (jB ? "拒绝 H(1)–H(" + jB + ")" : "无拒绝") +
        '。表 20.3 的 P(5)=0.410 超出纵轴，未画点；它只影响 j=5 的判定。';
    }
    [aEl, dEl].forEach(function (el) { el.addEventListener("input", draw); });
    draw();
  }
  (window.__viz = window.__viz || []).push(init);
})();
</script>
```

**读图提示**：BH 的临界线从 $(1,d/5)$ 线性升到 $(5,d)$；Hochberg 的线是凸的，从 $\alpha/5$ 升到 $\alpha$；Bonferroni 是水平线。三条线在 $j=1$ 与 $j=5$ 处重合（当 $d=\alpha$），中间 BH 最高。把 $d$ 调大，BH 线整体上移，$j'$ 增大；把 $\alpha$ 调大，Hochberg 与 Bonferroni 线也上移，但 Hochberg 的尾部更敏感。

---

## 20.10 主要终点 GST 后检验次要终点

这是本章最重要、也最容易被做错的部分。设试验的停止规则只基于主要终点 $H_1:\theta_1\le0$。若 $H_1$ 在期中分析 $k$ 被拒绝，研究者自然想问：能不能用当前数据，直接对次要终点 $H_2:\theta_2\le0$ 做一个水平 $\alpha$ 的检验？

答案是：**不能直接做**。即使 $H_2$ 只被检验一次，这个检验的 Ⅰ 类错误也会超过 $\alpha$。

### 20.10.1 一个警示例子

考虑一个四次分析的成组序贯试验：

- 单侧 $\alpha=0.025$；
- 在 $\theta_1=1$ 处功效 $0.8$；
- $\rho=2$ 的 Rho 族错误消耗；
- 非约束性无效边界；
- 由表 8.12，膨胀因子 $R=1.117$，于是
  $$
  \mathcal I_{\max}=1.117\times(z_{0.975}+z_{0.8})^2
  =1.117\times7.849=8.767.
  $$
- 等距信息，$\mathcal I_k=(k/4)\mathcal I_{\max}$。

由 R 脚本复算，主要终点的功效边界为

$$
b_{11}=2.955,\quad b_{12}=2.559,\quad b_{13}=2.301,\quad b_{14}=2.092.
$$

这些数字与书中的图 20.11–20.13 所用的设计一致。

**朴素做法**：若 $H_1$ 在分析 $k$ 被拒绝，就用当前数据对 $H_2$ 做固定样本检验，若 $Z_{2k}\ge z_{0.975}=1.96$ 则拒绝 $H_2$。理由听起来很合理：$H_2$ 只检验了一次，不需要为「多次看」付费。

**为什么错**：有两个被忽略的因素。

1. **相关性**。同一受试者的主要与次要终点通常正相关。若 $\theta_1>0$，试验更可能在早期停止；而早期停止意味着 $Z_{1k}$ 很大，若 $\rho>0$，$Z_{2k}$ 也倾向于大。于是「$H_1$ 被拒绝」这个条件本身，已经把 $Z_{2k}$ 的分布往右推。
2. **停止时点是数据依赖的**。$k$ 不是预先固定的分析次数，而是「第一次越过主要终点边界」的时刻。即使 $\rho=0$，$k$ 的随机性也会轻微改变 $Z_{2k}$ 的分布；当 $\rho>0$ 时，选择效应更强。

Hung, Wang & O'Neill (2007) 给出一个两阶段例子：当相关系数趋于 1 时，朴素检验的 Ⅰ 类错误可以高达 $0.04$（标称 $0.025$）。

### 20.10.2 精确计算：不用模拟也能看到膨胀

设 $\theta_2=0$。在第 $k$ 次分析首次越过主要终点边界、且朴素检验拒绝 $H_2$ 的事件是

$$
\{Z_{1i}<b_{1i},\ i<k;\ Z_{1k}\ge b_{1k};\ Z_{2k}\ge z_{1-\alpha}\}.
$$

于是

$$
\Pr\{\text{朴素拒绝 }H_2\}
=\sum_{k=1}^K
\Pr\{Z_{1i}<b_{1i}\ (i<k),\ Z_{1k}\ge b_{1k},\ Z_{2k}\ge z_{1-\alpha}\}.
$$

向量 $(Z_{11},\ldots,Z_{1k},Z_{2k})$ 服从多元正态，均值为

$$
\left(\theta_1\sqrt{\mathcal I_1},\ldots,\theta_1\sqrt{\mathcal I_k},0\right),
$$

相关系数为

$$
\operatorname{Corr}(Z_{1i},Z_{1j})=\sqrt{\frac{\min(i,j)}{\max(i,j)}},
\qquad
\operatorname{Corr}(Z_{1i},Z_{2k})=\rho\sqrt{\frac{i}{k}}.
$$

每个概率都是一个 $k+1$ 维矩形概率，可以用 `mvtnorm::pmvnorm` 精确计算。下面的图 20.5 就是这样得到的；它不需要一百万次模拟，也不会有蒙特卡洛误差。

### 交互演示：图 20.5　朴素次要终点检验的 Ⅰ 类错误

```html
<script src="assets/ch20-data.js"></script>
<div class="viz" data-viz>
  <div class="viz-head">
    <p class="viz-title">图 20.5　朴素次要终点检验的 Ⅰ 类错误</p>
    <p class="viz-sub">四次分析、$\alpha=0.025$、$\rho=2$ 消耗、$\theta_2=0$；曲线由 R 精确积分得到（非模拟）。横轴是主要终点效应 $\theta_1$，纵轴是错误拒绝 $H_2$ 的概率。教学构造，设计参数取自原书 §20.10。</p>
  </div>
  <div class="viz-body">
    <div class="viz-controls">
      <div class="ctl">
        <label for="f205-r">相关系数 $\rho$</label>
        <select id="f205-r">
          <option value="4">0.8（最高）</option>
          <option value="3">0.6</option>
          <option value="2">0.4</option>
          <option value="1">0.2</option>
          <option value="0">0（独立）</option>
        </select>
      </div>
    </div>
    <div id="f205"></div>
    <div class="viz-readout" id="f205-readout"></div>
    <div class="viz-legend" id="f205-legend"></div>
  </div>
</div>
<script>
(function () {
  function init() {
    var host = document.getElementById("f205");
    var sel = document.getElementById("f205-r");
    var ro = document.getElementById("f205-readout");
    var leg = document.getElementById("f205-legend");
    if (!host || !sel || !window.Sequential || !window.CH20) return;
    var S = window.Sequential;
    var D = window.CH20;
    var corrs = [0, 0.2, 0.4, 0.6, 0.8];
    var colors = ["var(--series-5)", "var(--series-4)", "var(--series-3)", "var(--series-2)", "var(--series-1)"];
    var opts = {
      height: 360,
      margin: { top: 22, right: 26, bottom: 50, left: 66 },
      xDomain: [0, 3], yDomain: [0, 0.04],
      xTickValues: [0, 0.5, 1, 1.5, 2, 2.5, 3],
      yTickValues: [0, 0.01, 0.02, 0.025, 0.03, 0.04],
      xLabel: "θ1（主要终点效应）", yLabel: "Pr(拒绝 H2 | θ2 = 0)",
      xFormat: function (v) { return v.toFixed(1); },
      yFormat: function (v) { return v.toFixed(3); }
    };

    function draw() {
      var pick = +sel.value;
      var chart = new S.Chart(host, opts);
      chart.setScales([0, 3], [0, 0.04]).axes();
      chart.hline(0.025, { color: "var(--ink-3)", dash: "5 4", label: "0.025" });
      for (var i = 0; i < 5; i++) {
        var pts = D.theta1.map(function (x, j) { return [x, D.naive[i][j]]; });
        chart.line(pts, {
          color: colors[i],
          width: i === pick ? 3.2 : 1.6,
          opacity: i === pick ? 1 : 0.32
        });
      }
      var arr = D.naive[pick];
      var maxv = Math.max.apply(null, arr);
      var imax = arr.indexOf(maxv);
      ro.innerHTML = 'ρ=' + corrs[pick].toFixed(1) + '：最大错误率 ' + maxv.toFixed(4) +
        '，出现在 θ1=' + D.theta1[imax].toFixed(2) + '；θ1=0 时为 ' +
        arr[0].toFixed(4) + '，θ1=3 时为 ' + arr[arr.length - 1].toFixed(4) +
        '。标称水平是 0.025。';
      leg.innerHTML = corrs.map(function (r, i) {
        return '<span class="item"><span class="swatch" style="background:' + colors[i] +
          ';opacity:' + (i === pick ? 1 : 0.35) + '"></span>ρ=' + r.toFixed(1) + '</span>';
      }).join("");
    }
    sel.addEventListener("change", draw);
    draw();
  }
  (window.__viz = window.__viz || []).push(init);
})();
</script>
```

**读图提示**：$\rho=0$ 时，曲线从 0 慢慢升到 $0.025$，从不超标；$\rho=0.8$ 时，曲线在 $\theta_1\approx0.6$ 处达到 $0.0363$，比标称水平高 45%。峰值出现在**中等** $\theta_1$，而不是最大 $\theta_1$：当 $\theta_1$ 很大时，试验几乎必然在第一次分析就停止，$Z_{2k}$ 的分布不再被「是否停止」强烈筛选；当 $\theta_1$ 很小时，试验很少停止，选择效应也弱。最危险的是「有时停、有时不停」的中间地带。

### 20.10.3 正确做法：把次要终点放进层次 GST

Tang & Geller (1999) 与 Maurer & Bretz (2013) 给出了正确构造：

1. 主要终点 $H_1$ 用水平 $\alpha$ 的 GST，边界 $(a_{1k},b_{1k})$，非约束性无效；
2. 次要终点 $H_2$ 用另一个水平 $\alpha$ 的 GST，边界 $b_{2k}$，**无无效边界**；
3. 只有当 $H_1$ 在分析 $k$ 被拒绝时，才在**同一个分析 $k$** 用 $b_{2k}$ 检验 $H_2$：
   $$
   Z_{2k}\ge b_{2k}\quad\Longrightarrow\quad\text{拒绝 }H_2.
   $$

这就是「层次 GST」：$H_2$ 的检验被门控在 $H_1$ 之后，但它自己的边界是为 $K$ 次分析校准的水平 $\alpha$ 边界。虽然实际只用了一次，它仍然为「可能在任意分析被使用」付了费。

**为什么控制 FWER。** 把整个程序写成 CTP：交集假设 $H_1$ 用主要终点的 GST；$H_{12}$ 也用主要终点的 GST（因为 $H_{12}$ 为真时 $H_1$ 必真，拒绝 $H_{12}$ 只需控制 $H_1$ 的错误）；$H_2$ 用次要终点的 GST。每个交集检验都是水平 $\alpha$，由定理 20.1，整体 FWER 被控制。更直接的证明：要错误拒绝 $H_2$，必须先拒绝 $H_1$；在 $H_1$ 被拒绝的条件下，$H_2$ 的 GST 仍以概率至多 $\alpha$ 拒绝一个真的 $H_2$。

**边界形状的选择。** 书里强烈推荐 $\rho=1$ 的 Rho 族（接近 Pocock），而不是 $\rho=2$ 或 OBF 型。理由：

- $H_1$ 停止的分析 $k$ 是随机的；若 $H_1$ 在早期停止（$\theta_1$ 大），而 $H_2$ 的边界在早期很高（OBF 型），那么 $H_2$ 几乎没有机会被拒绝。
- $\rho=1$ 的边界在各个 $k$ 上大致恒定，因此不管 $H_1$ 在哪一步停止，$H_2$ 都有相似的拒绝机会。
- 这也是为什么原书说「Pocock 型边界在层次程序中扮演不同角色」：在第 5 章，单侧检验偏好较低的 $\Delta$（更接近 OBF）；在这里，次要终点需要的是「平坦」，所以 Pocock 型更有利。

图 20.6 给出正确检验的 Ⅰ 类错误与功效。$\rho=1$ 的最大 Ⅰ 类错误是 $0.0141$，$\rho=2$ 是 $0.0136$，都低于 $0.025$；这是「为所有可能分析付费」的保守性。功效曲线显示：$\theta_1=2$ 时，虽然主要终点很容易显著，但次要终点的功效在 $\theta_2=1$ 处只有 $0.27$，低于 $\theta_1=1$ 的 $0.50$——因为前者停得太早，次要终点的信息太少。

### 交互演示：图 20.6　正确的 GST 次要终点检验

```html
<div class="viz" data-viz>
  <div class="viz-head">
    <p class="viz-title">图 20.6　正确的 GST 次要终点检验：Ⅰ 类错误与功效</p>
    <p class="viz-sub">H2 用水平 $\alpha=0.025$ 的 Rho 族 GST，在 H1 停止的分析处检验；无无效边界。曲线由 R 精确积分得到。教学构造，设计参数取自原书 §20.10。</p>
  </div>
  <div class="viz-body">
    <div class="viz-controls">
      <div class="ctl">
        <label for="f206-mode">显示</label>
        <select id="f206-mode">
          <option value="type1">Ⅰ 类错误（θ2=0）</option>
          <option value="power1">功效（ρ=1）</option>
          <option value="power2">功效（ρ=2）</option>
        </select>
      </div>
    </div>
    <div id="f206"></div>
    <div class="viz-readout" id="f206-readout"></div>
    <div class="viz-legend" id="f206-legend"></div>
  </div>
</div>
<script>
(function () {
  function init() {
    var host = document.getElementById("f206");
    var mode = document.getElementById("f206-mode");
    var ro = document.getElementById("f206-readout");
    var leg = document.getElementById("f206-legend");
    if (!host || !mode || !window.Sequential || !window.CH20) return;
    var S = window.Sequential;
    var D = window.CH20;
    var cols = ["var(--series-1)", "var(--series-2)", "var(--series-3)", "var(--series-4)"];

    function draw() {
      var m = mode.value;
      if (m === "type1") {
        var opts = {
          height: 340,
          margin: { top: 22, right: 26, bottom: 50, left: 66 },
          xDomain: [0, 3], yDomain: [0, 0.03],
          xTickValues: [0, 0.5, 1, 1.5, 2, 2.5, 3],
          yTickValues: [0, 0.005, 0.01, 0.015, 0.02, 0.025, 0.03],
          xLabel: "θ1", yLabel: "Pr(拒绝 H2 | θ2 = 0)",
          xFormat: function (v) { return v.toFixed(1); },
          yFormat: function (v) { return v.toFixed(3); }
        };
        var chart = new S.Chart(host, opts);
        chart.setScales([0, 3], [0, 0.03]).axes();
        chart.hline(0.025, { color: "var(--ink-3)", dash: "5 4", label: "0.025" });
        chart.line(D.theta1.map(function (x, i) { return [x, D.correct.rho1[i]]; }),
          { color: cols[0], width: 2.6 });
        chart.line(D.theta1.map(function (x, i) { return [x, D.correct.rho2[i]]; }),
          { color: cols[1], width: 2.6 });
        var m1 = Math.max.apply(null, D.correct.rho1);
        var m2 = Math.max.apply(null, D.correct.rho2);
        ro.innerHTML = 'ρ=1：最大 ' + m1.toFixed(4) + '；ρ=2：最大 ' + m2.toFixed(4) +
          '。两者都低于 0.025，说明正确检验是保守的：它为 K 次可能的使用付了费，实际只用了其中一次。';
        leg.innerHTML = '<span class="item"><span class="swatch" style="background:' + cols[0] +
          '"></span>ρ=1（Pocock 型，推荐）</span><span class="item"><span class="swatch" style="background:' +
          cols[1] + '"></span>ρ=2</span>';
      } else {
        var mat = m === "power1" ? D.power.rho1 : D.power.rho2;
        var opts2 = {
          height: 340,
          margin: { top: 22, right: 26, bottom: 50, left: 62 },
          xDomain: [0, 2.5], yDomain: [0, 1],
          xTickValues: [0, 0.5, 1, 1.5, 2, 2.5],
          yTickValues: [0, 0.2, 0.4, 0.6, 0.8, 1],
          xLabel: "θ2（次要终点效应）", yLabel: "功效",
          xFormat: function (v) { return v.toFixed(1); },
          yFormat: function (v) { return v.toFixed(1); }
        };
        var chart2 = new S.Chart(host, opts2);
        chart2.setScales([0, 2.5], [0, 1]).axes();
        for (var i = 0; i < 4; i++) {
          chart2.line(D.theta2.map(function (x, j) { return [x, mat[i][j]]; }),
            { color: cols[i], width: 2.2 });
        }
        var at1 = D.theta2.indexOf(1);
        ro.innerHTML = 'ρ=' + (m === "power1" ? 1 : 2) + '，相关系数 0.4。在 θ2=1 处：' +
          D.theta1pow.map(function (t1, i) {
            return 'θ1=' + t1 + ' → ' + mat[i][at1].toFixed(2);
          }).join('；') +
          '。θ1=2 的功效反而低于 θ1=1，因为主要终点太早停止，次要终点的信息不足。';
        leg.innerHTML = D.theta1pow.map(function (t1, i) {
          return '<span class="item"><span class="swatch" style="background:' + cols[i] +
            '"></span>θ1=' + t1 + '</span>';
        }).join("");
      }
    }
    mode.addEventListener("change", draw);
    draw();
  }
  (window.__viz = window.__viz || []).push(init);
})();
</script>
```

**读图提示**：在 Ⅰ 类错误图中，两条曲线都在 $0.014$ 附近封顶，远低于 $0.025$；$\rho=2$ 在 $\theta_1$ 较大时掉得更快，因为早期边界太高。在功效图中，$\theta_1=0.5$ 的曲线封顶在 $0.30$ 左右——这不是检验的问题，而是「主要终点只有 30% 机会显著」的上限；$\theta_1=2$ 的曲线在 $\theta_2$ 较大时被 $\theta_1=1.5$ 反超，这是「早停导致次要终点信息少」的直接后果。

### 20.10.4 停止后继续试验

Tang & Geller 还指出：即使主要终点已经越过边界，试验仍可以继续，以便在更晚的分析中检验次要终点；FWER 仍然受控。原因是：继续试验只会增加信息，而次要终点的 GST 边界是为所有 $K$ 次分析校准的；在更晚的分析拒绝 $H_2$，仍然落在水平 $\alpha$ 的拒绝域内。

Glimm, Maurer & Bretz (2010) 讨论了两阶段试验中「拒绝 $H_1$ 但未拒绝 $H_2$ 后是否继续」的四种策略。继续试验的伦理问题很实际：主要终点已经阳性，继续让患者留在可能较差的治疗组是否合适？21 CFR 312.21 对 Ⅲ 期试验的描述是：

> 「Ⅲ 期研究是扩大的有对照试验与无对照试验。它们是在取得提示该药物效果的初步证据之后进行的，旨在收集有关效果与安全性的额外信息，以便评价该药物的总体风险-获益关系，并为医师处方信息提供充分的依据……」

这段法规语言为「为其他疗效或安全性变量继续收集数据」留下了空间，但并不意味着可以无条件继续。方案应当预先规定：继续的条件、继续多久、次要终点的检验边界、以及如果次要终点阴性如何报告。

> **教学补充**：继续试验不是「免费」的。它增加样本量、延长随访，也可能稀释主要终点的效应估计（因为后期入组患者的效应可能不同）。FWER 受控只说明「假阳性概率」没问题，不说明「试验的获益-风险比」没问题。

### 20.10.5 降低保守性：Tamhane 等人的方法

图 20.6 显示，正确的层次 GST 在 Ⅰ 类错误上是保守的：最大只有 $0.014$，而标称是 $0.025$。这种保守性来自「为所有 $K$ 次分析付费，但只用一次」。能否把次要终点的边界降低一点，仍然控制 FWER？

Tamhane, Mehta & Liu (2010) 对只有两次分析的试验提出：把次要终点的边界下调，使得在「主要与次要终点相关为 1」这一最坏情形下，对 $H_2$ 的最大 Ⅰ 类错误恰好等于 $\alpha$。他们证明，相关为 1 时错误概率最高；因此按这个最坏情形校准，就能在所有相关下保护 FWER。

Tamhane, Wu & Mehta (2012) 把方法推广到两阶段试验：用相关系数的上侧置信限来定义次要终点边界，从而在 $\theta_1$ 与相关的所有可能取值下保护 FWER。Tamhane, Gou, Jennison & Mehta (2018) 进一步推广到多于两次分析的 GST。

这些方法更复杂，收益是功效；代价是需要对相关系数做假设或估计。实际应用中，若没有足够的数据估计相关，$\rho=1$ 的层次 GST 仍然是稳妥的默认。

---

## 20.11 一般多重检验程序中的成组序贯检验

前两节把「固定样本的多重性」与「单个主要终点的 GST」分开讲。这一节把两者合起来：在一个一般的 MCP 中，每个假设的检验本身可以是成组序贯的。

### 20.11.1 层次检验的一般程序

设试验的停止规则基于主要终点

$$
H_1:\theta_1\le0
\quad\text{对}\quad
\theta_1>0.
$$

令 $H_2,\ldots,H_p$ 是一列按重要性排序的从属假设：$H_2$ 关于次要终点，$H_3$ 关于三级终点，等等。若 $H_1$ 被拒绝，这些假设按层次依次检验，并控制 FWER 于 $\alpha$。

**设计。** 首先为主要终点指定一个成组序贯边界

$$
(a_{11},b_{11}),\ldots,(a_{1K},b_{1K}),
\qquad a_{1K}=b_{1K},
$$

它具有 Ⅰ 类错误 $\alpha$ 和适当的功效。为简单起见，假定无效边界是非约束性的。对每个从属终点 $j=2,\ldots,p$，指定一个功效边界

$$
b_{j1},\ldots,b_{jK},
$$

使得

$$
\Pr_{\theta_j=0}\left\{Z_{jk}>b_{jk}\text{ 对某个 }1\le k\le K\right\}=\alpha.
\tag{20.4}
$$

这些边界可以来自第 5 章的幂函数族，也可以来自第 8 章的错误消耗。不同的终点不必用同一条边界；但从 §20.10 的例子可知，从属终点最好用**大致恒定**的边界，即 Pocock 型或 $\rho=1$ 的 Rho 族。

**检验程序。**

- 对 $k=1,\ldots,K-1$：
  - 若 $Z_{1k}\ge b_{1k}$，停止，拒绝 $H_1$，转入层次检验；
  - 若 $Z_{1k}\le a_{1k}$，停止，接受 $H_1$；
  - 否则继续到第 $k+1$ 组。
- 对 $k=K$：
  - 若 $Z_{1K}\ge b_{1K}$，停止，拒绝 $H_1$，转入层次检验；
  - 若 $Z_{1K}<a_{1K}$，停止，接受 $H_1$。
- 若 $H_1$ 在分析 $k$ 被拒绝：
  - 若 $Z_{2k}\ge b_{2k}$，拒绝 $H_2$，继续检验 $H_3$；
  - 若 $Z_{2k}<b_{2k}$，停止，接受 $H_2,\ldots,H_p$；
  - 若 $H_2$ 被拒绝，对 $H_3$ 重复同样的规则；依此类推，直到 $H_p$。

**FWER 证明。** 令

$$
j^*=\min\{j\in\{1,\ldots,p\}:H_j\text{ 为真}\}.
$$

要发生族错误，必须拒绝 $H_1,\ldots,H_{j^*}$ 全部。这要求存在某个 $k$ 使得 $Z_{j^*k}\ge b_{j^*k}$。由 (20.4)，这个事件的概率不超过 $\alpha$。无效边界是非约束性的，提前因无效停止只会降低错误概率，所以结论不变。

这个证明与 §20.5.3 的门控证明是同一个思想：**第一个真假设是一道闸门**；只要这道闸门不被错误地打开，后面的假设再显著也不是族错误。

### 20.11.2 表 20.4：四个有序终点

原书表 20.4 是一个 $p=4$、$K=5$ 的教学例子。四个终点按重要性排序，FWER 为 $\alpha=0.025$。

**主要终点。** 取幂函数族、单侧、非约束性无效边界，形状参数 $\Delta_1=\Delta_2=0$，在 $\theta_1=1$ 处功效 $0.8$。由表 5.8，膨胀因子 $\tilde R^*=1.200$，所以

$$
\mathcal I_{\max}=1.200\times(z_{0.975}+z_{0.8})^2=1.200\times7.849=9.42.
$$

把 $\tilde C_1'=2.040$、$\tilde C_2^*=1.029$ 代入 (5.11) 与 (5.13)，得到

| $k$ | $a_{1k}$ | $b_{1k}$ |
|---|---|---|
| 1 | $-0.928$ | $4.562$ |
| 2 | $0.314$ | $3.226$ |
| 3 | $1.049$ | $2.634$ |
| 4 | $1.595$ | $2.281$ |
| 5 | $2.040$ | $2.040$ |

这些值与 R 复算一致（见复现记录）。

**从属终点。** 次要、三级、第四终点都用幂函数族、单侧、无无效边界、形状参数 $\Delta=0.5$。这给出恒定的临界值

$$
b_{jk}=2.413,\qquad j=2,3,4,\quad k=1,\ldots,5.
$$

为什么这里用 Pocock 型（$\Delta=0.5$）而不是第 5 章推荐的较低 $\Delta$？因为从属终点的检验时点是随机的；恒定的边界让它在任何分析上都有相似的机会。第 5 章的建议针对的是「主要终点的一次性检验」，角色不同。

**观测数据与决策。**

- $Z_{11}=2.82$，落在 $(-0.928,4.562)$ 内；$Z_{12}=3.05$，落在 $(0.314,3.226)$ 内；继续到第 3 次分析。
- $Z_{13}=2.90>2.634$，停止，拒绝 $H_1$。
- $Z_{23}=2.70>2.413$，拒绝 $H_2$。
- $Z_{33}=2.20<2.413$，不能拒绝 $H_3$。于是层次停止，$H_4$ 不再检验——尽管 $Z_{43}=2.75>2.413$。

最后一点是全章最值得记住的教训之一：**层次检验的顺序是临床重要性，不是 Z 值大小**。$H_4$ 的 Z 值比 $H_3$ 大，但 $H_3$ 是更重要的终点；$H_3$ 没有过，$H_4$ 就不能被宣称。否则，研究者会倾向于「跳过失败的那个，去挑后面的显著项」，FWER 就不再受控。

若研究者认为 $H_3$ 仍有可能在后续分析中显著，可以选择继续试验（§20.10.4）。这时主要考虑的是 $H_3$，因为 $H_4$ 必须先过 $H_3$ 这道门。

---

## 20.12 用 Holm 程序对多个主要终点作成组序贯检验

### 20.12.1 问题设定

LOFT 试验有三个主要终点，任何一个阳性都可能支持治疗推荐。这时终点是**平行**的，不是有序的；Holm 的逐步下降比固定顺序的层次检验更合适。

设试验有 $p$ 个主要终点，要按 Holm 程序的成组序贯版本检验。对每个终点 $j$，把第 1 至 $K$ 次分析的标准化统计量记为

$$
Z_{j1},\ldots,Z_{jK},
$$

假定它们服从典范分布 (3.1)，$\theta=\theta_j$。

由于检验过程中假设可能在不同的显著性水平下被检验，需要为每个终点指定一个**以 Ⅰ 类错误率为索引的边界族**：

$$
\left(b_{j1}(\gamma),\ldots,b_{jK}(\gamma)\right),
\qquad \gamma\in(0,1),
$$

满足

$$
\Pr_{\theta_j=0}\left\{Z_{jk}>b_{jk}(\gamma)\text{ 对某个 }1\le k\le K\right\}=\gamma.
\tag{20.5}
$$

**良序条件。** 按照 Liu & Anderson (2008)，要求对每个 $j$，

$$
b_{jk}(\gamma')\le b_{jk}(\gamma)
\qquad\text{当 }\gamma'>\gamma,\quad k=1,\ldots,K.
\tag{20.12.1}
$$

也就是说，显著性水平越宽（$\gamma$ 越大），临界值越低。这保证了：当一个假设因其他假设被拒绝而获得更大的 $\gamma$ 时，它的临界值不会反而升高。无无效边界的幂函数族与 $\rho$ 族错误消耗都满足这个条件（Maurer & Bretz, 2013, §2.1）。

### 20.12.2 边界族

对每个终点使用同一族边界最方便。两个特别有用的选择是：

**Pocock 型：**

$$
b_{jk}(\gamma)=C_1'(K,\gamma,0.5),
\qquad k=1,\ldots,K.
\tag{20.6}
$$

**O'Brien–Fleming 型：**

$$
b_{jk}(\gamma)=C_1'(K,\gamma,0)\sqrt{\frac{K}{k}},
\qquad k=1,\ldots,K.
\tag{20.7}
$$

常数 $C_1'(K,\gamma,\Delta)$ 由 (20.5) 确定。表 20.5 给出 $K=5$、$\alpha=0.025$、$\gamma=\alpha,\alpha/2,\ldots,\alpha/5$ 的取值：

| | $\gamma=\alpha$ | $\alpha/2$ | $\alpha/3$ | $\alpha/4$ | $\alpha/5$ |
|---|---|---|---|---|---|
| $C_1'(5,\gamma,0.5)$ | 2.413 | 2.675 | 2.817 | 2.913 | 2.986 |
| $C_1'(5,\gamma,0)$ | 2.040 | 2.303 | 2.448 | 2.547 | 2.621 |

这些值与 R 复算一致。第 20.12.4 节会指出书里两处印刷不一致。

### 20.12.3 程序与图表示

**程序。** 在每次分析 $k$，对仍在检验的 $m$ 个假设，取最大的 $Z_{jk}$，与 $b_{jk}(\alpha/m)$ 比较：

- 若超过，拒绝该假设，把它的 $\alpha/m$ 等分给其余 $m-1$ 个假设；
- 对其余假设重复，直到最大的 $Z$ 不再超过当前 $\alpha$；
- 进入下一次分析。

这与单阶段的 Holm 完全同构，只是把「P 值」换成了「当前分析上的 Z 值」，把「$\alpha/m$」换成了「$\gamma=\alpha/m$ 的边界」。

**图表示。** 仍然用图 20.2（原书）的 $p=3$ 结构：初始每个节点 $\alpha/3$；拒绝一个节点后，它的 $\alpha/3$ 沿边分给其余节点；若只剩两个，各得 $\alpha/2$；若只剩一个，得 $\alpha$。区别只在于：节点上的检验不是一次固定样本检验，而是一个边界族 $b_{jk}(\gamma)$。

**CTP 表示。** 对交集假设 $H_J$，规定

$$
H_J\text{ 被拒绝}
\quad\Longleftrightarrow\quad
Z_{jk}\ge b_{jk}(\alpha/|J|)
\text{ 对某个 }j\in J,\ k\le\tau.
$$

对 $p=3$：

| 交集假设 | 拒绝条件 |
|---|---|
| $H_1$ | $Z_{1k}>b_{1k}(\alpha)$，某个 $k\le\tau$ |
| $H_2$ | $Z_{2k}>b_{2k}(\alpha)$ |
| $H_3$ | $Z_{3k}>b_{3k}(\alpha)$ |
| $H_{12}$ | $Z_{1k}>b_{1k}(\alpha/2)$ 或 $Z_{2k}>b_{2k}(\alpha/2)$ |
| $H_{13}$ | $Z_{1k}>b_{1k}(\alpha/2)$ 或 $Z_{3k}>b_{3k}(\alpha/2)$ |
| $H_{23}$ | $Z_{2k}>b_{2k}(\alpha/2)$ 或 $Z_{3k}>b_{3k}(\alpha/2)$ |
| $H_{123}$ | 某个 $j$ 满足 $Z_{jk}>b_{jk}(\alpha/3)$ |

每个交集检验都是水平 $\alpha$ 的（对 $|J|$ 个假设用 $\alpha/|J|$ 的 Bonferroni），所以由定理 20.1，整体 FWER 受控。Maurer & Bretz (2013) 的一般理论也给出同样的结论。

### 20.12.4 表 20.6 与表 20.7：四个主要终点

原书用一个 $p=4$、$K=5$、$\alpha=0.025$ 的试验说明两种边界族的差别。观测数据是

| $k$ | $Z_{1k}$ | $Z_{2k}$ | $Z_{3k}$ | $Z_{4k}$ |
|---|---|---|---|---|
| 1 | 1.11 | 2.22 | 1.67 | 1.82 |
| 2 | 1.28 | 2.22 | 1.91 | 2.94 |
| 3 | 1.34 | 2.92 | 2.22 | 3.37 |
| 4 | 0.91 | 2.86 | 2.77 | 3.24 |
| 5 | — | — | — | — |

#### Pocock 型（表 20.6）

边界为

$$
b_{jk}(\alpha/4)=2.913,\quad
b_{jk}(\alpha/3)=2.817,\quad
b_{jk}(\alpha/2)=2.675,\quad
b_{jk}(\alpha)=2.413.
$$

决策：

- 分析 2：最大的 $Z$ 是 $Z_{42}=2.94>2.913$，拒绝 $H_4$；它的 $\alpha/4$ 分给其余三个，每个变成 $\alpha/3$。
- 分析 3：$Z_{23}=2.92>2.817$，拒绝 $H_2$；其余两个变成 $\alpha/2$。
- 分析 4：$Z_{34}=2.77>2.675$，拒绝 $H_3$；只剩 $H_1$，但试验在分析 4 停止，$H_1$ 未被拒绝。

最终拒绝 $H_2,H_3,H_4$。

#### O'Brien–Fleming 型（表 20.7）

边界随 $k$ 变化：

| $k$ | $b(\alpha/4)$ | $b(\alpha/3)$ | $b(\alpha/2)$ | $b(\alpha)$ |
|---|---|---|---|---|
| 1 | 5.694 | 5.473 | 5.151 | 4.562 |
| 2 | 4.026 | 3.870 | 3.642 | 3.226 |
| 3 | 3.288 | 3.160 | 2.974 | 2.634 |
| 4 | 2.847 | 2.737 | 2.575 | 2.281 |
| 5 | 2.547 | 2.448 | 2.303 | 2.040 |

决策：

- 分析 2：$Z_{42}=2.94<4.026$，不拒绝。
- 分析 3：$Z_{43}=3.37>3.288$，拒绝 $H_4$；其余变成 $\alpha/3$。同一分析上，$Z_{23}=2.92<3.160$，不再拒绝。
- 分析 4：$Z_{24}=2.86>2.737$，拒绝 $H_2$；其余变成 $\alpha/2$。同一分析上，$Z_{34}=2.77>2.575$，拒绝 $H_3$。

最终仍是 $H_2,H_3,H_4$，但 $H_4$ 的拒绝从分析 2 推迟到分析 3，$H_2,H_3$ 的拒绝从分析 3 推迟到分析 4。OBF 型早期更保守，晚期更宽松；Pocock 型更平坦，早期就有机会。

#### 一个「奇特」的性质

这类设计允许试验在 $Z_{jk}$ 已越过边界后继续。于是，后续分析上 $Z_{jk'}$ 可能回落到边界以下。原书把 $Z_{24}$ 改成 $2.35$，其余不变：

- $H_2$ 已在分析 3 以 $2.92>2.817$ 被拒绝（Pocock 型），所以分析 4 的 $2.35$ 不影响拒绝；
- $H_3$ 在分析 4 以 $2.77>2.675$ 被拒绝；
- 结论仍是 $H_2,H_3,H_4$。

这个例子说明：**拒绝决定基于第一次越过边界，而不是最后一次的 Z 值**。一旦越过，后续数据回落不撤销拒绝；但监管报告仍应展示全部随机化受试者的数据。

#### 最终数据的可信性要求

监管指导文件要求统计分析纳入全部随机化受试者。若一个假设在早期分析被拒绝，但基于最终数据的固定样本水平 $\alpha$ 检验不显著，那么「$\theta_j>0$」的宣称就缺乏可信性。原书因此建议增加一条要求：当研究在分析 $\tau$ 终止时，要拒绝 $H_j$，还需

$$
\widetilde{Z_{j\tau}}\ge\Phi^{-1}(1-\alpha),
$$

其中 $\widetilde{Z_{j\tau}}$ 是基于最终数据的 Z 统计量。这个概率通常很小，因为要在早期越过 $\alpha/2$ 或更小的边界，$Z_{j\tau}$ 本来就不会太低；但把这条写进方案，可以避免「早期显著、最终不显著」的尴尬。

> **原书印刷问题**：表 20.5 的 $C_1'(5,\alpha/4,0.5)$ 印为 $2.913$，表 20.6 的 $b_{jk}(\alpha/4)$ 印为 $2.931$；R 复算为 $2.9133$，所以表 20.6 的 $2.931$ 是印刷错误。正文第 398 页又把 $b_{34}(\alpha/2)$ 写成 $2.657$，表 20.6 是 $2.675$；R 复算为 $2.6745$，正文是错的。两处都不影响拒绝决定（$2.94>2.913$ 且 $2.77>2.675$），但读表时要小心。

---

## 20.13 用 Simes CTP 对多个主要终点作成组序贯检验

### 20.13.1 设定

若多个主要终点之间可以假定正相关，Simes CTP 比 Holm 更有力。把 Simes 交集检验嵌入成组序贯，需要为每个终点构造一列**序贯 P 值**。

设试验有 $K$ 次分析，边界族 $b_{jk}(\gamma)$ 满足 (20.5)。按 Liu & Anderson (2008)，$H_j$ 在分析 $k$ 的**序贯 P 值**定义为

$$
P_{jk}=\min\left\{\gamma:\ Z_{ji}>b_{ji}(\gamma)
\text{ 对某个 }1\le i\le k\right\}.
\tag{20.8}
$$

换句话说：$P_{jk}$ 是「使得水平 $\gamma$ 的 GST 到分析 $k$ 为止会拒绝 $H_j$」的最小 $\gamma$。它不是普通的边际 P 值；它把「看了几次」和「边界形状」都算进去了。

**性质。**

- 在 $\theta_j=0$ 下，最终 P 值 $P_{jK}$ 服从 $\mathrm{Uniform}(0,1)$。因为
  $$
  \Pr_{\theta_j=0}\{P_{jK}\le\gamma\}
  =\Pr_{\theta_j=0}\{Z_{ji}>b_{ji}(\gamma)\text{ 对某个 }i\}
  =\gamma.
  $$
- 序列单调不增：$P_{j1}\ge P_{j2}\ge\cdots\ge P_{jK}$。看得越多，越容易越过某个固定 $\gamma$ 的边界，所以最小的 $\gamma$ 只会变小。
- 特别地，$P_{jk}\ge P_{jK}$ 对所有 $k<K$ 成立。原书这里写成「for all $j<K$」，是把分析下标 $k$ 误写成了终点下标 $j$；正确说法是 $k<K$。

### 20.13.2 Simes CTP 的序贯版本

在每次分析 $k$，用当前的序贯 P 值 $P_{1k},\ldots,P_{pk}$ 施行 CTP。对交集假设 $H_J$，若 $J$ 含 $m$ 个指标，定义

$$
P_{Jk}=\min_{j=1,\ldots,m}\frac{mP_{(jk)}}{j},
\tag{20.9}
$$

其中 $P_{(1k)}\le\cdots\le P_{(mk)}$ 是 $P_{jk},j\in J$ 的排序。整体程序拒绝 $H_j$，当且仅当对所有包含 $j$ 的 $J$，都有 $P_{Jk}\le\alpha$。

**FWER 论证。** 若程序只在最终分析 $K$ 施行，那么每个 $P_{jK}$ 在 $\theta_j=0$ 下服从 $\mathrm{Uniform}(0,1)$，且正相关，Simes CTP 控制 FWER 于 $\alpha$。由于 $P_{jk}$ 随 $k$ 单调不增，任何在期中分析被拒绝的 $H_j$，在分析 $K$ 也会被拒绝；所以期中分析的拒绝集合是最终拒绝集合的子集，FWER 不会超过 $\alpha$。若试验在 $K$ 之前终止，CTP 用的是更大的 P 值，拒绝更少，FWER 更低。

这个论证很漂亮：它把「序贯」的复杂性化成了「P 值单调性」这一件事。

### 20.13.3 表 20.8：三个主要终点

原书表 20.8 是一个 $p=3$、$K=5$ 的例子，使用 $\Delta=0$ 的幂函数族（OBF 型）边界

$$
b_{jk}(\gamma)=C_1'(\gamma)\sqrt{\frac{5}{k}},
\qquad k=1,\ldots,5.
$$

观测数据与序贯 P 值：

| $k$ | $Z_{1k}$ | $Z_{2k}$ | $Z_{3k}$ | $P_{1k}$ | $P_{2k}$ | $P_{3k}$ |
|---|---|---|---|---|---|---|
| 1 | 1.01 | 0.65 | 1.82 | 0.485 | 0.583 | 0.295 |
| 2 | 1.55 | 0.44 | 3.45 | 0.226 | 0.583 | 0.017 |
| 3 | 2.83 | 1.37 | 3.53 | 0.017 | 0.198 | 0.004 |
| 4 | 2.65 | 1.02 | 3.20 | 0.010 | 0.198 | 0.002 |

交集假设的 Simes P 值：

| $k$ | $H_{12}$ | $H_{13}$ | $H_{23}$ | $H_{123}$ |
|---|---|---|---|---|
| 1 | 0.583 | 0.485 | 0.583 | 0.583 |
| 2 | 0.452 | 0.034 | 0.034 | 0.051 |
| 3 | 0.034 | 0.008 | 0.008 | 0.012 |
| 4 | 0.020 | 0.004 | 0.004 | 0.006 |

决策：

- 分析 1、2：没有假设能被拒绝。注意分析 2 的 $Z_{32}=3.45$ 很大，但 OBF 型边界在这一点很高，$H_{13},H_{23},H_{123}$ 的 Simes P 值都大于 $0.025$。
- 分析 3：$H_3$ 的 $P_{3k}=0.004$，且 $H_{13},H_{23},H_{123}$ 都 $\le0.025$，所以拒绝 $H_3$。试验继续，因为终点 1 的结果有前景。
- 分析 4：$H_1$ 的 $P_{1k}=0.010$，$H_{12}=0.020$，$H_{13}=0.004$，$H_{123}=0.006$，都 $\le0.025$，所以拒绝 $H_1$。$H_2$ 的 $P=0.198$，不拒绝。试验终止，因为终点 2 取得阳性结果的机会很小。

最终拒绝 $H_1,H_3$，不拒绝 $H_2$。这与 Holm 的「按 P 值排序」不同：Simes CTP 允许 $H_1$ 在 $H_2$ 失败的情况下仍被拒绝，只要所有包含 $H_1$ 的交集假设都过关。

### 20.13.4 序贯 P 值的计算

序贯 P 值不是查表得来的，而是**反演边界**：

1. 对每个分析 $i$，找到使 $b_{ji}(\gamma)=Z_{ji}$ 的 $\gamma$；
2. 取 $i=1,\ldots,k$ 中最小的 $\gamma$。

以表 20.8 的第一行为例：$Z_{11}=1.01$。令 $C=Z_{11}\sqrt{1/5}=0.452$，解出水平 $\gamma$ 使得 OBF 边界 $C\sqrt{5/i}$ 的总体 Ⅰ 类错误为 $\gamma$；得到 $\gamma=0.485$。这就是 $P_{11}$。它远大于边际 P 值 $1-\Phi(1.01)=0.156$，因为序贯 P 值要为「五次看」付费。

再看 $Z_{12}=1.55$：$C=1.55\sqrt{2/5}=0.980$，对应的 $\gamma=0.226$。所以 $P_{12}=0.226$。随着分析次数增加，序贯 P 值单调下降。

> **教学补充**：序贯 P 值的单调性来自「拒绝域随 $k$ 扩大」。这也解释了为什么表 20.8 中 $P_{2k}$ 在分析 3 和 4 都停在 $0.198$：$Z_{2k}$ 在分析 3 之后没有提供更强的证据，最小 $\gamma$ 由分析 3 决定。

---

## 案例

### 案例 20.1　四个主要终点的成组序贯 Holm（原书表 20.6 数据）

**背景。** 某试验有四个同等重要的主要终点，$K=5$，$\alpha=0.025$，采用 Pocock 型边界的成组序贯 Holm 程序。

**问题。** 根据表 20.6 的观测数据，判断每个终点在哪个分析被拒绝，并解释为什么试验在分析 4 停止。

**解。** 按 §20.12.3 的程序：

1. 分析 1：最大 $Z=2.22$，小于 $b(\alpha/4)=2.913$，不拒绝。
2. 分析 2：最大 $Z=2.94$（$H_4$），大于 $2.913$，拒绝 $H_4$。剩余三个假设的 $\alpha$ 从 $\alpha/4$ 升到 $\alpha/3$。
3. 分析 3：剩余最大 $Z=2.92$（$H_2$），大于 $b(\alpha/3)=2.817$，拒绝 $H_2$。剩余两个的 $\alpha$ 升到 $\alpha/2$。
4. 分析 4：剩余最大 $Z=2.77$（$H_3$），大于 $b(\alpha/2)=2.675$，拒绝 $H_3$。只剩 $H_1$，其 $Z=0.91$，远小于 $b(\alpha)=2.413$。
5. 试验在分析 4 停止：三个终点已阳性，$H_1$ 的前景不佳。

**结论。** 拒绝 $H_2,H_3,H_4$，不拒绝 $H_1$。注意 $H_4$ 在分析 2 就被拒绝，但试验没有立即停止，因为其他终点仍在检验；这正是「多个主要终点」与「单个主要终点」的区别。

### 案例 20.2　三个主要终点的 Simes CTP（原书表 20.8 数据）

**背景。** 某试验有三个主要终点，$K=5$，$\alpha=0.025$，采用 OBF 型边界的 Simes CTP；假定三个终点正相关。

**问题。** 根据表 20.8 的序贯 P 值，判断每个终点在哪个分析被拒绝，并解释为什么分析 2 的 $Z_{32}=3.45$ 没有导致拒绝。

**解。** 按 §20.13.2 的规则，对每个 $H_j$ 检查所有包含它的交集假设的 Simes P 值：

- 分析 1：所有交集 P 值都大于 $0.025$，无拒绝。
- 分析 2：$H_3$ 自身 $P=0.017$，但包含 $H_3$ 的交集 $H_{13}=0.034$、$H_{23}=0.034$、$H_{123}=0.051$，都大于 $0.025$，所以 $H_3$ 不能拒绝。$H_1,H_2$ 同样不能。
- 分析 3：$H_3$ 的四个交集 P 值为 $0.004,0.008,0.008,0.012$，全部 $\le0.025$，拒绝 $H_3$。
- 分析 4：$H_1$ 的四个交集 P 值为 $0.010,0.020,0.004,0.006$，全部 $\le0.025$，拒绝 $H_1$。$H_2$ 的 $P=0.198$，不拒绝。

**为什么分析 2 的 $Z_{32}=3.45$ 不够？** 因为 OBF 型边界在分析 2 仍然很高（$b_{32}(\gamma)=C_1'(\gamma)\sqrt{5/2}$），序贯 P 值 $P_{32}=0.017$ 虽然小于 $0.025$，但交集假设 $H_{13}$ 与 $H_{23}$ 的 Simes P 值分别被 $P_{12}=0.226$ 和 $P_{22}=0.583$ 拖高到 $0.034$，$H_{123}$ 更是 $0.051$。CTP 要求**所有**包含 $H_3$ 的交集都过关，不能只看 $H_3$ 自己。

**结论。** 拒绝 $H_1,H_3$，不拒绝 $H_2$；试验在分析 4 停止。

### 案例 20.3　主要终点停止后，次要终点怎么办（教学构造）

**背景。** 某试验有主要终点 $H_1$ 与次要终点 $H_2$，四次分析，$\alpha=0.025$，$\rho=2$ 消耗，$\theta_1=1$ 处功效 $0.8$。设两终点相关 $0.8$，$\theta_2=0$（次要终点其实无效）。设计参数取自原书 §20.10，具体数值由本讲 R 脚本精确积分；**这是教学构造，不是原书数据**。

**问题。** 若 $H_1$ 在某个分析被拒绝后，直接用 $Z_{2k}\ge1.96$ 检验 $H_2$，最大的 Ⅰ 类错误是多少？正确做法呢？

**解。** 由 R 脚本：

- 朴素检验：最大 Ⅰ 类错误 $0.0363$，出现在 $\theta_1\approx0.625$，比标称 $0.025$ 高约 45%。
- 正确 GST：$\rho=1$ 时最大 $0.0141$，$\rho=2$ 时最大 $0.0136$，都低于 $0.025$。

**解释。** 朴素检验把「$H_1$ 已拒绝」当作一个免费的条件，忽略了：$H_1$ 的拒绝与 $H_2$ 的 Z 值正相关；停止时点是数据依赖的。正确检验为「可能在任意分析使用」付了费，所以保守；但保守换来的是 FWER 保证。

**如果想让正确检验更有力？** 可以用 $\rho=1$ 的平坦边界，或在有足够数据估计相关时使用 Tamhane 等人的方法（§20.10.5）。不要用 $\rho=2$ 或 OBF 型边界：它们在早期太高，若 $H_1$ 因效应大而早停，$H_2$ 几乎没有机会。

---

## 练习

<div class="exercise">
<div class="ex-num">练习 20.1　强控制与弱控制</div>
<p>举一个「在全局原假设下控制 FWER、但在部分原假设为真时失效」的程序，并解释它为什么逃过了弱控制的检查。</p>
<details><summary>展开答案</summary>
<div><p>经典例子是「保护性 LSD」：先做一个全局 F 检验，水平 $\alpha$；只有 F 检验显著时，才对各对均值做水平 $\alpha$ 的两两检验。全局原假设下，F 检验以概率至多 $\alpha$ 开门，所以弱控制成立。但若有一个处理真的有效，F 检验几乎必然显著，门被打开；此时对两个真正相同的处理做两两检验，仍有 $\alpha$ 的概率误判。于是「至少一个真假设被拒绝」的概率可以超过 $\alpha$。弱控制只检查了 $\theta_1=\cdots=\theta_p=0$ 这一行，没有检查部分真假设的行。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 20.2　Bonferroni 的强控制</div>
<p>设 $T=\{j:H_j\text{ 为真}\}$。证明：若每个 $H_j$ 在 $\alpha/p$ 水平检验，则 $\Pr\{\text{拒绝某个 }j\in T\}\le\alpha$。</p>
<details><summary>展开答案</summary>
<div><p>由并集界，
$$
\Pr\left\{\bigcup_{j\in T}\{P_j\le\alpha/p\}\right\}
\le\sum_{j\in T}\Pr\{P_j\le\alpha/p\}
=|T|\frac{\alpha}{p}\le\alpha.
$$
关键点是：并集只对**真**假设取，不对全部 $p$ 个取。若对全部取，得到的是 $\alpha$ 的全局界；对真假设取，得到的是强控制。因为 $|T|\le p$，界仍然成立。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 20.3　CTP 的拒绝集合</div>
<p>$p=3$。设各交集检验的结果为：$H_1$ 拒绝，$H_2$ 拒绝，$H_3$ 不拒绝，$H_{12}$ 拒绝，$H_{13}$ 不拒绝，$H_{23}$ 拒绝，$H_{123}$ 拒绝。整体程序拒绝哪些 $H_j$？</p>
<details><summary>展开答案</summary>
<div><p>$H_1$ 需要 $H_1,H_{12},H_{13},H_{123}$ 全拒绝；$H_{13}$ 不拒绝，所以 $H_1$ 不拒绝。$H_2$ 需要 $H_2,H_{12},H_{23},H_{123}$ 全拒绝；四者都拒绝，所以 $H_2$ 拒绝。$H_3$ 需要 $H_3,H_{13},H_{23},H_{123}$ 全拒绝；$H_3$ 与 $H_{13}$ 不拒绝，所以 $H_3$ 不拒绝。整体只拒绝 $H_2$。这个例子说明：一个假设自身显著（$H_1$）并不够，它还必须通过所有包含它的交集检验。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 20.4　Simes 与 Bonferroni 的分歧</div>
<p>$m=3$，$P=(0.02,0.03,0.04)$，$\alpha=0.05$。分别用 Bonferroni 与 Simes 检验交集假设，结论是否相同？</p>
<details><summary>展开答案</summary>
<div><p>Bonferroni：$3\times0.02=0.06>0.05$，不拒绝。Simes：
$$
\min\left(3\times0.02,\ \frac{3\times0.03}{2},\ 0.04\right)
=\min(0.06,0.045,0.04)=0.04\le0.05,
$$
拒绝。Simes 更有利，因为它允许第三个 P 值 $0.04$ 在 $j=3$ 的位置上「单独」过关，而不要求最小的 P 值小于 $\alpha/3$。当然，这个结论依赖正相关假设；若不能论证，Bonferroni 更稳。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 20.5　Holm 手算</div>
<p>$p=4$，$P=(0.012,0.020,0.030,0.080)$，$\alpha=0.05$。写出 Holm 的每一步、拒绝集合与调整 P 值。</p>
<details><summary>展开答案</summary>
<div><p>排序后 $P_{(1)}=0.012,P_{(2)}=0.020,P_{(3)}=0.030,P_{(4)}=0.080$。</p>
<p>第 1 步：$0.012\le0.05/4=0.0125$，拒绝 $H_1$。第 2 步：$0.020\le0.05/3=0.0167$？否，停止。所以只拒绝 $H_1$。</p>
<p>调整 P 值：$\tilde P_{(1)}=4\times0.012=0.048$；$\tilde P_{(2)}=\max(0.048,3\times0.020)=0.060$；$\tilde P_{(3)}=\max(0.060,2\times0.030)=0.060$；$\tilde P_{(4)}=\max(0.060,0.080)=0.080$。与 $\alpha=0.05$ 比较，只有 $H_1$ 显著。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 20.6　Wright 简化</div>
<p>$p=5$，$P_1\le\cdots\le P_5$。要判断 $H_3$ 是否被 Simes CTP 拒绝，每个大小只需检查一个交集。写出这五个交集假设。</p>
<details><summary>展开答案</summary>
<div><p>大小 1：$H_3$。大小 2：$H_{35}$（把最大的其他 P 值 $P_5$ 放进来）。大小 3：$H_{345}$。大小 4：$H_{2345}$（包含 $H_3$ 与其余三个最大的 P 值 $P_2,P_4,P_5$）。大小 5：$H_{12345}$。共五个，而不是 $2^4=16$ 个。若这五个的 Simes P 值都 $\le\alpha$，则所有包含 $H_3$ 的交集都 $\le\alpha$，$H_3$ 被拒绝。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 20.7　Holm 调整 P 值的递推</div>
<p>证明 (20.7.1)：$\tilde P_{(1)}=pP_{(1)}$，$\tilde P_{(j)}=\max\{\tilde P_{(j-1)},(p-j+1)P_{(j)}\}$。</p>
<details><summary>展开答案</summary>
<div><p>要在 FWER 为 $\alpha$ 的程序中拒绝 $H_{(j)}$，必须满足两个条件：(i) 前面的 $H_{(1)},\ldots,H_{(j-1)}$ 都已被拒绝，这要求 $\alpha\ge\tilde P_{(j-1)}$；(ii) 当前检验满足 $(p-j+1)P_{(j)}\le\alpha$。两个条件同时成立的最小 $\alpha$ 就是二者的最大值。递推的单调性由 $\max$ 保证：$\tilde P_{(j)}$ 不会小于 $\tilde P_{(j-1)}$，所以调整 P 值保持与原始 P 值相同的排序。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 20.8　Hochberg 与 BH</div>
<p>用表 20.3 的数据（$p=5$，$P=(0.011,0.012,0.036,0.039,0.410)$，$\alpha=d=0.05$），分别求 Hochberg 与 BH 的拒绝集合，并解释为什么 BH 能拒绝 $H_{(3)}$ 而 Hochberg 不能。</p>
<details><summary>展开答案</summary>
<div><p>Hochberg：从 $j=5$ 往下找最大的满足 $P_{(j)}\le\alpha/(6-j)$ 的 $j$。$j=5:0.410\le0.05$ 否；$j=4:0.039\le0.025$ 否；$j=3:0.036\le0.0167$ 否；$j=2:0.012\le0.0125$ 是。所以 $j'=2$，拒绝 $H_{(1)},H_{(2)}$。</p>
<p>BH：找最大的 $j$ 满足 $P_{(j)}\le0.05j/5=0.01j$。$j=5:0.410\le0.05$ 否；$j=4:0.039\le0.04$ 是。所以 $j'=4$，拒绝 $H_{(1)},\ldots,H_{(4)}$。</p>
<p>BH 能拒绝 $H_{(3)}$，是因为它是 step-up：只要存在更大的 $j'=4$ 满足条件，前面所有假设都一起拒绝。$H_{(3)}$ 自己不满足 $j=3$ 的临界值（$0.036>0.03$）并不妨碍它被 $j'=4$ 覆盖。Hochberg 也是 step-up，但它的临界值更严（$0.036>0.0167$），所以只到 $j'=2$。两者控制的错误度量不同：Hochberg 控制 FWER，BH 控制 FDR。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 20.9　门控与回退</div>
<p>$\alpha=0.05$，$\epsilon_1=0.10$，$\epsilon_2=0.05$，$P=(0.06,0.004,0.002)$。分别判断门控与回退的拒绝集合。</p>
<details><summary>展开答案</summary>
<div><p>门控：$H_1$ 在 $0.05$ 检验，$P_1=0.06>0.05$，失败；$H_2,H_3$ 不被检验。拒绝集合为空。</p>
<p>回退：$H_1$ 的权重 $(1-0.10-0.05)\times0.05=0.0425$，$P_1=0.06>0.0425$，失败。$H_2$ 的初始权重 $0.10\times0.05=0.005$，$P_2=0.004\le0.005$，拒绝；$H_2$ 的累计权重 $0.005$ 传给 $H_3$。$H_3$ 的权重 $0.05\times0.05+0.005=0.0075$，$P_3=0.002\le0.0075$，拒绝。拒绝集合为 $\{H_2,H_3\}$。</p>
<p>解释：回退把 $\alpha$ 预先分成三份，后面的假设有独立的预算；前面的失败不会「没收」后面的预算。代价是 $H_1$ 的预算被削小，更难拒绝。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 20.10　朴素次要终点检验为什么膨胀</div>
<p>用「相关性 + 数据依赖的停止时点」解释：为什么在主要终点 GST 拒绝后，直接用 $Z_{2k}\ge1.96$ 检验次要终点会超过 $\alpha$？</p>
<details><summary>展开答案</summary>
<div><p>设 $\theta_1>0$ 且两终点相关 $\rho>0$。试验在分析 $k$ 停止，意味着 $Z_{1k}$ 首次越过 $b_{1k}$，即 $Z_{1k}$ 很大。由于 $\operatorname{Corr}(Z_{1k},Z_{2k})=\rho>0$，条件在「$Z_{1k}$ 很大」上的 $Z_{2k}$ 分布也向右移。固定样本的临界值 $1.96$ 没有为这个选择付费，所以错误率高于 $0.025$。$\rho$ 越大，选择越强；$\theta_1$ 太大时试验几乎必在第一次分析停止，选择反而减弱；最危险的是中等 $\theta_1$。精确计算（图 20.5）显示 $\rho=0.8$ 时峰值 $0.0363$，$\rho=0$ 时始终不超过 $0.025$。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 20.11　为什么次要终点推荐 $\rho=1$</div>
<p>从「停止分析 $k$ 是随机的」出发，解释为什么次要终点的 GST 边界应当大致平坦，而不是 OBF 型。</p>
<details><summary>展开答案</summary>
<div><p>次要终点只在主要终点停止的那个分析 $k$ 被检验，而 $k$ 取决于 $\theta_1$ 与主要终点的随机路径。若边界是 OBF 型，早期 $k$ 的临界值很高；当 $\theta_1$ 很大、主要终点在第一次分析就停止时，次要终点的 Z 值需要超过一个很高的门槛，功效很低。平坦的 $\rho=1$（Pocock 型）边界让每个 $k$ 的临界值相近，因此不管主要终点在哪一步停止，次要终点都有相似的机会。图 20.6 的功效曲线显示：$\theta_1=2$ 时，$\theta_2=1$ 处的功效只有 $0.27$，低于 $\theta_1=1$ 的 $0.50$，正是因为前者停得太早。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 20.12　表 20.4 的边界与层次阻断</div>
<p>(a) 用 $b_{1k}=C_1'/\sqrt{k/5}$ 与 $a_{1k}=\sqrt{(k/5)\mathcal I_{\max}}-C_2^*/\sqrt{k/5}$，验证 $k=1$ 的 $a_{11}=-0.928$、$b_{11}=4.562$。(b) 为什么 $Z_{43}=2.75>b_{23}=2.413$ 仍不能拒绝 $H_4$？</p>
<details><summary>展开答案</summary>
<div><p>(a) $b_{11}=2.040/\sqrt{0.2}=2.040/0.4472=4.562$。$a_{11}=\sqrt{0.2\times9.42}-1.029/\sqrt{0.2}=1.3725-2.301=-0.9285$。</p>
<p>(b) 因为 $H_3$ 在 $Z_{33}=2.20<2.413$ 处失败。层次程序规定：$H_4$ 只有在 $H_3$ 被拒绝后才能检验。$H_4$ 的 Z 值更大，但它的临床重要性低于 $H_3$；若允许跳过 $H_3$ 去拒绝 $H_4$，就相当于在失败后「挑选」后面的显著项，FWER 不再受控。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 20.13　良序条件</div>
<p>证明：无无效边界的幂函数族边界 $b_{jk}(\gamma)=C_1'(K,\gamma,\Delta)(k/K)^{\Delta-1/2}$ 满足良序条件 $b_{jk}(\gamma')\le b_{jk}(\gamma)$（$\gamma'>\gamma$）。</p>
<details><summary>展开答案</summary>
<div><p>固定 $k$ 与 $\Delta$，只需证 $C_1'(K,\gamma,\Delta)$ 关于 $\gamma$ 单调不增。若 $\gamma'>\gamma$ 但 $C_1'(\gamma')\ge C_1'(\gamma)$，则水平 $\gamma'$ 的边界处处不低于水平 $\gamma$ 的边界，其跨越概率至多等于水平 $\gamma$ 的跨越概率，即 $\le\gamma<\gamma'$，与「水平 $\gamma'$ 的检验 Ⅰ 类错误恰为 $\gamma'$」矛盾。所以 $C_1'$ 必须下降，$b_{jk}$ 随 $\gamma$ 增大而不增。$\rho$ 族错误消耗的良序性由 Maurer & Bretz (2013, §2.1) 证明；直观上，消耗函数越大，边界越低。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 20.14　设计一个图网络（开放题）</div>
<p>某试验有两个主要终点 $H_1,H_2$，三个次要终点 $H_3,H_4,H_5$。设计要求：任一主要终点阳性即可支持次要终点的检验；两个主要终点都阳性时，次要终点获得全部 $\alpha$。画一个加权图，写出初始权重与传递规则，并说明 FWER 如何受控。</p>
<details><summary>展开答案</summary>
<div><p>一种可行的设计：$H_1,H_2$ 各得 $\alpha/2$；$H_3,H_4,H_5$ 初始权重为 0。若 $H_1$ 被拒绝，把它的 $\alpha/2$ 均分给 $H_3,H_4,H_5$（各 $\alpha/6$）；若 $H_2$ 被拒绝，也把它的 $\alpha/2$ 均分给三者（各再 $\alpha/6$）。于是：只有一个主要终点阳性时，每个次要终点得 $\alpha/6$；两个都阳性时，每个得 $\alpha/3$。次要终点之间再用 Holm 或等权图继续回收。</p>
<p>FWER 受控的理由：整个程序可以写成加权 Bonferroni 的 CTP。每个交集假设的检验只使用当前可用的权重；所有权重之和始终为 $\alpha$；每次传递只是把已拒绝节点的权重分给仍在图中的节点，不创造新的错误率。由定理 20.1（或 Bretz et al. 2009 的图论证明），整体 FWER $\le\alpha$。实际方案中必须预先写清：初始权重、边权重、检验顺序、以及次要终点内部用什么 MCP。</p></div>
</details>
</div>

## 英汉术语

| 中文 | English | 说明 |
|---|---|---|
| 族错误率 | family-wise error rate (FWER) | 至少拒绝一个真假设的概率 |
| 强控制 | strong control | 对所有参数配置都控制 FWER |
| 弱控制 | weak control | 只在全局原假设下控制 FWER |
| 多重比较程序 | multiple comparisons procedure (MCP) | 决定拒绝哪些假设的规则 |
| 闭合检验程序 | closed testing procedure (CTP) | 对所有交集假设做水平 $\alpha$ 检验，再按包含关系拒绝 |
| 交集假设 | intersection hypothesis | $H_J=\cap_{j\in J}H_j$ |
| 调整 P 值 | adjusted P-value | 使程序刚好拒绝该假设的最小 FWER |
| 逐步下降 | step-down | 从最小 P 值开始，遇失败即停（Holm） |
| 逐步上升 | step-up | 从最大 P 值开始，找最大 cutoff 后一次性拒绝（Hochberg、BH） |
| 门控 | gatekeeping | 只有前面的假设被拒绝，才检验后面的假设 |
| 回退 | fallback | 预留一部分 $\alpha$ 给后面的假设 |
| 层次检验 | hierarchical testing | 按临床重要性排序的串联检验 |
| 图网络 | graphical network | 节点为假设、边为 $\alpha$ 传递权重的多重检验结构 |
| 回收 | recycling | 被拒绝假设的 $\alpha$ 传给其他假设 |
| 传递 | propagation | 沿出边分配权重 |
| 良序 | well-ordered | $\gamma$ 越大，边界越低；保证回收时临界值不升高 |
| 错误发现率 | false discovery rate (FDR) | 宣称阳性中假阳性的期望比例 |
| Benjamini–Hochberg 程序 | BH procedure | 控制 FDR 的 step-up 程序 |
| 序贯 P 值 | sequential P-value | 使水平 $\gamma$ 的 GST 到分析 $k$ 会拒绝的最小 $\gamma$ |
| 总正性 | total positivity of order 2 (TP2) | 保证 Simes 有效的正依赖条件 |
| 正依赖 | positive regression dependence (PRDS) | 保证 BH/Hochberg 有效的依赖结构 |
| 家族 | family | 一组按临床结构分组的假设 |
| 共同主要终点 | co-primary endpoints | 要求所有终点都阳性的结构 |
| 主要/次要/三级终点 | primary/secondary/tertiary endpoint | 按临床重要性分层 |

## 易错点

- **把 FWER 当成每个检验的错误率。** FWER 是「至少一个假阳性」的概率；单个检验的水平是 $\alpha_j$，两者不是一回事。
- **认为弱控制足够。** 弱控制只检查全局原假设；监管关心的是部分真假设下的错误率。
- **认为 Bonferroni 总是最保守。** 它在任意依赖下稳健，但在正相关时确实保守；Simes/Holm 可以利用结构提高功效。
- **以为 Simes 无条件有效。** Simes 需要独立、正相关或 TP2；强负相关下可能膨胀。
- **把 Holm 的 $\alpha/p$ 固定。** 每拒绝一个假设，分母就变小：$\alpha/p\to\alpha/(p-1)\to\cdots$。
- **把调整 P 值当成概率。** 它是程序反演出的显著性尺度，不是「$H_j$ 为真的概率」。
- **以为 Hochberg 总比 Holm 有力。** 在独立/PRDS 下通常更有力；在任意依赖下 Hochberg 不一定控制 FWER，Holm 总是控制。
- **把 BH 的 $d$ 当成 FWER。** BH 控制的是 FDR；$d=0.05$ 允许 5% 的宣称是假阳性，而不是 5% 的概率至少一个假阳性。
- **主要终点显著后直接检验次要终点。** 这会忽略相关性与数据依赖的停止时点，导致 Ⅰ 类错误膨胀。
- **认为「只检验一次」就不需要校正。** 检验的**存在**依赖于主要终点的结果；这是一次选择性推断。
- **认为继续试验没有代价。** FWER 受控不等于获益-风险比合理；继续试验增加样本量、随访与伦理负担。
- **在次要终点用 OBF 型边界。** 早期边界太高，若主要终点早停，次要终点几乎没有功效。
- **忽略良序条件。** 回收后 $\gamma$ 变大，若边界反而升高，程序可能失效或变得荒谬。
- **把序贯 P 值当普通 P 值。** 序贯 P 值把「看了几次」算进去，早期可以远大于边际 P 值。
- **在 CTP 中只检查一个交集。** 拒绝 $H_j$ 需要所有包含 $j$ 的交集都过关；只查 $H_j$ 自身会高估显著性。
- **按 Z 值大小跳过层次。** 层次顺序是临床重要性；跳过失败的终点去拒绝后面的终点会破坏 FWER。
- **把「$H_2$ 在 $\alpha$ 水平检验」理解为「$H_2$ 的边际错误率是 $\alpha$」。** 在层次程序中，$H_2$ 的边际错误率可以更大；受控的是联合的 FWER。

## 原书与译本问题记录

| 编号 | 位置 | 问题 | 本讲处理 |
|---|---|---|---|
| 71 | 译本 `chapter31.html` 页首（PDF 399–425） | 标「原书第 399–425 页」，这是 PDF 物理页；印刷页是 374–400 | 全讲引用印刷页，并在此说明偏移 +25 |
| 72 | 译本 §20.2 开头 | 正文第一段后重复插入英文标题「20.2. The Family-wise Error Rate」「20.3. Closed Testing Procedures」，导致结构错位 | 按英文 PDF 的节序重写，不沿用错位标题 |
| 73 | 译本 §20.3（印刷页 375） | 「为每个交集假设 $H_J,\ \mathrm{i.e.,\ a}$ 构造一个水平 α 检验」夹有未译的「i.e., a」 | 第 20.3 节改写为「构造一个水平 $\alpha$ 的检验」 |
| 74 | 原书表 20.5 与表 20.6（印刷页 396、398） | 表 20.5 的 $C_1'(5,\alpha/4,0.5)$ 印 $2.913$，表 20.6 的 $b_{jk}(\alpha/4)$ 印 $2.931$；R 复算为 $2.9133$ | 第 20.12.4 节用 $2.913$，并注明表 20.6 的 $2.931$ 是印刷错误 |
| 75 | 原书 §20.12 正文（印刷页 398） | 正文写 $b_{34}(\alpha/2)=2.657$，表 20.6 写 $2.675$；R 复算为 $2.6745$ | 第 20.12.4 节用 $2.675$，并注明正文是错的 |
| 76 | 译本 §20.8(b)（印刷页 387） | 「Burmann, Sonesson & Guilbaud (2009)」多一个 n；同页前文作 Burman | 第 20.5.4 节统一用 Burman |
| 77 | 译本 §20.12 末尾（印刷页 398） | 「对某些 $k<\tau$ 而言，越过……所必需的」句子残缺，漏译「某个更高的 $Z_{jk}$ 值本是」 | 第 20.12.4 节按英文补全为完整的因果句 |
| 78 | 原书 §20.13（印刷页 399） | 「$P_{jk}\ge P_{jK}$ for all $j<K$」中的 $j<K$ 应为 $k<K$；$j$ 是终点下标，$K$ 是分析次数 | 第 20.13.1 节改为 $k<K$ 并说明 |
| 79 | 原书表 20.5 标题（印刷页 396） | 「Table 20.5 give the values」语法错误，应为 gives | 第 20.12.2 节改写为「表 20.5 给出」，不照译 |
| 80 | 译本 §20.12（印刷页 395） | 把 well-ordered 译作「良序的」；中文数学里「良序」通常指 well-order（全序且每个非空子集有最小元），与这里的「$\gamma$ 越大边界越低」不是同一个概念 | 第 20.12.1 节用「良序（well-ordered，此处指边界关于 $\gamma$ 单调不增）」并加定义 |

## 复现记录

本讲所有数值由 `code/chapter-20.R` 在 R 4.6.0 + `mvtnorm` 下实际运行，耗时约 4 分 52 秒。输出保存在 `/tmp/ch20-r-output.txt`；数据写入 `data/ch20-naive.csv`、`data/ch20-correct.csv`、`data/ch20-power.csv` 与 `assets/ch20-data.js`。

| 项目 | 结果 | 说明 |
|---|---|---|
| 表 20.1 Simes CTP | 全部 10 个交集 P 值与书一致 | $H_1,\ldots,H_{1234}$ 逐项复算 |
| 表 20.2 调整 P 值 | Bonferroni/Holm/CTP 全部一致 | $(0.048,0.080,0.120,0.320)$、$(0.048,0.060,0.060,0.080)$、$(0.040,0.045,0.060,0.080)$ |
| 表 20.3 Hochberg/BH | 全部临界值与拒绝集合一致 | Hochberg $j'=2$；BH $j'=4$；Bonferroni 无拒绝 |
| 表 20.4 边界 | $a_{1k},b_{1k}$ 五行全部一致 | $k=1$：$-0.928,4.562$；$k=5$：$2.040,2.040$ |
| 表 20.5 常数 | 两组五行全部一致 | Pocock $2.413,2.675,2.817,2.913,2.986$；OBF $2.040,2.303,2.448,2.547,2.621$ |
| 表 20.6/20.7 决策 | 拒绝集合与逐次分析一致 | Pocock：$H_4@2,H_2@3,H_3@4$；OBF：$H_4@3,H_2@4,H_3@4$ |
| 表 20.8 序贯 P 值 | 12 个值全部一致 | 用 (20.8) 反演 OBF 型边界 |
| 表 20.8 Simes 交集 P 值 | 与书一致（用四舍五入后的 P 值） | 例如 $k=4$：$0.020,0.004,0.004,0.006$ |
| 图 20.11 朴素 Ⅰ 类错误 | 峰值 $0.0363$（$\rho=0.8$，$\theta_1=0.625$） | 精确积分；书中为百万次模拟，峰值约 $0.036$ |
| 图 20.12 正确 Ⅰ 类错误 | $\rho=1$ 最大 $0.0141$；$\rho=2$ 最大 $0.0136$ | 均低于 $0.025$，与书一致 |
| 图 20.13 功效 | $\theta_1=1,\theta_2=1$ 为 $0.504$（$\rho=1$）/$0.488$（$\rho=2$） | 与书中曲线一致；$\theta_1=2$ 因早停而更低 |
| 模拟校验 | 20 万次模拟得 $0.0360$，精确值 $0.0359$ | 验证精确积分与模拟一致 |

**未复现/未做**：

- LOFT 试验的原始数据（书中只引用，未给数据）。
- Tamhane–Mehta–Liu、Tamhane–Wu–Mehta、Tamhane–Gou–Jennison–Mehta 的具体边界（书中只述方法，未给完整数值）。
- 书中图 20.11–20.13 的百万次模拟路径；本讲用精确积分，曲线应更平滑，峰值可能在小数第三位上略有差异。
- 表 20.8 的序贯 P 值依赖书中 $C_1'(\gamma)$ 的具体数值；本讲按 (20.8) 用 `mvtnorm` 复算，12 个值与书一致到三位小数。

## 复习清单

- [ ] 能写出 FWER 的强控制定义，并举一个弱控制不够的例子。
- [ ] 能陈述并证明定理 20.1（CTP 强控制 FWER）。
- [ ] 能写出 Bonferroni 与 Simes 交集检验 (20.1)，并说明 Simes 的适用条件。
- [ ] 能解释为什么 Simes 比 Bonferroni 更有力，并给出一个两者分歧的例子。
- [ ] 能写出 Holm 的逐步下降规则与调整 P 值递推 (20.7.1)。
- [ ] 能画出 Holm 的图表示，并解释 $\alpha/3\to\alpha/2\to\alpha$ 的回收。
- [ ] 能写出加权 Bonferroni 的约束 $\sum\alpha_j=\alpha$。
- [ ] 能区分门控与回退，并各举一个适用场景。
- [ ] 能写出「两个主要 + 一个次要」的 CTP 交集检验表。
- [ ] 能解释一般图网络的两个守恒条件（节点权重和为 $\alpha$，出边权重和为 1）。
- [ ] 能用 Wright 简化列出 $p=4$ 时 $H_1$ 需要检查的四个交集。
- [ ] 能计算表 20.2 的三种调整 P 值。
- [ ] 能写出 Hochberg 的 (20.2) 与 BH 的 (20.3)，并说明 step-up 的逻辑。
- [ ] 能解释为什么 BH 在 $j'=4$ 时可以拒绝不满足 $j=3$ 临界值的 $H_{(3)}$。
- [ ] 能说明 FDR 与 FWER 的区别，以及各自适用的试验类型。
- [ ] 能解释主要终点 GST 后朴素检验次要终点的两个膨胀来源。
- [ ] 能写出 (20.8) 的序贯 P 值定义，并说明它为什么不是普通 P 值。
- [ ] 能说明正确 GST 次要检验为什么推荐 $\rho=1$。
- [ ] 能解释表 20.4 中 $H_4$ 为什么不能越过 $H_3$。
- [ ] 能复述 GST Holm 的良序条件 (20.12.1) 及其作用。
- [ ] 能比较 Pocock 型与 OBF 型在 GST Holm 中的早/晚期差异。
- [ ] 能说明 Simes CTP 的 FWER 论证为什么依赖序贯 P 值的单调性。

> **下一讲**：[第 21 讲　多组多阶段试验](21-multi-arm-multi-stage.html) —— 从「多个终点」转向「多个治疗组」：全局 $\chi^2$ 与 $F$ 检验、趋势检验、成对比较的监测、Dunnett 检验，以及带治疗选择的成组序贯 Dunnett。



