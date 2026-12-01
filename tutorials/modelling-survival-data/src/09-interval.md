# 第 9 章　区间删失数据

## 学习目标

读完这一讲，你应该能够：

1. 说清**区间删失**（interval censoring）的定义，并把它写成统一记号 $(L,U]$，说明右删失、左删失、精确观测分别对应哪组 $(L,U)$；
2. 判断一项研究里的删失属于哪一种，并解释为什么"只分析被检出复发的时间"会**系统性地偏向症状被抑制的那一组**；
3. 从一组 $(l_i,u_i]$ 构造 **Turnbull 区间**：端点排序、标 L/U、找"L 紧跟 U"的相邻对，并说明同值端点时为什么 L 排在前；
4. 写出区间删失数据的似然 (9.3)，并推导 Turnbull 的自一致方程 (9.1)；
5. 用 (9.2) 从 $\hat\theta_j$ 还原 $\hat S(t)$，并说清 $\hat S$ 在 Turnbull 区间**内部无定义**意味着什么；
6. 手算例 9.2–9.3 的五点人工数据，得到 $\hat\theta=(0.5333,0.2667,0.2000)$，并解释书中 $\hat S=0.478$ 与 $\hat\theta$ 不自洽的地方；
7. 说明为什么区间删失下**不能**构造偏似然，$\beta$ 与 $h_0(t)$ 必须从完整似然 (9.5) 同时估计；
8. 写出半参数 Turnbull 模型 (9.6)、分段指数模型 (9.7)、Weibull 比例风险模型 (9.8) 的似然，并说清三者的基线假设差别；
9. 复述例 9.5–9.7 的分析：为什么 Turnbull 模型的 AIC（68.884）优于分段指数（80.258），以及三个模型给出的治疗 HR 为什么都在 1.2 附近却不显著；
10. 解释 bootstrap 为什么在区间删失下几乎不可避免，以及为什么本章的 bootstrap SE 与书中不同（1.86 vs 1.488）——分布右偏、似然面平坦；
11. 说出**现况数据**（current status data）的结构与根本限制：只有一个观测时点，$S(t)$ 的形状在检查时点前后无法识别；
12. 识别本章的陷阱：把区间中点当事件时间、把 Turnbull 区间内无定义当成"生存率为 0"、把 $\theta_j$ 当生存率、忽略"筛查检出 vs 区间检出"的混合。

## 先修检查

- 第 2 讲：Kaplan–Meier、Nelson–Aalen、风险集、删失机制（独立删失）；
- 第 3 讲：Cox 模型、偏似然为什么能消掉 $h_0(t)$、Breslow 基线；
- 第 5 讲：Weibull 比例风险模型 $h_0(t)=\lambda\gamma t^{\gamma-1}$、$S_0(t)=\exp(-\lambda t^\gamma)$、AFT 参数化与 PH 参数化的换算；
- 第 6 讲：分段指数模型 (6.3)、用 $\phi=\log\lambda$ 保证 $\lambda>0$；
- 附录 A（极大似然）：对数似然、得分方程、Hessian、用 $-2\log\hat L$ 做似然比检验；
- 基础微积分：链式法则、拉格朗日乘子；
- 一点点数值方法常识：EM 算法、Newton–Raphson、bootstrap。

> **一句话路线图**：9.1 定义区间删失并给出统一记号；9.2 讲不建模时怎么估计生存函数（Turnbull NPMLE）；9.3 讲半参数回归（Turnbull 模型、分段指数）；9.4 讲全参数回归（Weibull、AFT、Royston–Parmar）；9.5 是延伸阅读。

> **本章的贯穿问题**：前八讲的删失都是"事件发生在观测之后"（右删失）。本章处理的是"事件发生在两次观测**之间**"——你不知道确切时刻，只知道落在某个区间里。这个看似温和的信息缺失会带来三个连锁后果：**生存函数在 Turnbull 区间内根本没有定义**、**偏似然不再可用**、**标准误只能靠 bootstrap**。

---

## 9.1 区间删失

### 9.1.1 三种删失其实是一回事

Collett 用一个心脏病研究把三种删失放在同一个画面里。招募 60 岁以上的人，定期检查：

| 情形 | 你观测到的 | 删失类型 |
|---|---|---|
| 到研究结束还没发病，或死于其他原因 | 事件时间 $>t$ | 右删失 |
| 第一次检查时就已患病 | 事件时间 $\le t$ | 左删失 |
| 某次检查正常，下次检查发现患病 | $L<t\le U$ | 区间删失 |

关键洞见是：**右删失和左删失都是区间删失的特例。** 用统一记号 $(L,U]$ 表示"事件时间 $t$ 满足 $L<t\le U$"：

$$
(L,U]=\begin{cases}
(L,U] & \text{普通区间删失}\\
(L,\infty] & \text{右删失}\\
(0,U] & \text{左删失}\\
(t,t] & \text{精确观测（区间无穷小）}
\end{cases}
$$

区间**左开右闭**不是学究气。它消除了一类真实的歧义：如果时间以天计，某人在第 5 天检查正常、第 10 天检查发现患病，事件发生在"第 5 天之后、第 10 天当天或之前"，即 $(5,10]$。如果另一个人在第 5 天检查时就已患病，事件在 $(0,5]$。两个人的区间在 5 这个点上不重叠——这正是我们想要的，因为"第 5 天当天患病"只属于后者。

> **教学补充（为什么右闭）**：若用 $[L,U]$，第 5 天患病的人同时属于 $(0,5]$ 和 $(5,10]$ 的闭包，似然里会出现重复计数。左开右闭让每个可能的事件时刻恰好落在一个区间里。第 8 讲的计数过程格式 $(Start,Stop]$ 用的是同一个约定，理由也相同。

### 9.1.2 例 9.1：溃疡复发试验

一项双盲试验比较两种疗法（A、B）抑制溃疡复发。随机化后第 6、12 个月各做一次内镜；此外，有些患者因症状在预定随访之间来诊，也做了内镜。数据（表 9.1，比利时，43 人）记录：

- `Age`：年龄；
- `Duration`：病程（1 = 不足五年，2 = 五年及以上）；
- `Treat`：A 或 B；
- `Time of Last Visit`：末次随访时间（月）；
- `Result`：该次内镜结果（1 = 未检出溃疡，2 = 检出溃疡）。

**关键的数据整理规则**（表 9.2）：把末次随访的"时间 × 结果"翻译成区间：

| 末次随访 | 结果 | 区间 | 理由 |
|---|---|---|---|
| 2 | 2 | $(0,2]$ | 症状来诊，连 6 个月那次都没等到 |
| 3 | 2 | $(0,3]$ | 同上 |
| 5 | 2 | $(0,5]$ | 同上 |
| 6 | 2 | $(0,6]$ | 6 个月那次检出；此前无阴性记录 |
| 6 | 1 | $(6,\infty]$ | 6 个月阴性后失访 |
| 7 | 2 | $(6,7]$ | 6 个月阴性，7 个月症状来诊检出 |
| 10 | 2 | $(6,10]$ | 6 个月阴性，10 个月症状来诊检出 |
| 12 | 1 | $(12,\infty]$ | 12 个月阴性，研究结束 |
| 12 | 2 | $(6,12]$ | 6 个月阴性，12 个月检出 |

有两点值得停下来想：

1. **为什么 2、3、5 个月的复发是 $(0,t]$ 而不是 $(6,t]$？** 因为这些患者根本没等到 6 个月那次计划随访。他们在这之前就因症状来诊并检出，所以 6 个月那次检查**不存在**，不能假设它阴性。数据整理时"缺失的检查"不能当"阴性"用。
2. **为什么 6 个月检出是 $(0,6]$ 而不是 $(6,6]$？** 因为 6 个月那次是**第一次**内镜；此前没有阴性记录，事件可能发生在随机化后的任何时刻。表 9.2 中 $(0,6]$ 有两个患者（14、15 号），他们的末次随访就是 6 个月且结果阳性。

把表 9.1 的 43 行按这个规则翻译，得到 43 个区间。用 R 复算，区间分布是：

| 区间 | 人数 | | 区间 | 人数 |
|---|---|---|---|---|
| $(0,2]$ | 1 | | $(6,7]$ | 2 |
| $(0,3]$ | 1 | | $(6,10]$ | 1 |
| $(0,5]$ | 1 | | $(6,12]$ | 3 |
| $(0,6]$ | 2 | | $(6,\infty]$ | 3 |
| $(12,\infty]$ | 29 | | | |

29 人右删失在 12 个月，占了三分之二。这正是后面所有模型标准误都很大的原因：**有效信息主要来自那 14 个有事件的人，而且他们的事件时刻都只知道落在某个区间里。**

### 9.1.3 为什么不能"只看检出时间"

一个诱人的简化是：既然只知道检出时间，那就把检出时间当事件时间，做标准生存分析。Collett 指出这会**系统性地偏向症状被抑制的那一组**。

设想两种疗法对真实复发时间的影响完全相同，但新疗法（B）能抑制症状。那么：

- 用 A 的患者一旦复发，症状明显，会在预定随访之间就来诊，**区间检出**，检出时间接近真实复发时间；
- 用 B 的患者复发后没症状，只能等下一次计划内镜，**筛查检出**，检出时间被推迟到 6 或 12 个月。

结果：B 组的"检出时间"看起来更长，于是新疗法显得更有效——**尽管它对真实复发时间毫无作用**。这是第 8 讲不死时间偏倚的近亲：**观测机制与研究分组有关**，把观测时间当事件时间就把这种关联错误地归给了治疗。

> **教学补充（interval censoring 与 informative observation）**：更严格地说，这里的偏倚来自"随访间隔由症状驱动"。若随访间隔与治疗无关（比如所有人都严格按 6/12 个月检查），把检出时间当事件时间仍会有偏（离散化偏倚），但不会系统性地偏向某一组。Collett 的例子说明的是**双重问题**：区间删失 + 观测机制与分组相关。后者已经超出了标准区间删失模型的假定，需要联合模型或因果框架才能处理。

同样不推荐的做法：

- **用区间上限**：所有事件都被推迟，生存率被高估；
- **用区间下限**：所有事件都被提前，生存率被低估；
- **用区间中点**：看起来折中，但当区间宽度与分组相关时，偏倚方向仍然系统性；
- **多重插补**：比中点好，但仍依赖插补模型，且标准误需要 Rubin 规则。

Collett 的立场很明确：区间宽度相对研究历时很短时，用上限/下限可以接受；否则应当用**专门为区间删失发展的方法**，也就是本章剩下的内容。

### 9.1.4 现况数据：区间删失的极端情形

如果研究**只有一个观测时点**，你只知道每个人到那个时点为止是否已发生事件，这就是**现况数据**（current status data）。

- 已发生事件的人：$(0,t]$，左删失；
- 未发生的人：$(t,\infty]$，右删失。

**所有观测非左即右，没有中间态。** 例子：

- 致癌性实验：动物暴露 30 天后处死，检查有无肿瘤。有肿瘤 → $(0,30]$；无肿瘤 → $(30,\infty]$。
- 初潮年龄研究：只问"是否已来潮"。已来潮 → $(0,\text{年龄}]$；未 → $(\text{年龄},\infty]$。

现况数据的根本限制：**你只知道 $S(t)$ 在检查时点那一个值附近的信息，$S$ 在检查时点之前的形状完全无法识别。** 用 Turnbull 方法分析，只会得到两个 Turnbull 区间 $(0,t]$ 与 $(t,\infty]$，即

$$
\hat S(u)=1 \text{ for } u<t,\qquad \hat S(u)=\hat\theta_2 \text{ for } u\ge t,
$$

其中 $\hat\theta_2$ 就是未发生事件的比例。这不是方法不够好，是数据本身没有更多信息。想估计中位发病时间，必须**在不同时点对不同的个体做检查**（多重现况数据），或者借助参数模型的外推。

> **教学补充（现况数据的别名）**：文献里也叫 **case I interval-censored data**（区间删失 I 型）。相应地，每个个体有多个检查时点的叫 **case II**。本章的溃疡数据是 case II。两者的似然形式相同，但 case I 的识别性差得多。

---

## 9.2 生存函数的估计

### 9.2.1 Turnbull 区间怎么找

Kaplan–Meier 估计在相邻事件时刻之间取常数，只在事件时刻跳。区间删失下，估计仍然是阶梯函数，但**在某些区间内部没有定义**——这些区间叫 **Turnbull 区间**。

构造规则（Collett 的表述）：

1. 把所有区间的**下界与上界**放在一起升序排列；
2. 每个端点标记它是某个区间的下界（L）还是上界（U）；
3. 找"**L 紧跟 U**"的相邻对 $(a_j,b_j]$——这就是 Turnbull 区间。

**同值端点的排序规则**：若一个区间的下界恰好等于另一个区间的上界（比如 $(3,6]$ 与 $(6,9]$），下界 L 排在 U **之后**。理由：$(3,6]$ 不含 6，$(6,9]$ 从 6 之后开始，所以 6 作为下界所代表的时刻严格晚于 6 作为上界所代表的时刻。这条规则消除了"6 到底属于谁"的歧义。

**例 9.2**（书中人工数据，5 个观测）：

$$
(3,6]\quad (0,7]\quad (4,9]\quad (8,10]\quad (14,\infty]
$$

端点排序并标记：

| 0 | 3 | 4 | 6 | 7 | 8 | 9 | 10 | 14 | $\infty$ |
|---|---|---|---|---|---|---|---|---|---|
| L | L | L | U | U | L | U | U | L | U |

扫描"L 紧跟 U"的相邻对：

- 4(L) → 6(U)：**(4,6]**
- 8(L) → 9(U)：**(8,9]**
- 14(L) → ∞(U)：**(14,∞]**

所以三个 Turnbull 区间是 $(4,6]$、$(8,9]$、$(14,\infty]$。$\hat S(t)$ 在它们**之间**取常数，在它们**内部**没有定义。

注意 7(U) → 8(L) 不是 Turnbull 区间：L 紧跟 U 才构成，U 紧跟 L 只是两个区间之间的空隙。空隙上 $\hat S$ 有定义（取常数），只是没有跳。

> **教学补充（为什么 Turnbull 区间内无定义）**：Turnbull 区间的存在意味着"所有把事件放在这个区间内的分配方式，似然都一样大"。数据无法区分区间内哪一点更可能。所以 NPMLE 不是"区间内取某个值"，而是"区间内根本不给值"。这与 KM 在事件时刻之间取常数不同：KM 的常数是**确定的**，Turnbull 区间内是**不可识别的**。

### 9.2.2 似然与自一致方程

设观测为 $(l_i,u_i]$，$i=1,\dots,n$。第 $i$ 个观测的似然是"事件落在该区间内"的概率：

$$
P(l_i<T\le u_i)=S(l_i)-S(u_i).
$$

于是完整似然（式 9.3）：

$$
L=\prod_{i=1}^n\{S(l_i)-S(u_i)\}. \tag{9.3}
$$

把全部端点去重排序为 $\tau_0=0<\tau_1<\dots<\tau_r=\infty$，令 $\theta_j$ 为事件落在 $(\tau_{j-1},\tau_j]$ 的概率。定义 $\alpha_{ij}=1$ 若第 $j$ 个小区间含于第 $i$ 个观测区间，否则 0。则

$$
L=\prod_{i=1}^n\left\{\sum_{j=1}^r\alpha_{ij}\theta_j\right\},\qquad
\theta_j\ge 0,\ \sum_j\theta_j=1.
$$

**推导 (9.1)**。对数似然加拉格朗日乘子：

$$
\log L_0=\sum_i\log\left\{\sum_j\alpha_{ij}\theta_j\right\}+\lambda\left(\sum_j\theta_j-1\right).
$$

对 $\theta_j$ 求导并令其为零：

$$
\sum_i\frac{\alpha_{ij}}{\sum_k\alpha_{ik}\theta_k}+\lambda=0.
$$

两边乘 $\theta_j$：

$$
\sum_i\frac{\alpha_{ij}\theta_j}{\sum_k\alpha_{ik}\theta_k}+\lambda\theta_j=0. \tag{9.4}
$$

对 $j$ 求和，利用 $\sum_j\theta_j=1$ 与 $\sum_j\alpha_{ij}\theta_j/\sum_k\alpha_{ik}\theta_k=1$：

$$
\sum_i 1+\lambda=0\ \Longrightarrow\ \lambda=-n.
$$

代回 (9.4)：

$$
\theta_j=\frac1n\sum_{i=1}^n\frac{\alpha_{ij}\theta_j}{\sum_k\alpha_{ik}\theta_k}. \tag{9.1}
$$

这就是 **Turnbull 自一致方程**。它的含义很漂亮：$\theta_j$ 等于"每个观测把它的概率质量按比例分给覆盖它的各 Turnbull 区间后，第 $j$ 个区间分到的份额的平均值"。

**为什么叫"自一致"**：方程右边依赖 $\theta$，左边是 $\theta$。用不动点迭代求解——给定当前 $\hat\theta$，算每个观测的分配权重，重新平均，得到新的 $\hat\theta$，重复。这正是 EM 算法的 E 步与 M 步。Collett 在 9.2.1 节末点明：这个过程就是 EM。

> **教学补充（EM 的收敛）**：EM 单调增加似然，但可能很慢。书中提到 ICM（迭代凸下界）与 EMICM（两者结合）作为加速替代。实际软件（R 的 `interval` 包、`icenReg`）默认用 EMICM 或 ICM。本章的 R 脚本用最朴素的 EM，对 43 个观测只需几十次迭代。

### 9.2.3 从 $\hat\theta$ 还原 $\hat S$

由式 (9.2)：

$$
\hat S(t)=\sum_{j:\,b_j>t}\hat\theta_j, \tag{9.2}
$$

即"所有上界超过 $t$ 的 Turnbull 区间的质量之和"。等价的分段写法：

$$
\hat S(t)=
\begin{cases}
1, & t\le a_1,\\
1-\hat\theta_1-\dots-\hat\theta_j, & b_j\le t\le a_{j+1},\ j=1,\dots,m-1,\\
0, & t\ge b_m.
\end{cases}
$$

注意中间那行用的是 $b_j\le t\le a_{j+1}$：$\hat S$ 在**两个 Turnbull 区间之间**有定义，在 Turnbull 区间**内部**没有定义。

### 9.2.4 例 9.3：手算五点数据

继续例 9.2 的五个观测，Turnbull 区间为 $(4,6]$、$(8,9]$、$(14,\infty]$。计算 $\alpha_{ij}$（表 9.3）：

| $j$ | 区间 | $\alpha_{1j}$ | $\alpha_{2j}$ | $\alpha_{3j}$ | $\alpha_{4j}$ | $\alpha_{5j}$ |
|---|---|---|---|---|---|---|
| 1 | $(4,6]$ | 1 | 1 | 1 | 0 | 0 |
| 2 | $(8,9]$ | 0 | 0 | 1 | 1 | 0 |
| 3 | $(14,\infty]$ | 0 | 0 | 0 | 0 | 1 |

逐行核对：

- 观测 1 是 $(3,6]$，覆盖 $(4,6]$（$\alpha_{11}=1$），不覆盖 $(8,9]$ 或 $(14,\infty]$；
- 观测 2 是 $(0,7]$，覆盖 $(4,6]$；不覆盖 $(8,9]$（8 > 7）；
- 观测 3 是 $(4,9]$，覆盖 $(4,6]$ 与 $(8,9]$；
- 观测 4 是 $(8,10]$，覆盖 $(8,9]$；
- 观测 5 是 $(14,\infty]$，只覆盖 $(14,\infty]$。

代入 (9.1)，$n=5$：

$$
\hat\theta_1=\frac15\left\{\frac{\hat\theta_1}{\hat\theta_1}+\frac{\hat\theta_1}{\hat\theta_1}+\frac{\hat\theta_1}{\hat\theta_1+\hat\theta_2}\right\}
=\frac15\left(\frac{3\hat\theta_1+2\hat\theta_2}{\hat\theta_1+\hat\theta_2}\right),
$$

$$
\hat\theta_2=\frac15\left\{\frac{\hat\theta_2}{\hat\theta_1+\hat\theta_2}+\frac{\hat\theta_2}{\hat\theta_1+\hat\theta_2}+\frac{\hat\theta_2}{\hat\theta_2}\right\}
=\frac15\left(\frac{\hat\theta_1+2\hat\theta_2}{\hat\theta_1+\hat\theta_2}\right),
$$

$$
\hat\theta_3=\frac15\cdot\frac{\hat\theta_3}{\hat\theta_3}=\frac15=0.2.
$$

解前两式（加上 $\hat\theta_1+\hat\theta_2=0.8$）：用 R 数值求解，得

$$
\hat\theta_1=0.5333,\qquad \hat\theta_2=0.2667,\qquad \hat\theta_3=0.2000.
$$

于是

$$
\hat S(t)=
\begin{cases}
1.000, & 0\le t\le 4,\\
1-0.5333=0.4667, & 6\le t\le 8,\\
0.2000, & 9\le t\le 14.
\end{cases}
$$

**这里有一处必须指出的不一致**：书中写的是

$$
\hat S(t)=
\begin{cases}
1.000, & 0\le t\le 4,\\
\mathbf{0.478}, & 6\le t\le 8,\\
0.200, & 9\le t\le 14.
\end{cases}
$$

但由它自己的 $\hat\theta_1=0.5333$，$1-0.5333=0.4667$，不是 0.478。我检查过：无论用哪种合理的 $\alpha_{ij}$ 定义、无论 $\hat\theta$ 取几位小数，$1-\hat\theta_1$ 都不可能等于 0.478。0.478 与 0.4667 差 0.0113，恰好接近 $0.5333-0.522$，但不构成任何我能识别的口径差异。

**结论**：书中 0.478 很可能是排版或计算笔误。讲义这里给出由 $\hat\theta$ 推出的 0.4667，并在 R 脚本里注明。**不强行凑成 0.478**——这是本项目的一贯做法：能复现的复现，不能复现的如实标注。

> **教学补充（这个小矛盾的教学价值）**：区间删失的教材很容易出现这类小错，因为 $\hat\theta$ 与 $\hat S$ 的对应关系反直觉：$\theta_1$ 是"事件落在第一个 Turnbull 区间内"的概率，而 $S$ 在第一个 Turnbull 区间**之后**才下降 $\theta_1$。读者如果只记"$\hat S=1-\hat\theta$"，就会在多个 Turnbull 区间时算错。正确的算法永远是 (9.2)：**求和所有上界超过 $t$ 的 $\theta$**。

### 9.2.5 例 9.4：溃疡数据的 Turnbull 估计

对表 9.1 的数据，按治疗组分别做 Turnbull NPMLE。R 复算结果：

**治疗 A**（$n=18$）：

| Turnbull 区间 | $\hat\theta_j$ | | $\hat S(t)$ |
|---|---|---|---|
| $(0,2]$ | 0.1579 | | $t<2$：1.000 |
| $(6,12]$ | 0.0648 | | $2\le t\le 6$：0.842 |
| $(12,\infty]$ | 0.7773 | | $7\le t\le 12$：0.777 |

**治疗 B**（$n=25$）：

| Turnbull 区间 | $\hat\theta_j$ | | $\hat S(t)$ |
|---|---|---|---|
| $(0,5]$ | 0.0833 | | $t<5$：1.000 |
| $(6,7]$ | 0.2083 | | $5\le t\le 6$：0.917 |
| $(12,\infty]$ | 0.7083 | | $7\le t\le 12$：0.708 |

与书中完全一致：A 组 $\hat S=0.842$（$2\le t\le 6$）、$0.777$（$t=12$）；B 组 $0.917$（$5\le t\le 6$）、$0.708$（$7\le t\le 12$）。

**注意 Turnbull 区间的位置本身就有信息**：A 组的第一个 Turnbull 区间是 $(0,2]$，B 组是 $(0,5]$。这说明 A 组最早的事件可能早于 2 个月，B 组最早的可能晚于 5 个月——但都只是"可能"，数据没有告诉我们更多。

```html
<div class="viz" data-viz>
  <div class="viz-head">
    <p class="viz-title">教程图 9.1　Turnbull 区间是怎么找出来的</p>
    <p class="viz-sub">上排是 5 个观测区间（例 9.2 的人工数据），下排是把全部端点排序后的 L/U 标记。点击"下一步"逐步演示扫描过程；Turnbull 区间就是"L 紧跟 U"的相邻对。</p>
  </div>
  <div class="viz-body">
    <div class="viz-controls">
      <div class="ctl">
        <label for="tb-step">扫描进度</label>
        <input type="range" id="tb-step" min="0" max="10" step="1" value="0">
        <output id="tb-step-val">0 / 10</output>
      </div>
      <div class="ctl">
        <label for="tb-show">显示</label>
        <select id="tb-show">
          <option value="ex" selected>例 9.2 人工数据</option>
          <option value="ulcer">溃疡数据（全部）</option>
        </select>
      </div>
    </div>
    <div id="tb-chart"></div>
    <div class="viz-readout" id="tb-readout"></div>
  </div>
</div>
<script>
(function () {
  function init() {
    var host = document.getElementById("tb-chart");
    if (!host) return;
    var D = window.SurvData && window.SurvData.ch09;
    if (!D) return;

    var slider = document.getElementById("tb-step");
    var sliderOut = document.getElementById("tb-step-val");
    var sel = document.getElementById("tb-show");
    var readout = document.getElementById("tb-readout");

    // 例 9.2：5 个观测
    var EX_OBS = [
      { l: 3, u: 6 }, { l: 0, u: 7 }, { l: 4, u: 9 },
      { l: 8, u: 10 }, { l: 14, u: Infinity }
    ];

    function buildPoints(obs) {
      var pts = [];
      obs.forEach(function (o, i) {
        pts.push({ v: o.l, kind: "L", src: i });
        pts.push({ v: o.u, kind: "U", src: i });
      });
      // 排序：值升序；同值时 L 排在 U 之后（左开右闭）
      pts.sort(function (a, b) {
        if (a.v !== b.v) return a.v - b.v;
        if (a.kind === b.kind) return a.src - b.src;
        return a.kind === "U" ? -1 : 1;
      });
      return pts;
    }

    function findTB(pts) {
      var out = [];
      for (var i = 0; i < pts.length - 1; i++) {
        if (pts[i].kind === "L" && pts[i + 1].kind === "U") {
          out.push({ a: pts[i].v, b: pts[i + 1].v });
        }
      }
      return out;
    }

    function draw() {
      var mode = sel.value;
      var obs = mode === "ex" ? EX_OBS : D.ulcer.map(function (r) {
        return { l: +r.l, u: r.u === "Inf" ? Infinity : +r.u };
      });
      var pts = buildPoints(obs);
      var tb = findTB(pts);
      var step = Math.min(+slider.value, pts.length - 1);
      slider.max = pts.length - 1;
      sliderOut.textContent = (step + 1) + " / " + pts.length;

      host.innerHTML = "";
      var W = 800, H = 330;
      var margin = { top: 20, right: 24, bottom: 30, left: 24 };
      var svg = document.createElementNS("http://www.w3.org/2000/svg", "svg");
      svg.setAttribute("viewBox", "0 0 " + W + " " + H);
      svg.setAttribute("preserveAspectRatio", "xMidYMid meet");
      host.appendChild(svg);
      function mk(tag, attrs) {
        var e = document.createElementNS("http://www.w3.org/2000/svg", tag);
        for (var k in attrs) e.setAttribute(k, attrs[k]);
        svg.appendChild(e);
        return e;
      }

      // 时间轴范围
      var tmax = 0;
      obs.forEach(function (o) { if (isFinite(o.u)) tmax = Math.max(tmax, o.u); else tmax = Math.max(tmax, o.l); });
      tmax = tmax * 1.12 + 1;
      var x = function (t) { return margin.left + (t / tmax) * (W - margin.left - margin.right); };

      // 上排：观测区间
      var rowH = mode === "ex" ? 34 : 6;
      var y0 = 18;
      var nrow = Math.min(obs.length, mode === "ex" ? 5 : 43);
      obs.slice(0, nrow).forEach(function (o, i) {
        var yy = y0 + i * rowH;
        var x1 = x(o.l), x2 = isFinite(o.u) ? x(o.u) : W - margin.right;
        mk("line", { x1: x1, x2: x2, y1: yy, y2: yy, stroke: "var(--series-1)", "stroke-width": 2.4, opacity: 0.55 });
        mk("line", { x1: x1, x2: x1, y1: yy - 5, y2: yy + 5, stroke: "var(--series-1)", "stroke-width": 1.6 });
        if (isFinite(o.u)) mk("line", { x1: x2, x2: x2, y1: yy - 5, y2: yy + 5, stroke: "var(--series-1)", "stroke-width": 1.6 });
        if (mode === "ex") {
          var last = i === nrow - 1;
          var tx = mk("text", last
            ? { x: x1, y: yy - 9, "text-anchor": "start", "font-size": "11", fill: "var(--ink-3)" }
            : { x: x2 + 8, y: yy + 4, "text-anchor": "start", "font-size": "11", fill: "var(--ink-3)" });
          tx.textContent = "(" + o.l + "," + (isFinite(o.u) ? o.u : "∞") + "]";
        }
      });

      // 下排：端点标记
      var yb = y0 + nrow * rowH + 46;
      var n = pts.length;
      var stepW = Math.min(30, (W - margin.left - margin.right) / Math.max(1, n - 1));
      var xp = function (i) { return margin.left + 16 + i * stepW; };
      mk("line", { x1: margin.left, x2: W - margin.right, y1: yb, y2: yb, stroke: "var(--line-strong)", "stroke-width": 1 });
      pts.forEach(function (p, i) {
        var col = p.kind === "L" ? "var(--series-2)" : "var(--series-3)";
        var active = i <= step;
        var r = mk("circle", {
          cx: xp(i), cy: yb, r: 7,
          fill: active ? col : "var(--surface-2)",
          stroke: col, "stroke-width": 1.6,
          opacity: active ? 1 : 0.35
        });
        var tx = mk("text", {
          x: xp(i), y: yb - 14, "text-anchor": "middle", "font-size": "10",
          fill: active ? col : "var(--ink-3)", opacity: active ? 1 : 0.4
        });
        tx.textContent = isFinite(p.v) ? p.v : "∞";
        var ty = mk("text", {
          x: xp(i), y: yb + 22, "text-anchor": "middle", "font-size": "10",
          fill: active ? col : "var(--ink-3)", opacity: active ? 1 : 0.4
        });
        ty.textContent = p.kind;
      });

      // 已扫描到的 Turnbull 区间
      var found = [];
      for (var i = 0; i < step && i < n - 1; i++) {
        if (pts[i].kind === "L" && pts[i + 1].kind === "U") {
          found.push({ i: i, a: pts[i].v, b: pts[i + 1].v });
        }
      }
      found.forEach(function (f) {
        var xa = xp(f.i), xb = xp(f.i + 1);
        mk("rect", {
          x: xa - 10, y: yb - 12, width: (xb - xa) + 20, height: 24,
          fill: "var(--series-4)", opacity: 0.16, rx: 4
        });
      });

      // 底部时间轴（仅例 9.2）
      if (mode === "ex") {
        var ya = yb + 40;
        mk("line", { x1: x(margin.left ? 0 : 0), x2: x(tmax), y1: ya, y2: ya, stroke: "var(--line)", "stroke-width": 1 });
        for (var t = 0; t <= tmax; t += 2) {
          mk("line", { x1: x(t), x2: x(t), y1: ya, y2: ya + 4, stroke: "var(--line)", "stroke-width": 1 });
          var tl = mk("text", { x: x(t), y: ya + 16, "text-anchor": "middle", "font-size": "10", fill: "var(--ink-3)" });
          tl.textContent = t;
        }
      }

      var html = "";
      html += "<span><span class='k'>已扫描端点</span><b>" + (step + 1) + " / " + n + "</b></span>";
      html += "<span><span class='k'>已找到 Turnbull 区间</span><b>" + found.length + "</b></span>";
      html += "<span><span class='k'>全部 Turnbull 区间</span><b>" +
        tb.map(function (o) { return "(" + o.a + "," + (isFinite(o.b) ? o.b : "∞") + "]"; }).join(" ") +
        "</b></span>";
      if (found.length) {
        html += "<span style='flex-basis:100%'><span class='k'>本次高亮</span>" +
          found.map(function (f) { return "(" + f.a + "," + (isFinite(f.b) ? f.b : "∞") + "]"; }).join(" ") +
          "　—— 当前端点是 L，下一个端点是 U，构成 Turnbull 区间。</span>";
      } else {
        html += "<span style='flex-basis:100%;color:var(--ink-3)'>继续拖动滑块：只有「L 紧跟 U」才构成 Turnbull 区间。</span>";
      }
      readout.innerHTML = html;
    }

    slider.addEventListener("input", draw);
    sel.addEventListener("change", function () { slider.value = 0; draw(); });
    draw();
    host.closest("[data-viz]").__redraw = draw;
  }
  (window.__viz = window.__viz || []).push(init);
})();
</script>
```

```html
<div class="viz" data-viz>
  <div class="viz-head">
    <p class="viz-title">教程图 9.2　Turnbull 生存函数估计：溃疡数据</p>
    <p class="viz-sub">按治疗组分别做 NPMLE。阴影带是 Turnbull 区间——估计的生存函数在这些区间内部没有定义。拖动滑块可以查看任一时刻的 $\hat S(t)$。</p>
  </div>
  <div class="viz-body">
    <div class="viz-controls">
      <div class="ctl" style="min-width:260px">
        <label for="tb2-t">查看时刻 t</label>
        <input type="range" id="tb2-t" min="0" max="12" step="0.5" value="6">
        <output id="tb2-t-val">6.0</output>
      </div>
      <div class="ctl">
        <label for="tb2-show">显示</label>
        <select id="tb2-show">
          <option value="both" selected>两组一起</option>
          <option value="A">只看治疗 A</option>
          <option value="B">只看治疗 B</option>
        </select>
      </div>
    </div>
    <div id="tb2-chart"></div>
    <div class="viz-readout" id="tb2-readout"></div>
  </div>
</div>
<script>
(function () {
  function init() {
    var host = document.getElementById("tb2-chart");
    if (!host) return;
    var D = window.SurvData && window.SurvData.ch09;
    if (!D) return;

    var slider = document.getElementById("tb2-t");
    var sliderOut = document.getElementById("tb2-t-val");
    var sel = document.getElementById("tb2-show");
    var readout = document.getElementById("tb2-readout");

    // Turnbull 区间（来自 R 复算）
    var TB = {
      A: [{ a: 0, b: 2, th: 0.1579 }, { a: 6, b: 12, th: 0.0648 }, { a: 12, b: Infinity, th: 0.7773 }],
      B: [{ a: 0, b: 5, th: 0.0833 }, { a: 6, b: 7, th: 0.2083 }, { a: 12, b: Infinity, th: 0.7083 }]
    };

    function S(t, tb) {
      var s = 0;
      for (var j = 0; j < tb.length; j++) if (tb[j].b > t) s += tb[j].th;
      return s;
    }
    function inTB(t, tb) {
      for (var j = 0; j < tb.length; j++) if (t > tb[j].a && t < tb[j].b) return tb[j];
      return null;
    }
    // 画阶梯：在 Turnbull 区间之间取值，区间内断开
    function segs(tb, tmax) {
      var out = [];
      // 由 (9.2)：S 在 [b_j, a_{j+1}] 上为 sum_{b>t} theta
      var knots = [];
      tb.forEach(function (o) { knots.push(o.a); if (isFinite(o.b)) knots.push(o.b); });
      knots = knots.filter(function (v, i, a) { return a.indexOf(v) === i; }).sort(function (a, b) { return a - b; });
      for (var i = 0; i < knots.length; i++) {
        var lo = knots[i], hi = i + 1 < knots.length ? knots[i + 1] : tmax;
        if (hi <= lo) continue;
        var mid = (lo + hi) / 2;
        if (inTB(mid, tb)) continue;   // 区间内不画
        out.push([[lo, S(lo, tb)], [hi, S(lo, tb)]]);
      }
      return out;
    }

    function draw() {
      var t0 = +slider.value;
      var mode = sel.value;
      sliderOut.textContent = t0.toFixed(1);

      host.innerHTML = "";
      var c = new window.Surv.Chart(host, {
        height: 320, margin: { top: 22, right: 150, bottom: 48, left: 60 },
        xDomain: [0, 12.6], yDomain: [0, 1.02], xTicks: 7, yTicks: 5,
        xLabel: "随机化后时间（月）", yLabel: "生存函数 S(t)",
        xFormat: function (v) { return v.toFixed(0); },
        yFormat: function (v) { return v.toFixed(1); }
      });
      c.setScales([0, 12.6], [0, 1.02]).axes();

      var groups = mode === "both" ? ["A", "B"] : [mode];
      var cols = { A: "var(--series-1)", B: "var(--series-2)" };

      groups.forEach(function (g, gi) {
        var tb = TB[g];
        // Turnbull 区间：单组时用阴影铺满，两组时改用顶部括号，避免两层阴影叠加
        if (groups.length === 1) {
          tb.forEach(function (o) {
            var hi = isFinite(o.b) ? o.b : 12.6;
            c.rect(o.a, 0, hi - o.a, 1.02, { color: "var(--series-4)", opacity: 0.09 });
          });
        } else if (gi === 0) {
          // 两组同时显示时，用并集阴影（避免两层叠加或顶部括号被误读成数据）
          var all = TB.A.concat(TB.B);
          all.forEach(function (o) {
            var hi = isFinite(o.b) ? o.b : 12.6;
            c.rect(o.a, 0, hi - o.a, 1.02, { color: "var(--series-4)", opacity: 0.06 });
          });
        }
        // 阶梯段
        segs(tb, 12.6).forEach(function (s) {
          c.line(s, { color: cols[g], width: 2.4 });
        });
        // 已定义处的端点：t=0 与各 Turnbull 区间的右端点
        var marks = [[0, S(0, tb)]];
        tb.forEach(function (o) {
          if (isFinite(o.b) && o.b <= 12) marks.push([o.b, S(o.b, tb)]);
        });
        c.dots(marks, { color: cols[g], r: 3.6 });
        c.label(12.6, S(12, tb), g === "A" ? "治疗 A" : "治疗 B", {
          color: cols[g], dx: 6, dy: 4
        });
      });

      // 当前时刻
      c.vline(t0, { color: "var(--ink-3)", dash: "3 3" });

      var html = "";
      ["A", "B"].forEach(function (g) {
        var tb = TB[g];
        var inside = inTB(t0, tb);
        var val = S(t0, tb);
        var label = g === "A" ? "治疗 A" : "治疗 B";
        if (inside) {
          html += "<span><span class='k'>" + label + " 在 t=" + t0.toFixed(1) + "</span><b>无定义</b>" +
            "（落在 Turnbull 区间 (" + inside.a + "," + (isFinite(inside.b) ? inside.b : "∞") + "] 内）</span>";
        } else {
          html += "<span><span class='k'>" + label + " 在 t=" + t0.toFixed(1) + "</span><b>" +
            val.toFixed(3) + "</b></span>";
        }
      });
      var inAny = inTB(t0, TB.A) || inTB(t0, TB.B);
      var bandName = groups.length === 1 ? "阴影带" : "阴影带（两组 Turnbull 区间的并集）";
      html += "<span style='flex-basis:100%;color:var(--ink-3)'>" +
        (inAny
          ? bandName + "内没有曲线：这不是「生存率为 0」，而是「数据无法区分区间内哪一点」。"
          : "在 " + bandName + "之外，估计是阶梯常数。拖动滑块穿过这些区间，可以看到数值「消失」再「重现」。") +
        "</span>";
      readout.innerHTML = html;
    }

    slider.addEventListener("input", draw);
    sel.addEventListener("change", draw);
    draw();
    host.closest("[data-viz]").__redraw = draw;
  }
  (window.__viz = window.__viz || []).push(init);
})();
</script>
```

---

## 9.3 半参数比例风险模型

### 9.3.1 为什么偏似然行不通

Cox 模型的偏似然之所以能消掉 $h_0(t)$，靠的是风险集内的**比值**：

$$
\frac{\exp(\beta'x_i)}{\sum_{l\in R(t_i)}\exp(\beta'x_l)}.
$$

分母要求：在事件时刻 $t_i$，风险集里每个人的 $\exp(\beta'x_l)$ 都已知。右删失数据满足这一点——$t_i$ 时刻还活着的人，协变量都在基线时测过。

区间删失数据不满足。事件只知道落在 $(l_i,u_i]$ 内，**连事件发生在哪个时刻都不知道**，更谈不上"在 $t_i$ 时刻的风险集"。所以：

> **区间删失下没有偏似然。$\beta$ 与 $h_0(t)$ 必须从完整似然 (9.5) 同时估计。**

完整似然：

$$
L=\prod_{i=1}^n P(l_i<T\le u_i)=\prod_{i=1}^n\{S_i(l_i)-S_i(u_i)\}. \tag{9.5}
$$

三种特殊观测的贡献：

| 观测类型 | $(l_i,u_i]$ | 似然贡献 |
|---|---|---|
| 右删失 | $(l_i,\infty]$ | $S_i(l_i)-0=S_i(l_i)$ |
| 左删失 | $(0,u_i]$ | $1-S_i(u_i)$ |
| 精确 | $(t_i,t_i]$ | $f_i(t_i)=-\mathrm dS_i(t_i)/\mathrm dt$ |

最后一行需要解释：当 $l_i=u_i$ 时，区间无穷小，$S(l)-S(u)\to f(t)\,\mathrm dt$。在连续分布下这是密度；在离散化的 Turnbull 框架下，它退化为"该点上的概率质量"。

> **教学补充（精确观测在 Turnbull 框架下怎么处理）**：Turnbull 的 NPMLE 假定事件时间可以落在任意端点之间，精确观测 $(t,t]$ 会迫使 $t$ 成为一个端点，并在该点产生一个跳跃。实际数据里精确观测很少，多数软件会把它当成一个极窄区间 $(t-\epsilon,t]$ 处理。这是一个数值技巧，不是理论要求。

### 9.3.2 半参数 Turnbull 模型

思路：把基线生存函数取成 Turnbull NPMLE 的形状——在相邻 Turnbull 区间之间常数。

设有 $m$ 个 Turnbull 区间 $(a_j,b_j]$，$S_0(t)$ 在

$$
(0,a_1],\ (b_1,a_2],\ \dots,\ (b_{m-1},a_m],\ (b_m,\infty]
$$

这 $r$ 个区间上分别取常数 $\zeta_1,\dots,\zeta_r$。于是

$$
S_0(t)=\zeta_k,\quad t\text{ 在第 }k\text{ 个区间}.
$$

对应的基线累积风险是 $-\log\zeta_k$，风险函数由累积风险的增量构造。

完整似然（式 9.6）：

$$
\prod_{i=1}^n\left\{S_0(l_i)^{\exp(\beta'x_i)}-S_0(u_i)^{\exp(\beta'x_i)}\right\}. \tag{9.6}
$$

这个模型是 Cox 模型在区间删失下的对应物：基线非参数，回归参数化。

**拟合**：对 $\beta$ 与 $\zeta$ 同时最大化 (9.6)。软件通常用 EMICM。**标准误只能靠 bootstrap**，理由在 9.2 节已经埋下：$\zeta$ 的个数随样本量增长，附录 A 的基于固定维数参数的似然理论不适用。

> **教学补充（为什么 $\zeta$ 的个数会增长）**：Turnbull 区间的个数由数据中的**不同端点**决定。样本量越大，端点的可能取值越多，区间越细，$\zeta$ 越多。这是非参数模型的典型特征：参数个数不是固定的。因此不能直接用 Fisher 信息矩阵算标准误——那个矩阵的维数在增长，渐近理论需要更精细的处理（经验过程理论）。

### 9.3.3 例 9.5：溃疡数据的 Turnbull 模型

先用表 9.2 的区间确定 Turnbull 区间。43 个观测的端点排序后，"L 紧跟 U"的位置给出三个 Turnbull 区间：

$$
(0,2],\qquad (6,7],\qquad (12,\infty].
$$

所以基线生存函数只有**两个**自由参数，对应区间 $(2,6]$ 与 $(7,12]$。

R 复算（手写 EM + BFGS）：

| 模型 | $-2\log\hat L$ | 书中 |
|---|---|---|
| 空模型 | 62.982 | 62.982 |
| Treat | 62.884 | 62.884 |
| Age + Duration + Treat | 62.566 | 62.566 |

三个值**完全一致**。治疗的对数风险比：

$$
\hat\beta_{\text{Treat}}=0.195,\qquad \widehat{\text{HR}}=e^{0.195}=1.216,
$$

与书中完全相同。基线生存函数：

$$
\hat S_0(2,6]=0.896,\qquad \hat S_0(7,12]=0.759,
$$

治疗 B 组：

$$
\hat S_B(2,6]=0.896^{1.216}=0.875,\qquad \hat S_B(7,12]=0.759^{1.216}=0.715,
$$

表 9.4 的四个数全部对上。

**年龄与病程的检验**：$62.884-62.566=0.318$，自由度 2，$p\approx0.85$。年龄与病程都不显著。**治疗的检验**：$62.982-62.884=0.098$，自由度 1，$p\approx0.75$。治疗也不显著。

**标准误**：书中用 10,000 次 bootstrap，得 $\widehat{\text{SE}}(\hat\beta)=1.488$，95% CI 为

$$
\exp(0.195\pm1.96\times1.488)=(0.066,\ 22.442).
$$

这个区间宽得惊人——从"风险降低 93%"到"风险增加 22 倍"。原因是数据里只有 14 个事件，而且事件时刻都只知道落在区间里。

**我们的 bootstrap 结果不同**：2,000 次重抽样，$\widehat{\text{SE}}=1.86$，百分位区间 $(0.344,8.408)$，正态近似 $(0.032,46.5)$。差异的原因值得说清楚：

1. **重抽样次数**：2,000 vs 10,000。但这不足以解释 1.86 vs 1.49 的差距。
2. **分布极度右偏**：bootstrap 的 $\hat\beta$ 中位数是 0.207（接近点估计 0.195），但均值 0.468，最大值 15.0。1% 分位是 $-1.36$，99% 分位是 $12.4$。少数重抽样样本里，治疗效应跑到极远处，把标准差拉大了。
3. **似然面平坦**：只有 14 个事件，且 $(6,12]$ 区间只有 3 个观测，$\beta$ 的识别主要靠这几个点。不同重抽样样本之间，$\beta$ 的估计可以差很多。

**这不是"书错了"或"我们错了"**，而是 bootstrap 在极小样本、平坦似然下的正常表现：**SE 本身就是一个很不稳定的量**。书中的 1.488 是 10,000 次重抽样的一个实现，我们的 1.86 是另一个实现；两者的量级一致（都远大于 1），结论一致（不显著）。讲义如实给出两个数，并建议：这种情形下**不要迷信任何一个 SE**，应当报告完整的似然或 bootstrap 分布。

```html
<div class="viz" data-viz>
  <div class="viz-head">
    <p class="viz-title">教程图 9.3　bootstrap 分布：为什么 SE 不可靠</p>
    <p class="viz-sub">2,000 次重抽样得到的 $\hat\beta_{\text{Treat}}$ 直方图。点估计 0.195，中位数 0.207，但右尾一直延伸到 15。拖动阈值可以看"去掉最大的 k% 后 SE 变成多少"。</p>
  </div>
  <div class="viz-body">
    <div class="viz-controls">
      <div class="ctl" style="min-width:280px">
        <label for="boot-trim">截去最大的比例</label>
        <input type="range" id="boot-trim" min="0" max="10" step="0.5" value="0">
        <output id="boot-trim-val">0%</output>
      </div>
      <div class="ctl">
        <label for="boot-xmax">横轴上限</label>
        <select id="boot-xmax">
          <option value="3" selected>±3</option>
          <option value="6">±6</option>
          <option value="16">全范围（到 16）</option>
        </select>
      </div>
    </div>
    <div id="boot-chart"></div>
    <div class="viz-readout" id="boot-readout"></div>
  </div>
</div>
<script>
(function () {
  function init() {
    var host = document.getElementById("boot-chart");
    if (!host) return;
    var D = window.SurvData && window.SurvData.ch09;
    if (!D || !D.boot) return;

    var slider = document.getElementById("boot-trim");
    var sliderOut = document.getElementById("boot-trim-val");
    var sel = document.getElementById("boot-xmax");
    var readout = document.getElementById("boot-readout");

    var raw = D.boot.beta.slice().sort(function (a, b) { return a - b; });

    function draw() {
      var trimPct = +slider.value;
      sliderOut.textContent = trimPct.toFixed(1) + "%";
      var xmax = +sel.value;

      // 截去最大的 trimPct%
      var cut = Math.floor(raw.length * (1 - trimPct / 100));
      var arr = raw.slice(0, Math.max(1, cut));
      var n = arr.length;
      var mean = arr.reduce(function (s, v) { return s + v; }, 0) / n;
      var varr = arr.reduce(function (s, v) { return s + (v - mean) * (v - mean); }, 0) / (n - 1);
      var se = Math.sqrt(varr);

      // 直方图
      var lo = -3, hi = xmax;
      var nb = 46;
      var bins = new Array(nb).fill(0);
      arr.forEach(function (v) {
        if (v < lo || v > hi) return;
        var k = Math.min(nb - 1, Math.floor((v - lo) / (hi - lo) * nb));
        bins[k]++;
      });
      var maxc = Math.max.apply(null, bins);

      host.innerHTML = "";
      var c = new window.Surv.Chart(host, {
        height: 300, margin: { top: 20, right: 24, bottom: 48, left: 56 },
        xDomain: [lo, hi], yDomain: [0, maxc * 1.08], xTicks: 7, yTicks: 4,
        xLabel: "bootstrap 的 β̂（Treat）", yLabel: "频数",
        xFormat: function (v) { return v.toFixed(0); },
        yFormat: function (v) { return v.toFixed(0); }
      });
      c.setScales([lo, hi], [0, maxc * 1.08]).axes();

      for (var k = 0; k < nb; k++) {
        if (!bins[k]) continue;
        var x0 = lo + (hi - lo) * k / nb;
        var w = (hi - lo) / nb;
        c.rect(x0, 0, w * 0.92, bins[k], { color: "var(--series-1)", opacity: 0.55 });
      }

      c.vline(0.195, { color: "var(--series-2)", dash: "4 3" });
      c.vline(mean, { color: "var(--series-3)", dash: "2 3" });
      c.label(0.195, maxc * 1.04, "点估计 0.195", { color: "var(--series-2)", anchor: "end", dx: -5 });
      c.label(mean, maxc * 1.04, "均值 " + mean.toFixed(3), { color: "var(--series-3)", dx: 5 });

      var html = "";
      html += "<span><span class='k'>参与计算的样本</span><b>" + n + " / " + raw.length + "</b></span>";
      var seFull = (function () {
        var m = raw.reduce(function (s, v) { return s + v; }, 0) / raw.length;
        var vv = raw.reduce(function (s, v) { return s + (v - m) * (v - m); }, 0) / (raw.length - 1);
        return Math.sqrt(vv);
      })();
      html += "<span><span class='k'>均值</span><b>" + mean.toFixed(3) + "</b></span>";
      html += "<span><span class='k'>标准差（SE）</span><b>" + se.toFixed(3) + "</b></span>";
      html += "<span><span class='k'>书中 SE</span><b>1.488</b></span>";
      var q = function (p) { return arr[Math.floor(p * (n - 1))]; };
      html += "<span><span class='k'>2.5% / 97.5% 分位</span><b>" +
        q(0.025).toFixed(2) + " / " + q(0.975).toFixed(2) + "</b></span>";
      html += "<span style='flex-basis:100%;color:var(--ink-3)'>" +
        (trimPct > 0
          ? "截去最大的 " + trimPct.toFixed(1) + "% 后，SE 从 " + seFull.toFixed(3) + " 降到 " + se.toFixed(3) +
            "。这说明 SE 主要由少数极端重抽样样本决定——它不是数据信息的稳定度量。"
          : "不截尾时 SE = " + seFull.toFixed(3) + "。把滑块往右拖，看少数极端值对 SE 的影响有多大。") +
        "</span>";
      readout.innerHTML = html;
    }

    slider.addEventListener("input", draw);
    sel.addEventListener("change", draw);
    draw();
    host.closest("[data-viz]").__redraw = draw;
  }
  (window.__viz = window.__viz || []).push(init);
})();
</script>
```

### 9.3.4 分段指数模型

另一个半参数选择：不理会 Turnbull 区间的位置，直接把时间轴切成若干段，每段基线风险常数。

$$
h_0(t)=\lambda_j,\qquad t_{(j-1)}\le t<t_{(j)},\ j=1,\dots,r,\ t_{(0)}=0.
$$

累积风险（式 9.7）：

$$
H_0(t)=\sum_{j=1}^r\lambda_j\Delta_j(t),\qquad
\Delta_j(t)=
\begin{cases}
0, & t<t_{(j-1)},\\
t-t_{(j-1)}, & t_{(j-1)}\le t<t_{(j)},\\
t_{(j)}-t_{(j-1)}, & t\ge t_{(j)}.
\end{cases} \tag{9.7}
$$

$S_0(t)=\exp\{-H_0(t)\}$。似然仍用 (9.6)，对 $\beta$ 与 $\lambda$ 同时最大化。为保证 $\lambda_j>0$，通常令 $\phi_j=\log\lambda_j$。

**切点怎么选**：右删失数据可以按"每段事件数大致相等"来切。区间删失数据做不到——事件时刻根本没观测到。替代方案：

- 每段内的**不同端点个数**大致相等；
- 每段覆盖相近的**时间长度**；
- 按研究的**随访设计**切（Collett 在例 9.6 里就用 6 与 12 个月，因为内镜就在这两个时点）。

**比例风险检验**：让 $\beta$ 在各段不同，比较 $-2\log\hat L$ 的差。这是第 4 讲 $X\times t$ 检验的区间删失版本。

**与 Turnbull 模型的关系**：两者都是半参数，但假设不同。Turnbull 模型的基线跳跃位置由数据决定（Turnbull 区间），分段指数模型的跳跃位置由分析者决定。前者更"数据驱动"，后者更"设计驱动"。Collett 在例 9.6 里比较了两者的 AIC。

### 9.3.5 例 9.6：溃疡数据的分段指数模型

按内镜时点取 $(0,6]$ 与 $(6,12]$ 两段。

R 复算：

| 模型 | $-2\log\hat L$ | 书中 |
|---|---|---|
| 空模型 | 74.371 | 74.258 |
| Treat | 74.258 | 74.258 |
| Age + Duration + Treat | 73.889 | 73.889 |

Treat 模型与全模型**完全一致**。空模型差 0.113，原因是我们的优化把 $\lambda_2$ 推到了边界附近（$\hat\lambda_2=0.0284$，书中 0.028，但空模型下 $\lambda_2$ 的似然很平）。**这一处差异不影响任何结论**，也不影响 Treat 的估计。

治疗效应：

$$
\hat\beta=0.209,\qquad \widehat{\text{HR}}=1.232,
$$

书中 0.209 与 1.232，完全一致。基线风险：

$$
\hat\lambda_1=0.0185,\qquad \hat\lambda_2=0.0284,
$$

书中 0.018 与 0.028，四舍五入后一致。

**AIC 比较**：Turnbull 模型（Treat）与分段指数模型（Treat）都有 3 个未知参数（2 个基线 + 1 个 $\beta$）。

$$
\text{AIC}_{\text{Turnbull}}=62.884+2\times3=68.884,\qquad
\text{AIC}_{\text{PW}}=74.258+2\times3=80.258.
$$

书中给的是 68.884 与 80.258，完全一致。**Turnbull 模型拟合更好**——因为它的基线跳跃位置由数据决定，而分段指数模型被迫在 6 与 12 处跳，与实际的事件分布不符。

**分区间治疗效应**：让 $\beta$ 在 $(0,6]$ 与 $(6,12]$ 不同：

$$
h_i(t)=
\begin{cases}
\exp(\beta_1x_i)\lambda_1, & 0\le t<6,\\
\exp(\beta_2x_i)\lambda_2, & 6\le t<12.
\end{cases}
$$

书中报告 $-2\log\hat L=71.821$，HR 为 0.415（第一段）与 3.459（第二段），LR $=2.437$，$p=0.119$。

**我们的复算**：$-2\log\hat L=72.173$，HR $=0.492$ 与 $3.387$，LR $=2.085$，$p=0.149$。方向与量级一致，但数值有 0.35 的偏差。多起点优化（100 组随机初值）确认这是全局最优，不是局部解。

**差异的可能来源**：第二段的 $\beta_2$ 几乎完全由 $(6,12]$ 里的 3 个观测决定（患者 30、32 用 B，37 用 A）。任何关于"区间边界归属"的细微差别——比如把 $(12,\infty]$ 的观测也算进第二段，或把 $(6,12]$ 的 12 改成 11.99——都会移动 $\beta_2$，进而移动整个 $-2\log\hat L$。书中没有说明它对这些边界的具体处理。**我们如实报告 72.173，并注明与书中 71.821 的差异未复现。**

> **教学补充（为什么这种小差异值得写出来）**：0.35 的 $-2\log\hat L$ 差异在 $p=0.119$ vs $0.149$ 这个区间里不改变结论（都不显著），但它提醒读者：**区间删失模型对边界约定比右删失模型敏感得多**。右删失数据里，"事件在 $t$" 就是 $t$；区间删失数据里，"事件在 $(6,12]$" 的 6 和 12 到底属于哪一段，取决于你如何定义分段。软件文档里通常会写清楚，论文里往往不写。

---

## 9.4 参数模型

### 9.4.1 Weibull 比例风险

半参数模型的估计是不连续的（阶梯），实际应用中不太现实。全参数模型给出光滑估计，而且拟合到区间删失数据"同样直接"——因为似然的形式 (9.5) 不变，只是 $S_i(t)$ 换成一个有参数的函数。

Weibull PH：

$$
h_0(t)=\lambda\gamma t^{\gamma-1},\qquad S_0(t)=\exp(-\lambda t^\gamma).
$$

代入 (9.6) 得式 (9.8)：

$$
L=\prod_{i=1}^n\left\{\left[\exp(-\lambda l_i^\gamma)\right]^{\exp(\beta'x_i)}-\left[\exp(-\lambda u_i^\gamma)\right]^{\exp(\beta'x_i)}\right\}. \tag{9.8}
$$

对 $\beta,\lambda,\gamma$ 最大化，用 Newton–Raphson。标准误用附录 A 的 Fisher 信息——**这里可以用**，因为参数个数固定（$p+2$ 个），不随样本量增长。

### 9.4.2 AFT 参数化

第 5 讲的 AFT 模型：

$$
\log T_i=\mu+\alpha'x_i+\sigma\epsilon_i.
$$

区间删失下的似然仍是 (9.5)，其中

$$
S_i(t)=S_\epsilon\left(\frac{\log t-\mu-\alpha_1x_{1i}-\dots-\alpha_px_{pi}}{\sigma}\right),
$$

$t$ 分别取 $l_i$ 与 $u_i$。对 Weibull AFT，$S_\epsilon(\epsilon)=\exp(-e^\epsilon)$，与 (9.8) 等价，参数换算为

$$
\lambda=\exp(-\mu/\sigma),\qquad \gamma=\sigma^{-1},\qquad \beta_j=-\alpha_j/\sigma.
$$

**这个换算很重要**：同一组数据，PH 参数化给出 $\beta$（对数风险比），AFT 参数化给出 $\alpha$（对数时间比）。两者符号相反、尺度差 $\sigma$。报告结果时必须说清楚用的是哪一种。

### 9.4.3 更灵活的模型

参数模型的缺点是"依赖相对较少的未知参数，而分布假设难以用区间删失数据验证"。第 6 讲的 Royston–Parmar 限制性立方样条可以直接搬过来：把 $\log H_0(t)$ 用样条展开，似然仍用 (9.5)，没有新原理。

### 9.4.4 例 9.7：溃疡数据的 Weibull 模型

R 复算：

| 模型 | $-2\log\hat L$ | 书中 |
|---|---|---|
| 空模型 | 74.754 | 74.754 |
| Treat | 74.625 | 74.625 |
| Age + Duration + Treat | 74.291 | 74.291 |

三个值**完全一致**。治疗效应：

$$
\hat\beta=0.223,\qquad \widehat{\text{HR}}=e^{0.223}=1.250,
$$

书中 1.251，差 0.001（四舍五入）。

**AFT 参数化**：书中说时间比是 $e^{-0.258}=0.773$。换算关系是 $\alpha_j=-\beta_j/\gamma$，所以时间比

$$
e^{\hat\alpha}=\exp\left(-\frac{\hat\beta}{\hat\gamma}\right)
=\exp\left(-\frac{0.223}{0.8669}\right)
=e^{-0.257}=0.773,
$$

与书中**完全一致**。书中直接写 $-0.258$ 是它自己 $\hat\beta/\hat\gamma$ 的四舍五入结果。

**注意**：不要把它写成 $e^{-\hat\beta}=e^{-0.223}=0.800$——那是把 PH 的对数风险比直接当成了 AFT 的对数时间比，两者差一个 $\gamma$。`code/chapter-09.R` 里第一版就犯了这个错，修正后与书中一致。

**年龄与病程**：$74.625-74.291=0.334$，自由度 2，$p\approx0.85$，不显著。
**治疗**：$74.754-74.625=0.129$，自由度 1，$p\approx0.72$，不显著。

**三个模型的横向比较**：

| 模型 | Treat 的 HR | $-2\log\hat L$（Treat） | AIC |
|---|---|---|---|
| 半参数 Turnbull | 1.216 | 62.884 | 68.884 |
| 分段指数 | 1.232 | 74.258 | 80.258 |
| Weibull | 1.250 | 74.625 | 80.625 |

三个 HR 都在 1.22–1.25 之间，方向一致（B 组风险略高），都不显著。**这正是区间删失分析的典型结果**：不同模型对基线的假设差别很大（AIC 从 68.884 到 80.625，相差近 12 个单位），但对**回归系数**的估计相当稳健。原因是 $\beta$ 主要由"哪些区间里发生了事件"决定，而基线的具体形状对 $\beta$ 的影响是二阶的。

> **教学补充（AIC 不能跨"参数个数定义"比较）**：上表的 AIC 看起来可以直接比，但要注意：Turnbull 模型的"参数个数"是 2 个 $\zeta$ + 1 个 $\beta$ = 3，分段指数也是 2 个 $\lambda$ + 1 个 $\beta$ = 3，Weibull 是 $\lambda,\gamma,\beta$ = 3。三者恰好都是 3，所以可比。如果 Turnbull 模型的 Turnbull 区间更多（比如 5 个），参数个数就是 6，AIC 会不同。**比较 AIC 前必须数清楚每个模型的自由参数个数**，包括非参数基线的"参数"。

---

## 9.5 现况数据的建模

### 9.5.1 结构

现况数据是区间删失的极端情形：每人只在一个时点 $c_i$ 被检查一次。

$$
(l_i,u_i]=\begin{cases}
(0,c_i], & \text{已发生事件（左删失）},\\
(c_i,\infty], & \text{未发生（右删失）}.
\end{cases}
$$

似然 (9.5) 退化为

$$
L=\prod_{i:\,\text{事件}}\{1-S_i(c_i)\}\prod_{i:\,\text{无事件}}S_i(c_i).
$$

这就是**当前状态似然**（current status likelihood），也叫 **binary regression with a monotone link**。它和 logistic 回归长得很像，但链接函数是 $1-S(t)$，且 $S$ 必须单调。

### 9.5.2 模拟演示

书中没有给现况数据，只作概念介绍。我们模拟一组来演示结构：

- $n=200$，真实事件时间 $T\sim\text{Exp}(0.25)$；
- 检查时点统一为 $c=5$；
- 若 $T\le5$ 记为左删失 $(0,5]$，否则右删失 $(5,\infty]$。

模拟结果：130 人左删失，70 人右删失。Turnbull NPMLE 给出**两个** Turnbull 区间：

| 区间 | $\hat\theta_j$ |
|---|---|
| $(0,5]$ | 0.650 |
| $(5,\infty]$ | 0.350 |

$$
\hat S(5)=0.350,
$$

真实值 $e^{-0.25\times5}=0.287$。差 0.063 是抽样误差（$n=200$，标准误约 $\sqrt{0.287\times0.713/200}=0.032$，差约 2 个 SE，正常）。

**关键点**：$\hat S(t)$ 在 $t<5$ 时恒为 1，在 $t\ge5$ 时恒为 0.350。**真实的指数衰减完全看不见**。这不是 EM 没收敛，是数据里没有 $t<5$ 的信息。

```html
<div class="viz" data-viz>
  <div class="viz-head">
    <p class="viz-title">教程图 9.4　现况数据能告诉你什么、不能告诉你什么</p>
    <p class="viz-sub">模拟 $n=200$、检查时点 $c=5$、真实 $T\sim\text{Exp}(0.25)$。拖动滑块改变检查时点，看 Turnbull 估计（两级阶梯）与真实生存曲线（光滑指数）的差距。</p>
  </div>
  <div class="viz-body">
    <div class="viz-controls">
      <div class="ctl" style="min-width:280px">
        <label for="cs-c">检查时点 c</label>
        <input type="range" id="cs-c" min="1" max="12" step="0.5" value="5">
        <output id="cs-c-val">5.0</output>
      </div>
      <div class="ctl">
        <label for="cs-rate">真实风险率 λ</label>
        <select id="cs-rate">
          <option value="0.15">0.15（中位 4.6）</option>
          <option value="0.25" selected>0.25（中位 2.8）</option>
          <option value="0.40">0.40（中位 1.7）</option>
        </select>
      </div>
    </div>
    <div id="cs-chart"></div>
    <div class="viz-readout" id="cs-readout"></div>
  </div>
</div>
<script>
(function () {
  function init() {
    var host = document.getElementById("cs-chart");
    if (!host) return;

    var slider = document.getElementById("cs-c");
    var sliderOut = document.getElementById("cs-c-val");
    var sel = document.getElementById("cs-rate");
    var readout = document.getElementById("cs-readout");

    // 用 R 在 λ=0.25 下实际模拟的 200 个指数事件时间（与讲义正文数字一致）。
    // 改变 λ 时按比例缩放：若 T ~ Exp(λ0)，则 T·λ0/λ ~ Exp(λ)。
    var BASE = (window.SurvData && window.SurvData.ch09 && window.SurvData.ch09.csT) || [];
    var LAM0 = 0.25;

    function draw() {
      var c0 = +slider.value;
      var lam = +sel.value;
      sliderOut.textContent = c0.toFixed(1);

      var T = BASE.map(function (t) { return t * LAM0 / lam; });
      var nEvent = T.filter(function (t) { return t <= c0; }).length;
      var S5 = (200 - nEvent) / 200;

      host.innerHTML = "";
      var ch = new window.Surv.Chart(host, {
        height: 320, margin: { top: 22, right: 150, bottom: 48, left: 60 },
        xDomain: [0, 13], yDomain: [0, 1.02], xTicks: 7, yTicks: 5,
        xLabel: "时间", yLabel: "生存函数 S(t)",
        xFormat: function (v) { return v.toFixed(0); },
        yFormat: function (v) { return v.toFixed(1); }
      });
      ch.setScales([0, 13], [0, 1.02]).axes();

      // 真实曲线
      var pts = [];
      for (var k = 0; k <= 200; k++) {
        var t = 13 * k / 200;
        pts.push([t, Math.exp(-lam * t)]);
      }
      ch.line(pts, { color: "var(--line-strong)", width: 1.6, dash: "5 4" });
      ch.label(12.6, Math.exp(-lam * 12.6), "真实 S(t)", {
        color: "var(--ink-3)", anchor: "end", dx: -4, dy: -8
      });

      // Turnbull 估计：两级阶梯
      ch.line([[0, 1], [c0, 1]], { color: "var(--series-1)", width: 2.8 });
      ch.line([[c0, S5], [13, S5]], { color: "var(--series-1)", width: 2.8 });
      ch.dots([[c0, 1], [c0, S5]], { color: "var(--series-1)", r: 4 });
      ch.vline(c0, { color: "var(--series-2)", dash: "3 3", label: "检查时点" });

      // Turnbull 区间阴影
      ch.rect(0, 0, c0, 1.02, { color: "var(--series-4)", opacity: 0.08 });
      ch.rect(c0, 0, 13 - c0, 1.02, { color: "var(--series-4)", opacity: 0.08 });

      var html = "";
      html += "<span><span class='k'>左删失（已发生）</span><b>" + nEvent + " / 200</b></span>";
      html += "<span><span class='k'>右删失（未发生）</span><b>" + (200 - nEvent) + " / 200</b></span>";
      html += "<span><span class='k'>Ŝ(c)</span><b>" + S5.toFixed(3) + "</b></span>";
      html += "<span><span class='k'>真实 S(c)</span><b>" + Math.exp(-lam * c0).toFixed(3) + "</b></span>";
      html += "<span style='flex-basis:100%;color:var(--ink-3)'>" +
        "Turnbull 估计只有两个值：1 和 " + S5.toFixed(3) +
        "。真实曲线在 c 之前的衰减完全无法从数据里恢复——现况数据只在一个时点提供了「是/否」，没有更多信息。" +
        "</span>";
      readout.innerHTML = html;
    }

    slider.addEventListener("input", draw);
    sel.addEventListener("change", draw);
    draw();
    host.closest("[data-viz]").__redraw = draw;
  }
  (window.__viz = window.__viz || []).push(init);
})();
</script>
```

### 9.5.3 现况数据的回归

似然 (9.5) 在现况数据下变成"每个观测一个伯努利项"，所以回归模型可以写得很直接：

$$
\text{logit}\{1-S_i(c_i)\}=\beta'x_i+\log H_0(c_i),
$$

或者用 PH 形式 $S_i(c_i)=S_0(c_i)^{\exp(\beta'x_i)}$。两种都可以拟合，但**链接函数的选择会影响结论**，而数据无法区分它们——这也是现况数据建模的一个基本困难。

> **教学补充（现况数据与剂量反应）**：毒理学里的"剂量-反应"实验常产生现况数据：每组动物给不同剂量，观察是否出现肿瘤。这时 $x_i$ 是剂量，$S_i(c)$ 是"在固定时点 $c$ 未发生肿瘤"的概率。标准的 Benchmark Dose（BMD）方法就是在这个框架下发展的。Collett 在 9.1.1 节提到致癌性实验，正是这个背景。

---

## 9.6 延伸阅读（原书 9.5 节）

Collett 列出的文献可以分成四组：

**综述与专著**

- Sun (2006)：区间删失数据的统计模型与方法，最全面的专著；
- Bogaerts, Komarek & Lesaffre (2018)：用 R、SAS、BUGS 分析生存数据的实用导论；
- Chen, Sun & Peace (2013)：编辑的论文集；
- Lindsey & Ryan (1998)、Lesaffre 等 (2005)、Gómez 等 (2009)、Zhang & Sun (2010)：综述文章。

**算法**

- Turnbull (1976)：Turnbull 区间与自一致算法；
- Dempster, Laird & Rubin (1977)：EM 算法；
- Groeneboom & Wellner (1992)：ICM 算法；
- Wellner & Zahn (1997)：EM 与 ICM 的结合（EMICM）；
- Pan (1999)：用 ICM 拟合比例风险模型；
- Wang 等 (2016)：用样条逼近累积基线风险；
- Zeng, Mao & Lin (2016)：用 EM 拟合含时变变量的 PH 与 PO 半参数模型。

**标准误与置信区间**

- Sun (2001)：Greenwood 公式向区间删失的推广；
- Goodall, Dunn & Babiker (2004)：三种逐点置信区间方法。

**检验与诊断**

- Finkelstein (1986)：得分检验；分段指数模型的切点选择；
- Sun (1996)、Zhao & Sun (2004)：log-rank 检验的推广；
- Fay (1996)：比例优势模型下的检验；
- Fay & Shaw (2010)：加权 log-rank 的推广与 R 包；
- Huang, Lee & Yu (2008)：多重插补检验；
- Farrington (2000)：PH 模型的诊断方法；
- Zhang 等 (2007)：信息性删失下的区间删失分析。

**给统计师的阅读建议**：

1. 先读 Sun (2006) 的前三章，把 Turnbull 的几何直觉建立起来；
2. 再读 Bogaerts 等 (2018) 的 R 部分，学会用 `interval` 或 `icenReg` 包；
3. 算法细节（ICM、EMICM）可以跳过，除非你要自己实现；
4. 诊断与检验部分（Farrington、Fay）在实际项目中比算法更常用。

---

## 练习

> 以下练习中，标注"书中"的题目答案可在原书对应例题中找到；标注"补充"的是教学扩展，答案需要自己推导或计算。

<div class="exercise">
<div class="ex-num">练习 9.1　书中，例 9.2</div>
<div>
五个观测为 $(3,6]$、$(0,7]$、$(4,9]$、$(8,10]$、$(14,\infty]$。写出全部端点的排序与 L/U 标记，找出 Turnbull 区间。
</div>
<details><summary>展开答案</summary>
<div>
端点排序：$0(L),3(L),4(L),6(U),7(U),8(L),9(U),10(U),14(L),\infty(U)$。

"L 紧跟 U"的相邻对：

- $4(L)\to6(U)$：$(4,6]$
- $8(L)\to9(U)$：$(8,9]$
- $14(L)\to\infty(U)$：$(14,\infty]$

Turnbull 区间为 $(4,6]$、$(8,9]$、$(14,\infty]$。

注意 $7(U)\to8(L)$ 不是：U 后面跟 L 只是空隙，不是 Turnbull 区间。
</div>
</details>
</div>


<div class="exercise">
<div class="ex-num">练习 9.2　书中，例 9.3</div>
<div>
继续上题，写出 $\alpha_{ij}$ 矩阵，解自一致方程，求 $\hat\theta$ 与 $\hat S(t)$。
</div>
<details><summary>展开答案</summary>
<div>
$\alpha_{ij}$（行是观测 1–5，列是 Turnbull 区间 1–3）：

$$
\alpha=\begin{pmatrix}
1&0&0\\
1&0&0\\
1&1&0\\
0&1&0\\
0&0&1
\end{pmatrix}
$$

自一致方程：

$$
\hat\theta_1=\frac15\cdot\frac{3\hat\theta_1+2\hat\theta_2}{\hat\theta_1+\hat\theta_2},\qquad
\hat\theta_2=\frac15\cdot\frac{\hat\theta_1+2\hat\theta_2}{\hat\theta_1+\hat\theta_2},\qquad
\hat\theta_3=0.2.
$$

解得 $\hat\theta=(0.5333,0.2667,0.2000)$。

由 (9.2)：

$$
\hat S(t)=\begin{cases}1.000,&0\le t\le4,\\0.4667,&6\le t\le8,\\0.2000,&9\le t\le14.\end{cases}
$$

**注意**：书中写 0.478，与 $\hat\theta_1=0.5333$ 不自洽（$1-0.5333=0.4667$）。讲义采用 0.4667，并在正文 9.2.4 节说明。
</div>
</details>
</div>


<div class="exercise">
<div class="ex-num">练习 9.3　补充，区间翻译</div>
<div>
表 9.1 中患者 1 的末次随访是 7 个月、结果 2；患者 10 是 5 个月、结果 2；患者 2 是 12 个月、结果 1。分别写出他们的区间，并说明理由。
</div>
<details><summary>展开答案</summary>
<div>
- 患者 1：$(6,7]$。6 个月那次内镜阴性（否则末次随访会是 6），7 个月时因症状来诊检出。
- 患者 10：$(0,5]$。5 个月时检出，且没有 6 个月那次检查的记录——说明他连 6 个月的计划随访都没等到。不能假设 6 个月阴性。
- 患者 2：$(12,\infty]$。12 个月时内镜阴性，研究结束，右删失。

关键判断：**末次随访时间 < 6 且结果阳性** → 区间从 0 开始，不是从 6 开始。
</div>
</details>
</div>


<div class="exercise">
<div class="ex-num">练习 9.4　补充，似然的三种贡献</div>
<div>
写出右删失、左删失、精确观测在 (9.5) 中的似然贡献，并说明为什么精确观测的贡献是密度而不是概率。
</div>
<details><summary>展开答案</summary>
<div>
- 右删失 $(l,\infty]$：$S(l)-S(\infty)=S(l)-0=S(l)$。
- 左删失 $(0,u]$：$S(0)-S(u)=1-S(u)$。
- 精确 $(t,t]$：$S(t)-S(t)=0$，但区间无穷小，取极限得 $f(t)\,\mathrm dt$。

精确观测的贡献是密度，因为"事件恰好发生在 $t$"的概率在连续分布下为 0；只有对无穷小区间积分才得到正的概率。在 Turnbull 的离散框架下，这退化为"$t$ 点上的概率质量"。
</div>
</details>
</div>


<div class="exercise">
<div class="ex-num">练习 9.5　书中，例 9.5</div>
<div>
用溃疡数据拟合半参数 Turnbull 模型（只含 Treat），报告 $\hat\beta$、HR、$-2\log\hat L$，并解释为什么标准误只能用 bootstrap。
</div>
<details><summary>展开答案</summary>
<div>
$$
\hat\beta=0.195,\qquad \widehat{\text{HR}}=1.216,\qquad -2\log\hat L=62.884.
$$

标准误只能用 bootstrap，因为 Turnbull 模型的基线参数 $\zeta_k$ 的个数随样本量增长（Turnbull 区间越来越多），附录 A 的固定维数似然理论不适用。书中用 10,000 次 bootstrap 得 $\widehat{\text{SE}}=1.488$，95% CI $(0.066,22.442)$。
</div>
</details>
</div>


<div class="exercise">
<div class="ex-num">练习 9.6　书中，例 9.6</div>
<div>
分段指数模型（切点 6、12）与 Turnbull 模型的 AIC 分别是多少？哪个更好？为什么？
</div>
<details><summary>展开答案</summary>
<div>
两者都有 3 个自由参数（2 个基线 + 1 个 $\beta$）：

$$
\text{AIC}_{\text{Turnbull}}=62.884+6=68.884,\qquad
\text{AIC}_{\text{PW}}=74.258+6=80.258.
$$

Turnbull 模型更好（AIC 小 11.4）。原因是它的基线跳跃位置由数据决定（Turnbull 区间），而分段指数模型被迫在 6 与 12 处跳，与实际的事件分布不符。
</div>
</details>
</div>


<div class="exercise">
<div class="ex-num">练习 9.7　书中，例 9.7</div>
<div>
Weibull 模型的 Treat HR 是多少？AFT 参数化下的时间比是多少？两者如何换算？
</div>
<details><summary>展开答案</summary>
<div>
PH 参数化：$\hat\beta=0.223$，$\widehat{\text{HR}}=1.250$。

AFT 参数化：时间比 $\exp(-\hat\beta/\hat\gamma)$。我们的 $\hat\gamma=0.8669$，所以

$$
\exp\left(-\frac{0.223}{0.8669}\right)=e^{-0.257}=0.773.
$$

书中用 $e^{-0.258}=0.773$，一致。

换算关系：$\alpha_j=-\beta_j/\sigma$，$\gamma=1/\sigma$，所以 $\alpha_j=-\beta_j/\gamma$。**注意不是 $e^{-\beta}$**：$e^{-0.223}=0.800$ 是错的。
</div>
</details>
</div>


<div class="exercise">
<div class="ex-num">练习 9.8　补充，现况数据的识别性</div>
<div>
一项现况研究只在 $t=10$ 检查一次。你能否估计中位生存时间？为什么？
</div>
<details><summary>展开答案</summary>
<div>
**不能**（除非借助参数假设）。

现况数据只提供 $S(10)$ 的一个估计：$\hat S(10)=$ 未发生事件的比例。Turnbull 估计只有两个值：$t<10$ 时为 1，$t\ge10$ 时为 $\hat S(10)$。中位生存时间需要 $S(t)=0.5$ 的解，而 $S$ 在 $t<10$ 时恒为 1，在 $t\ge10$ 时恒为 $\hat S(10)$——除非 $\hat S(10)$ 恰好等于 0.5，否则方程无解。

若假定指数分布 $S(t)=e^{-\lambda t}$，则 $\hat\lambda=-\log\hat S(10)/10$，中位数 $=\log2/\hat\lambda$。但这是**参数外推**，不是数据本身的信息。
</div>
</details>
</div>


<div class="exercise">
<div class="ex-num">练习 9.9　补充，模型选择</div>
<div>
三个模型（Turnbull、分段指数、Weibull）给出的 Treat HR 分别是 1.216、1.232、1.250。为什么基线假设差别很大，HR 却这么接近？
</div>
<details><summary>展开答案</summary>
<div>
因为 $\beta$ 主要由"**哪些区间里发生了事件**"决定，而基线的具体形状对 $\beta$ 的影响是二阶的。

具体地说，区间删失似然 (9.5) 中，$\beta$ 通过 $S_0(l)^{\exp(\beta x)}-S_0(u)^{\exp(\beta x)}$ 进入。对 $\beta$ 的得分方程主要取决于"治疗组与非治疗组在相同区间内的相对事件密度"。只要各模型对 $S_0$ 的形状给出大致相似的相对密度，$\beta$ 的估计就稳定。

这与右删失数据里 Cox 模型对基线不敏感是同一个道理：**回归系数比基线形状更稳健**。
</div>
</details>
</div>


<div class="exercise">
<div class="ex-num">练习 9.10　补充，陷阱识别</div>
<div>
下列说法哪些正确？说明理由。

(a) Turnbull 区间内 $\hat S(t)=0$。
(b) $\hat\theta_1$ 就是第一个 Turnbull 区间之后的生存率。
(c) 区间删失下可以用 Cox 模型的偏似然，只要把区间中点当事件时间。
(d) 现况数据是区间删失的特例。
(e) 分段指数模型的切点应当选在事件时刻上。
</div>
<details><summary>展开答案</summary>
<div>
(a) **错**。Turnbull 区间内 $\hat S$ **无定义**，不是 0。0 意味着"必然已发生事件"，而 Turnbull 区间意味着"数据无法区分区间内哪一点"。

(b) **错**。$\hat\theta_1$ 是"事件落在第一个 Turnbull 区间内"的概率。第一个 Turnbull 区间**之后**的生存率是 $1-\hat\theta_1$（若只有一个 Turnbull 区间在前）。多个 Turnbull 区间时要用 (9.2) 求和。

(c) **错**。用中点会引入系统性偏倚，且偏倚方向与区间宽度和分组相关。更重要的是，偏似然要求"事件时刻的风险集已知"，而区间删失下连事件时刻都不知道，这个要求根本无法满足。

(d) **对**。现况数据是每人只有一个检查时点的区间删失：已发生 → $(0,c]$，未发生 → $(c,\infty]$。

(e) **错**。区间删失数据里事件时刻没有观测到，无法按"事件时刻"选切点。应当按随访设计（如例 9.6 的 6、12 个月）、端点分位数、或等长时间段来切。
</div>
</details>
</div>


---

## 英汉术语对照

| 英文 | 中文 | 说明 |
|---|---|---|
| interval censoring | 区间删失 | 只知道事件落在某个区间内 |
| grouped survival data | 分组生存数据 | 区间删失的别名，强调时间被分组 |
| left censoring | 左删失 | 事件在观测时点之前已发生，$(0,u]$ |
| right censoring | 右删失 | 事件在观测时点之后才发生，$(l,\infty]$ |
| current status data | 现况数据 | 只有一个检查时点，非左即右 |
| case I / case II interval censoring | 区间删失 I 型 / II 型 | I 型 = 现况数据；II 型 = 多次检查 |
| Turnbull interval | Turnbull 区间 | 生存函数在其中无定义的区间 |
| Turnbull's estimate | Turnbull 估计 | 区间删失下的 NPMLE |
| self-consistent equation | 自一致方程 | 式 (9.1)，EM 的不动点 |
| NPMLE | 非参数极大似然估计 | Non-Parametric Maximum Likelihood Estimator |
| EM algorithm | EM 算法 | 期望最大化，E 步分配、M 步更新 |
| ICM | 迭代凸下界算法 | Iterative Convex Minorant |
| EMICM | EM + ICM 混合算法 | 常用的加速算法 |
| semi-parametric Turnbull model | 半参数 Turnbull 模型 | 基线取 Turnbull NPMLE 的回归模型 |
| piecewise exponential model | 分段指数模型 | 每段基线风险常数 |
| cut point / knot | 切点 / 节点 | 分段模型的分段位置 |
| accelerated failure time (AFT) | 加速失效时间模型 | $\log T=\mu+\alpha'x+\sigma\epsilon$ |
| time ratio | 时间比 | AFT 参数化下的效应度量 |
| proportional hazards | 比例风险 | PH 参数化下的效应度量 |
| bootstrap | 自举法 | 重抽样估计标准误 |
| percentile interval | 百分位区间 | 用 bootstrap 分位数构造的 CI |
| profile likelihood | 轮廓似然 | 对冗余参数做剖面后的似然 |
| screening-detected recurrence | 筛查检出复发 | 在计划随访时检出 |
| interval-detected recurrence | 区间检出复发 | 因症状在计划外就诊时检出 |
| informative observation | 信息性观测 | 观测机制与结局相关 |
| binary regression with monotone link | 单调链接的二元回归 | 现况数据回归的等价形式 |
| benchmark dose (BMD) | 基准剂量 | 毒理学中现况数据的应用 |

---

## 易错点

1. **把 Turnbull 区间内"无定义"当成"生存率为 0"**。$\hat S$ 在 Turnbull 区间内没有值，不是 0。画图时应当断开或留白，不能连成 0。

2. **把 $\hat\theta_j$ 当生存率**。$\theta_j$ 是"事件落在第 $j$ 个 Turnbull 区间内"的概率。$\hat S(t)$ 要用 (9.2) 对所有 $b_j>t$ 的 $\theta_j$ 求和。

3. **同值端点排序搞反**。左开右闭要求 L 排在 U **之后**。若排反，Turnbull 区间会错位。

4. **把缺失的检查当阴性**。表 9.1 中末次随访 < 6 且结果阳性的患者，6 个月那次检查**不存在**，不能假设阴性。这是区间构造中最容易犯的错。

5. **用区间中点做标准分析**。中点会引入系统性偏倚，且偏倚方向与区间宽度和分组相关。Collett 明确不推荐。

6. **以为区间删失下还能用偏似然**。偏似然要求事件时刻的风险集已知；区间删失下连事件时刻都不知道。必须用完整似然 (9.5)。

7. **用附录 A 的 Fisher 信息算 Turnbull 模型的标准误**。$\zeta$ 的个数随样本量增长，固定维数理论不适用。必须用 bootstrap。

8. **只看一个 bootstrap SE 就下结论**。本章的 SE 从 1.49 到 1.86 都出现过，分布右偏到 15。SE 本身不稳定时，应报告完整的 bootstrap 分布或似然。

9. **比较 AIC 时不数自由参数**。Turnbull 模型的参数个数 = Turnbull 区间数 + $\beta$ 个数。区间数随数据变，必须逐个模型数清楚。

10. **把现况数据当普通区间删失处理**。现况数据只有一个检查时点，$S$ 的形状在检查时点前后完全不可识别。不要指望 Turnbull 估计能给出中位生存时间。

11. **忽略筛查检出 vs 区间检出的混合**。如果随访间隔与治疗分组相关，把检出时间当事件时间会系统性偏向症状被抑制的那一组。

12. **在论文里不写边界约定**。区间删失模型对"6 属于 $(0,6]$ 还是 $(6,12]$"这类约定比右删失模型敏感得多。方法部分必须写清楚。

13. **把 AFT 的时间比当风险比报告**。时间比 0.773 意味着"时间缩短到 77%"，对应风险**增加**（HR 1.25）。方向不能搞反。

14. **以为 Weibull 的 PH 与 AFT 是两个模型**。它们是同一个模型的不同参数化，$\alpha=-\beta/\gamma$。报告时说明用的是哪一种即可。

---

## 复习验收清单

- [ ] 我能用 $(L,U]$ 统一写出右删失、左删失、精确观测、区间删失四种情形；
- [ ] 我能从表 9.1 的"末次随访 × 结果"正确构造区间，特别是末次随访 < 6 且阳性的情形；
- [ ] 我能手算例 9.2 的 Turnbull 区间（端点排序、L/U 标记、找相邻对）；
- [ ] 我能写出 $\alpha_{ij}$ 矩阵并解例 9.3 的自一致方程；
- [ ] 我能由 $\hat\theta$ 用 (9.2) 还原 $\hat S(t)$，并解释书中 0.478 与 0.4667 的矛盾；
- [ ] 我能说明为什么区间删失下没有偏似然；
- [ ] 我能写出 (9.5)、(9.6)、(9.7)、(9.8) 四个似然；
- [ ] 我能解释半参数 Turnbull 模型与分段指数模型的基线假设差别；
- [ ] 我能复述例 9.5–9.7 的 $-2\log\hat L$、HR、AIC，并解释三个模型 HR 接近的原因；
- [ ] 我能说明为什么 Turnbull 模型的标准误只能用 bootstrap；
- [ ] 我能解释本章 bootstrap SE（1.86）与书中（1.488）不同的原因；
- [ ] 我能说出分区间治疗效应模型（书中 71.821 vs 我们 72.173）差异的可能来源；
- [ ] 我能描述现况数据的结构与根本限制；
- [ ] 我能识别"Turnbull 区间内无定义""$\theta$ 不是生存率""中点插补有偏"这三个核心陷阱；
- [ ] 我能说出至少三条 Collett 在 9.5 节推荐的延伸阅读，并知道各自解决什么问题。

---

> **下一讲**：[第 10 章　脆弱性模型](10-frailty.html) —— 当个体之间存在无法观测的异质性时，Cox 模型的比例风险假定会怎样被破坏；frailty 如何把这种异质性显式建模，以及它为什么能解释"边际风险比向 1 衰减"这一现象。
