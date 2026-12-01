# 第 28 章　富集设计：将治疗针对选定的亚人群

> **本讲范围**：原书第 28 章，印刷页 516–540（PDF 物理页 541–565），译本 `chapter39.html`。第 25 讲给出闭合检验程序（CTP）与组合检验；第 26 讲把“选一个治疗”的无缝 Ⅱ/Ⅲ 期设计作为特例；第 27 讲把选择扩展到多个治疗、多个阶段。这一讲换一个维度：**治疗只有一个，但人群是异质的；期中要决定继续全人群，还是只继续某个亚人群。**
>
> **一句话概括**：富集设计把“亚组选择”放进正式的自适应框架：每个交集假设在两个阶段各有一个 P 值，用组合检验合并，再用闭合程序控制 FWER。它的难点不在选择本身，而在**选择之后还能不能诚实地做推断**——点估计、置信区间与“信息性”都得重新定义。
>
> **译本情况**：`chapter39.html` 的文字基本完整，但页首把 PDF 物理页 541–565 标成了“原书第 541–565 页”（应为印刷页 516–540）；表 28.1、表 28.3、图 28.1–28.2 与多段关键公式缺失或只剩零散符号；§28.2.2 的标题仍是英文 `An Example with 2 Stages and 4 Populations`。本讲以 PDF 印刷页 516–540 逐段核对，公式与表格按原书重建。详见问题记录 133–136。
>
> **数据说明**：表 28.1、表 28.2、表 28.3 的 P 值、组合 Z 与置信下限都是**原书示例数据**（印刷页 519、536）。本讲的复算、图 28.3 的模拟与案例 28.2/28.4 是**按原书规则计算**或明确标注的**教学构造**。所有数值由 `code/chapter-28.R` 在 R 4.6.0 下实际运行（2026-11-05），运行耗时约 0.43 秒。

## 学习目标

读完这一讲，你应该能够：

1. 说明富集设计要解决的“全人群 vs 靶向亚组”两难，以及它与无缝 Ⅱ/Ⅲ 期设计的关系。
2. 写出全人群 $\Omega_1$、亚人群 $\Omega_2,\ldots,\Omega_p$、治疗效应 $\theta_i$ 与元素假设 $H_i:\theta_i\le0$。
3. 解释富集设计中的**两重多重性**：阶段之间的多重性，以及亚人群之间的多重性。
4. 对任意交集假设 $H_J$ 计算阶段 1 的 Simes P 值，并说明为什么 Simes 在正依赖下有效。
5. 正确写出阶段 2 的插补规则 $P_J^{(2)}=P_{J\cap I^*}^{(2)}$，并解释它为什么不是“随便补一个数”。
6. 用加权反正态组合 $C(P_J^{(1)},P_J^{(2)})$ 做闭合检验，并计算校正后组合 P 值。
7. 完整复算表 28.2：为什么只有 $H_4$ 被拒绝，而 $H_2,H_3$ 没有。
8. 复述 Burnett–Jennison 对 FF、FS、AE 三种设计的比较结论，并解释“自适应不一定更好”的原因。
9. 说明基于中间终点做富集时，为什么“按分析时点切数据”会破坏独立增量，而“按入组队列切数据”不会。
10. 写出 Magnusson–Turnbull 成组序贯富集设计的边界 $(\ell_k,u_k)$ 与选择规则，并解释 $\theta_i\ge0$ 假定的作用。
11. 说明 Stallard 嵌套亚人群设计中 $P_i^{(1)}$ 的定义与 $P_J^{(1)}=P_{\min(J)}^{(1)}$ 的来源。
12. 区分“朴素 MLE 偏倚”“UMVUE/UMVCUE”“收缩估计”在富集试验后的表现。
13. 解释非信息性置信区间 $(0,\infty)$ 是怎么产生的，以及把 $H_j(\tilde\theta_j)$ 纳入初始 CTP 如何避免它。
14. 用 Dunnett 型 $P_D(z,\rho)$ 构造 $\theta_S$ 与 $\theta_F$ 的信息性置信下限，并复算表 28.3 的四个例子。
15. 概括 FDA 对富集设计的监管立场：可推广性、标志物阴性患者、标签、自适应富集的预先规划。

## 先修检查

这一讲默认你已经掌握以下内容；不熟悉时先回到对应讲次：

- **闭合检验程序**：第 25 讲 §25.2–25.3。你需要能写出 $H_J=\bigcap_{j\in J}H_j$，并解释“拒绝 $H_j$ 需要所有含 $j$ 的交集都被拒绝”。
- **Simes 检验**：第 20 讲 §20.4。$m$ 个 P 值排序后 $P_J=\min_i mP_{(i)}/i$；在正依赖下有效，但不利用相关结构。
- **加权反正态组合**：第 22–23 讲。$Z=w_1\Phi^{-1}(1-P^{(1)})+w_2\Phi^{-1}(1-P^{(2)})$，$w_1^2+w_2^2=1$。
- **无缝 Ⅱ/Ⅲ 期设计**：第 26 讲。治疗选择与亚组选择在结构上同构，只是“选择的对象”不同。
- **Dunnett 检验**：第 21 讲。共同对照下多个治疗统计量的等相关结构；本章的 $P_D(z,\rho)$ 是它的二维版本。
- **成组序贯边界**：第 8 讲。错误消耗函数与上下边界的构造；本章的 Magnusson–Turnbull 设计是它的“带选择”版本。
- **R 的数值积分**：`integrate` 足以算二维正态概率；本章不需要模拟（图 28.3 的模拟只是教学演示）。

**如果只记得一句话**：富集设计不是“期中看一眼哪个亚组好，就只做那个亚组”；它是在**预先写好的选择规则**下，对**所有可能被选中的交集**各做一套检验，再用闭合程序把 FWER 守住。

---

## 28.1 问题：全人群还是靶向亚组

### 28.1.1 异质人群的两难

设想一项 Ⅲ 期试验，比较新治疗 $A$ 与对照 $B$。目标人群是异质的：根据生物标志物、临床特征或基因组特征，可以分成若干亚人群。此前的 Ⅱ 期数据或机制研究提示，新治疗可能只在某个亚人群中有效。

这时研究者面对一个两难（Mehta et al., 2014，转引自印刷页 516）：

- **全人群入组**：入组不问标志物状态，样本量大、结果可推广；但如果真正获益的只是一个小亚组，整体治疗效应会被“稀释”，试验可能功效不足。
- **只入组靶向亚组**：样本量小、效应集中、容易做出阳性；但若非靶向亚组其实也有效，就会剥夺一大批患者接触有效治疗的机会，监管也可能质疑可推广性。
- **先全人群、期中再决定**：先入组所有人，在合适时点做期中分析，依据预先设定的规则决定继续全人群、只继续靶向亚组（**富集**），或因无效终止。

本章讲的就是第三条路。它的正式名称是**富集设计**（enrichment design）：在试验进行中，把后续入组集中到更可能获益的亚人群，从而提高在该亚人群中证明治疗效应的功效。

> **作者观点**：原书强调，富集设计的合法性来自“**亚人群事先定义**”。如果在看到应答数据之后才挑出阳性亚组，阳性结果很可能是数据挖掘或“挑选樱桃”（cherry picking）。Yusuf et al. (1991)、Pocock et al. (2002)、Wang, O’Neill & Hung (2007) 都讨论过这个问题；Peto (1990) 甚至用 ISIS-2 的例子讽刺说，治疗对大多数患者显著，对天秤座和双子座出生的患者却不显著。这个例子说明：**没有预先定义的亚组分析，不能作为确证性证据。**

### 28.1.2 记号与假设

设全人群为 $\Omega_1$，并依据生物标志物或其他特征指定亚人群 $\Omega_2,\ldots,\Omega_p$。这 $p-1$ 个亚人群可以互不相交、可以嵌套，也可以以各种方式重叠。对 $i=1,\ldots,p$，令 $\theta_i$ 表示 $\Omega_i$ 中新治疗与对照的疗效差。$\theta_1$ 是“所有来者”（all comers）的治疗效应，可以看成各亚组效应在全人群上的加权平均。

元素假设为
$$
H_i:\theta_i\le0
\quad\text{对}\quad
\theta_i>0,\qquad i=1,\ldots,p.
$$
检验程序要在水平 $\alpha$ 上控制**族错误率**（FWER）：
$$
\Pr\{\text{拒绝至少一个真原假设}\}\le\alpha.
$$

两阶段富集设计的流程是：

1. **阶段 1**：从全人群 $\Omega_1$ 入组患者，获得各亚人群的阶段 1 数据。
2. **期中决定**：依据阶段 1 数据，选择一个指标集合 $I^*\subseteq\{1,\ldots,p\}$，阶段 2 只在这些亚人群中入组。
3. **阶段 2**：在所选亚人群中继续入组；试验结束时对 $i\in I^*$ 的 $H_i$ 做检验。

所选亚人群的并集记为
$$
\Omega^*=\bigcup_{i\in I^*}\Omega_i.
$$
$\Omega^*$ 可能是原来的某个 $\Omega_i$，也可能是一个**新的并集**（例如“所有男性”是“50 岁以上男性”与“吸烟男性”的并集）。这正是富集设计比“只做一个亚组”更灵活的地方。

Schmidli et al. (2006) 把这两个阶段分别称为 Ⅱ 期与 Ⅲ 期，并把这类研究视为**无缝 Ⅱ/Ⅲ 期试验**的又一实例。与第 26 章的区别只在于：第 26 章选的是**治疗**，本章选的是**亚人群**。数学结构相同，解释不同。

### 28.1.3 两重多重性

富集设计的 FWER 面临两重威胁：

| 来源 | 具体表现 | 如果不处理 |
|---|---|---|
| **阶段之间** | 期中看了数据再决定阶段 2 的设计 | 阶段 2 的 P 值不再是“干净”的，Ⅰ 类错误膨胀 |
| **亚人群之间** | 同时检验 $p$ 个 $H_i$ | 多重比较，FWER 大于 $\alpha$ |
| **选择本身** | 依据阶段 1 数据挑“看起来有效”的亚组 | 被选中亚组的效应估计偏大，检验统计量偏大 |

闭合检验程序加组合检验同时处理这三件事：

- **组合检验**处理阶段之间的多重性：每个交集假设 $H_J$ 的各阶段 P 值按预先固定的权重合并。
- **闭合程序**处理亚人群之间的多重性：拒绝 $H_j$ 需要所有含 $j$ 的交集都被拒绝。
- **选择规则**必须预先写死：闭合程序对**任何**基于阶段 1 数据的选择规则都能控制 FWER，但前提是规则不偷看阶段 2 数据、也不在中途改动。

> **教学补充**：这三重威胁常被混为一谈。可以这样记：**组合检验管“时间”，闭合程序管“空间”，选择规则管“看数据挑人”**。三者缺一不可。

### 28.1.4 什么时候值得做富集

富集设计不是免费的午餐。它把样本量集中到更小的亚人群，代价是：

- 如果亚组判断错误，试验可能在错误的人群中浪费样本；
- 亚人群定义需要生物标志物检测，入组前筛查会增加时间与成本；
- 亚组越小，阶段 2 的样本量越难凑够，随访时间可能延长；
- 监管对“只在一个小亚组中有效”的标签通常更谨慎。

因此，是否富集取决于三个问题的答案：

1. **生物学/早期证据有多强？** 如果机制清楚、Ⅱ 期信号一致，只做靶向亚组的风险较低；如果证据弱，保留全人群更稳妥。
2. **全人群的效应会被稀释到什么程度？** 若亚组占全人群比例 $\lambda$ 很小、亚组外效应接近零，全人群试验的功效会大幅下降。
3. **监管与商业目标是什么？** 想要宽标签，就必须证明全人群获益；只想要靶向标签，富集更有效率，但要接受更窄的市场。

原书没有给出“富集一定更好”的结论；相反，§28.3 的核心信息是：**在公平比较下，自适应富集的增益往往没有直觉那么大。**

---

## 28.2 用闭合检验与组合检验做富集

### 28.2.1 交集假设的检验

设阶段 1 数据给出
$$
P_1^{(1)},\ldots,P_p^{(1)},
$$
分别检验 $H_1,\ldots,H_p$。若期中决定阶段 2 检验 $i\in I^*$ 的 $H_i$，阶段 2 数据给出
$$
P_i^{(2)},\qquad i\in I^*.
$$

对任意 $J\subseteq\{1,\ldots,p\}$，交集假设为 $H_J=\bigcap_{j\in J}H_j$。阶段 1 的 P 值用 Simes：
$$
P_J^{(1)}=\min_{i=1,\ldots,m}\frac{mP_{(i)}^{(1)}}{i},
$$
其中 $m=|J|$，$P_{(1)}^{(1)}\le\cdots\le P_{(m)}^{(1)}$ 是 $\{P_j^{(1)}:j\in J\}$ 的升序排列。

为什么可以用 Simes？因为互不相交亚人群的治疗效应估计相互独立，重叠亚人群的估计之间呈正相关；Simes 在正依赖下有效。它比 Bonferroni 更有功效，但仍不利用相关结构，因此对嵌套亚人群偏保守。

阶段 2 的 P 值分两种情况：

- 若 $J\subseteq I^*$，对 $\{P_i^{(2)}:i\in J\}$ 再用一次 Simes。
- 若 $J$ 含有不在 $I^*$ 中的指标（例如被舍弃的亚组），则令
$$
P_J^{(2)}=P_{J\cap I^*}^{(2)}.
$$

这条规则来自第 25 讲 §25.2 的“舍弃假设”处理：被舍弃的亚组在阶段 2 没有数据，它的交集假设只能由仍在试验中的部分代表。注意这不是“补一个保守的 1”，而是**把交集缩小到仍在组内的指标**；数学上，$H_J\subseteq H_{J\cap I^*}$，所以用后者的 P 值是有效的。

### 28.2.2 组合与闭合

对每个含 $i\in I^*$ 的交集 $H_J$，用加权反正态组合：
$$
C(P_J^{(1)},P_J^{(2)})
=1-\Phi\Bigl\{w_1\Phi^{-1}(1-P_J^{(1)})+w_2\Phi^{-1}(1-P_J^{(2)})\Bigr\},
$$
其中 $w_1,w_2>0$、$w_1^2+w_2^2=1$，在试验开始前固定。若两阶段样本量相同，常取 $w_1=w_2=\sqrt{0.5}$；即使阶段 2 样本量依据阶段 1 数据调整，这个组合仍然有效。

闭合检验程序：

1. 对每个 $J$（含 $I^*$ 中至少一个指标），计算 $C_J=C(P_J^{(1)},P_J^{(2)})$。
2. 若 $C_J\le\alpha$，拒绝 $H_J$。
3. 对元素假设 $H_j$，若**所有**含 $j$ 的 $J$ 都有 $C_J\le\alpha$，则拒绝 $H_j$。

校正后组合 P 值为
$$
\tilde P_j=\max_{J:\,j\in J}C_J.
$$
它满足：$\tilde P_j\le\alpha$ 当且仅当 $H_j$ 在闭合程序中被拒绝。

> **常见误解**：$P_J^{(2)}=P_{J\cap I^*}^{(2)}$ 看起来像“把被舍弃的亚组直接删掉”。其实它对应的是**交集假设的缩小**：$H_J$ 要求 $J$ 中所有亚组都无效；既然被舍弃的亚组不再检验，我们只用仍在组内的部分来代表这个更强的交集。有效性来自 $H_J\subseteq H_{J\cap I^*}$，不是来自“删除数据”。

### 28.2.3 示例：2 个阶段、4 个人群

这个例子取自 Jennison & Turnbull (2007, 第 6 节)。全人群与三个亚人群为：

- $\Omega_1$：全人群；
- $\Omega_2$：仅男性；
- $\Omega_3$：50 岁以上男性；
- $\Omega_4$：吸烟男性。

元素假设 $H_i:\theta_i\le0$，$i=1,\ldots,4$。表 28.1 给出阶段 1 与阶段 2 的 P 值（印刷页 519）：

| 人群 | 阶段 1 P | 阶段 2 P |
|---|---:|---:|
| 全人群 $\Omega_1$ | $P_1^{(1)}=0.20$ | — |
| 仅男性 $\Omega_2$ | $P_2^{(1)}=0.10$ | $P_2^{(2)}=0.11$ |
| 50 岁以上男性 $\Omega_3$ | $P_3^{(1)}=0.03$ | $P_3^{(2)}=0.08$ |
| 吸烟男性 $\Omega_4$ | $P_4^{(1)}=0.03$ | $P_4^{(2)}=0.03$ |

由于 $P_1^{(1)}=0.20$ 很高，阶段 2 的入组被限定为“仅男性”，即 $I^*=\{2,3,4\}$；试验结束时只检验 $H_2,H_3,H_4$。

表 28.2 给出全部 15 个交集的 Simes P 值、组合 Z 与组合 P（印刷页 519）。下面这张表由 `code/chapter-28.R` 逐行复算，Z 与书中三位小数一致：

| 交集 $H_J$ | $P_J^{(1)}$ | $P_J^{(2)}$ | $Z_J$ | $P_J$ | $P_J\le0.025$? |
|---|---:|---:|---:|---:|:---:|
| $H_1$ | 0.200 | — | — | — | 未检验 |
| $H_2$ | 0.100 | 0.110 | 1.773 | 0.038 | 否 |
| $H_3$ | 0.030 | 0.080 | 2.323 | 0.010 | 是 |
| $H_4$ | 0.030 | 0.030 | 2.660 | 0.004 | 是 |
| $H_{12}$ | 0.200 | 0.110$^*$ | 1.462 | 0.072 | 否 |
| $H_{13}$ | 0.060 | 0.080$^*$ | 2.093 | 0.018 | 是 |
| $H_{14}$ | 0.060 | 0.030$^*$ | 2.429 | 0.008 | 是 |
| $H_{23}$ | 0.060 | 0.110 | 1.967 | 0.025 | 是（边界） |
| $H_{24}$ | 0.060 | 0.060 | 2.199 | 0.014 | 是 |
| $H_{34}$ | 0.030 | 0.060 | 2.429 | 0.008 | 是 |
| $H_{123}$ | 0.090 | 0.110$^*$ | 1.815 | 0.035 | 否 |
| $H_{124}$ | 0.090 | 0.060$^*$ | 2.047 | 0.020 | 是 |
| $H_{134}$ | 0.045 | 0.060$^*$ | 2.298 | 0.011 | 是 |
| $H_{234}$ | 0.045 | 0.090 | 2.147 | 0.016 | 是 |
| $H_{1234}$ | 0.060 | 0.090$^*$ | 2.047 | 0.020 | 是 |

$^*$ 阶段 2 中 $P_{\{1\}\cup I}^{(2)}=P_I^{(2)}$（$I\subseteq\{2,3,4\}$）。

**逐行核对**：

- $H_1$ 没有阶段 2 P 值，因为阶段 2 不再入组全人群；它也不参与“拒绝 $H_1$”的判断（$H_1$ 不是阶段 2 的检验对象）。表 28.2 把它列为“未检验”，不是“不拒绝”。
- $H_2$：阶段 1 Simes 就是 $0.10$；阶段 2 是 $0.11$；组合 $Z=1.773$，$P=0.038$。
- $H_3$：阶段 1 $0.03$，阶段 2 $0.08$，组合 $Z=2.323$，$P=0.010$。
- $H_4$：阶段 1 $0.03$，阶段 2 $0.03$，组合 $Z=2.660$，$P=0.004$。
- $H_{12}$：阶段 1 Simes 对 $(0.20,0.10)$ 给 $2\times0.10=0.20$；阶段 2 对 $\{2\}$ 给 $0.11$（因为 $1$ 被舍弃，$J\cap I^*=\{2\}$）；组合 $Z=1.462$，$P=0.072$。
- $H_{123}$：阶段 1 对 $(0.20,0.10,0.03)$ 给 $\min(3\times0.03,3\times0.10/2,0.20)=0.09$；阶段 2 对 $(0.11,0.08)$ 给 $\min(2\times0.08,0.11)=0.11$；组合 $Z=1.815$，$P=0.035$。这就是挡住 $H_2$ 与 $H_3$ 的“瓶颈”。

**闭合判断**：

- $H_4$：所有含 4 的交集——$\{4\},\{1,4\},\{2,4\},\{3,4\},\{1,2,4\},\{1,3,4\},\{2,3,4\},\{1,2,3,4\}$——的 $P_J$ 都小于 $0.025$，所以拒绝 $H_4$。
- $H_2$：含 2 的交集中，$H_{12}$ 的 $P=0.072>0.025$，$H_{123}=0.035>0.025$，所以不拒绝。
- $H_3$：含 3 的交集中，$H_{123}=0.035>0.025$，所以不拒绝。

校正后组合 P 值：
$$
\tilde P_2=0.0718,\qquad
\tilde P_3=0.0347,\qquad
\tilde P_4=0.0203.
$$
只有 $\tilde P_4<0.025$，与闭合程序的结论一致。

> **作者观点**：这个例子说明，**阶段 1 的单个 P 值小，不等于最终能拒绝**。$H_3$ 的阶段 1 P 值只有 $0.03$，但含它的 $H_{123}$ 被 $H_{12}$ 的高 P 值拖到 $0.035$。闭合程序要求“所有含 3 的交集都过关”，而不是“$H_3$ 自己过关”。

### 交互演示：图 28.1　交集假设与闭合检验

<script src="assets/ch28-data.js"></script>

```html
<div class="viz" data-viz>
  <div class="viz-head">
    <p class="viz-title">图 28.1　哪些交集被拒绝，决定哪个元素假设被拒绝</p>
    <p class="viz-sub">数据为原书表 28.2（印刷页 519）。点击任一交集查看其两阶段 P 值与组合结果；再点击元素假设，查看“所有含它的交集”是否都过关。数据为原书数据。</p>
  </div>
  <div class="viz-body">
    <div class="viz-controls">
      <div class="ctl">
        <label for="ch28-mode">查看方式</label>
        <select id="ch28-mode">
          <option value="subset" selected>按交集查看</option>
          <option value="element">按元素假设查看</option>
        </select>
      </div>
      <div class="ctl">
        <label for="ch28-el">元素假设</label>
        <select id="ch28-el">
          <option value="2">H2（仅男性）</option>
          <option value="3">H3（50 岁以上男性）</option>
          <option value="4" selected>H4（吸烟男性）</option>
        </select>
      </div>
    </div>
    <div id="ch28-fig1"></div>
    <div class="viz-readout prose" id="ch28-read1"></div>
    <div class="viz-legend">
      <span class="item"><span class="swatch" style="background:var(--series-2)"></span>已拒绝（P ≤ 0.025）</span>
      <span class="item"><span class="swatch" style="background:var(--series-1);opacity:.45"></span>未拒绝</span>
      <span class="item"><span class="swatch" style="background:var(--line-strong)"></span>α = 0.025</span>
    </div>
  </div>
</div>
<script>
(function () {
  function init() {
    var host = document.getElementById("ch28-fig1");
    var mode = document.getElementById("ch28-mode");
    var el = document.getElementById("ch28-el");
    if (!host || !mode || !el || !window.Sequential || !window.CH28) return;
    var D = window.CH28, Chart = window.Sequential.Chart;
    var current = "{4}";

    function draw() {
      var panel = host.closest("[data-viz]");
      if (panel) panel.__redraw = draw;
      var rows = D.table282.filter(function (r) { return r.P !== null && r.P !== undefined; });
      var isElement = mode.value === "element";
      var target = +el.value;
      var show = rows;
      if (isElement) {
        show = rows.filter(function (r) {
          var members = r.J.replace(/[{}]/g, "").split(",").map(Number);
          return members.indexOf(target) >= 0;
        });
      }
      var labels = show.map(function (r) { return r.J; });
      var vals = show.map(function (r) { return r.P; });
      var maxY = Math.max(0.08, Math.max.apply(null, vals) + 0.02);
      var chart = new Chart(host, {
        height: Math.max(320, show.length * 26 + 80),
        margin: { top: 18, right: 28, bottom: 48, left: 96 },
        xLabel: "组合 P 值（越小证据越强）", yLabel: "",
        xDomain: [0, maxY], yDomain: [0, show.length],
        xTicks: 5, yTickValues: [],
        xFormat: function (v) { return v.toFixed(2); }
      });
      chart.setScales([0, maxY], [0, show.length]).axes();
      chart.vline(D.alpha, { color: "var(--line-strong)", dash: "5 4" });

      show.forEach(function (r, i) {
        var yy = show.length - i - 0.7;
        var rej = r.P <= D.alpha;
        chart.rect(0, yy, r.P, 0.52, {
          color: rej ? "var(--series-2)" : "var(--series-1)",
          opacity: rej ? 0.95 : 0.45
        });
        chart.label(0, yy + 0.26, r.J, {
          anchor: "end", dx: -8,
          color: r.J === current ? "var(--accent)" : "var(--ink-2)"
        });
        chart.label(r.P, yy + 0.26, r.P.toFixed(3), { anchor: "start", dx: 6 });
      });

      var read = document.getElementById("ch28-read1");
      if (!isElement) {
        var pick = show.filter(function (r) { return r.J === current; })[0] || show[0];
        if (!pick) { read.textContent = "没有可显示的交集。"; return; }
        read.innerHTML = "交集 <strong>" + pick.J + "</strong>：阶段 1 Simes P = " +
          pick.p1.toFixed(3) + "，阶段 2 P = " + pick.p2.toFixed(3) +
          "，组合 Z = " + pick.Z.toFixed(3) + "，组合 P = " + pick.P.toFixed(4) +
          (pick.P <= D.alpha ? "；<strong>拒绝</strong>该交集。" : "；<strong>不拒绝</strong>该交集。") +
          " 点击柱形可切换交集。";
      } else {
        var failed = show.filter(function (r) { return r.P > D.alpha; });
        read.innerHTML = "元素假设 <strong>H" + target + "</strong> 涉及 " + show.length +
          " 个交集；其中 " + failed.length + " 个未过关" +
          (failed.length ? "（" + failed.map(function (r) { return r.J; }).join("、") + "）" : "") +
          "。闭合程序" + (failed.length ? "<strong>不拒绝</strong>" : "<strong>拒绝</strong>") +
          " H" + target + "。";
      }
    }

    // 点击柱形选择交集：用一层透明按钮覆盖左侧标签区
    host.addEventListener("click", function (ev) {
      if (mode.value !== "subset") return;
      var rect = host.getBoundingClientRect();
      var y = ev.clientY - rect.top;
      var chartTop = 18, chartBottom = host.clientHeight - 48;
      var rows = D.table282.filter(function (r) { return r.P !== null; });
      var h = (chartBottom - chartTop) / rows.length;
      var idx = Math.floor((y - chartTop) / h);
      if (idx >= 0 && idx < rows.length) {
        current = rows[rows.length - 1 - idx].J;
        draw();
      }
    });
    mode.addEventListener("change", draw);
    el.addEventListener("change", draw);
    draw();
  }
  (window.__viz = window.__viz || []).push(function () {
    if (!window.Sequential || !window.CH28) return;
    init();
  });
})();
</script>
```

**读图提示**：

- 默认按交集查看，$H_4$ 的柱形最短（$P=0.004$），远在 $\alpha=0.025$ 左侧；$H_{12}$ 的柱形最长（$P=0.072$），在右侧。
- 切到“按元素假设查看”，选 $H_2$：会看到 $H_{12}$ 与 $H_{123}$ 两根柱子越过了 $\alpha$ 线，所以 $H_2$ 不能拒绝。
- 选 $H_4$：所有含 4 的交集都在 $\alpha$ 线左侧，所以 $H_4$ 被拒绝。
- 注意 $H_{23}$ 的组合 P 恰好是 $0.0246$，刚好在 $\alpha$ 以下；这类“边界上的拒绝”对权重与舍入很敏感，实际报告时要给出精确值。

---

## 28.3 自适应富集到底能带来多少收益

### 28.3.1 Burnett–Jennison 的比较

Burnett & Jennison (2021) 研究了一个自然的问题：当新治疗预期只在某个亚人群中特别有效时，引入自适应富集到底能带来多少收益？他们考虑一项 Ⅲ 期试验，比较新治疗 $A$ 与对照 $B$。人群中有一个生物标志物阳性的亚人群 $S_1$，预期治疗效应较高；其补集为 $S_2$。对 $j=1,2$，$S_j$ 中患者接受 $A$ 的应答服从 $N(\mu_{Aj},\sigma^2)$，接受 $B$ 的应答服从 $N(\mu_{Bj},\sigma^2)$。治疗效应为
$$
\theta_1=\mu_{A1}-\mu_{B1},\qquad
\theta_2=\mu_{A2}-\mu_{B2}.
$$
若 $S_1$ 占全人群的比例为 $\lambda$，全人群的治疗效应为
$$
\theta_3=\lambda\theta_1+(1-\lambda)\theta_2.
$$
研究者关心 $H_1:\theta_1\le0$ 与 $H_3:\theta_3\le0$，但不检验 $H_2:\theta_2\le0$。试验分两阶段；阶段 1 后得到 $\hat\theta_1^{(1)},\hat\theta_2^{(1)},\hat\theta_3^{(1)}$，并决定阶段 2 只入组 $S_1$（富集）还是继续全人群。总样本量固定；若富集，阶段 2 中 $S_1$ 的人数相应增加，相当于把原本给 $S_2$ 的样本“转移”给 $S_1$。

检验用闭合程序，交集 $H_{13}$ 的阶段 1 P 值用 Simes：
$$
P_{13}^{(1)}=\min\{2\min(P_1^{(1)},P_3^{(1)}),\max(P_1^{(1)},P_3^{(1)})\}.
$$
富集时 $P_{13}^{(2)}=P_1^{(2)}$；不富集时再用一次 Simes 得 $P_{13}^{(2)}$。组合 Z 为
$$
Z_1^{(c)}=w_1Z_1^{(1)}+w_2Z_1^{(2)},\quad
Z_3^{(c)}=w_1Z_3^{(1)}+w_2Z_3^{(2)},\quad
Z_{13}^{(c)}=w_1Z_{13}^{(1)}+w_2Z_{13}^{(2)}.
$$
闭合程序拒绝 $H_1$ 当且仅当
$$
Z_1^{(c)}\ge\Phi^{-1}(1-\alpha)
\quad\text{且}\quad
Z_{13}^{(c)}\ge\Phi^{-1}(1-\alpha),
$$
拒绝 $H_3$ 当且仅当
$$
Z_3^{(c)}\ge\Phi^{-1}(1-\alpha)
\quad\text{且}\quad
Z_{13}^{(c)}\ge\Phi^{-1}(1-\alpha).
$$
注意 $H_{13}$ 是两者的“共同门槛”：只要 $H_{13}$ 不过，$H_1$ 与 $H_3$ 都不能拒绝。

**收益函数**。Burnett & Jennison 定义
$$
G(\theta,X)=\lambda\theta_1\mathcal R_1+\theta_3\mathcal R_3,
\tag{28.1}
$$
其中 $\mathcal R_1$ 是“$H_1$ 被拒绝但 $H_3$ 未被拒绝”的指示变量，$\mathcal R_3$ 是“$H_3$ 被拒绝”的指示变量，$X$ 概括全部数据与期中决定。这个函数奖励“发现有效”的决定，并按**获益人群的规模**与**该人群中的效应大小**加权：只拒绝 $H_1$ 时，获益人群是 $S_1$，权重 $\lambda\theta_1$；拒绝 $H_3$ 时，获益人群是全人群，权重 $\theta_3$。若 $H_3$ 也被拒绝，则按全人群计，不重复计算 $S_1$。

给定 $\theta$ 的先验 $\pi(\theta)$，期望收益为
$$
E\{G(\theta,X)\}=\int \pi(\theta)E_\theta\{G(\theta,X)\}\,d\theta.
$$
他们用模拟寻找使期望收益最大的决策规则 $d(X_1)$。

**比较对象**。总样本量与自适应富集（AE）设计相同：

- **FF（Fixed Full population）**：单阶段，$\lambda$ 比例来自 $S_1$，用闭合程序检验 $H_1$ 与 $H_3$。
- **FS（Fixed Sub-population）**：所有患者来自 $S_1$，只检验 $H_1$。
- **AE（Adaptive Enrichment）**：两阶段，期中依据数据决定是否富集。

**结论**（印刷页 522–523）：

1. 当 $\theta_{0,3}=0.5(\theta_{0,1}+\theta_{0,2})$ 较大，或 $\theta_{0,1}$ 只略大于 $\theta_{0,2}$ 时，**FF 最好**。
2. 当 $\theta_{0,2}$ 很小、$\theta_{0,1}$ 明显大于 $\theta_{0,2}$ 时，**FS 最好**。
3. AE 最优的区域存在，但相对于 FF 与 FS 中较优者的**增益十分有限**。
4. 即使用分散的先验、改变亚组大小、改变期中时点，他们仍“未能找到 AE 设计同时显著优于 FS 与 FF 设计的示例”。
5. AE 的一个真实优势是**选择性**：当 $S_2$ 中效应很小或不存在时，AE 更不容易错误地宣称全人群获益。
6. 另一个现实优势是**可接受性**：研究者可能不愿一开始就只做 $S_1$；AE 允许先全人群入组，期中看到 $S_2$ 不利再调整。

> **作者观点**：Burnett–Jennison 的结论是本章最容易被误读的地方。它不是说“AE 没用”，而是说：**在一个已经被精心优化的非自适应设计面前，AE 的额外收益通常不大**。AE 的价值更多在于“选择正确的人群”“避免错误地推广到全人群”“让研究者与监管都能接受”，而不是单纯提高功效。

**为什么分散先验没有让 AE 更占优？** 他们的解释很值得记住：

- 先验方差大时，期中数据对 $\theta_1,\theta_2$ 提供的信息有限，期中时仍有很大不确定性，AE 的决策依据不足；
- 先验方差小时，期中数据对后验分布影响很小，AE 的结果接近单点先验，增益自然有限。

换句话说，**自适应只在“期中数据能显著改变判断”时才有价值**；如果期中数据本身很嘈杂，或者先验已经很强，AE 的好处就会被抵消。

### 28.3.2 Ondra et al.：带抽样成本的两阶段优化

Ondra et al. (2019) 处理同样的检验问题，但允许两个亚人群的入组率不同于基础人群比例，并在两阶段设计中依据阶段 1 数据调整阶段 2 的入组率。他们用简单的 Bonferroni 校正，在 $\alpha/2$ 水平分别检验 $H_1$ 与 $H_3$。有了这种多重检验结构，设计可以用数值积分与动态规划优化。

他们提出两个效用函数：

- **社会视角**：类似 (28.1)，但加入与试验中患者人数成正比的抽样成本；
- **申办方视角**：用估计 $\hat\theta$ 取代 $\theta$，因为新药定价会基于效应估计。

由于计入每位患者的成本，当 $\hat\theta_3^{(1)}$ 与 $\hat\theta_1^{(1)}$ 都低时，期中会因无效提前停止。Ondra et al. 的结果显示，带自适应富集的优化两阶段设计可以有显著更高的期望收益；但原书提醒：**这部分增益来自提前停止节省的成本，难以单独归功于富集本身**。

### 28.3.3 Ballarini et al.：任一亚组可能获益

Ballarini et al. (2021) 考虑新治疗可能对**任一**亚组特别有益的情形。研究者要检验 $H_1:\theta_1\le0$ 与 $H_2:\theta_2\le0$。他们用闭合程序，对交集假设用加权 Bonferroni，并按第 23.6 节的条件错误率方法合并两阶段结果。总样本量固定，但两个亚组的入组率可以不同于基础人群比例，阶段 2 的入组率依据阶段 1 数据调整。

以 $\mathcal R_1,\mathcal R_2$ 分别表示 $H_1,H_2$ 被拒绝的指示变量，收益函数为
$$
G=\lambda\mathcal R_1+(1-\lambda)\mathcal R_2.
\tag{28.2}
$$
假定 $\theta$ 的先验为双变量正态，他们优化：总样本量在阶段 1/2 的分配、阶段 1 的分配比、阶段 2 的条件分配比、交集检验的权重。结论：

- 最优设计参数对先验均值与方差**很敏感**；
- 在他们给出的例子里，**优化的单阶段设计与优化的两阶段设计，最大期望收益非常接近**；
- 因此没有明确证据表明自适应富集能改善一个精心选择的非自适应设计。

### 28.3.4 Rosenblum, Fang & Liu：把设计写成线性规划

Rosenblum, Fang & Liu (2020) 在 Ballarini et al. 的问题上增加 $H_3:\theta_3\le0$，其中 $\theta_3=\lambda\theta_1+(1-\lambda)\theta_2$。阶段 1 从 $S_1,S_2$ 分别取 $n_1^{(1)},n_2^{(1)}$ 个观测，得到 $\hat\theta_1^{(1)},\hat\theta_2^{(1)}$。阶段 2 的样本量 $(n_1^{(2)},n_2^{(2)})$ 从 $L$ 个候选值中选：

- $n_1^{(2)}=0$：舍弃 $S_1$；
- $n_2^{(2)}=0$：舍弃 $S_2$；
- 两者都为 0：因无效或有效停止。

阶段 2 后，用合并估计
$$
\hat\theta_1^{(c)}=\frac{n_1^{(1)}\hat\theta_1^{(1)}+n_1^{(2)}\hat\theta_1^{(2)}}{n_1^{(1)}+n_1^{(2)}},\qquad
\hat\theta_2^{(c)}=\frac{n_2^{(1)}\hat\theta_2^{(1)}+n_2^{(2)}\hat\theta_2^{(2)}}{n_2^{(1)}+n_2^{(2)}},
$$
以及 $\hat\theta_3^{(c)}=\lambda\hat\theta_1^{(c)}+(1-\lambda)\hat\theta_2^{(c)}$，构造 $Z_1^{(c)},Z_2^{(c)},Z_3^{(c)}$。这些都是 $\theta=(\theta_1,\theta_2)$ 的充分统计量的函数。

他们要求 FWER $\le\alpha$，并在若干情景下达到最小功效；目标是最小化对先验平均的期望总样本量。优化对象包括阶段 1 样本量、每个 $(\hat\theta_1^{(1)},\hat\theta_2^{(1)})$ 对应的阶段 2 样本量、以及最终的拒绝规则。做法是把问题转成线性规划：把两阶段的分布离散到很细的网格，把 FWER 与功效写成线性约束，把期望样本量写成线性函数；尽管维数极高，仍可用稀疏线性规划求解。

原书对这类“优化设计”的评价很谨慎：**难以分辨良好表现究竟来自精心选择的停止规则，还是来自对最终数据更有效的分析**。他们建议把这些方法用到 Ondra、Burnett–Jennison、Ballarini 的问题上，看是否能带来明显的期望收益提升。

### 28.3.5 比较设计的方法论

这一节最重要的不是某个具体数字，而是比较设计的原则：

1. **先把每种设计调到最好，再比较。** 拿一个未优化的标准设计去比一个精心优化的新设计，结论没有意义。
2. **先明确目标，再谈效率。** 是最大化期望收益、最大化功效、最小化样本量，还是最大化“正确人群”的概率？不同目标会选出不同设计。
3. **收益函数是把目标写清楚的工具。** (28.1) 与 (28.2) 都是例子；没有收益函数，“哪个设计更好”就是空的。
4. **不要只看均值。** 自适应设计可能在有利情景下更好、在不利情景下更差；要看整个情景分布，而不只是先验平均。
5. **把操作成本算进去。** 生物标志物筛查、延迟、亚组定义变更、DMC 会议，都是真实成本。

> **教学补充**：可以把 FF/FS/AE 的选择想成一个 $2\times2$ 表：**亚组外是否有效**（是/否）× **是否愿意为宽标签付出样本量**（是/否）。若亚组外很可能有效且要宽标签，FF；若亚组外很可能无效且只要靶向标签，FS；若不确定、且希望保留“看到不利再收缩”的选项，AE。AE 不是“更高级”，而是“为不确定性买了一个期权”。

---

## 28.4 用中间终点触发富集

### 28.4.1 为什么需要中间终点

很多试验的主要终点需要很长时间才能观测到。例如：

- **PTSD 心理治疗试验**：主要终点是治疗后 12 个月的 CAPS-5 评分；期中分析时只有少数患者完成 12 个月随访，但许多患者已有 3 个月评分。
- **肿瘤生存试验**：主要终点是总生存（OS）；期中时死亡事件很少，但无进展生存（PFS）已有信息。

3 个月评分与 12 个月评分相关；PFS 改善通常先于 OS 改善。因此，用短期终点 $\phi_i$ 做富集决定，再用长期终点 $\theta_i$ 做最终检验，是很自然的想法。

问题在于：**短期终点与长期终点来自同一批患者，数据不是独立的。** 如果直接把“期中之后对阶段 1 队列的长期随访”算进阶段 2 的 P 值，就会破坏组合检验所要求的独立增量结构。

### 28.4.2 错误的划分：按分析时点切

设在亚人群 $i$ 中，短期与长期治疗效应分别为 $\phi_i$ 与 $\theta_i$。期中分析时，有估计 $\hat\phi_i^{(1)}$、$\hat\theta_i^{(1)}$，长期终点的信息为 $\mathcal I_i^{(1)}$。最终分析时，基于全试验累积数据得到 $\hat\theta_i^{(2)}$，信息为 $\mathcal I_i^{(2)}$。

长期终点的得分统计量为
$$
S_1^{(i)}=\hat\theta_i^{(1)}\mathcal I_i^{(1)},
\qquad
S_2^{(i)}=\hat\theta_i^{(2)}\mathcal I_i^{(2)}.
$$
一个很自然的做法是用分阶段 Z 值
$$
Z_i^{(1)}=\frac{S_1^{(i)}}{\sqrt{\mathcal I_i^{(1)}}},
\qquad
Z_i^{(2)}=\frac{S_2^{(i)}-S_1^{(i)}}{\sqrt{\mathcal I_i^{(2)}-\mathcal I_i^{(1)}}}
$$
做组合检验。这要求：当 $\theta_i=0$ 时，$Z_i^{(1)}$ 与 $Z_i^{(2)}$ 是相互独立的 $N(0,1)$。在简单设计中，这由得分统计量的独立增量性质保证：
$$
S_2^{(i)}-S_1^{(i)}\mid \mathcal I_i^{(2)}-\mathcal I_i^{(1)}
\sim N\bigl(\theta_i(\mathcal I_i^{(2)}-\mathcal I_i^{(1)}),\,
\mathcal I_i^{(2)}-\mathcal I_i^{(1)}\bigr).
\tag{28.3}
$$

但在富集设计中，这个性质可能失效。考虑那些“短期终点在分析 1 已观测、长期终点到分析 2 才观测”的患者：

- 他们既贡献于 $\hat\phi_i^{(1)}$，又贡献于增量 $S_i^{(2)}-S_i^{(1)}$；
- 这两个贡献相关；
- 更糟的是，$\hat\phi_i^{(1)}$ 被用来做富集决定，从而影响 $\mathcal I_i^{(2)}$ 的取值（哪些患者继续、随访多久）。

结果是：$Z_i^{(1)}$ 与 $Z_i^{(2)}$ 不再独立，组合检验的 Ⅰ 类错误控制失效。Bauer & Posch (2004) 在一个兼具短期与长期事件发生时间终点的两阶段设计中指出了这个问题，并给出一个 Ⅰ 类错误必然膨胀的极端情景。Jenkins, Stone & Jennison (2011, 附录 B) 的模拟显示，在 PFS/OS 的例子中，阶段 2 的 P 值可出现显著偏倚。

### 28.4.3 正确的划分：按入组队列切

Jenkins, Stone & Jennison (2011) 提出：**让阶段 1 与阶段 2 的 P 值基于不同的患者队列。**

- $P_i^{(1)}$ 只用**期中分析之前入组**的患者（队列 1）；
- $P_i^{(2)}$ 只用**期中分析之后入组**的患者（队列 2）。

关键点是：队列 1 的患者在期中之后继续随访，他们的**后续长期数据仍然算进 $P_i^{(1)}$**，而不是算进 $P_i^{(2)}$。这样，两个 P 值来自不同患者组，给定阶段 2 设计时 $P^{(2)}$ 的条件分布大大简化。

为了 $P^{(1)}$ 在原假设下分布正确，还有一条硬性要求：**队列 1 收集多少长期数据，不能依赖他们的短期应答。** 因为短期应答可能预测长期生存；如果“短期有效就多随访、短期无效就少随访”，那么 $P^{(1)}$ 的分布就被选择污染了。正确做法是：无论短期结果如何、无论富集决定如何，队列 1 都随访一个**预先指定的固定时长**。

满足这两条后，阶段 1 与阶段 2 的 P 值就可以按 §28.2 的方法组合。

> **作者观点**：这一节的技术核心不是“用短期终点”，而是“**不要让同一批患者的短期应答同时决定他们长期数据的去留**”。只要随访时长与短期应答脱钩，短期终点仍可以用来做决定；否则再精巧的组合检验也救不了 Ⅰ 类错误。

### 交互演示：图 28.2　两种数据划分

```html
<div class="viz" data-viz>
  <div class="viz-head">
    <p class="viz-title">图 28.2　中间终点触发富集时，数据应该怎么切</p>
    <p class="viz-sub">切换“按分析时点切”与“按入组队列切”，拖动期中时点，观察同一批患者的短期与长期数据是否被分到同一个 P 值里。示意图，非原书图。</p>
  </div>
  <div class="viz-body">
    <div class="viz-controls">
      <div class="ctl">
        <label for="ch28-scheme">划分方案</label>
        <select id="ch28-scheme">
          <option value="naive" selected>按分析时点切（有偏）</option>
          <option value="cohort">按入组队列切（有效）</option>
        </select>
      </div>
      <div class="ctl">
        <label for="ch28-t">期中时点 <output id="ch28-t-out">50%</output></label>
        <input type="range" id="ch28-t" min="0.25" max="0.7" step="0.01" value="0.5">
      </div>
    </div>
    <div id="ch28-fig2"></div>
    <div class="viz-readout prose" id="ch28-read2"></div>
    <div class="viz-legend">
      <span class="item"><span class="swatch" style="background:var(--series-1)"></span>阶段 1 队列</span>
      <span class="item"><span class="swatch" style="background:var(--series-2)"></span>阶段 2 队列</span>
      <span class="item"><span class="swatch" style="background:var(--series-3)"></span>重叠 / 偏倚来源</span>
    </div>
  </div>
</div>
<script>
(function () {
  function init() {
    var host = document.getElementById("ch28-fig2");
    var scheme = document.getElementById("ch28-scheme");
    var tIn = document.getElementById("ch28-t");
    var tOut = document.getElementById("ch28-t-out");
    if (!host || !scheme || !tIn) return;
    var NS = "http://www.w3.org/2000/svg";

    function E(tag, attrs, parent) {
      var e = document.createElementNS(NS, tag);
      for (var k in attrs) e.setAttribute(k, attrs[k]);
      parent.appendChild(e);
      return e;
    }

    function draw() {
      var panel = host.closest("[data-viz]");
      if (panel) panel.__redraw = draw;
      var t = +tIn.value;
      tOut.textContent = Math.round(t * 100) + "%";
      var W = 800, H = 330;
      var x0 = 96, x1 = 752, domain = 1.42;
      var X = function (v) { return x0 + v / domain * (x1 - x0); };
      host.innerHTML = "";
      var svg = E("svg", { viewBox: "0 0 " + W + " " + H, width: "100%", role: "img" }, host);

      // baseline
      E("line", { x1: x0, x2: x1, y1: 292, y2: 292, stroke: "var(--line-strong)", "stroke-width": 1 }, svg);
      E("text", { x: x0, y: 310, "text-anchor": "middle", "font-size": 11, fill: "var(--ink-3)" }, svg).textContent = "入组开始";
      E("text", { x: X(1), y: 310, "text-anchor": "middle", "font-size": 11, fill: "var(--ink-3)" }, svg).textContent = "试验结束";
      E("text", { x: X(1.35), y: 310, "text-anchor": "middle", "font-size": 11, fill: "var(--ink-3)" }, svg).textContent = "随访结束";

      // interim line
      E("line", { x1: X(t), x2: X(t), y1: 36, y2: 286, stroke: "var(--accent)", "stroke-width": 1.4, "stroke-dasharray": "5 4" }, svg);
      E("text", { x: X(t) + 5, y: 30, "font-size": 12, fill: "var(--accent)" }, svg).textContent = "期中分析 t";

      // stage labels
      function rowLabel(y, txt) {
        E("text", { x: x0 - 10, y: y + 20, "text-anchor": "end", "font-size": 11, fill: "var(--ink-3)" }, svg).textContent = txt;
      }
      rowLabel(52, "入组");
      rowLabel(112, "短期/长期");
      rowLabel(190, "组合 P 值");

      // enrollment bars
      E("rect", { x: X(0), y: 52, width: X(t) - X(0), height: 32, fill: "var(--series-1)", opacity: 0.85, rx: 4 }, svg);
      E("rect", { x: X(t), y: 52, width: X(1) - X(t), height: 32, fill: "var(--series-2)", opacity: 0.75, rx: 4 }, svg);
      E("text", { x: (X(0) + X(t)) / 2, y: 72, "text-anchor": "middle", "font-size": 12, fill: "#fff" }, svg).textContent = "阶段 1 队列";
      E("text", { x: (X(t) + X(1)) / 2, y: 72, "text-anchor": "middle", "font-size": 12, fill: "#fff" }, svg).textContent = "阶段 2 新入组";

      if (scheme.value === "naive") {
        // short-term P1
        E("rect", { x: X(0), y: 112, width: X(t) - X(0), height: 28, fill: "var(--series-1)", opacity: 0.55, rx: 4 }, svg);
        E("text", { x: (X(0) + X(t)) / 2, y: 130, "text-anchor": "middle", "font-size": 11, fill: "var(--ink-1)" }, svg).textContent = "短期终点 → P(1)";
        // stage 2 long-term P: new cohort
        E("rect", { x: X(t), y: 158, width: X(1) - X(t), height: 28, fill: "var(--series-2)", opacity: 0.55, rx: 4 }, svg);
        E("text", { x: (X(t) + X(1)) / 2, y: 176, "text-anchor": "middle", "font-size": 11, fill: "var(--ink-1)" }, svg).textContent = "新队列长期 → P(2)";
        // overlapping stage 1 long-term follow-up
        var end1 = Math.min(1.35, t + 0.4);
        E("rect", { x: X(t), y: 198, width: X(end1) - X(t), height: 28, fill: "var(--series-3)", opacity: 0.65, rx: 4 }, svg);
        E("text", { x: (X(t) + X(end1)) / 2, y: 216, "text-anchor": "middle", "font-size": 11, fill: "var(--ink-1)" }, svg).textContent = "阶段 1 队列在 t 后的长期随访";
        E("text", { x: X(end1) + 6, y: 216, "font-size": 11, fill: "var(--series-3)" }, svg).textContent = "也进入 P(2)";
        // arrow highlighting same patients
        E("path", { d: "M " + (X(t) - 4) + " 84 C " + (X(t) - 40) + " 130, " + (X(t) - 40) + " 180, " + (X(t) + 6) + " 198",
          fill: "none", stroke: "var(--series-3)", "stroke-width": 1.6, "stroke-dasharray": "4 3" }, svg);
        E("text", { x: X(t) - 58, y: 154, "text-anchor": "end", "font-size": 11, fill: "var(--series-3)" }, svg).textContent = "同一批患者";
        document.getElementById("ch28-read2").innerHTML =
          "<strong>按分析时点切：</strong>阶段 1 队列的短期应答决定富集，而他们在期中之后的长期随访又被算进 P(2)。" +
          "短期与长期来自同一批患者，且随访时长可能依赖短期应答；独立增量 (28.3) 不再成立，Ⅰ 类错误可能膨胀。";
      } else {
        // cohort 1 long-term P1 fixed follow-up
        var end1 = Math.min(1.35, t + 0.4);
        E("rect", { x: X(0), y: 112, width: X(end1) - X(0), height: 28, fill: "var(--series-1)", opacity: 0.55, rx: 4 }, svg);
        E("text", { x: (X(0) + X(end1)) / 2, y: 130, "text-anchor": "middle", "font-size": 11, fill: "var(--ink-1)" }, svg).textContent = "队列 1 随访固定时长 → P(1)";
        // cohort 2 long-term P2
        var end2 = Math.min(1.35, 1 + 0.4);
        E("rect", { x: X(t), y: 158, width: X(end2) - X(t), height: 28, fill: "var(--series-2)", opacity: 0.55, rx: 4 }, svg);
        E("text", { x: (X(t) + X(end2)) / 2, y: 176, "text-anchor": "middle", "font-size": 11, fill: "var(--ink-1)" }, svg).textContent = "队列 2 随访 → P(2)";
        E("text", { x: X(t) + 8, y: 216, "font-size": 11, fill: "var(--series-2)" }, svg).textContent = "两组患者不同，数据不重叠";
        E("path", { d: "M " + X(0) + " 84 L " + X(0) + " 112", stroke: "var(--series-1)", "stroke-width": 1.4 }, svg);
        E("path", { d: "M " + X(t) + " 84 L " + X(t) + " 158", stroke: "var(--series-2)", "stroke-width": 1.4 }, svg);
        document.getElementById("ch28-read2").innerHTML =
          "<strong>按入组队列切：</strong>P(1) 只用队列 1（期中前入组），P(2) 只用队列 2（期中后入组）。" +
          "队列 1 的长期随访无论短期结果如何都按预先指定的时长收集，因此 P(1) 的分布不被选择污染；两组数据分开，组合检验有效。";
      }
    }
    scheme.addEventListener("change", draw);
    tIn.addEventListener("input", draw);
    draw();
  }
  (window.__viz = window.__viz || []).push(function () { init(); });
})();
</script>
```

**读图提示**：

- 把期中时点从 50% 拖到 70%：在“按分析时点切”方案里，阶段 1 队列在期中之后的随访区间变短，但重叠仍然存在；在“按队列切”方案里，两段数据始终分开。
- 图中橙色块是偏倚来源：它同时含“短期应答已用于决定”和“长期应答进入 P(2)”两层信息。
- 正确的方案不是“不要用短期终点”，而是“**短期终点可以决定谁继续，但不能决定谁被随访多久**”。这句话是 §28.4 的操作核心。

---

## 28.5 多个亚人群与成组序贯富集

### 28.5.1 Magnusson–Turnbull 成组序贯富集设计

§28.2 的两阶段设计只允许在**第一次分析**后选择一次。Magnusson & Turnbull (2013) 把富集放进**成组序贯**框架：第一次分析时舍弃部分亚人群，之后在剩余人群中做最多 $K$ 次分析。

**设定**。设 $S_1,\ldots,S_p$ 为**互不相交**的亚人群，$\theta_i$ 为 $S_i$ 中的治疗效应。为控制 FWER，M&T 假定
$$
\theta_i\ge0,\qquad i=1,\ldots,p.
$$
于是对每个 $i$，原假设为 $H_i:\theta_i=0$，备择为 $\theta_i>0$。

试验从全人群入组开始；第一次分析时舍弃若干亚人群。若全部被舍弃，试验因无效停止；否则入组仅限于剩余亚人群的并集 $S^*$。记 $\mathcal P^*$ 为 $S^*$ 亚人群的指标集，检验单一假设
$$
H_{\mathcal P^*}=\bigcap_{i\in\mathcal P^*}H_i
\quad\text{或等价地}\quad
H_{\mathcal P^*}:\theta_{\mathcal P^*}=0,
$$
其中 $\theta_{\mathcal P^*}$ 是 $S^*$ 中的平均治疗效应。之后以成组序贯方式继续，最多 $K$ 次分析。每次分析 $k$，对 $i\in\mathcal P^*$ 的有效得分统计量求和，得到 $H_{\mathcal P^*}$ 的得分统计量。

**边界**。用错误消耗函数 $\alpha_U^*(t)$ 与 $\alpha_L^*(t)$：$t$ 从 0 到 1 时，$\alpha_U^*$ 从 0 增到 $\alpha$，$\alpha_L^*$ 从 0 增到 $1-\alpha$。给定 $0<t_1<\cdots<t_K=1$，边界 $(\ell_k,u_k)$ 满足：

- 当所有 $\theta_i=0$ 时，在第 $k$ 次分析或之前**拒绝任一 $H_{S^*}$** 的概率为 $\alpha_U^*(t_k)$；
- 在第 $k$ 次分析或之前**因无效停止**的概率为 $\alpha_L^*(t_k)$。

这里要对每种可能的 $S^*=s^*$ 分别算概率，再求和。因为 Ⅰ 类错误是在“具体的舍弃规则与阶段 2 样本量规则”下算出来的，**这些规则必须在方案中写清楚，并在试验中严格执行**。

**选择规则**。M&T 考虑两种情形：

1. **亚人群无事先排序**：对每个 $S_i$ 计算 $Z_i^{(1)}$（检验 $H_i:\theta_i=0$ 对 $\theta_i>0$）。凡 $Z_i^{(1)}<\ell_1$ 的亚人群全部舍弃，$Z_i^{(1)}\ge\ell_1$ 的保留，$S^*$ 为保留者的并集。
2. **亚人群已排序**：假定 $\theta_1\ge\theta_2\ge\cdots\ge\theta_p$。若生物标志物 $B$ 的阈值 $\lambda_1>\cdots>\lambda_{p-1}$ 定义互不相交的亚组（$S_1:B\ge\lambda_1$，$S_i:\lambda_{i-1}>B\ge\lambda_i$，$S_p:B<\lambda_{p-1}$），定义
$$
r=\max\{i:Z_i^{(1)}>\ell_1\},
$$
并把 $S^*$ 取为 $S_1,\ldots,S_r$ 的并集。也就是说，只要某个 $i$ 或它上面的某个 $i'$ 越过 $\ell_1$，$S_i$ 就保留；这保证了“保留的亚组”是一个从高到低的连续段。

两种规则都能在水平 $\alpha$ 控制 FWER；证明在 M&T (2013) 附录，**依赖于 $\theta_i\ge0$**。

**数值例子**（印刷页 527）。三个互不相交亚人群，无明显排序；两阶段，计划样本量平均分配。若第一阶段后继续但舍弃一个或多个群体，全部计划观测分配给剩余亚群体，实现富集。试验有 15 种可能结果：对全人群的每个非空子集 $S^*$ 拒绝或不拒绝 $H_{S^*}$，或期中因无效停止。消耗函数为
$$
\alpha_U^*(0.5)=0.0125,\quad \alpha_U^*(1)=0.025,\quad
\alpha_L^*(0.5)=0.4875,\quad \alpha_L^*(1)=0.975,
$$
边界为
$$
(\ell_1,u_1)=(0.7962,2.7625),\qquad
(\ell_2,u_2)=(2.5204,2.5204).
$$
样本量计算给出需要 **748 名患者**的应答才能达到目标功效。

**为什么 $u_1=2.7625$ 比普通成组序贯的 $2.2414$ 高？** 普通两阶段设计在期中花费 $0.0125$ 时，边界是 $\Phi^{-1}(1-0.0125)=2.2414$。但在富集设计中，期中不仅要“看 Z 是否过大”，还要**先从 $p$ 个亚组中挑出看起来最好的一个**；即使所有 $\theta_i=0$，被挑中的 $S^*$ 的平均 Z 也会偏大。这个“选择溢价”必须由更高的边界补偿。M&T 的 $u_1=2.7625$ 就是补偿后的结果。

**图 28.3** 用模拟展示这个补偿有多大：在 $p=3$、$\ell_1=0.7962$ 的设定下，若仍用 $1.96$ 判拒绝，FWER 约为 $0.099$；用普通成组序贯的 $2.2414$，约为 $0.054$；用 M&T 的 $2.7625$，约为 $0.014$，接近第一阶段的名义花费 $0.0125$。

### 交互演示：图 28.3　选择阈值与 FWER 膨胀

```html
<div class="viz" data-viz>
  <div class="viz-head">
    <p class="viz-title">图 28.3　从 3 个亚组里挑最好的，会把 Ⅰ 类错误抬高多少</p>
    <p class="viz-sub">$p=3$ 个独立亚组，选择阈值 $\ell_1=0.7962$；40 万次模拟，种子 20261105。虚线为无选择的单阶段检验。教学构造，非原书图。</p>
  </div>
  <div class="viz-body">
    <div class="viz-controls">
      <div class="ctl">
        <label for="ch28-u">拒绝边界 <output id="ch28-u-out">2.76</output></label>
        <input type="range" id="ch28-u" min="1.5" max="3.2" step="0.01" value="2.7625">
      </div>
    </div>
    <div id="ch28-fig3"></div>
    <div class="viz-readout prose" id="ch28-read3"></div>
    <div class="viz-legend">
      <span class="item"><span class="swatch" style="background:var(--series-2)"></span>有选择（挑 $S^*$ 后检验）</span>
      <span class="item"><span class="swatch" style="background:var(--series-1)"></span>无选择（单个 $Z$）</span>
      <span class="item"><span class="swatch" style="background:var(--line-strong)"></span>α = 0.025</span>
    </div>
  </div>
</div>
<script>
(function () {
  function init() {
    var host = document.getElementById("ch28-fig3");
    var uIn = document.getElementById("ch28-u");
    var uOut = document.getElementById("ch28-u-out");
    if (!host || !uIn || !window.Sequential || !window.CH28) return;
    var D = window.CH28.threshold, Chart = window.Sequential.Chart;

    function nearest(arr, v) {
      var best = 0, bd = Infinity;
      for (var i = 0; i < arr.length; i++) {
        var d = Math.abs(arr[i] - v);
        if (d < bd) { bd = d; best = i; }
      }
      return best;
    }

    function draw() {
      var panel = host.closest("[data-viz]");
      if (panel) panel.__redraw = draw;
      var u = +uIn.value;
      uOut.textContent = u.toFixed(2);
      var ptsSel = D.u.map(function (x, i) { return [x, D.pSelected[i]]; });
      var ptsOne = D.u.map(function (x, i) { return [x, D.pSingle[i]]; });
      var ymax = Math.max.apply(null, D.pSelected) + 0.015;
      var chart = new Chart(host, {
        height: 340,
        margin: { top: 22, right: 30, bottom: 48, left: 62 },
        xLabel: "拒绝边界 u", yLabel: "P(拒绝)",
        xDomain: [1.5, 3.2], yDomain: [0, ymax],
        xTicks: 6, yTicks: 5,
        xFormat: function (v) { return v.toFixed(1); },
        yFormat: function (v) { return v.toFixed(3); }
      });
      chart.setScales([1.5, 3.2], [0, ymax]).axes();
      chart.hline(0.025, { color: "var(--line-strong)", dash: "5 4" });
      chart.vline(1.96, { color: "var(--ink-3)", dash: "2 3", label: "1.96" });
      chart.vline(2.2414, { color: "var(--ink-3)", dash: "2 3", label: "2.241" });
      chart.vline(2.7625, { color: "var(--series-3)", dash: "4 3", label: "2.763" });
      chart.line(ptsOne, { color: "var(--series-1)", width: 2, dash: "6 4" });
      chart.line(ptsSel, { color: "var(--series-2)", width: 2.4 });
      var idx = nearest(D.u, u);
      chart.dots([[D.u[idx], D.pSelected[idx]]], { color: "var(--series-2)", r: 4 });
      chart.dots([[D.u[idx], D.pSingle[idx]]], { color: "var(--series-1)", r: 4 });

      var ps = D.pSelected[idx], po = D.pSingle[idx];
      var msg;
      if (u < 2.0) msg = "边界接近 1.96：有选择的拒绝率约 " + (ps * 100).toFixed(1) + "%，是名义 2.5% 的近四倍。";
      else if (u < 2.5) msg = "即使用普通成组序贯的 2.241，有选择的拒绝率仍约 " + (ps * 100).toFixed(1) + "%，高于 2.5%。";
      else msg = "到 2.763 附近，有选择的拒绝率约 " + (ps * 100).toFixed(1) + "%，已接近第一阶段的名义花费 1.25%；相对总的 2.5% 则明显偏保守。";
      document.getElementById("ch28-read3").innerHTML =
        "在 u = <strong>" + u.toFixed(2) + "</strong> 处：有选择时 P(拒绝) = <strong>" +
        (ps * 100).toFixed(2) + "%</strong>；无选择时 P(拒绝) = " + (po * 100).toFixed(2) +
        "%。选择把拒绝率放大了约 " + (ps / Math.max(po, 1e-6)).toFixed(1) + " 倍。" + msg +
        " 模拟中至少保留一个亚组的概率为 " + (D.anySelected * 100).toFixed(1) + "%。";
    }
    uIn.addEventListener("input", draw);
    draw();
  }
  (window.__viz = window.__viz || []).push(function () { init(); });
})();
</script>
```

**读图提示**：

- 把滑块拉到 $1.96$：有选择的曲线在 $0.099$ 附近，远高于 $0.025$。这就是“直接对选中的亚组用 1.96”的后果。
- 拉到 $2.241$：仍约 $0.054$，说明普通成组序贯的期中边界也不够，因为它没有为“选择”付费。
- 拉到 $2.763$：约 $0.014$，与第一阶段的名义花费 $0.0125$ 接近；相对总的 $0.025$ 仍偏保守。这条竖线就是 M&T 的 $u_1$，也是设计里写死的拒绝边界。
- 虚线“无选择”在 $2.241$ 处正好是 $0.0125$，这是普通成组序贯的期中花费；两条曲线的差距就是**选择溢价**。

> **注意**：这张图只模拟了“第一次分析时选择 + 用 $S^*$ 的平均 Z 检验”这一层，不是 M&T 完整设计的操作特性（完整设计还有第二次分析、无效边界、15 种结果）。它的作用是解释“为什么边界必须抬高”，不是给出该设计的精确 FWER。图中的 $0.014$ 与名义 $0.0125$ 的差异来自模拟误差与简化的检验统计量。

### 28.5.2 Stallard：嵌套亚人群的进一步设计

Magnusson–Turnbull 的 $S_1,\ldots,S_p$ 是**互不相交**的。Stallard (2023) 考虑另一种常见结构：亚人群由**连续型生物标志物**的阈值定义，因而是**嵌套**的。

**设定**。阈值 $\lambda_1>\lambda_2>\cdots>\lambda_{p-1}$。对 $i=1,\ldots,p-1$，
$$
S_i=\{B\ge\lambda_i\},
$$
而 $S_p$ 是全人群。于是
$$
S_1\subset S_2\subset\cdots\subset S_p.
$$
令 $\theta_i$ 为 $S_i$ 中的平均治疗效应。Stallard 假定单调性
$$
\theta_1\ge\theta_2\ge\cdots\ge\theta_p.
\tag{28.4}
$$
要检验 $H_i:\theta_i\le0$ 对 $\theta_i>0$。由嵌套与单调性，
$$
H_1\Rightarrow H_2\Rightarrow\cdots\Rightarrow H_p.
$$
也就是说，如果最高标志物亚组无效，那么更宽的人群也无效；反过来，如果全人群有效，不能推出最高亚组有效。

**两阶段流程**。阶段 1 后得到 $\hat\theta_i^{(1)}$ 与信息 $\mathcal I_i^{(1)}$，令
$$
Z_i^{(1)}=\hat\theta_i^{(1)}\sqrt{\mathcal I_i^{(1)}}.
$$
Stallard 提出六种选择规则，在第 2 阶段抽取某个 $S_M$。每条规则对每个 $i$ 计算一个统计量 $T_i$，例如：

- 规则 1：$T_i=Z_i^{(1)}$；
- 规则 2：$T_i=\hat\theta_i^{(1)}$；
- 规则 3：$T_i=\hat\theta_i^{(1)}\mathcal I_i^{(1)}$；

然后取
$$
M=\arg\max_{i\in\{1,\ldots,p\}}T_i.
$$
也就是说，阶段 2 只入组“看起来最有效”的那个嵌套亚组。注意：当最高标志物亚组很小时，$\hat\theta_i^{(1)}$ 的方差大，最大的 $\hat\theta_i^{(1)}$ 未必来自 $S_1$；这正是需要用 $T_i$ 的不同形式来平衡“效应大”与“信息多”的原因。

**阶段 1 P 值**。定义
$$
M(i)=\arg\max_{j\in\{i,\ldots,p\}}T_j,
$$
即在“$S_i$ 及更宽的人群”中挑出的最优者。$H_i$ 的阶段 1 P 值为
$$
P_i^{(1)}=\Pr\{Z_{M(i)}^{(1)}\ge z_{m(i)}^{(1)}\}
\quad\text{在 }\theta_i=\cdots=\theta_p=0\text{ 下},
\tag{28.5}
$$
其中 $z_{m(i)}^{(1)}$ 是 $Z_{M(i)}^{(1)}$ 的观测值。对每个 $J\subseteq\{1,\ldots,p\}$，定义
$$
P_J^{(1)}=P_{\min(J)}^{(1)},
\qquad
\min(J)=\min\{i:i\in J\}.
$$
为什么用 $\min(J)$？因为嵌套结构下，$H_J=\bigcap_{j\in J}H_j=H_{\min(J)}$；最宽的那个（指标最小）决定了交集。

**阶段 2**。当 $S_M$ 被选中，令 $P_M^{(2)}$ 为基于阶段 2 在 $S_M$ 中新入组患者检验 $H_M$ 的 P 值。对所有含 $M$ 的 $J$，令
$$
P_J^{(2)}=P_M^{(2)}.
$$
在闭合程序中，要对每个含 $M$ 的 $J$ 检验 $H_J$；所有这些交集在阶段 2 有相同的 P 值，因此整体检验只取决于最大的阶段 1 P 值：
$$
\max_{J:\,M\in J}P_J^{(1)}
=\max_{i\le M}P_i^{(1)}.
$$
这就是唯一需要向后结转的汇总统计量。

**计算 (28.5)**。对规则 1–3，令 $t_{m(i)}$ 为 $T_{M(i)}$ 的观测值，需要计算
$$
\sum_{j=1}^{p}\Pr\{M(i)=j\text{ 且 }Z_j^{(1)}\ge z_{m(i)}^{(1)}\}
=\sum_{j=1}^{p}\Pr\{Z_j^{(1)}\ge z_{m(i)}^{(1)}\text{ 且 }
T_k<t_{m(i)},\,k=i,\ldots,j-1,j+1,\ldots,p\}
\tag{28.6}
$$
在 $\theta_i=\cdots=\theta_p=0$ 下。$\hat\theta_1^{(1)},\ldots,\hat\theta_p^{(1)}$ 基于逐步增大的数据集，具有与成组序贯检验历次分析相同的典范联合分布（第 3 章 (3.2)）。给定 $Z_j^{(1)}=z_j$ 时，其余 $T_k$ 的条件分布是多元正态且具有马尔可夫性，可用第 31 章的数值积分计算。

**有效性**。若假定每个 $\theta_i\ge0$，则 (28.4) 意味着：只要 $H_i$ 为真，$H_{i+1},\ldots,H_p$ 也都为真，从而 $\theta_i=\cdots=\theta_p=0$。于是 (28.5) 的 $P_i^{(1)}$ 是检验 $H_i$ 的有效 P 值。

对选择规则 1 与 2，可以用**耦合论证**证明 $P_i^{(1)}$ 有效，而**不需要** $\theta_i\ge0$：先在 $\theta_i=\cdots=\theta_p=0$ 下生成估计，再对每个 $j$ 把 $\theta_j'$ 加到 $\hat\theta_j^{(1)}$ 上，得到一组满足 $0\ge\theta_i'\ge\cdots\ge\theta_p'$ 的估计；这个变换会使 $Z_{M(i)}^{(1)}$ 减小。规则 3 的耦合论证失效，因为变换后 $M(i)$ 可能改变，$Z_{M(i)}^{(1)}$ 可能增大。Jennison (2023a) 指出：规则 4、5、6 一般不保护 FWER，但若愿意假定所有 $\theta_i\ge0$，它们也能保护。

> **教学补充**：Stallard 的设计与 M&T 的设计经常被混在一起。一个简单的区分是：**M&T 的亚组是“互不相交的拼图”，Stallard 的亚组是“层层套叠的同心圆”**。前者用“保留哪些拼图”来富集，后者用“把阈值降到哪一层”来富集。两者的 P 值构造、选择规则与假设都不同，不能直接互换。

### 28.5.3 贝叶斯层次建模

贝叶斯方法在含多个亚人群的试验中很常见，尤其是 Ⅱ 期肿瘤试验（Thall et al., 2003；Chugh et al., 2009；Berry et al., 2013）。层次模型的吸引力在于：

- 一方面承认各亚人群的应答幅度可能不同；
- 另一方面在先验上相信存在某种共同效应；
- 于是可以在亚人群之间“借用强度”（borrowing strength）。

当治疗对所有亚人群都只有中等有益效应时，借用强度能提高精度；但它也可能**掩盖只出现在某一个亚人群中的强效应**——因为层次模型会把那个亚组的估计向总体均值收缩。

在成组序贯富集设计中，可以在每次期中分析时计算各亚人群效应量的后验分布。若某个亚人群的后验特征量低于阈值，就舍弃该亚人群，把资源转给其余亚人群；若没有亚人群可保留，试验因无效放弃。Jones et al. (2019) 描述了一项用这种设计的试验：吉西他滨与多西他赛联合 ontuxizumab（MORAb-004）治疗转移性软组织肉瘤。

**贝叶斯 vs 频率学**。原书的态度很平衡：

- Ⅱ 期试验的结果主要供企业内部决策，虽然仍要防范假阳性，但**精确控制 FWER 未必紧要**；
- Ⅲ 期试验要面对外部审评，**必须**证明频率学错误率受控；
- 证明一个复杂贝叶斯程序保护频率学错误率可能很困难：往往难以找到使 Ⅰ 类错误最大的参数组合；即使找到，也可能需要大量模拟才能说明 FWER 在广泛情景下受控。

> **作者观点**：原书不反对贝叶斯富集，但强调“**贝叶斯建模不等于自动获得频率学保证**”。如果要在确证性试验中使用，必须额外做频率学校准或模拟；不能因为后验概率好看就跳过 FWER 论证。

### 表 28.4　四种富集设计进路的对照（教学补充）

| 进路 | 选择对象 | 控制方式 | 关键假设 | 主要优势 | 主要局限 |
|---|---|---|---|---|---|
| CTP + 组合检验（Schmidli；JT 2007） | 任意亚组集合，可重叠/嵌套 | 闭合程序 + 加权反正态 | 选择只用阶段 1 数据；规则预先固定 | 极灵活；可处理任意 $I^*$；与第 25 讲框架一致 | 保守；阶段 2 的 P 值需插补；小亚组功效有限 |
| M&T 成组序贯富集 | 互不相交的亚组 | 错误消耗边界 + 选择阈值 | $\theta_i\ge0$；规则严格预先写死 | 可利用多次分析；充分统计量；可提前停止 | 亚组必须不相交；$\theta_i\ge0$ 较强；实施复杂 |
| Stallard 嵌套设计 | 连续标志物的阈值层 | 选择调整的 $P_i^{(1)}$ + 闭合 | 单调性 $\theta_1\ge\cdots\ge\theta_p$（部分规则可放宽） | 适合连续标志物；可利用低阈值患者的信息 | 计算复杂；部分规则需要 $\theta_i\ge0$ |
| 贝叶斯层次 | 亚人群 | 后验阈值 + （可选）频率学校准 | 可交换性/层次先验 | 借用强度；直观；适合 Ⅱ 期 | 频率学 FWER 难以证明；可能掩盖强亚组效应 |

---

## 28.6 富集试验后的推断

检验做完了，故事只讲了一半。期中依据数据选了亚组，最终又说“这个亚组有效”，那么：

- 被选中亚组的治疗效应有多大？
- 置信区间是多少？
- 这个区间是否“信息性”？
- 全人群的效应还能不能估计？

这些问题比检验本身更难，因为**选择本身引入了偏倚**：被选中的亚组，其估计往往偏大。

### 28.6.1 点估计：朴素估计为什么偏大

设期中选中的亚组为 $S$。最朴素的做法是把两阶段数据合并，算一个样本均值差 $\hat\theta_S$。问题在于：$S$ 是“看起来有效”才被选中的；即使真实 $\theta_S=0$，它的估计也倾向于正。这就是**选择偏倚**（selection bias）或“赢家诅咒”（winner’s curse）。

原书引用的几项研究给出了不同但相关的结论：

- **Kimani, Todd & Stallard (2015)**：两阶段设计，研究全人群与一个特定亚人群；富集决定可能把阶段 2 限于该亚人群。他们用 Rao–Blackwell 化导出：
  - 在“发生富集”条件下 $\theta_S$ 的 UMVUE；
  - 在“未富集、继续全人群”条件下 $\theta_S$ 与 $\theta_{S^C}$ 的 UMVUE。
  与基于两阶段样本均值的朴素估计相比，无偏估计的 **MSE 更高**。他们的建议是：富集时用 $\theta_S$ 的无偏估计；继续全人群时用 $\theta_S,\theta_{S^C}$ 的朴素估计。
- **Li, Chen, Li & Beckman (2017)**：富集决定基于中间终点，用两阶段合并数据的简单分析估计继续进入阶段 2 的亚组效应。最坏情形下，偏倚可达真实效应的 **6%–7%**；他们的结论是“除最坏情形外，偏倚通常很小或可忽略”。
- **Chiu, Koenig, Posch & Jaki (2018)**：研究 2 或 3 个亚组的单阶段/两阶段设计，结论更悲观：“偏倚几乎总是为正，导致对真实治疗效应过于乐观；在某些设定下可以忽略，在另一些设定下会很大。难点在于，人们通常不知道自己是否正处于这些极端情形。”
- **Kunzmann, Benner & Kieser (2017)**：比较六种估计量（MLE、两种经验贝叶斯、参数自助法、两种混合估计）。混合方法把 UMCVUE 与条件矩估计（CME）结合，在所考察情景中偏倚降低最稳定；但代价是许多情景下 MSE 更大。
- **Kimani et al. (2018)**：阶段 2 的亚组由生物标志物阈值定义，阈值由阶段 1 数据确定。朴素 MLE 的偏倚相当可观，且可正可负；他们推荐 Robertson, Prevost & Bowden (2016b) 形式的 UMVCUE，但指出消除偏倚会增大 MSE。
- **Di Stefano et al. (2022)**：事件发生时间终点；偏倚校正估计量兼具小偏倚与中等 MSE，MSE 可与朴素估计相当。

> **作者观点**：原书没有给出“唯一正确”的点估计，而是展示了一个**偏倚–方差权衡**：
> - 朴素估计：MSE 小，但有选择偏倚，容易高估；
> - 无偏/UMVUE/UMVCUE：偏倚小，但 MSE 往往更大；
> - 收缩/经验贝叶斯：折中，但依赖模型与先验。
>
> 选择哪一个，取决于你要回答的问题：是“这个亚组到底有没有效”（检验），还是“效应有多大”（估计），还是“下一个患者能获益多少”（决策）。三者对偏倚与方差的容忍度不同。

### 28.6.2 置信区间：为什么会出现 $(0,\infty)$

**Rosenblum (2013)** 考虑：期中选定一个亚人群，之后只在该亚人群入组；试验结束时，要为该亚人群的治疗效应给出 $(1-\alpha)$ 置信区间。他的做法是：

1. 先用被选中亚人群的最终数据算一个标准 $(1-\alpha)$ 区间；
2. 把区间宽度乘以一个放大因子 $c$，以保覆盖；
3. 给出算法，找出在给定决策规则下需要最大 $c$ 的治疗效应组合；
4. 把这个 $c$ 应用于所有试验结果。

这个方法简单、保守，但区间可能很宽。

**非信息性区间**。Kimani et al. (2020) 沿用 Magirr, Jaki, Posch & Klinglmueller (2013) 的方法，为事件发生时间终点的富集试验构造置信区间。他们指出：这些区间可能是**非信息性的**。例如，两阶段设计在阶段 2 研究亚组 $i$ 与 $j$；在 FWER $=\alpha$ 的多重检验中，$H_j:\theta_j\le0$ 被拒绝，但 $H_i:\theta_i\le0$ 未被拒绝。此时 $\theta_j$ 的单侧 $(1-\alpha)$ 上限置信区间可能是
$$
(0,\infty).
$$
这个区间“覆盖”了所有正数，等于什么也没说。

**机制**。非信息性区间的根源是：

1. 先定义一个在 FWER $=\alpha$ 下检验 $H_i:\theta_i\le0$ 的程序；
2. 再“添加”对 $H_j(\tilde\theta_j):\theta_j\le\tilde\theta_j$（$\tilde\theta_j>0$）的检验；
3. 只要原程序本来会拒绝 $H_i$，就继续拒绝。

问题在于：如果原程序把全部错误概率 $\alpha$ 都传给了某组假设，而这组假设一个都没被拒绝，那么就没有剩余的 $\alpha$ 可以传给 $H_j(\tilde\theta_j)$ 的检验。于是，无论 $\hat\theta_j$ 多大，都无法把正数 $\tilde\theta_j$ 排除在区间之外。

用图形化多重检验的语言说：错误概率像水一样在假设之间流动；如果水全被“未拒绝”的假设吸干，下游的 $H_j(\tilde\theta_j)$ 就一滴也分不到。这就是 $(0,\infty)$ 的来源。

**怎么办**：

- **Hayter & Hsu (1994)**：提出避免非信息性区间的方法，但代价是检验 $H_i:\theta_i\le0$ 时损失一部分功效。
- **Brannath & Schmidt (2014)**：加权 Bonferroni 检验，权重连续依赖于参数取值。
- **Schmidt & Brannath (2014)**：借助 Bretz, Maurer et al. (2009) 的图形化表示；每次拒绝一个原假设后，保留一部分显著性水平用于检验非零参数值并构造信息性区间。
- **一般解法**：把 $H_j(\tilde\theta_j):\theta_j\le\tilde\theta_j$（$\tilde\theta_j\in\mathbb R$）**直接纳入初始闭合检验程序的假设集合**。这样，拒绝 $H_j(0)$ 时，必然也拒绝了一批 $H_j(\tilde\theta_j)$，从而给出信息性区间。代价是 $H_i(0)$ 的拒绝数可能减少；但只要发生拒绝，区间就有信息。

> **作者观点**：Brannath & Schmidt 两篇文章的共同主张是：**在多治疗试验中，拒绝一个原假设，只有伴随一个关于治疗效应的信息性置信区间，才有价值**。因此，为了更强的结论，牺牲少量功效（尤其是对次要假设）是可接受的。

### 28.6.3 亚人群治疗效应的信息性置信区间

这一小节给出原书自己的构造，也是本章技术含量最高的部分。为简单起见，只考虑两阶段、两个参数：

- $\theta_S$：预先指定亚人群 $S$ 中的治疗效应；
- $\theta_F$：全人群 $F$ 中的治疗效应；
- $S$ 占全人群的比例为 $\lambda$。

若试验全程继续全人群，要为 $\theta_S$ 与 $\theta_F$ 都给出上限置信区间；若发生富集，只为 $\theta_S$ 给出（此时 $\theta_F$ 不可估，令 $\theta_{L,F}=-\infty$）。记区间为
$$
(\theta_{L,S},\infty),\qquad (\theta_{L,F},\infty).
$$
定义性质为
$$
\Pr_\theta\{\theta_S\in(\theta_{L,S},\infty)\text{ 且 }\theta_F\in(\theta_{L,F},\infty)\}\ge1-\alpha
\quad\text{对所有 }\theta.
\tag{28.7}
$$

**把区间转化为检验**。对每个 $\tilde\theta_S\in\mathbb R$ 与 $\tilde\theta_F\in\mathbb R$，定义
$$
H_S(\tilde\theta_S):\theta_S\le\tilde\theta_S,
\qquad
H_F(\tilde\theta_F):\theta_F\le\tilde\theta_F.
\tag{28.8}
$$
要得到 $\theta_S$ 的下限高于 $\tilde\theta_S$，就要拒绝 $H_S(\tilde\theta_S)$；要得到 $\theta_F$ 的下限高于 $\tilde\theta_F$，就要拒绝 $H_F(\tilde\theta_F)$。这些检验的族错误率要控制在 $\alpha$。

由于 $H_S(\tilde\theta_S)$ 关于 $\tilde\theta_S$ 嵌套，$H_F(\tilde\theta_F)$ 关于 $\tilde\theta_F$ 嵌套，只需考虑三种交集：
$$
H_S(\tilde\theta_S),\qquad
H_F(\tilde\theta_F),\qquad
H_{SF}(\tilde\theta)=H_S(\tilde\theta_S)\cap H_F(\tilde\theta_F).
$$

**阶段 1 的分布与 Z 值**。设
$$
\hat\theta_S^{(1)}\sim N\!\left(\theta_S,\frac{1}{\lambda\mathcal I^{(1)}}\right),\quad
\hat\theta_F^{(1)}\sim N\!\left(\theta_F,\frac{1}{\mathcal I^{(1)}}\right),\quad
\operatorname{Cov}(\hat\theta_S^{(1)},\hat\theta_F^{(1)})=\frac{1}{\mathcal I^{(1)}}.
$$
定义
$$
Z_S^{(1)}(\tilde\theta_S)=(\hat\theta_S^{(1)}-\tilde\theta_S)\sqrt{\lambda\mathcal I^{(1)}},
\qquad
P_S^{(1)}(\tilde\theta_S)=1-\Phi\{Z_S^{(1)}(\tilde\theta_S)\},
$$
$$
Z_F^{(1)}(\tilde\theta_F)=(\hat\theta_F^{(1)}-\tilde\theta_F)\sqrt{\mathcal I^{(1)}},
\qquad
P_F^{(1)}(\tilde\theta_F)=1-\Phi\{Z_F^{(1)}(\tilde\theta_F)\}.
$$

**阶段 2**。若继续全人群，
$$
\hat\theta_S^{(2)}\sim N\!\left(\theta_S,\frac{1}{\lambda\mathcal I^{(2)}}\right),\quad
\hat\theta_F^{(2)}\sim N\!\left(\theta_F,\frac{1}{\mathcal I^{(2)}}\right),\quad
\operatorname{Cov}=\frac{1}{\mathcal I^{(2)}},
$$
并同样定义 $Z_S^{(2)}(\tilde\theta_S)$、$Z_F^{(2)}(\tilde\theta_F)$。

若发生富集，则
$$
\hat\theta_S^{(2)}\sim N\!\left(\theta_S,\frac{1}{\mathcal I^{(2)}}\right),
\qquad
Z_S^{(2)}(\tilde\theta_S)=(\hat\theta_S^{(2)}-\tilde\theta_S)\sqrt{\mathcal I^{(2)}}.
$$
注意富集时阶段 2 的 $S$ 就是全人群，所以方差分母没有 $\lambda$。

**Simes 版本**。在每个阶段内，用 Simes 检验交集 $H_{SF}(\tilde\theta)$：
$$
P_{SF}^{(1)}(\tilde\theta)
=\min\{2\min(P_S^{(1)},P_F^{(1)}),\max(P_S^{(1)},P_F^{(1)})\},
$$
阶段 2 同理。当 $\tilde\theta_F$ 很大时，$P_F^{(1)}\to1$，于是 $P_{SF}^{(1)}\to2P_S^{(1)}$。要拒绝 $H_S(\tilde\theta_S)$，需要对所有 $\tilde\theta_F$ 都拒绝 $H_{SF}$；最坏情形就是 $\tilde\theta_F\to\infty$，于是组合检验要求
$$
w_1\Phi^{-1}\{2(1-\Phi(Z_S^{(1)}(\tilde\theta_S)))\}
+w_2\Phi^{-1}\{2(1-\Phi(Z_S^{(2)}(\tilde\theta_S)))\}
\ge\Phi^{-1}(1-\alpha).
$$
这与 Bonferroni 给出相同的区间；由于 $Z_S$ 与 $Z_F$ 正相关，这是保守的。

**Dunnett 版本**。更有效的方法是用 Dunnett 型检验。对
$$
\max\{Z_S^{(k)}(\tilde\theta_S),Z_F^{(k)}(\tilde\theta_F)\}
$$
定义
$$
P_{SF}^{(k)}(\tilde\theta_S,\tilde\theta_F)
=\Pr_{(\tilde\theta_S,\tilde\theta_F)}\left\{
\max\{Z_S^{(k)},Z_F^{(k)}\}\ge\max\{z_S^{(k)},z_F^{(k)}\}
\right\}.
\tag{28.9}
$$
在 $\theta=(\tilde\theta_S,\tilde\theta_F)$ 下，
$$
Z_S^{(k)}\sim N(0,1),\quad Z_F^{(k)}\sim N(0,1),\quad
\operatorname{Corr}(Z_S^{(k)},Z_F^{(k)})=\sqrt{\lambda}.
$$
定义
$$
P_D(z,\rho)=\Pr\{\max(Z_1,Z_2)\ge z\},
$$
其中 $(Z_1,Z_2)$ 为标准二元正态、相关系数 $\rho$。当 $\tilde\theta_F\to\infty$ 时 $z_F^{(k)}\to-\infty$，于是
$$
\max_{\tilde\theta_F}P_{SF}^{(k)}(\tilde\theta_S,\tilde\theta_F)
=P_D(z_S^{(k)}(\tilde\theta_S),\sqrt{\lambda}).
$$
同理，当 $\tilde\theta_S\to\infty$ 时，
$$
\max_{\tilde\theta_S}P_{SF}^{(k)}(\tilde\theta_S,\tilde\theta_F)
=P_D(z_F^{(k)}(\tilde\theta_F),\sqrt{\lambda}).
$$

**富集时的下限**。富集后 $P_{SF}^{(2)}=P_S^{(2)}$，于是拒绝 $H_S(\tilde\theta_S)$ 的条件为
$$
w_1\Phi^{-1}\{1-P_D(Z_S^{(1)}(\tilde\theta_S),\sqrt{\lambda})\}
+w_2Z_S^{(2)}(\tilde\theta_S)
>\Phi^{-1}(1-\alpha).
$$
因此 $\theta_S$ 的 $(1-\alpha)$ 上限置信区间为 $(\theta_{L,S},\infty)$，其中 $\theta_{L,S}$ 是方程
$$
w_1\Phi^{-1}\{1-P_D(Z_S^{(1)}(\tilde\theta_{L,S}),\sqrt{\lambda})\}
+w_2Z_S^{(2)}(\tilde\theta_{L,S})
=\Phi^{-1}(1-\alpha)
$$
的解。

**未富集时的下限**。若继续全人群，$\theta_S$ 的下限是
$$
w_1\Phi^{-1}\{1-P_D(Z_S^{(1)}(\tilde\theta_{L,S}),\sqrt{\lambda})\}
+w_2\Phi^{-1}\{1-P_D(Z_S^{(2)}(\tilde\theta_{L,S}),\sqrt{\lambda})\}
=\Phi^{-1}(1-\alpha)
$$
的解；$\theta_F$ 的下限把 $Z_S$ 换成 $Z_F$：
$$
w_1\Phi^{-1}\{1-P_D(Z_F^{(1)}(\tilde\theta_{L,F}),\sqrt{\lambda})\}
+w_2\Phi^{-1}\{1-P_D(Z_F^{(2)}(\tilde\theta_{L,F}),\sqrt{\lambda})\}
=\Phi^{-1}(1-\alpha)
$$
的解。

> **条件检查**：这些公式默认 $w_1=w_2=\sqrt{0.5}$、$\alpha=0.025$（单侧 97.5% 上限）。如果报告的是双侧 95% 区间，$\alpha$ 与 $w_k$ 都要相应改变；不要把“97.5% 上限”与“95% 双侧”混用。

**表 28.3 的数据**（印刷页 536）。$S$ 占全人群一半，$\lambda=0.5$。

| 例子 | 阶段 1 | 阶段 2 | 是否富集 |
|---|---|---|---|
| 1 | $\hat\theta_S^{(1)}=1.1,\ \hat\theta_{S^c}^{(1)}=0.5,\ \hat\theta_F^{(1)}=0.8$；$\mathcal I_S^{(1)}=\mathcal I_{S^c}^{(1)}=2.5,\ \mathcal I_F^{(1)}=5.0$ | $\hat\theta_S^{(2)}=0.8,\ \mathcal I_S^{(2)}=5.0$ | 是 |
| 2 | $\hat\theta_S^{(1)}=1.3,\ \hat\theta_{S^c}^{(1)}=0.4,\ \hat\theta_F^{(1)}=0.85$；$\mathcal I_S^{(1)}=\mathcal I_{S^c}^{(1)}=2.5,\ \mathcal I_F^{(1)}=5.0$ | $\hat\theta_S^{(2)}=1.0,\ \hat\theta_{S^c}^{(2)}=0.3,\ \hat\theta_F^{(2)}=0.65$；$\mathcal I_S^{(2)}=\mathcal I_{S^c}^{(2)}=2.5,\ \mathcal I_F^{(2)}=5.0$ | 否 |
| 3 | 同例 2 | $\hat\theta_S^{(2)}=1.0,\ \hat\theta_{S^c}^{(2)}=0.1,\ \hat\theta_F^{(2)}=0.55$ | 否 |
| 4 | 同例 2 | $\hat\theta_S^{(2)}=1.0,\ \hat\theta_{S^c}^{(2)}=-0.3,\ \hat\theta_F^{(2)}=0.35$ | 否 |

**复算结果**（`code/chapter-28.R`，与书中一致）：

| 例子 | 朴素 MLE $\hat\theta_S$ | $\theta_{L,S}$ | 朴素 MLE $\hat\theta_F$ | $\theta_{L,F}$ |
|---|---:|---:|---:|---:|
| 1 | 0.90 | **0.13** | — | — |
| 2 | 1.15 | **0.12** | 0.75 | **0.02** |
| 3 | 1.15 | **0.12** | 0.70 | **−0.03** |
| 4 | 1.15 | **0.12** | 0.60 | **−0.13** |

例 1 的 Dunnett 下限是 $0.1339$（书中 $0.13$）；若用 Simes/Bonferroni，得到 $0.0999$（书中 $0.10$）。这说明 Dunnett 型检验利用了 $S$ 与 $F$ 的相关，确实更有功效。

例 2–4 的 $S$ 数据完全相同，所以 $\theta_{L,S}=0.1209$ 不变；变化的是 $S^c$ 的阶段 2 估计，从而 $F$ 的合并估计与下限变化。例 3 的 $\theta_{L,F}=-0.03$，例 4 的 $-0.13$；两者都不拒绝 $H_F(0)$。

**与 Magirr/Kimani 进路的比较**。如果一开始只对 $H_S(0)$ 与 $H_F(0)$ 做闭合检验，再按 Magirr et al. (2013) 或 Kimani et al. (2020) 添加置信区间，会怎样？

- 例 2：两种方法都拒绝 $H_S(0)$ 与 $H_F(0)$，区间相同。
- 例 3：两种方法都拒绝 $H_S(0)$，$\theta_S$ 区间为 $(0.12,\infty)$；第二种方法也拒绝 $H_F(0)$，但 $\theta_F$ 的上限区间是 $(0,\infty)$，非信息性。
- 例 4：两种方法都拒绝 $H_S(0)$、不拒绝 $H_F(0)$；第一种方法给 $\theta_S$ 的 $(0.12,\infty)$，第二种方法给非信息性区间。

这与 Magirr et al. 的论断一致：

> “这些下置信限只有在检验第二阶段所考虑的所有假设都被拒绝时才有信息性，即便如此也可能并不充分。”

以及：

> “此外，若认为信息性下置信限比尽可能多地拒绝单个原假设更重要，那么使用 Posch et al. (2005) 的区间而非套用闭合检验程序，才是合理的选择。”

**结论**：

1. 信息性置信区间不是“事后补一个区间”，而是**从一开始就把参数化的假设 $H_j(\tilde\theta_j)$ 纳入检验家族**。
2. 代价是拒绝数可能减少；收益是每次拒绝都伴随一个有意义的区间。
3. Dunnett 型构造比 Simes/Bonferroni 更有效，因为它利用了 $S$ 与 $F$ 的相关。
4. 富集时 $\theta_F$ 不可估，只能给 $\theta_S$；报告时必须说清楚“全人群效应未被估计”，而不是给一个 $(0,\infty)$ 了事。

### 交互演示：图 28.4　置信下限是组合统计量穿过临界值的位置

```html
<div class="viz" data-viz>
  <div class="viz-head">
    <p class="viz-title">图 28.4　把 $\theta$ 从下限往上推，组合统计量会掉到临界值以下</p>
    <p class="viz-sub">数据为原书表 28.3（印刷页 536）。曲线为 $L(\tilde\theta)=w_1\Phi^{-1}\{1-P_D(Z^{(1)},\sqrt{\lambda})\}+w_2\Phi^{-1}\{1-P_D(Z^{(2)},\sqrt{\lambda})\}$；与 $1.96$ 的交点就是 97.5% 上限置信下限。原书数据。</p>
  </div>
  <div class="viz-body">
    <div class="viz-controls">
      <div class="ctl">
        <label for="ch28-ex">例子</label>
        <select id="ch28-ex">
          <option value="1" selected>例 1（富集）</option>
          <option value="2">例 2（不富集）</option>
          <option value="3">例 3（不富集）</option>
          <option value="4">例 4（不富集）</option>
        </select>
      </div>
      <div class="ctl">
        <label for="ch28-theta">候选下限 $\tilde\theta$ <output id="ch28-theta-out">0.13</output></label>
        <input type="range" id="ch28-theta" min="-0.35" max="1.6" step="0.005" value="0.13">
      </div>
    </div>
    <div id="ch28-fig4"></div>
    <div class="viz-readout prose" id="ch28-read4"></div>
    <div class="viz-legend">
      <span class="item"><span class="swatch" style="background:var(--series-2)"></span>亚组 $S$ 的 $L_S$</span>
      <span class="item"><span class="swatch" style="background:var(--series-1)"></span>全人群 $F$ 的 $L_F$</span>
      <span class="item"><span class="swatch" style="background:var(--line-strong)"></span>临界值 $1.96$</span>
    </div>
  </div>
</div>
<script>
(function () {
  function init() {
    var host = document.getElementById("ch28-fig4");
    var exSel = document.getElementById("ch28-ex");
    var thIn = document.getElementById("ch28-theta");
    var thOut = document.getElementById("ch28-theta-out");
    if (!host || !exSel || !thIn || !window.Sequential || !window.CH28) return;
    var D = window.CH28.ci, Chart = window.Sequential.Chart;

    function interp(xs, ys, x) {
      if (x <= xs[0]) return ys[0];
      if (x >= xs[xs.length - 1]) return ys[ys.length - 1];
      var lo = 0, hi = xs.length - 1;
      while (hi - lo > 1) {
        var mid = (lo + hi) >> 1;
        if (xs[mid] <= x) lo = mid; else hi = mid;
      }
      var f = (x - xs[lo]) / (xs[hi] - xs[lo]);
      return ys[lo] + f * (ys[hi] - ys[lo]);
    }

    function draw() {
      var panel = host.closest("[data-viz]");
      if (panel) panel.__redraw = draw;
      var ex = +exSel.value;
      var theta = +thIn.value;
      thOut.textContent = theta.toFixed(3);
      var idx = ex - 1;
      var sKey = ex === 1 ? "ex1S" : "ex2S";
      var fKey = ex === 2 ? "ex2F" : (ex === 3 ? "ex3F" : (ex === 4 ? "ex4F" : null));
      var ptsS = D.theta.map(function (x, i) { return [x, D[sKey][i]]; });
      var ptsF = fKey ? D.theta.map(function (x, i) { return [x, D[fKey][i]]; }) : null;
      var chart = new Chart(host, {
        height: 360,
        margin: { top: 22, right: 30, bottom: 50, left: 64 },
        xLabel: "候选下限 θ̃", yLabel: "组合统计量 L(θ̃)",
        xDomain: [-0.35, 1.6], yDomain: [-4, 3.6],
        xTicks: 6, yTicks: 6,
        xFormat: function (v) { return v.toFixed(1); },
        yFormat: function (v) { return v.toFixed(1); }
      });
      chart.setScales([-0.35, 1.6], [-4, 3.6]).axes();
      chart.hline(1.96, { color: "var(--line-strong)", dash: "5 4" });
      chart.vline(D.lowerS[idx], { color: "var(--series-2)", dash: "3 3" });
      if (fKey) chart.vline(D.lowerF[idx], { color: "var(--series-1)", dash: "3 3" });
      chart.line(ptsS, { color: "var(--series-2)", width: 2.4 });
      if (ptsF) chart.line(ptsF, { color: "var(--series-1)", width: 2.4, dash: "7 4" });

      var lS = interp(D.theta, D[sKey], theta);
      var lF = fKey ? interp(D.theta, D[fKey], theta) : null;
      chart.dots([[theta, lS]], { color: "var(--series-2)", r: 4.5 });
      if (fKey) chart.dots([[theta, lF]], { color: "var(--series-1)", r: 4.5 });

      var passS = lS >= 1.96;
      var msg = "例 " + ex + "：在 θ̃ = <strong>" + theta.toFixed(3) + "</strong> 处，L_S = <strong>" +
        lS.toFixed(3) + "</strong>" + (passS ? " ≥ 1.96，拒绝 H_S(θ̃)，θ̃ 可以被排除在区间之外。" :
        " < 1.96，不能拒绝 H_S(θ̃)，θ̃ 仍可能在区间内。");
      if (fKey) {
        msg += " L_F = " + lF.toFixed(3) + (lF >= 1.96 ? "（可排除 θ̃_F）。" : "（不能排除 θ̃_F）。");
      } else {
        msg += " 富集时 θ_F 不可估，只报告 θ_S。";
      }
      msg += " 下限：θ_L,S = " + D.lowerS[idx].toFixed(3) +
        (fKey ? "，θ_L,F = " + D.lowerF[idx].toFixed(3) : "") + "。";
      document.getElementById("ch28-read4").innerHTML = msg;
    }
    exSel.addEventListener("change", function () {
      var ex = +exSel.value;
      thIn.value = D.lowerS[ex - 1].toFixed(3);
      draw();
    });
    thIn.addEventListener("input", draw);
    draw();
  }
  (window.__viz = window.__viz || []).push(function () { init(); });
})();
</script>
```

**读图提示**：

- 例 1：只有 $S$ 曲线；它穿过 $1.96$ 的位置约在 $0.134$。把滑块推到 $0.10$，$L_S$ 明显高于 $1.96$；推到 $0.20$，明显低于。
- 例 2：$S$ 与 $F$ 两条曲线；$S$ 的穿越点在 $0.121$，$F$ 在 $0.022$。这就是“全人群的下限更低”——因为 $F$ 的效应估计更小、信息虽多但被 $S^c$ 的低值拉低。
- 例 3/4：$S$ 曲线不变（$S$ 的数据相同），$F$ 曲线随 $S^c$ 的阶段 2 估计下降而整体下移；穿越点从 $0.022$ 降到 $-0.028$、$-0.128$。
- 曲线是单调下降的：$\tilde\theta$ 越高，越难拒绝 $H(\tilde\theta)$，所以组合统计量越小。下限就是它与 $1.96$ 的交点。

---

## 28.7 监管机构怎么看富集试验

### 28.7.1 FDA 富集策略指南（2019b）

FDA 的《临床试验富集策略》指南（FDA, 2019b）把富集定义为“旨在提高药物开发效率并支持精准医学的策略，即根据临床实验室、基因组学与蛋白质组学因素，为将从中获益的患者量身定制治疗”。

指南第 II 部分的核心关切是**可推广性与适用性**：

> “使用富集策略的主要关切在于研究结果的可推广性与适用性。在考虑使用富集设计时，申办方应考虑……该药物是否可能对更广泛的人群有用。”

第 VI B 节进一步说：

> “对于旨在提供主要效果支持的大多数试验，FDA 鼓励纳入部分预测性标志物阴性患者，除非早期研究已证实标志物阴性患者无应答，或强有力的机制学理由表明他们不会应答。”

第 VII A 节则明确：

> “因此总体而言，FDA 的监管标准并不阻止该机构批准那些效果主要甚至仅在富集人群中得到证实的药物，且 FDA 将力求确保标签如实表述，不夸大应答的可能性、应答的幅度或富集因子的预测性。”

这三段话合起来，传达的是一个平衡立场：

- **不禁止**只在小亚组中证明有效的药物；
- 但**要求标签诚实**：不能把亚组效应说成全人群效应；
- **鼓励**在可行时纳入标志物阴性患者，以评估可推广性。

### 28.7.2 自适应富集的监管要求

指南第 VI D 节直接涉及自适应富集：

> “此类改变应当前瞻性规划，且通常需要适当的 Ⅰ 类错误率控制，以兼顾对累积数据的期中非盲分析以及对多个亚组的分析。”

并举例：

> “在一项同时纳入标志物阳性与阴性患者、且主要终点为标志物阳性组中效果的试验里，预先计划的期中查看可能揭示……标志物阴性人群的应答远低于标志物阳性组。只要事先规划了自适应富集策略并在统计分析中予以恰当处理，便可减少乃至完全停止标志物阴性患者的继续入组。”

第 VI B 节还建议：

> “鉴于使用富集设计的试验在解读上可能颇为复杂，使用此类设计的计划应在开发早期与 FDA 讨论。”

FDA 关于自适应设计的指南（FDA, 2019a, V C 节）也提到富集：

> “试验可从总试验人群中入组受试者直至期中分析，届时依据预先设定的准则决定是继续在总体人群中入组，还是将后续入组限定于目标亚群体。”

并推荐“以预计划的方式合并不同阶段的检验统计量或 P 值，同时使用合适的多重检验程序”，这正是 §28.2 的 CTP + 组合检验框架。

### 28.7.3 全人群结论的“偷渡”

§28.3 的两亚组设计有一个微妙性质：可以拒绝 $H_3:\theta_3\le0$，并主要依据 $S_1$ 中观察到的结局，得出“全人群有正治疗效应”的结论。事实上，即使 $\theta_2$ 的总体估计为负，仍可能拒绝 $H_3$——因为 $\theta_3=\lambda\theta_1+(1-\lambda)\theta_2$，只要 $\theta_1$ 足够大、$\lambda$ 足够大，$\theta_3$ 仍可为正。

这在监管上是一个风险：**全人群的阳性结论可能主要由一个亚组驱动**。Ondra et al. (2019) 的处理是：在检验程序中加入要求，只有在**每个亚组**都观察到足够正的 Z 统计量，才可断定全人群存在治疗效应。这样更保守，但也更符合“全人群获益”的标签含义。

即便监管批准仅限于目标亚组，仍可能有**超说明书使用**（off-label use）在互补亚组中发生。因此，标签的措辞与上市后的风险管理同样重要。

### 28.7.4 连续标志物的阈值

§28.5 的嵌套设计把亚组定义为“标志物高于某个阈值”。当治疗效应随标志物值连续变化时，即使最低标志物患者的效应很小甚至为零，也可能在所选亚组中显示“总体有效”。FDA 2019 年指南 V C 节指出：

> “若认为会修饰治疗效应的基线特征并非二元性质，则用于界定亚群体的任何阈值都应得到恰当的论证。”

这句话在现实中很有分量。2024 年 9 月，FDA 肿瘤药物咨询委员会在评估 PD-L1 抑制剂（如帕博利珠单抗）治疗胃癌的证据后，建议将此类治疗限定于 PD-L1 表达综合阳性评分（CPS）**大于 1** 的受试者。这个例子说明：**阈值不是纯统计选择，而是获益–风险、可推广性与监管判断的综合结果。**

> **作者观点**：原书对监管立场的转述是“描述性”的，不是“规范性”的。它没有说 FDA 的要求一定对或一定错，而是展示：富集设计的统计有效性只是第一步；标签、可推广性、超说明书使用与阈值论证，才是决定一个富集试验能否真正改变临床实践的因素。

---

## 28.8 参考文献与注释

### 28.8.1 富集设计的历史

“富集”不是一个新概念。Temple (1994) 描述了在研究的预备阶段提高潜在应答者比例、或剔除已见安慰剂应答者的设计，从而增强研究人群中的治疗效应。Follmann (1997) 受高血压预防与治疗研究经验的启发，提出了一种自适应富集设计。

### 28.8.2 无缝 Ⅱ/Ⅲ 期与生存终点

Brannath et al. (2009) 沿用 Schmidli et al. (2006) 的进路，用闭合程序与组合检验构造了可作自适应富集的无缝 Ⅱ/Ⅲ 期设计。该研究的终点是生存终点，用分层对数秩检验分析；富集决定由基于预测概率的贝叶斯决策规则作出。Mehta et al. (2009, p. 603) 用同样的工具，构造了带样本量重新估计与自适应富集的成组序贯设计。

### 28.8.3 卒中与嵌套亚组

Lai, Lavori & Liao (2014) 给出了一项卒中血管内治疗试验的计划：六个嵌套亚组，可在两次期中分析时将入组限制于某个亚组。Lai, Lavori & Tsang (2019) 描述了这些方法在 DEFUSE 3 试验中的应用。

### 28.8.4 优化与推广

- Götte, Donica & Mordenti (2015)：在特定类别的富集决策规则内优化。
- Sugitani, Posch, Bretz & Koenig (2018)：推广 Spiessens & Debois (2010) 的嵌套假设检验方法，并与多种组合检验结合。
- Stallard et al. (2014)、Ondra et al. (2016)：综述多种方法，给出更多文献。

### 28.8.5 操作层面的问题

Turnbull (2017) 提供了大量例子，说明自适应设计的复杂性如何造成物流问题。富集设计的一个特殊问题是：**需要确定每位患者属于哪个亚组，而这一过程可能延误。**

Turnbull 报告了一项肿瘤学富集试验：五种组织学亚型中任一类型的患者入组，都可因有效性或无效而提前停止。然而，由于入组快于预期、沟通慢于预期，在数据监查委员会第一次会议召开之前，入组实际上已经全部完成。这个例子说明：**再精巧的统计设计，如果操作上跟不上入组速度，也无法实现期中调整。**

### 28.8.6 自适应标签与自适应签名

本章关注的是“生物标志物预先定义”的前瞻性试验。确证性试验通常如此，但有时需要更灵活的进路：

- **Freidlin & Simon (2005)**：肿瘤类型异质，只有一部分患者可能从靶向药获益。他们提出“自适应标签设计”（adaptive signature design）：阶段 1 找出最可能获益的患者子集，阶段 2 只用其中随机化的患者检验该子集的治疗效应。
- **Simon & Simon (2013)**：二元结局；先开发一个分类器，判别在新治疗下正应答概率高于对照的患者，然后把入组限制于此类患者；结束时基于“新治疗应答数 + 对照无应答数”做精确检验。
- **Simon & Simon (2018)**：用贝叶斯方法对正应答概率建模以作出入组决定，同时保留频率学检验。

这些方法与本章的富集设计共享同一个思想：**用早期数据决定“对谁做试验”，但最终检验仍要控制错误率。** 区别在于：本章要求亚组预先定义；自适应标签/签名允许在试验内部“学习”亚组，因此需要更复杂的验证与错误率论证。

---

## 本讲小结

1. **富集设计的核心**：预先定义亚人群，期中依据阶段 1 数据选择 $I^*$，阶段 2 只在 $\Omega^*=\cup_{i\in I^*}\Omega_i$ 中入组。
2. **两重多重性**：阶段之间用组合检验，亚人群之间用闭合程序；选择规则必须预先写死。
3. **表 28.2 的教训**：$H_3$ 的阶段 1 P 值虽小，但含它的 $H_{123}=0.035$ 挡住拒绝；只有 $H_4$ 的所有超集都过关。
4. **自适应不一定更优**：Burnett–Jennison、Ballarini、Rosenblum 的研究都显示，公平优化后 AE 的增益有限；AE 的价值更多在选择性、可接受性与“看到不利再收缩”的期权。
5. **中间终点的陷阱**：按分析时点切数据会让同一批患者的短期应答影响其长期数据的去留；正确做法是按入组队列切，并对队列 1 固定随访时长。
6. **多亚组方法**：M&T 的成组序贯富集（互不相交，$\theta_i\ge0$）；Stallard 的嵌套设计（连续标志物，单调性）；贝叶斯层次（借用强度，但 FWER 需额外论证）。
7. **推断**：朴素 MLE 有选择偏倚；无偏/UMVCUE 降低偏倚但增大 MSE；置信区间可能非信息性；把 $H_j(\tilde\theta_j)$ 纳入初始 CTP 可以得到信息性区间。
8. **监管**：FDA 不禁止富集，但要求可推广性、诚实标签、预先规划与 Ⅰ 类错误控制；连续标志物的阈值需要论证。

---

## 案例

### 案例 28.1　表 28.2 的完整闭合检验

**问题**：用表 28.1 的数据，验证为什么只有 $H_4$ 被拒绝，并计算 $H_2,H_3,H_4$ 的校正后组合 P 值。

**解**：

1. **列出所有含 $i$ 的交集**。对 $H_2$，含 2 的交集是 $\{2\},\{1,2\},\{2,3\},\{2,4\},\{1,2,3\},\{1,2,4\},\{2,3,4\},\{1,2,3,4\}$；对 $H_3$、$H_4$ 同理。
2. **算每个交集的 Simes P**。例如 $H_{1,2,3}$ 的阶段 1 P 值：排序 $0.03,0.10,0.20$，Simes 为 $\min(0.09,0.15,0.20)=0.09$；阶段 2 对 $\{2,3\}$ 排序 $0.08,0.11$，Simes 为 $\min(0.16,0.11)=0.11$。
3. **组合**。$Z=0.707\times\Phi^{-1}(0.91)+0.707\times\Phi^{-1}(0.89)=0.707\times1.341+0.707\times1.227=1.815$；$P=1-\Phi(1.815)=0.035$。
4. **闭合判断**：
   - $H_4$：所有含 4 的交集 P 都小于 $0.025$（最大的是 $H_{1,2,4}=H_{1,2,3,4}=0.0203$），拒绝。
   - $H_2$：$H_{1,2}=0.0718>0.025$，不拒绝。
   - $H_3$：$H_{1,2,3}=0.0347>0.025$，不拒绝。
5. **校正后 P**：$\tilde P_2=\max\{0.038,0.072,0.025,0.014,0.035,0.020,0.016,0.020\}=0.0718$；$\tilde P_3=\max\{0.010,0.018,0.025,0.008,0.035,0.011,0.016,0.020\}=0.0347$；$\tilde P_4=\max\{0.004,0.008,0.014,0.008,0.020,0.011,0.016,0.020\}=0.0203$。

**结论**：$H_4$ 被拒绝；$H_2,H_3$ 不拒绝。$H_3$ 的“落选”不是因为它自己的 P 值大，而是因为 $H_{1,2,3}$ 的组合 P 值 $0.035$ 略高于 $0.025$。这就是闭合程序的“木桶效应”：**最弱的那块板决定能不能装水**。

### 案例 28.2　选择阈值与 FWER：模拟复算

**问题**：设 $p=3$ 个互不相交、样本量相等的亚组，所有 $\theta_i=0$。阶段 1 的选择规则是“保留 $Z_i\ge0.7962$ 的亚组”，阶段 2 只入组保留者；用 $Z_{S^*}=\sum_{i\in S^*}Z_i/\sqrt{|S^*|}$ 检验。求：

1. 至少保留一个亚组的概率；
2. 若用 $1.96$、$2.2414$、$2.5204$、$2.7625$ 判拒绝，FWER 分别是多少；
3. 解释为什么 $2.7625$ 是 M&T 的期中上边界。

**解**（`code/chapter-28.R`，种子 20261105，$B=400{,}000$）：

1. $\Pr(Z_i\ge0.7962)=1-\Phi(0.7962)=0.2129$；三个独立，至少一个的概率为 $1-(1-0.2129)^3=0.5123$。模拟值 $0.512295$。
2. 模拟的拒绝概率：
   - $u=1.96$：$0.0993$；
   - $u=2.2414$：$0.0540$；
   - $u=2.5204$：$0.0272$；
   - $u=2.7625$：$0.0139$。
3. 因为选择本身会让被选中的 $S^*$ 的平均 Z 偏大。普通成组序贯在期中花 $0.0125$ 时用 $2.2414$，但它假设“只有一个预先指定的 Z”；这里有 $2^3-1=7$ 个非空子集可能被选中，必须把边界抬高到 $2.7625$，才能把 FWER 拉回 $0.0125$ 附近。模拟的 $0.0139$ 与名义值的差异来自模拟误差与简化的检验统计量；精确边界由 M&T 的多元正态积分给出。

**注意**：这是**教学构造**，不是 M&T 完整设计的操作特性；它只演示“选择溢价”这一层。

### 案例 28.3　表 28.3 的置信下限

**问题**：对例 2、3、4，解释为什么 $\theta_{L,S}$ 都是 $0.12$，而 $\theta_{L,F}$ 从 $0.02$ 降到 $-0.03$、$-0.13$。

**解**：

- 三个例子的阶段 1 数据完全相同：$\hat\theta_S^{(1)}=1.3$、$\hat\theta_{S^c}^{(1)}=0.4$、$\hat\theta_F^{(1)}=0.85$，信息量也都是 $2.5,2.5,5.0$。
- 阶段 2 的 $S$ 数据也相同：$\hat\theta_S^{(2)}=1.0$、$\mathcal I_S^{(2)}=2.5$。因此 $S$ 的两阶段组合统计量完全一样，$\theta_{L,S}=0.1209$ 不变。
- 变化的是 $S^c$ 的阶段 2 估计：例 2 为 $0.3$，例 3 为 $0.1$，例 4 为 $-0.3$。于是 $F$ 的阶段 2 估计 $\hat\theta_F^{(2)}=(\hat\theta_S^{(2)}+\hat\theta_{S^c}^{(2)})/2$ 分别为 $0.65,0.55,0.35$；合并估计 $\hat\theta_F=(0.85\times5+\hat\theta_F^{(2)}\times5)/10$ 分别为 $0.75,0.70,0.60$。
- $F$ 的组合统计量随 $\hat\theta_F$ 下降而整体下移，穿过 $1.96$ 的位置从 $0.022$ 降到 $-0.028$、$-0.128$。所以 $\theta_{L,F}$ 从 $0.02$ 降到 $-0.03$、$-0.13$。
- 例 3/4 的 $\theta_{L,F}<0$，说明闭合程序不拒绝 $H_F(0)$；但区间仍然给出“$\theta_F$ 不太可能高于 $-0.03$ 或 $-0.13$”的信息，这比 $(0,\infty)$ 有用。

### 案例 28.4　FF、FS 还是 AE？

**问题**：某公司有一个生物标志物阳性亚组 $S_1$，占全人群 $40\%$。机制上预期 $\theta_1$ 较大（约 $0.5$），但 $S_2$ 的效应不确定（可能 $0.1$，也可能 $0$）。公司希望：

- 若 $S_2$ 也有效，拿到全人群标签；
- 若 $S_2$ 无效，至少拿到 $S_1$ 标签；
- 不愿为全人群标签付出过大样本量。

应该选 FF、FS 还是 AE？

**解**（教学构造，不是 Burnett–Jennison 的数值）：

1. **FS**：只做 $S_1$，样本量最省、功效最高；但放弃全人群标签。如果公司确定 $S_2$ 无效，这是最优。
2. **FF**：全人群入组，$\lambda=0.4$，全人群效应 $\theta_3=0.4\times0.5+0.6\times0.1=0.26$（若 $\theta_2=0.1$），或 $0.20$（若 $\theta_2=0$）。FF 能拿全人群标签，但若 $\theta_2=0$，功效会被稀释；样本量与 AE 相同。
3. **AE**：先全人群入组，期中若 $S_2$ 信号弱就富集到 $S_1$。它保留了“拿全人群标签”的机会，又在 $S_2$ 无效时把样本转给 $S_1$；代价是两阶段的多重性调整与可能的选择偏倚。

**决策**：

- 若 $S_2$ 有效的先验概率较高（例如 $>0.5$），且全人群标签的商业价值大，选 **FF**；
- 若 $S_2$ 有效的先验概率很低，且公司只想要 $S_1$ 标签，选 **FS**；
- 若两者都不确定，且公司愿意为“看到 $S_2$ 不利再收缩”的期权付出一些效率，选 **AE**。

这个案例的结论与 Burnett–Jennison 一致：**AE 的合理性来自不确定性，而不是来自“自适应一定更高效”**。如果先验已经很确定，FF 或 FS 往往更简单、更有效。

---

## 练习

<div class="exercise">
<div class="ex-num">练习 28.1　$\Omega^*$ 的定义</div>
<p>写出 $\Omega^*$ 的定义，并举例说明它可能不是原来的任何一个 $\Omega_i$。</p>
<details><summary>展开答案</summary>
<div><p>$\Omega^*=\bigcup_{i\in I^*}\Omega_i$。例如 $\Omega_1$ 是全人群，$\Omega_2$ 是男性，$\Omega_3$ 是 50 岁以上，$\Omega_4$ 是吸烟者；若 $I^*=\{2,4\}$，则 $\Omega^*$ 是“男性或吸烟者”的并集，既不是 $\Omega_1$，也不是 $\Omega_2,\Omega_3,\Omega_4$ 中的任何一个。并集可以重叠，因此 $\Omega^*$ 的患者数不是各亚组人数之和。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 28.2　Simes 手算</div>
<p>对 $P=(0.20,0.10,0.03,0.03)$ 计算 Simes P 值。</p>
<details><summary>展开答案</summary>
<div><p>排序：$0.03,0.03,0.10,0.20$。$m=4$：$4\times0.03=0.12$，$4\times0.03/2=0.06$，$4\times0.10/3=0.133$，$0.20$。最小值为 $0.06$。所以 $P_J^{(1)}=0.06$，与表 28.2 的 $H_{1234}$ 行一致。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 28.3　阶段 2 的插补</div>
<p>对 $J=\{1,3\}$，$I^*=\{2,3,4\}$，写出 $P_J^{(2)}$，并解释为什么。</p>
<details><summary>展开答案</summary>
<div><p>$J\cap I^*=\{3\}$，所以 $P_J^{(2)}=P_3^{(2)}=0.08$。因为 1 被舍弃，阶段 2 没有 $P_1^{(2)}$；交集 $H_{1,3}$ 只能用仍在组内的 $H_3$ 代表。数学上 $H_{1,3}\subseteq H_3$，用 $H_3$ 的 P 值是有效的（偏保守）。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 28.4　组合 Z 手算</div>
<p>验证 $H_{1,2}$ 的组合 $Z=1.462$。</p>
<details><summary>展开答案</summary>
<div><p>$P_{12}^{(1)}=0.20$，$P_{12}^{(2)}=0.11$。$Z=0.707\times\Phi^{-1}(0.80)+0.707\times\Phi^{-1}(0.89)=0.707\times0.8416+0.707\times1.2265=0.595+0.867=1.462$。$P=1-\Phi(1.462)=0.0718$。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 28.5　为什么 $H_3$ 不拒绝</div>
<p>$H_3$ 的阶段 1 P 值是 $0.03$，比 $H_2$ 的 $0.10$ 小，为什么最终只有 $H_4$ 被拒绝？</p>
<details><summary>展开答案</summary>
<div><p>闭合程序要求所有含 3 的交集都拒绝。含 3 的交集中，$H_{1,2,3}$ 的组合 P 值为 $0.035>0.025$，所以 $H_3$ 不能拒绝。$H_3$ 自己的 P 值小，但 $H_{1,2,3}$ 被 $H_{1,2}$ 的高 P 值（$0.20$ 的阶段 1 Simes）拖累。$H_4$ 的所有超集都过关，所以只有 $H_4$ 被拒绝。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 28.6　校正后 P 值</div>
<p>写出校正后组合 P 值的定义，并解释为什么 $\tilde P_j\le\alpha$ 等价于 $H_j$ 被拒绝。</p>
<details><summary>展开答案</summary>
<div><p>$\tilde P_j=\max_{J:j\in J}C_J$。闭合程序拒绝 $H_j$ 当且仅当所有含 $j$ 的 $C_J\le\alpha$，即最大值 $\le\alpha$。所以 $\tilde P_j\le\alpha$ 与拒绝等价。这里的“所有含 $j$ 的交集”包括单元素 $\{j\}$；若 $\{j\}$ 本身不拒绝，$\tilde P_j$ 也不会小于 $\alpha$。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 28.7　两重多重性</div>
<p>富集设计的 FWER 面临哪两重多重性？CTP + 组合检验分别怎么处理？</p>
<details><summary>展开答案</summary>
<div><p>两重是：阶段之间（期中看了数据再定阶段 2）与亚人群之间（同时检验多个 $H_i$）。组合检验把每个交集假设的各阶段 P 值按预先固定的权重合并，处理阶段之间的多重性；闭合程序要求拒绝 $H_j$ 前所有含 $j$ 的交集都被拒绝，处理亚人群之间的多重性。选择规则本身也必须预先写死，否则组合检验的有效性也会被破坏。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 28.8　AE 为什么不一定更好</div>
<p>Burnett–Jennison 发现自适应富集（AE）往往只比 FF/FS 好一点。用先验方差与期中信息解释原因。</p>
<details><summary>展开答案</summary>
<div><p>先验方差大时，期中数据对 $\theta_1,\theta_2$ 的信息有限，期中时仍有很大不确定性，AE 的决策依据不足；先验方差小时，期中数据对后验分布影响很小，AE 的结果接近单点先验，增益有限。只有当期中数据能显著改变对 $\theta$ 的判断时，AE 才有明显价值；这种情况下增益又受限于选择本身的代价。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 28.9　FF/FS/AE 选择</div>
<p>某亚组占全人群 $20\%$，预期 $\theta_1=0.6$，$\theta_2=0$；公司只想要靶向标签。选哪个设计？若 $\theta_2=0.3$ 且公司想要全人群标签呢？</p>
<details><summary>展开答案</summary>
<div><p>第一种：FS。亚组外预期无效，富集到 $S_1$ 最省样本、功效最高；全人群标签本来就不是目标。第二种：FF 或 AE。若 $\theta_2=0.3$ 较确定，FF 更简单、全人群功效足够；若 $\theta_2$ 仍不确定，AE 保留期中收缩的期权。AE 不是默认选择；先看先验与标签目标。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 28.10　中间终点的偏倚机制</div>
<p>构造一个场景，说明按分析时点切数据为什么会让 Ⅰ 类错误膨胀。</p>
<details><summary>展开答案</summary>
<div><p>设短期终点与长期终点正相关。期中时，短期应答好的患者被保留、随访更久；他们的长期应答也倾向更好。于是阶段 2 的长期 P 值系统性偏小，即使 $\theta=0$ 也容易拒绝。更形式化地，$Z^{(1)}$ 与 $Z^{(2)}$ 不再独立，因为同一批患者的短期与长期贡献相关，且 $\mathcal I^{(2)}$ 依赖短期应答。独立增量 (28.3) 失效，组合检验的 Ⅰ 类错误控制失效。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 28.11　固定随访</div>
<p>为什么“队列 1 的随访时长不能依赖短期应答”？如果违反会怎样？</p>
<details><summary>展开答案</summary>
<div><p>如果短期应答好就随访更久、短期应答差就早停，那么 $P^{(1)}$ 的分布会被选择污染：被纳入长期分析的患者不是随机样本，而是“短期看起来好”的子集。原假设下 $P^{(1)}$ 不再均匀，组合检验的误差率失控。固定随访时长保证了“谁被随访多久”与短期应答无关，从而 $P^{(1)}$ 在原假设下分布正确。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 28.12　M&T 的 $\theta_i\ge0$</div>
<p>Magnusson–Turnbull 为什么假定 $\theta_i\ge0$？如果某个 $\theta_i<0$ 会怎样？</p>
<details><summary>展开答案</summary>
<div><p>$\theta_i\ge0$ 保证“若 $H_i$ 为真，则 $H_{i+1},\ldots,H_p$ 也为真”（在有序情形）或简化选择后的零分布计算。若允许 $\theta_i<0$，被舍弃的亚组可能其实更差，选择规则与边界的零分布推导不再成立，FWER 证明失效。M&T 的证明明确依赖这个假定；违反时不能直接套用其边界。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 28.13　至少保留一个</div>
<p>在 $p=3$、$\ell_1=0.7962$、全局零假设下，求至少保留一个亚组的概率。</p>
<details><summary>展开答案</summary>
<div><p>$\Pr(Z_i\ge0.7962)=1-\Phi(0.7962)=0.2129$。三个独立，$\Pr(\text{至少一个})=1-(1-0.2129)^3=1-0.4877=0.5123$。这与模拟的 $0.512295$ 一致。注意：这是“选择发生”的概率，不是“拒绝”的概率；拒绝还需要 $Z_{S^*}$ 超过 $u_1$。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 28.14　Stallard 的 $P_J^{(1)}$</div>
<p>为什么 Stallard 定义 $P_J^{(1)}=P_{\min(J)}^{(1)}$？为什么整体检验只取决于 $\max_{i\le M}P_i^{(1)}$？</p>
<details><summary>展开答案</summary>
<div><p>因为亚组嵌套，$H_J=\bigcap_{j\in J}H_j=H_{\min(J)}$；最宽的那个（指标最小）决定交集。阶段 2 所有含 $M$ 的交集共享 $P_J^{(2)}=P_M^{(2)}$，所以闭合程序对 $H_M$ 的判定只取决于这些交集里最大的阶段 1 P 值，即 $\max_{J:M\in J}P_J^{(1)}=\max_{i\le M}P_i^{(1)}$。这就是唯一需要结转的汇总统计量。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 28.15　非信息性区间</div>
<p>解释为什么“先只检验 $H_S(0),H_F(0)$，再补置信区间”可能给出 $(0,\infty)$。</p>
<details><summary>展开答案</summary>
<div><p>原程序可能把全部错误概率 $\alpha$ 都传给了某组假设，而这组假设一个都没被拒绝；此时没有剩余的 $\alpha$ 可以传给 $H_j(\tilde\theta_j)$（$\tilde\theta_j>0$）的检验。于是无论 $\hat\theta_j$ 多大，都无法把正数 $\tilde\theta_j$ 排除在区间外，得到 $(0,\infty)$。把 $H_j(\tilde\theta_j)$ 从一开始就纳入 CTP，可以保证拒绝 $H_j(0)$ 时同时拒绝一批正 $\tilde\theta_j$，从而给出信息性区间。</p></div>
</details>
</div>

---

## 英汉术语

| 中文 | English | 说明 |
|---|---|---|
| 富集设计 | enrichment design | 期中把入组集中到更可能获益的亚人群 |
| 全人群 | full population | $\Omega_1$，所有来者 |
| 亚人群 | sub-population | $\Omega_2,\ldots,\Omega_p$，可由标志物/临床特征定义 |
| 元素假设 | elementary hypothesis | $H_i:\theta_i\le0$ |
| 交集假设 | intersection hypothesis | $H_J=\bigcap_{j\in J}H_j$ |
| 族错误率 | family-wise error rate (FWER) | 拒绝至少一个真原假设的概率 |
| 闭合检验程序 | closed testing procedure (CTP) | 拒绝元素假设需拒绝所有含它的交集 |
| 组合检验 | combination test | 合并各阶段 P 值 |
| 加权反正态 | weighted inverse normal | $w_1\Phi^{-1}(1-P_1)+w_2\Phi^{-1}(1-P_2)$ |
| Simes 检验 | Simes test | 正依赖下有效的交集检验 |
| Bonferroni 校正 | Bonferroni correction | 保守的多重检验校正 |
| Dunnett 检验 | Dunnett test | 利用共同对照相关结构的检验 |
| 选择偏倚 | selection bias | 被选中亚组的估计偏大 |
| 赢家诅咒 | winner’s curse | 选择导致的乐观估计 |
| 无缝 Ⅱ/Ⅲ 期 | seamless Phase II/III | 期中选择后继续，无中断 |
| 生物标志物 | biomarker | 用于定义亚人群的基线特征 |
| 预测性标志物 | predictive marker | 预测治疗效应大小的标志物 |
| 中间终点 | intermediate endpoint | 替代或预测主要终点的短期终点 |
| 短期终点 | short-term endpoint | 期中可观测的终点 |
| 长期终点 | long-term endpoint | 最终关注的终点 |
| 独立增量 | independent increments | 得分统计量在不同分析间的独立性 |
| 信息量 | information | $\mathcal I$，估计方差的倒数 |
| 充分统计量 | sufficient statistic | 概括数据中关于参数的全部信息 |
| 错误消耗函数 | error spending function | 控制各次分析累计错误概率 |
| 选择阈值 | selection threshold | $\ell_1$，决定哪些亚组进入阶段 2 |
| 成组序贯富集设计 | group sequential enrichment design | M&T 的设计 |
| 嵌套亚人群 | nested sub-populations | $S_1\subset S_2\subset\cdots\subset S_p$ |
| 单调性 | monotonicity | $\theta_1\ge\cdots\ge\theta_p$ |
| 借用强度 | borrowing strength | 层次模型在亚组间共享信息 |
| 层次模型 | hierarchical model | 带超参数的贝叶斯模型 |
| 一致最小方差无偏估计 | UMVUE | uniformly minimum variance unbiased estimator |
| 最小方差条件无偏估计 | UMVCUE | uniformly minimum variance conditionally unbiased estimator |
| 非信息性置信区间 | non-informative confidence interval | 如 $(0,\infty)$，不提供有用信息 |
| 信息性置信区间 | informative confidence interval | 排除一部分正值的区间 |
| 自适应标签设计 | adaptive signature design | 在试验内学习获益人群 |

---

## 易错点

1. **把“亚组分析”当成“富集设计”**。富集设计要求亚人群**事先定义**、选择规则**预先写死**；事后挑阳性亚组不是富集，是数据挖掘。
2. **以为 $\Omega^*$ 一定是某个 $\Omega_i$**。$\Omega^*$ 可以是多个亚组的并集，甚至是一个新的集合。
3. **对 $J$ 含被舍弃指标时不知道 $P_J^{(2)}$ 怎么填**。规则是 $P_J^{(2)}=P_{J\cap I^*}^{(2)}$，不是填 1，也不是填 0。
4. **把 Simes 当成万能**。Simes 在正依赖下有效，但对嵌套亚人群仍偏保守；它不利用相关结构。
5. **以为闭合程序只检验单元素假设**。闭合程序要检验**所有**交集；只检验单元素会漏掉多重性。
6. **用未调整的 P 值报告被选中亚组**。被选中亚组的朴素 P 值偏小；必须用校正后 P 值或闭合程序。
7. **以为 AE 一定比 FF/FS 好**。Burnett–Jennison、Ballarini、Rosenblum 的结果都表明，公平优化后增益有限。
8. **拿未优化的标准设计去比优化的 AE**。比较设计时要把每一类都调到最好。
9. **按分析时点切中间终点数据**。这会让同一批患者的短期应答影响其长期数据的去留，破坏独立增量。
10. **让队列 1 的随访时长依赖短期应答**。即使按队列切，这也会污染 $P^{(1)}$ 的零分布。
11. **忽略 $\mathcal I^{(2)}$ 依赖短期应答**。信息量不是固定的，选择会改变它；组合检验的有效性要求信息量不依赖于选择。
12. **M&T 中把 $\ell_1$ 当成普通 $\alpha$ 边界**。$\ell_1$ 是选择阈值，不是拒绝阈值；拒绝要用 $u_k$。
13. **M&T 中忽略 $\theta_i\ge0$**。没有这个假定，FWER 证明不成立。
14. **把 Stallard 的 $P_i^{(1)}$ 当成普通 P 值**。它是选择调整后的 P 值，用 $M(i)$ 而不是 $i$。
15. **以为 Stallard 的六条规则都一样有效**。规则 1–2 可在较弱条件下有效；规则 3 的耦合论证失败；规则 4–6 一般需要 $\theta_i\ge0$。
16. **贝叶斯层次模型自动控制 FWER**。不一定；频率学保证需要额外校准或模拟。
17. **用朴素 MLE 报告被选中亚组的效应**。它通常偏大；要考虑 UMVUE/UMVCUE/收缩估计。
18. **把 $(0,\infty)$ 解释为“没有效应”**。它是“没有信息”，不是“效应为零”。
19. **把 97.5% 单侧上限当成 95% 双侧**。$\alpha$ 与 $w_k$ 要匹配；报告时要写清楚。
20. **富集获批就以为有全人群标签**。批准可能仅限于目标亚组；超说明书使用与标签措辞是另一回事。

---

## 原书与译本问题记录

| # | 位置 | 问题 | 处理 |
|---|---|---|---|
| 133 | 译本 `chapter39.html`（印刷页 516–540） | 页首写“原书第 541–565 页”是 PDF 物理页；原书印刷页为 516–540。表 28.1、表 28.3、图 28.1–28.2 与多段公式缺失或只剩零散符号；§28.2.2 标题未译 | 第 28 讲页码一律用印刷页；表 28.1/28.3 与公式按 PDF 印刷页 519、536 重建 |
| 134 | 原书 §28.2.2（印刷页 520） | 讨论校正后 P 值时写“for the test of $H_4$ for sub-population $\Omega_3$”，但 $H_4$ 对应的是 $\Omega_4$（吸烟男性） | 第 28 讲按 $\Omega_4$ 讲解，并在正文标注 |
| 135 | 原书 §28.3（印刷页 521） | 写 $X_1=(\hat\theta_1^{(1)},\hat\theta_1^{(2)})$，但阶段 1 结束时还没有 $\hat\theta_1^{(2)}$；按上下文应为 $X_1=(\hat\theta_1^{(1)},\hat\theta_2^{(1)})$ | 第 28 讲按 $(\hat\theta_1^{(1)},\hat\theta_2^{(1)})$ 讲解 |
| 136 | 原书 §28.6.3（印刷页 534） | Simes 交集 P 值公式写成 $P_{SF}^{(1)}(\theta)=\min[2\min\{P_S^{(1)},P_F^{(1)}\},\max\{P_S^{(1)},P_F^{(1)}\}]$，左边漏了 $\tilde\theta$，右边最后一个花括号不配对 | 第 28 讲补全为 $P_{SF}^{(1)}(\tilde\theta)$ 并配对括号 |

---

## 复现记录

- **环境**：R 4.6.0（2026-11-05），macOS；`jsonlite` 与 `mvtnorm` 已安装，仅用于导出与交叉核对。
- **脚本**：`code/chapter-28.R`，实际运行耗时约 **0.43 秒**（`time Rscript`）。
- **复算内容**：
  - 表 28.2 的 15 个交集：Simes P、组合 Z、组合 P 全部逐行复算；与书中三位小数一致（最大 Z 差 $0.005$，P 差 $0.000$）。
  - 校正后组合 P：$\tilde P_2=0.071815$、$\tilde P_3=0.034736$、$\tilde P_4=0.020307$。
  - 表 28.3 的四个例子：$\theta_{L,S}=0.133852$（例 1）、$0.120915$（例 2–4）；$\theta_{L,F}=0.022335$（例 2）、$-0.027747$（例 3）、$-0.128010$（例 4）。与书中 $0.13,0.12,0.02,-0.03,-0.13$ 一致。
  - 例 1 的 Simes/Bonferroni 对照：$0.099943$（书中 $0.10$）。
  - $P_D$ 与 `mvtnorm::pmvnorm` 交叉核对：$z=1.534$ 时两者均为 $0.0987129138$。
  - 图 28.3 的模拟：$B=400{,}000$，种子 20261105；$P(\text{至少保留一个})=0.512295$；$u=1.96$ 时 $0.099255$，$u=2.2414$ 时 $0.054038$，$u=2.7625$ 时 $0.013890$。
- **导出**：`data/ch28-table282.csv`、`data/ch28-ci.csv`、`data/ch28-threshold.csv`、`assets/ch28-data.js`。
- **未复现**：
  - Burnett–Jennison (2021)、Ondra et al. (2019)、Ballarini et al. (2021)、Rosenblum et al. (2020) 的优化与模拟未重跑；本讲只转述其结论。
  - M&T 完整设计的 15 种结果与 748 例样本量未逐情景复算；图 28.3 只是选择溢价的简化模拟。
  - Stallard 的六条规则与 (28.6) 的数值积分未实现。
  - 贝叶斯层次模型、UMVUE/UMVCUE 的具体计算未实现；本讲只转述文献结论。
  - 真实试验（如 Jones et al. 2019 的软组织肉瘤试验）未做数据级复算。

---

## 复习清单

- [ ] 我能写出 $\Omega^*$ 的定义，并解释它为什么可能不是原来的某个 $\Omega_i$。
- [ ] 我能写出元素假设、交集假设与 FWER 的定义。
- [ ] 我能解释富集设计中的两重多重性，以及 CTP + 组合检验分别处理哪一重。
- [ ] 我能对任意 $J$ 计算阶段 1 的 Simes P 值。
- [ ] 我能正确写出 $P_J^{(2)}=P_{J\cap I^*}^{(2)}$，并解释它的有效性来源。
- [ ] 我能手算 $H_{1,2}$ 的组合 $Z=1.462$ 与 $H_{1,2,3}$ 的 $0.035$。
- [ ] 我能解释为什么 $H_3$ 的阶段 1 P 值小，但最终不拒绝。
- [ ] 我能写出校正后组合 P 值的定义，并计算 $\tilde P_2,\tilde P_3,\tilde P_4$。
- [ ] 我能复述 Burnett–Jennison 的 FF/FS/AE 比较结论。
- [ ] 我能用先验方差与期中信息解释“AE 为什么不一定更好”。
- [ ] 我能说明 AE 的两个真实优势：选择性与可接受性。
- [ ] 我能解释按分析时点切数据为什么会破坏独立增量。
- [ ] 我能说明按入组队列切数据的两个关键要求。
- [ ] 我能写出 M&T 的边界 $(\ell_1,u_1)$、$(\ell_2,u_2)$ 与消耗函数。
- [ ] 我能解释为什么 $u_1=2.7625$ 高于普通成组序贯的 $2.2414$。
- [ ] 我能说明 M&T 的两种选择规则与 $\theta_i\ge0$ 的作用。
- [ ] 我能写出 Stallard 的 $P_i^{(1)}$、$P_J^{(1)}$ 与 $M(i)$。
- [ ] 我能解释 Stallard 中“最大阶段 1 P 值”为什么是唯一需要结转的统计量。
- [ ] 我能说明 Stallard 的哪些规则需要 $\theta_i\ge0$。
- [ ] 我能解释朴素 MLE 的选择偏倚，以及 UMVUE/UMVCUE 的偏倚–方差权衡。
- [ ] 我能解释非信息性区间 $(0,\infty)$ 的产生机制。
- [ ] 我能写出 $P_D(z,\rho)$ 的定义与 $P_{SF}$ 的 Dunnett 型构造。
- [ ] 我能复算表 28.3 的 $\theta_{L,S}$ 与 $\theta_{L,F}$。
- [ ] 我能概括 FDA 对富集设计的监管立场与连续标志物阈值的要求。

---

> **下一讲**：[第 29 章　自适应无缝设计：以中间与长期生存终点为例的个案研究](29-gatsby-case-study.html) —— 把本章的组合检验、中间终点与富集思想放进 GATSBY 试验的真实设计过程中。
