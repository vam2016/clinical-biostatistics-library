# 第 6 章　自适应设计与确证性假设检验

> 原书：第 6 章，Willi Maurer、Michael Branson、Martin Posch，印刷页 193–237（PDF 206–250）。
> 定位：前五章假定设计在揭盲前固定。本章处理另一类多重性：试验进行到一半，看完非盲数据后改变设计——选治疗组、选亚组、调样本量、提前停止。问题是：这些「看了再决定」的动作，怎样才不把 FWER 和估计搞坏？
> 读法：6.2 是问题清单与三条控制路线；6.3 是两个核心工具——组合检验与条件错误函数；6.4 把它们装进闭合原则，得到自适应多重检验；6.5 是两个完整案例。第一次读可先抓住「组合检验 = 预先规定如何合并各阶段 p 值」「条件错误 = 期中后还剩多少 α 预算」这两句话，再回头看公式。

## 学习目标

读完这一讲，你应该能够：

1. 区分操作性无缝设计与推断性自适应无缝设计，并说明为什么只有后者必须同时处理 FWER 与估计偏倚。
2. 列出表 6.1 的三类 I 类错误膨胀来源，并为每一类说出至少一种控制技术。
3. 写出成组序贯的停止边界、名义水平 $\alpha_t^*$ 与实际消耗水平 $\alpha_t(0)$ 的区别，并解释为什么名义水平之和可以大于总 $\alpha$。
4. 区分基于滋扰参数的样本量调整与基于观测效应的样本量调整；说明前者为什么近似有效、后者为什么会把 $\alpha=0.05$ 推到约 $0.08$。
5. 写出组合检验的 p-clud 条件、乘积组合函数与加权逆正态组合函数，并说明逆正态组合检验与成组序贯的对应关系。
6. 写出条件错误函数 $A(p_1)$ 的分段定义，解释它为什么是「期中后剩余的 $\alpha$ 预算」。
7. 描述自适应闭合检验的三类交集 $\mathcal J_A,\mathcal J_B,\mathcal J_C$，写出第二阶段 p 值的赋值规则 (6.10)。
8. 会用 Bonferroni、Šidák、Simes 三种交集检验计算 (6.11)，并说明为什么治疗选择案例用 Simes。
9. 解释自适应设计中估计为什么会偏：合并样本的 MLE、50% 置信下界、选择偏倚分别偏在哪里。
10. 复述治疗选择案例的设计、表 6.3 的运行特性与 6.5.1 的四个组合 p 值。
11. 复述亚组选择案例的三阶段结构、权重、O'Brien-Fleming 边界与表 6.4/6.5 的决策概率。
12. 识别常见错误：把非约束性无效停止当成约束性边界、期中改权重、把 FWER 控制当成无偏估计、把组合检验当成自动处理多重性。

## 先修检查

- **FWER 与闭检验**：第 2 讲的 FWER 定义、闭检验原则、Bonferroni/Holm/Hochberg/Simes。本章的自适应闭合检验就是把闭检验套在「每个交集假设用一个组合检验」上。
- **门控程序**：第 5 讲的串联、并联、树结构门控。治疗选择与亚组选择本质上是「先选、再确证」的门控，只是选择发生在期中且基于非盲数据。
- **成组序贯**：第 2 讲没有展开。这里补五行：若 $Z_t$ 是第 $t$ 次分析的累积检验统计量，信息量为 $I_t$，则在漂移参数 $\theta$ 下
  $$E(Z_t)=\theta\sqrt{I_t},\qquad \operatorname{Cov}(Z_t,Z_{t'})=\sqrt{I_t/I_{t'}}\quad(t\le t').$$
  停止边界 $l_t,u_t$ 把「拒绝」「保留」「继续」分开；名义水平是 $\alpha_t^*=\Phi(-u_t)$，实际消耗水平是 $\alpha_t(0)=P_0(\text{前 }t-1\text{ 次都继续},Z_t\ge u_t)$。
- **组合检验的直觉**：把每一阶段的 p 值看成一块证据，用一个预先规定的函数 $C(p_1,p_2)$ 把两块证据合成一块；只要 $C$ 单调、且各阶段 p 值在零假设下「不偏小」，就能控制 FWER。
- **R 基础**：会写函数、`apply()`、`rbinom()`、`rnorm()`；本章 R 脚本用 `mvtnorm` 验证成组序贯边界，用模拟复算表 6.3。

缺先修时，先记住三句话：

$$\text{闭检验：先拒绝交集 }H_I=\bigcap_{j\in I}H_j\text{，才能拒绝其中的 }H_j.$$

$$\text{组合检验：}C(p_1,p_2)\le c\ \Longrightarrow\ \text{拒绝 }H.$$

$$\text{条件错误：}A(p_1)=P(\text{最终拒绝 }H\mid p_1).$$

---

## 6.1 引言：为什么要在试验中途改设计

「一个假设、一个试验、一个决策」的狭窄做法，往往不足以推动医学科学与实践。Armitage (1991) 曾设想：如果 R. A. Fisher 受雇于医学或工业研究，统计学也许会走另一条路——农业试验本质上非序贯，而多数医学试验本质上是序贯的。临床试验的观察单位是患者，设盲、知情同意、依从性都使这种序贯性更复杂。生物医学研究的性质，决定了四个传统阶段中的问题要靠一系列试验逐步回答。

在试验进行期间检查累积信息，理由很直接：

- **伦理**：如果证据已经足够支持或反对试验治疗，继续让患者暴露于无效或有害治疗是不合适的。
- **经济**：时间、经费、未来研究可用的患者数都是有限资源。
- **科学**：早期数据可能揭示剂量、亚组、终点或变异性的关键信息，使后续研究更有效率。

统计学家常被临床团队问到：为什么不能做一次期中分析，然后根据结果——

- 停止或删除一个或多个治疗组？
- 更改治疗方案（剂量、给药方式）？
- 更改纳入或排除标准（选亚组）？
- 更改主要疗效终点？
- 重新计算样本量？

过去的标准回答是：这些干预会改变 I 类错误率，估计会产生偏倚，而且没有合适的统计方法。过去二十多年，情况变了。自适应设计的方法可以做到：

- 对错误的初始假定具有稳健性；
- 减少患者暴露于无效甚至有害治疗的机会；
- 在不抬高 I 类错误率的前提下，允许基于非盲期中数据或外部信息调整设计；
- 调整规则不必事先完全指定——这正是应对不可预见情况的必要条件。

### 6.1.1 操作性无缝与推断性无缝

本章使用 Maca et al. (2006) 的定义，聚焦**确证性**自适应设计：

- **操作性无缝设计（operational seamless design）**：把传统上由多个独立试验回答的目标合并到一个分阶段试验中。第二阶段的某些设计特征可以基于第一阶段结果调整，但各阶段在操作上应基本一致（同一套病例报告表、研究中心、适应证等），并在一个方案中定义。**确证性推断只使用第二阶段的数据。**
- **推断性自适应无缝设计（inferential adaptive seamless design）**：允许基于期中结果调整设计，**最终分析与假设检验同时使用调整前和调整后入组患者的数据**。操作要求与操作性无缝相同，甚至更严格。

本章主要讨论推断性自适应无缝设计中的多重性问题，简称**自适应无缝设计（ASD）**。两者的区别可以用一句话记住：**操作性无缝是「两个试验装进一个方案」，推断性无缝是「两个阶段的数据真正合并」**。前者不涉及跨阶段合并，后者才需要组合检验、条件错误函数等工具。

### 6.1.2 确证性语境

在药物开发早期，控制 I 类错误率也许不是当务之急，但它对解释数据总是有帮助。到了确证性开发，或把 II 期与 III 期合并为 II/III 期无缝试验时，控制 I 类错误率就至关重要。CHMP (2007) 的反思文件强调了这一点，并进一步要求提供治疗效应的正确估计与置信区间。

这给本章定下两条并列的任务：

1. **假设检验**：在允许期中选择、样本量调整、提前停止的情况下，强控制 FWER。
2. **估计**：在同样的适应规则下，给出不误导的置信区间与点估计。FWER 控制不等于估计无偏；这两件事必须分开处理。

本章路线：

- 6.2 列出三类膨胀来源，并回顾成组序贯、样本量调整、多重假设与重复检验的组合；
- 6.3 讲两个核心工具：组合检验与条件错误函数；
- 6.4 把工具装进闭合原则，得到自适应多重检验，并讨论估计；
- 6.5 两个完整案例：治疗选择与亚组选择；
- 6.6 讨论运营与监管问题。

---

## 6.2 错误率控制的基本原则

### 6.2.1 三类膨胀来源

表 6.1 把自适应设计中 I 类错误率膨胀的来源分成三类。把它们分开看，是为了分别找到控制技术；实际试验中，三类往往同时出现。

| 膨胀来源 | 典型做法 | 控制技术 |
|---|---|---|
| 对同一假设重复检验，期中提前拒绝 | 成组序贯、期中分析、提前停止 | 经典成组序贯设计；$\alpha$ 消耗函数 |
| 基于期中数据调整设计与分析特征，再合并两阶段数据 | 样本量重估、改变终点、改变入组标准、选治疗组 | 组合检验；条件错误函数；自适应闭合检验 |
| 同时检验多个假设，并在期中挑选 | 多臂多终点、亚组选择、剂量选择 | 闭检验；门控程序；自适应闭合检验 |

这张表有一个容易误读的地方：**它不是「三选一」的菜单**。一个试验可能既有重复检验，又有多重假设，还在期中调整样本量；这时需要把三类控制技术组合起来。6.2.4 讨论的正是这种组合。

另一个容易误读的地方：**「控制 I 类错误率」与「控制估计偏倚」是两条线**。表 6.1 只列了 I 类错误率的控制；估计偏倚要在 6.4.2 单独处理。一个程序可以强控制 FWER，同时给出严重高估的疗效估计——两者并不矛盾。

### 6.2.2 成组序贯：重复检验

先看最简单的情形：只有一个原假设 $H:\theta\le0$ 对备择 $K:\theta>0$，计划 $k$ 次分析（含最终分析）。第 $t$ 次分析时有信息量 $I_t$，累积检验统计量 $Z_t$。在常见情形下

$$E(Z_t)=\theta\sqrt{I_t},\qquad \operatorname{Cov}(Z_t,Z_{t'})=\sqrt{I_t/I_{t'}}\quad(1\le t\le t'\le k).$$

$I_t$ 常与截至第 $t$ 次分析的患者数成正比、与标准差平方成反比。$\theta=0$ 时，$Z_t$ 是标准正态；一般 $\theta$ 下，$Z_t$ 渐近服从均值为 $\theta\sqrt{I_t}$ 的多元正态。

#### 停止边界与两类错误

在第 $t$ 次分析处，把 $Z_t$ 与下边界 $l_t$、上边界 $u_t$ 比较：

- $Z_t\le l_t$：停止并保留 $H$（无效）；
- $Z_t\ge u_t$：拒绝 $H$，停止；
- $l_t<Z_t<u_t$：继续到下一次分析。

最终分析取 $l_k=u_k$，只做拒绝或保留。在真实效应 $\theta$ 下，第 $t$ 次分析处拒绝的概率记为 $\alpha_t(\theta)$，保留的概率记为 $\beta_t(\theta)$。$\theta=0$ 时的 $\alpha_t(0)$ 叫**第 $t$ 次分析消耗的 $\alpha$ 水平**；$\theta=\Delta>0$ 时的 $\beta_t(\Delta)$ 叫**消耗的 II 类错误率**。各次分析的事件互斥，所以

$$\alpha(0)=\sum_{t=1}^k\alpha_t(0),\qquad \beta(\Delta)=\sum_{t=1}^k\beta_t(\Delta).$$

若最终分析一定做出拒绝或保留的决策，则 $\alpha(0)=1-\beta(0)$。

**名义水平**是另一个概念：

$$\alpha_t^*=\Phi(-u_t),\qquad \beta_t^*=\Phi(-l_t).$$

$\alpha_t^*$ 是「不看提前停止、单看第 $t$ 次分析的边际拒绝概率」。由于 $P_0(Z_t\ge u_t)=\alpha_t^*$，而 $\alpha_t(0)$ 还要求前面各次都继续，所以

$$\alpha_t^*\ge\alpha_t(0),$$

除第一次分析外一般严格大于。这就是为什么**名义水平之和可以大于总 $\alpha$**：每个 $\alpha_t^*$ 都把「前面已经停止」的那部分概率重复算了一次。真正要控制的是互斥事件的概率之和 $\alpha(0)$。

#### $\alpha$ 消耗函数

固定分析次数与信息时间时，可以用 O'Brien-Fleming、Pocock 等标准边界。若希望分析时点有一定灵活性，可以用 Lan-DeMets (1983) 的 $\alpha$ 消耗函数：非减函数 $a(y)$，$y\in[0,1]$ 是信息分数，满足 $a(0)=0$、$a(1)=\alpha$。在第 $t$ 次分析处选边界，使累计消耗为 $a(y_t)$。边界（或等价的名义 $\alpha$ 水平）只依赖此前分析的次数与时点，不依赖尚未观察的数据。

但有一个关键限制：**如果下一次分析的时点根据本次观察到的效应来确定，固定信息时间与 $\alpha$ 消耗都不再有效。** 例如，看到疗效好就提前做下一次分析，会抬高 I 类错误率。若需要这种灵活性，必须用 6.3 的组合检验或条件错误函数。

#### 一个数值例子：名义水平之和为什么不是总 $\alpha$

取三次分析，信息分数 $t=(0.1852,0.6002,1)$，O'Brien-Fleming 型上边界 $u=(4.970,2.644,1.984)$。名义水平为

$$\alpha^*=(3.35\times10^{-7},\ 0.004097,\ 0.023628),$$

三者之和是 $0.027725$，大于 $0.025$。但按多元正态的联合分布计算每次「首次越过」的概率，得到

$$(3.35\times10^{-7},\ 0.004096,\ 0.020877),$$

总和 $0.024973\approx0.025$。差别来自最后一次：名义水平 $0.023628$ 没有扣掉「前一次已经越过 $u_2$」的那部分概率；联合计算扣掉后只剩 $0.020877$。R 脚本第 4 段用 `mvtnorm` 复算了这个分解。

这个例子说明：**看名义水平之和判断是否控制 $\alpha$ 是错的**；必须看联合分布下的首次越过概率。

#### 无效边界：约束性与非约束性

若下边界 $l_t$ 被用于计算上边界 $(l_t,u_t)$，使总拒绝概率恰好为 $\alpha$，则这个无效边界是**约束性的（binding）**：即使实际试验没有遵守它，FWER 也可能膨胀。若无效停止只由数据监查委员会根据条件功效、预测概率或安全性决定，不进入边界计算，则是**非约束性的（non-binding）**：违反它不会膨胀 FWER，但会降低功效。6.5.1 的案例用的是非约束性无效规则：$p_{j,1}>0.15$ 的治疗不进入第二阶段，但这一规则不参与临界值计算。

### 6.2.3 样本量调整：滋扰参数与观测效应

样本量是设计中最基本的元素之一。它取决于三件事：组间差异的变异性、要检出的相关差异 $\Delta$、以及 $\alpha$ 与功效 $1-\beta$。后三个可以选，变异性只能根据历史信息「猜」。期中重估样本量，本质上是利用累积数据修正这个猜测。关键区别是：**你重估的是滋扰参数（方差），还是观测到的治疗效应？**

#### 基于滋扰参数：非盲调整

设两组等样本量 $n$，结局近似正态、组内方差相等。给定历史方差 $\sigma_0^2$、单侧水平 $\alpha$、功效 $1-\beta$、目标差异 $\Delta$，每组样本量为

$$n=\left\lceil 2\left[\frac{(\Phi^{-1}(1-\alpha)+\Phi^{-1}(1-\beta))\sigma_0}{\Delta}\right]^2\right\rceil. \tag{6.5}$$

期中在每组 $n_1=qn$ 人时估计组内方差 $s_1^2$。若 $s_1^2\le\sigma_0^2$，按原计划做到 $2n$；若 $s_1^2>\sigma_0^2$，用 $s_1^2$ 替代 $\sigma_0^2$ 重算样本量，取较大者。最终用两样本 $t$ 检验。

这看起来无害：期中方差估计与治疗效应估计不相关。但**最终 $t$ 检验的方差估计 $s^2$ 同时用了第一阶段和第二阶段的数据，而第二阶段样本量依赖 $s_1^2$**。若 $s_1^2>\sigma^2$，第二阶段人数被抬高，最终 $s^2$ 中第二阶段占比更大；条件在 $s_1^2>\sigma^2$ 下，第一阶段的 $s_1^2$ 偏大，第二阶段的期望仍为 $\sigma^2$，于是最终 $s^2$ 的期望比固定设计小，$t$ 统计量偏大，I 类错误率略高于 $\alpha$。

这个偏倚通常很小。书中的例子：单侧 $\alpha=0.025$、$\beta=0.1$、$\Delta=1$、$\sigma_0^2=2$、$q=0.5$，每组 $n=43$、期中每组 22 人；在真实方差的一个较大范围内，检验的真实水平不超过 $0.052$。样本量更小时，超出可能相当可观。Friede and Kieser (2006) 综述了各种校正方法。

非盲调整的优点是**对真实方差被低估稳健**；缺点是要揭盲，增加期中结果保密与运营偏倚的风险。

#### 基于滋扰参数：盲态调整

若不希望揭盲，可以用合并方差估计。设第一阶段每组 $n_1$ 人，$\bar x$ 是两组全部 $2n_1$ 个观测的均值：

$$s_{\text{tot},1}^2=\frac{1}{2n_1-1}\sum_{j=1}^2\sum_{i=1}^{n_1}(x_{ij}-\bar x)^2, \tag{6.6}$$

$$s_{\text{adj},1}^2=s_{\text{tot},1}^2-\frac{n_1}{2(2n_1-1)}\Delta^2. \tag{6.7}$$

$s_{\text{tot},1}^2$ 在零假设（真实差异为 0）下无偏；若真实差异为 $\Delta$，它高估 $\sigma^2$，第二项正好校正，使 $s_{\text{adj},1}^2$ 在 $\Delta$ 下无偏。用这两个估计做样本量调整时，通常设最终每组上限 $n_{\max}$，并可选择是否允许调整后样本量小于原计划。

Kieser and Friede (2003) 的模拟显示：在较宽的 $\Delta/\sigma$、$n$、$n_1=qn$ 与显著性水平范围内，最终 $t$ 检验的真实水平非常接近 $\alpha$（绝对差小于 $0.0001$）；用 $s_{\text{tot},1}^2$ 时实际功效也接近目标，且优于 $s_{\text{adj},1}^2$。注意这些性质主要针对「证实治疗差异为正」的优效性检验；等效性或非劣效性检验中，真实水平会略高，但 $\alpha=0.05$、总样本量大于 40 时仍小于 $0.054$。

#### 基于观测效应：朴素重估为什么危险

若根据期中观察到的效应 $\hat\delta_1$ 重算样本量，问题大得多。考虑两阶段、$\sigma$ 已知、双侧备择 $K:\delta=\Delta\ne0$。第一阶段每组 $n_1$，每组上限 $n_{\max}$。用 $\hat\delta_1$ 替代式 (6.5) 中的 $\Delta$，得到重估样本量 $\tilde N$，最终每组

$$N=\min\{\max\{\tilde N,n_1\},n_{\max}\}. \tag{6.8}$$

第二阶段再招 $N-n_1$ 人，最终检验统计量

$$Z_N=\frac{\hat\delta_N}{\sigma\sqrt{2/N}},$$

若 $|Z_N|>z_{1-\alpha/2}$ 则拒绝。这个程序的真实 I 类错误率只依赖 $\alpha$ 与 $n_{\max}/n_1$：$\alpha=0.05$ 时，从 $0.05$（$n_{\max}/n_1=1$，固定设计）升到 $0.07998$（$n_{\max}/n_1\to\infty$）。Proschan and Hunsberger (1995) 给出上界，最不利情形可超过 $2\alpha$。

为什么会膨胀？因为 $N$ 是 $\hat\delta_1$ 的函数：$\hat\delta_1$ 大，$N$ 小；$\hat\delta_1$ 小，$N$ 大。最终统计量 $Z_N$ 又用了包含 $\hat\delta_1$ 的合并数据。条件在「$\hat\delta_1$ 恰好较大」的试验里，最终结果被同一批有利数据推高；而样本量没有相应地惩罚这种「看起来很好」的偶然。用独立增量表示更清楚：若 $Z_1$ 来自第一阶段、$Z_2$ 来自第二阶段新增样本，则

$$Z_N=\frac{\sqrt{n_1}Z_1+\sqrt{N-n_1}Z_2}{\sqrt N}.$$

$N$ 依赖 $|Z_1|$，所以 $Z_N$ 是「$Z_1$ 的函数」与「独立 $Z_2$」的加权和，零假设下不再是标准正态。R 脚本第 5 段用这个表示模拟，得到 $0.08017$，与书中的 $0.07998$ 一致。

一个简单的补救是把 Bonferroni 不等式用在各阶段的 p 值上；更强的工具是 6.3 的组合检验与条件错误函数。

#### 样本量调整不是自动更好

基于观测效应调整样本量，并不自动提高效率。运行特性取决于期中时点与调整规则。几种常见思路：

- **条件功效**：调整样本量，使「以期中信息为条件，最终检验达到给定功效」。Bauer and König (2006) 指出，条件功效的不同版本可能高度易变，依赖数据量，未必可靠。
- **成组序贯式**：相对原目标差异「超额配置」，用消耗函数在目标差异成立时争取提前停止。Jennison and Turnbull (2003) 比较 Fisher (1999) 的「方差消耗」与成组序贯，发现后者在整体功效与平均样本量上往往更优。
- **Tsiatis-Mehta 结果**：对给定的样本量调整规则，总存在一个成组序贯策略（期中分析次数可能更多）比该自适应设计更有功效。这提醒我们：自适应不是免费午餐，比较基准要选对。
- **Brannath et al. (2006)**：以截至期中的观察数据为条件，自适应条件错误原则是条件最优的。

### 6.2.4 多重假设与重复检验的组合

现在把「同一假设的重复检验」与「多个不同假设的检验」放在一起。设 $h>1$ 个假设 $H_j,j\in J_1=\{1,\dots,h\}$，在 $k$ 次分析中检验。三种组合方式：

**方法 1：对多重假设用 Bonferroni。** 给每个 $H_j$ 分配 $\alpha_j$，$\sum_j\alpha_j=\alpha$；每个 $H_j$ 单独做成组序贯，用自己的消耗函数 $a_j(y)$。在全局零假设下，错误拒绝任一 $H_j$ 的概率不超过 $\sum_j\alpha_j=\alpha$。再套闭检验，得到**成组序贯 Holm 程序**。若 $h$ 个检验统计量高度正相关，这个办法可能很保守。

**方法 2：对重复检验用 Bonferroni。** 固定名义拒绝边界 $\alpha_t^*,t=1,\dots,k$，使 $\sum_t\alpha_t^*=\alpha$；每次分析对 $h$ 个假设用水平 $\alpha_t^*$ 的多重检验。由于序贯统计量正相关，实际消耗的 $\alpha_t$ 小于名义值，真实总水平小于 $\alpha$。若只有一次期中分析且用 O'Brien-Fleming 型边界，名义水平很小，功效损失不大；若期中较晚或用其他消耗函数，功效损失可能很大，应避免。

**方法 3：对全部交集定义拒绝边界与停止规则。** 这是 Tang and Geller (1999) 的思路：对每个交集假设 $H_I=\bigcap_{j\in I}H_j$ 都有检验统计量 $T_I$，并能对给定 $\alpha$ 与消耗函数计算名义停止边界。若在某个时点 $t^*$ 能拒绝全局零假设，就停止，再用闭检验识别可拒绝的元素假设。它避免了 Bonferroni 的功效损失，但要求所有交集都有可用的检验统计量与边界。

#### 只做选择、不做早期拒绝的情形

假设只计划一次期中分析，不打算早期拒绝任何假设，唯一的调整是「选哪些治疗进入第二阶段」。被中止的治疗，其原假设保留。此时：

- 方法 1 退化为最终分析（两阶段合并数据）上的 **Holm 程序**，被剔除假设的 p 值设为 1。若第二阶段只继续一个治疗组与对照，要拒绝该治疗的原假设，单因素检验的 p 值必须小于 $\alpha/h$，$h$ 是最初的治疗组数。
- 方法 2 与方法 3 退化为同一程序：从早期拒绝的角度看只有一个阶段，因此可以用任何单阶段多重检验，例如 **Dunnett 检验**。最终分析用基于全部 $h$ 个治疗的 Dunnett 校正；它利用检验统计量的正相关，功效一致强于 Bonferroni。

这就是「选择」与「确证」之间的桥：选择本身不破坏 FWER，前提是**被丢弃的假设被明确保留**，且最终分析的多重性调整仍按最初的 $h$ 个假设计算，而不是只按继续的组数计算。把 $h$ 改成「继续的组数」是常见的错误，会低估多重性。

#### 自适应设计与两项独立试验的样本量比较

治疗选择情形下，「单阶段」Bonferroni 程序可以给出一个经验法则，比较两阶段自适应设计与传统「II 期 + III 期」两项独立试验。设 $n(\alpha,\beta)$ 是固定两组比较中、以水平 $\alpha$ 检出差异 $\Delta$、达到功效 $1-\beta$ 的每组样本量：

$$n(\alpha,\beta)=2\left[\frac{(\Phi^{-1}(1-\alpha)+\Phi^{-1}(1-\beta))\sigma_0}{\Delta}\right]^2.$$

经典设计：第一阶段 $h+1$ 组（含对照），每组 $n(\alpha,\beta_1)$；第二阶段两项独立试验各两组，每组 $n(\alpha,\beta_2)$。总样本量

$$n_{\text{class}}=(h+1)n(\alpha,\beta_1)+2n(\alpha,\beta_2).$$

自适应设计：第一阶段同样是 $h+1$ 组；第二阶段只继续一个治疗组与对照，用单阶段 Bonferroni 合并两阶段信息，每组需要 $n(\alpha/h,\beta_2)$。总样本量近似

$$n_{\text{AD}}=(h-1)n(\alpha,\beta_1)+2n(\alpha/h,\beta_2).$$

若再假定 $\beta_1=\beta_2=\beta$，两式相除得

$$r=\frac{n_{\text{AD}}}{n_{\text{class}}}
=\frac{1}{h+3}\left[h-1+2\left(\frac{\Phi^{-1}(1-\alpha/h)+\Phi^{-1}(1-\beta)}{\Phi^{-1}(1-\alpha)+\Phi^{-1}(1-\beta)}\right)^2\right]. \tag{6.9}$$

图 6.1 画出了 $r$ 随 $h$ 的变化。$h$ 越小，自适应设计节省越多：$h=2$ 时 $r\approx0.68$，$h=6$ 时 $r\approx0.90$。直观解释：经典设计要为 $h+1$ 个组各付一次第一阶段样本，自适应设计只为 $(h-1)$ 个最终不继续的组付第一阶段样本；但自适应设计在第二阶段要用 $\alpha/h$ 的 Bonferroni 临界值，付出功效代价。

```html
<div class="viz" data-viz id="viz-06-ratio">
  <div class="viz-head">
    <p class="viz-title">图 6.1　自适应设计相对两项独立试验的样本量比</p>
    <p class="viz-sub">式 (6.9) 的 $r$ 随治疗组数 $h$ 与目标功效变化；$r<1$ 表示两阶段自适应设计总样本量更少。原书图 6.1 标注 $\alpha=0.025$、$\beta=0.2$，但正文引用的 $r=0.762$ 实际对应 90% 功效（$\beta=0.1$）。本图同时画出两条参考曲线，便于对照。教学重绘。</p>
  </div>
  <div class="viz-body">
    <div class="viz-controls">
      <div class="ctl">
        <label for="v6-power">目标功效 <output id="v6-power-out">0.80</output></label>
        <input type="range" id="v6-power" min="0.70" max="0.95" step="0.01" value="0.80">
      </div>
      <div class="ctl">
        <label for="v6-h">治疗组数 $h$ <output id="v6-h-out">3</output></label>
        <input type="range" id="v6-h" min="2" max="8" step="1" value="3">
      </div>
    </div>
    <div id="v6-ratio-chart"></div>
    <div class="viz-readout prose" id="v6-ratio-readout"></div>
    <div class="viz-legend">
      <span class="item"><span class="swatch" style="background:var(--series-1)"></span>当前功效</span>
      <span class="item"><span class="swatch" style="background:var(--series-2)"></span>80% 功效参考</span>
      <span class="item"><span class="swatch" style="background:var(--series-3)"></span>90% 功效参考</span>
    </div>
  </div>
</div>
<script>
(function () {
  function init() {
    var host = document.getElementById("v6-ratio-chart");
    if (!host || !window.MTest) return;
    var T = window.MTest;
    var powEl = document.getElementById("v6-power");
    var hEl = document.getElementById("v6-h");
    var powOut = document.getElementById("v6-power-out");
    var hOut = document.getElementById("v6-h-out");
    var read = document.getElementById("v6-ratio-readout");

    function rratio(h, alpha, beta) {
      var za = T.qnorm(1 - alpha);
      var zb = T.qnorm(1 - beta);
      var zah = T.qnorm(1 - alpha / h);
      return ((h - 1) + 2 * Math.pow((zah + zb) / (za + zb), 2)) / (h + 3);
    }

    function draw() {
      var pow = +powEl.value;
      var h = +hEl.value;
      var beta = 1 - pow;
      powOut.textContent = pow.toFixed(2);
      hOut.textContent = h;

      var chart = new T.Chart(host, {
        height: 360,
        margin: { top: 24, right: 26, bottom: 52, left: 64 },
        xLabel: "治疗组数 h",
        yLabel: "相对总样本量 r",
        xDomain: [2, 8],
        yDomain: [0.5, 1.0],
        xTickValues: [2, 3, 4, 5, 6, 7, 8],
        yTickValues: [0.5, 0.6, 0.7, 0.8, 0.9, 1.0],
        xFormat: function (v) { return v.toFixed(0); },
        yFormat: function (v) { return v.toFixed(1); }
      });
      chart.setScales([2, 8], [0.5, 1.0]).axes();

      var ref80 = [], ref90 = [], cur = [];
      for (var i = 2; i <= 8.001; i += 0.1) {
        ref80.push([i, rratio(i, 0.025, 0.2)]);
        ref90.push([i, rratio(i, 0.025, 0.1)]);
        cur.push([i, rratio(i, 0.025, beta)]);
      }
      chart.line(ref80, { color: "var(--series-2)", width: 1.6, dash: "5 4", opacity: 0.8 });
      chart.line(ref90, { color: "var(--series-3)", width: 1.6, dash: "2 4", opacity: 0.8 });
      chart.line(cur, { color: "var(--series-1)", width: 3 });
      chart.hline(1, { color: "var(--line-strong)", dash: "3 4" });

      var r = rratio(h, 0.025, beta);
      chart.dots([[h, r]], { color: "var(--series-1)", r: 5 });

      var r80 = rratio(h, 0.025, 0.2);
      var r90 = rratio(h, 0.025, 0.1);
      var msg = "当前：$h=" + h + "$，功效 $=" + (pow * 100).toFixed(0) + "\\%$，$r=" + r.toFixed(3) + "$。";
      msg += " 同样 $h$ 下，80% 功效 $r=" + r80.toFixed(3) + "$，90% 功效 $r=" + r90.toFixed(3) + "$。";
      if (h === 3) {
        msg += " 原书正文引用 $r=0.762$，对应 90% 功效；若按图 6.1 标题的 80% 功效，式 (6.9) 给出 $0.778$。";
      }
      msg += " $r<1$ 表示自适应设计的总样本量低于「II 期 + III 期」两项独立试验；$h$ 越小，节省越多。";
      read.innerHTML = msg;
    }

    powEl.addEventListener("input", draw);
    hEl.addEventListener("input", draw);
    draw();
  }
  (window.__viz = window.__viz || []).push(init);
})();
</script>
```

**两个必须注意的限定**：

1. 式 (6.9) **高估**真实样本量比。原因有二：自适应设计实际可采用比「单阶段 Bonferroni」更强的程序（如 6.4 的闭检验）；推导还假定期中选组与观察效应独立，而实际上效应大的组更容易被选中，这会提高自适应设计的功效，却不提高独立试验的功效。书中例子：3 个治疗、只有 1 个有效，按最佳观察效应选组，模拟得到 $r^*=0.695$，小于式 (6.9) 的 $0.762$。
2. 式 (6.9) 的数值与书中文字有一处不一致：$h=3$、$\alpha=0.025$ 时，$\beta=0.1$ 给出 $0.762$，$\beta=0.2$ 给出 $0.778$。正文引用的 $0.762$ 对应 90% 功效，而图 6.1 标题写的是 $\beta=0.2$。见「原书问题记录」。

---

## 6.3 自适应检验程序的原理

6.2 节列出了问题，也回顾了成组序贯与样本量调整的基本事实。本节讲两个允许「看了期中数据再改设计」的核心工具：

- **组合检验（combination test）**：每一阶段用自己的样本算一个 p 值，再用预先规定的函数把 p 值合并。只要各阶段 p 值满足 p-clud 条件，无论期中做了什么调整，合并后的检验都控制 I 类错误率。
- **条件错误函数（conditional error function）**：把期中后「还剩多少 $\alpha$ 预算」写成 $p_1$ 的函数 $A(p_1)$；只要第二阶段在水平 $A(p_1)$ 下检验，整体就控制 $\alpha$。

两者是同一枚硬币的两面：组合检验的拒绝边界反解出来就是条件错误函数；条件错误函数更一般，可以依赖完整的期中数据，而不只是 $p_1$。

### 6.3.1 组合检验

设两阶段设计检验 $H$。第一阶段得到 $p_1$，第二阶段得到 $p_2$。预先规定早期决策边界 $0\le\alpha_1^*<\alpha$ 与 $\alpha<\beta_1^*\le1$：

- 若 $p_1\le\alpha_1^*$：期中停止，拒绝 $H$；
- 若 $p_1>\beta_1^*$：期中停止，保留 $H$（无效）；
- 若 $\alpha_1^*<p_1\le\beta_1^*$：继续到第二阶段，最终用组合函数 $C(p_1,p_2)$ 决策：$C(p_1,p_2)\le c$ 则拒绝，否则保留。

$C$ 要求对两个变元左连续、单调不减，并至少在一个变元上严格递增。$\beta_1^*=1$ 表示不设约束性无效停止；若还有 $\alpha_1^*=0$，则不可能早期拒绝，期中分析只用于适应调整。6.5 的两个案例都是这种「无提前停止」的设置。

#### p-clud 条件

组合检验的合法性不要求 $p_1,p_2$ 独立，只要求 **p-clud（probability of being smaller than uniform under the null）**：

$$P_0(p_1\le u)\le u,\qquad P_0(p_2\le u\mid p_1)\le u\quad\text{对几乎所有 }p_1,\ u\in[0,1].$$

直观地说：在零假设下，每个阶段的 p 值「不会系统性地偏小」，且给定第一阶段的 p 值后，第二阶段的 p 值也不偏小。若两阶段招募的患者相互独立，且各阶段的检验对任意预先指定的水平都控制 I 类错误，那么无论期中做了怎样的适应调整，p-clud 都成立。这是因为第二阶段的检验只用了第二阶段的新数据；期中看到的数据只影响「用什么检验、检验哪个假设、样本量多大」，不影响第二阶段数据在零假设下的分布。

反过来，若第二阶段重复使用第一阶段的患者，或两阶段的检验统计量共享同一批数据，p-clud 可能失效。这是自适应设计里最容易被忽略的边界条件。

#### 乘积组合函数

最早被考虑的是 p 值乘积：

$$C(p_1,p_2)=p_1p_2$$

（Bauer, 1989；Bauer and Köhne, 1994）。在 p-clud 下，若 $p_1p_2\le c$ 则拒绝，可以控制水平。乘积组合的拒绝域形状与逆正态不同：$p_1$ 很小时，它允许较大的 $p_2$；$p_1$ 较大时，它要求很小的 $p_2$。它的条件错误函数很简单：$A(p_1)=c/p_1$。

#### 加权逆正态组合函数

自适应设计中最常用的是加权逆正态组合：

$$C(p_1,p_2)=1-\Phi\bigl(w_1\Phi^{-1}(1-p_1)+w_2\Phi^{-1}(1-p_2)\bigr),$$

其中 $0<w_t<1$，$w_1^2+w_2^2=1$。权重反映各阶段的重要性，例如两阶段计划样本量不同时，取 $w_t=\sqrt{n_t/n}$。**权重必须预先规定，试验过程中不得改动。** 这一点没有例外：若看到期中数据再调权重，p-clud 的论证就不再成立。

逆正态组合与成组序贯有精确对应。在零假设下，若 $p_1,p_2$ 独立且均匀，则 $\Phi^{-1}(1-p_1),\Phi^{-1}(1-p_2)$ 独立标准正态。令

$$\tilde Z_1=\Phi^{-1}(1-p_1),\qquad \tilde Z_2=w_1\Phi^{-1}(1-p_1)+w_2\Phi^{-1}(1-p_2).$$

则 $(\tilde Z_1,\tilde Z_2)$ 的联合分布，与成组序贯中累积统计量 $(Z_1,Z_2)$ 在信息时间满足 $\sqrt{I_1/I_2}=w_1$ 时的联合分布相同。因此，逆正态组合的临界边界 $\alpha_1^*,\beta_1^*,c=\alpha_2^*$ 与成组序贯的边界完全一致，可以直接用成组序贯软件计算。只有一个期中分析时，$c=\alpha_2^*$ 就是最终分析的标称水平。

#### 多阶段组合检验

设 $p_t,t=1,\dots,k$ 是各阶段独立均匀的 p 值，权重 $w_t$、边界 $\alpha_t^*,\beta_t^*$ 预先固定。定义

$$C_t(p_1,\dots,p_t)=1-\Phi\left(\frac{\sum_{s=1}^t w_s\Phi^{-1}(1-p_s)}{\sqrt{\sum_{r=1}^t w_r^2}}\right),\qquad t=1,\dots,k.$$

若 $C_t\le\alpha_t^*$，在阶段 $t$ 拒绝；若 $C_t>\beta_t^*$，在阶段 $t$ 保留；否则继续。边界 $\alpha_t^*,\beta_t^*$ 可取自信息时间为 $I_t$ 的成组序贯试验，其中

$$w_t=\sqrt{\frac{I_t-I_{t-1}}{I_k}},\qquad I_0=0.$$

6.5.2 的三阶段亚组设计就是这种形式：$w_1=\sqrt{170/918}$，$w_2=\sqrt{(551-170)/918}$，$w_3=\sqrt{(918-551)/918}$。

#### 手算一个组合检验

取 $p_1=0.032$、$p_2=0.0102$、等权重 $w_1=w_2=1/\sqrt2$：

$$C=1-\Phi\left(\frac{\Phi^{-1}(0.968)+\Phi^{-1}(0.9898)}{\sqrt2}\right)
=1-\Phi\left(\frac{1.852+2.319}{1.414}\right)
=1-\Phi(2.949)=0.0016.$$

若 $c=0.025$，拒绝。若换成 $p_1=0.419$、$p_2=0.0102$：

$$C=1-\Phi\left(\frac{0.204+2.319}{1.414}\right)=1-\Phi(1.783)=0.0372>0.025,$$

不拒绝。这两个数在 6.5.1 的案例里都会出现。

```html
<div class="viz" data-viz id="viz-06-comb">
  <div class="viz-head">
    <p class="viz-title">图 6.2　组合检验的拒绝边界与条件错误函数</p>
    <p class="viz-sub">横轴 $p_1$、纵轴 $p_2$；两条曲线分别是逆正态组合与乘积组合在 $C=0.025$ 处的拒绝边界。曲线下方是拒绝域。当前点越靠近左下角，证据越强。取 $\alpha_1^*=0$、$\beta_1^*=1$（无提前停止），所以只有最终分析。教学重绘。</p>
  </div>
  <div class="viz-body">
    <div class="viz-controls">
      <div class="ctl">
        <label for="v6-p1">第一阶段 p 值 $p_1$ <output id="v6-p1-out">0.032</output></label>
        <input type="range" id="v6-p1" min="0.001" max="0.999" step="0.001" value="0.032">
      </div>
      <div class="ctl">
        <label for="v6-p2">第二阶段 p 值 $p_2$ <output id="v6-p2-out">0.0102</output></label>
        <input type="range" id="v6-p2" min="0.001" max="0.999" step="0.0001" value="0.0102">
      </div>
      <div class="ctl">
        <label for="v6-w1">第一阶段权重 $w_1$ <output id="v6-w1-out">0.707</output></label>
        <input type="range" id="v6-w1" min="0.3" max="0.9" step="0.001" value="0.707">
      </div>
    </div>
    <div id="v6-comb-chart"></div>
    <div class="viz-readout prose" id="v6-comb-readout"></div>
    <div class="viz-legend">
      <span class="item"><span class="swatch" style="background:var(--series-1)"></span>逆正态边界</span>
      <span class="item"><span class="swatch" style="background:var(--series-2)"></span>乘积边界</span>
      <span class="item"><span class="swatch" style="background:var(--ink)"></span>当前点</span>
    </div>
  </div>
</div>
<script>
(function () {
  function init() {
    var host = document.getElementById("v6-comb-chart");
    if (!host || !window.MTest) return;
    var T = window.MTest;
    var p1El = document.getElementById("v6-p1");
    var p2El = document.getElementById("v6-p2");
    var w1El = document.getElementById("v6-w1");
    var p1Out = document.getElementById("v6-p1-out");
    var p2Out = document.getElementById("v6-p2-out");
    var w1Out = document.getElementById("v6-w1-out");
    var read = document.getElementById("v6-comb-readout");
    var c = 0.025;

    function cinv(p1, p2, w1) {
      var w2 = Math.sqrt(1 - w1 * w1);
      return 1 - T.pnorm(w1 * T.qnorm(1 - p1) + w2 * T.qnorm(1 - p2));
    }

    function ainv(p1, w1) {
      if (p1 <= 0) return 1;
      if (p1 >= 1) return 0;
      var w2 = Math.sqrt(1 - w1 * w1);
      var z = (T.qnorm(1 - c) - w1 * T.qnorm(1 - p1)) / w2;
      return 1 - T.pnorm(z);
    }

    function draw() {
      var p1 = +p1El.value;
      var p2 = +p2El.value;
      var w1 = +w1El.value;
      p1Out.textContent = p1.toFixed(3);
      p2Out.textContent = p2.toFixed(4);
      w1Out.textContent = w1.toFixed(3);

      var chart = new T.Chart(host, {
        height: 380,
        margin: { top: 24, right: 26, bottom: 52, left: 64 },
        xLabel: "第一阶段 p 值 p1",
        yLabel: "第二阶段 p 值 p2",
        xDomain: [0, 1],
        yDomain: [0, 1],
        xTickValues: [0, 0.2, 0.4, 0.6, 0.8, 1],
        yTickValues: [0, 0.2, 0.4, 0.6, 0.8, 1],
        xFormat: function (v) { return v.toFixed(1); },
        yFormat: function (v) { return v.toFixed(1); }
      });
      chart.setScales([0, 1], [0, 1]).axes();

      var inv = [], prod = [];
      for (var x = 0.001; x <= 0.999; x += 0.002) {
        var y = ainv(x, w1);
        if (y > 1) y = 1;
        if (y < 0) y = 0;
        inv.push([x, y]);
        var yp = c / x;
        if (yp > 1) yp = 1;
        prod.push([x, yp]);
      }
      chart.area(inv, { color: "var(--series-1)", opacity: 0.055, baseline: 0 });
      chart.line(inv, { color: "var(--series-1)", width: 2.4 });
      chart.line(prod, { color: "var(--series-2)", width: 2, dash: "6 4" });

      chart.vline(p1, { color: "var(--ink)", dash: "2 4", opacity: 0.35 });
      chart.hline(p2, { color: "var(--ink)", dash: "2 4", opacity: 0.35 });
      chart.dots([[p1, p2]], { color: "var(--ink)", r: 5 });

      var ci = cinv(p1, p2, w1);
      var cp = p1 * p2;
      var a = ainv(p1, w1);
      var msg = "当前 $p_1=" + p1.toFixed(3) + "$，$p_2=" + p2.toFixed(4) + "$，$w_1=" + w1.toFixed(3) + "$。";
      msg += " 逆正态：$C=" + ci.toFixed(4) + "$，" + (ci <= c ? "<b>拒绝</b>" : "<b>不拒绝</b>") + "；";
      msg += " 乘积：$C=p_1p_2=" + cp.toFixed(4) + "$，" + (cp <= c ? "<b>拒绝</b>" : "<b>不拒绝</b>") + "。";
      msg += " 条件错误阈值 $A(p_1)=" + a.toFixed(4) + "$：若 $p_2\\le A(p_1)$ 则逆正态检验拒绝。";
      if (Math.abs(p1 - 0.032) < 0.0005 && Math.abs(p2 - 0.0102) < 0.00005) {
        msg += " 这正是案例 6.5.1 的 $(p_{2,1},p_{2,2})$：$C=0.0016$，拒绝。";
      }
      read.innerHTML = msg;
    }

    p1El.addEventListener("input", draw);
    p2El.addEventListener("input", draw);
    w1El.addEventListener("input", draw);
    draw();
  }
  (window.__viz = window.__viz || []).push(init);
})();
</script>
```

图 6.2 里有一个容易看错的地方：**逆正态边界在 $p_1$ 接近 1 时反而要求极小的 $p_2$**。这不是笔误。逆正态组合把两个 p 值都变换到 z 尺度再相加；$p_1=0.9$ 对应 $z_1=-1.28$，要拉回 $1.96$ 需要 $z_2$ 很大，即 $p_2$ 很小。乘积组合则只看「乘积小」，$p_1=0.9$ 时只要 $p_2\le0.028$。两种组合的拒绝域形状不同，没有哪一种是「普遍更优」；逆正态的优势是与成组序贯的边界一一对应，便于规划。

### 6.3.2 条件错误原则

条件错误函数定义为：给定第一阶段的 p 值 $p_1$，最终拒绝 $H$ 的概率

$$A(p_1)=P(\text{拒绝 }H\mid p_1).$$

对组合检验，它是

$$A(p_1)=
\begin{cases}
1, & p_1\le\alpha_1^*,\\[2pt]
\max\{x\in[0,1]: C(p_1,x)\le c\}, & \alpha_1^*<p_1\le\beta_1^*,\\[2pt]
0, & p_1>\beta_1^*.
\end{cases}
$$

（这个分段定义是教学补充，原书未编号。）

于是组合检验的最终决策可以写成：若 $p_2<A(p_1)$，拒绝。对乘积组合，试验进入第二阶段时 $A(p_1)=c/p_1$。对逆正态组合，$A(p_1)$ 就是图 6.2 中那条逆正态边界。

#### 直接由条件错误函数构造检验

反过来，也可以不先选组合函数，直接规定一个单调不减的 $A(p_1)$，只要满足

$$\alpha_1^*+\int_{\alpha_1^*}^{\beta_1^*}A(p_1)\,dp_1=\alpha.$$

若 $p_1\le\alpha_1^*$，或 $\alpha_1^*<p_1\le\beta_1^*$ 且 $p_2\le A(p_1)$，则拒绝 $H$。这个程序控制 I 类错误率。证明思路：在零假设下，$p_1$ 在 $[\alpha_1^*,\beta_1^*]$ 上的密度不超过 1，因此第二阶段拒绝概率的积分不超过 $\int A(p_1)dp_1$；加上早期拒绝的 $\alpha_1^*$，总共不超过 $\alpha$。

这个构造的优点是**不要求事先指定适应规则**：期中看完数据后，只要第二阶段的新检验在水平 $A(p_1)$ 下进行，具体用什么检验、检验哪个假设、样本量多大，都可以现场决定。$A(p_1)$ 是「期中后剩余的 $\alpha$ 预算」，花掉它就行。

#### Müller-Schäfer 的条件错误率方法

Müller and Schäfer (2001, 2004) 把条件错误率建立在**预先计划的主要检验**上。设原计划用 $n$ 个观测、检验决策函数 $\varphi$ 检验 $H$；在水平 $\alpha$ 下 $\varphi=I\{p\le\alpha\}$。收集前 $n_1$ 个观测 $X_1=(X_i)_{i=1}^{n_1}$ 后，可以把试验余下部分替换为**任何**对 $H$ 的检验，只要其条件水平为

$$E_H(\varphi\mid X_1).$$

若不做任何适应调整，就用原检验 $\varphi$；若原检验是成组序贯，早期拒绝/保留也可以纳入。这个框架原则上允许在每个观测后检查数据。

但有一个实际困难：存在滋扰参数时，$E_H(\varphi\mid X_1)$ 不只由 $\varphi$ 的零分布决定，通常还依赖滋扰参数，因而是未知的。大样本下可以用滋扰参数的估计；小样本要用更复杂的方法（Posch, Timmesfeld, König and Müller, 2003；Timmesfeld, Schäfer and Müller, 2007）。这是条件错误率方法相对组合检验的主要弱点：组合检验只需 p-clud，不要求知道滋扰参数。

#### 组合检验与条件错误的关系

两者可以互相翻译：

- 给定组合函数 $C$ 与边界 $c$，反解 $C(p_1,p_2)=c$ 得到 $A(p_1)$；
- 给定 $A(p_1)$，令 $C(p_1,p_2)=1-\Phi(\Phi^{-1}(1-p_2)-\Phi^{-1}(1-A(p_1)))$ 之类的构造，也能得到组合检验。

差别在于：组合检验的 $A$ 只通过 $p_1$ 依赖第一阶段数据；条件错误率可以依赖完整的 $X_1$，更灵活，也更难算。实际应用中，逆正态组合因为与成组序贯对应、软件成熟，是最常见的选择；条件错误率在需要利用协变量、复杂检验或样本量重估时更有优势。

---

## 6.4 自适应多重检验程序

现在把组合检验/条件错误装进闭检验，处理 $h>1$ 个假设。设定：

- 初始假设 $H_j,j\in J_1=\{1,\dots,h\}$；
- 期中选出一个子集 $J_2\subseteq J_1$ 进入第二阶段；
- 第二阶段只为 $J_2$ 收集数据；
- 最终对全部 $H_j,j\in J_1$ 检验，强控制 FWER。

选择可以基于非盲期中数据，也可以基于外部信息。关键是：**被丢弃的假设没有第二阶段数据，但它们的原假设仍然存在于闭检验的交集里**。这正是 6.4.1 三类交集的来源。

### 6.4.1 自适应闭合检验

设 $\mathcal P(I)$ 是下标集 $I$ 的幂集。把全部交集假设分成三类：

- $\mathcal J_A=\mathcal P(J_2)$：两个阶段都有数据的交集；
- $\mathcal J_B=\mathcal P(J_1\setminus J_2)$：只有第一阶段数据的交集（全部由被丢弃的假设组成）；
- $\mathcal J_C=\mathcal P(J_1)\setminus(\mathcal J_A\cup\mathcal J_B)$：混合的交集——既包含继续的假设，也包含被丢弃的假设。

对每个交集 $H_I,I\in\mathcal P(J_1)$，计划阶段指定一个组合检验 $C_I$（组合函数与停止边界）以及第一阶段 p 值 $p_{I,1}$。期中可以拒绝那些「所有包含 $j$ 的交集都能在第一阶段拒绝」的 $H_j$；反之，只要存在一个包含 $j$ 的交集在第一阶段被保留，$H_j$ 就必须保留。

#### 第二阶段 p 值的赋值

选择 $J_2$ 后，为所有交集定义第二阶段 p 值：

- $I\in\mathcal J_A$：有第二阶段数据，正常定义 $p_{I,2}$；
- $I\in\mathcal J_B$：没有第二阶段数据，令 $p_{I,2}=1$；
- $I\in\mathcal J_C$：令
  $$p_{I,2}:=p_{I\cap J_2,2}, \tag{6.10}$$
  其中 $p_{I\cap J_2,2}$ 按第一类定义。注意 $I\cap J_2$ 依赖选择结果，从而依赖第一阶段数据。

最终，$H_j,j\in J_2$ 可以在 FWER $\alpha$ 下拒绝，当且仅当所有包含 $j$ 的交集 $H_I$ 都被相应的水平 $\alpha$ 组合检验拒绝。由闭检验原则，这个程序强控制 FWER。

**三个容易写错的地方**：

1. $I\in\mathcal J_B$ 的 $p_{I,2}$ 是 **1**，不是 0。被丢弃的假设没有被拒绝，它的交集不能提供拒绝证据。
2. $I\in\mathcal J_C$ 用的是 $p_{I\cap J_2,2}$，不是 $p_{I,2}$（后者不存在），也不是 1。混合交集要把「继续的那部分」的第二阶段证据拿进来。
3. 最终拒绝的是 $j\in J_2$；$j\notin J_2$ 的假设在期中已被保留，不再进入最终拒绝集。

#### 交集检验：Bonferroni、Šidák、Simes

对 $I\subseteq J_1$，记 $|I|$ 为其中假设个数，$p_{j,t}$ 为未调整的分阶段 p 值。三种常用的交集 p 值：

$$p_{I,t}=\min\left[1,\ |I|\min_{j\in I}p_{j,t}\right]\qquad\text{(Bonferroni)},$$

$$p_{I,t}=1-\left[1-\min_{j\in I}p_{j,t}\right]^{|I|}\qquad\text{(Šidák)},$$

$$p_{I,t}=\min_{j\in I}\frac{|I|}{j}p_{(j),t}\qquad\text{(Simes)}, \tag{6.11}$$

其中 $p_{(j),t}$ 是 $I$ 内排好序的 p 值。Bonferroni 不利用相关性，最保守；Šidák 假定独立或正相关，稍强；Simes 在正相关下通常更有效，且对多对一比较（Dunnett 型）是合法的。剂量-反应情形还可以用趋势检验；正态检验统计量下可以用 Dunnett 或似然比检验。

#### 治疗选择例子

三个治疗与一个对照，$J_1=\{1,2,3\}$。假定组合函数已定，且不计划提前停止（$\alpha_1^*=0,\beta_1^*=1$）。第一阶段 p 值为 $p_{1,1},p_{2,1},p_{3,1}$，交集假设用 Šidák 检验，例如

$$p_{123,1}=1-[1-\min(p_{1,1},p_{2,1},p_{3,1})]^3.$$

期中只选治疗 1，$J_2=\{1\}$。$H_2,H_3$ 保留。设治疗 1 的第二阶段 p 值为 $p_{1,2}$。按 (6.10)，$H_{123},H_{12},H_{13}$ 的第二阶段 p 值都等于 $p_{1,2}$。于是 $H_1$ 可拒绝，当且仅当

$$C\bigl(\max(p_{1,1},p_{12,1},p_{13,1},p_{123,1}),\ p_{1,2}\bigr)\le c,$$

其中 $c$ 是组合函数在 $\alpha_2^*=\alpha$ 处的边界。若 $p_{1,1}\le\min(p_{2,1},p_{3,1})$（选的是第一阶段 p 值最小的治疗），则 $p_{1,1},p_{12,1},p_{13,1}\le p_{123,1}$，条件简化为 $C(p_{123,1},p_{1,2})\le c$。这就是 6.5.1 案例的计算依据。

#### 闭合条件错误检验

若不用组合检验，而是对每个交集用一个「经典」检验（如 Dunnett），则用条件错误率：

- 计划阶段确定总样本量（两阶段合计），对每个 $H_I$ 定义基于全部 $n$ 个观测的检验 $\varphi_I$，使 $E_{H_I}(\varphi_I)=\alpha$；
- 期中选 $J_2$；
- 最终：
  - $I\in\mathcal J_A$：用原计划 $\varphi_I$；
  - $I\in\mathcal J_B$：保留；
  - $I\in\mathcal J_C$：用第二阶段检验 $\varphi'_{I\cap J_2}$，条件水平为 $E(\varphi_I\mid X_1)$。

以两个治疗对一个对照、方差已知的正态终点为例：

$$\varphi_1=I\{Z_1>\Phi^{-1}(1-\alpha)\},\quad
\varphi_2=I\{Z_2>\Phi^{-1}(1-\alpha)\},\quad
\varphi_{12}=I\{\max(Z_1,Z_2)>d_\alpha\},$$

其中 $d_\alpha$ 是两治疗一对照 Dunnett 临界值。若期中只继续治疗 1，则 $H_1\cap H_2$ 的第二阶段检验是水平 $E(\varphi_{12}\mid X_{n_1})=P(\max(Z_1,Z_2)>d_\alpha\mid X_{n_1})$ 的 z 检验；这个水平可用数值积分算（König et al., 2008）。若交集被拒绝，再用原计划 z 检验检验 $H_1$。

若原计划 $\varphi_I$ 是成组序贯，期中可能已经拒绝或保留了某些假设；相应条件错误率为 1（早期拒绝）或 0（早期保留）。若某个交集 $H_I$ 越过无效边界，则其全部元素假设 $H_i,i\in I$ 都必须保留。若还做了样本量调整等其他适应，$I\in\mathcal J_A$ 也不能再用原计划检验，而要改用条件水平 $E(\varphi_I\mid X_{n_1})$ 下的第二阶段检验。

```html
<div class="viz" data-viz id="viz-06-closed">
  <div class="viz-head">
    <p class="viz-title">图 6.3　自适应闭合检验：选中的治疗要过哪几道交集</p>
    <p class="viz-sub">固定第一阶段 p 值 $p_{1,1}=0.419$、$p_{2,1}=0.032$、$p_{3,1}=0.0027$（案例 6.5.1），用 Simes 检验交集假设、等权重逆正态组合。选择进入第二阶段的治疗，并调节其第二阶段 p 值；柱高是各交集假设的组合 p 值，虚线是 $0.025$。只有包含选中治疗的全部交集都低于虚线，该治疗才能被拒绝。教学重绘。</p>
  </div>
  <div class="viz-body">
    <div class="viz-controls">
      <div class="ctl">
        <label for="v6-sel">第二阶段继续的治疗</label>
        <select id="v6-sel">
          <option value="1">治疗 1（p=0.419）</option>
          <option value="2" selected>治疗 2（p=0.032）</option>
          <option value="3">治疗 3（p=0.0027）</option>
        </select>
      </div>
      <div class="ctl">
        <label for="v6-p2c">第二阶段 p 值 <output id="v6-p2c-out">0.0102</output></label>
        <input type="range" id="v6-p2c" min="0.0001" max="0.2" step="0.0001" value="0.0102">
      </div>
    </div>
    <div id="v6-closed-chart"></div>
    <div class="viz-readout prose" id="v6-closed-readout"></div>
    <div class="viz-legend">
      <span class="item"><span class="swatch" style="background:var(--accent)"></span>低于 0.025</span>
      <span class="item"><span class="swatch" style="background:var(--series-3)"></span>高于 0.025</span>
    </div>
  </div>
</div>
<script>
(function () {
  function init() {
    var host = document.getElementById("v6-closed-chart");
    if (!host || !window.MTest) return;
    var T = window.MTest;
    var selEl = document.getElementById("v6-sel");
    var p2El = document.getElementById("v6-p2c");
    var p2Out = document.getElementById("v6-p2c-out");
    var read = document.getElementById("v6-closed-readout");
    var P = [0.419, 0.032, 0.0027];
    var c = 0.025;

    function simes(idx) {
      var p = idx.map(function (i) { return P[i]; }).sort(function (a, b) { return a - b; });
      var m = p.length;
      var v = Infinity;
      for (var k = 0; k < m; k++) v = Math.min(v, m * p[k] / (k + 1));
      return v;
    }

    function cinv(p1, p2) {
      return 1 - T.pnorm((T.qnorm(1 - p1) + T.qnorm(1 - p2)) / Math.sqrt(2));
    }

    function draw() {
      var j = +selEl.value - 1;
      var p2 = +p2El.value;
      p2Out.textContent = p2.toFixed(4);
      var others = [0, 1, 2].filter(function (i) { return i !== j; });
      var sets = [[j], [j, others[0]], [j, others[1]], [j, others[0], others[1]]];
      function hname(idx) {
        return "H" + idx.slice().sort(function (a, b) { return a - b; })
          .map(function (i) { return i + 1; }).join("");
      }
      var names = [hname([j]),
                   hname([j, others[0]]),
                   hname([j, others[1]]),
                   hname([j, others[0], others[1]])];
      var pI = sets.map(simes);
      var C = pI.map(function (p) { return cinv(p, p2); });
      var adj = Math.max.apply(null, C);

      var ymax = Math.max(0.04, Math.max.apply(null, C) * 1.25);
      var chart = new T.Chart(host, {
        height: 360,
        margin: { top: 28, right: 26, bottom: 52, left: 68 },
        xLabel: "包含选中治疗的交集假设",
        yLabel: "组合 p 值",
        xDomain: [0.5, 4.5],
        yDomain: [0, ymax],
        xTickValues: [1, 2, 3, 4],
        yTickValues: [0, 0.01, 0.02, 0.025, 0.03, 0.04].filter(function (v) { return v <= ymax; }),
        xFormat: function (v) { return names[v - 1]; },
        yFormat: function (v) { return v.toFixed(3); }
      });
      chart.setScales([0.5, 4.5], [0, ymax]).axes();
      chart.hline(c, { color: "var(--series-3)", dash: "4 4" });

      for (var i = 0; i < 4; i++) {
        var col = C[i] <= c ? "var(--accent)" : "var(--series-3)";
        chart.rect(i + 1 - 0.32, 0, 0.64, C[i], { color: col, opacity: 0.85, radius: 2 });
        chart.label(i + 1, Math.min(C[i] + ymax * 0.035, ymax * 0.96), C[i].toFixed(4), { anchor: "middle", color: "var(--ink-2)" });
      }

      var msg = "选中治疗 " + (j + 1) + "，第二阶段 $p=" + p2.toFixed(4) + "$。四个交集假设：";
      for (var k = 0; k < 4; k++) {
        msg += " $" + names[k] + "$：$p_{I,1}=" + pI[k].toFixed(4) + "$，$C=" + C[k].toFixed(4) + "$；";
      }
      msg += "<br>调整 p 值 $=\\max C=" + adj.toFixed(4) + "$，";
      msg += adj <= c ? "<b>可以拒绝 H" + (j + 1) + "</b>。" : "<b>不能拒绝 H" + (j + 1) + "</b>。";
      if (j === 1 && Math.abs(p2 - 0.0102) < 0.00005) {
        msg += " 这是原书案例：调整 p 值 $0.0033$。";
      }
      msg += " 未被选中的治疗在期中已保留，不进入最终拒绝集。";
      read.innerHTML = msg;
    }

    selEl.addEventListener("change", draw);
    p2El.addEventListener("input", draw);
    draw();
  }
  (window.__viz = window.__viz || []).push(init);
})();
</script>
```

图 6.3 的读法：

- 选治疗 2、$p_{2,2}=0.0102$ 时，四根柱是 $H_2$ 的 $0.0016$、$H_{12}$ 的 $0.0033$、$H_{23}$ 的 $0.0003$、$H_{123}$ 的 $0.0004$，调整 p 值取最大 $0.0033$，拒绝 $H_2$。
- 选治疗 1、同样的 $p_2$ 时，$H_1$ 自己的组合 p 值是 $0.0372>0.025$，所以不能拒绝。即使 $H_{12},H_{13},H_{123}$ 都通过，$H_1$ 仍卡在「包含 $H_1$ 的交集必须全部通过」这一条上。
- 选治疗 3 时，四个交集都很小，调整 p 值 $0.0004$，拒绝 $H_3$。

这张图把闭检验的逻辑具体化了：**不是「选中的治疗显著就拒绝」，而是「所有包含它的交集都显著才拒绝」**。被丢弃的假设通过 $p_{I,2}=1$ 或 $p_{I\cap J_2,2}$ 进入交集，保证选择本身不破坏 FWER。

### 6.4.2 估计

FWER 控制只回答「能不能拒绝」，不回答「效应多大」。自适应设计的估计有两个难点：期中选择和样本量调整会让合并样本的朴素估计有偏；而监管又要求提供正确的估计与置信区间。

#### 由检验对偶构造置信区间

单变量情形：对每个 $\mu\in\mathbb R$，用水平 $\alpha$ 的自适应检验检验

$$H(\mu):\theta=\mu\quad\text{对}\quad K(\mu):\theta>\mu.$$

$100\%(1-\alpha)$ 置信区域是所有不能被拒绝的 $\mu$。多变量情形类似：对每个参数向量 $\mu=(\mu_1,\dots,\mu_h)$，检验

$$H_j(\mu_j):\theta_j\le\mu_j\quad\text{对}\quad K_j(\mu_j):\theta_j>\mu_j,\qquad j=1,\dots,h, \tag{6.12}$$

记 $H_{J_1}(\mu)$ 为相应的全局交集假设。对每个 $\mu$，记第一、第二阶段 p 值为 $p_{J_1,1}(\mu)$ 与 $p_{J_2,2}(\mu)$。则置信区域为

$$\{\mu: C(p_{J_1,1}(\mu),p_{J_2,2}(\mu))>c\}.$$

这个区域一般不是矩形。为了得到每个参数的区间，把它嵌入一个矩形：对 $j\in J_t,t=1,2$，令

$$p_{j,t}^{\text{adj}}(\mu_j)=\sup_{\xi\in\mathbb R^k,\ \xi_j\le\mu_j}p_{J_t,t}(\xi). \tag{6.13}$$

对 Bonferroni 与 Šidák，这个上确界有简单形式：

$$p_{j,t}^{\text{adj}}(\mu_j)=\min(1,|J_t|p_{j,t}(\mu_j)),\qquad
p_{j,t}^{\text{adj}}(\mu_j)=1-[1-p_{j,t}(\mu_j)]^{|J_t|}.$$

同时置信区间为

$$I_j=\{\mu_j: C(p_{j,1}^{\text{adj}}(\mu_j),p_{j,2}^{\text{adj}}(\mu_j))>c\}. \tag{6.14}$$

若用 Bonferroni 或 Šidák 检验交集，且只选期中 p 值最低的治疗，则置信区间与假设检验一致：区间排除所有被原多重检验拒绝的参数值。对其他选择规则和多重检验程序，区间可能不一致——存在样本点，区间包含被检验拒绝的参数值。这是自适应设计估计的一个微妙之处，读论文时要看清作者用的是哪种选择规则。

#### 应答率例子

三个治疗对一个对照，两阶段闭合检验。定义分阶段元素 p 值

$$p_{j,t}(\mu)=1-\Phi\left[\frac{\sqrt{n_t}(r_{j,t}-r_{0,t}-\mu)}{s_{j,t}}\right],\qquad
s_{j,t}=\sqrt{r_{j,t}(1-r_{j,t})+r_{0,t}(1-r_{0,t})},$$

其中 $r_{j,t}$ 是第 $t$ 阶段治疗组与对照组的应答率。假定无提前停止边界，第二阶段只选治疗 2。交集用 Bonferroni 检验，则治疗 2 与对照应答率差的置信下界是方程

$$C\{\min[1,3p_{2,1}(\mu_2)],\ p_{2,2}(\mu_2)\}=c \tag{6.15}$$

关于 $\mu_2$ 的解，$c$ 是水平 $\alpha=0.025$ 的临界值。把 $c$ 换成水平 $0.5$ 的临界值，得到 **50% 置信下界**。6.5.1 会算出：97.5% 下界 $1.6\%$，50% 下界 $6.1\%$，未调整点估计 $10.5\%$，Šidák 50% 下界 $7.8\%$。

#### 偏倚：中位数、均值与选择

50% 置信下界给出的是**中位偏倚非正的保守点估计**。它不一定是均值无偏的；它的意思是「真实值低于这个估计的概率不超过 50%」意义上的保守。对均值，情况更麻烦：

- 由两阶段合并样本算的极大似然估计，通常因数据依赖的提前停止、选择与样本量重估而有均值偏倚。
- 可以导出偏倚的上界（Brannath et al., 2006），但上界不等于校正。
- 若期中做了假设选择，偏倚有两种定义：
  - **单变量偏倚**：对每个 $H_j$ 的估计 $\hat\theta_j$ 定义 $E(\hat\theta_j-\theta_j)$，不论该假设是否被选中；
  - **选择偏倚**：只看被选中假设的估计 $E(\hat\theta_{j_2}-\theta_{j_2})$，其中 $j_2$ 是随机变量。

以「选期中效应估计最高的治疗」为例：合并样本的算术平均，单变量偏倚为负（因为低效应治疗提前停止入组），选择偏倚为正（因为只有高效应治疗被考虑）。Cohen and Sackrowitz (1989) 对无样本量重估、无早期停止的设计给出了均值无偏估计，但代价是均方误差增大。

**一句话总结**：FWER 控制与无偏估计是两件事。自适应设计可以做到前者，后者通常需要额外的估计方法，且往往在偏差与方差之间权衡。

---

## 6.5 案例研究

本节用两个完整设计说明前面的框架。第一个是**治疗选择**：三个剂量/治疗方案，期中选一个进入第二阶段。第二个是**亚组选择**：全人群 F 与亚组 S，期中决定继续 F 还是只继续 S。两个案例都来自已规划的临床试验，书中的运行特性由模拟得到；我们的 R 脚本复算了第一个案例的检验部分，并用 20 万次模拟复算了表 6.3。

### 6.5.1 治疗选择设计

#### 设计：三个治疗选一个

药物开发中，选对剂量至关重要：太低无效，太高有副作用。剂量探索完成后，有效性通常由两项独立、都达到单侧 2.5% 显著的试验确认。自适应无缝设计可以作为其中一项关键试验：在确证性试验内部完成最终剂量选择，同时用统计框架保证 FWER。

具体设计（Posch et al., 2005）：

- 三个活性治疗 $J_1=\{1,2,3\}$，一个安慰剂对照；
- 第一阶段从三个治疗中选一个；
- 第二阶段只比较所选治疗与安慰剂；
- 两阶段数据用加权逆正态组合，在单侧 $\alpha=0.025$ 下检验；
- 这是一个「推断上」自适应的无缝设计：最终分析合并两阶段数据。

终点是二分类（应答/无应答）。用对数比值比的有效得分检验（Cox and Hinkley, 1974）检验

$$H_j:\theta_j\le\theta_0\quad\text{对}\quad K_j:\theta_j>\theta_0,\qquad j\in J_1,$$

其中 $\theta_0$ 是安慰剂应答率，$\theta_j$ 是治疗 $j$ 的应答率。第 $t$ 阶段、治疗 $j$ 与安慰剂的标准化得分统计量为

$$Z_{j,t}=\frac{\sqrt{n_t}(r_{j,t}-r_{0,t})}{\sqrt{2\bar r_{j,t}(1-\bar r_{j,t})}},\qquad
\bar r_{j,t}=\frac{r_{j,t}+r_{0,t}}{2}, \tag{6.16}$$

其中 $r_{j,t}=x_{j,t}/n_t$，$r_{0,t}=x_{0,t}/n_t$。这个标准误在零假设下无偏，因而与 6.4.2 估计部分用的 $s_{j,t}$ 不同。分阶段 p 值为 $p_{j,t}=1-\Phi(Z_{j,t})$。

本设计 $n_1=n_2=140$ 每组，$n=280$，权重 $w_1=w_2=\sqrt{140/280}=1/\sqrt2$。第一阶段不做假设检验，也没有约束性无效边界，所以

$$\alpha_1(0)=\alpha_1^*(0)=0,\quad \alpha_2(0)=\alpha_2^*(0)=0.025,\quad
\beta_1(0)=\beta_1^*(0)=1,\quad \beta_2(0)=\beta_2^*(0)=0.975.$$

第二阶段的临界值就是 $0.025$。第一阶段有一个**非约束性**的无效规则：只有 $p_{j,1}\le0.15$ 的治疗才有资格进入第二阶段；在合格治疗中选 p 值最小者，除非有压倒性的安全性顾虑。这个规则不参与临界值计算，所以违反它不会膨胀 FWER；它只影响功效与选择概率。

#### 闭检验与 Simes

三个元素假设，用闭检验控制 FWER。第一阶段下标集 $J_1$，第二阶段下标集 $J_2\subseteq J_1$ 是继续的治疗。每个阶段的交集假设 $H_I,I\subseteq J_t$ 用 Simes 检验，p 值由 (6.11) 给出。书中的图 6.2 画出了全部交集的分阶段 p 值定义；图 6.3 画出了「剂量探索 → 自适应设计 → 经典两组试验」的决策流。

Simes 在这里合法的原因是：多对一比较（Dunnett 型）的检验统计量有正的结构相关。书里也提醒，任何其他合法的水平 $\alpha$ 检验都可以用——加权 Bonferroni、Šidák、Dunnett、固定序列，甚至在同一阶段内或跨阶段混合使用（例如三重交集用趋势检验，二重交集用 Dunnett）。固定序列要谨慎：第一个假设不拒绝，后面就全停；只有在临床逻辑确实要求「全或无」时才用。

#### 运行特性：表 6.3

表 6.2 给出四个情景，以相对安慰剂的应答率差异表示；安慰剂应答率假定为 20%。

| 治疗 | 情景 0（全局零） | 情景 1 | 情景 2 | 情景 3 |
|---|---:|---:|---:|---:|
| 安慰剂 | 0 | 0 | 0 | 0 |
| 治疗 1 | 0 | 0.02 | 0.02 | 0.02 |
| 治疗 2 | 0 | 0.05 | 0.05 | 0.05 |
| 治疗 3 | 0 | 0.15 | 0.12 | 0.09 |

情景 1–3 的设计意图是「困难配置」：最佳治疗（治疗 3）与次佳（治疗 2）的差异只有最大差异的约 33%–55%，期中很容易选错。设计目标是情景 1 下以 90% 概率选中治疗 3 并拒绝其原假设。

表 6.3 是 1,000,000 次模拟的运行特性；每组每阶段 140 人。

| 情景 | 选中任一 | 选 T1 | 选 T2 | 选 T3 | 拒绝任一 | 拒 T1 | 拒 T2 | 拒 T3 | $E(N)$ |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 0 | 0.306 | 0.107 | 0.102 | 0.097 | 0.021 | 0.007 | 0.007 | 0.007 | 646 |
| 1 | 0.970 | 0.006 | 0.033 | 0.931 | 0.920 | 0.002 | 0.018 | 0.901 | 832 |
| 2 | 0.918 | 0.019 | 0.085 | 0.815 | 0.765 | 0.005 | 0.041 | 0.720 | 817 |
| 3 | 0.828 | 0.044 | 0.171 | 0.612 | 0.520 | 0.011 | 0.075 | 0.434 | 792 |

几个读法：

- **情景 0**：全局零假设下，选中任一治疗的概率是 0.306（不是 1），因为三个治疗都可能 $p>0.15$，试验因无效停止。拒绝任一原假设的概率是 0.021，低于 0.025；这是闭检验 + 非约束性无效规则的结果，说明 FWER 受控。
- **情景 1**：治疗 3 效应最大，选中概率 0.931，拒绝概率 0.901，接近 90% 的目标。
- **情景 2/3**：治疗 3 的效应从 0.15 降到 0.12、0.09，选中概率从 0.815 降到 0.612，拒绝概率从 0.720 降到 0.434。次佳治疗 2 的效应不变（0.05），所以选错的风险上升。
- **$E(N)$**：若继续，样本量是 $4\times140+2\times140=840$；若停止，是 $4\times140=560$。所以 $E(N)=560+280\times P(\text{继续})$。情景 1：$560+280\times0.970=831.6\approx832$；情景 0：$560+280\times0.306=645.7\approx646$。这个恒等式可以用来检查表 6.3 的 $E(N)$ 是否与选择概率一致。

我们的 R 脚本用 200,000 次模拟复算，结果与表 6.3 在蒙特卡洛误差内一致（见「案例复算」）。这也验证了：闭检验 + Simes + 非约束性无效规则的实现是正确的。

#### 数据分析：检验部分

假定第一阶段观察到安慰剂应答率 21%，治疗 1、2、3 分别为 22%、30%、36%，每组 140 人。按式 (6.16)：

$$p_{1,1}=0.419,\qquad p_{2,1}=0.032,\qquad p_{3,1}=0.0027.$$

这里有一个原书数值问题：用 21%/30%/36% 与 $n=140$ 代入 (6.16)，治疗 2 的 p 值是 $0.0420$，不是 $0.032$；治疗 1 的 $0.419$ 与治疗 3 的 $0.0027$ 都能对上。书中的后续计算全部基于 $0.032$，所以我们保留原书值，并在「原书问题记录」里说明。若改用 $0.0420$，组合检验的结论仍然是拒绝，但调整 p 值会从 $0.0033$ 变成约 $0.0045$。

期中综合疗效与安全性数据，假定基于安全性考虑选择**治疗 2**（尽管治疗 3 的 p 值更小）。第二阶段观察到安慰剂应答率 19%、治疗 2 为 31%，每组新增 140 人，得到 $p_{2,2}=0.0102$。

按图 6.2 的 Simes 定义：

| 交集 $I$ | 第一阶段 $p_{I,1}$ | 第二阶段 $p_{I,2}$ | 组合 $C(p_{I,1},p_{I,2})$ |
|---|---:|---:|---:|
| $H_{123}$ | $0.0081=3\times0.0027$ | 0.0102 | 0.0004 |
| $H_{12}$ | $0.0640=2\times0.0320$ | 0.0102 | 0.0033 |
| $H_{23}$ | $0.0054=2\times0.0027$ | 0.0102 | 0.0003 |
| $H_2$ | $0.0320$ | 0.0102 | 0.0016 |

四个组合 p 值都小于 $0.025$，所以所有包含 $H_2$ 的交集都被拒绝，$H_2$ 可以拒绝。$H_2$ 的多重性调整 p 值是四个组合 p 值的最大值：

$$\tilde p_2=\max(0.0004,0.0033,0.0003,0.0016)=0.0033.$$

注意 $H_{12}$ 的组合 p 值最大，因为它的第一阶段 Simes p 值 $0.0640$ 最大；这正是「调整 p 值取最大」的含义：一个假设要被拒绝，所有包含它的交集都要过，最难过的那关决定调整 p 值。

#### 数据分析：估计部分

用 6.4.2 的 (6.15) 计算治疗 2 与安慰剂应答率差的下界。第一阶段 $r_{2,1}=0.30$、$r_{0,1}=0.21$、$n_1=140$；第二阶段 $r_{2,2}=0.31$、$r_{0,2}=0.19$、$n_2=140$。取 Bonferroni 交集检验、$c=0.025$，解得

- 97.5% 多重性调整下界：$1.6\%$；
- 50% 下界（中位偏倚非正的点估计）：$6.1\%$；
- 未调整点估计：$10.5\%$；
- 若用 Šidák 代替 Bonferroni，50% 点估计为 $7.8\%$。

三个数要一起读：$10.5\%$ 是「把两阶段数据直接合并、不做多重性调整」的朴素估计，最高；$6.1\%$ 是 50% 下界，作为点估计使用，保守但比 $1.6\%$ 接近真实；$1.6\%$ 是 97.5% 下界，用于「疗效至少有多大」的推断。它们不是同一个东西，不能拿 $1.6\%$ 当点估计，也不能拿 $10.5\%$ 当置信下界。

#### 讨论：交集检验、期中决策与样本量

书里对设计的讨论按「交集检验 → 期中决策 → 样本量」展开：

- **交集检验**：Simes 合法，因为多对一比较有正相关；也可以用 Bonferroni、Šidák、Dunnett、固定序列或混合策略。固定序列在「第一个不拒绝就全停」的意义上很严格，只在临床逻辑确实要求层次结构时使用。
- **期中决策**：本设计不安排因拒绝/保留而停止；给定权重，等效信息分数固定，任何有效的 $\alpha$ 消耗函数都可以用。也可以显式加入无效边界，但那样无效边界就是约束性的；本设计用的是非约束性规则，即使违反也不膨胀 FWER。
- **样本量**：计划每组每阶段 140 人，不作样本量适应；由于权重预先给定，期中用非盲样本量重估调整第二阶段人数是直接的，且不膨胀 FWER。理论上还可以增加期中分析次数或增加治疗组，但后者可能让监管质疑试验的确证性质。
- **与条件错误率途径比较**：König et al. (2008) 对每个交集用 Dunnett 检验，期中只选一个治疗时，第二阶段用条件水平 $E(\varphi_{12}\mid X_{n_1})$ 的 z 检验。模拟显示条件错误率途径通常略更有功效，尤其当两个治疗同样有效且不止一个治疗继续时；但它依赖滋扰参数，只有渐近表达式，计算也更复杂。

### 6.5.2 亚组选择设计

#### 设计：全人群与亚组

靶向治疗的关键问题是：获益是在全人群 F，还是只在亚组 S？选错 S 会限制患者获得有效治疗；忽略 S 又可能因为获益在 F 中被稀释而错过。传统开发分三步：探索性生物标志物研究 → 独立 II 期再确认 → 两项 III 期确证。三阶段自适应设计把第 2、3 步合并，用期中分析确证或排除 S。

设计要点（Zuber et al., 2006；Brannath et al., 2007）：

- 两个治疗组：试验组 E、对照组 C；
- 终点是无进展生存（PFS），治疗效应用对数风险比 $\theta$ 度量；
- 假设 $H_j:\theta_j\le0$ 对 $K_j:\theta_j>0$，$j\in\{F,S\}$；
- 用分层对数秩统计量（按 S 与 $S^c$ 分层、跨层增广）检验 $H_F$，避免时间-事件数据在自适应设计中的 I 类错误膨胀（Bauer and Posch, 2004）；
- 三阶段加权逆正态组合，权重预先给定。

样本量与信息分数：

- 目标风险降低 23%（HR 0.77，E vs C）；F 的最终分析需要 918 个事件，S 中 640 个事件；
- 预计 1,200 名患者、3 年完成；
- 第一次期中约 170 个事件（信息分数 18.5%）；
- 第二次期中约 60% 信息分数，即 F 中 551 个事件（S 中 384 个）；
- 权重
  $$w_1=\sqrt{170/918},\qquad w_2=\sqrt{(551-170)/918},\qquad w_3=\sqrt{(918-551)/918}.$$

数值为 $w=(0.4303,0.6442,0.6323)$，$w_1^2+w_2^2+w_3^2=1$；累积信息分数 $(0.1852,0.6002,1)$。

#### 边界与检验

加权逆正态组合的停止边界等于经典成组序贯边界 $(l_t,u_t)$，累积信息分数 $f_t=\sum_{i\le t}w_i^2$。本研究选单侧 0.025 的 O'Brien-Fleming $\alpha$ 消耗函数，不设正式无效边界。上侧临界值

$$(u_1,u_2,u_3)=(4.970,2.644,1.984),$$

对应名义水平 $\alpha_t^*(0)=\Phi(-u_t)$，即 $(3.35\times10^{-7},0.004097,0.023628)$。R 脚本用 `mvtnorm` 验证：按相关结构 $\sqrt{f_i/f_j}$ 计算首次越过概率，三次分别为 $(3.35\times10^{-7},0.004096,0.020877)$，总和 $0.024973\approx0.025$。名义水平之和 $0.027725$ 大于 $0.025$，原因与 6.2.2 的例子相同。

分阶段 p 值基于累积对数秩得分的增量：

$$p_{j,1}=\Phi(U_{j,1}/\sqrt{V_{j,1}}),\qquad
p_{j,t}=\Phi\left(\frac{U_{j,t}-U_{j,t-1}}{\sqrt{V_{j,t}-V_{j,t-1}}}\right),\quad t=2,3,$$

其中 $V_{j,t}$ 是第 $t$ 阶段总体 $j$ 的观测 Fisher 信息量；$j=F$ 时用分层统计量。

第一阶段用 Simes 检验交集 $H_{FS}$：

$$p_{FS,1}=\min\{2\min(p_{F,1},p_{S,1}),\ \max(p_{F,1},p_{S,1})\}.$$

期中决策：

- 只有当 $H_{FS},H_F,H_S$ 都能在 $\alpha_1^*(0)$ 下拒绝时，才允许因优效而提前停止；
- 没有正式无效边界；用贝叶斯后验概率与预测功效决定继续 F、继续 S 还是因无效停止；
- 若继续 F，后续每个阶段的交集 $H_{FS}$ 都用 Simes；
- 若选 S，后续 $p_{FS,t}=p_{S,t}$（$t=2,3$），因为只检验 S；
- 若选 F 且在第二阶段只拒绝了一个元素假设，第三阶段继续检验剩下的那个。

书中的图 6.4 画出了完整决策流：外部数据 → 第一阶段（约 170 事件）→ 继续 F/S/停止 → 第二阶段（约 551 事件）→ 第三阶段（918 事件）。

#### 运行特性：表 6.4 与 6.5

表 6.4 比较三个设计在「获益只在 S」时的拒绝概率。三个设计是：

- **设计 1**：三阶段自适应亚组设计；
- **设计 2**：成组序贯，使用与设计 1 相同的无效准则，但始终入组 F，并把 $H_F,H_S$ 视为同等重要；
- **设计 3**：常规成组序贯，只看 F，忽略 S。

| S 患病率 | 效应（HR，S / $S^c$） | 设计 1 | 设计 2 | 设计 3 |
|---|---:|---:|---:|---:|
| 30% | 0.77 / 1.00 | 57% (9%) | 39% (14%) | 16% |
| 50% | 0.77 / 1.00 | 71% (24%) | 62% (38%) | 41% |
| 80% | 0.77 / 1.00 | 78% (50%) | 79% (70%) | 73% |

表中主数字是 S 中的拒绝概率，括号内是 $S^c$ 中的拒绝概率（设计 3 只看 F，只有一个数）。读法：

- 当获益只在 S、患病率 30% 时，设计 1 在 S 中的拒绝概率 57%，高于设计 2 的 39% 和设计 3 的 16%；在 $S^c$ 中的错误拒绝 9%，低于设计 2 的 14%。设计 1 在「找到正确亚组」和「不错误宣称全人群」两方面都更好。
- 患病率升高到 50%、80%，F 越来越被 S 主导，三个设计的差距缩小；80% 时设计 1 与设计 2 在 S 中几乎相同（78% vs 79%），但设计 1 在 $S^c$ 中的错误拒绝更低（50% vs 70%）。
- 若获益在全部患者（HR 0.77/0.77），三个设计的功效都在 87%–88%（书中未列表），差别不大。

表 6.5 给出第一阶段决策概率：因无效停止、继续 F、继续 S。

| S 患病率 | 效应（S / $S^c$） | 停止并保留 $H_{FS}$ | 继续 F | 继续 S |
|---|---:|---:|---:|---:|
| 30% | 1.00 / 1.00 | **50%** | 27% | 23% |
| 30% | 0.77 / 1.00 | 20% | 38% | **42%** |
| 30% | 0.77 / 0.77 | 8% | **85%** | 7% |
| 50% | 1.00 / 1.00 | **60%** | 24% | 16% |
| 50% | 0.77 / 1.00 | 15% | 45% | **40%** |
| 50% | 0.77 / 0.77 | 8% | **84%** | 8% |
| 80% | 1.00 / 1.00 | **65%** | 26% | 9% |
| 80% | 0.77 / 1.00 | 15% | 59% | **26%** |
| 80% | 0.77 / 0.77 | 10% | **81%** | 9% |

粗体是「给定真实状态下的理想决策」：全局零假设下停止；获益在全人群时继续 F；获益只在 S 时继续 S。几个观察：

- 全局零假设下，停止概率 50%–65%，不是 100%；这说明即使没有获益，仍有一定概率继续，这是功效与样本量的代价。
- 获益在全人群时，继续 F 的概率 81%–85%，决策很稳。
- 获益只在 S 时，继续 S 的概率只有 42%（30% 患病率）、40%（50%）、26%（80%）；相反，继续 F 的概率是 38%、45%、59%。**这是设计最不理想的地方**：明明只有 S 获益，却有相当概率选择 F。患病率越高，F 越接近 S，选 F 的代价看起来小一些，但错误宣称全人群的风险仍在。
- 患病率影响识别 S 的能力：S 越小，越难在期中把 S 与 F 区分开。

#### 讨论：时间-事件与决策准则

亚组选择设计与治疗选择设计共享大部分原则：交集检验的选择、组合函数与权重、期中时点、模拟评估。两个额外问题：

1. **时间-事件数据的检验统计量**：不能简单地把两阶段的 logrank 统计量相加；要用分层/增广统计量，避免 I 类错误膨胀。本设计按 S 与 $S^c$ 分层构造 $H_F$ 的检验。
2. **决策准则的复杂性**：本设计用贝叶斯后验概率与预测功效决定 F/S/停止；这些准则的细节书中略去，但强调要用广泛模拟来调节。表 6.4/6.5 只是 1,000 次模拟的精选结果，更多结果见 Zuber et al. (2006)。

---

## 6.6 讨论

本章聚焦自适应设计中的多重性与 I 类错误率控制，并简要讨论了估计偏倚。要点：

- **频率学派框架**：本章方法在构造上控制 FWER；贝叶斯自适应设计（如 ASTIN 试验）是另一条路，通常需要更广泛的模拟来确保算法与决策准则控制 I 类错误率。
- **估计**：中位数的保守估计容易构造（50% 置信下界）；均值的无偏估计难。某些选择规则下已有均值无偏估计，但通常伴随更大的均方误差；似然估计的偏倚在很多情形下不大，建议用模拟考察大小与 MSE。
- **运营与监管**：自适应设计对药品供应、包装、决策流程、期中信息处理的要求更高。要保持试验完整性，需要独立的数据监查委员会、与试验团队分离的分析团队，并尽可能让直接参与试验的人员对分析结果与适应决策保持盲态。
- **阶段间异质性**：不同阶段结果可能不一致，CHMP (2007) 要求提前计划并描述同质性评估策略。
- **优势**：更少患者选到最优方案、更高可靠性；调整进行中的试验以保证功效；决策信息更充分；减少无效剂量暴露；缩短开发时间。
- **障碍**：需要合适的统计方法控制 I 类错误率并校正估计偏倚；运营复杂；监管顾虑。
- **规划**：通常需要统计建模与模拟，在样本量、阶段、治疗组、消耗函数、假设数目与检验策略之间选择；不仅要比较运行特性，还要评估期中决策对治疗效应估计的影响。这些是 FDA 所谓「现代方案设计」的一部分。

---

## 案例复算

`code/chapter-06.R` 用 base R + `mvtnorm` 复算了本章的关键数字。运行环境：R 4.6.0，macOS。以下输出是本次运行的原样粘贴。

```text
R version 4.6.0 (2026-04-24) 

== 1. 式 (6.9) 相对样本量 r ==
   h   beta=0.2   beta=0.1
   2     0.6844     0.6725
   3     0.7779     0.7619
   4     0.8345     0.8169
   5     0.8720     0.8540
   6     0.8984     0.8805
h=3, beta=0.1 (90% power): r = 0.7619
h=3, beta=0.2 (80% power): r = 0.7779

== 2. 案例 6.5.1：由应答率复算第一阶段 p 值 ==
p1 = 0.4193  (原书 0.419)
p2 = 0.0420  (原书 0.032)
p3 = 0.0027  (原书 0.0027)

== 2b. 用原书 p 值复算 Simes 交集 p 值与组合检验 ==
        pI1    pI2      C
H123 0.0081 0.0102 0.0004
H12  0.0640 0.0102 0.0033
H13  0.0054 0.0102 0.0003
H23  0.0054 0.0102 0.0003
H1   0.4190 0.0102 0.0372
H2   0.0320 0.0102 0.0016
H3   0.0027 0.0102 0.0002
H2 的调整 p 值 = max(C over I containing H2) = 0.0033

== 3. 案例 6.5.1：应答率差的置信下界 ==
97.5% Bonferroni 下界: 0.0159 (原书 0.016)
97.5% Sidak 下界:      0.0172
50% Bonferroni 点估计:  0.0615 (原书 0.061)
50% Sidak 点估计:       0.0781 (原书 0.078)
未调整点估计:           0.1050 (原书 0.105)

== 4. 案例 6.5.2：权重与 OBF 边界 ==
w = (0.4303, 0.6442, 0.6323), sum(w^2) = 1.0000
累积信息分数 f = (0.1852, 0.6002, 1.0000)
名义 alpha: (0.000000, 0.004097, 0.023628)
各次消耗:   (0.000000, 0.004096, 0.020877)
总消耗:     0.024973

== 5. 朴素样本量重估的 I 类错误率 ==
alpha=0.05, n1=50, nmax/n1 -> Inf: 模拟 I 类错误 = 0.08017 (原书 0.07998)

== 6. 表 6.3 模拟（每种情形 200,000 次）==
格式：模拟值（原书表 6.3）
 scenario       sel_any          sel1          sel2          sel3       rej_any
        0 0.307 (0.306) 0.107 (0.107) 0.103 (0.102) 0.097 (0.097) 0.021 (0.021)
        1 0.970 (0.970) 0.006 (0.006) 0.033 (0.033) 0.931 (0.931) 0.920 (0.920)
        2 0.918 (0.918) 0.019 (0.019) 0.084 (0.085) 0.815 (0.815) 0.764 (0.765)
        3 0.828 (0.828) 0.044 (0.044) 0.172 (0.171) 0.612 (0.612) 0.517 (0.520)
          rej1          rej2          rej3        EN
 0.007 (0.007) 0.007 (0.007) 0.007 (0.007) 646 (646)
 0.002 (0.002) 0.017 (0.018) 0.901 (0.901) 832 (832)
 0.005 (0.005) 0.041 (0.041) 0.719 (0.720) 817 (817)
 0.010 (0.011) 0.074 (0.075) 0.433 (0.434) 792 (792)

== 完成 ==
```

逐段说明：

1. **第 1 段**：式 (6.9) 的 $r$。$h=3$ 时，90% 功效（$\beta=0.1$）给出 $0.7619$，与书中引用的 $0.762$ 一致；80% 功效（$\beta=0.2$）给出 $0.7779$。图 6.1 标题写的是 $\beta=0.2$，所以图中 $h=3$ 的曲线应在 $0.78$ 附近，而不是 $0.76$。这是原书的一处标注不一致，见「原书问题记录」。
2. **第 2 段**：由 21%/30%/36% 与 $n=140$ 按 (6.16) 复算，$p_1=0.4193$、$p_3=0.0027$ 与书一致；$p_2=0.0420$ 与书的 $0.032$ 不一致。第 2b 段用书的 $0.032$ 复算，四个组合 p 值 $0.0004,0.0033,0.0003,0.0016$ 与书完全一致，调整 p 值 $0.0033$ 也一致。这说明书中的后续计算内部自洽，问题只在 $p_{2,1}$ 这一个输入。
3. **第 3 段**：置信下界。97.5% Bonferroni $0.0159$（书 $1.6\%$）、50% Bonferroni $0.0615$（书 $6.1\%$）、50% Šidák $0.0781$（书 $7.8\%$）、未调整 $0.1050$（书 $10.5\%$），全部对上。
4. **第 4 段**：三阶段权重与 OBF 边界。名义水平之和 $0.027725$，但联合首次越过概率之和 $0.024973$，验证了 6.2.2 的解释。
5. **第 5 段**：朴素样本量重估的 I 类错误率。用独立增量表示模拟 500,000 次，得到 $0.08017$，与书中的 $0.07998$ 相差 $0.0002$，在蒙特卡洛误差内。
6. **第 6 段**：表 6.3 的 200,000 次模拟。选择概率、拒绝概率、$E(N)$ 都与原书 1,000,000 次模拟的结果在 $\pm0.003$ 内一致。这说明我们对设计规则（$p\le0.15$ 才合格、选最小 p、Simes 闭检验、等权逆正态组合、非约束性无效）的实现与原书一致。

**没有复算的部分**：表 6.4/6.5 的亚组选择模拟。原书用 1,000 次模拟，且决策准则（贝叶斯后验概率与预测功效）的细节未在本章给出，无法逐位复现。讲义只转述其结构与读法，不把表中的数字当作我们复算过的结果。

---

## 练习

<div class="exercise">
<div class="ex-num">练习 6.1　操作性无缝与推断性无缝</div>
<p>判断下列三种设计属于操作性无缝还是推断性无缝，并说明理由：</p>
<p>(a) 一项 II/III 期无缝试验，期中选一个剂量，最终分析只用 III 期阶段入组患者的数据。</p>
<p>(b) 同一项试验，最终分析把 II 期与 III 期阶段的数据合并，用逆正态组合检验。</p>
<p>(c) 一项确证性试验，期中根据非盲数据把样本量从每组 140 人调到 200 人，最终分析用全部患者的数据。</p>
<details><summary>展开答案</summary>
<div>
<p>(a) 操作性无缝。两个阶段在同一个方案下运行，但确证性推断只用第二阶段数据；第一阶段的数据不进入最终检验。</p>
<p>(b) 推断性无缝。最终检验同时使用调整前与调整后入组患者的数据，需要组合检验/条件错误函数来保证 FWER。</p>
<p>(c) 推断性无缝。样本量调整基于非盲期中数据，最终分析用全部患者；这是典型的自适应设计，需要处理「样本量依赖期中效应」带来的 I 类错误问题（见 6.2.3）。</p>
<p>关键区别不是「有没有期中分析」，而是「最终推断用不用第一阶段的数据」。</p>
</div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 6.2　表 6.1 的匹配</div>
<p>把下列三种做法与表 6.1 的膨胀来源匹配，并说出对应的控制技术：</p>
<p>(a) 每 6 个月做一次期中分析，若 $p<0.05$ 就提前宣布有效。</p>
<p>(b) 期中看到某治疗组效应好，就把其他组的患者改分配到该组，最终合并分析。</p>
<p>(c) 三个剂量、四个终点，期中选一个剂量继续，最终只检验该剂量的四个终点。</p>
<details><summary>展开答案</summary>
<div>
<p>(a) 重复检验 + 提前拒绝。控制技术：成组序贯设计、$\alpha$ 消耗函数；不能每次都用 0.05。</p>
<p>(b) 基于期中数据调整设计并合并两阶段数据。控制技术：组合检验（如逆正态）、条件错误函数；若用样本量重估，还要注意是基于滋扰参数还是观测效应。</p>
<p>(c) 多重假设 + 期中选择。控制技术：闭检验/门控；自适应闭合检验，把被丢弃的剂量假设保留，最终仍按最初的假设数做多重性调整。</p>
<p>实际试验往往同时有 (a)(b)(c)，需要把三类技术组合，而不是只选一种。</p>
</div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 6.3　名义水平与实际消耗</div>
<p>三次分析的信息分数为 $(0.1852,0.6002,1)$，上边界为 $(4.970,2.644,1.984)$。已知相关结构为 $\operatorname{Corr}(Z_i,Z_j)=\sqrt{f_i/f_j}$（$i\le j$）。</p>
<p>(a) 计算三个名义水平 $\alpha_t^*=\Phi(-u_t)$，并说明它们的和为什么大于 0.025。</p>
<p>(b) 用多元正态计算每次「首次越过」的概率，验证总和约为 0.025。</p>
<details><summary>展开答案</summary>
<div>
<p>(a) $\alpha^*=(3.35\times10^{-7},0.004097,0.023628)$，和 $0.027725$。名义水平是边际概率 $P_0(Z_t\ge u_t)$，没有扣掉「前面已经停止」的概率；三次事件不是互斥的，直接把边际概率相加会重复计算。</p>
<p>(b) 首次越过概率为 $(3.35\times10^{-7},0.004096,0.020877)$，总和 $0.024973$。最后一次从 $0.023628$ 降到 $0.020877$，因为要减去「前一次已经越过 $u_2$」的那部分。R 脚本第 4 段用 `mvtnorm` 复算了这个结果。</p>
<p>结论：判断是否控制 $\alpha$ 要看联合分布下的首次越过概率，不能看名义水平之和。</p>
</div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 6.4　样本量公式</div>
<p>单侧 $\alpha=0.025$、功效 $1-\beta=0.9$、目标差异 $\Delta=1$、历史标准差 $\sigma_0=2$，两组等样本量。</p>
<p>(a) 用式 (6.5) 计算每组样本量 $n$。</p>
<p>(b) 若期中每组 $n_1=qn$（$q=0.5$）时发现 $s_1^2=6>\sigma_0^2=4$，应如何调整？调整后每组大约多少人？</p>
<details><summary>展开答案</summary>
<div>
<p>(a) $n=\lceil 2[(\Phi^{-1}(0.975)+\Phi^{-1}(0.9))\times2/1]^2\rceil=\lceil 2[(1.960+1.282)\times2]^2\rceil=\lceil 2\times(6.483)^2\rceil=\lceil 84.06\rceil=85$。每组 85 人。</p>
<p>(b) 用 $s_1^2=6$ 替代 $\sigma_0^2=4$，重算 $n'=\lceil 2[(3.242)\times\sqrt6/1]^2\rceil=\lceil 2\times(7.941)^2\rceil=\lceil 126.1\rceil=127$。因为 $127>85$，每组增加到 127 人。注意这是基于滋扰参数的调整，I 类错误率的影响很小；若基于观察到的治疗效应调整，问题就大得多。</p>
</div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 6.5　朴素样本量重估</div>
<p>两阶段、$\sigma=1$ 已知、双侧 $\alpha=0.05$、目标功效 0.8。第一阶段每组 $n_1=50$，观察到 $\hat\delta_1=0.2$。用 $\hat\delta_1$ 替代目标差异重算每组样本量 $N$（不设上限）。</p>
<p>(a) 计算 $N$。</p>
<p>(b) 解释为什么这个程序在 $\delta=0$ 时 I 类错误率会高于 0.05。</p>
<details><summary>展开答案</summary>
<div>
<p>(a) $N=2[(\Phi^{-1}(0.975)+\Phi^{-1}(0.8))/\hat\delta_1]^2=2[(1.960+0.842)/0.2]^2=2\times(14.01)^2=392.5$，向上取整约 393 人每组。</p>
<p>(b) $N$ 是 $\hat\delta_1$ 的函数：$\hat\delta_1$ 大，$N$ 小；$\hat\delta_1$ 小，$N$ 大。最终统计量又用了包含 $\hat\delta_1$ 的合并数据。条件在「$\hat\delta_1$ 恰好较大」的试验里，最终结果被同一批有利数据推高，而样本量没有惩罚这种偶然。用独立增量表示，$Z_N=(\sqrt{n_1}Z_1+\sqrt{N-n_1}Z_2)/\sqrt N$，$N$ 依赖 $|Z_1|$，所以 $Z_N$ 在零假设下不再是标准正态。书中在 $n_{\max}/n_1\to\infty$ 时给出 $0.07998$；R 脚本模拟得到 $0.08017$。</p>
</div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 6.6　组合检验与条件错误</div>
<p>取 $p_1=0.04$、$p_2=0.01$、等权重 $w_1=w_2=1/\sqrt2$、$c=0.025$。</p>
<p>(a) 计算逆正态组合 p 值 $C$，判断是否拒绝。</p>
<p>(b) 计算乘积组合 $p_1p_2$，判断是否拒绝。</p>
<p>(c) 求条件错误阈值 $A(p_1)$，并解释它的含义。</p>
<details><summary>展开答案</summary>
<div>
<p>(a) $\Phi^{-1}(0.96)=1.751$，$\Phi^{-1}(0.99)=2.326$，$C=1-\Phi((1.751+2.326)/\sqrt2)=1-\Phi(2.883)=0.00197<0.025$，拒绝。</p>
<p>(b) $p_1p_2=0.0004<0.025$，也拒绝。两种组合在这个点都拒绝，但拒绝域形状不同。</p>
<p>(c) 解 $C(p_1,p_2)=0.025$：$w_1z_1+w_2z_2=\Phi^{-1}(0.975)=1.960$，$z_2=(1.960-0.707\times1.751)/0.707=1.021$，$A(p_1)=1-\Phi(1.021)=0.154$。含义：看到 $p_1=0.04$ 后，第二阶段只要 $p_2\le0.154$ 就能在总水平 0.025 下拒绝；这是期中后剩余的 $\alpha$ 预算。</p>
</div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 6.7　p-clud 的边界</div>
<p>(a) 证明：若 $p_1,p_2$ 在零假设下独立且服从 $U(0,1)$，则它们满足 p-clud。</p>
<p>(b) 举一个第二阶段重复使用第一阶段患者数据的例子，说明 p-clud 可能失效。</p>
<details><summary>展开答案</summary>
<div>
<p>(a) 对 $u\in[0,1]$，$P(p_1\le u)=u$；给定 $p_1$，$p_2$ 仍服从 $U(0,1)$，所以 $P(p_2\le u\mid p_1)=u$。两个不等式都取等号。</p>
<p>(b) 例如第一阶段用全部 $n_1$ 人算 $p_1$，第二阶段不招新人，而是把同一批人重新分组/重新算一个「第二阶段 p 值」$p_2$。给定 $p_1$ 后，$p_2$ 与 $p_1$ 高度相关，且条件分布不再随机大于均匀分布；极端情况下 $p_2=p_1$，$P(p_2\le u\mid p_1)=I\{p_1\le u\}$，当 $p_1>u$ 时为 0，看似满足，但当 $p_1\le u$ 时为 1，平均下来仍可能出问题；更常见的是 $p_2$ 条件分布偏向小值，使 $P(p_2\le u\mid p_1)>u$。总之，p-clud 要求第二阶段的数据在零假设下「新」，重复使用旧数据会破坏这个条件。</p>
</div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 6.8　自适应闭合检验</div>
<p>三个治疗的第一阶段 p 值为 $p_{1,1}=0.419$、$p_{2,1}=0.032$、$p_{3,1}=0.0027$。期中选治疗 2，第二阶段 $p_{2,2}=0.0102$。交集用 Simes，组合用等权逆正态，$c=0.025$。</p>
<p>(a) 计算包含 $H_2$ 的四个交集的 Simes p 值。</p>
<p>(b) 计算四个组合 p 值与 $H_2$ 的调整 p 值，判断能否拒绝 $H_2$。</p>
<details><summary>展开答案</summary>
<div>
<p>(a) $p_{123,1}=\min(3\times0.0027,1.5\times0.032,0.419)=0.0081$；$p_{12,1}=\min(2\times0.032,0.419)=0.0640$；$p_{23,1}=\min(2\times0.0027,0.032)=0.0054$；$p_{2,1}=0.0320$。</p>
<p>(b) 组合 p 值分别为 $0.0004,0.0033,0.0003,0.0016$。调整 p 值取最大 $0.0033<0.025$，拒绝 $H_2$。注意 $H_{12}$ 是「最难过的一关」，因为它的第一阶段 Simes p 值最大。</p>
</div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 6.9　三个估计数</div>
<p>案例 6.5.1 给出：未调整点估计 $10.5\%$、50% 下界 $6.1\%$、97.5% 下界 $1.6\%$。回答：</p>
<p>(a) 哪个适合作为「疗效点估计」？为什么？</p>
<p>(b) 哪个适合作为「疗效至少有多大」的推断？为什么？</p>
<p>(c) 为什么未调整估计最高？它偏在哪里？</p>
<details><summary>展开答案</summary>
<div>
<p>(a) 50% 下界 $6.1\%$ 常作为中位偏倚非正的保守点估计。它不是均值无偏，但比未调整估计更不容易高估。</p>
<p>(b) 97.5% 下界 $1.6\%$ 用于「至少有多大」的推断；它同时处理了多重性与选择，覆盖概率约 97.5%。</p>
<p>(c) 未调整估计 $10.5\%$ 直接把两阶段数据合并，没有对「期中选了效应较好的治疗」做惩罚。选择偏倚使被选中治疗的合并估计偏高；此外，若样本量调整依赖期中效应，还会有额外的偏倚。FWER 控制不等于估计无偏。</p>
</div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 6.10　亚组设计的决策边界</div>
<p>表 6.5 中，S 患病率 30%、真实效应为 S 中 HR 0.77、$S^c$ 中 HR 1.00 时，第一阶段决策概率为：停止 20%、继续 F 38%、继续 S 42%。</p>
<p>(a) 解释为什么「继续 F」在这个真实状态下是不理想的决策。</p>
<p>(b) 若患病率升到 80%，同样真实状态下继续 F 的概率变成 59%，继续 S 变成 26%。这个变化说明什么？</p>
<p>(c) 用表 6.3 的 $E(N)$ 恒等式，验证情景 2 的 $E(N)=817$。</p>
<details><summary>展开答案</summary>
<div>
<p>(a) 真实获益只在 S，$S^c$ 无效。继续 F 意味着最终主要检验放在全人群，效应被 $S^c$ 中的零效应稀释，功效下降；即使最终拒绝，也可能错误地宣称全人群获益。理想决策是继续 S。</p>
<p>(b) 患病率越高，F 越接近 S，F 中的效应稀释越少，所以「继续 F」看起来代价较小，决策概率上升；但这不等于 F 就是正确的目标人群。设计在高患病率下更难区分 F 与 S，这是识别能力的限制，不是 F 变得更正确。</p>
<p>(c) $E(N)=4\times140+2\times140\times P(\text{继续})=560+280\times0.918=560+257.0=817.0\approx817$。这个恒等式假设继续时第二阶段两组各 140 人、停止时只有第一阶段四组；与表 6.3 一致。</p>
</div>
</details>
</div>

---

## 英汉术语

| 中文 | English | 说明 |
|---|---|---|
| 自适应无缝设计 | adaptive seamless design (ASD) | 把多个传统试验的目标合并，允许期中调整 |
| 操作性无缝设计 | operational seamless design | 分阶段运行，但确证性推断只用第二阶段数据 |
| 推断性自适应无缝设计 | inferential adaptive seamless design | 最终分析合并调整前后入组患者的数据 |
| 成组序贯设计 | group sequential design | 按信息时间进行多次分析，用停止边界控制错误率 |
| 信息量 / 信息分数 | information / information fraction | $I_t$ / $f_t=I_t/I_k$ |
| $\alpha$ 消耗函数 | alpha spending function | $a(y)$，累计消耗的 $\alpha$ |
| 名义水平 | nominal level | $\alpha_t^*=\Phi(-u_t)$，边际拒绝概率 |
| 实际消耗水平 | actual spent level | $\alpha_t(0)$，首次越过的概率 |
| 约束性无效边界 | binding futility boundary | 参与边界计算，违反会膨胀 FWER |
| 非约束性无效边界 | non-binding futility boundary | 不参与边界计算，违反不膨胀 FWER |
| 样本量重估 | sample size re-estimation | 期中根据数据调整样本量 |
| 盲态 / 非盲态 | blinded / unblinded | 是否知道治疗分配 |
| 滋扰参数 | nuisance parameter | 方差等不直接关心的参数 |
| 组合检验 | combination test | 用组合函数合并各阶段 p 值 |
| 组合函数 | combination function | $C(p_1,\dots,p_t)$ |
| p-clud | p-clud | 各阶段 p 值在零假设下不系统偏小 |
| 乘积组合 | product combination | $C=p_1p_2$ |
| 加权逆正态组合 | weighted inverse normal combination | $1-\Phi(\sum w_t\Phi^{-1}(1-p_t))$ |
| 条件错误函数 | conditional error function | $A(p_1)=P(\text{拒绝}\mid p_1)$ |
| 条件错误率 | conditional error rate | 给定期中数据的剩余 I 类错误预算 |
| 自适应闭合检验 | adaptive closed test | 闭检验 + 组合检验/条件错误 |
| 交集假设 | intersection hypothesis | $H_I=\bigcap_{j\in I}H_j$ |
| Simes 检验 | Simes test | 基于排序 p 值的交集检验 |
| 治疗选择 | treatment selection | 期中选治疗组进入第二阶段 |
| 亚组选择 | subpopulation selection | 期中选 S 或 F 继续 |
| 选择偏倚 | selection bias | 被选中假设的估计偏高 |
| 中位偏倚 | median bias | 50% 置信下界的保守性 |
| 同时置信区间 | simultaneous confidence interval | 覆盖全部参数的概率受控 |
| 预测功效 | predictive power | 基于后验预测的试验成功概率 |
| 数据监查委员会 | Data Monitoring Committee (DMC) | 独立审阅期中数据 |

## 易错点

1. **把名义水平之和当成总 $\alpha$。** 名义水平是边际概率，事件不互斥；要看联合分布下的首次越过概率。6.2.2 的例子：名义和 $0.0277$，实际 $0.0250$。

2. **把非约束性无效停止当成约束性。** 6.5.1 的 $p\le0.15$ 规则不参与临界值计算，违反它不膨胀 FWER；若把它写进边界计算，就变成约束性，必须遵守，否则 FWER 可能失控。

3. **期中改变权重。** 逆正态组合的权重必须预先规定；看到数据再调权重会破坏 p-clud，FWER 不再受控。

4. **以为组合检验自动处理多重性。** 组合检验处理的是「同一假设的重复检验」；多个假设还需要闭检验/门控。6.4 的自适应闭合检验才是两者结合。

5. **把被丢弃假设的第二阶段 p 值设为 0。** 正确值是 1（$I\in\mathcal J_B$）；混合交集用 $p_{I\cap J_2,2}$。设 0 会把「没有证据」当成「拒绝」，严重膨胀 FWER。

6. **只对继续的组数做多重性调整。** 最终分析仍要按最初的 $h$ 个假设计算；把 $h$ 改成「继续的组数」会低估多重性。

7. **把 FWER 控制当成估计无偏。** 自适应设计可以强控制 FWER，同时合并样本的 MLE 有偏；估计要用 6.4.2 的方法，或至少报告 50% 下界与敏感性分析。

8. **用朴素样本量重估。** 基于观测效应重估样本量会把 $\alpha=0.05$ 推到约 $0.08$；要么用基于滋扰参数的调整，要么用组合检验/条件错误函数。

9. **在时间-事件数据上直接相加两阶段 logrank。** 会膨胀 I 类错误；要用分层/增广统计量，或确保第二阶段数据独立。

10. **把 50% 下界当成 95% 下界。** 50% 下界是点估计（中位偏倚非正），97.5% 下界才是「至少有多大」的推断；两者不能混用。

11. **以为自适应设计一定比固定设计好。** Tsiatis-Mehta 表明，对给定的样本量调整规则，总存在更有功效的成组序贯策略；自适应设计的优势要在具体情景下用模拟比较。

12. **忽略运营偏倚。** 期中结果泄露、药品供应、包装、决策流程都会影响试验完整性；统计方法正确不等于试验可信。

## 原书问题记录

| # | 位置 | 问题 | 处理 |
|---|---|---|---|
| 1 | 6.2.4 节，式 (6.9)，印刷页 210 | 正文说「图 6.1 给出 $h$ 取若干值时的相对样本量 $r$（$\alpha=0.025$，$\beta=0.2$）」，随后引用 $r=0.762$。按式 (6.9)，$h=3$、$\alpha=0.025$、$\beta=0.2$ 给出 $0.7779$；$r=0.7619$ 对应 $\beta=0.1$（90% 功效）。同一页的模拟 $r^*=0.695$ 也是 90% 功效。 | 数值/标注不一致。讲义图 6.1 同时画 80% 与 90% 两条参考曲线，并注明正文的 $0.762$ 对应 90% 功效；R 输出第 1 段可复现两个值。 |
| 2 | 6.5.1 节，印刷页 226 | 正文给出第一阶段应答率 21%、22%、30%、36%，每组 140 人，并称 $p_{1,1}=0.419$、$p_{2,1}=0.032$、$p_{3,1}=0.0027$。按式 (6.16) 复算，$p_1=0.4193$、$p_3=0.0027$ 与书一致，但 $p_2=0.0420$，不是 $0.032$。 | 单点数值不一致。书中的后续组合 p 值（$0.0004,0.0033,0.0003,0.0016$）与调整 p 值 $0.0033$ 全部基于 $0.032$，内部自洽；讲义保留原书值并标注差异。若改用 $0.0420$，调整 p 值约 $0.0045$，结论仍为拒绝。R 输出第 2 段可复现。 |
| 3 | 6.5.2 节，印刷页 231 | 书中给出 OBF 上边界 $(4.970,2.644,1.984)$，并称单侧 0.025。按信息分数 $(0.1852,0.6002,1)$ 与相关结构计算，首次越过概率总和为 $0.024973$，与 0.025 相符；名义水平之和 $0.027725$ 大于 0.025，这是正常的边际/联合差异，不是错误。 | 已核验，记录在此供读者对照。R 输出第 4 段。 |
| 4 | 6.5.1 节，表 6.3，印刷页 225 | 书中用 1,000,000 次模拟；本讲义用 200,000 次模拟复算，选择/拒绝概率与 $E(N)$ 在蒙特卡洛误差内一致。 | 不是原书问题，是复算说明。R 输出第 6 段。 |

## 复习清单

- [ ] 我能用一句话区分操作性无缝与推断性无缝，并各举一个例子。
- [ ] 我能列出表 6.1 的三类膨胀来源与对应控制技术。
- [ ] 我能写出成组序贯的 $E(Z_t)$、$\operatorname{Cov}(Z_t,Z_{t'})$ 与停止边界规则。
- [ ] 我能解释名义水平 $\alpha_t^*$ 与实际消耗 $\alpha_t(0)$ 的区别，并说明名义和为什么可以大于总 $\alpha$。
- [ ] 我能解释 $\alpha$ 消耗函数什么时候失效（下一次分析时点依赖观察效应）。
- [ ] 我能区分约束性与非约束性无效边界，并说明违反后果。
- [ ] 我能写出式 (6.5) 并计算给定 $\alpha,\beta,\Delta,\sigma_0$ 的样本量。
- [ ] 我能解释基于滋扰参数的样本量调整为什么近似有效，基于观测效应的调整为什么会膨胀。
- [ ] 我能写出 $s_{\text{tot},1}^2$ 与 $s_{\text{adj},1}^2$，并说明各自在什么假设下无偏。
- [ ] 我能复述朴素样本量重估的膨胀机制，并说出 $0.07998$ 的条件。
- [ ] 我能写出组合检验的 p-clud 条件，并解释为什么独立阶段的 p 值满足它。
- [ ] 我能写出乘积与加权逆正态组合函数，并手算 $p_1=0.032,p_2=0.0102$ 的 $C=0.0016$。
- [ ] 我能说明逆正态组合与成组序贯的对应关系（$\sqrt{I_1/I_2}=w_1$）。
- [ ] 我能写出条件错误函数 $A(p_1)$ 的分段定义，并解释「剩余 $\alpha$ 预算」。
- [ ] 我能复述 Müller-Schäfer 的条件错误率方法及其滋扰参数困难。
- [ ] 我能写出自适应闭合检验的三类交集 $\mathcal J_A,\mathcal J_B,\mathcal J_C$ 与 (6.10) 的赋值规则。
- [ ] 我能用 Bonferroni、Šidák、Simes 计算交集 p 值，并说明治疗选择案例为什么用 Simes。
- [ ] 我能复算案例 6.5.1 的四个组合 p 值与调整 p 值 $0.0033$。
- [ ] 我能解释 97.5% 下界 $1.6\%$、50% 下界 $6.1\%$、未调整 $10.5\%$ 的区别。
- [ ] 我能说明自适应设计中单变量偏倚与选择偏倚的区别。
- [ ] 我能复述治疗选择设计的运行特性表 6.3，并用 $E(N)=560+280P(\text{继续})$ 验证。
- [ ] 我能复述亚组选择设计的三阶段结构、权重与 OBF 边界。
- [ ] 我能解释表 6.4/6.5 中「获益只在 S」时的理想决策与现实概率的差距。
- [ ] 我能说出至少三条自适应设计的运营/监管要求。
- [ ] 我能识别本章的常见错误，尤其是「名义和」「p=0」「只按继续组数调整」「FWER 等于无偏」。

> **下一讲**：[第 7 章　药物基因组学微阵列实验的设计与分析](07-microarray.html) —— 当一次实验同时检验成千上万个基因时，多重性不再是「几个终点」的问题；基因与亚组两重多重性、置换检验为什么可能失效，以及一个 proof-of-concept 微阵列实验。


