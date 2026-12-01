# 第 6 章　自适应成组序贯检验

> 第一部分把「期中分析」当作**预先排好的检查点**：检查几次、每次多少信息、边界多高，都在揭盲前定死。第二部分换一个问题：如果期中数据告诉我们「原先的效应假设不现实」，能不能**改设计**——最典型的是改样本量——而 I 类错误仍然不超过 $\alpha$？
>
> 两条历史路线给出同一个答案。Bauer 与 Köhne（1994）把两阶段的 $p$ 值用一个**组合函数**乘起来；Proschan 与 Hunsberger（1995）则预先规定一个**条件错误函数** $A(p_1)$，第二阶段只要 $p_2\le A(p_1)$ 就拒绝。形式不同，底层是同一条**条件不变性原理**：只要第二阶段统计量在给定期中数据后的条件原假设分布是固定的，任何样本量调整规则都不会破坏水平。
>
> **页码说明**：据 EPUB 目录，第 6 章起于印刷页 193；下一章（第 7 章）起于印刷页 237。目录未给章末页，未用 PDF 复核；本书只有 EPUB，不做「PDF 页 = 印刷页 + 23」的换算。
>
> **阅读建议**：6.1 的原理一节是全书第二部分的枢纽，务必先读懂「条件分布不变 ⇒ 与期中数据独立」。6.2 的 Fisher 乘积检验可以用纸笔算；6.2.4 的反正态组合是实际最常用的方法，与第一部分的成组序贯边界一一对应。6.3 的条件错误函数与 6.2 是同一块硬币的两面，读到 6.3.2 时回头对照图 6.2 会轻松很多。

## 学习目标

学完这一讲，你应该能：

1. 复述**条件不变性原理**：为什么把第二阶段统计量变换成条件均匀的 $p_2$（或标准正态 $Z_2$）之后，任何数据驱动的设计修改都不影响 I 类错误；
2. 写出两阶段组合检验的四个要素——组合函数 $C(p_1,p_2)$、早期拒绝界 $\alpha_1$、无效界 $\alpha_0$、最终临界值 $c$——以及水平条件 (6.1)；
3. 说明 **p-clud** 条件 (6.2) 的含义，并解释为什么「保守的逐阶段检验」仍然安全；
4. 推导 Fisher 乘积检验的 $\chi^2_4$ 分布、临界值 $c_\alpha$ (6.3) 与水平条件 (6.4)，并复算 $\alpha=0.05,\alpha_0=0.50$ 时 $\alpha_1=0.0233$；
5. 解释**非随机截尾**：为什么 Fisher 乘积检验在 $p_1\le c_\alpha$ 时可以提前拒绝；
6. 读懂表 6.1 与表 6.2 的两种设计哲学——固定 $c=c_\alpha$ 调 $\alpha_1$，或固定 $\alpha_1=\alpha_2=\alpha^*$；
7. 写出加权 Fisher 的组合函数 $p_1p_2^w$、水平条件 (6.5)/(6.6)，并复算 $w=1.5,\alpha=0.025,\alpha_0=0.70$ 时 $\alpha_1=0.00622$、$d=0.00064$；
8. 写出反正态组合函数 (6.7)、证明它与两阶段成组序贯检验的等价性，并由 (6.8) 复算 $\alpha=0.05,\alpha_0=0.50$ 时 $\alpha_1=0.00443$；
9. 说明「重尾」性质为什么使 Fisher 乘积检验更容易出现两个阶段 $p$ 值矛盾、而反正态组合较少；
10. 写出加权 $z$ 统计量、冻结权重 $w_k$ 的含义，解释样本量调整后为什么会有「错权」，并复算 rpact 数值例的组合统计量 $1.987$；
11. 说明功率损失在 $\tilde n_2/n_1\in[1/4,4]$ 内小于约 3%，以及「非约束无效界」对 I/II 类错误的不同影响；
12. 写出条件错误函数的水平条件 (6.9)、圆形条件错误函数 (6.10)，并复算表 6.4 的 $\alpha_1=0.0255$；
13. 说明组合检验与条件错误函数的等价关系：$A(p_1)=\max\{p_2:C(p_1,p_2)\le c\}$；
14. 复述 **CRP 原则** (6.14)，解释它为什么允许「未预见的期中分析」与随机的中期样本量；
15. 推导 I 类错误最大化方法的关键结论 $A_{\max}(z_1;u)$ 与 $\operatorname{Err}_{\max}(u)=1-\Phi(u)+\tfrac14e^{-u^2/2}$，并复算 $\tilde u=2.0537$、$\operatorname{Err}_{\max}(1.96)=0.062$；
16. 说明双侧自适应检验为什么要把 $\alpha$ 分给两个单侧假设、拒绝域不相交的三个条件 (6.16)–(6.18)，以及 Fisher 乘积检验为何需要额外约束；
17. 写出多阶段反正态组合 (6.21)/(6.22) 与 Fisher 多阶段水平 (6.23)，并复算递归组合 $p_1=0.08\Rightarrow$ 第二阶段阈值 $0.0475$。

## 先修检查

第 6 章把第一部分的正态积分、边界与 $p$ 值全部用上，并且第一次引入「按数据改设计」。下面几项不熟，读 6.2 会卡住。

| 概念 | 在哪讲过 | 一句话回顾 |
|---|---|---|
| 典范联合分布 | 第 1 章 1.2 节 | $Z_k^*$ 的相关系数 $\sqrt{t_i/t_j}$；独立增量 |
| 递归积分 | 第 1 章 1.4 节 | 多维正态矩形概率化为一元积分递推 |
| OF / Pocock 边界与 IF | 第 2 章 2.1 节 | OF 末阶段接近 $\alpha$，Pocock 各阶段相同；IF $>1$ |
| 无效边界：约束与非约束 | 第 2 章 2.4 节 | 约束性无效界参与水平计算；非约束性不参与 |
| $\alpha$ 消耗 | 第 3 章 3.3 节 | 按实际信息分数花 $\alpha$；可处理不规则期中时点 |
| 重复置信区间与 $p$ 值 | 第 4 章 | 样本空间排序；成组序贯 $p$ 值不是单阶段 $p$ 值 |
| 卡方分布 | 数理统计 | 若 $U\sim\mathrm{Unif}(0,1)$，则 $-2\ln U\sim\chi^2_2$ |
| 二元正态 CDF | 数理统计 | $F(x,y;\rho)=P(X\le x,Y\le y)$；矩形概率可相减 |
| 条件期望与独立性 | 数理统计 | $E[E(\varphi\mid X)]=E(\varphi)$；条件分布不依赖 $X$ 则独立 |

**建议**：先确认两个事实：(i) 若 $p_1,p_2$ 独立且均匀，则 $p_1p_2$ 的拒绝界由 $\chi^2_4$ 给出；(ii) 对反正态组合，$w_1Z_1+w_2Z_2$ 在 $w_1^2+w_2^2=1$ 时仍是标准正态。这两条是整章计算的骨架。

## 6.0　从「固定检查点」到「可改设计」

### 6.0.1　问题出在效应假设

固定样本量和经典成组序贯设计都要先指定一个**用于功效计算的效应** $\delta$。这个 $\delta$ 往往来自历史试验或预试验；如果经验不足，它可能偏离真实效应很远。效应高估，试验功效不足；效应低估，样本量过大、统计显著却临床意义有限。

一个自然的想法是：**在期中分析时用非盲数据重新估计效应，再决定第二阶段的样本量。** 但一旦样本量依赖于期中数据，经典的 $z$ 检验就不再保持水平——因为最终的检验统计量分布已经随「你会不会加样本」而改变。

### 6.0.2　盲态重估与非盲重估

- **盲态样本量重估**（internal pilot design）：只看滋扰参数（方差、总缓解率、总生存模式），不揭盲、不算效应。第 5 章末尾的 COPD 例子就是这种。它不改变检验统计量的分布，因此不涉及本章的组合检验。
- **非盲样本量重估**：在期中看治疗效应，据此改样本量。这时必须使用组合检验或条件错误函数，才能在不限制调整规则的前提下控制 I 类错误。

本章只讨论后者。原书明确把盲态重估排除在方法主体之外，但在第 5 章已给出一个计数数据的完整例子。

### 6.0.3　两个独立队列的假定

本章的标准设定是：第一阶段与第二阶段的数据来自**相互独立的患者队列**；第二阶段的统计量只用期中之后入组的患者。第一阶段的观测可以用于任何设计决策，但不会进入第二阶段的检验统计量。

这个假定让「给定期中数据后，第二阶段的原假设分布已知」成为可能。后续章节会讨论如何放宽（例如第二阶段沿用第一阶段患者、或分期数据合并）。

## 6.1　条件不变性原理

### 6.1.1　原理的陈述

设要检验单侧原假设 $H_0$（例如试验治疗不优于对照）。试验分两个序贯阶段：

1. 第一阶段设计预先固定，期中分析时观察到第一阶段的全部数据；
2. 根据这些数据和外部信息，选定第二阶段的设计特征（样本量、检验、甚至假设）；
3. 第二阶段入组独立的新患者，计算检验统计量 $T_2$。

由于第二阶段的设计是数据驱动的，$T_2$ 在 $H_0$ 下的**无条件**分布会依赖期中数据和调整规则。但如果我们能把 $T_2$ 变换为一个统计量 $p_2$（或 $Z_2$），使得

\[
p_2\mid(\text{期中数据},\text{第二阶段设计})\;\sim\;\mathrm{Unif}(0,1)
\quad\text{在 }H_0\text{ 下},
\tag{6.1a}
\]

那么 $p_2$ 与期中数据**随机独立**，其联合分布与调整规则无关。于是可以只用「期中数据 + $p_2$」指定一个水平 $\alpha$ 的拒绝域，而不管调整规则长什么样。这就是**条件不变性原理**（conditional invariance principle）。

若 $T_2$ 是均值为 0、标准误 $\sigma_{T_2}$ 已知的正态统计量，标准化 $Z_2=T_2/\sigma_{T_2}$ 就得到条件标准正态，同样满足不变性。

> **直观理解**：把第二阶段压缩成一张「在 $H_0$ 下永远均匀的彩票」。无论你在期中怎么改设计，这张彩票的点数分布都不变；因此把彩票与期中数据按预先规定的规则组合，抽奖的总体中奖率就不会被你改动。

### 6.1.2　p-clud：允许保守

精确的条件均匀有时做不到（例如离散数据、未知滋扰参数）。只要在 $H_0$ 下

\[
P_{H_0}(p_1\le u)\le u
\quad\text{且}\quad
P_{H_0}(p_2\le u\mid p_1=v)\le u
\quad\text{对所有 }0\le u,v\le 1,
\tag{6.2}
\]

就足以控制水平。Brannath 等（2002）称此性质为 **p-clud**（probability of concluding under the null is dominated）。逐阶段使用保守检验、两阶段队列独立，就满足 (6.2)。

这意味着：**你不需要精确知道第二阶段 $p$ 值的分布，只需要它不会比均匀分布更「容易显著」。** 这为后面把方法用到 $t$ 检验、二项检验、log-rank 检验留下了余地。

### 6.1.3　调整规则可以任意复杂

条件不变性原理最反直觉的结论是：**调整规则不需要预先指定，也不需要可测。** 你可以在期中根据数据、外部信息、专家意见甚至委员会情绪决定样本量；只要第二阶段的检验统计量在给定这些信息后条件均匀，水平就受控。

这也解释了为什么组合检验能处理「样本量是随机数」的情形：随机性已经被条件化掉了。

## 6.2　组合检验

组合检验把两个阶段的 $p$ 值用一个预先规定的函数合并：

\[
C(p_1,p_2),
\]

并要求 $C$ 对两个变元都不降、对 $p_2$ 连续。设计还包括：

- 早期拒绝界 $\alpha_1$：若 $p_1\le\alpha_1$，第一阶段即拒绝 $H_0$；
- 无效界 $\alpha_0$：若 $p_1\ge\alpha_0$，第一阶段接受 $H_0$（因无效停止）；
- 最终临界值 $c$：若 $\alpha_1<p_1<\alpha_0$ 且 $C(p_1,p_2)\le c$，第二阶段结束时拒绝。

特别地，$\alpha_1=0$ 表示不设早期拒绝，$\alpha_0=1$ 表示不设无效停止。图 6.1 是这一决策流程的示意（本教程不复制原图）。

### 6.2.1　水平条件

在 $H_0$ 下，若 $p_1$ 与 $p_2$ 独立且均匀，则总的拒绝概率为

\[
\alpha_1+\int_{\alpha_1}^{\alpha_0}\int_0^1
\mathbf 1_{\{C(p_1,p_2)\le c\}}\,dp_2\,dp_1=\alpha.
\tag{6.1}
\]

这是整章最核心的约束：**早期拒绝的概率 $\alpha_1$ 加上继续到第二阶段后拒绝的概率，恰好等于 $\alpha$。** 只要 $(\alpha_1,\alpha_0,c)$ 满足 (6.1)，任意样本量调整规则都安全。

> **注意**：$\alpha_1$ 不是「第一阶段的名义 $\alpha$」那么简单。它同时决定了早期拒绝的概率和继续域的左端点；当 $\alpha_0<1$ 时，无效停止会「省下」一部分水平，允许 $\alpha_1$ 比无无效界时更大。

### 6.2.2　Fisher 乘积检验

取组合函数

\[
C(p_1,p_2)=p_1p_2.
\]

若 $p_1,p_2$ 独立且均匀，则 $-2\ln p_1$ 与 $-2\ln p_2$ 分别服从 $\chi^2_2$，故

\[
-2\ln(p_1p_2)=-2\ln p_1-2\ln p_2\;\sim\;\chi^2_4.
\]

于是最终拒绝规则为

\[
p_1p_2\le c_\alpha,
\qquad
c_\alpha=\exp\!\big(-\chi^2_{4,1-\alpha}/2\big).
\tag{6.3}
\]

数值：$c_{0.05}=0.00870$，$c_{0.025}=0.00380$，$c_{0.01}=0.00131$。

#### 非随机截尾

若期中出现 $p_1\le c_\alpha$，则对任何 $p_2\in[0,1]$ 都有 $p_1p_2\le c_\alpha$，因此可以在第一阶段直接拒绝。这个早期拒绝界不是额外加的，而是 Fisher 乘积检验**自带**的：

\[
\alpha_1=c_\alpha.
\]

原书称这种现象为**非随机截尾**（non-stochastic curtailment）：停止的理由不是「继续下去也不会显著」的概率论证，而是「无论 $p_2$ 取什么，判据都成立」的确定性论证。

#### 水平条件与表 6.1

当 $c\le\alpha_1<\alpha_0\le1$ 时，(6.1) 化为

\[
\alpha_1+c\big(\ln\alpha_0-\ln\alpha_1\big)=\alpha.
\tag{6.4}
\]

给定 $\alpha$ 与 $\alpha_0$，解出 $\alpha_1$ 即可。表 6.1 摘录（本机复算与书中一致）：

| $\alpha_0$ | $\alpha=0.05$ | $\alpha=0.025$ | $\alpha=0.01$ |
|---|---|---|---|
| 0.10 | 0.0426 | 0.0186 | 0.0064 |
| 0.30 | 0.0299 | 0.0131 | 0.0045 |
| 0.50 | 0.0233 | 0.0102 | 0.0035 |
| 0.70 | 0.0183 | 0.0080 | 0.0027 |
| 1.00 | 0.0087 | 0.0038 | 0.0013 |

**数值例**：$\alpha=0.025$，$c=c_{0.025}=0.00380$，$\alpha_0=0.70$，解得 $\alpha_1=0.0080$。若期中 $p_1=0.015$，则 $\alpha_1<p_1<\alpha_0$，继续；第二阶段 $p_2=0.02$，乘积 $0.0003<0.00380$，拒绝。

#### Bauer–Röhmel 与等局部水平

Bauer 与 Röhmel（1995）反过来：先定 $\alpha_1$，由 (6.4) 解第二阶段边界

\[
d_{\alpha,\alpha_0,\alpha_1}
=\frac{\alpha-\alpha_1}{\ln\alpha_0-\ln\alpha_1}.
\]

若 $\alpha=0.025,\alpha_0=0.7,\alpha_1=0.01$，则 $d=0.015/4.248=0.00353$。把 $d$ 换算成第二阶段的局部水平 $\alpha_2$：

\[
\alpha_2=1-F_{\chi^2_4}\big(-2\ln d\big).
\]

本例 $\alpha_2=0.023$。

若再要求两阶段局部水平相同（Pocock 风格），$\alpha_1=\alpha_2=\alpha^*$，$c=c_{\alpha^*}=\exp(-\chi^2_{4,1-\alpha^*}/2)$，由 (6.4) 数值求解。表 6.2 摘录：

| $\alpha_0$ | $\alpha=0.05$ | $\alpha=0.025$ |
|---|---|---|
| 0.30 | 0.0373 | 0.0178 |
| 0.50 | 0.0349 | 0.0169 |
| 0.70 | 0.0336 | 0.0163 |
| 1.00 | 0.0323 | 0.0158 |

同一数值例 $\alpha=0.025,\alpha_0=0.70$：$\alpha^*=0.0163$，$c=0.00231$。此时 $p_1=0.015<0.0163$，第一阶段即拒绝。

> **两种设计哲学**：表 6.1 是「把全部 $\alpha$ 留给第二阶段」（$c=c_\alpha$），代价是早期拒绝界很小；表 6.2 是「两阶段同样严格」，早期更容易拒绝，但第二阶段的乘积阈值更小。没有哪张表普遍更优，取决于你更在意早期停止还是最终把握。

### 6.2.3　加权 Fisher 乘积检验

若两阶段样本量相差较大，等权 $p_1p_2$ 并不效率最高。取

\[
C(p_1,p_2)=p_1p_2^w,\qquad w>0,\;w\ne1.
\]

由于 $p_2^w\le1$，仍有非随机截尾，必须 $\alpha_1\ge c$。水平条件为

\[
\alpha_1+
\frac{c^{1/w}\big(\alpha_0^{1-1/w}-\alpha_1^{1-1/w}\big)}
{1-1/w}
=\alpha.
\tag{6.5}
\]

无无效界（$\alpha_0=1$）且取最小 $\alpha_1=c$ 时，

\[
c+\frac{c^{1/w}-c}{1-1/w}=\alpha.
\tag{6.6}
\]

解出 $c$，记为 $c_{\alpha;w}$（第二阶段拿满水平）。表 6.3 摘录：

| $w$ | $\alpha=0.05$ | $\alpha=0.025$ | $\alpha=0.01$ |
|---|---|---|---|
| 0.5 | 0.02532 | 0.01258 | 0.00501 |
| 0.8 | 0.01378 | 0.00647 | 0.00243 |
| 1.0 | 0.00870 | 0.00380 | 0.00131 |
| 1.2 | 0.00535 | 0.00213 | 0.00065 |
| 1.5 | 0.00248 | 0.000839 | 0.000204 |

**例**：$w=1.5,\alpha=0.025,\alpha_0=0.70$。先由 (6.6) 得 $c_{0.025;1.5}=0.000839$；再由 (6.5) 解 $\alpha_1=0.00622$。若改走 Bauer–Röhmel 路线，固定 $\alpha_1=0.01$，则

\[
d_{0.025,0.7,0.01;1.5}
=\left(\frac{(1-1/w)(\alpha-\alpha_1)}
{\alpha_0^{1-1/w}-\alpha_1^{1-1/w}}\right)^w
=0.00064.
\]

在 rpact 中，加权 Fisher 用 `informationRates` 指定，权重关系为

\[
w=\sqrt{\frac{1-t_1}{t_1}},
\qquad
t_1=\frac{1}{1+w^2}.
\]

所以「第一阶段信息分数 $t_1$」与「权重 $w$」是一一对应的，不是两套独立参数。

### 6.2.4　反正态组合检验

Lehmacher 与 Wassmer（1999）提出加权反正态组合函数

\[
C(p_1,p_2)=1-\Phi\big(w_1\Phi^{-1}(1-p_1)+w_2\Phi^{-1}(1-p_2)\big),
\tag{6.7}
\]

其中 $w_1,w_2>0$，$w_1^2+w_2^2=1$。

若 $p_1,p_2$ 独立均匀，则 $Z_k=\Phi^{-1}(1-p_k)$ 独立标准正态，

\[
\tilde Z_2=w_1Z_1+w_2Z_2\;\sim\;N(0,1).
\]

于是 $C(p_1,p_2)=1-\Phi(\tilde Z_2)$ 均匀分布——**与调整规则无关**。这正是 6.0 节说的「把第二阶段压缩成一张均匀彩票」，只不过彩票的点数是 $\tilde Z_2$。

**无早期停止与无效停止时的简化**：取 $\alpha_1=0$、$\alpha_0=1$、$c=\alpha$，就是普通 $z$ 检验的临界值。不同的是，这里的 $Z_1,Z_2$ 可以来自任意检验（$t$、二项、log-rank），只要它们的 $p$ 值在条件意义下均匀。

#### 与成组序贯设计的等价

$Z_1$ 与 $\tilde Z_2$ 的联合分布，正是两阶段成组序贯检验在信息分数 $t_1=w_1^2$ 下的典范联合分布。因此：

> **反正态组合检验的 $(\alpha_1,\alpha_0,c)$ 可以取成任意两阶段成组序贯设计的局部水平。** 包括 OF、Pocock、Pampallona–Tsiatis、$\alpha$ 消耗边界。

这条等价性是本章最重要的实用结论：**你不需要为自适应设计重新造边界，第一部分的所有软件和表格都能直接用。**

#### 由水平条件解 $\alpha_1$

以 $w_1=w_2=1/\sqrt2$ 为例。设 $u_{1-\alpha}=\Phi^{-1}(1-\alpha)$。水平条件 (6.1) 写成

\[
\alpha_1+P_{H_0}\big(u_{1-\alpha_0}<Z_1<u_{1-\alpha_1},\tilde Z_2>u_{1-\alpha}\big)=\alpha.
\]

用二元正态 CDF $F(\cdot,\cdot)$（相关系数 $1/\sqrt2$），

\[
\alpha_1+\Phi(u_{1-\alpha_1})-\Phi(u_{1-\alpha_0})
-F(u_{1-\alpha_1},u_{1-\alpha})+F(u_{1-\alpha_0},u_{1-\alpha})=\alpha.
\tag{6.8}
\]

整理后即书中形式。数值：$\alpha=0.05,\alpha_0=0.50$ 时 $\alpha_1=0.00443$；$\alpha=0.025,\alpha_0=0.70$、$t_1=0.5$ 时 $\alpha_1\approx0.00023$（本机复算）。

**与 Fisher 乘积检验的对比**：同样的 $\alpha=0.05,\alpha_0=0.50$，Fisher 的 $\alpha_1=0.0233$，是反正态组合的 5 倍多。原因是 Fisher 在 $p_1\ge\alpha_0$ 区域下面积大（「重尾」），把这块面积搬到 $p_1\le\alpha_1$ 区域时，能「买」到更大的早期拒绝界。

#### 重尾与阶段交互

**重尾**（heavy-tailed）在这里不是分布学术语，而是指拒绝域在 $(p_1,p_2)$ 平面上的形状：Fisher 的拒绝边界 $p_2=c/p_1$ 在 $p_1$ 大时仍然贴着 $p_2$ 轴，留下很大一块「第一阶段不显著、第二阶段显著」的区域。

后果是**两个阶段的 $p$ 值容易矛盾**：例如 $p_1=0.04$、$p_2=0.0001$，乘积 $4\times10^{-6}$ 显著，但第一阶段几乎没有证据。这种结果难以解释，也可能暗示两阶段之间存在系统性差异（**治疗–阶段交互**）。反正态组合的拒绝边界衰减更快，矛盾组合更少。

> **选择建议**：如果两阶段样本量接近、且希望减少「矛盾显著」的风险，用反正态组合；如果第一阶段样本量很小、希望保留「第一阶段不显著但第二阶段极强」的可能，Fisher 乘积更合适。书中没有给出普遍规则，这属于设计者的判断。

#### rpact 操作

`getDesignInverseNormal()` 的参数与 `getDesignGroupSequential()` 相同；权重由信息分数固定为 $w_1=\sqrt{t_1}$、$w_2=\sqrt{1-t_1}$。输出包含期望样本量、膨胀因子与给定 $\beta$ 下的功效/无效概率，可用于规划。

### 6.2.5　成组序贯设计中的样本量调整

这是本章与实际试验最贴近的一节。

#### 设定

两阶段、两组、正态终点、方差已知且相等。第 $k$ 阶段每组 $n_k$ 例。阶段 $z$ 统计量

\[
Z_k=\frac{\bar X_{1,k}-\bar X_{2,k}}{\sigma}\sqrt{\frac{n_k}{2}}.
\]

成组序贯的累积统计量为

\[
\tilde Z_2=w_1Z_1+w_2Z_2,
\qquad
w_k=\sqrt{\frac{n_k}{n_1+n_2}}.
\]

若把 $p_k=1-\Phi(Z_k)$ 代入，恰好就是 (6.7) 的反正态组合。**成组序贯检验本身就是一种组合检验**——这是 6.2.4 等价性的另一面。

#### 冻结权重

期中决定把第二阶段样本量从 $n_2$ 改成 $\tilde n_2$ 时，**权重不变**，仍用原来的 $w_1,w_2$；第二阶段统计量用新的 $\tilde n_2$ 计算：

\[
Z_2=\sqrt{\frac{\tilde n_2}{2}}\,
\frac{\bar X_{1,2}-\bar X_{2,2}}{\sigma}.
\]

累积统计量仍是 $\tilde Z_2=w_1Z_1+w_2Z_2$。这称为**加权 $z$ 检验**（weighted z-score test），Cui 等（1999）独立提出过。

#### 错权与功率损失

调整后，$w_2=\sqrt{n_2/(n_1+n_2)}$ 不再反映真实的第二阶段样本量。若 $\tilde n_2>n_2$，$Z_2$ 被**低权**；若 $\tilde n_2<n_2$，$Z_2$ 被**高权**。Posch 等（2003）证明：**任何在「不调整」时与经典成组序贯完全一致的自适应设计，都必然存在这种错权。** 这不是实现缺陷，而是原理性代价。

代价有多大？比较加权 $z$ 与「若 $\tilde n_2$ 是计划值时会用的未加权 $z$」：

\[
Z_2^*=\frac{\sqrt{n_1}}{\sqrt{n_1+\tilde n_2}}Z_1+
\frac{\sqrt{\tilde n_2}}{\sqrt{n_1+\tilde n_2}}Z_2.
\]

两者的非中心参数之比为

\[
\frac{\tilde\vartheta}{\vartheta^*}
=\frac{w_1+w_2\sqrt{\tilde n_2/n_1}}{\sqrt{1+\tilde n_2/n_1}}\le1.
\]

等号仅在 $\tilde n_2=n_2$（即 $w_2=\sqrt{\tilde n_2/(n_1+\tilde n_2)}$）时成立。本机复算（单侧 $\alpha=0.05$，未加权设计功效 90%）：

| $\tilde n_2/n_1$ | 非中心参数比 | 功效 | 损失 |
|---|---|---|---|
| 0.25 | 0.9487 | 0.8711 | 2.89% |
| 0.50 | 0.9856 | 0.8924 | 0.76% |
| 1.00 | 1.0000 | 0.9000 | 0 |
| 2.00 | 0.9856 | 0.8924 | 0.76% |
| 4.00 | 0.9487 | 0.8711 | 2.89% |
| 9.00 | 0.8944 | 0.8346 | 6.54% |

原书图 6.5 的结论是「$\tilde n_2$ 在 $n_1/4$ 与 $4n_1$ 之间时损失小于 3%」。上表与之一致。**但要注意**：图 6.5 假定样本量与数据无关；真实自适应规则下样本量是随机的，实际损失需要具体模拟。

#### 数值例（rpact）

两阶段 OF，$t_1=0.30$，单侧 $\alpha=0.025$，功效 80%，$\delta=1.25$，$\sigma=5$：

- 固定设计每组 $n_\text f=251.2$，总 $N\approx502$；
- 取整后总最大样本量 504，第一阶段总 152（每组 76），第二阶段计划总 352；
- 期中实际入组：治疗 78、对照 74；均值 1.7 vs 0.3；标准差 6 vs 5。

本机复算：合并标准差 5.5359，$t=1.5584$，单侧 $p_1=0.0606$（与书中一致）。若第二阶段 $p_2=0.0869$，则

\[
Z_1=1.5496,\quad Z_2=1.3601,\quad
\tilde Z_2=\sqrt{0.3}\,Z_1+\sqrt{0.7}\,Z_2=1.9867,
\]

单侧组合 $p=0.0235$。书中最终临界值约为 $1.96$（OF 末阶段），故拒绝。本机用 Lan–DeMets OF 消耗重算得 $c_2=1.9602$，结论一致。

#### 非约束无效界

若 $\alpha_0<1$ 且在 (6.1) 中**计入**，则是**约束性**无效界：$p_1\ge\alpha_0$ 时必须停止，否则水平可能膨胀。计入无效界会提高 $c$ 或 $\alpha_1$，从而**提高功效**（Posch–Bauer 1999；Bretz 等 2009a）。

若在 (6.1) 中取 $\alpha_0=1$ 求 $\alpha_1,c$，但实际操作中仍在 $p_1\ge\alpha_0$ 时停止，则是**非约束性**无效界：水平安全（停止不会膨胀），但功效会下降，因为功效分析没有「用上」这块无效停止省下的 $\alpha$。

> **实务建议**：预先指定一个最小的 $\alpha_0$ 并在功效分析中计入它；实际操作中若继续试验，则按计划进行。这样 I 类错误与 II 类错误在同一套假设下都被控制。非约束性无效界只适合「提前接受 $H_0$ 是额外收获」的情形。

## 6.3　条件错误函数进路

### 6.3.1　Proschan–Hunsberger 方法

预先指定 $\alpha_1<\alpha_0$ 和一个**非增**函数 $A(p_1)\in[0,1]$，称为**条件错误函数**。决策规则：

- $p_1\le\alpha_1$：第一阶段拒绝；
- $p_1\ge\alpha_0$：第一阶段接受（无效停止）；
- $\alpha_1<p_1<\alpha_0$：继续，第二阶段若 $p_2\le A(p_1)$ 则拒绝。

若 $p_2$ 条件均匀，则给定 $p_1$ 的拒绝概率恰为 $A(p_1)$。水平条件为

\[
\alpha_1+\int_{\alpha_1}^{\alpha_0}A(p_1)\,dp_1=\alpha.
\tag{6.9}
\]

> **与组合检验的关系**：$A(p_1)$ 就是拒绝域在 $(p_1,p_2)$ 平面的上边界。给定 $A$，取 $C(p_1,p_2)=p_2-A(p_1)$、$c=0$ 就得到同一个拒绝域。反过来，给定 $C$，

\[
A(p_1)=\max\{p_2\in[0,1]:C(p_1,p_2)\le c\}.
\]

两种进路在数学上是同一件事的两种参数化。

### 6.3.2　圆形条件错误函数

Proschan 与 Hunsberger 的具体选择是

\[
A(p_1)=
\begin{cases}
1, & p_1\le\alpha_1,\\[2pt]
1-\Phi\!\left(\sqrt{\big(\Phi^{-1}(1-\alpha_1)\big)^2-\big(\Phi^{-1}(1-p_1)\big)^2}\right),
& \alpha_1<p_1<\alpha_0,\\[6pt]
0, & p_1\ge\alpha_0,
\end{cases}
\tag{6.10}
\]

其中 $\alpha_0\le0.5$ 固定，$\alpha_1$ 由 (6.9) 数值求解。

**为什么叫「圆形」**：令 $u=\Phi^{-1}(1-\alpha_1)$，$x=\Phi^{-1}(1-p_1)$，则 $A(p_1)=1-\Phi(\sqrt{u^2-x^2})$；$y=\sqrt{u^2-x^2}$ 是圆 $x^2+y^2=u^2$ 的上半支。

**为什么 $\alpha_0\le0.5$**：若 $\alpha_0>0.5$，$A(p_1)$ 在 $p_1>0.5$ 时会重新上升，违反非增要求。

表 6.4 摘录（本机复算与书中一致）：

| $\alpha_0$ | $\alpha=0.05$ | $\alpha=0.025$ |
|---|---|---|
| 0.10 | 0.03812 | 0.01641 |
| 0.30 | 0.02911 | 0.01316 |
| 0.50 | 0.02551 | 0.01170 |

> **书中的原始参数化**：Proschan 与 Hunsberger 原本用第一阶段 $z$ 分数 $z_1$ 定义 $A(z_1)=1-\Phi(\sqrt{u^2-z_1^2})$，与 (6.10) 只是变量替换，检验完全相同。

### 6.3.3　三种条件错误函数的对比

取 $\alpha=0.05$、$\alpha_0=0.50$，并要求 $\alpha_1=\alpha_2=\alpha^*$（等局部水平），本机复算：

| 方法 | $\alpha^*$ |
|---|---|
| Fisher 乘积（Bauer–Köhne） | 0.0349 |
| 反正态组合 | 0.0307 |
| 圆形（Proschan–Hunsberger） | 0.0255 |

三者在 $p_1$ 接近 0 时形状不同：Fisher 与圆形更「重尾」，反正态更「轻尾」。原书图 6.7 把三条曲线画在一起（本教程不复制）。总体结论：**三种方法的样本量与期望样本量差别通常不大**（Wassmer 1998），选择更多取决于解释上的偏好，而不是效率上的巨大差异。

### 6.3.4　CRP 原则

Müller 与 Schäfer（2001, 2004）提出一个更一般的框架：**从任意一个常规的、非自适应的检验出发，把它的条件 I 类错误率当作条件错误函数。**

#### 一维 $z$ 检验的例子

设原计划固定样本 $n$，检验 $H_0:\mu\le0$，统计量 $Z=\sum_{i=1}^n X_i/\sqrt n$，拒绝界 $z_\alpha$。期中在 $n_1<n$ 处观察 $x_1,\dots,x_{n_1}$，决定把样本量改为 $\tilde n\ne n$。

**第一步**：计算原检验在给定期中数据下的条件 I 类错误率。因为

\[
Z=\frac{\sum_{i=1}^{n_1}x_i+\sum_{i=n_1+1}^n X_i}{\sqrt n},
\]

在 $H_0$ 下后半部分独立正态，简单代数给出

\[
A(z_1)=1-\Phi\!\left(z_\alpha\sqrt{\frac{n}{n-n_1}}
-z_1\sqrt{\frac{n_1}{n-n_1}}\right),
\tag{6.12}
\]

其中 $z_1=\sum_{i=1}^{n_1}x_i/\sqrt{n_1}$。

**第二步**：对新设计的检验 $\tilde\varphi$ 要求

\[
\tilde A=E_{H_0}(\tilde\varphi\mid\text{期中数据})\le A(\text{期中数据}).
\tag{6.14}
\]

最简单做法：对第二阶段独立队列算 $p_2$，若 $p_2\le A(z_1)$ 则拒绝。若 $p_2$ 条件均匀或随机更大，则条件错误率不超过 $A(z_1)$，从而

\[
E_{H_0}\big(A(\text{期中数据})\big)
=E_{H_0}\big(E_{H_0}(\varphi\mid\text{期中数据})\big)
=E_{H_0}(\varphi)\le\alpha.
\]

#### 一般形式

对渐近正态的 score 或 Wald 检验，设期中信息 $\mathcal I_1$、计划全信息 $\mathcal I$，则

\[
A(z_1)=1-\Phi\!\left(z_\alpha\sqrt{\frac{\mathcal I}{\mathcal I-\mathcal I_1}}
-z_1\sqrt{\frac{\mathcal I_1}{\mathcal I-\mathcal I_1}}\right).
\tag{6.13}
\]

这正是把 (6.12) 中的样本量换成信息量。

#### 为什么 CRP 重要

1. **不调整时完全回到原设计**。如果期中决定不改，就继续用原检验，水平与功效都不变。这是组合检验做不到的（组合检验即使不调整也要换成组合统计量）。
2. **允许未预见的调整**。期中样本量可以是随机数；可以反复看数据、每次决定是否改样本量；不需要预先指定调整规则。
3. **可用于任意原设计**。固定样本、成组序贯、甚至多假设设计，只要能算条件 I 类错误率。

#### 限制

1. **不能在未预设的期中分析处提前拒绝**。提前拒绝要求条件 I 类错误率为 1，而这需要一个预先指定的期中检验。若期中样本量随机但与疗效独立，可以把 $\alpha$ 消耗与反正态组合或 CRP 结合（Denne 2001）。
2. **条件错误率可能难算**。复杂设计或含滋扰参数时，$A$ 可能需要数值积分或模拟。
3. **不调整时的「原设计」必须真的可执行**。如果期中已经揭盲，某些原设计的假设（如盲态）可能已被破坏。

> **实务建议**：如果试验开始后才意识到需要调整，CRP 是最自然的补救框架；如果调整在计划阶段就预期会发生，反正态组合更直接，因为边界可以直接从成组序贯软件读出。

### 6.3.5　I 类错误最大化方法

圆形条件错误函数不是凭空来的，它来自一个更根本的问题：**如果调整规则完全未知，最坏情况下的 I 类错误有多大？**

#### 两个备选样本量的简化情形

设只能在 $n=100$ 与 $m=200$ 之间选，期中 $n_1=50$，原 $z$ 检验临界值 $u=2$。两个设计的条件错误函数分别为

\[
A_n(z_1;u)=1-\Phi\!\left(u\sqrt{\frac{n}{n-n_1}}-z_1\sqrt{\frac{n_1}{n-n_1}}\right),
\]

\[
A_m(z_1;u)=1-\Phi\!\left(u\sqrt{\frac{m}{m-n_1}}-z_1\sqrt{\frac{n_1}{m-n_1}}\right).
\]

对每个 $z_1$，最坏规则选条件错误率更大的样本量，得到

\[
A_{\max}(z_1;u)=\max\{A_n(z_1;u),A_m(z_1;u)\}.
\]

最大 I 类错误为

\[
\operatorname{Err}_{\max}(u)=\int_{-\infty}^{\infty}A_{\max}(z_1;u)\phi(z_1)\,dz_1.
\]

解 $\operatorname{Err}_{\max}(\tilde u)=0.025$ 得 $\tilde u=2.0537$（本机复算；书中一致）。**只要用未加权 $z$ 检验且临界值取 $\tilde u$，无论怎么选样本量，水平都不超过 0.025。**

但这个「调整临界值」的做法是保守的：实际研究者不会故意最大化 I 类错误。更有效的做法是用条件错误函数本身：

\[
\text{若 }p_2\le A_{\max}(z_1;\tilde u)\text{ 则拒绝},
\]

因为

\[
\int_0^1\int_0^1\mathbf 1_{\{p_2\le A_{\max}\}}\,dp_1dp_2
=\int_0^1A_{\max}(z_1;\tilde u)\,dp_1
=\operatorname{Err}_{\max}(\tilde u)=\alpha.
\]

而且对任意 $\tilde n\in\{n,m\}$，$A_{\tilde n}\le A_{\max}$，所以这个自适应检验**一致地优于**调整临界值的 $z$ 检验。

#### 圆形条件错误函数的推导

把 $A_n$ 写成样本量比 $\mathcal R=(n-n_1)/n_1$ 的函数：

\[
A_{\mathcal R}(z_1;u)
=1-\Phi\!\left(\frac{u\sqrt{1+\mathcal R}-z_1}{\sqrt{\mathcal R}}\right).
\]

对 $\mathcal R\ge0$ 最大化。令

\[
f(\mathcal R)=\frac{u\sqrt{1+\mathcal R}-z_1}{\sqrt{\mathcal R}},
\]

求导得

\[
f'(\mathcal R)=\frac{-u+z_1\sqrt{1+\mathcal R}}
{2\mathcal R\sqrt{\mathcal R}\sqrt{1+\mathcal R}}.
\]

- $z_1\le0$：$f'<0$，最小值在 $\mathcal R\to\infty$，$f\to u$，$A_{\max}=1-\Phi(u)$（等价于丢弃第一阶段、重开一个新试验）。
- $0<z_1<u$：$f'=0$ 于 $\mathcal R=(u^2-z_1^2)/z_1^2$，最小值 $f=\sqrt{u^2-z_1^2}$，故 $A_{\max}=1-\Phi(\sqrt{u^2-z_1^2})$。
- $z_1\ge u$：$\mathcal R=0$ 时 $A_{\max}=1$（期中直接拒绝）。

汇总：

\[
A_{\max}(z_1;u)=
\begin{cases}
1-\Phi(u), & z_1\le0,\\
1-\Phi\big(\sqrt{u^2-z_1^2}\big), & 0<z_1<u,\\
1, & z_1\ge u.
\end{cases}
\]

最大 I 类错误：

\[
\operatorname{Err}_{\max}(u)
=\frac32\big(1-\Phi(u)\big)
+\int_0^u\left(1-\Phi\big(\sqrt{u^2-z_1^2}\big)\right)\phi(z_1)\,dz_1.
\]

利用「两个独立标准正态的平方和服从 $\chi^2_2$」可化为闭式：

\[
\operatorname{Err}_{\max}(u)=1-\Phi(u)+\frac14e^{-u^2/2}.
\]

数值：$u=1.96$ 时 $\operatorname{Err}_{\max}=0.0616$（书中 0.062），是名义水平 0.025 的两倍多。

若设无效界 $\alpha_0\le0.5$（不在 $z_1<0$ 时重开试验），则

\[
\operatorname{Err}_{\max}(u;\alpha_0)
=\int_{z_{\alpha_0}}^u\left(1-\Phi\big(\sqrt{u^2-z_1^2}\big)\right)\phi(z_1)\,dz_1
+1-\Phi(u).
\tag{6.15}
\]

$\alpha_0=0.5$ 时化为

\[
\operatorname{Err}_{\max}(u;0.5)
=\frac12\big(1-\Phi(u)\big)+\frac14e^{-u^2/2}.
\]

$u=1.96$ 时 $=0.0491$（书中 0.049），仍高于 0.025。要回到 0.025，需把 $u$ 提高到表 6.4 对应的值。

> **这个推导的意义**：它证明了「在调整规则完全未知时，未加权 $z$ 检验不可能既保持水平又完全有效率」。条件错误函数不是一种可选技巧，而是在最坏情况下唯一能拿满水平的做法。

## 6.4　双侧自适应检验

前面的假设都是单侧的。双侧检验有一个新问题：**拒绝之后，能否声称效应的方向？**

### 6.4.1　直接对双侧 $p$ 值用组合检验

设 $p_k=2(1-\Phi(|z_k|))$，若 $H_0:\theta=0$ 成立，双侧 $p$ 值（至少渐近地）满足 p-clud，于是组合检验保持水平。

但当两个阶段的 $z$ 分数**异号**时，拒绝双侧原假设并不能说明 $\theta>0$ 还是 $\theta<0$。若两阶段同号，方向清楚；异号时结果无法解释。

**简单但保守的处理**：异号时保留 $H_0$。这会损失功效，尤其当某一阶段样本量很小时。Bauer 与 Köhne（1994）讨论过这一点。

### 6.4.2　两个单侧检验、各用 $\alpha/2$

更干净的做法：对

\[
H_0^{(-)}:\theta\le0,
\qquad
H_0^{(+)}:\theta\ge0
\]

分别做水平 $\alpha/2$ 的自适应检验。只要其中一个被拒绝，就拒绝双侧 $H_0:\theta=0$。

**逻辑一致性**要求两个单侧检验的拒绝域**不相交**——否则可能同时拒绝「$\theta\le0$」与「$\theta\ge0$」，逻辑上荒谬。

用条件错误函数表述：设两个单侧检验分别为

\[
p_2^{(-)}\le A^{(-)}(p_1^{(-)}),
\qquad
p_2^{(+)}\le A^{(+)}(p_1^{(+)}),
\]

其中 $p_k^{(-)}=1-\Phi(z_k)$、$p_k^{(+)}=\Phi(z_k)$。原书证明拒绝域不相交**当且仅当**以下三条同时成立：

\[
A^{(+)}(1-p_1)=0
\quad\text{对所有满足 }A^{(-)}(p_1)=1\text{ 的 }p_1,
\tag{6.16}
\]

\[
A^{(-)}(p_1)=0
\quad\text{对所有满足 }A^{(+)}(1-p_1)=1\text{ 的 }p_1,
\tag{6.17}
\]

\[
A^{(-)}(p_1)<1-A^{(+)}(1-p_1)
\quad\text{对所有满足 }A^{(-)}(p_1)<1,\;A^{(+)}(1-p_1)<1\text{ 的 }p_1.
\tag{6.18}
\]

### 6.4.3　Fisher 乘积检验的额外约束

设 $\alpha=0.25$（为了看清图形），$c_{\alpha/2}=\exp(-\chi^2_{4,1-\alpha/2}/2)=0.0271$。若两阶段对称、$\alpha_0^{(-)}=\alpha_0^{(+)}=1-\alpha_1$，则 (6.16)(6.17) 自动满足，但 (6.18) 不一定：

\[
A^{(-)}(p_1)<1-A^{(+)}(1-p_1)
\iff \frac{c}{p_1}<1-\frac{c}{1-p_1}
\iff p_1^2-p_1+c<0.
\]

解出区间

\[
\tilde\alpha_1=0.5-\sqrt{0.25-c}<p_1<0.5+\sqrt{0.25-c}.
\]

因此必须额外要求

\[
\alpha_1^{(-)}>\tilde\alpha_1,
\qquad
1-\alpha_1^{(+)}<1-\tilde\alpha_1.
\]

本例 $c=0.0271$，$\tilde\alpha_1=0.02791$。由对称水平条件

\[
2\left(\alpha_1+\int_{\alpha_1}^{1-\alpha_1}\frac{c}{p_1}\,dp_1\right)=\alpha
\tag{6.20}
\]

解得 $\alpha_1=0.0350$（书中 0.035），确实超过阈值。

**反例**：若 $c=0.01$，阈值 $0.0101$；若 $\alpha_1^{(-)}=\alpha_1^{(+)}=0.01005$，则样本 $p_1^{(+)}=1-p_1^{(-)}=0.010075$、$p_2^{(+)}=1-p_2^{(-)}=1-0.010075$ 会同时满足两个拒绝规则，逻辑矛盾。

### 6.4.4　反正态组合的双侧情形

反正态组合没有 Fisher 那种「重尾」问题。取 $\alpha_1=0$、$\alpha_0=1$ 时，两个单侧条件错误函数

\[
A^{(-)}(p_1)=A^{(+)}(p_1)
=1-\Phi\big(\sqrt2\,u_{1-\alpha/2}-\Phi^{-1}(1-p_1)\big)
\]

的拒绝域自然不相交。原书指出：在没有早期拒绝界时，反正态组合的双侧检验与直接对双侧 $p$ 值做组合几乎一样，额外调整可忽略。

> **实务**：需要做双侧自适应检验时，首选反正态组合；若坚持用 Fisher 乘积，必须显式检查 (6.16)–(6.18)，并把 $\alpha_1$ 提高到阈值以上。

## 6.5　多阶段情形

### 6.5.1　多阶段反正态组合

反正态组合可以自然推广到 $K$ 个阶段。第 $k$ 阶段使用

\[
C(p_1,\dots,p_k)
=1-\Phi\!\left(
\frac{w_1\Phi^{-1}(1-p_1)+\cdots+w_k\Phi^{-1}(1-p_k)}
{\sqrt{w_1^2+\cdots+w_k^2}}
\right),
\tag{6.21}
\]

或等价地定义组合 $z$ 分数

\[
\tilde Z_k=
\frac{w_1\Phi^{-1}(1-p_1)+\cdots+w_k\Phi^{-1}(1-p_k)}
{\sqrt{w_1^2+\cdots+w_k^2}}.
\tag{6.22}
\]

只要 $\tilde Z_k$ 与第 $k$ 阶段的临界值 $u_k$ 比较，就能沿用第一部分的任意边界（OF、Pocock、$\alpha$ 消耗、Pampallona–Tsiatis 无效界）。**多阶段自适应设计不需要新的边界理论。**

### 6.5.2　多阶段 Fisher 乘积

第 $k$ 阶段拒绝若

\[
p_1p_2\cdots p_k\le c_{\alpha_k}
:=\exp\!\big(-\chi^2_{2k,1-\alpha_k}/2\big),
\]

因为 $2k$ 个独立 $\chi^2_2$ 之和服从 $\chi^2_{2k}$。第 $k$ 阶段接受若 $p_k\ge\alpha_0^{(k)}$（$k<K$），其中 $\alpha_0^{(k)}$ 可以随阶段变化。

第 $k$ 阶段的 I 类错误为嵌套积分

\[
P_k=\int_{\alpha_1}^{\alpha_0^{(1)}}\int_{c_{\alpha_2}/p_1}^{\alpha_0^{(2)}}
\cdots\int_0^{c_{\alpha_k}/(p_1\cdots p_{k-1})}
dp_k\cdots dp_1,
\tag{6.23}
\]

总水平为 $\sum_{k=1}^K P_k$。Wassmer（1999b）给出闭式解，可用于求满足总水平的局部 $\alpha_k$。

**两阶段等局部水平的验证**：$\alpha=0.025$，$\alpha_0=1$，$K=2$。由表 6.2，$\alpha^*=0.0158$，$c_{\alpha^*}=0.00222$。分解为

\[
P_1=c_{\alpha^*}=0.01579,
\qquad
P_2=c_{\alpha^*}(-\ln c_{\alpha^*})=0.00921,
\]

合计 $0.02500$。本机复算精确回到 0.025。

**三阶段**：同样方法解出 $\alpha^*=0.01231$，分阶段概率为 $0.01231+0.00732+0.00538=0.02500$。局部水平随阶段增多而下降，符合直觉：阶段越多，每个阶段都得更严格。

### 6.5.3　递归组合检验

Brannath 等（2002）把 Fisher 乘积推广为**递归**形式。想法很简单：第二阶段结束时，剩余的水平就是条件 I 类错误率。

**例**：$\alpha=0.025$，$c=0.00380$。若 $p_1=0.08$，则第二阶段需

\[
p_2\le\frac{0.00380}{0.08}=0.0475.
\]

这 0.0475 就是「试验剩余部分可用的水平」。剩余部分可以是一个阶段，也可以是一个完整的两阶段设计（水平 0.0475），甚至可以在其中再加一次期中分析——如此递归下去。

**重要的等价性**：递归组合检验等于「以两阶段 Fisher 设计为初始检验，计算条件 I 类错误率」。因此它也是 CRP 原则的一个特例。

## 6.6　本章在全书中的位置

第 6 章是第二部分的**方法论地基**：

- 第 7 章（决策工具）在第 6 章的框架里计算条件功效、预测功效，决定「要不要改、改成多少」；
- 第 8 章（最优自适应设计）在第 6 章的条件错误函数类中找最优解；
- 第 9 章（估计与 $p$ 值）处理「自适应设计下如何做区间估计与整体 $p$ 值」；
- 第 10 章（生存数据）把本章的 $p$ 值组合换成 log-rank 的组合；
- 第 11 章（多重检验）把本章的单假设组合推广到闭合检验与图方法。

如果只记一句话：**条件不变性原理把「数据驱动的设计修改」转化为「一个均匀 $p$ 值的组合问题」；组合检验与条件错误函数是同一枚硬币的两面。**

## 案例 6.1　一项两阶段自适应试验的三种规划

> **教学构造，非原书数据。** 设计参数取自书中 6.2.5 节的 rpact 数值例，但把它整理成一个完整的规划案例；三种策略的对比表由本教程计算。

某团队计划一项两组、平行、正态终点的试验，单侧 $\alpha=0.025$，目标功效 80%，预期均值差 $\delta=1.25$，共同标准差 $\sigma=5$。

### 策略 A：固定样本设计

每组固定 $n_\text f=251.2$，总样本约 502。优点是简单；缺点是若真实 $\delta$ 只有 1.0，功效会降到约 55%。

### 策略 B：经典两阶段成组序贯

两阶段 OF，$t_1=0.30$，总最大 504，第一阶段 152。若真实效应与计划一致，期望样本量略低于固定设计；若效应更大，可在期中提前停止。

### 策略 C：两阶段自适应设计

同样以 504 为最大值，但允许期中根据非盲数据调整第二阶段样本量。决策规则：

1. 第一阶段 152 例揭盲，计算 $p_1$；
2. 若 $p_1\le\alpha_1$，拒绝；
3. 若 $p_1\ge\alpha_0$，因无效停止；
4. 否则继续，第二阶段样本量可以按条件功效重估（第 7 章），最终用反正态组合检验。

书中数值例的期中结果：治疗组 78 例、均值 1.7、标准差 6；对照组 74 例、均值 0.3、标准差 5。合并 $t$ 检验得 $p_1=0.0606$。由于观察到的效应 1.4 大于计划的 1.25，团队把第二阶段总样本量从 352 减到 300。最终 $p_2=0.0869$，组合 $z=1.9867$，超过 OF 末阶段临界值约 1.96，拒绝。

### 三种策略的对比

| 维度 | 固定设计 | 经典成组序贯 | 自适应设计 |
|---|---|---|---|
| 最大样本量 | 502 | 504 | 504 |
| 是否可改样本量 | 否 | 否 | 是 |
| 期中可否提前拒绝 | 否 | 是 | 是 |
| 期中可否无效停止 | 否 | 是 | 是 |
| I 类错误控制 | 固定检验 | 成组序贯边界 | 组合检验/条件错误函数 |
| 解释成本 | 最低 | 中 | 较高（需说明调整规则） |
| 适用场景 | 效应把握大 | 期中时点明确 | 效应不确定、需灵活性 |

> **监管视角**：自适应设计的调整规则不必在方案中完全写死，但**检验方法**（组合函数、边界）必须预先指定；期中改了样本量却仍用经典累积统计量，是常见的错误（rpact 会给出警告）。第 12 章会讨论监管沟通。

## 交互演示

### 教程图 6.1　三种组合检验的拒绝域

```html
<div class="viz" data-viz id="viz-06-regions">
  <div class="viz-head">
    <p class="viz-title">教程图 6.1　Fisher、反正态与圆形条件错误函数的拒绝域</p>
    <p class="viz-sub">横轴第一阶段 $p_1$，纵轴第二阶段 $p_2$。曲线以下的区域为拒绝域；竖虚线为 $\alpha_1$ 与 $\alpha_0$。拖动 $\alpha$ 与无效界 $\alpha_0$，观察三种方法的早期拒绝界如何变化。教学重绘，基于式 (6.3)、(6.8)、(6.10) 与 (6.11)，非原书图。</p>
  </div>
  <div class="viz-body">
    <div class="viz-controls">
      <div class="ctl"><label for="v6r-alpha">显著性水平 α</label><input type="range" id="v6r-alpha" min="0.01" max="0.10" step="0.005" value="0.05"><output id="v6r-alpha-val">0.050</output></div>
      <div class="ctl"><label for="v6r-a0">无效界 α₀</label><input type="range" id="v6r-a0" min="0.2" max="1" step="0.05" value="0.5"><output id="v6r-a0-val">0.50</output></div>
    </div>
    <div id="v6-regions" class="chart-scroll"></div>
    <div class="viz-readout prose" id="v6r-readout"></div>
    <div class="viz-legend">
      <span class="item"><span class="swatch" style="background:var(--series-1)"></span>Fisher 乘积</span>
      <span class="item"><span class="swatch" style="background:var(--series-2)"></span>反正态组合</span>
      <span class="item"><span class="swatch" style="background:var(--series-3)"></span>圆形条件错误函数</span>
    </div>
  </div>
</div>
<script>
(function () {
  function init() {
    var host = document.getElementById("v6-regions");
    if (!host || !window.GSDesign) return;
    var G = window.GSDesign, pn = G.pnorm, qn = G.qnorm;
    var aEl = document.getElementById("v6r-alpha");
    var bEl = document.getElementById("v6r-a0");
    var aOut = document.getElementById("v6r-alpha-val");
    var bOut = document.getElementById("v6r-a0-val");
    var read = document.getElementById("v6r-readout");

    function chi2q4(p) {
      var lo = 0, hi = 80, i, m, cdf;
      for (i = 0; i < 80; i++) {
        m = (lo + hi) / 2;
        cdf = 1 - Math.exp(-m / 2) * (1 + m / 2);
        if (cdf < p) lo = m; else hi = m;
      }
      return (lo + hi) / 2;
    }
    function cF(a) { return Math.exp(-chi2q4(1 - a) / 2); }
    function alpha1F(a, a0) {
      var c = cF(a);
      if (a0 >= 1 - 1e-12) return c;
      var lo = c * (1 + 1e-10), hi = Math.min(a0, a) * (1 - 1e-9), i, m, f;
      for (i = 0; i < 80; i++) {
        m = (lo + hi) / 2;
        f = m + c * (Math.log(a0) - Math.log(m)) - a;
        if (f < 0) lo = m; else hi = m;
      }
      return (lo + hi) / 2;
    }
    function alpha1IN(a, a0) {
      var uz = qn(1 - a), u0 = qn(1 - a0), rho = 1 / Math.SQRT2;
      var lo = 1e-7, hi = Math.min(a0, a) * (1 - 1e-9), i, m, f;
      function F(u1) {
        return G.bvnRect(-9, u1, -9, uz, rho) - G.bvnRect(-9, u0, -9, uz, rho);
      }
      for (i = 0; i < 60; i++) {
        m = (lo + hi) / 2;
        f = a0 - F(qn(1 - m)) - a;
        if (f < 0) lo = m; else hi = m;
      }
      return (lo + hi) / 2;
    }
    function Acirc(p, a1) {
      var u = qn(1 - a1), x = qn(1 - p);
      var v = u * u - x * x;
      if (v < 0) v = 0;
      return 1 - pn(Math.sqrt(v));
    }
    function alpha1Circ(a, a0) {
      var lo = 1e-7, hi = Math.min(a0, 0.5) * (1 - 1e-7), i, m, f, n, h, s, j, p;
      for (i = 0; i < 50; i++) {
        m = (lo + hi) / 2;
        n = 160; h = (a0 - m) / n; s = 0;
        for (j = 0; j <= n; j++) {
          p = m + j * h;
          s += (j === 0 || j === n ? 1 : (j % 2 ? 4 : 2)) * Acirc(p, m);
        }
        f = m + s * h / 3 - a;
        if (f < 0) lo = m; else hi = m;
      }
      return (lo + hi) / 2;
    }
    function Ainv(p, a1, a0, a) {
      if (p <= a1) return 1;
      if (p >= a0) return 0;
      var w1 = 1 / Math.SQRT2, w2 = w1;
      return 1 - pn((qn(1 - a) - w1 * qn(1 - p)) / w2);
    }

    function draw() {
      var a = +aEl.value, a0 = +bEl.value;
      aOut.textContent = a.toFixed(3);
      bOut.textContent = a0.toFixed(2);
      if (a0 <= a) { a0 = a + 0.02; bEl.value = a0; bOut.textContent = a0.toFixed(2); }
      var a1f = alpha1F(a, a0), c = cF(a);
      var a1i = alpha1IN(a, a0);
      var a1c = alpha1Circ(a, a0);
      var chart = new G.Chart(host, {
        height: 360, xDomain: [0, 1], yDomain: [0, 1],
        margin: { top: 16, right: 20, bottom: 44, left: 72 },
        xLabel: "第一阶段 p 值 p₁", yLabel: "第二阶段 p 值 p₂",
        xTicks: 6, yTicks: 6,
        xFormat: function (v) { return v.toFixed(2); },
        yFormat: function (v) { return v.toFixed(2); }
      });
      chart.setScales([0, 1], [0, 1]).axes();

      // Fisher 拒绝域：p1 <= a1f 整列 + p1*p2 <= c
      var pts = [[0, 1], [a1f, 1]];
      for (var i = 0; i <= 160; i++) {
        var p = a1f + (1 - a1f) * i / 160;
        pts.push([p, Math.min(1, c / p)]);
      }
      pts.push([1, 0]);
      chart.area(pts, { color: "var(--series-1)", opacity: 0.09 });

      var fpts = [];
      for (i = 0; i <= 200; i++) {
        p = a1f + (1 - a1f) * i / 200;
        fpts.push([p, Math.min(1, c / p)]);
      }
      chart.line([[0, 1], [a1f, 1]].concat(fpts), { color: "var(--series-1)", width: 2.2 });

      var ipts = [[0, 1], [a1i, 1]];
      for (i = 1; i < 200; i++) {
        p = a1i + (a0 - a1i) * i / 200;
        ipts.push([p, Ainv(p, a1i, a0, a)]);
      }
      ipts.push([a0, 0], [1, 0]);
      chart.line(ipts, { color: "var(--series-2)", width: 2.2, dash: "7 4" });

      var cpts = [[0, 1], [a1c, 1]];
      for (i = 1; i < 200; i++) {
        p = a1c + (a0 - a1c) * i / 200;
        cpts.push([p, Acirc(p, a1c)]);
      }
      cpts.push([a0, 0], [1, 0]);
      chart.line(cpts, { color: "var(--series-3)", width: 2.2, dash: "2 3" });

      chart.vline(a1f, { color: "var(--series-1)", dash: "3 4" });
      chart.vline(a0, { color: "var(--line-strong)", dash: "3 4", label: "α₀=" + a0.toFixed(2) });

      read.innerHTML = "当前 α=" + a.toFixed(3) + "，α₀=" + a0.toFixed(2) +
        "：Fisher 的 c=" + c.toFixed(5) + "，α₁=" + a1f.toFixed(4) +
        "；反正态 α₁=" + a1i.toFixed(4) +
        "；圆形 α₁=" + a1c.toFixed(4) +
        "。三种方法的 α₁ 都随 α₀ 减小而增大：无效界越早，越多的水平可以挪到早期拒绝。";
    }
    [aEl, bEl].forEach(function (e) { e.addEventListener("input", draw); });
    document.getElementById("viz-06-regions").__redraw = draw;
    draw();
  }
  (window.__viz = window.__viz || []).push(init);
})();
</script>
```

**这张图要看三件事**：

1. **Fisher 的早期拒绝界最大**：同样 $\alpha=0.05,\alpha_0=0.5$，Fisher 的 $\alpha_1=0.0233$，反正态只有 $0.00443$，圆形约 $0.0255$。这不是效率差异，而是拒绝域形状不同——Fisher 在 $p_1$ 大时面积大，搬到早期就多。
2. **$\alpha_0$ 的影响**：把 $\alpha_0$ 从 1 拉到 0.5，Fisher 的 $\alpha_1$ 明显上升；反正态上升很小。原因还是「重尾」：Fisher 在无效区的面积更大，省下的水平更多。
3. **曲线下的区域就是拒绝域**：对组合检验，$A(p_1)$ 是上边界；给定 $p_1$，只要 $p_2$ 落在曲线下方就拒绝。非随机截尾表现为 $p_1\le\alpha_1$ 时的竖直线。

### 教程图 6.2　条件错误函数与水平条件

```html
<div class="viz" data-viz id="viz-06-cef">
  <div class="viz-head">
    <p class="viz-title">教程图 6.2　三种条件错误函数 A(p₁)</p>
    <p class="viz-sub">纵轴为 $A(p_1)$，即给定第一阶段 $p$ 值后第二阶段允许的最大 $p_2$。曲线从 1 降到 0 的区间是继续域；曲线下的面积加上 $\alpha_1$ 等于总水平。拖动 $\alpha$ 与 $\alpha_0$。教学重绘，基于式 (6.9)–(6.11)，非原书图。</p>
  </div>
  <div class="viz-body">
    <div class="viz-controls">
      <div class="ctl"><label for="v6c-alpha">显著性水平 α</label><input type="range" id="v6c-alpha" min="0.01" max="0.10" step="0.005" value="0.05"><output id="v6c-alpha-val">0.050</output></div>
      <div class="ctl"><label for="v6c-a0">无效界 α₀</label><input type="range" id="v6c-a0" min="0.1" max="0.5" step="0.05" value="0.5"><output id="v6c-a0-val">0.50</output></div>
    </div>
    <div id="v6-cef" class="chart-scroll"></div>
    <div class="viz-readout prose" id="v6c-readout"></div>
    <div class="viz-legend">
      <span class="item"><span class="swatch" style="background:var(--series-1)"></span>Fisher c/p₁</span>
      <span class="item"><span class="swatch" style="background:var(--series-2)"></span>反正态</span>
      <span class="item"><span class="swatch" style="background:var(--series-3)"></span>圆形</span>
    </div>
  </div>
</div>
<script>
(function () {
  function init() {
    var host = document.getElementById("v6-cef");
    if (!host || !window.GSDesign) return;
    var G = window.GSDesign, pn = G.pnorm, qn = G.qnorm;
    var aEl = document.getElementById("v6c-alpha");
    var bEl = document.getElementById("v6c-a0");
    var aOut = document.getElementById("v6c-alpha-val");
    var bOut = document.getElementById("v6c-a0-val");
    var read = document.getElementById("v6c-readout");

    function chi2q4(p) {
      var lo = 0, hi = 80, i, m, cdf;
      for (i = 0; i < 80; i++) {
        m = (lo + hi) / 2; cdf = 1 - Math.exp(-m / 2) * (1 + m / 2);
        if (cdf < p) lo = m; else hi = m;
      }
      return (lo + hi) / 2;
    }
    function cF(a) { return Math.exp(-chi2q4(1 - a) / 2); }
    function alpha1F(a, a0) {
      var c = cF(a);
      if (a0 >= 1 - 1e-12) return c;
      var lo = c * (1 + 1e-10), hi = Math.min(a0, a) * (1 - 1e-9), i, m, f;
      for (i = 0; i < 80; i++) {
        m = (lo + hi) / 2; f = m + c * (Math.log(a0) - Math.log(m)) - a;
        if (f < 0) lo = m; else hi = m;
      }
      return (lo + hi) / 2;
    }
    function alpha1IN(a, a0) {
      var uz = qn(1 - a), u0 = qn(1 - a0), rho = 1 / Math.SQRT2;
      var lo = 1e-7, hi = Math.min(a0, a) * (1 - 1e-9), i, m, f;
      function F(u1) { return G.bvnRect(-9, u1, -9, uz, rho) - G.bvnRect(-9, u0, -9, uz, rho); }
      for (i = 0; i < 60; i++) {
        m = (lo + hi) / 2; f = a0 - F(qn(1 - m)) - a;
        if (f < 0) lo = m; else hi = m;
      }
      return (lo + hi) / 2;
    }
    function Acirc(p, a1) {
      var u = qn(1 - a1), x = qn(1 - p), v = u * u - x * x;
      if (v < 0) v = 0;
      return 1 - pn(Math.sqrt(v));
    }
    function alpha1Circ(a, a0) {
      var lo = 1e-7, hi = Math.min(a0, 0.5) * (1 - 1e-7), i, m, f, n, h, s, j, p;
      for (i = 0; i < 50; i++) {
        m = (lo + hi) / 2; n = 160; h = (a0 - m) / n; s = 0;
        for (j = 0; j <= n; j++) {
          p = m + j * h;
          s += (j === 0 || j === n ? 1 : (j % 2 ? 4 : 2)) * Acirc(p, m);
        }
        f = m + s * h / 3 - a;
        if (f < 0) lo = m; else hi = m;
      }
      return (lo + hi) / 2;
    }
    function Ainv(p, a1, a0, a) {
      if (p <= a1) return 1;
      if (p >= a0) return 0;
      var w = 1 / Math.SQRT2;
      return 1 - pn((qn(1 - a) - w * qn(1 - p)) / w);
    }

    function draw() {
      var a = +aEl.value, a0 = +bEl.value;
      aOut.textContent = a.toFixed(3); bOut.textContent = a0.toFixed(2);
      var a1f = alpha1F(a, a0), c = cF(a), a1i = alpha1IN(a, a0), a1c = alpha1Circ(a, a0);
      var chart = new G.Chart(host, {
        height: 360, xDomain: [0, 1], yDomain: [0, 1.05],
        margin: { top: 16, right: 20, bottom: 44, left: 72 },
        xLabel: "第一阶段 p 值 p₁", yLabel: "条件错误函数 A(p₁)",
        xTicks: 6, yTicks: 5,
        xFormat: function (v) { return v.toFixed(2); },
        yFormat: function (v) { return v.toFixed(2); }
      });
      chart.setScales([0, 1], [0, 1.05]).axes();

      var fpts = [], ipts = [], cpts = [], i, p;
      for (i = 0; i <= 260; i++) {
        p = i / 260;
        fpts.push([p, p <= a1f ? 1 : (p >= a0 ? 0 : Math.min(1, c / p))]);
        ipts.push([p, Ainv(p, a1i, a0, a)]);
        cpts.push([p, p <= a1c ? 1 : (p >= a0 ? 0 : Acirc(p, a1c))]);
      }
      chart.line(fpts, { color: "var(--series-1)", width: 2.2 });
      chart.line(ipts, { color: "var(--series-2)", width: 2.2, dash: "7 4" });
      chart.line(cpts, { color: "var(--series-3)", width: 2.2, dash: "2 3" });
      chart.vline(a0, { color: "var(--line-strong)", dash: "3 4", label: "α₀" });

      read.innerHTML = "当前 α=" + a.toFixed(3) + "，α₀=" + a0.toFixed(2) +
        "：Fisher α₁=" + a1f.toFixed(4) + "（曲线 c/p₁）" +
        "；反正态 α₁=" + a1i.toFixed(4) +
        "；圆形 α₁=" + a1c.toFixed(4) +
        "。三条曲线都从 1 单调降到 0，曲线下面积分别为 α−α₁；这就是水平条件 (6.9)。";
    }
    [aEl, bEl].forEach(function (e) { e.addEventListener("input", draw); });
    document.getElementById("viz-06-cef").__redraw = draw;
    draw();
  }
  (window.__viz = window.__viz || []).push(init);
})();
</script>
```

**这张图要看三件事**：

1. **曲线是「第二阶段的门槛」**：给定 $p_1$，$A(p_1)$ 就是允许的最大 $p_2$。$p_1$ 越小，门槛越松；$p_1$ 越大，门槛越紧。
2. **曲线下面积 + $\alpha_1=\alpha$**：把 $A(p_1)$ 在 $[\alpha_1,\alpha_0]$ 上积分，再加上早期拒绝概率 $\alpha_1$，正好是总水平。这是 (6.9) 的几何意义。
3. **Fisher 与圆形更「凸」**：在 $p_1$ 接近 $\alpha_0$ 时，它们的 $A(p_1)$ 比反正态更晚降到 0，说明它们在无效区保留了更大的拒绝可能。这正是「重尾」。

### 教程图 6.3　加权 z 检验的功率损失

```html
<div class="viz" data-viz id="viz-06-power">
  <div class="viz-head">
    <p class="viz-title">教程图 6.3　样本量调整后的功率损失（原书图 6.5 的教学重绘）</p>
    <p class="viz-sub">横轴为实际第二阶段与第一阶段样本量之比 $\tilde n_2/n_1$（对数刻度），纵轴为加权 $z$ 检验的功效。未加权设计的功效固定为滑杆设定值；虚线为目标功效与目标减 3%。拖动计划信息分数 $t_1$ 与目标功效。重绘依据 6.2.5 节的非中心参数比公式，非原书图片。</p>
  </div>
  <div class="viz-body">
    <div class="viz-controls">
      <div class="ctl"><label for="v6p-t1">计划信息分数 t₁</label><input type="range" id="v6p-t1" min="0.2" max="0.8" step="0.05" value="0.5"><output id="v6p-t1-val">0.50</output></div>
      <div class="ctl"><label for="v6p-pw">目标功效</label><input type="range" id="v6p-pw" min="0.80" max="0.95" step="0.01" value="0.90"><output id="v6p-pw-val">0.90</output></div>
    </div>
    <div id="v6-power" class="chart-scroll"></div>
    <div class="viz-readout prose" id="v6p-readout"></div>
    <div class="viz-legend">
      <span class="item"><span class="swatch" style="background:var(--series-2)"></span>加权 z 的功效</span>
      <span class="item"><span class="swatch" style="background:var(--line-strong);opacity:.5"></span>目标与 −3%</span>
    </div>
  </div>
</div>
<script>
(function () {
  function init() {
    var host = document.getElementById("v6-power");
    if (!host || !window.GSDesign) return;
    var G = window.GSDesign, pn = G.pnorm, qn = G.qnorm;
    var tEl = document.getElementById("v6p-t1");
    var wEl = document.getElementById("v6p-pw");
    var tOut = document.getElementById("v6p-t1-val");
    var wOut = document.getElementById("v6p-pw-val");
    var read = document.getElementById("v6p-readout");

    function power(r, t1, target) {
      var w1 = Math.sqrt(t1), w2 = Math.sqrt(1 - t1);
      var base = qn(1 - 0.05) + qn(target);
      var mult = (w1 + w2 * Math.sqrt(r)) / Math.sqrt(1 + r);
      return pn(mult * base - qn(1 - 0.05));
    }
    function draw() {
      var t1 = +tEl.value, target = +wEl.value;
      tOut.textContent = t1.toFixed(2); wOut.textContent = target.toFixed(2);
      var chart = new G.Chart(host, {
        height: 340, xDomain: [-4, 3], yDomain: [target - 0.09, target + 0.015],
        margin: { top: 16, right: 20, bottom: 44, left: 78 },
        xLabel: "第二阶段/第一阶段样本量比（对数刻度）", yLabel: "加权 z 检验的功效",
        xTicks: 7, yTicks: 5,
        xTickValues: [-4, -2, -1, 0, 1, 2, 3],
        yTickValues: null,
        xFormat: function (v) {
          var m = { "-4": "1/16", "-2": "1/4", "-1": "1/2", "0": "1", "1": "2", "2": "4", "3": "8" };
          return m[String(Math.round(v))] || v.toFixed(1);
        },
        yFormat: function (v) { return (100 * v).toFixed(0) + "%"; }
      });
      chart.setScales([-4, 3], [target - 0.09, target + 0.015]).axes();
      chart.hline(target, { color: "var(--line-strong)", dash: "5 4", label: "目标 " + (100 * target).toFixed(0) + "%" });
      chart.hline(target - 0.03, { color: "var(--line-strong)", dash: "2 4", label: "−3%" });

      var pts = [], i, x, r;
      for (i = 0; i <= 300; i++) {
        x = -4 + 7 * i / 300;
        r = Math.pow(2, x);
        pts.push([x, power(r, t1, target)]);
      }
      chart.line(pts, { color: "var(--series-2)", width: 2.4 });
      var marks = [0.25, 1, 4].map(function (rr) {
        var xx = Math.log(rr) / Math.LN2;
        return [xx, power(rr, t1, target), rr];
      });
      chart.dots(marks.map(function (m) { return [m[0], m[1]]; }), { color: "var(--series-2)", r: 4.5 });

      var loss1 = (target - power(0.25, t1, target)) * 100;
      var loss4 = (target - power(4, t1, target)) * 100;
      var loss9 = (target - power(9, t1, target)) * 100;
      read.innerHTML = "当前 t₁=" + t1.toFixed(2) + "，目标功效 " + (100 * target).toFixed(0) +
        "%：比值 1/4 时功效 " + (100 * power(0.25, t1, target)).toFixed(1) +
        "%（损失 " + loss1.toFixed(2) + "%），比值 4 时 " +
        (100 * power(4, t1, target)).toFixed(1) + "%（损失 " + loss4.toFixed(2) +
        "%），比值 8 时损失 " + loss9.toFixed(2) +
        "%。曲线的最低点位于计划比值 (1−t₁)/t₁=" + ((1 - t1) / t1).toFixed(2) +
        "；在 [1/4, 4] 内损失约不超过 3%。";
    }
    [tEl, wEl].forEach(function (e) { e.addEventListener("input", draw); });
    document.getElementById("viz-06-power").__redraw = draw;
    draw();
  }
  (window.__viz = window.__viz || []).push(init);
})();
</script>
```

**这张图要看三件事**：

1. **最低点在计划比值处**：曲线在 $\tilde n_2/n_1=(1-t_1)/t_1$ 时达到目标功效；偏离越远，损失越大。默认 $t_1=0.5$，最低点在比值 1。
2. **$[1/4,4]$ 内损失小于约 3%**：这与原书图 6.5 的结论一致。注意曲线是对数刻度上的「碗形」，两侧并不完全对称——因为非中心参数比不是对数对称的。
3. **极端调整代价高**：比值 8 时损失约 6.5%，比值 16 时更大。这支持原书的建议：**避免剧烈的样本量修改**；自适应设计的优势在于适度纠偏，不是无限灵活。

## 复算记录

`code/chapter-06.R` 用 R 4.6.0 与 mvtnorm 1.4.1 实跑，`exit 0`。以下为输出原样转录（个别处把长行折行，未改数值）：

```text
=====================================================================
 chapter-06.R  第 6 章 自适应成组序贯检验  复算脚本
 教学实现，不是原书代码；模拟固定种子
=====================================================================

== 0. 环境 ==
R version 4.6.0 (2026-04-24) 
mvtnorm 1.4.1 ；rpact 未安装：书中 rpact 输出只作转录对照

== 1. 6.2.2 Fisher 乘积检验 ==
  c_alpha：alpha=0.05 -> 0.00870（书中 0.00870）；alpha=0.025 -> 0.00380（0.00380）
  例 alpha=0.05, alpha0=0.50：alpha1=0.02331（书中 0.0233）
  例 alpha=0.025, alpha0=0.70：alpha1=0.00798（书中 0.0080）
  p1=0.015, p2=0.02：乘积 0.000300 < c=0.00380 -> 拒绝；alpha1<p1<alpha0 成立

  表 6.1 抽查（alpha1）：
    alpha0   alpha=0.05   alpha=0.025   alpha=0.01
    0.10     0.0426       0.0186        0.0064
    0.30     0.0299       0.0131        0.0045
    0.50     0.0233       0.0102        0.0035
    0.70     0.0183       0.0080        0.0027
    1.00     0.0087       0.0038        0.0013
  书表 0.50 行：0.0233 / 0.0102 / 0.0035；1.00 行：0.0087 / 0.0038 / 0.0013。

  表 6.2 等局部水平 alpha*（Fisher）：
    alpha0   alpha=0.05   alpha=0.025
    0.30     0.0373       0.0178
    0.50     0.0349       0.0169
    0.70     0.0336       0.0163
    1.00     0.0323       0.0158
  书表 0.50 行 0.0349 / 0.0169；0.70 行 0.0336 / 0.0163；1.00 行 0.0323 / 0.0158。
  例 alpha=0.025, alpha0=0.70：alpha*=0.01632，c=0.00231（书中 0.0163 / 0.00231）
  同一例 p1=0.015 < alpha* -> 第一阶段即拒绝（书中如此）。

  表 6.3 加权 Fisher 的第二阶段全水平边界 c_{alpha;w}：
    w     alpha=0.05   alpha=0.025   alpha=0.01
    0.5   0.025321     0.012579     0.005013
    0.8   0.013775     0.006467     0.002432
    1.0   0.008705     0.003804     0.001309
    1.2   0.005349     0.002132     0.000650
    1.5   0.002480     0.000839     0.000204
  w=1.5, alpha=0.025, alpha0=0.70：alpha1=0.00622（书中 0.00622）
  d_{0.025,0.7,0.01;1.5}=0.000641（书中 0.00064）

== 2. 6.2.4 反正态组合检验 ==
  alpha=0.05, alpha0=0.50, t1=0.5：alpha1=0.00443（书中 0.00443）
  Pocock 型：alpha*=0.0307（书中 0.0307），u=1.871（书中 1.871）
  说明：alpha0=1 时 alpha1=0；无内在早期拒绝界，需数值解。

  alpha=0.025, alpha0=0.70 时 alpha1 对信息分数 t1 的敏感性：
    t1=0.25：alpha1=0.00108
    t1=0.30：alpha1=0.00080
    t1=0.50：alpha1=0.00023
    t1=0.75：alpha1=0.00004

== 3. 6.2.5 成组序贯设计中的样本量调整（rpact 数值例）==
  固定设计每组 n_f=251.2（总 N=502.3）；书中取总最大 N=504（OF 膨胀）
  书中第一阶段总样本量 152（t1=0.30 的 504），第二阶段计划总 352。
  期中合并 sd=5.5359，t=1.5584，单侧 p1=0.0606（书中 0.0606）
  p2=0.0869：Z1=1.5496, Z2=1.3601, 组合 Z=1.9867, 组合 p=0.0235
  Lan–DeMets OF 重算：c1=3.9286（第一阶段 p 阈值 0.00004），c2=1.9602
  组合 Z=1.9867 >= c2=1.9602 -> 拒绝 H0（与书中一致）

  加权 z 的功率（未加权设计功效 90%，单侧 alpha=0.05）：
    n2/n1=0.25：非中心参数比 0.9487，power 0.8711（损失 2.89%）
    n2/n1=0.50：非中心参数比 0.9856，power 0.8924（损失 0.76%）
    n2/n1=1.00：非中心参数比 1.0000，power 0.9000（损失 0.00%）
    n2/n1=2.00：非中心参数比 0.9856，power 0.8924（损失 0.76%）
    n2/n1=3.00：非中心参数比 0.9659，power 0.8814（损失 1.86%）
    n2/n1=4.00：非中心参数比 0.9487，power 0.8711（损失 2.89%）
    n2/n1=9.00：非中心参数比 0.8944，power 0.8346（损失 6.54%）
  在 [1/4, 4] 内损失约 2.9%，与书中『小于 3%』一致；比值越大损失增长。

== 4. 6.3 条件错误函数 ==
  表 6.4 圆形条件错误函数的 alpha1 抽查：
    alpha0   alpha=0.05   alpha=0.025
    0.10     0.03812      0.01641
    0.30     0.02911      0.01316
    0.50     0.02551      0.01170
  书表 0.10 行 0.03812/0.01641；0.30 行 0.02911/0.01316；0.50 行 0.02551/0.01170。

  图 6.7 的等局部水平（alpha=0.05, alpha0=0.50）：
    Fisher：alpha*=0.0349（书中 0.0349）
    反正态：alpha*=0.0307（书中 0.0307）
    圆形  ：alpha*=0.0255（书中 0.0255）
  三种条件错误函数在 p1 接近 0 时的形状不同；Fisher 与圆形更『重尾』。

== 5. 6.3.3–6.3.4 CRP 与 I 类错误最大化 ==
  两备选样本量 n=100, m=200, n1=50, 原临界 u=2：
    Err_max(u=2)=0.02832；解 Err_max(u)=0.025 得 u=2.05369（书中 2.0537）
  闭式检查：Err_max(1.96)=0.0616（书中 0.062）；Err_max(1.96; alpha0=0.5)=0.0491（书中 0.049）

  Müller–Schäfer 预计划 z 检验（n=100, n1=50）的条件错误函数：
    z1=-1.00：A(z1)=0.0001
    z1= 0.00：A(z1)=0.0028
    z1= 1.00：A(z1)=0.0382
    z1= 1.50：A(z1)=0.1017
    z1= 1.96：A(z1)=0.2085
    z1= 2.50：A(z1)=0.3929
  z1 越大，允许的第二阶段错误率越高；z1>=u 时 A=1（可在期中拒绝）。

== 6. 6.4 双侧自适应检验 ==
  双侧 alpha=0.25 的 Fisher：c_{alpha/2}=0.0271（书中 0.0271）
  由 (6.20) 解得 alpha1=0.0350（书中 0.035）
  一致性阈值 0.5 - sqrt(0.25 - c)=0.02791（书中 0.0278）；alpha1 超过阈值 -> 拒绝域不相交

== 7. 6.5 多阶段情形 ==
  递归组合：p1=0.08, c=0.003804 -> 第二阶段阈值 c/p1=0.04755（书中 0.0475）
  两阶段 Fisher 等局部水平 alpha*=0.0158：P1=0.01579, P2=0.00921, 合计 0.02500
  书表 6.2 的 alpha=1.00 行对应 0.0158；合计回到 0.025。

  三阶段 Fisher 等局部水平：alpha*=0.01231
    P1=0.01231, P2=0.00732, P3=0.00538, 合计 0.02500
  该精确解只依赖 (6.23) 的嵌套积分；前两阶段与书表 6.2 的排序一致（局部水平随阶段增多而下降）。

== 8. 书中 rpact 输出（转录，未在本机运行）==
  getDesignFisher(method='equalAlpha'/'fullAlpha', informationRates=...)：
    alpha=0.025, alpha0=0.50 的临界值；加权情形 w=sqrt((1-t1)/t1)。
  getDesignInverseNormal()：与 getDesignGroupSequential() 参数相同，
    权重固定为 w1=sqrt(t1), w2=sqrt(1-t1)。
  样本量调整例：OF 设计 t1=0.30，N_max=504，n1=152；
    期中 p1=0.0606，第二阶段缩至 300，p2=0.0869，组合检验拒绝。
  本脚本用 base R + mvtnorm 重算：p1=0.0606，组合 Z=1.987，
    最终临界值（Lan–DeMets OF 重算）1.960，结论一致。
  注意：书中 rpact 输出以图片呈现，本机无法逐行核对；以上为公式重算。

完成。
```

### 与书中的对照

| 量 | 书中 | 本机 | 说明 |
|---|---|---|---|
| $c_{0.05}$ | 0.00870 | 0.00870 | 式 (6.3) |
| $c_{0.025}$ | 0.00380 | 0.00380 | 式 (6.3) |
| Fisher $\alpha_1$（0.05/0.50） | 0.0233 | 0.02331 | 式 (6.4) |
| Fisher $\alpha_1$（0.025/0.70） | 0.0080 | 0.00798 | 式 (6.4) |
| 表 6.1 抽查 | 见上 | 全中 | 5 行 × 3 列 |
| 表 6.2 抽查 | 见上 | 全中 | 4 行 × 2 列 |
| 加权 $c_{0.025;1.5}$ | 0.000839 | 0.000839 | 式 (6.6) |
| $d_{0.025,0.7,0.01;1.5}$ | 0.00064 | 0.000641 | 加权 Bauer–Röhmel |
| 反正态 $\alpha_1$（0.05/0.50） | 0.00443 | 0.00443 | 式 (6.8) |
| Pocock 型 $\alpha^*$ / $u$ | 0.0307 / 1.871 | 0.0307 / 1.871 | 式 (6.8) 的特例 |
| 圆形 $\alpha_1$（0.05/0.50） | 0.02551 | 0.02551 | 式 (6.9)/(6.10) |
| $\operatorname{Err}_{\max}(1.96)$ | 0.062 | 0.0616 | 闭式 |
| $\operatorname{Err}_{\max}(1.96;0.5)$ | 0.049 | 0.0491 | 式 (6.15) |
| $\tilde u$ | 2.0537 | 2.05369 | 两备选样本量 |
| 期中 $p_1$ | 0.0606 | 0.0606 | 合并 $t$ 检验 |
| 组合 $Z$ | 拒绝 | 1.9867 | $p_1,p_2$ 反算 |
| 两阶段等 $\alpha$ 分解 | 0.0158 | 0.01579+0.00921=0.02500 | 表 6.2 / (6.23) |
| 三阶段等 $\alpha$ | — | 0.01231；三段和 0.02500 | (6.23) 精确解 |

## 练习

<div class="exercise">
<div class="exercise-q"><span class="exercise-label">练习 6.1</span> Fisher 乘积检验在 $\alpha=0.05$ 时的最终临界值 $c_\alpha$ 为什么用 $\chi^2_4$ 而不是 $\chi^2_2$？算出数值并解释。</div>
<details><summary>展开答案</summary>
<p>$p_1,p_2$ 独立均匀时，$-2\ln p_1$ 与 $-2\ln p_2$ 各服从 $\chi^2_2$，两个独立 $\chi^2_2$ 之和服从 $\chi^2_4$。因此 $-2\ln(p_1p_2)\sim\chi^2_4$，拒绝界 $c_\alpha=\exp(-\chi^2_{4,1-\alpha}/2)$。$\alpha=0.05$ 时 $\chi^2_{4,0.95}=9.4877$，$c=0.00870$。若误用 $\chi^2_2$，会得到 $0.05$，相当于把两个阶段当成一个阶段。</p>
</details>
</div>

<div class="exercise">
<div class="exercise-q"><span class="exercise-label">练习 6.2</span> 取 $\alpha=0.05$、$c=c_\alpha=0.00870$、$\alpha_0=0.50$。写出水平条件并解出 $\alpha_1$；若期中 $p_1=0.03$、$p_2=0.20$，结论是什么？</div>
<details><summary>展开答案</summary>
<p>水平条件：$\alpha_1+0.00870(\ln0.50-\ln\alpha_1)=0.05$。数值解 $\alpha_1=0.02331$。$p_1=0.03$ 在 $(0.02331,0.50)$ 内，继续；乘积 $0.03\times0.20=0.0060<0.00870$，拒绝 $H_0$。</p>
</details>
</div>

<div class="exercise">
<div class="exercise-q"><span class="exercise-label">练习 6.3</span> 解释「非随机截尾」。为什么 Fisher 乘积检验在 $p_1\le c_\alpha$ 时可以不等第二阶段就拒绝？这与「条件功效很低所以停止」有何本质区别？</div>
<details><summary>展开答案</summary>
<p>若 $p_1\le c_\alpha$，则对任意 $p_2\in[0,1]$ 都有 $p_1p_2\le c_\alpha$，最终判据必然拒绝。这是确定性推理，不涉及 $p_2$ 的分布或概率。条件功效停止则是「继续下去只有很小概率显著」，是概率性论证，可能犯错；非随机截尾不会。</p>
</details>
</div>

<div class="exercise">
<div class="exercise-q"><span class="exercise-label">练习 6.4</span> 加权 Fisher 取 $w=1.5$、$\alpha=0.025$、$\alpha_0=0.70$。先由 (6.6) 求 $c_{0.025;1.5}$，再由 (6.5) 求 $\alpha_1$，并与等权情形比较。</div>
<details><summary>展开答案</summary>
<p>(6.6)：$c+(c^{2/3}-c)/(1-2/3)=0.025$，解得 $c=0.000839$。(6.5)：$\alpha_1+0.000839^{2/3}(0.70^{-1/2}-\alpha_1^{-1/2})/(1-1/1.5)=0.025$，解得 $\alpha_1=0.00622$。等权 $w=1$ 时 $\alpha_1=0.0080$；加权后第二阶段权重大，早期拒绝界变小，更多水平留给第二阶段。</p>
</details>
</div>

<div class="exercise">
<div class="exercise-q"><span class="exercise-label">练习 6.5</span> 反正态组合在 $\alpha=0.05$、$\alpha_0=0.50$、$t_1=0.5$ 时 $\alpha_1=0.00443$。若把 $t_1$ 降到 0.25，$\alpha_1$ 会变大还是变小？用直觉解释（本机复算：$0.00108$）。</div>
<details><summary>展开答案</summary>
<p>变小（0.00443 → 0.00108）。$t_1$ 小意味着第一阶段信息少、第二阶段权重大；期中数据不足以支撑早期拒绝，所以 $\alpha_1$ 必须更小。相反，$t_1$ 大时第一阶段信息多，早期拒绝界可以更大。</p>
</details>
</div>

<div class="exercise">
<div class="exercise-q"><span class="exercise-label">练习 6.6</span> 为什么样本量调整后必须继续用「冻结权重」$w_1,w_2$，而不能用实际样本量重算权重？若用后者会发生什么？</div>
<details><summary>展开答案</summary>
<p>冻结权重保证 $\tilde Z_2=w_1Z_1+w_2Z_2$ 在 $H_0$ 下始终标准正态，与调整规则无关。若用实际样本量重算权重，$\tilde Z_2$ 的方差不再为 1，且分布依赖调整规则，水平失控。原书引用 Posch 等（2003）：任何在「不调整」时与经典设计一致的自适应设计都存在这种错权，无法避免。</p>
</details>
</div>

<div class="exercise">
<div class="exercise-q"><span class="exercise-label">练习 6.7</span> 写出 Fisher 乘积检验的条件错误函数 $A(p_1)$，并验证它满足 $A(p_1)=\max\{p_2:C(p_1,p_2)\le c\}$。</div>
<details><summary>展开答案</summary>
<p>$C(p_1,p_2)=p_1p_2$，故 $p_1p_2\le c\iff p_2\le c/p_1$（$p_1>0$）。所以 $A(p_1)=c/p_1$（$\alpha_1<p_1<\alpha_0$），$A=1$（$p_1\le\alpha_1$），$A=0$（$p_1\ge\alpha_0$）。这正是 (6.11) 之前给出的分段函数。</p>
</details>
</div>

<div class="exercise">
<div class="exercise-q"><span class="exercise-label">练习 6.8</span> Müller–Schäfer 的预计划 $z$ 检验：$n=100$、$n_1=50$、$\alpha=0.025$。用 (6.12) 计算 $z_1=1.5$ 时的条件错误率，并解释这个数对第二阶段样本量决策的含义。</div>
<details><summary>展开答案</summary>
<p>$A(1.5)=1-\Phi(1.96\sqrt{100/50}-1.5\sqrt{50/50})=1-\Phi(2.772-1.5)=1-\Phi(1.272)=0.1017$。含义：若维持原设计，给定 $z_1=1.5$ 时最终拒绝的条件概率约为 10.2%；新设计的第二阶段检验只要条件错误率不超过 10.2%，水平就安全。</p>
</details>
</div>

<div class="exercise">
<div class="exercise-q"><span class="exercise-label">练习 6.9</span> 为什么 $\operatorname{Err}_{\max}(1.96)=0.0616$ 远大于名义 $\alpha=0.025$？这个结果说明了什么？</div>
<details><summary>展开答案</summary>
<p>因为「在两种样本量之间按数据选」的最坏规则会系统性地挑选条件错误率更大的样本量，把拒绝概率放大到约 2.5 倍。它说明：只要调整规则未知，未加权 $z$ 检验用 1.96 不可能保持 0.025；必须把临界值提高到 2.0537，或改用条件错误函数 $A_{\max}$。这是自适应设计必要性的定量证据。</p>
</details>
</div>

<div class="exercise">
<div class="exercise-q"><span class="exercise-label">练习 6.10</span> 双侧 Fisher 检验，$\alpha=0.25$，$c_{\alpha/2}=0.0271$。一致性阈值 $\tilde\alpha_1=0.5-\sqrt{0.25-c}$ 是多少？若某人取 $\alpha_1=0.02$，会有什么问题？</div>
<details><summary>展开答案</summary>
<p>$\tilde\alpha_1=0.5-\sqrt{0.2229}=0.02791$。若 $\alpha_1=0.02<0.02791$，条件 (6.18) 被违反，两个单侧检验的拒绝域可能相交：同一个样本可能同时拒绝 $\theta\le0$ 与 $\theta\ge0$，逻辑矛盾。必须把 $\alpha_1$ 提高到阈值以上（本例 0.035）。</p>
</details>
</div>

<div class="exercise">
<div class="exercise-q"><span class="exercise-label">练习 6.11</span> 多阶段 Fisher 的递归组合：$\alpha=0.025$，$c=0.00380$，若第一阶段 $p_1=0.05$，第二阶段可用阈值是多少？若第一阶段 $p_1=0.005$ 呢？</div>
<details><summary>展开答案</summary>
<p>$p_1=0.05$：阈值 $0.00380/0.05=0.0760$。$p_1=0.005$：它仍大于 $c_\alpha=0.00380$，所以继续，阈值 $0.00380/0.005=0.760$。如此大的阈值意味着第二阶段几乎必然拒绝；这不违反总水平，因为条件在 $p_1=0.005$ 这个概率很小的事件上。</p>
</details>
</div>

## 英汉术语

| 英文 | 中文 | 说明 |
|---|---|---|
| conditional invariance principle | 条件不变性原理 | 条件分布不变 ⇒ 与期中数据独立 |
| combination test | 组合检验 | 用 $C(p_1,p_2)$ 合并两阶段 $p$ 值 |
| conditional error function | 条件错误函数 | 给定 $p_1$ 时允许的最大 $p_2$ |
| p-clud | 条件保守性 | $P(p_k\le u)\le u$ 的条件版本 |
| non-stochastic curtailment | 非随机截尾 | 判据必然成立而提前停止 |
| Fisher's product test | Fisher 乘积检验 | $C=p_1p_2$，$\chi^2_4$ |
| weighted Fisher | 加权 Fisher | $C=p_1p_2^w$ |
| inverse normal combination | 反正态组合 | $C=1-\Phi(w_1\Phi^{-1}(1-p_1)+w_2\Phi^{-1}(1-p_2))$ |
| weighted z-score test | 加权 $z$ 检验 | 冻结权重的累积统计量 |
| information fraction | 信息分数 | $t_k=\mathcal I_k/\mathcal I_K$ |
| sample size reassessment | 样本量重估 | 期中根据数据改 $n_2$ |
| conditional power | 条件功效 | 给定期中数据后最终拒绝的概率 |
| futility boundary | 无效界 | $p_1\ge\alpha_0$ 时接受 $H_0$ |
| binding futility | 约束性无效界 | 参与水平计算，必须执行 |
| non-binding futility | 非约束性无效界 | 不参与水平计算，可不执行 |
| circular conditional error function | 圆形条件错误函数 | Proschan–Hunsberger |
| CRP principle | 条件拒绝概率原则 | Müller–Schäfer |
| type I error maximization | I 类错误最大化 | 最坏调整规则下的水平 |
| treatment-stage interaction | 治疗–阶段交互 | 两阶段效应方向/大小不一致 |
| logically consistent | 逻辑一致 | 两个单侧拒绝域不相交 |
| recursive combination test | 递归组合检验 | 把剩余水平继续组合 |
| non-stochastic curtailment | 非随机截尾 | 与「条件功效停止」相对 |

## 易错点

1. **把 $\alpha_1$ 当成「第一阶段的名义 $\alpha$」**。$\alpha_1$ 是早期拒绝概率，且与 $\alpha_0$、$c$ 共同满足 (6.1)；单独改一个会破坏水平。
2. **认为 Fisher 乘积检验可以随意设 $\alpha_1<c_\alpha$**。由于非随机截尾，$\alpha_1\ge c_\alpha$ 是硬约束；表 6.1 的所有 $\alpha_1$ 都不小于 $c_\alpha$。
3. **混淆「非随机截尾」与「条件功效停止」**。前者是确定性推理，后者是概率性决策。
4. **在样本量调整后使用经典累积统计量**。必须用冻结权重的 $\tilde Z_2$，否则水平失控；rpact 会对此给出警告。
5. **用实际样本量重算权重**。这会把自适应设计伪装成经典设计，破坏条件不变性。
6. **认为反正态组合「没有早期拒绝界」就等于「不能提前停止」**。可以设 $\alpha_1>0$，只是没有 Fisher 那种自带的界。
7. **把 $\alpha_0$ 当成「无效界越小越保守」**。$\alpha_0$ 越小，越早停止，但计入水平后会提高 $c$ 或 $\alpha_1$，反而可能提高功效；关键看是否约束。
8. **在非约束无效界下做功效分析却按约束情形算**。这会导致实际功效低于计划。
9. **认为条件错误函数与组合检验是两种不同的检验**。它们只是同一拒绝域的两种参数化；给定 $C$ 可求 $A$，给定 $A$ 可取 $C=p_2-A$。
10. **把圆形条件错误函数的 $\alpha_0$ 设到 0.5 以上**。$A(p_1)$ 会重新上升，违反非增要求。
11. **在双侧 Fisher 检验中忽略一致性条件**。只检查 $\alpha_1$ 是否满足水平条件，不检查 (6.16)–(6.18)，可能同时拒绝两个单侧假设。
12. **把多阶段 Fisher 的 $c_{\alpha_k}$ 一律写成 4 自由度**。第 $k$ 阶段应为 $\chi^2_{2k}$；只有两阶段最终分析才是 4 自由度。
13. **把多阶段 Fisher 的第一阶段拒绝界写成 $c_{\alpha_1}$ 后又用 4 自由度**。第一阶段是 2 自由度；书中 §6.2.2 的等 $\alpha$ 设计对第一阶段用了 4 自由度，属于另一种参数化，读表时要看清定义。
14. **认为 CRP 可以在任意期中分析处提前拒绝**。CRP 只允许「改设计」，不允许新增未预设的提前拒绝；提前拒绝需要条件错误率为 1。
15. **把 $\operatorname{Err}_{\max}$ 当作实际水平**。它是最坏调整规则下的上界；实际规则通常更保守，或改用 $A_{\max}$ 才能拿满水平。
16. **忽略两阶段队列独立的假定**。若第二阶段沿用第一阶段患者，条件分布不再简单，需第 9、10 章的方法。

## 原书问题记录

1. **rpact 输出在 EPUB 中全部是图片，且 alt 文本为自动生成的无意义描述。** 本章多处 rpact 输出图片的 alt 写着「chemical structure」「flow chart」等，不能据 alt 理解内容；本教程只转录正文明确给出的数值，并用公式重算。
2. **§6.2.4 非约束无效界的例子把 $c_\alpha$ 写成 $0.00087$。** 对 $\alpha=0.05$，$c_\alpha=0.00870$；$0.00087$ 少了一个零，疑为排版错误。本教程按 $0.00870$ 理解。
3. **表 6.2 的 $c_{\alpha_2}$ 列容易被误读为「第一阶段的阈值」。** 等局部水平设计中第一阶段的拒绝界是 $\alpha^*$ 本身（$p_1\le\alpha^*$ 即拒绝），$c_{\alpha^*}=\exp(-\chi^2_{4,1-\alpha^*}/2)$ 只是第二阶段的乘积阈值；两者数值相差一个量级。本教程在 6.2.2 节把这两个角色分开写，6.5 节再说明与 $\chi^2_{2k}$ 定义的关系。
4. **表 6.2 的 $c_{\alpha_2}$ 列有排版截断。** EPUB 表格中 $\alpha=0.01,\alpha_0=0.5$ 的 $c$ 显示为「8e-04」，应为 $0.00080$（本机复算 $0.00080$）；不影响 $\alpha^*$。
5. **图 6.9 用 $\alpha=0.25$「for illustrative purposes」。** 这个水平在真实试验中不常见，读者容易把 $c_{\alpha/2}=0.0271$ 误当成 $\alpha=0.05$ 的值；本教程在 6.4.3 节明确标注。
6. **式 (6.8) 在 EPUB 中排版为嵌套 `aligned`，三层括号容易看错。** 本教程按「$\alpha_0-F(u_1,u_{1-\alpha})+F(u_0,u_{1-\alpha})=\alpha$」整理，已用 R 复算验证。
7. **§6.2.5 的固定设计样本量 504 与公式 502 有约 0.3% 的差。** 书中先按公式得约 502，再按 OF 膨胀与偶数取整得 504；教程保留两者，未把 504 说成公式直接结果。
8. **译本标题重复（英文 + 中文）**。`chapter16.html` 的每个标题都出现两次（原文与译文），抽取时需去重；本教程以中文标题为准，英文仅用于核对术语。
9. **表中 $\alpha_1$ 的有效数字不统一。** 表 6.1 给 4 位小数，表 6.2 给 4 位，表 6.3 给 3–5 位；复算时不要用表值反推高精度量，应以公式重新求解。
10. **「$\alpha_0=1$ 时 $\alpha_1=c_\alpha$」在正文中未显式证明。** 由 (6.4) 令 $\alpha_0=1$ 即得 $\alpha_1+c(0-\ln\alpha_1)=\alpha$，而 $c_\alpha$ 的定义正是 $c(1-\ln c)=\alpha$，故 $\alpha_1=c$。本教程补上这一步。

## 复习清单

- [ ] 能用自己的话说明条件不变性原理，并解释「条件分布不变 ⇒ 与期中数据独立」。
- [ ] 能写出组合检验的四个要素和水平条件 (6.1)。
- [ ] 能解释 p-clud (6.2) 为什么允许保守的逐阶段检验。
- [ ] 能由 $\chi^2_4$ 推出 Fisher 的 $c_\alpha$ 并算出 0.00870 / 0.00380。
- [ ] 能解释非随机截尾，并说明它与条件功效停止的区别。
- [ ] 能用 (6.4) 手算 $\alpha=0.05,\alpha_0=0.5$ 时的 $\alpha_1=0.0233$。
- [ ] 能区分表 6.1 与表 6.2 的两种设计哲学。
- [ ] 能写出加权 Fisher 的 (6.5)/(6.6)，并解释 $w$ 与 $t_1$ 的关系。
- [ ] 能写出反正态组合 (6.7)，并证明 $\tilde Z_2$ 标准正态。
- [ ] 能说明反正态组合与两阶段成组序贯的等价性。
- [ ] 能用 (6.8) 复算 $\alpha_1=0.00443$（至少理解每一项的含义）。
- [ ] 能解释「重尾」与治疗–阶段交互的关系。
- [ ] 能说明样本量调整后为什么要冻结权重，以及错权的代价。
- [ ] 能复述功率损失在 $[1/4,4]$ 内小于约 3% 的结论及其前提。
- [ ] 能写出条件错误函数的水平条件 (6.9)，并解释 $A(p_1)$ 的几何意义。
- [ ] 能写出圆形条件错误函数 (6.10)，并说明为什么 $\alpha_0\le0.5$。
- [ ] 能用 $A(p_1)=\max\{p_2:C\le c\}$ 在组合检验与条件错误函数之间转换。
- [ ] 能复述 CRP 原则 (6.14) 及其三个优点、两个限制。
- [ ] 能推导 $A_{\max}(z_1;u)$ 的三段式与 $\operatorname{Err}_{\max}(u)$ 的闭式。
- [ ] 能说明双侧检验为什么要把 $\alpha$ 分给两个单侧假设，并写出三个一致性条件。
- [ ] 能写出多阶段反正态组合 (6.21)/(6.22) 与 Fisher 的 (6.23)。
- [ ] 能复算递归组合 $p_1=0.08\Rightarrow0.0475$。

## 下一讲预告

第 7 章《自适应设计的决策工具》把本章的框架变成**可操作的决策**：期中看到数据后，到底要不要改样本量？改多少？条件功效（conditional power）、预测功效（predictive power）、Chuang–Lai、Bauer–Köhne 的条件功效曲线，以及基于这些量的样本量重估规则。第 7 章还会讨论「改样本量会不会泄露信息」「调整规则要不要写进方案」等实务问题。读完第 6 章，你已经有了「怎么保证水平」的地基；第 7 章回答「怎么决定改多少」。

## 自检

<div class="check">
<div class="check-q"><span class="label">自检 6.1</span> 用一句话解释：为什么组合检验在样本量可以任意调整时仍能控制 I 类错误？</div>
<div class="check-a"><details><summary>展开答案</summary>
<p>因为第二阶段的 $p$ 值在给定期中数据与设计后条件均匀，与期中数据独立；组合统计量的原假设分布不依赖调整规则，水平条件 (6.1) 只需在「两个独立均匀 $p$ 值」下验证一次。</p>
</details></div>
</div>

<div class="check">
<div class="check-q"><span class="label">自检 6.2</span> Fisher 乘积检验与反正态组合检验，哪一个更容易在「第一阶段不显著、第二阶段显著」时拒绝？为什么？</div>
<div class="check-a"><details><summary>展开答案</summary>
<p>Fisher 乘积检验。它的拒绝边界 $p_2=c/p_1$ 在 $p_1$ 大时仍贴近 $p_2$ 轴（重尾），保留了大量「第一阶段弱、第二阶段强」的区域；反正态组合的边界下降更快，这类区域更小。</p>
</details></div>
</div>

<div class="check">
<div class="check-q"><span class="label">自检 6.3</span> 如果试验已经开始了，方案里没有写自适应设计，但期中发现效应远高于预期、想减样本量，应该用哪套框架？为什么？</div>
<div class="check-a"><details><summary>展开答案</summary>
<p>CRP 原则（Müller–Schäfer）。它从原计划的常规检验出发，计算条件 I 类错误率，允许在未预见的期中分析处改设计；不调整时仍回到原检验。组合检验需要在方案中预先指定组合函数与边界，不适合「事后才想改」的情形。但要注意：CRP 不允许在未预设的期中分析处提前拒绝，只能改设计。</p>
</details></div>
</div>
