# 第 1 章　重复显著性检验

> 这一章不急着给出 Pocock 或 O'Brien–Fleming 的名字，而是先把一个更基本的问题算清楚：**同一批数据每多看一次，I 类错误会涨多少？** 答案不是「涨一点」，而是两阶段就从 0.05 涨到 0.0831；如果计划看 50 次、每次都拿 1.96 当临界值，会涨到 0.3205。本章的主线因此是三件事：成组序贯统计量的联合分布、用二维正态积分算出的具体数字、以及把任意阶段数都算得动的递归积分公式。
>
> **页码说明**：据 EPUB 目录，第 1 章起于印刷页 3；章末页目录未列，未用 PDF 复核。本书只有 EPUB，不做「PDF 页 = 印刷页 + 23」的换算。
>
> **阅读建议**：1.1–1.3 是主线，必须自己算一遍两阶段例子；1.4 递归积分技术性较强，初次阅读可以先看「为什么需要它」和数值结果，推导留到第二遍。全章对应原书 4 个小节、4 幅图、1 张表。

## 学习目标

学完这一讲，你应该能：

1. 说清「重复显著性检验」与「序贯概率比检验」两类进路的区别，以及本书为什么从前者讲起；
2. 写出成组序贯的累积均值 $\bar X^{(k)}$、阶段统计量 $Z_k$、累积统计量 $Z_k^*$，并解释为什么 $Z_k^*$ 的权重与 $\sqrt{n_k}$ 成比例、且权重之和不为 1；
3. 推导 $\operatorname{Cov}(Z_k^*,Z_{k'}^*)=\sqrt{\sum_{\tilde k\le k}n_{\tilde k}/\sum_{\tilde k\le k'}n_{\tilde k}}$，并说明等样本量两阶段时相关系数为 $1/\sqrt2$；
4. 写出典范联合分布：均值向量 $\vartheta_k=\delta\sqrt{\sum_{\tilde k\le k}n_{\tilde k}}$、相关矩阵由信息分数决定；
5. 用二维正态积分复算两阶段「两次都用 1.96」的 I 类错误 0.0831，并把它分解为阶段 1 的 0.05 与阶段 2 的 0.0331；
6. 比较三种调整：Bonferroni 的 2.241（0.0428，保守）、数值搜索的 2.178（恰好 0.05，$\alpha'=0.0294$）、以及 2.797/1.977 的非常数边界；
7. 读懂表 1.1：为什么同样的未调整临界值，查看次数越多 I 类错误越大；为什么 $\alpha$ 越小，相对膨胀越严重；
8. 区分继续域与拒绝域，能计算带无效性停止的两阶段设计（继续域 $(1,2.178)\cup(-2.178,-1)$）的 I 类错误 0.0458，并解释为什么把 $u$ 降到 2.140 才恰好耗尽 0.05；
9. 用「平移继续域与拒绝域」的方法计算效能，用继续概率计算平均样本量 ASN；
10. 比较两个两阶段设计在 $\delta=0.5$ 时的效能与 ASN：0.818 / 27.1 与 0.853 / 29.5，并解释「最大样本量更大、平均样本量更小」的权衡；
11. 复算 $\delta=0.4$、目标效能 80% 的样本量：$n_1=n_2=28$，最大样本量 56 比固定设计的 50 多 12%，ASN 42.7；
12. 写出递归积分公式 (1.18)–(1.21)，解释「部分密度」为什么不是密度、增量为什么独立、以及它怎样把 $K$ 维积分换成 $K-1$ 次一元积分；
13. 说清 base R 的 Simpson 实现与 rpact 的 7 点 Newton–Cotes 是什么关系，为什么 801 点能把表 1.1 的 42 个格点复现到 5 位小数；
14. 说出本章**还没有**给什么：怎样系统地构造边界、怎样算整体 p 值与置信区间、怎样做点估计——这些分别是第 2、3、4 章的任务。

## 先修检查

这一章是全书的技术起点。下面几项不熟，后面的公式会变成符号搬运；先补哪一项，再往下读。

| 概念 | 在哪讲过 | 一句话回顾 |
|---|---|---|
| 假设检验与 p 值 | 任意统计入门；《Clinical Trials: A Methodologic Perspective》 | $p=P_{H_0}(\text{观察到至少同样极端的结果})$；双侧 $z$ 检验的 $p=2(1-\Phi(\lvert z\rvert))$ |
| 标准正态与分位数 | 概率论教材 | $\Phi^{-1}(0.975)=1.96$；$\Phi^{-1}(0.9875)=2.241$；$\Phi^{-1}(0.995)=2.576$ |
| 多元正态分布 | 多元统计教材 | 均值向量与协方差矩阵确定联合分布；二维时相关系数 $\rho$ 决定积分区域形状 |
| 协方差与相关系数 | 概率论教材 | $\operatorname{Corr}(X,Y)=\operatorname{Cov}(X,Y)/(\sigma_X\sigma_Y)$；线性变换后仍为正态 |
| 条件概率与独立增量 | 概率论教材 | 给定前期数据，后续增量与前期独立；这是递归积分的支点 |
| 数值积分 | 数值分析教材 | Simpson 法则用抛物线近似；端点与断点会损失精度；网格加密可检验收敛 |
| R 基础 | 任意 R 入门 | 会写函数、循环、`outer`、`uniroot`；本机另装 `mvtnorm` 用于二维正态概率 |

**建议**：如果只会「$p<0.05$ 就显著」，先手算一遍 1.2 节的两阶段例子，再读 1.3 节；不要直接跳到第 2 章的 Pocock/OBF 公式，否则「为什么边界长那样」会没有来由。

## 1.1　引言：重复检验为什么会抬高 I 类错误

### 两类序贯进路

序贯设计有两条思想线索，读者容易混在一起：

- **重复显著性检验**：预先规定在哪些信息时点看数据，每次都用当前累积数据做一次显著性检验；为了守住整体 I 类错误，把每次的临界值调严。Pocock、O'Brien–Fleming、Wang–Tsiatis、α 消耗函数都属于这条线。
- **序贯概率比检验（SPRT）与三角形方案**：用 I 类错误与 II 类错误的概率直接确定停止边界；Wald 的 SPRT 在平均样本量意义下最优，Whitehead 的三角形方案把停止域画成两条在试验结束时相交的直线。

本书走第一条线。原因不是 SPRT 不重要，而是**确证性临床试验的常规形态**更接近第一条：分析时点由数据监查委员会与运营节奏决定，终点往往是固定随访期，试验需要一个明确的最大样本量与「在第几次分析拒绝」的规则。第 1 章先把这条线的基本统计量立起来，第 2–3 章再系统比较不同边界。

两条线并非互不相干。Armitage 等人 1969 年的递归积分、McPherson 与 Armitage 1971 年的理论、Siegmund 1985 年用更新理论得到的近似，都是共用的数学基础；Whitehead 2001 年甚至主张不必把成组序贯从更广的序贯方法家族中分出去。本书保留区分，是为了教学与监管沟通的方便，不是为了制造两个互不相通的学科。

### 一个两阶段的思想实验

设想一项试验，计划入组 40 人，分两次、每次 20 人。第一次分析时算 $Z_1^*$，第二次算 $Z_2^*$。如果两次都用固定样本的临界值 1.96，那么：

- 第一次 $|Z_1^*|\ge1.96$ 就拒绝，概率 0.05；
- 第一次没拒绝（$|Z_1^*|<1.96$），继续入组，第二次 $|Z_2^*|\ge1.96$ 也拒绝。**这部分概率不是 0.05 的一部分，而是额外加上去的。**

两阶段合计 0.0831，比 0.05 多出 0.0331。多出来的部分来自「第一次差一点、第二次补上」的路径。查看次数越多，这类路径越多，膨胀越严重。表 1.1 把这件事算到了 50 次：$\alpha=0.05$ 时 0.3205，$\alpha=0.001$ 时 0.01172。

### 为什么临床试验仍要做期中分析

既然多看会膨胀错误率，为什么还要看？书里给了三类理由，值得按原文记住：

- **伦理**：如果疗法已被证明明显优于对照，继续让患者接受较差治疗不合理；如果观察到严重不良事件，也应尽早停止。
- **经济与组织**：提前停止可以节省样本、时间与资源；有效的疗法可以更早进入后续研究或临床使用。
- **质量**：期中分析可以检查试验执行质量（入组、依从、终点测量），必要时改进。

安全性监查与有效性期中分析不是一回事。严重不良事件的停止通常由安全性与数据监查委员会（SMDC/DMC）按 GCP 与预案处理，不承担确证性疗效检验的 α 分配；本书讨论的是后者，即**用同一套 I 类错误预算**支撑的疗效边界。

### 本章在全书的位置

本章只做三件事：建立联合分布（1.2）、算效能与 ASN（1.3）、给出递归积分（1.4）。它不回答「哪种边界最好」，也不回答「期中之后怎样估计」。这两件事分别属于第 2–3 章与第 4 章。读的时候要抵抗「提前翻到 Pocock 公式」的冲动：如果不知道联合分布为什么是那个相关矩阵，后面的边界只是一个查表数字。

## 1.2　基础知识

### 1.2.1 固定样本检验的复习

设有独立观测 $X_1,\ldots,X_{n_\mathrm f}\sim N(\mu,\sigma^2)$，$\sigma^2$ 已知，检验

\[
H_0:\mu=\mu_0 \quad\text{对}\quad H_1:\mu\ne\mu_0 .
\]

检验统计量为

\[
Z=\frac{\bar X-\mu_0}{\sigma}\sqrt{n_\mathrm f},
\]

在 $H_0$ 下服从标准正态。若 $|z|\ge u=\Phi^{-1}(1-\alpha/2)$ 则拒绝；等价地，$p=2(1-\Phi(|z|))\le\alpha$ 则拒绝。这个模型看似只适用于「已知方差的正态均值」，但第 5 章会说明它可以作为许多情形的原型：二分类的率的检验、生存数据的对数秩检验，在适当的标准化后都近似落到同一个联合正态结构上。

固定样本的关键是：**只在一个信息量 $n_\mathrm f$ 上做一次决策**。I 类错误由一次尾概率给出，不需要多重性调整。

### 1.2.2 成组序贯的统计量

现在把一次分析拆成 $K$ 次。第 $k$ 阶段入组 $n_k$ 人，$N=\sum_{k=1}^K n_k$ 是最大样本量。到第 $k$ 阶段为止的累积均值为

\[
\bar X^{(k)}=\frac{1}{\sum_{\tilde k=1}^k n_{\tilde k}}\sum_{\tilde k=1}^k n_{\tilde k}\bar X_{\tilde k},
\tag{1.1}
\]

其中 $\bar X_{\tilde k}$ 是第 $\tilde k$ 阶段的阶段内均值。用于检验 $H_0$ 的累积统计量是

\[
Z_k^*=\frac{\bar X^{(k)}-\mu_0}{\sigma}\sqrt{\sum_{\tilde k=1}^k n_{\tilde k}},
\tag{1.2}
\]

在 $H_0$ 下服从标准正态。也可以先算阶段统计量

\[
Z_k=\frac{\bar X_k-\mu_0}{\sigma}\sqrt{n_k},
\]

再把 (1.2) 写成加权和：

\[
Z_k^*=\frac{\sum_{\tilde k=1}^k \sqrt{n_{\tilde k}}Z_{\tilde k}}{\sqrt{\sum_{\tilde k=1}^k n_{\tilde k}}}.
\tag{1.3}
\]

这里有两个容易讲错的地方：

1. **权重与 $\sqrt{n_{\tilde k}}$ 成比例，不是与 $n_{\tilde k}$ 成比例。** 因为 $Z_{\tilde k}$ 本身已经乘过 $\sqrt{n_{\tilde k}}$，再按样本量加权会重复计算信息。
2. **权重之和不等于 1。** 对 $K=2$、$n_1=n_2$，两个权重都是 $\sqrt{n}/\sqrt{2n}=1/\sqrt2$，两项之和为 $\sqrt2$。所以 $Z_k^*$ 不是各阶段 $Z_k$ 的加权平均，而是一个标准化后的累积和。

$Z_1^*,\ldots,Z_K^*$ 显然不独立：它们共享前面的观测。$Z_k^*$ 与 $Z_{k'}^*$（$k<k'$）的协方差为

\[
\operatorname{Cov}(Z_k^*,Z_{k'}^*)
=\frac{\sqrt{\sum_{\tilde k=1}^k n_{\tilde k}}}{\sqrt{\sum_{\tilde k=1}^{k'} n_{\tilde k}}}.
\tag{1.4}
\]

由于每个 $Z_k^*$ 的方差都是 1，(1.4) 同时就是相关系数。写成一般形式：

\[
\Sigma_{kk'}=\frac{\sqrt{\sum_{\tilde k=1}^{\min\{k,k'\}} n_{\tilde k}}}{\sqrt{\sum_{\tilde k=1}^{\max\{k,k'\}} n_{\tilde k}}}.
\tag{1.6}
\]

均值向量也不难得到：

\[
\vartheta_k=\operatorname{E}(Z_k^*)=\frac{\mu-\mu_0}{\sigma}\sqrt{\sum_{\tilde k=1}^k n_{\tilde k}}
=\delta\sqrt{\sum_{\tilde k=1}^k n_{\tilde k}},
\tag{1.5}
\]

其中 $\delta=(\mu-\mu_0)/\sigma$ 是标准化效应量。于是

\[
\boldsymbol Z^*=(Z_1^*,\ldots,Z_K^*)^T\sim N_K(\boldsymbol\vartheta,\boldsymbol\Sigma),
\]

这就是成组序贯的**典范联合分布**。

为什么一定是多元正态？因为可以把 $\boldsymbol Z^*$ 写成独立标准正态向量的线性变换：

\[
\boldsymbol Z^*=\boldsymbol A\boldsymbol U+\boldsymbol a,
\tag{1.7}
\]

其中 $\boldsymbol U=(U_1,\ldots,U_K)^T$ 是独立标准正态，$\boldsymbol a=\boldsymbol\vartheta$，而 $\boldsymbol A$ 是下三角矩阵，其元素为

\[
A_{k,i}=
\begin{cases}
\dfrac{\sqrt{n_i}}{\sqrt{n_1+\cdots+n_k}}, & i\le k,\\[6pt]
0, & i>k.
\end{cases}
\]

直接验证 $\boldsymbol A\boldsymbol A^T=\boldsymbol\Sigma$ 即可。$A_{k,i}$ 的直观含义是：第 $i$ 阶段的新观测对第 $k$ 阶段累积统计量的贡献比例。若把 $n_i$ 换成信息增量 $\tau_i=n_i/n_1$，形式完全一样。

> **原书此处有一个版式问题。** EPUB 中 $\boldsymbol A$ 的显示式只有 PNG（`978-3-031-89669-9_1_Equ54_HTML.png`），没有 MathML 或可用的 alt 文本；该 PNG 的 alt 甚至被自动写成「含苯环与羟基的化学结构」。上面这个 $A_{k,i}$ 是按 (1.7) 与 (1.4) 的定义重建的，并用 $\boldsymbol A\boldsymbol A^T=\boldsymbol\Sigma$ 做了数值校验（见 `code/chapter-01.R` 第 2 节，最大偏差 $2.2\times10^{-16}$）。译本在这里只剩「分别为」和「以及 $\boldsymbol a=\cdots$」，中间的矩阵缺失。

### 1.2.3 两阶段示例：1.96 的代价

取 $K=2$、$n_1=n_2$，则 $\operatorname{Corr}(Z_1^*,Z_2^*)=1/\sqrt2$。两个阶段都用 $u=1.96$。I 类错误为

\[
\begin{aligned}
P_{H_0}(|Z_1^*|\ge1.96\ \text{or}\ |Z_2^*|\ge1.96)
&=P_{H_0}(|Z_1^*|\ge1.96)+P_{H_0}(|Z_1^*|<1.96,\ |Z_2^*|\ge1.96)\\
&=2\Phi(-1.96)+2\big(F(1.96,-1.96)-F(-1.96,-1.96)\big)\\
&=0.05+0.0331=0.0831,
\end{aligned}
\tag{1.8}
\]

其中 $F$ 是相关系数 $1/\sqrt2$ 的二维标准正态累积分布函数。第一项是阶段 1 的尾概率；第二项是「阶段 1 落在继续域、阶段 2 越界」的联合概率。两个阴影区域（左上与左下）积分相同，所以第二项前面乘 2。

这 0.0331 不是小数目：它相当于把 0.05 放大了 66%。如果试验设计者只在方案里写「期中与最终均用 0.05」，实际保证的水平是 0.083，不是 0.05。

**Bonferroni 校正**：把每次的标称水平取为 $\alpha/2=0.025$，等价于临界值

\[
u'=\Phi^{-1}(1-\alpha/4)=\Phi^{-1}(0.9875)=2.241.
\]

代入 (1.8) 得 0.0428，低于 0.05。Bonferroni 有效，但保守：它没有利用「两次检验正相关」这一事实，把每次都当成独立处理，因而没有把 $\alpha$ 用尽。

**精确的常数边界**：通过数值搜索，使总 I 类错误恰为 0.05 的常数临界值是

\[
P_{H_0}(|Z_1^*|\ge2.178\ \text{or}\ |Z_2^*|\ge2.178)=0.05,
\tag{1.9}
\]

即 $u'=2.178$，对应每阶段标称水平

\[
\alpha'=2(1-\Phi(2.178))=0.0294.
\]

**非常数边界**：常数解不是唯一解。例如

\[
P_{H_0}(|Z_1^*|\ge2.797\ \text{or}\ |Z_2^*|\ge1.977)=0.05,
\tag{1.10}
\]

于是可以在期中用 2.797、最终用 1.977，同样得到水平 0.05 的检验。前者更严、后者更松，整体仍守 0.05。事实上，把 $\alpha$「分摊」到两个阶段的方式有无穷多种，对应无穷多组临界值。常数边界源于 Pocock (1977)，单调递减边界源于 O'Brien–Fleming (1979)，第 2 章会系统讨论。

### 1.2.4 表 1.1：最多 50 次查看

表 1.1 把「每次都用未调整临界值 $u=\Phi^{-1}(1-\alpha/2)$」的 I 类错误算到了 $K=50$。原表在 EPUB 中是独立文件 `Table_01_0001_0001.xhtml`，假定各阶段样本量相等。摘录：

| $K$ | $\alpha=0.001$（$u=3.291$） | $\alpha=0.01$（$u=2.576$） | $\alpha=0.05$（$u=1.960$） |
|---:|---:|---:|---:|
| 1 | 0.00100 | 0.01000 | 0.05000 |
| 2 | 0.00186 | 0.01766 | 0.08312 |
| 3 | 0.00257 | 0.02366 | 0.10726 |
| 5 | 0.00372 | 0.03274 | 0.14169 |
| 10 | 0.00569 | 0.04738 | 0.19336 |
| 20 | 0.00808 | 0.06403 | 0.24791 |
| 30 | 0.00963 | 0.07444 | 0.28016 |
| 40 | 0.01079 | 0.08204 | 0.30293 |
| 50 | 0.01172 | 0.08803 | 0.32045 |

三个读法：

1. **绝对膨胀随 $K$ 增大而增大，但增速递减。** $\alpha=0.05$ 时，$K=2$ 已到 0.083，$K=10$ 到 0.193，$K=50$ 到 0.320；前 10 次就贡献了大部分膨胀。
2. **相对膨胀在 $\alpha$ 更小时更严重。** $K=50$ 时，0.32045/0.05 = 6.4 倍，0.08803/0.01 = 8.8 倍，0.01172/0.001 = 11.7 倍。因为小 $\alpha$ 的尾概率更小，重复查看的「额外机会」相对更显著。
3. **不要把 0.3205 当成「50 次查看的 I 类错误上限」以外的解释。** 它是在「每次都用 1.96、阶段等规模、$H_0$ 为真」这一组假定下算出的；换成不同边界或不同信息时点，数字会变。

原书用 rpact 的 `getGroupSequentialProbabilities()` 复算。对 $\alpha=0.05$、$K=3$，它按阶段给出「到达该阶段且统计量小于 $-1.96$、$1.96$、$\infty$」的累积概率；由对称性，

\[
0.05+2\times0.01656+2\times0.01207=0.10726.
\]

这三个数分别对应阶段 1 的双侧尾概率、阶段 2 的单侧新增、阶段 3 的单侧新增。用递归积分复算时，阶段 2 的双侧新增是 0.03312，阶段 3 是 0.02414，与表 1.1 的 0.10726 一致（见 R 输出第 4 节）。

### 1.2.5 一般的继续域与拒绝域

最简单的设计里，拒绝域是继续域的补集：$Z_k^*\in\overline{\mathscr C_k^*}$ 就拒绝。此时

\[
P_{H_0}\left(\bigcup_{k=1}^K\{Z_k^*\in\overline{\mathscr C_k^*}\}\right)
=1-P_{H_0}\left(\bigcap_{k=1}^K\{Z_k^*\in\mathscr C_k^*\}\right)=\alpha.
\tag{1.11}
\]

等价地，按「首次越界」分解：

\[
P_{H_0}(Z_1^*\in\overline{\mathscr C_1^*})
+P_{H_0}(Z_1^*\in\mathscr C_1^*,Z_2^*\in\overline{\mathscr C_2^*})
+\cdots+
P_{H_0}(Z_1^*\in\mathscr C_1^*,\ldots,Z_{K-1}^*\in\mathscr C_{K-1}^*,Z_K^*\in\overline{\mathscr C_K^*}).
\tag{1.12}
\]

但**拒绝域一般不是继续域的补集**。例如无效性停止：第一阶段如果效应太小，就不再继续，但也不拒绝 $H_0$。这时继续域是 $(-u,-f)\cup(f,u)$，而拒绝域仍可能是 $|Z_k^*|\ge u$。一般地，以 $\mathscr R_k^*$ 记第 $k$ 阶段的拒绝域，I 类错误为

\[
\begin{aligned}
P_{H_0}(Z_1^*\in\mathscr R_1^*)
&+P_{H_0}(Z_1^*\in\mathscr C_1^*,Z_2^*\in\mathscr R_2^*)+\cdots\\
&+P_{H_0}(Z_1^*\in\mathscr C_1^*,\ldots,Z_{K-1}^*\in\mathscr C_{K-1}^*,Z_K^*\in\mathscr R_K^*).
\end{aligned}
\tag{1.13}
\]

以两阶段、$n_1=n_2$、$u=2.178$、继续域 $\mathscr C_1^*=(-2.178,-1)\cup(1,2.178)$ 为例。第一阶段 $|Z_1^*|<1$ 时因无效停止，永远不会在第二阶段拒绝。因此

\[
\begin{aligned}
\text{I 类错误}
&=P_{H_0}(|Z_1^*|\ge2.178)+P_{H_0}(1<|Z_1^*|<2.178,\ |Z_2^*|\ge2.178)\\
&=2\Phi(-2.178)+2\big(F(2.178,-2.178)-F(1,-2.178)+F(-1,-2.178)-F(-2.178,-2.178)\big)\\
&=0.0458.
\end{aligned}
\]

比 0.05 小，因为有一部分路径被无效性停止「提前拿走」，不可能再在最终分析拒绝。若要把 $\alpha$ 用尽，可以把临界值降到 $u_1=u_2=2.140$；数值搜索表明此时 I 类错误为 0.04996，约等于 0.05。**同样的 2.140 若配一个不含无效性停止的继续域 $(-2.140,2.140)$，I 类错误会是 0.0548，反而超了。** 这说明：边界数值与继续域是一个整体，不能拆开抄。

## 1.3　检验效能与平均样本量

### 1.3.1 平移区域计算效能

在 $H_1:\mu=\mu_1$ 下，$\boldsymbol Z^*$ 仍是多元正态，相关矩阵不变，只把均值向量换成 $\vartheta_k=\delta\sqrt{\sum_{\tilde k\le k}n_{\tilde k}}$，其中 $\delta=(\mu_1-\mu_0)/\sigma$。于是效能

\[
1-\beta(\mu)=P_\mu(Z_1^*\in\mathscr R_1^*)+\cdots+
P_\mu(Z_1^*\in\mathscr C_1^*,\ldots,Z_{K-1}^*\in\mathscr C_{K-1}^*,Z_K^*\in\mathscr R_K^*)
\]

可以通过「把继续域与拒绝域整体平移 $-\vartheta_k$」化为中心多元正态概率：

\[
\begin{aligned}
1-\beta(\mu)
&=P_{H_0}(Z_1^*\in\mathscr R_1^*-\vartheta_1)+\cdots\\
&\quad+P_{H_0}(Z_1^*\in\mathscr C_1^*-\vartheta_1,\ldots,Z_{K-1}^*\in\mathscr C_{K-1}^*-\vartheta_{K-1},Z_K^*\in\mathscr R_K^*-\vartheta_K).
\end{aligned}
\tag{1.14}
\]

这就是为什么同一套递归积分既能算 I 类错误、又能算效能：**只是积分区域平移了**。实现上没有第二套代码。

### 1.3.2 平均样本量

成组序贯的样本量是随机变量：早停就少，走到最后就多。平均样本量（ASN）为

\[
\operatorname{ASN}_{H_1}=n_1+\sum_{k=2}^K n_k\,P_{H_1}\left(\bigcap_{\tilde k=1}^{k-1}\{Z_{\tilde k}^*\in\mathscr C_{\tilde k}^*\}\right).
\]

它只依赖继续域，不依赖拒绝域：因为「能不能走到第 $k$ 阶段」只由前面是否继续决定。这一点常被忽略——两个拒绝域不同的设计，只要继续域相同，ASN 就相同；反过来，改变无效性边界会直接改变 ASN，却不改变效能公式的形式。

### 1.3.3 两个两阶段设计的比较

原书比较两个设计，$n_1=n_2=20$：

- **设计 A**：$u_1=u_2=2.140$，继续域 $(1,2.140)\cup(-2.140,-1)$，即 $|Z_1^*|<1$ 时因无效停止；
- **设计 B**：$u_1=u_2=2.178$，继续域 $(-2.178,2.178)$，不因无效停止。

两者都恰好耗尽 0.05。图 1.3 与 1.4 分别画出效能（实线）与 ASN（虚线）。关键读数：

| $\delta$ | 设计 A 效能 | 设计 A ASN | 设计 B 效能 | 设计 B ASN |
|---:|---:|---:|---:|---:|
| 0.00 | 0.050 | 25.70 | 0.050 | 39.41 |
| 0.25 | 0.294 | 28.20 | 0.313 | 37.10 |
| 0.50 | 0.818 | 27.08 | 0.853 | 29.54 |
| 0.75 | 0.988 | 22.06 | 0.996 | 22.40 |
| 1.00 | 0.9997 | 20.19 | 1.0000 | 20.22 |

三件事：

1. **效能几乎重合，但设计 B 略高。** $\delta=0.5$ 时 0.818 对 0.853。差别来自「第一阶段效应很小、但第二阶段仍拒绝」的路径；设计 B 不因无效停止，保留了这些路径。
2. **接近 $H_0$ 时设计 A 的 ASN 低得多。** $\delta=0$ 时 25.7 对 39.4。设计 A 在 $|Z_1^*|<1$ 时停止，因而大多数无效应试验只做第一阶段。
3. **效应很大时两者都接近 20。** 第一阶段就拒绝的概率接近 1，ASN 接近第一阶段样本量。

这不是「哪个设计更好」的问题，而是**权衡**：无效性停止用一点效能换大幅 ASN 节省；不加无效性停止则保留效能，但无效应时样本量更大。

### 1.3.4 样本量与最大样本量的权衡

固定 $\delta=0.40$、目标效能 80%，设计 B 需要 $n_1=n_2=28$：$n=27$ 时效能 79.7%，$n=28$ 时 81.1%。于是

- 最大样本量 $N=56$；
- 固定样本设计需要 $n_\mathrm f=50$（$n=49$ 时 79.95%，$n=50$ 时 80.74%）；
- 最大样本量膨胀 $(56-50)/50=12\%$；
- 但 $H_1$ 下 ASN 为 42.7，比 50 少 14.6%。

所以成组序贯设计的典型账本是：**最大样本量更大，平均样本量更小**。前者影响预算与招募上限，后者影响期望成本与伦理暴露。试验开始前必须把这两笔账一起算，不能只说「序贯设计更省样本」。

## 1.4　递归积分公式

### 1.4.1 为什么换成 $S_k$

直接对 $\boldsymbol Z^*$ 做 $K$ 维正态积分，维数一高就难算。Armitage 等人 1969 年的做法是换变量：

\[
S_k=\sum_{\tilde k=1}^k\sqrt{\frac{n_{\tilde k}}{n_1}}Z_{\tilde k},\qquad k=1,\ldots,K.
\tag{1.17}
\]

等样本量时 $S_k$ 就是各阶段 $Z_k$ 之和，常称为得分统计量。它的方差递推为

\[
\operatorname{Var}(S_k)=\operatorname{Var}(S_{k-1})+\tau_k,\qquad \tau_k=\frac{n_k}{n_1},
\]

且 $\operatorname{Cov}(S_k,S_{k'})=\sum_{\tilde k\le\min\{k,k'\}}\tau_{\tilde k}$。$S_k$ 与 $Z_k^*$ 的关系是

\[
S_k=\sqrt{\sum_{\tilde k=1}^k\tau_{\tilde k}}\;Z_k^*,
\]

所以区域按元素乘以同一个因子即可互换。用 $S_k$ 的好处是：**它的增量独立**。

### 1.4.2 部分密度与递推

成组序贯的结果由两件事刻画：最终统计量 $S_k$ 的取值，以及试验在第几阶段停止（记为 $M$）。前者连续、后者离散。Armitage 的公式对每个阶段定义「部分密度」$f_\delta(s_k,k)$：它只描述「恰好在第 $k$ 阶段越界」的那一部分概率质量，因此**不是**一个归一化的密度。

第一阶段：

\[
f_\delta(s_1,1)=
\begin{cases}
\phi(s_1-\tilde\vartheta_1), & s_1\notin\mathscr C_1,\\
0, & s_1\in\mathscr C_1.
\end{cases}
\tag{1.18}
\]

第二阶段：只有在 $s_1\in\mathscr C_1$ 时才继续，增量 $S_2-S_1=\sqrt{\tau_2}Z_2$ 与 $S_1$ 独立，服从 $N(\tilde\vartheta_2-\tilde\vartheta_1,\tau_2)$。于是

\[
f_\delta(s_2,2)=
\begin{cases}
\displaystyle\int_{\mathscr C_1}\frac{1}{\sqrt{\tau_2}}\,
\phi\!\left(\frac{(s_2-s_1)-(\tilde\vartheta_2-\tilde\vartheta_1)}{\sqrt{\tau_2}}\right)
\phi(s_1-\tilde\vartheta_1)\,ds_1, & s_2\notin\mathscr C_2,\\[8pt]
0, & s_2\in\mathscr C_2.
\end{cases}
\tag{1.19}
\]

一般地，

\[
f_\delta(s_k,k)=
\begin{cases}
p_\delta(s_k,k), & s_k\notin\mathscr C_k\ \text{或}\ k=K,\\
0, & \text{否则},
\end{cases}
\tag{1.20}
\]

其中

\[
p_\delta(s_k,k)=\int_{\mathscr C_{k-1}}p_\delta(s_{k-1},k-1)\,
\frac{1}{\sqrt{\tau_k}}\,
\phi\!\left(\frac{s_k-s_{k-1}-(\tilde\vartheta_k-\tilde\vartheta_{k-1})}{\sqrt{\tau_k}}\right)ds_{k-1}.
\tag{1.21}
\]

关键点是：**每一步只做一次一维积分**。$K$ 维积分被换成 $K-1$ 次一维积分的串联，计算量从指数级降到 $O(Kn^2)$（$n$ 为每阶段网格点数）。并且

\[
\sum_{k=1}^K\int_{\mathbb R\setminus\mathscr C_k}f_\delta(s_k,k)\,ds_k=1,
\]

可以作为实现是否正确的自检。

### 1.4.3 数值实现

原书说 rpact 的 `getGroupSequentialProbabilities()` 用 7 点 Newton–Cotes 求一元积分，并指出 Simpson 法则等其他方法本质结果相同；Schoenfeld (2001) 把递推写成矩阵乘法。本教程用 base R 写了一个 801 点 Simpson 版本：

- 网格在每个阶段的继续域 $[\ell_k,h_k]$ 上等距取点，端点正好落在边界上，避免「截断在网格中间」的一阶误差；
- 转移密度矩阵 $\phi(s_k-s_{k-1}-\Delta)$ 与上一阶段的部分密度做加权求和；
- 用 $\sum_k\text{exit}_k=1$ 与 `mvtnorm` 的 $K=4$ 独立计算做双重校验（差 $-2.2\times10^{-11}$）；
- 表 1.1 的 42 个格点全部复现到 5 位小数，最大绝对差 $4.8\times10^{-6}$。

浏览器里的交互图用同一套递推（241 点）实时计算；讲义中所有读数以 R 输出为准，JS 只负责交互，不承担新的数值结论。

## 教学补充

原书没有展开、但读者常卡住的三件事。

### 补充 A：相关矩阵就是信息分数

把 $\Sigma_{kk'}$ 写成信息分数 $t_k=\sum_{\tilde k\le k}n_{\tilde k}/N$：

\[
\operatorname{Corr}(Z_k^*,Z_{k'}^*)=\sqrt{\frac{t_k}{t_{k'}}}\quad(k<k').
\]

这不是巧合。$Z_k^*$ 是「用前 $t_k$ 份信息标准化的累积和」，两个累积和共享前 $t_k$ 份信息，相关系数就是共享比例的开方。等信息阶段的 $t_k=k/K$，于是 $\operatorname{Corr}(Z_k^*,Z_{k'}^*)=\sqrt{k/k'}$；两阶段就是 $1/\sqrt2$。

这个视角在第 3 章会变成 α 消耗函数的语言：**你不需要预先固定样本量，只需要在信息分数 $t$ 上指定花掉多少 $\alpha$**。相关矩阵与信息分数是同一件事的两种写法。

### 补充 B：期中 p 值不是整体 p 值

设第一阶段 $z_1^*=1.10$。阶段内 p 值 $2(1-\Phi(1.10))=0.271$，看起来「不显著」，于是继续。最终 $z_2^*=2.35$，阶段内 p 值 0.019，看起来「显著」。但**整份试验的 p 值不是 0.019**：你给过自己两次机会，第一次虽然没越界，却已经消耗了一部分「犯错误预算」。整体 p 值必须按样本空间排序（stage-wise ordering）计算，通常大于最终阶段的名义 p 值。第 4 章会给出定义与算法；本章只需记住：**不能把最终一次的 p 值直接当试验的 p 值报告**。

### 补充 C：从和式到组合检验

(1.3) 把 $Z_k^*$ 写成阶段统计量的加权和。如果第二阶段允许改设计（改样本量、改治疗臂），这个「和」就不再是唯一的汇总方式；第 6 章会改用组合检验：把各阶段的 p 值通过 Fisher 乘积、加权 Fisher 或逆正态组合起来，并证明在「期中设计可依赖前期数据、但不依赖未来数据」的条件下，I 类错误仍受控。**本章的独立增量结构是组合检验的种子**：先有 $S_k$ 的独立增量，才有后期阶段 p 值在 $H_0$ 下的均匀性。

## 案例 1.1　两阶段疫苗试验的边界选择（教学构造）

> **教学构造，非原书数据。** 下面的数字是为说明计算流程编造的，不对应任何真实疫苗试验。

某二期探索性疫苗试验，主要终点为接种后 28 天的中和抗体滴度（对数尺度，$\sigma=1$），计划两阶段、每阶段 20 人，$H_0:\mu=0$，双侧 $\alpha=0.05$，目标效应 $\delta=0.40$。团队在两种方案间犹豫：

- 方案 A：期中若 $|Z_1^*|<1$ 因无效停止；若 $1<|Z_1^*|<2.140$ 继续；越界则拒绝。
- 方案 B：不设无效性停止，继续域 $(-2.178,2.178)$。

**问题 1：两种方案的 I 类错误各是多少？** A 为 0.0500（$u=2.140$），B 为 0.0500（$u=2.178$）。两者都恰好耗尽；但 A 的 2.140 依赖「$|Z_1^*|<1$ 停止」这一继续域，不能把 2.140 单独搬到不含无效性停止的设计上——那样会得到 0.0548。

**问题 2：若真实效应 $\delta=0.40$，期望样本量各是多少？** A 为 $20+20\times P(1<|Z_1^*|<2.140)$；B 为 $20+20\times P(|Z_1^*|<2.178)$。在 $\delta=0.40$ 下，A 约 28.5，B 约 33.0。A 省样本，但 $\delta=0.5$ 时效能 0.818，低于 B 的 0.853。

**问题 3：实际观测 $z_1^*=1.10$，怎么走？** 方案 A 继续（落在 $(1,2.140)$），方案 B 也继续。假设最终 $z_2^*=2.35$：两种方案都在最终分析拒绝。但报告的 p 值不能写 0.019；要按整体 p 值算法（第 4 章）给出，并同时报告实际信息时间与停止阶段。

**问题 4：最大样本量与 ASN 怎样写进方案？** 方案 B 的最大样本量 56 比固定设计 50 多 12%，但 $\delta=0.4$ 下 ASN 42.7。方案里应同时写明「最大 56」「预期平均约 43」「若期中无效停止，平均可降至约 28」，并说明这些数字依赖的 $\delta$ 假定。只写「序贯设计更省样本」是不完整的。

## 交互演示

### 教程图 1.1　两阶段拒绝域：0.05 是怎么变成 0.0831 的

```html
<div class="viz" data-viz id="viz-01-plane">
  <div class="viz-head">
    <p class="viz-title">教程图 1.1　两阶段设计的拒绝域与 I 类错误分解</p>
    <p class="viz-sub">横轴第一阶段 $Z_1^*$、纵轴第二阶段 $Z_2^*$，相关 $1/\sqrt2$。竖条是期中拒绝，横条是继续后在最终拒绝，中间是继续域。拖动 $u$ 或点情景按钮，读数按二维正态积分实时计算。原书图 1.1、1.2 的教学重绘，非原书图片。</p>
  </div>
  <div class="viz-body">
    <div class="viz-controls">
      <div class="ctl">
        <label for="v1-u">常数临界值 u</label>
        <input type="range" id="v1-u" min="1.80" max="3.00" step="0.001" value="1.96">
        <output id="v1-uval">1.960</output>
      </div>
      <div class="ctl">
        <label for="v1-fut">继续域</label>
        <select id="v1-fut">
          <option value="0">|Z1*| &lt; u（不因无效停止）</option>
          <option value="1">1.0 &lt; |Z1*| &lt; u（|Z1*|&lt;1 因无效停止）</option>
        </select>
      </div>
      <div class="ctl">
        <label>快速设定</label>
        <span id="v1-quick" style="display:flex;flex-wrap:wrap;gap:6px">
          <button class="viz-btn" data-u="1.96" data-fut="0">1.96 未调整</button>
          <button class="viz-btn" data-u="2.178" data-fut="0">2.178 常数</button>
          <button class="viz-btn" data-u="2.140" data-fut="1">2.140 无效性</button>
          <button class="viz-btn" data-u="2.241" data-fut="0">2.241 Bonferroni</button>
        </span>
      </div>
    </div>
    <div id="v1-plane" class="chart-scroll"></div>
    <div class="viz-readout prose" id="v1-readout"></div>
    <div class="viz-legend">
      <span class="item"><span class="swatch" style="background:var(--series-1)"></span>阶段 1 拒绝（竖条）</span>
      <span class="item"><span class="swatch" style="background:var(--series-2)"></span>继续后阶段 2 拒绝（横条）</span>
      <span class="item"><span class="swatch" style="background:var(--accent-soft)"></span>继续域</span>
      <span class="item"><span class="swatch" style="background:var(--ink-3);opacity:.3"></span>无效停止</span>
    </div>
  </div>
</div>
<script>
(function () {
  function init() {
    var host = document.getElementById("v1-plane");
    if (!host || !window.GSDesign) return;
    var G = window.GSDesign;
    var uEl = document.getElementById("v1-u");
    var uOut = document.getElementById("v1-uval");
    var futEl = document.getElementById("v1-fut");
    var read = document.getElementById("v1-readout");
    var btns = document.querySelectorAll("#v1-quick button");

    function parts(u, fut) {
      var s1 = 2 * G.pnorm(-u), s2;
      if (!fut) {
        s2 = G.bvnRect(-u, u, -9, -u) + G.bvnRect(-u, u, u, 9);
      } else {
        s2 = G.bvnRect(1, u, -9, -u) + G.bvnRect(-u, -1, -9, -u) +
             G.bvnRect(1, u, u, 9) + G.bvnRect(-u, -1, u, 9);
      }
      return { s1: s1, s2: s2, tot: s1 + s2 };
    }

    function draw() {
      var u = parseFloat(uEl.value);
      var fut = futEl.value === "1";
      uOut.textContent = u.toFixed(3);
      host.innerHTML = "";
      var chart = new G.Chart(host, {
        height: 380,
        margin: { top: 26, right: 26, bottom: 46, left: 58 },
        xDomain: [-4, 4], yDomain: [-4, 4], xTicks: 5, yTicks: 5,
        xLabel: "第一阶段检验统计量 Z₁*", yLabel: "第二阶段检验统计量 Z₂*"
      });
      chart.setScales().axes();

      chart.rect(-u, -u, 2 * u, 2 * u, { color: "var(--accent-soft)", opacity: 0.55, radius: 2 });
      chart.rect(-4, -4, 4 - u, 8, { color: "var(--series-1)", opacity: 0.50 });
      chart.rect(u, -4, 4 - u, 8, { color: "var(--series-1)", opacity: 0.50 });

      if (!fut) {
        chart.rect(-u, u, 2 * u, 4 - u, { color: "var(--series-2)", opacity: 0.55 });
        chart.rect(-u, -4, 2 * u, 4 - u, { color: "var(--series-2)", opacity: 0.55 });
      } else {
        chart.rect(1, u, u - 1, 4 - u, { color: "var(--series-2)", opacity: 0.55 });
        chart.rect(-u, u, u - 1, 4 - u, { color: "var(--series-2)", opacity: 0.55 });
        chart.rect(1, -4, u - 1, 4 - u, { color: "var(--series-2)", opacity: 0.55 });
        chart.rect(-u, -4, u - 1, 4 - u, { color: "var(--series-2)", opacity: 0.55 });
        chart.rect(-1, -u, 2, 2 * u, { color: "var(--ink-3)", opacity: 0.16 });
        chart.text(chart.x(0), chart.y(1.5), "无效停止", { size: 10, anchor: "middle", color: "var(--ink-3)" });
      }

      chart.vline(-u, { dash: "4 4" });
      chart.vline(u, { dash: "4 4" });
      chart.hline(-u, { dash: "4 4" });
      chart.hline(u, { dash: "4 4" });
      chart.text(chart.x(0), chart.y(0), "继续", { size: 12, anchor: "middle", color: "var(--accent)", weight: 650 });
      chart.text(chart.x(-u / 2), chart.y(3.72), "阶段 2 拒绝", { size: 9, anchor: "middle", color: "var(--ink-2)" });
      chart.text(chart.x(u / 2), chart.y(-3.72), "阶段 2 拒绝", { size: 9, anchor: "middle", color: "var(--ink-2)" });

      var p = parts(u, fut);
      var ratio = p.tot / 0.05;
      var msg = "<b>阶段 1 拒绝概率</b> = " + p.s1.toFixed(4) +
        "；<b>阶段 2 拒绝概率</b> = " + p.s2.toFixed(4) +
        "；<b>总 I 类错误</b> = <b>" + p.tot.toFixed(4) + "</b>（α 的 " + ratio.toFixed(2) + " 倍）。";
      if (fut) {
        var pFut = G.pnorm(1) - G.pnorm(-1);
        msg += "<br>第一阶段因无效停止的概率 $P(|Z_1^*|<1)$ = <b>" + pFut.toFixed(4) +
          "</b>；这部分路径永远不可能在第二阶段拒绝，所以同样的 u 下总错误率低于 0.05。若要让总错误率恰好 0.05，u 需降到约 <b>2.140</b>。";
      } else {
        msg += "<br>每阶段标称水平 $\\alpha'=2(1-\\Phi(u))$ = <b>" + (2 * (1 - G.pnorm(u))).toFixed(4) + "</b>。";
        if (Math.abs(u - 2.178) < 0.002) msg += " 这组常数边界恰好耗尽 0.05。";
        if (Math.abs(u - 1.96) < 0.002) msg += " 两次都用 1.96，比 0.05 多出 0.033。";
      }
      read.innerHTML = msg;
      if (window.renderMathInElement) {
        window.renderMathInElement(read, { delimiters: [{ left: "$", right: "$", display: false }], throwOnError: false });
      }

      for (var i = 0; i < btns.length; i++) {
        var b = btns[i];
        b.classList.toggle("is-active",
          Math.abs(parseFloat(b.getAttribute("data-u")) - u) < 0.0005 &&
          b.getAttribute("data-fut") === futEl.value);
      }
    }

    uEl.addEventListener("input", draw);
    futEl.addEventListener("change", draw);
    for (var i = 0; i < btns.length; i++) {
      btns[i].addEventListener("click", function () {
        uEl.value = this.getAttribute("data-u");
        futEl.value = this.getAttribute("data-fut");
        draw();
      });
    }
    document.getElementById("viz-01-plane").__redraw = draw;
    draw();
  }
  (window.__viz = window.__viz || []).push(init);
})();
</script>
```

**这张图要看三件事**：

1. **多出来的 0.033 来自横条，不来自竖条。** 竖条（阶段 1）永远是 0.05；横条（阶段 2）是继续后的额外机会。把横条压窄（提高 $u$），总额下降；但压到 2.178 才刚好回到 0.05。
2. **无效性停止把左下、右下两条「低效应通道」切掉了。** 切掉之后，同样的 2.140 反而能守住 0.05；如果不切，2.140 会到 0.0548。
3. **Bonferroni 的 2.241 落在 0.0428，图上仍有余量。** 它保守的原因是把两次检验当成独立；实际相关 $1/\sqrt2$，所以可以更松。

### 教程图 1.2　查看次数与 I 类错误：表 1.1 的曲线版

```html
<div class="viz" data-viz id="viz-01-fwer">
  <div class="viz-head">
    <p class="viz-title">教程图 1.2　未调整临界值下，I 类错误随查看次数 K 的增长</p>
    <p class="viz-sub">三条曲线对应 $\alpha=0.05,0.01,0.001$，每个点由 241 点递归积分在浏览器内实时算出；与 R 版 801 点 Simpson 及表 1.1 的 42 个格点一致。拖动 K 读取具体数值。原书表 1.1 的教学重绘，非原书图片。</p>
  </div>
  <div class="viz-body">
    <div class="viz-controls">
      <div class="ctl">
        <label for="v1-alpha">显著性水平 α</label>
        <select id="v1-alpha">
          <option value="0.05">0.05（u = 1.960）</option>
          <option value="0.01">0.01（u = 2.576）</option>
          <option value="0.001">0.001（u = 3.291）</option>
        </select>
      </div>
      <div class="ctl">
        <label for="v1-k">查看次数 K</label>
        <input type="range" id="v1-k" min="1" max="50" step="1" value="2">
        <output id="v1-kval">2</output>
      </div>
    </div>
    <div id="v1-fwer" class="chart-scroll"></div>
    <div class="viz-readout prose" id="v1-fwer-readout"></div>
    <div class="viz-legend">
      <span class="item"><span class="swatch" style="background:var(--series-1)"></span>α = 0.05</span>
      <span class="item"><span class="swatch" style="background:var(--series-2)"></span>α = 0.01</span>
      <span class="item"><span class="swatch" style="background:var(--series-3)"></span>α = 0.001</span>
    </div>
  </div>
</div>
<script>
(function () {
  function init() {
    var host = document.getElementById("v1-fwer");
    if (!host || !window.GSDesign) return;
    var G = window.GSDesign;
    var sel = document.getElementById("v1-alpha");
    var kEl = document.getElementById("v1-k");
    var kOut = document.getElementById("v1-kval");
    var read = document.getElementById("v1-fwer-readout");

    var spec = [
      { a: 0.05,  u: 1.959964, color: "var(--series-1)", label: "0.05" },
      { a: 0.01,  u: 2.575829, color: "var(--series-2)", label: "0.01" },
      { a: 0.001, u: 3.290527, color: "var(--series-3)", label: "0.001" }
    ];
    var curves = {};
    spec.forEach(function (s) {
      var e = G.gsExitProbs(s.u, 50, 241), c = [], acc = 0;
      for (var i = 0; i < e.length; i++) { acc += e[i]; c.push(acc); }
      curves[s.a] = c;
    });

    function draw() {
      var a = parseFloat(sel.value);
      var K = parseInt(kEl.value, 10);
      kOut.textContent = K;
      var chart = new G.Chart(host, {
        height: 340,
        margin: { top: 22, right: 24, bottom: 48, left: 62 },
        xDomain: [1, 50], yDomain: [0, 0.35], xTicks: 6, yTicks: 7,
        xLabel: "计划查看次数 K", yLabel: "整体 I 类错误",
        yFormat: function (v) { return v.toFixed(2); },
        xFormat: function (v) { return v.toFixed(0); }
      });
      chart.setScales().axes();

      var tableK = [1, 2, 3, 4, 5, 10, 15, 20, 25, 30, 35, 40, 45, 50];
      spec.forEach(function (s) {
        var pts = [];
        for (var k = 1; k <= 50; k++) pts.push([k, curves[s.a][k - 1]]);
        var on = (s.a === a);
        chart.line(pts, { color: s.color, width: on ? 2.6 : 1.4, opacity: on ? 1 : 0.42 });
        if (on) {
          var dots = tableK.map(function (k) { return [k, curves[s.a][k - 1]]; });
          chart.dots(dots, { color: s.color, r: 3.6 });
        }
      });
      chart.vline(K, { dash: "3 3" });

      var val = curves[a][K - 1];
      var msg = "α = " + a + "、K = " + K + "：I 类错误 = <b>" + val.toFixed(5) + "</b>，是名义 α 的 <b>" +
        (val / a).toFixed(2) + "</b> 倍。";
      if (K === 50) msg += " 50 次查看时，0.05 到 0.3205，0.001 到 0.0117。";
      if (K === 1) msg += " 只查一次时，I 类错误就是 α 本身。";
      msg += "<br>曲线的斜率在 K 小时最陡：多看的边际代价集中在前几次分析。";
      read.innerHTML = msg;
    }

    sel.addEventListener("change", draw);
    kEl.addEventListener("input", draw);
    document.getElementById("viz-01-fwer").__redraw = draw;
    draw();
  }
  (window.__viz = window.__viz || []).push(init);
})();
</script>
```

**这张图要看三件事**：

1. **曲线不是直线。** 从 $K=1$ 到 $K=2$，0.05 直接到 0.083；从 $K=2$ 到 $K=3$ 只到 0.107。边际膨胀递减，但不会归零。
2. **小 $\alpha$ 的相对膨胀更大。** 0.001 曲线在 $K=50$ 时是 0.0117，绝对数不大，却是 11.7 倍；0.05 曲线是 6.4 倍。讨论「多次查看是否严重」时，必须同时说绝对值和相对倍数。
3. **表 1.1 的 14 个 $K$ 点落在曲线上。** 如果某个点偏离曲线，说明递推或读取有错；这里用 241 点与 801 点两套网格交叉核对过。

### 教程图 1.3　效能与平均样本量：无效性停止的代价与收益

```html
<div class="viz" data-viz id="viz-01-power">
  <div class="viz-head">
    <p class="viz-title">教程图 1.3　两个两阶段设计：效能与 ASN 随 δ 的变化</p>
    <p class="viz-sub">设计 A：$u=2.140$，$|Z_1^*|&lt;1$ 因无效停止；设计 B：$u=2.178$，不因无效停止。每阶段 $n=20$。上图为效能，下图为 ASN。原书图 1.3、1.4 的教学重绘，非原书图片。</p>
  </div>
  <div class="viz-body">
    <div class="viz-controls">
      <div class="ctl">
        <label for="v1-delta">标准化效应量 δ</label>
        <input type="range" id="v1-delta" min="-1" max="1" step="0.01" value="0.5">
        <output id="v1-deltaval">0.50</output>
      </div>
    </div>
    <div id="v1-pw"></div>
    <div id="v1-asn" style="margin-top:4px"></div>
    <div class="viz-readout prose" id="v1-power-readout"></div>
    <div class="viz-legend">
      <span class="item"><span class="swatch" style="background:var(--series-1)"></span>设计 A（2.140，带无效停止）</span>
      <span class="item"><span class="swatch" style="background:var(--series-2)"></span>设计 B（2.178，不因无效停止）</span>
      <span class="item"><span class="swatch dash" style="color:var(--ink-3)"></span>虚线为 ASN（下图）</span>
    </div>
  </div>
</div>
<script>
(function () {
  function init() {
    var pwHost = document.getElementById("v1-pw");
    var asnHost = document.getElementById("v1-asn");
    if (!pwHost || !window.GSDesign) return;
    var G = window.GSDesign;
    var dEl = document.getElementById("v1-delta");
    var dOut = document.getElementById("v1-deltaval");
    var read = document.getElementById("v1-power-readout");

    var grid = [];
    for (var d = -1; d <= 1.0001; d += 0.02) grid.push(Math.round(d * 100) / 100);

    var pA = grid.map(function (d) { return [d, G.power2(2.140, 20, d, 1)]; });
    var pB = grid.map(function (d) { return [d, G.power2(2.178, 20, d, 0)]; });
    var aA = grid.map(function (d) { return [d, G.asn2(2.140, 20, d, 1)]; });
    var aB = grid.map(function (d) { return [d, G.asn2(2.178, 20, d, 0)]; });

    function draw() {
      var d = parseFloat(dEl.value);
      dOut.textContent = d.toFixed(2);

      pwHost.innerHTML = "";
      var c1 = new G.Chart(pwHost, {
        height: 250, margin: { top: 22, right: 26, bottom: 40, left: 58 },
        xDomain: [-1, 1], yDomain: [0, 1], xTicks: 5, yTicks: 5,
        xLabel: "标准化效应量 δ", yLabel: "效能",
        yFormat: function (v) { return v.toFixed(1); }
      });
      c1.setScales().axes();
      c1.line(pA, { color: "var(--series-1)", width: 2.4 });
      c1.line(pB, { color: "var(--series-2)", width: 2.4 });
      c1.hline(0.8, { dash: "3 4", label: "80%" });
      c1.vline(d, { dash: "3 3" });
      c1.dots([[d, G.power2(2.140, 20, d, 1)]], { color: "var(--series-1)", r: 3.5 });
      c1.dots([[d, G.power2(2.178, 20, d, 0)]], { color: "var(--series-2)", r: 3.5 });

      asnHost.innerHTML = "";
      var c2 = new G.Chart(asnHost, {
        height: 250, margin: { top: 14, right: 26, bottom: 44, left: 58 },
        xDomain: [-1, 1], yDomain: [19, 41], xTicks: 5, yTicks: 5,
        xLabel: "标准化效应量 δ", yLabel: "平均样本量 ASN",
        yFormat: function (v) { return v.toFixed(0); }
      });
      c2.setScales().axes();
      c2.line(aA, { color: "var(--series-1)", width: 2.2, dash: "6 4" });
      c2.line(aB, { color: "var(--series-2)", width: 2.2, dash: "6 4" });
      c2.vline(d, { dash: "3 3" });
      c2.dots([[d, G.asn2(2.140, 20, d, 1)]], { color: "var(--series-1)", r: 3.5 });
      c2.dots([[d, G.asn2(2.178, 20, d, 0)]], { color: "var(--series-2)", r: 3.5 });

      var pa = G.power2(2.140, 20, d, 1), pb = G.power2(2.178, 20, d, 0);
      var na = G.asn2(2.140, 20, d, 1), nb = G.asn2(2.178, 20, d, 0);
      var msg = "δ = " + d.toFixed(2) + "：设计 A 效能 <b>" + pa.toFixed(3) + "</b>、ASN <b>" + na.toFixed(1) +
        "</b>；设计 B 效能 <b>" + pb.toFixed(3) + "</b>、ASN <b>" + nb.toFixed(1) + "</b>。";
      msg += "<br>效能差 " + (pb - pa >= 0 ? "+" : "") + (pb - pa).toFixed(3) +
        "，ASN 差 " + (nb - na >= 0 ? "+" : "") + (nb - na).toFixed(1) + "。";
      if (Math.abs(d) < 0.005) msg += " δ≈0 时两设计效能都是 0.05，但 A 的 ASN 低得多——这是无效性停止的主要收益。";
      if (Math.abs(d - 0.5) < 0.005) msg += " 原书读数：0.818 对 0.853。";
      read.innerHTML = msg;
    }

    dEl.addEventListener("input", draw);
    document.getElementById("viz-01-power").__redraw = draw;
    draw();
  }
  (window.__viz = window.__viz || []).push(init);
})();
</script>
```

**这张图要看三件事**：

1. **效能曲线几乎重合，但 B 在 $\delta$ 中等时略高。** 差异来自「第一阶段效应小、第二阶段翻盘」的路径；无效性停止把这条路切掉了。
2. **ASN 曲线在 $\delta=0$ 附近分得很开。** A 约 25.7，B 约 39.4；这正是「无效时早停」的价值。效应大时两条曲线都贴到 20。
3. **$\delta$ 的符号不影响结论。** 两条曲线关于 0 对称，因为双侧检验的拒绝域对称；实际试验中方向性假设仍应在方案里写清。

## R 复算

脚本 `code/chapter-01.R` 只依赖 base R 与 `mvtnorm`；所有二维正态概率用 `Miwa(steps=128)`，无随机数。递归积分用 801 点 Simpson，网格端点落在继续域边界上。以下为脚本原样输出（R 4.6.0，exit 0）：

```text
=====================================================================
 chapter-01.R  第 1 章 重复显著性检验  复算脚本
 教学实现，不是原书代码；无模拟数据
=====================================================================

== 0. 环境 ==
R version 4.6.0 (2026-04-24) 
mvtnorm 1.4.1 
rpact / gsDesign 未安装：本脚本全部用 base R + mvtnorm 手写

== 1. 固定样本基线：双侧 alpha = 0.05、效能 80%、delta = 0.40 ==
  n_f = 50（功率 0.8074）；n_f = 49 时功率 0.7995
  与书中一致：最小整数 n_f = 50，功率 0.807

== 2. 典范联合分布：相关矩阵与 A A^T 校验 ==
  K = 5、等信息的相关矩阵：
       [,1]   [,2]   [,3]   [,4]   [,5]
[1,] 1.0000 0.7071 0.5774 0.5000 0.4472
[2,] 0.7071 1.0000 0.8165 0.7071 0.6325
[3,] 0.5774 0.8165 1.0000 0.8660 0.7746
[4,] 0.5000 0.7071 0.8660 1.0000 0.8944
[5,] 0.4472 0.6325 0.7746 0.8944 1.0000
  max |A A^T - R| = 2.220e-16（数值上为 0）
  两阶段、等样本量：Corr(Z1*, Z2*) = 0.707107 = 1/sqrt(2)

== 3. 两阶段示例：n1 = n2，两个阶段都用未调整临界值 1.96 ==
  阶段 1 拒绝概率 : 0.050000
  阶段 2 拒绝概率 : 0.033118（= 0.0331，原书式 (1.8)）
  总 I 类错误     : 0.083118（原书 0.0831；表 1.1 的 0.08312）
  相对 alpha 放大 : 1.662 倍

-- Bonferroni 校正：每阶段 alpha/2 = 0.025，即临界值 2.241 --
  u' = 2.241403（书中 2.241）
  I 类错误 = 0.042808（书中 0.0428）：有效但保守

-- 数值搜索：使 I 类错误恰为 0.05 的常数临界值 --
  u' = 2.178272（书中 2.178）
  对应每阶段标称水平 alpha' = 2(1-Phi(u')) = 0.029386（书中 0.0294）
  代入 2.178：I 类错误 = 0.050033（书中 0.05）

-- 另一组同样耗尽 alpha 的边界：u1 = 2.797, u2 = 1.977 --
  I 类错误 = 0.050044（书中式 (1.10) 的 0.05）
  sqrt(2) * 1.977 = 2.7959（书中写成 2.797 的来源）

== 4. 递归积分：K = 3、u = 1.96 的阶段分解 ==
  阶段 1: 0.049996（双侧；单侧 0.0250）
  阶段 2: 0.033115（双侧；单侧 0.01656，书中 0.01656）
  阶段 3: 0.024137（双侧；单侧 0.01207，书中 0.01207）
  合计  : 0.107248（书中 0.10726）
  校验  : sum(exit) = 0.107248；书中算法 0.05 + 2*0.01656 + 2*0.01207 = 0.10726

== 5. 表 1.1 复算：未调整临界值 u = Phi^-1(1-alpha/2)，等阶段规模 ==

  alpha = 0.001（u = 3.291）
     K   表 1.1     递归积分    差
    1   0.00100    0.00100    -0.00000
    2   0.00186    0.00186    -0.00000
    3   0.00257    0.00257    +0.00000
    4   0.00319    0.00319    -0.00000
    5   0.00372    0.00372    +0.00000
   10   0.00569    0.00569    +0.00000
   15   0.00705    0.00705    -0.00000
   20   0.00808    0.00808    +0.00000
   25   0.00892    0.00892    +0.00000
   30   0.00963    0.00963    +0.00000
   35   0.01025    0.01025    +0.00000
   40   0.01079    0.01079    +0.00000
   45   0.01128    0.01128    +0.00000
   50   0.01172    0.01172    +0.00000
  最大绝对差：4.84e-06

  alpha = 0.01（u = 2.576）
     K   表 1.1     递归积分    差
    1   0.01000    0.01000    +0.00000
    2   0.01766    0.01766    -0.00000
    3   0.02366    0.02366    -0.00000
    4   0.02858    0.02858    -0.00000
    5   0.03274    0.03274    +0.00000
   10   0.04738    0.04738    -0.00000
   15   0.05692    0.05692    -0.00000
   20   0.06403    0.06403    +0.00000
   25   0.06971    0.06971    -0.00000
   30   0.07444    0.07444    -0.00000
   35   0.07849    0.07849    +0.00000
   40   0.08204    0.08204    -0.00000
   45   0.08519    0.08519    +0.00000
   50   0.08803    0.08803    +0.00000
  最大绝对差：4.76e-06

  alpha = 0.05（u = 1.960）
     K   表 1.1     递归积分    差
    1   0.05000    0.05000    +0.00000
    2   0.08312    0.08312    -0.00000
    3   0.10726    0.10726    -0.00000
    4   0.12617    0.12617    -0.00000
    5   0.14169    0.14169    -0.00000
   10   0.19336    0.19336    -0.00000
   15   0.22509    0.22509    +0.00000
   20   0.24791    0.24791    +0.00000
   25   0.26567    0.26567    -0.00000
   30   0.28016    0.28016    +0.00000
   35   0.29238    0.29238    +0.00000
   40   0.30293    0.30293    +0.00000
   45   0.31220    0.31220    -0.00000
   50   0.32045    0.32045    +0.00000
  最大绝对差：4.79e-06

  结论：801 点 Simpson 递归积分与表 1.1 的全部 42 个单元格在 5 位小数上一致。

== 6. 带无效性停止的两阶段设计：继续域 (1.0, u) ∪ (-u, -1.0) ==
  u = 2.178：I 类错误 = 0.045826（书中 0.0458，因无效性停止而保守）
  数值搜索耗尽 alpha：u = 2.139609（书中 2.140）
  u = 2.140 时 I 类错误 = 0.049956
  原因：|Z1*| < 1.0 时因无效停止，这部分不可能在第二阶段拒绝，故 I 类错误更小。

== 7. 效能与平均样本量：n1 = n2 = 20，delta = 0.50 ==
  设计 A：继续域 (1.0, 2.140) ∪ (-2.140, -1.0)，即带无效性停止
  设计 B：继续域 (-2.178, 2.178)，不因无效性停止
  delta = 0.50：设计 A 功率 0.8177、ASN 27.08；设计 B 功率 0.8527、ASN 29.54
  （书中：0.818 vs 0.853；ASN 曲线见图 1.3 / 1.4）

  delta 网格上的功率与 ASN（交互图 1.3 的数据核对）：
   delta    A 功率   A ASN    B 功率   B ASN
  -1.00    0.9997    20.19    1.0000    20.22
  -0.75    0.9883    22.06    0.9955    22.40
  -0.50    0.8177    27.08    0.8527    29.54
  -0.25    0.2945    28.20    0.3125    37.10
   0.00    0.0500    25.70    0.0500    39.41
   0.25    0.2945    28.20    0.3125    37.10
   0.50    0.8177    27.08    0.8527    29.54
   0.75    0.9883    22.06    0.9955    22.40
   1.00    0.9997    20.19    1.0000    20.22

== 8. 样本量：delta = 0.40、目标功率 80%、设计 B（u = 2.178） ==
  n1 = n2 = 27：功率 0.7966（书中 79.7%）
  n1 = n2 = 28：功率 0.8112（书中 81.1%）
  取 n1 = n2 = 28：最大样本量 56，ASN = 42.69（书中 42.7）
  固定样本设计需要 n_f = 50
  最大样本量膨胀：(56 - 50) / 50 = +12%（书中 12%）
  ASN 节省：(50 - 42.7) / 50 = 14.6%

== 9. 递归积分的自洽性检验 ==
  u = 2.0、K = 4：递归积分 sum(exit) = 0.11585199
  1 - P(|Z_k*| < 2.0, k=1..4)（mvtnorm）= 0.11585199
  差 = -2.20e-11

== 10. 小结 ==
  * 两阶段都用 1.96：I 类错误 0.0831，放大 1.66 倍；
  * 常数 2.178（alpha' = 0.0294）或 2.797/1.977 都能恰好耗尽 0.05；
  * 表 1.1 的 42 个格点由 801 点 Simpson 递归积分全部复现；
  * delta = 0.4 时两阶段设计最大样本量 56（比固定 50 多 12%），ASN 42.7；
  * 递归积分把 K 维积分换成 K-1 次一元积分，是第 2 章所有边界计算的基础。

完成。
```

**读输出时注意三处**：

- 第 4 节把 0.10726 拆成 0.05 + 0.03312 + 0.02414；书中按 5 位小数写成 $2\times0.01656+2\times0.01207$，两者一致到 $10^{-5}$。
- 第 5 节表 1.1 的 42 个格点全部复现，最大绝对差 $4.8\times10^{-6}$；这个量级来自 Simpson 网格，不是模型误差。
- 第 6 节的 2.140 是「带无效性停止」的根；若去掉无效性停止，同样的 2.140 给出 0.0548（未在脚本中单列，可用 `fwer2(2.140, fut = 0)` 复算）。

## 练习（8–10 题，答案折叠）

<div class="exercise">
<div class="ex-num">练习 1.1</div>
<p>等信息三阶段设计，$n_1=n_2=n_3$。写出 $\operatorname{Corr}(Z_1^*,Z_2^*)$、$\operatorname{Corr}(Z_1^*,Z_3^*)$、$\operatorname{Corr}(Z_2^*,Z_3^*)$，并说明为什么它们都小于 1。</p>
<details><summary>展开答案</summary>
<div><p>由 (1.4)：$\operatorname{Corr}(Z_1^*,Z_3^*)=\sqrt{1/3}=0.5774$，$\operatorname{Corr}(Z_2^*,Z_3^*)=\sqrt{2/3}=0.8165$，$\operatorname{Corr}(Z_1^*,Z_2^*)=\sqrt{1/2}=0.7071$。都小于 1，因为后一个统计量包含前一个统计量没有的新观测；共享的信息比例小于 100%，相关系数就是共享比例的开方。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 1.2</div>
<p>验证 (1.3) 中的权重 $w_{\tilde k}=\sqrt{n_{\tilde k}}/\sqrt{\sum_{j=1}^k n_j}$ 之和不为 1。对 $K=2$、$n_1=n_2$，权重之和是多少？这说明了什么？</p>
<details><summary>展开答案</summary>
<div><p>$w_1=w_2=1/\sqrt2$，和为 $\sqrt2\approx1.414$。这说明 $Z_k^*$ 不是各阶段 $Z_k$ 的加权平均，而是一个标准化过的累积和；权重之和大于 1 不违反任何概率规则，因为 $Z_k$ 本身不是方差为 1 的「份额」，它们的和再除以总信息才得到方差 1。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 1.3</div>
<p>两阶段、$n_1=n_2$、两次都用 1.96。把第二阶段 I 类错误 0.0331 写成二维正态概率，并解释为什么两个阴影区域积分相同。</p>
<details><summary>展开答案</summary>
<div><p>$0.0331=2[F(1.96,-1.96)-F(-1.96,-1.96)]$，其中 $F$ 是相关 $1/\sqrt2$ 的二维标准正态 cdf。第一个方括号是 $P(-1.96<Z_1^*<1.96,\,Z_2^*\le-1.96)$，第二个区域是 $P(-1.96<Z_1^*<1.96,\,Z_2^*\le-1.96)$ 的「镜像」$P(-1.96<Z_1^*<1.96,\,Z_2^*\ge1.96)$；中心二维正态在 $(Z_1,Z_2)\to(-Z_1,-Z_2)$ 下不变，所以两块积分相等，乘 2 即可。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 1.4</div>
<p>为什么 Bonferroni 的 2.241 比精确的 2.178 更保守？用「相关」而不是「计算误差」来解释。</p>
<details><summary>展开答案</summary>
<div><p>Bonferroni 把两次检验当作独立或最坏情形，按 $\alpha/2$ 分配；但两个累积统计量正相关（$1/\sqrt2$），第二次检验提供的新信息少于一次独立检验。正相关意味着「两次都越界」的概率比独立时小，因此不需要把每次压到 0.025 那么严；精确解利用了这个相关性，临界值 2.178 比 2.241 松，却仍把总错误率控制在 0.05。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 1.5</div>
<p>带无效性停止的两阶段设计，继续域 $(1,2.178)\cup(-2.178,-1)$，两个阶段都用 2.178。为什么 I 类错误是 0.0458 而不是 0.05？如果把 $u$ 降到 2.140，为什么恰好回到 0.05？</p>
<details><summary>展开答案</summary>
<div><p>因为 $|Z_1^*|<1$ 的路径在期中因无效停止，永远不会进入第二阶段，也就永远不会在最终分析拒绝；这部分「本可以拒绝」的概率被拿走了，所以总额低于 0.05。把 $u$ 降到 2.140 相当于放宽拒绝边界，把被拿走的概率补回来；数值搜索表明 2.140 时总错误率为 0.04996。注意 2.140 只在这个继续域下成立；换成 $(-2.140,2.140)$ 会得到 0.0548。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 1.6</div>
<p>设计 A（2.140，带无效停止）与设计 B（2.178，不因无效停止），$n=20$、$\delta=0.5$。用「路径」解释为什么 B 的效能更高，而 A 的 ASN 在 $\delta=0$ 附近更低。</p>
<details><summary>展开答案</summary>
<div><p>B 保留了 $1<|Z_1^*|<2.178$ 之外、但 $|Z_1^*|<1$ 的路径：这些试验第一阶段效应很小，B 仍继续，其中一部分在第二阶段翻盘；A 把这些路径提前停掉，所以 B 效能略高（0.853 对 0.818）。但在 $\delta=0$ 附近，大多数试验第一阶段就落在 $|Z_1^*|<1$，A 立即停止，ASN 约 25.7；B 仍要做完两阶段，ASN 约 39.4。效能与 ASN 的交换来自同一组被切掉/保留的路径。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 1.7</div>
<p>表 1.1 中，$\alpha=0.05$、$K=50$ 的 I 类错误是 0.32045；$\alpha=0.001$、$K=50$ 是 0.01172。绝对膨胀哪个大？相对膨胀哪个大？为什么？</p>
<details><summary>展开答案</summary>
<div><p>绝对膨胀：0.32045−0.05=0.27045，远大于 0.01172−0.001=0.01072。相对膨胀：0.32045/0.05=6.4 倍，0.01172/0.001=11.7 倍，小 $\alpha$ 更大。原因是小 $\alpha$ 的单次尾概率更小，重复查看提供的「额外机会」相对于原本极小的尾概率更显著；绝对量仍由大 $\alpha$ 主导。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 1.8</div>
<p>写出 $K=3$ 时 $p_\delta(s_3,3)$ 的递推式，并指出哪一步用了「增量独立」。</p>
<details><summary>展开答案</summary>
<div><p>$p_\delta(s_3,3)=\int_{\mathscr C_2}p_\delta(s_2,2)\frac{1}{\sqrt{\tau_3}}\phi((s_3-s_2-(\tilde\vartheta_3-\tilde\vartheta_2))/\sqrt{\tau_3})ds_2$，而 $p_\delta(s_2,2)=\int_{\mathscr C_1}p_\delta(s_1,1)\frac{1}{\sqrt{\tau_2}}\phi((s_2-s_1-(\tilde\vartheta_2-\tilde\vartheta_1))/\sqrt{\tau_2})ds_1$，$p_\delta(s_1,1)=\phi(s_1-\tilde\vartheta_1)$。「增量独立」用在：已知 $S_2=s_2$ 时，$S_3-S_2$ 的条件密度就是它的边际 $N(\tilde\vartheta_3-\tilde\vartheta_2,\tau_3)$，与 $S_2$ 无关；因此可以把联合密度写成两个一维密度的乘积再逐层积分。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 1.9</div>
<p>用 R 复算：固定 $\delta=0.4$、设计 B、目标效能 80%，$n=27$ 与 $n=28$ 的效能分别是多少？为什么最大样本量 56 比固定设计 50 大，却仍说序贯设计「更省样本」？</p>
<details><summary>展开答案</summary>
<div><p>$n=27$ 时 0.7966，$n=28$ 时 0.8112，所以取 28，最大样本量 56。固定设计需要 50。序贯设计省的是<strong>平均</strong>样本量：在 $\delta=0.4$ 下 ASN 42.7，比 50 少约 15%；但最坏情形（走到最终分析）要 56，比 50 多 12%。预算要按最大值准备，期望成本按 ASN 估计，两者不能混为一谈。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 1.10</div>
<p>为什么本章说「整体 p 值不能用最终阶段的 p 值代替」？如果第一阶段 $z_1^*=1.10$、最终 $z_2^*=2.35$，你会怎样向临床团队解释？</p>
<details><summary>展开答案</summary>
<div><p>因为试验给了自己两次拒绝机会；最终阶段的 0.019 只回答「若只看最终这一次，数据有多极端」，没有计入第一次查看已经消耗的 $\alpha$。整体 p 值要按样本空间排序，把「第一阶段更极端但未越界」的路径也算进去，通常大于 0.019。向临床团队可以说：<strong>「最终这一次的名义 p 值是 0.019，但试验的整体 p 值要按两次分析的停止规则调整，报告时以整体 p 值为准；区间也要用重复置信区间或自适应区间，不能直接用固定样本的 95% CI。」</strong> 具体算法在第 4 章。</p></div>
</details>
</div>

## 英汉术语

| English | 中文 | 一句话解释 |
|---|---|---|
| repeated significance test | 重复显著性检验 | 对累积数据在每个分析时点重复做显著性检验 |
| group sequential design | 成组序贯设计 | 预先设定若干分析时点、按调整边界停止或继续的设计 |
| interim analysis | 期中分析 | 在最终分析之前查看数据并做决策 |
| maximum sample size | 最大样本量 | 所有阶段样本量之和 $N=\sum n_k$ |
| stage | 阶段 | 两次分析之间入组的一组观测 |
| stage-wise test statistic | 阶段检验统计量 | 只使用当前阶段数据的 $Z_k$ |
| cumulative test statistic | 累积检验统计量 | 使用截至当前阶段全部数据的 $Z_k^*$ |
| canonical joint distribution | 典范联合分布 | 均值由漂移参数、相关由信息分数决定的多元正态 |
| information fraction | 信息分数 | 当前累积信息占最终信息的比例 $t_k$ |
| independent increments | 独立增量 | $S_k-S_{k-1}$ 与前期数据独立 |
| continuation region | 继续域 | 试验继续的统计量取值集合 |
| rejection region | 拒绝域 | 拒绝 $H_0$ 的统计量取值集合 |
| futility boundary | 无效性边界 | 因效应过小提前停止、但不拒绝 $H_0$ 的边界 |
| binding futility boundary | 约束性无效边界 | 必须遵守、否则破坏 I 类错误的无效边界 |
| non-binding futility boundary | 非约束性无效边界 | 建议性、不严格遵守也不破坏水平的无效边界 |
| Type I error rate | I 类错误率 | $H_0$ 为真时错误拒绝的概率 |
| power | 效能 | $H_1$ 为真时正确拒绝的概率 $1-\beta$ |
| average sample size (ASN) | 平均样本量 | 停止规则下所需样本量的期望 |
| standardized effect size | 标准化效应量 | $\delta=(\mu-\mu_0)/\sigma$ |
| drift parameter | 漂移参数 | $\vartheta_k=\delta\sqrt{\sum n}$，多元正态的均值 |
| correlation matrix | 相关矩阵 | 由信息分数决定 $\sqrt{t_k/t_{k'}}$ |
| recursive integration formula | 递归积分公式 | 把 $K$ 维正态积分化为逐次一维积分的递推 |
| partial density | 部分密度 | 只对应「恰在第 $k$ 阶段停止」的那部分概率质量 |
| convolution | 卷积 | 两个独立随机变量之和的密度运算 |
| Newton–Cotes | 牛顿–科茨 | 等距节点数值积分；7 点法是 rpact 的实现 |
| Simpson's rule | 辛普森法则 | 用抛物线近似的一维数值积分 |
| overshoot | 超程 | 离散查看时统计量越过边界而不是恰好落在边界上 |
| triangular plan | 三角形方案 | 两条直线在试验结束时相交的停止方案 |
| SPRT | 序贯概率比检验 | 用两类错误概率直接确定停止边界的序贯检验 |
| stopping rule | 停止规则 | 规定何时停止、停止后如何决策的规则 |
| Bonferroni correction | Bonferroni 校正 | 把 $\alpha$ 平均分给每次检验的保守调整 |
| nominal level | 标称水平 | 每次检验表面使用的显著性水平 |
| overall level | 整体水平 | 整个序贯程序实际控制的 I 类错误 |
| bivariate normal cdf | 二维正态累积分布函数 | $F(a,b)$，用于两阶段概率计算 |
| Monte Carlo | 蒙特卡洛 | 用随机模拟估计概率；本书只在核对时使用 |
| numerical search | 数值搜索 | 用求根算法找满足水平等式的临界值 |
| two-sided test | 双侧检验 | 拒绝域在 $\lvert Z\rvert$ 两侧 |
| one-sided test | 单侧检验 | 只在一个方向拒绝 |

## 易错点

1. **把 $Z_k^*$ 当成各阶段 $Z_k$ 的加权平均。** 权重按 $\sqrt{n_k}$、且和不等于 1；它是标准化累积和，不是平均。
2. **以为 $Z_1^*,\ldots,Z_K^*$ 独立。** 它们高度正相关；独立的是增量 $S_k-S_{k-1}$，不是累积统计量。
3. **把 Bonferroni 的 2.241 当成「精确解」。** 它只是保守可行解；精确常数边界是 2.178。
4. **把 2.178 用到带无效性停止的设计上。** 继续域变了，I 类错误变成 0.0458；要降到 2.140 才耗尽 0.05。
5. **把 2.140 用到不含无效性停止的设计上。** 会得到 0.0548，超水平。边界与继续域必须成对使用。
6. **以为 I 类错误只由临界值决定。** 它还取决于查看次数、信息时点与继续域；同一个 $u$ 在不同设计下给出不同水平。
7. **用最终阶段的 p 值代替整体 p 值。** 期中看过数据后，最终名义 p 值偏小；整体 p 值要按停止规则计算。
8. **以为 ASN 依赖拒绝域。** ASN 只依赖继续域；两个拒绝域不同的设计，只要继续域相同，ASN 就相同。
9. **把「最大样本量」当成「期望样本量」。** 序贯设计的最大样本量通常大于固定设计；省的是平均样本量。
10. **把表 1.1 的 0.3205 当成「任何 50 次查看的 I 类错误」。** 它对应「每次都用未调整临界值、阶段等规模」；换边界就换数字。
11. **在递归积分里用 $Z_k^*$ 的密度直接卷积。** 应该用 $S_k$ 的独立增量；$Z_k^*$ 的增量不独立。
12. **把部分密度 $f_\delta(s_k,k)$ 当成归一化密度。** 它只覆盖「恰在第 $k$ 阶段停止」的一条路径；全部阶段加起来才等于 1。
13. **数值积分网格不落在继续域边界上。** 密度在边界处被截断，若网格穿过边界，会引入一阶误差；应让端点对齐边界或加密网格做收敛检验。
14. **用 rpact 的输出却不说明版本。** 软件更新会改变默认积分方法；教程的复算必须记录 R 与 mvtnorm 版本、算法与网格。

## 原书问题记录（第 1 章）

1. **式 (1.7) 的矩阵 $\boldsymbol A$ 只有 PNG。** EPUB 中 `Equ54_HTML.png` 没有 MathML，alt 文本被自动写成「含苯环、羟基与羧基的化学结构」，与内容完全无关；译本在这里丢失了矩阵，只剩「分别为」与 $\boldsymbol a$ 的式子。教程按定义重建 $A_{k,i}=\sqrt{n_i}/\sqrt{n_1+\cdots+n_k}$（$i\le k$），并用 $\boldsymbol A\boldsymbol A^T=\boldsymbol\Sigma$ 数值校验。
2. **表 1.1 单独成文件。** `Table_01_0001_0001.xhtml` 与章正文分离；表头在抽取时被压平成「α 0.001 0.01 0.05 / K u 3.291 2.576 1.960」，直接读正文会以为表缺失。教程按表文件重建。
3. **图注在译本中与英文粘连。** 例如 Fig. 1.1 的英文图注末尾紧接着中文译文，抽取后成为一行；引用图注时要回英文 XHTML 断开。
4. **译本有个别未闭合括号。** 如「Armitage et al. (1969」缺右括号（1.4 节两处）；不影响公式，但引用时要补全。
5. **0.0831 与 0.08312 的口径。** 正文式 (1.8) 写 0.0831（4 位），表 1.1 写 0.08312（5 位）；两者不矛盾，引用时要说明位数。
6. **2.797 与 $\sqrt2\times1.977=2.7959$ 的差异。** 书中把 2.797 写成 $\sqrt2$ 乘 1.977；按 1.977 算是 2.7959，差 0.001。若以 2.797 为准反推，$u_2=2.797/\sqrt2=1.9778$；也就是说 1.977 是四舍五入值，两个数不可能同时精确成立。引用时保留书中的 2.797 与 1.977，但不要把它们当成精确等式。
7. **rpact 示例输出未给出完整矩阵。** 正文只给 0.05 + 2×0.01656 + 2×0.01207 的汇总，没给 `getGroupSequentialProbabilities()` 的完整返回矩阵；教程用递归积分重建了阶段分解。
8. **「表 1.1 的结果可以很容易地借助 rpact 得到」不等于有随书脚本。** 原书没有附 `.R` 文件；教程不能把这段文字当成已运行代码，也不能伪造 rpact 输出。
9. **图 1.1/1.2 的阴影说明在译本中被合并。** 英文图注与中文说明连在一起，且「两个阴影区域积分相同」这句在中文里紧接图注；引用时要分开读。
10. **EPUB 的公式图片与 MathML 双轨。** 本章多数公式两套都有；个别（如 $\boldsymbol A$）只有图片。教程以 MathML/英文正文为准，图片只作版式对照。

## 复习清单

- [ ] 能说出重复显著性检验与 SPRT 两条进路的区别，以及本书选择前者的理由。
- [ ] 能写出 $\bar X^{(k)}$、$Z_k$、$Z_k^*$，并解释权重为什么按 $\sqrt{n_k}$。
- [ ] 能推导 $\operatorname{Cov}(Z_k^*,Z_{k'}^*)$，并说出等信息两阶段的相关 $1/\sqrt2$。
- [ ] 能写出典范联合分布的均值与相关矩阵。
- [ ] 能解释 $\boldsymbol Z^*=\boldsymbol A\boldsymbol U+\boldsymbol a$ 中 $A_{k,i}$ 的含义，并验证 $\boldsymbol A\boldsymbol A^T=\boldsymbol\Sigma$。
- [ ] 能手算两阶段「两次都用 1.96」的 0.05 + 0.0331 = 0.0831。
- [ ] 能解释 Bonferroni 2.241 为什么保守，精确解为什么是 2.178。
- [ ] 能说出 2.797/1.977 的存在说明「边界不唯一」。
- [ ] 能读表 1.1 的三个规律（绝对膨胀、相对膨胀、前几次的边际代价）。
- [ ] 能复述 rpact 的 K=3 分解 0.05 + 2×0.01656 + 2×0.01207。
- [ ] 能区分继续域与拒绝域，并解释无效性停止为什么降低 I 类错误。
- [ ] 能算出带无效性停止的 0.0458，并解释 2.140 的来源。
- [ ] 能用「平移区域」解释效能计算，并说出 ASN 只依赖继续域。
- [ ] 能复述设计 A/B 在 $\delta=0.5$ 的效能与 ASN，并解释权衡。
- [ ] 能复算 $\delta=0.4$ 的样本量 28、最大 56、固定 50、ASN 42.7。
- [ ] 能写出 $S_k$ 的定义、方差递推与区域换算。
- [ ] 能写出 (1.18)–(1.21)，并解释「部分密度不是密度」。
- [ ] 能说出递归积分把 $K$ 维积分换成 $K-1$ 次一维积分，复杂度 $O(Kn^2)$。
- [ ] 能解释 801 点 Simpson 与 7 点 Newton–Cotes 的关系，以及表 1.1 的复现精度。
- [ ] 能说出本章没有给什么：边界构造、整体 p 值、置信区间、点估计。
- [ ] 能区分「最大样本量更大」与「平均样本量更小」这两笔账。
- [ ] 能用一句话向临床团队解释「期中看过数据后，最终 p 值不能直接报告」。
- [ ] 能说出至少三条本章的易错点，并举例说明后果。
- [ ] 能说出至少两条原书问题记录，并说明教程怎样处理。
- [ ] 能不看笔记，把两阶段例子从联合分布写到 0.0831。

## 下一讲预告

第 1 章只说明了「不调整会膨胀」，没有系统回答「应该怎样调整」。第 2 章处理**各阶段样本量相同**的设计：Pocock 边界为什么用常数、O'Brien–Fleming 边界为什么前期严后期松、Wang–Tsiatis 的幂函数族怎样把两者连成连续谱；还会讲单侧与双侧、约束性与非约束性无效边界、以及怎样用递归积分求边界常数。读完第 2 章，你就能自己算出 2.178 与 2.140 之间所有中间形状的边界，而不只是抄两个数字。

## 自检

<div class="check">
<div class="check-q"><span class="label">自检 1</span>两阶段、$n_1=n_2$。如果把第一阶段的临界值保持 1.96、只把第二阶段提高到 2.178，I 类错误是多少？会比 0.05 大还是小？先估再算。</div>
<div class="check-a"><details><summary>展开答案</summary>
<div><p>0.0674，仍然大于 0.05。直觉：第一阶段仍按 0.05 拒绝，那 0.05 已经用满；第二阶段的额外机会只被削弱、没有被取消，所以总水平必然超过 0.05。反过来「第一阶段 2.178、第二阶段 1.96」也恰是 0.0674——在 $n_1=n_2$ 下，把两个临界值对调不改变联合尾概率（这是 OBF 与 Pocock 差异的极端演示，第 2 章会正式讲）。要点：<strong>只调整后一次不能修复水平</strong>，除非后一次的额外贡献被压到零（即 $u_2\to\infty$）。</p></div>
</details></div>
</div>

<div class="check">
<div class="check-q"><span class="label">自检 2</span>设计 B（2.178，不因无效停止）在 $\delta=0$ 时的 ASN 是 39.41，而设计 A（2.140，带无效停止）是 25.70。两者的 I 类错误都约 0.05，为什么 ASN 差这么多？这与「效能」矛盾吗？</div>
<div class="check-a"><details><summary>展开答案</summary>
<div><p>不矛盾。ASN 只由继续域决定：A 在 $|Z_1^*|<1$ 时停止，$\delta=0$ 时这个事件概率约 68%，所以多数试验只做第一阶段；B 的继续域是 $(-2.178,2.178)$，$\delta=0$ 时约 97% 的试验继续到第二阶段，ASN 接近 40。两者在 $\delta=0$ 处的效能<strong>都是 0.05</strong>（正确拒绝的概率就是 I 类错误），效能没有差别；差别在于「不拒绝时要做多少工作」。无效性停止用一点效能（$\delta$ 中等时）换大幅 ASN 节省。</p></div>
</details></div>
</div>

<div class="check">
<div class="check-q"><span class="label">自检 3</span>有人把表 1.1 的 0.32045 解读为「只要做 50 次期中分析，I 类错误就一定超过 0.3」。这句话缺了哪些前提？至少说出三条。</div>
<div class="check-a"><details><summary>展开答案</summary>
<div><p>至少缺：① <strong>每次都用未调整的临界值</strong> 1.96——如果每次按 α 消耗函数调整，50 次仍可守住 0.05；② <strong>各阶段样本量相等</strong>——不等规模会改变相关矩阵与数值；③ <strong>双侧检验、$H_0$ 为真、统计量联合正态</strong>——单侧、非正态或相关结构不同都会变；④ <strong>50 次是「计划内」的分析</strong>——如果实际查看次数与计划不符，需要按实际信息时间重算；⑤ 0.32045 是<strong>上界型</strong>的「至少一次越界」概率，不是「一定会犯错」。缺任何一条，0.32045 都不能直接搬到别的设计上。</p></div>
</details></div>
</div>

