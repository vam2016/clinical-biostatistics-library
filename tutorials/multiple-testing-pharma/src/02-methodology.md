# 第 2 章　多重检验方法论

<div class="meta">
<p><strong>原书</strong>：第 2 章，Alex Dmitrienko、Frank Bretz、Peter H. Westfall、James Troendle、Brian L. Wiens、Ajit C. Tamhane、Jason C. Hsu，印刷页 35–98（PDF 49–112）。</p>
<p><strong>定位</strong>：全书的工具箱。第 1 章列问题，本章给语言：误差率怎么定义、检验问题怎么表述、程序为什么能控制 FWER、以及同一组 p 值在不同程序下会得到什么结论。</p>
<p><strong>读法</strong>：2.2–2.4 是概念与原理，必须慢读；2.5–2.8 是程序清单，先抓住每条程序的<strong>顺序、门槛、适用条件</strong>，再记名字；2.9 是软件，读完后回到 2.5.3 的剂量探索例子，把六张表串一遍。</p>
</div>

本讲把内容分成三类：<strong>作者观点</strong>（转述原书立场）、<strong>领域共识</strong>（定义、定理与教科书结论）、<strong>教学补充</strong>（本教程的推导、R 复算、跨章连接与边界说明）。原书是七章、二十位作者的编著，本章的记号与例子只在本章内保持统一；读到第 4、5 章时，遇到同名不同义的程序要重新核对定义。

## 学习目标

读完这一讲，你应该能够：

1. 区分单次比较错误率（CWER）、弱控制 FWER 与强控制 FWER，并写出强控制的数学定义。
2. 说明为什么确证性试验要求强控制 FWER，而 FDR/FDP 一般只用于非确证性场景。
3. 区分析取把握度与合取把握度，知道它们分别对应哪类研究目标。
4. 判断一个多重检验问题是 union-intersection 还是 intersection-union，并写出全局原假设。
5. 用闭合原则从 $m=2$ 的 Bonferroni 局部检验推出 Holm 程序，并说明一般情形为什么是 $2^m-1$ 个交集。
6. 解释单调性、和谐性、$\alpha$ 穷竭这三个性质，并各举一个反例或例子。
7. 说明划分原则与闭合原则的差别，以及它为什么能直接构造同时置信集。
8. 复述 Bonferroni、Holm、Shaffer、固定序列、fallback、Hochberg、Hommel、Simes 的决策规则与适用条件。
9. 给定一组原始 p 值，手算上述程序的校正 p 值，并判断哪些假设被拒绝。
10. 解释固定序列为什么依赖预先指定的顺序，fallback 为什么在第一个假设失败后仍能继续。
11. 说明 Dunnett 程序如何利用检验统计量的相关性，以及单步、逐步下降、逐步上升三个版本的关系。
12. 说明闭合重抽样程序的 maxT 统计量、子集枢轴性条件，以及 bootstrap 与 permutation 的区别。
13. 解释为什么逐步程序的同时置信区间常把已拒绝假设的下限设为 0，以及这样做损失了什么信息。
14. 用表 2.2–2.5 的数字说明「同一组数据、不同程序、不同结论」，并选择适合研究目标的程序。
15. 识别本章的常见误读：把未调整 p 值当校正 p 值、把弱控制当强控制、把 FDR 用于确证性声称、把固定序列用于非单调剂量反应。

## 先修检查

- <strong>假设检验</strong>：会写原假设、备择假设、单侧/双侧、$p$ 值、显著性水平 $\alpha$、把握度 $1-\beta$。若忘了，先回看基础统计的「检验」一章。
- <strong>第 1 章的概念</strong>：知道共同主要终点、次级终点、剂量-对照比较、亚组与复合终点的多重性来源。本章会反复用剂量探索试验作例子。
- <strong>多元正态与相关系数</strong>：知道等相关矩阵（对角线 1、非对角线 $\rho$）、多元 $t$ 分布、自由度。Dunnett 程序依赖这些。
- <strong>R 基础</strong>：会读 `p.adjust()`、`pmvt()`、`uniroot()` 的输出；不会也没关系，本讲的 R 代码会逐段解释。

缺先修时，先补这四行：

$$\mathrm{FWER}=P_{H_0}\left(\bigcup_{j=1}^m\{\text{拒绝 }H_j\}\right)\le\alpha.$$

$$\text{并交（UI）：}H_I=\bigcap_{j=1}^m H_j\quad\text{对}\quad K_U=\bigcup_{j=1}^m K_j.$$

$$\text{交并（IU）：}H_U=\bigcup_{j=1}^m H_j\quad\text{对}\quad K_I=\bigcap_{j=1}^m K_j.$$

$$\begin{aligned}
&\text{闭合：拒绝 }H_i\\
&\iff\text{所有包含 }H_i\text{ 的交集假设都被拒绝}.
\end{aligned}$$

---

## 2.1 引言

原书把多重性的来源归为三类（印刷页 35）：

1. **剂量探索**：多个剂量分别与对照比较，每个剂量都要回答「是否优于对照」。
2. **多标准**：一个治疗的有效性由多个临床标准共同定义；整体阳性可能是「一个或多个标准满足」「全部标准满足」或「某个组合满足」。
3. **多项次要分析**：次要终点、亚组、时间点、区域等，通常在主要目标达成后进行分析。

这三类问题看起来不同，数学结构却可以归到同一套语言：一组原假设 $H_1,\ldots,H_m$，每个假设配一个检验统计量 $t_i$ 与原始 p 值 $p_i$；多重性调整要回答的是「在什么条件下、用什么样的拒绝规则，才能让至少一个错误拒绝的概率不超过 $\alpha$」。

本章的地图如下：

| 节 | 内容 | 读完后应能回答 |
|---|---|---|
| 2.2 | 误差率定义 | 控制的是 CWER、FWER、gFWER、FDR 还是 FDP？ |
| 2.3 | 检验原理 | 问题是 UI 还是 IU？闭合与划分如何构造程序？ |
| 2.4 | 校正水平、p 值、置信区间 | 校正 p 值怎么定义？同时置信区间怎么来？ |
| 2.5 | 分类、记号、剂量探索例子 | 单步/逐步、p 值/参数/重抽样；表 2.1 的三种情形 |
| 2.6 | 基于 p 值的程序 | Bonferroni、Holm、Shaffer、固定序列、fallback、Hochberg、Hommel |
| 2.7 | 参数化程序 | Dunnett 及其逐步版本；一般线性模型 |
| 2.8 | 重抽样程序 | 闭合重抽样、bootstrap、permutation |
| 2.9 | 软件 | SAS 与 R 的实现 |

<div class="box key">
<div class="box-title">本章的主线</div>
<p>所有程序都可以放回<strong>闭合原则</strong>：先检验交集假设，再决定元素假设。Bonferroni、Holm、固定序列、fallback、Dunnett、重抽样，差别主要在「用什么局部检验去检验交集假设」以及「有没有捷径」。抓住这条主线，就不必死记十几个程序的名称。</p>
</div>

---

## 2.2 错误率的定义

### 2.2.1 单次比较错误率与族错误率

考虑一项剂量探索研究：$m$ 个剂量分别与安慰剂比较，主要终点服从正态分布，取值越大表示改善。设 $\mu_0$ 为安慰剂组均值，$\mu_i$ 为第 $i$ 个剂量组均值。检验问题写成

$$H_i:\mu_i-\mu_0\le\delta\quad\text{对}\quad K_i:\mu_i-\mu_0>\delta,\qquad i=1,\ldots,m,$$

其中 $\delta\ge 0$ 是临床上重要的差值。$H_i$ 的 I 类错误率是「治疗差异实际上不大于 $\delta$，却得出有临床相关效应」的概率。

若对每个 $H_i$ 分别在 $\alpha$ 水平上检验，则每个假设被错误拒绝的概率不超过 $\alpha$。这称为**单次比较错误率**（comparisonwise error rate, CWER）的控制。注意它只保证「逐次看」的错误率；它不保证「整个家族至少错一次」的概率。

临床试验把一组相关的假设作为一个**家族**（family）。家族中哪怕只出现一次 I 类错误，也可能导致错误的决策。于是定义

$$\mathrm{FWER}=P(\text{至少拒绝一个真原假设}).$$

若这个概率只在「所有 $m$ 个原假设同时为真」时被控制，称为**弱控制**：

$$P_{H_{1}\cap\cdots\cap H_m}(\text{至少拒绝一个 }H_i)\le\alpha.$$

弱控制可以解释为：当治疗对所有终点都无效时，把无效疗法说成「至少对一个终点有效」的概率不超过 $\alpha$。它不保证当部分假设为假时，对真假设的错误拒绝也被控制。

确证性试验需要的是**强控制**：不论哪些假设为真、有多少个为真，错误拒绝任一真假设的概率都不超过 $\alpha$。设 $T$ 为真原假设的下标集，则要求

$$\sup\mathrm{FWER}=\max_{T}\sup_{\{\mu_i(T)\}}P\left(\text{拒绝至少一个 }H_i,\ i\in T\right)\le\alpha,$$

其中上确界取遍满足 $\mu_i-\mu_0\le\delta$（$i\in T$）与 $\mu_i-\mu_0>\delta$（$i\notin T$）的参数，最大值取遍所有下标集 $T$。监管机构要求在所有确证性试验的主要目标上强控制 FWER（CPMP, 2002；印刷页 37）。

<div class="box warn">
<div class="box-title">弱控制不等于强控制</div>
<p>一个程序可以只在全局原假设下控制 FWER，却在部分假设为假时失控。最简单的例子是「不调整的逐次检验」：当所有 $H_i$ 都真时，若检验之间强负相关，FWER 可能仍不超过 $\alpha$；但只要有一个假设为假，其余真假设的错误拒绝概率就可能膨胀。强控制要求对<strong>任意真假设配置</strong>都成立，这就是它比弱控制强的地方。</p>
</div>

原书还点名两类不保护 FWER 的程序：未加保护的最小显著差（LSD）检验在弱意义下也不控制 FWER；加保护的 LSD 在强意义下不控制。它们不在本章讨论范围内，但读文献时会遇到，看到「先看全局 F 检验，再逐对比较」的说法要警惕：全局检验显著并不自动给逐对比较提供强控制。

### 2.2.2 广义族错误率、错误发现率与错误发现比例

当假设个数 $m$ 很大（例如微阵列实验，第 7 章），控制 FWER 会变得保守：为了保证「一个错误都不出」，程序把每个检验的门槛压得很低，除非效应极强，否则检不出东西。于是有了三种放宽方式。

**广义族错误率**（generalized FWER, gFWER）允许至多 $k$ 个错误结论（$1\le k<m$）：

$$\sup\mathrm{gFWER}(k)=\max_{T}\sup_{\{\mu_i(T)\}}P\left(\text{拒绝至少 }k\text{ 个 }H_i,\ i\in T\right)\le\alpha,$$

其中 $T$ 是至少 $k$ 个真原假设的下标集。$k=1$ 时退化为普通 FWER。$k>1$ 时，程序允许「犯少量错误」换取更高的检出率；第 7 章会在药物基因组学背景下讨论。

**错误发现比例**（false discovery proportion, FDP）定义为

$$\mathrm{FDP}=\frac{\text{被拒绝的真原假设个数}}{\text{被拒绝的假设个数}},$$

若没有假设被拒绝，定义 FDP 为 0。**错误发现率**（false discovery rate, FDR）是 FDP 的期望：

$$\mathrm{FDR}=E(\mathrm{FDP})\le\gamma.$$

注意 FDR 控制 $\gamma$ 不意味着「FDP 以高概率不超过 $\gamma$」。若要后者，需选一个可接受的超出概率 $\alpha$，要求

$$P(\mathrm{FDP}>\beta)\le\alpha.$$

这组定义的关系要记清：

- 控制 FWER 等价于在 $\beta=0$ 时控制 FDP；FWER 控制一定蕴含 FDR 控制，反过来不成立。
- 在 $\alpha$ 水平控制 FDR 不蕴含在 $\alpha$ 水平控制 FWER；任何 $\beta>0$ 的 FDP 控制也不蕴含 FWER 控制。
- FDR/FDP 程序不适合确证性临床试验。原书甚至指出，可以操纵试验设计，使得在不抬高 FDR 的情况下几乎必然得出任何想要的结论（Finner and Roter, 2001；印刷页 39）。这句话很重：FDR 的「平均而言的错误比例」在确证性决策里不是监管要的保护。

<div class="box pitfall">
<div class="box-title">常见误读</div>
<p>「FDR 比 FWER 宽松，所以 FDR 显著的结果更可靠」——错。FDR 控制的是<strong>被拒绝集合中错误发现的比例的期望</strong>，不是「每个拒绝都可靠」。在确证性试验里，一个 FDR 显著的结果仍可能是假阳性；监管要求的是「任一真原假设被错误拒绝的概率」受控，即 FWER。</p>
</div>

### 2.2.3 II 类错误的作用

I 类错误率的推广不唯一，II 类错误率（把握度）的推广也不唯一。原书给出两个最常用的概念。

**析取把握度**（disjunctive power）：至少拒绝一个假原假设的概率，

$$P(\text{至少拒绝一个 }H_i,\ i\notin T),$$

其中参数取值为 $\mu_i>\mu_0+\delta$（$i\notin T$）、$\mu_i=\mu_0+\delta$（$i\in T$）。它适合「多个剂量与对照比较」或「多个终点中只需证明至少一个有效」的研究：只要有一个真效应被检出，试验就算成功。

**合取把握度**（conjunctive power）：拒绝全部假原假设的概率，

$$P(\text{拒绝全部 }H_i,\ i\notin T).$$

它适合固定剂量复方研究，或必须在两个及以上共同主要终点上同时确立效应的研究：少一个都不算成功。

这两个概念不能混用。一个程序可能析取把握度高、合取把握度低；设计样本量时，必须按研究的成功标准选对应的把握度。原书还提醒：即使是一些较简单的多重比较程序，也未必有现成的软件实现，多数情形需要模拟；把握度概念的选择要逐案处理（印刷页 40）。

---

## 2.3 多重检验原理

### 2.3.1 并交检验

药学应用中的多重检验问题通常写成**并交**（union-intersection, UI）问题（Roy, 1953）。只要至少一个单项目标有正向效应，就拒绝「所有目标都无效应」的全局假设。设 $H_1,\ldots,H_m$ 对应 $m$ 个目标，备择为 $K_1,\ldots,K_m$。全局假设是交集，备择是并集：

$$H_I:\bigcap_{i=1}^m H_i\quad\text{对}\quad K_U:\bigcup_{i=1}^m K_i.$$

在 UI 框架下，若各单项检验都在未调整的 $\alpha$ 上做，拒绝 $H_I$ 的概率会膨胀；必须做多重性调整，控制恰当定义的 I 类错误概率。这是最常见的「多终点、多剂量、多亚组」情形。

### 2.3.2 交并检验

另一类问题要求**所有**目标都显著才算成功，例如阿尔茨海默病新疗法必须同时在认知功能与总体临床评分上显示效应。这时全局假设是并集，备择是交集：

$$H_U:\bigcup_{i=1}^m H_i\quad\text{对}\quad K_I:\bigcap_{i=1}^m K_i.$$

当 $H_U$ 被拒绝时，结论是所有 $K_i$ 都为真，即对所有 $m$ 个目标都有正向证据。交并检验（intersection-union test, IUT）的关键性质是：**不需要多重性调整就能控制检验的规模**，但每个单项检验也不能在高于标称 $\alpha$ 的水平上做（Berger, 1982）。原因是：若 $H_U$ 为真，至少有一个 $H_i$ 为真；要拒绝 $H_U$，必须拒绝这个真的 $H_i$，概率不超过 $\alpha$。

IUT 有时是有偏的：它的把握度函数在备择空间内可能降到其规模以下。第 4 章会详细讨论多终点分析中的 IUT。

<table>
<thead><tr><th>框架</th><th>全局原假设</th><th>全局备择</th><th>典型场景</th><th>是否需调整</th></tr></thead>
<tbody>
<tr><td>并交 UI</td><td>所有 $H_i$ 都真（交集）</td><td>至少一个 $K_i$ 真（并集）</td><td>多剂量、多终点中「至少一个有效」</td><td>需要</td></tr>
<tr><td>交并 IU</td><td>至少一个 $H_i$ 真（并集）</td><td>所有 $K_i$ 都真（交集）</td><td>共同主要终点、复方、所有标准都满足</td><td>不需要，但各检验不得超过 $\alpha$</td></tr>
</tbody>
</table>

### 2.3.3 闭合原则

Marcus、Peritz and Gabriel（1976）提出的**闭合原则**（closure principle）是多重检验理论的核心。它几乎为药学中所有多重检验方法提供了统一基础，也是构造逐步程序的主要工具。

#### 引例：两个剂量

设 $m=2$，两个剂量与安慰剂比较，临床重要差值 $\delta=0$：

$$H_1:\mu_1\le\mu_0,\qquad H_2:\mu_2\le\mu_0.$$

对应 p 值 $p_1,p_2$。闭合族包含三个交集假设：

$$H_1,\quad H_2,\quad H_{12}=H_1\cap H_2.$$

闭合原则：对闭合族中的每个假设用合适的局部 $\alpha$ 水平检验；若**包含某个假设的所有交集假设**都被拒绝，则拒绝该假设。原书图 2.1（印刷页 42）给出判定规则：

- 要得出 $\mu_1>\mu_0$，需拒绝包含 $H_1$ 的两个交集：$H_1$ 与 $H_{12}$。
- 要得出 $\mu_2>\mu_0$，需拒绝 $H_2$ 与 $H_{12}$。

用 Bonferroni 局部检验构造：$H_1$、$H_2$ 分别在 $p_1\le\alpha$、$p_2\le\alpha$ 时拒绝；$H_{12}$ 在 $p_1\le\alpha/2$ 或 $p_2\le\alpha/2$ 时拒绝。合并规则后得到：

1. 从较小的 p 值开始；若它不超过 $\alpha/2$，拒绝对应假设。
2. 若第一个假设被拒绝，另一个假设在 $\alpha$ 水平上检验；否则不检验，直接保留。

这正是 Holm（1979）程序。它比 Bonferroni 拒绝得多（有时多一个），因为第二个检验用了完整的 $\alpha$，而不是 $\alpha/2$。这个例子说明：**闭合原则可以把一个单步程序一致地改进为逐步程序**。

#### 一般情形

对 $m$ 个假设，构造闭合检验分三步：

1. **定义闭合族**。对每个非空下标集 $I\subseteq\{1,\ldots,m\}$，定义交集假设

$$H_I=\bigcap_{i\in I}H_i.$$

2. **建立蕴含关系**。若 $J\subset I$，则 $H_I$ 蕴含 $H_J$：拒绝 $H_I$ 比拒绝 $H_J$ 更强。
3. **定义局部 $\alpha$ 水平检验**。设 $p_I$ 是检验 $H_I$ 的 p 值；当且仅当对所有 $J\subseteq I$ 都有 $p_J\le\alpha$ 时拒绝 $H_I$。特别地，当且仅当所有包含 $H_i$ 的交集假设都被拒绝时，拒绝 $H_i$：

$$\begin{aligned}
&\text{拒绝 }H_i\iff p_I\le\alpha\\
&\text{对所有满足 }i\in I\text{ 的 }I.
\end{aligned}$$

Marcus 等证明这个程序强控制 FWER。直观证明：它考虑了假设的所有组合，并对每个交集定义一个 $\alpha$ 水平检验；因此无论真假设是哪种配置，程序都保护 I 类错误率。这就是强控制的定义。

闭合算法的计算量约为 $2^m-1$ 个交集检验（原书说「大约 $2^m$ 次」，是量级说法）。当 $m$ 较大时不可行，所以有**快捷程序**（shortcut）：把 $2^m$ 降到 $m$ 或 $m^2$ 量级。Holm、固定序列、fallback、Hochberg、Hommel 都可以看作闭合程序的快捷版本。

<div class="box key">
<div class="box-title">闭合原则的三个层次</div>
<p><strong>定义层</strong>：$H_I=\cap_{i\in I}H_i$，拒绝 $H_i$ 需要所有包含它的 $H_I$ 都被拒绝。<strong>证明层</strong>：每个 $H_I$ 用 $\alpha$ 水平局部检验，故任意真假设配置下 FWER 受控。<strong>算法层</strong>：实际程序用逐步规则避免枚举 $2^m-1$ 个交集。读程序时，先问「它的局部检验是什么」，再问「它的快捷规则为什么等价于闭合」。</p>
</div>

下面的图 2.1 把 $m=3$ 的七个交集画成格：拖动 p 值，观察「元素假设被拒绝」需要它上方的所有交集都被拒绝。

```html
<div class="viz" data-viz id="viz-02-closure">
  <div class="viz-head">
    <p class="viz-title">图 2.1　三假设闭检验格与 Holm 快捷程序</p>
    <p class="viz-sub">七个节点是闭合族的全部非空交集；节点内是局部 Bonferroni p 值，蓝紫色表示该交集被拒绝。拖动三个原始 p 值与 α，观察「元素假设被拒绝」需要所有包含它的交集都被拒绝。默认值是表 2.1 情形 2 的 D1–D3；教学交互，计算为精确的 Bonferroni 局部检验。</p>
  </div>
  <div class="viz-body">
    <div class="viz-controls">
      <div class="ctl">
        <label for="v2-p1">原始 p₁ <output id="v2-p1-out">0.0364</output></label>
        <input type="range" id="v2-p1" min="0.001" max="0.100" step="0.0001" value="0.0364">
      </div>
      <div class="ctl">
        <label for="v2-p2">原始 p₂ <output id="v2-p2-out">0.0297</output></label>
        <input type="range" id="v2-p2" min="0.001" max="0.100" step="0.0001" value="0.0297">
      </div>
      <div class="ctl">
        <label for="v2-p3">原始 p₃ <output id="v2-p3-out">0.0088</output></label>
        <input type="range" id="v2-p3" min="0.001" max="0.100" step="0.0001" value="0.0088">
      </div>
      <div class="ctl">
        <label for="v2-alpha2">α <output id="v2-alpha2-out">0.025</output></label>
        <input type="range" id="v2-alpha2" min="0.005" max="0.050" step="0.001" value="0.025">
      </div>
    </div>
    <div id="v2-closure"></div>
    <div class="viz-readout prose" id="v2-closure-readout"></div>
    <div class="viz-legend">
      <span class="item"><span class="swatch" style="background:var(--accent-soft);border:1px solid var(--accent)"></span>交集被拒绝</span>
      <span class="item"><span class="swatch" style="background:var(--surface-2);border:1px solid var(--line-strong)"></span>交集被保留</span>
    </div>
  </div>
</div>
<script>
(function () {
  function init() {
    var host = document.getElementById("v2-closure");
    if (!host) return;
    var pEls = [
      document.getElementById("v2-p1"),
      document.getElementById("v2-p2"),
      document.getElementById("v2-p3")
    ];
    var aEl = document.getElementById("v2-alpha2");
    var read = document.getElementById("v2-closure-readout");
    var outs = [
      document.getElementById("v2-p1-out"),
      document.getElementById("v2-p2-out"),
      document.getElementById("v2-p3-out")
    ];
    var aOut = document.getElementById("v2-alpha2-out");
    var NS = "http://www.w3.org/2000/svg";
    var sets = [[0], [1], [2], [0, 1], [0, 2], [1, 2], [0, 1, 2]];
    var labels = ["H₁", "H₂", "H₃", "H₁₂", "H₁₃", "H₂₃", "H₁₂₃"];
    var pos = {
      "0": [55, 292], "1": [305, 292], "2": [555, 292],
      "0,1": [105, 150], "0,2": [305, 150], "1,2": [505, 150],
      "0,1,2": [305, 18]
    };

    function mk(tag, attrs, parent) {
      var e = document.createElementNS(NS, tag);
      for (var k in attrs) {
        if (k === "text") e.textContent = attrs[k];
        else e.setAttribute(k, attrs[k]);
      }
      if (parent) parent.appendChild(e);
      return e;
    }

    function draw() {
      var ps = pEls.map(function (e) { return +e.value; });
      var alpha = +aEl.value;
      for (var i = 0; i < 3; i++) outs[i].textContent = ps[i].toFixed(4);
      aOut.textContent = alpha.toFixed(3);

      var pI = sets.map(function (S) {
        var mn = Math.min.apply(null, S.map(function (i) { return ps[i]; }));
        return Math.min(1, S.length * mn);
      });
      var rej = pI.map(function (p) { return p <= alpha; });
      var elem = [0, 1, 2].map(function (i) {
        return sets.every(function (S, k) {
          return S.indexOf(i) < 0 || rej[k];
        });
      });
      var adj = [0, 1, 2].map(function (i) {
        var mx = 0;
        sets.forEach(function (S, k) {
          if (S.indexOf(i) >= 0) mx = Math.max(mx, pI[k]);
        });
        return mx;
      });
      var order = [0, 1, 2].sort(function (a, b) { return ps[a] - ps[b]; });
      var holm = [false, false, false];
      var stop = false;
      for (var k = 0; k < 3; k++) {
        var idx = order[k];
        if (!stop && ps[idx] <= alpha / (3 - k)) holm[idx] = true;
        else stop = true;
      }

      host.innerHTML = "";
      var svg = mk("svg", {
        viewBox: "0 0 760 430",
        class: "closure-svg",
        role: "img",
        "aria-label": "三假设闭检验格"
      }, host);

      function edge(d) {
        mk("path", { d: d, fill: "none", stroke: "var(--line-strong)", "stroke-width": 1.4 }, svg);
      }
      edge("M 380 80 C 380 110 180 118 180 150");
      edge("M 380 80 L 380 150");
      edge("M 380 80 C 380 110 580 118 580 150");
      edge("M 180 212 C 180 245 130 255 130 292");
      edge("M 180 212 C 180 245 380 255 380 292");
      edge("M 380 212 C 380 245 130 255 130 292");
      edge("M 380 212 C 380 245 630 255 630 292");
      edge("M 580 212 C 580 245 380 255 380 292");
      edge("M 580 212 C 580 245 630 255 630 292");

      sets.forEach(function (S, k) {
        var key = S.join(",");
        var xy = pos[key];
        var g = mk("g", {}, svg);
        mk("rect", {
          x: xy[0], y: xy[1], width: 150, height: 62, rx: 8,
          fill: rej[k] ? "var(--accent-soft)" : "var(--surface-2)",
          stroke: rej[k] ? "var(--accent)" : "var(--line-strong)",
          "stroke-width": rej[k] ? 2 : 1
        }, g);
        mk("text", {
          x: xy[0] + 75, y: xy[1] + 21, "text-anchor": "middle",
          class: "n-label", fill: "var(--ink)", text: labels[k]
        }, g);
        mk("text", {
          x: xy[0] + 75, y: xy[1] + 40, "text-anchor": "middle",
          class: "n-p", fill: "var(--ink-2)", text: "p = " + pI[k].toFixed(4)
        }, g);
        mk("text", {
          x: xy[0] + 75, y: xy[1] + 56, "text-anchor": "middle",
          class: "n-status",
          fill: rej[k] ? "var(--accent)" : "var(--ink-3)",
          text: rej[k] ? "拒绝" : "保留"
        }, g);
      });

      var rejLabels = sets.filter(function (S, k) { return rej[k]; }).map(function (S, k) { return labels[sets.indexOf(S)]; });
      var elemTxt = [0, 1, 2].map(function (i) {
        return "H" + (i + 1) + " 校正 p = <b>" + adj[i].toFixed(4) + "</b>（" + (elem[i] ? "拒绝" : "保留") + "）";
      });
      var holmTxt = [0, 1, 2].map(function (i) {
        return "H" + (i + 1) + (holm[i] ? " 拒绝" : " 保留");
      });
      var msg = "α = <b>" + alpha.toFixed(3) + "</b>。局部 Bonferroni p：";
      msg += labels.map(function (l, k) { return l + " " + pI[k].toFixed(4); }).join("；") + "。";
      msg += "<br>被拒绝的交集：" + (rejLabels.length ? rejLabels.join("、") : "无") + "。";
      msg += "<br>闭合程序：" + elemTxt.join("；") + "。";
      msg += "<br>Holm 快捷程序：" + holmTxt.join("；") + "。";
      msg += "<br>两者" + (elem.every(function (v, i) { return v === holm[i]; }) ? "一致" : "不一致（这不应发生）") +
             "——在自由组合条件下，Holm 就是「每个交集用 Bonferroni 局部检验」的闭合程序。";
      msg += "<br>把 p₃ 从 0.0088 降到 0.0080：全局交集的局部 p 从 0.0264 降到 0.0240，H₃ 才会被闭合程序拒绝。";
      read.innerHTML = msg;
    }

    pEls.forEach(function (e) { e.addEventListener("input", draw); });
    aEl.addEventListener("input", draw);
    document.getElementById("viz-02-closure").__redraw = draw;
    draw();
  }
  (window.__viz = window.__viz || []).push(init);
})();
</script>
```

### 2.3.4 闭合检验程序的性质

#### 单调程序

**单调性**：若 $p_i<p_j$，则拒绝 $H_j$ 自动蕴含拒绝 $H_i$。也就是说，p 值更小的假设不会反而被保留。单调性避免逻辑矛盾，是多重检验程序的基本要求。若某个程序不满足，需要用校正 p 值的累积最大值强制单调。Shaffer 程序（2.6.2）就是需要强制单调的例子。

#### 和谐程序

**和谐性**（consonance）：若一个闭合程序拒绝了交集假设 $H_I$（$|I|>1$），则它至少拒绝一个被 $H_I$ 蕴含的元素假设 $H_J$（$J\subset I$）。和谐性是人们希望的性质，但非和谐程序在实践中也重要。Hommel 程序（2.6.8）就是非和谐闭合程序的例子：它可能拒绝全局假设 $H_I$（$I=\{1,\ldots,m\}$），却不拒绝任何其他交集假设。

#### $\alpha$ 穷竭程序

**$\alpha$ 穷竭**（$\alpha$-exhaustive）：闭合程序所依据的每个交集检验的规模恰为 $\alpha$，即 $P(\text{拒绝 }H_I)=\alpha$ 对所有 $H_I$ 成立。若程序不是 $\alpha$ 穷竭，可以把所有交集检验的规模都取到 $\alpha$，构造一个一致更强的程序。fallback（2.6.4）与 Hochberg（2.6.9）都不是 $\alpha$ 穷竭；它们仍被使用，是因为计算简单、解释直观。

### 2.3.5 划分原则

**划分原则**（partitioning principle）由 Stefansson、Kim and Hsu（1988）与 Finner and Strassburger（2002）提出。它有两个优点：

- 可以构造比闭合原则导出的程序更强的检验；
- 容易求逆，从而为参数构造同时置信集。

#### 划分的引例：两个剂量

把两个假设的并集划分为三个互斥假设：

$$H_1^*: \mu_1\le\mu_0,\ \mu_2\le\mu_0;\qquad H_2^*: \mu_1>\mu_0,\ \mu_2\le\mu_0;\qquad H_3^*: \mu_1\le\mu_0,\ \mu_2>\mu_0.$$

这三个假设互不相交，每个都可以在 $\alpha$ 水平上检验而不损害 FWER。判定规则：

- 拒绝 $H_1^*$：得出「$\mu_1>\mu_0$ 或 $\mu_2>\mu_0$」；
- 拒绝 $H_1^*$ 与 $H_2^*$：得出 $\mu_1>\mu_0$；类似地，拒绝 $H_1^*$ 与 $H_3^*$ 得出 $\mu_2>\mu_0$；
- 三个都拒绝：得出 $\mu_1>\mu_0$ 且 $\mu_2>\mu_0$。

与闭合方法不同，划分原则处理的不是闭合族 $H_1,H_2,H_{12}$，而是对 $H_1\cup H_2$ 的互斥划分。因为至多一个划分假设为真，即使不做多重性调整，也能把 FWER 控制在 $\alpha$。

#### 划分的一般情形

设 $\theta$ 是 $k$ 维参数，$H_i$ 断言 $\theta\in\Theta_i$。把 $m$ 个子集的并集划分为互不相交的子集 $\Theta_I^*$（$I\subseteq\{1,\ldots,m\}$），每个子集解释为「$H_i$ 对 $i\in I$ 为真，其余为假」。对每个 $\Theta_I^*$ 定义假设并在 $\alpha$ 水平检验。由于这些假设互斥，至多一个为真，所以不作多重性调整也能控制 FWER。

划分原则与同时置信区间的关系见 2.4.2：把参数空间划分成互斥的小区域，检验每个区域，所有未被拒绝的区域之并就是置信集。

---

## 2.4 校正后显著性水平、p 值与置信区间

多重推断通过调整单个假设的决策规则实现。三种等价语言：

1. **校正显著性水平**：把每个 $H_i$ 的阈值从 $\alpha$ 降到 $\alpha_i$，使总体错误率保持 $\alpha$。
2. **校正 p 值**：把原始 $p_i$ 向上调整为 $\tilde p_i$，仍与 $\alpha$ 比较。
3. **同时置信区间**：把区间加宽，使所有参数同时被覆盖的概率至少为 $1-\alpha$。

### 2.4.1 校正后显著性水平与 p 值

校正显著性水平 $\alpha_i$ 依赖于预先选定的 $\alpha$，因此不如校正 p 值常用。校正 p 值的定义（Westfall and Young, 1993）：**一个假设的校正 p 值，是利用给定的多重检验程序会拒绝该假设的最小显著性水平**。它的好处是不绑定某个 $\alpha$：同一组校正 p 值可以拿到不同 $\alpha$ 下比较，也可以让主要终点与次要终点使用不同的 $\alpha$。

对闭合程序，校正 p 值有统一公式。设 $p_I$ 是检验交集 $H_I$ 的 p 值，则

$$\tilde p_i=\max_{I:\,i\in I}p_I.$$

也就是说，$H_i$ 的校正 p 值是所有包含它的交集假设 p 值的最大值。当 $\tilde p_i\le\alpha$ 时拒绝 $H_i$。这个公式是 2.6–2.8 节推导各种程序校正 p 值的通用工具。

<div class="box key">
<div class="box-title">为什么是 max 而不是 min</div>
<p>闭合原则要求「所有包含 $H_i$ 的交集都被拒绝」。每个交集检验在 $p_I\le\alpha$ 时拒绝，所以 $H_i$ 被拒绝的最小 $\alpha$ 必须至少覆盖最大的 $p_I$。因此取 max。若取 min，就会只检查最容易拒绝的那个交集，违背闭合原则。</p>
</div>

### 2.4.2 同时置信区间

Lehmann（1986）给出由检验构造置信集的一般方法：对每个参数值 $\theta_0$，用 $\alpha$ 水平检验检验 $H:\theta=\theta_0$；所有未被拒绝的 $\theta_0$ 构成 $100(1-\alpha)\%$ 置信集。这个方法本质上是把参数空间划分成单点。

在多重检验中，划分原则给出自然推广：把参数空间划分为互斥的小区域，每个区域用合适的检验；所有未被拒绝的区域之并就是同时置信集 $C$。把 $C$ 投影到各坐标轴，就得到同时置信区间。单步程序的区间容易求；逐步程序的区间往往难求，因为拒绝集 $R$ 是数据依赖的。

---

## 2.5 常用的多重检验程序

### 2.5.1 分类

**按检验顺序**：

| 类型 | 规则 | 例子 | 特点 |
|---|---|---|---|
| 单步（single-step） | 每个假设的拒绝决定不依赖其他假设 | Bonferroni、单步 Dunnett | 简单；同时置信区间容易 |
| 逐步下降（step-down） | 从最小 p 值开始，依次拒绝；一旦保留就停止 | Holm、逐步下降 Dunnett | 比单步强；拒绝集单调 |
| 逐步上升（step-up） | 从最大 p 值开始，依次保留；一旦拒绝就拒绝其余 | Hochberg、Hommel、逐步上升 Dunnett | 常比逐步下降强；但需更多条件 |

**按分布假定**：

| 类型 | 依赖 | 例子 | 风险 |
|---|---|---|---|
| 基于 p 值（非参数） | 只依赖单变量 p 值 | Bonferroni、Holm、Hochberg、Hommel | 不利用相关性，相关强时保守 |
| 参数化 | 检验统计量的联合分布（多元正态/ $t$） | Dunnett、Tukey、Williams | 假定不成立时可能失控 |
| 基于重抽样 | 用 bootstrap/permutation 逼近联合分布 | maxT、置换程序 | 计算量大；bootstrap 近似，permutation 可精确 |

**按误差率**：2.6–2.8 节的所有程序都强控制 FWER；控制 gFWER/FDR 的程序在第 7 章。

### 2.5.2 记号

- $H_1,\ldots,H_m$：感兴趣的假设。
- $w_1,\ldots,w_m$：权重，$0\le w_i\le1$，$\sum w_i=1$。权重不等时，表示假设的重要性不同；剂量探索中可按预期效应大小分配。
- $t_1,\ldots,t_m$：检验统计量；$p_i$：由 $t_i$ 的原假设分布算出的原始 p 值。
- $p_{(1)}<\cdots<p_{(m)}$：有序 p 值；$H_{(1)},\ldots,H_{(m)}$：对应假设。
- **自由组合条件**（free combination）：各假设之间没有逻辑依赖。2.6–2.8 节默认此条件；例外是 Shaffer（2.6.2）与扩展 Shaffer-Royen（2.7.3）。

### 2.5.3 剂量探索试验示例

原书用一个血脂异常试验贯穿全章（印刷页 50–52）。四种剂量 D1（最低）至 D4（最高）与安慰剂比较，主要终点是 12 周 HDL 胆固醇平均升高值，每组 77 人。表 2.1 给出三种剂量-反应情形下的均值差、标准误、单侧 97.5% 置信下限、$t$ 统计量与原始单侧 p 值。

**表 2.1：剂量探索试验的三种情形（印刷页 51）**

| 情形 | 比较 | 均值差 | 标准误 | 单侧 97.5% 下限 | $t$ | 原始 p |
|---|---|---:|---:|---:|---:|---:|
| 1 | D1−安慰剂 | 2.90 | 1.44 | 0.07 | 2.01 | 0.0228* |
| 1 | D2−安慰剂 | 3.14 | 1.44 | 0.31 | 2.17 | 0.0152* |
| 1 | D3−安慰剂 | 3.56 | 1.44 | 0.73 | 2.46 | 0.0071* |
| 1 | D4−安慰剂 | 3.81 | 1.44 | 0.98 | 2.64 | 0.0043* |
| 2 | D1−安慰剂 | 2.60 | 1.45 | −0.23 | 1.80 | 0.0364 |
| 2 | D2−安慰剂 | 2.73 | 1.45 | −0.10 | 1.89 | 0.0297 |
| 2 | D3−安慰剂 | 3.45 | 1.45 | 0.61 | 2.38 | 0.0088* |
| 2 | D4−安慰剂 | 3.57 | 1.45 | 0.74 | 2.47 | 0.0070* |
| 3 | D1−安慰剂 | 3.10 | 1.45 | 0.27 | 2.15 | 0.0162* |
| 3 | D2−安慰剂 | 3.35 | 1.45 | 0.52 | 2.32 | 0.0105* |
| 3 | D3−安慰剂 | 3.69 | 1.45 | 0.86 | 2.55 | 0.0055* |
| 3 | D4−安慰剂 | 2.67 | 1.45 | −0.17 | 1.85 | 0.0329 |

星号表示在单侧 0.025 水平上显著。三种情形的临床含义：

- **情形 1**：剂量-反应单调递增，四个剂量都优于安慰剂。固定序列、fallback 等依赖顺序的程序会表现很好。
- **情形 2**：只有高剂量 D3、D4 有效，低剂量无效。固定序列从 D4 开始仍能连续拒绝 D4、D3；Holm 等数据驱动程序也能找到两个。
- **情形 3**：低三个剂量有效，最高剂量因耐受性下降而失效（伞形）。固定序列从 D4 开始，第一步就失败，什么都检不出；fallback 在 D4 失败后仍继续，能检出 D1–D3。这是本章最重要的对比之一。

<div class="box warn">
<div class="box-title">数值口径</div>
<p>表 2.1 的标准误印为 1.44/1.45，但由 $t$ 与 p 反推，情形 1 的精确标准误约为 1.445。本讲的 R 复算用 1.445 以复现表 2.3/2.5 的两位小数；若直接用 1.44，部分置信下限会差 0.01。这是四舍五入，不是方法差异。</p>
</div>

---

## 2.6 基于单变量 p 值的多重检验程序

### 2.6.1 Bonferroni 程序

对 $m$ 个等权重假设，Bonferroni 程序在

$$p_i\le\frac{\alpha}{m}$$

时拒绝 $H_i$。由一阶 Bonferroni 不等式，

$$P\left(\bigcup_{i=1}^m\{p_i\le\alpha/m\}\right)\le\sum_{i=1}^m P(p_i\le\alpha/m)\le m\cdot\frac{\alpha}{m}=\alpha,$$

对原始 p 值的任意联合分布都成立，因此强控制 FWER。它不需要任何分布假定，这是最大优点。

情形 1 中 $\alpha/4=0.00625$，只有 D4 的 p=0.0043 小于它；D3 的 0.0071 不够。所以 Bonferroni 只拒绝 D4。

Bonferroni 的缺点是保守：当 $m$ 大或检验强正相关时，实际 FWER 远低于 $\alpha$，把握度损失大。原书图 2.3（印刷页 56）用 100 万次模拟展示：$m=2$ 时 $\rho\le0.3$ 接近 0.025，$\rho\ge0.8$ 严重缩水；$m=5$ 时即使 $\rho\approx0.6$，实际错误率也低于 0.02。相关性越强，Bonferroni 越浪费 $\alpha$。

### 2.6.2 Holm 程序及其推广

Holm（1979）是逐步下降程序。等权重时：

- 第 1 步：若 $p_{(1)}\le\alpha/m$，拒绝 $H_{(1)}$ 并继续；否则保留全部，停止。
- 第 $i=2,\ldots,m-1$ 步：若 $p_{(i)}\le\alpha/(m-i+1)$，拒绝 $H_{(i)}$ 并继续；否则保留 $H_{(i)},\ldots,H_{(m)}$，停止。
- 第 $m$ 步：若 $p_{(m)}\le\alpha$，拒绝 $H_{(m)}$；否则保留。

它从与 Bonferroni 相同的 $\alpha/m$ 起步，随后门槛逐级升高：$\alpha/(m-1),\ldots,\alpha$。因此它拒绝的假设不少于 Bonferroni。2.3.3 节已经证明：Holm 就是「每个交集用 Bonferroni 局部检验」的闭合程序。

情形 1 的有序 p 值：$0.0043,0.0071,0.0152,0.0228$。第 1 步 $0.0043\le0.00625$，拒绝 D4；第 2 步 $0.0071\le0.00833$，拒绝 D3；第 3 步 $0.0152>0.0125$，保留 D1、D2。所以 Holm 拒绝 D3、D4，比 Bonferroni 多一个。

#### Shaffer 程序

Shaffer（1986）处理**逻辑依赖**：一部分假设为真必然蕴含另一些假设为真。最典型的是全部两两比较。以 5 组（安慰剂 + 4 剂量）为例，共有 $\binom{5}{2}=10$ 个两两比较。若 $H_{12}$ 与 $H_{13}$ 为真，则 $H_{23}$ 必真；但剂量-安慰剂比较之间没有这种关系：$H_{01}$ 与 $H_{02}$ 为真不蕴含 $H_{03}$。

Shaffer 把 Holm 的除数 $m-i+1$ 换成 $k_i$：在给定前 $i-1$ 个假设为假的条件下，$H_{(i)},\ldots,H_{(m)}$ 能同时为真的最大个数。第 $i$ 步拒绝 $H_{(i)}$ 若

$$p_{(i)}\le\frac{\alpha}{k_i}.$$

对 5 组的 10 个两两比较：$k_1=10$；第一步拒绝一个后，最多还有 6 个两两假设同时为真（把 5 组分成 1 与 4，4 组内部的 6 个比较都真），所以 $k_2=6$。Holm 第二步的除数是 $10-2+1=9$，Shaffer 用 6，改进了不少。

Shaffer 方法 2 使用观测到的有序 p 值对应的具体假设序列，除数 $l_i\le k_i$，一致强于方法 1；它是截断闭合程序，首次不显著就停止，以保证单调性。Shaffer 程序在成对比较中很有用；III 期试验中成对比较不常见，早期研究更多。

### 2.6.3 固定序列程序

固定序列（fixed-sequence）要求预先指定检验顺序 $H_1,\ldots,H_m$，通常按临床重要性或预期效应排序。第 $i$ 步拒绝 $H_i$ 的条件是

$$p_1\le\alpha,\ p_2\le\alpha,\ \ldots,\ p_i\le\alpha.$$

每一步都用完整的 $\alpha$，不做 $\alpha/m$ 调整。为什么能控制 FWER？因为要拒绝第 $i$ 个假设，必须已经拒绝了前面所有假设；若第 $i$ 个是真假设，前面 $i-1$ 个被拒绝是前提，而 $P(p_i\le\alpha)\le\alpha$。更严格地说，FWER 由第一个真假设的检验控制。

固定序列的把握度高度依赖顺序。若真实效应顺序与指定顺序一致（情形 1、2），它比 Bonferroni/Holm 强；若顺序错（情形 3，D4 无效而 D1–D3 有效），它在第一步就失败，什么都不拒绝。**固定序列不是「按数据排序」，而是「按预先规定的顺序」**；数据出来后再改顺序，会破坏 FWER 控制。

### 2.6.4 回退程序

回退（fallback）程序由 Wiens（2003）提出，是在固定序列与 Holm 之间的折中。设假设已排序，权重 $w_1,\ldots,w_m$ 满足 $\sum w_i=1$；把 $\alpha$ 分成 $\alpha w_i$。算法：

- 第 1 步：在 $\alpha_1=\alpha w_1$ 下检验 $H_1$；拒绝或保留，进入下一步。
- 第 $i=2,\ldots,m$ 步：若 $H_{i-1}$ 被拒绝，在 $\alpha_i=\alpha_{i-1}+\alpha w_i$ 下检验 $H_i$；若 $H_{i-1}$ 被保留，在 $\alpha_i=\alpha w_i$ 下检验 $H_i$。若 $p_i\le\alpha_i$，拒绝；否则保留。进入下一步。

关键差别：**即使某一步失败，程序仍继续**；失败后下一步的门槛回到该假设自己的 $\alpha w_i$，而不是停止。若前一步成功，门槛累加（把前一步的 $\alpha$ 结转过来）。这解释了情形 3：

- D4 在 $\alpha/4=0.00625$ 下失败（p=0.0329）；
- D3 在 $\alpha/4=0.00625$ 下成功（p=0.0055），结转 $\alpha/4$；
- D2 在 $2\alpha/4=0.0125$ 下成功（p=0.0105），结转；
- D1 在 $3\alpha/4=0.01875$ 下成功（p=0.0162）。

所以 fallback 拒绝 D1–D3，而固定序列一个都不拒绝。情形 1 中四个都成功，门槛依次为 $0.00625,0.0125,0.01875,0.025$。

Wiens and Dmitrienko（2005）证明 fallback 是闭合程序，强控制 FWER；它一致强于同权重的加权 Bonferroni。当 $w_1=1$、其余权重为 0 时，fallback 退化为固定序列。fallback 不是 $\alpha$ 穷竭，因此理论上还可以一致改进（扩展 fallback）；但它计算简单，实践中常用。

### 2.6.5 基于 Bonferroni 的闭合检验程序

前四个程序（Bonferroni、Holm、Shaffer、固定序列、fallback）都可以放进一个统一的类：**B 类**。对每个交集 $H_J=\cap_{j\in J}H_j$，选一组非负权重 $w_j(J)$，$\sum_{j\in J}w_j(J)=1$，用加权 Bonferroni 检验：

$$p_J=\min\left(1,\ \min_{j\in J}\frac{p_j}{w_j(J)}\right).$$

闭合程序的校正 p 值就是 $\tilde p_i=\max_{I\ni i}p_I$。不同的权重规则产生不同的程序：

- Holm：$w_j(J)=1/|J|$；
- 固定序列：权重集中在序列最前的假设；
- fallback：按顺序把 $\alpha$ 分给各假设，失败后重新分配；
- 门控程序（第 5 章）：按图结构分配。

**S 类快捷程序**：若权重满足一个温和的单调性条件，闭合程序可以写成 $m$ 步的逐步拒绝规则，不必枚举 $2^m-1$ 个交集。Holm、固定序列、fallback 都属于 S 类；Shaffer 是例外（需要逻辑依赖，不能用同样的快捷）。S 类的直观：从全局交集开始，若拒绝，则必有一个元素假设可立即拒绝；删去它，再检验剩余全局交集，直到首次不拒绝。

**同时置信区间**：S 类还可以构造与程序相容的单侧同时置信区间。设 $R$ 是拒绝集，$A=I\setminus R$ 是保留集；对 $i\notin R$，用局部水平 $\alpha_i(A)$ 的边际下限；对 $i\in R$，下限本质上反映「$\theta_i>0$」的决策，通常设为 0（除非全部拒绝）。这就是 2.6.11 节表 2.3 中「Holm 已拒绝的假设下限为 0」的来源。

**图形表示**：Bretz 等（2009b）用有向图表示逐步拒绝策略。每个节点是一个假设，节点权重是局部 $\alpha$；边权重是当一个假设被拒绝时转移给另一个假设的 $\alpha$ 比例。原书图 2.4（印刷页 66）给出 fallback 的图：$H_1\to H_2\to H_3$ 单向传递；若 $H_3$ 被拒绝，它的 $\alpha$ 不再转移。把 $H_3$ 的 $\alpha$ 指回 $H_1,H_2$，就得到 fallback 的 $\alpha$ 穷竭扩展；把转移指向层级中第一个尚未拒绝的假设，就得到另一种扩展（Hommel and Bretz, 2008）。图论语言在门控程序（第 5 章）中会反复出现。

### 2.6.6 反向固定序列程序

反向固定序列是固定序列的镜像。考虑有序假设 $H_1,\ldots,H_m$：

- 从 $H_1$ 开始，在完整 $\alpha$ 下检验；
- 若 $H_1$ 被拒绝，其余假设自动拒绝，停止；
- 否则保留 $H_1$，检验 $H_2$；一般地，在第 $i$ 步，若 $p_j>\alpha$（$j=1,\ldots,i-1$）且 $p_i\le\alpha$，则保留 $H_1,\ldots,H_{i-1}$，拒绝 $H_i,\ldots,H_m$。

若 $H_1,\ldots,H_m$ 是嵌套假设（$i>j$ 时 $H_i\subset H_j$），该程序强控制 FWER。因为拒绝 $H_j$ 蕴含拒绝所有 $i\ge j$ 的 $H_i$。校正 p 值就是原始 p 值：$\tilde p_i=p_i$。

典型应用是非劣效性与优效性。设治疗差异 $\delta$，非劣效界值 $\gamma>0$：

$$H_1:\delta\le-\gamma\quad(\text{非劣效}),\qquad H_2:\delta\le0\quad(\text{优效}).$$

$H_1\subset H_2$。固定序列先检验非劣效（$\alpha$），成功后再检验优效（$\alpha$）；反向固定序列先检验优效（$\alpha$），若优效不成立，再检验非劣效（$\alpha$）。两条路径都控制 FWER，选择取决于你想把哪个结论放在「第一道门」。

### 2.6.7 Simes 全局检验

Simes（1986）检验全局假设 $H_I=\cap_{i=1}^m H_i$：

$$\text{拒绝 }H_I\quad\text{若存在 }i\text{ 使 }p_{(i)}\le\frac{i\alpha}{m}.$$

它利用全部有序 p 值，而不只是最小 p 值，因此比基于 Bonferroni 的全局检验更强。若 $p_1,\ldots,p_m$ 独立，Simes 检验的规模恰为 $\alpha$。

但 Simes 检验**不能直接用于单个假设**：不能因为 $p_{(i)}\le i\alpha/m$ 就拒绝 $H_{(i)}$；这样做的 FWER 不受控（Hommel, 1988）。它只是一个全局检验，要变成单个假设的程序，需要 Hochberg/Hommel 这样的逐步版本。

在相依情形下，Simes 的表现取决于相关结构。原书总结（印刷页 64）：

- 独立：精确；
- 正相关（多元正态、等相关非负）：在很广的条件下保持 I 类错误率；Sarkar 与 Chang 证明二阶多元全正（MTP2）时成立；
- 负相关：单侧情形可能反保守（anticonservative）；Hochberg and Rom 的模拟显示最坏约 10% 膨胀；
- Hommel 构造了 I 类错误率可以膨胀的极端反例，但在药学应用中很少遇到。

原书图 2.5（印刷页 65）显示：$m=2,5$ 时，Simes 的实际错误率在 $\rho\le0.4$ 时仅略低于 0.025，$\rho\to1$ 时接近 0.025；整体优于 Bonferroni（原书图 2.3）。

### 2.6.8 Hommel 程序

Hommel 程序用 Simes 全局检验代替 Bonferroni 来检验闭合族中的交集。等权重时：

- 第 1 步：若 $p_{(m)}>\alpha$，保留 $H_{(m)}$，进入下一步；否则拒绝全部，停止。
- 第 $i=2,\ldots,m-1$ 步：若对 $j=1,\ldots,i$ 都有 $p_{(m-j+1)}>(i-j+1)\alpha/i$，保留 $H_{(m-i+1)}$，进入下一步；否则拒绝所有剩余假设，停止。
- 第 $m$ 步：若对 $j=1,\ldots,m$ 都有 $p_{(m-j+1)}>(m-j+1)\alpha/m$，保留 $H_{(1)}$；否则拒绝 $H_{(1)}$。

情形 2 的有序 p 值：$p_{(1)}=0.0070$（D4），$p_{(2)}=0.0088$（D3），$p_{(3)}=0.0297$（D2），$p_{(4)}=0.0364$（D1）。

- 第 1 步：$0.0364>0.025$，保留 D1。
- 第 2 步：$0.0297>0.0125$ 且 $0.0364>0.025$，保留 D2。
- 第 3 步：$0.0088>0.00833$、$0.0297>0.0167$、$0.0364>0.025$，保留 D3。
- 第 4 步：$j=1$ 的 $0.0070>0.00625$ 成立，但 $j=3$ 的 $0.0088>0.0125$ 不成立；所以拒绝 D4。

这与表 2.2 的 Hommel 行一致：只有 D4 的校正 p=0.0210 小于 0.025。Hommel 是**非和谐**闭合程序：它可能拒绝全局假设，却不拒绝任何元素假设；这种情形在 $p_{(m)}\le\alpha$ 时不会发生（此时全部拒绝），但在中间区域可能出现。

Hommel 一致强于 Holm：Holm 只在 $p_{(1)}\le\alpha/m$ 时拒绝 $H_{(1)}$，而 Hommel 在 $p_{(1)}>\alpha/m$ 时也可能拒绝（如情形 2）。它也比 Hochberg 强，但算法更复杂。

### 2.6.9 Hochberg 程序

Hochberg（1988）是逐步上升程序，同样基于 Simes 全局检验。等权重时：

- 第 1 步：若 $p_{(m)}>\alpha$，保留 $H_{(m)}$，进入下一步；否则拒绝全部，停止。
- 第 $i=2,\ldots,m-1$ 步：若 $p_{(m-i+1)}>\alpha/i$，保留 $H_{(m-i+1)}$，进入下一步；否则拒绝所有剩余假设，停止。
- 第 $m$ 步：若 $p_{(1)}>\alpha/m$，保留 $H_{(1)}$；否则拒绝。

情形 1 中最大 p=0.0228≤0.025，Hochberg 拒绝全部四个剂量。情形 2 中：

- $p_{(4)}=0.0364>0.025$，保留 D1；
- $p_{(3)}=0.0297>0.0125$，保留 D2；
- $p_{(2)}=0.0088>0.00833$，保留 D3；
- $p_{(1)}=0.0070>0.00625$，保留 D4。

所以 Hochberg 在情形 2 一个都不拒绝；而 Hommel 拒绝 D4。这体现了「Hommel 一致强于 Hochberg」。

Hochberg 与 Holm 的关系：Hochberg 一致强于 Holm，但弱于 Hommel。它控制 FWER 的条件与 Simes 检验相同（正相关、MTP2 等）。Rom（1990）给出了一个一致强于 Hochberg 的逐步上升程序，但需要制表临界值；Hochberg 的临界值不需要制表，计算简单，因此仍是实践中最常用的 Simes 型程序。原书明确说它**不是 $\alpha$ 穷竭**，理论上还可以改进，但简单透明更重要（印刷页 67）。

### 2.6.10 校正后 p 值

等权重时，常用程序的校正 p 值：

**Bonferroni**

$$\tilde p_i=\min(1,mp_i).$$

**Holm**

$$\tilde p_{(i)}=\begin{cases}\min(1,mp_{(1)}),&i=1,\\\max\left(\tilde p_{(i-1)},(m-i+1)p_{(i)}\right),&i=2,\ldots,m.\end{cases}$$

**固定序列**

$$\tilde p_i=\max(p_1,\ldots,p_i),\qquad i=1,\ldots,m.$$

**Hochberg**

$$\tilde p_{(i)}=\begin{cases}p_{(m)},&i=m,\\\min\left(\tilde p_{(i+1)},(m-i+1)p_{(i)}\right),&i=m-1,\ldots,1.\end{cases}$$

**Fallback 与 Hommel**：用 2.4.1 的闭合公式 $\tilde p_i=\max_{I\ni i}p_I$ 计算；实际实现可用 `p.adjust(..., "hommel")` 或专门的 fallback 算法。

表 2.2 给出六种程序在三种情形下的校正 p 值（原书印刷页 69）。这张表是本章的「总练习」：同一组原始 p 值，六种程序给出不同拒绝集。

**表 2.2：六种程序的校正 p 值（α=0.025；星号表示显著）**

| 情形 | 程序 | D1 | D2 | D3 | D4 |
|---|---|---:|---:|---:|---:|
| 1 | Bonferroni | 0.0912 | 0.0608 | 0.0284 | 0.0172* |
| 1 | Holm | 0.0304 | 0.0304 | 0.0213* | 0.0172* |
| 1 | 固定序列 | 0.0228* | 0.0152* | 0.0071* | 0.0043* |
| 1 | Fallback | 0.0228* | 0.0203* | 0.0172* | 0.0172* |
| 1 | Hommel | 0.0228* | 0.0228* | 0.0213* | 0.0142* |
| 1 | Hochberg | 0.0228* | 0.0228* | 0.0213* | 0.0172* |
| 2 | Bonferroni | 0.1456 | 0.1188 | 0.0352 | 0.0280 |
| 2 | Holm | 0.0594 | 0.0594 | 0.0280 | 0.0280 |
| 2 | 固定序列 | 0.0364 | 0.0297 | 0.0088* | 0.0070* |
| 2 | Fallback | 0.0396 | 0.0396 | 0.0280 | 0.0280 |
| 2 | Hommel | 0.0364 | 0.0364 | 0.0264 | 0.0210* |
| 2 | Hochberg | 0.0364 | 0.0364 | 0.0264 | 0.0264 |
| 3 | Bonferroni | 0.0648 | 0.0420 | 0.0220* | 0.1316 |
| 3 | Holm | 0.0324 | 0.0315 | 0.0220* | 0.0329 |
| 3 | 固定序列 | 0.0329 | 0.0329 | 0.0329 | 0.0329 |
| 3 | Fallback | 0.0220* | 0.0220* | 0.0220* | 0.1316 |
| 3 | Hommel | 0.0324 | 0.0243* | 0.0210* | 0.0329 |
| 3 | Hochberg | 0.0324 | 0.0315 | 0.0220* | 0.0329 |

逐情形读表：

- **情形 1（全有效）**：Bonferroni 只拒绝 D4；Holm 拒绝 D3、D4；固定序列、fallback、Hommel、Hochberg 拒绝全部。原因是所有原始 p 都小于 0.025，且最大 p=0.0228≤0.025，Hommel/Hochberg 直接全拒绝；固定序列与 fallback 按顺序连续成功。
- **情形 2（只有高剂量有效）**：Bonferroni 一个都不拒绝（D4 校正 p=0.0280）；Holm 也一个都不拒绝；固定序列拒绝 D3、D4（从 D4 开始，连续成功）；fallback 一个都不拒绝（D4 第一步失败，D3 在 α/4 下 p=0.0088>0.00625，也失败；后续同理）；Hommel 拒绝 D4；Hochberg 一个都不拒绝。**同一组数据，结论从 0 个到 2 个显著，取决于程序。**
- **情形 3（伞形）**：Bonferroni 只拒绝 D3；Holm 只拒绝 D3；固定序列一个都不拒绝（D4 第一步失败）；fallback 拒绝 D1–D3；Hommel 拒绝 D2、D3；Hochberg 只拒绝 D3。fallback 在这里表现最好，因为它不要求单调顺序，失败后仍继续。

这张表说明：**没有「普遍最强」的程序，只有与假设结构匹配的程序**。固定序列在单调情形极强，在伞形情形很弱；fallback 在伞形情形稳健；Hommel/Hochberg 不依赖顺序，但在某些边界上不如 fallback。

```html
<div class="viz" data-viz id="viz-02-procedures">
  <div class="viz-head">
    <p class="viz-title">图 2.2　六种程序的校正 p 值与拒绝集</p>
    <p class="viz-sub">数据为原书表 2.2（印刷页 69），α 可调。每个点是一个剂量-安慰剂比较的校正 p 值；点落在虚线以下即被拒绝。用来观察「同一组数据、不同程序、不同结论」。</p>
  </div>
  <div class="viz-body">
    <div class="viz-controls">
      <div class="ctl">
        <label for="v2-scenario">剂量-反应情形</label>
        <select id="v2-scenario">
          <option value="S1">情形 1：全有效</option>
          <option value="S2" selected>情形 2：仅高剂量有效</option>
          <option value="S3">情形 3：伞形</option>
        </select>
      </div>
      <div class="ctl">
        <label for="v2-alpha">显著性水平 α <output id="v2-alpha-out">0.025</output></label>
        <input type="range" id="v2-alpha" min="0.005" max="0.050" step="0.001" value="0.025">
      </div>
    </div>
    <div id="v2-chart"></div>
    <div class="viz-readout prose" id="v2-readout"></div>
    <div class="viz-legend" id="v2-legend"></div>
  </div>
</div>
<script>
(function () {
  function init() {
    var host = document.getElementById("v2-chart");
    if (!host || !window.MTest) return;
    var T = window.MTest;
    var sel = document.getElementById("v2-scenario");
    var aEl = document.getElementById("v2-alpha");
    var aOut = document.getElementById("v2-alpha-out");
    var read = document.getElementById("v2-readout");
    var legend = document.getElementById("v2-legend");
    var names = ["Bonferroni", "Holm", "固定序列", "Fallback", "Hommel", "Hochberg"];
    var colors = ["var(--series-1)", "var(--series-2)", "var(--series-3)",
                  "var(--series-4)", "var(--series-5)", "var(--series-6)"];
    var data = {
      S1: [
        [0.0912, 0.0608, 0.0284, 0.0172],
        [0.0304, 0.0304, 0.0213, 0.0172],
        [0.0228, 0.0152, 0.0071, 0.0043],
        [0.0228, 0.0203, 0.0172, 0.0172],
        [0.0228, 0.0228, 0.0213, 0.0142],
        [0.0228, 0.0228, 0.0213, 0.0172]
      ],
      S2: [
        [0.1456, 0.1188, 0.0352, 0.0280],
        [0.0594, 0.0594, 0.0280, 0.0280],
        [0.0364, 0.0297, 0.0088, 0.0070],
        [0.0396, 0.0396, 0.0280, 0.0280],
        [0.0364, 0.0364, 0.0264, 0.0210],
        [0.0364, 0.0364, 0.0264, 0.0264]
      ],
      S3: [
        [0.0648, 0.0420, 0.0220, 0.1316],
        [0.0324, 0.0315, 0.0220, 0.0329],
        [0.0329, 0.0329, 0.0329, 0.0329],
        [0.0220, 0.0220, 0.0220, 0.1316],
        [0.0324, 0.0243, 0.0210, 0.0329],
        [0.0324, 0.0315, 0.0220, 0.0329]
      ]
    };
    var label = { S1: "情形 1", S2: "情形 2", S3: "情形 3" };

    if (!legend.dataset.done) {
      names.forEach(function (nm, k) {
        var s = document.createElement("span");
        s.className = "item";
        s.innerHTML = '<span class="swatch dot" style="background:' + colors[k] + '"></span>' + nm;
        legend.appendChild(s);
      });
      legend.dataset.done = "1";
    }

    function draw() {
      var key = sel.value, alpha = +aEl.value;
      aOut.textContent = alpha.toFixed(3);
      var D = data[key];
      var c = new T.Chart(host, {
        height: 330,
        margin: { top: 18, right: 26, bottom: 58, left: 74 },
        xLabel: "剂量-安慰剂比较",
        yLabel: "校正 p 值",
        xDomain: [0.55, 4.45],
        yDomain: [0, 0.16],
        xTickValues: [1, 2, 3, 4],
        yTickValues: [0, 0.04, 0.08, 0.12, 0.16],
        xFormat: function (v) { return "D" + v; },
        yFormat: function (v) { return v.toFixed(2); }
      });
      c.setScales([0.55, 4.45], [0, 0.16]).axes();
      c.hline(alpha, { color: "var(--danger)", dash: "5 4", label: "α = " + alpha.toFixed(3) });
      var offs = [-0.18, -0.108, -0.036, 0.036, 0.108, 0.18];
      for (var k = 0; k < names.length; k++) {
        var pts = [];
        for (var d = 0; d < 4; d++) {
          var x = d + 1 + offs[k];
          pts.push([x, D[k][d]]);
          c.dots([[x, D[k][d]]], { color: colors[k], r: 4.2 });
        }
        c.line(pts, { color: colors[k], width: 1.3, opacity: 0.55 });
      }
      var counts = [];
      for (var k = 0; k < names.length; k++) {
        var n = 0;
        for (var d = 0; d < 4; d++) if (D[k][d] <= alpha) n++;
        counts.push(n);
      }
      var msg = "<b>" + label[key] + "</b>，α = <b>" + alpha.toFixed(3) + "</b>：";
      msg += "拒绝个数依次为 <b>" + counts.join(" / ") + "</b>（" + names.join(" / ") + "）。";
      msg += "<br>看两件事：第一，同一个剂量在不同程序下的校正 p 值可以差一个数量级；";
      msg += "第二，固定序列与 fallback 的差别只在「顺序失败后是否继续」，情形 3 把这一点放大。";
      msg += "<br>注意：这些是<strong>校正 p 值</strong>，不是原始 p 值；点落在 α 虚线以下才表示该程序拒绝该假设。";
      read.innerHTML = msg;
    }

    sel.addEventListener("change", draw);
    aEl.addEventListener("input", draw);
    document.getElementById("viz-02-procedures").__redraw = draw;
    draw();
  }
  (window.__viz = window.__viz || []).push(init);
})();
</script>
```

#### R 复算：表 2.2 逐格一致

`code/chapter-02.R` 用 base R 的 `p.adjust()` 复算 Bonferroni、Holm、Hommel、Hochberg，用自写的 `fixed_seq()` 与 `fallback_adj()` 复算固定序列与 fallback。2026-11-02 实跑，R 4.6.0。输出（原样粘贴）：

```text
=== Table 2.2: adjusted p-values (D1-D4) ===

S1
               D1     D2     D3     D4
Bonferroni 0.0912 0.0608 0.0284 0.0172
Holm       0.0304 0.0304 0.0213 0.0172
Fixed      0.0228 0.0152 0.0071 0.0043
Fallback   0.0228 0.0203 0.0172 0.0172
Hommel     0.0228 0.0228 0.0213 0.0142
Hochberg   0.0228 0.0228 0.0213 0.0172
max |computed - book| = 3.33e-05 

S2
               D1     D2     D3     D4
Bonferroni 0.1456 0.1188 0.0352 0.0280
Holm       0.0594 0.0594 0.0280 0.0280
Fixed      0.0364 0.0297 0.0088 0.0070
Fallback   0.0396 0.0396 0.0280 0.0280
Hommel     0.0364 0.0364 0.0264 0.0210
Hochberg   0.0364 0.0364 0.0264 0.0264
max |computed - book| = 0 

S3
               D1     D2     D3     D4
Bonferroni 0.0648 0.0420 0.0220 0.1316
Holm       0.0324 0.0315 0.0220 0.0329
Fixed      0.0329 0.0329 0.0329 0.0329
Fallback   0.0220 0.0220 0.0220 0.1316
Hommel     0.0324 0.0243 0.0210 0.0329
Hochberg   0.0324 0.0315 0.0220 0.0329
max |computed - book| = 0 
```

S1 的 3.33×10⁻⁵ 来自 fallback 的二分搜索容差，不是方法差异；其余两情形逐格一致。

### 2.6.11 同时置信区间

考虑单侧参数问题：$H_i:\theta_i\le0$ 对 $K_i:\theta_i>0$，$i=1,\ldots,m$。设 $\hat\theta_i$ 服从均值 $\theta_i$、标准差 $\sigma_i$ 的正态分布，估计标准误为 $s_i$；$z_x$ 是标准正态的 $(1-x)$ 分位点。

**Bonferroni**

$$\tilde L_i=\hat\theta_i-z_{\alpha/m}s_i.$$

**Holm**（Strassburger and Bretz, 2008；Guilbaud, 2008）

$$\tilde L_i=\begin{cases}0,&i\in R,\ R\ne I,\\\hat\theta_i-z_{\alpha/(m-r)}s_i,&i\notin R,\\\max(0,\hat\theta_i-z_{\alpha/m}s_i),&R=I,\end{cases}$$

其中 $R$ 是拒绝集，$r=|R|$。已拒绝的假设下限设为 0，除非全部拒绝；保留的假设用 $\alpha/(m-r)$ 的边际下限。

**固定序列**（Hsu and Berger, 1999）

$$\tilde L_i=\begin{cases}0,&i\in R,\ R\ne I,\\\hat\theta_i-z_\alpha s_i,&i=i^*,\ R\ne I,\\\min_{i\in I}\{\hat\theta_i-z_\alpha s_i\},&R=I,\end{cases}$$

其中 $i^*$ 是序列中第一个未被拒绝的假设；$j>i^*$ 的假设未被检验，没有置信区间。

**Fallback**（Strassburger and Bretz, 2008 的推广）：对 $i\in A$（保留集），

$$\tilde L_i=\hat\theta_i-z_{\alpha_i(A)}s_i,\qquad \alpha_i(A)=\frac{\alpha(i-\ell_i(A))}{m},$$

其中 $\ell_i(A)$ 是 $A$ 中小于 $i$ 的最大下标（若 $i$ 是 $A$ 中最小，则为 0）。对 $i\in R$（拒绝集），取所有 $J\subseteq A$ 上的最小值：

$$\tilde L_i=\min_{J\subseteq A}\max\left(0,\ \hat\theta_i-z_{\alpha_i^*(J)}s_i\right),\qquad
\alpha_i^*(J)=\frac{\alpha-\sum_{j\in J}\alpha_j(J)}{m-|J|}.$$

若 $R=I$，$\tilde L_i=\max(0,\hat\theta_i-z_{\alpha/m}s_i)$。这个公式看起来复杂，但表 2.3 的情形 1 全部拒绝，退化为「前三个 0，最后一个正」。

**表 2.3：情形 1 的单侧 97.5% 同时置信下限（印刷页 73）**

| 程序 | D1 | D2 | D3 | D4 |
|---|---:|---:|---:|---:|
| Bonferroni | −0.71 | −0.47 | −0.05 | 0.20 |
| Holm | −0.34 | −0.10 | 0.00 | 0.00 |
| 固定序列 | 0.07 | 0.07 | 0.07 | 0.07 |
| Fallback | 0.00 | 0.00 | 0.00 | 0.20 |

读表要点：

1. **未拒绝的假设，下限小于 0**。Bonferroni 的 D1–D3 下限都是负的；Holm 的 D1、D2 也是负的。下限小于 0 与「校正 p>0.025」一致。
2. **Holm 已拒绝的假设，下限设为 0**。D3、D4 被 Holm 拒绝，但下限是 0，不是正数；这损失了「效应可能有多大」的信息。Bonferroni 的 D4 下限 0.20 反而更有信息量，尽管 Bonferroni 拒绝得更少。
3. **固定序列全部拒绝时，四个下限相同**，都是 $\min_i(\hat\theta_i-z_\alpha s_i)=0.07$。这不是说四个效应一样大，而是同时置信集在「全部拒绝」时的保守投影。
4. **Fallback 全部拒绝时，前三个下限为 0，只有 D4 为正**。它利用了 fallback 的非 $\alpha$ 穷竭结构，比一般闭合方法更尖锐；但仍不如 Bonferroni 对 D4 的 0.20 直观。

这四条就是「同时置信区间」与「校正 p 值」的差别：校正 p 值回答「是否拒绝」，同时置信区间回答「效应至少有多大」，而逐步程序的区间往往为了兼容拒绝规则而牺牲已拒绝假设的下界信息。

---

## 2.7 参数化多重检验程序

基于 p 值的程序只使用单变量 p 值，不利用检验统计量之间的相关性。若结局服从正态分布，且多个剂量-对照比较的检验统计量服从多元正态/ $t$ 分布，就可以利用相关结构提高把握度。这类程序称为**参数化程序**。最著名的是 Dunnett（1955）程序。

### 2.7.1 单步 Dunnett 程序

考虑平衡单向布局：

$$y_{ij}=\mu_i+\varepsilon_{ij},\qquad i=0,\ldots,m,\quad j=1,\ldots,n,$$

其中 $i=0$ 是安慰剂，$\varepsilon_{ij}\sim N(0,\sigma^2)$ 独立。检验

$$H_i:\theta_i=\mu_i-\mu_0=0\quad\text{对}\quad K_i:\theta_i>0,\qquad i=1,\ldots,m.$$

检验统计量

$$t_i=\frac{\bar y_i-\bar y_0}{s\sqrt{2/n}},$$

其中 $s$ 是合并样本标准差。在 $H_i$ 下，$t_i$ 的边缘分布是 $t$ 分布；当 $s$ 由全部 $m+1$ 组共同估计时，自由度为 $\nu=(m+1)(n-1)$。原书此处写 $2(n-1)$，与后文 Dunnett 的自由度 $\nu=(m+1)(n-1)$ 不一致；按合并方差的定义，应取后者。但 $t_1,\ldots,t_m$ 是相关的，因为共享 $\bar y_0$ 与 $s$。在平衡设计下，任意两个 $t_i,t_j$ 的相关系数为

$$\rho=\frac{n}{n+n}=\frac12.$$

Dunnett 临界值 $u_\alpha(m,\nu)$ 是「$m$ 个等相关 $t$ 统计量的最大值」的 $(1-\alpha)$ 分位点，自由度

$$\nu=(m+1)(n-1).$$

它由多元 $t$ 分布计算：

$$u_\alpha(m,\nu)=F^{-1}(1-\alpha\mid m,\nu),\qquad F(x\mid m,\nu)=P\left(\max_{i=1}^m T_i\le x\right),$$

其中 $T_i$ 在全局原假设下服从等相关多元 $t$。Dunnett 程序在 $t_i\ge u_\alpha(m,\nu)$ 时拒绝 $H_i$。

因为 $u_\alpha(m,\nu)$ 小于 Bonferroni 临界值，Dunnett 比 Bonferroni 更容易拒绝。情形 1：

- Bonferroni 临界值按原书的两样本自由度 152 为 $t_{0.025/4}(152)\approx2.53$；按合并方差自由度 380 约为 2.50。两种口径下都只有 $t_4=2.64$ 超过，拒绝 D4。
- Dunnett 临界值 $u_{0.025}(4,380)\approx2.45$；$t_3=2.46$、$t_4=2.64$ 都超过，拒绝 D3、D4。

这就是「利用相关性」的直接收益：D3 的 t=2.46 在 Bonferroni 下不够，在 Dunnett 下够了。

Dunnett 的适用条件：检验统计量渐近多元正态，且相关结构接近等相关。平衡设计下相关系数恰为 0.5；非平衡设计要用其他算法。二值结局在比例差异不大、异方差可控时也可近似使用（Chuang-Stein and Tong, 1995），但更稳妥的是拟合模型，用模型导出的多重性调整（Hothorn、Bretz and Westfall, 2008）。

### 2.7.2 逐步 Dunnett 程序

单步 Dunnett 与 Bonferroni 一样是单步、非 $\alpha$ 穷竭的；因此可以用闭合原则构造更强的逐步版本。

#### 逐步下降 Dunnett

由 Naik（1975）与 Marcus、Peritz and Gabriel（1976）提出。把 t 统计量从大到小排序：$t_{(1)}>\cdots>t_{(m)}$，对应假设 $H_{(1)},\ldots,H_{(m)}$。第 $i$ 步的临界值

$$c_i=u_\alpha(m-i+1,\nu).$$

算法：

- 第 1 步：若 $t_{(1)}\ge c_1=u_\alpha(m,\nu)$，拒绝 $H_{(1)}$，继续；否则保留全部，停止。
- 第 $i=2,\ldots,m-1$ 步：若 $t_{(i)}\ge c_i=u_\alpha(m-i+1,\nu)$，拒绝 $H_{(i)}$，继续；否则保留 $H_{(i)},\ldots,H_{(m)}$，停止。
- 第 $m$ 步：若 $t_{(m)}\ge c_m=u_\alpha(1,\nu)=t_\alpha(\nu)$，拒绝 $H_{(m)}$；否则保留。

临界值递减：$c_1>c_2>\cdots>c_m$，所以后续检验越来越容易拒绝。逐步下降 Dunnett 一致强于单步 Dunnett，也强于 Holm（因为它用了相关性）。

情形 1 的有序 t：$2.64,2.46,2.17,2.01$；临界值 $2.45,2.36,2.22,1.97$。第 1 步 2.64≥2.45，拒绝 D4；第 2 步 2.46≥2.36，拒绝 D3；第 3 步 2.17<2.22，保留 D1、D2。结果与表 2.4 的 StepDown 行一致。

#### 逐步上升 Dunnett

由 Dunnett and Tamhane（1992）提出。从最不显著的 t 开始，与临界值 $c_1,\ldots,c_m$ 比较；一旦某个 t 超过对应临界值，就拒绝全部剩余假设。算法：

- 第 1 步：若 $t_{(m)}<c_1$，保留 $H_{(m)}$，继续；否则拒绝全部，停止。
- 第 $i=2,\ldots,m-1$ 步：若 $t_{(m-i+1)}<c_i$，保留 $H_{(m-i+1)}$，继续；否则拒绝全部剩余，停止。
- 第 $m$ 步：若 $t_{(1)}<c_m$，保留 $H_{(1)}$；否则拒绝。

临界值由递归定义：$c_1$ 是单变量 $t$ 的 $(1-\alpha)$ 分位点；给定 $c_1,\ldots,c_{i-1}$，$c_i$ 使

$$P\left(T_{(1)}\ge c_1\ \text{或}\ \cdots\ \text{或}\ T_{(i)}\ge c_i\right)=\alpha,$$

其中 $T_{(1)}<\cdots<T_{(i)}$。平衡设计、$\nu=\infty$ 时，Dunnett and Tamhane（1992）表 2 给出 $c_1=1.96,c_2=2.22,c_3=2.36,c_4=2.45$。

情形 1：最不显著 $t_{(4)}=2.01>1.96$，立即拒绝全部。情形 2：$t_{(4)}=1.80<1.96$，保留 D1；$t_{(3)}=1.89<2.22$，保留 D2；$t_{(2)}=2.38>2.36$，拒绝 D3、D4。这与表 2.4 的 StepDown 情形 2 结果相同，但路径不同。

逐步上升与逐步下降没有一致的优劣：当大多数真实效应为正时，逐步上升往往更强；当只有少数效应为正时，逐步下降更稳。选择时要考虑预期的效应配置。

### 2.7.3 扩展 Shaffer-Royen 程序

Shaffer 方法 2 是截断闭合程序，对每个交集用 Bonferroni。扩展 Shaffer-Royen 把 Bonferroni 换成**最大检验统计量的分布**：

$$T_{\max}(I)=\max_{i\in I}t_i,$$

利用多元 $t$ 分布计算 $P(T_{\max}(I)\ge t_{\max}(I))$。当假设是逻辑上互不关联的剂量-安慰剂对比时，它退化为逐步下降 Dunnett；当对比之间有逻辑关系（例如多个亚组对比）时，它仍能利用这些约束，比 Bonferroni 更强。Royen（1989）首先把它用于全部两两比较，因此得名。

### 2.7.4 校正 p 值与同时置信区间

**单步 Dunnett**：校正 p 值

$$\tilde p_i=1-F(t_i\mid m,\nu),$$

即用 $m$ 个等相关 $t$ 的最大值分布计算。同时置信下限

$$\tilde L_i=\hat\theta_i-u_\alpha(m,\nu)s_i,\qquad s_i=s\sqrt{2/n}.$$

**逐步下降 Dunnett**：先定义 $\gamma_i$ 使

$$t_{(i)}=u_{\gamma_i}(m-i+1,\nu),$$

则校正 p 值

$$\tilde p_{(i)}=\begin{cases}\gamma_1,&i=1,\\\max(\tilde p_{(i-1)},\gamma_i),&i=2,\ldots,m.\end{cases}$$

同时置信下限用 Stefansson-Kim-Hsu 方法：

$$\tilde L_i=\begin{cases}0,&i\in R,\ R\ne I,\\\hat\theta_i-c_{r+1}s_i,&i\notin R,\\\max(0,\hat\theta_i-c_ms_i),&R=I,\end{cases}$$

其中 $r=|R|$，$c_{r+1}=u_\alpha(m-r,\nu)$。注意下标：$c_i=u_\alpha(m-i+1,\nu)$，所以 $c_{r+1}=u_\alpha(m-r,\nu)$。情形 1 中 $r=2$，用 $c_3=u_\alpha(2,\nu)=2.22$，得到 D1 下限 $-0.31$、D2 下限 $-0.07$，与表 2.5 一致。

**表 2.4：单步与逐步下降 Dunnett 的校正 p 值（印刷页 80）**

| 情形 | 程序 | D1 | D2 | D3 | D4 |
|---|---|---:|---:|---:|---:|
| 1 | 单步 Dunnett | 0.0715 | 0.0493 | 0.0242* | 0.0152* |
| 1 | 逐步下降 Dunnett | 0.0280 | 0.0280 | 0.0190* | 0.0152* |
| 2 | 单步 Dunnett | 0.1090 | 0.0909 | 0.0297 | 0.0238* |
| 2 | 逐步下降 Dunnett | 0.0535 | 0.0535 | 0.0238* | 0.0238* |
| 3 | 单步 Dunnett | 0.0523 | 0.0351 | 0.0191* | 0.0994 |
| 3 | 逐步下降 Dunnett | 0.0298 | 0.0278 | 0.0191* | 0.0329 |

**表 2.5：情形 1 的 Dunnett 同时置信下限（印刷页 80）**

| 程序 | D1 | D2 | D3 | D4 |
|---|---:|---:|---:|---:|
| 单步 Dunnett | −0.64 | −0.40 | 0.02 | 0.27 |
| 逐步下降 Dunnett | −0.31 | −0.07 | 0.00 | 0.00 |

对比表 2.3 与表 2.5：单步 Dunnett 的下限一致地比 Bonferroni 更尖锐（例如 D1 −0.64 对 −0.71，D4 0.27 对 0.20），因为它利用了相关性。逐步下降 Dunnett 在未拒绝时给出比单步更宽的下限（D1 −0.31 对 −0.64），但在拒绝时把下限设为 0；这与 Holm 的模式相同。

#### R 复算：表 2.4/2.5

`code/chapter-02.R` 用 `mvtnorm::pmvt()` 计算等相关多元 $t$ 概率，用 `uniroot()` 求临界值；`multcomp` 未安装，因此没有调用 `glht()`。实跑输出（原样粘贴）：

```text
=== Table 2.4: single-step and step-down Dunnett adjusted p-values ===

S1
             D1     D2     D3     D4
Single   0.0716 0.0494 0.0243 0.0151
StepDown 0.0281 0.0281 0.0191 0.0151

S2
             D1     D2     D3    D4
Single   0.1089 0.0908 0.0297 0.024
StepDown 0.0535 0.0535 0.0240 0.024

S3
             D1     D2     D3     D4
Single   0.0524 0.0350 0.0191 0.0995
StepDown 0.0298 0.0277 0.0191 0.0329

Dunnett critical values, nu = 380, alpha = 0.025:
u(4) = 2.4521
u(3) = 2.3584
u(2) = 2.2204
u(1) = 1.9662

=== Table 2.5: Dunnett simultaneous lower limits, Scenario 1 ===
            D1    D2   D3   D4
Single   -0.64 -0.40 0.02 0.27
StepDown -0.31 -0.07 0.00 0.00
```

与表 2.4 相比，最大绝对差约 0.0002（例如 S1 的 D1 单步 0.0716 对 0.0715）；原因是我们用打印 p 值反解 t，原书用未四舍五入的原始数据。表 2.5 逐格一致。

### 2.7.5 一般线性模型中的多重比较

Dunnett 只是参数化框架的一个特例。考虑线性模型

$$Y=X\beta+\varepsilon,\qquad \varepsilon\sim N(0,\sigma^2I),$$

其中 $Y$ 是 $n\times1$，$X$ 是 $n\times p$ 设计矩阵，$\beta$ 是 $p\times1$。最小二乘估计 $\hat\beta=(X'X)^-X'Y$，$\hat\sigma^2=\|Y-X\hat\beta\|^2/\nu$，$\nu=n-\mathrm{rank}(X)$。

设 $C$ 是 $p\times m$ 矩阵，每一列 $c_i$ 定义一个比较，$\theta_i=c_i'\beta$。检验

$$H_i:\theta_i\le0\quad\text{对}\quad K_i:\theta_i>0.$$

检验统计量

$$t_i=\frac{\hat\theta_i}{s_i},\qquad \hat\theta_i=c_i'\hat\beta,\quad s_i=\hat\sigma\sqrt{c_i'(X'X)^-c_i}.$$

在全局原假设下，$t_1,\ldots,t_m$ 服从自由度 $\nu$ 的多元 $t$ 分布，相关矩阵为

$$DC'(X'X)^-CD,\qquad D=\mathrm{diag}\left(c_i'(X'X)^-c_i\right)^{-1/2}.$$

用这个多元分布求临界值 $u_\alpha$ 或校正 p 值；同时置信下限为

$$\tilde L_i=\hat\theta_i-u_\alpha s_i.$$

Dunnett 的 $C$ 矩阵是

$$C_{(m+1)\times m}=\begin{pmatrix}-1&-1&\cdots&-1\\1&0&\cdots&0\\0&1&\cdots&0\\\vdots&\vdots&&\vdots\\0&0&\cdots&1\end{pmatrix},$$

每一列 $c_i'=(-1,0,\ldots,1,\ldots,0)$ 给出 $\theta_i=\mu_i-\mu_0$。这个框架还包括 Tukey 全部两两比较、Williams/Marcus 趋势检验（第 3 章）等。`multcomp` 包（Bretz、Hothorn and Westfall, 2010）实现了这套框架，并扩展到广义线性模型、混合模型、生存模型。

---

## 2.8 基于重抽样的多重检验程序

重抽样包括 bootstrap、permutation 与参数模拟。它比参数化方法少一些分布假定，能利用数据的离散性与相关结构，通常更强；但 bootstrap 是近似的，计算量大，且需要仔细建模。permutation 在小样本下也可以精确，是例外。

### 2.8.1 闭合重抽样程序

闭合原则同样适用于重抽样。对每个交集 $H_I$，选一个检验统计量；最常用的是最大统计量

$$t_{\max}(I)=\max_{i\in I}t_i.$$

若满足**子集枢轴性**（subset pivotality, Westfall and Young, 1993）：对每个 $I$，$T_{\max}(I)$ 在 $H_I$ 下的分布与在全局原假设 $H_N$ 下的分布相同，则只需在全局原假设下重抽样一次，就能近似所有交集。加上「无逻辑约束」的假定，闭合程序可以写成逐步下降形式：

- 第 1 步：若 $P(\max(T_1,\ldots,T_m)\ge t_{(1)})\le\alpha$，拒绝 $H_{(1)}$，继续；否则保留全部，停止。
- 第 $i=2,\ldots,m-1$ 步：若 $P(\max(T_i,\ldots,T_m)\ge t_{(i)})\le\alpha$，拒绝 $H_{(i)}$，继续；否则保留 $H_{(i)},\ldots,H_{(m)}$，停止。
- 第 $m$ 步：若 $P(T_m\ge t_{(m)})\le\alpha$，拒绝 $H_{(m)}$；否则保留。

这些概率都在全局原假设下计算。若概率能直接算，就不需要重抽样；不能直接算时，用 bootstrap/permutation 估计。若存在逻辑约束，逐步程序仍可用，但它只是闭合程序的保守近似；要利用约束，需要检查与约束相容的交集，计算量回到 $2^m$。

### 2.8.2 参数化与非参数化重抽样

**参数化重抽样**：在 ANOVA 模型、误差正态的假定下，生成

$$y_{ij}^*=0+\varepsilon_{ij}^*,\qquad \varepsilon_{ij}^*\sim N(0,s^2),$$

计算

$$T_i^*=\frac{\bar y_i^*-\bar y_0^*}{s^*\sqrt{2/n}},$$

重复 $B$ 次（例如 $B=100{,}000$）。第 $i$ 步的概率用「$B$ 个样本中 $\max(T_i^*,\ldots,T_m^*)\ge t_{(i)}$ 的比例」近似。由于 $T_i$ 的分布不含 $\sigma^2$，用任何方差都可以；用 $s^2$ 是为了与 bootstrap 衔接。

**非参数 bootstrap**：不假定正态，只假定位置平移模型。从样本残差

$$e_{ij}=y_{ij}-\bar y_i$$

中有放回抽取 $\varepsilon_{ij}^*$，其余步骤相同。因为 $\hat F$ 只是 $F$ 的估计，bootstrap p 值是近似的；样本量越大通常越接近，但不是自动成立，需要用模拟研究评估近似程度。

表 2.6（印刷页 87）给出 $B=5{,}000{,}000$ 的 bootstrap 逐步下降 Dunnett 校正 p 值：

**表 2.6：Bootstrap 逐步下降 Dunnett 的校正 p 值**

| 情形 | D1 | D2 | D3 | D4 |
|---|---:|---:|---:|---:|
| 1 | 0.0279 | 0.0279 | 0.0189* | 0.0151* |
| 2 | 0.0534 | 0.0534 | 0.0238* | 0.0238* |
| 3 | 0.0299 | 0.0278 | 0.0191* | 0.0330 |

与表 2.4 的逐步下降 Dunnett 相比，差别很小（例如情形 1 的 D1 0.0279 对 0.0280）。这说明在正态、平衡设计下，bootstrap 与参数化方法几乎等价；bootstrap 的优势在多终点、稀疏不良事件等情形才明显。

**Bootstrap 同时置信区间**：把 Dunnett 临界值 $u_\alpha$ 换成 $u_\alpha(F)$，用 bootstrap 估计 $\hat u_\alpha(\hat F)$。原书用 $B=1{,}000{,}000$ 算得情形 1 的临界值 2.45，与 Dunnett 的 $u_{0.025}(4,380)=2.45$ 相同，置信区间与表 2.5 相同。注意 bootstrap 临界值有双重近似：模拟误差（增大 $B$）与 $\hat F$ 近似 $F$ 的误差（增大 $n$）。

### 2.8.3 多元线性模型的逐步下降重抽样

考虑多元回归

$$Y=X\beta+\varepsilon,$$

其中 $Y$ 是 $n\times v$，$X$ 是 $n\times b$ 满秩设计矩阵，$\beta$ 是 $b\times v$，$\varepsilon$ 的行独立同分布。这个模型覆盖 ANOVA、协方差分析，也覆盖 $v\gg n$ 的基因表达数据。

对每个假设 $H_i:\theta_i=c_i'\beta d_i\le0$，用

$$T_i=\frac{\hat\theta_i}{s_i},\qquad \hat\theta_i=c_i'\hat\beta d_i,$$

其中 $s_i$ 由残差协方差矩阵估计。当 $H_i$ 为真时，$T_i$ 的分布不依赖其他 $\beta$，子集枢轴性成立。Bootstrap 算法：

1. 从样本残差矩阵 $e=Y-X\hat\beta$ 的行中有放回抽取 $\varepsilon_i^*$，构造 $Y^*=X\hat\beta+\varepsilon^*$（在 $H_I$ 下，检验统计量不依赖 $\beta$，所以也可以只用 $\varepsilon^*$；原书算法用 $X\hat\beta$ 以保持数据结构）。
2. 计算 $\hat\beta^*=(X'X)^{-1}X'Y^*$、$S^*$、$T_i^*$。
3. 重复 $B$ 次；$p_I$ 是 $B$ 个样本中 $\max_{i\in I}T_i^*\ge\max_{i\in I}t_i$ 的比例。

表 2.7（印刷页 91）是 Westfall 等（1999）的 II 期试验，四个终点 Y1–Y4（Y4 反向计分）。Holm 与 bootstrap 的校正 p 值：

**表 2.7：四个终点的 Holm 与 bootstrap 校正 p 值**

| 终点 | 原始 p | Holm | Bootstrap |
|---|---:|---:|---:|
| Y1 | 0.0060 | 0.0242* | 0.0186* |
| Y2 | 0.0071 | 0.0242* | 0.0186* |
| Y3 | 0.0993 | 0.0993 | 0.0988 |
| Y4 | 0.0095 | 0.0242* | 0.0186* |

Holm 与 bootstrap 都拒绝 Y1、Y2、Y4；bootstrap 的校正 p 值更小，因为它利用了终点之间的相关性。这里 bootstrap 的优势明显，与 Dunnett 例子中「几乎无差别」不同。

### 2.8.4 基于置换的程序

置换程序适合多元两样本数据（多终点、不良事件）。它不要求位置平移模型，只要求原假设下**可交换性**：

$$H_i:\ (Y_1^{\{i\}},Y_2^{\{i\}})\text{ 的分布是可交换的}.$$

直观上，若治疗对第 $i$ 个变量没有影响，把两组的第 $i$ 个变量标签互换，分布不变。对多个变量，还需要一个「可交换性对并集封闭」的假定：若 $I$ 与 $J$ 各自可交换，则 $I\cup J$ 也可交换。这个假定比多元位置平移模型宽松，且不需要独立性。

检验统计量 $t_i$ 可取任意「越大越不支持可交换」的量，常用 p 值本身。对每个交集 $H_I$，用 $t_{\max}(I)=\max_{i\in I}t_i$；精确置换 p 值是全部 $(2n)!$ 个置换中满足 $\max_{i\in I}T_i^*\ge\max_{i\in I}t_i$ 的比例。实际无法枚举时，随机抽 $B$ 个置换，得到近似 p 值；当 $B$ 足够大时，精度可以任意高。置换程序是**精确的**（相对于置换分布），不像 bootstrap 那样有 $\hat F$ 近似误差。

表 2.8（印刷页 93）是 80 对 80 患者、28 个二值不良事件的数据。五个最显著事件的原始 p、Holm、置换校正 p：

**表 2.8：五个不良事件的 Holm 与置换校正 p 值**

| 不良事件 | 原始 p | Holm | 置换 |
|---|---:|---:|---:|
| AE1 | 0.0008 | 0.0210* | 0.0021* |
| AE8 | 0.0293 | 0.7912 | 0.1340 |
| AE6 | 0.0601 | 1.0000 | 0.2615 |
| AE5 | 0.2213 | 1.0000 | 0.6279 |
| AE10 | 0.2484 | 1.0000 | 0.9276 |

置换校正 p 值远小于 Holm，原因是它利用了二值数据的**离散性**与**稀疏性**：若某个变量的置换分布没有大的检验统计量取值，它在 maxT 中实际上被排除，等价于减少了有效比较数（Westfall and Wolfinger, 1997）。这不是「放宽标准」，而是更精确地刻画了离散数据的真实分布。

表 2.8 的 Holm 列可由原始 p 值直接复算；bootstrap/置换列需要患者级数据，本教程没有原始数据，因此没有复算。R 输出中给出 Holm 列的复算结果：

```text
=== Table 2.7: Holm adjusted p-values (m = 4) ===
    Y1     Y2     Y3     Y4 
0.0240 0.0240 0.0993 0.0240 
Book Holm column: 0.0242 0.0242 0.0993 0.0242

=== Table 2.8: Holm adjusted p-values (m = 28) ===
   AE1    AE8    AE6    AE5   AE10 
0.0224 0.7911 1.0000 1.0000 1.0000 
Book Holm column: 0.0210 0.7912 1.0000 1.0000 1.0000
```

差异来自原始 p 值的四舍五入：表 2.7 的 0.0060 若实际是 0.00605，乘 4 得 0.0242；表 2.8 的 0.0008 若实际是 0.00075，乘 28 得 0.0210。方法与结论一致。

---

## 2.9 软件实现

### 2.9.1 SAS

- `PROC MULTTEST`：Bonferroni、Holm、Hochberg、Hommel 的校正 p 值；重抽样程序与同时置信区间。
- `PROC GLM` / `PROC MIXED`：线性模型、混合模型中的 Bonferroni 与单步 Dunnett 校正 p 值/同时置信区间，可校正协变量。
- `PROC GLIMMIX`：覆盖前两者，支持扩展 Shaffer-Royen 等；无法精确计算时用模拟（控制变量方差缩减），可把模拟规模设到数百万乃至数十亿以减小 Monte Carlo 误差。

原书程序 2.1–2.5（可从本书网站下载）分别对应表 2.2、2.3、2.4、2.5 与 2.8 的重抽样分析。本教程不抄 SAS 代码；需要时按原书网站提供的程序运行。

### 2.9.2 R

原书用 `multcomp` 包演示 `glht()`：

```r
library(multcomp)
data.aov <- aov(resp ~ dose, data = data)
data.mc <- glht(data.aov, linfct = mcp(dose = "Dunnett"),
                alternative = "less")
summary(data.mc)
confint(data.mc, level = 0.975)
summary(data.mc, test = adjusted(type = "free"))
```

`mcp(dose = "Dunnett")` 指定 Dunnett 对比；`alternative = "less"` 的方向取决于对比参数化（原书输出用 `1 - 0 <= 0` 的写法，估计值为正、p 值为上尾，读代码时要核对对比方向，不能只看字面）。`type = "free"` 给出自由组合下的逐步下降 Dunnett；`type = "Westfall"` 给出截断闭合程序。`p.adjust()` 支持 Bonferroni、Holm、Hochberg、Hommel；fallback 与固定序列需要自己写或调用专门包。

**本机环境**：R 4.6.0，`mvtnorm` 已装，`multcomp` **未装**。因此本讲的表 2.4/2.5 是用 `mvtnorm::pmvt()` 手写复算的，不是 `glht()` 的输出；表 2.2 用 `p.adjust()` 与自写函数复算。没有伪造 `multcomp` 输出。若要在本机复现原书的 `glht()` 结果，需要先安装 `multcomp`（依赖 `mvtnorm`、`survival`、`TH.data`、`sandwich`），安装后再运行上面的代码。

---

## 案例

### 案例 2.1　三种情形下选程序

某确证性剂量探索试验有四个剂量与安慰剂，主要终点为连续型，分析计划要求强控制 FWER，α=0.025（单侧）。统计师根据 II 期数据预计三种可能的剂量-反应：

- **情形 1**：四个剂量都有效，单调递增。此时固定序列或 fallback 最强；若采用固定序列，按 D4→D3→D2→D1 顺序，四个都拒绝。
- **情形 2**：只有 D3、D4 有效。固定序列仍能连续拒绝 D4、D3；Holm 一个都不拒绝；Hommel 只拒绝 D4。若试验的主要目标是证明「至少一个高剂量有效」，固定序列最合适；若目标是「每个剂量分别作声称」，则要接受 Holm 的保守。
- **情形 3**：D1–D3 有效，D4 因耐受性无效（伞形）。固定序列从 D4 开始会全军覆没；fallback 在 D4 失败后继续，拒绝 D1–D3；Holm 只拒绝 D3；Hommel 拒绝 D2、D3。此时 fallback 最稳。

**决策规则**：若剂量-反应单调性是可靠的先验，固定序列的把握度最高；若单调性不确定，fallback 更稳健；若完全不希望指定顺序，用 Holm/Hommel/Hochberg，但接受保守性。这个案例说明，程序选择不是纯统计问题，而是「先验结构 + 研究目标 + 监管可解释性」的共同结果。

### 案例 2.2　为什么 Holm 的下限是 0

某试验有两个主要终点，Holm 程序拒绝了其中一个（校正 p=0.018），保留了另一个（校正 p=0.040）。表 2.3 的 Holm 行显示：被拒绝的终点同时置信下限为 0，被保留的终点下限为负。临床团队问：「既然已经显著，为什么下限不是正数？」

原因是同时置信区间要覆盖**所有**参数，而 Holm 的拒绝规则是数据依赖的：被拒绝的假设用的是「$\theta_i>0$」这个决策，而不是一个固定的边际水平。为了保证同时覆盖率，已拒绝假设的下限只能设为 0（除非全部拒绝）。这牺牲了「效应可能有多大」的信息，但换来了与检验程序严格相容的同时覆盖。若临床团队更关心效应量下界，可以在试验开始前选择单步 Bonferroni 或单步 Dunnett 的区间；它们的下限更正，但拒绝的假设更少。这是「多拒绝」与「多信息」之间的取舍。

---

## 练习

<div class="exercise">
<div class="ex-num">练习 2.1　CWER 与 FWER</div>
<p>设 $m=3$，三个检验相互独立，每个都在 $\alpha=0.05$ 下做。求 CWER 与 FWER。若研究者说「每个检验的 I 类错误率都是 0.05，所以整体错误率也是 0.05」，错在哪里？</p>
<details><summary>展开答案</summary>
<div><p>CWER 是单个检验的错误率，等于 0.05。FWER 是至少一个假阳性的概率：$1-(1-0.05)^3=1-0.95^3=0.142625$。研究者的错误在于把「逐次错误率」当成「家族错误率」；FWER 随 $m$ 增大迅速膨胀。若要保持 FWER=0.05，Bonferroni 把每个检验的门槛降到 $0.05/3\approx0.0167$。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 2.2　弱控制与强控制</div>
<p>给出一个程序，它在全局原假设下控制 FWER，但在部分假设为假时不控制。说明为什么监管要求强控制。</p>
<details><summary>展开答案</summary>
<div><p>例子：先做全局 F 检验，只有全局显著才逐对做未调整的 $t$ 检验（加保护的 LSD）。当所有均值相等时，全局 F 检验以 $\alpha$ 概率触发，触发后逐对检验仍可能假阳性，但整体 FWER 可能被全局检验挡住；当部分均值不等时，全局检验几乎必然显著，逐对未调整检验的 FWER 会随比较数膨胀。强控制要求对任意真假设配置都受控，因为确证性试验通常有一部分假设为假、一部分为真，监管要保护的是「对真假设的错误拒绝」，不能只在全无效时受控。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 2.3　gFWER 与 FDR</div>
<p>判断正误并说明理由：(a) 控制 FWER 一定控制 FDR；(b) 控制 FDR 一定控制 FWER；(c) gFWER(2) 比 FWER 宽松；(d) FDR 适合确证性试验。</p>
<details><summary>展开答案</summary>
<div><p>(a) 对。FWER 控制意味着 $P(\text{至少一个假阳性})\le\alpha$，所以 $E(\mathrm{FDP})\le\alpha$。(b) 错。FDR 是平均错误比例，允许个别假阳性；反例：大量拒绝中混入少量假阳性，FDR 很小但 FWER 接近 1。(c) 对。gFWER(2) 允许至多 2 个错误结论，FWER 是 $k=1$ 的特例。(d) 错。FDR/FDP 不保护「任一真假设被错误拒绝」的概率，且可被设计操纵；确证性试验要求强控制 FWER。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 2.4　UI 还是 IU</div>
<p>把下列问题分类为 UI 或 IU，并写出全局原假设：(a) 两个剂量中至少一个优于安慰剂；(b) 两个共同主要终点都必须显著；(c) 三个终点中至少两个显著。</p>
<details><summary>展开答案</summary>
<div><p>(a) UI：$H_0=H_1\cap H_2$，备择 $K_1\cup K_2$；需要多重性调整。(b) IU：$H_0=H_1\cup H_2$，备择 $K_1\cap K_2$；不需调整，但每个检验不得超过 $\alpha$。(c) 既不是简单 UI 也不是简单 IU，是「至少 $k$ 个」的组合问题；全局原假设是「至多一个显著」，需要用闭合/划分或专门的多重性程序。它提醒我们：UI/IU 是两种基本结构，实际问题可以是它们的组合。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 2.5　闭合原则手算</div>
<p>设 $m=3$，原始 p 值 $p_1=0.02,p_2=0.03,p_3=0.04$，$\alpha=0.05$。用 Bonferroni 局部检验计算七个交集的 p 值，判断哪些元素假设被闭合程序拒绝；再用 Holm 程序验证结论。</p>
<details><summary>展开答案</summary>
<div><p>局部 Bonferroni p：$p_{1}=0.02,p_{2}=0.03,p_{3}=0.04$；$p_{12}=2\min(.02,.03)=.04$，$p_{13}=.04$，$p_{23}=.06$；$p_{123}=3\min(.02,.03,.04)=.06$。拒绝的交集：$H_1,H_2,H_3,H_{12},H_{13}$（p≤.05）；$H_{23},H_{123}$ 保留。元素 $H_1$ 需要 $H_1,H_{12},H_{13},H_{123}$ 都拒绝，但 $H_{123}$ 保留，所以不拒绝；$H_2$ 需要 $H_2,H_{12},H_{23},H_{123}$，不拒绝；$H_3$ 需要 $H_3,H_{13},H_{23},H_{123}$，不拒绝。闭合程序一个都不拒绝。Holm：有序 .02,.03,.04；第 1 步 .02≤.05/3=.0167？不，保留全部。结论一致。注意：三个原始 p 都小于 .05，但闭合/Holm 一个都不拒绝——这正是多重性调整的保守性。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 2.6　Holm 与 Hochberg</div>
<p>设 $m=4$，原始 p 值 $0.005,0.01,0.03,0.04$，$\alpha=0.05$。分别用 Holm 与 Hochberg 判断拒绝集，并解释为什么 Hochberg 可能拒绝更多。</p>
<details><summary>展开答案</summary>
<div><p>Holm：有序 .005,.01,.03,.04；门槛 .0125,.0167,.025,.05。第 1 步 .005≤.0125 拒绝；第 2 步 .01≤.0167 拒绝；第 3 步 .03>.025 停止，保留后两个。拒绝前两个。Hochberg：从最大开始；.04≤.05？是，但 Hochberg 第 1 步是若 $p_{(4)}>\alpha$ 才保留，否则拒绝全部。这里 .04≤.05，所以拒绝全部四个。Hochberg 是逐步上升，利用「最大 p 值不超过 α 就全拒绝」的 Simes 逻辑；Holm 是逐步下降，第三步就被 .03 挡住。Hochberg 更强，但需要 Simes 的控制条件（正相关等）。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 2.7　固定序列与 fallback</div>
<p>用表 2.1 情形 3 的数据，按顺序 D4→D3→D2→D1、α=0.025，写出固定序列与 fallback 的每一步门槛和结论。解释为什么两者结论差这么多。</p>
<details><summary>展开答案</summary>
<div><p>固定序列：D4 p=.0329>.025，第一步失败，停止，一个都不拒绝。Fallback：D4 在 .00625 下失败；D3 在 .00625 下 .0055≤.00625，拒绝；D2 在 .0125 下 .0105≤.0125，拒绝；D1 在 .01875 下 .0162≤.01875，拒绝。所以 fallback 拒绝 D1–D3。差别在于 fallback 失败后不停止，下一步回到该假设自己的 $\alpha/4$ 门槛；固定序列要求前面全部成功。情形 3 的 D4 是「坏」的第一个，固定序列被它挡住，fallback 绕过它。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 2.8　Dunnett 与 Bonferroni</div>
<p>情形 1 中 $m=4$，$\nu=380$，Dunnett 临界值约 2.45，Bonferroni 临界值约 2.53。已知 $t_3=2.46$，$t_4=2.64$。分别判断两种程序拒绝哪些剂量，并解释为什么 Dunnett 更powerful。</p>
<details><summary>展开答案</summary>
<div><p>Bonferroni：只有 $t_4=2.64>2.53$，拒绝 D4。Dunnett：$t_3=2.46>2.45$、$t_4>2.45$，拒绝 D3、D4。Dunnett 利用了四个 t 统计量共享安慰剂组与合并方差的相关性（平衡设计下相关系数 0.5），所以最大统计量的分位点比 Bonferroni 的独立上界低；代价是需要多元正态/ $t$ 假定与等相关结构。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 2.9　同时置信区间</div>
<p>表 2.3 中 Holm 对 D3、D4 的下限都是 0，而 Bonferroni 对 D4 的下限是 0.20。哪个区间「更好」？为什么不能简单地说 Holm 的区间更差？</p>
<details><summary>展开答案</summary>
<div><p>若关心 D4 的效应量下界，Bonferroni 的 0.20 更有信息量；但 Bonferroni 只拒绝了 D4，Holm 拒绝了 D3、D4。Holm 的 0 是同时置信区间与逐步拒绝规则相容的代价：已拒绝假设的下限被设为 0，以保证同时覆盖率。两者回答的问题不同：Bonferroni 用更少的拒绝换取更锐利的下限；Holm 用更多的拒绝换取较弱的区间信息。不能脱离研究目标说哪个「更好」。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 2.10　重抽样</div>
<p>解释子集枢轴性在逐步下降重抽样中的作用。为什么 permutation 可以是精确的，而 bootstrap 通常是近似的？表 2.8 中置换校正 p 值远小于 Holm，是否说明置换程序「更宽松」？</p>
<details><summary>展开答案</summary>
<div><p>子集枢轴性保证：对任意交集 $H_I$，$T_{\max}(I)$ 在 $H_I$ 下的分布与在全局原假设下相同，因此只需在全局原假设下重抽样一次，就能估计所有交集的 p 值，逐步下降捷径成立。Permutation 在「原假设下可交换」的分布内枚举/抽样，参考分布是精确的（相对于置换分布）；bootstrap 用 $\hat F$ 近似真实 $F$，有估计误差，所以通常是近似的。表 2.8 中置换 p 值更小，不是放宽标准，而是利用了二值数据的离散性与稀疏性：maxT 的置换分布更贴近真实，Holm 的连续近似在此过度保守。</p></div>
</details>
</div>

## 英汉术语

| 中文 | English | 说明 |
|---|---|---|
| 单次比较错误率 | comparisonwise error rate (CWER) | 单个检验的 I 类错误率 |
| 族错误率 | familywise error rate (FWER) | 家族中至少一个假阳性的概率 |
| 弱控制 | weak control | 只在全无效时控制 FWER |
| 强控制 | strong control | 对任意真假设配置控制 FWER |
| 广义族错误率 | generalized FWER (gFWER) | 允许至多 $k$ 个错误结论 |
| 错误发现率 | false discovery rate (FDR) | FDP 的期望 |
| 错误发现比例 | false discovery proportion (FDP) | 拒绝集中假阳性的比例 |
| 析取把握度 | disjunctive power | 至少拒绝一个假原假设的概率 |
| 合取把握度 | conjunctive power | 拒绝全部假原假设的概率 |
| 并交检验 | union-intersection test (UI) | 交集原假设、并集备择 |
| 交并检验 | intersection-union test (IU) | 并集原假设、交集备择 |
| 闭合原则 | closure principle | 所有包含 $H_i$ 的交集被拒绝才拒绝 $H_i$ |
| 闭合族 | closed family | 所有非空交集的集合 |
| 局部检验 | local test | 检验交集假设的 $\alpha$ 水平检验 |
| 单调性 | monotonicity | 拒绝大 p 值必拒绝小 p 值 |
| 和谐性 | consonance | 拒绝交集必拒绝某个元素假设 |
| $\alpha$ 穷竭 | $\alpha$-exhaustive | 每个交集检验的规模恰为 $\alpha$ |
| 划分原则 | partitioning principle | 把参数空间划分为互斥假设 |
| 校正 p 值 | adjusted p-value | 拒绝该假设的最小显著性水平 |
| 同时置信区间 | simultaneous confidence interval | 所有参数同时覆盖的概率≥$1-\alpha$ |
| 单步程序 | single-step procedure | 各假设决定互不依赖 |
| 逐步下降 | step-down | 从最小 p 值开始，遇保留即停 |
| 逐步上升 | step-up | 从最大 p 值开始，遇拒绝即拒绝其余 |
| Bonferroni 程序 | Bonferroni procedure | $p_i\le\alpha/m$ |
| Holm 程序 | Holm procedure | 逐步下降 Bonferroni |
| Shaffer 程序 | Shaffer procedure | 利用逻辑依赖的 Holm 变体 |
| 固定序列 | fixed-sequence | 预先指定顺序，前一个成功才继续 |
| 回退程序 | fallback procedure | 失败后仍继续的固定序列变体 |
| 反向固定序列 | reverse fixed-sequence | 从第一个假设开始，失败才继续 |
| Simes 检验 | Simes test | 全局检验，$p_{(i)}\le i\alpha/m$ |
| Hommel 程序 | Hommel procedure | 基于 Simes 的闭合程序 |
| Hochberg 程序 | Hochberg procedure | 基于 Simes 的逐步上升程序 |
| Dunnett 程序 | Dunnett procedure | 多剂量-对照的参数化程序 |
| 子集枢轴性 | subset pivotality | 交集下 maxT 分布与全局原假设相同 |
| 自助法 | bootstrap | 有放回重抽样，近似 |
| 置换检验 | permutation test | 标签置换，可精确 |
| maxT | maximum test statistic | 闭合重抽样的最大统计量 |

## 易错点

1. **把 CWER 当 FWER**。每个检验 0.05，不等于整体 0.05；独立时 $1-0.95^m$ 会迅速膨胀。
2. **把弱控制当强控制**。全局原假设下受控，不代表部分假设为假时受控；确证性试验要强控制。
3. **把 FDR 当 FWER**。FDR 是平均错误比例，允许个别假阳性；不能用于确证性声称。
4. **UI/IU 反了**。UI 是交集原假设、并集备择（至少一个有效）；IU 是并集原假设、交集备择（全部有效）。
5. **闭合程序只看全局检验**。拒绝 $H_i$ 需要所有包含它的交集都被拒绝，不只是全局 $H_I$。
6. **Holm 与 Hochberg 方向反了**。Holm 从最小 p 开始、逐步下降；Hochberg 从最大 p 开始、逐步上升。
7. **固定序列按数据排序**。固定序列的顺序必须预先指定；数据出来后再排序会破坏 FWER。
8. **fallback 失败后停止**。fallback 的特点就是失败后继续；下一步门槛回到该假设自己的 $\alpha w_i$。
9. **把原始 p 与校正 p 混用**。表 2.2 是校正 p；与 $\alpha$ 比较前要确认列名。
10. **Dunnett 当 Bonferroni**。Dunnett 的临界值来自多元 $t$ 分布，依赖等相关结构；不能把它当成「更宽松的 Bonferroni」随意用于任何设计。
11. **逐步程序的置信区间按单步解释**。已拒绝假设的下限常被设为 0；这是同时覆盖的代价，不是效应量为 0。
12. **bootstrap 与 permutation 混为一谈**。bootstrap 用 $\hat F$ 近似，通常近似；permutation 在可交换性下精确。
13. **表 2.8 的「更小 p 值」当成放宽标准**。置换程序利用离散性/稀疏性，参考分布更精确；不是降低 $\alpha$。
14. **忽略标准误的舍入**。表 2.1 的 SE 印为 1.44，精确值约 1.445；直接用 1.44 会让置信下限差 0.01。

## 原书问题记录

| 位置 | 问题 | 性质 | 本讲处理 |
|---|---|---|---|
| 印刷页 43 | 说闭合算法约需「$2^m$ 次」单项检验 | 量级表述 | 严格说是 $2^m-1$ 个非空交集；$m$ 较大时同阶，不影响结论 |
| 印刷页 51 | 表 2.1 的标准误印为 1.44/1.45 | 四舍五入 | 由 $t$ 与 p 反推，情形 1 精确 SE≈1.445；本讲 R 用 1.445 复现表 2.3/2.5 |
| 印刷页 68 | Hochberg 校正 p 值递归式印成 $(m-i+1)p_{(i+1)}$ | 应为 $p_{(i)}$ | 若按印式，所有校正 p 值会等于最大 p 值，与表 2.2 矛盾；本讲用 $\min(\tilde p_{(i+1)},(m-i+1)p_{(i)})$ |
| 印刷页 76 | 说 $t_i$ 在 $H_i$ 下服从自由度 $2(n-1)$ 的 $t$ 分布，后文 Dunnett 却用 $\nu=(m+1)(n-1)$ | 自由度口径不一致 | 表 2.1 的 $t$ 与 p 对应合并方差 df=380；本讲按 $\nu=(m+1)(n-1)$ 叙述，并注明原书 2.53 的 Bonferroni 临界值来自两样本 df=152 |
| 印刷页 69 | Hommel 算法第 $m$ 步「否则拒绝它」中的「它」指 $H_{(1)}$，不是全部剩余 | 表述歧义 | 本讲明确写成「否则拒绝 $H_{(1)}$」，并用情形 2 走了一遍 |
| 印刷页 80 | 逐步下降 Dunnett 置信下限写 $c_{r+1}$，而 $c_i=u_\alpha(m-i+1,\nu)$ | 记号易混 | 本讲明确 $c_{r+1}=u_\alpha(m-r,\nu)$；情形 1 的 $r=2$ 用 $u_\alpha(2,\nu)=2.22$ |
| 印刷页 93 | 表 2.8 标题说「two-sided raw p-values」，正文说「Fisher exact upper tailed p-values」 | 单/双侧不一致 | 正文与表标题冲突；本讲按正文的「上尾」理解，并保留原表数字 |
| 印刷页 95 | `alternative = "less"` 与「证明 HDL 升高」的字面方向相反 | 接口/参数化歧义 | 原书对比写作 `1 - 0 <= 0`，估计值为正、p 值为上尾；读代码时要核对对比方向，不能只看 `less` |

这些记录不是要否定原书。多数是表述、舍入或记号问题；表 2.8 的单/双侧不一致需要读者引用时注明；Hochberg 递归式与 Dunnett 自由度是会影响复算的实质性笔误；`alternative = "less"` 是软件接口的方向问题，原书输出本身与表 2.4 一致。

## 复习清单

- [ ] 我能写出 CWER、弱 FWER、强 FWER 的定义，并各举一个例子。
- [ ] 我能解释为什么强控制要求对任意真假设配置都成立。
- [ ] 我能写出 gFWER、FDP、FDR 的定义，并说明 FWER 与 FDR 的蕴含关系。
- [ ] 我能判断一个研究应该用析取把握度还是合取把握度。
- [ ] 我能把「至少一个有效」「全部有效」「至少 $k$ 个有效」翻译成 UI/IU/组合结构。
- [ ] 我能用 $m=2$ 的例子从闭合原则推出 Holm。
- [ ] 我能写出闭合程序的一般拒绝规则与校正 p 值公式。
- [ ] 我能解释单调性、和谐性、$\alpha$ 穷竭，并各举一个例子。
- [ ] 我能说明划分原则与闭合原则的差别。
- [ ] 我能手算 Bonferroni、Holm、固定序列、fallback 的校正 p 值。
- [ ] 我能解释 Shaffer 的 $k_i$ 为什么在成对比较中比 Holm 的除数小。
- [ ] 我能说明固定序列与 fallback 的关键差别，并用情形 3 演示。
- [ ] 我能写出 Simes 全局检验的拒绝规则，并说明它为什么不能直接用于单个假设。
- [ ] 我能复述 Hommel 与 Hochberg 的算法，并说明两者与 Holm 的强弱关系。
- [ ] 我能解释 Dunnett 临界值为什么小于 Bonferroni，以及自由度 $\nu=(m+1)(n-1)$ 的来源。
- [ ] 我能区分单步、逐步下降、逐步上升 Dunnett。
- [ ] 我能写出一般线性模型中 $C$ 矩阵、$t_i$ 与多元 $t$ 相关矩阵。
- [ ] 我能解释 maxT、子集枢轴性与逐步下降重抽样。
- [ ] 我能说明 bootstrap 与 permutation 的精确性差异。
- [ ] 我能解释表 2.8 中置换 p 值为什么远小于 Holm。
- [ ] 我能读懂表 2.2，并说明同一数据下六种程序的拒绝集为什么不同。
- [ ] 我能读懂表 2.3，并解释为什么已拒绝假设的 Holm 下限是 0。
- [ ] 我能复述本章的 R 复算范围：哪些表逐格复现，哪些需要原始数据。
- [ ] 我能用一句话回答：选择多重检验程序时，最重要的三个问题是什么？（误差率、假设结构、程序的可解释性与把握度）

> **下一讲**：[第 3 章　剂量-反应问题中的多重检验](03-dose-response.html) —— 本章给了通用程序；下一讲把镜头对准剂量探索：趋势检验、对比检验、MCP-Mod，以及如何从多重检验走向剂量-反应建模。
