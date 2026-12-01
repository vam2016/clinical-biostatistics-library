# 第 11 章　自适应设计中的多重检验

> 前两部分只回答一个问题：**一个**原假设，在期中反复看数据、甚至改设计，怎样仍然把 I 类错误压在 $\alpha$ 以内。真实的确证性试验很少这么单纯：三臂剂量试验要和安慰剂做三个比较，富集设计要同时看全人群与亚群，多个终点各有各的假设。一旦有多个原假设，「每个都按 $\alpha$ 检验」就会让**至少错一个**的概率远超 $\alpha$；如果还想在期中根据数据**挑选**假设或**移除**假设，问题再叠一层。
>
> 本章的主线只有一句话：**用闭合原则把多重性拆成若干个交集假设，每个交集假设各用一个水平 $\alpha$ 的自适应组合检验。** 闭合原则负责「族」的水平；组合检验负责「期中改设计」的水平；两者嵌套，就得到**自适应闭合检验**（adaptive closed test）。它的关键好处是：第二阶段不需要任何校正后的 p 值，而且允许在期中选臂、合并人群或去掉已经没有意义的假设。
>
> **页码说明**：据 EPUB 目录，第 11 章起于印刷页 327；下一章（第 12 章）起于印刷页 335。目录未给章末页，未用 PDF 复核；本书只有 EPUB，不做「PDF 页 = 印刷页 + 23」的换算。
>
> **阅读建议**：11.2 的闭合原则是本章的地基，务必先手算一遍 $G=3$ 的七个交集；11.3 的 (11.1) 是全章的技术核心，读不懂时先看「移除 $H_0^1$ 后交集检验改用谁的 p 值」这个具体例子；模拟部分不是原书内容，只用来说明「不校正会膨胀多少、校正后效能损失多少」。

## 学习目标

学完这一讲，你应该能：

1. 列出表 11.1 的三类多重性来源，并说出每一类对应的控制技术；
2. 写出 FWER 强控制的定义，区分它与「弱控制」（只在全局原假设下控制）；
3. 写出闭合假设系统、局部水平 $\alpha$ 检验与闭合检验的四步操作定义；
4. 用「所有真假设的交集」解释闭合原则为什么强控制 FWER；
5. 说明局部 Bonferroni 检验下闭合检验恰好等于 Holm 逐步下降程序；
6. 对 $G=3$、$p=(0.004,0.018,0.300)$ 手算七个交集 p 值与三个元素假设的决策；
7. 写出 $G=2$ 自适应闭合检验的拒绝条件（组合函数形式与条件错误函数形式）；
8. 说明期中边界 $\alpha_1,\alpha_0$ 如何把拒绝规则简化成 $A(p_1)=1$ 或 $A(p_1)=0$；
9. 解释为什么全局交集在期中被拒绝后，整个试验不会因无效而停止；
10. 说明「被移除假设」的交集检验为什么可以用剩余假设的检验替代；
11. 写出 (11.1)，并说明只剩一个未移除假设时它如何化简；
12. 复算例 2.1–2.4 的 $p_{\mathcal J,k}$、组合统计量与决策；
13. 复算案例 11.1 的四条组合检验，并解释为什么「全局交集最紧」；
14. 解释模拟中 naive 的 FWER 0.0644 与自适应闭合 0.0239 的差别；
15. 说明自适应闭合检验相对 Holm/Bonferroni 的效能来源与代价。

## 先修检查

本章把第 6 章的组合检验、第 7 章的条件错误函数与多重检验的闭合原则拼在一起。下面几项不熟，读起来会卡。

| 概念 | 在哪讲过 | 一句话回顾 |
|---|---|---|
| 单侧 p 值 | 第 1 章 1.1 节 | 把「拒绝方向」钉死后，$p$ 越小证据越强；本章全部按单侧讲 |
| 组合检验 | 第 6 章 6.2 节 | 期中 $p_1\le\alpha_1$ 拒绝；$\alpha_1<p_1<\alpha_0$ 且 $C(p_1,p_2)\le c$ 拒绝；$p_1\ge\alpha_0$ 保留 |
| Fisher 组合 | 第 6 章 6.2 节 | $C(p_1,p_2)=p_1p_2$；单侧 $\alpha=0.025$ 时 $c=\exp(-\chi^2_{4,0.975}/2)=0.003804$ |
| 条件错误函数 | 第 6 章 6.3 节 | $A(p_1)$ 给定期中 p 值后第二阶段允许的拒绝阈值；与组合检验等价 |
| CRP 原则 | 第 6 章 6.3 节 | 以期中信息为条件，第二阶段用条件错误函数控制条件 I 类错误 |
| 早期停止边界 | 第 6 章 6.2 节 | $p_1\le\alpha_1$ 提前拒绝；$p_1\ge\alpha_0$ 提前不拒绝（无效停止） |
| 原假设与交集 | 第 1 章、本章 11.2 | $H_0^{\mathcal J}=\bigcap_{j\in\mathcal J}H_0^j$；$\mathcal J$ 越大，交集越「强」 |
| FWER | 本章 11.1 | 至少拒绝一个**真**原假设的概率；强控制要求对任意真假配置都 $\le\alpha$ |
| Bonferroni | 多重检验基础 | 每个假设用 $\alpha/G$；控制 FWER 但保守 |
| Holm 逐步下降 | 多重检验基础 | 排序后依次与 $\alpha/G,\alpha/(G-1),\ldots$ 比较，首次失败即停 |
| 子集格 | 本章 11.2 | $G$ 个假设有 $2^G-1$ 个非空子集；闭合系统就是这张格 |
| 逻辑蕴含 | 本章 11.2 | $H_0^{\mathcal J}$ 被拒绝，蕴含它的所有超集必须先去拒绝 |

## 11.0　为什么多重性在自适应设计里更难

先看两个真实的设计场景。它们都不是「多算几个 p 值」那么简单，而是**期中决策本身改变了假设集合**。

**例一：三臂选臂（Posch et al., 2005）。** 试验第一阶段把三种治疗分别与安慰剂比较，同时看疗效与安全性；期中分析要挑出**获益/风险比最好**的一个治疗，第二阶段只继续这个治疗；最终分析把两个阶段的信息合并，比较所选治疗与安慰剂。这里最初有三个原假设（每个治疗—安慰剂比较一个），期中之后只剩一个。若在期中直接选「p 值最小」的臂，再用常规方法检验它，选择本身用了同一批数据，最终 p 值会偏小，I 类错误膨胀。

**例二：靶向治疗的富集设计（Brannath et al., 2009b）。** 新药被假定为靶向治疗，可能在某个预先指定的亚群中获益更大，但全人群也可能有效。期中要做三件事：（1）验证亚群中的额外获益；（2）决定继续还是因无效停止；（3）若继续，决定只入亚群还是入全人群；若入全人群，还要决定是否**同时**检验亚群假设。这已经不只是「选一个假设」，而是**改变假设集合与人群**。

两个例子的共同结构是：

1. 有多个原假设，需要控制**族**的 I 类错误；
2. 期中要根据数据做选择、移除或合并；
3. 最终分析要把两个阶段的信息合起来。

表 11.1 把多重性的来源分成三类。注意它们不是互斥的：一个试验可以同时有多个臂、期中分析和设计调整。本章的方法就是把三行**嵌套**起来使用。

| 多重性的来源 | 控制整体 I 类错误率的相关技术 |
|---|---|
| 重复假设检验，在期中分析中提前拒绝原假设 | 成组序贯方法与 $\alpha$ 消耗进路（第 1–5 章） |
| 设计与分析特征的适应性调整，并跨试验阶段组合信息 | p 值组合；条件错误函数进路；以已知适应规则为条件的方法（第 6–9 章） |
| 检验多个假设（例如多个治疗组与对照比较，或确定合适的人群） | 传统多重检验方法，例如闭合原则（本章） |

> 表 11.1　多重性的来源与 I 类错误率膨胀的控制（改编自 Maurer et al., 2010）

本章的组织顺序正好是「自下而上」：11.2 先讲固定样本下的闭合原则（第三行），11.3 再把每个交集假设的检验换成第 6 章的自适应组合检验（第一、二行），得到自适应闭合检验。

## 11.1　多重性的来源与 FWER 的强控制

### 11.1.1　三类来源

**第一类：重复检验。** 第 1 章已经说明，若在 $K$ 个时点都用 $\alpha=0.025$ 的固定边界，至少一次误报的概率远大于 $0.025$。成组序贯设计用 $\alpha$ 消耗函数或 OF/Pocock 边界把每次检验的局部水平调小，使**整个试验**的 I 类错误为 $\alpha$。

**第二类：适应性调整与跨阶段组合。** 期中改样本量、改分配比、改终点，都会让第二阶段的 p 值依赖于第一阶段的数据。第 6 章的组合检验与第 7 章的条件错误函数告诉我们：只要第二阶段的检验在给定第一阶段信息后满足条件水平，最终检验就仍然是水平 $\alpha$ 的。这里的「条件」是关键：不是要求两阶段独立，而是要求**条件错误**受控。

**第三类：多个假设。** 同时检验 $G$ 个原假设，若每个都用 $\alpha$，则至少错一个的概率膨胀。传统多重检验用 Bonferroni、Holm、Hochberg、图形化方法等控制 FWER；本章用闭合原则，因为它能灵活地对不同的交集使用不同的检验，正好承接自适应组合检验。

### 11.1.2　FWER 与强控制

设 $G$ 个方向性（单侧）原假设 $H_0^1,\ldots,H_0^G$，$\mathcal T\subseteq\{1,\ldots,G\}$ 为**真实**原假设的指标集（$\mathcal T$ 未知）。定义

\[
\mathrm{FWER}=P\Bigl(\text{至少拒绝一个 }H_0^j,\ j\in\mathcal T\Bigr).
\]

**弱控制**只要求在所有原假设都真（$\mathcal T=\{1,\ldots,G\}$）时 $\mathrm{FWER}\le\alpha$；**强控制**要求对**任意** $\mathcal T$ 都有 $\mathrm{FWER}\le\alpha$。确证性试验必须强控制：无论哪几个治疗真的有效，把无效治疗判为有效的概率都要受控。

Bonferroni 与 Holm 都强控制 FWER。闭合原则也是。下面先看固定样本下的闭合原则。

## 11.2　闭合原则

### 11.2.1　闭合假设系统

对每个非空子集 $\mathcal J\subseteq\{1,\ldots,G\}$，定义交集假设

\[
H_0^{\mathcal J}=\bigcap_{j\in\mathcal J}H_0^j,
\qquad \mathcal J\subseteq\{1,\ldots,G\},\ \mathcal J\ne\emptyset .
\tag{11.0}
\]

全体 $\{H_0^{\mathcal J}\}$ 称为**闭合假设系统**。它包含：

- **全局原假设** $H_0^{\{1,\ldots,G\}}=H_0^1\cap\cdots\cap H_0^G$；
- 所有**元素假设** $H_0^{\{j\}}=H_0^j$；
- 所有中间的交集，例如 $H_0^{\{1,2\}}=H_0^1\cap H_0^2$。

$G$ 个假设共有 $2^G-1$ 个非空子集。$G=3$ 时是 7 个；$G=10$ 时是 1023 个。实际计算时通常只需要其中一部分（例如图形化方法只走少数几条路径），但定义上要完整。

对每个 $H_0^{\mathcal J}$，指定一个**局部水平 $\alpha$** 的检验，记其 p 值为 $p_{\mathcal J}$。注意：

- 不同的 $\mathcal J$ 可以用**不同**的检验；这是闭合原则灵活性的来源；
- 每个局部检验只需在自己的交集原假设下控制水平 $\alpha$，不需要考虑其他交集；
- 局部检验之间可以任意相关，闭合原则的证明不依赖独立性。

### 11.2.2　操作定义

闭合检验按以下四步执行：

1. 定义感兴趣的元素假设 $H_0^1,\ldots,H_0^G$；
2. 构造闭合系统，即所有非空交集 $H_0^{\mathcal J}$；
3. 为每个交集选一个局部水平 $\alpha$ 的检验；
4. 在 FWER 水平 $\alpha$ 下拒绝 $H_0^{\mathcal J}$，当且仅当**所有**满足 $\mathcal J\subseteq\mathcal I$ 的超集 $H_0^{\mathcal I}$ 都各自在局部水平 $\alpha$ 下被拒绝。

等价地，元素假设 $H_0^j$ 被拒绝，当且仅当所有**包含** $j$ 的交集假设 $H_0^{\mathcal J}$（$j\in\mathcal J$）都被拒绝。注意方向：$\mathcal J$ 越大，交集越强；要拒绝一个弱的元素假设，必须先拒绝所有比它强的超集。

### 11.2.3　为什么强控制 FWER

证明只有一行。设 $\mathcal T$ 是真实原假设的集合。只要 $\mathcal T\ne\emptyset$，它们的交集

\[
H_0^{\mathcal T}=\bigcap_{j\in\mathcal T}H_0^j
\]

也是真的。若某个 $j\in\mathcal T$ 被拒绝，按闭合规则，$H_0^{\mathcal T}$（它包含 $j$）必须已经被拒绝。而 $H_0^{\mathcal T}$ 的局部检验在 $H_0^{\mathcal T}$ 下的水平是 $\alpha$，所以

\[
P(\text{拒绝某个 }j\in\mathcal T)
\le P\bigl(\text{拒绝 }H_0^{\mathcal T}\bigr)
\le\alpha .
\]

关键在于：无论真实配置 $\mathcal T$ 是什么，**只需要一个**交集检验（全体真假设的交集）来控制水平；其他交集检验即使彼此相关、即使在某些配置下偏松，也不会破坏这个上界。这就是闭合原则能在「每个交集用不同检验」的同时仍然强控制 FWER 的原因。

### 11.2.4　$G=3$ 的闭合格与手算例

图 11.1 是 $G=3$ 的闭合系统（教程图 11.1 是它的重新绘制）。箭头从超集指向子集：只有当前提假设被拒绝，才沿箭头向下检验下一个假设。

```text
                    H0^{1,2,3}
                   /    |    \
             H0^{1,2} H0^{1,3} H0^{2,3}
              /  \      /  \    /  \
           H0^{1} H0^{2}   H0^{3}
```

以 $p=(0.004,0.018,0.300)$、$\alpha=0.025$、局部 Bonferroni 检验为例。局部 p 值为

\[
p_{\mathcal J}=\min\Bigl(1,\ |\mathcal J|\cdot\min_{j\in\mathcal J}p_j\Bigr).
\]

七个交集的结果如下。

:::compact
| $\mathcal J$ | 局部 p 值 $p_{\mathcal J}$ | $\le0.025$？ |
|---|---|---|
| $\{1\}$ | $1\times0.004=0.004$ | 是 |
| $\{2\}$ | $1\times0.018=0.018$ | 是 |
| $\{1,2\}$ | $2\times0.004=0.008$ | 是 |
| $\{3\}$ | $1\times0.300=0.300$ | 否 |
| $\{1,3\}$ | $2\times0.004=0.008$ | 是 |
| $\{2,3\}$ | $2\times0.018=0.036$ | 否 |
| $\{1,2,3\}$ | $3\times0.004=0.012$ | 是 |
:::

现在按闭合规则逐个元素判断：

- **$H_0^1$**：含 1 的交集是 $\{1\},\{1,2\},\{1,3\},\{1,2,3\}$，四个都拒绝 → **拒绝 $H_0^1$**。
- **$H_0^2$**：含 2 的交集是 $\{2\},\{1,2\},\{2,3\},\{1,2,3\}$；其中 $\{2,3\}$ 的 p 值为 $0.036>0.025$ → **保留 $H_0^2$**。
- **$H_0^3$**：含 3 的交集里 $\{3\}$ 的 p 值为 $0.300>0.025$ → **保留 $H_0^3$**。

注意 $H_0^2$ 的自身 p 值 $0.018$ 小于 $0.025$，单看它似乎显著；但闭合原则要求**所有**超集都显著，$\{2,3\}$ 这一条把它挡住了。这就是多重性调整的实际含义：元素假设的显著性不能只看它自己。

### 11.2.5　局部 Bonferroni 就是 Holm

若每个交集都用 Bonferroni 检验，闭合检验恰好是 Holm（1979）的逐步下降程序。推导如下。把元素 p 值排序：

\[
p_{(1)}\le p_{(2)}\le\cdots\le p_{(G)} .
\]

对第 $k$ 小的元素假设，考虑由第 $j,j+1,\ldots,G$ 小的元素组成的超集（$j\le k$），它共含 $G-j+1$ 个假设，局部 Bonferroni p 值为 $(G-j+1)\,p_{(j)}$。这是含该元素的所有超集中最难的一类：任取一个含第 $k$ 小元素的超集 $\mathcal J$，若其中最小的 p 值是 $p_{(r)}$（$r\le k$），则 $\mathcal J$ 至多有 $G-r+1$ 个元素，故

\[
|\mathcal J|\,p_{(r)}\le(G-r+1)\,p_{(r)},
\]

而右端正是上述「后缀集合」的局部 p 值。因此最大值必在这些后缀集合上取到。闭合规则要求 $H_0^{(k)}$ 的所有超集都拒绝，等价于对一切 $j\le k$ 有

\[
(G-j+1)\,p_{(j)}\le\alpha
\quad\Longleftrightarrow\quad
p_{(j)}\le\frac{\alpha}{G-j+1} .
\]

这正是 Holm 的逐步条件：从 $j=1$ 开始，若 $p_{(1)}\le\alpha/G$ 就拒绝它，再比较 $p_{(2)}\le\alpha/(G-1)$；一旦某一步失败，后面全部保留。前面的手算例中，Holm 的阈值是 $0.025/3=0.00833$、$0.025/2=0.0125$、$0.025/1=0.025$；$p_{(1)}=0.004\le0.00833$ 通过，$p_{(2)}=0.018>0.0125$ 失败，所以只拒绝 $H_0^1$，与闭合结果一致。

这个等价关系很重要，但它只是闭合原则的一个特例。闭合原则的真正威力在于：**每个交集可以换用更适合的检验**。在自适应设计里，这个「更适合的检验」就是第 6 章的组合检验。

## 11.3　自适应设计中的闭合检验

### 11.3.1　把组合检验放进每个交集

设两阶段设计、一个期中分析，要检验 $G$ 个假设 $H_0^1,\ldots,H_0^G$。记

\[
p_{\mathcal J,k}
\]

为第 $k$ 阶段（$k=1,2$）对交集假设 $H_0^{\mathcal J}$ 的单侧 p 值。对每个 $\mathcal J$，选一个组合函数 $C(\cdot,\cdot)$ 与临界值 $c$，使得在 $H_0^{\mathcal J}$ 下

\[
P\bigl(C(p_{\mathcal J,1},p_{\mathcal J,2})\le c\bigr)\le\alpha .
\tag{6.1}
\]

不同的 $\mathcal J$ 可以用不同的组合函数与不同的停止边界；为简单起见，本节统一写成 $C$ 和 $c$，并假定试验继续到第二阶段。

按闭合原则，$H_0^1$ 被拒绝，当且仅当 $H_0^1$ 与 $H_0^{\{1,2\}}$ 都在局部水平 $\alpha$ 下被拒绝。用组合函数写出来就是

\[
C(p_{1,1},p_{1,2})\le c
\quad\text{且}\quad
C(p_{\{1,2\},1},p_{\{1,2\},2})\le c .
\]

用条件错误函数写，等价地是

\[
p_{1,2}\le A(p_{1,1})
\quad\text{且}\quad
p_{\{1,2\},2}\le A(p_{\{1,2\},1}) .
\]

对 $H_0^2$ 有完全对称的规则。图 11.2 画出了 $G=2$ 时需要同时通过的两条检验（教程图 11.2 是它的重新绘制）：元素假设自己的组合检验，以及全局交集的组合检验。

> **为什么这样就控制了 FWER？** 因为闭合原则只要求每个局部检验在各自的交集原假设下水平为 $\alpha$；而组合检验恰好提供了这个水平。两个阶段之间的适应性（改样本量、改设计）由组合检验/条件错误函数吸收；多个假设之间的多重性由闭合原则吸收。两层各管各的，互不干扰。

### 11.3.2　期中提前拒绝与提前不拒绝

若任一假设在期中就触发早期停止边界，拒绝规则会简化。沿用第 6 章的记号：$\alpha_1$ 是提前拒绝边界，$\alpha_0$ 是提前不拒绝边界。

- 若 $p_{\mathcal J,1}\le\alpha_1$，则 $A(p_{\mathcal J,1})=1$，条件 $p_{\mathcal J,2}\le1$ 自动满足，$H_0^{\mathcal J}$ 在期中即被拒绝，与第二阶段数据无关。
- 若 $p_{\mathcal J,1}\ge\alpha_0$，则 $A(p_{\mathcal J,1})=0$，$H_0^{\mathcal J}$ 无论第二阶段如何都不能被拒绝。

对 $G=2$，若全局交集 $H_0^{\{1,2\}}$ 在期中满足 $p_{\{1,2\},1}\le\alpha_1$，则 $H_0^{\{1,2\}}$ 已被拒绝，$H_0^1$ 的拒绝条件只剩自己的 $p_{1,2}\le A(p_{1,1})$。反之，若 $p_{\{1,2\},1}\ge\alpha_0$，则全局交集不能拒绝，按闭合原则 $H_0^1$ 与 $H_0^2$ **都**不能拒绝；实践中整个试验应在期中因无效停止。

若 $p_{1,1}$ 与 $p_{\{1,2\},1}$ 都 $\le\alpha_1$，则 $H_0^1$ 在期中已被拒绝，无需再继续检验它。

### 11.3.3　期中移除假设：(11.1)

期中还可能**移除**某个假设：它可能已经被拒绝，也可能继续检验已无意义（例如某个治疗臂的效应只在其他臂中看到，或某个亚群假设因入组调整而不再有数据）。移除之后，第二阶段没有这个假设的 p 值，但包含它的交集假设仍要检验。怎么办？

关键是一个简单的有效性事实：**对较弱交集假设的检验，可以作为更强交集假设的（保守）检验。** 若 $\mathcal I\subseteq\mathcal J$，则

\[
H_0^{\mathcal J}=\bigcap_{j\in\mathcal J}H_0^j
\;\subseteq\;
H_0^{\mathcal I}=\bigcap_{j\in\mathcal I}H_0^j .
\]

对 $H_0^{\mathcal I}$ 的水平 $\alpha$ 检验，其拒绝概率在 $H_0^{\mathcal I}$ 上不超过 $\alpha$，因而在更小的 $H_0^{\mathcal J}$ 上也不超过 $\alpha$；所以它也是 $H_0^{\mathcal J}$ 的有效（但通常保守）检验。

具体到 $G=2$：若 $H_0^1$ 在第二阶段被移除，全局假设 $H_0=H_0^{\{1,2\}}$ 的第二阶段检验就用 $H_0^2$ 的 p 值 $p_{2,2}$。于是全局假设在最终分析被拒绝，当

\[
C(p_{\{1,2\},1},p_{2,2})\le c .
\]

再由闭合原则，$H_0^2$ 被拒绝需要 $H_0^2$ 与 $H_0$ 都被拒绝：

\[
C(p_{2,1},p_{2,2})\le c
\quad\text{且}\quad
C(p_{\{1,2\},1},p_{2,2})\le c .
\tag{11.2}
\]

用条件错误函数写，就是

\[
p_{2,2}\le\min\bigl\{A(p_{2,1}),\ A(p_{\{1,2\},1})\bigr\} .
\tag{11.3}
\]

图 11.3 画出了这个情形。注意第二阶段只检验 $H_0^2$，但全局交集仍用第一阶段的信息参与组合；这就是「移除假设但不丢失第一阶段信息」的含义。

把 $G=2$ 推广到一般 $G$：设 $\mathcal E\subset\{1,\ldots,G\}$ 是第二阶段被移除的假设指标集。检验 $H_0^{\mathcal J}$ 时，用 $H_0^{\mathcal J\setminus\mathcal E}$ 的检验代替。给定组合函数 $C$，未移除的 $H_0^s$ 在 FWER $\alpha$ 下被拒绝，当

\[
\max_{\mathcal J\ni s}
C\bigl(p_{\mathcal J,1},\ p_{\mathcal J\setminus\mathcal E,2}\bigr)\le c .
\tag{11.1}
\]

这就是 (11.1)。若第二阶段只剩一个未移除假设 $H_0^s$，则 $\mathcal J\setminus\mathcal E=\{s\}$，条件化简为

\[
\max_{\mathcal J\ni s}
C\bigl(p_{\mathcal J,1},\ p_{s,2}\bigr)\le c .

\]

此时优势非常明显：**第二阶段不需要任何校正后的 p 值**。所有含 $s$ 的交集都代入同一个 $p_{s,2}$，多重性调整全部在每一阶段内部完成。与「不移除任何假设、第二阶段仍检验所有臂」的程序相比，这会提高效能，因为第二阶段把全部样本集中在一个假设上。

> **注意 (11.1) 的方向**：$\max$ 取遍所有含 $s$ 的 $\mathcal J$，包括 $s$ 自己的单元素集。若最大值都 $\le c$，则每一条组合检验都显著；只要有一条不显著，闭合原则就不允许拒绝 $H_0^s$。这解释了为什么「元素自身显著、但全局交集不显著」时不能宣布。

$G=3$、移除 $H_0^1$ 与 $H_0^2$、只保留 $H_0^3$ 的情形见图 11.4。此时 $\mathcal E=\{1,2\}$，需要检验的含 3 的交集是

\[
\{3\},\quad\{1,3\},\quad\{2,3\},\quad\{1,2,3\},
\]

第二阶段都代入 $p_{3,2}$。若这四条组合检验都显著，则 $H_0^3$ 被拒绝。

### 11.3.4　$G=2$ 的四个算例

下面四个例子都用 Fisher 组合 $C(p_1,p_2)=p_1p_2$，单侧 $\alpha=0.025$，临界值

\[
c=\exp\Bigl(-\frac{\chi^2_{4,0.975}}{2}\Bigr)=0.003804 .
\]

交集假设的局部 p 值用 Bonferroni：$p_{\{1,2\},k}=\min(1,2\min(p_{1,k},p_{2,k}))$。

**例 2.1（不移除，$H_0^1$ 拒绝、$H_0^2$ 保留）。** 取

\[
p_{1,1}=0.010,\ p_{2,1}=0.050,\qquad
p_{1,2}=0.020,\ p_{2,2}=0.100 .
\]

第一阶段交集 p 值 $p_{\{1,2\},1}=2\times0.010=0.020$；第二阶段 $p_{\{1,2\},2}=2\times0.050=0.100$。三个组合统计量：

- $H_0^1$ 自身：$0.010\times0.020=0.000200\le c$；
- $H_0^2$ 自身：$0.050\times0.100=0.005000>c$；
- 全局交集：$0.020\times0.100=0.000800\le c$。

$H_0^1$ 的两条都过线 → 拒绝；$H_0^2$ 自身不过线 → 保留。条件错误视角：$A(p_{1,1})=c/0.010=0.3804$，而 $p_{1,2}=0.020\le0.3804$，与组合检验一致。

**例 2.2（期中移除 $H_0^1$，决策翻转）。** 取

\[
p_{1,1}=0.020,\ p_{2,1}=0.020,\qquad
p_{1,2}=0.300,\ p_{2,2}=0.050 .
\]

第一阶段 $p_{\{1,2\},1}=0.040$。$H_0^1$ 自身 $0.020\times0.300=0.006000>c$，不拒绝，期中移除 $H_0^1$。若**不**移除，全局交集用 $p_{\{1,2\},2}=2\times\min(0.300,0.050)=0.100$，组合 $0.040\times0.100=0.004000>c$，$H_0^2$ 也不能拒绝。移除后，全局交集改用 $p_{2,2}=0.050$，组合 $0.040\times0.050=0.002000\le c$；$H_0^2$ 自身 $0.020\times0.050=0.001000\le c$，于是 **$H_0^2$ 被拒绝**。移除假设让交集检验从 $0.004$ 降到 $0.002$，这就是 (11.1) 的效能来源。

**例 2.3（期中提前拒绝）。** 取

\[
p_{1,1}=0.0015,\ p_{2,1}=0.300 .
\]

$p_{\{1,2\},1}=0.0030\le c$，全局交集在期中即被拒绝，$A(p_{\{1,2\},1})=1$。$p_{1,1}=0.0015\le c$，$H_0^1$ 自身也在期中提前拒绝。因此 **$H_0^1$ 在期中即被拒绝**；$H_0^2$ 的 $p_{2,1}=0.300$ 不显著，保留。

**例 2.3b（反例：自身显著但交集未过线）。** 把 $p_{1,1}$ 改成 $0.002$：

\[
p_{\{1,2\},1}=0.0040>c .
\]

$H_0^1$ 自身 $0.002\times0.500=0.001000\le c$，但交集 $0.0040\times1>c$（$p_{\{1,2\},2}=1$）。所以 **$H_0^1$ 仍不能宣布**。这就是闭合原则的约束：元素假设不能绕过全局交集。

**例 2.4（交集显著但元素自身不显著）。** 取

\[
p_{1,1}=0.010,\ p_{2,1}=0.005,\qquad
p_{1,2}=0.500,\ p_{2,2}=0.001 .
\]

$p_{\{1,2\},1}=0.010$，$p_{\{1,2\},2}=0.002$，全局交集 $0.010\times0.002=0.000020\le c$，交集拒绝。但 $H_0^1$ 自身 $0.010\times0.500=0.005000>c$，**$H_0^1$ 保留**；$H_0^2$ 自身 $0.005\times0.001=0.000005\le c$ 且交集也拒绝，**$H_0^2$ 拒绝**。读法：交集显著只说明「至少有一个有效应」，不能反推每个元素都显著；闭合原则同时要求两头。

四个例子合起来说明：自适应闭合检验的决策不是「看一个 p 值」，而是**一张由交集组成的逻辑表**。交互图 11.2 可以逐个拖动 p 值，观察这张表怎样翻转。

### 11.3.5　案例 11.1：三臂选臂

把上面的机制放进一个三臂试验。第一阶段检验三个治疗与对照的比较，p 值为

\[
(p_1,p_2,p_3)=(0.010,\ 0.025,\ 0.400).
\]

期中按最小 p 值选臂，选中的是臂 1。于是第二阶段只检验 $H_0^1$，设其 p 值为 $p_{1,2}=0.100$。被移除的假设是 $H_0^2$ 与 $H_0^3$，即 $\mathcal E=\{2,3\}$。

第一阶段七个交集的局部 Bonferroni p 值：

:::compact
| $\mathcal J$ | $\{1\}$ | $\{2\}$ | $\{1,2\}$ | $\{3\}$ | $\{1,3\}$ | $\{2,3\}$ | $\{1,2,3\}$ |
|---|---|---|---|---|---|---|---|
| $p_{\mathcal J,1}$ | 0.010 | 0.025 | 0.020 | 0.400 | 0.020 | 0.050 | 0.030 |
:::

对 $H_0^1$，$\mathcal J$ 取所有含 1 的集合：$\{1\},\{1,2\},\{1,3\},\{1,2,3\}$。第二阶段这些交集的剩余部分都是 $\{1\}$，所以统一代入 $p_{1,2}=0.100$。四条组合统计量为

\[
0.001000,\quad 0.002000,\quad 0.002000,\quad 0.003000,
\]

全部不超过 $c=0.003804$。按 (11.1) 取最大值为 $0.003000\le c$，**拒绝 $H_0^1$**。

最紧的一条是全局交集 $\{1,2,3\}$：它的第一阶段 p 值 $0.030$ 乘以 $0.100$ 得 $0.003$，离临界值只差一点。如果把第二阶段 p 值改成 $0.300$，则

- 元素自身：$0.010\times0.300=0.003000\le c$；
- 全局交集：$0.030\times0.300=0.009000>c$；

此时 $H_0^1$ **不能**被拒绝。这个对照说明：即使所选臂自身看起来显著，只要全局交集不过线，闭合原则仍然不允许宣布。全局交集把三个臂放在一起检验；它显著只说明「至少有一个臂有效应」，并不保证就是所选臂。闭合原则要求它显著，正是为了防止把别的臂带来的信号误记在所选臂头上。

**与固定样本 Holm 的对照。** 若只看第一阶段的 p 值，Holm 的阈值是 $0.025/3=0.00833$、$0.025/2=0.0125$、$0.025/1=0.025$。$p_{(1)}=0.010>0.00833$，第一步就失败，Holm 一个也不拒绝。自适应闭合检验却不要求第一阶段跨过 Bonferroni 阈值：它把第一阶段与第二阶段的信息组合起来，$0.010\times0.100=0.001$ 足够小，所以最终可以拒绝。这不是「同一信息量下的公平比较」（Holm 只用了第一阶段），而是说明：**期中之后获得的信息可以救回第一阶段看起来不够强的效应**，这正是自适应设计的价值。

### 11.3.6　模拟：不校正会膨胀多少

原书第 11 章没有数值算例。为了把「膨胀」与「效能损失」量化，本讲做一个小模拟（**教学构造，非原书数据**）：$G=3$，两阶段，每阶段每个臂的 z 统计量独立标准正态加效应 $\delta_j$；$\alpha=0.025$，Fisher 组合，期中选第一阶段 p 值最小的臂，第二阶段只检验所选臂；剩余假设按 (11.1) 从交集检验中移除。比较五种程序：

- **naive**：选臂后，对所选臂用两阶段合并 z 做普通检验，不做多重性校正；
- **adacl**：本章的自适应闭合检验；
- **nosel**：不移除任何假设的闭合检验（假想第二阶段仍检验所有臂，作为对照）；
- **Holm / Bonferroni**：对两阶段合并 p 值做传统的固定样本多重性校正。

$B=20000$，种子 20261119。结果：

:::compact
| $\delta$ | FWER naive | FWER adacl | FWER nosel | FWER Holm | FWER Bonf | Power naive | Power adacl | Power nosel | Power Holm | Power Bonf |
|---|---|---|---|---|---|---|---|---|---|---|
| $(0,0,0)$ | 0.0644 | 0.0239 | 0.0150 | 0.0241 | 0.0241 | — | — | — | — | — |
| $(2,0,0)$ | 0.0171 | 0.0088 | 0.0180 | 0.0205 | 0.0146 | 0.7448 | 0.6163 | 0.5468 | 0.6734 | 0.6727 |
| $(2.5,0,0)$ | 0.0116 | 0.0060 | 0.0193 | 0.0244 | 0.0168 | 0.8935 | 0.8260 | 0.7864 | 0.8732 | 0.8730 |
| $(2.5,2.5,0)$ | 0.0027 | 0.0021 | 0.0217 | 0.0219 | 0.0081 | 0.9771 | 0.9479 | 0.9662 | 0.9842 | 0.9841 |
:::

读法：

1. **全局原假设下，naive 的 FWER 是 0.0644**，约为 $\alpha=0.025$ 的 2.6 倍。这不是因为单次检验的水平不对，而是因为「选 p 值最小的臂」用了同一批数据；被选中的臂即使本来无效，也倾向于看起来有效。
2. **自适应闭合检验的 FWER 是 0.0239**，控制在 $\alpha$ 以内；Holm 与 Bonferroni 也在 0.024 左右。代价是效能：在 $\delta=(2,0,0)$ 时，naive 的效能 0.7448，自适应闭合 0.6163，Holm 0.6734。naive 的高效能是「偷来的」——它以膨胀 I 类错误为代价。
3. **不移除假设的闭合（nosel）最保守**：全局原假设下 FWER 只有 0.0150，效能也最低（0.5468）。这说明 (11.1) 的移除机制确实在起作用：把第二阶段的信息集中到所选臂上，能换回一部分效能。
4. **在非全局配置下**，表中「FWER」是「至少拒绝一个真原假设」的概率，不是全局 I 类错误；Holm 在 $\delta=(2.5,0,0)$ 时的 0.0244 接近 $\alpha$，说明它在这个配置下几乎用满了水平。

> 模拟的目的不是评比哪种方法「最好」，而是展示三种现象：不校正会膨胀；闭合 + 组合能控制；控制是有代价的，而移除假设可以减小代价。原样输出中 $\delta=(0,0,0)$ 的 Power 列与 FWER 相同，因为脚本在没有真备择时退化为「任意拒绝」的概率；上表用「—」表示 Power 无定义。

## 交互演示

下面三张图把本章的三个核心对象做成可拖动的。所有数值都是教学复算；教程图 11.1 与 11.2 分别是原书图 11.1 与图 11.2/11.3 的重新绘制，教程图 11.3 是教学构造。

<div class="viz" data-viz id="viz-11-closure">
  <div class="viz-head">
    <p class="viz-title">教程图 11.1　闭合检验的假设格（$G=3$）</p>
    <p class="viz-sub">原书图 11.1 的重新绘制。拖动三个元素假设的 p 值，节点按局部 Bonferroni 检验（$p_{\mathcal J}\le\alpha$）着色；元素假设只有在所有蕴含它的交集假设都被拒绝时才标为「拒绝」。数值为教学构造。</p>
  </div>
  <div class="viz-body">
    <div class="viz-controls">
      <div class="ctl"><label for="v11c-p1">p₁</label><input type="range" id="v11c-p1" min="0.001" max="0.300" step="0.001" value="0.004"><output id="v11c-p1v">0.004</output></div>
      <div class="ctl"><label for="v11c-p2">p₂</label><input type="range" id="v11c-p2" min="0.001" max="0.300" step="0.001" value="0.018"><output id="v11c-p2v">0.018</output></div>
      <div class="ctl"><label for="v11c-p3">p₃</label><input type="range" id="v11c-p3" min="0.001" max="0.300" step="0.001" value="0.300"><output id="v11c-p3v">0.300</output></div>
    </div>
    <div id="v11-closure" class="chart-scroll"></div>
    <div class="viz-readout prose" id="v11c-readout"></div>
    <div class="viz-legend">
      <span class="item"><span class="swatch" style="background:var(--series-1)"></span>已拒绝</span>
      <span class="item"><span class="swatch" style="background:var(--surface-1);border:1px solid var(--line-strong)"></span>未拒绝</span>
      <span class="item"><span class="swatch" style="background:var(--ink-3)"></span>拒绝后才向下检验</span>
    </div>
  </div>
</div>
<script>
(function () {
  function init() {
    var host = document.getElementById("v11-closure");
    if (!host) return;
    var els = ["v11c-p1", "v11c-p2", "v11c-p3"].map(function (id) { return document.getElementById(id); });
    var outs = ["v11c-p1v", "v11c-p2v", "v11c-p3v"].map(function (id) { return document.getElementById(id); });
    var read = document.getElementById("v11c-readout");
    var ALPHA = 0.025;
    var NODES = [
      { id: "{1,2,3}", x: 400, y: 58, level: 3 },
      { id: "{1,2}", x: 190, y: 168, level: 2 },
      { id: "{1,3}", x: 400, y: 168, level: 2 },
      { id: "{2,3}", x: 610, y: 168, level: 2 },
      { id: "{1}", x: 100, y: 292, level: 1 },
      { id: "{2}", x: 400, y: 292, level: 1 },
      { id: "{3}", x: 700, y: 292, level: 1 }
    ];
    var EDGES = [
      ["{1,2,3}", "{1,2}"], ["{1,2,3}", "{1,3}"], ["{1,2,3}", "{2,3}"],
      ["{1,2}", "{1}"], ["{1,2}", "{2}"], ["{1,3}", "{1}"], ["{1,3}", "{3}"],
      ["{2,3}", "{2}"], ["{2,3}", "{3}"]
    ];
    var NS = "http://www.w3.org/2000/svg";
    function mk(name, attrs, parent) {
      var e = document.createElementNS(NS, name);
      for (var k in attrs) e.setAttribute(k, attrs[k]);
      if (parent) parent.appendChild(e);
      return e;
    }
    function members(id) { return id.slice(1, -1).split(",").map(Number); }
    function draw() {
      var p = els.map(function (e) { return parseFloat(e.value); });
      els.forEach(function (e, i) { outs[i].textContent = p[i].toFixed(3); });
      var pJ = {}, rejJ = {};
      NODES.forEach(function (nd) {
        var S = members(nd.id);
        var mn = Math.min.apply(null, S.map(function (j) { return p[j - 1]; }));
        pJ[nd.id] = Math.min(1, S.length * mn);
        rejJ[nd.id] = pJ[nd.id] <= ALPHA;
      });
      var rejElem = {};
      [1, 2, 3].forEach(function (j) {
        rejElem[j] = NODES.filter(function (nd) {
          return members(nd.id).indexOf(j) >= 0;
        }).every(function (nd) { return rejJ[nd.id]; });
      });
      host.innerHTML = "";
      var svg = mk("svg", { viewBox: "0 0 800 380", preserveAspectRatio: "xMidYMid meet",
        style: "width:100%;min-width:600px;height:auto;display:block" });
      host.appendChild(svg);
      var defs = mk("defs", {}, svg);
      [["arrOn", "var(--series-1)"], ["arrOff", "var(--ink-3)"]].forEach(function (mc) {
        var m = mk("marker", { id: mc[0], viewBox: "0 0 10 10", refX: "9", refY: "5",
          markerWidth: "7", markerHeight: "7", orient: "auto-start-reverse" }, defs);
        mk("path", { d: "M 0 0 L 10 5 L 0 10 z", fill: mc[1] }, m);
      });
      function center(id) {
        for (var i = 0; i < NODES.length; i++) if (NODES[i].id === id) return NODES[i];
        return null;
      }
      EDGES.forEach(function (ed) {
        var a = center(ed[0]), b = center(ed[1]);
        var dx = b.x - a.x, dy = b.y - a.y;
        var d = Math.sqrt(dx * dx + dy * dy);
        var ux = dx / d, uy = dy / d;
        var on = rejJ[ed[0]];
        mk("line", {
          x1: a.x + ux * 30, y1: a.y + uy * 30,
          x2: b.x - ux * 32, y2: b.y - uy * 32,
          stroke: on ? "var(--series-1)" : "var(--line-strong)",
          "stroke-width": on ? 2 : 1.2,
          "marker-end": "url(#" + (on ? "arrOn" : "arrOff") + ")"
        }, svg);
      });
      NODES.forEach(function (nd) {
        var on = rejJ[nd.id];
        var isElem = nd.level === 1;
        mk("rect", {
          x: nd.x - 72, y: nd.y - 27, width: 144, height: 54, rx: 10,
          fill: on ? "var(--series-1)" : "var(--surface-1)",
          "fill-opacity": on ? 0.16 : 0.9,
          stroke: on ? "var(--series-1)" : (isElem ? "var(--ink-3)" : "var(--line-strong)"),
          "stroke-width": on ? 2.2 : 1.2,
          "stroke-dasharray": on ? "none" : "none"
        }, svg);
        var t = mk("text", { x: nd.x, y: nd.y - 9, "text-anchor": "middle",
          "font-size": "12", "font-family": "ui-monospace, Menlo, monospace",
          fill: "var(--ink-2)" }, svg);
        var t1 = mk("tspan", {}, t); t1.textContent = "H0";
        var t2 = mk("tspan", { dy: "-5", "font-size": "10" }, t); t2.textContent = nd.id;
        var pv = mk("text", { x: nd.x, y: nd.y + 8, "text-anchor": "middle",
          "font-size": "10.5", fill: "var(--ink-3)" }, svg);
        pv.textContent = "p = " + pJ[nd.id].toFixed(3);
        var st = mk("text", { x: nd.x, y: nd.y + 21, "text-anchor": "middle",
          "font-size": "10.5", "font-weight": "600",
          fill: on ? "var(--series-1)" : "var(--ink-3)" }, svg);
        st.textContent = on ? "拒绝" : "保留";
      });
      var order = ["{1,2,3}", "{1,2}", "{1,3}", "{2,3}", "{1}", "{2}", "{3}"];
      var parts = order.map(function (id) { return id + "：" + pJ[id].toFixed(3); });
      var lines = ["α = 0.025；局部 p：" + parts.join("，") + "。"];
      [1, 2, 3].forEach(function (j) {
        if (rejElem[j]) {
          lines.push("H0(" + j + ")：含 " + j + " 的全部交集都 ≤ α → 拒绝。");
        } else {
          var bad = NODES.filter(function (nd) {
            return members(nd.id).indexOf(j) >= 0 && !rejJ[nd.id];
          }).map(function (nd) { return nd.id + "（p=" + pJ[nd.id].toFixed(3) + "）"; });
          lines.push("H0(" + j + ")：保留；未过线的超集：" + bad.join("、") + "。");
        }
      });
      read.textContent = lines.join(" ");
    }
    els.forEach(function (e) { e.addEventListener("input", draw); });
    draw();
    host.__redraw = draw;
  }
  if (document.readyState === "loading") document.addEventListener("DOMContentLoaded", init);
  else init();
})();
</script>

<div class="viz" data-viz id="viz-11-adaptive">
  <div class="viz-head">
    <p class="viz-title">教程图 11.2　自适应闭合检验的拒绝条件（$G=2$）</p>
    <p class="viz-sub">原书图 11.2/11.3 的重新绘制。四个 p 值可拖动，勾选「期中移除 H₀¹」切换 (11.1) 的两种情形；横轴为对数刻度的组合统计量，竖线是 Fisher 临界值 $c=0.003804$。数值为教学构造。</p>
  </div>
  <div class="viz-body">
    <div class="viz-controls">
      <div class="ctl"><label for="v11a-p11">p₁₁</label><input type="range" id="v11a-p11" min="0.0005" max="0.500" step="0.0005" value="0.010"><output id="v11a-p11v">0.010</output></div>
      <div class="ctl"><label for="v11a-p21">p₂₁</label><input type="range" id="v11a-p21" min="0.0005" max="0.500" step="0.0005" value="0.050"><output id="v11a-p21v">0.050</output></div>
      <div class="ctl"><label for="v11a-p12">p₁₂</label><input type="range" id="v11a-p12" min="0.0005" max="0.500" step="0.0005" value="0.020"><output id="v11a-p12v">0.020</output></div>
      <div class="ctl"><label for="v11a-p22">p₂₂</label><input type="range" id="v11a-p22" min="0.0005" max="0.500" step="0.0005" value="0.100"><output id="v11a-p22v">0.100</output></div>
      <div class="ctl"><label for="v11a-rm"><input type="checkbox" id="v11a-rm"> 期中移除 H₀¹</label></div>
    </div>
    <div class="viz-controls">
      <button class="viz-btn is-active" data-case="1">例 2.1</button>
      <button class="viz-btn" data-case="2">例 2.2（移除）</button>
      <button class="viz-btn" data-case="3">例 2.3</button>
      <button class="viz-btn" data-case="4">例 2.4</button>
    </div>
    <div id="v11-adaptive" class="chart-scroll"></div>
    <div class="viz-readout prose" id="v11a-readout"></div>
    <div class="viz-legend">
      <span class="item"><span class="swatch" style="background:var(--series-1)"></span>H₀¹ 自身组合</span>
      <span class="item"><span class="swatch" style="background:var(--series-2)"></span>H₀² 自身组合</span>
      <span class="item"><span class="swatch" style="background:var(--series-3)"></span>交集（不移除）</span>
      <span class="item"><span class="swatch" style="background:var(--series-4)"></span>交集（移除 H₀¹）</span>
    </div>
  </div>
</div>
<script>
(function () {
  function init() {
    var host = document.getElementById("v11-adaptive");
    if (!host || !window.GSDesign) return;
    var G = window.GSDesign;
    var box = document.getElementById("viz-11-adaptive");
    var ids = ["v11a-p11", "v11a-p21", "v11a-p12", "v11a-p22"];
    var els = ids.map(function (id) { return document.getElementById(id); });
    var outs = ["v11a-p11v", "v11a-p21v", "v11a-p12v", "v11a-p22v"].map(function (id) { return document.getElementById(id); });
    var rm = document.getElementById("v11a-rm");
    var read = document.getElementById("v11a-readout");
    var btns = box.querySelectorAll("button[data-case]");
    var CF = 0.003804;
    var CASES = {
      "1": [0.010, 0.050, 0.020, 0.100, false],
      "2": [0.020, 0.020, 0.300, 0.050, true],
      "3": [0.0015, 0.300, 0.500, 0.500, false],
      "4": [0.010, 0.005, 0.500, 0.001, false]
    };
    function test(a, b) { return a <= CF || a * b <= CF; }
    function f4(v) { return v < 0.001 ? v.toExponential(2) : v.toFixed(6); }
    function draw() {
      var p11 = parseFloat(els[0].value), p21 = parseFloat(els[1].value);
      var p12 = parseFloat(els[2].value), p22 = parseFloat(els[3].value);
      els.forEach(function (e, i) { outs[i].textContent = parseFloat(e.value).toFixed(4); });
      var pI1 = Math.min(1, 2 * Math.min(p11, p21));
      var pI2 = Math.min(1, 2 * Math.min(p12, p22));
      var C11 = p11 * p12, C22 = p21 * p22, CI = pI1 * pI2, CIR = pI1 * p22;
      var own1 = test(p11, p12), own2 = test(p21, p22);
      var intNo = test(pI1, pI2), intRem = test(pI1, p22);
      var removal = rm.checked;
      var h1 = removal ? null : (own1 && intNo);
      var h2 = removal ? (own2 && intRem) : (own2 && intNo);
      host.innerHTML = "";
      var x0 = -5, x1 = 0.3;
      var ch = new G.Chart(host, {
        height: 340,
        margin: { top: 18, right: 42, bottom: 44, left: 168 },
        xLabel: "组合统计量 C（对数刻度）", yLabel: "",
        xDomain: [x0, x1], yDomain: [-0.6, 3.6],
        xTickValues: [-5, -4, -3, -2, -1, 0],
        yTickValues: [0, 1, 2, 3], yGrid: false,
        xFormat: function (v) { return v === 0 ? "1" : "1e" + v; },
        yFormat: function (v) {
          return ["交集（移除 H₀¹）", "交集（不移除）", "H₀² 自身", "H₀¹ 自身"][v] || "";
        }
      });
      ch.setScales([x0, x1], [-0.6, 3.6]).axes();
      var rows = [
        { y: 3, v: C11, color: "var(--series-1)" },
        { y: 2, v: C22, color: "var(--series-2)" },
        { y: 1, v: CI, color: "var(--series-3)" },
        { y: 0, v: CIR, color: "var(--series-4)" }
      ];
      rows.forEach(function (r) {
        var lv = Math.log10(Math.max(r.v, 1e-8));
        ch.rect(x0, r.y - 0.19, lv - x0, 0.38, { color: r.color, opacity: 0.75, radius: 3 });
        var tx = ch.x(lv) + 5;
        var anchor = "start";
        if (tx > 748) { tx = ch.x(lv) - 5; anchor = "end"; }
        ch.text(tx, ch.y(r.y) + 4, f4(r.v), { anchor: anchor, size: 10,
          color: r.v <= CF ? "var(--series-1)" : "var(--ink-2)" });
      });
      ch.vline(Math.log10(CF), { color: "var(--ink-3)", label: "c = 0.003804" });
      var mode = removal ? "移除 H₀¹" : "不移除 H₀¹";
      var parts = [];
      parts.push("pI1 = 2·min(p₁₁,p₂₁) = " + pI1.toFixed(4) +
        "，pI2 = 2·min(p₁₂,p₂₂) = " + pI2.toFixed(4) + "，c = 0.003804。");
      parts.push("H₀¹ 自身 C₁₁ = " + f4(C11) + (own1 ? " ≤ c" : " > c") + "；");
      parts.push("H₀² 自身 C₂₂ = " + f4(C22) + (own2 ? " ≤ c" : " > c") + "；");
      parts.push("交集（不移除）C = " + f4(CI) + (intNo ? " ≤ c" : " > c") + "；");
      parts.push("交集（移除）C = " + f4(CIR) + (intRem ? " ≤ c" : " > c") + "。");
      if (removal) {
        parts.push("当前：" + mode + "，H₀¹ 不检验，H₀² 用移除后的交集 → " + (h2 ? "拒绝" : "保留") + "。");
        parts.push("对照（不移除）：H₀² 的交集用 pI1·pI2，结果为 " + ((own2 && intNo) ? "拒绝" : "保留") + "。");
      } else {
        parts.push("当前：" + mode + "，H₀¹ → " + (h1 ? "拒绝" : "保留") +
          "，H₀² → " + (h2 ? "拒绝" : "保留") + "。");
        parts.push("对照（移除 H₀¹）：H₀² 的交集改用 pI1·p₂₂，结果为 " + ((own2 && intRem) ? "拒绝" : "保留") + "。");
      }
      parts.push("条件错误视角：A(p₁₁) = " + (p11 <= CF ? "1" : f4(CF / p11)) +
        "，p₁₂ = " + p12.toFixed(3) + "。");
      read.textContent = parts.join(" ");
    }
    els.forEach(function (e) { e.addEventListener("input", draw); });
    rm.addEventListener("change", draw);
    btns.forEach(function (b) {
      b.addEventListener("click", function () {
        var c = CASES[b.getAttribute("data-case")];
        if (!c) return;
        els[0].value = c[0]; els[1].value = c[1]; els[2].value = c[2]; els[3].value = c[3];
        rm.checked = c[4];
        btns.forEach(function (x) { x.classList.remove("is-active"); });
        b.classList.add("is-active");
        draw();
      });
    });
    draw();
    host.__redraw = draw;
  }
  if (document.readyState === "loading") document.addEventListener("DOMContentLoaded", init);
  else init();
})();
</script>

<div class="viz" data-viz id="viz-11-fwer">
  <div class="viz-head">
    <p class="viz-title">教程图 11.3　选择设计下的 FWER 与效能</p>
    <p class="viz-sub">教学构造，非原书数据。$G=3$、两阶段、$B=20000$、种子 20261119；比较 naive、自适应闭合（adacl）、不移除闭合（nosel）、Holm、Bonferroni。FWER 是至少拒绝一个真原假设的概率；Power 是至少拒绝一个真备择的概率。</p>
  </div>
  <div class="viz-body">
    <div class="viz-controls">
      <button class="viz-btn is-active" data-k="0">δ=(0,0,0)</button>
      <button class="viz-btn" data-k="1">δ=(2,0,0)</button>
      <button class="viz-btn" data-k="2">δ=(2.5,0,0)</button>
      <button class="viz-btn" data-k="3">δ=(2.5,2.5,0)</button>
    </div>
    <div id="v11-fwer" class="chart-scroll"></div>
    <div class="viz-readout prose" id="v11f-readout"></div>
    <div class="viz-legend">
      <span class="item"><span class="swatch" style="background:var(--series-1)"></span>FWER</span>
      <span class="item"><span class="swatch" style="background:var(--series-2)"></span>Power</span>
      <span class="item"><span class="swatch" style="background:var(--series-4)"></span>α = 0.025</span>
    </div>
  </div>
</div>
<script>
(function () {
  function init() {
    var host = document.getElementById("v11-fwer");
    if (!host || !window.GSDesign) return;
    var G = window.GSDesign;
    var box = document.getElementById("viz-11-fwer");
    var read = document.getElementById("v11f-readout");
    var btns = box.querySelectorAll("button[data-k]");
    var METHODS = ["naive", "adacl", "nosel", "Holm", "Bonf"];
    var DATA = [
      { lab: "δ=(0,0,0)",
        fwer: [0.0644, 0.0239, 0.0150, 0.0241, 0.0241],
        power: null,
        note: "全局原假设：naive 0.0644，约为 α=0.025 的 2.6 倍；自适应闭合 0.0239、Holm 0.0241、Bonferroni 0.0241 都在 α 以内；不移除假设的闭合 0.0150 偏保守。此时没有真备择，Power 无定义，图中只画 FWER。" },
      { lab: "δ=(2,0,0)",
        fwer: [0.0171, 0.0088, 0.0180, 0.0205, 0.0146],
        power: [0.7448, 0.6163, 0.5468, 0.6734, 0.6727],
        note: "δ=(2,0,0)：只有 H₁ 为真备择。FWER 是至少拒绝一个真原假设的概率；naive 0.0171（选择偏差仍在），adacl 0.0088，Holm 0.0205，Bonferroni 0.0146，均 ≤0.025。Power：naive 0.7448 最高，adacl 0.6163，Holm 0.6734；自适应闭合的代价是只检验所选臂，但换来了期中选臂与移除假设的灵活性。" },
      { lab: "δ=(2.5,0,0)",
        fwer: [0.0116, 0.0060, 0.0193, 0.0244, 0.0168],
        power: [0.8935, 0.8260, 0.7864, 0.8732, 0.8730],
        note: "δ=(2.5,0,0)：H₁ 效应更强。Power：naive 0.8935、adacl 0.8260、Holm 0.8732、Bonferroni 0.8730；FWER 都受控。Holm 的 0.0244 已接近 α，说明它在这个配置下几乎用满水平。" },
      { lab: "δ=(2.5,2.5,0)",
        fwer: [0.0027, 0.0021, 0.0217, 0.0219, 0.0081],
        power: [0.9771, 0.9479, 0.9662, 0.9842, 0.9841],
        note: "δ=(2.5,2.5,0)：H₁、H₂ 为真备择，H₃ 为真原假设。Power（至少拒绝一个真备择）：naive 0.9771、adacl 0.9479、Holm 0.9842；FWER：adacl 0.0021、Holm 0.0219。多个强效应时各程序差距缩小。" }
    ];
    function draw(k) {
      var d = DATA[k];
      var onlyF = (k === 0);
      var xmax = onlyF ? 5 : 10;
      var ymax = onlyF ? 0.08 : 1.0;
      host.innerHTML = "";
      var ch = new G.Chart(host, {
        height: 370,
        margin: { top: 38, right: 24, bottom: 62, left: 54 },
        xLabel: "", yLabel: onlyF ? "FWER" : "FWER / Power",
        xDomain: [0, xmax], yDomain: [0, ymax],
        xTickValues: [], yTicks: 5,
        yFormat: function (v) { return v.toFixed(2); }
      });
      ch.setScales([0, xmax], [0, ymax]).axes();
      var groups = onlyF ? [{ off: 0, vals: d.fwer, color: "var(--series-1)" }]
        : [{ off: 0, vals: d.fwer, color: "var(--series-1)" },
           { off: 5, vals: d.power, color: "var(--series-2)" }];
      groups.forEach(function (grp) {
        for (var i = 0; i < grp.vals.length; i++) {
          var v = grp.vals[i];
          var bx = grp.off + i + 0.19;
          ch.rect(bx, 0, 0.62, v, { color: grp.color, opacity: 0.78, radius: 2 });
          ch.text(ch.x(bx + 0.31), ch.y(v) - 11, v.toFixed(3),
            { anchor: "middle", size: 9.5, color: "var(--ink-2)" });
          ch.text(ch.x(bx + 0.31), ch.H - ch.m.bottom + 16, METHODS[i],
            { anchor: "middle", size: 10, color: "var(--ink-2)" });
        }
      });
      ch.line([[0, 0.025], [5, 0.025]], { color: "var(--series-4)", width: 1.5, dash: "5 4" });
      ch.text(ch.x(2.5), 18, "FWER（至少拒绝一个真原假设）",
        { anchor: "middle", size: 11, weight: 600, color: "var(--ink-2)" });
      if (!onlyF) {
        ch.vline(5, { color: "var(--line-strong)" });
        ch.text(ch.x(7.5), 18, "Power（至少拒绝一个真备择）",
          { anchor: "middle", size: 11, weight: 600, color: "var(--ink-2)" });
      }
      read.textContent = d.note;
    }
    btns.forEach(function (b) {
      b.addEventListener("click", function () {
        btns.forEach(function (x) { x.classList.remove("is-active"); });
        b.classList.add("is-active");
        draw(parseInt(b.getAttribute("data-k"), 10));
      });
    });
    draw(0);
    host.__redraw = function () { var active = box.querySelector("button[data-k].is-active"); draw(parseInt(active.getAttribute("data-k"), 10)); };
  }
  if (document.readyState === "loading") document.addEventListener("DOMContentLoaded", init);
  else init();
})();
</script>

## 复算记录

脚本 `code/chapter-11.R` 用 R 4.6.0 + base R 实跑，exit 0，约 1.9 秒。以下为原样输出：

```text
=====================================================================
 chapter-11.R  第 11 章 自适应设计中的多重检验  复算脚本
 教学实现，不是原书代码
=====================================================================

== 0. 环境 ==
R version 4.6.0 (2026-04-24) 
本脚本只用 base R；模拟部分固定种子 20261119

== 1. 闭合原则（G=3，局部 Bonferroni 检验，单侧 alpha=0.025）==
  元素 p 值： 0.004 0.018 0.300 
  交集假设的局部 p 值：
    H0^{1}: 0.0040  <- 拒绝
    H0^{2}: 0.0180  <- 拒绝
    H0^{1,2}: 0.0080  <- 拒绝
    H0^{3}: 0.3000
    H0^{1,3}: 0.0080  <- 拒绝
    H0^{2,3}: 0.0360
    H0^{1,2,3}: 0.0120  <- 拒绝
  元素假设决策： 拒绝 保留 保留 
  与 Holm 对照：
    Holm 调整后拒绝： 拒绝 保留 保留 
    与闭合 + Bonferroni 是否一致： TRUE 
  注：闭合原则允许每个交集用不同检验；用 Bonferroni 时恰为 Holm。

== 2. 自适应闭合检验（G=2，Fisher 组合，单侧 alpha=0.025）==
  Fisher 临界值 c = exp(-chi2_{4,0.975}/2) = 0.003804

  例 2.1（不移除）：p11=0.010, p21=0.050, p12=0.020, p22=0.100
    pI1=0.020, pI2=0.040; C11=0.000200, C22=0.005000, CI=0.000800
    H1: C11<=c 且 CI<=c -> 拒绝；H2: C22<=c 且 CI<=c -> 保留
    条件错误函数核对：A(p11)=c/p11= 0.3804 ，p12=0.020 <= A ->  TRUE 

  例 2.2（在期中移除 H1）：p11=0.020, p21=0.020, p12=0.300, p22=0.050
    H1 自身：C11=0.006000 > c，H1 不拒绝；期中移除之
    H2 的交集条件用 p22：pI1*p22 = 0.002000 <= c -> 拒绝
    若不移除、仍用交集 pI2=0.100：pI1*pI2 = 0.004000 -> 保留
    移除后交集检验更宽（p22 < pI2），这正是 (11.1) 的效能来源。

  例 2.3（期中早期拒绝）：p11=0.0015, p21=0.300
    pI1=0.0030 <= c -> 交集假设期中拒绝，A(pI1)=1；
    p11=0.0015 <= c -> H1 自身也期中拒绝；
    H1: C11=0.000750, CI=0.003000 -> 拒绝（自身与交集都在期中过线）
    H2: H1 的早期拒绝不自动拒绝 H2；H2 仍需自身与交集都显著。
      C22=0.150000, CI=0.003000 -> 保留

  例 2.3b（反例对照）：p11=0.006, p21=0.300
    pI1=0.0120 > c -> 交集未在期中过线；
    H1: C11=0.003000 > c, CI=0.012000 > c -> 保留；
      注意 p11=0.006 若单独检验远小于 0.025，但闭合原则要求交集也显著。
      这正是老话「先看全局」：元素假设被多重性调整「扣住」了。

  例 2.4（交集显著但元素自身不显著）p11=0.010, p21=0.005,
        p12=0.500, p22=0.001
    pI1=0.0100, pI2=0.0020; CI=0.000020 <= c（交集拒绝）
    H1: C11=0.005000 > c -> 保留（闭合不允许仅凭交集拒绝 H1）
    H2: C22=0.000005 <= c 且 CI<=c -> 拒绝
    读法：闭合原则要求元素假设自身也被拒绝；不能只看交集。

== 3. 模拟（G=3，两阶段，教学构造）==
  设计：alpha=0.025，Fisher c=0.003804，期中选 p1 最小的臂，
  第二阶段只检验所选臂；剩余假设按 (11.1) 从交集检验中移除。
  比较：naive（对所选臂用合并 z 的普通检验）、adaptive closed、
        no-selection closure、Holm、Bonferroni。B=20000。

  delta         FWER: naive  adacl  nosel  Holm   Bonf | Power: naive  adacl  nosel  Holm   Bonf
  (0,0,0)         0.0644 0.0239 0.0150 0.0241 0.0241 |  0.0644 0.0239 0.0150 0.0241 0.0241
  (2,0,0)         0.0171 0.0088 0.0180 0.0205 0.0146 |  0.7448 0.6163 0.5468 0.6734 0.6727
  (2.5,0,0)       0.0116 0.0060 0.0193 0.0244 0.0168 |  0.8935 0.8260 0.7864 0.8732 0.8730
  (2.5,2.5,0)     0.0027 0.0021 0.0217 0.0219 0.0081 |  0.9771 0.9479 0.9662 0.9842 0.9841
  读法：全局原假设下 naive 的 FWER 约 0.064，超过 0.025；
        自适应闭合检验约 0.024，控制住；代价是效能低于 naive。
        Holm/Bonferroni 也控制，但自适应闭合允许期中选臂与移除假设。

== 4. 案例 11.1（三臂 vs 对照，期中选臂，教学构造）==
  第一阶段 p： 0.010 0.025 0.400 ；选臂 1（p 最小）
  第一阶段交集 p（Bonferroni）：
    {1}: 0.010
    {2}: 0.025
    {1,2}: 0.020
    {3}: 0.400
    {1,3}: 0.020
    {2,3}: 0.050
    {1,2,3}: 0.030
  第二阶段所选臂 p2 = 0.100
  对 H1 的四条组合检验（(11.1) 的 J 取所有含 1 的集合）：
    J={1}: C = 0.001000 <= c=0.003804
    J={1,2}: C = 0.002000 <= c=0.003804
    J={1,3}: C = 0.002000 <= c=0.003804
    J={1,2,3}: C = 0.003000 <= c=0.003804
  结论： 拒绝 H1 
  拆开看（p2=0.100）：元素自身 C=p11*p2= 0.001000 ；最紧的一条是全局交集 C=pJ1*p2= 0.003000 。
    四条都 <= c，故 H1 拒绝；若最大的一条 > c，闭合原则就不允许拒绝 H1。
    换句话说，多重性调整把「全局交集必须显著」作为元素拒绝的前提。
  若第二阶段 p2=0.020：
    J={1}: C = 0.000200 <= c=0.003804
    J={1,2}: C = 0.000400 <= c=0.003804
    J={1,3}: C = 0.000400 <= c=0.003804
    J={1,2,3}: C = 0.000600 <= c=0.003804
  结论： 拒绝 H1 
  p2 更小，四条余量更大；若把 p2 调到 0.300，元素自身 C=0.0030，
  仍 <= c，但全局交集 C=0.0090 > c，H1 会被保留。

== 4b. 同一组第一阶段 p 值的固定样本 Holm 对照 ==
  若把两阶段当作单次分析（假设 p = p1 用于演示），Holm 的逐步阈值：
    第 1 步：p=0.010 对 0.0083
    第 2 步：p=0.025 对 0.0125
    第 3 步：p=0.400 对 0.0250
  本组数据：p1=0.010 <= 0.00833?  FALSE ；若第一步失败则全部保留。
  自适应闭合检验不要求第一步跨过 Bonferroni 阈值；它用组合函数与
  第一阶段的信息共同判断，因此期中看到强效应时仍有机会最终拒绝。

== 5. 软件说明 ==
  原书第 11 章没有数值算例，也没有 rpact 代码；本脚本的 p 值与模拟
  均为教学构造。实际分析可用 rpact 的 getDesignGroupSequential() 与
  getAnalysisResults() 处理单个假设，多重性需自行按闭合原则组织。
  第 12 章会给出多臂与富集设计的软件示例。

完成。
```

> **复算口径说明**：原书第 11 章没有印出任何数值算例，也没有 rpact 代码。上表的 p 值、组合统计量与模拟结果全部是本讲按闭合原则、Fisher 组合与 (11.1) 独立构造的**教学算例**，不是原书数据，也不是 rpact 输出转录。若要在真实分析中使用，请用经过验证的多重性软件（如 `rpact` 的多臂/富集模块或 `multcomp`）并预注册分析方案。

## 练习

<div class="exercise">
<p><strong>练习 11.1</strong>　写出 FWER 强控制的定义，并说明它与「只在全局原假设下控制」的区别。为什么确证性试验要求强控制？</p>
<details><summary>展开答案</summary>
<p>强控制：对任意真实原假设集合 $\mathcal T\subseteq\{1,\ldots,G\}$，$P(\text{至少拒绝一个 }j\in\mathcal T)\le\alpha$。弱控制只要求 $\mathcal T=\{1,\ldots,G\}$ 时成立。确证性试验中通常只有部分治疗有效；弱控制不能保证「把某个无效治疗判为有效」的概率受控，因此必须强控制。</p>
</details>
</div>

<div class="exercise">
<p><strong>练习 11.2</strong>　$G=3$、$p=(0.004,0.018,0.300)$、局部 Bonferroni、$\alpha=0.025$。写出七个交集 p 值，并按闭合原则判断三个元素假设。</p>
<details><summary>展开答案</summary>
<p>$p_{\{1\}}=0.004$，$p_{\{2\}}=0.018$，$p_{\{1,2\}}=0.008$，$p_{\{3\}}=0.300$，$p_{\{1,3\}}=0.008$，$p_{\{2,3\}}=0.036$，$p_{\{1,2,3\}}=0.012$。$H_0^1$：四个含 1 的交集全拒绝 → 拒绝；$H_0^2$：$\{2,3\}$ 的 0.036 未过线 → 保留；$H_0^3$：$\{3\}$ 的 0.300 未过线 → 保留。</p>
</details>
</div>

<div class="exercise">
<p><strong>练习 11.3</strong>　证明：局部 Bonferroni 下，闭合检验与 Holm 逐步下降程序给出相同的元素决策。</p>
<details><summary>展开答案</summary>
<p>把 p 值排序为 $p_{(1)}\le\cdots\le p_{(G)}$。对第 $k$ 小的假设，其最难的超集是前 $k$ 个最小 p 值组成的集合，局部 p 值为 $k p_{(k)}$。闭合要求所有超集拒绝，即对一切 $k'\le k$ 有 $k'p_{(k')}\le\alpha$，等价于 $p_{(k')}\le\alpha/k'$。这正是 Holm 逐步比较的停止条件；两者都从最小 p 值开始，首次失败即停止，因此决策完全相同。</p>
</details>
</div>

<div class="exercise">
<p><strong>练习 11.4</strong>　$G=2$、Fisher 组合、单侧 $\alpha=0.025$。写出 $H_0^1$ 被拒绝的组合函数条件与条件错误函数条件，并说明 $A(p_{1,1})$ 的形式。</p>
<details><summary>展开答案</summary>
<p>组合函数：$C(p_{1,1},p_{1,2})\le c$ 且 $C(p_{\{1,2\},1},p_{\{1,2\},2})\le c$，其中 $c=0.003804$。条件错误：$p_{1,2}\le A(p_{1,1})$ 且 $p_{\{1,2\},2}\le A(p_{\{1,2\},1})$。Fisher 组合下 $A(p)=1$（$p\le c$），$A(p)=c/p$（$p>c$）。例 2.1 中 $A(0.010)=0.3804$，$p_{1,2}=0.020\le0.3804$。</p>
</details>
</div>

<div class="exercise">
<p><strong>练习 11.5</strong>　例 2.2 中，若不移除 $H_0^1$，$H_0^2$ 能否被拒绝？移除后为什么能？用 (11.1) 解释。</p>
<details><summary>展开答案</summary>
<p>不移除：全局交集用 $p_{\{1,2\},2}=2\min(0.300,0.050)=0.100$，组合 $0.040\times0.100=0.004>c$，$H_0^2$ 不能拒绝。移除 $H_0^1$ 后，$\mathcal E=\{1\}$，$\mathcal J\setminus\mathcal E=\{2\}$，全局交集改用 $p_{2,2}=0.050$，组合 $0.040\times0.050=0.002\le c$，再加上自身 $0.020\times0.050=0.001\le c$，$H_0^2$ 被拒绝。移除让 (11.1) 中的第二阶段 p 值从「两个假设的 Bonferroni 交集 p」换成「单个假设的 p」，因此更小。</p>
</details>
</div>

<div class="exercise">
<p><strong>练习 11.6</strong>　例 2.3 中为什么 $H_0^1$ 能在期中就被拒绝？例 2.3b 只把 $p_{1,1}$ 从 0.0015 改成 0.006，为什么结论变了？</p>
<details><summary>展开答案</summary>
<p>例 2.3：$p_{1,1}=0.0015$ 与 $p_{\{1,2\},1}=0.0030$ 都 $\le c=0.003804$，自身与交集都在期中过线，$A=1$，$H_0^1$ 期中拒绝。例 2.3b：$p_{1,1}=0.006$ 使 $p_{\{1,2\},1}=0.012>c$，交集未过线；虽然自身组合 $0.006\times0.500=0.003\le c$，但闭合要求交集也显著，所以 $H_0^1$ 保留。差别在于**全局交集**是否过线。</p>
</details>
</div>

<div class="exercise">
<p><strong>练习 11.7</strong>　例 2.4 中交集显著但 $H_0^1$ 保留。这违背「交集显著说明至少有一个有效应」吗？</p>
<details><summary>展开答案</summary>
<p>不违背。交集 $\{1,2\}$ 显著只说明「$H_0^1$ 与 $H_0^2$ 至少有一个不真」，并不指定是哪一个。$H_0^1$ 自身组合 $0.010\times0.500=0.005>c$，没有独立证据；$H_0^2$ 自身 $0.005\times0.001=0.000005\le c$，所以效应可归给 $H_0^2$。闭合原则要求每个元素假设「自身 + 所有超集」都显著，正是为了防止把交集信号错误地分配给每个元素。</p>
</details>
</div>

<div class="exercise">
<p><strong>练习 11.8</strong>　案例 11.1 中第二阶段 $p_{1,2}=0.100$ 时 $H_0^1$ 被拒绝；若改成 0.300 则不拒绝。请用 (11.1) 的 $\max$ 解释。</p>
<details><summary>展开答案</summary>
<p>四条组合为 $p_{\mathcal J,1}\times0.100$：$0.001,0.002,0.002,0.003$，最大值 $0.003\le c$，所以拒绝。改成 0.300 后四条为 $0.003,0.006,0.006,0.009$，最大值 $0.009>c$，$\max_{\mathcal J\ni1}C>c$，故不能拒绝。关键是最紧的全局交集 $\{1,2,3\}$：它的第一阶段 p 值 0.030 最大，乘以第二阶段 p 后最先越过临界值。</p>
</details>
</div>

<div class="exercise">
<p><strong>练习 11.9</strong>　模拟中 naive 的 FWER 为 0.0644，自适应闭合为 0.0239。为什么 naive 会膨胀？为什么自适应闭合没有把效能做到和 naive 一样高？</p>
<details><summary>展开答案</summary>
<p>naive 在期中选 p 值最小的臂，再用同一批数据检验它；选择本身利用了随机波动，使被选臂的最终统计量偏大，即使全局无效也会以高于 $\alpha$ 的概率拒绝。自适应闭合把选择纳入检验程序：每个交集都用组合检验，且 (11.1) 取所有含所选臂的交集的最大组合值，等价于对选择偏差做校正，所以 FWER 受控。效能低于 naive 是校正的代价；与 Holm/Bonferroni 相比，它又通过「第二阶段只检验所选臂、并移除其他假设」换回一部分效能。</p>
</details>
</div>

<div class="exercise">
<p><strong>练习 11.10</strong>　有人说：「既然 (11.1) 第二阶段不需要校正 p 值，那多重性校正只在第一阶段做一次就够了。」这句话对吗？</p>
<details><summary>展开答案</summary>
<p>不准确。第二阶段确实不需要「校正后的 p 值」，但 (11.1) 要求对每个含 $s$ 的交集分别做组合检验，并取最大值与 $c$ 比较；这仍然是多重性校正，只是把它放在了「交集层」而不是「元素层」。第一阶段的局部 Bonferroni p 值也只是交集检验的一种选择；若换成别的局部检验，结论可能不同。换句话说，校正没有消失，而是被闭合原则「分散」到各个交集上了。</p>
</details>
</div>

## 英汉术语

| 英文 | 中文 | 备注 |
|---|---|---|
| familywise error rate (FWER) | 族错误率 | 至少拒绝一个真原假设的概率 |
| strong control | 强控制 | 对任意真假配置都 $\le\alpha$ |
| weak control | 弱控制 | 只在全局原假设下控制 |
| closure principle | 闭合原则 | Marcus et al. (1976) |
| closed system of hypotheses | 闭合假设系统 | 全部非空交集 |
| intersection hypothesis | 交集假设 | $H_0^{\mathcal J}=\bigcap_{j\in\mathcal J}H_0^j$ |
| elementary hypothesis | 元素假设 | 单个 $H_0^j$ |
| local level-$\alpha$ test | 局部水平 $\alpha$ 检验 | 每个交集各自的检验 |
| adaptive closed test | 自适应闭合检验 | 闭合 + 组合检验 |
| combination function | 组合函数 | $C(p_1,p_2)$ |
| conditional error function | 条件错误函数 | $A(p_1)$ |
| conditional rejection probability (CRP) | 条件拒绝概率 | 第 6 章 |
| early rejection boundary | 提前拒绝边界 | $\alpha_1$ |
| early non-rejection boundary | 提前不拒绝边界 | $\alpha_0$ |
| hypothesis selection | 假设选择 | 期中选臂/选人群 |
| hypothesis removal | 假设移除 | 第二阶段不再检验 |
| enrichment design | 富集设计 | 期中选亚群或全人群 |
| treatment arm selection | 治疗臂选择 | 多臂试验 |
| many-to-one comparison | 多对一比较 | 多个治疗 vs 一个对照 |
| step-down procedure | 逐步下降程序 | Holm |
| Bonferroni–Holm procedure | Bonferroni–Holm 程序 | 闭合 + Bonferroni |
| adjusted p-value | 校正 p 值 | 与临界值比较的等价量 |
| subset lattice | 子集格 | $2^G-1$ 个非空子集 |
| logical implication | 逻辑蕴含 | $\mathcal J\subseteq\mathcal I$ |
| gatekeeping | 门控 | 按重要性分层的多重性策略 |
| graphical approach | 图形化方法 | Bretz 等的多重性图 |

## 易错点

1. **把「每个假设用 $\alpha$」当成多重性校正**：$G$ 个假设各用 $\alpha$，FWER 会膨胀；必须用 Bonferroni、Holm、闭合等程序。
2. **把弱控制当成强控制**：只在全局原假设下验证过水平，不代表部分假设为真时也受控。
3. **闭合方向搞反**：要拒绝元素假设，必须拒绝**所有包含它的超集**；不是「拒绝它自己就行」。
4. **把交集 p 值当成元素 p 值**：$p_{\{1,2\}}$ 显著只说明「至少一个有效应」，不能分配给每个元素。
5. **忘了交集检验可以不同**：闭合原则允许每个 $\mathcal J$ 用不同检验；全都用 Bonferroni 只是最保守的特例。
6. **以为组合检验之间必须独立**：闭合原则的 FWER 证明只用到「全体真假设的交集」一个检验，不要求各交集独立。
7. **把 $\alpha_1$ 与 $\alpha$ 混用**：$\alpha_1$ 是期中提前拒绝的局部边界，通常远小于 $\alpha$；$A(p_1)=1$ 只在 $p_1\le\alpha_1$ 时成立。
8. **把 $A(p_1)=0$ 当成「保留这个假设」**：它意味着全局交集不能拒绝，按闭合原则**所有**元素假设都不能拒绝，整个试验应因无效停止。
9. **移除假设后仍用旧的交集 p 值**：第二阶段必须用 $p_{\mathcal J\setminus\mathcal E,2}$，不是 $p_{\mathcal J,2}$；这是 (11.1) 的核心。
10. **把 (11.1) 的 $\max$ 写成 $\min$**：要所有含 $s$ 的交集都显著，取最大值与 $c$ 比较；取最小值会严重反保守。
11. **只剩一个假设时还去做第二阶段多重性校正**：此时 (11.1) 化简为 $p_{s,2}$ 直接进组合函数，不需要校正 p 值。
12. **以为「移除」会丢失第一阶段信息**：第一阶段该交集的 p 值仍然参与组合，只是第二阶段的 p 值换成剩余假设的。
13. **把案例 11.1 的 Holm 对照当成公平比较**：Holm 只用了第一阶段 p 值；自适应闭合用了两个阶段。它说明的是信息价值，不是方法优劣。
14. **把模拟中的 naive 高效能当成优点**：naive 的效能是选择偏差「偷来的」，其 FWER 已膨胀到 0.0644。
15. **把 nosel 当成可实施方案**：nosel 假设第二阶段仍检验所有臂，只是为了对照移除机制的效能；实际选臂试验不会再有未选臂的第二阶段数据。
16. **把教学模拟当成原书算例**：原书第 11 章没有数值算例；所有数字都是本讲构造的。

## 原书问题记录

1. **第 11 章没有数值算例，也没有 rpact 代码。** 全章是方法学综述，例子只有 Posch et al. (2005) 与 Brannath et al. (2009b) 的设计描述，没有给出 p 值、边界或模拟。本讲的算例与模拟都是教学构造，不能当作原书数值引用。
2. **图 11.1–11.4 的箭头方向需要结合文字理解。** 图中箭头表示「当前假设被拒绝后，下一个可以检验的假设」，不是因果方向；只看图容易把「超集 → 子集」误读成「子集 → 超集」。
3. **「移除假设后交集检验仍有效」的论证很简短。** 书中用一句话带过「对单个假设的检验对包含它的交集也有效」；本讲补了子集关系与水平论证，但严格的单调性条件仍需读者自己验证。
4. **「整个试验因无效停止」的前提没有展开。** 书中说若全局交集 $p_{\{1,2\},1}\ge\alpha_0$ 则 $H_0^1$ 与 $H_0^2$ 都不能拒绝，实践上应停止；这假定没有其他未纳入该交集的研究目标。若试验还有别的家族，需分别处理。
5. **书中只有 (11.1) 一个编号公式。** 本讲保留 (11.1) 的原编号；$G=2$ 的拒绝条件与移除条件用不编号的展示式，避免与书中编号混淆。
6. **「不同交集可用不同组合函数与停止边界」只在括号里提了一句。** 这在实践中很重要（例如全局交集用保守边界、元素假设用较宽的边界），但书中没有给例子；本讲统一用同一个 $C$ 与 $c$，并在正文明确这是简化。
7. **模拟中的「不移除闭合」不是书中提出的程序。** 它是本讲为了量化移除机制的效能收益而加的对照，不能理解为原书推荐的方法。
8. **案例 11.1 的 Holm 对照容易误导。** 书中没有这个对照；本讲加上它是为了说明「第一阶段 p 值没过 Bonferroni 阈值不等于最终不能拒绝」，但两者信息量不同，不能据此说自适应闭合优于 Holm。
9. **第 11 章没有讨论图形化方法、门控策略与剂量探索。** 这些在第 12 章的应用与案例研究中才出现；本章只给闭合原则与自适应闭合检验的骨架。

## 复习清单

- [ ] 能说出表 11.1 的三类多重性来源与对应技术；
- [ ] 能写出 FWER 强控制的定义；
- [ ] 能写出闭合假设系统与四步操作定义；
- [ ] 能用「全体真假设的交集」证明闭合原则强控制 FWER；
- [ ] 能手算 $G=3$ 的七个交集 p 值与元素决策；
- [ ] 能证明局部 Bonferroni 下闭合 = Holm；
- [ ] 能写出 $G=2$ 自适应闭合检验的组合函数与条件错误函数条件；
- [ ] 能解释 $\alpha_1$、$\alpha_0$ 与 $A(p_1)=1,0$ 的含义；
- [ ] 能说明移除假设后交集检验为什么可以用剩余假设的检验替代；
- [ ] 能写出 (11.1) 及其「只剩一个假设」的化简，并说明 $\max$ 的方向；
- [ ] 能复算例 2.1–2.4 的决策；
- [ ] 能复算案例 11.1 的四条组合检验并解释全局交集最紧；
- [ ] 能解释模拟中 naive 的 FWER 膨胀与自适应闭合的效能代价；
- [ ] 能说出自适应闭合检验相对 Holm/Bonferroni 的效能来源；
- [ ] 能指出本章未覆盖的内容（多臂比较、富集设计、软件）在第 12 章的位置。

## 下一讲预告

第 12 章把本章的骨架放进真实研究情形：**多臂试验的选臂**、**人群富集设计**、**多个终点**，以及软件附录里的实现。你会看到：

- 多对一比较（many-to-one）怎样用 Dunnett 检验或闭合原则组织；
- 富集设计怎样在「全人群」与「亚群」之间分配 $\alpha$；
- 第 10 章的生存终点与本章的多重性怎样在同一个试验里叠加；
- `rpact` 等软件怎样把成组序贯、组合检验与多臂设计串起来。

第 12 章是全书正文的最后一讲；之后是软件附录，本教程把它并入第 12 讲一起讲。

## 自测

<div class="exercise">
<p><strong>自测 1</strong>　用自己的话解释：为什么闭合原则只要求「每个交集各用一个水平 $\alpha$ 的检验」，就能强控制 FWER，而不需要对 $2^G-1$ 个检验做联合校正？</p>
<details><summary>展开答案</summary>
<p>因为对任意真实配置 $\mathcal T$，所有真假设的交集 $H_0^{\mathcal T}$ 也是真的；要拒绝任何一个真假设，闭合规则强制先拒绝 $H_0^{\mathcal T}$。于是「至少拒绝一个真假设」的概率不超过「拒绝 $H_0^{\mathcal T}$」的概率，而后者由该交集的局部水平 $\alpha$ 检验控制。其他交集检验即使相关、即使在某些配置下偏松，也不会出现在这个上界里。关键是不需要对所有交集做联合分布计算。</p>
</details>
</div>

<div class="exercise">
<p><strong>自测 2</strong>　$G=2$、Fisher 组合、$\alpha=0.025$。若 $p_{1,1}=0.020$、$p_{2,1}=0.020$、$p_{1,2}=0.300$、$p_{2,2}=0.050$，不移除 $H_0^1$ 时 $H_0^2$ 能否拒绝？移除后呢？请写出两条组合条件。</p>
<details><summary>展开答案</summary>
<p>$p_{\{1,2\},1}=0.040$，$p_{\{1,2\},2}=2\min(0.300,0.050)=0.100$。不移除：$H_0^2$ 自身 $0.020\times0.050=0.001\le c$，但交集 $0.040\times0.100=0.004>c$，不能拒绝。移除 $H_0^1$ 后，交集改用 $p_{2,2}=0.050$：$0.040\times0.050=0.002\le c$，两条都过线，$H_0^2$ 拒绝。这就是 (11.1) 中 $\mathcal J\setminus\mathcal E$ 的作用。</p>
</details>
</div>

<div class="exercise">
<p><strong>自测 3</strong>　有人说：「自适应闭合检验既然控制了 FWER，就应该在所有情形下都比 Holm 有更高的效能。」这句话哪里不对？</p>
<details><summary>展开答案</summary>
<p>控制 FWER 只保证 I 类错误，不保证效能占优。模拟中 $\delta=(2,0,0)$ 时 Holm 的效能 0.6734 高于自适应闭合的 0.6163；自适应闭合的优势在于允许期中选臂、移除假设、合并人群，并且第二阶段不需要校正 p 值，但它的效能取决于选择规则、组合函数与第二阶段样本量。若选择不准或第二阶段信息不足，效能可能低于固定样本的 Holm。方法选择要看设计目标与假设结构，不能只看「是否控制 FWER」。</p>
</details>
</div>
