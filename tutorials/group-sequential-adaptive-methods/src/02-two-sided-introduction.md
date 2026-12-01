# 第 2 章　双侧检验：引言

> “A principal reason for using a sequential test is to reduce sample size.”
>
> 使用序贯检验的一个主要原因是减少样本量。
>
> —— 原书 §2.6.1，印刷页 30

第 1 章回答了「为什么要在试验中途看数据」。这一章开始回答「看了以后怎么算」：给定 $\alpha$、检验效能、治疗差异 $\delta$ 和方差 $\sigma^2$，如何构造一条能控制总 I 类错误的边界，如何算出每组多少人、最多多少人、期望多少人。本章只处理最干净的情形——两个治疗、正态应答、方差已知、每组样本量相等、信息增量等距；第 3 章会把同一套结构推广到不等信息增量与一般参数模型。

对应原书第 2 章，印刷页 21–45（PDF 46–70）。译本为 `chapter13.html`，标注 145/145 已译；译本中的公式与图以 `[FIGURE]` 占位，本章的公式、表格和数值均已回查英文 PDF。

---

## 学习目标

读完这一讲，你应该能够：

1. 写出两样本固定样本检验的 $Z$ 统计量、拒绝域与样本量公式 (2.3)，并解释每一项的来源；
2. 在 $\sigma^2=4$、$\delta=1$、$\alpha=0.05$、power $=0.9$ 的例子中复算 $n_f=84.1$、取整 85、拒绝阈值 51.1；
3. 写出成组序贯检验的 $Z_k$，并证明在等组、等信息增量下
   \[
   E(Z_k)=\theta\sqrt{I_k},\qquad \operatorname{Corr}(Z_i,Z_j)=\sqrt{I_i/I_j};
   \]
4. 解释为什么每次都用 1.96 会把总 I 类错误抬高；对 $K=5$ 给出精确值 0.1417，而不是只背「会膨胀」；
5. 写出 Pocock 边界的定义方程，说明 $C_P(K,\alpha)$ 为什么随 $K$ 增大，并计算 $K=5,\alpha=0.05$ 的名义显著性水平 0.0158；
6. 写出 O'Brien–Fleming 边界 $c_k=C_B(K,\alpha)\sqrt{K/k}$，并在 $Z$ 尺度、$B$ 尺度与样本和尺度之间自由切换；
7. 用膨胀因子 $R_P,R_B$ 从固定样本量算出成组序贯的最大样本量与组规模，并说明为什么 $m$ 要向上取整；
8. 读懂最大样本量、期望样本量、样本量标准差与完整样本量分布，而不只看一个平均数；
9. 解释「由单个例子推广」的机制：在相同 $K,\alpha$ 与功效要求下，检验的性质只依赖漂移 $d=\theta\sqrt{I_K}$，不分别依赖 $\delta$ 与 $\sigma^2$；
10. 在 Pocock、O'Brien–Fleming、Wang–Tsiatis 与 Haybittle–Peto 之间做有依据的选择，并说明组数 $K$ 的取舍；
11. 识别「早期边界过宽、DSMB 实际上不会遵守」这类设计失败，并在方案会议上提出可执行的停止准则；
12. 对一个给定的四组设计算出最大样本量、期望样本量与关键阶段概率，写出可复算的 R 代码。

---

## 先修检查

这一讲默认你已经掌握以下内容。任何一项不熟，先补 3–5 行，不要直接硬读第 2.6 节。

| 概念 | 在哪讲过 | 一句话回顾 |
|---|---|---|
| 正态分布与分位数 | 基础统计 | $Z\sim N(0,1)$ 时 $P(Z>1.96)=0.025$；$\Phi^{-1}(0.975)=1.96$ |
| 两样本 $Z$ 检验 | 基础统计 | 方差已知时，均值差除以标准误，原假设下近似或精确为标准正态 |
| 功效与样本量 | 基础统计 | power $=1-\beta$ 是备择为真时拒绝 $H_0$ 的概率；样本量随 $\sigma^2/\delta^2$ 增大 |
| 多元正态 | 多元统计 | 线性变换仍正态；联合分布由均值向量与协方差矩阵完全决定 |
| 相关系数 | 基础统计 | $\operatorname{Corr}(X,Y)=\operatorname{Cov}(X,Y)/\{\operatorname{SD}(X)\operatorname{SD}(Y)\}$ |
| 数值积分/递推 | 数值分析 | 一维积分可用 Simpson 法则；多维正态概率可用递推或 `mvtnorm` |
| R 基础 | 任意 R 入门 | 能写函数、用 `uniroot`、画简单曲线、读 `data.frame` |

> **教学补充**：本章的数值结果有两种算法——多维正态积分（`mvtnorm::pmvnorm`）与 B 尺度上的 Armitage 递推。两者在等组、等信息增量下应给出相同答案。本讲的 R 脚本采用后者，因为它把「首次越界」的机制暴露得更清楚，也更容易推广到第 8 章的不等信息增量。

---

## 2.1 两类有效治疗的非方向比较

对应原书 §2.1，印刷页 21–22。

### 2.1.1 什么叫双侧检验

设两种治疗的平均应答分别为 $\mu_A,\mu_B$，定义

\[
\theta=\mu_A-\mu_B.
\]

原假设是「两种治疗没有差异」：

\[
H_0:\theta=0,
\]

双侧备择是「有差异，但不预设方向」：

\[
H_A:\theta\ne 0.
\]

这就是**双侧检验**（two-sided test），也叫**非方向优效性检验**（non-directional superiority test）。它适合比较两种都已被证明有效的治疗，问的是「哪一种更好」，而不是「新药是否优于安慰剂」。原书开篇举了 VA Cooperative Study No. 591（Schnurr et al., 2015）的例子：比较延长暴露疗法（PE）与认知加工疗法（CPT）对创伤后应激障碍的疗效，两种治疗都有效，研究的目标是相对比较。

> **作者观点**：双侧检验并不意味着研究者「没有方向预期」。它只表示假设检验的拒绝域放在两端，拒绝对应「有差异」，差异的方向由 $Z$ 的符号事后判断。若研究只关心一个方向，应使用单侧检验（第 5 章），而不是把双侧检验的 $p$ 值除以 2。

### 2.1.2 错误率与功效

固定样本检验的标准化统计量记为 $Z$。在 $H_0$ 下 $Z$ 关于 0 对称，拒绝域取

\[
|Z|>c.
\]

**I 类错误**是 $H_0$ 为真时错误拒绝：

\[
\alpha=P_{\theta=0}\{|Z|>c\}.
\]

**功效**是 $H_0$ 不成立时拒绝的概率：

\[
\operatorname{power}(\theta)=P_\theta\{|Z|>c\},\qquad \theta\ne0.
\]

功效随 $|\theta|$ 增大。实际设计时，我们只在一个有临床意义的差异 $\delta$ 处提出要求：

\[
P_{\theta=\delta}\{|Z|>c\}=1-\beta,
\]

其中 $\beta$ 是 $\theta=\delta$ 处的 II 类错误。由于对称性，通常也要求在 $\theta=-\delta$ 处有同样的功效。

严格说，双侧检验在 $\theta=\delta$ 时也可能从「负方向」拒绝（$Z<-c$），但对我们关心的 $c$ 与 $\delta$，这个概率极小。原书指出，要求 (2.1) 与 (2.2) 在实际意义上等同；本讲的样本量公式也忽略这一项。第 2.2 节会给出一个数值例子，说明它小到什么程度。

### 2.1.3 本章的范围

本章的假定可以压成四句话：

1. 两个治疗，分别记为 A、B；
2. 应答 $X_{Ai},X_{Bi}$ 相互独立，且
   \[
   X_{Ai}\sim N(\mu_A,\sigma^2),\qquad X_{Bi}\sim N(\mu_B,\sigma^2);
   \]
3. $\sigma^2$ **已知**；
4. 每组受试者人数相等，分析在等规模的新组数据到齐后进行。

这些假定不现实，但它们是「母版」。第 4 章把同样的边界用于配对比较、交叉试验、含协变量的两治疗比较；第 4.6 节处理方差未知的 $t$ 检验；第 16、17 章处理二元与生存数据；第 8 章处理不等且不可预知的信息增量。先把母版算清楚，后面的推广才有参照。

> **教学补充**：为什么从「方差已知」开始？因为此时 $Z$ 的联合分布是精确的多元正态，边界计算没有近似误差。方差未知时，$Z_k$ 的边际是 $t$ 分布，联合分布不再是多元正态；第 4.6 节与第 15 章要单独处理。先把精确情形做好，才能看清哪些性质来自「序贯」，哪些来自「方差估计」。

---

## 2.2 固定样本检验：所有比较的基准

对应原书 §2.2，印刷页 22–23。

### 2.2.1 统计量与分布

设每种治疗分配 $n$ 名受试者。定义

\[
Z=\frac{1}{\sqrt{2n\sigma^2}}
\left(\sum_{i=1}^{n}X_{Ai}-\sum_{i=1}^{n}X_{Bi}\right).
\]

分子是两组样本和之差，分母是它在 $H_0$ 下的标准差。由于

\[
\sum_{i=1}^{n}X_{Ai}-\sum_{i=1}^{n}X_{Bi}
\sim N\!\left(n(\mu_A-\mu_B),\,2n\sigma^2\right),
\]

所以

\[
Z\sim N\!\left(\frac{\theta\sqrt{n}}{\sqrt{2\sigma^2}},\,1\right)
=N\!\left(\theta\sqrt{\frac{n}{2\sigma^2}},\,1\right).
\]

在 $H_0:\theta=0$ 下，$Z\sim N(0,1)$。双侧水平 $\alpha$ 的固定样本检验为

\[
\text{拒绝 }H_0\quad\Longleftrightarrow\quad |Z|>\Phi^{-1}\!\left(1-\frac{\alpha}{2}\right).
\]

当 $\alpha=0.05$ 时，临界值为 $1.96$。

### 2.2.2 样本量公式

在 $\theta=\delta>0$ 处要求功效 $1-\beta$。忽略负方向拒绝的极小概率，需要

\[
P_{\theta=\delta}\{Z>z_{1-\alpha/2}\}=1-\beta,
\]

其中 $z_{1-\alpha/2}=\Phi^{-1}(1-\alpha/2)$。把

\[
Z\sim N\!\left(\delta\sqrt{\frac{n}{2\sigma^2}},\,1\right)
\]

标准化，得到

\[
\delta\sqrt{\frac{n}{2\sigma^2}}-z_{1-\alpha/2}=z_{1-\beta}.
\]

解出 $n$：

\[
\boxed{\;
n_f(\alpha,\beta,\delta,\sigma^2)
=\frac{\left(z_{1-\alpha/2}+z_{1-\beta}\right)^2\,2\sigma^2}{\delta^2}
\;}
\tag{2.3}
\]

这是**每个治疗组**所需的受试者数。实际中要向上取整。

> **教学补充**：式 (2.3) 的结构值得记住。分子里的 $2\sigma^2$ 是两组均值差的标准误平方的「单价」；分母 $\delta^2$ 是希望检测的效应平方；括号里是「显著性水平 + 功效」两个分位数之和。所有固定样本设计都绕不开这三个因子。成组序贯设计不会改变这个基准，只会乘上一个膨胀因子。

### 2.2.3 书中的例子

取

\[
\sigma^2=4,\qquad \delta=1,\qquad \alpha=0.05,\qquad 1-\beta=0.9.
\]

则

\[
n_f=\frac{(1.959964+1.281552)^2\times 2\times 4}{1^2}
=84.0594.
\]

向上取整为每组 85 人，总共 170 人。拒绝域为

\[
\left|\sum_{i=1}^{85}X_{Ai}-\sum_{i=1}^{85}X_{Bi}\right|
\ge 1.96\sqrt{85\times2\times4}
=51.110.
\]

在 $\delta=1$ 处，$Z$ 的均值为

\[
1\times\sqrt{\frac{85}{8}}=3.259,
\]

所以精确功效为

\[
P(|Z|>1.96)
=\Phi(-1.96-3.259)+1-\Phi(1.96-3.259)
=0.9031.
\]

反方向拒绝的概率是 $\Phi(-1.96-3.259)\approx 8.9\times10^{-8}$，确实可以忽略。

> **领域共识**：固定样本量公式给出的是「在 $\delta$ 处刚好达到 $1-\beta$」的样本量；由于取整，实际功效通常略高于目标。若向下取整，实际功效会低于目标，一般不建议。成组序贯设计的组规模 $m$ 也遵循同一原则：向上取整，得到保守设计。

---

## 2.3 成组序贯检验的基本结构

对应原书 §2.3，印刷页 23–24。

### 2.3.1 分组与查看

把受试者分成 $K$ 个规模相等的组，每组中每个治疗各 $m$ 人。第 $k$ 组数据到齐后，用前 $k$ 组累积数据计算

\[
Z_k=\frac{1}{\sqrt{2mk\sigma^2}}
\left(\sum_{i=1}^{mk}X_{Ai}-\sum_{i=1}^{mk}X_{Bi}\right),
\qquad k=1,\ldots,K.
\tag{2.4}
\]

若在某个 $k$ 有 $|Z_k|\ge c_k$，停止并拒绝 $H_0$；若到第 $K$ 次仍未拒绝，则停止并接受 $H_0$。边界 $c_1,\ldots,c_K$ 的选择决定总 I 类错误；组规模 $m$ 由功效要求另行决定。

这里有两个「组」的概念，别混淆：

- **治疗组**：A 与 B；
- **数据组**（group / stage）：按时间顺序的第 $k$ 批数据，每批含 A、B 各 $m$ 人。

原书用「group」指后者。中文里说「第 k 组数据」比「第 k 组」更清楚。

### 2.3.2 典型联合分布：本章的地基

在等组、等信息增量下，$Z_1,\ldots,Z_K$ 的联合分布完全由均值与相关结构决定。对 $k<l$，

\[
\operatorname{Cov}(Z_k,Z_l)
=\frac{\operatorname{Cov}\left(\sum_{i=1}^{mk}X_{Ai}-\sum_{i=1}^{mk}X_{Bi},\;
\sum_{i=1}^{ml}X_{Ai}-\sum_{i=1}^{ml}X_{Bi}\right)}
{\sqrt{2mk\sigma^2}\sqrt{2ml\sigma^2}}.
\]

前 $mk$ 个观测同时出现在两个和中，后 $m(l-k)$ 个只出现在第二个和中；两组治疗相互独立。因此协方差只来自前 $mk$ 个观测：

\[
\operatorname{Cov}(Z_k,Z_l)
=\frac{2mk\sigma^2}{\sqrt{2mk\sigma^2}\sqrt{2ml\sigma^2}}
=\sqrt{\frac{k}{l}}.
\]

又因为

\[
E(Z_k)=\frac{mk(\mu_A-\mu_B)}{\sqrt{2mk\sigma^2}}
=\theta\sqrt{\frac{mk}{2\sigma^2}},
\]

定义**信息水平**

\[
I_k=\frac{mk}{2\sigma^2},
\]

就得到本章反复使用的三条性质：

\[
\boxed{
\begin{gathered}
E(Z_k)=\theta\sqrt{I_k},\qquad
\operatorname{Var}(Z_k)=1,\\
\operatorname{Corr}(Z_k,Z_l)=\sqrt{\frac{I_k}{I_l}}\quad(k<l).
\end{gathered}}
\tag{2.5}
\]

在等组情形 $I_k\propto k$，所以相关系数只取决于阶段编号：

\[
\operatorname{Corr}(Z_k,Z_l)=\sqrt{\frac{k}{l}}.
\]

例如 $K=5$ 时，

\[
\operatorname{Corr}(Z_1,Z_5)=\sqrt{1/5}=0.447,\qquad
\operatorname{Corr}(Z_2,Z_4)=\sqrt{2/4}=0.707.
\]

相邻阶段的相关更高；越靠后的查看，与前面的查看越「像」。

> **作者观点**：原书把 (2.5) 称为**典型联合分布**（canonical joint distribution）。它不是本章的特殊技巧，而是全书的地基：第 3 章证明一般参数模型下的 $Z_k$ 渐近服从这一结构；第 8 章允许 $I_k$ 不等距；第 15 章讨论这一结构从哪里来、何时失效。读懂本章的边界计算，本质上就是读懂「在 $\operatorname{Corr}=\sqrt{I_i/I_j}$ 的多元正态下如何算首次越界概率」。

### 2.3.3 B 尺度：把相关结构变成独立增量

定义

\[
B(t_k)=\sqrt{t_k}\,Z_k,\qquad t_k=\frac{I_k}{I_K}.
\]

在等组情形 $t_k=k/K$，于是

\[
B(t_k)=\sqrt{\frac{k}{K}}Z_k.
\]

关键性质是：**$B(t_1),\ldots,B(t_K)$ 的增量独立**。对 $k<l$，

\[
B(t_l)-B(t_k)
=\sqrt{t_l}Z_l-\sqrt{t_k}Z_k
\]

是第 $k+1$ 到第 $l$ 组数据的线性组合，与 $B(t_1),\ldots,B(t_k)$ 所依赖的前 $k$ 组数据独立。并且

\[
\operatorname{Var}\{B(t_l)-B(t_k)\}=t_l-t_k.
\]

所以 $B(t)$ 是一个标准差为 $\sqrt{t}$ 的布朗运动在离散时间点上的取值。边界在 $B$ 尺度上写成 $b_k=c_k\sqrt{t_k}$。这一变换在 O'Brien–Fleming 边界上尤其有用：它把 $Z$ 尺度上递减的曲线变成一条水平线。

> **教学补充**：B 尺度的「B」常被解释为 Brownian motion，也有人称为「B-value」。本书第 3 章会用 $B(t)=\sqrt{t}Z(t)$ 统一处理不等信息增量；第 8 章的 alpha spending 也在这个尺度上定义。现在先把 $B$ 当作一个坐标变换即可：它不改变检验，只改变我们看边界的角度。

### 2.3.4 多次查看的代价

如果每次查看都沿用固定样本的 1.96，总 I 类错误不是 0.05，而是

\[
P_{H_0}\left(\max_{1\le k\le K}|Z_k|>1.96\right).
\]

由于 $Z_k$ 相关，这个概率不能简单写成 $1-(0.95)^K$。精确计算得到：

| $K$ | 每次 1.96 的实际总 I 类错误 | Bonferroni 校正后的实际总 I 类错误 |
|---:|---:|---:|
| 2 | 0.0831 | 0.0428 |
| 3 | 0.1073 | 0.0384 |
| 5 | 0.1417 | 0.0327 |
| 10 | 0.1934 | 0.0253 |
| 20 | 0.2479 | 0.0186 |

表中「Bonferroni 校正」指每次用 $\alpha/(2K)$ 的双侧水平，即临界值 $\Phi^{-1}(1-\alpha/(2K))$。Bonferroni 保证总错误 $\le\alpha$，但偏保守；实际总错误低于 0.05。Pocock 与 O'Brien–Fleming 边界则恰好把总错误控制在 0.05，不浪费。

> **领域共识**：上表是「重复显著性检验」问题的最基本数量级。临床试验中 5 次查看若都用 1.96，假阳性率约 14%，不是 5%。这也是为什么期中分析必须在方案中预先规定边界，而不能每次看到数据后临时决定。

> **教学补充**：为什么不是 $1-0.95^5=0.226$？因为 $Z_k$ 高度正相关：前一次查看已经「接近显著」时，后一次往往也接近显著。独立假设会高估膨胀；实际 0.1417 介于 0.05 与 0.226 之间。相关性越强（查看越密集），膨胀越接近「一次查看」；相关性越弱（查看间隔越远），越接近独立情形。

---

## 2.4 Pocock 检验：常数边界

对应原书 §2.4，印刷页 24–27。

### 2.4.1 定义

Pocock (1977) 的做法最直接：每次查看用同一个临界值 $C_P(K,\alpha)$，把它选得使总 I 类错误恰好为 $\alpha$：

\[
P_{\theta=0}\left(\max_{1\le k\le K}|Z_k|\ge C_P(K,\alpha)\right)=\alpha.
\tag{2.6}
\]

形式化地：

- 对 $k=1,\ldots,K-1$：若 $|Z_k|\ge C_P$，停止并拒绝 $H_0$；否则继续；
- 对 $k=K$：若 $|Z_K|\ge C_P$，拒绝；否则接受。

由于每次的临界值相同，Pocock 检验是一个**恒定名义显著性水平**的重复显著性检验。名义双侧水平为

\[
\alpha'=2\left[1-\Phi\{C_P(K,\alpha)\}\right].
\]

例如 $K=5,\alpha=0.05$ 时 $C_P=2.413$，所以

\[
\alpha'=2\{1-\Phi(2.413)\}=0.0158.
\]

每次查看的实际显著性水平只有 1.58%，远低于 5%，这样总错误才控制在 5%。

表 2.1 给出 Pocock 常数。这里把 O'Brien–Fleming 的常数 $C_B$ 一并列出，方便对照；两列都来自原书表 2.1 与表 2.3。

| $K$ | Pocock $\alpha=0.01$ | Pocock $0.05$ | Pocock $0.10$ | OBF $\alpha=0.01$ | OBF $0.05$ | OBF $0.10$ |
|---:|---:|---:|---:|---:|---:|---:|
| 1 | 2.576 | 1.960 | 1.645 | 2.576 | 1.960 | 1.645 |
| 2 | 2.772 | 2.178 | 1.875 | 2.580 | 1.977 | 1.678 |
| 3 | 2.873 | 2.289 | 1.992 | 2.595 | 2.004 | 1.710 |
| 4 | 2.939 | 2.361 | 2.067 | 2.609 | 2.024 | 1.733 |
| 5 | 2.986 | 2.413 | 2.122 | 2.621 | 2.040 | 1.751 |
| 6 | 3.023 | 2.453 | 2.164 | 2.631 | 2.053 | 1.765 |
| 7 | 3.053 | 2.485 | 2.197 | 2.640 | 2.063 | 1.776 |
| 8 | 3.078 | 2.512 | 2.225 | 2.648 | 2.072 | 1.786 |
| 9 | 3.099 | 2.535 | 2.249 | 2.654 | 2.080 | 1.794 |
| 10 | 3.117 | 2.555 | 2.270 | 2.660 | 2.087 | 1.801 |
| 11 | 3.133 | 2.572 | 2.288 | 2.665 | 2.092 | 1.807 |
| 12 | 3.147 | 2.588 | 2.304 | 2.670 | 2.098 | 1.813 |
| 15 | 3.182 | 2.626 | 2.344 | 2.681 | 2.110 | 1.826 |
| 20 | 3.225 | 2.672 | 2.392 | 2.695 | 2.126 | 1.842 |

观察两列：

- $K=1$ 时两者都退化为 1.96；
- Pocock 常数随 $K$ 明显上升：查看越多，每次门槛越高，才能把总错误压在 5%；
- OBF 常数随 $K$ 只缓慢上升：从 1.960 到 2.126，因为它的早期边界极宽，主要靠后期「守门」。

### 2.4.2 边界怎么算出来

式 (2.6) 是一个多元正态概率：

\[
\alpha
=1-\int_{-C}^{C}\cdots\int_{-C}^{C}
\phi_{\Sigma}(z_1,\ldots,z_K)\,dz_1\cdots dz_K,
\]

其中 $\Sigma_{ij}=\sqrt{\min(i,j)/\max(i,j)}$。$K$ 较大时，直接数值积分很困难；常用两种方法：

1. **多元正态积分**：用 `mvtnorm::pmvnorm` 或 Genz 算法；
2. **Armitage 递推**：利用 $B(t)$ 的独立增量，把 $K$ 维积分化为一串一维积分。

递推的思路是：设 $f_{k-1}(b)$ 为「到第 $k-1$ 次查看仍未越界」时 $B(t_{k-1})=b$ 的密度。则

\[
f_k(b)=\int_{-c_{k-1}\sqrt{t_{k-1}}}^{c_{k-1}\sqrt{t_{k-1}}}
f_{k-1}(u)\,
\frac{1}{\sqrt{\Delta t}}\phi\!\left(\frac{b-u}{\sqrt{\Delta t}}\right)du,
\]

其中 $\Delta t=t_k-t_{k-1}$。第 $k$ 次查看的停止概率是

\[
P(\text{stop at }k)
=\int_{|u|<c_{k-1}\sqrt{t_{k-1}}}f_{k-1}(u)\,du
-\int_{|b|<c_k\sqrt{t_k}}f_k(b)\,db.
\]

最后把所有阶段的停止概率相加，令其等于 $\alpha$，反解 $C$。本讲的 R 脚本用 Simpson 法则实现这一递推；核心函数只有十几行：

```r
cross_prob <- function(bounds, t, n = 201, drift = 0) {
  # 在 B 尺度上递推，返回首次越界概率
  K <- length(bounds)
  b1 <- bounds[1] * sqrt(t[1])
  x <- seq(-b1, b1, length.out = n)
  dens <- dnorm((x - drift * t[1]) / sqrt(t[1])) / sqrt(t[1])
  for (k in 2:K) {
    dt <- t[k] - t[k - 1]
    bk <- bounds[k] * sqrt(t[k])
    xn <- seq(-bk, bk, length.out = n)
    nd <- numeric(n)
    for (j in seq_len(n)) {
      nd[j] <- simpson(
        dens * dnorm((xn[j] - x - drift * dt) / sqrt(dt)) / sqrt(dt),
        x
      )
    }
    x <- xn; dens <- nd
  }
  1 - simpson(dens, x)
}
```

完整脚本见 `code/chapter-02.R`。它不依赖 `mvtnorm`，只用 base R；实际运行输出与书中的表 2.1、2.3 在显示位数内一致。

> **教学补充**：为什么用 B 尺度而不是 Z 尺度做递推？因为在 B 尺度上增量独立，转移密度是简单的一维正态；在 Z 尺度上，$Z_k$ 与 $Z_{k-1}$ 的相关结构会随阶段变化，递推公式更绕。B 尺度是「把相关结构吸收进时间」的坐标。

### 2.4.3 功效与膨胀因子

边界只决定 I 类错误；组规模 $m$ 由功效决定。定义固定样本量 $n_f$ 如 (2.3)，Pocock 检验的最大样本量为

\[
n_{\max,P}=R_P(K,\alpha,\beta)\,n_f,
\]

其中 $R_P$ 是**膨胀因子**（inflation factor）。每组规模为

\[
m=\frac{R_P(K,\alpha,\beta)\,n_f}{K},
\]

向上取整。表 2.2 给出 $R_P$ 的部分值：

| $K$ | $R_P$, power 0.8 | $R_P$, power 0.9 | $R_B$, power 0.8 | $R_B$, power 0.9 |
|---:|---:|---:|---:|---:|
| 1 | 1.000 | 1.000 | 1.000 | 1.000 |
| 2 | 1.110 | 1.100 | 1.008 | 1.007 |
| 3 | 1.166 | 1.151 | 1.017 | 1.016 |
| 4 | 1.202 | 1.183 | 1.024 | 1.022 |
| 5 | 1.229 | 1.207 | 1.028 | 1.026 |
| 10 | 1.301 | 1.271 | 1.040 | 1.037 |
| 20 | 1.363 | 1.327 | 1.047 | 1.045 |

表中 $R_B$ 是 O'Brien–Fleming 的膨胀因子，下一节解释。这里先记住量级：

- Pocock 的 $R_P$ 在 1.1–1.36 之间，明显大于 1；
- OBF 的 $R_B$ 在 1.00–1.05 之间，几乎不增加最大样本量。

为什么 Pocock 需要更大的最大样本量？因为它的边界在整个试验期间都「比较窄」，早期容易停，但为了在 $\delta$ 处达到同样的总功效，后期必须把样本量堆得更高。OBF 把「拒绝的门槛」集中在后期，后期样本量大、信息多，所以最大样本量接近固定样本。

### 2.4.4 书中的五组例子

仍取 $\sigma^2=4,\delta=1,\alpha=0.05,1-\beta=0.9$。固定样本 $n_f=84.1$。由表 2.2，$R_P(5,0.05,0.1)=1.207$，所以

\[
n_{\max,P}=1.207\times84.1=101.5
\]

每个治疗组。组规模

\[
m=\frac{101.5}{5}=20.3\quad\longrightarrow\quad21.
\]

总最大样本量为 $2\times21\times5=210$。拒绝域写成样本和之差：

\[
\left|\sum_{i=1}^{21k}X_{Ai}-\sum_{i=1}^{21k}X_{Bi}\right|
\ge 2.413\sqrt{21k\times2\times4}
=31.28\sqrt{k}.
\]

注意这个边界随 $\sqrt{k}$ 增长：在样本和尺度上，Pocock 边界是一条平方根曲线。第 2.5.4 节会看到，OBF 在同一条尺度上是一条水平线。

> **作者观点**：原书强调，Pocock 检验的最大样本量 210 比固定样本的 170 高不少，但换来的好处是「当治疗差异很大时，期望样本量更小」。这不是说 Pocock 一定更好，而是说选择取决于你更怕「最坏情形样本量太大」还是更怕「效应很大时停不下来」。

---

## 2.5 O'Brien–Fleming 检验：早期严、后期松

对应原书 §2.5，印刷页 27–30。

### 2.5.1 定义

O'Brien & Fleming (1979) 让名义显著性水平随试验进展而增大：早期极难拒绝，后期接近固定样本。边界形式为

\[
c_k=C_B(K,\alpha)\sqrt{\frac{K}{k}},
\qquad k=1,\ldots,K.
\tag{2.7}
\]

等价地，在 B 尺度上

\[
b_k=c_k\sqrt{\frac{k}{K}}=C_B(K,\alpha),
\]

是一条**水平线**。这就是 OBF 边界最漂亮的性质：在 $Z$ 尺度上它递减，在 $B$ 尺度上它恒定，在样本和尺度上它也是水平的。

$K=5,\alpha=0.05$ 时，$C_B=2.040$，边界序列为

\[
4.562,\;3.226,\;2.634,\;2.281,\;2.040.
\]

对应的名义双侧显著性水平为

\[
\alpha'_1=0.000005,\quad
\alpha'_2=0.0013,\quad
\alpha'_3=0.0084,\quad
\alpha'_4=0.0225,\quad
\alpha'_5=0.0413.
\]

第一次查看要在 $p<0.000005$ 才停，几乎不可能；最后一次的 0.0413 已经接近 0.05。

### 2.5.2 Z 尺度、B 尺度与样本和尺度

同一检验有三种写法，务必能自由切换：

| 尺度 | 坐标 | OBF 边界 | Pocock 边界 |
|---|---|---|---|
| $Z$ 尺度 | $Z_k$ | $c_k=C_B\sqrt{K/k}$，递减 | $c_k=C_P$，恒定 |
| $B$ 尺度 | $B_k=\sqrt{k/K}\,Z_k$ | $b_k=C_B$，水平 | $b_k=C_P\sqrt{k/K}$，递增 |
| 样本和尺度 | $D_k=\sum_A-\sum_B$ | $D_k\ge C_B\sqrt{2mK\sigma^2}$，水平 | $D_k\ge C_P\sqrt{2mk\sigma^2}$，$\sqrt{k}$ 增长 |

样本和尺度的推导：$D_k=Z_k\sqrt{2mk\sigma^2}$，所以 OBF 的拒绝域为

\[
D_k\ge C_B\sqrt{\frac{K}{k}}\sqrt{2mk\sigma^2}
=C_B\sqrt{2mK\sigma^2},
\]

与 $k$ 无关。Pocock 则是

\[
D_k\ge C_P\sqrt{2mk\sigma^2},
\]

随 $\sqrt{k}$ 增长。

> **教学补充**：这三种尺度是同一件事的不同投影。初学时最容易犯的错是「在 Z 尺度上看到 OBF 递减，就以为 OBF 的边界在变宽」；实际上在 B 尺度和样本和尺度上它是恒定的。判断「边界形状」前，先问「在哪个尺度上」。

### 2.5.3 功效与膨胀因子

OBF 的膨胀因子 $R_B$ 已列在表 2.2。书中的五组例子：

\[
n_{\max,B}=R_B(5,0.05,0.1)\times84.1
=1.026\times84.1=86.3
\]

每个治疗组，组规模

\[
m=\frac{86.3}{5}=17.3\quad\longrightarrow\quad18,
\]

总最大样本量 $2\times18\times5=180$。拒绝域在样本和尺度上是

\[
\left|\sum_{i=1}^{18k}X_{Ai}-\sum_{i=1}^{18k}X_{Bi}\right|
\ge 2.040\sqrt{\frac{5}{k}}\sqrt{18k\times2\times4}
=54.74,
\]

与 $k$ 无关。

为什么 OBF 的最大样本量这么接近固定样本？因为它的功效主要来自后期分析：早期边界极宽，几乎不拒绝；后期边界接近 1.96，样本量又已经累积到最大，所以「把样本量用在刀刃上」。代价是：如果治疗效应非常大，OBF 也很难在早期停下来，期望样本量会比 Pocock 高。

> **作者观点**：原书在 §2.5.2 明确说，OBF 在相同功效要求下通常需要更小的组规模。这不是因为 OBF「更聪明」，而是因为它的边界形状把功效集中在后期；Pocock 把一部分「错误预算」花在了早期，早期容易停，但为了补足功效，最大样本量必须更大。

### 2.5.4 书中的五组例子

把 OBF 与 Pocock 并排：

| 项目 | 固定样本 | Pocock | OBF |
|---|---:|---:|---:|
| $n_f$（每治疗组） | 84.1 | 84.1 | 84.1 |
| 膨胀因子 | 1.000 | 1.207 | 1.026 |
| $n_{\max}$（每治疗组） | 85 | 101.5 | 86.3 |
| 组规模 $m$ | — | 21 | 18 |
| 总最大样本量 | 170 | 210 | 180 |
| $K=5,\alpha=0.05$ 的边界 | — | 2.413 恒定 | 4.562, 3.226, 2.634, 2.281, 2.040 |

这张表是本章的「主结果」。接下来第 2.6 节要回答：多出来的样本量换来了什么？什么时候值得？

---

## 2.6 两类检验的性质比较

对应原书 §2.6，印刷页 30–36。

### 2.6.1 比较准则

比较成组序贯检验，不能只看「最大样本量」或「期望样本量」中的某一个。至少要看五个量：

1. **I 类错误**：是否都控制在 $\alpha$；
2. **功效函数**：在 $\delta$ 处是否达到 $1-\beta$，在其他 $\theta$ 处如何；
3. **最大样本量**：最坏情形；
4. **期望样本量**：在 $\theta=0,\pm0.5\delta,\pm\delta,\pm1.5\delta$ 等处；
5. **样本量分布**：标准差、尾部、在最大样本量处停留的概率。

原书还提醒：一旦 $\alpha$ 与 $\beta$ 固定，各检验的功效函数在大部分参数范围内差别不大；真正有区别的是样本量分布。因此第 2.6.2–2.6.3 节把重点放在样本量上。

### 2.6.2 五组例子的完整比较

表 2.5 是书中的核心表。设计为 $K=5,\alpha=0.05$、在 $|\mu_A-\mu_B|=1$ 处 power $=0.9$、$\sigma^2=4$。

| 指标 | $|\theta|$ | 固定样本 | Pocock | OBF |
|---|---:|---:|---:|---:|
| 拒绝概率 | 0.0 | 0.050 | 0.050 | 0.050 |
|  | 0.5 | 0.371 | 0.351 | 0.378 |
|  | 1.0 | 0.903 | 0.910 | 0.912 |
|  | 1.5 | 0.998 | 0.999 | 0.999 |
| 期望样本量 | 0.0 | 170.0 | 204.8 | 178.7 |
|  | 0.5 | 170.0 | 182.3 | 167.9 |
|  | 1.0 | 170.0 | 116.9 | 129.8 |
|  | 1.5 | 170.0 | 70.1 | 94.4 |
| 样本量标准差 | 0.0 | 0.0 | 26.1 | 8.6 |
|  | 0.5 | 0.0 | 50.8 | 24.7 |
|  | 1.0 | 0.0 | 57.9 | 35.5 |
|  | 1.5 | 0.0 | 34.1 | 25.7 |

读法：

- 在 $\theta=0$，两个成组序贯检验的期望样本量都高于固定样本。这是必然的：要接受 $H_0$，它们必须走到最大样本量（Pocock 210，OBF 180）；Pocock 的 204.8 离 210 很近，因为它在 $H_0$ 下有 95.6% 的概率走到最后。
- 在 $|\theta|=0.5$，OBF 的期望样本量 167.9 已经低于固定样本 170；Pocock 仍高于固定样本。
- 在 $|\theta|=1$，两者都大幅低于固定样本：Pocock 116.9，OBF 129.8。Pocock 更省，因为它在早期更容易停。
- 在 $|\theta|=1.5$，Pocock 70.1，OBF 94.4；Pocock 的优势更明显。
- 但 Pocock 的标准差在所有非零 $\theta$ 下都更大：它既可能很早停，也可能走到 210。OBF 的样本量更「稳定」，代价是最大样本量虽小、但早期不容易停。

> **领域共识**：成组序贯检验不是「无脑省样本」。在 $H_0$ 附近，它比固定样本更费；在效应大时，它才省。设计时必须把「最可能出现的效应范围」和「最坏情形」一起考虑。

### 2.6.3 完整样本量分布

表 2.6 给出终止时样本量的完整分布。Pocock 的可能总样本量为 42、84、126、168、210；OBF 为 36、72、108、144、180。

| 设计 | $|\theta|$ | 42 | 84 | 126 | 168 | 210 |
|---|---:|---:|---:|---:|---:|---:|
| Pocock | 0.0 | 0.016 | 0.012 | 0.009 | 0.007 | 0.956 |
|  | 0.5 | 0.055 | 0.071 | 0.075 | 0.076 | 0.723 |
|  | 1.0 | 0.214 | 0.268 | 0.210 | 0.138 | 0.171 |
|  | 1.5 | 0.507 | 0.352 | 0.110 | 0.025 | 0.006 |

| 设计 | $|\theta|$ | 36 | 72 | 108 | 144 | 180 |
|---|---:|---:|---:|---:|---:|---:|
| OBF | 0.0 | 0.000 | 0.001 | 0.008 | 0.017 | 0.974 |
|  | 0.5 | 0.000 | 0.015 | 0.078 | 0.134 | 0.773 |
|  | 1.0 | 0.001 | 0.134 | 0.354 | 0.282 | 0.229 |
|  | 1.5 | 0.010 | 0.472 | 0.415 | 0.089 | 0.013 |

几个值得注意的数字：

- 在 $H_0$ 下，Pocock 有 95.6% 的概率走到 210，OBF 有 97.4% 的概率走到 180。最大样本量不是「极端尾部」，而是「接受 $H_0$ 时的常态」。
- 在 $\theta=\delta$ 时，Pocock 仍有 17.1% 的概率走到 210，OBF 有 22.9% 的概率走到 180。即使效应真实存在，也有相当概率「没有早停」。
- OBF 在 $\theta=1.5\delta$ 时最可能的停止点是 72（47.2%），Pocock 最可能的是 42（50.7%）。这解释了为什么 Pocock 在效应大时期望样本量更低。

用表 2.6 可以手算期望。例如 Pocock 在 $H_0$ 下：

\[
E(N)=42(1\times0.016+2\times0.012+3\times0.009+4\times0.007+5\times0.956)
=204.8.
\]

OBF 在 $H_0$ 下：

\[
E(N)=36(1\times0.000+2\times0.001+3\times0.008+4\times0.017+5\times0.974)
=178.7.
\]

这与表 2.5 一致。

### 2.6.4 最大样本量的现实意义

原书给了一个「罕见病、每年入组 40 例」的例子：

| 设计 | 最大总样本量 | 最长研究时长 |
|---|---:|---:|
| 固定样本 | 170 | 170/40 = 4.25 年 |
| OBF | 180 | 4.5 年 |
| Pocock | 210 | 5.25 年 |

Pocock 的平均样本量在效应大时更低，但最坏情形可能要多等一年。对罕见病或资源受限的研究，这个「最坏情形」可能比「平均省多少」更重要。

更尖锐的情形是：**最大样本量被外部约束固定**。假设最多只能做 170 人（每治疗组 85 人）。此时：

- 固定样本检验在 $\delta=1$ 处 power $=0.903$；
- 五组 OBF 取 $m=17$（总最大 170），power $=0.896$；
- 五组 Pocock 取 $m=17$，power 只有 $0.84$。

也就是说，在同样的最大样本量下，Pocock 牺牲的功效最多。原书提醒：很多临床试验连「保证最低功效」的样本量都难以达到，所以这个差别不能轻看。

> **作者观点**：原书并不认为 Pocock 检验「不好」。它只是指出 Pocock 的适用场景是「效应可能很大、愿意用更高的最大样本量换取早期停止机会」。如果最大样本量是硬约束，OBF 或 Wang–Tsiatis 通常更合适。

### 2.6.5 由单个例子推广：漂移与膨胀因子

表 2.5 只针对 $\delta=1,\sigma^2=4$。为什么它可以代表所有 $\delta,\sigma^2$？因为典型联合分布只依赖一个无量纲的**漂移参数**：

\[
d=\theta\sqrt{I_K}=\theta\sqrt{\frac{mK}{2\sigma^2}}.
\]

在 $\theta=\xi\delta$ 处，

\[
d=\xi\delta\sqrt{\frac{mK}{2\sigma^2}}.
\]

如果两个检验的 $K,\alpha$ 相同，且组规模满足

\[
\frac{m_2}{m_1}=\frac{\sigma_2^2\delta_1^2}{\sigma_1^2\delta_2^2},
\]

那么

\[
\delta_1\sqrt{\frac{m_1K}{2\sigma_1^2}}
=\delta_2\sqrt{\frac{m_2K}{2\sigma_2^2}},
\]

两个检验在 $\theta=\xi\delta_1$ 与 $\theta=\xi\delta_2$ 处的漂移相同，因而 $Z$ 序列的联合分布相同，所有阶段拒绝概率、期望组数、样本量分布的形状都相同。期望样本量只差一个倍数 $m_2/m_1$。

这就是为什么表 2.7/2.8 可以把样本量表示成「固定样本量的百分比」：百分比只依赖 $K,\alpha,\beta$ 与 $\xi=|\theta|/\delta$，不依赖 $\delta,\sigma^2$ 的具体值。实际组规模取整会带来小幅偏离，但不会改变结论。

> **教学补充**：这个「只依赖漂移」的性质是全书最重要的缩放律之一。第 3 章会把它写成 $E(Z_k)=\theta\sqrt{I_k}$、$\operatorname{Corr}=\sqrt{I_i/I_j}$ 的直接推论；第 8 章在不等信息增量下仍然成立，只是 $I_k$ 不再等距。记住：**成组序贯设计的性质由信息量 $I_K$ 与漂移 $d$ 决定，不由「人数」直接决定**。

### 2.6.6 组数 $K$ 怎么选

表 2.7 与 2.8 给出 $\alpha=0.05$、power $=0.9$ 时，Pocock 与 OBF 的最大样本量和期望样本量随 $K$ 的变化。数值是固定样本量 $n_f$ 的百分比。

**Pocock（power 0.9）**

| $K$ | 最大 | $E(N),0$ | $E(N),0.5\delta$ | $E(N),\delta$ | $E(N),1.5\delta$ |
|---:|---:|---:|---:|---:|---:|
| 1 | 100.0 | 100.0 | 100.0 | 100.0 | 100.0 |
| 2 | 110.0 | 108.4 | 100.9 | 77.6 | 59.2 |
| 3 | 115.1 | 112.8 | 102.6 | 72.1 | 48.2 |
| 4 | 118.3 | 115.6 | 104.1 | 69.7 | 43.7 |
| 5 | 120.7 | 117.7 | 105.2 | 68.5 | 41.2 |
| 10 | 127.1 | 123.4 | 109.0 | 66.6 | 36.7 |
| 20 | 132.7 | 128.4 | 112.8 | 66.5 | 34.8 |

**OBF（power 0.9）**

| $K$ | 最大 | $E(N),0$ | $E(N),0.5\delta$ | $E(N),\delta$ | $E(N),1.5\delta$ |
|---:|---:|---:|---:|---:|---:|
| 1 | 100.0 | 100.0 | 100.0 | 100.0 | 100.0 |
| 2 | 100.7 | 100.5 | 98.2 | 85.1 | 63.3 |
| 3 | 101.6 | 101.1 | 96.9 | 79.9 | 61.0 |
| 4 | 102.2 | 101.6 | 96.4 | 76.7 | 57.3 |
| 5 | 102.6 | 101.9 | 96.1 | 75.0 | 54.8 |
| 10 | 103.7 | 102.8 | 95.6 | 71.8 | 50.8 |
| 20 | 104.5 | 103.4 | 95.5 | 70.3 | 48.9 |

读法：

- 从 $K=1$ 到 $K=2$，期望样本量在 $\delta$ 处下降最多：Pocock 从 100 降到 77.6，OBF 从 100 降到 85.1。一次期中分析就拿到大部分收益。
- $K=4$ 或 5 之后，Pocock 在 $\delta$ 处的期望样本量几乎不再下降（68.5→66.6→66.5），最大样本量却继续上升（120.7→127.1→132.7）。所以 Pocock 取超过约 5 组，收益很小、代价不小。
- OBF 在 $1.5\delta$ 处随 $K$ 继续下降（54.8→50.8→48.9），最大样本量只从 102.6 升到 104.5。OBF 取到 10 组是合理的。
- 在原书表 2.7/2.8 的完整版本里，Pocock 在 $K=20$ 时最大样本量已到 132.7%，而 OBF 只有 104.5%。这就是「Pocock 不宜多组」的量化依据。

> **作者观点**：原书建议，OBF 可以考虑多达 10 组；Pocock 超过约 5 组「几乎没有理由」。这不是数学定理，而是「边际收益 vs 期中分析成本」的工程判断。若期中分析几乎免费、且你非常在意大效应时的早期停止，Pocock 多几组也不是不能做；但要把最大样本量和样本量方差一起摆上桌。

### 2.6.7 早期边界太宽，DSMB 可能不遵守

OBF 的第一次边界极宽。以 $\alpha=0.05$ 的四阶段 OBF 为例，第一次临界值为 4.048，对应双侧 $p<0.0001$。如果样本量足够大，模型假设可靠，DSMB 在第一次分析看到 $Z_1=4$ 时，可能出于伦理或科学怀疑而希望停止——尽管按 OBF 边界还没有越界。

这时会出现一个尴尬局面：**方案写的停止规则与 DSMB 实际会做的事不一致**。如果 DSMB 在 $Z=4$ 时停了，总 I 类错误就不再是 0.05；如果它强迫自己不停，又可能违背伦理直觉。原书的建议是：在 DSMB 看到任何数据之前、在 DSMB 与申办方之间设立防火墙之前，开一次「启动会议」，讨论：

- 哪些情况下 DSMB 会难以同意继续；
- 早期边界是否要放宽（例如改用 Pocock 或 Wang–Tsiatis $\Delta\approx0.25$）；
- 哪些安全性信号可以触发独立于疗效边界的停止。

> **领域共识**：停止规则不只是统计问题，也是治理问题。一个在纸上控制 $\alpha$、但在现实中不会被遵守的边界，不是好设计。第 10 章还会讨论「未预先规定的查看」如何破坏推断。

---

## 2.7 其他检验程序：在 Pocock 与 OBF 之间调节

对应原书 §2.7，印刷页 37–44。

### 2.7.1 Wang–Tsiatis 族

Wang & Tsiatis (1987) 提出一族边界：

\[
c_k=C_{WT}(K,\alpha,\Delta)\left(\frac{k}{K}\right)^{\Delta-1/2},
\qquad k=1,\ldots,K.
\tag{2.8}
\]

参数 $\Delta$ 控制形状：

- $\Delta=0.5$：指数为 0，$c_k=C_{WT}$，退化为 **Pocock**；
- $\Delta=0$：指数为 $-1/2$，$c_k=C_{WT}\sqrt{K/k}$，退化为 **OBF**；
- $0<\Delta<0.5$：介于两者之间。

原书为了统一记号，采用了与 Wang & Tsiatis 原文不同的参数化；$\Delta$ 的作用不变。表 2.9 给出 $\alpha=0.05$ 的设计常数：

| $K$ | $\Delta=0.1$ | $\Delta=0.25$ | $\Delta=0.4$ |
|---:|---:|---:|---:|
| 1 | 1.960 | 1.960 | 1.960 |
| 2 | 1.994 | 2.038 | 2.111 |
| 3 | 2.026 | 2.083 | 2.186 |
| 4 | 2.050 | 2.113 | 2.233 |
| 5 | 2.068 | 2.136 | 2.267 |
| 6 | 2.083 | 2.154 | 2.292 |
| 10 | 2.120 | 2.199 | 2.355 |
| 20 | 2.162 | 2.248 | 2.423 |

书中的五组例子，$\Delta=0.25$：

\[
C_{WT}(5,0.05,0.25)=2.136,
\]

边界序列为

\[
3.194,\;2.686,\;2.427,\;2.259,\;2.136.
\]

与 OBF 的 $4.562,3.226,2.634,2.281,2.040$ 相比，前两次边界明显降低，最后一次只略微升高。这正是「折中」：早期不那么极端，后期仍接近固定样本。

膨胀因子 $R_{WT}(5,0.05,0.1,0.25)=1.066$，所以

\[
n_{\max}=1.066\times84.1=89.7
\]

每个治疗组，组规模 $m=89.7/5=17.9$，向上取整 18，总最大样本量 180。与 OBF 相同，但边界形状更温和。

表 2.10 给出 $R_{WT}$ 的部分值；例如 $K=5$、power 0.9 时，$\Delta=0.1,0.25,0.4$ 的 $R_{WT}$ 分别为 1.037、1.066、1.129。$\Delta$ 越大，越接近 Pocock，最大样本量越大，但在大效应处的期望样本量越小。

> **作者观点**：原书在 §2.8 明确推荐 $\Delta\approx0.25$ 的 Wang–Tsiatis 检验，认为它「早期边界较宽但不过分极端」，兼具 Pocock 的低期望样本量与 OBF 的低最大样本量。这是作者偏好，不是唯一正确答案；若监管或 DSMB 更看重早期停止，$\Delta=0.4$ 也合理。

### 2.7.2 Haybittle–Peto 检验

Haybittle (1971) 与 Peto et al. (1976) 提出一种极简规则：

- 对 $k<K$，只有 $|Z_k|\ge3$ 才拒绝 $H_0$；
- 对 $k=K$，用 $C_{HP}(K,\alpha)$ 作为最终临界值，使总 I 类错误恰好为 $\alpha$。

形式化地，

\[
c_1=\cdots=c_{K-1}=3,\qquad c_K=C_{HP}(K,\alpha).
\tag{2.9}
\]

表 2.13 给出 $\alpha=0.05$ 的 $C_{HP}$ 与 $R_{HP}$：

| $K$ | $C_{HP}$ | $R_{HP}$, power 0.8 | $R_{HP}$, power 0.9 |
|---:|---:|---:|---:|
| 1 | 1.960 | 1.000 | 1.000 |
| 2 | 1.967 | 1.003 | 1.003 |
| 3 | 1.975 | 1.007 | 1.007 |
| 4 | 1.983 | 1.011 | 1.010 |
| 5 | 1.990 | 1.015 | 1.014 |
| 10 | 2.021 | 1.033 | 1.030 |
| 20 | 2.068 | 1.061 | 1.055 |

Haybittle–Peto 的特点是：

- 早期几乎不可能停（$|Z|\ge3$ 对应双侧 $p\approx0.0027$）；
- 最终临界值非常接近 1.96，所以最终分析几乎就是固定样本分析；
- 最大样本量只比固定样本高 0–6%；
- 期望样本量的节省不如 Pocock/OBF，但在大效应处可能比 OBF 更低（因为 $c=3$ 没有 OBF 前几次那么极端）。

原书指出，Haybittle–Peto 特别适合两类场景：

1. **行政性分析**（administrative analyses）：监查委员会定期开会，审查入组、依从性、数据质量，但不一定想停；方案需要一个「形式上的停止规则」来满足监管要求。$c=3$ 的规则几乎不影响后续分析。
2. **安全性或次要终点的监查**：主要终点是疗效，但伦理上必须在毒性过高时停止。可以对安全性变量单独使用 Haybittle–Peto 规则。

> **教学补充**：Haybittle–Peto 的 $c=3$ 是一个「约定」，不是从 $\alpha=0.05$ 推导出来的。若 $K\ge7$，前 6 次都用 3，在 $H_0$ 下第 6 次或之前拒绝的概率已经是 0.0107，所以无法把总 I 类错误压到 0.01。原书因此只讨论 $\alpha=0.05$ 的情形。用 $c=3$ 时，最终临界值必须重新计算，不能直接用 1.96。

### 2.7.3 边界形状一图看清

原书图 2.3 把 $K=10,\alpha=0.05$ 的四条边界画在一起：

- Pocock：恒定 $c_k=2.555$；
- OBF：从约 6.6 降到 2.087；
- Haybittle–Peto：前 9 次为 3，最后一次 2.021；
- Wang–Tsiatis $\Delta=0.25$：从约 3.9 平滑降到 2.199。

下面这张交互图把同一组边界做成可调 $K$ 与可切换尺度的版本。先预测：当 $K$ 增大时，Pocock 的常数边界会上升还是下降？OBF 的第一边界会变得更极端还是更温和？再把尺度从 $Z$ 切到 $B$，看哪条线变成水平。

```html
<div class="viz" data-viz id="viz-02-boundaries">
  <div class="viz-head">
    <p class="viz-title">图 2.1　四类双侧成组序贯检验的边界（教学重绘）</p>
    <p class="viz-sub">α = 0.05，双侧，等组、等信息增量。数据由本章 R 脚本的同一递推在浏览器内实时计算；不是原书图，也不是模拟。原书图 2.1–2.3 分别对应 Pocock、OBF 与四类边界的比较。</p>
  </div>
  <div class="viz-body">
    <div class="viz-controls">
      <div class="ctl">
        <label for="v2-k">组数 K <output id="v2-k-out">5</output></label>
        <input type="range" id="v2-k" min="2" max="20" step="1" value="5">
      </div>
      <div class="ctl">
        <label for="v2-scale">纵轴尺度</label>
        <select id="v2-scale">
          <option value="z">Z 尺度 c_k</option>
          <option value="b">B 尺度 c_k√(k/K)</option>
        </select>
      </div>
    </div>
    <p class="viz-scroll-hint">窄屏可左右滑动查看完整图</p>
    <div id="v2-bound" class="chart-scroll"></div>
    <div class="viz-readout prose" id="v2-readout"></div>
    <div class="viz-legend">
      <span class="item"><span class="swatch" style="background:var(--series-1)"></span>Pocock</span>
      <span class="item"><span class="swatch" style="background:var(--series-2)"></span>O'Brien–Fleming</span>
      <span class="item"><span class="swatch" style="background:var(--series-3)"></span>Wang–Tsiatis Δ=0.25</span>
      <span class="item"><span class="swatch" style="background:var(--series-4)"></span>Haybittle–Peto</span>
    </div>
  </div>
</div>
<script>
(function () {
  function init() {
    var host = document.getElementById("v2-bound");
    if (!host || !window.Sequential) return;
    var S = window.Sequential;
    var kEl = document.getElementById("v2-k");
    var scaleEl = document.getElementById("v2-scale");
    var kOut = document.getElementById("v2-k-out");
    var read = document.getElementById("v2-readout");

    function pfmt(p) {
      return p < 1e-3 ? p.toExponential(1) : p.toFixed(4);
    }

    function draw() {
      var K = +kEl.value;
      var scale = scaleEl.value;
      kOut.textContent = K;
      var t = S.equalTimes(K);
      var cp = S.pocockBoundary(K, 0.05, t, 101);
      var ob = S.obfBoundary(K, 0.05, t, 101);
      var wt = S.wangTsiatisBoundary(K, 0.05, 0.25, t, 101);
      var hp = S.haybittlePetoBoundary(K, 0.05, t, 101);
      var series = [
        { name: "Pocock", color: "var(--series-1)", b: new Array(K).fill(cp) },
        { name: "O'Brien–Fleming", color: "var(--series-2)", b: ob.bounds },
        { name: "Wang–Tsiatis Δ=0.25", color: "var(--series-3)", b: wt.bounds },
        { name: "Haybittle–Peto", color: "var(--series-4)", b: hp.bounds }
      ];
      if (scale === "b") {
        series.forEach(function (s) {
          s.b = s.b.map(function (c, i) { return c * Math.sqrt(t[i]); });
        });
      }
      var ys = [];
      series.forEach(function (s) { s.b.forEach(function (v) { ys.push(v); }); });
      var yMax = Math.max.apply(null, ys) + 0.45;
      var yMin = scale === "z" ? 1.5 : 0;
      var ticks = [];
      if (K <= 10) {
        for (var i = 1; i <= K; i++) ticks.push(i);
      } else {
        [1, 5, 10, 15, 20].forEach(function (v) { if (v <= K) ticks.push(v); });
        if (ticks[ticks.length - 1] !== K) ticks.push(K);
      }
      var chart = new S.Chart(host, {
        height: 330,
        xLabel: "分析阶段 k",
        yLabel: scale === "z" ? "临界值 c_k（Z 尺度）" : "边界 c_k√(k/K)（B 尺度）",
        xDomain: [1, K],
        yDomain: [yMin, yMax],
        xTickValues: ticks,
        xFormat: function (v) { return String(Math.round(v)); },
        yTicks: 5
      });
      chart.setScales(ticks, [yMin, yMax]).axes();
      series.forEach(function (s) {
        chart.line(s.b.map(function (v, i) { return [i + 1, v]; }),
          { color: s.color, width: 2.2 });
        chart.dots(s.b.map(function (v, i) { return [i + 1, v]; }),
          { color: s.color, r: 3.2 });
      });
      if (scale === "z") {
        chart.hline(1.96, { color: "var(--ink-3)", dash: "5 5" });
        chart.label(1.25, 1.96, "固定样本 1.96", { dy: -8 });
      }
      var lines = series.map(function (s) {
        return "<li>" + s.name + "：c₁ = <b>" + s.b[0].toFixed(3) +
          "</b>，c_K = <b>" + s.b[K - 1].toFixed(3) + "</b></li>";
      }).join("");
      var note = scale === "z"
        ? "Z 尺度上，OBF 从 " + ob.bounds[0].toFixed(2) + " 降到 " +
          ob.bounds[K - 1].toFixed(2) + "；Pocock 恒为 " + cp.toFixed(3) + "。"
        : "B 尺度上，OBF 恒为 C_B = " + ob.C.toFixed(3) +
          "；Pocock 从 " + (cp / Math.sqrt(K)).toFixed(3) + " 升到 " + cp.toFixed(3) + "。";
      read.innerHTML = "<p><b>K = " + K + "</b>，α = 0.05（双侧）。" + note + "</p><ul>" +
        lines + "</ul><p>名义双侧显著性：Pocock 每次 α′ = <b>" +
        pfmt(2 * (1 - S.pnorm(cp))) + "</b>；OBF 从 <b>" +
        pfmt(2 * (1 - S.pnorm(ob.bounds[0]))) + "</b> 升到 <b>" +
        pfmt(2 * (1 - S.pnorm(ob.bounds[K - 1]))) + "</b>。</p>";
    }
    kEl.addEventListener("input", draw);
    scaleEl.addEventListener("change", draw);
    draw();
  }
  (window.__viz = window.__viz || []).push(init);
})();
</script>
```

> **读图任务**：把 $K$ 从 5 拉到 10，观察 Pocock 常数从 2.413 升到 2.555，OBF 的 $C_B$ 从 2.040 升到 2.087，而 OBF 的第一边界从 4.56 升到 6.60。再把尺度切到 B：OBF 变成水平线，Pocock 变成上升的 $\sqrt{t}$ 曲线。这个切换是本章最值得练熟的动作。

### 2.7.4 组数选择的样本量视角

下图把表 2.7/2.8 的 power 0.9 部分画出来。它回答一个实际问题：如果我已经决定用 Pocock 或 OBF，$K$ 取多少？

```html
<div class="viz" data-viz id="viz-02-samplesize">
  <div class="viz-head">
    <p class="viz-title">图 2.2　组数 K 与样本量：最大、期望与尾部</p>
    <p class="viz-sub">原书表 2.7/2.8 的 power 0.9 部分，α = 0.05；纵轴是占固定样本量 n_f 的百分比。数据为原书数值转录，不是模拟；K 只取表中列出的值，读数在相邻表值之间线性插值。</p>
  </div>
  <div class="viz-body">
    <div class="viz-controls">
      <div class="ctl">
        <label for="v2-family">检验类型</label>
        <select id="v2-family">
          <option value="P">Pocock</option>
          <option value="O">O'Brien–Fleming</option>
        </select>
      </div>
      <div class="ctl">
        <label for="v2-kidx">组数 K <output id="v2-kidx-out">5</output></label>
        <input type="range" id="v2-kidx" min="0" max="7" step="1" value="4">
      </div>
    </div>
    <p class="viz-scroll-hint">窄屏可左右滑动查看完整图</p>
    <div id="v2-size" class="chart-scroll"></div>
    <div class="viz-readout prose" id="v2-size-readout"></div>
    <div class="viz-legend">
      <span class="item"><span class="swatch" style="background:var(--series-2)"></span>最大样本量</span>
      <span class="item"><span class="swatch" style="background:var(--series-4)"></span>E(N) at θ=0</span>
      <span class="item"><span class="swatch" style="background:var(--series-3)"></span>E(N) at 0.5δ</span>
      <span class="item"><span class="swatch" style="background:var(--series-1)"></span>E(N) at δ</span>
      <span class="item"><span class="swatch" style="background:var(--series-5)"></span>E(N) at 1.5δ</span>
    </div>
  </div>
</div>
<script>
(function () {
  function init() {
    var host = document.getElementById("v2-size");
    if (!host || !window.Sequential) return;
    var S = window.Sequential;
    var famEl = document.getElementById("v2-family");
    var kEl = document.getElementById("v2-kidx");
    var kOut = document.getElementById("v2-kidx-out");
    var read = document.getElementById("v2-size-readout");
    var KS = [1, 2, 3, 4, 5, 10, 15, 20];
    var DATA = {
      P: {
        max: [100.0, 110.0, 115.1, 118.3, 120.7, 127.1, 130.5, 132.7],
        e0:  [100.0, 108.4, 112.8, 115.6, 117.7, 123.4, 126.4, 128.4],
        e05: [100.0, 100.9, 102.6, 104.1, 105.2, 109.0, 111.2, 112.8],
        e1:  [100.0, 77.6, 72.1, 69.7, 68.5, 66.6, 66.4, 66.5],
        e15: [100.0, 59.2, 48.2, 43.7, 41.2, 36.7, 35.4, 34.8]
      },
      O: {
        max: [100.0, 100.7, 101.6, 102.2, 102.6, 103.7, 104.2, 104.5],
        e0:  [100.0, 100.5, 101.1, 101.6, 101.9, 102.8, 103.2, 103.4],
        e05: [100.0, 98.2, 96.9, 96.4, 96.1, 95.6, 95.5, 95.5],
        e1:  [100.0, 85.1, 79.9, 76.7, 75.0, 71.8, 70.8, 70.3],
        e15: [100.0, 63.3, 61.0, 57.3, 54.8, 50.8, 49.5, 48.9]
      }
    };

    function draw() {
      var fam = famEl.value;
      var idx = +kEl.value;
      var K = KS[idx];
      var d = DATA[fam];
      kOut.textContent = K;
      var series = [
        { name: "最大样本量", color: "var(--series-2)", y: d.max },
        { name: "E(N) at 0", color: "var(--series-4)", y: d.e0 },
        { name: "E(N) at 0.5δ", color: "var(--series-3)", y: d.e05 },
        { name: "E(N) at δ", color: "var(--series-1)", y: d.e1 },
        { name: "E(N) at 1.5δ", color: "var(--series-5)", y: d.e15 }
      ];
      var chart = new S.Chart(host, {
        height: 330,
        xLabel: "组数 K",
        yLabel: "占固定样本量的百分比",
        xDomain: [1, 20],
        yDomain: [30, 140],
        xTickValues: KS,
        xFormat: function (v) { return String(Math.round(v)); },
        yTicks: 6
      });
      chart.setScales(KS, [30, 140]).axes();
      series.forEach(function (s) {
        chart.line(KS.map(function (k, i) { return [k, s.y[i]]; }),
          { color: s.color, width: 2.2 });
        chart.dots(KS.map(function (k, i) { return [k, s.y[i]]; }),
          { color: s.color, r: 3.2 });
      });
      chart.hline(100, { color: "var(--ink-3)", dash: "5 5", label: "固定样本 = 100%" });
      read.innerHTML = "<p><b>" + (fam === "P" ? "Pocock" : "O'Brien–Fleming") +
        "</b>，K = <b>" + K + "</b>：最大样本量 <b>" + d.max[idx].toFixed(1) +
        "%</b>；E(N) 在 θ=0 为 <b>" + d.e0[idx].toFixed(1) +
        "%</b>，在 0.5δ 为 <b>" + d.e05[idx].toFixed(1) +
        "%</b>，在 δ 为 <b>" + d.e1[idx].toFixed(1) +
        "%</b>，在 1.5δ 为 <b>" + d.e15[idx].toFixed(1) + "%</b>。</p>";
    }
    famEl.addEventListener("change", draw);
    kEl.addEventListener("input", draw);
    draw();
  }
  (window.__viz = window.__viz || []).push(init);
})();
</script>
```

> **读图任务**：固定 Pocock，把 K 从 5 拉到 20：最大样本量从 120.7% 升到 132.7%，但 $E(N)$ 在 $\delta$ 处只从 68.5% 降到 66.5%。这就是「多组收益递减」。再切到 OBF：最大样本量只从 102.6% 升到 104.5%，而 $E(N)$ 在 $1.5\delta$ 处从 54.8% 降到 48.9%。两种检验的取舍一目了然。

---

## 2.8 结论与方案检查清单

对应原书 §2.8，印刷页 45。

本章的主线可以压成四步：

1. 固定样本给出基准 $n_f$；
2. 成组序贯边界由典型联合分布算出，Pocock 是常数边界，OBF 是 $1/\sqrt{t}$ 边界；
3. 最大样本量 = 膨胀因子 $\times n_f$，组规模 $m$ 向上取整；
4. 用最大样本量、期望样本量、样本量分布和 DSMB 的可接受性共同选设计。

原书在结论里给出几条明确的作者判断：

- Wang–Tsiatis $\Delta\approx0.25$ 是很好的折中；
- Pocock 适合效应大、愿意承担更高最大样本量的场景；
- OBF 适合最大样本量敏感、愿意接受早期不易停的场景；
- 如果 DSMB 在早期看到高 $Z$ 值就会停，OBF 的极宽早期边界可能不现实，应在启动会议上重新讨论；
- 允许提前接受 $H_0$ 可以进一步降低 $\theta$ 接近 0 时的期望样本量，这是第 6 章的主题。

> **教学补充**：把本章的方法用到真实方案时，建议按下面的顺序检查，而不是先问「用 Pocock 还是 OBF」：
>
> 1. **终点与信息**：主要终点是什么？信息量 $I_k$ 由什么驱动（入组人数、事件数、随访时间）？
> 2. **效应尺度**：$\delta$ 是多少？是否与临床意义一致？
> 3. **错误率**：单侧还是双侧？$\alpha$ 是多少？是否有多重性？
> 4. **最大样本量**：资源、时间、罕见病入组速度允许的上限是多少？
> 5. **期中分析次数**：$K$ 取多少？每次分析的成本与可行性？
> 6. **边界类型**：Pocock、OBF、WT、HP，还是 alpha spending（第 8 章）？
> 7. **治理**：DSMB 会不会遵守边界？如果不会，应该改边界还是改治理？
>
> 这七问的顺序很重要。先算边界再问「样本量够不够」通常已经太晚。

---

## 案例：一项四组设计的方案比较（教学构造）

下面的试验是**教学构造，不是原书试验，也不是真实试验**。所有数字只用于说明方法，不构成设计建议。

### 方案摘要

| 项目 | 设定 |
|---|---|
| 设计 | 两组、平行、1:1、优效性 |
| 主要终点 | 连续应答，近似正态 |
| 共同标准差 | $\sigma=1.2$，即 $\sigma^2=1.44$ |
| 目标差异 | $\delta=0.5$ |
| 错误率 | 双侧 $\alpha=0.05$ |
| 功效 | $1-\beta=0.9$ |
| 期中分析 | $K=4$，等组、等信息增量 |
| 候选设计 | Pocock、OBF、Wang–Tsiatis $\Delta=0.25$、Haybittle–Peto |

### 问题 1：固定样本需要多少人？

由 (2.3)：

\[
n_f=\frac{(1.959964+1.281552)^2\times2\times1.44}{0.5^2}
=121.05
\]

每个治疗组。固定样本取整为每组 122，总共 244。

### 问题 2：四种设计的最大样本量与组规模

用表 2.2/2.4/2.10/2.13 的膨胀因子（$K=4$，$\alpha=0.05$，power $=0.9$）：

| 设计 | $R$ | $n_{\max}$ 每臂 | $m$ | 总最大样本量 |
|---|---:|---:|---:|---:|
| Pocock | 1.183 | 143.2 | 36 | 288 |
| OBF | 1.022 | 123.7 | 31 | 248 |
| WT $\Delta=0.25$ | 1.059 | 128.2 | 33 | 264 |
| Haybittle–Peto | 1.010 | 122.3 | 31 | 248 |

注意：$m$ 是向上取整的，所以实际最大样本量略高于 $R n_f$ 的原始乘积。

### 问题 3：期望样本量如何？

用本章的 R 脚本（漂移按实际 $m$ 计算）：

| 设计 | $E(N)$, $\theta=0$ | $E(N)$, $0.5\delta$ | $E(N)$, $\delta$ | $E(N)$, $1.5\delta$ |
|---|---:|---:|---:|---:|
| Pocock | 281.4 | 253.1 | 169.3 | 105.9 |
| OBF | 246.4 | 233.8 | 186.1 | 138.8 |
| WT $\Delta=0.25$ | 260.9 | 241.4 | 177.2 | 120.6 |
| Haybittle–Peto | 247.1 | 239.9 | 196.9 | 130.2 |

读法：

- 在 $H_0$ 下，Pocock 最费（281.4），OBF 最省（246.4），但都高于固定样本 244。
- 在 $\delta$ 处，Pocock 最省（169.3），HP 最费（196.9）；WT 居中（177.2）。
- 在 $1.5\delta$ 处，Pocock 最省（105.9），OBF 最费（138.8）；WT 居中（120.6）。
- 最大样本量：Pocock 288 > WT 264 > OBF = HP 248。

### 问题 4：如果最大总样本量硬上限是 250，选哪个？

Pocock（288）和 WT（264）超出上限，不能直接使用。剩下 OBF 与 HP，二者最大都是 248。

- 如果主要目标是「在 $\delta$ 和 $1.5\delta$ 处尽量省样本」，OBF 更好：186.1 vs 196.9，138.8 vs 130.2（在 $1.5\delta$ 处 HP 反而更低，但差距不大）。
- 如果主要目标是「最终分析尽量接近固定样本、早期只做行政性监查」，HP 更合适：最终临界值 1.983，几乎不影响最终分析；早期 $c=3$ 也不会轻易停。
- 如果愿意把上限放宽到 264，WT $\Delta=0.25$ 是折中：最大 264，$\delta$ 处 177.2，$1.5\delta$ 处 120.6，早期边界不像 OBF 那么极端。

**结论**：在 250 的硬上限下，OBF 是默认选择；若试验的主要目的是收集长期安全性/次要终点数据，HP 更符合「少停、多收集」的目标。Pocock 不适合这个上限。

### 问题 5：如果 DSMB 说「第一次看到 $Z=4$ 就会停」，哪个设计不合适？

OBF 的四组第一次边界约为 $C_B(4,0.05)\sqrt{4}=2.024\times2=4.048$。$Z=4$ 刚好在边界之下，但 DSMB 可能出于伦理或科学怀疑而停。若 DSMB 真的会停，OBF 的边界与实际行动不一致，总 I 类错误会失控。

这时应改选早期边界更温和的设计，例如 Pocock（第一次 2.361）或 WT $\Delta=0.25$（第一次约 3.0 左右；四组的具体值可用脚本算），并在启动会议上把「什么情况下会停」写进会议记录。若坚持 OBF，则需要说服 DSMB 在 $Z=4$ 时继续，而这在伦理上未必可行。

### 问题 6：这个案例能直接搬到真实试验吗？

不能。真实试验至少还要处理：

- 方差未知：用成组序贯 $t$ 检验（第 4.6 节）；
- 信息量不由人数直接决定：生存数据用事件数，二元数据用方差函数（第 16、17 章）；
- 期中分析时点可能不等距：用 alpha spending（第 8 章）；
- 主要终点与次要终点的多重性（第 20 章）；
- 样本量重估或自适应设计（第 22–30 章）。

这个案例的作用是让你把第 2 章的公式走一遍，而不是替代方案设计。

---

## 练习

<div class="exercise">
<div class="ex-num">练习 2.1　固定样本量</div>
<p>设 $\sigma^2=4$，$\delta=1$，双侧 $\alpha=0.05$，power $=0.8$。用 (2.3) 计算每治疗组所需样本量，并解释为什么取整后实际功效略高于 0.8。</p>
<details><summary>展开答案</summary>
<div>
<p>$z_{1-\alpha/2}=1.959964$，$z_{1-\beta}=0.841621$。所以</p>
<p>\[
n_f=\frac{(1.959964+0.841621)^2\times2\times4}{1^2}
=62.79.
\]</p>
<p>向上取整为每组 63 人，总共 126 人。取整后的样本量大于理论值，因此实际功效略高于 0.8。若向下取整为 62，实际功效会低于 0.8，通常不推荐。</p>
</div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 2.2　拒绝域与精确功效</div>
<p>在书中的例子（$n=85$，$\sigma^2=4$，$\delta=1$，$\alpha=0.05$）中：(a) 写出样本和之差的拒绝阈值；(b) 计算 $\theta=1$ 时的精确功效；(c) 计算反方向拒绝的概率。</p>
<details><summary>展开答案</summary>
<div>
<p>(a) 拒绝域为</p>
<p>\[
\left|\sum X_{Ai}-\sum X_{Bi}\right|\ge1.96\sqrt{85\times2\times4}=51.11.
\]</p>
<p>(b) 在 $\theta=1$ 下，$Z\sim N(1\times\sqrt{85/8},1)=N(3.259,1)$。因此</p>
<p>\[
P(|Z|>1.96)=\Phi(-1.96-3.259)+1-\Phi(1.96-3.259)
=0.9031.
\]</p>
<p>(c) 反方向拒绝概率为 $\Phi(-5.219)\approx8.9\times10^{-8}$，可以忽略。这就是原书说 (2.1) 与 (2.2)「在实际意义上等同」的原因。</p>
</div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 2.3　典型联合分布</div>
<p>设 $K=5$，等组、等信息增量，$\sigma^2=4$，每组每阶段 $m=21$。(a) 写出 $I_3$；(b) 求 $\operatorname{Corr}(Z_1,Z_3)$ 与 $\operatorname{Corr}(Z_2,Z_5)$；(c) 若 $\theta=1$，求 $E(Z_3)$。</p>
<details><summary>展开答案</summary>
<div>
<p>(a) $I_3=\dfrac{m\cdot3}{2\sigma^2}=\dfrac{63}{8}=7.875$。</p>
<p>(b) $\operatorname{Corr}(Z_1,Z_3)=\sqrt{1/3}=0.5774$；$\operatorname{Corr}(Z_2,Z_5)=\sqrt{2/5}=0.6325$。</p>
<p>(c) $E(Z_3)=\theta\sqrt{I_3}=1\times\sqrt{7.875}=2.806$。</p>
<p>注意：$Z_3$ 的方差仍为 1；信息量只影响均值，不影响边际方差。</p>
</div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 2.4　多次查看的膨胀</div>
<p>对 $K=5$，若每次都用双侧 1.96：(a) 用独立假设计算「至少一次显著」的概率；(b) 精确计算实际概率；(c) 解释两者为什么不同；(d) 计算 Bonferroni 校正后的实际概率。</p>
<details><summary>展开答案</summary>
<div>
<p>(a) 独立假设下 $1-0.95^5=0.2262$。</p>
<p>(b) 精确值为 0.1417（本章表）。</p>
<p>(c) $Z_1,\ldots,Z_5$ 正相关，不是独立。前一次查看接近显著时，后一次也往往接近显著，所以「至少一次」的概率低于独立假设，但仍远高于 0.05。</p>
<p>(d) 每次用 $\alpha/(2K)=0.005$ 的双侧水平，即临界值 $\Phi^{-1}(0.9975)=2.807$。实际总 I 类错误为 0.0327，低于 0.05，说明 Bonferroni 保守。</p>
</div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 2.5　Pocock 的名义显著性</div>
<p>$K=5$，$\alpha=0.05$，$C_P=2.413$。计算每次分析的名义双侧显著性 $\alpha'$，并解释为什么它必须小于 0.05。</p>
<details><summary>展开答案</summary>
<div>
<p>\[
\alpha'=2\{1-\Phi(2.413)\}=0.0158.
\]</p>
<p>因为共有 5 次查看，每次都用 0.05 会把总错误推到 0.1417。把每次的名义水平降到 0.0158，才能让 5 次查看的总错误恰好为 0.05。名义水平小于总错误是「多次查看」的必然结果。</p>
</div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 2.6　OBF 的三种尺度</div>
<p>$K=5$，$\alpha=0.05$，$C_B=2.040$。(a) 写出 $Z$ 尺度边界序列；(b) 写出 $B$ 尺度边界；(c) 写出样本和尺度边界（用 $m=18,\sigma^2=4$）；(d) 解释为什么 OBF 在样本和尺度上是水平线。</p>
<details><summary>展开答案</summary>
<div>
<p>(a) $c_k=2.040\sqrt{5/k}$，序列为 4.562, 3.226, 2.634, 2.281, 2.040。</p>
<p>(b) $b_k=c_k\sqrt{k/5}=2.040$，恒为常数。</p>
<p>(c) $D_k\ge2.040\sqrt{2\times18\times5\times4}=54.74$，与 $k$ 无关。</p>
<p>(d) 因为 $D_k=Z_k\sqrt{2mk\sigma^2}$，而 OBF 的 $c_k$ 正好按 $\sqrt{K/k}$ 下降，乘上 $\sqrt{k}$ 后抵消，剩下 $\sqrt{K}$。这就是「早期严、后期松」在样本和尺度上的表现。</p>
</div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 2.7　膨胀因子与组规模</div>
<p>设 $n_f=121.05$ 每臂，$K=4$，$\alpha=0.05$，power $=0.9$。已知 $R_P=1.183$，$R_B=1.022$。(a) 分别求 Pocock 与 OBF 的 $n_{\max}$ 和 $m$；(b) 求总最大样本量；(c) 为什么 $m$ 要向上取整？</p>
<details><summary>展开答案</summary>
<div>
<p>(a) Pocock：$n_{\max}=1.183\times121.05=143.2$，$m=143.2/4=35.8\to36$。OBF：$n_{\max}=1.022\times121.05=123.7$，$m=123.7/4=30.9\to31$。</p>
<p>(b) Pocock 总最大 $2\times36\times4=288$；OBF 总最大 $2\times31\times4=248$。</p>
<p>(c) 向上取整保证实际样本量不少于理论所需，从而实际功效不低于目标；向下取整会损失功效。代价是最大样本量略高于 $R n_f$。</p>
</div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 2.8　从分布算期望</div>
<p>用表 2.6 的 Pocock 行，在 $\theta=0$ 下计算 $E(N)$ 与 $\operatorname{SD}(N)$，并验证与表 2.5 的 204.8 与 26.1 一致。</p>
<details><summary>展开答案</summary>
<div>
<p>总样本量取值 42,84,126,168,210，概率 0.016,0.012,0.009,0.007,0.956。以「42 人」为单位，阶段数 $X=1,\ldots,5$：</p>
<p>\[
E(X)=1(0.016)+2(0.012)+3(0.009)+4(0.007)+5(0.956)=4.876.
\]</p>
<p>所以 $E(N)=42\times4.876=204.8$。</p>
<p>\[
E(X^2)=1(0.016)+4(0.012)+9(0.009)+16(0.007)+25(0.956)=24.157,
\]</p>
<p>$\operatorname{Var}(X)=24.157-4.876^2=0.386$，$\operatorname{SD}(X)=0.621$，所以 $\operatorname{SD}(N)=42\times0.621=26.1$。</p>
</div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 2.9　Wang–Tsiatis 边界</div>
<p>$K=5$，$\alpha=0.05$，$\Delta=0.25$，$C_{WT}=2.136$。(a) 计算 $c_1,\ldots,c_5$；(b) 与 OBF、Pocock 比较，说明 $\Delta=0.25$ 的折中体现在哪里；(c) 若 $\Delta=0.4$，边界会更接近哪一种检验？</p>
<details><summary>展开答案</summary>
<div>
<p>(a) $c_k=2.136(k/5)^{-0.25}$，序列为 3.194, 2.686, 2.427, 2.259, 2.136。</p>
<p>(b) 与 OBF 的 4.562, 3.226, 2.634, 2.281, 2.040 相比，前两次明显降低，最后一次只略微升高；与 Pocock 的恒定 2.413 相比，早期更高、后期更低。它在「早期不过分极端」与「后期接近固定样本」之间折中。</p>
<p>(c) $\Delta=0.4$ 更接近 Pocock：边界更平，早期更低，后期更高；最大样本量也更接近 Pocock。</p>
</div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 2.10　设计批评</div>
<p>一位同事说：「OBF 的最大样本量总是更小，所以 OBF 永远优于 Pocock。」请用本章的具体数字反驳，并给出一个 Pocock 更合适的场景。</p>
<details><summary>展开答案</summary>
<div>
<p>反例：在五组例子中，$\theta=1.5\delta$ 时 Pocock 的期望样本量为 70.1，OBF 为 94.4；Pocock 更省。若治疗效应很大、早期停止的伦理收益很高，Pocock 的期望样本量优势可以抵消它更高的最大样本量。</p>
<p>Pocock 更合适的场景：效应可能远大于 $\delta$、最大样本量不是硬约束、且研究团队愿意接受 210 而不是 180 的最坏情形。此时 Pocock 在 1.5δ 处几乎省下 24 个受试者（每 170 人的固定样本基准），早期停止的机会也更大。</p>
<p>但若最大样本量被硬性限制在 170，Pocock 的功效只有 0.84，而 OBF 有 0.896；这时 OBF 明显更合适。结论：没有「永远更优」，只有「在给定约束下更合适」。</p>
</div>
</details>
</div>

---

## 英汉术语

| 中文 | English | 说明 |
|---|---|---|
| 双侧检验 | two-sided test | 拒绝域在两端，备择为 $\theta\ne0$ |
| 非方向优效性 | non-directional superiority | 双侧检验的另一种叫法 |
| 固定样本检验 | fixed sample test | 只在试验结束时分析一次 |
| 成组序贯检验 | group sequential test | 按数据组进行多次分析 |
| 期中分析 | interim analysis | 试验进行中的正式分析 |
| 数据组 | group / stage | 按时间顺序的一批数据，不是治疗组 |
| 停止边界 | stopping boundary | 拒绝 $H_0$ 的临界值序列 |
| 最大样本量 | maximum sample size | 最坏情形下的样本量 |
| 期望样本量 | expected sample size | 样本量分布的均值 |
| 膨胀因子 | inflation factor | 成组序贯最大样本量 / 固定样本量 |
| Pocock 边界 | Pocock boundary | 常数 $Z$ 边界 |
| O'Brien–Fleming 边界 | O'Brien–Fleming boundary | $C_B\sqrt{K/k}$ 边界 |
| 名义显著性水平 | nominal significance level | 每次分析单独看的水平 |
| 总 I 类错误 | overall Type I error | 整个序贯检验的错误率 |
| 典型联合分布 | canonical joint distribution | $E(Z_k)=\theta\sqrt{I_k}$，$\operatorname{Corr}=\sqrt{I_i/I_j}$ |
| 信息水平 | information level | $I_k=1/\operatorname{Var}(\hat\theta_k)$ |
| 信息分数 | information fraction | $t_k=I_k/I_K$ |
| B 值 / B 尺度 | B-value / B-scale | $B(t)=\sqrt{t}Z(t)$ |
| 独立增量 | independent increments | $B(t)$ 的核心性质 |
| 漂移 | drift | $d=\theta\sqrt{I_K}$ |
| Wang–Tsiatis 族 | Wang–Tsiatis family | 由 $\Delta$ 索引的边界族 |
| Haybittle–Peto 检验 | Haybittle–Peto test | 早期 $c=3$，最终校正 |
| 行政性分析 | administrative analysis | 审查入组、依从性、数据质量，不一定停 |
| 数据安全监查委员会 | DSMB / IDMC | 独立审阅非盲数据 |
| 荟萃分析 | meta-analysis | 汇总多项研究的数据 |

---

## 易错点

1. **每次都用 1.96**。这是本章最常见的错误。5 次查看的实际总 I 类错误是 0.1417，不是 0.05。必须用联合分布算边界。
2. **把 $Z$ 尺度与 $B$ 尺度混为一谈**。OBF 在 $Z$ 尺度上递减，在 $B$ 尺度上是水平线；说「OBF 边界在变宽」之前先问尺度。
3. **认为 OBF 永远优于 Pocock**。OBF 的最大样本量小，但在大效应处的期望样本量更高；Pocock 在 $1.5\delta$ 处更省。
4. **忘记膨胀因子**。固定样本 $n_f=84.1$ 不能直接拿去做 5 组 Pocock；最大样本量是 101.5/臂，不是 84.1/臂。
5. **把 $m$ 向下取整**。向下取整会损失功效；应向上取整，接受略高的最大样本量。
6. **用名义显著性水平当总错误率**。Pocock 每次 $\alpha'=0.0158$，但总错误是 0.05；报告时要说清是哪一个。
7. **只比较期望样本量，不看最大样本量和分布**。Pocock 在 $H_0$ 下有 95.6% 的概率走到 210；这个「最坏情形」不是罕见尾部。
8. **以为序贯一定省样本**。在 $H_0$ 附近，成组序贯比固定样本更费；省样本发生在效应较大时。
9. **忽略 DSMB 的实际行为**。纸上边界再漂亮，如果 DSMB 在 $Z=4$ 时就会停，设计也不成立。
10. **把等组公式用到不等信息增量**。本章的 $t_k=k/K$ 是等组、等信息增量的特例；生存数据的事件数、二元数据的方差都会让 $t_k$ 不等距，需用第 8 章的 alpha spending。
11. **把 Wang–Tsiatis 的 $\Delta$ 符号写反**。$\Delta=0.5$ 是 Pocock，$\Delta=0$ 是 OBF；原书图 2.3 的图例有一个 `Δ=−0.25` 的排版错误，正文与表 2.9 都是 $+0.25$。
12. **把 Haybittle–Peto 的 $c=3$ 当成最终临界值**。最终临界值是 $C_{HP}(K,\alpha)$，约 1.96–2.07；$c=3$ 只用于前 $K-1$ 次。

---

## 原书问题记录

- **译本完整性**：`chapter13.html` 标注 145/145 已译，无缺页；但公式与图在译本中以 `[FIGURE]` 占位。本章的式 (2.3)–(2.9)、表 2.1–2.14、图 2.1–2.3 均已回查英文 PDF 印刷页 21–45。
- **图 2.3 图例符号**：PDF 印刷页 44 的图例把 Wang–Tsiatis 写成 `Δ=−0.25`，而图题、正文与表 2.9 都是 `Δ=0.25`。图中曲线的首末值（约 4 与 2.2）与 $\Delta=+0.25$ 的 $c_1=3.91$、$c_{10}=2.199$ 一致；若 $\Delta=-0.25$，首边界会超过 12，与图不符。因此以正文与表为准，图例是排版错误。
- **表 2.5 的功效差异**：书中在 $|\theta|=1$ 处固定样本 power 0.903、Pocock 0.910、OBF 0.912，差异来自组规模取整；这不是方法差异。本讲的 R 复算使用实际 $m=21,18$，得到相同结果。
- **数值复算**：`code/chapter-02.R` 用 base R 的 Simpson 递推，未调用 `mvtnorm`；表 2.1、2.3、2.5、2.6 的关键数字与书一致到显示位数。若用 `mvtnorm`，末位可能有 $10^{-4}$ 级差异。
- **页码**：本章引用一律用印刷页；PDF 物理页 = 印刷页 + 25。

---

## 复习清单

- [ ] 我能写出固定样本 $Z$ 统计量，并解释分母为什么是 $\sqrt{2n\sigma^2}$。
- [ ] 我能从 $\delta\sqrt{n/(2\sigma^2)}-z_{1-\alpha/2}=z_{1-\beta}$ 推出 (2.3)。
- [ ] 我能复算 $n_f=84.1$、取整 85、拒绝阈值 51.1。
- [ ] 我能证明 $\operatorname{Corr}(Z_k,Z_l)=\sqrt{k/l}$，并解释它来自「共同观测」。
- [ ] 我能写出 $I_k=mk/(2\sigma^2)$ 与 $t_k=I_k/I_K$。
- [ ] 我能解释 $B(t)=\sqrt{t}Z(t)$ 的独立增量性质。
- [ ] 我能说出 $K=5$ 时每次 1.96 的实际总 I 类错误 0.1417。
- [ ] 我能解释为什么独立假设的 0.226 是高估。
- [ ] 我能写出 Pocock 边界方程，并说明 $C_P$ 随 $K$ 增大。
- [ ] 我能计算 $K=5,\alpha=0.05$ 的名义显著性 0.0158。
- [ ] 我能写出 OBF 的 $c_k=C_B\sqrt{K/k}$，并在三种尺度间切换。
- [ ] 我能解释为什么 OBF 在样本和尺度上是水平线。
- [ ] 我能用 $R_P,R_B$ 从 $n_f$ 算最大样本量和 $m$。
- [ ] 我能解释为什么 $m$ 要向上取整。
- [ ] 我能读出表 2.5 中 Pocock 与 OBF 的期望样本量差异，并说明原因。
- [ ] 我能用表 2.6 手算 $E(N)$ 与 $\operatorname{SD}(N)$。
- [ ] 我能解释「最大样本量在 $H_0$ 下经常出现」。
- [ ] 我能用漂移 $d=\theta\sqrt{I_K}$ 解释为什么表 2.7/2.8 可以写成百分比。
- [ ] 我能说出 Pocock 为什么不宜超过约 5 组，OBF 为什么可以到 10 组。
- [ ] 我能描述 DSMB 早期看到高 $Z$ 值时的治理问题。
- [ ] 我能写出 Wang–Tsiatis 边界，并说明 $\Delta=0,0.5$ 的退化情形。
- [ ] 我能说出 Haybittle–Peto 的适用场景与 $c=3$ 的限制。
- [ ] 我能对一个给定的四组设计算出最大、期望样本量，并做出有依据的选择。

---

> **下一讲**：[第 3 章　统一的表述与一般性计算](03-unified-formulation.html) —— 本章假设等组、等信息增量；下一讲把 $t_k=k/K$ 换成任意信息序列，证明典型联合分布仍然成立，并给出 Armitage 迭代积分与子密度递推的一般形式。
