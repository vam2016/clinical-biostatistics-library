# 第 4 章　双侧检验：一般性应用

> “第 2 章的例子都建立在等组、等信息增量的理想情形上。真实试验的样本量、事件数、基线变量取值都不会恰好按计划增长。本章要做两件事：先把第 2 章的边界搬到一般检验问题，再说明当信息增量偏离计划时，这套近似到底有多稳。”——对原书第 4 章开篇思路的转述

## 学习目标

读完这一讲，你应该能够：

1. 写出等组情形下的典范联合分布 (4.1)，并说明为什么双侧 I 类错误只依赖 $K$ 与 $\{c_k\}$，不依赖最终信息量 $\mathcal I_K$。
2. 用“重复显著性检验”解释成组序贯边界：第 $k$ 次分析的名义双侧水平是 $2\{1-\Phi(c_k)\}$。
3. 复述并应用五步设计法：模型与 $\theta$ → 检验类型与 $K$ → $Z_k$ 与 $\mathcal I_k$ → 膨胀因子 $R$ → 实施停止规则。
4. 对配对比较与两周期交叉试验，独立完成从固定样本信息量到组规模、再到拒绝阈值的完整推导。
5. 解释信息增量不等时，为什么仍可按等距计划设计，以及实际 I 类错误与功效会怎样偏离。
6. 读懂表 4.1 与表 4.2：组规模“挤在一起”或“拉得很开”分别把 I 类错误推向哪边；$\pi$ 与 $r$ 各控制什么。
7. 陈述一般参数模型的渐近结果：$\operatorname{Cov}(\hat\beta^{(k_1)},\hat\beta^{(k_2)})=\operatorname{Var}(\hat\beta^{(k_2)})$，并用软件输出的方差矩阵构造 $\mathcal I_k$ 与 $Z_k$。
8. 对单样本与两样本二元数据，写出 $\hat p$、$\tilde p$、$\mathcal I_k$ 与 $Z_k$，并说明方差依赖 $p$ 与离散性带来的两个问题。
9. 写出对数秩得分统计量 (4.8) 与信息量 (4.9)，解释 $\mathcal I_k\approx d_k/4$ 的来源，并据此把目标信息量换算成目标死亡数。
10. 对未知方差的正态线性模型，构造成组序贯 $t$ 检验，并用 (4.11)、(4.12) 近似其功效。
11. 解释为什么把 Z 边界直接套在 t 统计量上只是近似，以及自由度低时偏差为什么以 Pocock 检验最大。
12. 对一个监查时点偏离计划的实际场景，判断应继续用显著性水平进路，还是改用第 8 章的错误消耗进路。

## 先修检查

这一讲默认你已经掌握：

- **第 2 章**：Pocock、O'Brien–Fleming、Wang–Tsiatis、Haybittle–Peto 四族边界；Armitage 迭代积分；膨胀因子 $R$ 的定义。
- **第 3 章**：典范联合分布 (3.1)；三种尺度 $\hat\theta^{(k)}$、$Z_k$、$S_k$；信息水平 $\mathcal I_k$；可预测性条件；正态线性模型与 GLS。
- **基础推断**：极大似然估计的渐近正态性；Fisher 信息；Wald 统计量；非中心 $t$ 分布；比例风险模型与对数秩检验的定义。

若其中某一条不熟，先回到对应讲次。本章不会重复推导第 3 章的典范分布，只会在它的基础上加“应用层”。

> **教学补充：本章的阅读顺序。** 原书把 §4.1–4.2 作为“通用设计框架”，§4.3–4.6 作为四类具体应答。第一次读可以先看 §4.1.2 的五步法、§4.2 的两张表，再挑一个你最熟悉的应答类型（二元、生存或正态）精读；第二次再回来补一般参数模型。不要把 §4.6 的 $t$ 检验当成“另一个检验”，它只是把 §4.1 的框架用在方差未知的正态模型上。

---

## 4.1 等组情形：把第 2 章的边界搬到一般问题

### 4.1.1 一般形式与“重复显著性检验”

设要检验

\[
H_0:\theta=0,
\]

要求双侧 I 类错误概率为 $\alpha$，并在 $\theta=\pm\delta$ 处达到功效 $1-\beta$。允许最多 $K$ 次分析，第 $k$ 次分析得到标准化统计量 $Z_k$。本章始终假设

\[
(Z_1,\ldots,Z_K)\sim N_K\bigl(\theta\sqrt{\mathcal I},\,\Sigma\bigr),
\qquad
\Sigma_{k_1k_2}=\sqrt{\frac{\mathcal I_{k_1}}{\mathcal I_{k_2}}}
\quad (k_1\le k_2),
\]

其中 $\mathcal I=(\mathcal I_1,\ldots,\mathcal I_K)$ 是 $\theta$ 的信息水平序列。这就是第 3 章的典范联合分布 (3.1)。

先考虑**等组**或更一般地**等距信息水平**：

\[
\mathcal I_k=k\,\mathcal I_1,\qquad k=1,\ldots,K.
\]

此时 (3.1) 化为

\[
\text{(i) }(Z_1,\ldots,Z_K)\text{ 多元正态};\qquad
\text{(ii) }\operatorname E(Z_k)=\theta\sqrt{\mathcal I_k};\qquad
\text{(iii) }\operatorname{Cov}(Z_{k_1},Z_{k_2})=\sqrt{k_1/k_2}
\quad (1\le k_1\le k_2\le K).
\tag{4.1}
\]

第 2 章的所有检验都可以写成同一个停止规则：

\[
\begin{aligned}
&\text{第 }k=1,\ldots,K-1\text{ 组之后：}\\
&\qquad |Z_k|\ge c_k &&\text{停止，拒绝 }H_0;\\
&\qquad \text{否则} &&\text{继续到第 }k+1\text{ 组};\\
&\text{第 }K\text{ 组之后：}\\
&\qquad |Z_K|\ge c_K &&\text{停止，拒绝 }H_0;\\
&\qquad \text{否则} &&\text{停止，接受 }H_0.
\end{aligned}
\tag{4.2}
\]

在原假设下，每个 $Z_k$ 边际标准正态，所以“在第 $k$ 次分析拒绝”等价于对第 $k$ 次的数据做一个双侧显著性水平为

\[
\alpha_k'=2\{1-\Phi(c_k)\}
\]

的显著性检验。这就是原书所说的**重复显著性检验**（repeated significance tests）解释。它看起来像“每看一次就做一次 $\alpha$ 水平的检验”，但边界 $\{c_k\}$ 并不是每次都取 $1.96$；它们被选得更宽，使得总 I 类错误仍为 $\alpha$。

总 I 类错误为

\[
\Pr_{\theta=0}\{|Z_k|\ge c_k\text{ 对某个 }k=1,\ldots,K\}.
\tag{4.3}
\]

在 (4.1) 下，这个概率只依赖 $K$ 与 $\{c_k\}$，不依赖 $\mathcal I_K$。原因是：$\mathcal I_K$ 只把整条信息轴按比例拉伸，而原假设下 $Z_k$ 的均值全为 0，相关系数又只由 $k_1/k_2$ 决定。因此计算 (4.3) 时可以取任意方便的等距信息水平，例如 $\mathcal I_k=k$。

> **作者观点**：原书强调，正是这个“尺度不变性”让第 2 章可以在不知道样本量、也不知道 $\delta$ 的情况下先把边界 $\{c_k\}$ 定下来。边界只负责 I 类错误；样本量负责 II 类错误。两者在第 4 章被拆成两个独立的设计问题。

### 4.1.2 五步设计法

原书把一般成组序贯双侧检验的实施概括为五步。这五步是本章最重要的操作清单。

**(1) 确定模型与参数。** 写出观测数据的统计模型，指明原假设下取 0 的参数 $\theta$；给定 $\delta,\alpha,\beta$。检验在 $\theta=0$ 处 I 类错误为 $\alpha$，在 $\theta=\pm\delta$ 处功效为 $1-\beta$。

**(2) 选择检验类型与最大分析次数。** Pocock、O'Brien–Fleming、Wang–Tsiatis 或 Haybittle–Peto；确定 $K$。

**(3) 定义 $Z_k$ 与 $\mathcal I_k$。** 用第 $k$ 次分析时实际可获得的观测数目与类型，写出

\[
Z_k=\hat\theta^{(k)}\sqrt{\mathcal I_k},
\qquad
\mathcal I_k=\{\operatorname{Var}(\hat\theta^{(k)})\}^{-1}.
\]

这一步是“应用层”的核心：不同的应答类型，差别全在 $\mathcal I_k$ 与样本量的关系上。

**(4) 求膨胀因子 $R$，反推信息水平。** 从第 2 章的表或数值计算得到该检验、该 $K$、该 $(\alpha,\beta)$ 对应的 $R$。固定样本检验在 $\theta=\pm\delta$ 处达到功效 $1-\beta$ 的精确条件是

\[
\Phi\!\left(\Phi^{-1}(1-\alpha/2)+\delta\sqrt{\mathcal I}\right)
+\Phi\!\left(\Phi^{-1}(1-\alpha/2)-\delta\sqrt{\mathcal I}\right)
=1-\beta.
\tag{4.5}
\]

忽略第二个（很小的）尾概率，解出固定样本所需信息量：

\[
\mathcal I_{f,2}=\frac{\{\Phi^{-1}(1-\alpha/2)+\Phi^{-1}(1-\beta)\}^2}{\delta^2}.
\tag{4.6}
\]

于是各次分析的目标信息水平为

\[
\mathcal I_k=\frac{k}{K}\,R\,\mathcal I_{f,2},
\qquad k=1,\ldots,K.
\]

设计研究时，应使这些信息水平能够达到。

**(5) 实施研究，应用 (4.2)。**

> **教学补充：为什么 $R$ 可以跨问题复用。** 在 $\theta=\pm\delta$ 处，$Z_k$ 的均值是 $\pm\delta\sqrt{\mathcal I_k}$。把整条信息序列乘以常数 $c$，所有均值都乘以 $\sqrt c$，而相关系数不变。所以功效只是 $\delta\sqrt{\mathcal I_K}$ 的函数。固定样本检验需要 $\delta\sqrt{\mathcal I_{f,2}}=z_{1-\alpha/2}+z_{1-\beta}$；成组序贯检验需要把 $\delta\sqrt{\mathcal I_K}$ 放大到同样的“标准化距离”，放大倍数就是 $R$。这就是为什么第 2 章在平行组比较里得到的 $R$ 可以直接搬到配对、二元、生存与 $t$ 检验。

### 4.1.3 两个完整例子

#### 配对比较

沿用 §3.2.3 的配对设计。观测对 $X_{Ai},X_{Bi}$ 的差均值为 $\mu_A-\mu_B$，令 $\theta=\mu_A-\mu_B$。设 $|\mu_A-\mu_B|=1$ 是有临床意义的差异；取 $\alpha=0.05$、功效 $0.9$、$K=5$，用 O'Brien–Fleming 检验。

由 §3.2.3，$\mathcal I_k=n_k/\tilde\sigma^2$，其中 $n_k$ 是前 $k$ 组的配对数目，$\tilde\sigma^2=\operatorname{Var}(X_{Ai}-X_{Bi})$。设已知 $\tilde\sigma^2=6$。由 (4.6)，

\[
\mathcal I_{f,2}=\frac{(1.960+1.282)^2}{1^2}=10.51.
\]

从表 2.4 取 $R_B(5,0.05,0.1)=1.026$，所以目标信息水平为

\[
\mathcal I_k=\frac{k}{5}\times1.026\times10.51
=2.156\,k.
\]

由 $\mathcal I_k=n_k/6$ 得

\[
n_k=6\times2.156\,k=12.94\,k.
\]

每组需要 $12.94$ 对，向上取整为 $13$ 对。

O'Brien–Fleming 边界为 $c_k=C_B(5,0.05)\sqrt{5/k}$，表 2.3 给 $C_B(5,0.05)=2.040$。检验统计量为

\[
Z_k=\frac{\sum_{i=1}^{13k}(X_{Ai}-X_{Bi})}{\sqrt{13k\times6}},
\]

所以在第 $k$ 次分析拒绝 $H_0$ 的条件是

\[
\left|\sum_{i=1}^{13k}(X_{Ai}-X_{Bi})\right|
\ge 2.040\sqrt{\frac{5}{k}}\sqrt{78k}
=2.040\sqrt{390}
=40.29.
\]

注意阈值 $40.29$ 不随 $k$ 变：这是 O'Brien–Fleming 在 S 尺度上边界近似水平的直接结果。若到第 5 次分析仍未拒绝，则接受 $H_0$。

#### 两周期交叉试验

沿用 §3.2.4 的记号。设 $\theta=\mu_A-\mu_B$，$\alpha=0.05$，在 $\theta=\pm0.6$ 处功效 $0.8$，$K=4$，用 Wang–Tsiatis 检验，$\Delta=0.25$。

设 $\sigma^2=9$，两种治疗顺序人数相等，$n_{Xk}=n_{Yk}=n_k$，则

\[
\mathcal I_k=\frac{2n_k}{9}.
\]

由 (4.6)，

\[
\mathcal I_{f,2}=\frac{(1.960+0.842)^2}{0.6^2}=21.81.
\]

从表 2.10 取 $R_{WT}(4,0.05,0.2,0.25)=1.065$，于是

\[
\mathcal I_k=\frac{k}{4}\times1.065\times21.81
=\frac{2n_k}{9},
\]

解得

\[
n_k=26.1\,k.
\]

向上取整，每组中每种治疗顺序应有 $27$ 名受试者。

Wang–Tsiatis 边界为

\[
c_k=C_{WT}(4,0.05,0.25)\left(\frac{k}{4}\right)^{0.25-1/2}
=2.113\left(\frac{k}{4}\right)^{-1/4},
\]

其中 $C_{WT}(4,0.05,0.25)=2.113$ 来自表 2.9。代入 $n_k=27k$，拒绝条件化简为

\[
\left|\sum_{i=1}^{27k}X_i+\sum_{i=1}^{27k}Y_i\right|
\ge 65.87\,k^{1/4}.
\]

这个例子还说明：信息与样本量成正比时，标准固定样本量公式给出另一条计算路径。交叉试验的固定样本量为

\[
n_f=\frac{\{\Phi^{-1}(1-\alpha/2)+\Phi^{-1}(1-\beta)\}^2\sigma^2}{2\delta^2}
=98.11,
\]

成组序贯检验的最大观测数为 $Rn_f=1.065\times98.11$，每组为 $Rn_f/K=26.1$，取整为 $27$。

> **作者观点**：原书在交叉试验之后专门提醒“携带效应”与治疗×周期交互。成组序贯分析假设了一个不含交互项的模型；若交互项存在，治疗主效应的解释会被污染。作者的建议不是“不要做交叉试验”，而是：**在交互先验上不太可能出现时再用成组序贯；并且早期边界要宽，避免在主效应证据还极端时过早终止，从而失去检查交互的机会。**

### 4.1.4 等组假设的边界

§4.1 的推导依赖 $\mathcal I_k=k\mathcal I_1$。在配对与交叉例子中，这要求每组规模相等。现实中：

- 基线变量进入模型时，信息依赖基线取值；
- 生存数据的信息依赖事件数，而不是入组人数；
- 多中心试验的期中分析日期常按日历预先设定，信息增量不可能恰好等距。

下一节处理这个问题。先记住结论：**设计阶段仍按等距信息计划；实际执行时用观测到的信息水平计算 $Z_k$，并沿用原边界。** 这套近似在多数应用中足够好，但极端不平衡时需要第 8 章的错误消耗方法。

---

## 4.2 信息增量不等时怎么办

### 4.2.1 设计阶段仍按等距计划

设实际观测到的信息水平为 $\{\mathcal I_1,\ldots,\mathcal I_K\}$，可以不等距。我们仍假设典范联合分布 (3.1) 成立，只是相关系数改为

\[
\operatorname{Corr}(Z_{k_1},Z_{k_2})
=\sqrt{\frac{\mathcal I_{k_1}}{\mathcal I_{k_2}}}
\quad(k_1\le k_2).
\]

设计时，先假定一个等距序列，按 §4.1.2 的五步法算出目标 $\mathcal I_k$ 与边界 $\{c_k\}$。执行时：

1. 用第 $k$ 次分析实际记录的观测数目计算 $\hat{\mathcal I}_k$；
2. 用实际数据计算 $Z_k=\hat\theta^{(k)}\sqrt{\hat{\mathcal I}_k}$；
3. 仍用原边界 $\{c_k\}$ 应用 (4.2)。

> **关键条件：可预测性。** 对每个 $k$，$\mathcal I_k$ 可以受外部因素（入组速度、事件发生）影响，但**不能受此前已观测的 $Z_1,\ldots,Z_{k-1}$ 影响**。在这个条件下，给定观测到的信息序列，$\{Z_1,\ldots,Z_K\}$ 仍服从标准典范分布，检验的性质可以条件化计算。若信息水平依赖期中数据本身（例如按当前效应估计调整样本量），这个条件被破坏，第 4 章的近似不再成立，必须用第 22–23 章的自适应组合检验。

### 4.2.2 表 4.1：组规模偏离设计值

原书用一个两治疗、方差已知的正态例子研究这个问题：$\sigma^2=4$，$\alpha=0.05$，在 $\mu_A-\mu_B=\pm1$ 处功效 $0.9$，$K=5$。第 2 章已算出：Pocock 每组每臂 $m=21$，O'Brien–Fleming 与 Wang–Tsiatis（$\Delta=0.25$）每组每臂 $m=18$。

假设实际累积样本量 $n_k$ 与计划 $mk$ 不同，但每次分析时两臂样本量相等。第 $k$ 次分析仍用

\[
Z_k=\left(\bar X_{Ak}-\bar X_{Bk}\right)\sqrt{\frac{n_k}{2\sigma^2}},
\]

并沿用原边界。表 4.1 给出七种样本量序列下的实际 I 类错误与功效。

| 序列 | Pocock $n_k$ | Pocock I 类 | Pocock 功效 | OBF $n_k$ | OBF I 类 | OBF 功效 |
|---|---|---|---|---|---|---|
| 1（设计值） | 21,42,63,84,105 | 0.050 | 0.910 | 18,36,54,72,90 | 0.050 | 0.912 |
| 2（等组、偏小） | 18,36,54,72,90 | 0.050 | 0.860 | 16,32,48,64,80 | 0.050 | 0.877 |
| 3（等组、偏大） | 23,46,69,92,115 | 0.050 | 0.934 | 20,40,60,80,100 | 0.050 | 0.937 |
| 4（挤在一起） | 30,50,55,86,105 | 0.046 | 0.909 | 26,39,50,76,90 | 0.049 | 0.911 |
| 5（拉得很开） | 12,31,57,81,105 | 0.054 | 0.909 | 10,27,55,66,90 | 0.051 | 0.912 |
| 6（无规律） | 13,42,56,78,99 | 0.051 | 0.892 | 11,38,59,65,83 | 0.049 | 0.888 |
| 7（无规律） | 26,40,63,96,110 | 0.049 | 0.923 | 27,40,57,73,96 | 0.051 | 0.928 |

（Wang–Tsiatis 的七行与 OBF 的样本量序列相同，I 类错误为 0.050/0.050/0.050/0.049/0.052/0.048/0.050，功效为 0.901/0.864/0.929/0.901/0.901/0.875/0.919。）

读这张表要抓住三点：

1. **等组但整体偏大或偏小，I 类错误仍是 0.050。** 因为原假设下 $\{Z_k\}$ 的联合分布只由 $k/K$ 决定，整体缩放不改变相关性。功效则随 $n_K$ 增大而增大。
2. **样本量“挤在一起”会把 I 类错误压低。** 例如序列 4 的中间两次分析信息增量很小（50→55），相邻统计量高度相关，后一次分析能提供的新信息很少，联合尾部变薄，总错误率降到 0.046（Pocock）。
3. **样本量“拉得很开”会把 I 类错误抬高。** 序列 5 的早期信息很小，$Z_k$ 之间相关性弱，早期尾部更容易越界，总错误率升到 0.054（Pocock）。

O'Brien–Fleming 对这两种偏离最不敏感，因为它的早期边界 $c_k$ 很高，本来就把很少的 I 类错误分配给前几次分析。Pocock 的早期边界低，所以对样本量序列的形状更敏感。

> **教学补充：用相关系数理解表 4.1。** 对 $k_1<k_2$，$\operatorname{Corr}(Z_{k_1},Z_{k_2})=\sqrt{\mathcal I_{k_1}/\mathcal I_{k_2}}$。序列 4 让 $\mathcal I_{k_1}/\mathcal I_{k_2}$ 接近 1，相关性高，联合尾部比独立情形薄；序列 5 让早期比值很小，相关性低，联合尾部更厚。总 I 类错误的变化方向由此决定。

### 4.2.3 表 4.2：$\pi$ 与 $r$ 的系统研究

表 4.1 是离散的例子。原书进一步用一个双参数模型系统研究：

\[
\text{目标：}\quad \mathcal I_k=\frac{k}{K}\mathcal I_{\max},
\qquad
\text{实际：}\quad \mathcal I_k=\pi\left(\frac{k}{K}\right)^r\mathcal I_{\max},
\quad k=1,\ldots,K.
\]

这里 $\mathcal I_{\max}$ 是满足功效要求的 $\mathcal I_{f,2}$ 倍数。由于

\[
\frac{\mathcal I_k}{\mathcal I_K}=\left(\frac{k}{K}\right)^r,
\]

**$r$ 控制信息增量的形状，$\pi$ 只控制末次信息量。** 因此：

- I 类错误几乎只由 $r$ 决定；
- 功效主要由 $\pi$ 决定，同时受 $r$ 的轻微影响。

原书对 $K=2,5,10$、Pocock 与 OBF、$\alpha=0.05$、目标功效 $0.9$ 做了完整网格。关键结论：

- 所有 $\pi=1$ 的情形，实际功效与 0.900 的差在 0.001 以内；
- $\pi=0.9$ 时功效约为 0.868，接近固定样本检验用 $0.9\mathcal I_{f,2}$ 的功效；
- $\pi=1.1$ 时功效约为 0.925，接近固定样本检验用 $1.1\mathcal I_{f,2}$ 的功效；
- $r<1$ 把 I 类错误压到 0.050 以下（最低约 0.046），$r>1$ 把它抬高（最高约 0.055）；所有情形都在 0.046–0.055 内。

举例：$K=5$、$\mathcal I_k=10k$ 时，$r=1$ 给出 $\{10,20,30,40,50\}$；$r=0.8$ 给出 $\{14,24,33,42,50\}$；$r=1.25$ 给出 $\{7,16,26,38,50\}$。

> **作者观点**：原书据此认为，“不等组规模的近似处理在众多应用中都能令人满意”。但他们也引用 Proschan、Follmann 与 Waclawiw (1992)：在某些极端样本量格局下，I 类错误可能升到不可接受的水平。若预计组规模差异极大，应改用第 8 章的方法，而不是继续依赖这个近似。

### 交互演示：图 4.1　信息轨迹的间距与末次信息量

下面这张图把这个 $\pi$/$r$ 模型做成可操作的：拖动 $r$ 看信息轨迹如何弯曲，拖动 $\pi$ 看末次信息量如何缩放，读数栏实时给出实际 I 类错误与功效。

```html
<div class="viz" data-viz>
  <div class="viz-head">
    <p class="viz-title">图 4.1　信息轨迹的间距与末次信息量如何改变实际错误概率</p>
    <p class="viz-sub">设计按等距信息水平、Pocock/OBF 边界、双侧 $\alpha=0.05$、目标功效 0.90；实际信息分数 $t_k=(k/K)^r$，末次信息为计划的 $\pi$ 倍。数值由浏览器内 Armitage 递推实时计算，不是原书表 4.2 的抄录。</p>
  </div>
  <div class="viz-body">
    <div class="viz-controls">
      <div class="ctl">
        <label for="v4-k">分析次数 $K$</label>
        <select id="v4-k">
          <option value="2">2</option>
          <option value="5" selected>5</option>
          <option value="10">10</option>
        </select>
      </div>
      <div class="ctl">
        <label for="v4-family">边界族</label>
        <select id="v4-family">
          <option value="Pocock" selected>Pocock（常数边界）</option>
          <option value="OBF">O'Brien–Fleming</option>
        </select>
      </div>
      <div class="ctl">
        <label for="v4-r">间距指数 $r$ <output id="v4-r-out">1.00</output></label>
        <input type="range" id="v4-r" min="0.6" max="1.4" step="0.05" value="1">
      </div>
      <div class="ctl">
        <label for="v4-pi">末次信息倍数 $\pi$ <output id="v4-pi-out">1.00</output></label>
        <input type="range" id="v4-pi" min="0.85" max="1.15" step="0.01" value="1">
      </div>
    </div>
    <div id="v4-chart"></div>
    <div class="viz-readout" id="v4-readout"></div>
    <div class="viz-legend">
      <span class="item"><span class="swatch" style="background:var(--series-1)"></span>实际信息分数</span>
      <span class="item"><span class="swatch" style="background:var(--line-strong)"></span>计划等距</span>
    </div>
  </div>
</div>
<script>
(function () {
  function init() {
    var host = document.getElementById("v4-chart");
    if (!host || !window.Sequential) return;
    var S = window.Sequential;
    var kEl = document.getElementById("v4-k");
    var famEl = document.getElementById("v4-family");
    var rEl = document.getElementById("v4-r");
    var piEl = document.getElementById("v4-pi");
    var rOut = document.getElementById("v4-r-out");
    var piOut = document.getElementById("v4-pi-out");
    var read = document.getElementById("v4-readout");
    var cache = {};

    function design(K, fam) {
      var key = K + "|" + fam;
      if (cache[key]) return cache[key];
      var t = S.equalTimes(K);
      var b = fam === "Pocock"
        ? new Array(K).fill(S.pocockBoundary(K, 0.05, t, 121))
        : S.obfBoundary(K, 0.05, t, 121).bounds;
      var lo = 0, hi = 20;
      for (var i = 0; i < 70; i++) {
        var mid = (lo + hi) / 2;
        if (S.crossProb(b, t, 121, mid) < 0.9) lo = mid; else hi = mid;
      }
      cache[key] = { t: t, b: b, d: (lo + hi) / 2 };
      return cache[key];
    }

    function draw() {
      var K = +kEl.value;
      var fam = famEl.value;
      var r = +rEl.value;
      var pi = +piEl.value;
      rOut.textContent = r.toFixed(2);
      piOut.textContent = pi.toFixed(2);
      var D = design(K, fam);
      var actual = D.t.map(function (x) { return Math.pow(x, r); });
      var typeI = S.crossProb(D.b, actual, 121, 0);
      var power = S.crossProb(D.b, actual, 121, D.d * Math.sqrt(pi));

      var chart = new S.Chart(host, {
        height: 330,
        margin: { top: 16, right: 22, bottom: 46, left: 72 },
        xLabel: "分析 k",
        yLabel: "信息分数 t_k",
        xDomain: [0.7, K + 0.3],
        yDomain: [0, 1.05],
        xTicks: Math.min(K, 6),
        yTicks: 5,
        xFormat: function (v) { return String(Math.round(v)); },
        yFormat: function (v) { return v.toFixed(2); }
      });
      chart.setScales([0.7, K + 0.3], [0, 1.05]).axes();
      var planned = D.t.map(function (x, i) { return [i + 1, x]; });
      var pts = actual.map(function (x, i) { return [i + 1, x]; });
      chart.line(planned, { color: "var(--line-strong)", width: 1.5, dash: "5 4" });
      chart.line(pts, { color: "var(--series-1)", width: 2.4 });
      chart.dots(pts, { color: "var(--series-1)", r: 3.2 });
      chart.hline(0, { color: "var(--line-strong)", dash: "4 4" });

      read.innerHTML = "<p><b>" + fam + "，K = " + K + "</b>；" +
        "$r$ = " + r.toFixed(2) + "，$\\pi$ = " + pi.toFixed(2) +
        "。实际 I 类错误 = <b>" + typeI.toFixed(4) +
        "</b>；实际功效 = <b>" + power.toFixed(4) +
        "</b>（计划目标 0.0500 / 0.9000）。</p>" +
        "<p>$r<1$ 把信息向末次集中，相关性增强，I 类错误略低于 0.05；" +
        "$r>1$ 把早期信息拉开，相关性减弱，I 类错误略高于 0.05。" +
        "$\\pi$ 主要改变末次信息量，从而改变功效；它对 I 类错误几乎没有影响。</p>";
    }

    kEl.addEventListener("change", draw);
    famEl.addEventListener("change", draw);
    rEl.addEventListener("input", draw);
    piEl.addEventListener("input", draw);
    draw();
  }
  (window.__viz = window.__viz || []).push(init);
})();
</script>
```

> **读图提示**：先把 $r$ 拉到 0.6，再把 $r$ 推到 1.4，观察 I 类错误的方向；然后把 $\pi$ 从 0.85 推到 1.15，观察功效如何跟着末次信息量走。注意：$\pi$ 变化时曲线形状不变，只有末次高度变；$r$ 变化时曲线形状变，末次高度不变。

### 4.2.4 什么时候该改用错误消耗

§4.2 的近似有一个前提：信息水平虽然不等距，但仍“大致可控”，且与已观测的 $Z$ 无关。如果监查委员会按固定日历开会，信息增量可能高度不可预测；如果预计样本量序列会出现极端不平衡，表 4.1 的 0.046–0.055 范围不再有保证。

这时应改用第 8 章的**错误消耗**（error spending）进路。它的优点是：在给定观测信息序列的条件下，I 类错误**精确**满足要求，而不是近似满足。代价是需要事先指定错误消耗函数，并逐次计算消耗掉的 $\alpha$。第 8.6.4 节会以生存数据为例演示；第 17 章会展开生存终点的处理。

> **作者观点**：原书并没有说“显著性水平进路不好”。它说的是：**在信息水平大致等距、且偏离可控时，显著性水平进路简单、稳健、够用；当信息水平高度不可预测时，错误消耗更合适。** 这是两种工具的适用边界，不是新旧替代。

---

## 4.3 一般参数模型

### 4.3.1 渐近典范分布

§4.1–4.2 的框架只要求 $\{Z_1,\ldots,Z_K\}$ 服从典范联合分布，并没有要求数据本身是正态的。对一般参数模型，这个要求在样本量足够大时近似成立。

设观测数据的分布依赖参数向量 $\beta$，在第 $k=1,\ldots,K$ 次分析处得到极大似然估计 $\hat\beta^{(k)}$。原书在 §15.6 陈述并证明（Jennison & Turnbull, 1997a）：在关于统计模型与协变量取值的正则条件下，

\[
\operatorname E(\hat\beta^{(k)})=\beta,
\qquad
\operatorname{Cov}(\hat\beta^{(k_1)},\hat\beta^{(k_2)})
=\operatorname{Var}(\hat\beta^{(k_2)})
\quad(1\le k_1\le k_2\le K),
\]

且当样本量足够大时，$\{\hat\beta^{(1)},\ldots,\hat\beta^{(K)}\}$ 近似多元正态。这个协方差结构与 §3.3 的正态线性模型完全一样：**后一次分析包含了前一次分析的全部信息，所以前一次估计与后一次估计的协方差，等于后一次估计的方差。**

此外，第 $k$ 次分析处 $\beta$ 的 Fisher 信息矩阵之逆，是 $\operatorname{Var}(\hat\beta^{(k)})$ 的一致估计。

> **教学补充：为什么这个结果“和固定样本 MLE 理论一样广”。** 固定样本 MLE 的渐近正态性只需要正则条件（模型可识别、得分函数均值零、信息矩阵正定、局部一致性等）。成组序贯版本多要求一件事：每次分析时样本量都足够大，使渐近近似在第一次分析就成立。原书特别提醒：**第一组观测要足够大**，否则第一次分析的 Wald 统计量可能偏离正态，后面的边界计算就失去基础。

### 4.3.2 用软件输出构造 $Z_k$

设要检验

\[
H_0:\mathbf c^T\beta=\gamma,
\]

双侧 I 类错误 $\alpha$，在 $\mathbf c^T\beta=\gamma\pm\delta$ 处功效 $1-\beta$。第 $k$ 次分析有估计 $\hat\beta^{(k)}$ 与估计方差矩阵 $\widehat{\operatorname{Var}}(\hat\beta^{(k)})$。令

\[
\hat\theta^{(k)}=\mathbf c^T\hat\beta^{(k)}-\gamma,
\qquad
\hat{\mathcal I}_k
=\left\{\mathbf c^T\widehat{\operatorname{Var}}(\hat\beta^{(k)})\mathbf c\right\}^{-1},
\]

则

\[
Z_k=\hat\theta^{(k)}\sqrt{\hat{\mathcal I}_k}
\ \dot\sim\ N\!\left(\theta\sqrt{\mathcal I_k},1\right),
\qquad \theta=\mathbf c^T\beta-\gamma.
\]

由 §4.3.1 的协方差结构，$\{Z_1,\ldots,Z_K\}$ 近似具有典范联合分布。于是五步法照常：选检验与 $K$，算 $R$，令

\[
\mathcal I_k=\frac{k}{K}R\,\mathcal I_{f,2},
\]

设计研究使这些信息水平能够达到，然后应用停止规则。

> **作者观点**：原书强调，许多统计软件在拟合模型后会例行给出 $\hat\beta$ 与方差矩阵，所以“直接用软件输出做成组序贯检验并不困难”。这不是说软件会自动处理序贯性；而是说，**信息量与 $Z_k$ 的构造可以完全交给软件，序贯边界与停止规则仍由设计者负责**。

### 4.3.3 信息与样本量的关系

要设计研究，必须知道在所假设的模型下信息如何随样本量增长。一般原则是：

- 若固定样本试验的样本量公式或表格已经给出，就把它乘以膨胀因子 $R$；
- 若信息与样本量成正比，最大样本量就是固定样本量乘以 $R$；
- 若信息与事件数成正比（生存数据），就把目标信息量换算成目标事件数；
- 若信息依赖基线变量或方差，就用设计阶段的合理猜测值，并在执行阶段用观测信息水平校正。

接下来的三节分别处理二元数据、生存数据与未知方差的正态数据。它们的技术细节不同，但骨架都是同一个五步法。

---

## 4.4 二元数据：比例的成组序贯检验

### 4.4.1 单样本问题

设 $X_1,X_2,\ldots$ 独立同分布 $B(p)$，要检验

\[
H_0:p=p_0.
\]

第 $k$ 次分析有 $n_k$ 个观测，估计

\[
\hat p^{(k)}=\frac{1}{n_k}\sum_{i=1}^{n_k}X_i,
\qquad
\operatorname E(\hat p^{(k)})=p,
\qquad
\operatorname{Var}(\hat p^{(k)})=\frac{p(1-p)}{n_k}.
\]

由 §4.3.1，$\{\hat p^{(1)},\ldots,\hat p^{(K)}\}$ 近似多元正态，且

\[
\operatorname{Cov}(\hat p^{(k_1)},\hat p^{(k_2)})
=\operatorname{Var}(\hat p^{(k_2)})
\quad(k_1\le k_2).
\]

当 $p$ 接近 $p_0$ 时，用原假设方差近似：

\[
\operatorname{Var}(\hat p^{(k)})\simeq\frac{p_0(1-p_0)}{n_k}.
\]

令 $\theta=p-p_0$，定义信息量

\[
\mathcal I_k=\frac{n_k}{p_0(1-p_0)},
\]

标准化统计量

\[
Z_k=(\hat p^{(k)}-p_0)\sqrt{\mathcal I_k}
=\frac{\hat p^{(k)}-p_0}{\sqrt{p_0(1-p_0)/n_k}}.
\]

当 $p$ 接近 $p_0$ 时，$\{Z_1,\ldots,Z_K\}$ 近似具有典范联合分布。于是第 2 章的边界可以直接使用。

**例：单样本比例。** 检验 $H_0:p=0.6$，双侧备择，$\alpha=0.05$，在 $p=0.4$ 与 $p=0.8$ 处功效 $0.9$，用 Pocock 检验、$K=4$。

取 $\delta=0.2$，由 (4.6)：

\[
\mathcal I_{f,2}
=\frac{(1.960+1.282)^2}{0.2^2}
=262.7.
\]

从表 2.2 取 $R_P(4,0.05,0.1)=1.183$，所以

\[
\mathcal I_K=1.183\times262.7=310.8.
\]

由 $\mathcal I_k=n_k/(0.6\times0.4)=n_k/0.24$，解 $n_4/0.24=310.8$ 得 $n_4=74.6$，取 4 的倍数得 $n_4=76$，即四组、每组 19 个观测。

检验统计量为

\[
Z_k=(\hat p^{(k)}-0.6)\sqrt{\frac{19k}{0.24}},
\]

在 $|Z_k|\ge C_P(4,0.05)=2.361$ 时拒绝，即

\[
|\hat p^{(k)}-0.6|\ge\frac{0.265}{\sqrt k}.
\]

> **教学补充：两个容易被忽略的问题。** 第一，$\operatorname{Var}(\hat p^{(k)})$ 依赖真实的 $p$。上面的计算在 I 类错误与功效两处都用了 $p_0(1-p_0)/n_k=0.24/n_k$；但在 $p=0.8$ 处真实方差是 $0.16/n_k$，所以该备择下的实际功效高于 0.9。第二，二元数据是离散的，小样本时正态近似不能很好刻画尾部。第 16 章会给出精确计算，并用来微调这里的正态近似。

### 4.4.2 两样本比例

设 $X_{Ai}\sim B(p_A)$，$X_{Bi}\sim B(p_B)$，要检验

\[
H_0:p_A=p_B.
\]

第 $k$ 次分析两臂样本量为 $n_{Ak},n_{Bk}$，估计

\[
\hat p_A^{(k)}=\frac{1}{n_{Ak}}\sum_{i=1}^{n_{Ak}}X_{Ai},
\qquad
\hat p_B^{(k)}=\frac{1}{n_{Bk}}\sum_{i=1}^{n_{Bk}}X_{Bi}.
\]

令 $\bar p=(p_A+p_B)/2$。在 $H_0$ 下 $p_A=p_B=\bar p$，差值的信息量为

\[
\mathcal I_k
=\left\{\bar p(1-\bar p)\left(n_{Ak}^{-1}+n_{Bk}^{-1}\right)\right\}^{-1}.
\]

$\bar p$ 未知，用合并估计

\[
\tilde p_k
=\frac{\sum_{i=1}^{n_{Ak}}X_{Ai}+\sum_{i=1}^{n_{Bk}}X_{Bi}}
{n_{Ak}+n_{Bk}}
\]

估计，得到

\[
\hat{\mathcal I}_k
=\left\{\tilde p_k(1-\tilde p_k)\left(n_{Ak}^{-1}+n_{Bk}^{-1}\right)\right\}^{-1}.
\tag{4.7}
\]

检验统计量为

\[
Z_k=(\hat p_B^{(k)}-\hat p_A^{(k)})\sqrt{\hat{\mathcal I}_k}.
\]

当 $p_B-p_A$ 较小时，$\{Z_1,\ldots,Z_K\}$ 近似具有典范联合分布，可以应用第 2 章的任何一种检验。

**例：两样本比例。** 检验 $H_0:p_A=p_B$，双侧，$\alpha=0.05$，在 $|p_B-p_A|=0.2$ 处功效 $0.8$，用 O'Brien–Fleming 检验、$K=8$。

由 (4.6)：

\[
\mathcal I_{f,2}
=\frac{(1.960+0.842)^2}{0.2^2}
=196.2.
\]

从表 2.4 取 $R_B(8,0.05,0.2)=1.037$，所以

\[
\mathcal I_K=1.037\times196.2=203.5.
\]

假设最坏情形 $\bar p=0.5$，且 $n_{Ak}=n_{Bk}=n_k$，则

\[
\mathcal I_k=\{0.25\times2/n_k\}^{-1}=2n_k.
\]

解 $2n_8=203.5$ 得 $n_8=101.7$，取 8 的倍数得 $n_8=104$，即每个治疗八组、每组 13 个观测。

检验统计量为

\[
Z_k=(\hat p_B^{(k)}-\hat p_A^{(k)})
\sqrt{\frac{6.5k}{\tilde p_k(1-\tilde p_k)}},
\]

在

\[
|Z_k|\ge C_B(8,0.05)\sqrt{\frac{8}{k}}
=2.072\sqrt{\frac{8}{k}}
\]

时拒绝，即

\[
|\hat p_B^{(k)}-\hat p_A^{(k)}|
\ge\frac{2.30\sqrt{\tilde p_k(1-\tilde p_k)}}{k}.
\]

> **作者观点**：原书在这里再次强调，$\bar p$ 在设计阶段未知，但 $\mathcal I_k$ 作为 $\bar p$ 的函数在远离 0 与 1 时变化缓慢，所以不需要很精确的估计。取 $\bar p=0.5$ 是保守的：真实 $\bar p$ 偏离 0.5 时，信息会更大，实际功效高于规定值。这个“最坏情形”思路与单样本的 $p_0(1-p_0)$ 近似是同一逻辑。

> **教学补充：为什么两样本的 $\tilde p_k$ 要用合并估计。** 在原假设下两臂共同响应概率相同，合并估计比单臂估计更稳定；它也让 $\hat{\mathcal I}_k$ 在 $H_0$ 附近有更好的性质。若用单臂 $\hat p_A$ 或 $\hat p_B$ 估计方差，虽然也一致，但小样本下波动更大，且可能在极端比例时给出不稳定的信息量。

---

## 4.5 生存数据：成组序贯对数秩检验

### 4.5.1 风险率与比例风险

设 $T$ 是取正值的连续随机变量，密度 $f(t)$，生存函数

\[
S(t)=\Pr\{T>t\}=\int_t^\infty f(u)\,du,
\]

风险率

\[
h(t)=\frac{f(t)}{S(t)}.
\]

$h(t)$ 可以解释为

\[
h(t)=\lim_{\Delta t\to0}\frac{1}{\Delta t}
\Pr\{T\in(t,t+\Delta t)\mid T>t\}.
\]

在比例风险模型中，治疗 A 的风险率为 $h(t)$，治疗 B 为 $\lambda h(t)$。兴趣集中在风险比 $\lambda$；$h(t)$ 是未知的基线风险，通常不是主要目标。无治疗差异对应 $\lambda=1$，即 $\theta=\log\lambda=0$。

> **教学补充：为什么用 $\log\lambda$ 而不是 $\lambda$。** $\lambda$ 必须为正，$\log\lambda$ 可以在整个实轴上取值，且 $\lambda=1$ 对应 $\log\lambda=0$。Wald 型统计量在 $\theta=\log\lambda$ 尺度上更接近正态；风险比 $\lambda$ 的置信区间通常通过对 $\log\lambda$ 的区间取指数得到。

### 4.5.2 对数秩得分与信息量

设第 $k$ 次分析时观察到 $d_k$ 个未删失失败，失败时间为

\[
\tau_{1,k}<\tau_{2,k}<\cdots<\tau_{d_k,k}.
\]

假设没有并列（ties）。在时间 $\tau_{i,k}$ 紧邻之前，治疗 A 与 B 的风险人数分别为 $r_{iA,k}$ 与 $r_{iB,k}$。对数秩得分统计量为

\[
S_k=\sum_{i=1}^{d_k}\left(
\delta_{iB,k}-\frac{r_{iB,k}}{r_{iA,k}+r_{iB,k}}
\right),
\tag{4.8}
\]

其中 $\delta_{iB,k}=1$ 表示 $\tau_{i,k}$ 处的失败发生在治疗 B，否则为 0。

在 $\lambda=1$ 下，$S_k$ 的方差近似为各 $\delta_{iB,k}$ 在给定风险人数下的条件方差之和：

\[
\operatorname{Var}(S_k)
\simeq\sum_{i=1}^{d_k}
\frac{r_{iA,k}r_{iB,k}}{(r_{iA,k}+r_{iB,k})^2}.
\]

这个方差也是 $\theta=\log\lambda$ 在 $\lambda=1$ 处的信息量，所以

\[
\mathcal I_k=\widehat{\operatorname{Var}}(S_k)
=\sum_{i=1}^{d_k}
\frac{r_{iA,k}r_{iB,k}}{(r_{iA,k}+r_{iB,k})^2}.
\tag{4.9}
\]

当 $\lambda$ 接近 1、$\theta$ 接近 0 且 $\mathcal I_k$ 足够大时，

\[
S_k\sim N(\theta\mathcal I_k,\mathcal I_k).
\]

给定观测信息序列，$\{S_1,\ldots,S_K\}$ 的联合分布近似为第 3 章 (3.2) 的得分统计量标准形式。定义 $\hat\theta^{(k)}=S_k/\mathcal I_k$ 或 $Z_k=S_k/\sqrt{\mathcal I_k}$，同样得到标准联合分布。

> **作者观点**：原书把对数秩的联合分布归功于 Harrington、Fleming & Green (1982) 与 Tsiatis (1982a) 的渐近理论，并引用 Gail、DeMets & Slud (1982)、Jennison & Turnbull (1984)、DeMets & Gail (1985)、Jennison (1992) 的模拟研究说明小样本准确性。这里的分工很清楚：**渐近理论给分布，模拟研究给“多大样本才算够”的经验。**

**例：对数秩设计。** 检验 $H_0:\lambda=1$，双侧 $\alpha=0.05$，在 $\lambda=1.5$ 或 $0.667$ 处功效 $0.8$，用 O'Brien–Fleming 检验、$K=5$。

$\lambda=1.5$ 对应 $\theta=\log1.5=0.405$；$\lambda=0.667$ 对应 $\theta=-0.405$。由 (4.6)：

\[
\mathcal I_{f,2}
=\frac{(1.960+0.842)^2}{0.405^2}
=47.85.
\]

从表 2.4 取 $R_B(5,0.05,0.2)=1.028$，所以

\[
\mathcal I_K=47.85\times1.028=49.19.
\]

目标信息序列为

\[
\mathcal I_k=49.19\left(\frac{k}{5}\right),
\qquad k=1,\ldots,5.
\]

实际中很难精确达到这些水平，因为观测信息取决于死亡与删失的实现模式。不过，若两臂风险人数随时间大致相等（$\lambda$ 接近 1 时理应如此），则 $r_{iA,k}\approx r_{iB,k}$，于是

\[
\mathcal I_k\approx\frac{d_k}{4}.
\]

因此，研究结束约需

\[
4\times49.19\approx197
\]

例死亡。各臂样本量与研究时长应据此选择，同时考虑竞争风险与研究结束删失。

O'Brien–Fleming 检验的停止规则为

\[
|Z_k|=\left|\frac{S_k}{\sqrt{\mathcal I_k}}\right|
\ge2.040\sqrt{\frac{5}{k}},
\qquad k=1,\ldots,5.
\]

若到第 5 次分析仍未拒绝，则接受 $H_0$。

> **教学补充：$d_k/4$ 是怎么来的。** 若两臂风险人数相等，$r_{iA}=r_{iB}=r_i/2$，则
> \[
> \frac{r_{iA}r_{iB}}{(r_{iA}+r_{iB})^2}
> =\frac{(r_i/2)(r_i/2)}{r_i^2}=\frac14.
> \]
> 对 $d_k$ 个失败求和，得到 $\mathcal I_k\approx d_k/4$。这个近似只在两臂风险人数接近相等时成立；若分配严重不平衡，实际信息会小于 $d_k/4$，需要更多事件。

> **作者观点**：原书在生存例子结尾再次提到错误消耗：当监查委员会按固定日历开会时，相邻分析之间的信息增长很可能高度不均；此时错误消耗进路“在给定观测信息序列的条件下精确满足 I 类错误要求”。第 8.6.4 节会以生存数据演示，第 17 章会展开。

---

## 4.6 成组序贯 $t$ 检验

### 4.6.1 未知方差：把 Z 边界套在 t 上

正态线性模型里，除了参数向量 $\beta$，通常还要估计方差 $\sigma^2$。沿用 §3.3 的设置：第 $k$ 次分析有 $\hat\beta^{(k)}$，且

\[
\operatorname{Var}(\hat\beta^{(k)})=\mathbf V_k\sigma^2,
\]

其中 $\mathbf V_k$ 已知（由设计矩阵决定），$s_k^2$ 是 $\sigma^2$ 的通常无偏估计。于是

\[
s_k^2\sim\frac{\sigma^2\chi^2_{n_k-p}}{n_k-p},
\]

其中 $n_k$ 是第 $k$ 次分析的总观测数，$p$ 是模型参数个数。

要检验 $H_0:\mathbf c^T\beta=\gamma$。当 $\sigma^2$ 已知时，

\[
Z_k=\frac{\mathbf c^T\hat\beta^{(k)}-\gamma}
{\sqrt{\mathbf c^T\mathbf V_k\mathbf c\,\sigma^2}};
\]

当 $\sigma^2$ 未知时，把 $\sigma^2$ 换成 $s_k^2$：

\[
T_k=\frac{\mathbf c^T\hat\beta^{(k)}-\gamma}
{\sqrt{\mathbf c^T\mathbf V_k\mathbf c\,s_k^2}}.
\tag{4.10}
\]

$T_k$ 边际服从 $t_{n_k-p}$。

Pocock (1977) 的建议是：**仍然用 Z 统计量的名义双侧水平 $2\{1-\Phi(c_k)\}$，但把它应用到 $t$ 统计量上。** 也就是说，在第 $k$ 次分析拒绝 $H_0$，若

\[
|T_k|\ge t_{n_k-p,\,1-\Phi(c_k)},
\]

其中 $t_{\nu,q}$ 是自由度为 $\nu$ 的 $t$ 分布上 $q$ 分位点：

\[
\Pr\{T>t_{\nu,q}\}=q,\qquad T\sim t_\nu.
\]

若到第 $K$ 次分析仍未拒绝，则接受 $H_0$。

> **关键区别：边际尾部相同，联合分布不同。** 按上述 $t$ 边界规则构造，每个 $T_k$ 的边际双侧尾部概率**恰好**是 $2\{1-\Phi(c_k)\}$，与 Z 版本相同。但 $T_1,\ldots,T_K$ 的联合分布不是典范多元正态，而是多元 $t$ 型分布，相关系数也受自由度影响。因此总 I 类错误只是**近似**等于 $\alpha$。原书说“已有研究表明这一近似出奇地准确”，指的就是这个。

### 4.6.2 功效近似 (4.11) 与 (4.12)

保证功效比保证 I 类错误更难，因为功效依赖未知的 $\sigma^2$。设计时只能用 $\sigma^2$ 的估计值选组规模；但对任意给定的 $\sigma^2$，可以求功效的近似。

最终分析处关于 $\mathbf c^T\beta$ 的信息量为

\[
\{\operatorname{Var}(\mathbf c^T\hat\beta^{(K)})\}^{-1}
=(\mathbf c^T\mathbf V_K\mathbf c\,\sigma^2)^{-1}.
\]

与方差已知情形类比：成组序贯 $t$ 检验在给定备择下的功效，近似等于一个固定样本 $t$ 检验的功效，而后者的信息量是前者的 $1/R(K,\alpha,\beta)$ 倍。也就是说，要找固定样本估计 $\hat\beta$ 满足

\[
\operatorname{Var}(\mathbf c^T\hat\beta)
=R(K,\alpha,\beta)\operatorname{Var}(\mathbf c^T\hat\beta^{(K)}).
\]

若第 $K$ 次分析有 $n_K-p$ 个自由度估计 $\sigma^2$，则固定样本检验统计量在 $H_0$ 下服从 $t_{n_K-p}$；在 $\mathbf c^T\beta-\gamma=\delta$ 时服从非中心 $t$ 分布

\[
T\!\left(n_K-p;\ \frac{\delta}{\sqrt{R(K,\alpha,\beta)\mathbf c^T\mathbf V_K\mathbf c\,\sigma^2}}\right),
\]

其中 $T(\nu;\xi)$ 表示自由度 $\nu$、非中心参数 $\xi$ 的非中心 $t$ 分布。当 $\delta>0$ 时，用很大的负 $t$ 统计量拒绝 $H_0$ 的概率可以忽略，所以功效近似为

\[
\Pr\left\{
T\!\left(n_K-p;\
\frac{\delta}{\sqrt{R(K,\alpha,\beta)\mathbf c^T\mathbf V_K\mathbf c\,\sigma^2}}\right)
\ge t_{n_K-p,\,1-\alpha/2}
\right\}.
\tag{4.11}
\]

这就是 (4.11)。若 $n_K-p$ 很大，可以忽略估计 $\sigma^2$ 的误差，得到更粗但更简单的近似：

\[
\Phi\left(
\frac{\delta}{\sqrt{R(K,\alpha,\beta)\mathbf c^T\mathbf V_K\mathbf c\,\sigma^2}}
-\Phi^{-1}(1-\alpha/2)
\right).
\tag{4.12}
\]

这就是 (4.12)。

> **教学补充：$R$ 的循环依赖。** (4.11) 右边的 $R(K,\alpha,\beta)$ 依赖我们正在计算的目标功效 $1-\beta$。看起来是循环定义，但第 2 章的表显示 $R_P,R_B,R_{WT}$ 随 $\beta$ 变化很小。实际操作：先用一个合理的目标功效（例如 0.8 或 0.9）取 $R$，算一次功效；若结果与目标差得多，再用新功效对应的 $R$ 迭代一次。通常一次迭代就够。

### 4.6.3 表 4.3：自由度低时会发生什么

原书用 100 万次模拟估计了成组序贯 $t$ 检验的实际 I 类错误与功效。设计目标为 $\alpha=0.05$、在某个备择下功效 $0.8$；$\delta$ 通过 (4.11) 的非中心参数隐式确定。$\nu_k=(\nu_K+2)(k/K)-2$，且 $\operatorname{Var}(\mathbf c^T\hat\beta^{(k)})=(K/k)\operatorname{Var}(\mathbf c^T\hat\beta^{(K)})$。

| 检验 | $K$ | $\nu_K$ | 实际 I 类 | 实际功效 | 已知 $\sigma^2$ 时功效 |
|---|---|---:|---:|---:|---:|
| Pocock | 3 | 7 | 0.058 | 0.744 | 0.905 |
| Pocock | 3 | 13 | 0.054 | 0.772 | 0.858 |
| Pocock | 5 | 13 | 0.058 | 0.762 | 0.858 |
| Pocock | 5 | 23 | 0.055 | 0.779 | 0.833 |
| Pocock | 8 | 22 | 0.057 | 0.772 | 0.834 |
| Pocock | 8 | 38 | 0.055 | 0.785 | 0.820 |
| OBF | 3 | 7 | 0.054 | 0.795 | 0.905 |
| OBF | 3 | 13 | 0.052 | 0.798 | 0.858 |
| OBF | 5 | 13 | 0.054 | 0.796 | 0.858 |
| OBF | 5 | 23 | 0.052 | 0.798 | 0.833 |
| OBF | 8 | 22 | 0.053 | 0.798 | 0.834 |
| OBF | 8 | 38 | 0.052 | 0.800 | 0.820 |
| WT ($\Delta=0.25$) | 3 | 7 | 0.056 | 0.783 | 0.905 |
| WT ($\Delta=0.25$) | 3 | 13 | 0.054 | 0.791 | 0.858 |
| WT ($\Delta=0.25$) | 5 | 13 | 0.056 | 0.789 | 0.858 |
| WT ($\Delta=0.25$) | 5 | 23 | 0.053 | 0.794 | 0.833 |
| WT ($\Delta=0.25$) | 8 | 22 | 0.055 | 0.793 | 0.834 |
| WT ($\Delta=0.25$) | 8 | 38 | 0.053 | 0.795 | 0.820 |

（I 类错误的标准误约 0.0002，功效的标准误约 0.0004。）

读表要点：

1. **I 类错误略高于 0.05**，最低 0.052、最高 0.058；自由度越低，偏离越大。
2. **Pocock 的偏离最大**，因为它在极早期分析就提供停止机会，而早期 $t$ 的自由度可能非常低。
3. **OBF 最接近目标**，因为早期边界宽，早期拒绝概率很小。
4. **实际功效低于 0.8**，Pocock 在 $K=3,\nu_K=7$ 时只有 0.744；OBF 在同情形下 0.795，几乎达标。
5. 最后一列“已知 $\sigma^2$ 时功效”是同一设计在方差已知时的功效，用来显示“估计方差”本身损失了多少。$K=3$ 时损失最大（0.905 → 0.744），因为每次分析只有很少的自由度。

> **作者观点**：原书指出，若需要精确的 I 类错误，可以用数值精确计算构造特定边界形状的检验，见 §15.4、§31.6.2 与 Jennison & Turnbull (1991b)。(4.11) 在自由度相当高时是准确的功效估计，但自由度低时会高估功效；偏差主要来自用 $\nu_K$ 设定目标信息，而早期 $t$ 检验的自由度比 $\nu_K$ 小。

### 交互演示：图 4.2　自由度低时，$t$ 检验的功效去哪里了

这张图把表 4.3 的“实际功效”画成图：横轴是末次自由度 $\nu_K$，纵轴是实际功效，水平虚线是目标 0.8。选择检验类型与 $K$，可以看到 Pocock 在低自由度时掉得最厉害，OBF 最稳。

```html
<div class="viz" data-viz>
  <div class="viz-head">
    <p class="viz-title">图 4.2　成组序贯 $t$ 检验的实际功效与末次自由度</p>
    <p class="viz-sub">数据取自原书表 4.3（100 万次模拟）；不是教学构造。图中只画“实际功效”，读数栏同时给出 I 类错误与已知 $\sigma^2$ 时的功效。</p>
  </div>
  <div class="viz-body">
    <div class="viz-controls">
      <div class="ctl">
        <label for="v4t-family">检验类型</label>
        <select id="v4t-family">
          <option value="Pocock" selected>Pocock</option>
          <option value="OBF">O'Brien–Fleming</option>
          <option value="WT">Wang–Tsiatis（Δ=0.25）</option>
        </select>
      </div>
      <div class="ctl">
        <label for="v4t-k">分析次数 $K$</label>
        <select id="v4t-k">
          <option value="3">3</option>
          <option value="5" selected>5</option>
          <option value="8">8</option>
        </select>
      </div>
    </div>
    <div id="v4t-chart"></div>
    <div class="viz-readout" id="v4t-readout"></div>
    <div class="viz-legend">
      <span class="item"><span class="swatch" style="background:var(--series-1)"></span>K = 3</span>
      <span class="item"><span class="swatch" style="background:var(--series-2)"></span>K = 5</span>
      <span class="item"><span class="swatch" style="background:var(--series-3)"></span>K = 8</span>
    </div>
  </div>
</div>
<script>
(function () {
  function init() {
    var host = document.getElementById("v4t-chart");
    if (!host || !window.Sequential) return;
    var S = window.Sequential;
    var famEl = document.getElementById("v4t-family");
    var kEl = document.getElementById("v4t-k");
    var read = document.getElementById("v4t-readout");

    var DATA = {
      Pocock: {
        3: [{ nu: 7, typeI: 0.058, power: 0.744, known: 0.905 },
            { nu: 13, typeI: 0.054, power: 0.772, known: 0.858 }],
        5: [{ nu: 13, typeI: 0.058, power: 0.762, known: 0.858 },
            { nu: 23, typeI: 0.055, power: 0.779, known: 0.833 }],
        8: [{ nu: 22, typeI: 0.057, power: 0.772, known: 0.834 },
            { nu: 38, typeI: 0.055, power: 0.785, known: 0.820 }]
      },
      OBF: {
        3: [{ nu: 7, typeI: 0.054, power: 0.795, known: 0.905 },
            { nu: 13, typeI: 0.052, power: 0.798, known: 0.858 }],
        5: [{ nu: 13, typeI: 0.054, power: 0.796, known: 0.858 },
            { nu: 23, typeI: 0.052, power: 0.798, known: 0.833 }],
        8: [{ nu: 22, typeI: 0.053, power: 0.798, known: 0.834 },
            { nu: 38, typeI: 0.052, power: 0.800, known: 0.820 }]
      },
      WT: {
        3: [{ nu: 7, typeI: 0.056, power: 0.783, known: 0.905 },
            { nu: 13, typeI: 0.054, power: 0.791, known: 0.858 }],
        5: [{ nu: 13, typeI: 0.056, power: 0.789, known: 0.858 },
            { nu: 23, typeI: 0.053, power: 0.794, known: 0.833 }],
        8: [{ nu: 22, typeI: 0.055, power: 0.793, known: 0.834 },
            { nu: 38, typeI: 0.053, power: 0.795, known: 0.820 }]
      }
    };

    function draw() {
      var fam = famEl.value;
      var Ksel = +kEl.value;
      var chart = new S.Chart(host, {
        height: 340,
        margin: { top: 16, right: 22, bottom: 46, left: 72 },
        xLabel: "末次自由度 ν_K",
        yLabel: "实际功效",
        xDomain: [5, 40],
        yDomain: [0.73, 0.81],
        xTicks: 6,
        yTicks: 5,
        yFormat: function (v) { return v.toFixed(2); }
      });
      chart.setScales([5, 40], [0.73, 0.81]).axes();
      chart.hline(0.8, { color: "var(--line-strong)", dash: "5 4", label: "目标 0.8" });
      [3, 5, 8].forEach(function (K, idx) {
        var pts = DATA[fam][K].map(function (d) { return [d.nu, d.power]; });
        var col = "var(--series-" + (idx + 1) + ")";
        chart.line(pts, { color: col, width: 2.1, opacity: K === Ksel ? 1 : 0.35 });
        chart.dots(pts, { color: col, r: K === Ksel ? 4 : 2.6 });
      });

      var rows = DATA[fam][Ksel].map(function (d) {
        return "<li>ν_K = " + d.nu + "：I 类错误 <b>" + d.typeI.toFixed(3) +
          "</b>；实际功效 <b>" + d.power.toFixed(3) +
          "</b>；已知 σ² 时 " + d.known.toFixed(3) + "</li>";
      }).join("");

      // 用第一个分析展示 t 边界相对 Z 边界的膨胀
      var K = Ksel;
      var t = S.equalTimes(K);
      var bounds = fam === "Pocock"
        ? new Array(K).fill(S.pocockBoundary(K, 0.05, t, 121))
        : fam === "OBF"
          ? S.obfBoundary(K, 0.05, t, 121).bounds
          : S.wangTsiatisBoundary(K, 0.05, 0.25, t, 121).bounds;
      var nu1 = (DATA[fam][K][0].nu + 2) / K - 2;
      var t1 = S.qt(S.pnorm(bounds[0]), nu1);
      var ratio = t1 / bounds[0];
      var ratioText = ratio > 100 ? ">100（极端宽）" : ratio.toFixed(2);

      read.innerHTML = "<p><b>" + fam + "，K = " + K + "</b></p><ul>" + rows + "</ul>" +
        "<p>以较小自由度的情形为例：第 1 次分析 $\\nu_1$ = " + nu1.toFixed(2) +
        "，Z 边界 $c_1$ = " + bounds[0].toFixed(3) +
        "，对应的 $t$ 边界 = " + (t1 > 1000 ? ">1000" : t1.toFixed(3)) +
        "，是 Z 边界的 <b>" + ratioText + " 倍</b>。自由度越低，早期 $t$ 边界越宽；" +
        "这正是 Pocock 在低自由度时 I 类错误偏高、功效偏低的主要原因。</p>";
    }

    famEl.addEventListener("change", draw);
    kEl.addEventListener("change", draw);
    draw();
  }
  (window.__viz = window.__viz || []).push(init);
})();
</script>
```

> **读图提示**：先选 Pocock、K=3，看最低点（ν_K=7）的实际功效只有 0.744；再切到 OBF，同一点是 0.795。然后看读数栏的“t 边界 / Z 边界”倍数：自由度越低，倍数越大。这解释了为什么“把 Z 边界直接套在 t 上”在早期分析最危险。

### 4.6.4 两个完整例子（译本缺页，据英文 PDF 补读）

> **版本说明**：中文译本 `chapter15.html` 到印刷页 76 的 §4.6.1 为止，缺印刷页 77–81 的 §4.6.2。下面两个例子依据英文 PDF 印刷页 79–81 补读；公式与数字已与英文原文逐条核对。这是本讲唯一需要回英文补读的缺口。

#### 例 1：两治疗比较（$K=4$，$\alpha=0.01$）

设 $X_{Ai}\sim N(\mu_A,\sigma^2)$，$X_{Bi}\sim N(\mu_B,\sigma^2)$，要检验

\[
H_0:\mu_A=\mu_B
\]

对抗双侧备择，$\alpha=0.01$，用 O'Brien–Fleming 检验、$K=4$。每组每臂 $m$ 个观测。第 $k$ 次分析的 $t$ 统计量为

\[
T_k=\frac{\sum_{i=1}^{mk}X_{Ai}-\sum_{i=1}^{mk}X_{Bi}}
{\sqrt{2mk\,s_k^2}},
\]

其中

\[
s_k^2=\frac{\sum_{i=1}^{mk}(X_{Ai}-\bar X_A^{(k)})^2+
\sum_{i=1}^{mk}(X_{Bi}-\bar X_B^{(k)})^2}{2(mk-1)}.
\]

由表 2.3，$C_B(4,0.01)=2.609$，所以

\[
c_k=2.609\sqrt{\frac{4}{k}}=\frac{5.218}{\sqrt k},
\qquad k=1,\ldots,4.
\]

检验在

\[
|T_k|\ge t_{2mk-2,\,1-\Phi(5.218/\sqrt k)}
\]

时拒绝 $H_0$。

设资源允许总样本量 64，即每臂 32，$m=8$。最终 $\operatorname{Var}(\hat\mu_A-\hat\mu_B)=\sigma^2/16$。用 (4.11) 近似，取 $R_B(4,0.01,0.1)=1.010$，在 $\mu_A-\mu_B=\pm\sigma$ 时

\[
\Pr\left\{
T\!\left(62;\ \sqrt{\frac{16}{1.010}}\right)
\ge t_{62,0.005}
\right\}=0.903.
\]

原书用 100 万次模拟得到 I 类错误 0.0101、功效 0.9021，标准误分别为 0.0001 与 0.0003。我们的 R 脚本用 20 万次模拟得到 0.0099 与 0.9007，与解析近似 0.9027 一致（差异在模拟误差内）。

这个例子说明：**当 $\sigma^2$ 未知时，无法精确设计功效；只能在一个合理的 $\sigma^2$ 值或上界下评估。** 若 $\sigma$ 比预期大，实际功效会低于 0.903；若 $\sigma$ 比预期小，实际功效会更高。

#### 例 2：协变量调整（$K=6$，$\alpha=0.05$）

回到 §3.3.2.2 的协变量调整例子。要检验治疗效应 $H_0:\beta_1=0$，$\alpha=0.05$，用 O'Brien–Fleming 检验、$K=6$，在 $\beta_1=\pm0.5$ 处目标功效 $0.8$。

第 $k$ 次分析有

\[
\hat\beta_1^{(k)}\sim N\left(\beta_1,\{(\mathbf D^{(k)T}\mathbf D^{(k)})^{-1}\}_{11}\sigma^2\right),
\]

$t$ 统计量为

\[
T_k=\frac{\hat\beta_1^{(k)}}
{\sqrt{\{(\mathbf D^{(k)T}\mathbf D^{(k)})^{-1}\}_{11}s_k^2}},
\qquad k=1,\ldots,6,
\]

其中

\[
s_k^2=\frac{(\mathbf X^{(k)}-\mathbf D^{(k)}\hat\beta^{(k)})^T
(\mathbf X^{(k)}-\mathbf D^{(k)}\hat\beta^{(k)})}{n_k-p}
\sim\frac{\sigma^2\chi^2_{n_k-p}}{n_k-p}.
\]

若治疗分配在协变量上平衡，则

\[
\operatorname{Var}(\hat\beta_1^{(k)})\approx\frac{4\sigma^2}{n_k},
\qquad k=1,\ldots,6,
\]

其中 $n_k$ 是第 $k$ 次分析的患者数，两臂各半。设 $\sigma^2=1.2$ 是合理值，已知方差检验要求

\[
\left(\frac{4\times1.2}{n_6}\right)^{-1}
=R_B(6,0.05,0.2)\frac{(1.960+0.842)^2}{0.5^2}
=1.032\times31.40=32.41.
\]

解 \(n_6=156\)，即 \(n_k=26k\)。最终

\[
\operatorname{Var}(\hat\beta_1^{(6)})\approx\frac{4\sigma^2}{156}
=\frac{\sigma^2}{39}.
\]

设 $p=6$（1 个治疗效应 + 5 个协变量），用 (4.11)：

\[
\Pr\left\{
T\!\left(150;\ \frac{0.5}{\sqrt{1.032\sigma^2/39}}\right)
\ge t_{150,0.025}
\right\}.
\]

当 $\sigma^2=1.2$ 时，这个概率为 0.796，非常接近目标 0.8；当 $\sigma^2=1.0$ 时为 0.86；当 $\sigma^2=1.5$ 时只有 0.70。我们的 R 复算给出 0.7961、0.8630、0.7032，与原文一致。

> **原书问题记录：§4.6.2.2 的 $C_B(6,0.05)$。** 英文原文写“Table 2.3 gives $C_B(6,0.05)=2.503$. Hence, $c_k=2.503\sqrt{6/k}=6.131/\sqrt k$”。但表 2.3 给的是 $C_B(6,0.05)=2.053$；我们的数值复算也是 2.053。对应的边界应为
> \[
> c_k=2.053\sqrt{\frac{6}{k}}=\frac{5.029}{\sqrt k}.
> \]
> 2.503 很可能是 2.053 的 digit transposition。若照 2.503 实施，总 I 类错误约为 0.0147，而不是 0.05；下面的功效计算不依赖这个常数（它只用 $R$ 与非中心参数），所以 0.796 等数字不受影响。教程保留原文并标注，不替原书改公式。

> **作者观点**：原书在例 2 结尾说，若 $\sigma^2$ 未知，选样本量时应考虑一族合理的 $\sigma^2$ 值，并记住“只有最大合理 $\sigma^2$ 下的功效才有把握”。若要在给定备择下达到指定功效，可以在研究过程中用当前方差估计重新计算样本量；第 18 章会讨论这类方法，包括产生单一终末检验的adaptive设计，以及同时更新原假设检验与目标样本量的成组序贯设计。

---

## 案例：监查时点漂移下的设计复核（教学构造）

> **数据说明**：本案例的参数与监查时点是为教学构造的，不是原书案例，也不是任何真实试验的方案。数值由 `code/chapter-04.R` 第 8 节实跑得到。

某试验计划用成组序贯双侧检验，$K=5$，$\alpha=0.05$，在标准化效应 $\delta=0.2$ 处目标功效 $0.9$。设计阶段按等距信息水平计划。实际执行时，监查委员会按日历开会，五次分析的信息分数偏离计划；最终信息量只达到计划的 $95\%$（$\pi=0.95$）。四种情形：

| 情形 | 信息分数 $t_1,\ldots,t_5$ | Pocock 实际 I 类 | Pocock 功效 | OBF 实际 I 类 | OBF 功效 |
|---|---|---:|---:|---:|---:|
| 计划等距 | 0.20, 0.40, 0.60, 0.80, 1.00 | 0.0500 | 0.8838 | 0.0500 | 0.8847 |
| 前松后紧 | 0.10, 0.25, 0.50, 0.75, 1.00 | 0.0556 | 0.8819 | 0.0525 | 0.8855 |
| 前紧后松 | 0.40, 0.55, 0.70, 0.85, 1.00 | 0.0426 | 0.8851 | 0.0475 | 0.8835 |
| 日历驱动 | 0.12, 0.31, 0.55, 0.79, 1.00 | 0.0538 | 0.8831 | 0.0510 | 0.8851 |

**问题 1.** 四种情形中，哪一种的 I 类错误最高？为什么？

<details><summary>展开答案</summary>
<div><p>“前松后紧”（0.10, 0.25, 0.50, 0.75, 1.00）最高：Pocock 0.0556，OBF 0.0525。原因是早期信息分数很低，$\operatorname{Corr}(Z_1,Z_2)=\sqrt{0.10/0.25}=0.632$，比计划等距的 $\sqrt{0.2/0.4}=0.707$ 更低；早期 $Z_1$ 更容易独立地越界，联合尾部更厚。Pocock 的早期边界低，所以受影响更大。</p></div>
</details>

**问题 2.** 为什么“前紧后松”反而把 I 类错误压低？

<details><summary>展开答案</summary>
<div><p>“前紧后松”（0.40, 0.55, 0.70, 0.85, 1.00）的早期信息分数已经很高，$Z_1,\ldots,Z_5$ 高度相关；第一次分析就越界的概率虽然不低，但后续分析能提供的新信息很少，联合尾部比计划更薄。Pocock 降到 0.0426，OBF 降到 0.0475。注意：I 类错误低不等于设计更好；它通常伴随早期停止机会减少或功效变化。</p></div>
</details>

**问题 3.** 同样 $\pi=0.95$，为什么四种情形的功效都在 0.88 左右，差异很小？

<details><summary>展开答案</summary>
<div><p>功效主要由末次信息量 $\mathcal I_K=\pi\mathcal I_{\max}$ 决定。$\pi=0.95$ 意味着 $\delta\sqrt{\mathcal I_K}$ 比计划小约 $2.5\%$，功效从 0.9 降到约 0.884。信息轨迹的形状 $r$ 对功效只有很小的二阶影响；它主要改变 I 类错误与早期停止概率。这与表 4.2 的结论一致：$\pi$ 管功效，$r$ 管 I 类错误。</p></div>
</details>

**问题 4.** OBF 与 Pocock 哪个对监查时点漂移更稳健？为什么？

<details><summary>展开答案</summary>
<div><p>OBF 更稳健。四种情形下 OBF 的 I 类错误在 0.0475–0.0525 之间，Pocock 在 0.0426–0.0556 之间。原因是 OBF 的早期边界 $c_k=C/\sqrt{t_k}$ 很宽，前几次分析的拒绝概率本来就很低；即使相关性因时点漂移而改变，早期尾部也很难被显著放大。Pocock 的常数边界在早期就给出较大的拒绝机会，所以对相关性变化更敏感。</p></div>
</details>

**问题 5.** 如果实际是“日历驱动”，你会建议继续用显著性水平进路，还是改用第 8 章的错误消耗？还需要什么信息才能决定？

<details><summary>展开答案</summary>
<div><p>倾向改用错误消耗。日历驱动的信息分数（0.12, 0.31, 0.55, 0.79, 1.00）虽然本次只把 Pocock 的 I 类错误推到 0.0538、OBF 推到 0.0510，但日历驱动的下一次试验可能更极端；显著性水平进路无法保证在任意观测信息序列下精确控制 I 类错误。错误消耗在给定观测信息序列下精确满足 $\alpha$，代价是需要事先指定消耗函数。决定前还需要知道：监查时点是否真的与 $Z$ 无关（可预测性）、信息分数的最小/最大值可能范围、以及是否允许按信息水平而非日历安排分析。若信息水平高度不可预测，错误消耗更合适；若只是轻微偏离，显著性水平进路仍可用。</p></div>
</details>

**问题 6.** 如果最终信息量只有计划的 95%，能否通过延长随访把功效补回 0.9？这会改变 I 类错误吗？

<details><summary>展开答案</summary>
<div><p>可以，但要看“延长随访”是否在揭盲前预先规定。若在设计阶段就规定“若末次信息不足则继续随访到目标 $\mathcal I_K$”，并且分析次数与边界按实际信息水平调整，这属于信息监查/错误消耗的范畴，需要重新计算边界；不能简单地在原第五次分析后再加一次分析而沿用原边界，否则 I 类错误会膨胀。若只是把第五次分析推迟到信息量达到计划值，且之前四次分析的信息分数也相应改变，则应按实际观测信息序列重新评估 I 类错误与功效；在典范框架下，若信息序列与 $Z$ 独立，I 类错误可由实际 $t_k$ 计算，通常会接近 0.05，但功效会随末次信息恢复。关键不是“延长随访”本身，而是**信息水平是否可预测、分析计划是否预先规定**。</p></div>
</details>

> **案例结论**：显著性水平进路对“轻度、不可预测但与外生因素相关”的信息漂移相当稳健；真正危险的是极端不平衡、信息水平依赖期中数据、或事后追加分析。前两者可以用表 4.1/4.2 量化，后者必须改用错误消耗或自适应组合检验。

---

## 练习

<div class="exercise">
<div class="ex-num">练习 4.1　从固定样本功效推导 $\mathcal I_{f,2}$</div>
<p>从固定样本检验 $Z\sim N(\theta\sqrt{\mathcal I},1)$、拒绝域 $|Z|>\Phi^{-1}(1-\alpha/2)$ 出发，证明在 $\theta=\pm\delta$ 处功效 $1-\beta$ 所需的信息量为 (4.6)。说明忽略了哪两个尾概率，以及为什么可以忽略。</p>
<details><summary>展开答案</summary>
<div><p>在 $\theta=\delta$ 时，$Z\sim N(\delta\sqrt{\mathcal I},1)$，功效为
\[
\Pr\{|Z|>z_{1-\alpha/2}\}
=\Pr\{Z>z_{1-\alpha/2}\}+\Pr\{Z<-z_{1-\alpha/2}\}.
\]
第二项是 $\Phi(-z_{1-\alpha/2}-\delta\sqrt{\mathcal I})$，在 $\delta\sqrt{\mathcal I}$ 不太小时很小；忽略它，得到
\[
1-\beta=\Phi(\delta\sqrt{\mathcal I}-z_{1-\alpha/2}),
\]
所以 $\delta\sqrt{\mathcal I}=z_{1-\alpha/2}+z_{1-\beta}$，即 (4.6)。在 $\theta=-\delta$ 时由对称性同理。忽略的是“效应为正却落入负尾”和“效应为负却落入正尾”的两个概率；当 $\delta\sqrt{\mathcal I}$ 较大（通常 $\ge2$）时它们可忽略。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 4.2　I 类错误为什么与 $\mathcal I_K$ 无关</div>
<p>证明：在 (4.1) 下，$\Pr_{\theta=0}\{|Z_k|\ge c_k\text{ 对某个 }k\}$ 只依赖 $K$ 与 $\{c_k\}$，不依赖 $\mathcal I_K$。</p>
<details><summary>展开答案</summary>
<div><p>在 $\theta=0$ 下，$Z_k$ 的均值为 0，协方差为 $\sqrt{\mathcal I_{k_1}/\mathcal I_{k_2}}$。若把所有 $\mathcal I_k$ 乘以同一常数 $c$，协方差不变（比值不变），均值仍为 0，所以联合分布不变。等距情形 $\mathcal I_k=(k/K)\mathcal I_K$ 中，$\mathcal I_K$ 正是这样一个公共缩放因子，因此 (4.3) 与 $\mathcal I_K$ 无关。计算时可取 $\mathcal I_k=k$。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 4.3　配对比较改方差</div>
<p>在 §4.1.3 的配对例子中，若 $\tilde\sigma^2=8$ 而不是 6，其他参数不变（$\delta=1$、$\alpha=0.05$、功效 $0.9$、$K=5$、OBF）。求 $n_k$、取整后的每组对数，以及拒绝阈值。</p>
<details><summary>展开答案</summary>
<div><p>$\mathcal I_{f,2}=10.51$ 不变，$R=1.026$，$\mathcal I_K=10.78$。由 $\mathcal I_k=n_k/8=(k/5)10.78$，得 $n_k=17.25k$，取整为每组 18 对。拒绝条件为
\[
\left|\sum_{i=1}^{18k}(X_{Ai}-X_{Bi})\right|
\ge2.040\sqrt{\frac{5}{k}}\sqrt{18k\times8}
=2.040\sqrt{720}
=54.74.
\]
阈值仍不随 $k$ 变，这是 OBF 在 S 尺度上近似常数的结果。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 4.4　交叉试验改方差</div>
<p>在 §4.1.3 的交叉例子中，若 $\sigma^2=16$ 而不是 9，其他参数不变（$\delta=0.6$、$\alpha=0.05$、功效 $0.8$、$K=4$、WT $\Delta=0.25$）。求 $n_k$、取整后的每组人数，以及拒绝阈值。</p>
<details><summary>展开答案</summary>
<div><p>$\mathcal I_{f,2}=21.81$，$R=1.065$，$\mathcal I_K=23.22$。由 $\mathcal I_k=2n_k/16=n_k/8=(k/4)23.22$，得 $n_k=46.44k$，取整为每组 47 人。拒绝条件为
\[
\left|\sum X_i+\sum Y_i\right|
\ge2.113\left(\frac{k}{4}\right)^{-1/4}4\sqrt{2\times47k}
=115.89\,k^{1/4}.
\]
注意：$\sigma^2$ 从 9 增到 16，样本量约变为原来的 $16/9\approx1.78$ 倍。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 4.5　单样本比例改参数</div>
<p>检验 $H_0:p=0.5$，双侧 $\alpha=0.05$，在 $p=0.35$ 与 $0.65$ 处功效 $0.9$，用 Pocock 检验、$K=5$。求 $\mathcal I_{f,2}$、$\mathcal I_K$、$n_5$、每组样本量，以及拒绝阈值。</p>
<details><summary>展开答案</summary>
<div><p>$\delta=0.15$，$\mathcal I_{f,2}=(1.960+1.282)^2/0.15^2=467.0$。$R_P(5,0.05,0.1)=1.207$，$\mathcal I_K=563.7$。由 $\mathcal I_k=n_k/(0.5\times0.5)=4n_k$，得 $n_5=140.9$，取 5 的倍数得 145，每组 29。拒绝条件为
\[
|\hat p^{(k)}-0.5|\ge2.413\sqrt{\frac{0.25}{29k}}
=\frac{0.224}{\sqrt k}.
\]
这里用的是原假设方差 $0.25/n_k$；在 $p=0.35$ 或 $0.65$ 处真实方差是 $0.2275/n_k$，所以实际功效略高于 0.9。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 4.6　两样本比例与最坏情形</div>
<p>在 §4.4.2 的例子中，若设计阶段认为 $\bar p=0.3$ 更合理，其他参数不变（$|p_B-p_A|=0.2$、$\alpha=0.05$、功效 $0.8$、$K=8$、OBF）。求 $n_8$ 与每组样本量；与 $\bar p=0.5$ 的最坏情形比较，说明为什么后者更保守。</p>
<details><summary>展开答案</summary>
<div><p>$\mathcal I_{f,2}=196.2$，$\mathcal I_K=203.5$。由 $\mathcal I_k=\{\bar p(1-\bar p)(2/n_k)\}^{-1}=n_k/(2\bar p(1-\bar p))$。当 $\bar p=0.3$ 时，$2\bar p(1-\bar p)=0.42$，所以 $n_8=203.5\times0.42=85.5$，取 8 的倍数得 88，每组 11。$\bar p=0.5$ 时 $2\bar p(1-\bar p)=0.5$，$n_8=101.7$，取 104，每组 13。因为 $\bar p(1-\bar p)$ 在 0.5 处最大，信息最小，所需样本量最大；所以 $\bar p=0.5$ 是保守的最坏情形。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 4.7　对数秩改风险比</div>
<p>设计一个 $K=4$、O'Brien–Fleming、$\alpha=0.05$、在 $\lambda=2$ 或 $0.5$ 处功效 $0.9$ 的成组序贯对数秩检验。求 $\theta$、$\mathcal I_{f,2}$、$\mathcal I_K$ 与目标死亡数。</p>
<details><summary>展开答案</summary>
<div><p>$\theta=\log2=0.6931$，$\mathcal I_{f,2}=(1.960+1.282)^2/0.6931^2=21.87$。由数值计算 $R_B(4,0.05,0.1)\approx1.022$，所以 $\mathcal I_K\approx22.35$。若两臂风险人数接近相等，$\mathcal I_k\approx d_k/4$，目标死亡数约 $4\times22.35=89.4$，即约 90 例死亡。注意：这里 $\delta$ 比 §4.5 的 0.405 大，所以所需死亡数少得多。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 4.8　成组序贯 t 检验的边界</div>
<p>设 $K=5$、$\alpha=0.05$、O'Brien–Fleming、每组每臂 $m=10$，模型有 $p=2$ 个参数。写出第 $k$ 次分析的 $t$ 边界，并计算 $k=1,\ldots,5$ 的数值。解释为什么 $t$ 边界与 Z 边界的比值在早期最大。</p>
<details><summary>展开答案</summary>
<div><p>$C_B(5,0.05)=2.040$，$c_k=2.040\sqrt{5/k}$。第 $k$ 次分析的自由度为 $\nu_k=2(10k)-2=20k-2$。$t$ 边界为 $t_{\nu_k,1-\Phi(c_k)}$。数值：
\[
\begin{array}{c|ccccc}
k & 1 & 2 & 3 & 4 & 5\\\hline
\nu_k & 18 & 38 & 58 & 78 & 98\\
c_k & 4.562 & 3.226 & 2.634 & 2.281 & 2.040\\
t_{\nu_k,1-\Phi(c_k)} & 6.395 & 3.485 & 2.727 & 2.327 & 2.067
\end{array}
\]
早期 $\nu_k$ 小，$t$ 分布尾部厚，同样的尾部概率需要更远的临界值；随着 $\nu_k$ 增大，$t$ 接近正态，比值趋近 1。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 4.9　$\pi$ 与 $r$ 的分工</div>
<p>用 $\pi$/$r$ 模型与典范分布解释：为什么 $\pi$ 主要影响功效，而 $r$ 主要影响 I 类错误？</p>
<details><summary>展开答案</summary>
<div><p>$\pi$ 只把末次信息量缩放到 $\pi\mathcal I_{\max}$，从而把末次漂移 $\delta\sqrt{\mathcal I_K}$ 缩放到 $\sqrt\pi$ 倍；它不改变信息分数 $t_k=\mathcal I_k/\mathcal I_K=(k/K)^r$，所以不改变原假设下的相关结构。因此 $\pi$ 主要影响功效，对 I 类错误几乎无影响。$r$ 改变 $t_k$ 的形状，从而改变 $\operatorname{Corr}(Z_{k_1},Z_{k_2})=\sqrt{t_{k_1}/t_{k_2}}$；它主要影响联合尾部与 I 类错误，对功效只有二阶影响。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 4.10　可预测性被破坏的反例</div>
<p>某团队在每次期中分析后，用当前观测到的治疗效应估计重新计算样本量，并继续使用第 2 章的固定边界。解释为什么第 4 章的“信息水平不等距”理论不能为这种做法辩护；应改用哪类方法？</p>
<details><summary>展开答案</summary>
<div><p>第 4 章的条件是：$\mathcal I_k$ 可以受外生因素影响，但**不能受此前观测到的 $Z_1,\ldots,Z_{k-1}$ 影响**。用当前效应估计重算样本量，会让 $\mathcal I_k$ 成为 $Z_1,\ldots,Z_{k-1}$ 的函数；给定信息序列后，$\{Z_1,\ldots,Z_K\}$ 不再服从标准典范分布，固定边界下的 I 类错误会膨胀。应改用第 22–23 章的自适应设计：组合检验、条件误差函数、或第 8 章的错误消耗（若信息水平仍可预测）。核心是：**样本量可以改，但必须用专门为“改”而设计的推断方法。**</p></div>
</details>
</div>

---

## 英汉术语

| 中文 | English | 说明 |
|---|---|---|
| 双侧检验 | two-sided test | 拒绝域在 $|Z|$ 的两尾 |
| 配对比较 | paired comparison | 同一受试者两种治疗，分析差值 |
| 交叉试验 | crossover trial | 受试者按顺序接受两种治疗 |
| 携带效应 | carry-over effect | 第一周期治疗延续到第二周期 |
| 治疗×周期交互 | treatment-by-period interaction | 交叉设计的关键模型假设 |
| 重复显著性检验 | repeated significance test | 每次分析施加名义双侧水平 $2\{1-\Phi(c_k)\}$ |
| 名义显著性水平 | nominal significance level | 单次分析的 $\alpha_k'$，不是总 I 类错误 |
| 膨胀因子 | inflation factor | $R=\mathcal I_{\max}/\mathcal I_{f,2}$ |
| 信息水平 | information level | $\mathcal I_k=1/\operatorname{Var}(\hat\theta^{(k)})$ |
| 信息分数 | information fraction | $t_k=\mathcal I_k/\mathcal I_K$ |
| 典范联合分布 | canonical joint distribution | 均值 $\theta\sqrt{\mathcal I_k}$、协方差 $\sqrt{\mathcal I_{k_1}/\mathcal I_{k_2}}$ |
| 可预测性 | predictability | $\mathcal I_k$ 不受 $Z_1,\ldots,Z_{k-1}$ 影响 |
| 固定样本信息量 | fixed-sample information | $\mathcal I_{f,2}$，见 (4.6) |
| 极大似然估计 | maximum likelihood estimate (MLE) | $\hat\beta^{(k)}$ |
| Fisher 信息矩阵 | Fisher information matrix | 其逆估计 $\operatorname{Var}(\hat\beta^{(k)})$ |
| 二元数据 | binary data | 取值 0/1 的应答 |
| 伯努利分布 | Bernoulli distribution | $B(p)$ |
| 合并估计 | pooled estimate | 两样本比例中的 $\tilde p_k$ |
| 风险率 | hazard rate | $h(t)=f(t)/S(t)$ |
| 生存函数 | survival function | $S(t)=\Pr\{T>t\}$ |
| 比例风险模型 | proportional hazards model | 风险比 $\lambda$ 不随时间变 |
| 风险比 | hazard ratio | $\lambda$，无差异为 1 |
| 对数秩检验 | log-rank test | 比较两个生存分布的非参数检验 |
| 得分统计量 | score statistic | $S_k$，见 (4.8) |
| 风险集 | risk set | 在时间 $t$ 仍处于风险中的人数 |
| 删失 | censoring | 未观察到最终事件时间 |
| 并列 | ties | 相同事件时间 |
| 非中心 $t$ 分布 | noncentral $t$ distribution | 功效近似 (4.11) 使用 |
| 自由度 | degrees of freedom | $n_k-p$ |
| 错误消耗 | error spending | 第 8 章的精确 I 类错误方法 |
| 样本量重新估计 | sample size re-estimation | 第 18、22–24 章 |

---

## 易错点

1. **忘记乘膨胀因子 $R$。** 固定样本量直接拿来做成组序贯，最大样本量会不足，功效低于目标。$R$ 不是“可选的保守调整”，而是达到目标功效的必要倍数。
2. **把名义 $\alpha_k'$ 当成总 I 类错误。** 每次分析的名义水平可以是 0.018、0.014 等，总 I 类错误仍是 0.05。边界 $\{c_k\}$ 的作用就是把多次查看的“累积错误”压回 $\alpha$。
3. **以为总 I 类错误依赖 $\mathcal I_K$。** 在等距信息下，$\mathcal I_K$ 只是公共缩放；原假设下联合分布不变。计算 (4.3) 时可以取 $\mathcal I_k=k$。
4. **把信息分数当成日历时间。** $t_k=\mathcal I_k/\mathcal I_K$，不是“第 $k$ 次分析在第几个月”。事件数、入组速度、方差都会让两者脱节。
5. **用观测信息水平去选边界。** 边界必须在揭盲前确定；用当前 $Z$ 或当前效应估计调整信息/边界，会破坏可预测性，I 类错误失控。
6. **忽略二元数据的方差依赖。** 单样本用 $p_0(1-p_0)/n_k$ 是原假设近似；真实 $p$ 远离 $p_0$ 时实际功效会偏离。两样本的 $\bar p$ 未知，取 0.5 是保守，不是精确。
7. **忽略离散性。** 小样本二元数据的正态近似在尾部可能很差；第 16 章要用精确计算微调。
8. **对数秩把删失当事件。** $d_k$ 是未删失失败数；删失只影响风险集 $r_{iA,k},r_{iB,k}$，不直接计入 $d_k$。
9. **无条件使用 $\mathcal I_k\approx d_k/4$。** 这个近似要求两臂风险人数接近相等；分配严重不平衡时，实际信息小于 $d_k/4$，需要更多事件。
10. **忽略并列。** (4.8) 假设无并列；有并列时要用标准对数秩的并列校正，否则方差会算错。
11. **把 Z 边界直接当 t 边界。** 必须用 $t_{\nu_k,1-\Phi(c_k)}$，而不是 $c_k$。自由度低时两者差别很大。
12. **忘记每次分析的自由度不同。** $\nu_k=(\nu_K+2)(k/K)-2$，早期自由度低；用最终自由度代替会低估早期边界，I 类错误偏高。
13. **把 (4.11) 当成精确公式。** 它是基于固定样本非中心 $t$ 的近似；自由度低时会高估功效，Pocock 最明显。需要精确值时用 §15.4/§31.6.2 的数值方法。
14. **看到 I 类错误在 0.046–0.055 就认为“永远稳健”。** 表 4.1/4.2 的范围有前提：信息水平大致可控、与 $Z$ 独立、偏离不是极端。极端不平衡或自适应改样本量时，必须换方法。

---

## 原书问题记录

| # | 位置 | 问题 | 处理 |
|---|---|---|---|
| 1 | 英文原书 §4.6.2.2（印刷页 80） | 写 $C_B(6,0.05)=2.503$、$c_k=6.131/\sqrt k$；表 2.3 与数值复算均为 $C_B(6,0.05)=2.053$，对应 $c_k=5.029/\sqrt k$。2.503 疑为 2.053 的 digit transposition。若按 2.503 实施，总 I 类错误约 0.0147，而非 0.05。 | 保留原文并标注；本讲正文同时给出正确值与错误值，功效计算（不依赖该常数）不受影响。 |
| 2 | 中文译本 `chapter15.html` | 译本到印刷页 76 的 §4.6.1 为止，缺印刷页 77–81 的 §4.6.2（两个 $t$ 检验例子）。 | 已回英文 PDF 印刷页 79–81 补读；本讲 §4.6.4 明确标注“译本缺页，据英文 PDF 补读”。 |
| 3 | 表 4.1、4.2 | 本次未发现原书数字错误。 | `code/chapter-04.R` 逐格复算表 4.1（最大绝对差 0.000）与表 4.2 抽查格（差 ≤0.001），与原文一致。 |

---

## 复习清单

- [ ] 我能写出等组情形的典范联合分布 (4.1)，并解释三条性质。
- [ ] 我能说明为什么总 I 类错误不依赖 $\mathcal I_K$。
- [ ] 我能用“重复显著性检验”解释名义水平 $\alpha_k'=2\{1-\Phi(c_k)\}$。
- [ ] 我能默写五步设计法，并说清每一步的输入与输出。
- [ ] 我能从 (4.6) 推导 $\mathcal I_{f,2}$，并解释忽略的两个尾概率。
- [ ] 我能独立完成配对比较的 $n_k$ 与拒绝阈值计算。
- [ ] 我能独立完成交叉试验的 $n_k$ 与拒绝阈值计算。
- [ ] 我能解释交叉试验中携带效应与治疗×周期交互的风险。
- [ ] 我能说明信息增量不等时，为什么仍可按等距计划设计。
- [ ] 我能陈述可预测性条件，并给出一个违反它的例子。
- [ ] 我能读懂表 4.1 的七种样本量序列，并解释“挤在一起”和“拉得很开”的方向。
- [ ] 我能解释表 4.2 中 $\pi$ 与 $r$ 的分工。
- [ ] 我能写出一般参数模型的 $\operatorname{Cov}(\hat\beta^{(k_1)},\hat\beta^{(k_2)})=\operatorname{Var}(\hat\beta^{(k_2)})$，并说明它和正态线性模型的关系。
- [ ] 我能用软件输出的 $\hat\beta$ 与方差矩阵构造 $\mathcal I_k$ 与 $Z_k$。
- [ ] 我能写出单样本比例的 $\mathcal I_k$、$Z_k$ 与拒绝阈值。
- [ ] 我能写出两样本比例的 $\tilde p_k$、$\hat{\mathcal I}_k$ 与拒绝阈值。
- [ ] 我能解释为什么两样本取 $\bar p=0.5$ 是保守的。
- [ ] 我能写出对数秩得分 (4.8) 与信息量 (4.9)。
- [ ] 我能推导 $\mathcal I_k\approx d_k/4$，并说明它的成立条件。
- [ ] 我能把目标信息量换算成目标死亡数。
- [ ] 我能写出成组序贯 $t$ 统计量 (4.10) 与边界规则。
- [ ] 我能解释为什么“边际尾部相同”不代表“总 I 类错误相同”。
- [ ] 我能用 (4.11)、(4.12) 近似 $t$ 检验功效，并说明 $R$ 的循环依赖如何处理。
- [ ] 我能解释表 4.3 中 Pocock 为什么在低自由度时偏差最大。
- [ ] 我能复述 §4.6.2.2 的 $C_B$ 笔误，并说明为什么功效数字不受影响。
- [ ] 我能判断一个监查时点漂移场景该用显著性水平进路还是错误消耗。

> **下一讲**：[第 5 章　单侧检验](05-one-sided-tests.html) —— 把双侧的对称边界换成单侧的上边界与无效下边界，讨论 binding 与 non-binding 的区别，以及 Whitehead 三角检验。第 5 章译本缺印刷页 112–116，写下一讲前会回英文 PDF 补读。



