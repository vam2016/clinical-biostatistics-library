# 第 2 章　各阶段规模相同的程序

> 第 1 章把「重复查看会抬高 I 类错误」算清楚了，但只给了两阶段的零散例子。这一章把边界系统化：先固定各阶段样本量相同，建立 Pocock 与 O'Brien–Fleming 两座基准，再用 Wang–Tsiatis 幂函数族把两者连成一条连续的形状谱；随后加入「接受 $H_0$」的下边界（Pampallona–Tsiatis）、单侧的无效性边界（DeMets–Ware），最后讨论约束性与非约束性无效边界这个监管上最常被问起的问题。
>
> **页码说明**：据 EPUB 目录，第 2 章起于印刷页 27；章末页目录未列，未用 PDF 复核。本书只有 EPUB，不做「PDF 页 = 印刷页 + 23」的换算。
>
> **阅读建议**：2.1 是全书最常用的一节，表 2.1–2.3 要会查、会算；2.2–2.3 的对称与单侧设计公式较多，先抓住「上边界拒绝、下边界接受」这一件事；2.4 的约束性/非约束性更像监管语言，建议结合 FDA 引文读。全章对应原书 5 个小节、7 幅图、15 张表；本讲不逐张复制表格，只保留最有代表性的格点。

## 学习目标

学完这一讲，你应该能：

1. 写出 Pocock 与 O'Brien–Fleming 设计的继续域，说明 $u'=c_P(K,\alpha)$ 与 $u_k=c_{OF}(K,\alpha)/\sqrt{k}$ 的区别；
2. 用递归积分或现成表算出 $c_P,c_{OF}$，并解释为什么 $K$ 越大、调整越强；
3. 说明 O'Brien–Fleming 的 $S_k=\sqrt{k}Z_k^*$ 边界为常数，以及它与「常数似然比边界」的关系；
4. 区分整体显著性水平 $\alpha$ 与各阶段的标称水平 $\alpha_k$，并解释「末阶段 $p<\alpha$ 却仍不能拒绝」在什么设计下更常见；
5. 由固定样本量 $n_\mathrm f$ 计算每阶段样本量 $n$、最大样本量 $N=Kn$、膨胀因子 $\mathrm{IF}=N/n_\mathrm f$ 与 $H_1$ 下的平均样本量 $\mathrm{ASN}_{H_1}$；
6. 复算四阶段、$\alpha=0.05$、80% 效能、$\delta=0.5$ 的例子：OF 的 $N=32.2$、$\mathrm{ASN}=26.1$，Pocock 的 $N=37.7$、$\mathrm{ASN}=25.3$；
7. 用各阶段停止概率解释「Pocock 最大样本量更大，但 $H_1$ 下平均样本量更小」，并算出样本量标准差；
8. 写出 Wang–Tsiatis 边界 $u_k=c_{WT}(K,\alpha,\Delta)k^{\Delta-1/2}$，说明 $\Delta=0$ 与 $\Delta=0.5$ 分别退化为 OF 与 Pocock；
9. 解释最优形状参数 $\Delta^*$ 的含义，并复算 $K=4$、$\delta=0.3$、80% 效能时的 $\Delta^*=0.367$、$N=96.8$、$\mathrm{ASN}=69.1$；
10. 说出 Haybittle–Peto 与 Köpcke 混合策略的构造与用途；
11. 写出 Pampallona–Tsiatis 的上下边界 (2.11)–(2.14)，复算 $\Delta=0$ 时的 $c^0=1.9892,c^1=3.9055$ 与末阶段 $p$ 上限 0.0508；
12. 对比双侧与单侧设计，说明为什么单侧 $\alpha=0.025$ 的临界值与双侧 $\alpha=0.05$ 在数值上几乎相同，但仍应分别计算；
13. 解释 DeMets–Ware 的常数无效性下界 $u^L$，以及为什么它几乎不改变拒绝边界、却明显降低 $H_0$ 下的期望阶段数；
14. 区分约束性与非约束性无效边界：各自控制什么、不控制什么，为什么监管更偏好非约束性；
15. 说明双侧成组序贯设计为什么等价于两个带约束性无效边界的单侧设计。

## 先修检查

这一章把第 1 章的递归积分直接拿来用。下面几项不熟，表格会变成数字搬运。

| 概念 | 在哪讲过 | 一句话回顾 |
|---|---|---|
| 成组序贯统计量 $Z_k^*$ | 第 1 章 1.2 节 | 累积数据标准化；$\operatorname{Corr}(Z_k^*,Z_{k'}^*)=\sqrt{k/k'}$（等阶段规模） |
| 递归积分 | 第 1 章 1.4 节 | 用部分密度把 $K$ 维正态积分化为 $K-1$ 次一维积分 |
| 固定样本量公式 | 第 1 章 1.3 节 | $n_\mathrm f=(z_{1-\alpha/2}+z_{1-\beta})^2/\delta^2$ |
| 效能与漂移参数 | 第 1 章 1.3 节 | $H_1$ 下 $Z_k^*$ 的均值为 $\delta\sqrt{kn}$；平移继续域即可算效能 |
| 平均样本量 ASN | 第 1 章 1.3 节 | $\mathrm{ASN}=n_1+\sum_{k=2}^K n_k P(\text{继续到第 }k\text{ 阶段})$ |
| 双侧与单侧检验 | 任意统计入门 | 双侧 $\alpha$ 对应单侧 $\alpha/2$；$z_{0.975}=1.96$，$z_{0.95}=1.645$ |
| 多元正态矩形概率 | 第 1 章 1.4 节 | 带接受边界的设计需要算矩形并集，可用 `mvtnorm` 或递归积分 |

**建议**：先用手算把 2.1.2 的四阶段例子走一遍（$n_\mathrm f=31.4$，OF 的 $N=1.024\times31.4$），再读 2.2 的对称设计。否则很容易把「膨胀因子」当成惩罚项，而看不出它其实是「同样的效能需要多少最大样本量」。

## 2.1　经典设计

### 2.1.1 Pocock 与 O'Brien–Fleming 的定义

设试验最多做 $K$ 次分析，各阶段样本量相同，第 $k$ 阶段结束时得到 $Z_k^*$。经典设计只设**上边界**（双侧时是上下对称的两条），越过即拒绝 $H_0$，否则继续；到第 $K$ 阶段若仍未越过，则不拒绝。继续域写成

\[
\mathscr C_k^*=(-u_k;u_k),\qquad k=1,\ldots,K .
\]

两种最常用的形状是：

- **Pocock 设计**：所有阶段用同一个临界值
  \[
  u_k=u'=c_P(K,\alpha),\qquad k=1,\ldots,K .
  \tag{2.1}
  \]
- **O'Brien–Fleming 设计**：临界值按 $1/\sqrt{k}$ 递减
  \[
  u_k=\frac{c_{OF}(K,\alpha)}{\sqrt{k}},\qquad k=1,\ldots,K .
  \tag{2.2}
  \]

常数 $c_P,c_{OF}$ 由整体 I 类错误条件

\[
P_{H_0}\bigl(|Z_1^*|\ge u_1\ \text{或}\ \cdots\ \text{或}\ |Z_K^*|\ge u_K\bigr)=\alpha
\]

数值求出。表 2.1 给出常用取值（本讲只摘 $K=2,\ldots,5$ 与几个 $\alpha$）：

| $K$ | $c_{OF}$，$\alpha=0.05$ | 末阶段 $c_{OF}/\sqrt K$ | $c_P$，$\alpha=0.05$ | $c_{OF}$，$\alpha=0.01$ | $c_P$，$\alpha=0.01$ |
|---:|---:|---:|---:|---:|---:|
| 1 | 1.9600 | 1.9600 | 1.9600 | 2.5758 | 2.5758 |
| 2 | 2.7965 | 1.9774 | 2.1783 | 3.6481 | 2.7718 |
| 3 | 3.4711 | 2.0040 | 2.2895 | 4.4945 | 2.8730 |
| 4 | 4.0486 | 2.0243 | 2.3613 | 5.2182 | 2.9387 |
| 5 | 4.5617 | 2.0401 | 2.4132 | 5.8611 | 2.9863 |

**先看三件事**：

1. **Pocock 的常数在 $K=2$ 时约 2.178，$K=5$ 时约 2.413。** 它不是 1.96；多出来的部分是「多看几次」的代价。$K$ 越大，代价越大，但增长很慢。
2. **OF 的常数看起来很大（$K=5$ 时 4.562），但末阶段只有 2.040。** 前几个阶段几乎不可能拒绝，$\alpha$ 主要留给最后。$K=5$、$\alpha=0.05$ 时第一阶段的双侧 $p$ 值要小于约 $5\times10^{-6}$ 才能拒绝——这在实践中几乎不会发生。
3. **$K=1$ 那一行是固定样本设计。** 两种设计都退化为 1.96（$\alpha=0.05$）。表 2.3 也保留 $K=1$ 作为参照，这是读表时的重要锚点。

表 2.2 把临界值展开到每个阶段，并给出对应的标称水平 $\alpha_k=2(1-\Phi(u_k))$：

| $K$ | OF $u_1,\ldots,u_K$ | OF $\alpha_1,\ldots,\alpha_K$ | Pocock $u'$ | Pocock $\alpha'$ |
|---:|---|---|---:|---:|
| 2 | 2.797, 1.977 | 0.0052, 0.0480 | 2.178 | 0.0294 |
| 3 | 3.471, 2.454, 2.004 | 0.0005, 0.0141, 0.0451 | 2.289 | 0.0221 |
| 4 | 4.049, 2.863, 2.337, 2.024 | 0.00005, 0.0042, 0.0194, 0.0429 | 2.361 | 0.0182 |
| 5 | 4.562, 3.226, 2.634, 2.281, 2.040 | 0.000005, 0.0013, 0.0084, 0.0226, 0.0413 | 2.413 | 0.0158 |

这张表最容易被误读的地方是：$\alpha_k$ 不是「第 $k$ 阶段消耗的 $\alpha$」，而是「假如只在这一阶段做一次固定样本检验，会用的标称水平」。整体的 $\alpha$ 仍是 0.05，各阶段的真实消耗要按递归积分算，且依赖于前面的继续概率。第 3 章的 $\alpha$ 消耗函数会把这件事讲清楚。

### 2.1.2 O'Brien–Fleming 的常数 $S_k$ 边界

OF 设计有一个漂亮的性质。定义未标准化的累积统计量 $S_k=\sqrt{k}\,Z_k^*$（等信息阶段，$\operatorname{Var}(S_k)=k$），则

\[
u_k=\frac{c_{OF}}{\sqrt{k}}
\quad\Longrightarrow\quad
\text{拒绝当 } |S_k|\ge \sqrt{k}\,u_k=c_{OF}.
\]

也就是说，**在 $S_k$ 尺度上，OF 的边界是一条水平线**。这等价于「只要累积对数似然比超过一个常数就拒绝」，因此 OF 可以看作反复进行似然比检验的设计。Pocock 则没有这个性质：它的 $S_k$ 边界是 $c_P\sqrt{k}$，随 $k$ 增大而变宽。

这个性质带来两个实际后果：

- **早期几乎不可能拒绝，末期几乎回到固定样本临界值。** 因为 $S_k$ 的漂移随 $k$ 线性增长，而边界是常数；早期信息少，越过常数的概率极低。
- **末阶段 $p$ 值略低于 $\alpha$ 却仍不能拒绝的情形较少。** 在 OF 中末阶段临界值 2.040 只比 1.96 大一点；在 Pocock 中末阶段仍是 2.413，这种「看着显著、实际不显著」的情形更常见。这一点常被实务工作者诟病，也是 OF 在确证性试验中更受欢迎的原因之一。

用 `rpact` 时要注意：`getDesignGroupSequential()` 输出的 `Stage levels` 是**单侧** $p$ 值的标称水平，恰好是表 2.2 中双侧 $\alpha_k$ 的一半。把 rpact 的输出直接和表 2.2 对照，会以为差了因子 2。

### 2.1.3 效能、最大样本量与平均样本量

固定样本设计需要

\[
n_\mathrm f=\frac{\bigl(\Phi^{-1}(1-\alpha/2)+\Phi^{-1}(1-\beta)\bigr)^2}{\delta^2}.
\tag{2.3}
\]

成组序贯设计则先找一个**移位** $\vartheta^*=\vartheta^*(K,\alpha,\beta)$，使得在均值向量为 $(\vartheta^*\sqrt1,\ldots,\vartheta^*\sqrt K)$ 时效能恰为 $1-\beta$；然后每阶段样本量

\[
n=\frac{\vartheta^{*2}}{\delta^2},\qquad
N=Kn.
\tag{2.4}
\]

膨胀因子定义为

\[
\mathrm{IF}=\mathrm{IF}(K,\alpha,\beta)=\frac{N}{n_\mathrm f}.
\tag{2.5}
\]

它只依赖于 $K,\alpha,\beta$，与 $\delta$ 无关。$H_1$ 下的平均样本量也可写成 $\mathrm{ASN}_{H_1}=\vartheta^{*2}/\delta^2$ 加上各阶段继续概率的贡献，因此

\[
\frac{\mathrm{ASN}_{H_1}}{n_\mathrm f}
\tag{2.6}
\]

同样与 $\delta$ 无关。这两条比值是查表做样本量计算的全部基础。

表 2.3 摘录（$\alpha=0.05$，80% 效能；括号内为 $\mathrm{ASN}_{H_1}/n_\mathrm f$）：

| $K$ | OF IF | OF ASN/$n_\mathrm f$ | Pocock IF | Pocock ASN/$n_\mathrm f$ |
|---:|---:|---:|---:|---:|
| 1 | 1.000 | 1.000 | 1.000 | 1.000 |
| 2 | 1.008 | 0.902 | 1.110 | 0.853 |
| 3 | 1.017 | 0.856 | 1.166 | 0.819 |
| 4 | 1.024 | 0.831 | 1.202 | 0.805 |
| 5 | 1.028 | 0.818 | 1.229 | 0.799 |
| 10 | 1.040 | 0.791 | 1.301 | 0.795 |

读表时注意两点：

- **OF 的 IF 很小，但 ASN 的节省也小。** $K=5$ 时最大样本量只比固定设计多 2.8%，$H_1$ 下平均只省 18.2%。
- **Pocock 的 IF 更大，ASN 节省更多。** $K=5$ 时最大样本量多 22.9%，平均省 20.1%。最大样本量与平均样本量之间的权衡，就是这两种设计的核心差别。

#### 四阶段 worked example

设 $\alpha=0.05$、$1-\beta=0.80$、$|\delta|=0.50$，四阶段双侧。

固定样本：

\[
n_\mathrm f=\frac{(1.96+0.842)^2}{0.50^2}=31.4.
\]

OF：查表 $\mathrm{IF}=1.024$，所以

\[
N=1.024\times31.4=32.2,\qquad n=\frac{32.2}{4}=8.05.
\]

Pocock：$\mathrm{IF}=1.202$，

\[
N=1.202\times31.4=37.7,\qquad n=\frac{37.7}{4}=9.4.
\]

$H_1$ 下平均样本量：

\[
\mathrm{ASN}_{H_1}=0.831\times31.4=26.1\quad(\text{OF}),\qquad
\mathrm{ASN}_{H_1}=0.805\times31.4=25.3\quad(\text{Pocock}).
\]

实际试验只能取整数每阶段样本量：OF 取 $n=9$，Pocock 取 $n=10$。这样实际效能略高于 80%，最大样本量也略高于表中的 $N$。书里建议，与其机械取整，不如用总数 33、阶段样本量 $(9,8,8,8)$ 这样的轻微不等——第 3 章会说明，等阶段规模的公式对轻微不等并不敏感。

#### 为什么 Pocock 的 ASN 更小

看 $H_1$ 下各阶段的停止概率（即拒绝概率）：

| 设计 | 阶段 1 | 阶段 2 | 阶段 3 | 到达阶段 4 | 阶段 4 拒绝 |
|---|---:|---:|---:|---:|---:|
| OF | 0.4% | 19.1% | 35.7% | 44.8% | 24.8% |
| Pocock | 20.5% | 25.2% | 20.3% | 34.0% | 14.0% |

Pocock 在前两阶段就停掉约 45.7%，OF 只有 19.5%。虽然 Pocock 的最大样本量更大，但它在早期停得更多，所以 $H_1$ 下平均样本量反而更小。

样本量的标准差也值得看。用上述停止概率（最后一档用「到达最大样本量」的概率）计算：

\[
\mathrm{SD}_{\text{OF}}
=\bigl(0.004(8.05-26.1)^2+\cdots+0.448(32.2-26.1)^2\bigr)^{1/2}
=6.20,
\]

\[
\mathrm{SD}_{\text{Pocock}}
=\bigl(0.205(9.4-25.3)^2+\cdots+0.340(37.7-25.3)^2\bigr)^{1/2}
=10.75.
\]

书中印的是 10.75；按同一个式子、用书中四位小数的停止概率复算得 10.79（脚本输出亦为 10.79），差 0.04 来自中间量的取整路径。两处都保留，不强行改成一致；量级结论不变。

Pocock 的样本量波动几乎是 OF 的两倍。这是「早停」的固有代价：停得越早、越频繁，样本量的随机性越大。

#### 阶段数 $K$ 怎么选

书中的图 2.2 与 2.3 给出两个经验：

- **$H_1$ 下的 ASN 随 $K$ 下降，但收益很快递减。** Pocock 在 $K=5$ 左右已基本到底，OF 则要到 $K=8$ 左右。多做期中分析的组织成本、揭盲风险、DMC 会议成本往往超过这点样本量收益。
- **只做 1–2 次期中分析就已经很有效。** 从 $K=1$ 到 $K=2$，OF 的 ASN 从 1.000 降到 0.902，Pocock 从 1.000 降到 0.853；再往上加，边际收益越来越小。

因此，实际试验常见的 $K$ 是 2–5，而不是表 2.1 里的 20。表 2.1 的大 $K$ 值主要用于数值验证与理论讨论。

### 2.1.4 Wang–Tsiatis 幂函数族

Pocock 与 OF 只是两个极端。Wang 与 Tsiatis (1987) 提出用形状参数 $\Delta$ 把两者连起来：

\[
\mathscr C_k^*=(-u_k;u_k),\qquad
u_k=c_{WT}(K,\alpha,\Delta)\,k^{\Delta-1/2},\quad k=1,\ldots,K.
\tag{2.7}
\]

- $\Delta=0$：$u_k=c/\sqrt{k}$，退化为 OF；
- $\Delta=0.5$：$u_k=c$，退化为 Pocock；
- $0<\Delta<0.5$：介于两者之间；
- $\Delta>0.5$：临界值随 $k$ 递增，早期更宽松、后期更严格；
- $\Delta<0$：比 OF 更严格，早期几乎不可能拒绝。

表 2.4 摘录（$\alpha=0.05$）：

| $K$ | $\Delta=0.10$ | $\Delta=0.25$ | $\Delta=0.40$ | $\Delta=0.70$ |
|---:|---:|---:|---:|---:|
| 2 | 2.6314 | 2.4239 | 2.2625 | 2.0590 |
| 3 | 3.1442 | 2.7411 | 2.4395 | 2.0917 |
| 4 | 3.5692 | 2.9887 | 2.5651 | 2.1068 |
| 5 | 3.9371 | 3.1941 | 2.6624 | 2.1149 |

例如 $K=5,\alpha=0.05,\Delta=0.25$ 时 $c_{WT}=3.1941$，临界值序列为

\[
3.1941,\ 2.6859,\ 2.4270,\ 2.2586,\ 2.1360,
\]

正好落在 OF（4.562, 3.226, 2.634, 2.281, 2.040）与 Pocock（2.413 恒定）之间。

表 2.5 给出 IF 与 ASN/$n_\mathrm f$。一个常用的经验是：**$\Delta=0.40$ 在大多数情形下比 Pocock 更划算**——最大样本量更小，平均样本量却接近。例如 $K=4$、$\alpha=0.05$、80% 效能：Pocock 的 IF 为 1.202、ASN/$n_\mathrm f=0.805$；$\Delta=0.40$ 的 IF 为 1.128、ASN/$n_\mathrm f=0.793$。两者 ASN 几乎一样，但最大样本量小了约 6%。

#### 最优形状参数 $\Delta^*$

既然 $\Delta$ 可以连续变化，自然要问：哪个 $\Delta$ 使 $H_1$ 下的 ASN 最小？答案是 $\Delta^*=\Delta^*(K,\alpha,\beta)$，一般随效能升高而增大：80% 效能时约 0.35–0.45，90% 时约 0.44–0.51。表 2.6 给出常用取值。

书中的例子：$K=4$、$\alpha=0.05$、80% 效能、$|\delta|=0.30$。查表得 $\Delta^*=0.367$、$c_{WT}(4,0.05,0.367)=2.646$，临界值为

\[
2.646,\ 2.413,\ 2.286,\ 2.200.
\]

固定样本量 $n_\mathrm f=(1.96+0.842)^2/0.30^2=87.2$，最大样本量

\[
N=1.110\times87.2=96.8,\qquad n=24.2,
\]

$H_1$ 下平均样本量

\[
\mathrm{ASN}_{H_1}=0.793\times87.2=69.1.
\]

与 Pocock 相比：Pocock 的 ASN 为 $0.805\times87.2=70.2$，只高 1.1，但最大样本量为 $1.202\times87.2=104.8$，高出 8.0。WT 族用很小的 ASN 代价换来了明显的最大样本量节省。

书里还提到两种替代最优准则：

\[
N+\mathrm{ASN}_{H_1}
\tag{2.8}
\]

与

\[
\mathrm{ASN}_{H_0}+\mathrm{ASN}_{H_{01}}+\mathrm{ASN}_{H_1},
\tag{2.9}
\]

其中 $H_{01}$ 表示介于 $H_0$ 与 $H_1$ 之间的参数值。不同准则会给出不同的 $\Delta^*$；选择哪一个，取决于试验更在意最大样本量、$H_1$ 下的平均样本量，还是全参数空间上的平均表现。

**一个重要的限制**：$\Delta^*$ 依赖你假定的 $\delta$。如果样本量是按最小临床相关差异算的，而真实效应更大，$\Delta^*$ 的最优性就不再成立。书里明确提醒：只有在「$\delta$ 既代表最小临床相关差异、又代表假定的真实状态」时，表 2.6 才可直接使用。

### 2.1.5 Haybittle–Peto 与 Köpcke 混合策略

Haybittle (1971) 与 Peto 等 (1976) 提出一种更简单、也更保守的规则：

\[
u_1=\cdots=u_{K-1}=3,\qquad u_K=z_{\alpha/2}.
\]

前 $K-1$ 次都用 3 作为临界值，最后一次用固定样本的 1.96。这个规则的实际上界会略高于 $\alpha$，但超出很小；把 $u_K$ 稍微调大即可精确守住 $\alpha$。例如 $K=5$、$\alpha=0.05$ 时，调整后的 $u_K=1.990$——只比 1.96 大一点，远小于 Pocock 的 2.413 与 OF 的 2.040。

Haybittle–Peto 的优点是**极易沟通**：前几次「没有 3 个标准差就别停」，最后一次「按常规 0.05 判断」。缺点是它对早期停止过于严格，ASN 节省不如 OF；而且如果只做 1–2 次期中分析，3 这个门槛可能高得不切实际。

Köpcke (1984, 1989) 的「混合策略」则在 OF 与 Pocock 之间做折中：前几个阶段用 OF 型（递减）临界值，后几个阶段用常数临界值；或者反过来。这样可以在「最小化最大样本量」与「最小化平均样本量」这两个互相竞争的目标之间取一个中间点。混合策略没有统一的表格，通常需要针对具体 $K$ 数值求解。

## 2.2　对称设计：Pampallona–Tsiatis

### 2.2.1 为什么要「接受 $H_0$」的边界

前面所有经典设计都只回答「什么时候拒绝 $H_0$」。如果试验做到最后仍不显著，我们只是「不拒绝」，并没有一个受控的「接受 $H_0$」结论。Pampallona 与 Tsiatis (1994) 在 $\Delta$ 类边界上加入一条**下边界**：越过上边界拒绝 $H_0$，越过下边界接受 $H_0$，中间继续。这样 II 类错误 $\beta$ 也被明确控制。

双侧对称设计的继续域是

\[
\mathscr C_k^*=\bigl(-u_k^1;\,-u_k^0\bigr)\cup\bigl(u_k^0;\,u_k^1\bigr),
\qquad k=1,\ldots,K-1,
\]

并在最后阶段要求

\[
u_K^0=u_K^1.
\tag{2.10}
\]

上下边界都取 $\Delta$ 类形状：

\[
u_k^0=\max\bigl\{0,\ \vartheta_k-c^0(K,\alpha,\beta,\Delta)\,k^{\Delta-1/2}\bigr\},
\tag{2.11}
\]

\[
u_k^1=c^1(K,\alpha,\beta,\Delta)\,k^{\Delta-1/2},
\tag{2.12}
\]

其中 $\vartheta_k$ 是 $H_1$ 下 $Z_k^*$ 的均值。常数 $c^0,c^1$ 由两个方程确定：$H_0$ 下拒绝概率等于 $\alpha$，$H_1$ 下拒绝概率等于 $1-\beta$。样本量由

\[
n=\frac{(c^0+c^1)^2K^{2(\Delta-1)}}{\delta^2}
\tag{2.13}
\]

给出；等价地，

\[
\vartheta_k=\sqrt{k}\,(c^0+c^1)K^{\Delta-1}.
\tag{2.14}
\]

式 (2.14) 保证了 $u_K^0=u_K^1$：把 $k=K$ 代入 (2.11)，$\vartheta_K=(c^0+c^1)K^{\Delta-1/2}$，所以 $u_K^0=c^1K^{\Delta-1/2}=u_K^1$。

**一个重要的细节**：$u_k^0$ 可能在前几个阶段等于 0。也就是说，早期样本量太小，根本不足以「接受 $H_0$」。这是合理的：在信息很少时，不应给出「证明无效」的强结论。表 2.7 中的 $k^*$ 就是「最早可以接受 $H_0$」的阶段。

### 2.2.2 四阶段例子（$\Delta=0$）

设 $K=4$、$\alpha=0.05$、$1-\beta=0.80$。查表 2.7：

\[
c^0=1.9892,\qquad c^1=3.9055.
\]

由 (2.14)，$\vartheta_k=\sqrt{k}\,(1.9892+3.9055)/4=\sqrt{k}\cdot1.4738$。于是

\[
u_1^0=0,\quad
u_2^0=\sqrt2\cdot1.4738-\frac{1.9892}{\sqrt2}=0.678,\quad
u_3^0=1.404,\quad
u_4^0=1.953,
\]

\[
u_1^1=3.906,\quad
u_2^1=\frac{3.9055}{\sqrt2}=2.762,\quad
u_3^1=2.255,\quad
u_4^1=1.953.
\]

注意末阶段的临界值 1.953 **低于**未调整的 1.96。这意味着：如果前面三个阶段都没有越过接受边界，末阶段的双侧 $p$ 值即使略大于 0.05（但小于 $2(1-\Phi(1.953))=0.0508$），仍然可以拒绝 $H_0$。从统计学上看这是正确的：拒绝不仅要求末阶段越过上边界，还要求此前没有越过下边界；下边界「挡掉」了一部分本可在末阶段拒绝的路径，所以上边界可以稍微放松。

但这个现象很难向临床团队解释，也可能不被监管接受。书里明确提醒这一点。Pampallona–Tsiatis 设计的拒绝边界比 OF、Pocock 都略小，原因也在这里：它把「接受 $H_0$」的概率纳入了拒绝边界的计算。

样本量：由 (2.13) 或表 2.7 的 IF=1.107，

\[
N=1.107\times31.4=34.8,\qquad n=8.7.
\]

$H_1$ 下 $\mathrm{ASN}=0.802\times31.4=25.2$。由于存在有利于 $H_0$ 的早停，$H_0$ 下的平均样本量只有 $0.722\,n_\mathrm f$，即 22.7 左右——这是经典设计做不到的。

### 2.2.3 四阶段例子（$\Delta=0.5$）

同样 $K=4$、$\alpha=0.05$、80%，但 $\Delta=0.5$：

\[
c^0=1.2488,\qquad c^1=2.2837.
\]

由 (2.14)，$\vartheta_k=\sqrt{k}\,(1.2488+2.2837)/4=\sqrt{k}\cdot0.8831$，于是

\[
(u_1^0,u_2^0,u_3^0,u_4^0)=(0.517,1.249,1.810,2.284),
\]

\[
(u_1^1,u_2^1,u_3^1,u_4^1)=(2.284,2.284,2.284,2.284).
\]

这里上边界是常数 2.284（Pocock 型），下边界从 0.517 递增到 2.284。最大样本量 $N=1.590\times31.4=49.9$，比固定设计多 59%；$H_1$ 下 ASN 为 $0.753\times31.4=23.6$，比 $\Delta=0$ 的 25.2 更小。$H_0$ 下 ASN 为 $0.695\,n_\mathrm f$。

**权衡很清楚**：$\Delta=0.5$ 用更大的最大样本量（49.9 对 34.8）换取更小的 $H_1$ 平均样本量（23.6 对 25.2）。如果试验的最大样本量是硬约束，$\Delta=0$ 更现实；如果更在意 $H_1$ 下的平均资源消耗，$\Delta=0.5$ 有吸引力。

### 2.2.4 表 2.7 的读法

表 2.7 的列是 $c^0,c^1,k^*,\mathrm{IF}$，括号内依次是 $H_0$、$H_0$ 与 $H_1$ 中点、$H_1$ 下的 ASN/$n_\mathrm f$。以 $K=4,\alpha=0.05,\Delta=0$ 为例：

- $c^0=1.9892$，$c^1=3.9055$；
- $k^*=2$：最早在第二次期中分析才可能接受 $H_0$；
- $\mathrm{IF}=1.107$：最大样本量比固定设计多 10.7%；
- 三个 ASN 比值为 0.722、0.802、0.802：$H_0$ 下省 27.8%，中点与 $H_1$ 下各约省 20%。

与 OF 的 $K=4$（IF=1.024、ASN/$n_\mathrm f=0.831$）相比，PT 的最大样本量更大，但 $H_0$ 下的平均样本量小得多。这是「用最大样本量换无效时的早停」。

### 2.2.5 扩展

Pampallona–Tsiatis 的设计还可以推广：

- **不同的上下形状**：$u_k^0$ 用 $\Delta_0$、$u_k^1$ 用 $\Delta_1$，分别控制接受与拒绝区域的形状；
- **最优 $\Delta^*$**：使 $H_1$ 下 ASN 最小；在合理假定下最优值落在 $0.4<\Delta<0.5$，但伴随最大样本量的大幅增加，实用性存疑；
- **单侧版本**：见 2.3 节，下边界可以为负，公式略有不同。

## 2.3　单侧设计

### 2.3.1 单侧与双侧的数值巧合

确证性试验常用单侧 $\alpha=0.025$，等价于双侧 $\alpha=0.05$。对固定样本设计，单侧 $z_{0.975}=1.96$ 与双侧 $\alpha=0.05$ 的临界值完全相同。对成组序贯设计，这个等价**近似**成立：

- 单侧设计只关心上尾，双侧设计同时关心上下两尾；
- 在 $H_0$ 下，同时出现「上尾越界」与「下尾越界」的概率极小；
- 因此单侧 $\alpha$ 的临界值与双侧 $2\alpha$ 的临界值差异通常在 $5\times10^{-5}$ 以下（$K\le10$）。

书中给出的数值验证是：表 2.1、2.3、2.4、2.5 中取 $2\alpha$ 的数值，可以直接用于单侧 $\alpha$ 的设计。例如单侧 $\alpha=0.025$ 的 OF、$K=4$，临界值与双侧 $\alpha=0.05$ 的 4.049、2.863、2.337、2.024 在五位小数上相同。

**但这只是数值巧合，不是定义上的等价。** 单侧设计没有下尾拒绝区域，双侧设计有；自由度、样本量、边界的解释都不同。正式设计必须明确写「单侧还是双侧」，不能拿双侧表直接套。

### 2.3.2 DeMets–Ware 的常数无效性边界

单侧设计里，「无效」更容易定义：如果 $Z_k^*$ 明显低于备择假设的方向，继续下去也没有意义。DeMets 与 Ware (1980, 1982) 提出「非对称方法」：继续域为

\[
\mathscr C_k^*=(u^L;\,u_k),\qquad k=1,\ldots,K-1,
\]

其中 $u^L$ 是一个**常数**下界；若 $Z_k^*<u^L$，因无效停止。拒绝域仍是 $[u_k;\infty)$。上边界 $u_k$ 仍取 $\Delta$ 类形状（OF 或 Pocock）。

表 2.9 摘录（$K=4$、$\alpha=0.025$、OF 型上边界）：

| $u^L$ | $c$ | 临界值 $u_1,\ldots,u_4$ | $H_0$ 下期望阶段数 |
|---:|---:|---|---:|
| 0.5 | 3.8345 | 3.835, 2.711, 2.214, 1.917 | 1.64 |
| 0 | 3.9763 | 3.976, 2.812, 2.296, 1.988 | 2.17 |
| $-0.5$ | 4.0283 | 4.028, 2.848, 2.326, 2.014 | 2.78 |
| $-\infty$ | 4.0486 | 4.049, 2.863, 2.337, 2.024 | 3.99 |

读表要点：

- **临界值对 $u^L$ 不敏感。** 从 $-\infty$ 到 $-0.5$，末阶段临界值只从 2.024 降到 2.014；只有 $u^L=0.5$ 时才有明显下降（1.917）。
- **$H_0$ 下的期望阶段数对 $u^L$ 很敏感。** 从 3.99 降到 2.78（$u^L=-0.5$）再到 1.64（$u^L=0.5$）。无效性停止的主要收益在这里。
- **正 $u^L$ 危险。** $u^L=0.5$ 对应「单侧 $p>0.3085$ 就停」，在 $H_1$ 下也可能触发，导致功效损失。书中明确不建议在实际中使用正 $u^L$。

DeMets–Ware 的「常数似然方法」还让下界依赖功效 $1-\beta$（Wald 1947 的思想），但同样不能在控制 II 类错误的意义下「接受 $H_0$」。这类方法的主要价值是**无效性停止**，不是「证明无效」。

### 2.3.3 单侧 Pampallona–Tsiatis

把 2.2 节的对称设计搬到单侧，下边界不再取 $\max\{0,\cdot\}$，允许为负：

\[
u_k^0=\vartheta_k-c^0(K,\alpha,\beta,\Delta)\,k^{\Delta-1/2},
\qquad
u_k^1=c^1(K,\alpha,\beta,\Delta)\,k^{\Delta-1/2}.
\]

继续域是 $(u_k^0;u_k^1)$，$Z_k^*\le u_k^0$ 接受 $H_0$，$Z_k^*\ge u_k^1$ 拒绝。

例：$K=4$、单侧 $\alpha=0.025$、80%、$\Delta=0$。查表 2.12：

\[
c^0=2.0191,\qquad c^1=3.8989.
\]

由 (2.14)，$\vartheta_k=\sqrt{k}\cdot1.4795$，于是

\[
(u_1^0,\ldots,u_4^0)=(-0.540,0.665,1.397,1.949),
\]

\[
(u_1^1,\ldots,u_4^1)=(3.899,2.757,2.251,1.949).
\]

第一阶段的接受边界是负数——这意味着第一阶段几乎不可能接受 $H_0$，但并不是「不可能」，因为 $Z_1^*$ 可以落在 $-0.540$ 以下。最大样本量 $N=1.116\times31.4=35.0$，$H_1$ 下 ASN 为 $0.797\times31.4=25.0$。

$\Delta=0.5$ 时 $c^0=1.2548,c^1=2.2830$，上边界为常数 2.283，下边界为 $(0.514,1.247,1.809,2.283)$，$N=1.595\times31.4=50.1$。

当 $\alpha=\beta$ 时，单侧 PT 变成完全对称：$c^0=c^1$，拒绝 $H_0$ 与拒绝 $H_1$ 的区域相同。这正是 Emerson 与 Fleming (1989) 的单侧检验。

## 2.4　约束性与非约束性无效边界

### 2.4.1 两种无效边界的定义

到 2.3 节为止，无效边界都是**约束性（binding）**的：方案规定「若 $Z_k^*<u^L$ 就必须停止」，而且 I 类错误的计算**依赖你确实遵守这个规则**。如果你在越过无效边界后继续试验，实际的 I 类错误会超过 $\alpha$。

**非约束性（non-binding）**无效边界则不同：

- 拒绝边界取自**没有无效性停止**的原始设计（例如 OF 的 $c^1=4.0486$）；
- 无效边界只是「建议」：越过它可以停，也可以不停；
- I 类错误由拒绝边界保证，不受你是否遵守无效规则的影响；
- 但 II 类错误（功效）**不再受控**：如果该停不停，实际功效可能低于计划。

用公式说，非约束性设计的拒绝边界仍由 $c^1$ 决定，而无效边界 $c^0$ 单独由「假定遵守规则时功效达到 $1-\beta$」解出。因为 $c^0$ 不影响 I 类错误（拒绝边界已经固定），这个求解是一维的。

### 2.4.2 数值例子

仍用单侧、$K=4$、$\alpha=0.025$、80%、$\Delta=0$。

**约束性**（表 2.12）：$c^0=2.0191$、$c^1=3.8989$、$\mathrm{IF}=1.116$；$H_0$、中点、$H_1$ 下的 ASN/$n_\mathrm f$ 为 0.560、0.765、0.797。

**非约束性**（表 2.14）：拒绝边界取无无效性 OF 的 $c^1=4.0486$；解功效方程得 $c^0=2.0232$；$\mathrm{IF}=1.174$；三个 ASN 比值为 0.580、0.804、0.847。

于是

\[
(u_1^0,\ldots,u_4^0)=(-0.505,0.716,1.461,2.024),
\]

\[
(u_1^1,\ldots,u_4^1)=(4.049,2.863,2.337,2.024).
\]

对比两组数：

- **非约束性 IF 更大**（1.174 对 1.116）：为了在「可能不遵守无效规则」的世界里仍然守住功效，最大样本量要增加约 5%。
- **非约束性 $H_1$ 下 ASN 更大**（0.847 对 0.797）：无效停止的收益也变小了，因为拒绝边界更严。
- **非约束性 $H_0$ 下 ASN 也更大**（0.580 对 0.560）：这一点容易被想反。非约束性的拒绝边界更严（4.049 对 3.899），路径更不容易在早期被拒绝，平均要走到更晚才停；所以它在 $H_0$ 下省得**更少**，与「更大的最大样本量」方向一致。

书中的结论是：约束性无效边界的统计效率略好，但代价是必须严格遵守停止规则；而非约束性的效率损失通常很小（本例最大样本量多约 5%），却换来了操作灵活性。因此，**监管与实务上更推荐非约束性**。

### 2.4.3 FDA 的态度

FDA (2019) 的 *Adaptive Design Clinical Trials for Drugs and Biologics* 指南对这个问题说得很直接（教程自译，非译本原文）：

> 试验设计常采用非约束性无效规则：无效停止标准只是指导原则，是否遵守取决于期中结果的总体情况。把这种非约束性无效指导加入固定样本试验，或加入已有适当成组序贯疗效停止规则的试验，不会增加 I 类错误概率，通常是合适的。另一种做法是采用约束性无效规则：一旦满足无效标准，试验就应始终停止。约束性规则可以在疗效分析上提供一些优势（例如放宽疗效判定阈值），但只有在停止规则被遵守时，I 类错误概率才受控。因此，如果试验在满足预先指定的约束性无效规则后仍继续，FDA 很可能认为该试验未能提供疗效证据，无论最终分析结果如何。还要注意，一些 DMC 可能更喜欢非约束性无效指导的灵活性。

这段话把两件事分得很清楚：

1. **非约束性不增加 I 类错误**——因为拒绝边界没有因无效停止而放松；
2. **约束性的「优势」是有条件的**——条件就是「必须停」。一旦不停，I 类错误失控，整个试验的疗效证据可能被否定。

因此，实际方案里如果写「无效边界」，最稳妥的写法是：

- 拒绝边界按**无无效性**的原始设计计算；
- 无效边界写成「DMC 可建议停止」而非「必须停止」；
- 样本量与功效按「假定遵守」计算，但在方案中说明这是保守假设；
- 如果确实需要约束性边界，必须在方案与 DMC 章程中写明「必须停」，并接受相应的监管审查。

## 2.5　双侧设计的说明

单侧设计只有一个上尾，双侧设计有上下两个尾。直觉上，双侧 $\alpha$ 就是两个单侧 $\alpha/2$；对固定样本设计这是对的。对成组序贯设计，事情稍微复杂：

- 一个**没有约束性无效边界**的双侧设计，等价于两个**带约束性无效边界**的单侧设计；
- 因为「在下尾越界」在单侧设计中会被视为「接受 $H_0$」而停止，而在双侧设计中它只是「另一个方向的拒绝」；
- 两个方向的拒绝概率相加等于 $\alpha$，所以每个单侧设计分到 $\alpha/2$。

这个等价关系有一个实际后果：**双侧设计的「接受 $H_0$」不是对称的**。如果你在左侧越界，你拒绝的是「效应为正」的单侧假设；但在双侧框架下，你仍然是在拒绝 $H_0:\mu=\mu_0$。解释时必须说清楚方向。

书里还指出，双侧设计的功效公式 (2.3) 与单侧略有不同：双侧要把两个尾都算进去，单侧只算一个。对常见的 $\alpha=0.05$、80% 情形，差异很小，但正式计算应以设计所声明的单双侧为准。

**实践建议**：

- 方案中明确写「单侧 $\alpha=0.025$」或「双侧 $\alpha=0.05$」，不要只写「$\alpha=0.05$」；
- 不要拿双侧表直接做单侧设计，即使数值几乎相同；
- 如果使用非约束性无效边界，明确说明「功效计算假定遵守无效规则」；
- 如果使用约束性无效边界，明确说明「必须停」，并准备接受监管对 I 类错误的审查。

## 教学补充

### 补充 A：OF 为什么是「反复做似然比检验」

第 1 章把 $S_k$ 定义为累积统计量，$\operatorname{Var}(S_k)=k$（等信息阶段）。OF 的边界在 $Z$ 尺度上是 $c/\sqrt{k}$，换到 $S$ 尺度就是常数 $c$。而 $S_k$ 在 $H_1$ 下的漂移是 $\delta nk$，随 $k$ 线性增长；常数边界意味着「累积证据超过同一个门槛就拒绝」。这正是似然比检验的形态：把每个阶段的对数似然比加起来，超过常数就停。

Pocock 的 $S$ 边界是 $c\sqrt{k}$，随 $\sqrt{k}$ 增长，相当于「门槛随信息量一起放宽」；它更愿意在早期拒绝，代价是末阶段的门槛仍然很高（2.413），所以「末阶段 $p<0.05$ 但不显著」更常见。

### 补充 B：为什么 PT 的末阶段临界值可以低于 1.96

考虑一条路径：前三个阶段都落在接受域之外、继续域之内，末阶段 $Z_4^*=1.955$。在固定样本设计里，这不能拒绝（$p=0.0506>0.05$）。但在 PT 设计里，这条路径能走到末阶段，本身已经说明「前三个阶段没有越过下边界」；下边界挡住了一部分「本会在末阶段拒绝」的路径，所以末阶段的拒绝边界可以稍微放松到 1.953。整体 I 类错误仍是 0.05。

这不是「偷跑」，而是序贯检验的普遍特征：**拒绝概率是按路径算的，不是按单次 $p$ 值算的**。只要把「走到末阶段」的概率与「末阶段越界」的概率一起算，整体 $\alpha$ 就守得住。问题是这个逻辑很难向非统计人员解释，监管也可能不接受「末阶段 $p=0.0505$ 却拒绝」，所以 PT 设计在实践中要慎用，或至少提前与监管沟通。

### 补充 C：IF 不是「惩罚」，是「同样的效能需要多少最大样本量」

$\mathrm{IF}=N/n_\mathrm f$ 容易被读成「序贯设计让样本量变大，所以更差」。正确的读法是：**在保持同样 $\alpha$ 与 $1-\beta$ 的前提下，序贯设计需要多大的最大样本量**。多出来的部分是「期中分析的机会成本」；它换来了 $H_1$ 下更小的平均样本量，以及无效时提前停止的可能。

因此，比较设计时至少要看三个数：

1. **最大样本量 $N$**：预算、招募周期、伦理承诺的上限；
2. **$H_1$ 下 ASN**：真实效应符合预期时的平均成本；
3. **$H_0$ 或中间效应下的 ASN**：无效或效应较小时的早停收益（只有 PT/无效性设计才有明显收益）。

只看 IF 或只看 ASN，都会得出片面的结论。

### 补充 D：怎么读这一章的 15 张表

这一章的表看起来多，其实只有四个维度在变：

- **设计族**：OF、Pocock、WT、PT、DeMets–Ware；
- **单双侧**：双侧 $\alpha$、单侧 $\alpha$；PT 还分 binding/non-binding；
- **$\alpha$ 与效能**：0.005/0.01/0.025/0.05，80%/90%；
- **形状参数**：$\Delta=-0.25,0,0.25,0.5$。

读表时先确定这四件事，再找对应的表：

| 你要什么 | 看哪张表 |
|---|---|
| OF/Pocock 的常数 | 表 2.1 |
| OF/Pocock 各阶段临界值 | 表 2.2 |
| OF/Pocock 的 IF 与 ASN | 表 2.3 |
| WT 的常数 | 表 2.4 |
| WT 的 IF 与 ASN | 表 2.5 |
| WT 最优 $\Delta^*$ | 表 2.6 |
| 双侧 PT 常数与 IF（80%/90%） | 表 2.7 / 2.8 |
| DeMets–Ware 临界值与期望阶段数 | 表 2.9 |
| DeMets–Ware 的 IF 与 ASN（80%/90%） | 表 2.10 / 2.11 |
| 单侧 PT 常数与 IF（80%/90%） | 表 2.12 / 2.13 |
| 单侧非约束性 PT | 表 2.14 / 2.15 |

表格的括号也有固定含义：表 2.3/2.5/2.10/2.11 的括号是 ASN/$n_\mathrm f$；表 2.7/2.8/2.12/2.13/2.14/2.15 的括号是三个 ASN 比值（$H_0$、中点、$H_1$）。先把括号的含义记牢，再读数。

## 案例 2.1　四阶段肿瘤试验的设计选择（教学构造）

> 本案例的数字由 `code/chapter-02.R` 复算，试验背景为教学构造，不是原书案例，也不是真实试验数据。

某四阶段、双侧 $\alpha=0.05$、目标效能 80% 的试验，主要终点为标准化效应 $\delta=0.5$。固定样本设计需要 $n_\mathrm f=31.4$。团队在 OF、Pocock、WT（$\Delta=0.25$）、PT（$\Delta=0$）、PT（$\Delta=0.5$）之间选择。把表 2.3/2.5/2.7 的数值代入：

| 设计 | IF | 最大 $N$ | 每阶段 $n$ | $H_1$ ASN | $H_0$ ASN/$n_\mathrm f$ | 末阶段临界值 |
|---|---:|---:|---:|---:|---:|---:|
| OF | 1.024 | 32.2 | 8.05 | 26.1 | — | 2.024 |
| Pocock | 1.202 | 37.7 | 9.4 | 25.3 | — | 2.413 |
| WT $\Delta=0.25$ | 1.065 | 33.4 | 8.4 | 25.1 | — | 2.113 |
| PT $\Delta=0$ | 1.107 | 34.8 | 8.7 | 25.2 | 0.722 | 1.953 |
| PT $\Delta=0.5$ | 1.590 | 49.9 | 12.5 | 23.6 | 0.695 | 2.284 |

**怎么选**：

- 如果最大样本量是硬约束（例如招募能力只允许 35 人），OF 或 WT $\Delta=0.25$ 最合适：最大 $N$ 接近固定设计，ASN 只比 Pocock 多不到 1 人。
- 如果更在意 $H_1$ 下的平均成本，Pocock 的 ASN 25.3 与 PT $\Delta=0$ 的 25.2 几乎一样，但 Pocock 的最大 $N$ 更大（37.7 对 34.8），末阶段临界值也更高（2.413 对 1.953）。PT $\Delta=0$ 在平均与最大之间更均衡。
- PT $\Delta=0.5$ 的 ASN 最低（23.6），但最大 $N=49.9$，比固定设计多 59%；如果试验需要 50 人才能完成，而招募只有 40 人，这个设计不可行。
- 如果「无效时尽早停止」是重要目标（例如药物有安全性风险），PT 的 $H_0$ ASN 只有固定设计的 70% 左右，优势明显；OF/Pocock 没有这个能力。

**一个常见的错误**是把「ASN 最小」当成唯一目标，选 PT $\Delta=0.5$，然后在方案里写最大样本量 50，实际招募不上去。正确的做法是先定最大样本量的可行上限，再在这个约束下比较 ASN；如果上限很紧，OF 往往胜出。

## 交互演示

### 教程图 2.1　五种边界的形状：从 OF 到 Pocock

```html
<div class="viz" data-viz id="viz-02-shapes">
  <div class="viz-head">
    <p class="viz-title">教程图 2.1　五种边界的形状（$Z$ 尺度）</p>
    <p class="viz-sub">横轴阶段 $k$，纵轴临界值 $u_k$。OF 按 $c/\sqrt{k}$ 递减，Pocock 为常数，WT 介于两者之间，Haybittle–Peto 前几阶段固定为 3、末阶段调到约 1.99。切换 $K$ 与显示项；曲线由 R 预计算的常数绘制。原书图 2.1、2.4 的教学重绘，非原书图片。</p>
  </div>
  <div class="viz-body">
    <div class="viz-controls">
      <div class="ctl">
        <label for="v2-k">阶段数 K</label>
        <input type="range" id="v2-k" min="2" max="6" step="1" value="5">
        <output id="v2-kval">5</output>
      </div>
      <div class="ctl">
        <label>显示</label>
        <span id="v2-which" style="display:flex;flex-wrap:wrap;gap:10px">
          <label><input type="checkbox" data-key="OF" checked> OF</label>
          <label><input type="checkbox" data-key="P" checked> Pocock</label>
          <label><input type="checkbox" data-key="WT25" checked> WT 0.25</label>
          <label><input type="checkbox" data-key="WT40"> WT 0.40</label>
          <label><input type="checkbox" data-key="HP"> Haybittle–Peto</label>
        </span>
      </div>
    </div>
    <div id="v2-shapes" class="chart-scroll"></div>
    <div class="viz-readout prose" id="v2-shapes-readout"></div>
    <div class="viz-legend">
      <span class="item"><span class="swatch" style="background:var(--series-1)"></span>O'Brien–Fleming</span>
      <span class="item"><span class="swatch" style="background:var(--series-2)"></span>Pocock</span>
      <span class="item"><span class="swatch" style="background:var(--series-3)"></span>WT $\Delta=0.25$</span>
      <span class="item"><span class="swatch" style="background:var(--series-4)"></span>WT $\Delta=0.40$</span>
      <span class="item"><span class="swatch" style="background:var(--series-5)"></span>Haybittle–Peto</span>
    </div>
  </div>
</div>
<script>
(function () {
  var DATA = {
    OF: {2:[2.7965,1.9774],3:[3.4711,2.4544,2.0040],4:[4.0486,2.8628,2.3375,2.0243],5:[4.5617,3.2256,2.6337,2.2809,2.0401],6:[5.0283,3.5555,2.9031,2.5141,2.2487,2.0528]},
    P:  {2:[2.1783,2.1783],3:[2.2895,2.2895,2.2895],4:[2.3613,2.3613,2.3613,2.3613],5:[2.4132,2.4132,2.4132,2.4132,2.4132],6:[2.4532,2.4532,2.4532,2.4532,2.4532,2.4532]},
    WT25:{2:[2.4239,2.0382],3:[2.7411,2.3050,2.0828],4:[2.9887,2.5132,2.2709,2.1133],5:[3.1941,2.6859,2.4270,2.2586,2.1360],6:[3.3708,2.8345,2.5612,2.3835,2.2542,2.1537]},
    WT40:{2:[2.2625,2.1110],3:[2.4395,2.2761,2.1857],4:[2.5651,2.3933,2.2982,2.2330],5:[2.6624,2.4841,2.3854,2.3178,2.2666],6:[2.7420,2.5584,2.4567,2.3871,2.3344,2.2922]},
    HP:  {2:[3.0000,1.9673],3:[3.0000,3.0000,1.9751],4:[3.0000,3.0000,3.0000,1.9828],5:[3.0000,3.0000,3.0000,3.0000,1.9900],6:[3.0000,3.0000,3.0000,3.0000,3.0000,1.9970]}
  };
  var META = {
    OF:{label:"OF", color:"var(--series-1)", dash:""},
    P:{label:"Pocock", color:"var(--series-2)", dash:""},
    WT25:{label:"WT 0.25", color:"var(--series-3)", dash:"6 4"},
    WT40:{label:"WT 0.40", color:"var(--series-4)", dash:"6 4"},
    HP:{label:"Haybittle–Peto", color:"var(--series-5)", dash:"2 3"}
  };
  function init() {
    var host = document.getElementById("v2-shapes");
    if (!host || !window.GSDesign) return;
    var G = window.GSDesign;
    var kEl = document.getElementById("v2-k");
    var kOut = document.getElementById("v2-kval");
    var read = document.getElementById("v2-shapes-readout");
    var boxes = document.querySelectorAll("#v2-which input");

    function draw() {
      var K = +kEl.value;
      kOut.textContent = K;
      var yMax = 5.6;
      var chart = new G.Chart(host, {
        height: 350, xLabel: "阶段 k", yLabel: "临界值 u_k（Z 尺度）",
        xDomain: [1, K], yDomain: [1.7, yMax], xTicks: Math.min(K, 6), yTicks: 6,
        xFormat: function (v) { return v.toFixed(0); }
      });
      chart.setScales([1, K], [1.7, yMax]).axes();

      var active = [], html = "";
      for (var i = 0; i < boxes.length; i++) {
        if (!boxes[i].checked) continue;
        var key = boxes[i].getAttribute("data-key");
        active.push(key);
        var ys = DATA[key][K], pts = [];
        for (var k = 1; k <= K; k++) pts.push([k, ys[k - 1]]);
        chart.line(pts, { color: META[key].color, width: key === "HP" ? 1.6 : 2.4, dash: META[key].dash });
        chart.dots(pts, { color: META[key].color, r: 3.6 });
        html += "<br><b>" + META[key].label + "</b>：$u_k$ = " +
          ys.map(function (v) { return v.toFixed(3); }).join(", ") +
          "；首阶段双侧 $p$ = " + (2 * (1 - G.pnorm(ys[0]))).toExponential(1) +
          "；末阶段 $u_K$ = " + ys[K - 1].toFixed(3) + "。";
      }
      read.innerHTML = "<b>K = " + K + "</b>，整体双侧 $\\alpha=0.05$。" +
        (active.length ? html : "<br>至少勾选一个设计。");
      if (window.renderMathInElement) {
        window.renderMathInElement(read, { delimiters: [{ left: "$", right: "$", display: false }], throwOnError: false });
      }
    }
    kEl.addEventListener("input", draw);
    for (var i = 0; i < boxes.length; i++) boxes[i].addEventListener("change", draw);
    document.getElementById("viz-02-shapes").__redraw = draw;
    draw();
  }
  (window.__viz = window.__viz || []).push(init);
})();
</script>
```

**这张图要看三件事**：

1. **OF 的曲线陡降，Pocock 的水平。** OF 从 4.56 降到 2.04，前几阶段几乎不可能拒绝；Pocock 从 2.41 到 2.41，早期就有 1.6% 的机会。
2. **WT 的曲线在两者之间。** $\Delta=0.25$ 从 3.19 降到 2.14；$\Delta=0.40$ 更平，接近 Pocock。$\Delta$ 就是「曲线有多平」的旋钮。
3. **Haybittle–Peto 前几阶段是 3，末阶段突然降到 1.99。** 它不追求曲线光滑，只追求「早期严格、末期接近常规」。$K=2$ 时末阶段 1.967，甚至略低于 1.96——这是因为只做一次期中分析时，3 的门槛已经足够保守，末阶段可以稍微放松。

### 教程图 2.2　IF 与 ASN 随阶段数的变化

```html
<div class="viz" data-viz id="viz-02-ifasn">
  <div class="viz-head">
    <p class="viz-title">教程图 2.2　最大样本量与平均样本量：$K$ 的边际收益</p>
    <p class="viz-sub">上图为膨胀因子 IF，下图为 $H_1$ 下 ASN/$n_\mathrm f$。实线 80% 效能，虚线 90%。OF 的 IF 小但 ASN 节省也小；Pocock 的 IF 大但 ASN 更低，且在 $K\ge6$ 后几乎不再下降。数值由 R 预计算（表 2.3 的连续版）。原书图 2.3 的教学重绘，非原书图片。</p>
  </div>
  <div class="viz-body">
    <div class="viz-controls">
      <div class="ctl">
        <label for="v2-k2">阶段数 K</label>
        <input type="range" id="v2-k2" min="1" max="10" step="1" value="4">
        <output id="v2-k2val">4</output>
      </div>
      <div class="ctl">
        <label>显示</label>
        <span id="v2-which2" style="display:flex;flex-wrap:wrap;gap:10px">
          <label><input type="checkbox" data-key="OF8" checked> OF 80%</label>
          <label><input type="checkbox" data-key="OF9"> OF 90%</label>
          <label><input type="checkbox" data-key="P8" checked> Pocock 80%</label>
          <label><input type="checkbox" data-key="P9"> Pocock 90%</label>
        </span>
      </div>
    </div>
    <div id="v2-if" class="chart-scroll"></div>
    <div id="v2-asn" class="chart-scroll"></div>
    <div class="viz-readout prose" id="v2-ifasn-readout"></div>
    <div class="viz-legend">
      <span class="item"><span class="swatch" style="background:var(--series-1)"></span>OF</span>
      <span class="item"><span class="swatch" style="background:var(--series-2)"></span>Pocock</span>
      <span class="item">实线 80%，虚线 90%</span>
    </div>
  </div>
</div>
<script>
(function () {
  var K = [1,2,3,4,5,6,7,8,9,10];
  var DATA = {
    OF8: {IF:[1.0000,1.0078,1.0174,1.0238,1.0284,1.0318,1.0345,1.0367,1.0384,1.0399], ASN:[1.0000,0.9022,0.8562,0.8314,0.8176,0.8086,0.8024,0.7977,0.7941,0.7913], color:"var(--series-1)", dash:""},
    OF9: {IF:[1.0000,1.0071,1.0161,1.0222,1.0265,1.0297,1.0323,1.0344,1.0360,1.0375], ASN:[1.0000,0.8511,0.7987,0.7674,0.7503,0.7393,0.7316,0.7259,0.7215,0.7180], color:"var(--series-1)", dash:"6 4"},
    P8:  {IF:[1.0000,1.1104,1.1663,1.2023,1.2284,1.2485,1.2648,1.2785,1.2901,1.3003], ASN:[1.0000,0.8529,0.8185,0.8051,0.7990,0.7960,0.7947,0.7943,0.7945,0.7950], color:"var(--series-2)", dash:""},
    P9:  {IF:[1.0000,1.1001,1.1506,1.1831,1.2065,1.2245,1.2392,1.2513,1.2617,1.2708], ASN:[1.0000,0.7759,0.7210,0.6975,0.6849,0.6774,0.6726,0.6694,0.6673,0.6658], color:"var(--series-2)", dash:"6 4"}
  };
  var NAME = {OF8:"OF 80%", OF9:"OF 90%", P8:"Pocock 80%", P9:"Pocock 90%"};
  function init() {
    var h1 = document.getElementById("v2-if"), h2 = document.getElementById("v2-asn");
    if (!h1 || !h2 || !window.GSDesign) return;
    var G = window.GSDesign;
    var kEl = document.getElementById("v2-k2"), kOut = document.getElementById("v2-k2val");
    var read = document.getElementById("v2-ifasn-readout");
    var boxes = document.querySelectorAll("#v2-which2 input");

    function draw() {
      var kk = +kEl.value; kOut.textContent = kk;
      var c1 = new G.Chart(h1, {height: 240, xLabel: "阶段数 K", yLabel: "膨胀因子 IF",
        xDomain: [1,10], yDomain: [0.98,1.35], xTicks: 5, yTicks: 5,
        xFormat: function(v){return v.toFixed(0);}, yFormat: function(v){return v.toFixed(2);}});
      c1.setScales([1,10],[0.98,1.35]).axes();
      var c2 = new G.Chart(h2, {height: 240, xLabel: "阶段数 K", yLabel: "ASN_H1 / n_f",
        xDomain: [1,10], yDomain: [0.64,1.03], xTicks: 5, yTicks: 5,
        xFormat: function(v){return v.toFixed(0);}, yFormat: function(v){return v.toFixed(2);}});
      c2.setScales([1,10],[0.64,1.03]).axes();

      var html = "<b>K = " + kk + "</b>。";
      for (var i = 0; i < boxes.length; i++) {
        if (!boxes[i].checked) continue;
        var key = boxes[i].getAttribute("data-key"), d = DATA[key], pts1 = [], pts2 = [];
        for (var j = 0; j < 10; j++) { pts1.push([K[j], d.IF[j]]); pts2.push([K[j], d.ASN[j]]); }
        c1.line(pts1, {color: d.color, dash: d.dash, width: 2.2});
        c1.dots([[kk, d.IF[kk-1]]], {color: d.color, r: 4});
        c2.line(pts2, {color: d.color, dash: d.dash, width: 2.2});
        c2.dots([[kk, d.ASN[kk-1]]], {color: d.color, r: 4});
        html += "<br><b>" + NAME[key] + "</b>：IF = " + d.IF[kk-1].toFixed(3) +
          "，ASN/$n_\\mathrm f$ = " + d.ASN[kk-1].toFixed(3) + "。";
      }
      read.innerHTML = html;
      if (window.renderMathInElement) {
        window.renderMathInElement(read, {delimiters:[{left:"$",right:"$",display:false}],throwOnError:false});
      }
    }
    kEl.addEventListener("input", draw);
    for (var i = 0; i < boxes.length; i++) boxes[i].addEventListener("change", draw);
    document.getElementById("viz-02-ifasn").__redraw = draw;
    draw();
  }
  (window.__viz = window.__viz || []).push(init);
})();
</script>
```

**这张图要看三件事**：

1. **OF 的 IF 几乎是一条平线（1.00→1.04），Pocock 的 IF 明显上升（1.00→1.30）。** 多做期中分析，Pocock 的最大样本量代价更大。
2. **ASN 的下降在 $K=4$ 之后变平。** OF 从 0.831 降到 0.791（$K=10$），Pocock 从 0.805 降到 0.795；再往上加阶段，收益不到 1%。这就是「$K=5$ 左右足够」的由来。
3. **90% 效能时 Pocock 的 ASN 更低（0.666），但 IF 更高（1.271）。** 高功效放大了「早停收益」与「最大样本量代价」两边的差距。

### 教程图 2.3　对称设计的决策区域：上边界拒绝、下边界接受

```html
<div class="viz" data-viz id="viz-02-pt">
  <div class="viz-head">
    <p class="viz-title">教程图 2.3　Pampallona–Tsiatis 的继续、拒绝与接受区域</p>
    <p class="viz-sub">横轴阶段 $k$，纵轴 $Z_k^*$。上边界以上拒绝 $H_0$；双侧时下边界以下也拒绝，中间 $|Z_k^*|\le u_k^0$ 接受 $H_0$；两条边界之间继续。切换设计看 $\Delta$、单双侧与 binding/non-binding 的差别。原书图 2.5、2.7 的教学重绘，非原书图片。</p>
  </div>
  <div class="viz-body">
    <div class="viz-controls">
      <div class="ctl">
        <label for="v2-ptsel">设计</label>
        <select id="v2-ptsel">
          <option value="two0">双侧，Δ=0（binding）</option>
          <option value="two5">双侧，Δ=0.5（binding）</option>
          <option value="one0">单侧，Δ=0（binding）</option>
          <option value="nb0">单侧，Δ=0（non-binding）</option>
        </select>
      </div>
    </div>
    <div id="v2-pt" class="chart-scroll"></div>
    <div class="viz-readout prose" id="v2-pt-readout"></div>
    <div class="viz-legend">
      <span class="item"><span class="swatch" style="background:var(--series-2)"></span>拒绝 $H_0$</span>
      <span class="item"><span class="swatch" style="background:var(--accent-soft)"></span>继续</span>
      <span class="item"><span class="swatch" style="background:var(--series-3)"></span>接受 $H_0$</span>
    </div>
  </div>
</div>
<script>
(function () {
  var CFG = {
    two0: {c0:1.9892, c1:3.9055, D:0, sided:2, N:34.75, IF:1.107, p:"0.0508", label:"双侧 Δ=0"},
    two5: {c0:1.2488, c1:2.2837, D:0.5, sided:2, N:49.91, IF:1.590, p:"0.0224", label:"双侧 Δ=0.5"},
    one0: {c0:2.0191, c1:3.8989, D:0, sided:1, N:35.02, IF:1.116, p:"0.0257", label:"单侧 Δ=0"},
    nb0:  {c0:2.0232, c1:4.0486, D:0, sided:1, N:36.87, IF:1.174, p:"0.0215", label:"单侧 Δ=0，non-binding"}
  };
  function bounds(cfg) {
    var K = 4, u0 = [], u1 = [];
    for (var k = 1; k <= K; k++) {
      var th = (cfg.c0 + cfg.c1) * Math.sqrt(k) * Math.pow(K, cfg.D - 1);
      var s = Math.pow(k, cfg.D - 0.5);
      var lo = th - cfg.c0 * s;
      if (cfg.sided === 2) lo = Math.max(0, lo);
      u0.push(lo); u1.push(cfg.c1 * s);
    }
    u0[K - 1] = u1[K - 1];
    return {u0: u0, u1: u1};
  }
  function init() {
    var host = document.getElementById("v2-pt");
    if (!host || !window.GSDesign) return;
    var G = window.GSDesign;
    var sel = document.getElementById("v2-ptsel");
    var read = document.getElementById("v2-pt-readout");

    function draw() {
      var cfg = CFG[sel.value], b = bounds(cfg);
      var yMin = -2.6, yMax = 4.5;
      var chart = new G.Chart(host, {height: 380, xLabel: "阶段 k", yLabel: "Z_k*",
        xDomain: [0.5,4.5], yDomain: [yMin,yMax], xTicks: 4, yTicks: 6,
        xFormat: function(v){return v.toFixed(0);}});
      chart.setScales([0.5,4.5],[yMin,yMax]).axes();

      for (var k = 1; k <= 4; k++) {
        var lo = b.u0[k-1], hi = b.u1[k-1];
        // 继续带
        if (hi > lo) chart.rect(k - 0.34, lo, 0.68, hi - lo, {color:"var(--accent-soft)", opacity:0.9});
        // 拒绝：上尾
        chart.rect(k - 0.34, hi, 0.68, yMax - hi, {color:"var(--series-2)", opacity:0.55});
        if (cfg.sided === 2) chart.rect(k - 0.34, yMin, 0.68, -hi - yMin, {color:"var(--series-2)", opacity:0.55});
        // 接受：单侧为 Z<=u0；双侧为 |Z|<=u0
        if (cfg.sided === 1) {
          chart.rect(k - 0.34, yMin, 0.68, lo - yMin, {color:"var(--series-3)", opacity:0.45});
        } else if (lo > 0) {
          chart.rect(k - 0.34, -lo, 0.68, 2 * lo, {color:"var(--series-3)", opacity:0.45});
        }
      }
      // 边界线
      var p0 = [], p1 = [];
      for (var j = 0; j < 4; j++) { p0.push([j+1, b.u0[j]]); p1.push([j+1, b.u1[j]]); }
      chart.line(p1, {color:"var(--series-2)", width:2.4});
      chart.dots(p1, {color:"var(--series-2)", r:4});
      if (cfg.sided === 1) {
        chart.line(p0, {color:"var(--series-3)", width:2.2, dash:"6 4"});
        chart.dots(p0, {color:"var(--series-3)", r:3.6});
      } else {
        var p0n = p0.map(function(p){return [p[0], -p[1]];});
        chart.line(p0, {color:"var(--series-3)", width:2.2, dash:"6 4"});
        chart.line(p0n, {color:"var(--series-3)", width:2.2, dash:"6 4"});
        chart.dots(p0, {color:"var(--series-3)", r:3.6});
        chart.dots(p0n, {color:"var(--series-3)", r:3.6});
      }
      chart.text(chart.x(4.18), chart.y((b.u1[3]+yMax)/2), "拒绝", {size:11, anchor:"middle", color:"var(--series-2)", weight:600});
      if (cfg.sided === 1) {
        chart.text(chart.x(4.18), chart.y((yMin+b.u0[3])/2), "接受", {size:11, anchor:"middle", color:"var(--series-3)", weight:600});
      } else {
        chart.text(chart.x(4.18), chart.y(0), "接受", {size:11, anchor:"middle", color:"var(--series-3)", weight:600});
      }

      read.innerHTML = "<b>" + cfg.label + "</b>：$u^0$ = " + b.u0.map(function(v){return v.toFixed(3);}).join(", ") +
        "；$u^1$ = " + b.u1.map(function(v){return v.toFixed(3);}).join(", ") +
        "。最大 $N$ = " + cfg.N.toFixed(1) + "，IF = " + cfg.IF.toFixed(3) +
        "，末阶段" + (cfg.sided === 2 ? "双侧" : "单侧") + " $p$ 上限 = " + cfg.p + "。" +
        (sel.value === "nb0" ? " 非约束性：拒绝边界取自无无效性设计，I 类错误不依赖是否遵守无效规则。" : "");
      if (window.renderMathInElement) {
        window.renderMathInElement(read, {delimiters:[{left:"$",right:"$",display:false}],throwOnError:false});
      }
    }
    sel.addEventListener("change", draw);
    document.getElementById("viz-02-pt").__redraw = draw;
    draw();
  }
  (window.__viz = window.__viz || []).push(init);
})();
</script>
```

**这张图要看三件事**：

1. **接受区域在早期很窄，甚至不存在。** $\Delta=0$ 的双侧设计第一阶段 $u_1^0=0$，接受区域退化为一个点；到第二阶段才有 0.678 的宽度。早期样本量太小，不能「证明无效」。
2. **$\Delta=0.5$ 的接受区域更宽，上边界也更平。** 代价是最大样本量从 34.8 涨到 49.9。
3. **non-binding 的上边界更高。** 因为拒绝边界取自无无效性设计（4.049 对 3.899），I 类错误不依赖你是否遵守无效规则；代价是 IF 从 1.116 涨到 1.174。

## R 复算

脚本 `code/chapter-02.R` 只依赖 base R 与 `mvtnorm`；边界常数用 801/401 点 Simpson 递归积分，带接受边界的概率用 `mvtnorm::pmvnorm(Miwa(steps=128))`，Pampallona–Tsiatis 的二元方程组用 Nelder–Mead 接 BFGS。无随机数；本机一次完整运行约 1–2 分钟。以下为脚本原样输出（R 4.6.0，exit 0）：


```text
=====================================================================
 chapter-02.R  第 2 章 各阶段规模相同的程序  复算脚本
 教学实现，不是原书代码；无模拟数据
=====================================================================

== 0. 环境 ==
R version 4.6.0 (2026-04-24) 
mvtnorm 1.4.1 
rpact / gsDesign 未安装：全部用 base R + mvtnorm 手写

== 1. 表 2.1：常数 c_OF 与 c_P（双侧，递归积分）==
  K    alpha     c_OF(算)  c_OF(书)   末阶段(算)  末阶段(书)   c_P(算)   c_P(书)
   2   0.050    2.7965    2.7965     1.9774      1.9774     2.1783    2.1783
   3   0.050    3.4711    3.4711     2.0040      2.0040     2.2895    2.2895
   4   0.050    4.0486    4.0486     2.0243      2.0243     2.3613    2.3613
   5   0.050    4.5617    4.5617     2.0401      2.0401     2.4132    2.4132
   2   0.010    3.6481    3.6481     2.5796      2.5796     2.7718    2.7718
   3   0.010    4.4945    4.4945     2.5949      2.5949     2.8730    2.8730
   4   0.010    5.2182    5.2182     2.6091      2.6091     2.9387    2.9387
   5   0.010    5.8611    5.8611     2.6212      2.6212     2.9863    2.9863
   5   0.001    7.4076    7.4076     3.3128      3.3128     3.6570    3.6570
  10   0.050    6.5981    6.5981     2.0865      2.0865     2.5550    2.5550

  说明：c_OF、c_P 与书表在 4 位小数上一致；末阶段 = c_OF/sqrt(K)。
  OBF 的关键性质：S_k = sqrt(k) Z_k* 的边界 sqrt(k)*c_OF/sqrt(k) = c_OF，为常数。
  K=5, alpha=0.05：u_k = c_OF/sqrt(k) = 4.562, 3.226, 2.634, 2.281, 2.040
  S 尺度边界 sqrt(k)u_k = 4.562, 4.562, 4.562, 4.562, 4.562（常数 4.5617）

== 2. 表 2.2：alpha = 0.05、K = 2..5 的临界值与标称水平 ==
  OF 
   K=2  u = 2.797, 1.977   alpha_k = 0.0052, 0.0480
   K=3  u = 3.471, 2.454, 2.004   alpha_k = 0.0005, 0.0141, 0.0451
   K=4  u = 4.049, 2.863, 2.337, 2.024   alpha_k = 0.0001, 0.0042, 0.0194, 0.0429
   K=5  u = 4.562, 3.226, 2.634, 2.281, 2.040   alpha_k = 0.0000, 0.0013, 0.0084, 0.0226, 0.0413
  Pocock 
   K=2  u = 2.178, 2.178   alpha_k = 0.0294, 0.0294
   K=3  u = 2.289, 2.289, 2.289   alpha_k = 0.0221, 0.0221, 0.0221
   K=4  u = 2.361, 2.361, 2.361, 2.361   alpha_k = 0.0182, 0.0182, 0.0182, 0.0182
   K=5  u = 2.413, 2.413, 2.413, 2.413, 2.413   alpha_k = 0.0158, 0.0158, 0.0158, 0.0158, 0.0158

== 3. 表 2.3 与四阶段示例：alpha = 0.05, 1-beta = 0.80, delta = 0.50 ==
  固定样本 n_f = (1.96+0.842)^2/0.50^2 = 31.40（书中 31.4）

  OF：c = 4.0486，IF = 1.024（书 1.024），N = 32.14（书 32.2），n = 8.04
  ASN = 26.10（书 26.1），ASN/n_f = 0.831（书 0.831）
  各阶段停止概率：0.0043, 0.1913, 0.3565, 0.2479；到达末阶段 44.8%（末阶段拒绝 24.8%）
  样本量标准差：6.20（书 6.20）

  Pocock：c = 2.3613，IF = 1.202（书 1.202），N = 37.75（书 37.7），n = 9.44
  ASN = 25.28（书 25.3），ASN/n_f = 0.805（书 0.805）
  各阶段停止概率：0.2046, 0.2520, 0.2035, 0.1399；到达末阶段 34.0%（末阶段拒绝 14.0%）
  样本量标准差：10.79（书 10.75）

== 4. 表 2.3 部分格点复核（IF / ASN_H1/n_f）==
  K   alpha  power   设计      IF(算)   IF(书)   ASN/nf(算)  ASN/nf(书)
   4  0.050   0.80   OF      1.024    1.024    0.831       0.831
   4  0.050   0.90   OF      1.022    1.022    0.767       0.767
   2  0.050   0.80   P       1.110    1.110    0.853       0.853
   5  0.050   0.80   P       1.228    1.229    0.799       0.799
  10  0.050   0.80   P       1.300    1.301    0.795       0.795
   5  0.010   0.80   OF      1.015    1.015    0.847       0.847
  10  0.010   0.80   OF      1.024    1.024    0.819       0.819
   4  0.050   0.80   P       1.202    1.202    0.805       0.805
   5  0.050   0.90   P       1.206    1.207    0.685       0.685
  10  0.050   0.90   P       1.271    1.271    0.666       0.666

== 5. Wang–Tsiatis 族 ==
  K=5, alpha=0.05, Delta=0.25：c_WT = 3.1941（书 3.1941）
  临界值 u_k = 3.1941, 2.6859, 2.4270, 2.2586, 2.1360（书 3.1941, 2.6859, 2.4270, 2.2586, 2.1360）
  Delta=0 时 c_WT = 4.5617 = c_OF；Delta=0.5 时 c_WT = 2.4132 = c_P。

  K=4, alpha=.05, power=.80, delta=.30：Delta* = 0.367（书 0.367），c = 2.646（书 2.646）
  n_f = 87.2（书 87.2），N = 96.8（书 96.8），IF = 1.110（书 1.110），ASN = 69.1（书 69.1），ASN/n_f = 0.793（书 0.793）
  临界值：2.646, 2.413, 2.286, 2.200（书 2.646, 2.413, 2.286, 2.200）

== 6. 双侧 Pampallona–Tsiatis：K=4, alpha=0.05, power=0.80, delta=0.50 ==

  Delta=0.0：c0 = 1.9892，c1 = 3.9055（书 1.9892, 3.9055）
  N = 34.75（书 34.8），n = 8.69，IF = 1.107；alpha = 0.05000，power = 0.8000
  u0 = 0.000, 0.678, 1.404, 1.953
  u1 = 3.906, 2.762, 2.255, 1.953
  ASN/n_f：H0 0.722，中点 0.802，H1 0.802（书 0.722, 0.802, 0.802）
  末阶段双侧 p 值上限 2(1-Phi(1.953)) = 0.0508（书 0.0508）

  Delta=0.5：c0 = 1.2488，c1 = 2.2837（书 1.2488, 2.2837）
  N = 49.91（书 49.9），n = 12.48，IF = 1.590；alpha = 0.05000，power = 0.8000
  u0 = 0.517, 1.249, 1.810, 2.284
  u1 = 2.284, 2.284, 2.284, 2.284
  ASN/n_f：H0 0.695，中点 0.791，H1 0.753（书 0.695, 0.791, 0.753）

== 7. 单侧 Pampallona–Tsiatis：K=4, alpha=0.025, power=0.80, delta=0.50 ==

  Delta=0.0：c0 = 2.0191，c1 = 3.8989（书 2.0191, 3.8989）
  N = 35.02（书 35.0），n = 8.76，IF = 1.116；alpha = 0.02500，power = 0.8000
  u0 = -0.540, 0.665, 1.397, 1.949
  u1 = 3.899, 2.757, 2.251, 1.949
  ASN/n_f：H0 0.560，中点 0.765，H1 0.797（书 0.560, 0.765, 0.797）

  Delta=0.5：c0 = 1.2548，c1 = 2.2830（书 1.2548, 2.2830）
  N = 50.06（书 50.1），n = 12.52，IF = 1.595；alpha = 0.02500，power = 0.8000
  u0 = 0.514, 1.247, 1.809, 2.283
  u1 = 2.283, 2.283, 2.283, 2.283
  ASN/n_f：H0 0.548，中点 0.759，H1 0.750（书 0.548, 0.759, 0.750）

== 8. DeMets–Ware 非对称设计：K=4, alpha=0.025, uL=-0.5, OBF 边界 ==
  uL =   0.5：c = 3.8345（书 3.8345），u_k = 3.835, 2.711, 2.214, 1.917
        H0 下期望阶段数 = 1.64（书 1.64）
  uL =   0.0：c = 3.9763（书 3.9763），u_k = 3.976, 2.812, 2.296, 1.988
        H0 下期望阶段数 = 2.17（书 2.17）
  uL =  -0.5：c = 4.0283（书 4.0283），u_k = 4.028, 2.848, 2.326, 2.014
        H0 下期望阶段数 = 2.78（书 2.78）
  uL =  -Inf：c = 4.0486（书 4.0486），u_k = 4.049, 2.863, 2.337, 2.024
        H0 下期望阶段数 = 3.99（书 3.99）

  非约束性（non-binding）说明：拒绝边界固定为 c1 = 4.0486；
  无效边界 c0 由功效方程单独求解，I 类错误由拒绝边界保证 <= alpha。

== 9. 单侧非约束性 PT：K=4, alpha=0.025, power=0.80, delta=0.50, Delta=0 ==
  c0 = 2.0232（书 2.0232），c1 = 4.0486，N = 36.87（书未列 N；按 IF×n_f），IF = 1.174（书 1.174）
  u0 = -0.505, 0.716, 1.461, 2.024
  u1 = 4.049, 2.863, 2.337, 2.024
  ASN/n_f：H0 0.580，中点 0.804，H1 0.847（书 0.580, 0.804, 0.847）
  对照 binding：c0 = 2.0191，IF = 1.116（书 1.116），ASN/n_f：0.560, 0.765, 0.797（书 0.560, 0.765, 0.797）

== 10. 双侧 alpha 与单侧 2*alpha 的数值一致性 ==
  K   alpha   OF 双侧 c   单侧 c(2alpha)   差
   2  0.05    2.79651      2.79651       -0.00000
   4  0.05    4.04859      4.04859       -0.00000
   5  0.05    4.56174      4.56174       -0.00000
  10  0.05    6.59810      6.59810       -0.00000
  结论：差异远小于 0.00005，与书中（Proschan 1999; Wassmer 1999c）一致。

== 11. 小结 ==
  * c_OF、c_P 由 801/401 点 Simpson 递归积分复算，与表 2.1/2.2 在 4 位小数上一致；
  * 四阶段示例：OF 的 IF=1.024、ASN=26.1；Pocock 的 IF=1.202、ASN=25.3；
  * WT 族在 Delta=0/0.5 分别退化为 OBF/Pocock；最优 Delta* 在 K=4、80% 时约 0.367；
  * PT 设计通过接受边界同时控制 I/II 类错误，代价是最大样本量；
  * 非约束性无效边界不进入 I 类错误计算，但功效计算仍假定依从停止规则；
  * 单侧 2*alpha 与双侧 alpha 的临界值差异 < 5e-5，但正式设计仍应分单双侧计算。

完成。
```

**读输出时注意四处**：

- 第 1 节的 $K=5$、$\alpha=0.05$ 中，`c_OF/sqrt(k)` 给出 4.562、3.226、2.634、2.281、2.040；第 2 节的 $\alpha_k$ 是「假如只在这一阶段做一次固定样本检验」的标称水平，不是「这一阶段消耗的 $\alpha$」。
- 第 3 节 OF 的到达末阶段概率 44.8% 与末阶段拒绝概率 24.8% 是两个不同的数：前者是「前三个阶段都没越界」，后者是「前三个阶段都没越界且末阶段越界」。ASN 按停止概率加权，最后一档要用「到达最大样本量」的概率。
- 第 6 节的末阶段双侧 $p$ 上限 0.0508 来自 $2(1-\Phi(1.953))$；这就是 2.2.2 节提醒的「末阶段 $p$ 略大于 0.05 仍可拒绝」。
- 第 10 节的差都打印成 `-0.00000`，实际在 $10^{-6}$ 量级；单侧 $\alpha=0.025$ 与双侧 $\alpha=0.05$ 的近似不是恒等式，正式计算仍应按声明的单双侧做。

## 练习（8–10 题，答案折叠）

<div class="exercise">
<div class="ex-num">练习 2.1</div>
<p>四阶段、双侧 $\alpha=0.05$ 的 Pocock 设计，$u'=2.3613$。如果改用 OF 设计，第一阶段临界值是多少？两者在第一阶段的双侧 $p$ 值相差多少个数量级？</p>
<details><summary>展开答案</summary>
<div><p>OF 第一阶段 $u_1=4.0486$。Pocock 的双侧 $p=2(1-\Phi(2.3613))=0.0182$；OF 的 $p=2(1-\Phi(4.0486))\approx5.1\times10^{-5}$。相差约 2.5 个数量级。Pocock 在第一次期中分析就有约 1.8% 的机会拒绝，OF 几乎不可能；这是「早期愿意停」与「早期极严」两种设计哲学的直接体现。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 2.2</div>
<p>为什么 OF 的 $S_k=\sqrt{k}Z_k^*$ 边界是常数，而 Pocock 的不是？用 $Z$ 边界与 $S$ 边界的换算说明。</p>
<details><summary>展开答案</summary>
<div><p>$S_k=\sqrt{k}Z_k^*$，所以 $Z$ 边界 $u_k$ 对应 $S$ 边界 $\sqrt{k}u_k$。OF 的 $u_k=c_{OF}/\sqrt{k}$ 代入得 $\sqrt{k}\cdot c_{OF}/\sqrt{k}=c_{OF}$，与 $k$ 无关；Pocock 的 $u_k=c_P$ 代入得 $c_P\sqrt{k}$，随 $k$ 变宽。常数 $S$ 边界等价于「累积对数似然比超过一个常数」，这就是 OF 被称为「重复似然比检验」的原因。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 2.3</div>
<p>$K=4$、$\alpha=0.05$、80%、$\delta=0.5$。OF 的 $N=32.2$、ASN $=26.1$；Pocock 的 $N=37.7$、ASN $=25.3$。Pocock 的最大样本量多 17%，ASN 只少 3%。为什么仍有试验选 Pocock？</p>
<details><summary>展开答案</summary>
<div><p>因为 Pocock 的「早停收益」集中在 $H_1$ 附近，且各阶段停止概率更均匀（20.5%、25.2%、20.3%、14.0% 对 OF 的 0.4%、19.1%、35.7%、24.8%）。如果真实效应比假定的大，Pocock 在第一、二阶段就停的比例远高于 OF，实际 ASN 会比表上的 25.3 更低；OF 的收益几乎全压在第三、四阶段。另外 Pocock 的规则更简单（所有阶段同一个临界值），沟通成本低。代价是最大样本量与样本量波动（SD 10.8 对 6.2）。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 2.4</div>
<p>验证 Wang–Tsiatis 族在 $\Delta=0$ 与 $\Delta=0.5$ 的退化。$K=4$、$\alpha=0.05$ 时 $c_{WT}(4,0.05,0)=4.0486$、$c_{WT}(4,0.05,0.5)=2.3613$，与表 2.1 的哪个数对应？</p>
<details><summary>展开答案</summary>
<div><p>$c_{WT}(4,0.05,0)=4.0486=c_{OF}(4,0.05)$，$\Delta=0$ 时 $k^{\Delta-1/2}=k^{-1/2}$，正是 OF；$c_{WT}(4,0.05,0.5)=2.3613=c_P(4,0.05)$，$\Delta=0.5$ 时 $k^{0}=1$，正是 Pocock。所以 WT 族不是「第三种设计」，而是把 OF 与 Pocock 连成一条以 $\Delta$ 为参数的连续谱。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 2.5</div>
<p>Haybittle–Peto 规则前三个阶段用 3、末阶段用调整值。$K=4$、$\alpha=0.05$ 时末阶段为什么是 1.9828 而不是 1.96？</p>
<details><summary>展开答案</summary>
<div><p>因为「前三次都用 3」已经消耗了约 0.003 的 $\alpha$，留给末阶段的只有约 0.047，比 0.05 略小。末阶段的名义水平要相应收紧，临界值就从 1.96 升到 1.9828（双侧名义水平约 0.0474）。用递归积分把「前三次 3、末次 $u_K$」的总拒绝概率调到恰好 0.05，就得到这个值。若末阶段仍用 1.96，整体水平会略高于 0.05。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 2.6</div>
<p>Pampallona–Tsiatis 双侧 $\Delta=0$ 的末阶段临界值是 1.953，低于 1.96。请用「路径」解释为什么这不是错误。</p>
<details><summary>展开答案</summary>
<div><p>末阶段能走到 $Z_4^*=1.955$，说明前三个阶段都没有越过下边界 $u_k^0$（第一阶段的 $u_1^0=0$，即 $Z_1^*\le0$ 就已经接受 $H_0$）。这条路径的联合概率比「单看末阶段」小得多；把「走到末阶段」的概率乘进去，整体拒绝概率仍是 0.05。换句话说，下边界挡掉了一部分本可在末阶段拒绝的路径，上边界因此可以放松到 1.953。代价是末阶段 $p$ 上限变成 0.0508，解释起来反直觉。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 2.7</div>
<p>PT 双侧 $\Delta=0.5$ 的上边界是常数 2.284，最大样本量 49.9；$\Delta=0$ 的上边界递减，最大样本量 34.8。如果试验的招募上限是 40 人，哪个设计可行？</p>
<details><summary>展开答案</summary>
<div><p>只有 $\Delta=0$ 可行（34.8 < 40）；$\Delta=0.5$ 需要 49.9，超出上限 25%。$\Delta=0.5$ 的 $H_1$ 下 ASN 更低（23.6 对 25.2），但那是「如果做得完」的前提下才有的收益。设计选择必须先过可行性约束，再比效率。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 2.8</div>
<p>DeMets–Ware 的 $u^L$ 从 $-\infty$ 变到 0.5 时，末阶段临界值从 2.024 降到 1.917，但 $H_0$ 下期望阶段数从 3.99 降到 1.64。为什么临界值对 $u^L$ 不敏感、期望阶段数却敏感？</p>
<details><summary>展开答案</summary>
<div><p>因为 $H_0$ 下 $Z_k^*$ 的分布以 0 为中心，$u^L=0.5$ 时约 69% 的路径在第一阶段就低于下界、停止（只有约 31% 继续）；这些路径原本会继续并可能在后期拒绝，现在被提前截断。为保持总拒绝概率 0.05，上边界只需略微放松（2.024→1.917）。$u^L$ 移动的是「多少路径被提前停掉」，不是「拒绝门槛本身」，所以期望阶段数变化大、临界值变化小。这也是无效性停止的主要价值：省样本，而不是省 $\alpha$。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 2.9</div>
<p>单侧非约束性 PT 的 IF 是 1.174，约束性是 1.116。多出的 5% 样本量买到了什么？如果没有买到「更小的 I 类错误」，那买的是什么？</p>
<details><summary>展开答案</summary>
<div><p>买到的是「就算不遵守无效规则，I 类错误仍 ≤0.025」这一点。约束性设计的 1.116 依赖「越过 $u^L$ 必须停」；如果 DMC 在越过 $u^L$ 后继续，实际 I 类错误会超过 0.025。非约束性把拒绝边界固定在无无效性设计的 4.0486，无论是否遵守规则，水平都守住；代价是拒绝边界更严、功效计算需要更大的 $N$（$c^0$ 本身不影响 I 类错误，只影响功效与 ASN）。买的是操作灵活性与监管稳健性，不是统计效率。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 2.10</div>
<p>为什么「双侧设计 = 两个带约束性无效边界的单侧设计」？如果下尾越界，双侧设计拒绝的是什么？</p>
<details><summary>展开答案</summary>
<div><p>双侧设计的拒绝域是 $|Z_k^*|\ge u_k$，即上尾或下尾越界都拒绝 $H_0:\mu=\mu_0$。把它拆成两个单侧检验：上侧检验 $H_0:\mu\le\mu_0$ vs $H_1:\mu>\mu_0$，下侧检验 $H_0:\mu\ge\mu_0$ vs $H_1:\mu<\mu_0$，各分 $\alpha/2$。在单侧框架里，「下尾越界」意味着「效应显著为负」，对该单侧检验是拒绝；但在双侧框架里它同样是对 $\mu=\mu_0$ 的拒绝，只是方向相反。等价关系成立的关键是：一个方向的越界会终止试验，另一个方向的检验不再有机会消耗 $\alpha$——这正是「约束性无效边界」的含义。解释结果时必须说清方向，不能只说「拒绝 $H_0$」。</p></div>
</details>
</div>

## 英汉术语

| English | 中文 | 一句话解释 |
|---|---|---|
| Pocock design | Pocock 设计 | 所有阶段用同一临界值的成组序贯设计 |
| O'Brien–Fleming design | O'Brien–Fleming 设计 | 临界值按 $1/\sqrt{k}$ 递减的设计 |
| constant boundary | 常数边界 | 各阶段临界值相同的边界 |
| critical value | 临界值 | 拒绝 $H_0$ 所需的统计量门槛 |
| nominal significance level | 标称显著性水平 | 单次分析表面使用的水平 $\alpha_k$ |
| overall significance level | 整体显著性水平 | 整个序贯程序控制的 I 类错误 $\alpha$ |
| inflation factor (IF) | 膨胀因子 | 最大样本量与固定样本量之比 $N/n_\mathrm f$ |
| maximum sample size | 最大样本量 | $N=Kn$ |
| average sample size (ASN) | 平均样本量 | 停止规则下样本量的期望 |
| stage-wise stopping probability | 阶段停止概率 | 恰在第 $k$ 阶段停止的概率 |
| Wang–Tsiatis power family | Wang–Tsiatis 幂函数族 | 用 $\Delta$ 连接 OF 与 Pocock 的边界族 |
| shape parameter | 形状参数 | WT 族中的 $\Delta$，控制边界的弯曲程度 |
| optimum shape parameter | 最优形状参数 | 使 $H_1$ 下 ASN 最小的 $\Delta^*$ |
| Haybittle–Peto rule | Haybittle–Peto 规则 | 前 $K-1$ 次用 3、末次用调整临界值的简单规则 |
| mixed strategy | 混合策略 | Köpcke 提出的 OF 与 Pocock 折中方案 |
| Pampallona–Tsiatis design | Pampallona–Tsiatis 设计 | 同时设上下边界、控制两类错误的对称设计 |
| lower acceptance boundary | 下接受边界 | 越过即接受 $H_0$ 的边界 $u_k^0$ |
| upper rejection boundary | 上拒绝边界 | 越过即拒绝 $H_0$ 的边界 $u_k^1$ |
| continuation region | 继续域 | 两条边界之间的取值集合 |
| binding futility boundary | 约束性无效边界 | 必须遵守、否则 I 类错误失控 |
| non-binding futility boundary | 非约束性无效边界 | 建议性，不遵守也不破坏水平 |
| DeMets–Ware design | DeMets–Ware 设计 | 非对称设计，下界为常数 $u^L$ |
| constant futility bound | 常数无效下界 | $u^L$ 不随阶段变化 |
| one-sided design | 单侧设计 | 只有一个上尾拒绝域 |
| two-sided design | 双侧设计 | 上下两个尾都可拒绝 |
| drift parameter | 漂移参数 | $H_1$ 下 $Z_k^*$ 的均值 $\vartheta_k$ |
| equally sized stages | 等规模阶段 | 各阶段样本量相同 |
| early stopping | 提前停止 | 在最终分析前因有效或无效终止试验 |
| alpha spending | $\alpha$ 消耗 | 按信息时间分配整体 $\alpha$（第 3 章） |
| conditional power | 条件功效 | 给定当前数据、假定未来效应时最终拒绝的概率（第 7 章） |
| statistical efficiency | 统计效率 | 同等效能下所需样本量或 ASN 的相对大小 |
| regulatory acceptance | 监管接受度 | 设计能否被监管机构认可用于确证性试验 |

## 易错点

1. **把 Pocock 的 $u'$ 当成 1.96。** $K=5$ 时它是 2.413，末阶段仍按 2.413 判断；「末阶段 $p<0.05$ 却不显著」在 Pocock 下很常见。
2. **以为 OF 的常数 $c_{OF}$ 就是末阶段临界值。** $c_{OF}$ 是 $S$ 尺度的常数；末阶段 $Z$ 临界值是 $c_{OF}/\sqrt{K}$。
3. **把表 2.2 的 $\alpha_k$ 当成「第 $k$ 阶段消耗的 $\alpha$」。** 它是「单看这一阶段会用多大水平」；真实消耗依赖继续概率，见第 3 章。
4. **用 IF 判断「序贯设计更差」。** IF 大只说明最大样本量大；比较要在「同等效能」下看 ASN、最大样本量与停止概率分布。
5. **以为 PT 的末阶段 1.953 是计算错误。** 它是接受边界参与计算的结果；末阶段 $p$ 上限 0.0508 是设计的一部分。
6. **把 PT 的 $u_k^0=0$ 当成「第一阶段不能接受 $H_0$」的笔误。** 早期信息不足，不能「证明无效」，$u_1^0=0$ 是刻意的。
7. **把非约束性无效边界当成「不控制 I 类错误」。** 它不控制的是 II 类错误（若该停不停，功效可能低于计划）；I 类错误由拒绝边界保证。
8. **以为约束性无效边界总是更好。** 它的效率优势以「必须停」为条件；不停就失去水平保证，FDA 可能因此否定疗效证据。
9. **拿双侧表直接做单侧设计。** 数值巧合在 $5\times10^{-5}$ 内，但定义、自由度与解释不同；应分别计算并写明。
10. **把 DeMets–Ware 的 $u^L$ 取得很正。** 正 $u^L$ 会在 $H_1$ 下也触发无效停止，造成功效损失；书中不建议。
11. **以为 WT 的 $\Delta^*$ 与 $\delta$ 无关。** $\Delta^*$ 只在「$\delta$ 既是 MCD 又是真实效应」时最优；样本量按 MCD 算而真实效应更大时，最优性不成立。
12. **把 Haybittle–Peto 的 3 当成精确 $\alpha$ 的规则。** 不调整 $u_K$ 时实际水平略超 $\alpha$；调整后的 $u_K$ 才是精确的。
13. **忘记 $K=1$ 的锚点。** 表 2.1/2.3 的 $K=1$ 行是固定样本设计；不先看这一行，容易把「调整」误读为「设计本身的性质」。
14. **用 rpact 的 `Stage levels` 直接对表 2.2。** 它是单侧水平，恰是双侧 $\alpha_k$ 的一半；对照时要乘 2。
15. **把「最大样本量更大」与「平均样本量更小」混为一谈。** 预算按最大样本量准备，期望成本按 ASN 估计；两者回答不同问题。

## 原书问题记录（第 2 章）

1. **本章 15 张表全部是 ExternalTable。** EPUB 中 `Table_01_0002_0001.xhtml`–`Table_01_0002_0016.xhtml` 与正文分离，正文只有 `<a href>` 链接与表题。按章正文读会看不到任何数值；教程的复算脚本按书中给出的公式重算，不依赖表文件。
2. **ExternalTable 的文件编号与表号不对应。** 表 2.1 链到 `Table_01_0002_0001.xhtml`，但表 2.4 等也落在同一批 `Table_01_0002_*` 文件里，编号顺序与表号不完全一致；引用时以 `CaptionNumber` 为准，不要按文件名猜表号。
3. **29 个 `<figure>` 只有 7 个带 `CaptionNumber`（Fig. 2.1–2.7）。** 其余 22 个（`Figa`–`Figv`）没有图题，alt 多为「chemical structure」「electrical circuit」「flow chart」「protein synthesis」等与成组序贯无关的自动描述；不能靠 alt 判断图意。教程不复制原图，只按图题重绘 3 张；引用「原书图 X.Y」时只引用有编号的 7 张。
4. **`chapter11.html` 是中英逐段对照，正文长度约为单语的 1.6 倍。** 142 个英文段落每个后面都紧跟对应的中文段落（抽检 Haybittle 段：英文第 166 段、中文第 167 段）；按段抽取时若不按语言去重，同一句话会被算两遍，字数、术语频次与 grep 结果都会翻倍。教程引用时以英文段核对、中文段对照，不把英文段当成「漏译」。
5. **译本的表只有 16 个 `<table>`，且无 `CaptionNumber`。** 表题在译本中被压成普通段落；「表 2.7」等编号只在正文叙述里出现。教程的表格按书中的表号与列名重建，不保证与译本的行列完全一致。
6. **图 2.5 与 2.7 各含上下两幅子图（$\Delta=0$ 与 $\Delta=0.5$）。** EPUB 把它们放在同一个 `<figure>` 里，图题用 (upper graph)/(lower graph) 说明；抽取时容易只取到上半幅。教程图 2.3 用一个下拉选择器覆盖这两种情形，不复制子图。
7. **Haybittle–Peto 的 1.990 与「$u_K=1.960$」在书中并列出现。** 1.960 是未调整值，1.990 是调整后值；两处都不能省。教程在 2.1.5 与练习 2.5 中分别标明。
8. **Pocock 的样本量标准差 10.75 与其公式不完全自洽。** 书中给出的式子是 $\bigl(0.205(9.4-25.3)^2+\cdots+0.340(37.7-25.3)^2\bigr)^{1/2}$，按这四个数算是 10.79，不是 10.75；差 0.04 来自中间量的取整路径。教程保留书中的 10.75，同时在 2.1.3 节与脚本输出中给出 10.79，不强行统一。
9. **本章没有随书代码或数据。** 原书用 rpact 与递归积分描述计算，但 EPUB 不含 `.R` 文件或数据表；`code/chapter-02.R` 是教程手写的教学实现，不是原书代码。

## 复习清单

- [ ] 能写出 Pocock 与 OF 的继续域与临界值公式 (2.1)、(2.2)。
- [ ] 能说出 $c_{OF}$ 在 $S$ 尺度上是常数，并解释它与似然比检验的关系。
- [ ] 能查表 2.1，说出 $K=5$、$\alpha=0.05$ 时 OF 与 Pocock 的常数与末阶段临界值。
- [ ] 能区分整体 $\alpha$ 与各阶段标称 $\alpha_k$，并解释 $\alpha_k$ 不是「消耗的 $\alpha$」。
- [ ] 能由 $n_\mathrm f$ 算出 $N$、$n$、IF 与 ASN。
- [ ] 能复算四阶段 $\delta=0.5$ 的 OF：$N=32.2$、ASN $=26.1$、SD $=6.20$。
- [ ] 能复算四阶段 Pocock：$N=37.7$、ASN $=25.3$、SD $=10.8$。
- [ ] 能用停止概率解释「Pocock 最大样本量更大、ASN 更小」。
- [ ] 能说出 $K$ 的经验取值 2–5，以及理由。
- [ ] 能写出 WT 边界 (2.7)，说明 $\Delta=0$、$0.5$ 的退化。
- [ ] 能复算 WT $\Delta=0.25$、$K=5$ 的临界值序列。
- [ ] 能解释 $\Delta^*$ 的含义与它对 $\delta$ 的依赖。
- [ ] 能说出 Haybittle–Peto 的规则、优点与缺点。
- [ ] 能写出 PT 的上下边界 (2.11)–(2.14)，并解释 $u_K^0=u_K^1$。
- [ ] 能复算 PT 双侧 $\Delta=0$ 的 $c^0,c^1$、$N$、ASN 比值与末阶段 $p$ 上限。
- [ ] 能解释 PT 末阶段 1.953 为什么低于 1.96。
- [ ] 能对比 PT $\Delta=0$ 与 $\Delta=0.5$ 的权衡。
- [ ] 能说出单侧 $\alpha=0.025$ 与双侧 $\alpha=0.05$ 的数值巧合及其边界。
- [ ] 能写出 DeMets–Ware 的继续域，解释 $u^L$ 对临界值与期望阶段数的不对称影响。
- [ ] 能区分约束性与非约束性无效边界，说出各自控制与不控制什么。
- [ ] 能复述 FDA (2019) 对非约束性无效规则的态度。
- [ ] 能解释「双侧 = 两个带约束性无效边界的单侧」。
- [ ] 能说出至少三条本章的易错点，并举例说明后果。
- [ ] 能说出至少两条原书问题记录，并说明教程怎样处理。
- [ ] 能不看笔记，把四阶段 OF 从 $n_\mathrm f$ 写到 ASN 与 SD。

## 下一讲预告

第 2 章的所有公式都假定**各阶段样本量相同**。真实试验很少这么整齐：招募有快有慢，事件驱动试验的信息时间由事件数决定，期中分析常按日历时间而不是按等人数安排。第 3 章先量化「把等规模边界直接用到不等规模阶段」的后果——I 类错误会偏保守还是偏松、偏多少；再给出两条出路：**预先固定样本量**的设计，以及 **$\alpha$ 消耗函数**（Lan–DeMets）——后者把「什么时候花多少 $\alpha$」与「实际信息时间」解耦，是后续所有自适应设计的基础。第 3 章还会引入 $\beta$ 消耗函数与延迟应答设计。

## 自检

<div class="check">
<div class="check-q"><span class="label">自检 1</span>四阶段、双侧 $\alpha=0.05$。如果把 Pocock 的 2.3613 直接用到 OF 的继续域（即四阶段都用 2.3613），整体 I 类错误是多少？会比 0.05 大还是小？</div>
<div class="check-a"><details><summary>展开答案</summary>
<div><p>恰好 0.05——因为 2.3613 本来就是 Pocock 常数，四阶段都用它就是 Pocock 设计。这个问题问反了。真正容易错的是：把 2.3613 用到**两阶段**设计上，水平会低于 0.05（Pocock 的 $K=2$ 常数是 2.1783）；把 2.1783 用到四阶段上，水平会高于 0.05。常数与 $K$ 绑定，不能跨 $K$ 复用。</p></div>
</details></div>
</div>

<div class="check">
<div class="check-q"><span class="label">自检 2</span>OF 的 $K=5$ 常数是 4.5617，末阶段临界值 2.0401；Pocock 的常数是 2.4132。为什么 OF 的常数几乎是 Pocock 的两倍，末阶段却只差 0.37？</div>
<div class="check-a"><details><summary>展开答案</summary>
<div><p>因为 OF 的常数作用在 $S=\sqrt{k}Z$ 尺度，Pocock 的常数直接作用在 $Z$ 尺度。$K=5$ 时末阶段 $\sqrt5\approx2.236$，$4.5617/2.236=2.040$，正好落回 $Z$ 尺度。两者末阶段接近，说明「最后一看」的门槛不会因设计族差太多；差别集中在前几个阶段：OF 第一阶段 4.562，Pocock 2.413。比较常数前必须先确认尺度。</p></div>
</details></div>
</div>

<div class="check">
<div class="check-q"><span class="label">自检 3</span>某方案写「单侧 $\alpha=0.025$，四阶段 OF，用双侧 $\alpha=0.05$ 的表」。这句话有哪几处需要改？</div>
<div class="check-a"><details><summary>展开答案</summary>
<div><p>至少三处：① 应写明「单侧」的拒绝域只有上尾，不是双侧表的上下两尾；② 数值上可以借用双侧表，但必须说明这是近似（差 $<5\times10^{-5}$），并给出单侧计算的复核；③ 方案里的「$\alpha=0.025$」与表里的「$\alpha=0.05$」是两个不同的量，不能在文档中混写；④ 如果同时有无效边界，还要说明是 binding 还是 non-binding，因为两者改变的是功效与样本量，不是 $\alpha$；⑤ 末阶段临界值应按单侧口径报告（本例 2.024），不能直接写成 1.96——它对应单侧 $p\approx0.0215$ 的末阶段名义水平，而整体单侧 $\alpha$ 仍是 0.025。</p></div>
</details></div>
</div>
