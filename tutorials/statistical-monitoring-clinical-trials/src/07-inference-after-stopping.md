# 第 7 章　成组序贯试验后的推断

<div class="meta">
<p><strong>原书</strong>：第 7 章，印刷页 113–136（PDF 126–149），24 页。</p>
<p><strong>定位</strong>：第 6 章末尾，BHAT 在信息分数 $t=.80$、$Z=2.82$ 时提前停止。若把它当作固定样本试验，单侧 p 值是 $1-\Phi(2.82)=.0024$；但这个数忽略了“我们是在多次查看后、因为边界被越过才停止”这一事实。本章处理停止后的推断：p 值、置信区间与效应估计分别应该怎么算，为什么它们不唯一，以及为什么分阶段排序（stagewise ordering）是作者推荐的默认选择。</p>
<p><strong>读法</strong>：7.1 是理论地基——似然、充分性与完全性；7.2 是全章核心——四种 p 值排序；7.3 用四条性质筛选排序；7.4 把排序变成置信区间；7.5 讨论点估计与偏倚校正；7.7 是 MLE 向上偏的证明。时间有限时，先读 7.2.2、7.3 与 7.4，再回头补 7.1 的完全性反例。</p>
</div>

本讲区分三类内容：<strong>作者观点</strong>（序贯情形下不存在唯一的 p 值，设计阶段就应预先指定算法；分阶段排序是首选；MLE 在提前停止时向上偏；不存在最小方差无偏估计）、<strong>领域共识</strong>（Liu–Hall 的不完全性结果、Whitehead 的偏倚校正、Kim 的中位数无偏估计、Rosner–Tsiatis 的置信区间反例）、<strong>教学补充</strong>（本教程的 R 复算、交互图、例 7.2 中“书中 .018 是 z 分数排序而非分阶段排序”的辨析、表 7.2 的未舍入数值、BHAT 与本章的连接）。书中把 $\tau$ 同时用作停止时的信息分数与求和指标；本讲在需要区分时写作 $\tau$ 与 $i$。

## 学习目标

读完这一讲，你应该能够：

1. 写出停止在第三次查看时的似然与似然比 (7.1)，并说明 $(\tau,B(\tau))$ 或 $(\tau,Z(\tau))$ 为什么是充分统计量。
2. 解释完全性的定义，并复述两查看情形下“非平凡零均值函数”的构造，说明 $(\tau,B(\tau))$ 为什么不是完全的。
3. 说出序贯 p 值不唯一的原因，定义 B 值排序、z 分数排序、MLE 排序与分阶段排序。
4. 复算例 7.1：naive p 约 .002，B 值排序 .010，z 分数排序 .003，MLE 排序 .002，分阶段排序 .002。
5. 复算例 7.2：$Z(1)=2.30$ 时 z 分数排序 p 为 .018；并说明同一数据的分阶段 p 是 .0218，二者为什么不同。
6. 说出 p 值的四条理想性质，并解释为什么只有分阶段排序同时具备后三条。
7. 用检验反演构造置信区间，复算例 7.6 与例 7.7 的 $\theta$ 区间与自然参数区间。
8. 解释例 7.8 中置信区间为什么可能排除 MLE，并推导上限 $5.855$。
9. 说明 MLE 向上偏的机制，复述 Whitehead 迭代、Kim 中位数无偏估计与 Emerson–Fleming 截断自适应估计。
10. 用 R 复算本章主要数值，并能判断什么情况下 naive p 与校正 p 差别大、什么情况下差别小。

## 先修检查

- <strong>布朗运动与信息分数</strong>：$B(t)\sim N(\theta t,t)$，独立增量，$Z(t)=B(t)/\sqrt t$，$\operatorname{cov}\{B(s),B(t)\}=s$。第 2 章。
- <strong>成组序贯边界</strong>：给定信息分数 $(t_1,\ldots,t_k)$ 与边界 $(c_1,\ldots,c_k)$，如何用多元正态计算累积越界概率。第 4–5 章。
- <strong>充分统计量</strong>：因子化定理；$(\tau,B(\tau))$ 的含义。第 2 章 2.5 节。
- <strong>完全性</strong>：不存在非平凡零均值无偏函数的定义；固定样本 $N(\theta,1)$ 为什么是完全的。第 2 章 2.5.2 节。
- <strong>置信区间与检验反演</strong>：固定样本下由 $P_{\theta_L}(Z\ge z_{\mathrm{obs}})=\alpha/2$ 解出下限。基础数理统计。
- <strong>R 与 mvtnorm</strong>：用 `pmvnorm` 计算多元正态的矩形概率；用 `uniroot` 解方程。

---

## 7.1 似然、充分性与完全性

### 从一项Meta分析说起

本章开篇引用 Montori 等（2005）对 1990–2004 年间因获益而提前停止的 143 项随机试验的综述：其中 129 项没有对治疗效应估计做期中监测与截断的调整。作者们的结论是，这些试验中有许多报告了“不合情理的大”治疗效应，并建议临床医生以怀疑的眼光看待这类结果（印刷页 113）。这句话点出了本章的实践动机：<strong>提前停止不仅改变 p 值，也改变效应估计</strong>；如果不调整，文献里的效应量会系统性地偏大。

在固定样本试验中，检验统计量、$\alpha$ 水平、p 值与效应估计出自同一套理论，彼此自洽。成组序贯试验把这套关系切断了：同一个 $Z=2.82$，在固定样本设计里对应一个 p 值，在六次查看的成组序贯设计里对应另一个 p 值；同一个数据，按不同的“极端性”排序，也会给出不同的 p 值。作者在 DSMB 会议上听过两种典型说法：

- “p 值就是把这项研究当作固定样本量研究时本来会算出的那个值。”（例如 Dupont，1983）
- “不，这不一样。我们必须考虑这是一项序贯试验。我不知道 p 值是多少，但它不是它看上去的那个值。”

第二种说法让临床医生委员很不安，因为它没有给出可操作的答案。作者的回答是：<strong>序贯情形下不存在唯一的 p 值；必须先决定用哪些准则定义它</strong>。因此，他们建议在序贯或成组序贯临床试验中——尤其是以监管注册为目标的 III 期试验——设计者不仅要选定边界，还要选定打算用来计算 p 值的算法（印刷页 114）。

<div class="box key">
<div class="box-title">本章的一句话</div>
<p>停止后的推断不是“把固定样本公式再算一遍”，而是“先选一个把 $(\tau,Z(\tau))$ 排序的规则，再用这个规则统一地定义 p 值、置信区间与估计”。排序规则不同，答案就不同；分阶段排序是作者认为最值得作为默认的规则。</p>
</div>

### 数据、似然与充分统计量

设试验按信息分数 $(t_1,\ldots,t_k)$ 安排查看，实际在 $\tau=t_j$ 时停止。我们观察到

$$
(\tau,Z(t_1),\ldots,Z(\tau)).
$$

等价地，用 B 值的增量表示：

$$
(\tau,B(t_1),B(t_2)-B(t_1),\ldots,B(\tau)-B(t_{j-1})).
$$

在布朗运动框架下，第 $i$ 个增量服从

$$
B(t_i)-B(t_{i-1})\sim N\!\left(\theta(t_i-t_{i-1}),\,t_i-t_{i-1}\right),
$$

且各增量独立。因此，观察到 $(\tau=t_j,B(t_1)=b_1,\ldots,B(t_j)=b_j)$ 的似然为

$$
L(\theta)=\left[\prod_{i=1}^{j}\{2\pi(t_i-t_{i-1})\}^{-1/2}\right]
\exp\left[-\sum_{i=1}^{j}
\frac{\{b_i-b_{i-1}-\theta(t_i-t_{i-1})\}^2}{2(t_i-t_{i-1})}\right],
\tag{7.1a}
$$

其中 $t_0=b_0=0$。把 $L(\theta)$ 除以 $L(0)$，常数因子消去，再用 $x^2-y^2=(x-y)(x+y)$：

$$
\begin{aligned}
\frac{L(\theta)}{L(0)}
&=\exp\left[\sum_{i=1}^{j}
\frac{(b_i-b_{i-1})^2-\{b_i-b_{i-1}-\theta(t_i-t_{i-1})\}^2}
{2(t_i-t_{i-1})}\right]\\
&=\exp\left\{\theta\sum_{i=1}^{j}(b_i-b_{i-1})
-\frac{\theta^2}{2}\sum_{i=1}^{j}(t_i-t_{i-1})\right\}\\
&=\exp\left\{\theta B(\tau)-\frac{\theta^2}{2}\tau\right\}.
\end{aligned}
\tag{7.1}
$$

最后一步用了 telescoping：$\sum(b_i-b_{i-1})=b_j=B(\tau)$，$\sum(t_i-t_{i-1})=t_j=\tau$。

由因子化定理，$(\tau,B(\tau))$——等价地 $(\tau,Z(\tau))$——是充分统计量。也就是说，一旦知道停止时的信息分数与停止时的 B 值，<strong>此前各次查看的具体 z 分数不再提供关于 $\theta$ 的额外信息</strong>。这一点在后面反复出现：例 7.6 的最终分析只用 $(\tau=1,Z(1)=0.405)$，期中 z 分数不再重要。

对 (7.1) 取对数、对 $\theta$ 求导并令其为零：

$$
\frac{\partial}{\partial\theta}\left\{\theta B(\tau)-\frac{\theta^2}{2}\tau\right\}
=B(\tau)-\theta\tau=0,
$$

得到 MLE

$$
\hat{\theta}=\frac{B(\tau)}{\tau}=\frac{Z(\tau)}{\sqrt{\tau}}.
\tag{7.2}
$$

这就是 Chang（1989）的估计量。注意它不是固定样本的 $\hat{\theta}=Z(1)$；它把停止时的 B 值除以实际信息分数，因而在提前停止时会放大。

### 完全性：为什么充分统计量还不够

完全性是推断中另一个重要概念。随机向量 $X$ 的分布族 $F(X,\theta)$ 称为<strong>完全的</strong>，如果不存在非平凡的无偏估计量来估计 0：也就是说，若对所有 $\theta$ 都有 $E_\theta\{h(X)\}=0$，则 $h(X)\equiv0$（严格地说，除一个与 $\theta$ 无关的零概率集合外处处为 0）。

完全性保证基于充分统计量的无偏估计至多只有一个。若 $h_1(X)$ 与 $h_2(X)$ 都对 $\theta$ 无偏，则 $h_1-h_2$ 是 0 的无偏估计；完全性迫使 $h_1-h_2\equiv0$。在固定样本情形，$Z\sim N(\theta,1)$ 是完全的，所以 $Z$ 的函数中对 $\theta$ 无偏的只有 $Z$ 本身。

在成组序贯情形，$(\tau,B(\tau))$ <strong>不是完全的</strong>。为看清这一点，考虑两次查看，$t=t_1$ 与 $t=1$。定义 $f_\theta(t,b)$ 为 $(\tau,B(\tau))$ 的密度：$\Pr(\tau=t,B(\tau)\in A\mid\theta)=\int_A f_\theta(t,b)\,db$。由 (7.1)，

$$
f_\theta(t_j,b_j)
=\exp\left\{\theta b_j-\frac{\theta^2}{2}t_j\right\}f_0(t_j,b_j).
\tag{7.3}
$$

这个关系是关键：任意 $\theta$ 下的密度与 $\theta=0$ 下的密度只差一个指数因子，而该因子只依赖 $(t_j,b_j)$。

现在构造一个非平凡的零均值函数。取

$$
h(t_1,b_1)=\lambda\quad\text{对所有 }b_1,
$$

并取

$$
h(1,b)=-\lambda\,\frac{g_0(t_1,b)}{f_0(1,b)},
\tag{7.4}
$$

其中 $g_\theta(t_1,b)$ 是“$\tau=t_1$ 且 $B(1)=b$”的联合密度。注意：即使试验在 $t_1$ 停止、我们看不到 $B(1)$，我们仍然可以想象 $B(1)$ 的取值；$g_\theta$ 就是用来做这个思想实验的。

在 $\theta$ 下计算期望：

$$
\begin{aligned}
E_\theta\{h(\tau,B(\tau))\}
&=\lambda P_\theta(\tau=t_1)
+\int_{-\infty}^{\infty}h(1,b)f_\theta(1,b)\,db\\
&=\lambda P_\theta(\tau=t_1)
-\lambda\int_{-\infty}^{\infty}
\frac{g_0(t_1,b)}{f_0(1,b)}f_\theta(1,b)\,db.
\end{aligned}
$$

由 (7.3)，$f_\theta(1,b)=e^{\theta b-\theta^2/2}f_0(1,b)$，同理 $g_\theta(t_1,b)=e^{\theta b-\theta^2/2}g_0(t_1,b)$。因此比值 $g_0/f_0=g_\theta/f_\theta$，上式继续：

$$
\begin{aligned}
&=\lambda P_\theta(\tau=t_1)
-\lambda\int_{-\infty}^{\infty}g_\theta(t_1,b)\,db\\
&=\lambda P_\theta(\tau=t_1)-\lambda P_\theta(\tau=t_1)=0.
\end{aligned}
\tag{7.5}
$$

$h$ 是一个统计量吗？$h(1,b)$ 的表达式里出现 $g_0$ 与 $f_0$，看起来依赖 $\theta$；但比值可以写成

$$
\frac{g_0(t_1,b)}{f_0(1,b)}
=\frac{P_0(\tau=t_1\mid B(1)=b)}{P_0(\tau=1\mid B(1)=b)}.
$$

设想一个“无论第一阶段结果如何都做到第二次查看”的试验；在这个试验里 $B(1)$ 是充分的，所以条件概率 $P_0(\tau=t_1\mid B(1)=b)$ 与 $P_0(\tau=1\mid B(1)=b)$ 都与 $\theta$ 无关。因此 $h$ 确实是统计量，且对所有 $\theta$ 期望为零。<strong>这就证明了 $(\tau,B(\tau))$ 不是完全的。</strong>

Liu 与 Hall（1999）用表示式 (7.3) 与拉普拉斯变换理论，完整刻画了所有非平凡零均值函数 $h(\tau,B(\tau))$ 的集合。本书只给出两查看的特例，但结论是普遍的：成组序贯的充分统计量不是完全的。

<div class="box key">
<div class="box-title">充分性与完全性，差在哪里</div>
<p><strong>充分性</strong>说：给定 $(\tau,B(\tau))$，数据中不再有关于 $\theta$ 的信息。它是一个“信息压缩”的结论。</p>
<p><strong>完全性</strong>说：充分统计量的分布族“足够丰富”，以至于不可能构造一个非平凡的、期望恒为零的函数。它保证无偏估计的唯一性。</p>
<p>成组序贯的停止规则让 $(\tau,B(\tau))$ 的支撑集依赖 $\theta$：$\theta$ 越大，越容易早停，$\tau$ 的分布越偏向小值。正是这种“支撑集随参数移动”的结构，允许我们构造出 (7.4) 那样的零均值函数。固定样本没有这个问题，因为 $Z$ 的支撑集不随 $\theta$ 变。</p>
</div>

这个结果有三个直接后果，构成后面几节的骨架：

1. <strong>无偏估计不唯一</strong>：既然存在非平凡的零均值函数，就可以把它加到任何一个无偏估计上，得到另一个无偏估计。因此不存在“唯一无偏”的估计量。
2. <strong>不存在最小方差无偏估计（MVUE）</strong>：Liu–Hall 证明，在成组序贯设定下，MVUE 根本不存在。7.5 节会看到，Emerson–Fleming 估计量也不是 MVUE；它只是在“截断自适应”这个受限类里最优。
3. <strong>p 值不唯一</strong>：p 值本质上是对“至少同样极端”的排序；排序不同，p 值就不同。7.2 节将给出四种排序。

---

## 7.2 单侧 p 值

未经调整的监测会造成 I 类错误率膨胀，这意味着标称（naive）p 值往往会夸大反对原假设的证据。促使我们为了监测而抬高边界的同一种力量，也促使我们调整 p 值；不过，正如本章开头所述，并非所有人都认为这是必要的（Dupont，1983）。本节先考虑单侧检验，拒绝域在 z 统计量取值较大的一侧。

### 7.2.1 p 值的定义

不设监测的试验中，p 值有两个等价定义：

1. 使观察结果达到统计显著的最小 $\alpha$ 水平；
2. 在原假设下，得到至少与观察值同样极端的检验统计量取值的概率。

把这两个定义推广到成组序贯试验，各有一个技术困难。第一个定义要求我们考虑一族相似的、$\alpha$ 水平各不相同的边界，例如 $O\text{-}F_{k,\alpha}$（$k$ 次等间隔查看、I 类错误率 $\alpha$ 的 O'Brien–Fleming 边界族）。第二个定义要求我们说清“至少同样极端”的含义，也就是必须指定如何对不同结果 $(\tau,Z(\tau))$ 排序。我们会看到：<strong>若按与边界族隐含的排序相一致的方式排序，两个定义是等价的</strong>。

#### 例 7.1：五次查看的 O'Brien–Fleming 试验

设一项五次查看的试验采用 O'Brien–Fleming 常数 B 值边界 $2.04$，在第三次查看时停止，$B(3/5)=2.28$。对应的 z 分数为

$$
Z(0.6)=\frac{2.28}{\sqrt{0.6}}=2.94.
$$

若按固定样本算，单侧 p 值是 $1-\Phi(2.94)=.0016$，通常报告为 .002。这个数明显夸大了反对原假设的证据：我们之所以停止，是因为在五次查看中第一次越过边界，而不是因为一开始就计划只看一次。

按第一个定义，我们问：“在多大的 $\alpha$ 水平上，我们才会恰好拒绝原假设？”一个自然的做法是把 B 值边界从 $2.04$ 抬高到 $2.28$，然后计算

$$
\Pr\left(\bigcup_{i=1}^{5}B(i/5)\ge2.28\right)=.013.
$$

看起来 p 值应该是 .013。但这不完全正确。使用常数 B 值边界 $2.28$ 会得到单侧 I 类错误率 .013，<strong>前提是所有使 $B(i/5)\ge2.28$ 的路径都是可能的</strong>；实际使用的边界 $2.04$ 排除了某些路径。例如，结果

$$
B(1/5)=1.90,\quad B(2/5)=2.15,\quad B(3/5)=2.28
$$

在常数边界 $2.28$ 下是可能的，但在实际边界 $2.04$ 下，试验在第二次查看时就已停止（因为 $B(2/5)=2.15>2.04$），根本观察不到第三次查看的 $2.28$。因此，正确的 p 值不是 .013，而是“在原始边界内一直前行、直到停止时 B 值等于或超过 $2.28$”的所有路径概率之和：

$$
\begin{aligned}
p&=\Pr(B(\tau)\ge2.28)\\
&=\Pr\{B(.2)\ge2.28\}\\
&\quad+\Pr\{B(.2)<2.04,\ B(.4)\ge2.28\}\\
&\quad+\Pr\{B(.2)<2.04,\ B(.4)<2.04,\ B(.6)\ge2.28\}\\
&\quad+\Pr\{B(.2)<2.04,\ B(.4)<2.04,\ B(.6)<2.04,\ B(.8)\ge2.28\}\\
&\quad+\Pr\{B(.2)<2.04,\ B(.4)<2.04,\ B(.6)<2.04,\ B(.8)<2.04,\ B(1)\ge2.28\}\\
&=.010.
\end{aligned}
\tag{7.6}
$$

这就是 B 值排序的 p 值。它比 .013 小，因为排除了那些“本来会早停、却假装自己走到了后面”的路径。它比 naive 的 .002 大，因为承认了多次查看的机会。

<div class="box">
<div class="box-title">教学补充：为什么 .013 不是 p 值</div>
<p>“把边界抬高到观测值，再算 I 类错误”这个做法，隐含地允许所有路径都走到最后一次查看。但实际试验的停止规则会在早期截断路径。p 值的定义要求“至少同样极端”的路径都<strong>在实际停止规则下可能发生</strong>；被早期边界排除的路径不能算进去。例 7.1 的 .013 与 .010 之差，就是这些被排除路径的概率。</p>
</div>

#### 例 7.2：两次查看的 Pocock 试验

考虑一项两次查看的试验，使用 Pocock 常数 z 分数边界 $2.18$。试验一直进行到最后，$Z(1)=2.30$。若非序贯检验，单侧 p 值为 $1-\Phi(2.30)=.011$。

为了在序贯设定下得到 p 值，书中说“把 Pocock 边界抬高到 $2.30$”。但 p 值并不是

$$
\Pr(Z(1/2)\ge2.30\ \cup\ Z(1)\ge2.30),
$$

而是

$$
\begin{aligned}
&\Pr(Z(1/2)\ge2.30)\\
&\quad+\Pr(Z(1/2)<2.18\ \cap\ Z(1)\ge2.30)\\
&\quad=.018.
\end{aligned}
\tag{7.7}
$$

第一项对应“在第一次查看就以不低于 2.30 的 z 分数停止”；第二项对应“第一次查看没有越界（$Z(1/2)<2.18$），继续到终点，最终 $Z(1)\ge2.30$”。两者的并集才是“至少同样极端”的路径集合。

<div class="box warn">
<div class="box-title">教学辨析：书中的 .018 是 z 分数排序，不是分阶段排序</div>
<p>式 (7.7) 的第一项用抬高后的阈值 $2.30$，第二项用实际边界 $2.18$。这正是 <strong>z 分数排序</strong>（按停止时的 $Z(\tau)$ 排序）的 p 值。若用<strong>分阶段排序</strong>（先按停止阶段排序，早停更极端），同一数据的 p 值是</p>
<p>$$\Pr(Z(1/2)\ge2.18\ \cup\ Z(1)\ge2.30)=.0218.$$</p>
<p>书中的 .018 没有错，它对应 z 分数排序；但读者若把 .018 当成“分阶段 p 值”，就会与 7.2.2 节的推荐混淆。本讲在例 7.2 处保留书中的 .018，并明确标注它是 z 分数排序；分阶段排序的 .0218 是本教程用 R 复算的教学补充。两者之差来自第一项：z 分数排序要求第一次查看的 z 分数也达到 2.30，分阶段排序只要求达到实际边界 2.18。</p>
</div>

书中还留了一个练习：若观察到的 z 分数改为 $Z(1)=1.5$，p 值是多少？正确答案是

$$
\Pr(Z(1/2)\ge2.18)+\Pr(Z(1/2)<2.18\ \cap\ Z(1)\ge1.5)=.0719,
$$

因为除非 $Z(1/2)\ge2.18$，否则我们不会在第一阶段停止。这个例子很好地说明了分阶段排序的逻辑：<strong>最终 z 分数低于边界时，p 值不是“固定样本的 .067”，而是“早停概率 + 继续到终点且超过 1.5 的概率”</strong>。

作为对照，z 分数排序在同一数据下给出约 .025：它把“第一次查看以 2.18 越界”的整个拒绝域都算作至少同样极端，即使最终 z 只有 1.5。这个 .025 与“没有越界”的事实不一致，正是 7.3 节要讨论的性质 2 的反例。

#### 为什么没有“最佳”排序

p 值的第二个定义要求“至少同样极端”，但当结果是数对 $(\tau,Z(\tau))$ 时，什么算更极端并不显然。例 7.2 中，如果试验在第一次查看就以 $Z(1/2)=2.40$ 停止，证据比“在终点 $Z(1)=2.30$”更强还是更弱？

由 (7.1)，检验 $\theta=0$ 对 $\theta=\theta_1$ 的对数似然比为

$$
\ln\frac{L(\theta_1)}{L(0)}
=\theta_1 B(\tau)-\frac{\theta_1^2}{2}\tau
=\theta_1\tau^{1/2}Z(\tau)-\frac{\theta_1^2}{2}\tau.
\tag{7.8}
$$

若 $\theta_1=1$：

- $\tau=1/2$、$Z(1/2)=2.40$：$\ln(L_1/L_0)=\sqrt{1/2}\times2.40-(1/2)/2=1.447$；
- $\tau=1$、$Z(1)=2.30$：$\ln(L_1/L_0)=1\times2.30-1/2=1.80$。

此时“终点 2.30”更令人信服。若 $\theta_1=3$：

- $\tau=1/2$、$Z=2.40$：$3\sqrt{1/2}\times2.40-4.5\times(1/2)=2.841$；
- $\tau=1$、$Z=2.30$：$3\times2.30-4.5=2.400$。

此时“第一次查看 2.40”更令人信服。同一个数据对，在不同的备择假设下排序反转。<strong>即使只有两次查看，也不存在排列样本结果的最佳方式。</strong>

| 停止情形 | $\theta_1=1$ 的对数似然比 | $\theta_1=3$ 的对数似然比 |
|---|---|---|
| $\tau=1/2,\ Z(1/2)=2.40$ | 1.447 | 2.841 |
| $\tau=1,\ Z(1)=2.30$ | 1.800 | 2.400 |

<p class="muted">表 7.1（据原书表 7.1 重排；数值由式 (7.8) 复算）。</p>

#### 四种排序

既然没有唯一的最佳排序，就只能明确选择一种。书中给出四种：

**1. B 值排序（B-value ordering），也称得分检验排序（score test ordering）。** 按停止时的 B 值排序：

$$
(\tau_2,Z(\tau_2))\succeq(\tau_1,Z(\tau_1))
\iff \tau_2^{1/2}Z(\tau_2)\ge\tau_1^{1/2}Z(\tau_1).
$$

若 $b_{\mathrm{obs}}=\tau^{1/2}z_{\mathrm{obs}}$ 是观察到的 B 值，则

$$
p=\Pr(B(\tau)\ge b_{\mathrm{obs}})
=\sum_{i=1}^{k}\Pr(\tau=t_i\ \cap\ B(t_i)\ge b_{\mathrm{obs}}).
\tag{7.9a}
$$

B 值排序来自“检验 $\theta=0$ 对 $\theta=\theta_1$，$\theta_1$ 很小”的局部最强检验；对 (7.8) 关于 $\theta$ 求导并在 $\theta=0$ 取值，得到得分统计量 $B(\tau)$（Rosner–Tsiatis，1988）。在例 7.1 中，O'Brien–Fleming 边界自然对应这种排序。

**2. z 分数排序（z-score ordering），也称似然比排序（likelihood ratio ordering）。** 按停止时的 z 分数排序：

$$
(\tau_2,Z(\tau_2))\succeq(\tau_1,Z(\tau_1))
\iff Z(\tau_2)\ge Z(\tau_1).
$$

p 值为

$$
p=\Pr(Z(\tau)\ge z_{\mathrm{obs}})
=\sum_{i=1}^{k}\Pr(\tau=t_i\ \cap\ Z(t_i)\ge z_{\mathrm{obs}}).
\tag{7.10a}
$$

它来自“在所有备择 $\theta_1>0$ 上取最大似然比”的检验。把 MLE $\hat{\theta}=B(\tau)/\tau$ 代入 (7.8)，最大似然比为 $\frac12\{B(\tau)\}^2/\tau=\frac12\{Z(\tau)\}^2$，所以非负结果按 z 分数排序。Pocock 边界自然对应这种排序。

**3. MLE 排序（MLE ordering）。** 按漂移参数的 MLE 排序：

$$
(\tau_2,Z(\tau_2))\succeq(\tau_1,Z(\tau_1))
\iff \frac{B(\tau_2)}{\tau_2}\ge\frac{B(\tau_1)}{\tau_1}.
$$

p 值为

$$
p=\Pr(\hat{\theta}\ge\hat{\theta}_{\mathrm{obs}})
=\sum_{i=1}^{k}\Pr(\tau=t_i\ \cap\ \hat{\theta}\ge\hat{\theta}_{\mathrm{obs}}).
\tag{7.11a}
$$

**4. 分阶段排序（stagewise ordering）。** 先按停止阶段排序，早停更极端；同一阶段内按 z 分数排序：

$$
(\tau_2,Z(\tau_2))\succeq(\tau_1,Z(\tau_1))
\iff \tau_2<\tau_1,\ \text{或}\ \tau_2=\tau_1\ \text{且}\ Z(\tau_2)\ge Z(\tau_1).
$$

对观察结果 $(\tau=t_j,Z(t_j)=z_j)$，p 值为

$$
\begin{aligned}
p&=\Pr\left(\bigcup_{i=1}^{j-1}Z(t_i)\ge c_i\right)
+\Pr\left(\bigcap_{i=1}^{j-1}Z(t_i)<c_i,\ Z(t_j)\ge z_j\right)\\
&=\Pr\left(\bigcup_{i=1}^{j-1}Z(t_i)\ge c_i\ \cup\ Z(t_j)\ge z_j\right).
\end{aligned}
\tag{7.12a}
$$

分阶段排序将在 7.2.2 节展开。

<div class="box">
<div class="box-title">教学补充：三种“未来依赖”排序的共同点</div>
<p>B 值、z 分数与 MLE 排序的 p 值，都需要知道<strong>未来查看的次数与时点</strong>。例 7.1 虽然在第三次查看停止，但要算 B 值排序的 p 值，仍需要知道第四次、第五次的边界。分阶段排序不需要：它只用到已经发生的停止阶段与当前 z 分数。这是 7.3 节性质 3 的来源。</p>
</div>

因此，在有 $k$ 次等间隔查看时，若对 O'Brien–Fleming 边界采用 B 值排序、对 Pocock 边界采用 z 分数排序，p 值的两个定义（最小 $\alpha$ 与尾部概率）达到等价。这也是为什么例 7.1 的 B 值排序与例 7.2 的 z 分数排序看起来“自然”：它们分别与各自的边界族相匹配。

#### 偏序与反称性

我们想按看待数 $\le$、$\ge$ 的方式看待 $\preceq$、$\succeq$。三种“未来依赖”排序有一个重要相似之处：任意两个结果数对都是<strong>可比的</strong>，即或者 $(\tau_1,Z_1)\succeq(\tau_2,Z_2)$，或者 $(\tau_2,Z_2)\succeq(\tau_1,Z_1)$，或者两者同时成立。

但它们与数的大小关系有一个重要差别：对数字 $a,b$，若 $a\le b$ 且 $b\le a$，则 $a=b$；对这三种偏序，两个方向同时成立<strong>不</strong>蕴含两个结果相等。例如：

- B 值排序：$(\tau=.25,Z=3)\succeq(\tau=1,Z=1.5)$ 且反向也成立，因为 $B=.25^{1/2}\times3=1.5$ 与 $B=1\times1.5=1.5$ 相等；
- z 分数排序：$(\tau=.25,Z=3)\succeq(\tau=1,Z=3)$ 且反向也成立；
- MLE 排序：$(\tau=.25,Z=2)\succeq(\tau=1,Z=4)$ 且反向也成立，因为 $2/\sqrt{.25}=4$ 与 $4/1=4$ 相等。

尽管如此，对每种排序，两个方向同时成立的事件概率为 0（连续分布），所以

$$
\Pr\{(\tau,Z(\tau))\succeq(t,z)\}
=1-\Pr\{(\tau,Z(\tau))\preceq(t,z)\}
$$

仍然成立。p 值的补集计算不受影响。

#### 例 7.3：例 7.1 的四种 p 值

回到例 7.1：五次查看，O'Brien–Fleming 常数 B 值边界 $2.04$，第三次查看停止，$B=2.28$，$Z=2.94$，$\hat{\theta}=2.28/0.6=3.80$。

**B 值排序。** 按 (7.6) 逐项计算，得到 $p=.010$。计算时把每个涉及 B 值的概率转换成涉及 z 分数的首次越界概率，例如

$$
\Pr(B(.2)<2.04,\ B(.4)\ge2.28)
=\Pr\left(Z(.2)<\frac{2.04}{\sqrt{.2}},\ Z(.4)\ge\frac{2.28}{\sqrt{.4}}\right).
$$

**z 分数排序。** 五次查看的 O'Brien–Fleming z 分数边界为

$$
\frac{2.04}{\sqrt{i/5}}=(4.56,\ 3.23,\ 2.63,\ 2.28,\ 2.04).
$$

观察到的 $Z(\tau)=2.94$。p 值为

$$
\Pr(Z(\tau)\ge2.94)=\sum_{i=1}^{5}\Pr(\tau=t_i\ \cap\ Z(t_i)\ge2.94)=.003.
$$

**MLE 排序。** 观察到的 $\hat{\theta}=3.80$。把 z 分数边界转换成 MLE 边界 $\hat{\theta}(t)=Z(t)/\sqrt t$：

$$
(10.20,\ 5.10,\ 3.40,\ 2.55,\ 2.04).
$$

p 值为

$$
\Pr(\hat{\theta}\ge3.80)=.002.
$$

**分阶段排序。** 观察结果是 $(\tau=.6,Z=.6=2.94)$，p 值为

$$
\Pr(Z(.2)\ge4.56\ \cup\ Z(.4)\ge3.23\ \cup\ Z(.6)\ge2.94)=.002.
$$

汇总如下：

| 方法 | p 值（R 未舍入） | 书中舍入 |
|---|---|---|
| naive 单侧 | .001623 | .002 |
| 分阶段排序 | .001978 | .002 |
| B 值排序 | .009835 | .010 |
| z 分数排序 | .002771 | .003 |
| MLE 排序 | .002032 | .002 |

<p class="muted">表 7.2（据原书表 7.2 重排；未舍入值由 <code>code/chapter-07.R</code> 复算）。B 值排序与其余四种差别明显；其余四种彼此接近。</p>

这个例子说明：<strong>校正后的 p 值不一定与 naive p 值差很多，但也不一定相同</strong>。B 值排序的 .010 是 naive .002 的五倍；分阶段、z 分数与 MLE 排序都在 .002–.003 之间。差别的大小取决于边界形状与停止所在的查看。O'Brien–Fleming 边界在早期很宽、后期较窄；在第三次查看停止时，B 值排序把“早期路径被截断”的影响放大了。

#### 例 7.4：查看时点不可预测

设某试验的查看时点不可预测，使用 O'Brien–Fleming 型消耗函数。第一次查看在信息分数 $0.15$，$Z(0.15)=1.5$，远低于边界 $5.67$；第二次查看在 $0.37$，$Z(0.37)=3.60$，超过边界 $3.50$。分阶段单侧 p 值为

$$
\Pr(Z(0.15)\ge5.67\ \cup\ Z(0.37)\ge3.60)=.00016,
$$

与未校正值几乎相同。原因是第一次查看的边界极高，$Z=1.5$ 几乎不可能越界；分阶段 p 值几乎完全由第二次查看的 $3.60$ 决定。

而其余三种排序的 p 值<strong>甚至无法计算</strong>，因为不知道未来查看的次数与信息分数。这是分阶段排序在实践中的最大优势：它不要求我们预知未来。

### 7.2.2 分阶段排序

例 7.3 的计算清楚表明，z 分数、B 值与 MLE 排序的 p 值不仅取决于迄今观测到的数据，还取决于将来的安排。尽管我们在第三次查看就停止了，却仍需要知道第四次和第五次的边界。可是将来的查看时点可能不可预测。为什么迄今观测到的证据强度要依赖于将来查看的次数与时点？这违反了似然原则。

规避这一缺陷的做法是：<strong>按试验停止所在的阶段排序，较早停止比较晚停止提供更令人信服的证据</strong>；若两个试验在同一时点停止，z 分数较大的那个更极端。这就是分阶段排序。对 $(\tau=t_j,Z(t_j)=z_j)$，p 值如 (7.12a) 所示。

计算上，分阶段 p 值很容易：用能计算累积越界概率的软件，把前 $j-1$ 次的边界设为 $c_1,\ldots,c_{j-1}$，第 $j$ 次设为 $z_j$，算累积越界概率即可。

对例 7.1，z 分数边界为 $4.56,3.23,2.63,2.28,2.04$，观察结果为 $(\tau=.6,Z=.6=2.94)$，所以

$$
p=\Pr(Z(.2)\ge4.56\ \cup\ Z(.4)\ge3.23\ \cup\ Z(.6)\ge2.94)=.002.
$$

与表 7.2 一致。

分阶段排序还有一个重要性质：它是<strong>线性排序</strong>。也就是说，若 $(\tau_1,Z_1)\succeq(\tau_2,Z_2)$ 且 $(\tau_2,Z_2)\preceq(\tau_1,Z_1)$，则两个结果相等。这与前面三种偏序不同；偏序允许两个方向同时成立而不相等。线性排序让分阶段 p 值与边界的关系更干净，7.3 节会看到。

<div class="box key">
<div class="box-title">为什么作者选分阶段排序</div>
<p>不是因为它“更保守”或“更准确”，而是因为它满足四条理想性质中的全部：p 值均匀分布、与边界一致、不依赖未来查看、第一次查看时退化为固定样本 p 值。其余三种排序只满足第一条。对监管试验，这四条中的“与边界一致”尤其重要：如果 p 值小于 $\alpha$，就必须已经越过边界；不能出现“越过了边界但 p 值大于 $\alpha$”的矛盾。</p>
</div>

### 7.2.3 双侧 p 值

把定义推广到双侧检验，上、下 z 分数边界分别为 $U_i$ 与 $L_i$。令 $\tau$ 为首次越界时间：

$$
\tau=\min\{t_i:\ Z(t_i)\ge U_i\ \text{或}\ Z(t_i)\le L_i\}.
$$

分阶段排序需要修改，因为上边界或下边界都可能被穿越。规定 $(\tau_2,z_2)$ 比 $(\tau_1,z_1)$ 更极端，当且仅当：

1. $\tau_1=\tau_2$ 且 $z_1\le z_2$；或
2. $\tau_1<\tau_2$ 且 $z_1$ 穿越了下边界；或
3. $\tau_1>\tau_2$ 且 $z_2$ 穿越了上边界。

其余三种排序不需要修改。对观察结果 $(\tau_{\mathrm{obs}},z_{\mathrm{obs}})$，计算上侧与下侧 p 值

$$
p_U=P_0\{(\tau,Z(\tau))\succeq(\tau_{\mathrm{obs}},z_{\mathrm{obs}})\},\qquad
p_L=P_0\{(\tau,Z(\tau))\preceq(\tau_{\mathrm{obs}},z_{\mathrm{obs}})\},
$$

双侧 p 值为

$$
p=2\min(p_L,p_U).
\tag{7.13}
$$

当上、下边界关于 0 对称时，双侧 p 值等于把单侧 p 值施于 $|Z_i|$。例如，边界为 $c_i$ 与 $-c_i$ 时，分阶段双侧 p 值为

$$
\begin{aligned}
p&=\Pr\left(\bigcup_{i=1}^{j-1}|Z(t_i)|\ge c_i\right)
+\Pr\left(\bigcap_{i=1}^{j-1}|Z(t_i)|<c_i,\ |Z(t_j)|\ge z_j\right)\\
&=\Pr\left(\bigcup_{i=1}^{j-1}|Z(t_i)|\ge c_i\ \cup\ |Z(t_j)|\ge z_j\right).
\end{aligned}
\tag{7.14}
$$

<div class="box warn">
<div class="box-title">下边界是“参考”还是“约束”？</div>
<p>下边界有时被视为仅供参考，而不具约束力，尤其是无效边界（futility boundary）。例如，可以设定分别对应 10% 与 20% 条件检验效能的无效边界，但即便其中一个或两个被穿越，试验仍可能继续。另一些场合，下边界可能被认为具有约束力。这个区别直接影响 p 值：</p>
<p><strong>若下边界只是参考性的</strong>，最好忽略它，计算单侧 p 值；<strong>若下边界具有约束力</strong>，才按本节计算双侧 p 值。不要不加判断地对所有试验都套双侧公式。</p>
</div>

#### 例 7.6：癌症试验的双侧 p 值与置信区间

一项癌症试验比较新治疗与阳性对照，指标是随机化后 30 天肿瘤明显退缩的比例。计划在每组约 60、120、180 例患者完成评估后查看，使用 O'Brien–Fleming 型消耗函数，双侧 $\alpha=.05$。

实际查看时：

| 查看 | 对照组评估数 | 治疗组评估数 | 真实信息分数 |
|---|---|---|---|
| 1 | 62 | 64 | $t_1=.361$ |
| 2 | 111 | 115 | $t_2=.647$ |
| 3 | 173 | 176 | $t_3=1$ |

信息分数按有效样本量计算，例如

$$
t_1=\frac{(1/62+1/64)^{-1}}{(1/173+1/176)^{-1}}=.361,\qquad
t_2=\frac{(1/111+1/115)^{-1}}{(1/173+1/176)^{-1}}=.647.
$$

原计划以为每组 180 例，所以原以为 $t_1=.350$、$t_2=.628$。但 $(Z(t_1),Z(t_2))$ 的原假设联合分布只依赖比值 $t_1/t_2$，而比值对最终信息量的错误设定不变；因此边界完全相同。就 p 值与置信区间而言，可以把 173 与 176 视作事先固定。

漂移参数与自然参数 $\delta=p_T-p_C$ 的关系为

$$
\theta=\frac{\delta}{\sqrt{p_C(1-p_C)/173+p_T(1-p_T)/176}}.
\tag{7.15}
$$

用 O'Brien–Fleming 型消耗函数得到的边界为

$$
c_1=3.552,\qquad c_2=2.558,\qquad c_3=1.989.
$$

没有 z 分数接近显著。试验结束时，对照组与治疗组的明显退缩比例分别为

$$
\hat{p}_C=\frac{41}{173},\qquad \hat{p}_T=\frac{45}{176},
$$

最终 z 分数为 $Z(1)=0.405$。充分统计量是 $(\tau=1,Z(1)=0.405)$；期中 z 分数不再重要。至少与观察结果一样极端的结局集合为

$$
A=\{\tau=.361,\ Z(.361)\ge3.552\}
\cup\{\tau=.647,\ Z(.647)\ge2.558\}
\cup\{\tau=1,\ Z(1)\ge.405\}.
$$

例如，事件 $\{\tau=1,Z(1)\ge.405\}$ 可以写成

$$
\{|Z(.361)|<3.552,\ |Z(.647)|<2.558,\ Z(1)\ge.405\}.
$$

双侧 p 值是 $A$ 的原假设概率的两倍；由于边界关于 0 对称，它等价于

$$
P_0(|Z(.361)|\ge3.552\ \cup\ |Z(.647)|\ge2.558\ \cup\ |Z(1)|\ge.405)=.69.
$$

R 复算为 .6855，书中舍入为 .69。

置信区间通过数值积分与网格搜索，解

$$
P_{\theta_L}(A)=.025,\qquad P_{\theta_U}(A)=.975,
$$

得到

$$
\theta_L=-1.555,\qquad \theta_U=2.366.
$$

式 (7.15) 的分母为 $0.046$，所以 $\delta$ 的 95% 置信区间为

$$
(-1.555\times.046,\ 2.366\times.046)=(-.072,\ .109).
$$

也就是说，我们有 95% 的把握认为 $p_T-p_C$ 在 $-0.072$ 与 $0.109$ 之间。这个区间很宽，跨过 0，与“没有显著差异”的结论一致。

#### 例 7.7：饮食试验的双侧 p 值与置信区间

一项比较两种饮食的试验，每组 200 人，观察 3 个月体重变化，使用 O'Brien–Fleming 型消耗函数，计划四次查看，信息增量大致相等。第三次查看时：

- 活性饮食组 152 人，平均减重 8.1 kg；
- 对照组 144 人，平均减重 6.0 kg；
- 当前信息分数

$$
t_3=\frac{(1/152+1/144)^{-1}}{(2/200)^{-1}}=.74;
$$

- 合并标准差 $4.8$ kg；
- t 统计量

$$
\frac{8.1-6.0}{\{4.8^2(1/152+1/144)\}^{1/2}}=3.76,
$$

自由度 294，可当作 z 统计量。

前两次查看的估计信息分数为 $t_1=.22$、$t_2=.55$，第三次查看的 z 分数边界为 $2.39$。因此观察结果为 $(\tau=.74,Z(.74)=3.76)$。分阶段排序下，至少同样极端的集合为

$$
A=\{\tau=.22,\ Z(.22)\ge4.64\}
\cup\{\tau=.55,\ Z(.55)\ge2.81\}
\cup\{\tau=.74,\ Z(.74)\ge3.76\}.
$$

双侧 p 值是 $A$ 的概率的两倍，等价于

$$
P_0(|Z(.22)|\ge4.64\ \cup\ |Z(.55)|\ge2.81\ \cup\ |Z(.74)|\ge3.76)=.005.
$$

若不考虑序贯性，双侧 p 值本会是 $2\{1-\Phi(3.76)\}=.00017$，书中写 .0002。校正后 .005 是 naive 的约 29 倍。

置信区间由

$$
P_{\theta_L}(A)=.025,\qquad P_{\theta_U}(A)=.975
$$

解出

$$
\theta_L=1.134,\qquad \theta_U=6.211.
$$

漂移与自然参数的关系为

$$
\theta=\frac{\delta}{\sqrt{2\sigma^2/200}},\qquad
\delta=\theta\{2\sigma^2/200\}^{1/2}.
$$

代入 $\sigma=4.8$，得 $\delta=0.48\theta$。因此 $\delta$ 的 95% 置信区间为

$$
(1.134\times.48,\ 6.211\times.48)=(.544,\ 2.981).
$$

新饮食使体重减少约半公斤到近 3 公斤。

---

## 7.3 p 值的性质

分阶段的单侧与双侧 p 值具有若干理想性质。先看“与边界一致”这一条。设分阶段 p 值小于 $\alpha$。那么我们要么在计划结束前越过边界，要么一直做到结束并越过边界。若非如此，单侧情形下 $Z(t_1)<c_1,\ldots,Z(1)<c_k$，于是

$$
p=\Pr\left(\bigcup_{i=1}^{j-1}Z(t_i)\ge c_i\ \cup\ Z(t_j)\ge z_j\right)
>\Pr\left(\bigcup_{i=1}^{j}Z(t_i)\ge c_i\right)=\alpha.
$$

矛盾。因此，<strong>若 p 值小于 $\alpha$，边界必定已被越过</strong>。反过来，若越过边界，分阶段 p 值必定不大于 $\alpha$。也就是说：

$$
\text{成组序贯边界被越过}\iff\text{分阶段 p 值}\le\alpha.
$$

其余排序有时不具备这一性质，例 7.5 会给出反例。

### 均匀性

不设监测时，若检验统计量连续，p 值服从均匀分布。监测之下是否也如此？以 B 值排序为例。p 值为 $\Pr\{B(\tau)\ge b_{\mathrm{obs}}\}$。当 $b$ 从 $-\infty$ 增大到 $\infty$，$\Pr(B(\tau)>b)$ 从 1 递减到 0，取遍中间每个值。因此，对任意 $u\in(0,1)$，存在 $b_u$ 使 $\Pr(B(\tau)\ge b_u)=u$。观察结果对应的 p 值不大于 $u$，当且仅当 $b_{\mathrm{obs}}\ge b_u$；这一事件在原假设下的概率是 $\Pr(B(\tau)\ge b_u)=u$。所以 p 值均匀分布。z 分数与 MLE 排序有类似论证；分阶段排序也成立，只是对每个 $u$ 要找一个结果 $(t_u,z_u)$ 使 $\Pr\{(\tau,Z(\tau))\succeq(t_u,z_u)\}=u$。双侧 p 值同样均匀。

### 四条性质

作者列出 p 值应有的四条性质：

1. p 值服从均匀分布。
2. p 值与边界一致：p 值不大于 $\alpha$，当且仅当边界被越过。
3. p 值不依赖将来查看的次数或时点。
4. 若试验在第一次查看即停止，p 值与不作监测的试验相同。

四种排序都具备性质 1；<strong>分阶段排序具备其余三条，而其他三种一条都不具备</strong>。因此，分阶段排序是作者的首选。除非另有说明，本书余下部分只讨论分阶段排序。

| 性质 | B 值排序 | z 分数排序 | MLE 排序 | 分阶段排序 |
|---|---|---|---|---|
| 1. 均匀分布 | 是 | 是 | 是 | 是 |
| 2. 与边界一致 | 否 | 否 | 否 | 是 |
| 3. 不依赖未来查看 | 否 | 否 | 否 | 是 |
| 4. 第一次查看退化为固定样本 | 否 | 否 | 否 | 是 |

<p class="muted">表 7.4（据原书 7.3 节文字重排）。</p>

### 例 7.5：z 分数排序与边界不一致

考虑一项单侧、两次查看的试验，在 $t=.5$ 的 z 分数边界为 $1.9600$，在 $t=1$ 的边界设为 $10$。试验在 $t=.5$ 停止，因为 $Z(.5)=1.9601$。按 z 分数排序，p 值为

$$
\begin{aligned}
\Pr(Z(\tau)\ge1.9601)
&=\Pr(Z(.5)\ge1.9601)+\Pr(Z(.5)<1.9600,\ Z(1)\ge1.9601)\\
&\approx\Pr(Z(.5)\ge1.96\ \cup\ Z(1)\ge1.96)=.042.
\end{aligned}
$$

尽管我们越过了 $\alpha=.025$ 的边界，z 分数排序给出的 p 值却是 .042，大于 .025。这就是不一致：边界说“显著”，p 值说“不显著”。分阶段排序在同一数据下给出

$$
\Pr(Z(.5)\ge1.96)=.025,
$$

与边界一致。

例 7.5 在“最后一次边界极大”这一点上有些极端，但它说明的问题是普遍的：不使用分阶段排序时，边界与 p 值可能给出不一致的结果。

<div class="box">
<div class="box-title">教学补充：为什么“刚刚越界”不等于“p 约等于 α”</div>
<p>不作监测时，若 z 分数仅仅略高于临界值，p 值就接近 $\alpha$。监测之下这一点未必成立。以 O'Brien–Fleming 五次查看为例，$Z(.2)=4.57$ 在第一次查看刚刚越过边界，而分阶段单侧 p 值是 $\Pr(Z(.2)\ge4.57)\le.0001$。原因是第一次查看的边界极高（4.56），刚刚越界意味着观测到的 z 分数极大；这与固定样本“刚刚超过 1.96”完全不是一回事。不要把固定样本的直觉套到早期查看上。</p>
</div>

---

## 交互图 7.1　同一个最终 z，三种 p 值

下面的图把例 7.2 的两查看 Pocock 试验做成可拖动的曲线。固定边界 $c=2.18$，信息分数 $t_1=.5$、$t_2=1$。拖动最终查看的 z 分数 $Z(1)$，比较三条 p 值曲线：

- <strong>naive</strong>：$1-\Phi(z)$，把试验当作固定样本；
- <strong>z 分数排序</strong>：书中的 .018 属于这一条；
- <strong>分阶段排序</strong>：作者推荐的默认。

注意两件事：第一，当 $z<2.18$ 时，z 分数排序的 p 值停在 .025 附近，尽管试验根本没有越界——这是 7.3 节的不一致；第二，当 $z>2.18$ 时，分阶段 p 值大于 z 分数 p 值，因为“早停”被算作更极端，分阶段 p 值不会随最终 z 无限趋近于 0，而是趋近于第一次查看越界的概率 $1-\Phi(2.18)=.0146$。

```html
<div class="viz" data-viz id="viz-07-pvalues">
  <div class="viz-head">
    <p class="viz-title">图 7.1　两查看 Pocock 试验：naive、z 分数排序与分阶段排序</p>
    <p class="viz-sub">固定边界 $c=2.18$，$t_1=.5$，$t_2=1$。拖动最终 z 分数，观察三条 p 值曲线。书中例 7.2 的 .018 是 z 分数排序；分阶段排序为 .0218。<strong>教学构造，曲线由浏览器内数值积分实时计算。</strong></p>
  </div>
  <div class="viz-body">
    <div class="viz-controls">
      <div class="ctl" style="flex-direction:row;flex-wrap:wrap;align-items:center;gap:10px">
        <label for="v7-z" style="font-size:13px;color:var(--ink-2)">最终查看的 $Z(1)$</label>
        <input id="v7-z" type="range" min="1.60" max="3.40" step="0.01" value="2.30" style="flex:1;min-width:180px;max-width:300px">
        <output id="v7-z-out" style="font-variant-numeric:tabular-nums;font-size:13px;color:var(--ink)">2.30</output>
      </div>
      <div class="ctl" style="flex-direction:row;flex-wrap:wrap;gap:6px">
        <button type="button" class="viz-btn" data-z="2.30">书中例：2.30</button>
        <button type="button" class="viz-btn" data-z="2.18">边界：2.18</button>
        <button type="button" class="viz-btn" data-z="1.50">练习：1.50</button>
        <button type="button" class="viz-btn" data-z="3.00">更极端：3.00</button>
      </div>
    </div>
    <p class="viz-scroll-hint">窄屏可左右滑动查看完整图</p>
    <div id="v7-chart" class="chart-scroll"></div>
    <div class="viz-readout prose" id="v7-readout"></div>
    <div class="viz-legend">
      <span class="item"><span class="swatch" style="background:var(--series-1)"></span>分阶段排序</span>
      <span class="item"><span class="swatch" style="background:var(--series-2)"></span>z 分数排序</span>
      <span class="item"><span class="swatch" style="background:var(--series-3)"></span>naive</span>
      <span class="item"><span class="swatch" style="background:var(--danger)"></span>当前 z</span>
    </div>
  </div>
</div>
<script>
(function () {
  const C = 2.18;
  const RHO = Math.SQRT1_2;
  const S = Math.sqrt(1 - RHO * RHO);
  const phi = function (x) { return Math.exp(-x * x / 2) / Math.sqrt(2 * Math.PI); };
  const Phi = function (x) { return Monitor.pnorm(x); };

  // P(Z1 < a, Z2 < b) for corr RHO, by integrating over Z1.
  function biv(a, b) {
    const n = 401;
    const lo = -8.5;
    const hi = a;
    const h = (hi - lo) / (n - 1);
    const xs = new Array(n);
    const ys = new Array(n);
    for (let i = 0; i < n; i++) {
      const x = lo + i * h;
      xs[i] = x;
      ys[i] = phi(x) * Phi((b - RHO * x) / S);
    }
    return Monitor.simpson(ys, xs);
  }
  function pStage(z) { return 1 - biv(C, z); }
  function pZ(z) {
    if (z <= C) return 1 - biv(C, C);
    return (1 - Phi(z)) + (Phi(C) - biv(C, z));
  }
  function pNaive(z) { return 1 - Phi(z); }

  const slider = document.getElementById("v7-z");
  const out = document.getElementById("v7-z-out");
  const readout = document.getElementById("v7-readout");

  function draw() {
    const z = Number(slider.value);
    out.textContent = z.toFixed(2);
    const ps = pStage(z), pz = pZ(z), pn = pNaive(z);

    const xs = [];
    for (let i = 0; i <= 180; i++) xs.push(1.6 + (3.4 - 1.6) * i / 180);
    const sCurve = xs.map(function (x) { return [x, pStage(x)]; });
    const zCurve = xs.map(function (x) { return [x, pZ(x)]; });
    const nCurve = xs.map(function (x) { return [x, pNaive(x)]; });

    const cs = new Monitor.Chart(document.getElementById("v7-chart"), {
      height: 330,
      margin: { top: 18, right: 22, bottom: 48, left: 64 },
      xLabel: "最终查看的 z 分数 Z(1)",
      yLabel: "单侧 p 值",
      xDomain: [1.6, 3.4], yDomain: [0, 0.085],
      xTicks: 7, yTicks: 5,
      yFormat: function (v) { return v.toFixed(2); },
      xFormat: function (v) { return v.toFixed(1); },
    });
    cs.setScales([1.6, 3.4], [0, 0.085]).axes();
    cs.hline(0.025, { color: "var(--line-strong)", dash: "4 4", label: "α = .025" });
    cs.line(nCurve, { color: "var(--series-3)", width: 2, dash: "6 4" });
    cs.line(zCurve, { color: "var(--series-2)", width: 2.4 });
    cs.line(sCurve, { color: "var(--series-1)", width: 2.8 });
    cs.vline(z, { color: "var(--danger)", dash: "4 4" });
    cs.dots([[z, pn]], { color: "var(--series-3)", r: 4.5 });
    cs.dots([[z, pz]], { color: "var(--series-2)", r: 4.5 });
    cs.dots([[z, ps]], { color: "var(--series-1)", r: 4.5 });

    const lines = [];
    lines.push('<p><span class="k">当前</span> $Z(1)=' + z.toFixed(2) + '$；naive $p=' + pn.toFixed(4) + '$，z 分数排序 $p=' + pz.toFixed(4) + '$，分阶段排序 $p=' + ps.toFixed(4) + '$。</p>');
    if (Math.abs(z - 2.30) < 0.005) {
      lines.push('<p class="note">这正是书中例 7.2：z 分数排序 .0179（书中 .018），分阶段排序 .0218。书中 .018 对应的是前者。</p>');
    } else if (Math.abs(z - 1.50) < 0.005) {
      lines.push('<p class="note">这是书中练习：最终 $Z(1)=1.50$ 低于边界 2.18，试验不会停止。分阶段 p 值 .0719；z 分数排序却给出约 .025，因为它把“第一次查看越界”的整个拒绝域都算作至少同样极端——这就是 7.3 节的不一致。</p>');
    } else if (z < C) {
      lines.push('<p class="note">$Z(1)<2.18$：试验不会在最终查看停止。z 分数排序的 p 值停在 .025 附近，与“没有越界”矛盾；分阶段 p 值大于 .025。</p>');
    } else {
      lines.push('<p class="note">$Z(1)\ge2.18$：三种 p 值都小于 .025。分阶段 p 值最大，因为它把早停视为更强的证据；随着 $z$ 增大，它趋近于第一次查看越界的概率 $1-\Phi(2.18)=.0146$，而不是 0。</p>');
    }
    readout.innerHTML = lines.join("");
  }

  slider.addEventListener("input", draw);
  for (const btn of document.querySelectorAll("[data-z]")) {
    btn.addEventListener("click", function () {
      slider.value = btn.getAttribute("data-z");
      draw();
    });
  }
  (window.__viz = window.__viz || []).push(draw);
})();
</script>
```

读图要点：

1. 在 $z=2.30$ 处，naive 为 .0107，z 分数排序为 .0179，分阶段排序为 .0218。naive 最小，最“乐观”；分阶段最大，最“保守”。
2. 在 $z=2.18$ 处，分阶段与 z 分数排序都等于 .025，naive 为 .0146。边界刚好被越过时，校正 p 值恰好等于 $\alpha$；naive 却已经小于 $\alpha$。
3. 在 $z=1.50$ 处，分阶段 p 值为 .0719，z 分数排序约为 .025。后者与“没有越界”矛盾，是 7.3 节性质 2 的反例。
4. 当 $z\to\infty$，分阶段 p 值趋于 .0146，而不是 0。这是因为分阶段排序认为“第一次查看就以 2.18 越界”比“最终查看得到巨大 z”更极端；只要最终查看停止，p 值就至少包含第一次查看越界的概率。

---

## 7.4 置信区间

### 固定样本的构造

不设监测时，求置信区间的一种做法如下。观测到 $Z=z_{\mathrm{obs}}$ 后，确定 $\theta_L$ 使得

$$
P_{\theta_L}(Z\ge z_{\mathrm{obs}})=\alpha/2.
$$

这导出

$$
\frac{\hat{\theta}-\theta_L}{\{\operatorname{var}(\hat{\theta})\}^{1/2}}=z_{\alpha/2},
\qquad
\theta_L=\hat{\theta}-z_{\alpha/2}\{\operatorname{var}(\hat{\theta})\}^{1/2}.
$$

类似地，确定 $\theta_U$ 使得

$$
P_{\theta_U}(Z<z_{\mathrm{obs}})=\alpha/2,
\qquad
\theta_U=\hat{\theta}+z_{\alpha/2}\{\operatorname{var}(\hat{\theta})\}^{1/2}.
$$

置信区间为 $(\theta_L,\theta_U)$。这个方法的道理是：若真实 $\theta<\theta_L$，那么观察到这么极端的 $z_{\mathrm{obs}}$ 的概率小于 $\alpha/2$；若真实 $\theta>\theta_U$，观察到这么不极端的 $z_{\mathrm{obs}}$ 的概率也小于 $\alpha/2$。因此区间覆盖真值的概率为 $1-\alpha$。

等价地，可以把它看作检验反演：构造检验 $\theta=\theta_L$ 对 $\theta>\theta_L$ 的统计量 $Z(\theta_L)=(\hat{\theta}-\theta_L)/\hat{\sigma}_{\hat{\theta}_L}$，令其等于 $z_{\alpha/2}$，解出 $\theta_L$；对 $\theta_U$ 同理。两种做法在固定样本下给出同一区间。

### 监测情形的构造

观测到 $(\tau_{\mathrm{obs}},z_{\mathrm{obs}})$ 后，选择 $\theta_L$ 使得

$$
P_{\theta_L}\{(\tau,Z(\tau))\succeq(\tau_{\mathrm{obs}},z_{\mathrm{obs}})\}=\alpha/2,
\tag{7.16}
$$

其中 $\succeq$ 是分阶段排序。类似地，选择 $\theta_U$ 使得

$$
P_{\theta_U}\{(\tau,Z(\tau))\preceq(\tau_{\mathrm{obs}},z_{\mathrm{obs}})\}=\alpha/2,
$$

等价地，

$$
P_{\theta_U}\{(\tau,Z(\tau))\succeq(\tau_{\mathrm{obs}},z_{\mathrm{obs}})\}=1-\alpha/2.
\tag{7.17}
$$

这里 $(τ,Z(τ))$ 是与检验 $\theta=0$ 相联系的 z 统计量与停止时间。

这个提法隐含一个前提：对分阶段排序，$\Pr\{(\tau,Z(\tau))\succeq(t,z)\}$ 是 $\theta$ 的增函数。这一单调性成立，因为漂移为 $\theta_2$ 的布朗运动可以由漂移为 $\theta_1<\theta_2$ 的布朗运动加上非负量 $(\theta_2-\theta_1)t$ 得到：

$$
B_{\theta_2}(t)=B_{\theta_1}(t)+(\theta_2-\theta_1)t.
$$

若 $(\tau,Z(\tau))\succeq(t,z)$ 对漂移 $\theta_1$ 成立，那么对 $B(t)+(\theta_2-\theta_1)t$ 也必然成立。因此尾部概率随 $\theta$ 单调增加，方程 (7.16)/(7.17) 有唯一解。

把这种方法看作检验反演：若一开始检验的是 $\theta=\theta_L$，边界会不同于检验 $\theta=0$ 时的边界，停止时间也可能不同。但分阶段排序的单调性意味着，我们可以把实际使用的边界重新解释为“检验 $\theta=\theta_L$ 对 $\theta>\theta_L$”以及“检验 $\theta=\theta_U$ 对 $\theta<\theta_U$”的检验。于是两种构造等价。

<div class="box key">
<div class="box-title">置信区间与 p 值的关系</div>
<p>分阶段置信区间是分阶段 p 值的反演：$\theta_0$ 落在 95% 置信区间内，当且仅当检验 $\theta=\theta_0$ 的分阶段双侧 p 值大于 .05。这与固定样本的“区间包含 $\theta_0$ 等价于不拒绝 $\theta_0$”完全平行。因此，7.3 节的性质 2（p 值与边界一致）也保证了置信区间与检验的一致。</p>
</div>

### 例 7.6 的区间

前面已算出 $\theta_L=-1.555$、$\theta_U=2.366$，$\delta$ 的区间为 $(-.072,.109)$。这里补充两点：

1. 构造区间时<strong>不</strong>假定 $p_T=p_C$；只有在检验 $p_T=p_C=0$ 时才作这一假定。式 (7.15) 的分母使用各自的 $\hat{p}$，不是合并比例。
2. 区间很宽，说明这项试验的信息量不足以精确估计效应；p 值 .69 与区间跨 0 是一致的。

### 例 7.7 的区间

$\theta$ 的区间为 $(1.134,6.211)$，$\delta$ 的区间为 $(.544,2.981)$。注意 $\theta$ 的区间不含 0，与双侧 p 值 .005 一致；$\delta$ 的区间也不含 0，说明新饮食的减重效果在统计上显著。但区间的下限只有约 0.54 kg，临床上是否重要需要另行判断。

### 例 7.8：置信区间可能排除 MLE

用分阶段排序构造置信区间有一个古怪之处：在某些极端情形下，区间可能把 MLE $B(\tau)/\tau$ 排除在外（Rosner–Tsiatis，1988）。

设一项两次查看的试验，单侧 $\alpha=.025$，在 $t=.5$ 与 $t=1$ 使用 Pocock z 分数边界 $c=2.18$。试验在第二次查看停止，$Z(1)=z_{\mathrm{obs}}$ 非常大。至少与观察结果 $(\tau=1,Z(1)=z_{\mathrm{obs}})$ 一样极端的集合为

$$
\{\tau=.5,\ Z(.5)\ge2.18\}\cup\{\tau=1,\ Z(1)\ge z_{\mathrm{obs}}\}.
$$

95% 置信区间的上限 $\theta_U$ 由

$$
P_\theta(Z(1/2)\ge2.18)+P_\theta(\tau=1\ \cap\ Z(1)\ge z_{\mathrm{obs}})=.975
\tag{7.18}
$$

解出，需要数值积分。不做数值积分也能得到 $\theta_U$ 的一个上界：只取第一项，

$$
P_\theta(Z(1/2)\ge2.18)=.975.
$$

把 $Z(1/2)\ge2.18$ 写成 $B(1/2)\ge2.18\sqrt{1/2}$，则

$$
.975=1-\Phi\left(\frac{2.18\sqrt{1/2}-(1/2)\theta}{\sqrt{1/2}}\right)
=1-\Phi\left(2.18-\sqrt{1/2}\,\theta\right).
$$

因此

$$
\Phi\left(2.18-\sqrt{1/2}\,\theta\right)=.025,
$$

$$
2.18-\sqrt{1/2}\,\theta=\Phi^{-1}(.025)=-1.96,
$$

$$
\theta=(2.18+1.96)\sqrt{2}=5.855.
\tag{7.19}
$$

所以，不论最终 z 分数多大，置信区间上限都不会超过 $5.855$。由于 MLE 为 $B(1)/1=Z(1)=z_{\mathrm{obs}}$，若 $z_{\mathrm{obs}}>5.855$，区间必然排除 MLE。

书中随后说 $\theta_U$ “其实与 5.885 十分接近”，这里的 5.885 应为 5.855（见“原书问题记录”）。当 $z_{\mathrm{obs}}=6$ 时，数值解给出

$$
(\theta_L,\theta_U)=(0.311,\ 5.850),
$$

确实排除了 MLE 6。为什么 $\theta_U$ 如此接近上界？因为 (7.18) 的第二项在 $z_{\mathrm{obs}}$ 很大时几乎为 0，$\theta_U$ 主要由第一项决定；第一项的上界正是 5.855。

例 7.8 相当极端：第一阶段的 z 分数必须落在 2.18 之内，第二阶段的 z 分数又必须接近 6。这种结果的概率微乎其微。若降低置信水平，不那么极端的 z 分数也可能产生排除 MLE 的区间。Rosner 与 Tsiatis（1988）给出一个 90% 置信区间、五次查看、双侧 $\alpha=.05$ 的 Pocock 边界例子：当第五次查看的 z 分数为 2 时，90% 区间就把 MLE 排除在外。

<div class="box">
<div class="box-title">教学补充：区间排除 MLE 不是“错误”</div>
<p>固定样本的 Wald 区间总以 MLE 为中心，所以“区间不含 MLE”看起来很奇怪。但分阶段区间不是 Wald 区间，它是<strong>检验反演</strong>的结果：区间包含 $\theta_0$ 当且仅当检验 $\theta=\theta_0$ 不拒绝。MLE 本身在提前停止时向上偏，所以它落在区间之外并不矛盾；相反，它提醒我们 MLE 不是“真值的最佳猜测”。7.5 节会给出偏倚校正与中位数无偏估计。</p>
</div>

---

## 7.5 估计

### MLE 的向上偏

成组序贯试验之后估计漂移参数 $\theta$ 是有问题的，因为可能恰好碰上“随机偏高”的结果而停止。考虑两次查看的单侧检验。若不论期中结果如何都继续到试验结束，那么

$$
\hat{\theta}(t_1)=\frac{B(t_1)}{t_1},\qquad
\hat{\theta}(1)=\frac{B(1)}{1}
$$

都是 $\theta$ 的无偏估计。然而一旦进行监测，当 $\hat{\theta}(t_1)$ 足够大时我们就会提前停止。显然 $\hat{\theta}(t_1)$ 会倾向于高估 $\theta$。7.7 节对任意查看次数给出证明：在一侧停止的设定下，

$$
E\{\hat{\theta}\}=E\left\{\frac{B(\tau)}{\tau}\right\}\ge\theta.
\tag{7.20}
$$

直觉是：停止规则 preferentially selects 那些增量特别大的路径；$\tau$ 越小，$1/\tau$ 越大，MLE 被放大得越厉害。这不是小样本现象；即使总信息量很大，只要查看次数固定、停止规则固定，偏倚仍然存在（通常随信息量增加而减小，但不会自动消失）。

### Whitehead 偏倚校正

怎样把 MLE 调整成无偏的？设对每个 $\theta$，我们知道漂移真值为 $\theta$ 时 MLE 的偏倚

$$
\beta(\theta)=E_\theta(\hat{\theta})-\theta,
\qquad
E(\hat{\theta})=\theta+\beta(\theta).
\tag{7.9}
$$

矩法途径是把 (7.9) 左端的 $\hat{\theta}$ 替换为它的期望，寻找 $\tilde{\theta}$ 使得

$$
\hat{\theta}=\tilde{\theta}+\beta(\tilde{\theta}).
\tag{7.10}
$$

Whitehead（1997）建议迭代求解：从 MLE 出发，

$$
\tilde{\theta}_0=\frac{B(\tau)}{\tau},
\qquad
\tilde{\theta}_{i+1}=\tilde{\theta}_0-\beta(\tilde{\theta}_i).
\tag{7.11}
$$

若 $\tilde{\theta}_i\to\theta_*$，则

$$
\theta_*=\tilde{\theta}_0-\beta(\theta_*),
\qquad
\tilde{\theta}_0=\theta_*+\beta(\theta_*),
\tag{7.12}
$$

即 $\theta_*$ 是 (7.10) 的解。

实际中 $\beta(\theta)$ 往往没有解析式，需要模拟估计。例 7.9 给出一个完整的模拟流程。

#### 例 7.9：舒张压试验的偏倚校正

一项比较两种饮食对舒张压（DBP）变化的试验，使用 t 检验，计划在每组 30、50、80、140、200 例评估后查看。信息分数为

$$
t_1=.15,\quad t_2=.25,\quad t_3=.40,\quad t_4=.70,\quad t_5=1.
$$

使用 O'Brien–Fleming 型消耗函数，得到 B 值与 z 分数边界（原书表 7.3；译本正文未列出具体数值，本讲不重复）。假设前三次查看的 B 值为

$$
B(.15)=1.00,\qquad B(.25)=1.40,\qquad B(.40)=2.20.
$$

第三次查看越过边界，MLE 为

$$
\hat{\theta}=\frac{B(.40)}{.40}=\frac{2.20}{.40}=5.50.
$$

漂移与自然参数 $\delta=\mu_T-\mu_C$ 的关系为

$$
\theta=\frac{\delta}{\sqrt{2\sigma^2/N}},\qquad
\delta=\theta\sqrt{\frac{2\sigma^2}{N}},
$$

其中 $N=200$。代入合并标准差 $\hat{\sigma}=5.00$，得

$$
\delta=5.50\sqrt{\frac{2\times25}{200}}=5.50\times.5=2.75\ \text{mm Hg}.
$$

为估计 MLE 的偏倚，生成 10,000 个五维布朗向量，漂移为 0，每个代表一次原假设下的试验。向每个向量加上 $5.5(t_1,\ldots,t_5)$，模拟漂移为 5.5 的试验；使用与实际试验相同的边界，计算每次模拟的 $(\tau_{*i},B_{*i})$、$\theta_{*i}=B_{*i}/\tau_{*i}$，以及偏倚 $\theta_{*i}-5.5$。10,000 个偏倚的平均给出 $\hat{\beta}(5.5)$。设

$$
\hat{\beta}(5.5)=0.30.
$$

则

$$
\tilde{\theta}_1=5.50-0.30=5.20.
$$

下一步不需要重新生成随机数：仍用原来那 10,000 个零漂移向量，这次加上 $5.2(t_1,\ldots,t_5)$，用同样的边界计算 MLE 与偏倚，平均得到 $\hat{\beta}(5.2)$。设

$$
\hat{\beta}(5.2)=0.20,
\qquad
\tilde{\theta}_2=5.50-0.20=5.30.
$$

继续迭代，直到相邻两次的估计几乎不变。书中报告的收敛值为

$$
\tilde{\theta}=5.17,
\qquad
\tilde{\delta}=5.17\times.5=2.59\ \text{mm Hg}.
$$

与 MLE 的 5.50（$\delta=2.75$）相比，偏倚校正把效应估计下调了约 6%。

| 步骤 | 漂移估计 | 说明 |
|---|---|---|
| MLE | 5.50 | $B(.40)/.40$ |
| 1 | 5.20 | $5.50-\hat{\beta}(5.50)=5.50-.30$ |
| 2 | 5.30 | $5.50-\hat{\beta}(5.20)=5.50-.20$ |
| 收敛 | 5.17 | 书中报告值；对应 $\delta=2.59$ |

<p class="muted">表 7.5（据原书例 7.9 重排；中间步骤的 $\hat{\beta}(5.30)$ 未在书中给出，表中只列已给数值与最终收敛值）。</p>

### Kim 的中位数无偏估计

当然，没有理由假定这个基于 MLE 的偏倚校正估计一定是最优的。Kim（1989）的中位数无偏估计与 p 值、置信区间的联系更直接：确定 $\theta_{0.50}$，使得检验

$$
\theta=\theta_{0.50}\quad\text{对}\quad\theta>\theta_{0.50}
$$

的单侧 p 值为 .50。也就是说，$\theta_{0.50}$ 是“观察到当前结果或更极端结果的概率恰好一半”的参数值；它是 $\theta$ 的中位数无偏估计。

有趣的是，例 7.9 中 $\theta$ 的中位数无偏估计正是 MLE 5.5。这并不是普遍规律；它取决于停止时的 $(\tau,B(\tau))$ 与边界。Kim 估计的优点是它与 p 值、置信区间使用同一套排序，因而与 7.4 节的区间自然一致；缺点是计算需要反复求 p 值，通常需要数值搜索。

### 最小方差无偏估计与 Emerson–Fleming 估计

最后寻找 $\theta$ 的最小方差无偏估计。对任意无偏估计 $\hat{\theta}$（未必基于充分统计量），可以通过计算它关于充分统计量 $(\tau,B(\tau))$ 的条件期望来改进：

$$
\tilde{\theta}=E\{\hat{\theta}\mid(\tau,B(\tau))\}.
$$

由常见的方差分解，

$$
\begin{aligned}
\operatorname{var}(\hat{\theta})
&=E(\hat{\theta}-\tilde{\theta}+\tilde{\theta}-\theta)^2\\
&=E(\hat{\theta}-\tilde{\theta})^2+\operatorname{var}(\tilde{\theta})
+2E\{(\hat{\theta}-\tilde{\theta})(\tilde{\theta}-\theta)\}\\
&=E(\hat{\theta}-\tilde{\theta})^2+\operatorname{var}(\tilde{\theta})\\
&\ge\operatorname{var}(\tilde{\theta}).
\end{aligned}
\tag{7.21}
$$

第三行成立是因为交叉项为零：给定 $(\tau,B(\tau))$，$\tilde{\theta}-\theta$ 是常数，可以提出条件期望，而

$$
E\{\hat{\theta}-\tilde{\theta}\mid(\tau,B(\tau))\}=\tilde{\theta}-\tilde{\theta}=0.
$$

Emerson 与 Fleming（1990）用这个思路改进第一阶段的 MLE：

$$
\tilde{\theta}=E\left\{\frac{B(t_1)}{t_1}\ \middle|\ (\tau,B(\tau))\right\}.
\tag{7.22}
$$

他们曾声称这是 $\theta$ 的 MVUE。若 $(\tau,B(\tau))$ 是完全的，这个说法成立；但 7.1 节已经证明它不是完全的。Liu 与 Hall（1999）进一步证明：在成组序贯设定下，<strong>不存在 MVUE</strong>。因此 Emerson–Fleming 估计量不是 MVUE。

尽管如此，它仍然很有吸引力。只有第一阶段的数据一定被观测到；单阶段设计的最优估计就是 MLE $\hat{\theta}_1=B(t_1)/t_1$。因此，$E\{\hat{\theta}_1\mid(\tau,B(\tau))\}$ 似乎在某种意义上是“最不依赖未来”的估计。Liu 与 Hall 把这一想法形式化，考虑<strong>截断自适应无偏估计量</strong>：给定 $(\tau=t_j,B(\tau)=b)$ 时，其取值不依赖未来查看的次数与时点。他们证明，充分统计量的无偏函数中只有一个具有截断自适应性，因此存在唯一的最小方差截断自适应无偏估计量——正是 Emerson–Fleming 的 (7.22)。由于 $(\tau,B(\tau))$ 是充分的，这个条件期望不依赖 $\theta$，可以在 $\theta=0$ 下计算。

两次查看时，若试验在第二次查看停止，$B(t_2)=b_2$，则

$$
\psi(t_2,b_2)
=E\left\{\frac{B(t_1)}{t_1}\ \middle|\ \tau=t_2,\ B(t_2)=b_2\right\}.
$$

给定 $(\tau=t_2,B(t_2)=b_2)$，$B(t_1)$ 的条件密度为

$$
\frac{\phi_{t_1}(b_1)\phi_{t_2-t_1}(b_2-b_1)}{f_0(t_2,b_2)},
\qquad b_1<c_1\sqrt{t_1},
$$

其中 $\phi_t$ 是均值为 0、方差为 $t$ 的正态密度，$f_0$ 是 $(\tau=t_2,B(t_2)=b_2)$ 的密度，$c_1\sqrt{t_1}$ 是 B 值边界。因此

$$
\psi(t_2,b_2)
=\frac{\int_{-\infty}^{c_1\sqrt{t_1}}(b_1/t_1)\phi_{t_1}(b_1)\phi_{t_2-t_1}(b_2-b_1)\,db_1}
{f_0(t_2,b_2)}.
\tag{7.23}
$$

经化简可得闭式（原书给出），但本讲不展开；重要的是它的含义：<strong>用第一阶段的无偏估计作为起点，对“停止时我们看到的信息”取条件期望</strong>。这既利用了第一阶段一定被观测到的事实，又避免了未来查看计划的影响。

| 估计量 | 性质 | 备注 |
|---|---|---|
| MLE $\hat{\theta}=B(\tau)/\tau$ | 有偏，通常向上 | 简单，但不校正停止偏倚 |
| Whitehead $\tilde{\theta}$ | 近似无偏（矩法） | 需要模拟或解析 $\beta(\theta)$ |
| Kim $\theta_{0.50}$ | 中位数无偏 | 与 p 值/区间同排序 |
| Emerson–Fleming $\tilde{\theta}=E\{\hat{\theta}_1\mid(\tau,B(\tau))\}$ | 最小方差截断自适应无偏 | 不是 MVUE；MVUE 不存在 |

<p class="muted">表 7.6（据原书 7.5 节整理）。</p>

<div class="box key">
<div class="box-title">该报告哪个估计？</div>
<p>本书没有给出“唯一正确”的点估计，因为不同估计对应不同的最优性准则。实践上，至少应报告<strong>偏倚校正后的估计</strong>（Whitehead 或 Kim）与<strong>分阶段置信区间</strong>，并说明使用的排序与边界。只报告 MLE 会系统性地夸大效应；只报告 naive p 值会夸大证据。两者都是提前停止试验在文献中被批评的主要原因。</p>
</div>

---

## 7.6 小结

第 7 章处理的是“停止之后怎么办”。核心结论可以压缩成五条：

- <strong>充分统计量是 $(\tau,B(\tau))$</strong>，但它在成组序贯设定下<strong>不是完全的</strong>；因此无偏估计不唯一，MVUE 不存在。
- <strong>p 值不唯一</strong>。B 值、z 分数、MLE、分阶段四种排序给出不同答案；没有一种排序在所有备择下都最优。
- <strong>分阶段排序是作者的首选</strong>：它均匀分布、与边界一致、不依赖未来查看、第一次查看退化为固定样本。其余三种只满足均匀性。
- <strong>置信区间由分阶段排序反演</strong>：解 $P_{\theta_L}\{(\tau,Z)\succeq(\tau_{\mathrm{obs}},z_{\mathrm{obs}})\}=\alpha/2$ 与 $P_{\theta_U}\{\cdots\}=1-\alpha/2$。区间可能排除 MLE，这不是错误，而是 MLE 有偏的提醒。
- <strong>MLE 向上偏</strong>；Whitehead 迭代、Kim 中位数无偏、Emerson–Fleming 截断自适应估计是三种校正思路。EF 不是 MVUE，但在截断自适应类中最优。

一句话：<strong>停止后的推断不是“再算一个 p 值”，而是“先选排序，再统一地算 p 值、区间与估计”</strong>。

---

## 7.7 附录：MLE 向上偏的证明

本节证明单侧停止设定下 $E\{B(\tau)/\tau\}\ge\theta$。把 MLE 与真值之差写成增量之和：

$$
\begin{aligned}
\frac{B(\tau)}{\tau}-\theta
&=\sum_{i=1}^{k}\frac{1}{\tau}
\{B(t_i)-B(t_{i-1})-\theta(t_i-t_{i-1})\}I(\tau\ge i)\\
&=\sum_{i=1}^{k}\frac{1}{\tau}Y_i I(\tau\ge i),
\end{aligned}
\tag{7.24}
$$

其中

$$
Y_i=B(t_i)-B(t_{i-1})-\theta(t_i-t_{i-1}),
\qquad E(Y_i)=0.
$$

偏倚是 (7.24) 的期望。为求第 $i$ 项的期望，先计算它关于

$$
\mathcal{F}_{-i}=B(t_1)-B(t_0),\ldots,B(t_{i-1})-B(t_{i-2}),
B(t_{i+1})-B(t_i),\ldots,B(t_k)-B(t_{k-1})
$$

的条件期望；$\mathcal{F}_{-i}$ 包含除第 $i$ 个增量以外的全部增量。注意 $I(\tau\ge i)$ 是前 $i-1$ 个增量的函数，一旦对 $\mathcal{F}_{-i}$ 取条件就成为常数。把它提出条件期望，得到

$$
I(\tau\ge i)\,E\{(1/\tau)Y_i\mid\mathcal{F}_{-i}\}.
$$

我们断言

$$
E\{(1/\tau)Y_i\mid\mathcal{F}_{-i}\}
=\operatorname{cov}(1/\tau,Y_i\mid\mathcal{F}_{-i}).
\tag{7.25}
$$

为看清这一点，先注意布朗运动的独立增量性保证 $Y_i$ 与 $\mathcal{F}_{-i}$ 独立，所以

$$
E(Y_i\mid\mathcal{F}_{-i})=E(Y_i)=0.
$$

于是

$$
\begin{aligned}
E\{(1/\tau)Y_i\mid\mathcal{F}_{-i}\}
&=E\{(1/\tau)Y_i\mid\mathcal{F}_{-i}\}
-E(1/\tau\mid\mathcal{F}_{-i})E(Y_i\mid\mathcal{F}_{-i})\\
&=\operatorname{cov}(1/\tau,Y_i\mid\mathcal{F}_{-i}).
\end{aligned}
\tag{7.26}
$$

因此，第 $i$ 项关于 $\mathcal{F}_{-i}$ 的条件期望为

$$
I(\tau\ge i)\operatorname{cov}(1/\tau,Y_i\mid\mathcal{F}_{-i}).
\tag{7.27}
$$

关键观察：固定其他增量时，$1/\tau$ 与 $Y_i$ 都是第 $i$ 个增量 $B(t_i)-B(t_{i-1})$ 的增函数。增量越大，$Y_i$ 越大；增量越大，越容易早停，$\tau$ 越小，$1/\tau$ 越大。因此

$$
\operatorname{cov}(1/\tau,Y_i\mid\mathcal{F}_{-i})\ge0
$$

以概率 1 成立。于是

$$
E\{(1/\tau)Y_i I(\tau\ge i)\}
=E\left[E\{(1/\tau)Y_i I(\tau\ge i)\mid\mathcal{F}_{-i}\}\right]\ge0.
\tag{7.28}
$$

(7.24) 右端每一项的期望都非负，所以

$$
E\left\{\frac{B(\tau)}{\tau}-\theta\right\}\ge0,
\qquad
E\left\{\frac{B(\tau)}{\tau}\right\}\ge\theta.
\tag{7.29}
$$

证毕。

<div class="box">
<div class="box-title">教学补充：证明的直观读法</div>
<p>把 $B(\tau)/\tau-\theta$ 拆成每个增量的“意外”（$Y_i$）乘以“放大因子”（$1/\tau$）。停止规则让放大因子与意外正相关：正的意外让试验更早停止，从而被更大的 $1/\tau$ 放大；负的意外让试验继续，从而被更小的 $1/\tau$ 缩小。正负不对称，期望因此为正。这就是“停止在随机高点上”的数学表达。</p>
</div>

---

## 案例与 R 复算

### 案例 7.1　例 7.1/7.3 的 p 值表

`code/chapter-07.R` 用 `mvtnorm::pmvnorm` 计算首次越界概率，复算表 7.2：

| 方法 | R 值 | 书中 |
|---|---|---|
| naive 单侧 | .001623 | .002 |
| 分阶段 | .001978 | .002 |
| B 值 | .009835 | .010 |
| z 分数 | .002771 | .003 |
| MLE | .002032 | .002 |

B 值排序的 .009835 与书中 .010 一致；分阶段 .001978 与 .002 一致。R 脚本中的 `first_cross_prob()` 把 B 尺度边界转换成 z 尺度，再算“之前未越界、当前越界”的概率；这是复算 (7.6) 的关键。

### 案例 7.2　例 7.2 的 z 分数与分阶段 p 值

| 量 | R 值 | 书中 |
|---|---|---|
| z 分数排序，$Z(1)=2.30$ | .017863 | .018 |
| 分阶段排序，$Z(1)=2.30$ | .021768 | 教学补充 |
| naive，$Z(1)=2.30$ | .010724 | .011 |
| 分阶段排序，$Z(1)=1.50$ | .071917 | 书中练习答案 |
| z 分数排序，$Z(1)=1.50$ | .024895 | 教学补充 |

R 脚本中 `zscore_p()` 的边界参数必须是 B 尺度；对 Pocock 的 z 尺度边界 $2.18$，要传入 $2.18\sqrt{t_i}$。这一点在第一版脚本里弄错过，导致 .011 而不是 .018；修正后与书中一致。这个细节值得记住：<strong>不同函数的边界尺度不同，混用会得到错误的 p 值</strong>。

### 案例 7.3　例 7.6 与例 7.7 的区间

| 量 | 例 7.6 | 例 7.7 |
|---|---|---|
| 停止信息分数 | 1 | .74 |
| 观察 z | .405 | 3.76 |
| 双侧 p | .6855（书中 .69） | .004976（书中 .005） |
| naive 双侧 p | — | .000170（书中 .0002） |
| $\theta$ 区间 | (−1.555, 2.366) | (1.134, 6.211) |
| 自然参数区间 | (−.072, .109) | (.544, 2.981) |

例 7.6 的 p 值 .69 与区间跨 0 一致；例 7.7 的 p 值 .005 与区间不含 0 一致。两个例子都说明：<strong>校正后的区间比 naive 区间宽</strong>，因为序贯监测消耗了部分信息。

### 案例 7.4　例 7.9 的偏倚校正

| 步骤 | 值 |
|---|---|
| MLE $\hat{\theta}$ | 5.50 |
| $\hat{\beta}(5.50)$ | .30 |
| $\tilde{\theta}_1$ | 5.20 |
| $\hat{\beta}(5.20)$ | .20 |
| $\tilde{\theta}_2$ | 5.30 |
| 收敛 $\tilde{\theta}$ | 5.17 |
| 自然参数 $\tilde{\delta}$ | 2.59 mm Hg |
| MLE 自然参数 | 2.75 mm Hg |

校正把效应估计从 2.75 降到 2.59 mm Hg。书中没有给出 $\hat{\beta}(5.30)$ 的具体值；表中只列已给数值与最终收敛值，不虚构中间步骤。

### 案例 7.5　与第 6 章 BHAT 的连接

BHAT 在 $t=.80$、$Z=2.82$ 停止。若按固定样本算，单侧 p 值为

$$
1-\Phi(2.82)=.0024.
$$

这个数不能直接作为 BHAT 的序贯 p 值：正确的 p 值取决于实际使用的边界、查看次数与查看时点，而第 6 章没有给出这些细节。本章的例 7.1 说明，同样是“提前停止”，校正后的 p 值可能是 naive 的数倍；例 7.4 说明，如果早期边界极高，校正前后也可能几乎一样。因此，<strong>不能笼统地说“序贯 p 值一定大很多”</strong>；必须按具体边界计算。

---

## 练习

<div class="exercise">
<div class="ex-num">练习 7.1　naive p 值为什么太小</div>
<p>例 7.1 中，$B(.6)=2.28$，$Z(.6)=2.94$。计算 naive 单侧 p 值，并解释它为什么不能作为序贯 p 值。</p>
<details><summary>展开答案</summary>
<p>$1-\Phi(2.94)=.00164$，书中舍入为 .002。它把试验当作只查看一次；实际上试验有五次查看，每次都提供越界机会。naive p 值没有计入“如果在第一、二、四、五次查看越界也会停止”的概率，因此低估了得到至少同样极端结果的概率。正确的 B 值排序 p 值为 .010，分阶段为 .002；前者是 naive 的约 6 倍。</p>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 7.2　B 值排序的求和</div>
<p>写出例 7.1 中 B 值排序 p 值的五个求和项，并说明为什么第一项是 $\Pr(B(.2)\ge2.28)$ 而不是 $\Pr(B(.2)\ge2.04)$。</p>
<details><summary>展开答案</summary>
<p>五项如 (7.6)：第一项 $\Pr(B(.2)\ge2.28)$；第二项 $\Pr(B(.2)<2.04,B(.4)\ge2.28)$；第三项 $\Pr(B(.2)<2.04,B(.4)<2.04,B(.6)\ge2.28)$；第四项在前三次未越界的前提下要求 $B(.8)\ge2.28$；第五项在前四次未越界的前提下要求 $B(1)\ge2.28$。第一项用 2.28 而不是 2.04，是因为 B 值排序的“至少同样极端”阈值是观察到的 B 值 $b_{\mathrm{obs}}=2.28$；2.04 只是实际边界，用于判断“之前是否越界”。若第一项用 2.04，会把 $B(.2)\in[2.04,2.28)$ 的路径也算进来，而这些路径在 B 值排序下并不比观察结果更极端。</p>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 7.3　$Z(1)=1.50$ 的两种 p 值</div>
<p>例 7.2 中，若 $Z(1)=1.50$，分别计算分阶段 p 值与 z 分数排序 p 值，并解释为什么后者与“没有越界”矛盾。</p>
<details><summary>展开答案</summary>
<p>分阶段：$\Pr(Z(.5)\ge2.18)+\Pr(Z(.5)<2.18,Z(1)\ge1.50)=.01463+.05729=.0719$。z 分数排序：因为 $1.50<2.18$，第一次查看的阈值取 $\max(1.50,2.18)=2.18$，第二次也取 2.18，所以 p 值等于整个拒绝域的概率，约 .025。试验在最终查看的 z 只有 1.50，远低于边界 2.18，不可能停止；但 z 分数排序仍给出约 .025 的“显著”p 值。这正是 7.3 节性质 2 的反例：z 分数排序的 p 值与边界不一致。</p>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 7.4　似然比排序的反转</div>
<p>用 (7.8) 计算 $\theta_1=1$ 与 $\theta_1=3$ 时，$(\tau=.5,Z=2.40)$ 与 $(\tau=1,Z=2.30)$ 的对数似然比，并说明为什么不存在“最佳排序”。</p>
<details><summary>展开答案</summary>
<p>$\theta_1=1$：前者 $\sqrt{.5}\times2.40-.25=1.447$，后者 $2.30-.5=1.80$，后者更令人信服。$\theta_1=3$：前者 $3\sqrt{.5}\times2.40-4.5\times.5=2.841$，后者 $3\times2.30-4.5=2.400$，前者更令人信服。排序随备择假设反转，所以没有一种排序在所有 $\theta_1$ 下最优；必须选一个准则。</p>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 7.5　三种排序的排名</div>
<p>考虑两个结果：$A=(\tau=.25,Z=3)$，$B=(\tau=1,Z=1.5)$。分别按 B 值、z 分数、MLE 排序比较 $A$ 与 $B$，并指出哪些排序认为两者“同样极端”。</p>
<details><summary>展开答案</summary>
<p>$A$ 的 $B=.25^{1/2}\times3=1.5$，$B$ 的 $B=1\times1.5=1.5$，所以 B 值排序认为两者同样极端。z 分数排序：$3>1.5$，$A$ 更极端。MLE 排序：$A$ 的 $\hat{\theta}=3/\sqrt{.25}=6$，$B$ 的 $\hat{\theta}=1.5/1=1.5$，$A$ 更极端。这个例子说明偏序允许两个方向同时成立而不相等：B 值排序下 $A\succeq B$ 且 $B\succeq A$，但 $A\ne B$。</p>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 7.6　完全性反例的期望</div>
<p>两查看情形，取 $h(t_1,b_1)=\lambda$，$h(1,b)=-\lambda g_0(t_1,b)/f_0(1,b)$。验证 $E_\theta[h(\tau,B(\tau))]=0$，并说明 $h$ 为什么是统计量。</p>
<details><summary>展开答案</summary>
<p>期望为 $\lambda P_\theta(\tau=t_1)-\lambda\int g_0(t_1,b)/f_0(1,b)\,f_\theta(1,b)\,db$。由 (7.3) 的密度比关系，$f_\theta(1,b)=e^{\theta b-\theta^2/2}f_0(1,b)$，$g_\theta(t_1,b)=e^{\theta b-\theta^2/2}g_0(t_1,b)$，所以比值 $g_0/f_0=g_\theta/f_\theta$，积分等于 $\int g_\theta(t_1,b)db=P_\theta(\tau=t_1)$，两项相消为 0。$h$ 是统计量，因为 $g_0/f_0=P_0(\tau=t_1\mid B(1)=b)/P_0(\tau=1\mid B(1)=b)$，而在“无论第一阶段结果都做到第二次查看”的试验中，$B(1)$ 充分，条件概率与 $\theta$ 无关。</p>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 7.7　置信区间上限 5.855</div>
<p>由 $P_\theta(Z(1/2)\ge2.18)=.975$ 推导例 7.8 的上限 $5.855$，并说明为什么它是 $\theta_U$ 的上界而不是精确值。</p>
<details><summary>展开答案</summary>
<p>$Z(1/2)\ge2.18\iff B(1/2)\ge2.18\sqrt{.5}$。$B(1/2)\sim N(\theta/2,1/2)$，所以概率为 $1-\Phi\{(2.18\sqrt{.5}-\theta/2)/\sqrt{.5}\}=1-\Phi(2.18-\theta/\sqrt2)$。令其等于 .975，得 $2.18-\theta/\sqrt2=-1.96$，$\theta=(2.18+1.96)\sqrt2=5.855$。这是上界，因为真正的 $\theta_U$ 满足 (7.18)，而 (7.18) 左边比 $P_\theta(Z(1/2)\ge2.18)$ 多一个非负项；要让左边达到 .975，$\theta$ 必须比只让第一项达到 .975 的值更小。因此 $\theta_U\le5.855$。</p>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 7.8　MLE 为什么向上偏</div>
<p>用两次查看的直觉解释：为什么 $E\{B(\tau)/\tau\}\ge\theta$？如果试验从不在期中停止，等式成立吗？</p>
<details><summary>展开答案</summary>
<p>若期中 $\hat{\theta}(t_1)=B(t_1)/t_1$ 很大，试验提前停止，最终报告的是被 $1/t_1$ 放大的早期估计；若期中估计不大，试验继续，最终报告的是 $B(1)$。停止规则把“大”的早期估计选进样本，把“小”的早期估计留给更长的试验，因此平均值向上偏。若从不在期中停止，$\tau=1$，$B(1)/1$ 是无偏的，等式成立。7.7 节的证明把这一直觉推广到任意查看次数。</p>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 7.9　Whitehead 迭代</div>
<p>例 7.9 中，$\hat{\theta}=5.50$，$\hat{\beta}(5.50)=.30$，$\hat{\beta}(5.20)=.20$。计算 $\tilde{\theta}_1$ 与 $\tilde{\theta}_2$，并说明迭代为什么收敛到 $\hat{\theta}=\tilde{\theta}+\beta(\tilde{\theta})$ 的解。</p>
<details><summary>展开答案</summary>
<p>$\tilde{\theta}_1=5.50-.30=5.20$；$\tilde{\theta}_2=5.50-.20=5.30$。迭代公式是 $\tilde{\theta}_{i+1}=\hat{\theta}-\beta(\tilde{\theta}_i)$。若收敛到 $\theta_*$，则 $\theta_*=\hat{\theta}-\beta(\theta_*)$，即 $\hat{\theta}=\theta_*+\beta(\theta_*)$，这正是 (7.10) 的解。书中最终收敛值为 5.17，对应 $\beta(5.17)=.33$。</p>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 7.10　概念辨析</div>
<p>判断对错并说明理由：（1）序贯试验停止后有一个唯一的 p 值；（2）分阶段 p 值依赖未来查看次数；（3）B 值排序的 p 值总比 naive p 值大；（4）置信区间一定包含 MLE；（5）$(\tau,B(\tau))$ 是完全的；（6）Emerson–Fleming 估计是 MVUE；（7）下边界是无效边界时，应无条件使用双侧 p 值；（8）若试验在第一次查看停止，分阶段 p 值等于固定样本 p 值。</p>
<details><summary>展开答案</summary>
<div>
<p>（1）错。必须选排序；四种排序给出不同 p 值。</p>
<p>（2）错。分阶段 p 值只依赖已发生的停止阶段与当前 z 分数，不依赖未来查看。</p>
<p>（3）错。例 7.4 中分阶段 p 值与 naive 几乎相同；B 值排序也不一定总比 naive 大，但在例 7.1 中确实更大。一般不能笼统断言。</p>
<p>（4）错。例 7.8 的分阶段区间排除了 MLE 6。</p>
<p>（5）错。7.1 节的两查看反例证明它不完全。</p>
<p>（6）错。$(\tau,B(\tau))$ 不完全，MVUE 不存在；EF 是最小方差截断自适应无偏估计。</p>
<p>（7）错。若下边界只是参考性的，应忽略它，计算单侧 p 值；只有当下边界有约束力时才用双侧。</p>
<p>（8）对。分阶段排序在第一次查看退化为固定样本，p 值为 $1-\Phi(z)$。</p>
</div>
</details>
</div>

---

## 英汉术语

| 英文 | 中文 | 一句话 |
|---|---|---|
| inference following stopping | 停止后推断 | 试验提前停止后的 p 值、区间与估计 |
| likelihood ratio | 似然比 | $L(\theta)/L(0)=\exp\{\theta B(\tau)-\theta^2\tau/2\}$ |
| sufficiency | 充分性 | $(\tau,B(\tau))$ 包含关于 $\theta$ 的全部信息 |
| completeness | 完全性 | 不存在非平凡零均值无偏函数 |
| complete statistic | 完全统计量 | 分布族不支撑非平凡零均值函数 |
| MLE | 极大似然估计 | $\hat{\theta}=B(\tau)/\tau$ |
| drift parameter | 漂移参数 | $\theta$，布朗运动的均值斜率 |
| B-value ordering | B 值排序 | 按 $B(\tau)$ 排序，也称得分检验排序 |
| score test ordering | 得分检验排序 | 同 B 值排序 |
| z-score ordering | z 分数排序 | 按 $Z(\tau)$ 排序，也称似然比排序 |
| likelihood ratio ordering | 似然比排序 | 同 z 分数排序 |
| MLE ordering | MLE 排序 | 按 $\hat{\theta}=B(\tau)/\tau$ 排序 |
| stagewise ordering | 分阶段排序 | 早停更极端，同阶段按 z 排序 |
| partial ordering | 偏序 | 可比但不满足反称性 |
| linear ordering | 线性排序 | 两个方向同时成立则相等 |
| stagewise p-value | 分阶段 p 值 | 前 $j-1$ 次用边界、第 $j$ 次用观测 z 的累积越界概率 |
| test inversion | 检验反演 | 由不拒绝 $\theta_0$ 的检验构造置信区间 |
| confidence interval | 置信区间 | 覆盖真值的概率为 $1-\alpha$ 的区间 |
| median unbiased estimator | 中位数无偏估计 | p 值为 .50 时对应的参数值 |
| bias correction | 偏倚校正 | Whitehead 迭代等 |
| truncation-adaptive | 截断自适应 | 估计值不依赖未来查看计划 |
| minimum variance unbiased estimator | 最小方差无偏估计 | MVUE；成组序贯下不存在 |
| naive p-value | 标称 p 值 | 未校正监测的 p 值 |
| information fraction | 信息分数 | 已积累信息占最终信息的比例 |
| stopping time | 停止时间 | $\tau$，首次越界的信息分数 |

## 易错点

1. **把 naive p 值当序贯 p 值。** 提前停止后，$1-\Phi(z)$ 忽略了多次查看的机会，通常过小。
2. **以为 p 值唯一。** 序贯情形下必须先选排序；B 值、z 分数、MLE、分阶段给出不同答案。
3. **把例 7.2 的 .018 当分阶段 p 值。** 它是 z 分数排序；同一数据的分阶段 p 值是 .0218。
4. **把“抬高边界算 I 类错误”当 p 值。** 例 7.1 的 .013 允许了被实际边界排除的路径；正确值是 .010。
5. **在查看时点不可预测时用 B 值/z 分数/MLE 排序。** 这些 p 值需要未来查看次数与时点；分阶段排序不需要。
6. **忽略下边界的性质。** 无效边界若只是参考性的，应算单侧 p 值；有约束力才算双侧。
7. **以为置信区间一定包含 MLE。** 分阶段区间由检验反演，可能排除 MLE；例 7.8 是反例。
8. **用 MLE 作为无偏效应估计。** 提前停止时 MLE 向上偏；应报告偏倚校正或中位数无偏估计。
9. **声称 Emerson–Fleming 是 MVUE。** $(\tau,B(\tau))$ 不完全，MVUE 不存在；EF 只在截断自适应类中最优。
10. **以为“刚刚越界”p 值就接近 $\alpha$。** O'Brien–Fleming 第一次查看刚刚越界时，p 值可能远小于 $\alpha$；边界高度决定一切。
11. **把期中 z 分数都塞进最终分析。** 充分统计量是 $(\tau,Z(\tau))$；一旦停止，期中 z 分数不再提供额外信息（但停止事件本身已编码在 $\tau$ 中）。
12. **认为校正 p 值一定比 naive 大很多。** 例 7.4 中两者几乎相同；差别取决于边界与停止查看。

## 原书问题记录

| # | 位置 | 问题 | 处理 |
|---|---|---|---|
| 1 | 例 7.8（印刷页 131，PDF 144） | 书中两次写 $\theta_U<5.885$，但前文推导的上界是 $5.855$，数值解也是 $5.850$ | 教程统一用 $5.855$，并在正文注明 |
| 2 | 7.5 节（印刷页 132，PDF 145） | 式 (7.12) 印成 $\tilde{\theta}_0=\theta_*=\tilde{\theta}_0+\beta(\theta_*)$，蕴含 $\beta=0$；由 $\theta_*=\tilde{\theta}_0-\beta(\theta_*)$ 应得 $\tilde{\theta}_0=\theta_*+\beta(\theta_*)$ | 教程写正确形式，并保留书中编号 (7.12) 的上下文 |
| 3 | 7.2.1 节（印刷页 118，PDF 131） | “对某个 $1=1,\ldots,5$”应为“对某个 $i=1,\ldots,5$” | 教程写 $i$ |
| 4 | 7.7 节（印刷页 136，PDF 149） | 最后一个显示公式条件在 $\mathcal{F}_{i-1}$ 上，且含 OCR 残留符号；证明应对 $\mathcal{F}_{-i}$ 取条件，再取期望 | 教程按 $\mathcal{F}_{-i}$ 重写 (7.28) |
| 5 | 7.1 节（印刷页 116，PDF 129） | 译文“对 $0;\ \mathrm{i.e.}$ 不存在非平凡的无偏估计量”语序错乱 | 教程改写为“不存在非平凡的无偏估计量来估计 0；即……” |
| 6 | 7.2.1 节（印刷页 118，PDF 131） | 例 7.2 译文“$Z(1)=2.30$”后缺句号，公式与前句粘连 | 教程补句号并拆句 |
| 7 | 7.4 节（印刷页 130，PDF 143） | 例 7.8 的集合写成 $\{\tau=0.5\}\cup\{\tau=1,Z(1)\ge z_{\mathrm{obs}}\}$，第一项省略了 $Z(.5)\ge2.18$；严格写法应为 $\{\tau=.5,Z(.5)\ge2.18\}$ | 教程补全条件 |
| 8 | 7.2.3 节（印刷页 124，PDF 137） | 双侧分阶段排序的三条件表述绕口，译文“$\tau_1<\tau_2$ 且 $z_1$ 穿越了下边界”容易被读成“早停更极端” | 教程用三条编号与文字解释，明确“晚停但穿下界”与“早停但穿上界”的情形 |
| 9 | 表 7.3（印刷页 132，PDF 145） | 译本正文未列出表 7.3 的具体边界数值 | 教程不虚构表格；只复述例 7.9 的 B 值与最终估计 |
| 10 | 7.1 节（印刷页 115，PDF 128） | 译本“由于 $h$ 的期望对一切 $\theta,(\tau,B(\tau))$ 都为零”逗号位置错乱，易读成“对一切 $\tau$” | 教程改写为“由于 $h$ 的期望对一切 $\theta$ 都为零，可见 $(\tau,B(\tau))$ 不是完全的” |

## 复习清单

- [ ] 能写出停止在 $t_j$ 的似然与似然比 (7.1)
- [ ] 能说明 $(\tau,B(\tau))$ 为什么是充分统计量
- [ ] 能写出 MLE $\hat{\theta}=B(\tau)/\tau$
- [ ] 能复述完全性的定义
- [ ] 能构造两查看的非平凡零均值函数 $h$
- [ ] 能解释 $h$ 为什么是统计量
- [ ] 能说出不完全性的三个后果
- [ ] 能复算例 7.1 的 naive、B 值、z 分数、MLE、分阶段 p 值
- [ ] 能复算例 7.2 的 z 分数 p 值 .018
- [ ] 能说明例 7.2 的分阶段 p 值 .0218 与 .018 的差别
- [ ] 能复算 $Z(1)=1.50$ 的分阶段 p 值 .0719
- [ ] 能解释 z 分数排序在 $Z(1)=1.50$ 时的不一致
- [ ] 能写出四种排序的定义
- [ ] 能解释偏序与线性排序的区别
- [ ] 能说出 p 值的四条理想性质
- [ ] 能说明为什么只有分阶段排序同时具备后三条
- [ ] 能复述例 7.5 的边界/p 值不一致
- [ ] 能用检验反演构造分阶段置信区间
- [ ] 能复算例 7.6 的 $\theta$ 与 $\delta$ 区间
- [ ] 能复算例 7.7 的 $\theta$ 与 $\delta$ 区间
- [ ] 能推导例 7.8 的上界 5.855
- [ ] 能解释区间为什么可能排除 MLE
- [ ] 能解释 MLE 向上偏的机制
- [ ] 能复述 Whitehead 迭代
- [ ] 能说明 Kim 中位数无偏估计
- [ ] 能说明 Emerson–Fleming 估计与截断自适应性
- [ ] 能解释为什么不存在 MVUE
- [ ] 能用 R 复算本章主要数值

## 下一讲

第 8 章处理“布朗运动不成立时怎么办”：当信息分数不可预测、终点事件不按比例风险发生、或统计量的联合分布偏离多元正态时，第 2–7 章的框架需要哪些修补。第 7 章留下的问题——分阶段 p 值与区间依赖 $(\tau,Z(\tau))$ 的联合分布——在第 8 章会以“分布错设定”的形式再次出现。
