# 第 2 章　通用框架

<div class="meta">
<p><strong>原书</strong>：第 2 章，印刷页 9–42（PDF 22–55）。全书最长的一章，34 页。</p>
<p><strong>定位</strong>：全书的技术枢纽。它证明：连续、二分类、生存、MLE、线性模型与混合模型，只要恰当地定义信息量，检验统计量随时间的联合分布都近似是同一条布朗运动。第 3–7 章的所有边界计算，都建立在这一章之上。</p>
<p><strong>读法</strong>：原书自己建议，第一遍先读 2.1–2.3（均值、比例、生存与三者关系），然后跳到第 3 章看条件效能；需要时再回来读 2.4–2.6 的 MLE、线性模型与混合模型。本讲按原书顺序完整覆盖，但把 2.4–2.6 标为「第二遍读」。</p>
</div>

本讲把内容分成三类：<strong>作者观点</strong>（转述原书立场）、<strong>领域共识</strong>（教科书或文献中的标准结果）、<strong>教学补充</strong>（本教程的推导、R 复算与跨章连接）。本章的数学结果大多属于领域共识；「用布朗运动统一处理」这一组织方式，是作者的核心主张。

## 学习目标

读完这一讲，你应该能够：

1. 写出连续、二分类、生存三种结局下的 $S_n$、$v_n$、$Z(t)$、$B(t)$，并说明它们为什么共享同一个联合分布。
2. 推导分解式 $Z_N=S_n/\sqrt{v_N}+(S_N-S_n)/\sqrt{v_N}$，说明两项为什么独立。
3. 写出 $B(t)=\sqrt{t}Z(t)$、$\operatorname{E}\{B(t)\}=\theta t$、$\operatorname{cov}\{B(t_i),B(t_j)\}=t_i$（$t_i\le t_j$）。
4. 写出 $Z$ 的相关结构 $\operatorname{corr}\{Z(s),Z(t)\}=\sqrt{s/t}$，并说明它为什么只依赖信息分数之比。
5. 解释信息量 $I=1/\operatorname{var}(\hat{\delta})$ 的含义，区分 $I_n$ 与 $v_n$。
6. 说明 E-过程的三条性质 E1–E3 与 S-过程的三条性质 S1–S3，并写出二者之间的转换。
7. 把 $B(t)/t$ 解释为漂移估计与「原点—$(t,B(t))$ 连线」的斜率。
8. 复述 MLE、最小方差无偏估计、完全充分统计量、线性模型与混合模型为什么都能纳入同一框架。
9. 复算例 2.2 的 B 值与累计越界概率、例 2.4 的信息分数修正、例 2.5 的混合模型信息量。
10. 说明布朗运动在什么情况下不成立：小样本、非线性漂移、随机化单位很少的社区试验。
11. 说出「大样本」在混合模型里指的是患者数，而不是每位患者的观测数。
12. 用一句话概括本章：<strong>把检验统计量除以试验结束时的标准差，时间参数换成信息分数，就得到一条带漂移的布朗运动。</strong>

## 先修检查

- <strong>多元正态与协方差</strong>：知道多元正态由均值向量与协方差矩阵决定；知道 $\operatorname{cov}(X,Y)=\operatorname{E}(XY)-\operatorname{E}(X)\operatorname{E}(Y)$。本章会反复用。
- <strong>独立增量</strong>：若 $S_n$ 是独立观测之和，则 $S_n$ 与 $S_N-S_n$ 独立（$n<N$）。这是分解式 (2.2) 的全部直觉。
- <strong>中心极限定理</strong>：独立同分布（或独立不同分布、满足正则条件）的标准化和趋于标准正态。
- <strong>logrank 检验</strong>：知道 $O_i-E_i$ 的直觉：第 $i$ 例死亡中，治疗组实际观察数与在原假设下的期望数之差。附录 I 会展开。
- <strong>极大似然</strong>：知道 MLE 的渐近正态性、Fisher 信息量 $I_n=-n\operatorname{E}[\partial^2\ln f/\partial\delta^2]$。2.4 节会复习。
- <strong>混合模型</strong>：知道固定效应、随机效应、患者特异性截距与斜率。2.6.2 节会用到；不熟可以先跳过，第二遍再读。

---

## 2.1 假设检验：检验统计量随时间的原假设分布

本章先处理原假设下的分布，2.2 节再处理备择假设下的估计。原书的策略是：从一个理想情形出发，逐一放松假定，看哪些假定是真正必要的。

### 2.1.1 连续结局

设想一项连续结局的试验，先假定数据是配对的。例如，同一名患者的两只眼分别接受两种治疗，或者交叉试验中同一名患者先后接受两种饮食。设 $X_i$ 与 $Y_i$ 分别为患者 $i$ 的对照与治疗观测，令

$$D_i=Y_i-X_i.$$

假定 $D_i$ 独立同分布，均值为 $\delta$、方差 $\sigma^2$ 已知。要检验 $\delta=0$。试验结束时的 z 分数是

$$Z_N=v_N^{-1/2}\sum_{i=1}^{N}D_i=\frac{S_N}{\sqrt{v_N}},\tag{2.1}$$

其中

$$S_N=\sum_{i=1}^{N}D_i,\qquad v_N=\operatorname{var}(S_N)=N\operatorname{var}(D_1).$$

当 $Z_N>z_{\alpha/2}$ 时判定治疗有益；$z_a$ 表示标准正态分布的第 $100(1-a)$ 百分位数。

现在设想在每组计划 $N$ 次观测中已评估 $n$ 次之后做一次期中分析。注意

$$Z_N=\frac{S_n+S_N-S_n}{\sqrt{v_N}}=\frac{S_n}{\sqrt{v_N}}+\frac{S_N-S_n}{\sqrt{v_N}}.\tag{2.2}$$

这是两个独立分量之和：$S_n$ 只涉及前 $n$ 个观测，$S_N-S_n$ 只涉及后 $N-n$ 个观测。原书把第一项称为 <strong>B 值</strong>：

$$B(t)=\frac{S_n}{\sqrt{v_N}},\tag{2.4}$$

并定义

$$t=\frac{v_n}{v_N}=\frac{\operatorname{var}(S_n)}{\operatorname{var}(S_N)}.\tag{2.3}$$

$t$ 称为<strong>试验分数</strong>（trial fraction），衡量试验走了多远。在配对连续结局这一简单情形下，$t=n/N$，即已评估受试者的比例；$t=0$ 与 $t=1$ 分别对应起点与终点。

把期中 z 分数记作 $Z(t)=S_n/\sqrt{v_n}$，则

$$B(t)=\frac{S_n}{\sqrt{v_N}}=\sqrt{\frac{v_n}{v_N}}\cdot\frac{S_n}{\sqrt{v_n}}=\sqrt{t}\,Z(t).\tag{2.5}$$

试验结束时 $B(1)=Z(1)=S_N/\sqrt{v_N}$，于是 (2.2) 化为

$$B(1)=B(t)+\{B(1)-B(t)\}.\tag{2.6}$$

分解式 (2.6) 表明 $B(t)$ 与 $B(1)-B(t)$ 独立：前者反映过去，后者属于未来。更一般地，取 $0=t_0<t_1<\cdots<t_k$，相邻增量

$$B(t_1)-B(t_0),\ B(t_2)-B(t_1),\ \ldots,\ B(t_k)-B(t_{k-1})$$

涉及互不重叠的和，因此相互独立。由 (2.5) 还可得，对 $t_i\le t_j$，

$$\operatorname{cov}\{B(t_i),B(t_j)\}=t_i.$$

于是 $B(t)$ 的分布具有三条性质：

- <strong>B1</strong>：$B(t_1),\ldots,B(t_k)$ 服从多元正态分布；
- <strong>B2</strong>：$\operatorname{E}\{B(t)\}=0$；
- <strong>B3</strong>：$\operatorname{cov}\{B(t_i),B(t_j)\}=t_i$，当 $t_i\le t_j$。

由 $B(t)=\sqrt{t}Z(t)$ 可得 z 分数的对应性质：

- <strong>Z1</strong>：$Z(t_1),\ldots,Z(t_k)$ 服从多元正态分布；
- <strong>Z2</strong>：$\operatorname{E}\{Z(t)\}=0$；
- <strong>Z3</strong>：$\operatorname{cov}\{Z(t_i),Z(t_j)\}=(t_i/t_j)^{1/2}$，当 $t_i\le t_j$。

注意 Z3 的推论：$\operatorname{corr}\{Z(s),Z(t)\}=\sqrt{s/t}$（$s\le t$）。两个时点的相关只取决于信息分数之比，不取决于绝对时间，也不取决于试验结束时到底有多少信息。

### 从离散网格到布朗运动

我们只在 $t=0,1/N,\ldots,1$ 这些点上定义了 $B(t)$。把定义扩充到整个单位区间的自然办法是线性插值：若 $t=\lambda(i/N)+(1-\lambda)\{(i+1)/N\}$，令

$$B_N(t)=\lambda B_N(i/N)+(1-\lambda)B_N\{(i+1)/N\}.$$

这样 $B_N(t)$ 在 $(0,1)$ 上连续，但在 $t=i/N$ 这些「尖点」不可微。$N\to\infty$ 时，不可微点越来越密；极限就是<strong>标准布朗运动</strong>：一个随机、连续、处处不可微的函数 $B(t)$，满足 B1–B3。

原书用图 2.1 展示这个过程：上面是 $N=8$ 的折线，下面是 $N$ 增大后的折线；极限情形下，路径的锯齿变得无限细密。这正是 Brown 在显微镜下看到的花粉粒运动。

<div class="box key">
<div class="box-title">全书的标准操作</div>
<p>先把涉及 $Z_N(t)$ 的概率转换成涉及 $B_N(t)=t^{1/2}Z_N(t)$ 的概率，再用布朗运动 $B(t)=\lim_{N\to\infty}B_N(t)$ 来近似。这样做的优点是：布朗运动的性质与公式已被数学家与物理学家研究得很透，可以直接借用。</p>
</div>

<strong>例 2.1</strong>（原书例 2.1）：一项比较两种眼部疗法的试验，每名志愿者随机选一只眼接受疗法 1、另一只眼接受疗法 2；结局是两眼的检查结果之差。计划 100 名患者，评估 50 名后做期中分析，配对 $t$ 统计量为 1.44。样本量足够大，可把 $t$ 统计量看作 z 分数。

试验分数 $t=50/100=0.50$，$Z(0.50)=1.44$，于是

$$B(0.50)=\sqrt{0.50}\times1.44=1.018.$$

若想求边界 $a_1,a_2$，使 $\Pr\{B(0.50)\ge a_1\}=0.01$ 且 $\Pr[\{B(0.50)\ge a_1\}\cup\{B(1)\ge a_2\}]=0.05$，就可以用布朗运动的联合分布来计算。等价地，可以求 z 分数边界 $c_1,c_2$。这正是第 4 章要系统处理的问题。

### 放松假定：哪些是真正必要的

原书逐一退让 2.1.1 节的假定：

1. <strong>差值不必正态。</strong> 即使 $D$ 不正态，增量仍独立；由中心极限定理，每个增量近似正态，因此部分和的联合分布近似多元正态。
2. <strong>方差不必已知。</strong> 只要 $v_n$ 是 $\operatorname{var}(S_n)$ 的相合估计，布朗运动仍近似成立；严格证明见 2.9.1 节。
3. <strong>观测不必配对。</strong> 下一小节的二分类情形会说明，平行组数据可以人为配对成差值。

这三条放松的共同点是：布朗运动近似只依赖「独立（或不相关）+ 增量方差可加 + 边际正态」；具体的分布形式并不重要。

### 2.1.2 二分类结局

考虑平行组试验，结局是二分类变量，例如 28 天死亡率。记 $I(A)$ 为示性函数：事件 $A$ 发生取 1，否则取 0。虽然数据不是配对差值，我们仍可把每组 $n$ 名患者时的率差看作 $S_n/n$，其中

$$S_n=\sum_{i=1}^{n}D_i,\qquad D_i=I(\text{治疗组第 }i\text{ 名患者发生事件})-I(\text{对照组第 }i\text{ 名患者发生事件}).$$

无论怎样配对治疗组与对照组的观测，所得的率差都一样。诸 $D_i$ 独立同分布，在原假设下均值为 0、方差为

$$\operatorname{var}(D_i)=2p(1-p),$$

其中 $p$ 是随机抽取一名患者发生事件的原假设概率。于是

$$v_N=\operatorname{var}(S_N)=2Np(1-p).$$

真实 $p$ 未知，计算 z 分数时用全部患者中发生事件者的样本比例代替 $p$，所得就是通常的（非配对）比例检验 z 统计量。分解式 (2.2) 仍成立；$t$ 仍化简为 $n/N$；$B(t)$ 仍近似布朗运动。

关键结论：<strong>二分类结局与连续结局的 z 分数联合分布在渐近意义下完全相同。</strong> 为连续结局设计的任何边界，对二分类结局同样有效。

<strong>例 2.2</strong>（原书例 2.2）：200 名乳腺癌患者按 1:1 随机分配，一组接受标准治疗加新治疗，另一组接受标准治疗加安慰剂；比较随机化后 3 个月内肿瘤消退的比例。期中分析在每组 50、75、100 名患者时进行，对应

$$t_1=0.50,\quad t_2=0.75,\quad t_3=1.00.$$

设比例检验的 z 分数为

$$Z(0.50)=0.55,\quad Z(0.75)=-0.20,\quad Z(1)=0.23.$$

则 B 值为

$$B(0.50)=\sqrt{0.50}(0.55)=0.389,\quad
B(0.75)=\sqrt{0.75}(-0.20)=-0.173,\quad
B(1)=0.230.$$

$Z$ 的相关矩阵为

$$
\begin{pmatrix}
1 & \sqrt{0.50/0.75} & \sqrt{0.50/1}\\
\sqrt{0.50/0.75} & 1 & \sqrt{0.75/1}\\
\sqrt{0.50/1} & \sqrt{0.75/1} & 1
\end{pmatrix}
=
\begin{pmatrix}
1 & 0.816 & 0.707\\
0.816 & 1 & 0.866\\
0.707 & 0.866 & 1
\end{pmatrix}.
$$

设上边界为 $c_1=2.963$、$c_2=2.359$、$c_3=2.014$。第一次查看越界的概率是

$$\Pr\{Z(0.50)\ge2.963\}=1-\Phi(2.963)=0.0015.$$

到第二次查看为止的累计越界概率是

$$\Pr[\{Z(0.50)\ge2.963\}\cup\{Z(0.75)\ge2.359\}]=0.0097.$$

到试验结束为止的累计越界概率是

$$\Pr[\{Z(0.50)\ge2.963\}\cup\{Z(0.75)\ge2.359\}\cup\{Z(1)\ge2.014\}]=0.025.$$

用 `mvtnorm` 复算（`code/chapter-02.R`）得到 0.0015、0.0096、0.0243；前两个与原书在四舍五入内一致，第三个比原书的 0.025 低 0.0007。差异很小，可能来自原书数值积分的精度或中间舍入；不影响方法。

<div class="box">
<div class="box-title">教学补充：为什么可以直接用相关矩阵算</div>
<p>由 Z1–Z3，$(Z(t_1),\ldots,Z(t_k))$ 是多元正态，均值 0、方差 1、相关 $\sqrt{t_i/t_j}$。因此任意「至少一次越过上边界」的概率都可以写成多元正态的尾概率，用数值积分或 mvtnorm 计算。第 4 章的 Armitage–McPherson 递推，本质上是在利用独立增量把高维积分降成一维递推。</p>
</div>

### 2.1.3 生存结局

许多试验的结局是到达某一事件的时间。为简单起见，假定事件是死亡，每人只可能发生一次；可重复事件的情形只取首次事件。用 logrank 统计量比较治疗组与对照组。暂且假定所有患者同时随机分组。

令 $N$ 表示试验结束时的死亡总数（不是每组样本量）。logrank 统计量的分子为

$$\sum_{i=1}^{N}D_i,\qquad D_i=O_i-E_i,$$

其中 $O_i$ 是「第 $i$ 例死亡发生在治疗组患者身上」的示性变量，而

$$E_i=\frac{m_{1i}}{m_{0i}+m_{1i}}$$

是在第 $i$ 例死亡发生前一瞬间，治疗组与对照组处于风险中的人数分别为 $m_{1i}$、$m_{0i}$ 时，$O_i$ 在原假设下的条件期望。以 $m_{0i},m_{1i}$ 为条件，$O_i$ 服从参数为 $E_i$ 的 Bernoulli 分布；$D_i$ 的条件均值为 0，条件方差为

$$V_i=E_i(1-E_i).$$

原书在 2.9.3 节证明：无条件地看，诸 $D_i$ 互不相关、均值为 0，方差为 $\operatorname{E}(V_i)$。因此，给定 $N$，

$$v_N=\operatorname{var}(S_N)=\sum_{i=1}^{N}\operatorname{E}(V_i).$$

logrank 统计量仍呈 (2.1) 的形式，只是 $v_N$ 换成估计 $\sum_{i=1}^{N}V_i$。

在生存情形下，试验分数应当用<strong>已发生事件的患者数</strong>定义，而不是已评估的患者数。设我们在出现 $n$ 例死亡后查看数据。若以 $N$ 和 $n$ 为条件，并按 (2.3) 定义 $t$，布朗运动的协方差结构成立。

实际困难是：期中分析时，即使确切知道试验结束时的事件数 $N$，也不知道 $v_N$。但在原假设下，

$$\operatorname{E}(V_i)=\operatorname{E}\{E_i(1-E_i)\}\approx\frac12\left(1-\frac12\right)=\frac14.$$

这个结果很漂亮：不必对生存曲线形状作任何假定，$D_i$ 的方差就近似为 $1/4$。于是 $v_N\approx N/4$，从而

$$t=\frac{v_n}{v_N}\approx\frac{n/4}{N/4}=\frac{n}{N}.$$

也就是说，对 logrank 检验，试验分数近似等于「迄今事件数 / 试验结束时预期事件数」。

<strong>例 2.3</strong>（原书例 2.3）：肺癌试验，预计 2 年内 200 例死亡，每 6 个月监测一次。前三次查看的累计死亡数为 20、50、122，估计的试验分数为

$$t_1=20/200=0.10,\quad t_2=50/200=0.25,\quad t_3=122/200=0.61.$$

logrank 统计量为 $Z(0.10)=-0.162$、$Z(0.25)=0.258$、$Z(0.61)=1.384$，于是

$$B(0.10)=-0.051,\quad B(0.25)=0.129,\quad B(0.61)=1.081.$$

在原假设下，这些 B 值的行为如同布朗运动。

假如试验结束时实际只有 190 例死亡，而不是预期的 200 例。早先各次查看的「正确」试验分数本应是

$$t_1=20/190=0.105,\quad t_2=50/190=0.263,\quad t_3=122/190=0.642.$$

这会不会改变之前的边界概率？不会。因为 $Z$ 的联合分布只通过试验分数的<strong>比值</strong>依赖于 $t$：

$$\frac{20/200}{50/200}=\frac{20/190}{50/190}=\frac{20}{50}.$$

比值与「我们以为试验结束会有多少事件」无关。因此，越过一个较早边界的正确概率仍然是 0.01。这种不变性后面还会多次出现。

<div class="box key">
<div class="box-title">生存监测的第一条实用规则</div>
<p>不要用日历时间或入组人数当时间参数。用<strong>事件数 / 预期事件数</strong>。原因：logrank 的信息量主要由事件数决定，而不是由随访人数或随访时长决定。第 6 章会把这条规则展开到交错入组与非比例风险的情形。</p>
</div>

### 2.1.4 求和情形的小结

在上述情形中，检验统计量都是独立或不相关观测之和。统一做法是：

<strong>方法 1.</strong> 把独立或不相关随机变量之和变换成 B 值：

$$B(t)=\frac{S_n}{\sqrt{v_N}},$$

时间参数取 $t=v_n/v_N$。若随机变量独立同分布，中心极限定理同时保证 $Z$ 统计量渐近标准正态、B 值的联合分布渐近布朗运动。即使独立但不同分布，结论仍成立（证明见 2.9.2 节）。

<strong>结论 2.1</strong> 设 $S_N$ 是均值为 0 的一列独立（未必同分布）随机变量之和，$n_i\to\infty$、$N\to\infty$，且 $v_{n_i}/v_N\to t_i$。则方法 1 所得 B 值的联合分布渐近于布朗运动，<strong>当且仅当</strong> z 统计量的边际分布渐近标准正态。

这个「当且仅当」很重要：布朗运动近似不是自动的；它等价于边际正态性。如果边际正态不成立（例如小样本的 $t$ 统计量），联合分布也不会是布朗运动。第 8 章会处理这种情形。

---

## 2.2 估计视角

### 2.2.1 信息量

检验「治疗效应是否为 0」只是推断的一半；我们还想估计效应有多大。因此需要 $\hat{\delta}$ 在不同期中分析之间的联合分布。

在最简单的配对情形，$\hat{\delta}=\bar D$ 是样本均值。$\hat{\delta}_1,\ldots,\hat{\delta}_k$（配对数分别为 $n_1,\ldots,n_k$）的联合分布是多元正态，边际均值为 $\delta$，协方差为

$$\operatorname{cov}(\hat{\delta}_i,\hat{\delta}_j)=\frac{\sigma^2}{n_j}=\operatorname{var}(\hat{\delta}_j),\qquad i\le j.\tag{2.9}$$

当治疗组与对照组样本量不等时，$\hat{\delta}=\bar Y_T-\bar X_C$ 不再是简单的样本均值。但我们可以问：它相当于多少个独立同分布观测的均值？

假定 $\hat{\delta}$ 表现得像 $I$ 个独立同分布观测的样本均值，这些观测均值为 $\delta$、方差为 1。则 $\operatorname{E}(\hat{\delta})=\delta$，$\operatorname{var}(\hat{\delta})=1/I$。解出

$$I=\frac{1}{\operatorname{var}(\hat{\delta})}.\tag{2.10}$$

$I$ 称为 $\hat{\delta}$ 所含的<strong>信息量</strong>。它可以解释为：若有 $I$ 个独立同分布观测，期望为 $\delta$、方差为 1，其样本均值与 $\hat{\delta}$ 具有相同的精度，那么 $I$ 就是这些观测的个数。$I$ 不必是整数。

在连续结局、两组样本量为 $n_T,n_C$ 时，

$$I=\left\{\sigma^2\left(\frac{1}{n_T}+\frac{1}{n_C}\right)\right\}^{-1}
=\frac{n_Tn_C}{(n_T+n_C)\sigma^2}.$$

$I$ 随 $\sigma^2$ 增大而减小；总样本量固定时，两组样本量越接近，$I$ 越大。

对样本均值，由 (2.9) 与 (2.10) 得

$$\operatorname{cov}(\hat{\delta}_i,\hat{\delta}_j)=\frac{1}{I_j},\qquad i\le j.\tag{2.11}$$

也就是说，两个不同时点的估计量之间的协方差，等于<strong>较晚</strong>时点信息量的倒数。

对 $\hat{\delta}=\bar Y-\bar X$，设第 $i$ 次分析时两组样本量为 $(n_{Ti},n_{Ci})$、信息量为 $I_i$，则对 $i\le j$，

$$\operatorname{cov}(\hat{\delta}_i,\hat{\delta}_j)=\operatorname{var}(\hat{\delta}_j)=\frac{1}{I_j}.\tag{2.12}$$

二分类情形完全相同：$\hat{\delta}=\hat p_T-\hat p_C$ 的信息量为

$$I=\left\{\frac{p_T(1-p_T)}{n_T}+\frac{p_C(1-p_C)}{n_C}\right\}^{-1}
=\frac{n_Tn_C}{n_Cp_T(1-p_T)+n_Tp_C(1-p_C)},$$

且 (2.11) 仍成立。

生存数据没有显而易见的估计量，但有一个藏在幕后：对每个 $i$，$(O_i-E_i)/V_i$ 是 log hazard ratio 的估计，估计方差为 $1/V_i$。按方差倒数加权合并：

$$\hat{\delta}=\frac{\sum_{r=1}^{n}V_r\{(O_r-E_r)/V_r\}}{\sum_{r=1}^{n}V_r}
=\frac{S_n}{\hat{v}_n},$$

其中 $S_n=\sum_r(O_r-E_r)$，$\hat{v}_n=\sum_{r=1}^n V_r$ 是 $v_n=\sum_r\operatorname{E}(V_r)$ 的估计。可以证明 $\hat{v}_n/n$ 收敛到常数，因此可把 $\hat{v}_n$ 当作 $v_n$：

$$\operatorname{var}(\hat{\delta})\approx v_n^{-2}\operatorname{var}(S_n)=v_n^{-2}v_n=\frac{1}{v_n}.$$

于是信息量近似为 $I=v_n$，用 $\hat{v}_n$ 估计。并且对 $I_i=v_{n_i}\le I_j=v_{n_j}$，

$$\operatorname{cov}(\hat{\delta}_i,\hat{\delta}_j)\approx\frac{1}{I_j}.\tag{2.13}$$

(2.13) 第四行用约等号，是因为此时不再假定原假设，备择假设下 $D_r$ 并不互不相关；但在局部备择（「靠近」原假设的备择）下，它们近似不相关。2.9.4 节会严格处理。

### 2.2.2 估计量小结与 E-过程

无论是 $t$ 检验、比例检验还是 logrank 检验，在 $k$ 次期中分析上算出的治疗效应估计量，其表现都像累积样本均值。为了避免每次都重复「表现得像样本均值」这一串话，Lan 与 Zucker（1993）给出了精确定义。

设 $\tau$ 是刻画试验进度的任一尺度，$\tau=0$ 为起点、$\tau=1$ 为终点。例如 $\tau$ 可以是日历比例：5 年试验的第 6 个月对应 $\tau=1/10$。设 $I(\tau)$ 为增函数，表示时点 $\tau$ 的信息量。称 $\hat{\delta}(\tau)$ 为<strong>E-过程</strong>（E 取自 estimator 或 estimation），若它至少渐近满足：

- <strong>E1</strong>：$\hat{\delta}(\tau_1),\ldots,\hat{\delta}(\tau_k)$ 服从多元正态分布；
- <strong>E2</strong>：$\operatorname{E}\{\hat{\delta}(\tau)\}=\delta$；
- <strong>E3</strong>：$\operatorname{cov}\{\hat{\delta}(\tau_i),\hat{\delta}(\tau_j)\}=\operatorname{var}\{\hat{\delta}(\tau_j)\}=1/I(\tau_j)$，当 $i\le j$。

E1–E3 正是累积样本均值的性质。原书说，更贴切的名称或许是「样本均值过程」，但「E-过程」已经通行。

原书表 2.2 把四类情形的参数、估计量、信息量与信息分数放在一起。转录如下（等样本量假定）：

| | 均值 | 比例 | 生存 | MLE |
|---|---|---|---|---|
| 参数 $\delta$ | $\mu_T-\mu_C$ | $p_T-p_C$ | $\ln(\lambda_T/\lambda_C)$ | 任意 |
| 估计量 $\hat{\delta}(\tau)$ | $\bar Y_T-\bar Y_C$ | $\hat p_T-\hat p_C$ | $\frac{\sum_i(O_i-E_i)}{\sum_i V_i}$ | MLE |
| $I(\tau)=[\operatorname{var}\{\hat{\delta}(\tau)\}]^{-1}$ | $\frac{n}{2\sigma^2}$ | $\frac{n}{2p(1-p)}$ | $\sum_i V_i$ | Fisher 信息量 |
| 信息分数 $t$ | $n/N$ | $n/N$ | $\approx n/N$ | $\approx n/N$ |
| $Z(t)$ | $\{I(\tau)\}^{1/2}\hat{\delta}(\tau)$ | 同左 | 同左 | 同左 |
| 漂移 $\theta=\operatorname{E}\{Z(1)\}$ | $\{I(1)\}^{1/2}\delta$ | 同左 | 同左 | 同左 |

注意表中「均值」一行的 $I=n/(2\sigma^2)$ 是按每组 $n$ 人、两组等样本量算的；若两组样本量不等，用上一小节的 $n_Tn_C/\{(n_T+n_C)\sigma^2\}$。

---

## 2.3 估计量、和、Z 分数与布朗运动的关系

### 2.3.1 从 E-过程到 S-过程

既然 $\hat{\delta}(\tau)$ 像 $I(\tau)$ 个独立同分布观测的样本均值，那么 $I(\tau)\hat{\delta}(\tau)$ 就应当像 $I(\tau)$ 个观测的和。记

$$S(\tau)=I(\tau)\hat{\delta}(\tau).$$

称 $S(\tau)$ 为<strong>S-过程</strong>（S 取自 sum），若它至少渐近满足：

- <strong>S1</strong>：$S(\tau_1),\ldots,S(\tau_k)$ 服从多元正态分布；
- <strong>S2</strong>：$\operatorname{E}\{S(\tau)\}=I(\tau)\delta$；
- <strong>S3</strong>：对 $\tau_i\le\tau_j$，$\operatorname{cov}\{S(\tau_i),S(\tau_j)\}=\operatorname{var}\{S(\tau_i)\}=I(\tau_i)$。

<strong>结论 2.2</strong> 若 $\hat{\delta}$ 是 $\delta$ 的无偏估计，且对一切 $\tau>0$ 有 $0<I(\tau)<\infty$，则 $\hat{\delta}$ 是 E-过程<strong>当且仅当</strong> $I(\tau)\hat{\delta}$ 是 S-过程。

为强调 $I(\tau)\hat{\delta}(\tau)$ 像 $I(\tau)$ 个随机变量之和，原书用更具提示性的记号

$$S_{I(\tau)}=I(\tau)\hat{\delta}(\tau).$$

注意：这里的 $S_{I(\tau)}$ 不一定是原始的和 $S_n$；它是按信息量缩放后的「和样对象」。在配对连续结局中，$I(\tau)\hat{\delta}=S_n/\sigma^2$，方差恰为 $I(\tau)$。

### 2.3.2 信息分数与 B 值

把方法 1 用到 S-过程：用试验结束时的「和」$S_{I(1)}$ 的标准差 $\{I(1)\}^{1/2}$ 去除当前的「和」$S_{I(\tau)}$。信息分数为

$$t=\frac{\operatorname{var}\{S_{I(\tau)}\}}{\operatorname{var}\{S_{I(1)}\}}
=\frac{I(\tau)}{I(1)},\tag{2.14}$$

B 值为

$$B(t)=\frac{I(\tau)\hat{\delta}(\tau)}{\{I(1)\}^{1/2}}.\tag{2.15}$$

式 (2.14) 称为<strong>信息分数</strong>（information fraction）或<strong>信息时间</strong>（information time）。它是试验分数的推广：试验分数只对真正的和式有定义，信息分数对 S-过程也有定义。此后原书不再使用试验分数，而统一用信息分数。

由 S3，对 $t_i=I(\tau_i)/I(1)\le t_j=I(\tau_j)/I(1)$，

$$\operatorname{cov}\{B(t_i),B(t_j)\}
=\{I(1)\}^{-1}\operatorname{cov}(S_{I(\tau_i)},S_{I(\tau_j)})
=\{I(1)\}^{-1}I(\tau_i)=t_i.$$

所以 $B(t)$ 具有布朗运动的协方差结构。均值则不同。在备择假设下，

$$\operatorname{E}\{B(t)\}
=\frac{I(\tau)\delta}{\{I(1)\}^{1/2}}
=\left[\{I(1)\}^{1/2}\delta\right]\frac{I(\tau)}{I(1)}
=\theta t,$$

其中

$$\theta=\{I(1)\}^{1/2}\delta=\operatorname{E}\{Z(1)\}$$

是试验结束时 z 分数的期望值。$B(t)$ 称为<strong>带漂移 $\theta$ 的布朗运动</strong>；标准布朗运动的漂移为 0。

### 2.3.3 三种转换与 B 值的几何意义

<strong>结论 2.3（小结）</strong> 设 $I(\tau)/I(1)$ 为信息分数。可以按如下方式把 E-过程、S-过程或 Z-过程转换成带漂移 $\theta$ 的布朗运动：

$$\text{E to B: } B(t)=\frac{I(\tau)\hat{\delta}(\tau)}{\{I(1)\}^{1/2}},$$

$$\text{S to B: } B(t)=\frac{S(\tau)}{\{I(1)\}^{1/2}},$$

$$\text{Z to B: } B(t)=t^{1/2}Z(t).$$

原书图 2.2 总结了四者关系：

```text
E-过程 δ̂(τ)  --乘以 I(τ)-->  S-过程 S(τ)
      |                              |
   除以 se(δ̂)                     除以 √I(1)
      v                              v
Z-过程 Z(t)  --乘以 √t-------->  B(t)
```

因为 $\operatorname{E}\{B(t)\}=\theta t$，所以 $B(t)/t$ 估计漂移参数 $\theta$，而 $\theta$ 是治疗效应的简单变换。几何上，$B(t)/t$ 是原点与 $(t,B(t))$ 连线的斜率。相邻两次查看的斜率是否增大，就直接反映治疗效应估计是否上升。这是第 3 章条件效能大量使用 B 值的原因。

<div class="box key">
<div class="box-title">为什么用 B 值而不是 Z 分数</div>
<p>在备择假设下，$\operatorname{E}\{B(t)\}=\theta t$ 是 $t$ 的<strong>线性</strong>函数；而 $\operatorname{E}\{Z(t)\}=\theta\sqrt{t}$ 是 $t$ 的<strong>平方根</strong>函数。看线性趋势比看平方根趋势直观得多。设定边界时仍用 Z 分数（原假设下的计算更直接），判断趋势时用 B 值。这是全书的分工。</p>
</div>

<strong>例 2.4</strong>（原书例 2.4，MLE 情形，详见 2.4 节）：一项 Holter 监测试验，计划 600 名患者，评估 200 名后信息分数估计为 $t=200/600=1/3$。设治疗效应估计 $\hat{\delta}(1/3)=0.180$，标准误 $0.153$。则

$$Z(1/3)=\frac{0.180}{0.153}=1.176,\qquad
B(1/3)=\sqrt{1/3}\times1.176=0.679.$$

若要在第一次查看用双侧 $\alpha=0.01$，临界值 $c_1=2.576$。试验结束时，若 $\hat{\delta}(1)=0.120$、标准误 $0.095$，则可以更精确地估计第一次查看的信息分数：

$$t_1=\frac{\{0.153\}^{-2}}{\{0.095\}^{-2}}=0.386,$$

而不是 $1/3$。用 $t_1=0.386$ 重新计算第二次边界，得 $c_2=2.014$。原书强调：这个修正不改变第一次查看的原假设概率（$Z$ 的边际分布不变），但会影响第二次边界的计算。

<div class="box">
<div class="box-title">教学补充：信息分数可以在试验结束后修正</div>
<p>期中分析时，我们不知道试验结束时的信息量 $I(1)$，只能用计划样本量或预期事件数估计 $t$。试验结束后，有了 $\hat{\delta}(1)$ 的标准误，可以反过来更精确地估计 $I(1)$，从而修正早先的 $t$。这对已经发生的边界概率没有影响（因为 $Z$ 的边际分布只取决于当时的信息量），但对后续边界的计算有影响。原书在例 2.4 中演示了这一点。</p>
</div>

---

## 2.4 极大似然估计

许多试验用均值差或比例差比较治疗；另一些试验用调整协变量的模型，通过极大似然估计治疗效应。协方差分析与 logistic 回归，分别是均值差与比例差的协变量调整版本。

设 $X_1,\ldots,X_n$ 是来自密度 $f(x,\delta)$ 的独立观测。要证明治疗效应的 MLE $\hat{\delta}$ 渐近是 E-过程，从而可以转换成布朗运动。

### 单一时点的渐近正态性

设 $L(\delta)$ 为对数似然函数的导数（得分函数）：

$$L(\delta)=\sum_{i=1}^{n}\frac{\partial}{\partial\delta}\ln f(X_i,\delta).$$

把对数似然在 $\hat{\delta}$ 处作泰勒展开：

$$0=L(\hat{\delta})\approx L(\delta)+L'(\delta)(\hat{\delta}-\delta)
=L(\delta)+\sum_{i=1}^{n}\frac{\partial^2}{\partial\delta^2}\{\ln f(X_i,\delta)\}(\hat{\delta}-\delta),$$

从而

$$\hat{\delta}-\delta\approx
\frac{-L(\delta)}{\sum_i(\partial^2/\partial\delta^2)\{\ln f(X_i,\delta)\}}
=\frac{\sum_i(\partial/\partial\delta)\{\ln f(X_i,\delta)\}}
{\sum_i-(\partial^2/\partial\delta^2)\{\ln f(X_i,\delta)\}}
\approx\frac{\sum_i(\partial/\partial\delta)\{\ln f(X_i,\delta)\}}{\mathcal{I}_n}.\tag{2.16}$$

最后一步把分母换成它的期望

$$\mathcal{I}_n=-n\operatorname{E}\left[\frac{\partial^2}{\partial\delta^2}\{\ln f(X,\delta)\}\right],$$

即 $X_1,\ldots,X_n$ 中的 Fisher 信息量。两边同乘 $\mathcal{I}_n$：

$$\mathcal{I}_n(\hat{\delta}-\delta)=S_n+R_n,\tag{2.17}$$

其中 $S_n=L(\delta)=\sum_i(\partial/\partial\delta)\{\ln f(X_i,\delta)\}$ 是独立同分布、均值为 0 的随机变量之和，$R_n$ 是余项。在温和条件下 $\operatorname{var}(S_n)=\mathcal{I}_n$。于是

$$\mathcal{I}_n^{1/2}(\hat{\delta}-\delta)=\frac{S_n}{\sqrt{\operatorname{var}(S_n)}}+\mathcal{I}_n^{-1/2}R_n.\tag{2.18}$$

右边第一项由中心极限定理渐近标准正态，第二项在正则条件下依概率趋于 0。因此 $\mathcal{I}_n^{1/2}(\hat{\delta}-\delta)$ 渐近标准正态；换言之，$\hat{\delta}$ 渐近正态，均值 $\delta$、方差 $1/\mathcal{I}_n$。

至少就边际意义而言，$\hat{\delta}$ 与 $\mathcal{I}_n\hat{\delta}$ 分别像 E-过程与 S-过程，信息量为 $I_n=\mathcal{I}_n$。

### 随时间监测的 MLE

式 (2.17) 表明 $\mathcal{I}_n(\hat{\delta}-\delta)$ 本质上是一个和；方法 1 提示，除以试验结束时该和的标准差 $I_N^{1/2}$，就能转换成布朗运动。设 $\hat{\delta}_i$ 是第 $i$ 次查看的 MLE，由 (2.17)：

$$\frac{\mathcal{I}_{n_i}(\hat{\delta}_i-\delta)}{I_N^{1/2}}
=\frac{S_{n_i}}{\sqrt{\operatorname{var}(S_N)}}+I_N^{-1/2}R_{n_i}.\tag{2.19}$$

令 $n_i\to\infty$、$N\to\infty$，且 $n_i/N\to t_i$。每个余项依概率趋于 0：

$$\left|I_N^{-1/2}R_{n_i}\right|
=\left(\frac{n_i}{N}\right)^{1/2}I_{n_i}^{-1/2}R_{n_i}
\to t_i^{1/2}\cdot0=0.$$

于是 $\mathcal{I}_{n_i}(\hat{\delta}_i-\delta)/I_N^{1/2}$ 渐近像 $S_{n_i}/\{\operatorname{var}(S_N)\}^{1/2}$，后者由结论 2.1 与中心极限定理渐近是标准布朗运动。注意

$$\frac{\mathcal{I}_{n_i}(\hat{\delta}_i-\delta)}{I_N^{1/2}}
=t_i^{1/2}\frac{\hat{\delta}_i-\delta}{\hat{\sigma}_{\hat{\delta}_i}}.$$

归纳为：

<strong>结论 2.4（独立同分布数据下 MLE 的布朗运动）</strong> 设 $X_j$ 独立同分布，密度为 $f(x_j;\delta)$；$\hat{\delta}_i$ 与 $\hat{\sigma}_{\hat{\delta}_i}$ 分别是评估 $n_i$ 名患者后的 MLE 及其标准误估计，$i=1,\ldots,k$。假定 $n_i\to\infty$、$N\to\infty$，且 $n_i/N\to t_i$。在与保证 MLE 边际渐近正态性相同的正则条件下，

$$t_1^{1/2}\frac{\hat{\delta}_1-\delta}{\hat{\sigma}_{\hat{\delta}_1}},\ldots,
t_k^{1/2}\frac{\hat{\delta}_k-\delta}{\hat{\sigma}_{\hat{\delta}_k}}$$

在 $t_1,\ldots,t_k$ 处具有标准布朗运动的渐近分布。等价地，B 值

$$B(t_i)=t_i^{1/2}\frac{\hat{\delta}_i}{\hat{\sigma}_{\hat{\delta}_i}}$$

近似是带漂移 $\theta=I_N^{1/2}\delta$ 的布朗运动。

推导结论 2.4 的论证也适用于独立但不同分布的 $X_i$，因为结论 2.1 不要求同分布。参数为向量时，类似结论成立（Jennison and Turnbull, 1997, 2000）。

### 例 2.4：logistic 回归

一项试验的结局是随机化后 12 周 Holter 监测上至少一次心肌缺血发作。患者在基线也做了 Holter；研究者想用 logistic 回归，按基线缺血发作次数调整 12 周结果：

$$\ln\frac{p}{1-p}=\alpha+\beta u+\delta x,$$

其中 $p$ 是 12 周时出现缺血的概率，$u$ 是基线发作次数，$x$ 是治疗指示变量。参数化使正 z 分数表示治疗有益，因此取 $x=1$ 表示对照。

计划 600 名患者，评估 200 名后 $t=200/600=1/3$。设

$$\hat{\delta}(1/3)=0.180,\qquad \hat{\sigma}_{\hat{\delta}(1/3)}=0.153.$$

则

$$Z(1/3)=\frac{0.180}{0.153}=1.176,\qquad
B(1/3)=\sqrt{1/3}\times1.176=0.679.$$

第一次查看用双侧 $\alpha=0.01$，临界值 $c_1=2.576$。

试验结束时，设 $\hat{\delta}(1)=0.120$、$\hat{\sigma}_{\hat{\delta}(1)}=0.095$。可以更精确地估计第一次查看的信息分数：

$$t_1=\frac{\{0.153\}^{-2}}{\{0.095\}^{-2}}=0.386,$$

而不是 $1/3$。用 $t_1=0.386$ 计算第二次边界 $c_2$，使

$$\Pr[\{|Z(0.386)|\ge2.576\}\cup\{|Z(1)|\ge c_2\}]=0.05,$$

数值积分为 $c_2=2.014$（`code/chapter-02.R` 复算 2.0149）。

关键在于：MLE 的 z 分数边界 $c_1=2.576$、$c_2=2.014$，与 $t$ 检验、比例检验、logrank 检验在信息分数 $0.386$ 与 $1$ 处的边界<strong>完全相同</strong>。这就是「统一框架」的实际含义：模型变了，边界不用变。

---

## 2.5 其他导出 E-过程的情形

### 2.5.1 最小方差无偏估计

考虑非监测情形下的最小方差无偏估计 $\hat{\delta}$（在所有无偏估计中方差最小）。设 $\hat{\delta}(\tau)$ 是它随时间监测的版本。Jennison 与 Turnbull（1997）用反证法证明它必满足 E3。

先把 E3 写成等价形式。对 $i\le j$，

$$0=\frac{1}{I(\tau_j)}-\operatorname{cov}\{\hat{\delta}(\tau_j),\hat{\delta}(\tau_i)\}
=\operatorname{var}\{\hat{\delta}(\tau_j)\}-\operatorname{cov}\{\hat{\delta}(\tau_j),\hat{\delta}(\tau_i)\}
=\operatorname{cov}\{\hat{\delta}(\tau_j),\hat{\delta}(\tau_j)-\hat{\delta}(\tau_i)\}.$$

因此 E3 等价于

$$\text{E3}':\quad \operatorname{cov}\{\hat{\delta}(\tau_j),\hat{\delta}(\tau_j)-\hat{\delta}(\tau_i)\}=0.$$

若 E3' 不成立，例如协方差为正，取很小的 $\epsilon>0$，构造

$$\tilde{\delta}_\epsilon(\tau_j)=\hat{\delta}(\tau_j)-\epsilon\{\hat{\delta}(\tau_j)-\hat{\delta}(\tau_i)\}.$$

其方差为

$$\operatorname{var}\{\tilde{\delta}_\epsilon(\tau_j)\}
=\operatorname{var}\{\hat{\delta}(\tau_j)\}+\epsilon^2\operatorname{var}\{\hat{\delta}(\tau_j)-\hat{\delta}(\tau_i)\}
-2\epsilon\operatorname{cov}\{\hat{\delta}(\tau_j),\hat{\delta}(\tau_j)-\hat{\delta}(\tau_i)\}.$$

对 $\epsilon$ 求导并在 0 处取值：

$$\lim_{\epsilon\to0}\frac{\operatorname{var}\{\tilde{\delta}_\epsilon(\tau_j)\}-\operatorname{var}\{\hat{\delta}(\tau_j)\}}{\epsilon}
=-2\operatorname{cov}\{\hat{\delta}(\tau_j),\hat{\delta}(\tau_j)-\hat{\delta}(\tau_i)\}<0.$$

所以 $\epsilon$ 足够小时 $\tilde{\delta}_\epsilon$ 的方差更小，与 $\hat{\delta}(\tau_j)$ 的最小方差性矛盾。协方差为负时，把 $\epsilon$ 前的符号反过来，同样矛盾。因此 E3' 必成立。

上述论证隐含一个假定：$\operatorname{cov}\{\hat{\delta}(\tau_i),\hat{\delta}(\tau_j)\}$ 不依赖于 $\delta$。否则 $\tilde{\delta}_\epsilon$ 会依赖 $\delta$，不再是真正的估计量。

<strong>结论 2.5</strong> 设 $\hat{\delta}$ 在非监测情形下是 $\delta$ 的最小方差无偏估计，$\hat{\delta}(\tau)$ 是其监测版本，$0\le\tau\le1$。若对任何 $\tau_i<\tau_j$，$\operatorname{cov}\{\hat{\delta}(\tau_i),\hat{\delta}(\tau_j)\}$ 不依赖于 $\delta$，则 $\hat{\delta}(\tau)$ 满足 E3。

结论 2.5 没有证明 E1（多元正态），但证明了均值与协方差结构。若能通过其他论证确立近似多元正态，就可以转换成布朗运动。

### 2.5.2 完全充分统计量

先复习两个概念。

<strong>充分性</strong>：若给定统计量 $S=s$ 时，数据 $X_1,\ldots,X_n$ 的条件分布不依赖于 $\delta$，则 $S$ 是充分的。直观地说，一旦知道 $S$，数据中不再含有关于 $\delta$ 的额外信息。

<strong>完备性</strong>：若对一切 $\delta$，$\operatorname{E}\{f(S)\}=0$ 都推出 $f(S)=0$ 以概率 1 成立，则 $S$ 是完备的。完备性常用来证明 $S$ 的无偏函数至多只有一个。

把 E3 与完全充分统计量联系起来。E3' 在 $\hat{\delta}(\tau_j)$ 与 $\hat{\delta}(\tau_j)-\hat{\delta}(\tau_i)$ 独立时成立；在 E1 下，E3' 等价于二者独立。以均值比较为例：$\hat{\delta}(\tau_j)$ 是 $\delta$ 的完全充分统计量，而 $\hat{\delta}(\tau_j)-\hat{\delta}(\tau_i)$ 是辅助统计量（分布不依赖 $\delta$）。Basu（1955）定理说：完全充分统计量与辅助统计量独立。因此 E3 成立。

<strong>结论 2.6</strong> 设 $\hat{\delta}$ 是非监测情形下的完全充分统计量，$\hat{\delta}(\tau)$ 是其监测版本。若对每个 $\tau_i\le\tau_j$，$\hat{\delta}(\tau_j)-\hat{\delta}(\tau_i)$ 都是辅助统计量，则：

1. E3 成立；
2. E1 成立，当且仅当 $\hat{\delta}$ 边际正态；
3. E1 渐近成立，当且仅当 $\hat{\delta}$ 渐近边际正态。

---

## 2.6 正态线性模型与混合模型

### 2.6.1 线性模型

有些试验用正态线性模型分析。例如，把研究结束时血压 $Y$ 对基线血压 $x$ 调整的协方差分析模型：

$$\underline{Y}=
\begin{pmatrix}
1 & 0 & x_1\\
\vdots & \vdots & \vdots\\
1 & 0 & x_n\\
1 & 1 & x_{n+1}\\
\vdots & \vdots & \vdots\\
1 & 1 & x_{2n}
\end{pmatrix}
\begin{pmatrix}
\alpha_C\\ \delta\\ \lambda
\end{pmatrix}
+\underline{\epsilon},$$

其中 $\alpha_C$ 是对照组截距，$\delta=\alpha_T-\alpha_C$ 是治疗效应，$\lambda$ 是基线—终点血压关系的斜率（假定两组相同）。更一般地，正态线性模型为

$$\underline{Y}=X\underline{\beta}+\underline{\epsilon},$$

$X$ 是 $n\times p$ 设计矩阵，$\underline{\beta}$ 是 $p$ 维参数，$\underline{\epsilon}$ 是独立同分布 $N(0,\sigma^2)$ 误差。

监测时，第一次期中分析每组 $n_1$ 个观测，$\underline{Y}$ 的维数与设计矩阵行数为 $2n_1$。以后每次分析追加新的观测与新的行；每例新患者贡献一个 $Y$ 与一行设计矩阵。

论证 $\hat{\delta}$ 是 E-过程：暂时假定 $\sigma^2$ 已知。不同期中分析的最小二乘估计都是 $Y$ 的线性组合，因此多元正态。非监测情形下，最小二乘估计 $\hat{\beta}$ 完全且充分（Arnold, 1981 处理了 $\sigma^2$ 未知的类似结果）。若 $\hat{\beta}(\tau_i)$ 与 $\hat{\beta}(\tau_j)$ 是两次分析的估计，则 $\hat{\beta}(\tau_j)-\hat{\beta}(\tau_i)$ 是辅助统计量：它服从均值为零的多元正态，协方差矩阵不依赖 $\beta$。由 Basu 定理，二者独立。

$\sigma^2$ 未知时，最小二乘估计 $\hat{\beta}$ 与已知情形完全相同，因此独立性仍成立。

<strong>结论 2.7</strong> 在正态线性模型中，$\hat{\beta}(\tau_1),\ldots,\hat{\beta}(\tau_k)$ 多元正态，且 $\hat{\beta}(\tau_j)$ 与 $\hat{\beta}(\tau_j)-\hat{\beta}(\tau_i)$ 独立（$i=2,\ldots,k$）。因此，治疗效应估计、其 z 分数、其 B 值分别像 E-过程、Z-过程、B-过程。

推论：线性模型给出的 z 分数（治疗效应估计除以标准误），可以使用与 $t$ 检验相同的边界。

### 2.6.2 混合模型

临床试验中数据有时相关，典型是纵向数据：每名患者随时间多次测量。设患者 $i$ 在时刻 $x_j$ 的观测为

$$Y_{ij}=\alpha_C+\beta_Cx_j+(\gamma+\delta x_j)u_i+a_i+b_ix_j+\epsilon_{ij},\tag{2.21}$$

其中 $\alpha_C,\beta_C$ 是对照组平均截距与斜率，$u_i=0,1$ 是治疗指示，$\gamma=\alpha_T-\alpha_C$ 与 $\delta=\beta_T-\beta_C$ 是两组平均截距差与平均斜率差，$a_i,b_i$ 是患者特异的随机截距与斜率。患者特异截距反映基线差异；患者特异斜率反映改善或恶化。评判治疗成败的参数是斜率差 $\delta$。

更一般地，混合模型的观测向量 $\underline{Y}$ 服从均值 $X\underline{\beta}$ 的正态分布，$\underline{\beta}$ 是固定效应，$X$ 是设计矩阵。与线性模型的区别是：每名患者贡献多行；每增加一个时间点，就增加一行。

监测时，患者数与每名患者的时间点数都可能变化。纳入两次分析之间的新数据，就是向 $\underline{Y}$ 追加观测、向设计矩阵追加行。不同患者独立，同一患者不同时间相关。只要协方差矩阵 $\Sigma$ 已知，布朗运动范式仍成立。

已知 $\Sigma$ 时，做变换

$$\Sigma^{-1/2}\underline{Y}=\Sigma^{-1/2}X\underline{\beta}+\Sigma^{-1/2}\underline{\epsilon},$$

即 $\underline{Y}'=X'\underline{\beta}+\underline{\epsilon}'$，其中 $\underline{\epsilon}'$ 的协方差为 $\Sigma^{-1/2}\Sigma\Sigma^{-1/2}=I$。变换后是普通线性模型，最小二乘估计完全且充分，上一小节的论证适用。

<strong>结论 2.8</strong> 若 $Y$ 的每一对观测之间的协方差都已知，则结论 2.7 对混合模型同样成立。协方差未知但需要估计的不同协方差个数相对患者数很小时，类似结果成立。

结论 2.8 意味着：混合模型给出的 z 统计量，在不同信息分数处的原假设联合分布，与简单 $t$ 检验相同。为连续结局试验研制的 z 边界，可以直接用于混合模型试验。

### 例 2.5：混合模型的信息量

这是本章最长的一个例子，也是「信息分数不等于患者比例」的最好说明。

一项试验把超重患者随机分入「仅建议」对照组与「建议加运动」治疗组，随访 7 周，基线加每周一次体重，共 8 次。计划 80 例，每组 40 例。期中分析纳入最早入组的 20 例患者前 4 周的数据（表 2.1）。

对每名患者做最小二乘回归，得到斜率 $\hat{b}_i$、残差平方和 $RSS_i$、$1/SSX_i$ 与自由度 $m_i-2$。由表 2.1：

$$\sum_{i=1}^{20}RSS_i=45.6373,\qquad \sum_{i=1}^{20}(m_i-2)=42,$$

于是

$$\hat{\sigma}_e^2=\frac{45.6373}{42}=1.0866.$$

第 5 列斜率的样本方差，对照组与治疗组分别为 1.1628 与 1.4957，合并方差

$$\frac{9(1.1628)+9(1.4957)}{18}=1.3293.$$

由 (2.24)：

$$\hat{\sigma}_b^2=1.3293-1.0866\times\frac{1}{20}\times2.2666=1.2062.$$

到试验结束时，患者最多有 8 周数据，但可能有缺失。期中分析时人人有基线值，20 例患者本应有的 80 个随访体重中缺了 18 个（22.5%）。若假定缺失比例不变，7 个随访周平均缺 $0.225\times7=1.575$ 个，平均随访测量数为 $7-1.575=5.425$，加基线共 6.425 次。

无缺失时 $x$ 值的方差（分母用 $M$）为

$$\frac{1}{8}\sum_{j=0}^{7}\left\{j-\frac{0+1+\cdots+7}{8}\right\}^2=5.25.$$

有缺失时假定相近，于是典型患者的

$$SSX(1)=6.425\times5.25=33.7313.$$

典型患者 $\hat{b}(1)$ 的方差：

$$\operatorname{var}\{\hat{b}(1)\}
=\frac{\hat{\sigma}_e^2}{33.7313}+\hat{\sigma}_b^2
=\frac{1.0866}{33.7313}+1.2062=1.2384.$$

每组 40 例时，治疗效应估计的方差：

$$\operatorname{var}\{\hat{\delta}(1)\}=\frac{2(1.2384)}{40}=0.0619.$$

试验结束时的信息量：

$$I(1)=\frac{1}{0.0619}=16.1551.$$

用 SAS Proc Mixed 拟合的线性模型为

$$y=214.0587+2.5513u+(0.3008-1.6544u)x,$$

其中 $u=1$ 为治疗、$u=0$ 为对照。对照斜率减治疗斜率估计为 $\hat{\delta}=1.6544$，标准误 $0.5078$。当前信息量与信息分数：

$$I(t)=\frac{1}{(0.5078)^2}=3.8781,\qquad
t=\frac{3.8781}{16.1551}=0.24.$$

当前 z 值与 B 值：

$$Z(0.24)=\frac{1.6544}{0.5078}=3.258,\qquad
B(0.24)=\sqrt{0.24}\times3.258=1.596.$$

`code/chapter-02.R` 复算这些数：$\hat{\sigma}_e^2=1.0866$、合并方差 $1.3293$、$\hat{\sigma}_b^2=1.2061$（原书 1.2062）、$SSX(1)=33.7312$（原书 33.7313）、$\operatorname{var}\{\hat{b}(1)\}=1.2383$（原书 1.2384）、$\operatorname{var}\{\hat{\delta}(1)\}=0.0619$、$I(1)=16.1509$（原书用四舍五入的 0.0619 得 16.1551）、$I(t)=3.8781$、$t=0.2401$、$Z=3.258$、$B=1.596$。差异都在舍入范围内。

<div class="box key">
<div class="box-title">例 2.5 的真正教训</div>
<p>期中分析只用了四分之一患者，每人只有 3–5 个观测（约为总周数的一半），但信息分数已达 0.24，几乎等于患者比例。原因：$\hat{\delta}(t)$ 的方差除样本量外，还取决于（1）每名患者的观测数（通过 $SSX_i$）与（2）患者真实斜率的随机效应方差 $\sigma_b^2$。当 $\sigma_b^2$ 足够大时，它占主导，增加随访周数不会明显降低方差。反之，若 $\sigma_b^2$ 很小，随访周数就会对信息量有很大贡献。</p>
</div>

---

## 2.7 布朗运动何时不适用

### 非独立同分布与非线性漂移

临床试验中的观测有时不是独立同分布。例如：

- 试验早期，临床医生或实验室对方案理解不完整；
- 早期患者与后期患者不同：某些患者来源（如心导管实验室）用尽后，必须改用其他来源；
- 生存分析中比例风险模型不成立。

这些变化会使漂移关于 $t$ 呈非线性。不过，它们对检验统计量随时间的<strong>原假设分布</strong>几乎没有影响。临床试验者最关心 I 类错误，因此不太担心漂移的非线性；他们担心的是边界是否仍然控制 $\alpha$。

### 估计标准误与小样本

几乎所有现实情形都要从数据估计标准误。样本量大时，可以把估计标准误当作常数（2.9.1 节）。样本量小时不行：即使非监测情形，$t$ 分布与标准正态也相差很大。

一般地说，使用布朗运动需要大样本。第 8 章会说明：把边界施加于 $p$ 值而不是 $z$ 分数，在样本量不是极小时运作良好；极端小样本仍需要置换检验或精确方法。

### 混合模型里「大样本」指什么

在复杂混合模型中，「大样本」指什么并不显然。例 2.5 中，需要大的是患者数，还是每名患者的观测数？

- 若每名患者只有两次观测（基线、终点），每人的斜率就是变化分数；只要患者数足够多，布朗运动仍适用。
- 若每组只有两名患者，但每人有极多观测，我们会对这四个人的斜率很有信心，却对总体平均斜率毫无把握。因为推断目标是总体，需要的是<strong>患者数</strong>，不是每名患者的观测数。

另一种看法：治疗效应方差含 $\sigma_e^2$ 与 $\sigma_b^2$，都必须由数据估计。最薄弱的一环是随机效应方差 $\sigma_b^2$。设想每名患者观测无穷多，能完美估计个人斜率；此时 $\sigma_b^2$ 的最佳估计是 $n$ 个患者斜率的样本方差。若 $n$ 很小，这个样本方差很差，布朗运动近似也很差。

### 例 2.6：REACT 与 9 个自由度

REACT（Rapid Early Action for Coronary Treatment）以<strong>社区</strong>而非个体患者为随机化单位。干预是媒体宣传，目的是缩短心梗症状发作到抵达急诊的时间；对照社区不干预。每个社区的数据是延迟时间对日历时间的回归，斜率概括该社区的趋势。

这与例 2.5 类似：都对同一随机化单位做多次相关观测。区别是社区随机化试验的随机化单位必然很少。REACT 的主要分析是配对 $t$ 检验，只有 9 个自由度。布朗运动对这个配对 $t$ 统计量随时间的联合分布给出极差近似：它会把 $B(1)$ 当作标准正态，而不是 $t_9$。

<div class="box key">
<div class="box-title">判断布朗运动是否适用的清单</div>
<p>（1）样本量是否足够大，使估计标准误可视为常数？（2）随机化单位数是否足够多，尤其是混合模型与社区试验？（3）漂移是否严重非线性？——非线性主要影响备择下的效能，不影响原假设下的 I 类错误。（4）边际分布是否接近正态？若答案是否定的，考虑第 8 章的 p 值边界、置换检验或精确方法。</p>
</div>

---

## 2.8 本章小结

本章证明：形如

$$\frac{\hat{\delta}}{\{\operatorname{var}(\hat{\delta})\}^{1/2}}$$

的常用检验统计量，其行为像均值为 $\delta$、方差为 1 的独立随机变量之和的标准化。我们用<strong>信息量</strong>而不是日历时间来度量试验完成程度。

信息量 $I=1/\operatorname{var}(\hat{\delta})$ 可以解释为：若有 $I$ 个独立同分布观测，期望 $\delta$、方差 1，其样本均值的方差与 $\hat{\delta}$ 相同，则 $I$ 就是这些观测的个数。信息分数 $t=I(\tau)/I(1)$ 是当前信息与最终信息之比。B 值定义为

$$B(t)=t^{1/2}Z(t).$$

用 B 值而不是 Z 分数监测的好处是：$\operatorname{E}\{B(t)\}=\theta t$ 是 $t$ 的线性函数。把 $B(t)$ 对 $\theta t$ 作图，就能直观看出当前趋势比预期好还是差、差多少。

原书表 2.3 总结了 $B(t)$ 与 $Z(t)$ 的分布关系：

| | $B(t)$ | $Z(t)$ |
|---|---|---|
| 期望 | $\theta t$ | $\theta t^{1/2}$ |
| 协方差（$s\le t$） | $s$ | $(s/t)^{1/2}$ |
| 关系 | $B(t)=t^{1/2}Z(t)$ | $Z(t)=B(t)/t^{1/2}$ |

这张表是后面所有章节的「乘法口诀」：设边界时用 Z 尺度，看趋势时用 B 尺度，两者随时可以互换。

---

## 2.9 附录要点

原书 2.9 节有五个技术附录。第一遍阅读可以跳过，但要知道每个附录解决什么问题。

### 2.9.1 估计标准误的渐近有效性

非监测情形下，用样本方差 $s^2$ 代替 $\sigma^2$ 并当作固定，是因为

$$\frac{\hat{\delta}}{\sqrt{2s^2/N}}=Z_N+R_N,$$

其中 $Z_N=\hat{\delta}/\sqrt{2\sigma^2/N}$ 依分布收敛于标准正态，$R_N=Z_N(\sigma/s-1)$ 依概率收敛于 0。MLE 的标准误同理。两者都依赖 Slutsky 定理：若 $Z_N\Rightarrow Z$，$R_N\overset{p}{\to}0$，则 $Z_N+R_N\Rightarrow Z$。

监测情形需要向量版本（结论 2.9）：若 $\underline{X}_n\Rightarrow\underline{X}$，且 $\underline{Y}_n\overset{p}{\to}0$，则 $\underline{X}_n+\underline{Y}_n\Rightarrow\underline{X}$；若随机矩阵 $A_n\overset{p}{\to}A$，则 $A_n\underline{X}_n\Rightarrow A\underline{X}$。由此可以把 $\hat{\delta}_i/\hat{\sigma}_{\hat{\delta}_i}$ 当作 $\hat{\delta}_i/\sigma_{\hat{\delta}_i}$。

### 2.9.2 结论 2.1 的证明

证明分两步。先证增量

$$\frac{S_M-S_m}{\sqrt{v_M-v_m}}$$

渐近标准正态：把它写成两个独立分量之和，用特征函数证明。再构造

$$\underline{Z}_n=\left(\frac{S_{n_1}}{\sqrt{v_{n_1}}},
\frac{S_{n_2}-S_{n_1}}{\sqrt{v_{n_2}-v_{n_1}}},\ldots,
\frac{S_{n_k}-S_{n_{k-1}}}{\sqrt{v_{n_k}-v_{n_{k-1}}}}\right),$$

诸分量独立、渐近标准正态。部分和向量等于 $A_n\underline{Z}_n$，其中 $A_n$ 是下三角矩阵，元素为 $\{(v_{n_j}-v_{n_{j-1}})/v_N\}^{1/2}$（$j\le i$）。$A_n\to A$，$A_{ij}=(t_j-t_{j-1})^{1/2}$。由结论 2.9，部分和向量依分布收敛于 $A\underline{Z}$；直接计算 $AA^T$ 得协方差 $\min(t_i,t_j)$，正是布朗运动的协方差。

### 2.9.3 logrank 的 $D_i$ 在原假设下不相关

用全方差公式：

$$\operatorname{E}(D_i)=\operatorname{E}\{\operatorname{E}(D_i\mid m_{0i},m_{1i})\}=0,$$

$$\operatorname{var}(D_i)=\operatorname{E}\{\operatorname{var}(D_i\mid m_{0i},m_{1i})\}+\operatorname{var}\{\operatorname{E}(D_i\mid m_{0i},m_{1i})\}=\operatorname{E}(V_i).$$

对 $i<j$，

$$\operatorname{cov}(D_i,D_j)=\operatorname{E}\{D_i\operatorname{E}(D_j\mid D_i,m_{0j},m_{1j})\}.$$

第 $j$ 例死亡前，$D_i$ 只通过 $m_{0j},m_{1j}$ 提供信息；一旦以 $m_{0j},m_{1j}$ 为条件，$D_i$ 不再相关，故 $\operatorname{E}(D_j\mid D_i,m_{0j},m_{1j})=0$。因此协方差为 0。

### 2.9.4 局部备择：带漂移布朗运动的严格 justification

若治疗效应 $\delta$ 固定，$\theta=\delta/\sqrt{2\sigma^2/N}\to\infty$，效能趋于 1，布朗运动近似失去意义。要得到非退化极限，必须考虑<strong>局部备择</strong>：$\delta_N\to0$，但 $\theta_N=\{N/(2\sigma^2)\}^{1/2}\delta_N\to\theta$。

以位置平移模型为例，期中 z 统计量为

$$Z_n=\frac{\sum_{i=1}^{n}(Y_i+\delta_N)-\sum_{i=1}^{n}Y_{N+i}}{\sqrt{2n\sigma^2}}
=\frac{\sum_{i=1}^{n}Y_i-\sum_{i=1}^{n}Y_{N+i}}{\sqrt{2n\sigma^2}}
+\sqrt{\frac{n}{2\sigma^2}}\delta_N.$$

化为 B 值：

$$B_n=\frac{\sum_{i=1}^{n}Y_i-\sum_{i=1}^{n}Y_{N+i}}{\sqrt{2N\sigma^2}}
+\sqrt{\frac{N}{2\sigma^2}}\delta_N\left(\frac{n}{N}\right).\tag{2.27}$$

第一项是原假设下的 B 值，渐近标准布朗运动；第二项依概率收敛于 $\theta t$。由 Slutsky 定理，$B_n$ 的联合分布是带漂移 $\theta$ 的布朗运动。二分类情形类似；生存分析的严格处理需要鞅方法（Helland, 1982）。

### 2.9.5 Basu 定理

<strong>结论 2.10（Basu, 1955）</strong> 若 $\hat{\underline{\delta}}$ 是 $(\delta_1,\ldots,\delta_p)$ 的完全充分统计量，$\underline{A}$ 是辅助统计量，则二者独立。

证明思路：令 $\psi(\hat{\underline{\delta}})=\operatorname{E}\{f(\underline{A})\mid\hat{\underline{\delta}}\}$。则 $\operatorname{E}\{\psi(\hat{\underline{\delta}})\}=\operatorname{E}\{f(\underline{A})\}$。因为 $\underline{A}$ 辅助，$\operatorname{E}\{f(\underline{A})\}$ 不依赖 $\delta$，所以 $\psi(\hat{\underline{\delta}})-\operatorname{E}\{f(\underline{A})\}$ 是 $\hat{\underline{\delta}}$ 的函数且期望为 0。由完全性，它恒等于 0。因此 $\operatorname{E}\{f(\underline{A})\mid\hat{\underline{\delta}}\}=\operatorname{E}\{f(\underline{A})\}$ 对任意 $f$ 成立，故独立。

---

## 交互图 2.1　同一批数据，B 尺度与 Z 尺度

B 值与 Z 分数是同一批数据的两种看法。下图用同一组模拟路径，左边画 $B(t)$，右边画 $Z(t)=B(t)/\sqrt{t}$。拖动漂移 $\theta$，观察两件事：

1. $B(t)$ 的期望是 $\theta t$，是一条过原点的直线；$Z(t)$ 的期望是 $\theta\sqrt{t}$，是一条曲线。
2. 越靠近试验开始，$Z(t)$ 的波动越大（除以 $\sqrt{t}$ 放大了噪声）；$B(t)$ 的波动则随 $t$ 平稳增长。

```html
<div class="viz" data-viz id="viz-02-bz">
  <div class="viz-head">
    <p class="viz-title">图 2.1　B 尺度与 Z 尺度：同一批路径的两种看法</p>
    <p class="viz-sub">按 $B(t)=\theta t+W(t)$ 生成 24 条路径。左图纵轴为 $B(t)$，虚线为期望 $\theta t$；右图纵轴为 $Z(t)=B(t)/\sqrt{t}$，虚线为 $\pm1.96$ 与期望 $\theta\sqrt{t}$。<strong>教学构造，非原书数据。</strong></p>
  </div>
  <div class="viz-body">
    <div class="viz-controls">
      <div class="ctl">
        <label for="v2-theta">漂移 θ <output id="v2-theta-out">2.5</output></label>
        <input type="range" id="v2-theta" min="0" max="4" step="0.1" value="2.5">
      </div>
      <div class="ctl">
        <button type="button" id="v2-resample" class="viz-btn">重新抽样</button>
      </div>
    </div>
    <p class="viz-scroll-hint">窄屏可左右滑动查看完整图</p>
    <div class="viz-pair">
      <div>
        <p class="viz-sub" style="margin:0 0 4px">B(t) 尺度</p>
        <div id="v2-b" class="chart-scroll"></div>
      </div>
      <div>
        <p class="viz-sub" style="margin:0 0 4px">Z(t) = B(t)/√t 尺度</p>
        <div id="v2-z" class="chart-scroll"></div>
      </div>
    </div>
    <div class="viz-readout prose" id="v2-readout"></div>
    <div class="viz-legend">
      <span class="item"><span class="swatch" style="background:var(--series-1)"></span>模拟路径</span>
      <span class="item"><span class="swatch" style="background:var(--series-2)"></span>期望 / 边界</span>
    </div>
  </div>
</div>
<script>
(function () {
  const thetaIn = document.getElementById("v2-theta");
  const thetaOut = document.getElementById("v2-theta-out");
  const readout = document.getElementById("v2-readout");
  const btn = document.getElementById("v2-resample");
  let seed = 20261103;

  function draw() {
    const theta = +thetaIn.value;
    thetaOut.textContent = theta.toFixed(1);
    const paths = Monitor.brownianPaths(24, 100, theta, seed);

    const cB = new Monitor.Chart(document.getElementById("v2-b"), {
      height: 300,
      margin: { top: 16, right: 16, bottom: 46, left: 64 },
      xLabel: "信息分数 t",
      xDomain: [0, 1], yDomain: [-3, 5.5], xTicks: 5, yTicks: 5,
    });
    cB.setScales([0, 1], [-3, 5.5]).axes();
    for (const p of paths) {
      cB.line(p.t.map((t, i) => [t, p.b[i]]), {
        color: "var(--series-1)", width: 1.1, opacity: 0.45,
      });
    }
    cB.line([[0, 0], [1, theta]], {
      color: "var(--series-2)", width: 2.2, dash: "6 4",
    });

    const cZ = new Monitor.Chart(document.getElementById("v2-z"), {
      height: 300,
      margin: { top: 16, right: 16, bottom: 46, left: 64 },
      xLabel: "信息分数 t",
      xDomain: [0, 1], yDomain: [-6, 8], xTicks: 5, yTicks: 5,
    });
    cZ.setScales([0, 1], [-6, 8]).axes();
    for (const p of paths) {
      const pts = [];
      for (let i = 0; i < p.t.length; i++) {
        if (p.t[i] >= 0.05) pts.push([p.t[i], p.b[i] / Math.sqrt(p.t[i])]);
      }
      cZ.line(pts, { color: "var(--series-1)", width: 1.1, opacity: 0.45 });
    }
    cZ.hline(1.96, { color: "var(--series-2)", dash: "6 4", label: "+1.96" });
    cZ.hline(-1.96, { color: "var(--series-2)", dash: "6 4", label: "−1.96" });
    cZ.hline(theta, { color: "var(--series-2)", dash: "2 4" });

    const b25 = theta * 0.25, z25 = theta * Math.sqrt(0.25);
    readout.innerHTML =
      '<span class="k">同一批路径</span>在 $t=0.25$ 处，$B$ 的期望是 <b>' + b25.toFixed(3) +
      '</b>，$Z$ 的期望是 <b>' + z25.toFixed(3) + '</b>；在 $t=1$ 处二者都等于 <b>' + theta.toFixed(1) + '</b>。' +
      '<br><span class="k">相关结构</span>$\\operatorname{cov}\\{B(s),B(t)\\}=\\min(s,t)$，' +
      '$\\operatorname{corr}\\{Z(s),Z(t)\\}=\\sqrt{s/t}$。右图在 $t$ 很小时剧烈发散，是因为除以了 $\\sqrt{t}$。' +
      '<br><span class="k">读图</span>左图的线性趋势更容易判断「治疗效应是否在改善」；右图更适合对照固定边界 $\\pm1.96$。';
  }
  thetaIn.addEventListener("input", draw);
  btn.addEventListener("click", function () { seed = (seed * 1664525 + 1013904223) >>> 0; draw(); });
  (window.__viz = window.__viz || []).push(draw);
})();
</script>
```

读图要点：

1. 左图的虚线是 $\theta t$，斜率就是 $\theta$；右图的虚线是 $\theta\sqrt{t}$，不是直线。
2. 右图在 $t<0.1$ 时几乎不可读：$Z=B/\sqrt{t}$，$t$ 小的时候分母很小，噪声被放大。这就是为什么期中分析太早时，$Z$ 分数会剧烈跳动，而 $B$ 值相对稳定。
3. 边界通常画在 Z 尺度（$\pm1.96$），但判断趋势要看 B 尺度。两者随时用 $B=\sqrt{t}Z$ 互换。

---

## 案例与 R 复算

### 案例 2.1　例 2.2 的三次查看

`code/chapter-02.R` 复算例 2.2：

| $t$ | $Z(t)$ | $B(t)$ |
|---|---|---|
| 0.50 | 0.55 | 0.389 |
| 0.75 | −0.20 | −0.173 |
| 1.00 | 0.23 | 0.230 |

$Z$ 的相关矩阵：

| | 0.50 | 0.75 | 1.00 |
|---|---|---|---|
| 0.50 | 1 | 0.816 | 0.707 |
| 0.75 | 0.816 | 1 | 0.866 |
| 1.00 | 0.707 | 0.866 | 1 |

边界 $c_1=2.963,c_2=2.359,c_3=2.014$ 下的累计越界概率：

- 第一次：0.0015；
- 到第二次：0.0096（原书 0.0097）；
- 到第三次：0.0243（原书 0.025）。

增量概率为 0.0015、0.0081、0.0146。原书的 0.025 与复算的 0.0243 差 0.0007；这是本书中少数几个复算不能逐位对上的数字之一，已记入「原书问题记录」。方法本身不受影响。

### 案例 2.2　例 2.4 的信息分数修正

计划 $t=1/3=0.333$。试验结束后，用两次标准误反推：

$$t_1=\frac{(0.153)^{-2}}{(0.095)^{-2}}=0.386.$$

为什么修正？因为期中分析时用「已评估患者数 / 计划患者数」估计 $t$，这假定信息量与患者数成正比。试验结束后，我们有了 $\hat{\delta}(1)$ 的标准误，可以更准确地估计 $I(1)=1/\operatorname{var}\{\hat{\delta}(1)\}$，从而修正 $I(\tau)/I(1)$。

修正不改变第一次查看的边界概率：$Z(0.386)$ 与 $Z(1/3)$ 在原假设下都是标准正态，$\Pr\{|Z|\ge2.576\}=0.01$ 不变。它改变的是第二次边界的计算：用 $t_1=0.386$ 而非 $1/3$，解出 $c_2=2.014$（复算 2.0149，原书 2.014）。

### 案例 2.3　例 2.5 的混合模型算术

| 量 | 原书 | R 复算 |
|---|---|---|
| $\hat{\sigma}_e^2$ | 1.0866 | 1.0866 |
| 合并斜率方差 | 1.3293 | 1.3293 |
| $\hat{\sigma}_b^2$ | 1.2062 | 1.2061 |
| $SSX(1)$ | 33.7313 | 33.7312 |
| $\operatorname{var}\{\hat{b}(1)\}$ | 1.2384 | 1.2383 |
| $\operatorname{var}\{\hat{\delta}(1)\}$ | 0.0619 | 0.0619 |
| $I(1)$ | 16.1551 | 16.1509 |
| $I(t)$ | 3.8781 | 3.8781 |
| $t$ | 0.24 | 0.2401 |
| $Z(t)$ | 3.258 | 3.258 |
| $B(t)$ | 1.596 | 1.596 |

$I(1)$ 的差异来自原书用四舍五入后的 $0.0619$ 取倒数；若用未舍入的 $0.061915$，得 16.151。其余差异都在舍入范围内。

### 案例 2.4　生存情形的不变性：B 变了，概率没变

例 2.3 中，若最终事件数不是 200 而是 190：

- 用 $N=200$ 算的 B 值为 $(-0.051,0.129,1.081)$；
- 用 $N=190$ 算的 B 值为 $(-0.053,0.132,1.109)$。

B 值变了，因为 $B=S_n/\sqrt{v_N}$ 的分母依赖 $N$。但 $Z$ 分数没变，$Z$ 的相关矩阵只依赖 $t$ 的比值：

$$\frac{t_1}{t_2}=\frac{20/200}{50/200}=\frac{20/190}{50/190}=\frac{20}{50}.$$

因此，在 Z 尺度上「是否越过边界」的概率完全不变。这就是原书强调的不变性：<strong>B 值的绝对刻度依赖你对最终信息量的估计，但边界概率只依赖信息分数的比值。</strong>

---

## 练习

<div class="exercise">
<div class="ex-num">练习 2.1　B 值与 Z 分数的互换</div>
<p>（1）已知 $Z(0.40)=1.20$，求 $B(0.40)$。（2）已知 $B(0.70)=1.50$，求 $Z(0.70)$。（3）在 $t=1$ 处，$B$ 与 $Z$ 有什么关系？</p>
<details><summary>展开答案</summary>
<div>
<p>（1）$B(0.40)=\sqrt{0.40}\times1.20=0.632\times1.20=0.759$。</p>
<p>（2）$Z(0.70)=B(0.70)/\sqrt{0.70}=1.50/0.837=1.793$。</p>
<p>（3）$t=1$ 时 $\sqrt{t}=1$，所以 $B(1)=Z(1)$。这是唯一二者相等的时点。</p>
</div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 2.2　相关结构</div>
<p>设 $s=0.25$、$t=0.75$。求 $\operatorname{corr}\{Z(s),Z(t)\}$ 与 $\operatorname{cov}\{B(s),B(t)\}$。若把 $s$ 改成 $0.50$，两个量各是多少？</p>
<details><summary>展开答案</summary>
<div>
<p>$\operatorname{corr}\{Z(0.25),Z(0.75)\}=\sqrt{0.25/0.75}=\sqrt{1/3}=0.577$；$\operatorname{cov}\{B(0.25),B(0.75)\}=0.25$。</p>
<p>若 $s=0.50$：相关 $=\sqrt{0.50/0.75}=0.816$；协方差 $=0.50$。协方差取较早时点，相关取比值平方根。</p>
</div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 2.3　分解式与独立性</div>
<p>写出 $Z_N$ 的分解式 (2.2)，说明两项为什么独立。由此说明 $B(t)$ 与 $B(1)-B(t)$ 独立，并解释「过去」与「未来」的含义。</p>
<details><summary>展开答案</summary>
<p>$Z_N=S_n/\sqrt{v_N}+(S_N-S_n)/\sqrt{v_N}$。第一项只涉及前 $n$ 个观测，第二项只涉及后 $N-n$ 个观测；观测独立，故两项独立。乘以常数不改变独立性，所以 $B(t)=S_n/\sqrt{v_N}$ 与 $B(1)-B(t)=(S_N-S_n)/\sqrt{v_N}$ 独立。$B(t)$ 是截至 $t$ 的信息，$B(1)-B(t)$ 是 $t$ 之后新增的信息。</p>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 2.4　信息量的计算</div>
<p>两组等样本量，每组 $n=100$，连续结局，$\sigma^2=4$。求 $I$ 与 $t$（设 $N=200$ 每组）。若两组样本量改为 $n_T=150,n_C=50$，总样本量仍为 200，求 $I$ 并与等样本量比较。</p>
<details><summary>展开答案</summary>
<div>
<p>等样本量：$I=n/(2\sigma^2)=100/8=12.5$；$t=n/N=100/200=0.5$。</p>
<p>不等样本量：$I=n_Tn_C/\{(n_T+n_C)\sigma^2\}=150\times50/(200\times4)=7500/800=9.375$。比等样本量的 12.5 小 25%，说明总样本量固定时，两组越不均衡，信息量越低。</p>
</div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 2.5　生存试验的信息分数</div>
<p>某生存试验预计结束时 300 例死亡。期中已有 120 例死亡，logrank $Z=2.10$。求 $t$ 与 $B(t)$。若最终实际只有 270 例死亡，重新计算 $t$ 与 $B$；边界概率会变吗？</p>
<details><summary>展开答案</summary>
<div>
<p>按预期 300：$t=120/300=0.40$，$B=\sqrt{0.40}\times2.10=1.328$。</p>
<p>按实际 270：$t=120/270=0.444$，$B=\sqrt{0.444}\times2.10=1.400$。B 值变了，但 $Z=2.10$ 没变；$Z$ 的相关结构只依赖 $t$ 的比值，而比值在两种算法下都是 $120/300$ 与 $120/270$ 的同一比例关系（因为分子相同），所以边界概率不变。</p>
</div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 2.6　E-过程与 S-过程</div>
<p>设 $\hat{\delta}(\tau)$ 是 E-过程，信息函数为 $I(\tau)$。证明 $S(\tau)=I(\tau)\hat{\delta}(\tau)$ 满足 S2 与 S3。</p>
<details><summary>展开答案</summary>
<div>
<p>S2：$\operatorname{E}\{S(\tau)\}=I(\tau)\operatorname{E}\{\hat{\delta}(\tau)\}=I(\tau)\delta$。</p>
<p>S3：对 $\tau_i\le\tau_j$，$\operatorname{cov}\{S(\tau_i),S(\tau_j)\}=I(\tau_i)I(\tau_j)\operatorname{cov}\{\hat{\delta}(\tau_i),\hat{\delta}(\tau_j)\}=I(\tau_i)I(\tau_j)\{1/I(\tau_j)\}=I(\tau_i)=\operatorname{var}\{S(\tau_i)\}$。这里用了 E3。</p>
</div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 2.7　漂移参数</div>
<p>设 $\delta=0.20$、$I(1)=25$。求 $\theta$ 与 $\operatorname{E}\{B(0.5)\}$。若 $\delta$ 改为 $0.10$，$\theta$ 与 $\operatorname{E}\{B(0.5)\}$ 如何变化？</p>
<details><summary>展开答案</summary>
<div>
<p>$\theta=\{I(1)\}^{1/2}\delta=5\times0.20=1.0$；$\operatorname{E}\{B(0.5)\}=\theta t=1.0\times0.5=0.5$。</p>
<p>若 $\delta=0.10$：$\theta=0.5$，$\operatorname{E}\{B(0.5)\}=0.25$。漂移与治疗效应成正比。</p>
</div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 2.8　例 2.2 的累计概率</div>
<p>用相关矩阵 $\rho_{12}=0.816$、$\rho_{13}=0.707$、$\rho_{23}=0.866$，解释为什么到第二次查看的累计越界概率是 0.0097，而不是 $0.0015+0.0097$ 或 $2\times0.0097$。增量概率是多少？</p>
<details><summary>展开答案</summary>
<div>
<p>累计越界是「至少一次越过」，不是各次概率相加；两次事件相关，必须用联合分布。第一次 0.0015，到第二次 0.0097，所以第二次新增 0.0082（复算 0.0081）。到第三次 0.025，第三次新增约 0.0153（复算 0.0146）。相加会高估，因为「第一次越界」与「第二次越界」有重叠。</p>
</div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 2.9　信息分数修正</div>
<p>例 2.4 中，为什么把 $t=1/3$ 修正为 $0.386$ 不改变第一次查看的边界概率，却会改变第二次边界？</p>
<details><summary>展开答案</summary>
<div>
<p>第一次查看的 $Z$ 分数在原假设下总是标准正态，无论 $t$ 取 $1/3$ 还是 $0.386$；边界 $c_1=2.576$ 对应的概率 $P(|Z|\ge2.576)=0.01$ 不变。第二次边界 $c_2$ 要解一个联合概率，联合分布依赖 $t_1$ 与 $t_2=1$ 的相关 $\sqrt{t_1}$；$t_1$ 从 $1/3$ 改为 $0.386$，相关从 0.577 变为 0.621，因此 $c_2$ 从原来的值变为 2.014。</p>
</div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 2.10　混合模型里什么必须大</div>
<p>例 2.5 中，期中分析只用了 1/4 患者、每人约一半的周数，信息分数却达到 0.24。解释原因。若 $\sigma_b^2$ 很小，结论会怎样变化？若每组只有两名患者但每人观测极多，布朗运动近似会怎样？</p>
<details><summary>展开答案</summary>
<div>
<p>因为 $\hat{\delta}(t)$ 的方差除样本量外，还取决于患者内观测数（$SSX_i$）与患者真实斜率的随机效应方差 $\sigma_b^2$。本例 $\sigma_b^2=1.2062$ 较大，占主导，增加随访周数不会明显降低方差，所以信息分数接近患者比例。</p>
<p>若 $\sigma_b^2$ 很小，患者内观测数就会显著影响方差，信息分数会低于患者比例。若每组只有两名患者，即使每人观测极多，也只能精确估计这四个人的斜率，无法估计总体平均斜率的随机效应方差，布朗运动近似很差。</p>
</div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 2.11　布朗运动失效</div>
<p>REACT 以社区为随机化单位，主要分析是自由度 9 的配对 $t$ 检验。为什么布朗运动近似很差？你会改用哪些方法？</p>
<details><summary>展开答案</summary>
<div>
<p>布朗运动近似把 $B(1)$ 当作标准正态，但这里只有 9 个随机化单位，$t$ 统计量服从 $t_9$，尾部比正态厚得多。样本量小、随机化单位少，估计标准误不能当作常数，边际正态也不成立。</p>
<p>可改用：对 $p$ 值施加边界（第 8 章）、置换检验、精确 $t$ 分布、或基于社区层面的 bootstrap。若坚持用布朗运动，会低估 I 类错误。</p>
</div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 2.12　概念辨析</div>
<p>判断对错并说明理由：（1）$I_n=v_n$ 恒成立；（2）$t$ 总是等于已评估患者比例；（3）$\operatorname{cov}(\hat{\delta}_i,\hat{\delta}_j)=1/I_i$（$i<j$）；（4）$B(t)$ 的期望是 $\theta\sqrt{t}$；（5）$B(1)=Z(1)$。</p>
<details><summary>展开答案</summary>
<div>
<p>（1）错。$I_n=1/\operatorname{var}(\hat{\delta}_n)$，$v_n=\operatorname{var}(S_n)$；连续等样本量时 $I_n=n/(2\sigma^2)$、$v_n=2n\sigma^2$，一般不相等。只有生存情形近似 $I\approx v_n$。</p>
<p>（2）错。$t=I(\tau)/I(1)$；生存试验用事件数比例，混合模型可能接近患者比例但不总相等。</p>
<p>（3）错。应是 $1/I_j$（较晚时点的信息量），不是 $1/I_i$。</p>
<p>（4）错。$\operatorname{E}\{B(t)\}=\theta t$；$\operatorname{E}\{Z(t)\}=\theta\sqrt{t}$。</p>
<p>（5）对。$t=1$ 时 $\sqrt{t}=1$。</p>
</div>
</details>
</div>

---

## 英汉术语

| 英文 | 中文 | 一句话 |
|---|---|---|
| S-process | S-过程 | 行为像独立随机变量之和的过程，$S(\tau)=I(\tau)\hat{\delta}(\tau)$ |
| E-process | E-过程 | 行为像样本均值的过程，满足 E1–E3 |
| information | 信息量 | $I=1/\operatorname{var}(\hat{\delta})$，估计精度的度量 |
| information fraction / information time | 信息分数 / 信息时间 | $t=I(\tau)/I(1)$ |
| trial fraction | 试验分数 | 早期定义，$t=v_n/v_N$，信息分数的特例 |
| B-value | B 值 | $B(t)=t^{1/2}Z(t)$，期望 $\theta t$ |
| drift | 漂移 | $\theta=\operatorname{E}\{Z(1)\}=\{I(1)\}^{1/2}\delta$ |
| Brownian motion | 布朗运动 | 连续、独立增量、方差与时间成正比的随机过程 |
| independent increments | 独立增量 | 不重叠时间段的增量相互独立 |
| logrank test | 对数秩检验 | 比较生存曲线的秩检验，$D_i=O_i-E_i$ |
| maximum likelihood estimator (MLE) | 极大似然估计 | 使似然最大的参数估计 |
| Fisher information | Fisher 信息量 | $-n\operatorname{E}[\partial^2\ln f/\partial\delta^2]$ |
| ancillary statistic | 辅助统计量 | 分布不依赖参数的统计量 |
| complete sufficient statistic | 完全充分统计量 | 充分且无偏函数唯一的统计量 |
| mixed model | 混合模型 | 含固定效应与随机效应的模型 |
| random effect | 随机效应 | 患者特异的截距或斜率 |

## 易错点

1. **把 $I_n$ 与 $v_n$ 混为一谈。** $I_n=1/\operatorname{var}(\hat{\delta}_n)$ 是估计精度的度量；$v_n=\operatorname{var}(S_n)$ 是和本身的方差。二者一般不等，只有在生存情形近似相等。
2. **把 $t$ 当成日历时间或患者比例。** $t=I(\tau)/I(1)$。生存试验用事件数比例；混合模型中患者比例与信息分数可以差很远（例 2.5）。
3. **把 $\operatorname{E}\{B(t)\}$ 写成 $\theta\sqrt{t}$。** 那是 $\operatorname{E}\{Z(t)\}$。$B$ 的期望是 $\theta t$，这是 B 值相对 Z 分数的核心优势。
4. **把协方差写成 $1/I_i$。** 对 $i\le j$，$\operatorname{cov}(\hat{\delta}_i,\hat{\delta}_j)=1/I_j$，取<strong>较晚</strong>时点的信息量。
5. **在 $t<1$ 时把 $B$ 与 $Z$ 混用。** 只有 $t=1$ 时 $B=Z$；其余时点 $B=\sqrt{t}Z$。
6. **认为布朗运动永远成立。** 小样本、随机化单位少（REACT 的 9 个自由度）、边际分布远离正态时，布朗运动近似会很差。
7. **把「信息分数小」等同于「患者少」。** 例 2.5 只用了 1/4 患者，信息分数已达 0.24；反过来，患者很多但随机效应方差很小，信息分数可能远低于患者比例。
8. **把 B 值的绝对数值当成不变的。** 改变对最终事件数或最终信息量的估计，会改变 B 的刻度；但 Z 的联合分布与边界概率只依赖信息分数之比。

## 原书问题记录

| # | 位置 | 问题 | 处理 |
|---|---|---|---|
| 1 | 表 2.1（印刷页 35–36） | 译本以图片呈现；原书 PDF 有文本层 | 按 PDF 文本转录关键汇总（$\sum RSS=45.6373$、$\sum(m_i-2)=42$、$\sum 1/SSX=2.2666$），并用 R 复算 |
| 2 | 表 2.2（印刷页 38） | 译本以图片呈现；原书 PDF 有文本层 | 按 PDF 文本转录为 Markdown 表，并与正文公式逐项核对 |
| 3 | 表 2.3（印刷页 39） | 译本以图片呈现；原书 PDF 有文本层 | 按 PDF 文本转录为 Markdown 表 |
| 4 | 例 2.2（印刷页 14） | 原书报到第三次查看的累计越界概率为 0.025；`mvtnorm` 复算为 0.0243 | 正文同时给出两个数，并说明差 0.0007；不替原书改写 |
| 5 | 例 2.5（印刷页 34–36） | 原书 $I(1)=16.1551$ 是用四舍五入后的 $0.0619$ 取倒数；未舍入值为 16.1509 | 正文给出两个数并说明舍入来源 |
| 6 | 结论 2.4 译文（印刷页 26） | 译文混入未译的「after」一词，写成「评估 $after$ $n_i$ 名患者」 | 教程按英文原意写作「评估 $n_i$ 名患者后」 |
| 7 | 结论 2.7 译文（印刷页 31） | 译文把 Z-过程排成「Z-_z 过程」 | 教程统一写「Z-过程」 |
| 8 | 译本 `chapter06.html` | 文件头标「原书第 22–55 页」是 PDF 物理页，不是印刷页 | 教程引用印刷页 9–42 |

## 复习清单

- [ ] 能写出连续结局的 $Z_N$、$S_n$、$v_n$ 与分解式 (2.2)
- [ ] 能说明分解式两项为什么独立
- [ ] 能写出 $B(t)=\sqrt{t}Z(t)$ 与 $B(1)=Z(1)$
- [ ] 能写出 B1–B3 与 Z1–Z3
- [ ] 能写出 $\operatorname{corr}\{Z(s),Z(t)\}=\sqrt{s/t}$
- [ ] 能说明二分类结局为什么与连续结局共享同一联合分布
- [ ] 能写出 logrank 的 $D_i=O_i-E_i$ 与 $V_i$
- [ ] 能说明生存试验的 $t\approx n/N$ 为什么成立
- [ ] 能解释信息分数之比的不变性
- [ ] 能写出 $I=1/\operatorname{var}(\hat{\delta})$ 并解释其含义
- [ ] 能区分 $I_n$ 与 $v_n$
- [ ] 能写出 E1–E3 与 S1–S3
- [ ] 能证明 E-过程与 S-过程的等价关系
- [ ] 能写出 $\theta=\{I(1)\}^{1/2}\delta$ 与 $\operatorname{E}\{B(t)\}=\theta t$
- [ ] 能解释 $B(t)/t$ 的斜率含义
- [ ] 能复述 MLE 为什么是 E-过程
- [ ] 能说明线性模型与混合模型为什么能用同一套边界
- [ ] 能复算例 2.4 的信息分数修正
- [ ] 能复算例 2.5 的关键数字
- [ ] 能说出布朗运动失效的三种情形
- [ ] 能说出混合模型中「大样本」指患者数

## 下一讲

第 3 章把 B 值用于效能计算：给定当前 B 值或 Z 分数，预测最终能否显著。我们会定义条件效能、无条件效能与预测效能，说明条件效能对「未来趋势」的敏感，以及无效性监测的伦理与统计争论。
