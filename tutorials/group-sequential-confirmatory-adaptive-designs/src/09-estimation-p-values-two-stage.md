# 第 9 章　两阶段自适应设计的估计与 p 值

> 第 6 章解决了「怎么检验」：组合检验在任何数据驱动的样本量调整下都能控制 I 类错误。第 7、8 章解决了「怎么决策与怎么省样本」。但一个确证性试验在结束时要报告的远不止一个二元决策：**整体 p 值、置信区间、点估计**，三者都要在自适应设计下重新定义。
>
> 朴素做法会失效。固定样本的 $t$ 区间在样本量被期中数据改写后覆盖率可能明显低于名义值；极大似然估计在停止规则与样本量重估下会有均值偏倚；第二阶段的 $p_2$ 不能直接当作整体 p 值。本章按「p 值 → 置信区间 → 点估计」的顺序，给出两阶段自适应设计的有效报告工具。
>
> 两条主线贯穿全章：**分阶段排序**给出与检验决策一致、在预定停止规则下精确的整体 p 值与置信限；**重复 p 值/重复置信区间**给出可在每个阶段报告、不依赖停止规则、但偏保守的工具。二者不是谁替代谁，而是对应两种不同的报告承诺：前者要「精确」，代价是必须遵守预定停止规则；后者要「随时可报、理由自由」，代价是保守。
>
> **页码说明**：据 EPUB 目录，第 9 章起于印刷页 277；下一章（第 10 章）起于印刷页 313。目录未给章末页，未用 PDF 复核；本书只有 EPUB，不做「PDF 页 = 印刷页 + 23」的换算。
>
> **阅读建议**：9.1 的 (9.1) 与 (9.5) 是两种 p 值的定义，必须分清「精确」与「重复」；9.2 的公式多，但结构只有两套（精确限与重复限），先抓住「对每个 $\delta$ 做一次检验、再反解」这条对偶主线；9.3 的四种估计按「偏倚—方差—MSE」比较，9.3.5 的模拟结论比公式更重要。技术性的 (9.6)/(9.7) 可以第二遍再读。

## 学习目标

学完这一讲，你应该能：

1. 说明为什么自适应试验不能直接报告朴素估计与固定样本置信区间；
2. 写出两阶段组合检验分阶段排序的三种情形与整体精确 p 值 (9.1)；
3. 解释 p-clud 假定下 $Q$ 为什么是有效 p 值，以及独立均匀时它为什么精确均匀；
4. 推出 Fisher 乘积检验的显式 p 值 (9.2)，并验证 $Q(p_1,0)=\alpha_1$、$Q(\alpha_0,1)=\alpha_0$；
5. 说明反正态组合的整体 p 值为什么等于某个成组序贯设计的分阶段 p 值（$t_1=w_1^2$）；
6. 写出重复 p 值的水平条件 (9.3)、拒绝域 (9.4)，以及 $q_1,q_2$ 的求法与监视性质；
7. 解释重复 p 值为什么保守，以及 $\min\{q_1,q_2\}$ 为什么仍是有效 p 值；
8. 写出 Fisher 最简单情形的 (9.5)、方程 (9.6) 与一般边界 (9.7)，并说明 $h$ 的含义；
9. 复算 9.1.3 的 $Q=0.0271$、$q_1=0.0258$、$q_2=0.0278$ 与 Fisher 的 $0.0375/0.2288$；
10. 写出精确置信限的构造 (9.8)–(9.9)，说明对 $\delta$ 的单调性与「必须遵守停止规则」；
11. 写出重复置信限 (9.10)–(9.11)，说明监视性质与 $\alpha_1=0,\alpha_0=1$ 时的精确性；
12. 复算 9.2.4 的精确区间 $(0.0102;0.641)$、$(0.0738;0.5650)$ 与重复区间；
13. 复算无效停止情形的 $u_1=2.4006$、$u_2=2.0187$、$\tilde l_0=0.203$ 与 $0.724$ 分界；
14. 比较 ML、固定加权、自适应加权与中位无偏四种点估计的构造与性质；
15. 读懂 9.3.5 的模拟设计（情形 A–D、$\delta_1$、$\mathcal R_{\min}/\mathcal R_{\max}$）与图 9.2–9.4 的结论；
16. 说明未知方差、二元数据、多阶段与 CRP/backward mapping 扩展的边界。

## 先修检查

本章把第 4 章的成组序贯 p 值/区间、第 6 章的组合检验、第 7 章的条件功效与第 8 章的样本量重估放在一起。下面几项不熟，读起来会卡。

| 概念 | 在哪讲过 | 一句话回顾 |
|---|---|---|
| 组合检验 | 第 6 章 6.2 节 | 期中 $p_1\le\alpha_1$ 或 $\alpha_1<p_1<\alpha_0$ 且 $C(p_1,p_2)\le c$ 时拒绝 |
| 水平条件 | 第 6 章 (6.1)/(6.4) | $\alpha_1+\int_{\alpha_1}^{\alpha_0}\int_0^1\mathbf 1_{\{C(x,y)\le c\}}dy\,dx=\alpha$ |
| p-clud | 第 6 章 (6.2) | 条件分布随机不小于均匀：$P_{H_0}(p_2\le u\mid p_1)\le u$ |
| 分阶段排序 | 第 4 章 4.1 节 | 早拒绝 > 晚拒绝；同阶段内按充分统计量排序 |
| 成组序贯 p 值 | 第 4 章 (4.4) | 由递归积分给出；反正态组合在预定样本量下与它重合 |
| 重复 p 值 | 第 4 章 4.1.2 节 | 对每个水平 $\nu$ 取同类型边界，取使检验拒绝的最小 $\nu$ |
| 重复置信区间 | 第 4 章 4.1 节 | 把同一组边界用于所有 $H_0^\delta$，区间可每阶段报告 |
| 条件功效 | 第 7 章 7.1 节 | $1-\Phi(\Phi^{-1}(1-\alpha)-\theta\sqrt{\mathcal I})$；样本量重估的依据 |
| 反正态组合函数 | 第 6 章 (6.7) | $C=1-\Phi(w_1\Phi^{-1}(1-p_1)+w_2\Phi^{-1}(1-p_2))$ |
| 二元正态 | 第 1 章 1.2 节 | $\tilde z_2$ 与 $z_1$ 相关系数 $1/\sqrt2$；$F(\cdot,\cdot)$ 为其分布函数 |
| 分阶段 p 值 | 本章 9.2 节 | $p_{k,\delta}=1-\Phi((\hat\theta_k-\delta)/\mathrm{se}_k)$，关于 $\delta$ 非降 |
| 置信区间与检验对偶 | 数理统计 | $\{\delta:\,H_0^\delta\text{ 不被拒绝}\}$ 即置信域 |
| $\chi^2_4$ 尾概率 | 分布理论 | $P(X\ge x)=e^{-x/2}(1+x/2)$，$X\sim\chi^2_4$ |
| 相合性 | 大样本理论 | 样本量趋于无穷时估计依概率趋于真值 |
| 均值/中位无偏 | 估计理论 | 均值等于真值；中位数等于真值（对偏态分布更稳健） |

**建议**：先确认三件事：(i) 期中之后可用的整体 p 值不能是 $p_2$；(ii) 任何「对所有 $H_0^\delta$ 都做一次两阶段检验」的方案，反解出来的 $\delta$ 区间就是置信区间；(iii) 停止规则会改变估计的分布，因此偏倚与区间必须按设计整体计算，而不能只看最后一段数据。

## 9.0　为什么报告环节要重做

先看一个反面例子。设两阶段设计，期中 $p_1=0.30$，于是把第二阶段样本量从计划的 $n_2$ 扩到 $4n_2$；最终 $\bar x_2$ 恰好等于 $\bar x_1$。若把两阶段数据合起来算一个普通 $t$ 区间，会得到一个比实际信息量「更窄」的区间：因为样本量是看着数据改的，$\bar x$ 的分布不再是固定样本下的正态，区间的覆盖率可能系统偏低。第 6.3.4 节对 I 类错误率已经演示过同一种机制；区间与估计的失真只是它的另一面。

本章的基本立场是：**报告量必须与设计的抽样分布相匹配**。具体地：

- **整体 p 值**有两种：分阶段排序的精确 p 值 $Q$（9.1.1）与重复 p 值 $q$（9.1.2）。
- **置信区间**有两种：与 $Q$ 一致的精确置信限 $l^e$（9.2.1）与可在每阶段报告的重复置信限 $l^r$（9.2.2）。
- **点估计**有四种：ML、固定加权 ML、自适应加权 ML、中位无偏（9.3）。

记号统一如下：单侧原假设 $H_0:\theta\le0$，备择 $H_1:\theta>0$；显著水平 $\alpha$；期中拒绝/接受水平 $\alpha_1,\alpha_0$（$\alpha_1<\alpha<\alpha_0\le1$）；组合函数 $C(p_1,p_2)$；第二阶段临界值 $c$，由水平条件确定。剂量 $\delta$ 的平移假设记作 $H_0^\delta:\theta\le\delta$，其分阶段 p 值记作 $p_{k,\delta}$。

> **一句话结构**：本章所有「有效报告量」都是把某个两阶段检验族反解出来的——p 值是「使检验刚好拒绝的水平」，置信限是「使检验刚好不拒绝的 $\delta$」。区别只在于用哪一族检验：固定停止规则的组合检验族给出精确量，对所有 $\delta$ 同时施加同一组边界的检验族给出重复量。

## 9.1　整体 p 值


### 9.1.1　分阶段排序与精确 p 值

分阶段排序在自适应情形的推广很直接：两个结果都停在期中时按 $p_1$ 排序；都继续时按组合函数 $C(p_1,p_2)$ 排序；一个停、一个继续时，停的那个若 $p_1'\le\alpha_1$ 视为证据更强，若 $p_1'\ge\alpha_0$ 视为证据更弱。等价地写成三条互斥规则：

1. 若 $p_1\le\alpha_1$ 或 $p_1\ge\alpha_0$，且 $p_1'\le p_1$，则 $x'\succeq x$；
2. 若 $\alpha_1<p_1<\alpha_0$ 且 $p_1'\le\alpha_1$，则 $x'\succeq x$；
3. 若 $\alpha_1<p_1<\alpha_0$、$\alpha_1<p_1'<\alpha_0$ 且 $C(p_1',p_2')\le C(p_1,p_2)$，则 $x'\succeq x$。

在 $p_1',p_2'$ 独立且均匀的假定下，把三种情形对 $x'$ 求概率，就得到**整体精确 p 值**：

\[
Q(p_1,p_2)=
\begin{cases}
p_1, & p_1\le\alpha_1\ \text{或}\ p_1\ge\alpha_0,\\[2mm]
\alpha_1+\displaystyle\int_{\alpha_1}^{\alpha_0}\int_0^1
\mathbf 1_{\{C(x,y)\le C(p_1,p_2)\}}\,dy\,dx,
& \alpha_1<p_1<\alpha_0.
\end{cases}
\tag{9.1}
\]

第一行来自情形 1：均匀分布下 $P(p_1'\le p_1)=p_1$。第二行来自情形 2 与 3 的概率之和：情形 2 的概率是 $\alpha_1$（$p_1'$ 均匀），情形 3 是在矩形 $(\alpha_1,\alpha_0)\times(0,1)$ 上对指示函数积分。

**三条性质**：

- 只要试验停在期中，$Q=p_1$，与组合函数无关。这是分阶段排序的直接结果，也是它相对重复 p 值最大的优点。
- 继续到第二阶段后，$Q$ 落在 $(\alpha_1,\alpha_0)$ 内；它不会低于 $\alpha_1$，也不会高于 $\alpha_0$。证明见下面对 Fisher 的显式公式。
- $Q$ 与检验决策一致：$Q\le\nu$ 当且仅当嵌套检验族在水平 $\nu$ 拒绝。这里的嵌套族是：$\nu\le\alpha_1$ 或 $\nu\ge\alpha_0$ 时拒绝域为 $\{p_1\le\nu\}$；$\alpha_1<\nu<\alpha_0$ 时拒绝域为 $\{p_1\le\alpha_1\}\cup\{\alpha_1<p_1<\alpha_0,\,C(p_1,p_2)\le c_\nu\}$，$c_\nu$ 由把 (6.1) 中的 $\alpha$ 换成 $\nu$ 得到。

**有效性**。Brannath et al. (2002) 证明：在 p-clud 假定 (6.2) 下，$Q$ 在分布上大于或等于均匀分布，即

\[
P_{H_0}\big(Q(p_1,p_2)\le\nu\big)\le\nu,
\qquad 0\le\nu\le1.
\]

因此 $Q$ 是有效的整体 p 值。若 $p_1,p_2$ 独立且精确均匀（非严格保守），则 $Q$ 也精确均匀，即 $P_{H_0}(Q\le\nu)=\nu$。

#### Fisher 乘积检验的显式公式

取 $C(p_1,p_2)=p_1p_2$，则 (9.1) 的积分可算。对 $p_1p_2>\alpha_1$，用恒等式

\[
\int_{\alpha_1}^{\alpha_0}\int_0^1
\mathbf 1_{\{xy\le p_1p_2\}}\,dy\,dx
=p_1p_2-\alpha_1+p_1p_2\big(\ln\alpha_0-\ln(p_1p_2)\big),
\]

以及非随机截断性质

\[
\{(x,y)\in[0,1]^2:\,x\le p_1p_2\}
\subseteq
\{(x,y)\in[0,1]^2:\,xy\le p_1p_2\},
\]

可得

\[
Q(p_1,p_2)=
\begin{cases}
p_1, & p_1\le\alpha_1\ \text{或}\ p_1\ge\alpha_0,\\[1mm]
\alpha_1+p_1p_2\big(\ln\alpha_0-\ln\alpha_1\big),
& \alpha_1<p_1<\alpha_0,\ p_1p_2\le\alpha_1,\\[1mm]
p_1p_2+p_1p_2\big(\ln\alpha_0-\ln(p_1p_2)\big),
& \alpha_1<p_1<\alpha_0,\ p_1p_2>\alpha_1.
\end{cases}
\tag{9.2}
\]

**边界性质**：固定 $p_1\in(\alpha_1,\alpha_0)$，令 $p_2\to0$，则 $p_1p_2\le\alpha_1$ 且 $Q\to\alpha_1$；令 $p_1\to\alpha_0$ 且 $p_2=1$，则 $p_1p_2=\alpha_0>\alpha_1$，$Q=\alpha_0+\alpha_0(\ln\alpha_0-\ln\alpha_0)=\alpha_0$。中间值介于二者之间（对 $x=p_1p_2$ 求导即可看出 $x(1+\ln\alpha_0-\ln x)$ 在 $x\le\alpha_0$ 上非降）。因此**继续后整体 p 值不可能低于 $\alpha_1$，也不可能高于 $\alpha_0$**。

这条性质值得停下来想一想。假设第二阶段把样本量扩到很大，数据与第一阶段完全一致，$Q$ 仍然不会低于 $\alpha_1$。若 $\alpha_1=0.00768$ 而 $\alpha=0.025$，这意味着即使第二阶段证据极强，报告出的整体 p 值也停在 $0.00768$ 附近，无法继续变小。原书承认这「可能招致质疑」，但同时指出它是「停在期中时 $Q=p_1$」这一有利性质的连带结果：两条性质来自同一个排序，不能只要一条。

#### 反正态组合的整体 p 值

若 $C$ 取反正态（或加权 z 分数）组合函数，权重 $w_1,w_2$，则 (9.1) 等于第 4 章成组序贯设计的分阶段排序 p 值，其中**期中信息分数 $t_1=w_1^2$**，序贯 z 分数为 $z_1$ 与 $\tilde z_2=w_1z_1+w_2z_2$。特别地，若权重按预定的信息分数选取（$w_1=\sqrt{t_1}$、$w_2=\sqrt{1-t_1}$），且实际样本量与预定一致，则整体 p 值与本来的成组序贯设计完全重合。这条等价性是第 6 章「组合检验推广成组序贯」的回报：成组序贯的所有 p 值/区间公式都可以直接搬过来，只需把检验统计量换成 $\tilde z_2$。

对本章的等权情形 $w_1=w_2=1/\sqrt2$，$Q$ 有简单的二元正态表达：当 $\alpha_1<p_1<\alpha_0$ 时，

\[
Q(p_1,p_2)=1-F\Big(\Phi^{-1}(1-\alpha_1),\ \Phi^{-1}\big(1-C(p_1,p_2)\big)\Big),
\tag{9.1'}
\]

其中 $F(\cdot,\cdot)$ 是相关系数 $1/\sqrt2$ 的二元标准正态分布函数。这个表达式在数值上非常方便：给定 $p_1,p_2$，算 $C$，再算一次二元正态尾概率即可。9.1.3 的 $0.0271$ 就是这样得到的（复算见下）。

> **图 9.1 的读法**：原书图 9.1 画的是 Fisher 乘积在 $\alpha_1=0.20$、$\alpha_0=0.60$ 下的 $Q(p_1,p_2)$ 曲面。取这两个值纯粹是为了让曲面在图上展开，它们不对应任何实际的 $\alpha=0.025$ 设计。看三件事：(i) 在 $p_1\le0.2$ 与 $p_1\ge0.6$ 的区域，曲面就是平面 $Q=p_1$；(ii) 在带状区域 $0.2<p_1<0.6$ 内，曲面被夹在 $0.2$ 与 $0.6$ 之间；(iii) 沿 $p_2=0$ 的边缘，曲面高度恒为 $0.2$，沿 $(p_1,p_2)=(\alpha_0,1)$ 的角点高度为 $0.6$。

### 9.1.2　重复 p 值

重复 p 值不走样本空间排序，而是走「一族边界」。对每个显著性水平 $\nu\in[0,1]$，取一族第一阶段拒绝水平 $\alpha_{1,\nu}<\nu$、接受水平 $\alpha_{0,\nu}>\nu$ 与第二阶段临界值 $c_\nu$，要求

\[
\alpha_{1,\nu}+\int_{\alpha_{1,\nu}}^{\alpha_{0,\nu}}
\mathbf 1_{\{C(x,y)\le c_\nu\}}\,dy\,dx=\nu.
\tag{9.3}
\]

对给定的试验结果 $(p_1,p_2)$，**重复 p 值**定义为使检验刚好拒绝 $H_0$ 的最小 $\nu$，即 $(p_1,p_2)$ 落在拒绝域

\[
R_\nu=\{p_1\le\alpha_{1,\nu}\}\cup\{p_1\le\alpha_{0,\nu},\,C(p_1,p_2)\le c_\nu\}
\tag{9.4}
\]

之外的最小 $\nu$。实际计算分两种情形：

- **试验停在第一阶段**：$q_1=\sup\{\nu:\,p_1>\alpha_{1,\nu}\}$。若 $\alpha_{1,\nu}$ 关于 $\nu$ 严格递增且连续，$q_1$ 是方程 $p_1=\alpha_{1,\nu}$ 的唯一根。
- **试验继续到第二阶段**：$q_2=\sup\{\nu:\,p_1>\alpha_{0,\nu}\ \text{或}\ C(p_1,p_2)>c_\nu\}$。若 $\alpha_{0,\nu}$ 与 $c_\nu$ 都严格递增且连续，则分别求 $p_1=\alpha_{0,\nu}$ 的根 $\nu_0$ 与 $C(p_1,p_2)=c_\nu$ 的根 $\nu_2$，取

\[
q_2=\max\{\nu_0,\nu_2\}.
\]

若边界不单调但连续，则用网格搜索代替求根。注意 $\nu_0$ 只依赖 $p_1$：当 $\nu_0>\nu_2$ 时，第二阶段的重复 p 值退化为第一阶段的值，第二阶段数据没有被利用。这是重复 p 值的一个缺点；$\alpha_{0,\nu}$ 越接近 1，这种情形越少。特别地，没有约束性无效界（$\alpha_0=1$）时可取 $\alpha_{0,\nu}=1$，此时 $q_2=\nu_2$ 恒成立。

**监视性质**。这是重复 p 值最重要的性质：$q_1$ 可以在期中报告，然后**自由决定**停止还是继续；若继续，第二阶段报告 $q_2$。若 $S\in\{1,2\}$ 是试验停止的阶段，则 $q_S$ 是有效 p 值，**与停止的时间与理由无关**。证明的关键是：水平为 $\nu$ 的拒绝域 $R_\nu$ 的 I 类错误率不超过 $\nu$，即使「总是进入第二阶段、只要任一阶段数据落入 $R_\nu$ 就拒绝」这个最不利的停止规则也如此。任何真实停止规则都不会比「总是继续」更容易犯 I 类错误。

**保守性的代价**。只要不遵循「总是继续」这条最大化 I 类错误的规则，$q_S$ 乃至更小的 $\min\{q_1,q_2\}$ 都严格保守；遵循预定停止规则 $S=1+\mathbf 1_{\{\alpha_1<p_1<\alpha_0\}}$ 时尤其如此。保守性无法在不限制停止规则的前提下消除（Brannath et al., 2003）。所以两种 p 值各有边界：精确 p 值要求遵守预定停止规则；重复 p 值允许自由停止，但付出保守性。

#### 反正态组合的重复 p 值（WT 族）

取 Wang–Tsiatis 族、参数 $\Delta$ 固定。对每个 $\nu$，令

\[
\alpha_{1,\nu}=1-\Phi\big(c_{\mathrm{WT}}(\nu,\Delta)\big),
\qquad
c_\nu=1-\Phi\big(c_{\mathrm{WT}}(\nu,\Delta)\,2^{\Delta-0.5}\big),
\]

其中 $c_{\mathrm{WT}}(\nu,\Delta)$ 由水平 $\nu$ 的 WT 设计确定（关于 $\nu$ 递减）。由于组合函数等权，$C(p_1,p_2)=1-\Phi\{(\Phi^{-1}(1-p_1)+\Phi^{-1}(1-p_2))/\sqrt2\}$。$q_1$ 由 $p_1=1-\Phi(c_{\mathrm{WT}}(\nu,\Delta))$ 求根，$q_2$ 由 $C(p_1,p_2)=1-\Phi(c_{\mathrm{WT}}(\nu,\Delta)2^{\Delta-0.5})$ 求根。等权时两式都可化成二元正态尾概率，9.1.3 直接给数。

#### Fisher 乘积检验的重复 p 值

先看最简单情形：$\alpha_0=1$，$\alpha_1=c=\exp(-\chi^2_{4,1-\alpha}/2)$。自然的边界族是

\[
\alpha_{0,\nu}=1,\qquad
\alpha_{1,\nu}=c_\nu=\exp\big(-\chi^2_{4,1-\nu}/2\big),
\qquad 0\le\nu\le1 .
\]

由此得到

\[
q_1=1-F_{\chi^2_4}\big(-2\ln p_1\big),
\qquad
q_2=1-F_{\chi^2_4}\big(-2\ln(p_1p_2)\big).
\tag{9.5}
\]

因为 $X\sim\chi^2_4$ 时 $P(X\ge x)=e^{-x/2}(1+x/2)$，所以 $q_2=p_1p_2-p_1p_2\ln(p_1p_2)$。当 $p_1p_2>\alpha_1$ 时，$q_2$ 与 (9.2) 的精确 $Q$ 完全相同；当 $p_1p_2\le\alpha_1$ 时，精确 $Q$ 更大（见 9.1.3 的数值）。

若 $\alpha_1>c$ 和/或 $\alpha_0<1$，需要把第一阶段水平扩展成族。原书给出两条路线：

**(a) 同类型边界 + 非随机截断修正。** 先由水平条件定出

\[
c=\frac{\alpha-\alpha_1}{\ln\alpha_0-\ln\alpha_1},
\]

并要求非随机截断 $c\le\alpha_1$。对每个 $\nu$ 用同一类型的第一阶段边界 $\alpha_{1,\nu}$、$\alpha_{0,\nu}$，若算出的 $c_\nu>\alpha_{1,\nu}$，则不能再用 $\alpha_{1,\nu}$ 作拒绝界，改用共同边界 $c_\nu=\alpha_{1,\nu}$，它由

\[
c_\nu\big(1+\ln(\alpha_{0,\nu})-\ln(c_\nu)\big)=\nu
\tag{9.6}
\]

求根。这样得到的边界关于 $\nu$ 可能不单调（但连续），$q_1,q_2$ 要用网格搜索。

**(b) 固定比值法（9.7）。** 固定 $\eta_1=\alpha_1/\alpha$、$\eta_0=\alpha_0/\alpha$，令 $\alpha_{1,\nu}=\nu\eta_1$、$\alpha_{0,\nu}=\nu\eta_0$，以及 $c_\nu=\nu c/\alpha$（在 $\alpha_{0,\nu}<1$ 即 $\nu<\varpi_0:=\eta_0^{-1}$ 时）。对 $\nu\ge\varpi_0$ 改取 $\alpha_{0,\nu}=1$、$\alpha_{1,\nu}=\nu\eta_1$、$c_\nu=\nu(1-\eta_1)/(-\ln(\eta_1\nu))$，直到非随机截断 $c_\nu\le\alpha_{1,\nu}$ 不再成立；其后取 $\alpha_{0,\nu}=1$、$\alpha_{1,\nu}=c_\nu=\exp(-\chi^2_{4,1-\nu}/2)$。转折点是

\[
\varpi_0=\eta_0^{-1},
\qquad
\varpi_1=\eta_1^{-1}\exp\big(1-\eta_1^{-1}\big).
\]

于是

\[
\alpha_{1,\nu}=
\begin{cases}
\nu\eta_1, & \nu<\varpi_1,\\
\exp(-\chi^2_{4,1-\nu}/2), & \nu\ge\varpi_1,
\end{cases}
\qquad
\alpha_{0,\nu}=
\begin{cases}
\nu\eta_0, & \nu<\varpi_0,\\
1, & \nu\ge\varpi_0,
\end{cases}
\]

以及

\[
c_\nu=
\begin{cases}
\nu c/\alpha, & \nu<\varpi_0,\\
\nu(1-\eta_1)/(-\ln(\eta_1\nu)), & \varpi_0\le\nu<\varpi_1,\\
\exp(-\chi^2_{4,1-\nu}/2), & \nu\ge\varpi_1.
\end{cases}
\]

这些边界按构造连续且严格递增，非随机截断自动满足。第一阶段的重复 p 值为

\[
q_1=
\begin{cases}
p_1/\eta_1, & p_1<\varpi_1\eta_1,\\
1-F_{\chi^2_4}(-2\ln p_1), & p_1\ge\varpi_1\eta_1.
\end{cases}
\]

设 $h:(0,\infty)\to(0,1)$ 是严格递增函数 $\nu\mapsto\nu/(-\ln\nu)$ 的反函数，则第二阶段的重复 p 值为

\[
q_2=
\begin{cases}
\max\{p_1p_2\,\alpha/c,\ p_1/\eta_0\}, & p_1p_2<\varpi_0c/\alpha,\\[1mm]
h\big(p_1p_2/(1/\eta_1-1)\big)/\eta_1,
& \varpi_0c/\alpha\le p_1p_2<\exp(-\chi^2_{4,1-\varpi_1}/2),\\[1mm]
1-F_{\chi^2_4}(-2\ln(p_1p_2)),
& p_1p_2\ge\exp(-\chi^2_{4,1-\varpi_1}/2).
\end{cases}
\tag{9.7}
\]

第一行的 max 来自第二阶段拒绝规则 $p_1\le\alpha_{0,\nu}$；第二行来自 $c_\nu$ 的中间分支（解出 $\nu$ 后除以 $\eta_1$）；第三行回到 $\chi^2_4$ 尾概率。若 $\alpha_0=1$，取 $\varpi_0=0$，第一行消失。

> **复算核对**：本讲用 $\alpha=0.025$、$\alpha_1=0.01$、$\alpha_0=0.5$ 验证 (9.7)。此时 $\eta_1=0.4$、$\eta_0=20$、$c=0.003834$、$\varpi_0=0.05$、$\varpi_1=0.5578$。对 $p_1=0.001/0.008/0.02$，闭式 $q_1$ 与「解 $\alpha_{1,\nu}=p_1$」的数值根完全一致；对三组 $(p_1,p_2)$ 覆盖三个分支，闭式 $q_2$ 与「解 $c_\nu=p_1p_2$」的数值根一致到 $10^{-4}$ 以内（中间分支的 $h$ 用二分法）。完整输出见「复算记录」。

### 9.1.3　数值示例

继续用 9.2.4 的设计：单侧 $\alpha=0.025$，WT 族 $\Delta=0.25$，等权反正态组合。由表 2.4 的 $c_{\mathrm{WT}}=2.4239$ 得

\[
\begin{aligned}
\alpha_1 &= 1-\Phi(2.4239)=0.00768,\\
c &= 1-\Phi(2.4239\times2^{-0.25})=1-\Phi(2.0382)=0.0208,
\end{aligned}
\]

对应 $u_1=2.424$、$u_2=2.038$。

**整体精确 p 值**。若 $p_1=0.06$、$p_2=0.1026$，则 $C(p_1,p_2)=0.0230$。由 (9.1')：

\[
Q=1-F\big(\Phi^{-1}(1-0.00768),\ \Phi^{-1}(1-0.0230)\big)
=1-F(2.4239,\,2.0000)=0.0271 .
\]

**第一阶段的重复 p 值**。若 $p_1=0.008$（略高于 $\alpha_1=0.00768$），则

\[
q_1=1-F\big(\Phi^{-1}(1-0.008),\ \Phi^{-1}(1-0.008)\cdot2^{-0.25}\big)=0.0258,
\]

远大于 $p_1=0.008$。为什么？因为要让检验在水平 $\nu$ 下于第一阶段拒绝，需要 $p_1\le\alpha_{1,\nu}$；$p_1$ 只比 $\alpha_1$ 大一点，对应的 $\nu$ 却要大到 $0.0258$，才能使 $\alpha_{1,\nu}$ 升到 $0.008$。这也说明重复 p 值在第一阶段非常保守。

**第二阶段的重复 p 值**。同一个 $C=0.0230$ 给出

\[
q_2=1-F\big(\Phi^{-1}(1-0.0230)\cdot2^{0.25},\ \Phi^{-1}(1-0.0230)\big)=0.0278,
\]

只比精确 $Q=0.0271$ 大一点。两种 p 值都与检验决策一致：$p_1>0.00768$ 且 $C=0.0230>c=0.0208$，不拒绝；对应 $Q,q_2$ 都大于 $0.025$。

**Fisher 乘积**。取最简单情形 $\alpha_0=1$、$\alpha_1=c=\exp(-\chi^2_{4,0.975}/2)=0.0038$。当 $p_1=0.06$、$p_2=0.1026$ 时，$p_1p_2=0.00616>\alpha_1$，由 (9.2) 第三行

\[
Q=p_1p_2-p_1p_2\ln(p_1p_2)=0.0375 .
\]

重复 p 值为

\[
q_1=1-F_{\chi^2_4}(-2\ln0.06)=0.2288,
\qquad
q_2=1-F_{\chi^2_4}(-2\ln0.00616)=0.0375 .
\]

这里 $q_2$ 与 $Q$ 恰好相等，因为 $p_1p_2>\alpha_1$。若 $p_1p_2\le\alpha_1$，情况不同：取 $p_1p_2=0.001$，精确值为

\[
Q=\alpha_1+p_1p_2(\ln1-\ln\alpha_1)=0.0038+0.001\times5.572=0.00937,
\]

而重复值为 $q_2=0.001-0.001\ln0.001=0.00791$。精确值更大，差距来自非随机截断：在 $p_1p_2\le\alpha_1$ 的区域，$Q$ 还要把「$p_1'\le p_1p_2$ 即已拒绝」的那部分概率算进去，而 $q_2$ 只按 $c_\nu$ 边界算。

> **小结**：$q_1$ 可以远大于 $p_1$（第一阶段保守性最强）；$q_2$ 在 $p_1p_2>\alpha_1$ 时与精确 $Q$ 相同，在 $p_1p_2\le\alpha_1$ 时小于 $Q$。两种 p 值都可用于报告，但要说明用的是哪一种。

## 9.2　自适应置信区间

ICH E9 要求至少对主要疗效参数同时报告估计值与置信区间。忽略序贯与自适应本质的通常区间一般无效，不能直接使用。构造思路与第 4 章成组序贯相同：把一族自适应检验施加于所有可能的参数值，再反解。

本节假定疗效参数 $\theta$ 有方向：$\theta>0$ 表示达到目标（疗效或非劣效），$H_0:\theta\le0$ 是主要假设。非劣效情形可通过平移把界值吸收进 $\theta$（令 $\theta=\mu_1-\mu_2-\theta_0$）。

对每个 $\delta$，考虑 $H_0^\delta:\theta\le\delta$，并用**分阶段 p 值**

\[
p_{k,\delta}=1-\Phi\Big(\frac{\hat\theta_k-\delta}{\mathrm{se}_k}\Big),
\qquad k=1,2,
\tag{9.8a}
\]

来检验。$\hat\theta_k$ 是第 $k$ 阶段的估计，$\mathrm{se}_k$ 是其标准误（或其估计）；两阶段样本来自相互独立的患者队列。关键性质：$p_{k,\delta}$ 在每个样本点上关于 $\delta$ **非降**。下面几乎所有构造都依赖这一条。

### 9.2.1　精确置信限

分阶段排序可以稍作修改后用于 $H_0^\delta$：排序 $\succeq_\delta$ 与 9.1.1 的三条规则相同，只把第 3 条换成

4. $\alpha_1<p_1<\alpha_0$、$\alpha_1<p_1'<\alpha_0$ 且 $C(p_{1,\delta}',p_{2,\delta}')\le C(p_{1,\delta},p_{2,\delta})$。

即：**组合函数作用于平移后的 p 值 $p_{k,\delta}$，其余条件仍用原始 $p_k$**。这样做的理由：检验 $H_0^\delta$ 时，$p_{k,\delta}$ 在 $\theta=\delta$ 下（渐近）均匀，拿它进组合函数是自然的；而保留原始 $p_k$ 在其余条件中，是为了让覆盖率精确。

对反正态/加权 z 分数组合，第 3 条与第 4 条等价。因为

\[
\tilde z_{2,\delta}=w_1z_{1,\delta}+w_2z_{2,\delta}
=\tilde z_2-\Big(\frac{w_1}{\mathrm{se}_1}+\frac{w_2}{\mathrm{se}_2}\Big)\delta,
\tag{9.8}
\]

这是 $\tilde z_2$ 的常数平移，不改变排序。由此 $C(p_{1,\delta},p_{2,\delta})$ 对 $C(p_1,p_2)$ 的排序与 $\tilde z_{2,\delta}$ 对 $\tilde z_2$ 的排序一致。当权重按预定信息分数选取且实际样本量与预定一致时，组合检验的精确区间与成组序贯设计的精确区间重合。

定义平移后的边界

\[
\alpha_{1,\delta}=1-\Phi\big(\Phi^{-1}(1-\alpha_1)-\delta/\mathrm{se}_1\big),
\qquad
\alpha_{0,\delta}=1-\Phi\big(\Phi^{-1}(1-\alpha_0)-\delta/\mathrm{se}_1\big),
\]

则 1., 2., 4. 分别等价于用 $p_{1,\delta},p_{2,\delta}$ 表述的 $1.',2.',4.'$。于是

\[
P_\delta(x'\succeq_\delta x)=Q_\delta(p_{1,\delta},p_{2,\delta}),
\]

其中

\[
Q_\delta(p_{1,\delta},p_{2,\delta})=
\begin{cases}
p_{1,\delta}, & p_1\le\alpha_1\ \text{或}\ p_1\ge\alpha_0,\\[2mm]
\alpha_{1,\delta}+\displaystyle\int_{\alpha_{1,\delta}}^{\alpha_{0,\delta}}\int_0^1
\mathbf 1_{\{C(x,y)\le C(p_{1,\delta},p_{2,\delta})\}}\,dy\,dx,
& \alpha_1<p_1<\alpha_0.
\end{cases}
\tag{9.9}
\]

(9.9) 的右端正是针对 $H_0^\delta$、组合函数 $C$、边界 $\alpha_{1,\delta},\alpha_{0,\delta}$ 的组合检验的整体精确 p 值 (9.1)，只是作用在 $p_{1,\delta},p_{2,\delta}$ 上。由于 $\alpha_{1,\delta}$ 关于 $\delta$ 递增，且指示函数的积分区域

\[
R_\delta=\{x\le\alpha_{1,\delta}\}\cup\{x\le\alpha_{0,\delta},\,C(x,y)\le C(p_{1,\delta},p_{2,\delta})\}
\]

随 $\delta$ 增大，$Q_\delta$ 在每个样本点上关于 $\delta$ 递增。因此自适应置信域

\[
\{\delta:\,P_\delta(x'\succeq_\delta x)>\alpha\}
\]

是一个单侧区间 $(l^e_{2,\theta};\infty)$，下界是 $Q_\delta=\alpha$ 在 $\delta$ 上的唯一解。求法：对每个 $\delta$ 用数值积分算 (9.9)，再用数值求根。

**停在一期时**：$p_1\le\alpha_1$ 或 $p_1\ge\alpha_0$，$l^e_{1,\theta}$ 是 $p_{1,\delta}=\alpha$ 的解，即通常的 $(1-\alpha)$ 下置信限

\[
l^e_{1,\theta}=\hat\theta_1-\Phi^{-1}(1-\alpha)\,\mathrm{se}_1 .
\]

**关键限制**：$l^e_{k,\theta}$ 只有在研究者**遵守预定停止规则**时才能算。若某个样本点 $x$ 违反了「$p_1\le\alpha_1$ 或 $p_1\ge\alpha_0$ 才停」的规则（例如 $p_1=0.3$ 时停试），那么对 $x$ 的排序 $\succ_\delta$ 没有定义，公式随之失效。这是精确区间与重复区间的根本区别。

**特例 $\alpha_1=0$、$\alpha_0=1$**：试验总继续。此时对所有 $\delta$ 取 $\alpha_{1,\delta}=0$、$\alpha_{0,\delta}=1$，$Q_\delta=\int_0^1\int_0^1\mathbf 1_{\{C(x,y)\le C(p_{1,\delta},p_{2,\delta})\}}dy\,dx$。由水平条件，$Q_\delta=\alpha$ 等价于 $C(p_{1,\delta},p_{2,\delta})=c$。所以此时精确下界可由解后一个方程直接得到，不必做数值积分。

### 9.2.2　重复置信限

把同样的第一阶段水平 $\alpha_1,\alpha_0$、组合函数 $C$ 与临界值 $c$ 用于所有 $H_0^\delta$，配合平移 p 值 $p_{k,\delta}$：

- 第一阶段拒绝 $H_0^\delta$ 当 $p_{1,\delta}\le\alpha_1$。反解得

\[
l^r_{1,\theta}=\hat\theta_1-\Phi^{-1}(1-\alpha_1)\,\mathrm{se}_1,
\]

即水平 $1-\alpha_1$ 的通常下界。

- 第二阶段拒绝 $H_0^\delta$ 当 $p_{1,\delta}<\alpha_0$ 且 $C(p_{1,\delta},p_{2,\delta})\le c$。若 $\alpha_0<1$，由 $p_{1,\delta}=\alpha_0$ 得

\[
\tilde l_{0,\theta}=\hat\theta_1-\Phi^{-1}(1-\alpha_0)\,\mathrm{se}_1 .
\tag{9.10}
\]

由 $C(p_{1,\delta},p_{2,\delta})=c$ 得唯一解 $\tilde l_{2,\theta}$（$p_{1,\delta},p_{2,\delta}$ 关于 $\delta$ 递增，$C$ 关于两个自变量递增）。第二阶段重复区间为

\[
(l^r_{2,\theta};\infty),
\qquad
l^r_{2,\theta}=
\begin{cases}
\tilde l_{2,\theta}, & \alpha_0=1,\\
\min\{\tilde l_{0,\theta},\tilde l_{2,\theta}\}, & \alpha_0<1.
\end{cases}
\]

**监视性质**：不论试验停在哪个阶段、因何停止，都可以报告 $(l^r_{k,\theta};\infty)$。这是第一阶段区间与第二阶段区间交集覆盖率正确的推论。

**$\alpha_1=0$、$\alpha_0=1$ 时**：$l^r_\theta$ 与 $\tilde l_{2,\theta}$ 重合，也与精确下界 $l^e_\theta$ 重合。此时重复区间具有精确覆盖率。

**反正态显式解**。若 $C$ 为反正态型，由 $C(p_{1,\delta},p_{2,\delta})=c$ 可解出

\[
\tilde l^r_{2,\theta}
=\tilde\theta-\frac{\Phi^{-1}(1-c)}{w_1/\mathrm{se}_1+w_2/\mathrm{se}_2},
\qquad
\tilde\theta=\frac{\hat\theta_1w_1/\mathrm{se}_1+\hat\theta_2w_2/\mathrm{se}_2}
{w_1/\mathrm{se}_1+w_2/\mathrm{se}_2}.
\tag{9.11}
\]

当 $\alpha_1=0$、$\alpha_0=1$ 时，$\Phi^{-1}(1-c)$ 恰是标准正态的 $z_\alpha$（因为 $w_1\Phi^{-1}(1-p_1)+w_2\Phi^{-1}(1-p_2)$ 在 $p_1,p_2$ 独立均匀时服从标准正态），于是 (9.11) 化为通常的 $\tilde\theta-z_\alpha\mathrm{se}_{\tilde\theta}$，$\mathrm{se}_{\tilde\theta}=(w_1/\mathrm{se}_1+w_2/\mathrm{se}_2)^{-1}$。这再次说明：无提前停止时，重复区间也是精确的。

### 9.2.3　双侧置信区间

多数确证性试验只需单侧下界；但等效性试验、上市后优效性试验等需要双侧。把自适应设计视为对

\[
H_0^{(-)}:\theta\le0
\qquad\text{与}\qquad
H_0^{(+)}:\theta\ge0
\]

的两个单侧自适应检验（第 6.4 节）。下界按前述方法算；上界先对 $H_0^{(+)}$ 算 p 值（把 $\hat\theta_k-\delta$ 的符号与方向对调），再套同一原理反解。单侧 $\alpha$ 检验对应的双侧区间是 $(1-2\alpha)$ 水平；常用「单侧 2.5%、双侧 95%」的约定。

### 9.2.4　数值示例

设计同 9.1.3：$\alpha_1=0.00768$、$c=0.0208$（$u_1=2.424$、$u_2=2.038$），等权反正态，$n_1=n_2=20$，$\sigma^2=1$ 已知。观测 $\bar x_1=0.32$、$\bar x_2=0.35$。于是

\[
p_{1,0}=1-\Phi(0.32\sqrt{20})=0.0762,
\qquad
p_{2,0}=1-\Phi(0.35\sqrt{20})=0.0588,
\]

\[
\tilde z_2=\frac{\Phi^{-1}(1-0.0762)+\Phi^{-1}(1-0.0588)}{\sqrt2}=2.1187 .
\]

**精确区间**（$n_2=20$）。由 (9.8)/(9.9)（$\alpha_{0,\delta}=1$），下界是

\[
P\Big(Z_1\ge u_1-\frac{\delta}{\sigma}\sqrt{\tilde n_1}\Big)
+P\Big(Z_1<u_1-\frac{\delta}{\sigma}\sqrt{\tilde n_1},\
\tilde Z_2\ge\tilde z_2-\frac{\delta}{\sigma}\frac{\sqrt{\tilde n_1}+\sqrt{\tilde n_2}}{\sqrt2}\Big)
=\alpha
\tag{9.12}
\]

的解，得 $l^e_{2,\theta}=0.0102$。上界由

\[
F\Big(u_1-\frac{\delta}{\sigma}\sqrt{\tilde n_1},\
\tilde z_2-\frac{\delta}{\sigma}\frac{\sqrt{\tilde n_1}+\sqrt{\tilde n_2}}{\sqrt2}\Big)=\alpha
\tag{9.13}
\]

解得 $0.641$。故基于分阶段排序的双侧 95% 区间为 $(0.0102;\,0.641)$。

当实际样本量等于预定值时，这个区间与经典成组序贯设计的精确区间相同。若第二阶段样本量被数据驱动地改为 $\tilde n_2=60$，同样的均值给出 $(0.0738;\,0.5650)$：区间变窄，但**位置**改变，因为它按实际信息量重新加权了两阶段。

**重复区间**。由 (9.11) 及 $\mathrm{se}_k=\sigma/\sqrt{n_k}$，

\[
l^r_{1,\delta}=\bar x_1-u_1\frac{\sigma}{\sqrt{\tilde n_1}},
\qquad
l^r_{2,\delta}
=\frac{\sqrt{\tilde n_1}\bar x_1+\sqrt{\tilde n_2}\bar x_2}{\sqrt{\tilde n_1}+\sqrt{\tilde n_2}}
-u_2\frac{\sqrt2\sigma}{\sqrt{\tilde n_1}+\sqrt{\tilde n_2}},
\]

上界把减号换成加号。$\tilde n_1=\tilde n_2=20$ 时

\[
l^r_{1,\delta}=-0.222,\quad l^r_{2,\delta}=0.0127,
\qquad
u^r_{1,\delta}=0.862,\quad u^r_{2,\delta}=0.657 .
\]

$\tilde n_2=60$ 时 $l^r_{2,\delta}=0.103$、$u^r_{2,\delta}=0.575$（第一阶段不变）。

**比较**：

- 第一阶段的重复区间 $(-0.222;0.862)$ 明显宽于精确区间——因为它用的是调整后水平 $1-\alpha_1=0.99232$ 而非 $0.975$。
- 第二阶段重复区间的下界更大（$0.0127>0.0102$），区间长度在 $n_2=20$ 时略长、在 $n_2=60$ 时略短。
- 精确区间要求遵守预定停止规则；重复区间随时可报。二者的取舍与 p 值情形一致。

**rpact 的差异**。原书用 rpact 复现时指出：重复区间被精确复现，但最终（分阶段排序）区间略有不同，因为 rpact 在 (9.13) 中用两阶段合并标准差。本例合并标准差为

\[
\hat\sigma=\Big(\frac{(n_1-1)+(n_2-1)+n_1(0.32-\bar x)^2+n_2(0.35-\bar x)^2}{n_1+n_2-1}\Big)^{1/2},
\]

$n_2=20$ 时 $0.9872$，$n_2=60$ 时 $0.9937$。把这两个值代入 (9.13)，用 rpact 的区间端点回代，恰得 $\alpha=0.025$。本机未安装 rpact，复算脚本用书中给出的 $0.9872/0.9937$ 按 (9.12)/(9.13) 重算，得到 $(0.0101;0.6330)$ 与 $(0.0734;0.5614)$——方向与书中叙述一致（区间略窄、位置略移），但具体端点依赖 rpact 的方差估计细节，本讲不声称与 rpact 输出逐位一致。

**无效停止情形**。设第一阶段有约束性无效界：$p_1>0.30$ 即停。水平条件

\[
1-\Phi(\Phi^{-1}(1-0.30))
-F(u_1,u_2)+F(\Phi^{-1}(1-0.30),u_2)=0.025,
\qquad u_2=u_1 2^{-0.25},
\]

数值解得 $u_1=2.4006$、$u_2=2.0187$（对应 $\alpha_1=0.00818$、$c=0.0218$）。当 $\tilde n_1=\tilde n_2=20$ 时，

\[
(-0.217;\,0.856)
\qquad\text{与}\qquad
(0.0158;\,0.654)
\]

依次对应第一、第二阶段；两者都比无无效停止时更窄。第二阶段的下界以

\[
\tilde l_{\delta,0}=\bar x_1-\Phi^{-1}(1-\alpha_0)\frac{\sigma}{\sqrt{\tilde n_1}}=0.203
\tag{9.10'}
\]

为界：当 $\bar x_2$ 增大到 $0.724$ 时，下界不再变化，区间为 $(0.203;0.841)$；$\bar x_2=2$ 时区间为 $(0.203;1.479)$，只有上界在变。原书解释：这是用略小的临界值 $u_1,u_2$ 换来的「代价」。若调整后的临界界值小于固定样本的通常临界水平，试验结束时的重复区间可能比通常的 $(1-\alpha)$ 固定样本区间还窄，这时需要特别谨慎。

## 9.3　点估计

停止规则与数据驱动的样本量使通常的 ML 估计有偏，且 ML 不一定落在自适应置信区间内。文献提出多种替代估计。本节按「不依赖预先指定的适应规则」的标准，比较四种估计的偏倚与均方误差。

先明确评价标准。偏倚刻画系统性偏离；方差刻画精密度。二者都重要：一个均值无偏但方差很大的估计（例如只用第一阶段均值）与一个偏倚很大的估计同样不可接受。因此比较的重点是**均方误差**（MSE = 方差 + 偏倚²），同时看偏倚与分位数。

### 9.3.1　极大似然估计

两阶段数据的似然为 $\prod_{i=1}^{n_1+\tilde n_2}f_\theta(x_i)$。正态均值 $\theta=\mu$ 的 ML 估计是总均值

\[
\bar x=\frac{n_1\bar x_1+\tilde n_2\bar x_2}{n_1+\tilde n_2}
=\frac{\bar x_1+\mathcal R\bar x_2}{1+\mathcal R},
\qquad
\mathcal R=\tilde n_2/n_1 .
\]

令 $v=1/(1+\mathcal R)$。给定 $\bar x_1$ 与 $\tilde n_2$ 时 $\bar x_2$ 的条件均值为 $\mu$，故

\[
E_\mu(\bar x)-\mu
=E_\mu\big(v(\bar x_1-\mu)\big)
=\mathrm{Cov}_\mu\Big(\frac{1}{1+\mathcal R},\ \bar x_1\Big).
\tag{9.14}
\]

这条公式（Liu et al., 2002）把偏倚完全归因于「$1/(1+\mathcal R)$ 与 $\bar x_1$ 的协方差」：

- 若 $\tilde n_2$ 随 $\bar x_1$ 增大而减小（$\mathcal R$ 与 $\bar x_1$ 负相关），则 $v=1/(1+\mathcal R)$ 与 $\bar x_1$ 正相关，偏倚为正。条件功效驱动的样本量重估属于这一类：$\bar x_1$ 越大，达到目标 CP 所需 $n_2$ 越少（第 7.1 节）。成组序贯的提前停止也属于这一类。
- 若 $\tilde n_2$ 随 $\bar x_1$ 增大（无效规则在 $\bar x_1$ 小时停试、治疗选择在效应小时终止某些组），偏倚为负。
- 若二者无明显单调关系（既有提前拒绝又有提前接受），偏倚的符号可以随 $\mu$ 改变。

由于 $\tilde n_2$ 的规则一般无法从数据估计，偏倚无法可靠估计。但可以给一个**对所有样本量规则都成立的上界**（Brannath et al., 2006b）：

\[
\big|E_\mu(\bar x)-\mu\big|
\le 0.4\,\frac{\sigma}{\sqrt{n_1}}
\Big(\frac{1}{1+\mathcal R_{\min}}-\frac{1}{1+\mathcal R_{\max}}\Big),
\tag{9.15}
\]

其中 $\mathcal R_{\min},\mathcal R_{\max}$ 是第二阶段样本量（以 $n_1$ 的倍数计）的预设下、上界；未预设时取 $0$ 与 $\infty$。按 (9.15)，偏倚至多是第一阶段均值标准差的 40%。

ML 的 MSE 也有公式：

\[
E_\mu\big((\bar x-\mu)^2\big)
=E_\mu\Big(\frac{(\bar x_1-\mu)^2}{(1+\mathcal R)^2}\Big)
+\frac{\sigma^2}{n_1}E_\mu\Big(\frac{\mathcal R}{(1+\mathcal R)^2}\Big).
\]

MSE 同样通过 $\mathcal R$ 依赖 $\tilde n_2$ 的规则，因此一般未知。对一般参数 $\theta$ 的 ML 估计 $\hat\theta$，把 $\bar x_k$ 换成 $\hat\theta_k$、$n_k$ 换成信息量 $\mathcal I_k$，结论至少近似成立。

### 9.3.2　固定加权 ML 估计

暂时假设试验总继续到第二阶段（$\tilde n_2>0$），期中分析只用来重算样本量。此时 $\bar x_1$ 与 $\bar x_2$ 都均值无偏：前者样本量固定；后者在给定第一阶段数据与样本量决策的条件下条件无偏（样本量由第一阶段数据决定，而 $\bar x_2$ 不用这些数据，等价于样本量来自独立试验）。

预先指定权重 $0<\tau<1$，定义

\[
\hat x_\tau=\tau\bar x_1+(1-\tau)\bar x_2 .
\]

$\tau$ 固定，故 $E_\mu(\hat x_\tau)=\tau\mu+(1-\tau)\mu=\mu$，**均值无偏且与样本量规则无关**。若 $\tau=n_1/(n_1+n_2)$ 且实际样本量等于计划，则 $\hat x_\tau=\bar x$；否则它与 ML 不同。由于无偏，MSE 等于方差（Brannath et al., 2003）：

\[
\mathrm{Var}_\mu(\hat x_\tau)
=\frac{\sigma^2}{n_1}\Big(\tau^2+(1-\tau)^2E_\mu(1/\mathcal R)\Big).
\]

方差依赖 $\mathcal R$ 的规则：当 $\tilde n_2$ 很小时 $1/\mathcal R$ 很大，方差随之膨胀。这正是 9.3.5 中固定加权估计 MSE 最差的原因。

### 9.3.3　中位无偏估计

另一种思路是要求**中位数等于 $\mu$**，与适应规则无关。取覆盖率恰为 0.5 的单侧精确置信区间 $I_{0.5}=(l^e_{0.5};\infty)$：$P_\theta(\theta\in I_{0.5})=P_\theta(\theta>l^e_{0.5})=0.5$，故 $l^e_{0.5}$ 大于真值的概率恰为 0.5；若其分布连续，中位数即为 $\theta$。类似地，$50\%$ 区间的**上**界也是中位无偏估计。

$l^e_{0.5}$ 是方程

\[
Q_\delta(p_{1,\delta},p_{2,\delta})=0.5
\]

在 $\delta$ 上的解，其中 $Q_\delta$ 是 (9.9)。它只能在试验结束时算一次。若用严格保守的 $50\%$ 区间（例如 $50\%$ 重复区间的下界），估计会有中位偏倚，但高估疗效的概率小于 0.5；在只担心高估的场合可能可以接受。

### 9.3.4　自适应加权 ML 估计

第三种做法是让权重依赖数据：

\[
\tilde\theta=\tilde\tau\hat\theta_1+(1-\tilde\tau)\hat\theta_2,
\qquad
\tilde\tau=\frac{w_1/\mathrm{se}_1}{w_1/\mathrm{se}_1+w_2/\mathrm{se}_2},
\tag{9.16}
\]

其中 $w_k$ 是满足 $w_1^2+w_2^2=1$ 的固定正数。$\tilde\tau$ 依赖数据有两个来源：$\mathrm{se}_2$ 通过数据驱动的 $\tilde n_2$ 依赖第一阶段数据；$\mathrm{se}_1,\mathrm{se}_2$ 通常还含各自的方差估计。

$\tilde\theta$ 恰好是 (9.11) 中重复下界所对应的估计（权重 $w_k$、p 值 $p_{k,\delta}$）。若 $\alpha_1=0$、$\alpha_0=1$、$\alpha=0.5$，重复下界与 $\tilde\theta$ 重合，且此时重复区间精确，故 $\tilde\theta$ 中位无偏。有提前停止时，中位偏倚通常较小（第一阶段样本量足够大时），因为多一两个观测就能把 $\tilde\theta$ 拉回中位无偏，而这对 $\mathrm{se}_1$ 小的情形影响不大。

### 9.3.5　比较

**相合性**：两个阶段样本量都趋于无穷时，四种估计都相合。若 $\alpha_1=0,\alpha_0=1$（从不期中停止），ML 与自适应加权估计在只有一个样本量增大时仍相合；固定加权估计不相合（权重与样本量无关）。有提前停止时，任何估计的相合性都要求两个样本量都趋于无穷，因为期中停止的概率要么是常数（$H_0$ 下），要么趋于 1（正效应），要么趋于 0（负效应）。

**模拟设计**（原书 9.3.5）：正态响应，均值 $\mu$、方差 $\sigma^2$；检验 $H_0:\mu\le0$ 对 $H_1:\mu>0$，单侧 $\alpha=0.025$；第二阶段样本量按「目标条件功效 80%」重估，备择取期中估计的正部：$\theta_a=\max\{0,\hat\mu_1\}$。样本量在 $\mathcal R_{\max}$ 处截断，且继续时至少取 $\mathcal R_{\min}$。四种情形：

| 情形 | $\alpha_1$ | $\alpha_0$ | 含义 |
|---|---:|---:|---|
| A | 0 | 1 | 从不期中停止，只调样本量 |
| B | 0.005 | 0.50 | 有早期拒绝与约束性无效界 |
| C | 0.005 | 1 | 只有早期拒绝 |
| D | 0 | 0.50 | 只有约束性无效界 |

所有情形 $\mathcal R_{\min}=0.1$、$\mathcal R_{\max}=5$。自适应加权用 $w_1=w_2=1/\sqrt2$；中位无偏用反正态组合。可以证明：把估计除以 $\mathrm{se}_1=\sigma/\sqrt{n_1}$ 后，$\mu=0$ 时分布不依赖 $n_1,\sigma^2$；$\mu\ne0$ 时只通过非中心参数 $\delta_1=\mu/\mathrm{se}_1$ 依赖。因此横轴取 $\delta_1$，图 9.2–9.4 都是「标准化后的估计」随 $\delta_1$ 的曲线。

**图 9.2（平均偏倚）**：固定加权估计只在情形 A 均值无偏，其余情形都有偏；情形 B–D 中中位无偏估计的最大平均偏倚最小，其余估计彼此相当；情形 A 中自适应加权估计的偏倚小于 ML，但其他情形两者相近。原书结论：自适应加权能减小**样本量调整**带来的偏倚，但不能减小**停止规则**带来的偏倚。

**图 9.3（$\sqrt{\mathrm{MSE}}$）**：固定加权估计的 MSE 最差，尤其在情形 A（它均值无偏）也最差——说明其方差过大，即使没有提前停止也不应推荐。ML 与自适应加权的 MSE 最好；中位无偏的 MSE 可接受，略高。平均偏倚远小于 $\sqrt{\mathrm{MSE}}$，说明方差同样是主要关注点。

**图 9.4（残差分位数）**：ML 的中位数在正 $\delta_1$ 处偏正（高估疗效）；加权 ML 的中位偏倚较小；中位无偏估计在中位数与第一、第三四分位数上都表现好；固定加权估计在四种情形都有中位偏倚，情形 A 中主要是负偏。四分位数曲线的不平滑形态由停止规则造成，只出现在 B–D。

**结论**：中位无偏估计表现最好，至少对按条件功效重估样本量的试验如此；ML 与自适应加权估计因 MSE 好、计算简单也可接受，但预期有某种均值/中位偏倚。由于估计的分布依赖适应规则，原书建议在规划阶段就在最可能的适应规则下考察平均偏倚、中位偏倚与 MSE（或残差分位数）。

> **本讲的模拟复算**：`code/chapter-09.R` 第 8 节用同一设计、$B=20000$ 次运行重跑四种情形，作教学对照（**教学构造，非原书数据**；书中为 100,000 次，图 9.2–9.4 的具体曲线未给数值）。定性结论与书中一致：
>
> - 情形 A 中自适应加权与中位无偏完全重合（最大差 $7.7\times10^{-13}$），验证 $\alpha_1=0,\alpha_0=1$ 的理论；
> - 固定加权在 A 中平均偏倚约 $0.001$（无偏），但在 B/C/D 中 |偏倚| 可达 $0.2$ 且 MSE 最大（A 中 $\delta_1=3$ 时 $\sqrt{\mathrm{MSE}}$ 达 $1.41$）；
> - ML 在 $\delta_1=2$ 处平均偏倚 $0.28$、中位数偏 $0.18$，高估方向与图 9.2/9.4 一致；
> - 中位无偏的中位数在四情形下都接近 0，MSE 略高于 ML/自适应加权。
>
> 具体数字见「复算记录」第 8 节。由于运行次数与随机种子不同，数值不可与书中曲线逐点比较。

## 9.4　扩展

**(a) 未知方差。** 前面的推导假定方差已知。p 值组合进路只要求 p 值满足 p-clud，因此可以用 t 检验的 p 值替代正态 p 值，对单个均值、两均值之差或之比都适用。这样得到的整体 p 值是精确的（就「当且仅当 $p<\alpha$ 时拒绝」而言），也直接解决了未知方差的检验问题。重复置信区间同样可以导出：对 $H_0^\delta:\theta=\delta$ 用适当的 t 检验算 $p_{1,\delta},p_{2,\delta}$，反解不拒绝的 $\delta$ 集合。由于 p 值关于 $\delta$ 单调，解唯一。

**精确**置信区间在未知方差下**尚未解决**，且看来困难。两条渐近路线：把未知方差换成实际整体估计，同时代入 p 值与早期边界 $\alpha_{0,\delta},\alpha_{1,\delta}$；或者用 t 检验的精确 p 值替代正态 p 值。后者不完全精确（边界仍依赖方差估计），但未发表的模拟显示中等样本量下已接近精确。

**(b) 二元数据。** 对单样本率 $\pi$、两样本率差 $\pi_1-\pi_2$ 或率比 $\pi_1/\pi_2$，用 Farrington–Manning (1990) 近似构造每个 $\delta$ 的检验。解唯一，且检验决策与重复区间精确对应（Wassmer, 2003）。

**(c) 多阶段。** 组合检验框架下，多数两阶段技术可推广到两个以上阶段。反正态组合最直接：把成组序贯的公式搬过来，统计量换成 $\tilde z_K$。Fisher 乘积的多阶段精确 p 值稍复杂但仍可行。精确置信区间在多阶段组合检验下**一般未解决**；已有解包括递归组合检验（Brannath et al., 2002）与 CRP 原则（Brannath et al., 2009a）。CRP 下重复区间更容易，因为不出现 $\delta$ 的非单调问题（Mehta et al., 2007）。

**(d) 其他进路。** Gao et al. (2013a,b) 的 backward mapping 给出基于分阶段排序的多阶段区间；Nelson et al. (2022) 做了基于模拟的方法比较；Liu & Anderson (2008) 提出新的排序，同时给出序贯 p 值与置信区间。

> **边界提醒**：本章的「精确」都建立在「分阶段 p 值独立且均匀（至少渐近）」之上。有限样本下这一条通常只是近似；确证性试验的样本量通常足够大，但小样本或重尾情形要谨慎。

## 案例 9.1　从数据到报告：一个两阶段试验的完整链条

> **教学构造，非原书数据。** 设计取自 9.2.4（单侧 $\alpha=0.025$、WT $\Delta=0.25$、等权反正态、$n_1=20$、$\sigma=1$ 已知），观测数据取 $\bar x_1=0.32$、$\bar x_2=0.35$。原书用这组数据演示区间；本案例把 p 值、区间与点估计串起来，并比较 $n_2=20$ 与 $n_2=60$ 两种实际样本量。所有数字由 `code/chapter-09.R` 第 9 节重算。

**第 1 步：算分阶段 p 值与组合统计量。**

\[
p_{1,0}=1-\Phi(0.32\sqrt{20})=0.0762>0.00768,
\qquad
p_{2,0}=1-\Phi(0.35\sqrt{20})=0.0588,
\]

\[
C=1-\Phi\Big(\frac{\Phi^{-1}(1-0.0762)+\Phi^{-1}(1-0.0588)}{\sqrt2}\Big)=0.01706 .
\]

$p_1$ 落在继续域，试验进入第二阶段。$C=0.01706<c=0.0208$，所以在第二阶段拒绝 $H_0$。

**第 2 步：报告哪种 p 值？**

- 精确（分阶段排序）：$Q=1-F(2.4239,\Phi^{-1}(1-0.01706))=0.0216$。
- 重复：$q_2=1-F(\Phi^{-1}(1-0.01706)2^{0.25},\Phi^{-1}(1-0.01706))=0.0204$。
- 若有人只报告第一阶段的重复 p 值：$q_1=0.1478$。这不是最终 p 值——试验已经继续，最终应报告 $q_2$。

三者都小于 $0.025$，与拒绝决策一致。$q_2$ 比 $Q$ 小约 $0.0012$；这是同一停止规则下重复 p 值的保守性在第二阶段的体现（此处差别不大）。

**第 3 步：置信区间。** 双侧 95%（由单侧 2.5% 构造）：

| 方法 | $n_2=20$ | $n_2=60$ |
|---|---|---|
| 精确（分阶段排序） | $(0.0102;\,0.6412)$ | $(0.0738;\,0.5649)$ |
| 重复，第一阶段 | $(-0.2220;\,0.8620)$ | 同左（不依赖 $n_2$） |
| 重复，第二阶段 | $(0.0127;\,0.6573)$ | $(0.1031;\,0.5749)$ |

读法：精确区间与检验决策一致（下界 $>0$ 当且仅当拒绝）；重复第二阶段下界更大（更保守），第一阶段区间因使用 $\alpha_1=0.00768$ 而明显更宽。$n_2=60$ 时精确区间与重复区间都变窄，但精确区间的下界从 $0.0102$ 升到 $0.0738$——不是简单的「更准」，而是按实际信息量重新分配了两阶段的权重。

**第 4 步：点估计。**

| $n_2$ | ML | 固定加权 $\tau=0.5$ | 自适应加权 $w=1/\sqrt2$ | 中位无偏 |
|---:|---:|---:|---:|---:|
| 20 | 0.3350 | 0.3350 | 0.3350 | 0.3287 |
| 60 | 0.3425 | 0.3350 | 0.3390 | 0.3340 |

$n_2=20$ 时三种加权估计重合（因为实际样本量等于计划、两阶段等样本）。$n_2=60$ 时 ML 把更多权重给第二阶段（$0.3425$），自适应加权介于两者之间（$0.3390$），中位无偏略低（$0.3340$），固定加权保持 $0.3350$。这个例子说明：**点估计的差异主要来自权重，而权重又由样本量规则决定**；报告时应说明用的是哪一种估计。

**第 5 步：如果加入约束性无效界 $\alpha_0=0.30$？** 临界值变为 $u_1=2.4006$、$u_2=2.0187$（$\alpha_1=0.00818$、$c=0.0218$），这是**另一个设计**，不能与上面的 p 值/区间直接比较。重复区间为 $(-0.217;0.856)$ 与 $(0.0158;0.654)$，且第二阶段下界以 $\tilde l_0=0.203$ 为界；当 $\bar x_2>0.724$ 后下界固定、只有上界变化。精确区间在此设计下需要重新按 $\alpha_{0,\delta}$ 计算，原书未给数值，本案例不展开。

**第 6 步：报告建议。** 一份完整的自适应试验报告至少应包含：设计（$\alpha_1,\alpha_0,C,c$、计划样本量、实际样本量）、整体 p 值（说明是分阶段排序还是重复）、双侧 95% 区间（说明构造方法）、点估计（说明类型），以及是否遵守了预定停止规则。若中途改变了停止规则或样本量规则，精确 p 值与精确区间不再可用，应报告重复 p 值与重复区间，并说明其保守性。

## 交互演示

### 教程图 9.1　Fisher 乘积检验的分阶段排序 p 值（原书图 9.1 的重新绘制）

```html
<div class="viz" data-viz id="viz-09-q">
  <div class="viz-head">
    <p class="viz-title">教程图 9.1　Fisher 乘积检验的整体精确 p 值</p>
    <p class="viz-sub">固定 $\alpha_1=0.20$、$\alpha_0=0.60$（书中为演示取值）。横轴为 $p_2$，纵轴为 $Q(p_1,p_2)$；细线是若干固定 $p_1$ 的切片，粗线为当前 $p_1$。虚线标出 $\alpha_1$ 与 $\alpha_0$。教学重绘，非原书图。</p>
  </div>
  <div class="viz-body">
    <div class="viz-controls">
      <div class="ctl"><label for="v9q-p1">第一阶段 p₁</label><input type="range" id="v9q-p1" min="0.201" max="0.599" step="0.001" value="0.40"><output id="v9q-p1v">0.400</output></div>
      <div class="ctl"><label for="v9q-p2">第二阶段 p₂</label><input type="range" id="v9q-p2" min="0" max="1" step="0.005" value="0.50"><output id="v9q-p2v">0.500</output></div>
    </div>
    <div id="v9-q" class="chart-scroll"></div>
    <div class="viz-readout prose" id="v9q-readout"></div>
    <div class="viz-legend">
      <span class="item"><span class="swatch" style="background:var(--series-2)"></span>当前 p₁ 的 Q</span>
      <span class="item"><span class="swatch" style="background:var(--series-3)"></span>其他 p₁ 切片</span>
      <span class="item"><span class="swatch" style="background:var(--line-strong)"></span>α₁ = 0.20、α₀ = 0.60</span>
    </div>
  </div>
</div>
<script>
(function () {
  function init() {
    var host = document.getElementById("v9-q");
    if (!host || !window.GSDesign) return;
    var G = window.GSDesign;
    var p1El = document.getElementById("v9q-p1");
    var p2El = document.getElementById("v9q-p2");
    var p1Out = document.getElementById("v9q-p1v");
    var p2Out = document.getElementById("v9q-p2v");
    var read = document.getElementById("v9q-readout");
    var A1 = 0.20, A0 = 0.60;
    function Q(p1, p2) {
      var x = p1 * p2;
      if (p1 <= A1 || p1 >= A0) return p1;
      if (x <= A1) return A1 + x * (Math.log(A0) - Math.log(A1));
      return x * (1 + Math.log(A0) - Math.log(x));
    }
    function draw() {
      var p1 = parseFloat(p1El.value), p2 = parseFloat(p2El.value);
      p1Out.textContent = p1.toFixed(3);
      p2Out.textContent = p2.toFixed(3);
      host.innerHTML = "";
      var chart = new G.Chart(host, {
        height: 380,
        margin: { top: 26, right: 28, bottom: 54, left: 66 },
        xDomain: [0, 1], yDomain: [0, 0.7], xTicks: 6, yTicks: 5,
        xLabel: "第二阶段 p 值 p₂", yLabel: "整体 p 值 Q(p₁,p₂)"
      });
      chart.setScales().axes();
      var fam = [0.22, 0.26, 0.30, 0.35, 0.45, 0.50, 0.55, 0.58];
      for (var i = 0; i < fam.length; i++) {
        if (Math.abs(fam[i] - p1) < 0.002) continue;
        var pts = [];
        for (var j = 0; j <= 200; j++) {
          var y = j / 200;
          pts.push([y, Q(fam[i], y)]);
        }
        chart.line(pts, { color: "var(--series-3)", width: 1.2, opacity: 0.5 });
      }
      var act = [];
      for (var j2 = 0; j2 <= 240; j2++) {
        var y2 = j2 / 240;
        act.push([y2, Q(p1, y2)]);
      }
      chart.line(act, { color: "var(--series-2)", width: 2.8 });
      chart.hline(A1, { color: "var(--line-strong)", dash: "5 4", label: "α₁ = 0.20" });
      chart.hline(A0, { color: "var(--line-strong)", dash: "5 4", label: "α₀ = 0.60" });
      chart.vline(p2, { dash: "3 3" });
      chart.dots([[p2, Q(p1, p2)]], { color: "var(--series-2)", r: 5.5 });
      var q = Q(p1, p2), x = p1 * p2;
      var branch = x <= A1
        ? "p₁p₂ = " + x.toFixed(4) + " ≤ α₁，用 (9.2) 第二行：Q = α₁ + p₁p₂(ln α₀ − ln α₁)"
        : "p₁p₂ = " + x.toFixed(4) + " > α₁，用 (9.2) 第三行：Q = p₁p₂ + p₁p₂(ln α₀ − ln p₁p₂)";
      var msg = "<b>p₁ = " + p1.toFixed(3) + "</b>；" + branch +
        "；<b>Q = " + q.toFixed(4) + "</b>。";
      if (p1 <= A1 || p1 >= A0) {
        msg += " 当前 p₁ 位于停止区，$Q = p_1$。";
      } else {
        msg += " 继续域内 $Q$ 被夹在 $\\alpha_1 = 0.20$ 与 $\\alpha_0 = 0.60$ 之间：$p_2\\to0$ 时 $Q\\to\\alpha_1$，$p_1\\to\\alpha_0$、$p_2\\to1$ 时 $Q\\to\\alpha_0$。";
      }
      read.innerHTML = msg;
      if (window.renderMathInElement) {
        window.renderMathInElement(read, { delimiters: [{ left: "$", right: "$", display: false }], throwOnError: false });
      }
    }
    p1El.addEventListener("input", draw);
    p2El.addEventListener("input", draw);
    document.getElementById("viz-09-q").__redraw = draw;
    draw();
  }
  (window.__viz = window.__viz || []).push(init);
})();
</script>
```

**读图三件事**：

1. **停止区就是平面 $Q=p_1$**。把 $p_1$ 拖到 $0.20$ 以下或 $0.60$ 以上，曲线变成水平线，高度等于 $p_1$。
2. **继续域的曲面被夹在两条虚线之间**。无论 $p_2$ 多小，$Q$ 不会低于 $\alpha_1$；无论 $p_2$ 多大，$Q$ 不会高于 $\alpha_0$。
3. **两条分支在 $p_1p_2=\alpha_1$ 处相接**。第二行与第三行在边界上取值相同，但斜率不同；这就是非随机截断留下的痕迹。

### 教程图 9.2　精确 p 值与重复 p 值的比较（Fisher，$\alpha_0=1$）

```html
<div class="viz" data-viz id="viz-09-rep">
  <div class="viz-head">
    <p class="viz-title">教程图 9.2　精确 Q、重复 q₁ 与 q₂ 随 p₁ 的变化</p>
    <p class="viz-sub">Fisher 乘积，$\alpha=0.025$、$\alpha_0=1$、$\alpha_1=c=0.0038$。横轴为 $p_1$，$p_2$ 由滑块固定。三条曲线在浏览器内按 (9.5) 与 (9.2) 实时计算。教学重绘，非原书图。</p>
  </div>
  <div class="viz-body">
    <div class="viz-controls">
      <div class="ctl"><label for="v9r-p2">第二阶段 p₂</label><input type="range" id="v9r-p2" min="0.01" max="0.50" step="0.001" value="0.1026"><output id="v9r-p2v">0.1026</output></div>
      <div class="ctl"><label for="v9r-p1">读取点 p₁</label><input type="range" id="v9r-p1" min="0.004" max="0.30" step="0.001" value="0.06"><output id="v9r-p1v">0.060</output></div>
    </div>
    <div id="v9-rep" class="chart-scroll"></div>
    <div class="viz-readout prose" id="v9r-readout"></div>
    <div class="viz-legend">
      <span class="item"><span class="swatch" style="background:var(--series-1)"></span>精确 Q</span>
      <span class="item"><span class="swatch" style="background:var(--series-2)"></span>重复 q₂</span>
      <span class="item"><span class="swatch" style="background:var(--series-3)"></span>重复 q₁（虚线）</span>
    </div>
  </div>
</div>
<script>
(function () {
  function init() {
    var host = document.getElementById("v9-rep");
    if (!host || !window.GSDesign) return;
    var G = window.GSDesign;
    var p2El = document.getElementById("v9r-p2");
    var p1El = document.getElementById("v9r-p1");
    var p2Out = document.getElementById("v9r-p2v");
    var p1Out = document.getElementById("v9r-p1v");
    var read = document.getElementById("v9r-readout");
    var A1 = 0.0038;
    function q1f(p1) { return p1 * (1 - Math.log(p1)); }
    function q2f(x) { return x * (1 - Math.log(x)); }
    function Qex(p1, p2) {
      var x = p1 * p2;
      if (p1 <= A1) return p1;
      if (x <= A1) return A1 + x * (0 - Math.log(A1));
      return x * (1 + 0 - Math.log(x));
    }
    function draw() {
      var p2 = parseFloat(p2El.value), p1m = parseFloat(p1El.value);
      p2Out.textContent = p2.toFixed(4);
      p1Out.textContent = p1m.toFixed(3);
      host.innerHTML = "";
      var chart = new G.Chart(host, {
        height: 380,
        margin: { top: 28, right: 28, bottom: 54, left: 66 },
        xDomain: [0.004, 0.30], yDomain: [0, 0.75], xTicks: 6, yTicks: 5,
        xLabel: "第一阶段 p 值 p₁", yLabel: "p 值"
      });
      chart.setScales().axes();
      var q1p = [], q2p = [], qep = [];
      for (var j = 0; j <= 260; j++) {
        var p1 = 0.004 + (0.30 - 0.004) * j / 260;
        q1p.push([p1, q1f(p1)]);
        q2p.push([p1, q2f(p1 * p2)]);
        qep.push([p1, Qex(p1, p2)]);
      }
      chart.line(q1p, { color: "var(--series-3)", width: 2.2, dash: "7 4" });
      chart.line(q2p, { color: "var(--series-2)", width: 2.4 });
      chart.line(qep, { color: "var(--series-1)", width: 2.8 });
      chart.vline(p1m, { dash: "3 3" });
      chart.dots([[p1m, q1f(p1m)]], { color: "var(--series-3)", r: 5 });
      chart.dots([[p1m, q2f(p1m * p2)]], { color: "var(--series-2)", r: 5 });
      chart.dots([[p1m, Qex(p1m, p2)]], { color: "var(--series-1)", r: 5 });
      var x = p1m * p2;
      var q1 = q1f(p1m), q2 = q2f(x), qe = Qex(p1m, p2);
      var msg = "<b>p₁ = " + p1m.toFixed(3) + "，p₂ = " + p2.toFixed(4) + "</b>：q₁ = " + q1.toFixed(4) +
        "，q₂ = " + q2.toFixed(4) + "，精确 Q = " + qe.toFixed(4) + "。<br>" +
        "q₁ 远大于 p₁（" + p1m.toFixed(3) + "），这是第一阶段重复 p 值的保守性。";
      if (x > A1) {
        msg += " 此处 p₁p₂ > α₁，精确 Q 与 q₂ 完全相等。";
      } else {
        msg += " 此处 p₁p₂ ≤ α₁，精确 Q 大于 q₂：非随机截断把「已拒绝」区域的概率算进了 Q。";
      }
      read.innerHTML = msg;
      if (window.renderMathInElement) {
        window.renderMathInElement(read, { delimiters: [{ left: "$", right: "$", display: false }], throwOnError: false });
      }
    }
    p2El.addEventListener("input", draw);
    p1El.addEventListener("input", draw);
    document.getElementById("viz-09-rep").__redraw = draw;
    draw();
  }
  (window.__viz = window.__viz || []).push(init);
})();
</script>
```

**读图三件事**：

1. **橙色虚线（$q_1$）远高于绿色与蓝色**。第一阶段的重复 p 值几乎是 $p_1$ 的 $2$–$4$ 倍；这是「允许任意停止规则」的代价。
2. **绿色与蓝色在 $p_1p_2>\alpha_1$ 时重合**。默认 $p_2=0.1026$、$p_1=0.06$ 时 $p_1p_2=0.00616>0.0038$，两线完全重合（$0.0375$）。
3. **把 $p_2$ 调小或 $p_1$ 调小到 $p_1p_2<\alpha_1$**，绿色线升到蓝色线上方，差距随 $x$ 减小而增大。

### 教程图 9.3　精确区间与重复区间（原书 9.2.4 数值例的重新绘制）

```html
<div class="viz" data-viz id="viz-09-ci">
  <div class="viz-head">
    <p class="viz-title">教程图 9.3　精确 95% 区间与重复置信区间</p>
    <p class="viz-sub">设计同 9.2.4：$\alpha_1=0.00768$、$c=0.0208$（$u_1=2.424$、$u_2=2.038$），$\bar x_1=0.32$、$\sigma=1$。拖动 $\bar x_2$、切换 $\tilde n_2$ 与无效停止，区间在浏览器内按 (9.12)/(9.13) 与 (9.11) 实时重算。教学重绘，非原书图。</p>
  </div>
  <div class="viz-body">
    <div class="viz-controls">
      <div class="ctl"><label for="v9c-x2">第二阶段均值 x̄₂</label><input type="range" id="v9c-x2" min="0.10" max="1.20" step="0.01" value="0.35"><output id="v9c-x2v">0.350</output></div>
      <div class="ctl"><label for="v9c-n2">第二阶段样本量 ñ₂</label><select id="v9c-n2"><option value="20">20</option><option value="40">40</option><option value="60">60</option><option value="80">80</option></select></div>
      <div class="ctl"><label for="v9c-fut">无效停止</label><select id="v9c-fut"><option value="0">无（α₀ = 1）</option><option value="1">约束性（α₀ = 0.30）</option></select></div>
    </div>
    <div id="v9-ci" class="chart-scroll"></div>
    <div class="viz-readout prose" id="v9c-readout"></div>
    <div class="viz-legend">
      <span class="item"><span class="swatch" style="background:var(--series-1)"></span>精确（分阶段排序）</span>
      <span class="item"><span class="swatch" style="background:var(--series-2)"></span>重复，第二阶段</span>
      <span class="item"><span class="swatch" style="background:var(--series-3)"></span>重复，第一阶段</span>
    </div>
  </div>
</div>
<script>
(function () {
  function init() {
    var host = document.getElementById("v9-ci");
    if (!host || !window.GSDesign) return;
    var G = window.GSDesign;
    var x2El = document.getElementById("v9c-x2");
    var n2El = document.getElementById("v9c-n2");
    var futEl = document.getElementById("v9c-fut");
    var x2Out = document.getElementById("v9c-x2v");
    var read = document.getElementById("v9c-readout");
    var N1 = 20, XB1 = 0.32;
    var U1 = 2.4239, C1 = 0.0208, U2 = G.qnorm(1 - C1);
    var U1F = 2.4006, U2F = 2.0187;
    var L0 = XB1 - G.qnorm(0.70) / Math.sqrt(N1);

    function Fb(x, y) { return G.bvnRect(-Infinity, x, -Infinity, y); }
    function z2t(n2, xb2) {
      var p10 = G.pnorm(-XB1 * Math.sqrt(N1));
      var p20 = G.pnorm(-xb2 * Math.sqrt(n2));
      return (G.qnorm(1 - p10) + G.qnorm(1 - p20)) / Math.SQRT2;
    }
    function Qd(d, n2, xb2) {
      var z = z2t(n2, xb2);
      return 1 - Fb(U1 - d * Math.sqrt(N1),
        z - d * (Math.sqrt(N1) + Math.sqrt(n2)) / Math.SQRT2);
    }
    function Ud(d, n2, xb2) {
      var z = z2t(n2, xb2);
      return Fb(U1 - d * Math.sqrt(N1),
        z - d * (Math.sqrt(N1) + Math.sqrt(n2)) / Math.SQRT2);
    }
    function solveLower(n2, xb2) {
      var lo = -0.6, hi = 0.9, m, i;
      for (i = 0; i < 70; i++) {
        m = (lo + hi) / 2;
        if (Qd(m, n2, xb2) < 0.025) lo = m; else hi = m;
      }
      return (lo + hi) / 2;
    }
    function solveUpper(n2, xb2) {
      var lo = 0.1, hi = 1.8, m, i;
      for (i = 0; i < 70; i++) {
        m = (lo + hi) / 2;
        if (Ud(m, n2, xb2) > 0.025) lo = m; else hi = m;
      }
      return (lo + hi) / 2;
    }
    function rci2(n2, xb2, fut) {
      var u2 = fut ? U2F : U2;
      var c = (Math.sqrt(N1) * XB1 + Math.sqrt(n2) * xb2) / (Math.sqrt(N1) + Math.sqrt(n2));
      var h = u2 * Math.SQRT2 / (Math.sqrt(N1) + Math.sqrt(n2));
      return [c - h, c + h, c];
    }
    function draw() {
      var xb2 = parseFloat(x2El.value);
      var n2 = parseFloat(n2El.value);
      var fut = futEl.value === "1";
      x2Out.textContent = xb2.toFixed(3);
      host.innerHTML = "";
      var chart = new G.Chart(host, {
        height: 380,
        margin: { top: 30, right: 30, bottom: 50, left: 132 },
        xDomain: [-0.5, 1.3], yDomain: [0, 3.1], xTicks: 6,
        yTickValues: [],
        xLabel: "疗效参数 θ（双侧 95% 区间）", yLabel: ""
      });
      chart.setScales().axes();
      chart.vline(0, { color: "var(--line-strong)", dash: "2 4" });
      chart.text(chart.x(0) + 4, chart.m.top + 10, "0", { size: 10, color: "var(--ink-3)" });

      var exactRow = 2.5, r2Row = 1.5, r1Row = 0.5;
      var l1 = XB1 - (fut ? U1F : U1) / Math.sqrt(N1);
      var u1 = XB1 + (fut ? U1F : U1) / Math.sqrt(N1);
      var r2 = rci2(n2, xb2, fut);
      var l2 = fut ? Math.min(L0, r2[0]) : r2[0];

      function row(y, lo, hi, color, label, dash) {
        chart.line([[lo, y], [hi, y]], { color: color, width: 8, opacity: 0.95, dash: dash });
        chart.dots([[lo, y], [hi, y]], { color: color, r: 3.2 });
      }
      chart.text(chart.x(-0.49), chart.y(r1Row), "重复 第 1 阶段", { size: 11, color: "var(--ink-2)" });
      chart.text(chart.x(-0.49), chart.y(r2Row), "重复 第 2 阶段", { size: 11, color: "var(--ink-2)" });
      row(r1Row, l1, u1, "var(--series-3)", "", "none");
      row(r2Row, l2, r2[1], "var(--series-2)", "", "none");
      chart.text(chart.x(u1) + 6, chart.y(r1Row), "(" + l1.toFixed(3) + "; " + u1.toFixed(3) + ")", { size: 10 });
      chart.text(chart.x(r2[1]) + 6, chart.y(r2Row), "(" + l2.toFixed(3) + "; " + r2[1].toFixed(3) + ")", { size: 10 });

      var msg = "<b>x̄₂ = " + xb2.toFixed(2) + "，ñ₂ = " + n2 + "</b>：";
      if (!fut) {
        var el = solveLower(n2, xb2), eu = solveUpper(n2, xb2);
        row(exactRow, el, eu, "var(--series-1)", "", "none");
        chart.text(chart.x(-0.49), chart.y(exactRow), "精确 95% CI", { size: 11, color: "var(--ink-2)" });
        chart.text(chart.x(eu) + 6, chart.y(exactRow), "(" + el.toFixed(4) + "; " + eu.toFixed(4) + ")", { size: 10 });
        chart.dots([[ (N1 * XB1 + n2 * xb2) / (N1 + n2), exactRow ]], { color: "var(--series-1)", r: 2.2, ring: false });
        msg += "精确区间 (" + el.toFixed(4) + "; " + eu.toFixed(4) + ")；";
      } else {
        chart.text(chart.x(-0.49), chart.y(exactRow), "精确区间：需重算 α0,δ（本图不展示）", { size: 10, color: "var(--ink-3)" });
        chart.vline(L0, { color: "var(--series-4)", dash: "4 3", label: "l̃₀ = 0.203" });
        msg += "约束性无效停止 u₁ = 2.4006、u₂ = 2.0187；";
      }
      chart.dots([[r2[2], r2Row]], { color: "var(--series-2)", r: 2.2, ring: false });
      chart.dots([[XB1, r1Row]], { color: "var(--series-3)", r: 2.2, ring: false });

      msg += "重复第 1 阶段 (" + l1.toFixed(3) + "; " + u1.toFixed(3) + ")；重复第 2 阶段 (" +
        l2.toFixed(4) + "; " + r2[1].toFixed(4) + ")。";
      if (fut) {
        msg += "<br>下界以 $\\tilde l_0 = 0.203$ 为界：当 $\\bar x_2 > 0.724$ 后下界固定为 0.203，只有上界继续增大。";
      } else {
        msg += "<br>精确区间要求遵守预定停止规则；重复区间随时可报，但通常更宽。";
      }
      read.innerHTML = msg;
      if (window.renderMathInElement) {
        window.renderMathInElement(read, { delimiters: [{ left: "$", right: "$", display: false }], throwOnError: false });
      }
    }
    x2El.addEventListener("input", draw);
    n2El.addEventListener("change", draw);
    futEl.addEventListener("change", draw);
    document.getElementById("viz-09-ci").__redraw = draw;
    draw();
  }
  (window.__viz = window.__viz || []).push(init);
})();
</script>
```

**读图三件事**：

1. **第一阶段区间最宽**。它用 $\alpha_1=0.00768$ 而非 $0.025$，水平高出许多，因此无论 $\bar x_2$ 与 $\tilde n_2$ 如何都保持 $(-0.222;0.862)$。
2. **第二阶段重复区间的下界高于精确区间**（$0.0127>0.0102$，$n_2=20$），但区间整体可能更长或更短；把 $\tilde n_2$ 调到 $60$，两者都变窄。
3. **切到无效停止**：$u_1,u_2$ 变小，两阶段区间都左移；$\bar x_2$ 超过 $0.724$ 后下界被 $\tilde l_0=0.203$ 钉住，只有上界随 $\bar x_2$ 增大。

### 教程图 9.4　四种点估计在四种情形下的偏倚与 MSE（原书图 9.2–9.4 的教学重跑）

```html
<div class="viz" data-viz id="viz-09-est">
  <div class="viz-head">
    <p class="viz-title">教程图 9.4　点估计的平均偏倚、均方根误差与中位数</p>
    <p class="viz-sub">四种情形（A–D）× 四个估计（ML、固定加权、自适应加权、中位无偏），横轴为 $\delta_1=\mu/\mathrm{se}_1$。曲线由固定种子的 $B=20000$ 次模拟在写讲义时算好并内嵌为常数（教学构造，非原书数据；书中为 100,000 次）。选择指标与情形后显示对应的四条曲线。</p>
  </div>
  <div class="viz-body">
    <div class="viz-controls">
      <div class="ctl"><label for="v9e-metric">指标</label><select id="v9e-metric"><option value="bias">平均偏倚</option><option value="rmse">均方根误差 √MSE</option><option value="med">残差中位数</option></select></div>
      <div class="ctl"><label for="v9e-sc">情形</label><select id="v9e-sc"><option value="A">A（α₁=0, α₀=1）</option><option value="B">B（α₁=0.005, α₀=0.50）</option><option value="C">C（α₁=0.005, α₀=1）</option><option value="D">D（α₁=0, α₀=0.50）</option></select></div>
      <div class="ctl"><label for="v9e-d1">读取点 δ₁</label><input type="range" id="v9e-d1" min="-1" max="3" step="0.25" value="1"><output id="v9e-d1v">1.00</output></div>
    </div>
    <div id="v9-est" class="chart-scroll"></div>
    <div class="viz-readout prose" id="v9e-readout"></div>
    <div class="viz-legend">
      <span class="item"><span class="swatch" style="background:var(--series-1)"></span>ML</span>
      <span class="item"><span class="swatch" style="background:var(--series-2)"></span>固定加权</span>
      <span class="item"><span class="swatch" style="background:var(--series-3)"></span>自适应加权</span>
      <span class="item"><span class="swatch" style="background:var(--series-5)"></span>中位无偏</span>
    </div>
  </div>
</div>
<script>
(function () {
  var D1 = [-1, 0, 1, 2, 3];
  var DATA = {
    A: {
      ML:  { bias: [0.006, 0.052, 0.177, 0.277, 0.177], rmse: [0.426, 0.516, 0.677, 0.766, 0.777], med: [0.002, 0.020, 0.064, 0.179, 0.081] },
      FIX: { bias: [0.000, -0.002, 0.001, 0.007, -0.003], rmse: [0.549, 0.571, 0.713, 1.054, 1.408], med: [0.000, -0.004, -0.071, -0.205, -0.229] },
      ADW: { bias: [0.004, 0.030, 0.104, 0.169, 0.109], rmse: [0.449, 0.513, 0.654, 0.801, 0.915], med: [0.001, 0.003, 0.001, 0.009, -0.010] },
      MBE: { bias: [0.004, 0.030, 0.104, 0.169, 0.109], rmse: [0.449, 0.513, 0.654, 0.801, 0.915], med: [0.001, 0.003, 0.001, 0.009, -0.010] }
    },
    B: {
      ML:  { bias: [-0.194, -0.286, -0.018, 0.265, 0.218], rmse: [0.798, 0.820, 0.929, 0.874, 0.811], med: [-0.074, -0.229, 0.015, 0.191, 0.101] },
      FIX: { bias: [-0.117, -0.197, -0.067, 0.152, 0.188], rmse: [0.838, 0.826, 0.912, 0.936, 0.875], med: [-0.005, -0.108, -0.062, -0.022, 0.131] },
      ADW: { bias: [-0.161, -0.247, -0.038, 0.216, 0.205], rmse: [0.809, 0.817, 0.916, 0.892, 0.832], med: [-0.031, -0.172, -0.018, 0.083, 0.112] },
      MBE: { bias: [-0.161, -0.248, -0.052, 0.146, 0.107], rmse: [0.809, 0.815, 0.899, 0.858, 0.868], med: [-0.031, -0.172, -0.021, 0.000, 0.011] }
    },
    C: {
      ML:  { bias: [0.006, 0.054, 0.183, 0.305, 0.209], rmse: [0.426, 0.523, 0.703, 0.804, 0.803], med: [-0.003, 0.015, 0.062, 0.185, 0.090] },
      FIX: { bias: [0.002, 0.010, 0.053, 0.173, 0.177], rmse: [0.551, 0.594, 0.734, 0.887, 0.874], med: [0.001, -0.003, -0.055, -0.022, 0.115] },
      ADW: { bias: [0.004, 0.036, 0.128, 0.247, 0.195], rmse: [0.451, 0.530, 0.700, 0.828, 0.826], med: [-0.002, 0.004, 0.000, 0.084, 0.096] },
      MBE: { bias: [0.004, 0.035, 0.113, 0.178, 0.091], rmse: [0.451, 0.527, 0.676, 0.792, 0.863], med: [-0.002, 0.004, -0.002, 0.001, -0.016] }
    },
    D: {
      ML:  { bias: [-0.203, -0.281, -0.041, 0.221, 0.182], rmse: [0.806, 0.824, 0.919, 0.843, 0.795], med: [-0.073, -0.218, 0.003, 0.166, 0.098] },
      FIX: { bias: [-0.126, -0.198, -0.137, -0.035, -0.001], rmse: [0.844, 0.820, 0.896, 1.108, 1.424], med: [0.005, -0.097, -0.084, -0.212, -0.213] },
      ADW: { bias: [-0.170, -0.244, -0.079, 0.119, 0.113], rmse: [0.816, 0.815, 0.887, 0.874, 0.930], med: [-0.025, -0.161, -0.026, -0.008, 0.001] },
      MBE: { bias: [-0.170, -0.244, -0.079, 0.119, 0.113], rmse: [0.816, 0.815, 0.887, 0.874, 0.930], med: [-0.025, -0.161, -0.026, -0.008, 0.001] }
    }
  };
  var COLS = { ML: "var(--series-1)", FIX: "var(--series-2)", ADW: "var(--series-3)", MBE: "var(--series-5)" };
  var NAMES = { ML: "ML", FIX: "固定加权", ADW: "自适应加权", MBE: "中位无偏" };

  function init() {
    var host = document.getElementById("v9-est");
    if (!host || !window.GSDesign) return;
    var G = window.GSDesign;
    var mEl = document.getElementById("v9e-metric");
    var sEl = document.getElementById("v9e-sc");
    var dEl = document.getElementById("v9e-d1");
    var dOut = document.getElementById("v9e-d1v");
    var read = document.getElementById("v9e-readout");

    function interp(arr, d) {
      for (var i = 0; i < D1.length - 1; i++) {
        if (d >= D1[i] && d <= D1[i + 1]) {
          var t = (d - D1[i]) / (D1[i + 1] - D1[i]);
          return arr[i] + t * (arr[i + 1] - arr[i]);
        }
      }
      return d < D1[0] ? arr[0] : arr[arr.length - 1];
    }
    function draw() {
      var met = mEl.value, sc = sEl.value, d = parseFloat(dEl.value);
      dOut.textContent = d.toFixed(2);
      host.innerHTML = "";
      var ylo = met === "rmse" ? 0 : -0.35, yhi = met === "rmse" ? 1.55 : 0.35;
      var ylab = met === "bias" ? "平均偏倚 / se₁" : (met === "rmse" ? "√MSE / se₁" : "残差中位数 / se₁");
      var chart = new G.Chart(host, {
        height: 380,
        margin: { top: 26, right: 30, bottom: 54, left: 70 },
        xDomain: [-1, 3], yDomain: [ylo, yhi], xTicks: 5, yTicks: 5,
        xLabel: "非中心参数 δ₁ = μ / se₁", yLabel: ylab
      });
      chart.setScales().axes();
      if (met !== "rmse") chart.hline(0, { color: "var(--line-strong)", dash: "2 4" });
      var keys = ["ML", "FIX", "ADW", "MBE"];
      var dashes = { ML: "none", FIX: "none", ADW: "none", MBE: "7 4" };
      keys.forEach(function (k) {
        var arr = DATA[sc][k][met];
        var pts = [];
        for (var j = 0; j <= 200; j++) {
          var xx = -1 + 4 * j / 200;
          pts.push([xx, interp(arr, xx)]);
        }
        chart.line(pts, { color: COLS[k], width: k === "MBE" ? 2.2 : 2.6, dash: dashes[k] });
        chart.dots(D1.map(function (v, i) { return [v, arr[i]]; }), { color: COLS[k], r: 3.4 });
      });
      chart.vline(d, { dash: "3 3" });
      var parts = [];
      keys.forEach(function (k) {
        var v = interp(DATA[sc][k][met], d);
        parts.push(NAMES[k] + " <b>" + v.toFixed(3) + "</b>");
        chart.dots([[d, v]], { color: COLS[k], r: 5.2 });
      });
      var msg = "情形 " + sc + "，δ₁ = " + d.toFixed(2) + "：" + parts.join("；") + "。";
      if (met === "bias" && (sc === "A")) msg += " 情形 A 中固定加权无偏，但 δ₁ 大时方差爆炸——看它的 √MSE。";
      if (met === "bias" && sc !== "A") msg += " 情形 " + sc + " 有提前停止：固定加权在 δ₁ < 0 处低于其余估计，ML 在正 δ₁ 处高估。";
      if (met === "rmse") msg += " 固定加权的 √MSE 在多数点最高；ML 与自适应加权的曲线最接近。";
      if (met === "med") msg += " 中位无偏（虚线）的中位数最接近 0；ML 在正 δ₁ 处偏正。";
      read.innerHTML = msg;
      if (window.renderMathInElement) {
        window.renderMathInElement(read, { delimiters: [{ left: "$", right: "$", display: false }], throwOnError: false });
      }
    }
    mEl.addEventListener("change", draw);
    sEl.addEventListener("change", draw);
    dEl.addEventListener("input", draw);
    document.getElementById("viz-09-est").__redraw = draw;
    draw();
  }
  (window.__viz = window.__viz || []).push(init);
})();
</script>
```

**读图三件事**：

1. **先看 √MSE，再看偏倚**。固定加权（橙色）在情形 A 的偏倚几乎为 0，但 $\delta_1=3$ 时 √MSE 高达 $1.41$——方差爆炸。这正是原书「固定加权不应推荐」的依据。
2. **ML（蓝）在正 $\delta_1$ 处偏倚最大**，$\delta_1=2$ 时约 $0.28$；自适应加权（绿）把偏倚降到约 $0.17$，因为它按信息量加权，样本量重估对它的影响小。
3. **中位无偏（紫虚线）的中位数最平**。切到「残差中位数」指标，紫线几乎贴 0；但它的 √MSE 略高于 ML 与自适应加权——中位校正以 MSE 为代价。

> **关于图的来源**：数据由 `code/chapter-09.R` 的模拟生成（$B=20000$、种子 20261119），与书中 100,000 次运行的曲线形态一致但数值不同。原书图 9.2–9.4 的具体曲线未在正文给出数值，本图不声称逐点复现。

## 复算记录

本讲所有数字由 `code/chapter-09.R` 用 base R 重算。运行环境 R 4.6.0 + mvtnorm 1.4.1；二元正态用自写 16 点 Gauss–Legendre 积分，与 `pmvnorm` 的最大差 $1.1\times10^{-16}$。9.3 的模拟为教学构造（$B=20000$，种子 20261119）。完整输出如下。

```text
=====================================================================
 chapter-09.R  第 9 章 两阶段自适应设计的估计与 p 值  复算脚本
 教学实现，不是原书代码
=====================================================================

== 0. 环境 ==
R version 4.6.0 (2026-04-24) 
mvtnorm 1.4.1 ；pbivnorm / rpact 未安装，二元正态用自写 Drezner 型求积

  自写 bvn 与 pmvnorm 的最大差：1.11e-16

== 1. 9.1.3 设计常数 ==
  u1=2.4239, u2=2.0382, alpha1=0.00768, c=0.0208
  (6.1) 水平 = 1 - F(u1,u2) = 0.024998（应 0.025）
  书中：alpha1=0.00768、c=0.0208（u1=2.424、u2=2.038）。

== 2. 9.1.1 分阶段排序的整体 p 值 ==
  p1=0.06, p2=0.1026 -> C=0.0230
  Q = 1 - F(Phi^-1(1-0.00768), Phi^-1(1-C)) = 0.02707
  直接积分 (9.1) 核对 = 0.02707（差 1.3e-14）
  书中 0.0271。

  Fisher: alpha1 = c = exp(-chi2_{4,0.975}/2) = 0.0038
  p1p2=0.06*0.1026=0.00616 > alpha1 -> Q = 0.03749（书中 0.0375）
  p1p2=0.001 <= alpha1: Q=0.00937；重复 q2=0.00791（精确值更大）

  Fisher 示例 alpha1=.2, alpha0=.6: Q(p1,0)=0.20, Q(0.6,1)=0.60

== 3. 9.1.2 重复 p 值（反正态，WT Δ=0.25）==
  p1=0.008 -> q1=0.02580（书中 0.0258，远大于 p1）
  p1=0.06  -> q1=0.1227
  C=0.0230 -> q2=0.02782（书中 0.0278；精确 Q=0.02707）
  核验：用 cWT(nu) 求根得 q1=0.02580（与上式一致）
  注：q1 恒 ≥ alpha1 对应水平，故第一阶段重复 p 值比 p1 保守。

== 4. 9.1.2 重复 p 值（Fisher 乘积，alpha0=1）==
  最简单情形 alpha1=c=exp(-chi2_4,0.975/2)=0.0038
  p1=0.06 -> q1=0.2288（书中 0.2288）
  p1p2=0.00616 -> q2=0.0375（书中 0.0375，与精确 Q 相同）
  当 p1p2<=c 时精确 Q > q2：见第 2 节 0.001 的例子。
  (9.6) 示例 alpha0=0.6, nu=0.025: 根 c=0.004192, 左端=0.025000

  一般边界法 (9.7) 核验（alpha=0.025, alpha1=0.01, alpha0=0.5）：
    eta1=0.40, eta0=20.00, c=0.003834, w0=0.05, w1=0.5578
    p1      q1(9.7)   q1(解 alpha1nu=p1)
    0.001   0.00250   0.00250
    0.008   0.02000   0.02000
    0.020   0.05000   0.05000
    p1    p2     q2(9.7)   q2(解 cnu=x)
    0.006 0.05   0.00196   0.00196
    0.050 0.20   0.06175   0.06170
    0.400 0.80   0.68462   0.68462
    注：q2 第三分支与 q1 的 chi-square 分支一致；第一分支取 max 来自 alpha0nu。

== 5. 9.2.4 精确置信区间 ==
  p10=0.0762, p20=0.0588, z2t=2.1187（书中 0.0762/0.0588/2.1187）
  n2=20: 精确 95% CI = (0.0102; 0.6412)（书中 0.0102; 0.641）
  n2=60: 精确 95% CI = (0.0738; 0.5649)（书中 0.0738; 0.5650）
  合并 SD：n2=20 -> 0.9872；n2=60 -> 0.9937（书中 0.9872/0.9937）
  代入合并 SD 的精确限：n2=20 (0.0101; 0.6330)，n2=60 (0.0734; 0.5614)
  书中说明 rpact 的最终 CI 因使用合并 SD 而略不同；未安装 rpact，
  上式是按 (9.12)/(9.13) 用书中给出的 SD 复算的示范（教学构造）。

== 6. 9.2.2/9.2.4 重复置信区间 ==
  n2=20: 第一阶段 (-0.2220; 0.8620)，第二阶段 (0.0127; 0.6573)
  n2=60: 第一阶段 (-0.2220; 0.8620)，第二阶段 (0.1031; 0.5749)
  书中：(-0.222; 0.862) 与 (0.0127; 0.657) / (0.103; 0.575)。
  用 (9.11) 的显式核对：u2=Phi^-1(1-c)=2.0376，p1/p2 的权重为 1/sqrt(2)。

== 7. 9.2.4 无效停止 alpha0=0.30 ==
  u1=2.4006, u2=2.0187（书中 2.4006 与 2.0187）
  对应 alpha1=0.00818, c=0.0218；水平条件经二分复核。
  n2=20: 第一阶段 (-0.2168; 0.8568)，第二阶段 (0.0158; 0.6542)
  书中 (-0.217; 0.856) 与 (0.0158; 0.654)。
  (9.10) l~0 = 0.2027（书中 0.203）
  下界固定为 l~0 的 xb2 分界：0.7238（书中 0.724）
  xb2=0.724 -> (0.2027; 0.8412)；xb2=2 -> (0.2027; 1.4792)
  书中 (0.203; 0.841) 与 (0.203; 1.479)。

== 8. 9.3 点估计比较（教学构造，非原书数据）==
  书中为 100,000 次运行的模拟（图 9.2–9.4）；这里用 B=20000 次
  重跑同一设计，仅作定性对照；数值不可与书中曲线逐点比较。
  情形 A 自检：max|ADW-MBE| = 7.71e-13（理论应完全重合）

  平均偏倚（除以 se1）：
  情形 A (alpha1=0.000, alpha0=1.00)
    d1   ML      FIX     ADW     MBE
    -1    0.006  -0.000   0.004   0.004
    +0    0.052  -0.002   0.030   0.030
    +1    0.177   0.001   0.104   0.104
    +2    0.277   0.007   0.169   0.169
    +3    0.177  -0.003   0.109   0.109
  情形 B (alpha1=0.005, alpha0=0.50)
    d1   ML      FIX     ADW     MBE
    -1   -0.194  -0.117  -0.161  -0.161
    +0   -0.286  -0.197  -0.247  -0.248
    +1   -0.018  -0.067  -0.038  -0.052
    +2    0.265   0.152   0.216   0.146
    +3    0.218   0.188   0.205   0.107
  情形 C (alpha1=0.005, alpha0=1.00)
    d1   ML      FIX     ADW     MBE
    -1    0.006   0.002   0.004   0.004
    +0    0.054   0.010   0.036   0.035
    +1    0.183   0.053   0.128   0.113
    +2    0.305   0.173   0.247   0.178
    +3    0.209   0.177   0.195   0.091
  情形 D (alpha1=0.000, alpha0=0.50)
    d1   ML      FIX     ADW     MBE
    -1   -0.203  -0.126  -0.170  -0.170
    +0   -0.281  -0.198  -0.244  -0.244
    +1   -0.041  -0.137  -0.079  -0.079
    +2    0.221  -0.035   0.119   0.119
    +3    0.182  -0.001   0.113   0.113

  均方误差的平方根（除以 se1）：
  情形 A
    d1   ML      FIX     ADW     MBE
    -1    0.426   0.549   0.449   0.449
    +0    0.516   0.571   0.513   0.513
    +1    0.677   0.713   0.654   0.654
    +2    0.766   1.054   0.801   0.801
    +3    0.777   1.408   0.915   0.915
  情形 B
    d1   ML      FIX     ADW     MBE
    -1    0.798   0.838   0.809   0.809
    +0    0.820   0.826   0.817   0.815
    +1    0.929   0.912   0.916   0.899
    +2    0.874   0.936   0.892   0.858
    +3    0.811   0.875   0.832   0.868
  情形 C
    d1   ML      FIX     ADW     MBE
    -1    0.426   0.551   0.451   0.451
    +0    0.523   0.594   0.530   0.527
    +1    0.703   0.734   0.700   0.676
    +2    0.804   0.887   0.828   0.792
    +3    0.803   0.874   0.826   0.863
  情形 D
    d1   ML      FIX     ADW     MBE
    -1    0.806   0.844   0.816   0.816
    +0    0.824   0.820   0.815   0.815
    +1    0.919   0.896   0.887   0.887
    +2    0.843   1.108   0.874   0.874
    +3    0.795   1.424   0.930   0.930

  残差的中位数（除以 se1）：
  情形 A
    d1   ML      FIX     ADW     MBE
    -1    0.002  -0.000   0.001   0.001
    +0    0.020  -0.004   0.003   0.003
    +1    0.064  -0.071   0.001   0.001
    +2    0.179  -0.205   0.009   0.009
    +3    0.081  -0.229  -0.010  -0.010
  情形 B
    d1   ML      FIX     ADW     MBE
    -1   -0.074  -0.005  -0.031  -0.031
    +0   -0.229  -0.108  -0.172  -0.172
    +1    0.015  -0.062  -0.018  -0.021
    +2    0.191  -0.022   0.083   0.000
    +3    0.101   0.131   0.112   0.011
  情形 C
    d1   ML      FIX     ADW     MBE
    -1   -0.003   0.001  -0.002  -0.002
    +0    0.015  -0.003   0.004   0.004
    +1    0.062  -0.055   0.000  -0.002
    +2    0.185  -0.022   0.084   0.001
    +3    0.090   0.115   0.096  -0.016
  情形 D
    d1   ML      FIX     ADW     MBE
    -1   -0.073   0.005  -0.025  -0.025
    +0   -0.218  -0.097  -0.161  -0.161
    +1    0.003  -0.084  -0.026  -0.026
    +2    0.166  -0.212  -0.008  -0.008
    +3    0.098  -0.213   0.001   0.001

  读法与书中结论对照：
  - FIX 在情形 A 均值无偏（≈0），但在 B–D 出现系统偏倚；MSE 最差，
    尤其 A 中 d1 较大时（方差过大），与图 9.2/9.3 的定性结论一致。
  - ML 在正 d1 处中位数偏正（高估疗效）；ADW 的中位偏倚小得多。
  - MBE 的中位数在四种情形下都接近 0；MSE 略高于 ML/ADW，
    体现“中位无偏校正以略高的 MSE 为代价”。
  - 情形 A 中 ADW 与 MBE 完全重合（alpha1=0, alpha0=1 的精确 50% 下界）。

== 9. 案例 9.1 教学构造：观测数据的 p 值、区间与点估计 ==
  （教学构造，非原书数据；数据取自 9.2.4 的示例均值）
  n2=20: C=0.01706, 精确 Q=0.02162, 重复 q1=0.1478, q2=0.02036
         ML=0.3350, 固定加权=0.3350, 自适应加权=0.3350, 中位无偏=0.3287
  n2=60: C=0.00170, 精确 Q=0.00867, 重复 q1=0.1478, q2=0.00186
         ML=0.3425, 固定加权=0.3350, 自适应加权=0.3390, 中位无偏=0.3340
  读法：n2=20 时四种估计都接近 0.335；n2=60 时 ML=0.3425、ADW=0.3390
  高于固定加权 0.335，中位无偏=0.3340 略低。点估计对 n2 的选择敏感。

== 10. 软件说明 ==
  原书 9.1.3/9.2.4 用 rpact 复现重复 p 值与重复置信区间；本机未安装，
  所有数值均由 (9.1)–(9.13) 手写重算。9.3 的模拟为教学构造。

完成。
```

**与书对照**：

| 项目 | 书中 | 复算 | 说明 |
|---|---:|---:|---|
| $\alpha_1$（WT，Δ=0.25） | 0.00768 | 0.00768 | 一致 |
| $c$ | 0.0208 | 0.0208 | 一致 |
| (6.1) 水平 | 0.025 | 0.024998 | 舍入 |
| 精确 $Q$（$p_1=0.06$, $p_2=0.1026$） | 0.0271 | 0.02707 | 一致 |
| $q_1$（$p_1=0.008$） | 0.0258 | 0.02580 | 一致 |
| $q_2$（$C=0.0230$） | 0.0278 | 0.02782 | 一致 |
| Fisher $\alpha_1=c$ | 0.0038 | 0.0038 | 一致 |
| Fisher 精确 $Q$（$p_1p_2=0.00616$） | 0.0375 | 0.03749 | 一致 |
| Fisher $q_1$（$p_1=0.06$） | 0.2288 | 0.2288 | 一致 |
| Fisher $q_2$（$p_1p_2=0.00616$） | 0.0375 | 0.03749 | 与 $Q$ 相同 |
| $p_{1,0}$ / $p_{2,0}$ | 0.0762 / 0.0588 | 0.0762 / 0.0588 | 一致 |
| $\tilde z_2$ | 2.1187 | 2.1187 | 一致 |
| 精确 CI，$n_2=20$ | $(0.0102;0.641)$ | $(0.0102;0.6412)$ | 一致 |
| 精确 CI，$n_2=60$ | $(0.0738;0.5650)$ | $(0.0738;0.5649)$ | 一致 |
| RCI，$n_2=20$ | $(-0.222;0.862)$、$(0.0127;0.657)$ | $(-0.2220;0.8620)$、$(0.0127;0.6573)$ | 一致 |
| RCI，$n_2=60$ | $(0.103;0.575)$ | $(0.1031;0.5749)$ | 一致 |
| 合并 SD | 0.9872 / 0.9937 | 0.9872 / 0.9937 | 一致 |
| 无效停止 $u_1$ / $u_2$ | 2.4006 / 2.0187 | 2.4006 / 2.0187 | 一致 |
| 无效停止 RCI（$n_2=20$） | $(-0.217;0.856)$、$(0.0158;0.654)$ | $(-0.2168;0.8568)$、$(0.0158;0.6542)$ | 一致 |
| $\tilde l_0$ | 0.203 | 0.2027 | 一致 |
| 下界固定分界 $\bar x_2$ | 0.724 | 0.7238 | 一致 |
| 区间 $(0.203;0.841)$ / $(0.203;1.479)$ | 书值 | $(0.2027;0.8412)$ / $(0.2027;1.4792)$ | 一致 |

> **关于 rpact 的最终区间**：原书说明 rpact 用两阶段合并标准差（$0.9872$ / $0.9937$）计算 (9.13)，得到的最终区间与书中「已知 $\sigma$」版本略有不同，并验证把 rpact 区间端点代入 (9.13) 恰得 $0.025$。本机未安装 rpact，复算脚本用书中给出的 SD 按 (9.12)/(9.13) 重算，得 $(0.0101;0.6330)$ 与 $(0.0734;0.5614)$；方向一致，但不与 rpact 输出逐位比对。

> **关于 9.3 的模拟**：书中为 100,000 次、图 9.2–9.4 未给数值表；本讲用 $B=20000$ 重跑同一设计，只作定性对照。情形 A 中自适应加权与中位无偏的最大差为 $7.7\times10^{-13}$，验证了理论重合。模拟的随机误差约 $\pm0.01$（偏倚）与 $\pm0.02$（√MSE），不宜逐点比较。

## 练习

> 先自己写，再展开答案。计算题保留三到四位小数；需要二元正态 $F(\cdot,\cdot)$ 的题目可以用书中的数值反推，或说明「用 $F$ 表示」即可。

<div class="exercise">
<p><strong>练习 9.1</strong>　由三种情形的概率之和推导 (9.1) 的第二行。提示：情形 2 的概率是 $P(p_1'\le\alpha_1)$（$p_1'$ 均匀），情形 3 是矩形上的二重积分。</p>
<details><summary>展开答案</summary>
<p>情形 2 要求 $\alpha_1<p_1<\alpha_0$ 且 $p_1'\le\alpha_1$；$p_1'$ 均匀，概率为 $\alpha_1$。情形 3 要求 $p_1'\in(\alpha_1,\alpha_0)$ 且 $C(p_1',p_2')\le C(p_1,p_2)$，概率为 $\int_{\alpha_1}^{\alpha_0}\int_0^1\mathbf 1_{\{C(x,y)\le C(p_1,p_2)\}}dy\,dx$。两式相加即 (9.1) 第二行。情形 1 给出 $p_1$，因为 $P(p_1'\le p_1)=p_1$。</p>
</details>
</div>

<div class="exercise">
<p><strong>练习 9.2</strong>　验证 Fisher 的特例：$\alpha_1=0.20$、$\alpha_0=0.60$，$p_1=0.40$、$p_2\to0$。求 $Q$ 的极限，并说明为什么它不依赖 $p_2$。</p>
<details><summary>展开答案</summary>
<p>$p_1p_2\to0\le\alpha_1$，用 (9.2) 第二行：$Q=\alpha_1+p_1p_2(\ln\alpha_0-\ln\alpha_1)\to\alpha_1=0.20$。原因是 $p_2\to0$ 时「已拒绝」区域 $\{x\le p_1p_2\}$ 缩到 0，而组合函数 $C(p_1,p_2)\to0$ 使 $C(x,y)\le C(p_1,p_2)$ 的区域近似为 $\{xy\le0\}$，其概率趋于 $\alpha_1$ 加上被截断的部分。</p>
</details>
</div>

<div class="exercise">
<p><strong>练习 9.3</strong>　说明为什么 $Q(\alpha_0,1)=\alpha_0$（Fisher，任意 $\alpha_1<\alpha_0<1$）。</p>
<details><summary>展开答案</summary>
<p>$p_1=\alpha_0$ 落在停止区，所以按第一行 $Q=p_1=\alpha_0$。这与第三行在 $p_1\to\alpha_0$、$p_2=1$ 时的极限一致：$p_1p_2=\alpha_0$，$Q=\alpha_0(1+\ln\alpha_0-\ln\alpha_0)=\alpha_0$。</p>
</details>
</div>

<div class="exercise">
<p><strong>练习 9.4</strong>　计算反正态情形 $p_1=0.06$、$p_2=0.1026$ 的组合统计量 $C$（等权），并验证 $C=0.0230$。</p>
<details><summary>展开答案</summary>
<p>$\Phi^{-1}(1-0.06)=\Phi^{-1}(0.94)=1.5548$，$\Phi^{-1}(1-0.1026)=\Phi^{-1}(0.8974)=1.2652$。$C=1-\Phi((1.5548+1.2652)/\sqrt2)=1-\Phi(1.9940)=0.0231$。与书中 $0.0230$ 一致（舍入）。复算脚本给出 $0.02305$。</p>
</details>
</div>

<div class="exercise">
<p><strong>练习 9.5</strong>　在 9.1.3 的反正态设计下，$p_1=0.008$ 的重复 p 值 $q_1=0.0258$。解释为什么它远大于 $p_1$，并说明这与「$p_1=0.00768$ 时 $q_1=\alpha$」如何衔接。</p>
<details><summary>展开答案</summary>
<p>$q_1=\sup\{\nu:\,p_1>\alpha_{1,\nu}\}$；要让 $\alpha_{1,\nu}$ 升到 $0.008$，需要 $\nu$ 大到 $0.0258$（WT 族在 $\nu=0.025$ 时 $\alpha_{1,\nu}=0.00768$）。$p_1=0.00768$ 恰好等于 $\alpha_1$，对应 $\nu=\alpha=0.025$，即 $q_1=\alpha$。$p_1$ 再大一点，$q_1$ 就快跳到 $0.026$——重复 p 值在边界附近对 $p_1$ 极其敏感，这正是它保守的另一种表现。</p>
</details>
</div>

<div class="exercise">
<p><strong>练习 9.6</strong>　Fisher 乘积、$\alpha_0=1$、$p_1=0.02$、$p_2=0.05$。分别求精确 $Q$ 与重复 $q_2$，并解释差异。</p>
<details><summary>展开答案</summary>
<p>$p_1p_2=0.001<0.0038=\alpha_1$。精确：$Q=0.0038+0.001\times(-\ln0.0038)=0.0038+0.001\times5.572=0.00937$。重复：$q_2=0.001-0.001\ln0.001=0.00791$。精确值更大，因为非随机截断：$p_1p_2\le\alpha_1$ 时，$\{p_1'\le p_1p_2\}$ 区域已经拒绝，精确 p 值把它算进去；重复 p 值只按 $c_\nu$ 边界，不含这部分。</p>
</details>
</div>

<div class="exercise">
<p><strong>练习 9.7</strong>　验证 (9.6) 的根：$\alpha_0=0.6$、$\nu=0.025$ 时，求 $c_\nu$ 使 $c_\nu(1+\ln0.6-\ln c_\nu)=0.025$。</p>
<details><summary>展开答案</summary>
<p>数值解 $c_\nu=0.004192$（复算脚本）。代回：$0.004192\times(1-0.5108+5.4749)=0.004192\times5.9641=0.02500$。检查非随机截断：$c_\nu=0.0042\le\alpha_1$（若 $\alpha_1\ge0.0042$ 才可用第一阶段的 $\alpha_{1,\nu}$；否则必须用共同边界）。</p>
</details>
</div>

<div class="exercise">
<p><strong>练习 9.8</strong>　用 (9.11) 验证 $n_2=20$ 的第二阶段重复下界 $0.0127$（$\bar x_1=0.32$、$\bar x_2=0.35$、$u_2=2.038$）。</p>
<details><summary>展开答案</summary>
<p>$\sqrt{20}=\sqrt{20}$，故 $\tilde\theta=(0.32+0.35)/2=0.335$；$\mathrm{se}$ 项：$\Phi^{-1}(1-c)/(\,1/\sqrt{20}+1/\sqrt{20}\,)=\Phi^{-1}(1-0.0208)\times\sqrt{20}/2$。$\Phi^{-1}(0.9792)=2.0376$，$2.0376\times4.4721/2=4.556$，除以 $\sqrt{20}=4.4721$ 得 $1.0188$。$l=0.335-1.0188\times(20^{-1/2})$？注意 (9.11) 的分母是 $w_1/\mathrm{se}_1+w_2/\mathrm{se}_2=(1/\sqrt2)(\sqrt{20}+\sqrt{20})=\sqrt{40}$。$l=0.335-2.0376/\sqrt{40}=0.335-0.3222=0.0128$。与复算 $0.0127$ 一致。</p>
</details>
</div>

<div class="exercise">
<p><strong>练习 9.9</strong>　说明为什么精确置信限要求「遵守预定停止规则」，而重复置信限不要求。</p>
<details><summary>展开答案</summary>
<p>精确限的构造依赖排序 $\succeq_\delta$：它把「停在期中」与「继续到第二阶段」的样本点按 $p_1'$ 与 $\alpha_1,\alpha_0$ 比较。若实际停止规则与预定不同（例如 $p_1=0.3$ 时停试），该样本点既不在「$p_1\le\alpha_1$ 停」也不在「继续」的定义域里，排序无定义，$P_\delta(x'\succeq_\delta x)$ 无法计算。重复限只要求「对每个 $\delta$、每个阶段，检验的 I 类错误不超过水平」，不依赖样本空间的全局排序，所以任何停止规则下都成立。</p>
</details>
</div>

<div class="exercise">
<p><strong>练习 9.10</strong>　由 (9.14) 说明：当样本量按条件功效重估时，ML 的偏倚为什么通常为正。</p>
<details><summary>展开答案</summary>
<p>条件功效随 $\bar x_1$ 增大而增大（第 7 章），所以 $\bar x_1$ 越大、达到目标 CP 所需 $\tilde n_2$ 越少，$\mathcal R=\tilde n_2/n_1$ 越小，$v=1/(1+\mathcal R)$ 越大。于是 $v$ 与 $\bar x_1$ 正相关，$\mathrm{Cov}(v,\bar x_1)>0$，由 (9.14) 偏倚为正。直观上：期中看到大效应时试验提前「收手」，后续小样本的均值把总均值拉低得不够，于是总体高估。</p>
</details>
</div>

<div class="exercise">
<p><strong>练习 9.11</strong>　用 (9.15) 计算 $\mathcal R_{\min}=0.1$、$\mathcal R_{\max}=5$、$\sigma/\sqrt{n_1}=0.2$ 时的偏倚上界。</p>
<details><summary>展开答案</summary>
<p>$1/(1+0.1)=0.9091$，$1/(1+5)=0.1667$，差 $0.7424$。上界 $=0.4\times0.2\times0.7424=0.0594$。即 ML 的均值偏倚不超过 $0.059$，约为 $\mathrm{se}_1$ 的 $0.30$ 倍。</p>
</details>
</div>

<div class="exercise">
<p><strong>练习 9.12</strong>　在情形 A（$\alpha_1=0,\alpha_0=1$）中，为什么自适应加权估计与中位无偏估计完全重合？</p>
<details><summary>展开答案</summary>
<p>情形 A 中试验总继续，重复区间精确（9.2.2 节）；$\alpha=0.5$ 的重复下界与 $\tilde\theta$ 重合（9.3.4 节）；而精确 50% 下界给出中位无偏估计（9.3.3 节）。三者重合，故 $\tilde\theta$ 就是中位无偏估计。复算的最大差 $7.7\times10^{-13}$ 是数值误差。</p>
</details>
</div>

<div class="exercise">
<p><strong>练习 9.13</strong>　原书说「固定加权估计的 MSE 在情形 A 也最差」，这与它「均值无偏」矛盾吗？</p>
<details><summary>展开答案</summary>
<p>不矛盾。均值无偏只说明偏倚项为 0，MSE 还有方差项。固定加权的方差 $\propto\tau^2+(1-\tau)^2E(1/\mathcal R)$；当 $\tilde n_2$ 很小时 $1/\mathcal R$ 很大，方差爆炸。情形 A 中 $\alpha_1=0,\alpha_0=1$ 没有停止，但样本量重估在 $\bar x_1$ 大时仍会把 $\tilde n_2$ 压到 $\mathcal R_{\min}=0.1$，于是权重 0.5/0.5 的固定加权把一半权重给了只有计划 10% 样本的第二阶段，方差因此很大。</p>
</details>
</div>

<div class="exercise">
<p><strong>练习 9.14</strong>　为什么未知方差下「精确置信区间」困难，而「精确 p 值」不难？</p>
<details><summary>展开答案</summary>
<p>p 值组合只要求分阶段 p 值满足 p-clud；t 检验的 p 值在正态下精确满足这一条，所以整体 p 值可精确构造。置信区间需要把 $\alpha_{1,\delta},\alpha_{0,\delta}$ 也随 $\delta$ 平移，而这两个边界含 $\mathrm{se}_1$；未知方差时 $\mathrm{se}_1$ 是估计量，边界变成数据依赖的随机量，$Q_\delta$ 的单调性与精确覆盖率都不再自动成立。原书给的两条路线（代入整体方差估计、用 t 的精确 p 值）都只是渐近精确。</p>
</details>
</div>

## 英汉术语

| 英文 | 中文 | 备注 |
|---|---|---|
| stage-wise ordering | 分阶段排序 | 9.1.1；精确 p 值与精确限的基础 |
| overall exact p-value | 整体精确 p 值 | $Q(p_1,p_2)$，(9.1) |
| repeated p-value | 重复 p 值 | $q_1,q_2$，(9.3)–(9.7) |
| p-clud | p 值条件分布控制 | (6.2)；保证 $Q$ 有效 |
| non-stochastic curtailment | 非随机截断 | Fisher 的 $c\le\alpha_1$；$Q$ 第二行的来源 |
| monitoring property | 监视性质 | 重复 p 值/区间可在每阶段报告 |
| conservative | 保守的 | 重复 p 值在预定停止规则下严格保守 |
| nested family of tests | 嵌套检验族 | 由 $Q\le\nu$ 反推的检验族 |
| shifted p-value | 平移 p 值 | $p_{k,\delta}=1-\Phi((\hat\theta_k-\delta)/\mathrm{se}_k)$ |
| exact confidence bound | 精确置信限 | $l^e_{k,\theta}$，需遵守停止规则 |
| repeated confidence interval (RCI) | 重复置信区间 | $l^r_{k,\theta}$，随时可报 |
| monitoring | 监查 | 每阶段可报区间而不损覆盖率 |
| two-sided confidence interval | 双侧置信区间 | 由 $H_0^{(-)}$ 与 $H_0^{(+)}$ 两个单侧检验构造 |
| futility bound | 无效界 | $\alpha_0<1$；9.2.4 的 0.30 |
| binding | 约束性 | 无效停止必须执行 |
| maximum likelihood estimate | 极大似然估计 | $\bar x$，9.3.1 |
| fixed weighted ML estimate | 固定加权 ML 估计 | $\hat x_\tau$，9.3.2 |
| adaptively weighted ML estimate | 自适应加权 ML 估计 | $\tilde\theta$，(9.16) |
| median unbiased estimate | 中位无偏估计 | 50% 精确区间的端点，9.3.3 |
| mean bias | 均值偏倚 | $E_\mu(\bar x)-\mu$，(9.14) |
| median bias | 中位偏倚 | 中位数减真值 |
| mean square error (MSE) | 均方误差 | 方差 + 偏倚² |
| consistency | 相合性 | 样本量趋于无穷时依概率收敛 |
| conditional power | 条件检验效能 | 样本量重估的依据 |
| sample size reassessment | 样本量重估 | $\mathcal R=\tilde n_2/n_1$ |
| truncation | 截断 | $\mathcal R_{\min},\mathcal R_{\max}$；ML 偏倚上界 (9.15) |
| inverse normal combination | 反正态组合 | (6.7)；显式区间 (9.11) |
| Fisher's product test | Fisher 乘积检验 | $C=p_1p_2$；显式 (9.2)、(9.5) |
| CRP principle | 条件拒绝概率原则 | 多阶段精确区间的一种解法 |
| backward mapping | 反向映射 | Gao et al. 的多阶段区间方法 |
| recursive combination test | 递归组合检验 | Brannath et al. (2002) |

## 易错点

1. **把 $p_2$ 当整体 p 值报告**。第二阶段的 $p_2$ 没有考虑「进入第二阶段」这一选择，必须用 $Q$ 或 $q_2$。
2. **把精确 $Q$ 与重复 $q$ 混用**。$Q$ 要求遵守预定停止规则；$q$ 允许自由停止但保守。报告时要说明用的是哪一种。
3. **以为 $q_1$ 是最终 p 值**。试验继续到第二阶段后，最终 p 值应报告 $q_2$（或 $Q$），不是 $q_1$。
4. **忘记 $Q$ 在继续域内被夹在 $(\alpha_1,\alpha_0)$**。$Q$ 永远不会低于 $\alpha_1$；这不是 bug，而是分阶段排序的代价。
5. **在 $p_1p_2\le\alpha_1$ 时仍用 $q_2=Q$**。此时精确 $Q$ 更大（非随机截断），重复 $q_2$ 更小；二者不相等。
6. **把 (9.6) 的 $c_\nu$ 当成任意 $\nu$ 都可用**。当 $c_\nu>\alpha_{1,\nu}$ 时不能用 $\alpha_{1,\nu}$ 作第一阶段拒绝界，必须改用共同边界。
7. **用 (9.7) 时忘记分段**。$\nu$ 在 $\varpi_0$、$\varpi_1$ 两侧的公式不同；代错段会得到错误的 $q_2$。
8. **以为精确区间在任何停止方式下都有效**。精确限只在「$p_1\le\alpha_1$ 或 $p_1\ge\alpha_0$ 才停」时有定义；违反规则时排序无定义。
9. **把第一阶段重复区间当成「比精确区间差」**。它更宽是因为用了 $\alpha_1$ 而非 $\alpha$ 的水平；这是监视性质的代价，不是计算错误。
10. **在 (9.12)/(9.13) 中忘记 $\tilde n_2$ 是实际样本量**。当样本量被重估时，公式中的 $\tilde n_2$ 是新值，不是计划值。
11. **把 rpact 的最终区间与「已知 $\sigma$」版本逐位比较**。rpact 用合并标准差，端点会略有移动；书中已解释，复算时要用同一个 $\sigma$。
12. **把 $\tilde l_0$ 当成第二阶段下界本身**。它是下界的**上界**（$\min\{\tilde l_0,\tilde l_2\}$）；$\bar x_2$ 大时下界被它钉住。
13. **在无效停止设计中直接套无无效停止的 $u_1,u_2$**。$u_1=2.4006$、$u_2=2.0187$ 是另一个设计，其 p 值与区间不能与无无效停止版本直接比较。
14. **把 ML 的偏倚归因于「样本量变化」**。(9.14) 说明偏倚来自 $1/(1+\mathcal R)$ 与 $\bar x_1$ 的协方差；若 $\tilde n_2$ 与 $\bar x_1$ 无关，即使样本量变化也没有偏倚。
15. **以为固定加权估计「总是无偏所以更好」**。它只在无提前停止时均值无偏；有停止时它仍有偏倚（因为停止规则会影响 $\bar x_2$ 的可用性），且方差很大。
16. **把自适应加权估计当成「万能校正」**。它减小样本量调整带来的偏倚，但不减小停止规则带来的偏倚；情形 B–D 中它与 ML 的偏倚相近。
17. **用均值无偏评价中位无偏估计**。中位无偏只保证中位数等于真值；均值可能偏。反之亦然。
18. **忽略相合性的条件**。有提前停止时，只有两个样本量都趋于无穷才相合；固定加权在只有一个样本量增大时不相合。
19. **把 50% 精确区间的下界与上界混用**。下界是 $(l^e_{0.5};\infty)$ 的左端，上界是 $(-\infty;l^e_{0.5})$ 的右端；两者的中位无偏性方向相反。
20. **以为未知方差的精确区间「只是还没实现」**。原书说它「困难甚至不可能」；现有方法都是渐近的，不要把模拟中「看起来覆盖 95%」当成精确。

## 原书问题记录

1. **Fisher 公式 (9.2) 第一行的条件与第二、三行重叠**。原文第一行写「$p_1\le\alpha_1$ 或 $p_1\ge\alpha_0$」，第二、三行写「$\alpha_1<p_1<\alpha_0$ 且 ……」，条件本身互斥，没有冲突。但排版上 (9.2) 的第三行在译本中截断（`\r ]`），本讲按 MathML 与上下文补全为 $p_1p_2+p_1p_2(\ln\alpha_0-\ln(p_1p_2))$。
2. **图 9.1 的 $\alpha_1=0.20$、$\alpha_0=0.60$ 是演示值**。它们不对应任何 $\alpha=0.025$ 的设计；原书用它们只是为了让曲面在图上展开。不要把这两个数与 9.1.3 的 $0.00768$ 混淆。
3. **9.1.3 的 $q_1=0.0258$ 与 $p_1=0.008$ 的对应**。书中写「若 $p_1$ 等于边界 $0.00768$，则 $q_1=\alpha$；若 $p_1=0.008$，则 $q_1=0.0258$」。复算确认：$q_1(p_1=0.008)=0.025801$，$q_1(p_1=0.00768)=0.025000$。$p_1$ 只增大 $0.00032$，$q_1$ 却从 $0.0250$ 跳到 $0.0258$——不是笔误，而是 WT 边界在 $\nu\approx\alpha$ 附近的斜率所致。
4. **9.2.4 的「(9.12)」与「(9.13)」编号**。原书正文在 9.2.1 节给出了 (9.8)、(9.9) 两个编号，但数值例中把下界方程称为 (9.12)、上界方程称为 (9.13)，中间的 (9.10)、(9.11) 用于重复区间。本讲沿用书中的编号，但读者可能疑惑「(9.12) 从哪来」——它就是 (9.9) 在等权反正态、$\alpha_{0,\delta}=1$ 下的展开。
5. **rpact 最终区间的差异**。书中说 rpact 的最终区间「略有不同」，原因是它用两阶段合并标准差。这不是书中的错误，而是一个容易忽略的实现细节；复算时必须用同一个 $\sigma$ 才能对上。
6. **无效停止的 $u_1=2.4006$、$u_2=2.0187$ 的来源**。书中只给数值，未给方程。本讲补出水平条件 $1-\Phi(\Phi^{-1}(0.7))-F(u_1,u_2)+F(\Phi^{-1}(0.7),u_2)=0.025$（$u_2=u_1 2^{-0.25}$），复算确认。
7. **$\tilde l_0=0.203$ 的符号**。书中写 (9.10) 为 $\tilde l_{\delta,0}$，但在 9.2.4 的段落里又写 $\tilde l_{0,\theta}$；本讲统一用 $\tilde l_0$ 指代 (9.10)。
8. **图 9.2–9.4 的数值未给**。原书只给曲线，未给数值表；本讲的模拟表是独立重跑，不能与书中曲线逐点对照。
9. **9.3.5 说「情形 A 中自适应加权与中位无偏重合」**。这是 $\alpha_1=0,\alpha_0=1$ 时重复区间精确的推论；书中没有展开证明，本讲在练习 9.12 中补出。
10. **9.4 节标题「Extensions」的覆盖范围**。原书这一节同时讨论未知方差、二元、多阶段与 CRP/backward mapping，篇幅不长但每条都指向不同的文献；本讲按原书顺序概述，不展开各方法的推导。

## 复习清单

- [ ] 能写出分阶段排序的三条规则，并由它们推出 (9.1)
- [ ] 能说明 p-clud 下 $Q$ 为什么有效、独立均匀时为什么精确
- [ ] 能写出 Fisher 的 (9.2) 并验证 $Q(p_1,0)=\alpha_1$、$Q(\alpha_0,1)=\alpha_0$
- [ ] 能说明反正态组合的整体 p 值为什么等于 $t_1=w_1^2$ 的成组序贯 p 值
- [ ] 能写出重复 p 值的水平条件 (9.3) 与拒绝域 (9.4)
- [ ] 能解释 $q_1,q_2$ 的求法与 $\nu_0>\nu_2$ 的含义
- [ ] 能说明重复 p 值的监视性质与保守性代价
- [ ] 能写出 (9.5)、验证 (9.6)、说出 (9.7) 的三段结构
- [ ] 能手算 9.1.3 的 $Q=0.0271$、$q_1=0.0258$、$q_2=0.0278$
- [ ] 能说明精确限的构造、单调性与「必须遵守停止规则」
- [ ] 能写出 (9.10)、(9.11) 并解释监视性质
- [ ] 能复算 $(0.0102;0.641)$ 与 $(0.0738;0.5650)$ 的来历
- [ ] 能复算无效停止的 $u_1,u_2$、$\tilde l_0$ 与 $0.724$ 分界
- [ ] 能比较四种点估计的构造、偏倚与 MSE
- [ ] 能说明情形 A–D 的设计差异与图的读法
- [ ] 能说出未知方差、二元、多阶段扩展的边界

## 下一讲预告

第 10 章把两阶段自适应设计推广到**生存数据**：终点是事件时间，期中分析时部分患者尚未观察到事件，信息量由事件数而非样本量决定。核心问题有三个：(i) 用 Cox 模型的 score 统计量或 log-rank 统计量做期中检验时，信息分数如何定义；(ii) 样本量重估如何按事件数进行；(iii) 比例风险假定被破坏时，自适应设计还能不能保持水平。第 10 章还会讨论「信息时间」与「日历时间」的分离，以及删失对条件功效计算的影响。

## 自测

1. 说出分阶段排序与重复 p 值各自的一个优点与一个缺点。
2. 为什么 $Q$ 在继续域内不能低于 $\alpha_1$？这对「第二阶段扩到很大」意味着什么？
3. 写出 $q_1$ 与 $q_2$ 的求根方程（反正态、WT 族）。
4. 精确区间与重复区间各需要什么前提？违反前提时会发生什么？
5. 用 (9.14) 解释：为什么条件功效驱动的样本量重估会让 ML 高估疗效？
6. 为什么固定加权估计在情形 A 的 MSE 也最差？
7. 中位无偏估计怎么由 50% 精确区间得到？为什么它需要一个「精确」的 50% 区间？
8. 未知方差下，p 值可以精确而区间不行，原因是什么？

> 参考答案见各节与练习；自测不另附答案，用于检查能否在不翻书的情况下说清每一条。
