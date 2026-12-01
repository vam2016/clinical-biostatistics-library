# 第 8 章　最优自适应设计

> 第 6 章给出组合检验与条件错误函数，第 7 章给出条件检验效能（CP）与样本量重估公式。但两章都没有回答一个更根本的问题：**在给定的 $\alpha_1,\alpha_0$ 与目标 CP 下，哪一条 $A(p_1)$ 曲线最省样本？**
>
> Fisher 乘积、反正态、圆形检验都是「数学上方便」的选择，不是优化问题的解。本章介绍 Brannath & Bauer (2004) 的**最优条件错误函数**：在控制整体水平、并要求继续域内 CP 达到目标值的约束下，最小化期望第二阶段信息量。它的解有闭式结构——一条由 Lagrange 乘子和第一阶段 $p$ 值密度刻画的曲线。
>
> 本章的结论有边界：最优性只相对于「目标效应 $\theta_a$」「目标 CP」「边界 $\alpha_1,\alpha_0$」「密度的选择」而言。换掉其中任何一个，最优曲线就变。8.1.3 的先验与 8.1.4 的极大似然，就是四种不同的密度选择；8.3 再加入样本量上下限；8.4 说明真实试验中还要处理数据依赖的 $\theta_a$ 与 $\mathrm{cp}$。
>
> **页码说明**：据 EPUB 目录，第 8 章起于印刷页 261；下一章（第 9 章）起于印刷页 277。目录未给章末页，未用 PDF 复核；本书只有 EPUB，不做「PDF 页 = 印刷页 + 23」的换算。
>
> **阅读建议**：8.1.2 是技术验证，可以跳过而不影响使用；但 8.1.1 的 (8.1)、(8.5) 与 8.1.3 的密度选择必须读懂。8.2 的数字很密，建议先看「A 越大、所需 $n_2$ 越小」这一条，再对照图 8.1 与表 8.2。8.3 的上下限公式容易把 $C_{\min}$ 与 $C_{\max}$ 记反，记住「**样本量上限对应 A 的下限**」。

## 学习目标

学完这一讲，你应该能：

1. 说明为什么 Fisher、反正态等组合函数是「方便」而非「最优」；
2. 由 CP 方程推导第二阶段信息量 (8.1)，并说明 $A$ 与 $\mathcal I_2$ 的反向关系；
3. 写出期望样本量损失 (8.2)、水平约束 (8.3) 与可行性条件 (8.4)；
4. 解释 Lagrange 权重 $e^d$ 的含义，以及为什么 $d$ 要由水平条件反解；
5. 写出最优条件错误函数 (8.5) 与 $\nu,\nu'$ 的定义 (8.6)/(8.7)；
6. 说明技术条件 $\Phi(-2)\le\mathrm{cp}\le\Phi(2)$ 为什么保证 $\nu'$ 可逆；
7. 复述 (8.8) 的指示函数论证，说明「逐点取阈值」为什么给出最优解；
8. 写出固定备择下的密度 (8.9)，并解释 $l(p_1)$ 在最优解中的作用；
9. 复述表 8.1 的正态、指数、均匀先验混合密度，并说明其推导思路；
10. 判断 $A_{\mathrm{opt}}$ 何时非增；说明正态先验可能破坏单调性以及截断修正 $\tilde l$；
11. 由极大似然推导 (8.10)/(8.11)，并说明 ML 进路为什么「无需先验」；
12. 复算本章设计常数：$n_f=336.24\approx340$、$n_1=170$、$\vartheta_1=2.305$、$\alpha_1=0.000151$、总功效 $0.900$；
13. 读懂图 8.1 的左右两图，并复算 ML、固定备择、反正态的最大样本量倍数 $1.066/1.63/1.56$；
14. 解释表 8.2 中「对 $\vartheta=0$ 最优」与「对 $\vartheta=\vartheta_1$ 最优」的两条极端曲线，以及先验设计的稳健性；
15. 写出样本量上下限对应的 $C_{\min},C_{\max}$，复算 $0.02396$ 与 $0.3638$，并解释 (8.12) 的截断；
16. 说明数据依赖的 $\theta_a(p_1)$、$\mathrm{cp}(p_1)$ 与 adoptr 变分进路各自解决什么问题。

## 先修检查

本章把第 6 章的条件错误函数、第 7 章的 CP 公式、数理统计的 Lagrange 乘子与混合分布放在一起。下面几项不熟，读 8.1 会吃力。

| 概念 | 在哪讲过 | 一句话回顾 |
|---|---|---|
| 条件错误函数 $A(p_1)$ | 第 6 章 6.3 节 | 第二阶段当 $p_2\le A(p_1)$ 时拒绝；要求非增 |
| 水平条件 | 第 6 章 (6.9) | $\alpha_1+\int_{\alpha_1}^{\alpha_0}A(p_1)\,dp_1=\alpha$ |
| CP 反解信息量 | 第 7 章 (7.4) | $\mathcal I_2=(\Phi^{-1}(\mathrm{cp})+\Phi^{-1}(1-A))^2/\theta_a^2$ |
| 非中心参数 | 第 7 章 | $\vartheta=\sqrt{\mathcal I_1}\theta$；$\hat\theta_1\sqrt{\mathcal I_1}\sim N(\vartheta,1)$ |
| Lagrange 乘子 | 数理统计/最优化 | 约束优化可写成「目标 + 权重 × 约束」的无约束优化 |
| 变分法/逐点优化 | 最优化 | 若积分核可逐点选择，整体最优由每个点的最优拼接而成 |
| 混合分布 | 数理统计 | $l(p)=\int l_\vartheta(p)g(\vartheta)\,d\vartheta$ |
| 正态-正态共轭 | 贝叶斯基础 | 正态先验 + 正态似然 → 正态后验；配方后可积出边际 |
| 极大似然 | 数理统计 | 在参数空间内最大化似然；约束 $\vartheta\ge0$ 时取 $\hat\vartheta^+$ |
| 单调函数与反函数 | 微积分 | 严格单调才有反函数；$\nu''>0$ 保证 $\nu'$ 严格增 |
| 数值求根 | 数值分析 | 二分法在单调函数上稳定；解在 $(0,\mathrm{cp})$ 内 |
| 期望样本量 | 第 1、2 章 | 对继续域积分 $n_2(p_1)$ 乘密度；不是简单平均 |

**建议**：先确认三件事：(i) CP 目标越高，所需 $\mathcal I_2$ 越大；(ii) $A$ 越大，第二阶段越容易拒绝，所需 $\mathcal I_2$ 越小；(iii) 水平条件只约束 $A$ 的**积分**，不约束每一点，因此同一水平下有无数条曲线，优化才有意义。

## 8.0　从「方便」到「最优」

第 6 章的组合检验有一个实用优点：只要第二阶段统计量在给定期中数据后条件均匀，水平就受控。这个性质与 $A(p_1)$ 的具体形状无关。于是可以选择 Fisher 的 $c/p_1$、反正态的 (6.11)、圆形的 (6.10)，甚至一条手画的曲线。

方便不等于有效。原书在第 8 章开头指出：反正态组合之所以流行，是因为在**样本量不调整**时，适当选权重后它与成组序贯设计的统计量完全相同，因而继承成组序贯的最优性；但一旦根据期中数据改了样本量，这种等价就断了，组合函数的选择是否有效并不清楚。

为了回答效率问题，文献发展出多条路线：

- **Brannath & Bauer (2004)**：在给定 $\alpha_1,\alpha_0$、目标 CP 与目标效应的条件下，推导最优条件错误函数的**闭式解**；早期边界视为给定，若还要优化边界，需要外层数值循环。
- **Liu et al. (2012)、Cui & Zhang (2019)**：针对特定目标或约束的构造。
- **Pilz et al. (2019, 2021, 2022a,b)、Pilz & Kieser (2024)**：变分/数值优化，同时处理边界、第二阶段边界与样本量；R 包 `adoptr` 实现了这一路线。
- **Herrmann et al. (2020, 2022)**：其他效率比较与构造。

本章只详细展开 Brannath–Bauer，因为它是唯一给出闭式结构、可以手算并看清「最优曲线长什么样」的方法。其余方法在 8.4 简要介绍。

> **关键定位**：这里说的「最优」是**条件最优**：固定 $\alpha_1,\alpha_0,\mathrm{cp},\theta_a$ 与密度 $l$，在满足水平条件的曲线中最小化期望 $\mathcal I_2$。它不是「所有自适应设计中的最优」，也不是「对所有真实效应都最优」。

## 8.1　在条件效能约束下优化

### 8.1.1　问题的提出与闭式解

沿用第 7 章的设定：第二阶段统计量 $Z_2\sim N(\theta\sqrt{\mathcal I_2},1)$，给定期中 $p_1$ 后拒绝当且仅当 $p_2\le A(p_1)$。若希望在目标效应 $\theta_a$ 处达到条件效能 $\mathrm{cp}$，由第 7 章 (7.4) 反解 $\mathcal I_2$：

\[
\mathrm{CP}_{\theta_a}
=1-\Phi\Big(\Phi^{-1}\big(1-A(p_1)\big)-\theta_a\sqrt{\mathcal I_2}\Big)
=\mathrm{cp}.
\]

移项得 $\Phi^{-1}(1-A)-\theta_a\sqrt{\mathcal I_2}=\Phi^{-1}(1-\mathrm{cp})=-\Phi^{-1}(\mathrm{cp})$，于是

\[
\boxed{
\mathcal I_2\big(A(p_1)\big)
=\frac{\big(\Phi^{-1}(\mathrm{cp})+\Phi^{-1}(1-A(p_1))\big)^2}{\theta_a^2}
}
\tag{8.1}
\]

这是本章的出发点。它说明：**给定目标 CP 与目标效应，第二阶段需要多少信息，完全由 $A(p_1)$ 决定**；$A$ 越大，$\Phi^{-1}(1-A)$ 越小，所需 $\mathcal I_2$ 越小。

现在把 $A(\cdot)$ 当作待选函数。自然的目标是最小化继续域内的期望第二阶段信息量：

\[
\mathcal L_1(A)
:=E\Big(\mathcal I_2\big(A(p_1)\big)\mathbf 1_{\{\alpha_1<p_1<\alpha_0\}}\Big).
\tag{8.2}
\]

若 $p_1$ 的密度为 $l(p_1)$，则 $\mathcal L_1(A)=\int_{\alpha_1}^{\alpha_0}\mathcal I_2(A(p_1))l(p_1)\,dp_1$。这个 $l$ 是「我们希望在其下省样本」的参数分布：可以是一个固定备择，也可以是先验混合。

约束有两条。第一，条件 I 类错误不应超过条件效能，故要求

\[
0\le A(p_1)\le \mathrm{cp}
\qquad(\alpha_1<p_1<\alpha_0).
\]

第二，整体水平必须恰好用完 $\alpha$，即第 6 章的水平条件：

\[
\mathcal L_0(A):=\alpha_1+\int_{\alpha_1}^{\alpha_0}A(p_1)\,dp_1=\alpha.
\tag{8.3}
\]

因为 $A\le\mathrm{cp}$，左边最大为 $\alpha_1+\mathrm{cp}(\alpha_0-\alpha_1)$。要能「用完」$\alpha$，必须

\[
\alpha_1+\mathrm{cp}\,(\alpha_0-\alpha_1)>\alpha.
\tag{8.4}
\]

这就是可行性条件。若它不成立，再聪明的 $A$ 也无法在 $A\le\mathrm{cp}$ 的前提下达到水平 $\alpha$；此时只能降低 $\mathrm{cp}$、调整 $\alpha_0$ 或放弃「CP 处处达到目标」的要求。

用 Lagrange 乘子把两个损失合成一个：

\[
\mathcal L_d(A)=\mathcal L_1(A)+e^d\,\mathcal L_0(A),
\qquad d\in\mathbb R.
\tag{8.5a}
\]

权重取指数形式 $e^d>0$，一是保证权重为正，二是让 $d$ 可以取任意实数、数值求解稳定。它的含义是「一次 I 类错误相对于多招募一名患者的成本」；$d$ 越大，水平约束越受重视。

对固定的 $d$ 最小化 $\mathcal L_d(A)$，得到 $A_{d,\mathrm{opt}}$；再选 $d$ 使 $\mathcal L_0(A_{d,\mathrm{opt}})=\alpha$。这一步之所以可行，是因为在水平约束下最小化 $\mathcal L_1$ 与最小化 $\mathcal L_1+e^d\mathcal L_0$ 等价：$\mathcal L_0$ 被钉在常数 $\alpha$ 上。

原书给出的解是

\[
\boxed{
A_{d,\mathrm{opt}}(p_1)
=\psi\Big(-e^d\theta_a^2\big/l(p_1)\Big)
}
\tag{8.5}
\]

其中 $\psi$ 是 $\nu'$ 的反函数，

\[
\nu'(u)=-2\,\frac{\Phi^{-1}(1-u)+\Phi^{-1}(\mathrm{cp})}
{\phi\big(\Phi^{-1}(1-u)\big)},
\tag{8.6}
\]

而 $\nu$ 是 (8.1) 分子中的函数：

\[
\nu(u)=\big(\Phi^{-1}(1-u)+\Phi^{-1}(\mathrm{cp})\big)^2.
\tag{8.7}
\]

技术条件

\[
\Phi(-2)\le \mathrm{cp}\le \Phi(2)=0.977
\]

保证 $\nu'(u)$ 在 $0<u<1$ 上严格递增，从而 $\psi$ 存在且递增。原书注明：不满足这个条件时解仍可定义，但形式更复杂，需用 Brannath et al. (2024) 的修正。

$\psi$ 没有初等闭式，但可以用二分法在 $(0,\mathrm{cp})$ 内求根。原书把这种「由已知特殊函数与数值求根表达的公式」仍称为解析表达式——指数、对数、正态分位数本身也需要数值实现。

> **直觉**：$A_{\mathrm{opt}}$ 随 $l(p_1)$ 增大而增大。$l(p_1)$ 大，说明这个 $p_1$ 在目标参数下更常见，值得「放宽」第二阶段的拒绝门槛以省样本；$l(p_1)$ 小，说明这个 $p_1$ 更像是噪声，应该收紧门槛、要求更多证据。

### 8.1.2　为什么是这条曲线（可跳过）

这一小节是技术验证。若只关心怎么用，可以跳到 8.1.3；但读一遍能理解「逐点阈值」的思想，对 8.3 的截断也有帮助。

**第一步：$\nu'$ 严格递增。** 对 (8.6) 再求导，得

\[
\nu''(u)
=2\,\frac{1+\big(\Phi^{-1}(1-u)+\Phi^{-1}(\mathrm{cp})\big)\Phi^{-1}(1-u)}
{\big(\phi(\Phi^{-1}(1-u))\big)^2}.
\]

分子可配方为

\[
1+\Big(\Phi^{-1}(1-u)+\frac{\Phi^{-1}(\mathrm{cp})}{2}\Big)^2
-\frac{(\Phi^{-1}(\mathrm{cp}))^2}{4}.
\]

若 $|\Phi^{-1}(\mathrm{cp})|\le2$，最后一项不超过 1，分子严格为正。因此 $\nu''>0$，$\nu'$ 严格递增；又 $\nu'(u)\to-\infty$（$u\to0$）且 $\nu'(\mathrm{cp})=0$，所以 $\nu'$ 的值域是 $(-\infty,0)$，反函数 $\psi:(-\infty,0)\to(0,\mathrm{cp})$ 存在且递增。

**第二步：把最小化改写成最大化。** 记 $Q(p_1)=l(p_1)/\theta_a^2$。由 $\nu(\mathrm{cp})=0$ 与微积分基本定理，

\[
-\nu(A)=\nu(\mathrm{cp})-\nu(A)=\int_A^{\mathrm{cp}}\nu'(u)\,du.
\]

于是

\[
\mathcal F_1(A):=-\mathcal L_1(A)
=\int_{\alpha_1}^{\alpha_0}\int_{A(p_1)}^{\mathrm{cp}}
\nu'(u)\,Q(p_1)\,du\,dp_1.
\]

水平条件 (8.3) 也可写成

\[
\mathcal F_0(A)
:=\int_{\alpha_1}^{\alpha_0}\int_{A(p_1)}^{\mathrm{cp}}du\,dp_1
=\mathrm{cp}(\alpha_0-\alpha_1)-(\alpha-\alpha_1)
=:a.
\]

因此最大化 $\mathcal G_d(A)=\mathcal F_1(A)+e^d\mathcal F_0(A)$ 等价于最小化 $\mathcal L_d(A)$。

**第三步：逐点选指示函数。** 把两个积分合并：

\[
\begin{aligned}
\mathcal G_d(A)
&=\int_{\alpha_1}^{\alpha_0}\int_{A(p_1)}^{\mathrm{cp}}
\big(\nu'(u)Q(p_1)+e^d\big)\,du\,dp_1\\
&=\int_{\alpha_1}^{\alpha_0}\int_0^{\mathrm{cp}}
\mathbf 1_{\{u>A(p_1)\}}
\big(\nu'(u)Q(p_1)+e^d\big)\,du\,dp_1.
\end{aligned}
\tag{8.8}
\]

对每个固定的 $(p_1,u)$，被积函数是常数，我们只能决定指示函数取 0 还是 1。若 $\nu'(u)Q(p_1)+e^d<0$，取 1 会减少积分，故应取 0；若它为正，取 1 会增加积分，故应取 1。于是最优规则是

\[
u>A_{\mathrm{opt}}(p_1)
\iff \nu'(u)Q(p_1)+e^d>0
\iff u>\psi\big(-e^d/Q(p_1)\big).
\]

因为 $\nu'$ 严格递增，最后一个等价号成立。把 $Q=l/\theta_a^2$ 代回，即得 (8.5)。

**第四步：加上下界。** 若要求 $C_{\min}(p_1)\le A(p_1)\le C_{\max}(p_1)$，只需把 (8.8) 的内层积分上下限从 $0,\mathrm{cp}$ 换成 $C_{\min}(p_1),C_{\max}(p_1)$。逐点解变成「先算无约束阈值，再截断」：

\[
A^C_{d',\mathrm{opt}}(p_1)
=\max\Big\{C_{\min}(p_1),\ \min\big\{C_{\max}(p_1),\ \psi(-e^{d'}\theta_a^2/l(p_1))\big\}\Big\}.
\tag{8.12}
\]

$d'$ 通常不同于无约束的 $d$，因为截断改变了水平泛函，需要重新校准。

### 8.1.3　选哪个 $l(p_1)$：固定备择与先验混合

(8.5) 里的 $l$ 不是随便一个密度。它是「我们希望在哪个参数下省样本」的权重。原书讨论三类选择。

**(a) 固定备择。** 若第一阶段 $p$ 值形如 $p_1=1-\Phi(\hat\theta_1\sqrt{\mathcal I_1})$，且希望在真实参数 $\theta$ 处最小化期望 $\mathcal I_2$，则按 Hung et al. (1997)，

\[
l(p_1)=l_\vartheta(p_1)
=\frac{\phi\big(\Phi^{-1}(1-p_1)-\vartheta\big)}
{\phi\big(\Phi^{-1}(1-p_1)\big)}
=\exp\Big\{\Phi^{-1}(1-p_1)\,\vartheta-\frac{\vartheta^2}{2}\Big\},
\tag{8.9}
\]

其中 $\vartheta=\sqrt{\mathcal I_1}\,\theta$ 是第一阶段非中心参数。这个密度在 $p_1$ 小的时候大：真实效应越强，小 $p_1$ 越常见。

固定备择的缺点是**脆弱**：若真实 $\theta$ 偏离设定值，最优设计可能比「通用」设计更差。8.2 的表 8.2 会看到，对 $\vartheta=0$ 最优的曲线在 $\vartheta=\vartheta_1$ 时期望样本量高达固定设计的 $0.729$，而对 $\vartheta=\vartheta_1$ 最优的曲线在 $\vartheta=0$ 时也高达 $0.570$。

**(b) 先验混合。** 更稳健的做法是把 $\theta$ 视为随机变量，给一个先验 $g(\vartheta)$，令

\[
l(p_1)=\int l_\vartheta(p_1)\,g(\vartheta)\,d\vartheta.
\]

表 8.1 给出三种先验下的解析混合密度。

| 先验 | 先验密度 $g(\vartheta)$ | 混合密度 $l(p_1)$ |
|---|---|---|
| 正态 $N(\vartheta_0,\sigma_0^2)$ | $\frac{1}{\sqrt{2\pi}\sigma_0}e^{-(\vartheta-\vartheta_0)^2/(2\sigma_0^2)}$ | $\frac{1}{\sqrt{1+\sigma_0^2}}\exp\left[-\frac{(\vartheta_0/\sigma_0)^2}{2}+\frac{(\sigma_0\Phi^{-1}(1-p_1)+\vartheta_0/\sigma_0)^2}{2(1+\sigma_0^2)}\right]$ |
| 指数，均值 $1/\lambda_0$ | $\lambda_0e^{-\lambda_0\vartheta}$，$\vartheta\ge0$ | $\sqrt{2\pi}\,\lambda_0\,e^{(\Phi^{-1}(1-p_1)-\lambda_0)^2/2}\,\Phi\big(\Phi^{-1}(1-p_1)-\lambda_0\big)$ |
| 均匀 $[0,\vartheta_{\max}]$ | $1/\vartheta_{\max}$ | $\frac{\sqrt{2\pi}}{\vartheta_{\max}}e^{\Phi^{-1}(1-p_1)^2/2}\Big(\Phi\big(\Phi^{-1}(p_1)+\vartheta_{\max}\big)-p_1\Big)$ |

**正态先验的推导思路**：把 $l_\vartheta(p_1)$ 与正态先验相乘，指数里是 $\vartheta$ 的二次型；对 $\vartheta$ 配方、把二次项凑成方差为 $\sigma_0^2/(1+\sigma_0^2)$ 的正态核，积分得 1，剩下就是表中的表达式。指数先验与均匀先验同理：前者把积分区间截到 $[0,\infty)$，用 $\Phi$ 表示；后者在 $[0,\vartheta_{\max}]$ 上积分，也化成 $\Phi$ 的差。

原书给出三个先验的参数化建议（8.2 的例子）：

- 正态：$\vartheta_0=\vartheta_1$，$\sigma_0=1.40$，使 $P(\vartheta<0)=0.05$；
- 指数：$\lambda_0=1/\vartheta_1$，均值等于 $\vartheta_1$；
- 均匀：$\vartheta_{\max}=2\vartheta_1$，均值等于 $\vartheta_1$。

**(c) 单调性。** 第 6 章要求 $A(p_1)$ 非增：$p_1$ 越大（证据越弱），第二阶段的拒绝门槛不应更宽松。若 $\theta_a$ 是常数、$l(p_1)$ 非增，且 $\mathrm{cp}$ 满足技术条件，则 (8.5) 给出的 $A_{\mathrm{opt}}$ 非增。

- 固定备择 (8.9) 在 $\vartheta\ge0$ 时非增；
- 指数与均匀先验的支撑非负，混合密度也非增；
- **正态先验不一定**。对表 8.1 的正态密度求导可知，$l(p_1)$ 在 $p_1<\Phi(\vartheta_0/\sigma_0^2)$ 时下降，在 $p_1>\Phi(\vartheta_0/\sigma_0^2)$ 时上升。若 $\alpha_0\le\Phi(\vartheta_0/\sigma_0^2)$，继续域完全落在下降段，没有问题；若 $\alpha_0$ 更大，右端会出现上升段，直接代入 (8.5) 可能得到非单调的 $A$。

出现这种情况时，Brannath et al. (2024) 建议把 $l$ 换成非增的截断版本：

\[
\tilde l(p_1)=
\begin{cases}
\max\{q_0,l(p_1)\}, & p_1\le\Phi(\vartheta_0/\sigma_0^2),\\
q_0, & p_1>\Phi(\vartheta_0/\sigma_0^2),
\end{cases}
\]

其中常数 $q_0$ 由

\[
\int_{\alpha_1}^{\alpha_0}\tilde l(p_1)\,dp_1
=\int_{\alpha_1}^{\alpha_0}l(p_1)\,dp_1
\]

确定。直观上，右端上升的部分被「压平」到 $q_0$，从而恢复非增；$q_0$ 保证总质量不变，水平条件仍可满足。

> **检查例子**：$\vartheta_0=2.305$、$\sigma_0=1.40$ 时，$\vartheta_0/\sigma_0^2=2.305/1.96=1.176$，$\Phi(1.176)=0.880$。继续域上界 $\alpha_0=0.50<0.880$，所以正态先验在本例中不会破坏单调性。8.2 的图 8.1 可以直接使用未截断的 $l$。

### 8.1.4　极大似然进路

不想选先验时，可以用**逐点最大似然**。对每个 $p_1$，在 $\vartheta\ge0$ 上最大化 $l_\vartheta(p_1)$：

\[
\begin{aligned}
l_{\mathrm{ML}}(p_1)
&=\max_{\vartheta\ge0}\exp\Big\{\Phi^{-1}(1-p_1)\vartheta-\frac{\vartheta^2}{2}\Big\}\\
&=e^{\Phi^{-1}(1-p_1)^2/2}
\max_{\vartheta\ge0}e^{-(\Phi^{-1}(1-p_1)-\vartheta)^2/2}\\
&=e^{\max\{0,\Phi^{-1}(1-p_1)\}^2/2}.
\end{aligned}
\tag{8.10}
\]

这等价于把 (8.9) 中的 $\vartheta$ 换成约束 MLE $\hat\vartheta_1^+=\max\{0,\hat\vartheta_1\}$。当 $p_1<0.5$ 时 $\Phi^{-1}(1-p_1)>0$，$l_{\mathrm{ML}}=e^{z_1^2/2}$；当 $p_1\ge0.5$ 时取 1。

把 (8.10) 代入 (8.5)，并重新选 $d$ 以满足水平条件，得

\[
A_{\mathrm{ML}}(p_1)
=\psi\Big(-e^d\theta_a^2\big/l_{\mathrm{ML}}(p_1)\Big).
\tag{8.11}
\]

原书给出两层解释：

1. **逐点最大化**。对每个 $\vartheta$，$A_\vartheta(p_1)=\psi(-e^d\theta_a^2/l_\vartheta(p_1))$ 是一个候选最优曲线。取 $l_{\mathrm{ML}}=\max_\vartheta l_\vartheta$ 等价于取这些曲线的逐点最大值；再由 $d$ 统一校准水平。
2. **数据依赖的损失**。若把样本量损失与 I 类错误损失都写成真实 $\vartheta$ 的函数，并用期中无约束 MLE $\hat\vartheta_1$ 代替未知 $\vartheta$，则 Brannath et al. (2024) 证明该数据依赖最小化问题的解正是 (8.11)。I 类错误只对 $\vartheta\le0$ 有意义，所以错误损失里用 $\vartheta^-=\min\{\vartheta,0\}$。

ML 进路的优点是**通用**：只需要目标 CP、整体水平、$\alpha_1,\alpha_0$，不需要先验或对真实效应的猜测。它的缺点是「逐点取最大」比较激进：在中等 $p_1$ 处给出较大的 $A$，因而需要较少的 $n_2$；换来的代价是在 $p_1$ 很大时仍可能要求不小的样本量（图 8.1 右端）。

> **与 Fisher/反正态的对比**：Fisher 与反正态的 $A$ 由组合函数决定，形状固定；最优 $A$ 由 $l$ 与 Lagrange 权重决定，形状可变。ML 是把「最优形状」中的 $l$ 换成数据驱动的最大似然，因此它既不是固定组合函数，也不是某个先验下的最优，而是一条「逐点最乐观」的曲线。

## 8.2　数值例与比较

原书用以下两阶段平行组设计说明上面的理论。

**设计设定**：

- 终点正态，共同方差 $\sigma^2=1$；处理效应 $\theta=\mu_1-\mu_2$；检验 $H_0:\theta\le0$ 对 $H_1:\theta>0$（单侧）。
- 目标效应 $\theta_1=0.25$；整体与条件效能都取 $90\%$；单侧 $\alpha=0.025$。
- 固定样本设计每组需要

\[
n_f=\frac{2(z_{0.975}+z_{0.90})^2}{\theta_1^2}
=\frac{2(1.95996+1.28155)^2}{0.0625}
=336.24.
\]

原书取 $340$（向上取整到十位），本讲在复算中同时给出精确值与书中近似值。

- 期中分析在试验中点，$n_1=170$ 每组；第一阶段信息量 $\mathcal I_1=n_1/(2\sigma^2)=85$；非中心参数

\[
\vartheta_1=\sqrt{\mathcal I_1}\,\theta_1=\sqrt{85}\times0.25=2.3049.
\]

- 无效界 $\alpha_0=0.50$（约束性），早期拒绝界 $\alpha_1=0.000151$，选得使「继续域内 CP 处处等于 $\mathrm{cp}=0.90$」时整体功效恰为 $90\%$：

\[
1-\Phi\big(\Phi^{-1}(1-\alpha_1)-\vartheta_1\big)
+\mathrm{cp}\Big\{\Phi\big(\Phi^{-1}(1-\alpha_1)-\vartheta_1\big)
-\Phi\big(\Phi^{-1}(1-\alpha_0)-\vartheta_1\big)\Big\}
=0.90.
\]

代入 $\alpha_1=0.000151$、$\alpha_0=0.50$、$\vartheta_1=2.3049$ 得 $0.900004$，与目标一致。

- 四个待比较的密度：固定备择 $\vartheta=\vartheta_1$；正态先验 $N(2.305,1.40^2)$；指数先验均值 $1/\lambda_0=\vartheta_1$；均匀先验 $[0,2\vartheta_1]$。另外比较 ML 与**无权反正态组合**（$w_1=w_2=1/\sqrt2$）。

### 8.2.1　图 8.1：条件错误函数与第二阶段样本量

图 8.1 左图是 $A(p_1)$，右图是由 (8.1) 反算的 $n_2$（以固定设计 $n_f$ 的倍数表示）。复算的关键数值如下表（$A$ 取 $p_1=0.01/0.10/0.25/0.50$；样本量倍数取 $p_1=0.10/0.30/0.50$）。

| 方法 | $A(0.01)$ | $A(0.10)$ | $A(0.25)$ | $A(0.50)$ | $n_2/n_f$ at $0.10$ | at $0.30$ | at $0.50$ |
|---|---:|---:|---:|---:|---:|---:|---:|
| 固定备择 $\vartheta_1$ | 0.5657 | 0.0448 | 0.0106 | 0.0022 | 0.844 | 1.314 | 1.626 |
| 正态先验 | 0.4192 | 0.0474 | 0.0194 | 0.0097 | 0.829 | 1.114 | 1.247 |
| 指数先验 | 0.2880 | 0.0520 | 0.0271 | 0.0159 | 0.805 | 1.014 | 1.118 |
| 均匀先验 | 0.3853 | 0.0481 | 0.0216 | 0.0113 | 0.826 | 1.082 | 1.208 |
| ML | 0.3326 | 0.0455 | 0.0246 | 0.0195 | 0.840 | 1.028 | 1.065 |
| 反正态 | 0.3308 | 0.0691 | 0.0126 | 0.0029 | 0.727 | 1.180 | 1.558 |

样本量倍数按**精确** $n_f=336.24$ 归一。原书图上写「340 的倍数」，但复算显示：若按 340 归一，ML 在 $p_1=0.5$ 处为 $1.054$，与书中 $1.066$ 不符；按 336.24 归一得 $1.065$，四舍五入即 $1.066$。可见书中的倍数实际以精确固定样本量为分母，正文的 340 是叙述上的近似。

**读图要点**：

1. **ML 在中等至大 $p_1$ 处最大**。$p_1=0.50$ 时 $A_{\mathrm{ML}}=0.0195$，远大于固定备择的 $0.0022$，所以 ML 的最大 $n_2$ 最小：$1.066\times n_f\approx358$ 每组（书中写 $363$，用 $340$ 乘得）。
2. **固定备择在小 $p_1$ 处最大**。$p_1=0.01$ 时 $A=0.5657$，接近 $\mathrm{cp}=0.9$ 但还不是最大；在 $p_1\approx\alpha_1$ 处可接近 $\mathrm{cp}$。它在 $p_1$ 大时迅速降到 0，导致 $n_2$ 在右端最大：$1.63\times340\approx554$ 每组。
3. **反正态在右端也很大**，$1.56\times340\approx530$；在左端 $p_1=0.10$ 却给出最大的 $A=0.0691$，因此 $n_2$ 倍数最小（$0.727$）。这正是第 7 章「相同期中数据下两种设计继续价值不同」的另一种表现。
4. **先验设计位于两端之间**。指数先验在 $p_1=0.10$ 处 $A=0.0520$，比 ML 的 $0.0455$ 大，所以 $n_2$ 更小（$0.805$）；但在 $p_1=0.50$ 处 $A=0.0159<0.0195$，$n_2$ 更大（$1.118$ vs $1.065$）。
5. **对 $\vartheta=0$ 最优的曲线不在图中**。它给出常数 $A=0.0497$，对应 $n_2\approx0.82\times340=279$ 每组，与 $p_1$ 无关。这是「只关心零假设下省样本」的极端选择。

### 8.2.2　表 8.2：期望第二阶段样本量

图 8.1 是「给定 $p_1$」的横截面；表 8.2 是对 $p_1$ 取期望，分别假设真实 $\vartheta=0$、$\vartheta_1/2=1.1525$、$\vartheta_1=2.305$。表中数值是期望第二阶段样本量相对于固定设计 $n_f$ 的倍数。注意表 8.2 用的是 $\alpha_1=0.000158$（与图 8.1 的 $0.000151$ 略有不同），这是原书自己的设定差异。

| 真实 $\vartheta$ | 反正态 | ML | 对 $\vartheta=0$ 最优 | 对 $\vartheta=\vartheta_1$ 最优 | 正态先验 | 指数先验 | 均匀先验 |
|---|---:|---:|---:|---:|---:|---:|---:|
| 0 | 0.519 | 0.464 | **0.408** | 0.570 | 0.495 | 0.460 | 0.484 |
| 1.1525 | 0.645 | 0.633 | 0.709 | 0.690 | 0.642 | **0.626** | 0.637 |
| 2.305 | 0.364 | 0.361 | 0.728 | **0.330** | 0.341 | 0.367 | 0.347 |

复算值与书表的最大差异不超过 $0.002$（原因见「原书问题记录」中的归一化说明）。

**三条规律**：

1. **「对谁最优」是有代价的**。对 $\vartheta=0$ 最优的曲线在真实 $\vartheta=0$ 时最好（$0.408$），在真实 $\vartheta=\vartheta_1$ 时最差（$0.728$）；对 $\vartheta=\vartheta_1$ 最优的曲线则相反（$0.330$ vs $0.570$）。这不是设计缺陷，而是「优化目标选错」的必然结果。
2. **先验设计更稳健**。正态、指数、均匀先验在三行的取值都在 $0.34$–$0.64$ 之间，没有极端值；三者彼此只差 $0.01$–$0.02$。若对真实效应没有把握，先验混合比固定备择更安全。
3. **ML 始终低于反正态**。本例中 ML 在三行的期望样本量都略低于反正态（$0.464<0.519$、$0.633<0.645$、$0.361<0.364$），而且最大样本量也最小。原书因此认为 ML 是「没有先验信息时」的合理默认。

**为什么对 $\vartheta=0$ 最优的曲线在零假设下期望样本量反而最低？** 因为它的 $A$ 是常数 $0.0497$，所以只要继续，$n_2$ 就是固定的 $0.82n_f$；期望样本量等于 $0.82n_f$ 乘以继续概率。零假设下 $p_1$ 均匀，继续概率约 $\alpha_0-\alpha_1\approx0.5$，期望约 $0.41n_f$。真实效应增大时，继续概率升到 $0.85$ 以上，期望就接近 $0.70$–$0.73n_f$。这说明「零假设下省样本」与「备择下省样本」可以是相反的目标。

## 8.3　带最大/最小第二阶段信息量的约束

实际试验往往不能允许 $n_2$ 无限大或无限小：预算、中心容量、伦理与运营都给出上下限。设

\[
\mathcal I_{2,\min}\le \mathcal I_2
=\frac{\big(\Phi^{-1}(1-A_{\mathrm{opt}}(p_1))+\Phi^{-1}(\mathrm{cp})\big)^2}{\theta_a^2}
\le \mathcal I_{2,\max}.
\]

由 (8.1)，$\mathcal I_2$ 关于 $A$ 单调递减，所以上下限等价于 $A$ 的上下限：

\[
C_{\min}\le A_{\mathrm{opt}}(p_1)\le C_{\max},
\]

其中

\[
C_{\min}
=\Phi\Big(\Phi^{-1}(\mathrm{cp})-\theta_a\sqrt{\mathcal I_{2,\max}}\Big),
\qquad
C_{\max}
=\Phi\Big(\Phi^{-1}(\mathrm{cp})-\theta_a\sqrt{\mathcal I_{2,\min}}\Big).
\]

**记忆方向**：样本量上限 $\mathcal I_{2,\max}$ 对应 $A$ 的**下限** $C_{\min}$（$A$ 不能再小，否则所需样本超过上限）；样本量下限对应 $A$ 的**上限** $C_{\max}$。两者不能颠倒。

在约束 $C_{\min}\le A\le C_{\max}$ 下，最优解是 (8.12) 的截断形式：

\[
A^C_{d',\mathrm{opt}}(p_1)
=\max\Big\{C_{\min},\ \min\big\{C_{\max},\ \psi(-e^{d'}\theta_a^2/l(p_1))\big\}\Big\}.
\]

$d'$ 要重新数值求解，使水平条件 (8.3) 成立。截断会改变 $A$ 的积分，因此 $d'$ 通常不同于无约束的 $d$。

**原书的例子**：继续 8.2 的设计，假设第二阶段样本量至少为原计划第二阶段的 $50\%$、至多为 $200\%$。原计划第二阶段每组 $170$，信息量 $\mathcal I_{2,\mathrm{plan}}=170/2=85$。于是

\[
C_{\min}=\Phi\Big(\Phi^{-1}(0.90)-0.25\sqrt{2\times85}\Big)
=\Phi(1.2816-3.2596)=0.02396,
\]

\[
C_{\max}=\Phi\Big(\Phi^{-1}(0.90)-0.25\sqrt{0.5\times85}\Big)
=\Phi(1.2816-1.630)=0.3638.
\]

- $C_{\max}=0.3638$ 很大：在 $p_1$ 很小时，无约束最优 $A$ 可能超过它，截断后 $n_2$ 降到最小值 $85$ 每组（固定设计的 $25\%$）。
- $C_{\min}=0.0240$ 接近 $\alpha=0.025$：在 $p_1$ 接近 $\alpha_0$ 时，无约束最优 $A$ 可能低于它，截断后 $n_2$ 升到最大值 $340$ 每组（固定设计的 $100\%$）。

复算得到（用本讲的 $d$ 归一化）：指数先验 $d'=6.9419$，均匀先验 $d'=6.9018$，ML $d'=7.6124$；三者的 $A(\alpha_0)$ 都被截到 $0.02396$。原书报告 ML 的 $d$ 从 $4.951$ 变为 $4.845$、最小值从 $0.0195$ 变为 $0.02435$；数值不同是因为 $d$ 的归一化不同，但「$d$ 改变、最小值被抬高到 $C_{\min}$ 附近」的结论一致。

> **注意**：截断后 $A$ 不再等于无约束最优，但 (8.1) 仍成立——因为 $C_{\min},C_{\max}$ 正是由 $\mathcal I_2$ 的上下限反算的。所以 CP 仍为 $\mathrm{cp}$，只是样本量被限制在允许区间内。代价是水平条件需要重新校准 $d'$，且期望样本量可能略高于无约束最优。

**图 8.2** 展示约束后的 $A$ 与 $n_2$。原书指出：

- 对小的 $p_1$，ML 的 $n_2$ 略小于指数先验（ML 的 $A$ 被 $C_{\max}$ 截断得更早或更高）；
- 对 $p_1$ 约在 $0.05$ 到 $0.30$ 之间，指数先验达到更小的 $n_2$（它的 $A$ 更大）；
- 若「省样本」是首要目标，指数先验可能是更好的选择；若要求「无需先验、通用」，ML 仍是合理默认。

## 8.4　扩展与替代优化路线

### 8.4.1　数据依赖的目标效应

本章前面假设 $\theta_a$ 是一个与数据无关的固定值。实际试验更常见的是

\[
\theta_a(p_1)=\max\{\theta_{a,\min},\hat\theta_1\},
\]

其中 $\hat\theta_1$ 是期中估计，$\theta_{a,\min}$ 是预设的下限。这样，期中看到的效应越大，后续 CP 与样本量计算用的目标效应也越大。

理论可以推广，但有一个新问题：$Q(p_1)=l(p_1)/\theta_a(p_1)$ 可能不再单调，于是 (8.5) 给出的 $A$ 可能不再非增。原书引用 Brannath et al. (2024)：此时应把 $Q$ 换成它的非增修正（在上升区间取合适的常数），再用 (8.5)。这与 8.1.3 末尾对正态先验的截断是同一类操作。

### 8.4.2　数据依赖的条件效能目标

另一常见做法是让目标 CP 随 $p_1$ 变化：

\[
\mathrm{cp}=\mathrm{cp}(p_1).
\]

典型形状是「$p_1$ 小时要求更高的 CP，$p_1$ 大时要求更低的 CP」：小 $p_1$ 是支持 $H_1$ 的强证据，值得继续投入；大 $p_1$ 让人怀疑 $H_1$，即使继续也不必追求 90%。原书指出，只要 $\mathrm{cp}(p_1)$ 非增、且常数 $\mathrm{cp}$ 下的最优 $A$ 非增，推广后的 $A$ 仍非增。Kunzmann et al. (2022) 对「常数 CP 是否合适」有专门讨论。

### 8.4.3　adoptr 与变分进路

Brannath–Bauer 的理论把 $\alpha_1,\alpha_0$ 当作给定，只优化 $A$。若要把早期边界、第二阶段边界与样本量一起优化，需要更一般的数值方法。Pilz et al. (2019, 2021, 2022a,b) 与 Pilz & Kieser (2024) 发展了变分进路：

- 对样本空间做离散化，用三次样条插值表示待优化的边界与样本量函数；
- 约束可包括整体 I/II 类错误、整体功效、条件功效的最小/最大值；
- 目标函数（score）可选最大样本量、期望样本量（在某个备择或先验下）、拒绝概率的函数等；
- 第一阶段样本量、无效界等可固定，也可参与优化。

R 包 `adoptr`（Kunzmann & Pilz, 2024; Kunzmann et al., 2021）实现了这一路线。它的优点是灵活，能处理本章闭式理论覆盖不了的情形；缺点是需要数值离散与调参，结果的透明度不如闭式公式。本机未安装 `adoptr`，本讲不对其输出做复算，只按原书介绍其功能。

> **实践建议**：若只需要理解「最优曲线为什么长这样」，用本章的闭式理论；若要做实际设计并优化边界，用 `adoptr` 或模拟；无论哪种，都要把 $\theta_a$、$\mathrm{cp}$、先验/密度、样本量上下限写进方案，并做敏感性分析——最优性完全依赖这些假设。

## 案例 8.1　期中 $p_1$ 已知时，ML 与反正态各要多少样本？

> **教学构造，非原书数据。** 设计沿用 8.2：单侧 $\alpha=0.025$，$\alpha_0=0.50$，$\alpha_1=0.000151$，$\mathrm{cp}=0.90$，$\theta_a=0.25$，$\sigma=1$，$n_1=170$ 每组，固定设计 $n_f=336.24$ 每组。假设期中观察到三种可能的 $p_1$，比较 ML 与无权反正态的所需第二阶段样本量。

**第 1 步：由 (8.1) 算 $n_2$。** 对每个 $A$，

\[
n_2=2\,\mathcal I_2
=\frac{2\big(\Phi^{-1}(0.90)+\Phi^{-1}(1-A)\big)^2}{0.25^2}
=32\big(1.2816+\Phi^{-1}(1-A)\big)^2.
\]

**第 2 步：查 $A$。** ML 的 $A$ 由 (8.11) 数值求出；反正态的 $A$ 由第 6 章 (6.11) 求出。结果如下。

| 期中 $p_1$ | ML 的 $A$ | ML 的 $n_2$/组 | ML 总样本/固定 | 反正态的 $A$ | 反正态的 $n_2$/组 | 反正态总样本/固定 |
|---:|---:|---:|---:|---:|---:|---:|
| 0.02 | 0.1756 | 156.9 | 0.972 | 0.2387 | 127.0 | 0.883 |
| 0.10 | 0.0455 | 282.6 | 1.346 | 0.0691 | 244.5 | 1.233 |
| 0.30 | 0.0225 | 345.7 | 1.534 | 0.0126 | 396.8 | 1.686 |

「总样本/固定」按 $(n_1+n_2)/n_f=(170+n_2)/336.24$ 计算，包含第一阶段已招募的 170 每组。

**第 3 步：读表。**

- $p_1=0.02$：证据很强。反正态的 $A=0.2387$ 大于 ML 的 $0.1756$，所以反正态只需 $127$ 每组，总样本约为固定设计的 $88\%$；ML 需 $157$ 每组，总样本约 $97\%$。此处反正态更省。
- $p_1=0.10$：两者都要求增加样本。ML 的 $A=0.0455$ 小于反正态的 $0.0691$，所以 ML 需 $283$ 每组（总样本 $1.35$ 倍），反正态需 $245$ 每组（$1.23$ 倍）。此处反正态仍更省。
- $p_1=0.30$：证据较弱。ML 的 $A=0.0225$ 大于反正态的 $0.0126$，ML 需 $346$ 每组（$1.53$ 倍），反正态需 $397$ 每组（$1.69$ 倍）。此处 ML 明显更省，且更接近「不增加太多」的目标。

**第 4 步：解释「谁更省」取决于 $p_1$。** 两种设计都保持 $\mathrm{cp}=0.90$（在 $\theta_a=0.25$ 处），差别在于它们把「宽松」放在哪个区间：反正态在小 $p_1$ 处给出更大的 $A$，ML 在大 $p_1$ 处给出更大的 $A$。这与图 8.1 的两条曲线交叉一致。没有一种设计在所有 $p_1$ 都省；选择取决于你更在意「强证据时省」还是「弱证据时省」。

**第 5 步：实务判断。** 若期中 $p_1=0.02$，两种设计都只需约 $130$–$160$ 每组，远低于固定设计的 $336$；若 $p_1=0.30$，两种设计都要把总样本推到固定设计的 $1.5$–$1.7$ 倍，此时应重新审视 $\theta_a=0.25$ 是否仍然合理，而不是机械执行公式。原书在 8.4 节强调的「数据依赖 $\theta_a$」正是为此。

## 交互演示

### 教程图 8.1　最优条件错误函数与第二阶段样本量（原书图 8.1 的重新绘制）

```html
<div class="viz" data-viz id="viz-08-opt">
  <div class="viz-head">
    <p class="viz-title">教程图 8.1　最优条件错误函数与所需第二阶段样本量</p>
    <p class="viz-sub">左图：$A(p_1)$；右图：由 (8.1) 反算的 $n_2/n_f$。六条曲线分别为固定备择、正态/指数/均匀先验、ML 与无权反正态。拖动目标 CP，观察整组曲线的移动；拖动竖线读取某个 $p_1$ 的数值。教学重绘，基于 8.1–8.2 节，非原书图。</p>
  </div>
  <div class="viz-body">
    <div class="viz-controls">
      <div class="ctl"><label for="v8o-cp">目标条件效能 cp</label><input type="range" id="v8o-cp" min="0.80" max="0.95" step="0.01" value="0.90"><output id="v8o-cp-val">0.90</output></div>
      <div class="ctl"><label for="v8o-p">读取点 p₁</label><input type="range" id="v8o-p" min="0.005" max="0.495" step="0.001" value="0.10"><output id="v8o-p-val">0.100</output></div>
    </div>
    <div class="viz-pair">
      <div id="v8-opt-a" class="chart-scroll"></div>
      <div id="v8-opt-n" class="chart-scroll"></div>
    </div>
    <div class="viz-readout prose" id="v8o-readout"></div>
    <div class="viz-legend">
      <span class="item"><span class="swatch" style="background:var(--series-1)"></span>固定备择 ϑ₁</span>
      <span class="item"><span class="swatch" style="background:var(--series-2)"></span>正态先验</span>
      <span class="item"><span class="swatch" style="background:var(--series-3)"></span>指数先验</span>
      <span class="item"><span class="swatch" style="background:var(--series-4)"></span>均匀先验</span>
      <span class="item"><span class="swatch" style="background:var(--series-6)"></span>ML（实线）</span>
      <span class="item"><span class="swatch" style="background:var(--series-5)"></span>反正态（虚线）</span>
    </div>
  </div>
</div>
<script>
(function () {
  function init() {
    var hostA = document.getElementById("v8-opt-a");
    var hostN = document.getElementById("v8-opt-n");
    if (!hostA || !window.GSDesign) return;
    var G = window.GSDesign, pn = G.pnorm, qn = G.qnorm, dn = G.dnorm;
    var cpEl = document.getElementById("v8o-cp");
    var pEl = document.getElementById("v8o-p");
    var cpOut = document.getElementById("v8o-cp-val");
    var pOut = document.getElementById("v8o-p-val");
    var read = document.getElementById("v8o-readout");

    var ALPHA0 = 0.50, THETA1 = 0.25, I1 = 85, V1 = Math.sqrt(I1) * THETA1;
    var NFIX = 2 * Math.pow(qn(0.975) + qn(0.90), 2) / (THETA1 * THETA1);
    var W = 1 / Math.SQRT2;
    var cache = {};

    function psiFor(cp) {
      var c0 = qn(cp);
      function nup(u) {
        var z = qn(1 - u);
        return -2 * (z + c0) / dn(z);
      }
      function psi(y) {
        var lo = 1e-12, hi = cp * (1 - 1e-12), i, m;
        for (i = 0; i < 55; i++) {
          m = (lo + hi) / 2;
          if (nup(m) < y) lo = m; else hi = m;
        }
        return (lo + hi) / 2;
      }
      return psi;
    }

    function alpha1For(cp) {
      var z0 = qn(1 - ALPHA0);
      function power(a1) {
        var z1 = qn(1 - a1);
        return 1 - pn(z1 - V1) + cp * (pn(z1 - V1) - pn(z0 - V1));
      }
      var lo = 1e-10, hi = ALPHA0 - 1e-9, i, m;
      for (i = 0; i < 80; i++) {
        m = (lo + hi) / 2;
        if (power(m) < 0.90) lo = m; else hi = m;
      }
      return (lo + hi) / 2;
    }

    function dens(cp, kind) {
      var c0 = qn(cp);
      if (kind === "flat") return function () { return 1; };
      if (kind === "alt") return function (p) {
        var z = qn(1 - p);
        return Math.exp(z * V1 - V1 * V1 / 2);
      };
      if (kind === "normal") return function (p) {
        var z = qn(1 - p), s0 = 1.40;
        return Math.exp(-Math.pow(V1 / s0, 2) / 2 +
          Math.pow(s0 * z + V1 / s0, 2) / (2 * (1 + s0 * s0))) / Math.sqrt(1 + s0 * s0);
      };
      if (kind === "exp") return function (p) {
        var z = qn(1 - p), lam = 1 / V1;
        return Math.sqrt(2 * Math.PI) * lam * Math.exp(Math.pow(z - lam, 2) / 2) * pn(z - lam);
      };
      if (kind === "unif") return function (p) {
        var z = qn(1 - p), vmax = 2 * V1;
        return Math.sqrt(2 * Math.PI) / vmax * Math.exp(z * z / 2) * (pn(-z + vmax) - p);
      };
      if (kind === "ml") return function (p) {
        var z = qn(1 - p);
        return Math.exp(Math.pow(Math.max(0, z), 2) / 2);
      };
      return null;
    }

    function methodData(cp) {
      var key = cp.toFixed(3);
      if (cache[key]) return cache[key];
      var psi = psiFor(cp), c0 = qn(cp);
      var a1 = alpha1For(cp);
      var kinds = ["opt_alt", "normal", "exp", "unif", "ml"];
      var lfs = {};
      kinds.forEach(function (k) {
        lfs[k] = dens(cp, k === "opt_alt" ? "alt" : k);
      });
      function AOf(k, p, d) {
        return psi(-Math.exp(d) * THETA1 * THETA1 / lfs[k](p));
      }
      function level(d, k) {
        var n = 120, h = (ALPHA0 - a1) / n, s = 0, j, p, A;
        for (j = 0; j <= n; j++) {
          p = a1 + j * h;
          A = AOf(k, p, d);
          s += (j === 0 || j === n ? 1 : (j % 2 ? 4 : 2)) * A;
        }
        return a1 + s * h / 3;
      }
      var ds = {};
      kinds.forEach(function (k) {
        var lo = -5, hi = 25, i, m;
        for (i = 0; i < 45; i++) {
          m = (lo + hi) / 2;
          if (level(m, k) > 0.025) lo = m; else hi = m;
        }
        ds[k] = (lo + hi) / 2;
      });
      // 无权反正态：解 c 使 alpha1 + ∫ A_IN dp = 0.025
      var cIN = null;
      function AIN(p, c) {
        return 1 - pn((qn(1 - c) - W * qn(1 - p)) / W);
      }
      function levelIN(c) {
        var n = 200, h = (ALPHA0 - a1) / n, s = 0, j, p;
        for (j = 0; j <= n; j++) {
          p = a1 + j * h;
          s += (j === 0 || j === n ? 1 : (j % 2 ? 4 : 2)) * AIN(p, c);
        }
        return a1 + s * h / 3;
      }
      var clo = 1e-8, chi = 0.2;
      for (var i = 0; i < 60; i++) {
        var cm = (clo + chi) / 2;
        if (levelIN(cm) > 0.025) chi = cm; else clo = cm;
      }
      cIN = (clo + chi) / 2;
      var out = { cp: cp, a1: a1, ds: ds, cIN: cIN, lfs: lfs, psi: psi, c0: c0 };
      cache[key] = out;
      return out;
    }

    function ACurve(M, kind, p) {
      if (kind === "in") {
        return 1 - pn((qn(1 - M.cIN) - W * qn(1 - p)) / W);
      }
      return M.psi(-Math.exp(M.ds[kind]) * THETA1 * THETA1 / M.lfs[kind](p));
    }

    function n2Ratio(A, cp) {
      if (A <= 0) A = 1e-12;
      var I2 = Math.pow(qn(cp) + qn(1 - A), 2) / (THETA1 * THETA1);
      return 2 * I2 / NFIX;
    }

    function draw() {
      var cp = +cpEl.value, pc = +pEl.value;
      cpOut.textContent = cp.toFixed(2);
      pOut.textContent = pc.toFixed(3);
      var M = methodData(cp);
      var kinds = [
        { k: "opt_alt", color: "var(--series-1)", w: 2.2 },
        { k: "normal", color: "var(--series-2)", w: 2.2 },
        { k: "exp", color: "var(--series-3)", w: 2.2 },
        { k: "unif", color: "var(--series-4)", w: 2.2 },
        { k: "ml", color: "var(--series-6)", w: 2.8 },
        { k: "in", color: "var(--series-5)", w: 2.2, dash: "7 4" }
      ];
      var maxN = 0, i, j, p, A;
      for (i = 0; i < kinds.length; i++) {
        for (j = 0; j <= 80; j++) {
          p = M.a1 + (ALPHA0 - M.a1) * j / 80;
          A = ACurve(M, kinds[i].k, p);
          maxN = Math.max(maxN, n2Ratio(A, cp));
        }
      }
      var ca = new G.Chart(hostA, {
        height: 300, xDomain: [0, ALPHA0], yDomain: [0, Math.max(0.2, cp * 1.05)],
        margin: { top: 16, right: 22, bottom: 46, left: 74 },
        xLabel: "第一阶段 p 值 p₁", yLabel: "A(p₁)",
        xTicks: 5, yTicks: 5,
        xFormat: function (v) { return v.toFixed(2); },
        yFormat: function (v) { return v.toFixed(2); }
      });
      ca.setScales([0, ALPHA0], [0, Math.max(0.2, cp * 1.05)]).axes();
      var cn = new G.Chart(hostN, {
        height: 300, xDomain: [0, ALPHA0], yDomain: [0, Math.max(0.4, maxN * 1.06)],
        margin: { top: 16, right: 22, bottom: 46, left: 74 },
        xLabel: "第一阶段 p 值 p₁", yLabel: "n₂ / n_f",
        xTicks: 5, yTicks: 5,
        xFormat: function (v) { return v.toFixed(2); },
        yFormat: function (v) { return v.toFixed(2); }
      });
      cn.setScales([0, ALPHA0], [0, Math.max(0.4, maxN * 1.06)]).axes();

      for (i = 0; i < kinds.length; i++) {
        var pa = [], pn2 = [];
        for (j = 0; j <= 220; j++) {
          p = M.a1 + (ALPHA0 - M.a1) * j / 220;
          A = ACurve(M, kinds[i].k, p);
          pa.push([p, A]);
          pn2.push([p, n2Ratio(A, cp)]);
        }
        ca.line(pa, { color: kinds[i].color, width: kinds[i].w, dash: kinds[i].dash });
        cn.line(pn2, { color: kinds[i].color, width: kinds[i].w, dash: kinds[i].dash });
      }
      ca.vline(M.a1, { color: "var(--line-strong)", dash: "3 4" });
      ca.vline(ALPHA0, { color: "var(--line-strong)", dash: "3 4" });
      cn.vline(M.a1, { color: "var(--line-strong)", dash: "3 4" });
      cn.vline(ALPHA0, { color: "var(--line-strong)", dash: "3 4" });
      ca.vline(pc, { color: "var(--ink-3)", dash: "2 3" });
      cn.vline(pc, { color: "var(--ink-3)", dash: "2 3" });

      var am = ACurve(M, "ml", pc), ai = ACurve(M, "in", pc), aa = ACurve(M, "opt_alt", pc);
      read.innerHTML =
        "当前 cp=" + cp.toFixed(2) + "，α₁=" + M.a1.toFixed(6) +
        "，n_f=" + NFIX.toFixed(2) + "。在 p₁=" + pc.toFixed(3) + "：ML 的 A=" +
        am.toFixed(4) + "，n₂=" + (n2Ratio(am, cp) * NFIX).toFixed(1) +
        " 每组（" + n2Ratio(am, cp).toFixed(3) + " 倍 n_f）；反正态 A=" +
        ai.toFixed(4) + "，n₂=" + (n2Ratio(ai, cp) * NFIX).toFixed(1) +
        " 每组（" + n2Ratio(ai, cp).toFixed(3) + "）；固定备择 A=" +
        aa.toFixed(4) + "，n₂=" + (n2Ratio(aa, cp) * NFIX).toFixed(1) +
        " 每组（" + n2Ratio(aa, cp).toFixed(3) + "）。右端 p₁→0.50 时 ML 的 A=" +
        ACurve(M, "ml", 0.4999).toFixed(4) + "，n₂ 倍数约 " +
        n2Ratio(ACurve(M, "ml", 0.4999), cp).toFixed(3) + "。";
    }
    [cpEl, pEl].forEach(function (e) { e.addEventListener("input", draw); });
    document.getElementById("viz-08-opt").__redraw = draw;
    draw();
  }
  (window.__viz = window.__viz || []).push(init);
})();
</script>
```

**这张图要看三件事**：

1. **$A$ 越大，$n_2$ 越小**。左右两图是同一组曲线的「镜像」：左图高的地方，右图低。这不是巧合，而是 (8.1) 的单调性。
2. **ML 的右端最低**。把读取点拖到 $p_1=0.50$，ML 的 $n_2$ 约 $1.07n_f$，固定备择约 $1.63n_f$，反正态约 $1.56n_f$。ML 用「大 $p_1$ 时仍允许较大 $A$」换取最大样本量的节省。
3. **目标 CP 改变整组曲线**。把 $\mathrm{cp}$ 从 0.90 调到 0.95，所有 $A$ 曲线下移（同样 $p_1$ 下更难拒绝），右图整体上移；$\alpha_1$ 也随 CP 改变（因为要维持 90% 总功效）。这说明「CP 90%」不是设计外的参数，而是与边界、样本量绑定的设计选择。

### 教程图 8.2　带样本量上下限的约束最优设计（原书图 8.2 的重新绘制）

```html
<div class="viz" data-viz id="viz-08-con">
  <div class="viz-head">
    <p class="viz-title">教程图 8.2　约束最优条件错误函数与相对第二阶段样本量</p>
    <p class="viz-sub">三种方法：指数先验（虚线）、均匀先验（点划线）、ML（实线）。$C_{\min}$ 与 $C_{\max}$ 由第二阶段样本量上限/下限反算；拖动情境选择与读取点。教学重绘，基于 (8.12) 与 8.3 节，非原书图。</p>
  </div>
  <div class="viz-body">
    <div class="viz-controls">
      <div class="ctl"><label for="v8c-scen">样本量区间</label>
        <select id="v8c-scen">
          <option value="0.5,2" selected>第二阶段的 50%–200%</option>
          <option value="0.5,2.5">第二阶段的 50%–250%</option>
          <option value="0.7,2">第二阶段的 70%–200%</option>
        </select>
      </div>
      <div class="ctl"><label for="v8c-p">读取点 p₁</label><input type="range" id="v8c-p" min="0.005" max="0.495" step="0.001" value="0.10"><output id="v8c-p-val">0.100</output></div>
    </div>
    <div class="viz-pair">
      <div id="v8-con-a" class="chart-scroll"></div>
      <div id="v8-con-n" class="chart-scroll"></div>
    </div>
    <div class="viz-readout prose" id="v8c-readout"></div>
    <div class="viz-legend">
      <span class="item"><span class="swatch" style="background:var(--series-3)"></span>指数先验</span>
      <span class="item"><span class="swatch" style="background:var(--series-4)"></span>均匀先验</span>
      <span class="item"><span class="swatch" style="background:var(--series-6)"></span>ML</span>
    </div>
  </div>
</div>
<script>
(function () {
  function init() {
    var hostA = document.getElementById("v8-con-a");
    var hostN = document.getElementById("v8-con-n");
    if (!hostA || !window.GSDesign) return;
    var G = window.GSDesign, pn = G.pnorm, qn = G.qnorm, dn = G.dnorm;
    var scenEl = document.getElementById("v8c-scen");
    var pEl = document.getElementById("v8c-p");
    var pOut = document.getElementById("v8c-p-val");
    var read = document.getElementById("v8c-readout");

    var CP = 0.90, C0 = qn(CP), THA = 0.25, V1 = Math.sqrt(85) * 0.25;
    var A1 = 0.000151, A0 = 0.50, NFIX = 2 * Math.pow(qn(0.975) + qn(0.90), 2) / 0.0625;
    var CACHE = {
      "0.5,2": {
        Cmin: 0.02396155, Cmax: 0.3638266,
        ds: { exp: 6.941907, unif: 6.901802, ml: 7.612423 }
      },
      "0.5,2.5": {
        Cmin: 0.00906889, Cmax: 0.3638266,
        ds: { exp: 6.910175, unif: 6.807560, ml: 7.601646 }
      },
      "0.7,2": {
        Cmin: 0.02396155, Cmax: 0.2588631,
        ds: { exp: 6.884433, unif: 6.804191, ml: 7.541276 }
      }
    };

    function psi(y) {
      function nup(u) {
        var z = qn(1 - u);
        return -2 * (z + C0) / dn(z);
      }
      var lo = 1e-12, hi = CP * (1 - 1e-12), i, m;
      for (i = 0; i < 55; i++) {
        m = (lo + hi) / 2;
        if (nup(m) < y) lo = m; else hi = m;
      }
      return (lo + hi) / 2;
    }
    function dens(kind) {
      if (kind === "exp") return function (p) {
        var z = qn(1 - p), lam = 1 / V1;
        return Math.sqrt(2 * Math.PI) * lam * Math.exp(Math.pow(z - lam, 2) / 2) * pn(z - lam);
      };
      if (kind === "unif") return function (p) {
        var z = qn(1 - p), vmax = 2 * V1;
        return Math.sqrt(2 * Math.PI) / vmax * Math.exp(z * z / 2) * (pn(-z + vmax) - p);
      };
      return function (p) {
        var z = qn(1 - p);
        return Math.exp(Math.pow(Math.max(0, z), 2) / 2);
      };
    }
    function ACurve(S, kind, p) {
      var raw = psi(-Math.exp(S.ds[kind]) * THA * THA / dens(kind)(p));
      return Math.max(S.Cmin, Math.min(S.Cmax, raw));
    }
    function n2Ratio(A) {
      if (A <= 0) A = 1e-12;
      var I2 = Math.pow(qn(CP) + qn(1 - A), 2) / (THA * THA);
      return 2 * I2 / NFIX;
    }

    function draw() {
      var S = CACHE[scenEl.value], pc = +pEl.value;
      pOut.textContent = pc.toFixed(3);
      var kinds = [
        { k: "ml", color: "var(--series-6)", dash: "none", w: 2.8 },
        { k: "unif", color: "var(--series-4)", dash: "10 4 2 4" },
        { k: "exp", color: "var(--series-3)", dash: "7 4", w: 2.5 }
      ];
      var yA = Math.max(0.12, S.Cmax * 1.18);
      var yNmax = n2Ratio(S.Cmin);
      var yN = Math.max(0.35, yNmax * 1.1);
      var ca = new G.Chart(hostA, {
        height: 300, xDomain: [0, A0], yDomain: [0, yA],
        margin: { top: 16, right: 22, bottom: 46, left: 78 },
        xLabel: "第一阶段 p 值 p₁", yLabel: "A(p₁)",
        xTicks: 5, yTicks: 5,
        xFormat: function (v) { return v.toFixed(2); },
        yFormat: function (v) { return v.toFixed(2); }
      });
      ca.setScales([0, A0], [0, yA]).axes();
      var cn = new G.Chart(hostN, {
        height: 300, xDomain: [0, A0], yDomain: [0, yN],
        margin: { top: 16, right: 22, bottom: 46, left: 78 },
        xLabel: "第一阶段 p 值 p₁", yLabel: "n₂ / n_f",
        xTicks: 5, yTicks: 5,
        xFormat: function (v) { return v.toFixed(2); },
        yFormat: function (v) { return v.toFixed(2); }
      });
      cn.setScales([0, A0], [0, yN]).axes();

      for (var i = 0; i < kinds.length; i++) {
        var pa = [], pn2 = [];
        for (var j = 0; j <= 220; j++) {
          var p = A1 + (A0 - A1) * j / 220;
          var A = ACurve(S, kinds[i].k, p);
          pa.push([p, A]);
          pn2.push([p, n2Ratio(A)]);
        }
        ca.line(pa, { color: kinds[i].color, width: kinds[i].w || 2.2, dash: kinds[i].dash });
        cn.line(pn2, { color: kinds[i].color, width: kinds[i].w || 2.2, dash: kinds[i].dash });
      }
      ca.hline(S.Cmin, { color: "var(--line-strong)", dash: "4 4", label: "C_min=" + S.Cmin.toFixed(4) });
      ca.hline(S.Cmax, { color: "var(--line-strong)", dash: "4 4", label: "C_max=" + S.Cmax.toFixed(4) });
      cn.hline(n2Ratio(S.Cmin), { color: "var(--line-strong)", dash: "4 4" });
      cn.hline(n2Ratio(S.Cmax), { color: "var(--line-strong)", dash: "4 4" });
      ca.vline(pc, { color: "var(--ink-3)", dash: "2 3" });
      cn.vline(pc, { color: "var(--ink-3)", dash: "2 3" });

      var vals = kinds.map(function (q) {
        var A = ACurve(S, q.k, pc);
        return q.k.toUpperCase() + " A=" + A.toFixed(4) + "，n₂ 倍数=" + n2Ratio(A).toFixed(3);
      });
      read.innerHTML =
        "情境：" + scenEl.value.split(",")[0] + "–" + scenEl.value.split(",")[1] +
        " 倍原计划第二阶段样本量；C_min=" + S.Cmin.toFixed(5) +
        "，C_max=" + S.Cmax.toFixed(5) + "。在 p₁=" + pc.toFixed(3) + "：" +
        vals.join("；") + "。左图水平虚线是截断边界；右图对应的水平虚线是允许的 n₂ 上下限。";
    }
    [scenEl, pEl].forEach(function (e) { e.addEventListener("input", draw); });
    document.getElementById("viz-08-con").__redraw = draw;
    draw();
  }
  (window.__viz = window.__viz || []).push(init);
})();
</script>
```

**这张图要看三件事**：

1. **平台来自截断**。左图在两端出现水平段，不是数值误差，而是 $C_{\min}$ 或 $C_{\max}$ 在起作用；右图对应平台处的 $n_2$ 上下限。
2. **$C_{\min}$ 靠近 $\alpha$**。在 $50\%$–$200\%$ 的情境下，$C_{\min}=0.0240$ 几乎等于单侧 $\alpha=0.025$。这意味着「样本量上限」把条件 I 类错误压到了与整体水平同量级；若再收紧上限，$C_{\min}$ 会超过可行范围，水平条件可能无法满足。
3. **区间越宽，曲线越接近无约束最优**。把上限从 $200\%$ 放宽到 $250\%$，$C_{\min}$ 从 $0.0240$ 降到 $0.0091$，左图右端的平台下移，右图允许更大的 $n_2$；反过来，把下限从 $50\%$ 提高到 $70\%$，$C_{\max}$ 从 $0.364$ 降到 $0.259$，左图左端的平台下移，右图把最小 $n_2$ 抬高。

## 复算记录

本讲所有数字由 `code/chapter-08.R` 用 base R 重算，未调用原书未附的 rpact/adoptr。运行环境 R 4.6.0；脚本不依赖 `mvtnorm` 的实际调用（仅保留版本记录），核心是数值积分、二分法与 `uniroot`。完整输出如下。

```text
=====================================================================
 chapter-08.R  第 8 章 最优自适应设计  复算脚本
 教学实现，不是原书代码
=====================================================================

== 0. 环境 ==
R version 4.6.0 (2026-04-24) 
mvtnorm 1.4.1 ；rpact / adoptr 未安装：书中软件输出只作转录对照

== 1. 设计与常数 ==
  固定设计每组 n_f=336.24；书中取 340（向上取整到十位）
  theta1=0.25, I1=85.0 -> vartheta1=sqrt(I1)*theta1=2.3049
  alpha1=0.000151, alpha0=0.50, cp=0.90 -> 总体功效 0.900004（应 0.90）

== 2. 8.1 最优条件错误函数 ==
  用 (8.1) 的 I2 定义，数值解 d（d 的数值依赖损失函数单位；
  书中报告 d=4.951 是针对其归一化，A(p) 与最小 A 与本复算一致）：
    opt_flat  d=  6.8162，A(alpha0)=0.04974
    opt_alt   d=  7.2140，A(alpha0)=0.00217
    normal    d=  6.9646，A(alpha0)=0.00969
    exp       d=  6.9964，A(alpha0)=0.01592
    unif      d=  6.9556，A(alpha0)=0.01126
    ml        d=  7.7231，A(alpha0)=0.01949

  8.1.3 的固定备择与 ML 进路在 p=0.01/0.10/0.25/0.50 处的 A：
    opt_alt 0.5657 / 0.0448 / 0.0106 / 0.0022
    normal  0.4192 / 0.0474 / 0.0194 / 0.0097
    exp     0.2880 / 0.0520 / 0.0271 / 0.0159
    unif    0.3853 / 0.0481 / 0.0216 / 0.0113
    ml      0.3326 / 0.0455 / 0.0246 / 0.0195
  ML 在 alpha0 处的最小 A=0.0195（书中 0.0195）；
  针对 theta=0 的最优 A 恒为 0.0498（书中 0.0497）。

  图 8.1 右图的样本量倍数（相对精确 n_f=336.24；书中近似写 340）：
    opt_alt p=0.10: 0.844, p=0.30: 1.314, p=0.50: 1.626
    normal  p=0.10: 0.829, p=0.30: 1.114, p=0.50: 1.247
    exp     p=0.10: 0.805, p=0.30: 1.014, p=0.50: 1.118
    unif    p=0.10: 0.826, p=0.30: 1.082, p=0.50: 1.208
    ml      p=0.10: 0.840, p=0.30: 1.028, p=0.50: 1.065
  最大倍数（p=0.50）：ML 1.066（书 1.066），opt_alt 1.626（书 1.63），
  opt_flat 0.827（书 0.82）。

== 3. 表 8.1 混合密度的核对 ==
  正态先验最大绝对差：3.496e-10
  指数先验最大绝对差：3.101e-11
  均匀先验最大绝对差：2.132e-14

== 4. 表 8.2 期望样本量（相对固定设计）==
  真实 vartheta       IN      ML     opt0    opt1   normal    exp   unif
  zero     0.5192  0.4640  0.4081  0.5704  0.4945  0.4600  0.4839
  half     0.6451  0.6328  0.7090  0.6897  0.6421  0.6262  0.6368
  full     0.3625  0.3609  0.7284  0.3296  0.3414  0.3672  0.3467
  书表：0 -> .5194/.4641/.4082/.5698/.4944/.4600/.4840；
        1.15 -> .6456/.6331/.7087/.6896/.6423/.6264/.6371；
        2.305 -> .3641/.3625/.7291/.3312/.3430/.3687/.3482。
  复算统一按精确 n_f=336.24 归一；书表以 340 为近似基准。
  与书表的差在 0.002 以内（数值积分与舍入）。

== 5. 8.3 约束最优设计 ==
  I2_plan=85.0；样本量限制 [50%, 200%] -> Cmin=0.02396，Cmax=0.36383
  exp   d'=  6.9419，A(0.01/0.10/0.25/0.50)=0.3053/0.0550/0.0287/0.0240，minA=0.02396
  unif  d'=  6.9018，A(0.01/0.10/0.25/0.50)=0.3638/0.0508/0.0240/0.0240，minA=0.02396
  ml    d'=  7.6124，A(0.01/0.10/0.25/0.50)=0.3638/0.0510/0.0276/0.0240，minA=0.02396
  书中 ML：d 由 4.951 变为 4.845，minA 由 0.0195 变为 0.02435；
  本复算在自身 d 归一化下 minA 被约束到 Cmin=0.02396，结论一致。

== 6. 案例 8.1 教学构造：期中 p1 对应的 ML 与 IN ==
  （教学构造，非原书数据；设计同 8.2，固定设计 336.24/组）
  p1      A_ML    n2_ML/组  总样本/固定   A_IN    n2_IN/组  总样本/固定
  0.02   0.1756     156.9      0.972     0.2387     127.0      0.883
  0.10   0.0455     282.6      1.346     0.0691     244.5      1.233
  0.30   0.0225     345.7      1.534     0.0126     396.8      1.686
  读法：p1 小时 IN 给更大的 A、需更少 n2；p1 大时 ML 给更大 A、
  需更少 n2。两种设计都保持 cp=0.90（在 theta_a=0.25 处）。

== 7. 软件说明 ==
  原书图 8.1/8.2 由 R 代码生成，书中未附 rpact 命令；
  8.4 节介绍的 adoptr 是另一条数值变分路线，本机未安装。
  本脚本用 base R + mvtnorm 重算所有常数，未调用 rpact/adoptr。

完成。
```

**与书对照**：

| 项目 | 书中 | 复算 | 说明 |
|---|---:|---:|---|
| 固定设计每组 $n$ | 340 | 336.24 | 书中向上取整 |
| $\vartheta_1$ | 2.305 | 2.3049 | 一致 |
| $\alpha_1$ | 0.000151 | 0.000151 | 图 8.1 设定 |
| 总功效 | 0.90 | 0.900004 | 数值验证 |
| ML 的最小 $A$ | 0.0195 | 0.0195 | 一致 |
| 对 $\vartheta=0$ 的 $A$ | 0.0497 | 0.0498 | 舍入 |
| 最大 $n_2$ 倍数（ML） | 1.066 | 1.066 | 一致 |
| 最大 $n_2$ 倍数（固定备择） | 1.63 | 1.626 | 一致 |
| 最大 $n_2$ 倍数（反正态） | 1.56 | 1.558 | 一致 |
| 表 8.2 最大差 | — | 0.002 | 数值积分与 340/336.24 归一化 |
| $C_{\min}$（50%–200%） | 0.02396 | 0.02396 | 一致 |
| $C_{\max}$（50%–200%） | 0.3638 | 0.3638 | 一致 |
| ML 的 $d$（无约束→约束） | 4.951→4.845 | 7.7231→7.6124 | $d$ 的归一化不同，差约 $0.11$ 一致 |

> **关于 $d$**：书中没有说明 $d$ 的具体归一化（损失是按信息量还是按每组样本量、$l$ 是否已除以 $\theta_a^2$ 等）。本讲按 (8.2) 的「信息量损失」直接实现，因此 $d$ 的绝对值与书中不同；但 $A(p)$、最小 $A$、以及约束前后 $d$ 的变化量（约 $0.11$）都与书中一致。$d$ 本身不是可解释的设计参数，不必强求逐位相同。

## 练习

> 先自己写，再展开答案。计算题保留三位小数；涉及 $d$ 的题目只用「$d$ 改变、$A$ 改变」的定性关系，不要求复现书中的 $d$。

<div class="exercise">
<p><strong>练习 8.1</strong>　由 CP 方程推导 (8.1)，并说明为什么 $A$ 越大，所需 $\mathcal I_2$ 越小。</p>
<details><summary>展开答案</summary>
<p>$\mathrm{cp}=1-\Phi(\Phi^{-1}(1-A)-\theta_a\sqrt{\mathcal I_2})$。故 $\Phi^{-1}(1-A)-\theta_a\sqrt{\mathcal I_2}=\Phi^{-1}(1-\mathrm{cp})=-\Phi^{-1}(\mathrm{cp})$，移项平方得 (8.1)。$A$ 增大时 $1-A$ 减小，$\Phi^{-1}(1-A)$ 减小，分子减小，故 $\mathcal I_2$ 减小。</p>
</details>
</div>

<div class="exercise">
<p><strong>练习 8.2</strong>　验证本章例子的可行性条件 (8.4)：$\alpha_1=0.000151$，$\alpha_0=0.50$，$\mathrm{cp}=0.90$，$\alpha=0.025$。</p>
<details><summary>展开答案</summary>
<p>左边 $=0.000151+0.90\times(0.50-0.000151)=0.000151+0.449864=0.450015>0.025$。条件成立，且余量很大；这意味着在 $A\le0.90$ 的约束下，水平 $\alpha=0.025$ 很容易满足，最优 $A$ 的平均值只需约 $0.05$。</p>
</details>
</div>

<div class="exercise">
<p><strong>练习 8.3</strong>　设 $\mathrm{cp}=0.90$，$\theta_a=0.25$，$A=0.05$。求 $\mathcal I_2$ 与每组 $n_2$（$\sigma=1$）。</p>
<details><summary>展开答案</summary>
<p>$\Phi^{-1}(0.90)=1.282$，$\Phi^{-1}(0.95)=1.645$。$\mathcal I_2=(1.282+1.645)^2/0.0625=8.566/0.0625=137.06$。$n_2=2\mathcal I_2=274.1$ 每组。若 $A=0.10$，则 $\Phi^{-1}(0.90)=1.282$，$\mathcal I_2=(1.282+1.282)^2/0.0625=6.574/0.0625=105.2$，$n_2=210.4$，明显更少。</p>
</details>
</div>

<div class="exercise">
<p><strong>练习 8.4</strong>　证明：若 $l(p_1)\equiv1$（平坦密度），则最优 $A$ 是常数，并由水平条件给出 $A=(\alpha-\alpha_1)/(\alpha_0-\alpha_1)$。代入本章数字求值。</p>
<details><summary>展开答案</summary>
<p>(8.5) 中 $l\equiv1$，故 $A=\psi(-e^d\theta_a^2)$ 与 $p_1$ 无关。水平条件 $\alpha_1+A(\alpha_0-\alpha_1)=\alpha$，故 $A=(\alpha-\alpha_1)/(\alpha_0-\alpha_1)=(0.025-0.000151)/(0.50-0.000151)=0.024849/0.499849=0.04971$。复算 $0.0498$，与书中 $0.0497$ 一致。这个设计对应「对 $\vartheta=0$ 最优」，因为 $l\equiv1$ 是零假设下的 $p_1$ 密度。</p>
</details>
</div>

<div class="exercise">
<p><strong>练习 8.5</strong>　写出固定备择密度 (8.9)，并说明为什么它在 $\vartheta>0$ 时关于 $p_1$ 非增。</p>
<details><summary>展开答案</summary>
<p>$l_\vartheta(p_1)=\exp\{\Phi^{-1}(1-p_1)\vartheta-\vartheta^2/2\}$。$p_1$ 增大时 $\Phi^{-1}(1-p_1)$ 减小；$\vartheta>0$ 时指数中的线性项减小，故 $l$ 减小。$\vartheta=0$ 时 $l\equiv1$。</p>
</details>
</div>

<div class="exercise">
<p><strong>练习 8.6</strong>　由 (8.10) 计算 $p_1=0.01$ 与 $p_1=0.50$ 的 $l_{\mathrm{ML}}$，并说明为什么它是 $\vartheta\ge0$ 上的逐点最大似然。</p>
<details><summary>展开答案</summary>
<p>$p_1=0.01$：$\Phi^{-1}(0.99)=2.326$，$l_{\mathrm{ML}}=e^{2.326^2/2}=e^{2.706}=14.97$。$p_1=0.50$：$\Phi^{-1}(0.50)=0$，$l_{\mathrm{ML}}=e^0=1$。对每个 $p_1$，$l_\vartheta$ 作为 $\vartheta$ 的函数在 $\vartheta=\Phi^{-1}(1-p_1)$ 处最大；若该值为负（$p_1>0.5$），约束 $\vartheta\ge0$ 使最大值在 $\vartheta=0$，此时 $l=1$。</p>
</details>
</div>

<div class="exercise">
<p><strong>练习 8.7</strong>　正态先验 $N(\vartheta_0,\sigma_0^2)$ 的混合密度在 $p_1>\Phi(\vartheta_0/\sigma_0^2)$ 时递增。验证本章例子的 $\Phi(\vartheta_0/\sigma_0^2)$，并判断继续域 $(0.000151,0.50)$ 是否落在递减段。</p>
<details><summary>展开答案</summary>
<p>$\vartheta_0/\sigma_0^2=2.305/1.96=1.176$，$\Phi(1.176)=0.880$。继续域上界 $0.50<0.880$，所以 $l$ 在整个继续域上递减，$A_{\mathrm{opt}}$ 非增，不需要截断修正。若把 $\vartheta_0$ 调小或 $\sigma_0$ 调大，使 $\Phi(\vartheta_0/\sigma_0^2)<0.50$，右端就会出现递增段，需要 $\tilde l$。</p>
</details>
</div>

<div class="exercise">
<p><strong>练习 8.8</strong>　用 (8.12) 前的公式计算 $C_{\min}$ 与 $C_{\max}$：$\mathrm{cp}=0.90$，$\theta_a=0.25$，$\mathcal I_{2,\max}=170$，$\mathcal I_{2,\min}=42.5$。</p>
<details><summary>展开答案</summary>
<p>$\sqrt{170}=13.038$，$0.25\times13.038=3.260$，$\Phi^{-1}(0.90)-3.260=1.282-3.260=-1.978$，$C_{\min}=\Phi(-1.978)=0.02396$。$\sqrt{42.5}=6.519$，$0.25\times6.519=1.630$，$1.282-1.630=-0.348$，$C_{\max}=\Phi(-0.348)=0.3638$。</p>
</details>
</div>

<div class="exercise">
<p><strong>练习 8.9</strong>　在 50%–200% 的情境下，ML 的无约束 $A(0.50)=0.0195$。它被截断到哪个值？对应每组 $n_2$ 是多少？与固定设计相比如何？</p>
<details><summary>展开答案</summary>
<p>$0.0195<C_{\min}=0.02396$，故截断到 $0.02396$。由 (8.1)，$\mathcal I_2=(1.282+\Phi^{-1}(0.97604))^2/0.0625=(1.282+1.977)^2/0.0625=10.62/0.0625=169.9$，$n_2=339.8$ 每组，约为固定设计 $336.24$ 的 $1.01$ 倍，即 $200\%$ 的原计划第二阶段样本量。这正是上限约束在起作用。</p>
</details>
</div>

<div class="exercise">
<p><strong>练习 8.10</strong>　解释：为什么「对 $\vartheta=0$ 最优」的曲线在真实 $\vartheta=0$ 时期望样本量最低（0.408），而在真实 $\vartheta=\vartheta_1$ 时最高（0.728）？</p>
<details><summary>展开答案</summary>
<p>该曲线的 $A\equiv0.0497$ 是常数，所以只要继续，$n_2$ 就固定为约 $0.82n_f$。期望样本量等于 $0.82n_f$ 乘继续概率。零假设下 $p_1$ 均匀，继续概率约 $0.5$，期望约 $0.41n_f$；真实效应增大时，$p_1$ 变小，继续概率升到约 $0.88$，期望升到约 $0.72n_f$。它优化的是「零假设下的期望」，因此对备择下的表现没有保证。</p>
</details>
</div>

<div class="exercise">
<p><strong>练习 8.11</strong>　表 8.2 中 ML 在三行都略低于反正态。这是否说明 ML 一定优于反正态？请给出一个限定条件。</p>
<details><summary>展开答案</summary>
<p>不能。表 8.2 只是本章设计、$\theta_a=0.25$、$\alpha_1\approx0.00015$、三组真实 $\vartheta$ 下的数值结果；ML 的优越性依赖这些设定。若目标 CP 改变、$\theta_a$ 数据依赖、或有样本量上下限，排序可能变化。ML 的优点是「无需先验且最大样本量小」，不是「在所有指标上严格占优」。要下结论必须在具体设计下复算或模拟。</p>
</details>
</div>

<div class="exercise">
<p><strong>练习 8.12</strong>　为什么 8.3 的截断仍然保持 CP $=0.90$？如果截断后不重新校准 $d'$，会破坏什么？</p>
<details><summary>展开答案</summary>
<p>$C_{\min},C_{\max}$ 是由 (8.1) 在 $\mathcal I_{2,\max},\mathcal I_{2,\min}$ 处反算的，所以截断后的 $A$ 仍满足 (8.1)，CP 仍为 $0.90$，只是 $\mathcal I_2$ 被限制在允许区间。若不重新校准 $d'$，截断改变 $\int A$，水平条件 (8.3) 不再成立，整体 I 类错误会偏离 $\alpha$。</p>
</details>
</div>

## 英汉术语

| 英文 | 中文 | 备注 |
|---|---|---|
| optimal conditional error function | 最优条件错误函数 | $A_{d,\mathrm{opt}}$，本章核心 |
| conditional error function | 条件错误函数 | $A(p_1)$，第二阶段拒绝阈值 |
| conditional power (CP) | 条件检验效能 | 给定期中数据下的拒绝概率 |
| target conditional power | 目标条件效能 | $\mathrm{cp}$，如 0.90 |
| alternative | 备择（效应） | $\theta_a$，CP 计算所用的目标效应 |
| non-centrality parameter | 非中心参数 | $\vartheta=\sqrt{\mathcal I_1}\theta$ |
| loss function | 损失函数 | $\mathcal L_1,\mathcal L_0,\mathcal L_d$ |
| level condition | 水平条件 | $\alpha_1+\int A\,dp_1=\alpha$ |
| continuation region | 继续域 | $\alpha_1<p_1<\alpha_0$ |
| Lagrange multiplier | Lagrange 乘子 | 权重 $e^d$；$d$ 数值校准 |
| feasibility condition | 可行性条件 | $\alpha_1+\mathrm{cp}(\alpha_0-\alpha_1)>\alpha$ |
| inverse function | 反函数 | $\psi=(\nu')^{-1}$ |
| density of the first stage p-value | 第一阶段 $p$ 值密度 | $l(p_1)$ 或 $l_\vartheta(p_1)$ |
| mixture density | 混合密度 | 先验下对 $l_\vartheta$ 积分 |
| normal prior | 正态先验 | $N(\vartheta_0,\sigma_0^2)$ |
| exponential prior | 指数先验 | 均值 $1/\lambda_0$，支撑 $[0,\infty)$ |
| uniform prior | 均匀先验 | 支撑 $[0,\vartheta_{\max}]$ |
| maximum likelihood | 极大似然 | 约束 MLE $\hat\vartheta_1^+$ |
| monotone conditional error function | 单调条件错误函数 | 要求非增 |
| truncation | 截断 | $\tilde l$ 或 $C_{\min}/C_{\max}$ |
| expected sample size | 期望样本量 | 表 8.2 的主题 |
| maximum sample size | 最大样本量 | $p_1\to\alpha_0$ 时的 $n_2$ |
| constrained optimization | 约束优化 | 8.3 节 |
| variational approach | 变分进路 | Pilz 等；`adoptr` |
| score | 得分/目标函数 | adoptr 中可选的优化目标 |
| data-dependent effect | 数据依赖效应 | $\theta_a(p_1)=\max\{\theta_{a,\min},\hat\theta_1\}$ |
| data-dependent conditional power | 数据依赖条件效能 | $\mathrm{cp}(p_1)$ |
| early rejection boundary | 早期拒绝界 | $\alpha_1$ |
| futility boundary | 无效界 | $\alpha_0$ |

## 易错点

1. **把 $A_{\mathrm{opt}}$ 当成 $\mathrm{cp}$**。$A$ 是第二阶段的 $p$ 值阈值，$\mathrm{cp}$ 是条件效能；二者量纲相同但含义不同。最优 $A$ 通常远小于 $\mathrm{cp}$。
2. **忘记 $A\le\mathrm{cp}$**。若允许 $A>\mathrm{cp}$，条件 I 类错误会超过条件效能，违背设计原则。
3. **忽略可行性条件 (8.4)**。当 $\mathrm{cp}(\alpha_0-\alpha_1)$ 太小时，水平 $\alpha$ 无法在 $A\le\mathrm{cp}$ 下用完；此时应调整边界或目标 CP，而不是硬套公式。
4. **把 $d$ 当成固定常数**。$d$ 由水平条件反解；换 $\alpha_1,\alpha_0,\mathrm{cp},l$ 或加约束，$d$ 都会变。
5. **强求复现书中的 $d=4.951$**。$d$ 的数值依赖损失归一化；应比较 $A(p)$、最小 $A$、$d$ 的变化量，而不是 $d$ 的绝对值。
6. **在 $\psi$ 的定义域外求值**。(8.5) 的 argument 必须为负；若 $l$ 或 $d$ 使 argument 非负，说明参数越界或公式用错。
7. **忽略技术条件 $\Phi(-2)\le\mathrm{cp}\le\Phi(2)$**。超出范围时 $\nu'$ 可能不单调，$\psi$ 不唯一；需用 Brannath et al. (2024) 的修正。
8. **把 $l(p_1)$ 当成先验密度**。$l$ 是 $p_1$ 的边际密度（先验下）或固定备择下的密度，不是 $\vartheta$ 的先验 $g(\vartheta)$。
9. **用错先验均值**。正态先验的 $\vartheta_0$、指数先验的 $1/\lambda_0$、均匀先验的 $\vartheta_{\max}/2$ 都应等于目标非中心参数；混用会让 $l$ 偏移。
10. **忘记正态先验的单调性条件**。当 $\alpha_0>\Phi(\vartheta_0/\sigma_0^2)$ 时，$l$ 右端上升，直接代入 (8.5) 可能得到非增的 $A$；应使用 $\tilde l$。
11. **截断时把 $q_0$ 随便取**。$q_0$ 必须保持 $\int\tilde l=\int l$，否则水平条件改变。
12. **ML 的 $\vartheta$ 不取正部**。约束是 $\vartheta\ge0$；$p_1>0.5$ 时 MLE 为 0，$l_{\mathrm{ML}}=1$，不是 $e^{z^2/2}$。
13. **把 $C_{\min}$ 与 $C_{\max}$ 记反**。样本量上限对应 $A$ 的下限；样本量下限对应 $A$ 的上限。
14. **截断后不重新校准 $d'$**。截断改变 $\int A$，必须重解水平条件，否则整体水平偏离 $\alpha$。
15. **用 340 归一表 8.2**。书表实际以精确 $n_f=336.24$ 为分母；用 340 会产生 $0.005$–$0.01$ 的系统偏差。
16. **把图 8.1 的 $\alpha_1$ 与表 8.2 的 $\alpha_1$ 混用**。前者 $0.000151$，后者 $0.000158$；差异虽小，但复算时应对齐。
17. **认为「最优」对所有真实效应都最优**。最优性只相对于 $l$；对 $\vartheta=0$ 最优的曲线在 $\vartheta=\vartheta_1$ 时可能最差。
18. **把期望样本量当成无条件平均**。表 8.2 的条件是「继续」，且对 $p_1$ 的密度积分；早期停止的路径 $n_2=0$，但 $n_1$ 已花掉。
19. **在数据依赖 $\theta_a$ 下直接套 (8.5)**。$Q=l/\theta_a$ 可能非单调，$A$ 可能非增；需要单调修正。
20. **把 adoptr 的输出当成「无需假设」**。adoptr 只优化你给的约束与 score；假设错了，数值最优也会错。

## 原书问题记录

1. **$\alpha_1$ 的两个值**。8.2 节图 8.1 用 $\alpha_1=0.000151$，表 8.2 用 $\alpha_1=0.000158$。原书没有解释这个切换；数值都很小，对结论影响有限，但复算时应分别对齐。本讲在图 8.1 与案例中用 $0.000151$，在表 8.2 中用 $0.000158$。
2. **$d=4.951$ 的归一化未说明**。书中只给 $d$ 的数值，没有说明损失是按信息量还是按每组样本量、$l$ 是否已除以 $\theta_a^2$。本讲按信息量损失实现，$d$ 的绝对值不同，但 $A(p)$ 与约束前后 $d$ 的变化量一致。读者不应把 $d$ 当作可跨实现比较的常数。
3. **表 8.2 的 340 与精确 336.24**。书中说期望样本量相对于固定设计 340，但复算显示只有用精确 336.24 才能复现表值到 $0.002$；用 340 会有 $0.005$–$0.01$ 的偏差。这是「向上取整到十位」带来的归一化差异，不是公式错误。
4. **8.2 节末尾的「non-decreasing」**。原书在总结先验设计时说「to obtain a non-decreasing conditional error function」，按上下文应为**非增**（non-increasing）：第 6 章要求 $A(p_1)$ 随 $p_1$ 增大而不增。此处按「非增」理解。
5. **图 8.1 的替代文本与图无关**。EPUB 中图 8.1 的 `alt` 描述提到 "conservative/liberal/optimal/adaptive/adaptive with bound" 等曲线，与正文的固定备择/先验/ML/反正态不一致。这与第 7 章 rpact 截图的替代文本问题同类；本讲按正文与公式重绘，不依赖该替代文本。
6. **约束后的最小 $A$ 0.02435 与 $C_{\min}$ 0.02396**。书中说 ML 约束后的最小 $A$ 为 $0.02435$「接近 $\alpha=0.025$」，而由 $C_{\min}$ 公式算得 $0.02396$。差 $0.0004$ 可能来自书中的数值优化容差或 $d'$ 的取整；本讲按 (8.12) 的精确截断复算得 $0.02396$，并保留书中的 $0.02435$ 作为对照。
7. **「第二阶段的 25%–100%」的口径**。图 8.2 的说明写「second stage sample sizes are between 25% and 100% of the initially planned total sample size」，这是把「原计划第二阶段 50%–200%」换算到「固定设计总样本」后的比例；两种说法不矛盾，但读者容易把分母搞混。本讲统一用「原计划第二阶段的百分比」，并在图 8.2 中注明。
8. **原书未附图 8.1/8.2 的生成代码**。正文说图由 R 代码生成，但没有给出可运行的命令或脚本；本讲的复算脚本是独立实现，不能保证与书中的绘图细节逐像素一致。

## 复习清单

- [ ] 能说明为什么组合函数是「方便」而非「最优」。
- [ ] 能由 CP 方程推导 (8.1)，并解释 $A$ 与 $\mathcal I_2$ 的反向关系。
- [ ] 能写出 (8.2)、(8.3)、(8.4)，并判断一个设计是否可行。
- [ ] 能解释 Lagrange 权重 $e^d$ 的含义，以及 $d$ 如何校准。
- [ ] 能写出 (8.5)、(8.6)、(8.7)，并说明 $\psi$ 的定义域与值域。
- [ ] 能说明 $\nu''>0$ 与技术条件 $\Phi(-2)\le\mathrm{cp}\le\Phi(2)$ 的关系。
- [ ] 能复述 (8.8) 的指示函数论证。
- [ ] 能写出固定备择密度 (8.9)，并解释 $l$ 在最优解中的作用。
- [ ] 能写出正态、指数、均匀先验的混合密度（表 8.1）。
- [ ] 能判断 $A_{\mathrm{opt}}$ 何时非增，并说明正态先验的截断修正。
- [ ] 能推导 ML 密度 (8.10) 与 $A_{\mathrm{ML}}$ (8.11)。
- [ ] 能复算 $n_f=336.24$、$\vartheta_1=2.305$、$\alpha_1=0.000151$、总功效 $0.900$。
- [ ] 能读懂图 8.1 的左右两图，并复算 $1.066/1.63/1.56$ 的最大样本量倍数。
- [ ] 能解释表 8.2 中两条极端曲线与先验设计的稳健性。
- [ ] 能写出 $C_{\min},C_{\max}$ 的公式并复算 $0.02396/0.3638$。
- [ ] 能解释 (8.12) 的截断为什么保持 CP、为什么需要重新校准 $d'$。
- [ ] 能说明数据依赖 $\theta_a$ 与 $\mathrm{cp}$ 带来的单调性问题。
- [ ] 能简述 adoptr 变分进路的优点与局限。
- [ ] 能说出「最优」相对于哪些假设，以及为什么必须做敏感性分析。

## 下一讲预告

第 9 章转向**估计与 $p$ 值**：自适应设计在期中改样本量后，最终拒绝与否仍受控，但「效应有多大」「$p$ 值是多少」不再是传统固定样本公式能直接回答的问题。我们会看到：朴素估计 $\hat\theta$ 可能有偏，朴素 $p$ 值可能不合法；需要 stage-wise ordering、条件无偏估计、以及重复置信区间等工具。第 9 章还会讨论「自适应设计下如何报告」的实践建议。

## 自测

1. 不看笔记，写出 (8.1)、(8.5) 与 (8.12)，并说明每个符号的含义。若 $\mathrm{cp}=0.90$、$\theta_a=0.25$、$A=0.05$，所需每组 $n_2$ 是多少？
2. 为什么「对 $\vartheta=0$ 最优」的曲线在零假设下期望样本量最低，却在 $\vartheta=\vartheta_1$ 时最高？用「常数 $A$ + 继续概率」解释。
3. 在 8.3 的 $50\%$–$200\%$ 约束下，$C_{\min}=0.0240$ 与单侧 $\alpha=0.025$ 很接近。如果样本量上限再收紧到原计划的 $150\%$，$C_{\min}$ 会变大还是变小？水平条件会面临什么风险？
