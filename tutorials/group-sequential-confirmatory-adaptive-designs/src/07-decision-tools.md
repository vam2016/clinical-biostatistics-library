# 第 7 章　自适应设计的决策工具

> 第 6 章回答「为什么可以改设计」：只要第二阶段统计量在给定期中数据后条件均匀，样本量怎么改都不破坏水平。本章回答「凭什么改、改多少」。
>
> 核心量是**条件检验效能**（conditional power, CP）：在已经观测到的期中数据和既定检验设计下，若试验按某个假定效应继续，最终拒绝 $H_0$ 的概率。它把「期中数据」与「未来数据」放在同一个条件概率里，因此比重新估计效应后再算无条件功效更贴近决策现场。
>
> 但 CP 不是真参数，也不是「成功的客观概率」。它对假定的 $\theta$ 极其敏感，对组合检验的设计（Fisher 还是反正态）也敏感。本章用三种参数选择——最小临床相关效应、期中估计、贝叶斯后验均值——以及**预测检验效能**（predictive power, PP）来讨论这个敏感性；最后用 MUSEC 试验说明，CP 甚至可以支持**减少**样本量。
>
> **页码说明**：据 EPUB 目录，第 7 章起于印刷页 237；下一章（第 8 章）起于印刷页 261。目录未给章末页，未用 PDF 复核；本书只有 EPUB，不做「PDF 页 = 印刷页 + 23」的换算。
>
> **阅读建议**：7.1 的 (7.2) 是本章所有计算的母公式，先弄清楚「$p_1$ 固定、$\theta$ 假定、$I_2$ 可变」这三件事。7.2 与 7.3 是同一公式的两种用法：把 CP 与阈值比较就是无效停止，把 CP 设为目标反解 $I_2$ 就是样本量重估。7.4 的四种参数选择没有绝对赢家；读完后应能说清每种做法的失效场景。7.5 的案例数字很密，建议对照复算记录逐项核。

## 学习目标

学完这一讲，你应该能：

1. 用自己的话区分**条件检验效能**、**无条件功效**与「重新估计效应后的功效」，并说明为什么后两者会忽略期中信息；
2. 写出两阶段组合检验的条件检验效能 (7.2)，并推导等价形式 (7.3)；
3. 说明 CP 关于 $p_1$、$\hat\theta_1$、$\theta$、$I_2$ 的单调性及其边界行为；
4. 对 Fisher 乘积检验与反正态组合检验分别写出 CP 的显式公式；
5. 复算本章设计常数：$c=0.00870$、$\alpha_1=0.0233$、$u_{1-c}=1.779$、平移量 $2.069$；
6. 说明在 $p_1=\alpha_0=0.50$ 处，Fisher 的 CP 约 48%、反正态约 33%，并解释为什么这是**设计特有**的数值；
7. 写出无效阈值 $\mathrm{cp}_0$ 与 $\alpha_0$ 的互换公式，并说明「CP 低于 33% 就停」必须连同设计一起报告；
8. 由 CP 目标反解第二阶段信息量 (7.4) 与每组样本量 (7.5)，并说明 $\mathrm{cp}\le A(p_1)$ 时无需增加样本；
9. 解释图 7.2 的最大值为什么在 $p_1=\alpha_0$，以及为什么反正态的最大样本量更大、在小 $p_1$ 时反而更小；
10. 写出用期中估计时的截断规则 (7.6)，并说明它为什么会在 $\hat\theta_1\approx0$ 时产生很大的期望样本量；
11. 写出后验均值 (7.7) 与基于后验均值的 CP (7.8)，并复算一个数值例；
12. 由正态先验推导预测检验效能 (7.9)/(7.10)，说明它为什么总比 CP 更接近 50%；
13. 写出 $v_{2,\max}$ 与最大 PP 的公式，说明非单调性出现的条件，并解释为什么它通常不构成实际问题；
14. 读懂图 7.3 的四条 PP 曲线与图 7.4 的条件操作特征，说明「CP 80% 在似然较高的参数处可达到」意味着什么；
15. 复述 MUSEC 的设计、期中决策、最终结果，并核对 $\alpha_1=0.0026$、组合统计量 $2.286$、CRP $=0.3387$、CP $=92.2\%$；
16. 说明减少样本量在方法上为什么合法、在实践上为什么仍有争议。

## 先修检查

本章把第 6 章的条件错误函数直接拿来用，并加入似然与贝叶斯后验。下面几项不熟，读 7.4 会吃力。

| 概念 | 在哪讲过 | 一句话回顾 |
|---|---|---|
| 条件错误函数 $A(p_1)$ | 第 6 章 6.3 节 | 第二阶段当 $p_2\le A(p_1)$ 时拒绝；曲线下面积加 $\alpha_1$ 等于总水平 |
| Fisher 乘积检验 | 第 6 章 6.2.2 节 | 拒绝域 $p_1p_2\le c$，$c=\exp(-\chi^2_{4,1-\alpha}/2)$ |
| 反正态组合 | 第 6 章 6.2.4 节 | $Z=w_1Z_1+w_2Z_2$，$w_1^2+w_2^2=1$；$w_k$ 冻结 |
| 成组序贯边界 | 第 2 章 | OF 末阶段接近 $\alpha$；Pocock 各阶段相同 |
| 信息量 $I$ | 第 1 章 | 正态均值差时 $I=n/(2\sigma^2)$；$Z=\hat\theta\sqrt I$ |
| 正态分布与分位数 | 数理统计 | $Z\sim N(\mu,1)$ 时 $P(Z\le z)=\Phi(z-\mu)$ |
| 似然函数 | 数理统计 | 给定观测后，密度视为参数的函数；最大值位置即 MLE |
| 正态-正态共轭 | 贝叶斯基础 | 正态先验 + 正态似然 → 正态后验；均值按信息量加权 |
| 预测分布 | 贝叶斯基础 | 对参数后验积分后的未来观测分布 |
| Fisher 精确检验 | 第 5 章 | 2×2 表；单侧/双侧 $p$ 值；离散、偏保守 |
| 二项分布 | 数理统计 | $X\sim\mathrm{Bin}(n,\pi)$；$\hat\pi=X/n$ |

**建议**：先确认三个事实：(i) 若 $p_2\mid p_1$ 在 $H_0$ 下均匀，则 $P(p_2\le A(p_1)\mid p_1)=A(p_1)$；(ii) 条件效能只对**继续域** $\alpha_1<p_1<\alpha_0$ 有意义；(iii) 反解 $I_2$ 时，若目标 $\mathrm{cp}\le A(p_1)$，方程无正解——因为不增加样本也 already 达标。

## 7.0　从「检验」到「决策」：CP 到底回答什么问题

第 6 章的组合检验给出一个**规则**：期中看 $p_1$，若 $p_1\le\alpha_1$ 拒绝，若 $p_1\ge\alpha_0$ 因无效停止，否则进入第二阶段，最终按 $C(p_1,p_2)\le c$ 判断。规则本身不告诉你「继续是否值得」。

条件检验效能补上这一块。设真实效应为 $\theta$，期中数据为 $D_1$，既定设计为 $\mathcal D$，则

\[
\mathrm{CP}_\theta(D_1;\mathcal D)
=P_\theta\big(\text{最终拒绝 }H_0\mid D_1,\mathcal D\big).
\]

它不是：
- **无条件功效** $P_\theta(\text{拒绝})$：对期中数据取平均，无法回答「我现在已经看到这些数据，还值得继续吗」；
- **重新估计效应后的功效**：用 $\hat\theta_1$ 代替 $\theta$ 重算样本量，再把新样本量下的功效当作「成功概率」；这会把期中数据下**不可能出现**的未来结果也算进去，等于浪费了期中信息；
- **真实效应的估计**：CP 是条件拒绝概率，不是 $\theta$ 的估计，也不是「试验成功的客观概率」。

CP 的用途有四类：
1. **无效停止**：CP 太低则停止（7.2）；
2. **样本量重估**：把 CP 设为目标，反解第二阶段信息量（7.3）；
3. **设计比较**：在同一期中数据下比较不同组合检验的继续价值；
4. **沟通**：向 iDMC 与申办方展示「在不同假定效应下继续的胜算」，比单个 $p$ 值更直观。

> **关键立场**：CP 中的 $\theta$ 是**假定值**，不是从数据里自动得到的。选择哪个 $\theta$ 是本章 7.4 的主题，也是实际争议最大的地方。

## 7.1　条件检验效能

### 7.1.1　组合检验的 CP：母公式

沿用 6.2.5 节的标准设定：两独立正态组，共同方差 $\sigma^2$，第 $k$ 阶段每组样本量 $n_k$，均值差 $\theta=\mu_1-\mu_2$，检验 $H_0:\theta\le0$ 对 $H_1:\theta>0$。第 $k$ 阶段 $p$ 值取

\[
p_k=1-\Phi\big(\hat\theta_k\sqrt{\mathcal I_k}\big),
\qquad
Z_k=\hat\theta_k\sqrt{\mathcal I_k},
\qquad
\mathcal I_k=\frac{n_k}{2\sigma^2},
\tag{7.1}
\]

于是在任意 $\theta$ 下

\[
Z_k\sim N\big(\theta\sqrt{\mathcal I_k},1\big).
\]

设两阶段设计由条件错误函数 $A(p_1)$ 给出：第二阶段当 $p_2\le A(p_1)$ 时拒绝。由 $p_2=1-\Phi(Z_2)$，这等价于

\[
Z_2\ge \Phi^{-1}\big(1-A(p_1)\big).
\]

由于第二阶段数据与第一阶段独立，给定 $p_1$（视为固定数）后 $Z_2$ 仍服从 $N(\theta\sqrt{\mathcal I_2},1)$，故

\[
\boxed{
\mathrm{CP}_\theta
=1-\Phi\Big(\Phi^{-1}\big(1-A(p_1)\big)-\theta\sqrt{\mathcal I_2}\Big)
}
\tag{7.2}
\]

这就是本章的母公式。它只用到三样东西：**条件错误** $A(p_1)$、**假定的效应** $\theta$、**第二阶段信息量** $\mathcal I_2$。

把 (7.1) 代入，也可写成以期中估计 $\hat\theta_1$ 为自变量的形式：

\[
\begin{aligned}
\mathrm{CP}_\theta
&=1-\Phi\Big(\Phi^{-1}\big(1-A(1-\Phi(\hat\theta_1\sqrt{\mathcal I_1}))\big)-\theta\sqrt{\mathcal I_2}\Big)\\
&=\Phi\Big(\Phi^{-1}\big(A(1-\Phi(\hat\theta_1\sqrt{\mathcal I_1}))\big)+\theta\sqrt{\mathcal I_2}\Big).
\end{aligned}
\tag{7.3}
\]

最后一步用了 $1-\Phi(x)=\Phi(-x)$ 与 $\Phi^{-1}(1-u)=-\Phi^{-1}(u)$。

由 (7.2)/(7.3) 可直接读出四条单调性：

- **$p_1$ 越大，CP 越小**：因为 $A(\cdot)$ 递减，$1-A(p_1)$ 递增，$\Phi^{-1}(1-A)$ 递增；
- **$\hat\theta_1$ 越大，CP 越大**：等价地，$p_1$ 越小；
- **$\theta$ 越大，CP 越大**：假定效应越强，未来越容易拒绝；
- **$\theta>0$ 时，$\mathcal I_2$ 越大，CP 越大**，且当 $n_2\to\infty$ 时趋于 1。

> **条件化在做什么**：把 $p_1$ 固定后，我们只对「在已观测到的期中数据下还可能发生」的未来结果求概率。重新估计效应再算无条件功效，会把与期中数据矛盾的结果也纳入平均，因而高估或低估当前处境。

**适用范围**。公式不限于两组正态均值：
- 每组样本量不等时，取
\[
\mathcal I_k=\frac{n_{1,k}n_{2,k}}{(n_{1,k}+n_{2,k})\sigma^2};
\]
- 生存数据在比例风险与足够事件数下，把 $n_k$ 换成事件数 $d_k$，$\theta$ 换成对数风险比，公式渐近成立（第 5.3 节、第 10 章）；
- 实际计算时用期中估计 $\hat\sigma_1^2$ 替代 $\sigma^2$，样本量足够大时近似良好。

### 7.1.2　Fisher 与反正态：两条 CP 曲线

**Fisher 乘积检验**。$A(p_1)=c/p_1$，$c$ 是第二阶段临界值。代入 (7.3)：

\[
\mathrm{CP}_\theta
=\Phi\left(
\Phi^{-1}\left(\frac{c}{1-\Phi(\hat\theta_1\sqrt{\mathcal I_1})}\right)
+\theta\sqrt{\mathcal I_2}
\right).
\tag{7.3a}
\]

**反正态组合检验**。由 6.3.2 节，$A(p_1)=1-\Phi\big((u_{1-c}-w_1\Phi^{-1}(1-p_1))/w_2\big)$，故

\[
\Phi^{-1}\big(1-A(p_1)\big)
=\frac{u_{1-c}-w_1\Phi^{-1}(1-p_1)}{w_2}
=\frac{u_{1-c}-w_1\hat\theta_1\sqrt{\mathcal I_1}}{w_2},
\]

从而

\[
\mathrm{CP}_\theta
=1-\Phi\left(
\frac{u_{1-c}-w_1\hat\theta_1\sqrt{\mathcal I_1}}{w_2}
-\theta\sqrt{\mathcal I_2}
\right).
\tag{7.3b}
\]

注意 $\mathcal I_1,\mathcal I_2$ 依赖**实际**样本量，而 $w_1,w_2$ 是**冻结**的计划权重。样本量改了以后，$I_2$ 变、$w_2$ 不变——这正是第 6 章「错权」问题的来源。

**本章的标准设计**。单侧 $\alpha=0.05$，$\alpha_0=0.50$，$w_1=w_2=1/\sqrt2$：

- Fisher：全水平置于第二阶段，$c=c_{0.05}=0.00870$，由表 6.1 得 $\alpha_1=0.0233$；
- 反正态：取同样的 $\alpha_1=0.0233$ 与 $\alpha_0=0.50$，由水平条件数值解得 $c=0.03764$，即 $u_{1-c}=1.779$。

CP 曲线按「总信息量 $I_1+I_2$ 的经典 $z$ 检验功效 90%」的平移量计算。$I_1=I_2$ 时：

\[
\theta^*\sqrt{\mathcal I_2}
=\frac{z_{0.95}+z_{0.90}}{\sqrt2}
=\frac{1.645+1.282}{\sqrt2}
=2.069.
\tag{7.4a}
\]

> 这里的 $2.069$ 不是显著性临界值，而是「在备择下第二阶段 $z$ 分数的均值」。它让无早期停止的经典 $z$ 检验在总信息量 $I_1+I_2$ 下达到 90% 功效。

复算得到的 CP 曲线如下（$I_1=I_2$，$\theta=\theta^*$）：

| $p_1$ | Fisher | 反正态 |
|---:|---:|---:|
| 0.0233 | 1.000 | 1.000 |
| 0.05 | 0.871 | 0.885 |
| 0.10 | 0.761 | 0.798 |
| 0.15 | 0.691 | 0.723 |
| 0.20 | 0.640 | 0.654 |
| 0.25 | 0.601 | 0.590 |
| 0.30 | 0.569 | 0.531 |
| 0.40 | 0.520 | 0.424 |
| 0.50 | 0.484 | 0.328 |

两条曲线在 $p_1\approx0.230$ 相交：$p_1$ 小（期中证据强）时反正态的 CP 略高；$p_1$ 大（临近无效界）时 Fisher 的 CP 明显更高。这与第 6 章 Fisher 的**重尾**性质是同一件事：Fisher 把更多的拒绝域放在「$p_1$ 很大、$p_2$ 很小」的角落，所以在 $p_1$ 接近 $\alpha_0$ 时仍保留相当的条件效能；反正态的拒绝域更「对称」，在 $p_1$ 大时迅速失去机会。

> **不要背数字，背形状**：同样 $\alpha_1$、$\alpha_0$，Fisher 的 CP 曲线在右端更高、左端更低。实际选择时，如果你预计期中 $p_1$ 可能较大、又不想过早无效停止，Fisher 的「继续价值」更高；但这也意味着它更容易在 $p_1$ 大时仍然最终拒绝，伦理与解释成本要一起考虑。

## 7.2　基于条件检验效能的无效性停止

### 7.2.1　CP 阈值与 $\alpha_0$ 是同一件事

由于 $\mathrm{CP}_\theta(p_1)$ 关于 $p_1$ 单调递减，「$\mathrm{CP}_\theta<\mathrm{cp}_0$ 时停止」等价于「$p_1>\alpha_0$ 时停止」。两者由 (7.2) 联系起来：

\[
\mathrm{cp}_0
=1-\Phi\Big(\Phi^{-1}\big(1-A(\alpha_0)\big)-\theta\sqrt{\mathcal I_2}\Big),
\tag{7.4b}
\]

反解

\[
\alpha_0
=A^{-1}\Big(\Phi\big(\Phi^{-1}(\mathrm{cp}_0)-\theta\sqrt{\mathcal I_2}\big)\Big).
\tag{7.4c}
\]

这两个式子看起来只是代数变形，实际含义很重要：**CP 阈值不能脱离设计单独报告**。同一个「CP 低于 30% 就停」，在 Fisher 与反正态下对应的 $p_1$ 边界不同；同一个 $\alpha_0=0.50$，两种设计的 CP 阈值也不同。

### 7.2.2　48% 与 33%：一个容易被误读的例子

在本章标准设计下，取 $\alpha_0=0.50$、$\theta=\theta^*$：

- Fisher：$\mathrm{CP}_{\theta^*}(0.50)=0.484$；
- 反正态：$\mathrm{CP}_{\theta^*}(0.50)=0.328$。

也就是说，「$p_1\ge0.50$ 就因无效停止」对 Fisher 相当于「CP 低于约 48% 就停」，对反正态相当于「CP 低于约 33% 就停」。

原书特别指出，Fisher 的 48% 可能有问题：**在还有接近一半机会最终拒绝的情况下停止试验**，对患者与申办方都难以接受。这不是 Fisher 检验本身「错」，而是它的条件错误函数在右端下降得慢；如果你想要「CP 低于 30% 才停」，就应该把 $\alpha_0$ 设在更靠右的位置，而不是机械地取 0.5。

反过来，如果固定 $\mathrm{cp}_0=0.40$，在反正态设计下解得的 $\alpha_0\approx0.424$，落在继续域内；Fisher 则要等到 $p_1\approx0.862$ 才降到 40%。这说明「CP 阈值」与「$p$ 值无效界」的换算强烈依赖设计。

> **报告建议**：方案中若写「因无效停止若 CP<30%」，必须同时写清：(i) 用哪个 $\theta$ 计算；(ii) 用哪个组合检验与 $\alpha_0$；(iii) $I_2$ 取计划值还是重估值。否则同一个 30% 可以被解释成完全不同的操作规则。

### 7.2.3　原书对「假定效应」的批评

上面的 48%/33% 都建立在「$\theta$ 等于最初假定的效应」之上。原书紧接着指出：这个假定本身可能不合适。真实效应可能低于计划，此时 CP 会更低、更早停止；真实效应可能高于计划，此时 CP 会更高、停止可能过于保守。

因此，原书建议不要只看一个 CP 数值，而要看**一整条 CP 曲线**（条件操作特征），并配合期中数据的似然函数判断哪些 $\theta$ 合理。这直接引出 7.4.5 节与图 7.4。

## 7.3　基于条件检验效能的样本量修改

### 7.3.1　把 CP 设为目标，反解 $I_2$

设目标条件效能为 $\mathrm{cp}$（常用 0.80 或 0.90），假定效应为 $\theta_a>0$。令 (7.2) 等于 $\mathrm{cp}$：

\[
1-\Phi\Big(\Phi^{-1}\big(1-A(p_1)\big)-\theta_a\sqrt{\mathcal I_2}\Big)=\mathrm{cp}.
\]

解出

\[
\boxed{
\mathcal I_2
=\frac{\big(\Phi^{-1}(\mathrm{cp})+\Phi^{-1}(1-A(p_1))\big)^2}{\theta_a^2}
}
\tag{7.4}
\]

这就是把经典 $z$ 检验样本量公式中的 $\alpha$ 换成**条件错误** $A(p_1)$ 的结果。若 $\mathrm{cp}\le A(p_1)$，则对**所有** $\mathcal I_2$（包括 0）条件效能都至少为 $\mathrm{cp}$，方程没有正解；实践中记为「不需要增加样本」。

在两组正态均值、每组第二阶段样本量 $n_2$、共同方差 $\sigma^2$ 下，$\mathcal I_2=n_2/(2\sigma^2)$，故

\[
n_2
=2\sigma^2\,
\frac{\big(\Phi^{-1}(\mathrm{cp})+\Phi^{-1}(1-A(p_1))\big)^2}{\theta_a^2}.
\tag{7.5}
\]

### 7.3.2　图 7.2：最大值为什么在 $\alpha_0$

图 7.2 画的是平移量平方

\[
\mathcal I_2\theta_a^2
=\big(\Phi^{-1}(\mathrm{cp})+\Phi^{-1}(1-A(p_1))\big)^2
\tag{7.6a}
\]

随 $p_1$ 的变化。复算（$\mathrm{cp}=0.80$）：

| $p_1$ | Fisher | 反正态 |
|---:|---:|---:|
| 0.0233 | 0（已达标） | 0（已达标） |
| 0.05 | 3.17 | 2.93 |
| 0.10 | 4.84 | 4.31 |
| 0.20 | 6.52 | 6.33 |
| 0.30 | 7.49 | 8.02 |
| 0.40 | 8.18 | 9.63 |
| 0.50 | 8.72 | 11.27 |

- 最大值在 $p_1=\alpha_0$：$A(\alpha_0)$ 最小，$\Phi^{-1}(1-A)$ 最大，所需信息量最大。
- 反正态的最大值更大：在 $\alpha_0$ 处它的 $A$ 更小（0.0059 对 Fisher 的 0.0174），要补的信息更多。
- 但在小 $p_1$ 处，反正态的 $A$ 更大，所需样本量反而更小；两条曲线在中段交叉。

具体到每组样本量，取 $\sigma=1$、$\theta_a=0.3$：

- $p_1=\alpha_0=0.50$ 时，Fisher 需 $n_2=193.7$，反正态需 $n_2=250.4$；
- $p_1=0.05$ 时，Fisher 需 $n_2=70.4$，反正态需 $n_2=65.2$。

> **实践含义**：如果你预计期中 $p_1$ 会很大（接近无效界），反正态的样本量代价更高；如果预计 $p_1$ 会很小，反正态更省。若不想在 $p_1$ 大时被迫大幅加样本，可以把 $\alpha_0$ 提前，或给 $n_2$ 设上限。

### 7.3.3　滋扰参数与「保证概率」

式 (7.5) 需要 $\sigma^2$。若期中样本量足够大，用 $\hat\sigma_1^2$ 代入可得近似目标 CP。原书提醒：若希望「以某个预先给定的概率达到目标 CP」，应对 $\sigma^2$ 取**单侧置信上限**（Kieser & Wassmer, 1997），但这通常会增大样本量。实务中更常见的是用点估计并承认 CP 只是近似。

## 7.4　CP 里的 $\theta$ 取什么？

这是本章的核心争议。原书讨论四种做法：最小临床相关效应、期中估计、贝叶斯后验均值、贝叶斯预测效能。

### 7.4.1　最小临床相关效应 $\theta_{\min}$

若存在一个「低于它就不值得继续开发」的效应 $\theta_{\min}$，可用 $\theta_a=\theta_{\min}$ 计算 CP 与样本量。这样保证：只要真实 $\theta\ge\theta_{\min}$，第二阶段结束时的条件拒绝概率至少为 $\mathrm{cp}$。

优点：
- **可预先写进方案**，不依赖期中数据；
- 解释清楚：不是预测真实效应，而是「值得追求的效应下，继续的胜算」。

局限：
- 总样本量的无条件功效达到 90%，**不保证**期中 CP 也达到 90%。图 7.1 的曲线就是例子：即使总功效 90%，期中 $p_1$ 较大时 CP 可以低得多。
- $\theta_{\min}$ 可能随外部证据变化；原书允许在期中结合专家意见更新，但更新规则应尽量预先说明。

### 7.4.2　期中估计 $\hat\theta_1$ 与截断 (7.6)

最直觉的做法：用 $\hat\theta_1$ 作为 $\theta_a$。由于 CP 只对正效应有定义，取

\[
\hat\theta_1^+=\max\{\hat\theta_1,0\}.
\]

直接代入 (7.4) 会在 $\hat\theta_1^+\approx0$ 时给出无穷大样本量，因此原书建议截断：

\[
\boxed{
\hat{\mathcal I}_2
=\max\left\{
\mathcal I_{2,\min},
\min\left\{
\mathcal I_{2,\max},
\frac{\big(\Phi^{-1}(\mathrm{cp})+\Phi^{-1}(1-A(p_1))\big)^2}
{(\hat\theta_1^+)^2}
\right\}
\right\}
}
\tag{7.6}
\]

其中 $\mathcal I_{2,\min},\mathcal I_{2,\max}$ 对应最小、最大第二阶段样本量。

问题：
- **$\hat\theta_1$ 接近 0 时样本量爆炸**。在原假设下或效应很小时，$\hat\theta_1^+$ 接近 0 的概率不小，期望样本量会很大（Jennison & Turnbull, 2003; Tsiatis & Mehta, 2003）。
- **$\hat\theta_1$ 的分布向左偏**。Bauer & König (2006) 指出，CP 的中位无偏估计低于其均值，平均而言 CP 被低估，于是样本量被高估。这为「自适应样本量调整效率不高」提供了另一种解释。
- **用初始效应更稳定，但系统性偏差**：真实效应很少正好等于初始假定，所以样本量会系统性偏大或偏小。

原书列出的缓解办法：
1. 给 $\mathcal I_{2,\max}$ 设一个现实的上限；
2. 通过 $\alpha_0$ 避免在 $p_1$ 很大时继续；
3. 给 $\theta_a$ 设下界 $\theta_{a,\min}$；
4. 用偏倚校正的估计代替 MLE（Coburger & Wassmer, 2003），减少极端小值。

### 7.4.3　贝叶斯后验均值

若有先验信息（历史试验、预试验），可设正态先验 $\theta\sim N(\theta_0,1/\mathcal I_0)$。结合期中估计 $\hat\theta_1\sim N(\theta,1/\mathcal I_1)$，后验均值为

\[
\boxed{
\hat\theta_{\pi_0}
=\theta_0\frac{\mathcal I_0}{\mathcal I_0+\mathcal I_1}
+\hat\theta_1\frac{\mathcal I_1}{\mathcal I_0+\mathcal I_1}
}
\tag{7.7}
\]

后验方差为 $(\mathcal I_0+\mathcal I_1)^{-1}$。$\mathcal I_0$ 越大，后验均值越靠近先验均值；$\mathcal I_0\to0$ 时退化为期中估计。

把 $\hat\theta_{\pi_0}$ 代入 (7.2) 得

\[
\begin{aligned}
\mathrm{CP}_{\hat\theta_{\pi_0}}
&=1-\Phi\Big(\Phi^{-1}\big(1-A(p_1)\big)
-\hat\theta_{\pi_0}\sqrt{\mathcal I_2}\Big)\\
&=1-\Phi\Big(\Phi^{-1}\big(1-A(p_1)\big)
-\frac{\theta_0\mathcal I_0+\hat\theta_1\mathcal I_1}
{\mathcal I_0+\mathcal I_1}\sqrt{\mathcal I_2}\Big).
\end{aligned}
\tag{7.8}
\]

样本量公式与 (7.6) 同形，只把 $\hat\theta_1^+$ 换成 $\hat\theta_{\pi_0}^+=\max\{\hat\theta_{\pi_0},0\}$。

**数值例**（教学构造）：$\theta_0=0.20$，$\mathcal I_0=10$，$\hat\theta_1=0.30$，$\mathcal I_1=20$，则

\[
\hat\theta_{\pi_0}
=0.20\times\frac{10}{30}+0.30\times\frac{20}{30}
=0.2667.
\]

对应 $p_1=1-\Phi(0.30\sqrt{20})=0.0899$，$A(p_1)=0.1202$。取 $\mathcal I_2=20$：

- 用期中估计：$\mathrm{CP}=0.567$；
- 用后验均值：$\mathrm{CP}=0.508$。

后验均值把 CP 向「先验与数据的折中」拉，因而更保守。这个例子也说明：**先验不是免费的**；$\mathcal I_0$ 的选择会实质改变样本量与决策。

### 7.4.4　贝叶斯预测检验效能

后验均值只用了后验的**位置**，没有用后验的**不确定性**。预测检验效能把 $\theta$ 的不确定性积分掉。

设先验密度 $\pi_0(\theta)$，给定期中数据后的后验密度为

\[
\pi_1(\theta\mid\hat\theta_1)
=\frac{\pi_0(\theta)\,
\phi\big((\hat\theta_1-\theta)\sqrt{\mathcal I_1}\big)}
{\int_{-\infty}^{\infty}\pi_0(\theta')\,
\phi\big((\hat\theta_1-\theta')\sqrt{\mathcal I_1}\big)\,d\theta'}.
\]

预测检验效能定义为 CP 关于后验的平均：

\[
\mathrm{PP}_{\pi_0}(\hat\theta_1)
=\int_{-\infty}^{\infty}
\mathrm{CP}_\theta(\hat\theta_1)\,\pi_1(\theta\mid\hat\theta_1)\,d\theta.
\tag{7.9a}
\]

把 $\mathrm{CP}_\theta=\int 1_{\{z_2\ge \Phi^{-1}(1-A(p_1))\}}\phi(z_2-\theta\sqrt{\mathcal I_2})\,dz_2$ 代入并交换积分，得到

\[
\mathrm{PP}_{\pi_0}(\hat\theta_1)
=\int_{\Phi^{-1}(1-A(p_1))}^{\infty}
f(z_2\mid\hat\theta_1)\,dz_2,
\]

其中 $f(z_2\mid\hat\theta_1)$ 是「标准正态 + $\theta\sqrt{\mathcal I_2}$ 的后验」的卷积，即预测分布。

在正态先验下，后验为 $N(\hat\theta_{\pi_0},(\mathcal I_0+\mathcal I_1)^{-1})$，故

\[
z_2\mid\hat\theta_1\sim
N\left(\hat\theta_{\pi_0}\sqrt{\mathcal I_2},
1+\frac{\mathcal I_2}{\mathcal I_0+\mathcal I_1}\right).
\]

于是

\[
\boxed{
\mathrm{PP}_{\pi_0}(\hat\theta_1)
=1-\Phi\left(
\sqrt{\frac{\mathcal I_0+\mathcal I_1}
{\mathcal I_0+\mathcal I_1+\mathcal I_2}}
\big(\Phi^{-1}(1-A(p_1))-\hat\theta_{\pi_0}\sqrt{\mathcal I_2}\big)
\right)
}
\tag{7.9}
\]

与 (7.8) 相比，只多了一个因子

\[
\sqrt{\frac{\mathcal I_0+\mathcal I_1}
{\mathcal I_0+\mathcal I_1+\mathcal I_2}}<1.
\]

这个因子把正态 cdf 的自变量向 0 收缩，因此 **PP 总比同参数的 CP 更接近 0.50**。

取平坦先验 $\mathcal I_0=0$，得到

\[
\boxed{
\mathrm{PP}_{\pi_0}(\hat\theta_1)
=1-\Phi\left(
\sqrt{\frac{\mathcal I_1}{\mathcal I_1+\mathcal I_2}}
\big(\Phi^{-1}(1-A(p_1))-\hat\theta_1\sqrt{\mathcal I_2}\big)
\right)
}
\tag{7.9b}
\]

等价地，令 $v_2=\mathcal I_2/(\mathcal I_0+\mathcal I_1+\mathcal I_2)$：

\[
\boxed{
\mathrm{PP}_{\pi_0}(\hat\theta_1)
=\Phi\left(
\sqrt{1-v_2}\,\Phi^{-1}(A(p_1))
+\sqrt{v_2}\,\hat\theta_{\pi_0}\sqrt{\mathcal I_0+\mathcal I_1}
\right)
}
\tag{7.10}
\]

**非单调性与上界**。式 (7.10) 中 $v_2$ 随 $\mathcal I_2$ 递增。令

\[
a=\Phi^{-1}(A(p_1)),\qquad
b=\hat\theta_{\pi_0}\sqrt{\mathcal I_0+\mathcal I_1}.
\]

若 $a>0$ 且 $b>0$，由 Cauchy 不等式，

\[
\max_{\mathcal I_2\ge0}\mathrm{PP}
=\Phi\big(\sqrt{a^2+b^2}\big),
\qquad
v_{2,\max}=\frac{b^2}{a^2+b^2}.
\tag{7.10a}
\]

若 $a\le0$ 或 $b\le0$，最大值在端点：

\[
\max_{\mathcal I_2\ge0}\mathrm{PP}
=\Phi\big(\max\{a,b\}\big).
\tag{7.10b}
\]

- $a>0$ 意味着 $A(p_1)>0.50$，即期中观测到相当大的效应；通常只需很少的额外信息就能显著，因此 $v_{2,\max}$ 往往接近 1。
- 若最大值仍低于目标 $\mathrm{pp}$，则无论加多少样本都达不到目标，最合理的做法是无效停止。
- 非单调性只在 $a>0,b>0$ 时出现；原书指出这在自适应设计中通常不构成问题，但在非自适应（权重不冻结）情形下，非单调性可能出现在较小且合理的 $v_2$，需要警惕（Dallow & Fina, 2011）。

**图 7.3 的数值**（平坦先验，$u_{1-c}=1.645$，无早期停止，$\mathcal I_1=25$）：

| $\hat\theta_1$ | $p_1$ | 最大 PP | 取最大处 $v_2$ | PP($v_2=0.5$) | PP($v_2=0.9$) |
|---:|---:|---:|---:|---:|---:|
| 0.50 | 0.0062 | 0.994 | 0.995 | 0.971 | 0.992 |
| 0.35 | 0.0401 | 0.960 | 1.000 | 0.797 | 0.930 |
| 0.20 | 0.1587 | 0.841 | 1.000 | 0.409 | 0.702 |
| 0.07 | 0.3632 | 0.637 | 1.000 | 0.125 | 0.385 |

读图要点：
- $\hat\theta_1=0.50$ 时 $a=\Phi^{-1}(A(p_1))>0$，确有内部最大值，位置在 $v_2\approx0.995$；但达到 80% 其实只需要**减少**样本（$v_2$ 很小就已超过 80%），所以这个局部极大值没有实际危害。
- $\hat\theta_1=0.35$ 时，$v_2=0.5$ 即 $\mathcal I_1=\mathcal I_2$ 已给出约 80% 的 PP。
- $\hat\theta_1=0.20$ 时，要达到 80% 需 $v_2$ 非常接近 1；样本量代价巨大。
- $\hat\theta_1=0.07$ 时最大 PP 只有约 64%，目标 80% 无法达到，应停止。

### 7.4.5　讨论：条件操作特征与整体设计评价

原书建议把 CP 画成**条件操作特征**（conditional operating characteristics）：横轴 $\theta$，纵轴 CP，多条曲线对应不同 $p_1$ 或不同设计。再加一条期中数据的**似然函数**，就能同时看到：
- 哪些 $\theta$ 与当前数据相容（似然高）；
- 在这些 $\theta$ 下继续的 CP 是多少；
- 目标 CP（如 80%）落在哪些 $\theta$ 区间。

图 7.4 是本章标准反正态设计在 $\mathcal I_1=20$、$\hat\theta_1=0.30$ 处的例子：
- $p_1=0.0899$；
- $\mathrm{CP}_{0.30}=56.6\%$；
- 平坦先验 PP $=54.7\%$，只比 CP 低 1.9 个百分点（收缩不大）；
- 似然峰值在 $\theta=0.30$，但 80% CP 出现在似然仍相当高的参数处。

原书的结论不是「应该加样本」，而是「是否加样本并不显然」：如果 80% CP 对应的 $\theta$ 在临床上合理、似然也不低，加样本有依据；如果只有远离数据的 $\theta$ 才能达到 80%，加样本只是追逐一个不现实的假设。

**效率批评**。Jennison & Turnbull (2003)、Tsiatis & Mehta (2003) 指出：在给定的整体功效曲线与最大样本量下，经典成组序贯设计常常在期望样本量上优于数据驱动的自适应设计。原书的回应是：
1. 仍要评价整体设计特征（功效、期望样本量、最大样本量），多数重估规则需要模拟；
2. 若只允许增加样本，整体功效会提高，但代价是样本量增大；
3. 「希望区」（promising zone; Mehta & Pocock, 2011）只对有前景的期中效应加样本，可保留传统分析；但 Jennison & Turnbull (2015) 指出其效率可改进，且一般水平控制仍需组合检验；
4. 第 8 章将在「控制条件效能与整体水平」下最小化期望样本量，得到不同的最优条件错误函数与样本量规则。

> **一个容易被忽略的点**：使用组合检验或 CRP 原则时，实际选定的样本量**不必**遵循预先写死的规则。这是灵活性，也是监管沟通的负担：方案必须预先说明**调整的类型**（例如「允许基于 CP 增加或减少第二阶段样本量」），但不一定需要把每个 $p_1$ 对应的 $n_2$ 都列成表。

## 7.5　案例研究：MUSEC 试验

MUSEC（MUltiple Sclerosis and Extract of Cannabis，NCT00552604）是一项 III 期试验，研究标准化口服大麻提取物（CE）对多发性硬化患者肌肉僵硬与疼痛的缓解。主要终点是 11 点类别评定量表（CRS）从基线到 12 周的变化；这里分析的是「缓解」（CRS 0–3 分）的比例。

### 7.5.1　设计与初始样本量

历史数据：CE 组缓解率 42%，安慰剂组 27%。用 Fisher 精确检验比较两个比例，双侧 5%、功效 80%，每组需 170 例可评估患者。按 15% 脱落率调整：

\[
n_{\text{每组}}=\frac{170}{0.85}=200,
\qquad
N_{\text{总}}=400.
\]

> **复算**：用精确枚举（不是模拟）计算 170/arm 的 Fisher 检验功效为 **80.19%**，与书中 rpact 模拟的 80.2% 一致；169/arm（总 338）为 **79.87%**，确实略低于 80%。

设计：
- 前 200 例完成 12 周治疗后做一次非盲期中分析；
- 早期优效停止用 O'Brien–Fleming 边界；
- 第二阶段样本量基于 CP 重估；
- 用**等权重反正态组合**调整（$w_1=w_2=1/\sqrt2$）。

### 7.5.2　期中分析与决策

期中时，CE 组 101 例、安慰剂组 97 例完成治疗；缓解人数分别为 27 与 12：

\[
\hat\pi_1=\frac{27}{101}=26.7\%,
\qquad
\hat\pi_2=\frac{12}{97}=12.4\%.
\]

Fisher 精确检验单侧

\[
p_1=0.0086.
\]

两阶段 OBF 边界（$t_1=0.5$，单侧 $\alpha=0.025$）复算：
- 末阶段临界值 $C=1.9774$（书中 1.977）；
- 第一阶段名义水平 $\alpha_1=1-\Phi(C/\sqrt{0.5})=0.00258$（书中 0.0026）。

$p_1=0.0086>\alpha_1$，所以**没有**提前拒绝，但已经很接近。

期中时已有 250 例随机入组。以观察到的率（26.7% vs 12.4%）为真值，计算剩余 100 例（每组 50）的条件效能：

\[
\mathrm{CP}\approx92.2\%.
\]

若坚持原计划 400 例（剩余 300 例，每组 150），CP 超过 98%。iDMC 据此建议把总样本量从 400 **减到** 300。

> **为什么减少也合法**：条件错误函数/组合检验只要求第二阶段统计量在给定 $D_1$ 后条件均匀；$n_2$ 是设计选择，可以小于原计划。水平不受影响。争议在操作与伦理，不在数学。

### 7.5.3　最终分析与数字核对

最终分析时，CE 组 143 例、安慰剂组 134 例完成治疗（略低于 300 的目标，因入组与脱落）。总缓解：

\[
\text{CE: }\frac{42}{143}=29.4\%,
\qquad
\text{安慰剂: }\frac{21}{134}=15.7\%.
\]

第二阶段（新增患者）：

\[
\text{CE: }\frac{15}{42}=35.7\%,
\qquad
\text{安慰剂: }\frac{9}{37}=24.3\%.
\]

第二阶段 Fisher 精确检验单侧

\[
p_2=0.1971.
\]

反正态组合统计量（等权）：

\[
Z_{\text{comb}}
=\frac{\Phi^{-1}(1-p_1)+\Phi^{-1}(1-p_2)}{\sqrt2}
=\frac{2.382+0.852}{\sqrt2}
=2.286.
\]

最终边界 $1.977$，故 $2.286>1.977$，拒绝 $H_0$。

**条件拒绝概率**（CRP）：

\[
\mathrm{CRP}
=1-\Phi\left(
\frac{C-z_1/\sqrt2}{1/\sqrt2}
\right)
=0.3387.
\]

含义：在期中数据固定后，第二阶段只要给出 $p_2\le0.3387$ 就能整体显著。实际 $p_2=0.1971<0.3387$，所以最终拒绝。这个数与 7.1 节的 CP 是同一族概念：CRP 是「临界 $p_2$ 阈值」，CP 是「在假定 $\theta$ 下超过该阈值的概率」。

> **复算差异**：用正态近似（未合并方差）算 CP 得 **92.3%**，与书中 rpact 的 92.2% 一致；若第二阶段也用 Fisher 精确 $p$ 值做精确枚举，CP 只有 **88.6%**。差值是离散检验的保守性：Fisher 的 $p$ 值只能取离散值，实际拒绝概率低于名义水平。原书也提醒，两阶段都用 Fisher 精确检验时，整体检验会相当保守（例如 $\pi_1=\pi_2=0.27$ 时经验 I 类错误约 1.41%），并说明 MUSEC 最终接受的是渐近检验。

### 7.5.4　解释与争议

- **对照组率上升、效应量下降**：第一阶段对照 12.4%，第二阶段 24.3%；CE 从 26.7% 到 35.7%。效应差从 14.3 个百分点降到 11.4 个百分点。第二阶段样本少，阶段间交互检验不显著；也可能与第一阶段重症患者较多有关。
- **治疗-阶段交互**：原书提醒，这类交互可能提示时间趋势或研究者偏倚。它不是自适应设计特有的，但期中分析会让它更显眼。
- **减少样本量的争议**：指南通常鼓励增加、不鼓励减少。若最终未拒绝，统计师可能因「减了样本」被指责。MUSEC 的减量有三条理由：(i) CP 在 300 例时已 >90%；(ii) 安全性不是主要顾虑，不需要更大的安全性样本；(iii) 成本与时间。
- **替代方案**：也可以保持 400 例、在 300 例处**加一次期中查看**（条件错误方法允许），但方案未预先规定，监管要求预先说明调整类型，所以未这样做。

### 7.5.5　rpact 的角色

原书用 rpact 演示：
- `getSimulationRates(..., normalApproximation = FALSE)` 验证样本量：170/arm 约 80.2%，总 338 例 <80%；
- `getAnalysisResults(..., nPlanned = 100)` 给出 CP 92.2%、CRP 0.3387；
- 最终分析去掉 `nPlanned`，输出最终 $p$ 值、置信区间、中位无偏估计（第 9 章）。

本机未安装 rpact，以上 rpact 输出只作转录；数值用 base R + `mvtnorm` 重算，并用精确枚举核对。书中 rpact 输出以图片呈现，部分图片的替代文本是无关的流程图/化学结构（见「原书问题记录」），无法逐行核对界面文字。

## 7.6　四种参数选择怎么选：一张对照表

| 做法 | 需要预先指定 | 优点 | 主要风险 | 适用场景 |
|---|---|---|---|---|
| 最小临床相关效应 $\theta_{\min}$ | $\theta_{\min}$、目标 CP | 稳定、可解释、可写进方案 | 真实效应低于 $\theta_{\min}$ 时 CP 低；不保证期中 CP | 效应范围清楚、以临床意义为主 |
| 期中估计 $\hat\theta_1^+$ | 截断 $I_{2,\min},I_{2,\max}$ | 直观、利用数据 | $\hat\theta_1\approx0$ 时样本量爆炸；分布左偏导致平均高估 | 期中样本量大、效应较稳定 |
| 后验均值 $\hat\theta_{\pi_0}$ | 先验 $\theta_0,\mathcal I_0$ | 在初始与期中之间折中 | 先验选择主观；先验与数据冲突时误导 | 有可靠历史/预试验信息 |
| 预测效能 PP | 先验、目标 PP | 计入后验不确定性；更稳健 | 非单调、上界 <1；目标可能达不到 | 不确定性大、需要稳健规划 |

**一条实用建议**：不要只报告一个 CP 数值。至少给出：
1. 在 $\theta_{\min}$、$\hat\theta_1$、后验均值三个点的 CP；
2. 一条 CP 随 $\theta$ 变化的曲线；
3. 期中数据的似然函数；
4. 目标 CP 对应的 $\theta$ 区间，以及该区间是否在临床上合理。

这样 iDMC 看到的是「在哪些值得追求的效应下继续有意义」，而不是「一个被假定的 $\theta$ 算出来的漂亮数字」。

## 案例 7.1　一个两阶段重估的教学构造

> **教学构造，非原书数据。** 设计取本章标准反正态：单侧 $\alpha=0.05$，$\alpha_0=0.50$，$\alpha_1=0.0233$，$u_{1-c}=1.779$，$w_1=w_2$。第一阶段信息量 $\mathcal I_1=20$（$\sigma=1$ 时每组 $n_1=40$），期中 $\hat\theta_1=0.30$。

**第一步：期中 $p$ 值与条件错误。**

记 $u=\Phi^{-1}(1-p_1)$。先算期中 $p$ 值：

\[
p_1=1-\Phi(0.30\sqrt{20})=0.0899,
\qquad
u=\Phi^{-1}(0.9101)=1.341.
\]

再由反正态条件错误函数（$w_1=w_2=1/\sqrt2$、$u_{1-c}=1.779$）：

\[
A(p_1)=1-\Phi\left(\frac{1.779-w_1u}{w_2}\right)
=1-\Phi(\sqrt2\cdot1.779-u)
=1-\Phi(1.175)=0.120.
\]

这个值在继续域内（$\alpha_1=0.0233<A<0.50$），可直接用于条件效能与样本量计算。

**第二步：计划 $\mathcal I_2=20$ 下的 CP 与 PP。**

\[
\mathrm{CP}_{0.30}
=1-\Phi\big(\Phi^{-1}(0.8798)-0.30\sqrt{20}\big)
=0.567,
\]

\[
\mathrm{PP}_{\text{flat}}
=1-\Phi\left(\sqrt{\frac{20}{40}}
\big(\Phi^{-1}(0.8798)-0.30\sqrt{20}\big)\right)
=0.547.
\]

**第三步：目标 CP 80%，重估 $\mathcal I_2$。**

\[
\mathcal I_2
=\frac{\big(\Phi^{-1}(0.80)+\Phi^{-1}(0.8798)\big)^2}{0.30^2}
=\frac{(0.842+1.174)^2}{0.09}
=45.1,
\]

每组 $n_2=2\mathcal I_2=90.3$。相对原计划每组 40 例，需要增加到约 90 例。

**第四步：若目标改为 PP 80%，需要多少？** 平坦先验下解

\[
\Phi\left(\sqrt{1-v_2}(-1.174)+\sqrt{v_2}(0.30\sqrt{20})\right)=0.80
\]

得 $v_2\approx0.8757$，即

\[
\mathcal I_2=\frac{v_2}{1-v_2}\mathcal I_1
\approx\frac{0.8757}{0.1243}\times20
=140.9,
\]

每组 $n_2\approx281.8$。PP 目标比 CP 目标昂贵得多，因为它把「$\theta$ 不确定」也纳入要求。

**第五步：若用 $\theta_a=0.20$ 计算 CP 80% 目标。**

\[
\mathcal I_2=\frac{(0.842+1.174)^2}{0.04}=101.6,
\]

每组 $n_2=203.2$。同一期中数据，假定效应从 0.30 降到 0.20，所需样本量翻倍多。这就是 7.4 节反复强调的「$\theta$ 的选择决定一切」。

## 交互演示

### 教程图 7.1　条件检验效能曲线（原书图 7.1 的重新绘制）

```html
<div class="viz" data-viz id="viz-07-cp">
  <div class="viz-head">
    <p class="viz-title">教程图 7.1　Fisher 与反正态的条件检验效能</p>
    <p class="viz-sub">横轴第一阶段 $p_1$，纵轴 $\mathrm{CP}_{\theta^*}$。两种设计取相同的 $\alpha_1$ 与 $\alpha_0$，曲线在 $p_1$ 大时分离。拖动 $\alpha$、$\alpha_0$ 与平移量 $\theta\sqrt{\mathcal I_2}$。教学重绘，基于式 (7.2) 与 7.1.2 节，非原书图。</p>
  </div>
  <div class="viz-body">
    <div class="viz-controls">
      <div class="ctl"><label for="v7c-alpha">显著性水平 α</label><input type="range" id="v7c-alpha" min="0.01" max="0.10" step="0.005" value="0.05"><output id="v7c-alpha-val">0.050</output></div>
      <div class="ctl"><label for="v7c-a0">无效界 α₀</label><input type="range" id="v7c-a0" min="0.20" max="0.80" step="0.05" value="0.50"><output id="v7c-a0-val">0.50</output></div>
      <div class="ctl"><label for="v7c-shift">平移量 θ√I₂</label><input type="range" id="v7c-shift" min="0" max="3.5" step="0.001" value="2.069"><output id="v7c-shift-val">2.069</output></div>
    </div>
    <div id="v7-cp" class="chart-scroll"></div>
    <div class="viz-readout prose" id="v7c-readout"></div>
    <div class="viz-legend">
      <span class="item"><span class="swatch" style="background:var(--series-1)"></span>Fisher 乘积</span>
      <span class="item"><span class="swatch" style="background:var(--series-2)"></span>反正态组合</span>
    </div>
  </div>
</div>
<script>
(function () {
  function init() {
    var host = document.getElementById("v7-cp");
    if (!host || !window.GSDesign) return;
    var G = window.GSDesign, pn = G.pnorm, qn = G.qnorm;
    var aEl = document.getElementById("v7c-alpha");
    var bEl = document.getElementById("v7c-a0");
    var sEl = document.getElementById("v7c-shift");
    var aOut = document.getElementById("v7c-alpha-val");
    var bOut = document.getElementById("v7c-a0-val");
    var sOut = document.getElementById("v7c-shift-val");
    var read = document.getElementById("v7c-readout");

    function chi2q4(p) {
      var lo = 0, hi = 80, i, m, cdf;
      for (i = 0; i < 80; i++) {
        m = (lo + hi) / 2;
        cdf = 1 - Math.exp(-m / 2) * (1 + m / 2);
        if (cdf < p) lo = m; else hi = m;
      }
      return (lo + hi) / 2;
    }
    function cF(a) { return Math.exp(-chi2q4(1 - a) / 2); }
    function alpha1F(a, a0) {
      var c = cF(a);
      if (a0 >= 1 - 1e-12) return c;
      var lo = c * (1 + 1e-10), hi = Math.min(a0, a) * (1 - 1e-9), i, m, f;
      for (i = 0; i < 80; i++) {
        m = (lo + hi) / 2;
        f = m + c * (Math.log(a0) - Math.log(m)) - a;
        if (f < 0) lo = m; else hi = m;
      }
      return (lo + hi) / 2;
    }
    function cIN(a, a0, a1) {
      var w = 1 / Math.SQRT2;
      function f(c) {
        var uz = qn(1 - c), n = 160, h = (a0 - a1) / n, s = 0, j, p, A;
        for (j = 0; j <= n; j++) {
          p = a1 + j * h;
          A = 1 - pn((uz - w * qn(1 - p)) / w);
          s += (j === 0 || j === n ? 1 : (j % 2 ? 4 : 2)) * A;
        }
        return a1 + s * h / 3 - a;
      }
      var lo = 1e-8, hi = a * (1 - 1e-8), i, m;
      for (i = 0; i < 80; i++) {
        m = (lo + hi) / 2;
        if (f(m) < 0) lo = m; else hi = m;
      }
      return (lo + hi) / 2;
    }
    function Araw(p, c) {
      var w = 1 / Math.SQRT2;
      return 1 - pn((qn(1 - c) - w * qn(1 - p)) / w);
    }

    function draw() {
      var a = +aEl.value, a0 = +bEl.value, shift = +sEl.value;
      aOut.textContent = a.toFixed(3);
      bOut.textContent = a0.toFixed(2);
      sOut.textContent = shift.toFixed(3);
      if (a0 <= a + 0.02) { a0 = a + 0.02; bEl.value = a0; bOut.textContent = a0.toFixed(2); }
      var c = cF(a), a1 = alpha1F(a, a0), cin = cIN(a, a0, a1);
      var chart = new G.Chart(host, {
        height: 360, xDomain: [0, a0], yDomain: [0, 1],
        margin: { top: 16, right: 20, bottom: 44, left: 72 },
        xLabel: "第一阶段 p 值 p₁", yLabel: "CPθ*(p₁)",
        xTicks: 5, yTicks: 5,
        xFormat: function (v) { return v.toFixed(2); },
        yFormat: function (v) { return v.toFixed(2); }
      });
      chart.setScales([0, a0], [0, 1]).axes();

      var fpts = [[a1, 1], [a1 + 1e-5, Math.min(1, c / (a1 + 1e-5))]];
      var i, p, AF, AI;
      for (i = 1; i <= 200; i++) {
        p = a1 + (a0 - a1) * i / 200;
        fpts.push([p, 1 - pn(qn(1 - Math.min(1, c / p)) - shift)]);
      }
      chart.line(fpts, { color: "var(--series-1)", width: 2.4 });

      var ipts = [[a1, 1], [a1 + 1e-5, 1 - pn(qn(1 - Araw(a1 + 1e-5, cin)) - shift)]];
      for (i = 1; i <= 200; i++) {
        p = a1 + (a0 - a1) * i / 200;
        ipts.push([p, 1 - pn(qn(1 - Araw(p, cin)) - shift)]);
      }
      chart.line(ipts, { color: "var(--series-2)", width: 2.4, dash: "7 4" });

      chart.vline(a1, { color: "var(--line-strong)", dash: "3 4" });
      chart.vline(a0, { color: "var(--line-strong)", dash: "3 4" });

      var cpF = 1 - pn(qn(1 - Math.min(1, c / a0)) - shift);
      var cpI = 1 - pn(qn(1 - Araw(a0, cin)) - shift);
      var cross = null;
      for (i = 1; i < 300; i++) {
        p = a1 + (a0 - a1) * i / 300;
        AF = 1 - pn(qn(1 - Math.min(1, c / p)) - shift);
        AI = 1 - pn(qn(1 - Araw(p, cin)) - shift);
        if (AF - AI > 0 && cross === null && p > 0.10) cross = p;
      }
      read.innerHTML = "当前 α=" + a.toFixed(3) + "，α₀=" + a0.toFixed(2) +
        "：Fisher c=" + c.toFixed(5) + "，α₁=" + a1.toFixed(4) +
        "；反正态 c=" + cin.toFixed(5) + "，u₁₋c=" + qn(1 - cin).toFixed(3) +
        "。在 p₁=α₀ 处，Fisher 的 CP=" + cpF.toFixed(3) +
        "，反正态的 CP=" + cpI.toFixed(3) +
        (cross ? "；两条曲线约在 p₁=" + cross.toFixed(3) + " 交叉。" : "。");
    }
    [aEl, bEl, sEl].forEach(function (e) { e.addEventListener("input", draw); });
    document.getElementById("viz-07-cp").__redraw = draw;
    draw();
  }
  (window.__viz = window.__viz || []).push(init);
})();
</script>
```

**这张图要看三件事**：

1. **相同 $\alpha_1$ 不等于相同形状**。Fisher 的 CP 在 $p_1$ 接近 $\alpha_0$ 时仍接近 0.5，反正态迅速掉到约 0.33。这是重尾与轻尾的差别，不是数值误差。
2. **平移量的作用**。把 $\theta\sqrt{\mathcal I_2}$ 调大，整条曲线向上移；调到 0 时，CP 就退化为「给定 $p_1$ 下第二阶段 $p$ 值低于 $A(p_1)$ 的条件概率」，在 $p_1=\alpha_0$ 处分别约 0.017（Fisher）与 0.006（反正态）。
3. **$\alpha_0$ 的作用**。把 $\alpha_0$ 拉小，曲线右端被截断，Fisher 与反正态的差距缩小；$\alpha_0$ 越大，右端的分离越明显。

### 教程图 7.2　样本量重估曲线（原书图 7.2 的重新绘制）

```html
<div class="viz" data-viz id="viz-07-ss">
  <div class="viz-head">
    <p class="viz-title">教程图 7.2　目标 CP 下的第二阶段平移量</p>
    <p class="viz-sub">纵轴为 $\mathcal I_2\theta_a^2$，由式 (7.4) 计算。最大值出现在 $p_1=\alpha_0$；反正态的最大值更大，但小 $p_1$ 处更小。拖动 $\alpha$、$\alpha_0$ 与目标 $\mathrm{cp}$。教学重绘，非原书图。</p>
  </div>
  <div class="viz-body">
    <div class="viz-controls">
      <div class="ctl"><label for="v7s-alpha">显著性水平 α</label><input type="range" id="v7s-alpha" min="0.01" max="0.10" step="0.005" value="0.05"><output id="v7s-alpha-val">0.050</output></div>
      <div class="ctl"><label for="v7s-a0">无效界 α₀</label><input type="range" id="v7s-a0" min="0.20" max="0.80" step="0.05" value="0.50"><output id="v7s-a0-val">0.50</output></div>
      <div class="ctl"><label for="v7s-cp">目标条件效能 cp</label><input type="range" id="v7s-cp" min="0.75" max="0.90" step="0.01" value="0.80"><output id="v7s-cp-val">0.80</output></div>
    </div>
    <div id="v7-ss" class="chart-scroll"></div>
    <div class="viz-readout prose" id="v7s-readout"></div>
    <div class="viz-legend">
      <span class="item"><span class="swatch" style="background:var(--series-1)"></span>Fisher 乘积</span>
      <span class="item"><span class="swatch" style="background:var(--series-2)"></span>反正态组合</span>
    </div>
  </div>
</div>
<script>
(function () {
  function init() {
    var host = document.getElementById("v7-ss");
    if (!host || !window.GSDesign) return;
    var G = window.GSDesign, pn = G.pnorm, qn = G.qnorm;
    var aEl = document.getElementById("v7s-alpha");
    var bEl = document.getElementById("v7s-a0");
    var cEl = document.getElementById("v7s-cp");
    var aOut = document.getElementById("v7s-alpha-val");
    var bOut = document.getElementById("v7s-a0-val");
    var cOut = document.getElementById("v7s-cp-val");
    var read = document.getElementById("v7s-readout");

    function chi2q4(p) {
      var lo = 0, hi = 80, i, m, cdf;
      for (i = 0; i < 80; i++) {
        m = (lo + hi) / 2;
        cdf = 1 - Math.exp(-m / 2) * (1 + m / 2);
        if (cdf < p) lo = m; else hi = m;
      }
      return (lo + hi) / 2;
    }
    function cF(a) { return Math.exp(-chi2q4(1 - a) / 2); }
    function alpha1F(a, a0) {
      var c = cF(a);
      if (a0 >= 1 - 1e-12) return c;
      var lo = c * (1 + 1e-10), hi = Math.min(a0, a) * (1 - 1e-9), i, m, f;
      for (i = 0; i < 80; i++) {
        m = (lo + hi) / 2;
        f = m + c * (Math.log(a0) - Math.log(m)) - a;
        if (f < 0) lo = m; else hi = m;
      }
      return (lo + hi) / 2;
    }
    function cIN(a, a0, a1) {
      var w = 1 / Math.SQRT2;
      function f(c) {
        var uz = qn(1 - c), n = 160, h = (a0 - a1) / n, s = 0, j, p, A;
        for (j = 0; j <= n; j++) {
          p = a1 + j * h;
          A = 1 - pn((uz - w * qn(1 - p)) / w);
          s += (j === 0 || j === n ? 1 : (j % 2 ? 4 : 2)) * A;
        }
        return a1 + s * h / 3 - a;
      }
      var lo = 1e-8, hi = a * (1 - 1e-8), i, m;
      for (i = 0; i < 80; i++) {
        m = (lo + hi) / 2;
        if (f(m) < 0) lo = m; else hi = m;
      }
      return (lo + hi) / 2;
    }
    function Araw(p, c) {
      var w = 1 / Math.SQRT2;
      return 1 - pn((qn(1 - c) - w * qn(1 - p)) / w);
    }
    function shiftSS(A, cp) {
      if (A >= cp) return 0;
      var d = qn(cp) + qn(1 - A);
      return d * d;
    }

    function draw() {
      var a = +aEl.value, a0 = +bEl.value, cp = +cEl.value;
      aOut.textContent = a.toFixed(3);
      bOut.textContent = a0.toFixed(2);
      cOut.textContent = cp.toFixed(2);
      if (a0 <= a + 0.02) { a0 = a + 0.02; bEl.value = a0; bOut.textContent = a0.toFixed(2); }
      var c = cF(a), a1 = alpha1F(a, a0), cin = cIN(a, a0, a1);
      var maxF = shiftSS(Math.min(1, c / a0), cp);
      var maxI = shiftSS(Araw(a0, cin), cp);
      var ymax = Math.max(2, Math.ceil(Math.max(maxF, maxI) * 1.15));
      var chart = new G.Chart(host, {
        height: 360, xDomain: [0, a0], yDomain: [0, ymax],
        margin: { top: 16, right: 20, bottom: 44, left: 72 },
        xLabel: "第一阶段 p 值 p₁", yLabel: "I₂θa²",
        xTicks: 5, yTicks: 5,
        xFormat: function (v) { return v.toFixed(2); },
        yFormat: function (v) { return v.toFixed(1); }
      });
      chart.setScales([0, a0], [0, ymax]).axes();

      var fpts = [], ipts = [], i, p;
      for (i = 0; i <= 220; i++) {
        p = a1 + (a0 - a1) * i / 220;
        fpts.push([p, shiftSS(Math.min(1, c / p), cp)]);
        ipts.push([p, shiftSS(Araw(p, cin), cp)]);
      }
      chart.line(fpts, { color: "var(--series-1)", width: 2.4 });
      chart.line(ipts, { color: "var(--series-2)", width: 2.4, dash: "7 4" });
      chart.vline(a1, { color: "var(--line-strong)", dash: "3 4" });
      chart.vline(a0, { color: "var(--line-strong)", dash: "3 4" });

      read.innerHTML = "当前 α=" + a.toFixed(3) + "，α₀=" + a0.toFixed(2) +
        "，目标 cp=" + cp.toFixed(2) + "：在 p₁=α₀ 处，Fisher 需 I₂θa²=" +
        maxF.toFixed(2) + "，反正态需 " + maxI.toFixed(2) +
        "；在 p₁=0.10 处分别约为 " +
        shiftSS(Math.min(1, c / 0.10), cp).toFixed(2) + " 与 " +
        shiftSS(Araw(0.10, cin), cp).toFixed(2) +
        "。曲线从 α₁ 处的 0 开始：此时 CP 已达标，不需要额外样本。";
    }
    [aEl, bEl, cEl].forEach(function (e) { e.addEventListener("input", draw); });
    document.getElementById("viz-07-ss").__redraw = draw;
    draw();
  }
  (window.__viz = window.__viz || []).push(init);
})();
</script>
```

**这张图要看三件事**：

1. **右端最大值**。$p_1$ 越接近 $\alpha_0$，$A(p_1)$ 越小，所需 $\mathcal I_2$ 越大。反正态在右端更贵，因为它的 $A$ 更小。
2. **左端谁更省**。$p_1$ 很小时，反正态的 $A$ 更大，所需样本量反而更小；两条曲线在中段交叉。实际选设计时要结合「预计期中 $p_1$ 的分布」，不能只看最大值。
3. **曲线起点的 0**。在 $p_1\le\alpha_1$ 时 CP 已经等于 1（或至少不低于目标），(7.4) 无正解，应理解为「不增加样本」，不是「样本量为零的试验」。

### 教程图 7.3　预测检验效能（原书图 7.3 的重新绘制）

```html
<div class="viz" data-viz id="viz-07-pp">
  <div class="viz-head">
    <p class="viz-title">教程图 7.3　平坦先验下的预测检验效能</p>
    <p class="viz-sub">横轴 $v_2=\mathcal I_2/(\mathcal I_1+\mathcal I_2)$，纵轴 PP。四条曲线对应不同的期中估计 $\hat\theta_1$；取 $u_{1-c}=1.645$、无早期停止、单侧 $\alpha=0.05$。拖动 $\mathcal I_1$ 观察样本量变化。教学重绘，基于式 (7.10)，非原书图。</p>
  </div>
  <div class="viz-body">
    <div class="viz-controls">
      <div class="ctl"><label for="v7p-i1">第一阶段信息量 I₁</label><input type="range" id="v7p-i1" min="10" max="60" step="1" value="25"><output id="v7p-i1-val">25</output></div>
    </div>
    <div id="v7-pp" class="chart-scroll"></div>
    <div class="viz-readout prose" id="v7p-readout"></div>
    <div class="viz-legend">
      <span class="item"><span class="swatch" style="background:var(--series-1)"></span>θ̂₁=0.50</span>
      <span class="item"><span class="swatch" style="background:var(--series-2)"></span>θ̂₁=0.35</span>
      <span class="item"><span class="swatch" style="background:var(--series-3)"></span>θ̂₁=0.20</span>
      <span class="item"><span class="swatch" style="background:var(--series-4)"></span>θ̂₁=0.07</span>
    </div>
  </div>
</div>
<script>
(function () {
  function init() {
    var host = document.getElementById("v7-pp");
    if (!host || !window.GSDesign) return;
    var G = window.GSDesign, pn = G.pnorm, qn = G.qnorm;
    var iEl = document.getElementById("v7p-i1");
    var iOut = document.getElementById("v7p-i1-val");
    var read = document.getElementById("v7p-readout");
    var thetas = [0.50, 0.35, 0.20, 0.07];
    var colors = ["var(--series-1)", "var(--series-2)", "var(--series-3)", "var(--series-4)"];
    var u0 = qn(0.95), w = 1 / Math.SQRT2;

    function A_noearly(p) {
      return 1 - pn((u0 - w * qn(1 - p)) / w);
    }

    function draw() {
      var I1 = +iEl.value;
      iOut.textContent = I1;
      var chart = new G.Chart(host, {
        height: 360, xDomain: [0, 1], yDomain: [0, 1],
        margin: { top: 16, right: 20, bottom: 44, left: 72 },
        xLabel: "v₂ = I₂/(I₁+I₂)", yLabel: "PPπ₀(θ̂₁)",
        xTicks: 5, yTicks: 5,
        xFormat: function (v) { return v.toFixed(1); },
        yFormat: function (v) { return v.toFixed(2); }
      });
      chart.setScales([0, 1], [0, 1]).axes();

      var out = [];
      thetas.forEach(function (th, k) {
        var p = 1 - pn(th * Math.sqrt(I1));
        var zA = qn(A_noearly(p));
        var b = th * Math.sqrt(I1);
        var pts = [], maxv = 0, maxp = 0, i, v, pp;
        for (i = 0; i <= 220; i++) {
          v = i / 220;
          pp = pn(Math.sqrt(1 - v) * zA + Math.sqrt(v) * b);
          pts.push([v, pp]);
          if (pp > maxp) { maxp = pp; maxv = v; }
        }
        chart.line(pts, { color: colors[k], width: 2.2, dash: k === 0 ? "" : (k === 1 ? "7 4" : (k === 2 ? "2 3" : "9 3 2 3")) });
        out.push("θ̂₁=" + th.toFixed(2) + "（p₁=" + p.toFixed(4) + "，最大 " +
          maxp.toFixed(3) + " 于 v₂=" + maxv.toFixed(3) +
          (zA > 0 ? "，有内部极大" : "，端点最大") + "）");
      });
      read.innerHTML = "当前 I₁=" + I1 + "：" + out.join("；") +
        "。只有 A(p₁)>0.5（即 Φ⁻¹(A)>0）的曲线才可能有内部极大；其余在 v₂→1 处最大。" +
        "目标 PP=0.80 对 θ̂₁=0.07 不可达。";
    }
    iEl.addEventListener("input", draw);
    document.getElementById("viz-07-pp").__redraw = draw;
    draw();
  }
  (window.__viz = window.__viz || []).push(init);
})();
</script>
```

**这张图要看三件事**：

1. **PP 总在 0 与 1 之间，且通常低于 CP**。$v_2=0$ 时 PP 等于 $A(p_1)$（不继续时的「拒绝概率」），随后随 $v_2$ 上升；$v_2\to1$ 时的极限由 $\hat\theta_1$ 决定。
2. **只有 $A(p_1)>0.5$ 才可能有内部最大值**。图中 $\hat\theta_1=0.50$ 的曲线在 $v_2\approx0.995$ 处有一个小峰；其他曲线单调上升到 $v_2=1$。
3. **目标未必可达**。$\hat\theta_1=0.07$ 时最大 PP 约 0.64，无论加多少样本都到不了 0.80；此时最合理的决策是停止，而不是继续加样本。

## 复算记录

以下为 `code/chapter-07.R` 的实际输出（R 4.6.0，`mvtnorm` 1.4.1；rpact 未安装）。完整脚本与运行方式见 `code/chapter-07.R`。

```text
== 1. 7.1 设计常数与条件检验效能 ==
  Fisher：c=0.00870，alpha1=0.0233（书中 0.00870 / 0.0233）
  反正态：固定 alpha1=0.0233、alpha0=0.50，解得 c=0.03764，u_{1-c}=1.779（书中 1.779）
  总信息量 I1+I2 的经典 z 检验功效 90% 时，theta*sqrt(I2)=2.0693

  图 7.1 条件检验效能（I1=I2，theta=theta*）：
    p1      Fisher      反正态
    0.0500  0.8710      0.8847
    0.1000  0.7612      0.7982
    0.2000  0.6399      0.6537
    0.3000  0.5690      0.5312
    0.4000  0.5202      0.4235
    0.5000  0.4836      0.3277
  两条条件效能曲线的交点：p1=0.2297

== 2. 7.2 基于条件检验效能的无效性停止 ==
  p1=alpha0=0.50 时的条件检验效能：Fisher 0.4836（书中约 0.48），反正态 0.3277（书中 0.33）
  cp0=0.40 对应的 alpha0（继续域外）：Fisher 0.8619

== 3. 7.3 基于条件检验效能的样本量修改 ==
    p1      Fisher      反正态
    0.0500  3.167       2.932
    0.1000  4.843       4.308
    0.2000  6.517       6.328
    0.3000  7.492       8.024
    0.4000  8.181       9.633
    0.5000  8.715       11.270
  最大值在 p1=alpha0=0.50：Fisher 8.715，反正态 11.270；反正态更大。
  例：sigma=1，theta_a=0.3，p1=alpha0。Fisher 每组 n2=193.7；反正态 250.4（式 7.5）

== 4. 7.4 参数值的选择、后验均值与预测检验效能 ==
  例：theta0=0.20, I0=10, theta1=0.30, I1=20 -> 后验均值 0.2667
  条件检验效能：用期中估计 0.5666；用后验均值 0.5075
  图 7.3 最大 PP：theta1=0.50 0.994（v2=0.995）；0.35 0.958；0.20 0.831；0.07 0.613
  图 7.4：p1=0.0899，CP=0.5666（书中 56.6%），PP=0.5472（书中 54.7%）

== 5. 7.5 MUSEC 案例 ==
  每组 170 例：精确枚举功效 80.19%（书中 rpact 模拟 80.2%）
  每组 169 例（总 338）：精确枚举功效 79.87%
  期中：CE 27/101=0.267，安慰剂 12/97=0.124，单侧 Fisher p1=0.0086
  OBF 精确边界：末阶段 C=1.9774（书中 1.977），第一阶段名义 alpha1=0.00258（书中 0.0026）
  第二阶段：CE 15/42=0.357，安慰剂 9/37=0.243；Fisher 单侧 p2=0.1971
  组合统计量 2.2859（书中 2.286）；CRP=0.3387（书中 0.3387）
  剩 100 例：条件效能 92.3%（书中 92.2%）；剩 300 例：99.7%（书中 >98%）
  精确枚举（第二阶段 Fisher p）：88.6%
```

**与书中数字的对照**：

| 量 | 书中 | 本脚本 | 说明 |
|---|---:|---:|---|
| Fisher $c$ / $\alpha_1$ | 0.00870 / 0.0233 | 0.00870 / 0.0233 | 一致 |
| 反正态 $u_{1-c}$ | 1.779 | 1.7787 | 一致 |
| $p_1=0.5$ 处 Fisher CP | 约 48% | 48.4% | 一致 |
| $p_1=0.5$ 处反正态 CP | 约 33% | 32.8% | 一致 |
| 图 7.2 最大值 Fisher / IN | — | 8.72 / 11.27 | 书中只给形状与大小关系 |
| 图 7.4 CP / PP | 56.6% / 54.7% | 56.66% / 54.72% | 一致 |
| MUSEC 初始功效 | 80.2% | 80.19% | 精确枚举 |
| MUSEC $\alpha_1$ | 0.0026 | 0.00258 | 四舍五入 |
| MUSEC 组合统计量 | 2.286 | 2.2859 | 一致 |
| MUSEC CRP | 0.3387 | 0.3387 | 一致 |
| MUSEC CP（剩 100 例） | 92.2% | 92.3% | 正态近似；精确 Fisher 为 88.6% |

> **关于 88.6%**：这不是算错，而是「用 Fisher 精确 $p$ 值做第二阶段检验」时的真实条件效能。离散检验的实际拒绝概率低于名义水平，所以 CP 比正态近似低。原书在 7.5 节末尾也讨论了这种保守性。

## 练习

> 先自己写，再展开答案。计算题保留三位小数即可。

<div class="exercise">
<p><strong>练习 7.1</strong>　Fisher 设计：$c=0.00870$，$\theta^*\sqrt{\mathcal I_2}=2.069$。求 $p_1=0.10$ 时的 CP。</p>
<details><summary>展开答案</summary>
<p>$A(p_1)=c/p_1=0.0870$，$\Phi^{-1}(1-A)=\Phi^{-1}(0.913)=1.359$。CP $=1-\Phi(1.359-2.069)=1-\Phi(-0.710)=\Phi(0.710)=0.761$。与表中 0.761 一致。</p>
</details>
</div>

<div class="exercise">
<p><strong>练习 7.2</strong>　反正态设计：$u_{1-c}=1.779$，$w_1=w_2=1/\sqrt2$，$p_1=0.20$。求 $A(p_1)$ 与 CP（$\theta^*\sqrt{\mathcal I_2}=2.069$）。</p>
<details><summary>展开答案</summary>
<p>$\Phi^{-1}(1-p_1)=\Phi^{-1}(0.80)=0.842$。$\Phi^{-1}(1-A)=(1.779-0.707\times0.842)/0.707=(1.779-0.595)/0.707=1.675$，故 $1-A=\Phi(1.675)=0.953$，$A=0.047$。CP $=1-\Phi(1.675-2.069)=1-\Phi(-0.394)=\Phi(0.394)=0.653$。与表中 0.654 一致（舍入）。</p>
</details>
</div>

<div class="exercise">
<p><strong>练习 7.3</strong>　证明：对固定 $\theta>0$，(7.2) 定义的 CP 关于 $p_1$ 单调递减；关于 $\theta$ 单调递增。</p>
<details><summary>展开答案</summary>
<p>CP $=1-\Phi(\Phi^{-1}(1-A(p_1))-\theta\sqrt{\mathcal I_2})$。$A(p_1)$ 递减，故 $1-A(p_1)$ 递增，$\Phi^{-1}$ 递增，内部变量递增，$\Phi$ 递增，故 CP 递减。对 $\theta$：内部变量 $-\theta\sqrt{\mathcal I_2}$ 递减，$\Phi$ 递减，故 $1-\Phi$ 递增。注意这里要求 $A$ 单调递减；Fisher 的 $c/p_1$、反正态的 (6.11)、圆形的 (6.10) 都满足。</p>
</details>
</div>

<div class="exercise">
<p><strong>练习 7.4</strong>　由 $\mathrm{cp}_0=1-\Phi(\Phi^{-1}(1-A(\alpha_0))-\theta\sqrt{\mathcal I_2})$ 推导 $\alpha_0$ 的表达式 (7.4c)。</p>
<details><summary>展开答案</summary>
<p>令 $u=\Phi^{-1}(1-\mathrm{cp}_0)$。则 $\Phi^{-1}(1-A(\alpha_0))-\theta\sqrt{\mathcal I_2}=u$，即 $\Phi^{-1}(1-A(\alpha_0))=u+\theta\sqrt{\mathcal I_2}$。于是 $1-A(\alpha_0)=\Phi(u+\theta\sqrt{\mathcal I_2})$，$A(\alpha_0)=1-\Phi(u+\theta\sqrt{\mathcal I_2})=\Phi(-u-\theta\sqrt{\mathcal I_2})=\Phi(\Phi^{-1}(\mathrm{cp}_0)-\theta\sqrt{\mathcal I_2})$。最后 $\alpha_0=A^{-1}(\cdot)$。这里用了 $1-\Phi(x)=\Phi(-x)$ 与 $-u=\Phi^{-1}(\mathrm{cp}_0)$。</p>
</details>
</div>

<div class="exercise">
<p><strong>练习 7.5</strong>　为什么在 $p_1=\alpha_0=0.5$ 处 Fisher 的 CP 约 48%，而反正态约 33%？用拒绝域形状解释。</p>
<details><summary>展开答案</summary>
<p>两者取相同的 $\alpha_1$ 与 $\alpha_0$，但条件错误函数形状不同。Fisher 的 $A(p_1)=c/p_1$ 在 $p_1$ 大时仍保留约 $0.0087/0.5=0.0174$ 的第二阶段拒绝概率，对应 $\Phi^{-1}(0.9826)=2.11$；减去平移 2.069 后 CP 约 0.48。反正态的 $A(0.5)=1-\Phi(1.779/0.707)=1-\Phi(2.516)=0.0059$，对应 $\Phi^{-1}(0.9941)=2.52$；减平移后 CP 约 0.33。直观上，Fisher 把拒绝域推到「$p_1$ 大、$p_2$ 很小」的角落（重尾），所以在大 $p_1$ 处仍有较大的条件拒绝机会；反正态的拒绝域更均匀，右端衰减快。</p>
</details>
</div>

<div class="exercise">
<p><strong>练习 7.6</strong>　$\mathrm{cp}=0.90$，$p_1=0.20$，$\theta_a=0.25$，$\sigma=1$，$\mathcal I_2=n_2/2$。用 Fisher 设计（$c=0.00870$）求每组 $n_2$。</p>
<details><summary>展开答案</summary>
<p>$A=c/0.2=0.0435$，$\Phi^{-1}(1-A)=\Phi^{-1}(0.9565)=1.713$。$\Phi^{-1}(0.90)=1.282$。$\mathcal I_2=(1.282+1.713)^2/0.25^2=2.995^2/0.0625=8.970/0.0625=143.5$。$n_2=2\sigma^2\mathcal I_2=287.0$。若用反正态，$A(0.2)=0.0471$，$\Phi^{-1}(0.9529)=1.669$，$\mathcal I_2=(2.951)^2/0.0625=139.3$，$n_2=278.6$。</p>
</details>
</div>

<div class="exercise">
<p><strong>练习 7.7</strong>　先验 $\theta_0=0.15$，$\mathcal I_0=8$；期中 $\hat\theta_1=0.32$，$\mathcal I_1=24$。求后验均值；若 $p_1=1-\Phi(0.32\sqrt{24})$，$\mathcal I_2=24$，用反正态设计（$c=0.03764$，$\alpha_1=0.0233$，$\alpha_0=0.5$）求用期中估计与用后验均值的 CP。</p>
<details><summary>展开答案</summary>
<p>后验均值 $=(0.15\times8+0.32\times24)/32=(1.2+7.68)/32=0.2775$。$p_1=1-\Phi(1.568)=0.0584$。反正态：$\Phi^{-1}(1-p_1)=1.568$，$\Phi^{-1}(1-A)=(1.779-0.707\times1.568)/0.707=(1.779-1.109)/0.707=0.948$，$A=0.1715$。CP（期中）$=1-\Phi(0.948-0.32\sqrt{24})=1-\Phi(0.948-1.568)=1-\Phi(-0.620)=0.732$。CP（后验）$=1-\Phi(0.948-0.2775\times4.899)=1-\Phi(0.948-1.359)=1-\Phi(-0.411)=0.659$。后验均值更保守。</p>
</details>
</div>

<div class="exercise">
<p><strong>练习 7.8</strong>　证明：平坦先验下，PP 在 $v_2=0$ 时等于 $A(p_1)$，并与 CP 比较。</p>
<details><summary>展开答案</summary>
<p>(7.10) 取 $v_2=0$：PP $=\Phi(\Phi^{-1}(A(p_1)))=A(p_1)$。CP 在 $\mathcal I_2=0$ 时 $=1-\Phi(\Phi^{-1}(1-A))=A$，相同。对 $v_2>0$，PP 的变量是 $\sqrt{1-v_2}\Phi^{-1}(A)+\sqrt{v_2}b$；由于它是对 $A$ 与极限 $b$ 的「加权平均」（在正态分位尺度上），PP 介于 $A$ 与 $\Phi(b)$ 之间，通常比同 $\theta$ 的 CP 更接近 0.5。</p>
</details>
</div>

<div class="exercise">
<p><strong>练习 7.9</strong>　设 $A(p_1)=0.70$，$\hat\theta_{\pi_0}\sqrt{\mathcal I_0+\mathcal I_1}=0.8$。求最大 PP 与 $v_{2,\max}$。</p>
<details><summary>展开答案</summary>
<p>$a=\Phi^{-1}(0.70)=0.524$，$b=0.8$，均大于 0。$v_{2,\max}=b^2/(a^2+b^2)=0.64/(0.275+0.64)=0.700$。最大 PP $=\Phi(\sqrt{0.915})=\Phi(0.957)=0.831$。</p>
</details>
</div>

<div class="exercise">
<p><strong>练习 7.10</strong>　MUSEC 中 $p_1=0.0086$，为什么没有提前拒绝？最终组合统计量怎么算？CRP 0.3387 的含义是什么？</p>
<details><summary>展开答案</summary>
<p>OBF 第一阶段名义水平 $\alpha_1=0.0026$，而 $p_1=0.0086>\alpha_1$，所以未达到提前拒绝。组合统计量 $Z=(\Phi^{-1}(1-0.0086)+\Phi^{-1}(1-0.1971))/\sqrt2=(2.382+0.852)/1.414=2.286$。CRP 是给定期中数据后，第二阶段为使整体显著所需的最大 $p_2$：$P(p_2\le0.3387\mid D_1)=0.3387$。实际 $p_2=0.1971<0.3387$，故拒绝。</p>
</details>
</div>

<div class="exercise">
<p><strong>练习 7.11</strong>　为什么「$p_1\ge0.50$ 就停」对 Fisher 意味着 CP 约 48%，而这可能被视为伦理问题？如果你想把 CP 阈值降到 30%，应该怎么调 $\alpha_0$？</p>
<details><summary>展开答案</summary>
<p>因为 Fisher 的条件错误函数在 $p_1$ 大时下降慢，$p_1=0.5$ 处仍有约 1.74% 的第二阶段拒绝概率，对应 CP 约 48%。在还有近一半机会成功时停止，可能剥夺患者获得有效治疗的机会，也让试验的资源投入显得浪费。若目标 CP 30%，应把 $\alpha_0$ 向右移（更靠近 1），使停止只发生在 $p_1$ 更大、CP 更低时；具体位置由 (7.4c) 反解。对 Fisher，$\mathrm{cp}_0=0.30$ 对应的 $\alpha_0$ 超出 0.5，约在 0.95 以上（本脚本在 $p_1>0.5$ 的延拓上求解），说明在 $\alpha_0=0.5$ 的 Fisher 设计下不可能把 CP 阈值压到 30%。</p>
</details>
</div>

<div class="exercise">
<p><strong>练习 7.12</strong>　比较「用期中估计 + 截断」与「用预测效能」两种重估规则，各写一个主要优点和一个主要缺点。</p>
<details><summary>展开答案</summary>
<p>期中估计 + 截断：优点是直观、直接利用数据、计算简单；缺点是 $\hat\theta_1\approx0$ 时样本量爆炸，且 $\hat\theta_1$ 分布左偏导致平均样本量高估。预测效能：优点是计入后验不确定性、对备择更稳健、不会盲目追逐极端估计；缺点是可能非单调、最大 PP 小于 1、目标可能不可达，且需要先验。实际选择取决于期中样本量、先验可信度与监管可接受性。</p>
</details>
</div>

## 英汉术语

| 英文 | 中文 | 备注 |
|---|---|---|
| conditional power (CP) | 条件检验效能 | 给定期中数据与设计下的拒绝概率 |
| unconditional power | 无条件功效 | 对期中数据平均后的功效 |
| conditional error function | 条件错误函数 | $A(p_1)$，第二阶段允许的最大 $p_2$ |
| futility stopping | 无效性停止 | 因继续价值低而停止 |
| futility boundary | 无效界 | 常用 $\alpha_0$ 表示 |
| sample size reassessment | 样本量重新评估/重估 | 根据期中数据修改 $n_2$ |
| information | 信息量 | $\mathcal I$，方差的倒数 |
| shift | 平移量 | 备择下 $z$ 分数的均值，如 $\theta\sqrt{\mathcal I_2}$ |
| minimal clinically relevant effect | 最小临床相关效应 | $\theta_{\min}$ |
| interim estimate | 期中估计 | $\hat\theta_1$ |
| shrinkage | 收缩 | 后验/预测向先验或 0.5 拉 |
| posterior mean | 后验均值 | 先验与数据的加权平均 |
| posterior variance | 后验方差 | 反映剩余不确定性 |
| predictive power (PP) | 预测检验效能 | CP 关于后验的平均 |
| predictive distribution | 预测分布 | 未来观测的边际分布 |
| flat prior | 平坦先验 | 取 $\mathcal I_0=0$ 的非正常先验 |
| conditional operating characteristics | 条件操作特征 | CP 随 $\theta$ 变化的曲线 |
| likelihood function | 似然函数 | 期中数据对 $\theta$ 的支持 |
| promising zone | 希望区 | 只对有前景的期中效应加样本 |
| conditional rejection probability (CRP) | 条件拒绝概率 | 第二阶段所需的最大 $p_2$ 阈值 |
| O'Brien–Fleming boundary | O'Brien–Fleming 边界 | 末阶段接近 $\alpha$ 的成组序贯边界 |
| inverse normal combination | 反正态组合 | $Z=w_1Z_1+w_2Z_2$ |
| frozen weights | 冻结权重 | 样本量改变后权重不变 |
| conservative test | 保守检验 | 实际水平低于名义水平 |
| treatment–stage interaction | 治疗–阶段交互 | 效应随阶段变化 |

## 易错点

1. **把 CP 当成真实效应的估计**。CP 是条件拒绝概率；其中的 $\theta$ 是假定值。报告时必须写清假定。
2. **把 CP 与无条件功效混用**。90% 的总功效不保证期中 CP 90%；期中 $p_1$ 大时 CP 可以低得多。
3. **忽略 $p_1$ 是固定的**。CP 的条件化对象是期中数据；不要再对 $p_1$ 取平均，否则就回到无条件功效。
4. **在 $\alpha_1<p_1<\alpha_0$ 之外套公式**。$p_1\le\alpha_1$ 已拒绝，$p_1\ge\alpha_0$ 已无效停止，CP 无定义或按边界约定处理。
5. **认为相同 $\alpha_1,\alpha_0$ 就有相同 CP**。Fisher 与反正态的形状不同；48% vs 33% 就是例子。
6. **把 CP 阈值直接跨设计搬运**。30% 在 Fisher 与反正态下对应不同的 $\alpha_0$；必须连同设计报告。
7. **在 $\mathrm{cp}\le A(p_1)$ 时仍解样本量公式**。此时对所有 $\mathcal I_2$ 都达标，方程无正解；应记为「不增加样本」。
8. **忘记 (7.5) 中的 $2\sigma^2$**。$\mathcal I_2=n_2/(2\sigma^2)$，反解 $n_2$ 时要乘 $2\sigma^2$。
9. **用计划的 $I_2$ 而不是实际 $I_2$ 算 CP**。样本量改了以后，CP 必须用实际信息量；但权重 $w_k$ 仍是冻结的计划值。
10. **把 $\hat\theta_1$ 直接代入而不取正部**。CP 只对正效应有定义；应用 $\hat\theta_1^+=\max\{\hat\theta_1,0\}$。
11. **忽略截断导致的期望样本量爆炸**。$\hat\theta_1\approx0$ 时 (7.6) 会给很大 $n_2$；必须设 $\mathcal I_{2,\max}$ 或其他下界。
12. **把后验均值当成「真实效应」**。它依赖先验；先验与数据冲突时，后验均值可能误导。
13. **把 PP 当成 CP 的简单修正**。PP 是后验平均，可能非单调、有上界；目标 PP 可能不可达。
14. **忘记 $v_{2,\max}$ 只在 $a>0,b>0$ 时有内部解**。其他情形最大值在端点；直接套公式会得到错误位置。
15. **把 CRP 与 CP 混为一谈**。CRP 是第二阶段所需的 $p_2$ 阈值（随机变量），CP 是在假定 $\theta$ 下超过该阈值的概率。
16. **认为减少样本量破坏 I 类错误**。组合检验/条件错误函数下水平仍受控；争议在操作、伦理与监管沟通，不在数学。
17. **忽略 Fisher 精确检验的保守性**。两阶段都用 Fisher 精确 $p$ 值时，实际水平可能明显低于名义水平；CP 也会低于正态近似。
18. **把图 7.3 的「无早期停止」与图 7.1 的「有 $\alpha_1,\alpha_0$」混淆**。图 7.3 取 $u_{1-c}=1.645$、不截断，故 $p_1=0.0062$ 仍可继续；图 7.1 在 $p_1\le0.0233$ 时已拒绝。

## 原书问题记录

1. **rpact 输出以图片呈现，替代文本与内容无关**。第 7.5 节的若干 `[FIGURE]` 替代文本是流程图、化学结构、「Use Only for Export」等，无法据此核对 rpact 的界面输出。本讲只按正文数字与公式重算，并明确标注 rpact 输出为转录。
2. **7.4.1 节把图 7.1 的虚线同时称为「通常 $z$ 检验的条件效能」**。按 (7.2) 复算，带 $\alpha_0=0.50$ 的反正态曲线在 $p_1=0.5$ 处 CP 约 33%；而通常的固定样本 $z$ 检验（总信息量、期中 50%、单侧 0.05）在 $p_1=0.5$ 处 CP 约为 $1-\Phi(\sqrt2\times1.645)=0.01$。两者并不相同。只有当没有无效界、权重与计划信息一致时，反正态组合才与通常 $z$ 检验等价。此处按原书叙述保留，但读者不应把图 7.1 的虚线与「90% 总功效的固定设计」直接等同。
3. **图 7.1 右端 CP 的取值是极限**。$p_1=\alpha_0$ 时按定义应停止，$A(\alpha_0)$ 的截断值为 0；但书中 48%/33% 显然取自 $p_1\to\alpha_0^-$ 的极限。本讲统一用未截断的 $A$ 在 $\alpha_0$ 处的值计算端点，并在正文标明「按极限理解」。
4. **「CP 低于 33%」的严格/非严格不等号**。书中文字用「低于」，而阈值推导用 $p_1\ge\alpha_0$；在连续分布下边界点概率为零，不影响水平，但方案写作时应统一为「$\le$」或「$<$」并说明边界约定。
5. **MUSEC 的 $\alpha_1=0.0026$ 与复算 $0.00258$**。差异来自四舍五入与边界定义（精确 OBF 末阶段 $C=1.9774$）。不影响结论；本讲保留书中 0.0026，并在复算记录中给出 0.00258。
6. **MUSEC 的 CP 92.2% 与精确 Fisher 枚举 88.6%**。书中 rpact 的 CP 使用渐近检验；若第二阶段也用 Fisher 精确 $p$ 值，CP 会因离散性下降。原书在 7.5 节末尾已提醒两阶段 Fisher 精确检验的保守性（$\pi_1=\pi_2=0.27$ 时经验 I 类错误约 1.41%），但正文的 92.2% 仍可能被误读为「精确检验下的 CP」。本讲明确区分。
7. **图 7.2 纵轴从 0 到 12，但 $p_1=\alpha_1$ 处公式给出 $0/0$ 型**。正确理解是「已达标，不需增加样本」，应画成 0；若机械代入 $A=1$ 会得到无穷大。本讲在复算与图中按「$\mathrm{cp}\le A$ 时取 0」处理。
8. **7.4.4 节的最大值公式分情形**。书中先给 $a>0,b>0$ 的 Cauchy 解，再给「所有其他情形」的端点解。若只记住 $v_{2,\max}$ 公式而在 $a\le0$ 时使用，会得到负的或错误的 $v_2$。本讲在 (7.10a)/(7.10b) 中显式分开。

## 复习清单

- [ ] 能写出 (7.2)，并解释每个符号的含义与取值范围。
- [ ] 能区分 CP、无条件功效、重新估计效应后的功效。
- [ ] 能说出 CP 关于 $p_1,\hat\theta_1,\theta,\mathcal I_2$ 的单调性。
- [ ] 能写出 Fisher 与反正态的 CP 显式公式。
- [ ] 能复算 $c=0.00870$、$\alpha_1=0.0233$、$u_{1-c}=1.779$、平移量 2.069。
- [ ] 能解释 $p_1=0.5$ 处 48% vs 33% 的形状原因。
- [ ] 能由 $\mathrm{cp}_0$ 反解 $\alpha_0$，并说明为什么阈值不能跨设计搬运。
- [ ] 能由 (7.4)/(7.5) 计算 $n_2$，并处理 $\mathrm{cp}\le A(p_1)$ 的情形。
- [ ] 能解释图 7.2 的最大值位置与两条曲线的交叉。
- [ ] 能写出 (7.6) 并解释 $\hat\theta_1\approx0$ 的问题。
- [ ] 能写出后验均值 (7.7) 并计算一个数值例。
- [ ] 能由正态先验推导 (7.9)/(7.10)。
- [ ] 能写出 $v_{2,\max}$ 与最大 PP，并说明非单调性条件。
- [ ] 能读懂图 7.3 的四条曲线与「目标不可达」的含义。
- [ ] 能解释图 7.4 中 CP 56.6% 与 PP 54.7% 的关系。
- [ ] 能复述 MUSEC 的设计、期中决策、最终数字。
- [ ] 能解释 CRP 0.3387 的含义，并与 CP 92.2% 区分。
- [ ] 能说明减少样本量为什么不破坏水平，以及实践争议在哪里。
- [ ] 能列出四种参数选择各一个优点与一个缺点。
- [ ] 能说出条件操作特征图应包含哪三条信息（CP 曲线、似然、目标 CP 对应的 $\theta$ 区间）。

## 下一讲预告

第 8 章把「选择 $A(p_1)$」变成一个**优化问题**：在控制条件效能与整体水平的约束下，最小化期望样本量。我们会看到，最优条件错误函数不是 Fisher、不是圆形，也不是反正态，而是一条由 Lagrange 乘子刻画的曲线；它在期中证据强时给出较大的继续概率，在证据弱时更早停止。第 8 章还会比较最优设计与经典成组序贯设计，回答第 7 章留下的效率批评。

## 自测

1. 不看笔记，写出 (7.2)，并说明如果 $\theta=0$、$\mathcal I_2\to\infty$，CP 趋向什么？为什么？
2. 在标准设计下，$p_1=0.30$ 时 Fisher 与反正态的 CP 分别是多少？如果你要在 $p_1=0.30$ 时仍保留 55% 的继续价值，应该选哪个设计？代价是什么？
3. MUSEC 的 CP 92.2% 与 CRP 0.3387 分别回答什么问题？为什么二者不是一回事？
