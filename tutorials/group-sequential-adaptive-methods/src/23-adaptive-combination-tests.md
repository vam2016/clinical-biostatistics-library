# 第 23 章　自适应组合检验

> **本讲范围**：原书第 23 章，印刷页 425–452（PDF 物理页 450–477），译本 `chapter34.html`。本章是第二版自适应设计方法的主干：先讲怎样把独立研究（或独立阶段）的 P 值合并，再讲组合检验为什么能在样本量、组数、分析次数被修改后仍精确控制 Ⅰ 类错误，最后讲试验终止后的 P 值、置信区间、点估计与重复置信区间。
>
> **一处需要先说明的复算发现**：原书 §23.4 的图 23.4 例子写 $a_1=\Phi^{-1}(0.65)$。若按正号代入，配合书中的 $b_2=\Phi^{-1}(1-0.0218)$，总体 Ⅰ 类错误是 $0.0242$，不是 $0.025$；把 $a_1$ 取为 $\Phi^{-1}(0.35)=-\Phi^{-1}(0.65)=-0.3853$，同一 $b_2$ 给出 $0.02497$。因此书中这一处漏了负号。详见问题记录 105。
>
> **另一处**：书图 23.6 的标题写「两阶段试验」，但该例是 Pampallona–Tsiatis 四次分析设计、在第 2 次分析处做自适应修改（本讲图 23.6 画的是书图 23.5 的两阶段偏倚，两者不是同一张图）。标题应为多阶段/成组序贯，见问题记录 111。

## 学习目标

读完这一讲，你应该能够：

1. 写出 Fisher 反卡方组合统计量 (23.1)，并解释为什么 $-2\log P$ 在 $\theta=0$ 下服从 $\chi^2_2$。
2. 写出反正态 (23.2) 与加权反正态 (23.3) 组合检验，说明权重为什么必须预先固定。
3. 用同一组 $P^{(1)}=0.060$、$P^{(2)}=0.055$ 算出 Fisher、反正态与最大 P 值三种整体 P 值，并解释三者为何不同。
4. 从阶段数据构造阶段 Z 值，写出 (22.1) 的增量形式，并说明它与累积 $Z_k$ 的关系。
5. 陈述条件不变性原理，证明连续响应下 $P^{(k)}\mid D(k)\sim U(0,1)$ 蕴含各阶段 P 值独立。
6. 解释离散响应的 p-clud 性质与耦合构造 $\tilde P^{(k)}=p_{j-1}+(p_j-p_{j-1})Y$，说明为什么基于原 P 值的检验仍然保守。
7. 证明 $\theta<0$ 时基于 $P^{(k)}$ 的检验 Ⅰ 类错误不超过 $\alpha$，并说明 $\theta>0$ 时只能保证功效大于 $\alpha$。
8. 在方差未知的两样本试验中，用阶段 t 统计量构造组合检验，并说明它为什么比第 18 章的方差重估程序更精确。
9. 画出并解释 P 尺度与 Z 尺度上的拒绝域；写出截断设计 (23.7)–(23.8) 及常数关系 $c_2=(\alpha-c_1)/\log(d_1/c_1)$。
10. 定义条件 Ⅰ 类错误函数 $\tilde A(p_1)$，写出 (23.9) 并验证 $\int_0^1\tilde A(p)=dp=\alpha$。
11. 用 CRP 方法处理未预期调整：给定 $N$、$n_1$ 与期中 $z_1$，计算条件错误率并给出第二阶段的检验水准。
12. 写出 Lehmacher–Wassmer 设计 (23.11)–(23.12)，证明组合统计量在 $\theta=0$ 下与原 $Z_k$ 同分布。
13. 说明方差消耗设计 (23.13) 与组合检验的关系，以及递归组合检验为什么必须预先指定阶段数。
14. 构造自适应试验终止后的分阶段排序，计算 P 值、置信区间、MLE 偏倚校正与中位无偏估计。
15. 写出 Lehmacher–Wassmer 设计的重复置信区间 (23.22) 及其中心与宽度。

## 先修检查

这一讲默认你已经掌握以下内容；不熟悉时先回到对应讲次：

- **典范联合分布**（第 03 讲）：$Z_k\sim N(\theta\sqrt{I_k},1)$，$\operatorname{Cov}(Z_{k_1},Z_{k_2})=\sqrt{I_{k_1}/I_{k_2}}$，独立增量。
- **成组序贯边界与错误消耗**（第 05、08 讲）：单侧检验、$\rho$ 族、binding futility、$I_{\max}$。
- **序贯检验后的推断**（第 09、10 讲）：分阶段排序、P 值、置信区间反演、MLE 偏倚、中位无偏估计、RCI。
- **样本量重估与组合统计量**（第 22 讲）：阶段 Z 值、计划权重、条件不变性、$\tilde Z_k$、降权、外部/内部自适应。
- **方差未知的成组序贯 t 检验**（第 15 章/第 15 讲）：t 统计量的精确联合分布不是典范分布，但阶段 t 统计量在 $\theta=0$ 下仍可构造独立 P 值。

如果只记得一句话：**组合检验不要求各阶段统计量在备择假设下有简单的联合分布；它只要求在 $\theta=0$ 下各阶段 P 值是独立均匀的。** 条件不变性原理负责提供这个性质，条件 Ⅰ 类错误函数负责把「第二阶段怎么做」与「总体 Ⅰ 类错误」分开。

---

## 23.1 合并独立研究的 P 值

### 23.1.1 为什么只讨论单侧检验

设我们要检验
$$
H_0:\theta\le 0\quad\text{对}\quad H_1:\theta>0.
$$
如果两个研究的 P 值都很小，它们可以彼此「借用强度」，合成更强的反对 $H_0$ 的证据。这个说法对双侧检验不成立：一个很小的 P 值可能来自 $\hat\theta>0$，另一个来自 $\hat\theta<0$，方向相反，不能简单相加。

**作者观点**：若确需双侧检验，应把它拆成两个单侧检验——一个检验 $\theta=0$ 对 $\theta>0$，另一个检验 $\theta=0$ 对 $\theta<0$——分别合并，再决定双侧是否拒绝。这个建议不是文字游戏：它保证了「小 P 值」的方向一致。

**教学补充**：本章所有组合检验都默认「小 P 值 = 支持 $\theta>0$」。如果实际终点是「越小越好」，先要把方向翻转，否则组合统计量的符号会反。

### 23.1.2 Fisher 反卡方方法

设 $P^{(k)}$ 是第 $k$ 个研究检验 $H_0$ 得到的 P 值，$k=1,\ldots,K$，并假设在 $\theta=0$ 下
$$
P^{(k)}\sim U(0,1),\qquad P^{(1)},\ldots,P^{(K)}\text{ 相互独立}.
$$
Fisher (1932) 的方法基于 P 值的乘积。关键恒等式是：若 $P\sim U(0,1)$，则
$$
-\log P\sim \operatorname{Exp}(1)\sim \tfrac12\chi^2_2.
$$
于是
$$
-\sum_{k=1}^K\log P^{(k)}\sim \tfrac12\chi^2_{2K},
$$
等价地，
$$
-2\log\{P^{(1)}\cdots P^{(K)}\}\sim\chi^2_{2K}.
$$
水平 $\alpha$ 的检验在
$$
-2\log\{P^{(1)}\cdots P^{(K)}\}\ge \chi^2_{2K}(\alpha)
\tag{23.1}
$$
时拒绝 $H_0$。整体 P 值是
$$
p_{\text{Fisher}}=1-F_{\chi^2_{2K}}\bigl(-2\log(P^{(1)}\cdots P^{(K)})\bigr).
$$

**例 23.1（书中的两阶段例子）** 设 $K=2$，$P^{(1)}=0.060$，$P^{(2)}=0.055$。乘积为
$$
0.060\times 0.055=0.0033.
$$
在 $\alpha=0.025$ 下，临界值为
$$
\exp\{-\chi^2_4(0.025)/2\}=0.0038.
$$
因为 $0.0033<0.0038$，拒绝 $H_0$。整体 P 值为
$$
1-F_{\chi^2_4}\bigl(-2\log 0.0033\bigr)=0.0222.
$$
两个阶段单独看都不显著（$0.060>0.025$，$0.055>0.025$），合起来却在 $0.025$ 水平显著。

**直觉**：Fisher 方法对「一个非常小的 P 值」很敏感。乘积 $P^{(1)}P^{(2)}$ 小，可能是一个因子极小，也可能是两个都不大。它并不要求两个研究证据强度相同。

### 23.1.3 反正态与加权反正态方法

令
$$
Z^{(k)}=\Phi^{-1}(1-P^{(k)}),\qquad k=1,\ldots,K.
$$
在 $\theta=0$ 下，若 $P^{(k)}$ 独立且均匀，则 $Z^{(k)}$ 独立且为标准正态。于是
$$
\frac{1}{\sqrt K}\bigl(Z^{(1)}+\cdots+Z^{(K)}\bigr)\sim N(0,1),
$$
水平 $\alpha$ 的检验在
$$
\frac{1}{\sqrt K}\bigl(Z^{(1)}+\cdots+Z^{(K)}\bigr)\ge z_\alpha
\tag{23.2}
$$
时拒绝 $H_0$。整体 P 值为 $1-\Phi\bigl((Z^{(1)}+\cdots+Z^{(K)})/\sqrt K\bigr)$。

更一般地，指定满足 $w_1^2+\cdots+w_K^2=1$ 的固定权重，在
$$
w_1Z^{(1)}+\cdots+w_KZ^{(K)}\ge z_\alpha
\tag{23.3}
$$
时拒绝。权重必须在看到 $Z^{(1)},\ldots,Z^{(K)}$ 之前固定。**这是组合检验的第一条硬规则**：看到数据后再选权重，等于把选择本身算进了检验，Ⅰ 类错误不再受控。

**例 23.2（同一组 P 值）** $P^{(1)}=0.060$ 给出 $Z^{(1)}=1.5548$，$P^{(2)}=0.055$ 给出 $Z^{(2)}=1.5982$。等权组合为
$$
\frac{1.5548+1.5982}{\sqrt2}=2.2295>1.960,
$$
整体 P 值为
$$
1-\Phi(2.2295)=0.0129.
$$
同一个例子，Fisher 给 $0.0222$，反正态给 $0.0129$。两种方法都拒绝，但证据强度不同。

**为什么权重取 $w_i\propto\sqrt{I_i}$？** 若 $Z^{(i)}\sim N(\theta\sqrt{I_i},1)$ 且相互独立，则 $\sum w_iZ^{(i)}$ 的均值是 $\theta\sum w_i\sqrt{I_i}$，方差是 $\sum w_i^2=1$。在固定 $\sum w_i^2=1$ 下最大化均值，由 Cauchy–Schwarz 得 $w_i\propto\sqrt{I_i}$。第 23.7.1 节的 Lehmacher–Wassmer 设计正是用这个权重。

### 23.1.4 最大 P 值方法

若 $P^{(1)},\ldots,P^{(K)}$ 独立且服从 $U(0,1)$，则
$$
\Pr\{\max(P^{(1)},\ldots,P^{(K)})\le \alpha^{1/K}\}
=\prod_{k=1}^K\Pr\{P^{(k)}\le\alpha^{1/K}\}
=(\alpha^{1/K})^K=\alpha.
$$
因此水平 $\alpha$ 的检验在
$$
\max(P^{(1)},\ldots,P^{(K)})\le\alpha^{1/K}
\tag{23.4}
$$
时拒绝。整体 P 值为 $(\max_k P^{(k)})^K$。

**例 23.3（同一组 P 值）** $\max(0.060,0.055)=0.060$。在 $\alpha=0.025$ 下，$\alpha^{1/2}=0.1581$，$0.060<0.1581$，拒绝；整体 P 值为 $0.060^2=0.0036$。这比 Fisher 的 $0.0222$ 和反正态的 $0.0129$ 都小。

**不要误读这个结果。** 最大 P 值法要求每个研究都达到 $\alpha^{1/K}$，在 $K=2$、$\alpha=0.025$ 时每个研究只需 $P\le0.158$。它看起来「宽松」，但要求两个都过线；Fisher 允许一个极小、另一个不太小。两者检验的是不同的证据结构，不能只说谁「更灵」。

FDA 的「两项关键试验」规则可以看成最大 P 值法的特例：若每项试验要求 $0.025$，整体水平是 $0.025^2=0.000625$。但**作者提醒**：要求两项试验的目的不只是把 $\alpha$ 压小，而是保证结果可重复、不受系统偏倚或造假影响。FDA 也允许在「一项设计良好的大型多中心试验内部」重复验证，前提是结果足够强。

### 23.1.5 三种方法的比较

**表 23.1　三种组合规则（$K$ 个独立研究，$\theta=0$ 下 $P^{(k)}\sim U(0,1)$）**

| 方法 | 统计量 | 拒绝条件 | 整体 P 值 | 特点 |
|---|---|---|---|---|
| Fisher 反卡方 | $-2\sum\log P^{(k)}$ | $\ge\chi^2_{2K}(\alpha)$ | $1-F_{\chi^2_{2K}}(\text{统计量})$ | 对单个极小 P 值敏感；不要求证据均匀 |
| 加权反正态 | $\sum w_kZ^{(k)}$ | $\ge z_\alpha$ | $1-\Phi(\sum w_kZ^{(k)})$ | 权重可反映研究质量/信息量；需预先固定 |
| 最大 P 值 | $\max_k P^{(k)}$ | $\le\alpha^{1/K}$ | $(\max_k P^{(k)})^K$ | 要求每个研究都显著；对应两项关键试验规则 |

**表 23.2　同一组 P 值的三种结果（本讲 R 复算）**

| 方法 | 统计量 | 整体 P 值 | $\alpha=0.025$ 下 |
|---|---:|---:|---|
| Fisher | $-2\log(0.0033)=11.4277$ | $0.0222$ | 拒绝 |
| 反正态 | $(1.5548+1.5982)/\sqrt2=2.2295$ | $0.0129$ | 拒绝 |
| 最大 P 值 | $\max=0.060$ | $0.0036$ | 拒绝 |

在 $K=2$ 时，最大 P 值法的整体 P 值最小，因为它要求两个研究同时过线；但这不意味着它在所有备择假设下功效最高。若真实效应只体现在一个研究，Fisher 或反正态更合适。

---

## 23.2 组合检验在自适应设计中的应用

### 23.2.1 从阶段数据到阶段 Z 值

设试验最多有 $K$ 个阶段。对第 $k$ 阶段**单独**的数据，定义 Wald Z 统计量 $Z^{(k)}$ 与相应的 Fisher 信息 $\mathcal I^{(k)}$，并令
$$
P^{(k)}=1-\Phi(Z^{(k)}).
$$
若第 $k$ 阶段数据可以直接给出 P 值（例如方差未知时的 t 尾概率），则反过来令
$$
Z^{(k)}=\Phi^{-1}(1-P^{(k)}).
$$

对生存数据等「信息跨阶段累积」的情形，用第 22 章的 (22.1)：
$$
Z^{(1)}=\frac{S_1}{\sqrt{\mathcal I_1}}=Z_1,\qquad
Z^{(k)}=\frac{S_k-S_{k-1}}{\sqrt{\mathcal I_k-\mathcal I_{k-1}}}
=\frac{Z_k\sqrt{\mathcal I_k}-Z_{k-1}\sqrt{\mathcal I_{k-1}}}{\sqrt{\mathcal I_k-\mathcal I_{k-1}}},
\quad k=2,\ldots,K,
\tag{T23.1}
$$
其中 $\mathcal I^{(k)}=\mathcal I_k-\mathcal I_{k-1}$。这个式子是第 22 章阶段 Z 值的另一种写法；它把「累积 Z 的增量」标准化成方差 1。

**关键区别**：$Z_k$ 是累积数据的 Z 值，$Z^{(k)}$ 是第 $k$ 阶段新增数据的 Z 值。组合检验用的是后者。

### 23.2.2 条件不变性原理

用 $D(k)$ 表示第 $k$ 次分析时可获得的全部信息：$Z^{(j)},P^{(j)},\mathcal I^{(j)}$（$j<k$），以及试验内外部的其他信息。第 $k$ 阶段的设计（包括样本量）可以依赖 $D(k)$，所以 $Z^{(1)},\ldots,Z^{(K)}$ 一般不独立，联合分布也可能很复杂。

但在 $\theta=0$ 下有一个关键性质。若主要响应连续，假设
$$
P^{(k)}\mid D(k)\sim U(0,1).
$$
因为这个条件分布对 $D(k)$ 的每个取值都一样，所以：
1. 无条件地 $P^{(k)}\sim U(0,1)$；
2. $P^{(k)}$ 与 $D(k)$ 独立；
3. 从而 $P^{(1)},\ldots,P^{(K)}$ 相互独立，且都服从 $U(0,1)$。

Brannath、Koenig 与 Bauer (2007) 把这条性质称为**条件不变性原理**（conditional invariance principle）。它是整个自适应组合检验的地基：只要 $\theta=0$ 下各阶段 P 值独立均匀，23.1 节的任何组合检验都可以直接搬过来，无需知道备择假设下阶段之间如何相关。

**教学补充**：条件不变性不是「阶段之间没有关系」。阶段样本量可以依赖前期数据，阶段 Z 值在备择假设下也可以相关；它只说**在原假设下**，给定历史后的阶段 P 值仍是标准均匀，因而与历史独立。这个「只在零假设下独立」的性质，刚好够控制 Ⅰ 类错误。

### 23.2.3 离散响应：p-clud 与耦合

若主要响应离散，$P^{(k)}\mid D(k)$ 不一定连续，也不一定恰好均匀。它通常**随机大于** $U(0,1)$：
$$
\Pr\{P^{(k)}\le p\mid D(k)\}\le p,\qquad 0\le p\le1,
$$
且在一个有限或可数集合 $0=p_1<p_2<\cdots$ 上取等号。Brannath、Posch 与 Bauer (2002) 称这种性质为 **p-clud**（conditionally larger than uniform）。

这时各阶段 P 值可能不独立，但可以构造一个「耦合」变量 $\tilde P^{(k)}$，使它满足
$$
\tilde P^{(k)}\le P^{(k)},\qquad \tilde P^{(k)}\mid D(k)\sim U(0,1).
$$
具体做法：若 $P^{(k)}=p_j$，令 $p_0=0$，取 $Y\sim U(0,1)$，定义
$$
\tilde P^{(k)}=p_{j-1}+(p_j-p_{j-1})Y.
\tag{T23.2}
$$
由于 $\tilde P^{(k)}$ 的条件分布对一切 $D(k)$ 都相同，$\tilde P^{(1)},\ldots,\tilde P^{(K)}$ 独立且均匀。对 $\tilde P$ 施加水平 $\alpha$ 的组合检验，Ⅰ 类错误至多 $\alpha$。又因为 $\tilde P^{(k)}\le P^{(k)}$，凡基于 $P$ 的检验拒绝的，基于 $\tilde P$ 的检验也拒绝；所以基于 $P$ 的检验只会更保守，Ⅰ 类错误仍不超过 $\alpha$。

**直觉**：离散 P 值「跳」，直接用它会让拒绝域的面积小于 $\alpha$。把每个跳点上的概率质量摊平到区间 $[p_{j-1},p_j]$，就得到一个连续的均匀变量；这个变量只会比原 P 值小，所以检验更保守而不是更激进。

### 23.2.4 $\theta<0$ 与 $\theta>0$

**当 $\theta<0$**：假设每个 $P^{(k)}\mid D(k)$ 都随机大于 $U(0,1)$。令
$$
F_k(p)=\Pr\{P^{(k)}\le p\mid D(k)\}\le p.
$$
若条件分布连续，令 $\tilde P^{(k)}=F_k(P^{(k)})$；若离散，用上一节的摊平方法。于是 $\tilde P^{(1)},\ldots,\tilde P^{(K)}$ 独立均匀，且 $\tilde P^{(k)}\le P^{(k)}$。基于 $P$ 的检验拒绝得比基于 $\tilde P$ 的检验少，所以 Ⅰ 类错误不超过 $\alpha$。这对整个复合原假设 $\theta\le0$ 都成立，不只是 $\theta=0$。

**当 $\theta>0$**：假设每个 $P^{(k)}\mid D(k)$ 都随机小于 $U(0,1)$。用同样的变换得到独立均匀的 $\tilde P^{(k)}$，但此时 $\tilde P^{(k)}\ge P^{(k)}$。基于 $\tilde P$ 的检验有 Ⅰ 类错误 $\alpha$；基于 $P$ 的检验更常拒绝，所以功效至少大于 $\alpha$。

**注意**：$\theta>0$ 时只得到「功效大于 $\alpha$」这个最低保证，不是「功效等于某个目标」。实际设计必须用模拟或精确积分评估功效曲线。**作者观点**：这是组合检验的代价——它用「零假设下精确」换取了「备择假设下不精确」。

---

## 23.3 根据方差估计修改样本量

### 23.3.1 两样本正态、方差未知

设
$$
X_{Ai}\sim N(\mu_A,\sigma^2),\qquad X_{Bi}\sim N(\mu_B,\sigma^2),
$$
$\theta=\mu_A-\mu_B$，检验 $H_0:\theta\le0$ 对 $\theta>0$，要求 Ⅰ 类错误 $\alpha$、在 $\theta=\delta$ 处功效 $1-\beta$。样本量取决于未知的 $\sigma^2$，所以研究者想根据期中方差估计调整第二阶段的样本量。

先按初始估计 $\sigma_0^2$ 算出每组总样本量 $n_0$，并令第一阶段每组 $n_1=n_0/2$。第一阶段数据给出 $\hat\theta_1$、$\hat\sigma_1^2$，检验统计量为
$$
t_1=\frac{\hat\theta_1}{\sqrt{2\hat\sigma_1^2/n_1}}.
$$
对应的 P 值是
$$
P^{(1)}=\Pr_{\theta=0}\{T_{2n_1-2}>t_1\}.
$$
然后用 $\hat\sigma_1^2$ 重新规划第二阶段，或者给定 $t_1$、假定 $\theta=\hat\theta_1$、$\sigma^2=\hat\sigma_1^2$ 去达到某个条件功效。

无论第二阶段每组样本量 $n_2$ 怎么选，第二阶段单独计算
$$
t_2=\frac{\hat\theta_2}{\sqrt{2\hat\sigma_2^2/n_2}},\qquad
P^{(2)}=\Pr_{\theta=0}\{T_{2n_2-2}>t_2\}.
$$
在 $\theta=0$ 下，$P^{(1)}$ 与 $P^{(2)}$ 是独立均匀的（第一阶段与第二阶段的数据独立，且各自的 t 统计量在零下均匀）。于是 Fisher 组合检验
$$
-2\log(P^{(1)}P^{(2)})>\chi^2_{4,1-\alpha}
$$
的 Ⅰ 类错误**恰好**等于 $\alpha$。

**与第 18 章的区别**：第 18.2.2 节的方差重估程序只近似达到 $\alpha$；组合检验是精确的。代价是它不基于充分统计量——它把两个阶段的 t 统计量当作两个独立证据合并，而不是用全部数据算一个 t。Timmesfeld、Schäfer 与 Müller (2007) 提出了一种「没有自适应时退回全体数据 t 统计量」的设计，效率略好，但程序更复杂。

### 23.3.2 加权反正态版本

把 Fisher 换成加权反正态：
$$
w_1Z^{(1)}+w_2Z^{(2)}\ge\Phi^{-1}(1-\alpha),
\tag{T23.3}
$$
其中 $Z^{(1)}=\Phi^{-1}(1-P^{(1)})$、$Z^{(2)}=\Phi^{-1}(1-P^{(2)})$，$w_1^2+w_2^2=1$。

权重可以取等权 $w_1=w_2=1/\sqrt2$（预期第二阶段样本量不变），也可以取 $w_2>w_1$（预期第二阶段会增大）。**关键是权重必须在看到第一阶段数据之前固定，看到 $\hat\sigma_1^2$ 后不能改。** 否则条件不变性被破坏，Ⅰ 类错误不再精确。

**教学补充**：这就是第 22 章「计划权重」的来历。直观上，$w_k$ 是「你在计划时打算给第 $k$ 阶段多少话语权」；样本量后来变了，话语权不跟着变，组合统计量才有已知的零分布。

---

## 23.4 两阶段组合检验的图示

### 23.4.1 P 值平面上的拒绝域

在 $\theta=0$ 下，$(P^{(1)},P^{(2)})$ 落在单位正方形 $[0,1]^2$ 上，且服从均匀分布。水平 $\alpha$ 的检验对应一个面积等于 $\alpha$ 的拒绝域 $\mathcal C$。不同组合检验的差别，就是 $\mathcal C$ 的形状不同。

Fisher 检验 (23.1) 在 $K=2$ 时是
$$
P^{(1)}P^{(2)}\le c_\alpha=\exp\{-\tfrac12\chi^2_4(\alpha)\}.
\tag{23.5}
$$
边界是双曲线 $P^{(2)}=c_\alpha/P^{(1)}$。

加权反正态检验 (23.3) 是
$$
w_1\Phi^{-1}(1-P^{(1)})+w_2\Phi^{-1}(1-P^{(2)})\ge z_\alpha.
\tag{23.6}
$$
边界是一条直线（在 $\Phi^{-1}$ 尺度上），在 P 尺度上弯成一条曲线。

**图 23.1** 把两个拒绝域画在一起。为了看清形状，书中用 $\alpha=0.2$；你可以拖动 $\alpha$ 与权重，观察 Fisher 的双曲线与反正态的曲线怎样分开。

```html
<div class="viz" data-viz>
  <div class="viz-head">
    <p class="viz-title">图 23.1　P 值尺度上的两个拒绝域</p>
    <p class="viz-sub">Fisher 反卡方（双曲线）与加权反正态（曲线）在单位正方形内的拒绝域；两者面积都等于 $\alpha$。数据为公式计算，非原书数据。</p>
  </div>
  <div class="viz-body">
    <div class="viz-controls">
      <div class="ctl">
        <label for="f231-alpha">显著性水平 $\alpha$ <output id="f231-alpha-out">0.200</output></label>
        <input type="range" id="f231-alpha" min="0.05" max="0.30" step="0.005" value="0.20">
      </div>
      <div class="ctl">
        <label for="f231-w">权重 $w_1$ <output id="f231-w-out">0.707</output></label>
        <input type="range" id="f231-w" min="0.30" max="0.85" step="0.01" value="0.7071">
      </div>
    </div>
    <div id="f231-fig"></div>
    <div class="viz-readout prose" id="f231-readout"></div>
    <div class="viz-legend">
      <span class="item"><span class="swatch" style="background:var(--series-1)"></span>Fisher 反卡方</span>
      <span class="item"><span class="swatch" style="background:var(--series-2)"></span>加权反正态</span>
    </div>
  </div>
</div>
<script>
(function () {
  function chi4surv(x) { return Math.exp(-x / 2) * (1 + x / 2); }
  function chi4inv(p) {
    var lo = 0, hi = 40;
    for (var i = 0; i < 80; i++) {
      var mid = (lo + hi) / 2;
      if (chi4surv(mid) > p) lo = mid; else hi = mid;
    }
    return (lo + hi) / 2;
  }
  function init() {
    var host = document.getElementById("f231-fig");
    if (!host || !window.Sequential) return;
    var S = window.Sequential;
    var aIn = document.getElementById("f231-alpha");
    var wIn = document.getElementById("f231-w");
    var aOut = document.getElementById("f231-alpha-out");
    var wOut = document.getElementById("f231-w-out");
    var readout = document.getElementById("f231-readout");

    function draw() {
      var alpha = +aIn.value, w1 = +wIn.value, w2 = Math.sqrt(1 - w1 * w1);
      aOut.textContent = alpha.toFixed(3);
      wOut.textContent = w1.toFixed(3);
      var c = Math.exp(-chi4inv(alpha) / 2);
      var zc = S.qnorm(1 - alpha);
      var fish = [], inv = [];
      for (var i = 1; i < 200; i++) {
        var p1 = i / 200;
        var pf = Math.min(1, c / p1);
        fish.push([p1, pf]);
        var z1 = S.qnorm(1 - p1);
        var p2 = 1 - S.pnorm((zc - w1 * z1) / w2);
        inv.push([p1, Math.max(0, Math.min(1, p2))]);
      }
      var chart = new S.Chart(host, {
        height: 330, xLabel: "P⁽¹⁾", yLabel: "P⁽²⁾",
        xDomain: [0, 1], yDomain: [0, 1], xTicks: 5, yTicks: 5
      });
      chart.setScales([0, 1], [0, 1]).axes();
      chart.area(fish, { color: "var(--series-1)", opacity: 0.12 });
      chart.area(inv, { color: "var(--series-2)", opacity: 0.10 });
      chart.line(fish, { color: "var(--series-1)", width: 2.4 });
      chart.line(inv, { color: "var(--series-2)", width: 2.4, dash: "6 4" });
      chart.vline(c, { color: "var(--series-1)", dash: "4 4" });
      chart.label(0.03, 0.93, "拒绝 H₀", { color: "var(--ink-2)" });
      readout.innerHTML = "Fisher 临界值 $c_\\alpha=" + c.toFixed(5) +
        "$；反正态临界值 $z_\\alpha=" + zc.toFixed(4) +
        "$。在 $P^{(1)}=0.10$ 处，Fisher 要求 $P^{(2)}\\le " + Math.min(1, c / 0.10).toFixed(4) +
        "$，反正态要求 $P^{(2)}\\le " + Math.max(0, Math.min(1, 1 - S.pnorm((zc - w1 * S.qnorm(0.90)) / w2))).toFixed(4) + "$。";
      if (window.renderMathInElement) {
        window.renderMathInElement(readout, { delimiters: [{ left: "$", right: "$", display: false }] });
      }
    }
    aIn.addEventListener("input", draw);
    wIn.addEventListener("input", draw);
    draw();
  }
  (window.__viz = window.__viz || []).push(init);
})();
</script>
```

**读图要点**：
- 两个拒绝域的面积都等于 $\alpha$，但形状不同。Fisher 的边界在左上角贴近坐标轴：只要 $P^{(1)}$ 或 $P^{(2)}$ 极小，另一个不必很小。
- 反正态的边界更「对称」：它按 $Z$ 尺度上的线性关系分配证据，两个阶段都比较小才容易拒绝。
- 当 $w_1$ 变大，反正态边界向左上移动，更重视第一阶段。

### 23.4.2 Z 尺度

令 $Z^{(k)}=\Phi^{-1}(1-P^{(k)})$。Fisher 边界变成
$$
Z^{(2)}=\Phi^{-1}\left(1-\frac{c_\alpha}{\Phi(-Z^{(1)})}\right),
$$
反正态边界是直线
$$
w_1Z^{(1)}+w_2Z^{(2)}=z_\alpha.
$$
**图 23.2** 在 Z 尺度上画这两条边界，并允许你选一个 $Z^{(1)}$ 看两种检验各自要求的 $Z^{(2)}$ 阈值。

```html
<div class="viz" data-viz>
  <div class="viz-head">
    <p class="viz-title">图 23.2　Z 值尺度上的拒绝边界</p>
    <p class="viz-sub">Fisher 边界（曲线）与加权反正态边界（直线）；拖动 $\alpha$、$w_1$ 与 $Z^{(1)}$ 观察阈值。公式计算，非原书数据。</p>
  </div>
  <div class="viz-body">
    <div class="viz-controls">
      <div class="ctl">
        <label for="f232-alpha">$\alpha$ <output id="f232-alpha-out">0.025</output></label>
        <input type="range" id="f232-alpha" min="0.005" max="0.10" step="0.005" value="0.025">
      </div>
      <div class="ctl">
        <label for="f232-w">$w_1$ <output id="f232-w-out">0.707</output></label>
        <input type="range" id="f232-w" min="0.30" max="0.85" step="0.01" value="0.7071">
      </div>
      <div class="ctl">
        <label for="f232-z">$Z^{(1)}$ <output id="f232-z-out">1.00</output></label>
        <input type="range" id="f232-z" min="-1" max="3.5" step="0.05" value="1.00">
      </div>
    </div>
    <div id="f232-fig"></div>
    <div class="viz-readout prose" id="f232-readout"></div>
    <div class="viz-legend">
      <span class="item"><span class="swatch" style="background:var(--series-1)"></span>Fisher</span>
      <span class="item"><span class="swatch" style="background:var(--series-2)"></span>加权反正态</span>
    </div>
  </div>
</div>
<script>
(function () {
  function chi4surv(x) { return Math.exp(-x / 2) * (1 + x / 2); }
  function chi4inv(p) {
    var lo = 0, hi = 40;
    for (var i = 0; i < 80; i++) {
      var mid = (lo + hi) / 2;
      if (chi4surv(mid) > p) lo = mid; else hi = mid;
    }
    return (lo + hi) / 2;
  }
  function init() {
    var host = document.getElementById("f232-fig");
    if (!host || !window.Sequential) return;
    var S = window.Sequential;
    var aIn = document.getElementById("f232-alpha");
    var wIn = document.getElementById("f232-w");
    var zIn = document.getElementById("f232-z");
    var aOut = document.getElementById("f232-alpha-out");
    var wOut = document.getElementById("f232-w-out");
    var zOut = document.getElementById("f232-z-out");
    var readout = document.getElementById("f232-readout");

    function draw() {
      var alpha = +aIn.value, w1 = +wIn.value, w2 = Math.sqrt(1 - w1 * w1);
      var z1 = +zIn.value;
      aOut.textContent = alpha.toFixed(3);
      wOut.textContent = w1.toFixed(3);
      zOut.textContent = z1.toFixed(2);
      var c = Math.exp(-chi4inv(alpha) / 2);
      var zc = S.qnorm(1 - alpha);
      var fish = [], inv = [];
      for (var i = 1; i <= 240; i++) {
        var x = -2 + i * 6 / 240;
        var p1 = S.pnorm(-x);
        var p2 = Math.min(1, c / p1);
        var y = p2 >= 1 ? -2 : (p2 <= 0 ? 4 : S.qnorm(1 - p2));
        fish.push([x, Math.max(-2, Math.min(4, y))]);
        inv.push([x, (zc - w1 * x) / w2]);
      }
      var chart = new S.Chart(host, {
        height: 340, xLabel: "Z⁽¹⁾", yLabel: "Z⁽²⁾",
        xDomain: [-2, 4], yDomain: [-2, 4], xTicks: 6, yTicks: 6
      });
      chart.setScales([-2, 4], [-2, 4]).axes();
      chart.line(fish, { color: "var(--series-1)", width: 2.4 });
      chart.line(inv, { color: "var(--series-2)", width: 2.4, dash: "6 4" });
      chart.vline(z1, { color: "var(--ink-3)", dash: "3 4" });
      var tFish = (function () {
        var p1 = S.pnorm(-z1), p2 = Math.min(1, c / p1);
        return p2 >= 1 ? -Infinity : (p2 <= 0 ? Infinity : S.qnorm(1 - p2));
      })();
      var tInv = (zc - w1 * z1) / w2;
      chart.label(z1 + 0.08, 3.6, "Z⁽¹⁾=" + z1.toFixed(2), { color: "var(--ink-3)" });
      readout.innerHTML = "在 $Z^{(1)}=" + z1.toFixed(2) + "$ 处：Fisher 要求 $Z^{(2)}\\ge " +
        (isFinite(tFish) ? tFish.toFixed(3) : "自动拒绝") + "$；反正态要求 $Z^{(2)}\\ge " +
        tInv.toFixed(3) + "$。$Z^{(1)}$ 很大时 Fisher 自动拒绝（阈值 $\\to-\\infty$），反正态仍要求第二阶段提供证据。";
      if (window.renderMathInElement) {
        window.renderMathInElement(readout, { delimiters: [{ left: "$", right: "$", display: false }] });
      }
    }
    aIn.addEventListener("input", draw);
    wIn.addEventListener("input", draw);
    zIn.addEventListener("input", draw);
    draw();
  }
  (window.__viz = window.__viz || []).push(init);
})();
</script>
```

**读图要点**：
- Fisher 边界在 $Z^{(1)}$ 大于某个值后降到 $-\infty$：这就是「自动截断」。若第一阶段已经足够强，第二阶段不必做。
- 反正态边界是直线，不会自动截断；必须另外加停止规则。这正是 23.4.3 节截断设计的动机。

### 23.4.3 截断的两阶段设计

**Fisher 截断设计**：给定 $c_1<d_1$、$c_2<c_1$，定义
$$
\begin{aligned}
&\text{第一阶段：} && P^{(1)}\le c_1 &&\text{停止，拒绝 }H_0,\\
& && P^{(1)}\ge d_1 &&\text{停止，接受 }H_0,\\
& && \text{否则} &&\text{进入第二阶段};\\
&\text{第二阶段：} && P^{(1)}P^{(2)}\le c_2 &&\text{停止，拒绝 }H_0,\\
& && \text{否则} &&\text{停止，接受 }H_0.
\end{aligned}
\tag{23.7}
$$
拒绝域的面积是
$$
c_1+\int_{c_1}^{d_1}\frac{c_2}{p_1}\,dp_1
=c_1+c_2\log\frac{d_1}{c_1}.
$$
要让它等于 $\alpha$，取
$$
c_2=\frac{\alpha-c_1}{\log(d_1/c_1)},
$$
并满足 $c_\alpha\le c_1<\alpha$、$d_1>\alpha$。

**反（逆）正态截断设计**：以阶段 Z 值表示，
$$
\begin{aligned}
&\text{第一阶段：} && Z^{(1)}\ge b_1 &&\text{停止，拒绝 }H_0,\\
& && Z^{(1)}\le a_1 &&\text{停止，接受 }H_0,\\
& && \text{否则} &&\text{进入第二阶段};\\
&\text{第二阶段：} && w_1Z^{(1)}+w_2Z^{(2)}\ge b_2 &&\text{停止，拒绝 }H_0,\\
& && \text{否则} &&\text{停止，接受 }H_0.
\end{aligned}
\tag{23.8}
$$
总体 Ⅰ 类错误为
$$
1-\Phi(b_1)+\int_{a_1}^{b_1}\left\{1-\Phi\left(\frac{b_2-w_1z_1}{w_2}\right)\right\}\phi(z_1)\,dz_1=\alpha.
\tag{T23.4}
$$

**表 23.3　截断设计的常数（本讲 R 复算）**

| 设计 | $\alpha$ | $c_1$ | $d_1$ | $c_2$ | Ⅰ 类错误 |
|---|---:|---:|---:|---:|---:|
| Fisher | 0.20 | 0.080 | 0.700 | 0.0553 | 0.2000 |
| Fisher | 0.025 | 0.010 | 0.450 | 0.00394 | 0.0250 |
| 反正态 | 0.20 | 0.050 | 0.660 | — | 0.2000 |
| 反正态 | 0.025 | 0.00625 | 0.650 | — | 0.0250 |

反正态的常数对应 $a_1=\Phi^{-1}(1-d_1)$、$b_1=\Phi^{-1}(1-c_1)$。两张表的 $d_1$ 含义一致：它是第一阶段**不接受** $H_0$ 的概率（Fisher 为 $\Pr(P_1<d_1)$，反正态为 $1-\Phi(a_1)$）。对 $\alpha=0.025$，$a_1=\Phi^{-1}(0.35)=-0.3853$、$b_1=\Phi^{-1}(0.99375)=2.4977$、$b_2=2.0179$；代入 (T23.4) 得 $0.02497$，与 $0.025$ 在舍入误差内一致。若误用 $a_1=+\Phi^{-1}(0.65)=+0.3853$，同一 $b_2$ 只给 $0.02417$，这就是问题记录 105 的由来。

**教学补充**：表中 $\alpha=0.20$ 的 Fisher 常数 $c_1=0.08=0.4\alpha$、$d_1=0.7$ 来自书中图示；$\alpha=0.025$ 的 $c_1=0.01=0.4\alpha$、$d_1=0.45$ 也来自书中。反正态 $\alpha=0.20$ 的一组常数对应 $c_1=0.25\alpha=0.05$、$d_1=0.66$；书中没有给出它的 $b_2$，本讲用数值解补成 $b_2=0.8570$，使 (T23.4) 精确等于 $0.20$。

### 23.4.4 与成组序贯检验的关系

若令 $Z_1=Z^{(1)}$、$Z_2=w_1Z^{(1)}+w_2Z^{(2)}$，则 (23.8) 就是两次分析的单侧成组序贯检验，边界为 $(a_1,b_1)$ 与 $(b_2,b_2)$。但**关键警告**：
$$
Z_2=w_1Z^{(1)}+w_2Z^{(2)}
$$
只有在两阶段样本量之比（更一般地，信息增量之比）等于 $w_1^2/w_2^2$ 时，才等于基于累积数据的通常 Z 统计量。自适应设计的特点正是这个比值会变，而 $w_1,w_2$ 固定，所以 $Z_2$ 一般不是「全部数据的 Z」。它是「按计划权重加权后的组合 Z」。

**教学补充**：这解释了为什么第 22 章的组合统计量要「降权」。当第二阶段样本量增大，$Z^{(2)}$ 的信息量变大，但它在组合统计量中的权重仍是计划权重 $w_2$。新增信息没有被全额计入，所以功效提高得没有「样本量增加倍数」那么快。

---

## 23.5 条件 Ⅰ 类错误函数

### 23.5.1 定义

设两阶段组合检验的拒绝域可以写成
$$
\mathcal C=\{(P^{(1)},P^{(2)}):P^{(2)}\le\tilde A(P^{(1)})\},
$$
其中 $\tilde A$ 是非增函数。这样的检验有一个很自然的操作解释：

1. 第一阶段结束后算出 $\tilde A(P^{(1)})$；
2. 第二阶段在显著性水平 $\tilde A(P^{(1)})$ 上检验 $H_0$；
3. 若 $P^{(2)}\le\tilde A(P^{(1)})$，拒绝。

只要
$$
\int_0^1\tilde A(p_1)\,dp_1=\alpha,
\tag{23.10}
$$
总体 Ⅰ 类错误就是 $\alpha$。满足 (23.10) 的非增函数 $\tilde A:[0,1]\to[0,1]$ 称为**条件 Ⅰ 类错误函数**（conditional Type I error function）。

**为什么这个定义有用？** 它把「第二阶段怎么做」从「第一阶段之前必须定死」中解放出来。只要第二阶段使用的水准是 $\tilde A(P^{(1)})$，第二阶段的设计（样本量、检验统计量、甚至终点）可以在看到第一阶段数据之后再定，总体 Ⅰ 类错误仍受控。

### 23.5.2 两个例子

**Fisher 截断设计** (23.7) 的条件错误函数是
$$
\tilde A(p_1)=
\begin{cases}
1, & p_1\le c_1,\\
c_2/p_1, & c_1<p_1<d_1,\\
0, & p_1\ge d_1.
\end{cases}
\tag{23.9a}
$$
**反正态截断设计** (23.8) 的条件错误函数是
$$
\tilde A(p_1)=
\begin{cases}
1, & p_1\le 1-\Phi(b_1),\\
1-\Phi\left(\dfrac{b_2-w_1\Phi^{-1}(1-p_1)}{w_2}\right), & 1-\Phi(b_1)<p_1<1-\Phi(a_1),\\
0, & p_1\ge 1-\Phi(a_1).
\end{cases}
\tag{23.9b}
$$

**表 23.4　两个截断设计的条件错误函数对照**

| 特征 | Fisher 截断设计 | 加权反正态截断设计 |
|---|---|---|
| 第一阶段拒绝 | $p_1\le c_1$，$\tilde A=1$ | $z_1\ge b_1$，$\tilde A=1$ |
| 第一阶段接受 | $p_1\ge d_1$，$\tilde A=0$ | $z_1\le a_1$，$\tilde A=0$ |
| 中间段 | $\tilde A=c_2/p_1$ | $\tilde A=1-\Phi((b_2-w_1z_1)/w_2)$ |
| 曲线形状 | 双曲线段 | 光滑 S 形 |
| 区域面积 | $c_1+c_2\log(d_1/c_1)=\alpha$ | 由 (T23.4) 数值求 $b_2$ |

**图 23.3** 画出这两条条件错误函数。拖动 $\alpha$ 可以看到：曲线下的面积始终等于 $\alpha$；Fisher 的曲线是双曲线段，反正态的曲线是光滑曲线。Proschan–Hunsberger (1995) 的「圆形」条件错误函数在 23.6 节另作讨论。

```html
<div class="viz" data-viz>
  <div class="viz-head">
    <p class="viz-title">图 23.3　条件 Ⅰ 类错误函数</p>
    <p class="viz-sub">Fisher 截断（双曲线段）与反正态截断（光滑曲线）；每条曲线下面积都等于 $\alpha$。公式计算，非原书数据。</p>
  </div>
  <div class="viz-body">
    <div class="viz-controls">
      <div class="ctl">
        <label for="f233-alpha">$\alpha$ <output id="f233-alpha-out">0.025</output></label>
        <input type="range" id="f233-alpha" min="0.02" max="0.20" step="0.005" value="0.025">
      </div>
      <div class="ctl">
        <label for="f233-p">$p_1$ <output id="f233-p-out">0.05</output></label>
        <input type="range" id="f233-p" min="0.001" max="0.60" step="0.001" value="0.05">
      </div>
    </div>
    <div id="f233-fig"></div>
    <div class="viz-readout prose" id="f233-readout"></div>
    <div class="viz-legend">
      <span class="item"><span class="swatch" style="background:var(--series-1)"></span>Fisher 截断</span>
      <span class="item"><span class="swatch" style="background:var(--series-2)"></span>反正态截断</span>
    </div>
  </div>
</div>
<script>
(function () {
  function init() {
    var host = document.getElementById("f233-fig");
    if (!host || !window.Sequential) return;
    var S = window.Sequential;
    var aIn = document.getElementById("f233-alpha");
    var pIn = document.getElementById("f233-p");
    var aOut = document.getElementById("f233-alpha-out");
    var pOut = document.getElementById("f233-p-out");
    var readout = document.getElementById("f233-readout");

    function phiInv(p) { return S.qnorm(p); }

    function draw() {
      var alpha = +aIn.value, p1 = +pIn.value;
      aOut.textContent = alpha.toFixed(3);
      pOut.textContent = p1.toFixed(3);
      // Fisher truncated: c1=.4 alpha, d1=.7 (alpha<.175) or .45 for small alpha
      var c1 = 0.4 * alpha;
      var d1 = alpha <= 0.05 ? 0.45 : 0.70;
      var c2 = (alpha - c1) / Math.log(d1 / c1);
      var fish = [];
      for (var i = 1; i <= 240; i++) {
        var p = i / 240;
        var A = p <= c1 ? 1 : (p < d1 ? c2 / p : 0);
        fish.push([p, A]);
      }
      // inverse normal truncated: c1=.25 alpha, d1=.66; solve b2 for area alpha
      var c1n = 0.25 * alpha, d1n = alpha <= 0.05 ? 0.65 : 0.66;
      var b1 = S.qnorm(1 - c1n), a1 = S.qnorm(1 - d1n);
      function type1(b2) {
        var s = 1 - S.pnorm(b1);
        var n = 200, lo = a1, hi = b1, h = (hi - lo) / n, sum = 0;
        for (var j = 0; j <= n; j++) {
          var z = lo + j * h;
          var w = (j === 0 || j === n) ? 1 : (j % 2 ? 4 : 2);
          sum += w * (1 - S.pnorm(Math.SQRT2 * b2 - z)) * S.dnorm(z);
        }
        return s + sum * h / 3;
      }
      var loB = -4, hiB = 5;
      for (var it = 0; it < 60; it++) {
        var mid = (loB + hiB) / 2;
        if (type1(mid) > alpha) loB = mid; else hiB = mid;
      }
      var b2 = (loB + hiB) / 2;
      var inv = [];
      for (var j = 1; j <= 240; j++) {
        var p = j / 240;
        var A;
        if (p <= 1 - S.pnorm(b1)) A = 1;
        else if (p >= 1 - S.pnorm(a1)) A = 0;
        else A = 1 - S.pnorm((b2 - Math.SQRT1_2 * S.qnorm(1 - p)) / Math.SQRT1_2);
        inv.push([p, A]);
      }
      var chart = new S.Chart(host, {
        height: 330, xLabel: "p₁", yLabel: "Ã(p₁)",
        xDomain: [0, 0.7], yDomain: [0, 1.02], xTicks: 7, yTicks: 5
      });
      chart.setScales([0, 0.7], [0, 1.02]).axes();
      chart.line(fish, { color: "var(--series-1)", width: 2.4 });
      chart.line(inv, { color: "var(--series-2)", width: 2.4, dash: "6 4" });
      chart.vline(p1, { color: "var(--ink-3)", dash: "3 4" });
      function at(curve, x) {
        for (var i = 1; i < curve.length; i++) {
          if (curve[i][0] >= x) {
            var t = (x - curve[i-1][0]) / (curve[i][0] - curve[i-1][0]);
            return curve[i-1][1] + t * (curve[i][1] - curve[i-1][1]);
          }
        }
        return curve[curve.length - 1][1];
      }
      readout.innerHTML = "在 $p_1=" + p1.toFixed(3) + "$ 处：Fisher $\\tilde A=" + at(fish, p1).toFixed(4) +
        "$；反正态 $\\tilde A=" + at(inv, p1).toFixed(4) +
        "$。两条曲线下面积都约为 $" + alpha.toFixed(3) + "$。";
      if (window.renderMathInElement) {
        window.renderMathInElement(readout, { delimiters: [{ left: "$", right: "$", display: false }] });
      }
    }
    aIn.addEventListener("input", draw);
    pIn.addEventListener("input", draw);
    draw();
  }
  (window.__viz = window.__viz || []).push(init);
})();
</script>
```

**读图要点**：
- 条件错误函数是「第一阶段 P 值」的函数，不是常数。第一阶段结果越好（$p_1$ 越小），第二阶段可用的显著性水平越高。
- Fisher 曲线在 $p_1\le c_1$ 时为 1：自动拒绝；在 $p_1\ge d_1$ 时为 0：自动接受。
- 反正态曲线没有平坦的「1」段（除非 $p_1\le1-\Phi(b_1)$），也没有自动截断；它的截断是人为加的。

---

## 23.6 未预期调整与条件拒绝概率

### 23.6.1 从固定样本设计说起

前几节的自适应调整都是**预先计划**的：方案里写好了「如果第一阶段 P 值落在某区间，就按某规则改样本量」。现实中最难处理的是**未预期**的调整：试验做到一半，申办方看到期中数据，临时决定延长随访、增加样本量或改变分析计划。这时没有事先写好的条件错误函数，还能不能控制 Ⅰ 类错误？

Müller 与 Schäfer (2001, 2004) 的答案是：能，只要你保持**条件拒绝概率**（conditional rejection probability, CRP）不变。CRP 就是「在给定截至当前的数据下，如果按原计划继续，最终拒绝 $H_0$ 的概率」。

**作者观点**：CRP 不是一种新的检验，而是一条**设计修改的原则**。它说：修改后的试验，在同样历史数据下拒绝 $H_0$ 的条件概率，必须等于原计划在该时点的条件拒绝概率。满足这条原则，总体 Ⅰ 类错误就自动保持。

### 23.6.2 固定样本例子

设原计划每组 $N=200$，单侧 $\alpha=0.025$，拒绝域为
$$
Z_N\ge z_\alpha=\Phi^{-1}(0.975)=1.96.
$$
在每组观察到 $n_1=120$ 例时做了一次未预期分析，得到 $Z_1=z_1$、$P_1=p_1=1-\Phi(z_1)$。原计划的最终统计量可以写成
$$
Z_N=\sqrt{\frac{n_1}{N}}\,Z_1+\sqrt{\frac{N-n_1}{N}}\,Z^{(2)},
\tag{T23.5}
$$
其中 $Z^{(2)}$ 是基于剩余 $N-n_1=80$ 例的 Z 值。在 $\theta=0$ 下 $Z^{(2)}\sim N(0,1)$ 且与 $Z_1$ 独立。给定 $Z_1=z_1$，条件拒绝概率是
$$
\begin{aligned}
\tilde A(p_1)
&=\Pr_{\theta=0}\left\{\sqrt{\frac{n_1}{N}}z_1+\sqrt{\frac{N-n_1}{N}}Z^{(2)}\ge z_\alpha\right\}\\
&=\Phi\left(\frac{z_1\sqrt{n_1}-z_\alpha\sqrt N}{\sqrt{N-n_1}}\right),
\qquad z_1=\Phi^{-1}(1-p_1).
\end{aligned}
\tag{T23.6}
$$
这就是原固定样本设计在 $n_1$ 处的条件错误函数。

**数值例子**：$N=200$、$n_1=120$、$\alpha=0.025$。表 23.5 给出几个 $p_1$ 对应的 $\tilde A(p_1)$。

**表 23.5　固定样本设计在 $n_1=120$ 处的 CRP（$N=200$，$\alpha=0.025$；本讲 R 复算）**

| $p_1$ | $z_1$ | $\tilde A(p_1)$ | 解读 |
|---:|---:|---:|---|
| 0.010 | 2.3263 | 0.4014 | 期中结果很强，剩余阶段可用 40% 的水准 |
| 0.025 | 1.9600 | 0.2424 | 刚好达到常规显著，剩余阶段仍可用 24% |
| 0.050 | 1.6449 | 0.1391 | 期中不显著，但剩余阶段可用 14% |
| 0.100 | 1.2816 | 0.0631 | 证据较弱，剩余阶段只剩 6.3% |
| 0.200 | 0.8416 | 0.0193 | 证据很弱，剩余阶段几乎无望 |
| 0.500 | 0.0000 | 0.0010 | 期中完全无信号，剩余阶段仅 0.1% |

**注意**：$\tilde A(p_1)$ 是 $p_1$ 的减函数。期中结果越好（$p_1$ 越小），剩余阶段允许的显著性水平越高；期中结果越差，剩余阶段越难拒绝。这与条件错误函数的定义一致。

### 23.6.3 修改之后怎么做

假设在 $n_1=120$ 处决定把剩余样本量从每组 80 例增加到 120 例。原计划的 $N=200$ 不再成立。CRP 原则说：

> 只用修改后的第二阶段数据，在显著性水平 $\tilde A(p_1)$ 上检验 $H_0$；若第二阶段单侧 P 值 $\tilde P^{(2)}\le\tilde A(p_1)$，拒绝 $H_0$。

为什么这能保持总体 Ⅰ 类错误？因为 $\tilde A(p_1)$ 正是原设计在 $Z_1=z_1$ 下的条件拒绝概率；对 $Z_1$ 积分，由全概率公式
$$
\Pr_{\theta=0}(\text{拒绝})
=\int_0^1\Pr_{\theta=0}(\text{拒绝}\mid P_1=p_1)\,dp_1
=\int_0^1\tilde A(p_1)\,dp_1
=\alpha.
$$
修改后的第二阶段只要**条件地**以 $\tilde A(p_1)$ 为水准，积分仍然等于 $\alpha$。

**关键区别**：这里第二阶段的样本量可以是 120，也可以是 200、300；$\tilde A(p_1)$ 只依赖**原计划**的 $N$、$n_1$ 和期中 $z_1$，不依赖修改后的样本量。这正是 CRP 的灵活性所在：你不需要事先说明「如果……就改到多少」，只需要在修改时算出原计划的条件错误率。

### 23.6.4 为什么必须保持条件错误率

Jennison 与 Turnbull (2003) 证明：在允许灵活（甚至未预期）修改的前提下，任何能控制总体 Ⅰ 类错误的程序，都必须保持条件 Ⅰ 类错误概率不增。证明思路如下。

设 $D(1)$ 是修改时点的数据，$\tilde A(D(1))$ 是原计划在 $D(1)$ 下的条件错误率，$\tilde A_X(D(1))$ 是某个自适应策略在 $D(1)$ 下的条件错误率。令
$$
\mathcal D=\{D(1):\tilde A_X(D(1))>\tilde A(D(1))\}.
$$
假设在 $\theta=0$ 下 $\mathcal D$ 的概率大于 0。现在定义「混合策略」：当 $D(1)\in\mathcal D$ 时用自适应策略 $X$，否则按原计划继续。因为研究者有选择策略的自由，这是一个允许的策略。它的条件错误函数是
$$
\tilde A_Y(D(1))=
\begin{cases}
\tilde A(D(1)), & D(1)\notin\mathcal D,\\
\tilde A_X(D(1))>\tilde A(D(1)), & D(1)\in\mathcal D.
\end{cases}
$$
原设计的总体错误率是 $\alpha$，即 $\mathbb E_{\theta=0}\{\tilde A(D(1))\}=\alpha$；于是
$$
\mathbb E_{\theta=0}\{\tilde A_Y(D(1))\}
=\alpha+\int_{\mathcal D}\{\tilde A_X-\tilde A\}\,dP
>\alpha.
$$
所以混合策略的 Ⅰ 类错误超过 $\alpha$。这说明：**只要研究者可以在「改」与「不改」之间自由选择，任何让条件错误率变大的修改都会破坏总体控制。** 反过来，保持条件错误率不变的修改是安全的。

**教学补充**：这条论证也解释了为什么「看到期中数据后再决定用哪种检验」很危险。不是某种检验本身有问题，而是「选择」这个动作改变了条件错误率。组合检验的预先指定，本质上就是把「选择」从数据后移到数据前。

### 23.6.5 CRP 的局限

CRP 的公式 (T23.6) 需要一个前提：知道「如果不修改，研究会怎样继续」。在固定样本例子里，这很清楚：$N=200$，剩余 80 例。但在现实中，未来样本量本身可能不确定。

书中的例子：假设期中分析时研究者原以为已经看到最终数据的 75%（150 例），但实际只看到 120 例。可能有两种未来：
- 入组慢，最终只能做到每组 $N=160$；
- 延长研究，最终做到每组 $N=200$。

把 $N=160$ 代入 (T23.6)，得到一条更陡的 CRP 曲线；把 $N=200$ 代入，得到另一条。**用哪一个？** 书里没有给出唯一答案，因为这取决于「不做修改时研究会怎样」这个反事实。

Öhrn (2011, 第 3 章) 给出例子：如果总是从「给出最大条件错误率」的未来情景计算，总体 Ⅰ 类错误可被抬高多达 10%。这是 CRP 在实际应用中的一个真实风险，不是理论上的吹毛求疵。

**推荐的解决办法**：在试验开始时就声明「用两阶段或多阶段组合检验」，并预先固定各阶段权重。这样就不需要预测未来信息量；组合统计量的零分布只依赖固定的权重，不依赖未来样本量。**这就是为什么书在讲完 CRP 之后马上转向 Lehmacher–Wassmer 设计。**

### 23.6.6 交互图：CRP 曲线

**图 23.4** 画出固定样本设计在 $n_1=120$ 处的 CRP。实线是当前 $N$，虚线是参照 $N=200$。拖动 $N$ 与 $p_1$，观察：
- $N$ 越大，同样的期中结果下 CRP 越小（剩余证据要求更高）；
- $p_1$ 越小，CRP 越大；
- 两条曲线在 $p_1$ 接近 1 时都趋于 0。

```html
<div class="viz" data-viz>
  <div class="viz-head">
    <p class="viz-title">图 23.4　固定样本设计的条件拒绝概率（CRP）</p>
    <p class="viz-sub">$n_1=120$、$\alpha=0.025$；实线为当前 $N$，虚线为参照 $N=200$。公式 (T23.6) 计算，非原书数据。</p>
  </div>
  <div class="viz-body">
    <div class="viz-controls">
      <div class="ctl">
        <label for="f234-N">原计划每组样本量 $N$ <output id="f234-N-out">160</output></label>
        <input type="range" id="f234-N" min="160" max="240" step="10" value="160">
      </div>
      <div class="ctl">
        <label for="f234-p">期中 P 值 $p_1$ <output id="f234-p-out">0.010</output></label>
        <input type="range" id="f234-p" min="0.005" max="0.400" step="0.005" value="0.010">
      </div>
    </div>
    <div id="f234-fig"></div>
    <div class="viz-readout prose" id="f234-readout"></div>
    <div class="viz-legend">
      <span class="item"><span class="swatch" style="background:var(--series-1)"></span>当前 $N$</span>
      <span class="item"><span class="swatch" style="background:var(--series-2)"></span>参照 $N=200$</span>
    </div>
  </div>
</div>
<script>
(function () {
  function init() {
    var host = document.getElementById("f234-fig");
    if (!host || !window.Sequential) return;
    var S = window.Sequential;
    var nIn = document.getElementById("f234-N");
    var pIn = document.getElementById("f234-p");
    var nOut = document.getElementById("f234-N-out");
    var pOut = document.getElementById("f234-p-out");
    var readout = document.getElementById("f234-readout");
    var n1 = 120, alpha = 0.025, zc = S.qnorm(1 - alpha);

    function crp(p1, N) {
      var z1 = S.qnorm(1 - p1);
      return S.pnorm((z1 * Math.sqrt(n1) - zc * Math.sqrt(N)) / Math.sqrt(N - n1));
    }
    function curve(N) {
      var pts = [];
      for (var i = 1; i <= 240; i++) {
        var p = 0.005 + i * (0.400 - 0.005) / 240;
        pts.push([p, Math.max(0, Math.min(1, crp(p, N)))]);
      }
      return pts;
    }
    function at(pts, x) {
      for (var i = 1; i < pts.length; i++) {
        if (pts[i][0] >= x) {
          var t = (x - pts[i - 1][0]) / (pts[i][0] - pts[i - 1][0]);
          return pts[i - 1][1] + t * (pts[i][1] - pts[i - 1][1]);
        }
      }
      return pts[pts.length - 1][1];
    }
    function draw() {
      var N = +nIn.value, p1 = +pIn.value;
      nOut.textContent = N;
      pOut.textContent = p1.toFixed(3);
      var cur = curve(N), ref = curve(200);
      var chart = new S.Chart(host, {
        height: 330, xLabel: "p₁", yLabel: "Ã(p₁)",
        xDomain: [0, 0.42], yDomain: [0, 0.75], xTicks: 6, yTicks: 5
      });
      chart.setScales([0, 0.42], [0, 0.75]).axes();
      chart.line(cur, { color: "var(--series-1)", width: 2.6 });
      chart.line(ref, { color: "var(--series-2)", width: 2.0, dash: "6 4" });
      chart.vline(p1, { color: "var(--ink-3)", dash: "3 4" });
      chart.label(p1 + 0.008, 0.56, "p₁=" + p1.toFixed(3), { color: "var(--ink-3)" });
      var aCur = at(cur, p1), aRef = at(ref, p1);
      readout.innerHTML = "在 $p_1=" + p1.toFixed(3) + "$ 处：当前 $N=" + N + "$ 的 CRP 为 $" + aCur.toFixed(4) +
        "$；参照 $N=200$ 的 CRP 为 $" + aRef.toFixed(4) +
        "$。若第二阶段单侧 P 值不超过 CRP，就拒绝 $H_0$。";
      if (window.renderMathInElement) {
        window.renderMathInElement(readout, { delimiters: [{ left: "$", right: "$", display: false }] });
      }
    }
    nIn.addEventListener("input", draw);
    pIn.addEventListener("input", draw);
    draw();
  }
  (window.__viz = window.__viz || []).push(init);
})();
</script>
```

**读图要点**：
- 固定 $p_1$，$N$ 增大时 CRP 下降：原计划越大，剩余阶段需要提供的证据越多，期中结果能「预留」给第二阶段的水准就越少。
- 固定 $N$，$p_1$ 越小时 CRP 越大：期中证据越强，第二阶段越容易拒绝。
- $N=160$ 的曲线整体高于 $N=200$：如果最终只能做到 160 例，同样的期中结果会留下更高的条件错误率。这正是 CRP 的歧义所在——**「不做修改会做到多少例」必须先说清**。

---

## 23.7 多阶段组合检验与成组序贯设计

### 23.7.1 Lehmacher–Wassmer 自适应设计

Lehmacher 与 Wassmer (1999) 的方法把常规成组序贯边界套在组合统计量上。先从一个单侧成组序贯检验出发：
$$
\begin{aligned}
&\text{第 }k=1,\ldots,K-1\text{ 次分析后：}\\
&\quad Z_k\ge b_k &&\text{停止，拒绝 }H_0,\\
&\quad Z_k\le a_k &&\text{停止，接受 }H_0,\\
&\quad \text{否则} &&\text{进入第 }k+1\text{ 组};\\
&\text{第 }K\text{ 次分析后：}\\
&\quad Z_K\ge b_K &&\text{停止，拒绝 }H_0,\\
&\quad Z_K<a_K &&\text{停止，接受 }H_0,
\end{aligned}
\tag{23.11}
$$
其中 $a_K=b_K$。边界 $\{a_k,b_k\}$ 按计划累积信息量 $\{\mathcal I_1,\ldots,\mathcal I_K\}$ 下的典范联合分布 (3.1) 选出，使 $\theta=0$ 时 Ⅰ 类错误为 $\alpha$。

定义阶段统计量 $Z^{(1)},\ldots,Z^{(K)}$，在 $\theta=0$ 下独立且都服从 $N(0,1)$。取权重
$$
w_1=\sqrt{\mathcal I_1},\qquad
w_k=\sqrt{\mathcal I_k-\mathcal I_{k-1}},\quad k=2,\ldots,K.
$$
Lehmacher–Wassmer 程序基于累积组合统计量
$$
\tilde Z_k=\frac{w_1Z^{(1)}+\cdots+w_kZ^{(k)}}{\sqrt{w_1^2+\cdots+w_k^2}},
\qquad k=1,\ldots,K.
\tag{23.12}
$$
在 $\theta=0$ 下，$\tilde Z_1,\ldots,\tilde Z_K$ 与原序列 $Z_1,\ldots,Z_K$ **具有相同的联合分布**。因此把边界 $\{a_k,b_k\}$ 直接套在 $\tilde Z_k$ 上，越界概率不变，Ⅰ 类错误仍为 $\alpha$。

**为什么同分布？** 因为 $\tilde Z_k$ 是独立标准正态的线性组合，每个 $\tilde Z_k$ 方差为 1；对 $k<\ell$，
$$
\operatorname{Cov}(\tilde Z_k,\tilde Z_\ell)
=\frac{\sum_{j=1}^k w_j^2}{\sqrt{\sum_{j=1}^k w_j^2}\sqrt{\sum_{j=1}^\ell w_j^2}}
=\sqrt{\frac{\mathcal I_k}{\mathcal I_\ell}}.
$$
这正是典范联合分布的协方差 $\sqrt{\mathcal I_k/\mathcal I_\ell}$。所以不仅边际分布相同，整个联合分布也相同。

**自适应时发生了什么？** 假设在第 $k$ 次分析后决定增大后续组样本量。后续的 $Z^{(k+1)},\ldots,Z^{(K)}$ 会变，但在 $\theta=0$ 下它们仍是独立 $N(0,1)$；权重 $w_{k+1},\ldots,w_K$ 固定不变。因此 $\tilde Z_{k+1},\ldots,\tilde Z_K$ 的零分布不变，边界越界概率不变。**这就是 LW 设计的核心：边界来自计划信息量，权重固定；实际信息量变了，零分布仍不变。**

**表 23.6　Lehmacher–Wassmer 的权重与组合统计量（教学构造）**

| 阶段 $k$ | 计划信息增量 $\mathcal I_k-\mathcal I_{k-1}$ | 权重 $w_k$ | 观测 $Z^{(k)}$ | $\tilde Z_k$ |
|---:|---:|---:|---:|---:|
| 1 | 1 | 1.000 | 1.00 | 1.000 |
| 2 | 2 | 1.414 | 1.50 | 1.803 |
| 3 | 3 | 1.732 | 2.00 | 2.687 |

第三行计算：
$$
\tilde Z_3=\frac{1(1.00)+1.414(1.50)+1.732(2.00)}
{\sqrt{1+2+3}}
=\frac{1+2.121+3.464}{2.449}=2.687.
$$
注意 $\tilde Z_2$ 不是 $(1.00+1.50)/\sqrt2=1.768$，因为第二阶段的计划权重大于第一阶段。权重反映计划信息量，不是简单平均。

### 23.7.2 方差消耗设计

Fisher (1998) 从另一个角度构造自适应检验。设单个治疗组的响应
$$
X_i\sim N(\mu,\sigma^2),\qquad i=1,2,\ldots,
$$
检验 $H_0:\mu\le0$ 对 $\mu>0$。对每个观测 $X_i$ 赋一个依赖此前数据的权重 $a_i(X_1,\ldots,X_{i-1})$，使得以概率 1 存在有限样本量 $m$（由 $X_1,\ldots,X_{m-1}$ 决定）满足
$$
\sum_{i=1}^m a_i(X_1,\ldots,X_{i-1})^2=1.
$$
定义标准化加权统计量
$$
Z=\frac{1}{\sigma}\sum_{i=1}^m a_i(X_1,\ldots,X_{i-1})X_i.
\tag{23.13}
$$
Fisher 证明：在 $\mu=0$ 下 $Z\sim N(0,1)$。于是 $Z\ge\Phi^{-1}(1-\alpha)$ 时拒绝，Ⅰ 类错误为 $\alpha$。

**为什么叫「方差消耗」？** 每个观测对 $Z$ 的贡献方差是 $a_i^2$；所有权重的平方和恰好为 1，等于把总方差 1「消耗」完。到 $m$ 时停止，恰好用尽预算。

**两阶段特例**：指定第一组 $n_1$、权重 $w_1,w_2$ 满足 $w_1^2+w_2^2=1$。第一组每个观测赋权
$$
a_i=\frac{w_1}{\sqrt{n_1}},\qquad i=1,\ldots,n_1;
$$
观察第一组后选第二组 $n_2$，赋权
$$
a_i=\frac{w_2}{\sqrt{n_2}},\qquad i=n_1+1,\ldots,n_1+n_2.
$$
于是 (23.13) 就是
$$
Z=w_1Z^{(1)}+w_2Z^{(2)},
$$
其中 $Z^{(1)}$、$Z^{(2)}$ 分别是两组数据的 Z 值。这正是加权反正态组合统计量。多阶段时，第 $k$ 组每个观测赋权 $a_i=w_k/\sqrt{n_k}$，$m_k=n_1+\cdots+n_k$，最终统计量仍是 $\sum w_kZ^{(k)}$，在 $\mu=0$ 下 $N(0,1)$。

**与错误消耗的区别**：错误消耗（第 8 章）对每个观测赋**等权**，调整的是停止边界；方差消耗对每个观测赋**不等权**，让权重平方和固定为 1。两者都叫「spending」，但消耗的对象不同：一个消耗 Ⅰ 类错误，一个消耗方差。

**局限**：基本的方差消耗设计没有提前停止；Shen 与 Fisher (1999) 把它推广到允许无效停止，但 Ⅰ 类错误是保守的，不是精确的。

### 23.7.3 递归使用组合检验

Brannath、Posch 与 Bauer (2002) 用递归方式定义多阶段组合检验。先设计两阶段、用反卡方检验：
$$
-2\log\{P^{(1)}P^{(2)}\}\ge\chi^2_4(\alpha).
$$
看到第一阶段 $P^{(1)}$ 后，决定再做**两个**阶段而不是一个，得到 $Q^{(1)},Q^{(2)}$。定义 $\tilde P^{(2)}$ 为方程
$$
-2\log\{Q^{(1)}Q^{(2)}\}=\chi^2_4(\tilde P^{(2)})
$$
的解。若 $Q^{(1)},Q^{(2)}$ 独立均匀且与 $P^{(1)}$ 独立，则 $\tilde P^{(2)}$ 也独立均匀。于是
$$
-2\log\{P^{(1)}\tilde P^{(2)}\}\ge\chi^2_4(\alpha)
\tag{T23.7}
$$
是水平 $\alpha$ 的检验。

**不能怎么做**：直接把三个 P 值相乘，用 $\chi^2_6$：
$$
-2\log\{P^{(1)}Q^{(1)}Q^{(2)}\}\ge\chi^2_6(\alpha).
\tag{T23.8}
$$
这个检验**不是**水平 $\alpha$ 的。因为 $Q^{(1)},Q^{(2)}$ 被合并成一个 $\tilde P^{(2)}$ 后，自由度仍是 4；直接乘三个 P 值相当于把「第二阶段做了两次分析」这件事重复计算了。**阶段数 $K$ 和合并规则必须预先指定。**

递归可以继续：四阶段试验中，把 $Q^{(2)}$ 替换成由第 3、4 阶段 P 值 $R^{(1)},R^{(2)}$ 递归得到的 $\tilde Q^{(2)}$。每一层都把「若干阶段」压成一个均匀 P 值，再与上一层合并。这样无论实际做了多少次分析，最终检验始终是预先指定自由度的反卡方检验。

**改变分析次数**：若已经做到第 $k^*$ 次分析，决定把总分析次数从 $K$ 改为 $K'$，可以用 23.6 节的条件错误率原则。先算原设计下从 $k^*+1$ 到 $K$ 拒绝的条件概率
$$
P^*=\Pr_{\theta=0}\{H_0\text{ 在 }k\in\{k^*+1,\ldots,K\}\text{ 被拒绝}\mid \tilde Z_{k^*}=\tilde z_{k^*}\},
$$
再构造一条适用于 $k^*+1,\ldots,K'$ 的边界，使 $\theta=0$ 下越上界的概率等于 $P^*$。这仍然是「保持条件错误率」的应用。

### 23.7.4 简洁性的优势

**作者观点**：尽管上述方法都有 Ⅰ 类错误保护的形式证明，监管方仍反复提醒——设计越复杂，出错的机会越多。书中引用了 CHMP (2007) 和 FDA (2019a) 的指导原则：

- CHMP：一般不推荐对进行中的 Ⅲ 期试验做设计更改；若确证性试验预期有更改，需要预先规划并给出明确的试验理由；设计修改的次数应当有限。
- FDA：自适应设计的细节应在试验启动前完整指定并记录；提交的文件应包括预期期中分析的次数与时点、可能修改的具体方面、以及作出自适应决策的规则。

因此作者建议：**能用简单方法达成的目标，不要用复杂方法。** 如果唯一的自适应是「期中停止并拒绝/接受」，用成组序贯检验加错误消耗即可；如果还需要修改样本量或信息量，Lehmacher–Wassmer 设计在精确控制 Ⅰ 类错误的同时，保留了提前停止和后续修改的能力。

### 23.7.5 交互图：朴素汇总 vs Lehmacher–Wassmer

**图 23.5** 用一个极端的自适应规则演示「不设计组合检验、直接汇总」的 Ⅰ 类错误膨胀。规则是：
- 计划：$\mathcal I_1=1$，$\mathcal I_2=2$；
- 若 $Z_1\ge1$，实际最终信息量降为 $\mathcal I_2=1.5$；
- 若 $Z_1<1$，实际最终信息量增为 $\mathcal I_2=m$（$m$ 在 2 到 6 之间）。

在 $\theta=0$ 下，若研究者无视信息量变化，仍用累积 Z 的朴素形式
$$
Z_{\text{naive}}=\frac{Z_1}{\sqrt{\mathcal I_2}}+Z^{(2)}\sqrt{1-\frac{1}{\mathcal I_2}},
$$
并以 1.96 为界，Ⅰ 类错误会随 $m$ 增大而上升。Lehmacher–Wassmer 用固定权重 $w_1=w_2=1/\sqrt2$ 的组合统计量，Ⅰ 类错误恒为 0.025。

```html
<div class="viz" data-viz>
  <div class="viz-head">
    <p class="viz-title">图 23.5　朴素汇总与 Lehmacher–Wassmer 的 Ⅰ 类错误</p>
    <p class="viz-sub">规则：$\mathcal I_1=1$；$Z_1\ge1$ 时 $\mathcal I_2=1.5$，否则 $\mathcal I_2=m$。曲线为数值积分，非原书数据。</p>
  </div>
  <div class="viz-body">
    <div class="viz-controls">
      <div class="ctl">
        <label for="f235-m">低 $Z_1$ 时的最终信息量 $m$ <output id="f235-m-out">4.0</output></label>
        <input type="range" id="f235-m" min="2" max="6" step="0.1" value="4">
      </div>
    </div>
    <div id="f235-fig"></div>
    <div class="viz-readout prose" id="f235-readout"></div>
    <div class="viz-legend">
      <span class="item"><span class="swatch" style="background:var(--series-1)"></span>朴素汇总</span>
      <span class="item"><span class="swatch" style="background:var(--series-2)"></span>Lehmacher–Wassmer</span>
    </div>
  </div>
</div>
<script>
(function () {
  function init() {
    var host = document.getElementById("f235-fig");
    if (!host || !window.Sequential) return;
    var S = window.Sequential;
    var mIn = document.getElementById("f235-m");
    var mOut = document.getElementById("f235-m-out");
    var readout = document.getElementById("f235-readout");

    function tail(z1, m) {
      var I2 = z1 >= 1 ? 1.5 : m;
      return 1 - S.pnorm((1.96 - z1 / Math.sqrt(I2)) / Math.sqrt(1 - 1 / I2));
    }
    function type1(m) {
      var a = -8, b = 8, n = 2000, h = (b - a) / n, sum = 0;
      for (var i = 0; i <= n; i++) {
        var z = a + i * h;
        var w = (i === 0 || i === n) ? 1 : (i % 2 ? 4 : 2);
        sum += w * tail(z, m) * S.dnorm(z);
      }
      return sum * h / 3;
    }
    function draw() {
      var m = +mIn.value;
      mOut.textContent = m.toFixed(1);
      var pts = [];
      for (var i = 0; i <= 60; i++) {
        var mm = 2 + i * 4 / 60;
        pts.push([mm, type1(mm)]);
      }
      var chart = new S.Chart(host, {
        height: 330, xLabel: "m（低 Z₁ 时的最终信息量）", yLabel: "Ⅰ 类错误",
        xDomain: [2, 6], yDomain: [0.02, 0.045], xTicks: 5, yTicks: 6,
        yFormat: function (v) { return v.toFixed(3); }
      });
      chart.setScales([2, 6], [0.02, 0.045]).axes();
      chart.line(pts, { color: "var(--series-1)", width: 2.6 });
      chart.hline(0.025, { color: "var(--series-2)", dash: "6 4" });
      chart.vline(m, { color: "var(--ink-3)", dash: "3 4" });
      var t1 = type1(m);
      chart.label(2.1, 0.0254, "LW = 0.025", { color: "var(--series-2)" });
      readout.innerHTML = "当前 $m=" + m.toFixed(1) + "$：朴素汇总的 Ⅰ 类错误为 $" + t1.toFixed(4) +
        "$，比 0.025 高 $" + ((t1 - 0.025) * 100).toFixed(2) +
        "$ 个百分点；Lehmacher–Wassmer 仍为 $0.025$。$m$ 越大，信息量变化越剧烈，朴素汇总的膨胀越严重。";
      if (window.renderMathInElement) {
        window.renderMathInElement(readout, { delimiters: [{ left: "$", right: "$", display: false }] });
      }
    }
    mIn.addEventListener("input", draw);
    draw();
  }
  (window.__viz = window.__viz || []).push(init);
})();
</script>
```

**读图要点**：
- 在 $m=4$ 时，朴素汇总的 Ⅰ 类错误约为 0.0338，比名义 0.025 高 35%。
- 曲线在 $m=2$ 时接近 0.025：此时没有信息量变化，朴素汇总与 LW 都正确。
- 信息量变化越大（$m$ 越大），朴素汇总越失控；LW 的固定权重组合统计量始终精确。
- 注意这是一个**极端教学规则**（$Z_1$ 高反而减少信息量），目的是放大效应。真实的样本量重估通常不会这么剧烈，但方向相同。

---

## 23.8 自适应试验终止后的推断

### 23.8.1 设定与难点

设试验最多有 $K$ 次分析。第 $k$ 阶段新增信息给出
$$
Z^{(k)}\mid \mathcal I^{(k)}\sim N(\theta\sqrt{\mathcal I^{(k)}},1),
\qquad k=1,\ldots,K,
$$
且给定 $\mathcal I^{(k)}$ 后 $Z^{(k)}$ 与既往数据条件独立。$\mathcal I^{(k)}$ 可以依赖既往的 $Z^{(1)},\ldots,Z^{(k-1)}$ 与 $\mathcal I^{(1)},\ldots,\mathcal I^{(k-1)}$——这正是自适应的来源。

**三个难点**：
1. **样本空间复杂**：试验可能在任一分析停止，观测到的样本量和估计值都随停止点变化。
2. **反事实不明**：若数据不同，样本量会怎么改，可能没有唯一答案。
3. **排序不唯一**：要定义「哪个结果更极端」，必须选一个与检验一致的排序。不同排序给出不同的 P 值和置信区间。

**作者观点**：终止后的推断必须与检验的拒绝域一致。若检验用加权反正态组合统计量，排序就应按该统计量的大小；若检验用反卡方，排序就应按 P 值乘积。否则会出现「检验拒绝但置信区间包含 0」的矛盾。

### 23.8.2 两阶段试验后的 P 值

考虑 (23.8) 的截断加权反正态设计：第一阶段若 $Z^{(1)}\le a_1$ 接受，若 $Z^{(1)}\ge b_1$ 拒绝；否则进入第二阶段，若
$$
w_1Z^{(1)}+w_2Z^{(2)}\ge b_2
$$
拒绝。把结果记为 $(T,Z)$，其中 $T\in\{1,2\}$ 是停止的分析，$Z=(Z^{(1)},\ldots,Z^{(T)})$。

**分阶段排序** (23.14)：称 $(t',z')\succ(t,z)$，若以下任一条件成立：
$$
\begin{aligned}
&\text{(i)} && t'=t=1 &&\text{且 } z'^{(1)}\ge z^{(1)},\\
&\text{(ii)} && t'=t=2 &&\text{且 } w_1z'^{(1)}+w_2z'^{(2)}\ge w_1z^{(1)}+w_2z^{(2)},\\
&\text{(iii)} && t'=1,\ t=2 &&\text{且 } z'^{(1)}\ge b_1,\\
&\text{(iv)} && t'=2,\ t=1 &&\text{且 } z^{(1)}\le a_1.
\end{aligned}
\tag{23.14}
$$
直观解释：
- 都在第一阶段停止：$Z^{(1)}$ 越大越极端。
- 都在第二阶段停止：组合统计量越大越极端。
- 一个在第一阶段拒绝、另一个进入第二阶段：前者更极端。
- 一个在第一阶段接受、另一个进入第二阶段：后者更极端。

观测到 $(t^*,z^*)$ 后，单侧 P 值为
$$
P=\Pr_{\theta=0}\{(T,Z)\succ(t^*,z^*)\}.
\tag{23.15}
$$
在 $\theta=0$ 下 $Z^{(1)},Z^{(2)}$ 独立标准正态，所以 (23.15) 可以用一维积分精确计算。

**教学推导（三种情形）**：
1. **第一阶段拒绝**（$t^*=1,z^*\ge b_1$）：没有第二阶段，P 值为
$$
P=1-\Phi(z^*).
$$
2. **第一阶段接受**（$t^*=1,z^*\le a_1$）：比它更极端的结果包括「第一阶段 Z 更大」以及「进入第二阶段并拒绝」：
$$
P=1-\Phi(z^*)+\int_{a_1}^{b_1}\left\{1-\Phi\left(\frac{b_2-w_1z}{w_2}\right)\right\}\phi(z)\,dz.
\tag{T23.9}
$$
3. **第二阶段停止**（$t^*=2$）：只有第二阶段拒绝且组合统计量不小于观测值的结果更极端：
$$
P=\int_{a_1}^{b_1}\left[1-\Phi\left(z_2^*+\frac{w_1}{w_2}(z-z_1^*)\right)\right]\phi(z)\,dz.
\tag{T23.10}
$$
这三个式子不是原书编号公式，而是把 (23.15) 的排序展开成可直接计算的形式。

**反卡方版本** (23.16)：若用 (23.7) 的截断 Fisher 设计，排序条件改为
$$
\begin{aligned}
&\text{(i)} && t'=t=1 &&\text{且 } p'^{(1)}\le p^{(1)},\\
&\text{(ii)} && t'=t=2 &&\text{且 } p'^{(1)}p'^{(2)}\le p^{(1)}p^{(2)},\\
&\text{(iii)} && t'=1,\ t=2 &&\text{且 } p'^{(1)}\le c_1,\\
&\text{(iv)} && t'=2,\ t=1 &&\text{且 } p^{(1)}\ge d_1.
\end{aligned}
\tag{23.16}
$$
P 值仍由 (23.15) 定义，只是「更极端」换成乘积更小。

### 23.8.3 两阶段试验后的置信区间

构造等尾 $(1-\alpha)$ 置信区间的方法与第 9.5 节相同：对每个 $\theta_0$，构造一个双侧水平 $\alpha$ 的检验 $H:\theta=\theta_0$；置信区间是所有未被拒绝的 $\theta_0$。

对给定的 $\theta_0$，找到结果对 $(t_u(\theta_0),z_u(\theta_0))$ 与 $(t_\ell(\theta_0),z_\ell(\theta_0))$，使得
$$
\Pr_{\theta=\theta_0}\{(T,Z)\succeq(t_u,z_u)\}=\alpha/2,
\qquad
\Pr_{\theta=\theta_0}\{(T,Z)\preceq(t_\ell,z_\ell)\}=\alpha/2.
$$
接受域为
$$
A(\theta_0)=\{(t,z):(t_\ell,z_\ell)\prec(t,z)\prec(t_u,z_u)\},
$$
置信区间为
$$
\{\theta_0:(T,Z)\in A(\theta_0)\}.
$$
若 $t_u(\theta_0)=2$，满足 $w_1z_u^{(1)}+w_2z_u^{(2)}=$ 常数的结果在排序中地位相同，可任选一个代表。

**与成组序贯检验的一致性**：排序 (23.14) 与双侧成组序贯检验 $H_0:\theta=0$ 对 $\theta\ne0$、或单侧检验 $H_0:\theta\le0$ 对 $\theta>0$ 一致。因此：
- 双侧 $(1-\alpha)$ 置信区间不含 0，当且仅当双侧成组序贯检验在水平 $\alpha$ 拒绝 $H_0:\theta=0$。
- 单侧水平 $\alpha$ 检验拒绝 $H_0:\theta\le0$，当且仅当 $(1-2\alpha)$ 置信区间完全位于 0 之上。

**为什么是 $1-2\alpha$？** 因为单侧检验把全部 $\alpha$ 放在上尾；对应的等尾区间每尾放 $\alpha$，总共 $2\alpha$。若用 95% 区间判断单侧 0.025 检验，区间会偏宽，导致「检验拒绝但区间包含 0」的矛盾。

**另一种表述**：令
$$
Z_0^{(1)}=Z^{(1)}-\theta_0\sqrt{\mathcal I^{(1)}},\qquad
Z_0^{(2)}=Z^{(2)}-\theta_0\sqrt{\mathcal I^{(2)}}.
$$
在 $\theta=\theta_0$ 下，$Z_0^{(1)},Z_0^{(2)}$ 独立标准正态。停止边界变为 $a_1-\theta_0\sqrt{\mathcal I^{(1)}}$ 与 $b_1-\theta_0\sqrt{\mathcal I^{(1)}}$。由于
$$
w_1Z_0^{(1)}+w_2Z_0^{(2)}
=w_1Z^{(1)}+w_2Z^{(2)}-\theta_0(\sqrt{\mathcal I^{(1)}}+\sqrt{\mathcal I^{(2)}}),
$$
排序与 (23.14) 完全相同，两种做法给出同一个置信区间。

### 23.8.4 多阶段试验后的 P 值

考虑 Lehmacher–Wassmer 设计 (23.11)，把 $Z_k$ 换成 (23.12) 的 $\tilde Z_k$。结果为 $(T,\tilde Z_T)$。分阶段排序：$(t',\tilde z')\succ(t,\tilde z)$，若
$$
\begin{aligned}
&\text{(i)} && t'=t &&\text{且 } \tilde z'\ge\tilde z,\\
&\text{(ii)} && t'<t &&\text{且 } \tilde z'\ge b_{t'},\\
&\text{(iii)} && t'>t &&\text{且 } \tilde z\le a_t.
\end{aligned}
\tag{T23.11}
$$
也就是：同一分析看组合统计量；更早分析且越上界更极端；更晚分析且当前越下界更极端。P 值为
$$
P=\Pr_{\theta=0}\{(T,\tilde Z_T)\succ(t^*,\tilde z^*)\}.
\tag{T23.12}
$$
在 $\theta=0$ 下 $\tilde Z_1,\ldots,\tilde Z_K$ 独立标准正态（因为它们是独立 $Z^{(k)}$ 的正交线性组合），所以可以用数值积分或递归计算。由构造，$\theta=0$ 时 $P$ 精确服从 $U(0,1)$。

**计算思路**：按停止分析 $t$ 分解。对每个 $t'<t^*$，计算 $\tilde Z_{t'}\ge b_{t'}$ 的概率；对 $t'=t^*$，计算同一分析中 $\tilde Z_{t^*}\ge\tilde z^*$ 且未提前停止的概率；对 $t'>t^*$，计算当前 $\tilde z^*\le a_{t^*}$ 时后续越上界的概率。每一项都是独立正态向量的矩形概率，可用递归数值积分。

### 23.8.5 多阶段试验后的置信区间

多阶段自适应试验的置信区间比 P 值困难得多。书中的精确解依赖三个限制：
1. 自适应只允许在**预先指定的一次分析** $J$ 处发生；
2. 对 $J$ 之后的阶段，预先指定**潜在信息量水平** $\mathcal I_P^{(J+1)},\ldots,\mathcal I_P^{(K)}$；
3. 用这些潜在信息量构造一个**参照检验**（reference test）。

**为什么需要潜在信息量？** 因为置信区间要反演一族假设 $H:\theta=\theta_0$。在自适应之后，实际信息量依赖所作的选择；若不预先固定一个参照序列，就无法在自适应之前无歧义地定义「拒绝 $H$ 的条件概率」。潜在信息量通常取原计划下各次分析的信息量估计。

**参照检验的排序**：与 (T23.11) 相同，但用 $\theta=\theta_0$ 下的组合统计量和潜在信息量计算。对每个 $\theta_0$，找到上、下结果对，使
$$
\Pr_{\theta=\theta_0}\{(T,\tilde Z_T)\succeq(t_u,\tilde z_u)\}=\alpha/2,
\qquad
\Pr_{\theta=\theta_0}\{(T,\tilde Z_T)\preceq(t_\ell,\tilde z_\ell)\}=\alpha/2.
$$

**条件拒绝概率**：在自适应分析 $J$ 处，给定 $\tilde Z_J=\tilde z_J$，定义
$$
\begin{aligned}
CP_1(\tilde z_J;\theta_0)
&=\Pr_{\theta=\theta_0}\{\text{在 }k\in\{J+1,\ldots,K\}\text{ 拒绝 }H:\theta=\theta_0\text{ 而支持 }\theta<\theta_0\mid\tilde Z_J=\tilde z_J\},\\
CP_2(\tilde z_J;\theta_0)
&=\Pr_{\theta=\theta_0}\{\text{在 }k\in\{J+1,\ldots,K\}\text{ 拒绝 }H:\theta=\theta_0\text{ 而支持 }\theta>\theta_0\mid\tilde Z_J=\tilde z_J\}.
\end{aligned}
$$
若 $CP_1=0$ 或 $1$，直接作出相应决定；若 $0<CP_1<1$，继续试验，到终止时计算「观测到如此低结果」的条件概率，若小于 $CP_1$ 则拒绝 $H$ 而支持 $\theta<\theta_0$。$CP_2$ 对称处理。

**关键点**：即使在实际试验中 $J$ 处什么也没改，也要按参照检验的 $CP_1,CP_2$ 执行。因为当前数据可能暗示未来信息量的走势；若用实际走势算条件概率，会偏离参照检验，破坏覆盖率的证明。

**作者观点**：这套方法看起来繁琐，但它是目前少数能在「自适应规则灵活」的前提下给出精确覆盖率的构造。Gao–Liu–Mehta (2013) 的方法用未来信息量的预测值，因此在信息量不可预测时只能是近似；参照检验通过预先固定潜在信息量避免了这个问题。

### 23.8.6 两阶段试验后的点估计

**MLE 的偏倚**。设两组正态响应，方差 $\sigma^2=9$ 已知，$\theta=\mu_A-\mu_B$，$\alpha=0.025$，每组 140 例时在 $\theta=1$ 处功效 0.8。两阶段：
- 第一阶段每组 $n_1=70$，得到 $\hat\theta^{(1)}$；
- 若 $\hat\theta^{(1)}<0.5$，第二阶段每组 $n_2=210$；否则 $n_2=70$；
- 用等权 $w_1=w_2=1/\sqrt2$ 的加权反正态组合检验。

第二阶段估计 $\hat\theta^{(2)}$ 后，MLE 为
$$
\hat\theta_{ML}=\frac{n_1\hat\theta^{(1)}+n_2\hat\theta^{(2)}}{n_1+n_2}.
$$
偏倚函数
$$
b_{ML}(\theta)=\mathbb E_\theta(\hat\theta_{ML})-\theta.
\tag{23.18}
$$
可以写成
$$
b_{ML}(\theta)=\int_{-\infty}^{\infty}
\frac{n_1(x-\theta)}{n_1+n_2(x)}
\,\phi\left(\frac{x-\theta}{\sigma_1}\right)\frac{dx}{\sigma_1},
\qquad
\sigma_1=\sqrt{\frac{2\sigma^2}{n_1}}=0.5071.
\tag{T23.13}
$$
**推导**：给定第一阶段估计 $\hat\theta^{(1)}=x$，$n_2=n_2(x)$ 确定；$\hat\theta^{(2)}$ 的条件期望是 $\theta$。于是
$$
\mathbb E(\hat\theta_{ML}\mid x)
=\frac{n_1x+n_2(x)\theta}{n_1+n_2(x)}
=\theta+\frac{n_1(x-\theta)}{n_1+n_2(x)}.
$$
对 $x\sim N(\theta,\sigma_1^2)$ 积分即得 (T23.13)。

**表 23.7　两阶段自适应样本量设计的 MLE 偏倚（本讲 R 复算）**

| $\theta$ | $-1.0$ | $-0.5$ | $0.0$ | $0.5$ | $1.0$ | $1.5$ | $2.0$ | $2.5$ |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| $b_{ML}(\theta)$ | 0.0006 | 0.0072 | 0.0311 | 0.0506 | 0.0311 | 0.0072 | 0.0006 | 0.0000 |

最大偏倚为 $0.0506$（书中记为 $0.051$），出现在 $\theta=0.5$。Brannath、König 与 Bauer (2006) 证明，此类两阶段设计的偏倚绝对值不超过第一阶段估计标准差的 40%：
$$
|b_{ML}(\theta)|\le0.4\sqrt{\frac{2\sigma^2}{n_1}}
=0.4\times0.5071=0.2028.
$$
书中记为 $0.203$。实际最大偏倚 $0.0506$ 远小于这个上界。

**图 23.6** 用 R 导出的网格数据画偏倚曲线。拖动 $\theta$ 查看该点的偏倚；峰值在 $\theta=0.5$。

<script src="assets/ch23-data.js"></script>
<div class="viz" data-viz>
  <div class="viz-head">
    <p class="viz-title">图 23.6　两阶段自适应样本量设计的 MLE 偏倚</p>
    <p class="viz-sub">$n_1=70$，$\hat\theta^{(1)}<0.5$ 时 $n_2=210$，否则 $n_2=70$；$\sigma^2=9$。曲线由 (T23.13) 数值积分，非原书数据。</p>
  </div>
  <div class="viz-body">
    <div class="viz-controls">
      <div class="ctl">
        <label for="f236-theta">真实效应 $\theta$ <output id="f236-theta-out">0.50</output></label>
        <input type="range" id="f236-theta" min="-1" max="2.5" step="0.05" value="0.5">
      </div>
    </div>
    <div id="f236-fig"></div>
    <div class="viz-readout prose" id="f236-readout"></div>
    <div class="viz-legend">
      <span class="item"><span class="swatch" style="background:var(--series-1)"></span>$b_{ML}(\theta)$</span>
      <span class="item"><span class="swatch" style="background:var(--series-2)"></span>峰值</span>
    </div>
  </div>
</div>
<script>
(function () {
  function init() {
    var host = document.getElementById("f236-fig");
    if (!host || !window.Sequential || !window.CH23) return;
    var S = window.Sequential;
    var data = window.CH23.bias;
    var tIn = document.getElementById("f236-theta");
    var tOut = document.getElementById("f236-theta-out");
    var readout = document.getElementById("f236-readout");
    var pts = data.theta.map(function (t, i) { return [t, data.bias[i]]; });
    function biasAt(x) {
      for (var i = 1; i < pts.length; i++) {
        if (pts[i][0] >= x) {
          var t = (x - pts[i - 1][0]) / (pts[i][0] - pts[i - 1][0]);
          return pts[i - 1][1] + t * (pts[i][1] - pts[i - 1][1]);
        }
      }
      return pts[pts.length - 1][1];
    }
    function draw() {
      var th = +tIn.value;
      tOut.textContent = th.toFixed(2);
      var chart = new S.Chart(host, {
        height: 330, xLabel: "θ", yLabel: "偏倚",
        xDomain: [-1.2, 2.7], yDomain: [-0.01, 0.07], xTicks: 5, yTicks: 5,
        yFormat: function (v) { return v.toFixed(2); }
      });
      chart.setScales([-1.2, 2.7], [-0.01, 0.07]).axes();
      chart.hline(0, { color: "var(--line-strong)", dash: "3 4" });
      chart.line(pts, { color: "var(--series-1)", width: 2.6 });
      chart.vline(th, { color: "var(--ink-3)", dash: "3 4" });
      var b = biasAt(th);
      chart.dots([[th, b]], { color: "var(--series-1)", r: 5 });
      var peak = data.theta[data.bias.indexOf(Math.max.apply(null, data.bias))];
      chart.dots([[peak, data.maxBias]], { color: "var(--series-2)", r: 5 });
      chart.label(peak + 0.06, data.maxBias + 0.004, "峰值 " + data.maxBias.toFixed(3), { color: "var(--series-2)" });
      readout.innerHTML = "在 $\\theta=" + th.toFixed(2) + "$ 处：$b_{ML}=" + b.toFixed(4) +
        "$。最大偏倚 $" + data.maxBias.toFixed(4) + "$ 出现在 $\\theta=" + peak.toFixed(2) +
        "$；40% 上界为 $\\pm" + data.bound.toFixed(4) + "$（在图外）。";
      if (window.renderMathInElement) {
        window.renderMathInElement(readout, { delimiters: [{ left: "$", right: "$", display: false }] });
      }
    }
    tIn.addEventListener("input", draw);
    draw();
  }
  (window.__viz = window.__viz || []).push(init);
})();
</script>

**读图要点**：
- 偏倚在 $\theta=0.5$ 附近最大。这正是「第一阶段估计刚好低于 0.5、触发大样本第二阶段」的概率质量最集中之处：一旦触发，MLE 给第一阶段估计的权重只有 $70/280=1/4$，但选择效应仍使它偏正。
- 曲线两端偏倚趋于 0：$\theta$ 很负时几乎必然触发第二阶段，$\theta$ 很正时几乎必然不触发，选择效应都减弱。
- 上界 $\pm0.203$ 比实际曲线大得多；上界是「最坏情况」保证，不是典型偏倚。

**无偏凸组合**。若设计不允许提前停止，$\hat\theta^{(1)}$ 与 $\hat\theta^{(2)}$ 总能观测到，二者都是 $\theta$ 的无偏估计。因此任何预先指定 $u\in(0,1)$ 的凸组合
$$
\hat\theta=u\hat\theta^{(1)}+(1-u)\hat\theta^{(2)}
\tag{23.19}
$$
都是无偏的。若计划样本量为 $n_1^*,n_2^*$，取
$$
u=w_1^2=\frac{n_1^*}{n_1^*+n_2^*},\qquad
1-u=w_2^2=\frac{n_2^*}{n_1^*+n_2^*},
$$
则在 $n_1=n_1^*$、$n_2=n_2^*$ 时它恰好等于 MLE；样本量偏离计划时，它仍无偏，但不再等于 MLE。

**Whitehead 校正**。有提前停止时，只有被停止规则选中的 $\hat\theta_{ML}$ 被观测到，不能简单做凸组合。Whitehead (1986a) 的一步校正为
$$
\bar\theta=\hat\theta_{ML}-b(\hat\theta_{ML}),
\tag{23.20}
$$
其中 $b(\cdot)$ 是偏倚函数。书中的多阶段例子用 100 万次模拟、在 $\theta\in\{-4,-3.9,\ldots,6\}$ 上估计 $b_{ML}(\theta)$，再插值得到 $b(\hat\theta_{ML})$。结果是：未校正 MLE 的偏倚最高达效应量 $\theta=1$ 的 14%，最低到 $-19\%$；校正后在 $-4\%$ 到 $3\%$ 之间。即使使用非自适应设计的偏倚函数做校正，结果也非常接近——说明该方法对样本量规则的具体形式不敏感。

**中位无偏估计**。若 $(\theta_L,\theta_U)$ 是等尾 $(1-\alpha)$ 区间，则
$$
\Pr\{\theta_L\ge\theta\}=\Pr\{\theta_U\le\theta\}=\alpha/2.
\tag{23.21}
$$
取 $\alpha/2=0.5$，即用「50% 置信区间」的两个端点重合处的值
$$
\hat\theta_{Med}=\theta_L=\theta_U,
$$
则
$$
\Pr\{\hat\theta_{Med}\le\theta\}=\Pr\{\hat\theta_{Med}\ge\theta\}=0.5,
$$
所以 $\hat\theta_{Med}$ 是中位无偏的。只要有构造置信区间的方法，就能构造中位无偏估计；缺点是它依赖区间构造，计算量较大。

### 23.8.7 多阶段试验后的 RCI

第 10 章的重复置信区间（RCI）可以监测试验、为提前停止提供依据，而不需要预先规定正式停止规则。自适应试验的 RCI 构造反而更简单，因为只要求「不发生提前停止时」有覆盖率。

设双侧 Lehmacher–Wassmer 检验为
$$
\begin{aligned}
&\text{第 }k=1,\ldots,K-1\text{ 次分析后：}\\
&\quad |\tilde Z_k|\ge c_k &&\text{停止，拒绝 }H,\\
&\quad \text{否则} &&\text{进入下一组};\\
&\text{第 }K\text{ 次分析后：}\\
&\quad |\tilde Z_K|\ge c_K &&\text{停止，拒绝 }H,\\
&\quad |\tilde Z_K|<c_K &&\text{停止，接受 }H.
\end{aligned}
\tag{23.22}
$$
$c_1,\ldots,c_K$ 的选取使 $H$ 为真时拒绝概率为 $\alpha$。

在第 $k$ 次分析，得到阶段估计 $\hat\theta^{(k)}$ 与信息量 $\mathcal I^{(k)}$，假设
$$
\hat\theta^{(k)}\mid \hat\theta^{(1)},\ldots,\hat\theta^{(k-1)},\mathcal I^{(1)},\ldots,\mathcal I^{(k)}
\sim N\left(\theta,\frac{1}{\mathcal I^{(k)}}\right).
$$
对假设 $H:\theta=\theta_0$，定义
$$
Z^{(k)}(\theta_0)=(\hat\theta^{(k)}-\theta_0)\sqrt{\mathcal I^{(k)}},
\qquad
\tilde Z^{(k)}(\theta_0)=\frac{\sum_{i=1}^k w_iZ^{(i)}(\theta_0)}
{\sqrt{\sum_{i=1}^k w_i^2}}.
$$
把 $\tilde Z^{(k)}(\theta_0)$ 代入 (23.22) 的停止规则，反演得到
$$
I_k=\{\theta_0:|\tilde Z^{(k)}(\theta_0)|<c_k\}.
$$
这些 $I_k$ 构成 $(1-\alpha)$ 水平的 RCI 序列。

**代数化简**：$I_k$ 的中心是
$$
\hat\theta_k=\frac{\sum_{i=1}^k w_i\sqrt{\mathcal I^{(i)}}\,\hat\theta^{(i)}}
{\sum_{i=1}^k w_i\sqrt{\mathcal I^{(i)}}},
$$
半宽是
$$
\frac{\sqrt{\sum_{i=1}^k w_i^2}}{\sum_{i=1}^k w_i\sqrt{\mathcal I^{(i)}}}\,c_k.
$$
于是
$$
I_k=\left(\hat\theta_k-
\frac{\sqrt{\sum_{i=1}^k w_i^2}}{\sum_{i=1}^k w_i\sqrt{\mathcal I^{(i)}}}\,c_k,\
\hat\theta_k+
\frac{\sqrt{\sum_{i=1}^k w_i^2}}{\sum_{i=1}^k w_i\sqrt{\mathcal I^{(i)}}}\,c_k\right).
\tag{T23.14}
$$

**表 23.8　RCI 数值例子（教学构造，$K=2$，$w_1=w_2=1/\sqrt2$，$c_1=c_2=1.96$）**

| 量 | 数值 |
|---|---:|
| $\mathcal I^{(1)},\mathcal I^{(2)}$ | 1, 2 |
| $\hat\theta^{(1)},\hat\theta^{(2)}$ | 1.00, 1.20 |
| 中心 $\hat\theta_2$ | 1.1172 |
| 半宽 | 1.1481 |
| 95% RCI | $(-0.0310,\ 2.2653)$ |

计算：
$$
\hat\theta_2=\frac{0.7071(1)(1.00)+0.7071(1.4142)(1.20)}
{0.7071(1)+0.7071(1.4142)}
=\frac{0.7071+1.2000}{1.7071}=1.1172,
$$
$$
\text{半宽}=\frac{\sqrt{0.5+0.5}}{1.7071}\times1.96=1.1481.
$$
**注意**：这里的 $c_k=1.96$ 是为了演示公式而取的固定值，不是两次分析的成组序贯边界。真实 RCI 的 $c_k$ 应按 (23.22) 的联合分布选取，通常早期 $c_k$ 更大。

**教学补充**：RCI 的覆盖率只要求「不提前停止时」成立，所以自适应修改不会破坏它——修改后的未来数据仍用同一套权重和边界反演。这是 RCI 相对于终止后置信区间的一大优势：后者需要处理「停止点本身依赖数据」的问题，前者只需要每个分析点的边际覆盖。

---

## 23.9 方法选择与实践建议

### 23.9.1 什么时候用哪种方法

**表 23.9　自适应方法的选择**

| 场景 | 推荐方法 | 理由 |
|---|---|---|
| 只有期中停止，信息量可预测 | 成组序贯 + 错误消耗 | 最简单，边界和推断方法成熟 |
| 期中停止 + 样本量重估，希望精确 Ⅰ 类错误 | Lehmacher–Wassmer | 固定权重，边界透明，终止后有 P 值/CI/RCI |
| 样本量重估，方差未知 | 两阶段组合检验（Fisher 或反正态） | 阶段 t 统计量独立，精确控制 |
| 未预期调整，没有预先设计 | CRP | 唯一能在灵活修改下保持错误率的原则；但需知道反事实 |
| 信息量不可预测（生存数据） | 预先指定组合检验权重 | 避免 CRP 对未来信息量的依赖 |
| 需要监测但不想定正式停止规则 | RCI | 只要求不停止时的覆盖率 |

### 23.9.2 监管与可重复性

**作者观点**：自适应设计不是「先做再说」的许可证。FDA 和 EMA 都要求：
- 自适应方案在试验启动前完整指定；
- 期中分析的次数、时点、可能修改的方面、决策规则都要写清楚；
- 修改次数应当有限；
- 统计方法要能证明 Ⅰ 类错误受控。

**教学补充**：组合检验的「精确控制」有一个前提——权重和阶段数预先固定。若在看到数据后才决定用 Fisher 还是反正态、用两阶段还是三阶段，Ⅰ 类错误就不再受控。这一点在 23.7.3 节的递归例子中已经演示：同样的三个 P 值，用 $\chi^2_4$ 递归合并是合法的，用 $\chi^2_6$ 直接合并是非法的。

### 23.9.3 一个容易忽略的问题：检验效能函数可能非单调

Jennison 与 Turnbull (2003) 给出例子：某些自适应设计的功效函数不是 $\theta$ 的单调递增函数。也就是说，真实效应更大时，功效反而可能更低。这听起来违反直觉，但在自适应设计中确实可能发生：样本量规则依赖期中估计，而期中估计的分布随 $\theta$ 移动，可能在某些 $\theta$ 处触发「不利」的样本量选择。

**实践建议**：不要只看 $\theta=0$ 和 $\theta=\delta$ 两点的功效；用模拟画出整个功效曲线，检查它在 $[0,\delta]$ 上是否单调、在 $\delta$ 附近是否达到目标。书中的 23.2 节之所以要仔细证明 $\theta\le0$ 时 Ⅰ 类错误受控，正是因为自适应下许多「显然」的性质不再成立。

---

## 案例

### 案例 23.1　同一组 P 值，三种结论

**教学构造，非原书数据。** 两个独立研究检验同一个单侧假设，得到
$$
P^{(1)}=0.060,\qquad P^{(2)}=0.055.
$$

**第一步：Fisher。**
$$
P^{(1)}P^{(2)}=0.0033,\qquad
-2\log(0.0033)=11.4277.
$$
$\chi^2_4$ 的 0.975 分位数为 9.4877，所以 $11.4277>9.4877$，拒绝。整体 P 值
$$
1-F_{\chi^2_4}(11.4277)=0.0222.
$$

**第二步：反正态。**
$$
Z^{(1)}=1.5548,\quad Z^{(2)}=1.5982,\quad
\frac{Z^{(1)}+Z^{(2)}}{\sqrt2}=2.2295>1.960.
$$
整体 P 值 $1-\Phi(2.2295)=0.0129$。

**第三步：最大 P 值。**
$$
\max(0.060,0.055)=0.060<0.1581=0.025^{1/2},
$$
整体 P 值 $0.060^2=0.0036$。

三种方法都拒绝，但整体 P 值从 $0.0036$ 到 $0.0222$ 不等。**这不是计算错误**：它们对「证据结构」的假设不同。最大 P 值要求两个研究都过线；Fisher 允许一个很强、一个较弱；反正态按 Z 值平均。

**第四步：把第二个 P 值改成 0.12。** 此时
$$
P^{(1)}P^{(2)}=0.0072,\qquad
-2\log(0.0072)=9.866,\qquad
p_{\text{Fisher}}=0.0427;
$$
$$
\frac{1.5548+1.1750}{\sqrt2}=1.9299,\qquad
p_{\text{inv}}=0.0268;
$$
$$
\max(0.060,0.120)=0.120<0.1581,\qquad
p_{\max}=0.0144.
$$
Fisher 和反正态都不拒绝，最大 P 值拒绝。原因：最大 P 值只要求两个都不太差；Fisher 和反正态要求合起来足够强。**如果方案规定「两项研究都必须显著」，最大 P 值更贴合；如果规定「合并证据」，Fisher/反正态更合适。方法必须在看数据前选定。**

### 案例 23.2　方差未知时的两阶段组合检验

**教学构造，非原书数据。** 两组正态响应，方差未知。第一阶段每组 $n_1=50$，观测到
$$
\hat\theta_1=0.60,\qquad \hat\sigma_1=3.2.
$$
第一阶段 t 统计量
$$
t_1=\frac{0.60}{\sqrt{2(3.2)^2/50}}=0.9375,\qquad df=98,
$$
单侧 P 值 $P^{(1)}=0.1754$。

根据 $\hat\sigma_1=3.2$ 重新规划，第二阶段每组 $n_2=90$。观测到
$$
\hat\theta_2=0.90,\qquad \hat\sigma_2=3.0,
$$
$$
t_2=\frac{0.90}{\sqrt{2(3.0)^2/90}}=2.0125,\qquad df=178,
$$
单侧 P 值 $P^{(2)}=0.0228$。

**Fisher 组合**：
$$
-2\log(0.1754\times0.0228)=11.0399,\qquad
p_{\text{Fisher}}=1-F_{\chi^2_4}(11.0399)=0.0261.
$$
在 $\alpha=0.025$ 下**不拒绝**。

**等权反正态组合**：
$$
Z^{(1)}=0.9330,\quad Z^{(2)}=1.9983,\quad
\frac{Z^{(1)}+Z^{(2)}}{\sqrt2}=2.0728,\qquad
p_{\text{inv}}=0.0191.
$$
在 $\alpha=0.025$ 下**拒绝**。

同一个试验、同一组阶段 P 值，两种组合规则在边界上给出相反结论。这不是悖论：它们检验的拒绝域形状不同（图 23.1）。**方案必须预先指定用哪一种**；看到数据后再选，Ⅰ 类错误不再受控。若预先指定 Fisher，则 $0.0261>0.025$ 是合法的「不拒绝」，不能因为反正态会拒绝就改用反正态。

**关于 Ⅰ 类错误**：在 $\theta=0$ 下，两阶段的 t 统计量基于独立数据，$P^{(1)}$ 与 $P^{(2)}$ 独立均匀；Fisher 检验的 Ⅰ 类错误恰好为 $0.025$。这正是组合检验相对于第 18 章近似方差重估程序的优点。

### 案例 23.3　未预期调整后的 CRP 判定

**教学构造，非原书数据。** 原计划每组 $N=200$，$\alpha=0.025$。在每组 $n_1=120$ 时做了一次未预期分析，得到
$$
z_1=1.00,\qquad p_1=0.1587.
$$
原计划剩余每组 80 例；研究者决定增加到 120 例。由 (T23.6)，
$$
\tilde A(p_1)=\Phi\left(\frac{1.00\sqrt{120}-1.96\sqrt{200}}{\sqrt{80}}\right)
=\Phi(-1.8738)=0.0305.
$$
修改后，只用新增的 120 例计算单侧 P 值。假设观察到 $z_2=1.8$，则
$$
p_2=1-\Phi(1.8)=0.0359>0.0305.
$$
按 CRP，**不拒绝** $H_0$。

**如果按朴素汇总**：
$$
Z_{\text{naive}}=\frac{1.00+1.80}{\sqrt2}=1.9799,\qquad
p_{\text{naive}}=0.0239<0.025,
$$
会拒绝。两者结论相反。CRP 的 $0.0305$ 才是保持总体 Ⅰ 类错误的关键；朴素汇总忽略了「样本量是在看到 $z_1$ 后改的」这一事实。

**对原计划 $N$ 的敏感性**：
- 若「不做修改」最终只能做到 $N=160$，则
$$
\tilde A=\Phi\left(\frac{10.954-24.788}{\sqrt{40}}\right)=\Phi(-2.187)=0.0144,
$$
更严格，仍不拒绝。
- 若原计划本来就是 $N=240$，则
$$
\tilde A=\Phi\left(\frac{10.954-30.364}{\sqrt{120}}\right)=\Phi(-1.771)=0.0383,
$$
此时 $p_2=0.0359<0.0383$，会拒绝。

**结论**：CRP 的判定依赖「不修改时研究会怎样」这个反事实。方案中应预先写清原计划；若写不清，改用预先指定权重的组合检验。

---

## 练习

<div class="exercise">
<div class="ex-num">练习 23.1　推导反卡方统计量的零分布</div>
<p>设 $P\sim U(0,1)$。证明 $-2\log P\sim\chi^2_2$，并由此说明 $K$ 个独立 P 值的 Fisher 统计量服从 $\chi^2_{2K}$。</p>
<details><summary>展开答案</summary>
<div>
<p>令 $Y=-\log P$。对 $y>0$，</p>
<p>$$\Pr(Y>y)=\Pr(P<e^{-y})=e^{-y},$$</p>
<p>所以 $Y\sim\operatorname{Exp}(1)$，密度 $f_Y(y)=e^{-y}$。再令 $W=2Y$，则</p>
<p>$$\Pr(W>w)=\Pr(Y>w/2)=e^{-w/2},$$</p>
<p>这正是 $\chi^2_2$ 的生存函数（均值为 2 的指数分布）。独立情形下，$-2\sum\log P^{(k)}$ 是 $K$ 个独立 $\chi^2_2$ 之和，故为 $\chi^2_{2K}$。</p>
<p><strong>关键点</strong>：自由度是 $2K$，不是 $K$；每个 P 值贡献 2 个自由度。</p>
</div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 23.2　Fisher 组合的数值计算</div>
<p>设 $K=2$，$P^{(1)}=0.04$，$P^{(2)}=0.03$，$\alpha=0.025$。计算 Fisher 统计量与整体 P 值，判断是否拒绝。</p>
<details><summary>展开答案</summary>
<div>
<p>乘积 $0.04\times0.03=0.0012$。统计量</p>
<p>$$-2\log(0.0012)=13.457.$$</p>
<p>$\chi^2_4$ 的生存函数在 $13.457$ 处为</p>
<p>$$e^{-6.7285}(1+6.7285)=0.001195\times7.7285=0.00924.$$</p>
<p>整体 P 值约 $0.0092<0.025$，拒绝。临界值 $\exp(-\chi^2_4(0.025)/2)=0.003804$；乘积 $0.0012<0.003804$，与 P 值结论一致。</p>
</div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 23.3　反正态与最大 P 值</div>
<p>对练习 23.2 的同一组 P 值，计算等权反正态和最大 P 值的整体 P 值。三种方法中哪一种给出的证据最强？这是否意味着它最好？</p>
<details><summary>展开答案</summary>
<div>
<p>反正态：$Z^{(1)}=1.7507$，$Z^{(2)}=1.8808$，</p>
<p>$$\frac{1.7507+1.8808}{\sqrt2}=2.5674,\qquad p=1-\Phi(2.5674)=0.00513.$$</p>
<p>最大 P 值：$\max(0.04,0.03)=0.04$，整体 P 值 $0.04^2=0.0016$。</p>
<p>数值上最大 P 值最小，但这不表示它「最好」。它要求两个研究都达到 $0.158$，在两项研究都中等显著时很有效；若一项很强、另一项很弱（例如 $0.001$ 与 $0.20$），它会失败，而 Fisher 可能成功。方法的选择取决于备择假设的结构，必须在看数据前决定。</p>
</div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 23.4　条件不变性推出独立性</div>
<p>设 $P^{(k)}\mid D(k)\sim U(0,1)$ 对 $D(k)$ 的每个取值都成立。证明 $P^{(k)}$ 与 $D(k)$ 独立，并说明为什么这推出各阶段 P 值相互独立。</p>
<details><summary>展开答案</summary>
<div>
<p>对任意 $p\in[0,1]$ 和任意由 $D(k)$ 生成的 event $A$，</p>
<p>$$\Pr(P^{(k)}\le p,\ A)=\mathbb E\{1_A\Pr(P^{(k)}\le p\mid D(k))\}=\mathbb E(1_A p)=p\Pr(A).$$</p>
<p>右边等于 $\Pr(P^{(k)}\le p)\Pr(A)$，所以 $P^{(k)}$ 与 $D(k)$ 独立。</p>
<p>对 $k=1,\ldots,K$，$D(k)$ 包含 $P^{(1)},\ldots,P^{(k-1)}$；因此 $P^{(k)}$ 与此前所有 P 值独立。逐次应用即得联合密度为 1，即相互独立且都服从 $U(0,1)$。</p>
<p><strong>注意</strong>：这只在 $\theta=0$ 下成立；备择假设下阶段 P 值一般不独立。</p>
</div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 23.5　p-clud 与耦合</div>
<p>设离散 P 值在 $\theta=0$ 下取值为 $0.05,0.20,1$，概率分别为 $0.05,0.15,0.80$。验证它满足 p-clud，并构造耦合变量 $\tilde P\le P$ 且 $\tilde P\sim U(0,1)$。</p>
<details><summary>展开答案</summary>
<div>
<p>累积概率：$\Pr(P\le0.05)=0.05$，$\Pr(P\le0.20)=0.20$，$\Pr(P\le1)=1$，在每个跳点上都等于 $p$，所以满足 p-clud（且是等号）。</p>
<p>取 $Y\sim U(0,1)$，按 (T23.2) 分段：</p>
<p>$$P=0.05:\ \tilde P=0.05Y\in[0,0.05];$$</p>
<p>$$P=0.20:\ \tilde P=0.05+0.15Y\in[0.05,0.20];$$</p>
<p>$$P=1:\ \tilde P=0.20+0.80Y\in[0.20,1].$$</p>
<p>每段的长度等于该取值的概率，所以 $\tilde P$ 在 $[0,1]$ 上均匀；逐段有 $\tilde P\le P$。因此基于 $P$ 的检验拒绝得比基于 $\tilde P$ 的检验少，Ⅰ 类错误不超过 $\alpha$。</p>
</div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 23.6　$\theta<0$ 时的 Ⅰ 类错误</div>
<p>设 $\theta<0$，每个 $P^{(k)}\mid D(k)$ 随机大于 $U(0,1)$。说明为什么基于原 P 值的组合检验 Ⅰ 类错误不超过 $\alpha$。</p>
<details><summary>展开答案</summary>
<div>
<p>令 $F_k(p)=\Pr(P^{(k)}\le p\mid D(k))\le p$。定义 $\tilde P^{(k)}=F_k(P^{(k)})$（离散时用摊平）。则 $\tilde P^{(k)}\mid D(k)\sim U(0,1)$，且 $\tilde P^{(k)}\le P^{(k)}$。</p>
<p>由条件不变性，$\tilde P^{(1)},\ldots,\tilde P^{(K)}$ 独立均匀。对它们施加水平 $\alpha$ 的组合检验，Ⅰ 类错误为 $\alpha$。由于 $\tilde P^{(k)}\le P^{(k)}$，凡基于 $P$ 的检验拒绝的，基于 $\tilde P$ 的检验也拒绝；所以基于 $P$ 的检验拒绝概率不超过 $\alpha$。</p>
<p>这对整个复合原假设 $\theta\le0$ 成立，不只在 $\theta=0$。</p>
</div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 23.7　截断 Fisher 设计的常数</div>
<p>设 $\alpha=0.05$，$c_1=0.02$，$d_1=0.60$。求 $c_2$，并验证拒绝域面积等于 $0.05$。$c_1$ 是否满足 $c_\alpha\le c_1<\alpha$？</p>
<details><summary>展开答案</summary>
<div>
<p>$$c_2=\frac{\alpha-c_1}{\log(d_1/c_1)}=\frac{0.05-0.02}{\log(0.60/0.02)}=\frac{0.03}{3.4012}=0.00882.$$</p>
<p>面积：</p>
<p>$$c_1+c_2\log(d_1/c_1)=0.02+0.00882(3.4012)=0.02+0.03=0.05.$$</p>
<p>$\chi^2_4(0.05)=9.4877$，$c_\alpha=e^{-9.4877/2}=0.00871$。所以 $0.00871\le0.02<0.05$，满足条件。</p>
<p><strong>注意</strong>：$c_2=0.00882$ 略大于 $c_\alpha=0.00871$，这是允许的；条件只要求 $c_2<c_1=0.02$。</p>
</div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 23.8　截断反正态设计的符号与 $b_2$</div>
<p>书中图 23.4 的例子给 $a_1=\Phi^{-1}(0.65)$、$b_1=\Phi^{-1}(1-0.25\alpha)$、$b_2=\Phi^{-1}(1-0.0218)$，$\alpha=0.025$。若按字面取 $a_1=+0.3853$，总体 Ⅰ 类错误是多少？应如何修正？</p>
<details><summary>展开答案</summary>
<div>
<p>按字面 $a_1=+0.3853$，$b_1=2.4977$，$b_2=2.0179$，代入</p>
<p>$$1-\Phi(b_1)+\int_{a_1}^{b_1}\left\{1-\Phi\left(\frac{b_2-w_1z}{w_2}\right)\right\}\phi(z)\,dz$$</p>
<p>得 $0.02417$，小于 $0.025$。这说明 $a_1$ 的符号不对：若 $a_1=+0.3853$，第一阶段接受域是 $Z^{(1)}\le+0.3853$，对应 $d_1=1-\Phi(0.3853)=0.35$，与图中 $d_1=0.66$ 不符。</p>
<p>应取 $a_1=\Phi^{-1}(0.35)=-0.3853$。此时同一 $b_2=2.0179$ 给出 $0.024968$，在舍入误差内等于 $0.025$。精确解 $b_2=2.0172$。</p>
<p><strong>教训</strong>：读公式时要检查符号与分位数方向；$\Phi^{-1}(0.65)$ 是正数，但作为下界 $a_1$ 必须是负数。</p>
</div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 23.9　CRP 的数值判定</div>
<p>固定样本设计 $N=200$、$n_1=120$、$\alpha=0.025$。期中 $z_1=1.3$。求 CRP。若第二阶段单侧 P 值为 $0.05$ 或 $0.08$，分别是否拒绝？</p>
<details><summary>展开答案</summary>
<div>
<p>$$z_1=1.3,\quad \tilde A=\Phi\left(\frac{1.3\sqrt{120}-1.96\sqrt{200}}{\sqrt{80}}\right)
=\Phi(-1.507)=0.0659.$$</p>
<p>$0.05<0.0659$，拒绝；$0.08>0.0659$，不拒绝。</p>
<p>注意：这里的 $0.0659$ 不是最终试验的显著性水平，而是「给定 $z_1=1.3$ 后，剩余阶段可用的条件水准」。总体 Ⅰ 类错误仍为 $0.025$。</p>
</div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 23.10　Lehmacher–Wassmer 权重</div>
<p>三阶段设计，计划信息增量为 $1,2,3$。观测 $Z^{(1)}=1.00$、$Z^{(2)}=1.50$、$Z^{(3)}=2.00$。求权重与 $\tilde Z_1,\tilde Z_2,\tilde Z_3$。</p>
<details><summary>展开答案</summary>
<div>
<p>权重：$w_1=1$，$w_2=\sqrt2=1.414$，$w_3=\sqrt3=1.732$。</p>
<p>$$\tilde Z_1=\frac{1(1.00)}{1}=1.000;$$</p>
<p>$$\tilde Z_2=\frac{1(1.00)+1.414(1.50)}{\sqrt{1+2}}=\frac{3.121}{1.732}=1.803;$$</p>
<p>$$\tilde Z_3=\frac{1(1.00)+1.414(1.50)+1.732(2.00)}{\sqrt{1+2+3}}
=\frac{6.585}{2.449}=2.687.$$</p>
<p>这些 $\tilde Z_k$ 在 $\theta=0$ 下与原 $Z_k$ 有相同的联合分布，所以可以直接套用按计划信息量算出的边界。</p>
</div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 23.11　方差消耗的权重</div>
<p>两组样本量 $n_1=100$、$n_2=150$，$w_1=w_2=1/\sqrt2$。写出每个观测的权重，验证权重平方和为 1，并说明最终统计量等于 $w_1Z^{(1)}+w_2Z^{(2)}$。</p>
<details><summary>展开答案</summary>
<div>
<p>第一组每个观测权重 $a_i=w_1/\sqrt{100}=0.7071/10=0.07071$；第二组 $a_i=w_2/\sqrt{150}=0.7071/12.247=0.05774$。</p>
<p>平方和：</p>
<p>$$100(0.07071)^2+150(0.05774)^2=100(0.005)+150(0.003333)=0.5+0.5=1.$$</p>
<p>统计量：</p>
<p>$$\frac{1}{\sigma}\left(\frac{w_1}{\sqrt{n_1}}\sum_{i=1}^{n_1}X_i+\frac{w_2}{\sqrt{n_2}}\sum_{i=n_1+1}^{n_1+n_2}X_i\right)
=w_1Z^{(1)}+w_2Z^{(2)}.$$</p>
<p>在 $\mu=0$ 下它服从 $N(0,1)$，所以按 1.96 拒绝时 Ⅰ 类错误为 $0.025$。</p>
</div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 23.12　递归组合与自由度</div>
<p>设 $P^{(1)}=0.06$，第二、三阶段 $Q^{(1)}=0.05$、$Q^{(2)}=0.04$。按 (T23.7) 的递归法计算 $\tilde P^{(2)}$ 与最终整体 P 值；如果直接用 $\chi^2_6$ 合并三个 P 值，统计量是多少？解释为什么两种做法的自由度不同。</p>
<details><summary>展开答案</summary>
<div>
<p>先合并 $Q$：</p>
<p>$$-2\log(0.05\times0.04)=12.4292,\qquad
\tilde P^{(2)}=1-F_{\chi^2_4}(12.4292)=0.01443.$$</p>
<p>再与 $P^{(1)}$ 合并：</p>
<p>$$-2\log(0.06\times0.01443)=14.1038,\qquad
p=1-F_{\chi^2_4}(14.1038)=0.00697.$$</p>
<p>直接三 P 值合并：</p>
<p>$$-2\log(0.06\times0.05\times0.04)=18.0560,\qquad
p=1-F_{\chi^2_6}(18.0560)=0.00609.$$</p>
<p>数值接近，但自由度不同：递归法先把两个新增阶段压成一个均匀 P 值 $\tilde P^{(2)}$（2 个阶段 → 4 个自由度），再与第一阶段合并（仍是 4 个自由度）；直接乘三个 P 值则把每个阶段都当作独立证据，得到 6 个自由度。后者没有反映「第二阶段做了两次分析」这一设计选择，因此不是预先指定的水平 $\alpha$ 检验。</p>
</div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 23.13　截断两阶段设计的 P 值</div>
<p>加权反正态截断设计：$w_1=w_2=1/\sqrt2$，$a_1=-0.3853$，$b_1=2.4977$，$b_2=2.0179$。观测 $z_1=1.00$、$z_2=1.80$。用 (T23.10) 计算分阶段 P 值，并与朴素 $1-\Phi(1.8)=0.0359$ 比较。</p>
<details><summary>展开答案</summary>
<div>
<p>因为 $z_1=1.00$ 在 $(a_1,b_1)$ 内，试验进入第二阶段；组合统计量</p>
<p>$$0.7071(1.00)+0.7071(1.80)=1.9799<2.0179,$$</p>
<p>所以第二阶段接受 $H_0$。分阶段 P 值为</p>
<p>$$P=\int_{-0.3853}^{2.4977}\left[1-\Phi\left(1.80+(1.00-z)\right)\right]\phi(z)\,dz
=0.0817.$$</p>
<p>它大于 $0.025$，与接受结论一致。</p>
<p>朴素 $0.0359$ 只看了第二阶段的 $z_2$，没有考虑第一阶段 $z_1=1.00$ 并不强；分阶段排序要求「第一阶段更小的 $z_1$ 配第二阶段至少 $1.80$」的所有结果都算更极端，所以 P 值更大。$0.0817$ 不是错误，而是与截断设计匹配的正确 P 值。</p>
</div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 23.14　MLE 的权重与偏倚方向</div>
<p>两阶段设计 $n_1=70$，若 $\hat\theta^{(1)}<0.5$ 则 $n_2=210$，否则 $n_2=70$。设 $\hat\theta^{(1)}=0$、$\hat\theta^{(2)}=2$。分别计算两种 $n_2$ 下的 MLE，并解释为什么 $\theta=0.5$ 附近偏倚最大。</p>
<details><summary>展开答案</summary>
<div>
<p>若 $n_2=210$：</p>
<p>$$\hat\theta_{ML}=\frac{70(0)+210(2)}{280}=1.50.$$</p>
<p>若 $n_2=70$：</p>
<p>$$\hat\theta_{ML}=\frac{70(0)+70(2)}{140}=1.00.$$</p>
<p>$\theta=0.5$ 附近，$\hat\theta^{(1)}$ 略低于 0.5 时触发 $n_2=210$，MLE 只给第一阶段 1/4 权重；略高于 0.5 时 $n_2=70$，给第一阶段 1/2 权重。这个「在阈值处权重突然变化」的选择效应使 MLE 的期望在 $\theta=0.5$ 附近偏离最大，产生约 $0.051$ 的正偏倚。</p>
<p>注意：单看一个样本点不能判断偏倚方向；偏倚是 $\mathbb E(\hat\theta_{ML})-\theta$ 的整体性质，需要对第一阶段估计的分布积分。</p>
</div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 23.15　RCI 的中心与半宽</div>
<p>$K=2$，$w_1=w_2=1/\sqrt2$，$\mathcal I^{(1)}=1$、$\mathcal I^{(2)}=2$，$\hat\theta^{(1)}=1.0$、$\hat\theta^{(2)}=1.2$，$c_1=c_2=1.96$。求 RCI 的中心、半宽与区间。</p>
<details><summary>展开答案</summary>
<div>
<p>中心：</p>
<p>$$\hat\theta_2=\frac{0.7071(1)(1.0)+0.7071(1.4142)(1.2)}{0.7071(1)+0.7071(1.4142)}
=\frac{0.7071+1.2000}{1.7071}=1.1172.$$</p>
<p>半宽：</p>
<p>$$\frac{\sqrt{0.5+0.5}}{1.7071}(1.96)=1.1481.$$</p>
<p>区间：</p>
<p>$$(1.1172-1.1481,\ 1.1172+1.1481)=(-0.0310,\ 2.2653).$$</p>
<p>这个区间包含 0，与「未拒绝 $H_0:\theta=0$」一致。注意 $c_k=1.96$ 是教学取值；真实 RCI 的 $c_k$ 应按 (23.22) 的联合分布选取。</p>
</div>
</details>
</div>

---

## 英汉术语

| 中文 | English | 说明 |
|---|---|---|
| 组合检验 | combination test | 把各阶段/各研究的 P 值或 Z 值合并成一个整体检验 |
| 反卡方方法 | inverse chi-square method | Fisher 的 $-2\sum\log P$ 方法，零分布 $\chi^2_{2K}$ |
| 反正态方法 | inverse normal method | 把 P 值转成 Z 值后相加，零分布 $N(0,1)$ |
| 加权反正态 | weighted inverse normal | 用固定权重 $w_k$ 组合 $Z^{(k)}$，$\sum w_k^2=1$ |
| 最大 P 值方法 | max-P method | 要求每个 P 值都小于 $\alpha^{1/K}$ |
| 条件不变性原理 | conditional invariance principle | $\theta=0$ 下 $P^{(k)}\mid D(k)\sim U(0,1)$ 推出阶段 P 值独立 |
| 条件上大于均匀 | p-clud (conditionally larger than uniform) | 离散响应的 $\Pr(P\le p\mid D)\le p$ 性质 |
| 耦合 | coupling | 构造 $\tilde P\le P$ 且 $\tilde P\sim U(0,1)$ 的变量 |
| 阶段统计量 | stage-wise statistic | 仅基于第 $k$ 阶段新增数据的 $Z^{(k)}$ |
| 条件 Ⅰ 类错误函数 | conditional Type I error function | $\tilde A(p_1)$，第二阶段可用的显著性水平 |
| 条件拒绝概率 | conditional rejection probability (CRP) | 给定历史数据时最终拒绝 $H_0$ 的条件概率 |
| 截断设计 | truncated design | 第一阶段后允许提前拒绝或接受的组合设计 |
| 自动截断 | automatic truncation | Fisher 检验在 $P^{(1)}\le c_\alpha$ 时必然拒绝 |
| Lehmacher–Wassmer 设计 | Lehmacher–Wassmer design | 固定权重组合统计量 + 成组序贯边界 |
| 方差消耗设计 | variance spending design | 用权重平方和 1 构造 $N(0,1)$ 统计量 |
| 递归组合检验 | recursive combination test | 逐层把多个阶段压成一个均匀 P 值 |
| 参照检验 | reference test | 用预先指定的潜在信息量定义的检验 |
| 潜在信息量水平 | potential information level | 自适应后可能达到的信息量，预先给定 |
| 分阶段排序 | stage-wise ordering | 按停止分析和组合统计量大小排序样本空间 |
| 重复置信区间 | repeated confidence interval (RCI) | 每个分析点反演成组序贯检验得到的区间序列 |
| 极大似然估计 | maximum likelihood estimate (MLE) | 自适应设计后仍有偏倚的估计 |
| 偏倚函数 | bias function | $b_{ML}(\theta)=\mathbb E_\theta(\hat\theta_{ML})-\theta$ |
| 中位无偏估计 | median unbiased estimate | 分布中位数等于真值的估计 |
| 一步偏倚校正 | one-step bias adjustment | $\bar\theta=\hat\theta_{ML}-b(\hat\theta_{ML})$ |
| 信息增量 | information increment | $\mathcal I^{(k)}=\mathcal I_k-\mathcal I_{k-1}$ |
| 约束性无效边界 | binding futility boundary | 越界后必须停止、不能再继续的无效边界 |

---

## 易错点

1. **把双侧 P 值直接合并。** 两个很小的双侧 P 值可能方向相反；组合检验要求单侧、方向一致。若需双侧，拆成两个单侧分别合并。

2. **看到数据后才选权重。** 加权反正态的 $w_k$ 必须在试验开始前固定；看到 $\hat\sigma_1^2$ 或 $Z^{(1)}$ 后改权重，条件不变性被破坏，Ⅰ 类错误不再精确。

3. **把累积 Z 当成阶段 Z。** $Z_k$ 用全部累积数据，$Z^{(k)}$ 只用第 $k$ 阶段新增数据；组合检验用后者。混用会导致相关结构和自由度错误。

4. **以为阶段 P 值在备择假设下也独立。** 条件不变性只在 $\theta=0$ 下成立；$\theta>0$ 时阶段之间可以相关，功效必须单独评估。

5. **自适应后仍用朴素汇总 Z。** 样本量依赖期中数据时，$(Z_1+Z_2)/\sqrt2$ 的零分布不再是 $N(0,1)$；图 23.5 演示了 Ⅰ 类错误膨胀到 $0.0338$。

6. **忘记截断会改变 $c_2$。** 若第一阶段允许提前接受（$d_1<\infty$），$c_2$ 必须用 $c_2=(\alpha-c_1)/\log(d_1/c_1)$，不能再用无截断的 $c_\alpha$。

7. **把 $a_1=\Phi^{-1}(0.65)$ 取成正数。** 书中图 23.4 的 $a_1$ 应为 $\Phi^{-1}(0.35)=-0.3853$；正号会使 Ⅰ 类错误变成 $0.0242$，并让 $d_1$ 与图不符。

8. **把条件错误函数的「面积等于 $\alpha$」理解成「每点等于 $\alpha$」。** $\tilde A(p_1)$ 是函数，不是常数；只有积分 $\int_0^1\tilde A(p)=\alpha$。

9. **CRP 反事实不清时随便选一个 $N$。** $N=160$、$200$、$240$ 给出不同的 $\tilde A$，结论可能相反（案例 23.3）。必须预先写清原计划，或改用固定权重组合检验。

10. **用 CRP 时挑选「最有利」的未来情景。** Öhrn (2011) 的例子显示，总取最大条件错误率可把 Ⅰ 类错误抬高多达 10%。

11. **以为 CRP 是唯一选择。** 预先指定组合检验和权重，可以完全避免 CRP 的反事实问题；CRP 适合真正未预期的调整。

12. **LW 权重取错。** $w_k=\sqrt{\mathcal I_k-\mathcal I_{k-1}}$，不是 $1/\sqrt K$，也不是实际观测信息量的平方根；权重必须来自**计划**信息量。

13. **自适应后重算 LW 权重。** 后续样本量变了，但 $w_{k+1},\ldots,w_K$ 不变；重算会破坏零分布。

14. **把方差消耗当成错误消耗。** 方差消耗调整每个观测的权重，使 $\sum a_i^2=1$；错误消耗调整停止边界，观测权重相同。

15. **递归组合用错自由度。** 两个新增阶段先压成一个 $\chi^2_4$ 的 $\tilde P^{(2)}$，再与第一阶段做 $\chi^2_4$ 合并；不能直接三 P 值乘起来用 $\chi^2_6$。

16. **终止后 P 值不按分阶段排序。** 直接用 $1-\Phi(z_2)$ 或 $1-\Phi(\tilde Z_T)$ 会低估 P 值；必须按 (23.14) 或 (T23.11) 把「更早停止且越界」的结果算进去。

17. **用 95% 置信区间判断单侧 0.025 检验。** 单侧 $\alpha$ 对应 $(1-2\alpha)$ 等尾区间；95% 区间对应双侧 0.05，不是单侧 0.025。

18. **MLE 不校正就报告。** 自适应设计的 MLE 可有约 5% 的偏倚（本例），多阶段设计可达效应量的 ±14%–19%；应报告中位无偏或 Whitehead 校正估计，至少说明偏倚方向。

19. **把书图 23.6 当成两阶段设计。** 该书图对应的是四次分析 Pampallona–Tsiatis 设计、在第 2 次分析处做自适应；标题「两阶段」是笔误（问题记录 111）。

20. **离散终点直接套连续公式。** 离散 P 值只满足 p-clud，不满足精确均匀；需用耦合或确认检验是保守的。

---

## 问题记录

**103. 译本公式大量丢失。** `chapter34.html` 的双语块只保留了部分行内公式，23.1–23.9 的编号公式在提取文本中大多缺失。处理：以 `/tmp/ch23-pdf.txt` 的 PDF 文本逐段核对，重建 (23.1)–(23.22) 与未编号公式；译本仅用于中文措辞与术语对照。

**104. 截断 Fisher 常数复算。** 按 $c_1=0.4\alpha$、$d_1=0.7$（$\alpha=0.2$）得 $c_2=0.055324$，面积恰好 $0.2$；按 $c_1=0.4\alpha$、$d_1=0.45$（$\alpha=0.025$）得 $c_2=0.003940$，面积 $0.025$。与书中图 23.3/23.4 的常数一致。

**105. 书中 $a_1$ 漏负号。** 图 23.4 的例子写 $a_1=\Phi^{-1}(0.65)$，但图中 $d_1=0.66$ 对应 $a_1=\Phi^{-1}(1-0.66)=\Phi^{-1}(0.35)=-0.3853$。按正号代入，配合 $b_2=\Phi^{-1}(1-0.0218)$，Ⅰ 类错误为 $0.02417$；按负号为 $0.024968$，与 $0.025$ 在舍入内一致。判定为书中的符号错误。

**106. $\alpha=0.2$ 的反正态 $b_2$ 书中未给。** 书中只给 $c_1=0.25\alpha$、$d_1=0.66$，没有给 $b_2$。本讲用数值解 $b_2=0.8570$ 使 (T23.4) 精确等于 $0.20$，并在表 23.3 标注为教学计算，不冒充书中数值。

**107. 自适应 Ⅰ 类错误演示规则的选取。** 最初尝试「若 $Z_1\ge0$ 则 $\mathcal I_2=2$，否则 4」，数值积分得到的朴素 Ⅰ 类错误低于 $0.025$，不能演示膨胀。改用「$Z_1\ge1$ 则 $\mathcal I_2=1.5$，否则 4」，得 $0.033753$，与 LW 的 $0.024998$ 形成清晰对比。该规则是教学构造，不是书中例子。

**108. 书中整体 P 值的舍入。** Fisher 例书印 $0.022$，复算 $0.0222$；反正态书印 $0.013$，复算 $0.0129$。差异来自四位小数中间量，不影响结论；讲义同时给出书印值与复算值。

**109. CRP 的 $N$ 情景敏感性。** 书中只给 $N=200$ 的例子，并讨论 $N=160$ 的可能性。本讲补充 $N=240$ 的反例（案例 23.3），说明同一 $z_1,z_2$ 在不同原计划下可给出相反判定；这是对书中「反事实不清」论点的量化演示，数据为教学构造。

**110. MLE 最大偏倚的舍入。** 书中记 $0.051$，R 网格复算 $0.0506$；书中上界 $0.203$，复算 $0.2028$。差异来自网格与舍入，方向与量级一致。

**111. 书图 23.6 标题与设计不符。** 图 23.6 标题写「两阶段试验后 MLE 的偏倚」，但正文明确该例是 Pampallona–Tsiatis 四次分析、约束性无效边界、在第 2 次分析处自适应的 Lehmacher–Wassmer 设计。标题应为「多阶段/成组序贯自适应设计」，见 23.8.3.2 节。讲义在正文中指出，不沿用错误标题。

**112. RCI 数值例子为教学构造。** 书中只给 (23.22) 与中心/半宽公式，没有数值例子。本讲用 $K=2$、$\mathcal I=(1,2)$、$\hat\theta=(1.0,1.2)$、$c_k=1.96$ 构造表 23.8；$c_k=1.96$ 不是真实的两次分析边界，已在表注与答案中说明。

---

## 复现记录

本讲所有数值由 `code/chapter-23.R` 在 **R 4.6.0** 下实际运行（2026-11-05），**仅使用 base R**，不依赖 `mvtnorm` 或其他包；使用 `integrate()` 与 `uniroot()` 做精确数值积分/求根。运行耗时 **0.11 秒**。输出保存在 `/tmp/ch23-r-output.txt`，数据写入 `data/ch23-bias.csv` 与 `assets/ch23-data.js`。

复现的关键数值：

| 项目 | 复算值 | 书中值/说明 |
|---|---:|---|
| Fisher 例：乘积、临界值 | 0.003300、0.003804 | 0.0033、0.0038 |
| Fisher 统计量、整体 P 值 | 11.4277、0.0222 | 0.022 |
| 反正态组合 Z、P 值 | 2.2295、0.0129 | 2.229、0.013 |
| 最大 P 值整体 P | 0.003600 | 0.0036 |
| 截断 Fisher $c_2$（$\alpha=0.2$） | 0.055324 | 图中常数 |
| 截断 Fisher $c_2$（$\alpha=0.025$） | 0.003940 | 图中常数 |
| 反正态 $b_2$（$\alpha=0.2$，精确） | 0.8570 | 书中未给 |
| 反正态 $b_2$（$\alpha=0.025$，精确） | 2.0172 | 书中 2.0179 |
| 书中 $b_2$ 对应 Ⅰ 类错误 | 0.024968 | 目标 0.025 |
| CRP $p_1=0.05$ | 0.139070 | 书中无表 |
| 朴素汇总 Ⅰ 类错误（$m=4$） | 0.033753 | 书中无 |
| LW Ⅰ 类错误 | 0.024998 | 目标 0.025 |
| MLE 最大偏倚 | 0.0506 | 0.051 |
| 偏倚上界 | 0.2028 | 0.203 |
| RCI 中心、半宽 | 1.1172、1.1481 | 书中无 |

**未复现/未核验**：
- 书中图 23.1–23.4 的曲线没有逐点数字化比对；本讲的图用公式重画，形状与书中一致，但不声称逐像素相同。
- 书图 23.5（MLE 偏倚）的原始模拟数据未获得；本讲用精确积分 (T23.13) 重算，网格值与书中最大偏倚一致到 $0.0004$。
- 书图 23.6（多阶段 Whitehead 校正）的 100 万次模拟未重跑；讲义只转述书中结论（未校正 $-19\%$ 到 $+14\%$，校正后 $-4\%$ 到 $+3\%$），并标注为书中模拟结果，不是本讲复算。
- 23.8.2.4 的多阶段置信区间没有做数值实现；讲义讲解算法与条件错误率逻辑，未给出模拟覆盖率。

---

## 复习清单

- [ ] 我能写出 Fisher 统计量并说明自由度为什么是 $2K$。
- [ ] 我能用同一组 P 值算出 Fisher、反正态、最大 P 值的整体 P 值。
- [ ] 我能解释三种组合方法对「证据结构」的不同假设。
- [ ] 我能从阶段数据构造 $Z^{(k)}$，并区分它与累积 $Z_k$。
- [ ] 我能陈述条件不变性原理，并证明 $P^{(k)}$ 与 $D(k)$ 独立。
- [ ] 我能解释 p-clud 与耦合构造，并说明为什么基于原 P 值的检验保守。
- [ ] 我能证明 $\theta<0$ 时 Ⅰ 类错误不超过 $\alpha$。
- [ ] 我能写出方差未知时的两阶段 t 统计量组合检验。
- [ ] 我能画出 P 尺度与 Z 尺度上的拒绝域，并解释 Fisher 的自动截断。
- [ ] 我能写出截断 Fisher 设计的 (23.7) 与 $c_2$ 公式。
- [ ] 我能写出截断反正态设计的 (23.8)，并解释 $a_1$ 的符号。
- [ ] 我能定义条件 Ⅰ 类错误函数并验证 $\int\tilde A=\alpha$。
- [ ] 我能推导 CRP 公式 (T23.6)，并用它做数值判定。
- [ ] 我能说明 Jennison–Turnbull 的「条件错误率不能增大」论证。
- [ ] 我能说出 CRP 的反事实局限与 Öhrn 的 10% 膨胀例子。
- [ ] 我能写出 Lehmacher–Wassmer 的 (23.11)–(23.12) 并解释为什么零分布不变。
- [ ] 我能解释方差消耗设计与错误消耗的区别。
- [ ] 我能说明递归组合为什么不能直接用 $\chi^2_6$。
- [ ] 我能按分阶段排序计算两阶段终止后的 P 值。
- [ ] 我能解释为什么单侧 0.025 检验对应 90% 等尾区间。
- [ ] 我能描述多阶段置信区间的参照检验与 $CP_1,CP_2$ 逻辑。
- [ ] 我能计算两阶段自适应设计的 MLE 偏倚，并说明 $0.203$ 上界的含义。
- [ ] 我能区分无偏凸组合、Whitehead 校正与中位无偏估计。
- [ ] 我能写出 RCI 的中心与半宽公式，并解释它为什么在自适应下仍有效。

> **下一讲**：[第 24 讲　基于治疗效应期中估计的样本量重新评估](24-sample-size-treatment-effect.html) —— 从组合检验回到样本量重估的完整流程：Burman–Sonesson 批评、双重检验与 50% 规则、效率损失与 promising zone 设计。
