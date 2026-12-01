# 第 7 章　多重性

> 第 6 章问「数据缺了怎么办」，第 7 章问「检验做了很多次怎么办」。多重性不是「多算几次」的技术细节，而是**一个宣称（claim）是否经得起同时检验**的问题。作者的主线：先确定假设族与宣称，再选控制 CWE、FWER 还是 FDR，最后才是 Bonferroni/Tukey/Dunnett/闭合检验/门控这些具体程序。7.4 的 2×2 剂量–终点门控示例（表 7.1、7.2）是全章最具体的部分，也是本讲交互图与 R 复算的重点。
>
> 本章印刷 179–194 / PDF 202–217，译本 `chapter14.html`；PDF 217 为出版方页，正文到印刷 193。原书本章**没有编号图**，有两张表（Table 7.1 决策矩阵、Table 7.2 临界值）。本讲重画 **3 幅教学图**，均非原书图片；两张表逐格转录。原书没有随书程序；`code/chapter-07.R` 是教学实现，不是原书代码/SAS 输出。

**建议分三遍读**：第一遍读 7.1–7.2（CWE/FWER 与监管争议）；第二遍读 7.3（Bonferroni、Tukey、Dunnett、闭合检验、Holm/Hochberg）；第三遍读 7.4（门控条件 A/B/C、决策矩阵与临界值）。7.4 的 15 个交集假设容易看花，第一次只需抓住：**先看主要终点族；只有主要族至少拒绝一个，才允许碰次要族；每个次要假设还要过与之匹配的主要假设这一关。**

**图号提醒**：本讲的图 7.1–7.3 是教程重画的教学图，与原书没有对应编号图。原书 Table 7.1/7.2 是本讲逐格转录的两张表。

## 学习目标

学完这一讲，你应该能：

1. 区分临床有意义差异与统计显著差异，并说明「可再现」在定义中的位置；
2. 列出临床试验中常见的七类多重性；
3. 写出 CWE 与 FWER 的定义，并说明 $FWER=1-(1-\alpha)^k$ 的独立前提；
4. 区分单步、逐步下降、逐步上升程序与 FDR；
5. 概述 ICH E9、EMEA/CPMP、FDA 2017 草案与 Snapinn 2017 的监管立场；
6. 回答「为什么/何时/如何调整多重性」以及「FWER 是否控制良好」；
7. 写出 Bonferroni 的检验规则 (7.1) 与 $\alpha/k$ 的关系，并解释保守性来源；
8. 写出 Tukey 多重极差规则 (7.2) 与同时置信区间 (7.3)；
9. 写出 Dunnett 单侧/双侧临界值 (7.5)/(7.6) 的积分定义与适用场景；
10. 复述闭合检验程序，并说明「包含该假设的全部交集都被拒绝」为何是超集方向；
11. 说明 Simes、Holm、Hochberg、Hommel、Rom 的差别与适用条件；
12. 写出并解释门控条件 A、B、C；
13. 用表 7.1 的决策矩阵判断四个假设的拒绝/保留，并说明 $c_2>c_1>c_3$ 的代价；
14. 复算表 7.2 的 $c_1$（模拟）与 FWER 曲线，并指出书中依赖假定的表述问题。

## 先修检查

| 概念 | 在哪讲过 | 一句话回顾 |
|---|---|---|
| 假设检验与 p 值 | 第 03 讲 | 在 $H_0$ 下 p 值均匀分布；拒绝域由显著性水平决定 |
| t 分布与 ANOVA | 第 03、04 讲 | 合并方差、自由度 $\sum(n_i-1)$、成对/多组比较 |
| 同时置信区间 | 第 03 讲 | 同时覆盖所有参数的概率为 $1-\alpha$，区间比单次比较宽 |
| 非劣效/等效 | 第 05 讲 | 一个主要宣称通常只需一个主要检验；多宣称才触发多重性 |
| 缺失数据与估计目标 | 第 06 讲 | 敏感性分析针对同一 estimand；多重性也先问「宣称是什么」 |
| 学生化极差 | 本章 7.3.2 | Tukey 的 $q(\alpha,k,v)$ 分布 |
| Dunnett 分布 | 本章 7.3.3 | 多个治疗与同一对照比较的多元 t 分布 |
| 闭合检验 | 本章 7.3.4 | 用交集假设的检验控制 FWER，比单步程序更有力 |

**术语约定**：**CWE** 逐比较错误率；**EWE/FWER** 族（试验）错误率；**FDR** 错误发现率；**MCP** 多重比较程序；**gatekeeping** 门控；**closed testing** 闭合检验；**claim** 宣称（监管上可写入说明书的一个结论）。原书的 $k$ 有时指治疗数，有时指比较数，读公式前先确认。

## 7.1 一般概念：从「两次显著」到「一个宣称」

（印刷 179–180 / PDF 202–203）

临床试验的终极目标之一，是证明某个终点的观测差异**既有临床重要性，又有统计学意义**。统计学意义的意思是：差异不是仅由偶然造成的，并且在相似实验条件下重复类似研究时**可再现**。实践中，「既临床有意义又统计显著」的差异常被直接称为 statistical difference；但作者提醒：这个说法同时包含「非偶然」与「可再现」两层，不能只看 p 值。

样本量确定通常围绕一个给定终点，把总体 I 类错误率控制在预设 $\alpha$，同时达到设计效能。若研究者把**两个终点都当作主要终点**，目标就变成「两个终点的差异都不是偶然、都可再现」；这时为控制总体 I 类错误率，$\alpha$ 必须调整。这就是多重性（multiplicity）：**在同时性框架下作出的多重推断**（Westfall and Bretz, 2010）。

常见的多重性来源：

1. 多个治疗（剂量组）的比较；
2. 多个终点；
3. 多个时间点；
4. 期中分析；
5. 同一假设的多次检验；
6. 变量/模型选择；
7. 亚组分析。

若 $k$ 个治疗做所有两两比较，共有 $k(k-1)/2$ 个比较。两类错误率：

- **CWE**（comparison-wise error rate）：每次比较各自的 I 类错误率；
- **EWE/FWER**（experiment-wise / family-wise error rate）：整个试验中**至少一次** I 类错误的概率。

对 $k$ 个比较，若每次 CWE $=\alpha$ 且检验相互独立，则

$$
\mathrm{FWER}=1-(1-\alpha)^k. \tag{7.0}
$$

> **原书问题（第 83 条）**：PDF 203 / 印刷 180 直接写 “for k comparisons, CWE=α and FWER=1−(1−α)^k”，没有说明独立前提。该等式只在独立（或特定相依结构）下成立；任意相依时只能用 Bonferroni 上界 $\mathrm{FWER}\le k\alpha$。把独立公式当成普遍定义，会低估相依检验的 FWER，或误以为所有多重性都必须按最坏情形校正。

**读法**：$\alpha=.05$、$k=20$ 时，独立假定下 FWER 已达 64.2%；即使检验正相依、实际 FWER 低于此值，也通常远高于 5%。多重性调整的本质，是把「每次 5%」换成「整个试验 5%」。

控制 FWER 的程序分两类：

- **单步**（single-step）：所有比较用同一个临界值，如 Bonferroni；
- **逐步**（step-wise）：按 p 值排序后逐个小步调整，包括 step-down（Holm）与 step-up（Hochberg）。

另一条路线是控制 **FDR**（false discovery rate，Benjamini–Hochberg, 1995）：在检验数量很多、真正想控制的是「被拒绝的假设中假阳性的期望比例」时，FDR 比 FWER 更合适；安全性数据的大量筛查常用 FDR。**FDR 不是 FWER 的替代品**：前者控制错误发现的比例，后者控制至少一次错误的概率。

## 7.2 监管视角与争议

（印刷 180–182 / PDF 203–205）

### 7.2.1 监管立场

监管机构对多重性调整的立场并不完全统一，但方向一致：

- **ICH E9（1998）**：分析可能需要调整 I 类错误；任何调整程序的细节，或认为无需调整的理由，应写入分析计划。
- **EMEA/CPMP 草案指南**：只要存在从两项或更多分析中挑选最有利结果的机会，多重性就会显著抬高假阳性结论率；应在分析计划中写明多重比较程序。
- **FDA（2017 草案）**《Multiple Endpoints in Clinical Trials》：为申办方与审评人员说明多终点的分组、排序与多重性管理；结论若基于未适当控制错误风险的分析，可能产生虚假或误导性表述。
- **Snapinn（2017）** 指出五个遗留挑战：术语混淆；复合终点各组分的评价；固定顺序 vs $\alpha$ 分割的优劣；校正 p 值的报告；一项试验可能有权使用多组 $\alpha$ 的情形。

### 7.2.2 四个争议问题

1. **为什么调整？** 先澄清原假设/备择假设；I 类错误在 $H_0$ 下评估，效能 在 $H_1$ 下评估。调整的目的是确保「同时观测到的差异」不是仅由偶然造成。
2. **何时调整？** 若监管批准基于**单一终点**，不需要调整；若批准基于**多个终点**，必须调整。概念上，不是「只要做了不止一个检验（例如主要 + 次要）就必须调整」；是否调整取决于要检验的原假设是单一假设还是复合假设。单一原假设与复合原假设的检验结果解释不同。
3. **如何调整？** 单步（Bonferroni）、step-down（Holm）、step-up（Hochberg）等，见 7.3。
4. **FWER 是否控制良好？** 需要同时看控制水平与效能；`Westfall and Bretz (2010)` 指出的三类困难是：因「多做检验」而受罚；对试验中所有可能检验都调整（过度）；假设族的边界难定。

作者特别强调：多重性最令人担忧的影响不只是 FWER 控制，还包括**保留检出真实治疗效应的效能**。最沮丧的情形是 FWER 控制得很好，却因多重性达不到期望效能。

**教学评注**：把「所有次要终点都算进同一个族」是常见误解。监管上更合理的做法是先定义**宣称**：一个宣称对应一个主要终点或一个有序终点族；与宣称无关的支持性/探索性分析不应无条件塞进同一个 $\alpha$ 预算。假设族定得过大，会过度惩罚；定得过小，又会漏掉必须控制的比较。这是 7.5 与 Fritsch（2012）反复强调的「family 选择」问题。

## 7.3 多重性调整方法

（印刷 182–187 / PDF 205–210）

控制 FWER 的方法分单步与逐步；临床试验常用的经典 MCP 是 Bonferroni、Tukey、Dunnett。

### 7.3.1 Bonferroni 方法

（印刷 182–183 / PDF 205–206）

设有 $k$ 个治疗，检验

$$
H_0:\mu_1=\mu_2=\cdots=\mu_k,
$$

其中 $\mu_i$ 是第 $i$ 个治疗的均值。设 $y_{ij}$ 为第 $i$ 个治疗第 $j$ 个观测，$n_i$ 为样本量；$\bar y_i$ 为第 $i$ 个治疗的均值，$s^2$ 为 ANOVA 的合并方差估计：

$$
s^2=\frac{\sum_{i=1}^{k}\sum_{j=1}^{n_i}(y_{ij}-\bar y_i)^2}
{\sum_{i=1}^{k}(n_i-1)}.
$$

若对每一对 $i\ne j$ 都有

$$
|\bar y_i-\bar y_j|>
t_{\alpha/2}(v)\left[s^2\left(n_i^{-1}+n_j^{-1}\right)\right]^{1/2}, \tag{7.1}
$$

则拒绝 $H_0$，接受「所有治疗均值两两不同」的备择。这里 $v=\sum(n_i-1)$，$t_{\alpha/2}(v)$ 是自由度为 $v$、上尾概率 $\alpha/2$ 的 t 临界值。Bonferroni 的要求是：若一个族有 $k$ 个推断，则所有推断都在 $\alpha/k$ 水平上进行，而不是 $\alpha$。

> **原书问题（第 85 条）**：式 (7.1) 印的是 $t_{\alpha/2}(v)$，但紧接着说「所有推断在 $\alpha/k$ 水平进行」。若每个比较都用 $\alpha/k$，式 (7.1) 的临界值应为 $t_{\alpha/(2k)}(v)$（双侧）或 $t_{\alpha/k}(v)$（单侧）；照印的 $t_{\alpha/2}$ 做，等于没有 Bonferroni 调整。这是公式与文字不一致，不是可选约定。

**为什么保守**：Bonferroni 用联合界 $P(\cup A_i)\le\sum P(A_i)\le k\alpha$，不利用检验之间的相关性；当比较很多且相关性强时，实际 FWER 远低于 $\alpha$，效能被浪费。两两比较数量大时（$k$ 大），作者不建议用 Bonferroni，改用 Tukey 等多重极差程序。

### 7.3.2 Tukey 多重极差检验与 Duncan 程序

（印刷 184 / PDF 207）

Tukey 程序把临界值换成学生化极差 $q(\alpha,k,v)$：

$$
|\bar y_i-\bar y_j|>
q(\alpha,k,v)\left[s^2\frac{n_i^{-1}+n_j^{-1}}{2}\right]^{1/2}. \tag{7.2}
$$

所有均值差 $\mu_i-\mu_j$ 的同时置信区间为

$$
P\left\{\mu_i-\mu_j\in
\bar y_i-\bar y_j\pm |q|\left[s^2\frac{n_i^{-1}+n_j^{-1}}{2}\right]^{1/2}
\text{ for all }i\ne j\right\}=1-\alpha. \tag{7.3}
$$

Tukey 利用了「所有比较共享同一组均值与同一合并方差」的结构，临界值比 Bonferroni 小，因而更有力；它要求正态、独立、方差齐性，不平衡样本用 Tukey–Kramer 形式。

**Duncan 多重极差**：把临界值改为 $q(\alpha_p,p,v)$，其中 $p$ 是参与比较的均值个数：

$$
|\bar y_i-\bar y_j|>
q(\alpha_p,p,v)\left[\frac{MSE}{n}\right]^{1/2}. \tag{7.4}
$$

> **教学评注（原书问题第 90 条）**：Duncan 程序在文献中常被批评为**不控制 FWER**；它按「保护水平」$\alpha_p$ 随 $p$ 变化，$p$ 越大临界值越小，因而比 Tukey 更容易拒绝。原书把 Duncan 作为 Tukey 的「替代」并写成 $q(\alpha_p,p,v)$，但没有提醒这一点。若目标是强控制 FWER，应使用 Tukey 或闭合检验下的 Duncan 变体，而不是把 Duncan 当成 Tukey 的等价替代。

### 7.3.3 Dunnett 检验

（印刷 184–185 / PDF 207–208）

当多个治疗与**同一个对照**比较时，Dunnett 是最常用的方法。设有 $k-1$ 个治疗和一个对照，$\mu_i$（$i=1,\ldots,k-1$）为治疗均值，$\mu_k$ 为对照均值。均衡单因素模型：

$$
y_{ij}=\mu_i+\varepsilon_{ij},\qquad i=1,\ldots,k;\ j=1,\ldots,n,
$$

$\varepsilon_{ij}\sim N(0,\sigma^2)$。$\mu_i-\mu_k$ 的单侧同时置信区间下界为

$$
\hat\mu_i-\hat\mu_k-T\hat\sigma\sqrt{2/n},\qquad i=1,\ldots,k-1, \tag{7.5}
$$

其中 $T=T_{k-1,v}\{\rho_{ij}\}(\alpha)$ 满足

$$
\int_0^\infty\int_{-\infty}^{\infty}
\left[\Phi(z-\sqrt2Tu)\right]^{k-1}d\Phi(z)\gamma(u)\,du=1-\alpha,
$$

$\Phi$ 为标准正态分布函数，$T$ 是 $\max T_i$ 的临界值，$T_1,\ldots,T_{k-1}$ 服从自由度 $v$、相关矩阵 $\{\rho_{ij}\}$ 的多元 t 分布。双侧同时置信区间为

$$
\hat\mu_i-\hat\mu_k\pm |h|\hat\sigma\sqrt{2/n},\qquad i=1,\ldots,k-1, \tag{7.6}
$$

其中 $|h|$ 满足

$$
\int_0^\infty\int_{-\infty}^{\infty}
\left[\Phi(z+\sqrt2|h|t)-\Phi(z-\sqrt2|h|t)\right]^{k-1}
d\Phi(z)\gamma(t)\,dt=1-\alpha.
$$

**直觉**：Dunnett 只做 $k-1$ 个「治疗 vs 对照」比较，不把所有治疗两两比较；它利用了这些比较共享对照、因而相互相关的结构，临界值比 Bonferroni 小。代价是它只适用于「一个对照」的设计。

**易混点**：Dunnett 的临界值 $T$ 是多元 t 分布的分位数，不是普通 t 的 $t_{\alpha/2}$；$k-1$ 个比较的相关矩阵由设计决定（均衡设计通常为 $\rho_{ij}=1/2$ 的非对角元素）。

### 7.3.4 闭合检验程序

（印刷 185–186 / PDF 208–209）

闭合检验（Marcus et al., 1976）是过去几十年最流行的多重性框架之一。步骤：

1. 构造所有基本假设 $H_i$ 的交集 $H_P=\cap_{j\in P}H_j$（$P\subseteq\{1,\ldots,k\}$，$P\ne\emptyset$）；
2. 对每个交集假设用**未做多重性调整**的 $\alpha$ 水平检验；
3. 若包含某基本假设 $H_i$ 的**全部**交集假设都被拒绝，则拒绝 $H_i$。

用公式说：$H_P$ 被拒绝，当且仅当对所有 $Q\supseteq P$ 的 $H_Q$ 都被拒绝（$Q$ 是 $P$ 的**超集**），前提是每个 $H_Q$ 都有 $\alpha$ 水平检验。Marcus 等证明该程序强控制 FWER。

> **原书问题（第 84 条）**：PDF 208 / 印刷 185 印 “$H_P$ is rejected if and only if every $H_Q$ is rejected for all $Q\subset P$”。方向写反了：闭合检验要求检查**包含** $P$ 的交集（$Q\supseteq P$），不是 $P$ 的子集。若照 $Q\subset P$ 实现，会只检验更小的交集，根本得不到闭合检验的 FWER 控制。这是本章最需要纠正的一处概念性错误。

**剂量探索的例子**：$k-1$ 个剂量与安慰剂比较，单侧假设

$$
H_i:\mu_i-\mu_k\le0,\qquad 1\le i\le k-1,
$$

各剂量组样本量 $n$，安慰剂组 $n_k$，令

$$
\rho=\frac{n}{n+n_k}.
$$

步骤：

1. 计算 $T_i$（$1\le i\le k-1$），排序 $T_{(1)}\le\cdots\le T_{(k-1)}$，对应 $H_{(1)},\ldots,H_{(k-1)}$；
2. 从最大的 $i=k-1$ 往下，若 $T_{(i)}>T_{i,v,\rho}(\alpha)$ 则拒绝 $H_{(i)}$；一旦某个 $H_{(j)}$ 未被拒绝，则 $H_{(j-1)},\ldots,H_{(1)}$ 全部保留。

这里的 $T_{i,v,\rho}(\alpha)$ 是 $i$ 个比较、自由度 $v$、相关 $\rho$ 的多元 t 临界值。该 step-down 程序比式 (7.5) 的 Dunnett 单步程序更有力；闭合检验对交集检验的选择有很大灵活性，因而覆盖大量程序。

> **原书问题（第 89 条）**：PDF 208 / 印刷 185 第一段写 “form all intersections of elementary hypothesis $H_{ir}$”，$H_{ir}$ 应为 $H_i$；这是排版/下标错误，不影响程序。

### 7.3.5 其他 p 值程序

（印刷 186–187 / PDF 209–210）

**Simes**：若存在 $i$ 使 $p_{(i)}\le i\alpha/m$，拒绝全局原假设；全局校正 p 值为

$$
p=m\min\{p_{(1)}/1,\ldots,p_{(m)}/m\}.
$$

Simes 在独立条件下改进 Bonferroni 的全局检验，但**只能检验全局假设**，不能对单个假设作推断。

**Holm（step-down）**：把有序 p 值 $p_{(1)}\le\cdots\le p_{(m)}$ 与临界值 $\alpha/m,\alpha/(m-1),\ldots,\alpha$ 逐次比较；若 $p_{(i)}$ 及其之前所有更小的 p 值都小于各自临界值，则拒绝对应假设。Holm 比 Bonferroni 更有力，且强控制 FWER（对任意相依结构）。

**Hochberg（step-up）**：使用与 Holm 相同的临界值，但从最大的 p 值往上走；一旦 $p_{(i)}\le\alpha/(m-i+1)$，就拒绝所有 $p_{(j)}$（$j\le i$）。Hochberg 通常比 Holm 更有力，但在任意相依结构下不保证 FWER；在独立或正相依时控制较好。

**Hommel**：基于闭合检验与 Simes，允许对单个终点推断，通常略优于 Hochberg；在独立或正相依时控制 FWER。

**Rom**：step-up，略优于 Hochberg；在 p 值独立时控制 FWER。

> **原书问题（第 88 条）**：PDF 210 / 印刷 187 一方面说 Hommel「存在无法保持族错误率的缺点」，另一方面又说「当各项检验独立或正相依时，它确实能够保护族错误率」。这两句并不矛盾——准确说法是「Hommel 在任意相依下不保证 FWER，但在独立/正相依下保证」——但原书先写「not preserving」再补条件，容易被读成「Hommel 根本不控制 FWER」。教学时应把条件放在前面。

## 7.4 门控程序

（印刷 187–192 / PDF 210–215）

### 7.4.1 多终点与假设族

考虑 $m$ 个剂量与安慰剂/阳性对照的剂量–反应研究，一个主要终点和 $s-1$ 个有序次要终点，共 $ms$ 个原假设，按终点顺序分成 $s$ 个族 $\Im_1,\ldots,\Im_s$。$y_{ijk}$ 为第 $i$ 个终点、第 $j$ 个剂量组、第 $k$ 名患者的测量；$\mu_{ij}$ 为其均值；$t_{ij}$ 为第 $i$ 个终点上第 $j$ 个剂量组与对照比较的 t 统计量，假定服从多元 t 分布。第 $i$ 个终点的假设族为

$$
\Im_i=\{H_{i1}:\mu_{i0}=\mu_{i1},\ldots,H_{im}:\mu_{i0}=\mu_{im}\}.
$$

检验按族顺序进行：先检验 $\Im_1$（主要终点），只有 $\Im_1$ 中至少一个原假设被拒绝，才进入 $\Im_2$（最重要的次要终点）；依次类推。这与监管观点一致：**只有主要分析显著，次要结局的发现才有意义。**

Dmitrienko 等（2006）建议门控程序满足三条：

- **条件 A**：只有 $\Im_i$ 中至少一个原假设被拒绝，才能检验 $\Im_{i+1}$；且序列靠前的多重检验结果不依赖其后的分析。
- **条件 B**：$\Im_i$ 中原假设的拒绝/接受，不依赖 $\Im_{i+1},\ldots,\Im_s$ 的检验统计量；并考虑层次结构，只有对应的主要剂量–对照对比显著，才检验次要剂量–对照对比。
- **条件 C**：$H_{ij}$（$i\ge2$）只有在 $H_{1j}$ 被拒绝时才能被拒绝（$j=1,\ldots,m$）；逻辑限制仅由主要终点引起，有助于精简说明书并提高主要终点显著剂量上的次要检验效能。

在每个族内可用 Dunnett 检验：若 $t_{ij}$ 大于临界值 $c$（使 $\max(t_{i1},\ldots,t_{im})>c$ 的零概率为 $\alpha$），拒绝 $H_{ij}$。Dunnett 只在族内保护 I 类错误；Dmitrienko 等把它扩展到全部 $ms$ 个假设的 FWER 控制。

### 7.4.2 2×2 门控示例与决策矩阵

为简单起见，取 $m=2$（低、高两个剂量）、$s=2$（主要、次要两个终点），每组 $n$ 人，四个原假设：

$$
\Im_1=\{H_{11},H_{12}\},\qquad \Im_2=\{H_{21},H_{22}\},
$$

$H_{11}$/H_{12}$ 是低/高剂量 vs 安慰剂的主要终点比较；$H_{21}$/H_{22}$ 是对应的次要终点比较。

对四个假设的全部非空交集（15 个）建立闭合族；用以下三条规则构造每个交集 $H$ 的检验：

1. 若 $H$ 同时包含两个主要假设，决策规则不含 $t_{21},t_{22}$（条件 A）；
2. 两个主要假设用同一临界值，使主要结论不受次要统计量影响（条件 B）；
3. 若 $H$ 含一个主要假设及与其匹配的次要假设（如 $H=H_{11}\cap H_{21}$），规则不依赖次要统计量，保证 $H_{21}$ 只有在 $H_{11}$ 被拒后才能被拒（条件 C）。

**二元表示**：用四位二进制表示交集，顺序为 $H_{11},H_{12},H_{21},H_{22}$。例如 $H_{11}$ 单独记为 $H^*_{1000}$，$H_{11}\cap H_{12}$ 记为 $H^*_{1100}$，$H_{11}\cap H_{21}$ 记为 $H^*_{1010}$。

表 7.1（PDF 213 / 印刷 190）给出决策矩阵；表 7.2 给出三个临界值 $c_1,c_2,c_3$。$c_1$ 是自由度为 2 和 $3(n-1)$ 的 Dunnett 分布的单侧 $100(1-\alpha)$ 百分位数；$c_2,c_3$ 依赖主要与次要终点的相关 $\rho$（但见第 87 条）。

> **原书问题（第 86 条）**：PDF 213 / 印刷 190 的 Table 7.1 标题把 “Comparisons” 印成 “Compassions”；这是标题拼写错误，不影响矩阵内容。

> **原书问题（第 87 条）**：PDF 212 / 印刷 189 说 $c_2$ 与 $c_3$ 都依赖终点间相关 $\rho$；但表 7.2 中 $c_3=1.988$ 在 $\rho=0.01$ 到 $0.99$ 全部不变，只有 $c_2$ 随 $\rho$ 变化。要么正文把 $c_3$ 误写成相关依赖，要么表 7.2 的 $c_3$ 是单变量分位数而根本不由 $\rho$ 决定；书中没有解释这一不一致。

#### 表 7.1　2×2 门控决策矩阵（逐格转录；PDF 213 / 印刷 190）

| 交集假设（四位二进制） | 拒绝规则 |
|---|---|
| $H^*_{1111}=H_{11}\cap H_{12}\cap H_{21}\cap H_{22}$ | $t_{11}>c_1$ 或 $t_{12}>c_1$ |
| $H^*_{1110}=H_{11}\cap H_{12}\cap H_{21}$ | $t_{11}>c_1$ 或 $t_{12}>c_1$ |
| $H^*_{1101}=H_{11}\cap H_{12}\cap H_{22}$ | $t_{11}>c_1$ 或 $t_{12}>c_1$ |
| $H^*_{1100}=H_{11}\cap H_{12}$ | $t_{11}>c_1$ 或 $t_{12}>c_1$ |
| $H^*_{1011}=H_{11}\cap H_{21}\cap H_{22}$ | $t_{11}>c_1$ 或 $t_{22}>c_2$ |
| $H^*_{1010}=H_{11}\cap H_{21}$ | $t_{11}>c_1$ |
| $H^*_{1001}=H_{11}\cap H_{22}$ | $t_{11}>c_1$ 或 $t_{22}>c_2$ |
| $H^*_{1000}=H_{11}$ | $t_{11}>c_1$ |
| $H^*_{0111}=H_{12}\cap H_{21}\cap H_{22}$ | $t_{12}>c_1$ 或 $t_{21}>c_2$ |
| $H^*_{0110}=H_{12}\cap H_{21}$ | $t_{12}>c_1$ 或 $t_{21}>c_2$ |
| $H^*_{0101}=H_{12}\cap H_{22}$ | $t_{12}>c_1$ |
| $H^*_{0100}=H_{12}$ | $t_{12}>c_1$ |
| $H^*_{0011}=H_{21}\cap H_{22}$ | $t_{21}>c_1$ 或 $t_{22}>c_1$ |
| $H^*_{0010}=H_{21}$ | $t_{21}>c_3$ |
| $H^*_{0001}=H_{22}$ | $t_{22}>c_3$ |

**读法**：矩阵不是「每行单独决定一个假设」，而是「每个交集假设单独检验」。最终是否拒绝 $H_{11}$，要看**包含 $H_{11}$ 的 8 个交集**（$H^*_{1111}$、$H^*_{1110}$、$H^*_{1101}$、$H^*_{1100}$、$H^*_{1011}$、$H^*_{1010}$、$H^*_{1001}$、$H^*_{1000}$）是否全部被拒绝。这就是闭合检验的「超集」要求。

> **原书问题（第 89 条，续）**：PDF 214 / 印刷 191 在解释 $H_{12}$ 的拒绝条件时，把 8 个超集列为 $H^*_{1111}$、$H^*_{1110}$、$H^*_{1101}$、$H^*_{1111}$、$H^*_{0111}$、$H^*_{0110}$、$H^*_{0101}$、$H^*_{0100}$，其中 $H^*_{1111}$ 重复，第四项应为 $H^*_{1100}$。这是列表笔误；按闭合检验，$H_{12}$ 的超集正是前四个含 $H_{11}$ 的交集加后四个不含 $H_{11}$ 的交集。

#### 表 7.2　单个交集假设的临界值（逐格转录；PDF 213 / 印刷 190）

| 终点间相关 $\rho$ | $c_1$ | $c_2$ | $c_3$ |
|---:|---:|---:|---:|
| 0.01 | 2.249 | 2.309 | 1.988 |
| 0.1 | 2.249 | 2.307 | 1.988 |
| 0.5 | 2.249 | 2.291 | 1.988 |
| 0.9 | 2.249 | 2.260 | 1.988 |
| 0.99 | 2.249 | 2.250 | 1.988 |

注：总体单侧 I 类错误率 0.025，每组 30 人；$c_1$ 由 Dunnett 分布（2 个比较、$3(n-1)=87$ 自由度）给出；$c_2$ 随 $\rho$ 增大而减小，$c_3$ 在表中恒为 1.988。

**解释**：若两个主要比较都显著（$t_{11}>c_1$ 且 $t_{12}>c_1$），第二族的假设只要 $t$ 超过 2.249 就可拒绝——此时多重性调整实际上忽略主要族内部的多个检验。若低剂量主要比较不显著（$t_{11}\le c_1$），则低剂量次要比较自动不显著；高剂量次要比较需要 $t_{22}>c_2$（$c_2>c_1$），这是序贯检验的代价。$\rho$ 越高，$c_2$ 越接近 $c_1$，代价越小。

### 7.4.3 教学图：门控决策矩阵

图 7.3 把表 7.1 的规则做成可操作的四格：拖动四个 t 值，选择 $\rho$，看 $H_{11},H_{12},H_{21},H_{22}$ 哪些被拒绝。默认 $t=(2.60,2.00,2.40,2.00)$、$\rho=.5$（$c=(2.249,2.291,1.988)$）会得到：H11 拒绝、H12 保留、H21 拒绝、H22 保留。**这是教学图，不是原书图片的复制。**

```html
<div class="viz" data-viz id="viz-07-gate">
  <div class="viz-head">
    <p class="viz-title">图 7.3　门控决策矩阵：四个 t 值如何决定四个假设（据 7.4.2 重绘）</p>
    <p class="viz-sub">两行=主要/次要终点，两列=低/高剂量；格子内为假设与 t 值。绿色=该假设被拒绝，灰色=保留。c₁=2.249，c₃=1.988；c₂ 由 ρ 查表 7.2。</p>
  </div>
  <div class="viz-body">
    <div class="viz-controls">
      <div class="ctl">
        <label for="v7g-t11">t₁₁（主要/低剂量）</label>
        <input type="range" id="v7g-t11" min="0" max="4" step="0.01" value="2.60">
        <span class="ctl-val" id="v7g-t11-val">2.60</span>
      </div>
      <div class="ctl">
        <label for="v7g-t12">t₁₂（主要/高剂量）</label>
        <input type="range" id="v7g-t12" min="0" max="4" step="0.01" value="2.00">
        <span class="ctl-val" id="v7g-t12-val">2.00</span>
      </div>
      <div class="ctl">
        <label for="v7g-t21">t₂₁（次要/低剂量）</label>
        <input type="range" id="v7g-t21" min="0" max="4" step="0.01" value="2.40">
        <span class="ctl-val" id="v7g-t21-val">2.40</span>
      </div>
      <div class="ctl">
        <label for="v7g-t22">t₂₂（次要/高剂量）</label>
        <input type="range" id="v7g-t22" min="0" max="4" step="0.01" value="2.00">
        <span class="ctl-val" id="v7g-t22-val">2.00</span>
      </div>
      <div class="ctl">
        <label for="v7g-rho">终点间相关 ρ</label>
        <select id="v7g-rho">
          <option value="0.01">0.01</option>
          <option value="0.1">0.1</option>
          <option value="0.5" selected>0.5</option>
          <option value="0.9">0.9</option>
          <option value="0.99">0.99</option>
        </select>
      </div>
    </div>
    <p class="viz-scroll-hint">窄屏可左右滑动查看完整图</p>
    <div id="v7g-fig" class="chart-scroll"></div>
    <div class="viz-readout prose" id="v7g-readout"></div>
  </div>
</div>
<script>
(function () {
  function init() {
    var host = document.getElementById("v7g-fig");
    if (!host || !window.RegStats) return;
    var P = window.RegStats;
    var c1 = 2.249, c3 = 1.988;
    var rhoSel = document.getElementById("v7g-rho");
    var c2map = { "0.01": 2.309, "0.1": 2.307, "0.5": 2.291, "0.9": 2.260, "0.99": 2.250 };
    var in11 = document.getElementById("v7g-t11");
    var in12 = document.getElementById("v7g-t12");
    var in21 = document.getElementById("v7g-t21");
    var in22 = document.getElementById("v7g-t22");
    var out11 = document.getElementById("v7g-t11-val");
    var out12 = document.getElementById("v7g-t12-val");
    var out21 = document.getElementById("v7g-t21-val");
    var out22 = document.getElementById("v7g-t22-val");
    var read = document.getElementById("v7g-readout");

    function intersect(mask) {
      return {
        h11: (mask & 1) > 0, h12: (mask & 2) > 0,
        h21: (mask & 4) > 0, h22: (mask & 8) > 0
      };
    }
    function rule(mask, t, c) {
      var x = intersect(mask);
      if (x.h11 && x.h12) return t[0] > c[0] || t[1] > c[0];
      if (x.h11 && x.h21 && x.h22) return t[0] > c[0] || t[3] > c[1];
      if (x.h11 && x.h21) return t[0] > c[0];
      if (x.h11 && x.h22) return t[0] > c[0] || t[3] > c[1];
      if (x.h11) return t[0] > c[0];
      if (x.h12 && x.h21 && x.h22) return t[1] > c[0] || t[2] > c[1];
      if (x.h12 && x.h21) return t[1] > c[0] || t[2] > c[1];
      if (x.h12 && x.h22) return t[1] > c[0];
      if (x.h12) return t[1] > c[0];
      if (x.h21 && x.h22) return t[2] > c[0] || t[3] > c[0];
      if (x.h21) return t[2] > c[2];
      if (x.h22) return t[3] > c[2];
      return false;
    }
    function decisions(t, c) {
      var rej = {}, masks = [], ok = [], b = [1, 2, 4, 8], nm = ["H11", "H12", "H21", "H22"];
      for (var m = 1; m <= 15; m++) {
        masks.push(m);
        ok.push(rule(m, t, c));
      }
      for (var e = 0; e < 4; e++) {
        var all = true;
        for (var k = 0; k < masks.length; k++) {
          if ((masks[k] & b[e]) > 0 && !ok[k]) all = false;
        }
        rej[nm[e]] = all;
      }
      return rej;
    }

    function draw() {
      var t = [+in11.value, +in12.value, +in21.value, +in22.value];
      var rho = rhoSel.value;
      var c = [c1, c2map[rho], c3];
      [out11, out12, out21, out22].forEach(function (el, i) {
        el.textContent = t[i].toFixed(2);
      });
      var rej = decisions(t, c);

      var chart = new P.Chart(host, {
        height: 330,
        margin: { top: 24, right: 24, bottom: 58, left: 84 },
        xDomain: [0.5, 2.5], yDomain: [0.5, 2.5],
        xTicks: 2, yTicks: 2,
        xTickValues: [1, 2], yTickValues: [1, 2],
        xFormat: function (v) { return v === 1 ? "低剂量" : "高剂量"; },
        yFormat: function (v) { return v === 1 ? "次要终点" : "主要终点"; }
      });
      chart.setScales().axes();

      var cells = [
        { x: 1, y: 2, key: "H11", label: "H₁₁", t: t[0] },
        { x: 2, y: 2, key: "H12", label: "H₁₂", t: t[1] },
        { x: 1, y: 1, key: "H21", label: "H₂₁", t: t[2] },
        { x: 2, y: 1, key: "H22", label: "H₂₂", t: t[3] }
      ];
      cells.forEach(function (d) {
        var yes = rej[d.key];
        chart.rect(d.x - 0.34, d.y - 0.30, 0.68, 0.60, {
          color: yes ? "var(--series-2)" : "var(--series-4)",
          opacity: yes ? 0.22 : 0.10, radius: 5,
          stroke: yes ? "var(--series-2)" : "var(--line)", strokeWidth: 1.2
        });
        chart.text(chart.x(d.x), chart.y(d.y) - 8, d.label, {
          anchor: "middle", size: 12, weight: 700, color: "var(--ink)"
        });
        chart.text(chart.x(d.x), chart.y(d.y) + 14, "t=" + d.t.toFixed(2), {
          anchor: "middle", size: 10.5, color: "var(--ink-2)"
        });
        chart.text(chart.x(d.x), chart.y(d.y) + 30, yes ? "拒绝" : "保留", {
          anchor: "middle", size: 9.5, color: yes ? "var(--series-2)" : "var(--ink-3)"
        });
      });

      var list = [["H11", "主要/低剂量"], ["H12", "主要/高剂量"], ["H21", "次要/低剂量"], ["H22", "次要/高剂量"]];
      var yes = list.filter(function (d) { return rej[d[0]]; }).map(function (d) { return d[0]; });
      var no = list.filter(function (d) { return !rej[d[0]]; }).map(function (d) { return d[0]; });
      read.innerHTML =
        "<span class='k'>ρ</span><b>" + rho + "</b>；c₂=<b>" + c[1].toFixed(3) + "</b>。" +
        "拒绝：<b>" + (yes.length ? yes.join("、") : "无") + "</b>；保留：<b>" + (no.length ? no.join("、") : "无") + "</b>。" +
        "<br><span class='k'>读法</span>H₂₁ 只有在 H₁₁ 被拒后才可能被拒（条件 C）；H₂₂ 还要过 H₁₂∩H₂₂ 这一关，故其 t 值超过 c₃ 并不够。" +
        "把 t₁₁ 拖到 2.0 以下，H₁₁ 与 H₂₁ 都会保留；把 t₁₂ 拖到 2.5，H₁₂ 与 H₂₂ 才有机会。";
    }

    [in11, in12, in21, in22].forEach(function (el) { el.addEventListener("input", draw); });
    rhoSel.addEventListener("change", draw);
    document.getElementById("viz-07-gate").__redraw = draw;
    draw();
  }
  if (document.readyState === "loading") document.addEventListener("DOMContentLoaded", init);
  else init();
})();
</script>
```

### 7.4.4 教学图：FWER 的膨胀

图 7.1 把式 (7.0) 画成曲线：$k$ 从 1 到 20，$FWER=1-(1-\alpha)^k$，三条曲线对应 $\alpha=.01,.05,.10$。拖动 $k$ 与选择 $\alpha$，读数会给出当前 FWER 与 Bonferroni 的 $\alpha/k$ 阈值。**这是教学图，不是原书图片的复制。**

```html
<div class="viz" data-viz id="viz-07-fwer">
  <div class="viz-head">
    <p class="viz-title">图 7.1　多重比较下 FWER 的膨胀（据式 7.0 重绘）</p>
    <p class="viz-sub">横轴为比较数 k，纵轴为至少一次 I 类错误的概率。曲线按独立假设计算 FWER=1−(1−α)^k；实际相依时 FWER 可能低于此值，但 Bonferroni 上界 kα 始终成立。</p>
  </div>
  <div class="viz-body">
    <div class="viz-controls">
      <div class="ctl">
        <label for="v7f-k">比较数 k</label>
        <input type="range" id="v7f-k" min="1" max="20" step="1" value="10">
        <span class="ctl-val" id="v7f-k-val">10</span>
      </div>
      <div class="ctl">
        <label for="v7f-a">每次比较的 α</label>
        <select id="v7f-a">
          <option value="0.01">0.01</option>
          <option value="0.05" selected>0.05</option>
          <option value="0.10">0.10</option>
        </select>
      </div>
    </div>
    <p class="viz-scroll-hint">窄屏可左右滑动查看完整图</p>
    <div id="v7f-fig" class="chart-scroll"></div>
    <div class="viz-legend">
      <span class="item"><span class="swatch" style="background:var(--series-1)"></span>α=.01</span>
      <span class="item"><span class="swatch" style="background:var(--series-2)"></span>α=.05</span>
      <span class="item"><span class="swatch" style="background:var(--series-4)"></span>α=.10</span>
    </div>
    <div class="viz-readout prose" id="v7f-readout"></div>
  </div>
</div>
<script>
(function () {
  function init() {
    var host = document.getElementById("v7f-fig");
    if (!host || !window.RegStats) return;
    var P = window.RegStats;
    var kIn = document.getElementById("v7f-k");
    var aIn = document.getElementById("v7f-a");
    var kVal = document.getElementById("v7f-k-val");
    var read = document.getElementById("v7f-readout");
    var colors = ["var(--series-1)", "var(--series-2)", "var(--series-4)"];
    var alphas = [0.01, 0.05, 0.10];
    function fwer(a, k) { return 1 - Math.pow(1 - a, k); }

    function draw() {
      var k = +kIn.value, a = +aIn.value;
      kVal.textContent = k;
      var chart = new P.Chart(host, {
        height: 300,
        margin: { top: 30, right: 30, bottom: 58, left: 66 },
        xDomain: [1, 20], yDomain: [0, 1],
        xTicks: 5, yTicks: 5,
        xFormat: function (v) { return v.toFixed(0); },
        yFormat: function (v) { return v.toFixed(2); },
        xLabel: "比较数 k", yLabel: "FWER"
      });
      chart.setScales().axes();

      alphas.forEach(function (alpha, i) {
        var pts = [];
        for (var j = 1; j <= 20; j++) pts.push([j, fwer(alpha, j)]);
        chart.line(pts, { color: colors[i], width: 2, dash: i === 1 ? "" : "6 4" });
      });
      chart.vline(k, { color: "var(--line-strong)", dash: "4 4" });
      chart.dots([[k, fwer(a, k)]], { color: "var(--ink)", r: 4.5 });

      var f = fwer(a, k);
      read.innerHTML =
        "<span class='k'>CWE</span><b>" + a.toFixed(2) + "</b>；" +
        "<span class='k'>FWER（独立）</span><b>" + f.toFixed(3) + "</b>（" + (100 * f).toFixed(1) + "%）。" +
        "Bonferroni 的每次比较阈值 <b>" + (a / k).toFixed(4) + "</b>；Bonferroni 上界 <b>" + Math.min(1, k * a).toFixed(2) + "</b>。" +
        "<br><span class='k'>读法</span>把 k 拖到 20：α=.05 时 FWER 约 64%；若 20 次检验互不独立，实际 FWER 可能低于 64%，但仍远高于 5%。";
    }

    kIn.addEventListener("input", draw);
    aIn.addEventListener("change", draw);
    document.getElementById("viz-07-fwer").__redraw = draw;
    draw();
  }
  if (document.readyState === "loading") document.addEventListener("DOMContentLoaded", init);
  else init();
})();
</script>
```

### 7.4.5 教学图：Bonferroni 的效能代价

图 7.2 把「多重性不只控制 FWER，还损失效能」画出来：横轴是标准化效应 $\delta$，纵轴是两样本/单样本 z 近似下的效能；两条曲线分别是未调整 $\alpha=.05$ 与 Bonferroni $\alpha/m$。拖动 $m$ 与 $n$，读数给出当前 $\delta$ 下的效能损失和达到 80% 效能所需样本量。**这是教学图，不是原书图片的复制；效能公式是教学近似，不是原书的精确样本量公式。**

```html
<div class="viz" data-viz id="viz-07-power">
  <div class="viz-head">
    <p class="viz-title">图 7.2　Bonferroni 的效能代价（教学近似）</p>
    <p class="viz-sub">单样本/两样本 z 近似：效能≈1−Φ(z₁₋α/2−δ√n)+Φ(−z₁₋α/2−δ√n)。实线为 α=.05，虚线为 α=.05/m。m 越大，达到同一效能所需的 δ 或 n 越大。</p>
  </div>
  <div class="viz-body">
    <div class="viz-controls">
      <div class="ctl">
        <label for="v7p-m">比较数 m</label>
        <input type="range" id="v7p-m" min="1" max="10" step="1" value="4">
        <span class="ctl-val" id="v7p-m-val">4</span>
      </div>
      <div class="ctl">
        <label for="v7p-n">每组样本量 n</label>
        <select id="v7p-n">
          <option value="50">50</option>
          <option value="100" selected>100</option>
          <option value="200">200</option>
        </select>
      </div>
      <div class="ctl">
        <label for="v7p-d">标准化效应 δ</label>
        <input type="range" id="v7p-d" min="0.05" max="1.00" step="0.01" value="0.30">
        <span class="ctl-val" id="v7p-d-val">0.30</span>
      </div>
    </div>
    <p class="viz-scroll-hint">窄屏可左右滑动查看完整图</p>
    <div id="v7p-fig" class="chart-scroll"></div>
    <div class="viz-legend">
      <span class="item"><span class="swatch" style="background:var(--series-1)"></span>α=.05</span>
      <span class="item"><span class="swatch dash" style="background:var(--series-2)"></span>α=.05/m</span>
    </div>
    <div class="viz-readout prose" id="v7p-readout"></div>
  </div>
</div>
<script>
(function () {
  function init() {
    var host = document.getElementById("v7p-fig");
    if (!host || !window.RegStats) return;
    var P = window.RegStats;
    var mIn = document.getElementById("v7p-m");
    var nIn = document.getElementById("v7p-n");
    var dIn = document.getElementById("v7p-d");
    var mVal = document.getElementById("v7p-m-val");
    var dVal = document.getElementById("v7p-d-val");
    var read = document.getElementById("v7p-readout");

    function erf(x) {
      var sign = x < 0 ? -1 : 1;
      x = Math.abs(x);
      var t = 1 / (1 + 0.3275911 * x);
      var y = 1 - (((((1.061405429 * t - 1.453152027) * t) + 1.421413741) * t - 0.284496736) * t + 0.254829592) * t * Math.exp(-x * x);
      return sign * y;
    }
    function Phi(x) { return 0.5 * (1 + erf(x / Math.SQRT2)); }
    function invPhi(p) {
      var lo = -10, hi = 10, mid = 0;
      for (var i = 0; i < 80; i++) {
        mid = (lo + hi) / 2;
        if (Phi(mid) < p) lo = mid; else hi = mid;
      }
      return (lo + hi) / 2;
    }
    function power(d, n, a) {
      var z = invPhi(1 - a / 2);
      return 1 - Phi(z - d * Math.sqrt(n)) + Phi(-z - d * Math.sqrt(n));
    }
    function n80(d, a) {
      if (d <= 0) return Infinity;
      var z = invPhi(1 - a / 2);
      return Math.pow((z + invPhi(0.80)) / d, 2);
    }

    function draw() {
      var m = +mIn.value, n = +nIn.value, d = +dIn.value;
      mVal.textContent = m;
      dVal.textContent = d.toFixed(2);
      var chart = new P.Chart(host, {
        height: 300,
        margin: { top: 30, right: 30, bottom: 58, left: 66 },
        xDomain: [0, 1.2], yDomain: [0, 1],
        xTicks: 6, yTicks: 5,
        xFormat: function (v) { return v.toFixed(1); },
        yFormat: function (v) { return v.toFixed(2); },
        xLabel: "标准化效应 δ", yLabel: "效能"
      });
      chart.setScales().axes();

      var p1 = [], p2 = [];
      for (var i = 0; i <= 60; i++) {
        var x = 1.2 * i / 60;
        p1.push([x, power(x, n, 0.05)]);
        p2.push([x, power(x, n, 0.05 / m)]);
      }
      chart.line(p1, { color: "var(--series-1)", width: 2.2 });
      chart.line(p2, { color: "var(--series-2)", width: 2.2, dash: "7 5" });
      chart.vline(d, { color: "var(--line-strong)", dash: "4 4" });
      chart.dots([[d, power(d, n, 0.05)], [d, power(d, n, 0.05 / m)]], { color: "var(--ink)", r: 4.5 });

      var pu = power(d, n, 0.05), pb = power(d, n, 0.05 / m);
      var nu = n80(d, 0.05), nb = n80(d, 0.05 / m);
      read.innerHTML =
        "<span class='k'>未调整</span>效能 <b>" + pu.toFixed(3) + "</b>；" +
        "<span class='k'>Bonferroni</span>效能 <b>" + pb.toFixed(3) + "</b>；损失 <b>" + Math.max(0, pu - pb).toFixed(3) + "</b>。" +
        "达到 80% 所需 n：未调整约 <b>" + Math.ceil(nu) + "</b>，调整后约 <b>" + (isFinite(nb) ? Math.ceil(nb) : "∞") + "</b>。" +
        "<br><span class='k'>读法</span>把 m 拖到 10：同样 δ 与 n，Bonferroni 的效能明显下降；要补回效能，只能增大 n 或效应。";
    }

    mIn.addEventListener("input", draw);
    nIn.addEventListener("change", draw);
    dIn.addEventListener("input", draw);
    document.getElementById("viz-07-power").__redraw = draw;
    draw();
  }
  if (document.readyState === "loading") document.addEventListener("DOMContentLoaded", init);
  else init();
})();
</script>
```

## 教学补充

1. **多重性先问宣称，再问方法**：一个主要终点 + 一个主要宣称，通常不需调整；两个主要终点共同支撑一个宣称，也不一定按两个独立检验处理；多个独立宣称才需要分 $\alpha$。先画「宣称—终点—比较」的树，再选程序。
2. **CWE 与 FWER 不是同义词**：CWE 是每次比较的错误率，FWER 是整个族的至少一次错误率。Bonferroni 把 CWE 改为 $\alpha/k$，从而控制 FWER。
3. **保守不等于安全**：Bonferroni 在强相关下过保守，损失效能；Tukey/Dunnett 利用结构，通常更有力。选程序要看设计（是否一个对照、是否均衡、相关结构）。
4. **闭合检验的核心是超集**：要拒绝一个假设，必须拒绝所有包含它的交集假设；不是它的子集。记住「向上看」而不是「向下看」。
5. **门控不是「先主要、后次要」的口号**：条件 A/B/C 还要求次要检验与对应的主要剂量–对照配对，且主要结论不受次要统计量影响。
6. **表 7.1 要按交集读**：每行是一个交集假设的检验；不是每行直接决定一个基本假设。
7. **$c_2>c_1>c_3$ 是代价**：当主要比较未全部显著时，次要比较要用更严格的 $c_2$；相关性越高，代价越小。
8. **FDR 适合探索/安全性筛查**：FDR 控制的是被拒绝者中的假阳性比例；如果每个拒绝都要成为独立监管宣称，FWER 更合适。

## R 复算

`code/chapter-07.R` 用 R 4.6.0 实跑，exit 0；下面原样贴入输出。脚本覆盖：FWER 曲线、Bonferroni/Holm/Hochberg 调整 p 值、全局原假设下的 FWER 模拟、表 7.1 决策矩阵的教学算例、表 7.2 的 $c_1$ 模拟核对。**这是教学实现，不是原书代码/SAS 输出。**

```text
============================================================
第 7 章《多重性》复算 —— 教学实现，不是原书代码/SAS 输出
============================================================

=== 1. CWE 与 FWER（式 FWER=1-(1-alpha)^k；原书印刷 180 / PDF 203）===
原书在 k 个比较、每个 CWE=alpha 时直接写 FWER=1-(1-alpha)^k。
该等式只在各检验独立时成立；相依时 FWER 一般小于该值（Bonferroni 上界仍成立）。

  k FWER_indep
  1     0.0500
  2     0.0975
  5     0.2262
 10     0.4013
 20     0.6415
 50     0.9231
alpha=0.05、k=20 时，独立假定下 FWER=0.6415（约 64.2%）。

=== 2. 三种 p 值调整（m=4，alpha=0.05；教学构造）===
 p_ordered Bonferroni  Holm Hochberg
     0.001      0.004 0.004    0.004
     0.012      0.048 0.036    0.036
     0.030      0.120 0.060    0.049
     0.049      0.196 0.060    0.049
拒绝个数：Bonferroni=2，Holm=2，Hochberg=4（alpha=0.05）。
Hochberg 在这个算例中多拒绝两个，说明 step-up 在独立/正相依时通常比 Holm 更有力；
但 Hochberg 在任意相依下不保证 FWER，不能无条件替代 Holm。

=== 3. 全局原假设下的 FWER 模拟（m=4，100,000 次）===
Bonferroni 至少拒绝一个：0.0490
Holm 至少拒绝一个：    0.0490（全局层面与 Bonferroni 同一事件）
Hochberg 至少拒绝一个： 0.0491
三者都接近 0.05；Bonferroni/Holm 的全局事件相同，差别在逐步拒绝后能多拒绝几个。

=== 4. 表 7.1 决策矩阵的算例（t 与 c 为教学构造，非原书数据）===
输入：t11=2.600, t12=2.000, t21=2.400, t22=2.000；c=(2.249,2.291,1.988)
15 个交集假设的拒绝结果（1=拒绝，0=保留）：
 [1] 1 0 1 1 1 1 1 1 1 0 1 1 1 1 1
H11：包含它的 8 个交集全部拒绝？是 -> 拒绝
H12：包含它的 8 个交集全部拒绝？否 -> 保留
H21：包含它的 8 个交集全部拒绝？是 -> 拒绝
H22：包含它的 8 个交集全部拒绝？否 -> 保留
读法：H21（次要低剂量）被拒绝，因为它对应的主要低剂量 H11 已被拒绝；
H22 的 t 值 2.000 虽超过 c3=1.988，但交集 H12∩H22 的规则 t12>c1 不成立，
因此 H22 仍保留。这正是门控：次要检验依赖对应的主要检验。

=== 5. 表 7.2 的 c1 模拟核对（2 个剂量-对照比较，每组 n=30，df=87）===
模拟的单侧 97.5% 分位数 = 2.245；表 7.2 的 c1 = 2.249，差 0.004。
模拟用相关 0.5、df=87 的二元 t（共享对照的分组结构），与 Dunnett 设定一致；
c2、c3 需要终点间相关 rho 与更复杂的联合分布，本脚本不模拟，只转录表 7.2。

=== 复算结束 ===
```

**数值说明**：$c_1$ 模拟值 2.245 与表 7.2 的 2.249 差 0.004，在 20 万次模拟的误差范围内；FWER 模拟 0.049 与名义 0.05 接近。表 7.1 的算例 t 值与 c 值中，t 为教学构造；c 取表 7.2 的 $\rho=.5$ 行。

## 案例 7.1　2×2 门控的决策（教学构造，不是原书数据）

**背景**：某剂量–反应试验有两个剂量（低、高）与安慰剂，主要终点为疗效，次要终点为症状评分。$n=30$/组，$\alpha=.025$（单侧），取表 7.2 的 $c_1=2.249,c_2=2.291,c_3=1.988$。假设四个 t 统计量为

$$
t_{11}=2.60,\quad t_{12}=2.00,\quad t_{21}=2.40,\quad t_{22}=2.00.
$$

**问题**：按表 7.1，哪些假设被拒绝？

**解**：

- H11：包含它的 8 个交集全部拒绝（$t_{11}>c_1$ 且其余规则均满足）→ **拒绝**。
- H12：$t_{12}=2.00<2.249$，交集 $H^*_{0100}=H_{12}$ 的规则不成立 → **保留**。
- H21：包含它的交集均满足（$t_{21}=2.40>c_1$，且 $t_{21}>c_2$）→ **拒绝**；这依赖 H11 已被拒绝（条件 C）。
- H22：$t_{22}=2.00>c_3=1.988$，但交集 $H^*_{0101}=H_{12}\cap H_{22}$ 的规则是 $t_{12}>c_1$，而 $t_{12}=2.00<2.249$，故该交集未被拒绝 → **保留**。

**结论**：H11 与 H21 被拒绝；H12 与 H22 保留。H22 的 t 值虽超过 $c_3$，仍然不能拒绝——这正是闭合检验/门控的「超集」要求，也是「次要高剂量」必须依赖「主要高剂量」的体现。

## 练习（10 道，答案折叠）

<details>
<summary>练习 7.1　CWE 与 FWER</summary>

$k=5$、$\alpha=.05$，独立假定下 FWER 是多少？Bonferroni 上界是多少？

**答案**：FWER $=1-(.95)^5=.2262$（22.6%）；Bonferroni 上界 $k\alpha=.25$。独立公式值略低于上界。
</details>

<details>
<summary>练习 7.2　Bonferroni 的临界值</summary>

$k=4$ 个比较、双侧 $\alpha=.05$，Bonferroni 每次比较的显著性水平与临界 z 约是多少？

**答案**：每次 $\alpha/k=.0125$，双侧尾部各 .00625，临界 z≈2.498。
</details>

<details>
<summary>练习 7.3　式 (7.1) 的问题</summary>

书印 (7.1) 用 $t_{\alpha/2}(v)$，但文字说所有推断在 $\alpha/k$ 水平。若照公式做，实际有没有 Bonferroni 调整？应改为什么？

**答案**：没有；(7.1) 的临界值应改为 $t_{\alpha/(2k)}(v)$（双侧）或 $t_{\alpha/k}(v)$（单侧）。否则每个比较仍在 $\alpha$ 水平，FWER 不受控。
</details>

<details>
<summary>练习 7.4　Tukey vs Bonferroni</summary>

$k=4$ 个治疗、每组等样本量、方差齐性。为什么 Tukey 通常比 Bonferroni 更有力？

**答案**：Tukey 用学生化极差 $q(\alpha,k,v)$，利用了所有比较共享均值与合并方差的结构，临界值比 Bonferroni 的 $t_{\alpha/(2m)}$ 小；Bonferroni 不利用相关性，较保守。
</details>

<details>
<summary>练习 7.5　Dunnett 的适用场景</summary>

什么时候用 Dunnett 而不是 Tukey？Dunnett 的 $k-1$ 个比较为什么相关？

**答案**：多个治疗只与**同一个对照**比较时用 Dunnett；Tukey 用于所有两两比较。$k-1$ 个治疗–对照比较共享同一对照均值与同一合并方差，因此统计量相关；多元 t 的相关系数由设计决定。
</details>

<details>
<summary>练习 7.6　闭合检验的方向</summary>

$H_P=H_1\cap H_2$。要拒绝 $H_1$，需要检查哪些交集？是 $H_P$ 的子集还是超集？

**答案**：需要检查所有包含 $H_1$ 的交集，即 $H_1$ 本身、$H_1\cap H_2$（以及更多假设时的所有超集）；$H_1\cap H_2$ 是 $H_1$ 的超集（在假设集合意义上 $P\subset Q$）。不是只检查 $H_1$ 的子集。
</details>

<details>
<summary>练习 7.7　Holm 与 Hochberg</summary>

$m=4$，有序 p 值 $(.001,.012,.030,.049)$，$\alpha=.05$。分别用 Bonferroni、Holm、Hochberg，拒绝几个？

**答案**：Bonferroni 调整 p 为 $(.004,.048,.120,.196)$，拒绝 2 个；Holm 为 $(.004,.036,.060,.060)$，拒绝 2 个；Hochberg 为 $(.004,.036,.049,.049)$，拒绝 4 个。Hochberg 在独立/正相依下更有力，但任意相依下不保证 FWER。
</details>

<details>
<summary>练习 7.8　门控条件 C</summary>

为什么 $H_{21}$ 只有 $H_{11}$ 被拒绝后才能被拒绝？若 $t_{21}$ 很大但 $t_{11}$ 不显著，会怎样？

**答案**：条件 C 要求次要低剂量比较只在对应的主要低剂量比较显著时才有意义；闭合检验中，$H_{21}$ 的超集 $H^*_{1010}=H_{11}\cap H_{21}$ 的规则是 $t_{11}>c_1$，$t_{11}$ 不显著则该交集保留，故 $H_{21}$ 不能拒绝。
</details>

<details>
<summary>练习 7.9　$c_1,c_2,c_3$ 的大小</summary>

表 7.2 中 $c_2>c_1>c_3$，为什么？$c_2$ 随 $\rho$ 如何变化？

**答案**：$c_1$ 是两个主要比较的 Dunnett 临界值；$c_2$ 是主要比较部分显著时次要比较的临界值，需更大以付出序贯代价；$c_3$ 是次要单假设的临界值，较小。$c_2$ 随 $\rho$ 增大而减小（2.309→2.250），因为终点相关性越高，序贯惩罚越小。
</details>

<details>
<summary>练习 7.10　FDR 与 FWER</summary>

安全性数据有 100 个检验，真正想筛出信号。为什么 FDR 比 FWER 合适？FDR 是否保证每个拒绝都是真的？

**答案**：FDR 控制被拒绝假设中假阳性的期望比例；100 个检验若严格控制 FWER，会几乎没有效能。FDR 允许少量假阳性以换取更多真信号，但不保证每个拒绝都真；若每个拒绝都要成为监管宣称，应回到 FWER。
</details>

<details>
<summary>自检 A　强控制 vs 弱控制</summary>

FWER 的「强控制」与「弱控制」差别是什么？闭合检验控制的是哪一种？

**答案**：弱控制只在全局原假设（所有 $H_i$ 都真）下控制 FWER；强控制对任意子集原假设都控制。闭合检验强控制 FWER。
</details>

<details>
<summary>自检 B　为什么不能只调整主要终点</summary>

若主要终点有两个，次要终点有三个，只对两个主要终点做 Bonferroni、对次要终点不调整，会有什么问题？

**答案**：若次要终点也被用作监管宣称，未调整会使次要宣称的 FWER 失控；正确做法是先按宣称分层，再在每一层内控制，并用门控把次要层挂到主要层之后。
</details>

<details>
<summary>自检 C　表 7.1 的超集计数</summary>

$H_{11}$ 的超集有几个？请按四位二进制列出。

**答案**：8 个：$H^*_{1111}$、$H^*_{1110}$、$H^*_{1101}$、$H^*_{1100}$、$H^*_{1011}$、$H^*_{1010}$、$H^*_{1001}$、$H^*_{1000}$（即所有第一位为 1 的非空交集）。
</details>

## 英汉术语

| English | 中文 | 读法 |
|---|---|---|
| multiplicity | 多重性 | 同时性框架下的多重推断 |
| multiple comparisons | 多重比较 | 多个治疗/终点/时间点的比较 |
| comparison-wise error rate (CWE) | 逐比较错误率 | 每次比较的 I 类错误率 |
| experiment-wise error rate (EWE) | 逐试验错误率 | 整个试验至少一次错误 |
| family-wise error rate (FWER) | 族错误率 | 一个假设族的至少一次错误 |
| false discovery rate (FDR) | 错误发现率 | 被拒绝者中假阳性的期望比例 |
| single-step procedure | 单步程序 | 所有比较同一临界值 |
| step-down procedure | 逐步下降程序 | 从最小 p 值开始 |
| step-up procedure | 逐步上升程序 | 从最大 p 值开始 |
| Bonferroni correction | Bonferroni 校正 | $\alpha/k$ |
| Tukey multiple range test | Tukey 多重极差检验 | 学生化极差 |
| studentized range | 学生化极差 | $q(\alpha,k,v)$ |
| Dunnett test | Dunnett 检验 | 多治疗 vs 同一对照 |
| Duncan multiple-range test | Duncan 多重极差检验 | 保护水平随 p 变 |
| closed testing procedure | 闭合检验程序 | 交集假设 + 超集拒绝 |
| intersection hypothesis | 交集假设 | $\cap_{j\in P}H_j$ |
| elementary hypothesis | 基本假设 | 单个 $H_i$ |
| gatekeeping procedure | 门控程序 | 按族顺序检验 |
| family of hypotheses | 假设族 | 共同控制错误率的一组假设 |
| alpha splitting | $\alpha$ 分割 | 把总 $\alpha$ 分给多个宣称 |
| fixed-sequence | 固定顺序 | 按预设顺序检验 |
| hierarchical testing | 层次检验 | 先主要后次要 |
| strong control | 强控制 | 对任意子集原假设都控制 |
| weak control | 弱控制 | 只在全局原假设下控制 |
| adjusted p-value | 校正 p 值 | 可与 $\alpha$ 直接比较 |
| Simes test | Simes 检验 | 全局 p 值 = m min p(i)/i |
| Holm procedure | Holm 程序 | step-down，强控制 |
| Hochberg procedure | Hochberg 程序 | step-up，依赖假定 |
| Hommel procedure | Hommel 程序 | 闭合 + Simes |
| Rom procedure | Rom 程序 | step-up，略优于 Hochberg |
| decision matrix | 决策矩阵 | 表 7.1，交集假设的规则表 |

## 易错点（20 条）

1. **把 CWE 当 FWER**：CWE 是每次比较，FWER 是整个族。
2. **无条件使用 $1-(1-\alpha)^k$**：只在独立/特定相依下成立；任意相依只能用上界。
3. **忘记两两比较的数量**：$k$ 个治疗有 $k(k-1)/2$ 个比较，不是 $k$ 个。
4. **Bonferroni 用 $\alpha/k$ 但临界值仍写 $t_{\alpha/2}$**：公式与文字不一致（第 85 条）。
5. **把 Tukey 用于非均衡、异方差数据**：需用 Tukey–Kramer 或改程序。
6. **把 Dunnett 用于所有两两比较**：Dunnett 只适用于多治疗 vs 同一对照。
7. **把 Duncan 当 Tukey 的等价替代**：Duncan 不控制 FWER（第 90 条）。
8. **闭合检验看子集**：应看包含该假设的超集（第 84 条）。
9. **只拒绝一个交集就宣布基本假设**：必须所有超集都被拒绝。
10. **把 Hochberg 无条件替代 Holm**：Hochberg 在任意相依下不保证 FWER。
11. **把 Hommel 说成完全不控制 FWER**：它在独立/正相依下控制（第 88 条）。
12. **门控只做「先主要后次要」**：还要满足条件 B/C，且次要与对应主要剂量配对。
13. **把次要终点全部塞进主要族**：假设族过大，过度惩罚。
14. **把支持性分析塞进监管宣称**：族过小，FWER 失控。
15. **混淆 $c_1,c_2,c_3$**：$c_2>c_1>c_3$；$c_2$ 随 $\rho$ 增大而减小。
16. **以为 $t_{22}>c_3$ 就能拒绝 H22**：还要过 $H_{12}\cap H_{22}$ 这一关。
17. **把 Table 7.1 每行当成一个基本假设**：每行是一个交集假设。
18. **忘记 $\alpha$ 分割的代价**：分给多个宣称后，每个宣称的 $\alpha$ 变小，效能下降。
19. **把 FDR 当 FWER**：FDR 控制比例，FWER 控制至少一次。
20. **只报告未校正 p 值**：监管提交应同时给出校正 p 值或明确调整程序。

## 原书问题记录（第 83–91 条）

83. **FWER 公式缺独立前提**：PDF 203 / 印刷 180 写 “for k comparisons, CWE=α and FWER=1−(1−α)^k”，未说明该等式只在独立/特定相依下成立；任意相依只有 $\le k\alpha$ 的上界。
84. **闭合检验的子集方向写反**：PDF 208 / 印刷 185 印 “for all $Q\subset P$”，应为 $Q\supseteq P$（包含 $P$ 的超集）；照印的实现不能控制 FWER。
85. **式 (7.1) 与 $\alpha/k$ 不一致**：PDF 206 / 印刷 183 的 (7.1) 用 $t_{\alpha/2}(v)$，文字却说所有推断在 $\alpha/k$ 水平；Bonferroni 的临界值应为 $t_{\alpha/(2k)}(v)$（双侧）或 $t_{\alpha/k}(v)$（单侧）。
86. **Table 7.1 标题拼写**：PDF 213 / 印刷 190 把 “Comparisons” 印成 “Compassions”。
87. **$c_3$ 的相关性表述与表 7.2 不一致**：PDF 212 / 印刷 189 说 $c_2,c_3$ 都依赖 $\rho$；表 7.2 中 $c_3=1.988$ 对所有 $\rho$ 不变，只有 $c_2$ 变化。
88. **Hommel 的表述顺序易误解**：PDF 210 / 印刷 187 先说 Hommel「不保持 FWER」，再说它在独立/正相依时保护 FWER；准确说法应把条件放在前面。
89. **$H_{ir}$ 下标误植**：PDF 208 / 印刷 185 的 “elementary hypothesis $H_{ir}$” 应为 $H_i$。
90. **Duncan 程序未提醒不控制 FWER**：PDF 207 / 印刷 184 把 Duncan 作为 Tukey 的替代，并写 $q(\alpha_p,p,v)$；Duncan 的保护水平随 $p$ 变，不能当作强控制 FWER 的程序。
91. **PDF 214 / 印刷 191 的超集列表重复**：解释 $H_{12}$ 的 8 个超集时，$H^*_{1111}$ 出现两次，第四项应为 $H^*_{1100}$。

> 说明：第 83–91 条是本讲核对英文 PDF 后新增的记录；第 73–82 条见第 06 讲。第 84、85 条是概念/公式错误，不只是排版问题；第 86、89、91 条是排版/下标问题。

## 复习验收清单（25 项）

- [ ] 能区分临床有意义差异与统计显著差异；
- [ ] 能列出七类多重性；
- [ ] 能写 CWE、FWER 定义；
- [ ] 能指出 $1-(1-\alpha)^k$ 的独立前提；
- [ ] 能区分单步/step-down/step-up；
- [ ] 能说出 FDR 与 FWER 的差别；
- [ ] 能概述 ICH E9、EMEA、FDA 2017 与 Snapinn 的立场；
- [ ] 能回答四个争议问题；
- [ ] 能写 Bonferroni 的 (7.1) 并指出 $\alpha/k$ 的正确临界值；
- [ ] 能写 Tukey 的 (7.2)/(7.3)；
- [ ] 能说明 Duncan 的 FWER 问题；
- [ ] 能写 Dunnett 的 (7.5)/(7.6)；
- [ ] 能复述闭合检验并指出超集方向；
- [ ] 能写 Holm/Hochberg 的临界值与方向；
- [ ] 能说出 Simes/Hommel/Rom 的适用条件；
- [ ] 能写门控条件 A/B/C；
- [ ] 能读表 7.1 的 15 个交集；
- [ ] 能解释 $H_{11}$ 的 8 个超集；
- [ ] 能算案例 7.1 的四个决策；
- [ ] 能解释 $c_2>c_1>c_3$；
- [ ] 能说明 $c_2$ 随 $\rho$ 增大而减小；
- [ ] 能复算 FWER=0.6415（k=20, α=.05）；
- [ ] 能复算 Hochberg 调整 p（练习 7.7）；
- [ ] 能模拟/核对 $c_1=2.249$；
- [ ] 能指出第 83–91 条中的至少 5 条。

## 下一讲

**第 8 章　样本量**（印刷 195–218 / PDF 218–241，译本 `chapter15.html`）。第 7 章控制「同时犯错的概率」，第 8 章回到「需要多少人才够」。预习时先回看第 3 章的 t/CI 与第 5 章的 NI 样本量，把「平行、交叉、非劣效、等效/相似性、多终点、自适应」六类设计的样本量公式分栏整理。
