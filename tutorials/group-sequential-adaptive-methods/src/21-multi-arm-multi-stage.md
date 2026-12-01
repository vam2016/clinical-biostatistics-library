# 第 21 讲　多组多阶段试验

> **本讲依据**：原书第 21 章，印刷页 401–413（PDF 物理页 426–438）。译本 `chapter32.html` 页首标的「原书第 426–438 页」是 PDF 物理页，不是印刷页；本讲引用一律用印刷页。
>
> 书中公式 (21.1)–(21.8)、表 21.1–21.4 与两个例子按原书转述并独立复算；凡标「教学构造」的模拟、图表与案例，都是讲解需要而构造，不是原书数据。作者观点、领域共识与教学补充在文中分开标注。

## 学习目标

读完这一讲，你应该能够：

1. 定义多组多阶段（MAMS）试验，说明它相对多个双组试验的优势与代价。
2. 区分 umbrella、basket 与 master protocol，并指出 MAMS 的「剔除治疗组」与「改变分配比例」分别解决什么问题。
3. 写出全局 χ² 统计量 (21.1)–(21.2)，说明它的边际分布、非中心参数，以及为什么 $S_1,\ldots,S_K$ 不具有典范联合分布。
4. 用 Helmert 变换解释 $S_k$ 的 Markov 结构，说明表 21.1 的 Pocock 型与 O'Brien–Fleming 型边界常数从何而来。
5. 写出成组序贯 F 统计量 (21.3) 与显著性水平进路 (21.4)，说明未知方差下自由度如何确定。
6. 写出趋势统计量 (21.5)，验证它服从典范联合分布，并解释它在单调备择下为何比 omnibus χ² 更有力。
7. 列出三类两两比较，写出各自的 $p$，并用 Bonferroni 在 $\alpha/p$ 水平上强控制 FWER。
8. 复现 Example 1 的 O'Brien–Fleming 边界 $2.681\sqrt{5/k}$ 与 $2.448\sqrt{5/k}$。
9. 写出 Dunnett 模型 (21.6)–(21.7)，说明 $\rho=n/(n_0+n)$ 的来源，并用一维积分计算 $C_D(J,\rho,\alpha)$。
10. 把 Dunnett 检验嵌入闭合检验程序，实现逐步下降版本，并解释为什么它只需至多 $J$ 个交集检验。
11. 计算 Example 2 的交集 P 值与调整 P 值，复现表 21.3–21.4，并比较 Dunnett 与 Simes 的结论。
12. 说明 LSD 与 Newman–Keuls 只弱控制 FWER，能用 $\mu_1=\mu_2\ll\mu_3=\mu_4$ 的 $2\alpha$ 反例解释。
13. 写出带治疗选择的成组序贯 Dunnett 的多元典范分布 (i)–(v)，说明 Stallard–Todd、Stallard–Friede 与 Magirr–Jaki–Whitehead 的假设、选择偏倚与计算策略。

## 先修检查

这一讲默认你已经掌握：

- **第 19 讲 §19.2**：Bonferroni 校正、FWER 的强控制、共同主要终点与「任一显著即可」的区别。
- **第 20 讲 §20.3、§20.7**：闭合检验程序（CTP）、交集假设、调整 P 值的定义。
- **第 08 讲 §8.2–8.3**：错误消耗函数与 $\rho$ 族边界；本讲只用到「边界可按信息分数预先设定」这一层。
- **第 15 讲 §15.1**：典范联合分布：$Z_k$ 的均值为 $\theta\sqrt{\mathcal I_k}$，相关系数为 $\sqrt{\mathcal I_{k_1}/\mathcal I_{k_2}}$。
- **多元正态**：协方差矩阵、条件分布、多元正态的矩形概率。

**快速自检**（能答出再往下读）：

1. 对 $J$ 个治疗组与一个对照，若只关心「每个试验组是否优于对照」，共有几个原假设？若关心全部两两比较，共有几个？
2. 设 $Z_1,\ldots,Z_J$ 是标准化均值差，任意两个的相关系数为 $\rho$。当 $\rho\to1$ 时，$\max_j Z_j$ 的分布退化成什么？Dunnett 临界值会趋向哪个值？
3. 一个水平 $\alpha$ 的全局 χ² 检验拒绝了「所有均值相等」，能否直接对每个两两差做水平 $\alpha$ 的检验？为什么？

> 答案要点：(1) 与对照比较是 $J$ 个；全部两两比较是 $J(J-1)/2$ 个（若含对照，则 $J+1$ 组共 $(J+1)J/2$ 个）。(2) 所有 $Z_j$ 完全正相关，$\max_j Z_j=Z_1\sim N(0,1)$，临界值趋向 $z_{1-\alpha}$；单侧 $\alpha=0.025$ 时为 $1.96$。(3) 不能；全局检验只控制「至少一个差异」的总错误率，拒绝后逐个做 $\alpha$ 检验会重复使用同一份数据，FWER 超过 $\alpha$。这正是 LSD 程序只弱控制的原因。

---

## 21.1 什么是 MAMS

**多组多阶段试验**（multi-arm multi-stage trial, MAMS）是指满足两个条件的试验：

- 有 **三个或三个以上治疗组**（通常包括一个对照）；
- 有 **两次或两次以上分析**（至少一次期中分析加一次最终分析）。

两个条件缺一不可。只有多个治疗组、但只分析一次，是普通的固定样本多组试验；只有两个治疗组、但分析多次，是经典的成组序贯试验。MAMS 把「多组」与「多阶段」叠在一起，因而同时面对多重性与序贯性两套问题。

### 21.1.1 为什么要把治疗组放进同一个试验

与分别开展多个双组试验相比，MAMS 的好处主要有三类。

**规模经济。** 同一套方案、同一套 CRF、同一个 DSMB、同一套药物供应与监查系统，分摊到多个治疗组上，固定成本更低。分开做多个试验，每个试验都要重复这些开销。

**共享对照。** 多组试验只需要一个对照组；分开做则每个试验都要自己的对照。若对照组的效应估计很贵（例如安慰剂对照、假手术对照），共享对照能显著减少总样本量。更重要的是，所有试验组都与**同一个**对照比较，治疗组之间的间接比较也更干净。

**更直接的比较。** 当受试者来自同一个池、入选标准与时间趋势相近时，各试验组在疗效、耐受性与不良事件上的差异可以直接比较，而不必跨试验间接比较。这对于「哪个剂量最好」「哪个亚组获益最大」这类问题尤其重要。

作者在 §21.1 举了 Follmann, Proschan & Geller (1994, p. 331) 的高血压预防试验：受试者被随机分配到对照组或三种干预之一——减重、限钠、压力管理——共四个治疗组；主要终点是舒张压相对基线的变化。这个例子的结构很典型：一个共同对照、三个机制不同的试验组、一个连续型主要终点。

### 21.1.2 Master protocol：umbrella 与 basket

近年来的大型肿瘤试验常采用**主方案**（master protocol）。作者区分了两种常见形态：

- **伞式试验**（umbrella trial）：若干试验性治疗与**同一个对照**比较。STAMPEDE 是著名例子：在前列腺癌中，五种治疗与标准治疗在同一个多阶段试验中比较（Sydes et al., 2009）。
- **篮式试验**（basket trial）：**单一疗法**用于多种疾病，这些疾病共享可能预测疗效的分子改变或风险因素。例子包括 Vemurafenib 用于携带 BRAF V600 突变的多种非黑色素瘤癌症（Hyman et al., 2015），以及 Neratinib 用于 HER2 突变的转移性宫颈癌的 SUMMIT 试验（Oaknin et al., 2020）。

伞式与篮式的区别不在「有没有多个组」，而在**分组维度**：伞式按治疗分，篮式按疾病/分子亚型分。两者都可以做成 MAMS，都可以在期中分析中剔除表现不佳的治疗或亚组，并调整后续随机化的比例。

> **作者观点**：这类设计的关键能力不是「组多」，而是**在试验进行中根据数据做选择**——剔除无效治疗、把受试者更多地分给有希望的治疗。第 27 章会讲自适应 MAMS；本章先讲较早的、设计完全预先固定的方法，它们是后来自适应方法的先驱。

### 21.1.3 代价与边界

MAMS 不是免费的。至少有三类代价：

1. **选择偏倚**：如果在期中分析中挑出「当前最好」的治疗，再用同一份数据检验它，检验统计量的分布已经条件在「被选中」这一事件上。第 21.4.2 节会量化这个偏倚。
2. **多重性**：$J$ 个治疗组意味着 $J$ 个（或更多）原假设。若不控制 FWER，至少一个假阳性的概率随 $J$ 上升。
3. **信息损失**：被剔除的治疗组不再积累证据；若剔除规则本身依赖噪声，可能把真正有效的治疗误删。设计时必须用运行特性（功效、期望样本量、错误剔除概率）来评估，而不能只看「省了多少样本」。

此外，MAMS 的方案、物流与统计监查都更复杂；监管沟通时需要预先写清选择规则、边界与推断方法。**设计完全固定的 MAMS**（本章）与**自适应 MAMS**（第 27 章）在这一点上的要求不同：前者要把所有细节写进方案，后者允许在期中修改，但需要额外的有效性理论。

### 21.1.4 记号

设试验有 $J\ge3$ 个治疗组，其中 $j=1,\ldots,J$ 可以是试验组，也可以把对照记为 $j=0$。本讲大部分公式假设**每组样本量相等**，且观测独立、正态、公共方差 $\sigma^2$。观测按「每个治疗组每阶段 $g$ 例」成组采集；到第 $k$ 次分析时，每组累积 $n_k=gk$ 例。记

$$
\bar X_{jk}=\text{治疗组 }j\text{ 在分析 }k\text{ 时的样本均值},
\qquad
s_k^2=\text{分析 }k\text{ 时的组内合并方差估计}.
$$

若各组样本量不等，把 $n_k$ 换成 $n_{jk}$，把 $\bar X_{\cdot k}$ 换成按样本量加权的总均值。第 21.2.2 节会给出这种推广。

| 符号 | 含义 | 本章取值 |
|---|---|---|
| $J$ | 治疗组数（含对照或仅试验组，视上下文） | $\ge3$ |
| $K$ | 分析次数 | $\ge2$ |
| $g$ | 每阶段每组新增例数 | 常数 |
| $n_k$ | 分析 $k$ 时每组累积例数 | $gk$ |
| $p$ | 被检验的线性假设个数 | $J-1$、$J$ 或 $J(J-1)/2$ 等 |
| $\alpha$ | 总体 Ⅰ 类错误率 / FWER | 通常 $0.025$ 或 $0.05$ |

> **教学补充**：本章的「组」既可以是治疗组，也可以是篮式试验中的疾病亚组。数学结构相同：把「组」理解为一个被同时监查的实验单元即可。但解释时要小心：治疗组的效应是因果效应，亚组的效应是条件效应；后者的选择偏倚还牵涉亚组间的异质性。

---

## 21.2 全局检验

### 21.2.1 J 个治疗组的比较

先看最简单的情形：$J\ge3$ 个治疗组，每组样本量相等，观测独立且服从 $N(\mu_j,\sigma^2)$。我们想检验

$$
H_0:\mu_1=\cdots=\mu_J.
$$

若只关心「是否存在任何差异」，一个自然的全局统计量是组间平方和。方差已知时，定义

$$
S_k=\frac{n_k}{\sigma^2}\sum_{j=1}^{J}\left(\bar X_{jk}-\bar X_{\cdot k}\right)^2,
\qquad k=1,\ldots,K,
\tag{21.1}
$$

其中

$$
\bar X_{\cdot k}=\frac{1}{J}\sum_{j=1}^{J}\bar X_{jk}
$$

是分析 $k$ 时的总均值。$S_k$ 是标准化的组间平方和：它把「各组均值离总均值有多远」按 $\sigma^2/n_k$ 标准化。

在 $H_0$ 下，$S_k\sim\chi^2_{J-1}$。在一般参数下，$S_k$ 服从自由度为 $p=J-1$ 的**非中心 χ² 分布**，非中心参数为

$$
\lambda_k=\frac{n_k}{\sigma^2}\sum_{j=1}^{J}(\mu_j-\bar\mu)^2,
\qquad
\bar\mu=\frac{1}{J}\sum_{j=1}^{J}\mu_j.
$$

这个非中心参数是「组间差异」的标准化度量：$\mu_j$ 越分散，$\lambda_k$ 越大。

> **推导要点**：把 $X_{jk}$ 写成 $\mu_j+\varepsilon_{jk}$，则 $\bar X_{jk}-\bar X_{\cdot k}=(\mu_j-\bar\mu)+(\bar\varepsilon_{jk}-\bar\varepsilon_{\cdot k})$。平方和展开后，交叉项因 $\sum_j(\mu_j-\bar\mu)=0$ 与 $\sum_j(\bar\varepsilon_{jk}-\bar\varepsilon_{\cdot k})=0$ 消失，剩下非中心部分 $\sum_j(\mu_j-\bar\mu)^2$ 与中心部分。中心部分乘 $n_k/\sigma^2$ 后是 $\chi^2_{J-1}$，非中心参数就是上式中的 $\lambda_k$。

### 21.2.2 成组序贯 χ² 检验

一个成组序贯 χ² 检验监查 $S_1,\ldots,S_K$，规则是：

- 首次出现 $S_k\ge c_k$ 时，停止并拒绝 $H_0$；
- 若到最终分析仍有 $S_K<c_K$，接受 $H_0$。

临界值 $c_1,\ldots,c_K$ 要选得使整体 Ⅰ 类错误为 $\alpha$。

难点在于：$S_1,\ldots,S_K$ **不具有**第 3 章的典范联合分布。典范分布要求每个 $Z_k$ 正态、均值 $\theta\sqrt{\mathcal I_k}$、相关系数 $\sqrt{\mathcal I_{k_1}/\mathcal I_{k_2}}$；而这里每个 $S_k$ 是 χ² 变量，不是正态变量。$K$ 个 χ² 变量之间的联合分布也不是多元 χ² 的简单形式。

作者指出，可以用 **Helmert 变换**（Stuart & Ord, 1994, Example 11.3）把 $S_k$ 写成 $J-1$ 个独立正态变量的二次型。Jennison & Turnbull (1991b) 由此证明：序列 $S_1,S_2,\ldots$ 是**马尔可夫**的；给定 $S_{k-1}$ 时，$S_k$ 是一个非中心 χ² 变量的倍数。这个联合分布「相当易于处理」，可以用来计算临界值。

> **教学补充：Helmert 表示**。取一个 $(J-1)\times J$ 的行正交矩阵 $A$，其行向量张成对比空间（即与全 1 向量正交的空间）。令
> $$
> U_k=\sqrt{\frac{n_k}{\sigma^2}}\,A\bar X_k,
> \qquad \bar X_k=(\bar X_{1k},\ldots,\bar X_{Jk})^T.
> $$
> 则 $S_k=\|U_k\|^2$。把第 $i$ 阶段的 $g$ 个观测写成块均值 $B_i$，有
> $$
> U_k=\frac{1}{\sqrt k}\sum_{i=1}^{k}\varepsilon_i,
> \qquad \varepsilon_i=\sqrt{\frac{g}{\sigma^2}}A(B_i-\mu)\ \overset{H_0}{\sim}\ N(0,I_{J-1}).
> $$
> 于是 $U_k$ 的增量独立，$S_k=\|U_k\|^2$ 的序列是 Markov 的；在 $H_0$ 下，给定 $S_{k-1}$，
> $$
> S_k\mid S_{k-1}\sim \frac{1}{k}\chi^2_{J-1}\left(\frac{k-1}{k}S_{k-1}\right).
> $$
> 这个递推把「$K$ 维联合分布」降成「一维状态 + 一维转移」，是 Jennison & Turnbull (1991b) 计算精确临界值的核心。原书没有展开这一步，只引用了 Helmert 变换与 Markov 性；这里补出来，是为了让读者能自己写递归。

对**Pocock 型**边界，取常数标称水平：

$$
c_k=C_P(p,K,\alpha),
\qquad k=1,\ldots,K,
\qquad p=J-1.
$$

对 **O'Brien–Fleming 型**边界，取

$$
c_k=\frac{K}{k}\,C_B(p,K,\alpha),
\qquad k=1,\ldots,K.
$$

常数 $C_P$ 与 $C_B$ 的完整表见 Jennison & Turnbull (1991b) 的表 2（$p=1,\ldots,5$，$K=1,\ldots,10,20,50$，$\alpha=0.01,0.05,0.10$）。原书表 21.1 是 $\alpha=0.05$ 的节选，转录如下。

**表 21.1　Pocock 型常数 $C_P(p,K,0.05)$**

| $J$ | $p=J-1$ | $K=1$ | 2 | 3 | 4 | 5 | 6 | 10 |
|---|---|---|---|---|---|---|---|---|
| 2 | 1 | 3.84 | 4.74 | 5.24 | 5.58 | 5.82 | 6.02 | 6.53 |
| 3 | 2 | 5.99 | 7.08 | 7.67 | 8.06 | 8.35 | 8.58 | 9.17 |
| 4 | 3 | 7.81 | 9.04 | 9.69 | 10.13 | 10.44 | 10.69 | 11.34 |
| 5 | 4 | 9.49 | 10.82 | 11.53 | 12.00 | 12.35 | 12.62 | 13.32 |
| 6 | 5 | 11.07 | 12.49 | 13.25 | 13.75 | 14.12 | 14.41 | 15.16 |

**表 21.1（续）　O'Brien–Fleming 型常数 $C_B(p,K,0.05)$**

| $J$ | $p=J-1$ | $K=1$ | 2 | 3 | 4 | 5 | 6 | 10 |
|---|---|---|---|---|---|---|---|---|
| 2 | 1 | 3.84 | 3.91 | 4.02 | 4.10 | 4.16 | 4.21 | 4.35 |
| 3 | 2 | 5.99 | 6.02 | 6.12 | 6.20 | 6.27 | 6.33 | 6.48 |
| 4 | 3 | 7.81 | 7.83 | 7.92 | 7.99 | 8.06 | 8.11 | 8.26 |
| 5 | 4 | 9.49 | 9.50 | 9.57 | 9.64 | 9.71 | 9.77 | 9.93 |
| 6 | 5 | 11.07 | 11.08 | 11.14 | 11.21 | 11.27 | 11.33 | 11.50 |

读表时注意：$K=1$ 时 $C_P=C_B=\chi^2_{p,1-\alpha}$（$\alpha=0.05$ 时为 3.84、5.99、7.81、9.49、11.07）。这是固定样本的 χ² 临界值。随着 $K$ 增大，Pocock 常数上升（因为要控制多次查看的整体错误），而 $C_B$ 上升得很慢；但 OBF 的实际边界 $c_k=(K/k)C_B$ 在早期很高、后期降到 $C_B$。

> **原书印刷问题**：表 21.1 的表头把 $\chi^2$ 印成 $\chi^{\tilde 2}$，脚注里还有 $\chi^2.$ 的多余句点。这是排版噪声，不影响数值。本讲按 $\chi^2$ 转写。

### 交互演示：图 21.1　全局 χ² 检验的成组序贯边界

```html
<div class="viz" data-viz>
  <div class="viz-head">
    <p class="viz-title">图 21.1　全局 χ² 检验的成组序贯边界</p>
    <p class="viz-sub">Pocock 型边界恒定，O'Brien–Fleming 型按 $K/k$ 下降；虚线是单次分析的 $\chi^2_{p,0.95}$。数据为原书表 21.1 的节选（$\alpha=0.05$）。</p>
  </div>
  <div class="viz-body">
    <div class="viz-controls">
      <div class="ctl">
        <label for="f211-j">治疗组数 $J$ <output id="f211-jo">4</output></label>
        <input type="range" id="f211-j" min="2" max="6" step="1" value="4">
      </div>
      <div class="ctl">
        <label for="f211-k">分析次数 $K$ <output id="f211-ko">5</output></label>
        <select id="f211-k">
          <option value="1">1</option>
          <option value="2">2</option>
          <option value="3">3</option>
          <option value="4">4</option>
          <option value="5" selected>5</option>
          <option value="6">6</option>
          <option value="10">10</option>
        </select>
      </div>
    </div>
    <div id="f211"></div>
    <div class="viz-readout prose" id="f211-readout"></div>
    <div class="viz-legend">
      <span class="item"><span class="swatch" style="background:var(--series-1)"></span>Pocock 型</span>
      <span class="item"><span class="swatch" style="background:var(--series-2)"></span>O'Brien–Fleming 型</span>
      <span class="item"><span class="swatch" style="background:var(--ink-3)"></span>单次分析 $\chi^2_{p,0.95}$</span>
    </div>
  </div>
</div>
<script>
(function () {
  function init() {
    var host = document.getElementById("f211");
    var jEl = document.getElementById("f211-j");
    var kEl = document.getElementById("f211-k");
    var ro = document.getElementById("f211-readout");
    if (!host || !jEl || !kEl || !window.Sequential) return;
    var S = window.Sequential;

    var KS = [1, 2, 3, 4, 5, 6, 10];
    var CP = {
      2: [3.84, 4.74, 5.24, 5.58, 5.82, 6.02, 6.53],
      3: [5.99, 7.08, 7.67, 8.06, 8.35, 8.58, 9.17],
      4: [7.81, 9.04, 9.69, 10.13, 10.44, 10.69, 11.34],
      5: [9.49, 10.82, 11.53, 12.00, 12.35, 12.62, 13.32],
      6: [11.07, 12.49, 13.25, 13.75, 14.12, 14.41, 15.16]
    };
    var CB = {
      2: [3.84, 3.91, 4.02, 4.10, 4.16, 4.21, 4.35],
      3: [5.99, 6.02, 6.12, 6.20, 6.27, 6.33, 6.48],
      4: [7.81, 7.83, 7.92, 7.99, 8.06, 8.11, 8.26],
      5: [9.49, 9.50, 9.57, 9.64, 9.71, 9.77, 9.93],
      6: [11.07, 11.08, 11.14, 11.21, 11.27, 11.33, 11.50]
    };
    var QCHI = { 1: 3.84, 2: 5.99, 3: 7.81, 4: 9.49, 5: 11.07 };

    function draw() {
      var J = +jEl.value, K = +kEl.value;
      var idx = KS.indexOf(K), p = J - 1;
      document.getElementById("f211-jo").textContent = J;
      document.getElementById("f211-ko").textContent = K;
      var cp = CP[J][idx], cb = CB[J][idx];
      var ks = [], poc = [], obf = [];
      for (var k = 1; k <= K; k++) {
        ks.push(k);
        poc.push([k, cp]);
        obf.push([k, (K / k) * cb]);
      }
      var ymax = Math.max(cp, (K / 1) * cb, QCHI[p]) * 1.10;
      var chart = new S.Chart(host, {
        height: 340,
        margin: { top: 24, right: 28, bottom: 48, left: 62 },
        xDomain: [0.8, K + 0.2], yDomain: [0, ymax],
        xTickValues: ks,
        yTickValues: S.niceTicks(0, ymax, 6),
        xLabel: "分析 k", yLabel: "临界值 c_k",
        xFormat: function (v) { return v.toFixed(0); },
        yFormat: function (v) { return v.toFixed(1); }
      });
      chart.setScales([0.8, K + 0.2], [0, ymax]).axes();
      chart.hline(QCHI[p], { color: "var(--ink-3)", dash: "4 4" });
      chart.line(poc, { color: "var(--series-1)", width: 2.4 });
      chart.line(obf, { color: "var(--series-2)", width: 2.4 });
      chart.dots(poc, { color: "var(--series-1)", r: 3.5 });
      chart.dots(obf, { color: "var(--series-2)", r: 3.5 });
      ro.innerHTML = "p = J−1 = " + p + "；C<sub>P</sub> = " + cp.toFixed(2) +
        "，C<sub>B</sub> = " + cb.toFixed(2) + "。Pocock：c<sub>1</sub> = c<sub>K</sub> = " +
        cp.toFixed(2) + "；OBF：c<sub>1</sub> = " + (K * cb).toFixed(2) +
        "，c<sub>K</sub> = " + cb.toFixed(2) + "；单次分析 χ²<sub>" + p +
        ",0.95</sub> = " + QCHI[p].toFixed(2) + "。";
    }
    [jEl, kEl].forEach(function (el) { el.addEventListener("input", draw); });
    draw();
  }
  (window.__viz = window.__viz || []).push(init);
})();
</script>
```

**读图提示**：固定 $J$，把 $K$ 从 1 拉到 10。Pocock 线整体上移，说明「多看几次」要付更高的恒定门槛；OBF 线在 $k=1$ 处冲得很高、在 $k=K$ 处降到 $C_B$，说明它把大部分错误预算留到后期。固定 $K$，把 $J$ 从 2 拉到 6：两条线都上移，因为组间平方和的自由度 $p=J-1$ 变大，同样名义水平对应的 χ² 临界值更高。

**复算校验**：本讲 R 脚本用 100 万次模拟检查了表 21.1 的四个入口。$J=4,K=5$、Pocock 常数 $10.44$ 的模拟 Ⅰ 类错误为 $0.0503$；OBF 边界 $(5/k)\times8.06$ 为 $0.0502$；$J=3,K=5$、Pocock $8.35$ 为 $0.0501$；OBF $(5/k)\times6.27$ 为 $0.0497$。四者都在蒙特卡洛误差范围内，说明表中的两位小数足够用。

### 21.2.3 成组序贯 F 检验

实际试验中 $\sigma^2$ 通常未知。把 (21.1) 中的 $\sigma^2$ 换成当前估计 $s_k^2$，得到 F 统计量

$$
F_k=\frac{n_k}{(J-1)s_k^2}\sum_{j=1}^{J}\left(\bar X_{jk}-\bar X_{\cdot k}\right)^2
=\frac{S_k/(J-1)}{s_k^2/\sigma^2},
\qquad k=1,\ldots,K.
\tag{21.3}
$$

在 $H_0$ 下，$S_k\sim\chi^2_{J-1}$，$s_k^2$ 基于 $J(n_k-1)$ 个自由度，且与 $S_k$ 独立，所以

$$
F_k\sim F_{J-1,\ J(n_k-1)}.
$$

注意分母自由度是 $J(n_k-1)$，不是 $n_k-1$：$s_k^2$ 是 $J$ 个治疗组各自的组内方差合并而成，每组 $n_k-1$ 个自由度。

成组序贯 F 检验的停止规则与 χ² 相同：首次 $F_k\ge c_k$ 拒绝 $H_0$；到最终分析仍 $F_K<c_K$ 则接受。精确临界值没有现成表，但 Jennison & Turnbull (1991b, Sec. 2.3) 给了递推公式。实际操作中更常用**显著性水平进路**（第 4 章）：用 F 分布的标准表找 $c_k$，使

$$
\Pr\{F_{J-1,\,J(n_k-1)}\ge c_k\}=\alpha_k',
\qquad k=1,\ldots,K,
\tag{21.4}
$$

其中 $\alpha_k'$ 是成组序贯 χ² 检验在分析 $k$ 的**标称显著性水平**。例如 Pocock 型 χ² 边界对应

$$
\alpha_k'=\Pr\{\chi^2_{J-1}\ge C_P(p,K,\alpha)\},
$$

OBF 型对应

$$
\alpha_k'=\Pr\{\chi^2_{J-1}\ge (K/k)C_B(p,K,\alpha)\}.
$$

这样构造的 F 检验在每个分析点的边际名义水平与 χ² 检验一致，但整体 Ⅰ 类错误只是近似受控，因为 F 序列的联合分布与 χ² 序列不同。只要样本量不太小、组数不太多，近似通常够用。

> **作者观点**：原书把 F 检验放在「显著性水平进路」下处理，而不是追求精确联合分布。这与第 4 章的一贯立场一致：**先保证每个分析点的边际水平，再用保守性/模拟评估整体水平**。在 MAMS 中，精确联合分布的计算成本高，近似进路更实用。

若组规模不等，把 (21.3) 中的 $n_k$ 与 $\bar X_{\cdot k}$ 换成按样本量加权的版本；若方差不等，Proschan, Follmann & Geller (1994) 建议在每个治疗组内使用各自的（不合并的）方差估计，并用模拟获得临界值。

### 21.2.4 趋势检验

如果各治疗组代表**单一定量因子的不同水平**——例如递增剂量——那么「哪个组最好」不是主要问题；主要问题是「是否存在单调趋势」。此时 omnibus χ² 会把「剂量越高越好」与「某个中间剂量最好」混在一起，功效不是最优。更合适的统计量是

$$
Z_k=\frac{\sum_{j=1}^{J}(d_j-\bar d)\bar X_{jk}}
{\sqrt{\left\{\sum_{j=1}^{J}(d_j-\bar d)^2\sigma^2/n_k\right\}}},
\qquad k=1,\ldots,K,
\tag{21.5}
$$

其中 $d_1\le\cdots\le d_J$ 是预先给定的分数（剂量水平，或简单的 $d_j=j$），$\bar d=\sum_j d_j/J$。

**为什么它服从典范分布？** 把分子写成

$$
\sum_{j=1}^{J}(d_j-\bar d)\bar X_{jk}
=\sum_{j=1}^{J}(d_j-\bar d)\left(\mu_j+\bar\varepsilon_{jk}\right).
$$

在参数 $\mu$ 下，

$$
E(Z_k)=\frac{\sum_j(d_j-\bar d)\mu_j}
{\sqrt{\left\{\sum_j(d_j-\bar d)^2\sigma^2/n_k\right\}}}
=\theta\sqrt{\mathcal I_k},
$$

其中

$$
\theta=\sum_{j=1}^{J}(d_j-\bar d)\mu_j,
\qquad
\mathcal I_k^{-1}=\frac{\sum_j(d_j-\bar d)^2\sigma^2}{n_k}.
$$

而 $\operatorname{Var}(Z_k)=1$，且对 $k_1<k_2$，

$$
\operatorname{Cov}(Z_{k_1},Z_{k_2})
=\sqrt{\frac{\mathcal I_{k_1}}{\mathcal I_{k_2}}}
=\sqrt{\frac{n_{k_1}}{n_{k_2}}}.
$$

所以 $Z_1,\ldots,Z_K$ 正好具有 (3.1) 的典范联合分布。第 4–11 章的所有方法——Pocock、OBF、错误消耗、重复置信区间、随机截断——都可以直接套用。方差未知时，把 $\sigma^2$ 换成 $s_k^2$，用成组序贯 t 检验。

**功效优势**：若真实均值构成单调序列（例如 $\mu_j=\mu_0+\delta d_j$），趋势检验把「单调」这一先验信息编码进统计量，因而比 omnibus χ² 更有力。若真实模式不是单调的（例如只有最高剂量有效、中间剂量无效），趋势检验可能反而不如 χ²。图 21.2 会用固定样本计算展示这个 trade-off。

同样的方法可以用于**任一单一线性组合**。例如析因设计中，若只关心某个因子的主效应，而其他因子是次要的，就可以把该主效应对应的对比作为 $d_j$，直接套用趋势检验。Lin & Liu (1992) 考虑了非参数版本的成组序贯趋势检验。


---

## 21.3 监查两两比较

### 21.3.1 三类问题

MAMS 中很少只关心一个全局统计量。更常见的是同时监查若干个比较。原书列出三类：

**(i) 全部两两比较。** 监查所有治疗均值之间的差，检验

$$
H_{ij}:\mu_i=\mu_j,\qquad i\ne j,
$$

共有

$$
p=\frac{J(J-1)}{2}
$$

个假设。若 $J$ 个组中包含对照，则 $p$ 按 $J$ 个组计算；若只有 $J$ 个试验组、另有一个对照，则总组数为 $J+1$，两两比较数为 $(J+1)J/2$。本讲按原书的记号，把参与比较的组数记为 $J$，读者按上下文判断是否含对照。

**(ii) 与对照的比较。** 每个试验组与同一个对照比较，检验

$$
H_j:\mu_j=\mu_0,\qquad j=1,\ldots,J,
$$

共有 $p=J$ 个假设。这里 $J$ 是试验组数，$\mu_0$ 是对照均值。高血压试验就是这种结构：三个干预组对一个对照。

**(iii) 析因或分数析因设计。** 关心各因子的主效应，可能还关心某些交互作用。每个主效应对应一个线性对比；若交互作用也要监查，就把相应假设加入族。$p$ 是待检验的线性假设总数。Linxian 研究（Blot et al., 1993）是一个例子：分数 $2^4$ 设计，四种维生素/矿物质组合，六年前瞻性干预，研究癌症预防效果。

### 21.3.2 Bonferroni 强控制

对上述任一情形，定义族错误率为「至少拒绝一个真假设」的概率。若对**所有**均值配置 $\mu_1,\ldots,\mu_J$，这个概率都不超过 $\alpha$，就说 FWER 被**强控制**。

最直接的强控制方法是 Bonferroni：对每个假设 $H_j$ 单独运行一个 Ⅰ 类错误为 $\alpha/p$ 的成组序贯检验；只要该检验在任一阶段拒绝 $H_j$，就在整体程序中拒绝它。由并集界，

$$
\Pr\left\{\text{拒绝某个真 }H_j\right\}
\le\sum_{j:H_j\text{ 真}}\Pr\{\text{拒绝 }H_j\}
\le p\cdot\frac{\alpha}{p}=\alpha.
$$

关键点是：求和只对**真**假设取，不对全部 $p$ 个取。若对全部取，得到的是全局原假设下的界；对真假设取，才是强控制。因为真假设个数至多 $p$，界仍然成立。

在情形 (i) 与 (ii) 中，每个 $H_j$ 的检验是两样本检验；在情形 (iii) 中，每个假设对应一个线性对比，按 §21.2.4 的趋势统计量方式监查。表 19.1 与表 19.2 给出了构造双侧 Pocock/OBF 检验所需的常数（$\alpha=0.05$）；$\alpha=0.01$ 的常数见 Follmann, Proschan & Geller (1994) 的表 1–2。

### 21.3.3 Example 1：两种 Bonferroni 边界

设 $J=4$ 个治疗组，$K=5$ 次分析，$\alpha=0.05$，用双侧 O'Brien–Fleming 边界，方差已知。

**若关心全部六项两两比较**，$p=6$，每个假设的水平是 $0.05/6=0.008333$。由表 19.2，

$$
C_B(5,0.05/6)=2.681,
$$

所以每个标准化两样本统计量的边界是

$$
c_k=2.681\sqrt{\frac{5}{k}},
\qquad k=1,\ldots,5.
$$

具体地，$c_1=5.995$、$c_2=4.238$、$c_3=3.461$、$c_4=2.998$、$c_5=2.681$。

**若其中一个是共同对照**，只关心三个试验组与对照的三个差，$p=3$，每个假设的水平是 $0.05/3=0.016667$。由表 19.2，

$$
C_B(5,0.05/3)=2.448,
$$

边界是

$$
c_k=2.448\sqrt{\frac{5}{k}},
\qquad k=1,\ldots,5,
$$

即 $c_1=5.474$、$c_2=3.870$、$c_3=3.160$、$c_4=2.737$、$c_5=2.448$。

比较两组边界：$p$ 从 6 降到 3，每个分析的临界值都降低了约 $8.5\%$。这是「少做比较」的直接收益。注意这里的 $p$ 是**假设个数**，不是治疗组数；同样是四个组，全部两两比较与只跟对照比较，所需的校正强度不同。

> **教学补充**：原书用表 19.2 的 $C_B$ 常数，而不是重新计算 MAMS 的精确联合分布。这是 Bonferroni 进路的便利之处：只要每个两样本检验的边际水平是 $\alpha/p$，整体 FWER 就受控，不管这些检验之间的相关性如何。代价是保守：若各比较高度正相关，Bonferroni 会损失功效。Follmann, Proschan & Geller (1994) 用 10 万次模拟比较了精确临界值与 Bonferroni 临界值，发现 $C_P$ 与 $C_B$ 只在第二位小数上不同；考虑到 Bonferroni 允许不平衡分配、允许不同比较用不同边界形状，作者认为「用 Bonferroni 常数而非精确值，损失甚微」。

方差未知时，用 §4.2 的显著性水平进路：把每个 $c_k$ 换算成相应 t 分布的百分位，尾概率为 $1-\Phi(c_k)$。例如 $c_k=2.681$ 对应单侧尾概率 $1-\Phi(2.681)=0.00367$；在自由度 $\nu$ 的 t 分布上取 $t_{\nu,1-0.00367}$。每个分析点分别换算，整体水平仍近似受控。

### 21.3.4 剔除治疗组之后，FWER 还受控吗

若某个两两比较的统计量在期中分析越过边界，判定某治疗组劣于比较对象，出于伦理或经济考虑，我们可能把该组从研究中剔除。**无论是否剔除，Bonferroni 程序的 FWER 都仍然受控**。原因很简单：Bonferroni 的并集界只用到每个检验的边际水平，不依赖试验是否继续、是否剔除组；剔除只是减少了未来的比较，不会增加已发生检验的错误率。

情形 (ii) 有一个微妙之处：若某试验组与对照的差以**正方向**越过边界，可能判定对照劣于该治疗。此时继续把受试者随机分配到对照组可能不合伦理，试验可能终止，其他治疗也就得不到确切评价。若试验选择保留对照继续，并用原定边界得出结论，FWER 仍在 $\alpha$ 水平受控；但「是否继续」本身是一个伦理与运营决策，不是统计决策。

### 21.3.5 LSD 与 Newman–Keuls：只弱控制

固定样本中，Fisher 的**最小显著差**（least significant difference, LSD）程序是：

1. 先做水平 $\alpha$ 的全局 χ² 或 F 检验，检验「所有均值相等」；
2. 只有当全局检验拒绝时，才对全部两两差做水平 $\alpha$ 的检验。

Newman–Keuls 类似，但全局检验基于极差统计量。Proschan, Follmann & Geller (1994) 把这些方法推广到成组序贯：

- LSD 版本：先用全局统计量 (21.1) 或 (21.3) 以水平 $\alpha$ 监查；只有当它越过边界时，才用各个水平 $\alpha$ 的成组序贯检验去考察两两差。
- Newman–Keuls 版本：每次分析，若最大与最小样本均值之差显著，就把最大与次小、次大与最小比较，用「少一个治疗组」的临界值；重复到没有显著比较为止，剔除劣组，继续下一次分析。

**这两种程序只弱控制 FWER**，当比较四个或更多治疗时尤其明显。弱控制的意思是：在全局原假设 $\mu_1=\cdots=\mu_J$ 下，至少一个真假设被拒绝的概率不超过 $\alpha$；但对其他均值配置，这个概率可能超过 $\alpha$。

原书给出一个简单的反例。设四个治疗组的均值为

$$
\mu_1=\mu_2\ll\mu_3=\mu_4.
$$

全局原假设「四个均值全相等」是假的，而且差异很大，所以全局检验几乎必然拒绝，LSD 的「门」几乎必然打开。门打开后，对两个真假设 $H_{12}:\mu_1=\mu_2$ 与 $H_{34}:\mu_3=\mu_4$ 分别做水平 $\alpha$ 的检验；每个都有约 $\alpha$ 的概率误拒绝，至少一个被误拒绝的概率约为

$$
2\alpha.
$$

这就是「只弱控制」的代价：全局检验只保证「全相等时」的错误率，不保证「部分相等时」的错误率。固定样本中，Hochberg & Tamhane (1987, p. 69) 通过降低每个分量比较的标称水平来强控制；原则上同样的修改可以搬到成组序贯版本。另一种做法是把第 20 章的闭合检验程序（CTP）直接用于成组序贯设计——这正是 §21.4 的主题。

> **易错点**：不要把「全局检验显著」当成「可以自由做所有两两比较」的许可证。全局检验控制的是「至少一个差异」的总错误率，不是「每个两两比较」的错误率。LSD 的门一开，后面的比较仍然要各自付费；若不降水平，FWER 就会超过 $\alpha$。

---

## 21.4 与对照比较的多组多阶段程序

本节集中讨论情形 (ii)：$J$ 个试验组与一个共同对照比较。这是 MAMS 最常见的结构，也是 Dunnett 检验与成组序贯结合得最成熟的部分。

### 21.4.1 单阶段 Dunnett 检验

设试验组 $j=1,\ldots,J$ 的均值为 $\mu_j$，对照均值为 $\mu_0$，公共方差 $\sigma^2$。记治疗效应

$$
\theta_j=\mu_j-\mu_0,\qquad j=1,\ldots,J.
$$

全局原假设是

$$
H_0:\theta_j\le0\ \text{对所有 }j=1,\ldots,J.
\tag{21.6}
$$

设对照有 $n_0$ 个观测，每个试验组有相同的样本量 $n$。标准化统计量为

$$
Z_j=\frac{\bar X_j-\bar X_0}{\sqrt{\sigma^2\left(\frac{1}{n_0}+\frac{1}{n}\right)}},
\qquad j=1,\ldots,J.
\tag{21.7}
$$

在 $H_0$ 下，$(Z_1,\ldots,Z_J)$ 是多元正态，边际 $N(0,1)$，任意两个的相关系数为

$$
\rho=\frac{n}{n_0+n}.
$$

**推导**：$\operatorname{Cov}(\bar X_j-\bar X_0,\bar X_k-\bar X_0)=\operatorname{Var}(\bar X_0)=\sigma^2/n_0$（$j\ne k$），而每个差的方差是 $\sigma^2(1/n_0+1/n)$，所以相关系数是 $\frac{\sigma^2/n_0}{\sigma^2(1/n_0+1/n)}=\frac{n}{n_0+n}$。

当 $n_0=n$ 时，$\rho=1/2$。当对照样本量更大时，$\rho$ 变小：对照估计越精确，各试验组与对照的差之间的相关性越低。Dunnett (1955) 证明，在总样本量固定时，按

$$
n_0:n_1:\cdots:n_J=\sqrt J:1:\cdots:1
$$

分配可达到最大功效；此时 $\rho=1/(1+\sqrt J)$。例如 $J=4$ 时 $\rho=1/3$，小于等样本量的 $1/2$。

Dunnett 检验的拒绝域是

$$
\max\{Z_1,\ldots,Z_J\}\ge C_D(J,\rho,\alpha).
$$

临界值 $C_D(J,\rho,\alpha)$ 的计算可利用**条件化**：给定 $\bar X_0$，各 $\bar X_j$ 独立，因而各 $Z_j$ 条件独立；于是

$$
\Pr\left\{\max_j Z_j\le c\ \middle|\ \bar X_0\right\}
=\prod_{j=1}^{J}\Phi\left(\frac{c-\theta_j/\sqrt{\sigma^2(1/n_0+1/n)}}{\sqrt{n_0/(n_0+n)}}\right),
$$

对 $\bar X_0$ 积分即得一个一维积分。实际计算时用标准化形式：

$$
\Pr\left\{\max_j Z_j\le c\right\}
=\int_{-\infty}^{\infty}\phi(x)\,
\Phi\left(\frac{c-\sqrt\rho\,x}{\sqrt{1-\rho}}\right)^{J}dx.
$$

$C_D$ 是使上式等于 $1-\alpha$ 的 $c$。表 21.2 给出 $n_0=n$（$\rho=1/2$）、单侧 $\alpha=0.025$ 的临界值。

**表 21.2　Dunnett 临界值 $C_D(J,0.5,0.025)$**

| $J$ | 1 | 2 | 3 | 4 | 5 | 6 |
|---|---|---|---|---|---|---|
| $C_D$ | 1.960 | 2.212 | 2.349 | 2.442 | 2.511 | 2.567 |

$J=1$ 时退化为单侧 $0.025$ 的 $z$ 临界值 $1.960$；随着 $J$ 增大，临界值上升，因为要在 $J$ 个比较中控制至少一个假阳性。注意上升幅度递减：从 $J=1$ 到 $2$ 增加 $0.252$，从 $J=5$ 到 $6$ 只增加 $0.056$。

> **教学补充**：$C_D(J,\rho,\alpha)$ 对 $\rho$ 单调递减。$\rho\to0$ 时各 $Z_j$ 近似独立，$C_D$ 趋近 Bonferroni 的 $z_{1-\alpha/J}$；$\rho\to1$ 时所有 $Z_j$ 完全相关，$\max_j Z_j=Z_1$，$C_D\to z_{1-\alpha}=1.96$。图 21.3 会把这个曲面画出来。

### 交互演示：图 21.2　全局检验、趋势检验与 Dunnett 的功效

```html
<script src="assets/ch21-data.js"></script>
<div class="viz" data-viz>
  <div class="viz-head">
    <p class="viz-title">图 21.2　固定样本下四种程序的功效</p>
    <p class="viz-sub">$J=4$ 个组（含对照）、每组 $n=20$、$\sigma$ 已知、双侧 $\alpha=0.05$。$n$ 校准到 omnibus $\chi^2$ 在「线性剂量、$\delta=1$」处功效约 $0.8$。曲线由 R 精确计算；教学构造。</p>
  </div>
  <div class="viz-body">
    <div class="viz-controls">
      <div class="ctl">
        <label for="f212-pattern">真实均值模式</label>
        <select id="f212-pattern">
          <option value="single">单臂有效：$(0,0,0,\delta)$</option>
          <option value="linear" selected>线性剂量：$(0,\delta/3,2\delta/3,\delta)$</option>
          <option value="three">三臂有效：$(0,\delta,\delta,\delta)$</option>
        </select>
      </div>
    </div>
    <div id="f212"></div>
    <div class="viz-readout prose" id="f212-readout"></div>
    <div class="viz-legend">
      <span class="item"><span class="swatch" style="background:var(--series-1)"></span>omnibus $\chi^2$</span>
      <span class="item"><span class="swatch" style="background:var(--series-2)"></span>趋势检验</span>
      <span class="item"><span class="swatch" style="background:var(--series-3)"></span>Dunnett</span>
      <span class="item"><span class="swatch" style="background:var(--series-4)"></span>Bonferroni</span>
    </div>
  </div>
</div>
<script>
(function () {
  function init() {
    var host = document.getElementById("f212");
    var sel = document.getElementById("f212-pattern");
    var ro = document.getElementById("f212-readout");
    if (!host || !sel || !window.Sequential || !window.CH21) return;
    var S = window.Sequential;

    function draw() {
      var key = sel.value;
      var D = window.CH21.power[key];
      var chart = new S.Chart(host, {
        height: 340,
        margin: { top: 24, right: 30, bottom: 48, left: 62 },
        xDomain: [0, 1.5], yDomain: [0, 1],
        xTickValues: [0, 0.25, 0.5, 0.75, 1, 1.25, 1.5],
        yTickValues: [0, 0.2, 0.4, 0.6, 0.8, 1],
        xLabel: "效应尺度 δ", yLabel: "功效",
        xFormat: function (v) { return v.toFixed(2); },
        yFormat: function (v) { return v.toFixed(1); }
      });
      chart.setScales([0, 1.5], [0, 1]).axes();
      chart.vline(1, { color: "var(--line-strong)", dash: "4 4" });
      var series = [
        ["global", "var(--series-1)"],
        ["trend", "var(--series-2)"],
        ["dunnett", "var(--series-3)"],
        ["bonf", "var(--series-4)"]
      ];
      series.forEach(function (s) {
        var pts = D.delta.map(function (d, i) { return [d, D[s[0]][i]]; });
        chart.line(pts, { color: s[1], width: 2.2 });
      });
      var i1 = D.delta.indexOf(1);
      series.forEach(function (s) {
        chart.dots([[1, D[s[0]][i1]]], { color: s[1], r: 4 });
      });
      var names = { single: "单臂有效", linear: "线性剂量", three: "三臂有效" };
      ro.innerHTML = names[key] + "，δ = 1 时：omnibus " +
        D.global[i1].toFixed(3) + "，趋势 " + D.trend[i1].toFixed(3) +
        "，Dunnett " + D.dunnett[i1].toFixed(3) + "，Bonferroni " +
        D.bonf[i1].toFixed(3) + "。每组 n = 20，总样本量 5 × 20 = 100。";
    }
    sel.addEventListener("change", draw);
    draw();
  }
  (window.__viz = window.__viz || []).push(init);
})();
</script>
```

**读图提示**：把模式切到「线性剂量」，趋势检验（橙）在 $\delta=1$ 处约 $0.915$，高于 omnibus χ² 的 $0.808$；这是把「单调」编码进统计量的收益。切到「三臂有效」，Dunnett（绿）约 $0.941$，高于 omnibus 的 $0.917$；因为差异集中在三个与对照的比较上，Dunnett 的 max 统计量更聚焦。切到「单臂有效」，omnibus 反而最高（$0.917$），Dunnett 只有 $0.784$——此时「一个臂远离其余」的模式被 χ² 的平方和放大，而 Dunnett 只与对照比较，信息少一些。

这张图是**教学构造**，不是原书图。参数选择如下：$J=4$、每组 $n=20$、$\sigma=1$、双侧 $\alpha=0.05$；$n$ 由 R 的 `uniroot` 校准，使 omnibus χ² 在线性模式、$\delta=1$ 处功效 $0.8$（实际 $0.808$，因为 $n$ 取整）。四种程序的临界值分别是：$\chi^2_{3,0.95}=7.815$、趋势 $z_{0.975}=1.96$、Dunnett $C_D(4,0.5,0.05)=2.442$（双侧）、Bonferroni $z_{1-0.05/8}=2.498$。

#### Dunnett 闭合检验与逐步下降

Dunnett 检验可以直接嵌入闭合检验程序。设要检验的假设族是

$$
H_j:\theta_j\le0,\qquad j=1,\ldots,J,
$$

FWER 为 $\alpha$。对任意子集 $I\subseteq\{1,\ldots,J\}$，交集假设是

$$
H_I=\bigcap_{j\in I}H_j.
$$

用 Dunnett 检验检验 $H_I$：若

$$
\max_{j\in I}Z_j\ge C_D(|I|,\rho,\alpha),
$$

则拒绝 $H_I$。整体程序按 CTP 规则：只有当所有包含 $j$ 的交集假设 $H_I$ 都被拒绝时，才拒绝单个 $H_j$。

**为什么只需至多 $J$ 个检验？** 因为 $C_D(J',\rho,\alpha)<C_D(J,\rho,\alpha)$ 对 $J'<J$ 成立——比较的组越少，临界值越低。于是可以把 $Z$ 从大到小排序：

$$
Z_{(1)}\le\cdots\le Z_{(J)},
$$

对应假设 $H_{(1)},\ldots,H_{(J)}$。从最大的开始：

1. 若 $Z_{(J)}<C_D(J,\rho,\alpha)$，最大的交集假设 $H_{\{1,\ldots,J\}}$ 不能拒绝，程序停止，什么也不拒绝。
2. 若 $Z_{(J)}\ge C_D(J,\rho,\alpha)$，则所有包含 $H_{(J)}$ 的交集假设都被拒绝（因为它们的临界值都不高于 $C_D(J)$），可以整体拒绝 $H_{(J)}$。
3. 剩下 $J'$ 个假设时，用 $C_D(J',\rho,\alpha)$ 重复上述比较；一旦某个 $Z_{(J')}$ 不达标，停止，后面的都不拒绝。

这就是 **Dunnett 逐步下降**（step-down）程序。它等价于 CTP，但只需至多 $J$ 个交集检验，而不是 $2^J-1$ 个。

**保守版本**：若在所有阶段都用同一个 $C_D(J,\rho,\alpha)$，而不是 $C_D(J',\rho,\alpha)$，程序仍然控制 FWER，但更保守。规则简化为：

$$
\text{拒绝所有满足 }Z_j\ge C_D(J,\rho,\alpha)\text{ 的 }H_j.
$$

这相当于「不做逐步下降，只用最严的阈值」。Example 2 会显示它损失了多少功效。

#### Example 2：逐步下降与保守程序

设 $J=4$，$n_0=n_1=\cdots=n_4$，观测到的 $Z$ 值为

$$
z_1=2.70,\quad z_2=2.35,\quad z_3=2.08,\quad z_4=-0.55.
$$

FWER $\alpha=0.025$，用 Dunnett CTP。

**逐步下降**：

- 最大 $z_1=2.70>C_D(4,0.5,0.025)=2.442$，拒绝 $H_1$。
- 第二高 $z_2=2.35>C_D(3,0.5,0.025)=2.349$，拒绝 $H_2$。注意只差 $0.001$，非常接近边界。
- 第三高 $z_3=2.08<C_D(2,0.5,0.025)=2.212$，停止；$H_3$ 不拒绝，因此 $H_4$ 也不拒绝。

结论：拒绝 $H_1,H_2$。

**保守程序**：只用 $C_D(4)=2.442$ 比较。$z_1=2.70$ 通过，$z_2=2.35$ 不通过。结论：只拒绝 $H_1$。$H_2$ 的损失正是「不逐步下降」的代价。

**交集 P 值**：对每个 $I$，Dunnett P 值定义为

$$
P_D(k,\rho,z)=\Pr\left\{\max_{j=1,\ldots,k}Z_j\ge z\right\},
\tag{21.8}
$$

其中 $k=|I|$，$z=\max_{j\in I}z_j$。表 21.3 给出全部 $2^4-1=15$ 个交集假设的 Dunnett 与 Simes P 值。

**表 21.3　Example 2 的交集 P 值**

| $H_I$ | Dunnett | Simes | $H_I$ | Dunnett | Simes |
|---|---|---|---|---|---|
| $H_1$ | 0.0035 | 0.0035 | $H_{23}$ | 0.0176 | 0.0188 |
| $H_2$ | 0.0094 | 0.0094 | $H_{24}$ | 0.0176 | 0.0188 |
| $H_3$ | 0.0188 | 0.0188 | $H_{34}$ | 0.0344 | 0.0375 |
| $H_4$ | 0.7088 | 0.7088 | $H_{123}$ | 0.0096 | 0.0104 |
| $H_{12}$ | 0.0066 | 0.0069 | $H_{124}$ | 0.0096 | 0.0104 |
| $H_{13}$ | 0.0066 | 0.0069 | $H_{134}$ | 0.0096 | 0.0104 |
| $H_{14}$ | 0.0066 | 0.0069 | $H_{234}$ | 0.0249 | 0.0281 |
|  |  |  | $H_{1234}$ | 0.0123 | 0.0139 |

**调整 P 值**：按第 20 章的定义，

$$
\tilde P_j=\max_{I:\,j\in I}P_D(|I|,\rho,\max_{i\in I}z_i).
$$

对 $H_1$，最大的是 $H_{1234}$ 的 $0.0123$；对 $H_2$，最大的是 $H_{234}$ 的 $0.0249$；对 $H_3$，最大的是 $H_{34}$ 的 $0.0344$；对 $H_4$，最大的是它自己的 $0.7088$。

**表 21.4　Example 2 的调整 P 值**

| 假设 | 未调整 $P_j$ | Dunnett $\tilde P_j$ | Simes $\tilde P_j$ |
|---|---|---|---|
| $H_1$ | 0.0035 | 0.0123 | 0.0139 |
| $H_2$ | 0.0094 | 0.0249 | 0.0281 |
| $H_3$ | 0.0188 | 0.0344 | 0.0375 |
| $H_4$ | 0.7088 | 0.7088 | 0.7088 |

在 $\alpha=0.025$ 下，Dunnett CTP 拒绝 $H_1,H_2$（$\tilde P_1=0.0123$、$\tilde P_2=0.0249$）；Simes CTP 只拒绝 $H_1$，因为 $\tilde P_2=0.0281>0.025$。这个例子说明：Simes 在正相关下有效，但不一定比 Dunnett 更有力；两者的相对优劣取决于数据与相关结构。Simes 的优点是所需假设更少（只需正相关或总正性），Dunnett 的优点是充分利用了「共同对照」的等相关结构。

> **原书印刷问题**：表 21.4 的标题写「Example 1」，但表体与正文用的是 Example 2 的数据（$z_1=2.70,\ldots$）。这是原书的标题错误，英文版与译本都如此。本讲按 Example 2 引用，并在问题记录中说明。

### 交互演示：图 21.3　Dunnett 临界值随 J 与 ρ 的变化

```html
<div class="viz" data-viz>
  <div class="viz-head">
    <p class="viz-title">图 21.3　Dunnett 临界值 $C_D(J,\rho,0.025)$</p>
    <p class="viz-sub">每条线对应一个相关系数 $\rho$；加粗线是当前选择的 $\rho$。临界值由一维积分与二分法计算，和表 21.2 的 $\rho=0.5$ 列一致。教学计算。</p>
  </div>
  <div class="viz-body">
    <div class="viz-controls">
      <div class="ctl">
        <label for="f213-j">治疗组数 $J$ <output id="f213-jo">4</output></label>
        <input type="range" id="f213-j" min="1" max="8" step="1" value="4">
      </div>
      <div class="ctl">
        <label for="f213-rho">相关系数 $\rho$ <output id="f213-ro">0.50</output></label>
        <input type="range" id="f213-rho" min="0" max="0.9" step="0.05" value="0.5">
      </div>
    </div>
    <div id="f213"></div>
    <div class="viz-readout prose" id="f213-readout"></div>
    <div class="viz-legend">
      <span class="item"><span class="swatch" style="background:var(--series-1)"></span>$\rho=0$</span>
      <span class="item"><span class="swatch" style="background:var(--series-2)"></span>$\rho=0.25$</span>
      <span class="item"><span class="swatch" style="background:var(--series-3)"></span>$\rho=0.50$</span>
      <span class="item"><span class="swatch" style="background:var(--series-4)"></span>$\rho=0.75$</span>
      <span class="item"><span class="swatch" style="background:var(--accent)"></span>当前 $\rho$</span>
    </div>
  </div>
</div>
<script>
(function () {
  function init() {
    var host = document.getElementById("f213");
    var jEl = document.getElementById("f213-j");
    var rEl = document.getElementById("f213-rho");
    var ro = document.getElementById("f213-readout");
    if (!host || !jEl || !rEl || !window.Sequential) return;
    var S = window.Sequential;
    var cache = {};

    function cdf(c, J, rho) {
      if (J === 1) return S.pnorm(c);
      var xs = S.grid(-8, 8, 201);
      var ys = xs.map(function (x) {
        return S.dnorm(x) * Math.pow(
          S.pnorm((c - Math.sqrt(rho) * x) / Math.sqrt(1 - rho)), J);
      });
      return S.simpson(ys, xs);
    }
    function crit(J, rho) {
      var key = J + "|" + rho.toFixed(2);
      if (cache[key] != null) return cache[key];
      var lo = 1.5, hi = 8;
      for (var i = 0; i < 70; i++) {
        var mid = (lo + hi) / 2;
        if (1 - cdf(mid, J, rho) > 0.025) lo = mid; else hi = mid;
      }
      cache[key] = (lo + hi) / 2;
      return cache[key];
    }

    function draw() {
      var J = +jEl.value, rho = +rEl.value;
      document.getElementById("f213-jo").textContent = J;
      document.getElementById("f213-ro").textContent = rho.toFixed(2);
      var chart = new S.Chart(host, {
        height: 340,
        margin: { top: 24, right: 30, bottom: 48, left: 62 },
        xDomain: [1, 8], yDomain: [1.9, 2.8],
        xTickValues: [1, 2, 3, 4, 5, 6, 7, 8],
        yTickValues: [1.9, 2.0, 2.2, 2.4, 2.6, 2.8],
        xLabel: "治疗组数 J", yLabel: "临界值 C_D",
        xFormat: function (v) { return v.toFixed(0); },
        yFormat: function (v) { return v.toFixed(2); }
      });
      chart.setScales([1, 8], [1.9, 2.8]).axes();
      var cols = ["var(--series-1)", "var(--series-2)", "var(--series-3)", "var(--series-4)"];
      [0, 0.25, 0.5, 0.75].forEach(function (r, k) {
        if (Math.abs(r - rho) < 1e-9) return;
        var pts = [];
        for (var j = 1; j <= 8; j++) pts.push([j, crit(j, r)]);
        chart.line(pts, { color: cols[k], width: 1.6, dash: "4 3" });
      });
      var sel = [];
      for (var j = 1; j <= 8; j++) sel.push([j, crit(j, rho)]);
      chart.line(sel, { color: "var(--accent)", width: 2.6 });
      chart.dots(sel, { color: "var(--accent)", r: 3.5 });
      var c = crit(J, rho);
      var c50 = crit(J, 0.5);
      ro.innerHTML = "J = " + J + "，ρ = " + rho.toFixed(2) +
        "：C<sub>D</sub> = " + c.toFixed(3) + "。同 J 下 ρ = 0.5 为 " +
        c50.toFixed(3) + "；ρ 越大，临界值越低（比较之间越相关，越不需要校正）。";
    }
    [jEl, rEl].forEach(function (el) { el.addEventListener("input", draw); });
    draw();
  }
  (window.__viz = window.__viz || []).push(init);
})();
</script>
```

**读图提示**：固定 $J=4$，把 $\rho$ 从 $0$ 拉到 $0.9$：当前曲线从约 $2.494$ 降到约 $2.236$。$\rho=0$ 时，各比较近似独立，Dunnett 接近 Bonferroni 的 $z_{1-0.025/4}=2.498$；$\rho\to1$ 时，所有比较完全相关，临界值趋向 $1.96$。固定 $\rho=0.5$，把 $J$ 从 1 拉到 8：临界值从 $1.960$ 升到约 $2.65$，但增幅递减。表 21.2 的 $J=1,\ldots,6$ 与图上的 $\rho=0.5$ 虚线完全一致。

### 交互演示：图 21.4　Dunnett 逐步下降与保守程序

```html
<div class="viz" data-viz>
  <div class="viz-head">
    <p class="viz-title">图 21.4　Dunnett 逐步下降 vs 保守程序</p>
    <p class="viz-sub">$J=4$、$\rho=0.5$、单侧 $\alpha=0.025$。横轴是按 $Z$ 从大到小排的名次；每级的短横线是该级的临界值 $C_D(m)$。拖动 $Z$ 值看拒绝集合如何变化。教学构造。</p>
  </div>
  <div class="viz-body">
    <div class="viz-controls">
      <div class="ctl"><label for="f214-z1">$Z_1$ <output id="f214-z1o">2.70</output></label><input type="range" id="f214-z1" min="-1" max="4" step="0.01" value="2.70"></div>
      <div class="ctl"><label for="f214-z2">$Z_2$ <output id="f214-z2o">2.35</output></label><input type="range" id="f214-z2" min="-1" max="4" step="0.01" value="2.35"></div>
      <div class="ctl"><label for="f214-z3">$Z_3$ <output id="f214-z3o">2.08</output></label><input type="range" id="f214-z3" min="-1" max="4" step="0.01" value="2.08"></div>
      <div class="ctl"><label for="f214-z4">$Z_4$ <output id="f214-z4o">-0.55</output></label><input type="range" id="f214-z4" min="-1" max="4" step="0.01" value="-0.55"></div>
    </div>
    <div id="f214"></div>
    <div class="viz-readout prose" id="f214-readout"></div>
    <div class="viz-legend">
      <span class="item"><span class="swatch" style="background:var(--series-3)"></span>拒绝</span>
      <span class="item"><span class="swatch" style="background:var(--ink-3)"></span>未拒绝</span>
      <span class="item"><span class="swatch" style="background:var(--series-2)"></span>该级临界值</span>
    </div>
  </div>
</div>
<script>
(function () {
  function init() {
    var host = document.getElementById("f214");
    var ids = ["f214-z1", "f214-z2", "f214-z3", "f214-z4"];
    var outs = ["f214-z1o", "f214-z2o", "f214-z3o", "f214-z4o"];
    var ro = document.getElementById("f214-readout");
    if (!host || !window.Sequential) return;
    var S = window.Sequential;
    var CD = [2.4418, 2.3490, 2.2121, 1.9600];

    function draw() {
      var z = ids.map(function (id, i) {
        var v = +document.getElementById(id).value;
        document.getElementById(outs[i]).textContent = v.toFixed(2);
        return v;
      });
      var order = z.map(function (v, i) { return { z: v, h: i + 1 }; })
                   .sort(function (a, b) { return b.z - a.z; });
      var step = [false, false, false, false];
      var alive = true;
      order.forEach(function (o, r) {
        if (alive && o.z >= CD[r]) { step[o.h - 1] = true; }
        else { alive = false; }
      });
      var cons = z.map(function (v) { return v >= CD[0]; });
      var ymax = Math.max(4.2, Math.max.apply(null, z) + 0.3);
      var chart = new S.Chart(host, {
        height: 340,
        margin: { top: 24, right: 30, bottom: 48, left: 62 },
        xDomain: [0.6, 4.4], yDomain: [-1.2, ymax],
        xTickValues: [1, 2, 3, 4],
        yTickValues: [-1, 0, 1, 2, 3, 4],
        xLabel: "按 Z 从大到小排名", yLabel: "Z 值",
        xFormat: function (v) {
          var o = order[v - 1];
          return o ? "H" + o.h : "";
        },
        yFormat: function (v) { return v.toFixed(0); }
      });
      chart.setScales([0.6, 4.4], [-1.2, ymax]).axes();
      order.forEach(function (o, r) {
        chart.line([[r + 0.65, CD[r]], [r + 1.35, CD[r]]],
                   { color: "var(--series-2)", width: 2.2 });
        chart.dots([[r + 1, o.z]], {
          color: step[o.h - 1] ? "var(--series-3)" : "var(--ink-3)", r: 5.5
        });
      });
      var sRej = z.map(function (v, i) { return step[i] ? "H" + (i + 1) : null; })
                  .filter(Boolean);
      var cRej = z.map(function (v, i) { return cons[i] ? "H" + (i + 1) : null; })
                  .filter(Boolean);
      var zs = order.map(function (o) { return "H" + o.h + "=" + o.z.toFixed(2); }).join("，");
      ro.innerHTML = "排序：" + zs + "。逐步下降拒绝：" +
        (sRej.length ? sRej.join("、") : "无") + "；保守程序拒绝：" +
        (cRej.length ? cRej.join("、") : "无") +
        "。阈值 C<sub>D</sub>(4) = " + CD[0].toFixed(3) + "，C<sub>D</sub>(3) = " + CD[1].toFixed(3) +
        "，C<sub>D</sub>(2) = " + CD[2].toFixed(3) + "，C<sub>D</sub>(1) = " + CD[3].toFixed(3) + "。";
    }
    ids.forEach(function (id) { document.getElementById(id).addEventListener("input", draw); });
    draw();
  }
  (window.__viz = window.__viz || []).push(init);
})();
</script>
```

**读图提示**：默认数据下，逐步下降拒绝 $H_1,H_2$；保守程序只拒绝 $H_1$。把 $Z_2$ 从 $2.35$ 拉到 $2.34$，逐步下降立即退化为只拒绝 $H_1$——因为 $2.34<C_D(3)=2.349$，程序在第二级停止，后面的 $H_3$ 无论多大都不再拒绝。这正是「逐步下降遇失败即停」的含义：它不允许跳过失败的假设去拒绝后面的假设。把 $Z_4$ 拉高到 4，若 $H_3$ 仍在第二级失败，$H_4$ 仍不被拒绝；只有 $H_1,H_2,H_3$ 依次通过，$H_4$ 才有机会。


### 21.4.2 带治疗选择的成组序贯 Dunnett

现在把单阶段 Dunnett 推广到 $K$ 次分析。设第 $k$ 次分析时，对照的累积样本量为 $n_{0k}$，试验组 $j$ 的累积样本量为 $n_{jk}$。标准化统计量是

$$
Z_{jk}=\frac{\bar X_{jk}-\bar X_{0k}}
{\sqrt{\sigma^2\left(\frac{1}{n_{0k}}+\frac{1}{n_{jk}}\right)}},
\qquad j=1,\ldots,J,
$$

相应的信息量水平为

$$
\mathcal I_{jk}=\left(\frac{\sigma^2}{n_{0k}}+\frac{\sigma^2}{n_{jk}}\right)^{-1},
\qquad j=1,\ldots,J.
$$

在典范联合分布的多元版本中，作者列出五条性质：

**(i)** $(Z_{11},\ldots,Z_{1K},\ldots,Z_{J1},\ldots,Z_{JK})$ 服从多元正态；

**(ii)** $\operatorname{E}(Z_{jk})=\theta_j\sqrt{\mathcal I_{jk}}$，$j=1,\ldots,J$，$k=1,\ldots,K$；

**(iii)** $\operatorname{Var}(Z_{jk})=1$；

**(iv)** 对同一试验组、$k_1<k_2$，
$$
\operatorname{Cov}(Z_{jk_1},Z_{jk_2})=\sqrt{\frac{\mathcal I_{jk_1}}{\mathcal I_{jk_2}}};
$$

**(v)** 对不同试验组、$k_1<k_2$，
$$
\operatorname{Cov}(Z_{j_1k_1},Z_{j_2k_2})
=\frac{\sigma^2\sqrt{\mathcal I_{j_1k_1}\mathcal I_{j_2k_2}}}{n_{0k_2}},
\qquad j_1\ne j_2.
$$

**为什么 (v) 长这样？** $Z_{j_1k_1}$ 与 $Z_{j_2k_2}$ 共享对照的早期观测。$\bar X_{0k_2}$ 包含前 $n_{0k_1}$ 个对照观测，所以分子协方差是 $\sigma^2/n_{0k_2}$；分母是两个标准差，标准化后正好剩下 $\sqrt{\mathcal I_{j_1k_1}\mathcal I_{j_2k_2}}$。这也是为什么不同试验组的序列在**给定对照均值路径**下条件独立：共同依赖只通过对照进入。

> **教学补充**：性质 (v) 是 §21.4.2 所有计算的关键。它说明：若把对照的均值路径固定，$J$ 个试验组的 $Z$ 序列彼此独立；于是 $J$ 维问题可以拆成 $J$ 个一维问题，再用数值积分或蒙特卡洛合并。Magirr, Jaki & Whitehead (2012) 正是利用这一点，把多组多阶段的运行特性计算降到可行。

#### Stallard–Todd 的「保留优胜者」

Stallard & Todd (2003) 提出一个简单的选择程序。预先给定边界 $(a_k,b_k)$，$k=1,\ldots,K$，并要求 $a_K=b_K$（最终分析没有「继续」区域）。

1. **第一次分析**：若最大的 $Z_{j1}$ 低于 $a_1$，试验因无效而终止，接受全局原假设 $H_0:\theta_1\le0,\ldots,\theta_J\le0$。
2. 否则，选择 $Z_{j1}$ 最大的治疗 $S$，后续只在新入组的受试者中随机分配 $S$ 与对照。
3. **第 $k=2,\ldots,K$ 次分析**：若 $Z_{Sk}\ge b_k$，停止并拒绝 $H_S:\theta_S\le0$；若 $Z_{Sk}\le a_k$，停止且不拒绝任何假设；否则继续。
4. 边界 $(a_k,b_k)$ 用错误消耗进路计算，并为「第一次分析中取最大值 $Z_{S1}$」的选择偏倚付费。

Stallard & Friede (2008) 证明这个程序在水平 $\alpha$ 控制 FWER；即使第一次分析时出于安全性考虑选了另一个治疗（不是最大值），性质仍成立。这个稳健性很重要：临床上的选择不必完全由统计量决定。

#### 选择偏倚有多大

若不考虑选择，直接对选中的治疗在最终分析做 $Z\ge1.96$ 的检验，Ⅰ 类错误会膨胀。图 21.5 用一个两次分析的简化模型量化这件事：

- $J=4$ 个试验组、一个共同对照，$\rho=0.5$；
- 第一次分析（信息分数 $t$）选出 $Z_{j1}$ 最大的治疗 $S$；
- 最终分析只检验 $S$，若 $Z_{S2}\ge b$ 则拒绝；
- 在全局原假设下，用 40 万次模拟计算 Ⅰ 类错误。

三条阈值线分别是：朴素 $1.96$、Dunnett 最终阈值 $C_D(4,0.5,0.025)=2.442$、选择校正阈值 $b^*(t)$。$b^*(t)$ 是「被选中治疗的最终 $Z$」的 $97.5\%$ 分位数，因而按构造使 Ⅰ 类错误恰为 $0.025$。

### 交互演示：图 21.5　选择偏倚与校正阈值

```html
<div class="viz" data-viz>
  <div class="viz-head">
    <p class="viz-title">图 21.5　选出优胜者后，最终检验的阈值要多高</p>
    <p class="viz-sub">$J=4$、$\rho=0.5$、两次分析；第一次分析按 $Z$ 选最大者，最终只检验它。$b^*(t)$ 是选择校正阈值（被选中者最终 $Z$ 的 $97.5\%$ 分位数）。40 万次模拟；教学构造。</p>
  </div>
  <div class="viz-body">
    <div class="viz-controls">
      <div class="ctl">
        <label for="f215-t">第一次分析的信息分数 $t$ <output id="f215-to">0.50</output></label>
        <input type="range" id="f215-t" min="0.1" max="1" step="0.05" value="0.5">
      </div>
    </div>
    <div id="f215"></div>
    <div class="viz-readout prose" id="f215-readout"></div>
    <div class="viz-legend">
      <span class="item"><span class="swatch" style="background:var(--ink-3)"></span>朴素 $1.96$</span>
      <span class="item"><span class="swatch" style="background:var(--series-2)"></span>Dunnett $2.442$</span>
      <span class="item"><span class="swatch" style="background:var(--accent)"></span>选择校正 $b^*(t)$</span>
    </div>
  </div>
</div>
<script>
(function () {
  function init() {
    var host = document.getElementById("f215");
    var tEl = document.getElementById("f215-t");
    var ro = document.getElementById("f215-readout");
    if (!host || !tEl || !window.Sequential || !window.CH21) return;
    var S = window.Sequential;
    var D = window.CH21.selection;

    function draw() {
      var t = +tEl.value;
      document.getElementById("f215-to").textContent = t.toFixed(2);
      var chart = new S.Chart(host, {
        height: 340,
        margin: { top: 24, right: 30, bottom: 48, left: 62 },
        xDomain: [0.05, 1.05], yDomain: [1.9, 2.55],
        xTickValues: [0.1, 0.2, 0.3, 0.4, 0.5, 0.6, 0.7, 0.8, 0.9, 1],
        yTickValues: [1.9, 2.0, 2.1, 2.2, 2.3, 2.4, 2.5],
        xLabel: "第一次分析的信息分数 t", yLabel: "最终检验阈值",
        xFormat: function (v) { return v.toFixed(1); },
        yFormat: function (v) { return v.toFixed(2); }
      });
      chart.setScales([0.05, 1.05], [1.9, 2.55]).axes();
      chart.line([[0.05, 1.96], [1.05, 1.96]], {
        color: "var(--ink-3)", width: 1.6, dash: "5 4"
      });
      chart.line([[0.05, 2.4418], [1.05, 2.4418]], {
        color: "var(--series-2)", width: 1.8, dash: "6 3"
      });
      var pts = D.t.map(function (tt, i) { return [tt, D.bstar[i]]; });
      chart.line(pts, { color: "var(--accent)", width: 2.6 });
      chart.dots(pts, { color: "var(--accent)", r: 3 });
      var i = 0, best = 1e9;
      D.t.forEach(function (tt, k) {
        var d = Math.abs(tt - t);
        if (d < best) { best = d; i = k; }
      });
      chart.dots([[D.t[i], D.bstar[i]]], { color: "var(--accent)", r: 6 });
      ro.innerHTML = "t = " + D.t[i].toFixed(2) +
        "：朴素 1.96 的 Ⅰ 类错误 " + D.naive[i].toFixed(4) +
        "；Dunnett 2.442 为 " + D.dunnett[i].toFixed(4) +
        "；选择校正 b<sup>*</sup> = " + D.bstar[i].toFixed(3) +
        "（此时 Ⅰ 类错误 0.025）。t 越大，选择与最终检验共享的信息越多，b<sup>*</sup> 越高。";
    }
    tEl.addEventListener("input", draw);
    draw();
  }
  (window.__viz = window.__viz || []).push(init);
})();
</script>
```

**读图提示**：$t=0.1$ 时，选择几乎不携带最终数据的信息，$b^*=2.164$，比 Dunnett 的 $2.442$ 低；朴素 $1.96$ 的 Ⅰ 类错误约 $0.0398$，已经超过 $0.025$。$t=0.5$ 时，$b^*=2.352$，朴素错误率 $0.0616$。$t=1$ 时，选择与检验用同一份数据，$b^*=2.440$，几乎等于 $C_D(4)=2.442$；朴素错误率 $0.0778$。三个点说明：

- 朴素 $1.96$ 在任何 $t$ 都不安全；
- 直接用最终 Dunnett 阈值 $2.442$ 在 $t$ 小时**过度保守**（Ⅰ 类错误只有 $0.012$），因为它为「在最终分析时四选一」付费，而实际选择发生在更早；
- 正确的阈值 $b^*(t)$ 随 $t$ 从 $2.16$ 升到 $2.44$，在两者之间。

> **教学补充**：这里的 $b^*(t)$ 是「只做一次最终检验」的简化选择校正，不是完整的 Stallard–Todd 多阶段程序。完整的 Stallard–Todd 还要在 $k=2,\ldots,K$ 各阶段分配错误，$a_k,b_k$ 由错误消耗函数给出；图 21.5 只展示选择偏倚这一核心机制。真实的 MAMS 设计不能只用这条曲线就宣称 FWER 受控。

#### Stallard–Friede：多个治疗继续

Stallard & Friede (2008) 把 Stallard–Todd 推广到「第一次分析后允许多于一个治疗继续」的情形。每次分析 $k$：

- 若 $Z_{jk}$ 偏低，治疗 $j$ 可因无效被剔除；
- 若 $Z_{jk}$ 偏高，可拒绝 $H_j$ 并停止该治疗（已证明有效）；
- 任何阶段留在试验中的治疗数目取决于迄今数据。

作者证明：若**每次分析后继续的治疗数目事先固定**，程序强控制 FWER；模拟研究显示，在更宽的淘汰/保留策略下，这一性质仍保持。注意「事先固定」的是数目，不是「哪些治疗」；具体哪些治疗继续可以数据依赖。

#### Magirr–Jaki–Whitehead：数据依赖的淘汰

Magirr, Jaki & Whitehead (2012) 进一步提出 Dunnett 的多阶段推广：每个治疗组 $j$ 只要 $Z_{jk}$ 落在上下边界 $(a_k,b_k)$ 内就继续；每次分析淘汰或保留多少组**完全由数据决定**，不需要事先指定。作者证明程序强控制 FWER，并给出功效与样本量计算。

计算的关键是性质 (v)：给定对照的均值路径，不同 $j$ 的序列 $Z_{j1},\ldots,Z_{jK}$ 条件独立。于是：

- $K\le2$ 或 $3$ 时，数值积分可行；
- 更大的问题用蒙特卡洛积分；
- Ghosh et al. (2017) 用准蒙特卡洛，计算时间对阶段数与比较组数都是线性的，特别适合 $K=4$ 或 $5$；
- Wason, Magirr, Law & Jaki (2016) 以 TAILoR（TelmisArtan and InsuLin Resistance in HIV）试验为例，给出功效计算与设计选项评估；该试验的设计与结局最终由 Pushpakom et al. (2020) 报道。

#### 最优设计与自适应扩展

Wason & Jaki (2012) 讨论 MAMS 的最优设计：在给定功效下，寻找使某些治疗效应向量下的期望样本量最小的设计。他们用模拟与随机搜索，推荐两类设计：

1. Whitehead & Stratton (1983) 的**三角停止边界**；
2. 具有 **$\delta$-minimax** 性质的设计（Wason, Mander & Thompson, 2012）：在所有可能的治疗效应向量上，使最大期望样本量最小。

这两类设计的最大样本量都偏高（第 5.7 节已指出三角检验的最大样本量问题）。因此，实际设计可能要在「降低期望样本量」与「控制最大样本量」之间折中。Wason et al. (2016) 指出，Wang & Tsiatis (1987) 与 Pampallona & Tsiatis (1994) 的幂函数族边界可以很好地近似优化设计；形状参数 $\Delta$ 较小的版本，能以更小的最大样本量达到相近效率。

作者进一步推荐 **$\rho$ 族错误消耗设计**：既高效，又能适应各治疗组不可预知的样本量；边界可用与 Magirr–Jaki–Whitehead 或 Ghosh et al. 类似的方法计算。

关于对照组的分配比例：Wason & Jaki (2012) 发现，把更高比例分给对照能适度降低总期望样本量，但最优比例没有 Dunnett 的 $\sqrt J:1:\cdots:1$ 那么极端。原因是在试验后期，与对照比较的治疗组变少，固定的高对照比例不再划算。

**局限与自适应**：上述设计的全部细节——样本量、停止边界、选择规则——都必须事先写进方案。Posch et al. (2005)、Bretz et al. (2009)、Wassmer (2011) 与 Magirr, Stallard & Jaki (2014) 描述了更灵活的**自适应 MAMS**：在期中分析时，根据已积累数据或外部信息修改设计特征，同时强控制 FWER。这类方法依赖第 22–25 章的自适应设计理论；第 27 章会回到 MAMS，第 26.6 节讨论带治疗选择的无缝 Ⅱ/Ⅲ 期试验的推断，第 27.6 节讨论更一般的 MAMS 推断。

> **作者观点**：本章的方法是「设计完全固定」的 MAMS——所有选择规则、边界、样本量预先设定。它的优点是逻辑简单、运行特性可精确计算、监管沟通直接；缺点是不够灵活。自适应 MAMS 用组合检验与条件错误函数换取灵活性，但需要额外的有效性证明。读者应把两者看成同一设计空间的两端，而不是「新旧替代」。

---

## 21.5 文献注记

- **生存终点**：Proschan, Follmann & Geller (1994) 把多组设计方法改造用于生存时间比较；技术细节见其附录 A.2。
- **完全序贯的混合方法**：Siegmund (1993) 与 Betensky (1996) 比较三个治疗：第一阶段序贯监查全局统计量检验三个均值相等；若接受则终止，否则剔除最差组，第二阶段对剩余两组做序贯检验。Betensky (1997c) 推广到生存终点。
- **子集选择**：Hughes (1993) 用两样本统计量把治疗组分成「劣势」与「优效」两个子集；期中剔除劣势组，终止时若优效集只有一个组则认定为最佳，否则宣告整个优效集。其思路属于排序与选择（ranking and selection）文献：在无差异域表述下，要求当最优治疗超过次优治疗指定幅度时，以预定高概率选中最优。Bechhofer, Santner & Goldsman (1995) 综述了这些程序。
- **自适应方向**：第 26–27 章会综述近年多组试验的自适应设计。

---

## 案例

### 案例 21.1　Example 1 的两种 Bonferroni 边界

某试验有四个治疗组（一个对照、三个试验组），$K=5$，$\alpha=0.05$，双侧 OBF，方差已知。

**全部两两比较**：若四个组都参与两两比较，$p=4\times3/2=6$。每个假设水平 $0.05/6=0.008333$，$C_B(5,0.05/6)=2.681$，边界

$$
c_k=2.681\sqrt{5/k}=(5.995,4.238,3.461,2.998,2.681).
$$

**只与对照比较**：$p=3$。每个假设水平 $0.05/3=0.016667$，$C_B(5,0.05/3)=2.448$，边界

$$
c_k=2.448\sqrt{5/k}=(5.474,3.870,3.160,2.737,2.448).
$$

**解读**：同样是四个组、同样的 $K$ 与 $\alpha$，只因为假设个数从 6 降到 3，每个分析的临界值下降了 $0.52$（$k=1$）到 $0.23$（$k=5$）。这不是因为「治疗组变少」，而是因为**比较次数变少**。设计时先问「到底要检验几个假设」，再选 $p$；不要把所有能算的比较都塞进族里，否则会无谓地损失功效。

> **教学补充**：表 19.2 的 $C_B$ 是按双侧 OBF 边界校准的；Example 1 的 $c_k$ 也是双侧。若改用单侧 $\alpha=0.025$，$C_B$ 的数值会不同（单侧 $0.025$ 等价于双侧 $0.05$ 的临界值，但边界形状与常数表要对齐）。本讲不混用两种口径；引用 $C_B$ 时始终注明是双侧 $0.05$。

### 案例 21.2　Example 2 的完整 CTP

数据 $z=(2.70,2.35,2.08,-0.55)$，$J=4$，$\rho=0.5$，$\alpha=0.025$。

**逐步下降**：

| 步骤 | 剩余 $m$ | 最大 $Z$ | 阈值 $C_D(m)$ | 判定 |
|---|---|---|---|---|
| 1 | 4 | 2.70 ($H_1$) | 2.442 | 拒绝 $H_1$ |
| 2 | 3 | 2.35 ($H_2$) | 2.349 | 拒绝 $H_2$ |
| 3 | 2 | 2.08 ($H_3$) | 2.212 | 停止 |
| 4 | — | −0.55 ($H_4$) | — | 不拒绝 |

**调整 P 值**：

- $\tilde P_1=\max\{P(H_1),P(H_{12}),\ldots,P(H_{1234})\}=0.0123$；
- $\tilde P_2=\max\{P(H_2),P(H_{12}),P(H_{23}),P(H_{24}),\ldots\}=0.0249$；
- $\tilde P_3=\max\{P(H_3),P(H_{13}),P(H_{23}),P(H_{34}),\ldots\}=0.0344$；
- $\tilde P_4=P(H_4)=0.7088$。

在 $\alpha=0.025$ 下，$\tilde P_1,\tilde P_2\le0.025$，$\tilde P_3,\tilde P_4>0.025$；与逐步下降一致。Simes 的 $\tilde P_2=0.0281>0.025$，所以 Simes 只拒绝 $H_1$。

**解读**：Dunnett 与 Simes 的差别不在「谁总是更好」，而在**利用了哪种结构**。Dunnett 利用「共同对照 → 等相关」这一具体结构，因而在 Example 2 中更有力；Simes 只利用正相关，假设更弱，但在某些数据/相关模式下可能反超。选择方法时，先问「相关结构是否已知、是否可信」，再问「哪种方法在当前结构下更有效」。

### 案例 21.3　选择偏倚的量化（教学构造）

沿用图 21.5 的两次分析模型：$J=4$、$\rho=0.5$、全局原假设。模拟 40 万次，得到：

| $t$ | 朴素 $1.96$ 的 Ⅰ 类错误 | Dunnett $2.442$ 的 Ⅰ 类错误 | 选择校正 $b^*(t)$ |
|---|---|---|---|
| 0.10 | 0.0398 | 0.0124 | 2.164 |
| 0.50 | 0.0616 | 0.0197 | 2.352 |
| 1.00 | 0.0778 | 0.0249 | 2.440 |

**解读**：

- 朴素检验在任何 $t$ 都膨胀；$t=0.5$ 时已到 $0.0616$，是标称值的 2.5 倍。
- Dunnett 阈值 $2.442$ 在 $t=1$ 时恰好控制 $0.025$；但在 $t=0.1$ 时只有 $0.0124$，过度保守。原因是它为「最终分析时四选一」付费，而选择实际发生在信息很少的早期。
- 选择校正阈值 $b^*(t)$ 从 $2.164$ 升到 $2.440$，正好填补两者之间的空隙。

这个案例说明：**「用 Dunnett 临界值」不等于「选择偏倚已经处理」**。Dunnett 控制的是「同时检验所有 $J$ 个假设」的 FWER；一旦你先用数据选出赢家、再只检验赢家，选择事件本身改变了零分布。必须用专门的选择校正程序（Stallard–Todd、Stallard–Friede、Magirr–Jaki–Whitehead，或第 27 章的自适应 MAMS）。

---

## 练习

<div class="exercise">
<div class="ex-num">练习 21.1　数清假设个数</div>
<p>某 MAMS 有 5 个试验组与 1 个共同对照。(a) 若关心全部两两比较，$p$ 是多少？(b) 若只关心每个试验组与对照的比较，$p$ 是多少？(c) 若把 5 个试验组按剂量排序、只检验线性趋势，$p$ 是多少？</p>
<details><summary>展开答案</summary>
<div><p>(a) 总组数 6，全部两两比较 $6\times5/2=15$。(b) 5 个试验组各与对照比，$p=5$。(c) 线性趋势是一个对比，$p=1$（若还检验其他对比，则按实际个数加）。注意 (a) 与 (b) 的差别不是「组数」而是「假设个数」；Bonferroni 的 $\alpha/p$ 随 $p$ 变化。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 21.2　Dunnett 的相关系数</div>
<p>(a) 设 $n_0=2n$，求 $\rho=n/(n_0+n)$。(b) 设 Dunnett 最优分配 $n_0=\sqrt J\,n$，求 $\rho$。(c) 对 $J=4$，比较 (a) 与 (b) 的 $\rho$，说明哪个设计更相关。</p>
<details><summary>展开答案</summary>
<div><p>(a) $\rho=n/(2n+n)=1/3$。(b) $\rho=n/(\sqrt J n+n)=1/(1+\sqrt J)$。(c) $J=4$ 时 (b) 也是 $1/(1+2)=1/3$，两者相同；这不是巧合，因为 $\sqrt4=2$。对 $J=9$，(b) 为 $1/4$，小于 $n_0=2n$ 的 $1/3$：对照样本相对更多，各比较之间的相关性更低。$\rho$ 越低，Dunnett 临界值越高（越接近 Bonferroni），但对照估计更精确、功效可能更高；设计要权衡。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 21.3　趋势统计量的典范分布</div>
<p>验证 (21.5) 的 $Z_k$ 满足 $\operatorname{Var}(Z_k)=1$ 与 $\operatorname{Cov}(Z_{k_1},Z_{k_2})=\sqrt{n_{k_1}/n_{k_2}}$（$k_1<k_2$）。</p>
<details><summary>展开答案</summary>
<div><p>分子是独立观测的线性组合，方差为 $\sum_j(d_j-\bar d)^2\sigma^2/n_k$，正好等于分母的平方，所以方差为 1。对 $k_1<k_2$，$\bar X_{jk_1}$ 与 $\bar X_{jk_2}$ 的协方差是 $\sigma^2/n_{k_2}$（因为前者是后者的前 $n_{k_1}$ 个观测的均值），于是分子协方差为 $\sum_j(d_j-\bar d)^2\sigma^2/n_{k_2}$。除以两个标准差，得到 $\sqrt{n_{k_1}/n_{k_2}}$。这正是典范分布的相关结构。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 21.4　手算一个 S_k</div>
<p>$J=3$、$n_k=40$、$\sigma^2=4$，观测到 $\bar X_{1k}=1.2$、$\bar X_{2k}=1.5$、$\bar X_{3k}=2.1$。计算 $S_k$，并与 $\chi^2_{2,0.95}=5.99$ 比较。</p>
<details><summary>展开答案</summary>
<div><p>总均值 $\bar X_{\cdot k}=(1.2+1.5+2.1)/3=1.6$。偏差为 $-0.4,-0.1,0.5$，平方和 $0.16+0.01+0.25=0.42$。$S_k=(40/4)\times0.42=4.2$。$4.2<5.99$，单次分析不拒绝。若真实均值为 $(1,1.5,2)$，非中心参数为 $(40/4)\times[(−0.5)^2+0+0.5^2]=10\times0.5=5$，功效可由此计算。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 21.5　为什么不能直接用典范分布</div>
<p>有人看到 $S_k\sim\chi^2_{J-1}$，就想把 $S_k$ 当作 $Z_k^2$ 套用第 3 章的典范联合分布。这样做错在哪里？</p>
<details><summary>展开答案</summary>
<div><p>典范分布要求每个分量是**正态**、且联合多元正态；$S_k$ 是二次型，不是正态。$S_k$ 的边际是 χ²，但 $S_1,\ldots,S_K$ 的联合分布不是多元 χ² 的简单形式，协方差结构也不等于 $\sqrt{\mathcal I_{k_1}/\mathcal I_{k_2}}$。正确做法是用 Helmert 变换把 $S_k$ 写成 $J-1$ 维正态向量 $U_k$ 的范数平方；$U_k$ 的增量独立，因而 $S_k$ 序列 Markov。这个 Markov 结构可以用来递推计算跳过边界的概率，但不能直接套正态的典范公式。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 21.6　F 检验的自由度</div>
<p>$J=4$、$n_k=30$、$\sigma^2$ 未知且用组内合并方差 $s_k^2$ 估计。写出 $F_k$ 在 $H_0$ 下的分布与两个自由度。</p>
<details><summary>展开答案</summary>
<div><p>$F_k\sim F_{J-1,\,J(n_k-1)}=F_{3,\,4\times29}=F_{3,116}$。分母自由度是 $4\times29=116$，不是 $30-1=29$：$s_k^2$ 把四个组各自的 $29$ 个自由度合并了。若每组样本量不等，分母自由度是 $\sum_j(n_{jk}-1)$。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 21.7　Example 1 的边界</div>
<p>用 $C_B(5,0.05/6)=2.681$ 与 $C_B(5,0.05/3)=2.448$，计算两种情形下 $k=1$ 与 $k=5$ 的边界，并解释差异。</p>
<details><summary>展开答案</summary>
<div><p>$p=6$：$c_1=2.681\sqrt5=5.995$，$c_5=2.681$。$p=3$：$c_1=2.448\sqrt5=5.474$，$c_5=2.448$。$p$ 越小，每个假设分到的 $\alpha/p$ 越大，$C_B$ 越小，所有边界按比例降低。差异在 $k=1$ 处约 $0.52$，在 $k=5$ 处约 $0.23$；绝对值随 $k$ 增大而缩小，因为 $\sqrt{5/k}$ 在后期趋于 1。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 21.8　改变一个 Z 值</div>
<p>在 Example 2 中把 $z_2$ 改成 $2.34$、$z_3$ 改成 $2.50$，其余不变。逐步下降拒绝哪些假设？保守程序拒绝哪些？</p>
<details><summary>展开答案</summary>
<div><p>排序：$2.70(H_1)$、$2.50(H_3)$、$2.34(H_2)$、$-0.55(H_4)$。逐步下降：$2.70>2.442$ 拒绝 $H_1$；$2.50>2.349$ 拒绝 $H_3$；$2.34>2.212$ 拒绝 $H_2$；$-0.55<1.96$ 停止。所以拒绝 $H_1,H_3,H_2$。保守程序只用 $2.442$：只有 $H_1$ 通过，$H_3$ 的 $2.50$ 也通过（$2.50>2.442$），$H_2$ 不通过；所以拒绝 $H_1,H_3$。这个例子说明保守程序并非「只拒绝最大的」；所有超过 $C_D(J)$ 的假设都会被拒绝，只是不逐步降低阈值。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 21.9　调整 P 值的定义</div>
<p>对 Example 2 的 $H_2$，列出所有包含它的交集假设，指出哪个给出了 $\tilde P_2=0.0249$，并解释为什么取最大值。</p>
<details><summary>展开答案</summary>
<div><p>包含 $H_2$ 的子集：$H_2,H_{12},H_{23},H_{24},H_{123},H_{124},H_{234},H_{1234}$。对应 Dunnett P 值：$0.0094,0.0066,0.0176,0.0176,0.0096,0.0096,0.0249,0.0123$。最大的是 $H_{234}$ 的 $0.0249$。CTP 要求**所有**包含 $H_2$ 的交集假设都被拒绝，等价于最大 P 值不超过 $\alpha$；所以调整 P 值取最大值，而不是最小值或平均值。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 21.10　Dunnett 与 Simes</div>
<p>在 Example 2 中，Dunnett CTP 拒绝 $H_2$，Simes CTP 不拒绝。是否说明 Dunnett 一定优于 Simes？请从假设与功效两个角度回答。</p>
<details><summary>展开答案</summary>
<div><p>不能。Dunnett 利用了「共同对照导致等相关」这一具体结构，因而在这个数据集中更有力；Simes 只要求正相关（或总正性），假设更弱、适用范围更广。若相关结构不是等相关，或 $Z_j$ 的联合分布偏离多元正态，Dunnett 的前提可能不成立，而 Simes 仍可用。选择方法要看：相关结构是否可信、样本量是否足够、是否需要控制 FWER、以及监管接受度。不能用一个数据集的胜负推出普遍优劣。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 21.11　弱控制的 2α 反例</div>
<p>四个治疗组的均值为 $\mu_1=\mu_2\ll\mu_3=\mu_4$。解释为什么 LSD 程序下「至少拒绝一个真假设」的概率约为 $2\alpha$，并指出全局检验在这里起了什么作用。</p>
<details><summary>展开答案</summary>
<div><p>全局检验「四个均值全相等」明显为假，所以几乎必然拒绝，LSD 的门几乎必然打开。门打开后，对两个真假设 $H_{12}:\mu_1=\mu_2$ 与 $H_{34}:\mu_3=\mu_4$ 分别做水平 $\alpha$ 的检验。每个检验误拒绝的概率约 $\alpha$；两个事件近似互斥（在 $\alpha$ 很小时），所以至少一个误拒绝的概率约 $2\alpha$。全局检验只保证「全相等时」的错误率，不能保证「部分相等时」；它把「门」打开后就不再为后面的比较付费。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 21.12　选择偏倚的方向</div>
<p>在图 21.5 的模型中，为什么 $b^*(t)$ 随 $t$ 增大？为什么它总在 $1.96$ 与 $2.442$ 之间？</p>
<details><summary>展开答案</summary>
<div><p>$t$ 越大，第一次分析与最终分析共享的信息越多，被选中的 $Z_{S1}$ 与最终 $Z_{S2}$ 的相关越强；选择「当前最大」越能预测最终也大，因此要维持 $0.025$ 的 Ⅰ 类错误，最终阈值必须越高。$t\to0$ 时选择与最终独立，$b^*\to1.96$；$t=1$ 时选择与检验用同一份数据，$b^*\to C_D(4)=2.442$（四选一的 Dunnett 阈值）。所以 $b^*$ 在两者之间单调上升。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 21.13　推导性质 (v)</div>
<p>从 $Z_{jk}$ 的定义出发，推导不同试验组、$k_1<k_2$ 的协方差 (v)。</p>
<details><summary>展开答案</summary>
<div><p>$\bar X_{j_1k_1}$ 与 $\bar X_{0k_2}$ 的协方差为 $\sigma^2/n_{0k_2}$（前者是后者前 $n_{0k_1}$ 个观测的均值）；$\bar X_{0k_1}$ 与 $\bar X_{0k_2}$ 的协方差也是 $\sigma^2/n_{0k_2}$；$\bar X_{j_2k_2}$ 与 $\bar X_{0k_1}$ 独立（不同组）。于是
$$
\operatorname{Cov}(\bar X_{j_1k_1}-\bar X_{0k_1},\bar X_{j_2k_2}-\bar X_{0k_2})
=\frac{\sigma^2}{n_{0k_2}}.
$$
除以两个标准差 $\sqrt{\sigma^2(1/n_{0k_1}+1/n_{j_1k_1})}$ 与 $\sqrt{\sigma^2(1/n_{0k_2}+1/n_{j_2k_2})}$，并用 $\mathcal I_{jk}$ 的定义，即得 (v)。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 21.14　MAMS 还是分开做（开放题）</div>
<p>某公司有 4 个候选药物，想各与标准治疗比较。方案 A：做 4 个独立的双组试验；方案 B：做一个 5 组（4 药 + 对照）MAMS，期中剔除无效药。列出至少四个影响选择的因素，并说明各自对 FWER、样本量、物流与推断的影响。</p>
<details><summary>展开答案</summary>
<div><p>要点：(1) **FWER**：方案 A 各试验独立，各自控制 $\alpha$，但跨试验不控制整体错误；方案 B 需要多重性校正，整体 FWER 可控但每个比较的功效受 $\alpha/p$ 影响。(2) **样本量**：方案 B 共享对照，通常总样本量更小；但若药物之间异质性大、需要分别估计，共享对照的收益下降。(3) **物流**：方案 B 一个方案、一个 DSMB、一套药物供应，固定成本低；但一个药物出安全性问题可能影响整个试验。(4) **选择与推断**：方案 B 可以在期中剔除无效药，节省资源；但剔除规则、选择偏倚、最终估计都要预先设计。方案 A 的每个试验独立，解释简单，但无法直接比较药物之间。没有普遍最优；要看问题、监管路径、药物数量与预期效应。</p></div>
</details>
</div>

## 英汉术语

| 中文 | English | 说明 |
|---|---|---|
| 多组多阶段试验 | multi-arm multi-stage (MAMS) trial | $\ge3$ 个治疗组、$\ge2$ 次分析 |
| 主方案 | master protocol | 同一方案下多个治疗/亚组的统一试验框架 |
| 伞式试验 | umbrella trial | 多个治疗对同一对照 |
| 篮式试验 | basket trial | 单一疗法用于多个共享分子特征的疾病 |
| 全局检验 | global test | 检验所有均值相等的 omnibus 检验 |
| 组间平方和 | between-arms sum of squares | $S_k$ 的分子 |
| Helmert 变换 | Helmert transformation | 把对比空间写成独立正态变量的正交变换 |
| 马尔可夫性 | Markov property | 给定 $S_{k-1}$，$S_k$ 的条件分布只依赖 $S_{k-1}$ |
| 显著性水平进路 | significance level approach | 用边际名义水平近似整体水平 |
| 趋势检验 | test for trend | 利用剂量/顺序分数的线性对比 |
| 两两比较 | pairwise comparison | 所有组对之间的比较 |
| 族错误率 | family-wise error rate (FWER) | 至少拒绝一个真假设的概率 |
| 强控制 | strong control | 对所有均值配置都控制 FWER |
| 弱控制 | weak control | 只在全局原假设下控制 FWER |
| 最小显著差 | least significant difference (LSD) | 先全局检验、再逐对比较的程序 |
| Dunnett 检验 | Dunnett test | 多个试验组对一个共同对照的 max-$Z$ 检验 |
| 等相关 | equicorrelation | 任意两个 $Z_j$ 的相关系数相同 |
| 逐步下降 | step-down | 从最大 $Z$ 开始，逐级降低阈值，遇失败即停 |
| 调整 P 值 | adjusted P-value | 使 CTP 刚好拒绝该假设的最小 FWER |
| Simes 检验 | Simes test | 基于排序 P 值的交集检验 |
| 保留优胜者 | keep-the-winner | 第一次分析选最大 $Z$ 的治疗继续 |
| 选择偏倚 | selection bias | 因数据依赖的选择导致的分布偏移 |
| 错误消耗 | error spending | 按信息分数分配 Ⅰ 类错误 |
| $\delta$-minimax | delta-minimax | 使最大期望样本量最小的设计准则 |
| 自适应 MAMS | adaptive MAMS | 期中可修改设计特征的 MAMS |

## 易错点

1. **把 MAMS 当成多个双组试验的简单拼接。** MAMS 的 FWER、选择偏倚、共享对照的推断都不同于独立试验；不能把各组的 $P$ 值直接拼在一起。
2. **以为全局 χ² 显著就能逐个做 $\alpha$ 检验。** 这正是 LSD 的弱控制陷阱；全局检验只控制「至少一个差异」，不控制每个比较。
3. **把 $S_k$ 当正态统计量套典范分布。** $S_k$ 是 χ²，序列是 Markov 但不是多元正态；要用 Helmert 表示或专门的递推。
4. **F 检验分母自由度写成 $n_k-1$。** 合并方差跨 $J$ 个组，自由度是 $J(n_k-1)$。
5. **趋势检验用于非单调模式。** 趋势检验把「单调」编码进去；若真实模式是「中间剂量最好」或「只有最高剂量有效」，它可能不如 omnibus χ²。
6. **把 $p$ 当成治疗组数。** $p$ 是假设个数：全部两两比较是 $J(J-1)/2$，与对照比较是 $J$，趋势检验是 1。
7. **以为剔除治疗组会破坏 FWER。** Bonferroni 的并集界不依赖是否剔除；剔除只减少未来比较。
8. **把 LSD/Newman–Keuls 当强控制。** 它们只在全局原假设下控制；部分真假设时可能到 $2\alpha$。
9. **忽略 Dunnett 的 $\rho$ 依赖 $n_0/n$。** 等样本量是 $\rho=0.5$；对照更大时 $\rho$ 更小；最优分配 $\sqrt J:1:\cdots:1$ 对应 $\rho=1/(1+\sqrt J)$。
10. **在逐步下降的每一级都用 $C_D(J)$。** 这不会破坏 FWER，但会过度保守；逐步下降应该用 $C_D(J')$，$J'$ 是当前剩余的假设数。
11. **以为逐步下降可以跳过失败的假设。** 一旦某一级不达标，程序停止，后面的假设无论 $Z$ 多大都不拒绝。
12. **把调整 P 值当未调整 P 值。** 调整 P 值是「所有包含该假设的交集检验 P 值的最大值」，通常大于未调整值。
13. **以为 Simes 总比 Dunnett 好（或反之）。** 两者利用的结构不同；Example 2 中 Dunnett 更强，但换一个数据集可能反过来。
14. **忽略选择偏倚。** 先选最大 $Z$、再只检验它，零分布已变；直接用 $1.96$ 会膨胀，直接用 $C_D(J)$ 可能过度保守。要用专门的选择校正。
15. **忘记 Stallard–Todd 的 $a_K=b_K$。** 最终分析必须做出拒绝/不拒绝的决定，不能留「继续」区域；否则程序不完整。
16. **以为自适应 MAMS 不需要预先设计。** 自适应允许期中修改，但修改规则、错误消耗、组合检验都必须在方案中预先规定；「边看边改」不等于「随便改」。

## 原书与译本问题记录

| 编号 | 位置 | 问题 | 本讲处理 |
|---|---|---|---|
| 81 | 译本 `chapter32.html` 页首（PDF 426–438） | 标「原书第 426–438 页」，这是 PDF 物理页；印刷页是 401–413 | 全讲引用印刷页，并说明偏移 +25 |
| 82 | 译本 §21.2.3（印刷页 404） | 中文写 $\alpha_{k1}'$，英文为 $\alpha_k'$，多一个下标 1 | 第 21.2.3 节用 $\alpha_k'$ |
| 83 | 译本 §21.4.1（印刷页 408） | 逐步下降开头写成 $H_{(J)}:\widehat{\operatorname{if}}Z_{(J)}<\widehat C_D$，把「if」误排进公式并加了帽 | 第 21.4.1 节改写为「若 $Z_{(J)}<C_D(J,\rho,\alpha)$」 |
| 84 | 译本 §21.4.1（印刷页 408） | 同一段出现 $\vec{(Z_{(J)})}\ge C_D$，箭头是排版噪声 | 第 21.4.1 节用 $Z_{(J)}\ge C_D$ |
| 85 | 译本 §21.4.2（印刷页 411） | 性质 (v) 的公式被排成纯文本「Cov(Zj1k1 , Zj2k2 ) = σ2√(Ij1k1 Ij2k2 )/n0k2」 | 第 21.4.2 节用 LaTeX 重排，并给出推导 |
| 86 | 译本 §21.4.2（印刷页 411） | Stallard–Todd 写成 $H_S:\theta_S\le0\ \mathrm{if}\ Z_{Sk}\ge b_k$，把「if」排进假设 | 第 21.4.2 节改写为「若 $Z_{Sk}\ge b_k$，拒绝 $H_S$」 |
| 87 | 译本 §21.4.2（印刷页 411） | 「另选 $\mathbf a$ 个不同的治疗」把英文冠词 a 当成变量 | 第 21.4.2 节写「另选一个不同的治疗」 |
| 88 | 译本 §21.3.3（印刷页 406） | 「若六种治疗中有一种是对照」；实际是四个治疗组（一个对照、三个试验组） | 第 21.3.3 节写「若其中一个是共同对照」 |
| 89 | 译本 §21.3（印刷页 407） | 在 Newman–Keuls 段落中间插入英文标题「21.4. Multi-stage Comparisons with a Control」，真正的 §21.4 在下一段 | 第 21.3 节按中文语境整理，不保留错位标题 |
| 90 | 原书表 21.4 标题（印刷页 410） | 标题写「Example 1」，但表体是 Example 2 的数据 | 第 21.4.3 节按 Example 2 引用，并在此说明 |
| 91 | 原书表 21.1 表头与脚注（印刷页 403） | $\chi^2$ 被排成 $\chi^{\tilde2}$，脚注有 $\chi^2.$ 的多余句点 | 第 21.2.2 节按 $\chi^2$ 转写，数值不变 |

## 复现记录

本讲所有数值由 `code/chapter-21.R` 在 R 4.6.0 + `mvtnorm` 下实际运行，耗时约 1 分 32 秒（92.1 秒）。输出保存在 `/tmp/ch21-r-output.txt`；数据写入 `data/ch21-dunnett-table.csv`、`data/ch21-power.csv`、`data/ch21-selection.csv` 与 `assets/ch21-data.js`。

**表 21.2 复算**：$C_D(1,\ldots,6;0.5,0.025)=1.9600,2.2121,2.3490,2.4418,2.5115,2.5670$，与书中六位一致（书中四舍五入到三位）。

**Example 1 复算**：$C_B(5,0.05)=2.0401$、$C_B(5,0.05/3)=2.4478$、$C_B(5,0.05/6)=2.6810$；书中用 $2.448$ 与 $2.681$，一致。

**表 21.1 模拟校验**（100 万次）：$J=4,K=5$ Pocock $10.44$ 为 $0.0503$；OBF $(5/k)8.06$ 为 $0.0502$；$J=3,K=5$ Pocock $8.35$ 为 $0.0501$；OBF $(5/k)6.27$ 为 $0.0497$。四者均在蒙特卡洛误差内。

**Example 2 复算**：阈值 $2.4418,2.3490,2.2121,1.9600$；表 21.3 的 15 个 Dunnett P 值与 Simes P 值全部复现（四舍五入到四位）；表 21.4 的调整 P 值 $0.0123,0.0249,0.0344,0.7088$ 一致。

**功效比较**：R 校准 $n=20$/组（`uniroot` 得 19.x，向上取整），$\delta=1$ 时：

| 模式 | omnibus χ² | 趋势 | Dunnett | Bonferroni |
|---|---|---|---|---|
| 单臂有效 | 0.917 | 0.851 | 0.784 | 0.764 |
| 线性剂量 | 0.808 | 0.915 | 0.805 | 0.787 |
| 三臂有效 | 0.917 | 0.851 | 0.941 | 0.931 |

**选择偏倚模拟**（40 万次）：$t=0.1/0.5/1$ 时，朴素 $1.96$ 的 Ⅰ 类错误 $0.0398/0.0616/0.0778$；Dunnett $2.442$ 为 $0.0124/0.0197/0.0249$；$b^*$ 为 $2.164/2.352/2.440$。

**未复现项**：原书表 21.1 的 $K=20,50$ 与 $\alpha=0.01,0.10$ 未逐项复算；本讲只复算 $\alpha=0.05$ 的节选并用模拟抽查四行。原书的 Follmann et al. 精确临界值表未重算；本讲只复算 Bonferroni 常数。图 21.5 的选择校正阈值是模拟分位数，不是 Stallard–Todd 的完整多阶段边界。

## 复习清单

- [ ] 我能用一句话定义 MAMS，并说出它与「多个双组试验」「经典成组序贯」的区别。
- [ ] 我能区分 umbrella 与 basket，并各举一个例子。
- [ ] 我能写出 $S_k$ 的公式、边际分布与非中心参数。
- [ ] 我能解释为什么 $S_1,\ldots,S_K$ 不是典范分布，以及 Helmert 变换的作用。
- [ ] 我能复述 $S_k\mid S_{k-1}$ 的递推关系（至少说出「非中心 χ² 的倍数」）。
- [ ] 我能从表 21.1 查出 $J=4,K=5$ 的 $C_P$ 与 $C_B$，并写出实际边界。
- [ ] 我能写出 F 统计量 (21.3) 与它的两个自由度。
- [ ] 我能用显著性水平进路把 χ² 临界值转换成 F/t 临界值。
- [ ] 我能写出趋势统计量 (21.5)，并验证它的典范相关结构。
- [ ] 我能解释趋势检验在什么模式下优于 omnibus χ²，在什么模式下更差。
- [ ] 我能列出三类两两比较，并算出各自的 $p$。
- [ ] 我能用并集界证明 Bonferroni 的强控制。
- [ ] 我能复现 Example 1 的 $2.681\sqrt{5/k}$ 与 $2.448\sqrt{5/k}$。
- [ ] 我能写出 Dunnett 模型、$\rho=n/(n_0+n)$ 与 $C_D$ 的一维积分。
- [ ] 我能解释为什么 $C_D$ 随 $J$ 增大、随 $\rho$ 减小。
- [ ] 我能把 Dunnett 嵌入 CTP，并写出逐步下降的算法。
- [ ] 我能解释为什么逐步下降只需至多 $J$ 个交集检验。
- [ ] 我能复现 Example 2 的拒绝集合与表 21.4 的调整 P 值。
- [ ] 我能比较 Dunnett 与 Simes 在 Example 2 中的结论，并说明各自假设。
- [ ] 我能用 $\mu_1=\mu_2\ll\mu_3=\mu_4$ 解释 LSD 的 $2\alpha$ 反例。
- [ ] 我能写出 GS Dunnett 的五条性质，特别是 (v) 的协方差。
- [ ] 我能解释 Stallard–Todd、Stallard–Friede、Magirr–Jaki–Whitehead 的区别。
- [ ] 我能说出选择偏倚的方向，以及为什么 $b^*(t)$ 在 $1.96$ 与 $2.442$ 之间。
- [ ] 我能说出 MAMS 最优设计的两个准则（三角、$\delta$-minimax）与 $\rho$ 族推荐。

> **下一讲**：[第 22 讲　从成组序贯设计到自适应设计：灵活的样本量重新评估](22-flexible-sample-size.html) —— 从 Cui–Hung–Wang 的例子出发，看不依赖事先样本量的组合检验如何工作。


