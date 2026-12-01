# 第 2 章　多重填补程序及其理据

## 学习目标

读完这一讲，你应该能够：

1. 用「抽取—分析—合并」三步描述 MI 的通用程序。
2. 写出鲁宾规则的 $\bar Q$、$\bar U$、$B$、$T$ 与自由度公式。
3. 解释 $T=\bar U+(1+1/K)B$ 中 $(1+1/K)$ 的来源。
4. 说明为什么单次填补会低估方差，而 proper MI 不会。
5. 从贝叶斯后验分解推出鲁宾规则的均值与方差表达式。
6. 解释 congeniality 的含义，并判断两个简单模型是否 congenial。
7. 说出 uncongenial 时鲁宾方差可能偏小、偏大或保守的条件。
8. 区分 proper imputation 与 congeniality：前者是抽样性质，后者是模型关系。
9. 用相对效率公式 $(1+\gamma/K)^{-1}$ 选择 $K$，并说明为什么 p 值与 FMI 需要更多次填补。
10. 解释 MCMC（Metropolis–Hastings、Gibbs）怎样把缺失数据当作参数来抽样。
11. 写出多元正态的条件分布公式，并说明它在填补中的作用。
12. 给定一个 MI 分析，判断它是否只是「跑了软件」，还是有可辩护的理据。

## 先修检查

- **贝叶斯公式与后验**：$f(\theta\mid Y)\propto f(Y\mid\theta)f(\theta)$。第 1 章只用了条件分布，这一讲开始用后验。
- **多元正态与条件分布**：知道分块矩阵、协方差、条件均值公式。附录 B 会复习。
- **抽样分布**：$\chi^2$、$t$、$F$、Wishart 的基本形状与自由度。
- **回归的矩阵形式**：$\hat\beta=(X^{\top}X)^{-1}X^{\top}Y$，$\operatorname{Var}(\hat\beta)=\sigma^2(X^{\top}X)^{-1}$。
- **R 的 `lm()` 与 `vcov()`**：本讲 R 复算用它们实现 proper MI。

缺先修时，先记住三件事：**后验预测分布**、**全方差公式**、**用 $t$ 分布代替正态**。这三件事撑起本章。

---

## 2.1 引言

第 1 章说明了缺失机制与完整记录分析的失效条件，但没有给出「怎样利用不完全记录」的方法。本章给出 MI 的通用程序与理据：

- **程序**：抽 $K$ 组缺失值 → 对每个完整数据集做实质分析 → 用鲁宾规则合并。
- **理据**：在 congenial 的填补模型与实质模型下，MI 是「全贝叶斯分析」的三步近似；鲁宾规则近似后验均值与方差。
- **频率学性质**：$K$ 很大时用正态，$K$ 有限时用 $t$，并给出自由度；$K$ 的选择由相对效率与目标决定。

本章用 $K$ 表示填补次数；其他讲次有时用 $M$，两者是同一个量。

## 2.2 MI 的直观流程

设两个连续变量 $(Y_1,Y_2)$，想估计 $Y_1$ 对 $Y_2$ 的回归，但 $Y_2$ 在给定 $Y_1$ 下为 MAR。由第 1 章：

- 完整记录对 $Y_1\sim Y_2$ 的回归**有偏**，因为缺失机制包含响应 $Y_1$；
- 完整记录对 $Y_2\sim Y_1$ 的回归**有效**，因为给定 $Y_1$ 后 $Y_2$ 的缺失为 MAR，且 $Y_1$ 是协变量。

于是可以：

1. 用完整记录拟合 $Y_2\sim Y_1$，得到 $\hat\alpha_0,\hat\alpha_1,\hat\sigma_{2\mid1}^2$；
2. 用这个模型填补 $Y_2$ 的缺失值，得到一个「完整」数据集；
3. 对完整数据集拟合实质模型 $Y_1\sim Y_2$。

**问题**：第 3 步把填补值当成真实观测，忽略了「填补值本身是估计出来的」这一不确定性；而且只抽一次，无法反映缺失值在给定观测下的分布。结果通常是**方差被低估、置信区间过窄**。

正确做法是抽 $K$ 次，并且每次都要**先抽参数、再抽缺失值**，使每组填补都是后验预测分布的一次抽样。这样 $K$ 组结果之间的差异就携带了「缺失值不确定性」的信息。

### 2.2.1 通用程序

给定数据矩阵 $Y$，记观测部分为 $Y_O$、缺失部分为 $Y_M$。MI 的三步是：

1. **填补**：对 $k=1,\ldots,K$，从后验预测分布 $f(Y_M\mid Y_O)$ 抽取 $Y_M^{(k)}$，得到 $K$ 个完整数据集。
2. **分析**：对第 $k$ 个完整数据集拟合实质模型，得到 $\hat\beta_k$ 与方差估计 $\hat V_k$。
3. **合并**：用鲁宾规则把 $K$ 组结果合成一个推断。

第 1 步是「填补模型」的事，第 2 步是「实质模型」的事，第 3 步是「鲁宾规则」的事。三者可以分开实现，这是 MI 最重要的工程优势。

## 2.3 鲁宾规则

设关心的标量参数为 $\beta$，第 $k$ 个完整数据集给出 $\hat\beta_k$ 与方差估计 $\hat\sigma_k^2$。定义

$$
\bar Q=\frac1K\sum_{k=1}^{K}\hat\beta_k,
\qquad
\bar U=\frac1K\sum_{k=1}^{K}\hat\sigma_k^2,
\qquad
B=\frac1{K-1}\sum_{k=1}^{K}(\hat\beta_k-\bar Q)^2.
$$

$\bar U$ 是**组内方差**（within-imputation variance），$B$ 是**组间方差**（between-imputation variance）。总方差为

$$
T=\bar U+\left(1+\frac1K\right)B.
$$

- $\bar U$ 反映「如果数据完整，参数估计本身有多准」；
- $B$ 反映「不同填补数据集之间，估计有多大差异」；
- $(1+1/K)B$ 中的 $1/K$ 是因为 $\bar Q$ 只用了 $K$ 次抽样，$\bar Q$ 本身还有抽样误差；$K\to\infty$ 时这一项趋于 $B$。

**信息缺失比例（FMI）**：

$$
\widehat{\text{FMI}}=\frac{(1+1/K)B}{T}.
$$

**自由度**（Rubin, 1987）：

$$
\nu=\frac{K-1}{\widehat{\text{FMI}}^2}.
$$

检验 $\beta=\beta^0$ 时，用

$$
t=\frac{\bar Q-\beta^0}{\sqrt T}\ \sim\ t_\nu,
$$

置信区间为 $\bar Q\pm t_{\nu,1-\alpha/2}\sqrt T$。

> **注意**：鲁宾规则应 applied 在**近似正态**的尺度上。logistic 回归用 log-odds 尺度，生存分析用 log hazard 尺度，优势比与风险比要先取对数再合并。

### 2.3.1 为什么不是「补一个最好的值」

单次填补（single imputation）把缺失值补成一个数，然后当作观测值分析。它的点估计可能接近无偏，但方差只反映了「补完之后的数据」，没有反映「补的值本身不确定」。区间会过窄，p 值会过小。

MI 的关键不是「补得更准」，而是**把缺失值的不确定性带进最终推断**。Rubin（1996）的原话是：以「能否重建各个缺失值」来评判填补程序，并不能选出产生有效推断的程序。MI 的目标是有效推断，不是预测缺失值。

## 2.4 贝叶斯理据

假设 MAR，且 $K$ 个完整数据集来自贝叶斯预测分布 $f(Y_M\mid Y_O)$。把缺失数据 $Y_M$ 看成「额外的参数」，后验为

$$
f(\beta,Y_M\mid Y_O)\propto f(Y_O\mid \beta,Y_M)f(Y_M\mid \beta)f(\beta).
$$

对 $Y_M$ 积分得到边际后验 $f(\beta\mid Y_O)$。由全期望与全方差公式：

$$
E(\beta\mid Y_O)=E\big[E(\beta\mid Y_M,Y_O)\mid Y_O\big],
$$

$$
\operatorname{Var}(\beta\mid Y_O)
=E\big[\operatorname{Var}(\beta\mid Y_M,Y_O)\mid Y_O\big]
+\operatorname{Var}\big[E(\beta\mid Y_M,Y_O)\mid Y_O\big].
$$

第一项是「给定完整数据时的后验方差」的平均，对应 $\bar U$；第二项是「完整数据后验均值在不同 $Y_M$ 之间的变异」，对应 $(1+1/K)B$。这就是鲁宾规则的概率论骨架。

实际计算时，用第 $k$ 个填补数据集的 MLE $\hat\beta_k$ 与方差 $\hat V_k$ 近似 $E(\beta\mid Y_{M,k},Y_O)$ 与 $\operatorname{Var}(\beta\mid Y_{M,k},Y_O)$。这一步依赖两个近似：

1. 完整数据后验近似多元正态（Bernstein–von Mises）；
2. 后验均值与方差可由 MLE 与信息矩阵近似。

只有实质模型是似然/得分方程时，第 2 个近似才有标准依据；否则要小心尺度与估计方法。

### 2.4.1 Congeniality

Meng（1994）定义：若存在一个贝叶斯模型，使得

1. 给定完整数据时，$\beta$ 的后验均值与方差恰好等于实质模型给出的点估计与方差；
2. 缺失数据的预测分布 $f(Y_M\mid Y_O)$ 与填补模型一致，

则称填补模型与实质模型** congenial（相容）**。

最典型的情形：填补模型与实质模型相同，且都用最大似然拟合。此时 MI 近似全贝叶斯分析，鲁宾规则的频率学性质有理论保证。

但「相同」并不总是必要：若实质模型是 $Y$ 的边际均值，填补模型是 $Y\mid X$ 的正态回归，两者可以嵌入同一个二元正态模型，因此仍 congenial。**关键不是模型字面相同，而是能否嵌入一个共同的联合模型。**

### 2.4.2 Uncongenial 的情形

实际中填补模型与实质模型常常不相容：

- 实质模型用 GEE 而不是似然；
- 填补模型包含交互，实质模型不含；
- 实质模型是 logistic 回归，填补模型也是 logistic 但协变量不同；logistic 模型不可折叠（non-collapsible），两个模型不能同时正确。

Meng（1994）与 Xie 和 Meng（2017）给出：鲁宾方差在 uncongenial 下可能偏小、偏大或保守，取决于「填补模型是否包含实质模型没有的 secret information」以及两个模型是否嵌套。

Hughes 等（2016）的模拟（60% 缺失、$n=1000$）给出一些直觉：

- 填补模型比实质模型**更一般**（实质模型嵌套在填补模型中）：覆盖率偏保守（99%、98%）；
- 异方差被忽略：覆盖率 92%（偏小）；
- 严重非正态：覆盖率 86%（明显偏小）；
- 中等非正态：接近 95%。

实践结论：

1. **填补模型宁可过拟合，不要欠拟合。** 漏掉关键变量会导致点估计不一致；多放一些预测变量通常只损失少量效率。
2. **填补模型应尊重实质模型的结构**：交互、非线性、生存、多水平都要在填补模型中体现（第 6、7、9 章）。
3. **Rubin 规则的保守性通常可以接受**；真正危险的是点估计偏倚，而不是区间略宽。

## 2.5 频率学推断

### 2.5.1 $K$ 很大

若 $K$ 很大，$\bar U$ 与 $B$ 都很精确，$T\approx \bar U+B$，且

$$
\frac{\bar Q-\beta}{\sqrt T}\sim N(0,1).
$$

### 2.5.2 $K$ 有限

$K$ 有限时，$\bar Q$ 本身有抽样误差，方差要加 $B/K$，得到 $T=\bar U+(1+1/K)B$。由于方差参数是估计的，参考分布不再是正态，而是近似 $t_\nu$：

$$
\frac{\bar Q-\beta}{\sqrt T}\sim t_\nu,\qquad
\nu=\frac{K-1}{\widehat{\text{FMI}}^2}.
$$

FMI 越小、$K$ 越大，$\nu$ 越大，$t$ 越接近正态。若希望 $\nu\approx 50$，可以按此式增加 $K$。

小样本时（完整数据下统计量本身是 $t$ 而不是正态），Barnard 与 Rubin（1999）给出修正自由度；软件通常默认实现。

### 2.5.3 向量参数

对向量 $\beta$，Li 等（1991）用

$$
F=\frac{\bar\beta^{\top}T^{-1}\bar\beta}{p(1+r)},\qquad
r=\frac{(1+1/K)B}{\bar U}
$$

的近似 $F_{p,\nu'}$ 分布，其中 $\nu'$ 由 $r$、$K$、$p$ 计算。标量情形退化为上面的 $t$。这些结果假设所有分量的 FMI 相同；实际中不完全成立，但模拟显示性能尚可，略保守。

### 2.5.4 合并似然比检验

Meng 与 Rubin（1992）把鲁宾规则推广到似然比统计量：对每个完整数据集计算受约束与不受约束的 MLE，得到 $D_k$，再合并为 $D_{MI}$，参考 $F_{q,\nu_*}$。实际应用较少；多数软件只合并 Wald 统计量。

## 2.6 填补次数 $K$ 的选择

基于 $K$ 次填补的估计，相对无穷次填补的效率为

$$
\text{RE}_K=\left(1+\frac{\gamma}{K}\right)^{-1},
$$

其中 $\gamma$ 是信息缺失比例。$\gamma=0.5$、$K=10$ 时 RE 约 95%；$\gamma=0.9$、$K=20$ 时约 95.7%。

但这只是**点估计**的效率。若关心：

- **p 值**：需要更多次填补；书中经验是误差小于 0.005 至少 $K=100$；
- **FMI**：本身比 $\beta$ 的估计噪声大得多；
- **区间覆盖率**：$K=20$–$50$ 通常足够，但仍取决于 FMI。

实践建议：$K$ 至少 20；若 FMI 大、或要报告 p 值与 FMI，取 50–100；计算便宜时宁可多不可少。

## 2.7 几个简单例子

这些例子简单到「不需要 MI」，但能精确看出鲁宾规则在做什么。

### 2.7.1 均值，$\sigma^2$ 已知（填补者与分析者都知道）

设 $Y_i\sim N(\mu,\sigma^2)$，缺失 $n_M$ 个，观测 $n_O$ 个。若 $\sigma^2$ 已知，后验 $\mu\mid Y_O\sim N(\bar Y_O,\sigma^2/n_O)$。第 $k$ 次填补：

$$
Y_{i,k}^{*}=\bar Y_O+s_k+e_{ik},\qquad
s_k\sim N(0,\sigma^2/n_O),\quad e_{ik}\sim N(0,\sigma^2).
$$

$s_k$ 对同一次填补的所有缺失值相同，$e_{ik}$ 各自独立。$\bar U=\sigma^2/n$，$B$ 的期望为 $\sigma^2/n_O-\sigma^2/n$，于是

$$
E[T]=\frac{\sigma^2}{n}+\left(1+\frac1K\right)\left(\frac{\sigma^2}{n_O}-\frac{\sigma^2}{n}\right)
=\frac{\sigma^2}{n_O}+\frac1K\left(\frac{\sigma^2}{n_O}-\frac{\sigma^2}{n}\right).
$$

$K\to\infty$ 时 $T\to\sigma^2/n_O$，正是观测均值的方差。**MI 不会「凭空造出信息」**：无论声称缺了多少，方差都不会低于观测均值的方差。

### 2.7.2 均值，$\sigma^2$ 只有填补者知道

分析者要估计 $\sigma^2$，填补者用真值。此时两个模型不完全 congenial，但可以证明鲁宾方差仍无偏。这说明**uncongenial 不一定导致有偏**；要具体分析。

### 2.7.3 均值，$\sigma^2$ 未知

填补者也要抽 $\sigma^{2*}$：

$$
\sigma^{2*}=\frac{(n_O-1)S_O^2}{\chi^2_{n_O-1}},
$$

再用它抽 $\mu^*$ 与缺失值。鲁宾方差有一个 $O(n^{-1})$ 的偏倚，但与 $K$ 无关；样本量增大时消失。

### 2.7.4 一般线性回归，$\sigma^2$ 已知

若 $Y$ 在给定 $X$ 下为 MAR，完整数据分析给出 $\hat\beta_O$ 与 $V_O$。填补模型为

$$
Y_M^{*}\sim N(X_M\hat\beta_O,\ \sigma^2 I+\operatorname{Var}(X_M\hat\beta_O)).
$$

可以精确证明 $\hat\beta_{MI}$ 无偏、鲁宾方差无偏；$K$ 增大时 $\hat\beta_{MI}\to\hat\beta_O$。这再次说明：**MI 的方差不会小于完整数据分析的方差**。

## 2.8 更一般的情形

### 2.8.1 Proper imputation

Rubin（1987）用三个条件定义 proper imputation（以完整数据统计量 $\hat\beta_C,\hat V_C$ 为参照）：

1. $\bar Q$ 对 $\hat\beta_C$ 无偏；
2. $\bar U$ 当 $K\to\infty$ 时收敛到 $\hat V_C$；
3. $B$ 当 $K\to\infty$ 时比 $\bar U$ 低阶。

直观上，proper 意味着「填补抽签正确反映了参数不确定性与缺失值随机性」。只抽一次参数、或用固定参数重复填补（improper），都会破坏这些性质。

### 2.8.2 辅助变量

辅助变量（auxiliary variables）是进入填补模型、但不进入实质模型的变量。它们可以提高填补精度、使 MAR 更可信，但**不自动导致 uncongeniality**：

- 若辅助变量能嵌入一个共同的联合模型，仍 congenial；
- 若不能（例如 logistic 不可折叠），则可能 uncongenial。

### 2.8.3 调查权重

在复杂抽样中，朴素的鲁宾方差通常不合适；域估计（domain estimation）尤其如此。第 12 章会专门处理加权 MI。

## 2.9 构造 congenial 的填补模型

对线性回归实质模型

$$
Y=X\beta+\varepsilon,
$$

若 $X$ 也有缺失，可以指定 $X$ 的边际分布 $g(X)$，得到联合模型

$$
f(Y,X)=g(X)f(Y\mid X;\beta).
$$

从联合模型推出「给定完全观测变量时，部分观测变量的条件分布」，再从这个条件分布填补。若 $X$ 连续且 $g$ 为多元正态，这就是多元正态回归填补（第 3 章）。

当联合模型的条件分布没有已知形式（非线性、交互、生存、多水平），有两条路：

1. 用一个已知形式近似条件分布；
2. 用 MCMC 直接拟合联合模型（第 6、7、9 章）。

## 2.10 讨论

MI 不是所有缺失数据问题的唯一解。EM、全贝叶斯、逆概率加权、双重稳健方法在某些情形更有效或更严谨。MI 的优势是**通用、可分离、可用现成完整数据分析软件**：

- 填补模型与实质模型可以分开拟合；
- 实质模型可以换，只要与填补模型相容；
- 辅助变量可以放进填补模型而不必放进实质模型；
- 敏感性分析可以通过改变填补模型快速实现。

代价是：填补模型设定错误时，点估计可能有偏；uncongenial 时方差可能不准；复杂数据结构需要专门算法。

## 教学补充：鲁宾规则的三层不确定性

把 MI 的方差拆成三层，可以避免很多误用：

1. **抽样不确定性**：即使数据完整，$\hat\beta$ 也有方差。这一层由 $\bar U$ 反映。
2. **缺失值不确定性**：给定观测数据，缺失值仍有分布。这一层由 $B$ 反映。
3. **Monte Carlo 不确定性**：只抽 $K$ 次，$\bar Q$ 本身有误差。这一层由 $B/K$ 反映。

单次填补只反映第 1 层；$K$ 次填补若不抽参数，只反映第 1、2 层的一部分；proper MI 才把三层都带进 $T$。这就是为什么「多补几次」本身不等于「proper MI」。

---

## 交互演示

### 图 2.1　填补次数与相对效率

```html
<div class="viz" data-viz id="viz-02-re">
  <div class="viz-head">
    <p class="viz-title">图 2.1　填补次数 K 与相对效率</p>
    <p class="viz-sub">原书图 2.1 的教学重绘：相对效率 = 1/(1+γ/K)。横轴为 K，纵轴为相对无穷次填补的效率；γ 为信息缺失比例。</p>
  </div>
  <div class="viz-body">
    <div class="viz-controls">
      <div class="ctl">
        <label for="v2-gamma">信息缺失比例 γ <output id="v2-gamma-out">0.50</output></label>
        <input type="range" id="v2-gamma" min="0.05" max="0.95" step="0.05" value="0.5">
      </div>
      <div class="ctl">
        <label for="v2-k">当前 K <output id="v2-k-out">20</output></label>
        <input type="range" id="v2-k" min="2" max="100" step="1" value="20">
      </div>
    </div>
    <div id="v2-re-plot" class="chart-scroll"></div>
    <div class="viz-readout prose" id="v2-re-readout"></div>
    <div class="viz-legend">
      <span class="item"><span class="swatch" style="background:var(--series-1)"></span>γ = 0.1</span>
      <span class="item"><span class="swatch" style="background:var(--series-2)"></span>γ = 0.3</span>
      <span class="item"><span class="swatch" style="background:var(--series-3)"></span>γ = 0.5</span>
      <span class="item"><span class="swatch" style="background:var(--series-4)"></span>γ = 0.7</span>
      <span class="item"><span class="swatch" style="background:var(--series-5)"></span>γ = 0.9</span>
    </div>
  </div>
</div>
<script>
(function () {
  function init() {
    var host = document.getElementById("v2-re-plot");
    if (!host || !window.MI) return;
    var P = window.MI;
    var gs = document.getElementById("v2-gamma");
    var ks = document.getElementById("v2-k");
    var gOut = document.getElementById("v2-gamma-out");
    var kOut = document.getElementById("v2-k-out");
    var read = document.getElementById("v2-re-readout");

    function re(g, K) { return 1 / (1 + g / K); }

    function draw() {
      var g = +gs.value, K = +ks.value;
      gOut.textContent = g.toFixed(2);
      kOut.textContent = K;
      var chart = new P.Chart(host, {
        height: 340,
        margin: { top: 24, right: 26, bottom: 50, left: 64 },
        xDomain: [2, 100], yDomain: [0.65, 1.005],
        xTickValues: [10, 20, 40, 60, 80, 100],
        xFormat: function (v) { return v.toFixed(0); },
        xLabel: "填补次数 K", yLabel: "相对效率"
      });
      chart.setScales().axes();
      var colors = ["var(--series-1)", "var(--series-2)", "var(--series-3)", "var(--series-4)", "var(--series-5)"];
      [0.1, 0.3, 0.5, 0.7, 0.9].forEach(function (gg, i) {
        var xs = P.linspace(2, 100, 99);
        chart.line(xs.map(function (x) { return [x, re(gg, x)]; }),
                   { color: colors[i], width: gg === 0.5 ? 2.4 : 1.4, opacity: gg === 0.5 ? 1 : 0.55 });
      });
      chart.vline(K, { color: "var(--accent)", dash: "3 4" });
      chart.dots([[K, re(g, K)]], { color: "var(--accent)", r: 5 });
      read.innerHTML =
        "γ = <b>" + g.toFixed(2) + "</b>，K = <b>" + K + "</b>：相对效率 <b>" +
        (re(g, K) * 100).toFixed(1) + "%</b>。" +
        " 即与无穷次填补相比，标准误约放大 <b>" + (1 / Math.sqrt(re(g, K))).toFixed(3) + "</b> 倍。" +
        "<br>K = 20 时，即使 γ = 0.9，效率也约 95.7%；但 p 值与 FMI 的估计需要更多次填补。";
    }
    gs.addEventListener("input", draw);
    ks.addEventListener("input", draw);
    draw();
  }
  (window.__viz = window.__viz || []).push(init);
})();
</script>
```

**这张图要看三件事**：

1. γ 越大，曲线越低；K 很小时效率损失明显，K 到 20 以后大多数情形已超过 95%。
2. 曲线在 K < 10 时最陡，说明「从 5 次加到 10 次」比「从 50 次加到 100 次」更划算。
3. 相对效率是**点估计**的效率；图中不能读出 p 值或 FMI 的精度。后者需要更多次填补。

### 图 2.2　组内、组间与总方差

```html
<div class="viz" data-viz id="viz-02-var">
  <div class="viz-head">
    <p class="viz-title">图 2.2　组内、组间与总方差随 K 的变化</p>
    <p class="viz-sub">教学示意：固定组内方差 W = 0.60、组间方差 B = 0.09，画 T = W + (1+1/K)B。三条线分别是组内方差、组间项与总方差；实际分析中 W 与 B 都由数据估计。</p>
  </div>
  <div class="viz-body">
    <div class="viz-controls">
      <div class="ctl">
        <label for="v2-k2">填补次数 K <output id="v2-k2-out">5</output></label>
        <input type="range" id="v2-k2" min="2" max="100" step="1" value="5">
      </div>
    </div>
    <div id="v2-var-plot" class="chart-scroll"></div>
    <div class="viz-readout prose" id="v2-var-readout"></div>
    <div class="viz-legend">
      <span class="item"><span class="swatch" style="background:var(--series-1)"></span>组内方差 W</span>
      <span class="item"><span class="swatch" style="background:var(--series-2)"></span>组间项 (1+1/K)B</span>
      <span class="item"><span class="swatch" style="background:var(--accent)"></span>总方差 T</span>
    </div>
  </div>
</div>
<script>
(function () {
  function init() {
    var host = document.getElementById("v2-var-plot");
    if (!host || !window.MI) return;
    var P = window.MI;
    var ks = document.getElementById("v2-k2");
    var kOut = document.getElementById("v2-k2-out");
    var read = document.getElementById("v2-var-readout");
    var W = 0.60, B = 0.09;

    function draw() {
      var K = +ks.value;
      kOut.textContent = K;
      var chart = new P.Chart(host, {
        height: 340,
        margin: { top: 24, right: 26, bottom: 50, left: 64 },
        xDomain: [1, 100], yDomain: [0, 0.85],
        xLabel: "填补次数 K", yLabel: "方差"
      });
      chart.setScales().axes();
      var xs = P.linspace(1, 100, 100);
      chart.line(xs.map(function (x) { return [x, W]; }), { color: "var(--series-1)", width: 1.6 });
      chart.line(xs.map(function (x) { return [x, (1 + 1 / x) * B]; }), { color: "var(--series-2)", width: 1.6 });
      chart.line(xs.map(function (x) { return [x, W + (1 + 1 / x) * B]; }), { color: "var(--accent)", width: 2.4 });
      var T = W + (1 + 1 / K) * B;
      var fmi = (1 + 1 / K) * B / T;
      var df = (K - 1) / (fmi * fmi);
      chart.vline(K, { color: "var(--accent)", dash: "3 4" });
      chart.dots([[K, T]], { color: "var(--accent)", r: 5 });
      read.innerHTML =
        "K = <b>" + K + "</b>：组内方差 W = <b>" + W.toFixed(2) + "</b>，组间项 (1+1/K)B = <b>" +
        ((1 + 1 / K) * B).toFixed(3) + "</b>，T = <b>" + T.toFixed(3) + "</b>。" +
        " FMI = <b>" + (fmi * 100).toFixed(1) + "%</b>，自由度 ν = <b>" + df.toFixed(1) + "</b>。" +
        "<br>K 增大时组内方差不变，组间项趋近 B，T 趋近 W+B；自由度增大，t 临界值趋近 1.96。";
    }
    ks.addEventListener("input", draw);
    draw();
  }
  (window.__viz = window.__viz || []).push(init);
})();
</script>
```

**这张图要看三件事**：

1. 组内方差 $\bar U$ 是水平线：它不随 $K$ 变，因为每个完整数据集的分析方法相同。
2. 组间项 $(1+1/K)B$ 随 $K$ 下降，但**不会降到 0**：它趋近 $B$，因为缺失值本身的不确定性不会因为多补几次而消失。
3. 总方差 $T$ 从 $K=2$ 时的 $\bar U+1.5B$ 降到 $\bar U+B$；自由度同时增大。K 很小时，$t$ 临界值明显大于 1.96，区间更宽——这是对「只补了几次」的惩罚。

### 图 2.3　Uncongenial 情形的覆盖率

```html
<div class="viz" data-viz id="viz-02-cov">
  <div class="viz-head">
    <p class="viz-title">图 2.3　Uncongenial 情形的 95% 区间覆盖率</p>
    <p class="viz-sub">原书引用的 Hughes et al. (2016) 模拟结果的教学重绘（60% 缺失、n = 1000）：域分析 99%、遗漏交互 98%、异方差 92%、中等非正态约 95%、严重非正态 86%。横线为名义 95%。</p>
  </div>
  <div class="viz-body">
    <div class="viz-controls">
      <div class="ctl">
        <label for="v2-scenario">高亮情景</label>
        <select id="v2-scenario">
          <option value="all">全部</option>
          <option value="domain">域分析（填补模型更一般）</option>
          <option value="interaction">遗漏交互（填补模型更一般）</option>
          <option value="hetero">异方差被忽略</option>
          <option value="moderate">中等非正态</option>
          <option value="severe">严重非正态</option>
        </select>
      </div>
    </div>
    <div id="v2-cov-plot" class="chart-scroll"></div>
    <div class="viz-readout prose" id="v2-cov-readout"></div>
    <div class="viz-legend">
      <span class="item"><span class="swatch" style="background:var(--series-3)"></span>≥ 95%（保守或名义）</span>
      <span class="item"><span class="swatch" style="background:var(--series-2)"></span>&lt; 95%（偏小）</span>
    </div>
  </div>
</div>
<script>
(function () {
  function init() {
    var host = document.getElementById("v2-cov-plot");
    if (!host || !window.MI) return;
    var P = window.MI;
    var sel = document.getElementById("v2-scenario");
    var read = document.getElementById("v2-cov-readout");
    var scenarios = [
      { key: "domain", label: "域分析", cov: 0.99, note: "填补模型比实质模型更一般；覆盖率保守。" },
      { key: "interaction", label: "遗漏交互", cov: 0.98, note: "实质模型含交互而填补模型不含；覆盖率保守。" },
      { key: "hetero", label: "异方差", cov: 0.92, note: "填补模型假设同方差；覆盖率偏小。" },
      { key: "moderate", label: "中等非正态", cov: 0.95, note: "接近名义覆盖率。" },
      { key: "severe", label: "严重非正态", cov: 0.86, note: "严重非正态；覆盖率明显偏小。" }
    ];
    function draw() {
      var chosen = sel.value;
      var chart = new P.Chart(host, {
        height: 340,
        margin: { top: 26, right: 24, bottom: 56, left: 64 },
        xDomain: [0, 5], yDomain: [0.8, 1.01],
        xTickValues: [0.5, 1.5, 2.5, 3.5, 4.5],
        xFormat: function (v) { return ""; },
        yLabel: "覆盖率"
      });
      chart.setScales().axes();
      chart.hline(0.95, { color: "var(--line-strong)", dash: "4 4", label: "名义 95%" });
      for (var i = 0; i < scenarios.length; i++) {
        var s = scenarios[i];
        var dim = chosen !== "all" && chosen !== s.key;
        var col = s.cov >= 0.95 ? "var(--series-3)" : "var(--series-2)";
        chart.rect(0.25 + i, 0.8, 0.9, s.cov - 0.8,
                   { color: col, opacity: dim ? 0.15 : 0.8, radius: 3 });
        chart.text(chart.x(0.7 + i), chart.H - chart.m.bottom + 18, s.label,
                   { anchor: "middle", size: 10, color: dim ? "var(--ink-3)" : "var(--ink-2)", opacity: dim ? 0.4 : 1 });
        chart.text(chart.x(0.7 + i), chart.y(s.cov) - 8, (s.cov * 100).toFixed(0) + "%",
                   { anchor: "middle", size: 10, color: dim ? "var(--ink-3)" : "var(--ink)", opacity: dim ? 0.4 : 1 });
      }
      var focus = scenarios.filter(function (s) { return chosen === "all" || s.key === chosen; });
      read.innerHTML = focus.map(function (s) {
        return "<b>" + s.label + "</b>：" + (s.cov * 100).toFixed(0) + "% — " + s.note;
      }).join("<br>") + "<br>名义覆盖率 95%；低于 95% 表示区间偏窄，高于 95% 表示保守。";
    }
    sel.addEventListener("change", draw);
    draw();
  }
  (window.__viz = window.__viz || []).push(init);
})();
</script>
```

**这张图要看三件事**：

1. 不是所有 uncongenial 都导致区间偏窄：当填补模型比实质模型**更一般**时（域分析、遗漏交互），覆盖率反而保守（99%、98%）。
2. 真正危险的是**填补模型比实质模型更窄**：忽略异方差（92%）或严重非正态（86%）时，区间偏窄。
3. 实践策略：填补模型宁可过度拟合；若担心 uncongenial，做模拟检查覆盖率，或采用更保守的方差组合（Robins–Wang、bootstrap 等）。

## 案例 2.1　一个 MI 分析的理据检查

某研究用 MI 分析 500 名受试者的暴露对连续结局的回归，填补模型包含暴露、年龄、性别、BMI、吸烟、合并症与结局；$K=20$；用 Rubin 规则合并。

检查清单：

1. **机制**：作者声称 MAR，给定暴露与基线变量。是否所有基线变量都进了填补模型？是。
2. **模型相容**：实质模型是线性回归，含暴露、年龄、性别、BMI；填补模型是同样的线性回归加吸烟与合并症。加入辅助变量不破坏 congeniality（可嵌入联合正态模型），且能提高精度。
3. **proper**：软件是否为每次填补重新抽参数？`mice` 默认是；若用固定参数重复填补，则是 improper。
4. **K**：20 次对点估计足够；但论文报告了 p 值与 FMI，建议至少 50–100 次。
5. **uncongenial**：实质模型没有交互，填补模型也没有；若真实存在交互，实质模型可能设定不足，但这是实质模型的问题，不是 MI 的。
6. **敏感性**：没有 MNAR 分析；若缺失比例高，应补充（第 10 章）。

> 本案例是**教学构造**，不是原书案例。

## R 复算：proper MI、鲁宾规则与覆盖率

`code/chapter-02.R` 是教学实现，不是原书代码；模拟数据为教学构造，非原书数据。2026-11-19 在 R 4.6.0 实跑，退出码 0，输出如下（原样贴入）：

```text
=== 1. 一个简单例子：Y ~ X，Y 在 X > 5 时缺失 ===
教学构造：n = 10，X = 1,...,10，Y = 2 + 0.8 X + N(0,1)。
缺失机制：X > 5 时 Y 缺失（MAR，依赖 X）。

完整数据均值 = 6.637；观测值均值 = 4.678
观测： 3.50 3.37 4.93 5.21 6.37 NA NA NA NA NA 

K = 4 的 proper MI（一次实现）：
      mean         se          W          B          T        fmi         df 
    6.6942     0.7866     0.6140     0.0038     0.6188     0.0077 50284.8058 
        lo         hi 
    5.1524     8.2360 

注：这是教学构造的数据，不是原书表 2.1 的数值；
原书例 2.1 的完整数据均值 6.99、SE 1.02、FMI 3.8% 请对照印刷页。

=== 2. 方差分解随 K 的变化（每个 K 平均 200 次） ===
 K   W      B      T      fmi    df     
   2 0.5847 0.1231 0.7693 0.1355    54.5
   5 0.5814 0.0963 0.6970 0.1265   249.8
  10 0.5750 0.0977 0.6825 0.1326   511.6
  20 0.5715 0.0875 0.6634 0.1277  1164.3
  50 0.5718 0.0962 0.6700 0.1341  2724.9
 100 0.5688 0.0908 0.6605 0.1332  5581.1
 200 0.5684 0.0915 0.6604 0.1367 10649.4

读法：W 基本不随 K 变；B 本身大致稳定，但 (1+1/K)B 随 K 减小；
T 趋向 W；FMI 本身在 K 小时波动较大（B 的估计很噪）；自由度随 K 增大。

=== 3. 鲁宾规则的频率学覆盖：不同 K 的模拟 ===
重复 2000 次；真实均值 = 完整数据的总体均值（用大样本近似 7.0）。
每次重新生成 Y、重新缺失、重新做 proper MI。

 K   coverage mean_width mean_fmi
   3 0.9555   10.098     0.4680  
   5 0.9605    8.162     0.4960  
  10 0.9635    7.614     0.5107  
  20 0.9635    7.351     0.5203  
  50 0.9640    7.247     0.5300  
 100 0.9665    7.267     0.5364  

读法：K = 3–5 时覆盖率已经接近 95%，但区间略宽；
K 增大后覆盖率稳定，宽度趋近完整数据的理论宽度。

=== 4. 相对效率 (1 + gamma/K)^(-1) ===
             K=3    K=5   K=10   K=20   K=50  K=100
gamma=0.1 0.9677 0.9804 0.9901 0.9950 0.9980 0.9990
gamma=0.3 0.9091 0.9434 0.9709 0.9852 0.9940 0.9970
gamma=0.5 0.8571 0.9091 0.9524 0.9756 0.9901 0.9950
gamma=0.7 0.8108 0.8772 0.9346 0.9662 0.9862 0.9930
gamma=0.9 0.7692 0.8475 0.9174 0.9569 0.9823 0.9911

读法：gamma 是信息缺失比例；K = 20 时即使 gamma = 0.9，
相对效率也已超过 95%。但 p 值与 FMI 的估计需要更多次填补。
```

**读这个输出时要抓住的四点**：

- **K = 4 时点估计已接近完整数据均值**（6.69 vs 6.64），但 $B$ 很小，FMI 只有 0.8%；这是「填补模型很强」的情形。
- **方差分解表**中，$\bar U$ 稳定在 0.57–0.58；$B$ 稳定在 0.09–0.12；$(1+1/K)B$ 从 0.18 降到 0.09；总方差趋近 0.66。
- **覆盖率模拟**中，K = 3 时覆盖率 95.6%，K = 100 时 96.7%；区间宽度从 10.1 降到 7.3。**小 K 也能近似有效，但区间更宽**；这里的覆盖率略高于 95%，与 t 参考分布和有限样本有关。
- **相对效率表**：γ = 0.9、K = 3 时只有 76.9%；K = 20 时 95.7%。这与图 2.1 一致。

## 练习

<div class="exercise">
<div class="ex-num">练习 2.1　鲁宾规则</div>
<p>某参数在 K = 10 个完整数据集上的估计为 $\bar Q=2.0$，$\bar U=0.25$，$B=0.04$。计算 $T$、FMI 与自由度，并给出 95% 置信区间（用 $t_\nu$ 近似；若手边没有 t 表，写出表达式即可）。</p>
<details><summary>展开答案</summary>
<div><p>$T=0.25+(1+1/10)\times0.04=0.25+0.044=0.294$。FMI $=0.044/0.294=0.1497$。$\nu=(10-1)/0.1497^2\approx401.5$，接近正态。95% CI $=2.0\pm1.96\sqrt{0.294}=2.0\pm1.063$，即约 $(0.94,3.06)$。注意：若用 $t_{401}$，临界值几乎就是 1.96。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 2.2　为什么有 $1+1/K$</div>
<p>说明 $T=\bar U+(1+1/K)B$ 中 $1/K$ 的来源。若把 $\bar Q$ 换成无穷次填补的均值，$T$ 应是什么？</p>
<details><summary>展开答案</summary>
<div><p>$B$ 是单次填补估计 $Q_k$ 围绕其期望的方差。$\bar Q$ 是 K 次抽样的平均，它围绕极限均值的方差是 $B/K$。因此总方差是「完整数据方差」$\bar U$ 加上「单次填补的缺失值方差」$B$，再加上「用 K 次平均估计极限均值的 Monte Carlo 方差」$B/K$。若 $\bar Q$ 是无穷次均值，$B/K$ 项消失，$T=\bar U+B$。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 2.3　单次填补的区间</div>
<p>一项研究用单次填补得到 $\hat\beta=1.2$、标准误 0.10；用 proper MI（K = 20）得到 $\bar Q=1.2$、$\bar U=0.010$、$B=0.006$。分别计算两种方法的 95% 区间宽度（单次填补按正态，MI 按 t 近似），并解释差异。</p>
<details><summary>展开答案</summary>
<div><p>单次：$1.96\times0.10=0.196$，区间宽约 0.392。MI：$T=0.010+1.05\times0.006=0.0163$，SE = 0.1277；FMI $=0.0063/0.0163=0.386$；$\nu=19/0.386^2\approx127.5$，$t\approx1.98$；区间宽约 $2\times1.98\times0.1277=0.506$。MI 区间更宽，因为它把缺失值的不确定性（$B$）算进去了；单次填补只反映 $\bar U$，低估了方差。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 2.4　Proper 与 congenial</div>
<p>判断下列说法是否正确，并说明理由：</p>
<p>（a）只要用了 proper imputation，填补模型与实质模型就一定 congenial。<br>
（b）只要两个模型 congenial，用固定参数重复填补也仍然 proper。<br>
（c）填补模型包含辅助变量，一定会导致 uncongeniality。</p>
<details><summary>展开答案</summary>
<div><p>（a）错。Proper 是抽样性质（是否抽参数、是否反映缺失值随机性），congenial 是模型关系（能否嵌入共同联合模型）。两者独立。<br>
（b）错。Congeniality 不保证 proper；固定参数重复填补是 improper，会低估组间方差。<br>
（c）错。辅助变量若能嵌入共同模型，仍可 congenial；只有不能嵌入时才可能 uncongenial。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 2.5　Congeniality 判断</div>
<p>（a）实质模型是 $E(Y)$ 的样本均值；填补模型是 $Y\mid X$ 的正态线性回归，$X$ 完全观测。是否 congenial？<br>
（b）实质模型是 $Y$ 对 $X_1$ 的 logistic 回归；填补模型是 $Y$ 对 $X_1,X_2$ 的 logistic 回归。是否 congenial？<br>
（c）实质模型是 $Y$ 对 $X,Z$ 的线性回归；填补模型是 $Y$ 对 $X,Z,XZ$ 的线性回归。是否 congenial？</p>
<details><summary>展开答案</summary>
<div><p>（a）是。$Y\mid X$ 与 $X$ 的边际可以组成二元正态，$E(Y)$ 的样本均值与方差可由该联合模型推出。<br>
（b）一般不是。logistic 回归不可折叠；$Y$ 对 $X_1,X_2$ 的模型与 $Y$ 对 $X_1$ 的模型不能同时正确（除非 $X_2$ 与 $Y$ 在给定 $X_1$ 下独立）。<br>
（c）是（在线性回归中）。填补模型是实质模型的超模型，实质模型嵌套在填补模型中；若真实交互为 0，鲁宾方差仍可用，且通常保守。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 2.6　MCMC 的接受概率</div>
<p>Metropolis–Hastings 的接受概率为</p>
<p>$$p=\frac{f(\theta^*)f(Y\mid\theta^*)q(\theta\mid\theta^*)}{f(\theta)f(Y\mid\theta)q(\theta^*\mid\theta)}.$$</p>
<p>若提议分布对称，$q$ 的比值是多少？若提议分布恰好是 $f(\theta_j\mid\theta_{-j},Y)$，接受概率是多少？这对应哪种算法？</p>
<details><summary>展开答案</summary>
<div><p>对称提议下 $q(\theta\mid\theta^*)=q(\theta^*\mid\theta)$，比值 1，接受概率变为后验比 $f(\theta^*)f(Y\mid\theta^*)/[f(\theta)f(Y\mid\theta)]$。若提议分布就是全条件 $f(\theta_j\mid\theta_{-j},Y)$，则接受概率恒为 1，这就是 Gibbs 抽样。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 2.7　MCMC 与缺失数据</div>
<p>为什么在 MCMC 中可以把缺失数据当作参数？写出 Gibbs 抽样在有缺失数据时的两步更新，并说明它为什么能避免显式积分。</p>
<details><summary>展开答案</summary>
<div><p>把 $Y_M$ 看成未知参数，联合后验为 $f(\theta,Y_M\mid Y_O)$。Gibbs 交替抽：(1) $\theta^{(r)}\sim f(\theta\mid Y_O,Y_M^{(r-1)})$；(2) $Y_M^{(r)}\sim f(Y_M\mid Y_O,\theta^{(r)})$。这样只需全条件分布，不需要计算边际 $f(Y_O\mid\theta)=\int f(Y_O,Y_M\mid\theta)dY_M$，而后者通常很难。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 2.8　多元正态条件分布</div>
<p>设 $(Y_1,Y_2)$ 服从二元正态，均值 $(\mu_1,\mu_2)$，方差 $\sigma_1^2,\sigma_2^2$，相关系数 $\rho$。写出 $Y_2\mid Y_1$ 的均值与方差，并说明它怎样用于填补 $Y_2$。</p>
<details><summary>展开答案</summary>
<div><p>$E(Y_2\mid Y_1)=\mu_2+\rho\frac{\sigma_2}{\sigma_1}(Y_1-\mu_1)$，$\operatorname{Var}(Y_2\mid Y_1)=\sigma_2^2(1-\rho^2)$。填补时用观测的 $Y_1$ 与当前参数抽 $Y_2$：$Y_2^*=\mu_2+\rho\sigma_2/\sigma_1(Y_1-\mu_1)+\sqrt{\sigma_2^2(1-\rho^2)}\,z$，$z\sim N(0,1)$。参数本身也要从后验抽，才能反映不确定性。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 2.9　选择 K</div>
<p>某分析 FMI 约 0.6。若只关心点估计，K = 10 的相对效率是多少？若还要报告 p 值，K = 10 是否足够？说明理由。</p>
<details><summary>展开答案</summary>
<div><p>RE $=(1+0.6/10)^{-1}=1/1.06=0.943$，约 94.3%。点估计可接受。但 p 值的 Monte Carlo 误差更大；书中经验是要让 p 值误差小于 0.005，至少 K = 100。FMI 的估计也比点估计噪声大。因此报告 p 值时应增加 K，或至少做敏感性检查。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 2.10　设计一个理据检查</div>
<p>一篇论文写：「我们用 MI 处理缺失，K = 5，填补模型包含所有协变量，结果显著。」请列出至少五个你会在审稿中追问的问题。</p>
<details><summary>展开答案</summary>
<div><p>（1）缺失机制是什么？MAR 依赖哪些变量？是否所有相关变量都在填补模型中？（2）K = 5 是否足够？是否报告了 FMI 与 Monte Carlo 误差？（3）填补模型与实质模型是否 congenial？实质模型中的交互/非线性是否被填补模型尊重？（4）是否 proper？软件是否为每次填补重新抽参数？（5）是否报告了完整记录分析与 MI 的对照？差异如何解释？（6）是否做了 MNAR 敏感性分析？</p></div>
</details>
</div>

## 英汉术语

| 中文 | English | 一句话解释 |
|---|---|---|
| 多重填补 | multiple imputation (MI) | 抽多组缺失值、分别分析、再合并 |
| 填补模型 | imputation model | 描述缺失变量与观测变量关系的概率模型 |
| 实质模型 | substantive model | 回答研究问题的分析模型 |
| 后验预测分布 | posterior predictive distribution | 给定观测数据后缺失值的分布 |
| 鲁宾规则 | Rubin's rules | 合并 K 组估计的均值、方差与区间 |
| 组内方差 | within-imputation variance | K 个完整数据集内方差估计的平均 |
| 组间方差 | between-imputation variance | K 个点估计之间的方差 |
| 总方差 | total variance | $\bar U+(1+1/K)B$ |
| 信息缺失比例 | fraction of missing information (FMI) | 缺失造成的信息损失比例 |
| 自由度 | degrees of freedom | t 参考分布的自由度 |
| 相对效率 | relative efficiency | K 次与无穷次填补的方差比 |
| 恰当填补 | proper imputation | 抽签反映参数与缺失值不确定性的填补 |
| 相容性 | congeniality | 填补模型与实质模型可嵌入共同联合模型 |
| 不相容 | uncongeniality | 两个模型不能嵌入共同模型 |
| 辅助变量 | auxiliary variable | 只进入填补模型、不进入实质模型的变量 |
| 完全条件设定 | fully conditional specification (FCS) | 对每个变量依次用条件模型填补 |
| 联合建模 | joint modelling | 用一个联合分布描述所有变量 |
| 数据增广 | data augmentation | Gibbs 抽样中交替更新参数与缺失数据 |
| Metropolis–Hastings | Metropolis–Hastings | 带接受概率的 MCMC 抽样 |
| Gibbs 抽样 | Gibbs sampler | 全条件抽样的特例，接受率恒为 1 |
| 燃烧期 | burn-in | MCMC 达到平稳前的丢弃阶段 |
| 混合 | mixing | 链在后验分布中探索的效率 |
| 多元正态 | multivariate normal | 连续变量联合建模的常用分布 |
| 条件正态 | conditional normal | 给定部分变量时另一部分的正态分布 |
| Wishart 分布 | Wishart distribution | 协方差矩阵的共轭先验/后验 |
| 逆 Wishart | inverse Wishart | 协方差矩阵的逆的分布 |
| Bernstein–von Mises | Bernstein–von Mises theorem | 大样本下后验趋近正态 |

## 易错点

1. **把 MI 当成「补得更准」。** MI 的目标是有效推断，不是预测缺失值；填补值本身不必接近真值。
2. **单次填补后直接用常规标准误。** 单次填补把填补值当观测，方差低估、区间过窄。
3. **只抽一次参数、重复填补缺失值。** 这是 improper；组间方差被低估，鲁宾规则失效。
4. **把 $B$ 当成「填补误差」的全部。** $B$ 是组间方差，反映缺失值不确定性；总方差还要加 $\bar U$ 与 $B/K$。
5. **认为 K 越大越好，忽略计算成本。** K 增大到一定程度后点估计效率收益很小；但 p 值与 FMI 仍可能需要大 K。
6. **把 FMI 当成缺失比例。** FMI 取决于分析问题与填补模型，通常小于缺失比例，也可能大于。
7. **在优势比尺度上合并。** 鲁宾规则要求近似正态尺度；优势比、风险比要先取对数。
8. **认为 congenial 就是「两个模型相同」。** 关键是能否嵌入共同联合模型；边际均值 + 条件回归可以是 congenial。
9. **认为辅助变量一定导致 uncongeniality。** 能嵌入共同模型时不会；logistic 不可折叠等情形才可能。
10. **认为 uncongenial 一定使区间偏窄。** 填补模型更一般时可能保守；危险的是填补模型更窄。
11. **忽略 MCMC 收敛。** 链未收敛时，抽出的填补值不是后验样本；要检查轨迹、burn-in 与自相关。
12. **把「软件跑了 mice」当成理据充分。** 还要检查机制、模型相容、proper、K、尺度与敏感性。

## 原书问题记录

1. **译本页码是 PDF 物理页。** 本章译本元信息写「原书第 61–100 页」，对应印刷页 39–78；引用减 22。
2. **公式在译本中以 LaTeX 片段或图片呈现。** 本讲的鲁宾规则、后验分解与 MCMC 接受概率按英文正文与标准定义重写；编号（2.2）–（2.7）、（2.17）–（2.28）对应原书，个别排版可能不同。
3. **例 2.1 的 Table 2.1 数值未复制。** 本讲的 R 复算使用教学构造的 10 个观测，不冒充原书表 2.1；原书完整数据均值 6.99、SE 1.02、FMI 3.8% 只作为对照引用。
4. **图 2.1 是原书图的教学重绘。** 公式相同，但曲线由本教程绘制；图 2.2、2.3 为教学构造/文献数值重绘，不是原书图片。
5. **Hughes et al. (2016) 的覆盖率数字按原书转述。** 本讲没有重跑该模拟；图 2.3 只用于说明 uncongenial 的方向，不声称复现了论文。
6. **附录 A/B 并入本讲教学补充，不单独成讲。** 附录 A 的 MCMC 细节、附录 B 的分布与后验公式只讲与本讲相关的部分；完整推导请对照原书印刷页 384–393。
7. **Meng–Rubin 似然比检验只给结论。** 书中也指出实际应用有限；本讲不展开 $D_*$、$r_*$ 的完整公式。
8. **调查抽样的鲁宾方差问题只点到为止。** 第 12 章会专门处理；本讲不展开设计效应与域估计。
9. **原书第 2 章练习需要 ch2full.txt / ch2miss.txt（书主页）。** 教程没有下载这些数据；练习与 R 复算均为自造数据。

## 复习清单

- [ ] 能说出 MI 的三步：填补、分析、合并
- [ ] 能写出 $\bar Q$、$\bar U$、$B$、$T$ 的公式
- [ ] 能解释 $(1+1/K)B$ 中 $1/K$ 的来源
- [ ] 能写出 FMI 与自由度公式
- [ ] 能说明单次填补为什么低估方差
- [ ] 能说明 proper imputation 的三个条件
- [ ] 能解释 proper 与 congenial 的区别
- [ ] 能判断两个简单模型是否 congenial
- [ ] 能说出 uncongenial 时覆盖率可能变大或变小的条件
- [ ] 能解释「填补模型宁可过拟合」
- [ ] 能写出相对效率公式并计算
- [ ] 能根据 FMI 与目标选择 K
- [ ] 能说明为什么 p 值与 FMI 需要更多次填补
- [ ] 能写出 Metropolis–Hastings 接受概率
- [ ] 能说明 Gibbs 抽样为什么接受率恒为 1
- [ ] 能写出缺失数据 Gibbs 的两步更新
- [ ] 能写出二元正态条件均值与条件方差
- [ ] 能说明 MCMC 中 burn-in 与 mixing 的作用
- [ ] 能解释为什么 MI 的方差不会低于观测均值的方差
- [ ] 能解释辅助变量何时导致 uncongeniality
- [ ] 能列出审稿时检查 MI 分析的五个问题
- [ ] 能说明为什么鲁宾规则要在近似正态尺度上应用
- [ ] 能说出下一讲的核心：连续变量的联合模型与 FCS

> **下一讲**：[第 3 章　定量数据的多重填补](03-quantitative-data.html) —— 从「一般程序」落到「连续变量怎样填补」：单调模式下的回归填补、多元正态联合模型、FCS，以及它们为什么在 MAR 下相容。
