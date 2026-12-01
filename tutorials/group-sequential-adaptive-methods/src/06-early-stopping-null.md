# 第 6 章　原假设下可提前停止的双侧检验

> “发现差异时停止，是为了不让病人继续接受较差的治疗；确认没有差异时停止，是为了不把资源耗在一件已经知道没有结果的事情上。前者是伦理，后者是经费与效率——两者都要求同一条统计规则：给原假设也留一条可以提前越过的边界。”——对原书第 6 章开篇论证的转述

## 学习目标

读完这一讲，你应该能够：

1. 写出带内楔（inner wedge）的双侧停止规则 (6.1)，说明 $a_k<b_k$、$a_K=b_K$ 各自保证什么。
2. 解释为什么第 2 章的双侧检验在 $\theta=0$ 处没有期望样本量缩减，而内楔检验可以缩减到固定样本的 70%–75%。
3. 写出幂函数族内楔检验的边界 (6.2)、末次信息量 $I_K$ 与膨胀因子 $\tilde R_W$，并说明 $a_K=b_K$ 如何自动成立。
4. 用表 6.1–6.3 读出 $K$、$\Delta$、功效对最大样本量与期望样本量的影响；解释 $k^*$ 与负 $a_k$ 的含义。
5. 说明为什么 $\tilde C_{W1},\tilde C_{W2}$ 不依赖 $\delta$，以及 Pampallona–Tsiatis 的得分尺度常数与本书常数差一个 $K^{1/2-\Delta}$。
6. 写出信息增量不等时的固定 Z 边界 (6.3)，并用表 6.4 解释 $\pi$ 与 $r$ 的分工：$\pi$ 管功效，$r$ 管间距。
7. 构造未知方差的内楔 $t$ 检验：用 $t$ 分布的边际尾概率替换 Z 的尾概率，并写出功效近似 (6.4)–(6.5)。
8. 对 §6.2.5 的两治疗比较例子，独立复算 $I_{f,2}$、$I_K$、$m=17$ 与 $m=24$，并解释为什么后一个样本量更大。
9. 写出 Whitehead 双重三角检验的边界 (6.6)–(6.7)、$I_{\max}$ 与停止规则 (6.8)。
10. 说明双重三角检验的 I 类错误为什么不超过两个单侧检验之和，以及 $R_{DT}$ 的含义。
11. 复述 Sobel–Wald 构造“不是充分统计量的函数”的批评，并说明忽略早期内边界的修正为什么几乎不改变 I 类错误。
12. 在幂函数族与双重三角检验之间做选择：最大样本量、期望样本量、边界形状与实现难度各自如何取舍。

## 先修检查

这一讲默认你已经掌握：

- **第 2 章**：双侧 Pocock、O'Brien–Fleming 边界；Armitage 迭代积分；膨胀因子 $R$；为什么“反复查看”会抬高 I 类错误。
- **第 3 章**：典范联合分布 (3.1)；$Z_k$、得分统计量 $S_k=Z_k\sqrt{\mathcal I_k}$；信息水平与可预测性。
- **第 4 章**：双侧幂函数族；固定样本信息量 $I_{f,2}$；信息增量不等时的固定 Z 边界；成组序贯 $t$ 检验的“显著性水平进路”。
- **第 5 章**：单侧幂函数族；非约束性无效边界；Whitehead 单侧三角检验的 $0.583$ 修正。
- **基础推断**：双侧检验、非中心 $t$ 分布、布朗运动与独立增量。

若其中某一条不熟，先回到对应讲次。本章的“内楔”可以看成第 5 章单侧无效边界在双侧情形下的对称版本：上边界拒绝 $H_0$，下边界接受 $H_0$，中间是继续区。

> **教学补充：本章的阅读顺序。** 第一遍读 §6.1–6.2.2 与 §6.2.5：先建立内楔的决策结构，再用一个完整的两治疗例子把常数、边界、样本量与模拟走一遍。§6.2.3–6.2.4 是两项工程推广：信息增量不等、方差未知。§6.3 是另一条构造路线（两个单侧三角检验的组合），它回答的是“能不能用第 5 章的三角边界拼出一个双侧检验”，以及“拼出来的规则有什么理论上的别扭之处”。

---

## 6.1 引言：内楔与“放弃注定失败之事”

### 6.1.1 一般停止规则

设第 $k$ 次分析得到标准化统计量 $Z_k$，服从典范联合分布 (3.1)：

\[
Z_k\sim N(\theta\sqrt{\mathcal I_k},1),
\qquad
\operatorname{Cov}(Z_{k_1},Z_{k_2})=\sqrt{\mathcal I_{k_1}/\mathcal I_{k_2}}.
\]

我们要检验

\[
H_0:\theta=0
\quad\text{对}\quad
H_A:\theta\ne 0,
\]

要求在 $\theta=0$ 处 I 类错误为 $\alpha$，在 $\theta=\pm\delta$ 处功效为 $1-\beta$。

带内楔的双侧成组序贯检验由常数对 $(a_k,b_k)$ 定义，$0\le a_k<b_k$（$k=1,\ldots,K-1$），且 $a_K=b_K$：

\[
\begin{aligned}
&\text{第 }k=1,\ldots,K-1\text{ 组之后：}\\
&\qquad |Z_k|\ge b_k &&\text{停止，拒绝 }H_0;\\
&\qquad |Z_k|<a_k &&\text{停止，接受 }H_0;\\
&\qquad \text{否则} &&\text{继续到第 }k+1\text{ 组};\\
&\text{第 }K\text{ 组之后：}\\
&\qquad |Z_K|\ge b_K &&\text{停止，拒绝 }H_0;\\
&\qquad |Z_K|<a_K &&\text{停止，接受 }H_0.
\end{aligned}
\tag{6.1}
\]

在分析 $k$，集合 $\{|Z_k|<a_k\}$ 位于继续域 $\{|Z_k|<b_k\}$ 的内部，形状像一个楔子，所以叫**内楔**（inner wedge）。越过 $b_k$ 是“有效”，落进内楔是“无效”，夹在 $a_k$ 与 $b_k$ 之间是“继续”。$a_K=b_K$ 保证第 $K$ 次分析一定终止：要么 $|Z_K|\ge b_K$ 拒绝，要么 $|Z_K|<b_K$ 接受。

如果认为前几次分析就接受 $H_0$ 不妥，可以令 $a_1=0,a_2=0,\ldots$，把这些分析的内楔关掉。原书说这是“合理的特征”：接受 $H_0$ 需要证据表明 $\theta$ 既小于 $\delta$ 又大于 $-\delta$，早期数据可能不足以把 $\theta$ 限制在这么窄的区间里。

> **原书排版提示**：英文与中文译本 (6.1) 的最后一行都写成 $|Z_k|<a_K$，下标应是 $K$。这是一个纯排版笔误，不影响规则的含义；本讲按 $|Z_K|$ 书写，并在「原书问题记录」中保留原文。

### 6.1.2 为什么 $\theta=0$ 处也需要提前停止

第 2 章的双侧检验没有内楔。若 $\theta=0$，为了满足 I 类错误要求，试验必须以至少 $1-\alpha$ 的概率继续到第 $K$ 次分析。因此这类检验在 $\theta=0$ 处的期望样本量与固定样本量相比**没有缩减**。表 2.7 与表 2.8 还显示：在 $\theta=\delta/2$ 处，Pocock 检验的期望样本量甚至高于固定样本量，O'Brien–Fleming 检验只略低一点。

内楔改变的就是这一点。在 $\theta=0$ 处，$Z_k$ 以很高的概率落在 0 附近；如果 $a_k$ 已经足够大，试验就可以在早期接受 $H_0$，不必把计划中的样本全部收完。表 6.2 的例子（$K=5$，$\Delta=0$，功效 0.9）给出：

- $\theta=0$ 处期望样本量是固定样本的 **75.8%**；
- $\theta=\delta/2$ 处是 **82.9%**；
- $\theta=\delta$ 处是 **74.1%**。

也就是说，原假设下的节省与备择假设下的节省大致相当。原书由此建议：**任何成组序贯双侧检验都应考虑提前停止以接受 $H_0$。**

> **作者观点**：提前停止的伦理动机在“发现差异”时最强——避免继续把病人随机到较差的治疗。但“确认没有差异”也有充分的经费理由，而且能释放资源去更早探索其他有希望的治疗。原书把这两类理由并列，不是把“无效而停”当作次要的行政便利。

### 6.1.3 从 Gould–Pecore 到 Pampallona–Tsiatis

Gould & Pecore (1982) 最早指出提前接受 $H_0$ 的重要性；Gould (1983) 提出“放弃注定失败之事”（abandoning lost causes），只允许因无效而提前终止。他们的内楔设计取

\[
a_k=a,\qquad b_k=b,\qquad k=1,\ldots,K,
\]

即所有分析共用一对常数。这样，只要双侧显著性水平大于 $2\Phi(-a)$，不论基于多少数据，都可以接受 $H_0$。问题在于最大样本量相当高，尤其是 $K\ge5$ 时；而且在 $\theta=0$ 处缩减期望样本量的效率不如 §6.2 的幂函数族。

本章的重点是 Pampallona & Tsiatis (1994) 的幂函数族。边界点 $a_k,b_k$ 由一个形状参数 $\Delta$ 以幂函数形式控制。Emerson & Fleming (1989) 提出过类似的检验，但他们以保守方式满足功效条件。Jennison & Turnbull (2001a) 进一步说明：如何用“显著性水平”进路把这类检验用于观测信息偏离计划的情形，以及如何为方差未知的正态数据构造成组序贯 $t$ 检验——这就是 §6.2.3 与 §6.2.4。

另一条构造路线是**把两个单侧检验拼起来**：Sobel & Wald (1949) 的组合思想，经 Whitehead & Stratton (1983) 与 Whitehead (1997, §4.7) 发展为“双重三角检验”，见 §6.3。

---

## 6.2 双侧内楔检验的幂函数族

### 6.2.1 检验的定义

固定样本、双侧、方差已知时，基于 $Z\sim N(\theta\sqrt{\mathcal I},1)$ 的检验要在 $\theta=0$ 处控制 $\alpha$、在 $\theta=\pm\delta$ 处达到功效 $1-\beta$，所需信息量为

\[
\mathcal I_{f,2}
=
\frac{\{\Phi^{-1}(1-\alpha/2)+\Phi^{-1}(1-\beta)\}^2}{\delta^2}.
\tag{4.6}
\]

幂函数族内楔检验按等距信息水平设计：

\[
\mathcal I_k=\frac{k}{K}\mathcal I_K,
\qquad k=1,\ldots,K.
\]

对形状参数 $\Delta$，边界取

\[
b_k=\tilde C_{W1}(K,\alpha,\beta,\Delta)\left(\frac{k}{K}\right)^{\Delta-1/2},
\tag{6.2}
\]

\[
a_k=\delta\sqrt{\mathcal I_k}
-\tilde C_{W2}(K,\alpha,\beta,\Delta)\left(\frac{k}{K}\right)^{\Delta-1/2},
\qquad k=1,\ldots,K.
\]

末次信息量取

\[
\mathcal I_K
=
\frac{\{\tilde C_{W1}(K,\alpha,\beta,\Delta)
+\tilde C_{W2}(K,\alpha,\beta,\Delta)\}^2}{\delta^2},
\]

于是

\[
a_K
=
\delta\sqrt{\mathcal I_K}
-\tilde C_{W2}
=
\tilde C_{W1}
=
b_K,
\]

检验在第 $K$ 次分析正常终止。

常数 $\tilde C_{W1},\tilde C_{W2}$ 不依赖 $\delta$，它们由两个条件唯一确定：

\[
\Pr_{\theta=0}\left(\bigcup_{k=1}^{K}\{|Z_k|\ge b_k\}\right)=\alpha,
\qquad
\Pr_{\theta=\delta}\left(\bigcup_{k=1}^{K}\{|Z_k|\ge b_k\}\right)=1-\beta.
\]

第二个条件只写在 $+\delta$；由对称性，$-\delta$ 处相同。最大信息量与固定样本信息量之比为

\[
\tilde R_W(K,\alpha,\beta,\Delta)
=
\frac{\mathcal I_K}{\mathcal I_{f,2}}
=
\frac{\{\tilde C_{W1}+\tilde C_{W2}\}^2}
{\{\Phi^{-1}(1-\alpha/2)+\Phi^{-1}(1-\beta)\}^2}.
\]

> **教学补充：为什么 $\delta$ 会消掉。** 把 (6.2) 的 $a_k$ 除以 $\delta$，并令 $d=\delta\sqrt{\mathcal I_K}=\tilde C_{W1}+\tilde C_{W2}$，则边界只通过 $d$ 依赖 $\delta$。$Z_k$ 的均值是 $\theta\sqrt{\mathcal I_k}=(\theta/\delta)d\sqrt{k/K}$，所以两个错误概率只依赖 $\theta/\delta$ 与常数。于是 $\tilde C_{W1},\tilde C_{W2}$ 与 $\delta$ 无关；$\delta$ 只决定绝对信息量 $\mathcal I_K$。

表 6.1–6.3 给出 $\alpha=0.05$、功效 $1-\beta=0.8,0.9,0.95$、$\Delta=-0.5,-0.25,0,0.25$、$K=1,2,3,4,5,10,15,20$ 的常数与运行特性。表中 $k^*$ 是**第一次可以停止并接受 $H_0$** 的分析；若前几个 $a_k$ 为负，内楔为空，$k^*$ 就往后移。负 $a_k$ 不是错误，而是“早期信息不足以把 $\theta$ 同时压在 $-\delta$ 与 $\delta$ 之间”的诚实表达。

表 6.2 节选（功效 0.9；完整表见原书印刷页 120）：

| $K$ | $\Delta$ | $\tilde C_{W1}$ | $\tilde C_{W2}$ | $\tilde R_W$ | $k^*$ | $E[N]\%$ at $0$ | at $\delta/2$ | at $\delta$ |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 2 | −0.50 | 1.960 | 1.282 | 1.000 | 2 | 100.0 | 99.9 | 97.4 |
| 2 | 0.00 | 1.958 | 1.336 | 1.032 | 1 | 85.4 | 91.2 | 84.8 |
| 2 | 0.25 | 2.003 | 1.398 | 1.100 | 1 | 79.3 | 87.1 | 79.4 |
| 3 | −0.50 | 1.952 | 1.305 | 1.010 | 2 | 83.4 | 90.9 | 86.9 |
| 3 | 0.00 | 1.971 | 1.353 | 1.051 | 2 | 79.7 | 86.7 | 79.4 |
| 3 | 0.25 | 2.037 | 1.422 | 1.139 | 1 | 78.5 | 85.0 | 74.1 |
| 4 | −0.50 | 1.952 | 1.316 | 1.016 | 3 | 83.1 | 89.4 | 84.2 |
| 4 | 0.00 | 1.979 | 1.381 | 1.075 | 2 | 75.8 | 83.6 | 76.0 |
| 4 | 0.25 | 2.058 | 1.443 | 1.167 | 2 | 73.5 | 81.4 | 71.1 |
| 5 | −0.50 | 1.952 | 1.326 | 1.023 | 3 | 80.3 | 87.2 | 82.0 |
| 5 | 0.00 | 1.990 | 1.385 | 1.084 | 3 | 75.8 | 82.9 | 74.1 |
| 5 | 0.25 | 2.073 | 1.477 | 1.199 | 2 | 71.4 | 79.7 | 69.3 |
| 10 | −0.50 | 1.958 | 1.351 | 1.042 | 6 | 76.9 | 84.1 | 78.2 |
| 10 | 0.00 | 2.013 | 1.428 | 1.127 | 5 | 71.6 | 79.4 | 70.6 |
| 10 | 0.25 | 2.119 | 1.521 | 1.261 | 4 | 68.6 | 76.8 | 65.6 |

表 6.1（功效 0.8）与表 6.3（功效 0.95）的规律相同，只是常数与样本量百分比不同。节选：

| 表 | $K$ | $\Delta$ | $\tilde C_{W1}$ | $\tilde C_{W2}$ | $\tilde R_W$ | $k^*$ | $E[N]\%$ at $0$ | at $\delta/2$ | at $\delta$ |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 6.1 | 2 | −0.50 | 1.949 | 0.867 | 1.010 | 1 | 90.7 | 94.6 | 98.1 |
| 6.1 | 5 | 0.00 | 1.958 | 1.017 | 1.128 | 2 | 71.0 | 78.8 | 78.4 |
| 6.1 | 10 | 0.00 | 1.980 | 1.057 | 1.175 | 4 | 67.9 | 75.9 | 75.0 |
| 6.1 | 5 | 0.25 | 2.048 | 1.088 | 1.253 | 2 | 68.8 | 76.9 | 74.6 |
| 6.3 | 2 | −0.50 | 1.960 | 1.645 | 1.000 | 2 | 100.0 | 99.8 | 95.7 |
| 6.3 | 5 | 0.00 | 2.004 | 1.718 | 1.066 | 3 | 77.1 | 84.0 | 69.5 |
| 6.3 | 10 | 0.00 | 2.032 | 1.753 | 1.102 | 5 | 73.8 | 80.9 | 65.8 |
| 6.3 | 5 | 0.25 | 2.088 | 1.799 | 1.163 | 2 | 74.3 | 81.5 | 64.0 |

**得分尺度的换算。** 本书用 $Z_k$ 定义检验；Pampallona & Tsiatis 用 $S_k=Z_k\sqrt{\mathcal I_k}$。同一检验的常数满足

\[
C_j^{PT}(K,\alpha,\beta,\Delta)
=
K^{1/2-\Delta}\tilde C_{Wj}(K,\alpha,\beta,\Delta),
\qquad j=1,2.
\]

在 $S$ 尺度上，$\Delta=0$ 的上边界 $b_k\sqrt{\mathcal I_k}$ 是一条水平线（$b_k\propto1/\sqrt t$），下边界是斜线；$\Delta=-0.5$ 的上边界在 $S$ 尺度上按 $1/\sqrt t$ 下降，更接近 O'Brien–Fleming；$\Delta=0.25$ 的上边界随 $t$ 上升，更早地给“无效”留出空间，但最大样本量也更大。

> **交叉核对**：由表 6.2 的 $K=10,\Delta=-0.5$ 行，$\tilde R_W=1.042$；乘以 $\mathcal I_{f,2}=262.76$ 得 $\mathcal I_K=273.8$。这个数与第 5 章 §5.2.1 误写成“四组设计 $I_5=273.7$”的值很接近，提示后者可能是从 10 组计算中残留的；但仅凭数值接近不能断定来源。第 05 讲已记录该不一致，本讲不重复展开。

### 交互演示：图 6.1　内楔边界如何随 $\Delta$ 与 $K$ 变化

```html
<div class="viz" data-viz>
  <div class="viz-head">
    <p class="viz-title">图 6.1　幂函数族双侧内楔检验：四条边界围出的“接受区”</p>
    <p class="viz-sub">$\alpha=0.05$、功效 0.90、$\delta=0.2$；常数为表 6.2 的数值。切换 $\Delta$ 与 $K$ 看内楔何时张开；切到 S 尺度看 $\Delta=0$ 的上边界为什么是水平线。数据为原书表 6.2。</p>
  </div>
  <div class="viz-body">
    <div class="viz-controls">
      <div class="ctl">
        <label for="v61-d">形状参数 $\Delta$</label>
        <select id="v61-d">
          <option value="-0.5">−0.50</option>
          <option value="0" selected>0.00</option>
          <option value="0.25">0.25</option>
        </select>
      </div>
      <div class="ctl">
        <label for="v61-k">分析次数 $K$</label>
        <select id="v61-k">
          <option value="2">2</option>
          <option value="3">3</option>
          <option value="4">4</option>
          <option value="5" selected>5</option>
          <option value="10">10</option>
        </select>
      </div>
      <div class="ctl">
        <label for="v61-scale">尺度</label>
        <select id="v61-scale">
          <option value="z" selected>Z 尺度</option>
          <option value="s">S 尺度（得分）</option>
        </select>
      </div>
    </div>
    <div id="v61-chart"></div>
    <div class="viz-readout" id="v61-readout"></div>
    <div class="viz-legend">
      <span class="item"><span class="swatch" style="background:var(--series-1)"></span>拒绝 H0：越过上界</span>
      <span class="item"><span class="swatch" style="background:var(--series-2)"></span>接受 H0：落入内楔</span>
      <span class="item"><span class="swatch" style="background:var(--line-strong)"></span>继续</span>
    </div>
  </div>
</div>
<script>
(function () {
  function init() {
    var host = document.getElementById("v61-chart");
    if (!host || !window.Sequential) return;
    var S = window.Sequential;
    var PF = {
      "2|-0.50": {C1:1.960, C2:1.282, R:1.000, EN:[100.0,99.9,97.4]},
      "2|0.00": {C1:1.958, C2:1.336, R:1.032, EN:[85.4,91.2,84.8]},
      "2|0.25": {C1:2.003, C2:1.398, R:1.100, EN:[79.3,87.1,79.4]},
      "3|-0.50": {C1:1.952, C2:1.305, R:1.010, EN:[83.4,90.9,86.9]},
      "3|0.00": {C1:1.971, C2:1.353, R:1.051, EN:[79.7,86.7,79.4]},
      "3|0.25": {C1:2.037, C2:1.422, R:1.139, EN:[78.5,85.0,74.1]},
      "4|-0.50": {C1:1.952, C2:1.316, R:1.016, EN:[83.1,89.4,84.2]},
      "4|0.00": {C1:1.979, C2:1.381, R:1.075, EN:[75.8,83.6,76.0]},
      "4|0.25": {C1:2.058, C2:1.443, R:1.167, EN:[73.5,81.4,71.1]},
      "5|-0.50": {C1:1.952, C2:1.326, R:1.023, EN:[80.3,87.2,82.0]},
      "5|0.00": {C1:1.990, C2:1.385, R:1.084, EN:[75.8,82.9,74.1]},
      "5|0.25": {C1:2.073, C2:1.477, R:1.199, EN:[71.4,79.7,69.3]},
      "10|-0.50": {C1:1.958, C2:1.351, R:1.042, EN:[76.9,84.1,78.2]},
      "10|0.00": {C1:2.013, C2:1.428, R:1.127, EN:[71.6,79.4,70.6]},
      "10|0.25": {C1:2.119, C2:1.521, R:1.261, EN:[68.6,76.8,65.6]}
    };
    var IF2 = Math.pow(S.qnorm(0.975) + S.qnorm(0.9), 2) / 0.04;
    var dEl = document.getElementById("v61-d");
    var kEl = document.getElementById("v61-k");
    var sEl = document.getElementById("v61-scale");
    var read = document.getElementById("v61-readout");

    function draw() {
      var K = +kEl.value, D = +dEl.value, scale = sEl.value;
      var p = PF[K + "|" + D.toFixed(2)];
      var IK = p.R * IF2;
      var t = S.equalTimes(K);
      var b = [], a = [];
      for (var i = 0; i < K; i++) {
        var f = Math.pow(t[i], D - 0.5);
        b.push(p.C1 * f);
        a.push((p.C1 + p.C2) * Math.sqrt(t[i]) - p.C2 * f);
      }
      var yb = b.slice(), ya = a.slice();
      if (scale === "s") {
        for (var j = 0; j < K; j++) {
          var rt = Math.sqrt(t[j] * IK);
          yb[j] *= rt; ya[j] *= rt;
        }
      }
      var ymax = Math.max.apply(null, yb.concat(ya.map(function (v) { return Math.abs(v); })));
      var ylim = 1.10 * ymax;
      var y0 = -ylim, y1 = ylim;

      var chart = new S.Chart(host, {
        height: 360,
        margin: { top: 18, right: 24, bottom: 48, left: 72 },
        xLabel: "信息分数 t_k",
        yLabel: scale === "z" ? "Z 临界值" : "S 临界值",
        xDomain: [0, 1.02],
        yDomain: [y0, y1],
        xTicks: 5,
        yTicks: 5,
        xFormat: function (v) { return v.toFixed(2); },
        yFormat: function (v) { return v.toFixed(1); }
      });
      chart.setScales([0, 1.02], [y0, y1]).axes();

      // 连续的接受区带：只画 a(t)>0 的部分
      var up = [], lo = [], segs = [];
      for (var q = 0; q <= 80; q++) {
        var tt = 1 / K + (1 - 1 / K) * q / 80;
        var ff = Math.pow(tt, D - 0.5);
        var bb = p.C1 * ff;
        var aa = (p.C1 + p.C2) * Math.sqrt(tt) - p.C2 * ff;
        var sf = (scale === "s") ? Math.sqrt(tt * IK) : 1;
        if (aa > 0) {
          up.push([tt, aa * sf]);
          lo.push([tt, -aa * sf]);
        } else if (up.length) {
          segs.push([up, lo]); up = []; lo = [];
        }
      }
      if (up.length) segs.push([up, lo]);
      for (var s = 0; s < segs.length; s++) {
        chart.band(segs[s][0], segs[s][1], { color: "var(--series-2)", opacity: 0.13 });
      }

      var pb = [], pa = [], pnb = [], pna = [];
      for (var k = 0; k < K; k++) {
        pb.push([t[k], yb[k]]);
        pa.push([t[k], ya[k]]);
        pnb.push([t[k], -yb[k]]);
        pna.push([t[k], -ya[k]]);
      }
      chart.line(pb, { color: "var(--series-1)", width: 2.4 });
      chart.line(pnb, { color: "var(--series-1)", width: 2.4 });
      chart.line(pa, { color: "var(--series-2)", width: 2.2 });
      chart.line(pna, { color: "var(--series-2)", width: 2.2 });
      chart.dots(pb, { color: "var(--series-1)", r: 3.2 });
      chart.dots(pnb, { color: "var(--series-1)", r: 3.2 });
      chart.dots(pa, { color: "var(--series-2)", r: 3.0 });
      chart.dots(pna, { color: "var(--series-2)", r: 3.0 });

      chart.label(0.04, yb[0], "拒绝 H0", { color: "var(--series-1)" });
      chart.label(0.04, -yb[0], "拒绝 H0", { color: "var(--series-1)", dy: 14 });
      var firstA = -1;
      for (var z = 0; z < K; z++) if (a[z] > 0) { firstA = z; break; }
      if (firstA >= 0) {
        chart.label(t[firstA] + 0.04, 0, "接受 H0", { color: "var(--series-2)" });
      }
      chart.label(0.55, 1.4, "继续", { color: "var(--ink-2)" });

      var e = p.EN;
      read.innerHTML = "<p><b>K = " + K + "，Δ = " + D.toFixed(2) + "</b>：" +
        "C1 = " + p.C1.toFixed(3) + "，C2 = " + p.C2.toFixed(3) +
        "，R = " + p.R.toFixed(3) + "，I_K = " + IK.toFixed(1) + "。</p>" +
        "<p>首次可接受 H0 的分析 $k^*$ = " + (firstA + 1) + "；" +
        "首末上界 " + yb[0].toFixed(2) + " → " + yb[K - 1].toFixed(2) +
        "，首末下界 " + ya[0].toFixed(2) + " → " + ya[K - 1].toFixed(2) + "。</p>" +
        "<p>期望样本量（固定样本的百分比）：θ=0 为 " + e[0].toFixed(1) +
        "%，θ=δ/2 为 " + e[1].toFixed(1) + "%，θ=δ 为 " + e[2].toFixed(1) + "%。" +
        (firstA === 0 ? "第一个分析就能接受 H0。" : "前 " + firstA + " 个分析的内楔为空（a_k≤0）。") +
        "</p>";
    }

    dEl.addEventListener("change", draw);
    kEl.addEventListener("change", draw);
    sEl.addEventListener("change", draw);
    draw();
  }
  (window.__viz = window.__viz || []).push(init);
})();
</script>
```

> **读图提示**：先把 $\Delta$ 从 $-0.5$ 调到 $0.25$。在 $K=5$ 时，$\Delta=-0.5$ 的内楔直到第 3 次分析才张开，$\Delta=0.25$ 在第 2 次就张开；代价是 $R_W$ 从 1.023 升到 1.199，最大样本量增加约 17%。再切到 S 尺度：$\Delta=0$ 的上边界是一条水平线，下边界斜向上，两条线在末次分析相交——这就是“得分尺度上的三角形”。

### 6.2.2 幂函数族内楔检验的性质

从表 6.1–6.3 可以读出三条规律。

**第一，内楔确实能在 $\theta=0$ 处省样本。** 对 $K=5$ 或 $10$、$\Delta=0$ 或 $0.25$ 的设计，$\theta=0$ 处的期望样本量约为固定样本的 70%–75%。功效 0.9 时，这种节省与 $\theta=\pm\delta$ 处的节省大致相当（表 6.2 的 $K=5,\Delta=0$：75.8% 对 74.1%）。原书据此建议：**任何双侧成组序贯检验都应考虑内楔。**

**第二，$\Delta$ 控制“最大样本量”与“期望样本量”的交换。** $\tilde R_W$ 随 $\Delta$ 增加：

- $\Delta=-0.5$：$R_W$ 最小（$K=5$ 时 1.023），最大样本量最接近固定样本；但内楔张开得晚，$\theta=0$ 处的节省较少（80.3%）。
- $\Delta=0$：$R_W=1.084$，$\theta=0$ 处 75.8%。
- $\Delta=0.25$：$R_W=1.199$，$\theta=0$ 处 71.4%，但最大样本量比固定样本多约 20%。

Pampallona–Tsiatis (1994) 没有考虑负 $\Delta$，本书补上，是为了给“最大样本量不能太高”的试验一个选择；上限停在 $0.25$，因为更高的 $\Delta$ 需要大幅增加最大样本量，而期望样本量的减少很少，有时甚至增加。

**第三，$K$ 增加，最大样本量上升、期望样本量下降。** 但超过 5 或 10 次分析后，额外收益很小。表 6.2 的 $\Delta=0$：$K=5$ 时 $R_W=1.084$、$\theta=0$ 处 75.8%；$K=10$ 时 $R_W=1.127$、71.6%；$K=20$ 时 $R_W=1.160$、69.9%。从 $K=5$ 到 $K=20$，多查看 15 次，$\theta=0$ 处的期望样本量从 75.8% 降到 69.9%（约 6 个百分点），但 $\tilde R_W$ 从 1.084 升到 1.160（最大样本量多约 7 个百分点）。

> **作者观点**：原书把“5 或 10 次分析”作为实用上限，不是数学限制。内楔的收益在早期分析最大；把分析次数堆到 20 次，边际收益递减，而监查成本、操作复杂性、跨中心数据清理的负担都在上升。

### 交互演示：图 6.3　内楔下的样本路径

```html
<div class="viz" data-viz>
  <div class="viz-head">
    <p class="viz-title">图 6.3　12 条模拟样本路径：原假设下“无效而停”与备择假设下“有效而停”</p>
    <p class="viz-sub">$K=5$、$\Delta=0$、$\alpha=0.05$、功效 0.90；边界取表 6.2 的 $b=(4.45,3.15,2.57,2.23,1.99)$、$a=(-1.59,-0.06,0.83,1.47,1.99)$。路径为教学模拟，不是原书数据。</p>
  </div>
  <div class="viz-body">
    <div class="viz-controls">
      <div class="ctl">
        <label for="v63-theta">真实效应</label>
        <select id="v63-theta">
          <option value="0" selected>θ = 0</option>
          <option value="1">θ = δ</option>
        </select>
      </div>
      <div class="ctl">
        <button type="button" id="v63-resample" class="btn">重新抽样</button>
      </div>
    </div>
    <div id="v63-chart"></div>
    <div class="viz-readout" id="v63-readout"></div>
    <div class="viz-legend">
      <span class="item"><span class="swatch" style="background:var(--series-1)"></span>拒绝 H0</span>
      <span class="item"><span class="swatch" style="background:var(--series-2)"></span>接受 H0</span>
      <span class="item"><span class="swatch" style="background:var(--line-strong)"></span>边界</span>
    </div>
  </div>
</div>
<script>
(function () {
  function init() {
    var host = document.getElementById("v63-chart");
    if (!host || !window.Sequential) return;
    var S = window.Sequential;
    var b = [4.450, 3.146, 2.569, 2.225, 1.990];
    var a = [-1.588, -0.055, 0.826, 1.470, 1.990];
    var thEl = document.getElementById("v63-theta");
    var btn = document.getElementById("v63-resample");
    var read = document.getElementById("v63-readout");
    var seed = 20261104;

    function draw(resample) {
      if (resample) seed += 1;
      var drift = thEl.value === "1" ? 3.375 : 0;
      var chart = new S.Chart(host, {
        height: 380,
        margin: { top: 16, right: 26, bottom: 46, left: 62 },
        xLabel: "分析 k",
        yLabel: "标准化统计量 Z",
        xDomain: [0.9, 5.1],
        yDomain: [-5, 5],
        xTicks: 5,
        yTicks: 5,
        xFormat: function (v) { return v.toFixed(0); },
        yFormat: function (v) { return v.toFixed(0); }
      });
      chart.setScales([0.9, 5.1], [-5, 5]).axes();

      var rng = S.mulberry32(seed);
      var paths = [], nrej = 0, nacc = 0, sumk = 0;
      for (var p = 0; p < 12; p++) {
        var B = 0, pts = [], stop = 5, decision = null;
        for (var k = 1; k <= 5; k++) {
          B += Math.sqrt(1 / 5) * S.rnorm(rng) + drift / 5;
          var Z = B / Math.sqrt(k / 5);
          pts.push([k, Z]);
          if (Math.abs(Z) >= b[k - 1]) { decision = "rej"; stop = k; break; }
          if (a[k - 1] > 0 && Math.abs(Z) < a[k - 1]) { decision = "acc"; stop = k; break; }
        }
        if (decision === null) {
          decision = Math.abs(pts[4][1]) >= b[4] ? "rej" : "acc";
          stop = 5;
        }
        if (decision === "rej") nrej++; else nacc++;
        sumk += stop;
        paths.push({ pts: pts, decision: decision, stop: stop });
      }

      for (var q = 0; q < paths.length; q++) {
        var col = paths[q].decision === "rej" ? "var(--series-1)" : "var(--series-2)";
        chart.line(paths[q].pts, { color: col, width: 1.2, opacity: 0.55 });
      }
      for (var q2 = 0; q2 < paths.length; q2++) {
        var end = paths[q2].pts[paths[q2].pts.length - 1];
        chart.dots([end], {
          color: paths[q2].decision === "rej" ? "var(--series-1)" : "var(--series-2)",
          r: 2.8
        });
      }

      chart.line([[1, b[0]], [2, b[1]], [3, b[2]], [4, b[3]], [5, b[4]]],
        { color: "var(--line-strong)", width: 2.2 });
      chart.line([[1, -b[0]], [2, -b[1]], [3, -b[2]], [4, -b[3]], [5, -b[4]]],
        { color: "var(--line-strong)", width: 2.2 });
      chart.line([[2, a[1]], [3, a[2]], [4, a[3]], [5, a[4]]],
        { color: "var(--line-strong)", width: 1.8, dash: "5 4" });
      chart.line([[2, -a[1]], [3, -a[2]], [4, -a[3]], [5, -a[4]]],
        { color: "var(--line-strong)", width: 1.8, dash: "5 4" });

      read.innerHTML = "<p><b>" + (drift === 0 ? "$\\theta=0$" : "$\\theta=\\delta$") +
        "</b>：12 条路径中拒绝 " + nrej + " 条、接受 " + nacc +
        " 条，平均停止在第 " + (sumk / 12).toFixed(1) + " 次分析。</p>" +
        "<p>理论期望样本量：固定样本的 " + (drift === 0 ? "75.8%" : "74.1%") +
        "（表 6.2，$K=5$、$\\Delta=0$）。原假设下多数路径从第 3 次分析起落入内楔；" +
        "备择假设下多数路径在末次或接近末次时越过上边界。12 条路径的样本比例波动很大，" +
        "只用于建立直觉，不能代替表中的精确计算；12 条路径的拒绝比例本身也会明显偏离 5%。</p>";
    }

    btn.addEventListener("click", function () { draw(true); });
    thEl.addEventListener("change", function () { draw(false); });
    draw(false);
  }
  (window.__viz = window.__viz || []).push(init);
})();
</script>
```

> **读图提示**：先在 $\theta=0$ 下点几次“重新抽样”。多数路径在第 3 次分析附近落进两条虚线之间（$|Z_3|<0.826$），颜色变绿；少数路径一路走到末次，仍可能因为 $|Z_5|<1.99$ 而接受 $H_0$，只有极少数越过红色上边界。再切到 $\theta=\delta$：路径整体向上漂移，末次附近大量越过 $b_5=1.99$，但仍有少量路径因抽样波动落进内楔。**同一套边界，两种真实效应对应两种完全不同的停止分布**——这正是期望样本量随 $\theta$ 变化的原因。

### 6.2.3 适应不相等的信息增量

幂函数族按等距信息设计。实际试验中，观测到的 $\mathcal I_k$ 常常偏离计划。与第 5 章一样，**不要把观测 $\mathcal I_k$ 代回 (6.2)**；而是把 (6.2) 改写成不显含 $\mathcal I_k$ 的形式：

\[
b_k=\tilde C_{W1}(K,\alpha,\beta,\Delta)\left(\frac{k}{K}\right)^{\Delta-1/2},
\tag{6.3}
\]

\[
a_k=
\{\tilde C_{W1}+\tilde C_{W2}\}\left(\frac{k}{K}\right)^{1/2}
-\tilde C_{W2}\left(\frac{k}{K}\right)^{\Delta-1/2}.
\]

这一定义自动给出 $a_K=b_K$：在 $k=K$ 时，$(K/K)^{1/2}=(K/K)^{\Delta-1/2}=1$，所以 $a_K=C_{W1}+C_{W2}-C_{W2}=C_{W1}=b_K$。然后把 (6.3) 当作**固定的 Z 边界**，套在观测到的 $Z_1,\ldots,Z_K$ 上。

由于 $Z_k$ 在 $\theta=0$ 下的联合分布只依赖观测 $\mathcal I_k$ 之间的比值：

- 若观测信息等距，I 类错误**恰好**为 $\alpha$；
- 若不等距，I 类错误只有细微波动；
- 功效主要取决于末次信息 $\mathcal I_K$，其次取决于早期间距。

表 6.4 的设定是：目标信息 $\mathcal I_k=(k/K)\mathcal I_{\max}$，其中 $\mathcal I_{\max}=\tilde R_W\mathcal I_{f,2}$；实际信息 $\mathcal I_k=\pi(k/K)^r\mathcal I_{\max}$。$\pi$ 控制末次信息的整体尺度，$r$ 控制间距。原书对 $\Delta=-0.5,0$、$K=2,5,10$、$\pi\in\{0.9,1,1.1\}$、$r\in\{0.8,1,1.25\}$ 做了全面计算。

节选（$K=5$）：

| $\Delta$ | $r$ | $\pi$ | 实际 I 类错误 | 实际功效 |
|---:|---:|---:|---:|---:|
| −0.5 | 0.80 | 0.90 | 0.051 | 0.872 |
| −0.5 | 1.00 | 1.00 | 0.050 | 0.900 |
| −0.5 | 1.25 | 1.10 | 0.049 | 0.919 |
| 0 | 0.80 | 0.90 | 0.050 | 0.878 |
| 0 | 1.00 | 1.00 | 0.050 | 0.900 |
| 0 | 1.25 | 1.10 | 0.049 | 0.911 |

三条结论：

1. **I 类错误几乎不动。** 全部格子的实际 I 类错误与 $0.05$ 的偏差都在 $0.001$ 以内。
2. **$\pi$ 决定功效。** $\pi=0.9$ 时功效在 $0.868$ 附近；原书指出，这接近用 $0.9$ 倍所需信息 $\mathcal I_{f,2}$ 做固定样本检验的功效（同样是 $0.868$）。$\pi=1.1$ 时信息多 10%，功效升到约 $0.925$。
3. **$r$ 的影响小。** 同样的 $\pi$，$r$ 从 0.8 变到 1.25，$K=5$ 时功效相差约 0.02–0.03。间距不是主要矛盾，总量才是。

> **教学补充：与第 5 章的分工。** 第 5 章的单侧检验用固定 Z 边界保护 $\alpha$，代价是功效随 $\mathcal I_K$ 漂移；本章的双侧内楔沿用同一思路，所以表 6.4 的结论与表 5.12 几乎平行。真正需要“精确保持 $\alpha$”的场合——查看时点由数据驱动、信息序列高度不可预测——应改用第 8 章的错误消耗。原书在 §6.2.3 末尾把这条接口指向 §8.2.5。

**等效性检验的优先级不同。** 在等效性检验中，我们希望证明 $\theta$ 接近 0；真正要控制的是“当 $\theta$ 与 0 的真实差达到临床显著量 $\delta$ 时，却错误地结论 $\theta=0$”的概率。因此，把 $H_0:\theta=0$ 的检验改到不可预测的信息水平时，首要任务是**保持在 $\theta=\pm\delta$ 处的功效**，而不是只在 $\theta=0$ 处守 $\alpha$。做法是对 $Z_k-\delta\sqrt{\mathcal I_k}$ 与 $Z_k+\delta\sqrt{\mathcal I_k}$ 应用“显著性水平”进路。第 7 章会展开。

### 6.2.4 方差未知时的内楔 $t$ 检验

考虑第 3.3 节的正态线性模型：参数向量 $\beta$，$\operatorname{Var}(\hat\beta^{(k)})=V_k\sigma^2$，$s_k^2$ 是基于 $n_k-p$ 个自由度的 $\sigma^2$ 无偏估计。检验

\[
H_0:c^T\beta=\gamma
\quad\text{对}\quad
H_A:c^T\beta\ne\gamma.
\]

若 $\sigma^2$ 已知，用

\[
Z_k=\frac{c^T\hat\beta^{(k)}-\gamma}{\sqrt{c^TV_kc\,\sigma^2}};
\]

若 $\sigma^2$ 未知，用

\[
T_k=\frac{c^T\hat\beta^{(k)}-\gamma}{\sqrt{c^TV_kc\,s_k^2}}.
\]

把 (6.1) 中的 $Z_k$ 换成 $T_k$，并为 $T_k$ 选择临界值，使它在 $H_0$ 下高于或低于每个边界点的**边际概率**与 Z 检验相同：

\[
\begin{aligned}
&\text{第 }k=1,\ldots,K-1\text{ 组之后：}\\
&\qquad |T_k|\ge t_{n_k-p,\,1-\Phi(b_k)} &&\text{停止，拒绝 }H_0;\\
&\qquad |T_k|<t_{n_k-p,\,1-\Phi(a_k)} &&\text{停止，接受 }H_0;\\
&\qquad \text{否则} &&\text{继续};\\
&\text{第 }K\text{ 组之后：}\\
&\qquad |T_K|\ge t_{n_K-p,\,1-\Phi(b_K)} &&\text{停止，拒绝 }H_0;\\
&\qquad |T_K|<t_{n_K-p,\,1-\Phi(a_K)} &&\text{停止，接受 }H_0.
\end{aligned}
\]

这里 $t_{\nu,q}$ 是自由度为 $\nu$ 的 $t$ 分布上 $q$ 尾点：$\Pr\{T>t_{\nu,q}\}=q$。注意当 $a_k<0$ 时，$1-\Phi(a_k)>0.5$，$t_{\nu,1-\Phi(a_k)}$ 是**负数**，$|T_k|<t_{\nu,\cdot}$ 为空——这与 Z 尺度上内楔为空完全一致。不要把 $t_{\nu,1-\Phi(a_k)}$ 误写成 $t_{\nu,1-\alpha/2}$。

**为什么能守住 $\alpha$。** 与第 5.6 节同样的论证：自由度较高时 $t$ 接近正态，成组序贯 $t$ 检验与 Z 检验几乎一样；自由度较低时，让每个边界点的边际尾概率与 Z 检验匹配，能在相当高的精度上保持整体 I 类错误。表 6.5 的实际 I 类错误在 $0.053$–$0.058$ 之间，目标 $0.05$，偏差比单侧情形更大，原因是双侧内楔在低自由度下有更多早期停止的机会。这不是方法错误，而是有限样本的代价。

**功效近似。** 与第 4.6 节、第 5.6 节类似，成组序贯 $t$ 检验的功效近似等于一个固定样本 $t$ 检验，但后者的信息是最大信息的 $1/\tilde R_W$ 倍：

\[
\Pr\left\{
T(n_K-p;\ \xi)\ge t_{n_K-p,\alpha/2}
\right\},
\qquad
\xi=\frac{\delta}{\sqrt{\tilde R_W\,c^TV_Kc\,\sigma^2}}.
\tag{6.4}
\]

当 $n_K-p$ 较大时，可用更粗糙的正态近似：

\[
\Phi\left(
\frac{\delta}{\sqrt{\tilde R_W\,c^TV_Kc\,\sigma^2}}
-\Phi^{-1}(1-\alpha/2)
\right).
\tag{6.5}
\]

表 6.5 节选（$\alpha=0.05$，功效目标 0.8）：

| $\Delta$ | $K$ | $\nu_K$ | 实际 I 类错误 | 实际功效 | 已知 $\sigma^2$ 的功效 |
|---:|---:|---:|---:|---:|---:|
| −0.5 | 3 | 7 | 0.055 | 0.819 | 0.905 |
| −0.5 | 3 | 13 | 0.053 | 0.812 | 0.858 |
| −0.5 | 5 | 13 | 0.055 | 0.818 | 0.858 |
| −0.5 | 5 | 23 | 0.053 | 0.809 | 0.833 |
| −0.5 | 8 | 22 | 0.054 | 0.813 | 0.834 |
| −0.5 | 8 | 38 | 0.053 | 0.807 | 0.820 |
| 0 | 3 | 7 | 0.058 | 0.820 | 0.905 |
| 0 | 3 | 13 | 0.054 | 0.813 | 0.858 |
| 0 | 5 | 13 | 0.058 | 0.821 | 0.858 |
| 0 | 5 | 23 | 0.055 | 0.812 | 0.833 |
| 0 | 8 | 22 | 0.056 | 0.816 | 0.834 |
| 0 | 8 | 38 | 0.054 | 0.809 | 0.820 |

（原书用 100 万次模拟；I 类错误标准误 0.0002，功效标准误 0.0004。）

表 6.5 的“已知 $\sigma^2$ 的功效”一列很有意思：在同样的信息量下，低自由度的 $t$ 检验只能达到 $0.809$–$0.821$，而方差已知的检验能达到 $0.833$–$0.905$。这就是“用 $s_k^2$ 估计 $\sigma^2$”的代价；自由度越低，代价越大。

### 6.2.5 示例：两种治疗的比较

回到平行两治疗比较。设

\[
X_{Ai}\sim N(\mu_A,\sigma^2),
\qquad
X_{Bi}\sim N(\mu_B,\sigma^2),
\qquad i=1,2,\ldots,
\]

要检验 $H_0:\mu_A=\mu_B$ 对双侧 $H_A:\mu_A\ne\mu_B$，用 $K=5$、$\Delta=0.25$ 的内楔检验，$\alpha=0.05$，希望在 $|\mu_A-\mu_B|=0.6$ 处功效约 $0.95$。设每组每种治疗 $m$ 人，第 $k$ 次分析时每组的累计人数为 $mk$。检验统计量为

\[
T_k=
\frac{\sum_{i=1}^{mk}X_{Ai}-\sum_{i=1}^{mk}X_{Bi}}
{\sqrt{2mk\,s_k^2}},
\qquad
s_k^2=
\frac{\sum_{i=1}^{mk}(X_{Ai}-\bar X_A^{(k)})^2
+\sum_{i=1}^{mk}(X_{Bi}-\bar X_B^{(k)})^2}
{2(mk-1)}.
\]

由表 6.3，

\[
\tilde C_{W1}(5,0.05,0.05,0.25)=2.088,
\quad
\tilde C_{W2}(5,0.05,0.05,0.25)=1.799,
\quad
\tilde R_W(5,0.05,0.05,0.25)=1.163.
\]

于是

\[
b_k=2.088\left(\frac{k}{5}\right)^{-0.25},
\qquad
a_k=(2.088+1.799)\left(\frac{k}{5}\right)^{0.5}
-1.799\left(\frac{k}{5}\right)^{-0.25}.
\]

数值为

\[
b=(3.122,\ 2.626,\ 2.372,\ 2.208,\ 2.088),
\]

\[
a=(-0.952,\ 0.196,\ 0.967,\ 1.574,\ 2.088).
\]

第一次分析 $a_1<0$，没有接受 $H_0$ 的机会；从第二次分析起内楔张开。

**样本量。** 若 $\sigma^2=1.0$ 已知，五组方差已知内楔检验需要

\[
\mathcal I_K
=
1.163\times
\frac{\{\Phi^{-1}(0.975)+\Phi^{-1}(0.95)\}^2}{0.6^2}
=
41.98.
\]

五组、每组 $m$ 人给出的 $\mu_A-\mu_B$ 估计方差为 $2\sigma^2/(5m)$，信息为 $5m/(2\sigma^2)$。令其等于 $41.98$（$\sigma^2=1.0$）：

\[
\frac{5m}{2}=41.98
\quad\Longrightarrow\quad
m=16.79.
\]

向上取整 $m=17$。此时式 (6.4) 在 $|\mu_A-\mu_B|=0.6$、$\sigma^2=1.0$ 处给出

\[
\nu=2(5\times17)-2=168,
\qquad
\xi=\frac{0.6}{\sqrt{1.163\times2/85}}=3.627,
\]

\[
\Pr\{T(168;3.627)\ge t_{168,0.975}\}=0.9501.
\]

20 万次模拟给出 I 类错误 $0.0503$、功效 $0.9509$，与原书 100 万次模拟的 $0.051$ 与 $0.951$ 一致。

**如果 $\sigma^2$ 可能高达 1.4。** 同样的计算给出

\[
m=\frac{2\times1.4\times41.98}{5}=23.5,
\]

取 $m=24$。此时 $\nu=238$，$\xi=3.642$，式 (6.4) 给出 $0.9523$；模拟为 I 类错误 $0.0510$、功效 $0.9528$。原书报 $0.953$。

> **教学补充：为什么用 $\sigma^2$ 的上界。** 功效条件是在真实 $\sigma^2$ 处评估的。若设计时用预测值 $1.0$，而真实 $\sigma^2=1.4$，信息量会按 $1/1.4$ 缩水，功效随之下降。用上界 $1.4$ 计算样本量，等于为“最不利的合理情形”买保险；代价是每组多 7 人（$24-17$），总量多 70 人。原书没有规定必须用上界，但明确说：若希望“实际满足功效条件”更有把握，就应这样做。

---

## 6.3 Whitehead 的双重三角检验

### 6.3.1 构造

Sobel & Wald (1949) 提出：把两个单侧序贯概率比检验组合起来，可以得到一个通过提前停止来接受 $H_0$ 的双侧检验。Whitehead & Stratton (1983) 与 Whitehead (1997, §4.7) 把这一技术用于两个三角检验，得到**双重三角检验**（double triangular test）。

设 $Z_1,\ldots,Z_K$ 服从典范联合分布。我们要检验 $H_0:\theta=0$，I 类错误 $\alpha$，在 $\theta=\pm\delta$ 处功效 $1-\beta$。双重三角检验由两个 Whitehead 单侧三角边界组成：

- 第一个检验 $\theta=0$ 对 $\theta>0$，I 类错误 $\alpha/2$，在 $\theta=\delta$ 处功效 $1-\beta$；
- 第二个检验 $\theta=0$ 对 $\theta<0$，I 类错误 $\alpha/2$，在 $\theta=-\delta$ 处功效 $1-\beta$。

抽样一直继续到**两个检验都得出结论**；若任一检验拒绝 $\theta=0$，则拒绝 $H_0$；否则接受 $H_0$。

用得分统计量 $S_k=Z_k\sqrt{\mathcal I_k}$ 描述最自然。对等距信息，检验 $\theta=0$ 对 $\theta>0$ 的上、下边界为

\[
d_k=
\frac{2}{\tilde\delta}\log\frac1\alpha
-0.583\sqrt{\frac{\mathcal I_{\max}}{K}}
+\frac{\tilde\delta}{4}\frac{k}{K}\mathcal I_{\max},
\tag{6.6}
\]

\[
c_k=
-\frac{2}{\tilde\delta}\log\frac1\alpha
+0.583\sqrt{\frac{\mathcal I_{\max}}{K}}
+\frac{3\tilde\delta}{4}\frac{k}{K}\mathcal I_{\max},
\tag{6.7}
\]

其中

\[
\tilde\delta=
\frac{2\Phi^{-1}(1-\alpha/2)\,\delta}
{\Phi^{-1}(1-\alpha/2)+\Phi^{-1}(1-\beta)},
\]

\[
\mathcal I_{\max}
=
\left[
\sqrt{\frac{4(0.583)^2}{K}+8\log\frac1\alpha}
-\frac{2(0.583)}{\sqrt K}
\right]^2
\frac1{\tilde\delta^2}.
\]

检验 $\theta=0$ 对 $\theta<0$ 的上、下边界分别是 $c_k'=-c_k$ 与 $d_k'=-d_k$。把两个检验按指定方式组合，得到停止规则：

\[
\begin{aligned}
&\text{第 }k=1,\ldots,K-1\text{ 组之后：}\\
&\qquad |S_k|\ge d_k &&\text{停止，拒绝 }H_0;\\
&\qquad S_j\le c_j\text{ 对某个 }j\le k
\ \text{且}\
S_j\ge -c_j\text{ 对某个 }j\le k
&&\text{停止，接受 }H_0;\\
&\qquad \text{否则} &&\text{继续};\\
&\text{第 }K\text{ 组之后：}\\
&\qquad |S_K|\ge d_K &&\text{停止，拒绝 }H_0;\\
&\qquad \text{否则} &&\text{停止，接受 }H_0.
\end{aligned}
\tag{6.8}
\]

> **为什么是 $\log(1/\alpha)$ 而不是 $\log(1/(2\alpha))$？** 每个单侧检验的水平是 $\alpha/2$。Whitehead 单侧三角边界的一般形式用 $\log\{1/(2\alpha_{\text{one-sided}})\}$；代入 $\alpha_{\text{one-sided}}=\alpha/2$，得到 $\log(1/\alpha)$。同理，$8\log(1/\alpha)$ 来自 $8\log\{1/(2\alpha_{\text{one-sided}})\}$。这不是把总 $\alpha$ 当成单侧 $\alpha$，而是两个 $\alpha/2$ 正好合成 $\alpha$。

对更一般的信息序列，把 (6.6)–(6.7) 第二项的 $\mathcal I_{\max}/K$ 换成 $\mathcal I_k-\mathcal I_{k-1}$，第三项的 $(k/K)\mathcal I_{\max}$ 换成 $\mathcal I_k$。规则 (6.8) 一直定义到某个阶段 $K$ 使 $c_K\ge d_K$；与第 5.7.3 节的建议一致，在最终阶段若 $|S_K|\ge d_K$ 则拒绝，否则接受。

> **规则 (6.8) 的接受条件不是 $|S_k|<c_k$。** 它要求**两个单侧检验都曾经越过各自的内边界**：$S_j\le c_j$（正侧检验接受）与 $S_j\ge -c_j$（负侧检验接受），可以发生在不同的分析 $j$。当 $c_k<0$ 时，这两个条件落在两条尾巴上，不能在同一个 $k$ 同时满足；当 $c_k>0$ 时，中间区域 $|S_k|\le c_k$ 可以同时满足两者。把双重三角检验简化成“$|S_k|<c_k$ 就停”会改变运行特性，尤其是早期。

### 交互演示：图 6.2　幂函数族内楔与双重三角检验

```html
<div class="viz" data-viz>
  <div class="viz-head">
    <p class="viz-title">图 6.2　两种内楔检验的边界比较（K=5，S 尺度）</p>
    <p class="viz-sub">$\alpha=0.05$、功效 0.90、$\delta=0.2$。实线为 Whitehead 双重三角检验，虚线为 $\Delta=0$ 的幂函数族。切换“修正规则”看忽略早期内边界后的边界。数据由式 (6.6)–(6.7) 与表 6.2 计算，非原书图片。</p>
  </div>
  <div class="viz-body">
    <div class="viz-controls">
      <div class="ctl">
        <label for="v62-rule">双重三角规则</label>
        <select id="v62-rule">
          <option value="orig" selected>原规则（Sobel–Wald）</option>
          <option value="mod">修正：忽略早期内边界</option>
        </select>
      </div>
    </div>
    <div id="v62-chart"></div>
    <div class="viz-readout" id="v62-readout"></div>
    <div class="viz-legend">
      <span class="item"><span class="swatch" style="background:var(--series-1)"></span>双重三角：拒绝界 d_k</span>
      <span class="item"><span class="swatch" style="background:var(--series-2)"></span>双重三角：内边界 c_k</span>
      <span class="item"><span class="swatch" style="background:var(--series-3)"></span>幂函数族 Δ=0</span>
    </div>
  </div>
</div>
<script>
(function () {
  function init() {
    var host = document.getElementById("v62-chart");
    if (!host || !window.Sequential) return;
    var S = window.Sequential;
    var K = 5;
    var d = [24.03, 28.04, 32.04, 36.05, 40.06];
    var c = [-8.01, 4.01, 16.02, 28.04, 40.06];
    var pfU = [33.58, 33.58, 33.58, 33.58, 33.58];
    var pfL = [-11.98, -0.59, 10.80, 22.19, 33.58];
    var t = [0.2, 0.4, 0.6, 0.8, 1.0];
    var rEl = document.getElementById("v62-rule");
    var read = document.getElementById("v62-readout");

    function draw() {
      var mod = rEl.value === "mod";
      var cEff = c.map(function (v) { return Math.max(v, 0); });
      var y0 = -44, y1 = 46;
      var chart = new S.Chart(host, {
        height: 360,
        margin: { top: 18, right: 26, bottom: 48, left: 72 },
        xLabel: "分析 k",
        yLabel: "得分统计量 S_k",
        xDomain: [0.8, 5.2],
        yDomain: [y0, y1],
        xTicks: 5,
        yTicks: 6,
        xFormat: function (v) { return v.toFixed(0); },
        yFormat: function (v) { return v.toFixed(0); }
      });
      chart.setScales([0.8, 5.2], [y0, y1]).axes();

      function pts(arr) {
        var out = [];
        for (var i = 0; i < K; i++) out.push([i + 1, arr[i]]);
        return out;
      }
      chart.line(pts(pfU), { color: "var(--series-3)", width: 2.0, dash: "6 5" });
      chart.line(pts(pfL), { color: "var(--series-3)", width: 2.0, dash: "6 5" });
      chart.line(pts(d), { color: "var(--series-1)", width: 2.6 });
      chart.line(pts(d.map(function (v) { return -v; })), { color: "var(--series-1)", width: 2.6 });
      chart.line(pts(mod ? cEff : c), { color: "var(--series-2)", width: 2.3 });
      chart.line(pts((mod ? cEff : c).map(function (v) { return -v; })), { color: "var(--series-2)", width: 2.3 });
      chart.dots(pts(d), { color: "var(--series-1)", r: 3.2 });
      chart.dots(pts(d.map(function (v) { return -v; })), { color: "var(--series-1)", r: 3.2 });
      chart.dots(pts(mod ? cEff : c), { color: "var(--series-2)", r: 3.0 });
      chart.dots(pts((mod ? cEff : c).map(function (v) { return -v; })), { color: "var(--series-2)", r: 3.0 });

      chart.label(1.10, 36.5, "拒绝 H0", { color: "var(--series-1)" });
      chart.label(4.05, 0, "接受 H0", { color: "var(--series-2)" });
      chart.label(2.4, 15, "继续", { color: "var(--ink-2)" });

      read.innerHTML = "<p><b>双重三角：</b>$\\tilde\\delta=0.2419$，$I_{\\max}=331.23$，" +
        "$R_{DT}=1.261$；幂函数族 $\\Delta=0$ 的 $I_K=284.75$。</p>" +
        "<p>原规则的实际 I 类错误约 0.051、功效约 0.902（表 6.6）。" +
        (mod
          ? "修正后，早期 $c_k<0$ 的内边界被忽略，接受只可能在 $c_k>0$ 之后发生；原书对 $K=3$ 报告 I 类错误从 0.052 升到 0.053，功效最多增加 0.009。"
          : " $c_k<0$ 时，两个接受条件落在两条尾巴上；$c_k>0$ 时，中间区域才同时满足两侧。") +
        "</p>";
    }
    rEl.addEventListener("change", draw);
    draw();
  }
  (window.__viz = window.__viz || []).push(init);
})();
</script>
```

> **读图提示**：先看实线 $d_k$ 与虚线 $c_k$。双重三角的拒绝边界 $d_k$ 比幂函数族的上边界高（末次 40.06 对 33.58），这正是 $R_{DT}=1.261>1.084$ 的来源——最大样本量更大。再看 $c_k$：它在第一次分析是负的（$-8.01$），第二次才转正（$4.01$）。在 $c_k<0$ 时，“接受 $H_0$”不是中间区域，而是两条尾巴同时被越过；这就是规则 (6.8) 与“$|S_k|<c_k$”的差别。

### 6.3.2 性质与比较

表 6.6 给出等距信息、边界在末次分析相接时的双重三角检验性质。Sobel–Wald 构造保证 I 类错误**不超过**两个单侧检验之和，且在 $\theta=\pm\delta$ 处的功效至少等于相应单侧检验的功效。因此，表 6.6 前两列的微小偏差只来自原始单侧三角检验的近似。

节选（功效 0.9）：

| $K$ | I 类错误 | $\theta=\delta$ 处功效 | $R_{DT}$ | $E[N]\%$ at $0$ | at $\delta/2$ | at $\delta$ |
|---:|---:|---:|---:|---:|---:|---:|
| 1 | 0.053 | 0.897 | 0.973 | 97.3 | 97.3 | 97.3 |
| 2 | 0.053 | 0.899 | 1.115 | 80.1 | 86.3 | 76.2 |
| 3 | 0.052 | 0.901 | 1.186 | 84.3 | 87.8 | 72.4 |
| 4 | 0.051 | 0.902 | 1.230 | 75.9 | 82.7 | 69.8 |
| 5 | 0.051 | 0.902 | 1.261 | 74.2 | 81.2 | 68.2 |
| 10 | 0.050 | 0.902 | 1.342 | 71.1 | 78.4 | 64.8 |
| 15 | 0.050 | 0.902 | 1.379 | 70.1 | 77.4 | 63.6 |
| 20 | 0.050 | 0.902 | 1.402 | 69.2 | 76.7 | 63.0 |

$R_{DT}(K,\alpha,\beta)$ 是最大信息量与固定样本信息量 $\mathcal I_{f,2}$ 的比值。$K=1$ 时 $R_{DT}=0.973$，看起来小于 1；这是因为双重三角检验在 $K=1$ 时用 $d_1=c_1$ 的连续边界近似固定样本检验，$\mathcal I_1$ 与“错误概率恰好为 $\alpha,\beta$ 的固定样本信息量”并不完全相等。原书说“仍然相当接近”，并把它视为 Whitehead–Stratton 离散化方案稳健性的证据。

**与幂函数族的比较。** 原书给出三条结论：

1. 功效 0.8 时，双重三角的最大样本量与 $\Delta=0.25$ 的幂函数族相近；功效 0.9 与 0.95 时更高。
2. 除少数只做两次分析的情形外，$\Delta=0.25$ 的幂函数族在 $\theta$ 的整个范围内给出更低或大致相等的期望样本量（功效 0.8、0.9）。
3. 功效 0.95 时，两者的期望样本量相似，但幂函数族的最大样本量更低。

图 6.2 的具体数字：$K=5$、$\alpha=0.05$、功效 0.9、$\delta=0.2$ 时，

\[
\tilde\delta=\frac{2\times1.960\times0.2}{1.960+1.282}=0.2418,
\]

\[
\mathcal I_{\max}=R_{DT}(5,0.05,0.1)\,\mathcal I_{f,2}
=1.261\times262.76=331.3,
\]

而幂函数族 $\Delta=0$ 的

\[
\mathcal I_K=\tilde R_W(5,0.05,0.1,0)\,\mathcal I_{f,2}
=1.084\times262.76=284.8.
\]

双重三角多出约 16% 的最大信息量，换来的是不需要事先选定 $\Delta$、边界由两个单侧三角检验自动拼出。

> **作者观点**：原书并没有说双重三角“更好”或“更差”，而是把它作为一条不同的构造路线：它的边界有明确的单侧检验解释，I 类错误由 Sobel–Wald 不等式保证；代价是最大样本量通常更高，而且停止规则有 §6.3.3 的充分统计量问题。若试验的主要约束是最大样本量，幂函数族更直接；若团队更熟悉 Whitehead 三角检验、希望用两个单侧边界的语言沟通，双重三角是一个可辩护的选择。

### 6.3.3 充分统计量问题与修正

Sobel–Wald 构造有一个不寻常的性质：**停止规则不是 $\theta$ 的充分统计量的函数。**

设想 $Z_k$ 落在“$\theta=0$ 对 $\theta>0$”单侧检验的下边界之下，但仍在“$\theta=0$ 对 $\theta<0$”检验的继续域内。按规则 (6.8)，如果之前已经越过负侧检验的上边界，即存在 $j<k$ 使 $Z_j\ge -c_j$，那么在第 $k$ 次分析会因接受 $H_0$ 而停止。可是，给定 $Z_k$ 的值，$Z_1,\ldots,Z_{k-1}$ 的条件分布**不依赖 $\theta$**；因此很难解释：为什么在已知 $Z_k$ 之后，结论还要依赖更早的 $Z_j$？

这不是说规则错了——Sobel–Wald 的 I 类错误与功效保证仍然成立——而是说它不符合“用充分统计量做推断”的常规。原书建议一个简化：

- 在 $c_k$ 变为正数之前，**忽略内边界**；
- 当 $c_k>0$ 后，在第 $k$ 次分析若 $-c_k\le S_k\le c_k$，停止并接受 $H_0$。

这样，检验在 $Z$ 尺度上的形式与 (6.1) 完全相同：内楔是中间区域，接受只依赖当前的 $S_k$。计算表明，这一修改对 I 类错误几乎没有影响：表 6.6 中唯一的变化是 $K=3$ 时从 $0.052$ 升到 $0.053$。功效有小幅增加，最大增幅分别为 $K=3$、功效 0.8/0.9/0.95 时的 $0.009$、$0.007$、$0.005$。

> **教学补充：为什么修正后功效会升。** 原规则在 $c_k<0$ 时也可能因为“两条尾巴都曾越过”而接受 $H_0$；这些路径中有一些其实后续会拒绝 $H_0$。忽略早期内边界，等于让这些路径继续，从而多出一些拒绝的机会。代价是 I 类错误略升，但幅度很小。原书用“充分统计量的理论依据”支持这一修改；从实践看，它也更容易向监查委员会解释：看当前数据，不看历史路径。

---

## 案例：一项“无效即停”的四组设计（教学构造）

> 本案例的数据与情景为教学构造，不是原书数据。

某平行两治疗试验，主要终点为连续变量，假定 $\sigma=1.0$。临床有意义的最小差异为 $\delta=0.5$，双侧 $\alpha=0.05$，目标功效 $0.90$。计划 $K=4$ 次分析，采用 $\Delta=0$ 的幂函数族内楔检验。由表 6.2，$K=4,\Delta=0$ 的常数为

\[
\tilde C_{W1}=1.979,\qquad
\tilde C_{W2}=1.381,\qquad
\tilde R_W=1.075.
\]

### 问题与解答

**问题 1：固定样本需要多少信息量与样本量？**

\[
\mathcal I_{f,2}
=
\frac{(1.960+1.282)^2}{0.5^2}
=
42.03.
\]

每臂固定样本量

\[
n_f=2\sigma^2\mathcal I_{f,2}
=2\times1.0\times42.03
=84.06,
\]

取 $85$ 人/臂，总样本 $170$。

**问题 2：内楔设计的最大信息量与最大样本量是多少？**

\[
\mathcal I_K=\tilde R_W\mathcal I_{f,2}
=1.075\times42.03=45.18.
\]

每臂最大样本量

\[
n_{\max}=2\sigma^2\mathcal I_K
=2\times45.18=90.36,
\]

四组、每组约 $23$ 人/臂，取 $92$ 人/臂（$23\times4$），总样本 $184$。按未取整的信息量算，最大样本量比固定样本多约 $6.3$ 人/臂（$7.5\%$）；取整后为 $92$ 对 $85$，多 $7$ 人/臂。

**问题 3：写出四次分析的边界。**

\[
b_k=1.979\left(\frac{k}{4}\right)^{-1/2},
\qquad
a_k=(1.979+1.381)\left(\frac{k}{4}\right)^{1/2}
-1.381\left(\frac{k}{4}\right)^{-1/2}.
\]

数值为

\[
b=(3.958,\ 2.799,\ 2.285,\ 1.979),
\]

\[
a=(-1.082,\ 0.423,\ 1.315,\ 1.979).
\]

**问题 4：第一次分析能接受 $H_0$ 吗？**

不能。$a_1=-1.082<0$，内楔为空。第一次分析只能拒绝 $H_0$（若 $|Z_1|\ge3.958$）或继续。从第二次分析起 $a_2=0.423>0$，若 $|Z_2|<0.423$，可以接受 $H_0$。

**问题 5：$\theta=0$、$\delta/2$、$\delta$ 处的期望样本量是多少？**

表 6.2 的百分比为 $75.8\%$、$83.6\%$、$76.0\%$。乘以固定样本 $84.06$ 人/臂：

\[
E[N]_{\theta=0}=0.758\times84.06=63.7,
\]

\[
E[N]_{\theta=\delta/2}=0.836\times84.06=70.3,
\]

\[
E[N]_{\theta=\delta}=0.760\times84.06=63.9.
\]

总样本约为 $127$、$141$、$128$ 人。与固定样本 $170$ 人相比，原假设下平均少收约 $43$ 人。

**问题 6：如果监查委员会越过内楔后仍继续，会怎样？**

本讲的精确递推给出：严格遵循内楔时 I 类错误 $0.0499$；完全忽略内楔、只保留上边界时，I 类错误升到 $0.0560$，功效升到 $0.9208$。相对膨胀约 $12\%$。这不是舍入误差，而是“把约束性规则当指导”的代价。若设计要在实践中允许“越过内楔后继续”，上边界必须按非约束性规则重新校准（第 5 章 §5.3 的单侧版本；双侧内楔的错误消耗版本见 §8.2.5）。

---

## 练习

<div class="exercise">
<div class="ex-num">练习 6.1　$a_K=b_K$ 的代数</div>
<p>由 (6.2) 出发，证明在 $k=K$ 时 $a_K=b_K$，并说明这个等式为什么保证试验一定终止。</p>
<details><summary>展开答案</summary>
<div><p>在 $k=K$ 时，$(K/K)^{\Delta-1/2}=1$，且 $\delta\sqrt{\mathcal I_K}=\tilde C_{W1}+\tilde C_{W2}$。于是 $a_K=(\tilde C_{W1}+\tilde C_{W2})-\tilde C_{W2}=\tilde C_{W1}=b_K$。第 $K$ 次分析时 $|Z_K|\ge b_K$ 拒绝，$|Z_K|<b_K$ 接受，两者覆盖全实数轴，所以一定终止。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 6.2　固定样本是 $K=1$ 的特例</div>
<p>令 $K=1$，写出 $\tilde C_{W1}$、$\tilde C_{W2}$、$\tilde R_W$，并说明它们分别等于固定样本双侧检验的哪个量。</p>
<details><summary>展开答案</summary>
<div><p>由表 6.1–6.3 的 $K=1$ 行：$\tilde C_{W1}=\Phi^{-1}(1-\alpha/2)$，$\tilde C_{W2}=\Phi^{-1}(1-\beta)$，$\tilde R_W=1$。因为 $\mathcal I_K=\mathcal I_{f,2}$，边界 $b_1=a_1=\Phi^{-1}(1-\alpha/2)$，正是固定样本双侧检验的临界值。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 6.3　手算 $K=5$、$\Delta=0$ 的边界</div>
<p>用表 6.2 的 $\tilde C_{W1}=1.990$、$\tilde C_{W2}=1.385$，计算 $b_k$ 与 $a_k$（$k=1,\ldots,5$），验证 $a_2<0<a_3$，并说明 $k^*=3$。</p>
<details><summary>展开答案</summary>
<div><p>$b_k=1.990(k/5)^{-1/2}=(4.450,3.146,2.569,2.225,1.990)$。$a_k=3.375(k/5)^{1/2}-1.385(k/5)^{-1/2}=(-1.588,-0.055,0.826,1.470,1.990)$。$a_2=-0.055<0$，$a_3=0.826>0$，所以前两次分析的内楔为空，第一次可接受 $H_0$ 的是第 3 次，$k^*=3$。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 6.4　负的 $a_k$ 意味着什么</div>
<p>有人说：“$a_k$ 是负数时，$|Z_k|<a_k$ 仍然是一个区间，只是方向反了。”这句话错在哪里？如果错误地按 $|Z_k|<|a_k|$ 执行，会有什么后果？</p>
<details><summary>展开答案</summary>
<div><p>$|Z_k|<a_k$ 在 $a_k<0$ 时是空集，不是“方向反了”的区间。若误用 $|Z_k|<|a_k|$，会在早期把大量本应继续的路径判为接受 $H_0$，严重抬高“错误接受”的概率、压低功效，并破坏 I 类错误/功效的校准。正确做法是把负 $a_k$ 视为“该次分析没有接受机会”。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 6.5　把百分比换成绝对样本量</div>
<p>表 6.2 中 $K=10$、$\Delta=0$ 的 $E[N]\%$ 在 $\theta=0$ 处为 $71.6\%$，$\tilde R_W=1.127$。若固定样本为每臂 $100$ 人，求最大样本量与 $\theta=0$ 处的期望样本量。</p>
<details><summary>展开答案</summary>
<div><p>最大样本量 $=1.127\times100=112.7$，取 $113$ 人/臂。$\theta=0$ 处 $E[N]=0.716\times100=71.6$ 人/臂。注意百分比是相对**固定样本**，不是相对最大样本；不要用 $0.716\times112.7$。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 6.6　信息不足时的功效</div>
<p>$K=5$、$\Delta=0$、$\alpha=0.05$、目标功效 $0.9$。实际末次信息只有计划的 $90\%$（$\pi=0.9$），间距仍等距（$r=1$）。用表 6.4 说明实际功效大约是多少，并解释为什么它接近“用 $0.9\mathcal I_{f,2}$ 做固定样本检验”的功效。</p>
<details><summary>展开答案</summary>
<div><p>表 6.4 给出 $0.868$。$\pi=0.9$ 时实际末次信息是 $0.9\mathcal I_{\max}=0.976\mathcal I_{f,2}$；单看信息量，固定样本检验应有约 $0.893$ 的功效。但内楔边界在备择假设下也会让一部分路径提前接受 $H_0$，实际功效因此降到 $0.868$。原书把这 $0.868$ 与「用 $0.9\mathcal I_{f,2}$ 的固定样本检验」作粗略对照，是经验基准，不是严格的代数等价（教学补充）。间距 $r$ 的影响较小：$K=5,\Delta=0,\pi=0.9$ 时 $r=1$ 为 $0.868$、$r=0.8$ 为 $0.878$。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 6.7　$t$ 检验的自由度与非中心参数</div>
<p>§6.2.5 的例子中，$K=5$、$m=17$、$\sigma^2=1.0$、$\delta=0.6$、$\tilde R_W=1.163$。计算 $n_K-p$、$\xi$，并用式 (6.4) 说明功效约为 $0.95$。</p>
<details><summary>展开答案</summary>
<div><p>每组每种治疗 $m=17$，第 5 次分析共 $5m=85$ 人/臂，$n_K=170$，$p=2$，$\nu_K=168$。$\operatorname{Var}(\hat\mu_A-\hat\mu_B)=2\sigma^2/(5m)=2/85$。$\xi=0.6/\sqrt{1.163\times2/85}=3.627$。式 (6.4) 为 $\Pr\{T(168;3.627)\ge t_{168,0.975}\}=0.9501$。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 6.8　双重三角的 $\tilde\delta$ 与 $\mathcal I_{\max}$</div>
<p>$K=5$、$\alpha=0.05$、功效 $0.9$、$\delta=0.2$。计算 $\tilde\delta$ 与 $\mathcal I_{\max}$，并验证 $R_{DT}=1.261$。</p>
<details><summary>展开答案</summary>
<div><p>$\tilde\delta=2(1.960)(0.2)/(1.960+1.282)=0.2418$。$\mathcal I_{\max}=[\sqrt{4(0.583)^2/5+8\log(1/0.05)}-2(0.583)/\sqrt5]^2/0.2418^2=331.2$。$\mathcal I_{f,2}=262.76$，所以 $R_{DT}=331.2/262.76=1.261$。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 6.9　为什么接受条件不是 $|S_k|<c_k$</div>
<p>用规则 (6.8) 解释：当 $c_k<0$ 时，为什么“$S_j\le c_j$ 且 $S_j\ge -c_j$”不能在同一个 $j$ 同时成立？当 $c_k>0$ 时呢？</p>
<details><summary>展开答案</summary>
<div><p>$c_k<0$ 时，$c_k<0<-c_k$，条件 $S_j\le c_j$ 落在左尾，$S_j\ge -c_j$ 落在右尾，二者互斥，只能在不同分析 $j$ 分别发生。$c_k>0$ 时，$-c_k<c_k$，中间区间 $[-c_k,c_k]$ 同时满足两个条件，所以一个分析就可以让两个单侧检验都接受。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 6.10　充分统计量批评与修正</div>
<p>构造一个样本路径：原双重三角规则在第 $k$ 次分析接受 $H_0$，但修正规则继续。说明两条规则分别用了哪些历史信息，以及为什么原书推荐修正。</p>
<details><summary>展开答案</summary>
<div><p>例如 $c_1<0<c_2$，路径在 $j=1$ 时 $S_1\le c_1$（正侧检验接受），在 $k=2$ 时 $S_2\ge -c_2$（负侧检验接受），且 $|S_2|<d_2$。原规则看到两个条件都曾满足，在第 2 次分析接受 $H_0$。修正规则在 $c_1<0$ 时忽略内边界，所以 $j=1$ 的 $S_1\le c_1$ 不计；第 2 次分析 $c_2>0$，但 $S_2\ge -c_2$ 不一定满足 $|S_2|\le c_2$，于是继续。原规则依赖 $S_1$ 的历史，而给定 $S_2$ 时 $S_1$ 的条件分布不依赖 $\theta$；修正规则只看当前 $S_2$，符合充分统计量的推断原则。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 6.11　忽略内楔的代价</div>
<p>案例的四组设计（$K=4$、$\Delta=0$、$\alpha=0.05$、功效 $0.9$）中，若完全忽略内楔，只保留上边界，I 类错误从 $0.0499$ 升到 $0.0560$。请解释这个方向的膨胀，并说明若要把“越过内楔后继续”写进方案，应怎样重新校准。</p>
<details><summary>展开答案</summary>
<div><p>上边界 $b_k$ 是按“越过内楔就停”校准的；一些本来会被内楔提前截断、永远不会到达后期上边界的路径，在忽略内楔后重新获得越过上边界的机会，所以总 I 类错误上升。若方案要允许继续，应把内楔当作**非约束性**规则：只用上边界单独满足 $\Pr_{\theta=0}(\cup\{|Z_k|\ge b_k\})=\alpha$，这会得到更高的 $b_k$（第 5 章单侧版本见 §5.3；双侧内楔的错误消耗版本见 §8.2.5）。</p></div>
</details>
</div>

---

## 英汉术语

| 中文 | English | 说明 |
|---|---|---|
| 内楔 | inner wedge | 继续域内部、用于提前接受 $H_0$ 的区域 $\{|Z_k|<a_k\}$ |
| 提前停止以接受原假设 | early stopping to accept $H_0$ | 因无效而提前终止，不是因有效 |
| 有效性边界 | efficacy boundary | 上边界 $b_k$，越过则拒绝 $H_0$ |
| 无效边界 | futility boundary | 下边界 $a_k$，越过则接受 $H_0$ |
| 约束性 | binding | 设计假定越过边界一定停止 |
| 非约束性 | non-binding | 越过边界后仍可能继续，上边界需单独校准 |
| 幂函数族 | power family | 边界按 $(k/K)^{\Delta-1/2}$ 取值的一族检验 |
| 形状参数 | shape parameter | $\Delta$，控制边界张开的速度 |
| 最大信息量 | maximum information | $\mathcal I_K$ 或 $\mathcal I_{\max}$ |
| 膨胀因子 | inflation factor | $\tilde R_W=\mathcal I_K/\mathcal I_{f,2}$ |
| 期望样本量 | expected sample size | $E[N]$，按停止概率加权 |
| 首次可接受分析 | first opportunity to accept | $k^*$，第一个 $a_k>0$ 的分析 |
| 得分统计量 | score statistic | $S_k=Z_k\sqrt{\mathcal I_k}$ |
| 显著性水平进路 | significance level approach | 用边际尾概率匹配构造 $t$ 检验 |
| 非中心 $t$ 分布 | noncentral $t$ distribution | 功效近似 (6.4) 的分布 |
| 双重三角检验 | double triangular test | 两个单侧三角检验的组合 |
| Sobel–Wald 构造 | Sobel–Wald construction | 组合两个单侧 SPRT 的一般方案 |
| 连续边界 | continuous boundary | 未离散化的三角边界 |
| 离散监查 | discrete monitoring | 只在 $K$ 个时点查看 |
| 充分统计量 | sufficient statistic | 给定它后，历史数据不再含 $\theta$ 的信息 |
| 条件分布 | conditional distribution | 给定 $Z_k$ 时 $Z_1,\ldots,Z_{k-1}$ 的分布 |
| 修正规则 | modified rule | 忽略早期内边界的双重三角规则 |
| 错误消耗 | error spending | 第 8 章按信息分数分配 $\alpha$ 的方法 |
| 等效性检验 | equivalence testing | 目标是证明差异接近 0，优先保护 $\pm\delta$ 处功效 |

---

## 易错点

1. **把“接受 $H_0$”当成“证明 $H_0$”。** 内楔接受是一个决策，不是等效性证明；要证明“差异很小”，需要第 7 章的等效性设计。
2. **以为内楔免费。** 它用更大的最大样本量换取原假设下的期望样本量；$R_W>1$ 是常态。
3. **把 $a_K=b_K$ 漏掉。** 没有这个等式，第 $K$ 次分析可能既不拒绝也不接受，试验不终止。
4. **把负 $a_k$ 当成“反向区间”。** $|Z_k|<a_k$ 在 $a_k<0$ 时为空集；不要用 $|a_k|$。
5. **把观测 $\mathcal I_k$ 代回 (6.2)。** 这会改变边界、破坏 $a_K=b_K$；应使用固定的 (6.3)。
6. **以为不等信息下 I 类错误仍精确等于 $\alpha$。** 只有等距时精确；不等距时只有细微波动，表 6.4 的偏差在 $0.001$ 内。
7. **用 $t_{\nu,1-\alpha/2}$ 代替 $t_{\nu,1-\Phi(a_k)}$。** 前者只对应 $a_k=z_{\alpha/2}$；后者才逐点匹配边际尾概率。
8. **在 $a_k<0$ 时把 $t_{\nu,1-\Phi(a_k)}$ 取绝对值。** 这个分位数是负数，$|T_k|<负数$ 为空；取绝对值会错误地开放接受区。
9. **把双重三角的 $\log(1/\alpha)$ 改成 $\log(1/(2\alpha))$。** 每个单侧检验的水平是 $\alpha/2$，所以 $\log\{1/(2\cdot\alpha/2)\}=\log(1/\alpha)$。
10. **把双重三角的接受条件简化成 $|S_k|<c_k$。** 规则 (6.8) 要求两个单侧检验都曾越过内边界，可能是不同分析。
11. **忽略 $c_k<0$ 的阶段。** 此时接受条件落在两条尾巴上，不是中间区域。
12. **只看最大样本量，不看期望样本量。** 双重三角的最大样本量通常高于幂函数族，但期望样本量未必；要按试验的主要约束取舍。
13. **把 $E[N]\%$ 当成相对最大样本量。** 表 6.1–6.3 的百分比是相对**固定样本量**。
14. **在低自由度下迷信正态近似。** 表 6.5 的实际 I 类错误可达 $0.058$；自由度低时要用 $t$ 分布，并接受一定的误差。
15. **以为 $\Delta=0.25$ 总更好。** 它降低期望样本量，但抬高最大样本量；$\Delta>0.25$ 的边际收益更小，原书不再列表。

---

## 原书问题记录

| # | 位置 | 问题 | 处理 |
|---|---|---|---|
| 1 | 原书 (6.1) 最后一行（印刷页 117） | 写 $|Z_k|<a_K$，下标应为 $K$；英文与中文译本相同 | 纯排版笔误；本讲按 $|Z_K|$ 书写，规则含义不变 |
| 2 | 原书 §6.3 图 6.2 段（印刷页 130） | 写“we set power $1-\alpha=0.95$ at $\theta=\tilde\delta$”；应为 $1-\beta=0.95$。中文译本同样写成 $1-\alpha$ | 本讲按 $1-\beta$ 讲解；数值 $\tilde\delta=0.2418$ 不受影响 |
| 3 | 原书表 6.2 与第 5 章 §5.2.1（印刷页 120、89） | 表 6.2 的 $K=10,\Delta=-0.5$ 给出 $\mathcal I_K=273.7$，正好是第 5 章误写成“四组 $I_5=273.7$”的值 | 第 05 讲已记录第 5 章的不一致；本讲在 §6.2.1 加交叉核对，不重复改数 |

---

## 复习清单

- [ ] 我能写出 (6.1)，并解释 $a_k<b_k$、$a_K=b_K$ 的作用。
- [ ] 我能说明为什么第 2 章的双侧检验在 $\theta=0$ 处没有期望样本量缩减。
- [ ] 我能写出 $I_{f,2}$、(6.2)、$I_K$ 与 $\tilde R_W$。
- [ ] 我能证明 (6.2) 在 $k=K$ 时给出 $a_K=b_K$。
- [ ] 我能解释 $\tilde C_{W1},\tilde C_{W2}$ 为什么不依赖 $\delta$。
- [ ] 我能从表 6.2 读出 $K=5,\Delta=0$ 的 $C_1,C_2,R,k^*,E[N]$。
- [ ] 我能解释负 $a_k$ 与 $k^*$ 的关系。
- [ ] 我能说明 $\Delta$ 增大时最大样本量与期望样本量如何交换。
- [ ] 我能说明 $K$ 增大时最大样本量上升、期望样本量下降，以及为什么 5–10 次后收益很小。
- [ ] 我能写出固定 Z 边界 (6.3)，并说明它为什么不显含 $\mathcal I_k$。
- [ ] 我能用表 6.4 解释 $\pi$ 与 $r$ 的分工：$\pi$ 管功效，$r$ 管间距。
- [ ] 我能说明不等信息下 I 类错误为什么只是“细微波动”。
- [ ] 我能写出内楔 $t$ 检验的停止规则，并解释 $t_{\nu,1-\Phi(a_k)}$ 在 $a_k<0$ 时为负。
- [ ] 我能写出功效近似 (6.4) 与 (6.5)，并说明 $\tilde R_W$ 在分母中的作用。
- [ ] 我能复算 §6.2.5 的 $I_{f,2}=36.10$、$I_K=41.98$、$m=16.79\to17$。
- [ ] 我能解释为什么 $\sigma^2$ 的上界 1.4 会把 $m$ 推到 24。
- [ ] 我能写出双重三角的 $d_k,c_k$、$\tilde\delta$、$\mathcal I_{\max}$。
- [ ] 我能解释 $\log(1/\alpha)$ 的来源：两个单侧检验各用 $\alpha/2$。
- [ ] 我能写出停止规则 (6.8)，并说明接受条件为什么不是 $|S_k|<c_k$。
- [ ] 我能说明 Sobel–Wald 构造如何保证 I 类错误不超过两个单侧检验之和。
- [ ] 我能解释 $R_{DT}$ 与 $\tilde R_W$ 的差别，以及图 6.2 的 331.3 对 284.8。
- [ ] 我能复述充分统计量批评，并说明修正规则为什么几乎不改变 I 类错误。
- [ ] 我能比较幂函数族与双重三角：最大样本量、期望样本量、边界解释、实现难度。
- [ ] 我能解释忽略内楔会把 I 类错误从 $0.05$ 抬到约 $0.056$。
- [ ] 我能把“接受 $H_0$”与“证明等效”区分开，并知道等效性检验应看第 7 章。

> **下一讲**：[第 7 章　等效性与非劣效性检验](07-equivalence-non-inferiority.html) —— 把原假设与备择假设对调：我们不再问“差异是否为零”，而是问“差异是否小到可以接受”。第 6 章的内楔在等效性检验里会变成“错误接受等效”的风险，优先保护的也从 $\theta=0$ 处的 $\alpha$ 转为 $\theta=\pm\delta$ 处的功效。第 7 章译本 `chapter18.html` 完整，无需回英文 PDF 补页。
