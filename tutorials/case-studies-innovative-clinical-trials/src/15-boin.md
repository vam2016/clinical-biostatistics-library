# 第 15 章　贝叶斯最优区间设计（BOIN）

> BOIN 把「剂量递增/递减」做成一张可预先算好的决策表：当前剂量有 $n_j$ 例、$m_j$ 例 DLT 时，只要看观测 DLT 率 $\hat p_j=m_j/n_j$ 落在哪个区间，就能决定下一队列是 **E（递增）**、**D（递减）** 还是 **R（保持）**。它不需要每例都做实时贝叶斯计算，也不需要 3+3 的「6 例中 2 例」这类经验规则；边界由「错误决策概率最小化」导出。
>
> 作者：Martin Klein、Jian Wang；印刷 248–273；译本 `chapter23.html`，PDF 259–284。原书声明作者观点不代表 FDA 政策。
>
> **本讲分两个单元**：**单元 15A** 讲 15.1 方法与 15.2 理论（印刷 248–259）；**单元 15B** 讲 15.3 示例、15.4 非信息性先验下的决策表、15.5 讨论（印刷 260–273）。这是一章公式/表格密集的方法章；先抓住「三个假设、两个边界、一个剔除规则」，再进入示例与实现。

## 学习目标

学完这一讲，你应该能：

1. 说出 BOIN 的目标、剂量编号、单调毒性假定与 MTD 定义；
2. 写出 $\phi,\phi_1,\phi_2$ 的默认关系（$\phi_1=0.6\phi$，$\phi_2=1.4\phi$）；
3. 写出三个点假设 $H_{0j},H_{1j},H_{2j}$ 与先验概率 $\pi_{0j},\pi_{1j},\pi_{2j}$；
4. 解释 $E/D/R$ 与三个假设的对应关系；
5. 写出一般先验下的 $\lambda_{1i}^{*},\lambda_{2i}^{*}$ 公式；
6. 解释非信息性先验 $\pi_{0i}=\pi_{1i}=\pi_{2i}=1/3$ 如何简化边界；
7. 写出简化边界 $\lambda_1^{*},\lambda_2^{*}$ 的公式并解释它与 $\phi,\phi_1,\phi_2$ 的位置关系；
8. 解释 $\alpha_{1i}(\lambda_1)$、$\alpha_{2i}(\lambda_2)$ 是决策错误概率的分量（**可以为负，不是概率**）；
9. 说出三类情形（中间剂量、$j=1$、$j=j_{\max}$）的决策函数；
10. 写出剂量剔除规则 $P(p_j\gt\phi\mid m_j)\gt 0.95$ 与 $n_j\ge3$；
11. 用 Beta(1,1) 先验推导 $p_j\mid m_j\sim\mathrm{Beta}(m_j+1,n_j-m_j+1)$ 与 $P(p_j\gt\phi\mid m_j)$；
12. 解释决策边界先验与剔除规则先验为什么不同；
13. 说出 PAVA 保序估计与 MTD 选择的并列规则；
14. 复述示例 1 的边界、决策规则与剔除阈值；
15. 比较示例 1–4 的先验、$\lambda^*$、约束与最小错误概率；
16. 读出表 15.10 的 $P(p_j\gt\phi\mid m_j)$ 与表 15.11 的决策/剔除阈值；
17. 说出 BOIN 的模拟运行特性与 15.5 的结论；
18. 对一项 BOIN 设计提出至少十项复核问题。

## 先修检查

| 概念 | 一句话回顾 | 本讲用在哪里 |
|---|---|---|
| 剂量限制性毒性（DLT） | 预先定义、与剂量相关的毒性事件 | 15.1 |
| MTD | 毒性概率最接近目标 $\phi$ 的剂量 | 15.1 |
| 单调性 | $p_1\le\cdots\le p_J$ | 15.1、15.2 |
| 二项分布 | $m_j\sim\mathrm{Bin}(n_j,p_j)$ | 15.1.3、15.2 |
| Beta 分布 | 二项共轭先验 | 15.1.3 |
| 后验概率 | $P(p_j\gt\phi\mid m_j)$ | 15.1.3 |
| 假设检验/错误概率 | 错误决策的加权概率 | 15.2 |
| 保序回归（PAVA） | 把违反单调的估计合并 | 15.1.4 |
| 队列剂量递增 | 3+3 等传统设计 | 15.1–15.5 |
| 运行特性 | 正确 MTD 选择率、平均样本、过量暴露 | 15.3–15.5 |

## 引言：BOIN 想解决什么

BOIN（Bayesian Optimal Interval）是 Liu and Yuan（2015）提出的剂量探索设计（印刷 248）。目标：在 $J$ 个预先指定的剂量中找出 **最大耐受剂量（MTD）**——DLT 概率最接近预先指定的目标毒性概率 $\phi$ 的剂量。

BOIN 的关键做法：

- 用**三个点假设**把「当前剂量是治疗不足/恰好在目标/过度毒性」离散化；
- 用**贝叶斯错误决策概率**最小化，导出递增边界 $\lambda_1$ 与递减边界 $\lambda_2$；
- 在非信息性先验下，边界可简化为与剂量、样本量无关的常数；
- 加一条**剂量剔除规则**：若后验概率显示当前剂量过度毒性，剔除当前及更高剂量；
- 试验结束后用**保序回归**（PAVA）估计毒性概率并选 MTD。

作者强调：本文讲的是 **local BOIN**（下文简称 BOIN），采用 Liu and Yuan（2015）原始设计并纳入 Liu and Yuan（2022）的修订。局部 BOIN 已按 FDA 的 **Drug Development Tools: Fit-for-Purpose Initiative** 接受审评；审评详情见 FDA 网站（印刷 248）。这是一条监管/时效性信息，引用前查最新页面。

> **一句话**：BOIN 是「用三个假设和错误概率最小化，把剂量决策变成边界比较」；它的简单来自**预设边界**，不是来自「拍脑袋的 3+3」。

## 单元 15A　方法学与理论（15.1–15.2，印刷 248–259）

### 15.1　方法学描述（印刷 248–255）

#### 15.1.1　设计的一般形式（印刷 248–250）

假设试验预先指定 $J$ 个剂量水平，编号 $1,2,\ldots,J$，$1$ 最低、$J$ 最高。设 $p_1,\ldots,p_J$ 为各剂量的（未知）DLT 概率，假定单调递增：

\[
p_1\le p_2\le\cdots\le p_J.
\]

同时假定疗效随毒性单调增加（书里的建模假定；临床上皮疹/靶向毒性是否等同疗效，需要具体判断）。$\phi$ 是预先指定的目标毒性概率；MTD 是使 $p_j$ 最接近 $\phi$ 的剂量。

试验按**队列**进行，每队列样本量预先指定；第一队列从剂量 1 开始。当前队列在剂量 $j$ 治疗时：

- $n_j$：该剂量累计治疗人数；
- $m_j$：该剂量累计 DLT 人数；
- $\hat p_j=m_j/n_j$：观测 DLT 率；
- $j_{\max}$：当前尚未被剔除的最高剂量；若此前没有剔除，$j_{\max}=J$；一旦高剂量被剔除，$j_{\max}\lt J$；
- 被剔除的剂量不能再分配患者，因此 $j\le j_{\max}$。

下一队列的三个行动：

- **E = Escalate**：递增到 $j+1$；
- **D = De-escalate**：递减到 $j-1$；
- **R = Retain**：保持 $j$。

边界情形：

- 若 $j=j_{\max}$，不能递增，只能递减或保持；
- 若 $j=1$，不能递减，只能递增或保持；
- 若 $j_{\max}=1$ 且试验未终止，唯一选择是保持剂量 1；
- 试验在达到最大样本量，或判定过度毒性（剔除规则）时终止；终止优先于剂量决策。

**表 15.1（按原书规则重排）**：BOIN 的决策规则。

| 当前剂量 | 条件 | 行动 |
|---|---|---|
| $j\in\{2,\ldots,j_{\max}-1\}$，$j_{\max}\ge3$ | $\hat p_j\le\lambda_{1j}$ | E（递增到 $j+1$） |
| 同上 | $\hat p_j\gt\lambda_{2j}$ | D（递减到 $j-1$） |
| 同上 | $\lambda_{1j}\lt\hat p_j\le\lambda_{2j}$ | R（保持 $j$） |
| $j=1$，$j_{\max}\ge2$ | $\hat p_1\le\lambda_1^{(1)}$ | E（递增到 2） |
| $j=1$ | $\hat p_1\gt\lambda_1^{(1)}$ | R（保持 1） |
| $j=j_{\max}$，$j_{\max}\ge2$ | $\hat p_j\gt\lambda_2^{(j_{\max})}$ | D（递减到 $j-1$） |
| $j=j_{\max}$ | $\hat p_j\le\lambda_2^{(j_{\max})}$ | R（保持 $j$） |

> **读法**：中间剂量有三个区间；最低剂量没有递减；最高剂量没有递增。表 15.1 的规则纳入 Liu and Yuan（2022）修订。原书表 15.1 是文字规则表；这里按内容重排，便于查表。

#### 15.1.2　递增/递减边界的来源（印刷 251–253）

一般情形下，边界依赖：

- $\phi$：目标毒性概率；
- $\phi_1$：仍视为**治疗不足**、应递增的最大毒性概率；
- $\phi_2$：已视为**过度毒性**、应递减的最小毒性概率；
- 先验概率 $\pi_{0i},\pi_{1i},\pi_{2i}$，满足和为 1、均为正；
- 当前剂量 $i$ 与样本量 $n_i$。

默认取相对 $\phi$ 的 40% 偏离（原书式 (1)）：

\[
\phi_1=\phi-0.4\phi=0.6\phi,\qquad
\phi_2=\phi+0.4\phi=1.4\phi.
\tag{1}
\]

三个点假设（原书式 (2)）：

\[
\begin{array}{l}
H_{0i}: p_i=\phi\quad\text{（剂量在目标）}\\
H_{1i}: p_i=\phi_1\quad\text{（剂量治疗不足）}\\
H_{2i}: p_i=\phi_2\quad\text{（剂量过度毒性）}
\end{array}
\tag{2}
\]

先验概率（原书式 (3)）：

\[
\pi_{0i}=P(H_{0i}),\qquad
\pi_{1i}=P(H_{1i}),\qquad
\pi_{2i}=P(H_{2i}),\qquad
\pi_{0i}+\pi_{1i}+\pi_{2i}=1.
\tag{3}
\]

$\phi_1$ 与 $\phi_2$ 的差：

\[
\delta_1=\phi-\phi_1,\qquad \delta_2=\phi_2-\phi
\]

是「需要与目标区分开的最小实际差异」。默认 40% 偏离是一个实用默认，不是临床共识；具体项目要和临床/统计/监管一起定。

**边界的解析形式**（原书式 (4)）：对剂量 $i$，误差最小化的递增/递减边界为

\[
\lambda_{1i}^{*}=
\frac{\log\left(\frac{1-\phi_1}{1-\phi}\right)+n_i^{-1}\log\left(\frac{\pi_{1i}}{\pi_{0i}}\right)}
{\log\left(\frac{\phi(1-\phi_1)}{\phi_1(1-\phi)}\right)}
\quad\text{和}\quad
\lambda_{2i}^{*}=
\frac{\log\left(\frac{1-\phi}{1-\phi_2}\right)+n_i^{-1}\log\left(\frac{\pi_{0i}}{\pi_{2i}}\right)}
{\log\left(\frac{\phi_2(1-\phi)}{\phi(1-\phi_2)}\right)}.
\tag{4}
\]

先验取非信息性（原书式 (5)）：

\[
\pi_{0i}=\pi_{1i}=\pi_{2i}=1/3,\qquad i=1,\ldots,J.
\tag{5}
\]

此时式 (4) 中的 $n_i^{-1}\log(\pi/\pi)$ 项消失，边界简化为与 $i,n_i$ 无关的常数（原书式 (6)）：

\[
\lambda_1^{*}=
\frac{\log\left(\frac{1-\phi_1}{1-\phi}\right)}
{\log\left(\frac{\phi(1-\phi_1)}{\phi_1(1-\phi)}\right)}
\quad\text{和}\quad
\lambda_2^{*}=
\frac{\log\left(\frac{1-\phi}{1-\phi_2}\right)}
{\log\left(\frac{\phi_2(1-\phi)}{\phi(1-\phi_2)}\right)}.
\tag{6}
\]

且可证明（原书式 (7)）：

\[
0\lt\phi_1\lt\lambda_1^{*}\lt\phi\lt\lambda_2^{*}\lt\phi_2\lt1.
\tag{7}
\]

> **直觉**：$\lambda_1^{*}$ 是「治疗不足 vs 目标」的分界；$\lambda_2^{*}$ 是「目标 vs 过度毒性」的分界。非信息性先验把三个假设等权，所以边界只由 $\phi,\phi_1,\phi_2$ 决定，所有剂量、所有样本量共用同一对边界。这是 BOIN 决策表如此简洁的根本原因。

```html
<div class="viz" data-viz id="viz-15-boundaries">
  <div class="viz-head">
    <p class="viz-title">图 15.1（本讲）　三个假设与两条边界：λ₁、λ₂ 随目标毒性 φ 怎么变</p>
    <p class="viz-sub">对应原书 15.1.2 式 (6)（印刷 251–253）。使用非信息性先验 π₀=π₁=π₂=1/3；拖动 φ，看 φ₁=0.6φ、φ₂=1.4φ、λ₁*、λ₂* 的位置。曲线是式 (6) 的精确计算，不是原书图。</p>
  </div>
  <div class="viz-body">
    <div class="viz-controls">
      <div class="ctl">
        <label for="v15-phi">目标毒性概率 φ：<span id="v15-phi-val">25%</span></label>
        <input id="v15-phi" type="range" min="0.10" max="0.40" step="0.01" value="0.25">
      </div>
    </div>
    <div id="v15-boundary-chart" class="chart-scroll"></div>
    <div class="viz-legend">
      <span class="item"><span class="swatch" style="background:var(--series-3)"></span>φ₁=0.6φ</span>
      <span class="item"><span class="swatch" style="background:var(--series-4)"></span>φ₂=1.4φ</span>
      <span class="item"><span class="swatch" style="background:var(--series-2)"></span>φ（目标）</span>
      <span class="item"><span class="swatch" style="background:var(--series-1)"></span>λ₁*</span>
      <span class="item"><span class="swatch" style="background:var(--series-1);height:2px"></span>λ₂*</span>
    </div>
    <div class="viz-readout prose" id="v15-boundary-readout"></div>
  </div>
</div>
<script>
(function () {
  function init() {
    var host = document.getElementById("viz-15-boundaries");
    var canvas = document.getElementById("v15-boundary-chart");
    if (!host || !canvas || !window.Cases) return;
    var C = window.Cases;
    var phiIn = document.getElementById("v15-phi");
    var phiVal = document.getElementById("v15-phi-val");
    var read = document.getElementById("v15-boundary-readout");
    function lam1(phi) {
      var phi1 = 0.6 * phi;
      return Math.log((1 - phi1) / (1 - phi)) / Math.log(phi * (1 - phi1) / (phi1 * (1 - phi)));
    }
    function lam2(phi) {
      var phi2 = 1.4 * phi;
      return Math.log((1 - phi) / (1 - phi2)) / Math.log(phi2 * (1 - phi) / (phi * (1 - phi2)));
    }
    function draw() {
      var phi = +phiIn.value;
      phiVal.textContent = Math.round(phi * 100) + "%";
      var phi1 = 0.6 * phi, phi2 = 1.4 * phi;
      var l1 = lam1(phi), l2 = lam2(phi);
      var chart = new C.Chart(canvas, {
        height: 340,
        margin: { top: 20, right: 24, bottom: 54, left: 64 },
        xDomain: [0.10, 0.40], yDomain: [0, 0.6],
        xTickValues: [0.10, 0.15, 0.20, 0.25, 0.30, 0.35, 0.40],
        yTickValues: [0, 0.1, 0.2, 0.3, 0.4, 0.5, 0.6],
        xFormat: function (v) { return (v * 100).toFixed(0) + "%"; },
        yFormat: function (v) { return (v * 100).toFixed(0) + "%"; },
        xLabel: "目标毒性 φ →",
        yLabel: "概率 / 边界 →"
      }).setScales([], []).axes();
      var lp1 = [], lp2 = [], lt = [], l1p = [], l2p = [];
      for (var x = 0.10; x <= 0.401; x += 0.005) {
        lp1.push([x, 0.6 * x]);
        lp2.push([x, 1.4 * x]);
        lt.push([x, x]);
        l1p.push([x, lam1(x)]);
        l2p.push([x, lam2(x)]);
      }
      chart.line(lp1, { color: "var(--series-3)", width: 1.6, dash: "5 4" });
      chart.line(lp2, { color: "var(--series-4)", width: 1.6, dash: "5 4" });
      chart.line(lt, { color: "var(--series-2)", width: 1.6, dash: "2 3" });
      chart.line(l1p, { color: "var(--series-1)", width: 2.5 });
      chart.line(l2p, { color: "var(--series-1)", width: 2.5, dash: "4 3" });
      chart.vline(phi, { color: "var(--series-2)", dash: "4 4" });
      chart.dots([[phi, l1], [phi, l2]], { color: "var(--series-1)", r: 4 });
      read.innerHTML = "<b>φ=" + (100 * phi).toFixed(0) + "%：</b>φ₁=" + (100 * phi1).toFixed(1) +
        "%，φ₂=" + (100 * phi2).toFixed(1) + "%；λ₁*=<b>" + (100 * l1).toFixed(2) +
        "%</b>，λ₂*=<b>" + (100 * l2).toFixed(2) + "%</b>。" +
        " <br><b>决策：</b>中间剂量若 p̂≤λ₁* 则递增；p̂>λ₂* 则递减；λ₁*&lt;p̂≤λ₂* 则保持。j=1 无递减；j=jmax 无递增。" +
        " <br><b>注意：</b>这是非信息性先验下的常数边界；一般先验的边界由式 (4) 依赖 n_i 与 π，且可能出现 λ₁*&gt;λ₂*，需要约束最小化（见 15.2、15.3）。";
    }
    phiIn.addEventListener("input", draw);
    draw();
  }
  (window.__viz = window.__viz || []).push(init);
})();
</script>
```

> **图 15.1 读法**：默认 φ=0.25，得到 λ₁*≈19.68%、λ₂*≈29.84%。把 φ 调大，三条线整体上移；λ₁* 始终在 φ₁ 与 φ 之间，λ₂* 始终在 φ 与 φ₂ 之间。**注意**：曲线只适用于非信息性先验；若先验不等权，边界不是这个简单形状。

### 15.1.3　过度毒性的剂量剔除规则（印刷 254）

BOIN 不只看「下一队列去哪」，还会**剔除**明显过毒的剂量。规则（原书式 (8)）：若

\[
P(p_j\gt\phi\mid m_j)\gt0.95\quad\text{且}\quad n_j\ge3,
\tag{8}
\]

则剂量 $j$ 及所有更高剂量从试验中剔除；若被剔除的是 $j=1$，试验终止。

为了计算这个后验概率，采用（原书式 (9)）：

\[
\begin{array}{l}
m_j\mid p_j\sim\mathrm{Binomial}(n_j,p_j),\\
p_j\sim\mathrm{Beta}(1,1)\quad[\text{等价于 }\mathrm{Uniform}(0,1)].
\end{array}
\tag{9}
\]

在共轭更新下（原书式 (10)）：

\[
p_j\mid m_j\sim\mathrm{Beta}(m_j+1,\ n_j-m_j+1).
\tag{10}
\]

因此（原书式 (11)）：

\[
P(p_j\gt\phi\mid m_j)=1-F_{\mathrm{Beta}}\left(\phi;\ m_j+1,\ n_j-m_j+1\right),
\tag{11}
\]

其中 $F_{\mathrm{Beta}}(x;a,b)=P(X\le x)$，$X\sim\mathrm{Beta}(a,b)$。

> **关键区分**：用于**决策边界**的先验是式 (3) 的三点离散先验（$\phi,\phi_1,\phi_2$，概率 $\pi_0,\pi_1,\pi_2$）；用于**剔除规则**的先验是式 (9) 的 Beta(1,1)。书里明确指出这两个先验不同（印刷 254）。不要把它们混成一个模型。

**剔除阈值（n=3 的例子）**：$\phi=0.25$，$n_j=3$：

| $m_j$ | $P(p_j\gt0.25\mid m_j)$ | 是否剔除（$\gt0.95$） |
|---|---|---|
| 0 | 0.3164 | 否 |
| 1 | 0.7383 | 否 |
| 2 | 0.9492 | 否（差一点） |
| 3 | 0.9961 | 是 |

所以 n=3 时，只有 $m_j=3$（即 $\hat p_j=1$）才触发剔除；$m_j=2$ 的 0.9492 低于 0.95，不剔除。这个「0.9492 vs 0.95」的细节很重要：**阈值是严格的 $\gt0.95$**，不是「约等于」。

> **实施提示**：剔除规则不需要每例实时算；可以像表 15.10 那样，把每个 $n_j$ 对应的最小 $m_j$ 预先枚举成表。试验时只查表。这样既减少操作负担，也避免现场编程错误。

### 15.1.4　最大耐受剂量的选取（印刷 254–255）

试验结束后，Liu and Yuan（2015）建议：

1. 用**保序回归**（pooled adjacent violators algorithm, PAVA；Barlow et al., 1972）估计 $p_1,\ldots,p_J$，保证估计单调；
2. 选估计毒性概率最接近 $\phi$ 的剂量作为 MTD；
3. 若有并列：
   - 并列估计都 **小于** $\phi$：选**最高**剂量；
   - 并列估计都 **大于** $\phi$：选**最低**剂量；
   - 恰好等于 $\phi$ 的并列：试验前预设选法。

R 包 `BOIN`（Yan et al., 2020）的 `select.mtd` 可做保序估计和 MTD 选择。包文档也说明：MTD 选择可以用其他方法（如 logistic 回归）；**MTD 选择与剂量递增/递减决策被视为 BOIN 的两个独立组件**。这意味着你可以在试验结束后换 MTD 选择方法，而不改变试验进行中的决策规则；但要在方案里预先说明。

> **为什么需要保序**：原始 $\hat p_j=m_j/n_j$ 可能违反单调（例如低剂量恰好 1/3、高剂量 0/3）。PAVA 把违反单调的相邻剂量合并成同一估计，避免「低剂量比高剂量更毒」的矛盾，也让 MTD 选择更稳定。

### 15.2　决策边界的理论基础（印刷 255–259）

这一节解释「边界为什么是式 (4)」。不需要背完整推导，但要理解三个组件：

1. **三个假设**：$H_{0j}:p_j=\phi$（目标）、$H_{1j}:p_j=\phi_1$（治疗不足）、$H_{2j}:p_j=\phi_2$（过度毒性）；
2. **三个行动**：$R$（保持）、$E$（递增）、$D$（递减）；
3. **错误决策概率**：对每个假设，把「错误行动」的概率按先验加权求和。

正确的行动与假设对应：

| 假设为真 | 正确行动 | 错误行动 |
|---|---|---|
| $H_{0j}:p_j=\phi$ | R | E 或 D |
| $H_{1j}:p_j=\phi_1$ | E | R 或 D |
| $H_{2j}:p_j=\phi_2$ | D | E 或 R |

若当前剂量是中间剂量（$j\in\{2,\ldots,j_{\max}-1\}$，$j_{\max}\ge3$），决策函数为：

\[
\delta_j(\hat p_j)=
\begin{cases}
E, & \hat p_j\le\lambda_{1j}\\
D, & \hat p_j\gt\lambda_{2j}\\
R, & \lambda_{1j}\lt\hat p_j\le\lambda_{2j}
\end{cases}
\]

错误决策概率可写成（原书式 (13)）：

\[
P(\text{error}\mid j)=
\alpha_{1j}(\lambda_{1j})+\alpha_{2j}(\lambda_{2j})+\pi_{0j}+\pi_{1j},
\tag{13}
\]

其中两个分量（原书式 (12)）为：

\[
\alpha_{1i}(\lambda_1)=
\pi_{0i}F_{\mathrm{Bin}}(n_i\lambda_1;n_i,\phi)
-\pi_{1i}F_{\mathrm{Bin}}(n_i\lambda_1;n_i,\phi_1),
\tag{12}
\]

\[
\alpha_{2i}(\lambda_2)=
\pi_{2i}F_{\mathrm{Bin}}(n_i\lambda_2;n_i,\phi_2)
-\pi_{0i}F_{\mathrm{Bin}}(n_i\lambda_2;n_i,\phi).
\]

> **警告**：$\alpha_{1i}$、$\alpha_{2i}$ 是**错误概率的组成项**，可以为负；它们本身不是概率。表 15.2 里的 −0.0641、−0.0491 不是「负概率」，而是两个加权 CDF 之差。最终的错误概率加上 $\pi_{0j}+\pi_{1j}$ 后才是非负的。

若 $j=1$（最低剂量，不能递减），错误概率为（原书式 (14)）：

\[
\alpha_{11}(\lambda_1^{(1)})+\pi_{11}+\pi_{21}.
\tag{14}
\]

若 $j=j_{\max}$（最高未剔除剂量，不能递增），错误概率为（原书式 (15)）：

\[
\alpha_{2j}(\lambda_2^{(j_{\max})})+\pi_{0j}+\pi_{1j}.
\tag{15}
\]

**为什么最小值不唯一**：$m_j$ 是离散二项分布，$F_{\mathrm{Bin}}(n_j\lambda)$ 只在 $n_j\lambda$ 跨过整数时变化。因此 $\alpha$ 在一段 $\lambda$ 区间内取常数值，最小化点不是一个点，而是一个区间。原书用 $y_i^{*},y_i^{**}$ 描述这些区间（原书式 (16)、(17)）：

\[
y_i^{*}=
\frac{n_i\log\left(\frac{1-\phi_1}{1-\phi}\right)+\log\left(\frac{\pi_{1i}}{\pi_{0i}}\right)}
{\log\left(\frac{\phi(1-\phi_1)}{\phi_1(1-\phi)}\right)},
\]

\[
y_i^{**}=
\frac{n_i\log\left(\frac{1-\phi}{1-\phi_2}\right)+\log\left(\frac{\pi_{0i}}{\pi_{2i}}\right)}
{\log\left(\frac{\phi_2(1-\phi)}{\phi(1-\phi_2)}\right)}.
\]

$\lambda_{1i}^{*}=y_i^{*}/n_i$，$\lambda_{2i}^{*}=y_i^{**}/n_i$ 是其中一个最小化点；完整最小化区间按 $y$ 是否落在 $[0,n_i]$ 分三段：

- $y_i^{*}\ge n_i$：区间 $[1-I(y_i^{*}=n_i)/n_i,\infty)$；
- $0\lt y_i^{*}\lt n_i$：区间 $[(\lceil y_i^{*}\rceil-1)/n_i,\ (\lfloor y_i^{*}\rfloor+1)/n_i)$；
- $y_i^{*}\le0$：区间 $(-\infty,\ I(y_i^{*}=0)/n_i)$。

$y_i^{**}$ 同理（原书式 (17)）。这里的 $I(\cdot)$ 是示性函数。

**约束 $\lambda_{1j}\le\lambda_{2j}$**：一般先验下，分别最小化 $\alpha_1$ 和 $\alpha_2$ 可能得到 $\lambda_{1j}^{*}\gt\lambda_{2j}^{*}$，这两个值不能直接用作递增/递减边界（否则递减边界低于递增边界，决策区间错乱）。此时必须在约束 $\lambda_{1j}\le\lambda_{2j}$ 下最小化总和。书里用示例 2–4 展示这种情形；非信息性先验则不会出现，因为式 (7) 保证 $\lambda_1^{*}\lt\phi\lt\lambda_2^{*}$。

> **理论小结**：BOIN 的边界不是「先验拍出来的」，而是「让三个假设下的加权错误决策概率最小」解出来的。非信息性先验给出固定、简单的边界；不等权先验会让边界依赖 $n_i$，并可能触发约束最小化。

## 单元 15B　示例、决策表与运行特性（15.3–15.5，印刷 260–273）

### 15.3　示例情形（印刷 260–269）

四个示例都取 $n_j=3$、$\phi=0.25$、$\phi_1=0.15$、$\phi_2=0.35$；差别在**先验权重**：

- 示例 1：非信息性先验 $(1/3,1/3,1/3)$；
- 示例 2：$(0.3,0.3,0.4)$；
- 示例 3：$(0.25,0.50,0.25)$；
- 示例 4：$(0.25,0.25,0.50)$。

这四个例子演示「先验不等权」时边界如何变化，以及 $\lambda_{1j}^{*}\gt\lambda_{2j}^{*}$ 时如何做约束最小化。

#### 示例 1：非信息性先验（印刷 260–262）

由式 (4) 或式 (6)：

\[
\lambda_{1j}^{*}\approx0.1968,\qquad
\lambda_{2j}^{*}\approx0.2984.
\]

由于 $n_j=3$，$\hat p_j$ 只可能取 $0,1/3,2/3,1$。代入表 15.1：

- 中间剂量：$\hat p_j=0\le\lambda_1^*$ → **E**；$\hat p_j\in\{1/3,2/3,1\}$ 均 $\gt\lambda_2^*$ → **D**；没有 R。
- $j=1$：$\hat p_1=0$ → E 到 2；否则 R。
- $j=j_{\max}$：$\hat p_j\in\{1/3,2/3,1\}$ → D；$\hat p_j=0$ → R。

表 15.2 给出 $\alpha_{1j}(\lambda_1)$、$\alpha_{2j}(\lambda_2)$ 在各区间的常数值：

| $\lambda_1$ 区间 | $\alpha_{1j}(\lambda_1)$ | $\lambda_2$ 区间 | $\alpha_{2j}(\lambda_2)$ |
|---|---|---|---|
| $(-\infty,0)$ | 0 | $(-\infty,0)$ | 0 |
| $[0,1/3)$ | −0.0641 | $[0,1/3)$ | −0.0491 |
| $[1/3,2/3)$ | −0.0318 | $[1/3,2/3)$ | −0.0418 |
| $[2/3,1)$ | −0.0041 | $[2/3,1)$ | −0.0091 |
| $[1,\infty)$ | 0 | $[1,\infty)$ | 0 |

两者都在 $[0,1/3)$ 取最小；表 15.3 的 $5\times5$ 网格给出总和

\[
\alpha_{1j}+\alpha_{2j}+\pi_{0j}+\pi_{1j}
= \alpha_{1j}+\alpha_{2j}+2/3
\]

的最小值 **0.5535**，在 $0\le\lambda_1\le\lambda_2\lt1/3$ 达到；与式 (16)、(17) 的区间结论一致。

**剔除规则**：$n_j=3$ 时 $P(p_j\gt0.25\mid m_j)$ 在 $m_j=0,1,2,3$ 分别约 0.3164、0.7383、0.9492、0.9961；只有 $m_j=3$ 满足 $\gt0.95$。若 $\hat p_j=1$，剔除 $j$ 及更高剂量；若 $j=1$，终止试验（终止优先于「保持」）。

> **示例 1 的意义**：它给出 BOIN 的「标准形状」：λ₁≈19.68%、λ₂≈29.84%；n=3 时决策只看 p̂ 是否 0/1/3/2/3/1；剔除只在 3/3 DLT 时触发。

#### 示例 2：先验 $(0.3,0.3,0.4)$（印刷 264–265）

由式 (4)：

\[
\lambda_{1j}^{*}\approx0.1968,\qquad
\lambda_{2j}^{*}\approx0.0984.
\]

这里 $\lambda_{1j}^{*}\gt\lambda_{2j}^{*}$，不能直接用。分别最小化：

- $\alpha_{1j}$ 在 $[0,1/3)$ 取最小 **−0.0577**；
- $\alpha_{2j}$ 在 $[0,1/3)$ 取最小 **−0.0167**；
- 约束 $\lambda_1\le\lambda_2$ 下，总和最小 **0.5256**（表 15.5），在 $0\le\lambda_1\le\lambda_2\lt1/3$ 达到。

由于 $\hat p_j$ 仍取 $0,1/3,2/3,1$，决策规则与示例 1 相同：p̂=0 递增，p̂≥1/3 递减；R 的概率为 0。

> **读法**：先验更相信「过度毒性」（π₂=0.4），使递减边界降到 0.0984，低于递增边界；约束最小化后，实际边界仍可落在 [0,1/3)。这说明**点估计公式给出的 λ* 不能盲目使用**；必须检查 λ₁≤λ₂。

#### 示例 3：先验 $(0.25,0.50,0.25)$（印刷 266–267）

\[
\lambda_{1j}^{*}\approx0.5601,\qquad
\lambda_{2j}^{*}\approx0.2984.
\]

同样违反约束。分别最小化：

- $\alpha_{1j}$ 在 $[1/3,2/3)$ 取最小 **−0.2587**；
- $\alpha_{2j}$ 在 $[0,1/3)$ 取最小 **−0.0368**；
- 约束下总和最小 **0.4599**（表 15.7），在 $1/3\le\lambda_1\le\lambda_2\lt2/3$ 达到。

决策：p̂=0 递增；p̂≥1/3 递减；无保持。这里的约束最小值与全局最小（λ₁∈[1/3,2/3)、λ₂∈[0,1/3)）不同；书里特意指出这一点。

#### 示例 4：先验 $(0.25,0.25,0.50)$（印刷 268–269）

\[
\lambda_{1j}^{*}\approx0.1968,\qquad
\lambda_{2j}^{*}\approx-0.1834.
\]

违反约束，且 λ₂* 为负。分别最小化：

- $\alpha_{1j}$ 在 $[0,1/3)$ 取最小 **−0.0481**；
- $\alpha_{2j}$ 在 $(-\infty,0)$ 取最小 **0**；
- 约束下总和最小 **0.4838**（表 15.9），在 $0\le\lambda_1\le\lambda_2\lt1/3$ 达到。

决策：p̂=0 递增；p̂≥1/3 递减；无保持。

**四个示例对比**：

| 示例 | 先验 $(\pi_0,\pi_1,\pi_2)$ | $\lambda_1^{*}$ | $\lambda_2^{*}$ | 约束 $\lambda_1\le\lambda_2$？ | 约束下最小错误概率 |
|---|---|---|---|---|---|
| 1 | (1/3,1/3,1/3) | 0.1968 | 0.2984 | 是 | 0.5535 |
| 2 | (0.3,0.3,0.4) | 0.1968 | 0.0984 | 否 | 0.5256 |
| 3 | (0.25,0.50,0.25) | 0.5601 | 0.2984 | 否 | 0.4599 |
| 4 | (0.25,0.25,0.50) | 0.1968 | −0.1834 | 否 | 0.4838 |

> **关键结论**：非信息性先验给出简单固定的边界；先验不等权时，λ* 可能违反约束，必须做约束最小化。最小错误概率的数值变小，不代表设计更好——它反映先验把更多权重放在某个假设上，可能牺牲其他假设下的表现。

### 15.4　非信息性先验下的决策规则示例（印刷 270–272）

考虑 $J=5$、最大样本量 15、5 个队列每队列 3 人；$\phi=0.25$、$\phi_1=0.15$、$\phi_2=0.35$，非信息性先验。此时全程使用：

\[
\lambda_1^{*}\approx0.1968,\qquad \lambda_2^{*}\approx0.2984.
\]

决策规则：

- 中间剂量（$j\in\{2,\ldots,j_{\max}-1\}$，$j_{\max}\ge3$）：
  - $\hat p_j\le0.1968$ → E；
  - $\hat p_j\gt0.2984$ → D；
  - $0.1968\lt\hat p_j\le0.2984$ → R。
- $j=1$：$\hat p_1\le0.1968$ → E 到 2；否则 R。
- $j=j_{\max}$：$\hat p_j\gt0.2984$ → D；否则 R。

**表 15.10 的剔除概率**：$P(p_j\gt0.25\mid m_j)$ 随 $n_j$、$m_j$ 变化；大于 0.95 的单元格对应剔除。关键阈值：

| $n_j$ | 触发剔除的最小 $m_j$ | 前一个 $m_j$ 的 P | 触发时的 P |
|---|---|---|---|
| 3 | 3 | 0.9492 | 0.9961 |
| 6 | 4 | 0.9294 | 0.9871 |
| 9 | 5 | 0.9219 | 0.9803 |
| 12 | 6 | 0.9198 | 0.9757 |
| 15 | 7 | 0.9204 | 0.9729 |

注意：n=6 时 m=3 的 P=0.9294、m=4 的 P=0.9871；n=9 时 m=4 的 P=0.9219、m=5 的 P=0.9803。阈值不是简单的「m/n > 25%」，而是后验概率 >95%。

**表 15.11 的汇总决策/剔除表**（$\phi=0.25$，最大 N=15，5 队列 ×3）：

| $n_j$ | 递增若 $m_j\le$ | 递减若 $m_j\ge$ | 剔除若 $m_j\ge$ |
|---|---|---|---|
| 3 | 0 | 1 | 3 |
| 6 | 1 | 2 | 4 |
| 9 | 1 | 3 | 5 |
| 12 | 2 | 4 | 6 |
| 15 | 2 | 5 | 7 |

> **读法**：n=3 时 p̂=0/3 递增，1/3 及以上递减，3/3 剔除；n=6 时 0–1/6 递增，2/6 及以上递减，4/6 及以上剔除；n=9 时 0–1/9 递增，3/9 及以上递减，5/9 及以上剔除；n=12 时 0–2/12 递增，4/12 及以上递减，6/12 及以上剔除；n=15 时 0–2/15 递增，5/15 及以上递减，7/15 及以上剔除。保持只发生在「既不递增也不递减」的中间区间；在 n=3 的非信息性例子里，这个区间为空。

> **实施**：`BOIN` 包 `get.boundary` 可生成类似表 15.11 的每个 $n_j$ 边界；`select.mtd` 做 PAVA/MTD 选择。书里还提到 `Ananthakrishnan et al. (2022)` 和其他实现。本机未安装 `BOIN`，本讲所有边界用公式手写复算；不冒充包输出。

```html
<div class="viz" data-viz id="viz-15-table">
  <div class="viz-head">
    <p class="viz-title">图 15.2（本讲）　表 15.11 交互版：给定 n、m，下一队列做什么？</p>
    <p class="viz-sub">对应原书 15.4 表 15.10/15.11（印刷 271–272）。固定 φ=0.25、φ₁=0.15、φ₂=0.35、非信息性先验；选择 n_j 与 m_j，查看递增/递减/剔除阈值与实际决策。表格由公式重算，不是原书表格截图。</p>
  </div>
  <div class="viz-body">
    <div class="viz-controls">
      <div class="ctl">
        <label for="v15-n">n_j（当前剂量累计人数）</label>
        <select id="v15-n">
          <option value="3">3</option>
          <option value="6">6</option>
          <option value="9">9</option>
          <option value="12">12</option>
          <option value="15">15</option>
        </select>
      </div>
      <div class="ctl">
        <label for="v15-m">m_j（当前剂量累计 DLT）：<span id="v15-m-val">0</span></label>
        <input id="v15-m" type="range" min="0" max="3" step="1" value="0">
      </div>
      <div class="ctl">
        <label for="v15-pos">当前剂量位置</label>
        <select id="v15-pos">
          <option value="middle">中间剂量（可递增/递减）</option>
          <option value="lowest">最低剂量 j=1（不能递减）</option>
          <option value="highest">最高未剔除剂量 j=jmax（不能递增）</option>
        </select>
      </div>
    </div>
    <div id="v15-action" class="viz-readout prose" style="border-top:0;padding-top:0"></div>
    <div id="v15-table-wrap" class="chart-scroll"></div>
    <div class="viz-readout prose" id="v15-table-readout"></div>
  </div>
</div>
<script>
(function () {
  var PHI = 0.25, L1 = 0.1968009, L2 = 0.2983922;
  function logGamma(x) {
    var g = 7, c = [0.99999999999980993, 676.5203681218851, -1259.1392167224028,
      771.32342877765313, -176.61502916214059, 12.507343278686905,
      -0.13857109526572012, 9.9843695780195716e-6, 1.5056327351493116e-7];
    if (x < 0.5) return Math.log(Math.PI / Math.sin(Math.PI * x)) - logGamma(1 - x);
    x -= 1;
    var a = c[0], t = x + g + 0.5;
    for (var i = 1; i < 9; i++) a += c[i] / (x + i);
    return 0.5 * Math.log(2 * Math.PI) + (x + 0.5) * Math.log(t) - t + Math.log(a);
  }
  function betacf(a, b, x) {
    var MAXIT = 200, EPS = 3e-12, FPMIN = 1e-300;
    var qab = a + b, qap = a + 1, qam = a - 1;
    var c = 1, d = 1 - qab * x / qap;
    if (Math.abs(d) < FPMIN) d = FPMIN;
    d = 1 / d; var h = d;
    for (var m = 1; m <= MAXIT; m++) {
      var m2 = 2 * m;
      var aa = m * (b - m) * x / ((qam + m2) * (a + m2));
      d = 1 + aa * d; if (Math.abs(d) < FPMIN) d = FPMIN;
      c = 1 + aa / c; if (Math.abs(c) < FPMIN) c = FPMIN;
      d = 1 / d; h *= d * c;
      aa = -(a + m) * (qab + m) * x / ((a + m2) * (qap + m2));
      d = 1 + aa * d; if (Math.abs(d) < FPMIN) d = FPMIN;
      c = 1 + aa / c; if (Math.abs(c) < FPMIN) c = FPMIN;
      d = 1 / d; var del = d * c; h *= del;
      if (Math.abs(del - 1) < EPS) break;
    }
    return h;
  }
  function betai(a, b, x) {
    if (x <= 0) return 0;
    if (x >= 1) return 1;
    var bt = Math.exp(logGamma(a + b) - logGamma(a) - logGamma(b) +
      a * Math.log(x) + b * Math.log(1 - x));
    if (x < (a + 1) / (a + b + 2)) return bt * betacf(a, b, x) / a;
    return 1 - bt * betacf(b, a, 1 - x) / b;
  }
  function postProb(m, n) { return 1 - betai(m + 1, n - m + 1, PHI); }
  function thresholds(n) {
    var esc = Math.floor(n * L1 + 1e-9);
    var deesc = Math.floor(n * L2 + 1e-9) + 1;
    var elim = null;
    for (var m = 0; m <= n; m++) {
      if (postProb(m, n) > 0.95) { elim = m; break; }
    }
    return { esc: esc, deesc: deesc, elim: elim };
  }
  function init() {
    var host = document.getElementById("viz-15-table");
    if (!host || !window.Cases) return;
    var nSel = document.getElementById("v15-n");
    var mIn = document.getElementById("v15-m");
    var mVal = document.getElementById("v15-m-val");
    var posSel = document.getElementById("v15-pos");
    var action = document.getElementById("v15-action");
    var tableWrap = document.getElementById("v15-table-wrap");
    var read = document.getElementById("v15-table-readout");
    function draw() {
      var n = +nSel.value, m = +mIn.value, pos = posSel.value;
      var th = thresholds(n);
      mVal.textContent = m;
      var phat = m / n, post = postProb(m, n), elim = (m >= th.elim);
      var act;
      if (elim) act = (pos === "lowest") ? "剔除并终止（j=1）" : "剔除当前剂量及更高剂量";
      else if (pos === "lowest") act = (m <= th.esc) ? "E：递增到剂量 2" : "R：保持剂量 1";
      else if (pos === "highest") act = (m >= th.deesc) ? "D：递减到 j-1" : "R：保持剂量 j";
      else act = (m <= th.esc) ? "E：递增到 j+1" : (m >= th.deesc ? "D：递减到 j-1" : "R：保持剂量 j");
      action.innerHTML = "<b>当前 n=" + n + "，m=" + m + "（p̂=" + (100 * phat).toFixed(1) +
        "%）：</b>决策 <b>" + act + "</b>。" +
        " <br>递增阈值 m≤" + th.esc + "；递减阈值 m≥" + th.deesc + "；剔除阈值 m≥" + th.elim +
        "；当前后验 P(p&gt;0.25|m)=" + (100 * post).toFixed(2) + "%。" +
        (elim ? " <b>剔除规则覆盖递增/递减决策。</b>" : "");
      var rows = "";
      for (var k = 0; k <= n; k++) {
        var pp = k / n, ppost = postProb(k, n);
        var mid = (k <= th.esc) ? "E" : (k >= th.deesc ? "D" : "R");
        var low = (k <= th.esc) ? "E" : "R";
        var high = (k >= th.deesc) ? "D" : "R";
        var el = (k >= th.elim) ? "是" : "否";
        var cls = (k === m) ? ' style="background:var(--surface-2);font-weight:600"' : "";
        rows += "<tr" + cls + "><td>" + k + "</td><td>" + (100 * pp).toFixed(1) + "%</td><td>" +
          (100 * ppost).toFixed(2) + "%</td><td>" + mid + "</td><td>" + low + "</td><td>" + high +
          "</td><td>" + el + "</td></tr>";
      }
      tableWrap.innerHTML = '<table style="width:100%;border-collapse:collapse;font-size:.8rem">' +
        '<thead><tr><th>m_j</th><th>p̂</th><th>P(p&gt;φ|m)</th><th>中间</th><th>j=1</th><th>j=jmax</th><th>剔除？</th></tr></thead>' +
        '<tbody>' + rows + '</tbody></table>';
      read.innerHTML = "<b>读法：</b>表 15.11 的 n=3/6/9/12/15 边界可由此表复现；剔除阈值由 Beta 后验 P(p&gt;0.25|m)&gt;0.95 重算。" +
        " 本图假设 φ=0.25、非信息性先验；不同 φ 会改变边界（见图 15.1），不同先验会改变 λ*（见 15.3 示例 2–4）。";
    }
    nSel.addEventListener("change", function () {
      mIn.max = +nSel.value;
      if (+mIn.value > +nSel.value) mIn.value = nSel.value;
      draw();
    });
    mIn.addEventListener("input", draw);
    posSel.addEventListener("change", draw);
    draw();
  }
  (window.__viz = window.__viz || []).push(init);
})();
</script>
```

> **图 15.2 读法**：n=3、m=0 → 中间剂量 E；m=1 → D；m=3 → 剔除（如果是 j=1，则终止）。把位置切到「最低」或「最高」，看边界情形如何把 E/D 改为 R。**注意**：表格是教学交互版；实际方案应以 `get.boundary`/SAS 等锁定并 QC 的边界表为准。

```html
<div class="viz" data-viz id="viz-15-sim">
  <div class="viz-head">
    <p class="viz-title">图 15.3（本讲）　BOIN 运行特性教学模拟：正确 MTD、样本量与过量暴露</p>
    <p class="viz-sub">基于原书 15.5 的模拟讨论（印刷 272–273），但本图是独立教学模拟：真实毒性向量、3 人队列、最大 15 人、φ=0.25、非信息性先验；每次 600 次试验。不是原书模拟结果，也不能用作设计依据。</p>
  </div>
  <div class="viz-body">
    <div class="viz-controls">
      <div class="ctl">
        <label for="v15-scenario">真实毒性场景</label>
        <select id="v15-scenario">
          <option value="balanced">均衡：5%, 12%, 20%, 30%, 45%</option>
          <option value="plateau">平台：4%, 10%, 22%, 34%, 48%</option>
          <option value="toxic">高毒：10%, 22%, 36%, 50%, 65%</option>
        </select>
      </div>
      <div class="ctl">
        <button id="v15-run" class="ctl-btn">重新模拟 600 次</button>
      </div>
    </div>
    <div id="v15-sim-chart" class="chart-scroll"></div>
    <div id="v15-sim-bars" class="viz-legend" style="margin-top:8px"></div>
    <div class="viz-readout prose" id="v15-sim-readout"></div>
  </div>
</div>
<script>
(function () {
  var PHI = 0.25, L1 = 0.1968009, L2 = 0.2983922;
  var SC = {
    balanced: { label: "均衡", p: [0.05, 0.12, 0.20, 0.30, 0.45] },
    plateau: { label: "平台", p: [0.04, 0.10, 0.22, 0.34, 0.48] },
    toxic: { label: "高毒", p: [0.10, 0.22, 0.36, 0.50, 0.65] }
  };
  function logGamma(x) {
    var g = 7, c = [0.99999999999980993, 676.5203681218851, -1259.1392167224028,
      771.32342877765313, -176.61502916214059, 12.507343278686905,
      -0.13857109526572012, 9.9843695780195716e-6, 1.5056327351493116e-7];
    if (x < 0.5) return Math.log(Math.PI / Math.sin(Math.PI * x)) - logGamma(1 - x);
    x -= 1;
    var a = c[0], t = x + g + 0.5;
    for (var i = 1; i < 9; i++) a += c[i] / (x + i);
    return 0.5 * Math.log(2 * Math.PI) + (x + 0.5) * Math.log(t) - t + Math.log(a);
  }
  function betacf(a, b, x) {
    var MAXIT = 200, EPS = 3e-12, FPMIN = 1e-300;
    var qab = a + b, qap = a + 1, qam = a - 1;
    var c = 1, d = 1 - qab * x / qap;
    if (Math.abs(d) < FPMIN) d = FPMIN;
    d = 1 / d; var h = d;
    for (var m = 1; m <= MAXIT; m++) {
      var m2 = 2 * m;
      var aa = m * (b - m) * x / ((qam + m2) * (a + m2));
      d = 1 + aa * d; if (Math.abs(d) < FPMIN) d = FPMIN;
      c = 1 + aa / c; if (Math.abs(c) < FPMIN) c = FPMIN;
      d = 1 / d; h *= d * c;
      aa = -(a + m) * (qab + m) * x / ((a + m2) * (qap + m2));
      d = 1 + aa * d; if (Math.abs(d) < FPMIN) d = FPMIN;
      c = 1 + aa / c; if (Math.abs(c) < FPMIN) c = FPMIN;
      d = 1 / d; var del = d * c; h *= del;
      if (Math.abs(del - 1) < EPS) break;
    }
    return h;
  }
  function betai(a, b, x) {
    if (x <= 0) return 0;
    if (x >= 1) return 1;
    var bt = Math.exp(logGamma(a + b) - logGamma(a) - logGamma(b) +
      a * Math.log(x) + b * Math.log(1 - x));
    if (x < (a + 1) / (a + b + 2)) return bt * betacf(a, b, x) / a;
    return 1 - bt * betacf(b, a, 1 - x) / b;
  }
  function pava(y, n) {
    var blocks = [];
    for (var i = 0; i < y.length; i++) blocks.push({ idx: [i], val: y[i] / n[i], w: n[i] });
    var merged = true;
    while (merged) {
      merged = false;
      for (var b = 0; b < blocks.length - 1; b++) {
        if (blocks[b].val > blocks[b + 1].val) {
          var v = (blocks[b].val * blocks[b].w + blocks[b + 1].val * blocks[b + 1].w) /
            (blocks[b].w + blocks[b + 1].w);
          var w = blocks[b].w + blocks[b + 1].w;
          var idx = blocks[b].idx.concat(blocks[b + 1].idx);
          blocks[b] = { idx: idx, val: v, w: w };
          blocks.splice(b + 1, 1);
          merged = true; break;
        }
      }
    }
    var fit = new Array(y.length).fill(0);
    blocks.forEach(function (bl) { bl.idx.forEach(function (i) { fit[i] = bl.val; }); });
    return fit;
  }
  function trueMTD(p) {
    var d = p.map(function (x) { return Math.abs(x - PHI); });
    return d.indexOf(Math.min.apply(null, d));
  }
  function runTrial(p) {
    var J = p.length, n = new Array(J).fill(0), m = new Array(J).fill(0);
    var elim = new Array(J).fill(false), jmax = J - 1, j = 0, N = 0, term = false;
    while (N < 15 && !term) {
      if (jmax < 0) break;
      j = Math.min(j, jmax);
      var dlt = 0;
      for (var i = 0; i < 3; i++) if (Math.random() < p[j]) dlt++;
      n[j] += 3; m[j] += dlt; N += 3;
      if (n[j] >= 3 && 1 - betai(m[j] + 1, n[j] - m[j] + 1, PHI) > 0.95) {
        if (j === 0) { term = true; break; }
        for (var k = j; k < J; k++) elim[k] = true;
        jmax = j - 1; j = jmax; continue;
      }
      var phat = m[j] / n[j];
      if (j === jmax) { if (phat > L2 && j > 0) j--; }
      else if (j === 0) { if (phat <= L1 && jmax >= 1) j = 1; }
      else {
        if (phat <= L1 && j + 1 <= jmax) j++;
        else if (phat > L2 && j - 1 >= 0) j--;
      }
    }
    var cand = [];
    for (var q = 0; q < J; q++) if (!elim[q] && n[q] > 0) cand.push(q);
    if (!cand.length) return { sel: null, N: N, dlt: m.reduce(function (a, b) { return a + b; }, 0) };
    var fit = pava(cand.map(function (q) { return m[q]; }), cand.map(function (q) { return n[q]; }));
    var d = fit.map(function (x) { return Math.abs(x - PHI); });
    var best = d.indexOf(Math.min.apply(null, d));
    if (d.filter(function (x) { return x === d[best]; }).length > 1) {
      var allLow = fit.every(function (x) { return x < PHI; });
      var allHigh = fit.every(function (x) { return x > PHI; });
      if (allLow) best = fit.length - 1;
      else if (allHigh) best = 0;
    }
    return { sel: cand[best], N: N, dlt: m.reduce(function (a, b) { return a + b; }, 0), n: n };
  }
  function init() {
    var host = document.getElementById("viz-15-sim");
    var canvas = document.getElementById("v15-sim-chart");
    if (!host || !canvas || !window.Cases) return;
    var C = window.Cases;
    var scenarioSel = document.getElementById("v15-scenario");
    var runBtn = document.getElementById("v15-run");
    var bars = document.getElementById("v15-sim-bars");
    var read = document.getElementById("v15-sim-readout");
    function draw() {
      var sc = SC[scenarioSel.value];
      var p = sc.p, trueD = trueMTD(p), B = 600;
      var counts = [0, 0, 0, 0, 0], no = 0, sumN = 0, sumDlt = 0, sumAbove = 0;
      for (var b = 0; b < B; b++) {
        var r = runTrial(p);
        sumN += r.N; sumDlt += r.dlt;
        if (r.sel === null) no++;
        else {
          counts[r.sel]++;
          for (var q = 0; q < p.length; q++) if (q > trueD) sumAbove += r.n[q];
        }
      }
      var pct = counts.map(function (x) { return 100 * x / B; });
      var chart = new C.Chart(canvas, {
        height: 320,
        margin: { top: 20, right: 24, bottom: 54, left: 64 },
        xDomain: [0.5, 5.5], yDomain: [0, 100],
        xTickValues: [1, 2, 3, 4, 5], yTicks: 5,
        xFormat: function (v) { return "剂量 " + v; },
        yFormat: function (v) { return v.toFixed(0) + "%"; },
        xLabel: "最终选出的 MTD →",
        yLabel: "选择比例 →"
      }).setScales([], []).axes();
      for (var d = 0; d < 5; d++) {
        var h = pct[d];
        chart.rect(d + 0.65, 0, 0.7, h, { color: (d === trueD ? "var(--series-1)" : "var(--series-2)"), opacity: 0.85 });
      }
      chart.vline(trueD + 1, { color: "var(--series-1)", dash: "4 4" });
      var correct = 100 * counts[trueD] / B;
      bars.innerHTML = pct.map(function (x, i) {
        return '<span class="item"><span class="swatch" style="background:' + (i === trueD ? "var(--series-1)" : "var(--series-2)") + '"></span>剂量 ' + (i + 1) + '：' + x.toFixed(1) + '%</span>';
      }).join("") + '<span class="item"><span class="swatch" style="background:var(--series-3)"></span>未选出：' + (100 * no / B).toFixed(1) + '%</span>';
      read.innerHTML = "<b>" + sc.label + "场景（真实 p=" + p.map(function (x) { return (100 * x).toFixed(0) + "%"; }).join(", ") +
        "；真 MTD=剂量 " + (trueD + 1) + "）：</b>正确 MTD <b>" + correct.toFixed(1) +
        "%</b>；未选出 " + (100 * no / B).toFixed(1) + "%；平均样本 " + (sumN / B).toFixed(1) +
        "；平均 DLT 率 " + (100 * sumDlt / sumN).toFixed(1) + "%；高于真 MTD 的暴露占比 " +
        (100 * sumAbove / sumN).toFixed(1) + "%。" +
        " <br><b>读法：</b>这是教学模拟，用来展示「正确选择、样本量、过量暴露」三个运行特性；它不证明 BOIN 优于 3+3 或其他设计。原书的模拟比较见 Liu and Yuan (2015)、Ruppert et al. (2018)、Zhou et al. (2018)。";
    }
    runBtn.addEventListener("click", draw);
    scenarioSel.addEventListener("change", draw);
    draw();
  }
  (window.__viz = window.__viz || []).push(init);
})();
</script>
```

> **图 15.3 读法**：均衡场景的真实 MTD 是剂量 3；平台场景也是剂量 3；高毒场景是剂量 2。正确选择率不是「越高越好」的单一指标，必须和平均样本、平均 DLT、过量暴露一起看。**注意**：本图使用简化 PAVA 和 600 次模拟，数字会随随机种子波动；不能把某一次读数当设计保证。

### 15.5　讨论与结论（印刷 272–273）

Liu and Yuan（2015）用模拟评估 BOIN，并与其他剂量探索设计比较；Ruppert et al.（2018）、Zhou et al.（2018）也做了模拟比较。总体结论：在所考虑的情形中 BOIN 表现良好；部分结果见于 FDA 对 BOIN 的统计审阅（印刷 272–273）。

本章聚焦 Liu and Yuan（2015）原始 BOIN，并纳入 Liu and Yuan（2022）修订；原始 BOIN 的若干扩展见 Ananthakrishnan et al.（2022）。实施时要注意：

- **边界/剔除表要预先锁定**：方案、SAP、数据管理系统、统计编程都要用同一套表；不能入组后临时改阈值。
- **非信息性先验是默认，不是唯一**：若用不等权先验，必须报告 λ* 是否满足约束、如何做约束最小化，并模拟 Ⅰ 类错误/正确选择率。
- **3+3 不是 BOIN 的替代品**：BOIN 的边界来自错误概率最小化；3+3 的经验规则没有同样的理论保证，但两者都需要临床/监管判断。
- **MTD 选择与决策规则分开**：试验中用决策表；结束后用 PAVA/其他预设方法选 MTD；两者都要在方案中写清楚。
- **模拟要覆盖真实场景**：不同毒性曲线、目标 φ、队列大小、最大样本、先验、剔除规则；看正确 MTD、平均样本、平均 DLT、过量暴露，而不是只看「是否找到 MTD」。

## 小结：BOIN 的五件事

1. **三个假设**：目标、治疗不足、过度毒性（$\phi,\phi_1,\phi_2$）；
2. **两个边界**：$\lambda_1^*,\lambda_2^*$ 由错误决策概率最小化导出；非信息性先验下是常数；
3. **一条剔除规则**：$P(p_j\gt\phi\mid m_j)\gt0.95$ 且 $n_j\ge3$，剔除当前及更高剂量；
4. **一个决策表**：给定 $n_j,m_j$，查 E/D/R；边界情形改 R；
5. **一个 MTD 选择**：PAVA 保序 + 最接近 $\phi$ + 并列规则。

> **一句话**：BOIN 的简单是「预先算好边界」换来的；它的可靠性来自「错误概率最小化 + 剔除规则 + 模拟校准」，不是来自一个固定数字。

## 章节回顾

| 主题 | 关键问题 | 本讲工具 |
|---|---|---|
| 目标/假定 | MTD、单调毒性、疗效随毒性增加 | 15.1 |
| 三个假设 | $H_0/H_1/H_2$、$\phi/\phi_1/\phi_2$ | 式 (1)–(3) |
| 边界 | $\lambda_1^*,\lambda_2^*$ 一般/非信息性 | 式 (4)–(7)、图 15.1 |
| 决策规则 | E/D/R、$j=1$、$j=j_{\max}$ | 表 15.1 |
| 剔除 | Beta 后验、0.95、n≥3 | 式 (8)–(11) |
| MTD 选择 | PAVA、并列规则 | 15.1.4 |
| 错误概率 | $\alpha_1,\alpha_2$、约束最小化 | 式 (12)–(15) |
| 示例 1–4 | 先验不等权、λ* 违反约束 | 15.3 |
| 决策/剔除表 | n=3..15、表 15.11 | 15.4、图 15.2 |
| 运行特性 | 正确 MTD、样本、DLT、过量暴露 | 图 15.3 |
| 讨论 | 模拟、FDA 审阅、扩展 | 15.5 |

## 项目复核清单

1. **目标 φ 是否有临床依据？** 不是默认 25% 就适合所有项目。
2. **φ₁、φ₂ 是否只取 0.6φ/1.4φ？** 40% 偏离是默认；若临床认为可接受的区间不同，要改并模拟。
3. **剂量数 J、起始剂量、最大样本、队列大小是否预设？** 这些直接影响表 15.11 和运行特性。
4. **DLT 定义、评估窗口、归因规则是否明确？** 边界只对明确的 DLT 定义有效。
5. **是否使用非信息性先验？** 若用不等权先验，λ* 可能违反约束；必须检查并做约束最小化。
6. **边界表是否锁定/QC？** 方案、SAP、EDC、统计程序一致；避免「现场算边界」。
7. **剔除规则是否覆盖决策？** 若剔除触发，不能再「保持」或「递增」。
8. **最大样本到达时如何收尾？** 提前终止/最大 N 的 MTD 选择规则要预设。
9. **MTD 选择方法是否预设？** PAVA + 并列规则；或预设 logistic 等替代；不能看到数据后再选。
10. **模拟是否覆盖运行特性？** 正确 MTD、平均样本、平均 DLT、过量暴露；不要只看正确率。
11. **先验/场景是否覆盖最坏情形？** 平台、陡峭、高毒、低毒；不同 φ；不同队列大小。
12. **是否与 3+3/其他设计比较？** 比较要同 DLT 定义、同样本上限、同目标；不能只挑有利场景。
13. **监管沟通是否早期？** FDA Fit-for-Purpose 审阅/指南、方案会议；BOIN 软件版本/边界表要可追溯。
14. **安全监测是否独立？** DLT 实时判定、剂量决策与 DSMB/安全委员会职责分开。
15. **文档是否完整？** 假设、先验、边界、剔除表、模拟代码、随机种子、敏感性分析。

## 练习

<div class="exercise">
<div class="ex-num">练习 15.1　BOIN 的目标与假定</div>
<p>BOIN 的目标是什么？单调毒性假定和「疗效随毒性增加」假定各起什么作用？</p>
<details><summary>展开答案</summary>
<div>
<p>目标是在 J 个剂量中找 DLT 概率最接近目标 φ 的 MTD。单调毒性 $p_1≤…≤p_J$ 保证剂量排序有意义、PAVA/MTD 选择合理；疗效随毒性增加是书里的建模假定，用于支持「更高剂量可能更有效」，但临床上皮疹等毒性是否等同疗效需具体判断。</p>
</div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 15.2　φ₁、φ₂ 与 40% 偏离</div>
<p>默认 φ₁=0.6φ、φ₂=1.4φ 意味着什么？为什么不能无条件套用？</p>
<details><summary>展开答案</summary>
<div>
<p>φ₁ 是仍视为治疗不足、应递增的最大毒性率；φ₂ 是视为过度毒性、应递减的最小毒性率。默认相对 φ 偏离 40%，是 Liu–Yuan 的实用默认；不同疾病/药物可接受的毒性区间可能不同，需临床判断并模拟，不能把 40% 当法规。</p>
</div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 15.3　三个假设与行动</div>
<p>写出 H₀/H₁/H₂、先验 π₀/π₁/π₂，以及每个假设下的正确/错误行动。</p>
<details><summary>展开答案</summary>
<div>
<p>H₀:p=φ（目标，正确 R，错误 E/D）；H₁:p=φ₁（治疗不足，正确 E，错误 R/D）；H₂:p=φ₂（过度毒性，正确 D，错误 E/R）。π₀+π₁+π₂=1，均为正；一般先验可不等权。</p>
</div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 15.4　一般边界 vs 非信息性边界</div>
<p>式 (4) 与式 (6) 有什么区别？为什么非信息性先验下边界与 n 无关？</p>
<details><summary>展开答案</summary>
<div>
<p>式 (4) 含 $n_i^{-1}\log(\pi_1/\pi_0)$ 和 $n_i^{-1}\log(\pi_0/\pi_2)$，边界依赖 n 与先验；式 (6) 在 π 全为 1/3 时对数项为 0，只剩 φ、φ₁、φ₂，故与 n、剂量无关。</p>
</div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 15.5　α 分量为什么可为负</div>
<p>表 15.2 的 −0.0641、−0.0491 是负概率吗？如何理解？</p>
<details><summary>展开答案</summary>
<div>
<p>不是。α₁、α₂ 是两个加权二项 CDF 之差，是错误决策概率的组成项；加上 π₀+π₁ 后才得到非负总错误概率。负值只表示在对应区间内这一分量对总错误的贡献为负，不代表概率为负。</p>
</div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 15.6　表 15.1 的三种情形</div>
<p>中间剂量、j=1、j=jmax 的决策规则各是什么？为什么要特殊处理？</p>
<details><summary>展开答案</summary>
<div>
<p>中间：p̂≤λ₁ E，p̂>λ₂ D，否则 R。j=1：p̂≤λ₁ E 到 2，否则 R（不能递减）。j=jmax：p̂>λ₂ D 到 j-1，否则 R（不能递增）。特殊处理是因为边界剂量没有相应的递增/递减动作。</p>
</div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 15.7　剔除规则</div>
<p>写出剔除规则和 n=3 时的阈值。为什么 m=2 不剔除？</p>
<details><summary>展开答案</summary>
<div>
<p>规则：P(p_j>φ|m_j)>0.95 且 n_j≥3，剔除 j 及更高剂量；j=1 则终止。n=3、φ=.25 时 m=3 的 P=.9961 剔除；m=2 的 P=.9492<.95，不剔除。阈值严格大于 .95。</p>
</div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 15.8　示例 1 的决策</div>
<p>示例 1 的 λ₁、λ₂ 是多少？n=3、m=0/1/2/3 时中间剂量各做什么？</p>
<details><summary>展开答案</summary>
<div>
<p>λ₁≈0.1968，λ₂≈0.2984。m=0（p̂=0）E；m=1/2/3（p̂=1/3,2/3,1）均 D；没有 R。剔除规则在 m=3 时覆盖决策，剔除 j 及更高剂量（j=1 则终止）。</p>
</div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 15.9　示例 2–4 的约束</div>
<p>示例 2–4 的 λ* 为什么不能直接用？约束最小化后的最小错误概率各是多少？</p>
<details><summary>展开答案</summary>
<div>
<p>示例 2 λ₁=.1968>λ₂=.0984；示例 3 λ₁=.5601>λ₂=.2984；示例 4 λ₁=.1968>λ₂=-.1834。均违反 λ₁≤λ₂，必须约束最小化；约束下最小总错误概率分别 .5256、.4599、.4838。</p>
</div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 15.10　实施与模拟</div>
<p>用表 15.11 说明 n=6、m=3 时中间剂量做什么；设计模拟应看哪些运行特性？</p>
<details><summary>展开答案</summary>
<div>
<p>n=6：递增若 m≤1，递减若 m≥2，剔除若 m≥4；m=3 不剔除且≥2，故 D。模拟应看正确 MTD 选择率、平均样本量、平均 DLT 率、高于真 MTD 的暴露比例，并覆盖不同毒性曲线、φ、队列大小、先验和剔除规则。</p>
</div>
</details>
</div>

## 英汉术语

| 英文 | 中文 | 一句话 |
|---|---|---|
| Bayesian Optimal Interval (BOIN) design | 贝叶斯最优区间设计 | 用边界表做剂量递增/递减 |
| maximum tolerated dose (MTD) | 最大耐受剂量 | 毒性率最接近目标 φ 的剂量 |
| dose-limiting toxicity (DLT) | 剂量限制性毒性 | 预设的毒性事件 |
| target toxicity probability (φ) | 目标毒性概率 | MTD 的目标 DLT 率 |
| subtherapeutic | 治疗不足 | p 低于 φ₁，应递增 |
| overly toxic | 过度毒性 | p 高于 φ₂，应递减 |
| escalation boundary (λ₁) | 递增边界 | p̂≤λ₁ → E |
| deescalation boundary (λ₂) | 递减边界 | p̂>λ₂ → D |
| retain | 保持 | 不递增不递减 |
| dose elimination rule | 剂量剔除规则 | 后验 P(p>φ|m)>0.95 剔除 |
| point hypothesis | 点假设 | p=φ/φ₁/φ₂ |
| prior probability (π₀,π₁,π₂) | 先验概率 | 三个假设的权重 |
| noninformative prior | 非信息性先验 | π 全为 1/3 |
| decision error probability | 决策错误概率 | 加权错误行动概率 |
| alpha component (α₁,α₂) | 错误概率分量 | 可以为负，不是概率 |
| constraint λ₁≤λ₂ | 边界约束 | 防止区间错乱 |
| pooled adjacent violators algorithm (PAVA) | 相邻违规值合并算法 | 保序回归 |
| isotonic estimate | 保序估计 | 单调化后的毒性估计 |
| cohort | 队列 | 一次治疗的 3 人等 |
| maximum sample size | 最大样本量 | 试验终止上限 |
| jmax | 最高未剔除剂量 | 当前可分配的最高剂量 |
| dose level | 剂量水平 | 1..J |
| simulation | 模拟 | 评估运行特性 |
| operating characteristics | 运行特性 | 正确选择/样本/毒性 |
| overdose exposure | 过量暴露 | 高于真 MTD 的受试者比例 |
| extension | 扩展 | 原始 BOIN 的变体 |
| Fit-for-Purpose | 适用目的 | FDA 药物开发工具审评 |
| local BOIN | 局部 BOIN | 本文重点 |
| global BOIN | 全局 BOIN | Liu–Yuan 另一版本 |
| DLT rate | DLT 率 | m/n |
| dose escalation | 剂量递增 | E |
| dose deescalation | 剂量递减 | D |
| decision table | 决策表 | n/m → E/D/R |
| boundary table | 边界表 | get.boundary 生成 |
| safety monitoring | 安全监测 | DLT 判定与 DSMB |

## 易错点

1. **把 BOIN 当 3+3 的替代品**。BOIN 的理论来自错误概率最小化；3+3 是经验规则；两者不能混用边界。
2. **把 φ₁、φ₂ 的 40% 偏离当法规**。它是默认；具体项目需临床/统计/监管判断。
3. **把 α₁、α₂ 当概率**。它们可为负；总错误概率才非负。
4. **忽略 λ₁≤λ₂ 约束**。不等权先验可能给出 λ₁*>λ₂*；直接使用会错乱决策区间。
5. **把非信息性边界套到所有先验**。不等权先验边界依赖 n、π；必须用式 (4) 并检查约束。
6. **把剔除规则和决策边界用同一个先验**。决策用三点先验；剔除用 Beta(1,1)。
7. **把 P=0.9492 当 >0.95**。n=3、m=2 不剔除；阈值严格大于。
8. **剔除后还按原决策表递增/保持**。剔除覆盖决策；j=1 剔除则终止。
9. **忽略 j=1/jmax 的边界情形**。没有递减/递增动作；规则要改成 R。
10. **试验中临时改边界/剔除阈值**。必须预设、锁定、QC；否则运行特性失效。
11. **MTD 选择看原始 p̂ 不看 PAVA**。原始比例可能违反单调；PAVA 是预设步骤。
12. **并列规则不预设**。等于 φ 的并列要在方案中写清；不能看完数据再选。
13. **模拟只看正确率**。还要看平均样本、平均 DLT、过量暴露；正确率高但过量暴露大也不是好设计。
14. **模拟场景只挑有利的**。要覆盖平台、陡峭、高毒、低毒、不同 φ/队列/先验。
15. **把最大样本 15/5 队列当通用**。示例只是示例；实际 J、N、队列大小由项目决定。
16. **把教学模拟当原书结果**。图 15.3 是独立教学模拟，不是 Liu–Yuan 的模拟复现。

## 原书问题记录

1. **表 15.2/15.6 的 caption 变量笔误**（印刷 260、266）：英文 caption 写 $\alpha_{2j}(\lambda_1)$，实际表列是 $\alpha_{2j}(\lambda_2)$。第 15 讲按表列含义使用（#59）。
2. **示例 3 决策规则中的 `\hat p_j\in0` 笔误**（印刷 266）：应为 $\hat p_j=0$；翻译/排版把等号写成集合符号。第 15 讲按 $=0$ 解释（#60）。
3. **负 α 值不是概率**（印刷 260–269）：表 15.2/15.4/15.6/15.8 出现负值，书里未特别警告；第 15 讲明确说明这是错误概率分量（#61）。
4. **FDA Fit-for-Purpose 审阅与 2022 修订有时效性**（印刷 248）：具体审阅结论/网站/指南可能更新；第 15 讲标为「书中时间线」（#62）。
5. **BOIN R 包未安装**：本机没有 `BOIN`；第 15 讲的边界/剔除表/模拟均为手写公式实现，不冒充 `get.boundary`/`select.mtd` 输出（#63）。
6. **「疗效随毒性单调增加」是建模假定**（印刷 249）：不是所有药物/毒性都成立；第 15 讲标为设计假定，不当作临床事实（#64）。
7. **示例 2–4 的先验权重无临床选择理由**（印刷 264–269）：书里只给数值例子，未说明为什么选这些 π；第 15 讲把它们当「演示约束最小化」的数值示例，不当作推荐先验（#65）。

## 复习清单

- [ ] 能说出 BOIN 的目标、J、p 单调、MTD
- [ ] 能写 φ₁=0.6φ、φ₂=1.4φ
- [ ] 能写 H₀/H₁/H₂ 与 π₀/π₁/π₂
- [ ] 能画/解释表 15.1 的三种情形
- [ ] 能写一般 λ₁*/λ₂* 公式
- [ ] 能写非信息性 λ₁*/λ₂* 公式与不等式
- [ ] 能解释 α₁/α₂ 可为负
- [ ] 能写剔除规则与 Beta 后验
- [ ] 能算 n=3 的 P 值与阈值
- [ ] 能复述示例 1 的决策
- [ ] 能比较示例 1–4 的约束
- [ ] 能读表 15.10/15.11
- [ ] 能说出 PAVA 与并列规则
- [ ] 能说出模拟运行特性
- [ ] 能列出至少十项复核问题

## 下一讲

第 16 章 **创新临床试验设计中的项目管理**（印刷 274–282，PDF 285–293；译本 `chapter24.html`）。第 15 章讲「剂量决策的统计边界」；第 16 章转向「项目怎么把创新设计落地」：PMBOK 十二原则、范围/利益相关方/风险/沟通。两章共同点：**再好的设计，没有可执行的边界表和项目治理，也落不了地。**

> **读法建议**：先读 15.1.1 和表 15.1，抓住 E/D/R 与三种边界情形；再读 15.1.2 的式 (4)–(7)，理解非信息性先验为什么让边界变简单；然后读 15.1.3 的剔除规则（注意两个先验不同）；最后读 15.3–15.4 的示例/表 15.11，并用图 15.2 查表、图 15.3 看运行特性。**这一章最重要的不是背公式，而是养成「先检查 λ₁≤λ₂、再锁定边界表、用模拟看正确选择/样本/过量暴露」的顺序。**

