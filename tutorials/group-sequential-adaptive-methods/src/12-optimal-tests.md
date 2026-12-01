# 第 12 章　最优成组序贯检验

## 学习目标

读完这一讲，你应该能够：

1. 说清“最优成组序贯检验”中的“最优”相对于什么准则、什么约束、什么先验或权重而言，为什么不存在脱离语境的唯一最优设计。
2. 写出 (12.1)–(12.3) 的 Bayes 风险，解释决策损失 $d_1,d_2$ 与抽样代价 $c(\theta)$ 各自扮演什么角色。
3. 说明为什么带错误率约束的频率派最优化可以转化为一个 Bayes 序贯决策问题，并能用拉格朗日乘子／支撑超平面的语言解释这种转化。
4. 写出动态规划的终端值与逆向递推，理解停止边界是“立即停止”和“继续”的价值相等的点。
5. 读懂表 12.1 的 $U$ 形曲线：为什么平均期望信息先随 $R$ 下降、后又上升，为什么最优 $R$ 随 $K$ 增大而右移。
6. 区分三类优化：固定信息量序列下优化边界、优化信息量水平（组规模）、让未来组规模依数据而定。
7. 读懂表 12.2–12.4 中六类设计 A–F 的差别，并量化“优化组规模”与“优化边界”各自带来多少收益。
8. 解释表 12.4 中为什么针对 $4\delta$ 优化的设计会在 $\theta=\delta$ 处明显变差，这是“为极端效应优化会损害温和效应”的具体证据。
9. 说明 Schmitz 设计为什么是“自适应”的，却不是第 24 章意义上的“灵活”的；这两件事不能混为一谈。
10. 用表 12.5 判断“增加一次分析”和“让组规模自适应”哪一个更划算，并给出有条件的建议。
11. 用 R 复算 $K=2$ 的最优边界与表 12.1 的 $K=2$ 行，核对 $\alpha,\beta$ 与平均期望信息。
12. 把本章的最优设计当作基准，而不是当作所有试验都该照搬的模板。

## 先修检查

这一章把前面几条线接在一起。读之前请确认：

- **典型联合分布**：$Z_k\sim N(\theta\sqrt{\mathcal I_k},1)$，增量独立，$\operatorname{Cov}(Z_j,Z_k)=\sqrt{\mathcal I_j/\mathcal I_k}$（第 3 章）。
- **固定样本信息量**：单侧检验 $H_0:\theta\le 0$ 对 $H_A:\theta>0$，在 $\theta=\delta$ 处功效 $1-\beta$，则
  \[
  \mathcal I_{f,1}=\frac{(z_{1-\alpha}+z_{1-\beta})^2}{\delta^2}.
  \]
  当 $\delta=1,\alpha=0.025,\beta=0.1$ 时 $\mathcal I_{f,1}=10.507$；当功效为 $0.8$（$\beta=0.2$）时 $\mathcal I_{f,1}=7.849$。这两个数在本章的不同表里反复出现，别混用。
- **膨胀因子**：$\mathcal I_{\max}=R\,\mathcal I_{f,1}$，等距分析时 $\mathcal I_k=(k/K)R\,\mathcal I_{f,1}$。
- **错误消耗**：第 8 章的 $\rho$ 族 $f(t)=\min\{\alpha,\alpha t^\rho\}$、$g(t)=\min\{\beta,\beta t^\rho\}$。
- **条件效能与预测效能**：第 11 章的 (11.18)–(11.22)，以及“在无效边界上条件效能很低”这一事实。
- **约束优化**：拉格朗日乘子；动态规划／逆向归纳。若这两样不熟，下面会给出够用的补充，不要求先修最优化理论。

缺先修时的最短补充：

> 约束优化里，想最小化 $f(x)$ 同时满足 $g_1(x)=\alpha$、$g_2(x)=\beta$，可以写拉格朗日函数 $f+\lambda_1(g_1-\alpha)+\lambda_2(g_2-\beta)$。固定乘子后，它就是一个无约束问题；调乘子直到约束被满足。本章的 $d_1,d_2$ 就扮演 $\lambda_1,\lambda_2$ 的角色。动态规划则是从最后一次分析往回算：在每个可能的数据点上，比较“现在停”与“继续”的期望未来代价，取较小者。

---

## 12.1 在成组序贯设计类中优化

### 12.1.1 “最优”首先是一个准则问题

前几章介绍了许多成组序贯设计：Pocock 常数边界、O'Brien–Fleming 的 $1/\sqrt t$ 边界、Wang–Tsiatis 族、幂函数族、$\rho$ 族与 Gamma 族错误消耗、重复置信区间导出的检验。它们都能控制 $\alpha$，也都能在 $\theta=\delta$ 处达到指定功效，但期中停止的性质不同。

如果期中监查的目标是“在治疗效应确实很大时尽早停”，一个自然的问题是：**在所有满足 $\alpha$ 与功效约束的设计里，哪一个停止得最早？** 但“最早”需要量化。原书选择

\[
E_\theta(\mathcal I_T)
\]

作为准则，其中 $T$ 是试验终止时的分析编号，$\mathcal I_T$ 是终止时的观测信息量。它的含义是：在真实参数为 $\theta$ 时，试验平均要积累多少信息才停止。

为什么用信息量而不是直接用人均样本量？

- 若每个受试者的应答相对于总研究时长很短，观测信息近似与样本量成正比，最小化 $E_\theta(\mathcal I_T)$ 等价于最小化期望样本量。
- 在事件发生时间（TTE）研究中，信息近似与事件数成正比，$\mathcal I_T$ 可以作为研究时长或事件数的替代。
- 若应答有显著延迟（例如基线到治疗后 12 个月的变化），$\mathcal I_T$ 与样本量、日历时间的关系变复杂；第 14 章会专门处理延迟应答下的设计，本章的准则不能直接搬过去。

> **作者观点（§12.1，印刷页 248）：** 最优设计既可以直接使用，也可以作为基准，用来评估那些因其他理由（实施方便、监管偏好、边界易解释）而更有吸引力的设计。本书反复采用后者：先算一个“最好能好到什么程度”，再看实际设计离它多远。

这句话很重要。最优设计往往边界形状古怪、难以向监查委员会解释；它的主要价值是给出**效率上限**，而不是取代所有设计。

### 12.1.2 三类优化，难度递增

原书把问题分成三层：

1. **固定信息量序列，优化停止边界。** 给定 $K$、$R$ 与等距的 $\mathcal I_1,\ldots,\mathcal I_K$，寻找使准则最小的 $(a_k,b_k)$。这是 §12.2。
2. **同时优化信息量水平。** 允许 $\mathcal I_1,\ldots,\mathcal I_K$ 不等距，甚至把 $R$ 也作为设计变量。这是 §12.3。
3. **让未来的组规模依当前数据而定。** 即 $\mathcal I_{k+1}$ 与 $(a_{k+1},b_{k+1})$ 是当前 $z_k$ 的函数。这是 §12.4 的 Schmitz 设计。

这三层的计算复杂度依次上升，但结论有一个共同点：**从固定样本设计迈出第一步的收益最大，后面越来越小。** 等距、至多五次分析的设计已经拿到了提前停止的绝大部分好处。

### 12.1.3 设计类与约束的写法

本章大部分内容考虑单侧检验

\[
H_0:\theta\le 0\quad\text{对}\quad H_A:\theta>0,
\]

显著性水平 $\alpha$，在 $\theta=\delta$ 处功效 $1-\beta$。分析在

\[
\mathcal I_k=\frac{k}{K}R\,\mathcal I_{f,1},\qquad k=1,\ldots,K
\]

进行。检验仍取第 5 章的形式：若 $a_k<Z_k<b_k$ 则继续；若 $Z_k\ge b_k$ 拒绝 $H_0$；若 $Z_k\le a_k$ 接受 $H_0$。最后一次分析没有“继续”，所以 $a_K=b_K$。

约束是

\[
\Pr_{\theta=0}\{\text{拒绝 }H_0\}=\alpha,\qquad
\Pr_{\theta=\delta}\{\text{接受 }H_0\}=\beta.
\]

在这个设计类里，边界不是任意函数，而是 $2K$ 个数（最后一条 $a_K=b_K$ 减一个）。直接对 $2K-1$ 维做约束优化可行，但随着 $K$ 增大，数值会变得困难，而且很难保证找到全局最优。原书采用的 Bayes 决策路线，把问题变成一串低维动态规划，效率高得多。

---

## 12.2 固定信息量水平序列下的最优化

### 12.2.1 把约束优化写成 Bayes 风险

先看一个最直观的目标：只最小化 $\theta=\delta/2$ 处的期望信息 $E_{\delta/2}(\mathcal I_T)$，同时要求 $\alpha$ 与 $\beta$ 精确成立。

原书构造如下 Bayes 序贯决策问题（印刷页 249–250）：

- $\theta$ 取三点先验
  \[
  \pi(0)=\pi(\delta/2)=\pi(\delta)=\frac13.
  \]
- 终止时有两个决定：$D_0$ 表示“$\theta\le 0$”（接受 $H_0$），$D_1$ 表示“$\theta>0$”（拒绝 $H_0$）。
- 损失函数只在下述两种错误时非零：
  \[
  L(D_1,0)=d_1,\qquad L(D_0,\delta)=d_2,
  \]
  其余 $L(D,\theta)=0$。
- 每单位信息的抽样代价为 $c(\theta)$，总代价 $c(\theta)\mathcal I_T$；设
  \[
  c(0)=c(\delta)=0,\qquad c(\delta/2)=1.
  \]

于是期望总代价为

\[
\frac13\left\{E_{\delta/2}(\mathcal I_T)
+d_1\Pr_0\{D_1\}
+d_2\Pr_\delta\{D_0\}\right\}.
\tag{12.1}
\]

对任意一对 $(d_1,d_2)$，这个 Bayes 问题都可以用动态规划求解。关键在于：**调 $d_1,d_2$，直到 Bayes 最优规则恰好满足**

\[
\Pr_0\{D_1\}=\alpha,\qquad
\Pr_\delta\{D_0\}=\beta.
\tag{12.2}
\]

设这样的乘子为 $d_1^*,d_2^*$。原书给出一个简短的反证：如果存在另一个也满足 (12.2) 的规则，其 $E_{\delta/2}(\mathcal I_T)$ 更低，那么它在 $d_1=d_1^*,d_2=d_2^*$ 时会使 (12.1) 更小，与“该 Bayes 规则最优”矛盾。因此，这个 Bayes 规则就是原约束问题的最优解。

> **教学补充：这就是拉格朗日乘子。** 把 (12.1) 乘以 3，约束写成 $g_1=\Pr_0\{D_1\}-\alpha=0$、$g_2=\Pr_\delta\{D_0\}-\beta=0$，则 $3\times(12.1)=E_{\delta/2}(\mathcal I_T)+d_1g_1+d_2g_2+\text{常数}$。固定 $d_1,d_2$ 后，最小化左边就是最小化一个无约束的 Bayes 风险；调 $d_1,d_2$ 使 $g_1=g_2=0$，就回到约束问题。原书所说的“拉格朗日方法”，具体就是这一步。

这里最容易误解的一点是：**$d_1,d_2$ 不是先验信念，也不是把 $\alpha,\beta$ 直接当作损失。** 它们是计算用的乘子。$d_1$ 大，表示“错误拒绝的代价高”，Bayes 规则会把拒绝边界推高，$\alpha$ 变小；$d_2$ 大，表示“错误接受的代价高”，接受边界会压低，$\beta$ 变小。最终的值由约束反解出来，不是事先主观给定。

### 12.2.2 动态规划：边界从哪里来

原书把计算细节放到 §31.6.1（印刷页 570 以后），这里给出够用的递推。它是本章所有“最优边界”背后的引擎。

设在第 $k$ 次分析观察到 $Z_k=z$，记后验分布为 $p_k(\theta\mid z)$。定义 $V_k(z)$ 为“已经到达第 $k$ 次分析、当前值为 $z$ 时，从此刻起的最小期望未来代价”（不含已经花掉的信息）。终端没有未来抽样，只有决定损失：

\[
V_K(z)=\min\left\{d_1\,p_K(0\mid z),\;d_2\,p_K(\delta\mid z)\right\}.
\tag{T12.1}
\]

若 $d_1p_K(0\mid z)<d_2p_K(\delta\mid z)$，选 $D_1$（拒绝）；否则选 $D_0$（接受）。两者的分界点就是最终边界 $b_K$（在单侧检验里 $a_K=b_K$）。

对 $k<K$，立即停止的代价是

\[
S_k(z)=\min\left\{d_1\,p_k(0\mid z),\;d_2\,p_k(\delta\mid z)\right\}.
\]

继续的代价包括两部分：从 $\mathcal I_k$ 增加到 $\mathcal I_{k+1}$ 的抽样代价，以及到达 $Z_{k+1}$ 后的未来代价：

\[
C_k(z)=\mathbb E\left[
c(\theta)(\mathcal I_{k+1}-\mathcal I_k)+V_{k+1}(Z_{k+1})
\;\middle|\;Z_k=z\right].
\tag{T12.2}
\]

于是

\[
V_k(z)=\min\{S_k(z),C_k(z)\}.
\tag{T12.3}
\]

若 $S_k(z)<C_k(z)$，停止；否则继续。使 $S_k(z)=C_k(z)$ 的 $z$ 就是边界 $a_k,b_k$。由于后验在 $z$ 上连续，通常得到两条边界，中间是继续域。

> **编号说明：** (T12.1)–(T12.3) 是本讲为动态规划补的编号，不占原书正文的 (12.3)；原书把这段计算放在 §31.6.1。这样既保留原书 (12.1)–(12.6) 的编号，又避免与 (12.3) 的积分风险混淆。

> **教学补充：为什么这会产生“边界”，而不是一张任意停止表？** 因为模型是典范联合分布，$Z_k$ 是充分统计量，后验只通过当前 $z$ 影响未来；而在本书的模型与正则条件下，$S_k(z)$ 与 $C_k(z)$ 最多在两个点相交，中间是继续域。实际计算时用 $z$ 网格、正态转移核与插值求 $V_{k+1}$，再用前向递推核对 $\alpha,\beta$。网格越细，边界越准，但 $K$ 大时状态空间增长很快。

这个递推也解释了第 11 章留下的问题：**怎样设定一致的条件下效能阈值，才能得到最优无效边界？** 在动态规划里，继续的代价 $C_k(z)$ 含有“若继续，最终拒绝的概率”与“现在停止节省的抽样代价”的比较；这些量是在后验下算的，正是预测效能。因此，最优无效边界可以看作由先验与代价函数内生出来的、跨分析一致的预测效能阈值，而不是每个分析各拍一个数。

### 12.2.3 积分准则与表 12.1

只在 $\theta=\delta/2$ 一点最小化，可能得到一个在该点很好、在相邻 $\theta$ 很差的“针尖最优”。更稳健的准则是对 $\theta$ 的整个范围加权：

\[
\int f(\theta)E_\theta(\mathcal I_T)\,d\theta,
\]

其中 $f(\theta)$ 是 $N(\delta,\delta^2/4)$ 的密度。这个密度把主要权重放在 $0$ 到 $2\delta$ 之间，均值在 $\delta$，标准差 $\delta/2$。

原书构造的先验是：

- 在 $\theta=0$ 与 $\theta=\delta$ 各放 $1/3$ 的质点，用来施加两条错误率约束；
- 剩下的 $1/3$ 按密度 $f(\theta)/3$ 连续分布，用来定义积分准则；
- 抽样代价在连续部分为每单位信息 $1$，在两个质点上为 $0$；决策损失仍只在 $0$ 与 $\delta$ 处非零。

于是 Bayes 风险为

\[
\frac13\left\{
\int f(\theta)E_\theta(\mathcal I_T)\,d\theta
+d_1\Pr_0\{D_1\}
+d_2\Pr_\delta\{D_0\}
\right\}.
\tag{12.3}
\]

调 $d_1,d_2$ 使 (12.2) 成立，就得到在所有满足 $\alpha,\beta$ 的设计中最小化积分准则的设计。表 12.1 复现了 Jennison & Turnbull (2011) 表 5.5 的结果。

**表 12.1　积分准则 $\int f(\theta)E_\theta(\mathcal I_T)d\theta$ 的最小值（占 $\mathcal I_{f,1}$ 的百分比）**

设定：单侧检验，$\alpha=0.025$，在 $\theta=\delta$ 处功效 $0.9$，$K$ 个等距信息量水平，$\mathcal I_{\max}=R\,\mathcal I_{f,1}$。$f$ 为 $N(\delta,\delta^2/4)$ 密度。

| $K$ | $R=1.01$ | $R=1.05$ | $R=1.1$ | $R=1.15$ | $R=1.2$ | $R=1.3$ | 最小值 |
|---:|---:|---:|---:|---:|---:|---:|---|
| 2 | 79.3 | 74.7 | 73.8 | 74.1 | 74.8 | 77.1 | 73.8 at $R=1.11$ |
| 3 | 74.8 | 69.0 | 67.0 | 66.3 | 66.1 | 66.6 | 66.1 at $R=1.20$ |
| 4 | 72.5 | 66.5 | 64.2 | 63.2 | 62.7 | 62.5 | 62.5 at $R=1.27$ |
| 5 | 71.1 | 65.1 | 62.7 | 61.5 | 60.9 | 60.5 | 60.5 at $R=1.32$ |
| 10 | 68.2 | 62.1 | 59.5 | 58.2 | 57.5 | 56.7 | 56.4 at $R=1.46$ |
| 20 | 66.8 | 60.6 | 58.0 | 56.6 | 55.8 | 54.8 | 54.2 at $R=1.59$ |

> **数据来源：** 原书表 12.1（印刷页 251）。表中数值是 $100\times\int f(\theta)E_\theta(\mathcal I_T)d\theta/\mathcal I_{f,1}$。$K=2$ 行已在本讲 R 脚本中独立复算，六个 $R$ 值分别得到 79.30、74.71、73.79、74.06、74.84、77.15，与表中 79.3、74.7、73.8、74.1、74.8、77.1 一致到 $0.1$。

### 交互演示：图 12.1　膨胀因子与平均期望信息

```html
<div class="viz" data-viz>
  <div class="viz-head">
    <p class="viz-title">图 12.1　平均期望信息随膨胀因子 R 的变化</p>
    <p class="viz-sub">本图用原书表 12.1 的数据重绘，不是原书图 12.1 的四族曲线；纵轴为 $\int f(\theta)E_\theta(\mathcal I_T)d\theta$ 占 $\mathcal I_{f,1}$ 的百分比。切换 $K$，观察曲线最低点与 $R^*$ 的移动。</p>
  </div>
  <div class="viz-body">
    <div class="viz-controls">
      <div class="ctl">
        <label for="v121-k">分析次数 K</label>
        <select id="v121-k">
          <option value="2">2</option>
          <option value="3">3</option>
          <option value="4">4</option>
          <option value="5" selected>5</option>
          <option value="10">10</option>
          <option value="20">20</option>
        </select>
      </div>
    </div>
    <div id="v121-chart"></div>
    <div class="viz-readout" id="v121-readout"></div>
    <div class="viz-legend">
      <span class="item"><span class="swatch" style="background:var(--series-1)"></span>平均期望信息</span>
      <span class="item"><span class="swatch" style="background:var(--series-3)"></span>该 K 下的最优 R</span>
    </div>
  </div>
</div>
<script>
(function () {
  function init() {
    var host = document.getElementById("v121-chart");
    if (!host || !window.Sequential) return;
    var S = window.Sequential;
    var sel = document.getElementById("v121-k");
    var read = document.getElementById("v121-readout");
    var data = {
      "2": { R: [1.01, 1.05, 1.10, 1.15, 1.20, 1.30], E: [79.3, 74.7, 73.8, 74.1, 74.8, 77.1], minR: 1.11, minE: 73.8 },
      "3": { R: [1.01, 1.05, 1.10, 1.15, 1.20, 1.30], E: [74.8, 69.0, 67.0, 66.3, 66.1, 66.6], minR: 1.20, minE: 66.1 },
      "4": { R: [1.01, 1.05, 1.10, 1.15, 1.20, 1.30], E: [72.5, 66.5, 64.2, 63.2, 62.7, 62.5], minR: 1.27, minE: 62.5 },
      "5": { R: [1.01, 1.05, 1.10, 1.15, 1.20, 1.30], E: [71.1, 65.1, 62.7, 61.5, 60.9, 60.5], minR: 1.32, minE: 60.5 },
      "10": { R: [1.01, 1.05, 1.10, 1.15, 1.20, 1.30], E: [68.2, 62.1, 59.5, 58.2, 57.5, 56.7], minR: 1.46, minE: 56.4 },
      "20": { R: [1.01, 1.05, 1.10, 1.15, 1.20, 1.30], E: [66.8, 60.6, 58.0, 56.6, 55.8, 54.8], minR: 1.59, minE: 54.2 }
    };
    function draw() {
      host.innerHTML = "";
      var k = sel.value;
      var d = data[k];
      var chart = new S.Chart(host, {
        height: 320,
        margin: { top: 18, right: 28, bottom: 52, left: 76 },
        xLabel: "膨胀因子 R",
        yLabel: "平均期望信息（% of I_f,1）",
        xDomain: [1.0, 1.32], yDomain: [50, 82],
        xTicks: 5, yTicks: 6,
        xFormat: function (v) { return v.toFixed(2); },
        yFormat: function (v) { return v.toFixed(0); }
      });
      chart.setScales([1.0, 1.32], [50, 82]).axes();
      chart.vline(d.minR, { color: "var(--series-3)", dash: "4 4", label: "R*=" + d.minR.toFixed(2) });
      var pts = [];
      for (var i = 0; i < d.R.length; i++) pts.push([d.R[i], d.E[i]]);
      chart.line(pts, { color: "var(--series-1)", width: 2.2 });
      chart.dots(pts, { color: "var(--series-1)", r: 4 });
      chart.dots([[d.minR, d.minE]], { color: "var(--series-2)", r: 6 });
      read.innerHTML = "<p><b>K=" + k + "：</b>表 12.1 的最小值为 <b>" + d.minE.toFixed(1) +
        "%</b>，出现在 R* = " + d.minR.toFixed(2) +
        "。曲线在 R* 左侧下降、右侧上升；K 越大，最优 R 越向右移，但最低点下降得越来越少。</p>";
    }
    sel.addEventListener("change", draw);
    draw();
  }
  (window.__viz = window.__viz || []).push(init);
})();
</script>
```

> **读图提示：** 这条曲线不是“R 越大越好”，也不是“R 越小越省”。$R$ 决定最大信息量：试验一旦走到最终分析，就必须按 $R\,\mathcal I_{f,1}$ 准备资源。$R$ 太小，提前停止省不下多少；$R$ 太大，没提前停止的试验要付出更大的最大样本量。最低点附近的曲线很平，所以实践中常取 $R=1.05$–$1.10$，而不是死盯 $R^*$。

### 12.2.4 为什么最优 R 随 K 右移

表 12.1 的 $U$ 形可以用两股力量解释：

- **早期停止的收益随 $R$ 增大。** 最大信息量越大，提前停止时“省下的信息”越多；多一次分析、边界更靠外，能更早抓住大效应。
- **最大样本量的惩罚也随 $R$ 增大。** 对没有提前停止的路径，最终要付 $R\,\mathcal I_{f,1}$；$R$ 越大，这部分越贵。

当 $R$ 从 $1.01$ 增加到约 $1.1$ 时，第一股力量占主导，$E$ 下降；超过最优点后，第二股力量占主导，$E$ 上升。$K$ 越大，设计有更多机会在中间停止，第一股力量的可用空间更大，所以最优 $R$ 右移：$K=2$ 时 $R^*=1.11$，$K=5$ 时 $1.32$，$K=20$ 时 $1.59$。

但“最优 $R$”不等于“推荐 $R$”。原书明确说：$R$ 决定最大样本量，实践中更可能偏好较低 $R$ 的设计；即便 $R$ 低到 $1.01$，序贯检验也有可观收益，而大部分潜在收益在 $R=1.05$ 或 $1.1$ 时就已取得。再加上每次期中分析的行政成本，**至多五次分析**在多数研究中是合适的。

### 交互演示：图 12.2　K=2 最优边界的几何

```html
<div class="viz" data-viz>
  <div class="viz-head">
    <p class="viz-title">图 12.2　K=2 最优停止边界随 R 的移动</p>
    <p class="viz-sub">数据为 $\alpha=0.025$、$\beta=0.1$、$\delta=1$ 时 $K=2$ 的复算结果；每个 $R$ 都重新优化 $(a_1,b_1,b_2)$，不是简单缩放。切换 $R$，观察三条边界如何移动。</p>
  </div>
  <div class="viz-body">
    <div class="viz-controls">
      <div class="ctl">
        <label for="v122-r">膨胀因子 R</label>
        <select id="v122-r">
          <option value="0">1.01</option>
          <option value="1">1.05</option>
          <option value="2" selected>1.10</option>
          <option value="3">1.15</option>
          <option value="4">1.20</option>
          <option value="5">1.30</option>
        </select>
      </div>
    </div>
    <div id="v122-chart"></div>
    <div class="viz-readout" id="v122-readout"></div>
    <div class="viz-legend">
      <span class="item"><span class="swatch" style="background:var(--series-1)"></span>停止边界</span>
      <span class="item"><span class="swatch" style="background:var(--series-3)"></span>继续域</span>
    </div>
  </div>
</div>
<script>
(function () {
  function init() {
    var host = document.getElementById("v122-chart");
    if (!host || !window.Sequential) return;
    var S = window.Sequential;
    var sel = document.getElementById("v122-r");
    var read = document.getElementById("v122-readout");
    var data = [
      { R: 1.01, a1: -0.200, b1: 2.773, b2: 1.977, E: 79.30 },
      { R: 1.05, a1: 0.338, b1: 2.423, b2: 2.023, E: 74.71 },
      { R: 1.10, a1: 0.620, b1: 2.281, b2: 2.066, E: 73.79 },
      { R: 1.15, a1: 0.803, b1: 2.203, b2: 2.103, E: 74.06 },
      { R: 1.20, a1: 0.942, b1: 2.152, b2: 2.135, E: 74.84 },
      { R: 1.30, a1: 1.153, b1: 2.086, b2: 2.193, E: 77.15 }
    ];
    function draw() {
      host.innerHTML = "";
      var d = data[+sel.value];
      var chart = new S.Chart(host, {
        height: 330,
        margin: { top: 22, right: 26, bottom: 52, left: 76 },
        xLabel: "Z 统计量",
        yLabel: "分析次序",
        xDomain: [-1.5, 3.2], yDomain: [0.5, 2.5],
        xTicks: 5, yTicks: 2,
        yTickValues: [1, 2],
        xFormat: function (v) { return v.toFixed(1); },
        yFormat: function (v) { return v === 1 ? "第 1 次" : "第 2 次"; }
      });
      chart.setScales([-1.5, 3.2], [0.5, 2.5]).axes();
      chart.hline(1, { color: "var(--line-strong)", dash: "2 4" });
      chart.hline(2, { color: "var(--line-strong)", dash: "2 4" });
      chart.rect(d.a1, 0.78, d.b1 - d.a1, 0.44, { color: "var(--series-3)", opacity: 0.12 });
      chart.line([[d.a1, 1], [d.b2, 2]], { color: "var(--series-1)", width: 2.2 });
      chart.line([[d.b1, 1], [d.b2, 2]], { color: "var(--series-1)", width: 2.2 });
      chart.dots([[d.a1, 1], [d.b1, 1], [d.b2, 2]], { color: "var(--series-2)", r: 5 });
      chart.label(d.a1, 1.12, "a1=" + d.a1.toFixed(2), { anchor: "middle" });
      chart.label(d.b1, 1.12, "b1=" + d.b1.toFixed(2), { anchor: "middle" });
      chart.label(d.b2, 2.12, "b2=" + d.b2.toFixed(2), { anchor: "middle" });
      chart.label(-1.35, 1.42, "接受 H0", { color: "var(--ink-2)" });
      chart.label(2.25, 1.42, "拒绝 H0", { color: "var(--ink-2)" });
      read.innerHTML = "<p><b>R=" + d.R.toFixed(2) + "：</b>$a_1=" + d.a1.toFixed(3) +
        "$、$b_1=" + d.b1.toFixed(3) + "$、$b_2=" + d.b2.toFixed(3) +
        "$。$\\alpha=0.025$、$\\beta=0.100$，表 12.1 的积分准则值 $" + d.E.toFixed(2) +
        "\\%$。R 增大时，$a_1$ 上升（无效边界更积极）、$b_1$ 下降（疗效边界更早），$b_2$ 上升；三条边界一起移动，才保持错误率不变。</p>";
    }
    sel.addEventListener("change", draw);
    draw();
  }
  (window.__viz = window.__viz || []).push(init);
})();
</script>
```

> **读图提示：** 不要只盯一条边界。$R$ 变大时，$a_1$ 上升、$b_1$ 下降、$b_2$ 上升，这是三个自由参数在两条错误率约束下重新平衡的结果。$R=1.01$ 时 $a_1=-0.20$，无效边界落在 $0$ 以下；$R=1.30$ 时 $a_1$ 升到 $1.15$，早期接受更积极，但最终阈值 $b_2$ 也升到 $2.19$。

### 12.2.5 其他检验族与“最优”的相对性

表 12.1 是在“所有成组序贯检验”里优化边界。另一类做法是在一个参数族里优化参数，例如：

- Pocock (1982)：在双侧检验族里找 $\theta=\delta$ 处期望样本量最小的设计；
- Wang & Tsiatis (1987)：在他们的 $\Delta$ 族里搜索；
- Emerson & Fleming (1989)：在幂函数族里搜索；
- Pampallona & Tsiatis (1994)：把幂函数族推广到 $\alpha\ne\beta$。

这些族里，$R$ 往往随形状参数单调变化，所以“优化”也隐含了对 $R$ 的选择。Anderson (2007) 指出，直接在错误消耗族里最小化 $E_\theta(\mathcal I_T)$ 容易产生很大的膨胀因子；他改为最小化 $E_\theta(\mathcal I_T^2)$，得到 $R$ 较低的最优设计。原书更愿意把“性能随最大样本量变化”的汇总摆出来，让研究者自己选期望样本量与最大样本量的平衡。

图 12.1（原书印刷页 252–253）比较了四类设计：$\rho$ 族、Gamma 族、Pampallona–Tsiatis 的 $\Delta$ 族，以及每个 $R$ 下最优的成组序贯检验。原书的结论是：两类错误消耗族都高度有效，但 Pampallona–Tsiatis 检验略欠最优。这里不重复原图，因为它的曲线依赖作者的程序与参数化；本讲只强调读图方法：**在同一个 $R$ 下比较，才是在比较边界形状；跨 $R$ 比较会把最大样本量的差异混进来。**

> **作者观点（§12.2 末，印刷页 253）：** 由构造方式决定，具有频率派错误概率 $\alpha,\beta$ 的最优成组序贯设计，正是一个 Bayes 序贯决策问题的最优解。第 13 章会进一步讨论这个关系。注意这句话的限定：是“某个特定先验与损失下的 Bayes 解”，不是“任何 Bayes 设计都频率派最优”。

---

## 12.3 对信息量水平进行优化

### 12.3.1 外层搜索：组规模值不值得优化

固定 $K$ 与 $R$ 后，12.2 节的方法可以针对任意给定的 $\mathcal I_1,\ldots,\mathcal I_K$ 优化边界。于是可以在外层再搜一层：

1. 选定一个目标函数，例如
   \[
   \frac{E_0(\mathcal I_T)+E_{\delta/2}(\mathcal I_T)+E_\delta(\mathcal I_T)}{3};
   \]
2. 固定 $K,R$，对当前的信息量序列用动态规划优化边界；
3. 用 Nelder–Mead 等无导数算法在 $\{\mathcal I_1,\ldots,\mathcal I_K\}$ 上搜索，使目标函数最小；
4. 对不同的 $K,R$ 重复。

Eales & Jennison (1992, 第 5 节) 对 $K=2,3,4,5$ 的单侧检验做过这件事。他们的结论是：**不等组规模带来的收益很小。** 对两次或三次分析，把第一次分析安排得特别早，可以把一个相当极端的目标函数——例如 $\{E_{-\delta}(\mathcal I_T)+E_{2\delta}(\mathcal I_T)\}/2$——最多降低固定样本量的 $7\%$；但这些设计在 $\theta=0,\delta/2,\delta$ 处的期望信息偏高，不适合大多数应用。

表 12.2 给出一个更系统的比较。设定：$\alpha=0.025$，在 $\theta=\delta$ 处功效 $0.8$，$K=2,3,4$，目标函数

\[
\frac{E_0(\mathcal I_T)+E_{\delta/2}(\mathcal I_T)+E_\delta(\mathcal I_T)}{3}.
\tag{12.4}
\]

六类设计是：

- **A**：$\rho$ 族错误消耗，信息量等距；
- **B**：$\rho$ 族，优化 $\mathcal I_1$，其后等距；
- **C**：$\rho$ 族，优化 $\mathcal I_1,\ldots,\mathcal I_K$（$K\ge 3$）；
- **D**：等距信息量，边界用动态规划优化；
- **E**：优化 $\mathcal I_1$，其后等距，边界优化；
- **F**：优化 $\mathcal I_1,\ldots,\mathcal I_K$，边界也优化（$K\ge 3$）。

$R$ 以 $1.2$ 为上限；若干情形的最优值在更低的最大信息量处达到。表中 $E_\theta(\mathcal I_T)$ 均为占 $\mathcal I_{f,1}$ 的百分比（此时 $\mathcal I_{f,1}=7.849$）。

**表 12.2　最小化 (12.4) 的设计性质**

| $K$ | 设计 | $R$ | $\rho$ | $\mathcal I_1$ | $E_0$ | $E_{\delta/2}$ | $E_\delta$ | 平均 |
|---:|---|---:|---:|---:|---:|---:|---:|---:|
| 2 | A：等距 $\rho$ | 1.14 | 1.00 | 57.0 | 67.8 | 83.9 | 82.7 | 78.1 |
| 2 | B：优化 $\mathcal I_1$ | 1.18 | 0.80 | 52.5 | 66.0 | 84.0 | 83.4 | 77.8 |
| 2 | D：等距+最优边界 | 1.13 | — | 56.5 | 66.3 | 82.6 | 83.8 | 77.6 |
| 2 | E：优化 $\mathcal I_1$+最优边界 | 1.17 | — | 51.0 | 63.8 | 82.7 | 85.0 | 77.2 |
| 3 | A：等距 $\rho$ | 1.20 | 1.00 | 40.0 | 58.6 | 78.5 | 77.2 | 71.4 |
| 3 | B：优化 $\mathcal I_1$ | 1.20 | 1.00 | 40.0 | 58.6 | 78.5 | 77.2 | 71.4 |
| 3 | C：优化全部 $\mathcal I_k$ | 1.20 | 0.98 | 39.4 | 57.7 | 78.6 | 77.2 | 71.2 |
| 3 | D：等距+最优边界 | 1.20 | — | 40.0 | 55.8 | 76.7 | 78.3 | 70.3 |
| 3 | E：优化 $\mathcal I_1$+最优边界 | 1.20 | — | 36.6 | 54.9 | 76.8 | 78.8 | 70.2 |
| 3 | F：优化全部+最优边界 | 1.20 | — | 36.4 | 54.6 | 76.8 | 78.7 | 70.1 |
| 4 | A：等距 $\rho$ | 1.20 | 1.13 | 30.0 | 55.1 | 76.2 | 74.7 | 68.6 |
| 4 | B：优化 $\mathcal I_1$ | 1.20 | 1.14 | 33.7 | 55.4 | 75.9 | 74.3 | 68.5 |
| 4 | C：优化全部 $\mathcal I_k$ | 1.20 | 1.11 | 32.9 | 54.4 | 76.0 | 74.4 | 68.3 |
| 4 | D：等距+最优边界 | 1.20 | — | 30.0 | 51.2 | 74.0 | 75.8 | 67.0 |
| 4 | E：优化 $\mathcal I_1$+最优边界 | 1.20 | — | 29.7 | 51.2 | 74.1 | 75.8 | 67.0 |
| 4 | F：优化全部+最优边界 | 1.20 | — | 29.6 | 50.9 | 74.1 | 75.8 | 66.9 |

> **数据来源：** 原书表 12.2（印刷页 254–255）。$K=2$ 没有 C、F 两行（因为只优化 $\mathcal I_1$ 与优化全部在两次分析时相同）。本讲 R 脚本复算了 A 行（等距 $\rho$ 族），$K=2/3/4$ 的平均值分别为 78.1/71.4/68.6，与原书一致到 $0.1$；具体为：$K=2$ 的 $E_0,E_{\delta/2},E_\delta=67.8,83.8,82.7$，$K=3$ 为 $58.6,78.5,77.2$，$K=4$ 为 $55.1,76.1,74.6$。

从表 12.2 可以读出三件事：

1. **优化边界（A→D）的收益**：$K=2$ 为 $78.1-77.6=0.5$ 个百分点，$K=3$ 为 $1.1$，$K=4$ 为 $1.6$。不大，但比优化组规模略大。
2. **优化组规模（D→F）的收益**：$K=3$ 为 $70.3-70.1=0.2$，$K=4$ 为 $67.0-66.9=0.1$。非常小。
3. **$\rho$ 族离最优有多远**：$K=2$ 的 A 比 E 高 $0.9$，$K=3$ 的 A 比 F 高 $1.3$，$K=4$ 的 A 比 F 高 $1.7$。考虑到 $\rho$ 族只需选一个 $\rho$、边界由错误消耗公式生成，这个差距很小。

> **作者观点（§12.3，印刷页 255）：** 这些结果进一步印证了 Eales & Jennison (1992) 的结论：优化组规模只能带来很小的收益；同时说明使用 $\rho$ 族错误消耗函数的设计具有很高的效率。

### 交互演示：图 12.3　六类设计的平均期望信息

```html
<div class="viz" data-viz>
  <div class="viz-head">
    <p class="viz-title">图 12.3　A–F 六类设计的平均期望信息</p>
    <p class="viz-sub">数据取自原书表 12.2–12.4；切换准则与 $K$，比较“优化边界”与“优化组规模”的收益。纵轴为占 $\mathcal I_{f,1}$ 的百分比。</p>
  </div>
  <div class="viz-body">
    <div class="viz-controls">
      <div class="ctl">
        <label for="v123-crit">目标函数</label>
        <select id="v123-crit">
          <option value="124" selected>(12.4) 等权 0, δ/2, δ</option>
          <option value="125">(12.5) 等权 0, δ, 2δ</option>
          <option value="126">(12.6) 等权 0, δ, 4δ</option>
        </select>
      </div>
      <div class="ctl">
        <label for="v123-k">分析次数 K</label>
        <select id="v123-k">
          <option value="2">2</option>
          <option value="3" selected>3</option>
          <option value="4">4</option>
        </select>
      </div>
    </div>
    <div id="v123-chart"></div>
    <div class="viz-readout" id="v123-readout"></div>
    <div class="viz-legend">
      <span class="item"><span class="swatch" style="background:var(--series-1)"></span>$\rho$ 族：A/B/C</span>
      <span class="item"><span class="swatch" style="background:var(--series-2)"></span>最优边界：D/E/F</span>
    </div>
  </div>
</div>
<script>
(function () {
  function init() {
    var host = document.getElementById("v123-chart");
    if (!host || !window.Sequential) return;
    var S = window.Sequential;
    var crit = document.getElementById("v123-crit");
    var ksel = document.getElementById("v123-k");
    var read = document.getElementById("v123-readout");
    var data = {
      "124": {
        "2": [["A", 78.1, 1], ["B", 77.8, 1], ["D", 77.6, 2], ["E", 77.2, 2]],
        "3": [["A", 71.4, 1], ["B", 71.4, 1], ["C", 71.2, 1], ["D", 70.3, 2], ["E", 70.2, 2], ["F", 70.1, 2]],
        "4": [["A", 68.6, 1], ["B", 68.5, 1], ["C", 68.3, 1], ["D", 67.0, 2], ["E", 67.0, 2], ["F", 66.9, 2]]
      },
      "125": {
        "2": [["A", 69.3, 1], ["B", 66.6, 1], ["D", 69.1, 2], ["E", 66.4, 2]],
        "3": [["A", 60.3, 1], ["B", 59.7, 1], ["C", 58.7, 1], ["D", 59.8, 2], ["E", 59.0, 2], ["F", 58.5, 2]],
        "4": [["A", 56.6, 1], ["B", 56.5, 1], ["C", 55.4, 1], ["D", 55.8, 2], ["E", 55.7, 2], ["F", 55.1, 2]]
      },
      "126": {
        "2": [["A", 68.6, 1], ["B", 63.6, 1], ["D", 68.3, 2], ["E", 62.8, 2]],
        "3": [["A", 58.5, 1], ["B", 53.9, 1], ["C", 53.3, 1], ["D", 57.7, 2], ["E", 52.6, 2], ["F", 52.4, 2]],
        "4": [["A", 53.3, 1], ["B", 50.1, 1], ["C", 49.5, 1], ["D", 52.3, 2], ["E", 49.1, 2], ["F", 48.8, 2]]
      }
    };
    function draw() {
      host.innerHTML = "";
      var rows = data[crit.value][ksel.value];
      var chart = new S.Chart(host, {
        height: 340,
        margin: { top: 22, right: 24, bottom: 52, left: 76 },
        xLabel: "设计",
        yLabel: "平均 Eθ(I_T)（% of I_f,1）",
        xDomain: [-0.5, 5.5], yDomain: [45, 82],
        xTicks: 6, yTicks: 6,
        xTickValues: rows.map(function (_, i) { return i; }),
        xFormat: function (v) { return rows[Math.round(v)] ? rows[Math.round(v)][0] : ""; },
        yFormat: function (v) { return v.toFixed(0); }
      });
      chart.setScales([-0.5, 5.5], [45, 82]).axes();
      var pts1 = [], pts2 = [];
      for (var i = 0; i < rows.length; i++) {
        var p = [i, rows[i][1]];
        if (rows[i][2] === 1) pts1.push(p); else pts2.push(p);
        chart.label(i, rows[i][1] + 1.4, rows[i][1].toFixed(1), { anchor: "middle", color: "var(--ink-2)" });
      }
      if (pts1.length) { chart.dots(pts1, { color: "var(--series-1)", r: 5 }); }
      if (pts2.length) { chart.dots(pts2, { color: "var(--series-2)", r: 5 }); }
      var best = rows[0];
      for (var j = 1; j < rows.length; j++) if (rows[j][1] < best[1]) best = rows[j];
      read.innerHTML = "<p><b>" + (crit.value === "124" ? "(12.4)" : crit.value === "125" ? "(12.5)" : "(12.6)") +
        "，K=" + ksel.value + "：</b>最低的是设计 <b>" + best[0] + "</b>（" + best[1].toFixed(1) +
        "%），比等距 $\\rho$ 族 A（" + rows[0][1].toFixed(1) + "%）低 " +
        (rows[0][1] - best[1]).toFixed(1) + " 个百分点。A 与最优边界 D 的差距通常只有 1–2 个点；C/F 再把组规模也优化，收益更小。</p>";
    }
    crit.addEventListener("change", draw);
    ksel.addEventListener("change", draw);
    draw();
  }
  (window.__viz = window.__viz || []).push(init);
})();
</script>
```

> **读图提示：** 先看 A（等距 $\rho$）与 D（等距但边界最优）的距离，这是“只优化边界”的收益；再看 D 与 F 的距离，这是“再优化组规模”的收益。多数情况下后者更小。表 12.4 的 $K=2$ 是例外：B/E 为极端效应 $4\delta$ 牺牲了 $\theta=\delta$ 的表现，所以平均看起来改善，但稳健性变差。

### 12.3.2 极端效应：表 12.3 与表 12.4

如果研究者特别在意“疗效极大时能否尽快停”，可以把目标函数改成

\[
\frac{E_0(\mathcal I_T)+E_\delta(\mathcal I_T)+E_{2\delta}(\mathcal I_T)}{3}
\tag{12.5}
\]

或

\[
\frac{E_0(\mathcal I_T)+E_\delta(\mathcal I_T)+E_{4\delta}(\mathcal I_T)}{3}.
\tag{12.6}
\]

表 12.3 与表 12.4 分别对应这两个准则。设定与表 12.2 相同：$\alpha=0.025$，在 $\delta$ 处功效 $0.8$，$K=2,3,4$，$R\le 1.2$。

**表 12.3　最小化 (12.5)（含 $2\delta$）的设计性质**

| $K$ | 设计 | $R$ | $\rho$ | $\mathcal I_1$ | $E_0$ | $E_\delta$ | $E_{2\delta}$ | 平均 |
|---:|---|---:|---:|---:|---:|---:|---:|---:|
| 2 | A：等距 $\rho$ | 1.09 | 1.36 | 54.5 | 68.0 | 83.3 | 56.4 | 69.3 |
| 2 | B：优化 $\mathcal I_1$ | 1.20 | 0.69 | 43.1 | 64.6 | 86.2 | 48.9 | 66.6 |
| 2 | D：等距+最优边界 | 1.09 | — | 54.5 | 66.8 | 83.8 | 56.7 | 69.1 |
| 2 | E：优化 $\mathcal I_1$+最优边界 | 1.20 | — | 43.1 | 63.3 | 86.7 | 49.4 | 66.4 |
| 3 | A：等距 $\rho$ | 1.20 | 1.00 | 40.0 | 58.6 | 77.2 | 45.1 | 60.3 |
| 3 | B：优化 $\mathcal I_1$ | 1.20 | 0.99 | 33.9 | 58.1 | 78.0 | 43.0 | 59.7 |
| 3 | C：优化全部 $\mathcal I_k$ | 1.20 | 0.93 | 31.2 | 56.6 | 79.3 | 40.1 | 58.7 |
| 3 | D：等距+最优边界 | 1.19 | — | 39.7 | 56.7 | 77.7 | 45.1 | 59.8 |
| 3 | E：优化 $\mathcal I_1$+最优边界 | 1.20 | — | 32.7 | 55.7 | 78.8 | 42.6 | 59.0 |
| 3 | F：优化全部+最优边界 | 1.20 | — | 31.0 | 55.1 | 79.5 | 40.9 | 58.5 |
| 4 | A：等距 $\rho$ | 1.20 | 1.13 | 30.0 | 55.1 | 74.7 | 40.0 | 56.6 |
| 4 | B：优化 $\mathcal I_1$ | 1.20 | 1.13 | 28.7 | 55.1 | 74.8 | 39.8 | 56.5 |
| 4 | C：优化全部 $\mathcal I_k$ | 1.20 | 1.05 | 25.8 | 53.4 | 76.1 | 36.7 | 55.4 |
| 4 | D：等距+最优边界 | 1.20 | — | 30.0 | 52.5 | 75.3 | 39.7 | 55.8 |
| 4 | E：优化 $\mathcal I_1$+最优边界 | 1.20 | — | 27.4 | 52.3 | 75.7 | 39.2 | 55.7 |
| 4 | F：优化全部+最优边界 | 1.20 | — | 25.9 | 51.7 | 76.2 | 37.5 | 55.1 |

> **数据来源：** 原书表 12.3（印刷页 256）。本讲 R 脚本复算 A 行：$K=2$ 为 68.0/83.3/56.4（平均 69.2，书 69.3），$K=3$ 为 58.6/77.2/45.1（平均 60.3），$K=4$ 为 55.1/74.6/39.9（平均 56.5，书 56.6）。

**表 12.4　最小化 (12.6)（含 $4\delta$）的设计性质**

| $K$ | 设计 | $R$ | $\rho$ | $\mathcal I_1$ | $E_0$ | $E_\delta$ | $E_{4\delta}$ | 平均 |
|---:|---|---:|---:|---:|---:|---:|---:|---:|
| 2 | A：等距 $\rho$ | 1.08 | 1.46 | 54.0 | 68.3 | 83.5 | 54.0 | 68.6 |
| 2 | B：优化 $\mathcal I_1$ | 1.20 | 0.64 | 32.7 | 67.0 | 91.1 | 32.7 | 63.6 |
| 2 | D：等距+最优边界 | 1.08 | — | 54.0 | 66.5 | 84.4 | 54.0 | 68.3 |
| 2 | E：优化 $\mathcal I_1$+最优边界 | 1.18 | — | 29.9 | 64.1 | 94.3 | 29.9 | 62.8 |
| 3 | A：等距 $\rho$ | 1.16 | 1.19 | 38.7 | 59.3 | 77.5 | 38.7 | 58.5 |
| 3 | B：优化 $\mathcal I_1$ | 1.20 | 0.92 | 17.6 | 61.8 | 81.4 | 18.6 | 53.9 |
| 3 | C：优化全部 $\mathcal I_k$ | 1.20 | 0.88 | 16.7 | 59.7 | 82.3 | 17.8 | 53.3 |
| 3 | D：等距+最优边界 | 1.14 | — | 38.0 | 56.4 | 78.8 | 38.0 | 57.7 |
| 3 | E：优化 $\mathcal I_1$+最优边界 | 1.20 | — | 18.2 | 56.3 | 82.1 | 19.4 | 52.6 |
| 3 | F：优化全部+最优边界 | 1.20 | — | 17.9 | 55.7 | 82.3 | 19.2 | 52.4 |
| 4 | A：等距 $\rho$ | 1.20 | 1.13 | 30.0 | 55.1 | 74.7 | 30.0 | 53.3 |
| 4 | B：优化 $\mathcal I_1$ | 1.20 | 1.09 | 15.3 | 56.7 | 76.5 | 17.2 | 50.1 |
| 4 | C：优化全部 $\mathcal I_k$ | 1.20 | 1.03 | 14.4 | 54.9 | 77.4 | 16.3 | 49.5 |
| 4 | D：等距+最优边界 | 1.19 | — | 29.8 | 51.6 | 75.5 | 29.8 | 52.3 |
| 4 | E：优化 $\mathcal I_1$+最优边界 | 1.20 | — | 15.7 | 52.2 | 77.3 | 17.7 | 49.1 |
| 4 | F：优化全部+最优边界 | 1.20 | — | 15.0 | 51.6 | 77.8 | 17.0 | 48.8 |

> **数据来源：** 原书表 12.4（印刷页 257）。本讲 R 脚本复算 A 行：$K=2$ 为 68.3/83.5/54.0（平均 68.6），$K=3$ 为 59.2/77.5/38.7（平均 58.5），$K=4$ 为 55.1/74.6/30.0（平均 53.2，书 53.3）。

表 12.4 最值得盯着看的是 **B/E 行在 $\theta=\delta$ 处的退化**：

- $K=2$ 的 A 在 $\delta$ 处是 $83.5$，B 是 $91.1$，E 是 $94.3$；
- 换来的是 $4\delta$ 处从 $54.0$ 降到 $32.7$ 或 $29.9$；
- 平均从 $68.6$ 降到 $63.6$ 或 $62.8$。

这就是“为极端效应优化会损害温和效应”的量化版本。一个在 $4\delta$ 时极快、在 $\delta$ 时拖到接近最大样本量的设计，是否值得，取决于你对 $\theta$ 的先验/权重，而不是单看平均值。

> **作者观点（§12.3，印刷页 256–257）：** 表 12.3 说明即使把 $E_{2\delta}$ 纳入目标，优化组规模的收益也很小；表 12.4 说明当目标含 $E_{4\delta}$ 时，优化 $\mathcal I_1$ 可能值得，但这些设计在较温和情形下会变差。若极端效应下的效率很重要，**增加一次分析**通常比优化组规模更好：在表 12.3 中，等距的三组 $\rho$ 设计在三个 $\theta$ 值下都优于优化组规模的两组设计；在表 12.4 中，等距三组 $\rho$ 设计的平均 $E$ 低于优化组规模的两组设计，等距四组 $\rho$ 设计的平均只比“完全优化”的三组设计略高。

### 12.3.3 实践建议：等距已经够好

原书从这些例子得出一个很实用的结论（印刷页 257）：

> **信息量水平等距的成组序贯设计已经提供了提前停止的几乎全部收益。** 组规模不相等可能出于其他原因，例如需要最低样本量来证明新治疗的安全性。这种情况下，建议在达到最低样本量时做第一次期中分析，此后按等距信息量规划。

这句话把“数学最优”与“实践可接受”分开了。等距设计易解释、易排期、易向监查委员会说明；不等距设计的额外收益通常不到两个百分点，却会增加方案、药物供应与统计分析的复杂度。

---

## 12.4 组规模依数据而定的程序

### 12.4.1 Schmitz 设计：把未来组规模写成当前数据的函数

前面的优化都假定 $\mathcal I_1,\ldots,\mathcal I_K$ 在试验开始时就固定。一个更激进的想法是：**下一次分析什么时候做、做多大，取决于当前看到了什么。** 如果当前 $Z_k$ 接近停止边界，似乎可以少招一点、早做下一次；如果处在继续域中间，似乎可以多招一点。

Schmitz (1993) 把这类设计称为“序贯规划的决策程序”（sequentially planned decision procedures）。检验仍取 (5.2) 的形式，但

\[
\mathcal I_{k+1}=\mathcal I_{k+1}(z_k),\qquad
(a_{k+1},b_{k+1})=(a_{k+1}(z_k),b_{k+1}(z_k)).
\]

也就是说，未来信息量与未来边界都是当前 $z_k$ 的函数。规则在试验开始前就定好，但具体走哪条路径由数据决定。

最优版本要选择一个准则（仍是 $E_\theta(\mathcal I_T)$ 的某种组合），在 $\alpha,\beta$、最大分析次数 $K$、最终信息量上限 $\mathcal I_K\le R\,\mathcal I_{f,1}$ 的约束下，选择这些函数。Jennison & Turnbull (2006a) 把 12.2 节的动态规划扩展为：

- 对可能的信息量水平建一张细网格；
- 对每个 $\mathcal I_k$ 与继续域内的每个 $z_k$，定义 $\mathcal I_{k+1}(z_k),a_{k+1}(z_k),b_{k+1}(z_k)$；
- 逆向递推值函数，选择使未来代价最小的三元组。

状态空间因为“信息量水平也可以变”而急剧变大，但计算仍可行。

### 12.4.2 表 12.5：自适应组规模值多少

表 12.5 比较三类设计，设定为：$\alpha=0.025$，在 $\theta=\delta$ 处功效 $0.9$，$R=1.2$，目标为 $\int f(\theta)E_\theta(\mathcal I_T)d\theta$（$f=N(\delta,\delta^2/4)$）。三类是：

- 等组规模的 $K$ 次分析最优设计；
- 组规模固定但可不等的最优设计；
- Schmitz 最优自适应设计。

**表 12.5　三类最优设计的积分准则值（占 $\mathcal I_{f,1}$ 的百分比）**

| $K$ | 等组规模 | 优化固定组规模 | Schmitz 自适应 | 自适应相对等组规模的改进 |
|---:|---:|---:|---:|---:|
| 1 | 100.0 | 100.0 | 100.0 | 0.0 |
| 2 | 74.8 | 73.2 | 72.5 | 2.3 |
| 3 | 66.1 | 65.6 | 64.8 | 1.3 |
| 4 | 62.7 | 62.4 | 61.2 | 1.5 |
| 5 | 60.9 | 60.5 | 59.2 | 1.7 |
| 6 | 59.8 | 59.4 | 58.0 | 1.8 |
| 8 | 58.3 | 58.0 | 56.6 | 1.7 |
| 10 | 57.5 | 57.2 | 55.9 | 1.6 |

> **数据来源：** 原书表 12.5（印刷页 258），转引自 Jennison & Turnbull (2006a) 表 1 中 $R=1.2$ 的部分。最后一列是本讲按表中数字相减得到的教学补充，不是原书列。

### 交互演示：图 12.4　等组规模、优化组规模与自适应

```html
<div class="viz" data-viz>
  <div class="viz-head">
    <p class="viz-title">图 12.4　三类设计的积分准则值随 K 的变化</p>
    <p class="viz-sub">数据取自原书表 12.5（$R=1.2$，$\alpha=0.025$，在 $\delta$ 处功效 $0.9$）。切换 $K$，看自适应相对等组规模省了多少，以及多一次分析省了多少。</p>
  </div>
  <div class="viz-body">
    <div class="viz-controls">
      <div class="ctl">
        <label for="v124-k">分析次数 K</label>
        <select id="v124-k">
          <option value="0">1</option>
          <option value="1">2</option>
          <option value="2" selected>3</option>
          <option value="3">4</option>
          <option value="4">5</option>
          <option value="5">6</option>
          <option value="6">8</option>
          <option value="7">10</option>
        </select>
      </div>
    </div>
    <div id="v124-chart"></div>
    <div class="viz-readout" id="v124-readout"></div>
    <div class="viz-legend">
      <span class="item"><span class="swatch" style="background:var(--series-1)"></span>等组规模</span>
      <span class="item"><span class="swatch" style="background:var(--series-2)"></span>优化固定组规模</span>
      <span class="item"><span class="swatch" style="background:var(--series-3)"></span>Schmitz 自适应</span>
    </div>
  </div>
</div>
<script>
(function () {
  function init() {
    var host = document.getElementById("v124-chart");
    if (!host || !window.Sequential) return;
    var S = window.Sequential;
    var sel = document.getElementById("v124-k");
    var read = document.getElementById("v124-readout");
    var Ks = [1, 2, 3, 4, 5, 6, 8, 10];
    var equal = [100.0, 74.8, 66.1, 62.7, 60.9, 59.8, 58.3, 57.5];
    var fixed = [100.0, 73.2, 65.6, 62.4, 60.5, 59.4, 58.0, 57.2];
    var adapt = [100.0, 72.5, 64.8, 61.2, 59.2, 58.0, 56.6, 55.9];
    function draw() {
      host.innerHTML = "";
      var idx = +sel.value;
      var chart = new S.Chart(host, {
        height: 330,
        margin: { top: 20, right: 26, bottom: 52, left: 76 },
        xLabel: "分析次数 K（按表 12.5 的取值等距排列）",
        yLabel: "积分准则值（% of I_f,1）",
        xDomain: [-0.4, 7.4], yDomain: [54, 102],
        xTicks: 8, yTicks: 6,
        xTickValues: [0, 1, 2, 3, 4, 5, 6, 7],
        xFormat: function (v) { return Ks[Math.round(v)] || ""; },
        yFormat: function (v) { return v.toFixed(0); }
      });
      chart.setScales([-0.4, 7.4], [54, 102]).axes();
      function pts(arr) {
        var out = [];
        for (var i = 0; i < arr.length; i++) out.push([i, arr[i]]);
        return out;
      }
      chart.line(pts(equal), { color: "var(--series-1)", width: 2.0 });
      chart.line(pts(fixed), { color: "var(--series-2)", width: 2.0 });
      chart.line(pts(adapt), { color: "var(--series-3)", width: 2.0 });
      chart.dots(pts(equal), { color: "var(--series-1)", r: 3.2 });
      chart.dots(pts(fixed), { color: "var(--series-2)", r: 3.2 });
      chart.dots(pts(adapt), { color: "var(--series-3)", r: 3.2 });
      chart.dots([[idx, equal[idx]], [idx, fixed[idx]], [idx, adapt[idx]]], { color: "var(--ink)", r: 6 });
      var extra = idx < Ks.length - 1 ? equal[idx] - equal[idx + 1] : null;
      read.innerHTML = "<p><b>K=" + Ks[idx] + "：</b>等组规模 " + equal[idx].toFixed(1) +
        "%，优化固定组规模 " + fixed[idx].toFixed(1) + "%，自适应 " + adapt[idx].toFixed(1) +
        "%。自适应相对等组规模省 <b>" + (equal[idx] - adapt[idx]).toFixed(1) +
        "</b> 个百分点；" +
        (extra === null ? "这是表中最大的 K。" :
         "若增加到 K=" + Ks[idx + 1] + "，等组规模再省 " + extra.toFixed(1) + " 个百分点。") +
        "</p>";
    }
    sel.addEventListener("change", draw);
    draw();
  }
  (window.__viz = window.__viz || []).push(init);
})();
</script>
```

从表中可以读出：

1. **自适应组规模的收益很小**：相对等组规模，改进为 $1.3$–$2.3$ 个百分点；相对已优化的固定组规模，只有 $0.7$–$1.6$ 个百分点。
2. **增加一次分析往往更划算**：$K=2$ 的等组规模是 $74.8$，$K=3$ 是 $66.1$，多一次分析降了 $8.7$ 个点，远大于自适应带来的 $2.3$ 个点；$K=3\to4$ 降 $3.4$ 个点，也大于 $1.5$。但对 $K\ge5$，多一次分析的边际收益降到 $1$ 个点左右，可能与自适应收益相当，这时要权衡实施复杂度。
3. **自适应设计更复杂**：事先不知道第二阶段样本量，资源规划困难；统计团队要维护依数据而变的规则；监管沟通也更复杂。

原书还报告了按 (12.5)、(12.6) 优化的 Schmitz 设计：对 (12.5)，$K=2,3,4$ 的平均 $E_\theta(\mathcal I_T)$ 为 $66.1,57.8,54.0$；对 (12.6) 为 $62.5,51.8,47.7$。与表 12.3/12.4 中“完全优化”的非自适应设计相比，改进只有 $\mathcal I_{f,1}$ 的 $0.3\%$–$1.1\%$。这与表 12.5 的结论一致。

### 12.4.3 “自适应”不等于“灵活”

这是本章最容易被误读的一句话，必须单独说清。

Schmitz 设计允许未来的 $\mathcal I_{k+1}$ 依赖当前数据，所以它是**自适应**的。但它的规则——给定过去的 $\mathcal I_j$ 与 $Z_j$，下一步的 $\mathcal I_{k+1},a_{k+1},b_{k+1}$ 是什么——在试验开始前就完全确定。要让错误率正确，必须严格按这套规则执行。它不是第 24 章意义上的**灵活**设计：灵活设计允许在期中根据数据修改样本量，而不要求事先把“修改规则”写成一张完整的函数表；代价是要用组合检验、条件误差函数等工具重新构造推断。

> **作者观点（§12.4 末，印刷页 258）：** Schmitz 设计不是“灵活”的；第 24 章会讨论在修改样本量方面提供更大灵活性的程序。本节的结果仍然有启示：即使允许未来样本量依赖当前试验内部信息，能带来的效率提升也很有限。

这句话对第 24 章的“样本量重新评估”是一个重要的基准：如果连“完全按照最优规则自适应”都只省 $1$–$2$ 个百分点，那么那些只根据期中效应估计调整样本量的简单规则，收益不太可能神奇地更大。第 24 章会看到，某些提议的“ promising zone ”设计确实有收益，但需要仔细校准，且不是免费的。

---

## 案例：设计委员会的一次选择

> **情景说明：** 下面的试验与决策过程是教学构造，不是原书案例，也不构成临床或监管建议。数值全部取自原书表 12.1 与表 12.5。

某三期试验比较新药与对照，主要终点是连续变量，计划做五次等距分析。团队已确定：单侧 $\alpha=0.025$，在标准化效应 $\delta=1$ 处希望有 $0.9$ 的功效。统计师提出三个方案：

- **方案 A**：五次等距分析，$R=1.2$，用最优等组规模边界。表 12.5 给出积分准则值 $60.9\%$。
- **方案 B**：五次分析，组规模固定但可不等，边界与 $\mathcal I_1,\ldots,\mathcal I_5$ 都优化。表 12.5 给出 $60.5\%$。
- **方案 C**：五次分析，Schmitz 自适应组规模。表 12.5 给出 $59.2\%$。

讨论时有人问：“既然 C 最好，为什么不直接上 C？”

统计师把表 12.5 的差列出来：

- C 比 A 好 $1.7$ 个百分点，比 B 好 $1.3$ 个百分点；
- 若把 A 改成六次等距分析，表 12.5 的等组规模值为 $59.8\%$，比 C 的 $59.2\%$ 只差 $0.6$ 个百分点，但六次分析的实施难度远低于 C；
- C 需要事先写出一套“当前 $Z_k$ 在继续域哪个位置、下一次信息量取多少”的完整规则，还要处理“第二组样本量事先未知”的供应链问题。

委员会最后选择 A，并保留“若中期数据提示极端效应，可在方案允许范围内增加一次分析”的选项。理由不是 A 在数学上最优，而是：

1. A 与最优的差距只有约 $1.7$ 个百分点，在资源规划误差之内；
2. A 的边界与信息量序列容易解释，监查委员会不需要实时计算自适应规则；
3. 把复杂度预算留给“增加一次分析”或“提前终止后的推断”，收益更确定。

这个案例的教训是：**最优设计给出的是效率基准，不是决策的全部。** 如果 A 与 C 的差距是 $10$ 个百分点，结论可能不同；但在表 12.5 的参数下，差距很小。

---

## 练习

<div class="exercise">
<div class="ex-num">练习 12.1　固定样本信息量</div>
<p>设单侧检验 $\alpha=0.025$，在 $\theta=\delta$ 处功效 $0.9$，$\delta=1$。计算 $\mathcal I_{f,1}$。若 $K=5$、$R=1.1$，写出各次分析的信息量 $\mathcal I_k$ 与 $\mathcal I_{\max}$。</p>
<details><summary>展开答案</summary>
<div><p>$\mathcal I_{f,1}=(z_{0.975}+z_{0.9})^2=(1.95996+1.28155)^2=10.507$。$\mathcal I_{\max}=1.1\times10.507=11.558$。$\mathcal I_k=(k/5)\times11.558$，即 $2.312,4.623,6.935,9.246,11.558$。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 12.2　从先验与损失写出 (12.1)</div>
<p>设 $\pi(0)=\pi(\delta/2)=\pi(\delta)=1/3$，$L(D_1,0)=d_1$，$L(D_0,\delta)=d_2$，其余损失为 $0$，抽样代价 $c(\delta/2)=1$、$c(0)=c(\delta)=0$。写出期望总代价，并解释每一项的来源。</p>
<details><summary>展开答案</summary>
<div><p>期望总代价为
\[
\frac13\left\{E_{\delta/2}(\mathcal I_T)+d_1\Pr_0\{D_1\}+d_2\Pr_\delta\{D_0\}\right\}.
\]
第一项来自 $\theta=\delta/2$ 的先验质量 $1/3$ 与抽样代价 $1$；第二项是 $\theta=0$ 时错误拒绝的损失；第三项是 $\theta=\delta$ 时错误接受的损失。$\theta=0,\delta$ 处的抽样代价为 $0$，所以没有 $E_0,E_\delta$ 的抽样项。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 12.3　$d_1,d_2$ 的作用</div>
<p>在 (12.1) 中，固定 $d_2$、把 $d_1$ 增大，$\alpha$ 与 $\beta$ 大致会怎样变化？为什么不能把 $d_1$ 直接设为 $\alpha$？</p>
<details><summary>展开答案</summary>
<div><p>$d_1$ 增大使错误拒绝更贵，Bayes 规则会把拒绝边界推高，$\alpha$ 减小；同时更多试验走到最终分析，$\beta$ 可能略变（通常减小或变化不大，取决于边界形状）。$d_1$ 不是 $\alpha$：它是拉格朗日乘子，单位是“每单位概率的代价”，与抽样代价 $c(\theta)$ 同一量纲；$\alpha$ 是无量纲的概率约束。正确的做法是调 $d_1,d_2$ 直到 (12.2) 成立，而不是令 $d_1=\alpha$。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 12.4　动态规划递推</div>
<p>写出终端值 $V_K(z)$ 与 $k<K$ 的 $V_k(z)$，并说明停止边界满足什么方程。</p>
<details><summary>展开答案</summary>
<div><p>$V_K(z)=\min\{d_1p_K(0\mid z),d_2p_K(\delta\mid z)\}$。对 $k<K$，
\[
V_k(z)=\min\left\{S_k(z),\;
\mathbb E[c(\theta)(\mathcal I_{k+1}-\mathcal I_k)+V_{k+1}(Z_{k+1})\mid Z_k=z]\right\},
\]
其中 $S_k(z)=\min\{d_1p_k(0\mid z),d_2p_k(\delta\mid z)\}$。边界是 $S_k(z)=C_k(z)$ 的解；在边界之间继续，之外停止。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 12.5　表 12.1 的 U 形</div>
<p>为什么表 12.1 的平均期望信息先随 $R$ 下降、后上升？为什么最优 $R$ 随 $K$ 右移？</p>
<details><summary>展开答案</summary>
<div><p>$R$ 增大给早期停止更多可省的信息，所以起初 $E$ 下降；但 $R$ 也决定最大信息量，未提前停止的路径要付更大的 $\mathcal I_K$，超过某点后后者占主导，$E$ 上升。$K$ 越大，设计有更多中间停止机会，能更充分地利用较大的最大信息量，所以最优 $R$ 右移（$K=2$ 时 1.11，$K=20$ 时 1.59）。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 12.6　读表 12.2</div>
<p>在表 12.2 的 $K=4$ 行，比较 A、D、F 的平均 $E$。分别指出“优化边界”和“优化组规模”带来的改进。为什么原书仍推荐等距设计？</p>
<details><summary>展开答案</summary>
<div><p>A=68.6，D=67.0，F=66.9。优化边界（A→D）改进 $1.6$ 个百分点；在最优边界基础上再优化组规模（D→F）只改进 $0.1$ 个百分点。等距设计易实施、易解释，而额外收益不到两个百分点，所以原书认为等距已足够；不等距只在有最低安全样本量等实际需求时考虑。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 12.7　表 12.4 的代价</div>
<p>表 12.4 中 $K=2$ 的设计 B 与 A 相比，$E_\delta$ 和 $E_{4\delta}$ 各怎样变化？这说明“为极端效应优化”的代价是什么？</p>
<details><summary>展开答案</summary>
<div><p>A 的 $E_\delta=83.5$、$E_{4\delta}=54.0$；B 的 $E_\delta=91.1$、$E_{4\delta}=32.7$。B 在 $4\delta$ 处大幅改善（少 $21.3$ 个点），但在 $\delta$ 处退化（多 $7.6$ 个点）。代价是温和效应下的效率下降；若真实效应在 $\delta$ 附近，B 会让试验拖得更久。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 12.8　增加分析还是优化组规模</div>
<p>用表 12.5 的数字回答：$K=2\to3$ 增加一次等距分析，与 $K=2$ 采用自适应组规模相比，哪个改进更大？$K=5\to6$ 呢？</p>
<details><summary>展开答案</summary>
<div><p>$K=2$ 等组规模 74.8，$K=3$ 等组规模 66.1，改进 $8.7$ 个点；$K=2$ 自适应 72.5，比 $K=2$ 等组规模改进 $2.3$ 个点。所以增加一次分析远胜。$K=5$ 等组规模 60.9，$K=6$ 等组规模 59.8，改进 $1.1$ 个点；$K=5$ 自适应 59.2，比等组规模改进 $1.7$ 个点。此时自适应略胜，但差距很小，且实施更复杂。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 12.9　自适应与灵活</div>
<p>判断下列说法，并说明理由：“Schmitz 设计允许未来样本量依赖当前数据，所以它是第 24 章所说的灵活自适应设计。”</p>
<details><summary>展开答案</summary>
<div><p>错。Schmitz 设计是自适应但**不灵活**：未来信息量与边界作为当前数据的函数，在试验开始前就完全指定；必须按规则执行才能控制错误率。第 24 章的灵活设计允许在期中修改样本量，而不要求事先写出完整的依赖函数，代价是需要组合检验、条件误差函数等重新构造推断。两者都“依数据变”，但约束与推断工具不同。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 12.10　复算 $K=2$ 最优边界</div>
<p>用本讲 R 脚本或自行编程，在 $K=2$、$R=1.1$、$\alpha=0.025$、$\beta=0.1$ 下求最优边界 $(a_1,b_1,b_2)$。验证 $\alpha,\beta$ 与表 12.1 的 $K=2$ 值。</p>
<details><summary>展开答案</summary>
<div><p>本讲 R 脚本用 $a_1$ 一维搜索、$b_1,b_2$ 由 $\alpha,\beta$ 约束反解，得到 $a_1\approx0.620$、$b_1\approx2.281$、$b_2\approx2.066$，$\alpha=0.0250$、$\beta=0.1000$，积分准则值 $73.79\%$，与表 12.1 的 $73.8$ 一致。不同网格/$a_1$ 搜索范围会有末位差异，但应在 $0.1$ 个百分点内。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 12.11　“最优”的边界条件</div>
<p>有人说：“既然表 12.1 给出了最优设计，所有试验都应该用它。”这句话忽略了哪些条件？至少列出三条。</p>
<details><summary>展开答案</summary>
<div><p>至少忽略：(1) 最优性相对于特定准则（这里是 $N(\delta,\delta^2/4)$ 加权的积分）与特定 $\alpha,\beta,K,R$；(2) 它假设 $\delta$ 是先验已知的，若真实效应不同，设计不再最优；(3) 它假设信息量与样本量/成本成正比，延迟应答时不成立；(4) 它是一侧检验，不能直接搬到双侧或非劣效；(5) 最优边界形状可能难解释、难实施。所以它适合作基准，不是通用模板。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 12.12　设计一个基准比较</div>
<p>你要为一个 $K=4$、$\alpha=0.025$、在 $\delta$ 处功效 $0.9$ 的试验选择设计。请写出一个比较方案：至少包括等距 $\rho$ 族、等距最优边界、优化组规模的最优边界三类，并说明用什么指标、怎样处理 $R$。</p>
<details><summary>展开答案</summary>
<div><p>可固定 $R=1.1$ 或让 $R\in\{1.05,1.1,1.2\}$ 分别比较；对每类设计计算 $\int f(\theta)E_\theta(\mathcal I_T)d\theta$（或表 12.2 的三点平均），同时报告 $\mathcal I_{\max}$、边界、$\alpha,\beta$ 复核值与实施复杂度。比较时必须在同一 $R$ 下看边界形状，再跨 $R$ 看最大样本量与期望信息的权衡；不要只报一个平均值而隐藏 $\theta$ 上的差异。若优化组规模的收益小于约 1 个百分点，优先选等距方案。</p></div>
</details>
</div>

## 英汉术语

| 中文 | English | 说明 |
|---|---|---|
| 最优成组序贯检验 | optimal group sequential test | 相对于某准则与约束而言 |
| 期望信息量 | expected information | $E_\theta(\mathcal I_T)$，终止时的平均观测信息 |
| 膨胀因子 | inflation factor | $R=\mathcal I_{\max}/\mathcal I_{f,1}$ |
| 固定样本信息量 | fixed sample information | $\mathcal I_{f,1}$，达到指定功效所需的信息 |
| 约束优化 | constrained optimization | 在 $\alpha,\beta$ 约束下最小化目标 |
| 拉格朗日乘子 | Lagrange multiplier | 本章的 $d_1,d_2$ 扮演此角色 |
| 支撑超平面 | supporting hyperplane | 把约束最优与 Bayes 最优联系起来的几何图像 |
| Bayes 序贯决策问题 | Bayes sequential decision problem | 先验、损失、抽样代价、动态规划 |
| 先验分布 | prior distribution | 本章多为计算装置，第 13 章才作实质先验 |
| 损失函数 | loss function | $L(D_1,0)=d_1$、$L(D_0,\delta)=d_2$ |
| 抽样代价 | sampling cost | $c(\theta)$ 每单位信息 |
| 值函数 | value function | $V_k(z)$，从第 $k$ 次分析起的最小未来代价 |
| 逆向归纳 | backward induction | 从 $K$ 向 $1$ 递推 |
| 动态规划 | dynamic programming | 本章计算最优边界的核心算法 |
| 继续域 | continuation region | $a_k<z<b_k$ |
| 无效边界 | futility boundary | $a_k$，越过则接受 $H_0$ |
| 疗效边界 | efficacy boundary | $b_k$，越过则拒绝 $H_0$ |
| 信息量水平 | information level | $\mathcal I_k$ |
| 组规模 | group size | 相邻分析之间新增的样本/信息 |
| 等距信息量 | equally spaced information | $\mathcal I_k=(k/K)R\mathcal I_{f,1}$ |
| $\rho$ 族 | Rho family | $f(t)=\min\{\alpha,\alpha t^\rho\}$ 等 |
| Gamma 族 | Gamma family | 基于 $1-e^{-\gamma t}$ 的消耗函数 |
| 幂函数族 | power family | 第 5 章的参数化边界族 |
| $\Delta$ 族 | Delta family | Pampallona–Tsiatis 的推广 |
| 序贯规划的决策程序 | sequentially planned decision procedure | Schmitz 设计的名称 |
| 数据依赖的组规模 | data-dependent group sizes | $\mathcal I_{k+1}$ 是 $z_k$ 的函数 |
| 自适应 | adaptive | 未来设计依赖当前数据 |
| 灵活 | flexible | 允许期中修改样本量而不预先写死规则 |
| 基准 | benchmark | 最优设计的主要用途之一 |

## 易错点

1. **把“最优”当成绝对概念。** 本章的最优总是相对于准则（$E_{\delta/2}$、三点平均、积分）、$\alpha,\beta,K,R$ 与先验/权重。换一个准则，最优设计就变。
2. **把 $d_1,d_2$ 当成 $\alpha,\beta$。** 它们是拉格朗日乘子，单位是代价，不是概率；要通过调参使错误率等于约束。
3. **把 Bayes 先验当成作者的真实信念。** 在 §12.2 的先验主要是计算装置；第 13 章的 Bayes 设计才把先验作为实质输入。两者可以形式相同，解释不同。
4. **只在一个 $\theta$ 上最小化。** 在 $\delta/2$ 最优点最优，可能在 $\delta$ 或 $2\delta$ 很差；表 12.4 的 B/E 就是例子。
5. **把表 12.1 的百分比当成绝对信息量。** 表中是占 $\mathcal I_{f,1}$ 的百分比；绝对信息量要乘 $\mathcal I_{f,1}$，而 $\mathcal I_{f,1}$ 依赖 $\delta,\alpha,\beta$。
6. **混用功效 0.8 与 0.9 的表。** 表 12.2–12.4 是功效 $0.8$（$\mathcal I_{f,1}=7.849$）；表 12.1、12.5 是 $0.9$（$10.507$）。直接用百分比跨表比较会错。
7. **把 $R$ 的最优值当成推荐最大样本量。** $R^*$ 可能较大（$K=20$ 时 1.59），但实践中常选更低 $R$，因为最大样本量是硬约束。
8. **忽略 $R$ 上限。** 表 12.2–12.4 的 $R$ 以 $1.2$ 为上限；很多行正好取 $1.20$，说明最优在边界上，不代表无约束最优就是 $1.2$。
9. **把 A 与 D 的差当成“组规模优化”。** A→D 是边界优化；D→F 才是组规模优化。顺序不能反。
10. **把 $\rho$ 族与 Pampallona–Tsiatis 族混为一谈。** 两者都是错误消耗/参数族，但函数形式不同；图 12.1 的曲线不能互换。
11. **认为 Schmitz 设计是“灵活”的。** 它要求事先写死“当前数据→未来信息量/边界”的规则；不按规则执行会破坏错误率。
12. **认为“自适应”一定比“多一次分析”好。** 表 12.5 显示，$K$ 小时多一次分析往往更划算；$K$ 大时两者接近。
13. **用期望信息直接替代期望样本量。** 只有信息与样本量/事件数近似成正比时才成立；延迟应答要用第 14 章的准则。
14. **忽略网格与插值误差。** 动态规划在 $z$ 网格上算，边界与 $\alpha,\beta$ 要用前向递推复核；不同网格会给出末位差异。
15. **把单侧最优设计直接用于双侧。** 表 12.1–12.5 都是单侧；双侧的最优边界不同（Eales 1991；Eales & Jennison 1995）。
16. **把“最优边界”当成“永远更好”。** 最优边界可能形状复杂、难以解释；等距 $\rho$ 族与最优的差距往往只有 1–2 个百分点（表 12.2），实践上更可取。
17. **忘记最优设计依赖 $\delta$。** 若真实效应小于计划 $\delta$，为 $\delta$ 优化的设计可能不如更稳健的 $\rho$ 族；敏感性分析应纳入设计报告。

## 原书问题记录

| # | 位置 | 问题 | 处理 |
|---:|---|---|---|
| 1 | 原书 §12.3 正文（印刷页 253–254）与表 12.2–12.4 | 正文先引用 Eales & Jennison (1992) 的 $\alpha=0.05$、功效 $0.95$ 例子，随后表 12.2–12.4 改用 $\alpha=0.025$、功效 $0.8$。两处设定不同，但正文没有在表前再次强调功效已改为 $0.8$，读者容易把两套数字混用。 | 本讲在表 12.2 前明确写出 $\alpha=0.025$、功效 $0.8$、$\mathcal I_{f,1}=7.849$，并在易错点第 6 条提醒与表 12.1/12.5 的功效 $0.9$ 区分。 |
| 2 | 原书表 12.2 的 $K=3$ A 与 B 行（印刷页 254） | A（等距 $\rho$）与 B（优化 $\mathcal I_1$ 后等距）的 $R,\rho,\mathcal I_1$ 与所有 $E_\theta$ 完全相同。这不是排版重复，而是说明在 $K=3$ 时最优 $\mathcal I_1$ 恰好等于等距值 $40.0$；但表中没有脚注说明，容易被误认为复制错误。 | 本讲在表后注明“B 与 A 相同是因为最优 $\mathcal I_1$ 落在等距点”，不把它当作表格错误。 |
| 3 | 原书表 12.4 的 $K=2$ B/E 行（印刷页 257） | B/E 的 $E_\delta$ 分别为 $91.1$、$94.3$，明显高于 A 的 $83.5$；这是为 $4\delta$ 优化的代价，但表头只写“最小化 (12.6)”，没有提醒读者看各 $\theta$ 列。 | 本讲在表后专门用一段量化这个退化，并在练习 12.7 中要求读者解释；不把平均值当作唯一结论。 |
| 4 | 原书表 12.5 的“Optimal design with K equal group sizes”列（印刷页 258） | 该列是“等组规模下优化边界”的设计，不是 $\rho$ 族错误消耗设计；表头没有显式写“优化边界”，读者可能误以为它是 A 行（等距 $\rho$）。 | 本讲在表 12.5 前写明三类设计的定义；在案例中把 $60.9$ 解释为“最优等组规模边界”，不称为 $\rho$ 族。 |

## 复习清单

- [ ] 我能说出本章“最优”相对于哪四个要素：准则、$\alpha/\beta$、$K/R$、先验或权重。
- [ ] 我能从先验、损失、抽样代价写出 (12.1)，并解释三项各自的来源。
- [ ] 我能解释为什么调 $d_1,d_2$ 可以得到约束最优，以及它们不是 $\alpha,\beta$。
- [ ] 我能写出终端值 $V_K$ 与逆向递推 $V_k$，并指出边界方程 $S_k=C_k$。
- [ ] 我能说明动态规划与第 11 章预测效能/无效边界的关系。
- [ ] 我能解释表 12.1 的 $U$ 形与最优 $R$ 随 $K$ 右移。
- [ ] 我能区分表 12.1（功效 0.9）与表 12.2–12.4（功效 0.8）的 $\mathcal I_{f,1}$。
- [ ] 我能读出表 12.2 中 A→D 是边界优化、D→F 是组规模优化。
- [ ] 我能用表 12.2 的数字说明优化组规模的收益不到两个百分点。
- [ ] 我能解释表 12.4 中 B/E 为什么在 $\delta$ 处退化。
- [ ] 我能说明“增加一次分析”与“自适应组规模”在不同 $K$ 下的取舍。
- [ ] 我能说出 Schmitz 设计的规则形式，以及它为什么不是“灵活”的。
- [ ] 我能复述原书关于等距信息量、至多五次分析、$R=1.05$–$1.10$ 的实践建议。
- [ ] 我能用 R 复算 $K=2$ 的最优边界，并核对 $\alpha,\beta$ 与表 12.1。
- [ ] 我能解释为什么最优设计适合作基准，而不一定适合作最终方案。
- [ ] 我能列出至少三条“最优设计依赖的前提”，并在方案评审中逐条检查。
- [ ] 我能把本章的结论与第 13 章 Bayes 设计、第 24 章样本量重估联系起来。
- [ ] 我能识别“把单侧最优设计直接用于双侧/非劣效”的错误。
- [ ] 我能解释为什么延迟应答时 $E_\theta(\mathcal I_T)$ 不能直接替代成本。
- [ ] 我能设计一个包含 $\rho$ 族、最优边界、优化组规模三类的基准比较。

> **下一讲**：[第 13 章　贝叶斯进路](13-bayesian-approach.html) —— 本章把最优频率派设计写成了一个 Bayes 决策问题的解；下一讲会把先验从“计算装置”变成真正的设计输入，讨论基于后验的停止规则、foregone conclusion 与 Bayes 决策规则。
