# 第 5 章　单侧检验

> “双侧检验问的是‘有没有差异’，单侧检验问的是‘是不是更好’。一旦问题变成后者，试验就多了一条下边界：什么时候可以承认失败、停止。上边界与下边界如何配合，取决于一个看似行政、实则决定 I 类错误的约定——无效边界是约束性的，还是仅作指导。”——对原书第 5 章开篇思路的转述

## 学习目标

读完这一讲，你应该能够：

1. 说明单侧检验的适用场景，以及为什么监管语境下常取 $\alpha=0.025$，并写出固定样本信息量 (5.1)。
2. 写出一般单侧成组序贯检验的停止规则 (5.2)，区分有效性边界与无效边界。
3. 用自己的话解释 **binding** 与 **non-binding** 无效边界的差别，以及为什么这个差别会改变上边界的校准方式。
4. 写出幂函数族的边界 (5.3) 与末次信息量 (5.4)，并用 (5.5)–(5.6) 说明两个常数如何由 I 类错误与功效共同确定。
5. 证明 $\tilde C_1,\tilde C_2$ 不依赖 $\delta$，并写出不含 $\delta$ 的边界形式 (5.7)。
6. 把上、下边界分别解释为对 $\theta=0$ 与 $\theta=\delta$ 的重复显著性检验，并写出膨胀因子 $\tilde R$。
7. 读懂表 5.1–5.3：分析次数 $K$ 与形状参数 $\Delta$ 如何改变最大样本量与期望样本量；为什么负的 $\Delta$ 值得考虑，而 $\Delta>0.25$ 没有列入表中。
8. 构造非约束性上边界 (5.10)–(5.11)，说明为什么它不依赖 $\beta$、不依赖下边界，且必有 $b_k>z_\alpha$。
9. 对 §5.4 的三种无效策略，独立复算常数、边界、I 类错误、功效与期望样本量，并解释非约束性边界的代价。
10. 在信息增量不等时，坚持使用固定的 Z 边界 (5.7)，读懂表 5.12 中 $\pi$ 与 $r$ 的分工。
11. 构造单侧成组序贯 $t$ 检验 (5.17)，用 (5.18)–(5.19) 近似功效，并说明为什么方差未知时信息量不可预测。
12. 描述 Whitehead 三角检验：连续 2-SPRT、Siegmund 超出量修正 (5.21)–(5.23)、$\xi$ 调整与“圣诞树调整”，并判断它何时优于幂函数族。

## 先修检查

这一讲默认你已经掌握：

- **第 2 章**：Pocock、O'Brien–Fleming、Wang–Tsiatis 边界；Armitage 迭代积分；膨胀因子 $R$。
- **第 3 章**：典范联合分布 (3.1)；$Z_k$、得分统计量 $S_k=Z_k\sqrt{\mathcal I_k}$；信息水平；可预测性条件。
- **第 4 章**：双侧幂函数族与 Wang–Tsiatis 的关系；成组序贯 $t$ 检验的“显著性水平进路”；信息增量不等时的固定 Z 边界。
- **基础推断**：单侧检验、复合原假设、非中心 $t$ 分布、布朗运动与独立增量。

若其中某一条不熟，先回到对应讲次。本章不会重复第 3 章的典范分布，只会在它的基础上增加“第二条边界”。

> **教学补充：本章的阅读顺序。** 第一遍先读 §5.1–5.2 与 §5.4：前者建立单侧检验的决策结构，后者用一个完整例子把 binding、no futility、non-binding 三种策略并排算一遍。§5.3 是 §5.4 的理论依据，可以第二遍再精读。§5.5–5.7 是三套“把方法用出去”的技术：不等信息、未知方差、Whitehead 三角检验。不要把 §5.7 当成另一种边界族；它回答的是“怎样用初等计算得到一条对信息序列相当稳健的三角边界”。

---

## 5.1 引言：单侧检验不是“把双侧除以二”

### 5.1.1 方向性假设与 $\alpha=0.025$ 的由来

单侧检验针对的是有方向的备择假设，例如

\[
H_0:\theta\le 0
\quad\text{对}\quad
H_A:\theta>0.
\]

设 $\theta$ 度量新治疗相对标准治疗的改善。只有产生更优应答的新治疗才可接受，因此研究的主要目标是区分 $\theta\le 0$ 与 $\theta>0$。在 $\theta\le 0$ 时做出“有利于新治疗”的判定，其概率在 $\theta=0$ 处最大；所以只需把 I 类错误控制在 $\theta=0$ 处。把原假设写成 $\theta\le 0$ 还是 $\theta=0$，在这个意义上差别不大。原书采用前一种写法，设计目标为：

- 在 $\theta=0$ 处，I 类错误概率为 $\alpha$；
- 在 $\theta=\delta$（$\delta>0$）处，功效为 $1-\beta$。

一个双侧 $\alpha=0.05$ 的检验，在 $\theta=0$ 处宣称“新治疗优效”的概率是 $0.025$。为了保持单侧与双侧的可比性，单侧检验通常取 $\alpha=0.025$；监管方也惯于把这一水平作为 III 期试验中优效性的证据标准。

固定样本、方差已知时，$Z\sim N(\theta\sqrt{\mathcal I},1)$。拒绝域 $Z>\Phi^{-1}(1-\alpha)$ 给出 I 类错误 $\alpha$。要在 $\theta=\delta$ 处达到功效 $1-\beta$，所需信息量为

\[
\mathcal I_{f,1}
=
\frac{\{\Phi^{-1}(1-\alpha)+\Phi^{-1}(1-\beta)\}^2}{\delta^2}.
\tag{5.1}
\]

下标 $1$ 表示单侧。与双侧的 (4.6) 相比，唯一的差别是 $\Phi^{-1}(1-\alpha)$ 取代了 $\Phi^{-1}(1-\alpha/2)$。当 $\alpha=0.025$ 时两者都等于 $1.960$，所以数值上单侧 $0.025$ 与双侧 $0.05$ 的固定样本信息量相同；但**错误概率的分配**不同：单侧把所有 $\alpha$ 放在上尾，双侧把它分到两尾。对 $\theta>0$，单侧检验的功效因此略高。

> **作者观点**：原书反复强调，单侧检验的合理性来自“另一方向不可能或不重要”，而不是来自“想让结果更容易显著”。如果真实效应可能为负、且负效应也有临床意义，单侧检验会把“显著变差”误判为“无效”，这在监管上通常不可接受。

### 5.1.2 一般停止规则与两类边界

设最多 $K$ 次分析，第 $k$ 次得到 $Z_k$。一般单侧成组序贯检验由常数对 $(a_k,b_k)$ 定义，$a_k<b_k$（$k=1,\ldots,K-1$），且 $a_K=b_K$：

\[
\begin{aligned}
&\text{第 }k=1,\ldots,K-1\text{ 组之后：}\\
&\qquad Z_k\ge b_k &&\text{停止，拒绝 }H_0;\\
&\qquad Z_k\le a_k &&\text{停止，接受 }H_0;\\
&\qquad \text{否则} &&\text{继续到第 }k+1\text{ 组};\\
&\text{第 }K\text{ 组之后：}\\
&\qquad Z_K\ge b_K &&\text{停止，拒绝 }H_0;\\
&\qquad Z_K<a_K &&\text{停止，接受 }H_0.
\end{aligned}
\tag{5.2}
\]

$a_K=b_K$ 保证试验在第 $K$ 次分析终止。上边界 $\{b_k\}$ 称为**有效性边界**（efficacy boundary）：越过它，新治疗被认为有效。下边界 $\{a_k\}$ 称为**无效边界**（futility boundary）：越过它，出现阳性结果的可能性已经很小，继续试验被视为徒劳。Gould (1983) 把这一决定称为“放弃已经失败的事业”（abandoning a lost cause）。

关键区别在于下边界的**约束力**：

- **约束性（binding）**：可以假定试验一越过 $a_k$ 就停止。上、下边界在设计中是联合校准的，$a_k$ 越早、越低，$b_k$ 就可以相应调整。
- **非约束性（non-binding）**：监查委员会在建议终止时可以额外考虑其他信息，因此不保证越过 $a_k$ 就停。此时上边界必须单独校准，使得**即使试验越过下边界后继续**，I 类错误仍不超过 $\alpha$。

如果设计时假定下边界是约束性的，实践中却只把它当“指导”，I 类错误就会被抬高。FDA 的自适应设计指南（FDA, 2019a, Sec. V A）对此有明确警告：即使试验在达到预先设定的约束性无效规则之后继续，无论最终分析结果如何，监管机构都很可能认定该试验未能提供疗效证据。原书引用这段话，是为了说明：**约束性不是统计学家内部的术语，而是会影响监管结论的承诺**。

> **教学补充：为什么“继续”会抬高 I 类错误。** 约束性设计把“越过下边界就停”计入了上边界的校准：一些本来会在后期越过上边界的样本路径，被下边界提前截断了。如果实际继续，这些路径重新获得越过上边界的机会，总 I 类错误就超过 $\alpha$。第 5.4 节的数值例子会看到：设计 (a) 从 $0.025$ 升到约 $0.028$。

### 5.1.3 本章路线

- **§5.2 幂函数族**：Emerson & Fleming (1989) 提出、Pampallona & Tsiatis (1994) 扩充的一族单侧检验。边界由形状参数 $\Delta$ 索引；$\Delta$ 越大，越容易提前停止，但最大样本量也越大。
- **§5.3 非约束性无效边界**：把上边界与下边界解耦，给出 $C_1'$、$R'$、$C_2^*$、$R^*$ 四组常数。
- **§5.4 三种无效策略**：同一个两治疗比较例子，分别用 binding、no futility、non-binding 三种设计算到底。
- **§5.5 不等信息增量**：沿用固定的 Z 边界，不把观测到的 $\mathcal I_k$ 代回 (5.3)；这是第 4.2 节显著性水平进路的单侧版本。
- **§5.6 单侧 $t$ 检验**：把 (5.7) 的边界套在 $T_k$ 上，用 $t$ 分布的尾概率匹配 Z 检验的边际尾概率。
- **§5.7 Whitehead 三角检验**：从连续 2-SPRT 出发，用 Siegmund 的期望超出量修正得到离散边界；配上“圣诞树调整”，对一般信息序列相当稳健。

原书还预告了第 8 章的错误消耗进路。对信息序列高度不可预测的试验，错误消耗比幂函数族更精确；8.3.2 节的 Rho 族提供了与幂函数族相近的一整套选择。本讲只在 §5.5 末尾点出这一接口，不展开。

---

## 5.2 单侧成组序贯检验的幂函数族

### 5.2.1 检验的定义

幂函数族针对**等距信息增量**设计：

\[
\mathcal I_k=\frac{k}{K}\mathcal I_K,
\qquad k=1,\ldots,K.
\]

参数为 $\Delta$ 的检验，其临界值为

\[
b_k=\tilde C_1(K,\alpha,\beta,\Delta)\left(\frac{k}{K}\right)^{\Delta-1/2},
\qquad
a_k=\delta\sqrt{\mathcal I_k}
-\tilde C_2(K,\alpha,\beta,\Delta)\left(\frac{k}{K}\right)^{\Delta-1/2},
\tag{5.3}
\]

$k=1,\ldots,K$。为使 $a_K=b_K$，末次信息量必须取

\[
\mathcal I_K
=
\frac{\{\tilde C_1(K,\alpha,\beta,\Delta)+\tilde C_2(K,\alpha,\beta,\Delta)\}^2}{\delta^2}.
\tag{5.4}
\]

两个常数由 I 类错误与 II 类错误条件确定：

\[
\Pr_{\theta=0}\left(
\bigcup_{k=1}^{K}
\{a_j<Z_j<b_j,\ j=1,\ldots,k-1;\ Z_k\ge b_k\}
\right)
=\alpha,
\tag{5.5}
\]

\[
\Pr_{\theta=\delta}\left(
\bigcup_{k=1}^{K}
\{a_j<Z_j<b_j,\ j=1,\ldots,k-1;\ Z_k\le a_k\}
\right)
=\beta.
\tag{5.6}
\]

在典范联合分布 (3.1) 下，这两个概率可用第 3.5 节的 Armitage 迭代积分计算；两个常数由二维搜索求得。

**为什么常数不依赖 $\delta$。** 由 (5.4)，$\delta\sqrt{\mathcal I_k}=(\tilde C_1+\tilde C_2)\sqrt{k/K}$。把它代入 (5.3) 的下边界，得到不含 $\delta$ 的形式：

\[
b_k=\tilde C_1\left(\frac{k}{K}\right)^{\Delta-1/2},
\qquad
a_k=(\tilde C_1+\tilde C_2)\left(\frac{k}{K}\right)^{1/2}
-\tilde C_2\left(\frac{k}{K}\right)^{\Delta-1/2}.
\tag{5.7}
\]

在 $\theta=0$ 下，$Z_k$ 的均值全为 0，相关系数只依赖 $\mathcal I_k/\mathcal I_K$ 的比值；在 $\theta=\delta$ 下，均值是 $(\tilde C_1+\tilde C_2)\sqrt{k/K}$，也只依赖两个常数。因此 (5.5)–(5.6) 与 $\delta$ 无关。这个性质有两个实际后果：

1. 边界可以先用 $(K,\alpha,\beta,\Delta)$ 定下来，再根据 $\delta$ 选样本量；
2. 若实际信息水平是等距的，但末次信息量 $\mathcal I_K^*$ 与计划不同，I 类错误仍恰为 $\alpha$；功效会在 $\theta=\delta\sqrt{\mathcal I_K/\mathcal I_K^*}$ 处达到 $1-\beta$。

**重复显著性检验的解释。** 上边界可以看作对 $\theta=0$ 的重复显著性检验，$Z_k$ 的临界值与 $k^{\Delta-1/2}$ 成比例。下边界则来自对 $\theta=\delta$ 的重复显著性检验：在 $\theta=\delta$ 下，$Z_k-\delta\sqrt{\mathcal I_k}$ 的均值为 0；当它小于与 $k^{\Delta-1/2}$ 成比例的临界值时，接受 $H_0$。这与第 2.7.1 节的 Wang–Tsiatis 检验有相似之处，但这里的上下边界由同一组 $(\tilde C_1,\tilde C_2)$ 联合校准。

**膨胀因子。** 由 (5.1) 与 (5.4)，

\[
\tilde R(K,\alpha,\beta,\Delta)
=
\frac{\mathcal I_K}{\mathcal I_{f,1}}
=
\frac{\{\tilde C_1+\tilde C_2\}^2}
{\{\Phi^{-1}(1-\alpha)+\Phi^{-1}(1-\beta)\}^2}.
\]

**一个完整的算例。** 取 $K=4$、$\Delta=0$、$\alpha=0.025$、$1-\beta=0.9$。查表 5.2（或复算）得

\[
\tilde C_1=1.978,\qquad
\tilde C_2=1.385,\qquad
\tilde R=1.077.
\]

于是边界为

\[
(b_1,\ldots,b_4)=(3.957,\ 2.798,\ 2.284,\ 1.978),
\]

\[
(a_1,\ldots,a_4)=(-1.089,\ 0.419,\ 1.313,\ 1.978).
\]

若 $\delta=5$，则 $\mathcal I_4=1.077\times 0.420=0.453$；在两样本、$\sigma=10$ 的设定下，每组需要 $200\times0.453=90.6$ 个观测，即四个等规模组、每组 23 人。

> **易错点：$b_K<z_\alpha$ 的情形。** 表 5.1–5.3 中有一些 $C_1<1.960$ 的格子。此时若试验走到最后，可能在 $Z_K<1.96$ 时拒绝 $H_0$。I 类错误仍被控制在 $\alpha$，但这种拒绝“缺乏说服力”。原书建议把 $a_K,b_K$ 提高到 $z_\alpha$，或在施加该约束后重新计算两个常数。读表时不要只看 I 类错误，还要看末次临界值。

### 交互演示：图 5.1　幂函数族的上下边界

```html
<div class="viz" data-viz>
  <div class="viz-head">
    <p class="viz-title">图 5.1　幂函数族单侧检验：形状参数如何改变两条边界</p>
    <p class="viz-sub">$\alpha=0.025$、目标功效 0.90、$\delta=0.2$；常数为表 5.2 的数值。切换 $\Delta$ 与 $K$ 看上下边界如何张开；切换 Z/S 尺度看“重复显著性检验”的三角形在得分尺度上是什么样子。</p>
  </div>
  <div class="viz-body">
    <div class="viz-controls">
      <div class="ctl">
        <label for="v51-d">形状参数 $\Delta$</label>
        <select id="v51-d">
          <option value="-0.5">−0.50</option>
          <option value="-0.25">−0.25</option>
          <option value="0" selected>0.00</option>
          <option value="0.25">0.25</option>
        </select>
      </div>
      <div class="ctl">
        <label for="v51-k">分析次数 $K$</label>
        <select id="v51-k">
          <option value="2">2</option>
          <option value="3">3</option>
          <option value="4" selected>4</option>
          <option value="5">5</option>
          <option value="10">10</option>
        </select>
      </div>
      <div class="ctl">
        <label for="v51-scale">尺度</label>
        <select id="v51-scale">
          <option value="z" selected>Z 尺度</option>
          <option value="s">S 尺度（得分）</option>
        </select>
      </div>
    </div>
    <div id="v51-chart"></div>
    <div class="viz-readout" id="v51-readout"></div>
    <div class="viz-legend">
      <span class="item"><span class="swatch" style="background:var(--series-1)"></span>有效性边界 $b_k$</span>
      <span class="item"><span class="swatch" style="background:var(--series-2)"></span>无效边界 $a_k$</span>
      <span class="item"><span class="swatch" style="background:var(--line-strong)"></span>继续区</span>
    </div>
  </div>
</div>
<script>
(function () {
  function init() {
    var host = document.getElementById("v51-chart");
    if (!host || !window.Sequential) return;
    var S = window.Sequential;
    var PF = {
      "2|-0.50": {C1:1.958, C2:1.286, R:1.002, IK:263.09},
      "2|-0.25": {C1:1.954, C2:1.302, R:1.009, IK:265.04},
      "2|0.00": {C1:1.957, C2:1.338, R:1.033, IK:271.43},
      "2|0.25": {C1:2.002, C2:1.398, R:1.100, IK:289.00},
      "3|-0.50": {C1:1.952, C2:1.305, R:1.010, IK:265.20},
      "3|-0.25": {C1:1.953, C2:1.326, R:1.024, IK:268.80},
      "3|0.00": {C1:1.968, C2:1.366, R:1.058, IK:277.89},
      "3|0.25": {C1:2.032, C2:1.449, R:1.153, IK:302.93},
      "4|-0.50": {C1:1.951, C2:1.317, R:1.017, IK:267.00},
      "4|-0.25": {C1:1.956, C2:1.342, R:1.035, IK:271.92},
      "4|0.00": {C1:1.978, C2:1.385, R:1.077, IK:282.74},
      "4|0.25": {C1:2.053, C2:1.481, R:1.189, IK:312.23},
      "5|-0.50": {C1:1.952, C2:1.327, R:1.023, IK:268.80},
      "5|-0.25": {C1:1.960, C2:1.353, R:1.044, IK:274.40},
      "5|0.00": {C1:1.987, C2:1.400, R:1.091, IK:286.79},
      "5|0.25": {C1:2.070, C2:1.503, R:1.214, IK:319.16},
      "10|-0.50": {C1:1.958, C2:1.352, R:1.043, IK:273.90},
      "10|-0.25": {C1:1.974, C2:1.383, R:1.072, IK:281.74},
      "10|0.00": {C1:2.011, C2:1.438, R:1.132, IK:297.39},
      "10|0.25": {C1:2.115, C2:1.560, R:1.285, IK:337.64}
    };
    var dEl = document.getElementById("v51-d");
    var kEl = document.getElementById("v51-k");
    var sEl = document.getElementById("v51-scale");
    var read = document.getElementById("v51-readout");

    function draw() {
      var K = +kEl.value, D = +dEl.value, scale = sEl.value;
      var p = PF[K + "|" + D.toFixed(2)];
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
          var rt = Math.sqrt(t[j] * p.IK);
          yb[j] *= rt; ya[j] *= rt;
        }
      }
      var lo = Math.min.apply(null, ya), hi = Math.max.apply(null, yb);
      var pad = 0.12 * (hi - lo);
      var y0 = lo - pad, y1 = hi + pad;

      var chart = new S.Chart(host, {
        height: 340,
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
      var pb = [], pa = [];
      for (var k = 0; k < K; k++) {
        pb.push([t[k], yb[k]]);
        pa.push([t[k], ya[k]]);
      }
      chart.band(pb, pa, { color: "var(--series-3)", opacity: 0.08 });
      chart.line(pb, { color: "var(--series-1)", width: 2.6 });
      chart.line(pa, { color: "var(--series-2)", width: 2.6 });
      chart.dots(pb, { color: "var(--series-1)", r: 3.6 });
      chart.dots(pa, { color: "var(--series-2)", r: 3.6 });
      chart.label(0.04, yb[0], "拒绝 H0", { color: "var(--series-1)" });
      chart.label(0.04, ya[0], "接受 H0", { color: "var(--series-2)", dy: 14 });
      chart.label(0.55, (yb[0] + ya[0]) / 2, "继续", { color: "var(--ink-2)" });

      var b1 = b[0].toFixed(3), a1 = a[0].toFixed(3);
      var bk = b[K - 1].toFixed(3), ak = a[K - 1].toFixed(3);
      read.innerHTML = "<p><b>K = " + K + "，Δ = " + D.toFixed(2) + "</b>：" +
        "C1 = " + p.C1.toFixed(3) + "，C2 = " + p.C2.toFixed(3) +
        "，R = " + p.R.toFixed(3) + "，I_K = " + p.IK.toFixed(1) + "。</p>" +
        "<p>首末边界：" + (scale === "z"
          ? "b1 = " + b1 + "，bK = " + bk + "；a1 = " + a1 + "，aK = " + ak
          : "S 上界 = " + yb[0].toFixed(1) + " → " + yb[K - 1].toFixed(1) +
            "；S 下界 = " + ya[0].toFixed(1) + " → " + ya[K - 1].toFixed(1)) +
        "。</p>" +
        "<p>Δ 增大时，两条边界在早期张得更开，提前停止的机会更多，但末次信息量 I_K 与最大样本量也更大。" +
        "在 S 尺度上，Δ = 0 的上边界是一条水平线，下边界是一条斜线——这正是“三角形”的来源。</p>";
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

> **读图提示**：先把 $\Delta$ 从 $-0.5$ 调到 $0.25$，看 $b_1$ 如何抬高、$I_K$ 如何增大；再切到 S 尺度，观察 $\Delta=0$ 时上边界近似水平、下边界斜向上，两条线在末次分析相交。这个“三角形”会在 §5.7 与 Whitehead 的三角检验并排比较。

### 5.2.2 幂函数族检验的性质

原书沿袭其他作者的做法，用样本量表述性质；但当信息量与样本量不成正比时，表 5.1–5.3 的结果实际关乎信息量。与第 2、4 章一样，最大样本量与期望样本量相对固定样本的比值不随 $\delta$ 改变。

**$K$ 的影响。** 对固定的 $\Delta$，$\tilde R$ 随 $K$ 增大，最大样本量增大；而 $\theta=0,\delta/2,\delta$ 处的期望样本量减小。把 $K$ 增到 5 或 10 以上，期望样本量的进一步下降很小，因此多数情形五次或更少的分析就足够。

**$\Delta$ 的影响。** $\Delta$ 越大，最大样本量越大，期望样本量在一定范围内越小。原书没有列入负 $\Delta$ 的检验，但复算表明：负 $\Delta$ 能大幅降低期望样本量，而最大样本量只比固定样本略高。反过来，$\Delta>0.25$ 时最大样本量迅速增大，期望样本量的下降却很有限，所以表中止于 $0.25$。

例如 $K=5$、$\alpha=0.025$、$1-\beta=0.8$、$\Delta=0.5$ 时，最大样本量是固定样本的 $1.694$ 倍，而 $\Delta=0.25$ 只有 $1.283$ 倍；在 $\theta=\delta$ 处的期望样本量为固定样本的 $73.1\%$，仅略低于 $\Delta=0.25$ 的 $73.9\%$；在 $\theta=0$ 与 $\delta/2$ 处反而更高（$51.5\%$ 对 $50.6\%$，$74.3\%$ 对 $72.4\%$）。这就是“多给提前停止的机会，代价是更大的最大样本量”。

**表 5.2 的节选。** 下表是 $\alpha=0.025$、$1-\beta=0.9$ 的复算值（括号内为原书表 5.2 的值；两者逐格一致到小数点后三位）：

| $K$ | $\Delta$ | $\tilde C_1$ | $\tilde C_2$ | $\tilde R$ | $E[N]/N_f$ at $0$ | at $\delta/2$ | at $\delta$ |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 2 | −0.50 | 1.958 | 1.286 | 1.002 | 80.6% | 96.2% | 97.3% |
| 2 | 0.00 | 1.957 | 1.338 | 1.033 | 68.6% | 88.4% | 84.7% |
| 2 | 0.25 | 2.002 | 1.398 | 1.100 | 67.2% | 85.7% | 79.4% |
| 4 | −0.50 | 1.951 | 1.317 | 1.017 | 70.2% | 87.5% | 84.1% |
| 4 | 0.00 | 1.978 | 1.385 | 1.077 | 61.1% | 81.4% | 75.9% |
| 4 | 0.25 | 2.053 | 1.481 | 1.189 | 55.9% | 78.4% | 71.0% |
| 10 | −0.50 | 1.958 | 1.352 | 1.043 | 64.9% | 82.5% | 78.1% |
| 10 | 0.00 | 2.011 | 1.438 | 1.132 | 55.6% | 76.6% | 70.4% |
| 10 | 0.25 | 2.115 | 1.560 | 1.285 | 50.1% | 73.5% | 65.4% |

**与最优设计的比较。** 表 5.4 给出 Barber & Jennison (2002) 计算的最优单侧成组序贯检验：在最大样本量固定为固定样本 $R$ 倍的约束下，最小化 $\{E_0(N)+E_\delta(N)\}/2$ 或 $E_{\delta/2}(N)$。结论是：最大样本量只需略高于固定样本，期望样本量就能大幅缩减。幂函数族在各自的最大样本量下相当有效，但比最优值仍差几个百分点。例如 $K=5$、$\Delta=0$ 的检验，$R=1.091$，两个期望样本量指标分别比可能的最低值高 4.0 与 1.3（以表中单位计）。

Emerson & Fleming (1989, p. 913) 曾说幂函数族在 $\theta=0$ 或 $\delta$ 处可达 99% 的效率。这与上面的比较不矛盾：他们的 99% 是在**不对最大样本量施加约束**、且对 $\Delta$ 取遍所有值时说的；这里则是在固定最大样本量为固定样本的低倍数下比较。

**上、下边界不同的形状参数。** 幂函数族可以扩展为 $\Delta_1\ne\Delta_2$：

\[
b_k=\tilde C_1(K,\alpha,\beta,\Delta_1,\Delta_2)\left(\frac{k}{K}\right)^{\Delta_1-1/2},
\]

\[
a_k=\delta\sqrt{\mathcal I_k}
-\tilde C_2(K,\alpha,\beta,\Delta_1,\Delta_2)\left(\frac{k}{K}\right)^{\Delta_2-1/2},
\tag{5.8}
\]

为使 $a_K=b_K$，

\[
\mathcal I_K
=
\frac{\{\tilde C_1(K,\alpha,\beta,\Delta_1,\Delta_2)
+\tilde C_2(K,\alpha,\beta,\Delta_1,\Delta_2)\}^2}{\delta^2}.
\tag{5.9}
\]

$\Delta_1$ 控制因有效性提前停止的程度，$\Delta_2$ 控制因无效提前停止的程度。例如可以给 $\Delta_2$ 取较大值以促进无效终止，给 $\Delta_1$ 取较小值，使有效性停止需要更极端的证据。

> **原书问题记录（本讲新增）。** §5.2.1 末段写“$\Delta=-0.5$ 与 $\Delta=0$ 的检验最大信息量分别为 $I_5=273.7$ 和 $293.2$”，但图 5.1 的标题是“四组观测”，且表 5.2 的常数给出 $I_4=267.0$ 与 $282.7$；§5.7 后文自己也用 $282.84$。这三个数字互不一致。$273.7$ 很接近 $K=10$、$\Delta=-0.5$ 的 $273.9$，疑为从另一个例子沿用的数值；下标 $5$ 也与“四组”矛盾。讲义以表 5.2 与 §5.7 的 $282.84$ 为准，不把 $273.7/293.2$ 当作四组设计的正确值。

---

## 5.3 非约束性无效边界

### 5.3.1 为什么不能把约束性边界当“指导”

在许多研究中，因无效而放弃试验的决定最好保留灵活性。即使下边界已被越过，监查委员会若看到其他潜在益处，也可能愿意让试验继续。问题是：**越过无效边界后继续，会提高最终越过上边界的概率**。如果设计时假定下边界是约束性的，而实践中只把它当指导，I 类错误就会超过 $\alpha$。

用 §5.4 的设计 (a) 做精确计算：上边界 $(3.957,2.798,2.284,1.978)$、下边界 $(-1.089,0.419,1.313,1.978)$，按约束性设计校准，I 类错误为 $0.0250$。若完全忽略下边界、只保留上边界，I 类错误升到 $0.0280$。这不是舍入误差，而是 $12\%$ 的相对膨胀。

> **作者观点**：原书把 binding/non-binding 的区别放在本章开头，是因为它不是“实施细节”，而是设计的一部分。方案里写“无效边界仅供参考”，就必须用非约束性的方法校准上边界；否则统计显著性与监管结论都会出问题。

### 5.3.2 只用上边界保护 $\alpha$

构造非约束性检验时，不再要求 (5.5)–(5.6) 同时成立，而只要求上边界满足

\[
\Pr_{\theta=0}\left(
\bigcup_{k=1}^{K}\{Z_k\ge b_k\}
\right)=\alpha.
\tag{5.10}
\]

这给 $K$ 个常数只施加了一个约束。可以仍取幂函数族形式：

\[
b_k=\tilde C_1'(K,\alpha,\Delta)\left(\frac{k}{K}\right)^{\Delta-1/2}.
\tag{5.11}
\]

给定 $K,\alpha,\Delta$，用 Armitage 递推由 (5.10) 解出 $\tilde C_1'$。与约束性设计不同，$\tilde C_1'$ 不依赖 $\beta$，也不依赖任何下边界 $\{a_k\}$；只要信息水平等距，它还不依赖 $\mathcal I_K$。

**为什么必有 $b_k>z_\alpha$。** 对任意 $k^*$，

\[
\Pr_{\theta=0}\{Z_{k^*}>b_{k^*}\}
<
\Pr_{\theta=0}\left(\bigcup_{k=1}^{K}\{Z_k>b_k\}\right)
=\alpha.
\]

在 $\theta=0$ 下，$Z_{k^*}$ 边际标准正态，所以 $b_{k^*}>z_\alpha$。特别地，$b_K>z_\alpha$。这正好避免了 §5.2.1 中“末次临界值低于 $z_\alpha$”的问题。

**没有无效边界时如何选 $\mathcal I_K$。** 若完全不设下边界，就按“不可能提前接受 $H_0$”处理，只在最终阶段接受。此时选 $\mathcal I_K$ 使

\[
\Pr_{\theta=\delta}\left(
\bigcup_{k=1}^{K}\{Z_k\ge b_k\}
\right)=1-\beta.
\tag{5.12}
\]

由于上边界已定，若信息等距，左端只依赖 $\mathcal I_K$；解 (5.12) 即得所需末次信息量。定义

\[
\tilde R'(K,\alpha,\beta,\Delta)=\frac{\mathcal I_K}{\mathcal I_{f,1}},
\]

其中 $\mathcal I_K$ 是满足 (5.12) 的值。表 5.5–5.7 给出 $\tilde C_1'$ 与 $\tilde R'$ 以及相应的期望样本量。

**带指导性下边界的非约束性设计。** 实践中，完全不设下边界可能让 $H_0$ 下的样本量太大；监查人员也更愿意预先备一条只作指导的边界。取上边界形状参数 $\Delta_1$，下边界形状参数 $\Delta_2$：

\[
a_k=\delta\sqrt{\frac{k}{K}\mathcal I_K}
-\tilde C_2^*(K,\alpha,\beta,\Delta_1,\Delta_2)
\left(\frac{k}{K}\right)^{\Delta_2-1/2}.
\tag{5.13}
\]

$\tilde C_2^*$ 与 $\mathcal I_K$ 由两个条件确定：

1. $a_K=b_K$，即

\[
\mathcal I_K=\frac{\{\tilde C_1'(K,\alpha,\Delta_1)+\tilde C_2^*\}^2}{\delta^2};
\]

2. 在严格遵循下边界时，$\theta=\delta$ 处 II 类错误为 $\beta$，即 (5.6)。

由此得到 $\tilde R^*(K,\alpha,\beta,\Delta_1,\Delta_2)=\mathcal I_K/\mathcal I_{f,1}$。表 5.8–5.10 给出 $\Delta_1=\Delta_2=\Delta$ 时的常数与性质。

**关键性质。** 在 (5.10) 的构造下：

- 无论下边界怎么用，I 类错误都不超过 $\alpha$；
- 任何因无效而提前停止，只会把实际 I 类错误压到 $\alpha$ 以下；
- 若严格遵循下边界，$\theta=\delta$ 处功效为 $1-\beta$；若越过仍继续，功效会高于 $1-\beta$，但期望样本量也更大。

原书还指出，因无效提前停止可以建立在随机截断（stochastic curtailment）的思想上：依据当前数据，若 $H_0$ 最终被拒绝的可能性很小，就终止试验。这可以是约束性的，也可以（更常见）是非约束性的；第 11 章会展开。

---

## 5.4 比较三种无效停止策略的示例

### 5.4.1 设定

平衡、平行、两治疗组比较；应答 $X_{Ai}\sim N(\mu_A,\sigma^2)$、$X_{Bi}\sim N(\mu_B,\sigma^2)$，$\sigma=10$ 已知。检验

\[
H_0:\mu_A\le\mu_B
\quad\text{对}\quad
H_A:\mu_A>\mu_B,
\]

即 $\theta=\mu_A-\mu_B\le 0$。设计参数：$\Delta=0$、$K=4$、$\alpha=0.025$、在 $\delta=5.0$ 处功效 $1-\beta=0.9$。

固定样本信息量：

\[
\mathcal I_{f,1}
=
\frac{(1.960+1.282)^2}{5.0^2}
=0.420.
\]

每组 $n$ 人时，$\hat\mu_A-\hat\mu_B$ 的方差为 $2\sigma^2/n=200/n$，信息为 $n/200$。因此固定样本需要 $n=200\times0.420=84.03$，向上取整为每组 85 人。

下面三种设计都分四阶段，$\alpha=0.025$，在 $\theta=5$ 处目标功效 $0.9$。

### 5.4.2 设计 (a)：约束性无效边界

由表 5.2，$\tilde R(4,0.025,0.1,0)=1.077$，所以

\[
\mathcal I_4=1.077\times0.420=0.453,
\qquad
n=200\times0.453=90.6,
\]

即四个等规模组、每组 23 人（共 92 人/组）。标准化统计量为

\[
Z_k=\frac{1}{\sqrt{2n_k\sigma^2}}
\left(\sum_{i=1}^{n_k}X_{Ai}-\sum_{i=1}^{n_k}X_{Bi}\right),
\qquad
\mathcal I_k=\frac{n_k}{200},
\tag{5.14}
\]

其中 $n_k$ 是第 $k$ 次分析时每组累计观测数。边界为

\[
b_k=1.978\left(\frac{k}{4}\right)^{-1/2},
\tag{5.15}
\]

\[
a_k=3.363\left(\frac{k}{4}\right)^{1/2}
-1.385\left(\frac{k}{4}\right)^{-1/2}.
\tag{5.16}
\]

数值为

\[
(b_1,\ldots,b_4)=(3.957,\ 2.798,\ 2.284,\ 1.978),
\]

\[
(a_1,\ldots,a_4)=(-1.089,\ 0.419,\ 1.313,\ 1.978).
\]

若走到第四次分析，$Z_4\ge1.978$ 拒绝，否则接受。

### 5.4.3 设计 (b)：不因无效而提前停止

取 $\Delta=0$、$K=4$、$\alpha=0.025$、$\beta=0.1$。由表 5.6，$\tilde C_1'(4,0.025,0)=2.024$，$\tilde R'(4,0.025,0.1,0)=1.022$。于是

\[
\mathcal I_4=1.022\times0.420=0.430,
\qquad
n=200\times0.430=85.9,
\]

即四个等规模组、每组 22 人（共 88 人/组）。上边界为

\[
b_k=2.024\left(\frac{k}{4}\right)^{-1/2},
\]

即 $(4.049,2.863,2.337,2.024)$；没有下边界。若走到第四次分析且 $Z_4<2.024$，接受 $H_0$。

按设计，任何提前终止并接受 $H_0$ 都会降低 I 类错误，也会降低 $\theta=\delta$ 处的功效。

### 5.4.4 设计 (c)：作为指导的非约束性无效边界

取 $\Delta_1=\Delta_2=0$。由表 5.9，$\tilde C_1'(4,0.025,0)=2.024$，$\tilde C_2^*(4,0.025,0.1,0,0)=1.386$，$R^*(4,0.025,0.1,0,0)=1.107$。于是

\[
\mathcal I_4=1.107\times0.420=0.465,
\qquad
n=200\times0.465=93.1,
\]

即四个等规模组、每组 24 人（共 96 人/组）。上边界与设计 (b) 相同：

\[
b_k=2.024\left(\frac{k}{4}\right)^{-1/2}.
\]

下边界仅作指导：

\[
a_k=3.410\left(\frac{k}{4}\right)^{1/2}
-1.386\left(\frac{k}{4}\right)^{-1/2},
\]

即 $(-1.068,0.451,1.353,2.024)$。若越过下边界而决定继续，由 (5.10) 知 I 类错误仍不超过 $\alpha$。

### 5.4.5 三种策略的并排比较

| 项目 | (a) binding | (b) none | (c) non-binding |
|---|---:|---:|---:|
| $\tilde C_1$ | 1.978 | 2.024 | 2.024 |
| $\tilde C_2$ | 1.385 | — | 1.386 |
| $\tilde R$ | 1.077 | 1.022 | 1.107 |
| $b_1$ | 3.957 | 4.049 | 4.049 |
| $b_2$ | 2.798 | 2.863 | 2.863 |
| $b_3$ | 2.284 | 2.337 | 2.337 |
| $b_4$ | 1.978 | 2.024 | 2.024 |
| $a_1$ | −1.089 | $-\infty$ | −1.068 |
| $a_2$ | 0.419 | $-\infty$ | 0.451 |
| $a_3$ | 1.313 | $-\infty$ | 1.353 |
| $a_4$ | 1.978 | 2.024 | 2.024 |
| I 类错误 | 0.025 | 0.025 | 0.022 |
| 功效（$\theta=5$） | 0.905 | 0.907 | 0.909 |
| 最大 $N$/组 | 92 | 88 | 96 |
| $E_0(N)$ | 52.2 | 87.7 | 54.0 |
| $E_{\delta/2}(N)$ | 69.6 | 82.8 | 72.8 |
| $E_\delta(N)$ | 64.6 | 65.6 | 67.6 |

（$N$ 为每组受试者数；设计 (c) 的 $E(N)$ 假定严格遵循建议的无效边界。）

**怎么读这张表。**

- (a) 的最大样本量与 $H_0$ 下期望样本量最小，但它的有效性依赖于“越过就停”。若实际继续，I 类错误从 $0.025$ 升到约 $0.028$。
- (b) 没有无效边界，$H_0$ 下期望样本量接近全样本（87.7/88），说明“不设无效边界”在无效情形下非常昂贵。它适合“无效停止不可行或不希望”的少数场景。
- (c) 的最大样本量比 (a) 高约 $4\%$，$H_0$ 下期望样本量只高约 $3\%$；换来的是无论下边界怎么用都守 $\alpha$。这是原书推荐的做法：给监查人员一条指导，同时保留灵活性和 I 类错误保护。

### 交互演示：图 5.2　三种无效策略与“越过之后继续”的代价

```html
<div class="viz" data-viz>
  <div class="viz-head">
    <p class="viz-title">图 5.2　binding、no futility 与 non-binding 的边界和代价</p>
    <p class="viz-sub">数据来自 §5.4 的两治疗比较例子（$K=4$、$\alpha=0.025$、$\theta=5$ 处功效 0.9）。切换设计看边界；切换“是否严格遵守无效边界”看 I 类错误与功效如何变化。</p>
  </div>
  <div class="viz-body">
    <div class="viz-controls">
      <div class="ctl">
        <label for="v52-design">无效策略</label>
        <select id="v52-design">
          <option value="a">(a) 约束性</option>
          <option value="b">(b) 无无效边界</option>
          <option value="c" selected>(c) 非约束性（指导）</option>
        </select>
      </div>
      <div class="ctl">
        <label for="v52-follow">无效边界</label>
        <select id="v52-follow">
          <option value="strict" selected>严格遵守</option>
          <option value="ignore">越过仍继续</option>
        </select>
      </div>
    </div>
    <div id="v52-chart"></div>
    <div class="viz-readout" id="v52-readout"></div>
    <div class="viz-legend">
      <span class="item"><span class="swatch" style="background:var(--series-1)"></span>有效性边界</span>
      <span class="item"><span class="swatch" style="background:var(--series-2)"></span>无效边界</span>
    </div>
  </div>
</div>
<script>
(function () {
  function init() {
    var host = document.getElementById("v52-chart");
    if (!host || !window.Sequential) return;
    var S = window.Sequential;
    var D = {
      a: {
        name: "(a) 约束性", b: [3.957, 2.798, 2.284, 1.978],
        a: [-1.089, 0.419, 1.313, 1.978],
        typeI: 0.025, power: 0.905, maxN: 92,
        en: [52.2, 69.6, 64.6], ignoreI: 0.0280, ignorePower: 0.925
      },
      b: {
        name: "(b) 无无效边界", b: [4.049, 2.863, 2.337, 2.024],
        a: [null, null, null, 2.024],
        typeI: 0.025, power: 0.907, maxN: 88,
        en: [87.7, 82.8, 65.6], ignoreI: 0.025, ignorePower: 0.907
      },
      c: {
        name: "(c) 非约束性", b: [4.049, 2.863, 2.337, 2.024],
        a: [-1.068, 0.451, 1.353, 2.024],
        typeI: 0.022, power: 0.909, maxN: 96,
        en: [54.0, 72.8, 67.6], ignoreI: 0.0250, ignorePower: 0.929
      }
    };
    var dEl = document.getElementById("v52-design");
    var fEl = document.getElementById("v52-follow");
    var read = document.getElementById("v52-readout");

    function draw() {
      var d = D[dEl.value];
      var ignore = fEl.value === "ignore" && dEl.value !== "b";
      var t = [0.25, 0.5, 0.75, 1];
      var pb = [], pa = [];
      for (var i = 0; i < 4; i++) {
        pb.push([t[i], d.b[i]]);
        if (d.a[i] !== null) pa.push([t[i], d.a[i]]);
      }
      var chart = new S.Chart(host, {
        height: 330,
        margin: { top: 18, right: 24, bottom: 48, left: 72 },
        xLabel: "信息分数 t_k",
        yLabel: "Z 临界值",
        xDomain: [0, 1.02],
        yDomain: [-2, 4.6],
        xTicks: 5,
        yTicks: 6,
        xFormat: function (v) { return v.toFixed(2); },
        yFormat: function (v) { return v.toFixed(1); }
      });
      chart.setScales([0, 1.02], [-2, 4.6]).axes();
      if (pa.length) {
        chart.line(pa, { color: "var(--series-2)", width: 2.6, dash: ignore ? "6 4" : null });
        chart.dots(pa, { color: "var(--series-2)", r: 3.6 });
      }
      chart.line(pb, { color: "var(--series-1)", width: 2.6 });
      chart.dots(pb, { color: "var(--series-1)", r: 3.6 });
      chart.label(0.04, 4.2, "拒绝 H0", { color: "var(--series-1)" });
      chart.label(0.04, -1.75, "接受 H0", { color: "var(--series-2)" });
      chart.label(0.55, 0.9, "继续", { color: "var(--ink-2)" });

      var ti = ignore ? d.ignoreI : d.typeI;
      var pw = ignore ? d.ignorePower : d.power;
      var note = "";
      if (dEl.value === "b") {
        note = "设计 (b) 没有下边界，I 类错误由单侧上边界保证为 0.025；代价是 $H_0$ 下期望样本量接近全样本。";
      } else if (ignore) {
        note = dEl.value === "a"
          ? "设计 (a) 的上边界是按“越过就停”校准的；忽略下边界后，I 类错误从 0.025 升到 0.028，功效也升到约 0.925。这就是 binding 不能被当作指导的原因。"
          : "设计 (c) 的上边界按 (5.10) 单独校准；忽略下边界后，I 类错误仍为 0.025，功效升到约 0.929。代价是最大样本量与期望样本量更大。";
      } else {
        note = dEl.value === "c"
          ? "严格遵循指导性下边界时，设计 (c) 的 I 类错误只有 0.022（低于 0.025），功效 0.909。这种保守性是“下边界可以灵活使用”的代价。"
          : "严格遵循下边界时，设计 (a) 的 I 类错误为 0.025，功效 0.905；它的最大样本量最小，但对下边界的约束力最敏感。";
      }
      read.innerHTML = "<p><b>" + d.name + "，" + (ignore ? "越过仍继续" : "严格遵守") + "</b>：" +
        "I 类错误 = <b>" + ti.toFixed(4) + "</b>；功效（$\\theta=5$）= <b>" + pw.toFixed(3) +
        "</b>；最大 $N$ = " + d.maxN + "/组；$E(N)$ at $0,\\delta/2,\\delta$ = " +
        d.en[0].toFixed(1) + " / " + d.en[1].toFixed(1) + " / " + d.en[2].toFixed(1) + "。</p>" +
        "<p>" + note + "</p>";
    }

    dEl.addEventListener("change", draw);
    fEl.addEventListener("change", draw);
    draw();
  }
  (window.__viz = window.__viz || []).push(init);
})();
</script>
```

> **读图提示**：先选 (a)，在“严格遵守”和“越过仍继续”之间切换，观察 I 类错误从 0.025 跳到 0.028；再选 (c) 做同样的切换，I 类错误保持 0.025。最后选 (b)，注意它的 $H_0$ 下期望样本量为什么接近 88——没有下边界，试验几乎总会走到最后。

---

## 5.5 使幂函数族检验适应不相等的信息增量

### 5.5.1 固定 Z 边界，不把观测信息代回公式

幂函数族是针对特定信息序列 $\mathcal I_k=(k/K)\mathcal I_K$ 设计的。实际试验中观测到的信息水平常常偏离计划。一个自然的想法是把观测到的 $\mathcal I_1,\ldots,\mathcal I_K$ 代入 (5.3) 求 $a_k,b_k$；原书**不推荐**这样做，理由是：

1. 当 $\mathcal I_K\ne\mathcal I_{\max}$ 时，$a_K\ne b_K$，停止规则在第 $K$ 次分析不闭合；
2. 用 $b_K$ 作为末次临界值虽能保护 I 类错误，但实际错误率会在 $0.022$–$0.028$ 之间波动（表 5.12 的示例）。

推荐做法是：把 (5.7) 定义的 $a_k,b_k$ 当作**固定的 Z 边界**，直接套在观测到的 $Z_1,\ldots,Z_K$ 上。这样 $Z_k$ 序列与一列不依赖观测 $\mathcal I_k$ 的常数比较。由于 $\theta=0$ 下 $\{Z_k\}$ 的联合分布只依赖信息比值：

- 若实际信息水平等距，I 类错误**恰为** $\alpha$；
- 若不等距，I 类错误只有轻微扰动；
- 功效主要取决于末次信息量 $\mathcal I_K$，其次取决于间距。

**表 5.12 的设定。** 目标信息为 $\mathcal I_k=(k/K)\mathcal I_{\max}$，其中 $\mathcal I_{\max}=\tilde R\mathcal I_{f,1}$；实际信息为

\[
\mathcal I_k=\pi\left(\frac{k}{K}\right)^r\mathcal I_{\max},
\qquad k=1,\ldots,K.
\]

$\pi$ 控制末次信息量（整体尺度），$r$ 控制间距。原书对 $\Delta=-0.5$ 与 $0$、$K=2,5,10$、$\pi\in\{0.9,1,1.1\}$、$r\in\{0.8,1,1.25\}$ 做了全面计算。关键结论：

- 所有格子的 I 类错误与 $0.025$ 相差不超过 $0.001$；
- 功效主要受 $\pi$ 影响：$\pi=0.9$ 偏低，$\pi=1.1$ 偏高；
- 作为对照，信息为 $0.9\mathcal I_{f,1}$ 的固定样本检验功效为 $0.871$，信息为 $1.1\mathcal I_{f,1}$ 的为 $0.923$；
- 凡 $\pi=1.0$ 的情形，功效与标称值相差不超过 $0.024$，通常更接近。

节选（$K=5$，$\alpha=0.025$，目标功效 $0.9$）：

| $\Delta$ | $r$ | $\pi$ | 实际 I 类错误 | 实际功效 |
|---:|---:|---:|---:|---:|
| −0.5 | 0.8 | 0.9 | 0.025 | 0.872 |
| −0.5 | 1.0 | 1.0 | 0.025 | 0.900 |
| −0.5 | 1.25 | 1.1 | 0.024 | 0.918 |
| 0 | 0.8 | 0.9 | 0.025 | 0.880 |
| 0 | 1.0 | 1.0 | 0.025 | 0.900 |
| 0 | 1.25 | 1.1 | 0.024 | 0.908 |

### 5.5.2 一个例子

回到 §5.4 的设计 (c)：四组、每组 24 人，上边界 $b_k=2.024(k/4)^{-1/2}$，指导性下边界 $a_k=3.410(k/4)^{1/2}-1.386(k/4)^{-1/2}$。

假设实际试验中，各次分析时每组的累计应答例数为

\[
(n_1,n_2,n_3,n_4)=(18,\ 44,\ 73,\ 95),
\]

而不是计划的 $(24,48,72,96)$。停止边界保持不变，只用观测到的 $n_k$ 通过 (5.14) 定义 $Z_k$。

复算结果：若严格遵循无效边界，实际 I 类错误为 $0.022$（原书报 $0.023$），$\mu_A-\mu_B=5.0$ 处功效为 $0.903$；$\theta=0,\delta/2,\delta$ 处的期望样本量为 $51.1,70.9,67.0$，略低于表 5.11 的数值。虽然组规模不等，末次样本量仍接近分析 4 的目标，两个错误概率都接近标称值。

> **数值说明**：本讲的 $0.022$ 是用 $401$ 点 Simpson 递推得到的精确值 $0.0223$；原书报 $0.023$。差异约 $0.0007$，可能来自边界常数的舍入或模拟误差。讲义保留原书数值并注明复算值，不把差异当作方法错误。

**什么时候该换错误消耗。** 若分析次数或分析时点本身不可预测，固定 Z 边界的 I 类错误扰动会变大。原书建议此时改用第 8 章的错误消耗函数，它能精确保持 I 类错误。Emerson & Fleming 曾建议把他们的方法用于“分析次数与计划不同”的情形，但其表 7 显示 I 类错误从 $0.029$ 到 $0.074$（目标 $0.05$），偏差相当大。这是第 5 章与第 8 章的分界：**信息序列只是“偏离等距”时，固定 Z 边界够用；信息序列的“查看时点”本身由数据驱动时，必须用错误消耗。**

---

## 5.6 成组序贯单侧 $t$ 检验

### 5.6.1 方法

考虑第 3.3 节的正态线性模型：参数向量 $\beta$，$\operatorname{Var}(\hat\beta^{(k)})=V_k\sigma^2$，$s_k^2$ 是基于 $n_k-p$ 个自由度的 $\sigma^2$ 无偏估计。检验

\[
H_0:c^T\beta\le\gamma
\quad\text{对}\quad
c^T\beta>\gamma.
\]

若 $\sigma^2$ 已知，

\[
Z_k=\frac{c^T\hat\beta^{(k)}-\gamma}{\sqrt{c^TV_kc\,\sigma^2}};
\]

若 $\sigma^2$ 未知，用

\[
T_k=\frac{c^T\hat\beta^{(k)}-\gamma}{\sqrt{c^TV_kc\,s_k^2}}.
\]

由于观测信息与 $1/\sigma^2$ 成正比，预先指定的组规模无法同时保证 I 类与 II 类错误；优先保持 I 类错误接近目标。做法与 §5.5 处理不等信息相同：取 (5.7) 的固定 Z 边界，把 $Z_k$ 换成 $T_k$，并令 $T_k$ 的临界值保持与 $Z_k$ 相同的**边际尾概率**：

\[
\begin{aligned}
&\text{第 }k=1,\ldots,K-1\text{ 组之后：}\\
&\qquad T_k\ge t_{n_k-p,\,1-\Phi(b_k)} &&\text{停止，拒绝 }H_0;\\
&\qquad T_k\le t_{n_k-p,\,1-\Phi(a_k)} &&\text{停止，接受 }H_0;\\
&\qquad \text{否则} &&\text{继续};\\
&\text{第 }K\text{ 组之后：}\\
&\qquad T_K\ge t_{n_K-p,\,1-\Phi(b_K)} &&\text{停止，拒绝 }H_0;\\
&\qquad T_K<t_{n_K-p,\,1-\Phi(a_K)} &&\text{停止，接受 }H_0.
\end{aligned}
\tag{5.17}
\]

这里 $t_{\nu,q}$ 是自由度为 $\nu$ 的 $t$ 分布的上 $q$ 尾点，即 $\Pr\{T>t_{\nu,q}\}=q$。注意 $1-\Phi(b_k)$ 是标准正态在 $b_k$ 以上的尾概率；用 $t$ 分布的同一尾概率点替代，就是“显著性水平进路”。

**为什么这样构造能守住 $\alpha$。** 两条理由：

1. 自由度较高时，$t$ 分布接近标准正态，成组序贯 $t$ 检验与 §5.5 的 Z 检验几乎一样；只要信息水平接近等距，I 类错误就接近目标。
2. 自由度较低时，有较强的经验证据表明：让每个边界点的边际尾概率与 Z 检验匹配，能在相当高的精度上保持整体 I 类错误。

**功效近似。** 与第 4.6 节双侧情形类似，成组序贯 $t$ 检验在给定备择与 $\sigma^2$ 下的功效，近似等于一个固定样本 $t$ 检验的功效，但后者的信息是最大信息的 $1/\tilde R$ 倍，即

\[
\operatorname{Var}(c^T\hat\beta)=\tilde R(K,\alpha,\beta,\Delta)c^TV_Kc\,\sigma^2.
\]

当 $c^T\beta-\gamma=\delta$ 时，

\[
\Pr\left\{
T(n_K-p;\ \xi)\ge t_{n_K-p,1-\alpha}
\right\},
\qquad
\xi=\frac{\delta}{\sqrt{\tilde R\,c^TV_Kc\,\sigma^2}},
\tag{5.18}
\]

其中 $T(\nu;\xi)$ 是自由度为 $\nu$、非中心参数为 $\xi$ 的非中心 $t$ 变量。当 $n_K-p$ 较大时，可用更粗糙的正态近似

\[
\Phi\left(
\frac{\delta}{\sqrt{\tilde R\,c^TV_Kc\,\sigma^2}}
-\Phi^{-1}(1-\alpha)
\right).
\tag{5.19}
\]

**表 5.13 的结论。** 原书用 100 万次模拟估计 I 类错误与功效；标准误分别为 $0.0002$ 与 $0.0004$。$\Delta=-0.5$ 与 $\Delta=0$ 的检验，实际 I 类错误在 $0.026$–$0.029$ 之间，随自由度增大而接近 $0.025$；式 (5.18) 对功效的估计很好，自由度越高越好。$\Delta=0$ 的偏差略大于 $\Delta=-0.5$，因为前者有更多提前停止的机会。

节选（$\alpha=0.025$，$\Delta=-0.5$）：

| $K$ | $\nu_K$ | 实际 I 类错误 | 实际功效 | 已知 $\sigma^2$ 的功效 |
|---:|---:|---:|---:|---:|
| 3 | 7 | 0.028 | 0.819 | 0.905 |
| 3 | 13 | 0.026 | 0.811 | 0.858 |
| 5 | 13 | 0.028 | 0.817 | 0.858 |
| 5 | 23 | 0.026 | 0.809 | 0.833 |
| 8 | 22 | 0.027 | 0.813 | 0.834 |
| 8 | 38 | 0.027 | 0.807 | 0.820 |

（“实际功效”是在式 (5.18) 给出 $0.8$ 的那个备择假设下模拟得到的。）

这个 $t$ 检验的定义不依赖等距信息。原书还模拟了信息序列

\[
\mathcal I_k=(k/K)^r\mathcal I_{\max},
\qquad k=1,\ldots,K,
\tag{5.20}
\]

取 $r=0.8$ 与 $1.25$，与 $r=1$（等距、$\mathcal I_K=\mathcal I_{\max}$）的同一检验相比，I 类错误与功效只有微小差异。结论与 §5.5 方差已知的情形一致：**方差未知与信息增量不等这两个困难可以同时存在，不需要额外的修正**。

### 5.6.2 示例：平衡的两治疗组比较

回到 §5.4 的例子，但把 $\sigma$ 当作未知。设每组每组 $m$ 人，第 $k$ 次分析时每组的累计人数为 $mk$。检验统计量为

\[
T_k=\frac{\sum_{i=1}^{mk}X_{Ai}-\sum_{i=1}^{mk}X_{Bi}}
{\sqrt{2mk\,s_k^2}},
\qquad
s_k^2=\frac{1}{2mk-2}
\left\{
\sum_{i=1}^{mk}(X_{Ai}-\bar X_A^{(k)})^2
+\sum_{i=1}^{mk}(X_{Bi}-\bar X_B^{(k)})^2
\right\}.
\]

设计仍取 $\Delta=0$、$K=4$、$\alpha=0.025$、约束性无效边界、$\tilde C_1=1.978$、$\tilde C_2=1.385$、$\tilde R=1.077$。Z 边界为

\[
(b_1,\ldots,b_4)=(3.956,\ 2.797,\ 2.284,\ 1.978),
\]

\[
(a_1,\ldots,a_4)=(-1.088,\ 0.419,\ 1.313,\ 1.978).
\]

若 $m=23$，各次分析的自由度为 $44,90,136,182$。把 Z 边界转成 $t$ 边界：

\[
(4.364,\ 2.867,\ 2.310,\ 1.991),
\qquad
(-1.102,\ 0.421,\ 1.320,\ 1.991).
\]

第一次分析只有 44 个自由度，$T_1$ 的上界明显高于 $b_1=3.956$；其后各次只比 Z 边界略宽。

**功效。** 在 $\sigma=10$、$m=23$ 时，式 (5.18) 给出

\[
\Pr\{T(182;\ 3.268)\ge t_{182,0.975}\}=0.902.
\]

模拟显示实际 I 类错误 $0.0252$、$\mu_A-\mu_B=5.0$ 处功效 $0.9022$（标准误 $0.00005$ 与 $0.0001$）。本讲用 20 万次模拟复算得 I 类错误 $0.0249$、功效 $0.9037$；差异在模拟误差范围内。

**$\sigma$ 不确定时怎么办。** 若研究者怀疑 $\sigma=10$ 不准，可以取更大的 $m$ 以保住功效。例如认为 $\sigma$ 可能高达 $12$，取 $m=33$：式 (5.18) 给出

\[
\Pr\{T(262;\ 3.262)\ge t_{262,0.975}\}=0.901.
\]

模拟显示 I 类错误 $0.0251$，$\sigma=10$ 时功效 $0.9018$。这就是原书反复强调的：**未知方差下，样本量应按 $\sigma^2$ 的合理上界来选；功效是 $\sigma^2$ 的函数，不是一个数。**

---

## 5.7 Whitehead 三角检验

### 5.7.1 定义

Whitehead 检验是把 Lorden (1976) 的“2-SPRT”从完全序贯改造到成组序贯。用得分统计量 $S_1,\ldots,S_K$ 说明更自然：$S_k=Z_k\sqrt{\mathcal I_k}$，$S_k\sim N(\theta\mathcal I_k,\mathcal I_k)$，增量独立。这就是带漂移 $\theta$ 的布朗运动在信息时点 $\mathcal I_1,\ldots,\mathcal I_K$ 上的观测。

连续监测时，2-SPRT 的上下边界为

\[
d(\mathcal I)=\frac{2}{\delta}\log\frac{1}{2\alpha}+\frac{\delta}{4}\mathcal I,
\qquad
c(\mathcal I)=-\frac{2}{\delta}\log\frac{1}{2\alpha}+\frac{3\delta}{4}\mathcal I,
\]

信息范围

\[
0<\mathcal I\le \frac{8}{\delta^2}\log\frac{1}{2\alpha}.
\]

首次满足 $S(\mathcal I)\ge d(\mathcal I)$ 或 $S(\mathcal I)\le c(\mathcal I)$ 时终止；由于过程连续，终止时必取等号。Lorden (1976) 用似然比论证证明：连续监测下 I 类错误恰为 $\alpha$，$\theta=\delta$ 处功效恰为 $1-\alpha$。

**离散修正。** Whitehead & Stratton (1983) 利用 Siegmund (1979) 关于离散监测布朗运动对直线边界期望超出量的结果，从连续边界减去期望超出量，得到离散边界。若信息等距且 $\mathcal I_K=\mathcal I_{\max}$，则

\[
d_k=\frac{2}{\delta}\log\frac{1}{2\alpha}
-0.583\sqrt{\frac{\mathcal I_{\max}}{K}}
+\frac{\delta}{4}\frac{k}{K}\mathcal I_{\max},
\tag{5.21}
\]

\[
c_k=-\frac{2}{\delta}\log\frac{1}{2\alpha}
+0.583\sqrt{\frac{\mathcal I_{\max}}{K}}
+\frac{3\delta}{4}\frac{k}{K}\mathcal I_{\max}.
\tag{5.22}
\]

为使 $d_K=c_K$，解二次方程得

\[
\mathcal I_{\max}
=
\left[
\sqrt{\frac{4\times0.583^2}{K}
+8\log\frac{1}{2\alpha}}
-\frac{2\times0.583}{\sqrt K}
\right]^2\frac{1}{\delta^2}.
\tag{5.23}
\]

**$\alpha\ne\beta$ 的调整。** 上面的 2-SPRT 要求 $\alpha=\beta$。当目标为 $\alpha$ 与 $1-\beta$ 时，Whitehead & Stratton 先找一个固定样本检验：它在 $\theta=\xi\delta$ 处的功效为 $1-\alpha$，其中

\[
\xi=\frac{2\Phi^{-1}(1-\alpha)}
{\Phi^{-1}(1-\alpha)+\Phi^{-1}(1-\beta)}.
\]

然后把 (5.21)–(5.23) 中的 $\delta$ 换成 $\tilde\delta=\xi\delta$。由于成组序贯与固定样本的功效曲线很接近，这样得到的检验在 $\theta=\delta$ 处的功效也接近 $1-\beta$。

**一个例子。** $K=4$、$\alpha=0.025$、$1-\beta=0.9$、$\delta=0.2$。先算

\[
\xi=\frac{2\times1.960}{1.960+1.282}=1.209,
\qquad
\tilde\delta=0.2419.
\]

连续 2-SPRT 的最大信息为

\[
\frac{-8\log(2\alpha)}{\tilde\delta^2}=409.70.
\]

用 $\tilde\delta=0.2419$ 代入 (5.23)，Whitehead–Stratton 四阶段检验的 $\mathcal I_{\max}=323.06$。边界（S 尺度）为

\[
(d_1,\ldots,d_4)=(24.42,\ 29.30,\ 34.18,\ 39.07),
\]

\[
(c_1,\ldots,c_4)=(-4.88,\ 9.77,\ 24.42,\ 39.07).
\]

作为比较，幂函数族 $\Delta=0$ 的三角检验 $\mathcal I_{\max}=282.74$（原书用 $282.84$），其 S 上界恒为 $33.26$，下界从 $-9.15$ 升到 $33.26$。

### 交互演示：图 5.3　三种三角检验的并排比较

```html
<div class="viz" data-viz>
  <div class="viz-head">
    <p class="viz-title">图 5.3　连续 2-SPRT、Whitehead–Stratton 与幂函数族 $\Delta=0$</p>
    <p class="viz-sub">$K=4$、$\alpha=0.025$、$\delta=0.2$、目标功效 0.9。横轴为信息 $\mathcal I$，纵轴为得分 $S$。数据按原书 §5.7.1 的常数重画；幂函数族用表 5.2 的常数。</p>
  </div>
  <div class="viz-body">
    <div class="viz-controls">
      <div class="ctl">
        <label for="v53-show">显示</label>
        <select id="v53-show">
          <option value="all" selected>三种都显示</option>
          <option value="sprt">连续 2-SPRT</option>
          <option value="wh">Whitehead–Stratton</option>
          <option value="pf">幂函数族 Δ=0</option>
        </select>
      </div>
    </div>
    <div id="v53-chart"></div>
    <div class="viz-readout" id="v53-readout"></div>
    <div class="viz-legend">
      <span class="item"><span class="swatch" style="background:var(--series-1)"></span>2-SPRT（连续）</span>
      <span class="item"><span class="swatch" style="background:var(--series-2)"></span>Whitehead–Stratton（4 阶段）</span>
      <span class="item"><span class="swatch" style="background:var(--series-3)"></span>幂函数族 Δ=0</span>
    </div>
  </div>
</div>
<script>
(function () {
  function init() {
    var host = document.getElementById("v53-chart");
    if (!host || !window.Sequential) return;
    var S = window.Sequential;
    var sel = document.getElementById("v53-show");
    var read = document.getElementById("v53-readout");

    var xi = 1.2093, dlt = 0.2419;
    var a0 = 2 / dlt * Math.log(1 / (2 * 0.025));
    var Imax = 323.055;
    var Iwh = [80.76, 161.53, 242.29, 323.06];
    var dwh = [24.42, 29.30, 34.18, 39.07];
    var cwh = [-4.88, 9.77, 24.42, 39.07];
    var Ipf = [70.69, 141.37, 212.06, 282.74];
    var dpf = [33.26, 33.26, 33.26, 33.26];
    var cpf = [-9.15, 4.99, 19.12, 33.26];

    function draw() {
      var show = sel.value;
      var chart = new S.Chart(host, {
        height: 360,
        margin: { top: 18, right: 24, bottom: 50, left: 72 },
        xLabel: "信息 I",
        yLabel: "得分 S",
        xDomain: [0, 420],
        yDomain: [-35, 60],
        xTicks: 6,
        yTicks: 6,
        xFormat: function (v) { return String(Math.round(v)); },
        yFormat: function (v) { return String(Math.round(v)); }
      });
      chart.setScales([0, 420], [-35, 60]).axes();

      if (show === "all" || show === "sprt") {
        var up = [], lo = [];
        for (var i = 0; i <= 80; i++) {
          var I = 409.70 * i / 80;
          up.push([I, a0 + dlt / 4 * I]);
          lo.push([I, -a0 + 3 * dlt / 4 * I]);
        }
        chart.line(up, { color: "var(--series-1)", width: 1.8, dash: "7 4" });
        chart.line(lo, { color: "var(--series-1)", width: 1.8, dash: "7 4" });
      }
      if (show === "all" || show === "wh") {
        var wu = [], wl = [];
        for (var j = 0; j < 4; j++) {
          wu.push([Iwh[j], dwh[j]]);
          wl.push([Iwh[j], cwh[j]]);
        }
        chart.line(wu, { color: "var(--series-2)", width: 2.6 });
        chart.line(wl, { color: "var(--series-2)", width: 2.6 });
        chart.dots(wu, { color: "var(--series-2)", r: 4 });
        chart.dots(wl, { color: "var(--series-2)", r: 4 });
      }
      if (show === "all" || show === "pf") {
        var pu = [], pl = [];
        for (var k = 0; k < 4; k++) {
          pu.push([Ipf[k], dpf[k]]);
          pl.push([Ipf[k], cpf[k]]);
        }
        chart.line(pu, { color: "var(--series-3)", width: 2.2 });
        chart.line(pl, { color: "var(--series-3)", width: 2.2 });
        chart.dots(pu, { color: "var(--series-3)", r: 3.6 });
        chart.dots(pl, { color: "var(--series-3)", r: 3.6 });
      }
      chart.label(300, 50, "拒绝 H0", { color: "var(--series-1)" });
      chart.label(300, -25, "接受 H0", { color: "var(--series-2)" });

      read.innerHTML = "<p>连续 2-SPRT：$\\mathcal I_{\\max}=409.70$；Whitehead–Stratton 四阶段：$\\mathcal I_{\\max}=323.06$；" +
        "幂函数族 $\\Delta=0$：$\\mathcal I_{\\max}=282.74$（原书 282.84）。" +
        "三者都在 $\\delta=0.2$ 处目标功效 0.9，但最大信息量与边界形状不同。</p>" +
        "<p>Whitehead 的边界在早期更宽、下降更慢，末次信息量更高；幂函数族的三角形更窄、更早收口，最大信息量更低。" +
        "Whitehead 的优势是边界只需初等计算，且对不等信息序列相当稳健；代价是最大样本量相对其期望样本量偏高。</p>";
    }
    sel.addEventListener("change", draw);
    draw();
  }
  (window.__viz = window.__viz || []).push(init);
})();
</script>
```

> **读图提示**：先看虚线（连续 2-SPRT）——它在 $\mathcal I=409.7$ 处仍未闭合，说明连续监测的“最大信息”是一个截断点，不是两条边界相交点。再看实线（Whitehead–Stratton）——四个点连成的折线在 $\mathcal I=323.06$ 处闭合。最后看点线（幂函数族）——它的上边界在 S 尺度上是水平的，下边界斜向上，闭合得更早。

### 5.7.2 等距信息下的性质

表 5.14 给出 Whitehead 检验在信息等距、边界于末次分析闭合时的性质。前两列是实际 I 类错误与功效，由于离散修正的近似，它们与标称值略有差异；但所有格子都很接近目标。$K$ 很小时结果也出乎意料地好，尽管 Siegmund 的超出量结果本来没有理由在小 $K$ 下很准。$K=1$ 是极端情形：经过一个较大的初始组后，两条边界已经相交，检验立即终止；此时信息量不完全等于固定样本所需，错误概率也不完全等于目标。

第三列 $R_{\mathrm{Wh}}(K,\alpha,\beta)$ 是最大信息量与固定样本信息量之比（它依赖 $K$ 与 $\alpha$，不依赖 $\beta$）。后三列是 $\theta=0,\delta/2,\delta$ 处终止时的期望样本量。

节选（$\alpha=0.025$，目标功效 $0.9$）：

| $K$ | 实际 I 类错误 | 实际功效 | $R_{\mathrm{Wh}}$ | $E_0(N)/N_f$ | $E_{\delta/2}(N)/N_f$ | $E_\delta(N)/N_f$ |
|---:|---:|---:|---:|---:|---:|---:|
| 2 | 0.027 | 0.899 | 1.115 | 67.9% | 84.9% | 76.1% |
| 4 | 0.025 | 0.902 | 1.230 | 59.7% | 79.8% | 69.5% |
| 10 | 0.025 | 0.902 | 1.342 | 54.5% | 75.5% | 64.6% |
| 20 | 0.025 | 0.902 | 1.402 | 52.6% | 73.8% | 62.7% |

（目标功效 $0.8$ 与 $0.95$ 的格子同样接近标称值；$K=4$ 时 $R_{\mathrm{Wh}}=1.230$，三种功效下相同。）

**与幂函数族的比较。** 原书指出：Whitehead 检验的最大样本量相对其期望样本量偏高。与表 5.1–5.3 的幂函数族相比，对应的幂函数族检验要么最大样本量相近而期望样本量更低，要么期望样本量相近而最大样本量更低。Whitehead 的优势不在效率，而在**边界计算的简单性**与**对信息序列的稳健性**。

### 5.7.3 不等信息增量

Whitehead (1997, Sec. 4.13) 进一步利用 Siegmund 的期望超出量结果，把三角检验推广到一般信息序列。第 $k$ 次分析时，把连续边界向内移动 $0.583\sqrt{\mathcal I_k-\mathcal I_{k-1}}$。于是：

\[
S_k\ge d_k
=
\frac{2}{\delta}\log\frac{1}{2\alpha}
-0.583\sqrt{\mathcal I_k-\mathcal I_{k-1}}
+\frac{\delta}{4}\mathcal I_k,
\]

\[
S_k\le c_k
=
-\frac{2}{\delta}\log\frac{1}{2\alpha}
+0.583\sqrt{\mathcal I_k-\mathcal I_{k-1}}
+\frac{3\delta}{4}\mathcal I_k.
\]

第一次分析取 $\mathcal I_0=0$。若 $S_k$ 一直落在继续区，最终会到达某个阶段使 $c_K\ge d_K$，检验必须终止。**末次分析的判定规则**需要明确：原书建议保留“$S_K\ge d_K$ 拒绝 $H_0$，否则接受 $H_0$”，以在保护 I 类错误的同时尽量保留功效。由于这样得到的边界图形象一棵圣诞树，Whitehead 称之为“圣诞树调整”（Christmas tree adjustment）。

表 5.15 给出 Whitehead 三角检验在

\[
\mathcal I_k=\pi\left(\frac{k}{K}\right)^r\mathcal I_{\max},
\qquad k=1,\ldots,K
\]

下的实际 I 类错误与功效，其中 $\mathcal I_{\max}$ 由 (5.23) 给出。若 $\pi=r=1$，边界恰在分析 $K$ 闭合，检验必然在该点终止。对某些 $(\pi,r)$，$c_K<d_K$，此时用“$S_K\ge d_K$ 拒绝，否则接受”强制在 $K$ 终止；对另一些 $(\pi,r)$，$c_{K-1}>d_{K-1}$，检验在 $K-1$ 就终止，规则同样是“$S_{K-1}\ge d_{K-1}$ 拒绝”。

节选（$K=5$，$\alpha=0.025$，目标功效 $0.9$）：

| $r$ | $\pi$ | 实际 I 类错误 | 实际功效 |
|---:|---:|---:|---:|
| 0.8 | 0.9 | 0.025 | 0.887 |
| 0.8 | 1.0 | 0.026 | 0.900 |
| 0.8 | 1.1 | 0.026 | 0.902 |
| 1.0 | 0.9 | 0.024 | 0.889 |
| 1.0 | 1.0 | 0.025 | 0.902 |
| 1.0 | 1.1 | 0.026 | 0.904 |
| 1.25 | 0.9 | 0.024 | 0.891 |
| 1.25 | 1.0 | 0.025 | 0.904 |
| 1.25 | 1.1 | 0.025 | 0.907 |

所有情形的 I 类错误与功效都接近标称值；$\pi=0.9$ 时功效的下降没有想象中大，可能是因为继续到末次分析的概率本来就不高，末次样本量截断的影响有限。

**优点与代价。** Whitehead 三角检验只需初等计算就能确定边界，却在相当一般的信息序列下准确满足错误概率要求。相比之下，错误消耗进路需要逐点数值计算边界。代价是：给定其较高的最大样本量，Whitehead 检验没有达到最优的期望样本量；边界闭合的样本量取决于观测到的组规模模式，即使等规模组的最大样本量也已经偏高。设计时若最大样本量是硬约束，幂函数族或错误消耗通常更合适。

---

## 案例：无效边界被越过之后（教学构造）

> 本案例的情景、组规模与监查决定均为**教学构造，非原书数据**；边界与概率由本讲 R 脚本精确复算。

### 背景

某两治疗组、平行、正态应答试验，$\sigma=10$ 已知，$\delta=5$，$\alpha=0.025$，目标功效 $0.9$，$K=4$，$\Delta=0$。方案采用 §5.4 的设计 (c)：每组 24 人一组，上边界

\[
b=(4.049,\ 2.863,\ 2.337,\ 2.024),
\]

指导性下边界

\[
a=(-1.068,\ 0.451,\ 1.353,\ 2.024).
\]

第二次期中分析时，每组已观察 48 人，$Z_2=0.30$。由于 $0.30<0.451$，无效边界被越过。监查委员会看到某个次要终点的信号，认为主要终点仍可能有希望，决定建议试验继续。

### 问题与解答

<div class="exercise">
<div class="ex-num">案例问题 1　如果方案用的是设计 (a)（约束性下边界），继续会怎样？</div>
<p>设计 (a) 的上边界是 $(3.957,2.798,2.284,1.978)$，下边界是 $(-1.089,0.419,1.313,1.978)$。若完全忽略下边界、只保留上边界，I 类错误从 $0.0250$ 升到 $0.0280$；$\theta=5$ 处功效从 $0.905$ 升到约 $0.925$。原因是设计 (a) 把“越过就停”计入了上边界的校准；继续使一些本会被截断的路径重新获得拒绝机会。</p>
<details><summary>展开答案</summary>
<div><p>精确复算：$0.02804$。相对膨胀 $12.2\%$。这不是可以忽略的舍入；在监管审查中，$0.028$ 的 I 类错误不能被称为“控制在 $0.025$”。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">案例问题 2　设计 (c) 继续会怎样？</div>
<p>设计 (c) 的上边界按 (5.10) 单独校准，不依赖下边界。忽略下边界后，I 类错误仍为 $0.0250$；$\theta=5$ 处功效从 $0.909$ 升到约 $0.929$。代价是最大样本量 $96$/组、$H_0$ 下期望样本量 $54.0$/组，均高于设计 (a)。</p>
<details><summary>展开答案</summary>
<div><p>精确复算：$0.02502$。上边界 $b_k=2.024(k/4)^{-1/2}$ 的选择只用了 $\alpha$ 与 $K$，没有用下边界；因此任何下边界的使用都只会减少 I 类错误。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">案例问题 3　“非约束性”是否意味着可以随意多看几次？</div>
<p>不是。非约束性只解除下边界的约束力；上边界、分析次数 $K$、信息时点仍然是设计的一部分。若在实际数据上增加未计划的分析次数，或用数据驱动的时点，I 类错误仍会膨胀；此时应改用错误消耗（第 8 章）。</p>
<details><summary>展开答案</summary>
<div><p>非约束性保护的是“越过无效边界后继续”这一种偏离，不是“任意改变查看时点”。原书在 §5.5 末尾特别指出：分析次数与计划不同时，固定 Z 边界的 I 类错误会出现较大偏差；错误消耗才能精确保持。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">案例问题 4　继续后最终拒绝，结果还能解释吗？</div>
<p>若设计 (c) 最终 $Z_4\ge2.024$，I 类错误被控制在 $0.025$，显著性解释成立。但点估计与置信区间仍需考虑序贯设计带来的偏倚与“停在哪个阶段”的选择效应；这是第 9、10 章的主题。不能直接把最终 $\hat\theta$ 当作无偏估计。</p>
<details><summary>展开答案</summary>
<div><p>原书在第 9 章讨论 MLE 偏倚、最小方差无偏估计与 P 值排序；第 10 章讨论重复置信区间。本案例只回答“I 类错误是否守住”，不回答“效应量估计是否无偏”。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">案例问题 5　方案应该怎么写？</div>
<p>应明确三件事：(1) 无效边界是非约束性的，监查委员会可基于全部信息决定是否继续；(2) 上边界按无下边界的情形校准，I 类错误在“任意使用下边界”下不超过 $0.025$；(3) 若严格遵循下边界，$\theta=5$ 处功效为 $0.9$，期望样本量为 $54.0/72.8/67.6$（每组）。</p>
<details><summary>展开答案</summary>
<div><p>这三句话分别对应 (5.10)、(5.12) 与表 5.11 的设计 (c)。缺了第 (2) 句，统计学家无法判断上边界是否按 binding 校准；缺了第 (3) 句，监查委员会不知道遵循下边界的代价与收益。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">案例问题 6　若实际入组为 $n=(18,44,73,95)$，结果如何？</div>
<p>边界不变，用实际 $n_k$ 计算 $Z_k$。严格遵循下边界时，I 类错误 $0.022$（原书 $0.023$），$\theta=5$ 处功效 $0.903$，期望样本量 $51.1/70.9/67.0$（每组）。</p>
<details><summary>展开答案</summary>
<div><p>这正是 §5.5.2 的例子。虽然组规模不等，末次样本量接近目标，两个错误概率都接近标称值；这说明固定 Z 边界对“信息增量不等”相当稳健。但若分析次数本身改变，就不能再用这套边界。</p></div>
</details>
</div>

---

## 练习

<div class="exercise">
<div class="ex-num">练习 5.1　固定样本信息量</div>
<p>单侧检验，$\alpha=0.025$，目标功效 $0.9$，$\delta=0.5$，$\sigma=1$，两样本等组。求固定样本信息量与每组样本量。</p>
<details><summary>展开答案</summary>
<div><p>$z_{0.975}=1.960$，$z_{0.9}=1.282$，$\mathcal I_{f,1}=(1.960+1.282)^2/0.5^2=42.03$。两样本等组时每组信息为 $n/(2\sigma^2)=n/2$，所以 $n=84.06$，取整为每组 85。与 §5.4 的 $\delta=5,\sigma=10$ 例子同构（尺度变换）。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 5.2　$K=2$ 的边界</div>
<p>取 $K=2$、$\Delta=0$、$\alpha=0.025$、$1-\beta=0.9$。查表 5.2 得 $\tilde C_1=1.957$、$\tilde C_2=1.338$、$\tilde R=1.033$。写出 $b_1,b_2,a_1,a_2$。</p>
<details><summary>展开答案</summary>
<div><p>$b_1=1.957(1/2)^{-1/2}=2.768$，$b_2=1.957$；$a_1=(1.957+1.338)\sqrt{0.5}-1.338(0.5)^{-1/2}=2.330-1.892=0.438$，$a_2=1.957$。注意 $a_1>0$：在第一次分析，只有 $Z_1$ 大于 0.438 才继续；这看起来“很容易继续”，但下边界同时要求 $Z_1$ 不低于 0.438，实际上是把“明显阴性”提前排除。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 5.3　为什么常数不依赖 $\delta$</div>
<p>用 (5.4) 与 (5.7) 证明 $\tilde C_1,\tilde C_2$ 与 $\delta$ 无关。</p>
<details><summary>展开答案</summary>
<div><p>由 (5.4)，$\delta\sqrt{\mathcal I_k}=(\tilde C_1+\tilde C_2)\sqrt{k/K}$。代入 (5.3) 的下边界，$\delta\sqrt{\mathcal I_k}$ 被替换为只含 $\tilde C_1+\tilde C_2$ 与 $k/K$ 的项，$\delta$ 消去。上边界本来就不含 $\delta$。因此 (5.5)–(5.6) 只涉及 $\tilde C_1,\tilde C_2,K,\alpha,\beta,\Delta$。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 5.4　binding 与 non-binding 的 I 类错误</div>
<p>设计 (a) 的 I 类错误为 $0.025$，设计 (c) 为 $0.022$。若两者都忽略下边界，分别变成多少？解释差异。</p>
<details><summary>展开答案</summary>
<div><p>(a) 变成约 $0.0280$；(c) 变成约 $0.0250$。因为 (a) 的上边界按 binding 校准，依赖下边界截断部分路径；(c) 的上边界按 (5.10) 单独校准，不依赖下边界。忽略下边界后，(c) 回到标称 $\alpha$，(a) 超过 $\alpha$。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 5.5　读表 5.2</div>
<p>某团队希望最大样本量尽量接近固定样本，同时保留提前停止的机会。$K=4$、$\alpha=0.025$、功效 $0.9$ 时，$\Delta=-0.5,0,0.25$ 三个选择各有什么代价？</p>
<details><summary>展开答案</summary>
<div><p>$\Delta=-0.5$：$\tilde R=1.017$，最大样本量几乎不增，但 $E_0(N)/N_f=70.2\%$、$E_\delta/N_f=84.1\%$，提前停止的收益较小。$\Delta=0$：$\tilde R=1.077$，$E_0=61.1\%$、$E_\delta=75.9\%$，平衡较好。$\Delta=0.25$：$\tilde R=1.189$，最大样本量增加 19%，$E_0=55.9\%$、$E_\delta=71.0\%$，期望样本量更低但最大样本量代价明显。若最大样本量是硬约束，选负 $\Delta$；若更看重平均长度，选 $0$ 或 $0.25$。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 5.6　不等信息增量</div>
<p>设计 (c) 的计划 $n=(24,48,72,96)$，实际 $n=(20,50,70,96)$。应该把观测到的 $\mathcal I_k$ 代回 (5.3) 重算边界吗？为什么？</p>
<details><summary>展开答案</summary>
<div><p>不应该。应保持 (5.7) 的固定 Z 边界 $b_k=2.024(k/4)^{-1/2}$、$a_k=3.410(k/4)^{1/2}-1.386(k/4)^{-1/2}$，只用实际 $n_k$ 计算 $Z_k$。把观测 $\mathcal I_k$ 代回 (5.3) 会使 $a_4\ne b_4$；用 $b_4$ 作末次临界值虽能保护 I 类错误，但实际错误率会在 $0.022$–$0.028$ 间波动。固定边界在信息等距时精确守 $\alpha$，不等距时只有轻微扰动。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 5.7　$t$ 边界</div>
<p>$K=4$、$m=20$、$\Delta=0$、约束性设计。Z 上界为 $(3.956,2.797,2.284,1.978)$。求第一次分析的 $t$ 上界（自由度 $2m-2=38$）。</p>
<details><summary>展开答案</summary>
<div><p>$t_{38,1-\Phi(3.956)}$。$\Phi(3.956)\approx0.999962$，$1-\Phi\approx3.8\times10^{-5}$；$t_{38,0.999962}\approx4.43$。比 $3.956$ 高不少，因为自由度只有 38。随后的分析自由度增大，$t$ 边界逐渐接近 Z 边界。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 5.8　Whitehead 的 $\xi$ 调整</div>
<p>$K=5$、$\alpha=0.025$、$1-\beta=0.9$、$\delta=0.2$。求 $\xi$、$\tilde\delta$ 与 $\mathcal I_{\max}$。</p>
<details><summary>展开答案</summary>
<div><p>$\xi=2(1.960)/(1.960+1.282)=1.209$，$\tilde\delta=0.2419$。由 (5.23)，$\mathcal I_{\max}=[\sqrt{4(0.583)^2/5+8\log(20)}-2(0.583)/\sqrt5]^2/0.2419^2$。数值为 $[\sqrt{0.272+23.97}-0.521]^2/0.0585=[4.923-0.521]^2/0.0585\approx331.2$。与 $K=4$ 的 $323.1$ 相比，$K=5$ 的 $\mathcal I_{\max}$ 略高。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 5.9　圣诞树调整</div>
<p>为什么末次分析要规定“$S_K\ge d_K$ 拒绝，否则接受”，而不是继续等待边界闭合？</p>
<details><summary>展开答案</summary>
<div><p>当 $c_K\ge d_K$ 时，继续区为空，检验必须终止；规定 $S_K\ge d_K$ 拒绝、否则接受，是在保护 I 类错误的前提下尽量保留功效。若继续等待边界闭合，可能超过预算允许的最大样本量，且末次判定规则会变得不明确。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 5.10　方案评审</div>
<p>某方案写：“采用 binding 无效边界；若 DSMB 认为继续符合受试者利益，可越过无效边界继续。”这句话的问题是什么？给出两种修改方案。</p>
<details><summary>展开答案</summary>
<div><p>“binding”与“可越过继续”自相矛盾。若实际允许继续，上边界必须按非约束性构造，否则 I 类错误超过 $\alpha$。修改方案一：改成 non-binding，上边界按 (5.10) 重算（设计 (c)）。修改方案二：保留 binding，删除“可越过继续”，并在方案中明确 DSMB 必须遵守下边界。</p></div>
</details>
</div>

---

## 英汉术语

| 中文 | English | 说明 |
|---|---|---|
| 单侧检验 | one-sided test | 备择假设有方向；本章 $H_0:\theta\le0$ 对 $\theta>0$ |
| 有效性边界 | efficacy boundary | 上边界 $b_k$；越过则拒绝 $H_0$ |
| 无效边界 | futility boundary | 下边界 $a_k$；越过则倾向于接受 $H_0$ |
| 约束性 | binding | 假定越过下边界就停止 |
| 非约束性 | non-binding | 下边界仅作指导；上边界单独校准 |
| 幂函数族 | power family | 边界含 $(k/K)^{\Delta-1/2}$ 的单侧检验族 |
| 形状参数 | shape parameter | $\Delta$；控制边界张开程度 |
| 膨胀因子 | inflation factor | $\tilde R=\mathcal I_K/\mathcal I_{f,1}$ |
| 重复显著性检验 | repeated significance test | 把边界解释为每次分析的名义显著性水平 |
| 得分统计量 | score statistic | $S_k=Z_k\sqrt{\mathcal I_k}$ |
| 信息水平 | information level | $\mathcal I_k$；$\operatorname{Var}(\hat\theta^{(k)})^{-1}$ |
| 典范联合分布 | canonical joint distribution | (3.1)；多元正态、均值 $\theta\sqrt{\mathcal I_k}$、相关 $\sqrt{\mathcal I_{k_1}/\mathcal I_{k_2}}$ |
| 布朗运动 | Brownian motion | $S(\mathcal I)$ 的连续时间极限 |
| 2-SPRT | 2-SPRT | Lorden 的连续监测三角检验 |
| 三角检验 | triangular test | 继续区为三角形的检验；Whitehead 为其离散版本 |
| 期望超出量 | expected overshoot | 离散监测越过直线边界的平均超出量 |
| 圣诞树调整 | Christmas tree adjustment | 末次边界闭合时的判定规则 |
| 随机截断 | stochastic curtailment | 依据当前数据预测最终拒绝概率，决定是否提前停止 |
| 错误消耗 | error spending | 第 8 章；按信息分数分配 $\alpha$ |
| 固定样本信息量 | fixed sample information | $\mathcal I_{f,1}$；(5.1) |
| 非中心 $t$ 分布 | noncentral $t$ distribution | 式 (5.18) 的功效计算 |
| 显著性水平进路 | significance level approach | 用边际尾概率匹配构造 $t$ 边界 |
| 分析次数 | number of analyses | $K$ |
| 信息分数 | information fraction | $t_k=\mathcal I_k/\mathcal I_K$ |
| 最大样本量 | maximum sample size | 由 $\tilde R$ 与固定样本量决定 |
| 期望样本量 | expected sample size | $E_\theta(N)$；随 $\theta$ 变化 |

## 易错点

- **把单侧 $\alpha=0.025$ 当成“双侧 $0.05$ 的一半”而不改变方向性。** 数值上临界值相同，但单侧把所有错误放在上尾；若真实效应可能为负，单侧检验会漏掉“显著变差”。
- **方案写 binding，执行时却允许继续。** 这是本章最贵的错误：I 类错误从 $0.025$ 升到 $0.028$ 左右，且监管很可能不承认结果。
- **以为 non-binding 没有代价。** 代价是更大的最大样本量与期望样本量（设计 (c) 比 (a) 高约 $2\%$–$4\%$），以及严格遵循时 I 类错误偏低（$0.022$）。
- **把观测到的 $\mathcal I_k$ 代回 (5.3) 重算边界。** 这会导致 $a_K\ne b_K$，末次判定不闭合；应使用固定的 Z 边界 (5.7)。
- **混淆 $\pi$ 与 $r$。** $\pi$ 控制末次信息量（整体尺度），主要影响功效；$r$ 控制间距，主要轻微影响 I 类错误。
- **以为 $t$ 边界就是把 Z 边界四舍五入。** 自由度低时 $t$ 边界明显更宽；第一次分析尤其明显。
- **在未知方差下按单一 $\sigma$ 选样本量。** 功效是 $\sigma^2$ 的函数；应按合理上界评估，必要时取更大的组规模。
- **Whitehead 检验在 $\alpha\ne\beta$ 时直接用 $\delta$。** 必须先用 $\xi$ 把 $\delta$ 调整为 $\tilde\delta=\xi\delta$。
- **忘记 $0.583$ 的超出量修正。** 直接把连续边界用在离散分析上，I 类错误会偏高。
- **圣诞树调整没有明确的末次规则。** 必须预先规定 $c_K\ge d_K$ 时如何判定，否则末次分析无法执行。
- **把 $I_5=273.7/293.2$ 当作四组设计的正确值。** 原书这三个数字与表 5.2、§5.7 的 $282.84$ 不一致；以表 5.2 为准。
- **忽略整数取整。** 组规模向上取整会提高功效、略微改变 I 类错误；表 5.11 的 $0.905/0.907/0.909$ 就是取整后的结果。
- **把非约束性设计的 $E(N)$ 当作“无效时一定停”的期望。** 表 5.11 的 (c) 列假定严格遵循；若实际不遵循，$E(N)$ 会更高。
- **在分析次数或时点不可预测时仍用固定 Z 边界。** 此时应改用错误消耗（第 8 章），否则 I 类错误可能大幅偏离。

## 原书问题记录

| # | 位置 | 问题 | 处理 |
|---|---|---|---|
| 1 | §5.2.1 末段（印刷页 89） | 写“$\Delta=-0.5$ 与 $\Delta=0$ 的检验最大信息量分别为 $I_5=273.7$ 和 $293.2$”，但图 5.1 标题为四组；表 5.2 给出 $I_4=267.0$ 与 $282.7$，§5.7 后文用 $282.84$。三个数字互不一致，下标 5 也与“四组”矛盾 | 讲义以表 5.2 与 §5.7 的 $282.84$ 为准，并在正文标注该不一致；不把 $273.7/293.2$ 当作四组设计的正确值 |
| 2 | §5.5.2（印刷页 105） | 写实际 I 类错误“仍为 0.023”；本讲 401 点 Simpson 递推得 $0.0223$ | 讲义保留原书 0.023 并注明复算值 0.022；差异约 0.0007，可能来自边界常数舍入或模拟误差 |
| 3 | 表 5.11 与 §5.4 正文 | 表 5.11 的 $a_1=-1.089$，正文写 $-1.088$；$b_1$ 在表 5.11 为 3.957，§5.6.2 写 3.956 | 均为末位舍入差异，不影响结论；讲义按表 5.11 的数值 |

## 复习清单

- [ ] 我能写出单侧固定样本信息量 (5.1)，并解释它和双侧 (4.6) 的唯一差别。
- [ ] 我能写出一般停止规则 (5.2)，并说明 $a_K=b_K$ 的作用。
- [ ] 我能用自己的话解释 binding 与 non-binding，并各举一个方案措辞的例子。
- [ ] 我能写出幂函数族边界 (5.3) 与末次信息量 (5.4)。
- [ ] 我能证明 $\tilde C_1,\tilde C_2$ 不依赖 $\delta$，并写出 (5.7)。
- [ ] 我能把上、下边界分别解释为对 $\theta=0$ 与 $\theta=\delta$ 的重复显著性检验。
- [ ] 我能由 $\tilde C_1,\tilde C_2$ 计算 $\tilde R$，并由 $\delta$ 与 $\mathcal I_{f,1}$ 计算 $\mathcal I_K$。
- [ ] 我能复算 $K=4$、$\Delta=0$ 的边界 $(3.957,2.798,2.284,1.978)$ 与 $(-1.089,0.419,1.313,1.978)$。
- [ ] 我能解释为什么表 5.1–5.3 中有些 $C_1<1.96$，以及原书建议怎么处理。
- [ ] 我能说出 $K$ 与 $\Delta$ 各自如何影响最大样本量与期望样本量。
- [ ] 我能解释为什么负 $\Delta$ 值得考虑，而 $\Delta>0.25$ 没有列入表中。
- [ ] 我能写出非约束性上边界 (5.10)–(5.11)，并证明 $b_k>z_\alpha$。
- [ ] 我能区分 $C_1'$、$R'$、$C_2^*$、$R^*$ 四组常数分别对应哪种设计。
- [ ] 我能复算 §5.4 三种设计的 I 类错误、功效、最大 $N$ 与 $E(N)$。
- [ ] 我能解释设计 (c) 为什么在忽略下边界时仍守 $\alpha$，而设计 (a) 不能。
- [ ] 我能说明固定 Z 边界与“把观测 $\mathcal I_k$ 代回 (5.3)”的区别。
- [ ] 我能读懂表 5.12 中 $\pi$ 与 $r$ 的分工。
- [ ] 我能复算 §5.5.2 的 $n=(18,44,73,95)$ 例子，并解释为什么 I 类错误仍接近 $0.025$。
- [ ] 我能写出单侧 $t$ 检验的停止规则 (5.17)，并说明 $t_{\nu,1-\Phi(b)}$ 的含义。
- [ ] 我能用 (5.18) 计算 $m=23$、$\sigma=10$ 时的功效，并解释为什么 $\sigma=12$ 时需要 $m=33$。
- [ ] 我能描述连续 2-SPRT 的边界与 Lorden 的精确性结论。
- [ ] 我能写出 Whitehead–Stratton 的离散边界 (5.21)–(5.22) 与 $\mathcal I_{\max}$ (5.23)。
- [ ] 我能解释 $\xi$ 调整与“圣诞树调整”的作用。
- [ ] 我能比较 Whitehead 与幂函数族在最大样本量、期望样本量、计算复杂度上的取舍。
- [ ] 我能判断一个试验该用幂函数族、Whitehead，还是错误消耗。

> **下一讲**：[第 6 章　原假设下可提前停止的双侧检验](06-early-stopping-null.html) —— 单侧检验的下边界让我们能“提前接受 $H_0$”；第 6 章把同样的思想搬回双侧，用内楔（inner wedge）让试验在原假设下也能提前停止，并讨论未知方差与 Whitehead 双三角检验。第 6 章译本 `chapter17.html` 完整，无需回英文 PDF 补页。
