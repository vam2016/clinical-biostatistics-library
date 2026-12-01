# 第 10 章　重复置信区间

> “置信区间也可以像检验一样‘按序贯方式’报告：不是等试验结束才算一次，而是在每一次期中分析都给出一列同时覆盖的区间。”——对原书第 10 章论证的转述

## 学习目标

读完这一讲，你应该能够：

1. 写出 $(1-\alpha)$ 水平重复置信区间（RCI）的定义 (10.1)，并解释为什么它对任意停止时间 $\tau$ 仍有 (10.2)。
2. 说明 RCI 与“终止时置信区间”的区别：前者不依赖停止规则，后者依赖第 9 章的分阶段反演。
3. 由一族双侧成组序贯检验反演出 RCI (10.3)–(10.4)，并写出信息量不依赖 $\theta$ 时的显式形式 (10.5)–(10.6)。
4. 解释信息量依赖 $\theta$ 时可能出现的非区间问题，以及“取最小包含区间”的补救 (10.7)。
5. 复述表 10.1 的朴素区间同时覆盖率，并说明它为什么随查看次数下降。
6. 在正态均值差问题中写出 RCI (10.9)、宽度比 $c_k(\alpha)/z_{\alpha/2}$，并复述表 10.2。
7. 由最终宽度要求推出组规模 $m=8\sigma^2c_K^2(\alpha)/(K\delta^2)$，并解释 8.4% 的样本量代价。
8. 构造双侧导出检验的两种方法：单列 RCI 的内楔规则，以及 $(1-\alpha)$ 与 $(1-2\beta)$ 两列 RCI 的规则，并证明其错误率控制。
9. 构造单侧对称导出检验：为什么用 $1-2\alpha$ 的 RCI，写出停止规则 (10.10) 与 $\mathcal I_K=4c_K^2(2\alpha)/\delta^2$。
10. 解释导出检验为什么保守，以及它与非约束性无效边界的对应关系。
11. 写出非对称情形的下、上置信序列 (10.12)–(10.15)，并由 (10.16) 确定最终样本量。
12. 定义重复 P 值 $P_k=\min\{\alpha:\theta_0\notin I_k(\alpha)\}$，说明它与第 9 章分阶段 P 值的区别。

## 先修检查

- **第 2–3 章**：典范联合分布、$Z$ 统计量、信息量 $\mathcal I_k$、Armitage 递推。
- **第 5 章**：单侧检验、$(a_k,b_k)$ 边界、binding / non-binding 无效边界。
- **第 6 章**：内楔与“接受 $H_0$”的提前停止。
- **第 8 章**：错误消耗、$\rho$ 族、信息分数 $t_k=\mathcal I_k/\mathcal I_{\max}$。
- **第 9 章**：终止时的检验反演、分阶段排序、置信区间 (9.10)–(9.14)。
- **基础**：多元正态、条件密度、置信集与检验的对偶性、数值积分。

> **教学补充：本章的关键词是“同时”。** 第 9 章的区间只保证“在终止那一刻”覆盖；本章要求“在所有 $K$ 次分析上同时覆盖”。同时覆盖是一个更强的要求，因此区间更宽；换来的是**不依赖停止规则**的有效性。理解这一点，就能理解为什么 RCI 在 DSMB 监查中特别有用，也能理解导出检验为什么略保守。

---

## 10.1 为什么需要重复置信区间

### 10.1.1 多次查看同样破坏区间覆盖

设 $X_1,\ldots,X_{mK}$ 是均值为 $\theta$、方差 $\sigma^2$ 已知的独立正态观测，按每 $m$ 个一组顺序获得。第 $k$ 次分析时，用前 $mk$ 个观测构造通常的 95% 置信区间

\[
\left(\bar X_{mk}-1.96\frac{\sigma}{\sqrt{mk}},\;
\bar X_{mk}+1.96\frac{\sigma}{\sqrt{mk}}\right).
\]

如果只做一次分析，这个区间的覆盖率是 95%。但如果每获得一组就看一次，并希望 **$K$ 个区间全部包含 $\theta$**，覆盖率会明显低于 95%。原书表 10.1 给出：

| 分析次数 $K$ | 1 | 2 | 3 | 4 | 5 | 10 | 20 | 50 | $\infty$ |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| $K$ 个区间全包含 $\theta$ 的概率 | 0.95 | 0.92 | 0.89 | 0.87 | 0.86 | 0.81 | 0.75 | 0.68 | 0 |

这张表与 Armitage, McPherson & Rowe (1969) 表 2 对应。$K=5$ 时只剩 0.86；$K=50$ 时只剩 0.68；若查看次数无限增加，由重对数律，概率趋于 0。**问题不在单个区间，而在“同时”二字**：每一次都按 95% 构造，联合起来就不再是 95%。

> **教学补充：** 表 10.1 的数值可用独立增量递推精确复算。令 $Z_k$ 为累积均值标准化后的统计量，事件“所有朴素区间都包含 $\theta$”等价于 $|Z_k|<1.96$ 对所有 $k$ 成立。本章 R 脚本用 B 尺度 Armitage 递推得到 0.917、0.893、0.874、0.858、0.807、0.752、0.680，与书中两位小数一致。

### 10.1.2 定义与停止时间性质

参数 $\theta$ 的 $(1-\alpha)$ 水平**重复置信区间**是一列区间 $I_k=(\underline\theta_k,\overline\theta_k)$，$k=1,\ldots,K$，满足

\[
\Pr_\theta\{\theta\in I_k\ \text{对所有 }k=1,\ldots,K\}=1-\alpha
\quad\text{对所有 }\theta.
\tag{10.1}
\]

每个 $I_k$ 只使用第 $k$ 次分析时可得的信息。若 $\tau$ 是取值于 $\{1,\ldots,K\}$ 的任意随机停止时间，则

\[
\Pr_\theta\{\theta\in I_\tau\}\ge 1-\alpha
\quad\text{对所有 }\theta.
\tag{10.2}
\]

原因是事件 $\{\theta\in I_k\ \text{对所有 }k\}$ 是事件 $\{\theta\in I_\tau\}$ 的子集：若每个 $I_k$ 都包含 $\theta$，那么无论停在哪一个 $k$，$I_\tau$ 都包含 $\theta$。于是 (10.2) 由 (10.1) 直接得到。

这个性质是 RCI 的核心卖点：

- **不依赖停止规则。** 即使 DSMB 出于副作用、成本或外部证据而提前停止，终止时的 $I_\tau$ 仍然有效。
- **允许“看了不停”。** 期中分析报告区间，不会因为“多看了几次”而失去覆盖。
- **允许目标改变。** 若研究过程中原假设从 $\theta_0=0$ 移到另一个值，只要看新区间是否包含新的 $\theta_0$，仍可作出决策。

原书举了两个方向相反的实例。NSABP 乳腺癌预防试验中，O'Brien–Fleming 边界在 1996 年 4 月已被越过，但直到 1998 年 3 月才决定停止；CALGB 3×2 析因试验则在 1998 年 4 月第一次期中分析就解除盲态并报告，尽管统计边界尚未越过。两者都说明：**实际停止决定往往不是“边界一越就停”**。在这种情形下，第 9 章那套“按预先指定的停止规则反演”的区间前提不成立，而 RCI 仍然有效。

> **作者观点：** 原书并不主张随意改变假设或忽略停止规则；它主张的是：当停止规则在现实中无法被严格保证时，统计报告应选择一种不依赖该规则的有效方法。RCI 就是这种选择。

### 10.1.3 从母检验反演

RCI 的构造来自第 2、4、8 章的双侧成组序贯检验。设 $Z_1,\ldots,Z_K$ 在给定信息量 $\mathcal I_1,\ldots,\mathcal I_K$ 下具有典范联合分布 (3.1)。对任意假设值 $\theta_0$，定义

\[
Z_k(\theta_0)=Z_k-\theta_0\sqrt{\mathcal I_k}
=\frac{\hat\theta^{(k)}-\theta_0}{1/\sqrt{\mathcal I_k}},
\qquad k=1,\ldots,K.
\]

在 $H_0:\theta=\theta_0$ 下，$Z_k(\theta_0)$ 的联合分布与 $\theta=0$ 时的 $Z_k$ 相同。设 $c_1(\alpha),\ldots,c_K(\alpha)$ 是某个双侧成组序贯检验的临界值，其 $\mathrm{I}$ 类错误率为 $\alpha$：

\[
\text{在第 }k\text{ 阶段拒绝 }H_0
\quad\Longleftrightarrow\quad
|Z_k(\theta_0)|\ge c_k(\alpha),
\qquad k=1,\ldots,K.
\tag{10.3}
\]

这里的 $\theta_0$ 是检验族的下标：对每个 $\theta_0$ 都有一组同样的临界值。把“未被拒绝”的 $\theta_0$ 收集起来，就得到

\[
I_k=\{\theta_0:\ |Z_k(\theta_0)|<c_k(\alpha)\},
\qquad k=1,\ldots,K.
\tag{10.4}
\]

这正是置信集与假设检验之间的对偶性。检验的构造保证

\[
\Pr_\theta\{|Z_k(\theta)|\ge c_k(\alpha)\ \text{对某个 }k\}=\alpha,
\]

因此

\[
\Pr_\theta\{\theta\in I_k\ \text{对所有 }k\}=1-\alpha,
\]

即 (10.4) 定义的 $\{I_k\}$ 满足 (10.1)。若 $Z_k$ 只是近似满足 (3.1)，覆盖性质也近似成立。

当 $\mathcal I_k$ 不依赖 $\theta$（例如正态数据、公共方差已知）时，由 (10.4) 直接解出

\[
I_k=\left(\frac{Z_k-c_k(\alpha)}{\sqrt{\mathcal I_k}},\;
\frac{Z_k+c_k(\alpha)}{\sqrt{\mathcal I_k}}\right),
\qquad k=1,\ldots,K.
\tag{10.5}
\]

记 $\hat\theta^{(k)}=Z_k/\sqrt{\mathcal I_k}$ 为第 $k$ 次分析时的 MLE，则

\[
I_k=\left(\hat\theta^{(k)}-\frac{c_k(\alpha)}{\sqrt{\mathcal I_k}},\;
\hat\theta^{(k)}+\frac{c_k(\alpha)}{\sqrt{\mathcal I_k}}\right),
\qquad k=1,\ldots,K.
\tag{10.6}
\]

当 $\mathcal I_k$ 依赖 $\theta$ 时（二分类、生存数据等），可把 $\mathcal I_k$ 取在当前估计 $\hat\theta^{(k)}$ 处，得到近似 RCI。直接按 (10.4) 定义时，置信集在罕见病态情形下可能不是区间（Brookmeyer & Crowley, 1982）；若发生，就把 $I_k$ 定义为包含该集合的最小包含区间，此时仍可写成 $(\underline\theta_k,\overline\theta_k)$，且 (10.1) 变为

\[
\Pr_\theta\{\underline\theta_k<\theta<\overline\theta_k
\ \text{对所有 }k\}\ge 1-\alpha.
\tag{10.7}
\]

> **注意：** (10.7) 是“大于等于”，因为取最小包含区间只会把集合扩大，不会缩小。若原集合已经是区间，则等号成立。

### 10.1.4 对称性与母检验

本章构造的区间是对称的，并满足

\[
\Pr_\theta\{\underline\theta_k<\theta\ \text{对所有 }k\}
=\Pr_\theta\{\overline\theta_k>\theta\ \text{对所有 }k\}
\approx 1-\alpha/2.
\tag{10.8}
\]

第二个等号只是近似：可能出现某个 $k$ 的下端已经高于 $\theta$，而另一个 $k'$ 的上端低于 $\theta$。这个事件的概率可以忽略；参见 Proschan (1999, Theorem 1)。后文用 $\underline\theta_k(\alpha/2)$ 与 $\overline\theta_k(\alpha/2)$ 表示满足 (10.8) 的端点。

如果把 $I_k$ 换成 $I_1,\ldots,I_k$ 的交集，区间会更窄，覆盖性质 (10.1) 仍然成立。但原书**不推荐**这样做：

- 交集不再是第 $k$ 阶段充分统计量的函数；
- 交集可能为空（概率很小，但理论上可能；Freeman, 1989）。

因此，标准做法是保留 (10.4) 的原始序列。

用于构造 RCI 的检验称为**母检验**（parent test），应在方案中写明。母检验可以是 Pocock、O'Brien–Fleming、Wang–Tsiatis、Haybittle–Peto，也可以是第 8 章的双侧错误消耗检验。注意：**使用 RCI 监查并不要求事先规定停止规则**；但若确实要执行停止规则，最好让它与母检验自然衔接——这正是 10.3 节“导出检验”的内容。采用错误消耗进路时，最大分析次数 $K$ 甚至不必预先指定。

### 交互演示：图 10.1　朴素区间的同时覆盖率

```html
<div class="viz" data-viz>
  <div class="viz-head">
    <p class="viz-title">图 10.1　K 个朴素 95% 置信区间全部覆盖 θ 的概率</p>
    <p class="viz-sub">数据取自原书表 10.1；横轴按表中 K 的取值等距排列，纵轴为同时覆盖率。虚线为 0.95。</p>
  </div>
  <div class="viz-body">
    <div class="viz-controls">
      <div class="ctl">
        <label for="v101-k">分析次数 K</label>
        <select id="v101-k">
          <option value="0">1</option>
          <option value="1">2</option>
          <option value="2">3</option>
          <option value="3">4</option>
          <option value="4" selected>5</option>
          <option value="5">10</option>
          <option value="6">20</option>
          <option value="7">50</option>
        </select>
      </div>
    </div>
    <div id="v101-chart"></div>
    <div class="viz-readout" id="v101-readout"></div>
    <div class="viz-legend">
      <span class="item"><span class="swatch" style="background:var(--series-1)"></span>同时覆盖率</span>
      <span class="item"><span class="swatch" style="background:var(--series-3)"></span>名义 95%</span>
    </div>
  </div>
</div>
<script>
(function () {
  function init() {
    var host = document.getElementById("v101-chart");
    if (!host || !window.Sequential) return;
    var S = window.Sequential;
    var Ks = [1, 2, 3, 4, 5, 10, 20, 50];
    var cov = [0.95, 0.92, 0.89, 0.87, 0.86, 0.81, 0.75, 0.68];
    var sel = document.getElementById("v101-k");
    var read = document.getElementById("v101-readout");

    function draw() {
      host.innerHTML = "";
      var idx = +sel.value;
      var chart = new S.Chart(host, {
        height: 320,
        margin: { top: 18, right: 24, bottom: 52, left: 72 },
        xLabel: "分析次数 K（按表 10.1 的取值等距排列）",
        yLabel: "同时覆盖率",
        xDomain: [-0.4, 7.4], yDomain: [0.60, 0.98],
        xTicks: 8, yTicks: 5,
        xTickValues: [0,1,2,3,4,5,6,7],
        xFormat: function (v) { return Ks[Math.round(v)] || ""; },
        yFormat: function (v) { return v.toFixed(2); }
      });
      chart.setScales([-0.4, 7.4], [0.60, 0.98]).axes();
      chart.hline(0.95, { color: "var(--series-3)", dash: "5 4" });
      var pts = [];
      for (var i = 0; i < Ks.length; i++) pts.push([i, cov[i]]);
      chart.line(pts, { color: "var(--series-1)", width: 2.2 });
      chart.dots(pts, { color: "var(--series-1)", r: 4 });
      chart.dots([[idx, cov[idx]]], { color: "var(--series-2)", r: 6 });
      read.innerHTML = "<p><b>K=" + Ks[idx] + "：</b>同时覆盖率约 " +
        cov[idx].toFixed(2) + "，相对名义 95% 损失 " +
        ((0.95 - cov[idx]) * 100).toFixed(1) + " 个百分点。查看次数越多，损失越大；K 趋于无穷时覆盖率趋于 0。</p>";
    }
    sel.addEventListener("change", draw);
    draw();
  }
  (window.__viz = window.__viz || []).push(init);
})();
</script>
```

> **读图提示：** 单次查看时覆盖率是 95%；五次查看已经降到 86%；五十次只剩 68%。这不是因为单个区间算错了，而是因为“全部包含”是一个联合事件。RCI 要修复的正是这个联合覆盖率。

---

## 10.2 示例：正态均值之差

考虑第 2 章的“原型”问题：两个治疗组的应答服从正态分布，方差相同且已知为 $\sigma^2$，要比较均值差 $\theta=\mu_A-\mu_B$。每个治疗组按每阶段 $m$ 个观测等组入组。第 $k$ 次分析时，

\[
\mathcal I_k=\frac{mk}{2\sigma^2},
\]

检验 $H_0:\theta=\theta_0$ 的标准化统计量为

\[
Z_k(\theta_0)
=\frac{1}{\sqrt{2mk\sigma^2}}
\left(\sum_{i=1}^{mk}X_{Ai}-\sum_{i=1}^{mk}X_{Bi}-mk\theta_0\right),
\qquad k=1,\ldots,K.
\]

由 (10.5)，第 $k$ 阶段的 RCI 为

\[
I_k=\left(
\bar X_{Ak}-\bar X_{Bk}-c_k(\alpha)\sqrt{\frac{2\sigma^2}{mk}},\;
\bar X_{Ak}-\bar X_{Bk}+c_k(\alpha)\sqrt{\frac{2\sigma^2}{mk}}
\right),
\tag{10.9}
\]

其中 $\bar X_{Ak}$、$\bar X_{Bk}$ 是累积样本均值。它与通常的未调整区间形式相同，只是把标准正态分位数 $z_{\alpha/2}$ 换成了母检验的临界值 $c_k(\alpha)$。

因此，宽度比为

\[
\frac{\text{width}(I_k)}{\text{width of unadjusted CI}}
=\frac{c_k(\alpha)}{z_{\alpha/2}}.
\]

表 10.2 给出 $\alpha=0.05$、$K=5$ 与 $K=10$ 时，以 Pocock 与 O'Brien–Fleming 为母检验的宽度比：

| 分析 $k$ | $K=5$，Pocock | $K=5$，OBF | $K=10$，Pocock | $K=10$，OBF |
|---:|---:|---:|---:|---:|
| 1 | 1.231 | 2.327 | 1.304 | 3.367 |
| 2 | 1.231 | 1.646 | 1.304 | 2.381 |
| 3 | 1.231 | 1.344 | 1.304 | 1.944 |
| 4 | 1.231 | 1.164 | 1.304 | 1.684 |
| 5 | 1.231 | 1.041 | 1.304 | 1.506 |
| 6 | — | — | 1.304 | 1.375 |
| 7 | — | — | 1.304 | 1.273 |
| 8 | — | — | 1.304 | 1.190 |
| 9 | — | — | 1.304 | 1.122 |
| 10 | — | — | 1.304 | 1.065 |

Pocock 母检验的 RCI 宽度是未调整区间的**常数倍**；OBF 母检验的 RCI 早期很宽，随后迅速变窄，最后一次几乎与未调整区间相同。原书认为这一特点往往可取：

- 早期模型假设的效度还不确定，宽区间是诚实的；
- 最终 $I_K$ 与固定样本区间接近，便于解释结果；
- 若希望每次分析都得到同等精确的区间，则 Pocock 型更合适。

### 10.2.1 设计：让最终区间达到指定宽度

设希望最终区间 $I_K$ 的宽度为 $\delta$。由 (10.9)，

\[
2c_K(\alpha)\sqrt{\frac{2\sigma^2}{mK}}=\delta
\quad\Longrightarrow\quad
m=\frac{8\sigma^2c_K^2(\alpha)}{K\delta^2}.

\]

最终样本量与“给出同样宽度固定样本区间”的样本量之比为

\[
\left\{\frac{c_K(\alpha)}{z_{\alpha/2}}\right\}^2,
\]

即表 10.2 每列最后一个条目的平方。例如，$K=5$ 的 OBF 母检验，$1.041^2=1.084$，最大样本量比固定样本多 **8.4%**。原书把这 8.4% 视为获得“灵活监查 + 期中区间估计”的代价，无论是否真的执行僵化停止规则。

> **教学补充：** 上述设计方程只保证最终宽度，不保证“功效”。若同时还要求 $\theta=\delta$ 处有指定功效，就需要把宽度要求与功效要求放在一起检查；两者可能给出不同的 $m$，设计时取较大者。

### 交互演示：图 10.2　RCI 宽度比随分析次数的变化

```html
<div class="viz" data-viz>
  <div class="viz-head">
    <p class="viz-title">图 10.2　95% RCI 宽度 / 未调整 95% 区间宽度</p>
    <p class="viz-sub">数据取自原书表 10.2。Pocock 为常数倍；OBF 早期宽、后期迅速接近 1。可切换 K=5 或 K=10。</p>
  </div>
  <div class="viz-body">
    <div class="viz-controls">
      <div class="ctl">
        <label for="v102-k">分析次数 K</label>
        <select id="v102-k">
          <option value="5" selected>K = 5</option>
          <option value="10">K = 10</option>
        </select>
      </div>
    </div>
    <div id="v102-chart"></div>
    <div class="viz-readout" id="v102-readout"></div>
    <div class="viz-legend">
      <span class="item"><span class="swatch" style="background:var(--series-1)"></span>Pocock 母检验</span>
      <span class="item"><span class="swatch" style="background:var(--series-2)"></span>O'Brien–Fleming 母检验</span>
    </div>
  </div>
</div>
<script>
(function () {
  function init() {
    var host = document.getElementById("v102-chart");
    if (!host || !window.Sequential) return;
    var S = window.Sequential;
    var sel = document.getElementById("v102-k");
    var read = document.getElementById("v102-readout");
    var dat = {
      "5": {
        p: [1.231, 1.231, 1.231, 1.231, 1.231],
        o: [2.327, 1.646, 1.344, 1.164, 1.041]
      },
      "10": {
        p: [1.304, 1.304, 1.304, 1.304, 1.304, 1.304, 1.304, 1.304, 1.304, 1.304],
        o: [3.367, 2.381, 1.944, 1.684, 1.506, 1.375, 1.273, 1.190, 1.122, 1.065]
      }
    };

    function draw() {
      host.innerHTML = "";
      var K = +sel.value;
      var d = dat[String(K)];
      var xs = d.p.map(function (_, i) { return i + 1; });
      var chart = new S.Chart(host, {
        height: 330,
        margin: { top: 18, right: 24, bottom: 48, left: 72 },
        xLabel: "分析次数 k",
        yLabel: "宽度比",
        xDomain: [0.8, K + 0.2], yDomain: [0, K === 5 ? 2.5 : 3.6],
        xTicks: K, yTicks: 5,
        xFormat: function (v) { return v.toFixed(0); },
        yFormat: function (v) { return v.toFixed(1); }
      });
      chart.setScales([0.8, K + 0.2], [0, K === 5 ? 2.5 : 3.6]).axes();
      chart.hline(1, { color: "var(--muted)", dash: "4 4" });
      chart.line(xs.map(function (x, i) { return [x, d.p[i]]; }),
        { color: "var(--series-1)", width: 2.2 });
      chart.dots(xs.map(function (x, i) { return [x, d.p[i]]; }),
        { color: "var(--series-1)", r: 3.5 });
      chart.line(xs.map(function (x, i) { return [x, d.o[i]]; }),
        { color: "var(--series-2)", width: 2.2 });
      chart.dots(xs.map(function (x, i) { return [x, d.o[i]]; }),
        { color: "var(--series-2)", r: 3.5 });
      var pK = d.p[K - 1], oK = d.o[K - 1];
      read.innerHTML = "<p><b>K=" + K + "：</b>最终宽度比 Pocock " +
        pK.toFixed(3) + "（样本量代价 " + (pK * pK).toFixed(3) + "），OBF " +
        oK.toFixed(3) + "（代价 " + (oK * oK).toFixed(3) + "）。" +
        "OBF 的最终区间几乎与未调整区间同宽；早期却宽得多。</p>";
    }
    sel.addEventListener("change", draw);
    draw();
  }
  (window.__viz = window.__viz || []).push(init);
})();
</script>
```

> **读图提示：** Pocock 的线是水平的，说明每次分析的宽度代价相同；OBF 的线从 2.3 倍（K=5）降到 1.04 倍，说明它把“精度”留到后期。若你关心的是最终结论的精度，OBF 更划算；若你关心的是每次期中都能给出可比的精度，Pocock 更合适。

---

## 10.3 导出检验：用 RCI 辅助提前停止

RCI 最重要的用途，是帮助 DSMB 在期中分析时作出提前终止决定。原书把由 RCI 正式构造出的检验称为**导出检验**（derived test）。图 10.1 的示意是：

\[
\text{母检验}\ \longrightarrow\ \text{RCI 序列}\ \longrightarrow\
\text{双侧 / 单侧 / 等效性导出检验}.
\]

### 10.3.1 双侧导出检验

设要检验 $H_0:\theta=\theta_0$ 对双侧备择 $\theta\ne\theta_0$，并用一列 RCI 监查。最直接的办法是：**只要某个 RCI 不包含 $\theta_0$，就停止并拒绝 $H_0$**。由 RCI 的定义，这恰好发生在母检验拒绝 $H_0$ 时，因此得到的正是母检验，双侧 $\mathrm{I}$ 类错误率为 $\alpha$。此时 RCI 是检验的“辅助说明”：它告诉你，在现有数据下还有哪些 $\theta$ 值是合理的。

如果研究过程中对“适宜的原假设”看法改变（例如治疗 B 出现严重副作用，需要把 $\theta_0$ 从 0 移到一个非零值，以要求更大的疗效来抵消副作用），只需把停止规则改成“某个 RCI 不包含新的 $\theta_0$”。原书对此持谨慎态度：应尽量保持盲态，并在方案中预先讨论应急情形；但 DSMB 确实会吸收外部信息，RCI 提供了把外部信息纳入决策的灵活框架。

若还想**为支持 $H_0$ 而提前停止**，可以在停止边界中形成“内楔”。设希望检验 $H_0:\theta=\theta_0$ 的 $\mathrm{I}$ 类错误率为 $\alpha$，在 $\theta=\theta_0\pm\delta$ 处功效为 $1-\beta$，$0<\beta<0.5$。有两种做法。

**第一种：单列 $(1-\alpha)$ RCI + 内楔规则。**

在第 $k=1,\ldots,K-1$ 阶段：

- 若 $\underline\theta_k>\theta_0+\delta$ 或 $\overline\theta_k<\theta_0-\delta$，停止并拒绝 $H_0$；
- 若 $(\underline\theta_k,\overline\theta_k)\subset(\theta_0-\delta,\theta_0+\delta)$，停止并接受 $H_0$；
- 否则继续。

在第 $K$ 阶段：

- 若 $\underline\theta_K>\theta_0+\delta$ 或 $\overline\theta_K<\theta_0-\delta$，停止并拒绝 $H_0$；
- 否则停止并接受 $H_0$。

由 (10.1) 在 $\theta=\theta_0$ 处，$\mathrm{I}$ 类错误率不超过 $\alpha$；事实上是**保守地**不超过，因为即使把拒绝条件放宽为“$\underline\theta_k>\theta_0$ 或 $\overline\theta_k<\theta_0$”，错误率仍不超过 $\alpha$。组规模 $m$ 可通过计算不同 $m$ 下的功效来确定。

**第二种：两列 RCI，$(1-\alpha)$ 与 $(1-2\beta)$。**

- 若当前 $(1-\alpha)$ RCI 不包含 $\theta_0$，拒绝 $H_0$；
- 若当前 $(1-2\beta)$ RCI 完全落在 $(\theta_0-\delta,\theta_0+\delta)$ 内，接受 $H_0$。

选择组规模，使第 $K$ 阶段两个 RCI 的半宽之和等于 $\delta$。这样在 $K$ 阶段，拒绝与接受的条件必有一个成立，试验一定终止。$\mathrm{I}$ 类错误率同样至多 $\alpha$。

功效的证明如下。记第 $k$ 个 $(1-2\beta)$ RCI 的端点为 $\underline\theta_k(\beta)$、$\overline\theta_k(\beta)$。在 $\theta=\theta_0+\delta$ 处，

\[
\begin{aligned}
\Pr_{\theta_0+\delta}\{\text{接受 }H_0\}
&\le \Pr_{\theta_0+\delta}\{\underline\theta_k(\beta)>\theta_0-\delta
\ \text{且}\ \overline\theta_k(\beta)<\theta_0+\delta
\ \text{对某个 }k\}\\
&\le \Pr_{\theta_0+\delta}\{\overline\theta_k(\beta)<\theta_0+\delta
\ \text{对某个 }k\}\\
&=\frac{2\beta}{2}=\beta.
\end{aligned}
\]

最后一个等号来自 (10.8) 的对称性：对 $(1-2\beta)$ RCI，上端低于真值的概率是 $\beta$。$\theta=\theta_0-\delta$ 处同理。

**运行时的两种“越界”情形：**

- 若实际 $\mathcal I_K$ 大于计划，最终 RCI 可能比预期窄，两个决定都允许。此时应**拒绝 $H_0$**，以在满足 $\mathrm{I}$ 类错误约束下最大化功效。直观上，数据提示 $\theta$ 落在 $(\theta_0-\delta,\theta_0)$ 或 $(\theta_0,\theta_0+\delta)$，此时既不会犯 $\mathrm{I}$ 类错误，也不会在 $\theta_0\pm\delta$ 处犯 $\mathrm{II}$ 类错误。
- 若实际 $\mathcal I_K$ 小于计划，最终 RCI 可能同时包含 $\theta_0$ 与 $\theta_0+\delta$（或 $\theta_0-\delta$）。此时应**接受 $H_0$**，把 $\mathrm{I}$ 类错误率保持在 $\alpha$ 以下。

> **教学补充：** 第一种做法在任意观测信息序列下都能控制 $\mathrm{I}$ 类错误，只要 RCI 保持总体覆盖率 $1-\alpha$；但偏离计划信息量会影响 $\theta_0\pm\delta$ 处的功效。第二种做法则依赖最终半宽之和等于 $\delta$ 的设计。

### 10.3.2 单侧导出检验：对称情形

考虑 $H_0:\theta\le 0$ 对 $\theta>0$，要求 $\mathrm{I}$ 类错误率 $\alpha$、在 $\theta=\delta$ 处功效 $1-\beta$。先看 $\alpha=\beta$ 的对称情形：检验关于 $\delta/2$ 对称。

给定 RCI 序列 $(\underline\theta_k,\overline\theta_k)$，在第 $k$ 次分析：

- 若 $\underline\theta_k>0$，拒绝 $H_0$；
- 若 $\overline\theta_k<\delta$，接受 $H_0$。

为了让 $\theta=0$ 与 $\theta=\delta$ 处的错误率都等于 $\alpha$，需要使用置信水平 **$1-2\alpha$** 的 RCI，而不是 $1-\alpha$。由 (10.8) 以 $2\alpha$ 替代 $\alpha$，在 $\theta\ge\delta$ 时接受 $H_0$、或在 $\theta\le0$ 时拒绝 $H_0$ 的概率至多为 $\alpha$。

为了在第 $K$ 次分析一定能作出决定，最终 RCI 的宽度不能超过 $\delta$，否则它可能同时包含 0 与 $\delta$。由 (10.5)，

\[
\frac{2c_K(2\alpha)}{\sqrt{\mathcal I_K}}\le\delta
\quad\Longrightarrow\quad
\mathcal I_K\ge\frac{4c_K^2(2\alpha)}{\delta^2}.
\]

设计时取等号：

\[
\mathcal I_K=\frac{4c_K^2(2\alpha)}{\delta^2}.

\]

在 10.2 节的正态均值问题中，$\mathcal I_K=mK/(2\sigma^2)$，于是

\[
m=\frac{8\sigma^2c_K^2(2\alpha)}{K\delta^2}.
\]

若实际样本更大，最终 RCI 可能窄于 $\delta$，出现 $\overline\theta_k<\delta$ 与 $\underline\theta_k>0$ 同时成立；此时两种决定都允许，应选择**拒绝 $H_0$**，以最大化功效。若样本较小、最终 RCI 同时包含 0 与 $\delta$，则应**接受 $H_0$**，保护 $\mathrm{I}$ 类错误率。

导出检验本身就是一个单侧成组序贯检验：$\mathrm{I}$ 类错误率至多 $\alpha$，在 $\delta$ 处功效至少 $1-\alpha$。因此它可以与第 5 章的对称检验比较最大信息量与期望信息量。更重要的是，用 RCI 表达它，意味着：

- 若研究在某个“本可停止”的期中分析之后仍继续，后续 RCI 仍然有效；
- 若研究在正式停止标准满足之前结束，终止时的 RCI 也有效。

设 $K=5$，$\alpha=\beta=0.025$。母检验取 Pocock，$c_k=C_P(5,0.05)$；或取 OBF，$c_k=C_B(5,0.05)\sqrt{5/k}$。第 $k$ 个 RCI 为

\[
(\underline\theta_k,\overline\theta_k)
=\left(\hat\theta^{(k)}-\frac{c_k}{\sqrt{\mathcal I_k}},\;
\hat\theta^{(k)}+\frac{c_k}{\sqrt{\mathcal I_k}}\right),
\]

停止规则为

\[
\begin{array}{ll}
\text{第 }k=1,\ldots,K-1\text{ 阶段:} &
\text{若 }\underline\theta_k>0\text{，停止并拒绝 }H_0;\\
& \text{若 }\overline\theta_k<\delta\text{，停止并接受 }H_0;\\
& \text{否则继续;}\\[2pt]
\text{第 }K\text{ 阶段:} &
\text{若 }\underline\theta_K>0\text{，停止并拒绝 }H_0;\\
& \text{否则停止并接受 }H_0.
\end{array}
\tag{10.10}
\]

由于 $Z_k=\hat\theta^{(k)}\sqrt{\mathcal I_k}$，条件 $\underline\theta_k>0$ 等价于 $Z_k>c_k$。

表 10.3 给出这些导出检验的性质。表中 $R=\{c_K(2\alpha)/z_\alpha\}^2$ 是最大信息量与相应固定样本检验信息量之比；错误率是实际达到的 $\mathrm{I}$ 类或 $\mathrm{II}$ 类错误率（对称，故只列一个）；$E_1,E_2,E_3$ 是终止时期望信息量，分别对应 $\theta=0$ 或 $\delta$、$\theta=\delta/2$、以及按 (10.11) 对 $\theta$ 积分。

| 单侧检验形式 | 信息比 $R$ | $E_1$ | $E_2$ | $E_3$ | 错误率 |
|---|---:|---:|---:|---:|---:|
| 固定样本 | 1.00 | 100 | 100 | 100 | 0.0250 |
| Pocock RCI 导出检验 | 1.52 | 57.5 | 85.3 | 66.0 | 0.0227 |
| Pocock 最优（名义 $\alpha$） | 1.52 | 55.2 | 80.8 | 63.7 | 0.0250 |
| Pocock 最优（实际错误率） | 1.52 | 56.9 | 84.1 | 65.9 | 0.0227 |
| OBF RCI 导出检验 | 1.08 | 67.1 | 86.3 | 72.5 | 0.0234 |
| OBF 最优（名义 $\alpha$） | 1.08 | 58.7 | 81.4 | 65.3 | 0.0250 |
| OBF 最优（实际错误率） | 1.08 | 61.8 | 85.2 | 68.6 | 0.0234 |

其中

\[
E_3=100\int f(\theta)E_\theta(\mathcal I)\,d\theta/\mathcal I_{f,1},
\qquad
f(\theta)\sim N(\delta/2,(\delta/2)^2).
\tag{10.11}
\]

**导出检验为什么保守？** 因为 RCI 要容纳**所有可能的停止规则**；当只执行导出检验这一条规则时，作出错误决定的概率就降低了。更具体地：

- 若某个 $k$ 有 $\underline\theta_k>0$，但之前某个 $k'<k$ 已有 $\overline\theta_{k'}<\delta$，检验会先在接受 $H_0$ 处停止，不会走到 $k$ 去犯 $\mathrm{I}$ 类错误。
- 对 $\mathrm{II}$ 类错误同理：若某个 $k$ 有 $\overline\theta_k<\delta$，但之前已有 $\underline\theta_{k'}>0$，检验会先拒绝 $H_0$。

这种保守性与**非约束性无效边界**下的单侧检验完全类似：两种情形在计算 $\mathrm{I}$ 类错误时，都把越过无效边界的样本路径算进去了。事实上，导出检验的有效性边界恰好满足非约束性无效边界所需的条件。

**效率。** 与达到标称错误率 0.025 的最优检验相比，导出检验的期望信息更高（更保守）；但与达到**相同实际错误率**的单侧检验相比，效率相当高。尤其是 Pocock 母检验的导出检验，在积分期望信息 (10.11) 上表现很好。还要注意，表中的“最优”是对三个准则分别用不同检验得到的；导出检验只用一种检验就同时接近三个准则。

### 10.3.3 单侧导出检验：非对称情形

现在设 $H_0:\theta\le0$ 对 $\theta>0$，$\mathrm{I}$ 类错误率 $\alpha$、在 $\delta$ 处功效 $1-\beta$，但 $\alpha\ne\beta$。

定义 $\{\underline\theta_1(\alpha),\ldots,\underline\theta_K(\alpha)\}$ 为 $(1-\alpha)$ 水平**下置信序列**：

\[
\Pr_\theta\{\underline\theta_k(\alpha)<\theta
\ \text{对所有 }k\}=1-\alpha
\quad\text{对所有 }\theta.
\tag{10.12}
\]

类似地，$\{\overline\theta_1(\beta),\ldots,\overline\theta_K(\beta)\}$ 为 $(1-\beta)$ 水平**上置信序列**：

\[
\Pr_\theta\{\overline\theta_k(\beta)>\theta
\ \text{对所有 }k\}=1-\beta
\quad\text{对所有 }\theta.
\tag{10.13}
\]

两式蕴含

\[
\Pr_\theta\{\underline\theta_k(\alpha)<\theta<\overline\theta_k(\beta)
\ \text{对所有 }k\}\ge 1-\alpha-\beta,
\]

忽略“某个 $k$ 下端高于 $\theta$、另一个 $k'$ 上端低于 $\theta$”的极小概率后近似取等号。因此 $\{(\underline\theta_k(\alpha),\overline\theta_k(\beta))\}$ 是一个 $(1-\alpha-\beta)$ 水平 RCI 序列。

停止规则：只要区间 $(\underline\theta_k(\alpha),\overline\theta_k(\beta))$ 同时包含 0 与 $\delta$，就继续；首次不再同时包含两者时停止。若 $\underline\theta_k(\alpha)>0$，拒绝 $H_0$；若 $\overline\theta_k(\beta)<\delta$，接受 $H_0$。选择组规模使

\[
\overline\theta_K(\beta)-\underline\theta_K(\alpha)=\delta,
\]

即可保证在 $K$ 阶段或之前终止。由构造，

\[
\Pr_{\theta=0}\{\text{拒绝 }H_0\}
<\Pr_{\theta=0}\{\underline\theta_k(\alpha)>0\ \text{对某个 }k\}=\alpha,
\]

\[
\Pr_{\theta=\delta}\{\text{接受 }H_0\}
<\Pr_{\theta=\delta}\{\overline\theta_k(\beta)<\delta\ \text{对某个 }k\}=\beta.
\]

回到 10.2 节的正态均值问题，$\theta=\mu_A-\mu_B$ 的 $(1-\alpha)$ 下置信序列为

\[
\underline\theta_k(\alpha)
=\bar X_{Ak}-\bar X_{Bk}-c_k(2\alpha)\sqrt{\frac{2\sigma^2}{mk}},
\qquad k=1,\ldots,K,
\tag{10.14}
\]

$(1-\beta)$ 上置信序列为

\[
\overline\theta_k(\beta)
=\bar X_{Ak}-\bar X_{Bk}+c_k(2\beta)\sqrt{\frac{2\sigma^2}{mk}},
\qquad k=1,\ldots,K.
\tag{10.15}
\]

这里 $c_k(2\alpha)$ 是 $\mathrm{I}$ 类错误率为 $2\alpha$ 的双侧成组序贯检验的临界值；$c_k(2\beta)$ 同理。若用 Pocock 母检验，$c_k(2\alpha)=C_P(K,2\alpha)$，$c_k(2\beta)=C_P(K,2\beta)$；若用 OBF，$c_k(2\alpha)=C_B(K,2\alpha)\sqrt{K/k}$，$c_k(2\beta)=C_B(K,2\beta)\sqrt{K/k}$。组规模不等或不可预测时，可用第 8 章的错误消耗分别生成两组临界值。

等组时，每个治疗组的最终样本量为

\[
mK=\frac{2\{c_K(2\alpha)+c_K(2\beta)\}^2\sigma^2}{\delta^2}.
\tag{10.16}
\]

固定样本检验的样本量只需把 $c_K(2\alpha)$ 换成 $z_\alpha$、$c_K(2\beta)$ 换成 $z_\beta$。同样地，若最终 RCI 比计划窄，可能同时允许接受与拒绝，此时应拒绝以最大化功效；若最终 RCI 比计划宽且同时包含 0 与 $\delta$，则应接受。

表 10.4 给出 $K=5$、$\alpha=0.025$、$\beta=0.1$ 的结果，母检验是 $\rho$ 族错误消耗检验，$\mathrm{I}$ 类与 $\mathrm{II}$ 类使用相同的 $\rho$：

| 单侧检验形式 | $R$ | $E_1$ | $E_2$ | $E_3$ | $\mathrm{I}$ 类 | $\mathrm{II}$ 类 |
|---|---:|---:|---:|---:|---:|---:|
| 固定样本 | 1.00 | 100 | 100 | 100 | 0.0250 | 0.1000 |
| $\rho=2$ 导出检验 | 1.18 | 66.5 | 83.4 | 70.7 | 0.0227 | 0.0917 |
| $\rho=2$ 最优（名义） | 1.18 | 60.1 | 76.6 | 64.5 | 0.0250 | 0.1000 |
| $\rho=2$ 最优（实际错误率） | 1.18 | 64.3 | 82.1 | 69.0 | 0.0227 | 0.0917 |
| $\rho=3$ 导出检验 | 1.10 | 69.4 | 84.9 | 73.1 | 0.0235 | 0.0942 |
| $\rho=3$ 最优（名义） | 1.10 | 62.4 | 78.3 | 66.5 | 0.0250 | 0.1000 |
| $\rho=3$ 最优（实际错误率） | 1.10 | 66.7 | 83.3 | 70.9 | 0.0235 | 0.0942 |

表 10.4 的 $E_1$ 是 $\{E_0(\mathcal I)+E_\delta(\mathcal I)\}/2$ 的百分比形式；$E_2$、$E_3$ 的定义同表 10.3。$\rho=2$ 的导出检验 $R$ 明显小于表 10.3 的 Pocock 导出检验，$\rho=3$ 的 $R$ 与 OBF 导出检验接近。两者都只比各自的最优值高 2%–3%，效率很高。

> **教学补充：** 表 10.4 的 $R$ 不是 1，尽管最终临界值看起来“应该”接近 $z_\alpha$。原因是组序贯检验的最终临界值 $c_K(2\alpha)$ 必须让**累计**拒绝概率达到 $2\alpha$；前面各次分析已经拒绝了一部分样本路径，所以 $c_K$ 会大于 $z_\alpha$。$\rho=2$ 时 $c_K(2\alpha)=2.114$、$c_K(2\beta)=1.414$，两者之和 3.528，除以 $z_{0.025}+z_{0.1}=3.242$ 后平方，正是 1.18。

### 10.3.4 等效性检验

第 7.4 节的双侧等效性问题要区分“等效”（$|\theta|$ 小）与“不等效”（$|\theta|$ 大）。错误概率要求为

\[
\Pr_{\theta=\pm\delta}\{\text{宣布等效}\}\le\beta,
\tag{10.17}
\]

\[
\Pr_{\theta=0}\{\text{不宣布等效}\}\le\alpha.
\tag{10.18}
\]

在生物等效性检验中，$\beta$ 是接受一个不等效化合物的概率，$\beta$ 与 $\delta$ 要满足监管要求；$\alpha$ 通常取得较小，因为证明等效的好处很大。

固定样本时，满足 (10.17) 的便捷做法是 **TOST**：做两个 $\mathrm{I}$ 类错误率均为 $\beta$ 的单侧检验，只有当既拒绝 $H:\theta=-\delta$（接受 $\theta>-\delta$）、又拒绝 $H:\theta=\delta$（接受 $\theta<\delta$）时才接受等效。这等价于：$(1-2\beta)$ 水平置信区间 $(\underline\theta,\overline\theta)$ 完全落在 $(-\delta,\delta)$ 内（Westlake, 1976）。条件 (10.18) 通常由样本量或信息量保证。

成组序贯下有两种基于 RCI 的导出方法。

**第一种：单列 $(1-2\beta)$ RCI。**

设 $\{(\underline\theta_k,\overline\theta_k)\}$ 是 $(1-2\beta)$ 水平 RCI 序列。停止规则：

- 第 $k=1,\ldots,K-1$ 阶段：若 $(\underline\theta_k,\overline\theta_k)\subset(-\delta,\delta)$，停止并接受等效；若 $\underline\theta_k>\delta$ 或 $\overline\theta_k<-\delta$，停止并拒绝等效；否则继续。
- 第 $K$ 阶段：若 $(\underline\theta_K,\overline\theta_K)\subset(-\delta,\delta)$，停止并接受等效；否则停止并拒绝等效。

由构造，在 $\theta=\pm\delta$ 时错误宣布等效的概率至多 $\beta$。但第 1 到 $K$ 阶段的样本量/信息量要预先规划，以保证 (10.18) 在 $\theta=0$ 时成立。

**第二种：两列 RCI，$(1-2\beta)$ 与 $(1-\alpha)$。**

- 若当前 $(1-2\beta)$ RCI 完全落在 $(-\delta,\delta)$ 内，接受等效；
- 若当前 $(1-\alpha)$ RCI 不包含 0，拒绝等效；
- 否则继续。

样本量或信息量要保证最终两个半宽之和不超过 $\delta$，从而在第 $K$ 阶段终止。若最终 RCI 比计划窄，规则可能同时允许接受与拒绝；此时宣布等效是允许的，因为在 $\theta=\pm\delta$ 下错误宣布等效的概率仍受保护。若最终 RCI 很宽，同时包含 0 与 $\delta$ 或 $-\delta$，则应拒绝等效。

Jennison & Turnbull (1993b) 比较了两种方法：第二种的最大样本量较大，$\theta=0$ 下期望样本量也略大，但在 $\theta=\pm\delta$ 下期望样本量明显更低。他们还讨论了组规模不等时用错误消耗函数，以及用滋扰参数的新估计自适应更新组规模的近似程序。

### 交互演示：图 10.3　单侧导出检验的停止区域

```html
<div class="viz" data-viz>
  <div class="viz-head">
    <p class="viz-title">图 10.3　单侧对称导出检验的停止区域（K=5，Pocock 母检验，α=β=0.025）</p>
    <p class="viz-sub">纵轴为 Z 值。上方红线为拒绝 $H_0$ 的边界 $c_k$；下方蓝线为接受 $H_0$ 的边界 $\delta\sqrt{\mathcal I_k}-c_k$。两条线之间为继续区。滑动 Z 值并选择阶段，观察决策。</p>
  </div>
  <div class="viz-body">
    <div class="viz-controls">
      <div class="ctl">
        <label for="v103-k">分析阶段 k</label>
        <select id="v103-k">
          <option value="1">k = 1</option>
          <option value="2">k = 2</option>
          <option value="3">k = 3</option>
          <option value="4">k = 4</option>
          <option value="5" selected>k = 5</option>
        </select>
      </div>
      <div class="ctl">
        <label for="v103-z">观测 Z <output id="v103-z-out">1.50</output></label>
        <input type="range" id="v103-z" min="-2" max="4" step="0.05" value="1.5">
      </div>
    </div>
    <div id="v103-chart"></div>
    <div class="viz-readout" id="v103-readout"></div>
    <div class="viz-legend">
      <span class="item"><span class="swatch" style="background:var(--series-1)"></span>拒绝 $H_0$ 边界</span>
      <span class="item"><span class="swatch" style="background:var(--series-2)"></span>接受 $H_0$ 边界</span>
      <span class="item"><span class="swatch" style="background:var(--series-3)"></span>当前观测</span>
    </div>
  </div>
</div>
<script>
(function () {
  function init() {
    var host = document.getElementById("v103-chart");
    if (!host || !window.Sequential) return;
    var S = window.Sequential;
    var sel = document.getElementById("v103-k");
    var zIn = document.getElementById("v103-z");
    var zOut = document.getElementById("v103-z-out");
    var read = document.getElementById("v103-readout");
    var c = 2.413, K = 5;
    var lower = [];
    for (var k = 1; k <= K; k++) lower.push(c * (2 * Math.sqrt(k / K) - 1));
    var upper = [];
    for (var j = 1; j <= K; j++) upper.push(c);

    function draw() {
      host.innerHTML = "";
      var k = +sel.value, z = +zIn.value;
      zOut.textContent = z.toFixed(2);
      var chart = new S.Chart(host, {
        height: 340,
        margin: { top: 18, right: 24, bottom: 48, left: 64 },
        xLabel: "分析阶段 k",
        yLabel: "Z 值",
        xDomain: [0.8, 5.2], yDomain: [-1.2, 3.2],
        xTicks: 5, yTicks: 6,
        xFormat: function (v) { return v.toFixed(0); },
        yFormat: function (v) { return v.toFixed(1); }
      });
      chart.setScales([0.8, 5.2], [-1.2, 3.2]).axes();
      var up = [], lo = [];
      for (var i = 1; i <= K; i++) { up.push([i, upper[i - 1]]); lo.push([i, lower[i - 1]]); }
      chart.band(up, lo, { color: "var(--series-2)", opacity: 0.10 });
      chart.line(up, { color: "var(--series-1)", width: 2.4 });
      chart.line(lo, { color: "var(--series-2)", width: 2.4 });
      chart.vline(k, { color: "var(--muted)", dash: "4 4" });
      chart.dots([[k, z]], { color: "var(--series-3)", r: 6 });
      var dec, cls;
      if (z > upper[k - 1]) { dec = "拒绝 $H_0$"; cls = "拒绝"; }
      else if (z < lower[k - 1]) { dec = "接受 $H_0$"; cls = "接受"; }
      else { dec = "继续"; cls = "继续"; }
      read.innerHTML = "<p><b>k=" + k + "，Z=" + z.toFixed(2) + "：</b>" +
        "上界 " + upper[k - 1].toFixed(3) + "，下界 " + lower[k - 1].toFixed(3) +
        "，决策为 <b>" + cls + "</b>。" +
        (k === K ? " 在 K=5 时两条边界重合，继续区消失。" : "") + "</p>";
    }
    sel.addEventListener("change", draw);
    zIn.addEventListener("input", draw);
    draw();
  }
  (window.__viz = window.__viz || []).push(init);
})();
</script>
```

> **读图提示：** 在早期，接受边界可以低到负值，说明“数据很不利时也可以提前接受 $H_0$”；到 $K=5$，上下边界重合于 $c=2.413$，不再有“继续”区域。这个重合不是巧合：它正是 $\mathcal I_K=4c_K^2(2\alpha)/\delta^2$ 的设计结果。

---

## 10.4 重复 P 值

与 RCI 类似，可以定义**重复 P 值**。在第 $k$ 次分析，对 $H_0:\theta=\theta_0$ 的双侧重复 P 值为

\[
P_k=\min\{\alpha:\ \theta_0\notin I_k(\alpha)\},
\]

其中 $I_k(\alpha)$ 是当前的 $(1-\alpha)$ 水平 RCI。换言之，$P_k$ 是使第 $k$ 个 $(1-\alpha)$ RCI 恰好以 $\theta_0$ 为端点的那个 $\alpha$。

这个构造保证：对任意 $p\in(0,1)$，在 $H_0$ 下**曾经**看到不大于 $p$ 的重复 P 值的总概率不超过 $p$；如果所有重复 P 值都能被观测到，则恰好等于 $p$。因此，重复 P 值可以按通常 P 值的方式解释，同时又对多次查看提供了保护。

但要注意：

- **不要**把重复 P 值与第 9.4 节的分阶段 P 值混为一谈。分阶段 P 值只在按严格停止规则终止时计算一次；重复 P 值是在每一次分析都能计算的，并且已经内含“多次查看”的调整。
- 重复 P 值的“小”并不等于“在某一次分析中拒绝 $H_0$ 的 $\mathrm{I}$ 类错误率为 $P_k$”；它的保证是**整个序列**的。

> **教学补充：** 若母检验是 Pocock 或 OBF，重复 P 值没有简单的正态尾概率闭式；它要通过求解 $c_k(\alpha)=|Z_k|$ 得到。不同 $\alpha$ 对应不同的临界值曲线，因此重复 P 值不是把 $Z_k$ 直接代入 $\Phi$ 的结果。

---

## 10.5 讨论

原书对 RCI 的总结可以概括为以下几点。

**第一，RCI 是频率学派的数据汇总，但具有监查所需的灵活性。** 它不要求停止规则被严格执行，也不要求分析次数预先固定（用错误消耗时）。

**第二，关于“RCI 太宽”的批评。** Koepcke (1989) 等人认为 RCI 比第 9 章终止时的置信区间宽。原书的回应是：

- 若试验一直持续到 $K$，OBF 型 RCI 只比固定样本区间略宽；
- 若提前停止，说明当时的 RCI 已经足够精确，能够传递作出该决定所需的信息；
- 在没有被严格遵循的停止规则时，本来就不应使用第 9 章的方法构造终止区间。

**第三，RCI 的适用范围很广。** 正态、二元、生存、多元响应都可以计算，必要时可纳入协变量；组规模不等或不可预测时，可以建立在错误消耗母检验上。

**第四，RCI 与正式检验的关系。** RCI 既可以作为非正式停止规则的基础，也可以作为正式停止规则的基础。作为正式规则时，灵活性带来一点保守，但只要母检验选得合适，导出检验在期望样本量意义上仍然高效。即使正式检验已经给出决策、试验出于某种原因继续，RCI 仍可继续使用。

**第五，母检验的选择要服务于用途。** 如果希望每次分析都有可比精度，选 Pocock；如果更关心最终结论的精度、并接受早期较宽，选 OBF；如果组规模不可预测，选错误消耗。

原书还列出许多扩展：生存数据的中位生存时间 RCI、风险比 RCI、Mantel–Haenszel 对数比值比 RCI、加速失效时间模型、二项数据的精确 RCI、重复测量数据的 Hodges–Lehmann RCI，以及自适应设计中的 RCI（第 23 章）。这些说明 RCI 不是一个孤立的技巧，而是“同时覆盖”这一思想在不同模型中的实现。

---

## 案例：用 OBF 型 RCI 监查一项降压试验（教学构造）

> **数据说明：** 本案例的数值由本章 R 脚本按原书公式计算；试验情景与观测路径为教学构造，不是原书数据。

### 设计

某两臂平行试验比较新药与安慰剂对收缩压的降低作用。假设响应服从正态分布，公共标准差 $\sigma=9$ mmHg，临床相关差异 $\delta=5$ mmHg。计划 $K=5$ 次等距分析，双侧 $\alpha=0.05$，母检验为 O'Brien–Fleming。要求最终 RCI 的宽度不超过 $\delta$。

由最终宽度条件，

\[
m=\frac{8\sigma^2c_K^2(\alpha)}{K\delta^2}
=\frac{8\times81\times2.040^2}{5\times25}
=21.57.
\]

取每臂每阶段 $m=22$，总样本量每臂 $110$，两臂共 $220$。实际

\[
\mathcal I_K=\frac{mK}{2\sigma^2}=\frac{110}{162}=0.6790,
\]

最终 RCI 的半宽为 $2.040/\sqrt{0.6790}=2.476$，宽度 $4.951$，略小于 5。

### 观测路径

假设五次分析的 $Z$ 值为

\[
(Z_1,\ldots,Z_5)=(0.8,\ 1.4,\ 1.9,\ 2.5,\ 2.8).
\]

OBF 边界为 $(4.562,3.226,2.634,2.281,2.040)$。前三次均未越过；第四次 $Z_4=2.5>2.281$，越过上边界，停止并拒绝 $H_0$。

各阶段的 RCI 如下（$\hat\theta^{(k)}=Z_k/\sqrt{\mathcal I_k}$，半宽 $=c_k/\sqrt{\mathcal I_k}$）：

| $k$ | $\mathcal I_k$ | $\hat\theta^{(k)}$ | 95% RCI | 边界 $c_k$ | 决策 |
|---:|---:|---:|---|---:|---|
| 1 | 0.1358 | 2.171 | (−10.209, 14.550) | 4.562 | 继续 |
| 2 | 0.2716 | 2.686 | (−3.504, 8.876) | 3.226 | 继续 |
| 3 | 0.4074 | 2.977 | (−1.150, 7.103) | 2.634 | 继续 |
| 4 | 0.5432 | 3.392 | (0.297, 6.487) | 2.281 | **拒绝** |
| 5 | 0.6790 | 3.398 | (0.922, 5.874) | 2.040 | （未到达） |

第四次的 RCI 已经排除 0，与“越过上边界”一致。注意第一次的区间极宽（−10.2 到 14.6），这正是 OBF 型 RCI 的早期特征；它诚实地反映了当时信息量很小。若把第一次的“点估计 2.171”单独拿出来报告，会严重高估精度；RCI 自动阻止了这种过度解读。

### 如果改看单侧导出检验

若研究目标改为单侧 $H_0:\theta\le0$ 对 $\theta>0$，取 $\alpha=\beta=0.025$、Pocock 母检验、同样的 $\sigma=9$、$\delta=5$：

\[
\mathcal I_K=\frac{4c_K^2(2\alpha)}{\delta^2}
=\frac{4\times2.413^2}{25}=0.9316,
\]

\[
m=\frac{2\sigma^2\mathcal I_K}{K}
=\frac{2\times81\times0.9316}{5}=30.18,
\]

取每臂每阶段 $31$，总样本每臂 $155$。实际 $\mathcal I_K=0.9568$，最终 RCI 宽度 $4.934$。停止边界为：

| $k$ | 拒绝若 $Z>$ | 接受若 $Z<$ |
|---:|---:|---:|
| 1 | 2.413 | −0.226 |
| 2 | 2.413 | 0.680 |
| 3 | 2.413 | 1.375 |
| 4 | 2.413 | 1.961 |
| 5 | 2.413 | 2.478 |

在 $K=5$ 时，由于 $m$ 取整，上界 2.478 略高于拒绝界 2.413，出现一个很小的“两者都允许”的重叠区；按规则应选择拒绝。若观测路径仍是 $(0.8,1.4,1.9,2.5,2.8)$，第四次 $Z_4=2.5>2.413$，会提前拒绝 $H_0$。

> **教学补充：** 这个案例展示了 RCI 设计的两条主线：双侧监查用最终宽度条件控制最终宽度；单侧导出检验用单侧设计条件把最终半宽压到 $\delta/2$，从而保证 $K$ 阶段能作出决定。两者的样本量不同，因为错误率结构与边界形状不同。

---

## 练习

<div class="exercise">
<div class="ex-num">练习 10.1　两次查看的朴素覆盖率</div>
<p>设每个阶段信息量相等，$K=2$。用二元正态计算两个朴素 95% 区间同时覆盖 $\theta$ 的概率，并解释为什么它低于 0.95。原书表 10.1 给的是 0.92。</p>
<details><summary>展开答案</summary>
<div><p>$Z_1,Z_2$ 的相关系数为 $\sqrt{\mathcal I_1/\mathcal I_2}=1/\sqrt2$。所求为 $P(|Z_1|<1.96,|Z_2|<1.96)$。用二元正态积分得约 0.917，即 0.92。若两个事件独立，概率会是 $0.95^2=0.9025$；实际相关使概率略高，但仍低于 0.95。原因是两个区间共享同一批早期数据，事件高度正相关，但“同时包含”仍比“单次包含”更严格。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 10.2　停止时间性质</div>
<p>证明：若 (10.1) 成立，则对任意取值于 $\{1,\ldots,K\}$ 的停止时间 $\tau$，(10.2) 成立。等号一定成立吗？</p>
<details><summary>展开答案</summary>
<div><p>对每个样本路径，若 $\theta\in I_k$ 对所有 $k$ 成立，则 $\tau$ 取某个 $k$ 时必有 $\theta\in I_\tau$。故 $\{\theta\in I_k\ \forall k\}\subset\{\theta\in I_\tau\}$，取概率得 $\Pr\{\theta\in I_\tau\}\ge\Pr\{\theta\in I_k\ \forall k\}=1-\alpha$。等号不一定成立：若某些路径上 $\theta$ 只被 $I_\tau$ 覆盖、而未被所有 $I_k$ 覆盖，则左边更大。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 10.3　从检验到区间</div>
<p>由 (10.4) 推导 (10.5)。说明当 $\mathcal I_k$ 依赖 $\theta$ 时，为什么不能直接得到显式区间。</p>
<details><summary>展开答案</summary>
<div><p>$|Z_k(\theta_0)|<c_k$ 等价于 $-c_k<Z_k-\theta_0\sqrt{\mathcal I_k}<c_k$，即 $(Z_k-c_k)/\sqrt{\mathcal I_k}<\theta_0<(Z_k+c_k)/\sqrt{\mathcal I_k}$。当 $\mathcal I_k$ 依赖 $\theta$ 时，$\sqrt{\mathcal I_k}$ 中也含 $\theta_0$，不等式不再是 $\theta_0$ 的线性区间；需要数值求解，且集合可能不是区间。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 10.4　宽度比与样本量代价</div>
<p>$K=5$、$\alpha=0.05$。分别计算 Pocock 与 OBF 母检验的最终宽度比，以及相对固定样本的样本量膨胀。用表 10.2 核对。</p>
<details><summary>展开答案</summary>
<div><p>Pocock：$c_5=2.413$，宽度比 $2.413/1.96=1.231$，样本量比 $1.231^2=1.516$。OBF：$c_5=2.040$，宽度比 $1.041$，样本量比 $1.084$。即 Pocock 需要多约 52% 的样本，OBF 只需多约 8.4%。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 10.5　为什么 OBF 的 RCI 早期宽</div>
<p>用 OBF 临界值 $c_k=C_B(K,\alpha)\sqrt{K/k}$ 解释：为什么 $k$ 越小，RCI 宽度比越大？这种设计在什么情况下更可取？</p>
<details><summary>展开答案</summary>
<div><p>$c_k$ 与 $\sqrt{K/k}$ 成正比，$k$ 小时 $c_k$ 大，故宽度比大。早期信息少、模型假设未验证，宽区间更诚实；后期 $c_k$ 接近 $z_{\alpha/2}$，最终区间几乎与固定样本相同，便于解释。若希望每次分析都有同等精度，应选 Pocock。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 10.6　单侧对称检验的置信水平</div>
<p>为什么单侧对称导出检验要用 $(1-2\alpha)$ 的 RCI，而不是 $(1-\alpha)$？若误用 $(1-\alpha)$，$\mathrm{I}$ 类错误率会变成多少？</p>
<details><summary>展开答案</summary>
<div><p>因为检验在两个尾部都要控制：在 $\theta=0$ 处拒绝（上尾）与在 $\theta=\delta$ 处接受（下尾）各允许 $\alpha$。用 $(1-2\alpha)$ RCI 时，由 (10.8) 每尾错误率为 $\alpha$。若用 $(1-\alpha)$ RCI，每尾约为 $\alpha/2$，看似更保守，但设计的 $\mathcal I_K=4c_K^2(2\alpha)/\delta^2$ 与停止规则不再匹配；若仍按原规则，实际错误率会低于标称（保守），但功效与样本量计算全部改变。正确说法是：对称导出检验的构造要求 $1-2\alpha$。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 10.7　最终宽度的设计方程</div>
<p>证明设计方程使 $K$ 阶段的 RCI 宽度恰好为 $\delta$。若实际入组比计划多 10%，最终宽度是多少？此时若同时出现“拒绝”和“接受”的条件，应如何决策？</p>
<details><summary>展开答案</summary>
<div><p>宽度 $=2c_K(2\alpha)/\sqrt{\mathcal I_K}$。代入 $\mathcal I_K=4c_K^2/\delta^2$ 得 $2c_K/(2c_K/\delta)=\delta$。若信息量多 10%，宽度变为 $\delta/\sqrt{1.1}=0.953\delta$，可能同时满足 $\underline\theta_K>0$ 与 $\overline\theta_K<\delta$；应拒绝 $H_0$ 以最大化功效，同时 $\mathrm{I}$ 类错误仍受控。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 10.8　保守性与非约束性无效边界</div>
<p>解释为什么表 10.3 中导出检验的 $\mathrm{I}$ 类错误率是 0.0227，而不是 0.025。用“先接受后拒绝”的样本路径说明。</p>
<details><summary>展开答案</summary>
<div><p>若某条路径在较早阶段已满足 $\overline\theta_{k'}<\delta$，检验会先接受 $H_0$ 并停止；它不会再走到较晚阶段去拒绝 $H_0$。因此，按“只看是否越过上边界”计算的 $\mathrm{I}$ 类错误中，有一部分路径被无效边界截断，实际错误率低于 $\alpha$。这与非约束性无效边界下计算 $\mathrm{I}$ 类错误时把越过无效边界的路径算入的做法完全对应。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 10.9　非对称样本量</div>
<p>用 (10.16) 计算 $K=5$、$\alpha=0.025$、$\beta=0.1$、$\sigma=1$、$\delta=1$、$c_K(2\alpha)=2.114$、$c_K(2\beta)=1.414$ 时每臂总样本量。与固定样本比较。</p>
<details><summary>展开答案</summary>
<div><p>$mK=2(2.114+1.414)^2/1=2\times12.445=24.89$，取每臂 25。按同一 $mK=2(c_\alpha+c_\beta)^2\sigma^2/\delta^2$ 口径，固定样本为 $2(1.96+1.2816)^2=21.02$，取每臂 22。比值 $24.89/21.02=1.184$，与表 10.4 的 $R=1.18$ 一致。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 10.10　等效性检验</div>
<p>为什么等效性检验的第一种 RCI 方法用 $(1-2\beta)$ 而不是 $(1-\alpha)$？它控制的是哪个错误？</p>
<details><summary>展开答案</summary>
<div><p>它控制的是在 $\theta=\pm\delta$ 处错误宣布等效的概率 $\beta$。$(1-2\beta)$ RCI 的两个尾部各对应 $\beta$：上端低于 $\delta$ 或下端高于 $-\delta$ 的概率各为 $\beta$，从而当区间完全落在 $(-\delta,\delta)$ 内时，错误宣布等效的概率不超过 $\beta$。$\alpha$ 控制的是 $\theta=0$ 时不宣布等效的概率，需要另外通过样本量/信息量满足 (10.18)。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 10.11　重复 P 值 vs 分阶段 P 值</div>
<p>某试验在第二次分析停止，$Z_2=2.6$。为什么不能把第 9 章的分阶段 P 值直接当作“重复 P 值”报告？重复 P 值的保证是什么？</p>
<details><summary>展开答案</summary>
<div><p>分阶段 P 值是在“按既定停止规则终止”的条件下计算的一次性显著性水平；它依赖停止规则，且没有对“如果继续看会怎样”的路径做联合控制。重复 P 值定义为 $P_k=\min\{\alpha:\theta_0\notin I_k(\alpha)\}$，其保证是：在 $H_0$ 下，整个序列中曾经出现不大于 $p$ 的重复 P 值的概率不超过 $p$。两者的样本空间与调整方式不同，不能混用。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 10.12　交集与空区间</div>
<p>若把 $I_k$ 换成 $I_1\cap\cdots\cap I_k$，覆盖性质是否仍成立？原书为什么仍推荐原始序列？</p>
<details><summary>展开答案</summary>
<div><p>仍成立：交集只会变小，若原始所有区间都包含 $\theta$，交集也包含 $\theta$。但交集不再是第 $k$ 阶段充分统计量的函数，且可能为空；原始序列在每个阶段都是充分统计量的函数，解释更自然，也避免空区间。原书因此推荐 (10.4)。</p></div>
</details>
</div>

---

## 英汉术语

| 中文 | English | 说明 |
|---|---|---|
| 重复置信区间 | repeated confidence interval (RCI) | 一列同时覆盖的区间 |
| 同时覆盖率 | simultaneous coverage probability | (10.1) 的左侧 |
| 停止时间 | stopping time | 取值于 $\{1,\ldots,K\}$ 的随机变量 $\tau$ |
| 母检验 | parent test | 用于反演 RCI 的成组序贯检验 |
| 导出检验 | derived test | 由 RCI 构造的检验 |
| 反演 | inversion | 由检验的接受域构造置信集 |
| 对偶性 | duality | 置信集与假设检验的对应 |
| 未调整区间 | unadjusted interval | 固定样本的朴素区间 |
| 宽度比 | width ratio | $c_k(\alpha)/z_{\alpha/2}$ |
| 内楔 | inner wedge | 支持 $H_0$ 的提前停止区 |
| 下置信序列 | lower confidence sequence | (10.12) |
| 上置信序列 | upper confidence sequence | (10.13) |
| 等效性检验 | equivalence test | (10.17)–(10.18) |
| 重复 P 值 | repeated P-value | $P_k=\min\{\alpha:\theta_0\notin I_k(\alpha)\}$ |
| 非约束性无效边界 | non-binding futility boundary | 计算 $\mathrm{I}$ 类错误时仍计入越过它的路径 |
| 期望信息量 | expected information | $E_\theta(\mathcal I_T)$ |
| 信息比 | information ratio | $R=\mathcal I_K/\mathcal I_{f,1}$ |
| 固定样本信息量 | fixed sample information | $\mathcal I_{f,1}$ |
| 过度解读 | over-interpretation | 忽略可选抽样偏倚 |
| 可选抽样偏倚 | optional sampling bias | 因反复查看而选择极端结果 |
| 数据安全监查委员会 | Data and Safety Monitoring Board (DSMB) | 期中监查主体 |
| 置信序列 | confidence sequence | Robbins (1970) 的无限序列 |
| 生物等效性 | bioequivalence | 等效性检验的典型应用 |
| 最小包含区间 | smallest containing interval | 处理非区间置信集 |

---

## 易错点

1. **把 RCI 当成“每次分析都算一个 95% 固定样本区间”。** RCI 的临界值来自母检验，通常大于 $z_{\alpha/2}$；它的覆盖率是同时覆盖，不是单次覆盖。
2. **以为 RCI 需要事先规定停止规则。** 恰恰相反，RCI 的优点是不依赖停止规则；只有“导出检验”才把 RCI 与正式停止规则结合。
3. **把 $(1-\alpha)$ RCI 直接用于单侧对称导出检验。** 对称情形需要 $(1-2\alpha)$，因为两个尾部各要控制 $\alpha$。
4. **把 $c_k(\alpha)$ 与 $c_k(2\alpha)$ 混用。** 单侧导出检验的拒绝边界来自 $\mathrm{I}$ 类错误为 $2\alpha$ 的双侧检验；漏掉因子 2 会得到错误的样本量和错误率。
5. **忘记 $\mathcal I_K=4c_K^2(2\alpha)/\delta^2$ 是“保证终止”的条件。** 若信息量不足，最终 RCI 可能同时包含 0 与 $\delta$，无法作出决定。
6. **在“两个决定都允许”时随意选择。** 若最终 RCI 比计划窄，应拒绝 $H_0$ 以最大化功效；若比计划宽且同时包含 0 与 $\delta$，应接受 $H_0$ 以保护 $\mathrm{I}$ 类错误。
7. **把导出检验的保守性当成错误。** 0.0227 < 0.025 是设计使然：无效边界截断了一部分会犯错的路径；这与非约束性无效边界的计算方式一致。
8. **把重复 P 值当成第 9 章的分阶段 P 值。** 前者对整个 RCI 序列作联合控制，后者只在终止时计算一次。
9. **以为 $\mathcal I_k$ 总是不依赖 $\theta$。** 二分类、生存数据中信息量常依赖 $\theta$；此时 (10.5)–(10.6) 只是近似，需要把 $\mathcal I_k$ 取在 $\hat\theta^{(k)}$ 处，或数值反演。
10. **把交集区间当成更好的 RCI。** 交集虽仍覆盖，但不再是充分统计量的函数，且可能为空；原书推荐原始序列。
11. **忽略 OBF 型 RCI 的早期宽度。** 早期宽不是缺陷，而是对“信息少、模型假设未验证”的诚实反映；若只报告点估计，会制造虚假精度。
12. **在等效性检验中用 $(1-\alpha)$ RCI 控制 $\beta$。** 应使用 $(1-2\beta)$ RCI；$\alpha$ 与 $\beta$ 的角色在等效性检验中与普通优效性检验不同。
13. **把表 10.3/10.4 的 $E_1,E_2,E_3$ 当成样本量。** 它们是终止时期望信息量占固定样本信息量的百分比；样本量还要乘 $2\sigma^2$ 等换算因子。
14. **在信息量偏离计划时仍套用固定样本量公式。** 实际 $\mathcal I_K$ 可能高于或低于计划；决策规则要按“两者都允许”或“都不允许”的情形处理。
15. **把 RCI 的“同时覆盖”误写成“每次分析的 $\mathrm{I}$ 类错误都是 $\alpha$”。** 同时覆盖是联合事件；单次分析的错误率可以更低或更高，取决于母检验与阶段。

---

## 原书问题记录

| # | 位置 | 问题 | 处理 |
|---:|---|---|---|
| 1 | 译本 §10.3.1（印刷页 215，PDF 240） | 停止规则中的上下划线在 OCR/排版中容易丢失；若只看译文，可能把“$\underline\theta_k>\theta_0+\delta$ 或 $\overline\theta_k<\theta_0-\delta$”误读成“点估计越界”。 | 已回查英文 PDF：规则要求整个 RCI 位于 $(\theta_0-\delta,\theta_0+\delta)$ 之外；讲义按上下端点写出。 |
| 2 | 原书表 10.4 标题与脚注（印刷页 220，PDF 245） | 标题中的“$(\beta.\delta)$”是 OCR 噪声，不是有效公式；脚注 $E_1$ 的平均定义也被拆行。 | 讲义按正文与表 10.3 的脚注重建 $E_1,E_2,E_3$ 定义；数值用本章 R 脚本复算。 |
| 3 | 原书表 10.3 OBF 行（印刷页 217，PDF 242） | 书中 $E_2=86.3$，本讲递推得 86.2；其余 $R$、错误率、$E_1$、$E_3$ 均一致。 | 差异 0.1 来自数值积分与四舍五入；讲义保留书中 86.3，复现记录写 86.2。 |
| 4 | 原书表 10.1（印刷页 210，PDF 235） | 表中覆盖率保留两位小数；精确值约为 0.917、0.893、0.874、0.858、0.807、0.752、0.680。 | 讲义引用书中两位小数，并在 R 复现中给出三位小数；无实质差异。 |

---

## 复习清单

- [ ] 我能写出 RCI 的定义 (10.1) 与停止时间性质 (10.2)。
- [ ] 我能解释 RCI 与第 9 章终止区间在“是否依赖停止规则”上的区别。
- [ ] 我能由母检验反演写出 (10.3)–(10.6)。
- [ ] 我能说明 $\mathcal I_k$ 依赖 $\theta$ 时的困难与最小包含区间。
- [ ] 我能复述表 10.1 的覆盖率并解释其随 $K$ 下降。
- [ ] 我能写出正态均值差的 RCI (10.9) 与宽度比。
- [ ] 我能复述表 10.2 中 Pocock 与 OBF 的宽度模式。
- [ ] 我能由最终宽度要求推出 $m=8\sigma^2c_K^2/(K\delta^2)$。
- [ ] 我能解释 8.4% 样本量代价的来源。
- [ ] 我能写出双侧导出检验的两种构造。
- [ ] 我能证明第二种双侧构造在 $\theta_0+\delta$ 处的功效。
- [ ] 我能写出单侧对称停止规则 (10.10)。
- [ ] 我能解释为什么单侧对称检验用 $(1-2\alpha)$ RCI。
- [ ] 我能推出 $\mathcal I_K=4c_K^2(2\alpha)/\delta^2$。
- [ ] 我能说明导出检验保守的原因，并联系非约束性无效边界。
- [ ] 我能写出下、上置信序列 (10.12)–(10.15)。
- [ ] 我能用 (10.16) 计算非对称设计的样本量。
- [ ] 我能说明等效性检验的两种 RCI 方法。
- [ ] 我能定义重复 P 值并说明其频率学派保证。
- [ ] 我能区分重复 P 值与分阶段 P 值。
- [ ] 我能解释“两个决定都允许”时如何选择。
- [ ] 我能说出 RCI 的主要扩展与适用限制。

> **下一讲**：[第 11 章　随机截断](11-stochastic-curtailment.html) —— RCI 解决了“反复查看后如何报告区间”，但没有回答“能不能在数据不利时提前认输”。第 11 章讨论随机截断、条件功效与预测功效，以及如何用未来结局的概率定义非约束性无效边界。
