# 第 14 章　贝叶斯动态借用信息与监管考量

> 贝叶斯推断把先验与当前数据合成后验；如果先验来自历史试验/RWD，后验就是「先验与当前的加权平均」。这既可能提高效率，也可能把历史偏倚带进确证性结论。**贝叶斯动态借用（BDB）**的核心不是「借不借」，而是**借多少**：先验与当前数据越相似（drift 越小），借得越多；越不相似，借得越少，推断越接近仅用当前数据的频率学派结果。
>
> 作者：George Chu、Hengrui Sun（印刷 237–247；原书小节编号为 13.1–13.3，章号却是 14；本讲按原书编号记录并注明）。
>
> **读法提醒**：本章是概念与监管案例章，没有表格/图，也没有给出 power prior/MAP 的完整公式或案例数值细节。第 14 讲的公式 14.1–14.4、图 14.1–14.3 是**教学补充**，不是原书内容；案例数字按原文转录，引用前查 FDA 原始审评文件。监管案例与指南日期具有时效性。
>
> **作者身份说明**：Hengrui Sun 是 FDA 雇员；原书声明其观点不代表 FDA 政策或官方立场。本讲对监管案例的转述只作学习，不构成监管建议。

## 学习目标

学完这一讲，你应该能：

1. 写出贝叶斯后验的构成（先验 × 似然），并解释它与频率学派「仅用当前数据」的差别；
2. 说出 BDB 的 drift 逻辑：drift 小 → 借得多；drift 大 → 借得少；
3. 说出为什么先验可能带来偏倚和 Ⅰ 类错误膨胀；
4. 复述 BDB 的历史脉络：Pocock 随机偏倚方差、Ibrahim–Chen power prior、modified power prior、commensurate prior、adaptive power prior、robust MAP；
5. 说出单历史数据集（Thompson conditional power prior）与多历史数据集（贝叶斯层次/MAP）的差别；
6. 说出可交换性（exchangeability）与条件可交换性；
7. 说出 Wang 的 PS + power parameter 思路及其三个局限；
8. 说出 Liu 的 PS + MAP 先验如何缩小先验有效样本量；
9. 说出 BDB 的三项优势与四项局限；
10. 复述 Cyberonics VNS 案例（30 例 4–11 岁、四项上市前研究 + PMS、层次模型、扩大适应证）；
11. 复述 Orsiro 案例（BIOFLOW-V vs Xience、12 个月 TLF、BIOFLOW-II/IV、双组借用）；
12. 复述 REBYOTA 案例（Ⅲ 期 + Ⅱ 期、99.1% 后验、FDA 可交换性）；
13. 复述 COMIRNATY 与 BENLYSTA 案例的关键数字与监管角色；
14. 说出医疗器械、儿科外推、罕见病三个应用领域；
15. 说出「结局一致性」与「基线 PS 相似性」两条借用强度路径；
16. 说出模拟应评估的四个运行特性与场景维度；
17. 说出 ESS/ESSS/ECSS 的用途与 ESS 的局限；
18. 说出 ICH E9(R1) 五属性与贝叶斯方案应记录的要素；
19. 说出透明性、预先设定、敏感性分析、重新评估假定四条最佳实践；
20. 对一项 BDB 设计提出至少十项复核问题。

## 先修检查

| 概念 | 一句话回顾 | 本讲用在哪里 |
|---|---|---|
| 先验 / 似然 / 后验 | 贝叶斯定理的三件套 | 13.1 |
| 贝叶斯层次模型 | 研究内/研究间参数分层 | 13.1 |
| power prior | 用 $a_0$ 对历史似然打折 | 13.1 |
| MAP 先验 | 元分析预测先验 | 13.1 |
| 稳健 MAP | MAP 与模糊分布混合 | 13.1 |
| 可交换性 | 研究间参数可视为同分布 | 13.1 |
| 倾向评分 | 基线协变量相似性 | 13.1 |
| Ⅰ 类错误 / 效能 / 偏倚 / MSE | 运行特性 | 13.3.2 |
| ESS | 先验等价样本量 | 13.3.2 |
| 估计目标 | 治疗、人群、变量、伴随事件、汇总 | 13.3.2 |
| ICH E9(R1) | 估计目标附录 | 13.3.2 |
| 儿科外推 | 用成人数据支持儿科 | 13.3.1 |
| 罕见病 | 美国 <200,000 人 | 13.3.1 |
| 外部对照 | 自然史/历史对照 | 13.3.1 |
| 监管指南 | FDA 器械贝叶斯指南等 | 13.2–13.3 |

## 引言：为什么贝叶斯动态借用重新流行

近年来 RWD 来源（登记库、EHR、理赔数据）快速增加，历史研究数据集也更易获取；研究者和监管机构希望利用所有可得信息加速开发与决策（印刷 237）。贝叶斯推断的吸引力：

- 灵活校准不确定性、处理数据异质性；
- 随时间更新的内在过程适合综合多个数据源；
- 后验分布由**先验**与**当前似然**通过贝叶斯定理组合。

与频率学派仅用当前研究不同，贝叶斯推断本质上是**先验与当前的加权平均**，因此可能被先验严重影响；在确证性试验中，如果先验与当前数据不完全相似，会引发**偏倚与 Ⅰ 类错误膨胀**的担忧（印刷 237）。

**BDB 的解法**：不是无条件借，而是**学习借多少**：

- drift（先验与当前数据的漂移/不一致）越小 → 借得越多；
- drift 越大 → 借得越少，推断更依赖当前数据，接近频率学派；
- 方法包括贝叶斯层次模型、动态 power prior 等。

> **一句话**：BDB 是「带自适应折扣的外部信息借用」。折扣的依据是相似性；相似性必须可度量、可预设、可模拟。

实施挑战（印刷 237–238）：选择合适外部数据集、数据异质性、先验与当前数据冲突。BDB 在高度未满足临床需求且难以做大规模试验的领域尤其有吸引力，如罕见病、用器械治疗 HFpEF；监管对「减轻患者负担、提高确证性试验效率」持开放态度。FDA 已认可贝叶斯统计在医疗器械试验中的价值并发布指南（印刷 238）。

## 13.1　贝叶斯动态借用概述（原书编号；章号 14）

### 13.1.1　从 Pocock 到 power prior、MAP 与稳健 MAP

BDB 概念已有数十年历史（印刷 238）：

- **Pocock（1976）** 最早提出贝叶斯方法把历史对照与新 RCT 对照合并；用零均值、预设方差的随机变量刻画历史偏倚——方差越大，越不信任历史，借用越少。
- **Ibrahim & Chen（2000）** 提出 **power prior**：对历史似然取幂 $a_0$，$0\le a_0\le1$，控制借用程度。
- 后续：**modified power prior**、**commensurate prior**、**adaptive power prior（经验贝叶斯）**。
- **Schmidli 等（2014）** 提出 **robust meta-analytic-predictive (MAP) prior**：MAP 先验与一个模糊（vague）分布混合，以应对历史与当前之间的偏移。

教学上，贝叶斯后验可写为：

\[
\pi(\theta\mid D)\propto L(\theta\mid D)\pi(\theta)
\tag{14.1}
\]

power prior 的教学形式：

\[
\pi(\theta\mid D_0,a_0)\propto L(\theta\mid D_0)^{a_0}\pi_0(\theta),\qquad 0\le a_0\le1
\tag{14.2}
\]

$a_0=0$：历史似然被完全折扣，等于不借用；$a_0=1$：历史似然全权重；中间值：部分借用。实际 BDB 会让 $a_0$ 随先验/当前相似性自适应，而不是手调。

**稳健 MAP 的教学形式**：

\[
\pi_{\mathrm{robust}}(\theta)=(1-\epsilon)\pi_{\mathrm{MAP}}(\theta)+\epsilon\pi_{\mathrm{vague}}(\theta)
\tag{14.3}
\]

当历史与当前冲突时，混合中的 vague 成分提供「逃生通道」，避免 MAP 过度自信；$\epsilon$ 是先验对冲突的容忍度/混合权重。书里只说「MAP 与 vague 分布混合」，没有给 $\epsilon$ 的细节。

```html
<div class="viz" data-viz id="viz-14-drift">
  <div class="viz-head">
    <p class="viz-title">图 14.1（本讲）　漂移与借用量：越相似，借得越多</p>
    <p class="viz-sub">对应原书 13.1 的 drift 逻辑（印刷 237–238）。拖动 drift（0=完全相似，1=完全不同）与最大借用权重，看先验在推断中的有效权重。曲线是教学近似，不是任何具体 BDB 方法的公式。</p>
  </div>
  <div class="viz-body">
    <div class="viz-controls">
      <div class="ctl">
        <label for="v14-drift">drift（先验与当前的不一致）：<span id="v14-drift-val">0.40</span></label>
        <input id="v14-drift" type="range" min="0" max="1" step="0.01" value="0.4">
      </div>
      <div class="ctl">
        <label for="v14-wmax">最大借用权重 wmax：<span id="v14-wmax-val">0.80</span></label>
        <input id="v14-wmax" type="range" min="0.1" max="1" step="0.05" value="0.8">
      </div>
    </div>
    <div id="v14-drift-chart" class="chart-scroll"></div>
    <div class="viz-readout prose" id="v14-drift-readout"></div>
  </div>
</div>
<script>
(function () {
  function init() {
    var host = document.getElementById("viz-14-drift");
    var canvas = document.getElementById("v14-drift-chart");
    if (!host || !canvas || !window.Cases) return;
    var C = window.Cases;
    var dIn = document.getElementById("v14-drift");
    var wIn = document.getElementById("v14-wmax");
    var dVal = document.getElementById("v14-drift-val");
    var wVal = document.getElementById("v14-wmax-val");
    var read = document.getElementById("v14-drift-readout");
    function weight(d, wmax) { return wmax * Math.exp(-3.5 * d); }
    function draw() {
      var d = +dIn.value, wmax = +wIn.value;
      dVal.textContent = d.toFixed(2);
      wVal.textContent = wmax.toFixed(2);
      var chart = new C.Chart(canvas, {
        height: 320,
        margin: { top: 20, right: 22, bottom: 52, left: 62 },
        xDomain: [0, 1], yDomain: [0, 1],
        xTickValues: [0, 0.2, 0.4, 0.6, 0.8, 1],
        yTickValues: [0, 0.2, 0.4, 0.6, 0.8, 1],
        xFormat: function (v) { return v.toFixed(1); },
        yFormat: function (v) { return v.toFixed(1); },
        xLabel: "drift（0=相似，1=不相似）→",
        yLabel: "先验有效权重 →"
      }).setScales([], []).axes();
      [[0.4, "var(--series-3)"], [0.6, "var(--series-2)"], [0.8, "var(--series-1)"]].forEach(function (pair) {
        var pts = [];
        for (var x = 0; x <= 1.001; x += 0.02) pts.push([x, weight(x, pair[0])]);
        chart.line(pts, { color: pair[1], width: 1.5, dash: "4 4", opacity: 0.7 });
      });
      var pts = [];
      for (var x = 0; x <= 1.001; x += 0.02) pts.push([x, weight(x, wmax)]);
      chart.line(pts, { color: "var(--series-1)", width: 2.8 });
      chart.vline(d, { color: "var(--series-2)", dash: "4 4" });
      chart.dots([[d, weight(d, wmax)]], { color: "var(--series-2)", r: 5 });
      var w = weight(d, wmax);
      read.innerHTML = "<b>drift=" + d.toFixed(2) + "，wmax=" + wmax.toFixed(2) +
        "</b>：先验有效权重≈<b>" + w.toFixed(3) + "</b>；当前数据权重≈<b>" + (1 - w).toFixed(3) +
        "</b>。drift=0 时先验权重达到 wmax；drift 增大时指数衰减，当前数据占主导。" +
        " <br><b>读法：</b>书里只说「drift 越小借得越多、越大借得越少」，没有给这个指数函数；曲线只表达方向，不是实际 BDB 的校准。实际设计要预设 drift 度量、折扣模型、最大借用与 Ⅰ 类错误模拟。";
    }
    [dIn, wIn].forEach(function (s) { s.addEventListener("input", draw); });
    draw();
  }
  (window.__viz = window.__viz || []).push(init);
})();
</script>
```

> **图 14.1 读法**：drift=0.4、wmax=0.8 时，先验权重约 0.20；drift=0.8 时约 0.05。把 wmax 降低，整条曲线下移；把 drift 拉到 1，先验几乎不借。**注意**：这条指数曲线只是教学示意，真实 BDB 的借用量由 power prior/MAP/层次模型的相似性度量决定，不能把这个公式当设计参数。

####　幂先验的教学可视化（图 14.2）

在进入「一个历史数据集」之前，先用一个二项-贝塔的**教学简化**看清 power prior 在做什么。初始先验取 $\mathrm{Beta}(1,1)$，历史数据有 $n_0$ 例、$x_0$ 个事件，当前数据有 $n$ 例、$x$ 个事件，则幂先验的后验为：

\[
\theta\mid D_0,D\sim \mathrm{Beta}(a_0x_0+x+1,\ a_0(n_0-x_0)+n-x+1)
\tag{14.4}
\]

这里 $a_0=0$ 表示历史似然完全不借，$a_0=1$ 表示把历史数据当全部信息借入；先验有效样本量约 $a_0n_0$。**这是第 14 讲补充的教学公式，不是原书公式**；原书没有给二项-贝塔的推导。

```html
<div class="viz" data-viz id="viz-14-power">
  <div class="viz-head">
    <p class="viz-title">图 14.2（本讲）　幂先验：历史与当前冲突时，后验被拉向哪边</p>
    <p class="viz-sub">对应原书 13.1 的 power prior 概念（印刷 238–239）。历史与当前各 100 例；拖动 a0 与两组的应答率，看先验/后验密度。a0=0 不借历史，a0=1 全借；实际 BDB 的 a0 由相似性自适应决定。教学二项-贝塔模型，不是原书案例复现。</p>
  </div>
  <div class="viz-body">
    <div class="viz-controls">
      <div class="ctl">
        <label for="v14-a0">power parameter a0：<span id="v14-a0-val">0.50</span></label>
        <input id="v14-a0" type="range" min="0" max="1" step="0.01" value="0.5">
      </div>
      <div class="ctl">
        <label for="v14-ph">历史应答率：<span id="v14-ph-val">20%</span></label>
        <input id="v14-ph" type="range" min="0.1" max="0.5" step="0.01" value="0.2">
      </div>
      <div class="ctl">
        <label for="v14-pc">当前应答率：<span id="v14-pc-val">35%</span></label>
        <input id="v14-pc" type="range" min="0.1" max="0.5" step="0.01" value="0.35">
      </div>
    </div>
    <div id="v14-power-chart" class="chart-scroll"></div>
    <div class="viz-legend">
      <span class="item"><span class="swatch" style="background:var(--series-2)"></span>先验密度</span>
      <span class="item"><span class="swatch" style="background:var(--series-1)"></span>后验密度</span>
      <span class="item"><span class="swatch dash" style="color:var(--series-3)"></span>历史/当前观测率</span>
    </div>
    <div class="viz-readout prose" id="v14-power-readout"></div>
  </div>
</div>
<script>
(function () {
  var N0 = 100, N = 100;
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
  function betaPdf(x, a, b) {
    if (x <= 0 || x >= 1) return 0;
    var lb = logGamma(a + b) - logGamma(a) - logGamma(b);
    return Math.exp(lb + (a - 1) * Math.log(x) + (b - 1) * Math.log(1 - x));
  }
  function init() {
    var host = document.getElementById("viz-14-power");
    var canvas = document.getElementById("v14-power-chart");
    if (!host || !canvas || !window.Cases) return;
    var C = window.Cases;
    var a0In = document.getElementById("v14-a0");
    var phIn = document.getElementById("v14-ph");
    var pcIn = document.getElementById("v14-pc");
    var a0Val = document.getElementById("v14-a0-val");
    var phVal = document.getElementById("v14-ph-val");
    var pcVal = document.getElementById("v14-pc-val");
    var read = document.getElementById("v14-power-readout");
    function draw() {
      var a0 = +a0In.value, ph = +phIn.value, pc = +pcIn.value;
      var xh = Math.round(N0 * ph), xc = Math.round(N * pc);
      var ap = a0 * xh + 1, bp = a0 * (N0 - xh) + 1;
      var ap2 = a0 * xh + xc + 1, bp2 = a0 * (N0 - xh) + N - xc + 1;
      var pm = ap / (ap + bp), pom = ap2 / (ap2 + bp2);
      var alone = (xc + 1) / (N + 2);
      a0Val.textContent = a0.toFixed(2);
      phVal.textContent = Math.round(ph * 100) + "%";
      pcVal.textContent = Math.round(pc * 100) + "%";
      var xs = [], prior = [], post = [], maxY = 1;
      for (var i = 1; i < 1000; i++) {
        var x = i / 1000;
        var yp = betaPdf(x, ap, bp), yq = betaPdf(x, ap2, bp2);
        xs.push(x); prior.push([x, yp]); post.push([x, yq]);
        maxY = Math.max(maxY, yp, yq);
      }
      var chart = new C.Chart(canvas, {
        height: 330,
        margin: { top: 20, right: 22, bottom: 52, left: 62 },
        xDomain: [0, 1], yDomain: [0, maxY * 1.12],
        xTickValues: [0, 0.2, 0.4, 0.6, 0.8, 1],
        yTicks: 5,
        xFormat: function (v) { return (v * 100).toFixed(0) + "%"; },
        yFormat: function (v) { return v.toFixed(2); },
        xLabel: "应答率 θ →",
        yLabel: "密度 →"
      }).setScales([], []).axes();
      chart.line(prior, { color: "var(--series-2)", width: 2.2 });
      chart.line(post, { color: "var(--series-1)", width: 2.8 });
      chart.vline(ph, { color: "var(--series-3)", dash: "4 4" });
      chart.vline(pc, { color: "var(--series-3)", dash: "2 3", opacity: 0.8 });
      chart.dots([[pm, 0]], { color: "var(--series-2)", r: 4 });
      chart.dots([[pom, 0]], { color: "var(--series-1)", r: 4 });
      read.innerHTML = "<b>a0=" + a0.toFixed(2) + "，历史 " + xh + "/" + N0 + "（" +
        Math.round(ph * 100) + "%），当前 " + xc + "/" + N + "（" + Math.round(pc * 100) + "%）。</b>" +
        " 先验均值 <b>" + pm.toFixed(3) + "</b>；后验均值 <b>" + pom.toFixed(3) + "</b>；仅当前数据均值约 <b>" +
        alone.toFixed(3) + "</b>；先验 ESS≈<b>" + (a0 * N0).toFixed(0) + "</b>。" +
        " <br><b>读法：</b>a0 越大，后验越被历史拉向 " + Math.round(ph * 100) + "%；a0=0 时后验只由当前数据决定；a0=1 时历史 100 例全权重。" +
        " 历史与当前差距越大，借得越多带来的偏倚越大——这正是动态借用要按相似性下调 a0 的原因。";
    }
    [a0In, phIn, pcIn].forEach(function (s) { s.addEventListener("input", draw); });
    draw();
  }
  (window.__viz = window.__viz || []).push(init);
})();
</script>
```

> **图 14.2 读法**：默认 a0=0.5、历史 20%、当前 35%，后验均值约 0.303，被历史从 0.353 拉向 0.20；a0=0 时回到约 0.353，a0=1 时约 0.277 但 ESS 约 100。**注意**：后验均值不是判别谁对谁错的证据；它只是「先验+当前」的加权结果。真实 BDB 的关键是让 a0 由数据相似性自适应，而不是由分析者在看结果后手调。图中的虚线只是两个观测率，圆点是先验/后验均值；纵轴密度会随参数变化重新缩放。

### 13.1.2　一个历史数据集：条件 power prior

只有一个历史数据集时，Thompson 等提出用**条件 power prior** 的自适应借用（印刷 238–239）：

- 不在最终后验中使用全部当前数据（Haddad 等做法）；
- 用**期中分析**重新评估并下调初始预设的最大借用；
- 最终 power parameter 基于「期中可得的当前结局数据的一定比例」与先验的相似性；
- 相似性用贝叶斯后验概率衡量，并要求落在预设的临床合理等效界值内；
- 只有当前（期中）与先验的样本均值差在相似界值内，才发生借用；
- 因此相似性不只是后验分布，还包括**观测点估计**。

> **关键**：这是一种「先借后查、期中降档」的机制；最大借用必须预设，期中只能下调，不能上调到超过原定上限。这样既保留效率，又给数据冲突一个刹车。

### 13.1.3　多个历史数据集：贝叶斯层次模型与 MAP

存在多个外部研究时，用贝叶斯层次模型合并，导出 **MAP 先验**（印刷 239）：

- 受试者层面：每个研究的患者结局来自研究特异参数；
- 研究层面：研究特异参数来自共同超总体，由超参数/超先验控制；
- 可刻画不同程度的试验间异质性，按数据冲突程度自适应折扣外部信息；
- 后验可用解析或 MCMC。

关键假定：**可交换性（exchangeability）**——研究内患者层面、研究间研究层面。若考虑观测协变量差异，研究可能是**条件可交换**。书里强调要从临床与工程角度评估这个假定，而不是只看模型能否跑通。

> **直觉**：层次模型不是「把所有历史研究简单相加」，而是「假设各研究参数来自一个共同分布，再让数据决定这个分布的离散度」。离散度大 = 研究间异质性大 = 借得少。

### 13.1.4　倾向评分进入借用：Wang 与 Liu

PS 被引入借用过程（综述见 [20]、MDIC EEM 框架 [21]；印刷 239–240）：

- **Wang 等**：预设研究层面 power parameter 上限 $\alpha_{\max}$ 以控制 Ⅰ 类错误；各 PS 层内患者的 $\alpha_0$ 依据先验/当前基线协变量相似性调整；$\alpha_0$ 在层间调整，$\alpha_{\max}$ 仍在研究层面。
- 局限：
  1. 通常要求先验数据样本量较大；
  2. 先验的患者层面基线协变量可能不足或不可得；
  3. 基线相似不一定保证结局相似；
  4. 因为 $\alpha_{\max}$ 在研究层面，层间温和调整 $\alpha_0$ 未必能完全消除先验过度影响。
- **Liu 等**：PS + MAP 先验——先用 PS 从外部数据选与当前研究关键基线相似的患者亚群，再把选中的患者与当前患者一起分层，形成更同质的层；允许缩小先验有效样本量。

> **两条路径的分工**：PS 管「基线看起来像不像」，结局一致性管「结局像不像」。两者可以串联：PS 先定最大借用，结局再向下调。只做 PS 可能漏掉未测量混杂；只做结局可能忽略基线不可比。

### 13.1.5　优势与局限

**优势**（印刷 240）：

1. 改善试验执行：减少样本量、缩短周期、降低成本，尤其小样本/罕见病；
2. 更高效利用全部数据：整合多源，提高治疗效应估计效率；
3. 更灵活的试验设计：多源信息指导设计与决策。

**局限**（印刷 240–241）：

1. **复杂性**：需要大量模拟评估频率学派运行特性（效能、Ⅰ 类错误、偏倚），监管审评负担增加；
2. **潜在偏倚**：依赖历史/当前相似假定；历史不代表当前人群 → 治疗效应偏倚；
3. **数据可得性**：需要高质量历史数据；数据可能不完整/有偏；
4. **可解释性**：复杂模型难向监管者、患者、医疗服务提供者解释。

> **关键取舍**：BDB 的效率不是免费的；它把「样本量」换成「先验假定 + 模拟 + 监管沟通」。如果历史数据质量差或相似性不可信，借得越多，偏倚越大。

## 13.2　监管环境中的应用案例（原书编号；章号 14）

### 13.2.1　医疗器械：Cyberonics 与 Orsiro

FDA/CDRH 认可贝叶斯借用，并鼓励在器械试验设计/分析中使用 BDB（印刷 240–241）。MDIC EEM 框架总结了近期批准案例。

#### 案例 1：Cyberonics（LivaNova）VNS Therapy System（P970003/S207）

- 原适应证：辅助治疗，减少 12 岁以上成人和青少年对抗癫痫药难治的部分性发作频率；
- 为扩展到 **4–11 岁**，主要证据来自日本批准后研究（PAS），其中仅 **30 名** 4–11 岁患者；
- 外部信息：**四项上市前临床研究 + 公司上市后监测数据库**；
- 主要有效性终点：按年龄组（4–11 vs 12+）的研究特异 **12 个月应答率**；
- 贝叶斯层次模型允许日本 PAS 的 4–11 岁应答率向其他所有研究借用；
- 结果：支持扩大适应证（案例描述未给具体效应估计/借用量）。

#### 案例 2：Orsiro 西罗莫司洗脱冠状动脉支架（P170030）

- 适应证：改善冠状动脉管腔直径（糖尿病、症状性心脏病、稳定/不稳定心绞痛、NSTEMI、无症状缺血等）；
- 申请 FDA 前，自 2011 年起在美国境外上市，截至 2018 年底全球销量 >150 万台；
- 关键试验：**BIOFLOW-V**，前瞻性、国际、多中心、随机、非劣效，阳性对照 Xience DES；
- 主要终点：**12 个月靶病变失败（TLF）发生率**；
- 历史数据：**BIOFLOW-II、BIOFLOW-IV**（相同治疗干预）；
- 贝叶斯动态借用：二项 TLF 事件分析；层次模型允许历史/当前 TLF 率在 **Orsiro 与 Xience 两组**都存在偏倚（即同时增强试验组和对照组）；
- 结果：支持 FDA 批准（案例描述未给具体效应估计/借用量）。

> **读法**：Cyberonics 是「小年龄组借所有其他研究」；Orsiro 是「历史 RCT 同时借到试验组和对照组」。后者的风险更高：如果历史/当前对照的 TLF 率不同，借对照会把偏倚带入比较。书里强调模型允许两组偏倚，但具体折扣/先验细节需查 FDA 审评。

```html
<div class="viz" data-viz id="viz-14-cases">
  <div class="viz-head">
    <p class="viz-title">图 14.3（本讲）　监管案例地图：外部数据、借用方式与监管角色</p>
    <p class="viz-sub">对应原书 13.2（印刷 240–243）。切换案例，看设计、外部数据、借用方式、结果与监管角色。数字为原书转录；案例细节与监管结论以 FDA 原始文件为准，本图不是审评结论。</p>
  </div>
  <div class="viz-body">
    <div class="viz-controls">
      <div class="ctl">
        <label for="v14-case">案例</label>
        <select id="v14-case">
          <option value="cyberonics">Cyberonics VNS（器械，扩大年龄）</option>
          <option value="orsiro">Orsiro 支架（器械，RCT）</option>
          <option value="rebyota">REBYOTA（生物制品，CDI）</option>
          <option value="comirnaty">COMIRNATY（疫苗，EUA）</option>
          <option value="benlysta">BENLYSTA（药物，儿科）</option>
        </select>
      </div>
    </div>
    <div id="v14-case-cards" style="display:grid;grid-template-columns:repeat(2,minmax(0,1fr));gap:10px"></div>
    <div class="viz-readout prose" id="v14-case-readout"></div>
  </div>
</div>
<script>
(function () {
  var D = {
    cyberonics: {
      label: "Cyberonics VNS", kind: "医疗器械", design: "日本 PAS：30 名 4–11 岁患者；四项上市前研究 + 上市后监测数据库",
      external: "年龄组别的 12 个月应答率；其他研究作为外部信息", borrow: "贝叶斯层次模型；4–11 岁 PAS 向其他所有研究借用",
      result: "支持扩大适应证至 4–11 岁（P970003/S207）", note: "案例无具体效应估计/借用量；主要证据仅 30 例，层次模型是关键。"
    },
    orsiro: {
      label: "Orsiro 支架", kind: "医疗器械", design: "BIOFLOW-V：前瞻、国际、多中心、随机、非劣效；对照 Xience DES；12 个月 TLF",
      external: "BIOFLOW-II 与 BIOFLOW-IV 两项历史 RCT（相同干预）", borrow: "二项 TLF + 贝叶斯层次模型；允许历史/当前 TLF 率在 Orsiro 与 Xience 两组均有偏倚",
      result: "支持 FDA 批准（P170030）", note: "同时增强试验组与对照组；历史对照率不同会带来比较偏倚。"
    },
    rebyota: {
      label: "REBYOTA", kind: "生物制品", design: "一项双盲、随机、安慰剂对照 Ⅲ 期（入组困难）；主要有效性整合 Ⅱ 期",
      external: "一项双盲、随机、安慰剂对照 Ⅱ 期", borrow: "贝叶斯层次模型；正式整合 Ⅱ 期信息",
      result: "8 周预防 CDI 腹泻优于安慰剂的后验概率 99.1%；FDA 认为两项研究总体可交换", note: "2022 年批准；疾病严重性、未满足需求、安慰剂入组困难、非随机支持性结果共同支持。"
    },
    comirnaty: {
      label: "COMIRNATY", kind: "疫苗", design: "COVID-19 疫苗；EUA 主要有效性分析采用简单贝叶斯方法",
      external: "未在本章展开", borrow: "简单贝叶斯（先验/后验框架）；不是本章的层次/动态借用重点",
      result: "疫苗效力 95%，95% 可信区间 90.3%–97.6%", note: "EUA 与常规批准审评资料/标签提及；具体先验与模型查 FDA 文件。"
    },
    benlysta: {
      label: "BENLYSTA", kind: "药物", design: "成人 SLE 2011 批准；儿科上市后 RCT：93 名 5–17 岁活动性 SLE；主要终点 52 周 SLE 应答指数",
      external: "已完成的成人研究", borrow: "事后贝叶斯：怀疑论先验 + 成人效应分布的加权组合；成人权重 0–1，步长 0.05",
      result: "儿科 OR 1.5（95% CI 0.6–3.5）；权重 ≥0.55 可达 ≥97.5% 后验概率；FDA 认为合理，作为支持性证据", note: "与动态借用方向相反：先看儿科数据，再探索成人权重；权重不是先验设定。"
    }
  };
  function card(title, body) {
    return '<div style="border:1px solid var(--line);background:var(--surface-2);border-radius:12px;padding:12px 14px;min-height:92px">' +
      '<div style="font-size:.72rem;color:var(--ink-3);letter-spacing:.02em">' + title + '</div>' +
      '<div style="font-size:.82rem;line-height:1.45;color:var(--ink-1);margin-top:5px">' + body + '</div></div>';
  }
  function init() {
    var host = document.getElementById("viz-14-cases");
    if (!host) return;
    var sel = document.getElementById("v14-case");
    var cards = document.getElementById("v14-case-cards");
    var read = document.getElementById("v14-case-readout");
    function draw() {
      var d = D[sel.value];
      cards.innerHTML = card("设计", d.design) + card("外部数据", d.external) +
        card("借用方式", d.borrow) + card("结果/监管角色", d.result);
      read.innerHTML = "<b>" + d.label + "（" + d.kind + "）。</b> " + d.note +
        " <br><b>读法：</b>案例说明 BDB 可以从「小年龄组借其他研究」到「历史 RCT 同时增强两臂」；监管接受不等于任何历史数据都可借，前提是可交换性、数据质量、预设分析和模拟。具体效应估计/借用量/先验参数需查 FDA 审评文件，不能从本章摘要反推。";
    }
    sel.addEventListener("change", draw);
    draw();
  }
  (window.__viz = window.__viz || []).push(init);
})();
</script>
```

> **图 14.3 读法**：Cyberonics 与 Orsiro 是器械；REBYOTA、COMIRNATY、BENLYSTA 是药物/生物制品。注意 BENLYSTA 是**事后**探索权重，不是预先设定的动态借用；它作为支持性证据，而不是主要批准依据。把「监管接受」误读成「方法必然正确」是本章最常见的误读。

### 13.2.2　药物/生物制品：REBYOTA、COMIRNATY、BENLYSTA

书里检索现有药物标签，发现贝叶斯方法作为主要批准分析或支持性决策的应用**很少**（印刷 241–242）。案例：

#### 案例 3：REBYOTA（预防 CDI 复发）

- 2022 年 FDA 批准；贝叶斯分析作为**主要分析**；
- 生物制品：合格供者人粪便制备的粪便菌群混悬液；
- 适应证：成人复发性 CDI 抗生素治疗后预防复发；
- 因入组困难，只做了一项双盲、随机、安慰剂对照 **Ⅲ 期**；
- 主要有效性正式整合一项双盲、随机、安慰剂对照 **Ⅱ 期**（贝叶斯层次模型）；
- 8 周预防 CDI 腹泻优于安慰剂的**后验概率 99.1%**；
- FDA 认为两项研究总体可交换，层次模型可接受；
- 其他支持：疾病严重性、未满足需求、安慰剂对照入组困难、其他非随机试验的支持性结果。

#### 案例 4a：COMIRNATY（COVID-19 疫苗）

- 首个 COVID-19 疫苗 EUA 的主要有效性分析采用**简单贝叶斯方法**；
- 疫苗效力 **95%**，**95% 可信区间 90.3%–97.6%**；
- 信息出现在 FDA 常规批准审评资料包与标签中。

> **注意**：书里说「simple Bayesian approach」，但没有给先验/模型细节；这与本章重点的层次/动态借用不同。引用时应查 FDA EUA/常规批准文件，不能把 95% CrI 当作本章 BDB 的直接案例。

#### 案例 4b：BENLYSTA（belimumab，儿科 SLE）

- 2011 年批准成人活动性、血清阳性 SLE；
- PREA 要求儿科上市后研究：随机、双盲、安慰剂对照，**93 名 5–17 岁**活动性系统性 SLE；
- 儿童罕见，无法做充分效能；疗效计划基于 PK + 描述性分析；
- 主要终点第 52 周 SLE 应答指数应答率：**OR 1.5（95% CI 0.6–3.5）**；
- 由于成人与儿科病程/应答被认为相似，FDA 要求**事后贝叶斯分析**，从成人研究借用；
- 先验 = 怀疑论先验 + 成人治疗效应估计分布的加权组合；成人权重 **0–1，步长 0.05**；
- 权重 **≥0.55** 可使儿科达到至少 **97.5% 后验概率**；FDA 认为该权重范围合理，支持阳性结论；
- 与动态借用方向相反：先看儿科数据，再探索成人权重；权重不是先验设定，而是事后敏感性分析；作为支持性证据。

> **监管读法**：REBYOTA 是「贝叶斯主要分析」的强案例；BENLYSTA 是「贝叶斯支持性分析」的弱案例。两者都可能影响决策，但证据等级、先验透明度、是否预设、是否主要分析不同。不要把「FDA 看过」等同于「BDB 被批准为标准方法」。

## 13.3　支持决策的贝叶斯方法的监管考量（原书编号；章号 14）

### 13.3.1　应用领域或潜在领域

**医疗器械**（印刷 242）：

- 首例贝叶斯批准可追溯到 **1999 年 4 月**：TransScan T-2000 多频率阻抗乳腺扫描仪，贝叶斯多项 logistic 层次模型从其他两项研究借用；
- 2010 年 FDA 发布医疗器械贝叶斯临床试验统计问题指南；
- 多年来许多贝叶斯设计器械获批。

**确证性药物试验**（印刷 242–243）：

- **儿科外推**：当儿科/成人疾病病程与预期应答足够相似，可用成人数据支持儿科；减少儿童暴露，加快开发；
- **罕见病**：美国定义 <200,000 人；样本量小、缺随机同期对照；自然史研究可提供外部对照；贝叶斯方法可检验随机对照与外部对照一致性；历史治疗效应可降低设计样本量。

**外部对照的条件**（印刷 243）：

- 只有当同期对照试验不可行或不伦理，且满足外部对照可接受性条件时，才考虑外部对照；
- 即使罕见病，用外部对照可信证明有效性的概率也可能很低；不能因为「罕见」就自动用外部对照。

### 13.3.2　数据借用的考量

**使用外部数据的理由**（印刷 243）：

- 挑战：患者人群可比性、治疗指南随时间变化、结局评估一致性；
- 儿科外推：要求病程与预期应答足够相似；
- 罕见病：严重、未满足需求时常用历史对照；但必须满足条件；
- 根本问题：借用外部信息是否合理，而不是「能不能跑模型」。

**借用强度的确定**（印刷 243–244）：

两条方向：

1. **结局一致性**：评估参照/目标研究结局一致性，先验折扣程度代表不一致程度；
2. **基线 PS 相似性**：用倾向评分评估基线相似，把 PS 先验纳入 BDB 框架。

选择依据：

- 儿科外推：儿童基线多与成人不同 → 结局先验可能更受关注；
- 若有已知疾病严重度差异可由基线预测 → PS 先验有优势；
- 两者不互斥：设计阶段 PS 先定最大借用，再用结局向下调，处理未测量混杂。

**模拟**（印刷 244）：

- 贝叶斯设计/分析往往无法解析推导运行特性，必须模拟；
- 关键运行特性：**Ⅰ 类错误、效能、偏倚、均方误差（MSE）**；
- 场景要覆盖：不同基线特征、模型假定、参数/非参数模型、缺失比例，以及具体案例的其他因素。

**传达借用幅度**（印刷 244）：

- **ESS（有效样本量）**：先验相当于多少名受试者；便于与统计组/非统计利益相关方沟通；
- ESS 的局限：
  - 非共轭先验没有唯一定义；
  - 动态借用下先验/当前冲突时 ESS 可能为负，非统计人士难理解；
  - 稳健混合先验中，参照数据权重应解释为「参照数据与目标相关的概率」，不是 ESS；
- 替代：**ESSS**（有效补充样本量：利用既往数据模型相对仅当前数据模型增加的精密度）、**ECSS**（有效当前样本量：为得到与基线先验模型等价后验，需在似然中增加/减少的样本数）。

**估计目标**（印刷 244–245）：

- ICH E9(R1) 附录提供估计目标框架，确保目的、设计、实施、分析一致；FDA 强调确证性试验/跨试验整合也适用；
- 五属性：**治疗、人群、变量、伴随事件、人群层面汇总**；
- 贝叶斯方案应记录：
  - 是否使用外部数据、如何与目标人群特征对齐；
  - 治疗定义与持续时间；
  - 合并用药与伴随事件处理策略；
  - 终点与时间是否对齐；
  - 统计计划细节：先验分布、样本量、模拟、胜出标准、敏感性分析。

**最佳实践**（印刷 245）：

1. **透明性**：尽早让所有利益相关方讨论外部数据的必要性与可行性；公开假定、考量、关切、判断；尽早与监管沟通并形成商定计划；
2. **预先设定**：试验启动前定稿方案；预设外部数据来源/相关性、基线合格标准、临床意义终点、借用计划细节；
3. **敏感性分析**：不同 BDB 先验/方法、tipping point 分析，检验稳健性；
4. **重新评估假定**：数据产生后检查借用假定与知识差距；如儿科数据与预期不同，重新评估外推概念。

> **监管底线**：BDB 不是「用先验换样本量」的自由通行证。监管要看的是：外部数据是否相关、可交换性是否可信、借用是否预设、Ⅰ 类错误/偏倚是否模拟、结果是否稳健、是否透明沟通。少一项，审批风险就会上升。

## 13.4　小结（原书 13.3 之后的收束）

书里没有单独的 13.4；第 13.3 节的最佳实践就是收束。我们可以压成四句：

- **先问该不该借**：同期对照可行/伦理时，优先 RCT；外部对照只在不可行/不伦理且条件满足时考虑；
- **再问借多少**：用结局一致性或基线 PS 度量相似性；动态折扣，不无条件全借；
- **用模拟证明风险可控**：Ⅰ 类错误、效能、偏倚、MSE；场景覆盖异质性/缺失/模型假定；
- **用透明与预设换信任**：ESS 沟通、估计目标、敏感性分析、监管早期沟通。

## 章节回顾

| 主题 | 关键问题 | 本讲工具 |
|---|---|---|
| 贝叶斯 vs 频率 | 先验+当前 vs 仅当前 | 式 14.1 |
| BDB | drift 小借多、 drift 大借少 | 图 14.1 |
| power prior | $a_0$ 折扣历史似然 | 式 14.2、图 14.2 |
| 稳健 MAP | MAP + vague 混合 | 式 14.3 |
| 单历史 | Thompson 条件 power prior、期中降档 | 13.1.2 |
| 多历史 | 层次模型、MAP、可交换性 | 13.1.3 |
| PS | Wang αmax/α0；Liu PS+MAP | 13.1.4 |
| 器械案例 | Cyberonics、Orsiro | 图 14.3 |
| 药物案例 | REBYOTA、COMIRNATY、BENLYSTA | 图 14.3 |
| 监管 | 儿科外推、罕见病、外部对照条件 | 13.3.1 |
| 运行特性 | Ⅰ 类错误/效能/偏倚/MSE；模拟场景 | 13.3.2 |
| 沟通 | ESS/ESSS/ECSS；估计目标 | 13.3.2 |
| 最佳实践 | 透明、预设、敏感性、重评估 | 13.3.2 |

## 项目复核清单

1. **该不该借？** 同期对照是否可行/伦理；外部对照条件是否满足；罕见病不等于自动可借。
2. **外部数据是否相关？** 人群、治疗指南年代、结局评估、数据质量；是否可交换/条件可交换。
3. **先验是否预设？** power prior/MAP/层次模型；最大借用、折扣参数、混合权重；不能看数据后调。
4. **相似性怎么量？** 结局一致性 vs 基线 PS；是否两者结合；未测量混杂如何处理。
5. **Ⅰ 类错误是否模拟？** 先验/当前冲突、借用量、最大借用、边缘 case；是否可接受。
6. **效能/偏倚/MSE 是否评估？** 不能只看效能提高；偏倚与 MSE 可能变差。
7. **模拟场景是否足够？** 基线、模型、参数/非参数、缺失、研究间异质性。
8. **ESS 是否可解释？** 非共轭/负值/混合权重；是否用 ESSS/ECSS 补充。
9. **估计目标是否完整？** 治疗、人群、变量、伴随事件、汇总；外部数据如何对齐。
10. **敏感性分析是否预设？** 不同先验/方法、tipping point；结果是否稳健。
11. **监管沟通是否早期？** 透明、预设、会议记录；FDA/EMA/NMPA 要求。
12. **案例引用是否准确？** 效应估计/借用量/先验细节是否来自 FDA 原始文件，而不是本章摘要。
13. **数据质量/缺失？** 历史数据完整、偏倚、终点定义；借得越多，质量问题越大。
14. **儿科/罕见病特殊伦理？** 儿童暴露最小化；罕见病外部对照的伦理/可行性。
15. **结果可解释性？** 非统计利益相关方能否理解借用量与不确定性。

## 练习

<div class="exercise">
<div class="ex-num">练习 14.1　贝叶斯 vs 频率学派</div>
<p>写出后验的构成。为什么贝叶斯推断可能被先验严重影响？BDB 如何缓解？</p>
<details><summary>展开答案</summary>
<div>
<p>后验 ∝ 似然 × 先验。先验与当前数据不符时，后验会被先验拉走，导致偏倚/Ⅰ 类错误膨胀。BDB 通过度量先验与当前的相似性（drift）动态折扣：相似多借，不相似少借/不借，使推断更依赖当前数据。</p>
</div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 14.2　drift 与借用量</div>
<p>drift 小/大分别意味着什么？为什么不能无条件全借？</p>
<details><summary>展开答案</summary>
<div>
<p>drift 小 = 先验与当前相似 → 借得多；drift 大 = 不相似 → 借得少，接近频率学派。无条件全借会把历史偏倚带入当前结论，尤其确证性试验中会膨胀 Ⅰ 类错误；必须预设相似性度量、折扣和最大借用。</p>
</div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 14.3　BDB 方法脉络</div>
<p>Pocock、Ibrahim–Chen、modified power prior、commensurate prior、adaptive power prior、robust MAP 各解决什么问题？</p>
<details><summary>展开答案</summary>
<div>
<p>Pocock：随机偏倚方差控制历史对照借用；Ibrahim–Chen：power prior 用 a0 折扣历史似然；modified：调整 power prior 的归一化/先验；commensurate：用相称性参数刻画历史/当前差异；adaptive：经验贝叶斯自适应折扣；robust MAP：MAP 与 vague 混合，防止历史/当前冲突时过度自信。</p>
</div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 14.4　单历史 vs 多历史</div>
<p>Thompson 的条件 power prior 与贝叶斯层次/MAP 有何区别？可交换性为什么重要？</p>
<details><summary>展开答案</summary>
<div>
<p>Thompson：一个历史数据集；期中重新评估并下调最大借用；相似性用后验概率 + 点估计均值差，落在等效界值内才借。多历史：层次模型把研究特异参数来自共同超总体，导出 MAP；可交换性（研究内患者、研究间研究）是层次模型的核心假定；不成立时借用会偏。</p>
</div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 14.5　PS 借用</div>
<p>Wang 的 αmax/α0 思路是什么？三个局限？Liu 的 PS+MAP 如何改进？</p>
<details><summary>展开答案</summary>
<div>
<p>Wang：研究层面 αmax 控制 Ⅰ 类错误；各 PS 层 α0 按基线相似性调整，但 αmax 仍在研究层面。局限：先验样本量要求大；先验基线协变量不足/不可得；基线相似不保证结局相似；层间温和调整未必消除先验过度影响。Liu：PS 选外部相似患者 + 与当前患者分层，再结合 MAP，缩小先验有效样本量、形成更同质层。</p>
</div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 14.6　优势与局限</div>
<p>列出 BDB 的三项优势和四项局限，并说明效率与风险如何交换。</p>
<details><summary>展开答案</summary>
<div>
<p>优势：改善试验执行（减样本/时间/成本）、更高效利用全部数据、更灵活设计。局限：复杂/模拟负担、潜在偏倚、数据可得性/质量、可解释性。效率来自借用外部信息，风险来自先验/当前不相似、数据质量差、未测量混杂；借得越多，风险越大。</p>
</div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 14.7　Cyberonics 案例</div>
<p>Cyberonics 的适应证、30 例、四项上市前研究 + PMS、层次模型、12 个月应答率各说明什么？</p>
<details><summary>展开答案</summary>
<div>
<p>原适应证 12 岁以上难治部分性发作；扩展 4–11 岁，日本 PAS 仅 30 例；四项上市前研究 + 上市后监测数据库作为外部信息；按年龄组 12 个月应答率拟合贝叶斯层次模型，4–11 岁 PAS 向其他研究借用；支持扩大适应证。说明小年龄组可用层次模型借其他研究，但案例未给具体效应/借用量。</p>
</div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 14.8　Orsiro 案例</div>
<p>BIOFLOW-V 的设计、主要终点、历史数据、借用方式是什么？为什么「同时增强两臂」风险更高？</p>
<details><summary>展开答案</summary>
<div>
<p>BIOFLOW-V：前瞻、国际、多中心、随机、非劣效，对照 Xience DES；主要终点 12 个月 TLF；历史 BIOFLOW-II/IV（相同干预）；二项 TLF + 贝叶斯层次模型，允许历史/当前 TLF 率在 Orsiro 与 Xience 两组均有偏倚。同时增强两臂意味着对照也借历史；若历史对照率不同，比较偏倚更大。</p>
</div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 14.9　REBYOTA / COMIRNATY / BENLYSTA</div>
<p>三个案例的监管角色与关键数字是什么？BENLYSTA 为什么是「反向过程」？</p>
<details><summary>展开答案</summary>
<div>
<p>REBYOTA 2022：Ⅲ 期 + Ⅱ 期，贝叶斯层次主要分析，8 周优于安慰剂后验 99.1%，FDA 认为可交换。COMIRNATY：EUA 简单贝叶斯主要分析，VE 95%（95% CrI 90.3–97.6）。BENLYSTA：儿科 93 例，OR 1.5（0.6–3.5）；事后贝叶斯从成人借用，权重 0–1 步长 .05，≥.55 达 ≥97.5%，支持性证据；与动态借用相反，先看儿科再探索成人权重。</p>
</div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 14.10　监管复核</div>
<p>为一项 BDB 设计列出至少八项复核问题，并说明为什么「透明、预设、敏感性、重评估」是底线。</p>
<details><summary>展开答案</summary>
<div>
<p>复核：该不该借、外部数据相关性/可交换性、先验预设、相似性度量、Ⅰ 类错误模拟、效能/偏倚/MSE、模拟场景、ESS 解释、估计目标、敏感性、监管沟通、案例引用、数据质量、儿科/罕见病伦理。透明让假定可批评；预设防止事后调参；敏感性检验稳健性；重评估在数据与预期不符时修正外推/借用。</p>
</div>
</details>
</div>

## 英汉术语

| 英文 | 中文 | 一句话 |
|---|---|---|
| Bayesian inference | 贝叶斯推断 | 先验+似然→后验 |
| posterior distribution | 后验分布 | 数据更新后的参数分布 |
| prior distribution | 先验分布 | 数据前的参数分布 |
| likelihood | 似然 | 数据对参数的函数 |
| Bayesian dynamic borrowing (BDB) | 贝叶斯动态借用 | 按相似性自适应借外部信息 |
| drift | 漂移/不一致 | 先验与当前数据的差异 |
| power prior | 幂先验 | 用 a0 折扣历史似然 |
| modified power prior | 修正幂先验 | 调整归一化/先验的 power prior |
| commensurate prior | 相称先验 | 用相称参数刻画历史/当前差异 |
| adaptive power prior | 自适应幂先验 | 经验贝叶斯自适应折扣 |
| meta-analytic-predictive (MAP) prior | 元分析预测先验 | 多研究合并的预测先验 |
| robust MAP prior | 稳健 MAP 先验 | MAP 与模糊分布混合 |
| vague prior | 模糊/无信息先验 | 宽分布，降低先验影响 |
| hierarchical model | 层次模型 | 研究内/研究间参数分层 |
| exchangeability | 可交换性 | 研究/患者参数可视为同分布 |
| conditional exchangeability | 条件可交换性 | 考虑协变量后同分布 |
| propensity score (PS) | 倾向评分 | 基线协变量相似性 |
| effective sample size (ESS) | 有效样本量 | 先验等价样本量 |
| effective supplemental sample size (ESSS) | 有效补充样本量 | 相对仅当前数据增加的精密度 |
| effective current sample size (ECSS) | 有效当前样本量 | 与基线先验等价所需当前样本 |
| Type I error rate | Ⅰ 类错误率 | 原假设为真时错误拒绝 |
| power | 效能 | 正确拒绝错误原假设的概率 |
| bias | 偏倚 | 估计与真值系统性偏差 |
| mean squared error (MSE) | 均方误差 | 偏倚²+方差 |
| simulation | 模拟 | 评估运行特性 |
| estimand | 估计目标 | 治疗/人群/变量/伴随事件/汇总 |
| intercurrent event | 伴随事件 | 影响结局测量的事件 |
| pediatric extrapolation | 儿科外推 | 用成人数据支持儿科 |
| rare disease | 罕见病 | 美国 <200,000 人 |
| external control | 外部对照 | 历史/自然史对照 |
| exchangeability assumption | 可交换性假定 | 借用合理性的核心 |
| sensitivity analysis | 敏感性分析 | 检验结果对假定的稳健性 |
| tipping point analysis | 转折点分析 | 找到结论翻转的临界假定 |
| transparency | 透明性 | 公开假定/判断/沟通 |
| prespecification | 预先设定 | 启动前定稿方案/分析 |
| regulatory guidance | 监管指南 | FDA/EMA/NMPA 文件 |
| CDRH | 器械与放射健康中心 | FDA 器械审评 |
| MDIC | 医疗器械创新联盟 | EEM 框架 |
| EEM framework | 外部证据方法框架 | 器械外部证据 |
| CDI | 艰难梭菌感染 | REBYOTA 适应证 |
| SLE | 系统性红斑狼疮 | BENLYSTA 适应证 |
| TLF | 靶病变失败 | Orsiro 主要终点 |
| DES | 药物洗脱支架 | Orsiro/Xience |
| HFpEF | 射血分数保留心衰 | BDB 器械应用示例 |
| PREA | 儿科研究公平法 | BENLYSTA 儿科研究 |

## 易错点

1. **把贝叶斯后验当「客观真理」**。后验受先验影响；先验/当前冲突时偏倚和 Ⅰ 类错误会膨胀。
2. **把 BDB 当「无条件借历史」**。drift 大时应少借/不借；借得越多，偏倚风险越大。
3. **先验看到数据后才定**。违反预设性；监管不接受事后调参。
4. **只做 PS 不看结局**。基线相似不等于结局相似；未测量混杂仍可能。
5. **只做结局不看基线**。人群不可比时，结局一致也可能是偶然/选择偏倚。
6. **把 ESS 当万能沟通工具**。非共轭无唯一定义；冲突时可能负值；混合先验权重不是 ESS。
7. **模拟只看效能**。不看 Ⅰ 类错误、偏倚、MSE；借用量增加可能让 MSE 变差。
8. **模拟场景太窄**。不覆盖基线/模型/缺失/异质性；监管会质疑稳健性。
9. **把「监管接受」当「方法标准」**。案例是个案；BENLYSTA 是事后支持性证据，REBYOTA 才是主要分析。
10. **把 COMIRNATY 的简单贝叶斯当 BDB**。它是简单贝叶斯主要分析；没有本章的层次/动态借用细节。
11. **把 Cyberonics/Orsiro 的案例摘要当完整审评**。书里没有具体效应估计/借用量；需查 FDA 文件。
12. **忽略可交换性**。层次模型的核心假定；不成立时 MAP/借用会偏。
13. **把「罕见病」当外部对照的通行证**。同期对照不可行/不伦理且条件满足才考虑；否则外部对照可信证明有效性概率低。
14. **忽略儿科外推的伦理**。儿童只在必要时暴露；外推要求病程/应答足够相似。
15. **不记录估计目标**。外部数据、治疗、伴随事件、终点时间不对齐，借用无意义。
16. **不做敏感性/tipping point**。结果对先验/模型脆弱时，单一后验不够。
17. **忽略监管时效性**。FDA 器械指南、REBYOTA/COMIRNATY 批准、罕见病定义都可能更新。
18. **把教学公式 14.1–14.4 当原书公式**。本章是概念章；公式是第 14 讲补充，且 Beta(1,1) 简化不适用于所有先验。
19. **混淆 power prior 与 MAP**。power prior 折扣历史似然；MAP 是多研究预测先验；稳健 MAP 再混合 vague。
20. **忽略「借用量相对于当前数据」**。ESS 是相对于目标数据量；样本量小/借得多时，先验影响更大。

## 原书问题记录

1. **小节编号 13.1–13.3 与章号 14 不一致**（印刷 237–245）：第 14 章正文小节写成 13.1、13.2、13.3；本讲按原书编号记录并注明（已见 README 问题 #3）。
2. **监管案例缺少可复算的效应估计/借用量**（印刷 240–243）：Cyberonics/Orsiro 只有设计描述，没有效应估计、先验参数、借用量；REBYOTA/COMIRNATY/BENLYSTA 只有摘要数字（99.1%、95% CrI 90.3–97.6、OR 1.5/0.6–3.5、权重 ≥0.55）。第 14 讲按案例摘要转录，不冒充完整审评复现（#53）。
3. **COMIRNATY 的「simple Bayesian approach」需要回查 FDA 文件**（印刷 242）：书里只给一句描述和 VE/95% CrI，没有先验/模型细节；这是监管/时效性陈述，引用前查 EUA/常规批准审评资料（#54）。
4. **医疗器械贝叶斯批准史与指南日期有时效性**（印刷 242）：1999 年 TransScan T-2000、2010 年 FDA 器械贝叶斯指南是书写作时点信息；现行指南/批准可能更新（#55）。
5. **罕见病定义与外部对照条件有 jurisdiction 限制**（印刷 243）：美国 <200,000 人是美国定义；外部对照只在同期对照不可行/不伦理且条件满足时考虑，不能直接套到所有地区（#56）。
6. **power prior/MAP 的公式与参数未给出**（印刷 238–239）：书里只有概念与文献引用，没有 $a_0$/MAP 混合权重/先验细节；第 14 讲式 14.1–14.4 与图 14.1–14.3 是教学补充，不冒充原书复现（#57）。
7. **HFpEF 器械示例无引用/数据**（印刷 237）：只作为「BDB 适用领域」的例子，没有试验名/数据；第 14 讲按示例引用，不当作证据（#58）。

## 复习清单

- [ ] 能写出后验 ∝ 先验 × 似然
- [ ] 能解释贝叶斯 vs 频率学派
- [ ] 能说出 drift 与借用量关系
- [ ] 能复述 Pocock→power prior→modified/commensurate/adaptive→robust MAP
- [ ] 能说出单历史 Thompson 条件 power prior
- [ ] 能说出多历史层次模型/MAP/可交换性
- [ ] 能说出 Wang αmax/α0 与三个局限
- [ ] 能说出 Liu PS+MAP
- [ ] 能列出 BDB 三优势四局限
- [ ] 能复述 Cyberonics 案例
- [ ] 能复述 Orsiro 案例
- [ ] 能复述 REBYOTA/COMIRNATY/BENLYSTA
- [ ] 能说出器械/儿科/罕见病应用
- [ ] 能说出结局一致性 vs 基线 PS 两条路径
- [ ] 能说出模拟四个运行特性与场景
- [ ] 能说出 ESS/ESSS/ECSS 与 ESS 局限
- [ ] 能说出 ICH E9(R1) 五属性
- [ ] 能说出四条最佳实践
- [ ] 能列出至少十项复核问题

## 下一讲

第 15 章 **贝叶斯最优区间设计（BOIN）**（印刷 248–273，PDF 259–284；译本 `chapter23.html`）。第 14 章讨论「外部信息借多少」；第 15 章转向 Ⅰ 期剂量寻找的 **BOIN**：边界公式、剂量决策表、模拟与 15.1–15.5 两单元。两章共同点：**先验/模型假定必须预设，并用模拟证明运行特性**。

> **读法建议**：先读 13.1，抓住「先验+当前、drift、动态折扣」三件事；再读 13.1.2–13.1.4，区分单历史/多历史/PS；然后读 13.2 的五个监管案例，注意「主要分析 vs 支持性证据」；最后读 13.3 的模拟、ESS、估计目标与最佳实践。**这一章最重要的不是记住某个后验概率，而是养成「先问该不该借、再问借多少、用模拟证明风险可控、用透明和预设换信任」的顺序。**
