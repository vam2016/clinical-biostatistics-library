# 第 10 章　外推

> 第 9 章问「同一个总体里，这次显著下一次还会显著吗」；第 10 章问「换一个相似但不同的总体，原来显著的效应还剩下多少」。前者是**重复**问题，后者是**迁移**问题。监管审评里，后者往往更贵：不是再做一次同样的试验，而是要在成人→儿童、欧美→亚洲、富集人群→全人群之间，判断同一份证据还能不能支撑一个新的目标人群。
>
> 本章印刷 241–262 / PDF 264–285，译本 `chapter17.html`。原书本章**没有编号图**，有 **Table 10.1–10.2**；印刷 260–262 为随章 Appendix。本讲另做 3 幅教学图（图 10.1–10.3），都标为「教学构造」，不是原书图片的复制。原书没有随书程序；`code/chapter-10.R` 是教学实现，不是原书代码/SAS 输出。
>
> 一句话主线：把目标人群的迁移写成**位置漂移 $\varepsilon$ + 尺度变化 $C$**，再把两者合成为一个**敏感度指数 $\Delta=(1+\varepsilon/\mu_0)/C$**。$\Delta$ 衡量的是标准化效应还剩多少，不是均值或标准差单独变了多少；而「点估计落在 80%–120%」不等于「两个总体等效」，后者必须用区间估计来回答。

**建议分三遍读**：第一遍读 10.1–10.2（三种外推场景、敏感度指数与掩蔽效应）；第二遍读 10.3（三种随机性假设、三个定理与 EM）；第三遍读 10.4–10.6（假设检验、哮喘实例、监管含义与 Appendix）。10.3 的 EM 细节不必一次背完；先抓住「位置随机 → 混合正态；尺度随机 → 逆 Gamma 边际 t；两者都随机 → 正态-逆 Gamma 边际 t」这条线。

**公式编号说明**：本章公式编号 (10.1)–(10.22)、(A10.1)–(A10.7) 按原书；本讲对书中未编号的推导式使用「教学式」标签，均不是原书编号。表 10.1–10.2 逐格对照 PDF 后转录；表 10.1 的列名在原书里有歧义，本讲按数值反推出实际列含义（见问题 119）。

## 学习目标

学完这一讲，你应该能：

1. 区分**外推（extrapolation）**、**可推广性（generalizability）**、**桥接（bridging）** 与**一致性（consistency）** 四个词在监管语境中的不同用法；
2. 写出目标患者总体迁移模型 $\mu_{new}=\mu_0+\varepsilon$、$\sigma_{new}=C\sigma_0$，并推出效应量关系 $E_1=|\Delta|E_0$；
3. 写出敏感度指数 $\Delta=(1+\varepsilon/\mu_0)/C$，解释为什么 $\Delta=1$ 可能对应「均值变了、标准差也变了」的**掩蔽效应**；
4. 复算表 10.1 的 14 个 $\Delta$ 值，并说明「膨胀/收缩」两列实际对应 $C=1.2$ 与 $C=0.8$；
5. 写出混合正态模型（定理 10.1）的均值与方差，并说明为什么位置随机不会改变分布族，只把方差相加；
6. 写出逆 Gamma 尺度混合（定理 10.2）的边际密度，识别它是**中心 t**、自由度 $2\alpha$、位置 $\mu$、尺度 $\sqrt{\beta/\alpha}$，而不是非中心 t；
7. 写出正态-逆 Gamma 混合（定理 10.3）的边际密度与正确方差 $\beta(\nu+1)/[\nu(\alpha-1)]$，并指出书里少了一个 $(\alpha-1)$；
8. 复述三种情形下 EM 的 E 步与 M 步：位置随机用后验均值收缩，尺度随机用 $V_{1j},V_{2j}$，两者随机用 $W_{1j},W_{2j},W_{3j}$；
9. 写出外推假设 (10.18)–(10.19)，把 $\log\hat\Delta$ 的渐近正态与 delta 方法讲清楚；
10. 识别书里 $|z|<z_{\alpha/2}$ 的判定规则**不是**等效性检验，能改用置信区间包含或 TOST 重做；
11. 复算 10.5 的三个哮喘例子，指出 Case 2 的 $\hat\Delta$ 与报告估计值不自洽，并说明为什么 Case 1/2 的「likely generalizable」证据不足；
12. 对一份外推/桥接论证做审查：人群定义、终点、$\delta$ 预设、模型假设、区间估计、样本量与民族/生物学异质性是否自洽。

## 先修检查

| 概念 | 在哪讲过 | 一句话回顾 |
|---|---|---|
| 效应量与标准化 | 第 01、03 讲 | 效应量常写成「均值差/标准差」；标准化后才能跨人群比较 |
| 正态混合 | 基础概率 | 条件正态 + 正态先验 → 边际仍是正态，方差相加 |
| 逆 Gamma 分布 | 第 09 讲 | $\sigma^2\sim IG(\alpha,\beta)$ 的均值是 $\beta/(\alpha-1)$（$\alpha>1$） |
| t 分布 | 第 03、04 讲 | 中心 t 的尾部比正态厚；自由度越小越厚 |
| 最大似然与 EM | 第 06 讲 | 含潜变量时，E 步求条件期望，M 步最大化完整数据似然 |
| delta 方法 | 第 03、08 讲 | 平滑变换后方差近似为 $g'(\theta)^2\mathrm{Var}(\hat\theta)$ |
| 等效性检验 | 第 03、05 讲 | 用区间包含或 TOST；不拒绝「无差异」不等于等效 |
| 桥接研究 | 第 02、09 讲 | 不同地区/人群间用桥接证据支持外推；ICH E5 是框架 |
| 设计效应 | 第 08 讲 | 整群/分段抽样时方差乘以 $1+(n-1)\rho$ |
| 人群可推广概率 | 第 09 讲 | $\Delta$ 也出现在再现概率的人群偏移分析中 |

**术语约定**：本讲用 $\mu_0,\sigma_0$ 表示原目标患者总体，$\mu_{new},\sigma_{new}$ 表示相似但不同的新总体；$\varepsilon=\mu_{new}-\mu_0$ 是**位置漂移**，$C=\sigma_{new}/\sigma_0$ 是**尺度比**；$\Delta$ 是**敏感度指数**。显著性水平本讲用 $\alpha$，以免和位置漂移 $\varepsilon$ 混淆；原书在 10.4 节把显著性水平也写成 $\varepsilon$，这是本章的一个符号坑（见问题 131）。

**一个提醒**：本章有三种「三」。10.1 节的三种外推场景是**人群场景**（成人→儿童、地区→地区、中心→中心）；10.3 节的三种情形是**模型假设**（$\varepsilon$ 随机/$C$ 固定、$\varepsilon$ 固定/$C$ 随机、两者都随机）。两组「三」不要混为一谈。

## 10.1 引言：外推的三种场景与两条路线

（印刷 241–242 / PDF 264–265）

FDA 要求新药上市至少有两项充分且良好对照的临床试验，目的不仅是重复验证，还包括提供**可推广性**的信息。书里把 generalizability 分成三种情况：

1. **同一药物、不同人群**：原目标人群是成人，结果能否推广到儿科或老年？
2. **同一药物、不同地区**：在欧美批准的产品，能否在亚太地区批准？民族因素会不会改变安全性/有效性？
3. **同一模型、不同中心**：在一个医学中心建立的观察性预测模型，能否用于另一个中心？

本章聚焦第一种，但方法可平移到后两种。这里要注意：**「相似但不同」不是「相同」**。监管要的不是「两个人群完全一样」——那既不可能也不必要——而是「差异大到什么程度，原来的效应量仍然站得住」。

### 10.1.1 ICH E5、一致性、再现性与敏感度指数

ICH E5 建立了接受国外临床数据的框架，但它没有明确定义原地区与新地区在剂量反应、安全性和有效性上的「相似性」。文献里有几条路线：

- **Shih（2001b）**：把新地区当作多中心试验中的一个新中心，用**中心间一致性**来定义相似性；
- **Shao 与 Chow（2002）**：提出**再现概率**与**可推广概率**，把桥接研究写成一个概率陈述；
- **Chow 等（2002）**：提出**敏感度指数**，用一个比值度量原地区与新地区之间的总体偏移；
- **Chow（2010）**：通过协变量连接两个总体的均值，评估阳性结果的可推广概率；
- **Chow 与 Chang（2006）**：用混合分布建模，把位置或尺度参数当作随机变量。

书里选择敏感度指数路线，理由很实际：**协变量往往不存在，或存在但不可观测**。如果所有相关的基线特征都能测到，回归调整是更自然的；但在跨地区、跨人群的审评里，常常只有汇总统计量，甚至只有文献数据。这时，用均值和标准差的偏移来刻画「还剩多少效应」，是一个最低限度可操作的方案。

### 10.1.2 两条路线：协变量调整 vs 敏感度指数

| 路线 | 需要什么 | 回答什么 | 局限 |
|---|---|---|---|
| 协变量调整 | 个体层协变量、效应-协变量模型 | 给定协变量后，新人群的预测效应 | 协变量缺失/不可测时失效；模型外推风险 |
| 敏感度指数 | 两个人人群的均值、标准差（或分段数据） | 标准化效应量的比值 | 只汇总位置/尺度，丢失分布形状与生物学信息 |
| 桥接试验 | 新人群的小样本 | 直接验证新人群的效应 | 成本高、样本量可能不足 |
| 一致性检验 | 多区域试验的分区域数据 | 区域间效应是否一致 | 低效能；区域样本量小 |

**教学评注**：这四条不是互斥的。监管实践里，敏感度指数更像是**筛选工具**：先用它判断「差异是否大到值得做桥接试验」，再用桥接试验或区域数据做正式验证。把敏感度指数当成批准与否的唯一依据，会高估一个汇总比值的证据强度。

## 10.2 目标患者总体迁移与敏感度指数

（印刷 242–243 / PDF 265–266）

设原目标患者总体为 $(\mu_0,\sigma_0)$，新总体为 $(\mu_{new},\sigma_{new})$。因为两个总体「相似但不同」，书里假设

$$
\mu_{new}=\mu_0+\varepsilon,\qquad \sigma_{new}=C\sigma_0,\qquad C>0.
$$

$\varepsilon$ 是位置参数的漂移（总体均值差），$C$ 是尺度参数的膨胀因子（总体标准差比）。标准化效应量（effect size）为

$$
E_1=\left|\frac{\mu_{new}}{\sigma_{new}}\right|
=\left|\frac{\mu_0+\varepsilon}{C\sigma_0}\right|
=\left|\Delta\right|\left|\frac{\mu_0}{\sigma_0}\right|
=\left|\Delta\right|E_0, \tag{10.1}
$$

其中

$$
\Delta=\frac{1+\varepsilon/\mu_0}{C}.
$$

$\Delta$ 就是**敏感度指数**（sensitivity index），度量新总体相对于原总体的标准化效应还剩多少。若 $\varepsilon=0$、$C=1$，则 $\Delta=1$、$E_1=E_0$，两个人人群的效应量相同。

**注意 (10.1) 的绝对值**：书里写 $E_1=|\Delta|E_0$。如果 $\mu_0>0$、$\mu_{new}>0$，$\Delta>0$，绝对值可以去掉；但如果均值跨零或效应方向相反，$\Delta$ 可能为负，这时「效应量」的方向已经变了，不能只看 $|\Delta|$ 接近 1 就宣布可外推。本章的例子都是正值，读公式时不要把这个便利条件当成一般情形。

### 10.2.1 等效判据：80%–120%

借用生物等效性评估的概念，书里说：如果 $|\Delta|$ 的置信区间落在 $E_0$ 的 $(80\%,120\%)$ 之内，就可以认为两个人群的效应量等效。因为 $E_0$ 是固定的，这等价于 $\Delta$ 的置信区间落在 $(0.8,1.2)$ 内（在 $\Delta>0$ 的前提下）。

这里有两个容易误读的地方：

1. **是置信区间，不是点估计**。$\hat\Delta=1.08$ 落在 $(0.8,1.2)$ 内，只能说明点估计在界内；如果区间很宽，跨出 1.2，仍然不能宣称等效。10.5 的三个例子正好暴露了这个问题。
2. **80%–120% 是预设的监管/临床界**，不是统计上推出来的。$\delta=20\%$ 是惯例，换成 10% 或 30%，结论会变；报告时必须写明 $\delta$ 的来源和预先设定。

### 10.2.2 掩蔽效应：均值变了，$\Delta$ 还可以是 1

书里特别提醒：位置漂移 $\varepsilon$ 与尺度变化 $C$ 之间存在**掩蔽效应（masking effect）**。位置偏移可能被变异度的膨胀或收缩抵消，结果是目标人群已经变了，敏感度指数却仍为 1。

看两个极端例子：

- $\varepsilon/\mu_0=+20\%$，$C=1.2$：新人群均值高 20%，但标准差也大 20%，$\Delta=1.2/1.2=1$；
- $\varepsilon/\mu_0=-20\%$，$C=0.8$：新人群均值低 20%，标准差也小 20%，$\Delta=0.8/0.8=1$。

这不是数学游戏，而是提醒：**「$\Delta=1$」不等于「两个总体相同」**。它只说明标准化效应相同；均值和标准差可以同时变化。反过来，均值相同但标准差变大，$\Delta<1$，效应量也会下降。监管审评如果只问「均值差多少」，会漏掉尺度变化；只问「$\Delta$ 是否接近 1」，又会漏掉分布形状和生物学差异。

表 10.1 是书里的敏感性汇总。原表列名写作「Inflation of Variability $\Delta$」和「Deflation of Variability $\Delta$」，但按数值反推，两列实际是 $C=1.2$（变异膨胀 20%）和 $C=0.8$（变异收缩 20%），不是 $\Delta$ 本身。下表逐格转录，并在列名里补上实际 $C$：

| $\varepsilon/\mu_0$ | $C=1.2$（膨胀 20%） | $C=0.8$（收缩 20%） |
|---:|---:|---:|
| −20% | 0.667 | 1.000 |
| −10% | 0.750 | 1.125 |
| −5% | 0.792 | 1.188 |
| 0% | 0.833 | 1.250 |
| 5% | 0.875 | 1.312 |
| 10% | 0.917 | 1.375 |
| 20% | 1.000 | 1.500 |

**复算**：$C=1.2$ 列用 $(1+\varepsilon/\mu_0)/1.2$，$C=0.8$ 列用 $(1+\varepsilon/\mu_0)/0.8$。例如 $\varepsilon/\mu_0=-5\%$：$.95/1.2=.7917\to.792$，$.95/.8=1.1875\to1.188$；$\varepsilon/\mu_0=5\%$：$1.05/1.2=.875$，$1.05/.8=1.3125\to1.312$（书里取 1.312，若按四舍五入应为 1.313，属于末位舍入）。`code/chapter-10.R` 的复算与表中 14 个值一致。

### 10.2.3 图 10.1：把掩蔽效应画出来

图 10.1 把 $\Delta$ 画成 $(\varepsilon/\mu_0,C)$ 平面上的热图：颜色越蓝 $\Delta$ 越小，越橙 $\Delta$ 越大；三条等高线分别是 $\Delta=0.8,1.0,1.2$。拖动滑块可以看同一个 $\Delta$ 如何对应不同的「均值+尺度」组合。

```html
<div class="viz" data-viz id="viz-10-shift">
  <div class="viz-head">
    <p class="viz-title">图 10.1　敏感度指数 Δ 的掩蔽效应（教学构造）</p>
    <p class="viz-sub">Δ=(1+ε/μ0)/C。横轴为均值相对漂移 ε/μ0，纵轴为尺度比 C=σnew/σ0。颜色越蓝 Δ 越小，越橙 Δ 越大；三条线为 Δ=0.8、1.0、1.2。默认「均值 +10%、SD +10%」正好落在 Δ=1 上。</p>
  </div>
  <div class="viz-body">
    <div class="viz-controls">
      <div class="ctl">
        <label for="v10a-preset">情景</label>
        <select id="v10a-preset">
          <option value="mask">均值 +10%，SD +10%（Δ=1）</option>
          <option value="mean">仅均值 +10%（Δ=1.1）</option>
          <option value="scale">仅 SD +10%（Δ=0.909）</option>
          <option value="negmask">均值 −10%，SD −10%（Δ=1）</option>
          <option value="outside">均值 +20%，SD −10%（Δ=1.333）</option>
          <option value="custom">自定义</option>
        </select>
      </div>
      <div class="ctl">
        <label for="v10a-e">均值漂移 ε/μ0</label>
        <input type="range" id="v10a-e" min="-30" max="30" step="1" value="10">
        <span class="ctl-val" id="v10a-e-val">+10%</span>
      </div>
      <div class="ctl">
        <label for="v10a-c">尺度比 C</label>
        <input type="range" id="v10a-c" min="0.70" max="1.50" step="0.01" value="1.10">
        <span class="ctl-val" id="v10a-c-val">1.10×</span>
      </div>
    </div>
    <div class="viz-legend">
      <span class="item"><span class="swatch" style="background:var(--series-1)"></span>Δ &lt; 1：效应缩小</span>
      <span class="item"><span class="swatch" style="background:var(--ink-3)"></span>Δ ≈ 1：不变/掩蔽</span>
      <span class="item"><span class="swatch" style="background:var(--series-2)"></span>Δ &gt; 1：效应放大</span>
    </div>
    <p class="viz-scroll-hint">窄屏可左右滑动查看完整图</p>
    <div id="v10a-fig" class="chart-scroll"></div>
    <div class="viz-readout prose" id="v10a-readout"></div>
  </div>
</div>
<script>
(function () {
  function init() {
    var host = document.getElementById("v10a-fig");
    if (!host || !window.RegStats) return;
    var P = window.RegStats;
    var eIn = document.getElementById("v10a-e");
    var cIn = document.getElementById("v10a-c");
    var eVal = document.getElementById("v10a-e-val");
    var cVal = document.getElementById("v10a-c-val");
    var preset = document.getElementById("v10a-preset");
    var read = document.getElementById("v10a-readout");

    function cssVar(name) {
      return getComputedStyle(document.documentElement).getPropertyValue(name).trim();
    }
    function hex2rgb(h) {
      h = h.replace("#", "");
      if (h.length === 3) h = h.split("").map(function (c) { return c + c; }).join("");
      var n = parseInt(h, 16);
      return [(n >> 16) & 255, (n >> 8) & 255, n & 255];
    }
    function mix(a, b, t) {
      return [
        Math.round(a[0] + (b[0] - a[0]) * t),
        Math.round(a[1] + (b[1] - a[1]) * t),
        Math.round(a[2] + (b[2] - a[2]) * t)
      ];
    }
    var blue = hex2rgb(cssVar("--series-1") || "#2a78d6");
    var orange = hex2rgb(cssVar("--series-2") || "#eb6834");
    var surface = hex2rgb(cssVar("--surface-1") || "#fdfefe");
    function heatColor(D) {
      var v = Math.max(-1, Math.min(1, (D - 1) / 0.4));
      var base = v < 0 ? blue : orange;
      // 先把颜色与背景混合成不透明色，避免半透明方块叠加产生条纹
      var c = mix(surface, base, 0.10 + 0.52 * Math.abs(v));
      return "rgb(" + c[0] + "," + c[1] + "," + c[2] + ")";
    }

    function draw() {
      var e = (+eIn.value) / 100;
      var C = +cIn.value;
      eVal.textContent = (e >= 0 ? "+" : "") + Math.round(e * 100) + "%";
      cVal.textContent = C.toFixed(2) + "×";

      var chart = new P.Chart(host, {
        height: 380,
        margin: { top: 24, right: 26, bottom: 56, left: 66 },
        xDomain: [-0.3, 0.3], yDomain: [0.7, 1.5],
        xTicks: 7, yTicks: 9,
        xTickValues: [-0.3, -0.2, -0.1, 0, 0.1, 0.2, 0.3],
        yTickValues: [0.7, 0.8, 0.9, 1.0, 1.1, 1.2, 1.3, 1.4, 1.5],
        xFormat: function (v) { return (v * 100).toFixed(0) + "%"; },
        yFormat: function (v) { return v.toFixed(2) + "×"; },
        xLabel: "均值相对漂移 ε/μ0",
        yLabel: "尺度比 C = σnew/σ0"
      });
      chart.setScales().axes();

      var nx = 36, ny = 36;
      var dx = 0.6 / nx, dy = 0.8 / ny;
      for (var i = 0; i < nx; i++) {
        for (var j = 0; j < ny; j++) {
          var ee = -0.3 + (i + 0.5) * dx;
          var cc = 0.7 + (j + 0.5) * dy;
          var DD = (1 + ee) / cc;
          chart.rect(-0.3 + i * dx, 0.7 + j * dy, dx * 1.02, dy * 1.02, {
            color: heatColor(DD)
          });
        }
      }

      [[0.8, "Δ=0.8"], [1.0, "Δ=1.0"], [1.2, "Δ=1.2"]].forEach(function (pair) {
        var D = pair[0], pts = [];
        for (var k = 0; k <= 120; k++) {
          var ee = -0.3 + 0.6 * k / 120;
          var cc = (1 + ee) / D;
          if (cc >= 0.7 && cc <= 1.5) pts.push([ee, cc]);
        }
        chart.line(pts, {
          color: "var(--ink-2)",
          width: 1.5,
          dash: D === 1 ? "6 4" : "3 4",
          opacity: 0.9
        });
      });

      chart.text(chart.x(0.15), chart.y(1.4375) - 10, "Δ=0.8", { color: "var(--ink-2)", size: 11, weight: 600 });
      chart.text(chart.x(0.13), chart.y(1.14) - 10, "Δ=1.0", { color: "var(--ink-2)", size: 11, weight: 600 });
      chart.text(chart.x(0.02), chart.y(0.85) - 10, "Δ=1.2", { color: "var(--ink-2)", size: 11, weight: 600 });

      chart.vline(e, { color: "var(--ink-3)", dash: "3 4" });
      chart.hline(C, { color: "var(--ink-3)", dash: "3 4" });
      chart.dots([[e, C]], { color: "var(--ink)", r: 5.5, ring: true });

      var D = (1 + e) / C;
      var inBand = D >= 0.8 && D <= 1.2;
      var mask = Math.abs(D - 1) < 0.001;
      read.innerHTML =
        "<span class='k'>ε/μ0=" + ((e >= 0 ? "+" : "") + Math.round(e * 100)) + "%，C=" + C.toFixed(2) + "×</span>：" +
        "<b>Δ=" + D.toFixed(3) + "</b>，即 E1/E0=" + D.toFixed(3) + "。" +
        "<br>点估计" + (inBand ? "落在" : "不在") + " 80%–120% 内；这只说明<strong>点估计</strong>的位置，不是区间估计。" +
        (mask ? "<br><b>恰好掩蔽：</b>均值与尺度同向变化，Δ=1；不能据此说两个总体相同。" : "") +
        "<br><span class='k'>读法</span>：等高线越密的地方，同样的 Δ 对应越多组合；监管结论要同时报告 ε、C 和 Δ，不能只报一个 Δ。";
    }

    preset.addEventListener("change", function () {
      var v = preset.value;
      if (v === "custom") return;
      var map = {
        mask: [10, 1.10],
        mean: [10, 1.00],
        scale: [0, 1.10],
        negmask: [-10, 0.90],
        outside: [20, 0.90]
      };
      var p = map[v];
      if (!p) return;
      eIn.value = p[0];
      cIn.value = p[1];
      draw();
    });
    [eIn, cIn].forEach(function (el) {
      el.addEventListener("input", function () {
        preset.value = "custom";
        draw();
      });
    });
    document.getElementById("viz-10-shift").__redraw = draw;
    draw();
  }
  if (document.readyState === "loading") document.addEventListener("DOMContentLoaded", init);
  else init();
})();
</script>
```

**图 10.1 读法**：

- 三条等高线都是直线：固定 $\Delta$ 时，$C=(1+\varepsilon/\mu_0)/\Delta$，所以 $C$ 与 $\varepsilon/\mu_0$ 是线性关系。线的斜率越大，说明同样的效应比例需要更大的尺度变化来抵消。
- 默认点 $(+10\%,1.10)$ 正好在 $\Delta=1$ 的虚线上：均值高 10%、标准差也大 10%，标准化效应完全不变。这是**掩蔽**，不是「两个总体相同」。
- 把 $C$ 从 1.10 拉到 1.20，$\Delta$ 从 1.00 降到 0.917；把 $\varepsilon/\mu_0$ 从 +10% 拉到 +20%、$C$ 保持 1.10，$\Delta$ 升到 1.091。$\Delta$ 对两个方向的敏感度不同，取决于当前所在的位置。
- 在 $\Delta=1$ 线上，均值可以高 20%、标准差也可以大 20%（右上角），或均值低 20%、标准差也小 20%（左下角）。**同一条线代表完全不同的两个总体**。

> **教学构造说明**：图 10.1 是按 $\Delta$ 的定义计算的示意图，不是原书图。原书只有 Table 10.1，没有编号图；本讲不复制原书图片。颜色刻度以 $\Delta=1$ 为中心，蓝/橙分别表示效应缩小/放大；这是教学配色，不是监管阈值。

## 10.3 敏感度指数的评估：三种随机性假设

（印刷 244–252 / PDF 267–275）

10.2 把 $\varepsilon$ 和 $C$ 当成固定的未知参数，用样本均值与样本标准差估计。现实中，位置漂移和尺度变化本身可能就是**随机变量**：新人群里各中心的均值不同，各分段的方差也不同。书里分成三种情形：

| 情形 | 假设 | 边际分布 | 定理 | 预测对象 |
|---|---|---|---|---|
| 1 | $\varepsilon$ 随机，$C$ 固定 | 混合正态 | 10.1 | 均值随机、方差固定 |
| 2 | $\varepsilon$ 固定，$C$ 随机 | 逆 Gamma 混合（**中心 t**） | 10.2 | 均值固定、方差随机 |
| 3 | 两者都随机 | 正态-逆 Gamma 混合（中心 t） | 10.3 | 均值与方差都随机 |

**关键观察**：三种情形的边际分布都不是非中心 t，而是**中心 t**（情形 1 是正态）。这一点与第 9 章的非中心 t 完全不同，读定理时不要混淆。位置随机只改变位置/尺度参数的方差，不产生非中心性；非中心性来自「备择均值偏离零」这个固定偏移，而本章的随机性是把偏移本身当成随机变量。

### 10.3.1 情形 1：$\varepsilon$ 随机、$C$ 固定（混合正态）

（印刷 244–246 / PDF 267–269）

设 $x\mid\mu\sim N(\mu,\sigma^2)$，$\mu\sim N(\mu_\mu,\sigma_\mu^2)$。原总体数据 $\{x_{0i},i=1,\ldots,n_0\}$ 的 MLE 是

$$
\hat\mu_0=\frac1{n_0}\sum_{i=1}^{n_0}x_{0i},\qquad
\hat\sigma_0^2=\frac1{n_0-1}\sum_{i=1}^{n_0}(x_{0i}-\hat\mu_0)^2. \tag{10.2}
$$

新总体的数据被分成 $m$ 段，每段 $n$ 个观测：$\{x_{ji},j=1,\ldots,m;i=1,\ldots,n\}$，$N_1=mn$。若段均值 $\mu_j$ 未知，把 $\mu_j$ 当作潜在变量，完整数据是 $(\boldsymbol x,\boldsymbol\mu)$。

**定理 10.1**：若 $X\mid\mu\sim N(\mu,\sigma^2)$、$\mu\sim N(\mu_\mu,\sigma_\mu^2)$，则

$$
X\sim N\!\left(\mu_\mu,\ \sigma^2+\sigma_\mu^2\right). \tag{10.3}
$$

**证明要点**：正态分布的特征函数是 $\phi_0(w)=\exp(iw\mu-\tfrac12\sigma^2w^2)$。对 $\mu$ 积分（交换积分顺序）得到

$$
\phi(w)=\int_{-\infty}^{\infty}e^{iw\mu-\frac12\sigma^2w^2}N(\mu;\mu_\mu,\sigma_\mu^2)\,d\mu
=\exp\!\left(iw\mu_\mu-\tfrac12(\sigma^2+\sigma_\mu^2)w^2\right),
$$

这正是 $N(\mu_\mu,\sigma^2+\sigma_\mu^2)$ 的特征函数。由特征函数唯一性，定理成立。

**教学评注**：这个证明用的是**特征函数**，不是密度卷积。书里把两步写在一起，读者容易以为「正态 + 正态 = 正态」是显然的；实际上关键是正态的特征函数在积分下保持同族。对非正态的 $\mu$ 分布，边际通常不再是正态。

由定理 10.1，完整数据的对数似然是

$$
\ell(\mu_\mu,\sigma^2,\sigma_\mu^2)
=-\frac n2\ln(2\pi\sigma^2)-\frac m2\ln(2\pi\sigma_\mu^2)
-\frac1{2\sigma^2}\sum_{j=1}^m\sum_{i=1}^{n}(x_{ji}-\mu_j)^2
-\frac1{2\sigma_\mu^2}\sum_{j=1}^m n(\mu_j-\mu_\mu)^2.
$$

（书里把第一项的 $n$ 写成 $n$、第二项的 $m$ 写成 $m$；若每段样本量为 $n_j$，则应改为 $\sum n_j$。本讲按等样本量 $n$ 表述，与书一致。）

若 $\mu_j$ 可观测（或直接用段均值），MLE 是

$$
\hat\mu_\mu=\frac1m\sum_{j=1}^m\hat\mu_j, \tag{10.4}
$$
$$
\hat\sigma_\mu^2=\frac1m\sum_{j=1}^m(\hat\mu_j-\hat\mu_\mu)^2, \tag{10.5}
$$
$$
\hat\sigma^2=\frac1{n_0}\sum_{j=1}^m\sum_{i=1}^{n}(x_{ji}-\hat\mu_j)^2, \tag{10.6}
$$

其中 $\hat\mu_j=\frac1n\sum_{i=1}^n x_{ji}$。**注意 (10.6) 的分母是 $n_0$**：书里用 $n_0$ 作为总样本量的记号，但前面 $n_0$ 是原总体的样本量，$N_1=mn$ 是新总体的样本量。这是一个记号冲突（见问题 123）。若按段内残差平方和除以总观测数，应为 $N_1$；书里写成 $n_0$，读者要按上下文判断。

于是 $\varepsilon$ 与 $C$ 的估计为

$$
\hat\varepsilon=\hat\mu_\mu-\hat\mu_0,\qquad
\hat C=\frac{\sqrt{\hat\sigma_\mu^2+\hat\sigma^2}}{\hat\sigma_0},
$$

其中 $\hat\sigma^2$ 是新总体段内方差的估计（即前面 $\hat\sigma_1^2$ 的位置）。$\hat\Delta$ 由 $\hat\varepsilon,\hat\mu_0,\hat C$ 代入定义得到。

**教学评注**：$\hat C$ 的分子是 $\sqrt{\hat\sigma_\mu^2+\hat\sigma^2}$，正好是定理 10.1 的边际标准差。这很自然：新总体的边际标准差包含「段间均值变异」和「段内残差」两部分，$C$ 是总标准差比，不是段内标准差比。**书里在 (10.6) 之后把 $\hat C$ 写成 $(\hat\sigma_\mu^2+\hat\sigma_1^2)/\hat\sigma_0^2$，是方差比；若直接代入 $\Delta$ 的定义会把 $C$ 平方。** 本讲按 10.2 的 $C=\sigma_{new}/\sigma_0$ 表述并开方，见问题 122。

#### EM 算法：段均值未知时

若段均值 $\mu_j$ 未知，用 EM。E 步计算后验

$$
E[\mu_j\mid x,\hat\theta]=\frac{n\hat\sigma_\mu^2\bar x_j+\hat\sigma^2\hat\mu_\mu}{n\hat\sigma_\mu^2+\hat\sigma^2},
\qquad
\mathrm{Var}[\mu_j\mid x,\hat\theta]=\frac{\hat\sigma^2\hat\sigma_\mu^2}{n\hat\sigma_\mu^2+\hat\sigma^2}.
$$

M 步更新

$$
\hat\mu_\mu=\frac1m\sum_j E[\mu_j\mid x],\qquad
\hat\sigma_\mu^2=\frac1m\sum_j\left(E[\mu_j\mid x]-\hat\mu_\mu\right)^2+\frac1m\sum_j\mathrm{Var}[\mu_j\mid x],
$$
$$
\hat\sigma^2=\frac1{mn}\left\{\sum_{j,i}(x_{ji}-E[\mu_j\mid x])^2+\sum_j n\,\mathrm{Var}[\mu_j\mid x]\right\}.
$$

**收缩效应**：后验均值是段均值 $\bar x_j$ 与总体均值 $\hat\mu_\mu$ 的加权平均，权重由 $n\hat\sigma_\mu^2$（段间信号）与 $\hat\sigma^2$（段内噪声）决定。段内样本量越小、段间变异越小，后验均值越向总体均值收缩。这是混合模型与「分别估计每段均值」的关键差别。

`code/chapter-10.R` 用一个教学构造的 5 段数据演示了这个收缩：真实段均值 $(0.40,0.35,0.31,0.31,0.35)$ 被收缩到 $(0.333,0.330,0.302,0.308,0.297)$ 附近，段间差异被部分抹平。这是**教学构造数据**，不是原书数据。

### 10.3.2 情形 2：$\varepsilon$ 固定、$C$ 随机（逆 Gamma 边际 t）

（印刷 247–249 / PDF 270–272）

设 $x\mid\sigma\sim N(\mu,\sigma^2)$，$\sigma^2\sim IG(\alpha,\beta)$（逆 Gamma 分布，密度 $\propto(\sigma^2)^{-\alpha-1}e^{-\beta/\sigma^2}$）。书里假设观测方差服从逆 Gamma，理由是「样本方差通常服从 Gamma 分布，其倒数服从逆 Gamma」。这个理由在贝叶斯语境下成立（逆 Gamma 是正态方差共轭先验），在频率语境下则是近似。

**定理 10.2**：若 $x\mid\sigma\sim N(\mu,\sigma^2)$、$\sigma^2\sim IG(\alpha,\beta)$，则

$$
f(x)=\frac{\Gamma\!\left(\alpha+\tfrac12\right)}{\Gamma(\alpha)\sqrt{2\pi\beta}}
\left[1+\frac{(x-\mu)^2}{2\beta}\right]^{-\left(\alpha+\frac12\right)}. \tag{10.7}
$$

**识别**：这是**中心 t 分布**，位置 $\mu$、尺度 $\sqrt{\beta/\alpha}$、自由度 $2\alpha$。书里写「where $\mu\in R$ is location parameter, $\sqrt{\beta/\alpha}$ is scale parameter and $2\alpha$ is the degree of freedom」——正确。但定理陈述下方有一句「That is, $x$ is a non-central $t$-distribution」，这是**错的**：没有非中心参数，分布关于 $\mu$ 对称，是中心 t（见问题 124）。

**证明要点**：把 $f(x\mid\sigma^2)f(\sigma^2)$ 对 $\sigma^2$ 积分，换元 $t=1/\sigma^2$，化为 Gamma 积分，得到 (10.12)。$x$ 的均值与方差是

$$
E(x)=\mu,\qquad \mathrm{Var}(x)=\frac{\beta}{\alpha-1}\quad(\alpha>1).
$$

#### EM 与 Newton-Raphson

完整数据 $z=(x,\sigma^2_{new})$，参数 $\theta_1=(\mu,\alpha,\beta)$。对数似然为

$$
\log f(z\mid\theta_1)=\sum_{j=1}^m\left(\frac{n_j}{2}+\alpha+1\right)\log\frac1{\sigma_j^2}
+m\alpha\log\beta-m\log\Gamma(\alpha)
-\sum_{j=1}^m\frac{2\beta+\sum_{i=1}^{n_j}(x_{ji}-\mu)^2}{2\sigma_j^2}. \tag{10.8}
$$

E 步：

$$
E\!\left[\frac1{\sigma_j^2}\Big|x,\hat\theta_1^{(t)}\right]
=\frac{\hat\alpha^{(t)}+n_j/2}{\hat\beta^{(t)}+\sum_i(x_{ji}-\hat\mu^{(t)})^2/2}
\equiv \hat V_{1j}^{(t)},
$$
$$
E\!\left[\log\frac1{\sigma_j^2}\Big|x,\hat\theta_1^{(t)}\right]
=\psi\!\left(\hat\alpha^{(t)}+n_j/2\right)
-\log\!\left(\hat\beta^{(t)}+\sum_i(x_{ji}-\hat\mu^{(t)})^2/2\right)
\equiv \hat V_{2j}^{(t)},
$$

其中 $\psi(\cdot)$ 是 digamma 函数（书里用 $\phi(*)$ 表示，但 $\phi$ 通常指正态密度，容易混淆；见问题 125）。M 步用 Newton-Raphson 迭代：

$$
\hat\mu^{(t+1)}=\frac{\sum_{j,i}x_{ji}\hat V_{1j}^{(t)}}{\sum_j n_j\hat V_{1j}^{(t)}}, \tag{10.9}
$$
$$
\hat\alpha^{(t+1)}=\hat\alpha^{(t)}
+\frac{\sum_j\hat V_{2j}^{(t)}-m\psi(\hat\alpha^{(t)})+m\log\hat\beta^{(t)}}
{m\psi'(\hat\alpha^{(t)})}, \tag{10.10}
$$
$$
\hat\beta^{(t+1)}=m\hat\alpha^{(t+1)}\Big/\sum_j\hat V_{1j}^{(t)}. \tag{10.11}
$$

收敛后，敏感度指数为

$$
\hat\Delta=\hat\sigma_0^2\left[1+(\hat\mu_{new}-\hat\mu_0)/\hat\mu_0\right]\Big/\hat\sigma_{new}^2, \tag{10.12}
$$

其中 $\hat\mu_{new}=\hat\mu$、$\hat\sigma_{new}^2=\hat\beta/(\hat\alpha-1)$。

**教学评注**：按 10.2 的定义 $C=\sigma_{new}/\sigma_0$，正确的估计应是

$$
\hat\Delta=\frac{\hat\sigma_0}{\hat\sigma_{new}}
\left[1+\frac{\hat\mu_{new}-\hat\mu_0}{\hat\mu_0}\right],
\qquad \hat\sigma_{new}^2=\frac{\hat\beta}{\hat\alpha-1}.
$$

书里 (10.12) 把比值写成 $\hat\sigma_0^2/\hat\sigma_{new}^2$，等于 $(\hat\sigma_0/\hat\sigma_{new})^2$，会把 $\Delta$ 平方；若按书里的方差比口径复现，必须开方。这是本章最直接的公式错误（见问题 126）。

### 10.3.3 情形 3：$\varepsilon$ 与 $C$ 都随机（正态-逆 Gamma 混合）

（印刷 250–252 / PDF 273–275）

设 $(\mu,\sigma^2)\sim N\text{-}\Gamma^{-1}(\mu_\mu,\nu,\alpha,\beta)$，即 $\sigma^2\sim IG(\alpha,\beta)$、$\mu\mid\sigma^2\sim N(\mu_\mu,\sigma^2/\nu)$。这里 $\nu$ 是「先验样本量」性质的精度参数：$\nu$ 越大，$\mu$ 越集中在 $\mu_\mu$ 附近。

**定理 10.3**：若 $x\mid\mu,\sigma^2\sim N(\mu,\sigma^2)$、$(\mu,\sigma^2)\sim N\text{-}\Gamma^{-1}(\mu_\mu,\nu,\alpha,\beta)$，则

$$
f(x)=\frac{\Gamma\!\left(\alpha+\tfrac12\right)}{\Gamma(\alpha)\sqrt{2\pi\beta(\nu+1)/\nu}}
\left[1+\frac{\nu(x-\mu_\mu)^2}{2\beta(\nu+1)}\right]^{-\left(\alpha+\frac12\right)}.
$$

识别：这是**中心 t**，位置 $\mu_\mu$、尺度 $\sqrt{\beta(\nu+1)/\nu}$、自由度 $2\alpha$。书里写「$x$ is a non-central $t$-distribution with a location parameter $\mu_{new}$, scale parameter $\beta(\nu+1)/\nu$ and the degree of freedom $2\alpha$」——同样把「中心」写成「非中心」；而且尺度写成 $\beta(\nu+1)/\nu$，少了平方根（见问题 124、127）。

书里给的方差是

$$
\mathrm{Var}(x)=\frac{\beta(\nu+1)}{\alpha\nu}.
$$

**复算**：按 t 分布的性质，若 $T\sim t_{2\alpha}$、$X=\mu_\mu+sT$，则 $\mathrm{Var}(X)=s^2\cdot\frac{2\alpha}{2\alpha-2}=s^2\frac{\alpha}{\alpha-1}$。代入 $s^2=\beta(\nu+1)/[\nu\alpha]$：

$$
\mathrm{Var}(X)=\frac{\beta(\nu+1)}{\nu\alpha}\cdot\frac{\alpha}{\alpha-1}
=\frac{\beta(\nu+1)}{\nu(\alpha-1)}.
$$

书里的方差公式少了 $(\alpha-1)$ 这个因子，把方差写小了。`code/chapter-10.R` 的数值模拟（$\alpha=8,\beta=1,\nu=5$）给出模拟方差 0.1719，正确值 0.1714，书里公式给 0.1500；模拟支持正确值。这是本章一个可验证的公式错误（见问题 128）。

#### EM：完整数据与 E 步

完整数据 $Z=(x,\mu_1,\sigma_1^2)$，参数 $\theta_2=(\mu_\mu,\nu,\alpha,\beta)$。对数似然为

$$
\log f(z\mid\theta_2)
=\sum_{j=1}^m\left(\frac{n_j+3}{2}+\alpha\right)\log\frac1{\sigma_j^2}
-\sum_{j=1}^m\frac{2\beta+\nu(\mu_j-\mu_\mu)^2}{2\sigma_j^2}
-\sum_{j=1}^m\sum_{i=1}^{n_j}\frac{(x_{ji}-\mu_j)^2}{2\sigma_j^2}
-m\log\Gamma(\alpha)+\frac m2\log\nu+m\alpha\log\beta.
$$

E 步需要三个期望：

$$
E\!\left[\frac1{\sigma_j^2}\Big|x,\hat\theta_2^{(t)}\right]
=\frac{\Gamma\!\left(\frac{n_j}{2}+\alpha^{(t)}+1\right)}
{\left[\hat\beta^{(t)}+\frac12\sum_i(x_{ji}-\bar x_j)^2
+\frac{\hat\nu^{(t)}n_j}{2(n_j+\hat\nu^{(t)})}(\bar x_j-\hat\mu_\mu^{(t)})^2\right]
\Gamma\!\left(\frac{n_j}{2}+\hat\alpha^{(t)}\right)}
\equiv\hat W_{1j}^{(t)},
$$
$$
E\!\left[\log\frac1{\sigma_j^2}\Big|x,\hat\theta_2^{(t)}\right]
=\psi\!\left(\frac{n_j}{2}+\hat\alpha^{(t)}\right)
-\log\!\left[\hat\beta^{(t)}+\frac12\sum_i(x_{ji}-\bar x_j)^2
+\frac{\hat\nu^{(t)}n_j}{2(n_j+\hat\nu^{(t)})}(\bar x_j-\hat\mu_\mu^{(t)})^2\right]
\equiv\hat W_{2j}^{(t)},
$$
$$
E\!\left[\frac{(\mu_j-c)^2}{\sigma_j^2}\Big|x,\hat\theta_2^{(t)}\right]
=\frac1{n_j+\hat\nu^{(t)}}+\left(\frac{\sum_i x_{ji}+\hat\nu^{(t)}\hat\mu_\mu^{(t)}}{n_j+\hat\nu^{(t)}}-c\right)^2\hat W_{1j}^{(t)}
\equiv\hat W_{3j}^{(t)}.
$$

M 步：

$$
\hat\mu_\mu^{(t+1)}=\sum_{j=1}^m\frac{\sum_i x_{ji}+\hat\nu^{(t)}\hat\mu_\mu^{(t)}}{n_j+\hat\nu^{(t)}}
\Big/\sum_{j=1}^m\hat W_{1j}^{(t)}, \tag{10.13}
$$
$$
\hat\nu^{(t+1)}=m\Big/\sum_{j=1}^m\hat W_{3j}^{(t)}, \tag{10.14}
$$
$$
\hat\alpha^{(t+1)}=\hat\alpha^{(t)}
+\frac{\sum_j\hat W_{2j}^{(t)}-m\psi(\hat\alpha^{(t)})+m\log\hat\beta^{(t)}}
{m\psi'(\hat\alpha^{(t)})}, \tag{10.15}
$$
$$
\hat\beta^{(t+1)}=m\hat\alpha^{(t+1)}\Big/\sum_{j=1}^m\hat W_{1j}^{(t)}. \tag{10.16}
$$

$\varepsilon$ 与 $C$ 的估计为

$$
\hat\varepsilon=\hat\mu_{new}-\hat\mu_0=\hat\mu_\mu^{(t+1)}-\hat\mu_0,\qquad
\hat C=\hat\sigma_{new}^2/\hat\sigma_0^2
=\hat\beta(\hat\nu+1)\big/(\hat\alpha\hat\nu\hat\sigma_0^2). \tag{10.17}
$$

**教学评注**：按 10.2 的 $C=\sigma_{new}/\sigma_0$，正确估计是

$$
\hat C=\frac{1}{\hat\sigma_0}
\sqrt{\frac{\hat\beta(\hat\nu+1)}{\hat\nu(\hat\alpha-1)}}.
$$

书里 (10.17) 把 $\hat C$ 写成方差比 $\hat\sigma_{new}^2/\hat\sigma_0^2=\hat\beta(\hat\nu+1)/(\hat\alpha\hat\nu\hat\sigma_0^2)$，既没有开方，又用了书里少了 $(\alpha-1)$ 的方差。两处误差会顺着链条传播到 $\Delta$ 的估计；复现书里数字时要注意这一点（见问题 126、128）。

### 10.3.4 图 10.2：三种边际分布的尾巴

图 10.2 把三种情形的边际密度画在一起：情形 1 是正态（最薄的尾），情形 2、3 是不同尺度的中心 t（尾巴更厚）。三种分布都设位置 $\mu=0.34$、名义标准差约 0.15，便于比较形状。

```html
<div class="viz" data-viz id="viz-10-mixture">
  <div class="viz-head">
    <p class="viz-title">图 10.2　三种情形的边际分布：正态 vs 中心 t（教学构造）</p>
    <p class="viz-sub">位置 μ=0.34、名义 SD≈0.15。情形 1（位置随机、尺度固定）边际为正态；情形 2、3（尺度随机）边际为中心 t，尾部更厚。拖动滑块看不同分位点上的密度差。</p>
  </div>
  <div class="viz-body">
    <div class="viz-controls">
      <div class="ctl">
        <label for="v10b-x">观察位置 x</label>
        <input type="range" id="v10b-x" min="0.00" max="0.80" step="0.01" value="0.75">
        <span class="ctl-val" id="v10b-x-val">0.75</span>
      </div>
    </div>
    <div class="viz-legend">
      <span class="item"><span class="swatch" style="background:var(--series-1)"></span>情形 1：正态</span>
      <span class="item"><span class="swatch" style="background:var(--series-2)"></span>情形 2：中心 t（df=8）</span>
      <span class="item"><span class="swatch" style="background:var(--series-3)"></span>情形 3：中心 t（尺度更大）</span>
    </div>
    <p class="viz-scroll-hint">窄屏可左右滑动查看完整图</p>
    <div id="v10b-fig" class="chart-scroll"></div>
    <div class="viz-readout prose" id="v10b-readout"></div>
  </div>
</div>
<script>
(function () {
  var XS = [0.0, 0.01, 0.02, 0.03, 0.04, 0.05, 0.06, 0.07, 0.08, 0.09, 0.10, 0.11, 0.12, 0.13, 0.14, 0.15, 0.16, 0.17, 0.18, 0.19, 0.20, 0.21, 0.22, 0.23, 0.24, 0.25, 0.26, 0.27, 0.28, 0.29, 0.30, 0.31, 0.32, 0.33, 0.34, 0.35, 0.36, 0.37, 0.38, 0.39, 0.40, 0.41, 0.42, 0.43, 0.44, 0.45, 0.46, 0.47, 0.48, 0.49, 0.50, 0.51, 0.52, 0.53, 0.54, 0.55, 0.56, 0.57, 0.58, 0.59, 0.60, 0.61, 0.62, 0.63, 0.64, 0.65, 0.66, 0.67, 0.68, 0.69, 0.70, 0.71, 0.72, 0.73, 0.74, 0.75, 0.76, 0.77, 0.78, 0.79, 0.80];
  var NORM = [0.2499, 0.2858, 0.3255, 0.3692, 0.4171, 0.4693, 0.5260, 0.5871, 0.6528, 0.7229, 0.7973, 0.8759, 0.9584, 1.0445, 1.1337, 1.2257, 1.3198, 1.4155, 1.5121, 1.6088, 1.7049, 1.7995, 1.8917, 1.9808, 2.0658, 2.1458, 2.2200, 2.2876, 2.3479, 2.4001, 2.4437, 2.4781, 2.5030, 2.5181, 2.5231, 2.5181, 2.5030, 2.4781, 2.4437, 2.4001, 2.3479, 2.2876, 2.2200, 2.1458, 2.0658, 1.9808, 1.8917, 1.7995, 1.7049, 1.6088, 1.5121, 1.4155, 1.3198, 1.2257, 1.1337, 1.0445, 0.9584, 0.8759, 0.7973, 0.7229, 0.6528, 0.5871, 0.5260, 0.4693, 0.4171, 0.3692, 0.3255, 0.2858, 0.2499, 0.2177, 0.1889, 0.1632, 0.1405, 0.1205, 0.1028, 0.0875, 0.0741, 0.0625, 0.0525, 0.0440, 0.0366];
  var T2 = [0.2766, 0.3067, 0.3397, 0.3760, 0.4158, 0.4593, 0.5066, 0.5581, 0.6139, 0.6742, 0.7391, 0.8086, 0.8828, 0.9617, 1.0450, 1.1326, 1.2241, 1.3191, 1.4171, 1.5174, 1.6191, 1.7215, 1.8234, 1.9237, 2.0212, 2.1147, 2.2029, 2.2845, 2.3582, 2.4228, 2.4773, 2.5208, 2.5524, 2.5716, 2.5780, 2.5716, 2.5524, 2.5208, 2.4773, 2.4228, 2.3582, 2.2845, 2.2029, 2.1147, 2.0212, 1.9237, 1.8234, 1.7215, 1.6191, 1.5174, 1.4171, 1.3191, 1.2241, 1.1326, 1.0450, 0.9617, 0.8828, 0.8086, 0.7391, 0.6742, 0.6139, 0.5581, 0.5066, 0.4593, 0.4158, 0.3760, 0.3397, 0.3067, 0.2766, 0.2493, 0.2246, 0.2022, 0.1820, 0.1638, 0.1474, 0.1325, 0.1192, 0.1072, 0.0964, 0.0867, 0.0780];
  var T3 = [0.3420, 0.3749, 0.4105, 0.4492, 0.4909, 0.5358, 0.5841, 0.6359, 0.6911, 0.7499, 0.8123, 0.8782, 0.9475, 1.0200, 1.0956, 1.1740, 1.2547, 1.3375, 1.4217, 1.5067, 1.5920, 1.6768, 1.7602, 1.8415, 1.9198, 1.9941, 2.0636, 2.1274, 2.1847, 2.2346, 2.2765, 2.3098, 2.3339, 2.3485, 2.3534, 2.3485, 2.3339, 2.3098, 2.2765, 2.2346, 2.1847, 2.1274, 2.0636, 1.9941, 1.9198, 1.8415, 1.7602, 1.6768, 1.5920, 1.5067, 1.4217, 1.3375, 1.2547, 1.1740, 1.0956, 1.0200, 0.9475, 0.8782, 0.8123, 0.7499, 0.6911, 0.6359, 0.5841, 0.5358, 0.4909, 0.4492, 0.4105, 0.3749, 0.3420, 0.3117, 0.2839, 0.2584, 0.2351, 0.2137, 0.1943, 0.1765, 0.1603, 0.1456, 0.1322, 0.1200, 0.1089];
  function init() {
    var host = document.getElementById("v10b-fig");
    if (!host || !window.RegStats) return;
    var P = window.RegStats;
    var xIn = document.getElementById("v10b-x");
    var xVal = document.getElementById("v10b-x-val");
    var read = document.getElementById("v10b-readout");
    function draw() {
      var x = +xIn.value;
      xVal.textContent = x.toFixed(2);
      var chart = new P.Chart(host, {
        height: 340,
        margin: { top: 24, right: 28, bottom: 54, left: 62 },
        xDomain: [0, 0.8], yDomain: [0, 3.0],
        xTicks: 6, yTicks: 4,
        xTickValues: [0, 0.1, 0.2, 0.3, 0.4, 0.5, 0.6, 0.7, 0.8],
        yTickValues: [0, 1, 2, 3],
        xFormat: function (v) { return v.toFixed(1); },
        yFormat: function (v) { return v.toFixed(0); },
        xLabel: "FEV1 变化（L）",
        yLabel: "密度（L⁻¹）"
      });
      chart.setScales().axes();
      function pts(arr) { return XS.map(function (xx, i) { return [xx, arr[i]]; }); }
      chart.line(pts(T3), { color: "var(--series-3)", width: 2.4 });
      chart.line(pts(T2), { color: "var(--series-2)", width: 2.4 });
      chart.line(pts(NORM), { color: "var(--series-1)", width: 2.4 });
      var i = Math.round(x * 100);
      i = Math.max(0, Math.min(NORM.length - 1, i));
      chart.vline(x, { color: "var(--ink-3)", dash: "3 4" });
      chart.dots([[x, NORM[i]]], { color: "var(--series-1)", r: 4.2, ring: true });
      chart.dots([[x, T2[i]]], { color: "var(--series-2)", r: 4.2, ring: true });
      chart.dots([[x, T3[i]]], { color: "var(--series-3)", r: 4.2, ring: true });
      read.innerHTML =
        "<span class='k'>x=" + x.toFixed(2) + " L 处</span>：正态 " + NORM[i].toFixed(3) +
        "；情形 2 的中心 t " + T2[i].toFixed(3) + "；情形 3 的中心 t " + T3[i].toFixed(3) + "。" +
        "<br>把滑块拖到 0.75：正态已降到约 0.09，两种 t 分布仍有 0.13–0.18；拖到 0.34（峰值附近）：三条曲线相差不大。" +
        "这就是「尺度随机」的代价：尾更厚，极端个体更多，用正态区间会低估风险。" +
        "<br><span class='k'>注意</span>：三条曲线的参数是为教学对齐过的（位置 0.34、名义 SD≈0.15），" +
        "不是书中的估计值；原书没有给出这种并列图。";
    }
    xIn.addEventListener("input", draw);
    document.getElementById("viz-10-mixture").__redraw = draw;
    draw();
  }
  if (document.readyState === "loading") document.addEventListener("DOMContentLoaded", init);
  else init();
})();
</script>
```

**图 10.2 读法**：

- 三种分布在峰值附近几乎重合，差别主要在尾部。位置 0.75 L 处，情形 3 的密度约为情形 1 的两倍；位置 0.10 L 处，情形 3 也更高。**只看均值/中位数，会漏掉尾部差异**。
- 情形 2 与情形 3 都是中心 t，但尺度不同：情形 3 的尺度 $\sqrt{\beta(\nu+1)/\nu}$ 比情形 2 的 $\sqrt{\beta/\alpha}$ 大（在相同 $\alpha,\beta$ 下），因为 $\mu$ 的随机性额外增加了方差。
- 自由度 $2\alpha$ 越小，t 尾越厚；$\alpha\to\infty$ 时中心 t 退化为正态。这解释了为什么书里在「样本量足够大」时可以用正态近似。

> **教学构造说明**：图 10.2 的三条曲线是按定理 10.1–10.3 的密度公式用 R 计算、再逐点嵌入的，不是原书图。参数为教学对齐设置，不代表哮喘试验的实际分布。

## 10.4 统计推断：把「点估计在界内」变成「区间在界内」

（印刷 253–258 / PDF 276–281）

10.2 只说了「如果 $|\Delta|$ 的置信区间落在 80%–120% 内，就认为等效」。10.4 把这句话写成假设、统计量与渐近分布。

### 10.4.1 假设 (10.18)–(10.19)

外推的原假设是「差异大到不可接受」：

$$
H_0:\Delta\le 1-\delta\ \text{ 或 }\ \Delta\ge 1+\delta
\quad\text{vs.}\quad
H_a:1-\delta<\Delta<1+\delta, \tag{10.18}
$$

其中 $\delta$ 是**可推广性界（generalizability margin）**。按生物等效性的惯例，书里取 $\delta=20\%$，即 $(1-\delta,1+\delta)=(0.8,1.2)$。

**注意假设置换的方向**：原假设是「不可推广」，备择是「可推广」。拒绝 $H_0$ 才有资格说「两个人群的效应量等效」。这与常见的优效性检验（原假设「无差异」）相反，和等效性检验（第 05 讲）一致。**不拒绝 $H_0$ 不等于证明不可推广**，只说明没有足够证据支持可推广。

对 $\Delta$ 取对数，假设变为

$$
H_{01}:\log\Delta\le\log(1-\delta)\ \text{ 或 }\ \log\Delta\ge\log(1+\delta)
\quad\text{vs.}\quad
H_{a1}:\log(1-\delta)<\log\Delta<\log(1+\delta). \tag{10.19}
$$

$\log$ 变换的好处是：$\Delta$ 的抽样分布偏斜，取对数后更接近正态；而且 $(0.8,1.2)$ 在 log 尺度上近似对称（$\log0.8=-0.223$，$\log1.2=0.182$，不完全对称，但比原尺度好）。

### 10.4.2 三种情形下的 $\log\hat\Delta$ 与渐近方差

书里对三种情形分别给出：

- **情形 1**（$\varepsilon$ 随机、$C$ 固定）：$\log\hat\Delta=\log\hat\mu_\mu-\frac12\log(\hat\sigma_\mu^2+\hat\sigma^2)-\log\hat\mu_0+\log\hat\sigma_0^2$；
- **情形 2**（$\varepsilon$ 固定、$C$ 随机）：$\log\hat\Delta=\log\hat\mu-\frac12\log\hat\beta+\frac12\log(\hat\alpha-1)-\log\hat\mu_0+\frac12\log\hat\sigma_0^2$；
- **情形 3**（两者都随机）：$\log\hat\Delta=\log\hat\mu_\mu-\frac12\log\hat\beta-\frac12\log(\hat\nu+1)+\frac12\log\hat\alpha+\frac12\log\hat\nu-\log\hat\mu_0+\frac12\log\hat\sigma_0^2$。

这些展开式本身按 10.3 的模型推导；注意情形 2 的 $\frac12\log(\hat\alpha-1)$ 符号：由 $\hat\sigma_{new}^2=\hat\beta/(\hat\alpha-1)$ 得 $-\frac12\log\hat\sigma_{new}^2=-\frac12\log\hat\beta+\frac12\log(\hat\alpha-1)$，符号正确。

**渐近正态**：书里假设 $\frac{n_0}{\sum n_j}\to\gamma$、$N_0,N_1\to\infty$，并给出

$$
\sqrt N\left(\log\hat\Delta-\log\Delta\right)\xrightarrow{d}N(0,\sigma^2),\qquad
\sigma^2=B\,\Sigma\,B^T, \tag{10.20}
$$

（(10.20) 是三种情形的通式写法；原书按情形分别给出 (10.20)–(10.22)，协方差矩阵 $\Sigma$ 与梯度 $B$ 不同。）

其中 $B$ 是 $\log\Delta$ 对参数的梯度，$\Sigma$ 是参数估计的协方差矩阵。三种情形的 $B$ 与 $\Sigma$ 不同：

| 情形 | 参数向量 | $B$ 的分量 |
|---|---|---|
| 1 | $(\mu_\mu,\sigma,\sigma_\mu,\mu_0,\sigma_0)$ | $(1/\mu_\mu,\ \sigma_\mu/(\sigma_\mu^2+\sigma^2),\ \sigma/(\sigma_\mu^2+\sigma^2),\ 1/\mu_0,\ 1/\sigma_0)$ |
| 2 | $(\mu_1,\beta,\alpha,\mu_0,\sigma_0)$ | $(1/\mu_1,\ 1/(2\beta),\ 1/(2(\alpha-1)),\ 1/\mu_0,\ 1/\sigma_0)$ |
| 3 | $(\mu_\mu,\nu,\alpha,\beta,\mu_0,\sigma_0)$ | $(1/\mu_\mu,\ 1/(2\nu)-1/(2(\nu+1)),\ 1/(2\alpha),\ -1/(2\beta),\ 1/\mu_0,\ 1/\sigma_0)$ |

**检查情形 1 的 $B$**：$\log\Delta=\log\mu_\mu-\frac12\log(\sigma_\mu^2+\sigma^2)-\log\mu_0+\log\sigma_0^2$。对 $\sigma_\mu$ 求导：$-\frac12\cdot\frac{2\sigma_\mu}{\sigma_\mu^2+\sigma^2}=-\frac{\sigma_\mu}{\sigma_\mu^2+\sigma^2}$；书里 $B_\varepsilon$ 的第二分量写的是**正号** $\sigma_\mu/(\sigma_\mu^2+\sigma^2)$。对 $\sigma$ 求导同理应为 $-\sigma/(\sigma_\mu^2+\sigma^2)$，书里也是正号。**符号与 $\log\sigma_0^2$ 项一致（正），但与 $-\frac12\log(\cdot)$ 项不一致**；这是书里的一个符号问题（见问题 129）。若 $\log\Delta$ 里用的是 $+\frac12\log(\hat\sigma_\mu^2+\hat\sigma^2)$（即 $\Delta$ 的分子是标准差而非方差），符号才对。这再次说明作者在 $C$ 的定义上混用了方差比与标准差比。

### 10.4.3 书里的检验规则与它的问题

书里给出检验统计量

$$
z=\frac{\sqrt N(\log\hat\Delta-\log\Delta_0)}{\sigma},
$$

并说「若 $-z_{\alpha/2}<z<z_{\alpha/2}$，拒绝 $H_{01}$，结论是可推广」。**这个规则不是等效性检验**。理由：

1. 它只检验 $\log\hat\Delta$ 是否**接近 $\log\Delta_0$**（通常 $\Delta_0=1$），即「点估计与 1 无显著差异」；不检验 $\Delta$ 是否落在 $(0.8,1.2)$ 内。
2. 「不拒绝 $\Delta=1$」在统计上**不能推出**「$\Delta$ 在 $(0.8,1.2)$ 内」。一个宽区间可以同时覆盖 1 和 1.5；点估计与 1 无显著差异，完全可能对应一个很宽的区间。
3. 正确的做法是**等效性检验**：把 $(0.8,1.2)$ 当作等效界，做 TOST，或直接构造 $\log\Delta$ 的 $100(1-2\alpha)\%$ 置信区间，检查它是否完全落在 $(\log0.8,\log1.2)$ 内。

书里在 10.2 节明确说「置信区间落在 $(80\%,120\%)$ 内」，但 10.4 节的检验规则却回到「与 1 无显著差异」。两处不一致（见问题 130）。本讲建议按 10.2 的区间准则执行；`code/chapter-10.R` 的复算也按区间准则。

**正确的 TOST 形式**（教学补充，不是书里的公式）：对 $\delta=20\%$、显著性水平 $\alpha$，在 $\log$ 尺度上做两个单侧检验：

$$
H_{0L}:\log\Delta\le\log0.8\quad\text{vs.}\quad H_{aL}:\log\Delta>\log0.8,
$$
$$
H_{0U}:\log\Delta\ge\log1.2\quad\text{vs.}\quad H_{aU}:\log\Delta<\log1.2.
$$

两个单侧检验都在水平 $\alpha$ 下显著时，拒绝「不可推广」，结论是可推广（在预设界下）。等价地，$\log\Delta$ 的 $100(1-2\alpha)\%$ 置信区间完全落在 $(\log0.8,\log1.2)$ 内。

### 10.4.4 图 10.3：区间准则 vs「与 1 无显著差异」

图 10.3 用近似计算把两种判定规则的差别画出来：横轴是真实 $\Delta$，纵轴是「判定为可推广」的概率。蓝线是按 10.2 的区间准则（90% CI 完全落在 $(0.8,1.2)$ 内）；橙线是书里 10.4.3 的 $z$ 检验（$|z|<z_{\alpha/2}$）。两条线的形状完全不同：区间准则在 $\Delta=1$ 处最高、向两侧下降；「与 1 无差异」只在 $\Delta$ 接近 1 时高，但在边界 $\Delta=0.8$ 或 $1.2$ 处仍可能给出很高的「可推广」概率——它根本没有「界」的概念。

```html
<div class="viz" data-viz id="viz-10-rule">
  <div class="viz-head">
    <p class="viz-title">图 10.3　区间准则 vs「与 1 无显著差异」（教学构造）</p>
    <p class="viz-sub">横轴为真实 Δ，纵轴为判定「可推广」的概率。蓝线：90% CI 完全落在 (0.8,1.2) 内；橙线：书里 |z|&lt;zα/2 的规则。两组各 n 人，位置项主导。橙线以 Δ=1 为中心，不把 0.8/1.2 当边界；n=150 时，真实 Δ=0.8 仍有 39.5% 概率被判可推广。它在 Δ=1 时不管区间多宽都接近 95%，这正是「与 1 无显著差异」不能替代等效性检验的原因。</p>
  </div>
  <div class="viz-body">
    <div class="viz-controls">
      <div class="ctl">
        <label for="v10c-n">每组样本量 n</label>
        <input type="range" id="v10c-n" min="40" max="1000" step="10" value="150">
        <span class="ctl-val" id="v10c-n-val">150</span>
      </div>
    </div>
    <div class="viz-legend">
      <span class="item"><span class="swatch" style="background:var(--series-1)"></span>90% CI 落入 (0.8,1.2)</span>
      <span class="item"><span class="swatch" style="background:var(--series-2)"></span>|z|&lt;zα/2（与 1 无显著差异）</span>
    </div>
    <p class="viz-scroll-hint">窄屏可左右滑动查看完整图</p>
    <div id="v10c-fig" class="chart-scroll"></div>
    <div class="viz-readout prose" id="v10c-readout"></div>
  </div>
</div>
<script>
(function () {
  var DS = [0.60, 0.62, 0.64, 0.66, 0.68, 0.70, 0.72, 0.74, 0.76, 0.78, 0.80, 0.82, 0.84, 0.86, 0.88, 0.90, 0.92, 0.94, 0.96, 0.98, 1.00, 1.02, 1.04, 1.06, 1.08, 1.10, 1.12, 1.14, 1.16, 1.18, 1.20, 1.22, 1.24, 1.26, 1.28, 1.30, 1.32, 1.34, 1.36, 1.38, 1.40];
  function init() {
    var host = document.getElementById("v10c-fig");
    if (!host || !window.RegStats) return;
    var P = window.RegStats;
    var nIn = document.getElementById("v10c-n");
    var nVal = document.getElementById("v10c-n-val");
    var read = document.getElementById("v10c-readout");
    // approximate scaling: z-power depends on sqrt(n); at other n, transform D via se ratio
    function seLogD(D, n) {
      var mu0 = 0.34, sd0 = 0.15;
      return Math.sqrt(sd0 * sd0 / (n * mu0 * mu0) +
                       sd0 * sd0 / (n * Math.pow(mu0 * D, 2)) +
                       1 / (n - 1));
    }
    function pnorm(z) {
      // Abramowitz-Stegun 7.1.26 erf approximation
      var t = 1 / (1 + 0.2316419 * Math.abs(z));
      var d = 0.3989423 * Math.exp(-z * z / 2);
      var p = d * t * (0.3193815 + t * (-0.3565638 + t * (1.781478 + t * (-1.821256 + t * 1.330274))));
      return z > 0 ? 1 - p : p;
    }
    function curves(n) {
      var ci = [], z = [];
      for (var i = 0; i < DS.length; i++) {
        var D = DS[i];
        var se = seLogD(D, n);
        ci.push(Math.max(0, Math.min(1, pnorm((Math.log(1.2) - Math.log(D)) / se - 1.645) -
                pnorm((Math.log(0.8) - Math.log(D)) / se + 1.645))));
        var zz = Math.log(D) / se;
        z.push(pnorm(1.96 - zz) - pnorm(-1.96 - zz));
      }
      return { ci: ci, z: z };
    }
    function draw() {
      var n = +nIn.value;
      nVal.textContent = n;
      var c = curves(n);
      var chart = new P.Chart(host, {
        height: 340,
        margin: { top: 24, right: 28, bottom: 54, left: 62 },
        xDomain: [0.6, 1.4], yDomain: [0, 1],
        xTicks: 5, yTicks: 4,
        xTickValues: [0.6, 0.8, 1.0, 1.2, 1.4],
        yTickValues: [0, 0.25, 0.5, 0.75, 1],
        xFormat: function (v) { return v.toFixed(1); },
        yFormat: function (v) { return (v * 100).toFixed(0) + "%"; },
        xLabel: "真实 Δ",
        yLabel: "判定可推广的概率"
      });
      chart.setScales().axes();
      chart.vline(0.8, { color: "var(--ink-3)", dash: "2 4" });
      chart.vline(1.2, { color: "var(--ink-3)", dash: "2 4" });
      chart.text(chart.x(0.8) + 4, chart.m.top + 12, "Δ=0.8", { color: "var(--ink-3)", size: 10.5 });
      chart.text(chart.x(1.2) + 4, chart.m.top + 12, "Δ=1.2", { color: "var(--ink-3)", size: 10.5 });
      var ciPts = DS.map(function (d, i) { return [d, c.ci[i]]; });
      var zPts = DS.map(function (d, i) { return [d, c.z[i]]; });
      chart.line(zPts, { color: "var(--series-2)", width: 2.6 });
      chart.line(ciPts, { color: "var(--series-1)", width: 2.6 });
      var im = 20; // D=1.0
      read.innerHTML =
        "<span class='k'>n=" + n + "，Δ=1.0</span>：区间准则 " + (c.ci[im] * 100).toFixed(1) +
        "%，z 规则 " + (c.z[im] * 100).toFixed(1) + "% 。" +
        "<br><span class='k'>Δ=0.8</span>：区间准则 " + (c.ci[10] * 100).toFixed(1) +
        "%，z 规则 " + (c.z[10] * 100).toFixed(1) + "%。" +
        "<br>z 规则在 Δ=1 时接近 95%，而且样本量越小越「稳定」——因为它只问「与 1 是否显著不同」，不问区间多宽；" +
        "区间准则在 Δ=1 时随 n 增大而上升，因为它要求整个区间都在 (0.8,1.2) 内。" +
        "<br><span class='k'>注意</span>：这只是近似（位置项主导、log 尺度正态、两个标准误近似独立），" +
        "不是精确的 TOST 效能；曲线形状用于对比两种判定逻辑，不是监管阈值。";
    }
    nIn.addEventListener("input", draw);
    document.getElementById("viz-10-rule").__redraw = draw;
    draw();
  }
  if (document.readyState === "loading") document.addEventListener("DOMContentLoaded", init);
  else init();
})();
</script>
```

**图 10.3 读法**：

- 橙线（$z$ 规则）在 $\Delta=1$ 附近约 95%，但它对「界」不敏感：$n=150$ 时，真实 $\Delta=0.8$ 仍有约 39.5% 的概率判定「可推广」，真实 $\Delta=1.2$ 约 51.1%。**在等效性检验的边界上，正确检验的 I 类错误应不超过 5%；39.5% 和 51.1% 说明 $z$ 规则不控制这个错误。** $n=40$ 时更糟：$\Delta=0.8$ 的「可推广」概率约 79.2%。
- 蓝线（区间准则）在 $\Delta=1$ 处最高，但 $n=150$ 时只有约 34.5%；$n=500$ 时才升到约 96%。这说明**区间准则很贵**：样本量不够时，它不会给你「可推广」的结论，哪怕真实 $\Delta=1$。这是诚实的保守，不是缺陷。
- 在边界 $\Delta=0.8$ 或 $1.2$ 处，蓝线约为 4%–5%（$n\ge150$），符合 5% 的 I 类错误控制；橙线则随 $n$ 变化，$n=40$ 时高达 79%–83%，$n=500$ 时才降到 5% 左右。**橙线的「95%」只是 $\Delta=1$ 处的点概率，不是整个原假设上的 size 控制。**
- 把 $n$ 从 500 降到 150 再降到 40：蓝线从约 96% 掉到 34.5% 再掉到 0（90% CI 根本不可能装进 0.8–1.2）；橙线在 $\Delta=1$ 始终保持约 95%。**样本量越小，z 规则越显得「有把握」，这正是它危险的地方。**

> **教学构造说明**：图 10.3 的曲线是按 log 尺度正态近似与 delta 方法计算的**教学近似**，不是精确的 TOST 效能，也不是原书图。原书没有给出这个对比；本讲做这个图，是为了让「区间准则 vs 与 1 无差异」的差别可见。

## 10.5 实例：哮喘试验的三种外推情景

（印刷 258–259 / PDF 281–282）

书里用 Chow 与 Chang（2006）的哮喘试验做例子。原试验是安慰剂对照，主要终点是 FEV1 相对基线的变化。原始数据不可得，书里按表 10.2 的汇总统计量**模拟**了数据；每种情形生成 10,000 个随机样本。**这不是原始数据，是模拟数据**；本讲的复算也只使用书中报告的估计值，不重建个体数据。

### 10.5.1 表 10.2 与数据生成设定

表 10.2 逐格转录如下（书注明来源：Chow 与 Chang 2006 表 2.3）：

| 组 | 基线 FEV1 范围 | 受试者数 | 基线 FEV1 均值 | FEV1 变化均值 | FEV1 变化 SD |
|---|---|---:|---:|---:|---:|
| 试验药 | 1.5–2.0 | 9 | 1.86 | 0.31 | 0.14 |
| 试验药 | 1.5–2.5 | 15 | 2.30 | 0.42 | 0.14 |
| 试验药 | 1.5–3.0 | 16 | 2.79 | 0.54 | 0.16 |
| 安慰剂 | 1.5–2.0 | 8 | 1.82 | 0.16 | 0.15 |
| 安慰剂 | 1.5–2.5 | 16 | 2.29 | 0.19 | 0.13 |
| 安慰剂 | 1.5–3.0 | 16 | 2.84 | 0.20 | 0.14 |

**观察**：基线均值随入组范围扩大而升高（1.86→2.30→2.79），说明「范围」不是随机分组，而是按基线分层；FEV1 变化均值也随之升高（0.31→0.42→0.54），提示基线越高的亚组效应越大。**用汇总表做外推时，这种分层结构会被忽略**；书里的模拟只用总均值与总 SD，不保留分层，这是一个重要的简化。

### 10.5.2 三种情形的生成参数与估计结果

| 情形 | 原总体 | 新总体的生成方式 | 段均值/段 SD | 书中 $\hat\mu_{new}$ | 书中 $\hat\sigma_{new}$ | 书中 $\hat\mu_0$ | 书中 $\hat\sigma_0$ | 书中 $\hat\Delta$ |
|---|---|---|---|---|---|---|---|---|
| 1：$\varepsilon$ 随机、$C$ 固定 | $N(0.34,0.15^2)$，$n_0=40$ | $N(\mu_j,0.143)$，$\mu_j\sim N(0.32,0.04)$，$j=1..5$，每段 8 人 | $\mu_j=0.3996,0.3526,0.3125,0.3102,0.3488$ | 0.3107 | 0.1370 | 0.3471 | 0.1652 | 1.0791 |
| 2：$\varepsilon$ 固定、$C$ 随机 | $N(0.34,0.15^2)$，$n_0=40$ | $N(0.32,\sigma_j^2)$，$\sigma_j^2\sim IG(8,1)$，$j=1..5$，每段 8 人 | $\sigma_j=0.1490,0.1005,0.1655,0.1234,0.0890$ | 0.3136 | 0.1546 | 0.3280 | 0.1546 | 1.0566 |
| 3：两者都随机 | $N(0.34,0.15^2)$，$n_0=40$ | $N(\mu_j,\sigma_j^2)$，$\sigma_j^2\sim IG(8,1)$、$\mu_j$ 与 $\sigma_j$ 对应 | $\sigma_j=0.1057,0.1590,0.0900,0.1085,0.1036$；$\mu_j=0.3417,-0.2132,0.5486,0.3410,0.1179$ | 0.3173 | 0.3024 | 0.3533 | 0.1591 | 0.4726 |

**复算 $\hat\Delta$（用表中报告的估计值）**：

- Case 1：$\hat\Delta=(\hat\mu_{new}/\hat\mu_0)/(\hat\sigma_{new}/\hat\sigma_0)=(0.3107/0.3471)/(0.1370/0.1652)=0.8951/0.8293=1.0794$；书里 1.0791，差 0.0003（舍入）。
- Case 2：$(0.3136/0.3280)/(0.1546/0.1546)=0.9561/1.000=0.9561$；**书里 1.0566，差 0.10**。反推：若要 $\hat\Delta=1.0566$ 且 $\hat\mu_0=0.3280$，$\hat\mu_{new}$ 需为 $0.3466$；或若 $\hat\mu_{new}=0.3136$，$\hat\mu_0$ 需为 $0.2968$。两组报告值都不支持 1.0566。若改用方差比公式 $\hat\Delta=(\hat\mu_{new}/\hat\mu_0)\cdot(\hat\sigma_0^2/\hat\sigma_{new}^2)$ 会更离谱（因为两 SD 相等，结果仍是 0.9561）。**Case 2 的 $\hat\Delta$ 与报告估计值不自洽**（见问题 133）。
- Case 3：$(0.3173/0.3533)/(0.3024/0.1591)=0.8981/1.9007=0.4725$；书里 0.4726，一致。

**结论的措辞**：书里对 Case 1、2 说「likely generalizable」，对 Case 3 说 «possibly not generalizable»。按点估计：

- Case 1 的 $\hat\Delta=1.079$ 落在 $(0.8,1.2)$ 内；
- Case 2 的 $\hat\Delta=0.956$ 也落在 $(0.8,1.2)$ 内（若接受书里 1.0566，也在内）；
- Case 3 的 $\hat\Delta=0.473$ 远低于 0.8，不在内。

但**点估计在界内不等于区间在界内**。`code/chapter-10.R` 用 delta 方法做了粗略的 90% 区间（教学近似，不是书里的信息矩阵）：

| 情形 | $\hat\Delta$ | SE$(\log\hat\Delta)$ | 近似 90% CI | 是否完全在 $(0.8,1.2)$ 内 |
|---|---:|---:|---|---|
| 1 | 1.079 | 0.198 | (0.780, 1.494) | 否（下界低于 0.8，上界高于 1.2） |
| 2 | 0.956 | 0.193 | (0.696, 1.313) | 否 |
| 3 | 0.473 | 0.283 | (0.297, 0.752) | 否（上界低于 0.8，方向相反） |

**读法**：在这个样本量（原 40 人、新 40 人）下，**三种情形都没有足够精度宣称「区间完全落在 80%–120% 内」**。Case 1、2 的点估计接近 1，但区间宽到跨出两侧；Case 3 的点估计已经远低于 0.8，区间也整个在 0.8 以下。书里只按点估计下结论，是本章最需要警惕的地方。

**样本量估算**：若要把 Case 1 的 90% CI 上端压到 1.2 以内，所需 SE 约 0.065；按方差 $\propto1/n$ 粗估，样本量要放大约 9.4 倍，每组约 375 人（`code/chapter-10.R` 第 6 节）。这解释了一个现实：**外推的区间估计往往比点估计更贵**；监管要求「区间在界内」时，样本量可能远大于原来的试验。

### 10.5.3 图 10.2 与本节的关系

图 10.2 的三种边际分布对应本节三种情形的**模型假设**，不是三个例子的估计结果。Case 1 的边际是正态（位置随机、尺度固定），Case 2、3 的边际是中心 t（尺度随机）。书里没有画出这三个边际分布；本讲用图 10.2 补齐，是为了让「为什么 Case 3 的 $\hat\sigma_{new}$ 大得多」有一个直观解释：尺度随机 + 位置随机会让边际方差更大，$\hat\sigma_{new}=0.3024$ 几乎是原总体 0.1591 的两倍。

## 10.6 结语：监管含义与未解问题

（印刷 259–260 / PDF 282–283）

书里的结语有三层：

1. **方法层**：本章只处理了三种情形（$\varepsilon$ 随机/$C$ 固定、$\varepsilon$ 固定/$C$ 随机、两者都随机）。还有其他情形没有解决，例如「相似与不同患者总体的随机划分」（用于评估位置漂移与尺度变化）、「分段数是随机变量」。
2. **数据层**：原目标总体与相似但不同总体之间的人口学/患者特征不平衡，可能对可推广性有正反两面影响。协变量调整需要协变量可观测；不可观测时，敏感度指数只是近似。
3. **监管层**：以 EGFR 酪氨酸激酶抑制剂吉非替尼（Iressa）为例。吉非替尼在日本和美国获批用于非小细胞肺癌（NSCLC）；EGFR 在肺癌组织中比邻近正常肺组织表达更高，但临床试验显示日本患者与以欧洲裔为主的人群反应率差异很大（27.5% vs 10.4%，Fukuoka 等 2003 的多中心 II 期试验）；Paez 等（2004）报告 EGFR 体细胞突变在日本 58 例未选择肿瘤中 15 例、美国 61 例中 1 例。**这种差异不是「均值漂移 + 尺度变化」能解释的**：它涉及突变频率、分子病理、民族/地理因素，敏感度指数只能提示「有差异」，不能解释「为什么」。

**教学评注**：EGFR 例子是本章最重要的限制。敏感度指数是一个**汇总统计量**，它把两个人人群压缩成两个均值和两个标准差；如果差异主要来自分布形状、亚组构成或生物学机制，$\Delta$ 可能接近 1，而实际疗效完全不同。监管审评里，$\Delta$ 应该和临床/生物学证据一起看，不能单独作为批准依据。

### 10.6.1 与第 9 章、第 11 章的接口

- **与第 9 章**：第 9 章的 $\Delta$ 是「人群偏移后的再现概率」的自变量；本章把 $\Delta$ 本身当作估计对象。第 9 章问「$\Delta=0.9$ 时再现概率多少」，本章问「$\Delta$ 是多少、区间多宽」。
- **与第 11 章**：第 11 章的一致性评价处理多区域试验的区域间差异；本章的敏感度指数是「两个总体」的汇总比较，第 11 章是「多个区域」的同时比较。两者都面对「相似但不同」的问题，但数据结构与假设不同。

## Appendix：信息矩阵与 Louis 方法

（印刷 260–262 / PDF 283–285）

Appendix 给出三种情形下参数估计的协方差矩阵，用于 10.4 的 delta 方法。核心是 **Louis（1982）方法**：含缺失/潜变量时，观测信息矩阵等于完全信息矩阵减去缺失信息的期望。

### A10.1 Louis 公式

$$
I_x(\theta_1)=E_{\theta_1}\{B(z,\theta_1)\mid z\in R\}
-E_{\theta_1}\{S(z,\theta_1)S^T(z,\theta_1)\mid z\in R\}
+S^*(x,\theta_1)S^{*T}(x,\theta_1), \tag{A10.1}
$$

其中 $S(z,\theta_1)$ 是完全数据对数似然的梯度，$B(z,\theta_1)$ 是负的二阶导数矩阵，$S^*(x,\theta_1)=E\{S(z,\theta_1)\mid z\in R\}$。在 EM 的最后一次迭代上计算即可；收敛时 $S^*(x,\theta_1)=0$，第三项消失。

**教学评注**：Louis 公式的实用价值在于：不需要对观测似然求二阶导，只需要完全数据的梯度/曲率与条件期望。对本章的混合模型，完全数据似然是正态 + 逆 Gamma 的乘积，梯度好写；观测似然是高维积分，直接求导很困难。这是 EM 类方法的标准配套。

### A10.2 情形 1 的梯度与曲率

$$
S^T(z,\theta_1)=\left(\sum_{j=1}^m\sum_{i=1}^{n_j}(x_{ji}-\mu)/\sigma_j^2,\ 
\sum_{j=1}^m\log\frac1{\sigma_j^2}+m\log\beta-m\psi(\alpha),\ 
\frac{m\alpha}{\beta}-\sum_{j=1}^m\frac1{\sigma_j^2}\right), \tag{A10.2}
$$

$$
B(z,\theta_1)=
\begin{pmatrix}
\sum_{j=1}^m\frac{n}{\sigma_j^2} & 0 & 0\\
0 & m\psi'(\alpha) & -\frac{m}{\beta}\\
0 & -\frac{m}{\beta} & \frac{m\alpha}{\beta^2}
\end{pmatrix}. \tag{A10.3}
$$

**注意**：(A10.2) 的第一分量对 $\mu$ 求导，这里的 $\mu$ 是情形 2 的**公共均值**（不是 $\mu_\mu$）；情形 2 没有段间随机效应，所以这个形式是正确的。书里 (A10.3) 左上角写 $\sum_j n/\sigma_j^2$；若各段样本量 $n_j$ 不同，应写 $n_j$，这是附录里的一个下标省略（见问题 135）。

$$
S^{*T}(z,\theta_1)=\left(\sum_{j=1}^m\sum_{i=1}^{n_j}\hat V_{1j}^{(t)}(x_{ji}-\mu),\ 
\sum_{j=1}^m\hat V_{2j}^{(t)}+m\log\beta-m\psi(\alpha),\ 
\frac{m\alpha}{\beta}-\sum_{j=1}^m\hat V_{1j}^{(t)}\right). \tag{A10.4}
$$

把 (A10.2)–(A10.4) 代入 (A10.1)，得到 $I_x(\theta_1)$；求逆得 $\mathrm{Cov}(\hat\theta_1)=I_x^{-1}(\hat\theta_1)$。

### A10.3 情形 3 的梯度与曲率

$$
S^T(z,\theta_2)=\left(\sum_{j=1}^m\frac{\nu(\mu_j-\mu_\mu)}{\sigma_j^2},\ 
-\sum_{j=1}^m\frac{(\mu_j-\mu_\mu)^2}{\sigma_j^2}+\frac{m}{2\nu}\sum_{j=1}^m\log\frac1{\sigma_j^2}
-m\psi(\alpha)+m\log\beta,\ 
-\sum_{j=1}^m\frac1{\sigma_j^2}+\frac{m\alpha}{\beta}\right), \tag{A10.5}
$$

$$
B(z,\theta_2)=
\begin{pmatrix}
\sum_{j=1}^m\frac{\nu}{\sigma_j^2} & -\sum_{j=1}^m\frac{\mu_j-\mu_\mu}{\sigma_j^2} & 0 & 0\\
-\sum_{j=1}^m\frac{\mu_j-\mu_\mu}{\sigma_j^2} & \frac{m}{2\nu^2} & 0 & 0\\
0 & 0 & m\psi'(\alpha) & -\frac{m}{\beta}\\
0 & 0 & -\frac{m}{\beta} & \frac{m\alpha}{\beta^2}
\end{pmatrix}, \tag{A10.6}
$$

$$
S^{*T}(x,\theta_2)=\left(\sum_{j=1}^m\left(\frac{\sum_i x_{ji}+\nu^{(t)}\mu^{(t)}}{n_j+\nu^{(t)}}-\mu_{new}\right)\nu\hat W_{1j}^{(t)},\ 
-\sum_{j=1}^m\frac{\hat W_{3j}^{(t)}}{2}+\frac{m}{2\nu},\ 
\sum_{j=1}^m\hat W_{2j}^{(t)}-m\psi(\alpha)+m\log\beta,\ 
-\sum_{j=1}^m\hat W_{1j}^{(t)}+\frac{m\alpha}{\beta}\right). \tag{A10.7}
$$

代入 (A10.1)，再对 $\theta_2=(\mu_{new},\nu,\alpha,\beta)$ 求逆，得到协方差矩阵。

**教学评注**：Appendix 的公式在书里是「黑箱式」给出的：读者可以照抄，但很难验证。本讲只指出两处可核对的问题：其一，(A10.3) 左上角的 $n$ 应为 $n_j$；其二，(A10.5) 的第二分量把 $\nu$ 的导数与 $\alpha$ 的导数混在一起——按完全数据似然，$\nu$ 的导数应是 $m/(2\nu)-\frac12\sum_j(\mu_j-\mu_\mu)^2/\sigma_j^2$，不应出现 $\sum_j\log(1/\sigma_j^2)$ 这一项。完整验证需要从完全数据似然重新求导，超出本章范围；`code/chapter-10.R` 没有实现 Appendix 的矩阵求逆，只做了 10.4–10.5 的数值复算。

## 案例：把「likely generalizable」拆成可审查的清单

**情景（教学构造，数字取书 10.5 的 Case 1）**：某药在成人中完成一项试验，原总体 $\hat\mu_0=0.3471$、$\hat\sigma_0=0.1652$（$n_0=40$）；准备外推到青少年。青少年数据分 5 个中心，每中心 8 人，$\hat\mu_{new}=0.3107$、$\hat\sigma_{new}=0.1370$。监管申报材料写：「敏感度指数 $\hat\Delta=1.079$，点估计落在 80%–120% 内，结论为可外推。」

**审查步骤**：

1. **人群定义**：青少年与原成人的年龄、体重、基线 FEV1 分布是否可比？如果青少年基线更低，均值差可能反映基线构成，不是药物反应差异。
2. **终点一致性**：两边的 FEV1 变化是否用同一测量规程、同一时间窗、同一基线定义？终点定义变了，$\mu$ 与 $\sigma$ 不可比。
3. **$\delta$ 预设**：20% 是谁定的？是否有临床/监管依据？如果临床可接受界是 15%，$\hat\Delta=1.079$ 的区间更不可能通过。
4. **模型假设**：$\varepsilon$ 随机还是 $C$ 随机？分段数 $m=5$、每段 $n=8$ 是预设的还是事后的？如果分段是事后按中心分的，段间变异可能被低估。
5. **区间估计**：$\hat\Delta$ 的 90% CI 是多少？按本讲近似是 $(0.78,1.49)$，跨出两侧；在这个精度下不能宣称「区间在 80%–120% 内」。
6. **估计方法**：用的是 (10.2) 的简单替换，还是 10.3 的混合模型/MLE？两种方法的 $\hat\Delta$ 不同，方差更不同。
7. **敏感性分析**：换 $\delta$、换模型（情形 1/2/3）、换分段方式，结论是否稳定？书里三种情形的 $\hat\Delta$ 分别是 1.079/1.057/0.473；Case 3 直接翻盘。**结论对模型假设非常敏感**，不能只报 Case 1。
8. **生物学/临床证据**：是否有 PK/PD、受体表达、突变频率等机制证据支持外推？EGFR 例子说明，汇总比值可能完全错过机制差异。
9. **监管结论的措辞**：「likely generalizable」是概率/倾向陈述，不是「已证明等效」。报告里应写「点估计在界内、区间跨界、需补充证据」，而不是「可外推」.
10. **样本量**：若监管要求区间在界内，需要多大样本？本讲估算每组约 375 人；原试验 40+40 人远不够。

**结论**：书里的 Case 1 只能支持「点估计在界内，值得进一步评估」，不能支持「已证明可外推」。把「likely」当成「已证明」，是外推论证中最常见的越界。

> **数据说明**：本案例的数字来自书 10.5.1（原书模拟数据），但审查清单、区间近似与样本量估算是本讲的教学补充。原书没有给出置信区间与 TOST；本讲的区间是 delta 方法的教学近似，不是原书结果。

## 练习

> 先自己写，再展开答案。计算题允许用 R；答案里的数字来自 `code/chapter-10.R` 的复算（教学实现，不是原书代码/SAS 输出）。

### 练习 1　敏感度指数与掩蔽

设原总体 $\mu_0=0.35$、$\sigma_0=0.16$。新总体 $\mu_{new}=0.385$、$\sigma_{new}=0.192$。

1. 求 $\varepsilon$、$C$、$\Delta$。
2. 这个 $\Delta$ 说明两个总体「等效」吗？请用一句话解释掩蔽效应。
3. 若 $\sigma_{new}$ 改为 $0.16$，$\Delta$ 是多少？

<details><summary>答案</summary>

1. $\varepsilon=0.385-0.35=0.035$，$\varepsilon/\mu_0=0.10$；$C=0.192/0.16=1.2$；$\Delta=(1+0.10)/1.2=0.9167$。
2. 不能。$\Delta=0.917$ 说明标准化效应比原总体小约 8.3%，但**标准化效应不变**并不等于两个总体相同；若 $\sigma_{new}$ 也按同比例增大（$C=1.1$），$\Delta$ 会是 1，均值 +10% 被尺度 +10% 抵消，这就是掩蔽效应。
3. $\Delta=1.10/1.00=1.10$，即均值升高 10% 使效应量放大 10%。

</details>

### 练习 2　表 10.1 的复算

用 $\Delta=(1+\varepsilon/\mu_0)/C$ 复算表 10.1 中 $\varepsilon/\mu_0=-10\%$ 与 $+10\%$ 两行（$C=1.2$ 与 $C=0.8$），并说明为什么「膨胀」列的值都小于 1、「收缩」列的值都大于 1（除 $+20\%$ 行外）。

<details><summary>答案</summary>

$-10\%$：$0.9/1.2=0.750$，$0.9/0.8=1.125$；$+10\%$：$1.1/1.2=0.917$，$1.1/0.8=1.375$。与表中 0.750/1.125、0.917/1.375 一致。膨胀列 $C=1.2>1$，分母放大，若分子不超过 1.2（$\varepsilon/\mu_0\le20\%$），$\Delta\le1$；收缩列 $C=0.8<1$，分母缩小，若分子不低于 0.8（$\varepsilon/\mu_0\ge-20\%$），$\Delta\ge1$。$+20\%$ 行膨胀列 $1.2/1.2=1$ 是两条线的交点。

</details>

### 练习 3　混合正态的边际

设 $x\mid\mu\sim N(\mu,0.14^2)$、$\mu\sim N(0.32,0.04^2)$。

1. 写出 $x$ 的边际分布。
2. 计算边际标准差。
3. 若把 $\sigma_\mu$ 从 0.04 增到 0.08，边际标准差变成多少？说明什么？

<details><summary>答案</summary>

1. $x\sim N(0.32,\ 0.14^2+0.04^2)$。
2. $\sqrt{0.0196+0.0016}=\sqrt{0.0212}=0.1456$。
3. $\sqrt{0.0196+0.0064}=\sqrt{0.0260}=0.1612$。段间均值变异增大，边际方差变大；即使段内方差不变，$C$ 也会变大，$\Delta$ 下降。

</details>

### 练习 4　定理 10.2 的识别

写出定理 10.2 的密度，指出它的位置、尺度、自由度，并说明为什么它不是非中心 t。若 $\alpha=8$、$\beta=1$、$\mu=0.32$，求均值与方差。

<details><summary>答案</summary>

密度为 $f(x)=\frac{\Gamma(\alpha+1/2)}{\Gamma(\alpha)\sqrt{2\pi\beta}}[1+(x-\mu)^2/(2\beta)]^{-(\alpha+1/2)}$。位置 $\mu$，尺度 $\sqrt{\beta/\alpha}$，自由度 $2\alpha=16$。它关于 $\mu$ 对称，没有非中心参数；非中心 t 的密度不对称，且依赖非中心参数 $\delta$。均值 $\mu=0.32$，方差 $\beta/(\alpha-1)=1/7=0.1429$。

</details>

### 练习 5　定理 10.3 的方差

用 $\alpha=8$、$\beta=1$、$\nu=5$ 计算定理 10.3 的边际方差：先按书里的公式，再按正确的 t 分布推导，并说明哪个与模拟一致。

<details><summary>答案</summary>

书里公式：$\beta(\nu+1)/(\alpha\nu)=6/40=0.1500$。正确值：$\beta(\nu+1)/[\nu(\alpha-1)]=6/35=0.1714$。`code/chapter-10.R` 的 40 万次模拟给出 0.1719，支持正确值；书里公式少了 $(\alpha-1)$。

</details>

### 练习 6　假设的方向

写出 (10.18) 的原假设与备择假设，说明「拒绝 $H_0$」与「不拒绝 $H_0$」各意味着什么。为什么不能把「不拒绝 $H_0$」写成「证明不可推广」？

<details><summary>答案</summary>

$H_0:\Delta\le0.8$ 或 $\Delta\ge1.2$；$H_a:0.8<\Delta<1.2$。拒绝 $H_0$ 意味着数据支持「$\Delta$ 在界内」，可以宣称可推广；不拒绝只意味着「没有足够证据说它在界内」，可能是因为效应真的在界外，也可能是因为样本量不足、区间太宽。后者不能推出「不可推广」，正如优效性检验不拒绝 $H_0$ 不能证明「无效」。

</details>

### 练习 7　书里的 z 规则

书里 10.4 用 $z=\sqrt N(\log\hat\Delta-\log\Delta_0)/\sigma$，并说 $|z|<z_{\alpha/2}$ 时拒绝 $H_{01}$。请构造一个反例：$\hat\Delta=1$、$\sigma$ 很大，使 $|z|<1.96$，但 90% CI 远超出 $(0.8,1.2)$。

<details><summary>答案</summary>

取 $\hat\Delta=1$、$\sqrt N\sigma=0.5$（即 $\log\hat\Delta$ 的 SE 为 0.5）。$z=0$，$|z|<1.96$，按书里的规则「拒绝 $H_{01}$、可推广」。但 90% CI 是 $\exp(\pm1.645\times0.5)=(0.439,2.278)$，远远超出 $(0.8,1.2)$。这说明「与 1 无显著差异」不能替代「区间在界内」；书里的规则在宽区间时给出错误的「可推广」结论。

</details>

### 练习 8　Case 2 的不自洽

书里 Case 2 报告 $\hat\mu_{new}=0.3136$、$\hat\sigma_{new}=0.1546$、$\hat\mu_0=0.3280$、$\hat\sigma_0=0.1546$、$\hat\Delta=1.0566$。按定义复算 $\hat\Delta$，指出矛盾，并给出两种可能的解释。

<details><summary>答案</summary>

$\hat\Delta=(0.3136/0.3280)/(0.1546/0.1546)=0.9561$，不是 1.0566。可能的解释：（a）书中某个估计值印错（例如 $\hat\mu_{new}$ 应为 0.3466，或 $\hat\mu_0$ 应为 0.2968）；（b）书中 $\hat\Delta$ 用了不同的公式或不同的中间量（例如把 $C$ 写成方差比再取倒数），但两 SD 相等时方差比也是 1，仍得 0.9561。无论哪种，读者无法用报告值复现 1.0566，必须回到原始模拟或作者代码。

</details>

### 练习 9　区间与样本量

用 Case 1 的 $\hat\Delta=1.079$、SE$(\log\hat\Delta)=0.198$，求 90% CI；若要把上端压到 1.2 以内，SE 需降到多少？样本量约需放大几倍？

<details><summary>答案</summary>

90% CI：$\exp(0.076\pm1.645\times0.198)=(0.780,1.494)$。上端 $\le1.2$ 需 $\log1.2-\log1.079=0.106$ 对应 $1.645\times\text{SE}$，即 SE $\le0.0645$。方差按 $1/n$ 缩放：$(0.198/0.0645)^2\approx9.4$，每组约 375 人（原 40 人）。

</details>

### 练习 10　审查一段外推结论

某申报材料写：「$\hat\Delta=0.95$，落在 80%–120% 内，且与 1 无显著差异（$p>0.05$），故两总体等效。」请列出至少三条问题。

<details><summary>答案</summary>

（1）「落在界内」说的是点估计，不是区间；需要报告 $\hat\Delta$ 的置信区间并检查是否完全在 $(0.8,1.2)$ 内。（2）「与 1 无显著差异」是优效性/差异性检验的逻辑，不能推出等效；不拒绝 $H_0$ 可能只是样本量不足。（3）缺少 $\delta$ 的预设依据、模型假设（$\varepsilon$/$C$ 哪个随机）、人群定义与终点一致性。（4）若用的是书里 10.4 的 $z$ 规则，需说明它不是 TOST；应改用区间准则或 TOST 重做。

</details>

### 自检 1

用自己的话解释：为什么 $\Delta=1$ 不能推出「两个总体相同」？举一个书里的例子。

<details><summary>参考答案</summary>

$\Delta$ 只比较标准化效应 $(1+\varepsilon/\mu_0)/C$，不比较原始均值与标准差。若均值 +20%、标准差也 +20%，$\Delta=1$，但两个总体的位置和尺度都变了。书里 10.2 的掩蔽效应就是例子：$\varepsilon/\mu_0=+20\%$、$C=1.2$ 给 $\Delta=1$。所以 $\Delta=1$ 是「标准化效应相同」，不是「分布相同」。

</details>

### 自检 2

三种情形（10.3.1–10.3.3）的边际分布分别是什么？为什么都不是非中心 t？

<details><summary>参考答案</summary>

情形 1：正态 $N(\mu_\mu,\sigma^2+\sigma_\mu^2)$；情形 2：中心 t（自由度 $2\alpha$，位置 $\mu$，尺度 $\sqrt{\beta/\alpha}$）；情形 3：中心 t（自由度 $2\alpha$，位置 $\mu_\mu$，尺度 $\sqrt{\beta(\nu+1)/\nu}$）。非中心 t 需要一个固定的非中心参数（备择均值/标准差），而本章的随机性是把位置/尺度本身当成随机变量；积分掉随机效应后，分布关于位置参数对称，所以是中心 t。

</details>

### 自检 3

书里 Case 3 的 $\hat\Delta=0.473$，结论是「possibly not generalizable」。如果你要把这个结论写进申报材料，还需要补充什么？

<details><summary>参考答案</summary>

至少补充：（1）$\hat\Delta$ 的置信区间（点估计 0.473 已远低于 0.8，但仍需区间）；（2）三种情形的对比与选择依据（Case 1/2 的 $\hat\Delta$ 接近 1，为什么选 Case 3？）；（3）人群差异的临床/生物学解释（是均值漂移、尺度变化，还是分布形状/亚组构成？）；（4）敏感性分析（换 $\delta$、换分段、换先验）；（5）是否需要桥接试验或额外数据。单凭一个 $\hat\Delta$ 不能下「不可推广」的结论。

</details>

## 英汉术语

| 英文 | 中文 | 备注 |
|---|---|---|
| extrapolation | 外推 | 把原总体的结论推广到新总体 |
| generalizability | 可推广性 | 结论适用于新人群/地区/中心的程度 |
| bridging study | 桥接研究 | 在新人群中验证外推的试验 |
| consistency | 一致性 | 多区域/多中心间效应一致 |
| target patient population | 目标患者总体 | 监管关注的目标人群 |
| location shift | 位置漂移 | $\varepsilon=\mu_{new}-\mu_0$ |
| scale change / inflation factor | 尺度变化/膨胀因子 | $C=\sigma_{new}/\sigma_0$ |
| sensitivity index | 敏感度指数 | $\Delta=(1+\varepsilon/\mu_0)/C$ |
| effect size | 效应量 | 标准化均值（此处为 $\mu/\sigma$） |
| masking effect | 掩蔽效应 | 位置与尺度同向变化互相抵消 |
| equivalence margin | 等效界 | 此处 $(1-\delta,1+\delta)$，$\delta=20\%$ |
| generalizability margin | 可推广性界 | $\delta$ |
| mixed normal distribution | 混合正态分布 | 定理 10.1 |
| inverse gamma distribution | 逆 Gamma 分布 | 方差随机时的先验/分布 |
| normal-scaled inverse gamma | 正态-逆 Gamma | 定理 10.3 的联合分布 |
| non-central t | 非中心 t | 书里误称；实际是中心 t |
| central t | 中心 t | 关于位置对称的 t 分布 |
| EM algorithm | EM 算法 | E 步条件期望、M 步最大化 |
| E-step / M-step | E 步/M 步 | EM 的两步 |
| Newton-Raphson | 牛顿-拉夫逊 | 求 $\alpha$ 的数值迭代 |
| Louis method | Louis 方法 | 含缺失数据的信息矩阵 |
| observed information | 观测信息 | $I_x(\theta)$ |
| complete-data likelihood | 完全数据似然 | 含潜变量的似然 |
| delta method | delta 方法 | 变换后方差近似 |
| TOST | 双单侧检验 | 等效性检验的标准做法 |
| confidence interval inclusion | 置信区间包含 | 区间完全落在界内 |
| type I error | I 类错误 | 错误宣称可推广 |
| power | 效能 | 正确宣称可推广的概率 |
| design effect | 设计效应 | 分段/整群抽样的方差膨胀 |
| shrinkage | 收缩 | 后验均值向总体均值靠拢 |
| digamma function | digamma 函数 | $\psi(x)=d\log\Gamma(x)/dx$ |

## 易错点

1. **把 $\Delta=1$ 当「两个总体相同」**：$\Delta$ 只比较标准化效应；位置和尺度可以同时变化（掩蔽）。
2. **只报点估计，不报区间**：「点估计在 80%–120% 内」不等于「区间在界内」；10.5 的三个例子区间都跨出。
3. **把书里 10.4 的 $z$ 规则当等效性检验**：它只检验「与 1 无显著差异」，不保护 80%–120% 的界。
4. **把中心 t 写成非中心 t**：定理 10.2、10.3 的边际分布关于位置对称，没有非中心参数。
5. **忽略 $C$ 的方差比/标准差比混用**：书里 (10.12)、(10.17) 用方差比，定义用标准差比，直接代入会把 $\Delta$ 平方。
6. **照抄定理 10.3 的方差**：书里少了 $(\alpha-1)$，模拟支持修正值。
7. **Case 2 的 $\hat\Delta$ 直接引用**：报告估计值复算得 0.956，不是 1.0566；引用前要复算。
8. **把三种情形当成「三种例子」**：三种情形是模型假设；10.5 的三个 Case 是按三种假设生成的模拟数据。
9. **忽略分段/分层结构**：表 10.2 按基线范围分层，书里模拟只用总均值与总 SD，分层信息被抹掉。
10. **把 $\delta=20\%$ 当固定标准**：$\delta$ 应由临床/监管预设；换 $\delta$ 结论可能变。
11. **把 $\hat\sigma_{new}$ 当段内 SD**：情形 1 的边际 SD 包含段间变异；$C$ 是总标准差比。
12. **EM 只跑几步就停**：E 步/M 步需要收敛；书里说「(t+1) 次迭代收敛」是假设，不是保证。
13. **$n_0$ 与 $N_1$ 混用**：(10.6) 的分母写 $n_0$，但求和覆盖新总体的 $N_1=mn$ 个观测；这是记号冲突。
14. **把 Appendix 当可复现的推导**：Appendix 是黑箱式公式，未给完整求导；两处可核对的问题见问题 135–136。
15. **显著性水平写成 $\varepsilon$**：书里 10.4 用 $\varepsilon$ 表示显著性水平，与位置漂移 $\varepsilon$ 冲突；本讲用 $\alpha$。
16. **$|z|<z_{\alpha/2}$ 的方向**：这是「不拒绝」，不是「等效」；等效性检验要两个单侧都显著。
17. **忽略生物学/机制证据**：EGFR 例子说明汇总比值可能完全错过机制差异。
18. **把「likely generalizable」当「已证明」**：这是倾向陈述，不是监管结论。
19. **样本量按点估计算**：区间准则需要的样本量可能远大于点估计准则；Case 1 约需 9 倍。
20. **用方差比估计 $\Delta$ 后忘记开方**：书里 (10.12) 的公式若不修正，$\hat\Delta$ 会系统性偏大或偏小。

## 原书问题记录（第 119–136 条）

以下问题均对照英文 PDF（印刷 241–262 / PDF 264–285）；条号接第 9 章的 118。

119. **表 10.1 列名与内容不符**：PDF 266 表头写「Inflation of Variability $\Delta$」与「Deflation of Variability $\Delta$」，但两列数值实际是 $C=1.2$ 与 $C=0.8$ 时的 $\Delta$，不是「$\Delta$ 的膨胀/收缩」。列名应改为「$\Delta$ when $C=1.2$」与「$\Delta$ when $C=0.8$」。
120. **表 10.1 的 $+5\%$ 行末位舍入**：$1.05/0.8=1.3125$，表里写 1.312，四舍五入应为 1.313。不影响结论。
121. **式 (10.1) 的绝对值**：$E_1=|\Delta|E_0$ 在 $\mu_0,\mu_{new}>0$ 时可去掉绝对值；书里未说明符号条件，读者可能把 $|\Delta|$ 与 $\Delta$ 混用。
122. **$C$ 的定义在正文与公式间不一致**：10.2 定义 $C=\sigma_{new}/\sigma_0$（标准差比），但 10.3.1 的 $\hat C=(\hat\sigma_\mu^2+\hat\sigma_1^2)/\hat\sigma_0^2$ 是方差比；两处相差一个平方，代入 $\Delta$ 会把结果平方。
123. **式 (10.6) 的分母 $n_0$**：求和覆盖新总体的 $N_1=mn$ 个观测，分母却写 $n_0$（原总体样本量）；若 $n_0\ne N_1$，$\hat\sigma^2$ 不是无偏/一致的 MLE。应为 $N_1$。
124. **定理 10.2、10.3 的边际分布被称作「非中心 t」**：PDF 270、273 都说 non-central $t$，但密度关于位置对称、无非中心参数，实际是中心 t。定理 10.3 下方还写「location parameter $\mu_{new}$」，应为 $\mu_\mu$（或 $\mu$）。
125. **用 $\phi(*)$ 表示 digamma**：PDF 271 写 $\phi(*)=d\log\Gamma(*)/d*$，但 $\phi$ 通常指正态密度；用 $\psi$ 更清楚。同一符号在 10.2 还表示密度，冲突。
126. **式 (10.12) 的 $\hat\Delta$ 用方差比**：$\hat\Delta=\hat\sigma_0^2[1+\cdots]/\hat\sigma_{new}^2$ 是 $( \hat\sigma_0/\hat\sigma_{new})^2$ 乘位置项，与定义 $\Delta=(1+\varepsilon/\mu_0)/C$ 相差一个平方；应开方，或用标准差比。
127. **定理 10.3 的尺度参数漏平方根**：PDF 273 写「scale parameter $\beta(\nu+1)/\nu$」，按密度 (10.21) 尺度应为 $\sqrt{\beta(\nu+1)/\nu}$。
128. **定理 10.3 的方差少 $(\alpha-1)$**：PDF 273 写 $\mathrm{Var}(x)=\beta(\nu+1)/(\alpha\nu)$；按 t 分布推导应为 $\beta(\nu+1)/[\nu(\alpha-1)]$。数值模拟（$\alpha=8,\beta=1,\nu=5$）支持后者（0.1719 vs 0.1500）。
129. **情形 1 的 $B_\varepsilon$ 符号**：PDF 278 给 $B_\varepsilon=(\frac1{\mu_\mu},\frac{\sigma_\mu}{\sigma_\mu^2+\sigma^2},\frac{\sigma}{\sigma_\mu^2+\sigma^2},\frac1{\mu_0},\frac1{\sigma_0})$。若 $\log\Delta$ 含 $-\frac12\log(\sigma_\mu^2+\sigma^2)$，对 $\sigma_\mu,\sigma$ 的导数应为负；书里写正号。可能与 $\log\sigma_0^2$ 项合并后相消，但单看 $B$ 的符号不自洽。
130. **10.4 的检验规则与 10.2 的区间准则冲突**：10.2 说「$|\Delta|$ 的置信区间在 $(80\%,120\%)$ 内」才算等效；10.4 却用 $|z|<z_{\varepsilon/2}$ 判定「与 1 无显著差异」，这不是等效性检验，也不保证区间在界内。两处逻辑不一致。
131. **显著性水平用 $\varepsilon$**：PDF 278–281 用 $\varepsilon$ 表示显著性水平（如「$\varepsilon$ is the significant level」），与位置漂移 $\varepsilon$ 同符号；同一章两个含义，读者极易混淆。
132. **10.4.2、10.4.3 开头句错误**：PDF 278 的 10.4.2 标题是「$\varepsilon$ Is Fixed and $C$ Is Random」，正文却写「When $\varepsilon$ is random variable and $C$ is fixed」；10.4.3 同样写「When $\varepsilon$ is random and $C$ is fixed」，应为「both are random」。两处都是从 10.4.1 复制后未改。
133. **Case 2 的 $\hat\Delta$ 与报告估计值不自洽**：PDF 282 报告 $\hat\mu_{new}=0.3136$、$\hat\sigma_{new}=0.1546$、$\hat\mu_0=0.3280$、$\hat\sigma_0=0.1546$、$\hat\Delta=1.0566$；按定义复算为 0.9561。相差约 0.10，无法用舍入解释。
134. **Case 3 的段均值出现负值**：PDF 282 的 $\mu_j=0.3417,-0.2132,0.5486,0.3410,0.1179$。FEV1 变化均值出现 −0.21 L 在生物学上可能（部分患者恶化），但书里同时说新总体 $N(\mu_j,\sigma_j^2)$、$\mu_j$ 是「总体均值」，一个段均值为负会使该段「效应方向」反转；书中未讨论这个段的临床含义。这是数据生成设定问题，不是公式错误。
135. **式 (A10.3) 左上角的 $n$**：PDF 284 写 $\sum_{j=1}^m n/\sigma_j^2$；若各段样本量 $n_j$ 不同，应写 $n_j$。附录默认等样本量，但正文 10.3.2 用的是 $n_j$，两处不一致。
136. **式 (A10.5) 第二分量混入 $\log(1/\sigma_j^2)$**：按完全数据似然，$\nu$ 的导数应是 $m/(2\nu)-\frac12\sum_j(\mu_j-\mu_\mu)^2/\sigma_j^2$；书里写成了 $-\sum_j(\mu_j-\mu_\mu)^2/\sigma_j^2+\frac{m}{2\nu}\sum_j\log(1/\sigma_j^2)-\cdots$，多出的 $\log$ 项来自 $\alpha$ 的导数，被错误地并入 $\nu$ 的分量。读者照抄会得到错误的梯度。

## 复习验收清单（25 项）

- [ ] 1. 能区分外推、可推广性、桥接与一致性四个词。
- [ ] 2. 能写出 $\mu_{new}=\mu_0+\varepsilon$、$\sigma_{new}=C\sigma_0$ 与 $E_1=|\Delta|E_0$。
- [ ] 3. 能写出 $\Delta=(1+\varepsilon/\mu_0)/C$ 并解释每个符号。
- [ ] 4. 能举出掩蔽效应的两个数值例子。
- [ ] 5. 能复算表 10.1 的全部 14 个值。
- [ ] 6. 能说明表 10.1 列名的歧义与正确含义。
- [ ] 7. 能写出定理 10.1 的边际分布与方差。
- [ ] 8. 能写出定理 10.2 的密度并识别为中心 t。
- [ ] 9. 能写出定理 10.3 的密度与正确方差。
- [ ] 10. 能说明三种情形的边际分布为什么都不是非中心 t。
- [ ] 11. 能写出情形 1 的 EM：E 步与 M 步。
- [ ] 12. 能写出情形 2 的 $V_{1j},V_{2j}$ 与 Newton-Raphson 更新。
- [ ] 13. 能写出情形 3 的 $W_{1j},W_{2j},W_{3j}$。
- [ ] 14. 能说明 $C$ 的方差比/标准差比混用会导致什么错误。
- [ ] 15. 能写出假设 (10.18)–(10.19) 并说明方向。
- [ ] 16. 能写出 $\log\hat\Delta$ 的渐近正态与 delta 方法。
- [ ] 17. 能说明书里 10.4 的 $z$ 规则为什么不是等效性检验。
- [ ] 18. 能构造「$\hat\Delta=1$、区间很宽」的反例。
- [ ] 19. 能复算 10.5 三个 Case 的 $\hat\Delta$，指出 Case 2 的矛盾。
- [ ] 20. 能用 delta 方法近似 Case 1 的 90% CI 并判断是否在界内。
- [ ] 21. 能估算「区间在界内」所需的样本量。
- [ ] 22. 能说明表 10.2 的分层结构与书里模拟的简化。
- [ ] 23. 能用 EGFR 例子说明敏感度指数的局限。
- [ ] 24. 能写出 Louis 公式并说明三项的含义。
- [ ] 25. 能审查一份外推申报：人群、终点、$\delta$、模型、区间、敏感性、机制证据。

## 下一讲

第 11 章《一致性评价》把「两个总体」扩展为「多个区域」：多区域临床试验里，各区域样本量、效应量、监管要求都不同，怎样判断「区域间一致」？本章的 $\Delta$ 是两总体汇总比较，第 11 章要处理多区域同时比较、区域×治疗交互、样本量分配与一致性准则。先记住本章的三句话：**$\Delta$ 是标准化效应比，不是分布相同**；**点估计在界内不等于区间在界内**；**「与 1 无显著差异」不是等效性检验**。

## R 复算输出

以下输出由 `Rscript code/chapter-10.R` 实际运行（R 4.6.0，base R）；是教学实现，不是原书代码/SAS 输出。

```text
R version: R version 4.6.0 (2026-04-24) 

== 1. 表 10.1 复算：Delta = (1 + eps/mu0) / C ==
 eps/mu0      C=1.2      C=0.8
     -20%      0.667      1.000
     -10%      0.750      1.125
      -5%      0.792      1.187
       0%      0.833      1.250
       5%      0.875      1.312
      10%      0.917      1.375
      20%      1.000      1.500

掩蔽效应：
  eps/mu0=+20%, C=1.2 -> Delta=1.000（均值+20% 被 SD+20% 抵消）
  eps/mu0=-20%, C=0.8 -> Delta=1.000（均值-20% 被 SD-20% 抵消）
  Delta=1.20, C=0.8 -> eps/mu0=-0.040（即使均值低 4%，C=0.8 仍把 Delta 拉回 1.2）

== 2. 定理 10.1：mu ~ N(mu_mu, sigma_mu^2)，x|mu ~ N(mu, sigma^2) ==
均值：模拟 0.3200，理论 0.3200
方差：模拟 0.02205，理论 0.02205
偏度 0.0053（理论 0）；峰度 3.0016（理论 3）

== 3. 定理 10.2：sigma^2 ~ IG(alpha,beta)，x|sigma^2 ~ N(mu,sigma^2) ==
均值：模拟 0.3202，理论 0.3200
方差：模拟 0.1432，理论 beta/(alpha-1)=0.1429
等价于自由度 2*alpha=16、位置 0.32、尺度 sqrt(beta/alpha)=0.3536 的 t 分布

== 4. 定理 10.3：sigma^2 ~ IG(alpha,beta)，mu|sigma^2 ~ N(mu_mu,sigma^2/nu) ==
均值：模拟 0.3183，理论 0.3200
方差：模拟 0.1719
书 p.250 公式 beta*(nu+1)/(alpha*nu) = 0.1500
按 t 分布推导的正确值 beta*(nu+1)/(nu*(alpha-1)) = 0.1714
模拟支持正确值；书公式少除了 (alpha-1)，见问题条。

== 5. 书 10.5 三个例子的 Delta 复算（用书中报告的估计值）==
Case 1: 直接比 (mu_new/mu0)/(sd_new/sd0)=1.0794；书 1.0791
Case 2: 直接比 (mu_new/mu0)/(sd_new/sd0)=0.9561；书 1.0566
Case 3: 直接比 (mu_new/mu0)/(sd_new/sd0)=0.4725；书 0.4726
Case 2 反推：若 mu0=0.3280，则 mu_new 需为 0.3466 才得 1.0566；
或若 mu_new=0.3136，则 mu0 需为 0.2968。二者均与书中报告值不符。

== 6. 点估计不够：log(Delta) 的粗略 90% 区间（教学近似）==
假设：两组独立、n0=N1=40；用 delta 方法；情形 1 对分段聚类做设计效应修正。
这不是书中信息矩阵的精确方差；真实 CI 以原书模型/软件为准。
Case 1: Delta=1.079，SE(log Delta)=0.198，90% CI=(0.780, 1.494) -> 未完全落在界内
Case 2: Delta=0.956，SE(log Delta)=0.193，90% CI=(0.696, 1.313) -> 未完全落在界内
Case 3: Delta=0.473，SE(log Delta)=0.283，90% CI=(0.297, 0.752) -> 未完全落在界内

若要 Case 1 的 90% CI 上端不超过 1.2，所需样本量约为：
  所需 SE <= 0.065；现有 0.198；n 需约放大 9.4 倍 -> 每组约 375 人

== 7. EM 演示：混合正态（教学构造，不是书中数据）==
EM 迭代 190 次：mu_mu=0.3151，sigma_mu^2=0.00062，sigma^2=0.01655
段均值（原值/后验）：0.400/0.333, 0.350/0.330, 0.310/0.302, 0.310/0.308, 0.350/0.297
EM 的价值：段均值被向总体均值收缩；收缩量由段内样本量与 sigma_mu^2/sigma^2 决定。

== 8. 图 10.1 的等高线（Delta=0.8,1.0,1.2）==
Delta=0.8: eps/mu0 = 0.8*C - 1；例如 C=0.8 -> -36%，C=1.2 -> -4%
Delta=1.0: eps/mu0 = 1.0*C - 1；例如 C=0.8 -> -20%，C=1.2 -> 20%
Delta=1.2: eps/mu0 = 1.2*C - 1；例如 C=0.8 -> -4%，C=1.2 -> 44%
```
