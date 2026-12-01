# 第 3 章　剂量-反应问题中的多重检验

<div class="meta">
<p><strong>原书</strong>：第 3 章，Frank Bretz、Ajit C. Tamhane、José Pinheiro，印刷页 99–130（PDF 113–144）。</p>
<p><strong>定位</strong>：第 2 章给工具箱，本章把工具箱搬到剂量探索试验。核心问题是两个：<strong>有没有剂量-反应信号</strong>，以及<strong>目标剂量是哪一个</strong>。前半章用对比检验与逐步下降程序回答，后半章用 MCP-Mod 把多重检验与建模接起来。</p>
<p><strong>读法</strong>：3.2 的对比检验是后面一切的基础，先把式 (3.4)、(3.5) 和「对比系数模仿均值形状」这件事弄懂；3.3 的 SD1PC/SD2PC 是闭合原则的直接应用，重点看「顺序、累积最大值、临界值随 $k$ 变化」；3.4 的公式不必背，但要能解释样本量为什么依赖剂量-反应形状；3.5 的 MCP-Mod 五步是本章的落点，读完回到 3.5.3 的哮喘试验，把五步与五张表对上。</p>
</div>

本讲把内容分成三类：<strong>作者观点</strong>（转述原书立场）、<strong>领域共识</strong>（定义、定理与教科书结论）、<strong>教学补充</strong>（本教程的推导、R 复算、跨章连接与边界说明）。本章的记号在 3.2–3.4 内保持统一，到 3.5 会换成一般线性模型的矩阵记号；两套记号之间的翻译，是读懂 MCP-Mod 的关键。

## 学习目标

读完这一讲，你应该能够：

1. 说明剂量探索试验的两个目标，以及 ICH E4 对「最小有效剂量」和「最大有效剂量」的表述。
2. 区分建模途径与多重检验途径：前者能内插、依赖模型，后者稳健、推断限于已研究剂量。
3. 写出单向设计模型 (3.1)、原假设 (3.2) 与有序备择 (3.3)，并解释单调性假定为什么是强假定。
4. 计算单个对比检验的 $t$ 统计量与非中心性参数，说明对比系数如何编码剂量-反应形状。
5. 写出多重对比检验的 $t_{\max}$ 统计量、多元 $t$ 分布与相关矩阵 (3.5)，并解释它为什么是并交检验。
6. 把对比检验推广到一般线性模型 (3.6)–(3.7)，写出 $\mathbf R=\mathbf D\mathbf C'(\mathbf X'\mathbf X)^-\mathbf C\mathbf D$。
7. 对沙利度胺数据解释 Williams 与修正 Williams 对比矩阵的每一行，并说明为什么合并高剂量的检验更显著。
8. 写出 MINED 的弱定义 (3.9) 与强定义 (3.10)，以及相应的 FWER 控制目标 (3.11)–(3.12)。
9. 从闭合原则推出 SD1PC，说明 $H_i'=\bigcap_{j\le i}H_j$、嵌套结构与累积最大值 $t_{i,\max}$。
10. 说明 SD2PC 在单调性下为什么更强，以及在高剂量效应回落时为什么会过早停止。
11. 计算同时置信下限 $L_i$，并复述 Hsu–Berger 序贯程序与 SD2PC 的等价性。
12. 把 MINED 的程序改造成 MAXSD 的程序，解释方向、$k=m-i+1$ 与「所有剂量都不安全」的边界。
13. 解释功效要求 (3.18)、公式 (3.19) 的积分结构，以及阶梯函数与线性反应假设下的样本量差异。
14. 复述 MCP-Mod 五步，写出最优对比 (3.22)，说明它为什么使非中心性参数最大。
15. 用哮喘试验的表 3.8–3.12 说明「信号检验—模型选择—MINED 估计—bootstrap」的完整链条，并指出其局限。

## 先修检查

- <strong>第 2 章</strong>：闭合原则、强控制 FWER、校正 p 值、Dunnett 程序、同时置信区间。本章会直接用「闭合 + 逐步下降快捷」这套语言；不熟的话先回看 2.3 与 2.7。
- <strong>方差分析</strong>：单向布局、合并方差 $s^2$、自由度 $N-(m+1)$、对比（contrast）与正交对比。若只记得「对比是系数的线性组合」，也够开始。
- <strong>回归</strong>：一般线性模型 $\mathbf y=\mathbf X\boldsymbol\beta+\boldsymbol\varepsilon$、最小二乘、广义逆、$\operatorname{rank}(\mathbf X)$。3.2.3 与 3.5.2 会用矩阵记号。
- <strong>分布</strong>：中心/非中心 $t$ 分布、多元 $t$ 分布、相关系数矩阵。临界值的计算由 `mvtnorm` 完成，不需要手算积分。
- <strong>R 基础</strong>：会读 `lm()`、`pmvt()`、`uniroot()`、`integrate()` 的输出。本章的 R 脚本会逐段解释。

缺先修时，先补这五行：

$$y_{ij}=\mu_i+\varepsilon_{ij},\qquad \varepsilon_{ij}\sim N(0,\sigma^2).$$

$$t=\frac{\sum_{i=0}^m c_i\bar y_i}{s\sqrt{\sum_{i=0}^m c_i^2/n_i}},\qquad \sum_{i=0}^m c_i=0.$$

$$\text{对比检验是并交检验：}H:\bigcap_{i=1}^q H_i\quad\text{对}\quad K:\bigcup_{i=1}^q K_i.$$

$$\text{闭合原则：拒绝 }H_i\iff\text{所有包含 }H_i\text{ 的交集假设都被拒绝}.$$

$$\text{MINED}=\min\{i:\lambda_i>\lambda\},\qquad \lambda_i=\mu_i/\mu_0.$$

---

## 3.1 引言

剂量探索试验通常有两个目标（印刷页 99）：

1. **评估整体剂量-反应效应**：改变剂量时，疗效或安全性是否随之改变。这是一个「有没有信号」的问题。
2. **估计目标剂量**：在信号存在的前提下，找出最小有效剂量（minimum effective dose，MINED）、最大有效剂量（maximum effective dose，MAXED）或最大安全剂量（maximum safe dose，MAXSD）。这是一个「哪一个剂量」的问题。

ICH E4 指导原则（1994）把剂量-反应评估视为药物研发的有机组成部分，并提到「具有可辨别有用效应的最小剂量」与「超过该剂量后不再观察到进一步有益效应的最大剂量」。前者通常解释为要求估计 MINED，后者对应 MAXED（印刷页 99–100）。这两句话也解释了为什么剂量探索不能只做「最高剂量 vs 安慰剂」：监管关心的不是「有没有效」，而是「从哪个剂量开始有效、到哪个剂量为止安全」。

### 3.1.1 两条分析路线

原书把剂量探索的分析分成两条路线（印刷页 100）：

| 路线 | 做法 | 优点 | 局限 |
|---|---|---|---|
| 建模（modeling） | 假定 $E(y)=f(d,\boldsymbol\theta)$，如 $E_{\max}$、logistic、指数模型；拟合后反解目标剂量 | 能内插、能利用剂量作为定量因子的信息；目标剂量可以是连续值 | 结论依赖模型选择；模型在事前未知；监管环境要求分析方案预先确定 |
| 多重检验（multiple testing） | 把剂量当作定性因子，只比较已研究的剂量；用对比检验或逐步程序控制 FWER | 对剂量-反应形状稳健；推断限于已研究剂量，不需要外推 | 不能估计未研究剂量的效应；目标剂量只能是研究过的剂量；功效依赖对比系数 |
| 混合（MCP-Mod） | 先用多重对比检验检测信号，再用显著模型估计目标剂量 | 兼顾稳健性与建模灵活性；信号检验控制 FWER | 两步之间的模型选择、估计与不确定性需要额外处理 |

本章的主线就是这三条路线的递进：3.2 讲对比检验（多重检验路线的基础），3.3 讲如何用逐步程序估计 MINED/MAXSD，3.4 讲功效与样本量，3.5 讲 MCP-Mod（混合路线）。

<div class="box key">
<div class="box-title">一句话区分两条路线</div>
<p>多重检验路线问：「在<strong>已经研究过的剂量</strong>中，哪一个最低剂量可以被宣称有效？」建模路线问：「如果模型是对的，<strong>任意剂量</strong>的效应是多少？」MCP-Mod 先用手册式的多重检验回答第一个问题，再用模型回答第二个问题；它没有把第一个问题的稳健性带走，而是把它当作第二阶段的守门员。</p>
</div>

### 3.1.2 本章的地图

| 节 | 内容 | 读完后应能回答 |
|---|---|---|
| 3.2 | 趋势检验与对比检验 | 对比系数怎么选？多重对比检验如何控制 FWER？ |
| 3.3 | 目标剂量估计 | MINED/MAXSD 怎么定义？SD1PC 与 SD2PC 差在哪？ |
| 3.4 | 功效与样本量 | 样本量为什么依赖剂量-反应形状？ |
| 3.5 | MCP-Mod | 五步各做什么？最优对比怎么来？ |

---

## 3.2 剂量-反应趋势检验

本节回顾检测剂量-反应信号的常用趋势检验。3.2.1 引入记号与假设；3.2.2 讲单向布局中的对比检验；3.2.3 推广到一般线性模型；3.2.4 用沙利度胺研究做数值例子。

### 3.2.1 记号与单调性假定

先考虑单向设计。设

$$y_{ij}=\mu_i+\varepsilon_{ij},\qquad j=1,\ldots,n_i,\quad i=0,\ldots,m,\quad m\ge 2, \tag{3.1}$$

其中 $\mu_i$ 是剂量水平 $i$ 的平均处理效应，$\varepsilon_{ij}$ 是独立同分布、均值为 0、方差为 $\sigma^2$ 的正态误差。$i=0$ 表示零剂量对照或安慰剂组。记组均值与总均值

$$\bar y_i=\frac{1}{n_i}\sum_{j=1}^{n_i}y_{ij},\qquad \bar y=\frac{1}{n}\sum_{i=0}^m n_i\bar y_i,\qquad n=\sum_{i=0}^m n_i,$$

以及合并方差

$$s^2=\frac{1}{\nu}\sum_{i=0}^m\sum_{j=1}^{n_i}(y_{ij}-\bar y_i)^2,\qquad \nu=N-(m+1),$$

其中 $N=\sum_{i=0}^m n_i$ 是总样本量。注意原书在这里用 $N$ 表示总样本量，后文一般线性模型又用 $N$ 表示观测数；本章内以上下文区分。

我们检验

$$H:\mu_0=\cdots=\mu_m \tag{3.2}$$

对受限备择

$$K:\mu_0\le\cdots\le\mu_m\quad\text{且}\quad \mu_0<\mu_m. \tag{3.3}$$

$K$ 明确假定了处理均值单调有序；不失一般性，未特别说明时假定单调递增。这是一个很强的假定。若高剂量处效应回落（伞形剂量-反应曲线），$K$ 不成立，趋势检验的校准就可能失效。

Bauer（1997）指出：即使对假定的单调性只有很小的偏离，使用下文这类趋势检验也可能导致无效结果；此时检验不再能控制「把实际无效的剂量错误地宣称有效」的概率。直觉是：趋势检验的临界值是按「最不利的单调配置」校准的；当真实形状非单调时，某些剂量组合下的拒绝概率会超过 $\alpha$。因此，是否使用趋势检验，应在看数据之前根据应用背景决定，并把单调性的合理性写进分析方案（印刷页 102）。

<div class="box warn">
<div class="box-title">单调性不是「看起来单调」</div>
<p>单调性假定不是对数据的描述，而是对<strong>备择空间</strong>的限制。它影响的是检验的零分布与临界值，而不是「画图时曲线是否上升」。如果高剂量可能因毒性、耐受性或药代动力学饱和而回落，那么单调性趋势检验的 FWER 控制就没有保证；这时应预先改用允许伞形的程序（Simpson and Margolin, 1990；Pan and Wolfe, 1996；Bretz and Hothorn, 2001），或者把目标改成 MAXED 的估计。</p>
</div>

### 3.2.2 对比检验

设 $c_0,\ldots,c_m$ 是固定常数，满足 $\sum_{i=0}^m c_i=0$，称为对比系数。单个对比检验的统计量为

$$t=\frac{\sum_{i=0}^m c_i\bar y_i}{s\sqrt{\sum_{i=0}^m c_i^2/n_i}}. \tag{3.4}$$

在 (3.2) 的 $H$ 下，$t$ 服从自由度为 $\nu$ 的中心 $t$ 分布；当 $H$ 不真时，$t$ 服从非中心 $t$ 分布，非中心性参数为

$$\tau=\frac{\sum_{i=0}^m c_i\mu_i}{\sigma\sqrt{\sum_{i=0}^m c_i^2/n_i}}. \tag{3.5}$$

对比系数的作用，是把「我们想检测的形状」编码成一个线性组合。若 $c_i$ 与 $\mu_i$ 的模式越匹配，$|\tau|$ 越大，功效越高；若 $c_i$ 与真实形状错位，功效会大幅下降。

原书用 $m=3$ 的例子说明这一点（印刷页 103）：三个剂量与安慰剂比较，两个对比

$$t_1:\ (c_0,c_1,c_2,c_3)=(-1,-1,-1,3),\qquad t_2:\ (c_0,c_1,c_2,c_3)=(-3,1,1,1).$$

$t_1$ 把三个剂量合并起来与安慰剂比较，适合<strong>凹形</strong>（低剂量就有效、随后平台）配置 $\mu_0=0,\mu_1=\mu_2=\mu_3=\delta$；$t_2$ 把最高剂量与其余组合比较，适合<strong>凸形</strong>（只有高剂量有效）配置 $\mu_0=\mu_1=\mu_2=0,\mu_3=\delta$。若真实是凹形而用了 $t_2$，或真实是凸形而用了 $t_1$，功效会严重损失。原书说极端情形下损失可达 60%（按绝对损失计；本讲图 3.1 的默认参数下最大绝对损失约 0.66）。

```html
<div class="viz" data-viz id="viz-03-power">
  <div class="viz-head">
    <p class="viz-title">图 3.1　对比系数与检验功效：形状错配的代价</p>
    <p class="viz-sub">原书图 3.1 的交互版（印刷页 103）。左：凹形 $\mu_0=0,\mu_1=\mu_2=\mu_3=\delta$；右：凸形 $\mu_0=\mu_1=\mu_2=0,\mu_3=\delta$。$t_1$ 的系数为 $(-1,-1,-1,3)$，$t_2$ 为 $(-3,1,1,1)$；虚线是 $t_1$，实线是 $t_2$。拖动 $n,\sigma,\alpha,\delta$，观察「系数与真实形状匹配」如何决定功效。</p>
  </div>
  <div class="viz-body">
    <div class="viz-controls">
      <div class="ctl">
        <label for="v3-n">每组样本量 $n$ <output id="v3-n-out">10</output></label>
        <input type="range" id="v3-n" min="5" max="40" step="1" value="10">
      </div>
      <div class="ctl">
        <label for="v3-sigma">标准差 $\sigma$ <output id="v3-sigma-out">1.00</output></label>
        <input type="range" id="v3-sigma" min="0.5" max="2" step="0.05" value="1">
      </div>
      <div class="ctl">
        <label for="v3-alpha">显著性水平 $\alpha$ <output id="v3-alpha-out">0.050</output></label>
        <input type="range" id="v3-alpha" min="0.01" max="0.10" step="0.005" value="0.05">
      </div>
      <div class="ctl">
        <label for="v3-delta">效应参数 $\delta$ <output id="v3-delta-out">1.20</output></label>
        <input type="range" id="v3-delta" min="0" max="2" step="0.01" value="1.2">
      </div>
    </div>
    <div class="viz-pair">
      <div>
        <p class="viz-title" style="font-size:.8rem;text-align:center;margin:0 0 4px">凹形：三个剂量都有效</p>
        <div id="v3-concave"></div>
      </div>
      <div>
        <p class="viz-title" style="font-size:.8rem;text-align:center;margin:0 0 4px">凸形：只有高剂量有效</p>
        <div id="v3-convex"></div>
      </div>
    </div>
    <div class="viz-readout prose" id="v3-power-readout"></div>
    <div class="viz-legend">
      <span class="item"><span class="swatch" style="background:var(--series-1)"></span>$t_1$：合并三个剂量 vs 安慰剂</span>
      <span class="item"><span class="swatch" style="background:var(--series-2)"></span>$t_2$：最高剂量 vs 其余</span>
      <span class="item"><span class="swatch" style="background:var(--line-strong)"></span>当前 $\delta$ 的读数</span>
    </div>
  </div>
</div>
<script>
(function () {
  function init() {
    var hostA = document.getElementById("v3-concave");
    var hostB = document.getElementById("v3-convex");
    if (!hostA || !hostB || !window.MTest) return;
    var T = window.MTest;
    var nEl = document.getElementById("v3-n");
    var sEl = document.getElementById("v3-sigma");
    var aEl = document.getElementById("v3-alpha");
    var dEl = document.getElementById("v3-delta");
    var nOut = document.getElementById("v3-n-out");
    var sOut = document.getElementById("v3-sigma-out");
    var aOut = document.getElementById("v3-alpha-out");
    var dOut = document.getElementById("v3-delta-out");
    var read = document.getElementById("v3-power-readout");
    var c1 = [-1, -1, -1, 3], c2 = [-3, 1, 1, 1];
    var grid = [];
    for (var g = 0; g <= 2.0001; g += 0.02) grid.push(g);

    function powerCurve(shape, c, n, sigma, alpha) {
      var nu = 4 * (n - 1);
      var crit = T.tQuantile(1 - alpha, nu);
      var denom = sigma * Math.sqrt(c.reduce(function (s, v) { return s + v * v / n; }, 0));
      return grid.map(function (d) {
        var mu = shape === "concave" ? [0, d, d, d] : [0, 0, 0, d];
        var theta = c.reduce(function (s, v, i) { return s + v * mu[i]; }, 0) / denom;
        return [d, T.contrastPower(theta, crit, nu)];
      });
    }

    function drawPanel(host, shape, title) {
      var n = +nEl.value, sigma = +sEl.value, alpha = +aEl.value;
      var p1 = powerCurve(shape, c1, n, sigma, alpha);
      var p2 = powerCurve(shape, c2, n, sigma, alpha);
      var chart = new T.Chart(host, {
        height: 300,
        margin: { top: 16, right: 18, bottom: 46, left: 58 },
        xLabel: "δ",
        yLabel: "功效",
        xDomain: [0, 2],
        yDomain: [0, 1],
        xTickValues: [0, 0.5, 1, 1.5, 2],
        yTickValues: [0, 0.25, 0.5, 0.75, 1],
        xFormat: function (v) { return v.toFixed(1); },
        yFormat: function (v) { return v.toFixed(2); }
      });
      chart.setScales([0, 2], [0, 1]).axes();
      chart.line(p1, { color: "var(--series-1)", width: 2, dash: "6 4" });
      chart.line(p2, { color: "var(--series-2)", width: 2 });
      var d = +dEl.value;
      chart.vline(d, { color: "var(--line-strong)", dash: "3 4" });
      var y1 = p1[Math.round(d / 0.02)][1], y2 = p2[Math.round(d / 0.02)][1];
      chart.dots([[d, y1]], { color: "var(--series-1)", r: 4.2 });
      chart.dots([[d, y2]], { color: "var(--series-2)", r: 4.2 });
      chart.label(d, y1, y1.toFixed(2), { anchor: "end", dx: -6, dy: -7, color: "var(--series-1)" });
      chart.label(d, y2, y2.toFixed(2), { anchor: "start", dx: 6, dy: -7, color: "var(--series-2)" });
      return { p1: p1, p2: p2, y1: y1, y2: y2 };
    }

    function draw() {
      var n = +nEl.value, sigma = +sEl.value, alpha = +aEl.value, d = +dEl.value;
      nOut.textContent = n;
      sOut.textContent = sigma.toFixed(2);
      aOut.textContent = alpha.toFixed(3);
      dOut.textContent = d.toFixed(2);
      var A = drawPanel(hostA, "concave");
      var B = drawPanel(hostB, "convex");
      var lossA = 0, lossB = 0, atA = 0, atB = 0;
      for (var i = 0; i < A.p1.length; i++) {
        var la = Math.abs(A.p1[i][1] - A.p2[i][1]);
        if (la > lossA) { lossA = la; atA = A.p1[i][0]; }
        var lb = Math.abs(B.p1[i][1] - B.p2[i][1]);
        if (lb > lossB) { lossB = lb; atB = B.p1[i][0]; }
      }
      var msg = "当前 $\\delta=" + d.toFixed(2) + "$：凹形下 $t_1=" + A.y1.toFixed(3) +
        "$、$t_2=" + A.y2.toFixed(3) + "$；凸形下 $t_1=" + B.y1.toFixed(3) +
        "$、$t_2=" + B.y2.toFixed(3) + "$。";
      msg += "<br>在 $\\delta$ 的整个范围内，凹形的最大绝对功效损失为 <b>" + lossA.toFixed(3) +
        "</b>（$\\delta\\approx" + atA.toFixed(2) + "$）；凸形为 <b>" + lossB.toFixed(3) +
        "</b>（$\\delta\\approx" + atB.toFixed(2) + "$）。";
      msg += "<br>读法：两条曲线的<strong>相对位置</strong>由「对比系数是否模仿真实均值形状」决定；$n$ 与 $\\sigma$ 改变的是整体高度，$\\delta$ 改变的是错配最严重的区间。";
      read.innerHTML = msg;
    }

    [nEl, sEl, aEl, dEl].forEach(function (e) { e.addEventListener("input", draw); });
    draw();
  }
  (window.__viz = window.__viz || []).push(init);
})();
</script>
```

多重对比检验的思路，是同时使用 $q\ge2$ 个对比向量 $\mathbf c_j=(c_{j0},\ldots,c_{jm})'$，$j=1,\ldots,q$，用

$$t_{\max}=\max\{t_1,\ldots,t_q\} \tag{3.4a}$$

作为检验统计量。在正态模型 (3.1) 与 $H$ 下，$(t_1,\ldots,t_q)$ 联合服从自由度为 $\nu$、相关矩阵为 $\mathbf R=(\rho_{ij})$ 的多元 $t$ 分布，其中

$$\rho_{ij}=\frac{\sum_{\ell=0}^m \dfrac{c_{i\ell}c_{j\ell}}{n_\ell}}{\sqrt{\left(\sum_{\ell=0}^m \dfrac{c_{i\ell}^2}{n_\ell}\right)\left(\sum_{\ell=0}^m \dfrac{c_{j\ell}^2}{n_\ell}\right)}},\qquad 0\le i,j\le m. \tag{3.5a}$$

以 $t_\alpha(q,\nu,\mathbf R)$ 表示该分布的上侧 $\alpha$ 等坐标临界点，则当 $t_{\max}>t_\alpha(q,\nu,\mathbf R)$ 时拒绝 $H$。这就是<strong>多重对比检验</strong>（multiple contrast test）。

它是一类很大的方法：Dunnett 的多对一比较、Tukey 的全部两两比较、Hsu 的「与最优者比较」，以及 Williams 趋势检验及其修正形式，都可以写成多重对比检验（Bretz et al., 2001；Bretz, 2006）。关键区别不在统计量形式，而在<strong>对比矩阵 $\mathbf C$ 怎么选</strong>，以及<strong>临界值是否利用相关性</strong>。

<div class="box key">
<div class="box-title">为什么用 $t_{\max}$ 而不是「每个都做、再 Bonferroni」</div>
<p>$t_{\max}$ 的临界值来自多元 $t$ 分布，利用了 $t_1,\ldots,t_q$ 之间的相关性。对比越相关，临界值越接近单次检验的临界值，比 Bonferroni 的 $\alpha/q$ 宽松得多。第 2 章的 Dunnett 就是 $q=m$、等相关结构下的特例；本章的 Williams 与 MCP-Mod 只是换了对比矩阵。</p>
</div>

### 3.2.3 一般线性模型下的多重对比检验

把对比检验推广到一般线性模型

$$\mathbf y=\mathbf X\boldsymbol\beta+\boldsymbol\varepsilon, \tag{3.6}$$

其中 $\mathbf y$ 是 $N\times1$ 观测向量，$\mathbf X$ 是固定已知的 $N\times p$ 设计矩阵（可含协变量与因子化处理结构），$\boldsymbol\beta$ 是 $p\times1$ 未知参数，$\boldsymbol\varepsilon\sim N(0,\sigma^2\mathbf I)$。单向设计 (3.1) 取 $p=m+1$、$\beta_i=\mu_i$ 即可作为特例。

最小二乘估计与残差方差为

$$\hat{\boldsymbol\beta}=(\mathbf X'\mathbf X)^-\mathbf X'\mathbf y,\qquad s^2=\frac{(\mathbf y-\mathbf X\hat{\boldsymbol\beta})'(\mathbf y-\mathbf X\hat{\boldsymbol\beta})}{\nu},\qquad \nu=N-\operatorname{rank}(\mathbf X),$$

其中 $(\mathbf X'\mathbf X)^-$ 是广义逆。对第 $j$ 个对比向量 $\mathbf c_j$（$p\times1$），枢轴量为

$$t_j=\frac{\mathbf c_j'\hat{\boldsymbol\beta}}{s\sqrt{\mathbf c_j'(\mathbf X'\mathbf X)^-\mathbf c_j}},\qquad j=1,\ldots,q. \tag{3.7}$$

在 (3.6) 与相应的 $H$ 下，$(t_1,\ldots,t_q)$ 联合服从多元 $t$ 分布，自由度为 $\nu$，相关矩阵为

$$\mathbf R=\mathbf D\mathbf C'(\mathbf X'\mathbf X)^-\mathbf C\mathbf D,\qquad \mathbf C_{p\times q}=(\mathbf c_1,\ldots,\mathbf c_q),\qquad \mathbf D=\operatorname{diag}\left(\mathbf c_j'(\mathbf X'\mathbf X)^-\mathbf c_j\right)^{-1/2}.$$

当 $\nu\to\infty$ 或 $\sigma$ 已知时，极限分布为相应的多元正态分布。单向设计下，$\mathbf R$ 退化为 (3.5a) 的相关系数。数值积分由 Genz and Bretz（2002, 2009）给出，R 包 `mvtnorm` 实现了这些算法。

<div class="box note">
<div class="box-title">记号切换的提醒</div>
<p>3.2.2 的 $\mathbf c_j$ 只作用在 $m+1$ 个组均值上；3.2.3 的 $\mathbf c_j$ 是 $p\times1$，可以给截距、协变量、区组等元素赋权。沙利度胺例子中，截距与两个协变量的权重被设为 0，所以 $\mathbf C'\boldsymbol\beta$ 只比较剂量参数。读矩阵时先看「哪些列非零」，再看「非零列的和是否为零」。</p>
</div>

### 3.2.4 沙利度胺研究示例

Westfall and Young（1993，Example 3.4）的沙利度胺数据（Westfall et al., 1999 配套网站）研究妊娠小鼠四个剂量（0、5、50、500 单位）对仔崽出生后体重的影响。主要反应变量是前三周整胎仔崽的平均出生后体重；由于体重依赖妊娠时长与同胎仔数，这两个变量作为协变量进入模型。假定

$$E(y_{ij})=\beta_0+\beta_i+\beta_5z_{1ij}+\beta_6z_{2ij},\qquad i=1,\ldots,4, \tag{3.8}$$

其中 $\beta_i$ 是校正协变量后剂量组 $i$ 的效应，$z_1,z_2$ 是两个协变量。参数向量有 $p=7$ 个元素。这里 $i=1$ 对应剂量 0（对照），$i=2,3,4$ 对应 5、50、500；样本量分别为 $n_i=20,19,18,17$。

检验

$$H:\beta_1=\cdots=\beta_4$$

对有序备择

$$K:\beta_1\ge\cdots\ge\beta_4\quad\text{且}\quad \beta_1>\beta_4.$$

注意方向：本例关心的是<strong>体重随剂量增加而下降</strong>，所以是递减趋势；对比矩阵的符号取得使递减时 $t$ 为正。

Williams 检验的对比版本（Bretz, 2006）的对比矩阵为

$$\mathbf C_W'=\begin{pmatrix}
0&1&0&0&-1&0&0\\
0&1&0&-0.5143&-0.4857&0&0\\
0&1&-0.3519&-0.3333&-0.3148&0&0
\end{pmatrix}.$$

列依次为 $\beta_0,\beta_1,\beta_2,\beta_3,\beta_4,\beta_5,\beta_6$。第一行比较对照（$\beta_1$）与最高剂量（$\beta_4$）；第二行比较对照与 50、500 两个剂量的加权平均，权重 $-0.5143=-18/(18+17)$、$-0.4857=-17/(18+17)$；第三行比较对照与 5、50、500 的加权平均，权重按样本量 $19,18,17$ 分配。最低剂量在第二行不参与，权重为 0。截距与两个协变量的权重为 0，因此 $\mathbf C_W'\boldsymbol\beta$ 只涉及剂量参数。

修正 Williams 检验（Marcus, 1976）的对比矩阵为

$$\mathbf C_{MW}'=\begin{pmatrix}
0&1&0&0&-1&0&0\\
0&1&0&-0.5143&-0.4857&0&0\\
0&1&-0.3519&-0.3333&-0.3148&0&0\\
0&0.5128&0.4872&-0.5143&-0.4857&0&0\\
0&0.5128&0.4872&0&-1&0&0\\
0&0.3509&0.3333&0.3158&-1&0&0
\end{pmatrix}.$$

前三行与 $\mathbf C_W$ 相同；第四行比较「低剂量组（0、5）的加权平均」与「高剂量组（50、500）的加权平均」，权重 $20/(20+19)=0.5128$、$19/(20+19)=0.4872$、$18/(18+17)=0.5143$、$17/(18+17)=0.4857$；第五、六行分别把 0、5、50 的加权平均与最高剂量比较，适合检测凸形。第四行对线性或近似线性关系特别有效。

表 3.1 给出检验结果（印刷页 110）：

| 对比 | 检验统计量 | 未校正 $p$ | Bonferroni | 多元 $t$ |
|---|---:|---:|---:|---:|
| Williams 1 | 2.0050 | 0.0245 | 0.0735 | 0.0438 |
| Williams 2 | 2.2072 | 0.0153 | 0.0459 | 0.0283 |
| Williams 3 | 2.6616 | 0.0048 | 0.0144 | 0.0095 |
| 修正 Williams 1 | 2.0050 | 0.0245 | 0.1470 | 0.0679 |
| 修正 Williams 2 | 2.2072 | 0.0153 | 0.0918 | 0.0446 |
| 修正 Williams 3 | 2.6616 | 0.0048 | 0.0288 | 0.0155 |
| 修正 Williams 4 | 0.8963 | 0.1866 | 1 | 0.3778 |
| 修正 Williams 5 | 0.8900 | 0.1883 | 1 | 0.3805 |
| 修正 Williams 6 | 0.7350 | 0.2324 | 1 | 0.4469 |

Williams 检验的校正 p 值取三个对比中的最小值：$p=0.0095$，在 5% 水平显著；修正 Williams 为 $p=0.0155$，也显著。Bonferroni 列分别把每个 p 值乘以 3 或 6，明显更保守；多元 $t$ 列利用相关性，临界值更宽松。

由于 $t_{\max}$ 是并交检验，它是<strong>和谐的</strong>（consonant）：若 $t_{\max}$ 显著，我们知道具体是哪一个对比显著（Gabriel, 1969）。本例中合并高剂量的对比 p 值明显小于合并低剂量的对比，提示在研究范围内存在<strong>凸形</strong>剂量-反应形状。标准趋势检验只给一个总体 p 值，不能给出这种形状信息；这是多重对比检验相对于单一趋势检验的一个实际优势。

<div class="box note">
<div class="box-title">R 复算：表 3.1 的多元 $t$ 列</div>
<p>本机没有安装 <code>multcomp</code>，但 <code>mvtnorm</code> 可用。我们按「各组均值独立、方差 $\sigma^2/n_i$」构造对比的协方差矩阵，忽略 ANCOVA 协变量校正对协方差的影响，再用 <code>pmvt()</code> 计算多元 $t$ 校正 p 值。结果：Williams 三行为 0.0431、0.0280、0.0093（书中 0.0438、0.0283、0.0095）；修正 Williams 六行为 0.0664、0.0439、0.0154、0.3722、0.3747、0.4407（书中 0.0679、0.0446、0.0155、0.3778、0.3805、0.4469）。最大差异 0.0062，主要来自协变量校正与 p 值舍入。这个复算说明表 3.1 的多元 $t$ 列与对比矩阵、样本量、自由度是自洽的；它不是对原始数据的重新分析。</p>
</div>

---

## 3.3 利用多重假设检验作目标剂量估计

本节讨论如何估计目标剂量。从疗效角度，首要目标是 MINED：其效应超过对照某一规定阈值的最低剂量。若疗效反应非单调（例如伞形），MAXED 也值得关注。从安全性角度，首要目标是 MAXSD：不良效应或毒性低于对照某一规定阈值的最高剂量。MINED 与 MAXSD 之间的区间称为治疗窗，假定非空。3.3.1 讲 MINED，3.3.2 讲 MAXSD；Tamhane and Logan（2006）综述了这些程序，Strassburger et al.（2007）用划分原则估计 MAXED。

### 3.3.1 最小有效剂量的估计

设主要疗效终点取值越高表示改善越多。两种差值度量：

- **差值度量**：$\delta_i=\mu_i-\mu_0$，$1\le i\le m$。若 $\delta_i>\delta>0$，称剂量 $i$ 有效。
- **比值度量**：$\lambda_i=\mu_i/\mu_0$，$1\le i\le m$（要求 $\mu_0>0$）。若 $\lambda_i>\lambda>1$，称剂量 $i$ 有效。

本节集中于比值度量。MINED 的常见（弱）定义为

$$\mathrm{MINED}=\min\{i:\lambda_i>\lambda\}, \tag{3.9}$$

更强的定义为

$$\mathrm{MINED}=\min\{i:\lambda_j>\lambda\ \text{对一切}\ i\le j\le m\}. \tag{3.10}$$

弱定义只要求「从某个剂量开始有一个剂量有效」；强定义要求「从该剂量起所有更高剂量都有效」。若剂量-反应单调，两者等价；若可能非单调，弱定义更常用，因为它不要求所有高剂量都有效。

令 $\widehat{\mathrm{MINED}}$ 为估计量。我们希望控制「任一无效剂量被宣告有效」的概率：

$$P(\widehat{\mathrm{MINED}}<\mathrm{MINED})\le\alpha. \tag{3.11}$$

这等价于对多重检验问题

$$H_i:\mu_i\le\lambda\mu_0\quad\text{对}\quad K_i:\mu_i>\lambda\mu_0,\qquad 1\le i\le m \tag{3.12}$$

强控制 FWER。若用弱定义 (3.9)，

$$\widehat{\mathrm{MINED}}=\min\{i:H_i\ \text{被拒绝}\}; \tag{3.13}$$

若用强定义 (3.10)，

$$\widehat{\mathrm{MINED}}=\min\{i:H_j\ \text{对一切}\ i\le j\le m\ \text{被拒绝}\}. \tag{3.14}$$

本节只讨论基于两两对比（pairwise contrasts，PC）的逐步下降程序，原因有三：只有两两对比在剂量-反应非单调时仍能控制 FWER（Bauer, 1997）；程序简单；通过合适的两样本统计量容易推广到非正态数据。SD1PC 按弱定义估计 MINED，SD2PC 按强定义；单调性下两者等价。程序由 Tamhane, Hochberg and Dunnett（1996）提出。

#### SD1PC 程序

家族 $F=\{H_1,\ldots,H_m\}$ 的 FWER 可用闭合原则控制。令

$$H_i'=\bigcap_{j=1}^i H_j.$$

容易验证 $F$ 的闭合集为 $\bar F=\{H_i',1\le i\le m\}$，且这些假设是嵌套的：

$$H_m'\subseteq\cdots\subseteq H_1'.$$

注意，这一步不要求剂量-反应单调。于是得到闭合程序的逐步下降快捷：依次检验 $H_m',\ldots,H_1'$，每个都在水平 $\alpha$ 下进行；一旦某个 $H_i'$ 被保留，就停止，并保留所有 $H_j'$（$j\le i$）。若用并交（UI）统计量，且 $H_i'$ 是最后一个被拒绝的假设，则剂量 $i$ 就是 MINED。

两两对比的 $t$ 统计量为

$$t_i=\frac{\bar y_i-\lambda\bar y_0}{s\sqrt{\lambda^2/n_0+1/n_i}},\qquad 1\le i\le m. \tag{3.15}$$

注意分母：零假设 $H_i:\mu_i\le\lambda\mu_0$ 的边界是 $\mu_i=\lambda\mu_0$，所以分子用 $\bar y_i-\lambda\bar y_0$，方差用 $\lambda^2\sigma^2/n_0+\sigma^2/n_i$。这与普通的「均值差」对比不同，不能把 $\lambda$ 漏掉。

检验 $H_i'$ 的 UI 统计量为

$$t_{i,\max}=\max_{1\le j\le i}t_j.$$

令 $T_k$ 为与 $t_k$ 对应的随机变量。考虑使 FWER 最大的最不利配置：$\mu_j=\lambda\mu_0$ 对一切 $1\le j\le k$。在 $H_k'$ 下，$(T_1,\ldots,T_k)$ 服从自由度为 $\nu=N-(m+1)$ 的 $k$ 元 $t$ 分布，相关矩阵 $\mathbf R_k=(\rho_{ij})$ 具有乘积结构

$$\rho_{ij}=\tau_i\tau_j,\qquad \tau_i=\frac{\lambda}{\sqrt{\lambda^2+r_i}},\qquad r_i=\frac{n_0}{n_i},\qquad 1\le i\le k. \tag{3.16}$$

在平衡情形 $n_1=\cdots=n_m=n$、$r=n_0/n$ 下，非对角元素简化为

$$\rho_{ij}=\frac{\lambda^2}{\lambda^2+r},\qquad i\ne j.$$

以 $t_\alpha(k,\nu,\mathbf R_k)$ 表示相应的上侧 $\alpha$ 等坐标临界点。SD1PC 拒绝 $H_k'$，当且仅当 $H_m',\ldots,H_{k+1}'$ 都被拒绝，且

$$t_{k,\max}>t_\alpha(k,\nu,\mathbf R_k).$$

<div class="box key">
<div class="box-title">为什么临界值随 $k$ 变小</div>
<p>$k$ 是当前还在检验的假设个数。从 $H_m'$ 往下走，$k$ 逐渐减小，多元 $t$ 分布的维数降低，临界值也随之降低。这就是逐步下降程序比单步程序更有功效的原因：前面的拒绝「解锁」了后面更宽松的临界值。SD1PC 的临界值还依赖 $\mathbf R_k$，因为相关矩阵随 $k$ 截断。</p>
</div>

#### SD2PC 程序

若可以假定剂量-反应单调，则 $H_i'=H_i$，闭合集退化为原始假设，于是可以用更简单的逐步下降程序：依次检验 $H_m,\ldots,H_1$，每个都在水平 $\alpha$ 下进行；一旦某个 $H_i$ 被保留，就停止，并保留 $H_j$（$j\le i$）。这就是 SD2PC。它用 (3.15) 的 $t_i$，当所有 $H_j$（$j>i$）都被拒绝且

$$t_i>t_\alpha(\nu)$$

时拒绝 $H_i$，其中 $t_\alpha(\nu)$ 是自由度为 $\nu$ 的 $t$ 分布的上侧 $\alpha$ 临界点。

在单调性下，SD2PC 比 SD1PC 更有功效，因为它的临界值不随 $k$ 变化，且不需要累积最大值。但若高剂量处效应回落，SD2PC 可能过早停止，无法识别正确的 MINED。这与固定序列程序类似：若序列中靠前的检验功效不足，程序会提前停止（见 2.6 节）。

<div class="box warn">
<div class="box-title">SD1PC 与 SD2PC 的选择</div>
<p>如果单调性有临床或药理依据，并且事先写进分析方案，SD2PC 是更好的选择；如果高剂量回落不能排除，SD1PC 更稳健，但代价是临界值更高、功效更低。不要看了数据再选程序：这会破坏 FWER 控制。一个实用的折中是预先规定 SD1PC 为主分析、SD2PC 为敏感性分析，并说明两者结论差异的含义。</p>
</div>

#### 同时置信区间

比值 $\lambda_1,\ldots,\lambda_m$ 的同时置信区间可用 Bretz, Hothorn and Hsu（2003）的方法构造。由 (3.15) 的 $t_i$ 服从 $t_\nu$，边际 $100(1-\alpha)\%$ 置信下限由 $t_i\le t_\alpha(\nu)$ 解出：

$$L_i=\frac{\bar y_0\bar y_i-\sqrt{a_0\bar y_i^2+a_i\bar y_0^2-a_0a_i}}{\bar y_0^2-a_0},\qquad a_i=\frac{t_\alpha^2(\nu)s^2}{n_i},\quad 0\le i\le m. \tag{3.16a}$$

在得到边际下限后，仿照 Hsu and Berger（1999）的序贯程序得到同时下限 $\widetilde L_i$：

- **第 1 步**：若 $L_m\le\lambda$，令 $\widetilde L_m=L_m$，其余 $\widetilde L_j$（$1\le j<m$）无定义；否则令 $\widetilde L_m=\lambda$，进入第 2 步。
- **第 $i=2,\ldots,m$ 步**：若 $L_{m-i+1}\le\lambda$，令 $\widetilde L_{m-i+1}=L_{m-i+1}$，其余 $j<m-i+1$ 无定义；否则令 $\widetilde L_{m-i+1}=\lambda$，进入第 $i+1$ 步。
- **第 $m+1$ 步**：对仍然无定义的 $\widetilde L_i$，令 $\widetilde L_i=\min_{1\le j\le m}L_j$。

基于这些下限的 MINED 估计与 SD2PC 等价：从高剂量往下，只要 $L_i>\lambda$ 就把 $\widetilde L_i$ 设为 $\lambda$（即「至少 $\lambda$」），第一个 $L_i\le\lambda$ 的剂量给出 MINED 的上界。

<div class="box note">
<div class="box-title">原书排版问题</div>
<p>印刷页 113 的第 1 步写成 $\widetilde L_k=L_m$，其中 $k$ 未定义；按上下文应为 $\widetilde L_m=L_m$。第 $m+1$ 步写成 $\widetilde L_i=\min_{1\le j\le m}L_i$，最小值里的下标是 $j$，被取值的却是 $L_i$；应为 $\min_{1\le j\le m}L_j$。这两处是记号排版错误，不影响程序本身。本讲按修正后的写法叙述。</p>
</div>

#### 重度抑郁障碍试验中的 MINED

考虑一项 II 期安慰剂对照平行组试验，四个剂量 10、20、40、60 mg/天（D1–D4），安慰剂 P，共 432 例。主要终点是 HAMD-17 相对基线的平均下降。表 3.2 给出汇总统计量（印刷页 114）：

| 组 | P | D1 | D2 | D3 | D4 |
|---|---:|---:|---:|---:|---:|
| $n$ | 85 | 87 | 88 | 87 | 85 |
| 均值 | 6.1 | 8.3 | 9.3 | 11.1 | 10.3 |
| 合并 SD | 6.6 | 6.6 | 6.6 | 6.6 | 6.6 |

取 $\lambda=1.2$（相对安慰剂改善 20% 为临床显著），并近似认为各组样本量相等，于是 $r_i=1$、$\rho_{ij}=1.2^2/(1.2^2+1)=0.590$。由 (3.15) 算出的 $t$ 统计量为（表 3.3）：

| 比较 | D1 vs P | D2 vs P | D3 vs P | D4 vs P |
|---|---:|---:|---:|---:|
| $t$ | 0.881 | 1.783 | 3.396 | 2.665 |

**SD1PC**：从 $H_4$ 开始，$t_{4,\max}=3.396$，临界值 $t_{0.025}(4,427,0.590)=2.427$，拒绝 $H_4'$。继续 $H_3$；由于 $t_{4,\max}=t_3=3.396$，可以跳过 $H_3$ 直接看 $H_2$。$t_{2,\max}=1.783$，临界值 $t_{0.025}(2,427,0.590)=2.207$，未超过，保留 $H_2'$；由嵌套关系，$H_1'$ 也保留。最后被拒绝的是 $H_3'$，故 $\widehat{\mathrm{MINED}}=3$。

**SD2PC**：$t_4=2.665$、$t_3=3.396$ 都大于 $t_{0.025}(427)=1.966$，拒绝 $H_4,H_3$；$t_2=1.783<1.966$，停止并保留 $H_2,H_1$。结论相同：$\widehat{\mathrm{MINED}}=3$。

边际 97.5% 置信下限为

$$L_1=1.031,\quad L_2=1.172,\quad L_3=1.420,\quad L_4=1.309.$$

同时下限：$L_4,L_3>1.2$，故 $\widetilde L_4=\widetilde L_3=1.2$；$L_2=1.172<1.2$，故 $\widetilde L_2=1.172$；$\lambda_1$ 的下限仍无定义。这与 SD2PC 的结论一致：D3 是 MINED，D2 不能被宣称有效。

<div class="box note">
<div class="box-title">R 复算：HAMD 的 $t$、临界值与 $L_i$</div>
<p>用表 3.2 的均值、SD 与样本量直接代入 (3.15)，得到 $t=(0.881,1.783,3.396,2.665)$，与表 3.3 逐位一致。用 <code>mvtnorm::pmvt()</code> 计算 $t_{0.025}(4,427,0.590)=2.4266$、$t_{0.025}(2,427,0.590)=2.2075$、$t_{0.025}(427)=1.9655$；用 (3.16a) 得到 $L=(1.031,1.172,1.420,1.309)$，与书中完全一致。这说明书中的例子在算术上是自洽的。</p>
</div>

```html
<div class="viz" data-viz id="viz-03-stepdown">
  <div class="viz-head">
    <p class="viz-title">图 3.2　SD1PC 与 SD2PC 的逐步下降路径</p>
    <p class="viz-sub">数据为原书表 3.3（HAMD，印刷页 114）与表 3.5（水蚤，印刷页 117）。大点是程序实际使用的统计量：SD1PC 用累积最大值（MINED 取 $j\le i$，MAXSD 取 $j\ge i$），SD2PC 用单元 $t_i$；虚线是该步的临界值。点高于虚线即拒绝。用「下一步」走完路径，观察两种程序在何处分岔。</p>
  </div>
  <div class="viz-body">
    <div class="viz-controls">
      <div class="ctl">
        <label for="v3-target">目标剂量</label>
        <select id="v3-target">
          <option value="mined" selected>MINED（HAMD 抑郁试验）</option>
          <option value="maxsd">MAXSD（水蚤毒理研究）</option>
        </select>
      </div>
      <div class="ctl">
        <label for="v3-proc">程序</label>
        <select id="v3-proc">
          <option value="sd1" selected>SD1PC（不要求单调）</option>
          <option value="sd2">SD2PC（要求单调）</option>
        </select>
      </div>
      <div class="ctl" style="min-width:auto">
        <label>&nbsp;</label>
        <div style="display:flex;gap:8px">
          <button id="v3-next" class="icon-btn" style="width:auto;padding:6px 12px;font-size:.82rem">下一步</button>
          <button id="v3-reset" class="icon-btn" style="width:auto;padding:6px 12px;font-size:.82rem">重置</button>
        </div>
      </div>
    </div>
    <div id="v3-step-chart"></div>
    <div class="viz-readout prose" id="v3-step-readout"></div>
    <div class="viz-legend">
      <span class="item"><span class="swatch" style="background:var(--series-1)"></span>程序统计量（已检验）</span>
      <span class="item"><span class="swatch" style="background:var(--series-2)"></span>单元 $t_i$</span>
      <span class="item"><span class="swatch" style="background:var(--line-strong)"></span>临界值</span>
    </div>
  </div>
</div>
<script>
(function () {
  function init() {
    var host = document.getElementById("v3-step-chart");
    if (!host || !window.MTest) return;
    var T = window.MTest;
    var selTarget = document.getElementById("v3-target");
    var selProc = document.getElementById("v3-proc");
    var nextBtn = document.getElementById("v3-next");
    var resetBtn = document.getElementById("v3-reset");
    var read = document.getElementById("v3-step-readout");
    var sets = {
      mined: {
        name: "MINED（HAMD）",
        labels: ["D1", "D2", "D3", "D4"],
        hyp: ["H1", "H2", "H3", "H4"],
        t: [0.881, 1.783, 3.396, 2.665],
        order: [3, 2, 1, 0],
        crit1: { 4: 2.427, 3: 2.338, 2: 2.207, 1: 1.966 },
        crit2: 1.966,
        type: "mined",
        yDomain: [-0.6, 4.2],
        yTicks: [0, 1, 2, 3, 4]
      },
      maxsd: {
        name: "MAXSD（水蚤）",
        labels: ["D1", "D2", "D3", "D4", "D5"],
        hyp: ["H1", "H2", "H3", "H4", "H5"],
        t: [18.082, 12.692, 6.838, 1.774, -5.505],
        order: [0, 1, 2, 3, 4],
        crit1: { 5: 2.307, 4: 2.224, 3: 2.114, 2: 1.952, 1: 1.652 },
        crit2: 1.652,
        type: "maxsd",
        yDomain: [-7, 20],
        yTicks: [-5, 0, 5, 10, 15, 20]
      }
    };
    var state = { step: 0, done: false };

    function currentSet() { return sets[selTarget.value]; }
    function isSD1() { return selProc.value === "sd1"; }

    function stepInfo(S, s) {
      var h = S.order[s];
      var m = S.t.length;
      var stat;
      if (isSD1()) {
        if (S.type === "mined") {
          stat = Math.max.apply(null, S.t.slice(0, h + 1));
        } else {
          stat = Math.max.apply(null, S.t.slice(h));
        }
        var k = S.type === "mined" ? h + 1 : m - h;
        return { h: h, stat: stat, crit: S.crit1[k], k: k };
      }
      return { h: h, stat: S.t[h], crit: S.crit2, k: 1 };
    }

    function isReject(S, s) {
      var q = stepInfo(S, s);
      return q.stat > q.crit;
    }

    function estimate(S, stopStep) {
      if (stopStep === 0) return null;
      return S.order[stopStep - 1] + 1;
    }

    function reset() {
      var S = currentSet();
      state.step = 0;
      state.done = !isReject(S, 0);
      draw();
    }

    function draw() {
      var S = currentSet();
      var m = S.t.length;
      var chart = new T.Chart(host, {
        height: 340,
        margin: { top: 24, right: 26, bottom: 52, left: 66 },
        xLabel: "检验顺序（按程序实际顺序）",
        yLabel: "t 统计量",
        xDomain: [0.5, m + 0.5],
        yDomain: S.yDomain,
        xTickValues: S.labels.map(function (_, i) { return i + 1; }),
        yTickValues: S.yTicks,
        xFormat: function (v) { return S.labels[S.order[Math.round(v) - 1]]; },
        yFormat: function (v) { return v.toFixed(0); }
      });
      chart.setScales([0.5, m + 0.5], S.yDomain).axes();
      chart.hline(0, { color: "var(--line)", dash: "3 3" });

      for (var s = 0; s < m; s++) {
        var q = stepInfo(S, s);
        var x = s + 1;
        var tested = s <= state.step;
        var rejected = s < state.step ? true : (s === state.step ? !state.done : false);
        var future = s > state.step;
        chart.dots([[x, S.t[q.h]]], { color: "var(--series-2)", r: 3.2 });
        chart.line([[x - 0.34, q.crit], [x + 0.34, q.crit]], {
          color: s === state.step ? "var(--accent)" : "var(--line-strong)",
          width: s === state.step ? 2 : 1.2,
          dash: "5 4",
          opacity: future ? 0.55 : 1
        });
        var col = future ? "var(--line-strong)" : "var(--series-1)";
        if (tested && rejected) {
          chart.dots([[x, q.stat]], { color: col, r: 5.2 });
        } else {
          chart.dots([[x, q.stat]], { color: col, r: 5.2, ring: false });
          chart.dots([[x, q.stat]], { color: "var(--surface-1)", r: 2.9, ring: false });
        }
        if (tested) {
          chart.label(x, q.stat, rejected ? "拒绝" : "保留", {
            anchor: "middle", dy: rejected ? -12 : 18,
            color: rejected ? "var(--series-1)" : "var(--danger)"
          });
        }
      }

      var pts = [];
      for (var s2 = 0; s2 <= state.step; s2++) {
        pts.push([s2 + 1, stepInfo(S, s2).stat]);
      }
      if (pts.length > 1) chart.line(pts, { color: "var(--series-1)", width: 1.4, opacity: 0.45 });

      var qNow = stepInfo(S, state.step);
      var msg = "<b>" + S.name + "，程序 " + (isSD1() ? "SD1PC" : "SD2PC") + "</b>。";
      msg += "当前第 " + (state.step + 1) + " 步：" + S.hyp[qNow.h] + "（" + S.labels[qNow.h] + "）。";
      msg += "单元 $t=" + S.t[qNow.h].toFixed(3) + "$，程序统计量 $=" + qNow.stat.toFixed(3) + "$，";
      msg += "临界值 $=" + qNow.crit.toFixed(3) + "$（" + (isSD1() ? "$k=" + qNow.k + "$" : "$k=1$") + "），";
      msg += state.done ? "<b>保留</b>。" : "<b>拒绝</b>。";
      if (state.done) {
        var est = estimate(S, state.step);
        if (S.type === "mined") {
          if (est === null) {
            msg += "<br>结论：$H_4$ 一开始就被保留，没有剂量可宣称有效，$\\widehat{\\mathrm{MINED}}$ 无定义。";
          } else {
            msg += "<br>结论：最后被拒绝的是 $H_" + est + "$，故 $\\widehat{\\mathrm{MINED}}=" + est + "$。";
          }
        } else {
          if (est === null) {
            msg += "<br>结论：$H_1$ 一开始就被保留，所有剂量都不安全，$\\widehat{\\mathrm{MAXSD}}$ 无定义。";
          } else {
            msg += "<br>结论：最后被拒绝的是 $H_" + est + "$，故 $\\widehat{\\mathrm{MAXSD}}=" + est + "$。";
          }
        }
      } else {
        msg += "<br>点「下一步」继续。";
      }
      if (S.type === "mined") {
        msg += "<br><span class='muted'>MINED 从高剂量往低剂量走；SD1PC 的统计量是 $\\max_{j\\le i}t_j$，SD2PC 是 $t_i$。</span>";
      } else {
        msg += "<br><span class='muted'>MAXSD 从低剂量往高剂量走；SD1PC 的统计量是 $\\max_{j\\ge i}t_j$，临界值维数 $k=m-i+1$；SD2PC 是 $t_i$。</span>";
      }
      read.innerHTML = msg;
    }

    nextBtn.addEventListener("click", function () {
      if (state.done) return;
      var S = currentSet();
      if (state.step < S.t.length - 1) {
        state.step++;
        state.done = !isReject(S, state.step);
        draw();
      }
    });
    resetBtn.addEventListener("click", reset);
    selTarget.addEventListener("change", reset);
    selProc.addEventListener("change", reset);
    reset();
  }
  (window.__viz = window.__viz || []).push(init);
})();
</script>
```

### 3.3.2 最大安全剂量的估计

把 3.3.1 的方法推广到安全性或毒性终点。为与 (3.12)、(3.15) 及文献记号一致，假定<strong>较低的 $\mu_i$ 对应更高的毒性或安全性担忧</strong>。仍用比值 $\lambda_i=\mu_i/\mu_0$，但此时 $\lambda<1$：若 $\lambda_i>\lambda$，称剂量 $i$ 安全；否则不安全。例如 $\lambda=0.8$ 表示安全水平下降超过 20%（等价地，毒性升高超过 20%）不可接受。

安全性或毒性反应通常预期单调（与疗效反应不同），因此对任意固定 $\lambda<1$，下面两个 MAXSD 定义等价：

$$\mathrm{MAXSD}=\max\{i:\lambda_i>\lambda\},$$

$$\mathrm{MAXSD}=\max\{i:\lambda_j>\lambda\ \text{对一切}\ 1\le j\le i\}.$$

检验的假设与 (3.12) 相同，只是 $H_i$ 现在表示「剂量 $i$ 不安全」。令

$$\widehat{\mathrm{MAXSD}}=\max\{i:H_j\ \text{对一切}\ 1\le j\le i\ \text{被拒绝}\},$$

我们关心

$$P(\widehat{\mathrm{MAXSD}}>\mathrm{MAXSD})\le\alpha. \tag{3.17}$$

注意方向：MINED 的错误是「估计低了」（把无效剂量说成有效），MAXSD 的错误是「估计高了」（把不安全剂量说成安全）。两者的 FWER 控制方向相反，程序也随之反向。

把 SD1PC 与 SD2PC 用于 MAXSD，需要做三处修改：

1. 两个程序都从 $H_1$ 开始；若 $H_1$ 被拒绝（剂量 1 安全），转向 $H_2$，依此类推。
2. 若 $H_1$ 不能被拒绝，程序自动保留所有假设，判定所有剂量都不安全；此时 MAXSD 无定义。
3. SD1PC 拒绝 $H_i$ 的条件是

$$t_{i,\max}=\max_{i\le j\le m}t_j>t_\alpha(k,\nu,\mathbf R_k),\qquad k=m-i+1,$$

其中 $\mathbf R_k=\{\rho_{ij}\}$。SD2PC 仍用 $t_i>t_\alpha(\nu)$。

<div class="box key">
<div class="box-title">为什么 MAXSD 的 UI 统计量取「剩余高剂量」的最大值</div>
<p>MINED 从高剂量往低剂量走，$H_i'=\bigcap_{j\le i}H_j$，所以累积最大值取 $j\le i$。MAXSD 从低剂量往高剂量走，要证明「从 1 到 $i$ 都安全」，对应的交集是 $\bigcap_{j=i}^m H_j$（剩余的高剂量），所以 UI 统计量取 $j\ge i$ 的最大值，临界值的维数 $k=m-i+1$ 也随 $i$ 递减。方向相反，逻辑相同：每一步都要对「包含当前假设的所有交集」做并交检验。</p>
</div>

#### 毒理学研究中的 MAXSD

水蚤（daphnid）毒理学研究（Tamhane et al., 2001）：日龄与遗传背景相同的水蚤随机分到八个处理（水对照、溶剂对照、六个农药浓度 3.125–100 ppm），每组初始 40 只。两个对照无显著差异，合并；100 ppm 因死亡过多剔除。最终六组：对照（0）与 3.125、6.25、12.5、25、50 ppm（记为 1–5）。终点是 21 天后体长；体长相对对照下降 15% 为生物学显著，取 $\lambda=0.85$。表 3.4 给出汇总统计量（印刷页 116）：

| 组 | 0 | 1 | 2 | 3 | 4 | 5 |
|---|---:|---:|---:|---:|---:|---:|
| $n$ | 80 | 38 | 39 | 35 | 35 | 33 |
| 均值 | 4.000 | 3.991 | 3.811 | 3.631 | 3.460 | 3.211 |
| 合并 SD | 0.174 | 0.174 | 0.174 | 0.174 | 0.174 | 0.174 |

取单侧 $\alpha=0.05$。由 (3.15) 得 $t=(18.082,12.692,6.838,1.774,-5.505)$（表 3.5）。近似取 $r_i=80/36=2.22$，$\rho_{ij}=0.85^2/(0.85^2+2.22)=0.245$。SD1PC 的临界值为

$$t_{0.05}(5,254,0.245)=2.307,\quad t_{0.05}(4,254,0.245)=2.224,\quad t_{0.05}(3,254,0.245)=2.114,$$
$$t_{0.05}(2,254,0.245)=1.952,\quad t_{0.05}(1,254,0.245)=1.652.$$

SD2PC 的临界值为 $t_{0.05}(254)=1.652$。

**SD1PC**：从 $H_1$ 开始。$t_{1,\max}>2.307$、$t_{2,\max}>2.224$、$t_{3,\max}>2.114$，前三个假设被拒绝；但 $t_{4,\max}<1.952$，$H_4$ 不能拒绝。程序自动保留序列中最后一个假设，$\widehat{\mathrm{MAXSD}}=3$。

**SD2PC**：五个假设从 $H_1$ 起依次检验。前四个 $t$ 都大于 1.652，拒绝 $H_1$–$H_4$；$t_5=-5.505<1.652$，保留 $H_5$，故 $\widehat{\mathrm{MAXSD}}=4$。

两个程序给出不同答案，原因是 $H_4$ 的检验统计量：SD1PC 用 $t_{4,\max}=\max(t_4,t_5)=1.774$，临界值 1.952；SD2PC 用 $t_4=1.774$，临界值 1.652。SD2PC 因为假定了单调性，临界值更低，把剂量 4 判为安全；SD1PC 更保守，只敢承受到剂量 3。这个例子很好地说明了「单调性假定换来功效，也换来风险」。

<div class="box note">
<div class="box-title">R 复算：水蚤的 $t$ 与临界值</div>
<p>用表 3.4 的均值、SD 与样本量代入 (3.15)，得到 $t=(18.066,12.685,6.846,1.778,-5.477)$，与表 3.5 的 $18.082,12.692,6.838,1.774,-5.505$ 相差不超过 0.03，差异来自表中均值与 SD 的舍入。用 <code>pmvt()</code> 计算 $t_{0.05}(k,254,0.245)$，得到 $2.307,2.224,2.114,1.951,1.651$，与书中的 $2.307,2.224,2.114,1.952,1.652$ 在三位小数内一致。$t_{0.05}(254)=1.6509$，书中为 1.652。</p>
</div>

---

## 3.4 目标剂量估计的检验效能与样本量计算

Tamhane, Shi and Strassburger（2006）讨论了用 SD2PC 设计试验以估计 MAXSD 的问题。把功效定义为「拒绝所有不真的 $H_i$」的概率。功效要求需要两个常数：$\delta$（$0<\delta<1-\lambda$）与 $1-\beta$（$\alpha<1-\beta<1$），并写成

$$P\left\{\text{拒绝所有不真的 }H_i,\ \text{且}\ \min_{j\le i}\mu_j\ge(\lambda+\delta)\mu_0\right\}\ge1-\beta. \tag{3.18}$$

例如 $\lambda=0.85$、$\delta=0.05$、$1-\beta=0.80$：均值为 $\mu_i>0.85\mu_0$ 的剂量都是安全的，但我们希望保证「均值为 $\mu_i>0.90\mu_0$ 的一切连续剂量都被判为安全」的概率至少 0.80。这里 $\delta$ 是「安全裕度」：比阈值 $\lambda\mu_0$ 再高 $\delta\mu_0$ 的剂量，必须被可靠地判为安全。

Tamhane et al.（2006）证明，在约束 $\mu_i\ge(\lambda+\delta)\mu_0$（$1\le i\le m$）与 $\mu_{m+1}<(\lambda+\delta)\mu_0$（某个 $m\le k$）下，功效在 $m=k$、即所有剂量都安全且 $\mu_1=\cdots=\mu_k=(\lambda+\delta)\mu_0$ 时最小。进一步，当 $n_1=\cdots=n_k=n$、$n_0/n=r$ 时，最小功效为

$$\int_0^\infty\left\{\int_{-\infty}^{\infty}\Phi^k\left[\frac{\tau z+c(u)}{\sqrt{1-\tau^2}}\right]\phi(z)\,dz\right\}h_\nu(u)\,du, \tag{3.19}$$

其中

$$c(u)=-t_\alpha(\nu)u+\frac{\delta(\mu_0/\sigma)}{\sqrt{1/n+\lambda^2/n_0}},\qquad \tau=\frac{\lambda}{\sqrt{r+\lambda^2}},$$

而 $h_\nu(u)$ 是 $U=\sqrt{\chi_\nu^2/\nu}$ 的概率密度：

$$h_\nu(u)=\frac{2(\nu/2)^{\nu/2}}{\Gamma(\nu/2)}u^{\nu-1}e^{-\nu u^2/2},\qquad u\ge0.$$

这个积分的结构值得拆开看：

- 内层对 $z$ 积分，是给定 $U=u$ 后，$k$ 个相关的 $t$ 统计量同时超过临界值的条件概率。$\tau z$ 是共同因子，$\sqrt{1-\tau^2}$ 是各自的特异因子；$\Phi^k$ 来自 $k$ 个近似独立的特异因子。
- 外层对 $u$ 积分，是把 $U$（残差标准差的抽样波动）积分掉。$h_\nu$ 在 $\nu$ 大时集中在 1 附近，$\nu$ 小时更分散，所以小样本的积分更宽，功效更低。
- $c(u)$ 里的 $-t_\alpha(\nu)u$ 是临界值随 $U$ 的缩放；$\delta(\mu_0/\sigma)/\sqrt{1/n+\lambda^2/n_0}$ 是标准化效应。效应越大、样本量越大，$c(u)$ 越大，功效越高。

该式可用于给定 $n_0,n,k,\delta,\mu_0/\sigma,\alpha$ 计算功效，也可反解样本量：

$$\text{最小化 }N=n_0+kn\quad\text{受约束于}\quad (3.19)\ge1-\beta.$$

表 3.6 给出 $\alpha=0.05$、$\delta(\mu_0/\sigma)=0.50$ 下的最优样本量（印刷页 119）。节选：

| $k$ | $1-\beta$ | $\lambda$ | $n_0$ | $n$ | $N$ |
|---:|---:|---:|---:|---:|---:|
| 3 | 0.70 | 0.80 | 58 | 47 | 199 |
| 3 | 0.80 | 0.90 | 84 | 58 | 258 |
| 3 | 0.90 | 0.90 | 107 | 73 | 326 |
| 4 | 0.80 | 0.90 | 97 | 61 | 341 |
| 5 | 0.80 | 0.90 | 110 | 63 | 425 |
| 5 | 0.90 | 0.90 | 110 | 63 | 425 |

最后一行有问题：它和上一行完全相同，但目标功效从 0.80 提高到 0.90。用 (3.19) 复算，$k=5$、$\lambda=0.90$、$n_0=110$、$n=63$ 的功效约为 0.804，不是 0.90；因此最后一行是原书的排版/数值错误，引用时应以复算为准（见「原书问题记录」）。

这些样本量计算不要求知道剂量-反应函数的形状：剂量-反应被当作阶梯函数。若假定线性反应，样本量可以显著节省。Tamhane et al.（2006）给出线性反应下的解析功效与样本量表。例如 $k=3$、$1-\beta=0.80$、$\lambda=0.90$、$\delta(\mu_0/\sigma)=0.50$：阶梯函数假设下 $n_0=84$、$n=58$、$N=258$；线性反应假设下 $n_0=61$、$n=41$、$N=184$，节省 29%。

<div class="box note">
<div class="box-title">R 复算：表 3.6 的 18 行</div>
<p>用 <code>mvtnorm::pmvt()</code> 的非中心多元 $t$ 分布计算 (3.19)，18 行中有 17 行的功效落在目标值的 $\pm0.005$ 内（例如 $k=3$、目标 0.80、$\lambda=0.90$ 得 0.8037；$k=5$、目标 0.80、$\lambda=0.90$ 得 0.8041）。唯一例外是最后一行：目标 0.90，复算 0.8041，与上一行相同。这为「最后一行是笔误」提供了数值证据。</p>
</div>

<div class="box key">
<div class="box-title">样本量、形状与保守性</div>
<p>阶梯函数假设不利用剂量-反应形状，因此更保守；线性假设利用形状，样本量更小，但若形状不是线性，功效会下降。这与 3.2 的对比系数问题是同一件事的两面：<strong>你假定得越多，样本量越省，但假定错了代价越大</strong>。MCP-Mod 的动机之一，就是用多个候选模型分担这个风险。</p>
</div>

---

## 3.5 结合多重检验与建模的混合途径

3.2 与 3.3 的多重比较程序把剂量当定性因子，稳健但不能内插；建模途径能内插，但依赖模型选择。混合途径把两者接起来：先用多重对比检验检测信号，再用显著模型估计目标剂量。3.5.1 回顾建模技术，3.5.2 讲 MCP-Mod 五步，3.5.3 用哮喘试验完整走一遍。

### 3.5.1 建模技术

对连续反应 $y$（疗效或安全性），假定平行组设计，剂量 $d_1,\ldots,d_m$ 加安慰剂 $d_0$，共 $m+1\ge3$ 组。单向布局模型为

$$y_{ij}=f(d_i,\boldsymbol\theta)+\varepsilon_{ij},\qquad i=0,1,\ldots,m,\quad j=1,\ldots,n_i, \tag{3.20}$$

其中 $\boldsymbol\theta$ 是模型参数，$\varepsilon_{ij}\sim N(0,\sigma^2)$。协变量与析因处理结构可在 3.5.2 中引入。

通常只需考虑标准化模型。若 $f$ 可写成

$$f(d,\boldsymbol\theta)=\theta_0+\theta_1f^0(d,\boldsymbol\theta^0),$$

则只需考虑 $f^0$。表 3.7 列出常用模型及其标准化形式（印刷页 121）：

| 模型 | $f(d,\boldsymbol\theta)$ | $f^0(d,\boldsymbol\theta^0)$ |
|---|---|---|
| 线性 | $E_0+\delta d$ | $d$ |
| 线性对数剂量 | $E_0+\delta\log(d+1)$ | $\log(d+1)$ |
| $E_{\max}$ | $E_0+E_{\max}d/(ED_{50}+d)$ | $d/(ED_{50}+d)$ |
| 指数 | $E_0+E_1\exp(d/\delta)$ | $\exp(d/\delta)$ |
| Logistic | $E_0+E_{\max}/\{1+\exp[(ED_{50}-d)/\delta]\}$ | $1/\{1+\exp[(ED_{50}-d)/\delta]\}$ |
| Sigmoid $E_{\max}$ | $E_0+E_{\max}d^h/(ED_{50}^h+d^h)$ | $d^h/(ED_{50}^h+d^h)$ |
| 二次 | $E_0+\beta_1d+\beta_2d^2$ | $d+(\beta_2/|\beta_1|)d^2$ |
| Beta | $E_0+E_{\max}B(\alpha,\beta)(d/D)^\alpha(1-d/D)^\beta$ | $B(\alpha,\beta)(d/D)^\alpha(1-d/D)^\beta$ |

这些形状见图 3.4（线性、线性对数、$E_{\max}$、指数、logistic、sigmoid $E_{\max}$、二次、Beta）。$E_{\max}$ 模型最常用：$ED_{50}$ 是达到最大效应一半的剂量，$E_{\max}$ 是平台效应。若已知「剂量 $d^*$ 处达到最大效应的 $p^*$」，则

$$\widehat{ED}_{50}=\frac{d^*(1-p^*)}{p^*}.$$

例如 $d^*=1$、$p^*=0.8$，则 $ED_{50}=0.25$。其他模型的类似表达式见 Pinheiro, Bretz and Branson（2006）。

非线性最小二乘可用 Gauss–Newton 算法，R 的 `nls()`、`gnls()` 与 SAS 的 `PROC NLIN` 都可拟合。建模途径的灵活性来自内插，但也把结论绑在模型上：模型选错，目标剂量就偏。这就是 3.5.2 要解决的问题。

### 3.5.2 MCP-Mod：多重比较与建模的一体化

MCP-Mod（Bretz et al., 2005）分五步：

1. **识别候选模型**：选一组可能刻画真实剂量-反应曲线的参数模型。
2. **导出最优对比**：对每个候选模型，导出使检测该形状的边际功效最大的对比系数。
3. **检验信号**：用多重对比检验同时检验这些对比，控制 FWER。
4. **选择模型**：若信号显著，选最显著的模型，或按 AIC/BIC 选，或对显著模型做模型平均。
5. **估计目标剂量**：用选定的模型估计 MINED/MAXSD，并评估不确定性。

前两步在设计阶段完成，不需要试验数据；后三步在数据出来后进行。

#### 步骤 1：候选模型集

给定 $M$ 个候选模型 $\mathcal M=\{M_\ell,\ell=1,\ldots,M\}$。每个模型由一个固定均值向量 $\boldsymbol\beta_\ell^0=(\beta_{\ell0}^0,\ldots,\beta_{\ell m}^0)'$ 表示，它是标准化模型 $f_\ell^0(d_i,\boldsymbol\theta_\ell^0)=\beta_{\ell i}^0$ 导出的参数子向量。候选集可以包含不同函数形式，也可以对同一函数形式取不同参数。实践中，候选集要与临床团队、药动/药效人员、统计师共同确定。

#### 步骤 2：最优对比

在 ANCOVA 框架下，剂量用示性函数表示。检验

$$H:\mathbf c'\boldsymbol\beta^0=0\quad\text{对}\quad K:\mathbf c'\boldsymbol\beta^0>0,$$

其中 $\mathbf c=(c_0,\ldots,c_m)'$ 是已知对比向量，$\sum c_i=0$。单个对比检验统计量为

$$t=\frac{\mathbf c'\hat{\boldsymbol\beta}^0}{\hat\sigma\sqrt{\mathbf c'(\mathbf X'\mathbf X)_0^-\mathbf c}},$$

其中 $(\mathbf X'\mathbf X)_0^-$ 是 $(\mathbf X'\mathbf X)^-$ 中与 $\boldsymbol\beta^0$ 对应的子矩阵。在 $H$ 下 $t\sim t_\nu$；否则为非中心 $t$，非中心性参数为

$$\tau=\frac{\mathbf c'\boldsymbol\beta^0}{\sigma\sqrt{\mathbf c'(\mathbf X'\mathbf X)_0^-\mathbf c}}.$$

计划阶段 $\boldsymbol\beta^0$ 与 $\sigma$ 视为已知；对固定设计 $\mathbf X$，$\tau$ 只依赖 $\mathbf c$。使 $\tau(\mathbf c)$ 最大的对比为

$$\mathbf c_{\mathrm{opt}}=\boldsymbol\Sigma^-\left(\boldsymbol\beta^0-\frac{\boldsymbol\beta^{0'}\boldsymbol\Sigma^-\mathbf 1}{\mathbf 1'\boldsymbol\Sigma^-\mathbf 1}\mathbf 1\right),\qquad \boldsymbol\Sigma=(\mathbf X'\mathbf X)_0^-. \tag{3.22}$$

这个解不唯一，因为 $\tau(\gamma\mathbf c)=\tau(\mathbf c)$ 对任意 $\gamma>0$ 成立；为唯一性，规定 $\|\mathbf c_{\mathrm{opt}}\|=1$。在单向方差分析中，$\boldsymbol\beta^0$ 退化为 $\boldsymbol\mu^0$，$\boldsymbol\Sigma^-=\operatorname{diag}(n_0^{-1},\ldots,n_m^{-1})$，于是

$$\mathbf c_{\mathrm{opt}}=\begin{pmatrix}n_0(\mu_0^0-\bar\mu^0)\\\vdots\\n_m(\mu_m^0-\bar\mu^0)\end{pmatrix},\qquad \bar\mu^0=\frac{\sum n_i\mu_i^0}{\sum n_i}.$$

均衡情形下 $n_i$ 相等，$\mathbf c_{\mathrm{opt}}$ 与样本量无关，只取决于标准化均值与总均值之差。直观上，最优对比就是「把模型的均值形状中心化，再按样本量加权」。

#### 步骤 3：检验信号

对每个候选模型 $\ell$，由 (3.22) 得 $\mathbf c_{\mathrm{opt},\ell}$，检验 $H_\ell:\mathbf c_{\mathrm{opt},\ell}'\boldsymbol\beta^0=0$，统计量

$$t_\ell=\frac{\mathbf c_{\mathrm{opt},\ell}'\hat{\boldsymbol\beta}^0}{\hat\sigma\sqrt{\mathbf c_{\mathrm{opt},\ell}'(\mathbf X'\mathbf X)_0^-\mathbf c_{\mathrm{opt},\ell}}}.$$

取 $t_{\max}=\max_\ell t_\ell$，或等价地用校正 p 值 $\min_\ell p_\ell<\alpha$。若 $t_{\max}>q$，得出剂量-反应显著的结论；否则 MCP-Mod 停止，不再做目标剂量推断。

临界值 $q=t_\alpha(M,\nu,\mathbf R)$ 来自 $M$ 元 $t$ 分布，相关矩阵

$$\mathbf R=\mathbf D\mathbf C'(\mathbf X'\mathbf X)_0^-\mathbf C\mathbf D,\qquad \mathbf C=(\mathbf c_{\mathrm{opt},1},\ldots,\mathbf c_{\mathrm{opt},M}),\qquad \mathbf D=\operatorname{diag}\left(\mathbf c_{\mathrm{opt},\ell}'(\mathbf X'\mathbf X)_0^-\mathbf c_{\mathrm{opt},\ell}\right)^{-1/2}.$$

这一步把 FWER 控制在 $\alpha$：只要 $t_{\max}$ 的临界值来自联合分布，至少一个假阳性模型被选中的概率就不超过 $\alpha$。

#### 步骤 4：模型选择

一旦信号显著，选一个模型做最终估计。由于最大对比检验是和谐的，若 $t_{\max}$ 显著，我们知道哪个单个对比显著。可以：

- 选与最显著检验统计量对应的模型及参数向量；
- 构造所有显著模型的参考集 $\mathcal M^*$，在 $\mathcal M^*$ 内按 AIC/BIC 选一个，或保留 $\mathcal M^*$ 做模型平均（Buckland et al., 1997）。

注意：这一步的模型选择发生在「信号显著」之后，所以它不控制「选错模型」的概率；它控制的是「在没有信号时宣称有信号」的 FWER。目标剂量的估计误差要用 bootstrap 或模型平均来评估，不能把 AIC 选出的模型当成已知真模型。

#### 步骤 5：估计目标剂量

把选定模型拟合到数据，反解目标剂量。若关注 MINED，把 (3.9)/(3.10) 扩展到连续剂量范围 $(d_0,d_m]$：与模型 $f(d,\boldsymbol\theta)$ 对应的 MINED 是 $(d_0,d_m]$ 中满足

$$f(d,\boldsymbol\theta)-f(d_0,\boldsymbol\theta)\ge\delta\quad\text{（绝对尺度）}$$

或

$$\frac{f(d,\boldsymbol\theta)}{f(d_0,\boldsymbol\theta)}\ge\gamma\quad\text{（相对尺度）}$$

的最小剂量，其中 $\delta>0$、$\gamma>1$ 是临床相关效应，后者要求 $f(d_0,\boldsymbol\theta)>0$。安全性终点与 MAXSD 可类似推广。

<div class="box key">
<div class="box-title">MCP-Mod 到底控制了什么</div>
<p>它控制的是<strong>第一阶段「有没有剂量-反应信号」的 FWER</strong>：在 $M$ 个候选模型上取 $t_{\max}$，临界值来自多元 $t$，所以没有信号时错误宣称有信号的概率不超过 $\alpha$。它<strong>不</strong>控制「选错模型」或「MINED 估计偏误」的概率；这两件事要靠模型选择准则、模型平均、bootstrap 和敏感性分析来处理。把 MCP-Mod 说成「同时解决了模型不确定性与多重性」是不准确的；它解决的是「用多重检验守门，再用模型内插」这个组合问题。</p>
</div>

### 3.5.3 哮喘剂量探索试验

本节用一项哮喘适应症新化合物的剂量探索试验演示 MCP-Mod。试验考察四个剂量 0.25、0.5、1、2 mg（每日一次），另设安慰剂与阳性对照；主要终点是治疗 14 天后谷值（给药后 24 小时）FEV$_1$ 相对基线的变化。两个目标：确定 FEV$_1$ 的期望变化是否随剂量而变；若是，为 III 期项目挑选一个剂量，使 FEV$_1$ 相对基线较安慰剂改善 120 mL。

为减小患者间变异，最初考虑交叉设计；但 6 个处理与 7 天洗脱期使完全交叉不可行。最终采用平衡不完全区组（BIB）交叉设计：每位患者接受 6 个处理中的 4 个，治疗顺序以 30 人为一个区组，在随机化前确定，以平衡顺序与组合。模型中把患者、治疗顺序、周期与基线 FEV$_1$ 作为固定效应。患者与周期等协变量在试验前已知，因此可在计划阶段纳入 $\mathbf X$。

#### 步骤 1：候选模型

与临床团队讨论后，选五个候选模型：$E_{\max}$ 两个、线性、logistic、二次。参数猜测来自同一化合物与同适应症其他药物的既往研究；预计最大治疗效应为较安慰剂改善 150 mL。表 3.8（印刷页 126）：

| 模型 | 表示 |
|---|---|
| $E_{\max}1$ | $168.8d/(0.250+d)$ |
| $E_{\max}2$ | $153.9d/(0.053+d)$ |
| 线性 | $75d$ |
| Logistic | $-7.14+157.24/\{1+\exp[(0.58-d)/0.191]\}$ |
| 二次 | $232.92d-90.2d^2$ |

五个形状见图 3.5：$E_{\max}1$ 在低剂量上升较快，$E_{\max}2$ 更早饱和，线性持续上升，logistic 呈 S 形，二次在高剂量处回落。

#### 步骤 2：本试验的最优对比

由于协变量存在，需用 (3.22) 的一般公式；$\mathbf X$ 取决于拟招募患者数。本试验样本量按保守的两两检验加 Bonferroni 校正确定为 $N=73$。根据预先定义的治疗顺序导出 $\mathbf X$，再用 (3.22) 得到表 3.9 的最优对比（印刷页 128）：

| 剂量 | $E_{\max}1$ | $E_{\max}2$ | 线性 | Logistic | 二次 |
|---:|---:|---:|---:|---:|---:|
| 0 | −0.815 | −0.886 | −0.477 | −0.525 | −0.724 |
| 0.25 | −0.099 | 0.115 | −0.316 | −0.400 | −0.236 |
| 0.5 | 0.141 | 0.217 | −0.159 | −0.119 | 0.142 |
| 1 | 0.329 | 0.267 | 0.162 | 0.471 | 0.589 |
| 2 | 0.445 | 0.288 | 0.789 | 0.573 | 0.228 |

表 3.10 给出对比之间的相关系数（印刷页 128）：

|  | $E_{\max}2$ | 线性 | Logistic | 二次 |
|---|---:|---:|---:|---:|
| $E_{\max}1$ | 0.957 | 0.803 | 0.861 | 0.929 |
| $E_{\max}2$ |  | 0.624 | 0.685 | 0.868 |
| 线性 |  |  | 0.924 | 0.674 |
| Logistic |  |  |  | 0.866 |

所有对比高度正相关。若用 Bonferroni，显著性水平为 $\alpha/M=0.05/5=0.01$，临界值 $t_{0.01}(\nu)=2.344$；用多元 $t$ 计入相关性，临界值为 $t_{0.05}(5,\nu,\mathbf R)=2.019$，明显更宽松。这里 $\nu=211$：73 位患者 × 4 次测量 = 292 个观测，设计矩阵的秩为 $1+72+3+5=81$，故 $\nu=292-81=211$。

#### 步骤 3：本试验的信号检验

从这一步起使用实际试验数据。五个模型对比的检验统计量为（表 3.11，印刷页 129）：

| 模型 | $E_{\max}1$ | $E_{\max}2$ | 线性 | Logistic | 二次 |
|---|---:|---:|---:|---:|---:|
| $t$ | 7.238 | 6.715 | 6.185 | 6.641 | 6.804 |

全部远大于 2.019，p 值几乎为零。剂量-反应信号确立，下一步考虑所有模型。

#### 步骤 4：本试验的模型选择

用 AIC 选择模型。表 3.12（印刷页 129）：

| 模型 | $E_{\max}$ | 线性 | Logistic | 二次 |
|---|---:|---:|---:|---:|
| AIC | −472.63 | −454.45 | NA | −469.89 |

logistic 模型未收敛，无法给出 AIC；候选集中虽有两个 $E_{\max}$，但只能得到一个 $E_{\max}$ 拟合。AIC 最小的是 $E_{\max}$，故选择 $E_{\max}$ 刻画剂量-反应。拟合结果为

$$\text{改善量}=\frac{168d}{0.36+d}.$$

#### 步骤 5：MINED 的估计

按拟合的 $E_{\max}$，产生 120 mL 临床相关改善的最小剂量估计为 0.84 mg。MINED 的精度用非参数 bootstrap 评估：在同一治疗顺序组内有放回抽患者（保持原设计），对每个重抽样数据集重跑完整 MCP-Mod，得到 MINED 的 bootstrap 样本；90% 置信区间取 5% 与 95% 分位数，为 [0.48, 1.45]。bootstrap 样本也用于评估剂量-反应曲线的精度，图 3.6 给出中位预测值与 90% 逐点置信带。

```html
<div class="viz" data-viz id="viz-03-mcpmod">
  <div class="viz-head">
    <p class="viz-title">图 3.3　候选模型形状与最优对比</p>
    <p class="viz-sub">左：表 3.8 的五个候选模型在剂量 0–2 mg 上的均值曲线（印刷页 126）；右：把所选模型的预测值中心化并归一化得到的最优对比（实心点），空心点为书中表 3.9 的印刷值（印刷页 128）。数据为原书表 3.8/3.9；右图按等样本量近似计算，书中用实际设计矩阵，故有微小差异。</p>
  </div>
  <div class="viz-body">
    <div class="viz-controls">
      <div class="ctl">
        <label for="v3-model">候选模型</label>
        <select id="v3-model">
          <option value="e1" selected>Emax1：168.8d/(0.250+d)</option>
          <option value="e2">Emax2：153.9d/(0.053+d)</option>
          <option value="lin">线性：75d</option>
          <option value="logi">Logistic：S 形</option>
          <option value="quad">二次：232.92d − 90.2d²</option>
        </select>
      </div>
    </div>
    <div class="viz-pair">
      <div>
        <div id="v3-model-chart"></div>
        <p class="viz-sub" style="margin:6px 0 0">均值曲线；大点为五个试验剂量。</p>
      </div>
      <div>
        <div id="v3-contrast-chart"></div>
        <p class="viz-sub" style="margin:6px 0 0">对比权重 $c$；$\sum_j c_j=0$，$\sum_j c_j^2=1$。</p>
      </div>
    </div>
    <div class="viz-readout prose" id="v3-mcp-readout"></div>
    <div class="viz-legend">
      <span class="item"><span class="swatch" style="background:var(--accent)"></span>所选模型</span>
      <span class="item"><span class="swatch" style="background:var(--line-strong)"></span>其他候选模型</span>
      <span class="item"><span class="swatch" style="background:var(--series-2)"></span>书中表 3.9</span>
    </div>
  </div>
</div>
<script>
(function () {
  function init() {
    var hostL = document.getElementById("v3-model-chart");
    var hostR = document.getElementById("v3-contrast-chart");
    if (!hostL || !hostR || !window.MTest) return;
    var T = window.MTest;
    var sel = document.getElementById("v3-model");
    var read = document.getElementById("v3-mcp-readout");
    var doses = [0, 0.25, 0.5, 1, 2];
    var doseLabels = ["0", "0.25", "0.5", "1", "2"];
    var models = {
      e1: { name: "Emax1", f: function (d) { return 168.8 * d / (0.250 + d); },
            book: [-0.815, -0.099, 0.141, 0.329, 0.445] },
      e2: { name: "Emax2", f: function (d) { return 153.9 * d / (0.053 + d); },
            book: [-0.886, 0.115, 0.217, 0.267, 0.288] },
      lin: { name: "线性", f: function (d) { return 75 * d; },
             book: [-0.477, -0.316, -0.159, 0.162, 0.789] },
      logi: { name: "Logistic", f: function (d) { return -7.14 + 157.24 / (1 + Math.exp((0.58 - d) / 0.191)); },
              book: [-0.525, -0.400, -0.119, 0.471, 0.573] },
      quad: { name: "二次", f: function (d) { return 232.92 * d - 90.2 * d * d; },
              book: [-0.724, -0.236, 0.142, 0.589, 0.228] }
    };

    function contrast(f) {
      var mu = doses.map(f);
      var mean = mu.reduce(function (a, b) { return a + b; }, 0) / mu.length;
      var c = mu.map(function (v) { return v - mean; });
      var norm = Math.sqrt(c.reduce(function (a, b) { return a + b * b; }, 0));
      return c.map(function (v) { return v / norm; });
    }

    function draw() {
      var key = sel.value;
      var M = models[key];
      var c = contrast(M.f);

      var L = new T.Chart(hostL, {
        height: 330,
        margin: { top: 22, right: 18, bottom: 50, left: 64 },
        xLabel: "剂量 (mg)",
        yLabel: "FEV1 变化 (mL)",
        xDomain: [0, 2.05],
        yDomain: [-10, 175],
        xTickValues: [0, 0.5, 1, 1.5, 2],
        yTickValues: [0, 50, 100, 150],
        xFormat: function (v) { return v.toFixed(1).replace(/\.0$/, ""); },
        yFormat: function (v) { return v.toFixed(0); }
      });
      L.setScales([0, 2.05], [-10, 175]).axes();

      Object.keys(models).forEach(function (k) {
        var Mk = models[k];
        var pts = [];
        for (var i = 0; i <= 160; i++) {
          var d = 2 * i / 160;
          pts.push([d, Mk.f(d)]);
        }
        L.line(pts, {
          color: k === key ? "var(--accent)" : "var(--line-strong)",
          width: k === key ? 2.6 : 1.2,
          opacity: k === key ? 1 : 0.5
        });
      });
      L.dots(doses.map(function (d) { return [d, M.f(d)]; }), { color: "var(--accent)", r: 4.2 });
      L.label(2, M.f(2), M.name, { anchor: "end", dx: -4, dy: -10, color: "var(--accent)" });

      var R = new T.Chart(hostR, {
        height: 330,
        margin: { top: 22, right: 18, bottom: 50, left: 76 },
        xLabel: "剂量 (mg)",
        yLabel: "最优对比权重 c",
        xDomain: [0.4, 5.6],
        yDomain: [-1, 1],
        xTickValues: [1, 2, 3, 4, 5],
        yTickValues: [-1, -0.5, 0, 0.5, 1],
        xFormat: function (v) { return doseLabels[Math.round(v) - 1]; },
        yFormat: function (v) { return v.toFixed(1); }
      });
      R.setScales([0.4, 5.6], [-1, 1]).axes();
      R.hline(0, { color: "var(--line)", dash: "3 3" });
      for (var j = 0; j < doses.length; j++) {
        var x = j + 1;
        R.line([[x, 0], [x, c[j]]], { color: "var(--series-1)", width: 1.6, opacity: 0.6 });
        R.dots([[x, c[j]]], { color: "var(--series-1)", r: 4.6 });
        R.dots([[x, M.book[j]]], { color: "var(--series-2)", r: 4.4 });
      }

      var maxDiff = Math.max.apply(null, c.map(function (v, i) { return Math.abs(v - M.book[i]); }));
      var msg = "<b>" + M.name + "</b>：五个剂量的模型预测为 $" +
        doses.map(function (d) { return M.f(d).toFixed(1); }).join(", ") + "$ mL。";
      msg += "中心化后除以范数，得到最优对比 $c=(" +
        c.map(function (v) { return v.toFixed(3); }).join(", ") + ")$。";
      msg += "与表 3.9 的最大绝对差为 $" + maxDiff.toFixed(3) + "$。";
      msg += "<br>形状决定权重：曲线在低剂量上升得越快，$c$ 在低剂量处越负、在高剂量处越正；整体放大 $E_{\\max}$ 会同时放大分子与范数，$c$ 不变，只有改变 $ED_{50}$ 这类形状参数才会改变权重。";
      msg += "<br><span class='muted'>右图按等样本量、独立误差计算；书中用实际 BIB 设计矩阵与协变量，故印刷值与实心点不完全重合。</span>";
      read.innerHTML = msg;
    }

    sel.addEventListener("change", draw);
    draw();
  }
  (window.__viz = window.__viz || []).push(init);
})();
</script>
```

<div class="box warn">
<div class="box-title">0.84 mg 与简化模型的算术</div>
<p>把印刷的简化模型 $168d/(0.36+d)$ 解 $=120$，得到 $d=0.90$ mg，不是 0.84 mg。差异可能来自：完整模型含患者、周期、基线等协变量，图中曲线是「典型患者」的预测；$168$ 与 $0.36$ 是舍入后的系数；MINED 可能按不同的基线或协变量分布计算。引用时不要把 0.84 mg 当成「$168d/(0.36+d)$ 的精确解」；它是完整 MCP-Mod 分析的输出，简化曲线只用于展示形状。这个差异也提醒我们：建模途径的目标剂量估计对模型参数与协变量分布敏感。</p>
</div>

<div class="box note">
<div class="box-title">R 复算：表 3.9、3.10 与临界值 2.019</div>
<p>用表 3.8 的五个模型在剂量 $0,0.25,0.5,1,2$ 上取值，按等样本量中心化并归一化，得到的最优对比与表 3.9 的最大绝对差为 0.012（例如 $E_{\max}1$ 为 −0.813,−0.101,0.136,0.326,0.452，书中为 −0.815,−0.099,0.141,0.329,0.445）。由此算出的相关矩阵与表 3.10 的最大绝对差为 0.006。以该相关矩阵、$\nu=211$ 计算 $t_{0.05}(5,211,\mathbf R)=2.0212$，书中为 2.019；Bonferroni 临界值 $t_{0.01}(211)=2.3442$，书中为 2.344。差异来自等样本量近似与表中系数的舍入。这个复算说明表 3.9–3.10 与 2.019 是自洽的；它没有使用原始试验数据，因此不能复算表 3.11 的 $t$ 值与表 3.12 的 AIC。</p>
</div>

### 3.5.4 四个案例的复盘

| 案例 | 方法 | 关键数字 | 结论 | 教训 |
|---|---|---|---|---|
| 沙利度胺 | Williams/修正 Williams 多重对比 | 校正 $p=0.0095$ / $0.0155$ | 显著递减趋势，提示凸形 | 对比系数要与形状匹配；和谐性给出形状信息 |
| HAMD | SD1PC / SD2PC | $t=(0.881,1.783,3.396,2.665)$；MINED=3 | D3 为 MINED | 两种程序在单调性下结论一致 |
| 水蚤 | SD1PC / SD2PC | MAXSD=3 / 4 | 单调性假定改变结论 | 非单调安全性下 SD2PC 可能高估 MAXSD |
| 哮喘 | MCP-Mod | 临界 2.019；MINED=0.84；CI [0.48,1.45] | 信号显著，选 $E_{\max}$ | 信号控制 ≠ 模型选择/估计控制 |

---

## 代码复现（教学补充）

`code/chapter-03.R` 用 `mvtnorm::pmvt()` 复算本讲的五组数字：表 3.1 的多元 $t$ p 值、HAMD 的 $t$/临界值/同时下限、水蚤的 $t$/临界值、表 3.6 的 18 行功效、MCP-Mod 的表 3.9/3.10 与临界值。2026-11-02 实跑，R 4.6.0，`mvtnorm` 1.4.1。输出（原样粘贴）：

```text
R 4.6.0 | mvtnorm 1.4.1 

== 1. Table 3.1: thalidomide, one-sided multivariate t ==
Williams adjusted p:       0.0431 0.0280 0.0093 
book:                      0.0438 0.0283 0.0095 
max |diff|:                0.0007 
Modified Williams p:       0.0664 0.0439 0.0154 0.3722 0.3747 0.4407 
book:                      0.0679 0.0446 0.0155 0.3778 0.3805 0.4469 
max |diff|:                0.0062 

== 2. HAMD: t, critical values, simultaneous limits ==
t:                         0.881 1.783 3.396 2.665 
critical (k=1..4):         1.9655 2.2075 2.3382 2.4266 
book:                      1.9655 2.2074 2.3380 2.4273
marginal lower limits L:   1.031 1.172 1.420 1.309 
book:                      1.031 1.172 1.420 1.309

== 3. Daphnid: t and one-sided critical values ==
t:                         18.066 12.685 6.846 1.778 -5.477 
critical (k=1..5):         1.651 1.951 2.114 2.224 2.307 
book:                      1.652 1.952 2.114 2.224 2.307

== 4. Table 3.6: 18 rows, recomputed power ==
 k 1-beta lambda   n0    n    N    power
 3   0.70  0.80   58   47  199   0.7039
 3   0.70  0.90   66   49  213   0.7027
 3   0.80  0.80   72   56  240   0.8037
 3   0.80  0.90   84   58  258   0.8037
 3   0.90  0.80   93   70  303   0.9018
 3   0.90  0.90  107   73  326   0.9016
 4   0.70  0.80   69   50  269   0.7034
 4   0.70  0.90   79   52  287   0.7048
 4   0.80  0.80   84   59  320   0.8041
 4   0.80  0.90   97   61  341   0.8036
 4   0.90  0.80  109   72  397   0.9019
 4   0.90  0.90  125   75  425   0.9025
 5   0.70  0.80   76   53  341   0.7043
 5   0.70  0.90   91   54  361   0.7046
 5   0.80  0.80   95   61  400   0.8033
 5   0.80  0.90  110   63  425   0.8041
 5   0.90  0.80  121   74  491   0.9019
 5   0.90  0.90  110   63  425   0.8041
17 rows within 0.005 of target; last row 0.8041 vs target 0.90.

== 5. MCP-Mod: optimal contrasts and critical value ==
computed contrasts:
      emax1  emax2 linear logistic quadratic
[1,] -0.813 -0.886 -0.474   -0.523    -0.723
[2,] -0.101  0.115 -0.316   -0.402    -0.241
[3,]  0.136  0.210 -0.158   -0.118     0.138
[4,]  0.326  0.266  0.158    0.464     0.586
[5,]  0.452  0.295  0.791    0.579     0.240
max |diff| vs Table 3.9:   0.012 
max |diff| vs Table 3.10:  0.006 
one-sided critical value:  2.0212 
book:                       2.019
Bonferroni t(0.99, 211):   2.3442 
book:                       2.344
```

几点说明：

- 表 3.1 的 p 值用单侧多元 $t$；用双侧会得到约两倍的值，和书中的 0.0438 等对不上。这是读表时最容易搞错的方向。
- `pmvt()` 的 Genz 算法在 6 维时最后一位可能有 $10^{-4}$ 量级的波动；表中数值是这一次运行的输出。关键结论（哪些假设被拒绝、差值的量级）不受影响。
- 表 3.6 的 18 行中，17 行复算功效在目标值的 $\pm0.005$ 内；最后一行目标 0.90，复算 0.8041，与上一行完全相同，确认是原书笔误。
- MCP-Mod 的对比按等样本量、独立误差计算；书中用实际 BIB 设计矩阵与协变量，故表 3.9 的最大差为 0.012、表 3.10 为 0.006、临界值为 2.021 对 2.019。这些差异不影响「五个对比高度相关、多元 $t$ 比 Bonferroni 宽松」的结论。

---

## 案例：从信号到剂量的一条完整链

把 HAMD 与哮喘放在一起看，可以区分两类「目标剂量」：

- HAMD 的 MINED 是<strong>研究过的剂量</strong>中的一个（D3=40 mg/天）。SD1PC/SD2PC 只在 $\{D1,\ldots,D4\}$ 上做推断，不外推到 30 或 50 mg。
- 哮喘的 MINED 是<strong>连续剂量</strong>上的 0.84 mg，落在 0.5 与 1 mg 之间。它来自 $E_{\max}$ 模型的内插，因此依赖模型；bootstrap 区间 [0.48,1.45] 反映了这种不确定性。

两类估计的 FWER 含义也不同：HAMD 的 FWER 控制的是「把某个无效剂量宣称有效」；哮喘的第一阶段控制的是「在没有信号时宣称有信号」，而 0.84 mg 的区间是估计不确定性，不是 FWER。把两者混为一谈，是读这一章最常见的概念错误。

---

## 练习

<div class="exercise">
<div class="ex-num">练习 3.1　线性对比的 $t$ 与非中心性</div>
<p>设 $m=3$，四组样本量均为 20，均值 $(0,0.5,1.0,1.5)$，$\sigma=1$。取线性对比 $c=(-3,-1,1,3)$。(a) 计算 $t$；(b) 计算非中心性参数 $\tau$；(c) 若 $\alpha=0.05$，临界值约为 1.665，判断是否拒绝 $H$。</p>
<details><summary>展开答案</summary>
<div><p>(a) $\sum c_i\bar y_i=0-0.5+1.0+4.5=5.0$；$\sum c_i^2/n_i=(9+1+1+9)/20=1$；$s=1$，故 $t=5.0$。(b) $\tau=5.0$（因为分母为 1）。(c) $5.0>1.665$，拒绝 $H$。注意这里的 $t$ 很大，是因为对比与线性形状完全匹配；若换成 $(1,1,1,-3)$，$t$ 会小得多。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 3.2　从 (3.5a) 推出等相关结构</div>
<p>在平衡情形 $n_0=n_1=\cdots=n_m=n$ 下，对 $t_i=(\bar y_i-\lambda\bar y_0)/(s\sqrt{\lambda^2/n+1/n})$，证明 $\operatorname{corr}(t_i,t_j)=\lambda^2/(\lambda^2+r)$，$i\ne j$，其中 $r=n_0/n$。</p>
<details><summary>展开答案</summary>
<div><p>分子 $\bar y_i-\lambda\bar y_0$ 的方差为 $\sigma^2/n+\lambda^2\sigma^2/n_0$；$i\ne j$ 时，两个分子的协方差只来自共同的 $-\lambda\bar y_0$，为 $\lambda^2\sigma^2/n_0$。相除得 $(\lambda^2/n_0)/(\lambda^2/n_0+1/n)=\lambda^2/(\lambda^2+n_0/n)=\lambda^2/(\lambda^2+r)$。这就是 (3.16) 的乘积结构在平衡情形下的特例。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 3.3　闭合集的嵌套性</div>
<p>设 $m=3$，$H_i:\mu_i\le\lambda\mu_0$。写出 $H_1',H_2',H_3'$，说明 $H_3'\subseteq H_2'\subseteq H_1'$，并解释为什么闭合集只有三个元素而不是 $2^3-1=7$ 个。</p>
<details><summary>展开答案</summary>
<div><p>$H_1'=H_1$，$H_2'=H_1\cap H_2$，$H_3'=H_1\cap H_2\cap H_3$。交集越多，条件越强，所以 $H_3'\subseteq H_2'\subseteq H_1'$。一般闭合集包含所有非空交集，共 $2^3-1=7$ 个；但这里 $H_1\cap H_3=H_3$、$H_2\cap H_3=H_3$、$H_1\cap H_2\cap H_3=H_3$，不同的交集只有 $H_1,H_1\cap H_2,H_1\cap H_2\cap H_3$ 三个。嵌套结构使逐步下降快捷成为可能。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 3.4　用 SD2PC 找 MINED</div>
<p>五组样本量均为 50，均值 $(5,6.5,8,10,9)$，合并 SD=5，$\lambda=1.2$，单侧 $\alpha=0.025$，$t_{0.025}(245)\approx1.97$。计算四个 $t$，按 SD2PC 判断 MINED。</p>
<details><summary>展开答案</summary>
<div><p>$t_i=(\bar y_i-1.2\times5)/(5\sqrt{1.2^2/50+1/50})$。分母 $=5\sqrt{0.0288+0.02}=5\times0.2209=1.1045$。$t_1=0.5/1.1045=0.453$，$t_2=2/1.1045=1.811$，$t_3=4/1.1045=3.622$，$t_4=3/1.1045=2.716$。从 $H_4$ 起：$2.716>1.97$ 拒绝；$H_3$：$3.622>1.97$ 拒绝；$H_2$：$1.811<1.97$ 保留，停止。$\widehat{\mathrm{MINED}}=3$。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 3.5　SD1PC 与 SD2PC 为什么在水蚤数据上不同</div>
<p>水蚤例子中 $t=(18.082,12.692,6.838,1.774,-5.505)$。分别写出 SD1PC 与 SD2PC 对 $H_4$ 的检验统计量与临界值，解释为什么一个保留、一个拒绝。</p>
<details><summary>展开答案</summary>
<div><p>SD1PC 对 $H_4$ 用 $t_{4,\max}=\max(t_4,t_5)=1.774$，临界值 $t_{0.05}(2,254,0.245)=1.952$，故保留。SD2PC 用 $t_4=1.774$，临界值 $t_{0.05}(254)=1.652$，故拒绝。差别来自两点：SD1PC 的 UI 统计量取剩余高剂量的最大值（这里 $t_5$ 为负，不影响），且临界值随 $k=2$ 调整为 1.952；SD2PC 假定单调性，直接用单元临界值 1.652。单调性假定降低了门槛，所以 SD2PC 更激进。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 3.6　同时置信下限</div>
<p>HAMD 例子给出 $L=(1.031,1.172,1.420,1.309)$，$\lambda=1.2$。按 Hsu–Berger 序贯程序写出 $\widetilde L_4,\widetilde L_3,\widetilde L_2,\widetilde L_1$，并说明哪些剂量可以宣称有效。</p>
<details><summary>展开答案</summary>
<div><p>$L_4=1.309>1.2$，令 $\widetilde L_4=1.2$；$L_3=1.420>1.2$，令 $\widetilde L_3=1.2$；$L_2=1.172\le1.2$，令 $\widetilde L_2=1.172$，$L_1$ 无定义。可以宣称 D3、D4 的效应至少为 $\lambda=1.2$；D2 的下限低于 1.2，不能宣称有效；D1 没有下限。这与 SD2PC 的 MINED=3 一致。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 3.7　MAXSD 的方向</div>
<p>设三个剂量，$t=(3.0,2.5,1.0)$，SD2PC 临界值 1.96。按 MAXSD 程序判断最大安全剂量。若 $t_1=1.5$ 而其余不变，结论如何？</p>
<details><summary>展开答案</summary>
<div><p>从 $H_1$ 起：$3.0>1.96$ 拒绝（剂量 1 安全）；$2.5>1.96$ 拒绝（剂量 2 安全）；$1.0<1.96$ 保留（剂量 3 不安全），故 $\widehat{\mathrm{MAXSD}}=2$。若 $t_1=1.5<1.96$，$H_1$ 不能拒绝，程序自动保留所有假设，判定所有剂量都不安全，MAXSD 无定义。注意方向：MAXSD 从低剂量往高剂量走，与 MINED 相反。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 3.8　$\nu\to\infty$ 的功效公式</div>
<p>说明当 $\nu\to\infty$（或 $\sigma$ 已知）时，(3.19) 如何简化。提示：$h_\nu(u)$ 集中在哪里？</p>
<details><summary>展开答案</summary>
<div><p>$\nu\to\infty$ 时 $U=\sqrt{\chi_\nu^2/\nu}\to1$，$h_\nu$ 集中在 $u=1$，积分趋于 $u=1$ 处的内层值：$\int_{-\infty}^{\infty}\Phi^k[(\tau z+c(1))/\sqrt{1-\tau^2}]\phi(z)dz$，其中 $c(1)=-z_\alpha+\delta(\mu_0/\sigma)/\sqrt{1/n+\lambda^2/n_0}$。这就是正态（$z$）版本的功效公式。它说明 $t$ 版本比 $z$ 版本多了一层对残差标准差抽样波动的积分，因此小样本功效更低。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 3.9　线性模型的最优对比</div>
<p>设标准化均值 $\mu^0(d)=d$，剂量 $0,0.25,0.5,1,2$，等样本量。按 (3.22) 的简化式计算最优对比，并与表 3.9 的线性列比较。</p>
<details><summary>展开答案</summary>
<div><p>$\bar\mu^0=(0+0.25+0.5+1+2)/5=0.75$。$c\propto(-0.75,-0.5,-0.25,0.25,1.25)$。范数 $\sqrt{0.5625+0.25+0.0625+0.0625+1.5625}=\sqrt{2.5}=1.581$。归一化得 $(-0.474,-0.316,-0.158,0.158,0.790)$。表 3.9 的线性列为 $(-0.477,-0.316,-0.159,0.162,0.789)$，差不超过 0.004，差异来自书中协变量设计与舍入。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 3.10　边界与过度声称</div>
<p>某团队完成 MCP-Mod 五步，AIC 选 $E_{\max}$，估计 MINED=0.84 mg，bootstrap 90% CI 为 [0.48,1.45]。他们说：「0.84 mg 已被证明有效，可以直接进入 III 期。」指出至少三处过度声称。</p>
<details><summary>展开答案</summary>
<div><p>（1）MCP-Mod 的第一阶段只控制「信号」的 FWER，不控制模型选择与 MINED 估计的偏误；0.84 mg 是估计值，不是已证明的结论。（2）bootstrap 区间 [0.48,1.45] 很宽，0.48 mg 也在区间内，说明 MINED 的位置不确定；不能只报点估计。（3）这是 II 期剂量探索，III 期需要在确证性设计中验证所选剂量；剂量选择的最终成功要等 III 期结束。（4）「有效」的定义依赖 120 mL 的临床相关阈值与目标人群；换人群或终点，MINED 会变。至少答出三点即可。</p></div>
</details>
</div>

---

## 英汉术语

| 中文 | English | 说明 |
|---|---|---|
| 剂量-反应 | dose-response | 反应随剂量变化的函数关系 |
| 最小有效剂量 | minimum effective dose (MINED) | 效应超过对照阈值的最低剂量 |
| 最大有效剂量 | maximum effective dose (MAXED) | 高剂量端仍有效的最高剂量 |
| 最大安全剂量 | maximum safe dose (MAXSD) | 毒性低于对照阈值的最高剂量 |
| 治疗窗 | therapeutic window | MINED 与 MAXSD 之间的区间 |
| 对比 | contrast | 系数和为零的线性组合 |
| 对比系数 | contrast coefficients | 编码剂量-反应形状的权重 |
| 多重对比检验 | multiple contrast test | 同时检验多个对比，用 $t_{\max}$ 与多元 $t$ 临界值 |
| 等坐标临界点 | equicoordinate critical point | 多元 $t$ 分布的上侧 $\alpha$ 分位点 |
| 非中心性参数 | noncentrality parameter | 决定功效的标准化效应 |
| Williams 检验 | Williams test | 合并高剂量与对照比较的趋势检验 |
| 修正 Williams 检验 | modified Williams test | 增加检测凸形/线性的对比 |
| 闭合原则 | closure principle | 先检验交集，再拒绝元素假设 |
| 逐步下降 | step-down | 从最保守的假设开始，拒绝后放宽 |
| SD1PC | step-down pairwise contrast (weak MINED) | 用累积最大值，不要求单调性 |
| SD2PC | step-down pairwise contrast (strong MINED) | 用单元临界值，要求单调性 |
| 最不利配置 | least favorable configuration | 使 FWER 达到最大的参数配置 |
| 乘积相关 | product correlation | $\rho_{ij}=\tau_i\tau_j$ |
| 同时置信下限 | simultaneous lower confidence limit | 控制联合覆盖率的置信下限 |
| 阶梯函数 | step function | 剂量-反应被当作分段常数 |
| MCP-Mod | multiple comparison and modeling | 多重检验守门 + 建模估计 |
| 候选模型 | candidate model | 预先指定的剂量-反应形状 |
| 最优对比 | optimal contrast | 使非中心性参数最大的对比 |
| 模型平均 | model averaging | 对多个模型加权，而不是选一个 |
| AIC/BIC | Akaike/Bayesian information criterion | 模型选择准则 |
| 自助法 | bootstrap | 重抽样估计不确定性 |
| 平衡不完全区组 | balanced incomplete block (BIB) | 每位患者只接受部分处理的交叉设计 |
| 协方差分析 | ANCOVA | 含协变量的方差分析 |

## 易错点

- **把剂量当定量因子做对比检验**：对比检验把剂量当定性因子，推断只限于已研究剂量；不要用它外推未研究剂量。
- **忽略单调性假定**：趋势检验的临界值按单调备择校准；高剂量回落时可能失效。先看背景，再看数据。
- **用 SD2PC 处理非单调安全性**：SD2PC 假定单调，可能高估 MAXSD；非单调时用 SD1PC 或允许伞形的程序。
- **混淆 MINED 的弱定义与强定义**：弱定义只要求一个剂量有效，强定义要求从该剂量起全部有效；单调性下才等价。
- **把 $\lambda$ 漏在 $t$ 的分母里**：$t_i$ 的方差是 $\lambda^2/n_0+1/n_i$，不是 $1/n_0+1/n_i$。
- **把 MAXSD 的方向搞反**：MAXSD 从低剂量往高剂量走，错误方向是「估计高了」；MINED 从高往低走，错误方向是「估计低了」。
- **把 $t_{i,\max}$ 的累积方向搞反**：MINED 取 $j\le i$，MAXSD 取 $j\ge i$；临界值维数 $k$ 也随之变化。
- **把校正 p 值当原始 p 值**：表 3.1 的 Bonferroni 列是原始 p 值乘 3 或 6；多元 $t$ 列才是校正 p 值。
- **把显著趋势当成形状证明**：单一趋势检验只给总体 p 值；形状信息来自和谐的多重对比检验或建模。
- **把 MCP-Mod 的信号控制当成模型选择控制**：第一阶段控制 FWER，不控制 AIC 选错模型的概率。
- **用 AIC 选完模型就忽略不确定性**：MINED 的区间要用 bootstrap 或模型平均评估。
- **bootstrap 重抽样单位错误**：BIB 交叉设计要在同一治疗顺序组内抽患者，保持设计结构。
- **把 0.84 mg 当成 $168d/(0.36+d)=120$ 的精确解**：简化模型给出 0.90；0.84 来自完整模型与协变量。
- **把表 3.6 最后一行当有效**：该行与上一行重复，复算功效约 0.804，不是 0.90。
- **把同时置信下限当边际下限**：边际 $L_i$ 不控制联合覆盖率；同时下限要经过 Hsu–Berger 序贯程序。

## 原书问题记录

| 位置 | 问题 | 性质 | 本讲处理 |
|---|---|---|---|
| 印刷页 113 | 第 1 步写 $\widetilde L_k=L_m$，$k$ 未定义；第 $m+1$ 步写 $\min_{1\le j\le m}L_i$，最小值下标与被取值不一致 | 记号排版 | 按 $\widetilde L_m$ 与 $\min_j L_j$ 叙述 |
| 印刷页 119 | 表 3.6 最后一行（$k=5$，$1-\beta=0.90$，$\lambda=0.90$）与上一行（$1-\beta=0.80$）完全相同 | 数值/排版错误 | 复算功效约 0.804，不是 0.90；引用时以复算为准 |
| 印刷页 124 | 步骤 3 说 $t_{\max}$「如 3.4 节所讨论」 | 交叉引用错误 | 应为 3.2.2 节（多重对比检验） |
| 印刷页 108 | 图 3.3 标题说「平衡情形」，但正文与表 3.1 用不等样本量 $n_i=20,19,18,17$ | 图文口径不一致 | 图 3.3 只作形状示意；精确系数用 $\mathbf C_W,\mathbf C_{MW}$ 矩阵 |
| 印刷页 130 | 简化模型 $168d/(0.36+d)$ 解 120 得 0.90 mg，书中 MINED 为 0.84 mg | 数值一致性待核 | 0.84 可能来自完整模型/协变量/舍入；正文注明差异 |
| 印刷页 115 | 置信下限公式用 $S^2$，前文用 $s^2$ | 记号不统一 | 本讲统一用 $s^2$ |

这些记录不否定原书。多数是排版、记号或舍入问题；表 3.6 最后一行的数值错误会影响样本量表的引用。0.84 与 0.90 的差异需要完整模型才能定论，本讲只指出简化模型的算术结果，不断言原书错误。

## 复习清单

- [ ] 我能说出剂量探索的两个目标，以及 ICH E4 对 MINED/MAXED 的表述。
- [ ] 我能区分建模、多重检验、混合三条路线，并各举一个适用场景。
- [ ] 我能写出模型 (3.1)、$H$ (3.2)、$K$ (3.3)，并解释单调性假定的作用。
- [ ] 我能说明 Bauer (1997) 的警告：为什么非单调会让趋势检验失效。
- [ ] 我能计算单个对比的 $t$ 与 $\tau$，并解释对比系数如何编码形状。
- [ ] 我能写出多重对比检验的 $t_{\max}$、相关矩阵 (3.5a) 与临界值。
- [ ] 我能把对比检验推广到 GLM，写出 $\mathbf R=\mathbf D\mathbf C'(\mathbf X'\mathbf X)^-\mathbf C\mathbf D$。
- [ ] 我能解释沙利度胺 $\mathbf C_W$ 与 $\mathbf C_{MW}$ 每一行的含义。
- [ ] 我能说明为什么合并高剂量的对比更显著，以及这与凸形的关系。
- [ ] 我能写出 MINED 的弱/强定义与 FWER 控制目标 (3.11)–(3.12)。
- [ ] 我能从闭合原则推出 SD1PC 的嵌套结构与累积最大值。
- [ ] 我能写出 $t_i$ (3.15)、乘积相关 (3.16) 与平衡情形 $\rho=\lambda^2/(\lambda^2+r)$。
- [ ] 我能说明 SD2PC 在单调性下为什么更强，以及何时会过早停止。
- [ ] 我能计算 $L_i$ 并执行 Hsu–Berger 序贯程序。
- [ ] 我能解释同时置信下限与 SD2PC 的等价性。
- [ ] 我能把 MINED 程序改造成 MAXSD 程序，说明方向与 $k=m-i+1$。
- [ ] 我能解释水蚤例子中 SD1PC=3、SD2PC=4 的原因。
- [ ] 我能写出功效要求 (3.18) 与公式 (3.19) 的积分结构。
- [ ] 我能说明阶梯函数与线性反应假设下的样本量差异。
- [ ] 我能复述 MCP-Mod 五步，并写出最优对比 (3.22)。
- [ ] 我能解释 $c_{\mathrm{opt}}$ 在单向设计下为什么正比于 $n_i(\mu_i^0-\bar\mu^0)$。
- [ ] 我能用表 3.8–3.12 复述哮喘试验的五步与关键数字。
- [ ] 我能说明 MCP-Mod 控制了什么、没有控制什么。
- [ ] 我能指出 0.84 mg、bootstrap 区间与 III 期验证之间的关系。

> **下一讲**：[第 4 章　临床试验中的多终点分析](04-multiple-endpoints.html) —— 从「多个剂量」转向「多个终点」：至少一个、全局、全部、优效-非劣效四类推断目标，以及基于单变量 p 值、正态理论与重抽样的程序。

---
