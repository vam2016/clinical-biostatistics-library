# 第 17 章　生存数据

> 「生存试验的信息不在人数里，而在死亡数里。每一次分析能看到多少信息，取决于当时已经发生了多少事件、两组还剩多少人处于风险中。把这件事想清楚，成组序贯的边界就只是最后一层壳。」
>
> 本章对应原书第 17 章，印刷页 322–339（PDF 物理页 347–364）。引文为教学转述，不是原文直译。

## 学习目标

读完这一讲，你应该能够：

1. 说明生存终点为什么不能简单二分化，以及删失如何改变「比例」的含义。
2. 写出带并列观测的对数秩统计量 (17.1) 与信息量 (17.2)，并解释每一项的来源。
3. 证明在无并列、两组风险人数相等的单个失效时点，信息贡献至多 $1/4$，从而理解 $\mathcal I_k\approx d_k/4$。
4. 由对数秩统计量序列的典范联合分布，写出 $\theta=\log\lambda$ 的估计 $Z_k/\sqrt{\mathcal I_k}$。
5. 写出分层对数秩统计量 (17.3)–(17.4)，说明分层解决什么问题、又在什么条件下仍保持典范分布。
6. 写出 Cox 偏似然 (17.6)、得分方程 (17.7) 与治疗效应的 $Z_k$ (17.10)，并解释 $v_k$ 的含义。
7. 为对数风险比构造重复置信区间：(17.11)（等价的信息形式 (17.14)）、(17.15) 与简化的 (17.16)，并说明 (17.16) 的适用边界。
8. 复算口咽癌试验的表 17.1，解释为什么实际功效是 $0.789$、约束性无效边界下 I 类错误是 $0.0237$。
9. 解释「导出检验」与 $77.5\%$ RCI 序列的关系，以及为什么最终 RCI 宽度略大于 $0.5$ 仍被使用。
10. 用 Cox 模型纳入协变量，比较表 17.1 与表 17.4 的 $Z$ 路径，说明协变量调整改变了什么。
11. 用 Kaplan–Meier 估计、Greenwood 方差与受约束方差构造生存概率的检验与 RCI。
12. 把分位数检验化为生存概率检验，并写出分位数 RCI (17.24)。
13. 说明治疗延迟、治疗切换与延迟效应为什么破坏比例风险，以及加权对数秩、MaxCombo 与 RPSFT 各自解决哪一部分问题。
14. 为一个事件驱动的生存试验选择信息量、分析时点与边界，并识别「欠量」与「延迟效应」两种设计风险。

## 先修检查

- **生存分析基础**：生存函数 $S(t)$、风险率 $h(t)$、删失、Kaplan–Meier 估计、对数秩检验、Cox 比例风险模型。若不熟，先回看任何一本生存分析教材的前三章；本讲会重述公式，但不会从头讲删失机制。
- **典范联合分布**：第 3 讲的 (3.1)、第 8 讲的误差消耗、第 10 讲的 RCI。本章的所有边界与区间都建立在这三件事上。
- **多元正态与协方差**：知道 $\operatorname{Cov}(Z_j,Z_k)=\sqrt{\mathcal I_j/\mathcal I_k}$，知道信息矩阵之逆是协方差矩阵。
- **数值积分/多元正态**：复算表 17.1 需要计算矩形区域上的多元正态概率；不会手算没关系，R 的 `mvtnorm` 会做，但要知道它在算什么。

---

## 17.1 引言：生存终点与信息时钟

许多临床试验的主要终点不是「第 12 周是否有效」这样的二元变量，而是**从入组到某个事件发生的时间**：死亡、复发、疾病进展、首次阳性检测。生存时间比二元结局多两层信息：既告诉你事件有没有发生，也告诉你它何时发生；删失观测还告诉你「至少活到了某个时刻」。

设治疗组 A 与 B 的风险率分别为 $h_A(t)$ 与 $h_B(t)$。比例风险模型假设

$$
h_B(t)=\lambda h_A(t),\qquad t>0,
$$

其中 $\lambda$ 是风险比。检验无治疗差异就是检验

$$
H_0:\lambda=1
\quad\Longleftrightarrow\quad
\theta=\log\lambda=0.
$$

对数秩检验对比例风险备择特别有效。它的直觉是：在每一个失效时点，比较「标准治疗组实际死亡数」与「若两组相同、按风险人数比例分配时应有的死亡数」。把这些差值按方差加权累加，就得到 $Z$。

**为什么必须用误差消耗。** 第 4.5 节按显著性水平构造的成组序贯对数秩检验，要求相邻分析之间的信息增量相等。生存试验做不到：信息量由死亡数驱动，而死亡何时出现取决于入组速度、基线风险、删失与随访时长。期中分析通常按日历时间安排，信息分数因此不等距、不可预知。第 8 章的误差消耗进路只要求知道当前信息分数，不要求等距，所以它是生存试验的默认工具。

**四个直接后果**：

1. **事件驱动，而不是日历驱动。** 分析时点应由累计死亡数（或信息量）触发；日历只是近似。
2. **信息量约等于死亡数的四分之一。** 在两组风险人数大致相等、无并列、比例风险下，每个失效时点贡献约 $1/4$ 的信息。设计时用 $d\approx4\mathcal I$ 估算所需死亡数。
3. **欠量（under-running）。** 入组结束后，失访减少、生存延长，死亡数可能达不到目标信息量。处理办法是在预先计划的最终分析处消耗掉全部剩余错误概率，无论信息量是否达到 $\mathcal I_{\max}$。
4. **延迟效应。** 免疫治疗等场景中，生存曲线可能在前几个月重合，之后才分离。比例风险不成立，对数秩不再最优；需要加权对数秩、MaxCombo 或改终点。

本章的结构就是这四件事的展开：先讲对数秩与分层对数秩（17.2–17.3），再讲 Cox 模型与风险比 RCI（17.4–17.5），用一个完整案例把设计、监查、终止与报告串起来（17.6），最后讲生存概率、分位数（17.7）与延迟效应（17.8）。

---

## 17.2 对数秩检验

### 17.2.1 记号与并列观测

设第 $k$ 次分析时，两组共观察到 $d_k$ 个未删失失效。其中有 $d_k'$ 个互不相同的失效时刻

$$
\tau_{1,k}<\tau_{2,k}<\cdots<\tau_{d_k',k}.
$$

若没有并列，$d_k'=d_k$；若有并列，$d_k'<d_k$。

对第 $i$ 个失效时刻 $\tau_{i,k}$，记：

- $r_{iA,k},r_{iB,k}$：该时刻之前一刻，A、B 两组处于风险中的人数；
- $\delta_{iA,k},\delta_{iB,k}$：该时刻 A、B 两组的失效人数；
- $\delta_{i,k}=\delta_{iA,k}+\delta_{iB,k}$：该时刻的总失效人数。

若没有并列，$\delta_{i,k}=1$，且失效只发生在其中一组。

在 $H_0:S_A(t)=S_B(t)$ 下，给定 $r_{iA,k},r_{iB,k},\delta_{i,k}$，B 组在该时刻的失效数 $\delta_{iB,k}$ 服从超几何分布。其期望与方差为

$$
e_{i,k}=\frac{r_{iB,k}\delta_{i,k}}{r_{iA,k}+r_{iB,k}},
$$

$$
v_{i,k}
=\frac{r_{iA,k}r_{iB,k}\delta_{i,k}(r_{iA,k}+r_{iB,k}-\delta_{i,k})}
{(r_{iA,k}+r_{iB,k}-1)(r_{iA,k}+r_{iB,k})^2}.
$$

**读法**：$e_{i,k}$ 是「若两组相同，按风险人数比例，B 组应死多少」；$v_{i,k}$ 是这个应死亡数的超几何方差。分母的 $(N-1)$ 修正是「无放回抽样」的痕迹；当 $N$ 很大、$\delta$ 很小时，$v\approx r_A r_B \delta/N^2$。

第 $k$ 次分析的标准化对数秩统计量为

$$
Z_k
=\frac{\sum_{i=1}^{d_k'}\left(\delta_{iB,k}-e_{i,k}\right)}
{\left(\sum_{i=1}^{d_k'}v_{i,k}\right)^{1/2}},
\tag{17.1}
$$

对数风险比的信息量为

$$
\mathcal I_k=\sum_{i=1}^{d_k'}v_{i,k}.
\tag{17.2}
$$

**符号约定**：本章按原书 17.6 节，A 为试验治疗，B 为标准治疗。若试验治疗更好，B 组死亡多于预期，$\delta_{iB,k}-e_{i,k}>0$，所以 $Z_k$ 为正。若交换 A、B，$Z_k$ 变号，但 $Z_k^2$ 与 $\mathcal I_k$ 不变。

无并列时，$v_{i,k}=r_{iA,k}r_{iB,k}/(r_{iA,k}+r_{iB,k})^2$，且

$$
\frac{r_A r_B}{(r_A+r_B)^2}
=\pi(1-\pi)\le\frac14,
$$

其中 $\pi=r_B/(r_A+r_B)$ 是 B 组的风险人数比例。等号在 $\pi=1/2$ 时成立。因此每个失效时点至多贡献 $1/4$ 的信息；若两组人数均衡，$\mathcal I_k\approx d_k/4$。这条近似是生存试验样本量估算的骨架，也是下面所有设计的起点。

### 17.2.2 一个失效时点的手算

设某时刻前，A、B 两组各有 $40$ 人处于风险，该时刻共死亡 $1$ 人，且死在 B 组。则

$$
e=\frac{40\times1}{80}=0.5,\qquad
v=\frac{40\times40\times1\times(80-1)}{(80-1)\times80^2}
=\frac{1600}{6400}=0.25.
$$

贡献为 $1-0.5=0.5$，若这是唯一失效时点，$Z=0.5/\sqrt{0.25}=1$。

若该时刻共死亡 $4$ 人，其中 B 组 $3$ 人，则

$$
e=\frac{40\times4}{80}=2,\qquad
v=\frac{40\times40\times4\times(80-4)}{79\times80^2}
=\frac{486400}{505600}\approx0.9620.
$$

贡献为 $3-2=1$，$Z\approx1.019$。注意 $v$ 不再等于 $4\times0.25=1$：并列使方差略小，因为「一次抽走 4 个」比「分 4 次各抽 1 个」更确定。忽略这个修正会高估信息量。

### 17.2.3 典范联合分布与 $\theta$ 的估计

在比例风险 $h_B(t)=\lambda h_A(t)$、$\theta=\log\lambda$ 下，对数秩统计量序列近似服从典范联合分布：

$$
Z_k\sim N(\theta\sqrt{\mathcal I_k},1),\qquad
\operatorname{Cov}(Z_j,Z_k)=\sqrt{\mathcal I_j/\mathcal I_k}\quad(j\le k),
$$

给定 $\mathcal I_1,\ldots,\mathcal I_K$。这不是「每个 $Z_k$ 各自正态」那么简单；关键是相关结构只由信息比决定，且得分过程有独立增量。

由 $E[Z_k]=\theta\sqrt{\mathcal I_k}$，立得

$$
\hat\theta_k=\frac{Z_k}{\sqrt{\mathcal I_k}}
=\frac{\sum_i(\delta_{iB,k}-e_{i,k})}{\mathcal I_k}.
$$

这就是对数风险比的一个矩估计（在比例风险模型下也是近似 MLE）。它不需要解 Cox 得分方程，计算上很方便；代价是当 $\theta$ 远离 0 或删失模式两组不同时，精度不如 Cox 偏似然估计。

**设计含义**：若目标是 $\mathcal I_{\max}$，在两组均衡、无并列时，需要约 $4\mathcal I_{\max}$ 个死亡。例如 $\mathcal I_{\max}=35.58$ 对应约 $142$ 个死亡。实际所需死亡数通常略高，因为：

- 两组风险人数不均衡，$\pi(1-\pi)<1/4$；
- 并列使 $v$ 略小；
- 分层后各层人数不均衡会进一步降低信息；
- 删失模式不同、非比例风险会使「信息 = 死亡数/4」的近似偏离。

**教学补充（为什么 $\mathcal I_k$ 不是 $\operatorname{Var}(\hat\theta_k)$ 的倒数）**：在典范分布下，$\operatorname{Var}(Z_k)=1$，所以 $\operatorname{Var}(Z_k/\sqrt{\mathcal I_k})=1/\mathcal I_k$。这正是 $\hat\theta_k$ 的渐近方差。若用观察信息 $\hat{\mathcal I}_k$ 替代，得到的 Wald 区间与 Cox 的方差估计在大型试验中很接近，但小样本下会有差异。第 17.5 节会给出三种 RCI，差别就在「用哪个方差、在哪一点取方差」。

### 交互演示：图 17.1　一个失效时点的超几何贡献

```html
<div class="viz" data-viz>
  <div class="viz-head">
    <p class="viz-title">图 17.1　单个失效时点的期望、方差与贡献</p>
    <p class="viz-sub">给定两组风险人数与并列失效数，观察 B 组失效数的超几何分布；红柱为实际观测，虚线为期望。数据为公式计算，非原书数据。</p>
  </div>
  <div class="viz-body">
    <div class="viz-controls">
      <div class="ctl">
        <label for="f171-ra">A 组风险人数 <output id="f171-ra-out">40</output></label>
        <input type="range" id="f171-ra" min="5" max="100" step="1" value="40">
      </div>
      <div class="ctl">
        <label for="f171-rb">B 组风险人数 <output id="f171-rb-out">40</output></label>
        <input type="range" id="f171-rb" min="5" max="100" step="1" value="40">
      </div>
      <div class="ctl">
        <label for="f171-d">该时刻总失效 <span class="math">δ</span> <output id="f171-d-out">1</output></label>
        <input type="range" id="f171-d" min="1" max="20" step="1" value="1">
      </div>
      <div class="ctl">
        <label for="f171-db">其中 B 组失效 <span class="math">δ<sub>B</sub></span> <output id="f171-db-out">1</output></label>
        <input type="range" id="f171-db" min="0" max="20" step="1" value="1">
      </div>
    </div>
    <div id="f171"></div>
    <div class="viz-readout" id="f171-readout"></div>
    <div class="viz-legend">
      <span class="item"><span class="swatch" style="background:var(--series-1)"></span>实际观测</span>
      <span class="item"><span class="swatch" style="background:var(--series-2)"></span>超几何概率</span>
    </div>
  </div>
</div>
<script>
(function () {
  function init() {
    var host = document.getElementById("f171");
    var ra = document.getElementById("f171-ra");
    var rb = document.getElementById("f171-rb");
    var dd = document.getElementById("f171-d");
    var db = document.getElementById("f171-db");
    var raOut = document.getElementById("f171-ra-out");
    var rbOut = document.getElementById("f171-rb-out");
    var dOut = document.getElementById("f171-d-out");
    var dbOut = document.getElementById("f171-db-out");
    var ro = document.getElementById("f171-readout");
    if (!host || !window.Sequential || !ra) return;
    var S = window.Sequential;

    function lchoose(n, k) {
      if (k < 0 || k > n) return -Infinity;
      return S.lgamma(n + 1) - S.lgamma(k + 1) - S.lgamma(n - k + 1);
    }
    function dhyper(x, N, K, n) {
      if (x < Math.max(0, n - (N - K)) || x > Math.min(n, K)) return 0;
      return Math.exp(lchoose(K, x) + lchoose(N - K, n - x) - lchoose(N, n));
    }

    function draw() {
      var RA = +ra.value, RB = +rb.value, D = +dd.value;
      var maxDB = Math.min(D, RB);
      db.max = String(maxDB);
      if (+db.value > maxDB) db.value = String(maxDB);
      var DB = +db.value;
      raOut.textContent = RA; rbOut.textContent = RB;
      dOut.textContent = D; dbOut.textContent = DB;
      var N = RA + RB;
      var e = RB * D / N;
      var v = RA * RB * D * (N - D) / ((N - 1) * N * N);
      var contrib = DB - e;
      var zOne = v > 0 ? contrib / Math.sqrt(v) : 0;
      var xs = [], pmf = [], maxP = 0;
      for (var x = 0; x <= maxDB; x++) {
        var p = dhyper(x, N, RB, D);
        xs.push(x); pmf.push(p);
        if (p > maxP) maxP = p;
      }
      var chart = new S.Chart(host, {
        height: 310,
        margin: { top: 18, right: 24, bottom: 46, left: 58 },
        xDomain: [-0.6, maxDB + 0.6],
        yDomain: [0, Math.max(maxP * 1.25, 1e-3)],
        xTickValues: xs.filter(function (x) { return xs.length <= 12 || x % Math.ceil(xs.length / 10) === 0; }),
        yFormat: function (v) { return v.toFixed(2); },
        xLabel: "B 组在该时刻的失效数 δB",
        yLabel: "超几何概率"
      });
      chart.setScales([0, maxDB], [0, Math.max(maxP * 1.25, 1e-3)]).axes();
      for (var i = 0; i < xs.length; i++) {
        chart.rect(xs[i] - 0.38, 0, 0.76, pmf[i], {
          color: xs[i] === DB ? "var(--series-1)" : "var(--series-2)",
          opacity: xs[i] === DB ? 0.9 : 0.32,
          radius: 2
        });
      }
      chart.vline(e, { color: "var(--ink-2)", dash: "5 4", label: "E[δB]=" + e.toFixed(2) });
      chart.dots([[DB, dhyper(DB, N, RB, D)]], { color: "var(--series-1)", r: 4 });
      ro.innerHTML = "N=" + N + "，δ=" + D + "，δB=" + DB +
        "：E[δB]=" + e.toFixed(3) + "，Var=" + v.toFixed(4) +
        "，贡献=" + contrib.toFixed(3) +
        "；若这是唯一失效时点，Z=" + zOne.toFixed(3) + "。" +
        "每个失效时点的信息至多 1/4，本例 v/D=" + (v / D).toFixed(3) + "。";
    }
    [ra, rb, dd, db].forEach(function (el) { el.addEventListener("input", draw); });
    draw();
  }
  (window.__viz = window.__viz || []).push(init);
})();
</script>
```

**读图提示**：把 B 组风险人数从 40 调到 80，A 组保持 40，期望失效数上升，单个失效时点的方差下降（因为 $\pi$ 偏离 $1/2$）。把总失效数从 1 调到 4，观察超几何分布变窄：并列不是「四个独立时点」，方差不能用 $4\times0.25$。

### 交互演示：图 17.2　死亡数与信息量

```html
<div class="viz" data-viz>
  <div class="viz-head">
    <p class="viz-title">图 17.2　信息量 $\mathcal I$ 与死亡数 $d$ 的关系</p>
    <p class="viz-sub">虚线为均衡两组的 $d/4$；实线为给定 B 组风险比例 $\pi$ 的 $\pi(1-\pi)d$；点为口咽癌表 17.1 的五个分析。原书表 17.1 数据加公式计算。</p>
  </div>
  <div class="viz-body">
    <div class="viz-controls">
      <div class="ctl">
        <label for="f172-pi">B 组风险比例 <span class="math">π</span> <output id="f172-pi-out">0.50</output></label>
        <input type="range" id="f172-pi" min="0.10" max="0.90" step="0.01" value="0.50">
      </div>
    </div>
    <div id="f172"></div>
    <div class="viz-readout" id="f172-readout"></div>
    <div class="viz-legend">
      <span class="item"><span class="swatch" style="background:var(--series-1)"></span>π(1−π)d</span>
      <span class="item"><span class="swatch" style="background:var(--series-2)"></span>d/4</span>
      <span class="item"><span class="swatch" style="background:var(--series-3)"></span>口咽癌观测</span>
    </div>
  </div>
</div>
<script>
(function () {
  function init() {
    var host = document.getElementById("f172");
    var slider = document.getElementById("f172-pi");
    var out = document.getElementById("f172-pi-out");
    var ro = document.getElementById("f172-readout");
    if (!host || !window.Sequential || !slider) return;
    var S = window.Sequential;
    var pts = [[27, 5.43], [58, 12.58], [91, 21.11], [129, 30.55], [142, 33.28]];
    function draw() {
      var pi = +slider.value;
      out.textContent = pi.toFixed(2);
      var slope = pi * (1 - pi);
      var chart = new S.Chart(host, {
        height: 340,
        margin: { top: 18, right: 26, bottom: 48, left: 58 },
        xDomain: [0, 150], yDomain: [0, 42],
        xLabel: "累计死亡数 d", yLabel: "信息量 I"
      });
      chart.setScales([0, 150], [0, 42]).axes();
      chart.line([[0, 0], [150, 150 * slope]], { color: "var(--series-1)", width: 2.2 });
      chart.line([[0, 0], [150, 37.5]], { color: "var(--series-2)", width: 2, dash: "6 4" });
      chart.dots(pts, { color: "var(--series-3)", r: 4.5 });
      for (var i = 0; i < pts.length; i++) {
        chart.label(pts[i][0], pts[i][1], (pts[i][1] / pts[i][0]).toFixed(3), {
          dx: 6, dy: -7, color: "var(--ink-2)"
        });
      }
      var need = 35.58 / slope;
      ro.innerHTML = "π=" + pi.toFixed(2) + "：每个死亡贡献 " + slope.toFixed(3) +
        " 信息；达到 Imax=35.58 约需 " + Math.round(need) + " 例死亡。" +
        "口咽癌五点的 I/d 为 0.201/0.217/0.232/0.237/0.234，平均 0.234，低于 0.25；" +
        "原因是两组风险人数不完全均衡、分层与删失。";
    }
    slider.addEventListener("input", draw);
    draw();
  }
  (window.__viz = window.__viz || []).push(init);
})();
</script>
```

**读图提示**：$d/4$ 是上限，不是保证。口咽癌的五个点都略低于 $d/4$，但离得不远；如果两组严重不均衡（$\pi=0.2$），每个死亡只贡献 $0.16$，同样信息量要多死 $50\%$ 的人。设计时若只按 $d/4$ 估，可能低估所需事件数。

---

## 17.3 分层对数秩检验

### 17.3.1 为什么要分层

多中心试验中，不同机构的基线风险、手术质量、支持治疗可能不同。若把机构当作协变量放进 Cox 模型，需要假设各机构的风险比相同；若只想在「机构内」比较治疗，分层对数秩更自然。它允许每个机构有自己的基线风险函数 $h_{0\ell}(t)$，但假设治疗效应在各层相同：

$$
h_{B\ell}(t)=\lambda h_{A\ell}(t),\qquad
\ell=1,\ldots,L,\ t>0.
$$

原假设是每一层内两组生存分布相同：

$$
H_0:h_{A\ell}(t)=h_{B\ell}(t)
\quad\text{对所有 }t>0,\ \ell=1,\ldots,L.
$$

### 17.3.2 统计量与信息量

对第 $\ell$ 层、第 $k$ 次分析，记 $d_{\ell k}$ 为失效数，$d_{\ell k}'$ 为不同失效时刻数，$r_{iA,\ell k},r_{iB,\ell k}$ 为风险人数，$\delta_{iA,\ell k},\delta_{iB,\ell k}$ 为失效数。超几何期望与方差为

$$
e_{i,\ell k}
=\frac{r_{iB,\ell k}\delta_{i,\ell k}}
{r_{iA,\ell k}+r_{iB,\ell k}},
$$

$$
v_{i,\ell k}
=\frac{r_{iA,\ell k}r_{iB,\ell k}\delta_{i,\ell k}
(r_{iA,\ell k}+r_{iB,\ell k}-\delta_{i,\ell k})}
{(r_{iA,\ell k}+r_{iB,\ell k}-1)(r_{iA,\ell k}+r_{iB,\ell k})^2}.
$$

把各层、各时点的贡献相加：

$$
Z_k
=\frac{\sum_{\ell=1}^{L}\sum_{i=1}^{d_{\ell k}'}
\left(\delta_{iB,\ell k}-e_{i,\ell k}\right)}
{\left(\sum_{\ell=1}^{L}\sum_{i=1}^{d_{\ell k}'}v_{i,\ell k}\right)^{1/2}},
\tag{17.3}
$$

$$
\mathcal I_k
=\sum_{\ell=1}^{L}\sum_{i=1}^{d_{\ell k}'}v_{i,\ell k}.
\tag{17.4}
$$

当 $L=1$ 时，(17.3) 化为 (17.1)，(17.4) 化为 (17.2)。无并列时，分子就是分层对数秩得分统计量。

**关键条件**：$Z_1,\ldots,Z_K$ 近似服从典范联合分布，要求**每一层的失效数都足够大**。如果层很多、每层只有几个事件，超几何方差估计不稳定，正态近似也可能很差。实践中的经验法则：

- 分层因素预先指定，不要根据数据事后分层；
- 层数控制在个位数到十几个，避免「每层一两个人」；
- 若某层在早期分析时事件数为 0，该层对 $Z_k$ 与 $\mathcal I_k$ 的贡献为 0；这不算错，但说明该层尚未提供信息；
- 分层会降低信息量：若各层内两组人数不均衡，$\sum_\ell \pi_\ell(1-\pi_\ell)d_\ell$ 小于 $d/4$。

**作者观点**：原书强调分层对数秩的效力和解释都依赖「共同风险比」假设。若各层治疗效应不同，合并的 $\hat\theta$ 是一个加权平均，需要额外解释；这不是成组序贯特有的问题，而是分层分析的普遍问题。

---

## 17.4 含协变量的成组序贯方法

### 17.4.1 Cox 比例风险模型

设第 $i$ 个受试者的协变量向量为 $\boldsymbol x_i=(x_{i1},\ldots,x_{ip})^T$。Cox 模型假设

$$
h_i(t)=h_0(t)e^{\boldsymbol\beta^T\boldsymbol x_i},
\qquad t>0,
\tag{17.5}
$$

其中 $h_0(t)$ 是未知基线风险，$\boldsymbol\beta$ 是回归系数。若 $x_{i1}$ 是治疗指示变量（A=0，B=1），则 $\beta_1=\theta=\log\lambda$。

第 $k$ 次分析的对数偏似然为

$$
L_k(\boldsymbol\beta)
=\sum_{i=1}^{d_k}
\left\{
\boldsymbol\beta^T\boldsymbol x_{(i)}^k
-\log\left(\sum_{j\in\mathcal R_{i,k}}
e^{\boldsymbol\beta^T\boldsymbol x_j}\right)
\right\},
\tag{17.6}
$$

其中 $\boldsymbol x_{(i)}^k$ 是在第 $i$ 个失效时刻失效者的协变量，$\mathcal R_{i,k}$ 是该时刻的风险集。得分方程为

$$
S(k,\boldsymbol\beta)
=\frac{\partial L_k(\boldsymbol\beta)}{\partial\boldsymbol\beta}
=\sum_{i=1}^{d_k}
\left(
\boldsymbol x_{(i)}^k
-\frac{\sum_{j\in\mathcal R_{i,k}}\boldsymbol x_j
e^{\boldsymbol\beta^T\boldsymbol x_j}}
{\sum_{j\in\mathcal R_{i,k}}e^{\boldsymbol\beta^T\boldsymbol x_j}}
\right)
=\boldsymbol 0.
\tag{17.7}
$$

其解记为 $\hat{\boldsymbol\beta}^{(k)}$。信息矩阵为

$$
\mathcal I_k(\boldsymbol\beta)
=-\frac{\partial^2}{\partial\boldsymbol\beta^2}L_k(\boldsymbol\beta).
$$

分层 Cox 模型把基线风险换成 $h_{0\ell}(t)$，系数 $\boldsymbol\beta$ 在各层间相同：

$$
h_{i\ell}(t)=h_{0\ell}(t)e^{\boldsymbol\beta^T\boldsymbol x_i}.
\tag{17.8}
$$

对数偏似然是各层 (17.6) 之和，得分方程是各层 (17.7) 之和。

**渐近联合分布**：$\hat{\boldsymbol\beta}^{(1)},\ldots,\hat{\boldsymbol\beta}^{(K)}$ 渐近服从 (15.1) 的多元正态联合分布。因此标准化向量统计量

$$
\mathcal I_1(\hat{\boldsymbol\beta}^{(1)})^{1/2}\hat{\boldsymbol\beta}^{(1)},
\ldots,
\mathcal I_K(\hat{\boldsymbol\beta}^{(K)})^{1/2}\hat{\boldsymbol\beta}^{(K)}
$$

的联合分布是典范联合分布 (3.1) 的多元版本。

### 17.4.2 治疗效应的检验

只关心 $\beta_1$。第 $k$ 次分析的偏似然估计为 $\hat\beta_1^{(k)}$，方差近似为

$$
v_k=\left[\{\mathcal I_k(\hat{\boldsymbol\beta}^{(k)})\}^{-1}\right]_{11},
\tag{17.9}
$$

即信息矩阵之逆的 $(1,1)$ 元素。定义

$$
Z_k=\frac{\hat\beta_1^{(k)}}{\sqrt{v_k}},
\qquad k=1,\ldots,K.
\tag{17.10}
$$

则 $Z_1,\ldots,Z_K$ 近似服从典范联合分布，$\theta=\beta_1$，$\mathcal I_k=v_k^{-1}$。

**小样本改进**：在 $H_0:\beta_1=0$ 下，把 (17.9) 中的 $\hat{\boldsymbol\beta}^{(k)}$ 换成「在 $\beta_1=0$ 约束下最大化 (17.6) 的 $\boldsymbol\beta$」，得到另一个方差估计。它在 $H_0$ 下也一致，且小样本可能更准。代价是每次分析要拟合一个约束模型。

**与对数秩的关系**：若 $p=1$，即模型里只有治疗指示变量，Cox 模型就是 17.2 节的比例风险模型；$Z_k$ 与标准化对数秩统计量渐近等价。此时两种方法给出的 $Z$ 路径几乎一样，差别只在数值实现与小样本方差。

**设计含义**：若随机化使两组协变量分布均衡，$\beta_1$ 的信息仍约为死亡数的 $1/4$。若要达到 $\mathcal I_{\max}$，可入组

$$
n\approx\frac{4\mathcal I_{\max}}{\gamma}
$$

名受试者，其中 $\gamma$ 是任一受试者在最后一次分析前被观察到失效的概率。实际应略多入组，以防范基线风险、竞争风险删失与「死亡数—信息」关系的估计误差。

### 17.4.3 因子设计与线性组合

若 $\boldsymbol x$ 表示多治疗因子设计的因子，研究者可能关心线性组合

$$
d^T\boldsymbol\beta=d_1\beta_1+\cdots+d_p\beta_p,
$$

例如主效应、线性趋势或交互作用。检验 $H_0:d^T\boldsymbol\beta=0$ 的统计量为

$$
Z_k=d^T\hat{\boldsymbol\beta}^{(k)}\sqrt{\mathcal I_k},
\qquad
\mathcal I_k=\left\{d^T\mathcal I_k^{-1}(\hat{\boldsymbol\beta}^{(k)})d\right\}^{-1}.
$$

在给定 $\mathcal I_1,\ldots,\mathcal I_K$ 下，$Z_1,\ldots,Z_K$ 近似服从典范联合分布，因此可以照常构造成组序贯检验。

**警告**：多治疗因子试验中，可能有多个主效应都被指定为需要监查的主要终点。这时不是「一个 $Z$ 序列」，而是多个相关的 $Z$ 序列；多重性问题在第 19–20 章处理。不要把一个因子的边界直接套到另一个因子上。

---

## 17.5 风险比的重复置信区间

### 17.5.1 一般构造

回到 17.4.2 节的设定，$\beta_1$ 是对数风险比。要构造 $\beta_1$ 的 RCI，反演一族成组序贯检验

$$
H_0:\beta_1=\tilde\beta_1,
\qquad \tilde\beta_1\in\mathbb R.
$$

检验统计量为

$$
Z_k(\tilde\beta_1)
=\frac{\hat\beta_1^{(k)}-\tilde\beta_1}{\sqrt{v_k}},
\qquad k=1,\ldots,K.
$$

若 $\pm c_k(\alpha)$ 是双侧成组序贯检验的临界值，则 $(1-\alpha)$ 水平的 RCI 序列为

$$
\left(\hat\beta_1^{(k)}-c_k(\alpha)\sqrt{v_k},\
\hat\beta_1^{(k)}+c_k(\alpha)\sqrt{v_k}\right),
\qquad k=1,\ldots,K.
\tag{17.11}
$$

风险比 $\lambda=e^{\beta_1}$ 的 RCI 由 (17.11) 两端取指数得到。

若用误差消耗，$c_k(\alpha)$ 由 (8.1) 解出，$\pi_k$ 是分配给第 $k$ 次分析的 I 类错误。注意 $c_k$ 依赖信息序列 $\mathcal I_k=v_k^{-1}$；若各次分析的 $v_k$ 不同，临界值也不同。

**逐点定制的方差**：把小样本精度提高的办法，是把 (17.9) 中的 $\hat{\boldsymbol\beta}^{(k)}$ 换成在约束 $\beta_1=\tilde\beta_1$ 下最大化偏似然的估计，得到 $v_k(\tilde\beta_1)$，然后令

$$
\left\{\tilde\beta_1:
\hat\beta_1^{(k)}
\in\left[\tilde\beta_1\pm c_k(\alpha)\sqrt{v_k(\tilde\beta_1)}\right]
\right\}.
$$

计算上更麻烦：每个 $\tilde\beta_1$ 都要拟合一次约束模型；原则上 $c_k$ 也依赖 $\tilde\beta_1$，但通常用 (17.9) 的单一信息序列算 $c_k$ 就够。

### 17.5.2 $p=1$ 的简化

当模型里只有治疗指示变量时，可以完全绕开 Cox 软件，用 17.2 节的记号。设 $\theta=\log\lambda$，第 $k$ 次分析的偏似然为

$$
\prod_{i=1}^{d_k}
\left(\frac{r_{iA,k}}{r_{iA,k}+e^\theta r_{iB,k}}\right)^{\delta_{iA,k}}
\left(\frac{e^\theta r_{iB,k}}{r_{iA,k}+e^\theta r_{iB,k}}\right)^{\delta_{iB,k}}.
\tag{17.12}
$$

得分统计量为

$$
S_k(\theta_0)
=\sum_{i=1}^{d_k}
\left(
\delta_{iB,k}
-\frac{e^{\theta_0}r_{iB,k}}
{r_{iA,k}+e^{\theta_0}r_{iB,k}}
\right),
\tag{17.13}
$$

信息量为

$$
\mathcal I_k(\theta_0)
=\sum_{i=1}^{d_k}
\frac{e^{\theta_0}r_{iA,k}r_{iB,k}}
{(r_{iA,k}+e^{\theta_0}r_{iB,k})^2}.
$$

由定义 $\mathcal I_k(\hat\theta^{(k)})^{-1}=v_k$，所以 (17.11) 也可写成

$$
\left(\hat\theta^{(k)}
\pm c_k(\alpha)\{\mathcal I_k(\hat\theta^{(k)})\}^{-1/2}\right).
\tag{17.14}
$$

逐点定制方差则给出

$$
\left\{\theta_0:
\hat\theta^{(k)}
\in\left[\theta_0\pm c_k(\alpha)\{\mathcal I_k(\theta_0)\}^{-1/2}\right]
\right\}.
$$

Harrington (1989) 指出，大样本下用单一信息估计 $\mathcal I_k(\hat\theta^{(k)})$ 就足够，所以 (17.14) 更常用。

### 17.5.3 直接用对数秩的 RCI

若不想解得分方程，可以直接用对数秩统计量。令

$$
Z_k=\frac{S_k(0)}{\sqrt{\mathcal I_k(0)}},
\qquad
\mathcal I_k=\mathcal I_k(0),
$$

则 $\theta$ 的 RCI 为

$$
\left(
\frac{Z_k}{\sqrt{\mathcal I_k}}
\pm\frac{c_k(\alpha)}{\sqrt{\mathcal I_k}}
\right),
\qquad k=1,\ldots,K.
\tag{17.15}
$$

这里的 $c_k(\alpha)$ 用观察到的 $\mathcal I_1,\ldots,\mathcal I_K$ 计算。$Z_k/\sqrt{\mathcal I_k}$ 就是 17.2 节的 $\hat\theta_k$。

**最简形式**：若再用 $\mathcal I_k\approx d_k/4$，就得到 Jennison & Turnbull (1984, 1989) 的公式

$$
\left(
\frac{4S_k(0)}{d_k}
\pm\frac{2c_k(\alpha)}{\sqrt{d_k}}
\right),
\qquad k=1,\ldots,K.
\tag{17.16}
$$

它计算极简，但只在 $\theta$ 接近 0、两组删失模式相似时可靠。原书明确警告：当 $\theta$ 远离 0 或删失模式不同时，(17.16) 的覆盖率可能明显偏离 $1-\alpha$。口咽癌例子中，表 17.2 的 $\mathcal I_k$ 与 $d_k/4$ 有实质差异，所以不能用 (17.16)。

**教学补充（三种 RCI 的分工）**：

| 版本 | 方差 | 适用 | 代价 |
|---|---|---|---|
| (17.11)/(17.14) | $\mathcal I_k(\hat\theta^{(k)})^{-1}$ | 大样本默认 | 要拟合 Cox/解得分方程 |
| (17.11) 的约束方差版 | $\mathcal I_k(\theta_0)^{-1}$ | 小样本、$\theta$ 远离 0 | 每个 $\theta_0$ 重拟合 |
| (17.15)/(17.16) | 对数秩信息或 $d_k/4$ | 快速监查、$\theta\approx0$ | 覆盖率可能不足 |

---

## 17.6 案例：口咽癌临床试验

### 17.6.1 研究描述

原书使用美国放射治疗肿瘤学组（RTOG）的一项口咽癌试验，数据来自 Kalbfleisch & Prentice (2002, 附录 A.II) 的六家较大机构。1968–1972 年入组，随机分配到标准放疗或「放疗 + 化疗」的试验治疗，主要终点是生存，随访至 1973 年底。试验本身没有成组序贯监查；原书为了演示，在 1968 年初起算的第 720、1080、1440、1800、2160 天重构了生存数据，模拟监查委员会在 2、3、4、5、6 年稍后开会时可能看到的数据。

由于试验治疗增加了化疗的不适与短期风险，研究者希望看到实质性生存改善，因此采用单侧检验：

$$
H_0:\theta\le0
\quad\text{对}\quad
H_1:\theta>0,
$$

其中 $\theta$ 是标准治疗相对试验治疗的对数风险比，$\theta>0$ 表示试验治疗更优。

设计参数：$\alpha=0.025$，功效 $1-\beta=0.8$，在 $\theta=0.5$ 处。固定样本所需信息量为

$$
\mathcal I_{f,1}
=\frac{\{\Phi^{-1}(0.975)+\Phi^{-1}(0.8)\}^2}{0.5^2}
=\frac{(1.9600+0.8416)^2}{0.25}
=31.40.
$$

取 Rho 族误差消耗 $\rho=2$、非约束性无效边界，膨胀因子 $R_{NBF}(5,0.025,0.2,2)=1.133$，故

$$
\mathcal I_{\max}=31.40\times1.133=35.58.
$$

若两组风险人数均衡，约需 $4\times35.58=142$ 个死亡。

### 17.6.2 分层对数秩的监查

以机构为层，计算 $Z_k$ 与 $\mathcal I_k$。表 17.1 给出五个分析日的汇总数据与边界。

**表 17.1　口咽癌试验的分层对数秩监查**

| 分析 $k$ | 日期 | 入组人数 | 死亡数 | 分层对数秩得分 | $\mathcal I_k$ | $a_k$ | $b_k$ | $Z_k$ |
|---|---|---|---|---|---|---|---|---|
| 1 | 12/69 | 83 | 27 | $-2.41$ | 5.43 | $-1.44$ | 3.25 | $-1.04$ |
| 2 | 12/70 | 126 | 58 | $-3.55$ | 12.58 | $-0.23$ | 2.78 | $-1.00$ |
| 3 | 12/71 | 174 | 91 | $-5.56$ | 21.11 | 0.75 | 2.46 | $-1.21$ |
| 4 | 12/72 | 195 | 129 | $-4.05$ | 30.55 | 1.64 | 2.20 | $-0.73$ |
| 5 | 12/73 | 195 | 142 | $-5.03$ | 33.28 | 2.09 | 2.09 | $-0.87$ |

注意：

- 信息分数 $t_k=\mathcal I_k/\mathcal I_{\max}$ 为 $0.153,0.354,0.593,0.859,0.935$，不等距；第 5 次分析仍未达到 $\mathcal I_{\max}=35.58$，这是欠量。
- 下边界 $a_k$ 从负值逐渐上升，最后与上边界重合于 $2.09$；这是单侧检验在最终分析处的接受/拒绝分界。
- $Z_k$ 全部为负，说明试验治疗组的死亡数低于预期（或标准治疗组高于预期），方向与「试验治疗更优」相反。第 2 次分析 $Z_2=-1.00$ 已低于 $a_2=-0.23$，试验会停止并接受 $H_0$。

**边界怎么算。** 误差消耗函数为

$$
f(t)=\min\{0.025t^2,0.025\},\qquad
g(t)=\min\{0.2t^2,0.2\}.
$$

由 $t_k$ 得累计消耗，再差分得每次分析的增量。原书计算给出（四舍五入）：

| $k$ | $t_k$ | $\Delta\alpha_k$ | $\Delta\beta_k$ |
|---|---|---|---|
| 1 | 0.1526 | 0.00058 | 0.00466 |
| 2 | 0.3536 | 0.00254 | 0.02034 |
| 3 | 0.5933 | 0.00568 | 0.04540 |
| 4 | 0.8586 | 0.00963 | 0.07705 |
| 5 | 0.9354 | 0.00657 | 0.05255 |

上边界 $b_k$ 满足

$$
\Pr\nolimits_{\theta=0}
\left(
Z_1<b_1,\ldots,Z_{k-1}<b_{k-1},Z_k\ge b_k
\right)
=\Delta\alpha_k.
$$

下边界 $a_k$ 满足在 $\theta=0.5$ 下、在继续域内首次低于 $a_k$ 的概率等于 $\Delta\beta_k$。由于采用非约束性无效边界，计算 $b_k$ 时不把 $a_1,\ldots,a_{k-1}$ 放进继续域；计算 $a_k$ 时则用 $a_1,\ldots,a_{k-1}$ 与 $b_1,\ldots,b_{k-1}$ 围成的矩形。

复算结果（R，`mvtnorm`）：

$$
a=(-1.435,-0.232,0.750,1.638,2.088),
$$

$$
b=(3.247,2.782,2.461,2.201,2.088),
$$

与表中 $-1.44,-0.23,0.75,1.64,2.09$ 及 $3.25,2.78,2.46,2.20,2.09$ 在舍入误差内一致。

**运行特性。** 以这些信息量为条件，在典范分布近似下：

- 若实际执行无效边界，$\theta=0.5$ 处功效为 $0.7892$，非常接近设计值 $0.8$；
- 若忽略无效边界，I 类错误恰为 $0.0250$；
- 若执行无效边界，I 类错误为 $0.0237$，略保守。

为什么功效不是精确 $0.8$？因为第 5 次分析的信息量 $33.28$ 低于设计目标 $35.58$（欠量），而且实际信息分数不等距。设计时的 $0.8$ 是「若五次分析等距、最终达到 $35.58$」的名义值；实际信息序列不同，运行特性就会略偏。

**教学补充（非约束性 vs 约束性）**：非约束性无效边界的意思是：I 类错误的控制不依赖「研究者是否真的执行无效停止」。即使研究越过了无效边界继续做，最后拒绝 $H_0$ 仍然合法，I 类错误仍被控制在 $0.025$。约束性无效边界则把「执行无效停止」写进错误率计算；若越过后继续，I 类错误会膨胀。原书采用非约束性，因此表中 I 类错误有两个数：$0.025$（忽略无效边界）与 $0.0237$（执行无效边界）。

### 17.6.3 RCI 与导出检验

先明确停止规则与置信序列的对应。若规定「下端点 $\underline{\theta}_k>0$ 就拒绝 $H_0:\theta\le0$」，要把单侧 I 类错误控制在 $0.025$，就要求 $\{\underline{\theta}_k\}$ 是 $\theta$ 的 $97.5\%$ 下置信序列，即

$$
\Pr_\theta\left(\underline{\theta}_k<\theta
\text{ 对所有 }k=1,\ldots,5\right)=0.975
\quad\text{对所有 }\theta.
\tag{17.17}
$$

对偶地，用上端点做「接受 $H_0$」的规则需要 $80\%$ 上置信序列。把两者并排，就得到表 17.2 的 $77.5\%$ RCI 序列。构造方式是 (17.15) 的非对称版本：

$$
\left(
\hat\theta^{(k)}-\frac{c_{1k}(\alpha)}{\sqrt{\mathcal I_k}},\
\hat\theta^{(k)}+\frac{c_{2k}(\beta)}{\sqrt{\mathcal I_k}}
\right),
\tag{17.18}
$$

其中 $c_{1k}(\alpha)$ 来自单侧 $\alpha=0.025$ 的误差消耗上边界，$c_{2k}(\beta)$ 来自单侧 $\beta=0.2$ 的误差消耗上边界。下端点构成 $97.5\%$ 下置信序列，上端点构成 $80\%$ 上置信序列，联合覆盖率 $0.975+0.8-1=0.775$。

**表 17.2　口咽癌试验的 $77.5\%$ RCI**

| $k$ | $\mathcal I_k$ | $\hat\theta^{(k)}=Z_k/\sqrt{\mathcal I_k}$ | $77.5\%$ RCI |
|---|---|---|---|
| 1 | 5.43 | $-0.45$ | $(-1.84,0.67)$ |
| 2 | 12.58 | $-0.28$ | $(-1.07,0.28)$ |
| 3 | 21.11 | $-0.26$ | $(-0.80,0.07)$ |
| 4 | 30.55 | $-0.13$ | $(-0.53,0.07)$ |
| 5 | 33.28 | $-0.15$ | $(-0.51,0.01)$ |

复算与表中逐格一致。第 2 次分析的 RCI $(-1.07,0.28)$ 完全低于 $0.5$；若把「RCI 首次不能同时包含 $0$ 与 $0.5$（下端点 $>0$ 或上端点 $<0.5$）」形式化为停止规则，就得到 10.3 节的**导出检验**：第 2 次分析停止并接受 $H_0$。

**导出检验的错误率**：若最终 RCI 宽度至多 $0.5$，导出检验的 I 类与 II 类错误分别不超过下尾与上尾的总错误概率 $0.025$ 与 $0.2$。本例最终 RCI $(-0.51,0.01)$ 的宽度是 $0.52$，略大于 $0.5$；原书仍报告约束性无效边界下 I 类 $0.0237$、II 类 $0.211$。这说明「宽度至多 $0.5$」是充分条件，不是必要条件；实际误差率由数值计算给出。

**关键区别**：导出检验与非约束性单侧成组序贯检验都能在越过「本可接受 $H_0$」的分析后继续并最终拒绝 $H_0$。差别在 II 类错误：导出检验在「本可拒绝却继续、最后接受」时仍保护 II 类错误，因此需要略高的最大信息量。原书在 17.6.3 节明确比较了这一点。

### 17.6.4 Cox 模型与协变量调整

分层对数秩只依靠随机化平衡预后因素。若随机化恰好造成某个强预后因素失衡，分层对数秩会「看见」这个失衡，却无法调整。Cox 模型可以把协变量放进回归项。

原书取六家机构为六层，协变量包括：

- $x_1$：治疗（标准 vs 试验）；
- $x_2$：性别；
- $x_3$：一般状况；
- $x_4$：T 分期；
- $x_5$：N 分期；
- $x_6,x_7$：肿瘤部位（相对舌根）。

表 17.3 给出五次分析的 $\hat{\boldsymbol\beta}^{(k)}$ 与标准误；表 17.4 给出治疗效应的 $\mathcal I_k$、$Z_k$、边界与 RCI。

**表 17.4　Cox 模型的治疗效应与监查**

| $k$ | $\mathcal I_k$ | $a_k$ | $b_k$ | $\hat\beta_1^{(k)}$ | $Z_k$ | $77.5\%$ RCI |
|---|---|---|---|---|---|---|
| 1 | 4.11 | $-1.77$ | 3.40 | $-0.79$ | $-1.60$ | $(-2.47,0.58)$ |
| 2 | 10.89 | $-0.47$ | 2.87 | $-0.14$ | $-0.45$ | $(-1.00,0.51)$ |
| 3 | 19.23 | 0.55 | 2.52 | $-0.08$ | $-0.33$ | $(-0.65,0.30)$ |
| 4 | 28.10 | 1.41 | 2.27 | 0.04 | 0.20 | $(-0.39,0.27)$ |
| 5 | 30.96 | 2.05 | 2.05 | 0.01 | 0.04 | $(-0.36,0.17)$ |

复算：$1/\mathrm{SE}^2$ 为 $4.16,11.11,18.90,27.70,30.86$，与表中 $\mathcal I_k$ 相差不超过 $0.35$，来自标准误的舍入与方差估计口径。RCI 与表中逐格一致。

**路径变化**：

- 分层对数秩：$Z=(-1.04,-1.00,-1.21,-0.73,-0.87)$，第 2 次分析 $-1.00<a_2=-0.23$，停止。
- Cox 调整：$Z=(-1.60,-0.45,-0.33,0.20,0.04)$，第 2 次 $-0.45>-0.47$，勉强继续；第 3 次 $-0.33<0.55$，停止。

协变量调整同时改变了**估计**与**信息量**：表 17.4 的 $\mathcal I_k$ 比表 17.1 低（例如第 5 次 $30.96$ vs $33.28$），因为调整后治疗效应的有效信息减少；$Z$ 路径也不再与对数秩平行。这不是「Cox 更保守」或「对数秩更有效」的简单结论，而是两个估计目标在协变量存在时的差异。若协变量确实与生存强相关、且随机化失衡，Cox 调整更接近条件治疗效应；若协变量与治疗无关、只为提高精度，调整通常也会损失少量信息。

### 交互演示：图 17.3　两条 $Z$ 路径与边界

```html
<div class="viz" data-viz>
  <div class="viz-head">
    <p class="viz-title">图 17.3　口咽癌试验的 $Z$ 路径与停止边界</p>
    <p class="viz-sub">实线为 $Z_k$，阴影为继续域 $(a_k,b_k)$。切换分层对数秩与 Cox 调整，观察停止分析从第 2 次变为第 3 次。原书表 17.1、17.4 数据。</p>
  </div>
  <div class="viz-body">
    <div class="viz-controls">
      <div class="ctl">
        <label for="f173-which">分析方式</label>
        <select id="f173-which">
          <option value="logrank">分层对数秩</option>
          <option value="cox">Cox 协变量调整</option>
        </select>
      </div>
    </div>
    <div id="f173"></div>
    <div class="viz-readout" id="f173-readout"></div>
    <div class="viz-legend">
      <span class="item"><span class="swatch" style="background:var(--series-1)"></span>$Z_k$</span>
      <span class="item"><span class="swatch" style="background:var(--series-2)"></span>继续域</span>
    </div>
  </div>
</div>
<script>
(function () {
  function init() {
    var host = document.getElementById("f173");
    var sel = document.getElementById("f173-which");
    var ro = document.getElementById("f173-readout");
    if (!host || !window.Sequential || !sel) return;
    var S = window.Sequential;
    var dat = {
      logrank: {
        name: "分层对数秩",
        a: [-1.44, -0.23, 0.75, 1.64, 2.09],
        b: [3.25, 2.78, 2.46, 2.20, 2.09],
        z: [-1.04, -1.00, -1.21, -0.73, -0.87]
      },
      cox: {
        name: "Cox 协变量调整",
        a: [-1.77, -0.47, 0.55, 1.41, 2.05],
        b: [3.40, 2.87, 2.52, 2.27, 2.05],
        z: [-1.60, -0.45, -0.33, 0.20, 0.04]
      }
    };
    function draw() {
      var d = dat[sel.value];
      var ks = [1, 2, 3, 4, 5];
      var upper = ks.map(function (k, i) { return [k, d.b[i]]; });
      var lower = ks.map(function (k, i) { return [k, d.a[i]]; });
      var chart = new S.Chart(host, {
        height: 350,
        margin: { top: 20, right: 28, bottom: 48, left: 58 },
        xDomain: [0.6, 5.4], yDomain: [-2.6, 3.6],
        xTickValues: ks, yTickValues: [-2, -1, 0, 1, 2, 3],
        xLabel: "分析 k", yLabel: "Z"
      });
      chart.setScales([1, 5], [-2.6, 3.6]).axes();
      chart.band(upper, lower, { color: "var(--series-2)", opacity: 0.10 });
      chart.line(upper, { color: "var(--series-2)", width: 1.8, dash: "5 4" });
      chart.line(lower, { color: "var(--series-2)", width: 1.8, dash: "5 4" });
      chart.line(ks.map(function (k, i) { return [k, d.z[i]]; }), { color: "var(--series-1)", width: 2.4 });
      chart.dots(ks.map(function (k, i) { return [k, d.z[i]]; }), { color: "var(--series-1)", r: 4.5 });
      chart.label(1, d.a[0], "a₁", { dx: 7, dy: 14 });
      chart.label(1, d.b[0], "b₁", { dx: 7, dy: -6 });
      chart.label(5, d.a[4], "a₅", { dx: 7, dy: 14 });
      chart.label(5, d.b[4], "b₅", { dx: 7, dy: -6 });
      var stop = 0;
      for (var j = 0; j < ks.length; j++) {
        if (d.z[j] >= d.b[j] || d.z[j] <= d.a[j]) { stop = j + 1; break; }
      }
      var inside2 = d.z[1] > d.a[1] && d.z[1] < d.b[1];
      var tail = inside2
        ? "留在域内，直到第 " + stop + " 次越界并"
        : "已经越界，故第 " + stop + " 次停止并";
      ro.innerHTML = d.name + "：Z = (" +
        d.z.map(function (v) { return v.toFixed(2); }).join(", ") + ")。第 2 次 Z=" +
        d.z[1].toFixed(2) + "，继续域 (" + d.a[1].toFixed(2) + ", " +
        d.b[1].toFixed(2) + ")，" + tail +
        (d.z[stop - 1] <= d.a[stop - 1] ? "接受 H0（无效）。" : "拒绝 H0（有效）。");
    }
    sel.addEventListener("change", draw);
    draw();
  }
  (window.__viz = window.__viz || []).push(init);
})();
</script>
```

### 交互演示：图 17.4　RCI 序列与导出检验

```html
<div class="viz" data-viz>
  <div class="viz-head">
    <p class="viz-title">图 17.4　口咽癌试验的 $77.5\%$ RCI 序列</p>
    <p class="viz-sub">竖线为 RCI，横线为端点；虚线为 $\theta=0$ 与 $\theta=0.5$。当区间首次不能同时包含 0 与 0.5（即下端点 $>0$ 或上端点 $<0.5$）时，导出检验停止。原书表 17.2、17.4 数据。</p>
  </div>
  <div class="viz-body">
    <div class="viz-controls">
      <div class="ctl">
        <label for="f174-which">分析方式</label>
        <select id="f174-which">
          <option value="logrank">分层对数秩</option>
          <option value="cox">Cox 协变量调整</option>
        </select>
      </div>
    </div>
    <div id="f174"></div>
    <div class="viz-readout" id="f174-readout"></div>
  </div>
</div>
<script>
(function () {
  function init() {
    var host = document.getElementById("f174");
    var sel = document.getElementById("f174-which");
    var ro = document.getElementById("f174-readout");
    if (!host || !window.Sequential || !sel) return;
    var S = window.Sequential;
    var dat = {
      logrank: {
        name: "分层对数秩",
        th: [-0.45, -0.28, -0.26, -0.13, -0.15],
        lo: [-1.84, -1.07, -0.80, -0.53, -0.51],
        hi: [0.67, 0.28, 0.07, 0.07, 0.01]
      },
      cox: {
        name: "Cox 协变量调整",
        th: [-0.79, -0.14, -0.08, 0.04, 0.01],
        lo: [-2.47, -1.00, -0.65, -0.39, -0.36],
        hi: [0.58, 0.51, 0.30, 0.27, 0.17]
      }
    };
    function draw() {
      var d = dat[sel.value];
      var chart = new S.Chart(host, {
        height: 350,
        margin: { top: 22, right: 30, bottom: 48, left: 60 },
        xDomain: [0.6, 5.4], yDomain: [-2.6, 0.9],
        xTickValues: [1, 2, 3, 4, 5], yTickValues: [-2.5, -2, -1.5, -1, -0.5, 0, 0.5],
        xLabel: "分析 k", yLabel: "θ = log λ"
      });
      chart.setScales([1, 5], [-2.6, 0.9]).axes();
      chart.hline(0, { color: "var(--ink-2)", dash: "5 4", label: "θ=0" });
      chart.hline(0.5, { color: "var(--series-2)", dash: "5 4", label: "θ=0.5" });
      for (var i = 0; i < 5; i++) {
        var k = i + 1;
        chart.line([[k, d.lo[i]], [k, d.hi[i]]], { color: "var(--series-1)", width: 2.2 });
        chart.line([[k - 0.08, d.lo[i]], [k + 0.08, d.lo[i]]], { color: "var(--series-1)", width: 2.2 });
        chart.line([[k - 0.08, d.hi[i]], [k + 0.08, d.hi[i]]], { color: "var(--series-1)", width: 2.2 });
        chart.dots([[k, d.th[i]]], { color: "var(--series-1)", r: 4 });
      }
      var stop = 0;
      for (var j = 0; j < 5; j++) {
        if (d.lo[j] > 0 || d.hi[j] < 0.5) { stop = j + 1; break; }
      }
      var decision = d.lo[stop - 1] > 0 ? "拒绝 H0（θ>0）" : "接受 H0（θ<0.5，无效）";
      ro.innerHTML = d.name + "：第 " + stop + " 次分析首次不能同时包含 0 与 0.5" +
        "（区间 (" + d.lo[stop - 1].toFixed(2) + ", " + d.hi[stop - 1].toFixed(2) + ")），" +
        "导出检验在此停止，" + decision + "。第 2 次区间 (" +
        d.lo[1].toFixed(2) + ", " + d.hi[1].toFixed(2) + ")；第 5 次宽度 " +
        (d.hi[4] - d.lo[4]).toFixed(2) + "。";
    }
    sel.addEventListener("change", draw);
    draw();
  }
  (window.__viz = window.__viz || []).push(init);
})();
</script>
```

**读图提示**：RCI 的宽度随信息量增加而收窄，但收窄速度由 $\sqrt{\mathcal I_k}$ 决定。第 1 次到第 2 次信息量翻倍多，区间宽度从约 $2.5$ 降到 $1.35$；第 4 次到第 5 次信息量只增加 $9\%$，宽度几乎不变。这正是「期中分析不要太晚、也不要太密」的量化版本。

---

## 17.7 生存概率与分位数

### 17.7.1 为什么不能直接用比例

有时主要终点被定义为「$\tau$ 时刻的生存率」，例如「两年无复发生存率」「24 个月 HIV 传播率」。若所有受试者都随访满 $\tau$，样本比例 $\hat S(\tau)$ 是无偏的；但生存试验通常有：

- 入组错开，部分受试者随访不足 $\tau$；
- 失访；
- 研究在 $\tau$ 之前结束。

直接删掉随访不足者会损失信息并引入选择偏倚；把删失者当作「未发生事件」会低估风险。Kaplan–Meier 估计解决了这个问题。

### 17.7.2 Kaplan–Meier 与 Greenwood 方差

第 $k$ 次分析时，不同失效时刻为 $t_{1,k}<\cdots<t_{d_k',k}$，风险人数 $r_{i,k}$，失效数 $\Delta_{i,k}$。Kaplan–Meier 估计为

$$
\hat S_k(t)
=\prod_{i:\,t_{i,k}\le t}
\left(1-\frac{\Delta_{i,k}}{r_{i,k}}\right),
\qquad 0<t\le t_{d_k',k}.
$$

Jennison & Turnbull (1985) 证明：若 $0<S(\tau)<1$，且存在正概率在 $\tau$ 之后观察到未删失事件，则

$$
Z_k
=\frac{\hat S_k(\tau)-S(\tau)}
{\sqrt{\operatorname{Var}\{\hat S_k(\tau)\}}},
\qquad k=1,\ldots,K,
\tag{17.19}
$$

渐近服从典范联合分布，$\theta=S(\tau)$，$\mathcal I_k=[\operatorname{Var}\{\hat S_k(\tau)\}]^{-1}$。实际计算时，分母中的方差用 Greenwood 公式估计：

$$
\hat V_k(\tau)
=\hat S_k^2(\tau)
\sum_{i:\,t_{i,k}\le\tau}
\frac{\Delta_{i,k}}{r_{i,k}(r_{i,k}-\Delta_{i,k})}.
\tag{17.20}
$$

Greenwood 估计是一致估计，标准生存分析软件通常会直接输出它。

检验 $H_0:S(\tau)=p_0$ 时，用

$$
Z_k=\frac{\hat S_k(\tau)-p_0}{\sqrt{\hat V_k(\tau)}},
\qquad
\mathcal I_k=\{\hat V_k(\tau)\}^{-1}.
\tag{17.21}
$$

由于信息量依赖失效的数目与时点，误差消耗仍是构造边界的推荐方法。

$S(\tau)$ 的 $(1-\alpha)$ RCI 为

$$
\left(
\hat S_k(\tau)-c_k(\alpha)\sqrt{\hat V_k(\tau)},\
\hat S_k(\tau)+c_k(\alpha)\sqrt{\hat V_k(\tau)}
\right),
\tag{17.22}
$$

其中 $\pm c_k(\alpha)$ 是信息序列 $\mathcal I_k=\{\hat V_k(\tau)\}^{-1}$ 下双侧成组序贯检验的临界值。

### 17.7.3 受约束方差

Greenwood 方差在 $H_0$ 下不一定最准。Thomas & Grunkemeier (1975) 提出把 $S(t)$（$0<t\le\tau$）的估计约束到 $S(\tau)=p_0$，再算方差。第 $k$ 次分析的受约束估计为

$$
\tilde S_k(t)
=\prod_{i:\,\tau_{i,k}\le t}
\left(1-\frac{\Delta_{i,k}}{r_{i,k}+\eta_k}\right),
$$

其中 $\eta_k$ 由 $\tilde S_k(\tau)=p_0$ 解出。受约束方差估计为

$$
\tilde V_k(\tau)
=p_0^2
\sum_{i:\,\tau_{i,k}\le\tau}
\frac{\Delta_{i,k}}
{r_{i,k}(r_{i,k}+\eta_k-\Delta_{i,k})}
\frac{\hat S_k(\tau_{i,k}-)}{\tilde S_k(\tau_{i,k}-)}.
\tag{17.23}
$$

**无删失时的校验**：若没有删失，$\tilde V_k(\tau)$ 简化为二项方差

$$
\tilde V_k(\tau)=\frac{p_0(1-p_0)}{r_{1,k}},
$$

而 Greenwood 估计为

$$
\hat V_k(\tau)=\frac{\hat S_k(\tau)\{1-\hat S_k(\tau)\}}{r_{1,k}}.
$$

后者在 $\hat S_k(\tau)\ne p_0$ 时不是 $H_0$ 下的正确方差。模拟研究（Thomas & Grunkemeier 1975；Barber & Jennison 1999）表明，用 $\tilde V_k$ 替代 $\hat V_k$ 通常能更准确地达到名义错误率与覆盖率。代价是 $\tilde V_k$ 需要解 $\eta_k$，标准软件通常不直接提供，但实现不难。

**教学补充（一个数值例子）**：R 复算中，$n=200$、无删失、样本 $\hat S=0.675$：

- Greenwood 方差 $0.001097$；
- 受约束方差（$p_0=0.7$）$0.001050$；
- 二项方差 $0.7\times0.3/200=0.001050$。

受约束方差与二项方差完全一致，Greenwood 偏大。另有删失样本 $\hat S(1)=0.4067$，Greenwood $0.001609$，受约束（$p_0=0.45$）$0.001650$；两者接近，但受约束方差略大，覆盖率更接近名义值。

### 17.7.4 分位数

定义生存分布的 $p$ 分位数为

$$
t_p=\inf\{t:S(t)\ge p\}.
$$

若 $S(t)$ 严格递减，检验

$$
H_0:t_p=t^*
$$

等价于检验

$$
H_0:S(t^*)=p.
$$

因此可以把 17.7.2 节的统计量用于 $\tau=t^*$、$p_0=p$。

分位数的 RCI 通过对「固定 $p$、变动 $t$」的一族检验反演得到：

$$
\left\{
t:\left|\hat S_k(t)-p\right|
\le c_k(\alpha)\sqrt{V_k(t)}
\right\},
\qquad k=1,\ldots,K.
\tag{17.24}
$$

$V_k(t)$ 可以用 Greenwood 估计 $\hat V_k(t)$（固定样本下即 Brookmeyer–Crowley 区间），也可以用受约束方差 $\tilde V_k(t)$（$p_0=p$）。临界值 $c_k(\alpha)$ 应针对观察到的信息序列 $\mathcal I_k=\{V_k(t)\}^{-1}$ 计算；它们会随 $t$ 变，但实践中每次分析用一个代表性 $t$ 算就够。

**作者观点**：Jennison & Turnbull (1985) 的模拟显示，基于受约束方差的区间在两侧尾部的错误率更接近 $\alpha/2$；Greenwood 区间因方差估计偏小，倾向于反保守。这个结论对中位生存时间的 RCI 尤其重要，因为中位数附近信息量通常较少。

### 17.7.5 两治疗组比较

若要比较两组的 $S_A(\tau)$ 与 $S_B(\tau)$，可以用

$$
Z_k
=\frac{\{\hat S_{Ak}(\tau)-\hat S_{Bk}(\tau)\}}
{\sqrt{\hat V_{Ak}(\tau)+\hat V_{Bk}(\tau)}},
$$

其中 $\hat S_{Ak},\hat S_{Bk}$ 是两组的 KM 估计，$\hat V_{Ak},\hat V_{Bk}$ 是其估计方差。原假设 $H_0:S_A(\tau)=S_B(\tau)$。两个分位数之差的方法见 Keaney & Wei (1994)。

**易错点**：$\tau$ 必须预先指定。若看了数据再选「分离最明显」的 $\tau$，I 类错误会膨胀；这不是成组序贯问题，而是多重比较/数据驱动选择问题。

---

## 17.8 治疗延迟与治疗切换

### 17.8.1 对照组延迟给药与治疗切换

一类试验中，试验治疗在一组立即给予，在另一组延迟给予。例如 CONCORDE 试验比较立即与延迟齐多夫定；COURAGE 试验比较立即 PCI 与「先药物治疗、必要时再 PCI」。这类试验的主要终点通常是「至心肌梗死或死亡的时间」。

分析口径有两种：

1. **意向治疗（ITT）**：按随机分配组分析，不管后续是否切换。它估计的是「治疗策略」的效果，通常是监管决策想要的。
2. **生物学疗效（biologic efficacy）**：若不允许切换，本应看到的治疗效应。它需要模型，且依赖强假设。

治疗切换者往往预后更差，构成信息性删失。常用方法包括 RPSFT（rank preserving structural failure time，Robins & Tsiatis 1991）。White (2006) 比较多种方法后推荐 RPSFT；Demetri et al. (2012) 的 Sunitinib 胃肠道肿瘤试验是一个应用。

**成组序贯的含义**：RPSFT 估计量不一定渐近有效， successive estimates and test statistics may not follow the canonical joint distribution (3.1). 若强行用标准边界，I 类错误可能不准；需要用模拟或稳健方差构造边界。这是「方法能算」与「典范分布成立」之间的差距。

### 17.8.2 治疗效应延迟

免疫肿瘤试验中常见「延迟分离」：Kaplan–Meier 曲线在前几个月重合，之后才分开。比例风险不成立，对数秩检验对「晚期差异」的权重不足，功效下降。

常用方法：

- **Fleming–Harrington 加权对数秩**：权重 $w(t)=\hat S(t-)^\rho\{1-\hat S(t-)\}^\gamma$。$(\rho,\gamma)=(0,1)$ 强调晚期差异；$(1,0)$ 强调早期差异。
- **加权 Kaplan–Meier 检验**（Pepe & Fleming 1989; Li 1999 的成组序贯版本）。
- **MaxCombo**：取多个加权对数秩统计量的最大值。由于这些统计量相关，临界值需要联合分布；Ghosh et al. (2022) 推导了成组序贯 MaxCombo 的渐近联合分布。

**Slud–Wei 警告**：Gehan 权重 $w_{i,k}=r_{iA,k}+r_{iB,k}$ 在存在陆续进入时，$Z_1,Z_2,\ldots$ 不一定服从典范联合分布（Slud & Wei 1982）。因此不能把 Gehan 检验直接塞进标准误差消耗边界；需要验证权重条件（Bilias, Gu & Ying 1997, Corollary 5.1）。

**模拟证据**（R，`code/chapter-17.R`）：两组各 200 人，对照组风险率 1，试验组在延迟 $\tau$ 后风险比 $0.45$；固定样本双侧 $\alpha=0.05$，400 次模拟。功效如下：

| 延迟 $\tau$（年） | 对数秩 | FH(0,1) | Gehan |
|---|---|---|---|
| 0 | 1.000 | 0.993 | 0.995 |
| 0.5 | 0.738 | 0.922 | 0.325 |
| 1.0 | 0.270 | 0.525 | 0.088 |
| 1.5 | 0.085 | 0.148 | 0.050 |

**读法**：

- 延迟为 0（比例风险成立）时，对数秩最强；FH 与 Gehan 略差。
- 延迟 0.5 年时，对数秩掉到 $0.738$，FH(0,1) 仍有 $0.922$；Gehan 因过度强调早期（此时早期无差异）掉到 $0.325$。
- 延迟 1 年时，所有方法都吃力；FH 仍比对数秩好，但只有 $0.525$。
- 延迟 1.5 年时，即使 FH 也只有 $0.148$：大部分事件在曲线分离前已经发生，加权救不了设计。这时需要改终点（如里程碑生存率）、延长随访、富集人群或改用其他设计。

### 交互演示：图 17.5　延迟效应下的检验功效

```html
<div class="viz" data-viz>
  <div class="viz-head">
    <p class="viz-title">图 17.5　延迟效应对三种检验的功效影响</p>
    <p class="viz-sub">两组各 200 人，试验组延迟 $\tau$ 后风险比 0.45；固定样本双侧 $\alpha=0.05$，400 次模拟。教学模拟，非原书数据。</p>
  </div>
  <div class="viz-body">
    <div id="f175"></div>
    <div class="viz-readout" id="f175-readout"></div>
    <div class="viz-legend">
      <span class="item"><span class="swatch" style="background:var(--series-1)"></span>对数秩</span>
      <span class="item"><span class="swatch" style="background:var(--series-2)"></span>FH(0,1)</span>
      <span class="item"><span class="swatch" style="background:var(--series-3)"></span>Gehan</span>
    </div>
  </div>
</div>
<script>
(function () {
  function init() {
    var host = document.getElementById("f175");
    var ro = document.getElementById("f175-readout");
    if (!host || !window.Sequential) return;
    var S = window.Sequential;
    var x = [0, 0.5, 1, 1.5];
    var series = [
      { name: "对数秩", y: [1.000, 0.738, 0.270, 0.085], color: "var(--series-1)" },
      { name: "FH(0,1)", y: [0.993, 0.922, 0.525, 0.148], color: "var(--series-2)" },
      { name: "Gehan", y: [0.995, 0.325, 0.088, 0.050], color: "var(--series-3)" }
    ];
    var chart = new S.Chart(host, {
      height: 330,
      margin: { top: 20, right: 28, bottom: 50, left: 58 },
      xDomain: [0, 1.5], yDomain: [0, 1.05],
      xTickValues: x, yTickValues: [0, 0.2, 0.4, 0.6, 0.8, 1],
      xLabel: "治疗效应延迟 τ（年）", yLabel: "功效"
    });
    chart.setScales([0, 1.5], [0, 1.05]).axes();
    series.forEach(function (s) {
      chart.line(x.map(function (v, i) { return [v, s.y[i]]; }), { color: s.color, width: 2.2 });
      chart.dots(x.map(function (v, i) { return [v, s.y[i]]; }), { color: s.color, r: 4 });
    });
    ro.innerHTML = "延迟 0.5 年时，对数秩功效 0.738，FH(0,1) 0.922；延迟 1.5 年时，" +
      "三者分别只有 0.085、0.148、0.050。延迟越长，可用的晚期事件越少，加权只能有限补救，" +
      "不能替代设计层面的改变。";
  }
  (window.__viz = window.__viz || []).push(init);
})();
</script>
```

**读图提示**：FH(0,1) 与 Gehan 的曲线在延迟 0 处接近，但在延迟 0.5 处迅速分开。Gehan 权重在早期最大，恰好把「无差异的早期事件」放大；FH(0,1) 权重在晚期最大，才匹配延迟效应。选权重不是「越稳健越好」，而是要与备择的形状匹配。

---

## 17.9 参考文献与注释

原书 17.9 节列出了一批理论来源：

- **对数秩与 Cox 的渐近联合分布**：Tsiatis (1981)、Sellke & Siegmund (1983)、Slud (1984)、Tsiatis, Rosner & Tritchler (1985)、Gu & Ying (1995)、Jennison & Turnbull (1997a)、Scharfstein, Tsiatis & Robins (1997)、Bilias, Gu & Ying (1997)。
- **小样本改进**：Jennison (1992) 用 bootstrap 改进对数秩统计量的小样本分布。
- **加权对数秩**：Fleming & Harrington (1981)、Harrington & Fleming (1982)；Gehan (1965) 的 Wilcoxon 型权重；Slud & Wei (1982) 指出 Gehan 权重在错时进入下可能破坏典范分布。
- **成组序贯 Cox**：Gu & Ying (1995) 的前列腺癌数据例子；Lin, Yao & Ying (1999) 把条件功效/随机截断用于删失生存数据。
- **联合模型**：Tsiatis & Davidian (2001) 的生存—纵向生物标志物联合模型；Burdon, Hampson & Jennison (2022) 的成组序贯版本，指出 $Z$ 统计量不服从典范分布，但可以构造指定 I 类错误的检验。
- **加速寿命模型**：Lin (1992)、Tsiatis, Boucher & Kim (1995)、Lee & Sather (1995) 的治愈率模型。
- **RCI**：Jennison & Turnbull (1984) 的风险比 RCI 数值例；Jennison & Turnbull (1985) 的中位生存时间 RCI；Keaney & Wei (1994) 的两组中位数差 RCI。

**教学补充（软件现实）**：Cox 模型、KM、对数秩在 R 的 `survival` 包、SAS 的 `PHREG`/`LIFETEST`、Stata 的 `stcox`/`sts` 中都有。成组序贯的边界与 RCI 通常要自己写，或使用 `gsDesign`、`rpact` 等包。无论用什么软件，必须核对三件事：信息量是「观察信息」还是「计划信息」；方差是在 $\hat\theta$ 还是约束值处取的；边界是约束性还是非约束性无效。这三件事弄错，数字看起来对，错误率却不对。

---

## 案例：把口咽癌分析做成一份 DMC 报告

假设你是独立数据监查委员会（DMC）的统计师，拿到表 17.1 与表 17.2 的数据。会议前需要准备一份一页报告。可以按以下顺序写。

**第一步：确认信息与设计。**

- 设计：单侧 $\alpha=0.025$，功效 $0.8$ 在 $\theta=0.5$，Rho $\rho=2$，非约束性无效边界，$\mathcal I_{\max}=35.58$。
- 实际信息：$\mathcal I=(5.43,12.58,21.11,30.55,33.28)$，信息分数 $t=(0.153,0.354,0.593,0.859,0.935)$。
- 实际死亡数：$27,58,91,129,142$。第 5 次分析仍未达到目标，属于欠量；若继续随访，死亡数可能还会增加，但试验已因无效停止。

**第二步：报告主分析。**

- 分层对数秩：$Z_2=-1.00$，$a_2=-0.23$，$Z_2<a_2$，第 2 次分析越过无效边界。
- $\hat\theta_2=-0.28$（SE $0.28$），即风险比估计 $e^{-0.28}=0.76$，但方向是试验治疗更差；这里的 $\theta$ 定义是「标准相对试验」，负值表示试验治疗风险更高。
- 若只看 $Z$，结论是「试验治疗不优于标准治疗」。单侧检验不区分 $\theta=0$ 与 $\theta<0$；若临床不打算在阴性结果后使用试验治疗，继续试验去区分这两者既无必要也不合适。

**第三步：报告 RCI。**

- 第 2 次 $77.5\%$ RCI $(-1.07,0.28)$，上限远低于 $0.5$；即使研究者想继续，RCI 也提示效应不太可能达到设计目标。
- 第 3 次 $(-0.80,0.07)$，仍低于 $0.5$；若按导出检验，第 2 次已可停止。
- 注意 RCI 的覆盖率是 $77.5\%$，不是 $95\%$；它由 $97.5\%$ 下序列与 $80\%$ 上序列组合而成，不能把它当作常规 $95\%$ CI 解读。

**第四步：敏感性分析。**

- Cox 调整后 $Z_2=-0.45$，$a_2=-0.47$，刚好继续；第 3 次 $Z_3=-0.33$，$a_3=0.55$，停止。结论方向一致，但停止时间晚一次。
- 这说明协变量调整改变了信息量与路径，但没有改变「试验治疗不优」的总体结论。
- 若 DMC 只汇报对数秩，可能被问「为什么不用协变量调整」；若只汇报 Cox，可能被问「为什么信息量比对数秩低」。两份都给，并解释 estimand 与假设差异，是最稳妥的做法。

**第五步：写作模板。**

> 截至第 2 次分析（12/70），共入组 126 例、死亡 58 例，分层对数秩 $Z=-1.00$，低于无效边界 $a=-0.23$。分层比例风险模型下 $\hat\theta=-0.28$（SE $0.28$），$77.5\%$ RCI $(-1.07,0.28)$。Cox 协变量调整后 $Z=-0.45$，仍高于无效边界 $-0.47$，但第 3 次分析 $Z=-0.33$ 低于 $0.55$。两种分析均未显示试验治疗优于标准治疗。建议停止入组，按 ITT 报告最终结果，并完整披露分层、协变量与RCI 口径。

**教学补充**：真实 DMC 报告还要包括安全性、依从性、方案偏离、数据质量、盲态保持等。本章只讲生存终点与成组序贯统计，不构成临床或监管建议。

---

## 练习

<div class="exercise">
<div class="ex-num">练习 17.1　一个失效时点的超几何计算</div>
<p>某时刻前 A 组 30 人、B 组 50 人在风险中；该时刻共死亡 3 人，其中 B 组 2 人。</p>
<p>(a) 求 $e,v$ 与对 $Z$ 的贡献。(b) 若两组各有 50 人、共死亡 1 人且死在 B 组，求 $e,v$ 与 $Z$。(c) 比较 (a) 与「三个独立时点各死 1 人、其中两个死在 B 组」的方差，解释差异。</p>
<details><summary>展开答案</summary>
<div>
<p>(a) $N=80$，$e=50\times3/80=1.875$。$v=30\times50\times3\times(80-3)/(79\times80^2)=346500/505600=0.6853$。贡献 $=2-1.875=0.125$。</p>
<p>(b) $N=100$，$e=0.5$，$v=50\times50\times1\times99/(99\times100^2)=0.25$，$Z=0.5/0.5=1$。</p>
<p>(c) 三个独立时点若风险人数不变，方差 $3\times0.25=0.75$；并列情形 $v=0.6853<0.75$。并列使「一次抽 3 个」比「分三次各抽 1 个」更确定，超几何方差更小。忽略并列会高估信息量。</p>
</div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 17.2　$1/4$ 上界的证明与设计</div>
<p>(a) 证明无并列、单个失效时点 $v=r_A r_B/(r_A+r_B)^2\le1/4$。(b) 若 $\mathcal I_{\max}=40$、两组均衡、无并列，至少需要多少死亡？若 B 组只占风险人数的 $30\%$，需要多少？(c) 为什么实际所需死亡通常更多？</p>
<details><summary>展开答案</summary>
<div>
<p>(a) 令 $\pi=r_B/(r_A+r_B)$，则 $v=\pi(1-\pi)=1/4-(\pi-1/2)^2\le1/4$。</p>
<p>(b) 均衡：$d\approx4\times40=160$。$\pi=0.3$：$\pi(1-\pi)=0.21$，$d\approx40/0.21=190.5$，即约 191 个死亡。</p>
<p>(c) 并列、分层内不均衡、删失模式差异、非比例风险、协变量调整都会降低每个死亡的信息；此外设计信息量是目标，实际观察信息量有随机波动。</p>
</div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 17.3　典范相关结构</div>
<p>设 $\mathcal I_1=10,\mathcal I_2=25,\mathcal I_3=40$。求 $\operatorname{Corr}(Z_1,Z_2)$、$\operatorname{Corr}(Z_2,Z_3)$、$\operatorname{Corr}(Z_1,Z_3)$。若把 $Z_k$ 换成 $B(t_k)=\sqrt{\mathcal I_k/\mathcal I_3}\,Z_k$，证明 $B(t_1),B(t_2),B(t_3)$ 的增量独立。</p>
<details><summary>展开答案</summary>
<div>
<p>相关为 $\sqrt{\mathcal I_j/\mathcal I_k}$：$\sqrt{10/25}=0.632$，$\sqrt{25/40}=0.791$，$\sqrt{10/40}=0.5$。</p>
<p>$B(t_k)=S_k/\sqrt{\mathcal I_3}$，其中 $S_k=Z_k\sqrt{\mathcal I_k}$ 是得分统计量。典范分布等价于 $S_k$ 有独立增量，故 $B(t)$ 是标准布朗运动，增量独立。</p>
</div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 17.4　复算表 17.1 的第一个边界</div>
<p>取 $t_1=5.43/35.58=0.1526$，$\alpha=0.025$，$\rho=2$。求 $\Delta\alpha_1$ 与 $b_1$。再取 $\beta=0.2$、$\theta=0.5$，求 $\Delta\beta_1$ 与 $a_1$。</p>
<details><summary>展开答案</summary>
<div>
<p>$\Delta\alpha_1=0.025\times0.1526^2=0.000582$。$b_1=\Phi^{-1}(1-0.000582)=3.247$，书中 $3.25$。</p>
<p>$\Delta\beta_1=0.2\times0.1526^2=0.004658$。在 $\theta=0.5$ 下 $Z_1\sim N(0.5\sqrt{5.43},1)=N(1.165,1)$，$a_1=1.165+\Phi^{-1}(0.004658)=1.165-2.600=-1.435$，书中 $-1.44$。</p>
</div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 17.5　误差消耗与最终边界</div>
<p>(a) 用表 17.1 的 $t_k$ 计算累计 $\alpha$ 与 $\beta$ 消耗，列出每次增量。(b) 为什么最终 $a_5=b_5$？(c) 若第 5 次分析的信息量只有 $33.28$，为什么仍能在第 5 次消耗完全部 $\alpha$？</p>
<details><summary>展开答案</summary>
<div>
<p>(a) 累计 $\alpha$：$0.00058,0.00312,0.00880,0.01843,0.02500$；增量 $0.00058,0.00254,0.00568,0.00963,0.00657$。累计 $\beta$：$0.00466,0.02500,0.07040,0.14745,0.20000$；增量 $0.00466,0.02034,0.04540,0.07705,0.05255$。</p>
<p>(b) 单侧检验在最终分析必须把「接受」与「拒绝」分成两个互斥区域；若 $a_5<b_5$，中间会留下一个既不拒绝也不接受的区间。故 $a_5=b_5$。</p>
<p>(c) 误差消耗的定义允许在最终分析把剩余 $\alpha$ 全部花掉，无论信息量是否达到 $\mathcal I_{\max}$。这就是「欠量」处理：最终分析仍按计划执行，边界由剩余错误概率决定，代价是功效可能低于设计值。</p>
</div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 17.6　功效与 I 类错误</div>
<p>解释为什么表 17.1 的设计在 $\theta=0.5$ 处功效是 $0.789$ 而不是 $0.8$，以及为什么 I 类错误有 $0.025$ 与 $0.0237$ 两个数。若把无效边界改为约束性，哪个数会变？</p>
<details><summary>展开答案</summary>
<div>
<p>功效 $0.789$ 是「实际信息序列 $(5.43,\ldots,33.28)$、执行无效边界」下的数值。设计 $0.8$ 假设五次等距、最终 $\mathcal I=35.58$；实际信息量更低且不等距，故功效略低。</p>
<p>$0.025$ 是忽略无效边界（非约束性）时的 I 类错误；$0.0237$ 是执行无效边界时的 I 类错误。非约束性设计允许研究越过无效边界后继续，仍按 $0.025$ 控制；执行边界会提前停止一部分本可拒绝的路径，故 I 类错误更低。</p>
<p>改为约束性后，$0.025$ 不再成立；若越界继续，I 类错误会高于 $0.025$。$0.0237$ 是执行边界下的实际值。</p>
</div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 17.7　复算表 17.2 的第 2 个 RCI</div>
<p>已知 $\mathcal I_2=12.58$、$\hat\theta_2=-0.282$、$c_{12}(0.025)=2.782$、$c_{22}(0.2)=2.006$。按 (17.18) 计算 RCI，并与表中 $(-1.07,0.28)$ 比较。</p>
<details><summary>展开答案</summary>
<div>
<p>下端：$-0.282-2.782/\sqrt{12.58}=-0.282-0.784=-1.066$。上端：$-0.282+2.006/\sqrt{12.58}=-0.282+0.566=0.284$。即 $(-1.07,0.28)$。</p>
<p>注意两端用的临界值不同：下端来自 $\alpha=0.025$，上端来自 $\beta=0.2$。这不是对称区间，不能写成 $\hat\theta\pm c/\sqrt{\mathcal I}$。</p>
</div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 17.8　$77.5\%$ 还是 $77.75\%$？</div>
<p>原书 17.6.2 节一处写「$77.75\%$ RCI」，表 17.2 写「$77.5\%$」。哪个正确？若下端点覆盖概率 $0.975$、上端点 $0.8$，联合覆盖率是多少？</p>
<details><summary>展开答案</summary>
<div>
<p>$77.5\%$ 正确。联合覆盖率 $=0.975+0.8-1=0.775$。$77.75\%$ 是把 $0.775$ 多加了一个 $0.0025$，属于笔误。</p>
<p>注意这不是「$95\%$ CI」；它同时控制下尾 $2.5\%$ 与上尾 $20\%$，用于同时支持「拒绝 $H_0:\theta\le0$」与「接受 $H_0$ 当 $\theta=0.5$」两类决策。</p>
</div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 17.9　Cox 的信息量与 $Z$</div>
<p>表 17.4 第 1 次分析 $\hat\beta_1=-0.79$，SE $=0.49$。求 $\mathcal I_1$、$Z_1$，并与表中 $4.11$、$-1.60$ 比较。为什么 $1/\mathrm{SE}^2=4.16$ 与表中 $4.11$ 略有差异？</p>
<details><summary>展开答案</summary>
<div>
<p>$\mathcal I_1\approx1/0.49^2=4.164$，$Z_1=-0.79\times\sqrt{4.164}=-1.612$，表中 $-1.60$。用表中 $\mathcal I_1=4.11$，$Z=-0.79\times\sqrt{4.11}=-1.602$。</p>
<p>差异来自 SE 的舍入（0.49 可能是 0.493…）以及 Cox 方差估计的口径（观察信息 vs 约束信息）。在三位有效数字内一致。</p>
</div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 17.10　因子设计的线性组合</div>
<p>设 $\boldsymbol\beta=(\beta_1,\beta_2)^T$，$\mathcal I_k^{-1}=\begin{pmatrix}4&1\\1&9\end{pmatrix}$，$d=(1,-1)^T$。求 $d^T\beta$ 的信息量。若 $d=(1,0)^T$，信息量是多少？解释为什么联合估计会损失信息。</p>
<details><summary>展开答案</summary>
<div>
<p>$d^T\mathcal I^{-1}d=(1,-1)\begin{pmatrix}4&1\\1&9\end{pmatrix}\begin{pmatrix}1\\-1\end{pmatrix}=4-1-1+9=11$，故 $\mathcal I=1/11=0.0909$。</p>
<p>$d=(1,0)$：$d^T\mathcal I^{-1}d=4$，$\mathcal I=0.25$。对比单个系数，联合估计一个系数（边缘化另一个）通常比条件估计损失信息；若两个系数相关，对比的方差会更大。</p>
</div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 17.11　KM 方差</div>
<p>无删失、$n=100$、观察到 $S(\tau)=0.8$。求 Greenwood 方差与 $H_0:S(\tau)=0.8$ 下的受约束方差。若 $H_0:S(\tau)=0.6$，受约束方差是多少？</p>
<details><summary>展开答案</summary>
<div>
<p>Greenwood：$0.8\times0.2/100=0.0016$。受约束（$p_0=0.8$）：$0.8\times0.2/100=0.0016$。若 $p_0=0.6$：$0.6\times0.4/100=0.0024$。</p>
<p>无删失时受约束方差就是二项方差 $p_0(1-p_0)/n$；Greenwood 用观察到的 $\hat S$ 替代 $p_0$，在 $\hat S\ne p_0$ 时不是 $H_0$ 下的正确方差。</p>
</div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 17.12　分位数与生存概率</div>
<p>证明：若 $S(t)$ 严格递减，$H_0:t_p=t^*$ 等价于 $H_0:S(t^*)=p$。若 $p=0.5$、$\hat S(t)=0.5$ 在 $t=18$ 个月，$V(t)=0.0025$，$c=2.0$，求中位生存时间的 RCI。</p>
<details><summary>展开答案</summary>
<div>
<p>$t_p=\inf\{t:S(t)\ge p\}$。严格递减时 $S(t^*)=p$ 当且仅当 $t^*=t_p$，故两个原假设等价。</p>
<p>RCI 为 $\{t:|\hat S(t)-0.5|\le2.0\times\sqrt{0.0025}=0.1\}$，即 $\hat S(t)\in[0.4,0.6]$。把 $t$ 的上下限由 KM 曲线与 $0.4,0.6$ 的交点读出。</p>
</div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 17.13　延迟效应与加权</div>
<p>用图 17.5 的数据回答：(a) 延迟 0.5 年时，对数秩、FH(0,1)、Gehan 的功效各是多少？(b) 为什么 Gehan 在这个场景最差？(c) 延迟 1.5 年时，为什么 FH 也只有 0.148？这对设计有什么启示？</p>
<details><summary>展开答案</summary>
<div>
<p>(a) $0.738,0.922,0.325$。</p>
<p>(b) Gehan 权重 $r_A+r_B$ 在早期最大，而延迟 0.5 年时早期两组风险相同、无差异；它把无信息的事件放大，把晚期有差异的事件相对缩小。</p>
<p>(c) 延迟 1.5 年时，大部分事件在曲线分离前已经发生；晚期风险人数少，即使加权也无法凭空造出信息。设计应提前考虑延迟：延长随访、改用里程碑生存率、富集可能受益人群，或在方案中预指定 FH/MaxCombo 并相应增大样本量。</p>
</div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 17.14　事件驱动设计与欠量</div>
<p>某试验目标 $\mathcal I_{\max}=30$，两组均衡，预计入组期 3 年、随访 2 年，5 年内任一受试者失效概率 $\gamma=0.7$。求所需入组人数与目标死亡数。若实际 5 年时只观察到 100 个死亡，信息量约多少？应如何处理？</p>
<details><summary>展开答案</summary>
<div>
<p>目标死亡数 $d\approx4\times30=120$。入组人数 $n\approx4\mathcal I_{\max}/\gamma=120/0.7=171.4$，取 172（实际应再留余量）。</p>
<p>100 个死亡对应 $\mathcal I\approx100/4=25$，低于 30。若方案预先规定「最终分析消耗全部剩余 $\alpha$」，则在最终分析按实际信息量算边界，功效会低于设计值；也可推迟最终分析、继续随访以增加事件，但需注意日历时间与方案偏离。不能因为信息量不足就重复看数据、不花错误概率。</p>
</div>
</details>
</div>

## 英汉术语

| 中文 | English | 说明 |
|---|---|---|
| 生存时间 | survival time | 从入组/随机化到事件的时间 |
| 失效时间 | failure time | 同义，强调事件发生 |
| 删失 | censoring | 未观察到事件，只知道至少存活到某时 |
| 风险集 | risk set | 某时刻仍处于风险中的人 |
| 风险率 | hazard rate | $h(t)$，瞬时事件强度 |
| 生存函数 | survival function | $S(t)=\Pr(T>t)$ |
| 比例风险 | proportional hazards | $h_B(t)=\lambda h_A(t)$ |
| 风险比 | hazard ratio | $\lambda$，本章 $\theta=\log\lambda$ |
| 对数秩检验 | log-rank test | 基于超几何期望的秩检验 |
| 分层对数秩 | stratified log-rank | 各层内比较、共同风险比 |
| 得分统计量 | score statistic | 对数似然/偏似然的一阶导 |
| 偏似然 | partial likelihood | Cox 模型的无基线似然 |
| 信息矩阵 | information matrix | 负二阶导，逆为协方差 |
| 观察信息 | observed information | 在 $\hat\beta$ 处取值 |
| 约束方差 | constrained variance | 在 $H_0$ 约束下估计方差 |
| 重复置信区间 | repeated confidence interval (RCI) | 跨分析联合覆盖的区间序列 |
| 导出检验 | derived test | 由 RCI 是否包含 0/0.5 定义的检验 |
| 误差消耗 | error spending | 按信息分数分配 $\alpha,\beta$ |
| 非约束性无效边界 | non-binding futility boundary | 不执行也不破坏 I 类控制 |
| 约束性无效边界 | binding futility boundary | 执行边界是错误率定义的一部分 |
| 欠量 | under-running | 最终信息量低于目标 |
| 事件驱动 | event-driven | 按事件数/信息量触发分析 |
| 日历驱动 | calendar-driven | 按日期触发分析 |
| Kaplan–Meier 估计 | Kaplan–Meier estimator | 乘积极限估计 |
| Greenwood 公式 | Greenwood's formula | KM 方差估计 |
| 受约束方差 | constrained variance | Thomas–Grunkemeier 方差 |
| 分位数 | quantile | $t_p=\inf\{t:S(t)\ge p\}$ |
| 延迟效应 | delayed treatment effect | 曲线晚期分离 |
| 加权对数秩 | weighted log-rank | 如 Fleming–Harrington |
| 最大组合检验 | MaxCombo | 多个加权统计量的最大值 |
| 意向治疗 | intention-to-treat (ITT) | 按随机组分析 |
| 生物学疗效 | biologic efficacy | 若无切换本应看到的效应 |
| RPSFT | rank preserving structural failure time | 治疗切换的模型方法 |

## 易错点

- **把生存率当成固定时间点的二项比例。** 有删失时，简单比例有偏；必须用 KM。
- **用人数而不是事件数估信息量。** 生存试验的信息由死亡数驱动；入组很多人但事件少，信息仍然不足。
- **忘记并列修正。** 并列时 $v$ 不是 $d\times1/4$；忽略并列会高估信息、低估样本量。
- **把 $d/4$ 当成精确值。** 它只在两组均衡、无并列、比例风险下近似成立；分层、失衡、删失都会降低。
- **在最终分析让 $a_K<b_K$。** 单侧检验最终必须 $a_K=b_K$，否则留下「既不拒绝也不接受」的区间。
- **把非约束性无效边界的 $0.025$ 与约束性的 $0.0237$ 混用。** 两个数对应两种执行方式；报告时要说明。
- **把 $77.5\%$ RCI 当成 $95\%$ CI。** 它由 $97.5\%$ 下序列与 $80\%$ 上序列组合，覆盖率是 $77.5\%$。
- **用 $77.75\%$。** 正确值是 $0.975+0.8-1=0.775$。
- **用 (17.16) 的 $d/4$ 近似做正式 RCI。** 口咽癌例子中 $\mathcal I_k$ 与 $d_k/4$ 差得不少；$\theta$ 远离 0 或删失不同时更不可靠。
- **把 Cox 调整后的 $Z$ 与对数秩的 $Z$ 直接比较大小。** 两者的估计目标与信息量不同；Cox 调整后信息通常更低。
- **用约束方差时忘记 $\eta_k$ 的符号与范围。** $\eta_k$ 可为负，但必须保证 $r_{i,k}+\eta_k-\Delta_{i,k}>0$；否则方差无定义。
- **把分位数检验的 $\tau$ 事后选择。** 看了数据再选「分离最明显」的时间点会膨胀 I 类错误。
- **在延迟效应下仍只用标准对数秩。** 功效可能大幅下降；应在方案中预指定 FH/MaxCombo 或改用里程碑终点。
- **把 Gehan 权重直接塞进标准误差消耗边界。** Slud–Wei 指出错时进入下典范分布可能不成立。
- **把 RPSFT 的估计当成有效估计。** 它不一定渐近有效，逐次统计量可能不服从典范分布；边界需要额外校准。
- **把「信息量达到 $\mathcal I_{\max}$」当成必然。** 生存试验常欠量；方案要预先规定最终分析如何处理剩余错误。
- **在分层很多、每层事件很少时仍用渐近方差。** 超几何方差与正态近似都可能不稳；考虑合并层或精确方法。
- **把生存概率的 RCI 与风险比的 RCI 混用。** 前者 $\theta=S(\tau)$，后者 $\theta=\log\lambda$；尺度和解释都不同。

## 原书与译本问题记录

1. **译本页首元信息（PDF 347）**：标「原书第 347–364 页」是 PDF 物理页；印刷页应为 322–339。全书偏移 $+25$。
2. **§17.6.2（印刷页 331）**：英文与中文都写「$Z_5$ is less than the target of 35.58」「$Z_5$ 低于目标值 35.58」。$35.58$ 是信息量 $\mathcal I_{\max}$，不是 $Z$；应读作「$\mathcal I_5$ 低于目标值 35.58」。
3. **§17.6.2 与表 17.2（印刷页 332）**：正文一处写「$77.75\%$ RCI」，表题与另一处写「$77.5\%$」。由 $97.5\%$ 下序列与 $80\%$ 上序列组合，覆盖率应为 $0.775$，故 $77.5\%$ 正确，$77.75\%$ 是笔误。
4. **§17.6.3（印刷页 332）**：正文说「只要最终 RCI 宽度至多 $0.5$」，但表 17.2 最终区间 $(-0.51,0.01)$ 宽度为 $0.52$。该条件未被满足，原书仍报告约束性 I 类 $0.0237$、II 类 $0.211$；说明「宽度至多 $0.5$」是充分条件而非必要条件，或数值有舍入。
5. **§17.6.3（印刷页 334）**：写 $Z_k=\beta_1^{(k)}\sqrt{\mathcal I_k}$，漏了 $\hat{}$；应为 $\hat\beta_1^{(k)}\sqrt{\mathcal I_k}$。这与表 17.4 的 $Z_k$ 定义不一致（表中用估计值）。
6. **§17.7（印刷页 335）**：失效时刻先用 $t_{1,k}<\cdots$，随后风险人数与失效数定义又用 $\tau_{i,k}$；英文与中文都混用 $t$ 与 $\tau$。讲义统一用 $t_{i,k}$ 表示失效时刻，$\tau$ 只用于指定的里程碑时间。
7. **§17.7（印刷页 335）**：正文先说「$\tau$ 年的生存率」，后又说「随访不足 $T$ 年」「$T$ 年的固定时段」，$\tau$ 与 $T$ 混用。讲义统一用 $\tau$。
8. **表 17.4 与表 17.3（印刷页 334–335）**：表 17.4 的 $\mathcal I_1=4.11$，而 $1/0.49^2=4.16$；表 17.4 的 $\mathcal I_2=10.89$，$1/0.30^2=11.11$。差异来自标准误舍入与方差估计口径，不影响方法结论；讲义在复现记录中列出。
9. **表 17.1 的 $a_5,b_5$（印刷页 331）**：两者都印 $2.09$，正确；复算 $2.088$，舍入一致。这不是错误，列在此处是为了说明最终边界必须重合。

## 复现记录

R 脚本 `code/chapter-17.R`，R 4.6.0，使用 `mvtnorm` 1.4.1 与 `survival`，实际运行约 $4$ 秒。主要输出：

- 设计：$\mathcal I_{f,1}=31.3955$，$R_{NBF}=1.133$，$\mathcal I_{\max}=35.58$，目标死亡数约 $142$。
- 表 17.1 边界：$a=(-1.435,-0.232,0.750,1.638,2.088)$，$b=(3.247,2.782,2.461,2.201,2.088)$；与书中 $-1.44,-0.23,0.75,1.64,2.09$ 及 $3.25,2.78,2.46,2.20,2.09$ 一致。
- 运行特性：$\theta=0.5$ 处功效 $0.7892$（书 $0.789$）；I 类错误约束性 $0.0237$（书 $0.0237$），非约束性 $0.0250$（书 $0.025$）。
- 等距设计校验：$\mathcal I_{\max}=35.58$、$K=5$ 时边界 $a=(-1.075,-0.023,0.758,1.429,2.114)$、$b=(3.090,2.714,2.473,2.280,2.114)$，功效 $0.8000$。
- 表 17.2：五个 RCI 逐格为 $(-1.84,0.67)$、$(-1.07,0.28)$、$(-0.80,0.07)$、$(-0.53,0.07)$、$(-0.51,0.01)$，与书一致。
- 表 17.4：$1/\mathrm{SE}^2=4.16,11.11,18.90,27.70,30.86$；RCI 为 $(-2.47,0.58)$、$(-1.00,0.51)$、$(-0.65,0.30)$、$(-0.39,0.27)$、$(-0.36,0.17)$，与书一致。宽度 $2.51,1.35,0.87,0.60,0.52$（书正文说最终约 $0.53$）。
- 原始数据校验：自写对数秩与 `survival::survdiff` 在构造数据上 $Z=2.02882$、$\mathcal I=24.17701$，最大绝对差 $3.55\times10^{-15}$。
- 序贯模拟（300 次，$n=160$）：平均信息 $12.05,25.37,31.65,34.15,35.09$；$Z$ 均值 $1.82,2.63,2.90,3.03,3.07$，与 $\theta\sqrt{\mathcal I}$ 的 $1.77,2.57,2.87,2.99,3.03$ 接近；$Z$ 标准差 $0.997$–$1.047$；相关矩阵与 $\sqrt{\mathcal I_j/\mathcal I_k}$ 的最大绝对差 $0.023$。
- KM 方差：无删失 $n=200$、$\hat S=0.675$ 时 Greenwood $0.001097$、受约束（$p_0=0.7$）$0.001050$、二项 $0.001050$；有删失样本 $\hat S(1)=0.4067$ 时 Greenwood $0.001609$、受约束（$p_0=0.45$）$0.001650$。
- 延迟效应模拟（400 次，每组 200 人）：延迟 $0,0.5,1,1.5$ 年时，对数秩功效 $1.000,0.738,0.270,0.085$，FH(0,1) $0.993,0.922,0.525,0.148$，Gehan $0.995,0.325,0.088,0.050$。

**未做**：口咽癌原始受试者级数据的重建与逐行复算。原书数据来自 Kalbfleisch & Prentice (2002) 附录 A.II，本教程没有该数据文件；表 17.1、17.2、17.4 的复算是**以书中给出的 $Z_k$、$\mathcal I_k$、$\hat\beta_1$、SE 为条件**，验证边界、RCI 与运行特性，不是从原始生存时间重算 $Z_k$。讲义中凡标「书」的数值均取自原书表格或正文。

## 复习清单

- [ ] 能解释生存终点相对二元终点的信息优势，以及删失为什么使简单比例有偏。
- [ ] 能写出带并列的对数秩 $Z_k$ (17.1) 与 $\mathcal I_k$ (17.2)，并说明 $e,v$ 的来源。
- [ ] 能证明无并列单个失效时点 $v\le1/4$，并解释 $d/4$ 近似的条件。
- [ ] 能由典范分布写出 $\hat\theta_k=Z_k/\sqrt{\mathcal I_k}$，并说明它何时不可靠。
- [ ] 能写出分层对数秩 (17.3)–(17.4)，说明分层的前提与代价。
- [ ] 能写出 Cox 偏似然 (17.6)、得分方程 (17.7)、信息矩阵，以及治疗效应的 $v_k$ (17.9)。
- [ ] 能解释为什么 Cox 调整会同时改变 $Z$ 路径与信息量。
- [ ] 能写出三种风险比 RCI：(17.11)/(17.14)、(17.15)、(17.16)，并说明 (17.16) 的适用边界。
- [ ] 能复算表 17.1 的第一个边界与表 17.2 的第二个 RCI。
- [ ] 能解释 $0.789$ 功效、$0.025$ 与 $0.0237$ 两个 I 类错误。
- [ ] 能说明非约束性与约束性无效边界的区别，以及「越界继续」的后果。
- [ ] 能解释导出检验与 RCI 序列的关系，以及最终宽度 $0.52$ 与 $0.5$ 的矛盾。
- [ ] 能写出 KM、Greenwood 方差、受约束方差，并说明无删失时的化简。
- [ ] 能构造生存概率的检验 (17.21) 与 RCI (17.22)。
- [ ] 能说明分位数检验与生存概率检验的等价性，并写出分位数 RCI (17.24)。
- [ ] 能解释延迟效应为什么破坏比例风险，以及 FH、Gehan、MaxCombo 的差别。
- [ ] 能读懂图 17.5 的三条功效曲线，并说明设计层面的补救。
- [ ] 能说明治疗切换下 ITT 与生物学疗效的区别，以及 RPSFT 的局限。
- [ ] 能设计一个事件驱动的生存试验：目标信息、死亡数、入组数、分析时点、边界类型。
- [ ] 能识别欠量、延迟效应、分层过细、方差口径错误四类常见问题。

> **下一讲**：[第 18 章　滋扰参数：内部预试验、样本量重新估计与信息监查](18-nuisance-parameters.html) —— 从「信息量已知」走向「方差未知、样本量可改」，看内部预试验与盲态重估如何在不破坏错误率的前提下处理滋扰参数。
