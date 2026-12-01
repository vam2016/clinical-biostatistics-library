# 第 6 章　多重填补

> 本章作者：Bohdana Ratitch。原书印刷页 185–256（PDF 物理页 217–288），72 页。
>
> 前五讲反复出现「用 MI 实现」「匹配 MI 校准」这类说法，但一直没把 MI 本身拆开。这一讲补上：**三步流程（填补、分析、合并）各自的自由度在哪**、**填补模型与分析模型为什么可以不同**、**单调与非单调如何由变量次序决定**、**Rubin 规则在 M 小时为什么会低估方差**、**分类结局的合并为什么需要先做正态化变换**。

## 学习目标

读完这一讲，你应该能够：

1. 说明 MI 与单一填补（LOCF、BOCF）的根本差别，并指出后者错在哪里；
2. 说明 MI 与极大似然（MMRM）的两点差别：显式填补、参数的后验抽样；
3. 复述「适当填补」（proper imputation）的三条原则，并解释第三条为什么要求填补模型至少与分析模型一样复杂；
4. 写出三步流程，并说明每一步「依赖什么、不依赖什么」；
5. 判断一个数据集是单调还是非单调，并说明这个属性为什么是**整个数据集**的属性；
6. 解释变量次序如何凭空把单调变成非单调（TST 与 MSS 的例子）；
7. 区分序贯单变量（单调）与联合多变量（MCMC）两种策略，说明各自的适用条件；
8. 写出回归填补的两步：先抽 $\sigma^{(m)}$ 再抽 $\beta^{(m)}$，最后加 $z_i\sigma^{(m)}$；
9. 说明 MCMC 的 I 步与 P 步，以及为什么收敛是「收敛到一个分布」而非一个点；
10. 复述 Rubin 的四个合并公式（$\bar Q$、$W$、$B$、$T$），并手算出 $\nu_M$ 与 $\lambda$；
11. 说明 Barnard–Rubin 调整自由度解决的是什么问题；
12. 计算 RE $=(1+\lambda/M)^{-1}$，并解释为什么 Graham 等人建议 $M$ 取 20–100；
13. 解释分类结局合并前为什么必须做 Fisher $z$、Wilson–Hilferty 或对数变换；
14. 说明填补模型里该放什么变量（缺失的预测因子、附带变量、交互项），以及检验的局限；
15. 复述 MI 的 SAP 必须预先规定的十项内容。

## 先修检查

| 概念 | 在哪讲过 | 一句话回顾 |
|---|---|---|
| MAR / MNAR | 第 1 讲 1.1.3 | 缺失是否依赖未观测的结局。 |
| 偏倚方向 | 第 3 讲 3.6 | 由「轨迹 × 谁退出更多」共同决定。 |
| LOCF / BOCF | 第 2 讲 | 单一填补，把填补值当真实观测。 |
| MMRM | 第 5 讲 | 极大似然，不填补，用协方差借信息。 |
| 后验分布 | 一般统计训练 | 先验 × 似然，归一化。本章会重述。 |

本章会用到较多符号。原书 6.1.6 节的约定是：$\mathbf{X}=(X_1,\dots,X_S)$ 为所有受试者都观测到的变量（基线、人口学），$\mathbf{Y}=(Y_1,\dots,Y_J)$ 为基线后各访视的主要结局，其中任何一个都可能缺失。

---

## 6.1 三重对照：MI 到底新在哪

### 6.1.1 与单一填补的差别

原书把靶子立得很清楚：

> 单一填补方法为导出填补值确立一条规则，多半是确定性的规则……然后在分析中把这一填补值与真实观测值同等对待。在分析阶段并不区分观测数据与填补数据，因此填补值只不过是不确定的猜测这一事实，在统计推断中没有得到考虑。

这句话里有两个动作，要分开看：

**动作一：填一个值。** 这本身不是罪过。BOCF 在症状性治疗试验里，临床上可能是合理的——停药后症状回到基线，这不是瞎猜。

**动作二：把这个值当成真实观测。** 这才是问题。标准误按 $n$ 个真实观测算，但其中一部分是猜的。结果是**标准误被人为压小**，Ⅰ 类错误率膨胀。

原书举的例子值得记住：用每位受试者的基线值填补基线后缺失，再当作真实的基线后评估来分析。这在数学上等于宣称「所有退出者的疗效都归零，而且我们对此确信不疑」。

MI 的解法不是「猜得更准」，而是**把「猜」这件事本身的不确定性也建模**。

### 6.1.2 与极大似然（MMRM）的差别

两者在缺失机制假定上属于**同一类**：都假定 MAR。差别有两点，原书列得很干脆：

| 维度 | MMRM | MI |
|---|---|---|
| 是否显式填补 | 否，直接用似然 | 是，生成 $M$ 份完整数据 |
| 参数如何用 | 一组极大似然估计 $\hat\theta$ | 从后验分布抽 $M$ 组 $\theta^{(m)}$ |
| 附带变量 | 必须进分析模型 | 可只进填补模型 |
| 输出 | 一个模型、一组结果 | $M$ 组结果，再合并 |

**第二点是最容易低估的。** MMRM 只有一个模型，所以「为了满足 MAR 而必须纳入的变量」和「为了估计治疗效应而想纳入的变量」必须是同一组。如果一个变量只与缺失机制有关、与结局无关（比如「研究中心是否在疫情期间关闭」），把它放进 MMRM 的分析模型会**稀释**治疗效应估计。

MI 把这两件事拆开了：填补模型可以很宽（把一切与缺失有关的变量都放进去），分析模型可以很窄（只放方案规定的那些）。这是 MI 相对于 MMRM 的**结构性优势**，也是第 7 章所有 MNAR 敏感性分析的技术基础。

### 6.1.3 「适当填补」的三条原则

原书引 Rubin (1987, pp. 126–127)：

> （a）依照贝叶斯范式，把填补作为……缺失值的贝叶斯后验分布的重复抽样来抽取，或从该后验分布的一个近似中抽取，而这一近似须纳入适当的**填补间变异性**。
>
> （b）选择与所设想的应答机制相适应的无应答模型。
>
> （c）选择与可能用到的完整数据统计量相适应的数据模型。

第 (a) 条是技术性的，落地成两步：

1. 从参数的后验分布抽一组 $\theta^{(m)}$；
2. 用 $P_{imp}(\mathbf{Y}\mid\mathbf{X},\theta^{(m)})$ 为缺失值抽预测。

第 (c) 条常被误读。它的意思是：**填补模型必须能保住分析模型要用的那些关系**。原书给的例子很具体：若 $X_1$ 与 $Y_1$ 相关，但 $X_1$ 没进填补模型，那么填补之后 $X_1$ 与 $Y_1$ 的相关会被**稀释向零**，分析模型估出的相关就有偏。

由此得到一条实用的判据：

> **在 MAR 下，填补模型至少要与分析模型一样复杂。** 可以多，不能少。

注意这句话的限定词「在 MAR 下」。第 7 章会看到，MNAR 分析里我们**故意**要稀释某些关系——那时这条判据就不适用了。

### 交互演示：填补间方差从哪里来

```html
<div class="viz" data-viz>
  <div class="viz-head">
    <p class="viz-title">演示 6.1　填补间方差 $B$ 与合并标准误</p>
    <p class="viz-sub">同一个填补模型，换随机种子重复运行，得到 $M$ 组估计。$B$ 是这些估计的离散程度，$W$ 是各组内标准误的均值。<b>教学构造</b>：数据由本页脚本按 Rubin 规则合成，用于展示 $B$ 随 $M$ 的变化，不是原书数据。</p>
  </div>
  <div class="viz-body">
    <div class="viz-controls">
      <div class="ctl">
        <label for="p61-m">填补次数 $M$ <output id="p61-m-out">5</output></label>
        <input type="range" id="p61-m" min="2" max="100" step="1" value="5">
      </div>
      <div class="ctl">
        <label for="p61-sig">真实填补间标准差 <output id="p61-sig-out">1.20</output></label>
        <input type="range" id="p61-sig" min="0" max="3" step="0.05" value="1.2">
      </div>
    </div>
    <div id="fig-rubin"></div>
    <div id="ci-rubin"></div>
    <div class="viz-readout prose" id="read-rubin"></div>
    <div class="viz-legend">
      <span class="item"><span class="swatch" style="background:var(--series-1)"></span>各次填补的估计 $\hat Q^{(m)}$（上图）</span>
      <span class="item"><span class="swatch" style="background:var(--series-2)"></span>合并估计 $\bar Q$ 与 95% CI（下图，横轴）</span>
    </div>
  </div>
</div>
<script>
(function () {
  function init() {
    var host = document.getElementById("fig-rubin");
    var ciHost = document.getElementById("ci-rubin");
    if (!host || !ciHost || !window.MD) return;
    var mEl = document.getElementById("p61-m");
    var sEl = document.getElementById("p61-sig");
    var mOut = document.getElementById("p61-m-out");
    var sOut = document.getElementById("p61-sig-out");
    var read = document.getElementById("read-rubin");

    // 固定的「真实」参数与组内方差（教学构造，量级取自原书表 6.2）
    var QTRUE = 18.7, WTRUE = 41.2;

    function draw() {
      var M = +mEl.value, sig = +sEl.value;
      mOut.textContent = M;
      sOut.textContent = sig.toFixed(2);

      var rng = window.MD.mulberry32(2024 + M * 17);
      var q = [], u = [];
      for (var i = 0; i < M; i++) {
        q.push(QTRUE + sig * window.MD.rnorm(rng));
        u.push(WTRUE * (1 + 0.05 * window.MD.rnorm(rng)));
      }
      var res = window.MD.rubin(q, u);

      // 上图：各次填补的估计。纵轴只包住点本身，才看得出 B
      var qlo = Math.min.apply(null, q), qhi = Math.max.apply(null, q);
      var padQ = Math.max(0.6, (qhi - qlo) * 0.35);
      var c1 = new window.MD.Chart(host, {
        height: 210,
        yDomain: [qlo - padQ, qhi + padQ],
        xDomain: [0.5, M + 0.5],
        xLabel: "填补编号 m",
        yLabel: "各次估计",
        xTicks: Math.min(M, 8),
        yTicks: 3,
        yFormat: function (v) { return v.toFixed(1); },
        xFormat: function (v) { return v.toFixed(0); }
      });
      var xs = [], ys = [];
      for (var k = 0; k < M; k++) { xs.push(k + 1); ys.push(q[k]); }
      c1.setScales(xs, ys);
      c1.axes();
      c1.hline(QTRUE, { color: "var(--ink-3)", dash: "2 5", label: null });
      c1.line([[0.5, res.qbar], [M + 0.5, res.qbar]], { color: "var(--series-2)", width: 1.6 });
      c1.dots(xs.map(function (x, i) { return [x, q[i]]; }),
              { color: "var(--series-1)", r: M > 40 ? 2.4 : 4 });

      // 下图：合并后的 95% CI，横置成一把标尺。
      // 注意纵轴与上图不同：这里 x 轴才是估计值尺度。
      var lo = res.lo - 2, hi = res.hi + 2;
      var c2 = new window.MD.Chart(ciHost, {
        height: 130,
        xDomain: [lo, hi],
        yDomain: [0, 1],
        xLabel: "合并估计与 95% CI（分钟）",
        yLabel: "",
        xTickValues: [res.lo, res.qbar, res.hi],
        xFormat: function (v) { return v.toFixed(1); },
        yTickValues: []
      });
      c2.setScales([lo, hi], [0, 1]);
      c2.axes();
      c2.hline(0.5, { color: "var(--ink-3)", dash: "2 6", label: null });
      c2.errorBar(res.qbar, res.lo, res.hi, 0.5, { color: "var(--series-2)", cap: 10, size: 5 });
      c2.label(res.qbar, 0.5, "合并 " + res.qbar.toFixed(2) + "（SE " + res.se.toFixed(2) + "）",
               { anchor: "middle", dy: -16, color: "var(--ink-2)" });

      var relB = (1 + 1 / M) * res.B / res.T * 100;
      var msg = "M = <b>" + M + "</b>：组内方差均值 W = <b>" + res.Ubar.toFixed(2) +
        "</b>，填补间方差 B = <b>" + res.B.toFixed(2) +
        "</b>，合并方差 T = <b>" + res.T.toFixed(2) + "</b>，SE = <b>" + res.se.toFixed(2) +
        "</b>。方差中来自「填补间」的比例是 <b>" + relB.toFixed(1) + "%</b>。";
      var span = qhi - qlo;
      msg += "<br><b>两图的纵轴尺度不同</b>：上图只包住各次估计（跨度" +
        (span < 0.05 ? "为零——五个点重合" : "约 " + span.toFixed(1) + " 分钟") +
        "），下图是 95% CI（宽约 " + (res.hi - res.lo).toFixed(1) +
        " 分钟）。填补间的不确定性 B 只有几个单位，而 CI 有十几个单位——这正是小 M 时容易觉得「估计很稳」的视觉来源。";
      msg += "<br>把真实填补间标准差拖到 0：所有点落在同一条线上，B = 0，此时 MI 退化成单一填补——<b>合并 SE 只剩 W，不确定性被抹掉</b>。";
      if (M <= 5) {
        msg += "<br>M = " + M + " 时 B 本身只由 " + (M - 1) + " 个自由度估出来，<b>B 自己的抽样误差很大</b>；这正是小 M 的方差被低估的来源。";
      } else if (M >= 50) {
        msg += "<br>M = " + M + " 时 B 已经估得很稳，再增加 M 对点估计几乎没影响——但注意，<b>B 稳定 ≠ 单次运行的结果稳定</b>，见演示 6.3。";
      }
      read.innerHTML = msg;
    }

    mEl.addEventListener("input", draw);
    sEl.addEventListener("input", draw);
    draw();
  }
  (window.__viz = window.__viz || []).push(init);
})();
</script>
```

### 6.1.4 三步流程，以及每一步「不依赖什么」

原书把 MI 拆成三步，并且反复强调一件事：**三步之间是解耦的**。

1. **填补**：用 $M$ 组不同的值填缺失，得到 $M$ 个完整数据集；
2. **分析**：对每一个数据集，用「倘若数据完整时本会选用的那种方法」分析；
3. **合并**：把 $M$ 组结果合成一组。

解耦的具体含义：

| 步骤 | 依赖 | **不依赖** |
|---|---|---|
| 填补 | 缺失模式、变量类型、缺失机制假定 | 分析模型的具体形式 |
| 分析 | 研究目标 | **填补方法** |
| 合并 | 估计量近似正态 | **填补方法**、分析方法 |

这个性质有一个直接用途：做敏感性分析时，**只改第一步**。分析模型与合并规则保持不变，结果的差异就干净地归因于缺失机制假定。第 7 章整章都建立在这个性质上。

SAS 里三步分别对应 `PROC MI`、任意分析程序（`PROC MIXED`、`PROC LOGISTIC` 等）、`PROC MIANALYZE`。R 里对应 `mice()`、`with()`、`pool()`。

### 6.1.5 填补模型与分析模型

这是全章最实用的一节。原书设了一个问句：

> 如果我们为保证填补的质量而把这类变量纳入填补模型，那么在用于分析填补数据的分析模型中……我们是否就必须考虑这些变量？

答案是否定的。填补模型（imputation model）与分析模型（substantive model，实质模型）可以不同，差异可以体现在变量集合、函数形式、交互项等各方面。

原书给的例子：一个次要终点可能既影响受试者是否继续治疗，又与主要终点的未来轨迹高度相关。数据完整时它不该进主要分析模型；但它应当进填补模型。

但「可以不同」不等于「随便不同」。有一条硬约束：

> 填补模型至少要与分析模型一样复杂。

理由是 6.1.3 节的第 (c) 条：如果分析模型里有治疗 × 访视交互，填补模型里却没有治疗与访视结局的交互，那么填补出来的数据里这个交互被稀释，分析时自然估不出它。

这条约束的**操作含义**是：写 SAP 时，先定分析模型，再**逐项检查填补模型是否覆盖了分析模型的每一项**，包括交互项。

### 交互演示：单调与非单调由变量次序决定

```html
<div class="viz" data-viz>
  <div class="viz-head">
    <p class="viz-title">演示 6.2　同一份数据，换个变量次序就从单调变非单调</p>
    <p class="viz-sub">失眠症示例的 TST 与 MSS（n = 640）。七行缺失模式与各组人数<b>逐行取自原书 SAS 输出 6.1–6.4</b>（印刷页 193–195）；原书未公开受试者级记录，这里按报告的模式与百分比还原。</p>
  </div>
  <div class="viz-body">
    <div class="viz-controls">
      <div class="ctl">
        <label for="p62-order">变量排列方式</label>
        <select id="p62-order">
          <option value="tst">仅 TST：tst_0 … tst_5</option>
          <option value="block">TST 全部在前，MSS 全部在后</option>
          <option value="chrono">按访视成组：tst_0, mss_0, tst_1, mss_1 …</option>
          <option value="swap">每组内 MSS 在前：mss_0, tst_0, mss_1, tst_1 …</option>
        </select>
      </div>
    </div>
    <div id="fig-pattern"></div>
    <div class="viz-readout prose" id="read-pattern"></div>
  </div>
</div>
<script>
(function () {
  function init() {
    var host = document.getElementById("fig-pattern");
    if (!host) return;
    var sel = document.getElementById("p62-order");
    var read = document.getElementById("read-pattern");

    // 原书 SAS 输出 6.1–6.4 的七种缺失模式。0 = 观测（X），1 = 缺失（.）。
    // 人数由百分比 × 640 还原：520 / 24 / 33 / 1 / 23 / 34 / 5 = 640，
    // 逐行对应 81.25 / 3.75 / 5.16 / 0.16 / 3.59 / 5.31 / 0.78。
    // 只取 TST 时这七行合并成五种模式，正好复现输出 6.1 的
    // 81.25 / 3.75 / 5.31 / 3.59 / 6.09。
    // 注意第 4 行（仅 1 人）：TST 观测到第 3 次访视、MSS 只到第 2 次访视。
    var NTOT = 640;
    var cases = [
      { n: 520, tst: [0,0,0,0,0,0], mss: [0,0,0,0,0,0] },
      { n:  24, tst: [0,0,0,0,0,1], mss: [0,0,0,0,0,1] },
      { n:  33, tst: [0,0,0,0,1,1], mss: [0,0,0,0,1,1] },
      { n:   1, tst: [0,0,0,0,1,1], mss: [0,0,0,1,1,1] },
      { n:  23, tst: [0,0,0,1,1,1], mss: [0,0,0,1,1,1] },
      { n:  34, tst: [0,0,1,1,1,1], mss: [0,0,1,1,1,1] },
      { n:   5, tst: [0,0,1,1,1,1], mss: [0,1,1,1,1,1] }
    ];

    function orderVars(mode) {
      var v = [], j;
      if (mode === "tst") {
        for (j = 0; j <= 5; j++) v.push(["tst", j]);
      } else if (mode === "block") {
        for (j = 0; j <= 5; j++) v.push(["tst", j]);
        for (j = 0; j <= 5; j++) v.push(["mss", j]);
      } else if (mode === "chrono") {
        for (j = 0; j <= 5; j++) { v.push(["tst", j]); v.push(["mss", j]); }
      } else {
        for (j = 0; j <= 5; j++) { v.push(["mss", j]); v.push(["tst", j]); }
      }
      return v;
    }

    // 只看 TST 时，七种模式合并成五种（原书输出 6.1）
    function collapse(rows) {
      var out = [], map = {};
      rows.forEach(function (cs) {
        var key = cs.tst.join("");
        if (map[key] === undefined) { map[key] = out.length; out.push({ n: 0, tst: cs.tst, mss: cs.mss }); }
        out[map[key]].n += cs.n;
      });
      return out;
    }

    // 一行是否单调：一旦出现缺失，其后不得再有观测
    function rowMono(cells) {
      var seen = false;
      for (var k = 0; k < cells.length; k++) {
        if (cells[k]) seen = true;
        else if (seen) return false;
      }
      return true;
    }

    function draw() {
      var mode = sel.value;
      var vars = orderVars(mode);
      var base = (mode === "tst") ? collapse(cases) : cases;
      var rows = base.map(function (cs) {
        var cells = vars.map(function (vv) { return cs[vv[0]][vv[1]]; });
        return { n: cs.n, cells: cells, bad: !rowMono(cells) };
      });
      var mono = rows.every(function (r) { return !r.bad; });
      var nbad = rows.filter(function (r) { return r.bad; }).length;

      var cw = 26, rh = 25, padL = 120, padT = 52;
      var W = padL + vars.length * cw + 18;
      var H = padT + rows.length * rh + 40;
      var s = '<svg viewBox="0 0 ' + W + ' ' + H + '" style="width:100%;height:auto;max-width:' + W + 'px">';

      // 表头（水平，标签很短，不需要旋转）
      vars.forEach(function (vv, k) {
        var x = padL + k * cw + cw / 2;
        var lab = (vv[0] === "tst" ? "T" : "M") + vv[1];
        s += '<text x="' + x + '" y="' + (padT - 8) + '" text-anchor="middle" fill="var(--ink-3)" font-size="9.5">' + lab + "</text>";
      });
      s += '<text x="8" y="' + (padT - 8) + '" fill="var(--ink-3)" font-size="9.5">模式（例数 · 占比）</text>';

      rows.forEach(function (r, i) {
        var y = padT + i * rh;
        var lab = r.n + " 例 · " + (r.n / NTOT * 100).toFixed(2) + "%";
        s += '<text x="' + (padL - 10) + '" y="' + (y + 16) + '" text-anchor="end" fill="' +
             (r.bad ? "var(--series-4)" : "var(--ink-3)") + '" font-size="10" font-weight="' + (r.bad ? "600" : "400") + '">' + lab + "</text>";
        r.cells.forEach(function (v, k) {
          var x = padL + k * cw;
          var fill = v ? "var(--series-4)" : "var(--series-1)";
          s += '<rect x="' + (x + 2) + '" y="' + (y + 3) + '" width="' + (cw - 4) + '" height="' + (rh - 6) +
               '" rx="3" fill="' + fill + '" opacity="' + (v ? 0.85 : 0.26) + '"/>';
          s += '<text x="' + (x + cw / 2) + '" y="' + (y + 16) + '" text-anchor="middle" fill="var(--ink)" font-size="10">' +
               (v ? "·" : "X") + "</text>";
        });
        // 破坏单调的那一行加左侧标记
        if (r.bad) {
          s += '<rect x="' + (padL - 3) + '" y="' + (y + 3) + '" width="' + (vars.length * cw - 2) + '" height="' + (rh - 6) +
               '" rx="3" fill="none" stroke="var(--series-4)" stroke-width="1.4" opacity="0.75"/>';
        }
      });

      s += '<text x="' + padL + '" y="' + (H - 14) + '" fill="' + (mono ? "var(--series-1)" : "var(--series-4)") +
           '" font-size="11.5" font-weight="650">整体判定：' + (mono ? "单调" : "非单调") +
           (mono ? "" : "（" + nbad + " / " + rows.length + " 种模式破坏单调）") + "</text>";
      s += "</svg>";
      host.innerHTML = s;

      var names = {
        tst: "只看 TST：七种模式合并成<b>五种</b>，缺失全部落在末尾，是<b>单调</b>。这就是原书 SAS 输出 6.1 的五行（81.25 / 3.75 / 5.31 / 3.59 / 6.09）。注意 5.31% 与 6.09% 各由两行合并而来（34 = 33+1，39 = 34+5）。",
        block: "TST 全部在前、MSS 全部在后：<b>六种模式</b>都出现「中间缺失」——只要某人 TST 比 MSS 早停一次，缺失就插到记录中间。整个数据集<b>非单调</b>。这是原书 SAS 输出 6.2。",
        chrono: "按访视成组（tst_0, mss_0, tst_1, mss_1 …）：缺失回到末尾，<b>七种模式全部单调</b>。这是原书 SAS 输出 6.3，也是唯一同时满足「保时间顺序」与「保单调」的排法。",
        swap: "每组内 MSS 在前：<b>两种模式</b>破坏单调——第 7 行（5 例，TST 有而第 1 次访视的 MSS 无）与第 4 行（1 例，TST 观测到第 3 次访视而 MSS 只到第 2 次访视）。原书正文只点名了第 7 行，但第 4 行同样破坏——0.16% 就是 640 人里的那 1 个人。这是原书 SAS 输出 6.4。"
      };
      var msg = names[mode];
      msg += "<br>要点：<b>单调性不是数据的属性，而是「数据 + 变量次序」的属性。</b>同一批观测，换个 VAR 语句的顺序，属性就翻转。";
      msg += "<br>而 MCMC 之外的大多数填补方法只对单调数据可用，所以<b>排列变量次序是填补前的第一个技术决定</b>，必须写进 SAP。";
      read.innerHTML = msg;
    }

    sel.addEventListener("change", draw);
    draw();
  }
  (window.__viz = window.__viz || []).push(init);
})();
</script>
```

---

## 6.2 填补阶段

### 6.2.1 单调与非单调

原书用一个几何图像定义：数据集是横向结构（每人一条记录，含全部访视的全部变量）。

- **单调**：可以安排变量次序，使所有受试者的缺失值只成块出现在记录**末尾**；
- **非单调**：缺失值可能出现在记录**中间**。

临床含义很直接：

- 单调 = 受试者退出研究，此后再无数据；
- 非单调 = 受试者漏了某次访视，但后来又回来了。

**关键的一句：**

> 单调还是非单调这一属性是针对整个数据集来确定的。若数据集中所有受试者都呈单调模式，则称该数据集具有单调模式；然而，只要至少有一位受试者呈非单调模式，整个数据集就被视为非单调。

这解释了演示 6.2 的现象。也解释了为什么原书要用四个 SAS 输出来演示同一批数据的四种排法：**这个属性太容易被误认为是数据的固有性质**。

原书还给了两个数据集的实际情况：

| 数据集 | 模式 | 依据 |
|---|---|---|
| 失眠症（TST） | 单调 | SAS 输出 6.1，缺失只在行末 |
| 失眠症（TST + MSS） | 取决于次序 | 输出 6.2 非单调、6.3 单调、6.4 非单调 |
| 帕金森病（UPDRS） | **非单调** | 输出 6.5，第 7、9、10、12、14 行有间断缺失 |

帕金森病的非单调性直接决定了它的分析路线：**先做部分 MCMC 把它变成单调，再往上叠 MNAR 调整**——第 7 章的 MNAR 方法大多建立在单调缺失之上（详见下一讲）。这也是 6.2.4 节把「部分 MCMC + 单调方法」单列出来的原因。

原书的建议是：

> 分析人员应设法找到一种能够产生整体单调模式的变量次序……话虽如此，时间顺序仍应予以保留。

这两句话有时会冲突。演示 6.2 的「block」排法保住了时间顺序（先 TST 全程、后 MSS 全程），却破坏了单调性；「chrono」排法两者兼得。**当两者不能兼得时，优先保单调**——因为没有单调就没有那些方法可用。

### 6.2.2 多重填补是怎么产生的

原书的推导可以压缩成一句话：**填补值不是从一个模型算出来的，而是从一堆模型里各算一次。**

设填补模型 $P_{imp}(\mathbf{Y}\mid\mathbf{X},\theta)$，参数 $\theta$ 由有限数据估计，因此有非零方差。若只用点估计 $\hat\theta$ 生成一份填补，就相当于宣称「这个模型就是真的」——这是单一填补的翻版。

MI 的做法：

1. 从 $\theta$ 的后验分布抽 $\theta^{(m)}$；
2. 从 $P_{imp}(\mathbf{Y}\mid\mathbf{X},\theta^{(m)})$ 为缺失值抽预测。

这一步产生的是**贝叶斯后验预测分布**的样本。不同方法（回归、PMM、倾向评分、判别分析、FCS、MCMC）的差别，就在于这三个选择的组合：$P_{imp}$ 的形式、后验的推导方式、抽样的算法。

### 6.2.3 序贯单变量 vs 联合多变量

| | 序贯单变量 | 联合多变量 |
|---|---|---|
| 适用模式 | **单调** | 非单调（或单调） |
| 做法 | 按变量次序，一个一个填；每个用「它之前的全部变量」作预测 | 对整个多元分布一次性抽样 |
| 典型算法 | 单调回归、单调 logistic、PMM、倾向评分 | MCMC（数据增强） |
| 理论性质 | 只在全部变量多元正态下可证 | 多元正态下严格 |
| 扩展 | FCS（用于非单调，但理论保证弱） | — |

序贯的做法值得手推一遍。设变量次序为 $X_1,\dots,X_S,Y_1,\dots,Y_J$，其中 $Y$ 有缺失：

1. 用 $X_1,\dots,X_S$ 建 $Y_1$ 的模型，只填 $Y_1$ 的缺失；
2. 用 $X_1,\dots,X_S,Y_1$ 建 $Y_2$ 的模型，填 $Y_2$；
3. ……
4. 用 $X_1,\dots,X_S,Y_1,\dots,Y_{j-1}$ 建 $Y_j$ 的模型。

**为什么单调性让这件事合法？** 因为单调意味着：凡是 $Y_j$ 有观测的人，$Y_1,\dots,Y_{j-1}$ 也一定有观测。所以第 $j$ 步的模型**完全由观测数据估计**，不需要用到前面填出来的值来估参数。前面填的值只作为预测变量出现在**被填补者**那一侧。

这个细节很重要：非单调时，估 $Y_j$ 的模型时就得用一些「本身就是填出来的」$Y_{j-1}$，误差会逐层累积。

### 6.2.4 具体方法

原书表 6.1 把 SAS `PROC MI` 的方法按「缺失模式 × 被填补变量类型 × 协变量类型」列成矩阵。这张表值得整体记住，因为它就是选方法的决策树。

| 缺失模式 | 被填补变量 | 协变量 | 可用方法 |
|---|---|---|---|
| 单调 | 连续 | 任意 | **参数法**：回归、预测均值匹配；**非参数法**：倾向评分 |
| 单调 | 分类（有序） | 任意 | logistic 回归 |
| 单调 | 分类（名义） | 连续 | 判别函数法 |
| 任意 | 连续 | 连续 | MCMC：完整填补 / 部分填补以获得单调模式 |
| 任意 | 连续 | 任意 | FCS 回归、FCS 预测均值匹配、MCMC 部分填补 + 单调方法 |
| 任意 | 分类（有序） | 任意 | FCS logistic 回归、MCMC 部分填补 + 单调方法 |
| 任意 | 分类（名义） | 任意 | FCS 判别函数法、MCMC 部分填补 + 单调方法 |

#### 回归方法

对连续变量 $Y_j$，用线性回归：

$$Y_j = \beta_0 + \beta_1 W_1 + \cdots + \beta_{K_j} W_{K_j} + \varepsilon,\qquad \varepsilon\sim N(0,\sigma_j^2) \tag{6.1}$$

其中 $W_k$ 由 $X_1,\dots,X_S,Y_1,\dots,Y_{j-1}$ 构造，可以是主效应，也可以是交互项。$K_j$ 依赖 $j$，因为每个变量可用的预测变量数目不同。

拟合后得 $\hat\beta$ 与 $\hat\sigma_j^2 Var_j$。然后重复 $M$ 次：

**第一步，抽方差：**

$$\sigma_j^{2(m)} = \hat\sigma_j^2 (n_j - K_j - 1)/g,\qquad g\sim\chi^2_{n_j-K_j-1} \tag{6.2}$$

其中 $n_j$ 是 $Y_j$ 的非缺失个数。这个式子看起来奇怪，其实是标准的逆伽马抽样：$\hat\sigma^2$ 乘上一个「卡方除以自由度」的倒数。

**第二步，抽系数：**

$$\beta^{(m)} = \hat\beta + \sigma_j^{(m)} Var'_{hj} z \tag{6.3}$$

其中 $Var'_{hj}$ 是 $Var_j$ 的 Cholesky 分解的上三角，$z$ 是 $K_j+1$ 个独立标准正态。

**第三步，生成填补值：**

$$y_{j,i}^{(m)} = \beta_0^{(m)} + \beta_1^{(m)}w_{1,i} + \cdots + \beta_{K_j}^{(m)}w_{K_j,i} + z_i\sigma_j^{(m)} \tag{6.4}$$

最后那个 $z_i\sigma_j^{(m)}$ 是**残差项**。少了它就成了确定性回归填补——所有落在同一预测值上的缺失者会得到同一个填补值，方差被系统性压小。

注意式 (6.2) 与 (6.3) 里都有 $\sigma_j^{(m)}$：方差与系数**不是独立抽的**，抽出的 $\sigma$ 同时进入系数的抽样。这是后验分布的结构决定的。

#### 逻辑回归与 MCMC

分类变量用 logistic：

$$\operatorname{logit}(p_j) = \beta_0 + \beta_1 W_1 + \cdots + \beta_{K_j}W_{K_j},\qquad p_j = \Pr(Y_j=1\mid W) \tag{6.5}$$

MCMC 的骨架是**数据增强**（data augmentation），两步交替：

- **I 步（填补步）**：给定当前 $\theta^{(\eta)}$，从 $P(\mathbf{Y}_{mis}\mid\mathbf{x},\mathbf{y}_{obs},\theta^{(\eta)})$ 抽缺失部分；
- **P 步（后验步）**：给定当前完整数据，从 $P(\theta\mid\mathbf{x},\mathbf{y}_{obs},\mathbf{y}_{mis}^{(\eta)})$ 抽新参数。

重复足够多次，链收敛到平稳分布 $P(\mathbf{Y}_{mis},\theta\mid\mathbf{x},\mathbf{y}_{obs})$。

**三个实务要点，原书讲得很细：**

1. **I 步的产出并非全都用得上。** 前面大量迭代只是为了收敛，只有收敛之后的样本才能用于 MI。
2. **收敛是「收敛到一个分布」，不是「收敛到一个点」。** 这与极大似然完全不同。轨迹图上应当看到围绕某个众数的随机散点，**没有系统性趋势**。
3. **相邻迭代的样本不独立。** 所以要么「抽稀」（每 $k$ 次迭代取一个，SAS 的 `NITER`，默认 100），要么开多条链各取一个（`CHAIN=MULTIPLE`）。

还有两个选项要记住：

- `NBITER`：预热迭代数，默认 200，用来消掉起点的影响；
- `INITIAL=EM`：用 EM 算法的极大似然估计作起点（默认），因为 EM 估计通常靠近后验中心。

MCMC 有一个硬限制：**它把所有变量都当连续变量**，`CLASS` 语句不允许使用。所以分类协变量必须哑元编码，$C$ 个类别要 $C-1$ 个哑变量。

#### 部分 MCMC + 单调方法

这是处理非单调数据的**主力路线**，也是第 7 章的地基：

1. 用 `MCMC ... IMPUTE=MONOTONE` 只填那些**造成非单调**的缺失值，把数据变成单调；
2. 剩下的用单调方法填。

原书对这个组合的评价是：

> 尽管在本例中两种方法（完整与部分 MCMC 填补）的结果看起来非常相似，但情况未必总是如此……而且，在部分 MCMC 填补之后接着使用单调方法，为我们提供了灵活性，从而可以实施各种基于 MNAR 假定的分析。

后半句是关键。完整 MCMC 是一个黑箱，你没法在中间插手；部分 MCMC 之后，每个时点的填补都是一步可干预的操作，第 7 章的 $\delta$ 调整、对照基准填补都从这里切入。

原书表 6.3 给出帕金森病的对照：

| 填补方法 | 估计 | SE | 95% CI | p |
|---|---|---|---|---|
| 完整 MCMC | −5.1813 | 2.2299 | (−9.5521, −0.8104) | 0.0202 |
| 部分 MCMC + 回归 | −5.1709 | 2.3348 | (−9.7474, −0.5943) | 0.0268 |

两个估计差 0.01 分钟，SE 差 0.10。原书的判断是：

> 完整 MCMC 方法得到的标准误略小，但这一差异如此之小，很可能完全可以归因于填补过程中所涉及的随机性。

### 6.2.5 一套填补，多处复用

原书提了一个容易被忽略的实务点：**填补一次，反复使用**。

- 亚组分析：对全体受试者做一次填补，总体分析与各亚组分析都用这同一套；
- 量表与条目：可以先在条目层面填补，再算汇总量表。

为什么不要每次分析都重新填补？原书说得很直接：同一套填补产生的各分析结果**内部更一致**。如果总体分析和亚组分析用的是两套独立填补，两者之间的差异里就混进了填补的随机噪声。

条目级填补还有一个量级上的好处。原书引 Gottschall et al. (2012)：在条目层面填补比在量表层面填补有**有意义的检验效能优势**。直觉是：条目层面的信息更细，填补模型能利用条目间的相关；先算量表再填补，等于把这份信息提前压掉了。

但条目级填补有规模问题。原书点出了三条：

1. 模型里的变量/参数数不能超过观测数；
2. 非单调时 MCMC 要建跨全部条目、全部时点的多元正态模型，参数爆炸；
3. 问卷条目常有部分冗余，造成共线性。

### 交互演示：M 与合并结果

```html
<div class="viz" data-viz>
  <div class="viz-head">
    <p class="viz-title">演示 6.3　M 从 5 加到 1000：点估计稳了，但单次运行不一定</p>
    <p class="viz-sub">固定真实参数，模拟多次「整套 MI 流程」，观察不同 M 下点估计与 p 值的**跨运行**波动。数据为<b>教学构造</b>，参数按原书表 6.6 的量级设定（估计约 18.7 分钟、SE 约 6.4）。</p>
  </div>
  <div class="viz-body">
    <div class="viz-controls">
      <div class="ctl">
        <label for="p63-m">每次运行的填补次数 $M$ <output id="p63-m-out">5</output></label>
        <input type="range" id="p63-m" min="5" max="1000" step="5" value="5">
      </div>
    </div>
    <div id="fig-runs"></div>
    <div class="viz-readout prose" id="read-runs"></div>
    <div class="viz-legend">
      <span class="item"><span class="swatch" style="background:var(--series-1)"></span>各次运行的估计</span>
      <span class="item"><span class="swatch" style="background:var(--series-2)"></span>表 6.6 的参考值 18.74</span>
    </div>
  </div>
</div>
<script>
(function () {
  function init() {
    var host = document.getElementById("fig-runs");
    if (!host || !window.MD) return;
    var mEl = document.getElementById("p63-m");
    var mOut = document.getElementById("p63-m-out");
    var read = document.getElementById("read-runs");

    // 教学构造：真实参数按原书表 6.6 的量级设定。
    // W = 6.42^2 ≈ 41.2；B 由表 6.6 的 RE 反推：
    //   RE = 0.992580（M=5）→ λ ≈ 0.0375 → B ≈ 1.53
    var Q = 18.74, W = 41.2, SIG = 1.24;

    function draw() {
      var M = +mEl.value;
      mOut.textContent = M;
      var rng = window.MD.mulberry32(991 + M);
      var runs = [], ses = [], pvals = [];
      for (var r = 0; r < 5; r++) {
        // 一次「完整 MI 流程」：抽 M 组估计与方差，再按 Rubin 规则合并
        var q = [], u = [];
        for (var k = 0; k < M; k++) {
          q.push(Q + SIG * window.MD.rnorm(rng));
          u.push(W * (1 + 0.05 * window.MD.rnorm(rng)));
        }
        var res = window.MD.rubin(q, u);
        runs.push(res.qbar);
        ses.push(res.se);
        var df = Math.min(res.df, 1e6);
        pvals.push(2 * window.MD.pnorm(-Math.abs(res.qbar / res.se)));
      }

      var lo = Math.min.apply(null, runs) - 0.6, hi = Math.max.apply(null, runs) + 0.6;
      var c = new window.MD.Chart(host, {
        height: 280,
        yDomain: [lo, hi],
        xDomain: [0.4, 5.6],
        xLabel: "第几次独立运行（换随机种子）",
        yLabel: "LSM 治疗差异（分钟）",
        xTickValues: [1, 2, 3, 4, 5],
        yTicks: 4,
        yFormat: function (v) { return v.toFixed(1); },
        xFormat: function (v) { return v.toFixed(0); }
      });
      c.setScales([1,2,3,4,5], runs);
      c.axes();
      c.hline(Q, { color: "var(--series-2)", dash: "6 4" });
      c.dots(runs.map(function (v, i) { return [i + 1, v]; }), { color: "var(--series-1)", r: 5.5 });
      runs.forEach(function (v, i) {
        c.label(i + 1, v, v.toFixed(2), { anchor: "middle", dy: -10, color: "var(--ink-2)" });
      });

      var range = Math.max.apply(null, runs) - Math.min.apply(null, runs);
      var pRange = Math.max.apply(null, pvals) - Math.min.apply(null, pvals);
      var seMean = ses.reduce(function (a, b) { return a + b; }, 0) / ses.length;
      var lambda = (1 + 1 / M) * SIG * SIG / (W + (1 + 1 / M) * SIG * SIG);
      var re = 1 / (1 + lambda / M);

      var msg = "M = <b>" + M + "</b>：五次运行的估计极差 <b>" + range.toFixed(2) +
        " 分钟</b>，p 值极差 <b>" + pRange.toFixed(4) +
        "</b>，合并 SE 均值 <b>" + seMean.toFixed(2) + "</b>，RE = <b>" + re.toFixed(4) + "</b>。";
      msg += "<br>原书表 6.6 的实测：M=5 时估计极差 <b>1.57</b> 分钟、p 值极差 <b>0.0049</b>；M=1000 时 <b>0.13</b> 分钟、<b>0.0002</b>。";
      if (M <= 10) {
        msg += "<br>小 M 时 RE 看起来已经很接近 1（" + re.toFixed(3) + "），<b>但这是假象</b>：λ 本身是用只由 " + (M - 1) + " 个自由度估出的 B 算的，RE 因此被高估。";
      } else if (M >= 200) {
        msg += "<br>M ≥ 200 后，跨运行的极差已经小于 0.2 分钟，p 值的抖动也基本消失。<b>代价只是计算时间</b>——原书说「即便数千次也不构成实际困难」。";
      } else {
        msg += "<br>继续加大 M：注意观察<b>极差</b>而不是单个估计值——单次运行看不出问题，多次运行的离散程度才是 M 够不够的判据。";
      }
      read.innerHTML = msg;
    }

    mEl.addEventListener("input", draw);
    draw();
  }
  (window.__viz = window.__viz || []).push(init);
})();
</script>
```

---

## 6.3 分析阶段

这一步最短，但有一个容易做错的地方。

原书的要求只有一句：

> 每个数据集都须用同一种适合完整数据的方法来分析。

也就是说：**假如数据从未缺失，你会用什么方法，现在就用什么方法**。ANCOVA、MMRM、logistic 回归、CMH 检验，都可以。

在 SAS 里，唯一的技术差别是：`BY _Imputation_`。

```sas
PROC MIXED DATA=tst_reg1vc;
  CLASS trt;
  MODEL tstc = trt tst_0 / solution;
  LSMEANS trt / DIFF=CONTROL("1") CL;
  BY visit _Imputation_;
RUN;
```

在 R 里，`with(imp, lm(...))` 就是这一步。

原书顺带澄清了一个常见的困惑：**能不能对填补后的数据跑 MMRM？** 可以，而且有它的道理——如果主分析就是 MMRM，那么在敏感性分析里对填补数据也跑同一个模型，可以让「填补」成为两组分析之间唯一的差别。

原书还给了一个等价性结论：

> 若 MMRM 包含全部变量与时间点的交互作用（例如基线 × 时间点），那么从填补数据的 MMRM 分析中按各时间点特定对比所得的估计，与 ANCOVA 模型所得的估计是等价的。

这条在写 SAP 时很有用：它意味着「用 MMRM 还是 ANCOVA」在**只关心某一时点对比**时并不影响估计值，只影响你怎么组织输出。

---

## 6.4 合并阶段

### 6.4.1 Rubin 的四条公式

设完整数据分析要估参数 $Q$。第 $m$ 个填补数据集给出 $\hat Q_m$ 与 $\widehat{Var}(Q)_m$。

**合并点估计：**

$$\bar Q = \frac{1}{M}\sum_{m=1}^{M}\hat Q_m \tag{6.7}$$

**填补内方差（组内）：**

$$\widehat{Var}_{within}(Q) = \frac{1}{M}\sum_{m=1}^{M}\widehat{Var}(Q)_m \tag{6.8}$$

**填补间方差（组间）：**

$$\widehat{Var}_{between}(Q) = \frac{1}{M-1}\sum_{m=1}^{M}\left(\hat Q_m - \bar Q\right)^2 \tag{6.9}$$

**总方差：**

$$\widehat{Var}(Q) = \widehat{Var}_{within}(Q) + \left(1 + \frac{1}{M}\right)\widehat{Var}_{between}(Q) \tag{6.10}$$

> **原书问题记录（两处）**：
>
> **其一，式 (6.10) 的系数。** 印刷版写的是 $1+\frac{1}{M-1}$（印刷页 217，PDF 第 249 页）。这与紧随其后的式 (6.12)、式 (6.13) 以及 Rubin (1987) 的标准形式 $1+\frac{1}{M}$ 都不一致。按 $M=5$ 算，$1+\frac{1}{4}=1.25$ 与 $1+\frac{1}{5}=1.20$ 相差 4%；$M$ 越小差得越多。本教程按 $1+\frac{1}{M}$ 处理，并在 `code/chapter-06.R` 第 2 节里用真实 `mice` 输出验证了 $1+\frac{1}{M}$ 与 `mice::pool`、`mitools::MIcombine` 三方一致。
>
> **其二，式 (6.7)–(6.9) 的分母。** 书上印的是 $\frac{1}{m}$（式 6.7、6.8）与 $\frac{1}{m-1}$（式 6.9），但求和上限写的是 $M$，正文也用 $M$ 表示填补次数。三处都应为大写 $M$——这是排版层面的不一致，不影响数值，但会让人误以为 $m$ 是一个独立的下标变量。本教程统一用 $M$。

**t 统计量与自由度：**

$$t = \frac{\bar Q - Q_{null}}{\sqrt{\widehat{Var}(Q)}} \tag{6.11}$$

$$\nu_M = (M-1)\left[1 + \frac{\widehat{Var}_{within}(Q)}{(1+1/M)\widehat{Var}_{between}(Q)}\right]^2 \tag{6.12}$$

**方差相对增幅：**

$$r = \frac{(1+1/M)\widehat{Var}_{between}(Q)}{\widehat{Var}_{within}(Q)} \tag{6.13}$$

**置信区间：**

$$\bar Q \pm t_{\nu,1-\alpha/2}\sqrt{\widehat{Var}(Q)} \tag{6.15}$$

这五个式子要能默写。它们的分工是：

| 式 | 回答什么问题 |
|---|---|
| (6.7) | 点估计取什么 |
| (6.8) | 如果不填补，方差本来多大 |
| (6.9) | 填补本身带来多大额外不确定性 |
| (6.10) | 两部分怎么加 |
| (6.12) | 用 t 分布时取多少自由度 |

**$1+1/M$ 这个因子从哪来？** 因为 $\bar Q$ 是 $M$ 个估计的均值，而每个 $\hat Q_m$ 都围绕同一个「真实」的填补模型均值波动。$\bar Q$ 的方差比单个 $\hat Q_m$ 的填补间方差小 $1/M$ 倍。所以 $\bar Q$ 的总方差 = 组内 + 组间 + **组间估计本身的不确定性**（因为真实组间均值也是估出来的）。三项合起来就是 $(1+1/M)B$。

**为什么自由度不是 $M-1$？** 因为 $B$ 只由 $M-1$ 个自由度估出，但总方差里还混着 $W$（自由度很大）。$\nu_M$ 是这两部分的加权调和，所以介于 $M-1$ 与 $\infty$ 之间。式 (6.12) 的结构正好如此：当 $B\to 0$ 时 $\nu_M\to\infty$；当 $W\to 0$ 时 $\nu_M\to M-1$。

**$B=0$ 时 SAS 会罢工。** 原书提醒了一个实际会遇到的情形：若某次填补所有受试者的填补值恰好相同（比如某个访视所有人都退出，填补模型只有截距），$B$ 就是 0，$\nu_M$ 无定义，`PROC MIANALYZE` 会打出

```
WARNING: Between-imputation variance is zero for the effect trt.
```

并且**不输出**依赖自由度的量。原书说这种情形「在填补次数很大时极不可能」，但仍建议「始终调查这条信息的原因」。原书的处理是：此时该时点的统计量「必须取自完整数据分析」——也就是退回到不用 MI 的做法。

### 6.4.2 Barnard–Rubin 调整自由度

式 (6.12) 有一个毛病，原书说得很清楚：

> 然而，当完整数据自由度较小且缺失数据比例也较小时，这一公式可能并不合适。此时，与完整数据分析本应使用的自由度相比，上面的公式可能给出不恰当地过大的自由度。

直觉：$\nu_M$ 完全不看样本量。哪怕只有 20 个受试者，只要缺失比例小、$B$ 小，$\nu_M$ 也能算出几百。但完整数据分析时，20 个受试者的 t 检验只有 18 个自由度——MI 不该凭空给出更多。

Barnard–Rubin 的修正是：

$$\nu_M^* = \left[\frac{1}{\nu_M} + \frac{1}{\hat\nu_{obs}}\right]^{-1} \tag{6.14}$$

其中

$$\hat\nu_{obs} = \frac{(1-r)\nu_0(\nu_0+1)}{\nu_0+3}$$

$\nu_0$ 是完整数据自由度，$r$ 同式 (6.13)。

式 (6.14) 是一个**调和平均**：$\nu_M^*$ 同时受 $\nu_M$ 与 $\hat\nu_{obs}$ 约束，因此**永不超过 $\nu_0$**。原书强调的正是这一点：

> 自由度 $\nu_M$ 完全不依赖于样本量，而式 (6.14) 定义的调整自由度随样本量增大而增大，但决不超过完整数据分析的自由度。

原书表 6.4 给出实际影响（失眠症，第 8 周）：

| 填补方法 | 分析方法 | 自由度 | 估计 | SE | 95% CI | p |
|---|---|---|---|---|---|---|
| 片段 6.2 | ANCOVA | 未调整 | 18.74 | 6.42 | 6.16, 31.32 | 0.0035 |
| 片段 6.2 | ANCOVA | **调整** | 18.74 | 6.42 | 6.14, 31.34 | 0.0036 |
| 片段 6.4 | MMRM | **调整** | 19.44 | 6.38 | 6.90, 31.98 | 0.0024 |

前两行的差别就是调整自由度的效果：**CI 略宽、p 略大**。幅度很小（这里 $\nu_0=637$，样本量够大），但方向永远是这样。

第三行是另一个对照：同样的数据、换 MMRM 作分析模型、填补模型里加了 MSS 附带变量，估计从 18.74 变成 19.44。这说明**填补模型与分析模型的组合**会影响结果——而这正是 SAP 必须预先规定的原因。

> **教学补充**：本教程的 R 脚本用真实 `mice` 输出验证了这个方向。M=20、$\nu_0=637$ 时，未调整 $\nu_M=711.71$、调整后 $\nu_M^*=297.44$，CI 半宽从 12.4921 变成 12.5218，p 从 0.000225 变成 0.000249。方向与书上一致。

### 6.4.3 分类结局：先变换，再合并

Rubin 的公式有一个前提，原书在 6.4.3.2 节点破：

> 本节介绍的合并规则假定参数估计 $\hat Q^m$ 渐近服从正态分布，而我们希望基于填补数据估计的参数未必都满足这一点。

三类常见情形，三种变换：

| 统计量 | 问题 | 变换 |
|---|---|---|
| Pearson 相关系数 | 总体相关趋近 ±1 时抽样分布高度偏斜 | Fisher $z$，方差 $1/(n-3)$ |
| CMH 统计量 | 卡方分布在自由度小时高度右偏 | Wilson–Hilferty |
| 比值比 | 右偏，且不能取负 | 对数变换，合并后再反变换 |

#### Fisher $z$ 变换

$$\hat z_{\rho_m} = \frac{1}{2}\log\frac{\hat\rho_m + 1}{\hat\rho_m - 1} \tag{6.16}$$

其中 $\hat\rho_m$ 是第 $m$ 个填补数据集的相关系数。变换后的量近似正态，均值 $\log\frac{\rho+1}{\rho-1}$、方差 $1/(n-3)$，$n$ 是一个填补数据集里的观测总数。

**用法**：把 $1/(n-3)$ 直接当作 $\widehat{Var}(Q)_m$ 送进 Rubin 规则，算出合并的 $z$ 与 CI，最后**反变换**回相关系数尺度：

$$\rho = \frac{e^{2z}-1}{e^{2z}+1}$$

注意 $n$ 在这里是**填补数据集的观测数**，不是原始样本量——因为每个填补数据集都是完整的。

#### Wilson–Hilferty

原书把这一步拆成两个式子。**第一步是变换本身**，不做标准化：

$$\text{wh.cmh}^{(m)} = \sqrt[3]{\text{cmh}^{(m)}/df} \tag{6.17}$$

变换后的量近似正态，但均值是 $1 - \frac{2}{9\,df}$、方差是 $\frac{2}{9\,df}$，**不是标准正态**。

**第二步才是标准化**：

$$\text{st.wh.cmh}^{(m)} = \frac{\sqrt[3]{\text{cmh}^{(m)}/df} - \left(1 - \frac{2}{9\,df}\right)}{\sqrt{\frac{2}{9\,df}}} \tag{6.18}$$

标准化后的量近似 $N(0,1)$，于是可以直接送进 `PROC MIANALYZE` 合并。

> **注意这个顺序**：先立方根、再减均值、再除标准差。原书 SAS 片段 6.13 写的正是 `((VALUE/DF)**(1/3) - (1-2/(9*DF)))/SQRT(2/(9*DF))`，与式 (6.18) 逐项对应。

原书 SAS 片段 6.13 还有一个细节值得注意：变换之后把标准误设成 **1.0**（`cmh_sterr_wh = 1.0;`），因为式 (6.18) 已经完成了标准化。这一步如果漏掉，合并的方差就全错了。

原书还提醒了一个容易忽略的点：CMH 是**单侧**检验，而 `PROC MIANALYZE` 给的是双侧 p 值。所以片段 6.13 末尾专门写了一段转换：

```sas
IF tValue > 0 THEN Probt_upper = Probt/2;
ELSE Probt_upper = 1-Probt/2;
```

**为什么不能直接除以 2？** 因为双侧 p 值对应的是 $|t|$，方向信息丢了。若 $t<0$，单侧上侧 p 应当是 $1-p/2$ 而不是 $p/2$。这个分支不能省。

> **教学补充**：本教程的 R 脚本核对了这个变换的精度。CMH = 0.1182、$df=1$ 时，卡方上侧 p 是 0.7310，WH 变换后的正态上侧 p 是 0.7287——差 0.0023。$df=1$ 是偏斜最严重的情形，这个误差量级说明变换在小 $df$ 下仍然可用，但不宜外推到 $df=1$ 且统计量很大（比如 CMH = 20）的情形。

#### 躁狂症：四种尺度，一个结论

原书表 6.5 把同一套填补数据的四种分析并排放：

| 检验 / 统计量 | 估计 | 95% CI | p |
|---|---|---|---|
| logistic 回归的治疗效应（调整基线 YMRS 与国家） | 0.13 | −0.018, 0.276 | 0.0849 |
| CMH 总体关联检验（调整基线 YMRS 类别与国家） | 0.1182 | — | — |
| MH 共同比值比（调整基线 YMRS 与国家） | 1.26 | 0.935, 1.687 | 0.1302 |
| 安慰剂组应答率 | 0.60 | 0.551, 0.649 | — |
| 试验组应答率 | 0.66 | 0.617, 0.708 | — |
| 两组应答率之差 | 0.06 | −0.004, 0.129 | 0.0680 |

**六个数字，全部指向「不显著」。** 但它们并不相同：p 值从 0.068 到 0.130，OR 的 CI 跨过 1。

为什么不能互推？三条原因：

1. **调整的协变量不同**：logistic 调整了连续的基线 YMRS，MH 调整的是 YMRS 的**类别**（$>$ 均值 / $\le$ 均值），CMH 还多调整了国家；
2. **尺度不同**：比例差、OR、logit 系数是三种不可互换的效应量；
3. **OR 不可折叠**：即使调整同一组协变量，边际 OR 与条件 OR 也不相等——这是 logistic 回归的非可折叠性（non-collapsibility），第 5 讲已经碰到过。

> **教学补充**：本教程的 R 脚本算了一下这三个尺度之间的算术关系。用 0.60 与 0.66 算粗略 OR 得 1.294，表上的 MH 调整 OR 是 1.26，而 $\exp(0.13)=1.139$。三个数依次递减，正好对应「不调整 → 调整分层变量 → 调整连续协变量」的信息增加。这不是矛盾，是**调整得越充分，效应越向 1 收缩**的常见模式。

### 交互演示：合并规则的手算

```html
<div class="viz" data-viz>
  <div class="viz-head">
    <p class="viz-title">演示 6.4　Rubin 合并：$W$、$B$、$T$、$\nu_M$、$\lambda$ 的关系</p>
    <p class="viz-sub">拖动滑块改变组内方差 $W$ 与组间方差 $B$，观察总方差、自由度与信息缺失比例如何联动。<b>教学构造</b>：公式按原书 (6.8)–(6.13)、(6.19)，数值为演示参数。</p>
  </div>
  <div class="viz-body">
    <div class="viz-controls">
      <div class="ctl">
        <label for="p64-w">组内方差 $W$ <output id="p64-w-out">40.0</output></label>
        <input type="range" id="p64-w" min="5" max="80" step="1" value="40">
      </div>
      <div class="ctl">
        <label for="p64-b">组间方差 $B$ <output id="p64-b-out">4.0</output></label>
        <input type="range" id="p64-b" min="0" max="20" step="0.5" value="4">
      </div>
      <div class="ctl">
        <label for="p64-mm">填补次数 $M$ <output id="p64-mm-out">20</output></label>
        <input type="range" id="p64-mm" min="2" max="100" step="1" value="20">
      </div>
    </div>
    <div id="fig-decomp"></div>
    <div class="viz-readout prose" id="read-decomp"></div>
    <div class="viz-legend">
      <span class="item"><span class="swatch" style="background:var(--series-1)"></span>组内 $W$</span>
      <span class="item"><span class="swatch" style="background:var(--series-2)"></span>组间项 $(1+1/M)B$</span>
    </div>
  </div>
</div>
<script>
(function () {
  function init() {
    var host = document.getElementById("fig-decomp");
    if (!host || !window.MD) return;
    var wEl = document.getElementById("p64-w");
    var bEl = document.getElementById("p64-b");
    var mEl = document.getElementById("p64-mm");
    var wOut = document.getElementById("p64-w-out");
    var bOut = document.getElementById("p64-b-out");
    var mOut = document.getElementById("p64-mm-out");
    var read = document.getElementById("read-decomp");

    function draw() {
      var W = +wEl.value, B = +bEl.value, M = +mEl.value;
      wOut.textContent = W.toFixed(1);
      bOut.textContent = B.toFixed(1);
      mOut.textContent = M;

      var bterm = (1 + 1 / M) * B;
      var T = W + bterm;
      var r = bterm / W;
      var nu = B > 0 ? (M - 1) * Math.pow(1 + 1 / r, 2) : Infinity;
      var lam = isFinite(nu) ? (r + 2 / (nu + 3)) / (r + 1) : 0;
      var RE = 1 / (1 + lam / M);

      var W2 = 700, H = 120, padL = 30, padR = 30;
      var barW = W2 - padL - padR;
      var wW = W / T * barW, wB = bterm / T * barW;
      var s = '<svg viewBox="0 0 ' + W2 + ' ' + H + '" style="width:100%;height:auto;max-width:700px">';
      s += '<rect x="' + padL + '" y="36" width="' + wW + '" height="34" rx="4" fill="var(--series-1)" opacity="0.85"/>';
      s += '<rect x="' + (padL + wW + 2) + '" y="36" width="' + Math.max(0, wB - 2) + '" height="34" rx="4" fill="var(--series-2)" opacity="0.85"/>';
      s += '<text x="' + padL + '" y="26" fill="var(--ink-3)" font-size="10">总方差 T = ' + T.toFixed(1) + '</text>';
      if (wW > 70) s += '<text x="' + (padL + wW / 2) + '" y="58" text-anchor="middle" fill="var(--ink)" font-size="11">W ' + W.toFixed(0) + '</text>';
      if (wB > 46) s += '<text x="' + (padL + wW + wB / 2) + '" y="58" text-anchor="middle" fill="var(--ink)" font-size="11">' + bterm.toFixed(1) + '</text>';
      s += '<text x="' + padL + '" y="96" fill="var(--ink-3)" font-size="10">组间占比 ' + (bterm / T * 100).toFixed(1) + '%　·　r = ' + r.toFixed(3) + '　·　ν_M = ' + (isFinite(nu) ? nu.toFixed(1) : "∞") + '　·　λ = ' + lam.toFixed(4) + '</text>';
      s += "</svg>";
      host.innerHTML = s;

      var msg = "T = W + (1+1/M)B = <b>" + W.toFixed(1) + " + " + bterm.toFixed(2) + " = " + T.toFixed(2) +
        "</b>，SE = <b>" + Math.sqrt(T).toFixed(2) + "</b>。";
      msg += " r = <b>" + r.toFixed(3) + "</b>，λ = <b>" + lam.toFixed(4) + "</b>，RE = <b>" + RE.toFixed(4) + "</b>。";
      if (B === 0) {
        msg += "<br>B = 0：所有填补给出同一个估计，<b>ν_M 发散、λ = 0</b>。此时 MI 与单一填补无异，填补的不确定性完全没被计入。";
      } else if (M <= 3) {
        msg += "<br>M = " + M + " 时 ν_M 只有 <b>" + nu.toFixed(1) + "</b>，而 B 的真实值只有 " + (M - 1) + " 个自由度可估。<b>ν_M 本身就是一个很不稳的量</b>。";
      } else {
        msg += "<br>注意 (1+1/M) 这一项：M = " + M + " 时它是 <b>" + (1 + 1 / M).toFixed(3) + "</b>，把组间方差放大了 " + ((1 + 1 / M - 1) * 100).toFixed(1) + "%。M 越大，这个惩罚越小。";
      }
      msg += "<br>λ 是「信息缺失比例」：B 占总方差的比例越大，λ 越大，需要的 M 也越大。";
      read.innerHTML = msg;
    }

    [wEl, bEl, mEl].forEach(function (e) { e.addEventListener("input", draw); });
    draw();
  }
  (window.__viz = window.__viz || []).push(init);
})();
</script>
```

---

## 6.5 需要多少次填补

### 6.5.1 相对效率

信息缺失比例：

$$\hat\lambda = \frac{r + 2/(\nu_M+3)}{r+1} \tag{6.19}$$

相对效率：

$$RE = \left(1 + \frac{\hat\lambda}{M}\right)^{-1} \tag{6.20}$$

> **原书问题记录**：式 (6.19) 后面说「其中 $\nu_M$ 和 $r$ 的定义分别见式 (6.15) 与式 (6.16)」。但 $\nu_M$ 定义在式 (6.12)、$r$ 定义在式 (6.13)；式 (6.15) 是置信区间，式 (6.16) 是 Fisher $z$ 变换（见 6.4.3 节），都与 $\nu_M$、$r$ 无关。这是交叉引用错误，不影响公式本身。正确的指向是 (6.12) 与 (6.13)。

RE 的含义是：用 $M$ 次填补相对于 $M=\infty$ 的效率比。几个代表性数值（本教程 R 脚本第 4 节实算）：

| $M$ | $\lambda=0.10$ | $\lambda=0.30$ | $\lambda=0.50$ |
|---|---|---|---|
| 3 | 0.9677 | 0.9091 | 0.8571 |
| 5 | 0.9804 | 0.9434 | 0.9091 |
| 10 | 0.9901 | 0.9709 | 0.9524 |
| 20 | 0.9950 | 0.9852 | 0.9756 |
| 50 | 0.9980 | 0.9940 | 0.9901 |
| 100 | 0.9990 | 0.9970 | 0.9950 |
| 1000 | 0.9999 | 0.9997 | 0.9995 |

**这张表容易被误读成「M=5 就够了」。** $\lambda=0.30$、$M=5$ 时 RE = 0.943，看起来只损失 5.7% 的效率。

原书专门警告了这个误读：

> 他们观察到，估计的相对效率并不总能充分反映填补次数减少所带来的检验效能损失。他们得出结论：在实践中，除非 M 相当大，否则信息缺失比例 $\hat\lambda$、乃至相对效率都可能无法被准确估计，并且可能给出一种误导性的印象，仿佛较小的 M 就已使相对效率趋于稳定。

问题在于：**RE 公式里的 $\hat\lambda$ 本身就是用 $B$ 估出来的，而 $B$ 在小 $M$ 下估不准。** 所以小 $M$ 的 RE 是用一个不稳的 $\hat\lambda$ 算出来的，它「稳定」是假象。

### 6.5.2 建议取多少

原书的建议分三层：

| 来源 | 建议 |
|---|---|
| Rubin (1987) 的经典结论 | 3–5 次足够 |
| Graham et al. (2007) 的模拟 | **20–100**，缺失信息极大时更高 |
| Bodner (2008)、Von Hippel (2009)、White et al. (2011) | $M \approx$ 有缺失的受试者百分比 |
| 原书作者的经验 | 数千次也无实际困难，结果对不同种子高度稳定 |

**为什么经典结论过时了？** 不是因为公式错了，而是因为：

1. 经典结论只保证**点估计与方差的期望效率**，不保证**单次运行的结果稳定**；
2. 计算成本已经下降了三个数量级。1990 年代跑 1000 次 MI 要几小时，现在几秒；
3. 小 $M$ 下 p 值会抖动。原书表 6.6 里 M=5 的 p 值在 0.0014–0.0063 之间（极差 0.0049），本例因为效应大、离 0.05 很远，所以结论没变；但**若真实 p 值落在 0.04 附近，同样的绝对抖动就足以跨过 0.05**。

原书表 6.6 是这三点最好的证据。同一份数据，M=5 跑五次（不同种子）：

| 运行 | RE | 估计 | SE | 95% CI | p |
|---|---|---|---|---|---|
| 1 | 0.992580 | 18.1269 | 6.1616 | 6.0454, 30.2084 | 0.0033 |
| 2 | 0.976936 | 18.4828 | 6.4257 | 5.8402, 31.1254 | 0.0043 |
| 3 | 0.958342 | 18.9577 | 6.7964 | 5.4712, 32.4442 | 0.0063 |
| 4 | 0.994210 | 19.5737 | 6.1175 | 7.5806, 31.5667 | 0.0014 |
| 5 | 0.977535 | 17.9992 | 6.3869 | 5.4354, 30.5630 | 0.0051 |

M=1000 跑五次：

| 运行 | RE | 估计 | SE | 95% CI | p |
|---|---|---|---|---|---|
| 1 | 0.999896 | 18.7399 | 6.4161 | 6.1644, 31.3154 | 0.0035 |
| 2 | 0.999898 | 18.6897 | 6.4065 | 6.1330, 31.2464 | 0.0035 |
| 3 | 0.999899 | 18.7583 | 6.4007 | 6.2129, 31.3036 | 0.0034 |
| 4 | 0.999903 | 18.7651 | 6.3849 | 6.2508, 31.2795 | 0.0033 |
| 5 | 0.999903 | 18.6332 | 6.3827 | 6.1231, 31.1433 | 0.0035 |

对比两组：

| 指标 | M = 5 | M = 1000 |
|---|---|---|
| 估计值范围 | 17.9992 – 19.5737（极差 **1.57**） | 18.6332 – 18.7651（极差 **0.13**） |
| p 值范围 | 0.0014 – 0.0063（极差 **0.0049**） | 0.0033 – 0.0035（极差 **0.0002**） |
| RE 范围 | 0.9583 – 0.9942 | 0.99990 – 0.99990 |

原书的评论：

> 即便在 M = 5 时，观察到的变异也不过是 LSM 治疗差异估计约 2 min、p 值约 0.005 的量级。

「不过」二字要打个折扣看。本例 p 值在 0.001–0.006 之间，怎么抖都显著；但如果真实 p 值在 0.04 附近，0.005 的抖动就足以让它跨过 0.05。这正是原书 6.7 节强调「必须预先规定随机种子」的现实理由。

> **教学补充**：本教程的 R 脚本在模拟数据上重跑了这个对照，结果方向一致——M=5 时五个种子的估计极差 1.59 分钟、p 值极差 0.00062；M=1000 时极差 0.10 分钟、p 值极差 0.00001。p 值抖动比原书小，因为模拟数据的效应更大（估计约 23.6 分钟 vs 18.7），p 值本身更远离 0.05，抖动的可见度低。**这说明「抖动幅度」依赖于效应量与样本量，不能直接跨数据集套用。**

### 6.5.3 SAS 的 `VARIANCEINFO`

`PROC MIANALYZE` 会输出一组诊断量：组内方差、组间方差、方差相对增幅 $r$、信息缺失比例 $\hat\lambda$、相对效率 RE。这些也能通过 `ODS OUTPUT VARIANCEINFO=` 存下来。

写 SAP 时应当规定：**这些量要报告**。它们让审评者能判断 $M$ 是否足够，而不是只能相信你的说法。

---

## 6.6 若干实务考量

### 6.6.1 填补模型里放什么变量

原书把这件事分成三类变量，逻辑很清楚。

#### 第一类：与缺失有关的变量

> MAR 假定是模型依赖的，因为它依赖于这样一点：缺失所依赖的全部因素都已被纳入模型。换言之，使用某一填补模型时原本属于 MNAR 的情形，在一个更为完整的模型下可能转化为 MAR 情形。

这句话的分量很重：**MAR 与 MNAR 的界线不是数据的性质，而是模型的性质。** 同一个数据集，模型 A 下是 MNAR，模型 B 下是 MAR。所以「我们假定 MAR」这句话，完整说法应当是「我们假定在模型 B 下是 MAR」。

具体放什么：

| 类型 | 例子 |
|---|---|
| 基线特征 | 人口学、主要疗效指标的基线值、疾病严重程度 |
| 基线后评估 | 停药前各次访视的主要终点、次要终点 |
| 退出原因相关 | 不良事件、缺乏疗效（若已采集） |

原书特别强调主要终点在停药前的取值：

> 疗效参数在停药前一次或多次访视处的取值，很可能是一个显著的预测因子，对因疗效不足而停药的那组受试者尤其如此。

这条对第 7 章的 MNAR 分析至关重要：正因为「停药前的轨迹」预示了「停药后的轨迹」，我们才能用停药前的数据去推断停药后的偏离方向。

#### 第二类：怎么筛

原书的工具箱按复杂度递增：

1. **t 检验 / 卡方检验**：完成者 vs 退出者，逐变量比较；
2. **logistic 回归**：以缺失指示为因变量，多个预测因子；
3. **纵向 logistic 回归**：按访视建模，允许基线后变量进入。

原书表 6.7 是第 1 种的结果（失眠症，按组分列）：

| 变量（检验） | 安慰剂组 p | 试验组 p |
|---|---|---|
| age（t 检验） | 0.4395 | **<0.0001** |
| tst_0（t 检验） | **0.0375** | 0.9524 |
| mss_0（t 检验） | 0.6621 | 0.6624 |
| sex（卡方） | 0.3072 | **0.0105** |

读法：**两个组的缺失机制不一样。** 安慰剂组的退出与基线 TST 有关，试验组的退出与年龄、性别有关。这直接说明为什么填补模型要**按组分别建**（或者至少纳入治疗 × 协变量的交互）。

原书表 6.8 是第 3 种的结果：

| 变量（水平） | 估计 | p |
|---|---|---|
| TRT (=2) | 0.2692 | 0.1587 |
| sex (=FEMALE) | −0.5451 | **0.0073** |
| AGE | −0.0374 | **<0.0001** |
| tst_0 | −0.0041 | **<0.0001** |
| mss_0 | 0.0131 | 0.8010 |
| tstc | −0.0029 | **0.0213** |
| mssc | 0.2056 | **0.0008** |

方向读法（原书的原话）：

> 女性似乎比男性更不容易退出；退出的概率随年龄增大而下降；TST 基线取值较大的受试者不太可能停药；TST 自基线的变化值较大（即 TST 的变化更有利）会降低退出的概率，而 MSS 自基线的变化值较大（即 MSS 的变化更不利）会增加退出的概率。

**这张表是整章最有信息量的一张。** 它同时告诉我们：

- 治疗本身对退出**没有**显著影响（p = 0.16）——所以「试验组退出更多」这个现象不是药物直接造成的；
- 但**症状改善**（tstc）与**症状恶化**（mssc）都显著——所以退出是**由疗效驱动的**；
- 这意味着 MAR 是一个有内容的假定：给定停药前的疗效，停药后的结局与停药本身无关。而第 7 章要检验的正是这个假定。

#### 第三类：检验的局限

原书对这一整套检验方法给了很清醒的评价：

> 基于统计检验的途径……在检验大量变量而又对 Ⅰ 类错误不作任何控制时，容易识别出虚假的关联。……另一方面，如果停药的受试者人数不多，上述技术可能缺乏检验效能，从而无法识别出某些真正的相关因素。

两个方向的错误都会发生：假阳性（多重检验）与假阴性（效能不足）。所以原书的结论是：

> 如果先验知识或专业知识提示某个变量可能是缺失情况的相关因素，那么不论上述检验的统计显著性如何，最好都把它纳入模型。

**换句话说：检验是用来发现你没预料到的变量，不是用来否决你预料到的变量。**

> **教学补充**：本教程的 R 脚本在模拟数据上重跑了表 6.8 的结构，得到两个值得记录的结果。
>
> 第一，**七个系数的方向 6/7 与书上一致**，唯一反向的是 `trtActive`（本模拟 −0.0603，书上 +0.2692），且 p = 0.7806 完全不显著。这不是模型错了，而是本模拟设定的真实治疗效应对退出只有 0.27，而退出事件只有约 120 例、标准误 0.22——检不出来很正常。
>
> 第二，**`mss_0` 的自检没有通过**。本模拟设定 `mss_0` 的真实系数为 0，但估出 0.1365、p = 0.0057。这是一次真实的 Ⅰ 类错误：7 个预测因子、约 120 个事件，按 5% 水平预期约 0.35 个假阳性，出现一个并不意外。它恰好演示了原书警告的那个问题——**不做 Ⅰ 类错误控制地筛变量，会识别出虚假关联**。
>
> 脚本还做了五种子的稳定性检查：五个种子里只有 `age` 的 p 值始终 < 0.05；`sex` 在四个种子里 < 0.05，但在一个种子里掉到 0.3608；`tstc`/`mssc`/`mss_0` 的 p 值在 0.0004–0.90 之间大幅跳动。**这说明退出模型里单个系数的稳定性远低于直觉**，也说明为什么原书建议「按专业知识纳入，而不是按 p 值纳入」。

**填补模型与分析模型必须成套：表 6.9。** 前面提到「若分析模型含治疗 × 访视交互，填补模型也要含」。这条要求不是抽象的——原书用表 6.9 把它变成了四个可直接对照的数字。

背景是第 5 讲的**相关结构**：MMRM 可以假定所有受试者的相关矩阵相同（同质，`REPEATED` 不加 `GROUP`），也可以假定两组的相关矩阵不同（异质，加 `GROUP=trt`）。若真实情况是异质而分析假定同质，标准误会被高估或低估。

**填补模型怎么表达这个假定？** 原书说得很具体：在填补模型里加入**治疗 × 基线后结局**的交互项（SAS 片段 6.18 用多个 `MONOTONE REGRESSION` 语句，每个访视结局显式写出，交互项为 `trt` 与之前各访视 TST 的乘积）。

| 分析 / 填补方法 | 估计 | SE | 95% CI | p |
|---|---|---|---|---|
| 填补方法 1（无治疗交互） | 18.74 | 6.42 | 6.14, 31.34 | 0.0036 |
| MMRM 方法 1（不填补），同质相关 | 18.71 | 6.39 | 6.17, 31.26 | 0.0035 |
| 填补方法 4（含治疗交互） | 19.84 | 6.40 | 6.26, 32.4 | 0.0020 |
| MMRM 方法 2（不填补），异质相关 | 19.72 | 6.38 | 7.19, 32.25 | 0.0021 |

四行构成**两组配对**，不是四个独立选项：

| 配对 | 差 | 说明 |
|---|---|---|
| 填补方法 1 vs MMRM 方法 1 | 0.03 分钟 | 两者都假定同质相关 |
| 填补方法 4 vs MMRM 方法 2 | 0.12 分钟 | 两者都假定异质相关 |
| **跨配对**（方法 1 vs 方法 4） | **1.10 分钟** | 相关结构的假定本身带来的差别 |

原书的结论是：

> 用不含治疗 × 结局交互的填补模型所得的 MI 分析结果（填补方法 1），与用等价 MMRM 模型（同质相关矩阵）的基于似然的分析结果（表 6.9 中的 MMRM 方法 1）高度一致。而基于含此类交互的填补模型所得的 MI 结果（填补方法 4）与此前的结果略有差异，但与用异质相关矩阵的 MMRM 模型（MMRM 方法 2）的基于似然的分析结果吻合得很好。

**这张表给了两个可操作的东西：**

1. **一个校验手段**：若 MI 与 MMRM 的结果差得超出随机范围，先怀疑两边的模型没对齐，再怀疑数据。配对内的 0.03 与 0.12 是「对齐良好」的参照量级。
2. **一个数量感**：相关结构的假定值 1.10 分钟——比填补次数从 5 加到 1000 带来的 1.57 分钟还小一点，但**方向是系统性的**，不会随种子消失。

> **教学补充**：这解释了为什么 6.7 节要求「填补模型的详细程度与分析模型相同」。填补模型里少一个交互，分析模型里那个交互就被稀释向零，而且**不会有任何报错**——只是估计值悄悄偏向同质的结果。

### 6.6.2 多元正态性

MCMC 与单调回归都假定多元正态。实践中这条几乎从不成立。原书的态度是**宽松的**：

> 所幸许多模拟研究提供了证据，表明基于正态性的填补对非正态分布仍然相当准确。

具体量级：Schafer (1997) 与 Graham & Schafer (1999) 报告 $n=100$ 时表现良好；Demirtas et al. (2008) 报告 $n=40$ 时表现很差，但样本量大时缺失比例高达 25% 仍可接受。

**要不要做正态化变换？** 原书的回答是**倾向于不做**：

> 方法学文献中目前似乎尚无共识，要说有什么倾向的话，反倒是告诫人们不要使用这类变换。

三条理由：

1. 事先选变换很难——它取决于偏度与峰度，而这些可能无法先验得知；
2. 仅凭观测数据评估偏度也不准，**尤其当缺失系统性地发生在分布的尾部时**；
3. 变换会改变协方差结构，反变换会破坏回归填补所依赖的关联。

如果确实需要处理非正态，原书建议**在分析阶段处理，而不是在填补阶段**：

| 手段 | 作用 |
|---|---|
| 三明治估计量 | 按峰度校正标准误 |
| 自助法 | 不依赖分布假定，直接构造经验抽样分布 |

两者得到的标准误都可以直接塞进 6.4 节的 Rubin 公式。

### 6.6.3 取整与限幅

这一段是纯操作性的，但出错率很高。

#### 什么时候必须取整

| 情形 | 做法 |
|---|---|
| 分类变量 + 单调缺失 | 用 logistic 回归填补，**不会产生小数** |
| 分类变量 + 非单调缺失 | 只能用 MCMC，会产生小数，**必须取整** |
| 连续变量、取值离散但范围大 | **不要取整**（Enders, 2010） |

第二条的「必须」有原因：MCMC 把分类变量当连续变量处理，填出来的可能是 2.37，无法解释。

#### 简单取整的问题

`PROC MI` 的 `ROUND` 选项用 0.5 阈值。原书指出这会带来偏倚，并给了两个改进：

**自适应取整**（Bernaards et al., 2007）：阈值不用固定的 0.5，而是按填补数据的均值用二项分布的正态近似定：

$$\text{threshold} = \Phi^{-1}(\hat\mu_{UR})$$

其中 $\hat\mu_{UR}$ 是未取整填补值的均值。填补值 $\ge$ 阈值取 1，否则取 0。

**直觉**：如果填补值的均值是 0.3，那么按 0.5 阈值取整会让 1 的比例偏低（因为 0.3 附近的值都被判成 0）。自适应阈值把分界点挪到 0.3 对应的 z 值处，使取整后的均值回到 0.3 附近。

#### 哑变量的相容性

这是最容易踩的坑。$C$ 个类别要 $C-1$ 个哑变量，MCMC 各自独立填补，各自独立取整，可能得到「两个哑变量都取 1」——对应两个类别，不相容。

Allison (2002) 的办法：

1. 算 $D_C = 1 - \sum_{c=1}^{C-1} D_c$（参照类别的「得分」）；
2. 在 $D_1,\dots,D_C$ 中取最大者；
3. 该最大值对应的类别就是填补值。

原书的例子：三个类别，填补得 $D_1=-0.10$、$D_2=0.52$。则 $D_3 = 1-(-0.10+0.52)=0.58$。$D_3$ 最大，所以填第三类。

注意这个例子里的 $D_1$ 是负数——MCMC 完全不保证哑变量落在 $[0,1]$ 内。这也是为什么不能简单地「各自取整」。

#### 限幅

填补值可能落在临床不可能的范围（MSS 只能是 0–10，却填出 10.7）。

原书的态度是**谨慎的**：

> 强行把填补值压回允许范围会有何种影响并不清楚，目前的文献中似乎也还没有针对这一问题的正式方法学研究。

两难：

- 留着 → 方差估计不真实（因为出现了不可能的值）；
- 压回去 → 把后验预测分布的尾部往均值拉，**改变填补数据的均值，引入偏倚**。

原书的建议：**若越界比例很小且偏离不大，按原样分析。**

`PROC MI` 的 `MIN`/`MAX` 选项会在越界时重抽，但重抽有限次仍失败就放弃填补并报警。

> **教学补充**：预测均值匹配（PMM）从根上避开了这个问题——它填的是**别人真实观测到的值**，因此永远在范围内。原书附录 6.A 用它填 MSS（0–10），SAS 输出 6.12/6.13 显示回归法越界、PMM 不越界。代价是 PMM 依赖一个池大小 $N_j$（SAS 的 `K`，默认 5）：$N_j$ 太小会加大多重填补之间的相关，太大则削弱模型的作用、可能引入偏倚（Schenker & Taylor, 1996）。

### 6.6.4 MCMC 收敛

原书在这一节的态度非常克制：

> 遗憾的是，在实践中验证收敛并不容易（Cowles and Carlin, 1996）。

**收敛是「收敛到一个分布」**，不是收敛到一个点。所以判据是：轨迹图上围绕某个众数随机散点，**没有系统性趋势**。

三个诊断图：

| 图 | 看什么 | 不收敛的信号 |
|---|---|---|
| 轨迹图（trace plot） | 参数随迭代的变化 | 数百次迭代仍有系统性趋势 |
| 最坏线性函数（WLF）轨迹 | 全部参数的加权标量 | 同上，但更灵敏 |
| 自相关函数图（ACF） | 滞后 $\tau$ 处的自相关 | 滞后增大后仍保持高相关 |

**WLF 是什么？** 它是 $\theta$ 全部参数的一个标量函数，按各参数的收敛速度加权，代表**最慢**的那个方向。参数多的时候，看一条 WLF 曲线比看几十条参数曲线省事。

原书对诊断图的性质有一句很重要的话：

> 使用图形工具有助于察觉不收敛的迹象，却不能用作收敛的证明。

理由：算法可能在一段有限时间内被困在某个局部区域，图上看起来「稳」，但那不是后验分布。

**收敛出问题时怎么办？**

| 原因 | 对策 |
|---|---|
| 变量太多，参数数接近观测数 | 删变量，或用复合指数合并高度相关的变量 |
| 变量间线性相依 | 同上 |
| 系统性缺失模式（两变量总是一起缺） | 协方差矩阵某些元素无法估，删变量 |
| 非信息性先验下不稳 | 改用岭先验（ridge prior），代价是协方差向零偏倚 |

**多条链的作用**：从不同起点跑多条链，看它们是否收敛到同一处。起点通常用 EM 估计，也可以用自助样本（`INITIAL=EM(BOOTSTRAP=b)`）产生**过离散起点**，让链的探索范围更广。

---

## 6.7 预先规定

原书 6.7 节是一张清单，值得原样抄进 SAP 模板。

> 与临床试验中所用的任何分析一样，无论它是主要分析还是敏感性分析，都务必事先把所有细节规定清楚……若在模型或计算设置上留下在若干备选方案之间挑选的可能，就等于为研究揭盲后的操纵行为敞开了大门。

清单分四块：

**（一）填补模型**

- 模型类型或非参数方法（如连续变量用回归）；
- 每个被填补变量的**预测因子**，包括全部附带变量与**交互项**；
- 用户设定参数（如倾向评分的分组数）；
- 填补前对解释变量的变换。

**（二）非单调与单调分别规定**

若两类缺失用不同方法，**必须分别写清**。

**（三）变量次序**

用于建立单调模式的变量次序。原书特别点名：

> 当附带变量中包含基线之后收集的结局，因而必须在每个时间点内对若干变量排出次序时，这一点尤其重要。

这正是演示 6.2 的四种排法——**次序不同，单调性不同，可用的方法就不同**。

**（四）MCMC 选项**

若用 MCMC：

- 单链还是多链；
- 预热迭代数（`NBITER`）；
- 两次填补之间的迭代数（`NITER`）；
- 多链起点的选法（是否过离散）；
- 先验形式；
- **收敛诊断工具，以及不收敛时的预案**。

**（五）其余**

- 填补次数 $M$；
- **每一次调用的随机种子**（部分 MCMC 与后续单调填补各一个）；
- 分析模型（详细程度与填补模型相同）；
- 合并阶段：是否用调整自由度、原假设值、合并前的变换（相关系数、CMH 等）。

原书对最后两条的评价是：

> 事先规定这些细节，不仅能增强人们对分析公正性的信心，也使严格的质量控制成为可能。把确切的填补数目与随机种子这类选项规定下来，独立地重新编制程序就能精确复现结果。

「独立重新编制程序就能精确复现」——这句话是 SAP 写作的实际检验标准。

---

## 案例：一份 MI 分析的 SAP 段落，逐句审

某 III 期失眠症试验的 SAP 草稿，多重填补部分如下。

### 原文

> 缺失数据采用多重填补处理。填补模型纳入治疗组、基线 TST、基线 MSS 以及各次访视的 TST。填补次数为 5。填补后对第 8 周的 TST 基线变化值做 ANCOVA，模型含治疗组与基线 TST。结果用 Rubin 规则合并。

### 逐句问题

| 原文 | 问题 | 应改为 |
|---|---|---|
| 「缺失数据采用多重填补处理」 | 没写缺失机制假定，也没论证 | 明确写 **MAR**，并按第 4 讲的框架给出论证（退出者既往更差 / 轨迹恶化 / 偏倚方向不利于试验组） |
| 「填补模型纳入……各次访视的 TST」 | 没写**次序**，也没写非单调部分怎么处理 | 写明变量次序 `trt, tst_0, mss_0, tst_1, mss_1, …, tst_5, mss_5`；并说明若出现非单调，用 **MCMC 部分填补 + 单调回归** |
| 没写 MSS 的基线后取值 | 表 6.8 显示 `mssc` 对退出高度显著（p=0.0008），漏掉它违背「填补模型 ≥ 分析模型」 | 纳入 `mss_1…mss_5` 作为附带变量 |
| 「填补次数为 5」 | 5 次太小。原书表 6.6 显示 M=5 时估计极差 1.57 分钟、p 极差 0.005 | 改为 **M = 100**（或按缺失受试者百分比，约 20） |
| 没写随机种子 | 无法独立复现 | 写明每次调用的种子 |
| 没写填补方法 | 「回归」还是「PMM」影响很大（MSS 有 0–10 的范围限制） | TST 用回归；MSS 用 **PMM**（避免越界） |
| 没写是否取整 | MSS 是 0–10 的整数评分 | 写明用 PMM（不产生小数，无需取整） |
| 「ANCOVA，模型含治疗组与基线 TST」 | 没写自由度、没写是否调整中心 | 加 **Kenward–Roger**；写明中心合并规则与地理区域因子 |
| 「用 Rubin 规则合并」 | 没写是否用调整自由度 | 写明用 **Barnard–Rubin 调整自由度**（$\nu_0 = 637$） |
| 没有敏感性分析 | — | 按第 4 讲的三层结构（匹配 MI / 完整 MI / MNAR 压力测试），第 7 章展开 |

### 改写版

> **缺失数据与多重填补**。缺失数据按**随机缺失（MAR）**处理。论证如下：（1）本适应证既往试验中，退出者在退出前的 TST 平均比完成者低约 25 分钟，MAR 会依据这些较差的值建模；（2）退出多发生于疗效未达预期者（表 6.8：TST 变化 `tstc` 的 p = 0.0213、MSS 变化 `mssc` 的 p = 0.0008）；（3）本试验两组退出率接近（18% vs 20%），偏倚方向不系统性地有利于试验组。
>
> **填补模型**。变量次序为 `trt, tst_0, mss_0, tst_1, mss_1, tst_2, mss_2, tst_3, mss_3, tst_4, mss_4, tst_5, mss_5`——按访视成组，保留时间顺序并产生单调模式。TST 用**单调回归**填补，MSS 用**预测均值匹配**（`K = 5`）填补，以避免填补值越出 0–10 的范围。每个被填补变量的预测因子为其在列表中**之前的全部变量**。若数据中出现非单调缺失（受试者漏访后返回），先用 **MCMC 部分填补**（`IMPUTE=MONOTONE`，单链，`NBITER=200`，`NITER=100`）消除非单调性，再用上述单调方法填补其余缺失。
>
> **填补次数与种子**。$M = 100$。部分 MCMC 与后续单调填补各指定一个固定随机种子，写于本 SAP 附录。
>
> **分析模型**。对每个填补数据集，以第 8 周 TST 相对基线的变化值为因变量，拟合 ANCOVA，含治疗组、基线 TST、地理区域。分母自由度用 **Kenward–Roger** 近似。附带变量 MSS **不进入**分析模型。
>
> **合并**。按 Rubin 规则合并，采用 **Barnard–Rubin 调整自由度**（完整数据自由度 $\nu_0 = 637$）。报告合并估计、SE、95% CI、p 值，以及 `PROC MIANALYZE` 输出的组内/组间方差、$\hat\lambda$ 与相对效率。
>
> **敏感性分析**。（1）**匹配 MI**：填补模型与分析模型完全一致，验证 MI 与 MMRM 结果一致；（2）**完整 MI**：加入基线后 MSS 与治疗 × 结局交互，对应异质相关结构；（3）**MNAR 压力测试**：按第 7 章的 $\delta$ 调整与对照基准填补。

### 这个案例改了什么

| 维度 | 原文 | 改写版 |
|---|---|---|
| 缺失机制 | 未写 | MAR + 三条论证 |
| 变量次序 | 未写 | 按访视成组，明确列出 |
| 非单调处理 | 未写 | MCMC 部分填补 + 单调回归 |
| 附带变量 | 只有 TST | TST + MSS |
| 填补方法 | 未写 | 回归（TST）+ PMM（MSS） |
| 填补次数 | 5 | 100 |
| 随机种子 | 未写 | 固定并记录 |
| 自由度 | 未写 | Kenward–Roger + Barnard–Rubin |
| 中心 | 未写 | 合并规则 + 地理区域 |
| 合并诊断 | 未写 | 报告 $\hat\lambda$ 与 RE |

> **说明**：本案例的试验设定（失眠症、640 例、第 8 周）取自原书示例数据集的框架，但具体的退出率、疗效差距是**教学构造**，不对应任何真实试验。

---

## 练习

<div class="exercise">
<div class="ex-num">练习 6.1　单一填补错在哪</div>
<p>某试验用 BOCF 处理缺失：退出者的所有基线后缺失值都填成基线值，然后按完整数据分析。</p>
<ol>
<li>这个填补规则本身在临床上可能是合理的。问题出在哪一步？</li>
<li>如果把 BOCF 换成「用基线值填补，但按 $n_{obs}$ 而不是 $n_{total}$ 算标准误」，问题解决了吗？</li>
<li>MI 是怎么解决这个问题的？用一句话说清。</li>
</ol>
<details><summary>展开答案</summary>
<div>
<p><strong>1.</strong> 问题不在「填什么」，而在**填完之后把它当成真实观测**。标准误按 $n$ 个真实观测算，但其中一部分是猜的，于是 SE 被人为压小、Ⅰ 类错误率膨胀。原书的原话是「填补值只不过是不确定的猜测这一事实，在统计推断中没有得到考虑」。</p>
<p><strong>2.</strong> 没有。按 $n_{obs}$ 算 SE 只是把样本量改小，这**不是**在给填补的不确定性建模——它假定「未观测的那部分完全没信息」，这是另一个极端。真正的填补不确定性取决于「用这个模型猜，能猜得多准」，而不是「有多少人缺失」。</p>
<p><strong>3.</strong> MI 生成 $M$ 份略有不同的完整数据，每份给出一个估计；这些估计之间的离散程度（$B$）就是填补不确定性的度量，把它加进总方差（式 6.10）。**用「多次猜测之间的分歧」来量化「猜得有多不准」。**</p>
</div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 6.2　单调性是数据的属性吗</div>
<p>某数据集含 TST 与 MSS 两个终点，各 6 次访视。所有受试者退出后都不再返回。</p>
<ol>
<li>按 `tst_0..tst_5, mss_0..mss_5` 排列，是单调还是非单调？为什么？</li>
<li>按 `tst_0, mss_0, tst_1, mss_1, …` 排列呢？</li>
<li>「所有受试者退出后都不再返回」这个条件，保证了什么？又没保证什么？</li>
</ol>
<details><summary>展开答案</summary>
<div>
<p><strong>1.</strong> **非单调**。因为存在这样的受试者：末次访视的 TST 缺失，但 MSS 完好。按这个次序，他的记录是 `X X X X X · | X X X X X X`——缺失出现在中间。原书 SAS 输出 6.2 就是这个情形。</p>
<p><strong>2.</strong> **单调**。按访视成组后，同一次访视的两个终点相邻。退出者的记录变成 `X X X X X X | · · · · · ·`——缺失只在末尾。原书 SAS 输出 6.3。</p>
<p><strong>3.</strong> 它保证了**每个终点各自的**缺失是单调的（单看 TST 是单调的，单看 MSS 也是）。它**没有**保证**合并后**的变量列表是单调的——因为两个终点的末次观测可能不在同一次访视。这正是「单调性不是数据的属性，而是数据 + 变量次序的属性」。</p>
</div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 6.3　手算 Rubin 规则</div>
<p>某参数在 4 次填补中的估计为 $19.0, 18.2, 19.4, 18.6$，对应的方差为 $36, 40, 38, 42$。</p>
<ol>
<li>算 $\bar Q$、$W$、$B$、$T$、SE。</li>
<li>算 $r$、$\nu_M$、$\lambda$。</li>
<li>若完整数据自由度 $\nu_0 = 200$，算 Barnard–Rubin 的 $\nu_M^*$。</li>
<li>比较用 $\nu_M$ 与 $\nu_M^*$ 时的 95% CI 宽度。</li>
</ol>
<details><summary>展开答案</summary>
<div>
<p><strong>1.</strong> $\bar Q = (19.0+18.2+19.4+18.6)/4 = 18.80$。<br>
$W = (36+40+38+42)/4 = 39.00$。<br>
$B = [(19.0-18.8)^2+(18.2-18.8)^2+(19.4-18.8)^2+(18.6-18.8)^2]/(4-1) = (0.04+0.36+0.36+0.04)/3 = 0.80/3 = 0.2667$。<br>
$T = 39.00 + (1+1/4)\times 0.2667 = 39.00 + 0.3333 = 39.3333$。SE $= \sqrt{39.3333} = 6.272$。</p>
<p><strong>2.</strong> $(1+1/M)B = 1.25 \times 0.2667 = 0.3333$。<br>
$r = 0.3333/39.00 = 0.008547$。<br>
$\nu_M = (4-1)(1+1/0.008547)^2 = 3 \times (118.0)^2 = 3 \times 13924 = 41772$。<br>
这个数大得离谱——因为 $B$ 相对 $W$ 太小。<br>
$\lambda = (r + 2/(\nu_M+3))/(r+1) = (0.008547 + 2/41775)/1.008547 = (0.008547+0.0000479)/1.008547 = 0.008523$。</p>
<p><strong>3.</strong> $\hat\nu_{obs} = (1-r)\nu_0(\nu_0+1)/(\nu_0+3) = (1-0.008547)\times 200\times 201/203 = 0.99145 \times 198.03 = 196.34$。<br>
$\nu_M^* = [1/41772 + 1/196.34]^{-1} = [0.00002394 + 0.005093]^{-1} = 1/0.005117 = 195.4$。<br>
**关键**：$\nu_M^*$ 几乎完全由 $\nu_0$ 决定，$\nu_M$ 那项可以忽略。</p>
<p><strong>4.</strong> $t_{0.975, 41772} \approx 1.9600$；$t_{0.975, 195} \approx 1.9721$。<br>
CI 半宽：$1.9600\times 6.272 = 12.293$；$1.9721\times 6.272 = 12.369$。<br>
差 0.076，约 0.6%。**方向永远是调整后更宽**——这就是原书表 6.4 前两行的现象（6.16,31.32 → 6.14,31.34）。</p>
<p><strong>补充</strong>：本例的 $\nu_M = 41772$ 远超 $\nu_0 = 200$，正是原书说的「不恰当地过大的自由度」。$\nu_M$ 完全不看样本量，这是它的结构性缺陷。</p>
</div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 6.4　M 该取多少</div>
<p>某试验 $\hat\lambda = 0.45$，计划用 $M = 5$。</p>
<ol>
<li>算 RE。这个数看起来可接受吗？</li>
<li>原书为什么说这个数可能具有误导性？</li>
<li>若改用 $M = 50$，RE 变成多少？提升有多大意义？</li>
<li>除了 RE，还有什么判据可以用来定 $M$？</li>
</ol>
<details><summary>展开答案</summary>
<div>
<p><strong>1.</strong> $RE = (1+0.45/5)^{-1} = 1/1.09 = 0.9174$。看起来只损失 8.3%，似乎可接受。</p>
<p><strong>2.</strong> 因为 $\hat\lambda$ 本身就是用 $B$ 估出来的，而 $B$ 在小 $M$ 下只有 $M-1$ 个自由度。**用一个不稳的 $\hat\lambda$ 算出的 RE 说「稳定」，是循环论证。** 原书的原话：「可能提供一种误导性的印象，仿佛较小的 M 就已使相对效率趋于稳定。」</p>
<p><strong>3.</strong> $RE = (1+0.45/50)^{-1} = 1/1.009 = 0.9911$。从 0.917 到 0.991，期望效率提升 7.4 个百分点。<br>
但**真正有意义的提升不在 RE 上，而在跨运行的稳定性上**：原书表 6.6 显示 M=5 时估计极差 1.57 分钟，M=1000 时 0.13 分钟。</p>
<p><strong>4.</strong> 三个判据，按可靠性排序：<br>
（1）**跨随机种子的稳定性**——最直接，也最贴近实际关切（p 值会不会跨过 0.05）；<br>
（2）**$\hat\lambda$ 是否随 $M$ 稳定下来**——若 $\hat\lambda$ 还在变，说明 $M$ 不够；<br>
（3）**经验法则**：$M \approx$ 有缺失的受试者百分比（White et al., 2011）。<br>
原书推荐 20–100，缺失信息极大时更高。</p>
</div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 6.5　为什么 CMH 要先变换</div>
<p>某试验用 CMH 检验比较两组的应答率，$df = 1$，合并后的 CMH 统计量为 0.1182。</p>
<ol>
<li>为什么不直接把 5 次填补的 CMH 统计量平均？</li>
<li>Wilson–Hilferty 变换后，标准误应该取多少？为什么？</li>
<li>若把 $df = 1$ 换成 $df = 6$，变换的精度会变好还是变差？</li>
</ol>
<details><summary>展开答案</summary>
<div>
<p><strong>1.</strong> 因为 Rubin 规则要求 $\hat Q^m$ 近似正态，而卡方分布在 $df$ 小时**高度右偏**（$df=1$ 时尤其严重）。直接平均会：<br>
（a）把偏态当成抽样误差，合并方差被低估；<br>
（b）均值的抽样分布不是正态，t 检验与 CI 都失去依据。</p>
<p><strong>2.</strong> **1.0**。因为 WH 变换已经完成了标准化——变换后的量近似 $N(0,1)$，其标准差就是 1。原书 SAS 片段 6.13 里写的正是 `cmh_sterr_wh = 1.0;`。若漏掉这一步，合并的方差就全错了。</p>
<p><strong>3.</strong> **变好**。卡方分布随 $df$ 增大迅速趋于正态（中心极限定理式的效应），WH 变换的近似误差随之减小。$df=1$ 是最坏情形——本教程 R 脚本在 $df=1$ 下实测：CMH = 0.1182 时，卡方上侧 p 是 0.7310，WH 后正态上侧 p 是 0.7287，差 0.0023。这个量级说明 $df=1$ 时变换仍可用，但已是精度的下限。</p>
</div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 6.6　填补模型与分析模型</div>
<p>某试验的主要终点是第 24 周的 HbA1c 变化。填补模型纳入了基线 HbA1c、治疗组、第 4/8/12/16/20 周的 HbA1c，以及「是否发生低血糖事件」。分析模型只有治疗组与基线 HbA1c。</p>
<ol>
<li>「是否发生低血糖事件」该不该进填补模型？该不该进分析模型？</li>
<li>如果分析模型要加「治疗 × 基线 HbA1c」交互，填补模型需要改吗？</li>
<li>如果分析模型要按中心分层，而中心有 40 个、每中心约 15 人，填补模型怎么处理中心？</li>
</ol>
<details><summary>展开答案</summary>
<div>
<p><strong>1.</strong> **该进填补模型，不该进分析模型。** 理由：低血糖事件很可能同时与「退出」和「HbA1c 的后续轨迹」相关，是典型的附带变量。放进填补模型能提高填补精度、让 MAR 假定更可信。但数据完整时它本来就不该进主要分析模型（它不是方案规定的协变量），放进分析模型会稀释治疗效应。这正是 6.1.5 节「填补模型 ≠ 分析模型」的标准应用。</p>
<p><strong>2.</strong> **需要。** 「填补模型至少要与分析模型一样复杂」。若分析模型有治疗 × 基线交互，填补模型却没有，那么填补出来的数据里这个交互被稀释，分析时估不出来。原书 6.6.1 节末尾专门讲了这一点。</p>
<p><strong>3.</strong> 这是 MCMC 的典型困境：MCMC 不允许 `CLASS`，40 个中心要 39 个哑变量，加上其他变量后参数数可能逼近观测数，**协方差矩阵估不出来、链不收敛**。原书的建议是分两步：<br>
（1）MCMC 部分填补时**不纳入中心**（只填造成非单调的那部分）；<br>
（2）后续的单调回归填补**纳入中心**（那里允许 `CLASS`，可以按中心建效应）。<br>
原书的原话：「当中心数目很多时，可以计划在用于部分 MCMC 填补的多元正态模型中不纳入这一效应，而在对剩余缺失数据作单调回归填补时纳入它。」</p>
</div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 6.7　退出模型读表</div>
<p>原书表 6.8 的纵向 logistic 退出模型中，`TRT (=2)` 的 p = 0.1587，`tstc` 的 p = 0.0213（估计 −0.0029），`mssc` 的 p = 0.0008（估计 0.2056）。</p>
<ol>
<li>「治疗对退出没有显著影响」这个结论，能不能推出「两组退出率相同」？</li>
<li>若某受试者第 4 周的 TST 比基线改善 50 分钟，其对退出概率的效应（logit 尺度）是多少？</li>
<li>这两个系数（`tstc` 与 `mssc`）同时显著，对第 7 章的 MNAR 分析意味着什么？</li>
</ol>
<details><summary>展开答案</summary>
<div>
<p><strong>1.</strong> **不能。** 这是「调整后」与「边际」的差别。<code>TRT</code> 的系数是在调整了性别、年龄、基线 TST、基线 MSS、TST 变化、MSS 变化之后的**条件效应**。两组的边际退出率可以不同，而调整后治疗项不显著——因为组间差异被协变量解释了。本教程的模拟正好演示了这一点：设定的真实治疗效应是 0.27，但估出 −0.06、p = 0.78。</p>
<p><strong>2.</strong> $-0.0029 \times 50 = -0.145$（logit 尺度）。换成 OR 是 $e^{-0.145} = 0.865$——退出几率降低约 13.5%。</p>
<p><strong>3.</strong> 意味着**退出是由疗效驱动的**：TST 改善越大越不容易退出，MSS 恶化越大越容易退出。这有两层含义：<br>
（a）**MAR 假定变得有内容**——给定停药前的疗效，停药后的结局与停药本身无关。这不是一句空话，而是一个可以被第 7 章检验的假定；<br>
（b）**MNAR 的方向可以论证**——若停药者是因为疗效不足而退出，那么他们的真实结局应当比 MAR 预测的更差，至少对试验组是如此。第 7 章的 $\delta$ 调整正是把这一临床判断变成可计算的偏移。</p>
</div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 6.8　取整的边界</div>
<p>某量表总分 0–60，条目均为整数，总分必为整数。填补用回归法，产生小数。</p>
<ol>
<li>分析时把总分当连续变量，要不要取整？</li>
<li>若量表被二分为「应答 / 未应答」（阈值 50% 改善），填补该怎么做？</li>
<li>MCMC 填补一个 4 类别变量，产生 $D_1=0.9$、$D_2=0.8$、$D_3=0.1$。按 Allison 的方法，该填第几类？</li>
</ol>
<details><summary>展开答案</summary>
<div>
<p><strong>1.</strong> **不要取整。** 原书引 Enders (2010)：「当某个变量的取值离散但范围较大、且打算在分析阶段作为连续变量来分析时，取整并非必要，一般也不作推荐。」取整会引入偏倚（Horton et al., 2003; Allison, 2005; Bernaards et al., 2007; Yucel et al., 2008），而 0–60 的范围足够大，小数并无实际危害。</p>
<p><strong>2.</strong> 两种做法，优先第一种：<br>
（a）**对二分变量本身做 logistic 回归填补**（单调缺失时）。这样填出来的一定是 0/1，无需取整。<br>
（b）若必须先填连续总分再二分，则要意识到：**二分后的比例与连续尺度上的均值不保证一致**，且二分引入的信息损失会让填补的方差被低估。<br>
原书 6.6.3 节的准则：「当分类数据需要被填补、且打算随后用分类方法分析时，应当用 logistic 回归来填补单调缺失值。」</p>
<p><strong>3.</strong> $D_4 = 1 - (0.9+0.8+0.1) = 1 - 1.8 = -0.8$。<br>
四个值中 $D_1 = 0.9$ 最大，所以填**第一类**。<br>
注意：$D_1+D_2+D_3 = 1.8 > 1$，如果各自独立取整会得到「三个哑变量都是 1」——完全不相容。Allison 的方法用「取最大」避开了这个问题。</p>
</div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 6.9　找出一处反例</div>
<p>某 SAP 写道：「填补模型纳入全部基线后 TST 值。填补 5 次。用 Rubin 规则合并。」审阅者认为这三点都没问题。请逐条判断，并说明哪一条最可能造成实际后果。</p>
<details><summary>展开答案</summary>
<div>
<p><strong>（1）「纳入全部基线后 TST 值」——不完整，但不一定错。</strong> 缺了三样：变量次序（决定单调性）、非单调部分的处理、附带变量。若数据是单调的，且分析模型也只有 TST，这条勉强够用。但若分析模型含治疗 × 访视交互，填补模型就**必须**含这个交互，否则违反「填补模型 ≥ 分析模型」。</p>
<p><strong>（2）「填补 5 次」——过时。</strong> 按原书表 6.6，M=5 时估计极差可达 1.57 分钟、p 值极差 0.005。若真实 p 在 0.04 附近，这个抖动足以改变结论。</p>
<p><strong>（3）「用 Rubin 规则合并」——不完整。</strong> 没写是否用调整自由度。若 $\nu_0$ 较小（比如 100 以下）而缺失比例也小，不调整会给出偏窄的 CI、偏小的 p。</p>
<p><strong>最可能造成实际后果的是（2）。</strong> 理由：<br>
（a）它是**随机**的——换个种子结论可能就变，而这种不确定性不会出现在任何一份报告里；<br>
（b）它**不可复现**——SAP 没写种子，别人重跑得到不同结果；<br>
（c）（1）和（3）的后果是**系统性的、可预测的**（偏倚方向明确、CI 偏窄），审阅者容易察觉；而（2）的后果是「结果恰好落在了显著这一侧」，事后无法分辨。<br>
原书 6.7 节之所以把「填补次数」与「随机种子」并列写进必填清单，正是因为这个。</p>
</div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 6.10　MI 与 MMRM 什么时候给出不同答案</div>
<p>原书表 6.9 显示：MI（无交互）18.74 / MMRM（同质相关）18.71；MI（含交互）19.84 / MMRM（异质相关）19.72。</p>
<ol>
<li>这两对数字说明什么？</li>
<li>如果 MI 用「无交互」的填补模型，但分析时用「异质相关」的 MMRM，会发生什么？</li>
<li>这个现象对 SAP 写作有什么直接含义？</li>
</ol>
<details><summary>展开答案</summary>
<div>
<p><strong>1.</strong> 说明**MI 与 MMRM 在模型对应时会给出几乎相同的答案**（18.74 vs 18.71，差 0.03；19.84 vs 19.72，差 0.12）。这不是巧合：两者都在 MAR 下、用同一组变量、表达同一组关系时，理论上应当一致（MI 在 $M=\infty$ 时与极大似然等价）。**这个一致性本身就是一个有用的校验**——若两者差很多，说明填补模型与分析模型不匹配。</p>
<p><strong>2.</strong> 会产生**模型不匹配**：填补模型假定同质相关（因为没含治疗 × 结局交互），分析模型却假定异质相关。结果是分析模型要估的那个异质结构，在填补数据里**没有被保住**——第 5 讲的「稀释」效应。估计值会偏向同质的结果（约 18.7），而分析模型的 SE 却按异质结构算，两边都不对。</p>
<p><strong>3.</strong> 三条：<br>
（a）**填补模型与分析模型必须成套设计**。表 6.9 的四行其实是两组配对，不是四个独立选项。<br>
（b）**若主分析用 MMRM，敏感性分析用 MI，两者的模型要逐项对齐**——否则「差异」里混进了模型不匹配，无法归因于缺失机制。<br>
（c）**反过来，这个配对关系也是诊断工具**：若 MI 与 MMRM 的结果差得超出随机范围，先怀疑模型没对齐，再怀疑数据。</p>
</div>
</details>
</div>

---

## 英汉术语

| 中文 | English | 说明 |
|---|---|---|
| 多重填补 | multiple imputation (MI) | 用 $M$ 组值填缺失，分别分析后合并。 |
| 单一填补 | single imputation | LOCF、BOCF 等，填一个值当真实观测。 |
| 填补模型 | imputation model | 用于预测缺失值的模型。 |
| 实质模型 / 分析模型 | substantive model / analysis model | 用于分析填补数据的模型。 |
| 适当填补 | proper imputation | 满足 Rubin 三条原则的填补。 |
| 填补间方差 | between-imputation variance ($B$) | $M$ 个估计的离散程度。 |
| 填补内方差 | within-imputation variance ($W$) | $M$ 个方差估计的均值。 |
| 总方差 | total variance ($T$) | $W+(1+1/M)B$。 |
| 方差相对增幅 | relative increase in variance ($r$) | $(1+1/M)B/W$。 |
| 信息缺失比例 | fraction of missing information ($\lambda$) | 缺失导致的信息损失比例。 |
| 相对效率 | relative efficiency (RE) | $(1+\lambda/M)^{-1}$。 |
| 单调缺失 | monotone missingness | 缺失只成块出现在记录末尾。 |
| 非单调缺失 | non-monotone missingness | 缺失可出现在记录中间。 |
| 序贯单变量填补 | sequential univariate imputation | 按变量次序逐个填。 |
| 完全条件设定 | fully conditional specification (FCS) | 序贯方法用于非单调数据的推广。 |
| 联合多变量填补 | joint multivariate imputation | 对整个多元分布抽样。 |
| 马尔可夫链蒙特卡洛 | Markov chain Monte Carlo (MCMC) | 数据增强算法。 |
| 数据增强 | data augmentation | I 步与 P 步交替。 |
| 填补步 / 后验步 | I-step / P-step | 分别抽缺失值与抽参数。 |
| 预热 | burn-in | 收敛前的迭代，不用于 MI。 |
| 抽稀 | thinning out | 每隔 $k$ 次迭代取一个样本。 |
| 最坏线性函数 | worst linear function (WLF) | 收敛最慢方向的标量投影。 |
| 预测均值匹配 | predictive mean matching (PMM) | 从最近的 $N_j$ 个观测者中抽一个真实值。 |
| 倾向评分 | propensity score | 缺失概率的估计，用于分组后自助抽样。 |
| 判别函数法 | discriminant function method | 名义分类变量 + 连续协变量。 |
| 附带变量 / 辅助变量 | ancillary / auxiliary variable | 与缺失或结局相关、但不进分析模型的变量。 |
| 自适应取整 | adaptive rounding | 阈值用 $\Phi^{-1}(\hat\mu_{UR})$ 而非 0.5。 |
| 哑元编码 | dummy coding | $C$ 类 → $C-1$ 个 0/1 变量。 |
| 岭先验 | ridge prior | 使协方差向零偏倚的先验，用于收敛困难时。 |
| 过离散起点 | over-dispersed starting points | 用自助样本产生多样化的链起点。 |
| Wilson–Hilferty 变换 | Wilson–Hilferty transformation | 卡方 → 正态的立方根变换。 |
| Fisher $z$ 变换 | Fisher's $z$ transformation | 相关系数 → 正态。 |
| Barnard–Rubin 调整自由度 | Barnard–Rubin adjusted degrees of freedom | $\nu_M^*$，不超过 $\nu_0$。 |
| 非可折叠性 | non-collapsibility | 边际 OR ≠ 条件 OR。 |
| 可忽略性 | ignorability | MAR + 参数独立，缺失机制可忽略。 |

---

## 易错点

- **把 RE 当成「M 够不够」的唯一判据。** RE 在小 M 下是用不稳的 $\hat\lambda$ 算出来的，它「稳定」是假象。真正的判据是跨随机种子的结果波动（原书表 6.6：M=5 时估计极差 1.57 分钟）。Graham et al. (2007) 明确建议 20–100。

- **以为单调性是数据的固有属性。** 同一批观测，换个 VAR 语句次序就翻转（演示 6.2）。这是原书用四个 SAS 输出反复演示的原因。

- **以为「填补模型可以很随意」。** 它至少要与分析模型一样复杂——包括交互项。漏掉一个交互，分析时就估不出它，而且**不会有任何报错**。

- **把式 (6.10) 写成 $1+\frac{1}{M-1}$。** 原书印刷版就是这么印的（见上面的问题记录），但正确形式是 $1+\frac{1}{M}$。$M=5$ 时两者差 4%。

- **以为 $\nu_M$ 大就是好事。** $\nu_M$ 完全不看样本量，可能给出远超 $\nu_0$ 的值。Barnard–Rubin 的修正就是把它压回 $\nu_0$ 以下。

- **分类结局不做变换直接合并。** CMH 统计量、相关系数、比值比都需要先正态化。WH 变换后**标准误要设成 1.0**——这一步最容易漏。

- **对填补值取整取错了场合。** 分类变量必须取整（或用 logistic 填补），连续变量（即使取值离散）**不要**取整。

- **哑变量各自独立取整。** 会产生「多个类别同时被选中」的不相容结果。用 Allison 的「取最大」法。

- **用 t 检验的 p 值筛填补模型的变量。** 多重检验会造出假阳性，事件数少时又会漏掉真信号。原书的建议是：**按专业知识纳入，不按 p 值纳入**。

- **以为 MCMC 收敛了就能随便取相邻迭代。** 相邻迭代高度相关，必须抽稀（`NITER`）或开多条链。

- **以为「收敛」= 参数不再变。** MCMC 收敛到的是**分布**，不是点。轨迹图上应看到围绕众数的随机散点。

- **把 MI 的 $M$ 当成样本量。** $M$ 增加只减少填补的随机误差，不增加信息量。$\lambda$ 不随 $M$ 变化。

- **以为 MI 与 MMRM 必然不同。** 模型对应时两者几乎相同（表 6.9：18.74 vs 18.71）。差很多说明模型没对齐。

- **SAP 里不写随机种子。** 原书把这一条与填补次数并列写进必填清单，理由是「独立重新编制程序就能精确复现」。

- **用「填补 5 次」作为默认。** 这是 SAS `PROC MI` 的默认值，不是推荐值。原书明确说 20–100。

---

## 复习清单

- [ ] 我能说明单一填补错在「填完之后当真实观测」，而不是「填的值不对」。
- [ ] 我能说出 MI 与 MMRM 的两点差别（显式填补、后验抽样），以及第三点实务差别（附带变量可以只进填补模型）。
- [ ] 我能复述「适当填补」的三条原则，并解释第三条为什么要求填补模型 ≥ 分析模型。
- [ ] 我能说出三步流程中哪一步不依赖填补方法（分析与合并）。
- [ ] 我能判断一个数据集是单调还是非单调，并说明这是「数据集 + 变量次序」的属性。
- [ ] 我能解释为什么「TST 全部在前、MSS 全部在后」会破坏单调性。
- [ ] 我能说明序贯单变量方法为什么只对单调数据合法。
- [ ] 我能写出回归填补的三步（抽 $\sigma$、抽 $\beta$、加 $z\sigma$），并解释最后一项为什么不能少。
- [ ] 我能说明 MCMC 的 I 步与 P 步，以及「收敛到分布」的含义。
- [ ] 我能解释为什么相邻迭代的样本不能直接用于 MI。
- [ ] 我能默写 Rubin 的四个公式（$\bar Q$、$W$、$B$、$T$）。
- [ ] 我能解释 $1+1/M$ 这个因子的来源。
- [ ] 我能说明 $\nu_M$ 为什么介于 $M-1$ 与 $\infty$ 之间。
- [ ] 我能说明 Barnard–Rubin 修正解决什么问题，以及 $\nu_M^*$ 为什么永不超过 $\nu_0$。
- [ ] 我能计算 RE，并解释为什么小 M 的 RE 有误导性。
- [ ] 我能说出原书推荐的 $M$ 范围（20–100）与三条经验法则。
- [ ] 我能解释表 6.6 的两组数字说明什么（估计极差 1.57 → 0.13）。
- [ ] 我能说明 CMH 统计量合并前为什么必须做 WH 变换，以及变换后标准误为什么取 1.0。
- [ ] 我能解释表 6.5 的六个数字为什么不能互推（调整协变量不同、尺度不同、OR 不可折叠）。
- [ ] 我能说出填补模型该纳入的三类变量（缺失预测因子、结局相关变量、交互项）。
- [ ] 我能解释表 6.8 的 `tstc` 与 `mssc` 同时显著意味着什么。
- [ ] 我能说明为什么「按 p 值筛变量」是错的做法。
- [ ] 我能说明非正态时原书为什么倾向于「不变换」，以及在分析阶段可以做什么。
- [ ] 我能说出取整的三种场合（必须、不要、自适应）。
- [ ] 我能用 Allison 的方法处理哑变量的相容性。
- [ ] 我能列出 MCMC 收敛的三种诊断图，并说明为什么图形不能证明收敛。
- [ ] 我能复述 SAP 必填的十项内容，并说出「随机种子」为什么在其中。

> **下一讲**：[第 7 章　非随机缺失假设下的分析](07-mnar.html) —— 这一讲的所有工具都是为下一讲准备的。第 7 章要回答的是：如果 MAR 不成立，我们怎么把「不成立的方式」变成一个可计算、可辩护、可预先规定的分析。技术上是给 MI 的填补阶段加一层**偏移**，但真正的难点在于——**偏移量从哪来，凭什么**。
