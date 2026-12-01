# 第 3 章　似然与贝叶斯方法：导论与概述

> 原书第 3 章，印刷页 49–52（PDF 物理页 74–77）。作者：Michael G. Kenward、Geert Molenberghs、Geert Verbeke。这是第 2 部分（似然与贝叶斯方法）的短导言，只有 4 页，但把整个 Part 的语言一次说清。
> 本章记号：数据模型参数 $\theta$，缺失机制参数 $\psi$；观测数据写作 $Y_i^{o}$，缺失部分 $Y_i^{m}$。第 1 章用 $\gamma=(\beta',\alpha')'$ 表示数据参数，本章改用 $\theta$，两者对应。

## 学习目标

读完这一讲，你应该能够：

1. 写出全数据似然 $L^{*}$ 与观测数据似然 $L$，说明为什么推断必须以后者为基础。
2. 写出观测数据密度的积分表达 (3.2)，并说明积分掉的是什么。
3. 在 MAR 下把观测数据似然分解为 (3.3)，指出两个因子各自依赖哪个参数。
4. 说清「可分性条件」= MAR + $\theta$ 与 $\psi$ 参数空间为乘积空间；解释为什么可忽略分析在计算上与非缺失情形一样简单。
5. 说出可忽略性推导中「观测信息而非期望信息」的含义，并给出一个数值例子。
6. 列出原书关于可忽略性的五条评注，并解释每一条的实践后果。
7. 解释「每个 NMAR 模型都有一个拟合相同的 MAR 对应物」（Molenberghs et al. 2008）对敏感性分析的含义。
8. 说明非单调缺失下为什么预测模型必然是模式特异的，以及这对推断目标的影响。
9. 说出联合模型（纵向 + 事件时间）与共享参数模型的关系。
10. 说明为什么退出可以看作生存过程的离散版本。
11. 用贝叶斯公式算一个正态均值、方差已知的后验，并说明先验强度的影响。
12. 复述第 2 部分（第 3–6 章）的路线：本章导言、选择/模式混合/共享参数、贝叶斯方法、联合模型。

## 先修检查

- **第 1 章**：MCAR/MAR/NMAR、可忽略性、观测数据似然。本讲会把它们写成更形式化的式子。
- **似然**：$L(\theta)\propto f(\text{data}\mid\theta)$；对数似然；MLE 与观测信息。
- **贝叶斯**：先验、后验、共轭正态、「后验 ∝ 似然 × 先验」。
- **参数空间**：知道「两个参数不相交/变异独立」是什么意思。

本章公式不多，但每个式子都在后续章节反复使用。建议把 (3.1)–(3.3) 抄一遍，标出每步用了什么假定。

---

## 3.1 似然推断与贝叶斯推断及可忽略性

### 3.1.1 本章在全书中的位置

原书第 1 章给了三组概念：

1. **缺失机制**：MCAR、MAR、NMAR；
2. **联合模型框架**：选择模型、模式混合模型、共享参数模型；
3. **推断途径**：似然与贝叶斯、逆概率加权、多重填补。

第三组分类对应本书的第 2、3、4 部分。本部分（第 2 部分，第 3–6 章）处理**似然与贝叶斯途径**。本章是这部分的导言：它不引入新方法，而是把「可忽略性」这一个概念写成可操作的形式，并说明后续三章各自处理什么。

### 3.1.2 全数据似然与观测数据似然

无论似然还是贝叶斯，推断都建立在「结局与缺失机制的完整联合分布」上。第 $i$ 个个体的**全数据似然**贡献为

$$
L^{*}(\theta,\psi\mid X_i,Y_i,R_i)\propto f(Y_i,R_i\mid X_i,\theta,\psi).
$$

但推断只能以观测到的内容为基础。于是全数据似然 $L^{*}$ 被**观测数据似然** $L$ 取代：

$$
L(\theta,\psi\mid X_i,Y_i^{o},R_i)\propto f(Y_i^{o},R_i\mid X_i,\theta,\psi),
\tag{3.1}
$$

其中

$$
f(Y_i^{o},R_i\mid X_i,\theta,\psi)
=\int f(Y_i,R_i\mid X_i,\theta,\psi)\,dY_i^{m}
=\int f(Y_i^{o},Y_i^{m}\mid X_i,\theta)\,f(R_i\mid Y_i^{o},Y_i^{m},\psi)\,dY_i^{m}.
\tag{3.2}
$$

(3.2) 的第二行用了「数据模型与缺失模型分别参数化」：$f(Y\mid X,\theta)$ 是结局模型，$f(R\mid Y,\psi)$ 是缺失模型。积分掉的是 $Y_i^{m}$，也就是我们看不到的那部分。

**与第 1 章 (1.5) 的关系**：第 1 章在 MAR 下直接写出 $L(\gamma)=\prod f(Y_i^{o}\mid X_i,\gamma)$；本章先写出一般形式 (3.2)，再在 MAR 下化简。这样能看清「MAR 到底省掉了什么」。

### 3.1.3 MAR 下的分解

MAR 下 $f(R_i\mid Y_i^{o},Y_i^{m},\psi)=f(R_i\mid Y_i^{o},\psi)$，与 $Y_i^{m}$ 无关，可以提出积分：

$$
\begin{aligned}
f(Y_i^{o},R_i\mid X_i,\theta,\psi)
&=\int f(Y_i^{o},Y_i^{m}\mid X_i,\theta)\,f(R_i\mid Y_i^{o},\psi)\,dY_i^{m}\\
&=f(Y_i^{o}\mid X_i,\theta)\,f(R_i\mid Y_i^{o},\psi).
\end{aligned}
\tag{3.3}
$$

似然分解为两个因子：第一个只依赖 $\theta$，第二个只依赖 $\psi$。把 (3.3) 左端也分解，可写成

$$
f(Y_i^{o}\mid X_i,\theta,\psi)\,f(R_i\mid Y_i^{o},\theta,\psi)
=f(Y_i^{o}\mid X_i,\theta)\,f(R_i\mid Y_i^{o},\psi).
$$

**可分性条件**：若进一步假设 $\theta$ 与 $\psi$ 不相交（也称变异独立），即完整参数 $(\theta',\psi')'$ 的参数空间是 $\theta$ 的参数空间与 $\psi$ 的参数空间之积，则推断可以只基于边际观测数据密度 $f(Y_i^{o}\mid X_i,\theta)$。这就是**可分性条件**（separability condition），形式推导见 Rubin (1976)。

**实用含义**（原书第 50 页）：可忽略的似然分析或贝叶斯分析，在计算上与相应的非缺失数据分析一样简单。你只需要为 $Y\mid X$ 建模型、拟合、推断；缺失机制不进入似然。

### 3.1.4 五条评注

原书给出五条，每条都值得单独记：

**第一，用观测信息，不用期望信息。** 作似然分析时应使用观测信息矩阵 $I_{\mathrm{obs}}(\hat\theta)$，而不是期望信息 $I_{\mathrm{exp}}(\hat\theta)$（Kenward and Molenberghs 1998），尽管差异通常很小。直观地说，观测信息是「实际观测到的数据的曲率」，期望信息是「假如数据完整时的平均曲率」；有缺失时两者不同，用错会低估标准误。

**第二，忽略缺失机制 = 假定对机制本身没有科学兴趣。** 如果研究问题就是「谁更容易退出、为什么」，那就不能忽略机制，而应直接把模型拟合到 $R$ 上。

**第三，NMAR 几乎从不能被排除。** 无论可忽略分析多方便，都应考虑 NMAR 机制可能造成的影响。第 4、5 章分别在似然与贝叶斯框架下展开。

**第四，任何特定的 NMAR 模型都无法给出确定性分析。** 因为关于未观测内容有不可避免的不确定性。即使数据在设计上平衡，记录下来的不完全版本也可能造成不平衡，使推断更依赖正确设定的建模假定。这正是敏感性分析（第 5 部分）与半参数方法（第 3 部分）的主要动因。

**第五，非单调缺失下 MAR 的解释不直接。** 单调缺失时 MAR 与可忽略性解释相对直接；非单调时未必（Robins and Gill 1997; Molenberghs et al. 2008）。此时「给定观测内容对未观测内容的预测模型」必然是**模式特异的**（pattern-specific）：每个缺失模式有自己的条件分布。这对某些推断目标不是问题（例如只关心均值），但对需要完整联合分布的目标是问题。需要时，可以对结局与缺失机制联合建模（第 4–5 章）。

### 交互演示：图 3.1

```html
<div class="viz" data-viz id="viz-03-factor">
  <div class="viz-head">
    <p class="viz-title">图 3.1　MAR 下加权修正有效，NMAR 下修正失效</p>
    <p class="viz-sub">教学构造（非原书数据）。Y1、Y2 二值，四格联合概率固定为 (0.30, 0.15, 0.20, 0.35)；R 由 logistic(a + 0.8·Y1 + δ·Y2) 生成，每个 δ 校准总观测率为 70%。δ=0 即 MAR。纵轴为 E[Y2] 的估计减真值 0.45。</p>
  </div>
  <div class="viz-body">
    <div class="viz-controls">
      <div class="ctl">
        <label for="v03-delta">R 对 Y2 的依赖 δ <output id="v03-delta-out">1.2</output></label>
        <input type="range" id="v03-delta" min="0" max="2" step="0.1" value="1.2">
      </div>
    </div>
    <div id="v03-fact-fig"></div>
    <div class="viz-readout prose" id="v03-readout"></div>
    <div class="viz-legend">
      <span class="item"><span class="swatch" style="background:var(--series-2)"></span>完整病例均值</span>
      <span class="item"><span class="swatch" style="background:var(--series-1)"></span>IPW（按 Y1 拟合倾向）</span>
      <span class="item"><span class="swatch" style="background:var(--ink-3)"></span>无偏线（真值 0.45）</span>
    </div>
  </div>
</div>
<script>
(function () {
  function init() {
    var host = document.getElementById("v03-fact-fig");
    var sl = document.getElementById("v03-delta");
    var out = document.getElementById("v03-delta-out");
    var rd = document.getElementById("v03-readout");
    if (!host || !window.MDM) return;

    var P = [
      { y1: 1, y2: 1, p: 0.30 },
      { y1: 0, y2: 1, p: 0.15 },
      { y1: 1, y2: 0, p: 0.20 },
      { y1: 0, y2: 0, p: 0.35 }
    ];
    var TRUE = 0.45;
    function logistic(x) { return 1 / (1 + Math.exp(-x)); }

    function est(delta) {
      var lo = -8, hi = 8, mid, s, i;
      for (var it = 0; it < 60; it++) {
        mid = (lo + hi) / 2; s = 0;
        for (i = 0; i < P.length; i++) s += P[i].p * logistic(mid + 0.8 * P[i].y1 + delta * P[i].y2);
        if (s > 0.7) hi = mid; else lo = mid;
      }
      var a = (lo + hi) / 2, r = [];
      for (i = 0; i < P.length; i++) r.push(logistic(a + 0.8 * P[i].y1 + delta * P[i].y2));
      var p11 = P[0].p, p01 = P[1].p, p10 = P[2].p, p00 = P[3].p;
      var r11 = r[0], r01 = r[1], r10 = r[2], r00 = r[3];
      var r1m = (p11 * r11 + p10 * r10) / (p11 + p10);
      var r0m = (p01 * r01 + p00 * r00) / (p01 + p00);
      var cc = (p11 * r11 + p01 * r01) / 0.7;
      var ipw = p11 * r11 / r1m + p01 * r01 / r0m;
      return { delta: delta, r11: r11, r10: r10, r1m: r1m, r0m: r0m,
               cc: cc, ipw: ipw, bcc: cc - TRUE, bipw: ipw - TRUE };
    }

    var grid = [], k;
    for (k = 0; k <= 50; k++) grid.push(est(k * 0.04));
    var ptsCC = grid.map(function (d) { return [d.delta, d.bcc]; });
    var ptsIPW = grid.map(function (d) { return [d.delta, d.bipw]; });

    function draw() {
      var delta = parseFloat(sl.value);
      out.textContent = delta.toFixed(1);
      var d = est(delta);

      var C = new MDM.Chart(host, {
        height: 330,
        margin: { top: 26, right: 118, bottom: 52, left: 68 },
        xDomain: [0, 2], yDomain: [-0.02, 0.14],
        xTickValues: [0, 0.5, 1, 1.5, 2],
        yTickValues: [-0.02, 0, 0.04, 0.08, 0.12],
        xLabel: "δ：R 对 Y2 的依赖强度（δ = 0 即 MAR）",
        yLabel: "估计值 − 真值",
        xFormat: function (v) { return v.toFixed(1); },
        yFormat: function (v) { return v.toFixed(2); }
      });
      C.setScales([0, 2], [-0.02, 0.14]).axes();
      C.hline(0, { color: "var(--ink-3)", dash: "4 3" });
      C.line(ptsCC, { color: "var(--series-2)", width: 2.2 });
      C.line(ptsIPW, { color: "var(--series-1)", width: 2.2 });
      C.vline(delta, { color: "var(--line-strong)", dash: "3 4" });
      C.dots([[delta, d.bcc]], { color: "var(--series-2)", r: 4.5 });
      C.dots([[delta, d.bipw]], { color: "var(--series-1)", r: 4.5 });
      C.text(C.x(2) + 8, C.y(d.bcc) + 9, "完整病例", { size: 11, color: "var(--series-2)", weight: 600 });
      C.text(C.x(2) + 8, C.y(d.bipw) + 14, "IPW", { size: 11, color: "var(--series-1)", weight: 600 });

      var mar = delta < 0.05;
      rd.innerHTML = "<p><strong>δ = " + delta.toFixed(1) + (mar ? "（MAR）" : "（NMAR）") +
        "：</strong>完整病例均值 = " + d.cc.toFixed(3) + "（偏差 " + (d.bcc >= 0 ? "+" : "") + d.bcc.toFixed(3) +
        "）；IPW 均值 = " + d.ipw.toFixed(3) + "（偏差 " + (d.bipw >= 0 ? "+" : "") + d.bipw.toFixed(3) +
        "）；真值 = " + TRUE.toFixed(2) + "。</p>" +
        (mar
          ? "<p>$\\delta=0$ 时 $R \\perp Y_2 \\mid Y_1$，正是 MAR。按 $1/P(R=1\\mid Y_1)$ 加权的 IPW 偏差为 0；完整病例仍偏 +0.018，因为缺失依赖 $Y_1$，而 $Y_1$ 与 $Y_2$ 相关。</p>"
          : "<p>此时 $r_{11}=" + d.r11.toFixed(3) + "$、$r_{10}=" + d.r10.toFixed(3) + "$：同一个 $Y_1$ 层内，响应率随 $Y_2$ 不同而不同。加权只能还原 $R$ 依赖的观测变量，无法还原未观测的 $Y_2$，所以 IPW 也偏，且偏差随 δ 增大。</p>") +
        "<p>关键在于：观测数据无法区分 δ=0 与 δ&gt;0。曲线只是把不同 δ 下的后果画出来，不能用来「检验」δ。</p>";
    }

    sl.addEventListener("input", draw);
    draw();
  }
  (window.__viz = window.__viz || []).push(init);
})();
</script>
```

读图：δ=0 时 IPW 精确落在无偏线上，这是 (3.3) 的实践含义——MAR 下观测数据似然与完整数据似然同形，按观测变量加权即可还原；δ>0 后两条曲线同时上扬，且没有任何加权能把它们拉回 0。**「δ 是否大于 0」无法由观测数据判定**，这正是 §3.1.5 的等拟合定理与第 5 部分敏感性分析的出发点。

### 3.1.5 每个 NMAR 模型都有拟合相同的 MAR 对应物

第 1 章说过 MAR 无法用手头数据检验。本章引用的 Molenberghs et al. (2008) 把这个直觉变成定理：**每一个 NMAR 模型都有一个拟合相同的 MAR 对应物**（every missing not at random model has got a missing at random counterpart with equal fit）。这意味着：

- 观测数据无法区分 NMAR 模型与其 MAR 对应物；
- 选择哪一个，取决于不可验证的假定；
- 因此敏感性分析不是「额外步骤」，而是 NMAR 推断的组成部分。

这个结论也解释了为什么第 5 部分要把「敏感性参数」显式化：既然拟合无法区分，就让参数在一个合理范围内变动，报告推断范围。

---

## 3.2 联合模型

### 3.2.1 联合模型与缺失数据模型的关系

用于纵向数据与事件发生时间数据的**联合模型**（joint models）是第 6 章的主题。它与缺失数据文献中的模型有强联系：该领域大量工作使用**共享参数模型**（shared-parameter model），部分原因是「缺失过程（尤其限于退出时）可以看作生存过程的离散版本」，而用一个潜过程联系两者特别方便。

具体地说，设 $T_i$ 为事件时间（或退出时间），$Y_i(t)$ 为纵向测量。联合模型写成

$$
f(T_i,Y_i\mid b_i)=f(T_i\mid b_i)\,f(Y_i\mid b_i),\qquad b_i\sim f(b_i),
$$

$b_i$ 是共享随机效应。若 $T_i$ 就是退出时间，这个模型同时描述「纵向轨迹」与「退出风险」，而两者通过 $b_i$ 相关。第 1 章已指出：共享参数模型是选择模型的特例，机制是 NMAR。

### 3.2.2 推断目标决定了模型的重心

原书说，联合建模可以把主要关注点放在事件时间过程、纵向过程，或两者兼有。当事件时间过程指退出时，推断「通常（尽管并非总是）更多地指向纵向过程，而不是描述退出的过程」。

这句话的实践含义：在临床试验中，我们关心的是「治疗对结局轨迹的作用」，退出模型是滋扰（nuisance）；但退出的建模方式会影响纵向推断，所以不能随便处理。反过来，在生存分析中，纵向测量可能只是「带测量误差的协变量」，重心在事件时间。第 6 章会分别讨论这两种重心。

---

## 教学补充：可忽略性的三个数值检查

### 补充 A：分解的代数验证

R 复算第 1 部分用 $2\times2$ 联合分布与 4000 个模拟个体验证 (3.3)：

- MAR 下：$\log L(\theta,\psi)=-6605.1636$，$\log L(\theta)+\log L(\psi)$ 也是 $-6605.1636$，差 $<10^{-6}$。
- NMAR 下：$\log L(\theta,\psi)=-6924.2428$，而「$\theta$ 部分 + 只用 $Y_1$ 边际响应概率的 $\psi$ 部分」为 $-6968.1504$，差 $43.9075$。

这个差要在**模拟已知真值**的前提下理解：展开后，缺失单元的贡献在代数上恰好抵消，剩下的恰好是观测单元上的 $\sum_{R_i=1}\log\{r(y_{i1},y_{i2})/r(y_{i1})\}$——真实单元响应率与「只允许 $R$ 依赖 $Y_1$」的边际响应率之比。所以它不是「关于 $\theta$ 的信息」，而是**响应模型对 $Y_2$ 的依赖强度**。真实数据里 $r(y_1,y_2)$ 不可识别，这个量根本算不出来——这正是「MAR 不可检验」的数值版本。$\delta=0$ 时它精确回到 0。

### 补充 B：观测信息与期望信息

正态均值、$\sigma=1$、$n=100$：

| 缺失比例 | 观测信息 | 期望信息 | SE（观测） | SE（期望） | 比值 |
|---|---|---|---|---|---|
| 0% | 100.0 | 100.0 | 0.100 | 0.100 | 1.000 |
| 20% | 80.0 | 100.0 | 0.112 | 0.100 | 0.894 |
| 50% | 50.0 | 100.0 | 0.141 | 0.100 | 0.707 |
| 80% | 20.0 | 100.0 | 0.224 | 0.100 | 0.447 |

用期望信息会把标准误低估为 $1/\sqrt{100}=0.100$，而观测信息给出 $1/\sqrt{80}=0.112$（20% 缺失）。缺失越多，差距越大。Kenward and Molenberghs (1998) 的要点是：**似然推断的方差必须用观测信息**；EM 的 Louis 方法正是为此。

### 补充 C：贝叶斯先验的强度

正态均值、$\sigma=1$、$n=60$、$\bar y=0.40$、先验 $N(0,\tau^2)$：

| 先验 sd $\tau$ | 后验均值 | 后验 sd | 95% CI |
|---|---|---|---|
| $\infty$ | 0.400 | 0.129 | (0.147, 0.653) |
| 1 | 0.393 | 0.128 | (0.142, 0.644) |
| 0.5 | 0.375 | 0.125 | (0.130, 0.620) |
| 0.2 | 0.282 | 0.108 | (0.070, 0.495) |

先验越强，后验越向 0 收缩。第 5 章会看到，贝叶斯框架的敏感性分析正是通过先验来表达「对缺失分布的假定」。

---

## 案例：同一数据的两种似然

> 教学构造，非原书数据。

某横断面研究测量 $Y_1$（基线严重度）与 $Y_2$（6 个月结局），$Y_1$ 完全观测、$Y_2$ 有缺失。研究者想估计 $E[Y_2]$。

**分析 A（可忽略）**：假定 MAR，只建模 $f(Y_2\mid Y_1;\theta)$，用观测数据拟合。似然是 $\prod_{R_i=1}f(Y_{i2}\mid Y_{i1};\theta)$，缺失机制不进入。

**分析 B（不可忽略）**：假定 NMAR，$R$ 依赖 $Y_2$ 本身，联合建模 $f(Y_1,Y_2;\theta)f(R\mid Y_1,Y_2;\psi)$。似然包含对缺失 $Y_2$ 的积分。

两者对同一数据给出不同估计；观测数据无法判断谁对。这正是原书第 3 条与第 4 条评注的实践版本：**可忽略分析方便，但 NMAR 不能排除**。正确做法不是二选一，而是把分析 A 作为主分析，把分析 B 作为敏感性分析的一部分，报告推断范围。

---

## R 复算

脚本 `code/chapter-03.R`，R 4.6.0，base R。所有模拟为教学构造。以下为实际运行输出（`Rscript code/chapter-03.R`，exit 0）：

```text
== 1. 观测数据似然的分解：MAR vs NMAR ==
-- MAR：R 只依赖 Y1 --
log L(θ,ψ)=-6605.1636；log L(θ)+log L(ψ)=-6605.1636；差=-0.000000
-- NMAR：R 还依赖 Y2 --
log L(θ,ψ)=-6924.2428；log L(θ)+log L(ψ_marg)=-6968.1504；差=43.9075（与「R 只依赖 Y1」模型的似然差）
-- MAR 让加权修正生效，NMAR 让修正失效 --
   目标量 E[Y2] = 0.45；完整病例均值与按 Y1 的 IPW 均值（解析期望）
δ=0.0：r11=0.782, r10=0.782；完整病例=0.4677（偏差+0.0177）；IPW=0.4500（偏差-0.0000）
δ=0.6：r11=0.838, r10=0.739；完整病例=0.5088（偏差+0.0588）；IPW=0.4890（偏差+0.0390）
δ=1.2：r11=0.885, r10=0.698；完整病例=0.5454（偏差+0.0954）；IPW=0.5249（偏差+0.0749）
δ=1.8：r11=0.923, r10=0.663；完整病例=0.5759（偏差+0.1259）；IPW=0.5554（偏差+0.1054）

== 2. 观测信息 vs 期望信息（正态均值，σ 已知）==
缺失  0%：观测信息=100.0，期望信息=100.0；SE(观测)=0.100，SE(期望)=0.100，比值=1.000
缺失 20%：观测信息=80.0，期望信息=100.0；SE(观测)=0.112，SE(期望)=0.100，比值=0.894
缺失 50%：观测信息=50.0，期望信息=100.0；SE(观测)=0.141，SE(期望)=0.100，比值=0.707
缺失 80%：观测信息=20.0，期望信息=100.0；SE(观测)=0.224，SE(期望)=0.100，比值=0.447

== 3. 贝叶斯可忽略分析：先验的影响 ==
先验 sd= Inf：后验均值=0.400，后验 sd=0.129，95% CI=(0.147, 0.653)
先验 sd=   1：后验均值=0.393，后验 sd=0.128，95% CI=(0.142, 0.644)
先验 sd= 0.5：后验均值=0.375，后验 sd=0.125，95% CI=(0.130, 0.620)
先验 sd= 0.2：后验均值=0.282，后验 sd=0.108，95% CI=(0.070, 0.495)
```

### 结果解读

**第 1 部分：分解与加权。** MAR 下差为 $-0.000000$（浮点误差），验证 (3.3)。NMAR 下差为 $43.91$：它只衡量「真实响应率依赖 $Y_2$」的强度，不衡量可估计的信息；真实分析里这个量算不出来，因为缺失单元的响应率不可识别。同一部分的第二张表更实用：δ=0 时 IPW 偏差为 $-0.0000$，而完整病例仍偏 $+0.0177$；δ 增到 1.2 时 IPW 偏差升到 $+0.0749$，δ=1.8 时 $+0.1054$，完整病例更差（$+0.1259$）。**权重只能修补「依赖已观测变量」的那部分偏差**，这是第 2 部分（第 7–11 章）的逆概率加权方法的适用边界。

**第 2 部分：信息。** 缺失 20% 时，观测信息 80、期望信息 100；用期望信息会把 SE 低估约 11%（0.100 vs 0.112）。缺失 80% 时低估 55%。这就是「用观测信息」的实际分量。

**第 3 部分：先验。** 先验 sd 从 $\infty$ 降到 0.2，后验均值从 0.400 收缩到 0.282。小样本（n=60）下先验的影响不可忽略；这与第 1 章 1.5.1 的说法一致：贝叶斯方法小样本对先验敏感，但弥散先验常比大样本近似表现更好。

**代码说明**：第 1 部分的似然值依赖随机抽取的 $Y$ 与 $R$，换种子会变；但 MAR 下差恒为 0、NMAR 下差为正，这个定性结论不变。

---

## 练习

<div class="exercise">
<div class="ex-num">练习 3.1　全数据与观测数据</div>
<p>写出 $L^{*}$ 与 $L$ 的定义，说明为什么推断必须用 $L$ 而不是 $L^{*}$。</p>
<details><summary>展开答案</summary>
<div>
<p>$L^{*}(\theta,\psi)\propto\prod_i f(Y_i,R_i\mid X_i,\theta,\psi)$ 用到未观测的 $Y_i^{m}$；(3.1) 的 $L(\theta,\psi)\propto\prod_i f(Y_i^{o},R_i\mid X_i,\theta,\psi)$ 只用到观测部分，其中 $f(Y^{o},R)=\int f(Y,R)dY^{m}$。推断只能基于观测数据，所以用 $L$。</p>
</div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 3.2　写出分解</div>
<p>从 (3.2) 出发，在 MAR 下推出 (3.3)，并指出每一步用了什么。</p>
<details><summary>展开答案</summary>
<div>
<p>(3.2) 第二行把联合密度拆成 $f(Y\mid X,\theta)f(R\mid Y,\psi)$。MAR 使 $f(R\mid Y^{o},Y^{m},\psi)=f(R\mid Y^{o},\psi)$ 与 $Y^{m}$ 无关，可提出积分号；剩下 $\int f(Y^{o},Y^{m}\mid X,\theta)dY^{m}=f(Y^{o}\mid X,\theta)$。于是 $f(Y^{o},R)=f(Y^{o}\mid X,\theta)f(R\mid Y^{o},\psi)$。</p>
</div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 3.3　可分性</div>
<p>「MAR 就够了，不需要别的。」这句话缺了什么？举一个 $\theta$ 与 $\psi$ 不变异独立的例子，说明后果。</p>
<details><summary>展开答案</summary>
<div>
<p>缺「$\theta$ 与 $\psi$ 参数空间为乘积空间」。若 $\psi$ 的取值限制 $\theta$（例如共享一个参数，或 $\psi$ 是 $\theta$ 的函数），则 $f(R\mid Y^{o},\psi)$ 不能当作与 $\theta$ 无关的常数；似然不对 $\theta$ 成比例，可忽略性不成立。</p>
</div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 3.4　观测信息</div>
<p>用补充 B 的表解释：为什么缺失 50% 时用期望信息会把 SE 低估 29%？如果 $\sigma$ 也要估计，结论会变吗？</p>
<details><summary>展开答案</summary>
<div>
<p>期望信息按完整样本 $n=100$ 算，给出 SE $0.100$；观测信息按实际观测 $n_{\mathrm{obs}}=50$ 算，给出 $0.141$。比值 $0.100/0.141=0.707$，即低估约 29%。$\sigma$ 也要估计时，两个信息矩阵都要计入 $\sigma$ 的不确定性；缺失越多，观测信息与期望信息的差距一般仍在，但具体数值会变。</p>
</div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 3.5　五条评注</div>
<p>用一句话概括原书五条评注各自的实践后果。</p>
<details><summary>展开答案</summary>
<div>
<p>(1) 用观测信息算方差；(2) 忽略机制前先确认机制本身不是研究问题；(3) 总是考虑 NMAR 的影响；(4) NMAR 模型只能给敏感性分析，不能给确定结论；(5) 非单调缺失下预测模型模式特异，必要时联合建模。</p>
</div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 3.6　等拟合定理</div>
<p>「每个 NMAR 模型都有一个拟合相同的 MAR 对应物」对敏感性分析意味着什么？</p>
<details><summary>展开答案</summary>
<div>
<p>观测数据无法在 NMAR 与其 MAR 对应物之间选择；两者给出相同拟合但不同推断。因此不能靠拟合优度选模型；必须把「偏离 MAR 的程度」作为敏感性参数，报告一系列假定下的推断范围。这也说明 NMAR 推断的结论强度本质上低于 MAR 推断。</p>
</div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 3.7　非单调缺失</div>
<p>为什么非单调缺失下「给定观测内容对未观测内容的预测模型」必然是模式特异的？这对「只估计均值」的目标是不是问题？</p>
<details><summary>展开答案</summary>
<div>
<p>不同缺失模式对应不同的观测集合，$f(Y^{m}\mid Y^{o})$ 的形状随模式变化，无法用同一个简单模型覆盖，所以必须按模式分别设定。对只估计均值的目标，模式特异的预测只要加权正确仍可用；对需要完整联合分布或关联参数的目标，就必须显式建模模式结构（联合模型或模式混合）。</p>
</div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 3.8　联合模型</div>
<p>写出共享参数联合模型的基本形式，并说明「退出是生存过程的离散版本」是什么意思。</p>
<details><summary>展开答案</summary>
<div>
<p>$f(T_i,Y_i\mid b_i)=f(T_i\mid b_i)f(Y_i\mid b_i)$，$b_i\sim f(b_i)$；$T_i$ 为事件/退出时间，$Y_i$ 为纵向测量。离散时间下，退出发生在第 $k$ 个区间等价于离散风险 $h_k=\Pr(T=k\mid T\ge k)$；这与生存分析的离散风险模型同构，所以退出过程可以看作生存过程的离散版本。</p>
</div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 3.9　贝叶斯后验</div>
<p>用补充 C 的公式，若 $n=60$、$\bar y=0.40$、$\sigma=1$、先验 $N(0,0.5^2)$，手算后验均值与 sd。</p>
<details><summary>展开答案</summary>
<div>
<p>先验精度 $1/0.25=4$；数据精度 $60$；后验精度 $64$，后验 sd $=1/\sqrt{64}=0.125$。后验均值 $=(4\times0+60\times0.40)/64=24/64=0.375$。与表中一致。</p>
</div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 3.10　边界</div>
<p>可忽略分析在什么情况下「计算上与非缺失情形一样简单」？举一个不满足该条件的例子。</p>
<details><summary>展开答案</summary>
<div>
<p>需要 MAR + 变异独立，且只需为 $f(Y\mid X,\theta)$ 建模。若协变量也缺失，或缺失机制与 $\theta$ 共享参数（如 $\psi$ 依赖 $\theta$），就需要对缺失部分积分或联合建模，计算不再简单。</p>
</div>
</details>
</div>

---

## 英汉术语

| 中文 | English | 说明 |
|---|---|---|
| 全数据似然 | full data likelihood | $L^{*}\propto f(Y,R)$ |
| 观测数据似然 | observed data likelihood | $L\propto f(Y^{o},R)$ |
| 观测数据密度 | observed data density | $f(Y^{o},R)=\int f(Y,R)dY^{m}$ |
| 可忽略性 | ignorability | MAR + 变异独立 |
| 可分性条件 | separability condition | 参数空间为乘积空间 |
| 变异独立 | variationally independent | 参数空间为乘积 |
| 观测信息 | observed information | 实际数据的曲率 |
| 期望信息 | expected information | 完整数据的平均曲率 |
| 模式特异 | pattern-specific | 随缺失模式变化 |
| 等拟合 | equal fit | 拟合相同、推断不同 |
| 联合模型 | joint model | 纵向 + 事件时间 |
| 共享参数模型 | shared-parameter model | 通过随机效应联系 |
| 离散风险 | discrete hazard | 区间退出概率 |
| 潜过程 | latent process | 未观测的随机效应/轨迹 |
| 收缩 | shrinkage | 先验把后验拉向先验均值 |

---

## 易错点

1. **用全数据似然做推断**。$L^{*}$ 含未观测的 $Y^{m}$，不能直接算；必须用 $L$。
2. **以为 MAR 就等于可忽略**。还要参数变异独立。
3. **把「可分性」当成「独立性」**。可分性说的是参数空间为乘积，不是随机变量独立。
4. **用期望信息算标准误**。有缺失时应用观测信息。
5. **以为可忽略分析「不需要任何假定」**。它需要 MAR + 变异独立 + 结局模型正确设定。
6. **忽略「机制本身可能是研究问题」**。若研究退出原因，不能把 $R$ 丢掉。
7. **以为 NMAR 模型能给出确定结论**。等拟合定理说明观测数据无法区分；只能做敏感性分析。
8. **以为非单调缺失与单调缺失一样简单**。预测模型模式特异，解释与实现都更难。
9. **把联合模型只当生存模型**。它的重心可以是纵向过程、事件过程或两者。
10. **在小样本中忽略先验的影响**。补充 C 显示先验 sd 从 $\infty$ 到 0.2，后验均值从 0.400 变到 0.282。

---

## 原书问题记录

1. **公式 (3.1)–(3.3) 的公式体在译本抽取文本中缺失**：译本只余编号与文字；本讲按 PDF 第 74–75 页补全。式 (3.2) 的两个等号、式 (3.3) 的分解均按 PDF 排版。
2. **「variationally independent」译法**：译本作「变分独立」；本讲沿用「变异独立」并注英文，与第 1 章一致。
3. **「separability condition」**：译本作「可分性条件」；与 PDF 一致。
4. **Molenberghs et al. (2008) 的引用**：正文作「Molenberghs et al 2008」，缺句点；参考文献完整。教程按完整引用。
5. **「pattern-specific」**：译本作「模式特异的」；有的文献作「模式专属」。教程统一用「模式特异的」。
6. **第 3 章篇幅**：本章只有 4 页（印刷 49–52），是全书最短的正文章之一；教程仍按完整一讲处理，因为可忽略性是后续所有章节的语言。
7. **「expected information」与「observed information」的译名**：译本作「期望信息」「观测信息」；一致。
8. **第 3.2 节的「discrete version of a survival process」**：译本作「生存过程的离散版本」；语义准确。

未发现事实性误译。

---

## 复习清单

- [ ] 我能写出 $L^{*}$ 与 $L$ 的定义。
- [ ] 我能写出 (3.2) 的积分表达，并说明积分掉的是什么。
- [ ] 我能从 (3.2) 推出 MAR 下的 (3.3)。
- [ ] 我能说清可分性条件的两个组成部分。
- [ ] 我能解释为什么可忽略分析在计算上与非缺失情形一样简单。
- [ ] 我能说出「用观测信息而非期望信息」的理由，并背出补充 B 的比值。
- [ ] 我能复述原书五条评注。
- [ ] 我能解释等拟合定理对敏感性分析的含义。
- [ ] 我能说明非单调缺失下预测模型为什么模式特异。
- [ ] 我能写出共享参数联合模型的形式。
- [ ] 我能解释「退出是生存过程的离散版本」。
- [ ] 我能手算正态均值的贝叶斯后验（补充 C）。
- [ ] 我能说出第 2 部分（第 3–6 章）的路线。

> **下一讲**：[第 4 章　选择模型、模式混合模型与共享参数模型的视角与历史概述](04-selection-pattern-mixture-shared-parameter.html) —— 把第 1 章 1.4 节的三种分解展开成完整章节：各自的参数化、识别条件、拟合方法与历史文献。
