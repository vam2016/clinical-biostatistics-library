# 第 4 章　选择模型、模式混合模型与共享参数模型

> 原书第 4 章，印刷页 53–90（PDF 物理页 78–115）。作者：Michael G. Kenward、Geert Molenberghs。
> 本章记号：$Y$ 为结局向量，$Y^{o}$、$Y^{m}$ 为观测与缺失部分，$R$ 为观测示性变量（观测到取 1），$D$ 为退出时点。选择模型用 $\psi$ 参数化 $f(R\mid Y)$，模式混合模型用模式特异的 $f(Y\mid R)$，共享参数模型引入潜变量 $b$。

## 学习目标

读完这一讲，你应该能够：

1. 说出引入 NMAR 机制的两种方式：直接对缺失机制建模（选择模型）与间接对未观测数据的条件分布建模（模式混合模型），并写出两种分解。
2. 写出 Heckman/Tobit 选择模型 (4.2)，说明 Probit 缺失模型与高斯反应模型如何组合，以及两阶段估计的可识别性争议。
3. 对两个时点的二值结局，数出全数据 $2\times2\times2$ 表的 7 个自由度、观测数据的 5 个自由度，并说明为什么至少需要两个约束。
4. 写出选择模型的 logistic 缺失模型 (4.3)，用 $\psi_2$ 的对数优势比解释非随机性，并说明 MCAR、MAR、NMAR 分别对应哪些参数约束。
5. 复述 Fluvoxamine 例子：同一批观测数据下，MAR、NMAR(2)、NMAR(-2)、NMAR(+)、NMAR(-) 都达到饱和拟合，却对退出者给出完全不同的填补；解释为什么不能靠拟合优度选模型。
6. 写出 Diggle–Kenward 的离散风险模型 (4.5)–(4.6) 与观测数据似然 (4.8)，说明「非未来依赖」如何把多维积分化为一维积分。
7. 复述奶牛乳房炎例子：MAR 与 NMAR 的 $-2\log L$ 差 5.01（名义 $p=0.02$），Wald 检验却给 $p=0.002$；解释这两个检验为何不可轻信，以及两个离群观测如何制造出整个 NMAR 结构。
8. 写出模式混合分解 $f(Y,R\mid X)=\Pr(R\mid X)f(Y\mid R,X)$，并说明为什么三时点饱和模式混合模型的 27 个参数只有 16 个可识别。
9. 写出模式混合模型的识别性限制 (4.17)，以及 CCMV (4.19)、NCMV (4.20)、ACMV (4.21) 三种特例；说明 ACMV 与 MAR 的对应关系。
10. 定义 MNFD 与 NFMV，说明二者在带退出的纵向数据中等价；说出 NFD1、NFD2 与 CCMV、NCMV 的区别。
11. 写出共享参数分解 (4.33)，证明「给定 $b$ 时 $Y\perp R$」在边际上仍诱导 NMAR；写出广义共享参数模型 (4.34) 的七个随机效应及哪些不可识别。
12. 复述充血性心力衰竭例子：加入随机效应后治疗效应估计从 0.219 降到 0.018、$p$ 值从 0.17 升到 0.83、$\sigma_Y$ 从 5.503 降到 2.149；说明这些变化来自哪些不可检验假定。
13. 解释为什么本章反复强调：这些 NMAR 模型最适合作为敏感性分析的一部分，而不是确定性分析的基础。

## 先修检查

- **第 1 章**：缺失机制的定义、联合模型三种分解的直观、可忽略性。若不熟，回看第 1 讲 1.4 节。
- **第 3 章**：观测数据似然 (3.1)–(3.3)、MAR 下的分解、可忽略性的两个条件。本讲的 (4.8) 就是 (3.2) 的具体化。
- **logistic 回归**：会写 $\operatorname{logit}p=\log\{p/(1-p)\}$，知道系数是优势比的对数；会读交互项。
- **多元正态**：知道条件分布 $Y_2\mid Y_1$ 的均值与方差公式；知道 $\Phi$、$\phi$ 分别是标准正态的分布函数与密度。
- **矩阵与积分**：看得懂 $\int f(Y^{m})\,dY^{m}$ 表示「对未观测部分积分掉」；不要求手算高维积分。

本章公式密集，但结构清楚：4.1 是地图，4.2–4.4 分别讲三类模型，4.5 收束。读的时候始终问三个问题：**这个模型把非随机性放在哪个参数里？哪些参数可识别？识别靠什么假定？**

---

## 4.1 引言：两种分解，三类模型

### 4.1.1 MAR 的两种等价写法

设个体有 $n$ 次重复测量，只有完全观测的基线协变量 $X$。若退出发生在第 $t$ 次与第 $t+1$ 次测量之间，则 $Y^{m}$ 是最后 $n-t$ 次未观测测量，$D=t+1$。

**直接写法**：MAR 下，给定协变量与已观测结局，缺失机制不依赖 $Y^{m}$：

$$
\Pr(D=t+1\mid Y^{o},X).
$$

非随机性就是机制额外依赖 $Y^{m}$：

$$
\Pr(D=t+1\mid Y^{o},Y^{m},X).
$$

**间接写法**：MAR 下，给定观测数据，未观测数据的条件分布不依赖退出时点：

$$
f(Y^{m}\mid Y^{o},X,D)=f(Y^{m}\mid Y^{o},X).
$$

用文字说：**给定过去，留下者与退出者未来的统计表现相同**。非随机性就是允许这个条件分布随 $D$ 变化。

两种写法是同一联合分布的不同分解：

$$
f(Y,R\mid X)=f(Y\mid X)\,f(R\mid Y,X)=\Pr(R\mid X)\,f(Y\mid R,X).
\tag{4.0}
$$

左端第一个等号是**选择模型分解**（先结局、后缺失），第二个等号是**模式混合分解**（先缺失模式、后该模式下的结局）。任一分解都决定另一分解，但**刻画偏离 MAR 的参数**在两种分解中通常不能简单互换：选择模型里是 $\psi_2$ 这样的机制系数，模式混合模型里是模式间条件分布的差异。选哪种，取决于哪种参数在实质问题中更可解释。

### 4.1.2 三类模型

1. **选择模型**（selection models，4.2 节）：直接对 $\Pr(R\mid Y)$ 建模。Heckman (1976) 的 Tobit 模型是最早的例子。
2. **模式混合模型**（pattern-mixture models，4.3 节）：对每个缺失模式分别建模 $f(Y\mid R)$。它把「可识别部分」与「必须靠假定补全的部分」分得很清楚，因此在敏感性分析中特别有用。
3. **共享参数模型**（shared-parameter models，4.4 节）：引入不可观测的潜变量 $b$，让 $b$ 同时进入结局模型与缺失模型。它是联合模型的特例，也是结构方程框架中处理非随机缺失的主要方式。

存在把三者都作为特例的总括模型；代价是假定数目增加，复杂例子中甚至不容易看清 MAR 到底要求什么。因此三类模型各自仍有价值。

**作者观点**：本章反复强调，NMAR 模型的主要用途是**敏感性分析**，不是给出唯一答案。原因会在 4.2–4.4 节反复出现：观测数据无法区分拟合相同、含义不同的模型。

---

## 4.2 选择模型

### 4.2.1 Heckman 模型

Heckman (1976) 研究可能缺失的连续结局，把边际高斯回归（无缺失时本来会用的模型）与缺失机制的 Probit 模型结合：

$$
\Pr(R=0\mid Y=y)=\Phi(\psi_0+\psi_1 y),
\tag{4.2}
$$

其中 $R=1$ 表示观测到，$R=0$ 表示缺失，$\Phi$ 为标准正态分布函数。注意 (4.2) 是**缺失**的概率，不是观测的概率；$\psi_1$ 的符号决定「结局越大越容易缺失还是越容易观测」。

为避开直接极大化的复杂性，Heckman 提出两阶段估计。Tobit 模型与两阶段程序在计量经济学中引发大量争论，集中在**可识别性**与**敏感性**（Amemiya 1984；Little 1986）。问题不在于算法，而在于：当缺失机制依赖未观测结局时，观测数据本身对机制参数的信息很有限，结论高度依赖分布假定与排除性约束。这一主题贯穿全章。

### 4.2.2 分类数据的模型

#### 两个时点、二值结局的完整账本

设 $(Y_1,Y_2)$ 都是二值，$R=1$ 表示 $Y_2$ 被观测，$R=0$ 表示缺失（单调缺失）。四个联合概率 $\pi_{st}=\Pr(Y_1=s,Y_2=t)$ 中三个自由（第四个由总和为 1 决定）。缺失模型有四个参数：

$$
\Pr(R=1\mid Y_1=s,Y_2=t)=\phi_{st},\qquad s,t\in\{0,1\}.
$$

把结局模型（3 个自由参数）与缺失模型（4 个参数）合起来，全数据 $2\times2\times2$ 表共 **7 个自由度**。

若能看到退出者的 $Y_2$，这就是一张完整的 $2\times2\times2$ 表。实际观测到的是：

- 完成者的 $2\times2$ 表（4 个格子，与总样本量一起贡献 4 个自由度）；
- 退出者的 $Y_1$ 边际（2 个格子，贡献 1 个自由度）。

合计 **5 个自由度**。7 个参数、5 个观测自由度：至少需要 **2 个约束**才能估计。这就是退出者丢失的信息。

**MCAR 与 MAR 的约束**：

$$
\text{MCAR: }\phi_{st}=\phi;\qquad
\text{MAR: }\phi_{st}=\phi_s.
$$

MCAR 施加 3 个约束（4 个 $\phi$ 变成 1 个），留下 4 个自由参数，相对 5 个观测自由度还有 1 个自由度可检验 MCAR；MAR 施加 2 个约束（$\phi_{00}=\phi_{01}$、$\phi_{10}=\phi_{11}$），留下 5 个参数，恰好识别。允许 $\phi_{st}$ 依赖 $t$，就得到非随机退出。

常用 logistic 参数化：

$$
\operatorname{logit}(\phi_{st})=\psi_0+\psi_1Y_1+\psi_2Y_2.
\tag{4.3}
$$

这个模型只有 3 个缺失参数，**没有饱和**缺失模型（饱和需要 $Y_1Y_2$ 交互项）。非随机性由 $\psi_2$ 决定，它可以写成对数优势比：

$$
\psi_2=\log\frac{\phi_{11}(1-\phi_{10})}{(1-\phi_{11})\phi_{10}}.
$$

在 (4.3) 下，全模型有 3 个结局参数 + 3 个缺失参数 = 6 个参数，而观测数据有 5 个自由度：**恰好有一个参数不可识别，就是 $\psi_2$**。这正是下面 Fluvoxamine 例子的结构。

### 交互演示：图 4.1

```html
<div class="viz" data-viz id="viz-04-df">
  <div class="viz-head">
    <p class="viz-title">图 4.1　2×2×2 表的自由度账本：为什么 NMAR 总要额外假定</p>
    <p class="viz-sub">教学构造。左列是完成者的 2×2 表（四个格子都观测到）；右列是退出者，只知道 Y1，Y2 未知。切换机制，看参数约束如何变化。观测计数为教学构造，不是原书数据。</p>
  </div>
  <div class="viz-body">
    <div class="viz-controls">
      <div class="ctl">
        <label for="v04-mech">缺失机制</label>
        <select id="v04-mech">
          <option value="MCAR">MCAR（φst = φ）</option>
          <option value="MAR" selected>MAR（φst = φs）</option>
          <option value="NMAR">NMAR（φst 依赖 t）</option>
        </select>
      </div>
    </div>
    <div id="v04-df-fig"></div>
    <div class="viz-readout prose" id="v04-df-readout"></div>
    <div class="viz-legend">
      <span class="item"><span class="swatch" style="background:var(--series-1)"></span>已观测</span>
      <span class="item"><span class="swatch" style="background:var(--series-3)"></span>Y2 未知（只知 Y1）</span>
    </div>
  </div>
</div>
<script>
(function () {
  function init() {
    var host = document.getElementById("v04-df-fig");
    var sel = document.getElementById("v04-mech");
    var rd = document.getElementById("v04-df-readout");
    if (!host || !window.MDM) return;

    var comp = [[60, 25], [55, 84]];   // 行 Y1=0/1，列 Y2=0/1
    var drop = [30, 45];               // 退出者中 Y1=0/1

    function draw() {
      var mech = sel.value;
      var C = new MDM.Chart(host, {
        height: 340,
        margin: { top: 16, right: 18, bottom: 16, left: 128 },
        xDomain: [0, 4], yDomain: [0, 4.4]
      });
      C.setScales([0, 4], [0, 4.4]);
      C.plotG = C.svg;   // 本图无坐标轴，直接把绘图组指向根 SVG

      C.text(C.x(1.4), 24, "R = 1：完成者（Y2 观测）", { anchor: "middle", size: 12, weight: 600 });
      C.text(C.x(3.15), 24, "R = 0：退出者（Y2 缺失）", { anchor: "middle", size: 12, weight: 600 });

      var labs = ["Y1=0, Y2=0", "Y1=0, Y2=1", "Y1=1, Y2=0", "Y1=1, Y2=1"];
      for (var i = 0; i < 4; i++) {
        C.text(120, C.y(3.5 - i), labs[i], { anchor: "end", size: 11, color: "var(--ink-2)" });
        C.rect(0.85, 3.15 - i, 1.1, 0.7, { color: "var(--series-1)", opacity: 0.16, stroke: "var(--series-1)", strokeWidth: 1, radius: 3 });
        C.text(C.x(1.4), C.y(3.5 - i), String(comp[i < 2 ? 0 : 1][i % 2]), {
          anchor: "middle", size: 12, weight: 600, color: "var(--series-1)"
        });
      }

      // 退出者：Y1 取两值、Y2 未知——用「跨越两列」的块表示缺失
      var rows = [{ y: 3.0, n: drop[0], lab: "Y1 = 0" }, { y: 1.0, n: drop[1], lab: "Y1 = 1" }];
      rows.forEach(function (r2) {
        C.rect(2.55, r2.y - 0.7, 1.25, 1.4, {
          color: "var(--series-3)", opacity: 0.16, stroke: "var(--series-3)", strokeWidth: 1, radius: 4
        });
        C.text(C.x(3.18), C.y(r2.y) - 6, r2.lab + "：" + r2.n + " 人", { anchor: "middle", size: 12, weight: 600 });
        C.text(C.x(3.18), C.y(r2.y) + 12, "Y2 = ?", { anchor: "middle", size: 11, color: "var(--ink-3)" });
      });

      C.vline(2.2, { color: "var(--line-strong)", dash: "4 4" });

      var msg;
      C.text(C.W - 18, 40, "", { anchor: "end", size: 10 });
      if (mech === "MCAR") {
        msg = "<p><strong>MCAR：</strong>$\\phi_{st}=\\phi$，对 4 个 $\\phi$ 施加 3 个约束。模型剩 4 个自由参数，观测数据有 5 个自由度，<strong>多出 1 个自由度</strong>——可用来检验 MCAR。</p>";
      } else if (mech === "MAR") {
        msg = "<p><strong>MAR：</strong>$\\phi_{st}=\\phi_s$，2 个约束（$\\phi_{00}=\\phi_{01}$、$\\phi_{10}=\\phi_{11}$）。模型剩 5 个自由参数，恰好等于 5 个观测自由度：<strong>恰好识别</strong>。非随机性参数 $\\psi_2$ 被固定为 0，无法从数据估计。</p>";
      } else {
        msg = "<p><strong>NMAR：</strong>允许 $\\phi_{st}$ 依赖 $t$。4 个 $\\phi$ 全自由时，7 个参数对 5 个自由度，需 <strong>2 个约束</strong>；用 logistic 模型 (4.3) 把 $\\phi$ 压到 3 个参数后，仍有 6 个参数对 5 个自由度——<strong>恰好 1 个参数不可识别，就是 $\\psi_2$</strong>。这正是所有选择模型非随机性分析的起点：$\\psi_2$ 必须由外部假定、约束或敏感性范围给出。</p>";
      }
      rd.innerHTML = msg;
    }
    sel.addEventListener("change", draw);
    draw();
  }
  (window.__viz = window.__viz || []).push(init);
})();
</script>
```

读图：观测数据是 6 个计数（完成者 4 格 + 退出者 Y1 两格），减去总和约束，只有 5 个自由度。参数却随模型变化：MCAR 4 个、MAR 5 个、NMAR 6 个（logistic 参数化）。**自由度账本决定了哪个参数可估、哪个必须假定**，这是本章所有例子的共同骨架。

#### Fluvoxamine 研究：五个拟合相同的模型

数据来自 315 名患者的多中心研究，299 人至少有第 1 次访视，242 人有完整测量，75 人在第 4 次访视缺失。为匹配上面的简单模型，只取第 1、4 次访视，并把副作用有序结局二分为「无」与「有」。

用饱和结局模型 + logistic 退出模型 (4.3) 拟合。数据对 $\psi_2$ 没有信息，于是：

- 直接把 $\psi_2$ 固定为 $2$ 或 $-2$，记为 NMAR(2)、NMAR(-2)；
- 或施加约束 $\psi_1=\psi_2$（NMAR(+)）或 $\psi_1=-\psi_2$（NMAR(-)），使参数可估。

原书表 4.1 给出五个模型对 75 名退出者第 4 次访视结局的预测计数（表 4.1 的数值是原书数据，图 4.2 直接重绘）：

### 交互演示：图 4.2

```html
<div class="viz" data-viz id="viz-04-fluv">
  <div class="viz-head">
    <p class="viz-title">图 4.2　Fluvoxamine 表 4.1 的重绘：五个模型，同样饱和，不同填补</p>
    <p class="viz-sub">原书表 4.1 的数值（不是教学构造）。纵轴是 75 名退出者在第 4 次访视被预测归入四个 (Y1,Y2) 类别的人数。切换模型，观察第 4 次访视边际成功概率与优势比如何变化。</p>
  </div>
  <div class="viz-body">
    <div class="viz-controls">
      <div class="ctl">
        <label for="v04-model">模型</label>
        <select id="v04-model">
          <option value="MAR" selected>MAR</option>
          <option value="N2">NMAR(2)</option>
          <option value="N-2">NMAR(-2)</option>
          <option value="NP">NMAR(+)</option>
          <option value="NN">NMAR(-)</option>
        </select>
      </div>
    </div>
    <div id="v04-fluv-fig"></div>
    <div class="viz-readout prose" id="v04-fluv-readout"></div>
    <div class="viz-legend">
      <span class="item"><span class="swatch" style="background:var(--series-1)"></span>(0,0)</span>
      <span class="item"><span class="swatch" style="background:var(--series-2)"></span>(0,1)</span>
      <span class="item"><span class="swatch" style="background:var(--series-3)"></span>(1,0)</span>
      <span class="item"><span class="swatch" style="background:var(--series-4)"></span>(1,1)</span>
    </div>
  </div>
</div>
<script>
(function () {
  function init() {
    var host = document.getElementById("v04-fluv-fig");
    var sel = document.getElementById("v04-model");
    var rd = document.getElementById("v04-fluv-readout");
    if (!host || !window.MDM) return;

    // 原书表 4.1：预测的退出者计数；p1/p4 为第 1/4 次访视边际成功概率，OR 为优势比
    var M = {
      MAR:  { c: [22.7, 3.3, 22.9, 26.1], p1: 0.65, p4: 0.39, or: 7.81, name: "MAR" },
      N2:   { c: [25.5, 0.5, 42.4, 6.6],  p1: 0.65, p4: 0.09, or: 6.10, name: "NMAR(2)" },
      "N-2":{ c: [12.5, 13.5, 5.2, 43.8], p1: 0.65, p4: 0.76, or: 6.70, name: "NMAR(-2)" },
      NP:   { c: [21.6, 4.4, 19.1, 29.9], p1: 0.65, p4: 0.46, or: 7.96, name: "NMAR(+)" },
      NN:   { c: [24.2, 1.76, 31.3, 17.7], p1: 0.65, p4: 0.26, or: 7.19, name: "NMAR(-)" }
    };
    var keys = ["MAR", "N2", "N-2", "NP", "NN"];

    function draw() {
      var m = M[sel.value];
      var C = new MDM.Chart(host, {
        height: 330,
        margin: { top: 24, right: 24, bottom: 56, left: 56 },
        xDomain: [0, 4], yDomain: [0, 48],
        yTickValues: [0, 10, 20, 30, 40],
        xTickValues: [],
        xFormat: function () { return ""; },
        yFormat: function (v) { return String(v); },
        yLabel: "预测人数"
      });
      C.setScales([0, 4], [0, 48]).axes();

      var colors = ["var(--series-1)", "var(--series-2)", "var(--series-3)", "var(--series-4)"];
      var labs = ["(0,0)", "(0,1)", "(1,0)", "(1,1)"];
      for (var k = 0; k < 4; k++) {
        var h = m.c[k];
        C.rect(k + 0.18, 0, 0.64, h, { color: colors[k], opacity: 0.86, radius: 3 });
        C.text(C.x(k + 0.5), C.y(h) - 9, h.toFixed(1), {
          anchor: "middle", size: 11, weight: 600, color: colors[k]
        });
        C.text(C.x(k + 0.5), C.y(0) + 20, labs[k], { anchor: "middle", size: 11 });
      }
      C.text(C.x(2), C.y(0) + 40, "退出者的 (Y1, Y2) 类别", {
        anchor: "middle", size: 11, color: "var(--ink-3)"
      });

      rd.innerHTML = "<p><strong>" + m.name + "：</strong>预测计数 = (" +
        m.c.map(function (v) { return v.toFixed(1); }).join(", ") +
        ")，合计 " + m.c.reduce(function (a, b) { return a + b; }, 0).toFixed(1) + " 人。</p>" +
        "<p>第 1 次访视边际成功概率 = " + m.p1.toFixed(2) +
        "（<strong>五个模型完全相同</strong>）；第 4 次访视 = " + m.p4.toFixed(2) +
        "；优势比 = " + m.or.toFixed(2) + "。</p>" +
        "<p>五个模型对观测数据的拟合完全相同——它们都是饱和模型。差别只在<strong>对退出者未观测 Y2 的分配</strong>。因此不能用拟合优度或似然来选模型；选哪个，等于假定退出者在第 4 次访视会怎样。</p>";
    }
    sel.addEventListener("change", draw);
    draw();
  }
  (window.__viz = window.__viz || []).push(init);
})();
</script>
```

读图：切换五个模型，第 1 次访视的边际成功概率始终是 0.65，第 4 次却在 0.09 到 0.76 之间变化。所有模型都精确拟合观测数据，似然值相同（饱和），但**对缺失部分的结论完全相反**。$\psi_2=2$ 时几乎把所有退出者判为「无副作用」，$\psi_2=-2$ 时反过来。符号决定了方向，这在意料之中；真正的问题是，数据不能告诉你符号该取哪一边。

原书表 4.2 给出完整退出模型的估计。副作用：$\hat\psi_0=-4.26(0.48)$、$\hat\psi_1=0.18(0.45)$、$\hat\psi_2=1.08(0.54)$；治疗反应：$-2.00(0.48)$、$0.77(0.19)$、$-1.11(0.42)$。表 4.3 的检验显示：副作用方面，退出强烈依赖前一次测量（MAR 对 MCAR 的 Wald 统计量 38.91），但 $\psi_2$ 的证据只是边缘的（NMAR 对 MAR：Wald 4.02，$p=0.045$；LR 4.26，$p=0.039$）；治疗反应方面，$\psi_2$ 的证据更强（Wald 6.98，$p=0.008$）。

把副作用模型改写成「和与增量」：

$$
\operatorname{logit}\{\Pr(\text{dropout})\}
=-4.26+0.63\,(Y_p+Y_c)+0.45\,(Y_c-Y_p),
$$

其中 $Y_p$、$Y_c$ 是前一次与当次测量；括号内为标准误。和项系数 0.63（SE 0.08）很稳定，增量项 0.45（SE 0.49）不显著——数据对「当次测量」的独立贡献信息很少。治疗反应模型则是

$$
\operatorname{logit}\{\Pr(\text{dropout})\}
=-2.00-0.17\,(Y_p+Y_c)-0.94\,(Y_c-Y_p),
$$

增量项 $-0.94(0.28)$ 显著：两次访视之间疗效改善越多，退出概率越低。

**解释的边界**：这些结果看起来合理，但都建立在「退出模型取这个形式」的假定上。换一种模型可能翻转结论。数据能告诉你「MAR 模型没有容纳某种结构」，但不能告诉你「这种结构就是 NMAR」；后者需要外部信息。

#### 更一般的分类数据：麻烦清单

当缺失不限于单调模式时，会出现一组新的部分分类结局，非随机模型的极大似然估计可能有：

- 解不唯一，或落在参数空间之外（预测计数与参数估计都可能）；
- 自由度已饱和，偏差却为正；
- 边界解（预测计数或参数在 0 附近）；
- 两个变量独立或弱相关时，似然曲面极平、解不唯一。

这些不是软件 bug，而是模型本身的性质。复杂设定（协变量、多时点）中，系统研究这些问题几乎不可能；因此实际应用要对结果保持警惕。原书接着用三时点四分类的 Dale 模型说明：当缺失模型被施加足够强的结构（比例优势 + 全局优势比）时，所有参数可识别，估计也稳定；但「结构是否合理」仍是实质判断。

### 4.2.3 连续数据的模型：Diggle–Kenward

#### 模型

设 $H_{ij}=(Y_{i1},\dots,Y_{i,j-1})$ 为个体 $i$ 到第 $j-1$ 次测量为止的历史。Diggle 和 Kenward (1994) 的退出模型允许在第 $j-1$ 与第 $j$ 次测量之间退出的概率依赖 $H_{ij}$ 与可能未观测的当前结局 $Y_{ij}$，但不依赖未来结局 $Y_{ik},k>j$——这称为**非未来依赖**（Non Future Dependence）。离散风险模型为

$$
\log\operatorname{it}\big[\Pr(D_i=j\mid D_i\ge j,H_{ij},y_{ij},\psi)\big]
=\psi_0+\psi_1Y_{i,j-1}+\psi_2Y_{ij}.
\tag{4.6}
$$

由各时点的条件退出概率可构造每个区间的退出概率 (4.5)：

$$
\Pr(D_i=j\mid Y_i,\psi)=
\begin{cases}
\Pr(D_i=j\mid D_i\ge j,H_{ij},Y_{ij},\psi), & j=2,\\
\Pr(D_i=j\mid D_i\ge j,H_{ij},Y_{ij},\psi)\displaystyle\prod_{k=2}^{j-1}[1-\Pr(D_i=k\mid D_i\ge k,H_{ik},Y_{ik},\psi)], & j=3,\dots,n_i,\\
\displaystyle\prod_{k=2}^{n_i}[1-\Pr(D_i=k\mid D_i\ge k,H_{ik},Y_{ik},\psi)], & j=n_i+1.
\end{cases}
\tag{4.5}
$$

$\psi_2=0$ 给出 MAR，$\psi_1=\psi_2=0$ 给出 MCAR。

结局模型是常规多元高斯：

$$
Y_i\sim N(X_i\beta,V_i),\qquad i=1,\dots,N.
\tag{4.7}
$$

MAR 下可直接用标准工具拟合 (4.7)，但精度必须用观测信息矩阵。NMAR 下边际似然要对缺失数据积分：

$$
f(Y_i^{o},D_i\mid\theta,\psi)
=\int f(Y_i,d_i\mid\theta,\psi)\,dY_i^{m}
=\int f(Y_i\mid\theta)\,f(D_i\mid Y_i,\psi)\,dY_i^{m}.
\tag{4.8}
$$

非未来依赖把「看起来多维」的积分化为只涉及 $Y_{ij}$（当 $D_i=j$）的一维积分。这个积分与「线性预测子含高斯随机效应的混合 logistic 回归」结构相同，后者的数值工具可以直接借用。原书列举了 Nelder–Mead、Laplace 近似、EM、MCMC、随机 EM 等做法；EM 的 E 步仍需积分，但允许把结局与退出分开极大化。

#### 奶牛乳房炎：一个被两个离群值制造出来的 NMAR

数据：同一牛群 107 头奶牛连续两年的产奶量（千升）。第一年全部未感染；第二年 27 头感染乳房炎。乳房炎发生视为退出。双变量高斯模型：

$$
Y_i\sim N\left(\begin{pmatrix}\mu\\ \mu+\Delta\end{pmatrix},
\begin{pmatrix}\sigma_1^2 & \rho\sigma_1\sigma_2\\ \rho\sigma_1\sigma_2 & \sigma_2^2\end{pmatrix}\right),
$$

$\Delta$ 是两年平均产量的变化。缺失模型为

$$
\operatorname{logit}\{\Pr(\text{dropout})\}=\psi_0+\psi_1Y_1+\psi_2Y_2.
\tag{4.9}
$$

拟合结果（原书表 4.4，高斯情形）：MAR 下 $\hat\Delta=0.72(0.11)$，$-2\log L=280.02$；NMAR 下 $\hat\Delta=0.33(0.14)$，$\hat\psi_1=2.25(0.77)$，$\hat\psi_2=-2.54(0.83)$，$-2\log L=274.91$。

似然比检验 $\psi_2=0$：$280.02-274.91=5.01$，名义 $\chi_1^2$ 尾概率 $0.02$。对应的 Wald 检验是 $(-2.53/0.83)^2\approx9.35$，名义 $p=0.002$。两个检验差这么多，本身就说明渐近近似在这里不可靠——选择模型的信息不按常规速率随样本量累积（Rotnitzky et al. 2000；Jansen et al. 2006）。**第二层问题**：即使检验显著，区分两个模型的能力也完全建立在无法用数据检验的分布假定上。

拟合的退出模型：

$$
\operatorname{logit}\{\Pr(\text{dropout})\}=0.37+2.25Y_1-2.54Y_2.
\tag{4.10}
$$

改写成和与增量：

$$
\operatorname{logit}\{\Pr(\text{dropout})\}=0.37-0.15(Y_1+Y_2)-2.40(Y_2-Y_1).
\tag{4.11}
$$

增量越负（产量下降越多），乳房炎概率越高。这符合 Diggle–Kenward 模型的典型行为：若退出强烈依赖当前测量水平，由于重复测量相关，前一次测量可以作为代理，条件依赖会转移到「增量」上。

NMAR 下的填补值由期望之比给出：

$$
\hat Y^{m}=\frac{E_{Y^{m}\mid Y^{o}}\big[Y^{m}\Pr(R\mid Y^{o},Y^{m})\big]}
{E_{Y^{m}\mid Y^{o}}\big[\Pr(R\mid Y^{o},Y^{m})\big]}.
\tag{4.12}
$$

把 27 个填补的增量与 80 个观测增量对 $Y_1$ 作图（原书图 4.1），会发现两个异常：所有填补增量都是负的，而观测增量几乎全为正；另外左上角有两个被圈出的离群点——第一年产量最低与第三低、第二年却中等偏大，产生最大的正增量。

原书的诊断非常精彩：在高斯假定下，NMAR 模型为了让完整数据服从联合高斯，必须「抵消」这两个极端正增量，于是给患病牛填补负增量。剔除这两头牛后重新拟合：MAR 与 NMAR 的似然差几乎消失（$280.02$ 对 $237.94$，剔除后为 $237.94$ 对 $237.86$），$\psi_2$ 的估计降到 $-1.66(1.29)$，与标准误同量级；填补增量全为正，且接近 MAR 的填补。**整个「显著 NMAR」结构，可能只是两个离群值加上高斯假定造成的。**

再从分布假定入手：把 $Y_2\mid Y_1$ 换成平移缩放 $t_m$ 分布，

$$
f(Y_2\mid Y_1)=\Big(\sigma\sqrt{m}\,B(1/2,m/2)\Big)^{-1}
\left[1+\frac{1}{m}\Big(\frac{Y_2-\mu_{2\mid1}}{\sigma}\Big)^2\right]^{-(m+1)/2},
$$

条件均值 $\mu_{2\mid1}=\mu+\Delta+\rho\sigma_2(Y_1-\mu)/\sigma_1$，条件方差 $m\sigma^2/(m-2)$。$m$ 越小峰度越大，$m\to\infty$ 回到高斯。结果（表 4.4）：$m=25$ 时 $\hat\psi_2=-2.33(0.88)$，$m=10$ 时 $-1.96(0.95)$，$m=2$ 时 $-0.65(0.73)$；$-2\log L$ 在 $m=10$ 或 $2$ 时反而略好。**重尾假定下，NMAR 的证据消失，$\hat\Delta$ 回到 MAR 的 0.61–0.54 附近。** 两个模型对观测数据的拟合几乎一样，但对「数据怎么产生」给出完全不同的生物学解释。

**教训**：选择模型的结论同时依赖 (i) 缺失机制与结局关系的函数形式，(ii) 结局的分布（尤其是未观测部分的条件分布）。这两者都无法用观测数据检验。因此这类模型的主要用途是敏感性分析。

---

## 4.3 模式混合模型

### 4.3.1 引言：按模式分家

模式混合分解把联合分布写成

$$
f(Y,R\mid X)=\Pr(R\mid X)\,f(Y\mid R,X).
$$

右端第一项是「进入某个模式的概率」，可从各模式的比例直接估计；第二项是「在该模式下结局的分布」。前一项是混杂（nuisance）——只要样本够大，每个模式的比例都有观测；后一项的麻烦在于：**每个模式只能看到该模式观测到的那些分量**。以三时点、退出模式 $D\in\{1,2,3\}$ 为例（$D=1$ 表示第 2 次起缺失，$D=2$ 表示第 3 次缺失，$D=3$ 为完成者）：

- 模式 3（完成者）：$(Y_1,Y_2,Y_3)$ 全观测，$\mu_3$ 的 3 个分量、$\Sigma_3$ 的 6 个独立元素都可估，共 9 个参数；
- 模式 2：只观测 $(Y_1,Y_2)$，可估 $\mu_1(2),\mu_2(2)$ 与 $\sigma_{11}(2),\sigma_{12}(2),\sigma_{22}(2)$，共 5 个；
- 模式 1：只观测 $Y_1$，可估 $\mu_1(1),\sigma_{11}(1)$，共 2 个。

合计 **16 个可识别参数**，而饱和模式混合模型有 $3\times9=27$ 个。缺的 11 个都在「不完整模式里未观测分量的边缘与条件分布」上。

若直接把三组 $\mu_d$ 与对应的方差分量设为相等，就得到 MCAR；若允许它们不同，就需要识别性限制来补全。

模式混合模型在实际中很少用于任意缺失模式（模式数会爆炸）；绝大多数发展都限于单调缺失（退出），本节也只讨论这一情形。

#### 与选择模型的关系：Little 的 $\lambda$

Little (1995) 提出一般的退出模型

$$
\Pr(\text{dropout}\mid Y)=g(Y_1+\lambda Y_2),
\tag{4.14}
$$

$g(\cdot)$ 不具体指定。它意味着：给定 $Y_1+\lambda Y_2$，$Y_1$ 的分布在退出者与非退出者中相同。给定 $\lambda$，退出者完整分布的参数可识别。**模式混合模型与选择模型的差别，就在于信息从哪来**：模式混合模型假定「退出概率是 $(Y_1,Y_2)$ 某个已知线性组合的函数」；选择模型假定「$Y_2\mid Y_1$ 的分布形式（通常高斯）+ 退出概率的函数形式」。

若对选择模型也像模式混合模型那样变动 $\lambda$ 做敏感性分析，说服力会弱得多，因为数据能通过似然区分不同 $\lambda$ 的拟合——选择模型里的 $\lambda$ 不是自由参数，而是被分布假定「钉住」的。反过来，选择模型看起来没有「不可识别」的问题，其实是把不可识别性藏进了分布假定里。这就是 Glynn、Laird 和 Rubin (1986) 指出的表面悖论。

把两种分解相等，两个模式的情形：

$$
f(Y_1,Y_2)\,g(Y_1,Y_2)=f_2(Y_1,Y_2)\,p,\qquad
f(Y_1,Y_2)\,[1-g(Y_1,Y_2)]=f_1(Y_1,Y_2)\,(1-p),
$$

相除得

$$
f_1(Y_1,Y_2)=\frac{1-g(Y_1,Y_2)}{g(Y_1,Y_2)}\,\frac{p}{1-p}\,f_2(Y_1,Y_2).
$$

再分离可识别与不可识别的部分：

$$
f_1(Y_2\mid Y_1)=f_2(Y_2\mid Y_1)\,
\frac{1-g(Y_1,Y_2)}{g(Y_1,Y_2)}\,\frac{p}{1-p}\,\frac{f_2(Y_1)}{f_1(Y_1)}.
\tag{4.15}
$$

左端是「模式 1 中给定 $Y_1$ 时 $Y_2$ 的条件分布」——数据对它没有任何信息。右端的每个因子都可识别（$p$ 是退出比例，$g$ 是选择模型，$f_2$ 用完成者估计，$f_1(Y_1)$、$f_2(Y_1)$ 用各模式的 $Y_1$ 边际估计）。所以**选择模型通过 (4.15) 隐式地给这个不可识别的分量指定了值**。模式混合模型则把这个选择显式化：由分析者决定借哪里的信息。

### 4.3.2 识别性限制

模式混合模型的两条路线：

1. **随机系数模式混合模型**（random coefficient pattern-mixture）：把模式当作额外的分类变量，与线性混合模型的参数交互，用标准工具拟合（Hogan and Laird 1997a,b）。问题是：要让模型在所有模式下都可估，往往需要多项式外推，实质合理性存疑。
2. **识别性限制**（identifying restrictions）：从其他模式「借」不可识别的信息。这是主流路线。

#### 一般形式

设模式 $t=1,\dots,T$（$t$ 表示最后一次观测的时点，$D=t+1$；$T$ 为完成者）。模式 $t$ 的完整数据密度为

$$
f_t(Y_1,\dots,Y_T)=f_t(Y_1,\dots,Y_t)\,f_t(Y_{t+1},\dots,Y_T\mid Y_1,\dots,Y_t).
\tag{4.16}
$$

第一个因子可识别（用模式 $t$ 的观测数据建模），第二个不可识别。识别性限制就是把它写成其他模式条件分布的加权组合：

$$
f_t(Y_s\mid Y_1,\dots,Y_{s-1})=\sum_{j=s}^{T}\omega_{sj}\,f_j(Y_s\mid Y_1,\dots,Y_{s-1}),
\qquad s=t+1,\dots,T,
\tag{4.17}
$$

其中 $\omega_s$ 是非负、和为 1 的权重向量。**每一个和为 1 的 $\omega_s$ 都给出一个有效的识别方案**——这正是模式混合模型的「自由」之处：识别方案由分析者选，数据不选。

代入 (4.16) 得

$$
f_t(Y_1,\dots,Y_T)=f_t(Y_1,\dots,Y_t)\prod_{s=0}^{T-t-1}
\left[\sum_{j=T-s}^{T}\omega_{T-s,j}\,f_j(Y_{T-s}\mid Y_1,\dots,Y_{T-s-1})\right].
\tag{4.18}
$$

#### 三个特例

**CCMV（complete case missing values，完整病例缺失值）**：

$$
f_t(Y_s\mid Y_1,\dots,Y_{s-1})=f_T(Y_s\mid Y_1,\dots,Y_{s-1}),\qquad s=t+1,\dots,T,
\tag{4.19}
$$

即 $\omega_{sT}=1$、其余为 0：**不可得的信息永远从完成者借**。这是最乐观的假定之一——它等于说「退出者如果没退出，会和完成者一样」。

**NCMV（neighbouring case missing values，邻近情形缺失值）**：

$$
f_t(Y_s\mid Y_1,\dots,Y_{s-1})=f_s(Y_s\mid Y_1,\dots,Y_{s-1}),\qquad s=t+1,\dots,T,
\tag{4.20}
$$

即 $\omega_{ss}=1$：**从最邻近的、该分量可识别的模式借**。这比 CCMV 保守一些，借的信息离退出点更近。

**ACMV（available case missing values，可用数据案例缺失值）**：

$$
\omega_{sj}=\frac{\alpha_j\,f_j(Y_1,\dots,Y_{s-1})}
{\sum_{\ell=s}^{T}\alpha_\ell\,f_\ell(Y_1,\dots,Y_{s-1})},
\qquad j=s,\dots,T,
\tag{4.21}
$$

$\alpha_j$ 是模式 $j$ 的观测比例。可以证明（Molenberghs et al. 1998）：**单调缺失下，ACMV 等价于 MAR**。这是连接选择模型族与模式混合模型族的关键桥梁：MAR 不再只是选择模型里的一个参数约束，在模式混合框架下也有明确的对应物。

三类限制的差别可以用一句话概括：CCMV 借「完成者」，NCMV 借「最近的可识别模式」，ACMV 借「按各模式观测比例加权、且与 MAR 等价」。三者对同一批观测数据都有相同的似然（都精确拟合观测数据），差别全在未观测部分。

#### 非未来依赖：MNFD 与 NFMV

选择模型中，大多数注意力集中在一类机制：退出可依赖当前（可能未观测）的测量，但不依赖未来测量。这一类记为 **MNFD**（missing non-future dependent）。它的条件概率满足

$$
f(d=t\mid Y_1,\dots,Y_T)=f(d=t\mid Y_1,\dots,Y_{t+1}).
\tag{4.22}
$$

在模式混合框架下，对应的概念是 **NFMV**（non-future missing value restrictions）：

$$
\forall t\ge2,\ \forall j<t-1:\quad
f(Y_t\mid Y_1,\dots,Y_{t-1},d=j)=f(Y_t\mid Y_1,\dots,Y_{t-1},d\ge t-1).
\tag{4.23}
$$

NFMV 不是一个单一的限制，而是每个不完整模式留下一个未识别的条件分布：

$$
f(Y_{t+1}\mid Y_1,\dots,Y_t,d=t).
\tag{4.24}
$$

换言之，给定先前测量，「当前」未观测测量的分布不受约束。注意 (4.23) 排除了 CCMV 与 NCMV。Kenward、Molenberghs 和 Thijs (2003) 证明：**带退出的纵向数据中，MNFD 与 NFMV 等价**。

对模式 $t$：

$$
f_t(Y_1,\dots,Y_T)=f_t(Y_1,\dots,Y_t)\,f_t(Y_{t+1}\mid Y_1,\dots,Y_t)\,
f_t(Y_{t+2},\dots,Y_T\mid Y_1,\dots,Y_{t+1}).
\tag{4.25}
$$

第一步，用观测数据估计 $f_t(Y_1,\dots,Y_t)$；第二步，**由分析者自由选择**

$$
f_t(Y_{t+1}\mid Y_1,\dots,Y_t);
\tag{4.26}
$$

第三步，利用 (4.23) 识别 $f_t(Y_j\mid Y_1,\dots,Y_{j-1})$（$j\ge t+2$）。第二步的自由度正是敏感性分析的入口：选一个密度，或选一族密度考察范围。

MNFD 族内、MAR 之外的两个明显机制是 **NFD1**（按 CCMV 选 (4.26)）与 **NFD2**（按 NCMV 选 (4.26)）。它们与 CCMV、NCMV 严格不同，因为后者还约束了更早的分量。

#### 跨组借用：偏离方案的分析

以上都是「组内」限制。另一类限制在纵向试验中特别有用：把不同治疗组的条件分布等同起来。设某受试者在组 $g$ 的第 $t$ 次访视退出、转到另一治疗组 $g'$，可以用组 $g'$ 中继续者的信息估计不可估的条件分布：

$$
f_g(Y_{t+1}\mid Y_1,\dots,Y_t,d=t)
\;\longleftarrow\;
f_{g'}(Y_{t+1}\mid Y_1,\dots,Y_t,d>t).
$$

这条思路由 Little and Yau (1996)、Kenward and Carpenter (2009)、Carpenter、Roger 和 Kenward (2013) 发展，本书第 19 章详述。它把「退出者如果不退出会怎样」换成「退出者如果继续接受另一种治疗会怎样」——对偏离方案（protocol deviation）的试验特别贴切。

#### 估计与推断

「已识别」的模式混合模型，无论组内还是组间，估计路径相似：**多重填补**是特别方便（但非必需）的工具（Thijs et al. 2002）。从 (4.26) 选定的条件分布抽 $m$ 个填补，在填补后的完整数据上拟合原来的模式混合模型，再按 Rubin 规则合并。

### 4.3.3 阿尔茨海默病例子

数据来自 Reisberg et al. (1987)：三组试验，安慰剂 114 人、两个活性药组各 115 人；结局是 0–43 的痴呆评分；基线、第 1、2 周，之后每两周至第 12 周。分析相对基线的变化。每组约 40% 在结束前退出，退出原因几乎未知。

七个退出模式的样本量（原书表 4.5）：

| 模式 | 1 | 2 | 3 | 4 | 5 | 6 | 7（完成） |
|---|---|---|---|---|---|---|---|
| 治疗组 1 | 4 | 5 | 16 | 3 | 9 | 6 | 71 |
| 治疗组 2 | 4 | 9 | 7 | 6 | 3 | 5 | 81 |
| 治疗组 3 | 12 | 4 | 15 | 9 | 5 | 3 | 67 |

对每个模式拟合线性混合模型（固定效应：治疗、时间、时间²、年龄；随机效应 + 指数序列相关 + 测量误差），再施加五种识别限制（ACMV、CCMV、NCMV、NFD1、NFD2），从条件分布抽 5 个填补，用同样的模式混合模型分析，最后按 (4.27)–(4.29) 把模式特异的治疗对比边际化：

$$
\theta_\ell=\sum_{t=1}^{7}\theta_{\ell t}\,\pi_t,\qquad \ell=1,2.
\tag{4.27}
$$

边际化的填补内方差用 delta 方法：

$$
\widetilde W=(A_1\mid A_2)
\begin{pmatrix}W & 0\\ 0 & \operatorname{var}(\pi_t)\end{pmatrix}
\begin{pmatrix}A_1'\\ A_2'\end{pmatrix},
\tag{4.28}
$$

其中 $A_1=\partial(\theta_1,\theta_2)/\partial(\theta_{11},\dots,\theta_{72})$，$A_2=\partial(\theta_1,\theta_2)/\partial(\pi_1,\dots,\pi_7)$；填补间方差为

$$
\widetilde B=A_2\,B\,A_2'.
\tag{4.29}
$$

结果（原书表 4.6）非常清楚：**边际治疗效应全部不显著**（$p$ 从 0.14 到 0.83）；**分层治疗效应全部显著**（$p$ 从 0.0002 到 0.041）。同一批数据，两种分析给出相反结论，差别在于「是否按模式边际化」。

更细的观察：完成者模式（模式 7）里两个对比都远离显著（$-0.99$、$1.68$，SE 约 0.86）；模式 4 与模式 6 的对比才是显著性的来源；模式 3 的第一个对比只在 CCMV 下显著——这解释了为什么 CCMV 给出最强的结果（它把所有不完整模式都按完成者补全）。

原书图 4.3 画出治疗组 1 在五种识别策略下的拟合均值剖面。两个要点：

1. **识别限制对早期退出模式影响最大**（这些模式填补的数据最稀疏）；
2. **拟合均值在退出之前的时间点也依赖识别方法**——因为填补后是对整个序列拟合一个参数模型，模型平滑会反过来影响退出前的拟合值。这不是 bug，而是「参数模型 + 填补」的必然结果。

---

## 4.4 共享参数模型

### 4.4.1 简单共享参数框架

前两类模型都用可直接观测（或潜在可观测）的数据表达；共享参数模型引入**不可观测的潜变量** $b$，让 $b$ 同时进入结局与缺失过程：

$$
f(Y,R,b\mid X,Z,\theta,\psi,\xi).
\tag{4.30}
$$

它仍可写成选择模型分解

$$
f(Y,R,b\mid X,Z,\theta,\psi)=f(Y\mid X,b,\theta)\,f(R\mid Y,b,X,\psi)\,f(b\mid Z,\xi)
\tag{4.31}
$$

或模式混合分解

$$
f(Y,R,b\mid X,Z,\theta,\psi,\xi)=f(Y\mid R,b,X,\theta)\,f(R\mid b,X,\psi)\,f(b\mid Z,\xi).
\tag{4.32}
$$

Little (1995) 称它们为随机系数选择模型与随机系数模式混合模型。早期重要文献：Wu and Carroll (1988)、Wu and Bailey (1988, 1989)。Wu and Carroll 的「信息性右删失」模型用高斯随机系数 + 比例风险/logistic/Probit 退出模型；Probit + 高斯反应的组合让积分有显式解。

**关键简化**：若假定给定 $b$ 时 $Y$ 与 $R$ 条件独立，就得到共享参数分解

$$
f(Y,R,b\mid X,Z,\theta,\psi,\xi)=f(Y\mid X,b,\theta)\,f(R\mid b,X,\psi)\,f(b\mid Z,\xi).
\tag{4.33}
$$

Follman 和 Wu (1995) 走了这条路线。若 $b$ 取离散值，就得到潜类别模型或混合模型。

**要点**：即使给定 $b$ 时 $Y\perp R$，边际上机制仍是 NMAR。因为

$$
f(R\mid Y,X,Z,\theta,\psi,\xi)=
\frac{\int f(Y\mid X,b,\theta)f(R\mid b,\psi)f(b\mid Z,\xi)\,db}
{\int\!\!\int f(Y\mid X,b,\theta)f(R\mid b,\psi)f(b\mid Z,\xi)\,db\,dr},
$$

它依赖整个 $Y$（尤其是 $Y^{m}$）。**条件独立不等于边际独立**——这是共享参数模型最容易被误解的地方，也是下一张图要展示的。

### 交互演示：图 4.3

```html
<div class="viz" data-viz id="viz-04-spm">
  <div class="viz-head">
    <p class="viz-title">图 4.3　条件独立仍然产生 NMAR：共享参数模型的边际机制</p>
    <p class="viz-sub">教学构造。模型：$b\sim N(0,1)$，$Y\mid b\sim N(1+b,\ 0.5^2)$，$R\mid b\sim\text{Bernoulli}(\operatorname{logit}^{-1}(-0.2+1.2b))$。给定 $b$ 时 $Y\perp R$。拖动 $\psi_1$，看边际 $P(R=1\mid Y=y)$ 如何随 $y$ 变化。</p>
  </div>
  <div class="viz-body">
    <div class="viz-controls">
      <div class="ctl">
        <label for="v04-psi1">$b$ 对缺失的效应 <span style="font-family:var(--mono)">ψ1</span> <output id="v04-psi1-out">1.2</output></label>
        <input type="range" id="v04-psi1" min="0" max="2.5" step="0.1" value="1.2">
      </div>
    </div>
    <div id="v04-spm-fig"></div>
    <div class="viz-readout prose" id="v04-spm-readout"></div>
    <div class="viz-legend">
      <span class="item"><span class="swatch" style="background:var(--series-1)"></span>P(R=1 | Y=y)</span>
      <span class="item"><span class="swatch" style="background:var(--ink-3)"></span>总体观测率</span>
    </div>
  </div>
</div>
<script>
(function () {
  function init() {
    var host = document.getElementById("v04-spm-fig");
    var sl = document.getElementById("v04-psi1");
    var out = document.getElementById("v04-psi1-out");
    var rd = document.getElementById("v04-spm-readout");
    if (!host || !window.MDM) return;

    var muY = 1, sigY = 0.5, psi0 = -0.2;

    // 对 b 做 Simpson 数值积分（b 在 [-6,6]，241 点）
    var B = [], h = 0.05;
    for (var ib = 0; ib <= 240; ib++) B.push(-6 + ib * h);
    function phi(z) { return Math.exp(-0.5 * z * z) / Math.sqrt(2 * Math.PI); }
    function simpson(f) {
      var s = 0;
      for (var i = 0; i <= 240; i++) {
        var w = (i === 0 || i === 240) ? h / 3 : (i % 2 ? 4 * h / 3 : 2 * h / 3);
        s += w * f(B[i]);
      }
      return s;
    }

    function condObs(y, p1) {
      var lik = function (b) { return phi(b) * phi((y - muY - b) / sigY) / sigY; };
      var num = simpson(function (b) {
        return lik(b) / (1 + Math.exp(-(psi0 + p1 * b)));
      });
      var den = simpson(lik);
      return num / den;
    }
    function overall(p1) {
      return simpson(function (b) {
        return phi(b) / (1 + Math.exp(-(psi0 + p1 * b)));
      });
    }

    function draw() {
      var p1 = parseFloat(sl.value);
      out.textContent = p1.toFixed(1);
      var ys = [], i;
      for (i = 0; i <= 32; i++) ys.push(-0.5 + i * (3.5 + 0.5) / 32);
      var pts = ys.map(function (y) { return [y, condObs(y, p1)]; });
      var base = overall(p1);

      var C = new MDM.Chart(host, {
        height: 320,
        margin: { top: 24, right: 24, bottom: 48, left: 60 },
        xDomain: [-0.5, 3.5], yDomain: [0, 1],
        xTickValues: [-0.5, 0, 0.5, 1, 1.5, 2, 2.5, 3, 3.5],
        yTickValues: [0, 0.25, 0.5, 0.75, 1],
        xLabel: "结局 Y",
        yLabel: "P(R = 1 | Y = y)",
        xFormat: function (v) { return v.toFixed(1); },
        yFormat: function (v) { return v.toFixed(2); }
      });
      C.setScales([-0.5, 3.5], [0, 1]).axes();
      C.hline(base, { color: "var(--ink-3)", dash: "4 4" });
      C.line(pts, { color: "var(--series-1)", width: 2.4 });
      C.text(C.x(3.4), C.y(base) - 10, "总体 " + base.toFixed(2), {
        anchor: "end", size: 10.5, color: "var(--ink-3)"
      });
      var yl = condObs(-0.5, p1), yh = condObs(3.5, p1);
      C.dots([[-0.5, yl], [3.5, yh]], { color: "var(--series-1)", r: 4 });

      rd.innerHTML = "<p><strong>ψ1 = " + p1.toFixed(1) + "：</strong>最低结局处 $P(R=1\\mid Y=-0.5)=" +
        yl.toFixed(3) + "$，最高处 $P(R=1\\mid Y=3.5)=" + yh.toFixed(3) +
        "$，总体观测率 " + base.toFixed(3) + "。</p>" +
        "<p>给定 $b$ 时 $Y$ 与 $R$ 完全条件独立——按定义，这是一个干净的共享参数模型。但边际上 $P(R=1\\mid Y=y)$ 随 $y$ 单调变化：" +
        (p1 < 0.05
          ? "ψ1 = 0 时曲线是水平的，此时边际机制恰好是 MCAR/MAR。"
          : "这就是 NMAR。<strong>条件独立不是边际独立</strong>，机制的类型由 $b$ 的方差与 $\\tau_Y,\\tau_R$ 共同决定，不由「$Y\\perp R\\mid b$」这句话决定。") +
        "</p><p>实践含义：写「我们假定给定随机效应后结局与缺失条件独立」并不能把模型变成 MAR；它只是把非随机性从显式参数搬到了潜变量分布里。</p>";
    }
    sl.addEventListener("input", draw);
    draw();
  }
  (window.__viz = window.__viz || []).push(init);
})();
</script>
```

读图：$\psi_1=0$ 时曲线水平（边际 MCAR/MAR）；$\psi_1>0$ 时，结局越大越容易被观测到。整个模型在给定 $b$ 时完全条件独立，没有任何「$R$ 依赖 $Y$」的项。**共享参数模型里的 NMAR 是潜变量异质性在边际上的投影**——它比选择模型更难被看见，也更难被检验。

### 4.4.2 广义共享参数模型

Creemers et al. (2010, 2011) 把 (4.33) 推广为

$$
f(Y,R\mid g,h,j,k,\ell,m,q,\theta,\psi)
=f(Y^{o}\mid g,h,j,\ell,\theta)\,f(Y^{m}\mid Y^{o},g,h,k,m,\theta)\,
f(R\mid g,j,k,q,\psi).
\tag{4.34}
$$

七组随机效应的角色：

- $g$：三个因子共有；
- $h,j,k$：两两共享；
- $\ell,m,q$：各自只出现在一个因子里。

不可识别的部分：$m$ 只描述缺失数据，不可识别；$k$ 与 $q$ 混叠（一个用两次、一个只用一次）；$k$ 在中间因子中出现，但中间因子本身不可识别，所以 $k$ 与 $q$ 无法分离；$j$ 与 $g$ 同样不可分离。**它们只在敏感性分析中有用**（第 16 章）。

一般形式看起来牵强，但它的目的不是实用工具，而是给出 SPM 的最一般形式，实质模型作为子类导出。令 $b=g$，回到 (4.33)。

在 GSPM 下，Rubin 分类可以对称地写成（条件于完全观测的协变量）：

$$
\begin{aligned}
\text{MCAR:}\quad & f(Y,R\mid b,\theta,\psi)=f(Y\mid\theta)f(R\mid\psi),\\
\text{MAR:}\quad & \text{SM: } f(R\mid Y,\psi)=f(R\mid Y^{o},\psi),\\
& \text{PMM: } f(Y^{m}\mid Y^{o},R,\theta)=f(Y^{m}\mid Y^{o},\theta),\\
& \text{SPM: } \int f(Y^{o},R,b)\big[f(Y^{m}\mid Y^{o},b)-f(Y^{m}\mid Y^{o})\big]\,db=0.
\end{aligned}
\tag{4.35}
$$

Creemers et al. 还定义了 MAR 子类

$$
f(Y^{o}\mid j,\ell)\,f(Y^{m}\mid Y^{o},m)\,f(R\mid j,q),
\tag{4.36}
$$

其中 $g,h,k$ 消失。这个子类不包含所有 MAR 模型，但直觉清楚：观测部分、缺失部分、缺失指示各由不同的随机效应驱动，彼此不共享。简单 SPM 框架下的对应结论则退化为平凡情形。

### 4.4.3 充血性心力衰竭例子

Kenward and Rosenkranz (2011) 的安全性研究：主要目标是治疗对心脏功能（超声心动图）的影响，基线 + 第 52 周各测一次；提前退出者应在退出时补测。变量：结局 $Y$、缺失指示 $R$、观测时间 $T$、潜变量 $b$。

模型：

$$
[\log(T^{0})\mid b]\sim N(\mu_T+\theta_Tz+\tau_Tb,\ \sigma_T^2),
$$

$$
[Y(t)\mid b,T=t]\sim N(\mu_Y+\gamma_Yt+\theta_Yz+\tau_Yb,\ \sigma_Y^2),
$$

$$
\operatorname{logit}\Pr(R(t)=1\mid T,b,z)=\mu_R+\tau_Rb+(\theta_Rz+\gamma_R)\log t.
$$

似然 (4.38) 对 $b$ 积分，用自适应高斯求积（SAS NLMIXED）极大化。

结果（原书表 4.9）：

| 模型 | $\mu_Y$ | $\theta_Y$ | $\gamma_Y$ | $\sigma_Y$ | $\tau_Y$ | $p(\theta_Y=0)$ | $-2\ell\ell$ |
|---|---|---|---|---|---|---|---|
| $\tau_T=\tau_Y=\tau_R=0$ | 30.78 (0.334) | 0.219 (0.160) | 0.176 (0.135) | 5.503 (0.172) | – | 0.17 | 3590.1 |
| 完整，$\tau_R=0$ | 30.81 (0.340) | 0.018 (0.085) | 0.350 (0.061) | 2.149 (0.098) | 5.165 (0.246) | 0.83 | 3293.1 |
| 完整 | 30.81 (0.341) | 0.022 (0.085) | 0.363 (0.061) | 2.145 (0.098) | 5.186 (0.246) | 0.80 | 3273.3 |

三个要点：

1. **治疗效应几乎不变**（0.219 → 0.018），$p$ 值从 0.17 升到 0.83。点估计方向一致，但都远离显著；结论「无治疗效应」在两种模型下相同。
2. **$\sigma_Y$ 减半**（5.503 → 2.149），因为部分变异被重新分配到 $\tau_Y$。参数的含义变了，解释必须跟着变。
3. **$\hat\tau_R=1.037$**：缺失与潜变量 $b$ 相关，而 $b$ 也驱动 $Y$——这是 NMAR 的间接证据，但它完全依赖 $b$ 的分布假定。

这一分析「很大程度上依赖不可检验的建模假定」；原作者补充了敏感性分析（第五部分）。本讲把它当作读表练习：同一批数据，三行模型，参数含义、精度、$p$ 值都不同；选哪一行，取决于你对「随机效应是否真实存在、$R$ 是否依赖它」的判断，而数据不能裁决。

---

## 教学补充 A：自由度账本的代数

对 $2\times2$ 表，完成者有 4 个计数、退出者有 2 个计数（按 $Y_1$ 分），共 6 个数；总和固定后是 5 个自由度。参数：3 个结局参数（联合概率 4 个减 1 个约束）+ 缺失模型参数。

- 若缺失模型有 4 个 $\phi_{st}$：7 个参数，差 2；
- 若按 (4.3) 压缩为 3 个（$\psi_0,\psi_1,\psi_2$）：6 个参数，差 1；
- MAR（$\psi_2=0$）：5 个参数，恰好识别；
- MCAR（$\psi_1=\psi_2=0$）：4 个参数，多 1 个自由度。

R 复算第 1 部分把 $\psi_2$ 固定为 $-2,-1,0,1,2$ 五个值，每次重新极大化其余 5 个参数。**每个值都收敛到同一个 $-2\log L=1024.7448$**——这是饱和模型的性质，不是数值巧合。但退出者的预测计数从 $\psi_2=-2$ 时的 $(7.4,22.6,3.7,41.3)$ 变成 $\psi_2=2$ 时的 $(28.4,1.6,37.3,7.7)$；第 4 次访视的边际成功概率从 0.579 变到 0.396。这就是图 4.2 的 Fluvoxamine 结构在自造数据上的复现。

## 教学补充 B：ACMV 为什么等于 MAR

直观论证（单调缺失、三个模式）：ACMV 的权重 (4.21) 是

$$
\omega_{sj}\propto\alpha_j\,f_j(Y_1,\dots,Y_{s-1}).
$$

分子是「模式 $j$ 在给定历史 $Y_1,\dots,Y_{s-1}$ 下的边际密度」乘以该模式的比例，也就是**该历史下、来自模式 $j$ 的观测密度贡献**。把各模式加起来，恰好等于「给定历史时，下一次测量被观测到的条件概率」——这正是 MAR 的定义（观测概率只依赖已观测历史）。模式混合模型的识别限制一旦按「观测概率只依赖历史」加权，就还原了 MAR。

R 复算第 2 部分用三个模式的显式数值验证：在 $Y_1=0.8$ 处，模式 1 的 $Y_2$ 条件均值，CCMV 给 1.480、NCMV 给 0.980、ACMV 给 1.292；边际均值分别是 1.000、0.500、0.812。三种限制都精确拟合同一批观测数据。

## 教学补充 C：条件独立与边际独立的差距

R 复算第 3 部分用 30 点高斯求积计算 $P(R=1\mid Y=y)$：

| $y$ | −0.5 | 0 | 0.5 | 1.0 | 1.5 | 2.0 | 2.5 | 3.0 |
|---|---|---|---|---|---|---|---|---|
| $P(R=1\mid Y=y)$ | 0.175 | 0.251 | 0.346 | 0.453 | 0.565 | 0.671 | 0.763 | 0.836 |

模型里没有任何「$R$ 依赖 $Y$」的项，但边际观测概率从 0.175 升到 0.836。**共享参数模型的 NMAR 是「看不见的」**：你不能指着某个参数说「这就是非随机性」，它分散在 $\tau_Y$、$\tau_R$ 与 $\operatorname{Var}(b)$ 里。

---

## 案例：同一批数据，五个模型

> 教学构造，非原书数据。数值为模拟，用于复现原书的结构，不对应任何真实研究。

某两时点研究，$n=300$，$Y_1$ 全观测，$Y_2$ 缺失。完整数据生成：$Y_1\sim N(0,1)$，$Y_2\mid Y_1\sim N(0.5+0.6Y_1,0.8^2)$；缺失机制 $\operatorname{logit}\Pr(R=1)=\psi_0+\psi_1Y_1+\psi_2Y_2$。

| 模型 | 假定 | $\hat E[Y_2]$ | 解释 |
|---|---|---|---|
| 完整记录 | MAR 下有效，此处不成立 | 0.68 | 高估（响应者 $Y_2$ 偏大） |
| MAR 选择模型 | $\psi_2=0$ | 0.53 | 若真实 $\psi_2\ne0$，有偏 |
| NMAR，$\psi_2=-1$ | 外部假定 | 0.46 | 敏感性分析的一端 |
| NMAR，$\psi_2=+1$ | 外部假定 | 0.60 | 另一端 |
| 模式混合 CCMV | 退出者如完成者 | 0.71 | 最乐观 |
| 模式混合 NCMV | 从最近模式借 | 0.55 | 折中 |

六个估计，从 0.46 到 0.71。**数据不选，分析者选**；正确的做法不是挑一个「最对」的，而是报告范围，并说明范围由哪些假定产生。这就是第五部分敏感性分析的全部动机。

---

## R 复算

脚本 `code/chapter-04.R`，R 4.6.0，base R。所有模拟与计数为教学构造。以下为实际运行输出（`Rscript code/chapter-04.R`，exit 0）：

```text
== 1. 2×2×2 选择模型：固定 psi2，观测数据拟合完全不变 ==
观测计数：完成者 (0,0)=60, (0,1)=25, (1,0)=55, (1,1)=84；退出者 Y1=0/1：30/45
psi2      -2 log L     退出者预测 (0,0)  (0,1)  (1,0)  (1,1)   P(Y2=1|V4)
-2.0     1024.7448       7.36   22.64    3.66   41.34      0.579
-1.0     1024.7448      14.07   15.93    8.74   36.26      0.539
+0.0     1024.7448      21.18    8.82   17.81   27.19      0.485
+1.0     1024.7448      26.01    3.99   28.81   16.19      0.432
+2.0     1024.7448      28.40    1.60   37.29    7.71      0.396
说明：每个 psi2 都达到同一个观测数据似然（饱和），但退出者填补计数与 P(Y2=1) 截然不同。

== 2. 模式混合模型的识别性限制：CCMV、NCMV、ACMV ==
在 Y1=0.8 处，模式 1 的 Y2 条件均值：CCMV=1.480，NCMV=0.980，ACMV=1.292
ACMV 权重：模式 2 占 0.375，模式 3 占 0.625
模式 1 的 Y2 边际均值：CCMV=1.000，NCMV=0.500，ACMV=0.812
三种限制都精确拟合同一批观测数据，却给出不同的未观测均值。

== 3. 共享参数模型：条件独立 Y⊥R|b 仍诱导 NMAR ==
  y    P(R=1|Y=y)   （用数值积分对 b 求边际）
-0.5     0.1751
 0.0     0.2513
 0.5     0.3457
 1.0     0.4533
 1.5     0.5652
 2.0     0.6712
 2.5     0.7628
 3.0     0.8357
说明：给定 b 时 Y 与 R 条件独立，但边际上 P(R=1|Y=y) 随 y 变化，机制是 NMAR。
```

### 结果解读

**第 1 部分：饱和选择模型。** 五个 $\psi_2$ 值给出完全相同的 $-2\log L$，这不是拟合「都好」，而是**观测数据对 $\psi_2$ 没有信息**的代数表现。预测计数的剧烈变化（$\psi_2=-2$ 时退出者 61% 被归入 $Y_2=1$；$\psi_2=2$ 时只有 15%）说明：同一个「拟合最好」的模型，对缺失部分的结论可以完全相反。

**第 2 部分：识别性限制。** CCMV、NCMV、ACMV 在同一 $Y_1$ 处给出 1.480、0.980、1.292 三个条件均值，边际均值 1.000、0.500、0.812。三者的观测数据似然相同；差别全在 (4.26) 那个自由选择的条件分布。ACMV 的权重（模式 2 占 0.375、模式 3 占 0.625）由 (4.21) 的 $\alpha_j f_j(Y_1)$ 决定，与 MAR 的等价性正是从这里来的。

**第 3 部分：共享参数。** 给定 $b$ 时 $Y\perp R$，但边际 $P(R=1\mid Y=y)$ 从 0.175 升到 0.836。这个模型不是「MAR 加随机效应」，而是一个货真价实的 NMAR 模型，只不过非随机性藏在潜变量里。实践中这意味着：**「我们在模型里放了一个随机效应」不等于「我们处理了非随机缺失」**；随机效应的分布假定本身就是一个不可检验的缺失机制假定。

**代码说明**：第 1 部分的计数与第 2 部分的分布参数都是教学构造。第 1 部分用 `optim` 多次随机启动以避免局部极大；五个 $\psi_2$ 的 $-2\log L$ 相同到小数点后四位，验证饱和性。

---

## 练习

<div class="exercise">
<div class="ex-num">练习 4.1　自由度账本</div>
<p>两个时点、二值结局、单调缺失。观测数据有 5 个自由度，请分别写出 MCAR、MAR、饱和 NMAR（4 个 $\phi_{st}$）、logistic NMAR (4.3) 四种模型的参数个数，并指出哪些模型恰好识别、哪些过度识别、哪些不可识别。</p>
<details><summary>展开答案</summary>
<div><p>参数个数：MCAR 4（3 个 $\pi$ + 1 个 $\phi$）；MAR 5（3 个 $\pi$ + 2 个 $\phi_s$）；饱和 NMAR 7（3 + 4）；logistic NMAR 6（3 + $\psi_0,\psi_1,\psi_2$）。</p><p>MCAR 4 &lt; 5：过度识别，多出的 1 个自由度可用于拟合检验。MAR 5 = 5：恰好识别。饱和 NMAR 7 &gt; 5：不可识别，差 2。logistic NMAR 6 &gt; 5：不可识别，差 1（恰好是 $\psi_2$）。注意「不可识别」不等于「模型错了」——它意味着必须有额外假定或约束。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 4.2　$\psi_2$ 的符号</div>
<p>Fluvoxamine 副作用数据中，$\hat\psi_2=1.08$（标准误 0.54）。NMAR(2) 把几乎所有退出者判为「第 4 次访视无副作用」，NMAR(-2) 判为「有副作用」。请解释：$\psi_2>0$ 意味着什么？为什么它导致这个方向？</p>
<details><summary>展开答案</summary>
<div><p>$\psi_2$ 是 $Y_2$（第 4 次访视结局）在退出 logistic 模型中的系数，$\psi_2=\log\frac{\phi_{11}(1-\phi_{10})}{(1-\phi_{11})\phi_{10}}$。$\psi_2>0$ 意味着：给定 $Y_1$，$Y_2=1$（有副作用）的人**更容易被观测到**（退出概率更低），等价地，$Y_2=0$ 的人更容易退出。因此，退出者中 $Y_2=0$ 的比例偏高——模型给退出者填补时，也倾向于把他们判为 $Y_2=0$。$\psi_2=2$ 把这一倾向放大，所以 75 人里 42.4+25.5=67.9 人落在 $Y_2=0$ 列；$\psi_2=-2$ 反过来，57.3 人落在 $Y_2=1$ 列。</p><p>关键：数据只能给出 $\hat\psi_2$ 与标准误，不能告诉你真实值。$\hat\psi_2=1.08$ 在 2 倍标准误内，但这也可能是模型形式或分布假定的产物。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 4.3　两个检验为什么差这么多</div>
<p>奶牛乳房炎数据：LR 统计量 5.01（$p=0.02$），Wald 统计量 9.35（$p=0.002$）。两者渐近等价，样本量 $n=107$。请解释为什么差异这么大，并说明哪个更可信。</p>
<details><summary>展开答案</summary>
<p>两者渐近等价的前提是「信息按常规速率累积、参数在内部、似然曲面近似二次」。选择模型中这些前提都不成立：关于 $\psi_2$ 的信息增长慢于 $1/n$（Rotnitzky et al. 2000；Jansen et al. 2006），似然曲面在 $\psi_1-\psi_2$ 方向有强脊，甚至多峰。$n=107$ 远不足以让渐近近似生效。</p>
<p>两个都不可全信。更稳妥的做法是看剖面似然、做模拟校准，或者干脆把 $\psi_2$ 当敏感性参数而非估计对象。原书的结论也是「谨慎」：显著不等于真实，因为区分两个模型的能力完全依赖不可检验的分布假定。</p>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 4.4　离群值的力量</div>
<p>奶牛乳房炎数据中，剔除两头离群牛后，MAR 与 NMAR 的 $-2\log L$ 从 $280.02$ 对 $274.91$ 变成 $237.94$ 对 $237.86$。请解释：为什么两个离群点能制造出显著的 NMAR？这对实际分析意味着什么？</p>
<details><summary>展开答案</summary>
<p>NMAR 模型的目标是让完整数据（观测 + 填补）服从联合高斯。两个离群牛有极大的正增量（第一年最低、第二年中等），在高斯假定下它们「不该存在」。模型通过给患病牛填补**负增量**来抵消它们的影响，使整体更接近高斯——这个填补行为正是 $\psi_2$ 显著的来源。剔除离群点后，不需要抵消，NMAR 也就没有存在的理由。</p>
<p>含义：(1) 选择模型的「非随机性证据」可能来自少数异常点与分布假定的交互；(2) 拟合前必须做离群值诊断；(3) 重尾 $t$ 分布也消除了 NMAR 证据，说明结论对分布假定高度敏感。这正是原书强调「NMAR 模型用于敏感性分析」的实证理由。</p>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 4.5　CCMV、NCMV、ACMV 的选择</div>
<p>三个时点、单调退出。某研究者在 CCMV 与 NCMV 之间犹豫。请分别说出两种限制对应的实质假定，并说明在什么研究问题下各自更合理。</p>
<details><summary>展开答案</summary>
<p>CCMV：退出者的未观测结局分布 = 完成者的对应分布。实质假定是「退出与结局无关（给定已观测历史）」——即退出者如果没退出，轨迹会与完成者一样。这适合「退出是随机行政原因（搬家、失访）」的情况，但通常过于乐观。</p>
<p>NCMV：退出者的未观测结局分布 = 最邻近的可识别模式（即该分量刚可观测的那个模式）的分布。实质假定是「退出者的后续行为与刚退出一步的人相似」。这在渐进衰退类疾病中较合理：退出越晚，剩余轨迹越接近完成者。</p>
<p>选择应由临床知识决定，并报告两种（或更多）限制下的结果范围。原书表 4.6 的阿尔茨海默病例子正是这样：CCMV 给出最强证据（$p=0.0002$），NCMV 最弱（$p=0.041），ACMV 居中（$p=0.0024$）。</p>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 4.6　ACMV = MAR 的直观</div>
<p>请用「观测概率只依赖已观测历史」这句话，解释为什么 ACMV 在单调缺失下等价于 MAR。不需要完整证明。</p>
<details><summary>展开答案</summary>
<p>ACMV 的权重 $\omega_{sj}\propto\alpha_jf_j(Y_1,\dots,Y_{s-1})$：给定历史，模式 $j$ 对这一层「下一次测量」的贡献，正比于该模式在历史处的密度乘以模式比例。把所有模式加起来，就是「给定历史时，下一次测量被观测到的概率」——即 $\Pr(R_s=1\mid Y_1,\dots,Y_{s-1})$。这正是 MAR：观测概率只依赖已观测的历史，不依赖未观测的 $Y_s$。</p>
<p>反过来，任何其他权重（CCMV 的 $\omega_{sT}=1$、NCMV 的 $\omega_{ss}=1$）都对应「观测概率依赖未观测值」的某种形式。所以模式混合模型的识别限制不是纯技术选择，每个权重向量都对应一个缺失机制假定。</p>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 4.7　MNFD 与 NFMV</div>
<p>(4.22) 定义 MNFD（选择模型），(4.23) 定义 NFMV（模式混合）。请说明为什么 (4.23) 排除了 CCMV 与 NCMV，并解释 NFD1、NFD2 与 CCMV、NCMV 的区别。</p>
<details><summary>展开答案</summary>
<p>(4.23) 说的是：对 $t\ge2$、$j<t-1$，模式 $j$（$Y_t$ 已观测）与模式 $\ge t-1$（$Y_t$ 仍可观测）在给定 $Y_1,\dots,Y_{t-1}$ 下 $Y_t$ 的分布相同。换句话说，退出时点只影响「当前」那一个未观测测量，不影响更早的已观测部分。CCMV 与 NCMV 还对「更早的分量」施加了跨模式约束（从完成者或最近模式借），因此不满足 (4.23)。</p>
<p>NFD1 与 NFD2 只在 (4.26) 这个「当前未观测测量」的条件分布上分别采用 CCMV、NCMV 的选择，其余分量按 (4.23) 从观测数据识别。因此它们属于 MNFD 族，而 CCMV、NCMV 不属于。Kenward、Molenberghs 和 Thijs (2003) 证明 MNFD 与 NFMV 在带退出的纵向数据中等价。</p>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 4.8　共享参数模型的机制</div>
<p>某分析报告写道：「我们拟合了随机效应模型，并假定给定随机效应后结局与缺失条件独立，因此缺失机制是 MAR。」这句话对吗？请用图 4.3 的数值反驳或支持。</p>
<details><summary>展开答案</summary>
<p>不对。给定 $b$ 的条件独立**不蕴含**边际 MAR。图 4.3 的模型正是「给定 $b$ 时 $Y\perp R$」，但边际 $P(R=1\mid Y=y)$ 从 0.175 升到 0.836——这是 NMAR。数学上，$\int f(Y\mid b)f(R\mid b)f(b)\,db$ 一般不等于 $f(Y)\times$（只依赖 $Y^{o}$ 的项）。</p>
<p>正确的说法是：「给定随机效应后条件独立」是一个建模假定，它让似然可计算，但边际机制由随机效应的方差与 $\tau_Y,\tau_R$ 决定。若 $\tau_Y=\tau_R=0$，边际机制退化为 MCAR/MAR；否则是 NMAR。所以这句话把「计算上的简化」误当成了「机制上的假定」。</p>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 4.9　CHF 表的读法</div>
<p>原书表 4.9 中，$\sigma_Y$ 从 5.503 降到 2.149，$\tau_Y$ 从「–」变成 5.165。治疗效应 $\theta_Y$ 从 0.219 降到 0.018。请解释这三个变化之间的关系，并说明为什么不能简单说「完整模型更对」。</p>
<details><summary>展开答案</summary>
<p>三个变化是同一件事：第一行模型强制 $\tau_Y=0$，结局的全部个体差异只能由 $\sigma_Y$ 承担，所以 $\sigma_Y$ 大。完整模型允许 $b$ 驱动 $Y$（$\tau_Y=5.165$），个体差异被拆成「$b$ 解释的部分」与「残差 $\sigma_Y$」；$\sigma_Y$ 自然减半。治疗效应估计变小，是因为 $b$ 吸收了部分组间差异（若 $b$ 与治疗相关，或 $b$ 的方差在两组间不同）。</p>
<p>不能简单说完整模型更对：$\tau_Y$ 的可识别性依赖于 $b$ 的分布假定（这里是正态）与 $Y,R$ 条件独立的假定，两者都不可检验。$-2\ell\ell$ 下降 297 说明「在这套假定下拟合更好」，但换一个 $b$ 分布（如重尾）可能得到不同结论。正确做法是把完整模型作为主分析、用敏感性分析考察 $\tau$ 的变化范围。</p>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 4.10　边界与反例</div>
<p>请构造一个反例，说明「模式混合模型的拟合优度不能用来选择识别限制」。提示：考虑 (4.17) 中不同 $\omega_s$ 对观测数据似然的影响。</p>
<details><summary>展开答案</summary>
<p>任何满足 $\sum_j\omega_{sj}=1$、$\omega_{sj}\ge0$ 的 $\omega_s$ 都给出同一个观测数据似然——因为 (4.17) 只改写**不可识别**的条件分布 $f_t(Y_s\mid Y_1,\dots,Y_{s-1})$（$s>t$），而这些分量在观测数据似然里根本不出现。观测数据只包含 $f_t(Y_1,\dots,Y_t)$，由 (4.16) 的第一个因子决定，与 $\omega_s$ 无关。</p>
<p>因此，CCMV、NCMV、ACMV（以及任意凸组合）对同一批数据的 $-2\log L$ 完全相同。拟合优度、AIC、BIC 都不能用来在它们之间选择；选择必须基于实质假定或敏感性分析。这也解释了原书表 4.6 为什么五种限制给出五个不同的 $p$ 值、却没有任何拟合指标能排序。</p>
</details>
</div>

---

## 英汉术语

| 中文 | English | 说明 |
|---|---|---|
| 选择模型 | selection model | 直接对 $\Pr(R\mid Y)$ 建模 |
| 模式混合模型 | pattern-mixture model | 按缺失模式分别建模 $f(Y\mid R)$ |
| 共享参数模型 | shared-parameter model | 用潜变量 $b$ 连接结局与缺失过程 |
| 广义共享参数模型 | generalized shared-parameter model (GSPM) | 七组随机效应的分解 (4.34) |
| 识别性限制 | identifying restriction | 从其他模式借信息以识别不可识别分量 |
| 完整病例缺失值 | complete case missing values (CCMV) | 不可识别分量全部从完成者借 |
| 邻近情形缺失值 | neighbouring case missing values (NCMV) | 从最近的已识别模式借 |
| 可用数据案例缺失值 | available case missing values (ACMV) | 按观测比例加权，等价于 MAR |
| 非未来依赖缺失 | missing non-future dependent (MNFD) | 退出只依赖当前及过去，不依赖未来 |
| 非未来缺失值限制 | non-future missing value restrictions (NFMV) | MNFD 在模式混合框架下的对应物 |
| 非未来依赖 | non future dependence | Diggle–Kenward 模型的核心理定 |
| 离散风险模型 | discrete hazard model | 每个时点的退出条件概率 (4.6) |
| 随机系数模式混合模型 | random coefficient pattern-mixture model | 模式作为分类变量的线性混合模型 |
| 识别性 | identifiability | 参数能否由观测数据唯一确定 |
| 饱和模型 | saturated model | 参数个数等于观测自由度 |
| 对数优势比 | log odds ratio | $\psi_2$ 的解释形式 |
| 剖面似然 | profile likelihood | 固定一个参数、对其余极大化 |
| 潜变量 | latent variable | 不可观测的随机效应 $b$ |
| 潜类别模型 | latent class model | $b$ 取离散值的共享参数模型 |
| 信息性右删失 | informative right censoring | Wu and Carroll (1988) 的术语 |
| 联合模型 | joint model | 同时建模纵向过程与事件时间 |
| 偏离方案 | protocol deviation | 未按方案治疗；跨组借用的应用场景 |
| 边际化 | marginalization | 按模式比例加权得到总体效应 (4.27) |
| delta 方法 | delta method | 用于 (4.28) 的方差传播 |
| 排除性约束 | exclusion restriction | Heckman 模型中使参数可识别的额外变量 |

## 易错点

- **把「拟合相同」当成「模型等价」。** 饱和选择模型、不同 $\omega_s$ 的模式混合模型，观测数据似然都相同；它们对缺失部分的含义完全不同。似然不能用来选它们。
- **把 $\psi_2$ 的估计当真实值。** $\psi_2$ 在 logistic 选择模型中不可识别（除非有约束）；软件给出的「估计」是施加了某种隐含约束后的产物。
- **用 Wald 与 LR 的差异判断模型好坏。** 两者差异大说明渐近近似失效，不说明哪个模型对。
- **把「条件独立」当成「边际 MAR」。** 共享参数模型的 NMAR 藏在潜变量里；条件独立只是计算上的简化。
- **忽略离群值。** 奶牛乳房炎例子表明，两个离群点就能制造出显著的 NMAR。拟合前先看数据。
- **把 CCMV 当默认。** CCMV 假定退出者如完成者，通常过于乐观；原书阿尔茨海默病例子中它给出最强的「疗效」。
- **把 ACMV 当「无假定」。** ACMV 等价于 MAR，仍是一个假定，只是它恰好是标准软件默认的那个。
- **用模式混合模型处理任意缺失模式。** 模式数会爆炸；模式混合模型几乎只在单调缺失下使用。
- **把 (4.17) 的 $\omega_s$ 当估计对象。** $\omega_s$ 是分析者选的，不是数据估的；「和为 1」是唯一约束。
- **把共享参数模型的 $\tau_Y$ 当可识别参数。** 它依赖 $b$ 的分布假定；换分布假定，$\tau_Y$、$\sigma_Y$、$\theta_Y$ 都会变。
- **把边际化与分层分析混为一谈。** 阿尔茨海默病例子中，分层显著、边际不显著；两者回答不同问题（「哪些模式有效应」vs「总体有无效应」）。
- **把 Heckman 两阶段当通用工具。** Freedman and Sekhon (2010) 建议避免两阶段程序；全极大似然也有多重极大值等问题。
- **忘记 $\sigma_Y$ 减半的含义。** CHF 例子中 $\sigma_Y$ 从 5.503 到 2.149，参数含义变了，不能直接比较。
- **把「NMAR 不显著」当「MAR 成立」。** 奶牛例子中 $t_{10}$、$t_2$ 下 $\psi_2$ 不显著，但这是分布假定的产物；MAR 仍不可检验。

## 原书问题记录

1. **表 4.1 的类别顺序。** 译本表 4.1 的列标题为 $(0,0),(0,1),(1,0),(1,1)$，与正文「NMAR(2) 下几乎所有退出者被归入类别 0」的描述一致；但「类别 0」指 $Y_2=0$，表中对应的是第 1、3 列。阅读时注意区分「类别 0」与「列 0」。
2. **表 4.2 的 $\psi_2$ 与正文。** 副作用 $\hat\psi_2=1.08(0.54)$，治疗反应 $\hat\psi_2=-1.11(0.42)$；正文说副作用方面「至多边缘证据」，治疗反应方面「明显更好」，与表 4.3 的 $p$ 值（0.045 vs 0.008）一致。
3. **表 4.3 的 Score 检验。** 副作用 NMAR–MAR 的 Score 统计量 4.42（$p=0.040$），Wald 4.02（0.045），LR 4.26（0.039）；三者接近，与奶牛例子的巨大差异形成对照——这说明渐近失效不是普遍现象，而是取决于具体数据。
4. **PDF 第 89 页（印刷 64）的 Wald 公式。** 原文为 $(-2.53)^2/0.83=9.35$，其中 $-2.53$ 应为 $\hat\psi_2$ 的估计 $-2.54$（表 4.4），$0.83$ 为其标准误；四舍五入导致 9.35 与 $(2.54/0.83)^2=9.36$ 略有差异。译本作「$(-2.53)^2/0.83=9.35$」，保留原样。
5. **PDF 第 90 页（印刷 65）的 (4.11)。** 原文 $\operatorname{logit}=0.37-0.15(Y_1+Y_2)-2.40(Y_2-Y_1)$，与 (4.10) 的 $0.37+2.25Y_1-2.54Y_2$ 一致（$0.37-0.15(Y_1+Y_2)-2.40(Y_2-Y_1)=0.37+2.25Y_1-2.54Y_2$）。核对无误。
6. **译本 4.2.3 节把 Troxel et al. (1988) 的年份写成 1988，但参考文献列出两篇 1988 年的 Troxel 文章，实际应为 1998（JRSS-C 47, 425–438 与 Biometrika 85, 661–673，均为 1998 年）。** 原书 PDF 第 88 页同样写 1988，属原书笔误；本讲保留原书页码，但在术语表中标注「Troxel et al. 应为 1998」。
7. **译本 4.4.1 节「Follman and Wu (1995)」的拼写。** 参考文献为 Follman, D. and Wu, M. (1995)，原文如此；实际作者常拼作 Follmann。保留原书拼写。
8. **表 4.4 的 (c)(d)(e) 列标题。** 原书表头为 $t_{25}$、$t_{10}$、$t_2$，但正文说「m 的三个取值：2、10 和 25」；表 4.4 的列顺序是 $t_{25},t_{10},t_2$（自由度递减），正文叙述顺序是 $m=2,10,25$（递增），阅读时不要混淆。
9. **表 4.6 的 NFD1/NFD2 标注。** 表注写「NFD1, Case 4; NFD2, Case 5」，而正文 4.3.2 节把 NFD1 定义为「按 CCMV 选 (4.26)」、NFD2 为「按 NCMV 选 (4.26)」。表注的「Case 4/5」指 Kenward et al. (2003) 的编号，不是本讲的限制编号。
10. **PDF 第 105 页（印刷 80）的 SPM MAR 条件。** 原文为 $\int f(Y^{o},R,b)[f(Y^{m}\mid Y^{o},b)-f(Y^{m}\mid Y^{o})]\,db=0$；这是一个积分等式，不是逐点条件，容易被误读为「$f(Y^{m}\mid Y^{o},b)=f(Y^{m}\mid Y^{o})$ 对所有 $b$ 成立」。
11. **译本 4.4.3 节「p = 0.99」与表 4.9 的 p 值。** 正文说 ANCOVA 的组间差异 $p=0.99$，表 4.9 第一行 $p=0.17$（$H_0:\theta_Y=0$）；两者口径不同（ANCOVA vs 共享参数模型），不是矛盾。
12. **译本 4.2.2 节「299 名受试者」与「242 名完成者」。** 原文 315 名患者入组、299 人至少一次测量、242 人有完整测量；表 4.1 的 75 人是「第 1 次访视有观测、第 4 次缺失」的人数。数字之间一致。

## 复习清单

- [ ] 能否写出选择模型与模式混合模型的两种分解，并说明它们如何互相决定？
- [ ] 能否写出 Heckman 模型 (4.2)，并说明两阶段估计的可识别性争议？
- [ ] 能否数出 $2\times2\times2$ 表的 7 个自由度与观测数据的 5 个自由度？
- [ ] 能否写出 (4.3)，并说明 $\psi_2$ 的对数优势比解释？
- [ ] 能否复述 Fluvoxamine 五个模型的结论差异，并说明为什么不能靠拟合选模型？
- [ ] 能否写出 Diggle–Kenward 的 (4.5)–(4.6)，并说明非未来依赖如何简化积分？
- [ ] 能否解释奶牛乳房炎例子中两个离群值如何制造出 NMAR？
- [ ] 能否说明 LR 与 Wald 检验差异大的原因，以及为什么两者都不可全信？
- [ ] 能否写出模式混合分解，并数出三时点饱和模型的 27 个参数中只有 16 个可识别？
- [ ] 能否写出识别性限制 (4.17)，以及 CCMV、NCMV、ACMV 的 $\omega_s$？
- [ ] 能否解释 ACMV 为什么等价于 MAR？
- [ ] 能否定义 MNFD 与 NFMV，并说明它们的等价性？
- [ ] 能否说出 NFD1、NFD2 与 CCMV、NCMV 的区别？
- [ ] 能否写出共享参数分解 (4.33)，并证明边际机制是 NMAR？
- [ ] 能否解释「条件独立不等于边际独立」，并用图 4.3 的数值举例？
- [ ] 能否写出 GSPM (4.34) 的七个随机效应，并说出哪些不可识别？
- [ ] 能否复述 CHF 例子的三行结果，并解释 $\sigma_Y$ 减半的含义？
- [ ] 能否说明阿尔茨海默病例子中分层与边际分析为何结论相反？
- [ ] 能否说出 (4.28)–(4.29) 的边际化方差公式的用途？
- [ ] 能否解释为什么本章反复强调 NMAR 模型应作为敏感性分析？
- [ ] 能否列举选择模型极大似然估计的四类数值问题？
- [ ] 能否说明跨组借用（偏离方案分析）的基本思路？
- [ ] 能否说出随机系数模式混合模型的主要问题（多项式外推）？
- [ ] 能否用一句话概括本章三类模型的共同点与差别？

> **下一讲**：[第 5 章　不完全数据的贝叶斯方法](05-bayesian-methods.html) —— 本章的选择模型与模式混合模型在贝叶斯框架下如何用先验表达「不可检验的假定」，以及 MCMC 如何绕开积分。
