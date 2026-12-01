# 第 1 章　生存分析导论

## 学习目标

读完这一讲，你应该能够：

1. 用一句话说清"生存分析"分析的是什么数据，以及它与普通回归分析的根本区别；
2. 区分右删失、左删失、区间删失，并判断一个具体研究里出现的是哪一种；
3. 解释"独立删失"的含义，并说出一个违反它的真实场景；
4. 区分研究时间（study time）与患者时间（patient time），说明为什么这个区分重要；
5. 在生存函数 $S(t)$、风险函数 $h(t)$、累积风险函数 $H(t)$ 之间自由换算；
6. 给定一个风险函数的形状，说出它对应的生存曲线长什么样，反之亦然。

## 先修检查

这一讲需要你熟悉：

- **概率密度函数与分布函数**：知道 $f(t)$ 是密度、$F(t)=\int_0^t f(u)\,du$ 是分布函数；
- **条件概率**：知道 $\mathrm{P}(A\mid B)=\mathrm{P}(AB)/\mathrm{P}(B)$；
- **积分与求导的基本操作**：能看懂 $\int_0^t$ 和 $\mathrm{d}/\mathrm{d}t$ 的含义。

如果条件概率的生疏，先复习这一条：$\mathrm{P}(A\mid B)$ 是"在 $B$ 已经发生的条件下 $A$ 发生的概率"。整章的风险函数都建立在这个概念上。

---

## 1.1 生存分析是什么

生存分析（survival analysis）分析的是一类特殊的数据：**从一个明确定义的时间原点，到某个特定事件发生为止所经历的时间**。

这个定义里有三个要素，每一个都需要在研究设计阶段确定：

| 要素 | 含义 | 例子 |
|---|---|---|
| **时间原点** | 随访从哪一刻开始 | 随机化日期、确诊日期、手术日期、开始用药日期 |
| **事件（终点）** | 什么算"发生了" | 死亡、复发、疾病进展、停用避孕器 |
| **时间尺度** | 用什么单位计时 | 天、周、月、年 |

三者合起来定义了你要分析的变量 $T$。**换一个原点或换一个终点，就是另一个研究问题**——这不是文字游戏，而是实践中最常见的分析错误来源。

例如，在一项比较两种降压药对心血管事件影响的试验中：

- 原点是随机化还是首次服药？两者通常相差几天，但若分析"至首次服药的时间"，原点就必须是随机化，否则会引入 immortal time bias；
- 终点是心血管死亡、全因死亡、还是首次发生主要不良心血管事件（MACE）？三个问题的临床含义完全不同；
- 时间单位用天还是月？对估计值没有影响，但对数值稳定性有轻微影响。

> **作者的观点**：Collett 强调，生存分析的方法同样适用于非致死终点。当终点是疼痛缓解、症状复发这类事件时，数据常被称为**事件发生时间数据**（time-to-event data），而本书介绍的方法完全适用。

### 1.1.1 生存分析不只用于医学

同一套数学工具在很多领域独立发展，各有各的名字：

| 领域 | 名称 | 典型问题 |
|---|---|---|
| 生物医学 | 生存分析 | 患者确诊后存活多久 |
| 社会学 | 事件史分析（event history analysis） | 失业持续多久 |
| 经济学 | 持续时间分析（duration analysis） | 失业持续多久、贷款多久还清 |
| 工程 | 可靠性分析（reliability analysis） | 零件多久失效 |
| 犯罪学 | — | 出狱后多久再犯 |
| 市场营销 | — | 客户多久流失 |

原书第 1.1 节逐一列举了这些应用。它们的共同结构是：**有一个起始状态，有一个终止事件，观察可能被截断**。只要结构相同，方法就相同。

> **教学补充**：原书列举这些领域是为了说明方法的普适性。但对医学统计师而言，更实际的意义是：当你在文献中看到"duration model""hazard model""failure-time model"时，要知道它们说的是同一件事。

---

## 1.2 生存数据为什么特殊

在进入公式之前，必须先理解：**为什么不能直接用 $t$ 检验、线性回归或 logistic 回归分析生存时间？**

原因有三个，按重要性排序：

### 原因一：删失（censoring）

这是最根本的原因。你往往**不知道**某些个体的真实生存时间：

- 研究结束时还活着的患者，你只知道"至少活了这么久"；
- 失访的患者，你只知道"最后一次联系时还活着"；
- 死于无关原因的患者，其"至目标事件的时间"也被截断了。

如果直接丢掉这些个体，会系统性高估风险（因为删失者往往预后较好）；如果把删失时间当作事件时间，会系统性低估生存。**删失信息必须被正确地纳入似然函数**，这正是生存分析方法的全部技术核心。

### 原因二：分布偏态

即使没有删失，生存时间也通常**右偏**：多数人活一段时间，少数人活很久。直方图有一个长长的右尾。

这意味着：

- 均值不是好的概括量（会被长尾拉高，且对极端值敏感）；
- 基于正态假设的检验不适用；
- **中位数和分位数**是更合适的概括量。

### 原因三：时间不是等间隔的

患者在不同日历时间入组，随访长度不同。在比较两组时，若一组的随访时间普遍更长，直接比较"观察到的事件数"或"平均生存时间"会产生偏倚。生存分析的方法通过**风险集**（risk set）的构造自动处理这一点。

> **关键洞察**：生存分析的所有方法，本质上都是在回答同一个问题——**在时刻 $t$ 仍处于风险中的人里，事件发生的速率是多少？** 这个"条件"结构自动处理了不同随访长度带来的问题。

---

## 1.2.1 删失的三种类型

### 右删失（right censoring）

最常见。**真实生存时间大于观察到的随访时间**：

$$
T > C
$$

其中 $C$ 是删失时间。你观察到的是 $\min(T, C)$ 和一个指示变量 $\delta$（事件发生为 1，删失为 0）。

产生右删失的典型情形：

| 情形 | 说明 | 性质 |
|---|---|---|
| **行政性删失**（administrative censoring） | 研究在预定日期结束，仍存活者被删失 | 通常独立，因为结束日期在分析前已定 |
| **失访**（loss to follow-up） | 患者迁居、拒绝随访 | 可能依赖，需检查 |
| **竞争事件** | 死于无关原因 | 视研究问题而定（见第 12 章） |

**行政性删失是"好"的删失**：删失机制在查看数据之前就已确定，与患者的预后无关。失访则可能是"坏"的：如果病情恶化的人更容易失访，删失就与生存相关。

> **原书的例子**：在 IUD 研究中，研究方案要求记录每位女性自入组起两年的出血情况。但实际上无法在整整两年时逐一检查，所以有三个大于 104 周、且为右删失的停用时间。这是典型的行政性删失。

### 左删失（left censoring）

**真实生存时间小于观察到的值**：

$$
T < C
$$

你只知道事件在某个检查点之前已经发生，但不知道确切时间。

原书的例子：一项研究关注肿瘤切除后的复发时间。术后 3 个月检查时，部分患者已被发现复发。对这些患者，真实复发时间小于 3 个月，但具体是哪一天不知道——只知道"在 3 个月之内"。

左删失在医学研究中比右删失少见得多，本书的重点是右删失。

### 区间删失（interval censoring）

**你知道事件发生在某个区间内，但不知道确切时间**：

$$
L < T \le R
$$

还是肿瘤复发的例子：术后 3 个月检查时无病，术后 6 个月检查时发现复发。那么真实复发时间在 3 到 6 个月之间。

区间删失在以下场景中很常见：

- 定期随访的慢性病（糖尿病视网膜病变、HIV 的 CD4 下降）；
- 需要实验室检查才能确认的事件（病毒学失败）；
- 器械的定期检修。

**左删失可以看作区间删失的特例**：区间是 $(0, C]$。**右删失也是特例**：区间是 $(C, \infty)$。

第 9 章专门处理区间删失数据。

### 三种删失的图示

下面的交互图把三种删失放在同一条时间轴上。横轴是真实时间，每个点代表一个个体。

```html
<div class="viz" data-viz>
  <div class="viz-head">
    <p class="viz-title">图 1.1　三种删失类型</p>
    <p class="viz-sub">点击按钮切换三种情形。实线是已知的随访区间，虚线表示真实时间未知，橙色标记是删失点或区间边界。</p>
  </div>
  <div class="viz-body">
    <div class="viz-controls">
      <div class="ctl" style="flex-direction:row;gap:8px">
        <button class="btn primary" data-mode="right">右删失</button>
        <button class="btn" data-mode="left">左删失</button>
        <button class="btn" data-mode="interval">区间删失</button>
      </div>
    </div>
    <div id="censor-viz"></div>
    <div class="viz-readout" id="censor-readout"></div>
  </div>
</div>
<script>
(function () {
  function init() {
    var host = document.getElementById("censor-viz");
    var readout = document.getElementById("censor-readout");
    if (!host) return;
    var mode = "right";

    var cases = {
      right: {
        title: "右删失：只知道至少活了这么久",
        obs: [ {id:"A", t:4.2, c:null}, {id:"B", t:6.8, c:null}, {id:"C", t:3.1, c:3.1}, {id:"D", t:7.5, c:null}, {id:"E", t:2.4, c:2.4} ],
        note: "C 和 E 在随访结束时仍存活（或失访）。真实时间 T 未知，但已知 T > C。"
      },
      left: {
        title: "左删失：只知道在检查点之前已经发生",
        obs: [ {id:"A", t:4.2, c:null}, {id:"B", t:6.8, c:null}, {id:"C", t:1.1, c:1.1}, {id:"D", t:7.5, c:null}, {id:"E", t:0.6, c:0.6} ],
        note: "C 和 E 在第一次检查（t=1.1）时已发现事件。真实时间 T 未知，但已知 T < 1.1。"
      },
      interval: {
        title: "区间删失：只知道发生在两次检查之间",
        obs: [ {id:"A", t:4.2, c:null}, {id:"B", t:6.8, c:null}, {id:"C", t:2.6, c:[2.0,3.2]}, {id:"D", t:7.5, c:null}, {id:"E", t:1.5, c:[1.0,2.0]} ],
        note: "C 和 E 在 t=1.0/2.0 时无病，在下一次检查时发现事件。真实时间在区间内。"
      }
    };

    function svgEl(tag, attrs) {
      var e = document.createElementNS("http://www.w3.org/2000/svg", tag);
      for (var k in attrs) e.setAttribute(k, attrs[k]);
      return e;
    }

    function draw() {
      var d = cases[mode];
      var W = 800, H = 340, m = { l: 62, r: 34, t: 46, b: 62 };
      host.innerHTML = "";
      var svg = svgEl("svg", { viewBox: "0 0 " + W + " " + H });
      svg.style.width = "100%";
      host.appendChild(svg);
      var x = function (v) { return m.l + (v / 9) * (W - m.l - m.r); };
      var rowY = function (i) { return m.t + 26 + i * 42; };

      // 标题
      var t2 = svgEl("text", { x: m.l, y: 22, fill: "var(--ink)", "font-size": "13.5", "font-weight": "650" });
      t2.textContent = d.title;
      svg.appendChild(t2);

      // 网格 + 刻度
      for (var g = 0; g <= 9; g++) {
        svg.appendChild(svgEl("line", {
          x1: x(g), x2: x(g), y1: m.t, y2: H - m.b,
          stroke: "var(--line)", "stroke-width": 1,
        }));
        var tx = svgEl("text", { x: x(g), y: H - m.b + 19, "text-anchor": "middle", fill: "var(--ink-3)", "font-size": "11" });
        tx.textContent = g;
        svg.appendChild(tx);
      }
      var xl = svgEl("text", { x: (m.l + W - m.r) / 2, y: H - 12, "text-anchor": "middle", class: "axis-title" });
      xl.textContent = "时间（任意单位）";
      svg.appendChild(xl);

      d.obs.forEach(function (o, i) {
        var y = rowY(i);
        var lab = svgEl("text", {
          x: m.l - 16, y: y + 4, "text-anchor": "end",
          fill: "var(--ink-2)", "font-size": "12", "font-weight": "600",
        });
        lab.textContent = o.id;
        svg.appendChild(lab);

        // 已知信息段
        var line = svgEl("line", {
          x1: x(0), x2: x(o.t), y1: y, y2: y,
          stroke: "var(--series-1)", "stroke-width": 2.4,
          "stroke-dasharray": o.c !== null ? "6 4" : "none",
        });
        svg.appendChild(line);

        var dot = svgEl("circle", {
          cx: x(o.t), cy: y, r: 5,
          fill: o.c === null ? "var(--series-1)" : "var(--surface-1)",
          stroke: "var(--series-1)", "stroke-width": 2,
        });
        svg.appendChild(dot);

        if (o.c !== null) {
          if (Array.isArray(o.c)) {
            var cxp = x(o.c[0]), cxp2 = x(o.c[1]);
            svg.appendChild(svgEl("rect", {
              x: cxp, y: y - 11, width: Math.max(3, cxp2 - cxp), height: 22,
              fill: "var(--series-4)", opacity: .22, rx: 2,
            }));
            [cxp, cxp2].forEach(function (px) {
              svg.appendChild(svgEl("line", {
                x1: px, x2: px, y1: y - 11, y2: y + 11,
                stroke: "var(--series-4)", "stroke-width": 2.4,
              }));
            });
            var q = svgEl("text", {
              x: (cxp + cxp2) / 2, y: y - 16, "text-anchor": "middle",
              fill: "var(--series-4)", "font-size": "11",
            });
            q.textContent = "真实 T 在此区间";
            svg.appendChild(q);
          } else {
            var cxp3 = x(o.c);
            svg.appendChild(svgEl("line", {
              x1: cxp3, x2: cxp3, y1: y - 10, y2: y + 10,
              stroke: "var(--series-4)", "stroke-width": 2.6,
            }));
            var q2 = svgEl("text", {
              x: cxp3, y: y - 16, "text-anchor": "middle",
              fill: "var(--series-4)", "font-size": "11",
            });
            q2.textContent = mode === "right" ? "真实 T > 此点" : "真实 T < 此点";
            svg.appendChild(q2);
          }
        }
      });

      // 图例
      var ly = H - 40;
      var legend = [
        { c: "var(--series-1)", label: "已知的随访区间", dash: null },
        { c: "var(--series-4)", label: mode === "interval" ? "区间删失的界限" : "删失点", dash: null },
      ];
      legend.forEach(function (item, i) {
        var lx = m.l + i * 200;
        svg.appendChild(svgEl("line", {
          x1: lx, x2: lx + 20, y1: ly, y2: ly, stroke: item.c, "stroke-width": 2.4,
        }));
        var lt = svgEl("text", { x: lx + 27, y: ly + 4, fill: "var(--ink-3)", "font-size": "11" });
        lt.textContent = item.label;
        svg.appendChild(lt);
      });

      readout.innerHTML = '<span><span class="k">读法</span>' + d.note + '</span>';
    }

    document.querySelectorAll("[data-mode]").forEach(function (b) {
      b.addEventListener("click", function () {
        mode = b.getAttribute("data-mode");
        document.querySelectorAll("[data-mode]").forEach(function (x) { x.classList.remove("primary"); });
        b.classList.add("primary");
        draw();
      });
    });
    draw();
    host.closest("[data-viz]").__redraw = draw;
  }
  (window.__viz = window.__viz || []).push(init);
})();
</script>
```

> **易错点**：右删失的时间 $C$ 是一个**下界**（真实时间至少是 $C$），左删失的时间是一个**上界**（真实时间至多是 $C$），区间删失给出的是**上下界**。在写似然函数时，右删失贡献 $S(C)$，左删失贡献 $F(C)$，区间删失贡献 $S(L)-S(R)$。这个区别在第 9 章会详细展开。

---

## 1.2.2 独立删失

所有标准的生存分析方法都依赖一个关键假设：**独立删失**（independent censoring），也叫**非信息性删失**（non-informative censoring）。

严格地说，假设是：

> 个体的真实生存时间 $T$ 与其删失时间 $C$ 相互独立。

用条件的形式表达：在给定所有相关预后变量的条件下，

$$
\mathrm{P}(T \mid C, \mathbf{x}) = \mathrm{P}(T \mid \mathbf{x})
$$

也就是说，**知道一个人什么时候被删失，不改变你对他生存时间的判断**（在已知协变量的前提下）。

### 什么时候成立

| 场景 | 是否独立 | 理由 |
|---|---|---|
| 行政性删失（预定日期结束研究） | 通常成立 | 结束日期在查看数据前已定，与患者预后无关 |
| 随机失访（迁居等） | 通常成立 | 删失机制与生存无系统关联 |
| 因病情恶化退出治疗 | **不成立** | 病情恶化预示更短的生存，退出与 $T$ 相关 |
| 竞争事件（死于其他原因） | 取决于问题 | 对"至某原因死亡"是信息性的；对"全因死亡"则不是删失 |

### 为什么这个假设重要

考虑一个极端例子：假设所有预后差的患者都在第 1 天退出研究。那么剩下的都是预后好的患者，KM 曲线会显示极好的生存——但这个结论是错的，因为它只反映了幸存者。

**独立删失保证：在时刻 $t$ 被删失的人，可以代表同一时刻仍在风险集中的其他人。** 这样，风险集才能无偏地代表"如果没有人删失，本该观察到的人群"。

> **作者的观点**：Collett 指出，当分析时点是在查看数据之前就预先确定的，仍存活者的预后可以认为与删失无关。但如果是因身体状况恶化而撤除治疗，就不能作这一假设。这类删失称为**依赖删失**（dependent censoring）或**信息性删失**（informative censoring），第 14 章专门讨论。

### 一个容易忽略的细节

独立删失是**条件**于协变量的。也就是说，即使删失在边际上依赖于预后（例如病情重的人更容易失访），只要在模型中**纳入了这些预后变量**，删失仍可能是独立的。

这解释了一个实践中的现象：加入重要的预后协变量后，原本"可疑"的删失可能变得可接受。但反过来，如果模型遗漏了关键的预后变量，独立删失假设就可能被违反。

---

## 1.2.3 研究时间与患者时间

这是原书中一个看似简单、但极易混淆的区分。

- **研究时间**（study time）：以**日历时间**计，从研究开始算起。所有患者共用同一条时间轴。
- **患者时间**（patient time）：以**患者自己的时间原点**计，从入组算起。每个患者有自己的一条时间轴。

下图重现了原书图 1.1 和图 1.2 的 8 名患者。点击按钮在两种视角之间切换。

```html
<div class="viz" data-viz>
  <div class="viz-head">
    <p class="viz-title">图 1.2　研究时间与患者时间</p>
    <p class="viz-sub">依据原书图 1.1、1.2 重绘。D = 死亡，L = 失访，A = 研究结束时仍存活。</p>
  </div>
  <div class="viz-body">
    <div class="viz-controls">
      <div class="ctl" style="flex-direction:row;gap:8px">
        <button class="btn primary" data-view="study">研究时间（日历）</button>
        <button class="btn" data-view="patient">患者时间（各自原点）</button>
      </div>
    </div>
    <div id="timeline-viz"></div>
    <div class="viz-readout" id="timeline-readout"></div>
  </div>
</div>
<script>
(function () {
  function init() {
    var host = document.getElementById("timeline-viz");
    var readout = document.getElementById("timeline-readout");
    if (!host) return;
    // entry, exit, status, 相对研究总时长
    var pts = [
      { id: 1, entry: 0.02, exit: 0.63, st: "D" },
      { id: 2, entry: 0.06, exit: 0.79, st: "L" },
      { id: 3, entry: 0.13, exit: 1.00, st: "A" },
      { id: 4, entry: 0.00, exit: 0.94, st: "D" },
      { id: 5, entry: 0.33, exit: 0.39, st: "D" },
      { id: 6, entry: 0.29, exit: 1.00, st: "A" },
      { id: 7, entry: 0.28, exit: 0.36, st: "L" },
      { id: 8, entry: 0.46, exit: 0.73, st: "D" }
    ];
    var view = "study";

    function draw() {
      var W = 800, H = 360, m = { l: 62, r: 40, t: 34, b: 48 };
      host.innerHTML = "";
      var svg = document.createElementNS("http://www.w3.org/2000/svg", "svg");
      svg.setAttribute("viewBox", "0 0 " + W + " " + H);
      svg.style.width = "100%";
      host.appendChild(svg);

      var total = view === "study" ? 1.0 : 0.8;
      var x = function (v) { return m.l + (v / total) * (W - m.l - m.r); };
      var rowY = function (i) { return m.t + 26 + i * 34; };

      // baseline
      var bl = document.createElementNS("http://www.w3.org/2000/svg", "line");
      bl.setAttribute("x1", m.l); bl.setAttribute("x2", W - m.r);
      bl.setAttribute("y1", H - m.b); bl.setAttribute("y2", H - m.b);
      bl.setAttribute("stroke", "var(--line-strong)"); svg.appendChild(bl);

      // end of recruitment line (study view)
      if (view === "study") {
        var eor = document.createElementNS("http://www.w3.org/2000/svg", "line");
        eor.setAttribute("x1", x(0.48)); eor.setAttribute("x2", x(0.48));
        eor.setAttribute("y1", m.t); eor.setAttribute("y2", H - m.b);
        eor.setAttribute("stroke", "var(--line-strong)"); eor.setAttribute("stroke-dasharray", "4 4");
        svg.appendChild(eor);
        var et = document.createElementNS("http://www.w3.org/2000/svg", "text");
        et.setAttribute("x", x(0.48) + 6); et.setAttribute("y", m.t + 10);
        et.setAttribute("fill", "var(--ink-3)"); et.setAttribute("font-size", "11");
        et.textContent = "招募结束"; svg.appendChild(et);
        var eos = document.createElementNS("http://www.w3.org/2000/svg", "text");
        eos.setAttribute("x", W - m.r); eos.setAttribute("y", m.t + 10);
        eos.setAttribute("text-anchor", "end");
        eos.setAttribute("fill", "var(--ink-3)"); eos.setAttribute("font-size", "11");
        eos.textContent = "研究结束"; svg.appendChild(eos);
      }

      var xl = document.createElementNS("http://www.w3.org/2000/svg", "text");
      xl.setAttribute("x", (m.l + W - m.r) / 2); xl.setAttribute("y", H - 10);
      xl.setAttribute("text-anchor", "middle"); xl.setAttribute("class", "axis-title");
      xl.textContent = view === "study" ? "研究时间（日历）" : "患者时间（自入组起）";
      svg.appendChild(xl);

      pts.forEach(function (p, i) {
        var y = rowY(i);
        var start = view === "study" ? p.entry : 0;
        var end = view === "study" ? p.exit : (p.exit - p.entry) / 0.48 * 0.48;
        if (view === "patient") end = (p.exit - p.entry);

        var lab = document.createElementNS("http://www.w3.org/2000/svg", "text");
        lab.setAttribute("x", m.l - 16); lab.setAttribute("y", y + 4);
        lab.setAttribute("text-anchor", "end"); lab.setAttribute("fill", "var(--ink-2)");
        lab.setAttribute("font-size", "12"); lab.textContent = p.id;
        svg.appendChild(lab);

        var ln = document.createElementNS("http://www.w3.org/2000/svg", "line");
        ln.setAttribute("x1", x(start)); ln.setAttribute("x2", x(end));
        ln.setAttribute("y1", y); ln.setAttribute("y2", y);
        ln.setAttribute("stroke", "var(--series-1)"); ln.setAttribute("stroke-width", 2);
        svg.appendChild(ln);

        var st = document.createElementNS("http://www.w3.org/2000/svg", "circle");
        st.setAttribute("cx", x(start)); st.setAttribute("cy", y); st.setAttribute("r", 4);
        st.setAttribute("fill", "var(--series-1)"); svg.appendChild(st);

        var en = document.createElementNS("http://www.w3.org/2000/svg", "rect");
        en.setAttribute("x", x(end) - 4); en.setAttribute("y", y - 4);
        en.setAttribute("width", 8); en.setAttribute("height", 8);
        en.setAttribute("fill", p.st === "D" ? "var(--series-2)" : p.st === "L" ? "var(--series-4)" : "var(--series-3)");
        svg.appendChild(en);

        var tg = document.createElementNS("http://www.w3.org/2000/svg", "text");
        tg.setAttribute("x", x(end) + 10); tg.setAttribute("y", y + 4);
        tg.setAttribute("fill", "var(--ink-3)"); tg.setAttribute("font-size", "11");
        tg.textContent = p.st; svg.appendChild(tg);
      });

      readout.innerHTML = view === "study"
        ? '<span><span class="k">研究时间</span>所有患者共用日历轴。入组有先后，随访长度不同——这就是为什么不能直接比较"观察到的生存时间"。</span>'
        : '<span><span class="k">患者时间</span>把每个人的入组时刻平移到 0。患者 5 和 7 的生存时间很短，患者 3 和 6 在研究结束时仍未发生事件（删失）。</span>';
    }

    document.querySelectorAll("[data-view]").forEach(function (b) {
      b.addEventListener("click", function () {
        view = b.getAttribute("data-view");
        document.querySelectorAll("[data-view]").forEach(function (x) { x.classList.remove("primary"); });
        b.classList.add("primary");
        draw();
      });
    });
    draw();
    host.closest("[data-viz]").__redraw = draw;
  }
  (window.__viz = window.__viz || []).push(init);
})();
</script>
```

**为什么这个区分重要？**

1. **生存时间必须用患者时间**。用日历时间会把"入组晚"误当成"生存短"。
2. **行政性删失发生在研究时间上**，但转化为患者时间后，每个人的删失时间不同（等于研究结束日期减去入组日期）。
3. **时间依赖的协变量**（第 8 章）必须在研究时间上定义，再映射回患者时间。
4. **竞争风险中的日历时间趋势**（第 12 章）需要研究时间视角。

> **作者的观点**：原书强调，实际记录的数据是每个个体的入组日期和死亡/最后已知存活日期，生存时间由两者相减得到。大多数统计软件都能完成这个换算。

---

## 1.3 四个贯穿全书的例子

原书用四个数据集贯穿全书。它们的规模都不大（18 到 48 例），这样既便于手工核对计算，也便于把软件输出与书中的表格对照。**这四个数据集在本教程中全部可用，交互图直接使用真实数据。**

### 例 1.1　IUD 停用时间

**研究问题**：女性从开始使用宫内节育器（Multiload 250）到因月经出血问题停用，需要多久？

- **时间原点**：开始使用 IUD 的第一天
- **终点**：因出血问题停用
- **样本**：18 名女性，18–35 岁，均有两次既往妊娠史
- **数据**：表 1.1，单位为周，带星号者为删失

```
10  13* 18* 19  23* 30  36  38* 54*
56* 59  75  93  97  104* 107 107* 107*
```

**为什么有删失**：有些女性停用是因为想怀孕或不再需要避孕，有些失访。研究方案要求记录两年（104 周）的出血情况，但无法在整整两年时逐一检查，所以有三个大于 104 周且右删失的时间。

**分析目标**：估计停用时间的分布，特别是中位停用时间，以及"使用 $t$ 周后仍在使用的概率"。

### 例 1.2　乳腺癌的 HPA 染色

**研究问题**：HPA 染色阳性（提示肿瘤有转移潜能）是否预示更差的生存？

- **时间原点**：手术日期
- **终点**：死于乳腺癌
- **样本**：45 名女性（13 例阴性，32 例阳性），1969–1971 年间接受乳房切除术，II–IV 级肿瘤
- **数据**：表 1.2，单位为月

**删失的处理**：1987 年 7 月研究结束时仍存活者、生存状态不详者、以及死于其他原因者，均视为右删失。

**分析目标**：比较两组生存经历是否有差异。

> **教学补充**：这个数据集是本书中唯一一个两组样本量明显不平衡的例子（13 vs 32）。这在实际研究中很常见，也让 log-rank 检验的方差计算更有教学价值。

### 例 1.3　多发性骨髓瘤

**研究问题**：哪些危险因素影响骨髓瘤患者的生存？

- **时间原点**：确诊日期
- **终点**：死于多发性骨髓瘤
- **样本**：48 名患者，50–80 岁
- **协变量**：年龄、性别、血尿素氮（Bun）、血钙（Ca）、血红蛋白（Hb）、浆细胞百分比（Pcells）、Bence-Jones 蛋白（Protein）
- **数据**：表 1.3，单位为月，status = 1 表示死亡，0 表示删失

**分析目标**：考察 Bun、Ca、Hb、Pcells、Protein 对生存的影响，以及这些影响是否随年龄或性别改变。

> **教学补充**：这是全书使用最频繁的数据集，第 2、3、4、5、7、16 章都会用到。它的 48 例、36 个事件规模适中，Cox 模型能稳定收敛，是学习模型选择的理想数据。

### 例 1.4　前列腺癌的两种治疗

**研究问题**：DES（己烯雌酚）与安慰剂相比，是否延长前列腺癌患者的生存？

- **时间原点**：随机化日期
- **终点**：死于前列腺癌
- **设计**：双盲随机对照试验（VACURG, 1967）
- **样本**：38 名 III 期患者，无心血管疾病史，ECG 正常
- **协变量**：年龄、血清血红蛋白、肿瘤大小、Gleason 指数
- **数据**：表 1.4，单位为月

**分析目标**：确定 DES 组是否比安慰剂组生存更久。

> **重要提醒**：原书特别指出，即使来自随机化试验，也不应假定两组的预后因素分布相同。如果安慰剂组的肿瘤平均更大，而不校正肿瘤大小，治疗效应会被高估。这是第 3 章要处理的问题。

---

## 1.4 三个核心函数

生存分析的所有内容都围绕三个函数展开。**彻底理解它们之间的关系，是学好后面所有章节的前提。**

### 1.4.1 生存函数

设 $T$ 是非负随机变量，表示生存时间。其分布函数为

$$
F(t) = \mathrm{P}(T < t) = \int_0^t f(u)\,\mathrm{d}u \tag{1.1}
$$

$F(t)$ 也叫**累积发病率函数**（cumulative incidence function），因为它给出"在 $t$ 之前发生死亡"的累积概率。

**生存函数**定义为生存时间大于或等于 $t$ 的概率：

$$
S(t) = \mathrm{P}(T \geqslant t) = 1 - F(t) \tag{1.2}
$$

性质：

| 性质 | 说明 |
|---|---|
| $S(0) = 1$ | 时间原点时所有人都活着 |
| $S(\infty) = 0$ | 最终所有人都经历事件 |
| 单调不增 | 生存概率只能下降 |
| 右连续阶梯（经验版本） | 在观测到的死亡时间处下降 |

> **注意**：原书用 $T \geqslant t$（大于等于），有些教材用 $T > t$。对连续分布两者相同；对离散的观测时间，这个细节会影响 $S(t)$ 在跳跃点的取值。本书采用 $T \geqslant t$，即 $S(t)$ 在死亡时间处**包含**该时刻的死亡，因此 $S(t)$ 在跳跃点取跳跃后的值。

### 1.4.2 风险函数

风险函数（hazard function）是生存分析中**最核心**的概念。它回答的问题是：

> **已经活到时刻 $t$ 的人，在 $t$ 这一瞬间发生事件的速率是多少？**

正式定义：

$$
h(t) = \lim_{\delta t \to 0}\left\{\frac{\mathrm{P}(t \leqslant T < t+\delta t \mid T \geqslant t)}{\delta t}\right\} \tag{1.3}
$$

拆解这个定义：

1. 分子 $\mathrm{P}(t \leqslant T < t+\delta t \mid T \geqslant t)$ 是**条件概率**：在活到 $t$ 的条件下，在接下来 $\delta t$ 时间内死亡的概率；
2. 除以 $\delta t$ 把它变成**单位时间的速率**；
3. 取极限得到**瞬时速率**。

$h(t)$ 的别名很多：风险率、瞬时死亡率、强度率（intensity rate）、死亡力（force of mortality）。在英文文献中，hazard rate、hazard function、instantaneous death rate 是同义词。

**直观理解**：如果时间以天计，$h(t)$ 近似等于"在第 $t$ 天开始时仍存活的人，在这一天内死亡的概率"。更准确地说，$h(t)\,\delta t$ 是"活到 $t$ 的人在 $(t, t+\delta t)$ 内死亡的概率"（当 $\delta t$ 很小时）。

**风险函数不是概率**：它可以大于 1（如果时间单位很小）。例如，若以年为单位 $h(t)=0.5$，换成年为单位的概率约 0.39；但若以月为单位，$h(t)$ 约为 0.0417，概率约 0.0408。**风险函数的数值依赖于时间单位**，这是初学者常犯的错误。

### 从定义推出 $h(t) = f(t)/S(t)$

利用条件概率公式 $\mathrm{P}(A\mid B) = \mathrm{P}(AB)/\mathrm{P}(B)$：

$$
\mathrm{P}(t \leqslant T < t+\delta t \mid T \geqslant t) = \frac{\mathrm{P}(t \leqslant T < t+\delta t)}{\mathrm{P}(T \geqslant t)} = \frac{F(t+\delta t)-F(t)}{S(t)}
$$

于是

$$
h(t) = \lim_{\delta t \to 0}\left\{\frac{F(t+\delta t)-F(t)}{\delta t}\right\}\frac{1}{S(t)} = \frac{f(t)}{S(t)} \tag{1.4}
$$

这个式子说明：**风险 = 密度 / 生存概率**。分母 $S(t)$ 起"放大"作用——当存活人数减少时，同样的死亡密度对应更高的个体风险。

### 1.4.3 累积风险函数

由 (1.4) 可得

$$
h(t) = -\frac{\mathrm{d}}{\mathrm{d}t}\{\log S(t)\} \tag{1.5}
$$

两边从 0 到 $t$ 积分：

$$
S(t) = \exp\{-H(t)\} \tag{1.6}
$$

其中

$$
H(t) = \int_0^t h(u)\,\mathrm{d}u \tag{1.7}
$$

$H(t)$ 称为**累积风险函数**（cumulative hazard function）或**积分风险函数**。由 (1.6) 还可得到

$$
H(t) = -\log S(t) \tag{1.8}
$$

**解释**：$H(t)$ 是截至时刻 $t$ 的累积风险。如果事件是死亡，$H(t)$ 概括了"死亡在 $t$ 之前尚未发生"的条件下的累积死亡风险。在**多重事件**的情形下，$H(t)$ 还可以解释为 $(0,t)$ 区间内**期望发生的事件数**。

> **作者的提醒**：$H(t)$ 可以大于 1。由 (1.8)，$H(t) \geqslant 1$ 当且仅当 $S(t) \leqslant e^{-1} = 0.37$。这意味着"在 $(0,t)$ 内预期发生一个以上的事件"。对死亡而言，这个解释要求"死后立即复活"——所以只有在事件可以重复发生（感染、偏头痛、癫痫发作）时，把 $H(t)$ 解释为期望事件数才合理。第 13 章会给出更严格的数学解释。

### 三者的关系图

下面的交互图让你同时看到三个函数，并观察改变分布参数时它们如何联动。

```html
<div class="viz" data-viz>
  <div class="viz-head">
    <p class="viz-title">图 1.3　生存函数、风险函数与累积风险函数</p>
    <p class="viz-sub">选择分布并拖动参数。三个面板始终显示同一组参数下的 $S(t)$、$h(t)$、$H(t)$。</p>
  </div>
  <div class="viz-body">
    <div class="viz-controls">
      <div class="ctl">
        <label for="dist-select">分布</label>
        <select id="dist-select">
          <option value="exponential">指数</option>
          <option value="weibull" selected>Weibull</option>
          <option value="loglogistic">对数逻辑</option>
          <option value="gompertz">Gompertz</option>
          <option value="lognormal">对数正态</option>
        </select>
      </div>
      <div class="ctl">
        <label for="p1">参数 1 <output id="p1-out"></output></label>
        <input type="range" id="p1" min="-3" max="1.6" step="0.02" value="-0.7">
      </div>
      <div class="ctl">
        <label for="p2">参数 2 <output id="p2-out"></output></label>
        <input type="range" id="p2" min="0.3" max="3" step="0.05" value="1.5">
      </div>
    </div>
    <div id="func-viz"></div>
    <div class="viz-readout" id="func-readout"></div>
  </div>
</div>
<script>
(function () {
  function init() {
    var host = document.getElementById("func-viz");
    if (!host) return;
    var sel = document.getElementById("dist-select");
    var p1 = document.getElementById("p1"), p2 = document.getElementById("p2");
    var o1 = document.getElementById("p1-out"), o2 = document.getElementById("p2-out");
    var readout = document.getElementById("func-readout");

    function params() {
      var v1 = parseFloat(p1.value), v2 = parseFloat(p2.value);
      var d = sel.value;
      if (d === "exponential") return { d: "exponential", a: Math.exp(v1), b: 1, labels: ["λ = " + Math.exp(v1).toFixed(3), ""] };
      if (d === "weibull") return { d: "weibull", a: Math.exp(v1), b: v2, labels: ["λ = " + Math.exp(v1).toFixed(3), "γ = " + v2.toFixed(2)] };
      if (d === "loglogistic") return { d: "loglogistic", a: v1, b: v2, labels: ["θ = " + v1.toFixed(2), "κ = " + v2.toFixed(2)] };
      if (d === "gompertz") return { d: "gompertz", a: Math.exp(v1), b: v2 * 0.4, labels: ["a = " + Math.exp(v1).toFixed(3), "b = " + (v2 * 0.4).toFixed(2)] };
      return { d: "lognormal", a: v1, b: v2, labels: ["μ = " + v1.toFixed(2), "σ = " + v2.toFixed(2)] };
    }

    function draw() {
      var P = params();
      o1.textContent = P.labels[0];
      o2.textContent = P.labels[1];
      p2.disabled = (sel.value === "exponential");

      var TMAX = 12, N = 200;
      var D = window.Surv.dist[P.d];
      var S = [], H = [], hz = [];
      var smin = 1, hmax = 0, Hmax = 0;
      for (var i = 0; i <= N; i++) {
        var t = (i / N) * TMAX;
        var s = D.S(t, P.a, P.b);
        var h = D.h(t, P.a, P.b);
        var Hv = D.H(t, P.a, P.b);
        S.push([t, s]); H.push([t, Hv]); hz.push([t, Math.min(h, 8)]);
        smin = Math.min(smin, s); Hmax = Math.max(Hmax, Hv);
        if (isFinite(h)) hmax = Math.max(hmax, Math.min(h, 8));
      }

      host.innerHTML = "";
      var panels = [
        { data: S, title: "S(t)　生存函数", color: "var(--series-1)", y: [0, 1] },
        { data: hz, title: "h(t)　风险函数", color: "var(--series-2)", y: [0, Math.max(0.4, hmax * 1.08)] },
        { data: H, title: "H(t)　累积风险", color: "var(--series-3)", y: [0, Math.max(1, Hmax * 1.08)] },
      ];
      var wrap = document.createElement("div");
      wrap.style.display = "grid";
      wrap.style.gridTemplateColumns = "1fr";
      wrap.style.gap = "6px";
      host.appendChild(wrap);

      panels.forEach(function (pn, k) {
        var cell = document.createElement("div");
        cell.style.minWidth = "0";
        wrap.appendChild(cell);
        var c = new window.Surv.Chart(cell, {
          height: 168, margin: { top: 20, right: 14, bottom: 40, left: 46 },
          xDomain: [0, TMAX], yDomain: pn.y, xTicks: 6, yTicks: 3,
          xLabel: k === 2 ? "t" : "",
          xFormat: function (v) { return v.toFixed(0); },
          yFormat: function (v) { return v >= 10 ? v.toFixed(0) : v.toFixed(2); },
        });
        c.setScales([0, TMAX], pn.y).axes();
        var tx = document.createElementNS("http://www.w3.org/2000/svg", "text");
        tx.setAttribute("x", 4); tx.setAttribute("y", 13);
        tx.setAttribute("fill", pn.color); tx.setAttribute("font-size", "12");
        tx.setAttribute("font-weight", "650"); tx.textContent = pn.title;
        c.svg.appendChild(tx);
        c.line(pn.data, { color: pn.color, width: 2 });
      });

      var med = D.median(P.a, P.b);
      readout.innerHTML =
        '<span><span class="k">中位生存时间</span><b>' + (isFinite(med) ? med.toFixed(2) : "—") + '</b></span>' +
        '<span><span class="k">S(5)</span><b>' + D.S(5, P.a, P.b).toFixed(3) + '</b></span>' +
        '<span><span class="k">h(5)</span><b>' + D.h(5, P.a, P.b).toFixed(3) + '</b></span>' +
        '<span><span class="k">H(5)</span><b>' + D.H(5, P.a, P.b).toFixed(3) + '</b></span>';
    }

    [sel, p1, p2].forEach(function (e) { e.addEventListener("input", draw); });
    sel.addEventListener("change", draw);
    draw();
    host.closest("[data-viz]").__redraw = draw;
  }
  (window.__viz = window.__viz || []).push(init);
})();
</script>
```

**观察要点**：

- **指数分布**：$h(t)$ 是水平线，$S(t)$ 是纯指数衰减，$H(t)$ 是直线。这是最简单的基准。
- **Weibull 且 $\gamma > 1$**：$h(t)$ 递增，$S(t)$ 下降得越来越快，$H(t)$ 向上弯曲。这描述"老化"过程。
- **Weibull 且 $\gamma < 1$**：$h(t)$ 递减（从很高的初始风险迅速下降），$S(t)$ 初期急剧下降然后趋于平缓。这描述"术后早期风险"。
- **对数逻辑且 $\kappa > 1$**：$h(t)$ 先升后降（单峰），$S(t)$ 有较长的右尾。这是 Weibull 做不到的。
- **对数正态**：$h(t)$ 先升后降，但形状与对数逻辑不同；$S(t)$ 的右尾衰减比对数逻辑更快。

> **重要关系**：$S(t)$ 的**斜率**与 $h(t)$ 直接相关。由 (1.5)，$\mathrm{d}\log S(t)/\mathrm{d}t = -h(t)$。所以 $h(t)$ 大时 $S(t)$ 下降快。在图上可以验证：$h(t)$ 的峰值对应 $S(t)$ 下降最陡的区间。

### 1.4.4 三个函数知一知三

由 (1.1)、(1.2)、(1.4) 可以看出，$f(t)$、$S(t)$、$h(t)$ 三者中**任意一个都能确定另外两个**：

| 已知 | 求 $S$ | 求 $h$ | 求 $f$ |
|---|---|---|---|
| $f(t)$ | $S=1-\int_0^t f$ | $h=f/S$ | — |
| $S(t)$ | — | $h=-\mathrm{d}\log S/\mathrm{d}t$ | $f=-\mathrm{d}S/\mathrm{d}t$ |
| $h(t)$ | $S=\exp\{-\int h\}$ | — | $f=h\exp\{-\int h\}$ |

这张表是后面所有章节的"万能钥匙"：

- 第 2 章的非参数方法直接估计 $S(t)$（KM），再由 $S$ 推出 $H$ 和 $h$；
- 第 3 章的 Cox 模型对 $h(t)$ 建模，再由 $h$ 推出 $S$；
- 第 5 章的参数模型直接假设 $h(t)$ 或 $S(t)$ 的形式；
- 第 6 章的灵活参数模型对 $\log H(t)$ 或 $\log h(t)$ 建模。

> **教学补充**：初学者常问"到底该对哪个函数建模？"答案是：取决于你想让什么具有简单的结构。Cox 模型选择对 $h$ 建模，因为比例风险假设在 $h$ 上最容易表达（$h_1(t)/h_2(t)$ 为常数）。参数模型选择对 $S$ 或 $H$ 建模，因为某些分布在 $S$ 上有简洁形式（如 Weibull 的 $S=e^{-\lambda t^\gamma}$）。

---

## 1.5 计算机软件

原书列出的主流软件：

| 软件 | 生存分析模块 | 特点 |
|---|---|---|
| SAS | `PROC LIFETEST`、`PROC PHREG` | 功能最全，制药行业标准 |
| Stata | `st*` 系列命令 | 语法简洁，文档优秀 |
| S-PLUS | `survfit`、`coxph` | R 的前身 |
| **R** | `survival` 等包 | 免费、开源、更新最快 |

**关于结（ties）的重要提醒**：当数据集中有两个或更多相同的生存时间时，SAS 的 `phreg` 和 R 的 `coxph` 默认使用**不同的方法**处理结，导致输出有差异。这不是 bug，而是默认设置不同。第 3 章 3.3.2 节会详细讨论。

> **作者的观点**：Collett 指出 R 应用广泛且免费，所以第 17 章专门介绍 R 的使用。本书的例子都可以用上述任何一种软件完成。

---

## 练习

> 先独立作答，再展开答案。答案里会指出常见的错误思路。

<div class="exercise">
<div class="ex-num">练习 1.1　概念辨析</div>
<p>以下四种情形分别属于哪种删失？</p>
<ol>
<li>研究在 2024 年 12 月 31 日结束，某患者最后一次随访是 2024 年 11 月 1 日，仍存活。</li>
<li>术后 3 个月复查时发现肿瘤已复发，但不知道具体复发日期。</li>
<li>术后 3 个月复查无病，6 个月复查发现复发。</li>
<li>患者因车祸死亡，研究终点是"死于乳腺癌"。</li>
</ol>
<details><summary>展开答案</summary>
<div>
<p><strong>1. 右删失（行政性）。</strong>真实生存时间大于观察到的随访时间。删失机制（研究结束日期）在分析前已确定，通常满足独立删失。</p>
<p><strong>2. 左删失。</strong>真实复发时间小于 3 个月，但不知道具体时间。注意：这里的"左"指的是真实时间在观察时间的左边。</p>
<p><strong>3. 区间删失。</strong>真实时间在 (3, 6] 个月内。</p>
<p><strong>4. 右删失（对"死于乳腺癌"这个终点）。</strong>患者确实死了，但对目标事件而言，其"至乳腺癌死亡的时间"被车祸截断。这属于竞争事件导致的删失。<em>如果研究终点是"全因死亡"，则不是删失，而是事件。</em></p>
<p><strong>常见错误</strong>：把第 4 种情形说成"没有删失"或"事件"。关键在于<strong>终点是什么</strong>——同一个死亡，对不同终点有不同的含义。</p>
</div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 1.2　独立删失</div>
<p>一项研究比较两种降压药对"首次心血管事件"的影响。研究结束时，部分患者失访。以下哪种失访最可能违反独立删失假设？说明理由。</p>
<ol>
<li>患者搬到另一个城市，当地没有研究中心。</li>
<li>患者因为血压控制不佳、频繁就诊而主动退出。</li>
<li>患者在研究期间更换了保险，无法继续在原中心随访。</li>
</ol>
<details><summary>展开答案</summary>
<div>
<p><strong>2 最可能违反。</strong>"血压控制不佳"与心血管事件风险直接相关——这类患者既更容易发生事件，又更容易退出。删失时间与真实生存时间通过"疾病严重程度"这个共同原因相关联。</p>
<p>1 和 3 的失访原因（迁居、换保险）与患者的健康状态没有必然联系，通常可以认为独立。但如果迁居与健康状况相关（例如因病失业而搬迁），则需要进一步检查。</p>
<p><strong>关键判断</strong>：问自己"删失的原因是否与预后相关？"如果答案是"是"，独立删失就值得怀疑。注意独立删失是<strong>条件于协变量</strong>的——如果模型里纳入了血压控制情况，情形 2 也可能变得可接受。</p>
</div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 1.3　函数换算</div>
<p>设某生存时间服从指数分布，风险函数 $h(t)=\lambda=0.05$（单位：月$^{-1}$）。</p>
<ol>
<li>写出 $S(t)$ 和 $H(t)$；</li>
<li>求中位生存时间；</li>
<li>求 $S(12)$ 和 $S(24)$；</li>
<li>如果时间单位改成"年"，$h(t)$ 的数值是多少？$S(1\text{ 年})$ 是多少？</li>
</ol>
<details><summary>展开答案</summary>
<div>
<p><strong>1.</strong> $S(t)=e^{-0.05t}$，$H(t)=0.05t$。</p>
<p><strong>2.</strong> 令 $e^{-0.05t}=0.5$，得 $t=\ln 2/0.05=13.86$ 月。</p>
<p><strong>3.</strong> $S(12)=e^{-0.6}=0.549$；$S(24)=e^{-1.2}=0.301$。</p>
<p><strong>4.</strong> 以年为单位时 $\lambda=0.6$ 年$^{-1}$。$S(1)=e^{-0.6}=0.549$，与 $S(12)$ 相同——<strong>概率不依赖时间单位，但风险函数的数值依赖</strong>。这是初学者最容易混淆的地方。</p>
<p><strong>要点</strong>：$h(t)$ 的单位是"1/时间"。报出风险函数时必须说明时间单位。</p>
</div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 1.4　由 $h$ 求 $S$</div>
<p>设风险函数为 $h(t)=\lambda\gamma t^{\gamma-1}$（Weibull）。</p>
<ol>
<li>求 $H(t)$ 和 $S(t)$；</li>
<li>求中位生存时间 $t(50)$；</li>
<li>当 $\gamma=1$ 时，退化成什么分布？</li>
<li>当 $\gamma=0.5$ 时，$h(t)$ 随时间如何变化？这描述什么样的临床过程？</li>
</ol>
<details><summary>展开答案</summary>
<div>
<p><strong>1.</strong> $H(t)=\int_0^t \lambda\gamma u^{\gamma-1}\mathrm{d}u=\lambda t^\gamma$，所以 $S(t)=e^{-\lambda t^\gamma}$。</p>
<p><strong>2.</strong> 令 $e^{-\lambda t^\gamma}=0.5$，得 $t(50)=\{\ln 2/\lambda\}^{1/\gamma}$。</p>
<p><strong>3.</strong> $\gamma=1$ 时 $h(t)=\lambda$，退化为指数分布。</p>
<p><strong>4.</strong> $\gamma=0.5$ 时 $h(t)=\lambda\cdot 0.5\cdot t^{-0.5}$，随时间<strong>递减</strong>。这描述"术后早期风险高、随后逐渐降低"的过程——例如器官移植后的早期排异风险，或手术后的并发症风险。注意 $t=0$ 时 $h$ 发散，这在数学上是奇点，实践中意味着早期风险极高。</p>
</div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 1.5　研究设计</div>
<p>一项研究想比较"两种手术方式对患者 5 年生存的影响"。研究者收集了 2015–2020 年的病历，随访到 2023 年底。请指出：</p>
<ol>
<li>时间原点应该是什么？有哪些候选？各有什么问题？</li>
<li>可能有哪些类型的删失？</li>
<li>如果 2020 年入组的患者随访时间明显短于 2015 年入组的，这会导致什么偏倚？</li>
</ol>
<details><summary>展开答案</summary>
<div>
<p><strong>1.</strong> 候选原点：手术日期（最自然）、确诊日期、住院日期。用确诊日期会把"等待手术的时间"算进生存时间，可能引入领先时间偏倚（lead-time bias）；用住院日期可能因住院安排差异引入偏倚。通常用<strong>手术日期</strong>，因为它是干预真正开始的时刻。</p>
<p><strong>2.</strong> 右删失（2023 年底仍存活、失访）、可能的竞争事件（死于其他原因）、如果复发时间靠定期复查确认则可能有区间删失。</p>
<p><strong>3.</strong> 如果直接比较两组的"观察到的生存时间"或"5 年生存率"，晚入组者随访不足，会低估其 5 年生存率。生存分析通过<strong>风险集</strong>和<strong>删失</strong>机制自动处理不同随访长度——但前提是独立删失成立，且随访足够长以观察到足够事件。如果 2020 年入组者的 5 年随访尚未完成，5 年生存率的估计会不稳定（末端风险集很小）。</p>
</div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 1.6　风险函数的解释</div>
<p>某研究报告"$h(t)=0.02$/月"。以下哪些解释是正确的？</p>
<ol>
<li>每月有 2% 的患者死亡。</li>
<li>在时刻 $t$ 仍存活的患者，在下一个月内死亡的概率约为 2%。</li>
<li>患者的平均生存时间是 50 个月。</li>
<li>如果 $h$ 恒定，则 $S(50)\approx 0.37$。</li>
</ol>
<details><summary>展开答案</summary>
<div>
<p><strong>2 和 4 正确。</strong></p>
<p>1 错误：$h$ 是<strong>条件</strong>速率，分母是"仍存活的人"，不是"全部人"。随着死亡累积，每月死亡的绝对人数会下降。</p>
<p>2 正确（近似）：$h(t)\cdot 1\text{ 月}=0.02$ 是"活到 $t$ 的人在接下来一个月内死亡"的近似概率。严格地说概率是 $1-e^{-0.02}=0.0198$。</p>
<p>3 错误：只有在<strong>指数分布</strong>（$h$ 恒定）时，平均生存时间才是 $1/\lambda=50$ 个月。如果 $h$ 随时间变化，均值不是 $1/h(t)$。而且生存时间右偏，均值本身也不是好的概括量。</p>
<p>4 正确：若 $h$ 恒定为 0.02，则 $H(50)=1$，$S(50)=e^{-1}=0.368$。这正好是原书提到的 $H(t)\geqslant 1 \Leftrightarrow S(t)\leqslant 0.37$ 的例子。</p>
</div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 1.7　IUD 数据</div>
<p>回到 IUD 数据（18 名女性，9 个事件）。</p>
<ol>
<li>如果不考虑删失，直接用 18 个时间的中位数作为"中位停用时间"，会得到什么？</li>
<li>这个估计有什么问题？</li>
<li>你能从数据中直接看出真实的生存函数在 $t=107$ 之后的行为吗？</li>
</ol>
<details><summary>展开答案</summary>
<div>
<p><strong>1.</strong> 排序后第 9、10 个值为 54 和 56，中位数约 55 周。</p>
<p><strong>2.</strong> 这把删失时间当成了事件时间。18 个观测中有 9 个是删失的，其中 3 个是 107 周——这些女性在 107 周时<strong>仍在使用</strong> IUD，把 107 当作"停用时间"会严重低估停用时间。正确的中位数（KM 估计）是 93 周。</p>
<p><strong>3.</strong> 不能。最大的观测 107 是删失的，所以 $t>107$ 时 KM 估计无定义。数据只能告诉我们"在 107 周时仍有约 25% 的人在使用"，不能告诉我们她们之后何时停用。这是右删失的固有限制。</p>
<p><strong>教学要点</strong>：这就是为什么删失必须被正确建模，而不是简单丢弃或当作事件。</p>
</div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 1.8　综合</div>
<p>一位同事说："我的数据没有删失，所以我不需要生存分析方法，直接做线性回归就行。"请指出这个说法的问题。</p>
<details><summary>展开答案</summary>
<div>
<p>至少有三个问题：</p>
<p><strong>1. 分布假设。</strong>即使没有删失，生存时间通常右偏，不满足线性回归的正态性假设。虽然可以对 $t$ 取对数，但更自然的做法是用生存分析模型（如 AFT 模型，见第 5 章）。</p>
<p><strong>2. 时间不是等间隔的。</strong>如果所有个体的随访起点不同、随访长度不同，线性回归无法正确处理"在 $t$ 时刻谁还在风险集中"的问题。生存分析的风险集机制自动处理这一点。</p>
<p><strong>3. 删失可能被隐藏。</strong>同事说"没有删失"，但需要确认：研究结束时仍存活的人怎么处理？失访的人怎么处理？如果这些人都被排除，样本就有选择偏倚；如果都被算作事件，生存时间就被系统性低估。</p>
<p><strong>4. 截断 vs 删失。</strong>还要区分"删失"和"截断"（truncation）：如果研究只纳入生存超过某时间的人，那是左截断，不是删失，处理方法不同。</p>
<p>总之，"没有删失"不意味着"不需要生存分析"，只意味着<strong>某些</strong>生存分析方法（如 KM）可以简化。</p>
</div>
</details>
</div>

---

## 术语表

| 中文 | English | 说明 |
|---|---|---|
| 生存分析 | survival analysis | 分析至事件发生时间的数据 |
| 事件发生时间数据 | time-to-event data | 终点非死亡时的同义说法 |
| 时间原点 | time origin | 随访开始时刻 |
| 生存时间 | survival time | 从原点到事件的时间 |
| 删失 | censoring | 真实事件时间未被完全观察到 |
| 右删失 | right censoring | 只知道 $T>C$ |
| 左删失 | left censoring | 只知道 $T<C$ |
| 区间删失 | interval censoring | 只知道 $L<T\le R$ |
| 行政性删失 | administrative censoring | 研究结束时产生的删失 |
| 独立删失 | independent censoring | $T$ 与 $C$ 独立 |
| 非信息性删失 | non-informative censoring | 同独立删失 |
| 依赖删失 | dependent censoring | 违反独立删失 |
| 研究时间 | study time | 日历时间 |
| 患者时间 | patient time | 自入组起的时间 |
| 生存函数 | survivor function | $S(t)=\mathrm{P}(T\ge t)$ |
| 风险函数 | hazard function | 瞬时事件发生率 |
| 累积风险函数 | cumulative hazard function | $H(t)=\int_0^t h(u)\mathrm{d}u$ |
| 累积发病率函数 | cumulative incidence function | $F(t)=1-S(t)$ |
| 风险集 | risk set | 时刻 $t$ 仍处于风险中的个体集合 |
| 竞争事件 | competing event | 阻止目标事件发生的事件 |
| 失访 | loss to follow-up | 无法继续观察 |

---

## 复习清单

合上教程，试着回答以下问题。能全部答出，说明这一讲掌握了。

- [ ] 生存分析的三个要素是什么？为什么它们必须在设计阶段确定？
- [ ] 右删失、左删失、区间删失分别给出真实时间的什么信息？
- [ ] 独立删失的严格表述是什么？为什么它是所有标准方法的前提？
- [ ] 研究时间和患者时间有什么区别？各自用在什么地方？
- [ ] 写出 $S(t)$、$h(t)$、$H(t)$ 之间的全部换算关系。
- [ ] 为什么风险函数不是概率？它的数值为什么依赖时间单位？
- [ ] 给定 $h(t)$ 的形状，你能画出 $S(t)$ 和 $H(t)$ 吗？
- [ ] $H(t)$ 什么时候大于 1？这时"期望事件数"的解释为什么需要小心？
- [ ] 四个例子数据集各自的时间原点、终点和样本量是什么？
- [ ] 一个研究"没有删失"，是否意味着不需要生存分析？为什么？

---

> **下一讲**：[第 2 章　非参数方法](02-nonparametric.html) —— 从数据直接估计 $S(t)$，不假设任何分布。
