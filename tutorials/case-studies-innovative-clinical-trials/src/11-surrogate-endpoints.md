# 第 11 章　临床开发中替代终点的使用

> 替代终点（surrogate endpoint）的诱惑很直接：如果 ORR、MRD、PFS 这些较早的终点能可靠地预测 OS 或 EFS，药企就能更早决策、更早申报，患者也能更早获得新药。但「相关」不等于「可以替代」；「期中看到替代终点有效」也不等于「最终主要终点一定有效」。这一章把替代终点放进两类自适应框架：**2-in-1 设计**用替代终点决定是否从 Ⅱ 期扩展到 Ⅲ 期，**修正条件检验效能（MCP）**把替代终点的预测信息并入期中 CP。三个案例分别覆盖多发性骨髓瘤的 2-in-1、亚组富集和 NSCLC 剂量优化。
>
> 作者：Liwen Wu、Qing Li、Jianchang Lin（印刷 191–204；11.1 191–193、11.2 192–195、11.3 195–197、11.4 197–201、参考文献 202–204）。
>
> **读法提醒**：本章的核心不是记三个案例的数字，而是判断「替代终点在哪个决策点、以什么假设、承担什么 Ⅰ 类错误风险」。所有历史模型、阈值、事件数重估都需要预先锁定；书中的案例数字是已设计/已执行示例，不能当成可直接套用的参数。

## 学习目标

学完这一讲，你应该能：

1. 写出替代终点的 Prentice 定义，并解释「治疗效应预测」为什么强于「两个终点相关」；
2. 说出替代终点验证的证据来源（因果通路、机制、试验/患者层面荟萃分析、辅助变量）；
3. 解释加速批准与确证性试验的关系，以及「单一试验模型」的逻辑；
4. 画出 2-in-1 设计的 X/Y/Z 二分决策框架，写出扩展/停留的规则；
5. 说出 2-in-1 设计在什么相关结构下控制 Ⅰ 类错误、为什么可能不需要多重性调整；
6. 写出 MCP 的三个成分：观察到的首要终点统计量、替代终点预测的效应、信息分数权重；
7. 解释式 (11.1)–(11.3) 中 `t`、`f(θ)`、`n2`、`ntilde2`、`F_c(t)` 的含义；
8. 区分「替代终点用于最终决策」与「替代终点用于期中调整」的 Ⅰ 类错误后果；
9. 说出延迟治疗效应下传统 CP 的风险，以及 MCP 为什么需要中等/高度相关的替代终点；
10. 说出亚组富集设计的逻辑与「早期/小亚组」导致条件估计偏倚的原因；
11. 说出平台试验的共对照结构与期中决策的未成熟数据挑战；
12. 复述 11.4.1 的 120 例、60 OS 事件、21 个月、ORR 差 0.227、X=3.157、阈值 2.206、CP 81.3%、227 事件、52 个月、HR 0.749、p=0.015；
13. 复述 11.4.2 的 300 例、160–224 事件、40 PFS 事件、CR 差 0.19/0.38、预测 Z 0.09/−1.73、CP 0.66、168 事件、HR 0.68、p=0.006；
14. 复述 11.4.3 的 600 例、190–240 事件、40 PFS 事件、B vs C 的选择反转、240 事件、HR 0.62、p=0.001；
15. 说出表 11.1 的 58 与正文/图 11.4 的 118 的不一致，以及表 11.3 的「不利区」措辞问题；
16. 能对一项使用替代终点的自适应设计提出至少五项复核问题（验证、模型、阈值、Ⅰ 类错误、外推）。

## 先修检查

| 概念 | 一句话回顾 | 本讲用在哪里 |
|---|---|---|
| 替代终点 | 用较早/较易测的终点代理主要临床终点 | 全章 |
| Prentice 准则 | 对替代终点的检验也是针对真终点的有效检验 | 11.1 |
| 加速批准 | 基于替代终点提前批准，附确证性试验义务 | 11.1 |
| 2-in-1 设计 | Ⅱ 期期中决定是否无缝扩展为 Ⅲ 期 | 11.2.1 |
| 条件检验效能（CP） | 给定期中数据，最终拒绝原假设的概率 | 11.2.2 |
| 信息分数 | 期中信息量/最终信息量，常用事件数或样本量比例 | 11.2.2 |
| Ⅰ 类错误 | 原假设为真时错误拒绝的概率 | 11.2.3 |
| 多重性调整 | 控制多个检验/决策的总体 Ⅰ 类错误 | 11.2.3 |
| 延迟治疗效应 | KM 曲线早期重合、后期分离，风险比不恒定 | 11.3.1 |
| 亚组富集 | 先全人群入组，期中后只入组特定亚组 | 11.3.2 |
| 平台试验 | 一个主方案下同时比较多个剂量/药物与共对照 | 11.3.3 |
| 无缝 Ⅱ/Ⅲ 期 | Ⅱ 期与 Ⅲ 期在同一试验中衔接 | 11.4 |
| 样本量重估（SSR） | 期中根据数据调整最终样本量/事件数 | 11.4 |
| 事件数 | 生存分析所需的事件数量，不是入组人数 | 11.4 |
| log-rank 统计量 | 比较生存分布的非参数检验统计量 | 11.4 |
| HR | 风险比；生存分析常见效应量 | 11.4 |
| 历史模型 | 由既往试验/文献/RWD 估计的替代—主要终点关系 | 11.2.2 |
| COU | 使用背景；替代终点验证的适用范围 | 11.1 |
| MRD | 微小残留病灶；ALL/MM 的早期疗效指标 | 11.1 |
| ORR | 客观缓解率；肿瘤试验常见早期终点 | 11.4 |
| PFS / OS / EFS | 无进展生存/总生存/无事件生存 | 11.1、11.4 |
| 确证性试验 | 验证临床获益的试验，常为加速批准后的义务 | 11.1 |
| 外部有效性 | 结果能否外推到目标人群/场景 | 全章 |

## 11.1　临床试验中的替代终点

### 11.1.1　定义：不是「相关」，而是「预测治疗效应」

临床试验的最终目标，是证明研究药物相对于标准治疗或安慰剂在**临床有效性与安全性**上的证据。传统上使用与疾病状态和进展直接相关的终点，如 OS 或 PFS；但这些终点可能需要很长的随访和很大的样本量，测量困难或成本高。过去数十年，短期替代终点作为主要临床终点的「代理」越来越受关注（印刷 191）。

书中的例子：

- 新诊断的费城染色体阳性 ALL：**MRD 阴性的 CR** 可作为 EFS 的替代终点，避免分析生存数据时因治疗转换（treatment switching）造成混杂（Berry et al. 2017）。
- 新诊断的多发性骨髓瘤：诱导治疗后的 **CR 率与 MRD** 被视为 PFS 与 OS 的重要预测因子（Harousseau et al. 2010; Munshi et al. 2017）。

这些终点是治疗效应的「间接」测量，能在较短时间内采集；但「间接」也意味着验证负担。

**Prentice 定义**（1989，印刷 191–192）：替代终点是一个反应变量，针对它所作的「与所比较治疗组无关联」的原假设检验，同时也构成对基于真终点的相应原假设的**有效检验**。换句话说，替代终点必须把主要终点上的治疗效应**完全捕获**；这是非常严苛的准则。

书里强调：替代终点的论证应要求「治疗效应能够预测主要终点上的效应」，这种关系应**强于两个终点仅仅相关**（Fleming and DeMets 1996）。实践中，对疾病自然史的因果通路、对研究药物靶向与脱靶作用机制的全面理解，可能足以论证替代终点的选择（Fleming and Powers 2012）；也可以用已完成的**试验层面**与**患者层面**数据做系统综述/荟萃分析，探索替代终点与主要终点的关系。

> **关键区分**：两个终点相关，说明它们在同一个数据集里同向变化；替代终点要求的是「在治疗作用下，替代终点上的效应能预测主要终点上的效应」。前者是描述性相关，后者是因果/预测性关系，且要在明确的 COU 下成立。

### 11.1.2　验证路径：从生物学到数据

书里提到的几条路径可以整理成一张表：

| 路径 | 证据 | 能回答什么 | 局限 |
|---|---|---|---|
| 因果通路/机制 | 疾病自然史、靶向/脱靶机制 | 为什么这个替代终点应能预测临床获益 | 机制理解可能不完整；不能单独证明替代性 |
| 试验层面荟萃分析 | 多项随机试验的治疗效应对应关系 | 替代终点效应能否跨试验预测主要终点效应 | 试验异质性、人群/对照/终点定义差异 |
| 患者层面荟萃分析 | 个体水平替代—主要终点关系 | 个体/亚组层面的预测 | 需要个体数据；混杂与测量误差 |
| 辅助变量方法 | 替代终点作为辅助变量，与主要终点一起进入增广似然 | 不替换主要终点，只需较弱的相关假设 | 仍需主要终点数据；模型依赖 |
| 监管/临床共识 | 既往接受、指南、资格认定 | 监管与临床可接受性 | 可能滞后于新药/新终点 |

书里提到 Freedman、Graubard 和 Schatzkin (1992)、Buyse 和 Molenberghs (1998)、Buyse et al. (2000) 等对替代终点验证与治疗效应建模的研究。Fleming et al. (1994) 则把替代终点视为「辅助变量」，将其信息与主要终点一起纳入增广的似然估计量；这条路径**不完全取代**主要终点，因此对终点间相关结构只需较弱假定。

> **不要混淆「验证」与「监管接受」**：一个终点在文献中被证明与主要终点强相关，不等于监管机构会在你的适应证、你的 COU 下接受它作为主要终点。验证证据、COU、确证性试验义务要分开看。

### 11.1.3　加速批准与「单一试验模型」

对严重且危及生命的疾病，FDA 设立了**加速批准（AA）**通道：基于替代终点提前批准，让患者更早获得有前景的治疗（Fashoyin-Aje et al. 2022）。但申办方仍须开展**确证性试验**，在长期临床终点上核实潜在临床获益，才能取得常规批准；若确证性试验失败，AA 适应证可能被撤回——书中的例子是用于多发性骨髓瘤的 Melflufen（Olivier and Prasad 2022）。

AA 与完全批准之间的不确定性来源很多：终点选择、研究设计、有意/无意的交叉效应、研究人群、疾病自然史。为降低不确定性，书里提到「**Single Trial Model**」（FOCR 2022）：把基于替代终点的初始阶段与更广泛的阶段衔接起来，前者可在期中评估时支持 AA，后者继续到完全批准。这个思路与本章的两个框架直接相关——**同一个随机研究里，早期用替代终点，后期用长期终点**。

本章的两类总体框架（印刷 193）：

1. 在自适应 **2-in-1 设计**中利用替代终点作期中决策；
2. 把替代终点纳入**期中条件检验效能**的估计，用于各种自适应设计场景。

两者都是把不同终点纳入开发策略的较新途径，反映改善患者可及性、降低开发风险的需求。

## 11.2　在自适应设计中利用替代终点

### 11.2.1　2-in-1 设计及其扩展

**2-in-1 设计**（Chen et al. 2018）在肿瘤药物开发中日渐流行：它允许在不同决策点使用不同终点，实现从 Ⅱ 期到 Ⅲ 期的无缝过渡。它也是利用替代终点促成自适应决策的范例，呼应 FDA 的 **Project FrontRunner** 倡议：鼓励用更早的替代终点支持加速批准，并用同一随机研究中的长期终点转换为标准批准（FOCR 2022）。它尤其适用于自然史较长、需要较长观察期才能让生存结局成熟、且已有充分确立替代终点的疾病。

设计从一项小规模 Ⅱ 期研究开始。基于期中观察数据，申办方可以：

- **无缝推进**到全规模确证性 Ⅲ 期，设有预定最大受试者人数；
- 或**停留在 Ⅱ 期**开发，类似 Ⅱ/Ⅲ 期之间的 Go/No-Go 决策。

期中是否扩展，可以基于最终分析将使用的同一主要终点，也可以基于更早的、能提示临床获益的替代终点。

**符号**（印刷 192–193）：

- $X$：期中分析的检验统计量（通常是较早的替代终点）；
- $Y$：Ⅱ 期研究结束时的最终分析统计量；
- $Z$：Ⅲ 期研究结束时的最终分析统计量。

二分决策框架：

- 若 $X\gt c$：扩展为大规模 Ⅲ 期确证性研究；
- 若 $X\le c$：仍为样本量较小的 Ⅱ 期研究。

期中决策阈值 $c$ 是研究开展前必须指定的关键设计参数。Chen et al. (2018) 证明：在通常成立的**相关性假定** $\rho_{XY}\gt\rho_{XZ}$ 下，此类设计的整体 Ⅰ 类错误在标称水平上得到**保守控制**，因此**无需多重性调整**。

> **直觉**：当 $X$ 高时，我们走 Ⅲ 期路径、最终用 $Z$；当 $X$ 低时，我们走 Ⅱ 期路径、最终用 $Y$。若 $X$ 与 $Y$ 的相关性强于 $X$ 与 $Z$，那么「$X$ 高」时选一个与 $X$ 相关性较弱的终点 $Z$，「$X$ 低」时选一个与 $X$ 相关性较强的终点 $Y$，整体拒绝概率反而被压低。这个结论依赖相关结构，不是无条件成立。

书里列出的扩展：

- Chen, Li, and Deng (2020)：多次期中决策（**K-in-1**）与多终点；
- Jin and Zhang (2021)：把治疗/剂量选择纳入 2-in-1 框架；
- Li et al. (2022)：**flexible 2-in-1**，最终样本量也可在期中调整，以缓解设计阶段治疗效应不确定性，并保证研究结束时有足够效能。

```html
<div class="viz" data-viz id="viz-11-twostage">
  <div class="viz-head">
    <p class="viz-title">图 11.1（本讲）　2-in-1 设计的二分决策路径</p>
    <p class="viz-sub">对应原书 11.2.1 的 X/Y/Z 框架（印刷 192–193）与案例图 11.4（印刷 199）。拖动期中统计量 X 与阈值 c，看走 Ⅱ 期还是 Ⅲ 期；下方读数同时给出 Ⅰ 类错误条件。数值为教学示例，不是原书模拟。</p>
  </div>
  <div class="viz-body">
    <div class="viz-controls">
      <div class="ctl">
        <label for="v11-x">期中统计量 X：<span id="v11-x-val">3.157</span></label>
        <input id="v11-x" type="range" min="0" max="5" step="0.001" value="3.157">
      </div>
      <div class="ctl">
        <label for="v11-c">决策阈值 c：<span id="v11-c-val">2.206</span></label>
        <input id="v11-c" type="range" min="0" max="4" step="0.001" value="2.206">
      </div>
    </div>
    <svg id="v11-tree-svg" viewBox="0 0 800 410" style="width:100%;height:auto;display:block"></svg>
    <div class="viz-readout prose" id="v11-tree-readout"></div>
  </div>
</div>
<script>
(function () {
  var NS = "http://www.w3.org/2000/svg";
  function el(tag, attrs, parent) {
    var e = document.createElementNS(NS, tag);
    attrs = attrs || {};
    for (var k in attrs) {
      if (k === "text") e.textContent = attrs[k];
      else e.setAttribute(k, attrs[k]);
    }
    if (parent) parent.appendChild(e);
    return e;
  }
  function init() {
    var host = document.getElementById("viz-11-twostage");
    if (!host) return;
    var svg = document.getElementById("v11-tree-svg");
    var xIn = document.getElementById("v11-x");
    var cIn = document.getElementById("v11-c");
    var xVal = document.getElementById("v11-x-val");
    var cVal = document.getElementById("v11-c-val");
    var read = document.getElementById("v11-tree-readout");
    function box(g, x, y, w, h, title, lines, active) {
      el("rect", {
        x: x, y: y, width: w, height: h, rx: 10,
        fill: active ? "var(--series-1)" : "var(--surface-2)",
        stroke: active ? "var(--series-1)" : "var(--line)",
        "stroke-width": active ? 2 : 1
      }, g);
      el("text", {
        x: x + w / 2, y: y + 24, "text-anchor": "middle",
        "font-size": 13, "font-weight": 650,
        fill: active ? "#fff" : "var(--ink-1)", text: title
      }, g);
      lines.forEach(function (line, i) {
        el("text", {
          x: x + w / 2, y: y + 48 + i * 18, "text-anchor": "middle",
          "font-size": 11.5, fill: active ? "#fff" : "var(--ink-2)", text: line
        }, g);
      });
    }
    function arrow(g, x1, y1, x2, y2, label, active) {
      el("line", {
        x1: x1, y1: y1, x2: x2, y2: y2,
        stroke: active ? "var(--series-1)" : "var(--line-strong)",
        "stroke-width": active ? 2.2 : 1.2
      }, g);
      el("path", {
        d: "M " + (x2 - 8) + " " + (y2 - 5) + " L " + x2 + " " + y2 +
           " L " + (x2 - 8) + " " + (y2 + 5),
        fill: "none", stroke: active ? "var(--series-1)" : "var(--line-strong)",
        "stroke-width": active ? 2.2 : 1.2
      }, g);
      el("text", {
        x: (x1 + x2) / 2, y: (y1 + y2) / 2 - 8, "text-anchor": "middle",
        "font-size": 11, fill: active ? "var(--series-1)" : "var(--ink-3)", text: label
      }, g);
    }
    function draw() {
      var x = +xIn.value, c = +cIn.value;
      xVal.textContent = x.toFixed(3);
      cVal.textContent = c.toFixed(3);
      var expand = x > c;
      svg.innerHTML = "";
      var g = el("g", {}, svg);
      box(g, 18, 155, 128, 72, "入组", ["120 例，1:1", "Ⅱ 期起始"], false);
      box(g, 214, 135, 150, 100, "期中分析", ["X = 替代终点统计量", "X = " + x.toFixed(3)], false);
      arrow(g, 146, 191, 214, 191, "期中", false);
      box(g, 454, 38, 190, 92, "扩展至 Ⅲ 期", ["最终分析：OS", "事件数 120–270", "案例最终 227"], expand);
      box(g, 454, 250, 190, 86, "停留 Ⅱ 期", ["最终分析：PFS", "事件数 58 / 118*", "见问题记录 #35"], !expand);
      arrow(g, 364, 170, 454, 92, "X > c", expand);
      arrow(g, 364, 205, 454, 292, "X ≤ c", !expand);
      el("text", {
        x: 454 + 95, y: 24, "text-anchor": "middle", "font-size": 15,
        "font-weight": 700, fill: expand ? "var(--series-1)" : "var(--series-3)",
        text: expand ? "当前：走 Ⅲ 期" : "当前：走 Ⅱ 期"
      }, g);
      el("text", {
        x: 18, y: 370, "font-size": 11, fill: "var(--ink-3)",
        text: "下方判定：ρXY > ρXZ ⇒ 总体 Ⅰ 类错误保守；无需多重性调整（在假定下）"
      }, g);
      el("text", {
        x: 18, y: 390, "font-size": 11, fill: "var(--ink-3)",
        text: "若把替代终点用于期中调整而非最终替代，仍可能膨胀；见 11.2.3"
      }, g);
      read.innerHTML = "<b>当前 X=" + x.toFixed(3) + "，c=" + c.toFixed(3) + "。</b> " +
        (expand ? "<b>X &gt; c：扩展至 Ⅲ 期</b>，最终分析用 OS，事件数可在 120–270 之间重估；案例中 X=3.157、c=2.206，最终用 227 个 OS 事件。" :
                  "<b>X ≤ c：停留 Ⅱ 期</b>，最终分析用 PFS。表 11.1 写 58 个事件，正文与图 11.4 写 118 个；本讲两个数都保留并标为问题 #35。") +
        " <br><b>Ⅰ 类错误：</b> Chen et al. (2018) 的结论依赖 ρ<sub>XY</sub> &gt; ρ<sub>XZ</sub>。用 mvtnorm 精确计算（c=2.206、单侧 α=0.05、ρ<sub>XY</sub>=0.8、ρ<sub>XZ</sub>=0.5）得到总体 type I ≈ 0.0447；把两个相关反过来（0.5 vs 0.8）则约 0.0553。条件不是装饰，反了会膨胀。";
      if (window.Cases && window.Cases.typeset) window.Cases.typeset(host);
    }
    [xIn, cIn].forEach(function (s) { s.addEventListener("input", draw); });
    draw();
  }
  (window.__viz = window.__viz || []).push(init);
})();
</script>
```

> **图 11.1 读法**：把 X 拖到 1.5、c 保持 2.206，路径切到 Ⅱ 期；把 X 拖到 3.157，路径切到 Ⅲ 期。注意 Ⅰ 类错误结论不是「任何 2-in-1 都自动安全」：它依赖 $\rho_{XY}\gt\rho_{XZ}$，且阈值 c 的校准会影响实际错误率。案例中 X=3.157 与阈值 2.206 是书里的数字；我们的 type I 数值是精确计算的教学示例，不是原书模拟。

### 11.2.2　修正条件检验效能（MCP）途径

更一般的自适应设计会利用期中决策工具调整试验：因有效性/无效性提前停止、选择亚组/治疗组、调整最终样本量。**条件检验效能（CP）**在这些场景中常用（Mehta and Pocock 2011）。但在期中分析安排得较早的设计中，基于主要终点**未成熟数据**的 CP 可能有偏（Lin, Bunn, and Liu 2019）。为了充分利用期中数据，Li et al. (2021) 提出**修正条件检验效能（MCP）**：把替代终点与主要终点的信息一起纳入期中 CP 的估计。

**符号与模型**（印刷 193–194）：

- $\theta^{s,X}$：患者组 $s$ 中替代终点 $X$ 的治疗效应；
- $\hat Z_1^{(s)}$：期中观察到的主要终点检验统计量；
- $f:\hat{\boldsymbol\theta}^{s,X}\to\hat{\boldsymbol Z}^{(s)}$：由先验知识给出的替代—主要终点关系，可写成线性形式

\[
f\left(\hat{\boldsymbol\theta}^{s,X}\right)=a+b\,\hat{\boldsymbol\theta}^{s,X},
\tag{11.1}
\]

其中 $a,b$ 由先验信息估计。先验信息可来自现有临床试验、已发表数据、真实世界数据（RWD）或荟萃分析。书中的例子：晚期 NSCLC 中，研究者基于 15 项研究建立试验水平 **ORR 比值比**与 **PFS 风险比**的线性回归，发现强关联（Blumenthal et al. 2015）。

> **图 11.2（本讲）** 把这条线性关系做成可调的斜率/截距/替代效应。原书图 11.1（印刷 194）是一张示意图：横轴为替代终点风险差，纵轴为主要终点 HR，点云围绕一条向下倾斜的直线。我们的点云是教学生成，不是原书数据；读法是「替代终点获益越大，预测的主要终点 HR 越低」，以及「相关性/斜率必须来自可验证的历史数据」。

```html
<div class="viz" data-viz id="viz-11-relationship">
  <div class="viz-head">
    <p class="viz-title">图 11.2（本讲）　替代终点与主要终点的线性关系</p>
    <p class="viz-sub">对应原书图 11.1（印刷 194）的示意散点。拖动历史斜率 b、截距 a 与替代终点效应 x，看预测的主要终点 HR f(x)=a+bx。点云为教学生成；原书图没有给出数据来源或拟合参数。</p>
  </div>
  <div class="viz-body">
    <div class="viz-controls">
      <div class="ctl">
        <label for="v11-a">历史截距 a：<span id="v11-a-val">0.82</span></label>
        <input id="v11-a" type="range" min="0.65" max="0.95" step="0.005" value="0.82">
      </div>
      <div class="ctl">
        <label for="v11-b">历史斜率 b：<span id="v11-b-val">−1.20</span></label>
        <input id="v11-b" type="range" min="-2.5" max="-0.2" step="0.01" value="-1.2">
      </div>
      <div class="ctl">
        <label for="v11-sx">替代终点效应 x：<span id="v11-sx-val">0.12</span></label>
        <input id="v11-sx" type="range" min="0.02" max="0.23" step="0.001" value="0.12">
      </div>
    </div>
    <svg id="v11-rel-svg" viewBox="0 0 800 390" style="width:100%;height:auto;display:block"></svg>
    <div class="viz-readout prose" id="v11-rel-readout"></div>
  </div>
</div>
<script>
(function () {
  var NS = "http://www.w3.org/2000/svg";
  function el(tag, attrs, parent) {
    var e = document.createElementNS(NS, tag);
    attrs = attrs || {};
    for (var k in attrs) {
      if (k === "text") e.textContent = attrs[k];
      else e.setAttribute(k, attrs[k]);
    }
    if (parent) parent.appendChild(e);
    return e;
  }
  function hash(n) {
    var x = Math.sin(n * 91.7 + 47.3) * 43758.5453;
    return x - Math.floor(x);
  }
  function init() {
    var host = document.getElementById("viz-11-relationship");
    if (!host) return;
    var svg = document.getElementById("v11-rel-svg");
    var aIn = document.getElementById("v11-a");
    var bIn = document.getElementById("v11-b");
    var xIn = document.getElementById("v11-sx");
    var aVal = document.getElementById("v11-a-val");
    var bVal = document.getElementById("v11-b-val");
    var xVal = document.getElementById("v11-sx-val");
    var read = document.getElementById("v11-rel-readout");
    var XMIN = 0, XMAX = 0.25, YMIN = 0.45, YMAX = 0.85;
    var L = 72, R = 20, T = 24, B = 54;
    var W = 800, H = 390;
    var x = function (v) { return L + (v - XMIN) / (XMAX - XMIN) * (W - L - R); };
    var y = function (v) { return H - B - (v - YMIN) / (YMAX - YMIN) * (H - T - B); };
    function draw() {
      var a = +aIn.value, b = +bIn.value, sx = +xIn.value;
      aVal.textContent = a.toFixed(3);
      bVal.textContent = b.toFixed(2);
      xVal.textContent = sx.toFixed(3);
      svg.innerHTML = "";
      var g = el("g", {}, svg);
      // grid + axes
      var xt = [0, 0.05, 0.10, 0.15, 0.20, 0.25];
      var yt = [0.45, 0.55, 0.65, 0.75, 0.85];
      xt.forEach(function (v) {
        el("line", { x1: x(v), x2: x(v), y1: T, y2: H - B, stroke: "var(--line)", "stroke-width": 0.7 }, g);
        el("text", { x: x(v), y: H - B + 18, "text-anchor": "middle", "font-size": 11,
                     fill: "var(--ink-3)", text: v.toFixed(2) }, g);
      });
      yt.forEach(function (v) {
        el("line", { x1: L, x2: W - R, y1: y(v), y2: y(v), stroke: "var(--line)", "stroke-width": 0.7 }, g);
        el("text", { x: L - 8, y: y(v) + 4, "text-anchor": "end", "font-size": 11,
                     fill: "var(--ink-3)", text: v.toFixed(2) }, g);
      });
      el("line", { x1: L, x2: W - R, y1: H - B, y2: H - B, stroke: "var(--line-strong)", "stroke-width": 1 }, g);
      el("line", { x1: L, x2: L, y1: T, y2: H - B, stroke: "var(--line-strong)", "stroke-width": 1 }, g);
      el("text", { x: (L + W - R) / 2, y: H - 8, "text-anchor": "middle", "font-size": 12,
                   fill: "var(--ink-3)", text: "替代终点效应（风险差）→" }, g);
      var yl = el("text", { x: 0, y: 0, "text-anchor": "middle", "font-size": 12,
                            fill: "var(--ink-3)", text: "主要终点 HR →" }, g);
      yl.setAttribute("transform", "translate(22," + ((T + H - B) / 2) + ") rotate(-90)");
      // 教学点云：固定 x、围绕当前直线加噪
      var pts = [];
      for (var i = 0; i < 30; i++) {
        var px = 0.025 + 0.20 * hash(i + 3);
        var noise = (hash(i + 29) - 0.5) * 0.10;
        var py = a + b * px + noise;
        py = Math.max(YMIN + 0.005, Math.min(YMAX - 0.005, py));
        pts.push([px, py]);
      }
      pts.forEach(function (p) {
        el("circle", { cx: x(p[0]), cy: y(p[1]), r: 4.4, fill: "var(--series-1)", opacity: 0.85 }, g);
      });
      // 拟合线
      var linePts = [];
      for (var j = 0; j <= 40; j++) {
        var lx = XMIN + (XMAX - XMIN) * j / 40;
        linePts.push([x(lx), y(Math.max(YMIN, Math.min(YMAX, a + b * lx)))]);
      }
      el("path", {
        d: linePts.map(function (p, k) { return (k ? "L" : "M") + " " + p[0] + " " + p[1]; }).join(" "),
        fill: "none", stroke: "var(--series-2)", "stroke-width": 2.2, "stroke-linejoin": "round"
      }, g);
      // 选中 x 与预测
      var pred = a + b * sx;
      var predDraw = Math.max(YMIN, Math.min(YMAX, pred));
      var outside = pred < YMIN || pred > YMAX;
      el("line", { x1: x(sx), x2: x(sx), y1: T, y2: H - B, stroke: "var(--series-3)",
                   "stroke-width": 1.2, "stroke-dasharray": "4 4" }, g);
      el("circle", { cx: x(sx), cy: y(predDraw), r: 6, fill: "var(--series-3)" }, g);
      el("text", { x: x(sx) + 9, y: y(predDraw) - 10, "font-size": 11, fill: "var(--series-3)",
                   text: "f(x)=" + pred.toFixed(3) + (outside ? "（超出图轴）" : "") }, g);
      el("text", { x: x(sx) + 9, y: y(predDraw) + 12, "font-size": 10, fill: "var(--ink-3)",
                   text: "x=" + sx.toFixed(3) }, g);
      read.innerHTML = "<b>模型：f(x)=a+bx。</b> 当前 a=" + a.toFixed(3) + "、b=" + b.toFixed(2) +
        "，替代终点效应 x=" + sx.toFixed(3) + "，预测的主要终点 HR≈<b>" + pred.toFixed(3) +
        "</b>。斜率 b 为负：替代终点获益越大，预测 HR 越低。把 b 拖到接近 0，线变平——替代终点对主要终点几乎没有预测力，此时 MCP 不应给它很大权重。把 b 拖到 −2.5，预测更激进，外推风险也更大。<br><b>注意：</b>点云是教学生成，不是原书图 11.1 的数据；原书图也没有给拟合参数。真实的 f 必须来自预先指定的历史模型，并报告其 COU、置信区间与外推范围。";
      if (window.Cases && window.Cases.typeset) window.Cases.typeset(host);
    }
    [aIn, bIn, xIn].forEach(function (s) { s.addEventListener("input", draw); });
    draw();
  }
  (window.__viz = window.__viz || []).push(init);
})();
</script>
```

> **图 11.2 读法**：默认线在 x=0.12 处给出 HR≈0.68；把斜率拖到 0，线变平，说明替代终点对主要终点无预测力；把斜率拖到 −2.5，同样的替代效应会外推成更低的 HR，风险更大。原书图 11.1 只是示意「存在线性关系」；真正的 f 必须来自历史数据，且不能随意外推到不同人群/治疗/终点定义。

**MCP 的加权公式**（印刷 194–195）。设 $t=n_1/n_2$ 为信息分数（$n_1$ 期中样本量、$n_2$ 最终样本量），$\tilde n_2$ 为可能重估的最终样本量，$Z_\alpha$ 为临界值。三个加权策略：

\[
CP_s^{(1)}\left(\hat Z_1^{(s)},\tilde n_2\right)
=1-\Phi\left(
\frac{Z_\alpha\sqrt{n_2}-\hat Z_1^{(s)}\sqrt{n_1}}{\sqrt{\tilde n_2}}
-\frac{\sqrt{\tilde n_2}}{\sqrt{n_1}}
\left(\hat Z_1^{(s)}t+f(\hat\theta^{s,X})(1-t)\right)
\right),
\tag{11.2}
\]

\[
CP_s^{(2)}\left(\hat Z_1^{(s)},\tilde n_2\right)
=1-\Phi\left(
\frac{Z_\alpha\sqrt{n_2}-\hat Z_1^{(s)}\sqrt{n_1}}{\sqrt{\tilde n_2}}
-\frac{\sqrt{\tilde n_2}}{\sqrt{n_1}}
\frac{\hat Z_1^{(s)}f(\hat\theta^{s,X})}
{\hat Z_1^{(s)}(1-t)+f(\hat\theta^{s,X})t}
\right),
\tag{11.3}
\]

\[
CP_s^{(3)}\left(\hat Z_1^{(s)},\tilde n_2\right)
=1-\Phi\left(
\frac{Z_\alpha\sqrt{n_2}-\hat Z_1^{(s)}\sqrt{n_1}}{\sqrt{\tilde n_2}}
-\frac{\sqrt{\tilde n_2}}{\sqrt{n_1}}
\frac{\hat Z_1^{(s)}f(\hat\theta^{s,X})}
{\hat Z_1^{(s)}(1-F_c(t))+f(\hat\theta^{s,X})F_c(t)}
\right),
\tag{11.4}
\]

其中 $s=S_j$；$f(\hat\theta^{s,X})$ 是把观察到的替代终点效应代入已知历史模型得到的**预测主要治疗效应**；$F_c(t)$ 是信息分数 $t$ 处对照组生存时间的累积分布函数。三式代表三种不同的加权策略：第一式是观察效应与预测效应的**直接加权平均**（权重 $t$ 与 $1-t$）；后两式基于主要与替代生存终点的**半参数分析**导出（Li et al. 2021; Yang and Prentice 2005）。

> **公式读法**：先看 $f(\hat\theta)$：替代终点预测的主要效应越大，第二个括号项越大，CP 越高（因为减去一个更大的数）。再看 $t$：$t$ 越大，观察到的 $\hat Z_1$ 权重越大，预测的 $f$ 权重越小；早期期中 $t$ 小，替代终点信息占比高。$n_2$ 是计划最终样本量，$\tilde n_2$ 是重估后的样本量；两者不同时，第一项也会变。$F_c(t)$ 把「信息分数」换成「对照组事件已发生比例」，用于生存终点的时间尺度。

**MCP 的适用条件**（印刷 194–196）：

- 短期替代终点在期中比主要终点更成熟、更精确；
- 替代终点上的治疗效应能够预测主要终点效应（历史模型有效）；
- 中等或高度相关的替代终点才能改善期中决策与最终效能；相关性弱时，加入替代信息可能帮助有限，甚至引入偏倚；
- 延迟治疗效应持续时间越长，MCP 相对「仅用主要终点外推」的优势越明显。

```html
<div class="viz" data-viz id="viz-11-mcp">
  <div class="viz-head">
    <p class="viz-title">图 11.3（本讲）　MCP 的信息分数权重与修正 CP</p>
    <p class="viz-sub">用式 (11.2) 的加权策略 1 做教学演示：固定 n₂=ñ₂=300、单侧 α=0.05，拖动观察统计量 Z₁、替代终点预测效应 f 与信息分数 t。虚线是「只用观察到的 Z₁」，实线是「MCP 纳入 f」。输入为教学设定，不是案例复现。</p>
  </div>
  <div class="viz-body">
    <div class="viz-controls">
      <div class="ctl">
        <label for="v11-z1">观察 Z₁：<span id="v11-z1-val">0.50</span></label>
        <input id="v11-z1" type="range" min="0.1" max="2.5" step="0.01" value="0.5">
      </div>
      <div class="ctl">
        <label for="v11-f">预测效应 f：<span id="v11-f-val">2.00</span></label>
        <input id="v11-f" type="range" min="0" max="3" step="0.01" value="2">
      </div>
      <div class="ctl">
        <label for="v11-t">信息分数 t：<span id="v11-t-val">0.33</span></label>
        <input id="v11-t" type="range" min="0.1" max="0.9" step="0.01" value="0.33">
      </div>
    </div>
    <div id="v11-mcp" class="chart-scroll"></div>
    <div class="viz-readout prose" id="v11-mcp-readout"></div>
  </div>
</div>
<script>
(function () {
  function normCdf(x) {
    var t = 1 / (1 + 0.3275911 * Math.abs(x));
    var y = 1 - ((((1.061405429 * t - 1.453152027) * t + 1.421413741) * t - 0.284496736) * t + 0.254829592) * t * Math.exp(-x * x);
    return x >= 0 ? 0.5 * (1 + y) : 0.5 * (1 - y);
  }
  function cp1(z1, t, f) {
    var n2 = 300, n1 = Math.max(1, t * n2), nt2 = 300, za = 1.6448536269514722;
    var term1 = (za * Math.sqrt(n2) - z1 * Math.sqrt(n1)) / Math.sqrt(nt2);
    var term2 = Math.sqrt(nt2) / Math.sqrt(n1) * (z1 * t + f * (1 - t));
    return Math.max(0, Math.min(1, 1 - normCdf(term1 - term2)));
  }
  function init() {
    var host = document.getElementById("viz-11-mcp");
    var canvas = document.getElementById("v11-mcp");
    if (!host || !canvas || !window.Cases) return;
    var C = window.Cases;
    var zIn = document.getElementById("v11-z1");
    var fIn = document.getElementById("v11-f");
    var tIn = document.getElementById("v11-t");
    var zVal = document.getElementById("v11-z1-val");
    var fVal = document.getElementById("v11-f-val");
    var tVal = document.getElementById("v11-t-val");
    var read = document.getElementById("v11-mcp-readout");
    function draw() {
      var z1 = +zIn.value, f = +fIn.value, tSel = +tIn.value;
      zVal.textContent = z1.toFixed(2);
      fVal.textContent = f.toFixed(2);
      tVal.textContent = tSel.toFixed(2);
      var chart = new C.Chart(canvas, {
        height: 340,
        margin: { top: 20, right: 22, bottom: 52, left: 60 },
        xDomain: [0.1, 0.9], yDomain: [0, 1],
        xTickValues: [0.1, 0.3, 0.5, 0.7, 0.9],
        yTickValues: [0, 0.2, 0.4, 0.6, 0.8, 1],
        xFormat: function (v) { return v.toFixed(1); },
        yFormat: function (v) { return v.toFixed(1); },
        xLabel: "信息分数 t →",
        yLabel: "修正 CP →"
      }).setScales([], []).axes();
      var obs = [], sur = [];
      for (var tt = 0.1; tt <= 0.901; tt += 0.04) {
        obs.push([tt, cp1(z1, tt, z1)]);
        sur.push([tt, cp1(z1, tt, f)]);
      }
      chart.line(obs, { color: "var(--line-strong)", width: 2, dash: "5 4" });
      chart.line(sur, { color: "var(--series-1)", width: 2.6 });
      chart.vline(tSel, { color: "var(--series-3)", dash: "4 4" });
      var cpObs = cp1(z1, tSel, z1), cpSur = cp1(z1, tSel, f);
      chart.dots([[tSel, cpObs]], { color: "var(--line-strong)", r: 4 });
      chart.dots([[tSel, cpSur]], { color: "var(--series-1)", r: 5 });
      chart.text(chart.x(0.52), chart.y(0.97), "虚线：仅观察 Z₁", { size: 10, color: "var(--ink-3)" });
      chart.text(chart.x(0.52), chart.y(0.90), "实线：MCP 含 f", { size: 10, color: "var(--series-1)" });
      var diff = cpSur - cpObs;
      read.innerHTML = "<b>在 t=" + tSel.toFixed(2) + "：</b> 仅观察 Z₁ 的 CP≈<b>" + cpObs.toFixed(3) +
        "</b>；MCP（f=" + f.toFixed(2) + "）的 CP≈<b>" + cpSur.toFixed(3) +
        "</b>，差 " + (diff >= 0 ? "+" : "") + diff.toFixed(3) + "。<br>" +
        (f > z1 ? "f 大于观察 Z₁：替代终点预测的效应更强，MCP 把 CP 拉高。" :
         f < z1 ? "f 小于观察 Z₁：替代终点预测的效应更弱，MCP 把 CP 拉低。" :
         "f=Z₁：MCP 退化为仅观察 Z₁，两条线在此设定下重合。") +
        " 把 t 拖小，替代终点权重 (1−t) 变大，实线变化更明显；把 t 拖大，观察 Z₁ 权重变大。<br>" +
        "<b>注意：</b>这里是 n₂=ñ₂=300 的教学输入，不是 11.4 案例的复现；原书未给案例的 n₁/n₂/ñ₂ 与历史模型系数。CP 不是 p 值，也不能替代替代终点的验证。";
    }
    [zIn, fIn, tIn].forEach(function (s) { s.addEventListener("input", draw); });
    draw();
  }
  (window.__viz = window.__viz || []).push(init);
})();
</script>
```

> **图 11.3 读法**：默认 Z₁=0.5、f=2.0，MCP 的 CP 明显高于「仅观察 Z₁」；把 f 拖到 0.5，两条线重合（MCP 退化为观察-only）；把 f 拖到 0，MCP 反而降低 CP。把 t 拖到 0.1，替代终点权重 0.9，曲线对 f 最敏感；拖到 0.9，观察数据权重 0.9，曲线接近观察-only。注意这是式 (11.2) 的机械演示，不是案例的 CP 复现。

### 11.2.3　Ⅰ 类错误的考量

利用多个终点时，统计完整性的核心是**总体 Ⅰ 类错误**（印刷 195）：

- **替代终点用于最终决策**：若研究结束时直接用替代终点替代主要终点做检验，仍只有一次拒绝原假设的机会，预期**不会膨胀**。
- **替代终点用于期中调整**：可能膨胀。例子是 Jenkins, Stone, and Jennison (2011) 的亚组富集设计：OS 为主要终点，相关的 PFS 用于期中亚组选择。此类设定可用闭合检验原则、α 分割、图形方法等多重性技术控制总体 Ⅰ 类错误。
- **2-in-1 的特殊情形**：在温和相关假设下，总体 Ⅰ 类错误可能反而被**缩小**（Chen et al. 2018）；自适应 2-in-1 还可通过期中决策准则的约束来控制（Li et al. 2022）。
- **MCP**：最终分析仍只基于主要终点，因此**不需要**多重性调整。但若基于 MCP 还计划其他期中调整（亚组/治疗组选择），则与「仅基于替代终点规划期中调整」一样，需要相应的 Ⅰ 类错误控制。

> **一句话**：替代终点本身不自动产生 α 膨胀；**用替代终点做「选择/切换」才会**。最终只用主要终点做检验的 MCP，与「用替代终点在期中选亚组/剂量」是两类不同的风险。

## 11.3　MCP 在不同场景下的应用

### 11.3.1　延迟治疗效应

MCP 最初是为捕捉**延迟治疗效应**而提出的（Li et al. 2021；印刷 195–196）。肿瘤/血液研究中，某些药物机制会导致 KM 曲线早期重合、后期分离；若用长期终点（OS/PFS）评估，挑战更大。书中的例子：帕博利珠单抗 vs 化疗治疗 NSCLC 的随机 Ⅲ 期试验，主要终点 PFS（Reck et al. 2016）。KM 曲线后期分离：

- 令人怀疑标准 Cox 模型的比例风险假定；
- 使早期期中分析面临风险：传统 CP 假设「未来未观测数据与当前观测同趋势」，在延迟效应下可能**错误地终止**试验；
- 若不把替代终点纳入期中决策，设计阶段通常会把期中安排得更晚。

MCP 的使用条件：短期替代终点在期中比主要终点更准确，且替代终点效应能预测主要终点效应。Li et al. (2021) 的模拟显示：中等/高度相关的替代终点能带来更好的期中决策和整体效能；延迟效应持续时间越长，优势越明显；仅用主要终点外推的传统方法在期中可能信息不足。

> **直觉**：延迟效应下，早期主要终点数据「看起来没效果」不代表最终没效果。用替代终点（如 ORR）补充早期信号，可以避免把「曲线还没分开」误判为无效。但这也意味着：如果替代终点与主要终点的关系不成立，MCP 会把试验推向错误方向。

### 11.3.2　亚组富集设计

MCP 的另一个应用是**自适应亚组富集**（图 11.2，原书印刷 196）。随着对疾病生物学与分子基础的认识加深，药物开发中研究的疾病特异性生物标志物越来越多：

- EGFR 酪氨酸激酶抑制剂在 EGFR 突变的 NSCLC 患者中有效，其他患者无效（Ohashi et al. 2013）；
- 多发性骨髓瘤中，高危细胞遗传学亚组对单克隆抗体的应答优于标准风险组（Sonneveld et al. 2016）。

为降低 Ⅲ 期失败风险，后期确证性试验可带亚组富集功能：**先在全人群入组，期中读取数据后把入组限制在特定亚组**。问题在于：如果期中分析安排得早，和/或亚组只占全人群很小比例，目标亚组的传统条件估计可能有偏或不准确（Lin, Bunn, and Liu 2019）。Wu et al. (2022) 把 MCP 推广到自适应亚组富集设计：期中加入替代终点信息，能做出更充分、更正确的人群选择，并提升最终效能。

原书图 11.2（印刷 196）的画法：Phase 2 cohort 1 为全人群 $n_1$；期中分析后分两支——继续全人群，或富集到 $S+$/$S-$ 亚组；Phase 3 cohort 2 的样本量 $\tilde n_2$ 可重估。读法是「**先全人群、期中再选人群**」，不是从一开始就只入组亚组。

### 11.3.3　平台试验

**平台试验**是在单一主方案下整合多项子研究与目标，允许同时比较多个在研剂量/药物/疗法与**共同对照**（印刷 196–197）。它在 FDA 近期倡议（如 Project Optimus，比较多个剂量组以选最佳剂量）下越来越流行。但确证性平台试验的关键挑战是：期中决策（治疗组选择、样本量确定）所依据的数据**尚未成熟**。Zhong et al. (2022) 把 MCP 扩展到平台试验，用替代终点信息改善期中决策；这也呼应 Project FrontRunner 的思路。

原书图 11.3（印刷 197）的画法：患者入组后分为对照、A、B、C 四组；期中用 MCP 分析，A、B 被终止（X），C 与对照继续；最终比较 C vs 对照。读法是「**共享对照 + 多剂量组 + 期中淘汰**」，不是四个独立试验。

> **平台试验的额外问题**：共享对照的稳定性、随机化比例、多个比较的 Ⅰ 类错误、期中淘汰后的样本量/事件数重估、监管对「一个主方案」的接受度。MCP 只解决「期中信息不足」的一部分，不自动解决这些设计问题。

## 11.4　案例研究

书中的三个案例都是**实际设计/执行示例**，数字来自原书；但历史模型、阈值校准与模拟细节未必完整给出。读案例时先问：替代终点在哪个决策点？最终分析用什么？事件数/样本量如何重估？Ⅰ 类错误怎么控制？

### 11.4.1　多发性骨髓瘤的灵活 2-in-1 设计

**背景**（印刷 197–199）：申办方为复发难治性多发性骨髓瘤（RRMM）的一种在研联合疗法探索无缝 Ⅱ/Ⅲ 期设计。采用 2-in-1 框架（Chen et al. 2018）：

- 期中若在研疗法相对标准治疗显示有前景的效应，扩展为 Ⅲ 期确证性研究，最终分析用两阶段全部信息；
- 若未达扩展标准，停留 Ⅱ 期，用较小固定样本量，留更多时间收集临床获益证据；
- **Ⅲ 期主要终点 OS；Ⅱ 期主要终点 PFS**；两者都是 RRMM 后期研究常用终点；
- 期中安排得早，PFS 与 OS 都可能不成熟，因此用**关键次要终点 ORR** 作为更早的中间终点，辅助期中决策。RRMM 中更优 ORR 已被证明是生存获益的良好代理。

**设计与数字**：

| 项目 | 数值 |
|---|---|
| Ⅱ 期起始样本量 | 120 例，1:1 |
| 最大样本量 | 500 例（预算/入组/运营约束） |
| 期中触发 | 60 个 OS 事件；研究启动后 21 个月 |
| 信息分数 | 0.33 |
| 期中 ORR 差 | 0.227 |
| ORR 标准化统计量 X | 3.157 |
| 决策阈值 c | 2.206（表 11.1） |
| 期中 OS HR | 0.664 |
| 条件检验效能 | 81.3%（<90%） |
| 事件数重估 | 120 → 227 个 OS 事件 |
| 最终分析 | 52 个月，227 个 OS 事件 |
| 最终 OS HR | 0.749 |
| log-rank Z | 2.173 |
| p 值 | 0.015 |

表 11.1（印刷 198）：

| 期中情形 | 期中决策 | 最终分析主要终点 | 最终事件数 |
|---|---|---|---|
| X ≤ 2.206 | 停留 Ⅱ 期 | PFS | 58 |
| X > 2.206 | 扩展至 Ⅲ 期确证性场景 | OS | 120–270 |

图 11.4（印刷 199）的决策路径：120 例 1:1 入组 → 60 个 OS 事件、21 个月 → 期中 ORR 差 0.227、X=3.157、HR_OS=0.664 → X>2.206 → SSR：CP=81.3%、事件数 227 → Ⅲ 期 OS 227 事件 → 52 个月：Z_OS=2.173 > 1.645、HR_OS=0.749 → 阳性治疗效应。

**读法**：

- ORR 是**期中决策的替代终点**，不是最终主要终点；最终结论仍基于 OS。
- 期中 CP 81.3% 低于 90%，触发事件数重估，从 120 增至 227；这不是「失败」，而是「样本量/事件数不够」。
- 最终 HR 0.749、Z 2.173、单侧 p≈0.015，达到显著；效应比期中观察的 0.664 弱，说明期中估计可能偏乐观。
- 表 11.1 的 PFS 事件数写 58，但正文说停留 Ⅱ 期需 118 个 PFS 事件，图 11.4 也写 118；这是原书内部不一致（问题 #35）。本讲保留两个数，不擅自改。
- 表 11.1 的 120–270 是最终事件数范围；正文「从 120 增至 227」中的 120 是区间下限/初始目标，227 是重估结果。

> **设计启示**：2-in-1 的「扩展/停留」不是唯一的期中决策；案例还把 **SSR** 叠加进来。替代终点负责「是否扩展」，OS 事件数负责「扩到多大」。两条决策链要在方案中分开写清，避免把 ORR 的显著性误当成最终 OS 的保证。

### 11.4.2　使用替代终点的亚组富集设计：多发性骨髓瘤示例

**背景**（印刷 198–200）：Wu et al. (2022) 提出自适应亚组富集设计，在期中 CP 中纳入替代信息，同时允许样本量重估（SSR）。示例是 MM 的自适应无缝 Ⅱ/Ⅲ 期随机研究：

- Ⅰ 期安全性扩展/剂量优化队列中，高危细胞遗传学亚组的 CR 率高于预期；但样本量有限，不知是否随机；
- 计划用亚组富集功能选出合适人群；
- 期中利用所有关键疗效信息：主要终点 **PFS**，关键次要终点 **CR**；
- 期中要决策：①是否进入 Ⅲ 期；②需要多少患者/事件；③只入组高危还是全人群；
- 假设 CR 概率较高的患者 PFS 更好；风险差（治疗−对照）与 PFS log-rank 统计量的数值相关约 **−0.6**（负相关：CR 获益越大，log-rank 越负）。

**设计与数字**：

| 项目 | 数值 |
|---|---|
| 总样本量 | 300 例 |
| PFS 事件范围 | 160–224 |
| 期中触发 | ITT 中约 40 个 PFS 事件 |
| 期中全人群 HR | 0.98 |
| 期中高危亚组 HR | 1.15 |
| 对应 log-rank Z | −0.05（全人群）、0.27（亚组） |
| 仅用 PFS 的 CP | 两者均 <0.05 → 无效停止 |
| 加入 CR：全人群 CR 差 | 0.19 |
| 加入 CR：高危亚组 CR 差 | 0.38 |
| 预测 log-rank Z | 0.09（全人群）、−1.73（亚组） |
| 修正 CP | 全人群 <0.05；高危亚组 0.66 |
| 期中决策 | 富集区：只入组高危亚组 |
| 重估事件数 | 168 |
| 最终亚组 HR | ≈0.68 |
| p 值 | 0.006 |

表 11.2（印刷 200）：

| 期中判据 | 区域 | Ⅲ 期人群 | 最终事件数 |
|---|---|---|---|
| CP_All ≥ 0.9 | 有利区 | 全人群 | 160 |
| 0.9 > CP_All ≥ 0.4 | 希望区 | 全人群 | 自适应，(160,224) |
| 0.4 > CP_All ≥ 0.05 且 CP_Sub ≥ 0.5 | 富集区 | 细胞遗传学亚组 | 自适应，(160,224) |
| 0.4 > CP_All ≥ 0.05 且 0.5 > CP_Sub ≥ 0.05 | 不利区 | 全人群 | 160 |
| CP_All < 0.05 且 CP_Sub < 0.05 | 无效区 | — | — |

**读法**：

- 仅看 PFS（未成熟）时，全人群 HR 0.98、亚组 HR 1.15，log-rank 统计量接近 0，CP 都很低 → 按表 11.2 会判无效停止。
- 加入 CR 后，高危亚组的 CR 差 0.38 通过历史模型预测出 log-rank −1.73（获益方向），修正 CP 升到 0.66；全人群 CR 差 0.19 的预测只有 0.09，CP 仍 <0.05。
- 因此决策从「无效停止」变为「富集到高危亚组、事件数 168」；最终 HR 0.68、p=0.006。
- **关键假设**是 CR→PFS 的历史线性关系（相关约 −0.6）。书里没有给截距/斜率，预测 Z 0.09/−1.73 无法从 CR 差直接复算（问题 #36）；案例应理解为「在该假定模型下」的示范。
- 符号要小心：CR 差为正（治疗获益），预测 log-rank 为负（PFS 获益）；负相关是符合方向的。

> **设计启示**：亚组富集不是「期中看到亚组好就只招亚组」这么简单；它需要预先指定亚组、控制总体 Ⅰ 类错误、处理全人群与亚组的多重性，并证明替代终点在该亚组中的预测关系。MCP 只是把「替代信息」放进条件效能，不替代这些设计约束。

### 11.4.3　结合剂量优化的无缝 Ⅱ/Ⅲ 期设计：NSCLC 示例

**背景**（印刷 200–201）：传统肿瘤学用 Ⅰ 期 **MTD** 作为 Ⅱ/Ⅲ 期推荐剂量；这基于细胞毒化疗「剂量越高、肿瘤缩小越多」的假设。靶向/免疫/细胞治疗时代，该假设未必成立：

- 免疫治疗依靠患者自身免疫系统，起效需要时间；剂量过高可能因 AE 提前停药，治疗时长不足反而错失有效治疗；
- 案例中的靶向治疗 A 针对罕见突变 NSCLC；Ⅰ/Ⅱ 期剂量递增/安全性扩展显示后线 ORR 较高；
- 计划一线治疗，但 Ⅰ 期样本量有限，无法确定 Ⅱ/Ⅲ 期推荐剂量；
- 因此在 Ⅱ 期探索三个剂量（A 低、B 高、C 中），用带剂量选择的无缝 Ⅱ/Ⅲ 期平台设计。

**设计与数字**：

| 项目 | 数值 |
|---|---|
| Ⅱ 期样本量 | 320 例（A/B/C/对照各 80） |
| Ⅲ 期样本量 | 280 例（对照 140 + 选中剂量 140） |
| 总样本量 | 600 例 |
| PFS 事件范围 | 190–240 |
| 期中触发 | ITT 中约 40 个 PFS 事件 |
| 真实假设 HR | A=0.9、B=0.8、C=0.6（C 最优） |
| 期中观察 HR | A=1.06、B=0.81、C=0.87 |
| 对应 log-rank Z | 0.19、−0.67、−0.42 |
| 对应 CP | 0.0001、0.24、0.10 |
| 仅用 PFS 的选择 | B，190 事件 |
| 最终 B 的 HR / p | 0.87 / 0.26（不显著） |
| 加入 ORR：ORR 差 | A=0.1、B=0.2、C=0.3 |
| 预测 log-rank Z | 0.08、−0.16、−0.9 |
| 修正 CP | 0.25、0.001、0.87 |
| 选择 | C，240 事件 |
| 最终 C 的 HR / p | ≈0.62 / 0.001 |

表 11.3（印刷 201）：

| CP | 区域 | 决策 |
|---|---|---|
| CP ≥ 0.9 | 有利区 | 不增加样本量 |
| 0.9 > CP ≥ 0.5 | 希望区 | 增加样本量，继续入组 |
| 0.05 < CP < 0.5 | 不利区 | 不增加样本量 |
| CP ≤ 0.05 | 无效区 | 终止该组 |

**读法**：

- 仅看 PFS（未成熟）：A 的 CP≈0.0001 → 无效终止；B 的 CP=0.24、C 的 CP=0.10，都落在「不利区（不增加样本量）」；按案例叙述选择 B、190 事件。最终 B 的 HR 0.87、p=0.26，未达显著。
- 加入 ORR 后，C 的 ORR 差最大（0.3），预测 log-rank −0.9，修正 CP 0.87（希望区）；A 0.25、B 0.001。决策反转为选 C、240 事件；最终 C 的 HR≈0.62、p=0.001。
- **关键教学点**：期中 PFS 未成熟时，B 的观察 HR 0.81 看起来比 C 的 0.87 好，但真实假设 C 最优（0.6）。替代终点 ORR 把 C 的正确信号补了回来，避免选错剂量。这不是「替代终点一定更好」，而是「在 PFS 未成熟且 ORR 关系成立时，替代信息可以纠正被噪声误导的选择」。
- 表 11.3 的「不利区：不增加样本量」与案例「选 B、190 事件」并不矛盾：190 是基础事件数，不是增加后的上限；但措辞容易让读者误以为「不利区仍被选中」。本讲把它标为表述歧义（问题 #37）。
- 若 ORR→PFS 的历史关系不成立，这个反转就是错的；因此必须预设模型、验证 COU，并做敏感性分析。

## 章节回顾

| 问题 | 2-in-1 设计 | MCP 途径 |
|---|---|---|
| 替代终点的角色 | 期中决策 X 是否超过阈值 c | 预测主要终点效应 f(θ)，进入 CP |
| 决策 | 扩展 Ⅲ 期 vs 停留 Ⅱ 期 | 继续/终止、选亚组/剂量、调样本量 |
| 最终检验 | 走 Ⅲ 期用 Z；否则用 Y | 仍用主要终点 |
| Ⅰ 类错误 | ρ_XY > ρ_XZ 下保守；无需调整 | 最终只用主要终点，无需调整；其他期中调整需控制 |
| 关键假设 | 相关结构、阈值 c | 历史模型 f、替代终点成熟度/相关性 |
| 案例 | 11.4.1 MM 2-in-1 | 11.4.2 亚组富集；11.4.3 剂量优化 |
| 主要风险 | 阈值校准、相关性反转、事件数重估 | 模型外推、替代终点不成熟、选择偏倚 |

**一条主线**：替代终点在药物开发中的价值，不是「让试验变短」本身，而是**在正确的决策点、以可验证的预测关系、用可控制的错误率**换取时间。三者缺一，替代终点就可能把「更快」变成「更错」。

## 项目复核清单

1. **替代终点是否真的被验证？** 是 Prentice 意义上的治疗效应预测，还是仅与主要终点相关？COU、人群、治疗类别、终点定义是否匹配？
2. **证据来源是否可审计？** 试验层面/患者层面荟萃分析、机制、RWD、历史模型；样本量、异质性、置信区间、外推范围。
3. **决策点在哪？** 最终替代主要终点，还是期中扩展/选组/调样本量？两者的 Ⅰ 类错误后果不同。
4. **2-in-1 的阈值 c 如何校准？** 临床意义差值、模拟、相关结构；ρ_XY > ρ_XZ 是否成立？若反转，α 是否膨胀？
5. **MCP 的 f(θ) 是否预先锁定？** 截距/斜率、模型形式、历史数据版本、外推限制；是否做敏感性分析？
6. **信息分数/事件数定义是否一致？** t=n1/n2、n2、ntilde2、F_c(t)；期中触发是样本量还是事件数？
7. **替代终点在期中是否足够成熟？** 与主要终点的相关性、测量误差、缺失；若替代终点也 immature，MCP 的优势从何而来？
8. **多重性/Ⅰ 类错误是否控制？** 亚组/剂量选择、平台多比较、最终主要终点；闭合检验/α 分割/图形方法。
9. **事件数重估规则是否预设？** CP 阈值、最小/最大事件数、触发时点；避免事后调参。
10. **案例数字是否自洽？** 表 11.1 的 58 vs 118；表 11.3 的「不利区」与选 B；表 11.2 的区间；最终 HR/p 与 log-rank Z。
11. **监管沟通是否足够？** 加速批准路径、确证性试验义务、替代终点的接受程度；Single Trial Model/Project FrontRunner 的适用性。
12. **失败时怎么办？** 确证性试验失败/替代关系失效的退出策略；避免把全部开发押在一个未验证的替代终点上。

## 练习

<div class="exercise">
<div class="ex-num">练习 11.1　替代终点的定义</div>
<p>写出 Prentice (1989) 对替代终点的定义。为什么「替代终点与主要终点相关」不足以证明它可以替代？</p>
<details><summary>展开答案</summary>
<div>
<p>Prentice 定义：替代终点是一个反应变量，针对它所作的「与所比较治疗组无关联」的原假设检验，同时也构成对基于真终点的相应原假设的有效检验。也就是说，替代终点必须把主要终点上的治疗效应完全捕获。仅相关不够：两个终点可能在同一数据集同向变化，但治疗对替代终点的效应未必能预测治疗对主要终点的效应；替代性要求治疗效应层面的预测关系，并在明确 COU 下成立。</p>
</div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 11.2　MRD/CR 例子</div>
<p>ALL 中 MRD 阴性 CR 作为 EFS 替代终点，避免了什么混杂？MM 中 CR/MRD 为什么被视为 PFS/OS 的预测因子？这两个例子是否证明替代终点普遍有效？</p>
<details><summary>展开答案</summary>
<div>
<p>ALL 中分析生存数据时，治疗转换（treatment switching）会混杂 EFS 的估计；MRD 阴性 CR 是较早、较不易受后续治疗转换影响的疗效指标，可作为 EFS 的替代。MM 中诱导后 CR 率与 MRD 与 PFS/OS 强相关，被视为重要预测因子。但这两个例子只支持特定疾病/治疗/COU 下的替代性，不证明对所有药物、所有人群、所有终点都有效；仍需验证与监管接受。</p>
</div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 11.3　2-in-1 的 X/Y/Z</div>
<p>设 X 为期中替代终点统计量、Y 为 Ⅱ 期最终统计量、Z 为 Ⅲ 期最终统计量。写出扩展/停留规则。Chen et al. (2018) 在什么相关假定下证明总体 Ⅰ 类错误保守？如果相关顺序反过来会怎样？</p>
<details><summary>展开答案</summary>
<div>
<p>若 X &gt; c，扩展为 Ⅲ 期，最终用 Z；若 X ≤ c，停留 Ⅱ 期，最终用 Y。Chen et al. (2018) 在 ρ_XY &gt; ρ_XZ 下证明总体 Ⅰ 类错误保守，因此无需多重性调整。若 ρ_XY &lt; ρ_XZ，总体 Ⅰ 类错误可能膨胀（本讲 mvtnorm 教学计算：c=2.206、ρXY=0.5、ρXZ=0.8 时约 0.0553；反向约 0.0447）。所以「2-in-1 自动控制 α」是错误理解，必须核对相关结构。</p>
</div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 11.4　Ⅰ 类错误的两条路径</div>
<p>替代终点用于「最终替代主要终点」与用于「期中调整」的 Ⅰ 类错误后果有何不同？MCP 为什么通常不需要多重性调整？如果 MCP 还用于选亚组/剂量呢？</p>
<details><summary>展开答案</summary>
<div>
<p>最终替代：研究结束只用替代终点检验一次，仍只有一次拒绝机会，预期不膨胀。期中调整：可能多次选择/切换，膨胀风险高；需闭合检验、α 分割、图形方法等。MCP 的最终分析仍只基于主要终点，替代信息只进入期中 CP，故通常无需多重性调整。若 MCP 还用于亚组/剂量选择，则与「仅基于替代终点做期中调整」一样，需要控制总体 Ⅰ 类错误。</p>
</div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 11.5　MCP 公式读法</div>
<p>解释式 (11.2) 中 t、f(θ)、n2、ntilde2 的含义。若 f(θ) 比观察到的 Z1 大，CP 会怎样？若 t 很小，哪部分权重大？</p>
<details><summary>展开答案</summary>
<div>
<p>t=n1/n2 是信息分数；f(θ) 是把替代终点效应代入历史模型得到的主要终点预测效应；n2 是计划最终样本量，ntilde2 是可能重估的最终样本量。第二括号项 = Z1 t + f(θ)(1−t)：f 越大，括号越大，减去后 CP 越高。t 很小时，观察 Z1 权重小、f(θ) 权重大（1−t 大），早期期中更依赖替代终点预测；t 大时更依赖观察到的首要终点。注意 CP 还受第一项（距临界值的距离）与 ntilde2 影响。</p>
</div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 11.6　延迟治疗效应</div>
<p>为什么延迟治疗效应下传统 CP 可能错误地终止试验？MCP 需要什么条件才能改善决策？延迟越久，MCP 的优势为什么越明显？</p>
<details><summary>展开答案</summary>
<div>
<p>传统 CP 假设未来未观测数据与当前观测同趋势；延迟效应下早期 KM 曲线尚未分离，当前趋势低估最终效应，CP 可能很低，导致错误终止。MCP 需要短期替代终点在期中比主要终点更成熟，且替代效应能预测主要效应（中等/高度相关）。延迟持续时间越长，早期主要终点信息越少，仅靠主要终点外推越不可靠；替代终点提供的早期信号相对更有价值。</p>
</div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 11.7　亚组富集案例</div>
<p>11.4.2 中，仅看 PFS 时为什么判无效？加入 CR 后为什么改为富集到高危亚组？最终事件数是多少？</p>
<details><summary>展开答案</summary>
<div>
<p>仅看 PFS：全人群 HR 0.98、亚组 HR 1.15，log-rank Z −0.05/0.27，CP 均 &lt;0.05 → 表 11.2 无效区，停止。加入 CR：全人群 CR 差 0.19、高危亚组 0.38；按假定历史模型预测 log-rank Z 0.09/−1.73；修正 CP 全人群 &lt;0.05、亚组 0.66 → 富集区，只入组高危亚组；重估事件数 168；最终 HR≈0.68、p=0.006。注意这依赖 CR→PFS 的历史模型（相关约 −0.6），书未给系数，不能独立复算。</p>
</div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 11.8　NSCLC 剂量选择反转</div>
<p>11.4.3 中，仅看 PFS 为什么选 B？加入 ORR 后为什么改选 C？两次最终结果分别是什么？这说明了什么？</p>
<details><summary>展开答案</summary>
<div>
<p>仅看 PFS：A CP≈0.0001 无效终止；B CP=0.24、C CP=0.10，均处不利区（不增样本量）；按案例选 B、190 事件；最终 B 的 HR 0.87、p=0.26，不显著。加入 ORR：C 的 ORR 差 0.3 最大，预测 log-rank −0.9，修正 CP 0.87（希望区）；A 0.25、B 0.001；选 C、240 事件；最终 C 的 HR≈0.62、p=0.001。说明在 PFS 未成熟、噪声导致 B 看似更好时，有效的替代终点信息可以纠正剂量选择；但若 ORR→PFS 关系不成立，反转也会错。</p>
</div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 11.9　2-in-1 案例算术</div>
<p>11.4.1 中：期中何时触发？ORR 差与 X 是多少？阈值多少？CP 多少？事件数如何变化？最终 HR、log-rank Z、p 值各是多少？表 11.1 的 PFS 事件数有什么问题？</p>
<details><summary>展开答案</summary>
<div>
<p>120 例 1:1 入组；60 个 OS 事件、21 个月触发期中，信息分数 0.33。ORR 差 0.227，X=3.157，阈值 2.206 → 扩展 Ⅲ 期。期中 OS HR 0.664，CP 81.3%（&lt;90%），事件数 120→227。52 个月、227 个 OS 事件后，最终 HR 0.749，log-rank Z 2.173，单侧 p≈0.015。表 11.1 写 PFS 最终 58 个事件，但正文与图 11.4 写 118 个，原书内部不一致（#35）。</p>
</div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 11.10　设计复核</div>
<p>如果团队要用替代终点做期中决策，你会要求他们预先提交哪些材料？至少列出六项，并说明每一项失控的后果。</p>
<details><summary>展开答案</summary>
<div>
<p>①替代终点的验证证据与 COU（人群/治疗/终点定义；失控 → 替代关系不成立）；②历史模型 f(θ) 的完整系数、数据来源、置信区间与外推限制（失控 → 预测偏倚）；③期中决策阈值 c 的校准与模拟（失控 → 扩展/停留错误、α 膨胀）；④相关结构 ρXY/ρXZ 及 Ⅰ 类错误计算（失控 → 总体 α 不受控）；⑤信息分数/事件数/SSR 规则与最小最大边界（失控 → 样本量/事件数不足或过度）；⑥多重性控制方案（亚组/剂量/平台多比较；失控 → 假阳性）；⑦替代终点成熟度与缺失处理（失控 → CP 基于不可靠数据）；⑧敏感性分析与失败退出策略（失控 → 全部开发押在一个未验证终点上）。</p>
</div>
</details>
</div>

## 英汉术语

| 英文 | 中文 | 一句话 |
|---|---|---|
| surrogate endpoint | 替代终点 | 代理主要临床终点的较早/较易测终点 |
| true endpoint / primary endpoint | 真终点/主要终点 | 替代终点要预测的临床终点 |
| Prentice criterion | Prentice 准则 | 对替代终点的检验也是针对真终点的有效检验 |
| clinical benefit | 临床获益 | 患者感受、功能、生存的改善 |
| accelerated approval (AA) | 加速批准 | 基于替代终点提前批准，附确证性义务 |
| confirmatory trial | 确证性试验 | 验证临床获益的试验 |
| single trial model | 单一试验模型 | 同一试验早期替代、后期长期终点 |
| treatment switching | 治疗转换 | 后续治疗改变，可能混杂生存分析 |
| minimal residual disease (MRD) | 微小残留病灶 | 治疗后残留病灶的早期指标 |
| complete response (CR) | 完全缓解 | 肿瘤/病灶完全消失的应答 |
| event-free survival (EFS) | 无事件生存 | 到事件（进展/复发/死亡等）的时间 |
| progression-free survival (PFS) | 无进展生存 | 到进展或死亡的时间 |
| overall survival (OS) | 总生存 | 到死亡的时间 |
| objective response rate (ORR) | 客观缓解率 | 达到客观缓解的比例 |
| 2-in-1 design | 2-in-1 设计 | Ⅱ 期期中决定是否无缝扩展 Ⅲ 期 |
| K-in-1 design | K-in-1 设计 | 多次期中决策/多终点的扩展 |
| seamless phase 2/3 | 无缝 Ⅱ/Ⅲ 期 | Ⅱ/Ⅲ 期在同一试验中衔接 |
| conditional power (CP) | 条件检验效能 | 给定期中数据，最终拒绝原假设的概率 |
| modified conditional power (MCP) | 修正条件检验效能 | 纳入替代终点信息的 CP |
| information fraction | 信息分数 | 期中信息量/最终信息量 |
| interim analysis | 期中分析 | 试验进行中的分析 |
| decision threshold | 决策阈值 | 期中扩展/停留的临界值 |
| Go/No-Go | 继续/终止 | 开发决策 |
| sample size reestimation (SSR) | 样本量重估 | 期中调整最终样本量 |
| event size reestimation | 事件数重估 | 期中调整最终事件数 |
| log-rank test | 对数秩检验 | 比较生存分布的非参数检验 |
| hazard ratio (HR) | 风险比 | 生存分析的效应量 |
| proportional hazards | 比例风险 | Cox 模型的核心假定 |
| delayed treatment effect | 延迟治疗效应 | KM 曲线早期重合、后期分离 |
| subgroup enrichment | 亚组富集 | 期中后只入组特定亚组 |
| predictive biomarker | 预测生物标志物 | 预测治疗应答的生物标志物 |
| platform trial | 平台试验 | 一个主方案多组共用对照 |
| master protocol | 主方案 | 平台/篮式/伞式试验的总体方案 |
| common control | 共同对照 | 多个子研究共享的对照 |
| Project FrontRunner | 前线快跑项目 | FDA 鼓励早期替代终点+同一试验长期终点 |
| Project Optimus | 最优剂量项目 | FDA 鼓励剂量优化 |
| type I error | Ⅰ 类错误 | 原假设为真时错误拒绝 |
| multiplicity adjustment | 多重性调整 | 控制多个检验的总体 Ⅰ 类错误 |
| closed testing | 闭合检验 | 多重性控制方法 |
| alpha splitting | α 分割 | 把 α 分给多个检验 |
| graphical approach | 图形方法 | 用图结构分配/传递 α |
| estimand | 估计目标 | 人群/终点/伴随事件/汇总 |
| context of use (COU) | 使用背景 | 替代终点验证的适用范围 |
| external validity | 外部有效性 | 结果能否外推到目标场景 |
| sensitivity analysis | 敏感性分析 | 检验结果对假设的稳健性 |

## 易错点

1. **把「相关」当「替代」**。两个终点相关只说明同向变化；替代要求治疗效应层面的预测关系。
2. **把 Prentice 准则当「一次相关分析」**。它要求对替代终点的检验也是针对真终点的有效检验，通常需要多试验/多层面证据。
3. **以为替代终点一定缩短开发**。它可能加速，但也可能因确证性试验失败而撤回；加速批准的义务仍在。
4. **把 2-in-1 当「自动控制 α」**。只有在 ρ_XY > ρ_XZ 等假定下才保守；相关顺序反转可能膨胀。
5. **把 2-in-1 的 X 当最终结论**。X 只是期中决策统计量；最终结论基于 Y 或 Z。
6. **把 MCP 当「替代终点直接检验」**。MCP 的最终分析仍用主要终点；替代信息只进入期中 CP。
7. **忽略 f(θ) 的来源与 COU**。历史模型可能来自不同人群/治疗/终点定义；外推会带来偏倚。
8. **在替代终点也 immature 时滥用 MCP**。替代终点必须比主要终点更成熟/更精确，否则没有信息优势。
9. **把 CP 当 p 值**。CP 是「给定当前数据，最终拒绝原假设的概率」，不是当前治疗效应的显著性。
10. **忽略延迟治疗效应**。传统 CP 在早期可能低估最终效应，导致错误终止。
11. **亚组富集不做多重性控制**。全人群+亚组的选择会膨胀 α；需预设、闭合检验/α 分割等。
12. **平台试验忽略共享对照与多比较**。MCP 只解决期中信息不足，不解决共享对照稳定性/多重性。
13. **把剂量选择当「选观察 HR 最小」**。未成熟数据噪声大；需预设决策规则、替代信息与 Ⅰ 类错误控制。
14. **忽略表 11.1 的 58 vs 118**。同一设计的事件数出现两个值，引用时必须标注版本。
15. **把表 11.3 的「不利区」当「一定终止」**。它写「不增加样本量」，不等于「无效终止」；案例仍在不利区选 B；措辞有歧义。
16. **把案例数字当可复用参数**。阈值、事件数、HR 都是特定设计/假设下的示例，不能直接搬到新试验。
17. **忽略监管沟通**。加速批准/确证性试验/替代终点接受度需要早期沟通；书中的监管信息有时效性。

## 原书问题记录

1. **表 11.1 的 PFS 事件数 58 与正文/图 11.4 的 118 不一致**（印刷 198–199）：表 11.1 写停留 Ⅱ 期最终事件数 58；正文说需 118 个 PFS 事件达到 90% 效能（HR 0.55）；图 11.4 的 Phase II 也写 118。第 11 讲两个数都保留，引用时注明版本（#35）。
2. **MCP 历史模型与案例预测值不可复算**（印刷 194、200–201）：书里给 f(θ)=a+bθ 与案例预测 log-rank（0.09/−1.73），但没有给截距/斜率、历史数据版本、n1/n2/ntilde2 与 F_c(t) 的具体值；无法从 CR 差独立复算案例的修正 CP。第 11 讲只做式 (11.2) 的机械演示，不冒充案例复现（#36）。
3. **表 11.3 的「不利区」与 NSCLC 案例选择措辞**（印刷 201）：表 11.3 把 0.05 &lt; CP &lt; 0.5 标为「不利区，不增加样本量」，但案例在 B（CP 0.24）与 C（CP 0.10）都处于不利区时仍选择 B、190 事件。合理解释是 190 为基础事件数、不是增加后的上限；但文字容易让读者误以为「不利区仍被选中」。第 11 讲按「基础事件数」解释并标注歧义（#37）。
4. **2-in-1 阈值 2.206 的校准细节缺失**（印刷 198）：正文说阈值基于临床意义差异并通过大量模拟校准，但没有给模拟设定、相关结构、α 分配或阈值推导；读者无法独立验证 2.206。第 11 讲只引用该数并提示需查原文 Li et al. (2022)（#38）。
5. **图 11.1 是示意图，无数据来源**（印刷 194）：散点没有说明样本量、拟合参数或数据来源；本讲图 11.2 的点云为教学生成，不冒充原书数据（记录为表述问题，不单列编号）。

## 复习清单

- [ ] 能写出 Prentice 定义并解释「相关 ≠ 替代」
- [ ] 能说出替代终点验证的至少三条证据路径
- [ ] 能解释加速批准与确证性试验/单一试验模型
- [ ] 能画出 2-in-1 的 X/Y/Z 决策框架
- [ ] 能说出 ρ_XY > ρ_XZ 的 Ⅰ 类错误含义与反转后果
- [ ] 能写出 MCP 的三个成分与式 (11.2)–(11.4)
- [ ] 能区分最终替代与期中调整的 Ⅰ 类错误
- [ ] 能解释延迟治疗效应下传统 CP 的风险
- [ ] 能说出亚组富集的逻辑与偏倚来源
- [ ] 能说出平台试验的共对照与期中挑战
- [ ] 能复述 11.4.1 的关键数字
- [ ] 能复述 11.4.2 的关键数字与 CR→PFS 假设
- [ ] 能复述 11.4.3 的 B vs C 反转
- [ ] 能说出表 11.1 的 58 vs 118
- [ ] 能说出表 11.3 的措辞歧义
- [ ] 能列出至少六项设计复核问题

## 下一讲

第 12 章 **利用真实世界证据的先进临床试验设计**（印刷 205–220，PDF 216–231；译本 `chapter20.html`）。第 11 章用替代终点换取更早的决策；第 12 章把外部数据——真实世界数据/证据——纳入设计。两章的共同问题是：**外部/替代信息凭什么可信、在什么假设下可用、如何控制偏倚与 Ⅰ 类错误**。

> **读法建议**：先读 11.1 的定义与验证，明确「相关 ≠ 替代」；再读 11.2.1 的 2-in-1 与 11.2.2 的 MCP，配合图 11.1/11.2 拖参数；最后读 11.3–11.4 的三个场景与案例，把「替代终点用在哪、最终检验用什么、α 怎么控制」三问套到每个案例上。**这一章最重要的不是记住某个 HR，而是养成「替代终点必须被验证、历史模型必须可审计、期中决策必须控制错误率」的判断顺序。**
