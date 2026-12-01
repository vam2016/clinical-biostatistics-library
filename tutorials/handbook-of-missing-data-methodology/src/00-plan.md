# 学习规划与工作流

## 学习目标

读完这一讲，你应该能够：

1. 说出这本书的定位：编著型方法手册，24 章、6 个 Part、章章不同作者，不是单一作者教材。
2. 画出全书结构图：每个 Part 包含哪些章、各章大致主题与相互位置。
3. 解释为什么同一缺失机制在不同章会用不同语言（选择模型、模式混合、权重、伪似然）表达。
4. 使用本教程的统一符号表，把一章的记号翻译成另一章的记号。
5. 记住页码系统：**印刷页 = PDF 物理页 − 25**；译本 `p.N` 是 PDF 物理页，不是纸书页码。
6. 区分 39 个译本 HTML 的真实内容：8 前置 + 6 个 Part 分隔页 + 24 章 + 1 封底。
7. 理解「已译 n/n」只统计已有块，不等于整章覆盖。
8. 选择一条学习路径（完整、MI 主线、似然/贝叶斯、应用），并知道每条路径跳过什么。
9. 说清教程的三类数字：原书数值、教学构造、教学补充。
10. 说清代码政策：R 优先、实际运行、未装包时手写并标注、无 Stata/SAS。
11. 按固定骨架使用每一讲：目标、先修、正文、演示、案例、R 复算、练习、术语、易错点、问题记录、清单。

## 先修检查

这本手册假定读者具备：

- **回归与广义线性模型**：线性回归、logistic 回归、泊松回归、Cox 模型的基本写法与解释。
- **概率与统计基础**：条件分布、期望、方差、似然、score 与 Fisher 信息。
- **矩阵代数**：分块矩阵、逆、二次型、多元正态。
- **基础渐近理论**：相合性、渐近正态、delta 方法、影响函数（第 8–10 章会大量使用；不熟时先读第 7 章的路线图）。

不要求先读过多重填补专著。第 11–14 章会从 MI 的直观流程讲到 Rubin 规则与 FCS；若你已读过 Carpenter et al. (2023)，可以直接从第 11 章进入，把本书当作「同一问题的另一种视角」。

**说明**：本教程是 25 讲（00 + 24 章）。Part 分隔页不单独成讲；第 3、7、11、15、21 章是各 Part 的短概述，仍各占一讲，因为它们的「路线图 + 术语约定」对后续章节很重要。

---

## 这本书是什么

### 一句话

**同一份不完全数据，可以被写成选择模型、模式混合模型、共享参数模型、IPW、双稳健、伪似然、多重填补或贝叶斯模型；这本手册把这些语言并置，让读者看见它们各自的假定、识别条件与相互关系。**

### 六个 Part

| Part | 章 | 主题 | 共同问题 |
|---|---|---|---|
| 1 预备知识 | 1–2 | 缺失机制、模式、方法史与 ad hoc 方法 | 缺了什么？为什么缺？哪些老办法在什么条件下有偏？ |
| 2 似然与贝叶斯 | 3–6 | 选择/模式混合/共享参数、贝叶斯、联合建模 | 完整数据模型如何扩展到缺失数据？识别靠什么？ |
| 3 半参数 | 7–10 | IPW、增强 IPW、双稳健、伪似然 | 能否少依赖分布假定？效率与稳健如何权衡？ |
| 4 多重填补 | 11–14 | MI 引言、Rubin 规则、FCS、多水平 MI | 如何从后验预测分布抽签并合并？ |
| 5 敏感性分析 | 15–20 | 似然、半参数、贝叶斯、MI、专家意见 | MAR 可能错时，如何把偏离显式化？ |
| 6 专题 | 21–24 | 临床试验、抽样调查、模型诊断 | 这些方法在真实设计与数据里怎样落地？ |

### 这本书不是什么

- 不是软件手册：各章软件示例不统一，有的用 R，有的用 SAS/Stata，有的只给公式。
- 不是单一作者的连贯教材：24 章作者不同，符号、术语、甚至「缺失机制」的表述都可能不同。
- 不是多重填补专著：MI 只占第 4 部分（4 章）与第 19 章；大量篇幅在似然、半参数与敏感性分析。
- 不是数据档案：原书不附受试者级数据文件。

---

## 统一符号表

编著型手册最大的阅读障碍是记号不统一。本教程统一采用下表；若某章原文用不同记号，会在该讲开头注明「本章记号」。

| 记号 | 含义 | 常见别名 |
|---|---|---|
| \(Y\) | 完整数据矩阵（\(n\times p\)） | 完整数据、理想数据 |
| \(Y_{obs},Y_{mis}\) | 观测部分、缺失部分 | \(Y_o,Y_m\)；\(Y^{(0)},Y^{(1)}\) |
| \(R\) | 缺失指示矩阵，\(R_{ij}=1\) 表示观测 | \(M\)（missingness indicator）、\(\Delta\) |
| \(X\) | 完整协变量；\(Z\) 常用于暴露/处理 | 不同章会用 \(X\) 表示所有变量 |
| \(\theta\) | 完整数据模型参数 | \(\beta,\Sigma,\Omega\) 是其分量 |
| \(\psi\) | 缺失机制模型参数 | 选择模型中的 \(\psi\) |
| \(\phi\) | 模式混合模型中的额外参数 | 敏感性参数 |
| \(\delta\) | 敏感性参数/平移量 | 模式混合、MNAR 中的 \(\delta\) |
| \(\pi\) | 倾向评分/观测概率 | \(e(X)=P(Z=1\mid X)\)；缺失模型中的 \(\pi_i=P(R_i=1)\) |
| \(\gamma\) | 信息缺失比例（FMI）或模型系数 | 需看上下文；本教程 FMI 用 \(\gamma\)，系数用 \(\beta\) |
| \(\mathrm{SE}\) | 标准误 | \(\widehat{\mathrm{SE}}\) |
| \(K\) 或 \(M\) | 填补次数 | 原书不同章用 \(M\) 或 \(K\)；本教程统一用 \(K\)，引用原文时保留 \(M\) |

**三条约定**：

1. **缺失机制**统一写 \(P(R\mid Y_{obs},Y_{mis};\psi)\)。MCAR 时该概率不依赖 \(Y\)；MAR 时只依赖 \(Y_{obs}\)；MNAR 时依赖 \(Y_{mis}\)。
2. **可忽略性**统一指「MAR + 参数 distinctness（\(\theta\) 与 \(\psi\) 无交叉）」。不同章可能省略 distinctness，本教程会明确。
3. **估计目标**统一用 \(\theta\) 或 \(\beta\) 的某个分量；敏感性分析改变的是缺失假定，不是估计目标。

---

## 25 讲编排

| 讲次 | 内容 | 原书 | 印刷页 |
|---|---|---|---|
| 00 | 学习规划与工作流 | — | — |
| 01 | 缺失数据：导论与统计预备知识 | 第 1 章 | 3–22 |
| 02 | 方法史与 ad hoc 方法评析 | 第 2 章 | 23–46 |
| 03 | 似然与贝叶斯方法：导论与概述 | 第 3 章 | 49–52 |
| 04 | 选择模型、模式混合模型与共享参数模型 | 第 4 章 | 53–90 |
| 05 | 不完全数据的贝叶斯方法 | 第 5 章 | 91–116 |
| 06 | 纵向数据与事件发生时间数据的联合建模 | 第 6 章 | 117–136 |
| 07 | 半参数方法：导论与概述 | 第 7 章 | 139–148 |
| 08 | 缺失数据方法：半参数视角 | 第 8 章 | 149–184 |
| 09 | 双重稳健方法 | 第 9 章 | 185–212 |
| 10 | 不完全数据的伪似然方法 | 第 10 章 | 213–232 |
| 11 | 多重填补：引言 | 第 11 章 | 235–238 |
| 12 | 多重填补：视角与历史概述 | 第 12 章 | 239–266 |
| 13 | 完全条件设定 | 第 13 章 | 267–294 |
| 14 | 多水平多重填补 | 第 14 章 | 295–316 |
| 15 | 敏感性分析：导论与概述 | 第 15 章 | 319–324 |
| 16 | 敏感性分析的似然视角 | 第 16 章 | 325–378 |
| 17 | 敏感性分析：半参数视角 | 第 17 章 | 379–404 |
| 18 | 贝叶斯视角：评估对未观测数据假定的敏感性 | 第 18 章 | 405–434 |
| 19 | 结合多重填补的敏感性分析 | 第 19 章 | 435–470 |
| 20 | 敏感性分析：专家意见的提炼与使用 | 第 20 章 | 471–490 |
| 21 | 专题：导论与概述 | 第 21 章 | 493–498 |
| 22 | 临床试验中的缺失数据 | 第 22 章 | 499–524 |
| 23 | 抽样调查中的缺失数据 | 第 23 章 | 525–546 |
| 24 | 模型诊断 | 第 24 章 | 547–564 |

### 交互演示：24 章地图

```html
<div class="viz" data-viz id="viz-00-map">
  <div class="viz-head">
    <p class="viz-title">图 0.1　24 章与六个 Part 的地图</p>
    <p class="viz-sub">教学构造。每个方块是一章，数字为章号，颜色为 Part；横轴位置按印刷页起点。选择一个 Part 高亮其章节。</p>
  </div>
  <div class="viz-body">
    <div class="viz-controls">
      <div class="ctl">
        <label for="v00-part">Part</label>
        <select id="v00-part">
          <option value="all">全部</option>
          <option value="prelim">1 预备知识</option>
          <option value="likelihood">2 似然与贝叶斯</option>
          <option value="semiparam">3 半参数</option>
          <option value="mi">4 多重填补</option>
          <option value="sensitivity">5 敏感性分析</option>
          <option value="special">6 专题</option>
        </select>
      </div>
    </div>
    <div id="v00-map" style="display:flex;flex-direction:column;gap:8px;margin:10px 0"></div>
    <div class="viz-readout prose" id="v00-map-readout"></div>
    <div class="viz-legend">
      <span class="item"><span class="swatch" style="background:var(--series-1)"></span>Part 1</span>
      <span class="item"><span class="swatch" style="background:var(--series-2)"></span>Part 2</span>
      <span class="item"><span class="swatch" style="background:var(--series-3)"></span>Part 3</span>
      <span class="item"><span class="swatch" style="background:var(--series-4)"></span>Part 4</span>
      <span class="item"><span class="swatch" style="background:var(--series-5)"></span>Part 5</span>
      <span class="item"><span class="swatch" style="background:var(--series-6)"></span>Part 6</span>
    </div>
  </div>
</div>
<script>
(function () {
  function init() {
    var host = document.getElementById("v00-map");
    if (!host) return;
    var sel = document.getElementById("v00-part");
    var read = document.getElementById("v00-map-readout");
    var parts = {
      prelim: { label: "第 1 部分 预备知识", color: "var(--series-1)", from: 1, to: 2 },
      likelihood: { label: "第 2 部分 似然与贝叶斯", color: "var(--series-2)", from: 3, to: 6 },
      semiparam: { label: "第 3 部分 半参数", color: "var(--series-3)", from: 7, to: 10 },
      mi: { label: "第 4 部分 多重填补", color: "var(--series-4)", from: 11, to: 14 },
      sensitivity: { label: "第 5 部分 敏感性分析", color: "var(--series-5)", from: 15, to: 20 },
      special: { label: "第 6 部分 专题", color: "var(--series-6)", from: 21, to: 24 },
    };
    var ch = [
      [1,"导论与预备",3],[2,"方法史与 ad hoc",23],[3,"似然/贝叶斯概述",49],[4,"三大模型族",53],
      [5,"贝叶斯方法",91],[6,"联合建模",117],[7,"半参数概述",139],[8,"半参数视角",149],
      [9,"双重稳健",185],[10,"伪似然",213],[11,"MI 引言",235],[12,"MI 视角与历史",239],
      [13,"FCS",267],[14,"多水平 MI",295],[15,"敏感性概述",319],[16,"似然敏感性",325],
      [17,"半参数敏感性",379],[18,"贝叶斯敏感性",405],[19,"MI 敏感性",435],[20,"专家意见",471],
      [21,"专题概述",493],[22,"临床试验",499],[23,"抽样调查",525],[24,"模型诊断",547]
    ];
    function partOf(n) {
      for (var k in parts) if (n >= parts[k].from && n <= parts[k].to) return k;
      return "prelim";
    }
    function draw() {
      var pick = sel.value;
      host.innerHTML = "";
      for (var k in parts) {
        if (pick !== "all" && pick !== k) continue;
        var p = parts[k];
        var row = document.createElement("div");
        row.style.cssText = "display:flex;align-items:center;gap:8px;flex-wrap:wrap";
        var lab = document.createElement("div");
        lab.style.cssText = "width:190px;font-size:.78rem;color:var(--ink-2)";
        lab.textContent = p.label;
        row.appendChild(lab);
        for (var n = p.from; n <= p.to; n++) {
          var item = ch[n-1];
          var b = document.createElement("div");
          b.style.cssText = "flex:1 1 86px;min-width:86px;border:1px solid var(--line);border-left:4px solid "+p.color+
            ";border-radius:7px;padding:6px 7px;background:var(--surface-1)";
          b.innerHTML = "<div style='font-weight:700;font-size:.8rem'>第 "+item[0]+" 章</div>"+
            "<div style='font-size:.72rem;color:var(--ink-2);line-height:1.25'>"+item[1]+"</div>"+
            "<div style='font-size:.68rem;color:var(--ink-3);margin-top:2px'>印刷 "+item[2]+"</div>";
          row.appendChild(b);
        }
        host.appendChild(row);
      }
      if (pick === "all") {
        read.innerHTML = "全书 24 章、印刷 3–564 页。第 1–2 章建立缺失机制与老方法的边界；第 3–6 章用似然/贝叶斯语言统一处理；第 7–10 章转向半参数与权重；第 11–14 章是多重填补；第 15–20 章把不可检验的假定显式化；第 21–24 章落到临床试验、调查与诊断。";
      } else {
        var p = parts[pick];
        read.innerHTML = "<b>" + p.label + "</b>：第 " + p.from + "–" + p.to + " 章。读这一部分时先抓住它的“共同问题”，再看各章怎样用不同工具回答；不要一开始就纠缠记号差异。";
      }
    }
    sel.addEventListener("change", draw);
    draw();
  }
  (window.__viz = window.__viz || []).push(init);
})();
</script>
```

**这张图要看三件事**：

1. 六个 Part 的篇幅并不均衡：第 2 部分（4 章、约 84 页）与第 5 部分（6 章、约 172 页）最重；第 3、7、11、15、21 章是短概述。
2. 章号连续，但印刷页不是等距的：第 16 章（54 页）与第 3 章（4 页）体量差十倍。
3. 读的时候先定位「这一章属于哪个 Part、回答哪个共同问题」，再进入细节。

---

## 四条学习路径

### 交互演示：选一条路径

```html
<div class="viz" data-viz id="viz-00-paths">
  <div class="viz-head">
    <p class="viz-title">图 0.2　四条学习路径</p>
    <p class="viz-sub">教学构造。选择一条路径，看它包含哪些讲次、跳过哪些讲次。00 是所有路径的入口。</p>
  </div>
  <div class="viz-body">
    <div class="viz-controls">
      <div class="ctl">
        <label for="v00-path">路径</label>
        <select id="v00-path">
          <option value="full">完整路径（00–24）</option>
          <option value="mi">MI 主线</option>
          <option value="likelihood">似然/贝叶斯路径</option>
          <option value="applied">应用路径</option>
        </select>
      </div>
    </div>
    <div id="v00-path-map" style="display:flex;flex-wrap:wrap;gap:6px;margin:10px 0"></div>
    <div class="viz-readout prose" id="v00-path-readout"></div>
  </div>
</div>
<script>
(function () {
  function init() {
    var host = document.getElementById("v00-path-map");
    if (!host) return;
    var sel = document.getElementById("v00-path");
    var read = document.getElementById("v00-path-readout");
    var paths = {
      full: { label: "完整路径", list: Array.from({length:25}, function(_,i){return i;}), why: "按原书六个 Part 顺序读完全部 24 章。" },
      mi: { label: "MI 主线", list: [0,1,2,11,12,13,14,19,24], why: "只读与多重填补直接相关的部分：缺失机制、方法史、MI 引言与 Rubin 规则、FCS、多水平 MI、MI 下的敏感性分析，最后以模型诊断收口。" },
      likelihood: { label: "似然/贝叶斯路径", list: [0,1,2,3,4,5,6,15,16,18,24], why: "从缺失机制出发，走似然与贝叶斯路线：三大模型族、贝叶斯方法、联合建模、似然与贝叶斯敏感性分析。" },
      applied: { label: "应用路径", list: [0,1,2,12,13,14,22,23,24], why: "面向应用：缺失机制与方法史、MI 的 Rubin 规则与 FCS、多水平 MI，再读临床试验、抽样调查与模型诊断三个专题。" },
    };
    function draw() {
      var p = paths[sel.value];
      host.innerHTML = "";
      for (var i = 0; i < 25; i++) {
        var on = p.list.indexOf(i) >= 0;
        var b = document.createElement("div");
        b.textContent = (i < 10 ? "0" : "") + i;
        b.style.cssText = "padding:6px 9px;border-radius:7px;font-size:.8rem;border:1px solid var(--line);" +
          (on ? "background:var(--accent);color:#fff;border-color:var(--accent);font-weight:700" :
                "background:var(--surface-2);color:var(--ink-3);opacity:.55");
        host.appendChild(b);
      }
      var skipped = [];
      for (var j = 0; j < 25; j++) if (p.list.indexOf(j) < 0) skipped.push((j<10?"0":"")+j);
      read.innerHTML = "<b>" + p.label + "</b>（" + p.list.length + " 讲）：" + p.why +
        (skipped.length ? " 跳过的讲次：" + skipped.join("、") + "。" : " 不跳过任何讲次。") +
        " 路径只是建议；若某一讲正好是你需要的工具，直接插读即可。";
    }
    sel.addEventListener("change", draw);
    draw();
  }
  (window.__viz = window.__viz || []).push(init);
})();
</script>
```

---

## 页码系统

### 印刷页 = PDF 物理页 − 25

已核对：

| 锚点 | 印刷页 | PDF 物理页 |
|---|---|---|
| 第 1 章首页 | 3 | 28 |
| 第 2 章首页 | 23 | 48 |
| 第 3 章首页 | 49 | 74 |
| 第 15 章首页 | 319 | 344 |
| 第 21 章首页 | 493 | 518 |
| 第 24 章首页 | 547 | 572 |
| Part 1 分隔页 | 1 | 26 |
| Part 6 分隔页 | 491 | 516 |

### 译本页码标记

译本每个内容块带 `p.N` 锚点，**N 是 PDF 物理页**。译本元信息写的「原书第 350–403 页」也是物理页，对应第 16 章印刷 325–378。Part 分隔页的元信息给的是整个 Part 的物理页范围（如 Part 1 = 26–71），不是分隔页本身的页码。

### 39 个译本 HTML ≠ 24 章

| 类别 | 数量 | 文件 |
|---|---|---|
| 前置 | 8 | chapter01–08（封面、丛书页、出版书目、献词、目录、前言、编者、撰稿人） |
| Part 分隔页 | 6 | chapter09/12/17/22/27/34 |
| 正文 | 24 | chapter10、11、13–16、18–21、23–26、28–33、35–38 |
| 封底 | 1 | chapter39 |

「已译 n/n」只统计**已有块**，不等于整章覆盖。编著型手册的章节常有大段公式、表格或软件代码以图片形式存在；讲义仍逐节对照 PDF，缺页、缺公式、缺表记入 `progress.json`。

### 交互演示：译本文件定位器

```html
<div class="viz" data-viz id="viz-00-locator">
  <div class="viz-head">
    <p class="viz-title">图 0.3　39 个译本文件定位器</p>
    <p class="viz-sub">教学构造。拖动滑块或点击格子，查看每个译本 HTML 的真实内容；颜色区分前置、Part 分隔页、正文与封底。</p>
  </div>
  <div class="viz-body">
    <div class="viz-controls">
      <div class="ctl">
        <label for="v00-file">译本文件序号 <output id="v00-file-out">10</output></label>
        <input type="range" id="v00-file" min="1" max="39" step="1" value="10">
      </div>
    </div>
    <div id="v00-loc-grid" style="display:grid;grid-template-columns:repeat(13,1fr);gap:4px;margin:10px 0"></div>
    <div class="viz-readout prose" id="v00-loc-readout"></div>
    <div class="viz-legend">
      <span class="item"><span class="swatch" style="background:var(--ink-3)"></span>前置/封底</span>
      <span class="item"><span class="swatch" style="background:var(--series-4)"></span>Part 分隔页</span>
      <span class="item"><span class="swatch" style="background:var(--series-1)"></span>正文</span>
    </div>
  </div>
</div>
<script>
(function () {
  function init() {
    var grid = document.getElementById("v00-loc-grid");
    if (!grid) return;
    var slider = document.getElementById("v00-file");
    var out = document.getElementById("v00-file-out");
    var read = document.getElementById("v00-loc-readout");
    var files = [
      [1,"封面","front","—","—"],[2,"丛书页","front","—","—"],[3,"出版书目","front","—","—"],
      [4,"献词","front","—","—"],[5,"目录","front","—","—"],[6,"前言","front","—","—"],
      [7,"编者","front","—","—"],[8,"撰稿人","front","—","—"],
      [9,"Part 1 分隔页","part","1","—"],[10,"第 1 章 导论与预备","chapter","3","01"],
      [11,"第 2 章 方法史与 ad hoc","chapter","23","02"],[12,"Part 2 分隔页","part","47","—"],
      [13,"第 3 章 似然/贝叶斯概述","chapter","49","03"],[14,"第 4 章 三大模型族","chapter","53","04"],
      [15,"第 5 章 贝叶斯方法","chapter","91","05"],[16,"第 6 章 联合建模","chapter","117","06"],
      [17,"Part 3 分隔页","part","137","—"],[18,"第 7 章 半参数概述","chapter","139","07"],
      [19,"第 8 章 半参数视角","chapter","149","08"],[20,"第 9 章 双稳健","chapter","185","09"],
      [21,"第 10 章 伪似然","chapter","213","10"],[22,"Part 4 分隔页","part","233","—"],
      [23,"第 11 章 MI 引言","chapter","235","11"],[24,"第 12 章 MI 视角与历史","chapter","239","12"],
      [25,"第 13 章 FCS","chapter","267","13"],[26,"第 14 章 多水平 MI","chapter","295","14"],
      [27,"Part 5 分隔页","part","317","—"],[28,"第 15 章 敏感性概述","chapter","319","15"],
      [29,"第 16 章 似然敏感性","chapter","325","16"],[30,"第 17 章 半参数敏感性","chapter","379","17"],
      [31,"第 18 章 贝叶斯敏感性","chapter","405","18"],[32,"第 19 章 MI 敏感性","chapter","435","19"],
      [33,"第 20 章 专家意见","chapter","471","20"],[34,"Part 6 分隔页","part","491","—"],
      [35,"第 21 章 专题概述","chapter","493","21"],[36,"第 22 章 临床试验","chapter","499","22"],
      [37,"第 23 章 抽样调查","chapter","525","23"],[38,"第 24 章 模型诊断","chapter","547","24"],
      [39,"封底","front","—","—"]
    ];
    var color = { front: "var(--ink-3)", part: "var(--series-4)", chapter: "var(--series-1)" };
    function draw() {
      var idx = +slider.value;
      out.textContent = idx;
      grid.innerHTML = "";
      for (var i = 0; i < files.length; i++) {
        var f = files[i];
        var b = document.createElement("div");
        b.textContent = f[0];
        b.title = f[1];
        b.style.cssText = "text-align:center;padding:5px 0;border-radius:5px;font-size:.7rem;cursor:pointer;border:1px solid var(--line);" +
          "background:" + (color[f[2]] || "var(--ink-3)") + ";color:#fff;opacity:" + (f[0] === idx ? "1" : ".42") +
          (f[0] === idx ? ";outline:2px solid var(--ink);outline-offset:1px" : "");
        (function (n) { b.addEventListener("click", function () { slider.value = n; draw(); }); })(f[0]);
        grid.appendChild(b);
      }
      var f = files[idx - 1];
      var kind = f[2] === "chapter" ? "正文" : (f[2] === "part" ? "Part 分隔页" : "前置/封底");
      read.innerHTML = "<b>chapter" + (idx < 10 ? "0" : "") + idx + ".html</b>：" + f[1] +
        "；类型 " + kind + "；印刷页 " + f[3] +
        (f[4] !== "—" ? "；对应第 " + f[4] + " 讲。" : "；不单独成讲。") +
        " 记住：文件编号不是章号，正文只有 24 章。";
    }
    slider.addEventListener("input", draw);
    draw();
  }
  (window.__viz = window.__viz || []).push(init);
})();
</script>
```

---

## 每讲固定骨架

| 板块 | 作用 |
|---|---|
| 学习目标 | 8–12 条，动词开头，可检验 |
| 先修检查 | 前置概念 + 在第几讲；缺先修时给简短补充 |
| 按节讲解 | 按原书小节；公式给来源、符号、条件、失效情形 |
| 教学补充 | 原书没有的解释、跨章对照、统一符号 |
| 交互演示 | 2–3 张；每张对应一个「不动手就建立不了直觉」的概念 |
| 案例 | 用本章方法走一遍完整数据；教学构造要标注 |
| R 复算 | 实际运行输出原样贴入；未装包/未执行要说明 |
| 练习 | 10 道，答案折叠；至少一题问边界或反例 |
| 英汉术语 | 中文、English、说明 |
| 易错点 | 每条说清「错在哪、为什么、正确做法」 |
| 原书问题记录 | 译本缺页、公式乱码、数字可疑、前后不一致 |
| 复习清单 | 20–25 项可自检问题 |

**怎么读编著型手册**：每讲开头先看「本章作者与视角」（若有），再看「本章在 Part 中的位置」，最后进入公式。遇到与前一讲不同的记号，先在本讲开头找「记号对照」，不要硬套前一讲的符号。

---

## 数据、代码与图表政策

- **数据**：原书不附受试者级数据。教程模拟数据一律标「教学构造，非原书数据」；引用原书数字时注明印刷页。
- **代码**：能实跑的 R 代码放 `code/chapter-NN.R`，输出原样贴入。没有安装的包（`sandwich`、`survey`、`geepack`）用 base R 手写并标注。没有 Stata/SAS，相关命令只转录、不假装执行。
- **图表**：不复制原书图。每讲自绘 2–3 张交互图，标「原书图 X.Y 的重新绘制」或「教学构造」。图标题与副标题用纯文本（KaTeX 只在读数栏渲染），避免公式在 SVG 里排版错位。
- **进度**：只生成资料时 `status = material_ready`；`studied_on`、`mastery_evidence` 等用户实际作答后再填。

---

## 练习

<div class="exercise">
<div class="ex-num">练习 0.1　书的结构</div>
<p>不看笔记，写出六个 Part 的名称与各自包含的章号。哪两个 Part 篇幅最重？</p>
<details><summary>展开答案</summary>
<div><p>1 预备知识（1–2）；2 似然与贝叶斯（3–6）；3 半参数（7–10）；4 多重填补（11–14）；5 敏感性分析（15–20）；6 专题（21–24）。第 2 部分约 84 页、第 5 部分约 172 页，是最重的两个；第 4 部分虽只有 4 章，但第 12–14 章都是长章。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 0.2　页码换算</div>
<p>译本某块标 <code>p.344</code>，对应哪一印刷页？哪一章？若某章从印刷 435 开始，PDF 物理页是多少？</p>
<details><summary>展开答案</summary>
<div><p><code>p.344</code> 是 PDF 物理页，印刷页 = 344 − 25 = 319，是第 15 章首页。印刷 435 对应 PDF 435 + 25 = 460，是第 19 章首页。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 0.3　39 个文件</div>
<p>chapter17.html、chapter30.html、chapter39.html 各是什么？为什么不能按文件编号推章号？</p>
<details><summary>展开答案</summary>
<div><p>chapter17 是第 3 部分分隔页；chapter30 是第 17 章（敏感性分析的半参数视角）；chapter39 是封底。文件编号包含 8 个前置、6 个 Part 分隔页与 1 个封底，正文只占 24 个文件，且中间夹着分隔页，所以编号与章号不对应。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 0.4　三种数字</div>
<p>教程里的数字分哪三类？各举一个本讲出现的例子。</p>
<details><summary>展开答案</summary>
<div><p>原书数值（如第 16 章印刷 325–378 的页码范围，按 PDF 复核）；教学构造（图 0.1–0.3 的地图与路径，不是原书图）；教学补充（统一符号表、四条学习路径，原书没有）。模拟数据不可引用为证据。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 0.5　符号翻译</div>
<p>某章用 \(M\) 表示缺失指示，另一章用 \(R\)；某章用 \(Y_m\)，另一章用 \(Y_{mis}\)。本教程统一成什么？若原文公式写 \(P(M\mid Y_o,Y_m)\)，译成统一记号是什么？</p>
<details><summary>展开答案</summary>
<div><p>统一为 \(R\)（缺失指示）与 \(Y_{mis}\)（缺失部分）；观测部分 \(Y_{obs}\)。原文 \(P(M\mid Y_o,Y_m)\) 译成 \(P(R\mid Y_{obs},Y_{mis})\)。引用原文时保留原记号，但在本讲开头给出对照。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 0.6　路径选择</div>
<p>你主要做临床试验的缺失结局分析，已熟悉回归与生存分析，但没系统学过半参数理论。选哪条路径？还需要补读哪些讲？</p>
<details><summary>展开答案</summary>
<div><p>应用路径（00、01、02、12、13、14、22、23、24）最贴近；但临床试验章节（22）会用到敏感性分析与估计目标，建议补读 15、19；若遇到 IPW/双稳健，再补 8–9。不要因为「路径」跳过第 1–2 章的机制与方法史，它们是后面所有章的公共语言。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 0.7　为什么符号不统一</div>
<p>编著型手册为什么容易出现符号不统一？这对读者有什么实际影响？给出两条应对策略。</p>
<details><summary>展开答案</summary>
<div><p>各章作者不同、写作年代不同、所属子领域不同（似然、因果推断、调查抽样），同一概念会有不同记号与术语。实际影响是公式无法直接对比、跨章引用易误解。应对：① 用本讲统一符号表做翻译；② 每讲开头先读「本章记号与视角」，再进入公式；③ 把同一估计量在不同章的实现并列成表（教程的教学补充会做）。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 0.8　原书数值与教学构造</div>
<p>为什么教程要严格区分「原书数值」与「教学构造」？如果一张图标了「教学构造」，能不能用它支持「某方法在真实数据上有效」的结论？</p>
<details><summary>展开答案</summary>
<div><p>原书数值是作者根据真实研究或模拟报告的结果，教学构造是教程为了建立直觉而设定的数据/参数，二者证据等级不同。教学构造的图只能说明方法的逻辑或数量级，不能作为真实数据上有效性的证据；引用时必须回到原书页码或原始论文。这也是学术诚实的一部分。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 0.9　未装包怎么办</div>
<p>本讲说 `sandwich`、`survey`、`geepack` 未安装。若某章需要三明治方差，正确做法是什么？</p>
<details><summary>展开答案</summary>
<div><p>用 base R 手写三明治方差 \(A^{-1}B A^{-1}\)（或按该章公式实现），在代码与讲义中标注「教学实现，不是原书代码」；不要伪造 `sandwich` 的输出，也不要声称运行了未安装的包。若手写实现与书上的数值有差异，如实报告差异与可能原因。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 0.10　读一章的顺序</div>
<p>拿到第 16 章（54 页），你会按什么顺序读？为什么不能从第一个公式开始？</p>
<details><summary>展开答案</summary>
<div><p>先读章首摘要/引言，定位它属于第 5 部分、回答「似然视角下的敏感性分析」；再读小节标题与路线图，建立结构；然后读定义、主定理与例子；最后回看公式推导与软件细节。直接从第一个公式开始会失去「为什么需要这个公式」的线索，也容易把敏感性参数与估计目标混淆。</p></div>
</details>
</div>

---

## 英汉术语

| 中文 | English | 说明 |
|---|---|---|
| 缺失机制 | missingness mechanism | \(P(R\mid Y_{obs},Y_{mis})\) |
| 完全随机缺失 | missing completely at random (MCAR) | 缺失不依赖任何 \(Y\) |
| 随机缺失 | missing at random (MAR) | 缺失只依赖 \(Y_{obs}\) |
| 非随机缺失 | missing not at random (MNAR) | 缺失依赖 \(Y_{mis}\) |
| 可忽略性 | ignorability | MAR + 参数 distinctness |
| 缺失模式 | missingness pattern | 哪些变量在哪些行缺失 |
| 选择模型 | selection model | 联合分解为 \(f(Y)f(R\mid Y)\) |
| 模式混合模型 | pattern-mixture model | 按缺失模式分层建模 |
| 共享参数模型 | shared-parameter model | 用随机效应连接数据与缺失 |
| 完全记录分析 | complete-case analysis | 只分析完整行 |
| 可用记录分析 | available-case analysis | 每个变量用其可得值 |
| 逆概率加权 | inverse probability weighting (IPW) | 用 \(1/\pi_i\) 加权 |
| 双稳健 | doubly robust | 两个模型之一正确即相合 |
| 伪似然 | pseudo-likelihood | 用成对/低维似然替代全似然 |
| 多重填补 | multiple imputation (MI) | 抽 \(K\) 组缺失值并合并 |
| 完全条件设定 | fully conditional specification (FCS) | 逐变量条件模型 |
| Rubin 规则 | Rubin's rules | 合并点估计与方差 |
| 信息缺失比例 | fraction of missing information (FMI) | 缺失信息占比 |
| 敏感性分析 | sensitivity analysis | 改变缺失假定看结论 |
| 专家意见提炼 | expert elicitation | 把专家判断转成先验/参数 |
| 临床试验 | clinical trial | 第 22 章专题 |
| 抽样调查 | sample survey | 第 23 章专题 |
| 模型诊断 | model diagnostics | 第 24 章专题 |
| 估计目标 | estimand | 要估计的量 |
| 相合性 | consistency | 大样本收敛到真值 |
| 影响函数 | influence function | 渐近方差的工具 |

---

## 易错点

- **把文件编号当章号**：chapter17 是 Part 分隔页，不是第 17 章；正文只有 24 章。
- **把译本「已译 n/n」当整章覆盖**：它只统计已有块；公式、表格、代码可能缺失。
- **把译本「原书第 X–Y 页」当印刷页**：它是 PDF 物理页，要减 25。
- **把 Part 分隔页的页码范围当分隔页本身**：它给的是整个 Part 的范围。
- **假设全书符号统一**：编著型手册各章记号不同，必须逐讲对照。
- **把「可忽略性」等同于 MAR**：还需要参数 distinctness；不同章可能省略，读时要看清。
- **把教学构造当原书证据**：教学图只能建立直觉，不能支撑真实数据结论。
- **没装包却写「运行结果」**：必须手写并标注，或明确写「未执行」。
- **跳过第 1–2 章直接读 MI**：缺失机制与方法史是后面所有章的公共语言。
- **把敏感性分析当作「换一个模型再跑」**：它改变的是缺失假定，估计目标应保持不变。

---

## 原书问题记录

1. **译本 chapter30（第 17 章）标题未译**，仍作英文 “Chapter 17 Sensitivity Analysis: A Semi-Parametric Perspective”；本教程按 PDF 补译为「敏感性分析：半参数视角」。
2. **译本第 11 章标题只作「引言」**，未标明是「多重填补」的引言；本教程按 Part 4 与 PDF 补全为「多重填补：引言」。
3. **译本元信息把 PDF 物理页写成「原书第 X–Y 页」**，与纸书印刷页相差 25；本教程统一换算。
4. **Part 分隔页的元信息给的是整个 Part 的物理页范围**（如 Part 1 = 26–71），不是分隔页本身的页码；直接引用会误以为 Part 1 有 46 页。
5. **39 个 HTML 中有 8 个前置、6 个 Part 分隔页、1 个封底**，正文只占 24 个；按文件数推章数会多出 15。
6. **原书不附受试者级数据**；各章示例多引用已发表研究，教程无法逐例复现原始数据，只能复算公式或做教学模拟。
7. **各章软件不统一**：有的章给 R，有的给 SAS/Stata，有的只给公式；本机无 Stata/SAS，相关命令不假装执行。
8. **各章符号不统一**：\(R\) 与 \(M\)、\(Y_m\) 与 \(Y_{mis}\)、\(K\) 与 \(M\) 混用；本教程在第 00 讲统一，并在各讲开头注明本章记号。

---

## 复习清单

- [ ] 能说出这本书的定位：编著型手册、24 章、6 个 Part。
- [ ] 能列出六个 Part 的名称与章号范围。
- [ ] 能说出哪两个 Part 篇幅最重、哪几章是短概述。
- [ ] 能解释为什么同一缺失机制在不同章用不同语言表达。
- [ ] 能默写统一符号表的核心记号（\(Y_{obs},Y_{mis},R,\theta,\psi,\delta,\pi\)）。
- [ ] 能区分 MCAR、MAR、MNAR 与可忽略性。
- [ ] 能换算印刷页与 PDF 物理页（−25）。
- [ ] 能说明 39 个译本 HTML 的构成。
- [ ] 能解释「已译 n/n」的边界。
- [ ] 能说出四条学习路径及各自跳过的讲次。
- [ ] 能说出教程三类数字的区别。
- [ ] 能说出代码政策（R 优先、实跑、未装包手写、无 Stata/SAS）。
- [ ] 能说出每讲固定骨架的板块顺序。
- [ ] 能解释为什么不能从第一个公式开始读长章。
- [ ] 能说明编著型手册符号不统一的原因与应对。
- [ ] 能说出第 1–2 章在全书中的作用。
- [ ] 能说出第 11–14 章与第 15–20 章的关系。
- [ ] 能说出第 21–24 章三个专题的主题。
- [ ] 能解释教学构造为什么不能作为真实数据证据。
- [ ] 能说出三明治方差未装包时的正确做法。
- [ ] 能说出 `chapter17.html`、`chapter30.html`、`chapter39.html` 各是什么。
- [ ] 能说出 Part 分隔页元信息为什么容易误读。
- [ ] 能为自己的研究选一条路径并说明补读计划。

> **下一讲**：[缺失数据：导论与统计预备知识](01-missing-data-introduction.html) —— 从缺失机制的定义、缺失模式与可忽略性开始，建立全书共同的语言。
