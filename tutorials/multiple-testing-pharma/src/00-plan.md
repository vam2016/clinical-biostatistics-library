# 学习规划与工作流

> 这一讲不讲具体检验程序，而是把整本书的位置、写法与这套教程的用法讲清楚。**先读这一页，再决定从哪一章开始。**
>
> 本书是编著，不是专著：七章由二十位作者分别撰写，记号与立场并不统一。教程会逐章标注作者，并把「某一章的建议」与「全书共识」分开。

## 这本书是什么

《Multiple Testing Problems in Pharmaceutical Statistics》由 Alex Dmitrienko（礼来）、Ajit C. Tamhane（西北大学）、Frank Bretz（诺华／汉诺威医学院）合编，Chapman & Hall/CRC 2010 年出版，属该社的 Biostatistics Series（丛书主编 Shein-Chung Chow）。

全书 **301 页 PDF**，正文 **7 章**，印刷页 1–264；其后是 25 页参考文献（印刷页 265–289）。二十位作者来自制药工业界、学术界与监管机构（FDA、NIH），其中包括三位编者与十七位合著者。内容覆盖临床前研究与临床试验，重点在临床试验；第 2 章的方法与第 3 章的剂量-反应问题对临床前研究同样适用。

| 部分 | 章 | 印刷页 | 主题 |
|---|---|---|---|
| 前置 | — | i–xvi | 封面、丛书页、目录、前言、贡献者名单 |
| 正文 | 1–7 | 1–264 | 监管问题清单 → 方法核心 → 五类专题 |
| 后置 | — | 265–289 | Bibliography（不单独成讲） |

### 七章速览

| 章 | 作者 | 印刷页 | 页数 | 一句话 |
|---|---|---|---|---|
| 1 | Mohammad Huque、Joachim Röhmel | 1–33 | 33 | 监管者眼中的九类多重性问题：从临床 win 标准到安全性终点 |
| 2 | Dmitrienko、Bretz、Westfall、Troendle、Wiens、Tamhane、Hsu | 35–98 | 64 | 误差率、闭检验与划分原则，以及三大类检验程序 |
| 3 | Frank Bretz、Ajit C. Tamhane、José Pinheiro | 99–130 | 32 | 剂量-反应：趋势检验、MED/MAXSD 估计、MCP-Mod |
| 4 | Ajit C. Tamhane、Alex Dmitrienko | 131–164 | 34 | 多终点：至少一个、全部、优效-非劣效四类推断目标 |
| 5 | Alex Dmitrienko、Ajit C. Tamhane | 165–191 | 27 | 门控：串联、并联、树结构，层级假设的 FWER 控制 |
| 6 | Willi Maurer、Michael Branson、Martin Posch | 193–237 | 45 | 自适应设计：组合检验、条件错误率、治疗与亚组选择 |
| 7 | Jason C. Hsu 等 8 人 | 239–264 | 26 | 微阵列：基因与亚组两重多重性、置换检验的陷阱 |

章节长短悬殊：最短的第 7 章 26 页，最长的第 2 章 64 页。**长章在同一讲内分学习单元，不拆成多个 HTML。**

### 这本书的定位：操作手册，不是论战书

项目里已经做完的 Senn《Statistical Issues in Drug Development》第 10 章也叫「多重性」，但两本书问的不是同一个问题：

| | Senn 第 10 章 | 本书 |
|---|---|---|
| 核心问题 | 多重性到底**该不该**调整 | 如果决定调整，**怎么**调整 |
| 写法 | 论战式：逐条拆解十六种流行说法 | 手册式：定义、程序、条件、案例、软件 |
| 对 Bonferroni 的态度 | 批评其保守与「一刀切」 | 把它当作基准与教学起点 |
| 读后能做什么 | 判断一个调整方案是否站得住 | 写出并实现一个调整方案 |

**两本书要分开读。** Senn 教你怀疑「所有多重性问题都有统一答案」；本书教你在一组具体假设下把 FWER 或 FDR 控制住。教程在重叠处会交叉引用 Senn 第 10 讲，但**不重复推导**，只指出两边的差异。

### 三个「不要」

1. **不要把某一章的建议当成全书共识。** 第 1 章是监管视角，第 2 章是方法核心，第 3–7 章各管一类专题；不同章的作者对同一程序的适用条件可能有不同侧重。
2. **不要把 2010 年的监管立场当成现行要求。** 本书出版已十余年，监管指南与估计目标框架都有更新。教程涉及现行监管要求时会注明，并以官方一手资料为准；未核验的地方会如实说「未核验」。
3. **不要把交互图里的模拟数字当成原书数据。** 原书只在少数章节给了完整算例；其余数字是教程按书中情景构造的，标为「教学构造」。

## 三条学习路径

### 路径 A：完整路径（推荐）

按原书顺序，**00 → 1 → 2 → 3 → 4 → 5 → 6 → 7**。

第 1 章先给问题清单：监管者到底在哪些地方遇到多重性？这些问题是后面六章的存在理由。第 2 章给语言：误差率、闭检验、划分、调整 p 值、同时置信区间。第 3–5 章是三类最常用的应用：剂量-反应、多终点、门控。第 6–7 章把同一套思想推到自适应设计与组学。

**第 2 章是全书枢纽。** 64 页，从定义一路推到重抽样；教程会拆成若干学习单元（2.1–2.4 概念、2.5–2.6 p 值程序、2.7 参数法、2.8 重抽样、2.9 软件），每单元一个可独立验收的目标。

### 路径 B：最小可用（约三周）

目标：能在方案讨论里写出一个站得住的多重性控制方案，并解释它控制了哪个误差率。

**00 → 1 → 2（2.1–2.6）→ 4 → 5**，其余当查阅。

这条路径覆盖：监管问题清单（1）、误差率与闭检验（2.1–2.4）、Bonferroni/Holm/固定序列/fallback/Hochberg（2.5–2.6）、多终点的四类推断目标（4）、门控的三种结构（5）。**这几块是方案里最常出现的组合**。第 2 章的参数法与重抽样（2.7–2.8）可以第二遍再读。

### 路径 C：方法学深入

目标：理解程序为什么能控制误差率，而不只是会调用函数。

**00 → 2 → 4 → 5 → 6 → 3 → 7**。

先读闭检验与划分原则（2.3），再看它们如何在多终点（4）、门控（5）、自适应设计（6）中变形；最后读剂量-反应（3）与微阵列（7）这两个专门领域。第 3 章的 MCP-Mod 与第 7 章的置换检验都要用到第 2 章的多元分布与重抽样工具，放在后面读更顺。

### 按工作场景查阅

| 你手头的问题 | 先读 |
|---|---|
| 方案要写多个主要终点、共同主要终点、次级终点 | 第 1 章 1.2.1–1.2.4；第 4 章；第 5 章 |
| 剂量探索：找最低有效剂量或最大安全剂量 | 第 3 章 |
| 期中分析、样本量重估、治疗或亚组选择 | 第 6 章 |
| 生物标志物、基因表达、亚组发现 | 第 7 章 |
| 监管沟通：标签、win 标准、安全性终点 | 第 1 章 |
| 要自己实现一个调整程序 | 第 2 章 2.4–2.8 |

## 每讲的结构

每一讲遵循同一骨架：

| 部分 | 内容 | 用法 |
|---|---|---|
| **学习目标** | 学完能做什么，动词开头、可检验 | 先读，带着问题往下看 |
| **先修检查** | 需要的前置概念，注明在第几讲 | 有不懂的先补，不硬读 |
| **按节讲解** | 对应原书各节，讲清「为什么」 | 主体，配合原书阅读 |
| **交互演示** | 可操作的图，先预测再动手 | 建立不动手就得不到的直觉 |
| **案例** | 用原书示例或明确标注的教学构造走一遍 | 跟着算 |
| **练习** | 8–10 题，答案折叠 | 先独立作答，再展开 |
| **英汉术语** | 中英对照 | 读英文文献、写方案时查 |
| **易错点** | 每条说清错在哪、为什么错 | 复习时优先看 |
| **原书问题记录** | 发现的印刷错误、内部不一致 | 如实记录，不替原书修正 |
| **复习清单** | 20–25 条自检问题 | 能全部回答才算掌握 |

## 交互图怎么用

这套教程的交互图不是装饰，每一个都对应一个**需要动手才能建立直觉**的概念。用法固定三步：

1. **先预测**：看到图和控件，先想「如果我把这个参数调大，结果会往哪走」。
2. **再操作**：拖动滑块或切换选项，观察变化。
3. **后解释**：用文字说出为什么。说不出来，回去读对应的讲解。

本书的图会反复出现在三个地方：

- **误差率随检验数增长**（第 2 章）：不调整的 FWER 为什么迅速逼近 1；
- **程序之间的效能差**（第 2、4、5 章）：Holm 比 Bonferroni 多检出多少，门控比全局 Bonferroni 多保留多少；
- **自适应设计的选择偏差**（第 6 章）：期中选了「最好的治疗」之后，同一个数据还能不能做确证性检验。

**这些图要观察的不是曲线形状，是「控制住误差率的代价」与「相关结构带来的余地」。**

### 图 0.1　多重性从哪里来

```html
<div class="viz" data-viz id="viz-00-fwer">
  <div class="viz-head">
    <p class="viz-title">图 0.1　多重性从哪里来</p>
    <p class="viz-sub">拖动检验数 m、显著性水平 α 与检验间相关系数 ρ，观察「不调整」的 FWER 如何离开 α，以及 Bonferroni 上界为什么总在 α 以上。曲线由一维积分实时计算；<strong>教学构造，非原书数据</strong>。</p>
  </div>
  <div class="viz-body">
    <div class="viz-controls">
      <div class="ctl">
        <label for="v0-m">检验数 m <output id="v0-m-out">10</output></label>
        <input type="range" id="v0-m" min="1" max="100" step="1" value="10">
      </div>
      <div class="ctl">
        <label for="v0-alpha">显著性水平 α <output id="v0-alpha-out">0.050</output></label>
        <input type="range" id="v0-alpha" min="0.005" max="0.1" step="0.005" value="0.05">
      </div>
      <div class="ctl">
        <label for="v0-rho">相关系数 ρ <output id="v0-rho-out">0.00</output></label>
        <input type="range" id="v0-rho" min="0" max="0.95" step="0.05" value="0">
      </div>
    </div>
    <div id="v0-fig"></div>
    <div class="viz-readout prose" id="v0-readout"></div>
    <div class="viz-legend">
      <span class="item"><span class="swatch" style="background:var(--series-2)"></span>不调整（当前 ρ）</span>
      <span class="item"><span class="swatch" style="background:var(--series-2);opacity:.45"></span>不调整（独立，ρ=0）</span>
      <span class="item"><span class="swatch" style="background:var(--series-1)"></span>Bonferroni 上界</span>
      <span class="item"><span class="swatch" style="background:var(--line-strong)"></span>目标 α</span>
    </div>
  </div>
</div>
<script>
(function () {
  function init() {
    var host = document.getElementById("v0-fig");
    if (!host || !window.MTest) return;
    var T = window.MTest;
    var mEl = document.getElementById("v0-m");
    var aEl = document.getElementById("v0-alpha");
    var rEl = document.getElementById("v0-rho");
    var mOut = document.getElementById("v0-m-out");
    var aOut = document.getElementById("v0-alpha-out");
    var rOut = document.getElementById("v0-rho-out");
    var read = document.getElementById("v0-readout");

    function draw() {
      var m = +mEl.value, alpha = +aEl.value, rho = +rEl.value;
      mOut.textContent = m;
      aOut.textContent = alpha.toFixed(3);
      rOut.textContent = rho.toFixed(2);

      var xs = [], raw = [], indep = [], bonf = [];
      for (var k = 1; k <= 100; k++) {
        xs.push(k);
        raw.push([k, T.fwerEquicorr(k, alpha, rho, 2)]);
        indep.push([k, T.fwerIndependent(k, alpha)]);
        bonf.push([k, T.fwerBonferroni(k, alpha)]);
      }

      var c = new T.Chart(host, {
        height: 330,
        xLabel: "检验数 m",
        yLabel: "FWER",
        xDomain: [1, 100],
        yDomain: [0, 1],
        xTicks: 6,
        yTicks: 5,
        xFormat: function (v) { return v.toFixed(0); },
        yFormat: function (v) { return v.toFixed(1); },
      });
      c.setScales([1, 100], [0, 1]).axes();
      c.hline(alpha, { color: "var(--line-strong)", dash: "5 4", label: "α = " + alpha.toFixed(3) });
      c.line(indep, { color: "var(--series-2)", width: 1.6, dash: "6 4", opacity: 0.45 });
      c.line(bonf, { color: "var(--series-1)", width: 2.2 });
      c.line(raw, { color: "var(--series-2)", width: 2.6 });
      c.vline(m, { color: "var(--ink-3)", dash: "3 3" });
      c.dots([[m, T.fwerEquicorr(m, alpha, rho, 2)]], { color: "var(--series-2)", r: 4.5 });

      var fw = T.fwerEquicorr(m, alpha, rho, 2);
      var msg = "m = <b>" + m + "</b>、α = <b>" + alpha.toFixed(3) + "</b>、ρ = <b>" + rho.toFixed(2) + "</b>：";
      msg += "不调整的 FWER ≈ <b>" + fw.toFixed(4) + "</b>，";
      msg += "Bonferroni 上界 = <b>" + T.fwerBonferroni(m, alpha).toFixed(4) + "</b>，";
      msg += "单检验阈值 = <b>" + T.bonferroniThreshold(m, alpha).toFixed(5) + "</b>。";
      msg += "<br>期望假阳性数 mα = <b>" + T.expectedFalseRejections(m, alpha).toFixed(2) + "</b>。";
      if (rho > 0) {
        msg += "<br>ρ 从 0 升到 " + rho.toFixed(2) + " 后，不调整的 FWER 从 <b>" +
          T.fwerIndependent(m, alpha).toFixed(4) + "</b> 降到 <b>" + fw.toFixed(4) +
          "</b>：相关越强，多重性惩罚越小。";
      }
      read.innerHTML = msg;
    }

    mEl.addEventListener("input", draw);
    aEl.addEventListener("input", draw);
    rEl.addEventListener("input", draw);
    document.getElementById("viz-00-fwer").__redraw = draw;
    draw();
  }
  (window.__viz = window.__viz || []).push(init);
})();
</script>
```

**这张图要看三件事**：

1. **橙线离开 α 的速度**：$m=10$ 时 FWER 已经是 $1-0.95^{10}=0.4013$；$m=50$ 时 $0.9231$；$m=100$ 时 $0.9941$。**不调整不是「稍微松一点」，而是几乎必然出现至少一个假阳性。**
2. **蓝线是上界，不是精确值**：Bonferroni 的 $m\alpha$ 在 $m\alpha<1$ 时高于真实 FWER（独立时），$m\alpha\ge1$ 后被截到 1。**上界饱和不等于程序失效**——Bonferroni 仍把每个检验放在 $\alpha/m$，真实 FWER 约为 $1-(1-\alpha/m)^m$；饱和只说明这个不等式不再提供有用信息。这正是第 2 章要讲「Bonferroni 何时保守、何时失去分辨力」的起点。
3. **拖动 ρ**：当 $\rho\to1$，橙线回落到 α。$m=10$、$\alpha=0.05$、$\rho=0.99$ 时 FWER 约为 $0.0700$，已经接近单次检验。**相关结构是多重性问题的另一半**——只看检验数会高估惩罚。

## 关于公式

公式用 LaTeX 写在 `$...$` / `$$...$$` 里，由 KaTeX 在浏览器离线渲染。编号尽量沿用原书（如式 2.1、式 4.3），方便对照。

本书是编著，**各章记号不统一**：同一个符号在不同章可能指不同对象。教程的处理是：

- 每讲开头给一张「本讲记号表」，只在本讲内有效；
- 跨章比较时，重复写出定义，不假设读者记得上一章的约定；
- 公式给出来源、符号、成立条件与失效情形，不只给结果。

三个贯穿全书的定义先放在这里，后面每章会重新给出并加条件：

- **FWER**（familywise error rate）：$\mathrm{FWER}=\mathrm{P}(V\ge 1)$，$V$ 是被错误拒绝的真实原假设个数。
- **gFWER**（generalized FWER）：$\mathrm{P}(V\ge k)$，允许最多 $k-1$ 个假阳性。
- **FDR**（false discovery rate）：$\mathrm{FDR}=\mathrm{E}[V/R\mid R>0]\,\mathrm{P}(R>0)$，$R$ 是总拒绝数。

**这三个量回答的是不同的问题。** 控制了 FWER 就一定控制 FDR，因为 $V/R\le V$（约定 $R=0$ 时 $V/R=0$），所以 $\mathrm{FDR}\le\mathrm{FWER}$；反过来不成立——控制了 FDR 不保证 FWER。第 2 章会把它们放在同一张表里比较，并说明各自需要的假设。

## 关于代码

原书在第 2、4、5、7 章设有软件实现小节，SAS 与 R 都有示例；其余章节以方法为主。前言给出的书籍网站是 `http://www.multxpert.com`（2010 年印刷；教程**未核验**其现行可用性）。教程的处理原则：

- **只用 R**，不抄 SAS。原书的 SAS 代码只在需要对照输出时提及；
- **每一讲配 R 复算脚本**，放在 `code/chapter-NN.R`，用来把该讲的例子跑成数字；
- **凡依赖未安装包的，要么装、要么手写实现并注明**。本机 R 4.6.0 的安装情况见 `README.md` 的「环境」一节；
- **绝不伪造输出**。讲义里写的每个数字，要么来自实际运行，要么明确标注为书中报告值；
- 原书没有受试者级数据，**所有模拟数据都标「教学构造」**，并写清生成参数。

与本书相关、当前未安装的包：`multcomp`（第 2、4 章）、`gMCP`（第 5 章）、`mutoss`（第 2 章）、`coin`（第 7 章）、`DoseFinding` / `MCPMod`（第 3 章）。`mvtnorm` 已安装。**装不上就手写**：Holm、Hochberg、固定序列、闭检验、门控的图算法都不长，手写反而更容易看清每一步。

## 学习产出与进度

建议每讲学完后写一份简短笔记：

1. 这一讲解决的**临床或监管问题**是什么；
2. 它控制的**误差率**是哪一个，在什么假设下成立；
3. 程序的**代价**（效能损失、样本量、假设条件）；
4. 练习题中**做错**的题及原因。

第 2、3 点是本书特有的——**它是一本操作手册，读完后要能说出「这个方法在什么条件下可以用、什么时候会失效」**。

进度状态分五档：

| 状态 | 含义 |
|---|---|
| `not_started` | 未开始 |
| `material_ready` | 资料已就绪，尚未学习 |
| `in_progress` | 学习中 |
| `review_needed` | 需要复习 |
| `mastered` | 已掌握（有作答或应用证据） |

**生成资料本身不代表掌握。** 只有你实际作答、应用或讨论之后，状态才会从 `material_ready` 往上走。

## 建议的学习节奏

全书 7 章，按每讲 3–6 小时（含练习）估算，完整学习约需 **35–55 小时**。

- **每周 1 讲**：约 2 个月，适合工作之余系统学习；
- **每周 2 讲**：约 1 个月，适合有项目驱动时；
- **只读路径 B（五讲）**：约 18–25 小时，三周可以读完。

页数不等于难度。第 1 章 33 页但问题密集，建议分两次读；第 2 章 64 页是全书最难，至少分三次；第 5 章 27 页但图算法需要动手画；第 6 章 45 页的案例研究（治疗选择、亚组选择）建议配合 R 复算。

## 这套教程是怎么做出来的

为了让内容可核查，说明制作流程：

1. **章节映射**：中文译本有 9 个 HTML 文件，但**只有 7 章正文**。`chapter01` 是封面、丛书页、目录、前言与贡献者名单；`chapter02`–`chapter08` 是第 1–7 章；`chapter09` 是参考文献。**HTML 文件编号不是章号。**
2. **页码核对**：对 PDF 全 301 页逐页取页眉／页脚的首个纯数字行，计算 `offset = PDF 页 − 印刷页`；偏移在章界处跳变、章内恒定，从 +15 逐章递减到 +12。再逐章读章首页核对章号与标题。**所有引用一律用印刷页码。**
3. **中英对照**：以中文译本为底本，遇歧义回查英文原文；公式、表格、图注回查 PDF。
4. **数值核对**：原书给出的例子逐位复算；原书没有数据的论证，构造教学数据并标注。
5. **代码**：R 脚本实际运行，输出原样贴；交互图在浏览器内用 JavaScript 实时计算，并用可手算的小例子验证。

**页码偏移表**（查 PDF 时按章取偏移）：

| 章 | 印刷页 | PDF 页 | 偏移 |
|---|---|---|---|
| 1 | 1–33 | 16–48 | +15 |
| 2 | 35–98 | 49–112 | +14 |
| 3 | 99–130 | 113–144 | +14 |
| 4 | 131–164 | 145–178 | +14 |
| 5 | 165–191 | 179–205 | +14 |
| 6 | 193–237 | 206–250 | +13 |
| 7 | 239–264 | 251–276 | +12 |
| Bibliography | 265–289 | 277–301 | +12 |

章首页的印刷页码在页脚（例如第 1 章 pdf 16 的页脚是 1），可直接核对；上面的自动扫描只取页首数字，所以另做了逐章页脚核对。

### 已核实的译本问题

译本每个文件顶部标注的「原书第 A–B 页」以及标题后缀 `p.N` 都是 **PDF 物理页，不是印刷页**。例如 `chapter08.html` 标「原书第 251–276 页」，而第 7 章的印刷页是 239–264。教程一律用印刷页；这条已记入 `README.md` 的「原书问题记录」。

### 已知的原书问题

教程遇到原书内部不一致时，**如实记录、不替原书修正**，记在对应讲次的「原书问题记录」里，并汇总到 `README.md`。目前只有译本元信息这一条；正文问题从第 1 讲开始逐步积累。

## 开工前自检

<div class="check">
<div class="check-q"><span class="label">自检 1</span>这本书和 Senn 第 10 章都讲多重性，为什么还要再读一本？</div>
<div class="check-a"><details><summary>展开答案</summary>
<div><p>Senn 第 10 章问的是「多重性到底该不该调整」，是论战；本书问的是「如果调整，怎么调整」，是操作手册。前者帮你判断一个方案是否站得住，后者帮你写出并实现一个方案。两本书的结论不冲突，但**不能互相替代**：只读 Senn 会不知道具体程序怎么算，只读本书会不知道这些程序为什么会被批评。</p></div>
</details></div>
</div>

<div class="check">
<div class="check-q"><span class="label">自检 2</span>为什么第 1 章要放在方法之前读？</div>
<div class="check-a"><details><summary>展开答案</summary>
<div><p>第 1 章给的是**问题清单**：临床 win 标准、共同主要终点、次级终点、剂量-对照、亚组、复方、三臂试验、安全性终点。第 2 章的程序是这些问题的答案；不知道问题长什么样，程序就只是一堆公式。而且第 1 章来自监管视角，它决定了后面哪些程序在申报场景里真的会被接受。</p></div>
</details></div>
</div>

<div class="check">
<div class="check-q"><span class="label">自检 3</span>第 2 章为什么必须分学习单元，不能压缩成一讲？</div>
<div class="check-a"><details><summary>展开答案</summary>
<div><p>64 页里有四条独立的逻辑链：误差率定义（2.2）→ 检验原则（2.3）→ 调整 p 值与同时置信区间（2.4）→ 具体程序（2.5–2.8）。前一条是后一条的前提；跳过 2.3 的闭检验，就看不懂 2.6 的 Holm 与 Hochberg 为什么是闭检验的特例。教程会按这四条链拆单元，每单元单独验收。</p></div>
</details></div>
</div>

## 开始学习

准备好了就从[第 1 讲：监管视角](01-regulatory-perspective.html)开始。

如果你只想先判断这本书合不合胃口，可以读第 1 章的 1.2 节（九类多重性问题）与 1.3 节（减少多重性的两条路：层级检验与复合终点），再跳到[第 2 讲：方法论](02-methodology.html)的 2.3 节（闭检验）——那是全书技术内容最集中的地方。

> **下一讲**：[第 1 章　临床试验中的多重性问题：监管视角](01-regulatory-perspective.html) —— 监管者到底在哪些地方遇到多重性，以及为什么「临床 win 标准」不是一个纯粹的统计问题。
