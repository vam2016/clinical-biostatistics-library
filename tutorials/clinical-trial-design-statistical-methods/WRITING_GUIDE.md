# 逐章讲义写作规范（本教程内部共用）

> 每位写作者只负责一个 `src/NN-*.md` 源稿文件。写之前通读本文 + 你负责章节的**完整**原书整理 HTML。
> 本文件不是讲义内容，是格式契约；集成者（主 agent）负责 build、R 复现、验收、进度更新。

## 0. 硬约束（违反即返工）

- **本书是中文原著，不是译本**：正文全中文，不生成中英双语块，不把中文回译成英文做对照。术语表可附英文列。
- **绝不修改** `books/` 与 `pdf-pipeline/` 下任何文件（只读）。在本目录下你**只写两个文件**：`src/NN-*.md` 与 `code/chapter-NN.R`，不碰其它任何文件（尤其不要改 `build.py`、模板、CSS、JS、index、progress、README、chapters.json、SCAFFOLD）。
- **不沿用上一本英文书的进度/内容/数据/模拟设定**。本书 13 章、结构符号例子都不同，必须重读重写。
- **页码一律用印刷页**。PDF 物理页 = 印刷页 + 14（全书恒定）。原书整理 HTML 的 `pagemark p.N` 是 **PDF 物理页**，引用时换算：印刷页 = N − 14。
- 引用原书内容以你的章节 HTML 为准；**表格多为位图**，文本层可能无表内数字。若某表格数字看不到，不要编造：在「原书问题记录」里标「待核：需回 PDF 印刷页 X 看表」，讲义中用可手算的小例子替代，并标注「教学构造，非原书数据」。
- **关键公式/数字回查意识**：OCR 有错（绝对值 `\rangle`、分段函数变竖线、编号跳号等）。无法从 HTML 文本确认的公式，标注「待核：回 PDF 印刷页 X 核对」并按数学含义给出可用的正确形式；不要照抄乱码 LaTeX。

## 1. 三层阅读标记（贯穿全文）

用 `> **阅读层级**：...` 标注每个小节，或在每节开头一句话说明：

- **主线必读**：临床问题、符号、结论、怎么用、失效条件。所有读者都要读。
- **推导选读**：标 `教学补充推导（原书未展开）` 的推导块，想懂来龙去脉再读。
- **拓展选读**：更深的数学、边缘方法、背景。

同时区分四类措辞：**作者观点**（原书立场）、**领域共识**（教科书通识）、**教学补充**（教程加的推导/直觉/对比，原书没有）、**教学构造，非原书数据**（模拟/示例数据）。四者不要混。

## 2. 固定骨架（顺序不能变，标题用 `##` 以便进侧栏目录）

```
# 第 N 章　<原书标题>

> **一句话地图**：临床问题是什么 → 属于哪一期/哪个设计环节 → 需要哪些先修 → 本讲学到什么。

## 学习目标
（8–12 条，动词开头、可检验："写出…""解释…""判断…""手算…""复现…"）

## 先修检查
（3–6 个概念，注明在哪一讲；缺先修时给 5–15 行内联补课，不另开章）

---

## N.1 <第一节标题>
### N.1.1 <小节>
（按下面「五层法」写每个核心方法）

## N.2 ...
...

## 交互演示：图 N.1　<标题>
（或把图嵌在对应小节内，标题写「交互演示：图 N.x」；每讲 2–4 张）

## 案例
（原书案例并注印刷页，或明确标注「教学构造，非原书数据」的完整走查；扩写后建议 2 个案例：一个分类终点、一个连续/生存终点）

## 原书例题精讲
（挑 2–3 处原书正文里的例子，补完整计算与印刷页定位；原书若无编号例题，写「原书第 X 节例子」并说明页码）

## 练习
（12–20 道，折叠答案；扩写后至少 4 道推导、2 道反例/边界、2 道数值/代码）

## 英汉术语
（30–50 行表格）

## 易错点
（15–22 条）

## 原书问题记录
（表格：位置 / 现象 / 处理；公式 typo、符号冲突、图表错位、未声明假设；不确定的标「待核」）

## 复现记录
（写明本讲 R 脚本路径；具体数值/时间由集成者实际运行后填写——你写「集成者运行 code/chapter-NN.R 后补真实输出」，不要编造输出）

## 复习清单
（25–35 条 `- [ ]`）

## 延伸阅读
（原书参考文献中的经典条目 + 领域经典教材；注明「领域经典，不冒充原书内容」）

> **下一讲**：[…](下一个文件.html) —— 一句话衔接。
```

## 3. 每个核心方法的「五层法」

1. **临床问题 / 为什么需要**：这个设计环节遇到什么决策，为什么朴素做法不行。
2. **记号与假设**：逐个定义符号，列出成立条件（独立性、分布、单调性、无信息删失…）。
3. **推导**：从似然 / 后验 / 期望 / 方差 / 检验 / 决策出发推导。原书跳过的关键步骤，用 `> **教学补充推导（原书未展开）**：` 引出一个块补齐，标「推导选读」。
4. **可手算的小例子**：先用 2×2 表 / 单参数 / 极小样本建立直觉，再给一般公式。数字要能被读者用笔算复核。
5. **边界条件 / 失效模式 / 方法对比**：假设破了会怎样、与相邻方法比取舍（如 3+3 vs CRM、Simon vs 贝叶斯、Pocock vs OF）。

## 4. 公式约定

- 行内公式用 `$...$`；独立公式用 `$$...$$` 或 `\[...\]`（build.py 保护两种）。
- 原书有编号的公式沿用原编号（如 `(1.2)`、`(12.3)`）并注明印刷页；补充推导不占用原书编号。
- 可用宏：`\P \E \var \se \HR \Cov \Corr \dd \I \B \Lik`（app.js 已注册）。避免生僻宏。
- 公式里出现 `<` `>` 是安全的（build.py 会转义）；但**不要在公式里用未被 KaTeX 支持的命令**。
- 中文引号用「」；**JS/R 字符串里用英文引号**，别用中文引号导致语法错。

## 5. 交互图（每讲 2–4 张）

写在 ` ```html ` 围栏里，纯 HTML+JS，离线。用 `window.CTDSM`（`assets/ctdsm.js` 已加载）里的通用数值层与 `Chart` 类；**本书专属模型/算法自己在该图的 `<script>` 内从零写，不要引用不存在的函数**。

可用 `CTDSM` 导出：`lgamma lbeta dnorm pnorm qnorm dbeta pbeta qbeta mulberry32 rnorm rbinom mean sd fmt pct Chart niceTicks zCI coverageSim binomCI betaPosterior`。

`Chart` 用法（host 是容器 div 的 DOM 节点）：
```js
var chart = new C.Chart(host, {
  height: 320, xDomain:[0,1], yDomain:[0,1],
  xLabel:"x", yLabel:"f(x)", xTicks:5, yTicks:5,
  xFormat:function(v){return C.fmt(v,2);}, yFormat:function(v){return C.fmt(v,2);}
});
chart.setScales([0,1],[0,1]).axes();        // 必须先 setScales 再 axes()
chart.line([[x,y],...], {color:"var(--series-1)", width:2});
chart.area / chart.band / chart.dots / chart.step / chart.label(x,y,文字,{...})
  / chart.hline(y,{dash:"4 4",label:"..."}) / chart.vline(x,{...})
  / chart.rect(x,y,w,h,{...}) / chart.path("M...",{...});
```
主题色变量：`var(--series-1)` 蓝、`var(--series-2)` 橙、`var(--series-3)` 绿、`var(--accent)` 深赭红、`var(--ink-3)` 灰。

**每张图的结构模板**（照抄结构、改 id 避免全书重复，id 必须含章号，如 `c7-fig1`、`c7-n`）：
```html
<div class="viz" data-viz>
  <div class="viz-head">
    <p class="viz-title">图 N.1　标题</p>
    <p class="viz-sub">一句话说明观察什么；数据标「教学构造，非原书数据」或「据原书表 X（印刷页 Y）」。</p>
  </div>
  <div class="viz-body">
    <div class="viz-controls">
      <div class="ctl">
        <label for="c7-n">参数 <output id="c7-n-out">30</output></label>
        <input type="range" id="c7-n" min="10" max="100" step="5" value="30">
      </div>
    </div>
    <div id="c7-fig1"></div>
    <div class="viz-readout" id="c7-readout1"></div>
    <div class="viz-legend">…图例…</div>
  </div>
</div>
<script>
(function () {
  function init() {
    var host = document.getElementById("c7-fig1");
    if (!host || !window.CTDSM) return;
    var C = window.CTDSM;
    var inp = document.getElementById("c7-n"), out = document.getElementById("c7-readout1");
    function draw() {
      var n = +inp.value;
      document.getElementById("c7-n-out").textContent = n;
      var chart = new C.Chart(host, {/*...*/});
      chart.setScales([0,1],[0,1]).axes();
      // …用 C.qnorm / C.dbeta / 自写模型算点，画线…
      out.innerHTML = "<p><strong>读数</strong>随控件变化，含手算可验证的数字。可写 $...$ 公式。</p>";
    }
    inp.oninput = draw;
    draw();
  }
  (window.__viz = window.__viz || []).push(init);
})();
</script>
```

图后写 **先预测 → 再操作 → 最后解释** 三步引导。每张图都要能用手算小例子验证读数。读数栏必须随控件变化（不能是静态文字）。

## 6. 练习（12–20 道）

每题用这个结构（答案默认折叠）：
```html
<div class="exercise">
<div class="ex-num">练习 N.1　标题</div>
<p>题干…</p>
<details><summary>展开答案</summary>
<div><p>答案与解释…</p></div>
</details>
</div>
```
覆盖要求：**≥2 道推导题、≥1 道反例/边界题、≥1 道数值/代码题**，其余为概念/辨析/设计判断题。答案里把成立条件、失效情形讲清。

## 7. 案例

用本讲方法完整走一遍：给数据（标注来源）、列 2×2 表或小样本、逐步算、给结论、说边界。原书案例注印刷页；自拟数据必须写「教学构造，非原书数据」，**不可当作原书证据**。

## 8. R 脚本 + 复现记录（写作者两个文件都写）

你还要写 `code/chapter-NN.R`。要求：

- **只用 R 基础包**（`stats`、`utils` 等随 R 自带），不要 `library(ggplot2)` 等需额外安装的包，保证集成者能直接 `Rscript` 跑通。
- 脚本开头打印版本：`cat("R:", R.version.string, "\n")`，设固定种子 `set.seed(...)`。
- **真实复算**你讲义里的手算示例 / 交互图背后的公式 / 模拟：把关键数字用 `cat` 打印出来。模拟若跑蒙特卡洛，次数取 2000–20000，单脚本运行时间控制在几秒内。
- 脚本末尾 `cat("完成。\n")`。注释用中文，字符串用英文引号。
- 脚本**不要读取本目录之外的文件**，数据若要用就在脚本内联构造（并注释「教学构造」）。

源稿「复现记录」写：
```
- 环境：R 4.6.0（以集成者实际运行为准）。
- 脚本：`code/chapter-NN.R`，固定种子 …；只用 R 基础包。
- 复算内容：…（对应讲义哪几个数/哪张图）。
- 真实输出与运行时间：由集成者实际运行本脚本后，把终端输出原样贴入此处（写作者不预填数字）。
- 未执行：无 / 说明。
```
集成者会逐个 `Rscript` 真跑，并把真实输出回填进各讲源稿。你只需保证讲义里引用的手算数字与脚本计算口径一致。

## 9. 下一讲链接表

| 你写的讲 | 下一讲文件 |
|---|---|
| 01 | 02-bayesian-methods.html |
| 02 | 03-generalized-linear-models.html |
| 03 | 04-survival-analysis.html |
| 04 | 05-clinical-trial-concepts.html |
| 05 | 06-adaptive-randomization.html |
| 06 | 07-phase1-dose-finding.html |
| 07 | 08-delayed-toxicity.html |
| 08 | 09-drug-combination.html |
| 09 | 10-phase2-design.html |
| 10 | 11-phase3-design.html |
| 11 | 12-group-sequential.html |
| 12 | 13-adaptive-design.html |
| 13 | 无（写「全书完」，回 `index.html`） |

## 10. 自检（交付前逐条打勾）

- [ ] 标题是 `# 第 N 章　<原书标题>`；有「一句话地图」。
- [ ] 学习目标 8–12 条动词句；先修检查带内联补课；三层阅读标记出现。
- [ ] 每个核心方法都有五层（为什么/记号假设/推导/手算例/边界对比）；补充推导标「教学补充推导（原书未展开）」。
- [ ] 2–4 张交互图，id 带章号、读数随控件变、图后有预测/操作/解释。
- [ ] 案例注来源；12–20 道折叠答案练习（含推导/反例/数值题）。
- [ ] 英汉术语 30–50 行、易错点 15–22 条、原书问题记录表、复现记录、复习清单 25–35 条、延伸阅读。
- [ ] 扩写后正文中文字数（去代码块）不少于 9000 字；不能靠重复/灌水凑数。
- [ ] 页码都是印刷页；未核实的表格/公式标「待核」；没有编造原书数字。
- [ ] 四类措辞（作者观点/领域共识/教学补充/教学构造）分明；中文单语，无中英对照块。
- [ ] 无字面 `**` 漏在正文（正文用 `**…**` 加粗由 build.py 处理，HTML 块内用 `<strong>`）；JS 字符串只用英文引号。
