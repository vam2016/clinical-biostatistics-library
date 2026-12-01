# 第 21 章　专题：导论与概述

> **本章作者**：Geert Molenberghs（Universiteit Hasselt & KU Leuven，比利时）。原书第 21 章，印刷页 493–498（正文 493–496，参考文献 496–497，498 为空白页），译本 `chapter35.html`（43 块、26/26 已译；译本页眉写的是 PDF 物理页 518–523，换算见 README）。
>
> **本章很短，但位置重要**：它是第六部分的总纲，用六页把三个专题（临床试验、抽样调查、模型诊断）钉在前五部分的坐标上。原书**没有编号公式、没有表格、没有数据集**，也没有任何软件示例。所以本讲的两条主线是：(1) 把全书的论证链重新串一遍，看清「不可验证假定」为什么必然引出这三个专题；(2) 用三组教学构造把 21.2–21.4 的论断变成可复算的数字——因为原书这里只有断言，没有数字。

## 学习目标

读完这一讲，你应该能够：
1. 复述全书六个 Part 的组织逻辑，并说明为什么 Part II（似然/贝叶斯）与 Part III（半参数）在 Part V（敏感性分析）中各有一个专章；
2. 用一句话说明「不可验证假定」如何同时制造了实质挑战与方法论挑战，并据此解释为什么 Part VI 挑的是临床试验、抽样调查、模型诊断；
3. 说出临床试验中缺失数据的伦理根源（赫尔辛基宣言所保障的双向退出权；原书写作 Helsinki Convention），以及为什么这让缺失「无法避免」而不是「管理不善」；
4. 按时间顺序说出临床缺失数据关注点的三次转移：平衡与计算 → 精密度 → 偏倚；
5. 说明「范式转变」具体转变了什么（从 CC/LOCF/单一填补到 Part II–IV 的方法），以及为什么「工具箱够宽」仍不充分；
6. 解释估计目标（estimand）为什么会迫使分析者从「我有什么工具」转向「我想知道总体的什么」；
7. 复述 NRC 报告（Little et al. 2010, 2012）的定位与它推荐的方向；
8. 区分调查抽样的两种分析传统（基于设计 vs 基于模型），并说明为什么这不只是术语差异；
9. 说清两类权重的根本区别：设计权重在选定设计后**已知**，处理不完全性的权重**未知**且只能靠部分可验证的假定从数据估计；
10. 说明模型诊断在数据不完全时为什么变难——模型不只描述数据，还「预测」未观测数据；
11. 说出不完全纵向数据 + 删失生存数据联合建模时诊断问题的来源，以及本章给出的三条文献线索；
12. 把 21.2–21.4 的三个论断分别对应到第 22、23、24 章，并预判那三章各自要解决的技术难点。

## 先修检查

- **六个 Part 的地图与讲次映射**：第 00 讲（图 0.1、图 0.3）。
- **缺失机制、可忽略性、不可验证假定**：第 01 讲；「为什么 MAR 不可检验」第 15 讲。
- **Part II 的两种范式**（似然/贝叶斯在可忽略性下的共享性质）：第 03–05 讲。
- **Part III 的 IPW/双稳健/伪似然**：第 07–10 讲。
- **Part IV 的多重填补**：第 11–14 讲。
- **Part V 的敏感性分析结构**（主分析 + 敏感性参数 + 报告）：第 15–20 讲。
- **临床试验的基本语汇**：随机化、意向治疗（ITT）、退出、末次观测结转（LOCF）——任何临床试验入门；本讲会在用到时给一句解释。
- **抽样调查的基本语汇**：分层、多阶段抽样、入样概率、设计权重——第 23 讲会系统展开；本讲只需要「不同个体入样概率不同」这一点。

缺先修时，至少回看第 15 讲的「不可检验性三定理」与第 00 讲的六个 Part 地图；本章是**总纲**，读不懂细节不致命，读不出结构才致命。

---

## 21.1 引言：为什么 Part VI 是这三个专题

原书开篇第一句就把前五部分的结构复述了一遍：

- **Part II** 是似然与贝叶斯方法。二者在可忽略性之下具有共享性质（第 1、3 章解释过），所以合编在一起；
- **Part III** 是半参数方法；
- **Part IV** 把多重填补当作独立主题处理；
- **Part V** 是敏感性分析。

这句话不是客套。它给出了本书的一个核心判断：**Part II–IV 按「推断范式」组织，Part V 按「假定」组织**。同一份不完全数据，在 Part II 用似然写，在 Part III 用估计方程写，在 Part IV 用填补分布写；到了 Part V，各种语言各自暴露出自己的敏感性参数。

### 21.1.1 不可验证假定：一个源头，两类挑战

原书把 Part V 的存在理由压缩成一句话：

> 不完全数据的分析，在或大或小的程度上，都依赖一些**不可验证的假定**——关于在给定观测数据的条件下缺失数据的分布。

这句话值得逐词读。

- **「在给定观测数据的条件下」**：这是 MAR/MNAR 的共同形式。任何缺失机制模型都是「观测部分 → 缺失部分」的映射，而缺失部分永远没有对照。
- **「不可验证」**：不是「还没验证」，而是「在原则上无法用这份数据验证」。第 15 讲给过形式论证：观测数据的似然不含敏感性参数，任何检验的功效都恒为零。
- **「或大或小」**：不同方法的依赖程度不同。完整病例分析依赖「缺失完全随机」这个极强的假定；MAR 下的似然方法依赖一个弱得多、但仍不可验证的假定。**依赖程度可以比较，但不能归零。**

原书接着说，这些假定「从实质设定与方法论两方面都带来了不容小觑的挑战」。这正是 Part VI 挑三个专题的理由：

| 专题 | 实质挑战 | 方法论挑战 | 对应章 |
|---|---|---|---|
| 临床试验 | 伦理与监管：受试者有权退出；结论要用于注册审评 | 估计目标必须先定义；主分析 + 敏感性分析要事先写进 SAP | 第 22 章 |
| 抽样调查 | 不完全数据比例可以极高（有时超过一半）；推断对象是有限总体 | 设计权重已知、应答权重未知；基于设计 vs 基于模型两条路线 | 第 23 章 |
| 模型诊断 | 模型要「解释」看不见的数据 | 残差、拟合优度、影响诊断在缺失下都要重新定义 | 第 24 章 |

> **作者观点**：Molenberghs 没有说这三个专题「更重要」，他说的是它们「带来了非平凡的挑战」。换句话说，Part VI 不是应用附录，而是**把前五部分的方法放进三个压力最大的场景里检验**。读第 22–24 章时，要不断问：这里用的是前五部分的哪一件工具？它在压力下哪里先坏？

### 交互演示：图 21.1　全书结构：六个 Part 与三个专题的压力测试

```html
<div class="viz" data-viz>
  <div class="viz-head">
    <p class="viz-title">图 21.1　前五部分的工具如何进入三个专题</p>
    <p class="viz-sub">选择 Part 与专题，看这一部分贡献了哪些工具、在该专题里承担什么角色。结构按原书 Part 划分重绘，文字说明为教学整理。</p>
  </div>
  <div class="viz-body">
    <div class="viz-controls">
      <div class="ctl">
        <label for="f211-part">选择 Part</label>
        <select id="f211-part">
          <option value="2" selected>Part II　似然与贝叶斯（第 3–6 章）</option>
          <option value="3">Part III　半参数方法（第 7–10 章）</option>
          <option value="4">Part IV　多重填补（第 11–14 章）</option>
          <option value="5">Part V　敏感性分析（第 15–20 章）</option>
        </select>
      </div>
      <div class="ctl">
        <label for="f211-topic">选择专题</label>
        <select id="f211-topic">
          <option value="trial" selected>临床试验（第 22 章）</option>
          <option value="survey">抽样调查（第 23 章）</option>
          <option value="diag">模型诊断（第 24 章）</option>
        </select>
      </div>
    </div>
    <div id="f211" style="display:flex;gap:8px;align-items:stretch;padding:10px 0;flex-wrap:wrap"></div>
    <div class="viz-readout" id="f211-out"></div>
  </div>
</div>
<script>
(function () {
  function init() {
    var host = document.getElementById("f211");
    if (!host) return;
    var pIn = document.getElementById("f211-part");
    var tIn = document.getElementById("f211-topic");
    var out = document.getElementById("f211-out");

    var parts = {
      "2": { name: "Part II 似然与贝叶斯", chs: "第 3–6 章", color: "var(--series-1)",
             tools: ["可忽略性下的完全似然", "EM / 数据增广", "贝叶斯后验与 MCMC", "联合模型（纵向 + 生存）"] },
      "3": { name: "Part III 半参数方法", chs: "第 7–10 章", color: "var(--series-2)",
             tools: ["逆概率加权 IPW", "增强 IPW 与双稳健", "倾向评分", "伪似然与三明治方差"] },
      "4": { name: "Part IV 多重填补", chs: "第 11–14 章", color: "var(--series-3)",
             tools: ["Rubin 规则", "FCS 完全条件设定", "多水平 MI", "proper MI 与 congeniality"] },
      "5": { name: "Part V 敏感性分析", chs: "第 15–20 章", color: "var(--series-4)",
             tools: ["敏感性参数与不可知区间", "模式混合 / 选择模型偏离", "贝叶斯先验偏离", "δ 调整与专家提炼"] }
    };

    var topics = {
      trial: {
        name: "临床试验", ch: "第 22 章",
        role: {
          "2": "纵向结局的主分析：MMRM / 随机效应模型在 MAR 下的完全似然，是监管提交中最常见的主分析方法。",
          "3": "当缺失依赖已观测协变量时，IPW 与双稳健估计提供另一条路径；也可用于处理依从性。",
          "4": "缺失结局的填补：从 MAR 填补，到 δ 调整 / 参照臂（control-based）填补等敏感性场景。",
          "5": "估计目标与敏感性分析：主分析假定 + 一系列合理偏离，共同构成结论的支撑。"
        },
        key: "压力点：伦理允许退出 → 缺失不可避免；结论要支持注册 → 分析必须事先规定、可审计。"
      },
      survey: {
        name: "抽样调查", ch: "第 23 章",
        role: {
          "2": "基于模型的调查推断：把设计信息写进模型，用似然/贝叶斯处理项目无应答。",
          "3": "校准加权与倾向评分：应答倾向模型 + 设计权重，双稳健在这里有天然对应。",
          "4": "调查数据的多重填补：Rubin 最初就是为普查与调查设计的；设计变量必须进入填补模型。",
          "5": "应答权重建模的假定不可验证：无应答偏差的敏感性分析。"
        },
        key: "压力点：不完全比例可以极高；推断对象是有限总体；设计权重已知而应答权重未知。"
      },
      diag: {
        name: "模型诊断", ch: "第 24 章",
        role: {
          "2": "诊断需要拟合模型：残差、拟合优度、影响度量都建立在某个已拟合模型上。",
          "3": "半参数模型的诊断：估计方程与影响函数本身提供一些诊断量。",
          "4": "基于多重填补的诊断图：Gelman et al. (2005) 的完成数据图思路。",
          "5": "诊断与敏感性分析的边界：诊断能发现「模型与观测不符」，发现不了「未观测部分的假定错了」。"
        },
        key: "压力点：模型不只描述观测数据，还「预测」未观测数据；诊断图本身可能被填补模型塑造。"
      }
    };

    function card(styleExtra) {
      var d = document.createElement("div");
      d.style.cssText = "border-radius:10px;padding:12px;background:var(--surface-1);min-width:0;" + styleExtra;
      return d;
    }

    function draw() {
      var pid = pIn.value, tid = tIn.value;
      var P = parts[pid], T = topics[tid];
      host.innerHTML = "";

      var left = card("flex:0 0 150px;border:2px solid " + P.color);
      left.innerHTML = "<div style='font-size:11px;color:var(--ink-3);letter-spacing:.04em'>PART</div>" +
        "<div style='font-size:13px;font-weight:700;color:var(--ink);margin:4px 0'>" + P.name.replace("Part ", "") + "</div>" +
        "<div style='font-size:11px;color:var(--ink-2)'>" + P.chs + "</div>";
      host.appendChild(left);

      var arrow1 = document.createElement("div");
      arrow1.textContent = "→";
      arrow1.style.cssText = "align-self:center;font-size:20px;color:var(--ink-3);flex:0 0 18px;text-align:center";
      host.appendChild(arrow1);

      var mid = card("flex:1 1 260px;border:1.5px solid var(--line)");
      mid.innerHTML = "<div style='font-size:11px;color:var(--ink-3);letter-spacing:.04em;margin-bottom:6px'>这一部分贡献的工具</div>";
      for (var i = 0; i < P.tools.length; i++) {
        var chip = document.createElement("div");
        chip.textContent = P.tools[i];
        chip.style.cssText = "font-size:12px;color:var(--ink);padding:5px 8px;margin:4px 0;border-left:4px solid " + P.color + ";background:var(--surface-2);border-radius:0 5px 5px 0";
        mid.appendChild(chip);
      }
      host.appendChild(mid);

      var arrow2 = document.createElement("div");
      arrow2.textContent = "→";
      arrow2.style.cssText = "align-self:center;font-size:20px;color:var(--ink-3);flex:0 0 18px;text-align:center";
      host.appendChild(arrow2);

      var right = card("flex:0 0 210px;border:2px solid var(--series-5)");
      right.innerHTML = "<div style='font-size:11px;color:var(--ink-3);letter-spacing:.04em'>专题</div>" +
        "<div style='font-size:14px;font-weight:700;color:var(--ink);margin:4px 0'>" + T.name + "</div>" +
        "<div style='font-size:11px;color:var(--ink-2);margin-bottom:6px'>" + T.ch + "</div>" +
        "<div style='font-size:11px;line-height:1.55;color:var(--ink-2)'>" + T.key + "</div>";
      host.appendChild(right);

      out.textContent = P.name + " 在「" + T.name + "」（" + T.ch + "）里的角色：" + T.role[pid];
    }
    pIn.addEventListener("change", draw);
    tIn.addEventListener("change", draw);
    draw();
  }
  (window.__viz = window.__viz || []).push(init);
})();
</script>
```

> **图 21.1 读法**：先选 Part，再选专题——四乘三共十二个格子，每个格子一句话。把同一专题下的四句话连起来读，就是那一章的方法清单；把同一 Part 下的三句话连起来读，就是那一部分在应用场景里的去向。

---

## 21.2 临床试验中的缺失数据

原书 21.2 节只有约一页，但它压缩了一段很长的历史和一个很硬的约束。

### 21.2.1 伦理根源：退出权是双向的

原书第一句就让很多人意外：临床试验中的不完全数据，除了方法论问题，还牵涉**伦理考量**。

- 原书称之为「Helsinki Convention」（严格说是世界医学协会的《赫尔辛基宣言》，见文末原书问题记录第 1 条）：它保护人类受试者的权利，防止他们被迫接受不合伦理的实验，确保风险不超过获益；这种平衡由监管方、数据监查委员会（DMC）与机构审查委员会（IRB）持续监察。
- 它**允许**患者和健康志愿者退出其已同意参加的研究——这是受试者的退出权。
- 同时，医师、其他卫生专业人员与监查委员会**可以**决定把部分或全部受试者移出研究——这是研究者/监查方的移除权。

两个方向的权利合起来，产生一个直接结论：**临床研究中的缺失数据问题将无法避免**。这一点常被误读。缺失数据在试验里不是「没管好」，而是伦理框架刻意保留的出口。任何以「消除缺失」为目标的方案（例如强迫完成随访）都会撞上伦理红线。

> **教学提示**：把这句话和 21.2 节后面的「预防」对照。NRC 报告确实把「预防缺失」放在第一位，但预防的对象是**可避免的缺失**（问卷设计、随访安排、依从性支持），不是受试者的退出权本身。

### 21.2.2 三次关注点转移

原书用三句话概括了半个多世纪的重心转移：

| 时期 | 关注点 | 具体内容 | 对应本书 |
|---|---|---|---|
| 早期 | **平衡丧失与计算后果** | 缺失破坏了随机化带来的组间平衡；不完全数据的计算（尤其是早期软件）很麻烦 | 第 2 章的历史回顾 |
| 二十世纪后半叶 | **精密度损失** | 有效样本量下降、方差变大；「缺失多少」被当成主要报告指标 | 第 1 章的缺失模式 |
| 二十世纪末至今 | **诱导的偏倚** | 缺失者与观测者系统性不同；CC/LOCF 有偏 | Part V 的全部 |

这不是说前两个关注点消失了，而是说**第三层把前两层收编了**。今天的方差估计同时包含精密度损失与「缺失机制不确定性」带来的额外方差（第 20 章的 $V_1$ 就是这个东西）。

原书还点出一个贯穿半个多世纪的张力：**意向治疗（ITT）原则与不完全数据集的分析如何协调**。ITT 要求「按随机分配的组分析所有人」，但缺失的结局无法直接进入分析；用 CC 会破坏随机化样本的构成，用 LOCF 会把「退出」当成「维持原状」。这两种做法都在暗中改写 ITT 的定义。

### 21.2.3 范式转变：从 ad hoc 到 Part II–IV

原书明确说，一场「范式转变」已经发生：很大程度上告别了过于简单化的方法——**完整病例分析、末次观测结转（LOCF）、其他单一填补方法**——代之以第二至第四部分的方法学。

但紧接着是本章最容易被跳过、也最重要的一句：

> 拥有足够宽泛而灵活的方法工具箱是必要的，但并不充分。我们还需要审慎反思：是否提出了恰当的问题并给予了恰当的回答。

这句话是 21.2 节后半段的枢纽。它把讨论从「用什么方法」推到「问什么问题」。

### 21.2.4 估计目标（estimand）：从工具出发转向从问题出发

原书说，这意味着**估计目标需要被充分而准确地界定**。这句话在 2015 年写作时还是新提法，2019 年 ICH E9(R1) 之后成为监管语汇的核心。

估计目标的直观含义：在比较两种治疗之前，先写清楚

1. **目标人群**是谁；
2. **目标变量**是什么（哪个终点、哪个时间点）；
3. 对**伴发事件**（intercurrent events，如终止治疗、使用救援药物、退出）如何处理——是「无论是否发生都算」「发生前算、发生后不算」，还是别的；
4. **汇总方式**（均值差、比值、风险差……）。

原书没有展开这四要素（那是 ICH E9(R1) 的内容），但它给出的判断是：**估计目标「迫使所有相关方采取『想了解总体的什么』这一视角，而不是从恰好有哪些工具可用出发」**。

这是一个方法论立场的翻转。传统的写法是「我们有 MMRM，所以做 MMRM」；估计目标的写法是「我们要回答的问题是 X，MMRM 在假定 A 下回答 X，所以用它；如果假定 A 不成立，敏感性分析回答 X'」。**方法变成了假定 + 问题的函数，而不是起点。**

原书接着给出两组操作化文献：

- **Carpenter, Roger & Kenward (2013)**：让研究者考虑「退出之后可能发生的情况」的合理情形，把**模式混合建模与多重填补**结合——这正是第 19 章和第 20 章的路线；
- **Mallinckrodt (2013)** 与 **O'Kelly & Ratitch (2014)**：把 NRC 报告的概念操作化。Mallinckrodt 也是第 22 章的作者，所以第 22 章会直接采用这种操作化视角。

### 21.2.5 NRC 报告：为什么它是一份「应运而生」的文件

原书给了 NRC 报告（Little et al. 2010，以及 2012 年 NEJM 的浓缩版）很高的评价，说它「应运而生，也确实广受欢迎」。理由有三条：

1. **同时处理预防与处置**：报告不只讲「缺失了怎么分析」，还讲「怎样减少缺失」；
2. **给出分类体系**：问题与解决方案都被放进一个框架，而不是散点式罗列；
3. **按本书 Part II–IV 的分类组织方法学，并涵盖敏感性分析（Part V）**，逐一指出优缺点。

原书还给出一个判断：报告「朝着告别较简单方法的方向迈出了一大步，主要聚焦于在 MAR 乃至 NMAR 之下对主分析有效的方法学，同时并未忽视敏感性分析」。

> **作者观点**：注意这句话里「MAR **乃至 NMAR**」的措辞。NRC 报告并不要求主分析必须假定 MAR；它要求主分析**明确写出自己的假定**，并用敏感性分析覆盖合理偏离。这与第 15 讲「主分析 + 敏感性分析」的结构完全一致。

### 交互演示：图 21.2　临床试验：四种方法在非随机退出下的偏倚

```html
<div class="viz" data-viz>
  <div class="viz-head">
    <p class="viz-title">图 21.2　完整病例、LOCF、MAR 多重填补与 δ 调整填补</p>
    <p class="viz-sub">教学构造：两臂各 600 人，退出概率同时依赖未观测的终点残差与臂别（MNAR）。真实治疗效应 = 0.5。拖动「缺失者的额外偏离 δ」，看 δ 调整 MI 如何把估计拉回真值附近。曲线是按 `chapter-21.R` 的基准值构造的近似响应面，不是逐点重新模拟；默认点与 R 输出一致。</p>
  </div>
  <div class="viz-body">
    <div class="viz-controls">
      <div class="ctl">
        <label for="f212-d">缺失者额外偏离 δ <output id="f212-d-out">0.50</output></label>
        <input type="range" id="f212-d" min="-1" max="1" step="0.05" value="0.5">
      </div>
      <div class="ctl">
        <label for="f212-drop">退出比例（相对基准） <output id="f212-drop-out">1.0</output></label>
        <input type="range" id="f212-drop" min="0.5" max="1.6" step="0.05" value="1.0">
      </div>
    </div>
    <div id="f212"></div>
    <div class="viz-readout" id="f212-out"></div>
    <div class="viz-legend">
      <span class="item"><span class="swatch" style="background:var(--series-1)"></span>完整病例 CC</span>
      <span class="item"><span class="swatch" style="background:var(--series-2)"></span>LOCF</span>
      <span class="item"><span class="swatch" style="background:var(--series-3)"></span>MAR 多重填补</span>
      <span class="item"><span class="swatch" style="background:var(--series-4)"></span>δ 调整 MI</span>
    </div>
  </div>
</div>
<script>
(function () {
  function init() {
    var host = document.getElementById("f212");
    if (!host || !window.MDM) return;
    var dIn = document.getElementById("f212-d");
    var sIn = document.getElementById("f212-drop");
    var dOut = document.getElementById("f212-d-out");
    var sOut = document.getElementById("f212-drop-out");
    var out = document.getElementById("f212-out");

    // 教学构造：由 code/chapter-21.R 的 200 次重复拟合出的近似响应面。
    // 基准（δ=0.5、退出倍数 1.0）与 R 输出一致：CC 0.432、LOCF 0.268、MAR-MI 0.431、δ-MI 0.492。
    var TRUE = 0.5;
    var baseDrop = 0.258;
    function ccEst(drop) { return 0.432 - 0.62 * (drop - 1) * 0.30; }
    function locfEst(drop) { return 0.268 - 0.60 * (drop - 1) * 0.35; }
    function marEst(drop) { return 0.431 - 0.60 * (drop - 1) * 0.30; }
    function dEst(d, drop) { return 0.431 + 0.473 * d * baseDrop * drop; }

    function draw() {
      var d = parseFloat(dIn.value), drop = parseFloat(sIn.value);
      dOut.textContent = d.toFixed(2);
      sOut.textContent = drop.toFixed(2);
      host.innerHTML = "";

      var vals = [ccEst(drop), locfEst(drop), marEst(drop), dEst(d, drop)];
      var labels = ["完整病例", "LOCF", "MAR 填补", "δ 调整"];
      var colors = ["var(--series-1)", "var(--series-2)", "var(--series-3)", "var(--series-4)"];
      var lo = 0.10, hi = 0.75;

      var C = new MDM.Chart(host, {
        height: 300, margin: { top: 24, right: 30, bottom: 46, left: 118 },
        xDomain: [lo, hi], yDomain: [0, 4],
        xTickValues: [0.1, 0.2, 0.3, 0.4, 0.5, 0.6, 0.7],
        yTickValues: [0.5, 1.5, 2.5, 3.5],
        xLabel: "治疗效应估计", yLabel: "",
        xFormat: function (v) { return v.toFixed(1); },
        yFormat: function () { return ""; }
      });
      C.setScales([lo, hi], [0, 4]).axes();

      // 真值线
      C.vline(TRUE, { color: "var(--ink-3)", dash: "5 4", opacity: 0.7 });
      C.text(C.x(TRUE), C.y(3.85), "真值 0.5", { anchor: "middle", size: 11, color: "var(--ink-2)" });

      for (var i = 0; i < 4; i++) {
        var y = 3.5 - i;
        C.text(C.x(lo) - 8, C.y(y), labels[i], { anchor: "end", size: 12, color: "var(--ink)" });
        C.line([[lo, y], [vals[i], y]], { color: colors[i], width: 3, opacity: 0.35 });
        C.dots([[vals[i], y]], { color: colors[i], r: 6 });
        C.text(C.x(vals[i] + 0.012), C.y(y), vals[i].toFixed(3), { anchor: "start", size: 11.5, weight: 600, color: colors[i] });
      }

      var biasCC = (vals[0] - TRUE).toFixed(3);
      var biasD = (vals[3] - TRUE).toFixed(3);
      out.textContent = "δ=" + d.toFixed(2) + "，退出约 " + (baseDrop * 100 * drop).toFixed(1) + "%：" +
        "CC 偏倚 " + biasCC + "，LOCF 偏倚 " + (vals[1] - TRUE).toFixed(3) +
        "，MAR 填补偏倚 " + (vals[2] - TRUE).toFixed(3) + "，δ 调整偏倚 " + biasD +
        "。MAR 填补在 MNAR 下并不能自愈；只有 δ 调整把缺失者的额外偏离显式写出来，才可能接近真值。";
    }
    dIn.addEventListener("input", draw);
    sIn.addEventListener("input", draw);
    draw();
  }
  (window.__viz = window.__viz || []).push(init);
})();
</script>
```

> **图 21.2 读法**：先把 δ 拖到 0——δ 调整 MI 退化成 MAR 填补，与绿色条重合；说明「MAR 填补」是 δ 调整的特例。再把 δ 拖到 0.5，蓝色条接近真值。最后拖退出倍数：CC、LOCF、MAR 全体向左漂移，而 δ 调整的偏倚随退出比例放大。这张图对应 21.2.3 节「工具箱不充分」：**同一件工具在不同假定下给出完全不同的答案**。

### 21.2.6 一次教学复算：四种方法的偏倚有多大

`code/chapter-21.R` 的第 2 段做了 200 次重复（每次两臂各 600 人，退出率约 25.8%），真实效应 0.5，缺失机制同时依赖未观测终点与臂别：

```text
方法                     平均估计   Monte Carlo SE
完整病例 CC             0.432   0.004
LOCF                        0.268   0.003
MAR 多重填补            0.431   0.004
delta-MI (delta=0.5)        0.492   0.004
```

四点读法：

1. **CC 与 MAR-MI 几乎一样（0.432 vs 0.431）**。这不是两种偏差相互抵消，而是**同一种偏差的两次出现**：MAR-MI 的填补分布（给定 $y_0$ 与臂别）是从完整病例估计的；当缺失还依赖 $y_1$ 残差时，完整病例本身已经是被截断的样本。CC 直接用这个样本，MI 用它的条件分布去填缺失，二者继承了同一个向下的选择偏差。教学上要强调：**CC 和 MAR-MI 相等并不意味着都正确**，它们只是都在 0.43 附近错。
2. **LOCF 最差（0.268）**。原因是基线 $y_0$ 与终点相关（$0.6y_0$），而 LOCF 把退出者的 $y_1$ 直接设为 $y_0$，等于假定「治疗完全无效后维持」。
3. **δ-MI 回到 0.492**。给每个缺失者加 δ=0.5，在本设定下恰好把两臂缺失者的净偏差补回到真值附近。**这是设定出来的，不是保证**——δ 错了 δ-MI 一样会错，而且 δ 的真实值永远无法从数据验证。
4. **Monte Carlo SE 全部很小（0.003–0.004）**：200 次重复的平均已经足够稳定，差异不是噪声。

> **诚实说明**：这四行数字来自教学模拟，不是原书数据，也不是任何真实试验的结论。它们只用来演示「方法选择 = 假定选择」这一条。

---

## 21.3 调查中的缺失数据

21.3 节也只有约一页，但它埋了两个后面第 23 章会展开的区分。

### 21.3.1 为什么调查的缺失可以「高得惊人」

原书先讲共性：抽样调查以及社会、行为、教育领域的实证研究，与临床和流行病学研究的数据一样，**几乎总是涉及人类受试者**。不完全数据见于各个研究领域，但在以人为对象的研究中，「普遍程度与严重程度显然都更为加剧」。

然后是一句很具体的判断：抽样调查无论出自政府、学术还是商业目的，都可能出现**有时高得惊人的不完全数据比例**。这句话的分量要靠对比才能体会：临床试验的退出率常在 10–30%，而调查的**项目无应答**（item non-response）与**单位无应答**（unit non-response）合起来可以超过 50%。所以调查领域对不完全数据的处理「至少半个世纪以来受到高度关注」并不意外。

这个领域还形成了自己的术语。原书举了两个：

- **list-wise deletion**（按列表删除）；
- **case-wise deletion**（按个案删除）。

> **术语提示**：这两个词在文献里经常混用，统计含义几乎等同于「完整病例分析」。第 23 章会给出更细的分类（如成对删除 pairwise deletion 与可用个案分析 available-case analysis 的区别）。**不要在中文里把「按列表删除」直接等同于「删除整行」**——在调查语境里它特指「只要有一个变量缺失就整条记录剔除」。

### 21.3.2 基于设计 vs 基于模型：不是术语之争

原书说，早期著作主要聚焦于**基于设计的调查分析**：对均值与总量的简单估计量按调查设计加以调整（Cochran 1977；Kish 1965）。较近期则发生了**部分的范式转变**，转向**基于模型的方法学**（Skinner, Holt & Smith 1989）。不完全数据的处理也是如此。

这两条路线的差别值得说清，因为后面的第 23 章整章都建立在这个区分上：

| | 基于设计（design-based） | 基于模型（model-based） |
|---|---|---|
| 随机性来源 | 只有抽样（入样指示）是随机的；总体值视为固定 | 总体也由某个概率模型生成 |
| 推断对象 | 有限总体总量/均值 | 模型参数（再由参数推总体） |
| 权重的地位 | 设计权重是估计量的核心（Horvitz–Thompson） | 权重可以被模型吸收或替代 |
| 缺失处理 | 调整权重（应答权重）或填补 | 把缺失写进似然/后验 |
| 优点 | 对模型假定稳健；设计透明 | 能借用辅助信息；能处理复杂缺失 |
| 弱点 | 高缺失下权重方差大；难处理 MNAR | 结论依赖模型；模型错了权重也救不回来 |

原书没有列这张表（**这是教学整理**），但它说的「部分的范式转变」正是这个意思：不是设计-based 被淘汰，而是模型-based 成为处理缺失的主流语言，而设计权重仍然必须被尊重。

### 21.3.3 两类权重：已知 vs 未知

21.3 节最后一段是本章信息密度最高的一段。原书说：多重填补与逆概率加权的根都在抽样调查与普查——Rubin 发展多重填补时，「心中所想的对象之一就是美国人口普查」；样本权重的使用，与「调查样本中出现差异性入样概率」的历史同样悠久。差异性入样概率可以由分层、多阶段抽样引起，「也可能有其自身的由来」。

然后是最关键的一句：

> 不应忽视两者之间的根本差异：**设计权重**在选定设计后即**明确已知**，而用于应对数据不完全的**权重**则**未知**，须依据**仅可部分验证的假定**从数据中估计。

这句话可以拆成三层：

1. **设计权重是设计的确定性函数**。分层抽样中，第 $h$ 层的入样概率 $\pi_h=n_h/N_h$ 在设计阶段就定了，权重 $d_h=1/\pi_h=N_h/n_h$ 不需要估计，也没有抽样误差（只有 $N_h$ 未知时的估计误差）。
2. **应答权重是模型的输出**。$1/\hat P(R=1\mid x)$ 里的 $\hat P$ 来自一个应答倾向模型；模型形式、协变量选择、函数形式全是假定。
3. **这个假定只能部分验证**。你可以检查「加权后的样本在观测协变量上与总体一致」（校准检验），但永远检查不了「未观测的协变量上是否也一致」——那正是第 15 讲的不可验证性。

> **教学补充 21.A：一个两层的小算术。** 设总体分两层：A 层 800 人、结局均值 10；B 层 200 人、结局均值 20。真实总体均值是 $(800\times10+200\times20)/1000=12$。每层各抽 40 人，所以设计权重 $d_A=800/40=20$、$d_B=200/40=5$。
>
> **情景一**：A 层应答率 0.4、B 层 0.8。样本里 A 层 16 人、B 层 32 人。
> - 未加权：(16×10+32×20)/48 = 16.67 —— 严重偏高，因为高值层过度代表；
> - 只用设计权重：(16×20×10+32×5×20)/(16×20+32×5) = (3200+3200)/(320+160) = 13.33 —— 仍偏高；
> - 设计权重 × 层内应答权重倒数：(16×20/0.4×10+32×5/0.8×20)/(16×20/0.4+32×5/0.8) = (8000+4000)/(800+200) = 12 —— 精确。
>
> **情景二**：把两个应答率对调（A 0.8、B 0.4），只用设计权重给 11.11，同样偏；最终权重仍给 12。
>
> **结论**：设计权重修正的是「入样概率不等」，应答权重修正的是「应答概率不等」，两者是**乘法关系**而不是替代关系。只用一个，另一个的偏倚就露出来。这就是原书强调「根本差异」的算术含义。

### 交互演示：图 21.3　设计权重与缺失数据权重：两层总体的算术

```html
<div class="viz" data-viz>
  <div class="viz-head">
    <p class="viz-title">图 21.3　两个权重各修什么</p>
    <p class="viz-sub">教学构造：A 层 800 人（均值 10）、B 层 200 人（均值 20），真实总体均值 12；每层抽 40 人。拖动两层的应答率，比较未加权、仅设计权重、设计 × 应答权重三种估计。</p>
  </div>
  <div class="viz-body">
    <div class="viz-controls">
      <div class="ctl">
        <label for="f213-ra">A 层应答率 <output id="f213-ra-out">0.40</output></label>
        <input type="range" id="f213-ra" min="0.1" max="1" step="0.01" value="0.4">
      </div>
      <div class="ctl">
        <label for="f213-rb">B 层应答率 <output id="f213-rb-out">0.80</output></label>
        <input type="range" id="f213-rb" min="0.1" max="1" step="0.01" value="0.8">
      </div>
    </div>
    <div id="f213"></div>
    <div class="viz-readout" id="f213-out"></div>
    <div class="viz-legend">
      <span class="item"><span class="swatch" style="background:var(--series-1)"></span>未加权</span>
      <span class="item"><span class="swatch" style="background:var(--series-2)"></span>仅设计权重</span>
      <span class="item"><span class="swatch" style="background:var(--series-3)"></span>设计 × 应答权重</span>
      <span class="item"><span class="swatch" style="background:var(--line-strong)"></span>真实均值 12</span>
    </div>
  </div>
</div>
<script>
(function () {
  function init() {
    var host = document.getElementById("f213");
    if (!host || !window.MDM) return;
    var aIn = document.getElementById("f213-ra");
    var bIn = document.getElementById("f213-rb");
    var aOut = document.getElementById("f213-ra-out");
    var bOut = document.getElementById("f213-rb-out");
    var out = document.getElementById("f213-out");

    var N_A = 800, N_B = 200, n = 40, yA = 10, yB = 20;
    var dA = N_A / n, dB = N_B / n;
    var TRUE = (N_A * yA + N_B * yB) / (N_A + N_B);

    function draw() {
      var rA = parseFloat(aIn.value), rB = parseFloat(bIn.value);
      aOut.textContent = rA.toFixed(2);
      bOut.textContent = rB.toFixed(2);
      var mA = n * rA, mB = n * rB;
      var un = (mA * yA + mB * yB) / (mA + mB);
      var de = (mA * dA * yA + mB * dB * yB) / (mA * dA + mB * dB);
      var fu = (mA * (dA / rA) * yA + mB * (dB / rB) * yB) / (mA * (dA / rA) + mB * (dB / rB));

      host.innerHTML = "";
      var lo = 8, hi = 20;
      var C = new MDM.Chart(host, {
        height: 300, margin: { top: 24, right: 30, bottom: 46, left: 118 },
        xDomain: [lo, hi], yDomain: [0, 3],
        xTickValues: [8, 10, 12, 14, 16, 18, 20],
        yTickValues: [0.5, 1.5, 2.5],
        xLabel: "总体均值估计", yLabel: ""
      });
      C.setScales([lo, hi], [0, 3]).axes();
      C.vline(TRUE, { color: "var(--line-strong)", dash: "5 4", opacity: 0.8 });
      C.text(C.x(TRUE), C.y(2.92), "真值 12", { anchor: "middle", size: 11, color: "var(--ink-2)" });

      var vals = [un, de, fu];
      var labels = ["未加权", "仅设计权重", "设计 × 应答"];
      var colors = ["var(--series-1)", "var(--series-2)", "var(--series-3)"];
      for (var i = 0; i < 3; i++) {
        var y = 2.5 - i;
        C.text(C.x(lo) - 8, C.y(y), labels[i], { anchor: "end", size: 12, color: "var(--ink)" });
        C.line([[lo, y], [vals[i], y]], { color: colors[i], width: 3, opacity: 0.35 });
        C.dots([[vals[i], y]], { color: colors[i], r: 6 });
        C.text(C.x(Math.min(vals[i] + 0.15, hi - 0.2)), C.y(y), vals[i].toFixed(2), { anchor: "start", size: 11.5, weight: 600, color: colors[i] });
      }

      out.textContent = "A 层应答 " + (rA * 100).toFixed(0) + "%，B 层应答 " + (rB * 100).toFixed(0) + "%：" +
        "未加权 " + un.toFixed(3) + "，仅设计权重 " + de.toFixed(3) + "，设计 × 应答权重 " + fu.toFixed(3) +
        "。两层应答率相同时（拖到同一高度），仅设计权重就恰好无偏；一旦不同，它一定有偏。设计权重已知，应答权重必须估计。";
    }
    aIn.addEventListener("input", draw);
    bIn.addEventListener("input", draw);
    draw();
  }
  (window.__viz = window.__viz || []).push(init);
})();
</script>
```

> **图 21.3 读法**：先把两个滑杆拖到同一高度——蓝条落在 12 上。这说明**两层应答率一致时，仅设计权重就无偏**：缺失在层内可以是任意的，只要应答率不随层变化。再把两个滑杆拉开，蓝条立刻偏离 12，绿条纹丝不动。这就是 21.3 节「根本差异」的视觉版本：设计权重做不了应答权重的事。

### 21.3.4 第 23 章的前瞻

原书说，Belin 与 Song 在第 23 章描述了「似然与贝叶斯方法学、基于填补的策略以及逆概率加权方法」。对照本教程的讲次结构：

- 似然/贝叶斯 → 第 05 讲；
- 基于填补 → 第 11–14 讲；
- IPW → 第 08 讲。

也就是说，第 23 章不是新方法，而是**把 Part II–IV 的方法搬进「有限总体 + 复杂设计」的场景**。三个技术难点可以预告：

1. **权重与模型必须同时进入**：设计权重不能丢，但也不能只靠它（图 21.3）；
2. **方差估计要处理分层/整群**：这也是本机没有 `survey` 包、第 23 讲要手写的原因；
3. **Rubin 规则在多阶段抽样下的校正**。

---

## 21.4 模型诊断

21.4 节是本章最短的一节，但概念上最微妙。

### 21.4.1 常规诊断做什么

原书先说「常规」流程：统计分析之前先做数据探索，最后以**拟合优度评估**和**模型诊断**收尾。模型诊断按原书的划分有两个方向：

1. **整体拟合**：模型对数据整体的拟合程度如何（goodness-of-fit）；
2. **个案影响**：个别受试者、个别观测或其中少数小组，是否对所得推断产生**过度影响**（influence）。

原书接着说：因此大多数诊断都以**数据与所拟合模型的比较**为基础——无论这个模型是参数、半参数还是非参数。

这句话是理解 21.4 的钥匙。「数据 vs 模型」的比较有一个隐含前提：**数据是完整的、可以直接观察的**。残差 $y_i-\hat y_i$ 只有在 $y_i$ 看得见时才算得出。

### 21.4.2 为什么缺失让诊断变难

原书给出一句非常精炼的解释：

> 当数据不完全时，这并不简单，因为**几乎所有模型描述的不只是已观测数据本身，还会在给定观测数据的条件下「预测」未观测数据**。

这句话可以展开成三步论证（**教学展开**）：

1. 任何缺失数据模型都隐含一个**条件分布** $f(Y_{\text{mis}}\mid Y_{\text{obs}})$；
2. 拟合模型会把最符合假定的值填进缺失位置（EM 的 E 步、MI 的填补分布、模式混合的 δ 结构都是这个分布的化身）；
3. 诊断图如果用了「完成数据」（观测 + 填补），那些填补值**来自模型自己**。

第三步是问题的全部：**你用模型填补，再用完成数据检查模型**——这是循环论证。填补值必然顺着模型走，诊断图看不出模型偏离。

原书把这一层「蕴含的敏感性」交给 Part V 处理，然后说：「类似地，不完全性也使模型诊断的构造变得复杂」。

### 21.4.3 三条文献线索

21.4 节给出三条具体线索，每条对应一类问题：

| 线索 | 情形 | 核心贡献 |
|---|---|---|
| Verbeke, Molenberghs & Beunckens (2008) | 仅有缺失的纵向数据 | 系统整理了「缺失数据下的模型选择与诊断」：信息准则、残差图、影响分析在缺失下如何变形 |
| Gelman et al. (2005) | 一般的不完全数据 | 提出**基于多重填补**的拟合优度方法：用**多个**完成数据集画诊断图，看诊断量在填补间的变异 |
| Rizopoulos, Verbeke & Molenberghs (2010) | 不完全纵向 + 删失生存（联合模型） | 提出基于多重填补的**残差与诊断图**，用于联合模型 |

原书对第二条线索引出的 Gelman 方法，值得单独说一句：它和本讲的循环论证看似矛盾，其实不是。**单个**填补会把模型结构固化；**多重**填补至少能暴露「填补间变异」——如果诊断量在不同填补间差异很大，说明未观测部分对结论影响大，这本身就是信息。第 24 章会展开这一点。

### 21.4.4 一个仍未定论的方向

原书对 21.4 的收尾很坦诚：

> 显然，针对某种形式不完全数据的模型诊断这一主题仍处于充分发展之中，确实需要更多的工作。

这句话在 2015 年成立，今天仍然成立。第 24 章是「当前最新状况」（state of the art），不是「定论」。

### 交互演示：图 21.4　诊断图会被填补模型「塑造」

```html
<div class="viz" data-viz>
  <div class="viz-head">
    <p class="viz-title">图 21.4　同一个数据集，三种残差图</p>
    <p class="viz-sub">教学构造：真实均值是二次曲线 $y=2x^2+\varepsilon$，缺失概率依赖 $x$（MAR）。拟合线性模型后，按 $x$ 的四分位看残差均值。切换「仅观测 / 线性填补 / 二次填补」，观察 U 形是否还在。</p>
  </div>
  <div class="viz-body">
    <div class="viz-controls">
      <div class="ctl">
        <label for="f214-mode">诊断数据</label>
        <select id="f214-mode">
          <option value="obs" selected>仅观测数据（n=394）</option>
          <option value="lin">完成数据：线性模型填补</option>
          <option value="quad">完成数据：二次模型填补</option>
        </select>
      </div>
    </div>
    <div id="f214"></div>
    <div class="viz-readout" id="f214-out"></div>
  </div>
</div>
<script>
(function () {
  function init() {
    var host = document.getElementById("f214");
    if (!host || !window.MDM) return;
    var modeIn = document.getElementById("f214-mode");
    var out = document.getElementById("f214-out");

    // 以下四组残差均值直接取自 code/chapter-21.R 第 3 段的实际输出。
    var residualProfiles = {
      obs:  [0.100, -0.150, -0.094, 0.202],
      lin:  [0.080, -0.093, -0.056, 0.069],
      quad: [0.146, -0.141, -0.154, 0.148]
    };

    function draw() {
      var mode = modeIn.value;
      var vals = residualProfiles[mode];
      host.innerHTML = "";
      var C = new MDM.Chart(host, {
        height: 320, margin: { top: 24, right: 30, bottom: 50, left: 64 },
        xDomain: [0.5, 4.5], yDomain: [-0.2, 0.25],
        xTickValues: [1, 2, 3, 4], yTickValues: [-0.2, -0.1, 0, 0.1, 0.2],
        xLabel: "x 四分位", yLabel: "残差均值",
        xFormat: function (v) { return "Q" + Math.round(v); },
        yFormat: function (v) { return v.toFixed(2); }
      });
      C.setScales([0.5, 4.5], [-0.2, 0.25]).axes();
      C.hline(0, { color: "var(--line-strong)", dash: "4 4", opacity: 0.6 });
      var color = mode === "obs" ? "var(--series-1)" : (mode === "lin" ? "var(--series-2)" : "var(--series-3)");
      var pts = vals.map(function (v, i) { return [i + 1, v]; });
      C.line(pts, { color: color, width: 2.2 });
      for (var j = 0; j < 4; j++) {
        C.dots([[j + 1, vals[j]]], { color: color, r: 5 });
        C.text(C.x(j + 1), C.y(vals[j] + (vals[j] >= 0 ? 0.022 : -0.03)), vals[j].toFixed(3),
               { anchor: "middle", size: 11, color: color });
      }
      var amp = Math.max.apply(null, vals) - Math.min.apply(null, vals);
      var msg = mode === "obs"
        ? "仅观测数据：振幅 " + amp.toFixed(3) + "，U 形清楚——线性模型漏掉了二次项。"
        : (mode === "lin"
          ? "线性模型填补：振幅 " + amp.toFixed(3) + "，U 形被压掉一半——填补值落在一条直线上。"
          : "二次模型填补：振幅 " + amp.toFixed(3) + "，U 形保留——填补模型本身含二次项。");
      out.textContent = msg + " 同一份观测数据，三种诊断结论；差别全在未观测部分怎么填。";
    }
    modeIn.addEventListener("change", draw);
    draw();
  }
  (window.__viz = window.__viz || []).push(init);
})();
</script>
```

> **图 21.4 读法**：三组残差四分位均值的振幅是 0.352（仅观测）、0.173（线性填补）、0.302（二次填补）。**仅观测数据的诊断最诚实**——它没有被任何填补模型污染；但它的样本不是随机的（缺失依赖 $x$），所以 U 形会失真。**线性填补的诊断最危险**——它看起来和「模型没问题」一致，恰恰是因为填补模型就是被检验的模型。这是 21.4 节循环论证的具体形态。

### 21.4.5 一次教学复算：振幅被抹掉多少

`code/chapter-21.R` 第 3 段（R 4.6.0，base R，exit 0）给出：

```text
观测比例 49.2%；线性拟合斜率 1.818，R2 0.524
按 x 四分位的残差均值（从低 x 到高 x）：
  仅观测数据：        0.100  -0.150  -0.094   0.202 
  完成数据/线性填补：  0.080  -0.093  -0.056   0.069 
  完成数据/二次填补：  0.146  -0.141  -0.154   0.148 
残差与 x^2 的相关：观测 0.090；线性填补 0.042；二次填补 0.096
四分位残差均值的振幅：观测 0.352；线性填补 0.173；二次填补 0.302
```

读法：

1. **线性填补把振幅砍掉一半**（0.352 → 0.173）。填补值被限制在一条直线上，残差的结构被「设计掉」了；诊断者看到的是模型自己的假设，不是数据的偏差。
2. **二次填补保住了振幅**（0.302）。不是因为它更「正确」，而是因为它的填补模型本身允许弯曲；被检验的结构与被填补的结构一致时，诊断才有意义。
3. **观测残差也有偏**（0.352 是观测子集的四分位均值，不是总体的）。缺失依赖 $x$，高 $x$ 端观测得少，四分位切分也因此偏移。**没有免费的诊断**：不用填补会受选择影响，用填补会受模型影响。

---

## 21.5 三个专题的共同问题与差异（教学整理）

21.1 节说 Part VI 关注两个实质领域加上模型诊断，理由是「这些不可验证假定带来了实质与方法论两方面的非平凡挑战」。把 21.2–21.4 合起来看，三个专题共享一个结构，但在不同位置承压：

| 维度 | 临床试验（第 22 章） | 抽样调查（第 23 章） | 模型诊断（第 24 章） |
|---|---|---|---|
| 主要缺失形式 | 纵向结局的退出/脱落 | 单位无应答、项目无应答 | 任何形式（含纵向 + 生存联合） |
| 缺失比例 | 常 10–40% | 可以 > 50% | 视数据而定 |
| 推断对象 | 治疗效应（有限样本内的因果对比） | 有限总体总量/均值 | 模型参数与拟合质量 |
| 已知的「设计」信息 | 随机化、基线协变量 | 入样概率（设计权重）**已知** | 通常没有额外的设计信息 |
| 核心矛盾 | 伦理允许退出 vs 结论要可靠 | 设计权重已知 vs 应答权重未知 | 模型预测未观测 vs 诊断需要未观测 |
| 主分析方法 | MMRM / 随机效应 / MI | 加权估计 / 模型 / MI | 残差、GOF、影响度量 |
| 敏感性分析的角色 | 监管要求事先规定 | 无应答偏差评估 | 区分「模型错」与「填补错」 |
| 本书对应工具 | Part II、IV、V | Part III、IV、V | Part II、IV、V |

> **作者观点**：Molenberghs 在第 21 章末尾没有给出统一结论——他把统一留给第 22–24 章各自展开。但从结构上看，三个专题都是同一个问题（不可验证假定）在三种「信息约束」下的形态：临床试验约束是**伦理 + 监管**，调查约束是**有限总体 + 已知设计权重**，诊断约束是**未观测数据不可直接比对**。

---

## 案例：把一本书压成三个问题（跨章综合）

假设你手上有一项**大型疫苗临床试验**，主要终点是接种后 12 个月内的感染率（二分），次要终点是抗体滴度（连续，纵向测量 4 次）。部分受试者退出；部分抗体测量缺失；还有少量受试者失访后由公共卫生登记系统补到了感染状态。

用第 21 章的三节走一遍：

**第一步（21.2 临床试验）**：先问估计目标。主要终点的伴发事件（退出、使用其他疫苗、失访）如何处理？若采用「无论是否退出都算」的政策，那么失访者的感染状态必须被推断；若采用「退出后不再算」的政策，那么退出者的数据被排除在目标之外。**这一步必须在看数据之前完成**，否则后面所有分析都是事后合理化。次要终点（抗体滴度）的主分析大概率是 MMRM（Part II 的工具），敏感性分析用 δ 调整 MI（Part V + IV）。

**第二步（21.3 抽样调查）**：如果这项试验还嵌套了一个**免疫原性亚组**（按地区分层抽 10% 的受试者做 detailed 抗体检测），那么这个亚组就带有设计权重：每个受试者被抽中的概率不同。分析亚组时，设计权重必须进入；而亚组内的项目无应答（部分时间点没测）需要应答权重或填补。**把两部分混为一谈是常见错误**：把设计权重当成「处理缺失的权重」，或者反过来。

**第三步（21.4 模型诊断）**：MMRM 拟合后要看残差。但残差只能对观测部分算；若用 MI 填补，要比较「观测残差」与「多个完成数据集的残差」——如果两者形状差很多，说明未观测部分的假定在起作用，这本身就是敏感性信息。对于感染状态，若用生存方法处理「首次感染时间」，联合模型（第 06 讲）的诊断要用 Rizopoulos et al. (2010) 的 MI-based 残差。

**第四步（回到 21.1）**：三个步骤都在处理同一件事——**不可验证假定**。21.1 说 Part V 的存在是因为假定不可验证；Part VI 的存在是因为这些假定在真实场景里的形态不同。案例的结论不是「选一个方法」，而是「每个结论旁边都要写明它依赖哪个假定，以及那个假定被检验到什么程度」。

> **诚实说明**：这个案例是把本章的三节拼在一个虚构场景里，用来演示跨章调用；它不是原书案例，也不是任何真实试验。

---

## R 复算

以下输出由 `Rscript code/chapter-21.R` 实际运行得到（R 4.6.0，base R，exit 0）。第 21 章原书没有数值示例，所以三段全是**教学构造**：第一段是两层总体的确定性算术，第二段是 200 次重复的临床试验模拟，第三段是模型诊断模拟。它们不是原书代码，也不是原书数据。

```text
== 1. 设计权重 vs 缺失数据权重（21.3）==
设计权重：A 层 20，B 层 5；真实总体均值 12.0
情景        rA   rB   未加权   仅设计权重  最终权重   应答权重(A,B)
0.4/0.8       0.40 0.80   16.667     13.333    12.000   (2.50, 1.25)
0.8/0.4       0.80 0.40   13.333     11.111    12.000   (1.25, 2.50)
0.6/0.6       0.60 0.60   15.000     12.000    12.000   (1.67, 1.67)
1.0/1.0       1.00 1.00   15.000     12.000    12.000   (1.00, 1.00)
读法：只要两层的应答率不同，仅用设计权重就有偏；把设计权重再乘以
      层内应答权重的倒数（即用 N_h/n_h 的最终权重），在层内应答同质的
      教学设定下精确回到 12。设计权重已知，应答权重必须从数据估计。

== 2. 临床试验：完整病例、LOCF、MAR-MI 与 delta-MI（21.2）==
200 次重复，每次两臂各 600 人；真实效应 0.500，退出率约 25.8%
方法                     平均估计   Monte Carlo SE
完整病例 CC             0.432   0.004
LOCF                        0.268   0.003
MAR 多重填补            0.431   0.004
delta-MI (delta=0.5)        0.492   0.004
读法：CC 与 MAR-MI 都低估约 0.07；LOCF 低估约 0.23；给缺失者加 0.5 的
      delta-MI 回到 0.49。工具本身不保证正确，关键是主分析假定 + 敏感性分析。

== 3. 模型诊断：只看观测残差 vs 完成数据残差（21.4）==
观测比例 49.2%；线性拟合斜率 1.818，R2 0.524
按 x 四分位的残差均值（从低 x 到高 x）：
  仅观测数据：        0.100  -0.150  -0.094   0.202 
  完成数据/线性填补：  0.080  -0.093  -0.056   0.069 
  完成数据/二次填补：  0.146  -0.141  -0.154   0.148 
残差与 x^2 的相关：观测 0.090；线性填补 0.042；二次填补 0.096
四分位残差均值的振幅：观测 0.352；线性填补 0.173；二次填补 0.302
读法：完成数据诊断图是否看得出弯曲，取决于填补模型。线性填补把填补
      值放在一条直线上，会系统性地抹掉模型没拟合到的结构。

全部完成。只使用 base R；所有数据均为教学构造，不是原书数据。
```

### 结果解读：四层

1. **算术层**：第 1 段是精确的——最终权重在四种应答组合下全部给 12.000，仅设计权重只在两层应答率相等时给 12.000。这不是模拟，是加权恒等式。
2. **模拟层**：第 2 段的四个数（0.432 / 0.268 / 0.431 / 0.492）Monte Carlo 误差都在 0.004 以下，差异远超噪声。它们展示「工具 = 假定」：LOCF 隐含的假定最荒唐，偏得最多。
3. **诊断层**：第 3 段的振幅（0.352 / 0.173 / 0.302）说明诊断图本身可以被填补模型塑造。观测子集的 0.352 也不是「真值」——它受缺失选择影响。
4. **文本层**：第 21 章原书没有任何数字。本讲的数字全部来自教学构造，只能说明结构，不能当作证据引用。

---

## 练习

<div class="exercise">
<div class="ex-num">练习 21.1　六个 Part 的两种切法</div>
<p>原书 Part II–IV 按「推断范式」组织，Part V 按「假定」组织。请各举一个例子说明：同一份数据在 Part II 与 Part III 下会用什么语言描述，而 Part V 又如何在两种语言里各开一章。</p>
<details><summary>展开答案</summary>
<div><p>Part II 语言：给定缺失机制模型，写出完全数据似然，用 EM 或 MCMC 求后验；缺失值通过条件分布 $f(Y_{\text{mis}}\mid Y_{\text{obs}})$ 被「积掉」。Part III 语言：写出估计方程，用 IPW 给观测加权，或增强 IPW 双稳健。Part V 在第 16 章（似然视角）用敏感性参数改写选择模型或模式混合；在第 17 章（半参数视角）让 IPW 的权重对「MAR 的局部偏离」敏感。同一个人、同一份缺失，在两种语言里敏感性参数的位置不同——这就是为什么 Part V 要给两种范式各开一章，而不能只有一章。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 21.2　伦理与「缺失无法避免」</div>
<p>有人说「如果试验做得好，缺失数据可以避免」。用 21.2.1 节的两个方向的权利反驳这句话，并说明 NRC 报告的「预防」针对的是什么。</p>
<details><summary>展开答案</summary>
<div><p>一是受试者有权退出已同意参加的研究（赫尔辛基宣言；原书写作 Helsinki Convention）；二是研究者与监查委员会可以主动移除受试者（安全性、伦理）。两个方向都不是「管理不善」，而是伦理框架刻意保留的出口，所以缺失无法被「消除」。NRC 报告的「预防」针对的是<strong>可避免的缺失</strong>：问卷与随访安排、依从性支持、数据收集流程；它不主张限制退出权。混淆两者会把伦理问题误诊为操作问题。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 21.3　三次关注点转移</div>
<p>把「平衡与计算 → 精密度 → 偏倚」三次转移与本书的具体章节对应起来：每一层分别由哪些方法处理，又各自有什么局限？</p>
<details><summary>展开答案</summary>
<div><p>平衡与计算：第 2 章的历史回顾，以及第 1 章的缺失模式描述；局限是只描述「缺了多少、缺在哪」，不涉及后果。精密度：方差估计、有效样本量、多重填补的相对效率（第 12 章）；局限是它把缺失当作「随机少抽了一些人」，忽略了缺失者的系统性不同。偏倚：Part V 全部；局限是偏倚不可识别，只能靠敏感性分析。今天的分析必须同时报告三层——只报有效样本量会被审稿人追问偏倚方向。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 21.4　估计目标的四要素</div>
<p>原书说估计目标迫使分析者「从想了解总体的什么出发」。用本讲案例（疫苗试验、主要终点 12 个月感染率）写出一个估计目标的四个要素（人群、变量、伴发事件处理、汇总），并说明哪一个要素决定「失访者的感染状态是否必须推断」。</p>
<details><summary>展开答案</summary>
<div><p>人群：随机化入组的全部受试者；变量：12 个月内的感染指示（二分）；伴发事件：退出/失访、使用其他疫苗、失访后由登记系统补到状态。处理策略若选「无论是否发生伴发事件都算」（treatment policy），则失访者的感染状态必须被推断（用 MI 或 δ 调整）；若选「退出后不再算」（while on treatment），则退出后的数据被排除在目标之外，但仍需处理退出<em>之前</em>的缺失。汇总：两组感染率的风险差。决定「是否必须推断失访者状态」的是<strong>伴发事件处理策略</strong>，不是缺失比例。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 21.5　CC 与 MAR-MI 相等说明了什么</div>
<p>本讲 R 复算第 2 段中，CC 与 MAR-MI 几乎相等（0.432 vs 0.431），而 LOCF 明显更差。这是否说明 CC 在本设定下是「对的」？</p>
<details><summary>展开答案</summary>
<div><p>不能。两个估计都偏离真值 0.5 约 0.07。它们相等不是两种偏差相抵，而是同一种选择偏差的两次出现：MAR-MI 的填补分布由完整病例估计，而完整病例在缺失依赖 $y_1$ 残差时已经是截断样本；CC 用这个样本，MI 用它的条件分布填缺失，二者继承了同一个向下的偏差。换一个缺失机制（例如缺失只依赖 $y_0$），CC 与 MI 会分开，且 MI 在 MAR 下可能无偏。教训：<strong>「两个方法一致」不等于「都对」</strong>——它们可能一起错，而且错的方向可能不同。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 21.6　设计权重与应答权重</div>
<p>某调查分两层：城市层 $N_1=6000$、农村层 $N_2=4000$；各抽 200 人。城市应答率 0.9，农村 0.5。总体结局均值若为城市 30、农村 10，请分别算：未加权、仅设计权重、设计 × 应答权重三个估计。哪个给出真实总体均值？</p>
<details><summary>展开答案</summary>
<div><p>真实总体均值 $(6000\times30+4000\times10)/10000=22$。样本：城市 180 人、农村 100 人。未加权 $(180\times30+100\times10)/280=22.86$；设计权重 $d_1=30$、$d_2=20$，估计 $(180\times30\times30+100\times20\times10)/(180\times30+100\times20)= (162000+20000)/(5400+2000)=24.59$；设计 × 应答权重：城市权重 $30/0.9=33.33$、农村 $20/0.5=40$，估计 $(180\times33.33\times30+100\times40\times10)/(180\times33.33+100\times40)=(180000+40000)/(6000+4000)=22.00$。只有设计 × 应答权重给出 22。注意农村层虽然应答差，但因为设计权重小，未加权的偏倚反而比仅设计权重小——偏倚大小同时取决于应答率差与两层权重比。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 21.7　为什么诊断会变成循环论证</div>
<p>用「$f(Y_{\text{mis}}\mid Y_{\text{obs}})$」这个记号，写出「用线性模型填补后用完成数据检查线性模型」为什么必然看不出线性偏离。</p>
<details><summary>展开答案</summary>
<div><p>线性填补意味着设定 $f(Y_{\text{mis}}\mid Y_{\text{obs}})$ 是均值 $\hat\beta_0+\hat\beta_1 x$、方差 $\hat\sigma^2$ 的正态分布。完成数据 = 观测点（真实） + 缺失点（从这个正态抽出）。残差 $y-\hat y$ 在缺失点上等于 $\varepsilon\sim N(0,\hat\sigma^2)$ 的抽取值，与 $x$ 无条件独立；所以完成数据的残差对 $x$ 的散点图在缺失区域一定是「平的」。要看出偏离，只能：(1) 不用填补，只诊断观测部分（但受选择偏差影响）；(2) 用多个填补数据集，看诊断量的<strong>填补间变异</strong>（Gelman et al. 2005）；(3) 用与待检验结构不同的模型填补（本讲二次填补的例子）。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 21.8　调查的两条路线</div>
<p>「基于设计」与「基于模型」不是互斥的。举一个两者结合的例子，并说明为什么第 23 章必须两者都用。</p>
<details><summary>展开答案</summary>
<div><p>例子：用倾向评分模型估计应答概率（基于模型），再把设计权重乘以应答权重的倒数（基于设计），得到「设计 × 应答」权重；或者用校准估计，把模型预测的总量与已知的层总数对齐（两者结合）。第 23 章必须两者都用，因为调查同时有「入样概率不等」（只有设计权重能修）与「应答概率不等」（只有应答模型能修）两个来源；且设计权重在多层整群抽样下，方差估计还必须处理层内相关（需要基于设计的方差公式）。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 21.9　一个反例：什么时候「缺失比例」不是主要问题</div>
<p>构造两个情景：一个缺失 40% 但偏倚很小，一个缺失 10% 但偏倚很大。用 21.2.3 节的「三次转移」解释。</p>
<details><summary>展开答案</summary>
<div><p>情景一：40% 的缺失完全随机（MCAR），CC 无偏，只是方差大——损失的是精密度。情景二：10% 的缺失完全集中在一组极端患者（例如病情最重者全部退出），CC 严重低估——偏倚。区别在于缺失是否与结局相关。这正对应「精密度 → 偏倚」的转移：缺失比例的绝对值不决定偏倚，<strong>缺失者的结局分布是否与观测者不同</strong>才决定。今天的报告要求同时给出缺失比例、缺失原因、以及对缺失者结局的假定。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 21.10　为第 22–24 章各写一句「最可能先坏的地方」</div>
<p>读第 22、23、24 章之前，根据本讲的三个压力点，各预测那三章最可能先暴露的技术难点，并说明你的依据。</p>
<details><summary>展开答案</summary>
<div><p>第 22 章（临床试验）：最可能先坏在「估计目标与伴发事件的对应」——主分析方法（MMRM/MI）选好了，但未明确伴发事件的处理策略，导致分析回答的不是目标问题。依据：21.2.4 节说估计目标迫使从问题出发。第 23 章（抽样调查）：最可能先坏在「方差估计」——加权点估计容易，但多层整群下的方差与 Rubin 规则修正需要专门推导。依据：21.3 节说设计权重已知而应答权重未知，两者相乘后权重的方差必须被估计。第 24 章（模型诊断）：最可能先坏在「填补对诊断图的塑造」——用单一填补做诊断，诊断图反映的是填补模型而非数据。依据：21.4.2 节的循环论证。三章各自的难点，恰好对应 21.2–21.4 三节的最后一句。</p></div>
</details>
</div>

---

## 英汉术语

| 中文 | English | 说明 |
|---|---|---|
| 不可验证的假定 | non-verifiable assumption | 无法用当前数据检验的分布假定；Part V 的核心对象 |
| 赫尔辛基宣言 | Declaration of Helsinki | 世界医学协会的人类研究伦理原则，含受试者退出权；原书写作 Helsinki Convention |
| 数据监查委员会 | Data Monitoring Committee (DMC) | 试验期间独立监察安全性与有效性的委员会 |
| 机构审查委员会 | Institutional Review Board (IRB) | 研究伦理审查机构 |
| 意向治疗 | intention to treat (ITT) | 按随机分配组分析所有受试者的原则 |
| 末次观测结转 | last observation carried forward (LOCF) | 用最后一次观测值填补后续缺失；v2021 后监管多不推荐 |
| 单一填补 | single imputation | 每个缺失值填一个值；不传播填补不确定性 |
| 完整病例分析 | complete-case analysis | 只分析所有变量都观测到的记录 |
| 估计目标 | estimand | 精确描述「要估计总体的什么」，含人群/变量/伴发事件/汇总四要素 |
| 伴发事件 | intercurrent event | 治疗后发生、影响结局解释的事件（退出、救援用药等） |
| 统计分析计划 | statistical analysis plan (SAP) | 事先规定分析方法的文件 |
| 国家研究委员会报告 | National Research Council (NRC) report | Little et al. (2010/2012)，系统处理缺失数据的预防与处置 |
| 基于设计的推断 | design-based inference | 只把抽样视为随机，总体值固定 |
| 基于模型的推断 | model-based inference | 总体由概率模型生成，推断基于模型参数 |
| 按列表删除 | list-wise deletion | 调查术语，任一变缺失即整条记录剔除 |
| 按个案删除 | case-wise deletion | 与 list-wise 近似，具体含义随文献而异 |
| 设计权重 | design weight | 入样概率的倒数；设计选定后**已知** |
| 应答权重 | response weight | 应答概率估计的倒数；从数据**估计** |
| 入样概率 | inclusion probability | 个体被抽入样本的概率 |
| 单位无应答 | unit non-response | 整个个体未参与调查 |
| 项目无应答 | item non-response | 个体参与调查但某些项目未答 |
| 有限总体 | finite population | 推断对象是一个具体、有限的总体 |
| 拟合优度 | goodness of fit (GOF) | 模型对数据整体拟合的程度 |
| 影响诊断 | influence diagnostics | 检查个别观测/个体对推断的过度影响 |
| 残差 | residual | 观测值与拟合值之差 |
| 完成数据 | completed data | 观测数据 + 填补数据 |
| 联合模型 | joint model | 同时建模纵向与生存过程的模型 |
| 缺失机制的不可检验性 | non-testability of missingness | 观测似然不含敏感性参数，任何检验功效为零 |
| 数据增广 | data augmentation | MCMC 中交替抽缺失值与参数的算法 |
| 模式混合模型 | pattern-mixture model | 按缺失模式分层建模；δ 是缺失者与观测者的均值差 |

---

## 易错点

1. **把 Part VI 当应用附录**。它是全书结构的「压力测试」：前五部分的工具在这里暴露各自的假定代价。读第 22–24 章时要不断回问「用的是哪一件工具、在哪一步依赖了不可验证假定」。
2. **以为「做得好就没有缺失」**。赫尔辛基宣言的两个方向权利使缺失不可避免；NRC 的「预防」针对可避免的操作性缺失，不是退出权。
3. **把缺失比例当成偏倚的度量**。40% 的 MCAR 与 10% 的 MNAR，前者无偏只是方差大，后者可以有严重偏倚。报告要同时给比例、原因与假定。
4. **把 CC 与 MAR-MI 的一致当作正确性证据**。两个方法可能一起错，且错的方向不同（见练习 21.5）。
5. **把估计目标当作「换个说法写终点」**。它的实质是把伴发事件的处理策略显式化；策略不同，目标不同，需要的推断也不同。
6. **把设计权重与应答权重混为一谈**。设计权重是设计的确定性函数，应答权重是模型输出；两者是乘法关系，不是替代关系（图 21.3）。
7. **把「按列表删除」直接理解成「删一行」**。在调查语境中，它特指「任一变缺失即整条剔除」，与成对删除、可用个案分析相对。
8. **以为基于模型就「更高级」**。基于设计对模型误设稳健，基于模型能借辅助信息；两者是权衡，不是替代。
9. **用单一填补做诊断**。填补值顺着模型走，诊断图看不出模型偏离——这是 21.4 的循环论证（图 21.4）。
10. **以为多个填补就能「修好」诊断**。多重填补能暴露填补间变异，但不能替代对观测数据的检查；它只是让诊断的「未观测部分」变得可见。
11. **忘记诊断也要报告假定**。一份残差图背后是一个已拟合模型，模型背后是假定；诊断报告要写清「诊断的是哪个模型、在什么假定下」。
12. **把本章的「MAR 乃至 NMAR」当作主分析可以随便选**。NRC 的立场是主分析**明确写出假定**，敏感性分析覆盖偏离；不是「可以假定 NMAR」就万事大吉。
13. **在纵向 + 生存联合建模时用普通的生存残差**。删失与缺失叠加时，普通残差（如 martingale 残差）的分布会被缺失机制扭曲；Rizopoulos et al. (2010) 的 MI-based 残差正是为此设计。
14. **以为「工具够多」就解决了问题**。原书 21.2.3 的原文是「必要但不充分」；充分条件是问对问题、界定估计目标、事先规定分析。
15. **把 21.4 的「仍需更多工作」当作可以跳过第 24 章**。恰恰相反：状态未定的领域更需要知道现有方法的边界，第 24 章的价值正在于划界。

---

## 原书问题记录

1. **21.2 节把「Helsinki Convention」与「Declaration of Helsinki」混用**。正式文件是 World Medical Association 的 *Declaration of Helsinki*（赫尔辛基宣言），「Helsinki Convention」不是标准名称。本讲正文用「赫尔辛基宣言」并在引用处注明原书写法。
2. **21.2 节的文献拼写**：原书正文与参考文献都写作「Ratich」，正确拼写是 **Ratitch**（Bohdana Ratitch）；译本正文把它改成 Ratitch，参考文献却保留 Ratich，前后不一致。本讲正文统一用 Ratitch，并在术语表注明原书拼写。
3. **21.2 节说「Little and Rubin (2002)」是经典著作**，但未提 2019 年第三版（Little & Rubin 2019，Wiley）；原书 2015 年出版时第三版尚未问世，属时代限制，不算错误。
4. **21.3 节说 Rubin「发展多重填补时心中所想的对象之一就是美国人口普查」**。这是广泛流传的说法（Rubin 1978, 1987 的序言有相关表述），但「对象之一」的措辞模糊；更准确的说法是 MI 的早期动机包括普查与调查的无应答。本讲按原书转述，不把它当作史料结论。
5. **21.3 节把 list-wise 与 case-wise deletion 并列**，但两者在文献中常被当作同义词；原书没有区分。本讲在术语表注明「具体含义随文献而异」。
6. **21.4 节说「Gelman et al (2005)」**，缺「.」；参考文献列表写的是「Gelman, A., Van Mechelen, I., Verbeke, G., Heitjan, D., and Meulders, M. (2005)」，正确。正文的小遗漏不影响引用。
7. **21.4 节说 Verbeke, Molenberghs & Beunckens (2008) 讨论「仅有缺失的纵向数据」**。原文是「This is already the case for (longitudinal) data with missingness only」；「missingness only」是相对于「missingness + censoring」说的，不是「只有缺失、没有别的」的意思。中文容易误读，本讲加了限定。
8. **21.4 节对 Rizopoulos et al. (2010) 的定位**：原书说它讨论「不完全纵向数据与经删失的事件发生时间数据被同时收集」的情形；该文实际提出的是基于多重填补的残差与诊断图，方法细节远超一句话概括。本讲在 21.4.3 表里补了「MI-based 残差」。
9. **参考文献中 Little et al. (2010) 与 (2012) 的作者列表不同**：2010 是 NRC 报告（15 位作者），2012 是 NEJM 浓缩版（15 位作者但名单略有差异）。原书两处都列出，属正常，但读者容易以为是同一文献的两个版本。本讲在正文分别标注。
10. **21.2 节「paradigm shift」的措辞**：原书说「A paradigm shift has taken place」，但没有给出时间点或具体标志性文献。本讲的三次转移表（21.2.2）是**教学整理**，依据是原书前后文（早期 = 平衡与计算；二十世纪末 = 偏倚）。
11. **21.2.4 节对 ICH E9(R1) 的缺席**：原书写于 2015 年，E9(R1)（2019 定稿）尚未出台；「estimand」在书中仍是学术提法。本讲在 21.2.4 补了四要素，是**教学补充**，不是原书内容。
12. **21.1 节说 Part V「各自拥有专章」的理由是「假定在各范式之间性质不同」**。这个表述准确，但读者容易误以为 Part V 的六章与 Part II–IV 一一对应；实际对应关系是：第 16 章（似然）、第 17 章（半参数）、第 18 章（贝叶斯）、第 19 章（MI）、第 20 章（专家意见），并非每个 Part 各一章。本讲 21.1 节按原书转述，不展开对应表。
13. **21.3 节「样本权重的使用与差异性入样概率的历史同样悠久」**：这句话的时间线模糊（「同样悠久」有多久？）。本讲不追时间线，只取「两类权重的根本差异」这一论点。
14. **21.4 节说「virtually all models describe more than just the data」**：「virtually all」是强断言，但确实存在例外（例如饱和模型可以完全拟合观测数据，不「预测」未观测部分之外的任何结构）。原书的措辞是修辞性的，本讲按「几乎所有」转述并在 21.4.2 展开为三步论证。
15. **译本问题**：`chapter35.html` 的元信息页眉写「原书第 518–523 页」，这是 PDF 物理页，对应印刷页 493–498；译本 26/26 已译但只有 43 块（原书该章本来就只有 6 页正文 + 2 页参考文献），块数少是正常的，不是漏译。
16. **原书 21.2.1 节「Helsinki Convention」后紧接「The Convention allows both patients and healthy volunteer to withdraw」**：语法上「healthy volunteer」应为复数「healthy volunteers」，属原书笔误，不影响语义。

---

## 复习清单

- [ ] 我能说出 Part II–IV 按什么切分、Part V 按什么切分，并解释为什么 Part V 要给不同范式各开章。
- [ ] 我能用一句话说明「不可验证假定」的含义，并区分「还没验证」与「原则上不可验证」。
- [ ] 我能复述 Part VI 挑临床试验、抽样调查、模型诊断三个专题的理由（实质 + 方法论两类挑战）。
- [ ] 我能说出赫尔辛基宣言的两个方向权利，并解释为什么缺失在临床试验中「无法避免」。
- [ ] 我能按时间顺序说出临床缺失数据关注点的三次转移，并各举一个方法例子。
- [ ] 我能说明「范式转变」具体转变了什么，以及为什么「工具箱够宽」仍不充分。
- [ ] 我能用四要素（人群、变量、伴发事件、汇总）写一个估计目标，并说明伴发事件策略如何决定缺失处理。
- [ ] 我能复述 NRC 报告的三条贡献，并解释「MAR 乃至 NMAR」的措辞为什么不等于「随便假定」。
- [ ] 我能说出 CC、LOCF、MAR-MI、δ-MI 各自隐含的假定，并用图 21.2 或 R 输出说明偏倚方向。
- [ ] 我能解释为什么 CC 与 MAR-MI 可能一起错（截断偏差 vs 模型偏差）。
- [ ] 我能说出调查领域为什么缺失比例可能极高，以及 list-wise/case-wise deletion 的语境含义。
- [ ] 我能对比基于设计与基于模型两条路线（随机性来源、推断对象、权重地位、优缺点）。
- [ ] 我能用两层算术说明设计权重与应答权重是乘法关系，并解释「仅设计权重」何时无偏。
- [ ] 我能说明设计权重「已知」而应答权重「未知且只能部分验证」的确切含义。
- [ ] 我能说出常规模型诊断的两个方向（整体拟合、个案影响），并解释它们共同的前提「数据完整可观察」。
- [ ] 我能用 $f(Y_{\text{mis}}\mid Y_{\text{obs}})$ 写出「填补后用完成数据诊断」的循环论证。
- [ ] 我能说出 Gelman et al. (2005) 为什么用**多个**完成数据集，以及这如何部分破解循环论证。
- [ ] 我能说出纵向 + 生存联合建模下诊断问题的来源，以及 Rizopoulos et al. (2010) 的贡献。
- [ ] 我能把 21.2–21.4 的三个压力点分别对应到第 22、23、24 章。
- [ ] 我能说出第 23 章预告的三个技术难点（权重与模型、方差估计、Rubin 规则修正）。
- [ ] 我能解释为什么第 24 章是「当前最新状况」而非定论。
- [ ] 我能说出本章 R 复算三段各自验证了什么、各自的局限是什么（确定性算术 vs 模拟 vs 模拟）。
- [ ] 我能指出原书问题记录中至少三条（例如 ICC 类问题不适用于本章，但 21.2 的文献拼写、21.4 的「missingness only」措辞）。
- [ ] 我能把本章的一句话总结成「不可验证假定在三种信息约束下的三种形态」。

> **下一讲**：[第 22 章　临床试验中的缺失数据](22-clinical-trials.html) —— Mallinckrodt 把 21.2 的「估计目标 + 主分析 + 敏感性分析」展开成一套可操作的流程：NRC 建议、ICH E9(R1) 之前的多重填补策略、以及一个完整的纵向试验案例。
