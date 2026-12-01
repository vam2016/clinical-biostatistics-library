# 第 15 章　敏感性分析：导论与概述

> 原书第 15 章，印刷页 319–324（PDF 物理页 344–349）。作者：Geert Molenberghs（哈瑟尔特大学与鲁汶天主教大学）、Geert Verbeke（鲁汶天主教大学与哈瑟尔特大学）、Michael G. Kenward（伦敦卫生与热带医学院）。
> 这是第 5 部分「敏感性分析」的**导论**，只有约 6 页：它先说明为什么 MAR 假定无法由数据检验（「每个 NMAR 模型都有拟合相同的 MAR 对应物」），再给出敏感性分析的非正式定义与几种基本形式（多模型、转折点），最后按参数模型（选择模型、模式混合、共享参数、潜在类别混合）与半参数（WGEE、可解释删失）两条路线，预告第 16–20 章的内容。
> 本章**没有编号公式、没有表格、没有数据集**；本讲的 R 复算为教学构造，用来说明「观测拟合相同、预测分布不同」和「转折点/无知区间」。

## 学习目标

读完这一讲，你应该能够：

1. 说出 MAR 与 NMAR 为什么**无法从数据中区分**，并复述「每个 NMAR 模型都有拟合相同的 MAR 对应物」的直觉。
2. 解释「对预测分布的敏感性」：同样的观测拟合，如何导致不同的未观测数据分布与不同结论。
3. 给出敏感性分析的非正式定义（同时考虑多个模型，和/或用诊断工具进一步考察一个模型）。
4. 区分敏感性分析的三种基本形式：拟合一组合理的 NMAR 模型、主分析加修改版本、转折点分析。
5. 说出「修改基本模型」的四种思路：缺失过程对结局/协变量的依赖、选择模型对模式混合、分布假定、影响分析。
6. 区分参数框架下的三类模型（选择模型 SeM、模式混合 PMM、共享参数 SPM），并说明它们各自如何表达偏离 MAR。
7. 说明共享参数模型为什么「按构造」对应 NMAR，以及它的强参数假定（共享随机效应正态）为什么加剧敏感性。
8. 说出半参数框架的核心 WGEE，以及敏感性参数 $\tau$、可解释删失（$\tau=0$）与序贯 MAR 的关系。
9. 解释可解释删失与无知区间（interval of ignorance）的相似之处，以及它与模式混合模型的联系。
10. 说明多重填补为什么是构造基于 PMM 的敏感性分析的便捷工具，以及这在第 19 章的位置。
11. 用 R 复算演示「delta 变化时观测对数似然不变、总体效应改变」。
12. 用转折点与无知区间描述「结论在什么假定下翻转」。

## 先修检查

- **第 1–3 章**：MAR/MCAR/NMAR、可忽略性、似然与贝叶斯框架下的有效分析。本章默认这些已掌握。
- **第 4 章**：选择模型、模式混合模型、共享参数模型的三种分解。本章会直接引用，不再推导。
- **第 8–9 章**：IPW、双重稳健、半参数效率。本章 15.4 只作高层次概述。
- **第 11–14 章**：MI 与 FCS。本章 15.3 提到 MI 可作为 PMM 敏感性分析的工具。
- **R**：本章 R 复算只用 base R（无额外包），脚本 `code/chapter-15.R` 已实际运行。

本章的主线可以概括为：**MAR 是一个假定，不是一个可以检验的结论。** 数据只能告诉你「观测部分拟合得好不好」，不能告诉你「缺失部分长什么样」。敏感性分析不是要「证明」NMAR 不存在，而是把「结论依赖哪个不可检验的假定、依赖到什么程度」摆到台面上。转折点与无知区间是这一思路最直白的量化。

---

## 15.1 敏感性

第 1 章与第 3 章已经说明：在给定 MAR 机制、并满足温和正则性条件下，可在似然或贝叶斯框架内得到**忽略缺失机制的有效分析**。对简单的非似然频率学派推断，则需要更严格的 MCAR 假定。

但有一大类**修正的频率学派方法**在 MAR 下同样有效：

- 逆概率加权（IPW）与双重稳健的半参数方法（Robins, Rotnitzky, and Zhao 1994；Bang and Robins 2005），见第 8、9 章；
- 半参数与其他频率学派方法可与多重填补结合，得到 MAR 下成立的推断（本书第 4 部分）。

这些方法在标准软件中的实现正越来越多地出现。由此带来的一层含义是：**MAR 之下有一大范围的可能分析可供使用**。

然而这并不消除围绕 MAR 这个关键假定的问题：

1. 实践中永远无法完全排除 NMAR；NMAR 下需要对缺失机制作显式或隐式建模才能给出有效推断。
2. 数据本身不提供建模所需的全部信息（Jansen et al. 2006）。
3. **不同的 NMAR 模型可以对观测数据给出完全相同的拟合，却对未观测数据蕴含颇为不同的含义**，从而导出不同结论（Molenberghs et al. 2008）。
4. 因此结论可能至关重要地依赖于**无法从手头数据评估的假定**：没有额外信息，只能凭模型对观测数据的拟合来区分它们，而成整类的模型彼此无从分辨。
5. 换言之，**拟合优度工具本身永远无法为在这些模型之间作选择提供充分手段**，进而无法在不同可能结论的统计合理性之间作选择。

作者把这一点称为对所谓**预测分布**（predictive distribution）的敏感性——即给定已观测数据时未观测数据的条件分布。一个重要推论是：**人们无法确切地区分 MAR 模型与 NMAR 模型**（Molenberghs et al. 2008）。

> **教学补充 15.A　为什么「拟合相同」会成立？** 在似然框架下，观测数据的似然是 $f(Y^o\mid\theta)=\int f(Y^o,Y^m\mid\theta)\,\mathrm{d}Y^m$。缺失值 $Y^m$ 被积分掉，所以任何两个对 $f(Y^o\mid\theta)$ 给出相同值的模型，在观测数据上不可区分。MAR 与 NMAR 的区别恰恰在于 $f(Y^m\mid Y^o,\theta)$（预测分布），而它从不进入观测似然。这就是「同样的拟合、不同的预测」的数学根源。

---

## 15.2 敏感性分析

上述问题环绕着含缺失数据建模中不可避免的歧义，已促成广泛共识：**敏感性分析是这类建模程序的重要组成部分**。

**非正式定义：** 敏感性分析是**同时考虑若干个统计模型**的分析，和/或**借助专门工具（如诊断测度）对某个统计模型作进一步考察**的分析。

这些备选模型可以以多种方式纳入，例如按不同的假定数据生成机制。定义宽松而一般，为各种潜在进路留下空间。三种最基本的形式：

1. **拟合一组合理的（NMAR）模型**：选若干个都被认为合乎情理的模型，看结论是否稳定。
2. **主分析 + 修改版本**：在一个首选（主）分析之外补充一系列修改版本；结论在这一范围内稳定到什么程度，就表明我们在多大程度上可以信任它们。
3. **转折点分析（tipping point analysis）**：在某个关键定量假定上找出一个边界，**越过它结论就会以实质上有重大意义的方式改变**。

对基本模型的修改可以以各种方式构想：

- 考虑缺失数据过程**对结局和/或协变量**的各种依赖形式；
- 在基于选择模型的分析之外，补上一个或数个**模式混合框架**内的分析；
- 改动模型所依据的**分布假定**。

作者明确说：要针对所有可能的缺失数据设定给出尽善尽美的敏感性分析综述，既不可能，也未必可取；这一领域研究非常活跃且历史尚短，备选方案已相当广泛，未来几乎肯定还会有新方案出现。

### 交互演示：图 15.1　同样的观测拟合，不同的预测

```html
<div class="viz" data-viz>
  <div class="viz-head">
    <p class="viz-title">图 15.1　敏感性参数 δ 与治疗效应</p>
    <p class="viz-sub">教学构造（与 R 复算第 1 节同一设定：A 组 200 人全观测，B 组 200 人缺失 40%）。拖动 δ：B 组缺失者的均值比观测者低 δ。观测数据的似然始终不变，但总体治疗效应与区间随 δ 移动。</p>
  </div>
  <div class="viz-body">
    <div class="viz-controls">
      <div class="ctl">
        <label for="d151">敏感性参数 δ：<output id="d151-out">0.00</output></label>
        <input type="range" id="d151" min="0" max="1.5" step="0.05" value="0">
      </div>
    </div>
    <div id="fig151"></div>
    <div class="viz-readout" id="readout151"></div>
    <div class="viz-legend">
      <span class="item"><span class="swatch" style="background:var(--series-1)"></span>治疗效应</span>
      <span class="item"><span class="swatch" style="background:var(--series-2)"></span>95% 区间</span>
    </div>
  </div>
</div>
<script>
(function () {
  var MA = -0.005, MB = 0.347, SE = 0.1185, NBO = 115, NBM = 85, NB = 200;
  function effect(delta) {
    var overallB = (NBO * MB + NBM * (MB - delta)) / NB;
    return overallB - MA;
  }
  function init() {
    var host = document.getElementById("fig151");
    var s = document.getElementById("d151");
    var out = document.getElementById("d151-out");
    var readout = document.getElementById("readout151");
    if (!host || !s || !window.MDM) return;

    function draw() {
      var d = parseFloat(s.value);
      out.textContent = d.toFixed(2);
      var C = new MDM.Chart(host, {
        height: 330,
        margin: { top: 24, right: 24, bottom: 54, left: 58 },
        xDomain: [0, 1.5],
        yDomain: [-0.6, 0.8],
        xTicks: 5, yTicks: 5,
        xLabel: "敏感性参数 δ", yLabel: "治疗效应"
      });
      C.setScales([0, 1.5], [-0.6, 0.8]).axes();
      C.hline(0, { color: "var(--ink-3)", dash: "5 4" });

      var lo = [], hi = [], mid = [];
      for (var dd = 0; dd <= 1.5001; dd += 0.02) {
        var e = effect(dd);
        lo.push([dd, e - 1.96 * SE]);
        hi.push([dd, e + 1.96 * SE]);
        mid.push([dd, e]);
      }
      C.line(lo, { color: "var(--series-2)", width: 1.6, dash: "4 4" });
      C.line(hi, { color: "var(--series-2)", width: 1.6, dash: "4 4" });
      C.line(mid, { color: "var(--series-1)", width: 2.4 });
      C.vline(d, { color: "var(--line-strong)", dash: "4 4" });

      var e0 = effect(d);
      readout.innerHTML = "δ = " + d.toFixed(2) +
        "：总体治疗效应 " + e0.toFixed(3) +
        "，95% 区间 [" + (e0 - 1.96 * SE).toFixed(3) + ", " + (e0 + 1.96 * SE).toFixed(3) + "]" +
        "。" + (e0 - 1.96 * SE > 0 ? " 区间不含 0。" : " 区间含 0。") +
        " 观测数据的对数似然（-454.683）不随 δ 变化——缺失值不进入似然，这正是「拟合相同、预测不同」。";
    }

    s.addEventListener("input", draw);
    draw();
  }

  (window.__viz = window.__viz || []).push(init);
})();
</script>
```

图 15.1 的读法：横轴是敏感性参数 δ（B 组缺失者比观测者差多少），纵轴是治疗效应。蓝线随 δ 下降，两条橙虚线是 95% 区间。δ 从 0 增到约 0.28 时，区间开始包含 0；δ 增到约 0.83 时，点估计本身变成 0。**这条曲线上的每一个点都对应同一个观测数据拟合**：数据无法告诉你应该停在哪一个 δ。

---

## 15.3 参数模型的敏感性分析

全参数设定下敏感性分析的早期文献：Nordheim (1984)、Little (1994)、Rubin (1994)、Laird (1994)、Vach and Blettner (1995)、Fitzmaurice, Molenberghs, and Lipsitz (1995)、Molenberghs et al. (1999)。其中许多是权宜（ad hoc）方法，但依然有用；非正式敏感性分析是不完全数据分析中不可或缺的一步，但拥有更正式的框架仍值得。

两类方法之间有相当清楚的划分：

- **完全参数化模型**：大体落在第 4 章的选择模型、模式混合模型、共享参数模型框架内；
- **半参数或受限矩方法**：如第 8 章所发展者。

两种进路中，敏感性分析的**主导主题都是刻画对 MAR 的偏离**。半参数设定下，关于观测数据的分布假定被压到最低，这对 MAR 的隐式刻画不无影响；但两种进路都有一项共同要求：**精心构造那些无法仅凭数据证成的 NMAR 模型特征**。

**实质性参数与敏感性参数的分野。** 在一些例子中（Scharfstein, Rotnitzky, and Robins 1999；Daniels and Hogan 2008），完全可从观测数据估计的实质模型参数，与数据对其一无所知、却经精心界定的敏感性参数之间，存在截然的分野。在另一些例子中（Kenward 1998），这一区分不那么清晰。

### 15.3.1 三种参数框架

**（一）选择模型（SeM）：通过缺失机制本身表达偏离。**

在机制的模型中纳入参数，把缺失概率与可能未被观测的变量取值联系起来。选择模型是天然框架；敏感性通过变动这些**支配偏离 MAR 程度的参数**来探究。第 16 章描述此类方法。

**（二）模式混合模型（PMM）：通过未观测数据的统计行为间接表达偏离。**

MAR 下，未观测数据在给定「始终可观测数据」时的条件行为，无论缺失与否都相同。**在缺失部分与观测部分之间引入这些条件分布的差异，就制造出一个 NMAR 机制。** PMM 是天然归属。

一些作者把 PMM 视为选择模型的有益对照：既可基于两种不同建模策略回答同一科学问题（如边际治疗效应或时间演变），也可用 PMM 结果补充选择模型结果以获得额外洞见。PMM 敏感性分析在第 16 章讨论，贝叶斯范式下见第 18 章。

**多重填补**虽非严格必需，却已被证明是构造基于 PMM 的敏感性分析的便捷工具（Thijs et al. 2002；Kenward, Molenberghs, and Thijs 2003）；因此第 19 章会在 MI 背景下再遇这类方法。

**（三）共享参数模型（SPM）：通过潜变量联系结局与缺失。**

SPM 按构造通常对应 NMAR 机制，因为存在**潜的、未观测的变量**把结局与缺失机制联系起来。它在结构方程模型框架内有长期使用历史（Muthén, Kaplan, and Hollis 1987），对处理**非单调缺失**尤为便利。

但 SPM 建立在非常强的参数假定之上，例如共享随机效应的正态性，这**加剧了 NMAR 模型对底层假定的潜在敏感性**：

- Tsonaka, Verbeke, and Lesaffre (2009) 给出综述，考虑对共享参数不作任何参数假定的 SPM；
- Rizopoulos, Verbeke, and Molenberghs (2007) 对这些参数假定之下的敏感性作了理论评估；
- Beunckens et al. (2007) 提出**潜在类别混合模型**，融合 SeM、PMM 与 SPM 的框架；SeM 与潜在类别混合模型在第 16 章讨论。

**（四）补充进路：影响分析。**

除了对潜在 NMAR 机制作显式建模，还可量化**一个或少数几个观测**对实质结论的影响（Verbeke et al. 2001；Copas and Li 1997；Troxel, Harrington, and Lipsitz 1998）。这类方法在 16.5 节讨论。

---

## 15.4 半参数设定下的敏感性分析

在半参数范式内，**加权广义估计方程（WGEE）**（Robins, Rotnitzky, and Zhao 1994；Robins and Rotnitzky 1995）居于核心地位。

- 要点不在对结局过程与缺失过程**联合建模**，而在对受试者贡献施以**逆概率加权**；
- 权重由影响缺失的因素（协变量与已观测结局）设定。

这些概念在 Robins, Rotnitzky, and Scharfstein (1998) 与 Scharfstein, Rotnitzky, and Robins (1999) 中发展。Robins, Rotnitzky, and Scharfstein (2000) 与 Rotnitzky et al. (2001) 用这一框架做敏感性分析：

- 允许退出机制通过一个**不可识别的敏感性参数**依赖于可能未被观测的结局；
- 记该参数为 $\tau$；重要特例 $\tau=0$ 称为**可解释删失**（explainable censoring），它本质上是 **MAR 的序贯版本**；
- 给定 $\tau$，关键参数（如治疗效应）可识别；改变 $\tau$ 即可评估敏感性。

**与无知区间的相似：** 这一做法与**无知区间**（interval of ignorance）概念（16.5 节）有相似之处：两者都给出「在一组不可检验的假定下，结论可能落在什么范围」。

**与 PMM 的联系：** 对到给定时刻 $t-1$ 具有相同观测历史的受试者，在 $t$ 时刻因某一给定原因退出者的分布，与在 $t$ 时刻仍留在研究中的受试者的分布**相关联**。这正是模式混合的思路：按缺失模式分层，再对层间关系作假定。

半参数设定下的敏感性分析在第 17 章讨论。

**结语：** 如本章开头所论证，当计划收集的数据至少有一部分缺失时，**尽可能多地利用实质知识就比平常更为紧要**。专家知识的使用在第 20 章讨论。

### 交互演示：图 15.2　转折点与无知区间

```html
<div class="viz" data-viz>
  <div class="viz-head">
    <p class="viz-title">图 15.2　转折点、无知区间与「结论翻转」</p>
    <p class="viz-sub">同一组教学数据（R 复算第 1、2 节）。拖动 δ 或点击预设，查看点估计、95% 区间与两个转折点：区间开始含 0（δ≈0.28）、点估计变为 0（δ≈0.83）。阴影是 δ∈[0,1] 时的无知区间。</p>
  </div>
  <div class="viz-body">
    <div class="viz-controls">
      <div class="ctl">
        <label for="d152">敏感性参数 δ：<output id="d152-out">0.00</output></label>
        <input type="range" id="d152" min="0" max="1.5" step="0.01" value="0">
      </div>
      <div class="ctl">
        <label>预设</label>
        <div class="btn-row">
          <button type="button" class="btn" data-d="0">0（MAR）</button>
          <button type="button" class="btn" data-d="0.281">区间含 0</button>
          <button type="button" class="btn" data-d="0.828">效应为 0</button>
          <button type="button" class="btn" data-d="1">δ = 1</button>
        </div>
      </div>
    </div>
    <div id="fig152"></div>
    <div class="viz-readout" id="readout152"></div>
    <div class="viz-legend">
      <span class="item"><span class="swatch" style="background:var(--series-1)"></span>治疗效应</span>
      <span class="item"><span class="swatch" style="background:var(--series-2)"></span>95% 区间</span>
      <span class="item"><span class="swatch" style="background:var(--series-4)"></span>无知区间（δ∈[0,1]）</span>
    </div>
  </div>
</div>
<script>
(function () {
  var MA = -0.005, MB = 0.347, SE = 0.1185, NBO = 115, NBM = 85, NB = 200;
  var TIP0 = 0.828, TIPSIG = 0.281;
  function effect(delta) {
    return (NBO * MB + NBM * (MB - delta)) / NB - MA;
  }
  function init() {
    var host = document.getElementById("fig152");
    var s = document.getElementById("d152");
    var out = document.getElementById("d152-out");
    var readout = document.getElementById("readout152");
    if (!host || !s || !window.MDM) return;

    function draw() {
      var d = parseFloat(s.value);
      out.textContent = d.toFixed(2);
      var C = new MDM.Chart(host, {
        height: 360,
        margin: { top: 24, right: 26, bottom: 54, left: 58 },
        xDomain: [0, 1.5],
        yDomain: [-0.7, 0.8],
        xTicks: 5, yTicks: 5,
        xLabel: "敏感性参数 δ", yLabel: "治疗效应"
      });
      C.setScales([0, 1.5], [-0.7, 0.8]).axes();

      // 无知区间：δ∈[0,1] 的效应范围
      var e1 = effect(1), e0 = effect(0);
      C.rect(0, Math.min(e1, e0), 1, Math.abs(e0 - e1),
             { color: "var(--series-4)", opacity: 0.14 });
      C.hline(0, { color: "var(--ink-3)", dash: "5 4" });

      var mid = [], lo = [], hi = [];
      for (var dd = 0; dd <= 1.5001; dd += 0.02) {
        var e = effect(dd);
        mid.push([dd, e]);
        lo.push([dd, e - 1.96 * SE]);
        hi.push([dd, e + 1.96 * SE]);
      }
      C.line(lo, { color: "var(--series-2)", width: 1.5, dash: "4 4" });
      C.line(hi, { color: "var(--series-2)", width: 1.5, dash: "4 4" });
      C.line(mid, { color: "var(--series-1)", width: 2.4 });

      C.vline(TIP0, { color: "var(--series-4)", dash: "3 4", label: "效应为 0" });
      C.vline(TIPSIG, { color: "var(--series-3)", dash: "3 4", label: "区间含 0" });
      C.dots([[d, effect(d)]], { color: "var(--series-1)", r: 5 });

      var eD = effect(d);
      var loD = eD - 1.96 * SE, hiD = eD + 1.96 * SE;
      readout.innerHTML = "δ = " + d.toFixed(2) +
        "：效应 " + eD.toFixed(3) +
        "，区间 [" + loD.toFixed(3) + ", " + hiD.toFixed(3) + "]。 " +
        (loD > 0 ? "结论：显著为正。" : (hiD < 0 ? "结论：显著为负。" : "结论：不显著。")) +
        " 无知区间（阴影）是 δ∈[0,1] 时效应的范围 [" + Math.min(e0, e1).toFixed(3) +
        ", " + Math.max(e0, e1).toFixed(3) + "]。转折点告诉你「假定要走到多远，结论才翻转」。";
    }

    s.addEventListener("input", draw);
    var btns = document.querySelectorAll("#fig152 ~ * [data-d], [data-d]");
    for (var i = 0; i < btns.length; i++) {
      btns[i].addEventListener("click", function () {
        s.value = this.getAttribute("data-d");
        draw();
      });
    }
    draw();
  }

  (window.__viz = window.__viz || []).push(init);
})();
</script>
```

图 15.2 的读法：阴影是「δ 在 0 到 1 之间」时治疗效应能取到的范围——**无知区间**。两条竖线标出两个转折点：δ≈0.28 时 95% 区间开始包含 0（不再显著），δ≈0.83 时点估计本身降到 0。转折点分析的价值不在于「δ 等于多少」，而在于把「结论要翻转，需要多大的偏离」明确说出来，让读者自己判断这个偏离是否可信。

---

## 教学补充 15.B　把这些概念放到一条链上

第 5 部分的五章可以按「假定在哪里、敏感性参数在哪里」排成一条链：

| 章 | 视角 | 敏感性以什么形式出现 |
|---|---|---|
| 15 | 导论 | 多模型、转折点、无知区间 |
| 16 | 似然 | 选择模型/模式混合/SPM 的参数；局部影响 |
| 17 | 半参数 | WGEE 的 $\tau$；可解释删失；指数倾斜 |
| 18 | 贝叶斯 | 先验对未观测数据的角色；先验敏感性 |
| 19 | MI | δ-adjustment、模式混合的 MI 实现；NARFCS |
| 20 | 专家意见 | 把 $\delta$ 的先验/范围从专家处提炼 |

一个反复出现的结构是：

$$
\underbrace{\text{观测数据}}_{\text{可检验}}\quad\big|\quad
\underbrace{\text{敏感性参数}}_{\text{不可检验，需外推}}
$$

第 16–19 章的区别，主要在于把敏感性参数放在机制的哪一个位置（选择模型：缺失概率；模式混合：缺失与观测的条件分布差；半参数：$\tau$；MI：δ-adjustment），而不在于「要不要做敏感性分析」。

---

## 案例：一个两臂试验的敏感性分析

原书本章没有数据集。本讲构造一个最小的两臂试验：

- A 组 200 人，结局全观测，$Y\sim\mathrm{N}(0,1)$；
- B 组 200 人，$Y\sim\mathrm{N}(0.4,1)$，40% 的结局缺失（MCAR）；
- 分析模型：两组均值差（治疗效应）。

关键点：**缺失值不进入观测似然**，所以无论缺失者的真实均值是多少，观测数据的对数似然都相同。取敏感性参数 $\delta$ = 「B 组缺失者的均值比观测者低多少」，则总体治疗效应随 $\delta$ 线性下降。R 复算给出：$\delta=0$ 时效应 0.352（区间 [0.119, 0.584]）；$\delta=0.5$ 时 0.139（[−0.093, 0.371]）；$\delta=1$ 时 −0.073（[−0.306, 0.159]）。转折点：区间含 0 的 $\delta\approx0.281$，效应为 0 的 $\delta\approx0.828$。

**所有数值都是教学构造，不是原书数据。**

## R 复算

脚本 `code/chapter-15.R` 已在 R 4.6.0（base R）下实际运行（exit 0）。以下为**本次运行的逐字输出**：

```text
== 1. 相同的观测拟合，不同的预测：一个两臂试验 ==
A 组均值 -0.005（n=200）；B 组观测均值 0.347（n=115，缺失 85）
观测数据的对数似然（正态拟合）：-454.683
观测数据 SE（近似）：0.1185

设敏感性参数 delta：B 组缺失者的均值比观测者低 delta。
delta    B 总体均值 治疗效应    95%下限    95%上限
0.00            0.347        0.352        0.119        0.584
0.25            0.240        0.245        0.013        0.478
0.50            0.134        0.139       -0.093        0.371
0.75            0.028        0.033       -0.199        0.265
1.00           -0.078       -0.073       -0.306        0.159
说明：delta 改变时，观测数据的对数似然完全不变（缺失值不进入似然）；
      但总体治疗效应从约 0.4 降到约 0，置信区间跨过 0。

== 2. 转折点与无知区间 ==
效应变为 0 的转折点 delta* = 0.828
95% 区间开始包含 0 的 delta = 0.281
delta 在 [0,1] 内时，治疗效应的无知区间：[-0.073, 0.352]
说明：转折点/无知区间把「结论在什么假定下翻转」摆到台面上；
      它们不告诉你 delta 的真实值，只告诉你结论对 delta 的依赖程度。
```

### 结果解读

- **观测拟合不变。** 对数似然 −454.683 只由观测值计算，$\delta$ 不在其中。这不是数值巧合，而是似然的结构：缺失值被积分掉。
- **预测随 $\delta$ 变。** 治疗效应从 0.352 降到 −0.073，区间从「显著为正」变为「含 0」再变为「显著为负」（$\delta$ 更大时）。
- **两个转折点含义不同。** $\delta\approx0.281$ 是「不再显著」的边界；$\delta\approx0.828$ 是「点估计为 0」的边界。前者对结论的威胁更现实；后者说明要完全推翻方向，需要相当大的偏离。
- **无知区间 [−0.073, 0.352]。** 它把「$\delta$ 在 0 到 1 之间」这一整族假定下的效应范围一次给出，比单点敏感性分析更完整，但仍依赖「$\delta$ 不超过 1」这一外层假定。
- **这些数字不能回答「$\delta$ 是多少」。** 这正是 15.1 的论点：数据不能区分 MAR 与 NMAR；敏感性分析只量化依赖程度，不消除歧义。

**与软件的关系。** 本章没有指定软件；第 19 章会用 mice 等工具实现 δ-adjustment 与 NARFCS。本讲只用 base R，避免让工具细节掩盖概念。

---

## 练习

<div class="exercise">
<div class="ex-num">练习 15.1　为什么无法区分 MAR 与 NMAR</div>
<p>用观测似然的表达式说明：为什么两个不同的 NMAR 模型可以给出相同的观测拟合？「预测分布」在其中扮演什么角色？</p>
<details><summary>展开答案</summary>
<div><p>观测似然 $f(Y^o\mid\theta)=\int f(Y^o,Y^m\mid\theta)\,\mathrm{d}Y^m$ 对缺失值积分，缺失值不进入。若两个模型（例如一个 MAR、一个 NMAR）对 $f(Y^o\mid\theta)$ 给出相同值，观测数据就无法区分它们。它们的分歧在预测分布 $f(Y^m\mid Y^o,\theta)$，而这一分布从不进入观测似然。Molenberghs et al. (2008) 证明每个 NMAR 模型都有一个拟合相同的 MAR 对应物。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 15.2　敏感性分析的定义</div>
<p>给出敏感性分析的非正式定义，并说明三种基本形式各适合回答什么问题。</p>
<details><summary>展开答案</summary>
<div><p>定义：同时考虑若干统计模型，和/或用专门工具（诊断测度）进一步考察一个模型。三种形式：(1) 拟合一组合理的 NMAR 模型——看结论在一组可信模型下是否稳定；(2) 主分析加修改版本——看结论对一系列修改的稳健性；(3) 转折点分析——找出使结论实质改变的边界。前者适合「有多种合理机制」的情形，后者适合「需要一个可解释的阈值」的情形。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 15.3　三种参数框架</div>
<p>选择模型、模式混合模型、共享参数模型各自如何表达偏离 MAR？哪一种按构造就对应 NMAR？</p>
<details><summary>展开答案</summary>
<div><p>选择模型：在缺失机制模型中纳入参数，把缺失概率与可能未观测的取值联系起来；敏感性通过变动这些参数探究。模式混合：在缺失部分与观测部分之间引入条件分布的差异（MAR 下二者相同）。共享参数模型：通过潜变量把结局与缺失机制联系起来，按构造通常对应 NMAR，且因共享随机效应正态等强假定而更敏感。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 15.4　共享参数模型为什么更敏感</div>
<p>SPM 的强参数假定为什么「加剧」敏感性？Tsonaka et al. (2009) 与 Rizopoulos et al. (2007) 各自做了什么？</p>
<details><summary>展开答案</summary>
<div><p>SPM 依赖共享随机效应的分布假定（如正态性）；NMAR 推断本就依赖不可检验的假定，再叠加分布假定，结论对假定的依赖更重。Tsonaka et al. (2009) 提出对共享参数不作参数假定的半参数 SPM；Rizopoulos et al. (2007) 对随机效应误设下的敏感性作了理论评估。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 15.5　可解释删失</div>
<p>什么是可解释删失（$\tau=0$）？它为什么是「MAR 的序贯版本」？它与无知区间有什么相似？</p>
<details><summary>展开答案</summary>
<div><p>在 WGEE 敏感性分析中，$\tau$ 度量退出机制对未观测结局的依赖；$\tau=0$ 表示给定观测历史后，退出与未观测结局无关，即每个时刻的退出是随机的——这正是 MAR 的序贯版本。与无知区间的相似：两者都在一组不可检验的假定（$\tau$ 的范围）下给出结论的范围。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 15.6　转折点的计算</div>
<p>若 $m_B=0.347$、$m_A=-0.005$、缺失比例 $\pi=85/200$、SE $=0.1185$，求「效应为 0」与「区间含 0」的两个转折点（用本讲公式），并解释二者为何不同。</p>
<details><summary>展开答案</summary>
<div><p>效应 $=(m_B-m_A)-\pi\delta$；令其为 0 得 $\delta^*=0.352/0.425=0.828$。令区间下限 $=0$ 得 $\delta=(0.352-1.96\times0.1185)/0.425=0.281$。前者是点估计归零，后者是区间刚好触及 0；后者更早发生，因为区间有宽度。两个转折点回答不同问题：「效应估计为 0」vs「不再显著」。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 15.7　无知区间</div>
<p>本讲的无知区间是 [−0.073, 0.352]。它是怎么算的？它依赖哪些外层假定？</p>
<details><summary>展开答案</summary>
<div><p>取 $\delta\in[0,1]$，代入效应 $=0.352-0.425\delta$，得端点 0.352 与 −0.073。它依赖：(1) $\delta$ 的范围 [0,1] 是合理的；(2) 缺失值只影响 B 组均值、不影响其他参数；(3) SE 近似不变。范围本身是外层假定，换一个范围就得到不同的无知区间。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 15.8　MI 与 PMM 敏感性分析</div>
<p>为什么 MI 是构造基于 PMM 的敏感性分析的便捷工具？它在第 19 章会以什么形式出现？</p>
<details><summary>展开答案</summary>
<div><p>PMM 按缺失模式分层，每层有自己的参数；MI 天然适合「按模式生成多套填补」，再把层间差异（敏感性参数）体现在填补值上。Thijs et al. (2002) 与 Kenward et al. (2003) 描述了这种做法。第 19 章会以 δ-adjustment、NARFCS 等形式出现：先按 MAR 填补，再对缺失值施加 δ 调整，重复得到多套数据。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 15.9　影响分析</div>
<p>局部影响分析与「拟合多个 NMAR 模型」有何不同？它回答的是哪个问题？</p>
<details><summary>展开答案</summary>
<div><p>拟合多个 NMAR 模型是「在模型空间中移动」，看结论如何变；局部影响分析是「在数据点上扰动」，看一个或少数观测对结论的影响（Verbeke et al. 2001；Copas and Li 1997；Troxel et al. 1998）。后者回答「结论是否被个别点主导」，是敏感性分析的互补进路，见 16.5 节。</p></div>
</details>
</div>

<div class="exercise">
<div class="ex-num">练习 15.10　设计一个敏感性分析</div>
<p>某临床试验主要终点缺失 25%，申办方希望「证明」MAR 成立。你会如何设计敏感性分析？至少说出三个步骤，并说明为什么不能「证明」MAR。</p>
<details><summary>展开答案</summary>
<div><p>步骤示例：(1) 主分析用 MAR 下的 MI，并纳入与缺失相关的辅助变量；(2) 拟合一组合理的 NMAR 模型（选择模型的不同依赖强度、PMM 的不同层间差），报告结论范围；(3) 做转折点分析，报告「结论翻转需要多大的偏离」；(4) 用专家意见为 δ 设定范围（第 20 章）。不能「证明」MAR，因为 MAR 与 NMAR 在观测数据上不可区分（15.1）；敏感性分析只能量化依赖，不能消除歧义。</p></div>
</details>
</div>

---

## 英汉术语

| 中文 | English | 说明 |
|---|---|---|
| 敏感性分析 | sensitivity analysis | 同时考虑多个模型或用诊断工具考察一个模型 |
| 预测分布 | predictive distribution | 给定观测数据时未观测数据的条件分布 |
| 转折点分析 | tipping point analysis | 找出使结论实质改变的假定边界 |
| 无知区间 | interval of ignorance | 一组不可检验假定下结论的范围 |
| 选择模型 | selection model (SeM) | 对缺失机制建模 |
| 模式混合模型 | pattern-mixture model (PMM) | 按缺失模式分层建模 |
| 共享参数模型 | shared-parameter model (SPM) | 用潜变量联系结局与缺失 |
| 潜在类别混合模型 | latent-class mixture model | 融合 SeM/PMM/SPM 的框架 |
| 加权广义估计方程 | weighted GEE (WGEE) | 逆概率加权的半参数方法 |
| 可解释删失 | explainable censoring | $\tau=0$，序贯 MAR |
| 敏感性参数 | sensitivity parameter | 不可识别、需外推的参数 |
| 局部影响 | local influence | 个别观测对结论的影响 |
| 全局影响 | global influence | 删除观测后的影响 |
| 实质模型参数 | substantive model parameter | 可从观测数据估计的参数 |
| 非单调缺失 | non-monotone missingness | 缺失模式不呈阶梯状 |

---

## 易错点

1. **把 MAR 当可检验的假定。** 数据只能检验观测拟合，不能区分 MAR 与 NMAR（Molenberghs et al. 2008）。
2. **以为拟合好就说明模型对。** 不同 NMAR 模型可给出相同拟合；拟合优度不能选择它们。
3. **把敏感性分析等同于「多跑几个模型」。** 它还需要明确敏感性参数、范围与结论翻转的边界。
4. **转折点与「区间含 0」混为一谈。** 前者是点估计归零，后者是显著性边界，二者不同。
5. **无知区间当成置信区间。** 它反映的是假定范围，不是抽样不确定性。
6. **以为 SPM 更「高级」所以更可靠。** SPM 的强参数假定会加剧敏感性。
7. **把 $\tau=0$ 当成「没有缺失」。** 它是序贯 MAR，仍可能有缺失，只是退出与未观测结局无关。
8. **用 PMM 结果替代选择模型结果。** 二者是互补视角，不是替代。
9. **敏感性分析只做一次。** 应随新信息（专家意见、外部数据）更新范围。
10. **忽略影响分析。** 个别点可能主导结论；局部影响是互补的诊断。

---

## 原书问题记录

1. **译本页眉的页码是 PDF 物理页。** 译本章首写「原书第 344–349 页」，这是 PDF 物理页；按偏移 25，对应印刷页 319–324。本讲引用一律用印刷页。
2. **本章没有编号公式、表格或数据集。** 本讲的 R 复算、图 15.1/15.2 都是教学构造；「A 组/B 组」数据不是原书数据。
3. **参考文献 Bang and Robins 的年份与卷号不一致。** 原书写「Bang, H. and Robins, J.M. (2006). ... Biometrics 61, 962–973」；该文通常记为 2005 年（Biometrics 61）。年份 2006 与卷号 61 可能不匹配，本讲正文按 2005 引用（与原书正文一致），参考文献条目保留原样并在此记录。
4. **参考文献 Rizopoulos et al. (2007) 的页码是占位符。** 原书写「Biometrika 94, 000–000」；这是排版占位符，不是真实页码。本讲未编造页码。
5. **参考文献 Vach and Blettner (1995) 的卷号可疑。** 原书写「Statistics in Medicine 12, 1315–1330」；该文一般记为 Statistics in Medicine 14。本讲保留原样并记录，未擅自改号。
6. **参考文献 Jansen et al. (2006) 的卷号与页码可能不符。** 原书写「Computational Statistics and Data Analysis 50, 830–858」；本讲未核对该文实际卷期，仅转录。
7. **正文「Muthén」的拼写在 PDF 中是「Muth´en」。** 这是 PDF 文本层的重音符号断字，不是拼写错误；本讲写作 Muthén。
8. **本章的 §15.3 提到「SEM 与潜在类别混合模型在第 16 章讨论」，但同段前文用 SeM 指选择模型。** 原书在同一段混用「SeM」与「SEM」（后者通常指结构方程模型），读者需按上下文区分；本讲统一用 SeM 指选择模型、SPM 指共享参数模型。
9. **本章是导论，许多论断只给参考文献、未给推导。** 本讲如实转述，未把导论性陈述写成定理；第 16–20 章才会给出具体方法。

---

## 复习清单

- [ ] 我能说明为什么 MAR 与 NMAR 无法从数据区分。
- [ ] 我能用观测似然的积分写出「缺失值不进入似然」。
- [ ] 我能解释「对预测分布的敏感性」。
- [ ] 我能给出敏感性分析的非正式定义与三种基本形式。
- [ ] 我能说出修改基本模型的四种思路。
- [ ] 我能区分 SeM、PMM、SPM 三种参数框架。
- [ ] 我能解释 SPM 为什么按构造对应 NMAR，以及为什么更敏感。
- [ ] 我能说出 WGEE 的核心与敏感性参数 $\tau$。
- [ ] 我能解释可解释删失与序贯 MAR。
- [ ] 我能说明无知区间与 $\tau$ 方法的相似。
- [ ] 我能说明 MI 为什么适合做 PMM 敏感性分析。
- [ ] 我能计算本讲的两个转折点并解释其差别。
- [ ] 我能解释无知区间依赖哪些外层假定。
- [ ] 我能区分局部影响与「拟合多个 NMAR 模型」。
- [ ] 我能为「主要终点缺失 25%」的试验设计一个三步敏感性分析。
- [ ] 我能指出本章至少三个原书/译本问题（页眉页码、Bang–Robins 年份、Rizopoulos 页码占位、Vach 卷号等）。

> **下一讲**：[第 16 章　敏感性分析的似然视角](16-sensitivity-likelihood.html) —— 下一讲把本章的概念落到具体模型：选择模型与模式混合模型的参数化、BRD 模型族、无知区间、全局与局部影响，以及正畸生长、斯洛文尼亚民调、大鼠数据与甲真菌病等案例。
